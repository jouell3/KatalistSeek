import json
from pathlib import Path

import httpx

from katalistseek.clients import blast
from katalistseek.provenance import Claim

_FIXTURE = json.loads((Path(__file__).parent / "fixtures" / "ebi_blast_chi.json").read_text())


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_seq_from_accession_strips_fasta_header():
    def handler(req):
        assert req.url.path.endswith("/uniprotkb/P28012.fasta")
        return httpx.Response(200, text=">sp|P28012|CFI_MEDSA Chalcone\nMAAT\nKVED\n")
    seq = blast.seq_from_accession("P28012", client=_client(handler))
    assert seq == "MAATKVED"


def test_submit_blast_posts_form_and_returns_job_id():
    def handler(req):
        assert req.url.path.endswith("/ncbiblast/run")
        body = req.content.decode()
        assert "program=blastp" in body and "database=uniprotkb_swissprot" in body
        return httpx.Response(200, text="ncbiblast-R20260708-job-1")
    job = blast.submit_blast("MAATKVED", "uniprotkb_swissprot", client=_client(handler))
    assert job == "ncbiblast-R20260708-job-1"


def test_blast_status_returns_raw_status():
    out = blast.blast_status("job-1", client=_client(lambda r: httpx.Response(200, text="FINISHED\n")))
    assert out == "FINISHED"


def test_parse_wraps_accessions_as_grounded_claims_labeled_inferred():
    hits = blast._parse_blast_json(_FIXTURE, max_hits=50, seed_accession="P28012")
    assert len(hits) >= 1
    h = hits[0]
    assert isinstance(h["accession"], Claim)
    assert h["accession"].label == "grounded"                 # the record exists (live retrieval)
    assert h["accession"].provenance.source == "EBI BLASTp vs UniProtKB"
    assert h["accession"].provenance.url.endswith("/entry")
    assert h["label"] == "inferred"                           # activity is a homology hypothesis
    assert h["grounding"] == "homology"
    assert h["seed_accession"] == "P28012"
    assert isinstance(h["reviewed"], bool)
    assert "query_aligned" in h["alignment"] and "subject_aligned" in h["alignment"]


def test_parse_respects_max_hits():
    assert len(blast._parse_blast_json(_FIXTURE, max_hits=2, seed_accession=None)) == 2


def test_find_homologues_sync_stitches_submit_status_result():
    fixture = _FIXTURE
    def handler(req):
        p = req.url.path
        if p.endswith("/run"):
            return httpx.Response(200, text="job-xyz")
        if "/status/" in p:
            return httpx.Response(200, text="FINISHED")
        if "/result/" in p:
            return httpx.Response(200, json=fixture)
        raise AssertionError(f"unexpected path {p}")
    out = blast.find_homologues(sequence="MAATKVED", database="uniprotkb_swissprot",
                                max_hits=5, client=_client(handler))
    assert "error" not in out
    assert out["database"] == "uniprotkb_swissprot"
    assert out["n_hits"] >= 1 and isinstance(out["hits"][0]["accession"], Claim)


def test_find_homologues_reports_terminal_error_status():
    def handler(req):
        if req.url.path.endswith("/run"):
            return httpx.Response(200, text="job-err")
        return httpx.Response(200, text="ERROR")
    out = blast.find_homologues(sequence="MAAT", client=_client(handler))
    assert "error" in out
