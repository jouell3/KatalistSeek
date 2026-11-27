import json
from pathlib import Path

import httpx

from katalistseek.clients import blast
from katalistseek.provenance import Claim, Provenance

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


def _hit(acc, reviewed):
    prov = Provenance("EBI BLASTp vs UniProtKB", acc, f"u/{acc}/entry", "t")
    return {"accession": Claim(acc, "grounded", prov), "reviewed": reviewed,
            "label": "inferred", "grounding": "homology"}


def test_merge_dedupes_by_accession_keeping_reviewed():
    primary = [_hit("P1", True), _hit("P2", True)]          # Swiss-Prot
    extra = [_hit("P1", False), _hit("T9", False)]          # full: re-returns P1, adds T9
    merged = blast.merge_homologues(primary, extra)
    accs = [h["accession"].value for h in merged]
    assert accs == ["P1", "P2", "T9"]                       # order preserved, no dup
    assert merged[0]["reviewed"] is True                    # kept the reviewed P1, not the extra one


def test_find_homologues_survives_a_transient_status_500(monkeypatch):
    """EBI 500s on /status now and then while the job runs fine (seen live 2026-11-27).
    One blip must not kill the poll."""
    monkeypatch.setattr(blast, "_POLL_INTERVAL", 0)
    monkeypatch.setattr(blast, "_cache", {})
    calls = {"n": 0}
    def handler(req):
        p = req.url.path
        if p.endswith("/run"):
            return httpx.Response(200, text="job-flaky")
        if "/status/" in p:
            calls["n"] += 1
            if calls["n"] == 1:
                return httpx.Response(500, text="Server error")
            return httpx.Response(200, text="FINISHED")
        if "/result/" in p:
            return httpx.Response(200, json=_FIXTURE)
        raise AssertionError(f"unexpected path {p}")
    out = blast.find_homologues(sequence="MAATKVED", max_hits=5, client=_client(handler))
    assert "error" not in out, out
    assert out["n_hits"] >= 1
