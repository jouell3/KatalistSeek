import httpx
from katalistseek.clients import blast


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
