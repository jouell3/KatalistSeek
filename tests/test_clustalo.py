import httpx
from katalistseek.clients import clustalo

_ALN = """CLUSTAL O(1.2.4) multiple sequence alignment

s0        MKTAYIAKQR-QISFVKSHFSR   21
s1        MKTAYIAKQRELISFVKSHF--   19
                  **********  *****

s0        NVGA   25
s1        NVGA   23
              ****
"""

def test_parse_clustal_accumulates_blocks_and_keeps_gaps():
    got = clustalo.parse_clustal(_ALN)
    assert got["s0"] == "MKTAYIAKQR-QISFVKSHFSRNVGA"
    assert got["s1"] == "MKTAYIAKQRELISFVKSHF--NVGA"

def test_parse_clustal_ignores_header_conservation_and_blank_lines():
    got = clustalo.parse_clustal(_ALN)
    assert set(got) == {"s0", "s1"}   # no "CLUSTAL", no conservation lines captured

def test_submit_msa_posts_and_returns_jobid():
    def handler(req):
        assert req.url.path.endswith("/run")
        return httpx.Response(200, text="clustalo-R20260711-xyz")
    client = httpx.Client(transport=httpx.MockTransport(handler))
    assert clustalo.submit_msa(">s0\nMKT\n>s1\nMKS\n", client=client) == "clustalo-R20260711-xyz"

def test_msa_status_reads_text():
    client = httpx.Client(transport=httpx.MockTransport(lambda r: httpx.Response(200, text="FINISHED\n")))
    assert clustalo.msa_status("job1", client=client) == "FINISHED"

def test_fetch_alignment_returns_raw_text():
    def handler(req):
        assert "aln-clustal_num" in req.url.path
        return httpx.Response(200, text=_ALN)
    client = httpx.Client(transport=httpx.MockTransport(handler))
    assert "CLUSTAL O" in clustalo.fetch_alignment("job1", client=client)

def test_job_provenance_carries_source_and_url():
    prov = clustalo.job_provenance("job1")
    assert prov.source == "EBI Clustal Omega"
    assert "job1" in prov.url
