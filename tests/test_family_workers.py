from katalistseek import workers
from katalistseek.core.pocket import Pocket, PocketResidue
from katalistseek.provenance import Provenance, Claim, now_iso


class _Handle:
    def __init__(self): self.result=None; self.prog=None
    def set_result(self, r): self.result=r
    def set_progress(self, d, t): self.prog=(d, t)


def _seed_pocket():
    prov = Provenance("UniProt", "SEED", "u", now_iso())
    res = [PocketResidue(2, "K", "binding", 95.0, Claim(2, "grounded", prov))]
    return Pocket("SEED", "grounded", res, Claim("AF-SEED", "grounded", prov), None, "note")


def test_msa_worker_builds_alignment_and_remaps_ids(monkeypatch):
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda a, **k: {"SEED": "MKTA", "M1": "MKSA"}[a])
    monkeypatch.setattr(workers.clustalo, "submit_msa", lambda fasta, **k: "job1")
    monkeypatch.setattr(workers.clustalo, "msa_status", lambda j, **k: "FINISHED")
    monkeypatch.setattr(workers.clustalo, "fetch_alignment", lambda j, **k: "RAW")
    monkeypatch.setattr(workers.clustalo, "parse_clustal", lambda t: {"s0": "MKTA", "s1": "MKSA"})
    monkeypatch.setattr(workers, "resolve_pocket", lambda a, **k: _seed_pocket())
    h = _Handle()
    workers.msa_worker(h, "SEED", [{"accession": "M1", "organism": "E. coli"}])
    assert h.result["err"] is None
    assert h.result["alignment"] == {"SEED": "MKTA", "M1": "MKSA"}      # ids remapped to accessions
    assert h.result["order"] == ["SEED", "M1"]
    assert h.result["pocket_residues"] == [{"position": 2, "amino_acid": "K", "role": "binding"}]
    assert h.result["raw"] == "RAW"
    assert h.result["provenance"]["source"] == "EBI Clustal Omega"


def test_msa_worker_empty_pocket_is_not_an_error(monkeypatch):
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda a, **k: "MKTA")
    monkeypatch.setattr(workers.clustalo, "submit_msa", lambda fasta, **k: "job1")
    monkeypatch.setattr(workers.clustalo, "msa_status", lambda j, **k: "FINISHED")
    monkeypatch.setattr(workers.clustalo, "fetch_alignment", lambda j, **k: "RAW")
    monkeypatch.setattr(workers.clustalo, "parse_clustal", lambda t: {"s0": "MKTA", "s1": "MKTA"})
    monkeypatch.setattr(workers, "resolve_pocket",
                        lambda a, **k: Pocket("SEED", "none", [], None, None, "no annotations"))
    h = _Handle()
    workers.msa_worker(h, "SEED", [{"accession": "M1", "organism": "X"}])
    assert h.result["err"] is None
    assert h.result["pocket_residues"] == []          # honest empty, not a failure


def test_msa_worker_records_failure_not_raise(monkeypatch):
    def boom(*a, **k): raise RuntimeError("network down")
    monkeypatch.setattr(workers.blast, "seq_from_accession", boom)
    h = _Handle()
    workers.msa_worker(h, "SEED", [{"accession": "M1", "organism": "X"}])   # must not raise
    assert h.result["err"] and "network down" in h.result["err"]
    assert h.result["alignment"] == {}


def test_msa_worker_status_error_is_recorded(monkeypatch):
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda a, **k: "MKTA")
    monkeypatch.setattr(workers.clustalo, "submit_msa", lambda fasta, **k: "job1")
    monkeypatch.setattr(workers.clustalo, "msa_status", lambda j, **k: "ERROR")
    monkeypatch.setattr(workers, "resolve_pocket", lambda a, **k: _seed_pocket())
    h = _Handle()
    workers.msa_worker(h, "SEED", [{"accession": "M1", "organism": "X"}])
    assert h.result["err"] and "ERROR" in h.result["err"]


def test_volume_batch_transfers_and_measures(monkeypatch):
    msa = {"alignment": {"SEED": "MK-TAY", "M1": "MKQTAY"}, "order": ["SEED", "M1"],
           "organisms": {"SEED": "(seed)", "M1": "E. coli"},
           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"},
                               {"position": 5, "amino_acid": "Y", "role": "binding"}],
           "raw": "RAW", "provenance": None, "err": None}
    monkeypatch.setattr(workers, "fetch_prediction",
                        lambda a, **k: {"pdb_url": f"http://x/{a}.pdb"})
    monkeypatch.setattr(workers, "fetch_structure", lambda url, **k: "PDBTEXT")
    # capture the transferred positions handed to anchored_descriptors per accession
    seen = {}
    def fake_anchor(pdb, positions, *, accession="", runner=None):
        seen[accession] = list(positions)
        return {"volume": 1000.0, "residue_overlap": len(positions), "n_anchor": len(positions)}
    monkeypatch.setattr(workers, "anchored_descriptors", fake_anchor)
    h = _Handle()
    workers.volume_batch_worker(h, "SEED", [{"accession": "M1", "organism": "E. coli"}], msa)
    assert h.result["err"] is None
    assert h.result["seed_row"]["descriptors"]["volume"] == 1000.0
    assert seen["SEED"] == [2, 5]            # seed anchors on its own positions
    # SEED aligned "MK-TAY": K2 -> col1, Y5 -> col5. M1 "MKQTAY": col1='K'->pos2, col5='Y'->pos6
    assert seen["M1"] == [2, 6]
    assert h.result["rows"][0]["accession"] == "M1"


def test_volume_batch_skips_member_without_model(monkeypatch):
    msa = {"alignment": {"SEED": "MK", "M1": "MK"}, "order": ["SEED", "M1"],
           "organisms": {"SEED": "(seed)", "M1": "X"},
           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
           "raw": "", "provenance": None, "err": None}
    monkeypatch.setattr(workers, "fetch_prediction",
                        lambda a, **k: {"pdb_url": "u"} if a == "SEED" else {"error": "no model"})
    monkeypatch.setattr(workers, "fetch_structure", lambda url, **k: "PDBTEXT")
    monkeypatch.setattr(workers, "anchored_descriptors",
                        lambda pdb, pos, *, accession="", runner=None: {"volume": 1.0, "residue_overlap": 1, "n_anchor": 1})
    h = _Handle()
    workers.volume_batch_worker(h, "SEED", [{"accession": "M1", "organism": "X"}], msa)
    assert h.result["rows"][0]["descriptors"]["skipped"].lower().startswith("no alphafold")


def test_volume_batch_empty_pocket_is_batch_error(monkeypatch):
    msa = {"alignment": {"SEED": "MK"}, "order": ["SEED"], "organisms": {"SEED": "(seed)"},
           "pocket_residues": [], "raw": "", "provenance": None, "err": None}
    h = _Handle()
    workers.volume_batch_worker(h, "SEED", [], msa)
    assert h.result["err"] and "not grounded" in h.result["err"]


def test_volume_batch_seed_fetch_failure_degrades_to_skip_not_batch_error(monkeypatch):
    """_descriptors_for wraps fetch_prediction/fetch_structure/anchored_descriptors for BOTH
    the seed and members (Important 2), so a raising fetch_prediction degrades the seed row
    to a skip and the batch continues — it no longer sinks the whole job into result['err']."""
    msa = {"alignment": {"SEED": "MK", "M1": "MK"}, "order": ["SEED", "M1"],
           "organisms": {"SEED": "(seed)", "M1": "X"},
           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
           "raw": "", "provenance": None, "err": None}
    def boom(*a, **k): raise RuntimeError("af down")
    monkeypatch.setattr(workers, "fetch_prediction", boom)
    h = _Handle()
    workers.volume_batch_worker(h, "SEED", [{"accession": "M1", "organism": "X"}], msa)
    assert h.result["err"] is None
    assert "af down" in h.result["seed_row"]["descriptors"]["skipped"]
    assert "af down" in h.result["rows"][0]["descriptors"]["skipped"]


def test_pocket_summary_worker_ok(monkeypatch):
    class _LLM: model = "local-1"
    monkeypatch.setattr(workers, "make_llm", lambda backend=None: _LLM())
    monkeypatch.setattr(workers, "summarize_pocket_family",
        lambda llm, tr, cx: {"ok": True, "model": llm.model,
                             "metrics_meaning": "m", "family_reading": "f", "where_to_look": "w"})
    h = _Handle()
    workers.pocket_summary_worker(h, "local", [{"accession": "SEED"}], {"target": "x"})
    assert h.result["ok"] is True and h.result["model"] == "local-1"
    assert h.result["where_to_look"] == "w"


def test_pocket_summary_worker_failure_is_message_not_raise(monkeypatch):
    class _LLM: model = "local-1"
    monkeypatch.setattr(workers, "make_llm", lambda backend=None: _LLM())
    def boom(*a, **k): raise ValueError("no usable call")
    monkeypatch.setattr(workers, "summarize_pocket_family", boom)
    h = _Handle()
    workers.pocket_summary_worker(h, "local", [], {})   # must not raise
    assert h.result["ok"] is False and "message" in h.result


def test_pocket_summary_second_opinion_no_key_is_friendly(monkeypatch):
    def boom(*a, **k): raise RuntimeError("no api key")
    monkeypatch.setattr(workers, "AnthropicLLM", boom)
    h = _Handle()
    workers.pocket_summary_second_opinion_worker(h, [{"accession": "SEED"}], {"target": "x"})
    assert h.result["ok"] is False
    assert "ANTHROPIC_API_KEY" in h.result["message"]


def test_volume_batch_one_member_raises_others_survive(monkeypatch):
    """A single member's fetch_structure raising must degrade to a skipped row for THAT
    member only — the seed row and the other member's row must still be present, and
    err must stay None (batch-level success)."""
    msa = {"alignment": {"SEED": "MK", "M1": "MK", "M2": "MK"}, "order": ["SEED", "M1", "M2"],
           "organisms": {"SEED": "(seed)", "M1": "X", "M2": "Y"},
           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
           "raw": "", "provenance": None, "err": None}
    monkeypatch.setattr(workers, "fetch_prediction", lambda a, **k: {"pdb_url": f"http://x/{a}.pdb"})
    def flaky_fetch_structure(url, **k):
        if "M1" in url:
            raise RuntimeError("connection reset")
        return "PDBTEXT"
    monkeypatch.setattr(workers, "fetch_structure", flaky_fetch_structure)
    monkeypatch.setattr(workers, "anchored_descriptors",
                        lambda pdb, pos, *, accession="", runner=None:
                            {"volume": 1.0, "residue_overlap": 1, "n_anchor": 1})
    h = _Handle()
    workers.volume_batch_worker(h, "SEED",
        [{"accession": "M1", "organism": "X"}, {"accession": "M2", "organism": "Y"}], msa)
    assert h.result["err"] is None
    assert h.result["seed_row"] is not None
    accs = [r["accession"] for r in h.result["rows"]]
    assert accs == ["M1", "M2"]                              # both rows present, loop continued
    m1_desc = h.result["rows"][0]["descriptors"]
    assert "skipped" in m1_desc and "measurement error" in m1_desc["skipped"]
    assert h.result["rows"][1]["descriptors"]["volume"] == 1.0   # M2 unaffected by M1's failure


def test_msa_worker_rides_through_a_transient_status_error(monkeypatch):
    """Same EBI /status 500 that breaks BLAST polling: one blip must not end the alignment."""
    calls = {"n": 0}
    def flaky_status(j, **k):
        calls["n"] += 1
        if calls["n"] == 1:
            raise RuntimeError("Server error '500 Internal Server Error'")
        return "FINISHED"
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda a, **k: "MKTA")
    monkeypatch.setattr(workers.clustalo, "submit_msa", lambda fasta, **k: "job1")
    monkeypatch.setattr(workers.clustalo, "msa_status", flaky_status)
    monkeypatch.setattr(workers.clustalo, "_POLL_INTERVAL", 0)
    monkeypatch.setattr(workers.clustalo, "fetch_alignment", lambda j, **k: "RAW")
    monkeypatch.setattr(workers.clustalo, "parse_clustal", lambda t: {"s0": "MKTA", "s1": "MKTA"})
    monkeypatch.setattr(workers, "resolve_pocket", lambda a, **k: _seed_pocket())
    h = _Handle()
    workers.msa_worker(h, "SEED", [{"accession": "M1", "organism": "X"}])
    assert h.result["err"] is None
    assert calls["n"] == 2        # it polled again instead of giving up
