"""Path B: resolve each dataset enzyme to an AlphaFold structure via its NCBI RefSeq accession.

The enzyme-datasets processed CSV carries only sequences; the source repo's raw FASTA
(e.g. 73_OleA_JGI_unaligned) carries the RefSeq WP_ accession per sequence. We map
sequence -> WP_ accession (exact) -> UniProtKB (UniProt ID-mapping) -> AlphaFold DB. This is
still path A's spirit — structures come from AlphaFold by UniProt accession — but we use the
dataset's own exact identifiers instead of a BLAST guess, because these JGI/RefSeq proteins
are not Swiss-Prot entries and so never map by the shipped Swiss-Prot BLAST.

resolve_structures returns each member's UniProt accession, RefSeq id, the AlphaFold model's
sequence (UniProt numbering — the MSA in eval.pockets anchors on THIS so residue positions
match the PDB), and the PDB text. Enzymes that don't map, or lack an AlphaFold model, resolve
to None — skipped and counted, never fabricated (THE ONE RULE)."""
from __future__ import annotations
import re
import time
import httpx
from katalistseek.clients import alphafold

_WP_RE = re.compile(r">(WP_\d+\.\d+)_")
_IDMAP = "https://rest.uniprot.org/idmapping"


def load_seq_to_refseq(fasta_path) -> dict:
    """Parse a RefSeq FASTA (headers '>WP_x.y_Organism') into {sequence: WP_accession}. Headers
    without a WP_ accession (e.g. the PDB-named reference entry) are skipped."""
    out, acc, buf = {}, None, []
    for ln in open(fasta_path):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if acc and buf:
                out["".join(buf)] = acc
            m = _WP_RE.match(ln)
            acc, buf = (m.group(1) if m else None), []
        elif ln.strip():
            buf.append(ln.strip())
    if acc and buf:
        out["".join(buf)] = acc
    return out


def map_refseq_to_uniprot(refseq_accs, *, client=None) -> dict:
    """Batch UniProt ID-mapping RefSeq_Protein -> UniProtKB. Returns {refseq: uniprot_accession}
    for those that map (first UniProtKB hit wins). Unmapped RefSeq ids are simply absent."""
    ids = list(dict.fromkeys(a for a in refseq_accs if a))
    if not ids:
        return {}
    owns = client is None
    client = client or httpx.Client(timeout=60.0, follow_redirects=True)
    try:
        job = client.post(f"{_IDMAP}/run",
                          data={"from": "RefSeq_Protein", "to": "UniProtKB",
                                "ids": ",".join(ids)}).json()["jobId"]
        for _ in range(60):                                   # ~2 min ceiling
            st = client.get(f"{_IDMAP}/status/{job}").json()
            if "results" in st or st.get("jobStatus") == "FINISHED":
                break
            time.sleep(2)
        out, url = {}, f"{_IDMAP}/results/{job}?format=json&size=500"
        while url:
            resp = client.get(url)
            for row in resp.json().get("results", []):
                to = row["to"]
                acc = to["primaryAccession"] if isinstance(to, dict) else to
                out.setdefault(row["from"], acc)              # first mapping wins
            url = resp.links.get("next", {}).get("url")       # paginate if needed
        return out
    finally:
        if owns:
            client.close()


def resolve_structures(dataset, *, refseq_fasta, client=None) -> dict:
    """enzyme_id -> {"accession", "refseq", "sequence" (AlphaFold model seq), "pdb_text"} or None.
    Sequence -> RefSeq (exact) -> UniProt (batched) -> AlphaFold PDB. None on any miss; never
    raises for a single enzyme."""
    seq_to_refseq = load_seq_to_refseq(refseq_fasta)
    enz_refseq = {eid: seq_to_refseq.get(seq) for eid, seq in dataset.enzymes.items()}
    refseq_to_uniprot = map_refseq_to_uniprot(enz_refseq.values(), client=client)
    out = {}
    for eid, refseq in enz_refseq.items():
        acc = refseq_to_uniprot.get(refseq) if refseq else None
        if not acc:
            out[eid] = None
            continue
        try:
            pred = alphafold.fetch_prediction(acc, client=client)
            url = pred.get("pdb_url") if not pred.get("error") else None
            if not url:
                out[eid] = None
                continue
            out[eid] = {"accession": acc, "refseq": refseq, "sequence": pred.get("sequence"),
                        "pdb_text": alphafold.fetch_structure(url, client=client)}
        except Exception:
            out[eid] = None                                   # never let one enzyme abort the batch
    return out
