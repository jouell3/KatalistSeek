"""Thin fpocket wrapper: an AlphaFold CIF -> measured cavity descriptors.

fpocket is a C binary (brew/conda install fpocket); it is NEVER required for the
app to start. A missing binary or a run that finds no cavity returns [] -- geometry
is then honestly absent, never guessed. THE ONE RULE: descriptors are computed
geometry from the passed structure, not an external identifier lookup."""
from __future__ import annotations
from dataclasses import dataclass
import os, re, shutil, subprocess, tempfile


# info.txt label (lowercased, trimmed) -> our normalized key. Labels pinned by the
# Task-1 spike against fpocket 4.0; adjust here if a future fpocket records different text.
_KEY_MAP = {
    "volume": "volume",
    "hydrophobicity score": "hydrophobicity",
    "polarity score": "polarity",
    "total sasa": "total_sasa",
    "polar sasa": "polar_sasa",
    "apolar sasa": "apolar_sasa",
    "druggability score": "druggability",
}
_NUM = re.compile(r"[-+]?\d*\.?\d+")


@dataclass(frozen=True)
class FpocketCavity:
    descriptors: dict        # normalized key -> float
    lining_positions: set    # residue positions lining this cavity


def parse_info(info_text: str) -> list[dict]:
    """fpocket info.txt -> [ {normalized_key: float}, ... ] one dict per pocket."""
    pockets, cur = [], None
    for line in info_text.splitlines():
        if re.match(r"\s*Pocket\s+\d+", line):
            cur = {}
            pockets.append(cur)
            continue
        if cur is None or ":" not in line:
            continue
        label, _, val = line.partition(":")
        key = _KEY_MAP.get(label.strip().lower())
        if key:
            m = _NUM.search(val)
            if m:
                cur[key] = float(m.group())
    return pockets


def _subprocess_runner(structure_text: str):
    """Real runner: write the structure to a temp dir, run fpocket, return (info_text,
    {idx: positions}). We standardize on PDB input: fpocket names its per-pocket atom
    files by the INPUT extension (pocket1_atm.pdb for .pdb, pocket1_atm.cif for .cif),
    and the lining parser below reads fixed-column PDB — so a .cif input would silently
    yield zero lining residues. Callers pass PDB text (AlphaFold pdb_url)."""
    if shutil.which("fpocket") is None:
        raise FileNotFoundError("fpocket not on PATH")
    with tempfile.TemporaryDirectory() as d:
        pdb = os.path.join(d, "model.pdb")
        with open(pdb, "w") as fh:
            fh.write(structure_text)
        subprocess.run(["fpocket", "-f", pdb], cwd=d, check=True,
                       capture_output=True, timeout=120)
        out = os.path.join(d, "model_out")
        info_path = os.path.join(out, "model_info.txt")
        info_text = open(info_path).read() if os.path.exists(info_path) else ""
        lining = _read_lining_positions(os.path.join(out, "pockets"))
    return info_text, lining


def _read_lining_positions(pockets_dir: str) -> dict:
    """{pocket_index: {residue positions}} from each pocket*_atm.pdb (col 23-26)."""
    lining = {}
    if not os.path.isdir(pockets_dir):
        return lining
    for fn in os.listdir(pockets_dir):
        m = re.match(r"pocket(\d+)_atm\.pdb", fn)
        if not m:
            continue
        idx, positions = int(m.group(1)), set()
        for row in open(os.path.join(pockets_dir, fn)):
            if row.startswith(("ATOM", "HETATM")):
                try:
                    positions.add(int(row[22:26]))
                except ValueError:
                    pass
        lining[idx] = positions
    return lining


def run_fpocket(cif_text: str, *, runner=None) -> list[FpocketCavity]:
    runner = runner or _subprocess_runner
    try:
        info_text, lining = runner(cif_text)
    except (FileNotFoundError, subprocess.SubprocessError, OSError):
        return []
    cavities = []
    for i, desc in enumerate(parse_info(info_text), start=1):
        cavities.append(FpocketCavity(descriptors=desc, lining_positions=lining.get(i, set())))
    return cavities
