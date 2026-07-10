"""Corpus manifest (JSON) + ground-truth table (CSV) IO. CSV so the truth table is a spreadsheet
you hand-fill; JSON for the machine-owned manifest."""
from __future__ import annotations
import csv, json
from dataclasses import dataclass

META_COLS = ["analogue_id", "analogue_smiles", "analogue_name"]
DETERMINISTIC_COLS = ["oligomer_drop", "grounded", "appears_as_product", "appears_as_substrate",
                      "role", "bucket", "reaction_centre_overlap", "delta_direction_peak"]
LLM_COLS = ["relevance_tier", "transfer_feasible", "routeB_one_step", "reaction_compatible"]
CSV_COLS = META_COLS + DETERMINISTIC_COLS + LLM_COLS + ["notes"]


@dataclass
class Molecule:
    name: str
    smiles: str
    analogues: list           # [{"id", "smiles", "name"}, ...]
    natural: bool | None = None
    grounded_target: bool | None = None
    refused: bool | None = None


def load_manifest(path: str) -> list[Molecule]:
    data = json.load(open(path, encoding="utf-8"))
    out = []
    for m in data.get("molecules", []):
        out.append(Molecule(name=m["name"], smiles=m["smiles"], analogues=m.get("analogues", []),
                            natural=m.get("natural"), grounded_target=m.get("grounded_target"),
                            refused=m.get("refused")))
    return out


def dump_truth(path: str, rows: list[dict]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_COLS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: ("" if r.get(c) is None else r.get(c, "")) for c in CSV_COLS})


def load_truth(path: str) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    # normalise: ensure every schema column exists (missing -> "")
    return [{c: r.get(c, "") for c in CSV_COLS} for r in rows]
