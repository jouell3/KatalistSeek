"""Generic loader for the enzyme-datasets family screens (samgoldman97/enzyme-datasets).
Every `*_binary.csv` shares the same shape: columns SEQ (protein sequence), SUBSTRATES
(substrate SMILES), Activity (0/1). One row per measured (enzyme, substrate) pair. The
loader is family-agnostic so the OleA pilot generalises to the other 8 families unchanged."""
from __future__ import annotations
from dataclasses import dataclass
import pandas as pd


@dataclass
class Dataset:
    name: str
    enzymes: dict          # enzyme_id -> sequence
    substrates: list       # ordered list of substrate SMILES
    truth: dict            # (enzyme_id, substrate_idx) -> 0/1


def load_matrix(csv_path: str, name: str = "") -> Dataset:
    df = pd.read_csv(csv_path)
    seq_to_id, enzymes = {}, {}
    for seq in df["SEQ"]:
        if seq not in seq_to_id:
            eid = f"e{len(seq_to_id)}"
            seq_to_id[seq] = eid
            enzymes[eid] = seq
    sub_to_idx, substrates = {}, []
    for smi in df["SUBSTRATES"]:
        if smi not in sub_to_idx:
            sub_to_idx[smi] = len(substrates)
            substrates.append(smi)
    truth = {}
    for _, row in df.iterrows():
        key = (seq_to_id[row["SEQ"]], sub_to_idx[row["SUBSTRATES"]])
        truth[key] = int(row["Activity"])
    return Dataset(name=name, enzymes=enzymes, substrates=substrates, truth=truth)
