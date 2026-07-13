"""Onboarding copy as pure data — the single source of truth for the 'Start here' landing
page and the per-page 'how to read this page' expanders. NO Streamlit import: this module is
plain data + a lookup helper so the copy is unit-testable and can't drift from the pages.

THE ONE RULE binds this file: no EC number, accession, SMILES-for-a-named-enzyme, or residue
index appears here. Every string describes the tool's workflow and its grounded sources."""
from __future__ import annotations

TAGLINE = (
    "A grounded, provenance-tagged reasoning layer over fragmented enzyme and reaction "
    "databases. It retrieves and reasons — it does not predict."
)

ONE_RULE = (
    "Never emit an EC number, accession, or catalytic residue that was not returned by a "
    "live database call. Every biological claim carries a provenance handle back to the exact "
    "record that produced it. If retrieval fails, KatalistSeek says so and stops — it never "
    "fills the gap from memory."
)

PAGE_KEYS = ("mode1", "homologues", "discovery", "pocket")

# The advisory reaction-relevance tiers (core/relevance.py). Shared by Mode 1 (where the ranker
# assigns them) and Homologue expansion (whose branches inherit and show the same tier badges).
# Label + colour mirror the tier badges in ui.py; the meaning mirrors the ranking prompt.
RELEVANCE_TIERS = [
    ("on-pathway biosynthesis", "#1a7f37",
     "the committed step that builds the target's core scaffold — the most direct route to it"),
    ("peripheral modification", "#9a6700",
     "a tailoring step on an already-complex relative — decorates a near-final molecule rather "
     "than building the scaffold"),
    ("incidental release", "#b35900",
     "the reaction merely liberates the target from a larger molecule (e.g. a cleavage), "
     "not a synthesis of it"),
    ("unclear", "#57606a",
     "used only when the chemistry is genuinely insufficient to classify"),
]

PAGES = [
    {
        "key": "mode1",
        "title": "Mode 1 — grounded candidates",
        "purpose": "Start from a target molecule and get the documented reactions that "
                   "produce it, each with candidate enzymes.",
        "info": "Producing reactions grouped by their Rhea equation, each carrying grounded "
                "EC numbers and UniProt enzyme candidates. A natural-product gate flags "
                "molecules with no biosynthetic precursor instead of inventing one.",
        "sources": ["PubChem", "COCONUT", "Rhea", "UniProt"],
        "reasoning": "Mostly grounded retrieval. One advisory LLM layer ranks each producing "
                     "reaction by how relevant it is to actually making the target "
                     "(name-blind). The ranking is advisory and never invents identifiers.",
        "tiers": RELEVANCE_TIERS,
    },
    {
        "key": "homologues",
        "title": "Homologue expansion (BLAST)",
        "purpose": "Widen a grounded seed enzyme to its sequence relatives across UniProtKB.",
        "info": "A BLAST hit table — accession, % identity, e-value, protein name, organism, "
                "reviewed flag — with every row linking back to its live UniProt entry.",
        "sources": ["UniProt / UniProtKB (BLAST)"],
        "reasoning": "Pure retrieval. No LLM is involved — every row is a live BLAST hit.",
        "tiers": RELEVANCE_TIERS,
    },
    {
        "key": "discovery",
        "title": "Discovery — novel-molecule routes",
        "purpose": "For a novel target that is in no reaction database, bridge to a documented "
                   "structural analog and reason about whether known enzymes could accept it.",
        "info": "Structural analogs from COCONUT with the one-step change to your target, "
                "sorted into grounded / possible / implausible buckets, plus surrogate "
                "enzymes and a mechanistic read on whether the pocket could transfer.",
        "sources": ["COCONUT", "Rhea", "UniProt", "AlphaFold"],
        "reasoning": "The analog bridge is grounded (structural similarity + Rhea membership). "
                     "An advisory LLM then classifies the transformation and reasons about "
                     "pocket transfer. Deterministic signals gate any demotion; the LLM is "
                     "advisory only. An optional cloud 'second opinion' is available per class.",
    },
    {
        "key": "pocket",
        "title": "Pocket / fit-discrimination",
        "purpose": "Inspect the binding-pocket residues of a representative enzyme per EC "
                   "class.",
        "info": "One representative AlphaFold structure per EC class, with its binding, "
                "catalytic, and site residues, positions, pLDDT confidence, and citations. "
                "Low-confidence positions are flagged.",
        "sources": ["AlphaFold DB", "UniProt", "M-CSA"],
        "reasoning": "Pure retrieval. Structures and residues come from live calls; no LLM "
                     "runs in this view.",
    },
]

SOURCES = [
    {"name": "PubChem", "provides": "Molecule name → canonical SMILES.",
     "url": "https://pubchem.ncbi.nlm.nih.gov"},
    {"name": "COCONUT", "provides": "Natural-product gate and structural analogs.",
     "url": "https://coconut.naturalproducts.net"},
    {"name": "Rhea", "provides": "Curated reactions and their EC numbers.",
     "url": "https://www.rhea-db.org"},
    {"name": "UniProt / UniProtKB", "provides": "Enzyme sequences, annotations, and BLAST "
                                                "homologues.",
     "url": "https://www.uniprot.org"},
    {"name": "AlphaFold DB", "provides": "Predicted 3D structures and binding-pocket residues.",
     "url": "https://alphafold.ebi.ac.uk"},
    {"name": "M-CSA", "provides": "Curated catalytic mechanisms, where they exist.",
     "url": "https://www.ebi.ac.uk/thornton-srv/m-csa"},
    {"name": "Europe PMC", "provides": "Primary-literature citations behind claims.",
     "url": "https://europepmc.org"},
]

BADGES = [
    {"label": "grounded", "color": "#1a7f37",
     "meaning": "Came straight from a live database record (a Rhea reaction, or via EC)."},
    {"label": "inferred — by homology", "color": "#bf8700",
     "meaning": "Carried over from a sequence relative, not directly observed for this entry."},
    {"label": "unknown", "color": "#57606a",
     "meaning": "Retrieval did not resolve this — shown as unknown, never guessed."},
    {"label": "on-pathway biosynthesis", "color": "#1a7f37",
     "meaning": "The reaction sits on the target's own biosynthetic pathway."},
    {"label": "peripheral modification", "color": "#9a6700",
     "meaning": "A tailoring step near the pathway, not the core route."},
    {"label": "incidental release", "color": "#b35900",
     "meaning": "The target appears only as an incidental product of this reaction."},
    {"label": "plausible", "color": "#1a7f37",
     "meaning": "Advisory pocket-transfer feasibility for a discovery candidate — the pocket "
                "could plausibly accept the non-native substrate."},
    {"label": "uncertain", "color": "#9a6700",
     "meaning": "Advisory pocket-transfer feasibility — the evidence is mixed or thin."},
    {"label": "unlikely", "color": "#b35900",
     "meaning": "Advisory pocket-transfer feasibility — the pocket probably would not accept it."},
]


def page_by_key(key: str) -> dict:
    """The PAGES entry whose 'key' == key. Raises KeyError if none — callers pass a known
    PAGE_KEYS value, so a miss is a wiring bug, not user input."""
    for p in PAGES:
        if p["key"] == key:
            return p
    raise KeyError(key)
