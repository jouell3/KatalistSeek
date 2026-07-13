"""Curated, GROUNDED example search terms for the Mode-1 / Mode-2 search fields (one-click tour).
Molecules come from the grounded 12-molecule benchmark corpus (tests/corpus/corpus.json). Enzyme
accessions were fetched LIVE from UniProt on 2026-07-13 (grounded, NOT recalled) — THE ONE RULE:
never emit an accession from model recall. Each entry is (chip_label, search_value)."""

MODE1_EXAMPLES = [
    ("vanillin", "vanillin"),
    ("curcumin", "curcumin"),
    ("capsaicin", "capsaicin"),
    ("salicylic acid", "salicylic acid"),
    ("ferulic acid", "ferulic acid"),   # Mode-1 resolves names via PubChem — a raw SMILES 404s, so use the name
    ("ethyl 4-oxocyclohexanecarboxylate", "ethyl 4-oxocyclohexanecarboxylate"),  # xenobiotic → refusal demo
]

# Accessions fetched live from UniProt 2026-07-13 (grounded): P30074 = Chalcone synthase 2,
# P61626 = Lysozyme C, Q9ZT64 = coniferin beta-glucosidase.
MODE2_EXAMPLES = [
    ("chalcone isomerase", "chalcone isomerase"),
    ("tyrosinase", "tyrosinase"),
    ("catalase", "catalase"),
    ("P30074", "P30074"),
    ("P61626", "P61626"),
    ("Q9ZT64", "Q9ZT64"),
]
