"""Pure pathway ordering — turn a bag of biochemical reactions into an ordered backbone
chain (simplest -> final), filtering out currency/cofactor metabolites so the chain follows
the carbon backbone rather than ATP/NAD/water. No I/O, no model, no network: only stdlib +
RDKit (formula computation).

Two responsibilities:

  * ``currency_metabolites`` — which participants are *currency* (cofactors / inorganics) and
    should be stripped before we trace the backbone. Two independent signals, unioned:
      1. degree — a metabolite touching >= ``min_degree`` of the reactions behaves like a
         shared cofactor (ATP, NAD, CoA) rather than a backbone intermediate. The default
         threshold ``max(3, ceil(0.5*N))`` scales with the pathway: at realistic sizes only
         truly shared species clear it. A linear-chain backbone intermediate has degree <= 2
         (produced by one step, consumed by the next), so the floor of 3 keeps it out of the
         currency set even for short (2-4 reaction) pathways; genuine cofactors appear 3+ times.
      2. formula — tiny inorganics (water, CO2, O2, ammonia, phosphate, diphosphate, proton)
         identified by their RDKit heavy-atom composition, independent of protonation state.
    We compute the property; we never hardcode a ChEBI id for a cofactor (THE ONE RULE).

  * ``order_pathway`` — after stripping currency, each reaction with exactly one backbone
    substrate and one backbone product is a clean directed edge (substrate.chebi ->
    product.chebi). We link edges head-to-tail, pick the longest source->sink walk as the
    main chain, and honestly report everything that does not fit (extra consumers of a
    branch point, disconnected pieces / gaps, cycles) in ``branches`` and ``notes``. We never
    invent a link the data does not contain — a broken chain is reported, not bridged.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from math import ceil

from rdkit import Chem

# Heavy-atom compositions (element -> count, H and charge ignored) of the small inorganic /
# currency species we strip regardless of degree. The brief suggests rdMolDescriptors.CalcMolFormula,
# but a whole-formula string varies with protonation (phosphate is H3O4P / HO4P-2 / O4P-3); comparing
# heavy-atom composition (H and charge ignored) is the same computed-property idea, protonation-robust.
_INORGANIC_COMPOSITIONS = {
    frozenset({("O", 1)}),                 # water / hydroxide
    frozenset({("O", 2)}),                 # dioxygen
    frozenset({("C", 1), ("O", 2)}),       # carbon dioxide
    frozenset({("N", 1)}),                 # ammonia / ammonium
    frozenset(),                           # proton (no heavy atoms)
    frozenset({("P", 1), ("O", 3)}),       # metaphosphate
    frozenset({("P", 1), ("O", 4)}),       # phosphate (any protonation)
    frozenset({("P", 2), ("O", 7)}),       # diphosphate (any protonation)
}


def _heavy_composition(smiles):
    """Heavy-atom element counts of a SMILES as a frozenset of (symbol, count), or ``None``
    when the SMILES is missing/unparseable. Hydrogens and formal charge are ignored."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    counts = Counter()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() > 1:            # skip hydrogens
            counts[atom.GetSymbol()] += 1
    return frozenset(counts.items())


def _is_inorganic(smiles) -> bool:
    """True when the SMILES is one of the small inorganic/currency species by composition."""
    comp = _heavy_composition(smiles)
    return comp is not None and comp in _INORGANIC_COMPOSITIONS


def _participants(reaction) -> list:
    return list(reaction.get("substrates") or []) + list(reaction.get("products") or [])


def currency_metabolites(reactions, *, min_degree=None) -> set:
    """Set of ChEBI ids that behave as currency and should be stripped from the backbone.

    A metabolite is currency if it participates (as substrate or product, counted once per
    reaction) in at least ``min_degree`` reactions, OR its SMILES is a tiny inorganic by
    RDKit formula. ``min_degree`` defaults to ``max(3, ceil(0.5 * len(reactions)))``.
    Missing/unparseable SMILES are ignored for the formula signal (never raises)."""
    n = len(reactions)
    if min_degree is None:
        min_degree = max(3, ceil(0.5 * n))

    degree = Counter()
    smiles_by_chebi = {}
    for reaction in reactions:
        seen = set()                            # count each chebi at most once per reaction
        for part in _participants(reaction):
            chebi = part.get("chebi")
            if not chebi:
                continue
            if chebi not in seen:
                degree[chebi] += 1
                seen.add(chebi)
            smiles_by_chebi.setdefault(chebi, part.get("smiles"))

    currency = {chebi for chebi, deg in degree.items() if deg >= min_degree}
    for chebi, smiles in smiles_by_chebi.items():
        if _is_inorganic(smiles):
            currency.add(chebi)
    return currency


def _step(edge) -> dict:
    """The step-contract shape emitted for a clean backbone edge."""
    return {"substrate": edge["substrate"], "product": edge["product"],
            "enzymes": edge["enzymes"], "rhea_id": edge["rhea_id"]}


def _longest_walk(start_chebi, out_edges, edges):
    """Longest simple path (list of edge indices) leaving ``start_chebi``. Simple: a backbone
    metabolite is visited at most once, so cycles terminate instead of looping forever."""
    best = []
    for idx in out_edges.get(start_chebi, ()):
        nxt = edges[idx]["product_chebi"]
        if nxt == start_chebi:                  # self-loop: never extend into it
            continue
        # explore downstream, forbidding revisits of the two endpoints we already committed to
        tail = _walk_from(nxt, {start_chebi, nxt}, out_edges, edges)
        candidate = [idx] + tail
        if len(candidate) > len(best):
            best = candidate
    return best


def _walk_from(chebi, visited, out_edges, edges):
    best = []
    for idx in out_edges.get(chebi, ()):
        nxt = edges[idx]["product_chebi"]
        if nxt in visited:                      # cycle / rejoin: do not revisit a node
            continue
        tail = _walk_from(nxt, visited | {nxt}, out_edges, edges)
        candidate = [idx] + tail
        if len(candidate) > len(best):
            best = candidate
    return best


def order_pathway(reactions) -> dict:
    """Order a bag of reactions into a backbone chain.

    Returns ``{"steps": [...], "branches": [...], "notes": str}`` where each step/branch is the
    step contract ``{"substrate", "product", "enzymes", "rhea_id"}`` over backbone (non-currency)
    participants. The longest source->sink walk is the main chain (``steps``); leftover clean
    edges (extra branch consumers, disconnected pieces) go to ``branches``; reactions without a
    single clean backbone substrate/product, plus any cycles/gaps, are described in ``notes``."""
    if not reactions:
        return {"steps": [], "branches": [], "notes": "No reactions provided."}

    currency = currency_metabolites(reactions)

    edges = []          # clean single substrate -> single product backbone edges
    unclean = []        # reactions that are not a clean single backbone edge
    for reaction in reactions:
        b_subs = [p for p in (reaction.get("substrates") or []) if p.get("chebi") not in currency]
        b_prods = [p for p in (reaction.get("products") or []) if p.get("chebi") not in currency]
        if len(b_subs) == 1 and len(b_prods) == 1:
            edges.append({
                "substrate": b_subs[0], "product": b_prods[0],
                "substrate_chebi": b_subs[0].get("chebi"),
                "product_chebi": b_prods[0].get("chebi"),
                "enzymes": reaction.get("enzymes") or [],
                "rhea_id": reaction.get("rhea_id"),
            })
        else:
            unclean.append({"reaction": reaction, "b_subs": b_subs, "b_prods": b_prods})

    notes = []

    # Choose the main chain: the longest walk from a backbone source (a substrate that is never
    # a backbone product). If every backbone metabolite is produced (pure cycle), fall back to
    # walking from each edge's substrate so we still emit something and can flag the cycle.
    out_edges = defaultdict(list)
    for j, e in enumerate(edges):
        out_edges[e["substrate_chebi"]].append(j)

    produced = {e["product_chebi"] for e in edges}
    source_chebis = [e["substrate_chebi"] for e in edges if e["substrate_chebi"] not in produced]
    # de-duplicate preserving first-seen order (deterministic tie-break = input order)
    seen = set()
    ordered_sources = [c for c in source_chebis if not (c in seen or seen.add(c))]

    start_chebis = ordered_sources if ordered_sources else [e["substrate_chebi"] for e in edges]
    if edges and not ordered_sources:
        notes.append("No backbone source found — the connected reactions form a cycle; "
                     "ordering is arbitrary and may be incomplete.")

    best_path = []
    for chebi in start_chebis:
        path = _longest_walk(chebi, out_edges, edges)
        if len(path) > len(best_path):
            best_path = path

    steps = [_step(edges[j]) for j in best_path]

    # Everything not on the main chain: leftover clean edges become branches; classify each as a
    # branch point off the chain or a disconnected gap, honestly.
    main_idx = set(best_path)
    main_nodes = set()
    for j in best_path:
        main_nodes.add(edges[j]["substrate_chebi"])
        main_nodes.add(edges[j]["product_chebi"])

    branches = []
    branch_points, disconnected = set(), 0
    for j, e in enumerate(edges):
        if j in main_idx:
            continue
        branches.append(_step(e))
        if e["substrate_chebi"] in main_nodes or e["product_chebi"] in main_nodes:
            branch_points.add(e["substrate_chebi"] if e["substrate_chebi"] in main_nodes
                              else e["product_chebi"])
        else:
            disconnected += 1

    # Reactions that were not a clean single backbone edge (0 or >1 backbone participants):
    # reduce to a step shape (first participant, or None) and flag — never fabricate a chain.
    for u in unclean:
        b_subs, b_prods = u["b_subs"], u["b_prods"]
        branches.append({
            "substrate": b_subs[0] if b_subs else None,
            "product": b_prods[0] if b_prods else None,
            "enzymes": u["reaction"].get("enzymes") or [],
            "rhea_id": u["reaction"].get("rhea_id"),
        })

    # Assemble honest notes.
    if steps:
        notes.append(f"Main chain: {len(steps)} step(s).")
    elif edges:
        notes.append("Could not order the reactions into a chain.")
    if branch_points:
        notes.append("Branch point(s) at " + ", ".join(sorted(branch_points))
                     + " — metabolite consumed by more than one reaction.")
    if disconnected:
        notes.append(f"{disconnected} reaction(s) do not connect to the main chain "
                     "(gap / disconnected — no shared backbone metabolite; link not invented).")
    if unclean:
        notes.append(f"{len(unclean)} reaction(s) lack a single clean backbone substrate/product "
                     "(all-currency or multi-substrate) and were set aside.")

    return {"steps": steps, "branches": branches, "notes": " ".join(notes)}
