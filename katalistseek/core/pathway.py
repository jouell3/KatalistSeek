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


# ---------------------------------------------------------------------------------------------
# Universal-cofactor structural currency FILTER (root cause 2).
#
# These SMILES are a small reference set of the ubiquitous cofactors that behave as *currency*
# in essentially every pathway. We recognise them by STRUCTURE (InChIKey connectivity block /
# a CoA substructure) so they are stripped from the drawn backbone even when a narrow, single-
# organism pathway mentions them only once or twice (below the degree threshold). This is a
# COMPUTED CURRENCY FILTER — well-known chemistry used to exclude currency metabolites from the
# backbone — NOT a biological claim: we never emit these as identifiers and never assert an
# EC/accession/residue from them, so THE ONE RULE is not in play (a computed InChIKey/structure
# currency set is grounded, not recalled). Reduction changes connectivity (aromatic pyridinium
# -> dihydropyridine), so NAD(P)+ and NAD(P)H are listed separately and matched independently.
_UNIVERSAL_COFACTOR_SMILES = {
    "ATP":   "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O",
    "ADP":   "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O",
    "AMP":   "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]1O",
    "NAD+":  "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "NADH":  "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
    "NADP+": "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "NADPH": "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
    "FAD":   "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])OP(=O)([O-])OC[C@H]4O[C@@H](n5cnc6c(N)ncnc65)[C@H](O)[C@@H]4O)c2cc1C",
    "FADH2": "Cc1cc2c(cc1C)N(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n3cnc4c(N)ncnc43)[C@H](O)[C@@H]1O)c1[nH]c(=O)[nH]c(=O)c1N2",
    "CoA":   "CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCS",
}

# The invariant CoA "business end" (cysteamine–pantothenate: HS/–S–…CCNC(=O)CCNC(=O)C(O)C(C)(C)CO)
# is present in free CoA and EVERY acyl-CoA thioester. Matching it catches malonyl-CoA AND
# coumaroyl-CoA in the chalcone-synthase condensation (both are currency) — leaving the
# non-CoA chalcone as the clean backbone product. A plain `S` matches thiol and thioester alike.
_COA_SUBSTRUCTURE_SMARTS = "SCCNC(=O)CCNC(=O)C(O)C(C)(C)CO"


def _connectivity_block(smiles):
    """InChIKey connectivity block (first 14 chars) of a SMILES: stereo- and charge-insensitive,
    so anomers/protonation states of one compound collapse to one key. ``None`` when the SMILES
    is missing/unparseable/InChI-less. Mirrors clients.coconut._connectivity_block."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        return Chem.MolToInchiKey(mol).split("-")[0]
    except Exception:
        return None


def _compute_cofactor_blocks():
    blocks = set()
    for smi in _UNIVERSAL_COFACTOR_SMILES.values():
        b = _connectivity_block(smi)
        if b:
            blocks.add(b)
    return blocks


_COFACTOR_BLOCKS = _compute_cofactor_blocks()          # computed once at import
_COA_PATTERN = Chem.MolFromSmarts(_COA_SUBSTRUCTURE_SMARTS)


def _is_universal_cofactor(smiles) -> bool:
    """True when the SMILES is one of the reference universal cofactors (by connectivity block)
    or carries the CoA substructure (free CoA or any acyl-CoA thioester). Structure-only; a
    computed currency filter, never a biological claim. Never raises."""
    if not smiles:
        return False
    if _connectivity_block(smiles) in _COFACTOR_BLOCKS:
        return True
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None and _COA_PATTERN is not None and mol.HasSubstructMatch(_COA_PATTERN):
        return True
    return False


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
    sub_keys = set()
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
        for part in (reaction.get("substrates") or []):
            sub_keys.add(_participant_key(part))

    # degree signal + inorganic (formula) signal: both fire unconditionally.
    currency = {chebi for chebi, deg in degree.items() if deg >= min_degree}
    currency |= {c for c, s in smiles_by_chebi.items() if _is_inorganic(s)}

    # Structural universal-cofactor signal, WITH a terminal-target exemption. A cofactor-anabolic
    # pathway (dephospho-CoA -> CoA) legitimately ends in a cofactor, and stripping that endpoint
    # guts the chain -- but a cofactor RELEASED as a byproduct (free CoA from chalcone synthase, ADP
    # from a kinase) is still currency. We exempt a cofactor from the strip only when it is a genuine
    # terminal target: it is never CONSUMED (product-only, by connectivity block) AND some reaction
    # produces it as that reaction's SOLE backbone product (no other non-currency co-product), so
    # stripping it would leave that step with nothing. A cofactor co-released alongside a real
    # backbone product is not exempt. Degree/inorganic detection above still applies unchanged.
    for chebi, smiles in smiles_by_chebi.items():
        if not _is_universal_cofactor(smiles):
            continue
        if (_connectivity_block(smiles) or chebi) in sub_keys or not _is_terminal_target(chebi, reactions):
            currency.add(chebi)
    return currency


def _is_terminal_target(chebi, reactions) -> bool:
    """True when ``chebi`` is produced by some reaction as that reaction's SOLE backbone product
    (every other product of that reaction is inorganic or a universal cofactor) — i.e. a genuine
    pathway endpoint whose step would be gutted if it were stripped, not a co-released cofactor
    byproduct. Caller already guarantees ``chebi`` is never consumed as a substrate."""
    for reaction in reactions:
        prods = reaction.get("products") or []
        if not any(p.get("chebi") == chebi for p in prods):
            continue
        co_products = [p for p in prods if p.get("chebi") != chebi]
        if not any(not _is_inorganic(p.get("smiles")) and not _is_universal_cofactor(p.get("smiles"))
                   for p in co_products):
            return True
    return False


def _participant_key(part) -> str:
    """The graph key for one participant: its InChIKey connectivity block (stereo/charge-
    insensitive, so anomers + protonation states of one compound share a key and the chain
    bridges the ChEBI-anomer boundary — root cause 1), falling back to the raw ChEBI id when
    the SMILES is missing/unparseable (a wildcard ChEBI class, no SMILES). The ChEBI id + name
    + SMILES are still carried on the participant for display; only the LINK uses this key."""
    block = _connectivity_block(part.get("smiles"))
    return block or part.get("chebi")


def _step(edge, link="exact") -> dict:
    """The step-contract shape emitted for a clean backbone edge (``substrate`` is ``None`` for a
    source half-edge — a de-novo entry whose only backbone participant is the product).

    ``link`` describes how this step's substrate joins the PRECEDING backbone step:
      * ``"exact"``      — the same ChEBI id on both sides of the join (a curated, confirmed link),
                            or a trivial/first-step join (no predecessor).
      * ``"structural"`` — the two joined participants carry DIFFERENT ChEBI ids that merely share
                            an InChIKey connectivity block (a stereo/anomer/protonation bridge). The
                            identity/stereochemistry is INFERRED, not confirmed — the honest label
                            for an epimer/enantiomer merge the block-bridge cannot distinguish."""
    return {"substrate": edge["substrate"], "product": edge["product"],
            "enzymes": edge["enzymes"], "rhea_id": edge["rhea_id"], "link": link}


def _longest_walk(start_key, out_edges, edges):
    """Longest simple path (list of edge indices) leaving ``start_key``. Simple: a backbone
    metabolite is visited at most once, so cycles terminate instead of looping forever."""
    best = []
    for idx in out_edges.get(start_key, ()):
        nxt = edges[idx]["product_key"]
        if nxt == start_key:                    # self-loop (e.g. an anomerisation): never extend
            continue
        # explore downstream, forbidding revisits of the two endpoints we already committed to
        tail = _walk_from(nxt, {start_key, nxt}, out_edges, edges)
        candidate = [idx] + tail
        if len(candidate) > len(best):
            best = candidate
    return best


def _walk_from(key, visited, out_edges, edges):
    best = []
    for idx in out_edges.get(key, ()):
        nxt = edges[idx]["product_key"]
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

    edges = []          # clean backbone edges, keyed on connectivity block (root cause 1)
    unclean = []        # reactions that are not a clean single backbone edge
    for reaction in reactions:
        b_subs = [p for p in (reaction.get("substrates") or []) if p.get("chebi") not in currency]
        b_prods = [p for p in (reaction.get("products") or []) if p.get("chebi") not in currency]
        if len(b_subs) == 1 and len(b_prods) == 1:
            edges.append({
                "substrate": b_subs[0], "product": b_prods[0],
                "substrate_key": _participant_key(b_subs[0]),
                "product_key": _participant_key(b_prods[0]),
                "substrate_chebi": b_subs[0].get("chebi"),
                "product_chebi": b_prods[0].get("chebi"),
                "enzymes": reaction.get("enzymes") or [],
                "rhea_id": reaction.get("rhea_id"),
            })
        elif len(b_subs) == 0 and len(b_prods) == 1:
            # source half-edge: a de-novo entry whose only backbone participant is the product
            # (all substrates are currency, e.g. chalcone synthase's two acyl-CoAs -> chalcone).
            # A per-edge sentinel key makes it a pure source that can BEGIN a chain (substrate=None)
            # and feed the next real edge -- the produced link is real (Rhea says so), not invented.
            edges.append({
                "substrate": None, "product": b_prods[0],
                "substrate_key": f"__source__{len(edges)}",
                "product_key": _participant_key(b_prods[0]),
                "substrate_chebi": None,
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
        out_edges[e["substrate_key"]].append(j)

    produced = {e["product_key"] for e in edges}
    source_keys = [e["substrate_key"] for e in edges if e["substrate_key"] not in produced]
    # de-duplicate preserving first-seen order (deterministic tie-break = input order)
    seen = set()
    ordered_sources = [c for c in source_keys if not (c in seen or seen.add(c))]

    start_keys = ordered_sources if ordered_sources else [e["substrate_key"] for e in edges]
    if edges and not ordered_sources:
        notes.append("No backbone source found — the connected reactions form a cycle; "
                     "ordering is arbitrary and may be incomplete.")

    best_path = []
    for key in start_keys:
        path = _longest_walk(key, out_edges, edges)
        if len(path) > len(best_path):
            best_path = path

    # Emit the main chain, labelling each step's substrate-side join. A join whose two participants
    # share only a connectivity block but carry DIFFERENT ChEBI ids is a STRUCTURAL (inferred)
    # bridge — an epimer/enantiomer/anomer merge the block-bridge cannot confirm — not a fabricated
    # confirmed step. The first step's join is trivially exact (no predecessor).
    steps = []
    prev_product_chebi = None
    for pos, j in enumerate(best_path):
        e = edges[j]
        if pos == 0:
            link = "exact"
        elif prev_product_chebi is not None and prev_product_chebi == e["substrate_chebi"]:
            link = "exact"
        else:
            link = "structural"
        steps.append(_step(e, link))
        prev_product_chebi = e["product_chebi"]
    structural_steps = sum(1 for s in steps if s["link"] == "structural")

    # Everything not on the main chain: leftover clean edges become branches; classify each as a
    # branch point off the chain or a disconnected gap, honestly. Membership uses the connectivity
    # KEY (so an anomer of a main-chain metabolite counts as connected), but the branch-point is
    # NAMED by its display ChEBI id.
    main_idx = set(best_path)
    main_nodes = set()
    for j in best_path:
        main_nodes.add(edges[j]["substrate_key"])
        main_nodes.add(edges[j]["product_key"])

    branches = []
    branch_points, disconnected = set(), 0
    for j, e in enumerate(edges):
        if j in main_idx:
            continue
        branches.append(_step(e))
        if e["substrate_key"] in main_nodes:
            branch_points.add(e["substrate_chebi"] or e["substrate_key"])
        elif e["product_key"] in main_nodes:
            branch_points.add(e["product_chebi"] or e["product_key"])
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
            "link": "exact",
        })

    # Assemble honest notes.
    if steps:
        notes.append(f"Main chain: {len(steps)} step(s).")
        if structural_steps:
            notes.append(f"{structural_steps} step(s) bridged by structure (different ChEBI ids "
                         "sharing a connectivity block — stereochemistry/identity not confirmed).")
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
