/**
 * KatalistSeek API client — the single fetch layer the frontend talks to.
 *
 * Two modes, one flag:
 *   • MOCK (default)  — returns the fixtures below. The UI runs with zero backend, which is how
 *                       it renders in the design tool and offline. Great for building UI.
 *   • LIVE            — set BASE (or call configure({baseUrl})) to your FastAPI origin, e.g.
 *                       "http://localhost:8000/api/v1", and every call hits the real grounded core.
 *
 * The response shapes match webapp/API_CONTRACT.md exactly, so switching MOCK→LIVE changes no
 * frontend code. Jobs use create→poll: startRank(), then pollJob(id) until status is done|error;
 * pollUntilDone() wraps that loop for you.
 *
 * THE ONE RULE is preserved on the wire — the client never fabricates identifiers; in LIVE mode it
 * only forwards what the API sent, and the MOCK fixtures are clearly labelled sample data.
 */

let BASE = null;           // null => MOCK mode. Set to an /api/v1 origin for LIVE.
let POLL_MS = 1500;
let ID_TOKEN = null;   // Firebase ID token; attached to LIVE requests when present.

// Set at deploy time (Task 7) to the Cloud Run service URL, e.g. "https://katalistseek-api-xxxx.run.app/api/v1".
const PROD_API = "https://katalistseek-api-277071056102.europe-west1.run.app/api/v1";

export function configure({ baseUrl = null, pollMs = 1500 } = {}) {
  if (baseUrl === "auto") {
    const h = location.hostname;
    const local = h === "localhost" || h === "127.0.0.1" || location.protocol === "file:";
    baseUrl = local ? "http://localhost:8000/api/v1" : PROD_API;
  }
  BASE = baseUrl;
  POLL_MS = pollMs;
}
export const isLive = () => !!BASE;
export function setIdToken(token) { ID_TOKEN = token || null; }

// When a target came from a clicked analogue we already hold its grounded SMILES — send it so the
// backend uses the structure directly instead of re-resolving the (often InChIKey/ID) name.
const withMol = (base, mol) => (mol && mol.smiles) ? { ...base, smiles: mol.smiles, label: mol.label } : base;

async function req(method, path, body) {
  if (!BASE) return mock(method, path, body);          // MOCK
  const headers = {};
  if (body) headers["Content-Type"] = "application/json";
  if (ID_TOKEN) headers["Authorization"] = "Bearer " + ID_TOKEN;
  const res = await fetch(BASE + path, {
    method,
    headers: Object.keys(headers).length ? headers : undefined,
    body: body ? JSON.stringify(body) : undefined,
  });
  const data = await res.json().catch(() => ({}));
  if (!res.ok) {
    const e = data && data.error ? data.error : { code: "http_" + res.status, message: res.statusText };
    throw Object.assign(new Error(e.message), { code: e.code, status: res.status });
  }
  return data;
}

// ---- Sync endpoints -------------------------------------------------------
export const resolve    = (name, mol = null)            => req("POST", "/resolve", withMol({ name }, mol));
export const runMode1   = (name, mol = null)            => req("POST", "/mode1/run", withMol({ name }, mol));
export const enzymeSearch = (q)             => req("GET", `/enzyme/search?q=${encodeURIComponent(q)}`);
export const enzymeDossier = (accession)    => req("GET", `/enzyme/${encodeURIComponent(accession)}`);
export const literature = (q, keywords = "", patents = false) => req("GET", `/literature?q=${encodeURIComponent(q)}&keywords=${encodeURIComponent(keywords)}&patents=${patents ? "true" : "false"}`);
export const guide      = ()                => req("GET", "/guide");
// Depiction: return an <img>-able SVG URL when LIVE, else null (mock shows the placeholder).
export const depictMolecule = (smiles, w = 320, h = 240, mcs = "") =>
  (BASE && smiles) ? `${BASE}/depict/molecule?smiles=${encodeURIComponent(smiles)}&w=${w}&h=${h}${mcs ? `&mcs=${encodeURIComponent(mcs)}` : ""}` : null;
export const depictReaction = (rheaId, w = 560, h = 200) =>
  (BASE && rheaId) ? `${BASE}/depict/reaction?rhea_id=${encodeURIComponent(rheaId)}&w=${w}&h=${h}` : null;
// Core transformation (reactant -> product) from two grounded SMILES — e.g. native substrate -> analog.
export const depictReactionCore = (reactant, product, w = 460, h = 190) =>
  (BASE && reactant && product) ? `${BASE}/depict/reaction-core?reactant=${encodeURIComponent(reactant)}&product=${encodeURIComponent(product)}&w=${w}&h=${h}` : null;
export const depictEnzymeReaction = (accession, w = 480, h = 200) =>
  (BASE && accession) ? `${BASE}/depict/enzyme-reaction?accession=${encodeURIComponent(accession)}&w=${w}&h=${h}` : null;
export const cacheStatus = ()               => req("GET", "/cache");
export const cacheClear = ()                => req("DELETE", "/cache");
export const meQuota    = ()                => req("GET", "/me/quota");
export const submitFeedback = (text, email = "", page = "") => req("POST", "/feedback", { text, email, page });

// ---- Job endpoints (create -> poll) ---------------------------------------
export const startRank      = (name, backend = "local", mol = null) => req("POST", "/jobs/rank", withMol({ name, backend }, mol));
export const startPocket    = (name, mol = null)                    => req("POST", "/jobs/pocket", withMol({ name }, mol));
export const startPocketHomolog = (body)                          => req("POST", "/jobs/pocket-homolog", body);
export const startBlast     = (body)                              => req("POST", "/jobs/blast", body);
export const startMsa       = (body)                              => req("POST", "/jobs/msa", body);
export const startVolumes   = (body)                              => req("POST", "/jobs/volumes", body);
export const startSubstrate = (body)                              => req("POST", "/jobs/substrate-scope", body);
export const startDomains   = (body)                              => req("POST", "/jobs/domains", body);
export const startInterpretation = (body)                         => req("POST", "/jobs/interpretation", body);
export const startEnzymePocket   = (body)                         => req("POST", "/jobs/enzyme-pocket", body);
export const startMode2Discovery = (body)                         => req("POST", "/jobs/mode2-discovery", body);
export const startFamilyPockets  = (body)                         => req("POST", "/jobs/family-pockets", body);
export const startPocketRank     = (body)                         => req("POST", "/jobs/pocket-rank", body);
export const startDiscovery = (name, backend = "local", max = 25, mol = null) => req("POST", `/jobs/discovery?max_analogues=${max}`, withMol({ name, backend }, mol));
export const startDiscoveryReason = (body)                        => req("POST", "/jobs/discovery/reason", body);
export const startPathway   = (body)                              => req("POST", "/jobs/pathway", body);
export const pollJob        = (jobId)                             => req("GET", `/jobs/${jobId}`);

/** Poll a job until it finishes. Resolves with `result`, rejects on status:error.
 *  onProgress(label) fires on each poll with the job's human progress string. */
export async function pollUntilDone(jobId, onProgress) {
  for (;;) {
    const j = await pollJob(jobId);
    if (onProgress && j.progress) onProgress(j.progress);
    if (j.status === "done") return j.result;
    if (j.status === "error") throw Object.assign(new Error(j.error || "job failed"), { code: "job_error" });
    await new Promise((r) => setTimeout(r, POLL_MS));
  }
}

// ===========================================================================
//  MOCK fixtures — sample data only (naringenin), matching API_CONTRACT.md.
//  Used when BASE is null. Clearly not grounded output; labelled as sample.
// ===========================================================================
const P = (source, record_id, url) => ({ source, record_id, url, retrieved_at: "2026-07-15T10:22:01Z" });
const C = (value, grounding, prov) => ({ value, grounding, provenance: prov });

const MOCK_MODE1 = {
  target: "naringenin", grounded: true,
  message: "Resolved via PubChem; gated by COCONUT; 3 producing reactions, 7 candidate enzymes. (sample data)",
  smiles: C("C1[C@@H](Oc2cc(O)cc(O)c2C1=O)c1ccc(O)cc1", "grounded", P("PubChem", "CID 932", "https://pubchem.ncbi.nlm.nih.gov/compound/932")),
  natural_signal: { label: "natural", color: "#1a7f37", organisms: ["Citrus × paradisi", "Citrus unshiu", "Prunus persica"] },
  np_note: "Reported in flavonoid-producing plants — has a biosynthetic precursor, so a route search is warranted.",
  candidates: [
    { rhea_id: "RHEA:44848", reaction_equation: "(2S)-naringenin chalcone = (2S)-naringenin", rhea_url: "https://www.rhea-db.org/rhea/44848",
      protein_name: "Chalcone--flavonoid isomerase 1", organism: "Medicago sativa", grounding: "grounded", reviewed: true,
      accession: C("P28012", "grounded", P("UniProt", "P28012", "https://www.uniprot.org/uniprotkb/P28012/entry")), ec: C("5.5.1.6", "grounded", P("Rhea", "5.5.1.6", "#")) },
    { rhea_id: "RHEA:44848", reaction_equation: "(2S)-naringenin chalcone = (2S)-naringenin", rhea_url: "https://www.rhea-db.org/rhea/44848",
      protein_name: "Chalcone isomerase", organism: "Petunia × hybrida", grounding: "grounded", reviewed: true,
      accession: C("P11651", "grounded", P("UniProt", "P11651", "#")), ec: C("5.5.1.6", "grounded", P("Rhea", "5.5.1.6", "#")) },
    { rhea_id: "RHEA:44848", reaction_equation: "(2S)-naringenin chalcone = (2S)-naringenin", rhea_url: "https://www.rhea-db.org/rhea/44848",
      protein_name: "Probable chalcone--flavonoid isomerase 3", organism: "Arabidopsis thaliana", grounding: "inferred", reviewed: false,
      accession: C("Q9SYM5", "inferred", P("UniProt", "Q9SYM5", "#")), ec: C("5.5.1.6", "grounded", P("Rhea", "5.5.1.6", "#")) },
    { rhea_id: "RHEA:19093", reaction_equation: "(2S)-naringenin + 2-oxoglutarate + O2 = (2R,3R)-dihydrokaempferol + succinate + CO2", rhea_url: "https://www.rhea-db.org/rhea/19093",
      protein_name: "Naringenin,2-oxoglutarate 3-dioxygenase", organism: "Petunia × hybrida", grounding: "grounded", reviewed: true,
      accession: C("P51091", "grounded", P("UniProt", "P51091", "#")), ec: C("1.14.11.9", "grounded", P("Rhea", "1.14.11.9", "#")) },
  ],
  enzymeless_reactions: [
    { rhea_id: "RHEA:71007", equation: "a chalcone + [reduced NADPH] = a flavanone + NADP+", rhea_url: "https://www.rhea-db.org/rhea/71007", ec: C("1.3.1.-", "grounded", P("Rhea", "1.3.1.-", "#")) },
  ],
};

const MOCK_RANK = {
  ranking_error: null,
  reactions: [
    { relevance: { tier: "on-pathway", role: "committed ring-closure step",
        rationale: "The committed ring-closure that forms the flavanone scaffold directly — the terminal, target-forming step of flavonoid biosynthesis.",
        reasoning: { model: "llama3.1:8b" } },
      members: MOCK_MODE1.candidates.filter((c) => c.rhea_id === "RHEA:44848") },
    { relevance: { tier: "peripheral", role: "tailoring step, not the core route",
        rationale: "Consumes the target rather than forming it — a downstream tailoring hydroxylation.",
        reasoning: { model: "llama3.1:8b" } },
      members: MOCK_MODE1.candidates.filter((c) => c.rhea_id === "RHEA:19093") },
  ],
};

const MOCK_BLAST = {
  err: null, coherent: true, best_identity: 72.4, min_members: 6, min_identity: 50,
  hits: [
    { accession: "P28012", reviewed: true, identity: 100.0, evalue: "0.0e+00", protein_name: "Chalcone--flavonoid isomerase 1", organism: "Medicago sativa" },
    { accession: "P41088", reviewed: true, identity: 72.4, evalue: "3.1e-88", protein_name: "Chalcone--flavonoid isomerase", organism: "Phaseolus vulgaris" },
    { accession: "P11651", reviewed: true, identity: 58.9, evalue: "2.7e-64", protein_name: "Chalcone isomerase", organism: "Petunia × hybrida" },
    { accession: "Q9SYM5", reviewed: false, identity: 54.2, evalue: "8.9e-59", protein_name: "Probable CHI 3", organism: "Arabidopsis thaliana" },
    { accession: "A0A0B2", reviewed: false, identity: 51.7, evalue: "4.2e-55", protein_name: "Chalcone isomerase family", organism: "Glycine max" },
  ],
  members: [
    { accession: "P41088", organism: "Phaseolus vulgaris", protein_name: "Chalcone--flavonoid isomerase" },
    { accession: "P11651", organism: "Petunia × hybrida", protein_name: "Chalcone isomerase" },
  ],
};
const MOCK_MSA = {
  err: null, raw: "CLUSTAL O sample alignment\n…", alignment_url: "#", alignment_source: "Clustal Omega", has_pocket: true,
  conservation: {
    labels: ["T48", "Y106"], counts: [2, 2], n_members: 2,
    rows: [
      { organism: "M. sativa", accession: "P28012", cells: [ { left: "FVA", center: "T", right: "GIY", conserved: true }, { left: "GKE", center: "Y", right: "SEK", conserved: true } ] },
      { organism: "P. vulgaris", accession: "P41088", cells: [ { left: "FVA", center: "T", right: "GIY", conserved: true }, { left: "GKE", center: "Y", right: "SEK", conserved: true } ] },
      { organism: "P. × hybrida", accession: "P11651", cells: [ { left: "YVA", center: "T", right: "GVY", conserved: true }, { left: "GKE", center: "Y", right: "SEK", conserved: true } ] },
    ],
  },
  msa: { alignment: {}, order: [], organisms: {}, pocket_residues: [{ position: 48, amino_acid: "T" }] },
};
const MOCK_VOLUMES = {
  err: null, descriptors: [
    { organism: "M. sativa", accession: "P28012", is_seed: true, volume: 612.4, hydrophobicity: 28.1, polarity: 14.6, druggability: 0.82, polar_sasa: 194.6, apolar_sasa: 433.4, anchored: "4/4", source: "AF-P28012-F1" },
    { organism: "P. vulgaris", accession: "P41088", is_seed: false, volume: 598.7, hydrophobicity: 27.4, polarity: 15.1, druggability: 0.79, polar_sasa: 202.2, apolar_sasa: 407.0, anchored: "4/4", source: "AF-P41088-F1" },
    { organism: "P. × hybrida", accession: "P11651", is_seed: false, volume: 641.9, hydrophobicity: 26.0, polarity: 16.8, druggability: 0.74, polar_sasa: 262.5, apolar_sasa: 595.6, anchored: "3/4", source: "AF-P11651-F1" },
  ],
};
const MOCK_SUBSTRATE = {
  err: null, skipped: 0, rows: [
    { organism: "M. sativa", is_seed: true, relation: "seed", reaction: "naringenin chalcone = naringenin", ec: "5.5.1.6" },
    { organism: "P. vulgaris", is_seed: false, relation: "same", reaction: "naringenin chalcone = naringenin", ec: "5.5.1.6" },
    { organism: "A. thaliana", is_seed: false, relation: "differs", reaction: "isoliquiritigenin = liquiritigenin", ec: "5.5.1.6" },
  ],
};
// Illustrative only. PF02431 (Chalcone-flavanone isomerase) is the one Pfam accession grounded via
// a live InterPro call this session (P41088 -> PF02431); accessions reuse MOCK_BLAST's. No invented
// identifiers (THE ONE RULE): the "differs" row shows a member LACKING the grounded domain, so no
// second Pfam id is fabricated. In LIVE mode this whole shape comes from /jobs/domains.
const MOCK_DOMAINS = {
  err: null, rows: [
    { organism: "M. sativa", accession: "P28012", is_seed: true, architecture: "PF02431 (21–223)", length: 246, domains: [{ pfam_acc: "PF02431", name: "Chalcone-flavanone isomerase", start: 21, end: 223 }], verdict: "seed", missing: [], extra: [], error: null, source: "https://www.ebi.ac.uk/interpro/protein/UniProt/P28012/entry/pfam/" },
    { organism: "V. planifolia", accession: "O24540", is_seed: false, architecture: "PF00501 (37–409) → PF13193 (460–535)", length: 553, domains: [{ pfam_acc: "PF00501", name: "AMP-binding enzyme", start: 37, end: 409 }, { pfam_acc: "PF13193", name: "AMP-binding enzyme C-terminal domain", start: 460, end: 535 }], verdict: "differs", missing: ["PF02431"], extra: ["PF00501", "PF13193"], error: null, source: "https://www.ebi.ac.uk/interpro/protein/UniProt/O24540/entry/pfam/" },
    { organism: "A. thaliana", accession: "Q9SYM5", is_seed: false, architecture: "—", length: 228, domains: [], verdict: "differs", missing: ["PF02431"], extra: [], error: null, source: "https://www.ebi.ac.uk/interpro/protein/UniProt/Q9SYM5/entry/pfam/" },
    { organism: "P. vulgaris", accession: "P41088", is_seed: false, architecture: "PF02431 (21–223)", length: 246, domains: [{ pfam_acc: "PF02431", name: "Chalcone-flavanone isomerase", start: 21, end: 223 }], verdict: "identical", missing: [], extra: [], error: null, source: "https://www.ebi.ac.uk/interpro/protein/UniProt/P41088/entry/pfam/" },
  ],
};
const MOCK_ENZYME_POCKET = {
  err: null, accession: "P28012", tier: "grounded", template_accession: "P28012",
  note: "4 grounded UniProt pocket residues for P28012.",
  volume: 612.4, hydrophobicity: 28.1, druggability: 0.82,
  residues: [
    { position: 48, amino_acid: "Thr", role: "binding", plddt: 94.1, tier: "grounded" },
    { position: 106, amino_acid: "Tyr", role: "catalytic", plddt: 96.8, tier: "grounded" },
    { position: 113, amino_acid: "Asn", role: "binding", plddt: 89.5, tier: "inferred" },
  ],
};
const MOCK_M2DISC = {
  err: null, source: "seed reaction", rhea_id: "RHEA:44848", native_smiles: "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O",
  section1: [
    { name: "isoliquiritigenin", smiles: "O=C(/C=C/c1ccc(O)cc1)c1ccc(O)cc1O", coconut_url: "#", sim: 88, grounded: true,
      organisms: ["Glycyrrhiza glabra"], native_smiles: "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O",
      reactions: [ { rhea_id: "RHEA:45392", equation: "isoliquiritigenin = liquiritigenin", enzymes: [ { name: "Chalcone isomerase", accession: "P28012", organism: "Medicago sativa" } ] } ] },
  ],
  section2: [
    { name: "butein", smiles: "O=C(/C=C/c1ccc(O)c(O)c1)c1ccc(O)cc1O", coconut_url: "#", sim: 82, grounded: false, organisms: ["Butea monosperma"], native_smiles: "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O", reactions: [] },
  ],
};
const MOCK_FAMILY_POCKETS = { members: [
  { index: 0, accession: "P28012", protein_name: "CHI 1", organism: "M. sativa", is_seed: true, descriptors: { volume: 612.4, hydrophobicity: 28.1, druggability: 0.82 } },
  { index: 1, accession: "P41088", protein_name: "CHI 1", organism: "A. thaliana", is_seed: false, descriptors: { volume: 559.8, hydrophobicity: 47.7, druggability: 0.77 } },
] };
const MOCK_POCKET_RANK = { ok: true, model: "llama3.1:8b", reasoning: "The candidate is a moderate hydrophobic substrate; pocket [0] has ample volume, [1] is slightly tighter.",
  rows: [
    { index: 0, accession: "P28012", protein_name: "CHI 1", organism: "M. sativa", is_seed: true, descriptors: { volume: 612.4 }, score: 5, rationale: "pocket volume (612 Å³) comfortably fits the candidate; hydrophobicity matches" },
    { index: 1, accession: "P41088", protein_name: "CHI 1", organism: "A. thaliana", is_seed: false, descriptors: { volume: 559.8 }, score: 4, rationale: "slightly tighter but plausible" },
  ], skipped: [] };
const MOCK_INTERP = { ok: true, model: "llama3.1:8b",
  what_it_means: "Pocket volume and hydrophobicity describe how much room the active site offers and how it prefers to bind; druggability estimates how enclosed and ligand-friendly the cavity is.",
  what_family_shows: "The pocket is tightly conserved across all three orthologs (±7% volume), consistent with a shared substrate.",
  where_to_look: "The P. × hybrida pocket is slightly larger and less enclosed; if you need scope, start there." };

const MOCK_DISCOVERY = {
  refused: false,
  target_smiles: "O=C1CC(c2ccccc2)Oc2cc(O)cc(O)c21",   // pinocembrin
  message: "pinocembrin isn't in any reaction database, but it is one heavy-atom removed from naringenin, which is. (sample data)",
  section1: [
    { analog_name: "naringenin", analog_label: "naringenin", analog_url: "#",
      analog_smiles: "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c21", core_fraction: 0.94,
      delta_label: "+1 O", mcs_smarts: "", oligomer: false,
      product_reactions: [
        { rhea_id: "RHEA:44848", equation: "(2S)-naringenin chalcone = (2S)-naringenin",
          substrate_smiles: "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O", substrate_is_target: false,
          det_label: "possible — needs confirmation", det_color: "#57606a",
          ec: "5.5.1.6", ec_from_enzyme: false,
          enzymes: [{ name: "Chalcone--flavanone isomerase 1", accession: "P41088", url: "#" }],
          note: null, can_reason: true },
      ],
      substrate_reactions: [] },
    { analog_name: "(2S)-dihydrotricetin", analog_label: "(2S)-dihydrotricetin", analog_url: "#",
      analog_smiles: "O=C1CC(c2cc(O)c(O)c(O)c2)Oc2cc(O)cc(O)c21", core_fraction: 0.88,
      delta_label: "+3 O", mcs_smarts: "", oligomer: false,
      product_reactions: [
        { rhea_id: "RHEA:50051", equation: "a chalcone = a flavanone", substrate_smiles: null,
          substrate_is_target: false, det_label: "possible — needs confirmation", det_color: "#57606a",
          ec: null, ec_from_enzyme: false, enzymes: [], note: null, can_reason: false },
      ],
      substrate_reactions: [] },
  ],
  section2: [
    { analog_name: "sakuranetin", analog_label: "sakuranetin", analog_url: "#", analog_smiles: "COc1cc(O)c2c(=O)cc(-c3ccc(O)cc3)oc2c1", core_fraction: 0.83 },
    { analog_name: "eriodictyol", analog_label: "eriodictyol", analog_url: "#", analog_smiles: "O=C1CC(c2ccc(O)c(O)c2)Oc2cc(O)cc(O)c21", core_fraction: 0.80 },
    { analog_name: "homoeriodictyol", analog_label: "C16H14O6", analog_url: "#", analog_smiles: "COc1cc(C2CC(=O)c3c(O)cc(O)cc3O2)ccc1O", core_fraction: 0.77 },
  ],
};

const MOCK_DISC_REASON = { ok: true, compatible: "uncertain", confidence: "low",
  rationale: "(sample) The transformation is plausible on connectivity grounds, but the added hydroxyl sits near the reaction centre — a structural check is needed to confirm the enzyme tolerates it." };

const MOCK_POCKET = [
  { ec: "5.5.1.6", protein_name: "Chalcone isomerase", template_accession: "P28012", accession: "P28012",
    accession_url: "https://www.uniprot.org/uniprotkb/P28012/entry",
    structure_url: "https://alphafold.ebi.ac.uk/entry/P28012", structure_record: "P28012",
    members: [ { accession: "P28012" } ],
    pocket: { tier: "grounded", plddt_mean: 91.3, structure: { provenance: P("AlphaFold", "AF-P28012-F1", "#") },
      residues: [
        { position: 48, amino_acid: "Thr", role: "binding", plddt: 94.1, tier: "grounded" },
        { position: 106, amino_acid: "Tyr", role: "catalytic", plddt: 96.8, tier: "grounded" },
        { position: 113, amino_acid: "Asn", role: "binding", plddt: 89.5, tier: "inferred" },
        { position: 190, amino_acid: "Thr", role: "site", plddt: 62.4, tier: "inferred" },
      ],
      volume: 612.4, hydrophobicity: 28.1, druggability: 0.82,
      note: "Low-confidence positions (pLDDT < 70) are flagged amber — Thr190 here. Residues come from live UniProt / M-CSA calls; no LLM runs in this view." } },
];

const MOCK_POCKET_HOMOLOG = {
  ec: null, protein_name: "Chalcone isomerase 1B-2", accession: "P28012", template_accession: "P28012",
  accession_url: "https://www.uniprot.org/uniprotkb/P28012/entry",
  structure_url: "https://alphafold.ebi.ac.uk/entry/P28012", structure_record: "P28012",
  pocket: { tier: "grounded", structure: { provenance: P("AlphaFold", "AF-P28012-F1", "#") },
    residues: [
      { position: 48, amino_acid: "Thr", role: "binding", plddt: 93.2, tier: "grounded" },
      { position: 106, amino_acid: "Tyr", role: "catalytic", plddt: 95.9, tier: "grounded" },
    ],
    volume: 588.0, hydrophobicity: 31.4, druggability: 0.79,
    note: "Homologue pocket resolved from grounded UniProt annotations. (sample data)" } };

const MOCK_ENZYME_DOSSIER = {
  accession: "P28012", protein_name: "Chalcone--flavonoid isomerase 1", organism: "Medicago sativa",
  ec: "5.5.1.6", sequence_length: 223, reviewed: true,
  reactions: [
    { equation: "(2S)-naringenin chalcone = (2S)-naringenin", rhea_id: "RHEA:44848" },
    { equation: "isoliquiritigenin = liquiritigenin", rhea_id: "RHEA:45392" },
  ],
};

const MOCK_LITERATURE = {
  total: 42,
  results: [
    { title: "Structural basis of substrate selectivity in plant chalcone isomerases", authors: "Ngaki M. et al.", journal: "Nature", year: 2012, url: "#", open_access: true, abstract: "The crystal structure reveals an active-site architecture that positions the substrate for stereospecific intramolecular cyclisation…" },
    { title: "Engineering chalcone isomerase for expanded flavonoid biosynthesis", authors: "Waki T. et al.", journal: "Plant Cell", year: 2020, url: "#", open_access: false, abstract: null },
    { title: "A non-catalytic chalcone isomerase-fold protein in Humulus lupulus", authors: "Ban Z. et al.", journal: "PNAS", year: 2018, url: "#", open_access: false, abstract: null },
  ],
};

// Mode 3 (Pathway) — 2-step flavonoid slice, every identifier live-verified this session
// (UniProt/Rhea/PubChem), not carried over from MOCK_MODE1's stale RHEA:44848/RHEA:19093/
// P51091 (those turned out, on live re-check, to resolve to unrelated reactions/enzymes —
// a pre-existing bug in that older fixture, left alone here since it's out of this task's
// scope; see the Task 5 report). Step 1: naringenin chalcone -> (2S)-naringenin via chalcone
// isomerase (RHEA:79891, EC 5.5.1.6, UniProt P41088). Step 2: naringenin -> dihydrokaempferol
// via flavanone 3-hydroxylase (RHEA:61084, EC 1.14.11.9, UniProt Q07512). SMILES/ChEBI/EC/
// accessions/Rhea ids all confirmed live this session (PubChem CIDs 5280960/439246/122850;
// naringenin-chalcone SMILES also pinned in CLAUDE.md).
const MOCK_PATHWAY = {
  source: "rhea", pathway: "naringenin chalcone → naringenin → dihydrokaempferol (sample slice)",
  organism: "mixed sources (see each step's enzyme)", seed_accession: "P41088",
  notes: "Illustrative sample data — a short, fully-grounded 2-step flavonoid slice, not a full documented pathway walk. (sample data)",
  error: null,
  steps: [
    { substrate: { chebi: "CHEBI:15413", name: "2',4,4',6'-tetrahydroxychalcone (naringenin chalcone)", smiles: "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O" },
      product: { chebi: "CHEBI:17846", name: "(2S)-naringenin", smiles: "C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O" },
      enzymes: [ { accession: "P41088", name: "Chalcone--flavanone isomerase 1", ec: "5.5.1.6", url: "https://www.uniprot.org/uniprotkb/P41088/entry" } ],
      rhea_id: "RHEA:79891", link: "exact" },
    { substrate: { chebi: "CHEBI:17846", name: "(2S)-naringenin", smiles: "C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O" },
      product: { chebi: "CHEBI:15401", name: "(2R,3R)-dihydrokaempferol", smiles: "C1=CC(=CC=C1[C@@H]2[C@H](C(=O)C3=C(C=C(C=C3O2)O)O)O)O" },
      enzymes: [ { accession: "Q07512", name: "Flavonol synthase/flavanone 3-hydroxylase", ec: "1.14.11.9", url: "https://www.uniprot.org/uniprotkb/Q07512/entry" } ],
      rhea_id: "RHEA:61084", link: "exact" },
  ],
  branches: [],
};

function mock(method, path, _body) {
  const delay = (v) => new Promise((r) => setTimeout(() => r(v), 350));   // feel of a network hop
  if (path === "/resolve") return delay((({ candidates, enzymeless_reactions, ...rest }) => rest)(MOCK_MODE1));
  if (path === "/mode1/run") return delay(MOCK_MODE1);
  if (path === "/jobs/rank") return delay({ job_id: "mock-rank" });
  if (path === "/jobs/pocket-homolog") return delay({ job_id: "mock-phom" });
  if (path.startsWith("/jobs/mock-phom")) return delay({ job_id: "mock-phom", kind: "pocket_homolog", status: "done", result: MOCK_POCKET_HOMOLOG });
  if (path === "/jobs/pocket") return delay({ job_id: "mock-pocket" });
  if (path === "/jobs/blast") return delay({ job_id: "mock-blast" });
  if (path === "/jobs/msa") return delay({ job_id: "mock-msa" });
  if (path === "/jobs/volumes") return delay({ job_id: "mock-volumes" });
  if (path === "/jobs/substrate-scope") return delay({ job_id: "mock-substrate" });
  if (path === "/jobs/domains") return delay({ job_id: "mock-domains" });
  if (path === "/jobs/interpretation") return delay({ job_id: "mock-interp" });
  if (path === "/jobs/enzyme-pocket") return delay({ job_id: "mock-enzpocket" });
  if (path === "/jobs/mode2-discovery") return delay({ job_id: "mock-m2disc" });
  if (path === "/jobs/family-pockets") return delay({ job_id: "mock-fampockets" });
  if (path === "/jobs/pocket-rank") return delay({ job_id: "mock-pocketrank" });
  if (path.startsWith("/jobs/discovery/reason")) return delay({ job_id: "mock-discreason" });
  if (path.startsWith("/jobs/discovery")) return delay({ job_id: "mock-discovery" });
  if (path === "/jobs/pathway") return delay({ job_id: "mock-pathway" });
  if (path.startsWith("/jobs/mock-pathway")) return delay({ job_id: "mock-pathway", kind: "pathway", status: "done", result: MOCK_PATHWAY });
  if (path.startsWith("/jobs/mock-rank")) return delay({ job_id: "mock-rank", kind: "rank", status: "done", result: MOCK_RANK });
  if (path.startsWith("/jobs/mock-blast")) return delay({ job_id: "mock-blast", kind: "blast", status: "done", result: MOCK_BLAST });
  if (path.startsWith("/jobs/mock-msa")) return delay({ job_id: "mock-msa", kind: "msa", status: "done", result: MOCK_MSA });
  if (path.startsWith("/jobs/mock-volumes")) return delay({ job_id: "mock-volumes", kind: "volumes", status: "done", result: MOCK_VOLUMES });
  if (path.startsWith("/jobs/mock-substrate")) return delay({ job_id: "mock-substrate", kind: "substrate", status: "done", result: MOCK_SUBSTRATE });
  if (path.startsWith("/jobs/mock-domains")) return delay({ job_id: "mock-domains", kind: "domains", status: "done", result: MOCK_DOMAINS });
  if (path.startsWith("/jobs/mock-interp")) return delay({ job_id: "mock-interp", kind: "interpretation", status: "done", result: MOCK_INTERP });
  if (path.startsWith("/jobs/mock-enzpocket")) return delay({ job_id: "mock-enzpocket", kind: "enzyme_pocket", status: "done", result: MOCK_ENZYME_POCKET });
  if (path.startsWith("/jobs/mock-m2disc")) return delay({ job_id: "mock-m2disc", kind: "mode2_discovery", status: "done", result: MOCK_M2DISC });
  if (path.startsWith("/jobs/mock-fampockets")) return delay({ job_id: "mock-fampockets", kind: "family_pockets", status: "done", result: MOCK_FAMILY_POCKETS });
  if (path.startsWith("/jobs/mock-pocketrank")) return delay({ job_id: "mock-pocketrank", kind: "pocket_rank", status: "done", result: MOCK_POCKET_RANK });
  if (path.startsWith("/jobs/mock-discreason")) return delay({ job_id: "mock-discreason", kind: "discovery_reason", status: "done", result: MOCK_DISC_REASON });
  if (path.startsWith("/jobs/mock-discovery")) return delay({ job_id: "mock-discovery", kind: "discovery", status: "done", result: MOCK_DISCOVERY });
  if (path.startsWith("/jobs/mock-pocket")) return delay({ job_id: "mock-pocket", kind: "pocket", status: "done", result: MOCK_POCKET });
  if (path.startsWith("/jobs/")) return delay({ job_id: path.split("/").pop(), kind: "job", status: "done", result: {} });
  if (path === "/cache") return delay({ entries: 128, bytes: 13002342 });
  if (method === "DELETE" && path === "/cache") return delay({ entries: 0, bytes: 0 });
  if (method === "GET" && path === "/me/quota")
    return delay({ limit: 2, usage: { rank: 0, pocketRank: 0, interpretation: 0, discoveryReason: 0 } });
  if (method === "POST" && path === "/feedback") return delay({ ok: true, stored: false });
  if (path.startsWith("/enzyme/search")) return delay({ candidates: [
    { accession: C("P28012", "grounded", P("UniProt", "P28012", "#")), protein_name: "Chalcone--flavonoid isomerase 1", ec: C("5.5.1.6", "grounded"), organism: "Medicago sativa", reviewed: true },
    { accession: C("P11651", "grounded", P("UniProt", "P11651", "#")), protein_name: "Chalcone isomerase", ec: C("5.5.1.6", "grounded"), organism: "Petunia × hybrida", reviewed: true } ] });
  if (path.startsWith("/enzyme/")) return delay(MOCK_ENZYME_DOSSIER);
  if (path.startsWith("/literature")) return delay(MOCK_LITERATURE);
  if (path === "/guide") return delay(MOCK_GUIDE);
  return delay({});
}

const MOCK_GUIDE = {
  tagline: "A grounded, provenance-tagged reasoning layer over fragmented enzyme and reaction databases. It retrieves and reasons — it does not predict.",
  one_rule: "Never emit an EC number, accession, or catalytic residue that was not returned by a live database call. Every biological claim carries a provenance handle back to the exact record that produced it. If retrieval fails, KatalistSeek says so and stops — it never fills the gap from memory.",
  sources: [
    { name: "PubChem", url: "#", provides: "Molecule name → canonical SMILES." },
    { name: "COCONUT", url: "#", provides: "Natural-product gate & structural analogs." },
    { name: "Rhea", url: "#", provides: "Curated reactions and their EC numbers." },
    { name: "UniProt", url: "#", provides: "Enzyme sequences, annotations, BLAST homologues." },
    { name: "AlphaFold DB", url: "#", provides: "Predicted 3D structures & pocket residues." },
    { name: "M-CSA", url: "#", provides: "Curated catalytic mechanisms, where they exist." },
  ],
  pages: [],
  badges: [
    { label: "grounded", color: "#1a7f37", meaning: "came straight from a live database record." },
    { label: "inferred — by homology", color: "#bf8700", meaning: "carried over from a sequence relative, not directly observed." },
    { label: "unknown", color: "#57606a", meaning: "retrieval did not resolve this; shown as unknown, never guessed." },
  ],
};
