// 10-model: the results document and what is worked out from it once, for the views to draw.
// Every field of the document may be missing (an older run, a run in progress): what is missing shows as nothing.
// Nothing here changes a finding: tiers, ranks, joins and counts are the engine's own. Which rows a list holds is in 11-filter.

const LABELS = TIER_LABELS;
const EV_ORDER = ["P1", "P2", "P3", "P4"], EV_RANK = { P1: 1, P2: 2, P3: 3, P4: 4 };
const EV_DEF = {
  P1: ["P1 · Complete", "Both ends + TE/LTR scar or NHEJ, or ≥2 spanning long reads", "Gold-standard proof; non-viral Pass counts in Ageing v2."],
  P1a: ["P1a · Complete (TE/LTR scar)", "Both ends at element termini + matching TSD (short or long reads)", "Canonical transposition, by short or long reads."],
  P1b: ["P1b · Complete (NHEJ)", "Both ends resolved with clean end-joining (NHEJ) & spanning pairs, or ≥2 spanning long reads", "Integration without TE/LTR termini."],
  P2: ["P2 · Strong", "Both ends, ≥5 frags + ≥2 pairs, or 1 HiFi/duplex read", "Strong proof; non-viral Pass counts in Ageing v2."],
  P3: ["P3 · Moderate", "≥3 frags (≥2 split), 2 split + 1 pair, ≥5 pairs, or verified contig", "Enters Pass if clean; inspect reads for flank reach & geometry."],
  P4: ["P4 · Low", "Below proof floor (<35 bp reach, <2 split, or <5 pairs)", "Never enters Pass; Sub-threshold if clean, else excluded."],
};
const evTip = g => EV_DEF[g] ?? null;
const DEFAULT_TIERS = [
  { tier: 1, label: LABELS[1], rule: EV_DEF.P1[1] },
  { tier: 2, label: LABELS[2], rule: EV_DEF.P2[1] },
  { tier: 3, label: LABELS[3], rule: EV_DEF.P3[1] },
  { tier: 4, label: LABELS[4], rule: "Clean sparse P4 or random chance (E≥α)" },
  { tier: 5, label: LABELS[5], rule: "Ambiguous, compartment, control, or artifact" },
];
const WHERE = { exon: "exon", intron: "intron", intergenic: "between genes" };
const CONFIDENCE = { low: 0, medium: 1, high: 2 };
// Single source of truth for pipeline stages & run-chart jobs:
// stage: [badgeWord, shortLabel, jobKind, colorVar, priority, jobTitle, jobDesc]
const STAGE_DEF = {
  evidence:    ["calling",       "calling",  "evidence",    "var(--ink)",    0, "Calling sites",        "Calling split/pair, 5mC & MMseqs2 sites"],
  aligning:    ["mapping hits",  "map",      "recipient",   "var(--human)",  1, "Mapping donor hits",   "Placing donor-matching reads on human chromosomes"],
  saving:      ["saving CRAM",   "CRAM",     "save-cram",   "var(--ok)",     2, "Saving CRAM",          "Sorting, indexing, and moving kept .wra.cram/.crai and depth to archive"],
  human_align: ["hg38 align",    "hg38",     "human-align", "var(--k-bact)", 3, "Human align",          "Aligning reads to hg38 for 1-kb depth and dropping normal human pairs"],
  archiving:   ["human + CRAM",  "CRAM",     "archive",     "var(--ok)",     3, "Human align & CRAM",   "Legacy combined hg38 alignment and lossless CRAM archive step"],
  longread:    ["long-read",     "LR",       "longread",    "var(--t3)",     3, "Long-read scan",       "Aligning PacBio HiFi/ONT reads to hg38"],
  scanning:    ["donor scan",    "donor",    "scan",        "var(--donor)",  4, "Donor scan",           "Checking reads against the donor library and keeping candidate hits"],
  reading:     ["downloading",   "↓",        "download",    "var(--human)",  5, "Downloading",          "Fetching raw sequencing reads from the archive"],
  failed:      ["failed",        "! failed", null,          "var(--bad)",    6],
  done:        ["processed",     "done",     null,          "var(--ok)",     7],
  waiting:     ["queued",        "queued",   null,          "var(--line-2)", 8],
  queued:      ["queued",        "queued",   null,          "var(--line-2)", 8],
};
const STAGES = ["queued", "waiting", "reading", "scanning", "human_align", "saving", "archiving", "longread", "aligning", "evidence", "done"];
const STAGE_TO_JOB = Object.fromEntries(Object.entries(STAGE_DEF).filter(([, d]) => d[2]).map(([k, d]) => [k, d[2]]));
const JOBS = {
  ...Object.fromEntries(Object.entries(STAGE_DEF).filter(([, d]) => d[2]).map(([, d]) => [d[2], [d[5], d[2] === "download" ? "var(--line-2)" : d[3], d[6]]])),
  unpack: ["Unpacking", "var(--quiet)", "Extracting compressed read files"],
  "mm2-index": ["Building human index", "var(--edge)", "One-time hg38 minimap2 index used for human alignment"],
  index: ["Building genome index", "var(--edge)", "One-time search index for the reference genome"],
};
const stageInfo = st => STAGE_DEF[st] ?? [st || "", st || "", null, "var(--edge)", 9];
const stagePri = st => stageInfo(st)[4];
const stageColor = st => stageInfo(st)[3];
const stagePill = (st, pct, hasPct) => { const [w, p] = stageInfo(st); return st === "reading" || hasPct ? `${p} ${Math.round(pct)}%` : w; };
const isWaitingStage = e => Boolean(e && (e.stage === "waiting" || e.stage === "queued" || (typeof isQueuedDownload === "function" && isQueuedDownload(e)) || (!finite(e.pct) && /^waiting\b/i.test(String(e.note ?? "").trim()))));
const liveStageLine = (st, pct, hasPct, note) => `${st === "human_align" ? "hg38 align" : upper(stageInfo(st)[0])}${hasPct ? ` ${Math.round(pct)}%` : ""}${note ? ` (${String(note).replace(/^waiting (?:for )?/i, "")})` : ""}`;
function pctOf(each) {
  if (each?.stage === "waiting" || each?.stage === "queued") return null;
  if (finite(each?.pct)) return clamp(each.pct, 0, 100);
  const m = /(?<!\.)\b(\d+)\s*(?:of|\/)\s*(\d+)\b(?!\.)/.exec(each?.note ?? "");
  return m && Number(m[2]) > 0 ? clamp(100 * Number(m[1]) / Number(m[2]), 0, 100) : null;
}
function liveActivityItems() {
  const active = [], failed = [];
  const src = typeof liveStages !== "undefined" && liveStages.size
    ? [...liveStages.entries()].map(([name, info]) => ({ name, stage: info.stage, note: info.note || "", message: info.message || "", since: info.since, pct: pctOf(info) }))
    : SAMPLES.map(s => ({ name: s.name, stage: s.stage ?? "done", note: s.note || "", message: s.message || FAILURES[s.name] || "", since: s.since, pct: pctOf(s) }));
  for (const e of src) {
    const st = e.stage;
    if (st === "failed") {
      const stageLine = `Failed${e.message ? ` — ${e.message}` : ""}`;
      failed.push({ name: e.name, stage: "failed", note: e.note, col: stageColor("failed"), pct: 0, hasPct: false, fillPct: 100, ind: false, label: stagePill("failed", 0, false), stageLine, tipLines: liveJobTipLines(e.name, stageLine), href: sampleHref(e.name) });
    } else if (st !== "done" && st !== "queued" && st !== "waiting" && !isWaitingStage(e)) {
      const hasPct = e.pct != null, p = hasPct ? e.pct : 0;
      const stageLine = liveStageLine(st, p, hasPct, e.note);
      active.push({ name: e.name, stage: st, note: e.note, since: e.since, col: stageColor(st), pct: hasPct ? e.pct : null, hasPct, fillPct: hasPct ? p : (st === "reading" ? 0 : 100), ind: !hasPct && st !== "reading", label: stagePill(st, p, hasPct), stageLine, tipLines: liveJobTipLines(e.name, stageLine), href: sampleHref(e.name) });
    }
  }
  active.sort((a, b) => (stagePri(a.stage) - stagePri(b.stage)) || ((b.pct ?? -1) - (a.pct ?? -1)) || a.name.localeCompare(b.name));
  failed.sort((a, b) => a.name.localeCompare(b.name));
  return { active, failed };
}
const KIND_ROWS = {
  foreign_euk_te: ["Foreign eukaryotic TEs", "foreign eukaryotic TE", "Non-mammalian eukaryotic transposons (Dfam 4.0 curated)"],
  bacterial_mge: ["Bacterial MGEs", "bacterial MGE", "Bacterial insertion sequences, transposons & ICEs"],
  euk_microbe_diet: ["Microbes, fungi & diet", "microbe / diet DNA", "Commensal fungi, gut parasites, protozoa, dietary & vector DNA"],
  virus: ["Viruses & phages", "virus / phage", "Human viruses & bacteriophages (RefSeq Viral)"],
  human_te_control: ["Human TE controls", "human TE control", "Endogenous human L1HS/AluY/SVA/HERV-K positive-control comparator"],
  negative_control: ["Negative controls", "negative control", "Extremophile archaea, synthetic decoys & lab vectors (FP baseline)"],
  bacterial_te: ["Bacterial-only TEs", "bacterial-only TE", "Transposons found only in bacteria"],
  shared_te: ["Shared TEs", "shared bacterial/human TE", "Transposons shared between bacteria & humans"],
  transposon: ["Transposons", "transposon", "Mobile DNA elements"],
  vector: ["Lab vectors", "lab vector", "Cloning vectors, primers & adapters (decoy sink)"],
  control: ["Negative controls", "negative control", "Non-human negative control elements"],
  donor: ["Other sequences", "sequence", "Other donor sequences"],
},
  KIND_NAMES = Object.fromEntries(Object.entries(KIND_ROWS).map(([k, r]) => [k, r[0]])),
  KIND_WORD = Object.fromEntries(Object.entries(KIND_ROWS).map(([k, r]) => [k, r[1]])),
  KIND_TIPS = { bio: "Foreign biological donors (excludes human TE & negative controls)", ...Object.fromEntries(Object.entries(KIND_ROWS).map(([k, r]) => [k, r[2]])) },
  SG_TIPS = { cohort: "Primary human samples (excludes positive-control baselines)", control_cell_line: "Lab cell lines with known viral integrations expected to Pass (e.g. HeLa/HPV18, HEK293/HAdV-5, BC-3/KSHV)", control_primary: "Primary human positive-control samples with known viral integrations expected to Pass (e.g. HIV-1, HBV, HPV16)", primary_blood: "Blood, PBMC, saliva or marrow", primary_solid: "Non-tumor solid tissue", primary_tumor: "Tumor tissue or blood malignancy" };

let DOC = null, META = {}, DONOR = { name: "donor", length: 0, genes: [] }, RECIP = { name: "recipient", chromosomes: [] };
let SAMPLES = [], TRANSFERS = [], LOCI = [], FAILURES = {}, RUN = { jobs: [], telemetry: [], usage: {} };
const DISP_ORDER = ["pass", "sub_threshold", "ambiguous", "compartment", "control", "artifact"];
const DISP_DEF = {
  pass: ["Pass", "Proven P1–P3 nuclear integration", "Passes proof, donor-depth & artifact gates (E < α).", "Review reads & mechanism; P1–P2 non-viral feed Ageing v2."],
  sub_threshold: ["Sub-threshold", "Clean call under floor", "No artifact/decoy flags; sparse P4 or E ≥ α.", "Needs deeper coverage or long reads to confirm."],
  ambiguous: ["Ambiguous", "Short-read limit", "Multi-mapping, <80 bp donor, short mates, or absent donor.", "Inspect reads (kept for clonal); long reads resolve."],
  compartment: ["Compartment", "Non-nuclear or human TE", "chrM, chrEBV, germline NUMT, unplaced, or known human TE.", "Excluded from nuclear LGT; audit chrM separately."],
  control: ["Decoy / Vector", "Engineered or background DNA", "Lab vector, neg-control decoy, kitome, or index-hop.", "False-positive sink (distinct from positive-control samples)."],
  artifact: ["Artifact", "Alignment or library trap", "Weak-only donor, <28 bp reach, clipped, patch, >20 bp homology, or ≥3-study.", "Excluded from biology; filter by Reason below to audit."],
};
const dispTip = d => (r => (r ? [`${r[0]} — ${r[1]}`, r[2], r[3]] : null))(DISP_DEF[d]);
const ORIGIN_LABEL = { lab_tool: "Lab tool", dietary_mt: "Dietary mtDNA", viral_episome_risk: "Viral (high-copy / episome risk)", viral_provirus: "Viral (low-copy)", bacterial_mge: "Bacterial MGE", foreign_euk_te: "Foreign TE", other: "Other" };
const REASONS = {
  unproven_sparse: ["Sparse P4", "Below proof floor (<35 bp reach, <2 split, or <5 pairs).", "Confirm with deeper reads or long reads."],
  within_chance: ["Random chance (E≥α)", "Pile-up does not beat sample stray-fragment noise.", "Likely background; confirm only if replicated."],
  near_overhang_28_34: ["28–34 bp reach", "Split reach 28–34 bp (just under 35 bp Pass floor).", "Inspect alignment outside microhomology."],
  short_clear_span: ["22–29 bp clear span", "Overhang ≥35 bp, but non-shared clear span is 22–29 bp (under 30 bp).", "Confirm with longer or long reads."],
  short_mates: ["Mates <30 bp", "Too few hybrid pairs with ≥30 bp host & donor mates.", "Short matches often reflect sequence homology."],
  low_uniqueness: ["Multi-mapping", "<50% unique host fragments (repetitive locus).", "Short reads cannot place it; needs long reads."],
  short_donor_footprint: ["Short donor (<80 bp)", "Donor alignments span <80 bp of the donor contig.", "Short spans mimic homology; inspect Donor view."],
  donor_absent: ["Donor absent", "≥6 frags outnumber strong (≥30 bp) donor reads by >2×.", "Likely host mimicry when donor DNA is absent."],
  germline_numt: ["NUMT", "mtDNA reads aligning to a human NUMT pseudogene.", "Endogenous human feature, excluded from LGT."],
  unplaced_alt: ["Unplaced", "Lies on an unplaced, alt, or decoy contig.", "Excluded from primary nuclear chromosomes."],
  shared_te_inside: ["Human TE", "Shared-superfamily TE inside an annotated RepeatMasker TE.", "Endogenous human TE polymorphism, not foreign LGT."],
  chrM_self: ["chrM", "Maps to mitochondrial genome rather than nuclear DNA.", "Excluded from nuclear LGT; inspect under Compartment."],
  chrEBV: ["chrEBV", "Maps to the EBV decoy contig (common in cell lines).", "Excluded from nuclear chromosomes."],
  somatic_mtdna_transfer: ["Somatic chrM", "Human mtDNA junction outside annotated germline NUMTs.", "Tracked in Compartment rather than foreign-donor Pass."],
  lab_vector: ["Vector", "Matches an engineered vector, plasmid, or adapter.", "Lab carry-over sink; check against vector contamination."],
  negative_control: ["Neg. control", "Matches extremophile archaeon or synthetic decoy.", "FP baseline (never enters Pass); check P1–P2 count here."],
  index_hop_veto: ["Index-hop", "Exact join at ≥10× depth in a same-study/sequencer donor.", "Sequencing barcode bleed from a positive library."],
  kitome_demoted: ["Kitome", "Background screen flags unexpected reagent-kit DNA.", "Check sample background screen to verify reagent DNA."],
  donor_weak_only: ["Weak donor reads", "0 strong (≥30 bp) donor reads, or >10× short (20–29 bp) hits.", "Short-match alignment artifact; excluded from Pass."],
  short_overhang_sub28: ["<28 bp reach", "Split overhang <28 bp (or <22 unique bp past homology).", "Too short to separate real joins from random hits."],
  gen_masked_patch: ["Host-repeat patch", "Donor|host|donor repeat sandwich (≤1 hybrid pair).", "Alignment artifact across a masked repeat patch."],
  clipped_mates_any: ["Double-clipped", "≥55% of ≥3 host mates clipped ≥5 bp on both ends.", "Low-complexity or chimeric reads, not flanking mates."],
  short_n_donor: ["Short/N-rich donor", "Donor <500 bp with ≥25% N or <150 non-N bp.", "Too little unmasked sequence for reliable calling."],
  cross_study_poly: ["Cross-study repeat (≥3)", "Exact site recurs across ≥3 independent studies.", "Population polymorphism or host repeat, not de novo LGT."],
  long_homology_cap: ["Homology >20 bp", ">20 bp identical sequence shared across the join.", "Homologous recombination mimic or paralog."],
  chimera_dup: ["Chimera", ">4× duplicate reads starting at one exact host base.", "Library-prep PCR chimera, not independent molecules."],
  contig_unverified: ["Unverified contig", "Ref-free contig lacks ≥5 frags, 2 flanks, ≥90% cons., or hit.", "Needs stronger assembly or long-read support."],
};
const REASON_LABEL = Object.fromEntries(Object.entries(REASONS).map(([k, r]) => [k, r[0]]));
const reasonTip = k => REASONS[k] ?? null;
let V4_SCHEMA = false;
let TIERS = [], ALPHA = 0.05, ANNOTATED = true, GENOME = 0, GRADED = true;
let CONTIGS = [], MULTI = false, SCREEN = null, KINDS = [], DONOR_TOTAL = 0, DONOR_LIB_COUNTS = null; // the donor's sequences: one virus, several, or a library. With one, its name is not repeated on every row
const CONTIG = new Map(); // name: {name, id: as the results call it, label: as the page writes it, kind, length, circular, index, genes, info, sequence}
let LABEL_COUNTS = new Map(), BY_LABEL = new Map(), BY_ID_KEY = new Map(), BY_LABEL_LOWER = new Map();
let BY_GENE = new Map(), GENE_MODELS_BY_NAME = new Map(), BY_LOCUS_KEY = new Map(), BY_CHR = new Map();
let PAIRS = new Map(), READS = new Map(), SAMPLE_READS = new Map(), DEPTH_BY_SAMPLE = new Map(), DONOR_READS_CACHE = new Map(); // donor: sample: [insertions]; donor: sample: {reads, per_million}
const EMPTY_READS = { samples: 0, reads: 0, perMillion: 0, peak: 0 };
let BY_ID = new Map(), BY_KEY = new Map(), BY_SAMPLE = new Map(), COUNTED = new Set(); // COUNTED: the loci that are part of an insertion
let SAMPLE_AGE = new Map(), HAS_AGES = false, SAMPLE_GROUP = new Map(), HAS_SAMPLE_GROUPS = false, SAMPLE_DEPTH = new Map(), HAS_DEPTH = false;
let SAMPLE_MOD = new Map(), SAMPLE_CTX = new Map(), HAS_MODALITIES = false, HAS_CONTEXTS = false, HAS_PROOFS = false, HAS_SENTINEL = false;
const CHROM = new Map(); // chromosome: {index, length, offset}, with the chromosomes laid end to end

const tierInfo = tier => TIERS.find(each => each.tier === tier) ?? { tier, label: LABELS[tier] ?? "Not graded", rule: "" };
const tierWord = tier => (tier ? tierInfo(tier).label : "not graded");
const evTag = v => (V4_SCHEMA ? `${v.evGrade} · ${DISP_DEF[v.disp]?.[0] ?? v.disp}` : tierWord(v.tier));
function tierBullets(tier) {
  if (tier === 5) return ["Decoy/vector", "Compartment/paralog", "Repeat/artifact", "Unproven junction"];
  const r = EV_DEF[`P${tier}`]?.[1] ?? tierInfo(tier).rule;
  return tier === 1 ? [upper(r), "Passes ≥35 bp overhang, donor & artifact gates"] : r ? [upper(r)] : [];
}
const tierTip = (tier, extra = "") => [tierInfo(tier).label, ...tierBullets(tier).map(b => `• ${b}`), extra || ""].filter(Boolean);

// ---------- Taking a document in ----------

function adopt(packed) {
  const doc = inflate(packed); // a packed document (05-pack.js) becomes the rows that the rest of the page reads; any other is as it is
  if (window.__boot) window.__boot.inflated = Math.round(performance.now()); // for whoever measures how long the page takes to open
  DOC = doc;
  META = doc.meta ?? {};
  DONOR = { name: "donor", length: 0, genes: [], ...doc.donor };
  buildContigs(doc);
  RECIP = { name: "recipient", chromosomes: [], ...doc.recipient };
  SAMPLES = doc.samples ?? [];
  LOCI = doc.loci ?? [];
  FAILURES = doc.failures ?? {};
  RUN = { jobs: [], telemetry: [], usage: {}, ...doc.run };
  ALPHA = META.calling?.alpha ?? 0.05;
  ANNOTATED = META.annotated !== false;
  const mt = Array.isArray(META.tiers) ? META.tiers : [], has5 = META.tier_schema >= 5 || mt.some(e => e?.tier === 5) || (doc.transfers ?? []).some(t => +t.tier === 5);
  V4_SCHEMA = META.tier_schema >= 6 || (doc.transfers ?? []).some(t => Boolean(t.disposition));
  TIERS = (has5 && mt.length >= 5 ? mt : DEFAULT_TIERS).map(e => ({ ...e, label: e.label ?? LABELS[e.tier] }));
  PROVEN_BY_ENGINE = engineProves(doc); // whether the engine's own checks of the first two tiers are in these results (13-checks.js)
  BY_KEY = new Map(LOCI.map(locus => [locus.key, locus]));
  BY_SAMPLE = new Map(SAMPLES.map(sample => [sample.name, sample]));
  DEPTH_BY_SAMPLE = new Map();
  for (const sample of SAMPLES) {
    const contigs = sample.donor_depth?.contigs;
    if (contigs?.length) {
      const dMap = new Map();
      for (const each of contigs) dMap.set(each.name, each);
      DEPTH_BY_SAMPLE.set(sample.name, dMap);
    }
  }
  CHROM.clear();
  GENOME = 0;
  RECIP.chromosomes.forEach(([name, length], index) => { CHROM.set(name, { index, length, offset: GENOME }); GENOME += length; });
  SAMPLE_AGE = new Map();
  HAS_AGES = false;
  SAMPLE_GROUP = new Map();
  SAMPLE_DEPTH = new Map();
  HAS_DEPTH = false;
  SAMPLE_MOD = new Map();
  SAMPLE_CTX = new Map();
  for (const sample of SAMPLES) {
    const a = sampleAgeYears(sample);
    SAMPLE_AGE.set(sample.name, a);
    if (a != null) HAS_AGES = true;
    const g = classifySampleGroup(sample);
    if (g) SAMPLE_GROUP.set(sample.name, g);
    const dx = sampleDepthX(sample);
    if (dx) { SAMPLE_DEPTH.set(sample.name, dx); HAS_DEPTH = true; }
    SAMPLE_MOD.set(sample.name, sampleModality(sample) || "bulk");
    SAMPLE_CTX.set(sample.name, sampleContext(sample) || "other");
  }
  HAS_SAMPLE_GROUPS = SAMPLES.length >= 2 && new Set(SAMPLE_GROUP.values()).size >= 1;
  HAS_MODALITIES = new Set(SAMPLE_MOD.values()).size > 1;
  HAS_CONTEXTS = [...SAMPLE_CTX.values()].some(v => v !== "other");
  HAS_SENTINEL = SAMPLES.some(s => Boolean(s.sentinel));
  const list = [...(doc.transfers ?? [])];
  list.forEach((transfer, index) => { transfer.v = prepare(transfer, index); });
  HAS_PROOFS = list.some(t => transferProofs(t).length > 0);
  if (window.__boot) window.__boot.prepared = Math.round(performance.now());
  TRANSFERS = list.sort((a, b) => byChecks(a, b) || a.v.index - b.v.index); // default order: tier, fragments, cautions, ID (13-checks.js)
  BY_ID = new Map(TRANSFERS.map(transfer => [transfer.id, transfer]));
  COUNTED = new Set(TRANSFERS.flatMap(transfer => transfer.loci ?? []));
  GRADED = !TRANSFERS.length || TRANSFERS.some(transfer => transfer.v.tier > 0); // an older document has no tiers
  BY_GENE = new Map();
  GENE_MODELS_BY_NAME = new Map();
  BY_LOCUS_KEY = new Map();
  BY_CHR = new Map();
  for (const transfer of TRANSFERS) {
    for (const key of transfer.loci ?? []) BY_LOCUS_KEY.set(key, transfer);
    let chrBucket = BY_CHR.get(transfer.chr);
    if (!chrBucket) { chrBucket = []; BY_CHR.set(transfer.chr, chrBucket); }
    chrBucket.push(transfer);
    for (const g of transfer.v.genes) {
      const up = g.toUpperCase();
      let bucket = BY_GENE.get(up);
      if (!bucket) { bucket = []; BY_GENE.set(up, bucket); }
      bucket.push(transfer);
    }
    for (const model of transfer.gene_models ?? []) {
      const up = String(model.name ?? "").toUpperCase();
      if (up && !GENE_MODELS_BY_NAME.has(up)) GENE_MODELS_BY_NAME.set(up, { chr: transfer.chr, model });
    }
  }
  buildRelations();
  resetLists();
}

// ---------- Donor age parsing, brackets & correlation statistics ----------

const AGE_GROUPS = [
  { key: "0-19", label: "0–19", min: 0, max: 20 },
  { key: "20-39", label: "20–39", min: 20, max: 40 },
  { key: "40-59", label: "40–59", min: 40, max: 60 },
  { key: "60-79", label: "60–79", min: 60, max: 80 },
  { key: "80+", label: "80+", min: 80, max: Infinity },
];
const AGE_REJECT_RE = /\b(?:bp|bc|bce|ago|century|passage|div|unclear|unknown|gestat\w*|pcw|embryo\w*|fetal|foetal|na|none|null)\b|in vitro/i;
const AGE_90_RE = /^(?:>=\s*90|>\s*89|>\s*90|90\s*\+|over\s+89|over\s+90|90\s+or\s+older)\b/i;
const AGE_YM_RE = /^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:years?|yrs?|yo|y)\s*(?:,|and)?\s*(\d+(?:\.\d+)?)\s*(?:months?|mos?|mo|m)\b/i;
const AGE_MD_RE = /^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:months?|mos?|mo|m)\s*(?:,|and)?\s*(\d+(?:\.\d+)?)\s*(?:days?|d)\b/i;
const AGE_ZERO_RE = /^0+(?:\.0+)?\s*(?:years?|yrs?|yo|y)?$/i;
const AGE_RANGE_RE = /^[~≈]?\s*(\d+(?:\.\d+)?)\s*(?:[-–]|\bto\b)\s*(\d+(?:\.\d+)?)(\s*.*)$/i;
const AGE_ONE_RE = /^[~≈]?\s*(\d+(?:\.\d+)?)(\s*.*)$/i;

function parseAgeYears(raw, unit = "") {
  if (raw == null || raw === "") return null;
  if (typeof raw === "number") return Number.isFinite(raw) && raw >= 0 && raw <= 120 ? raw : null;
  const s = String(raw).trim().toLowerCase(), u = String(unit ?? "").trim().toLowerCase();
  if (!s || s.startsWith("not ") || AGE_REJECT_RE.test(`${s} ${u}`)) return null;
  if (AGE_90_RE.test(s)) return 90;
  if (s === "newborn" || s === "neonate" || s === "neonatal") return 0;
  if (AGE_ZERO_RE.test(s)) return null;
  if (/^[<>≥≤]/.test(s) || /^(?:over|under|older than|younger than)\s/.test(s)) return null;
  const convert = (num, sfx) => {
    const t = sfx.trim(), sp = /^\s/.test(sfx);
    if (/\b(?:years?|yrs?|yo|y)\b/.test(t)) return num;
    const h = `${t} ${u}`.trim();
    if (/\b(?:months?|mos?|mo)\b/.test(h) || (t ? !sp && /^m\b/.test(t) : /^m\b/.test(u))) return num / 12;
    if (/\b(?:weeks?|wks?|wk|w)\b/.test(h) || /^w\b/.test(t || u)) return num / 52;
    if (/\b(?:days?|d)\b/.test(h) || /^d\b/.test(t || u)) return num / 365;
    if (/\b(?:hours?|hrs?|hr|h)\b/.test(h) || /^h\b/.test(t || u)) return num / 8760;
    return num;
  };
  let y = null;
  const ym = AGE_YM_RE.exec(s), md = AGE_MD_RE.exec(s);
  if (ym) y = Number(ym[1]) + Number(ym[2]) / 12;
  else if (md) y = (Number(md[1]) + Number(md[2]) / 30.4375) / 12;
  else {
    const rng = AGE_RANGE_RE.exec(s);
    if (rng) {
      const a = Number(rng[1]), b = Number(rng[2]), ay = convert(a, rng[3]), by = convert(b, rng[3]);
      if (b < a || by - ay > 10) return null;
      y = (ay + by) / 2;
    } else {
      const one = AGE_ONE_RE.exec(s);
      if (!one || (one[2] && !/^(?:[+*\s-]|(?:years?|yrs?|yo|y|months?|mos?|m|weeks?|wks?|wk|w|days?|d|hours?|hrs?|hr|h)\b)/i.test(one[2]))) return null;
      y = convert(Number(one[1]), one[2]);
    }
  }
  return Number.isFinite(y) && y >= 0 && y <= 120 ? y : null;
}

function sampleAgeYears(sample) {
  if (!sample) return null;
  if (typeof sample.donor_age_years === "number" && Number.isFinite(sample.donor_age_years) && sample.donor_age_years >= 0 && sample.donor_age_years <= 120) return sample.donor_age_years;
  return parseAgeYears(sample.donor_age, sample.age_unit ?? "");
}

const csvOf = r => unique(String(r ?? "").toLowerCase().replaceAll("–", "-").split(",").map(s => s.trim()).filter(Boolean));
const ageOrd = k => (k === "known" ? -1 : k === "unknown" ? 99 : (AGE_GROUPS.findIndex(g => g.key === k) + 1 || 51) - 1);
const cleanAgeFilter = r => {
  const t = csvOf(r).filter(s => s === "known" || s === "unknown" || /^\d+-\d+$|^\d+\+$/.test(s));
  return !t.length ? "" : t.includes("known") ? (t.includes("unknown") ? "" : "known") : t.sort((a, b) => ageOrd(a) - ageOrd(b) || a.localeCompare(b)).join(",");
};
const ageMatches = (a, w) => !w || String(w).split(",").some(c => {
  if (c === "known") return a != null;
  if (c === "unknown") return a == null;
  if (c.endsWith("+")) return a != null && a >= +c.slice(0, -1);
  const m = /^(\d+)-(\d+)$/.exec(c);
  return !m || (a != null && a >= +m[1] && a < +m[2] + 1);
});
const ageFilterLabel = c => {
  if (!c) return "";
  const p = String(c).split(",").map(k => (k === "known" ? "with age" : k === "unknown" ? "no recorded age" : `${k.replace("-", "–")} yr`));
  return p.length === 1 && (c === "known" || c === "unknown") ? p[0] : `age ${listOf(p, 4)}`;
};

function formatAgeShort(ageVal) {
  if (ageVal == null || !Number.isFinite(ageVal)) return "–";
  if (ageVal < 1) return `${Math.max(0, Math.round(ageVal * 12))}m`;
  if (ageVal < 2) return `${fixed(ageVal, 1)}y`;
  return `${Math.round(ageVal)}y`;
}

// MECE sample groups
const SAMPLE_GROUPS = [
  ["control_cell_line", "Pos. ctrl (cell line)", "Pos. ctrl (cell)", "control", "sg-ctl-cell"],
  ["control_primary", "Pos. ctrl (primary)", "Pos. ctrl (primary)", "control", "sg-ctl-prim"],
  ["primary_blood", "Blood / saliva", "Blood/saliva", "cohort", "sg-blood"],
  ["primary_solid", "Solid tissue", "Solid tissue", "cohort", "sg-solid"],
  ["primary_tumor", "Primary tumor", "Tumor", "cohort", "sg-tumor"],
].map(([key, label, short, role, cls]) => ({ key, label, short, role, cls }));
const SAMPLE_GROUP_MAP = new Map(SAMPLE_GROUPS.map(g => [g.key, g]));
const SG_CELL_RE = /\b(?:hela|hek293|293t|293-f|293-h|bc-3|bcbl-1|pel|cell line)\b/i,
  SG_CTL_RE = /\b(?:doid:526|hiv-?1|positive control|transduced with lv-)\b/i,
  SG_NORM_RE = /\b(?:normal|non-cancerous|non-tumor|adjacent|matched normal|healthy|unaffected|germline)\b/i,
  SG_TUMOR_RE = /\b(?:tumou?r\w*|cancer\w*|\w*carcinoma|\w*leuka?emia|\w*lymphoma|\w*glioma|glioblastoma|\w*sarcoma|\w*melanoma|\w*myeloma|neoplasm|malignant|metasta\w*|aml|cll|mds|nsclc|\w*blastoma|\w*epithelioma|liposarocma|ulms|meningioma)\b/i,
  SG_HEME_RE = /\b(?:\w*leuka?emia|\w*lymphoma|\w*myeloma|aml|cll|mds|myeloid|lymphocytic|lymphoblastic|plasmacytoma)\b/i,
  SG_BLOOD_RE = /\b(?:blood|pbmc|leukocyte|buffy|plasma|saliva|buccal|marrow|lymphocyte|mononuclear|cord)\b/i;
function classifySampleGroup(s) {
  if (!s) return "";
  if (SAMPLE_GROUP_MAP.has(s.sample_group)) return s.sample_group;
  const lc = v => String(v ?? "").trim().toLowerCase(), cl = lc(s.cell_line), tis = lc(s.tissue), dis = lc(s.disease), st = lc(s.sample_title), d = lc(s.description);
  if (!(cl || tis || dis || s.donor_age || s.donor_age_years != null || st || d)) return "";
  if (sampleAgeYears(s) == null) {
    if (cl || SG_CELL_RE.test(`${tis} ${st} ${d}`)) return "control_cell_line";
    if (SG_CTL_RE.test(`${dis} ${st} ${d}`)) return "control_primary";
  }
  if (cl) return "control_cell_line";
  const tumOk = !SG_NORM_RE.test(`${tis} ${st}`), blob = `${tis} ${dis} ${st}`;
  if (SG_BLOOD_RE.test(tis)) return tumOk && SG_HEME_RE.test(blob) ? "primary_tumor" : "primary_blood";
  return tumOk && SG_TUMOR_RE.test(blob) ? "primary_tumor" : "primary_solid";
}
const cleanGroupFilter = r => {
  const t = csvOf(r).filter(s => s === "cohort" || s === "control" || SAMPLE_GROUP_MAP.has(s)), o = SAMPLE_GROUPS.map(g => g.key);
  return !t.length || (t.includes("cohort") && t.includes("control")) ? "" : t.includes("cohort") ? "cohort" : t.includes("control") ? "control" : t.length === o.length ? "" : t.sort((a, b) => o.indexOf(a) - o.indexOf(b)).join(",");
};
const sampleGroupInfo = c => SAMPLE_GROUP_MAP.get(c) ?? null;
const sampleGroupLabel = c => (!c ? "" : c === "cohort" ? "Cohort only" : c === "control" ? "Pos. controls" : listOf(c.split(",").map(k => sampleGroupInfo(k)?.label ?? k), 4));
const sampleGroupMatches = (c, w) => !w || String(w).split(",").some(k => (k === "cohort" || k === "control" ? sampleGroupInfo(c)?.role === k : c === k));
function sampleGroupTag(s, { quietNormal = false } = {}) {
  const c = typeof s === "string" ? SAMPLE_GROUP.get(s) ?? "" : SAMPLE_GROUP.get(s?.name) ?? classifySampleGroup(s), g = sampleGroupInfo(c);
  return !g || (quietNormal && (c === "primary_blood" || c === "primary_solid")) ? null : tipOn(h("small", { class: `dtag ${g.cls}`, tabindex: "0" }, quietNormal || g.role === "control" ? g.short : g.label), () => [g.role === "control" ? `Positive-control sample (${c === "control_cell_line" ? "cell line" : "primary"})` : g.label, SG_TIPS[c] || ""].filter(Boolean));
}
// Orthogonal modality & barrier/tissue/infection context (keeps the 5 MECE SAMPLE_GROUPS intact)
const MOD_INFO = { bulk: ["Bulk WGS", "muted", "Standard bulk short-read WGS"], clonal: ["Clonal", "ctx-clonal", "Natural clonal expansion / organoid / crypt"], hifi: ["HiFi", "info", "PacBio HiFi long-read WGS"], ont: ["ONT", "ctx-ont", "Oxford Nanopore R10.4.1 WGS"], wga: ["WGA", "warn", "MDA/PTA/MALBAC amplified (chimera & dropout risk)"] };
const CTX_RE = [["intracellular", /\b(?:chlamydia|salmonella|mycobacterium|tuberculosis|rickettsia|coxiella|legionella|listeria|intracellular)\b/i], ["mucosal", /\b(?:colon|colorectal|rectum|gastric|stomach|pylori|ibd|crohn|ulcerative colitis|cf\b|cystic fibrosis|airway|bronch|mucosal)\b/i], ["oral", /\b(?:saliva|buccal|oral|periodont|gingiv|plaque)\b/i], ["inflamed", /\b(?:inflam|colitis|gastritis|ulcer)\b/i]];
function sampleModality(s) {
  if (!s) return "";
  if (s.wga) return "wga";
  const m = String(s.modality ?? "").toLowerCase();
  if (m && m !== "bulk" && MOD_INFO[m]) return m;
  const inst = String(s.instrument ?? "").toLowerCase();
  if (/nanopore|promethion|minion|gridion/.test(inst)) return "ont";
  if (/pacbio|revio|sequel/.test(inst)) return "hifi";
  return "";
}
const joinDot = (...a) => a.filter(Boolean).join(" · ");
const sampleArms = () => {
  const sr = SAMPLES.filter(s => !isLrSample(s)), lr = SAMPLES.filter(isLrSample);
  return { sr, lr, doneSr: sr.filter(s => stageOf(s) === "done").length, doneLr: lr.filter(s => stageOf(s) === "done").length };
};
function isLrSample(s) {
  if (!s) return false;
  const m = SAMPLE_MOD.get(s.name) ?? sampleModality(s);
  return m === "hifi" || m === "ont" || /^Wave LR/i.test(String(s.wave ?? ""));
}
function sampleModalityTag(s, { showBulk = false } = {}) {
  const rec = typeof s === "string" ? BY_SAMPLE.get(s) : s, k = sampleModality(rec) || (showBulk && rec ? "bulk" : ""), info = MOD_INFO[k];
  return info ? tipOn(h("small", { class: `dtag ${info[1]}`, tabindex: "0" }, info[0]), info[2]) : null;
}
function sampleContext(s) {
  if (!s) return "";
  const explicit = String(s.tissue_context ?? "").toLowerCase();
  if (CTX_RE.some(([k]) => k === explicit)) return explicit;
  const blob = `${s.tissue ?? ""} ${s.disease ?? ""} ${s.infection ?? ""} ${s.sample_title ?? ""}`;
  return CTX_RE.find(([, re]) => re.test(blob))?.[0] ?? "";
}
const CORE_MODS = ["bulk", "clonal", "hifi", "ont"];
const MOD_ORDER = ["bulk", "clonal", "hifi", "ont", "wga"], MOD_LABEL = Object.fromEntries(MOD_ORDER.map(k => [k, MOD_INFO[k][0]])), MOD_TIPS = Object.fromEntries(MOD_ORDER.map(k => [k, MOD_INFO[k][2]]));
const CTX_ORDER = ["mucosal", "oral", "inflamed", "intracellular", "other"], CTX_LABEL = { mucosal: "Mucosal", oral: "Oral", inflamed: "Inflamed", intracellular: "Intracellular", other: "Other" };
const activeModKeys = () => { const have = new Set(SAMPLE_MOD.values()); return HAS_MODALITIES ? MOD_ORDER.filter(k => CORE_MODS.includes(k) || have.has(k)) : [...have]; };
const activeCtxKeys = () => (HAS_CONTEXTS ? CTX_ORDER : [...new Set(SAMPLE_CTX.values())]);
const PROOF_ORDER = ["longread", "meth_ok", "assembled"], PROOF_LABEL = { longread: "Long-read", meth_ok: "5mC ✓", assembled: "Assembled" }, PROOF_TIPS = { longread: "Spanned by ≥1 uninterrupted single-molecule long read", meth_ok: "Host-concordant mammalian 5mC CpG methylation", assembled: "Reference-free contig assembled from saved archives" };
const cleanCsv = (r, order, present) => {
  const t = csvOf(r).filter(k => order.includes(k));
  return !t.length || (present?.length && present.every(k => t.includes(k))) ? "" : t.sort((a, b) => order.indexOf(a) - order.indexOf(b)).join(",");
};
const cleanModFilter = r => cleanCsv(r, MOD_ORDER, activeModKeys());
const cleanCtxFilter = r => cleanCsv(r, CTX_ORDER, activeCtxKeys());
const cleanProofFilter = r => cleanCsv(r, PROOF_ORDER);
const csvMatches = (v, w) => !w || String(w).split(",").includes(v);
const modMatches = csvMatches, ctxMatches = csvMatches;
const modFilterLabel = c => listOf(c.split(",").map(k => MOD_LABEL[k] ?? k), 4);
const ctxFilterLabel = c => listOf(c.split(",").map(k => CTX_LABEL[k] ?? k), 4);
const proofFilterLabel = c => listOf(c.split(",").map(k => PROOF_LABEL[k] ?? k), 4);
function sampleArmLabel(s) {
  const raw = String(s?.disease_arm ?? "").trim();
  return !raw || /^(?:normal|healthy)$/i.test(raw) ? "" : raw.replace(/_/g, "-");
}
const shortDonorAge = s => (s?.donor_age ? String(s.donor_age).replace(/\s*(?:years?|yrs?)\s*$/i, "") : "");
function liveSampleMeta(name) {
  const s = BY_SAMPLE.get(name), modKey = SAMPLE_MOD.get(name) ?? (s ? sampleModality(s) || "bulk" : "");
  const mod = modKey ? (MOD_LABEL[modKey] ?? modKey) : "", grp = sampleGroupInfo(SAMPLE_GROUP.get(name) ?? classifySampleGroup(s))?.short ?? "";
  const da = shortDonorAge(s), age = da ? `Age ${da}` : (s?.donor_age_years != null ? `Age ${formatAgeShort(s.donor_age_years)}` : "");
  return { mod, grp, arm: sampleArmLabel(s), age, study: s?.study || "", wave: s?.wave || "" };
}
function liveJobTipLines(name, stageLine) {
  const m = liveSampleMeta(name);
  return [joinDot(name, m.mod, m.grp, m.arm), stageLine, joinDot(m.age, m.study, m.wave)].filter(Boolean);
}
const addonsOf = () => (typeof liveAddons !== "undefined" && liveAddons) || META.addons;
function transferProofs(t) {
  const out = [];
  if ((t.meth?.n_span ?? 0) > 0 || (t.v?.loci ?? []).some(l => l.long_reads?.length)) out.push("longread");
  if (t.meth?.ok === true) out.push("meth_ok");
  if (t.source === "assembled") out.push("assembled");
  return out;
}
const proofMatches = (t, w) => { if (!w) return true; const p = transferProofs(t); return String(w).split(",").some(k => p.includes(k)); };
const TSD_ORDER = ["tsd", "one_end", "none"],
  TSD_LABEL = { tsd: "TSD (both ends)", one_end: "Element end (no TSD)", none: "No TSD / end" },
  TSD_TIPS = {
    tsd: "Target site duplication observed (1–30 bp host duplication across both resolved insertion ends)",
    one_end: "One outer LTR or TIR element terminus resolved (TSD requires both ends)",
    none: "No target site duplication or outer LTR/TIR terminus observed",
  };
const cleanTsdFilter = r => cleanCsv(r, TSD_ORDER, TSD_ORDER);
const tsdMatches = csvMatches;
const tsdFilterLabel = c => listOf(c.split(",").map(k => (k === "none" ? "no TSD/ends" : TSD_LABEL[k] ?? k)), 3);
function observedTsdBp(t) {
  const obs = t?.te_fingerprint?.observed_tsd_bp;
  if (obs != null) return obs;
  const { left, right } = endsOf(t?.joins ?? (t?.breakpoint ? [t.breakpoint] : []), t?.breakpoint ?? null);
  return left?.donor != null && right?.donor != null ? left.recipient - right.recipient + 1 : null;
}
function transferTsdEnds(t, v = t?.v) {
  const fp = t?.te_fingerprint, obs = observedTsdBp(t);
  if (obs != null && obs >= 1 && obs <= 30) return "tsd";
  if (fp?.left_at_end === true || fp?.right_at_end === true || fp?.termini_ok === true || Boolean(v?.checks?.bonus)) return "one_end";
  return "none";
}
const SENT_SPEC = { clean: ["Clean", "ok"], flora: ["Flora", "info"], kitome_mod: ["Kitome mod", "warn"], kitome_high: ["Kitome high", "bad"] };
function sentinelBadge(s) {
  const sen = typeof s === "string" ? BY_SAMPLE.get(s)?.sentinel : s?.sentinel;
  if (!sen) return null;
  const [label, cls] = SENT_SPEC[sen.status] ?? [sen.status, "muted"];
  const fmt = x => `${x.sp}: ${number(x.reads)} (${(x.frac * 100).toFixed(x.frac >= 0.01 ? 2 : 3)}%, ${x.risk})`;
  const tip = [`Background: ${label} (${number(sen.checked)} reads)`, ...(sen.unexpected?.length ? ["Unexpected: " + sen.unexpected.map(fmt).join("; ")] : []), ...(sen.expected?.length ? ["Expected flora: " + sen.expected.map(fmt).join("; ")] : [])];
  return { label, cls, status: sen.status, tip };
}
function sampleDepthX(s) {
  if (!s || META?.library === "rna") return null;
  if (Number.isFinite(s.depth_x) && s.depth_x > 0) return { x: s.depth_x, exact: true };
  const lrBp = s.longread_summary?.total_q20_bp;
  if (lrBp > 0) return { x: lrBp / (GENOME >= 2.5e9 ? GENOME : 3.1e9), exact: true };
  if (s.sequenced > 0) {
    const bm = new Map(), add = q => q.points?.length && bm.set(q.mate, Math.max(bm.get(q.mate) ?? 0, top(q.points.map(p => p[0]))));
    for (const q of s.quality ?? []) if (!q.trimmed) add(q);
    if (!bm.size) for (const q of s.quality ?? []) add(q);
    const mod = sampleModality(s), se = s.paired === false || mod === "hifi" || mod === "ont";
    const vs = [...bm.values()], bp = vs.length === 1 && !se ? vs[0] * 2 : vs.reduce((a, b) => a + b, 0);
    return { x: s.sequenced * (bp || 300) / (GENOME >= 2.5e9 ? GENOME : 3.1e9), exact: bp > 0 };
  }
  const d = String(s.description ?? ""), m = [...d.matchAll(/\|\s*~?(\d+(?:\.\d+)?)\s*[x×]\b/gi)].at(-1) ?? [...d.matchAll(/(?:^|[\s(|,;])~?(\d+(?:\.\d+)?)\s*[x×](?=$|[\s),;])(?!\s*(?:genomics|chromium|visium|pbmc|single.?cell|buffer|master\s*mix|tris|pbs|ssc|tbe))/gi)].at(-1), v = m ? Number(m[1]) : 0;
  return v >= 0.1 && v <= 1000 ? { x: v, exact: false } : null;
}
// Long-read evidence of a call: any LR span (hasLrCall), only LR loci (isLrOnly), or short reads confirmed by long reads (isDual)
const isLrNoncollinear = m => Boolean(m && (/^(deletion|duplication|inversion|translocation)$/.test(m.sv_type ?? "") || (m.sv_type && Math.abs(m.host_delta ?? 0) > 30)));
const isLrSingleJunc = m => Boolean(m && (m.junction_type === "single_junction" || isLrNoncollinear(m)));
const lrMethRank = (m, ns) => (isLrNoncollinear(m) ? 0 : m?.junction_type === "single_junction" ? 1 : 2) * 1e9 + ((m?.n_duplex ?? 0) > 0 ? 1e6 : 0) + (ns ?? m?.n_span ?? 0);
const bestLrMeth = (loci, fb = null) => {
  let best = null, br = -1;
  for (const l of loci ?? []) if (l?.meth) { const r = lrMethRank(l.meth); if (r > br) { br = r; best = l.meth; } }
  return best ?? fb;
};
const lrMeta = (t, v = t?.v) => t?.meth ?? bestLrMeth(v?.loci, {});
const lrSummary = (loci, fbMeth = null) => {
  const ls = (loci ?? []).filter(l => l.source === "longread" || l.meth?.n_span > 0), m = bestLrMeth(ls, fbMeth) ?? {};
  const lrSplit = sum((loci ?? []).filter(l => l.source === "longread"), "split");
  if (!ls.length) {
    const n0 = m.n_span ?? 0, d0 = m.local_depth ?? null;
    return { n: n0, loci: 0, stored: 0, lrSplit, nDuplex: m.n_duplex ?? 0, nSimplexQ20: m.n_simplex_q20 ?? 0, depth: d0, depthMin: d0, depthMax: d0, anyDepthIssue: n0 > 0 && (d0 == null || d0 < n0), rows: [], m };
  }
  const byS = new Map(), seenIds = new Set(), rows = [];
  for (const l of ls) {
    const sn = l.sample || "LR", sp = l.meth?.n_span ?? l.long_reads?.length ?? 0, dx = l.meth?.n_duplex ?? 0, sq = l.meth?.n_simplex_q20 ?? 0;
    rows.push([sn, sp, l.meth?.local_depth ?? null]);
    const prev = byS.get(sn) ?? [0, 0, 0];
    byS.set(sn, [Math.max(prev[0], sp), Math.max(prev[1], dx), Math.max(prev[2], sq)]);
    for (const lr of l.long_reads ?? []) seenIds.add(lr[0]);
  }
  const vals = [...byS.values()], n = Math.max(sum(vals, x => x[0]), m.n_span ?? 0);
  const dL = rows.map(x => x[2]).filter(x => x != null), depthMin = dL.length ? Math.min(...dL) : null, depthMax = dL.length ? Math.max(...dL) : null;
  return { n, loci: ls.length, stored: seenIds.size, lrSplit, nDuplex: sum(vals, x => x[1]), nSimplexQ20: sum(vals, x => x[2]), depth: depthMax, depthMin, depthMax, anyDepthIssue: rows.some(([, rn, rd]) => rn > 0 && (rd == null || rd < rn)), rows, m };
};
const isLrLoc = l => l?.source === "longread" || l?.meth?.n_span > 0;
const lrSampleNames = (t, v = t?.v) => unique((v?.loci ?? []).filter(isLrLoc).map(l => l.sample).filter(Boolean));
const repeatContextLabel = t => (t.repeat_class ? String(t.repeat_class) : "No TE in RepeatMasker");
const TE_ONLY_NOTE = "RepeatMasker TE-only BED (rDNA, satellites, simple repeats may be absent)";
const hasLrCall = (t, v = t?.v) => (lrMeta(t, v).n_span ?? 0) > 0 || (v?.loci ?? []).some(isLrLoc);
const isLrOnly = (t, v = t?.v) => !(v?.hybrid ?? t?.discordant) && (t?.source === "longread" || (Boolean(v?.loci?.length) && v.loci.every(l => l.source === "longread")));
const isDual = (t, v = t?.v) => hasLrCall(t, v) && !isLrOnly(t, v);
const rpmLabel = () => (SCREEN?.cells ? "Donor RPM" : "All-pair RPM");
const isUnscreenedLr = s => isLrSample(s) && s.donor_depth == null && !s.donor_pairs && s.longread_summary?.donor_screen_candidates == null;
const rpmPair = s => (isUnscreenedLr(s) ? ["n/a", -1] : isLrSample(s) ? [s.viral_fraction == null ? "–" : (s.donor_pairs ? perMillion(s.viral_fraction * 1e6, s.donor_pairs) : "0"), s.viral_fraction != null ? s.viral_fraction * 1e6 : -1] : SCREEN?.cells ? (s.sequenced === undefined ? ["–", -1] : (r => [r?.reads ? perMillion(r.rpm, r.reads) : "0", r?.rpm ?? 0])(sampleStrongRpm(s))) : [s.viral_fraction == null ? "–" : perMillion(s.viral_fraction * 1e6), s.viral_fraction ?? -1]);
function formatDepthX(s) {
  const d = s && typeof s === "object" && "x" in s ? s : typeof s === "string" ? SAMPLE_DEPTH.get(s) ?? sampleDepthX(BY_SAMPLE.get(s)) : SAMPLE_DEPTH.get(s?.name) ?? sampleDepthX(s);
  return d ? `${d.exact ? "" : "~"}${d.x >= 10 ? Math.round(d.x) : fixed(d.x, 1)}×` : "";
}

// The library calls some viruses by the name of their file. The page writes them as people do; the other name stays in the results and the CSV, and addresses and searches understand both.
// The same list is in report.py, for the plain-HTML answer.
const VIRUS_NAMES = { hpv16: "HPV16", hpv18: "HPV18", hbv: "HBV", htlv1: "HTLV-1", ebv: "EBV", kshv: "KSHV", hhv6a: "HHV-6A", hhv6b: "HHV-6B", mcpyv: "MCPyV", sv40: "SV40", aav2: "AAV2", hadv5: "HAdV-5", hpv31: "HPV31", hpv33: "HPV33", hpv45: "HPV45", hpv52: "HPV52", hpv58: "HPV58", bkpyv: "BKPyV", jcpyv: "JCPyV", b19v: "B19V", phage_lambda: "Phage λ", phage_mu: "Phage Mu", phage_p1: "Phage P1", crassphage: "crAssphage" };
const _TN3 = "Tn3-family transposon ", _CTN = "conjugative transposon ";
const COMMON_NAMES = {
  ...Object.fromEntries([16, 18, 31, 33, 45, 52, 58].map(n => [`hpv${n}`, `Human papillomavirus ${n} (HPV${n})`])),
  ...Object.fromEntries(["A", "B"].map(s => [`hhv6${s.toLowerCase()}`, `Human betaherpesvirus 6${s} (HHV-6${s})`])),
  hbv: "Hepatitis B virus (HBV)", htlv1: "Human T-lymphotropic virus 1 (HTLV-1)",
  ebv: "Epstein-Barr virus / Human gammaherpesvirus 4 (EBV)",
  kshv: "Kaposi's sarcoma-associated herpesvirus / HHV-8 (KSHV)",
  mcpyv: "Merkel cell polyomavirus (MCPyV)", sv40: "Simian virus 40 (SV40)",
  aav2: "Adeno-associated virus 2 (AAV2)", hadv5: "Human adenovirus 5 (HAdV-5)",
  hiv1: "Human immunodeficiency virus 1 (HIV-1)",
  bkpyv: "BK polyomavirus (BKPyV)", jcpyv: "JC polyomavirus (JCPyV)", b19v: "Human parvovirus B19 (B19V)",
  phage_mu: "Enterobacteria phage Mu (transposable phage)", phage_p1: "Enterobacteria phage P1",
  phage_lambda: "Enterobacteria phage lambda", crassphage: "Carjivirus communis (crAssphage)",
  CTnDOT: `Bacteroides ${_CTN}CTnDOT`, Tn916: `Enterococcus ${_CTN}Tn916`,
  Tn1546: `Enterococcus ${_TN3}Tn1546 (vanA)`, Tn5397: `Clostridioides difficile ${_CTN}Tn5397`,
  Tn551: `Staphylococcus aureus ${_TN3}Tn551`, Tn554: "Staphylococcus aureus site-specific transposon Tn554",
  Tn4401: `Klebsiella pneumoniae ${_TN3}Tn4401 (KPC)`, IS6110: "Mycobacterium tuberculosis IS3-family element IS6110",
  "Ll.LtrB": "Lactococcus lactis Group II intron Ll.LtrB", RmInt1: "Sinorhizobium meliloti Group II intron RmInt1",
};
const normKey = s => String(s ?? "").toLowerCase().replace(/[\s_-]+/g, "");
const COMMON_NORM = new Map(Object.entries(COMMON_NAMES).map(([k, v]) => [normKey(k), v]));
const BLURB_HPV = "High-risk papillomavirus linked to cervical & oropharyngeal cancers", BLURB_HHV6 = "Human roseolovirus; can integrate into chromosome telomeres (iciHHV-6)";
const DONOR_BLURBS = {
  kshv: "Oncogenic gammaherpesvirus causing Kaposi sarcoma & primary effusion lymphoma",
  hiv1: "Human lentivirus (retrovirus) integrating proviral DNA via LTRs (5 bp TSD)",
  hpv16: BLURB_HPV,
  hpv18: "High-risk papillomavirus linked to cervical cancer (integrated in HeLa)",
  hpv31: BLURB_HPV, hpv33: BLURB_HPV, hpv45: BLURB_HPV, hpv52: BLURB_HPV, hpv58: BLURB_HPV,
  hhv6a: BLURB_HHV6, hhv6b: BLURB_HHV6,
  hadv5: "Respiratory DNA adenovirus; E1 region is integrated in HEK293 cell lines",
  ebv: "Human gammaherpesvirus causing mononucleosis; episomal in B-cell lines",
  hbv: "Hepatitis B DNA virus; integrates into hepatocyte genomes",
  htlv1: "Human deltaretrovirus causing adult T-cell leukemia (6 bp TSD)",
  mcpyv: "Polyomavirus driving Merkel cell carcinoma",
  sv40: "Simian polyomavirus (T-antigen used in lab-immortalized cell lines)",
  aav2: "Adeno-associated parvovirus (gene-therapy vector & natural integrant)",
  bkpyv: "Ubiquitous human polyomavirus (kidney)",
  jcpyv: "Ubiquitous human polyomavirus (CNS)",
  b19v: "Human erythrovirus (fifth disease)",
  phagemu: "Transposable bacteriophage inserting randomly via MuA transposase",
  crassphage: "Abundant human gut bacteriophage infecting Bacteroides",
  is1595: "Bacterial insertion-sequence (IS1595/IS1016) transposon family",
};
const donorBlurb = name => DONOR_BLURBS[normKey(name)] ?? "";
function donorCommonName(name) {
  const c = CONTIG.get(name);
  if (!c) return COMMON_NAMES[name] ?? COMMON_NORM.get(normKey(name)) ?? String(name ?? "");
  const infoName = c.info?.Virus || c.info?.Vector;
  if (infoName) return `${infoName}${c.label && !infoName.includes(c.label) ? ` (${c.label})` : ""}`;
  if (/^DF\d+$/.test(c.name) && (c.info?.Class || c.info?.Organism)) {
    const cls = String(c.info.Class ?? "").trim().replace(/\.+$/, "") || "TE";
    const org = String(c.info.Organism ?? "").trim();
    return `${cls}${org ? ` · ${org}` : ""} (${c.name})`;
  }
  return COMMON_NAMES[c.id] ?? COMMON_NAMES[c.label] ?? COMMON_NORM.get(normKey(c.id)) ?? COMMON_NORM.get(normKey(c.label)) ?? COMMON_NORM.get(normKey(c.name)) ?? c.label;
}
function donorHoverLines(name) {
  const c = CONTIG.get(name);
  if (!c) { const b = donorBlurb(name); return [donorCommonName(name), ...(b ? [b] : [])]; }
  const lines = [donorCommonName(name)];
  const blurb = donorBlurb(c.id) || donorBlurb(c.label) || donorBlurb(c.name);
  if (blurb) lines.push(blurb);
  lines.push(joinDot(KIND_WORD[c.kind] ?? c.kind, c.length ? plural(c.length, "base") : "", c.circular ? "circular" : "linear", c.name !== c.label ? c.name : ""));
  if (c.info?.Organism || c.info?.Class || c.info?.Superfamily) lines.push(joinDot(c.info.Organism, c.info.Superfamily || c.info.Class));
  else if (!blurb && c.info?.Description) lines.push(short(String(c.info.Description), 100));
  if (c.kind === "bacterial_te") lines.push("Bacterial-only (not in human genome)");
  else if (c.kind === "shared_te") lines.push("Shared bacterial & human TE (scored outside known human TE sites)");
  else if (c.kind === "control") lines.push("Negative control (non-human eukaryote; expected absent in human DNA)");
  else if (String(c.info?.Phage ?? "").toLowerCase() === "true") lines.push("Human-associated / transposable bacteriophage");
  if (c.info?.["Human homology"]) lines.push(short(String(c.info["Human homology"]), 110));
  if (String(c.info?.["Vector risk"] ?? "").toLowerCase() === "true") lines.push("Lab vector / plasmid-backbone risk");
  else if (c.kind === "transposon" && String(c.info?.["Tool in human cells"] ?? "").toLowerCase() === "true") lines.push("Used in human-cell assays or engineering");
  return lines;
}
function familyHoverLines(family, kind = "", memberNames = [], extra = []) {
  const members = (memberNames.length ? memberNames.map(n => CONTIG.get(n)).filter(Boolean) : CONTIGS.filter(c => donorFamily(c.name) === family && (!kind || c.kind === kind)));
  if (members.length === 1) return [...donorHoverLines(members[0].name), ...extra.filter(Boolean)];
  const cn = donorCommonName(family), fk = kind || members[0]?.kind || "donor";
  const lines = [cn !== family ? cn : `${family} · ${kindName(fk)}`];
  const blurb = donorBlurb(family) || KIND_TIPS[fk];
  if (blurb) lines.push(blurb);
  if (members.length) lines.push(`Includes: ${listOf(unique(members.map(c => donorShortLabel(c.name, 20))), 4)}`);
  return [...lines, ...extra.filter(Boolean)];
}
function donorNameList(names, max = 3) {
  const uniq = unique((names ?? []).filter(Boolean));
  if (!uniq.length) return "–";
  const shown = uniq.slice(0, max), rest = uniq.slice(max);
  const parts = shown.flatMap((n, i) => [i ? ", " : "", tipQ(donorShortLabel(n, 20), () => donorHoverLines(n))]);
  if (rest.length) parts.push(", ", tipQ(`+${number(rest.length)} more`, () => rest.map(donorCommonName)));
  return h("span", parts);
}
function chrHoverLines(chr) {
  if (!chr) return [];
  const info = CHROM.get(chr), hits = BY_CHR.get(chr) ?? [], main = hits.filter(t => !MAIN || MAIN.includes(t.v.tier));
  return [`${upper(HOST())} ${chr}${RECIP.name ? ` (${RECIP.name})` : ""}`, info?.length ? `${distance(info.length)} (${number(info.length)} bp)` : "", hits.length ? `${plural(main.length, "main call")} · ${plural(hits.length, "call")} total` : ""].filter(Boolean);
}
function recipientHoverLines() {
  const meta = joinDot(CHROM.size ? plural(CHROM.size, "chromosome") : "", GENOME ? `${fixed(GENOME / 1e9, 2)} Gb` : "", ANNOTATED ? "gene-annotated" : "unannotated");
  return [`Host: ${RECIP.name || HOST()}`, ...(meta ? [meta] : [])];
}
function geneListTips(names, max = 3, filter = null) {
  const uniq = unique((names ?? []).filter(Boolean));
  if (!uniq.length) return "–";
  const shown = uniq.slice(0, max), rest = uniq.slice(max), ask = filter ? askOf(filter) : null;
  const parts = shown.flatMap((g, i) => [i ? ", " : "", ask ? tipOn(h("a", { href: geneHref(g, ask) }, g), () => geneHoverLines(g)) : hTip(g, () => geneHoverLines(g, { link: false }))]);
  if (rest.length) parts.push(", ", hTip(`+${number(rest.length)} more`, () => rest.map(g => { const info = geneInfoOf(g); return info?.name ? `${g} — ${info.name}` : g; })));
  return h("span", parts);
}
const SHORT_DONOR_NAMES = {
  Sus_scrofa_mt: "Pig mtDNA", Bos_taurus_mt: "Cow mtDNA", Gallus_gallus_mt: "Chicken mtDNA",
  Zea_mays_cp: "Corn cpDNA", Triticum_aestivum_cp: "Wheat cpDNA", Oryza_sativa_cp: "Rice cpDNA",
  Glycine_max_cp: "Soybean cpDNA", Arabidopsis_thaliana_cp: "Arabid. cpDNA",
  Aedes_aegypti_mt: "Aedes mtDNA", Anopheles_gambiae_mt: "Anoph. mtDNA",
  Candida_albicans_chr1: "C. albicans", Candida_albicans_mt: "C. alb. mtDNA",
  Malassezia_globosa_chr1: "M. globosa", Saccharomyces_cerevisiae_chr1: "S. cerevisiae",
  Saccharomyces_cerevisiae_mt: "Yeast mtDNA", Aspergillus_fumigatus_chr1: "A. fumigatus",
  Cryptococcus_neoformans_chr1: "C. neoformans", Blastocystis_sp_chr: "Blastocystis",
  Toxoplasma_gondii_mt_apico: "T. gondii", Trichomonas_vaginalis_scaf: "T. vaginalis",
  Schistosoma_mansoni_mt: "S. mansoni", Trypanosoma_brucei_kDNA: "T. brucei",
  Entamoeba_histolytica_rDNA: "E. histolytica", Bact_CTn341: "CTn341", Pseudo_PAPI1: "PAPI-1",
};
const DF_ORG_SHORT = {
  Danio: "Danio", Drosophila: "fly", Caenorhabditis: "worm", Anopheles: "Anoph",
  Ixodes: "tick", Acropora: "coral", Xenopus: "frog", Gallus: "chick",
  Arabidopsis: "Arab", Ricinus: "castor", Heliconiini: "Helico", Halyomorpha: "Halyo",
  Tegillarca: "clam", Heligmosomoides: "worm", Bombyx: "moth", Tribolium: "beetle",
  Apis: "bee", Aedes: "Aedes", Culex: "Culex", Schistosoma: "fluke",
  Hydra: "Hydra", Allobates: "frog", Amniota: "Amnio",
};
function dfamClassShort(rawCls) {
  let c = String(rawCls ?? "").trim().replace(/\.+$/, "");
  if (!c) return "TE";
  if (c.includes(";")) {
    let tail = c.split(";").pop().trim().replace(/\.+$/, "");
    tail = tail.replace(/_[A-Za-z0-9]+$/, "").replace(/-(?:I|LTR)$/i, "");
    return !tail || /^none$/i.test(tail) ? "LTR" : tail;
  }
  if (/^Unknown(?:\/.*)?$/i.test(c)) return "TE";
  if (/^DNA\/?$/i.test(c)) return "DNA TE";
  if (/^LINE\/?$/i.test(c)) return "LINE";
  if (/^SINE\/?$/i.test(c)) return "SINE";
  if (/^PLE\/?$/i.test(c)) return "Penelope";
  if (/^LTR\/?$/i.test(c)) return "LTR";
  if (/^RC\/Helitron$/i.test(c)) return "Helitron";
  c = c.replace(/^(?:DNA|LINE|SINE|LTR|PLE|RC)\//i, "")
    .replace(/^(?:TcMar|CMC|PIF|RTE|CR1)-/i, "")
    .replace(/^hAT-(Tip100|Charlie)$/i, "$1")
    .replace(/^Academ-\d+$/i, "Academ");
  return c || "TE";
}
function dfamOrgShort(rawOrg) {
  const genus = String(rawOrg ?? "").trim().split(/[\s_]+/)[0].replace(/[^A-Za-z0-9]/g, "");
  return !genus ? "" : (DF_ORG_SHORT[genus] ?? genus.slice(0, 5));
}
function dfamShortLabel(contig, max = 24) {
  const cls = dfamClassShort(contig.info?.Class);
  const org = dfamOrgShort(contig.info?.Organism);
  if (!org || max < 10) return short(cls, max);
  const full = `${cls} (${org})`;
  if (full.length <= max) return full;
  let c2 = cls, o2 = org;
  const avail = max - 3;
  if (c2.length + o2.length > avail && o2.length > 3) o2 = o2.slice(0, Math.max(3, avail - c2.length));
  if (c2.length + o2.length > avail && c2.length > 4) c2 = c2.slice(0, Math.max(4, avail - o2.length));
  if (c2.length + o2.length > avail) o2 = o2.slice(0, Math.max(2, avail - c2.length));
  return `${c2} (${o2})`.slice(0, max);
}
function donorShortLabel(name, max = 24) {
  const c = CONTIG.get(name);
  const raw = String(donorLabel(name) ?? "").trim();
  const mapped = SHORT_DONOR_NAMES[c?.id] ?? SHORT_DONOR_NAMES[raw] ?? SHORT_DONOR_NAMES[name];
  if (mapped) return short(mapped, max);
  if (c && /^DF\d+$/.test(c.name) && (c.info?.Class || c.info?.Organism)) return dfamShortLabel(c, max);
  let s = raw
    .replace(/\s*\([^)]*copyright[^)]*\)/gi, "")
    .replace(/^(?:Artificial\s+)?(?:Cloning|Expression|Shuttle|Plasmid|Phagemid|Bacteriophage|Cosmid)\s+(?:vector|vehicle)\s+/i, "")
    .trim();
  if (s.length > max) {
    const head = s.split(/[,;]\s+|\s+(?:DNA sequence|complete sequence|complete cds|insertion sequence|used in)\b/i)[0].trim();
    if (head.length >= 4) s = head;
  }
  if (s.length > max) {
    s = s.replace(/\s+(?:strain|isolate|subsp\.?|complete genome|partial genome|complete sequence|complete cds|DNA sequence|insertion sequence|used in)\b.*$/i, "")
      .replace(/(?:alpha|beta|gamma)?herpesvirus/gi, "HV")
      .replace(/papillomavirus/gi, "PV")
      .replace(/polyomavirus/gi, "PyV")
      .replace(/adenovirus/gi, "AdV")
      .replace(/retrovirus/gi, "RV")
      .replace(/parvovirus/gi, "ParvoV")
      .replace(/cytomegalovirus/gi, "CMV")
      .replace(/bacteriophage/gi, "Phage")
      .replace(/\btype\s+/gi, "")
      .trim();
    const bi = /^([A-Z][a-z]+)_([a-z]+)(?:_.*)?$/.exec(s);
    if (bi) s = `${bi[1][0]}. ${bi[2]}`;
    else s = s.replace(/([a-z])_([a-z])/gi, "$1 $2").replace(/\s+/g, " ").trim();
  }
  return short(s || raw, max);
}
const BIO_KINDS = new Set(["virus", "foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "bacterial_te", "shared_te", "transposon"]);
const isBioKind = kind => BIO_KINDS.has(kind);
function donorFamily(name) {
  const c = CONTIG.get(name);
  if (!c) return "Other";
  if (c.info?.Family) return String(c.info.Family);
  if (c.info?.Superfamily) return String(c.info.Superfamily);
  if (c.kind === "virus") return String(c.info?.Phage ?? "").toLowerCase() === "true" ? "Bacteriophages" : c.label;
  if (c.kind === "vector") {
    const lbl = String(c.label ?? "");
    if (/illumina|nextera|truseq|nebnext|rubicon|thruplex|primer|adapter|oligo/i.test(lbl)) return "Sequencing primers & adapters";
    if (/cloning|expression|shuttle|plasmid|phagemid|cosmid|puc|pegfp|pt2|pbluescript|pfosill/i.test(lbl)) return "Cloning & expression vectors";
    return "Other lab vectors";
  }
  if (c.kind === "control") return "Negative controls";
  return KIND_NAMES[c.kind] ?? upper(c.kind);
}
const _GT_PC = "protein-coding gene", _GT_LNC = "RNA, long non-coding";
const GENE_FALLBACK = Object.fromEntries([
  ["PCAT1", "prostate cancer associated transcript 1", _GT_LNC, "8q24.21", "MYC locus lncRNA; frequent HPV18 integration hotspot in HeLa"],
  ["CASC19", "cancer susceptibility 19", _GT_LNC, "8q24.21", "MYC locus lncRNA; recurrent HPV18 integration site"],
  ["CCAT1", "colon cancer associated transcript 1", _GT_LNC, "8q24.21"],
  ["PVT1", "Pvt1 oncogene", _GT_LNC, "8q24.21"],
  ["MYC", "MYC proto-oncogene, bHLH transcription factor", _GT_PC, "8q24.21"],
  ["POU5F1B", "POU class 5 homeobox 1B", _GT_PC, "8q24.21"],
  ["TERT", "telomerase reverse transcriptase", _GT_PC, "5p15.33"],
  ["KMT2B", "lysine methyltransferase 2B", _GT_PC, "19q13.12"],
  ["CCNE1", "cyclin E1", _GT_PC, "19q12"],
  ["TP53", "tumor protein p53", _GT_PC, "17p13.1"],
  ["TP63", "tumor protein p63", _GT_PC, "3q28"],
  ["ARID5B", "AT-rich interaction domain 5B", _GT_PC, "10q21.2"],
  ["FHIT", "fragile histidine triad diadenosine triphosphatase", _GT_PC, "3p14.2"],
  ["LRP1B", "LDL receptor related protein 1B", _GT_PC, "2q22.1-q22.2"],
  ["MACROD2", "mono-ADP ribosylhydrolase 2", _GT_PC, "20p12.1"],
  ["RAD51B", "RAD51 paralog B", _GT_PC, "14q24.1"],
  ["BACH2", "BTB domain and CNC homolog 2", _GT_PC, "6q15"],
  ["MKL2", "myocardin related transcription factor B (MRTFB)", _GT_PC, "16p13.12"],
  ["STAT5B", "signal transducer and activator of transcription 5B", _GT_PC, "17q21.2"],
  ["TRBV6-1", "T cell receptor beta variable 6-1", "T cell receptor gene", "7q34"],
  ["EBF2", "EBF transcription factor 2", _GT_PC, "8p21.2"],
  ["SSX2IP", "SSX family member 2 interacting protein", _GT_PC, "1p22.3"],
].map(([sym, name, type, location, group]) => [sym, group ? { name, type, location, group } : { name, type, location }]));
function geneInfoOf(name) {
  const key = String(name ?? "").trim();
  if (!key) return null;
  return DOC?.gene_info?.[key] ?? DOC?.gene_info?.[key.toUpperCase()] ?? GENE_FALLBACK[key.toUpperCase()] ?? null;
}
function geneHoverLines(geneName, { link = true } = {}) {
  const name = String(geneName ?? "").trim();
  if (!name) return [];
  const up = name.toUpperCase();
  const info = geneInfoOf(name);
  const lines = [info?.name ? `${name} — ${info.name}` : name];
  const meta = joinDot(info?.type, info?.location, info?.group ? short(String(info.group), 56) : "");
  if (meta) lines.push(meta);
  const hits = BY_GENE.get(up) ?? [];
  const hitModelHolder = hits.find(t => (t.gene_models ?? []).some(m => String(m.name ?? "").toUpperCase() === up));
  const modelEntry = hitModelHolder
    ? { chr: hitModelHolder.chr, model: hitModelHolder.gene_models.find(each => String(each.name ?? "").toUpperCase() === up) }
    : GENE_MODELS_BY_NAME.get(up);
  if (modelEntry?.model) {
    const m = modelEntry.model;
    const span = m.end >= m.start ? m.end - m.start + 1 : 0;
    const parts = [`${modelEntry.chr}:${number(m.start)}–${number(m.end)}`];
    if (span) parts.push(distance(span));
    if (m.strand && m.strand !== ".") parts.push(`${m.strand === "-" ? "−" : "+"} strand`);
    if (m.exons?.length) parts.push(plural(m.exons.length, "exon"));
    lines.push(parts.join(" · "));
  }
  if (hits.length) {
    const sampleSet = new Set(hits.flatMap(t => t.v.samples));
    const studySet = new Set([...sampleSet].map(s => BY_SAMPLE.get(s)?.study || s));
    const best = least(hits.map(t => t.v.tier || 9)) % 9;
    const bestHit = hits.reduce((b, x) => ((x.rank || 9e9) < (b.rank || 9e9) || ((x.rank || 9e9) === (b.rank || 9e9) && (x.v.tier || 9) < (b.v.tier || 9)) ? x : b), hits[0]);
    const bestLbl = V4_SCHEMA && best && bestHit?.v.evGrade ? evTag(bestHit.v) : sTierWord(best);
    const wheres = unique(hits.map(t => WHERE[t.v.where] ?? t.v.where).filter(Boolean));
    lines.push(`${plural(hits.length, "putative insertion")} in ${plural(sampleSet.size, "sample")}${studySet.size > 1 ? ` (${plural(studySet.size, "study", "studies")})` : ""} · best ${bestLbl}${wheres.length ? ` · ${wheres.join("/")}` : ""}`);
    if (MULTI) {
      const donors = unique(hits.map(t => t.v.donor));
      if (donors.length) lines.push(`Donors: ${listOf(donors.map(d => donorShortLabel(d, 20)), 4)}`);
    }
  }
  if (watch.names.includes(up)) lines.push("On your watchlist");
  if (link) lines.push("Click to open gene page");
  return lines;
}
function sampleDonorFacts(sample, { showMod = true } = {}) {
  if (!sample) return "";
  const arm = sampleArmLabel(sample), da = shortDonorAge(sample);
  return [
    da ? `Age ${da}` : "",
    sample.donor_sex ? upper(sample.donor_sex) : "",
    sample.cell_line ? `Cell line ${sample.cell_line}` : "",
    sample.tissue ? `Tissue: ${sample.tissue}` : "",
    sample.disease ? `Disease: ${sample.disease}` : "",
    arm ? `Arm: ${arm}` : "",
    showMod && sampleModality(sample) ? `Modality: ${MOD_INFO[sampleModality(sample)][0]}` : "",
    sample.ethnicity ? `Ancestry: ${sample.ethnicity}` : "",
  ].filter(Boolean).join(" · ");
}
function sampleHoverLines(sampleOrName) {
  const sample = typeof sampleOrName === "string" ? BY_SAMPLE.get(sampleOrName) : sampleOrName;
  if (!sample) return [String(sampleOrName ?? "")];
  const gLbl = sampleGroupLabel(SAMPLE_GROUP.get(sample.name) ?? classifySampleGroup(sample));
  const head = joinDot(sample.name, gLbl, sample.cell_line || "");
  const lines = [head];
  const facts = sampleDonorFacts(sample);
  lines.push(facts || "Donor age/sex/tissue not recorded in BioSample");
  if (sample.study || sample.study_title) lines.push([sample.study, sample.study_title ? short(sample.study_title, 78) : ""].filter(Boolean).join(": "));
  else if (sample.description) lines.push(short(sample.description.split("|")[0].trim(), 84));
  const [rv] = rpmPair(sample), rpmTxt = rv === "n/a" ? "n/a (LR direct)" : rv !== "–" ? `${rv} ${SCREEN?.cells ? "donor" : "all-pair"} RPM` : "";
  const stats = joinDot(sample.biosample || "", formatDepthX(sample) ? `${formatDepthX(sample)} WGS` : "", sample.sequenced ? `${number(sample.sequenced)} ${isLrSample(sample) ? "reads" : "pairs"}` : "", rpmTxt);
  if (stats) lines.push(stats);
  const sb = sentinelBadge(sample);
  if (sb) lines.push(sb.tip[0]);
  return lines;
}

// Donor contigs with annotations and metadata.
function buildContigs(doc) {
  const listed = [...(doc.donor?.contigs ?? [])], seen = new Set(listed.map(e => e.name));
  const lib = new Map((doc.library ?? []).map(e => [e.name, e])), scr = new Map((doc.screen?.donors ?? []).map(e => [e.name, e]));
  for (const e of [...(doc.library ?? []), ...(doc.screen?.donors ?? [])]) if (!seen.has(e.name)) { seen.add(e.name); listed.push(e); }
  if (listed.length !== 1) {
    const mk = (nm, lb, k, D, A, r) => ({ name: nm, label: lb, kind: k, length: r?.length ?? 0, circular: Boolean(r?.circular), info: { ...(r?.info ?? {}), Description: r?.info?.Description || D, ...(A ? { Accession: A } : {}) } });
    const synth = nm => {
      if (nm === "assembled_unknown") return mk(nm, "Unclassified contig", "donor", "Ref-free assembled contig with no database hit");
      if (nm.startsWith("V5|") || nm.startsWith("V3|")) { const id = nm.slice(3), r = lib.get(id) ?? scr.get(id); return mk(nm, r?.label ? `${r.label} (assembled)` : id, r?.kind ?? "donor", `Ref-free assembled contig (MMseqs2 screen_${nm[1] === "5" ? "v5" : "v3"})`, "", r); }
      for (const [pf, k, d] of [["VIRAL|", "virus", "Ref-free assembled contig (MMseqs2 viral RefSeq)"], ["DFAM_EUK|", "foreign_euk_te", "Dfam 4.0 non-mammalian eukaryotic TE (MMseqs2)"], ["V4ADDON|", "donor", "Ref-free assembled contig (MMseqs2 add-on library)"]]) if (nm.startsWith(pf)) { const id = nm.slice(pf.length); return mk(nm, id, k, d, id); }
      if (nm.startsWith("SENTINEL_")) { const br = nm.indexOf("|"), bk = br > 9 ? nm.slice(9, br) : "sentinel", ac = br >= 0 ? nm.slice(br + 1) : nm; return mk(nm, `${bk}: ${ac}`, /fungi|parasite|protozoa|diet|vector/.test(bk) ? "euk_microbe_diet" : "negative_control", `Ref-free assembled contig (MMseqs2 ${bk} sentinel)`, ac); }
      return mk(nm, nm, "donor", "Add-on library donor sequence", nm);
    };
    for (const t of doc.transfers ?? []) {
      const nm = t.virus || t.breakpoint?.donor_chrom || t.joins?.find(j => j.donor_chrom)?.donor_chrom;
      if (nm && !seen.has(nm)) { seen.add(nm); listed.push(synth(nm)); }
    }
  }
  if (!listed.length && DONOR.length) listed.push({ name: DONOR.name, label: DONOR.name, length: DONOR.length, circular: DONOR.circular });
  MULTI = listed.length > 1;
  SCREEN = doc.screen?.donors?.length ? doc.screen : null;
  const gs = groupedBy(doc.donor?.genes ?? [], g => g.contig ?? "");
  CONTIG.clear(); LABEL_COUNTS = new Map(); BY_LABEL = new Map(); BY_ID_KEY = new Map(); BY_LABEL_LOWER = new Map();
  CONTIGS = listed.map((e, i) => {
    const lb = lib.get(e.name) ?? {}, sc = scr.get(e.name) ?? {}, len = e.length ?? lb.length ?? sc.length ?? DONOR.length, circ = Boolean(e.circular ?? lb.circular ?? DONOR.circular);
    const mn = MULTI ? gs.get(e.name) ?? [] : doc.donor?.genes ?? [], id = MULTI ? (e.label || lb.label || sc.label || e.name) : DONOR.name;
    const c = { name: e.name, id, label: VIRUS_NAMES[id] ?? id, kind: e.kind ?? lb.kind ?? sc.kind ?? "donor", length: len, circular: circ, index: i, genes: mn.map(g => withPieces(g, len, circ)), info: lb.info ?? e.info ?? null, sequence: lb.sequence ?? "" };
    CONTIG.set(c.name, c); LABEL_COUNTS.set(c.label, (LABEL_COUNTS.get(c.label) ?? 0) + 1);
    if (!BY_LABEL.has(c.label)) BY_LABEL.set(c.label, c.name);
    if (!BY_ID_KEY.has(c.id)) BY_ID_KEY.set(c.id, c.name);
    const lw = c.label.toLowerCase();
    if (!BY_LABEL_LOWER.has(lw)) BY_LABEL_LOWER.set(lw, c.name);
    return c;
  });
  KINDS = ["virus", "foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "human_te_control", "negative_control", "bacterial_te", "shared_te", "transposon", "vector", "control", "donor"].filter(k => CONTIGS.some(c => c.kind === k));
  for (const c of CONTIGS) if (!KINDS.includes(c.kind)) KINDS.push(c.kind);
  DONOR_TOTAL = doc.donor?.total_contigs || CONTIGS.length;
  DONOR_LIB_COUNTS = doc.donor?.library_counts || null;
}
function groupedBy(ls, key) { const gs = new Map(); for (const e of ls) { const nm = key(e), g = gs.get(nm); if (g) g.push(e); else gs.set(nm, [e]); } return gs; }
function withPieces(g, len, circ) {
  const raw = g.parts?.length ? g.parts : [[g.start, g.end]], cut = [];
  for (let [a, b] of raw) {
    if (!len) { cut.push([a, b]); continue; }
    if (circ) while (a > len) { a -= len; b -= len; }
    if (b > len && circ) cut.push([a, len], [1, b - len]); else cut.push([a, Math.min(b, len)]);
  }
  const m = [];
  for (const [a, b] of cut.filter(([a, b]) => b >= a).sort((x, y) => x[0] - y[0] || x[1] - y[1])) if (m.length && a <= m.at(-1)[1] + 1) m.at(-1)[1] = Math.max(m.at(-1)[1], b); else m.push([a, b]);
  return { ...g, pieces: m, wraps: circ && Boolean(len) && Math.max(g.end ?? 0, ...raw.map(e => e[1])) > len, spliced: Boolean(g.parts?.length > 1) };
}
const contigOf = nm => CONTIG.get(nm) ?? (MULTI ? null : CONTIGS[0] ?? null);
const donorLabel = nm => (MULTI ? CONTIG.get(nm)?.label ?? nm ?? "" : DONOR.name);
const kindName = k => KIND_NAMES[k] ?? `${upper(k)} sequences`;
const donorKey = nm => { const lb = donorLabel(nm); return (LABEL_COUNTS.get(lb) ?? 0) > 1 ? nm : lb; };
const donorFromKey = key => { if (key == null) return null; const s = String(key); return CONTIG.has(s) ? s : BY_LABEL.get(s) ?? BY_ID_KEY.get(s) ?? BY_LABEL_LOWER.get(s.toLowerCase()) ?? null; };
const donorPlace = (pt, fb) => (pt?.donor != null ? `${donorLabel(pt.donor_chrom ?? fb)}:${number(pt.donor)}` : "");
function buildRelations() {
  PAIRS = new Map(); READS = new Map(); SAMPLE_READS = new Map(); DONOR_READS_CACHE = new Map();
  for (const t of TRANSFERS) {
    const byS = PAIRS.get(t.v.donor) ?? new Map();
    PAIRS.set(t.v.donor, byS);
    for (const s of t.v.samples) (byS.get(s) ?? byS.set(s, []).get(s)).push(t);
  }
  const put = (d, s, rd, rt) => {
    const info = { reads: rd, per_million: rt };
    (READS.get(d) ?? READS.set(d, new Map()).get(d)).set(s, info);
    (SAMPLE_READS.get(s) ?? SAMPLE_READS.set(s, new Map()).get(s)).set(d, info);
  };
  if (SCREEN?.cells) for (const c of SCREEN.cells) { if (c.reads || c.per_million) put(c.donor, c.sample, c.reads ?? 0, c.per_million ?? 0); }
  else for (const s of SAMPLES) {
    const dp = s.donor_depth;
    if (dp?.contigs?.length) for (const e of dp.contigs) { if (e.reads) put(e.name, s.name, e.reads, s.sequenced ? e.reads / s.sequenced * 1e6 : 0); }
    else if (CONTIGS.length && s.donor_pairs) put(CONTIGS[0].name, s.name, s.donor_pairs, s.viral_fraction != null ? s.viral_fraction * 1e6 : 0);
  }
  for (const [d, row] of READS) {
    let reads = 0, perMillion = 0, peak = 0;
    for (const e of row.values()) { reads += e.reads ?? 0; perMillion += e.per_million ?? 0; if ((e.per_million ?? 0) > peak) peak = e.per_million; }
    DONOR_READS_CACHE.set(d, { samples: row.size, reads, perMillion, peak });
  }
}
// Reads of a donor that match it over 20 to 29 bases only: a human genome has them by the thousand, so they do not say that the donor is there
const onlyShort = (donor, sample) => !READS.get(donor)?.has(sample) && (DEPTH_BY_SAMPLE.get(sample)?.get(donor)?.reads ?? 0) > 0;
// How much of a donor the samples hold: {samples: with reads of it, reads, perMillion: added over the samples, peak: the most in one}
const donorReads = name => DONOR_READS_CACHE.get(name) ?? EMPTY_READS;
const sampleStrongRpm = s => { const sr = SAMPLE_READS.get(s?.name); if (!sr) return null; let reads = 0, rpm = 0; for (const x of sr.values()) { reads += x.reads ?? 0; rpm += x.per_million ?? 0; } return { reads, rpm }; };
const studyCountOf = t => t.n_studies ?? unique(t.v.samples.map(s => BY_SAMPLE.get(s)?.study || s)).length;

// What is worked out once for each insertion, and kept in `transfer.v`. What takes longer to make (the joins, each sample's share, the cautions and the reasons in
// words) is made the first time it is asked for: a run of many samples has tens of thousands of insertions and most are never opened.
const LAZY_V = {};
const lazyV = (name, make) => Object.defineProperty(LAZY_V, name, { configurable: true, get() { return memo(this, name, make(this)); } });
lazyV("joins", v => v.transfer.joins ?? (v.point ? [v.point] : []));
lazyV("rows", v => (v.transfer.by_sample ?? deriveBySample(v.loci)).map(row => ({ ...row })));
lazyV("own", v => new Map(v.rows.map(row => [row.sample, row]))); // each sample's share
lazyV("detail", v => checklistOf(v.transfer, v, true)); // the checks in words, for the page of the insertion (13-checks.js)
lazyV("flags", v => { const own = v.detail.cautions, held = own.filter(flag => flag.code === "held"); return [...held, ...(v.transfer.flags ?? []), ...own.filter(flag => flag.code !== "held")]; });
lazyV("flagCodes", v => {
  const raw = v.checks.codes.length ? (v.held ? ["held", ...v.engineCodes, ...v.checks.codes.filter(code => code !== "held")] : [...v.engineCodes, ...v.checks.codes]) : v.engineCodes;
  if (raw.length < 2) return raw;
  const ord = c => (c === "held" ? -1 : HELD_RANK.has(c) ? HELD_RANK.get(c) : 999);
  return unique(raw).sort((a, b) => ord(a) - ord(b));
}); // what the lists ask of the cautions: only the codes, severity-sorted so hard blockers lead
lazyV("why", v => v.transfer.why ?? []);
lazyV("donors", v => Object.entries(v.transfer.viruses ?? { [v.donor]: v.transfer.fragments ?? 0 }).sort((a, b) => b[1] - a[1]));
function legacyDisp(tier, codes, sig) {
  if (tier >= 1 && tier <= 3) return ["P" + tier, "pass"];
  if (tier === 4) return ["P4", "sub_threshold"];
  if (codes.some(c => c === "lab_vector" || c === "negative_control" || c === "index_hop_veto" || c === "organism_background")) return ["P4", "control"];
  if (codes.some(c => c === "numt_paralog" || c === "mitochondrial" || c === "unplaced_contig" || c === "known_human_te_site")) return ["P4", "compartment"];
  if (codes.some(c => c === "low_uniqueness" || c === "donor_absent")) return ["P4", "ambiguous"];
  if (!sig || codes.some(c => c === "short_mates")) return ["P4", "sub_threshold"];
  return ["P4", "artifact"];
}
function prepare(t, idx) {
  const loci = t._m ?? (t.loci ?? []).map(k => BY_KEY.get(k)).filter(Boolean);
  const lead = loci.reduce((b, l) => (!b || (l.score ?? 0) > (b.score ?? 0) ? l : b), null), pt = t.breakpoint ?? null;
  const ss = t.samples ?? unique(loci.map(l => l.sample)), gs = geneNames(t.genes), tier = Number(t.tier) || 0;
  const at = pt?.recipient ?? Math.round(((t.start ?? 0) + (t.stop ?? 0)) / 2);
  const donor = t.virus || pt?.donor_chrom || t.joins?.find(j => j.donor_chrom)?.donor_chrom || CONTIGS[0]?.name || "";
  const locusText = pt ? place(t.chr, pt.recipient) : region(t.chr, t.start, t.stop);
  const rawCodes = t.flag_codes ?? (t.flags ?? []).map(f => f.code), effT = tier === 5 ? 5 : tier && t.significant === false ? 4 : tier;
  const [fbG, fbD] = t.ev_grade && t.disposition ? [t.ev_grade, t.disposition] : legacyDisp(effT, rawCodes, t.significant !== false);
  const v = Object.assign(Object.create(LAZY_V), {
    transfer: t, index: idx, loci, lead, point: pt, samples: ss, genes: gs, at, donor, locusText, autoFlags: NONE,
    tier: effT, evGrade: t.ev_grade || fbG, evSub: t.ev_sub || fbG, disp: t.disposition || fbD,
    dispReasons: Array.isArray(t.disp_reasons) ? t.disp_reasons : NONE, originTag: t.origin_tag || "", proofGap: t.proof_gap || "",
    log10ECohort: finite(t.log10_e_cohort) ? t.log10_e_cohort : null, cohSig: t.coh_sig !== false, significant: t.significant !== false,
    rank: t.rank ?? idx + 1, held: [1, 2].includes(Number(t.held)) ? Number(t.held) : 0, counted: finite(t.counted_pairs) ? t.counted_pairs : null,
    nsamples: ss.length || t.n_samples || 0, crossing: sum(loci, "pairs") || t.reads || 0, fragments: t.fragments ?? sum(loci, "fragments"),
    sure: loci.length && loci.every(l => l.unique != null) ? sum(loci, "unique") : null,
    chimeric: t.split ?? sum(loci, "split"), hybrid: t.discordant ?? sum(loci, "discordant"), shared: sum(loci, "shared"),
    reads: t.reads ?? sum(loci, "reads"), orientation: t.orientation ?? pt?.orientation ?? null,
    where: t.where ?? lead?.where ?? "", nearest: lead?.nearest ?? "", distance: lead?.distance,
    source: t.source === "assembled" ? "assembled" : "library",
    comp: t.compartment === "mitochondrial" || MITOCHONDRIAL.test(t.chr ?? "") ? "mitochondrial" : "nuclear",
    meth: t.meth ?? null, name: gs.length ? gs[0] : locusText,
    position: (CHROM.get(t.chr)?.index ?? 999) * 1e10 + at, joinText: donorPlace(pt, donor),
  });
  v.engineCodes = rawCodes;
  v.checks = checklistOf(t, v);
  v.tsdEnds = transferTsdEnds(t, v);
  v.t5Bucket = t5Bucket(v);
  return v;
}

// A sample's share of an insertion, for a document that does not say it (by_sample is new in version 3)
function deriveBySample(loci) {
  const rows = new Map();
  for (const l of loci) {
    const rw = rows.get(l.sample) ?? { sample: l.sample, locus: l.key, reads: 0, fragments: 0, split: 0, discordant: 0, score: 0, confidence: "low", breakpoint: null, best: -1 };
    for (const k of ["reads", "fragments", "split", "discordant", "score"]) rw[k] += l[k] ?? 0;
    if ((CONFIDENCE[l.confidence] ?? 0) > CONFIDENCE[rw.confidence]) rw.confidence = l.confidence;
    if ((l.score ?? 0) > rw.best) { rw.best = l.score ?? 0; rw.locus = l.key; const p = l.breakpoints?.[0]; rw.breakpoint = p ? { recipient: p.recipient, donor: p.donor } : null; }
    rows.set(l.sample, rw);
  }
  return [...rows.values()].map(({ best, ...rw }) => rw).sort((a, b) => b.fragments - a.fragments);
}

// ---------- Addresses ----------

const insertionHref = (transfer, more = {}) => address(`insertion/${transfer.id}`, more);
const sampleHref = name => address(`sample/${encodeURIComponent(name)}`);
const qualityHref = name => address(name ? `quality/${encodeURIComponent(name)}` : "quality");
const geneHref = (name, more) => address(`gene/${encodeURIComponent(name)}`, more);
// A donor sequence, at a base of it, with one sample's depth first, or with the join of an insertion marked
const donorHref = (name, more) => address(`donor/${encodeURIComponent(name)}`, more);
const placeHref = locus => address(`place/${encodeURIComponent(locus.key)}`);
// An address of the page: a path, and what is asked of it. A list of values is written as the same name several times.
function address(path, more = {}) {
  const query = new URLSearchParams();
  for (const [key, value] of Object.entries(more ?? {})) for (const each of Array.isArray(value) ? value : [value]) if (each != null && each !== "" && each !== false) query.append(key, each === true ? "1" : each);
  const text = query.toString().replaceAll("%2C", ",").replaceAll("%3A", ":"); // both may stand in an address, and read better
  return `#/${path}${text ? `?${text}` : ""}`;
}

// ---------- The ends of an insertion ----------

// The best join on each side. The engine's own choice stands for its side; the other side has its strongest. Two joins that contradict each
// other (another direction, another donor, or far apart) are not the two ends of one insertion, so then only the better one is an end. A cut, where no
// read says what lies beyond, is taken for the other end only right beside the first.
function endsOf(joins, best) {
  const own = flank => (best?.flank === flank ? best : joins.find(join => join.flank === flank)) ?? null;
  let left = own("L"), right = own("R");
  if (left && right) {
    const turned = left.orientation && right.orientation && left.orientation !== right.orientation, apart = Math.abs(left.recipient - right.recipient) > (left.donor != null && right.donor != null ? 500 : 50);
    const other = left.donor_chrom && right.donor_chrom && left.donor_chrom !== right.donor_chrom;
    if (turned || apart || other) { const keepLeft = best ? best.flank === "L" : (left.fragments ?? 0) >= (right.fragments ?? 0); if (keepLeft) right = null; else left = null; }
  }
  return { left, right };
}
// The two ends, and the stretch of the donor between them as far as the joins say
function joinsOf(t) {
  const { joins, orientation, point } = t.v, { left, right } = endsOf(joins, point);
  const solved = [left, right].filter(j => j?.donor != null);
  const towards = j => (j.flank === "L") === ((j.orientation ?? orientation) === "+");
  let stretch = null;
  const [first, last] = t.donor ?? [0, 0];
  const contig = contigOf(left?.donor_chrom ?? right?.donor_chrom ?? t.v.donor) ?? CONTIGS[0] ?? null;
  if (left?.donor != null && right?.donor != null && (left.orientation ?? orientation)) {
    const fwd = (left.orientation ?? orientation) === "+", [from, to] = [left.donor, right.donor], span = fwd ? from <= to : from >= to;
    stretch = span || !contig?.circular ? { kind: "span", from: Math.min(from, to), to: Math.max(from, to) } : { kind: "wrap", from: fwd ? from : to, to: fwd ? to : from };
  } else if (solved.length) {
    const j = solved[0], up = towards(j);
    stretch = { kind: "rough", from: up ? j.donor : Math.min(first || j.donor, j.donor), to: up ? Math.max(last, j.donor) : j.donor };
  } else if (last > 0) stretch = { kind: "rough", from: first, to: last };
  return { left, right, solved, stretch, towards, contig };
}
function genesInStretch(stretch, contig = CONTIGS[0]) {
  if (!stretch) return [];
  const spans = stretch.kind === "wrap" && contig?.circular ? [[stretch.from, contig.length || DONOR.length], [1, stretch.to]] : [[Math.min(stretch.from, stretch.to), Math.max(stretch.from, stretch.to)]];
  return (contig?.genes ?? []).filter(g => g.kind !== "LTR" && spans.some(([a, b]) => g.pieces.some(([f, l]) => l >= a && f <= b))).sort((a, b) => a.start - b.start);
}
function featureText(pos, contig) {
  if (pos == null) return "";
  const found = ((typeof contig === "string" ? contigOf(contig) : contig ?? CONTIGS[0])?.genes ?? []).filter(g => g.pieces.some(([a, b]) => pos >= a && pos <= b));
  if (!found.length) return "";
  const nr = [...found].sort((a, b) => (a.end - a.start) - (b.end - b.start)), ltr = nr.find(g => g.kind === "LTR");
  return ltr ? `in the ${ltr.name} LTR` : `in ${nr[0].name}`;
}
function spotText(t) {
  if (!ANNOTATED) return "";
  const { genes: gs, where: w, nearest: nr, distance: away } = t.v;
  if (gs.length) {
    const nm = gs.length > 1 ? `${gs[0]} and ${plural(gs.length - 1, "more gene")}` : gs[0];
    return w === "exon" ? `in an exon of ${nm}` : w === "intron" ? `in an intron of ${nm}` : `in ${nm}`;
  }
  return nr ? `between genes, ${distance(away)} from ${nr}` : w === "intergenic" ? "between genes" : "";
}
const watch = {
  names: store.get("watch", []),
  has: t => watch.names.length > 0 && t.v.genes.some(n => watch.names.includes(n.toUpperCase())),
  add(n) { const c = n.trim().toUpperCase(); if (c && !watch.names.includes(c)) { watch.names.push(c); store.set("watch", watch.names); } },
  remove(n) { watch.names = watch.names.filter(e => e !== n); store.set("watch", watch.names); },
};

// ---------- Places as text ----------

function parseRegion(text) {
  const found = /^(\w[\w.-]*):([\d,]+)(?:[-–]([\d,]+))?$/i.exec(text.trim());
  if (!found) return null;
  const start = Number(found[2].replaceAll(",", "")), stop = found[3] ? Number(found[3].replaceAll(",", "")) : start;
  return { chr: found[1].toLowerCase().startsWith("chr") || !CHROM.has(`chr${found[1]}`) ? found[1] : `chr${found[1]}`, start: Math.min(start, stop), stop: Math.max(start, stop) };
}
const overlaps = (item, area, slack = 0) => item.chr.toLowerCase() === area.chr.toLowerCase() && item.stop >= area.start - slack && item.start <= area.stop + slack;
const chromosomeLabel = name => name.replace(/^chr/, "");
const genomePosition = (chr, position) => (CHROM.has(chr) ? CHROM.get(chr).offset + position : null);
// chr:start-stop with 150 bases on each side, as a genome browser takes it: the window that the first Wallaby opened IGV with
const PADDING = 150;
const igvLocus = item => `${item.chr}:${Math.max(1, item.start - PADDING)}-${item.stop + PADDING}`;

// ---------- Files ----------

function csvField(value) {
  const text = value == null ? "" : String(value);
  return /[",\n\r]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}
// The checks of an insertion in a word for a sheet: P passed, F failed, . does not apply, and a * for an LTR end of the donor. Not the marks of the page, which start with a + or a - that a sheet takes for a formula.
const checksText = checks => checks.states.map(state => ({ pass: "P", fail: "F", na: "." }[state])).join("") + (checks.bonus ? "*" : "");
// `sample`: when the list is of one sample, what its reads alone would make of each insertion goes into a column of its own.
function insertionsCsv(list, sample = "") {
  const hd = ["samples", "locus_id", "chr", "start", "stop", "read_pairs", "genes", "where", "donor", "ev_grade", "ev_sub", "disposition", "disp_reasons", "origin_tag", "log10_e", "log10_e_cohort", "evidence", "tier", "join_recipient", "join_donor", "orientation", "n_samples", "fragments", "fit_only_here",
    "chimeric", "hybrid", "significant", "chance", "cautions", "why", "reads_stored", "checks_passed", "checks_failed", "checks_that_apply", "fingerprint", ...activeChecks().map(c => `check_${c.key}`), "check_ltr_end", ...(sample ? ["tier_from_this_sample_alone"] : [])];
  const rows = list.map(t => {
    const v = t.v;
    return [v.samples.join("|"), t.id, t.chr, t.start, t.stop, v.crossing, t.genes ?? "", v.where, CONTIG.get(v.donor)?.id ?? donorLabel(v.donor),
      v.evGrade || "", v.evSub || "", v.disp || "", (v.dispReasons ?? []).join("|"), v.originTag || "", t.log10_e ?? "", v.log10ECohort ?? "",
      v.tier ? tierInfo(v.tier).label : "", v.tier || "", v.point?.recipient, v.point?.donor, v.orientation, v.nsamples, v.fragments, v.sure, v.chimeric, v.hybrid, v.significant, tidyChance(t.chance ?? ""), v.flags.map(f => f.code).join("|"), v.why.join("; "), v.checks.reads ? "yes" : "no", v.checks.passed, v.checks.failed, v.checks.applicable, checksText(v.checks),
      ...v.checks.states.map(s => ({ pass: "yes", fail: "no", na: "" }[s])), v.checks.bonus ? "yes" : "", ...(sample ? [v.own.get(sample)?.tier ?? ""] : [])].map(csvField).join(",");
  });
  return `${hd.join(",")}\n${rows.join("\n")}\n`;
}
function insertionsBed(list, name = "Wallaby") {
  const cn = String(name || "Wallaby").replace(/["\r\n]+/g, " ").trim();
  const hd = `track name="${cn}" description="Wallaby putative insertions (PA=Pass, ST=Sub-threshold, AM=Ambiguous, CP=Compartment, CT=Control, AR=Artifact)" useScore=1`;
  const sc = { P1: 1000, P2: 750, P3: 500, P4: 250 }, dc = { pass: "PA", sub_threshold: "ST", ambiguous: "AM", compartment: "CP", control: "CT", artifact: "AR" };
  const rows = list.map(t => {
    const v = t.v, dS = donorShortLabel(v.donor, 24).replace(/[\s|]+/g, "_"), g = (v.genes[0] || "intergenic").replace(/[\s|]+/g, "_"), st = Math.max(0, (t.start ?? 1) - 1), sp = Math.max(st + 1, t.stop ?? st + 1);
    const val = V4_SCHEMA ? (v.disp === "pass" ? sc[v.evGrade] ?? 500 : Math.min(sc[v.evGrade] ?? 250, 300)) : ({ 1: 1000, 2: 750, 3: 500, 4: 250, 5: 100 }[v.tier] ?? 250);
    const tag = V4_SCHEMA ? `${v.evGrade || "P4"}-${dc[v.disp] ?? "XX"}` : `T${v.tier || 0}`, sd = v.orientation === "+" || v.orientation === "-" ? v.orientation : ".";
    return [t.chr, st, sp, `L${t.id}|${dS}|${g}|${tag}`, val, sd].join("\t");
  });
  return `${hd}\n${rows.join("\n")}${rows.length ? "\n" : ""}`;
}
function download(name, text, type = "text/csv") {
  const link = h("a", { href: URL.createObjectURL(new Blob([text], { type: `${type};charset=utf-8` })), download: name });
  document.body.append(link);
  link.click();
  setTimeout(() => { URL.revokeObjectURL(link.href); link.remove(); }, 500);
}
