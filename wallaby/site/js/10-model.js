// 10-model: the results document and what is worked out from it once, for the views to draw.
// Every field of the document may be missing (an older run, a run in progress): what is missing shows as nothing.
// Nothing here changes a finding: tiers, ranks, joins and counts are the engine's own. Which rows a list holds is in 11-filter.

const LABELS = { 1: "Tier 1 · Complete", 2: "Tier 2 · Strong", 3: "Tier 3 · Moderate", 4: "Tier 4 · Low", 5: "Tier 5 · Blocked" };
const DEFAULT_TIERS = [
  { tier: 1, label: LABELS[1], rule: "Both ends (≥2 split each, ≥1 pair) + TSD & outer ends, or ≥2 spanning long reads" },
  { tier: 2, label: LABELS[2], rule: "Both ends base-resolved (≥2 split each, ≥1 pair), ≥5 junction frags (≥2 split) + ≥2 pairs, or 1-mol verified HiFi/duplex" },
  { tier: 3, label: LABELS[3], rule: "Incomplete: ≥3 junction frags (≥2 split) only, ≥5 pairs only, or verified assembled contig" },
  { tier: 4, label: LABELS[4], rule: "Clean biological call passing all gates (<3 frags & <5 pairs, or within chance)" },
  { tier: 5, label: LABELS[5], rule: "Failed hard gate (vector, neg. control, NUMT, repeat, chrM, unplaced, artifact) or proof floor" },
];
const WHERE = { exon: "exon", intron: "intron", intergenic: "between genes" };
const CONFIDENCE = { low: 0, medium: 1, high: 2 };
const STAGES = ["queued", "waiting", "reading", "scanning", "archiving", "aligning", "evidence", "done"];
const KIND_NAMES = {
  foreign_euk_te: "Foreign eukaryotic TEs", bacterial_mge: "Bacterial MGEs", euk_microbe_diet: "Microbes, fungi & diet",
  virus: "Viruses & phages", human_te_control: "Human TE controls", negative_control: "Negative controls",
  bacterial_te: "Bacterial-only TEs", shared_te: "Shared TEs", transposon: "Transposons", vector: "Lab vectors", control: "Negative controls", donor: "Other sequences",
},
  KIND_WORD = {
    foreign_euk_te: "foreign eukaryotic TE", bacterial_mge: "bacterial MGE", euk_microbe_diet: "microbe / diet DNA",
    virus: "virus / phage", human_te_control: "human TE control", negative_control: "negative control",
    bacterial_te: "bacterial-only TE", shared_te: "shared bacterial/human TE", transposon: "transposon", vector: "lab vector", control: "negative control", donor: "sequence",
  },
  KIND_TIPS = {
    bio: "Foreign biological donors (excludes human TE & negative controls)",
    foreign_euk_te: "Non-mammalian eukaryotic transposons (Dfam 4.0 curated)",
    bacterial_mge: "Bacterial insertion sequences, transposons & ICEs",
    euk_microbe_diet: "Commensal fungi, gut parasites, protozoa, dietary & vector DNA",
    virus: "Human viruses & bacteriophages (RefSeq Viral)",
    human_te_control: "Endogenous human L1HS/AluY/SVA/HERV-K positive-control comparator",
    negative_control: "Extremophile archaea, synthetic decoys & lab vectors (FP baseline)",
    bacterial_te: "Transposons found only in bacteria", shared_te: "Transposons shared between bacteria & humans", transposon: "Mobile DNA elements", vector: "Cloning vectors, primers & adapters (decoy sink)", control: "Non-human negative control elements", donor: "Other donor sequences",
  },
  SG_TIPS = { cohort: "Primary human samples (excludes controls)", control_cell_line: "Lab cell lines — positive controls with known integrations (e.g. HeLa/HPV18, HEK293/HAdV-5, BC-3/KSHV)", control_primary: "Primary positive-control samples with known viral integrations (e.g. HIV-1, HBV, HPV16)", primary_blood: "Blood, PBMC, saliva or marrow", primary_solid: "Non-tumor solid tissue", primary_tumor: "Tumor tissue or blood malignancy" };

let DOC = null, META = {}, DONOR = { name: "donor", length: 0, genes: [] }, RECIP = { name: "recipient", chromosomes: [] };
let SAMPLES = [], TRANSFERS = [], LOCI = [], FAILURES = {}, RUN = { jobs: [], telemetry: [], usage: {} };
let TIERS = [], ALPHA = 0.05, ANNOTATED = true, GENOME = 0, GRADED = true, AUTO_TIER5 = false;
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
function tierBullets(tier) {
  const hf = META.calling?.high_fragments ?? 5, cs = META.calling?.confident_split ?? 3;
  if (tier === 1) return [`Both ends (≥2 split each, ≥${number(cs)} frags, ≥1 pair) + TSD & outer ends`, "Or ≥2 spanning long reads", ...(PROVEN_BY_ENGINE ? ["Passes ≥35 bp overhang (≥30 unique), donor & artifact gates"] : [])];
  if (tier === 2) return [`Both ends resolved (≥2 split each, ≥${number(cs)} frags, ≥1 pair)`, `Or ≥${number(hf)} junction frags (≥2 split) + ≥2 pairs, or 1-mol HiFi/duplex`];
  if (tier === 3 && (cs !== 3 || hf !== 5)) return [`Incomplete: ≥${number(cs)} frags (≥2 split) only, ≥${number(cs + 2)} pairs only, or verified assembled contig`];
  if (tier === 4 && cs !== 3) return [`Clean call passing all gates (<${number(cs)} frags & <${number(cs + 2)} pairs, or E ≥ α)`];
  const rule = tierInfo(tier).rule;
  return rule ? [upper(rule)] : [];
}
const tierTip = (tier, extra = "") => [tierInfo(tier).label, ...tierBullets(tier).map(b => `• ${b}`), extra || ""].filter(Boolean);

// ---------- Taking a document in ----------

const LIVE_DONOR_ALIASES = {
  "NC_001802.1": ["K03455.1", 454],
  "gnl|uv|J02400.1:1-5243-49": ["NC_001669.1", 0],
  "gnl|uv|J02459.1:1-48502-49": ["NC_001416.1", 0],
  "NC_075191.1": ["J04353.1", 0],
  "NC_075233.1": ["M12732.1", 0],
  "NC_075269.1": ["X74479.1", 0],
  "NC_075270.1": ["X74481.1", 0],
  "NC_001405.1": ["AC_000007.1", 0],
};

function canonicalizeDocDonors(doc) {
  if (!doc || typeof doc !== "object") return doc;
  const hit = n => Boolean(n && Object.prototype.hasOwnProperty.call(LIVE_DONOR_ALIASES, n));
  const hasAlias = (doc.donor?.contigs ?? []).some(c => hit(c?.name))
    || (doc.transfers ?? []).some(t => hit(t?.virus) || Object.keys(t?.viruses ?? {}).some(hit))
    || (doc.loci ?? []).some(l => hit(l?.virus) || Object.keys(l?.viruses ?? {}).some(hit))
    || (doc.screen?.cells ?? []).some(c => hit(c?.donor));
  if (!hasAlias) return doc;
  const canon = n => (hit(n) ? LIVE_DONOR_ALIASES[n][0] : n);
  const offOf = n => (hit(n) ? LIVE_DONOR_ALIASES[n][1] : 0);
  const remapBp = bp => {
    if (!bp || !hit(bp.donor_chrom)) return bp;
    const [target, off] = LIVE_DONOR_ALIASES[bp.donor_chrom];
    return { ...bp, donor_chrom: target, ...(typeof bp.donor === "number" ? { donor: bp.donor + off } : {}) };
  };
  const remapVotes = map => {
    const out = {};
    for (const [k, v] of Object.entries(map)) {
      const ck = canon(k);
      out[ck] = (out[ck] ?? 0) + (Number(v) || 0);
    }
    return out;
  };
  const dedupNamed = arr => {
    if (!Array.isArray(arr) || !arr.length) return { list: arr, dropped: [] };
    const present = new Set(arr.map(x => x?.name).filter(Boolean));
    const seen = new Set(), list = [], dropped = [];
    for (const item of arr) {
      const name = item?.name;
      if (!name) { list.push(item); continue; }
      if (hit(name)) {
        const target = canon(name);
        if (present.has(target) || seen.has(target)) { dropped.push(item); continue; }
        seen.add(target);
        list.push({ ...item, name: target });
      } else if (!seen.has(name)) {
        seen.add(name);
        list.push(item);
      } else {
        dropped.push(item);
      }
    }
    return { list, dropped };
  };
  if (doc.donor?.contigs?.length) {
    const { list, dropped } = dedupNamed(doc.donor.contigs);
    if (dropped.length) {
      doc.donor.contigs = list;
      if (typeof doc.donor.total_contigs === "number") doc.donor.total_contigs = Math.max(list.length, doc.donor.total_contigs - dropped.length);
      if (doc.donor.library_counts) {
        for (const c of dropped) if (c?.kind && typeof doc.donor.library_counts[c.kind] === "number") doc.donor.library_counts[c.kind] = Math.max(0, doc.donor.library_counts[c.kind] - 1);
      }
    }
  }
  if (doc.library?.length) doc.library = dedupNamed(doc.library).list;
  if (doc.screen) {
    if (doc.screen.donors?.length) doc.screen.donors = dedupNamed(doc.screen.donors).list;
    const sampleSets = new Map();
    if (doc.screen.cells?.length) {
      const merged = new Map();
      for (const cell of doc.screen.cells) {
        const donor = canon(cell.donor), key = `${donor}\0${cell.sample}`;
        const prev = merged.get(key);
        if (prev) {
          prev.reads = (prev.reads ?? 0) + (cell.reads ?? 0);
          prev.weak = (prev.weak ?? 0) + (cell.weak ?? 0);
          prev.per_million = (prev.per_million ?? 0) + (cell.per_million ?? 0);
          prev.insertions = (prev.insertions ?? 0) + (cell.insertions ?? 0);
        } else {
          merged.set(key, { ...cell, donor });
        }
        let ss = sampleSets.get(donor);
        if (!ss) { ss = new Set(); sampleSets.set(donor, ss); }
        ss.add(cell.sample);
      }
      doc.screen.cells = [...merged.values()];
    }
    if (doc.screen.by_donor?.length) {
      const merged = new Map();
      for (const row of doc.screen.by_donor) {
        const donor = canon(row.donor);
        const prev = merged.get(donor);
        if (prev) {
          prev.reads = (prev.reads ?? 0) + (row.reads ?? 0);
          prev.insertions = (prev.insertions ?? 0) + (row.insertions ?? 0);
          prev.samples = sampleSets.has(donor) ? sampleSets.get(donor).size : Math.max(prev.samples ?? 0, row.samples ?? 0);
        } else {
          merged.set(donor, { ...row, donor, ...(sampleSets.has(donor) ? { samples: sampleSets.get(donor).size } : {}) });
        }
      }
      doc.screen.by_donor = [...merged.values()];
    }
  }
  for (const sample of doc.samples ?? []) {
    const contigs = sample.donor_depth?.contigs;
    if (!contigs?.length) continue;
    const merged = new Map();
    for (const c of contigs) {
      const name = canon(c.name), isCanon = name === c.name;
      const prev = merged.get(name);
      if (prev) {
        const reads = (prev.reads ?? 0) + (c.reads ?? 0);
        const strong = (prev.strong ?? 0) + (c.strong ?? 0);
        merged.set(name, isCanon ? { ...c, name, reads, strong } : { ...prev, name, reads, strong });
      } else {
        merged.set(name, isCanon ? c : { ...c, name });
      }
    }
    sample.donor_depth.contigs = [...merged.values()];
  }
  for (const loc of doc.loci ?? []) {
    if (loc.viruses) loc.viruses = remapVotes(loc.viruses);
    if (loc.virus) loc.virus = canon(loc.virus);
    if (loc.breakpoints) loc.breakpoints = loc.breakpoints.map(remapBp);
    if (loc.breakpoint) loc.breakpoint = remapBp(loc.breakpoint);
    if (loc.detail?.length) {
      loc.detail = loc.detail.map(row => {
        if (!Array.isArray(row) || row.length < 5 || !Array.isArray(row[3])) return row;
        let changed = false;
        const dparts = row[3].map(part => {
          if (Array.isArray(part) && part.length >= 6 && hit(part[5])) {
            changed = true;
            const off = offOf(part[5]);
            return [part[0] + off, part[1] + off, part[2], part[3], part[4], canon(part[5])];
          }
          return part;
        });
        return changed ? [row[0], row[1], row[2], dparts, ...row.slice(4)] : row;
      });
    }
  }
  for (const tr of doc.transfers ?? []) {
    if (tr.viruses) {
      tr.viruses = remapVotes(tr.viruses);
      const top = Object.entries(tr.viruses).sort((a, b) => b[1] - a[1])[0]?.[0];
      if (top) tr.virus = top;
    } else if (tr.virus) {
      tr.virus = canon(tr.virus);
    }
    if (tr.joins) tr.joins = tr.joins.map(remapBp);
    if (tr.breakpoint) tr.breakpoint = remapBp(tr.breakpoint);
  }
  return doc;
}

function adopt(packed) {
  const doc = inflate(packed); // a packed document (05-pack.js) becomes the rows that the rest of the page reads; any other is as it is
  canonicalizeDocDonors(doc);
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
  TIERS = (has5 && mt.length >= 5 ? mt : DEFAULT_TIERS).map(e => ({ ...e, label: e.label ?? LABELS[e.tier] }));
  PROVEN_BY_ENGINE = engineProves(doc); // whether the engine's own checks of the first two tiers are in these results (13-checks.js)
  AUTO_TIER5 = !has5 && PROVEN_BY_ENGINE && (doc.transfers?.length ?? 0) > 0 && (CONTIGS.length > 10 || doc.transfers.length > 50);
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
  TRANSFERS = list.sort((a, b) => byChecks(a, b) || a.v.index - b.v.index); // the page's own order: the fewest failed checks first (13-checks.js)
  TRANSFERS.forEach((transfer, at) => { transfer.v.place = at + 1; }); // where it stands in that order; v.rank is the engine's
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
const AGE_DECADES = [
  { key: "0-9", label: "0–9", min: 0, max: 10 },
  { key: "10-19", label: "10–19", min: 10, max: 20 },
  { key: "20-29", label: "20–29", min: 20, max: 30 },
  { key: "30-39", label: "30–39", min: 30, max: 40 },
  { key: "40-49", label: "40–49", min: 40, max: 50 },
  { key: "50-59", label: "50–59", min: 50, max: 60 },
  { key: "60-69", label: "60–69", min: 60, max: 70 },
  { key: "70-79", label: "70–79", min: 70, max: 80 },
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
  ["control_cell_line", "Control (cell line)", "Pos. ctrl (cell)", "control", "sg-ctl-cell"],
  ["control_primary", "Control (primary)", "Pos. ctrl (primary)", "control", "sg-ctl-prim"],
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
const sampleGroupLabel = c => (!c ? "" : c === "cohort" ? "Cohort only" : c === "control" ? "Controls" : listOf(c.split(",").map(k => sampleGroupInfo(k)?.label ?? k), 4));
const sampleGroupMatches = (c, w) => !w || String(w).split(",").some(k => (k === "cohort" || k === "control" ? sampleGroupInfo(c)?.role === k : c === k));
function sampleGroupTag(s, { quietNormal = false } = {}) {
  const c = typeof s === "string" ? SAMPLE_GROUP.get(s) ?? "" : SAMPLE_GROUP.get(s?.name) ?? classifySampleGroup(s), g = sampleGroupInfo(c);
  return !g || (quietNormal && (c === "primary_blood" || c === "primary_solid")) ? null : tipOn(h("small", { class: `dtag ${g.cls}`, tabindex: "0" }, quietNormal || g.role === "control" ? g.short : g.label), () => [g.role === "control" ? `Positive-control sample (${c === "control_cell_line" ? "cell line" : "primary"})` : g.label, SG_TIPS[c] || ""].filter(Boolean));
}
// Orthogonal modality & barrier/tissue/infection context (keeps the 5 MECE SAMPLE_GROUPS intact)
const MOD_INFO = { clonal: ["Clonal", "ctx-clonal", "Natural clonal expansion / organoid / crypt"], hifi: ["HiFi", "info", "PacBio HiFi long-read WGS"], ont: ["ONT", "info", "Oxford Nanopore R10.4.1 WGS"], wga: ["WGA", "warn", "MDA/PTA/MALBAC amplified (chimera & dropout risk)"] };
const CTX_RE = [["intracellular", "Intracellular", "ctx-infect", /\b(?:chlamydia|salmonella|mycobacterium|tuberculosis|rickettsia|coxiella|legionella|listeria|intracellular)\b/i], ["mucosal", "Mucosal", "ctx-mucosal", /\b(?:colon|colorectal|rectum|gastric|stomach|pylori|ibd|crohn|ulcerative colitis|cf\b|cystic fibrosis|airway|bronch|mucosal)\b/i], ["oral", "Oral", "ctx-mucosal", /\b(?:saliva|buccal|oral|periodont|gingiv|plaque)\b/i], ["inflamed", "Inflamed", "ctx-mucosal", /\b(?:inflam|colitis|gastritis|ulcer)\b/i]];
function sampleModality(s) {
  if (!s) return "";
  if (s.wga) return "wga";
  const m = String(s.modality ?? "").toLowerCase();
  if (MOD_INFO[m]) return m;
  const inst = String(s.instrument ?? "").toLowerCase();
  if (/nanopore|promethion|minion|gridion/.test(inst)) return "ont";
  if (/pacbio|revio|sequel/.test(inst)) return "hifi";
  return "";
}
function sampleModalityTag(s) {
  const rec = typeof s === "string" ? BY_SAMPLE.get(s) : s, k = sampleModality(rec), info = MOD_INFO[k];
  return info ? tipOn(h("small", { class: `dtag ${info[1]}`, tabindex: "0" }, info[0]), info[2]) : null;
}
function sampleContext(s) {
  if (!s) return "";
  const explicit = String(s.tissue_context ?? "").toLowerCase();
  if (CTX_RE.some(([k]) => k === explicit)) return explicit;
  const blob = `${s.tissue ?? ""} ${s.disease ?? ""} ${s.infection ?? ""} ${s.sample_title ?? ""}`;
  return CTX_RE.find(([,,, re]) => re.test(blob))?.[0] ?? "";
}
function sampleContextTag(s) {
  const rec = typeof s === "string" ? BY_SAMPLE.get(s) : s, k = sampleContext(rec), hit = CTX_RE.find(([id]) => id === k);
  return hit ? tipOn(h("small", { class: `dtag ${hit[2]}`, tabindex: "0" }, hit[1]), `Barrier / infection context: ${hit[1]}`) : null;
}
const CORE_MODS = ["bulk", "clonal", "hifi", "ont"];
const MOD_ORDER = ["bulk", "clonal", "hifi", "ont", "wga"], MOD_LABEL = { bulk: "Bulk WGS", clonal: "Clonal", hifi: "HiFi", ont: "ONT", wga: "WGA" }, MOD_TIPS = { bulk: "Standard bulk short-read WGS", clonal: MOD_INFO.clonal[2], hifi: MOD_INFO.hifi[2], ont: MOD_INFO.ont[2], wga: MOD_INFO.wga[2] };
const CTX_ORDER = ["mucosal", "oral", "inflamed", "intracellular", "other"], CTX_LABEL = { mucosal: "Mucosal", oral: "Oral", inflamed: "Inflamed", intracellular: "Intracellular", other: "Other" };
const activeModKeys = () => { const have = new Set(SAMPLE_MOD.values()); return HAS_MODALITIES ? MOD_ORDER.filter(k => CORE_MODS.includes(k) || have.has(k)) : [...have]; };
const activeCtxKeys = () => (HAS_CONTEXTS ? CTX_ORDER : [...new Set(SAMPLE_CTX.values())]);
const PROOF_ORDER = ["longread", "meth_ok", "assembled"], PROOF_LABEL = { longread: "Long-read", meth_ok: "5mC ✓", assembled: "Assembled" }, PROOF_TIPS = { longread: "Spanned by ≥1 uninterrupted single-molecule long read", meth_ok: "Host-concordant mammalian 5mC CpG methylation", assembled: "Ref-free assembled overhang contig from .wra.cram" };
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
function transferProofs(t) {
  const out = [];
  if ((t.meth?.n_span ?? 0) > 0 || (t.v?.loci ?? []).some(l => l.long_reads?.length)) out.push("longread");
  if (t.meth?.ok === true) out.push("meth_ok");
  if (t.source === "assembled") out.push("assembled");
  return out;
}
const proofMatches = (t, w) => { if (!w) return true; const p = transferProofs(t); return String(w).split(",").some(k => p.includes(k)); };
const TSD_ORDER = ["tsd", "one_end", "none"],
  TSD_LABEL = { tsd: "TSD (both ends)", one_end: "1 end (LTR/TIR)", none: "None" },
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
  const tip = [`Sentinel: ${label} (${number(sen.checked)} reads)`, ...(sen.unexpected?.length ? ["Unexpected: " + sen.unexpected.map(fmt).join("; ")] : []), ...(sen.expected?.length ? ["Expected flora: " + sen.expected.map(fmt).join("; ")] : [])];
  return { label, cls, status: sen.status, tip };
}
function sampleDepthX(s) {
  if (!s || META?.library === "rna") return null;
  if (Number.isFinite(s.depth_x) && s.depth_x > 0) return { x: s.depth_x, exact: true };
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
function formatDepthX(s) {
  const d = s && typeof s === "object" && "x" in s ? s : typeof s === "string" ? SAMPLE_DEPTH.get(s) ?? sampleDepthX(BY_SAMPLE.get(s)) : SAMPLE_DEPTH.get(s?.name) ?? sampleDepthX(s);
  return d ? `${d.exact ? "" : "~"}${d.x >= 10 ? Math.round(d.x) : fixed(d.x, 1)}×` : "";
}

function logGamma(z) {
  const c = [676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
  let x = 0.99999999999980993;
  const zm = z - 1;
  for (let i = 0; i < c.length; i++) x += c[i] / (zm + i + 1);
  const t = zm + c.length - 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (zm + 0.5) * Math.log(t) - t + Math.log(x);
}

function betacf(a, b, x) {
  const maxIt = 200, eps = 3e-7, fpMin = 1e-30;
  const qab = a + b, qap = a + 1, qam = a - 1;
  let c = 1, d = 1 - qab * x / qap;
  if (Math.abs(d) < fpMin) d = fpMin;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= maxIt; m++) {
    const m2 = 2 * m;
    let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < fpMin) d = fpMin;
    c = 1 + aa / c; if (Math.abs(c) < fpMin) c = fpMin;
    d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < fpMin) d = fpMin;
    c = 1 + aa / c; if (Math.abs(c) < fpMin) c = fpMin;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < eps) break;
  }
  return h;
}

function betai(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
}

function corrPValue(r, n) {
  if (n < 3 || !Number.isFinite(r)) return null;
  if (Math.abs(r) >= 1 - 1e-12) return 0;
  const df = n - 2, t2 = (r * r * df) / (1 - r * r);
  return clamp(betai(df / 2, 0.5, df / (df + t2)), 0, 1);
}

function averageRanks(vals) {
  const order = vals.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]);
  const ranks = new Array(vals.length);
  for (let i = 0; i < order.length;) {
    let j = i;
    while (j + 1 < order.length && order[j + 1][0] === order[i][0]) j++;
    const avg = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) ranks[order[k][1]] = avg;
    i = j + 1;
  }
  return ranks;
}

function pearsonOf(xs, ys) {
  const n = xs.length;
  if (n < 2) return { r: 0, zeroVar: true, meanX: 0, meanY: 0, slope: 0, intercept: 0 };
  let sx = 0, sy = 0;
  for (let i = 0; i < n; i++) { sx += xs[i]; sy += ys[i]; }
  const meanX = sx / n, meanY = sy / n;
  let sxx = 0, syy = 0, sxy = 0;
  for (let i = 0; i < n; i++) { const dx = xs[i] - meanX, dy = ys[i] - meanY; sxx += dx * dx; syy += dy * dy; sxy += dx * dy; }
  if (sxx <= 1e-15 || syy <= 1e-15) return { r: 0, zeroVar: true, meanX, meanY, slope: 0, intercept: meanY };
  const slope = sxy / sxx;
  return { r: clamp(sxy / Math.sqrt(sxx * syy), -1, 1), zeroVar: false, meanX, meanY, slope, intercept: meanY - slope * meanX };
}

function ageCorrelationStats(points) {
  const n = points.length;
  const group = pred => {
    const sub = points.filter(pred);
    const mean = sub.length ? sub.reduce((a, p) => a + p.y, 0) / sub.length : null;
    const nonzero = sub.filter(p => p.y > 0).length;
    return { n: sub.length, mean, nonzero };
  };
  const young = group(p => p.x < 40), older = group(p => p.x >= 60);
  if (!n) return { n: 0, minX: 0, maxX: 0, meanX: 0, meanY: 0, slope: 0, slopeDecade: 0, intercept: 0, r: null, pPearson: null, rho: null, pSpearman: null, young, older, zeroVar: true };
  const xs = points.map(p => p.x), ys = points.map(p => p.y);
  const lin = pearsonOf(xs, ys), sp = pearsonOf(averageRanks(xs), averageRanks(ys));
  return {
    n, minX: Math.min(...xs), maxX: Math.max(...xs), meanX: lin.meanX, meanY: lin.meanY,
    slope: lin.slope, slopeDecade: lin.slope * 10, intercept: lin.intercept,
    r: lin.zeroVar ? null : lin.r, pPearson: lin.zeroVar || n < 3 ? null : corrPValue(lin.r, n),
    rho: sp.zeroVar ? null : sp.r, pSpearman: sp.zeroVar || n < 3 ? null : corrPValue(sp.r, n),
    young, older, zeroVar: lin.zeroVar,
  };
}

// The library calls some viruses by the name of their file. The page writes them as people do; the other name stays in the results and the CSV, and addresses and searches understand both.
// The same list is in report.py, for the plain-HTML answer.
const VIRUS_NAMES = { hpv16: "HPV16", hpv18: "HPV18", hbv: "HBV", htlv1: "HTLV-1", ebv: "EBV", kshv: "KSHV", hhv6a: "HHV-6A", hhv6b: "HHV-6B", mcpyv: "MCPyV", sv40: "SV40", aav2: "AAV2", hadv5: "HAdV-5", hpv31: "HPV31", hpv33: "HPV33", hpv45: "HPV45", hpv52: "HPV52", hpv58: "HPV58", bkpyv: "BKPyV", jcpyv: "JCPyV", b19v: "B19V", phage_lambda: "Phage λ", phage_mu: "Phage Mu", phage_p1: "Phage P1", crassphage: "crAssphage" };
const COMMON_NAMES = {
  hpv16: "Human papillomavirus 16 (HPV16)",
  hpv18: "Human papillomavirus 18 (HPV18)",
  hbv: "Hepatitis B virus (HBV)",
  htlv1: "Human T-lymphotropic virus 1 (HTLV-1)",
  ebv: "Epstein-Barr virus / Human gammaherpesvirus 4 (EBV)",
  kshv: "Kaposi's sarcoma-associated herpesvirus / HHV-8 (KSHV)",
  hhv6a: "Human betaherpesvirus 6A (HHV-6A)",
  hhv6b: "Human betaherpesvirus 6B (HHV-6B)",
  mcpyv: "Merkel cell polyomavirus (MCPyV)",
  sv40: "Simian virus 40 (SV40)",
  aav2: "Adeno-associated virus 2 (AAV2)",
  hadv5: "Human adenovirus 5 (HAdV-5)",
  hiv1: "Human immunodeficiency virus 1 (HIV-1)",
  "HIV-1": "Human immunodeficiency virus 1 (HIV-1)",
  hpv31: "Human papillomavirus 31 (HPV31)",
  hpv33: "Human papillomavirus 33 (HPV33)",
  hpv45: "Human papillomavirus 45 (HPV45)",
  hpv52: "Human papillomavirus 52 (HPV52)",
  hpv58: "Human papillomavirus 58 (HPV58)",
  bkpyv: "BK polyomavirus (BKPyV)",
  jcpyv: "JC polyomavirus (JCPyV)",
  b19v: "Human parvovirus B19 (B19V)",
  phage_mu: "Enterobacteria phage Mu (transposable phage)",
  phage_p1: "Enterobacteria phage P1",
  phage_lambda: "Enterobacteria phage lambda",
  crassphage: "Carjivirus communis (crAssphage)",
  CTnDOT: "Bacteroides conjugative transposon CTnDOT",
  Tn916: "Enterococcus conjugative transposon Tn916",
  Tn1546: "Enterococcus Tn3-family transposon Tn1546 (vanA)",
  Tn5397: "Clostridioides difficile conjugative transposon Tn5397",
  Tn551: "Staphylococcus aureus Tn3-family transposon Tn551",
  Tn554: "Staphylococcus aureus site-specific transposon Tn554",
  Tn4401: "Klebsiella pneumoniae Tn3-family transposon Tn4401 (KPC)",
  IS6110: "Mycobacterium tuberculosis IS3-family element IS6110",
  "Ll.LtrB": "Lactococcus lactis Group II intron Ll.LtrB",
  RmInt1: "Sinorhizobium meliloti Group II intron RmInt1",
};
const normKey = s => String(s ?? "").toLowerCase().replace(/[\s_-]+/g, "");
const COMMON_NORM = new Map(Object.entries(COMMON_NAMES).map(([k, v]) => [normKey(k), v]));
const DONOR_BLURBS = {
  kshv: "Oncogenic gammaherpesvirus causing Kaposi sarcoma & primary effusion lymphoma",
  hiv1: "Human lentivirus (retrovirus) integrating proviral DNA via LTRs (5 bp TSD)",
  hpv16: "High-risk papillomavirus linked to cervical & oropharyngeal cancers",
  hpv18: "High-risk papillomavirus linked to cervical cancer (integrated in HeLa)",
  hpv31: "High-risk papillomavirus linked to cervical & oropharyngeal cancers",
  hpv33: "High-risk papillomavirus linked to cervical & oropharyngeal cancers",
  hpv45: "High-risk papillomavirus linked to cervical & oropharyngeal cancers",
  hpv52: "High-risk papillomavirus linked to cervical & oropharyngeal cancers",
  hpv58: "High-risk papillomavirus linked to cervical & oropharyngeal cancers",
  hhv6a: "Human roseolovirus; can integrate into chromosome telomeres (iciHHV-6)",
  hhv6b: "Human roseolovirus; can integrate into chromosome telomeres (iciHHV-6)",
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
  lines.push([KIND_WORD[c.kind] ?? c.kind, c.length ? plural(c.length, "base") : "", c.circular ? "circular" : "linear", c.name !== c.label ? c.name : ""].filter(Boolean).join(" · "));
  if (c.info?.Organism || c.info?.Class || c.info?.Superfamily) lines.push([c.info.Organism, c.info.Superfamily || c.info.Class].filter(Boolean).join(" · "));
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
  const parts = shown.flatMap((n, i) => [i ? ", " : "", tipOn(h("span", { class: "tipq", tabindex: "0" }, donorShortLabel(n, 20)), () => donorHoverLines(n))]);
  if (rest.length) parts.push(", ", tipOn(h("span", { class: "tipq", tabindex: "0" }, `+${number(rest.length)} more`), () => rest.map(donorCommonName)));
  return h("span", null, parts);
}
function chrHoverLines(chr) {
  if (!chr) return [];
  const info = CHROM.get(chr), hits = BY_CHR.get(chr) ?? [], main = hits.filter(t => !MAIN || MAIN.includes(t.v.tier));
  return [`${upper(HOST())} ${chr}${RECIP.name ? ` (${RECIP.name})` : ""}`, info?.length ? `${distance(info.length)} (${number(info.length)} bp)` : "", hits.length ? `${plural(main.length, "main call")} · ${plural(hits.length, "call")} total` : ""].filter(Boolean);
}
function recipientHoverLines() {
  const meta = [CHROM.size ? plural(CHROM.size, "chromosome") : "", GENOME ? `${fixed(GENOME / 1e9, 2)} Gb` : "", ANNOTATED ? "gene-annotated" : "unannotated"].filter(Boolean).join(" · ");
  return [`Recipient: ${RECIP.name || HOST()}`, ...(meta ? [meta] : [])];
}
function geneListTips(names, max = 3, filter = null) {
  const uniq = unique((names ?? []).filter(Boolean));
  if (!uniq.length) return "–";
  const shown = uniq.slice(0, max), rest = uniq.slice(max), ask = filter ? askOf(filter) : null;
  const parts = shown.flatMap((g, i) => [i ? ", " : "", ask ? tipOn(h("a", { href: geneHref(g, ask) }, g), () => geneHoverLines(g)) : hTip(g, () => geneHoverLines(g, { link: false }))]);
  if (rest.length) parts.push(", ", hTip(`+${number(rest.length)} more`, () => rest.map(g => { const info = geneInfoOf(g); return info?.name ? `${g} — ${info.name}` : g; })));
  return h("span", null, parts);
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
const GENE_FALLBACK = {
  PCAT1: { name: "prostate cancer associated transcript 1", type: "RNA, long non-coding", location: "8q24.21", group: "MYC locus lncRNA; frequent HPV18 integration hotspot in HeLa" },
  CASC19: { name: "cancer susceptibility 19", type: "RNA, long non-coding", location: "8q24.21", group: "MYC locus lncRNA; recurrent HPV18 integration site" },
  CCAT1: { name: "colon cancer associated transcript 1", type: "RNA, long non-coding", location: "8q24.21" },
  PVT1: { name: "Pvt1 oncogene", type: "RNA, long non-coding", location: "8q24.21" },
  MYC: { name: "MYC proto-oncogene, bHLH transcription factor", type: "protein-coding gene", location: "8q24.21" },
  POU5F1B: { name: "POU class 5 homeobox 1B", type: "protein-coding gene", location: "8q24.21" },
  TERT: { name: "telomerase reverse transcriptase", type: "protein-coding gene", location: "5p15.33" },
  KMT2B: { name: "lysine methyltransferase 2B", type: "protein-coding gene", location: "19q13.12" },
  CCNE1: { name: "cyclin E1", type: "protein-coding gene", location: "19q12" },
  TP53: { name: "tumor protein p53", type: "protein-coding gene", location: "17p13.1" },
  TP63: { name: "tumor protein p63", type: "protein-coding gene", location: "3q28" },
  ARID5B: { name: "AT-rich interaction domain 5B", type: "protein-coding gene", location: "10q21.2" },
  FHIT: { name: "fragile histidine triad diadenosine triphosphatase", type: "protein-coding gene", location: "3p14.2" },
  LRP1B: { name: "LDL receptor related protein 1B", type: "protein-coding gene", location: "2q22.1-q22.2" },
  MACROD2: { name: "mono-ADP ribosylhydrolase 2", type: "protein-coding gene", location: "20p12.1" },
  RAD51B: { name: "RAD51 paralog B", type: "protein-coding gene", location: "14q24.1" },
  BACH2: { name: "BTB domain and CNC homolog 2", type: "protein-coding gene", location: "6q15" },
  MKL2: { name: "myocardin related transcription factor B (MRTFB)", type: "protein-coding gene", location: "16p13.12" },
  STAT5B: { name: "signal transducer and activator of transcription 5B", type: "protein-coding gene", location: "17q21.2" },
  "TRBV6-1": { name: "T cell receptor beta variable 6-1", type: "T cell receptor gene", location: "7q34" },
  EBF2: { name: "EBF transcription factor 2", type: "protein-coding gene", location: "8p21.2" },
  SSX2IP: { name: "SSX family member 2 interacting protein", type: "protein-coding gene", location: "1p22.3" },
};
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
  const meta = [info?.type, info?.location, info?.group ? short(String(info.group), 56) : ""].filter(Boolean).join(" · ");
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
    const wheres = unique(hits.map(t => WHERE[t.v.where] ?? t.v.where).filter(Boolean));
    lines.push(`${plural(hits.length, "putative insertion")} in ${plural(sampleSet.size, "sample")}${studySet.size > 1 ? ` (${plural(studySet.size, "study", "studies")})` : ""} · best ${tierInfo(best).label}${wheres.length ? ` · ${wheres.join("/")}` : ""}`);
    if (MULTI) {
      const donors = unique(hits.map(t => t.v.donor));
      if (donors.length) lines.push(`Donors: ${listOf(donors.map(d => donorShortLabel(d, 20)), 4)}`);
    }
  }
  if (watch.names.includes(up)) lines.push("On your watchlist");
  if (link) lines.push("Click to open gene page");
  return lines;
}
function sampleDonorFacts(sample) {
  if (!sample) return "";
  return [
    sample.donor_age ? `Age ${sample.donor_age}` : "",
    sample.donor_sex ? upper(sample.donor_sex) : "",
    sample.cell_line ? `Cell line ${sample.cell_line}` : "",
    sample.tissue ? `Tissue: ${sample.tissue}` : "",
    sample.disease ? `Disease: ${sample.disease}` : "",
    sampleModality(sample) ? `Modality: ${MOD_INFO[sampleModality(sample)][0]}` : "",
    sampleContext(sample) ? `Context: ${sampleContext(sample)}` : "",
    sample.ethnicity ? `Ancestry: ${sample.ethnicity}` : "",
  ].filter(Boolean).join(" · ");
}
function sampleHoverLines(sampleOrName) {
  const sample = typeof sampleOrName === "string" ? BY_SAMPLE.get(sampleOrName) : sampleOrName;
  if (!sample) return [String(sampleOrName ?? "")];
  const gLbl = sampleGroupLabel(SAMPLE_GROUP.get(sample.name) ?? classifySampleGroup(sample));
  const head = [sample.name, gLbl, sample.cell_line || ""].filter(Boolean).join(" · ");
  const lines = [head];
  const facts = sampleDonorFacts(sample);
  lines.push(facts || "Donor age/sex/tissue not recorded in BioSample");
  if (sample.study || sample.study_title) lines.push([sample.study, sample.study_title ? short(sample.study_title, 78) : ""].filter(Boolean).join(": "));
  else if (sample.description) lines.push(short(sample.description.split("|")[0].trim(), 84));
  const rpmTxt = SCREEN?.cells ? (sample.sequenced != null ? `${(st => st?.reads ? perMillion(st.rpm, st.reads) : "0")(sampleStrongRpm(sample))} donor RPM` : "") : (sample.viral_fraction != null ? `${perMillion(sample.viral_fraction * 1e6)} all-pair RPM` : "");
  const stats = [sample.biosample || "", formatDepthX(sample) ? `${formatDepthX(sample)} WGS` : "", sample.sequenced ? `${number(sample.sequenced)} pairs` : "", rpmTxt].filter(Boolean).join(" · ");
  if (stats) lines.push(stats);
  const sb = sentinelBadge(sample);
  if (sb) lines.push(sb.tip[0]);
  return lines;
}

// Donor contigs with annotations and metadata.
function buildContigs(doc) {
  const listed = [...(doc.donor?.contigs ?? [])], seen = new Set(listed.map(each => each.name));
  const library = new Map((doc.library ?? []).map(each => [each.name, each])), screened = new Map((doc.screen?.donors ?? []).map(each => [each.name, each]));
  for (const each of [...(doc.library ?? []), ...(doc.screen?.donors ?? [])]) if (!seen.has(each.name)) { seen.add(each.name); listed.push(each); }
  if (listed.length !== 1) {
    const synthDonor = name => {
      if (name === "assembled_unknown") return { name, label: "Unclassified contig", kind: "donor", length: 0, circular: false, info: { Description: "Ref-free assembled contig with no database hit" } };
      if (name.startsWith("VIRAL|")) { const acc = name.slice(6); return { name, label: acc, kind: "virus", length: 0, circular: false, info: { Description: "Ref-free assembled contig (MMseqs2 viral RefSeq)", Accession: acc } }; }
      if (name.startsWith("V5|")) { const id = name.slice(3), ref = library.get(id) ?? screened.get(id); return { name, label: ref?.label ? `${ref.label} (assembled)` : id, kind: ref?.kind ?? "donor", length: ref?.length ?? 0, circular: Boolean(ref?.circular), info: { ...(ref?.info ?? {}), Description: ref?.info?.Description || "Ref-free assembled contig (MMseqs2 screen_v5)" } }; }
      if (name.startsWith("DFAM_EUK|")) { const id = name.slice(9); return { name, label: id, kind: "foreign_euk_te", length: 0, circular: false, info: { Description: "Dfam 4.0 non-mammalian eukaryotic TE (MMseqs2)", Accession: id } }; }
      if (name.startsWith("V3|")) { const id = name.slice(3), ref = library.get(id) ?? screened.get(id); return { name, label: ref?.label ? `${ref.label} (assembled)` : id, kind: ref?.kind ?? "donor", length: ref?.length ?? 0, circular: Boolean(ref?.circular), info: { ...(ref?.info ?? {}), Description: ref?.info?.Description || "Ref-free assembled contig (MMseqs2 screen_v3)" } }; }
      if (name.startsWith("V4ADDON|")) { const id = name.slice(8); return { name, label: id, kind: "donor", length: 0, circular: false, info: { Description: "Ref-free assembled contig (MMseqs2 add-on library)", Accession: id } }; }
      if (name.startsWith("SENTINEL_")) { const bar = name.indexOf("|"), bucket = bar > 9 ? name.slice(9, bar) : "sentinel", acc = bar >= 0 ? name.slice(bar + 1) : name; return { name, label: `${bucket}: ${acc}`, kind: /fungi|parasite|protozoa|diet|vector/.test(bucket) ? "euk_microbe_diet" : "negative_control", length: 0, circular: false, info: { Description: `Ref-free assembled contig (MMseqs2 ${bucket} sentinel)`, Accession: acc } }; }
      return { name, label: name, kind: "donor", length: 0, circular: false, info: { Description: "Add-on library donor sequence", Accession: name } };
    };
    for (const t of doc.transfers ?? []) {
      const name = t.virus || t.breakpoint?.donor_chrom || t.joins?.find(j => j.donor_chrom)?.donor_chrom;
      if (name && !seen.has(name)) { seen.add(name); listed.push(synthDonor(name)); }
    }
  }
  if (!listed.length && DONOR.length) listed.push({ name: DONOR.name, label: DONOR.name, length: DONOR.length, circular: DONOR.circular });
  MULTI = listed.length > 1;
  SCREEN = doc.screen?.donors?.length ? doc.screen : null;
  const genes = groupedBy(doc.donor?.genes ?? [], gene => gene.contig ?? "");
  CONTIG.clear();
  LABEL_COUNTS = new Map();
  BY_LABEL = new Map();
  BY_ID_KEY = new Map();
  BY_LABEL_LOWER = new Map();
  CONTIGS = listed.map((each, index) => {
    const lib = library.get(each.name) ?? {}, scr = screened.get(each.name) ?? {};
    const length = each.length ?? lib.length ?? scr.length ?? DONOR.length, circular = Boolean(each.circular ?? lib.circular ?? DONOR.circular);
    const mine = MULTI ? genes.get(each.name) ?? [] : doc.donor?.genes ?? [];
    const id = MULTI ? (each.label || lib.label || scr.label || each.name) : DONOR.name; // as the results call it
    const contig = { name: each.name, id, label: VIRUS_NAMES[id] ?? id, kind: each.kind ?? lib.kind ?? scr.kind ?? "donor", length, circular, index,
      genes: mine.map(gene => withPieces(gene, length, circular)), info: lib.info ?? each.info ?? null, sequence: lib.sequence ?? "" };
    CONTIG.set(contig.name, contig);
    LABEL_COUNTS.set(contig.label, (LABEL_COUNTS.get(contig.label) ?? 0) + 1);
    if (!BY_LABEL.has(contig.label)) BY_LABEL.set(contig.label, contig.name);
    if (!BY_ID_KEY.has(contig.id)) BY_ID_KEY.set(contig.id, contig.name);
    const lower = contig.label.toLowerCase();
    if (!BY_LABEL_LOWER.has(lower)) BY_LABEL_LOWER.set(lower, contig.name);
    return contig;
  });
  KINDS = ["virus", "foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "human_te_control", "negative_control", "bacterial_te", "shared_te", "transposon", "vector", "control", "donor"].filter(kind => CONTIGS.some(contig => contig.kind === kind));
  for (const contig of CONTIGS) if (!KINDS.includes(contig.kind)) KINDS.push(contig.kind);
  DONOR_TOTAL = doc.donor?.total_contigs || CONTIGS.length;
  DONOR_LIB_COUNTS = doc.donor?.library_counts || null;
}
function groupedBy(list, key) {
  const groups = new Map();
  for (const each of list) { const name = key(each), group = groups.get(name); if (group) group.push(each); else groups.set(name, [each]); }
  return groups;
}
// A gene as the stretches of the sequence it covers, inside the sequence: on a circular one a gene may run past the end (its end is then
// beyond the length) and goes on from the start, and the exons that transcripts add up to may overlap
function withPieces(gene, length, circular) {
  const raw = gene.parts?.length ? gene.parts : [[gene.start, gene.end]], cut = [];
  for (let [a, b] of raw) {
    if (!length) { cut.push([a, b]); continue; }
    if (circular) while (a > length) { a -= length; b -= length; }
    if (b > length && circular) cut.push([a, length], [1, b - length]); else cut.push([a, Math.min(b, length)]);
  }
  const merged = [];
  for (const [a, b] of cut.filter(([a, b]) => b >= a).sort((x, y) => x[0] - y[0] || x[1] - y[1])) {
    if (merged.length && a <= merged.at(-1)[1] + 1) merged.at(-1)[1] = Math.max(merged.at(-1)[1], b); else merged.push([a, b]);
  }
  return { ...gene, pieces: merged, wraps: circular && Boolean(length) && Math.max(gene.end ?? 0, ...raw.map(each => each[1])) > length, spliced: Boolean(gene.parts?.length > 1) };
}
const contigOf = name => CONTIG.get(name) ?? (MULTI ? null : CONTIGS[0] ?? null);
const donorLabel = name => (MULTI ? CONTIG.get(name)?.label ?? name ?? "" : DONOR.name);
const kindName = kind => KIND_NAMES[kind] ?? `${upper(kind)} sequences`;
// How a donor is written in an address: its label, unless two share one
const donorKey = name => { const label = donorLabel(name); return (LABEL_COUNTS.get(label) ?? 0) > 1 ? name : label; };
const donorFromKey = key => {
  if (key == null) return null;
  const s = String(key);
  return CONTIG.has(s) ? s : BY_LABEL.get(s) ?? BY_ID_KEY.get(s) ?? BY_LABEL_LOWER.get(s.toLowerCase()) ?? null;
};
// The place on a donor sequence as it is written: "HPV16:223" (with one sequence, the donor's name)
const donorPlace = (point, fallback) => (point?.donor != null ? `${donorLabel(point.donor_chrom ?? fallback)}:${number(point.donor)}` : "");

// Who is joined to whom: for each donor sequence, the samples that have reads of it and the insertions of it in them
function buildRelations() {
  PAIRS = new Map();
  READS = new Map();
  SAMPLE_READS = new Map();
  DONOR_READS_CACHE = new Map();
  for (const transfer of TRANSFERS) {
    const bySample = PAIRS.get(transfer.v.donor) ?? new Map();
    PAIRS.set(transfer.v.donor, bySample);
    for (const sample of transfer.v.samples) { const list = bySample.get(sample); if (list) list.push(transfer); else bySample.set(sample, [transfer]); }
  }
  const put = (donor, sample, reads, rate) => {
    const info = { reads, per_million: rate };
    let row = READS.get(donor);
    if (!row) { row = new Map(); READS.set(donor, row); }
    row.set(sample, info);
    let sRow = SAMPLE_READS.get(sample);
    if (!sRow) { sRow = new Map(); SAMPLE_READS.set(sample, sRow); }
    sRow.set(donor, info);
  };
  if (SCREEN?.cells) {
    for (const cell of SCREEN.cells) if (cell.reads || cell.per_million) put(cell.donor, cell.sample, cell.reads ?? 0, cell.per_million ?? 0);
  } else {
    for (const sample of SAMPLES) {
      const depth = sample.donor_depth;
      if (depth?.contigs?.length) { for (const each of depth.contigs) if (each.reads) put(each.name, sample.name, each.reads, sample.sequenced ? each.reads / sample.sequenced * 1e6 : 0); }
      else if (CONTIGS.length && sample.donor_pairs) put(CONTIGS[0].name, sample.name, sample.donor_pairs, sample.viral_fraction != null ? sample.viral_fraction * 1e6 : 0);
    }
  }
  for (const [donor, row] of READS) {
    let reads = 0, perMillion = 0, peak = 0;
    for (const each of row.values()) {
      reads += each.reads ?? 0;
      perMillion += each.per_million ?? 0;
      if ((each.per_million ?? 0) > peak) peak = each.per_million;
    }
    DONOR_READS_CACHE.set(donor, { samples: row.size, reads, perMillion, peak });
  }
}
// Reads of a donor that match it over 20 to 29 bases only: a human genome has them by the thousand, so they do not say that the donor is there
const onlyShort = (donor, sample) => !READS.get(donor)?.has(sample) && (DEPTH_BY_SAMPLE.get(sample)?.get(donor)?.reads ?? 0) > 0;
// How much of a donor the samples hold: {samples: with reads of it, reads, perMillion: added over the samples, peak: the most in one}
const donorReads = name => DONOR_READS_CACHE.get(name) ?? EMPTY_READS;
const sampleStrongRpm = s => { const sr = SAMPLE_READS.get(s?.name); if (!sr) return null; let reads = 0, rpm = 0; for (const x of sr.values()) { reads += x.reads ?? 0; rpm += x.per_million ?? 0; } return { reads, rpm }; };
const studyCountOf = transfer => transfer.n_studies ?? unique(transfer.v.samples.map(s => BY_SAMPLE.get(s)?.study || s)).length;

const MT_RE = /(?:^|_)mt(?:$|_)|mitochondri/i, NUMT_RE = /^MT(?:ND[1-6]L?|CO[1-3]|ATP[68]|CYB|RNR[12]|T[A-Z]\d?)P\d+$/i, UNPL_RE = /^(?:(?:chr)?Un(?:_|$)|chrEBV$|EBV$|hs37d5$|HLA-|GL\d|KI\d)|_(?:random|alt|fix|decoy)$/i;
const jOk = p => { const r = p?.reach, w = r?.length === 2 ? Math.min(r[0], r[1]) : 99; return !!(p?.donor != null && p.split > 0 && (r?.length !== 2 || (w >= 35 && w - Math.max(p.microhomology || 0, 0) >= 30))); };
function legacyTier5(t, loci, donor, codes) {
  const bp = t.breakpoint, j = (t.joins ?? (bp ? [bp] : [])).filter(jOk), c = CONTIG.get(donor), ck = c?.kind ?? "", ci = c?.info, has = k => codes.includes(k);
  const cs = META.calling?.confident_split ?? 3, hf = META.calling?.high_fragments ?? 5, pm = cs + 2, abs = Math.abs, min = Math.min, eq = (a, b) => !a || !b || a === b, fp = t.te_fingerprint;
  const bf = ms => j.filter(p => p.flank === "L" && p.split >= ms).flatMap(l => j.filter(r => r.flank === "R" && r.split >= ms && eq(l.donor_chrom, r.donor_chrom) && eq(l.orientation, r.orientation) && abs(l.recipient - r.recipient) <= 500 && !(t.start != null && t.stop != null && l.recipient > r.recipient && t.start >= r.recipient - 5 && t.stop <= l.recipient + 5)).map(r => [l, r]));
  const scar = ps => ps.length > 0 && ((fp?.termini_ok && fp.tsd_match && fp.motif_match !== false) || (/^(?:transposon|bacterial_te|shared_te|bacterial_mge|foreign_euk_te)$/.test(ck) && fp?.termini_ok == null && c?.length > 0 && ps.some(([l, r]) => { const d = l.recipient - r.recipient + 1, e = p => min(abs(p.donor - 1), abs(p.donor - c.length)) <= 15; return d >= 2 && d <= 20 && e(l) && e(r); })));
  const m = t.meth ?? {}, ns = +(m.n_span || 0), lr2 = ns >= 2;
  const numt = [t.virus, c?.label, ck, ci?.Organism, ci?.sub_kind, ci?.Description].some(s => s && MT_RE.test(s)) && geneNames(t.genes).some(g => NUMT_RE.test(g));
  const shIn = !!((ck === "shared_te" || (ck === "bacterial_mge" && /true/i.test(ci?.human_superfamily_overlap ?? ""))) && t.human_repeat?.inside);
  const bBlk = !!(t.is_vector || t.is_control || /^(?:vector|control|negative_control)$/.test(ck) || has("lab_vector") || has("negative_control") || numt || t.long_homology_cap || t.kitome_demoted || t.index_hop_veto);
  const lr1 = ns === 1 && !bBlk && (m.platform === "hifi" || +(m.n_duplex || 0) >= 1) && +(m.min_flank || 0) >= 500 && +(m.min_mapq || 0) >= 30 && m.local_depth >= 12 && ns / m.local_depth < 0.2 && scar(bf(1)) && (ck !== "bacterial_mge" || !m.modbase_available || m.ok === true), lr = lr2 || lr1;
  const hard = bBlk || shIn || MITOCHONDRIAL.test(t.chr ?? "") || UNPL_RE.test(t.chr ?? "") || HELD_CAUSES.some(([k]) => !/^(?:short_|donor_absent|known_human_te_site)/.test(k) && (has(k) || t[k]));
  let dAbs = has("donor_absent");
  if (!hard && !lr && !dAbs) {
    const byS = new Map();
    for (const l of loci) { const n = l.viruses?.[donor] ?? 0; if (n) byS.set(l.sample, (byS.get(l.sample) ?? 0) + n); }
    for (const [sn, fr] of byS) { const st = DEPTH_BY_SAMPLE.get(sn)?.get(donor)?.strong; if (st != null && fr >= cs && fr > 2 * st) { dAbs = true; break; } }
  }
  dAbs = dAbs && !lr;
  const disc = t.discordant ?? 0, cp = finite(t.counted_pairs) ? t.counted_pairs : null, ep = cp == null ? disc : min(cp, disc), sure = jOk(bp);
  const pFail = ep < pm && !sure && (!!(bp?.donor != null && bp.split > 0) || (cp != null && disc >= pm)) && !lr;
  const af = [], pf = k => !has(k) && af.push(k);
  if (numt) pf("numt_paralog"); if (dAbs) pf("donor_absent"); if (shIn) pf("known_human_te_site");
  const bf2 = bf(2), asm = t.source === "assembled", fr = bp?.fragments ?? 0, sp = bp?.split ?? 0, b2 = !asm && sure && bf2.length && fr >= cs && ep >= 1;
  return { tier: hard || dAbs || pFail ? 5 : t.significant === false && !lr ? 4 : lr2 || (b2 && scar(bf2)) ? 1 : lr1 || b2 || (!asm && sure && fr >= hf && sp >= 2 && ep >= 2) ? 2 : (sure && fr >= cs && sp >= 2) || ep >= pm || (asm && !t.contig_unverified) ? 3 : 4, autoFlags: af };
}

// What is worked out once for each insertion, and kept in `transfer.v`. What takes longer to make (the joins, each sample's share, the cautions and the reasons in
// words) is made the first time it is asked for: a run of many samples has tens of thousands of insertions and most are never opened.
const LAZY_V = {};
const lazyV = (name, make) => Object.defineProperty(LAZY_V, name, { configurable: true, get() { return memo(this, name, make(this)); } });
lazyV("joins", v => v.transfer.joins ?? (v.point ? [v.point] : []));
lazyV("rows", v => (v.transfer.by_sample ?? deriveBySample(v.loci)).map(row => ({ ...row })));
lazyV("own", v => new Map(v.rows.map(row => [row.sample, row]))); // each sample's share
lazyV("detail", v => checklistOf(v.transfer, v, true)); // the checks in words, for the page of the insertion (13-checks.js)
// The engine's cautions, then those that the checks add; but "held back", which says the most about a call that carries it, comes first
lazyV("flags", v => { const own = v.detail.cautions, held = own.filter(flag => flag.code === "held"), extra = (v.autoFlags ?? NONE).map(code => ({ code, text: (typeof CAUTION_HELP !== "undefined" && CAUTION_HELP.find(([c]) => c === code)?.[1]) || upper(cautionWord(code)) })); return [...held, ...(v.transfer.flags ?? []), ...extra, ...own.filter(flag => flag.code !== "held")]; });
lazyV("flagCodes", v => (v.checks.codes.length ? (v.held ? ["held", ...v.engineCodes, ...v.checks.codes.filter(code => code !== "held")] : [...v.engineCodes, ...v.checks.codes]) : v.engineCodes)); // what the lists ask of the cautions: only the codes
lazyV("why", v => v.transfer.why ?? []);
lazyV("donors", v => Object.entries(v.transfer.viruses ?? { [v.donor]: v.transfer.fragments ?? 0 }).sort((a, b) => b[1] - a[1]));
function prepare(transfer, index) {
  const loci = transfer._m ?? (transfer.loci ?? []).map(key => BY_KEY.get(key)).filter(Boolean);
  const lead = loci.reduce((best, locus) => (!best || (locus.score ?? 0) > (best.score ?? 0) ? locus : best), null);
  const point = transfer.breakpoint ?? null;
  const samples = transfer.samples ?? unique(loci.map(locus => locus.sample));
  const genes = geneNames(transfer.genes), tier = Number(transfer.tier) || 0;
  const at = point?.recipient ?? Math.round(((transfer.start ?? 0) + (transfer.stop ?? 0)) / 2);
  const donor = transfer.virus || point?.donor_chrom || transfer.joins?.find(join => join.donor_chrom)?.donor_chrom || CONTIGS[0]?.name || "";
  const locusText = point ? place(transfer.chr, point.recipient) : region(transfer.chr, transfer.start, transfer.stop);
  const rawCodes = transfer.flag_codes ?? (transfer.flags ?? []).map(flag => flag.code);
  const up = AUTO_TIER5 ? legacyTier5(transfer, loci, donor, rawCodes) : null;
  const autoFlags = up?.autoFlags?.length ? up.autoFlags : NONE;
  const effTier = up ? up.tier : (tier === 5 ? 5 : tier && transfer.significant === false ? 4 : tier);
  const v = Object.assign(Object.create(LAZY_V), {
    transfer, index, loci, lead, point, samples, genes, at, donor, locusText, autoFlags,
    tier: effTier,
    significant: transfer.significant !== false,
    rank: transfer.rank ?? index + 1,
    held: [1, 2].includes(Number(transfer.held)) ? Number(transfer.held) : 0,
    counted: finite(transfer.counted_pairs) ? transfer.counted_pairs : null,
    nsamples: samples.length || transfer.n_samples || 0,
    crossing: sum(loci, "pairs") || transfer.reads || 0,
    fragments: transfer.fragments ?? sum(loci, "fragments"),
    sure: loci.length && loci.every(locus => locus.unique != null) ? sum(loci, "unique") : null,
    chimeric: transfer.split ?? sum(loci, "split"), hybrid: transfer.discordant ?? sum(loci, "discordant"), shared: sum(loci, "shared"),
    reads: transfer.reads ?? sum(loci, "reads"),
    orientation: transfer.orientation ?? point?.orientation ?? null,
    where: transfer.where ?? lead?.where ?? "", nearest: lead?.nearest ?? "", distance: lead?.distance,
    source: transfer.source === "assembled" ? "assembled" : "library",
    comp: transfer.compartment === "mitochondrial" || MITOCHONDRIAL.test(transfer.chr ?? "") ? "mitochondrial" : "nuclear",
    meth: transfer.meth ?? null,
    name: genes.length ? genes[0] : locusText,
    position: (CHROM.get(transfer.chr)?.index ?? 999) * 1e10 + at,
    joinText: donorPlace(point, donor),
  });
  v.engineCodes = autoFlags.length ? [...rawCodes, ...autoFlags] : rawCodes;
  v.checks = checklistOf(transfer, v);
  v.tsdEnds = transferTsdEnds(transfer, v);
  return v;
}

// A sample's share of an insertion, for a document that does not say it (by_sample is new in version 3)
function deriveBySample(loci) {
  const rows = new Map();
  for (const locus of loci) {
    const row = rows.get(locus.sample) ?? { sample: locus.sample, locus: locus.key, reads: 0, fragments: 0, split: 0, discordant: 0, score: 0, confidence: "low", breakpoint: null, best: -1 };
    for (const key of ["reads", "fragments", "split", "discordant", "score"]) row[key] += locus[key] ?? 0;
    if ((CONFIDENCE[locus.confidence] ?? 0) > CONFIDENCE[row.confidence]) row.confidence = locus.confidence;
    if ((locus.score ?? 0) > row.best) {
      row.best = locus.score ?? 0;
      row.locus = locus.key;
      const point = locus.breakpoints?.[0];
      row.breakpoint = point ? { recipient: point.recipient, donor: point.donor } : null;
    }
    rows.set(locus.sample, row);
  }
  return [...rows.values()].map(({ best, ...row }) => row).sort((a, b) => b.fragments - a.fragments);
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
function joinsOf(transfer) {
  const { joins, orientation, point } = transfer.v, { left, right } = endsOf(joins, point);
  const solved = [left, right].filter(join => join?.donor != null);
  const towards = join => (join.flank === "L") === ((join.orientation ?? orientation) === "+"); // the inserted DNA lies at higher donor bases than this join
  let stretch = null;
  const [first, last] = transfer.donor ?? [0, 0];
  const contig = contigOf(left?.donor_chrom ?? right?.donor_chrom ?? transfer.v.donor) ?? CONTIGS[0] ?? null;
  if (left?.donor != null && right?.donor != null && (left.orientation ?? orientation)) {
    const forward = (left.orientation ?? orientation) === "+", [from, to] = [left.donor, right.donor];
    const isSpan = forward ? from <= to : from >= to;
    stretch = isSpan || !contig?.circular ? { kind: "span", from: Math.min(from, to), to: Math.max(from, to) } : { kind: "wrap", from: forward ? from : to, to: forward ? to : from };
  } else if (solved.length) {
    const join = solved[0], up = towards(join);
    stretch = { kind: "rough", from: up ? join.donor : Math.min(first || join.donor, join.donor), to: up ? Math.max(last, join.donor) : join.donor };
  } else if (last > 0) stretch = { kind: "rough", from: first, to: last };
  return { left, right, solved, stretch, towards, contig };
}
function genesInStretch(stretch, contig = CONTIGS[0]) {
  if (!stretch) return [];
  const spans = stretch.kind === "wrap" && contig?.circular ? [[stretch.from, contig.length || DONOR.length], [1, stretch.to]] : [[Math.min(stretch.from, stretch.to), Math.max(stretch.from, stretch.to)]];
  return (contig?.genes ?? []).filter(gene => gene.kind !== "LTR" && spans.some(([a, b]) => gene.pieces.some(([first, last]) => last >= a && first <= b))).sort((a, b) => a.start - b.start);
}
// The donor's own parts at a position: "in gag", "in the 5' LTR"
function featureText(position, contig) {
  if (position == null) return "";
  const found = ((typeof contig === "string" ? contigOf(contig) : contig ?? CONTIGS[0])?.genes ?? []).filter(gene => gene.pieces.some(([a, b]) => position >= a && position <= b));
  if (!found.length) return "";
  const narrow = [...found].sort((a, b) => (a.end - a.start) - (b.end - b.start)), ltr = narrow.find(gene => gene.kind === "LTR");
  return ltr ? `in the ${ltr.name} LTR` : `in ${narrow[0].name}`;
}

// Where a place lies in words: "in an intron of MCL1", or the nearest gene when it is between genes
function spotText(transfer) {
  if (!ANNOTATED) return "";
  const { genes, where, nearest, distance: away } = transfer.v;
  if (genes.length) {
    const named = genes.length > 1 ? `${genes[0]} and ${plural(genes.length - 1, "more gene")}` : genes[0];
    return where === "exon" ? `in an exon of ${named}` : where === "intron" ? `in an intron of ${named}` : `in ${named}`;
  }
  return nearest ? `between genes, ${distance(away)} from ${nearest}` : where === "intergenic" ? "between genes" : "";
}

// ---------- The watchlist: genes the reader cares about. Their rows come first and carry a star; they never add or remove a row. ----------

const watch = {
  names: store.get("watch", []),
  has: transfer => watch.names.length > 0 && transfer.v.genes.some(name => watch.names.includes(name.toUpperCase())),
  add(name) { const clean = name.trim().toUpperCase(); if (clean && !watch.names.includes(clean)) { watch.names.push(clean); store.set("watch", watch.names); } },
  remove(name) { watch.names = watch.names.filter(each => each !== name); store.set("watch", watch.names); },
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
// `place_by_checks` is the place of the insertion among all of them in the page's order (not its place in this file, which is in the order that the list was in).
function insertionsCsv(list, sample = "") {
  const header = ["samples", "locus_id", "chr", "start", "stop", "read_pairs", "genes", "where", "donor", "evidence", "tier", "rank", "join_recipient", "join_donor", "orientation", "n_samples", "fragments", "fit_only_here",
    "chimeric", "hybrid", "significant", "chance", "cautions", "why", "place_by_checks", "reads_stored", "checks_passed", "checks_failed", "checks_that_apply", "fingerprint", ...activeChecks().map(check => `check_${check.key}`), "check_ltr_end", ...(sample ? ["tier_from_this_sample_alone"] : [])];
  const rows = list.map(transfer => {
    const v = transfer.v;
    return [v.samples.join("|"), transfer.id, transfer.chr, transfer.start, transfer.stop, v.crossing, transfer.genes ?? "", v.where, CONTIG.get(v.donor)?.id ?? donorLabel(v.donor), v.tier ? tierInfo(v.tier).label : "", v.tier || "", v.rank,
      v.point?.recipient, v.point?.donor, v.orientation, v.nsamples, v.fragments, v.sure, v.chimeric, v.hybrid, v.significant, tidyChance(transfer.chance ?? ""), v.flags.map(flag => flag.code).join("|"), v.why.join("; "), v.place, v.checks.reads ? "yes" : "no", v.checks.passed, v.checks.failed, v.checks.applicable, checksText(v.checks),
      ...v.checks.states.map(state => ({ pass: "yes", fail: "no", na: "" }[state])), v.checks.bonus ? "yes" : "", ...(sample ? [v.own.get(sample)?.tier ?? ""] : [])].map(csvField).join(",");
  });
  return `${header.join(",")}\n${rows.join("\n")}\n`;
}
function insertionsBed(list, name = "Wallaby") {
  const cleanName = String(name || "Wallaby").replace(/["\r\n]+/g, " ").trim();
  const header = `track name="${cleanName}" description="Wallaby putative insertions" useScore=1`;
  const scores = { 1: 1000, 2: 750, 3: 500, 4: 250, 5: 100 };
  const rows = list.map(transfer => {
    const v = transfer.v;
    const dShort = donorShortLabel(v.donor, 24).replace(/[\s|]+/g, "_");
    const gene = (v.genes[0] || "intergenic").replace(/[\s|]+/g, "_");
    const start = Math.max(0, (transfer.start ?? 1) - 1);
    const stop = Math.max(start + 1, transfer.stop ?? start + 1);
    const score = scores[v.tier] ?? 250;
    const strand = v.orientation === "+" || v.orientation === "-" ? v.orientation : ".";
    return [transfer.chr, start, stop, `L${transfer.id}|${dShort}|${gene}|T${v.tier || 0}`, score, strand].join("\t");
  });
  return `${header}\n${rows.join("\n")}${rows.length ? "\n" : ""}`;
}
function download(name, text, type = "text/csv") {
  const link = h("a", { href: URL.createObjectURL(new Blob([text], { type: `${type};charset=utf-8` })), download: name });
  document.body.append(link);
  link.click();
  setTimeout(() => { URL.revokeObjectURL(link.href); link.remove(); }, 500);
}
