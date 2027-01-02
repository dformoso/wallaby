// 11-filter: single URL-backed filter applied by select(); every list count is count() (verified by 90-check.js).

let MAIN = [1, 2]; // legacy 5-tier default
let MAIN_DISP = "", MAIN_EV = ""; // V4 2-axis default ("pass", all grades)
const kept = new Map(); // what select() has worked out, until the document changes
let byDonor = new Map(), bySample = new Map();
let MAIN_TOTAL = 0, DONOR_MAIN_COUNTS = new Map(), GENE_MAIN_COUNTS = new Map(), SAMPLE_MAIN_COUNTS = new Map(), FAMILY_COUNTS = new Map();

function resetLists() {
  kept.clear();
  const have = tier => TRANSFERS.some(transfer => transfer.v.tier === tier);
  const havePass = (g) => TRANSFERS.some(t => t.v.disp === "pass" && (!g || g.includes(t.v.evGrade)));
  MAIN = !GRADED ? null : (have(1) || have(2)) ? [1, 2] : have(3) ? [3] : have(4) ? [4] : [1, 2];
  if (V4_SCHEMA && GRADED) {
    MAIN_DISP = havePass() ? "pass" : TRANSFERS.some(t => t.v.disp === "sub_threshold") ? "sub_threshold" : "pass";
    MAIN_EV = "";
  } else { MAIN_DISP = ""; MAIN_EV = ""; }
  byDonor = new Map();
  bySample = new Map();
  MAIN_TOTAL = 0;
  DONOR_MAIN_COUNTS = new Map();
  GENE_MAIN_COUNTS = new Map();
  SAMPLE_MAIN_COUNTS = new Map();
  FAMILY_COUNTS = new Map();
  for (const transfer of TRANSFERS) {
    const v = transfer.v, isMain = V4_SCHEMA ? ((!MAIN_DISP || v.disp === MAIN_DISP) && (!MAIN_EV || MAIN_EV.split(",").includes(v.evGrade))) : (!MAIN || MAIN.includes(v.tier));
    if (isMain) MAIN_TOTAL++;
    let dList = byDonor.get(v.donor);
    if (!dList) { dList = []; byDonor.set(v.donor, dList); }
    dList.push(transfer);
    if (isMain) DONOR_MAIN_COUNTS.set(v.donor, (DONOR_MAIN_COUNTS.get(v.donor) ?? 0) + 1);
    for (const name of v.samples) {
      let sList = bySample.get(name);
      if (!sList) { sList = []; bySample.set(name, sList); }
      sList.push(transfer);
      if (isMain) SAMPLE_MAIN_COUNTS.set(name, (SAMPLE_MAIN_COUNTS.get(name) ?? 0) + 1);
    }
    if (isMain) {
      for (const g of v.genes) {
        const up = g.toUpperCase();
        GENE_MAIN_COUNTS.set(up, (GENE_MAIN_COUNTS.get(up) ?? 0) + 1);
      }
    }
    const fam = donorFamily(v.donor), fk = fam.toLowerCase();
    let fStat = FAMILY_COUNTS.get(fk);
    if (!fStat) { fStat = { family: fam, main: 0, all: 0 }; FAMILY_COUNTS.set(fk, fStat); }
    fStat.all++;
    if (isMain) fStat.main++;
  }
}

// ---------- The filter ----------

const NO_FILTER = { tier: "", t5: "", disp: "", ev: "", reason: "", kind: "", family: "", donor: [], sample: "", group: "", age: "", mod: "", ctx: "", proof: "", tsd: "", chr: "", where: "", gene: "", region: "", source: "", comp: "", caution: "", shared: false, q: "" };
const FIELDS = Object.keys(NO_FILTER);
const dispOf = f => (!V4_SCHEMA || !GRADED ? null : f.disp === "all" ? null : f.disp ? f.disp.split(",") : MAIN_DISP ? MAIN_DISP.split(",") : null);
const evOf = f => (!V4_SCHEMA || !GRADED ? null : f.ev === "all" ? null : f.ev ? f.ev.split(",") : (!f.disp || f.disp === MAIN_DISP) && MAIN_EV ? MAIN_EV.split(",") : null);

// Canonical filter shape for equality comparison
const cleanKindFilter = r => {
  const t = csvOf(r).filter(s => s === "bio" || KINDS.includes(s));
  return !t.length ? "" : t.includes("bio") ? (t.some(k => k !== "bio" && !isBioKind(k)) ? "" : "bio") : t.length === KINDS.length && KINDS.length > 1 ? "" : t.sort((a, b) => KINDS.indexOf(a) - KINDS.indexOf(b)).join(",");
};
const kindMatches = (k, w) => !w || String(w).split(",").some(x => (x === "bio" ? isBioKind(k) : k === x));
const kindBioFirst = k => !k || k === "bio" || k.split(",").some(isBioKind);
function tidy(filter = {}) {
  const f = { ...NO_FILTER, ...filter };
  if (V4_SCHEMA && GRADED) {
    let rawD = String(f.disp ?? "").trim(), rawE = String(f.ev ?? "").trim();
    const legT = String(f.tier ?? "").trim(), legT5 = String(f.t5 ?? "").trim();
    if (!rawD && !rawE && (legT || legT5)) {
      if (legT === "all") { rawD = "all"; rawE = "all"; }
      else if (legT === "1,2" || legT === "1" || legT === "2" || legT === "3") { rawD = "pass"; rawE = legT.split(",").map(n => `P${n}`).join(","); }
      else if (legT === "4") { rawD = "sub_threshold"; rawE = "all"; }
      else if (legT === "5") { rawD = legT5 === "decoy" ? "control" : legT5 === "compartment" ? "compartment" : legT5 === "artifact" ? "artifact" : "control,compartment,ambiguous,artifact"; rawE = "all"; }
    }
    if (rawD === "all") f.disp = "all";
    else {
      const ds = unique(rawD.split(",").filter(d => DISP_ORDER.includes(d))).sort((a, b) => DISP_ORDER.indexOf(a) - DISP_ORDER.indexOf(b));
      f.disp = !ds.length || ds.join(",") === MAIN_DISP ? "" : ds.length === DISP_ORDER.length ? "all" : ds.join(",");
    }
    if (rawE === "all") f.ev = (!f.disp && MAIN_EV) ? "all" : "";
    else {
      const es = unique(rawE.split(",").map(s => s.toUpperCase()).filter(g => EV_ORDER.includes(g))).sort((a, b) => EV_ORDER.indexOf(a) - EV_ORDER.indexOf(b));
      const sameDef = !f.disp && es.join(",") === MAIN_EV;
      f.ev = !es.length || sameDef ? "" : es.length === EV_ORDER.length ? (!f.disp && MAIN_EV ? "all" : "") : es.join(",");
    }
    f.reason = String(f.reason ?? "").split(",").filter(Boolean).sort().join(",");
    if (f.reason) { const ds = dispOf(f); if (ds && ds.every(d => d === "pass")) f.reason = ""; }
    f.tier = ""; f.t5 = "";
  } else {
    const asked = String(f.tier ?? "");
    if (asked !== "all") {
      const tiers = unique(asked.split(",").map(Number).filter(tier => tier >= 1 && tier <= 5)).sort();
      f.tier = !GRADED || !tiers.length || String(tiers) === String(MAIN) ? "" : tiers.length === 5 ? "all" : String(tiers);
    } else f.tier = GRADED ? "all" : "";
    f.t5 = cleanCsv(f.t5, T5_BUCKETS.map(b => b[0]), T5_BUCKETS.map(b => b[0]));
    if (GRADED && f.t5) { const ts = tiersOf(f); if (ts && !ts.includes(5)) f.t5 = ""; }
    f.disp = ""; f.ev = ""; f.reason = "";
  }
  f.kind = cleanKindFilter(f.kind);
  f.family = String(f.family ?? "").trim();
  f.donor = MULTI ? unique([f.donor].flat().filter(Boolean)).sort((a, b) => (CONTIG.get(a)?.index ?? 1e9) - (CONTIG.get(b)?.index ?? 1e9)) : [];
  f.group = cleanGroupFilter(f.group);
  f.age = cleanAgeFilter(f.age);
  f.mod = cleanModFilter(f.mod);
  f.ctx = cleanCtxFilter(f.ctx);
  f.proof = cleanProofFilter(f.proof);
  f.tsd = cleanTsdFilter(f.tsd);
  f.source = f.source === "assembled" || f.source === "library" ? f.source : "";
  f.comp = f.comp === "mitochondrial" || f.comp === "nuclear" ? f.comp : "";
  f.shared = Boolean(f.shared);
  f.q = (f.q ?? "").trim();
  return f;
}
// Filter parsed from URL query (supports V4 ?disp=/?ev=/?reason=, preserves ?proof=, and aliases legacy ?tier=/?weaker=1/?t5=/?held=1)
function filterFrom(query) {
  const get = (...names) => names.map(name => query.get(name)).find(value => value) ?? "";
  return tidy({
    tier: get("tier") || (query.get("weaker") === "1" ? "all" : ""), t5: get("t5"), disp: get("disp"), ev: get("ev"), reason: get("reason"), kind: get("kind"), family: get("family"), donor: [...query.getAll("donor"), ...query.getAll("virus")].map(key => donorFromKey(key) ?? key),
    sample: get("sample"), group: get("group"), age: get("age"), mod: get("mod"), ctx: get("ctx"), proof: get("proof"), tsd: get("tsd"), chr: get("chr"), where: get("where"), gene: get("gene"), region: get("region"), source: get("source"), comp: get("comp"), caution: get("caution") || (query.get("flags") === "1" ? "any" : query.get("held") === "1" ? "held" : ""), shared: get("shared", "multi") === "1", q: get("q"),
  });
}
// The filter as the parts of an address, without what is not asked
function askOf(filter) {
  const f = tidy(filter);
  return { ...f, donor: f.donor.map(donorKey) };
}
const scopeOf = f => { const t = tidy(f); return V4_SCHEMA ? { disp: t.disp, ev: t.ev } : { tier: t.tier }; };
const sameFilter = (a, b) => address("", askOf(a)) === address("", askOf(b));
const listHref = filter => address("insertions", askOf(filter));
const placesHref = filter => address("places", askOf({ ...filter, tier: "", disp: "", ev: "", reason: "" }));
const without = (filter, field) => ({ ...filter, [field]: field === "tier" || field === "disp" || field === "ev" ? "all" : NO_FILTER[field], ...(field === "disp" ? { reason: "" } : {}) });
const tiersOf = filter => (V4_SCHEMA ? null : (filter.tier === "all" ? null : filter.tier ? filter.tier.split(",").map(Number) : MAIN)); // null: every level

// ---------- What passes it ----------

// One test for each field; null where the field asks nothing
const TESTS = {
  tier: f => { if (V4_SCHEMA) return null; const tiers = tiersOf(f); return tiers && (transfer => tiers.includes(transfer.v.tier)); },
  t5: f => (V4_SCHEMA || !f.t5 ? null : transfer => csvMatches(transfer.v.t5Bucket, f.t5)),
  disp: f => { const ds = dispOf(f); return ds && (t => ds.includes(t.v.disp)); },
  ev: f => { const es = evOf(f); return es && (t => es.includes(t.v.evGrade)); },
  reason: f => (!V4_SCHEMA || !f.reason ? null : t => f.reason.split(",").some(r => t.v.dispReasons.includes(r))),
  kind: f => (!f.kind ? null : transfer => kindMatches(CONTIG.get(transfer.v.donor)?.kind, f.kind)),
  family: f => (!f.family ? null : transfer => donorFamily(transfer.v.donor).toLowerCase() === f.family.toLowerCase()),
  donor: f => (f.donor.length ? transfer => f.donor.includes(transfer.v.donor) : null),
  sample: f => (f.sample ? transfer => transfer.v.samples.includes(f.sample) : null),
  group: f => (!f.group ? null : transfer => transfer.v.samples.some(name => sampleGroupMatches(SAMPLE_GROUP.get(name) ?? "", f.group))),
  age: f => (!f.age ? null : transfer => transfer.v.samples.some(name => ageMatches(SAMPLE_AGE.get(name) ?? null, f.age))),
  mod: f => (!f.mod ? null : t => t.v.samples.some(n => modMatches(SAMPLE_MOD.get(n) ?? "bulk", f.mod))),
  ctx: f => (!f.ctx ? null : t => t.v.samples.some(n => ctxMatches(SAMPLE_CTX.get(n) ?? "other", f.ctx))),
  proof: f => (!f.proof ? null : t => proofMatches(t, f.proof)),
  tsd: f => (!f.tsd ? null : t => tsdMatches(t.v.tsdEnds, f.tsd)),
  chr: f => (f.chr ? transfer => transfer.chr === f.chr : null),
  where: f => { const wanted = f.where.split(",").filter(Boolean); return wanted.length ? transfer => wanted.includes(transfer.v.where || "unknown") : null; },
  gene: f => { const wanted = f.gene.toUpperCase(); return wanted ? transfer => transfer.v.genes.some(name => name.toUpperCase() === wanted) : null; },
  region: f => { if (!f.region) return null; const area = parseRegion(f.region); return transfer => Boolean(area) && overlaps(transfer, area); },
  source: f => (!f.source ? null : transfer => transfer.v.source === f.source),
  comp: f => (!f.comp ? null : transfer => transfer.v.comp === f.comp),
  caution: f => (!f.caution ? null : f.caution === "any" ? transfer => transfer.v.flagCodes.length > 0 : f.caution === "none" ? transfer => !transfer.v.flagCodes.length : transfer => transfer.v.flagCodes.includes(f.caution)),
  shared: f => (f.shared ? transfer => transfer.v.nsamples >= 2 : null),
  q: f => wordTest(f.q),
};
const samplePassesFilter = (n, f) => (!f?.sample || n === f.sample) && (!f?.group || sampleGroupMatches(SAMPLE_GROUP.get(n) ?? "", f.group)) && (!f?.age || ageMatches(SAMPLE_AGE.get(n) ?? null, f.age)) && (!f?.mod || modMatches(SAMPLE_MOD.get(n) ?? "bulk", f.mod)) && (!f?.ctx || ctxMatches(SAMPLE_CTX.get(n) ?? "other", f.ctx));
const hasSampleFilter = f => Boolean(f && (f.sample || f.group || f.age || f.mod || f.ctx));
// All words must match gene, donor, sample, locus, or ID
function wordTest(text) {
  const words = text.toLowerCase().replaceAll(",", "").split(/\s+/).filter(Boolean);
  if (!words.length) return null;
  const tests = words.map(word => { const area = parseRegion(word); return area ? item => overlaps(item, area, 600) : item => searchText(item).includes(word); });
  return item => tests.every(test => test(item));
}
// Lazy searchable text cache per item
function searchText(item) {
  if (item.searched) return item.searched;
  const v = item.v, samples = v?.samples ?? [item.sample], donor = v?.donor ?? donorOfLocus(item);
  const text = [item.genes, donorLabel(donor), donorShortLabel(donor, 14), CONTIG.get(donor)?.id, donor, v?.nearest ?? item.nearest, item.chr, `${item.chr}:${v?.at ?? item.start}`, ...samples, ...samples.map(name => BY_SAMPLE.get(name)?.accession), v ? `#${item.id} ${item.id}` : ""].filter(Boolean).join(" ").toLowerCase();
  Object.defineProperty(item, "searched", { value: text, enumerable: false });
  return text;
}

// Single filter predicate returning matching insertions
function select(filter) {
  const f = tidy(filter), key = address("", askOf(f));
  if (!kept.has(key)) {
    const tests = FIELDS.map(field => TESTS[field](f)).filter(Boolean);
    const pool = f.donor.length === 1 ? byDonor.get(f.donor[0]) ?? [] : f.sample ? bySample.get(f.sample) ?? [] : TRANSFERS; // a smaller pool to start from, tested the same
    const rows = tests.length ? pool.filter(transfer => tests.every(test => test(transfer))) : [...pool];
    kept.set(key, rows);
  }
  return kept.get(key);
}
const count = filter => select(filter).length;

// Loci that do not form an insertion (no tier; other filters still apply)
const donorOfLocus = locus => Object.entries(locus.viruses ?? {}).sort((a, b) => b[1] - a[1])[0]?.[0] ?? CONTIGS[0]?.name ?? "";
function selectPlaces(filter) {
  const f = tidy({ ...filter, tier: "", t5: "", proof: "", caution: "", shared: false }), key = `places ${address("", askOf(f))}`;
  if (!kept.has(key)) {
    const area = f.region ? parseRegion(f.region) : null, word = wordTest(f.q), wanted = f.where.split(",").filter(Boolean), gene = f.gene.toUpperCase();
    kept.set(key, LOCI.filter(locus => {
      const ld = donorOfLocus(locus), lk = CONTIG.get(ld)?.kind, ls = locus.source === "assembled" ? "assembled" : "library", lc = MITOCHONDRIAL.test(locus.chr ?? "") ? "mitochondrial" : "nuclear";
      return !COUNTED.has(locus.key) && (!f.sample || locus.sample === f.sample) && (!f.group || sampleGroupMatches(SAMPLE_GROUP.get(locus.sample) ?? "", f.group)) && (!f.age || ageMatches(SAMPLE_AGE.get(locus.sample) ?? null, f.age)) && (!f.mod || modMatches(SAMPLE_MOD.get(locus.sample) ?? "bulk", f.mod)) && (!f.ctx || ctxMatches(SAMPLE_CTX.get(locus.sample) ?? "other", f.ctx)) && (!f.donor.length || f.donor.includes(ld))
        && kindMatches(lk, f.kind) && (!f.source || ls === f.source) && (!f.comp || lc === f.comp)
        && (!f.family || donorFamily(ld).toLowerCase() === f.family.toLowerCase())
        && (!f.chr || locus.chr === f.chr)
        && (!wanted.length || wanted.includes(locus.where || "unknown")) && (!gene || geneNames(locus.genes).some(name => name.toUpperCase() === gene)) && (!f.region || (area && overlaps(locus, area))) && (!word || word(locus));
    }));
  }
  return kept.get(key);
}

// ---------- The filter in words ----------

const CAUTIONS = {
  unresolved: "exact base not known", single_fragment: "one fragment only", one_sided: "one end found", duplicates: "PCR duplicates (>4×)", low_uniqueness: "reads fit elsewhere", shared_junction: "same join in several samples",
  could_be_chance: "could be chance", short_overhang: "short overhang (<35 bp)", shared_donor_end: "same donor end elsewhere",
  short_mates: "mates <30 bp (unverified)", donor_absent: "low donor reads in sample",
  lab_vector: "lab vector / plasmid", strand_bias: "strand imbalance", organism_background: "kitome / reagent DNA",
  known_human_te_site: "known human TE site", negative_control: "negative control", numt_paralog: "human mitochondrial pseudogene (NUMT)",
  mitochondrial: "mitochondrial DNA", unplaced_contig: "unplaced / decoy scaffold", masked_patch: "donor–host–donor patch",
  clipped_mates: "double-clipped short mates", short_n_donor: "short N-heavy donor", flora_chimera_risk: "flora chimera risk",
  contig_unverified: "unverified contig", long_homology_cap: "homology >20 bp", chimera_dup: "PCR chimera",
  index_hop_veto: "index-hop veto", lab_tool_risk: "lab-tool / plasmid risk", ch_cancer_driver: "CH driver gene",
};
const cautionWord = code => CAUTIONS[code] ?? REASON_LABEL[code] ?? CHECK_WORDS[code] ?? code.replaceAll("_", " ");
function tierWords(filter) {
  if (V4_SCHEMA) {
    if (!GRADED) return "";
    const ds = dispOf(filter), es = evOf(filter);
    const dTxt = !ds ? "all verdicts" : ds.length === 1 ? (DISP_DEF[ds[0]]?.[0] ?? ds[0]) : listOf(ds.map(d => DISP_DEF[d]?.[0] ?? d));
    return !es ? dTxt : `${dTxt} · ${es.join(",")}`;
  }
  const tiers = tiersOf(filter);
  if (!tiers) return GRADED ? "every evidence level" : "";
  if (tiers.length === 2 && tiers[0] === 1 && tiers[1] === 2) return "Tier 1–2 (Complete + Strong)";
  const words = tiers.map(tierWord);
  return words.length > 1 ? `${words.slice(0, -1).join(", ")} and ${words.at(-1)}` : words[0];
}
// Label with noun, e.g. "confirmed and probable insertions"
function levelled(filter, found = 2) {
  const words = tierWords(filter), noun = found === 1 ? "insertion" : "insertions";
  return !GRADED ? `putative ${noun}` : (!V4_SCHEMA && !tiersOf(filter)) ? `${noun} of ${found === 1 ? "any" : "every"} evidence level` : `${found === 1 ? words.replace(" and ", " or ") : words} ${noun}`;
}
// What a filter asks beyond the evidence level, one entry for each field: {field, text}
function conditions(filter) {
  const f = tidy(filter), out = [], put = (field, text) => out.push({ field, text });
  if (V4_SCHEMA && f.reason) put("reason", listOf(f.reason.split(",").map(r => REASON_LABEL[r] ?? r), 4));
  if (f.t5) put("t5", listOf(f.t5.split(",").map(k => T5_BUCKETS.find(b => b[0] === k)?.[1] ?? k), 4));
  if (f.kind) put("kind", f.kind === "bio" ? "biological only" : listOf(f.kind.split(",").map(k => kindName(k).toLowerCase()), 4));
  if (f.family) put("family", `family ${f.family}`);
  if (f.donor.length) put("donor", listOf(f.donor.map(name => donorShortLabel(name, 24)), 3));
  if (f.sample) put("sample", f.sample);
  if (f.group) put("group", sampleGroupLabel(f.group));
  if (f.age) put("age", ageFilterLabel(f.age));
  if (f.mod) put("mod", modFilterLabel(f.mod));
  if (f.ctx) put("ctx", ctxFilterLabel(f.ctx));
  if (f.proof) put("proof", proofFilterLabel(f.proof));
  if (f.tsd) put("tsd", tsdFilterLabel(f.tsd));
  if (f.chr) put("chr", f.chr);
  if (f.gene) put("gene", `gene ${f.gene}`);
  if (f.where) put("where", f.where.split(",").map(where => WHERE[where] ?? where).join(" or "));
  if (f.region) { const area = parseRegion(f.region); put("region", area ? region(area.chr, area.start, area.stop) : f.region); }
  if (f.source) put("source", f.source === "assembled" ? "ref-free assembled" : "library match");
  if (f.comp) put("comp", f.comp === "mitochondrial" ? "chrM (mitochondrial)" : "nuclear");
  if (f.caution) put("caution", f.caution === "any" ? "with a caution" : f.caution === "none" ? "without cautions" : cautionWord(f.caution));
  if (f.shared) put("shared", "in 2 or more samples");
  if (f.q) put("q", `“${f.q}”`);
  return out;
}

// The choices of evidence level, as filters: what the page opens with, each level, and everything
function tierChoices(filter) {
  if (!GRADED) return [];
  const now = tidy(filter);
  if (V4_SCHEMA) {
    const choices = [...DISP_ORDER.map(d => tidy({ ...filter, disp: d, ev: "all", reason: "" })), tidy({ ...filter, disp: "all", ev: "all", reason: "" })];
    if (!choices.some(c => sameFilter(c, now))) choices.splice(-1, 0, now);
    return choices;
  }
  const choices = [...(MAIN.length > 1 ? [String(MAIN)] : []), "1", "2", "3", "4", "5", "all"].map(tier => tidy({ ...filter, tier }));
  if (!choices.some(choice => choice.tier === now.tier)) choices.splice(-1, 0, now); // an address can ask for levels that no chip stands for: then that choice gets a chip
  return choices;
}
// Single-pass exact counts for a facet menu on the insertions list: matches count({ ...filter, [field]: value })
const FACET_FIELDS = new Set(["sample", "chr", "where", "source", "comp", "shared", "caution"]);
function facetCounts(filter, field) {
  const base = select(without(filter, field)), counts = new Map();
  const bump = k => counts.set(k, (counts.get(k) ?? 0) + 1);
  for (const t of base) {
    if (field === "sample") for (const sName of unique(t.v.samples)) bump(sName);
    else if (field === "chr") bump(t.chr);
    else if (field === "where") bump(t.v.where || "unknown");
    else if (field === "source") bump(t.v.source);
    else if (field === "comp") bump(t.v.comp);
    else if (field === "shared") { if (t.v.nsamples >= 2) bump("true"); }
    else if (field === "caution") {
      const codes = unique(t.v.flagCodes);
      if (codes.length) { bump("any"); for (const code of codes) bump(code); }
      else bump("none");
    }
  }
  return { total: base.length, counts };
}
// The donors that have rows under the other conditions, most first: [{name, count}]
function donorChoices(filter, list = "insertions") {
  const f = tidy(filter), rest = without(f, "donor"), rows = [];
  const bioRank = name => (kindBioFirst(f.kind) ? (isBioKind(CONTIG.get(name)?.kind) ? 0 : 1) : 0);
  let countsInRest = null, genesUsual = null;
  if (list === "insertions") {
    countsInRest = new Map();
    for (const t of select(rest)) countsInRest.set(t.v.donor, (countsInRest.get(t.v.donor) ?? 0) + 1);
  } else if (list === "genes") {
    countsInRest = new Map();
    genesUsual = new Map();
    for (const t of select(rest)) {
      let set = countsInRest.get(t.v.donor);
      if (!set) { set = new Set(); countsInRest.set(t.v.donor, set); }
      for (const g of t.v.genes) set.add(g);
    }
    for (const t of select({})) {
      let set = genesUsual.get(t.v.donor);
      if (!set) { set = new Set(); genesUsual.set(t.v.donor, set); }
      for (const g of t.v.genes) set.add(g);
    }
  }
  for (const contig of CONTIGS) {
    if (!byDonor.has(contig.name)) continue;
    if (!kindMatches(contig.kind, f.kind)) continue;
    if (f.family && donorFamily(contig.name).toLowerCase() !== f.family.toLowerCase()) continue;
    const cVal = list === "insertions" ? (countsInRest.get(contig.name) ?? 0)
      : list === "genes" ? (countsInRest.get(contig.name)?.size ?? 0)
      : sizeOf(list, { ...rest, donor: [contig.name] });
    const uVal = list === "insertions" ? (DONOR_MAIN_COUNTS.get(contig.name) ?? 0)
      : list === "genes" ? (genesUsual.get(contig.name)?.size ?? 0)
      : sizeOf(list, { donor: [contig.name] });
    rows.push({ name: contig.name, count: cVal, usual: uVal });
  }
  return rows.sort((a, b) => (bioRank(a.name) - bioRank(b.name)) || (b.count - a.count) || (b.usual - a.usual));
}

// ---------- When a list is empty: what there is instead ----------

// Nearby non-empty filters for empty-state suggestions
function waysOut(filter, fixed = {}) {
  const f = tidy(filter), ways = [], put = (other, text) => { const found = count(other); if (found && !ways.some(way => sameFilter(way.filter, other))) ways.push({ filter: tidy(other), count: found, text: text(found) }); };
  const loose = conditions(f).filter(({ field }) => !(field in fixed));
  if (V4_SCHEMA) {
    const ds = dispOf(f);
    if (ds) for (const d of DISP_ORDER) if (!ds.includes(d)) put({ ...f, disp: d, ev: "all", reason: "" }, n => `${number(n)} ${DISP_DEF[d][0]}`);
    if (f.ev !== "all") put({ ...f, ev: "all" }, n => `${number(n)} at any grade (P1–P4)`);
    if (ways.length) return ways;
  } else {
    const tiers = tiersOf(f);
    if (tiers) for (const tier of [1, 2, 3, 4, 5]) if (!tiers.includes(tier)) put({ ...f, tier: String(tier) }, found => `${number(found)} ${tierWord(tier)}`);
    if (ways.length) return ways; // the same question has an answer at another level: that is the nearest
  }
  for (const { field, text } of loose) put(without(f, field), found => `${number(found)} without the condition ${text}`);
  if (!ways.length) for (const { field, text } of loose) put({ ...without(f, field), ...(V4_SCHEMA ? { disp: "all", ev: "all", reason: "" } : { tier: "all" }) }, found => `${number(found)} of any verdict without the condition ${text}`);
  put(fixed, found => `all ${number(found)} ${tierWords({})}`);
  return ways;
}
