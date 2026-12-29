// 13-checks: trust checklist per insertion and default sort order. Engine tiers stay unchanged; failed checks appear as cautions.
// The engine proves tiers 1-2 directly; engine cautions fail matching checks and mark lowered calls held.

const REACH_MIN = 35, SPLIT_MIN = 2, SPLIT_SHARE = 0.1, PAIRS_MIN = 2, PAIRS_ONLY_MIN = 3, PAIRS_ONLY_BASES = 35, HOMOLOGY_MAX = 10, GAP_MAX = 25, REPEAT_SAMPLES = 5;
const MITOCHONDRIAL = /^(chr)?(m|mt)$/i;

// The checks in display order; the last exists only for engines that verify donor reads.
const CHECKS = [
  { key: "joined", label: "The two genomes meet at one exact base, read through by 2 or more split fragments" },
  { key: "reach", label: "Reads reach 35 or more bases into both genomes at the join" },
  { key: "share", label: "1 in 10 or more of its fragments is a split read" },
  { key: "pairs", label: "2 or more distinct read pairs span it (and, with no join read through, 3 or more that fit only here, in 3 or more places on the host and on 35 or more bases of the donor)" },
  { key: "homology", label: "The bases that both genomes share at the join are 10 or fewer" },
  { key: "gap", label: "The two ends lie 25 bases or fewer apart on the host" },
  { key: "chance", label: "Chance does not explain the fragments" },
  { key: "clean", label: "Not a place or a donor that is known to mislead" },
  { key: "donor", label: "The samples that show the place hold enough reads of the donor" },
];
const ENGINE_ONLY = new Set(["donor"]); // checks that results made before the engine's new tier rule cannot answer: they are not among the checks of such a document (never taken as passed)

// True if the engine proves tiers 1-2 (legend mentions donor reads, or any call has held/counted_pairs).
const NEW_TIER_RULE = /fragments of the donor here/;
let PROVEN_BY_ENGINE = false;
const engineProves = doc => doc.meta?.tier_schema >= 5 || (Array.isArray(doc.meta?.tiers) && doc.meta.tiers.some(each => NEW_TIER_RULE.test(each?.rule ?? ""))) || (Array.isArray(doc.transfers) && doc.transfers.some(transfer => transfer?.held != null || transfer?.counted_pairs != null));
// Checks applicable to this document
const activeChecks = () => (PROVEN_BY_ENGINE ? CHECKS : CHECKS.filter(check => !ENGINE_ONLY.has(check.key)));
// Causes for engine-held calls, sorted severity-first (Decoy/Vector -> Compartment/Paralog -> Repeat/Artifact -> Proof floor)
const HELD_CAUSES = [
  ["lab_vector", "it matches a lab vector or plasmid-backbone decoy"],
  ["negative_control", "it matches a non-human negative-control element"],
  ["numt_paralog", "it matches a human nuclear mitochondrial pseudogene (NUMT)"],
  ["mitochondrial", "it lies on the mitochondrial genome"],
  ["unplaced_contig", "it lies on an unplaced, alternate, or decoy scaffold"],
  ["known_human_te_site", "it lies inside a known human reference transposon"],
  ["donor_absent", "a sample that shows the place has too few reads of the donor"],
  ["organism_background", "unexpected bulk kitome/organism DNA was detected in the sample"],
  ["index_hop_veto", "a higher-depth sample in the same study shares the exact join (≥10×, index-hopping risk)"],
  ["short_n_donor", "the donor contig is a short N-heavy fragment (<500 bp with ≥25% N or <150 non-N bp)"],
  ["low_uniqueness", "fewer than half of its fragments place uniquely"],
  ["masked_patch", "reads span only a short host segment enclosed by donor matches with no flanking host pairs"],
  ["clipped_mates", "most human-side matches of its unresolved pairs are clipped on both ends (embedded short match, not a full human mate)"],
  ["long_homology_cap", "shared microhomology at the join exceeds 20 bp"],
  ["chimera_dup", "heavy PCR duplication (>4×) collapsed at one host start site"],
  ["contig_unverified", "its reference-free assembled contig lacks full support (≥5 fragments, both flanks, consensus ≥0.90, MMseqs2/BLAST hit)"],
  ["short_overhang", "the join is not read through on its own (no read runs 35 or more bases into each genome, with 30 or more of them bases that only that genome explains)"],
  ["short_mates", "too few of its read pairs can be shown to count"],
];
const HELD_RANK = new Map(HELD_CAUSES.map(([code], idx) => [code, idx]));
// MECE 4-bucket sub-classification of Tier 5 · Blocked calls (priority order)
const T5_BUCKETS = [
  ["decoy", "Decoy / Vector", "Lab vector, plasmid backbone, or negative-control decoy", new Set(["lab_vector", "negative_control"])],
  ["compartment", "Compartment / Paralog", "NUMT, chrM, unplaced scaffold, known human TE site, or donor absent in sample", new Set(["numt_paralog", "mitochondrial", "unplaced_contig", "known_human_te_site", "donor_absent"])],
  ["artifact", "Repeat / Artifact", "Low uniqueness (<50%), short N-heavy donor, masked patch, clipped mates, >20 bp homology, chimera, kitome, or index-hop", new Set(["short_n_donor", "low_uniqueness", "masked_patch", "clipped_mates", "long_homology_cap", "chimera_dup", "contig_unverified", "organism_background", "index_hop_veto"])],
  ["proof", "Unproven junction", "Split overhang <35 bp or spanning mates <30 bp (reads kept when held)", new Set(["short_overhang", "short_mates"])],
];
function t5Bucket(v) {
  if (v?.tier !== 5) return "";
  const cs = v.engineCodes ?? v.flagCodes ?? [], kind = CONTIG.get(v.donor)?.kind;
  if (cs.some(c => T5_BUCKETS[0][3].has(c)) || v.transfer?.is_vector || v.transfer?.is_control || kind === "vector" || kind === "control" || kind === "negative_control") return "decoy";
  if (cs.some(c => T5_BUCKETS[1][3].has(c)) || v.transfer?.numt_paralog || MITOCHONDRIAL.test(v.transfer?.chr ?? "")) return "compartment";
  if (cs.some(c => T5_BUCKETS[2][3].has(c))) return "artifact";
  return "proof";
}
const heldText = v => `Raw counts matched ${tierWord(v.held)}, lowered to ${tierWord(v.tier)} by gates below (reads kept).`;
// The cautions that the checks add, beside the engine's own
const CHECK_CAUTIONS = {
  short_donor_overhang: "No read runs further than {n} bases into the donor at the best join (35 are needed): the same few bases match by chance or by resemblance.",
  short_host_overhang: "No read runs further than {n} bases into the host genome at the best join (35 are needed): the same few bases match by chance or by resemblance.",
  few_split_reads: "Under 1 in 10 of its fragments is a split read: most of the evidence is pairs, which a repeat can give.",
  pairs_one_stretch: "The pairs that span it lie on {n} bases of the donor in {m} places: too little to say that DNA joined here.",
  recurs_like_repeat: "No join is read through, and the same place shows in {n} samples: this recurs like a repeat.",
  mitochondrial: "On the mitochondrial genome, whose own DNA matches many viruses and transposons: not an insertion into the nuclear genome.",
  other_species: "The donor is an element of another species that is not a tool for human cells: contamination or a look-alike.",
  long_homology: "The two genomes share {n} bases at the join (10 or fewer are usual for a join made by the cell).",
  wide_gap: "The two ends lie {n} bases apart on the host (25 or fewer are usual).",
};
const CHECK_WORDS = { short_donor_overhang: "short overhang on the donor", short_host_overhang: "short overhang on the host", few_split_reads: "few split reads", pairs_one_stretch: "pairs on one short stretch", recurs_like_repeat: "recurs like a repeat", mitochondrial: "mitochondrial DNA", other_species: "non-human TE (not a lab tool)", long_homology: "long shared bases at the join", wide_gap: "ends far apart",
  held: "held back" }; // held: the engine's checks lowered a call that its earlier rule made confirmed or probable (heldText)

// Outer end of each LTR of the donor annotation
const ltrEnds = contig => (contig?.genes ?? []).filter(gene => gene.kind === "LTR").map(gene => (gene.start <= 1 ? gene.end : gene.end >= (contig.length || Infinity) ? gene.start : null)).filter(end => end != null);

const expBp = e => (e?.[1] ? (e[0] === e[1] ? `${e[1]}` : `${e[0]}–${e[1]}`) : "");
function resolvedEndsOf(j, p) {
  const { left: l, right: r } = endsOf(j ?? [], p ?? null), ok = x => Boolean(x?.donor != null && (x.split ?? 0) > 0);
  return { left: ok(l) ? l : null, right: ok(r) ? r : null, count: Number(ok(l)) + Number(ok(r)) };
}
const TE_FB = [[/line\/r2\b/, "R2", "LINE", "polyA", 0, 0], [/line\/r1(?:\b|-)/, "LINE (R1)", "LINE", "polyA", 7, 20], [/line\//, "LINE", "LINE", "polyA", 7, 20], [/ple\//, "Penelope (PLE)", "PLE", "polyA", 6, 12], [/sine\//, "SINE", "SINE", "polyA", 7, 20], [/long terminal repeat|ltr\//, "LTR", "LTR", "LTR", 4, 6], [/rc\/helitron/, "Helitron", "Helitron", "rolling-circle", 0, 0], [/dna\/tcmar/, "Tc1/mariner", "DNA", "TIR", 2, 2, "TA"], [/dna\/(piggybac|kolobok)/, "DNA", "DNA", "TIR", 4, 4, "TTAA"], [/dna\/(pif|harb|cmc|academ)/, "DNA", "DNA", "TIR", 3, 3], [/dna\/(hat|p\b|merlin)/, "DNA", "DNA", "TIR", 8, 8], [/dna\/mule/, "Mutator", "DNA", "TIR", 9, 11], [/dna\//, "DNA", "DNA", "TIR", 2, 10]];
function resolveTeFp(tr) {
  const raw = tr?.te_fingerprint ?? null, c = CONTIG.get(tr?.v?.donor ?? tr?.virus), s = String(c?.info?.Class ?? "").toLowerCase();
  const p = (!raw || raw.terminal === "none") && s ? TE_FB.find(r => r[0].test(s)) : null;
  if (!p) return raw;
  const [, family, cls, terminal, lo, hi, expected_motif = ""] = p, len = c.length || 0, ltrs = ltrEnds(c), { left: l, right: r } = resolvedEndsOf(tr?.v?.joins ?? tr?.joins, tr?.v?.point ?? tr?.breakpoint);
  const near = x => len > 0 && x != null && (x <= 15 || len - x <= 15 || ltrs.some(e => Math.abs(x - e) <= 15)), lE = l ? near(l.donor) : null, rE = r ? near(r.donor) : null, tOk = l && r ? (lE && rE) : (l ? lE : r ? rE : null);
  const obs = raw?.observed_tsd_bp ?? (l && r ? l.recipient - r.recipient + 1 : null), mh = (l?.microhomology > 0 ? l.microhomology : 0) + (r?.microhomology > 0 ? r.microhomology : 0);
  const tM = obs != null && hi > 0 ? (obs - mh <= hi && obs >= lo) : null, vec = Boolean(raw?.vector_risk);
  return { ...(raw ?? {}), family, class: cls, terminal, expected_tsd: [lo, hi], expected_motif, left_at_end: lE, right_at_end: rE, termini_ok: tOk, observed_tsd_bp: obs, tsd_match: tM,
    verdict: !(l || r) ? "unresolved" : tOk && tM ? (vec ? "canonical_vector" : "canonical_transposition") : tOk ? (vec ? "vector_terminus" : "terminus_matched") : "internal_fragment" };
}
function termLbl(t, p, len) {
  const i5 = p != null && p <= 15, i3 = p != null && len > 0 && len - p <= 15;
  return t === "TIR" || t === "LTR" ? (i5 ? `5' ${t}` : i3 ? `3' ${t}` : `${t} end`) : t === "polyA" ? (i5 ? "5' end" : i3 ? "3' polyA" : "5'/3' end") : t === "rolling-circle" ? (i5 ? "5' end" : i3 ? "3' end" : "element end") : t === "none" ? (p == null ? "element end" : "n/a") : "TIR/LTR end";
}
const teEndMeta = (fp, j, side, c) => {
  const atEnd = side === "L" ? fp?.left_at_end : fp?.right_at_end, len = c?.length || 0, pos = j?.donor;
  return !fp || fp.terminal === "none" || atEnd == null || pos == null ? null : { atEnd, pos, len, dist: len ? Math.min(Math.max(0, pos - 1), Math.max(0, len - pos)) : null, side, terminal: fp.terminal, family: fp.family || "", lbl: atEnd ? termLbl(fp.terminal, pos, len) : "internal" };
};

// Distinct spanning pairs, host places, and donor bases covered from stored reads
function pairEvidence(loci) {
  const seen = new Set(), places = new Set(), bases = [];
  let stored = 0, hParts = 0, dClip = 0, longPairs = 0;
  for (const locus of loci) {
    for (const [kind, , human, donor, flags = 2] of locus.detail ?? []) {
      stored++;
      if (kind === 0 && (flags & 2)) {
        for (const p of human) {
          if (typeof p[2] === "number" && typeof p[3] === "number") {
            hParts++;
            if (p[2] >= 5 && p[3] >= 5) dClip++;
          }
        }
      }
      if (!(flags & 2) || (flags & 1) || !human.length || !donor.length) continue; // a pair that matches both genomes, fits only here and is no split read
      const key = [...human, ...donor].map(p => `${p[4]}:${p[4] === "+" ? p[0] : p[1]}`).sort().join(",");
      if (seen.has(key)) continue;
      seen.add(key);
      places.add(`${locus.chr}:${human[0][0]}:${human[0][4]}`);
      if (Math.max(...human.map(p => p[1] - p[0] + 1)) >= REACH_MIN && Math.max(...donor.map(p => p[1] - p[0] + 1)) >= REACH_MIN) longPairs++;
      for (const part of donor) bases.push([part[0], part[1]]);
    }
  }
  bases.sort((a, b) => a[0] - b[0]);
  let covered = 0, end = -Infinity;
  for (const [first, last] of bases) { if (last > end) { covered += last - Math.max(first - 1, end); end = last; } }
  return { distinct: seen.size, places: places.size, covered, stored, hParts, dClip, longPairs };
}

// Checklist for one insertion (light form without words; full rows/cautions when words=true).
const NONE = Object.freeze([]);
// Percentage with extra decimal if rounding would cross SPLIT_SHARE
function shareText(fraction) {
  let text = fixed(100 * fraction, 1);
  if ((Number(text) >= 100 * SPLIT_SHARE) !== (fraction >= SPLIT_SHARE)) text = fixed(100 * fraction, 2);
  return `${text}%`;
}
function checklistOf(transfer, v, words = false) {
  const point = v.point, resolved = Boolean(point && point.donor != null && (point.split ?? 0) > 0), both = Boolean(transfer.both_flanks), contig = CONTIG.get(v.donor);
  const stored = v.loci.some(locus => locus.has_reads ?? locus.detail?.length), seen = stored ? pairEvidence(v.loci) : null;
  const states = [], rows = [], cautions = [];
  const put = (key, state, value) => { states.push(state); if (words) rows.push({ ...CHECKS.find(each => each.key === key), state, value: value() }); };
  const caution = (code, numbers = {}) => cautions.push(words ? { code, text: CHECK_CAUTIONS[code].replace(/\{(\w)\}/g, (_, name) => number(numbers[name])) } : { code });
  const said = code => (v.transfer.flags ?? []).find(flag => flag.code === code)?.text ?? ""; // what the engine's own caution says, in its words
  if (v.held) cautions.push(words ? { code: "held", text: heldText(v) } : { code: "held" }); // first, so that it is the first thing said of the call
  // 1. the join read through, by enough fragments
  const rEnds = resolved ? resolvedEndsOf(v.joins, point) : { left: null, right: null, count: 0 };
  const ends = rEnds.count === 2 ? rEnds : { left: point, right: null };
  const resolvedEnds = [ends.left, ends.right].filter(end => end && end.donor != null && (end.split ?? 0) > 0);
  put("joined", resolvedEnds.length && resolvedEnds.every(end => end.split >= SPLIT_MIN) ? "pass" : "fail", () => (resolved ? (resolvedEnds.length > 1 ? `L ${number(ends.left.split)}, R ${number(ends.right.split)} split fragments` : plural(point.split, "split fragment")) : "no split read at the best join"));
  // 2. read reach on both genomes (worse of page numbers vs engine short_overhang)
  const reach = resolved ? point.reach : null, shortest = reach ? Math.min(...reach) : null, shortByNumbers = Boolean(reach) && shortest < REACH_MIN, shortByEngine = resolved && v.engineCodes.includes("short_overhang");
  put("reach", shortByNumbers || shortByEngine ? "fail" : !resolved || !reach ? "na" : "pass", () => {
    const numbers = reach ? `${number(reach[0])} and ${number(reach[1])} bases` : resolved ? "not known: these results do not keep it" : "";
    if (!shortByEngine) return numbers;
    return `${numbers} · ${shortByNumbers ? "page (<35 bp) & engine failed" : reach ? "page passed, engine failed" : "engine failed"}: ${said("short_overhang")}`;
  });
  if (reach && !shortByEngine) { // when the engine omits short_overhang, apply the page's overhang check
    if (reach[1] < REACH_MIN) caution("short_donor_overhang", { n: reach[1] });
    if (reach[0] < REACH_MIN) caution("short_host_overhang", { n: reach[0] });
  }
  // 3. split reads among the fragments
  const fraction = v.fragments ? v.chimeric / v.fragments : 0;
  put("share", !v.fragments ? "na" : fraction >= SPLIT_SHARE ? "pass" : "fail", () => (v.fragments ? `${number(v.chimeric)} of ${number(v.fragments)} fragments (${shareText(fraction)})` : "not known: these results do not count the fragments"));
  if (v.fragments && fraction < SPLIT_SHARE && v.chimeric > 0) caution("few_split_reads");
  // 3b. the pairs, counted once each; with no join read through, they must lie on more of the donor than one repeated stretch
  const distinct = Math.max(v.hybrid, seen?.distinct ?? 0); // the engine counts each fragment once; the stored reads may add what it did not count as a pair across the join
  let pairsOk = distinct >= PAIRS_MIN, pairsNote = () => plural(distinct, "distinct pair");
  if (!resolved) { // without a join, only the pairs themselves can be judged, and for that their reads have to be kept
    pairsOk = Boolean(seen) && seen.distinct >= PAIRS_ONLY_MIN && seen.places >= PAIRS_ONLY_MIN && seen.covered >= PAIRS_ONLY_BASES;
    pairsNote = () => (seen ? `${number(seen.distinct)} distinct ${seen.distinct === 1 ? "pair" : "pairs"} of the ${number(seen.stored)} stored fit${seen.distinct === 1 ? "s" : ""} only here, in ${plural(seen.places, "place")}, on ${plural(seen.covered, "base")} of the donor`
      : `${plural(v.hybrid, "pair")}; their reads are not in the results, so this cannot be checked`);
    if (seen && !pairsOk && seen.covered < PAIRS_ONLY_BASES) caution("pairs_one_stretch", { n: seen.covered, m: seen.places });
  }
  // the engine's own check (short_mates: the pairs that can be shown to count are too few) counts too: the worse verdict wins
  const fewMates = v.engineCodes.includes("short_mates"), unknown = !resolved && !seen;
  put("pairs", fewMates ? "fail" : unknown ? "na" : pairsOk ? "pass" : "fail", () => {
    if (!fewMates) return pairsNote();
    const counts = v.counted != null ? `${v.counted ? number(v.counted) : "0"} of ${number(v.hybrid)} pairs counted (need ≥30 bp human mate)` : said("short_mates");
    return `${pairsNote()} · ${unknown ? "engine failed" : pairsOk ? "page passed, engine failed" : "page & engine failed"}: ${counts}`;
  });
  // 4. the bases that both genomes share at the join, and the gap between the two ends
  const homology = resolved && point.microhomology != null && point.microhomology >= 0 ? point.microhomology : null;
  put("homology", !resolved || homology == null ? "na" : homology <= HOMOLOGY_MAX ? "pass" : "fail", () => (homology == null ? "" : plural(homology, "base")));
  if (homology != null && homology > HOMOLOGY_MAX) caution("long_homology", { n: homology });
  const gap = (both || rEnds.count === 2) && ends.left && ends.right ? Math.abs(ends.right.recipient - ends.left.recipient) : null;
  put("gap", gap == null ? "na" : gap <= GAP_MAX ? "pass" : "fail", () => (gap == null ? "only one end was found" : plural(gap, "base")));
  if (gap != null && gap > GAP_MAX) caution("wide_gap", { n: gap });
  // 5. chance
  put("chance", v.significant ? "pass" : "fail", () => (transfer.chance ? tidyChance(transfer.chance) : v.significant ? "" : "within what chance gives"));
  // 6. places and donors that are known to mislead, and a repeat's way of showing in many samples at the same place
  const why = [];
  if (MITOCHONDRIAL.test(transfer.chr) || v.engineCodes.includes("mitochondrial")) { why.push("on the mitochondrial genome"); if (!v.engineCodes.includes("mitochondrial")) caution("mitochondrial"); }
  if (v.engineCodes.includes("unplaced_contig")) why.push("on an unplaced, alternate, or decoy scaffold");
  if (v.engineCodes.includes("masked_patch")) why.push("reads span only a short host segment enclosed by donor matches (masked donor patch)");
  if (v.engineCodes.includes("clipped_mates")) why.push("human-side matches of unresolved pairs are clipped on both ends");
  if (v.engineCodes.includes("short_n_donor")) why.push("donor contig is a short N-heavy fragment");
  if (contig?.kind === "vector" || v.engineCodes.includes("lab_vector")) why.push("matches a lab vector or plasmid-backbone decoy");
  if (contig?.kind === "control" || contig?.kind === "negative_control" || v.engineCodes.includes("negative_control")) why.push("matches a negative-control element (expected absent in human DNA)");
  if (v.engineCodes.includes("numt_paralog") || transfer.numt_paralog) why.push("matches a human nuclear mitochondrial pseudogene (NUMT)");
  if (v.engineCodes.includes("known_human_te_site")) why.push("overlaps or lies near a known human reference transposon");
  if (v.engineCodes.includes("organism_background")) why.push("bulk DNA from the donor organism was detected in the sample");
  if (contig?.kind === "transposon" && String(contig.info?.["Tool in human cells"]).toLowerCase() !== "true") { why.push(`an element of ${contig.info?.Organism ?? "another species"}`); caution("other_species"); }
  if (v.engineCodes.includes("low_uniqueness")) why.push("most reads fit other places too");
  put("clean", why.length ? "fail" : "pass", () => why.join("; "));
  if (!resolved && v.nsamples >= REPEAT_SAMPLES) caution("recurs_like_repeat", { n: v.nsamples });
  // 7. engine donor presence check (only judged on tiers 1-2 or held calls; ENGINE_ONLY)
  if (PROVEN_BY_ENGINE) {
    const absent = v.engineCodes.includes("donor_absent"), judged = (v.tier >= 1 && v.tier <= 2) || v.held > 0;
    put("donor", absent ? "fail" : judged ? "pass" : "na", () => (absent ? said("donor_absent") : judged ? "Donor DNA present in all showing samples (≥3 frags judged)" : "Not judged by engine (only Tier 1–2 and held-back calls)"));
  }
  // the bonus: a retrovirus joins at the end of its LTR
  const bonus = resolved && ltrEnds(contig).some(end => Math.abs(point.donor - end) <= 5);
  const count = state => states.filter(each => each === state).length;
  const light = { states, passed: count("pass"), failed: count("fail"), applicable: states.length - count("na"), bonus, resolved, reads: stored, codes: cautions.length ? cautions.map(flag => flag.code) : NONE,
    fingerprint: states.map(state => ({ pass: "+", fail: "-", na: "." }[state])).join("") + (bonus ? "*" : "") };
  return words ? { ...light, rows, cautions, pairs: seen } : light;
}

// Default table order: MECE tier (1 -> 5), then most supporting fragments, then fewest cautions, then locus ID.
const byChecks = (a, b) => (a.v.tier - b.v.tier) || (b.v.fragments - a.v.fragments) || (a.v.flagCodes.length - b.v.flagCodes.length) || (a.id - b.id);

// ---------- MECE 7-factor evidence balance table ----------

const B = t => [t, 1];
const evOut = (f = [], a = [], note = "") => {
  const against = a.filter(Boolean).map(x => (Array.isArray(x) ? { text: x[0], block: true } : { text: x, block: false }));
  return { forText: f.filter(Boolean).join("; "), againstText: against.map(x => x.text).join("; "), note, block: against.some(x => x.block), against };
};
const EVIDENCE_FACTORS = [
  {
    id: "junction", label: "Junction proof",
    codes: ["unresolved", "single_fragment", "short_overhang", "short_donor_overhang", "short_host_overhang", "few_split_reads", "long_homology", "long_homology_cap", "contig_unverified"],
    eval(t, v, c) {
      const a = [], f = [], p = v.point;
      if (!c.res || c.has("unresolved")) a.push(B(`No split read crosses the join (position known only within ${number(Math.max(1, (t.stop ?? 0) - (t.start ?? 0) + 1))} bp)`));
      if (c.has("contig_unverified")) a.push(B("Ref-free assembled contig lacks full support (needs ≥5 frags, 2 flanks, ≥0.90 consensus, MMseqs2/BLAST hit)"));
      if (c.has("long_homology_cap")) a.push(B("Excessive shared microhomology (>20 bp) blocks call (Tier 5)"));
      if (c.has("single_fragment") || (c.res && (p?.split ?? 0) === 1)) a.push("Only 1 split fragment crosses the best join");
      if (c.has("short_overhang")) a.push(B("Split reach stops short of 35 bp (or <30 unique bp past shared bases) — join not proven"));
      else {
        const sides = [c.has("short_donor_overhang") && "donor", c.has("short_host_overhang") && HOST()].filter(Boolean);
        if (sides.length) a.push(B(`Split overhang stops short of 35 bp on ${sides.join(" and ")}`));
      }
      if (c.has("few_split_reads")) a.push(`Low split-read share (${shareText(v.fragments ? v.chimeric / v.fragments : 0)}, under 10%)`);
      if (c.has("long_homology") && p?.microhomology > 0) a.push(`Long shared sequence at join (${number(p.microhomology)} bp, >10 bp)`);
      if (c.res && !c.has("short_overhang") && !c.has("short_donor_overhang") && !c.has("short_host_overhang")) {
        const r = p?.reach ? ` · reach ${number(p.reach[0])}/${number(p.reach[1])} bp (≥35)` : "";
        const sh = v.fragments && v.chimeric / v.fragments >= SPLIT_SHARE ? ` · ${shareText(v.chimeric / v.fragments)} split` : "";
        f.push(`${plural(p.split, "split fragment")} across exact join${r}${sh}`);
      }
      if (t.meth?.n_span >= 2) f.push(`Long-read span: ${number(t.meth.n_span)} uninterrupted read(s)${t.meth.n_duplex ? ` (${number(t.meth.n_duplex)} duplex)` : ""}`);
      else if (t.meth?.n_span === 1 && v.tier === 2) f.push("1-mol verified HiFi/duplex long read");
      if (t.source === "assembled" && !c.has("contig_unverified")) f.push("Verified assembled contig (≥5 frags, 2 flanks, ≥0.90 consensus)");
      return evOut(f, a);
    },
  },
  {
    id: "pairs", label: "Spanning pairs",
    codes: ["short_mates", "pairs_one_stretch", "clipped_mates", "duplicates", "chimera_dup"],
    eval(_, v, c) {
      const a = [], f = [], s = c.seen, st = c.state("pairs");
      if (c.has("clipped_mates") || (!c.res && c.dClip)) a.push(B(c.dClip ? `${number(s.dClip)} of ${number(s.hParts)} human matches are clipped on both ends (embedded short hits, not full human mates)` : "Most human-side matches of unresolved pairs are clipped on both ends"));
      if (c.has("short_mates")) a.push(B(`${v.counted != null ? `Only ${number(v.counted)} of ${number(v.hybrid)}` : "Too few"} hybrid pairs meet the ≥30 bp mate floor`));
      if (c.has("pairs_one_stretch") || (!c.res && s && st === "fail")) a.push(B(s ? `Pairs cluster at ${plural(s.places, "host coordinate")} across ${plural(s.covered, "donor base")} (need ≥3 places & ≥35 bp)` : "Pairs span too little of the donor"));
      if (!c.res && s && s.stored > 0 && s.longPairs === 0) a.push(B(`None of the ${number(s.stored)} stored pairs reach 35 bp on both sides`));
      if (c.has("chimera_dup")) a.push(B("Single-start PCR chimera (>4× reads from 1 host start)"));
      if (c.has("duplicates")) a.push(`Heavy PCR duplication (${number(v.reads)} reads from ${number(v.fragments)} fragments, >4×)`);
      const distinct = Math.max(v.hybrid, s?.distinct ?? 0);
      if (!a.length && st === "fail") a.push(`${distinct ? `Only ${plural(distinct, "spanning pair")}` : "0 spanning pairs"} across the join (checklist expects ≥2)`);
      if (st === "pass" && !a.some(Array.isArray)) f.push(`${plural(distinct, "distinct hybrid pair")} span the join${!c.res && s ? ` across ${plural(s.places, "host place")} and ${plural(s.covered, "donor base")}` : ""}`);
      return evOut(f, a, !f.length && !a.length && st === "na" ? "Reads not stored — spanning pairs cannot be verified" : "");
    },
  },
  {
    id: "structure", label: "Insertion structure",
    codes: ["one_sided", "wide_gap", "masked_patch", "strand_bias"],
    eval(t, _, c) {
      const a = [], f = [];
      if (c.has("masked_patch")) a.push(B("Reads enclose only a short host patch between donor matches (masked donor repeat)"));
      if (c.has("wide_gap") && c.gap != null) a.push(`Two ends lie ${number(c.gap)} bp apart on host (>25 bp)`);
      if (c.has("strand_bias")) a.push("Strong human-strand imbalance across distinct fragments (p < 0.001)");
      if (t.both_flanks && !c.has("masked_patch") && !c.has("wide_gap")) f.push(`Both insertion ends found${c.gap != null ? `, ${plural(c.gap, "base")} apart on host` : ""}`);
      const note = !f.length && !a.length ? (c.twoEnds && !c.has("masked_patch") && !c.has("wide_gap") ? `Both ends resolved (${plural(c.gap, "base")} apart on host; reach <35 bp)` : c.has("one_sided") || (c.res && !t.both_flanks) ? "Only one end found (common in viral deletions or beside repeats; does not fail checks)" : "Ends not base-resolved") : "";
      return evOut(f, a, note);
    },
  },
  {
    id: "stats", label: "Chance & recurrence",
    codes: ["could_be_chance", "shared_junction", "recurs_like_repeat", "index_hop_veto", "ch_cancer_driver"],
    eval(t, v, c) {
      const a = [], f = [];
      if (c.has("could_be_chance") || !v.significant) a.push(B("Within random stray-fragment noise (E ≥ α)"));
      if (c.has("index_hop_veto")) a.push(B("Same exact join at ≥10× higher depth in same study (index-hopping veto)"));
      if (c.has("ch_cancer_driver")) a.push("Clonal-hematopoiesis driver gene (excluded from ageing selection test)");
      if (c.has("recurs_like_repeat")) a.push(B(`Unresolved locus recurs in ${number(v.nsamples)} samples like a genomic repeat`));
      if (c.has("shared_junction")) a.push("Exact same join recurs across multiple samples — check shared origin or contamination");
      if (v.significant && !c.has("could_be_chance") && !c.has("index_hop_veto")) {
        const ch = t.chance ? tidyChance(t.chance) : (t.log10_e != null ? chanceWords(t.log10_e) : "");
        const rec = v.nsamples > 1 && !c.has("recurs_like_repeat") && !c.has("shared_junction") ? ` · seen in ${plural(v.nsamples, "sample")}${c.studies > 1 ? ` (${plural(c.studies, "study", "studies")})` : ""}` : "";
        f.push(`Unlikely by chance (${ch ? `${ch} · ` : ""}E < α)${rec}`);
      }
      return evOut(f, a);
    },
  },
  {
    id: "donor", label: "Donor validity",
    codes: ["donor_absent", "lab_vector", "lab_tool_risk", "negative_control", "short_n_donor", "other_species", "shared_donor_end", "organism_background", "flora_chimera_risk"],
    eval(t, _, c) {
      const a = [], f = [], k = c.contig?.kind;
      if (c.has("donor_absent")) {
        const dt = (t.flags ?? []).find(fl => fl.code === "donor_absent")?.text ?? "";
        const ex = /\(for example [^)]+\)/.exec(dt);
        a.push(B(ex ? `Sample lacks enough donor reads ${ex[0]}` : (dt ? dt.split(/\.\s/)[0] : "Sample lacks enough donor reads to support this locus")));
      }
      if (c.has("lab_vector") || k === "vector") a.push(B("Matches a lab vector or plasmid-backbone decoy"));
      if (c.has("lab_tool_risk")) a.push("Lab-tool / vector element (internal break blocks to Tier 5)");
      if (c.has("negative_control") || k === "control" || k === "negative_control") a.push(B("Matches a negative-control element"));
      if (c.has("short_n_donor")) a.push(B("Donor contig is a short N-heavy fragment (<500 bp with ≥25% N or <150 non-N bp)"));
      if (c.has("other_species")) a.push(`Element of ${c.contig?.info?.Organism ?? "another species"} not marked as a human-cell tool`);
      if (c.has("organism_background")) a.push(B("Unexpected bulk kitome/organism DNA detected in sample"));
      if (c.has("flora_chimera_risk")) a.push("Expected sample flora present (elevated chimera risk; verify with single-molecule read)");
      if (c.has("shared_donor_end")) a.push(`Same donor base joins ${t.shared_end?.places ?? "multiple"} other host sites in this sample`);
      if (!a.some(Array.isArray) && !c.has("other_species")) {
        const kw = KIND_WORD[k] ?? "donor";
        const ok = PROVEN_BY_ENGINE && c.state("donor") === "pass" ? " · donor reads present in sample" : "";
        f.push(`${isBioKind(k) ? `Biological donor (${kw})` : `Donor sequence (${kw})`}${ok}`);
      }
      return evOut(f, a);
    },
  },
  {
    id: "host", label: "Host locus & repeats",
    codes: ["low_uniqueness", "mitochondrial", "unplaced_contig", "known_human_te_site", "numt_paralog"],
    eval(t, _, c) {
      const a = [], f = [], hr = t.human_repeat;
      if (c.has("low_uniqueness")) a.push(B("Most reads map to multiple genome sites (<50% unique)"));
      if (c.has("mitochondrial") || MITOCHONDRIAL.test(t.chr)) a.push(B("On mitochondrial DNA (chrM/MT), not nuclear genome"));
      if (c.has("unplaced_contig")) a.push(B("On an unplaced, alternate, or decoy scaffold"));
      if (c.has("numt_paralog") || t.numt_paralog) a.push(B("Mitochondrial donor aligns to a human nuclear mitochondrial pseudogene (NUMT)"));
      if (c.has("known_human_te_site")) {
        const txt = hr ? `Lies ${hr.inside ? "inside" : `within ${number(hr.distance)} bp of`} a known human repeat (${hr.family}: ${hr.name})` : "Overlaps or lies near a known human reference transposon";
        a.push(c.contig?.kind === "shared_te" && hr?.inside ? B(txt) : txt);
      }
      if (!a.length) f.push(`Unique nuclear locus (${t.chr})${t.outside_known_human_te ? " · outside known human TEs (>500 bp)" : ""}`);
      return evOut(f, a);
    },
  },
  {
    id: "scar", label: "Mechanistic scar", codes: [],
    eval(t, v, c) {
      const fp = resolveTeFp(t), bon = Boolean(v.checks.bonus);
      if (!bon && !(fp && (fp.termini_ok != null || fp.observed_tsd_bp != null))) return null;
      const a = [], f = [], obs = fp?.observed_tsd_bp, tsd = obs > 0 ? `${number(obs)} bp TSD${fp.tsd_seq ? ` (${fp.tsd_seq})` : ""}` : "", len = c.contig?.length || 0, { left: l, right: r } = c.rEnds, tp = termLbl(fp?.terminal);
      const note = !bon && fp?.termini_ok == null ? (obs < 0 ? `${number(-obs)} bp host deletion at join` : obs === 0 ? "Blunt join (0 bp gap)" : "") : "", ps = j => (j?.donor != null ? `${number(j.donor)}${len ? `/${number(len)}` : ""}` : "");
      if (fp?.termini_ok === false) {
        const one = fp.left_at_end != null && fp.right_at_end != null && fp.left_at_end !== fp.right_at_end, oL = fp.left_at_end, oJ = oL ? l : r, bJ = oL ? r : l;
        const cs = one ? (ps(bJ) ? `${ps(bJ)}, ` : "") : (len && (l || r) ? `${[l && `L ${number(l.donor)}`, r && `R ${number(r.donor)}`].filter(Boolean).join(", ")}/${number(len)} bp; ` : "");
        const tx = `${one ? `${oL ? "R" : "L"} break` : "Internal break"} inside element body (${cs}not at ${tp})${fp.vector_risk ? " — plasmid/vector shearing risk" : ""}`;
        a.push(fp.vector_risk ? B(tx) : tx);
        if (one) f.push(`${oL ? "L" : "R"} at ${termLbl(fp.terminal, oJ?.donor, len)}${ps(oJ) ? ` (${ps(oJ)})` : ""}${tsd ? `; ${tsd}` : ""}`);
        else if (tsd && fp.tsd_match) f.push(`${tsd} (expected ${expBp(fp.expected_tsd)} bp)`);
      }
      if (fp?.verdict === "canonical_vector") f.push(`Canonical vector-end join (plasmid/vector risk): outer ${tp}s${tsd ? ` + ${tsd}` : ""}`);
      else if (/^canonical_/.test(fp?.verdict ?? "")) f.push(`Canonical transposition: outer ${tp}s${tsd ? ` + ${tsd}` : ""}`);
      else if (fp?.termini_ok) { const j = fp.left_at_end && !fp.right_at_end ? l : fp.right_at_end && !fp.left_at_end ? r : null; f.push(`Join matches ${j ? termLbl(fp.terminal, j.donor, len) : tp}${ps(j) ? ` (${ps(j)})` : ""}${tsd ? `; ${tsd}` : ""}`); }
      else if (bon && v.point?.donor != null) f.push(`Join at outer LTR end (base ${number(v.point.donor)})`);
      else if (tsd && fp?.termini_ok !== false) f.push(tsd);
      return evOut(f, a, note);
    },
  },
];
const FACTOR_CODES = new Set(EVIDENCE_FACTORS.flatMap(f => f.codes));

function evidenceBalance(transfer) {
  const v = transfer.v, detail = v.detail, codes = new Set(v.flagCodes);
  const stateMap = new Map(activeChecks().map((ch, i) => [ch.key, v.checks.states[i]]));
  const res = v.checks.resolved, rEnds = res ? resolvedEndsOf(v.joins, v.point) : { left: null, right: null, count: 0 };
  const twoEnds = rEnds.count === 2, gap = twoEnds ? Math.abs(rEnds.right.recipient - rEnds.left.recipient) : null;
  const seen = detail.pairs, dClip = Boolean(!res && seen && seen.hParts >= 3 && seen.dClip >= 0.5 * seen.hParts);
  const ctx = { has: code => codes.has(code), state: key => stateMap.get(key) ?? "na", res, twoEnds, rEnds, gap, seen, dClip, contig: CONTIG.get(v.donor), studies: studyCountOf(transfer) };
  const rows = [];
  for (const fac of EVIDENCE_FACTORS) {
    const out = fac.eval(transfer, v, ctx);
    if (out) rows.push({ id: fac.id, label: fac.label, ...out });
  }
  const extras = v.flags.filter(flag => flag.code !== "held" && !FACTOR_CODES.has(flag.code));
  if (extras.length) rows.push({ id: "other", label: "Other cautions", ...evOut([], extras.map(f => f.text)) });
  const againstItems = rows.flatMap(r => r.against.map(it => ({ ...it, label: r.label }))).sort((a, b) => b.block - a.block);
  const forCount = rows.filter(r => r.forText).length, againstCount = rows.filter(r => r.againstText).length, neutralCount = rows.filter(r => !r.forText && !r.againstText && r.note).length, blocking = rows.some(r => r.block);
  const tension = v.tier >= 1 && v.tier <= 2 && (blocking || v.checks.failed >= 2)
    ? `Engine tier is ${tierInfo(v.tier).label}, but ${number(v.checks.failed)} of ${number(v.checks.applicable)} checks fail${dClip ? " and most human mates are double-clipped" : ""} — review the evidence against before treating this as real.`
    : v.held ? heldText(v) : "";
  return { rows, againstItems, forCount, againstCount, neutralCount, blocking, doubleClipped: dClip, tension };
}
