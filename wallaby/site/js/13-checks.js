// 13-checks: how far each insertion can be trusted, as a short checklist that anyone can follow with the numbers of the insertion, and the order that follows from it.
//
// The engine's evidence level (confirmed, probable, possible, weak) stays as it is and is shown everywhere. It counts the fragments at the best join, whether a pair
// spans it and whether both ends were found; it does not look at how far each read reaches into the donor, whether the pairs are one stretch of a repeat, or which
// place it is. These checks do, each on numbers that the insertion page shows. A check that cannot apply to an insertion (the gap between two ends, when only one was
// found; or one that the results do not hold the data for) is left out of its count; the page opens with the insertions whose reads are kept, a join read through
// before pairs alone, and the fewest failed checks, and the engine's level, then the fragments, decide between equals.
// Nothing here changes a finding or a level: a failed check is a caution beside the evidence (a chip, a filter, a column), never a different level.

const REACH_MIN = 35, SPLIT_MIN = 2, SPLIT_SHARE = 0.1, PAIRS_MIN = 2, PAIRS_ONLY_MIN = 3, PAIRS_ONLY_BASES = 35, HOMOLOGY_MAX = 10, GAP_MAX = 25, REPEAT_SAMPLES = 5;
const MITOCHONDRIAL = /^(chr)?(m|mt)$/i;

// The checks in the order they are shown; each says what it asks in a plain sentence
const CHECKS = [
  { key: "joined", label: "The two genomes meet at one exact base, read through by 2 or more split fragments" },
  { key: "reach", label: "Reads reach 35 or more bases into both genomes at the join" },
  { key: "share", label: "1 in 10 or more of its fragments is a split read" },
  { key: "pairs", label: "2 or more distinct read pairs span it (and, with no join read through, 3 or more that fit only here, in 3 or more places on the host and on 35 or more bases of the donor)" },
  { key: "homology", label: "The bases that both genomes share at the join are 10 or fewer" },
  { key: "gap", label: "The two ends lie 25 bases or fewer apart on the host" },
  { key: "chance", label: "Chance does not explain the fragments" },
  { key: "clean", label: "Not a place or a donor that is known to mislead" },
];
const BONUS = { key: "ltr", label: "The join is at the end of an LTR of the donor, where a retrovirus joins" };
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
const CHECK_WORDS = { short_donor_overhang: "short overhang on the donor", short_host_overhang: "short overhang on the host", few_split_reads: "few split reads", pairs_one_stretch: "pairs on one short stretch", recurs_like_repeat: "recurs like a repeat", mitochondrial: "mitochondrial DNA", other_species: "another species' element", long_homology: "long shared bases at the join", wide_gap: "ends far apart" };

// Where on the donor the host meets an LTR: the outer end of each LTR of the donor's own annotation
const ltrEnds = contig => (contig?.genes ?? []).filter(gene => gene.kind === "LTR").map(gene => (gene.start <= 1 ? gene.end : gene.end >= (contig.length || Infinity) ? gene.start : null)).filter(end => end != null);

// What the stored reads of an insertion say of its pairs: how many are distinct, where on the donor their donor-side mates lie, and in how many places on the host
function pairEvidence(loci) {
  const seen = new Set(), places = new Set(), bases = [];
  let stored = 0;
  for (const locus of loci) {
    for (const [, , human, donor, flags = 2] of locus.detail ?? []) {
      stored++;
      if (!(flags & 2) || (flags & 1) || !human.length || !donor.length) continue; // a pair that matches both genomes, fits only here and is no split read
      const key = `${human.map(part => part.join(",")).sort()}|${donor.map(part => part.join(",")).sort()}`;
      if (seen.has(key)) continue;
      seen.add(key);
      places.add(`${locus.chr}:${human[0][0]}:${human[0][4]}`);
      for (const part of donor) bases.push([part[0], part[1]]);
    }
  }
  bases.sort((a, b) => a[0] - b[0]);
  let covered = 0, end = -Infinity;
  for (const [first, last] of bases) { if (last > end) { covered += last - Math.max(first - 1, end); end = last; } }
  return { distinct: seen.size, places: places.size, covered, stored };
}

// The checklist of one insertion. `v` is what prepare() has worked out so far. Without `words` it is the light form that every insertion has at once (the state of
// each check, the codes of the cautions, the counts); with them (`v.detail`, made when an insertion is looked at) it also has each check's sentence and numbers in words.
const NONE = Object.freeze([]);
// A share of the fragments in per cent with a decimal, and a second one where the rounding would put a failed share on the line (9.96% must not read 10% beside a no)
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
  // 1. the join read through, by enough fragments
  const ends = resolved && both ? endsOf(v.joins, point) : { left: point, right: null };
  const resolvedEnds = [ends.left, ends.right].filter(end => end && end.donor != null && (end.split ?? 0) > 0);
  put("joined", resolvedEnds.length && resolvedEnds.every(end => end.split >= SPLIT_MIN) ? "pass" : "fail", () => (resolved ? plural(point.split, "split fragment") : "no split read at the best join"));
  // 2. how far the reads reach into each genome
  const reach = resolved ? point.reach : null, shortest = reach ? Math.min(...reach) : null;
  put("reach", !resolved || !reach ? "na" : shortest >= REACH_MIN ? "pass" : "fail", () => (reach ? `${number(reach[0])} and ${number(reach[1])} bases` : resolved ? "not known: these results do not keep it" : ""));
  if (reach && !v.engineCodes.includes("short_overhang")) { // the engine says it only when few pairs span the join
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
  put("pairs", !resolved && !seen ? "na" : pairsOk ? "pass" : "fail", pairsNote);
  // 4. the bases that both genomes share at the join, and the gap between the two ends
  const homology = resolved && point.microhomology != null ? Math.abs(point.microhomology) : null;
  put("homology", !resolved || homology == null ? "na" : homology <= HOMOLOGY_MAX ? "pass" : "fail", () => (homology == null ? "" : plural(homology, "base")));
  if (homology != null && homology > HOMOLOGY_MAX) caution("long_homology", { n: homology });
  const gap = both && ends.left && ends.right ? Math.abs(ends.right.recipient - ends.left.recipient) : null;
  put("gap", gap == null ? "na" : gap <= GAP_MAX ? "pass" : "fail", () => (gap == null ? "only one end was found" : plural(gap, "base")));
  if (gap != null && gap > GAP_MAX) caution("wide_gap", { n: gap });
  // 5. chance
  put("chance", v.significant ? "pass" : "fail", () => (transfer.chance ? tidyChance(transfer.chance) : v.significant ? "" : "within what chance gives"));
  // 6. places and donors that are known to mislead, and a repeat's way of showing in many samples at the same place
  const why = [];
  if (MITOCHONDRIAL.test(transfer.chr)) { why.push("on the mitochondrial genome"); caution("mitochondrial"); }
  if (contig?.kind === "transposon" && String(contig.info?.["Tool in human cells"]).toLowerCase() !== "true") { why.push(`an element of ${contig.info?.Organism ?? "another species"}`); caution("other_species"); }
  if (v.engineCodes.includes("low_uniqueness")) why.push("most reads fit other places too");
  put("clean", why.length ? "fail" : "pass", () => why.join("; "));
  if (!resolved && v.nsamples >= REPEAT_SAMPLES) caution("recurs_like_repeat", { n: v.nsamples });
  // the bonus: a retrovirus joins at the end of its LTR
  const bonus = resolved && ltrEnds(contig).some(end => Math.abs(point.donor - end) <= 5);
  const count = state => states.filter(each => each === state).length;
  const light = { states, passed: count("pass"), failed: count("fail"), applicable: states.length - count("na"), bonus, resolved, reads: stored, codes: cautions.length ? cautions.map(flag => flag.code) : NONE,
    fingerprint: states.map(state => ({ pass: "+", fail: "-", na: "." }[state])).join("") + (bonus ? "*" : "") };
  return words ? { ...light, rows, cautions, pairs: seen, bonusRow: bonus ? { ...BONUS, state: "pass", value: `base ${number(point.donor)}` } : null } : light;
}

// The default order: reads kept first (an insertion whose reads are not in the file is never above one whose are), a join read through before pairs alone (a call
// with no join is not above one with a join, whatever it fails, since it has fewer checks that can fail), the fewest failed checks, then the engine's own level, then a
// retrovirus that joins at the end of its LTR, then the fragments, then the engine's rank
const byChecks = (a, b) => (Number(b.v.checks.reads) - Number(a.v.checks.reads)) || (Number(b.v.checks.resolved) - Number(a.v.checks.resolved)) || (a.v.checks.failed - b.v.checks.failed) || (a.v.tier - b.v.tier)
  || (Number(b.v.checks.bonus) - Number(a.v.checks.bonus)) || (b.v.fragments - a.v.fragments) || (a.v.rank - b.v.rank);
const byEngine = (a, b) => a.v.rank - b.v.rank || a.v.index - b.v.index;
