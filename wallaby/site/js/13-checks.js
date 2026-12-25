// 13-checks: how far each insertion can be trusted, as a short checklist that anyone can follow with the numbers of the insertion, and the order that follows from it.
//
// The engine's evidence level (confirmed, probable, possible, weak) stays as it is and is shown everywhere. It counts the fragments at the best join, whether a pair
// spans it and whether both ends were found; it does not look at how far each read reaches into the donor, whether the pairs are one stretch of a repeat, or which
// place it is. These checks do, each on numbers that the insertion page shows. A check that cannot apply to an insertion (the gap between two ends, when only one was
// found; or one that the results do not hold the data for) is left out of its count; the page opens with the insertions whose reads are kept, a join read through
// before pairs alone, and the fewest failed checks, and the engine's level, then the fragments, decide between equals.
// Nothing here changes a finding or a level: a failed check is a caution beside the evidence (a chip, a filter, a column), never a different level.
//
// Since 2026-12-25 the engine's first two tiers prove themselves (wallaby/rank.py): a join must be read through on its own (short_overhang), the pairs must be shown to count
// (short_mates) and a sample that shows the place must hold the donor (donor_absent); a call that a check lowered to Possible says what it was (held). The page does not
// undo that: the engine's cautions make the checks of the same thing fail beside the page's own numbers (the worse verdict wins, and the panel says which of the two failed),
// the donor check is a check of its own, a held call is told by a caution of its own and comes after the calls that fail as many checks and are not held.

const REACH_MIN = 35, SPLIT_MIN = 2, SPLIT_SHARE = 0.1, PAIRS_MIN = 2, PAIRS_ONLY_MIN = 3, PAIRS_ONLY_BASES = 35, HOMOLOGY_MAX = 10, GAP_MAX = 25, REPEAT_SAMPLES = 5;
const MITOCHONDRIAL = /^(chr)?(m|mt)$/i;

// The checks in the order they are shown; each says what it asks in a plain sentence. The last is the engine's own and exists only for results that were made with its new tier rule.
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
const BONUS = { key: "ltr", label: "The join is at the end of an LTR of the donor, where a retrovirus joins" };

// Whether the engine that made the results made its first two tiers prove themselves. Its legend of the tiers says so (the rule asks about the donor in every sample), and so does any call
// that carries what only that engine writes (`held`, `counted_pairs`). Results of an older engine have neither; for them the engine's checks are not known, which is not the same as passed.
const NEW_TIER_RULE = /fragments of the donor here/;
let PROVEN_BY_ENGINE = false;
const engineProves = doc => (Array.isArray(doc.meta?.tiers) && doc.meta.tiers.some(each => NEW_TIER_RULE.test(each?.rule ?? ""))) || (Array.isArray(doc.transfers) && doc.transfers.some(transfer => transfer?.held != null || transfer?.counted_pairs != null));
// The checks that this document has: all of them, or those that an older engine's results can answer
const activeChecks = () => (PROVEN_BY_ENGINE ? CHECKS : CHECKS.filter(check => !ENGINE_ONLY.has(check.key)));
// What the engine's cautions of the new tier rule say when a call is told to be held back: the causes, in the order of the checks
const HELD_CAUSES = [
  ["short_overhang", "the join is not read through on its own (no read runs 35 or more bases into each genome, with 30 or more of them bases that only that genome explains)"],
  ["short_mates", "too few of its read pairs can be shown to count"],
  ["donor_absent", "a sample that shows the place has too few reads of the donor"],
  ["lab_vector", "it matches a lab vector or plasmid-backbone decoy"],
  ["negative_control", "it matches a non-human negative-control element"],
  ["mitochondrial", "it lies on the mitochondrial genome"],
  ["unplaced_contig", "it lies on an unplaced, alternate, or decoy scaffold"],
  ["low_uniqueness", "fewer than half of its fragments place uniquely"],
  ["known_human_te_site", "it lies inside a known human reference transposon"],
  ["masked_patch", "reads span only a short host segment enclosed by donor matches with no flanking host pairs"],
];
const heldText = v => {
  const causes = HELD_CAUSES.filter(([code]) => v.engineCodes.includes(code)).map(([, text]) => text);
  return `Held back: the engine's earlier rule would have called this ${tierWord(v.held)}, and its checks lowered it to ${tierWord(3)}${causes.length ? `, because ${causes.join("; ")}` : ""}. Its reads are kept.`;
};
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
const CHECK_WORDS = { short_donor_overhang: "short overhang on the donor", short_host_overhang: "short overhang on the host", few_split_reads: "few split reads", pairs_one_stretch: "pairs on one short stretch", recurs_like_repeat: "recurs like a repeat", mitochondrial: "mitochondrial DNA", other_species: "another species' element", long_homology: "long shared bases at the join", wide_gap: "ends far apart",
  held: "held back" }; // held: the engine's checks lowered a call that its earlier rule made confirmed or probable (heldText)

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
  const said = code => (v.transfer.flags ?? []).find(flag => flag.code === code)?.text ?? ""; // what the engine's own caution says, in its words
  if (v.held) cautions.push(words ? { code: "held", text: heldText(v) } : { code: "held" }); // first, so that it is the first thing said of the call
  // 1. the join read through, by enough fragments
  const ends = resolved && both ? endsOf(v.joins, point) : { left: point, right: null };
  const resolvedEnds = [ends.left, ends.right].filter(end => end && end.donor != null && (end.split ?? 0) > 0);
  put("joined", resolvedEnds.length && resolvedEnds.every(end => end.split >= SPLIT_MIN) ? "pass" : "fail", () => (resolved ? plural(point.split, "split fragment") : "no split read at the best join"));
  // 2. how far the reads reach into each genome: by the page's numbers, and by the engine's own check (short_overhang: no read runs 35 or more bases into each genome, with 30 or more
  // of them bases that only that genome explains). The worse verdict wins, and the words say which of the two failed.
  const reach = resolved ? point.reach : null, shortest = reach ? Math.min(...reach) : null, shortByNumbers = Boolean(reach) && shortest < REACH_MIN, shortByEngine = resolved && v.engineCodes.includes("short_overhang");
  put("reach", shortByNumbers || shortByEngine ? "fail" : !resolved || !reach ? "na" : "pass", () => {
    const numbers = reach ? `${number(reach[0])} and ${number(reach[1])} bases` : resolved ? "not known: these results do not keep it" : "";
    if (!shortByEngine) return numbers;
    return `${numbers}. ${shortByNumbers ? "The page's numbers fail (35 are needed on each side), and so does the engine's check" : reach ? "The page's numbers pass, but the engine's check fails" : "The engine's check fails"}: ${said("short_overhang")}`;
  });
  if (reach && !shortByEngine) { // where the engine says short_overhang (since 2026-12-25 of every join that is not read through on its own, before of one with hardly a pair across it), its own caution says it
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
    const counts = v.counted != null ? `${v.counted ? `only ${number(v.counted)}` : "none"} of the ${plural(v.hybrid, "pair")} that it found can be shown to count (a pair counts when its stored reads show a human mate of 30 or more bases at this place; copies of one molecule count once)` : said("short_mates");
    return `${pairsNote()}. ${unknown ? "The page cannot check this, but the engine's check fails" : pairsOk ? "The page's numbers pass, but the engine's check fails" : "The page's numbers fail, and so does the engine's check"}: ${counts}`;
  });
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
  if (MITOCHONDRIAL.test(transfer.chr) || v.engineCodes.includes("mitochondrial")) { why.push("on the mitochondrial genome"); if (!v.engineCodes.includes("mitochondrial")) caution("mitochondrial"); }
  if (v.engineCodes.includes("unplaced_contig")) why.push("on an unplaced, alternate, or decoy scaffold");
  if (v.engineCodes.includes("masked_patch")) why.push("reads span only a short host segment enclosed by donor matches (masked donor patch)");
  if (contig?.kind === "vector" || v.engineCodes.includes("lab_vector")) why.push("matches a lab vector or plasmid-backbone decoy");
  if (contig?.kind === "control" || v.engineCodes.includes("negative_control")) why.push("matches a negative-control element (non-human eukaryote)");
  if (v.engineCodes.includes("known_human_te_site")) why.push("overlaps or lies near a known human reference transposon");
  if (v.engineCodes.includes("organism_background")) why.push("bulk DNA from the donor organism was detected in the sample");
  if (contig?.kind === "transposon" && String(contig.info?.["Tool in human cells"]).toLowerCase() !== "true") { why.push(`an element of ${contig.info?.Organism ?? "another species"}`); caution("other_species"); }
  if (v.engineCodes.includes("low_uniqueness")) why.push("most reads fit other places too");
  put("clean", why.length ? "fail" : "pass", () => why.join("; "));
  if (!resolved && v.nsamples >= REPEAT_SAMPLES) caution("recurs_like_repeat", { n: v.nsamples });
  // 7. the engine's check that the donor is in every sample that shows the place (donor_absent). The engine says it only of a call that it lowered, so a call that is neither confirmed, probable
  // nor held back has not been told either way: that is not known, and it is left out of the count. Results made before the engine's new tier rule have no such check at all (ENGINE_ONLY).
  if (PROVEN_BY_ENGINE) {
    const absent = v.engineCodes.includes("donor_absent"), judged = (v.tier >= 1 && v.tier <= 2) || v.held > 0;
    put("donor", absent ? "fail" : judged ? "pass" : "na", () => (absent ? said("donor_absent") : judged ? "no sample that shows the place has more than twice as many fragments of the donor as reads that match it (a sample with fewer than 3 such fragments is not judged)"
      : "not known: the engine tells this only of a call that it lowered and of one that passed it"));
  }
  // the bonus: a retrovirus joins at the end of its LTR
  const bonus = resolved && ltrEnds(contig).some(end => Math.abs(point.donor - end) <= 5);
  const count = state => states.filter(each => each === state).length;
  const light = { states, passed: count("pass"), failed: count("fail"), applicable: states.length - count("na"), bonus, resolved, reads: stored, codes: cautions.length ? cautions.map(flag => flag.code) : NONE,
    fingerprint: states.map(state => ({ pass: "+", fail: "-", na: "." }[state])).join("") + (bonus ? "*" : "") };
  return words ? { ...light, rows, cautions, pairs: seen, bonusRow: bonus ? { ...BONUS, state: "pass", value: `base ${number(point.donor)}` } : null } : light;
}

// The default order: reads kept first (an insertion whose reads are not in the file is never above one whose are), a join read through before pairs alone (a call
// with no join is not above one with a join, whatever it fails, since it has fewer checks that can fail), the fewest failed checks, then a call that the engine's checks
// lowered (held back) after one that they did not (among calls that fail as many checks, whatever their level), then the engine's own level, then a retrovirus that joins
// at the end of its LTR, then the fragments, then the engine's rank. Results with no held call are ordered as they were before the engine could say it.
const byChecks = (a, b) => (Number(b.v.checks.reads) - Number(a.v.checks.reads)) || (Number(b.v.checks.resolved) - Number(a.v.checks.resolved)) || (a.v.checks.failed - b.v.checks.failed) || (Number(a.v.held > 0) - Number(b.v.held > 0))
  || (a.v.tier - b.v.tier) || (Number(b.v.checks.bonus) - Number(a.v.checks.bonus)) || (b.v.fragments - a.v.fragments) || (a.v.rank - b.v.rank);
const byEngine = (a, b) => a.v.rank - b.v.rank || a.v.index - b.v.index;
