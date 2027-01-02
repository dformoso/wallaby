// Checks parts of the page's code that no document test reaches: the reads graph's rules (35-reads.js: copies, weak evidence, the read that crosses a join, the words of the
// pop-up, why a donor match is not drawn to scale, the order in which a long list of rows is cut, the column of the x N badges), the checklist's order and the share of split
// reads (13-checks.js), and the live page's poll (app.js) against a pretend server.
//
//   node tools/page-units.mjs [root of the repository]        prints what failed and exits 1 if anything did (tests/test_page_units.py runs it)
//
// The page's modules are run in a context that has no document; nothing is drawn.
import { readFileSync } from "node:fs";
import vm from "node:vm";
import assert from "node:assert/strict";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const root = process.argv[2] ?? join(dirname(fileURLToPath(import.meta.url)), "..");
const files = ["00-core", "05-pack", "10-model", "11-filter", "13-checks", "35-reads"].map(name => readFileSync(join(root, "wallaby/site/js", `${name}.js`), "utf8"));
const element = () => new Proxy(function () {}, { get: (_, key) => (key === "style" ? {} : key === Symbol.toPrimitive ? () => "" : element()), apply: () => element(), set: () => true });
const context = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, requestAnimationFrame: run => run(), getComputedStyle: () => ({}), matchMedia: () => ({ matches: false, addEventListener() {} }),
  document: { querySelector: () => null, getElementById: () => null, createElement: element, body: element(), documentElement: element(), addEventListener() {} }, window: {}, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {} };
context.globalThis = context;
vm.createContext(context);
vm.runInContext(`${files.join("\n")}
RECIP = { name: "hg38", chromosomes: [] }; DONOR = { name: "KSHV", length: 130000, genes: [] };
globalThis.__api = { mergeCopies, weakness, crossOf, readsFrom, shareText, byChecks, SHORT, GROUPS, frameOf, tsdOf, placePair, planRows, strengthOf, layoutOf, groupedRows, copiesColumn, badgeWidth, badgeShape, rowHeight, overrun, pastWords, overhangOf, byOverhang, FIRST_ROWS, LOOSE, REACH,
  adopt, get TRANSFERS() { return TRANSFERS; }, get CONTIGS() { return CONTIGS; }, get LOCI() { return LOCI; }, get SCREEN() { return SCREEN; }, get SAMPLES() { return SAMPLES; }, select, count, filterFrom, conditions, cautionWord, insertionsCsv, CHECKS, activeChecks, EVIDENCE_FACTORS, FACTOR_CODES, evidenceBalance, get PROVEN() { return PROVEN_BY_ENGINE; },
  parseAgeYears, sampleAgeYears, ageMatches, AGE_GROUPS,
  SAMPLE_GROUPS, classifySampleGroup, cleanGroupFilter, sampleGroupMatches, sampleGroupLabel, sampleGroupTag, sampleDepthX, formatDepthX, cleanKindFilter, kindMatches, cleanAgeFilter, ageFilterLabel };`, context, { filename: "page.js" });
const api = context.__api;

const failures = [];
// the page runs in another realm, so its arrays are not the same objects as ours: compare what they say
const same = (actual, expected, message) => assert.equal(JSON.stringify(actual), JSON.stringify(expected), message);
const check = (name, run) => { try { run(); } catch (error) { failures.push(`${name}: ${error.message}`); } };
const checkLater = async (name, run) => { try { await run(); } catch (error) { failures.push(`${name}: ${error.message}`); } };

// ---------- the share of split reads ----------
check("a share just under 10% is not written 10%", () => {
  assert.equal(api.shareText(0.0996), "9.96%");
  assert.equal(api.shareText(2460 / 25746), "9.6%"); // #6770 of the real run: 9.55%, which fails the 10% line
  assert.equal(api.shareText(0.1), "10%");
  assert.equal(api.shareText(0), "0%");
  assert.equal(api.shareText(0.5536), "55.4%");
});

// ---------- identical copies ----------
const plain = (name, key) => ({ name, key, group: "hybrid", sure: true, human: [[1, 2, 0, 0, "+"]], donor: [[5, 6, 0, 0, "+"]] });
check("only pairs with one key are merged, and a row that was opened or the address's choice keeps them apart", () => {
  const pairs = [plain("a", "k1"), plain("b", "k1"), plain("c", "k2")];
  same(api.mergeCopies(pairs).map(item => item.n), [2, 1]);
  assert.equal(api.mergeCopies(pairs, { every: true }).length, 3);
  same(api.mergeCopies(pairs, { spread: new Set(["k1"]) }).map(item => item.n), [1, 1, 1]);
});

// ---------- the read that runs from one genome into the other ----------
// One human match (56 bases from the start of a read of 150), then donor matches: [start, end, bases cut off before, bases cut off after, strand]
const human = [1000, 1055, 0, 94, "+"], onDonor = (start, end, before, after) => [start, end, before, after, "+"];
const place = (donor, flags = 3) => ({ chr: "chr1", start: 900, stop: 1100, sample: "S1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [], detail: [[0, "S1.7", [human], donor, flags]] });
check("a crossing read whose matches fit together in one way names its lengths", () => {
  const reads = api.readsFrom([place([onDonor(500, 593, 56, 0)])], { donor: "KSHV" }), { cross } = reads.pairs[0];
  assert.equal(reads.pairs[0].group, "chimeric");
  same(cross.reach, [56, 94]);
  assert.equal(cross.unclear, false);
});
check("where they fit together in more than one way, the page does not guess: no lengths, and weak if any way is short", () => {
  const reads = api.readsFrom([place([onDonor(500, 593, 56, 0), onDonor(700, 720, 56, 74)])], { donor: "KSHV" }), pair = reads.pairs[0];
  assert.equal(pair.cross.unclear, true);
  assert.equal(pair.cross.least, 21);
  assert.match(api.weakness(pair, api.frameOf(reads)), /do not say which two matches.*only 21 bases/);
});
check("a crossing read is weak when a side of the join reaches under 35 bases, and the words say which", () => {
  const reads = api.readsFrom([place([onDonor(500, 523, 56, 71)])], { donor: "KSHV" }), pair = reads.pairs[0];
  same(pair.cross.reach, [56, 24]);
  assert.equal(api.weakness(pair, api.frameOf(reads)), "only 24 bases of the read reach into the donor at the join");
});
check("a pair that does not fit only here is weak whatever its matches", () => {
  const reads = api.readsFrom([place([onDonor(500, 593, 56, 0)], 1)], { donor: "KSHV" });
  assert.equal(api.weakness(reads.pairs[0], api.frameOf(reads)), "it fits other places too");
});

// ---------- short match on non-crossing pair ----------
check("a short match of a pair that is no read across a join is a donor match of so many bases", () => {
  const reads_ = api.readsFrom([{ ...place([]), detail: [[0, "S1.8", [[1000, 1149, 0, 0, "+"]], [onDonor(4303, 4336, 0, 0)], 2]] }], { donor: "KSHV" });
  assert.equal(api.weakness(reads_.pairs[0], api.frameOf(reads_)), "a donor match of only 34 bases");
});

// ---------- a donor match that is not drawn to scale: why ----------
// Places as seen from the two ends of an insertion that the engine read through. Like #1242 of the real run: human 211,274,647 meets HIV-1 base 8630 at the left, HIV-1 base 181 meets
// human 211,274,643 at the right; the donor reads forward, so from the right end the insertion lies at lower bases of the donor.
const joinOf = (flank, recipient, donor) => ({ flank, recipient, donor, orientation: "+", fragments: 20, split: 20, clipped: 0, reach: [60, 60] });
const sceneOf = (detail, joins, extra = {}) => {
  const locus = { chr: "chr1", start: 900, stop: 1200, sample: "S1", pairs: detail.length, fragments: detail.length, split: 0, discordant: detail.length, shared: 0, breakpoints: joins, detail, ...extra };
  const reads = api.readsFrom([locus], { best: joins[0], donor: "HIV-1" });
  return { reads, frame: api.frameOf(reads) };
};
const ends1242 = [joinOf("L", 1054, 8630), joinOf("R", 1050, 181)];
const hybridAt = (name, donorMatch, human = [700, 849, 0, 0, "+"]) => [0, name, [human], [donorMatch], 2];
const wordsOf = (donorMatch, joins = ends1242) => { const { reads, frame } = sceneOf([hybridAt("S1.1", donorMatch)], joins); return api.weakness(reads.pairs[0], frame); };
check("a donor match that covers the join but runs past the end of the insertion says so, and by how many bases (the last weak row of #1242)", () => {
  assert.equal(wordsOf([68, 217, 0, 0, "-"]), "a match of the pair on the donor overlaps the join but reaches 36 bases past the end of the insertion (up to 35 are allowed)");
});
check("35 bases over the join are allowed, 36 are not", () => {
  assert.equal(wordsOf([68, 216, 0, 0, "-"]), "", "a match that runs 35 bases over the join fits");
  assert.match(wordsOf([68, 217, 0, 0, "-"]), /reaches 36 bases past/);
});
check("a donor match away from the join says it does not lie next to it", () => {
  assert.equal(wordsOf([244, 331, 0, 0, "+"]), "a match of the pair on the donor does not lie next to the join"); // wholly past the join, 62 bases from it
  assert.equal(wordsOf([1500, 1649, 0, 0, "+"], [joinOf("L", 1054, 100), joinOf("R", 1050, 3000)]), "a match of the pair on the donor does not lie next to the join"); // 1,351 bases into a long insertion
});
check("a donor match that starts just past the join lies next to it, and reaches past the end of the insertion", () => {
  assert.equal(wordsOf([186, 335, 0, 0, "+"]), "a match of the pair on the donor lies next to the join but reaches 154 bases past the end of the insertion");
});
check("where both ends are read through and the insertion is short, a match can run past its other end too", () => {
  const joins = [joinOf("L", 1054, 500), joinOf("R", 1050, 700)]; // 201 bases between the ends
  assert.equal(sceneOf([hybridAt("S1.1", [450, 749, 0, 0, "+"])], joins).frame.whole, 201);
  assert.equal(wordsOf([450, 749, 0, 0, "+"], joins), "a match of the pair on the donor overlaps the join but reaches 50 bases past the end of the insertion (up to 35 are allowed)");
  assert.equal(wordsOf([510, 749, 0, 0, "+"], joins), "a match of the pair on the donor lies next to the join but reaches 49 bases past the end of the insertion");
});
check("the key to the graph is told which kinds of donor matches are not to scale", () => {
  const rows = [hybridAt("S1.1", [68, 217, 0, 0, "-"]), hybridAt("S1.2", [244, 331, 0, 0, "+"], [720, 869, 0, 0, "+"])];
  const { reads, frame } = sceneOf(rows, ends1242), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  const both = api.layoutOf(items, frame, 800), past = api.layoutOf(items.slice(0, 1), frame, 800), away = api.layoutOf(items.slice(1), frame, 800), none = api.layoutOf([], frame, 800);
  same([both.farPast, both.farAway], [true, true]);
  same([past.farPast, past.farAway], [true, false]);
  same([away.farPast, away.farAway], [false, true]);
  same([none.farPast, none.farAway], [false, false]);
});

// ---------- the cut of a long list: ordered first, cut after ----------
// A place whose file lists the rows in no order of strength: chimeric reads whose donor overhang is 36 to 95 bases (each once, shuffled), hybrid pairs whose donor mate is 40 to 84 bases, then the
// weak ones: chimeric reads with an overhang of 20 to 34 and pairs that fit other places too, whose donor mate is 30 to 79. One left join at donor base 500.
const crossingAt = (name, over, i) => [0, name, [[1000, 1044, 0, 105, "+"]], [[500 + i, 500 + i + over - 1, 45, 105 - over, "+"]], 3];
const pairAt = (name, i, length, flags) => [0, name, [[700 + 2 * i, 849 + 2 * i, 0, 0, "+"]], [[520 + 3 * i, 520 + 3 * i + length - 1, 0, 0, "+"]], flags];
const longPlace = ({ chimeric = 60, hybrid = 45 } = {}) => {
  const detail = [];
  for (let i = 0; i < chimeric; i++) detail.push(crossingAt(`S1.c${i}`, 36 + (i * 7) % chimeric, i));
  for (let i = 0; i < hybrid; i++) detail.push(pairAt(`S1.h${i}`, i, 40 + (i * 11) % 45, 2));
  for (let i = 0; i < 30; i++) detail.push(crossingAt(`S1.w${i}`, 20 + (i * 7) % 15, 100 + i));
  for (let i = 0; i < 50; i++) detail.push(pairAt(`S1.u${i}`, 100 + i, 30 + (i * 13) % 50, 0));
  const { reads, frame } = sceneOf(detail, [joinOf("L", 1044, 500)]), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  return { reads, frame, items };
};
const reachOf = pair => (pair.cross ? Math.min(...pair.cross.reach) : Math.min(...pair.human.map(part => part[1] - part[0] + 1), ...pair.donor.map(part => part[1] - part[0] + 1))); // the weaker side of a row
const overhang = pair => pair.cross.reach[1], matchOf = pair => pair.donor[0][1] - pair.donor[0][0] + 1; // the donor bases of a chimeric read's overhang or of a pair's donor mate
check("the scene is what the tests below take it for", () => {
  const { items } = longPlace();
  assert.equal(items.length, 60 + 45 + 30 + 50);
  assert.equal(items.filter(item => !item.weak).length, 105, "the strong rows");
  assert.ok(items.filter(item => item.group === "chimeric" && item.weak).every(item => /^only \d+ bases of the read reach into the donor at the join$/.test(item.weak)));
  assert.ok(items.filter(item => item.group === "hybrid" && item.weak).every(item => item.weak === "it fits other places too"));
});
check("a long list is ordered before it is cut and guarantees preview rows for every present strong section", () => {
  const { items } = longPlace(), plan = api.planRows(items, { open: false });
  assert.equal(plan.pairs.length, api.FIRST_ROWS);
  const chim = plan.pairs.filter(pair => pair.group === "chimeric"), hyb = plan.pairs.filter(pair => pair.group === "hybrid");
  assert.equal(chim.length, 32, "32 chimeric rows when 2 strong sections share 40 slots");
  assert.equal(hyb.length, 8, "8 hybrid preview rows stay visible from the start");
  same(chim.map(overhang), Array.from({ length: 32 }, (_, at) => 95 - at), "chimeric: 95 down to 64, none missing");
  same(hyb.map(matchOf), Array.from({ length: 8 }, (_, at) => 84 - at), "hybrid: 84 down to 77, none missing");
  assert.ok(plan.ranked.filter(pair => !plan.pairs.includes(pair)).every(pair => pair.group === "chimeric" ? overhang(pair) < 64 : matchOf(pair) < 77), "no omitted row outranks any drawn row in its own section");
  assert.equal(plan.ranked.length, 105, "a closed band is not among the rows that can be drawn");
});
check("the kinds keep their order, and in a kind that the cut runs through the strongest rows are drawn", () => {
  const { items } = longPlace({ chimeric: 25 }), plan = api.planRows(items, { open: false }), kinds = plan.pairs.map(pair => pair.group);
  same(kinds, [...Array(25).fill("chimeric"), ...Array(15).fill("hybrid")]);
  const drawn = plan.pairs.filter(pair => pair.group === "hybrid").map(matchOf), hidden = plan.ranked.filter(pair => pair.group === "hybrid" && !plan.pairs.includes(pair)).map(matchOf);
  same(drawn, Array.from({ length: 15 }, (_, at) => 84 - at), "the pairs with the longest donor mate");
  assert.equal(hidden.length, 30);
  assert.ok(Math.max(...hidden) < Math.min(...drawn), "a pair that is left out has a shorter donor mate than every pair that is drawn");
});
check("the weak band is ordered before it is cut too, by how far the weaker side of a row reaches whatever its kind, and an open band always draws its rows however many strong rows there are", () => {
  const { items } = longPlace(), plan = api.planRows(items, { open: true }), weak = plan.pairs.filter(pair => pair.weak), strong = plan.pairs.filter(pair => !pair.weak);
  assert.equal(strong.length, 40);
  assert.equal(weak.length, 40);
  assert.equal(plan.ranked.length, 105 + 80);
  // the weak chimeric reads reach 20 to 34 bases, the weak pairs 30 to 79: the 40 that reach furthest are pairs of 79 down to 40 bases, and no chimeric read is among them
  same(weak.map(pair => reachOf(pair)), Array.from({ length: 40 }, (_, at) => 79 - at), "the weak rows that reach furthest first, whatever their kind");
  assert.ok(weak.every(pair => pair.group !== "chimeric"));
  const hidden = plan.ranked.filter(pair => pair.weak && !plan.pairs.includes(pair));
  assert.equal(hidden.length, 80 - 40);
  assert.ok(Math.max(...hidden.map(reachOf)) <= 39 && hidden.filter(pair => pair.group === "chimeric").length === 30, "what is left out is the weakest: the pairs that reach 39 and under, and all the weak chimeric reads");
  const left = plan.ranked.filter(pair => !plan.pairs.includes(pair));
  assert.equal(left.length, 65 + 40, "what the foot says is not drawn yet: the strong rows and the weak ones that the cuts leave out");
  assert.equal(plan.pairs.length + left.length, plan.ranked.length, "the rows drawn and the rows not drawn add up to the rows that the button draws");
});
check("asking for every row draws them all in that order; the table lists them all, strong before weak, with the band shut", () => {
  const { items } = longPlace(), more = api.planRows(items, { open: true, more: true }), table = api.planRows(items, { table: true });
  assert.equal(more.pairs.length, 185);
  same(more.pairs.map(pair => pair.name), more.ranked.map(pair => pair.name));
  assert.equal(table.pairs.length, 185);
  same(table.ranked.slice(0, 105).map(pair => !pair.weak), Array(105).fill(true));
  same(table.ranked.slice(105).map(pair => Boolean(pair.weak)), Array(80).fill(true));
});
check("what is drawn first is the strongest: the first chimeric row of the picture has the longest overhang of all", () => {
  const { frame, items } = longPlace(), plan = api.planRows(items, { open: false }), layout = api.layoutOf(plan.pairs, frame, 1000);
  const groups = api.groupedRows({ placed: layout.placed.filter(each => !each.pair.weak) });
  assert.equal(groups[0].name, "chimeric");
  same(groups[0].rows.slice(0, 4).map(each => overhang(each.pair)), [95, 94, 93, 92]);
  assert.equal(groups[0].rows.length, 32);
  assert.equal(groups[1].name, "hybrid");
  assert.equal(groups[1].rows.length, 8);
});

// ---------- the weak band across the kinds of rows ----------
check("a weak hybrid pair with long matches is drawn before weak chimeric reads that reach under 35 bases, and a cut leaves out only the weakest rows (#10402 with the band open)", () => {
  const detail = [];
  for (let i = 0; i < 45; i++) detail.push(crossingAt(`S1.w${i}`, 20 + i % 15, i)); // weak chimeric reads: 20 to 34 bases on the donor
  detail.push(pairAt("S1.long", 3, 137, 0)); // a pair that fits other places too, with a donor mate of 137 bases
  const { reads, frame } = sceneOf(detail, [joinOf("L", 1044, 500)]), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  const plan = api.planRows(items, { open: true });
  assert.equal(items.filter(item => item.weak).length, 46);
  assert.equal(plan.pairs.length, api.FIRST_ROWS);
  assert.equal(plan.pairs[0].name, "S1.long", "the pair whose matches are 137 bases long reaches furthest of all the weak rows");
  const hidden = plan.ranked.filter(pair => !plan.pairs.includes(pair));
  assert.equal(hidden.length, 6);
  assert.ok(hidden.every(pair => reachOf(pair) <= Math.min(...plan.pairs.map(reachOf))), "a weak row that is left out reaches no further than any that is drawn");
  const readsSource = readFileSync(join(root, "wallaby/site/js/35-reads.js"), "utf8");
  assert.match(readsSource, /weak = layout\.placed\.filter\(each => each\.pair\.weak\)\.sort\(\(a, b\) => byStrength\(a\.pair, b\.pair\) \|\|/, "drawAcross orders the open weak band with byStrength across kinds");
});

// ---------- a read that fits together in more than one way ----------
// 40 bases on human and then, in one way, 110 bases on the donor and, in the other, 40: the page shows neither length, and 40 is what holds whichever is right
const ambiguousAt = name => [0, name, [[1000, 1039, 0, 110, "+"]], [[500, 609, 40, 0, "+"], [700, 739, 40, 70, "+"]], 3];
check("a crossing read whose matches fit together in more than one way stands where the least of its ways puts it, and after a clear read of that length", () => {
  const detail = [];
  for (let i = 0; i < 60; i++) detail.push(crossingAt(`S1.c${i}`, 41 + i, i)); // clear reads, 41 to 100 bases on the donor
  detail.push(ambiguousAt("S1.ambiguous"), crossingAt("S1.exact40", 40, 70)); // the ambiguous read comes first in the file: only the tie-break puts it after the clear one
  const { reads, frame } = sceneOf(detail, [joinOf("L", 1044, 500)]), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  const odd = items.find(item => item.name === "S1.ambiguous");
  assert.equal(odd.cross.unclear, true);
  same([odd.cross.reach[1], odd.cross.least, Boolean(odd.weak)], [110, 40, false], "the first way reaches 110 bases, the least of the ways 40, and the read is strong");
  assert.equal(api.strengthOf(odd), 40, "the first way's 110 is a length that the page does not show");
  const plan = api.planRows(items, { open: false }), at = pair => plan.ranked.indexOf(pair);
  assert.equal(at(odd), 61, "after the 60 clear reads of 41 to 100 bases and the clear read of exactly 40");
  assert.equal(plan.ranked[60].name, "S1.exact40");
  assert.ok(!plan.pairs.includes(odd), "so the cut at 40 rows leaves it out, though its first way is the longest overhang of all");
  const all = api.planRows(items, { open: false, more: true }), layout = api.layoutOf(all.pairs, frame, 1000), group = api.groupedRows(layout)[0];
  assert.equal(group.name, "chimeric");
  const overs = group.rows.map(row => api.overhangOf(row.pair));
  same(overs, [...overs].sort((a, b) => b - a), "the picture draws them in the same order");
  assert.equal(group.rows.findIndex(row => row.pair === odd), group.rows.findIndex(row => row.pair.name === "S1.exact40") + 1);
});
check("an unclear crossing read where human is the shorter side stands by its sure minimum donor overhang, not its human side", () => {
  const detail = [
    crossingAt("S1.clear100", 100, 1),
    [0, "S1.humanShort", [[1000, 1043, 0, 106, "+"], [1000, 1042, 0, 107, "+"]], [[500, 602, 44, 3, "+"], [500, 602, 43, 4, "+"]], 3],
  ];
  const { reads, frame } = sceneOf(detail, [joinOf("L", 1043, 500)]), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  const odd = items.find(item => item.name === "S1.humanShort");
  assert.equal(odd.cross.unclear, true);
  same([odd.cross.least, odd.cross.leastDonor, odd.weak], [43, 103, ""]);
  assert.equal(api.overhangOf(odd), 103);
  assert.equal(api.planRows(items, { open: false }).ranked[0].name, "S1.humanShort", "donor overhang 103 ranks ahead of clear donor overhang 100");
});

// ---------- the words about an end that was not read through, and about a human match far from the join ----------
check("a donor match that reaches past an end that was not read through says it reaches past the estimated end", () => {
  // the left end is read through at donor base 8630; the right end is not (pairs put it near base 8574, the end of the furthest of their donor matches)
  const detail = [];
  for (let i = 0; i < 6; i++) detail.push([0, `S1.r${i}`, [[1060 + i, 1209 + i, 0, 0, "-"]], [[8400 + i * 5, 8549 + i * 5, 0, 0, "-"]], 2]);
  detail.push(hybridAt("S1.past", [8530, 8620, 0, 0, "+"]));
  const { reads, frame } = sceneOf(detail, [joinOf("L", 1054, 8630)]);
  assert.equal(frame.right.state, "near");
  const words = api.weakness(reads.pairs.find(pair => pair.name === "S1.past"), frame);
  assert.equal(words, "a match of the pair on the donor overlaps the join but reaches 46 bases past the estimated end of the insertion (up to 35 are allowed)");
  const items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  const layout = api.layoutOf(items, frame, 800);
  same([layout.farPast, layout.farGuess], [true, true], "the key to the graph says so too");
  assert.equal(api.pastWords({ past: 46, covers: false, estimated: true }), "lies next to the join but reaches 46 bases past the estimated end of the insertion");
  same(api.overrun([[-50, -1, true], [-120, -80, false]], null), { past: 50, covers: false, estimated: true }, "the nearest end to fitting is the one that counts, and says whether it was estimated");
  same(api.overrun([[-50, -1, false], [-70, -1, true]], null), { past: 50, covers: false, estimated: false });
});
check("where both ends were read through nothing is called an estimate", () => {
  const { reads, frame } = sceneOf([hybridAt("S1.1", [68, 217, 0, 0, "-"])], ends1242), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  assert.doesNotMatch(items[0].weak, /estimated/);
  assert.equal(api.layoutOf(items, frame, 800).farGuess, false);
});
check("a human match more than 900 bases from the join is said as that, and not as a read that matches another place", () => {
  const { reads, frame } = sceneOf([[0, "S1.far", [[100, 249, 0, 0, "+"]], [[520, 600, 0, 0, "+"]], 2]], [joinOf("L", 1054, 500)]);
  assert.equal(api.weakness(reads.pairs[0], frame), `a match of the pair reaches more than ${api.REACH} bases from the join`);
  assert.equal(api.REACH, 900);
});

// ---------- the x N badges ----------
check("the x N badge is as high as the pitch of the rows allows and never touches the badge of the next row, its text shrinking below a pitch of 13", () => {
  for (const [rows, high, font] of [[8, 16, 12], [20, 16, 12], [60, 14, 12], [185, 8, 7]]) {
    const { row } = api.rowHeight(rows), shape = api.badgeShape(row, 123);
    same([shape.high, shape.font], [high, font]);
    assert.ok(shape.high < row, `at a pitch of ${row} the badge is ${shape.high} high, so that two badges do not touch`);
    assert.ok(shape.font < shape.high && shape.wide <= api.badgeWidth(123) + 1e-9 && shape.wide > 0 && shape.down > 0);
  }
  assert.equal(api.rowHeight(91).row, 9, "more than 90 rows are drawn 9 px apart");
});
check("the x N badges stand in a column right of the picture, which no read or marker of a row reaches", () => {
  const detail = [];
  for (let i = 0; i < 12; i++) detail.push(crossingAt(`S1.c${i}`, 40 + i, i));
  for (let copy = 0; copy < 123; copy++) detail.push(pairAt(`S1.d${copy}`, 0, 60, 2)); // one pair 123 times: one row, x 123
  for (let copy = 0; copy < 2; copy++) detail.push(pairAt(`S1.e${copy}`, 7, 60, 2));
  const { reads, frame } = sceneOf(detail, [joinOf("L", 1044, 500)]), items = api.mergeCopies(reads.pairs);
  for (const item of items) item.weak = api.weakness(item, frame);
  same(items.filter(item => item.n > 1).map(item => item.n), [123, 2]);
  for (const full of [280, 343, 560, 1216]) {
    const { width, room } = api.copiesColumn(items, full), layout = api.layoutOf(items, frame, width);
    assert.equal(width + room, full);
    assert.equal(room, Math.ceil(api.badgeWidth(123)) + 12, "the widest badge sets the column");
    for (const each of layout.placed) for (const part of each.parts) assert.ok(part.x0 >= -0.01 && part.x1 <= width + 0.01, `a match runs to ${part.x1.toFixed(1)}, the picture is ${width} wide (${full})`);
    for (const n of [2, 123]) assert.ok(full - 4 - api.badgeWidth(n) >= width + 8, "a badge starts at least 8 px right of the picture");
  }
  const single = api.mergeCopies(reads.pairs, { every: true });
  same(api.copiesColumn(single, 343), { width: 343, room: 0 }, "where no row stands for copies the picture keeps its width");
});

// ---------- the order ----------
const call = (tier, fragments = 5, flagCount = 0, id = 1) => ({ id, v: { tier, fragments, flagCodes: Array(flagCount).fill("f") } });
check("default table order uses MECE tier, then fragments, then fewer cautions, then ID", () => {
  const order = [call(4, 99, 0, 1), call(2, 3, 2, 2), call(1, 5, 3, 3), call(1, 10, 4, 4), call(1, 5, 1, 5), call(1, 5, 1, 2)].sort(api.byChecks);
  same(order.map(each => each.id), [4, 2, 5, 3, 2, 1]);
});

// ---------- the engine's tier rule: its cautions fail the checks, the check of the donor, held calls ----------
// Small documents as the engine writes them (docs/results-format.md): `tiers` is the legend of the tiers, which says whether the results were made with the rule of 2026-12-25.
const LABELS_ = ["Confirmed", "Probable", "Possible", "Weak"];
const legendOf = rule => [1, 2, 3, 4].map(tier => ({ tier, label: LABELS_[tier - 1], rule: tier <= 2 ? rule : "a rule" }));
const OLD_LEGEND = legendOf("the join is resolved to the base in 3 or more fragments, or 5 or more read pairs span it");
const NEW_LEGEND = legendOf("the join is resolved to the base in 3 or more fragments, with some read running 35 or more bases into each genome; and no sample that shows the place has more than twice as many fragments of the donor here as it has reads that match the donor");
const flag = (code, text) => ({ code, text });
const joinFor = (recipient, extra = {}) => ({ recipient, donor: 50, flank: "L", orientation: "+", donor_chrom: "d", fragments: 6, split: 6, clipped: 0, reads: 6, microhomology: 0, reach: [90, 90], ...extra });
function engineCall(id, { tier = 1, held, flags = [], point = {}, discordant = 4, counted, significant = true } = {}) {
  const join = joinFor(1000 * id + 100, point);
  return { id, rank: id, tier, tier_label: LABELS_[tier - 1], chr: "chr1", start: 1000 * id, stop: 1000 * id + 300, samples: ["S1"], n_samples: 1, loci: [], reads: 10, split: 6, discordant, fragments: 8, score: 5, confidence: "high",
    donor: [1, 100], virus: "d", resolved: true, both_flanks: false, significant, log10_e: -30, chance: "about 1 in 10^30", breakpoint: join, joins: [join], flags,
    ...(held ? { held } : {}), ...(counted != null ? { counted_pairs: counted } : {}) };
}
const documentOf = (tiers, transfers) => ({ version: 3, meta: { tiers, calling: { alpha: 0.05 }, annotated: true, finished: true }, donor: { name: "d", length: 9000, genes: [], contigs: [{ name: "d", label: "d", length: 9000, circular: false }] },
  recipient: { name: "hg38", chromosomes: [["chr1", 248956422]] }, samples: [{ name: "S1", stage: "done" }], transfers, loci: [], failures: {}, run: {} });
const found = id => api.TRANSFERS.find(each => each.id === id), at = key => api.CHECKS.findIndex(each => each.key === key);
const stateOf = (id, key) => found(id).v.checks.states[at(key)], rowOf = (id, key) => found(id).v.detail.rows.find(each => each.key === key);
check("the engine's cautions make the checks of the same name fail beside the page's own numbers, and the panel says which of the two failed and why", () => {
  api.adopt(documentOf(NEW_LEGEND, [
    engineCall(1), // everything passes
    engineCall(2, { tier: 3, held: 1, flags: [flag("short_overhang", "No read runs far enough.")], point: { reach: [90, 90], microhomology: 40 } }), // 90 and 90 bases: the page's numbers pass; 50 of them are clear: the engine's check fails
    engineCall(3, { tier: 3, held: 1, flags: [flag("short_overhang", "No read runs 29 bases.")], point: { reach: [29, 140] } }), // both fail
    engineCall(4, { tier: 3, held: 2, flags: [flag("short_mates", "Too few pairs count.")], discordant: 6, counted: 2 }),
    engineCall(5, { tier: 3, held: 1, flags: [flag("donor_absent", "1 sample has more than twice as many fragments.")] }),
    engineCall(6, { tier: 3 }), // a possible call that was never better
  ]));
  assert.equal(api.PROVEN, true);
  assert.equal(found(1).v.checks.states.length, 9);
  same(["reach", "pairs", "donor"].map(key => stateOf(1, key)), ["pass", "pass", "pass"]);
  assert.equal(stateOf(2, "reach"), "fail");
  assert.equal(rowOf(2, "reach").value, "90 and 90 bases · page passed, engine failed: No read runs far enough.");
  assert.equal(stateOf(3, "reach"), "fail");
  assert.equal(rowOf(3, "reach").value, "29 and 140 bases · page (<35 bp) & engine failed: No read runs 29 bases.");
  assert.equal(stateOf(4, "pairs"), "fail");
  assert.match(rowOf(4, "pairs").value, /^6 distinct pairs · page passed, engine failed: 2 of 6 pairs counted \(need ≥30 bp human mate\)$/);
  assert.equal(stateOf(5, "donor"), "fail");
  assert.equal(rowOf(5, "donor").value, "1 sample has more than twice as many fragments.");
  assert.equal(rowOf(1, "donor").value, "Donor DNA present in all showing samples (≥3 frags judged)");
  same([stateOf(5, "reach"), stateOf(5, "pairs"), stateOf(4, "reach"), stateOf(4, "donor")], ["pass", "pass", "pass", "pass"], "a caution fails its own check and no other (a held call that has no donor_absent has passed the check of the donor)");
  same([stateOf(6, "donor"), found(6).v.checks.applicable, found(1).v.checks.applicable], ["na", 7, 8], "a call that is neither confirmed nor probable nor held back was not told: not known, and not counted (the gap is not counted either, with one end found)");
  assert.equal(found(6).v.checks.fingerprint.length, 9);
  same([stateOf(2, "pairs"), stateOf(2, "donor"), stateOf(2, "homology")], ["pass", "pass", "fail"], "#2 has the caution short_overhang only: its pairs and its donor pass (its 40 shared bases fail the page's own check of them)");
});
check("results of an older engine have no check of the donor, and what the engine said of a join before still fails the reach", () => {
  api.adopt(documentOf(OLD_LEGEND, [engineCall(1), engineCall(2, { tier: 3, flags: [flag("short_overhang", "old words")], point: { reach: [29, 140] }, discordant: 1 }), engineCall(3, { tier: 2, flags: [flag("one_sided", "Only one end.")] })]));
  assert.equal(api.PROVEN, false);
  same(api.TRANSFERS.map(each => each.v.checks.states.length), [8, 8, 8]);
  same(api.activeChecks().map(each => each.key), api.CHECKS.slice(0, 8).map(each => each.key));
  assert.equal(stateOf(2, "reach"), "fail");
  same(found(3).v.flagCodes, ["one_sided"], "a missing end stays what the engine says, a chip: it is not a failed check (the gap is not counted when only one end was found)");
  assert.ok(found(3).v.checks.failed === 0 && !api.TRANSFERS.some(each => each.v.flagCodes.includes("held")));
});
check("results are told to be of the new tier rule by the words of their legend, or by a call that carries what only that engine writes", () => {
  const plain = () => [engineCall(1)];
  api.adopt(documentOf(NEW_LEGEND, plain()));
  assert.equal(api.PROVEN, true);
  for (const [legend, calls, wanted, what] of [[OLD_LEGEND, plain(), false, "an older legend and no mark"], [OLD_LEGEND, [engineCall(1, { tier: 3, held: 2 })], true, "a held call"], [OLD_LEGEND, [engineCall(1, { counted: 3 })], true, "counted pairs"],
    [undefined, plain(), false, "no legend at all"], [[], plain(), false, "an empty legend"], [{}, plain(), false, "a non-array legend"]]) {
    api.adopt(documentOf(legend, calls));
    assert.equal(api.PROVEN, wanted, what);
  }
});
check("a held call says so first, is found by the filter in both of its forms and not in the default list, and stands after a call that is not held and fails as many checks, whatever its level", () => {
  api.adopt(documentOf(NEW_LEGEND, [
    engineCall(1),
    engineCall(2, { tier: 3, held: 1, flags: [flag("short_overhang", "a"), flag("short_mates", "b")], point: { reach: [90, 90], microhomology: 40 }, discordant: 6, counted: 1 }), // fails the reach and the pairs
    engineCall(3, { tier: 3, held: 2, flags: [flag("donor_absent", "c")] }), // fails the donor check: one failed check
    engineCall(4, { tier: 3 }), // none
    engineCall(5, { tier: 4, significant: false }), // chance explains it: one failed check, not held, and a lower level than #3
  ]));
  const [two, three] = [found(2).v, found(3).v];
  same(two.flagCodes.slice(0, 3), ["held", "short_overhang", "short_mates"]);
  assert.equal(two.flags[0].code, "held");
  assert.equal(two.flags[0].text, "Raw counts matched Tier 1 · Complete, lowered to Tier 3 · Moderate by gates below (reads kept).");
  assert.equal(three.flags[0].text, "Raw counts matched Tier 2 · Strong, lowered to Tier 3 · Moderate by gates below (reads kept).");
  same(api.select({ caution: "held", tier: "all" }).map(each => each.id).sort(), [2, 3]);
  same(api.select(api.filterFrom(new URLSearchParams("held=1&tier=all"))).map(each => each.id).sort(), [2, 3], "the old form of the address asks the same");
  same(api.select({}).map(each => each.id), [1], "the default list is the engine's: confirmed and probable");
  assert.equal(api.count({ caution: "held" }), 0);
  assert.equal(api.cautionWord("held"), "held back");
  same(api.cautionWord("short_mates") + "|" + api.cautionWord("donor_absent"), "mates <30 bp (unverified)|low donor reads in sample");
  same(api.TRANSFERS.map(each => each.id), [1, 4, 3, 2, 5], "pure tier-first order: #1 (T1), then T3 by fewer cautions (#4, #3, #2), then #5 (T4)");
});
check("tier-first order breaks ties by fragments, fewer cautions, then ID regardless of held status", () => {
  api.adopt(documentOf(NEW_LEGEND, [
    engineCall(1, { tier: 3, held: 2, flags: [flag("short_overhang", "x")], point: { reach: [90, 90], microhomology: 40 } }),
    engineCall(2, { tier: 3, held: 1, flags: [flag("donor_absent", "y")] }),
    engineCall(3, { tier: 1, point: { reach: [29, 140] } }),
    engineCall(4, { tier: 1, point: { reach: [29, 140], microhomology: 40 } }),
  ]));
  same(api.TRANSFERS.map(each => each.id), [3, 4, 2, 1]);
});

check("the table of the CSV has the columns of the checks that the results have: the check of the donor only for results made with the engine's new rule, and the held caution in its cautions", () => {
  const header = text => text.split("\n")[0].split(","), row = text => text.split("\n")[1];
  api.adopt(documentOf(NEW_LEGEND, [engineCall(1, { tier: 3, held: 1, flags: [flag("donor_absent", "none")] })]));
  const now = api.insertionsCsv(api.TRANSFERS);
  assert.ok(header(now).includes("check_donor") && header(now).filter(name => name.startsWith("check_")).length === 10, "nine checks and the LTR end");
  assert.ok(row(now).includes(",held|donor_absent,"), "the cautions say held back first");
  api.adopt(documentOf(OLD_LEGEND, [engineCall(1)]));
  const before = api.insertionsCsv(api.TRANSFERS);
  assert.ok(!header(before).includes("check_donor") && header(before).filter(name => name.startsWith("check_")).length === 9, "eight checks and the LTR end, as before");
  assert.equal(header(before).length, row(before).split(",").length, "a row has a value for every column");
});

// ---------- the live page's poll: results.page.json first, results.json when it is not there or cannot be read ----------
const app = readFileSync(join(root, "wallaby/site/app.js"), "utf8"), polled = app.slice(app.indexOf("const onVis ="), app.indexOf("\nfunction paintStatus"));
function pollScenario(files, { hidden = false } = {}) {
  const calls = [], used = [], timers = [], visListeners = [];
  const server = { ...files }; // the files that the pretend server has: name: {body, html: true when it answers with a web page}
  const fetch = async (url, options = {}) => {
    const file = server[url], method = options.method ?? "GET";
    calls.push(`${method} ${url}`);
    if (!file) return { ok: false, status: 404, statusText: "Not Found", headers: new Map(), json: async () => { throw new Error("no"); } };
    const headers = new Map(Object.entries({ etag: file.etag ?? `"${url}-${file.body?.generated}"` }));
    return { ok: true, status: 200, statusText: "OK", headers, json: async () => { if (file.html) throw new SyntaxError("Unexpected token <"); return file.body; } };
  };
  const docStub = { hidden, addEventListener(ev, fn) { if (ev === "visibilitychange") visListeners.push(fn); } };
  const context = { META: { finished: false }, document: docStub, fetch, setTimeout: (fn, ms) => { timers.push([fn, ms]); return timers.length; }, $: () => ({ classList: { toggle() {} } }), say() {}, console };
  context.globalThis = context;
  vm.createContext(context);
  vm.runInContext(`${polled}\nglobalThis.__poll = poll;`, context);
  context.__poll("results.page.json", 4000, body => used.push(body.name), { ask: true, instead: "results.json" });
  return { calls, used, timers, server, docStub, visListeners, async tick(times = 1) { for (let i = 0; i < times; i++) { const [fn] = timers.shift(); await fn(); } } };
}

await checkLater("poll: no page file: the whole results.json stands in, and is not read again while it is the same", async () => {
  const s = pollScenario({ "results.json": { body: { name: "whole-1", generated: 1 } } });
  await s.tick(3);
  same(s.used, ["whole-1"], "read once");
  assert.equal(s.calls.filter(call => call === "GET results.json").length, 1);
  assert.equal(s.calls.filter(call => call === "HEAD results.page.json").length, 3, "the page file is asked for at every poll");
});
await checkLater("poll: the page file appears later: it is taken at once", async () => {
  const s = pollScenario({ "results.json": { body: { name: "whole-1", generated: 1 } } });
  await s.tick(2);
  s.server["results.page.json"] = { body: { name: "page-2", generated: 2 } };
  await s.tick(2);
  same(s.used, ["whole-1", "page-2"]);
  assert.equal(s.calls.filter(call => call === "GET results.json").length, 1, "the heavy file is not read again");
});
await checkLater("poll: a page file that cannot be read (a server that answers 200 with a web page): that poll reads results.json instead", async () => {
  const s = pollScenario({ "results.page.json": { html: true, body: {} }, "results.json": { body: { name: "whole-3", generated: 3 } } });
  await s.tick(2);
  same(s.used, ["whole-3"]);
});
await checkLater("poll: both are there: the page file is the one used and results.json is not touched", async () => {
  const s = pollScenario({ "results.page.json": { body: { name: "page-4", generated: 4 } }, "results.json": { body: { name: "whole-4", generated: 4 } } });
  await s.tick(3);
  same(s.used, ["page-4"]);
  assert.ok(!s.calls.some(call => call.endsWith("results.json")), "results.json is not asked for");
});
await checkLater("poll: pauses while document.hidden and resumes on visibilitychange via onVis", async () => {
  const s = pollScenario({ "results.page.json": { body: { name: "page-5", generated: 5 } } }, { hidden: true });
  await s.tick(1);
  assert.equal(s.calls.length, 0, "no network fetch while hidden");
  assert.equal(s.visListeners.length, 1, "onVis registers visibilitychange listener");
  s.docStub.hidden = false;
  await s.visListeners.shift()();
  same(s.used, ["page-5"], "resumes fetch immediately when tab becomes visible");
});
await checkLater("poll: neither is there: no update, and the poll goes on, less often after trouble", async () => {
  const s = pollScenario({});
  await s.tick(4);
  same(s.used, []);
  assert.equal(s.timers.at(-1)[1], 5000, "after three failures it asks every 5 s");
});

check("paintStatus renders stacked cohort bar, active-only job bars in-place, and failed pills cleanly", () => {
  const paintSrc = app.slice(app.indexOf("function paintStatus("), app.indexOf("\n// New results:"));
  const modelSrc = readFileSync(join(root, "wallaby/site/js/10-model.js"), "utf8");
  const stageDefSrc = modelSrc.slice(modelSrc.indexOf("const STAGE_DEF = {"), modelSrc.indexOf("\nconst KIND_ROWS = {"));
  class El {
    constructor(tag, props = {}, kids = []) {
      this.tag = tag; this.attrs = {}; this.style = {}; this.dataset = {}; this.children = []; this.hidden = false; this.textContent = ""; this.parentElement = null;
      this.classList = { toggle() {} };
      for (const [k, v] of Object.entries(props ?? {})) if (v != null && v !== false) this.attrs[k] = String(v);
      for (const kid of kids.flat(Infinity)) { if (kid == null || kid === false) continue; if (kid instanceof El) { kid.parentElement = this; this.children.push(kid); } else this.textContent += String(kid); }
    }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    get firstElementChild() { return this.children[0] ?? null; }
    get lastElementChild() { return this.children.at(-1) ?? null; }
    insertBefore(kid, ref) { kid.parentElement = this; const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, kid); else this.children.unshift(kid); return kid; }
    replaceChildren(...kids) { this.children = []; for (const kid of kids) { kid.parentElement = this; this.children.push(kid); } }
  }
  const wrap = new El("div"), bar = new El("div", { id: "live-bar" });
  wrap.replaceChildren(bar);
  const els = { live: new El("aside"), "live-state": new El("strong"), "live-count": new El("span"), "live-active": new El("span"), "live-bar": bar };
  const h = (tag, props, ...kids) => { const [t, ...cls] = tag.split("."), isP = props && typeof props === "object" && !Array.isArray(props) && !(props instanceof El), p = isP ? props : (props != null && kids.unshift(props), {}); const e = new El(t, cls.length ? { class: cls.join(" "), ...p } : p, kids); if (p.id) els[p.id] = e; return e; };
  const ctx = {
    h, $: id => els[id] ?? null, say: (e, tx) => { e.textContent = tx; }, tipOn: e => e,
    META: { cohort_target: 667 }, SAMPLES: [], FAILURES: {},
    SKEW: 120, lastTime: null, moving: false, changed: 1000, stalled: false, liveControl: null,
    liveStages: new Map(), liveHistory: [], liveTelemetry: [], liveStarted: null, route: { name: "insertions" },
    lastRunPaint: 0, performance: { now: () => 1500 }, Date, Math, Object, Array, Map, Set, Number, String,
    finite: v => typeof v === "number" && Number.isFinite(v), clamp: (v, a, b) => Math.min(b, Math.max(a, v)),
    number: v => v.toLocaleString("en-US"), fixed: (v, d = 1) => String(Number(v.toFixed(d))),
    plural: (n, one, many = `${one}s`) => `${n} ${n === 1 ? one : many}`,
    silence: () => 0, ago: s => `${s}s`, newsTime: () => "12:00", clock: s => `${s}s`,
    upper: s => (s ? s[0].toUpperCase() + s.slice(1) : ""),
    isQueuedDownload: e => e.stage === "reading" && /queued/i.test(e.note ?? ""),
    liveJobTipLines: (n, l) => [n === "SC0" ? "SC0 · Clonal · Blood/saliva" : n, l, n === "SC0" ? "Age 68 · PRJNA1206464 · Wave 3" : ""].filter(Boolean),
    sampleHref: n => `#/sample/${n}`, renderSoon() {},
  };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${stageDefSrc}\nconst stageWord = s => stageInfo(s)[0];\n${paintSrc}\nglobalThis.__paint = paintStatus; globalThis.__pctOf = pctOf; globalThis.__stage = { STAGE_DEF, STAGES, STAGE_TO_JOB, JOBS, stagePri, stageColor, stagePill, stageWord, isWaitingStage, liveStageLine };`, ctx);

  // U9a: pctOf parses "X of Y slices decoded", ignores decimal GB & waiting/queued notes, prefers explicit pct
  assert.equal(ctx.__pctOf({ note: "120 of 500 slices decoded" }), 24);
  assert.equal(ctx.__pctOf({ note: "34.9/48.6 GB" }), null);
  assert.equal(ctx.__pctOf({ stage: "waiting", note: "retrying scan (2/3)" }), null);
  assert.equal(ctx.__pctOf({ stage: "queued", note: "1/2" }), null);
  assert.equal(ctx.__pctOf({ pct: 64.2, note: "120 of 500" }), 64.2);

  const mkSamples = (nDone, nRead, nScan, nWait, nFail = 0) => {
    const out = {};
    for (let i = 0; i < nDone; i++) out[`D${i}`] = { stage: "done" };
    for (let i = 0; i < nFail; i++) out[`F${i}`] = { stage: "failed", message: "boom" };
    for (let i = 0; i < nRead; i++) out[`R${i}`] = { stage: "reading", pct: 40 + i, note: `${i}/10 GB` };
    for (let i = 0; i < nScan; i++) out[`SC${i}`] = { stage: "scanning", pct: 12, note: "6/50 slices" };
    for (let i = 0; i < nWait; i++) out[`W${i}`] = { stage: "waiting" };
    return out;
  };
  ctx.__paint({ time: Date.now() / 1000, cohort_target: 667, samples: mkSamples(60, 6, 1, 36, 0) });
  const cohort = els["live-cohort"], track = cohort.firstElementChild;
  assert.equal(track.children.length, 4, "stacked track has done, work, fail, batch tick");
  assert.equal(track.children[3].style.left, `${(103 / 667 * 100).toFixed(2)}%`);
  assert.equal(bar.children.length, 7, "only 7 active jobs rendered (no done/waiting slivers)");
  assert.equal(bar.children[0].attrs.class, "live-job st-scanning", "scanning sorts ahead of reading");
  assert.equal(bar.children[0].lastElementChild.textContent, "donor 12%");
  assert.equal(bar.children[0].style["--st"], "var(--donor)", "top-bar color comes directly from STAGE_DEF");
  assert.ok(bar.children.every(c => !/[DRS]C?\d/.test(c.lastElementChild.textContent)), "sample IDs never appear in bar text");
  assert.ok(bar.children[0].dataset.tip.includes("SC0"), "sample ID appears in hover tip");
  assert.equal(els["live-active"].textContent, "7 active · 36 queued");

  const firstRef = bar.children[1];
  const upd = mkSamples(60, 6, 1, 36, 0);
  upd.R5.pct = 88;
  ctx.__paint({ time: Date.now() / 1000, cohort_target: 667, samples: upd });
  assert.equal(bar.children[1], firstRef, "reuses DOM element in place on pct update");
  assert.equal(bar.children[1].lastElementChild.textContent, "↓ 88%");

  ctx.__paint({ time: Date.now() / 1000, cohort_target: 667, samples: mkSamples(60, 2, 0, 39, 2) });
  assert.equal(bar.children.length, 4);
  assert.ok(bar.children[0].attrs.class.includes("st-failed") && bar.children[1].attrs.class.includes("st-failed"), "pins 2 failed pills first");

  ctx.__paint({ time: Date.now() / 1000, cohort_target: 667, samples: mkSamples(60, 2, 0, 36, 5) });
  assert.equal(bar.children.length, 3);
  assert.equal(bar.children[0].lastElementChild.textContent, "! 5 failed", "groups >3 failures into one pill");

  // U9a+U9b+U9c: unified STAGE_DEF labels/colors for donor scan, human_align, saving, longread, and legacy archiving
  ctx.__paint({
    time: Date.now() / 1000, cohort_target: 667,
    samples: {
      SC0: { stage: "scanning", note: "232 of 552 slices decoded" },
      HA0: { stage: "human_align", pct: 48.0, note: "240 of 500 slices aligned to hg38" },
      SV0: { stage: "saving", pct: 90.0, note: "writing CRAM & depth to archive" },
      LR0: { stage: "longread", pct: 35.0, note: "minimap2 (hifi)" },
      AR0: { stage: "archiving", pct: 64.2, note: "32 of 50 slices archived" },
      AR1: { stage: "archiving" },
    },
  });
  assert.equal(bar.children[0].lastElementChild.textContent, "CRAM 90%", "saving stage shows CRAM N%");
  assert.equal(bar.children[0].style["--st"], "var(--ok)", "saving color comes from STAGE_DEF");
  assert.equal(bar.children[1].lastElementChild.textContent, "CRAM 64%", "legacy archiving with pct shows CRAM N%");
  assert.equal(bar.children[1].attrs.class, "live-job st-archiving", "legacy archiving with pct clears indeterminate class");
  assert.equal(bar.children[1].firstElementChild.style.width, "64.2%", "legacy archiving fillPct matches pct");
  assert.equal(bar.children[2].lastElementChild.textContent, "hg38 48%", "human_align shows hg38 N%");
  assert.equal(bar.children[2].style["--st"], "var(--k-bact)", "human_align uses teal var(--k-bact)");
  assert.equal(bar.children[3].lastElementChild.textContent, "LR 35%", "longread shows LR N%");
  assert.equal(bar.children[3].style["--st"], "var(--t3)", "longread uses var(--t3)");
  assert.equal(bar.children[4].lastElementChild.textContent, "human + CRAM", "legacy archiving without pct shows badgeWord");
  assert.ok(bar.children[4].attrs.class.includes("ind"), "indeterminate class set when no pct");
  assert.equal(bar.children[5].lastElementChild.textContent, "donor 42%", "scanning parses 'of' slices into donor N%");
  assert.equal(bar.children[5].dataset.tip, "SC0 · Clonal · Blood/saliva\nDonor scan 42% (232 of 552 slices decoded)\nAge 68 · PRJNA1206464 · Wave 3", "multi-line modality/age/study/wave tooltip");

  // Unified queue: HiFi/ONT samples are counted and shown in the top banner alongside short-read/clonal samples
  ctx.BY_SAMPLE = new Map([["LR0", { name: "LR0", modality: "ont" }], ["SR0", { name: "SR0", modality: "clonal" }], ["LR1", { name: "LR1", modality: "hifi" }]]);
  ctx.isLrSample = s => s?.modality === "ont" || s?.modality === "hifi";
  ctx.__paint({
    time: Date.now() / 1000, cohort_target: 667,
    samples: {
      LR0: { stage: "reading", pct: 87, note: "93.0/107.3 GB" },
      SR0: { stage: "scanning", pct: 26, note: "20/76 slices" },
      LR1: { stage: "waiting", note: "waiting for disk" },
    },
  });
  assert.equal(els["live-active"].textContent, "2 active · 1 queued", "unified banner counts ONT/HiFi active and queued");
  assert.equal(bar.children.length, 2, "unified banner renders ONT/HiFi job pill alongside short-read");
  assert.ok(els["live-count"].textContent.includes("0 of 3 samples done in batch"), `unified banner batch count includes LR: ${els["live-count"].textContent}`);
});

// ---------- the stand-in DOM checks for the held UI, the rank panel, the Help block, and the compact fingerprint ----------
{
  class FakeNode {
    constructor(tag, text = "") { this.tag = tag; this.text = text; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(name, value) { this.attrs[name] = String(value); }
    getAttribute(name) { return this.attrs[name] ?? null; }
    removeAttribute(name) { delete this.attrs[name]; }
    addEventListener(name, fn) { (this.listeners[name] ??= []).push(fn); }
    click() { for (const fn of this.listeners.click ?? []) fn({ target: this, preventDefault() {} }); }
    append(...kids) { for (const kid of kids) if (kid != null && kid !== false) this.children.push(kid instanceof FakeNode ? kid : new FakeNode("#text", String(kid))); }
    prepend(...kids) { const add = []; for (const kid of kids) if (kid != null && kid !== false) add.push(kid instanceof FakeNode ? kid : new FakeNode("#text", String(kid))); this.children.unshift(...add); }
    appendChild(kid) { this.append(kid); return kid; }
    insertBefore(kid, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, kid); else this.children.unshift(kid); return kid; }
    get firstChild() { return this.children[0] ?? null; }
    replaceChildren(...kids) { this.children = []; this.append(...kids); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(child => child.textContent).join(""); }
    set textContent(value) { this.text = String(value); this.children = []; }
    findAll(pred, out = []) { if (pred(this)) out.push(this); for (const child of this.children) child.findAll(pred, out); return out; }
  }
  const domFiles = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "41-ageing", "42-insertion", "43-samples", "44-quality", "45-genes", "46-donors", "47-sequence", "48-run", "49-help", "90-check"].map(name => readFileSync(join(root, "wallaby/site/js", `${name}.js`), "utf8"));
  const parseHashMatch = app.slice(app.indexOf("function parseHash("), app.indexOf("\nconst pathOf ="));
  const domContext = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: FakeNode, requestAnimationFrame: run => run(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: () => null, createElement: tag => new FakeNode(tag), createElementNS: (_, tag) => new FakeNode(tag), createTextNode: text => new FakeNode("#text", text), body: new FakeNode("body"), documentElement: Object.assign(new FakeNode("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, label) => label, later() {}, $: () => null, say() {}, checking: false };
  domContext.globalThis = domContext;
  vm.createContext(domContext);
  vm.runInContext(`${domFiles.join("\n")}\n${parseHashMatch}\nconst listHref_ = listHref;\nglobalThis.__dom = { adopt, get TRANSFERS() { return TRANSFERS; }, count, filterFrom, tidy, cleanKindFilter, kindMatches, cleanAgeFilter, ageFilterLabel, cleanGroupFilter, sampleGroupMatches, viewHelp, listHref: listHref_, overviewBlock, overviewState, studyGroups, donorCommonName, donorHoverLines, donorShortLabel, donorFamily, donorKey, donorFromKey, levelChips, t5Chips, donorChips, donorChoices, ageChips, sampleGroupChips, modChips, ctxChips, proofChips, tsdChips, transferTsdEnds, drawOverviewAge, drawOverviewSignal, notices, viewInsertions, viewAgeing, viewDonors, sampleDepthX, formatDepthX, viewSamples, viewSample, viewQuality, viewQualityOf, viewInsertion, facetCounts, studyCountOf, kindChips, kindDot, statusTag, ofMap, geneHoverLines, sampleHoverLines, sampleDonorFacts, cautionWord, datasetLine, genomeStrip, parseAgeYears, cohortSummaryBlock, cohortPaceBlock, insertionColumns, insertionsTable, sampleColor, studyColor, studyBucketsOf, CAT_HUES, searchAll, donorTrack, geneStrip, geneLollipop, genesOverviewStrip, readsBlock, readsOf, readsFrom, redrawAll, clearDraws() { drawers.clear(); }, drawPile, drawAcross, drawSketch, readBar, pairTable, genomeHead, frameOf, layoutOf, joinBalanceStrip, qcSummaryFacts, insertionsBed, gcPercent, findMotifHits, effectiveRunReadings, effectiveRunUsage, effectiveRunJobs, usageTiles, runCharts, viewRun, updateRunLive, updateRunAddons, addonsBlock, methCard, assemblyCard, sentinelBadge, setLiveTelemetry(v) { liveTelemetry = v; }, setLiveStages(v) { liveStages = v; }, setLiveAddons(v) { globalThis.liveAddons = v; } };\nObject.assign(globalThis.__dom, { sigLog10, sigNeeded, CAUTION_SPEC, CAUTION_HELP, HELD_CAUSES, HELD_RANK, T5_BUCKETS, t5Bucket, CHECK_CAUTIONS, CAUTIONS, activeChecks, EVIDENCE_FACTORS, FACTOR_CODES, evidenceBalance, verdict, mechBadge, resolveTeFp, whyInside, familyHoverLines, viewGenes, tsdOf, chrHoverLines, recipientHoverLines, geneListTips, viewGene, viewDonor, viewPlace, viewPlaces, extraTags, sampleModalityTag, joinsOf, genesInStretch, cellStatsForSamples, selectGenes, drawGeneDonorHeatmap, drawOverviewFamilies, drawOverviewScatter, drawCohortCanvas, stepTimes, sampleStrongRpm, pairEvidence, appendLongReads, sequenceBlock, genesUnder, drawCurve, depthStrips, matrixBlock, matrixState, donorState, mStats, rawRow, belongs, geneCell, drawOverviewHotspots, geneHeatFill, drawFamilyBars, noGenes, moments, maxFin, matrixChart, qcStrip, fieldMenu, viewMatrix, hotspotsOf, parseRegion, select, stageWord, stageMark, isQueuedDownload, isWaitingStage, liveStageLine, jobLabel, headline });`, domContext, { filename: "page-dom.js" });
  const dom = domContext.__dom;
  const readTip = el => {
    const tipEl = new FakeNode("div");
    tipEl.offsetWidth = 100; tipEl.offsetHeight = 40;
    const prevGet = domContext.document.getElementById, prevW = domContext.innerWidth, prevH = domContext.innerHeight;
    domContext.document.getElementById = id => (id === "tip" ? tipEl : prevGet(id));
    domContext.innerWidth = 1200; domContext.innerHeight = 800;
    try {
      for (const fn of el?.listeners?.pointermove ?? []) fn({ clientX: 20, clientY: 20 });
      return tipEl.textContent;
    } finally {
      domContext.document.getElementById = prevGet; domContext.innerWidth = prevW; domContext.innerHeight = prevH;
    }
  };
  check("global ranking UI is removed while held-back cautions and Methods Cautions stay intact", () => {
    dom.adopt(documentOf(NEW_LEGEND, [
      engineCall(1),
      engineCall(2, { tier: 3, held: 1, flags: [flag("donor_absent", "no donor")] }),
      engineCall(3, { tier: 3, held: 2, flags: [flag("short_mates", "few mates")] }),
    ]));
    const insPage = dom.viewInsertions({ query: new URLSearchParams() }).node;
    assert.equal(insPage.findAll(n => n.attrs["data-held"] != null || (n.attrs.class ?? "").includes("heldlink")).length, 0, "no [data-held] or .heldlink on Overview");
    assert.ok(!/held back by the checks/i.test(insPage.textContent), "Overview omits held-back banner");
    assert.ok(!dom.insertionColumns().some(c => c.key === "checks"), "insertions table omits Checks mini-bar column");
    const vText = dom.verdict(dom.TRANSFERS.find(t => t.id === 2)).textContent;
    assert.ok(!vText.includes("Rank #") && !vText.includes("How rank works"), `verdict omits Rank line: ${vText}`);
    const insNode = dom.viewInsertion({ args: ["2"], query: new URLSearchParams() }).node;
    assert.equal(insNode.findAll(n => n.attrs.id === "rank").length, 0, "viewInsertion omits #rank fold");
    assert.ok(!insNode.textContent.includes("How this rank is made"), "viewInsertion omits How this rank is made");
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    assert.equal(help.findAll(n => n.attrs.id === "m-chk").length, 0, "Methods omits #m-chk");
    assert.ok(!help.textContent.includes("Page ranking order"), "Methods omits Page ranking order");
    assert.match(help.textContent, /Cautions.*Mates <30 bp \(unverified\).*Low donor reads in sample.*Held back/s);
  });
  check("overviewBlock renders Genes×Donors, study-grouped Groups×Donors, Chromosomes, Hotspots, collapse toggle, and canvas fallback with exact counts", () => {
    const multiDoc = (nSamples = 2) => {
      const samples = Array.from({ length: nSamples }, (_, i) => ({
        name: `S${i + 1}`, stage: "done", sequenced: 1_000_000, donor_pairs: 10,
        study: i < 2 ? "PRJNA1" : "PRJNA2",
        description: i < 2 ? "HeLa cervical carcinoma WGS | replicate details beyond pipe" : "HepG2 liver line | extra",
      }));
      const contigs = [
        { name: "hpv18", label: "HPV18", kind: "virus", length: 7857, circular: true },
        { name: "hbv", label: "HBV", kind: "virus", length: 3215, circular: true },
      ];
      const mkCall = (id, virus, gene, where, sNames, start = 1000 * id) => ({
        ...engineCall(id, { tier: 1 }), virus, genes: gene, where, chr: id === 3 ? "chr2" : "chr1",
        start, stop: start + 300, samples: sNames, n_samples: sNames.length,
        breakpoint: joinFor(start + 100, { donor_chrom: virus }), joins: [joinFor(start + 100, { donor_chrom: virus })],
      });
      const transfers = [
        mkCall(1, "hpv18", "MYC", "intron", ["S1", "S2"], 1000),
        mkCall(2, "hpv18", "", "intergenic", ["S1"], 12000),
        mkCall(3, "hbv", "MYC", "exon", ["S2"], 5000),
      ];
      const cells = samples.map(s => ({ donor: "hpv18", sample: s.name, reads: 100, weak: 0, per_million: 100, insertions: 1 }));
      return {
        ...documentOf(NEW_LEGEND, transfers),
        donor: { name: "panel", length: 11072, genes: [], contigs },
        recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr2", 242193529]] },
        samples,
        screen: { donors: contigs, cells, by_donor: [] },
        hotspots: [{ chr: "chr1", start: 1000, stop: 12500, transfers: [1, 2] }],
      };
    };
    const assertCountsMatch = node => {
      for (const link of node.findAll(n => n.attrs["data-count"] != null && n.attrs["data-list"] === "insertions" && n.attrs.href)) {
        const [, q = ""] = link.attrs.href.split("?");
        const expected = dom.count(dom.filterFrom(new URLSearchParams(q)));
        assert.equal(Number(link.attrs["data-count"]), expected, `count mismatch on ${link.attrs.href}`);
      }
    };
    dom.adopt(multiDoc(4));
    const groups = dom.studyGroups();
    same(groups.map(g => [g.label, g.sub, g.samples.length]), [["PRJNA1", "HeLa cervical carcinoma WGS", 2], ["PRJNA2", "HepG2 liver line", 2]]);
    same(dom.studyGroups(Array.from({ length: 30 }, (_, i) => ({ name: `X${i}` }))).map(g => g.label), ["All samples"]);

    dom.overviewState.tab = ""; dom.overviewState.collapsed = false; dom.overviewState.groupBy = ""; dom.overviewState.expanded.clear();
    const ov = dom.overviewBlock({});
    assert.equal(ov.findAll(n => n.tag === "h2")[0].textContent, "Charts", "overview section heading does not repeat Overview");
    assert.ok(!ov.textContent.includes("Overview"), "no duplicate Overview label inside #overview");
    assert.ok(ov && ov.textContent.includes("Group / sample") || ov.textContent.includes("Study / sample") || ov.textContent.includes("PRJNA1"), "default tab is Groups×Donors matrix");
    if (ov.textContent.includes("Study / sample")) {
      assert.ok(ov.textContent.includes("PRJNA1") && !ov.textContent.includes("S1"), "study row collapsed initially");
    } else {
      ov.findAll(n => n.tag === "button" && n.textContent === "By study")[0].click();
      assert.ok(ov.textContent.includes("PRJNA1") && !ov.textContent.includes("S1"), "study row collapsed initially");
    }
    ov.findAll(n => n.tag === "button" && n.attrs.class === "cm-expand")[0].click();
    assert.ok(ov.textContent.includes("S1") && ov.textContent.includes("S2"), "study row expands inline");
    assertCountsMatch(ov);

    // Genes × Donors tab
    ov.findAll(n => n.tag === "button" && n.textContent === "Genes × Donors")[0].click();
    assert.ok(ov.textContent.includes("MYC") && ov.textContent.includes("Between genes"), "Genes×Donors tab renders gene rows");
    assertCountsMatch(ov);

    // Chromosomes tab
    ov.findAll(n => n.tag === "button" && n.textContent === "Chromosomes")[0].click();
    assert.ok(ov.findAll(n => n.attrs.class === "chr-bar").length === 2);
    assertCountsMatch(ov);

    // Hotspots tab
    ov.findAll(n => n.tag === "button" && n.textContent === "Recurrence & Hotspots")[0].click();
    assert.ok(ov.textContent.includes("Top recurrent sites") && ov.textContent.includes("Top 50 kb hotspots"));
    assertCountsMatch(ov);

    // Collapse toggle
    ov.findAll(n => n.attrs["data-key"] === "overview-toggle")[0].click();
    assert.ok(ov.textContent.includes("Show charts") && !ov.textContent.includes("Top recurrent sites"));
    ov.findAll(n => n.attrs["data-key"] === "overview-toggle")[0].click();
    assert.ok(ov.findAll(n => n.attrs["data-key"] === "overview-toggle")[0].textContent === "Hide");
    assert.match(readFileSync(join(root, "wallaby/site/app.js"), "utf8"), /Updated \$\{when\}/, "app.js footer shows compact Updated timestamp");
    assert.match(readFileSync(join(root, "wallaby/site/js/40-insertions.js"), "utf8"), /META\.dataset_title \|\| META\.dataset/, "datasetLine uses dataset_title");

    // >48 samples in By sample mode uses <canvas>
    dom.adopt(multiDoc(50));
    dom.overviewState.tab = "cohort"; dom.overviewState.groupBy = "sample"; dom.overviewState.collapsed = false;
    const ovCanvas = dom.overviewBlock({});
    assert.ok(ovCanvas.findAll(n => n.tag === "canvas" && n.attrs.class === "cohort-canvas").length === 1, "50 samples switches to canvas");
    // Virus common name & sample donor metadata hover helpers
    assert.match(dom.donorCommonName("hpv18"), /Human papillomavirus 18/);
    assert.match(dom.donorHoverLines("hpv18").join("\n"), /Human papillomavirus 18.*7,857 bases.*circular/s);
    const metaSample = { name: "SRR9", study: "PRJNA1", study_title: "Test cohort", donor_age: "42", donor_sex: "female", cell_line: "HeLa", tissue: "cervix", disease: "carcinoma", sequenced: 1_000_000 };
    assert.match(dom.sampleDonorFacts(metaSample), /Age 42.*Female.*HeLa.*cervix.*carcinoma/);
    assert.match(dom.sampleHoverLines(metaSample).join("\n"), /SRR9 · Pos\. ctrl \(cell line\) · HeLa.*Age 42.*PRJNA1: Test cohort/s);
  });
  check("donorShortLabel keeps selector chips, zero-count chips, and More donors menus compact while hover retains full names", () => {
    const longPrimer = "Illumina PCR Primer (Oligonucleotide sequence copyright 2007-2012 Illumina, Inc. All rights reserved.)";
    const longPaired = "Illumina Paired End PCR Primer 2.0 (Oligonucleotide sequence copyright 2007-2012 Illumina, Inc. All rights reserved.)";
    const longVector = "Cloning vector LAWRIST16 DNA sequence encoding two promoters T7 and T3, a cos site, and neo gene";
    const fosill = "Cloning vector pFosill-3";
    const helitron = "Helitron-8 (castor bean)";
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true },
      { name: "uv_primer", label: longPrimer, kind: "vector", length: 58, circular: false, info: { Vector: longPrimer } },
      { name: "uv_paired", label: longPaired, kind: "vector", length: 61, circular: false, info: { Vector: longPaired } },
      { name: "uv_fosill", label: fosill, kind: "vector", length: 106, circular: false, info: { Vector: fosill } },
      { name: "uv_lawrist", label: longVector, kind: "vector", length: 101, circular: false, info: { Vector: longVector } },
      { name: "te_helitron", label: helitron, kind: "transposon", length: 900, circular: false },
    ];
    const mk = (id, virus, tier = 1, chr = "chr1") => ({
      ...engineCall(id, { tier }), virus, chr, start: 1000 * id, stop: 1000 * id + 300,
      breakpoint: joinFor(1000 * id + 100, { donor_chrom: virus }), joins: [joinFor(1000 * id + 100, { donor_chrom: virus })],
    });
    dom.adopt({
      ...documentOf(NEW_LEGEND, [mk(1, "hpv18", 1), mk(2, "uv_primer", 2), mk(3, "uv_paired", 2), mk(4, "uv_fosill", 2), mk(5, "uv_lawrist", 2), mk(6, "te_helitron", 2, "chr2")]),
      donor: { name: "panel", length: 9000, genes: [], contigs },
    });
    assert.equal(dom.donorShortLabel("hpv18"), "HPV18");
    assert.equal(dom.donorShortLabel("te_helitron"), "Helitron-8 (castor bean)");
    assert.equal(dom.donorShortLabel("uv_primer"), "Illumina PCR Primer");
    assert.equal(dom.donorShortLabel("uv_fosill"), "pFosill-3");
    assert.equal(dom.donorShortLabel("uv_lawrist"), "LAWRIST16");
    assert.ok(dom.donorShortLabel("uv_paired").length <= 24 && dom.donorShortLabel("uv_paired").startsWith("Illumina Paired End PCR"));
    assert.ok(dom.donorHoverLines("uv_primer")[0].includes("copyright 2007-2012 Illumina"), "hover tooltip keeps full name");

    const chips = dom.donorChips({});
    assert.doesNotMatch(chips.textContent, /copyright 2007-2012/i, "chip labels strip verbose copyright text");
    assert.ok(chips.textContent.includes("Illumina PCR Primer") && chips.textContent.includes("pFosill-3"));
    const moreOpts = chips.findAll(n => n.tag === "option" && n.attrs.title);
    assert.ok(moreOpts.length >= 1, "More donors dropdown option carries full name in title");
    assert.ok(moreOpts.every(n => n.textContent.length < 40), "More donors dropdown option displays compact text");
    const filteredChips = dom.donorChips({ chr: "chr2" });
    const zeroChips = filteredChips.findAll(n => (n.attrs.class ?? "").includes("chip zero"));
    assert.ok(zeroChips.length > 0 && zeroChips.every(n => !("title" in n.attrs)), "zero-count donor chips omit native title so #tip is not shadowed");
  });
  check("screen_v3 categories (bacterial_te, shared_te, control), repeat cautions, and cohort_target render cleanly", () => {
    const contigs = [
      { name: "is1", label: "IS1", kind: "bacterial_te", length: 768, circular: false, info: { Family: "IS1" } },
      { name: "is630", label: "IS630", kind: "shared_te", length: 1159, circular: false, info: { Family: "IS630" } },
      { name: "ctrl_Ac", label: "Ac", kind: "control", length: 4565, circular: false, info: { Organism: "Zea mays" } },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "is1", outside_known_human_te: true, breakpoint: joinFor(1100, { donor_chrom: "is1" }), joins: [joinFor(1100, { donor_chrom: "is1" })] },
        { ...engineCall(2, { tier: 3, held: 1, flags: [flag("known_human_te_site", "Inside Tigger1")] }), virus: "is630", human_repeat: { name: "Tigger1", family: "DNA/TcMar-Tigger", distance: 0, inside: true }, breakpoint: joinFor(2100, { donor_chrom: "is630" }), joins: [joinFor(2100, { donor_chrom: "is630" })] },
        { ...engineCall(3, { tier: 1, flags: [flag("negative_control", "Control")] }), virus: "ctrl_Ac", is_control: true, breakpoint: joinFor(3100, { donor_chrom: "ctrl_Ac" }), joins: [joinFor(3100, { donor_chrom: "ctrl_Ac" })] },
      ]),
      meta: { tiers: NEW_LEGEND, calling: { alpha: 0.05 }, annotated: true, finished: false, cohort_target: 300 },
      donor: { name: "screen_v3", length: 6492, genes: [], contigs },
    });
    assert.match(dom.donorHoverLines("is1").join("\n"), /Bacterial-only/);
    assert.match(dom.donorHoverLines("is630").join("\n"), /Shared bacterial & human TE/);
    assert.match(dom.donorHoverLines("ctrl_Ac").join("\n"), /Negative control/);
    const tBact = dom.TRANSFERS.find(t => t.id === 1);
    const tShared = dom.TRANSFERS.find(t => t.id === 2);
    const tCtrl = dom.TRANSFERS.find(t => t.id === 3);
    assert.equal(tBact.v.checks.states[7], "pass", "bacterial_te passes clean check");
    assert.equal(tShared.v.checks.states[7], "fail", "known_human_te_site fails clean check");
    assert.equal(tCtrl.v.checks.states[7], "fail", "negative_control fails clean check");
    assert.equal(dom.cautionWord("known_human_te_site"), "known human TE site");
    assert.equal(dom.cautionWord("negative_control"), "negative control");
    assert.match(dom.datasetLine().textContent, /1 \/ 300 WGS/, "datasetLine shows Cohort done / 300 WGS");
  });
  check("donorFamily, kindChips enriched tips, bio-only filter, no duplicate insights-strip, and By family overview tab work with exact counts", () => {
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true },
      { name: "phage_mu", label: "phage_mu", kind: "virus", length: 36717, circular: false, info: { Phage: "true" } },
      { name: "is6110", label: "IS6110", kind: "bacterial_te", length: 1360, circular: false, info: { Family: "IS3" } },
      { name: "is630", label: "IS630", kind: "shared_te", length: 1159, circular: false, info: { Family: "IS630" } },
      { name: "uv_ill", label: "Illumina PCR Primer", kind: "vector", length: 58, circular: false },
      { name: "vec_puc", label: "Cloning vector pUC19", kind: "vector", length: 2686, circular: true },
      { name: "ctrl_Ac", label: "Ac", kind: "control", length: 4565, circular: false, info: { Organism: "Zea mays" } },
    ];
    const mk = (id, virus, gene = "MYC", tier = 1, extra = {}) => ({
      ...engineCall(id, { tier }), virus, genes: gene, where: "intron", chr: "chr1",
      start: 1000 * id, stop: 1000 * id + 300, samples: ["S1"], n_samples: 1,
      breakpoint: joinFor(1000 * id + 100, { donor_chrom: virus }), joins: [joinFor(1000 * id + 100, { donor_chrom: virus })],
      ...extra,
    });
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        mk(1, "hpv18", "MYC", 1),
        mk(2, "is6110", "TP53", 1, { outside_known_human_te: true }),
        mk(3, "is630", "BRCA1", 1, { outside_known_human_te: true }),
        mk(4, "uv_ill", "GAPDH", 2),
        mk(5, "ctrl_Ac", "ACTB", 2),
      ]),
      donor: { name: "screen_v3", length: 50000, genes: [], contigs },
    });
    assert.equal(dom.donorFamily("phage_mu"), "Bacteriophages");
    assert.equal(dom.donorFamily("is6110"), "IS3");
    assert.equal(dom.donorFamily("uv_ill"), "Sequencing primers & adapters");
    assert.equal(dom.donorFamily("vec_puc"), "Cloning & expression vectors");
    assert.equal(dom.donorFamily("ctrl_Ac"), "Negative controls");

    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("kind=bio"))), 3);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("kind=bacterial_te"))), 1);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("family=IS3"))), 1);
    const kc = dom.kindChips({});
    assert.ok(kc && kc.textContent.includes("Biological only") && kc.textContent.includes("Bacterial-only TEs"));
    const tipByKind = k => readTip(kc.findAll(n => n.attrs["data-val"] === k)[0]);
    assert.match(tipByKind("virus"), /Human viruses & bacteriophages.*1 donor · 1 sample/);
    assert.match(tipByKind("bacterial_te"), /Transposons found only in bacteria.*1 family · 1 sample/);
    assert.match(tipByKind("shared_te"), /Transposons shared between bacteria & humans.*1 no TE in RM · 0 inside/i);
    assert.match(tipByKind("vector"), /decoy sink \(1 vector\)/);
    assert.match(tipByKind("control"), /1 hit — check artifact/);

    dom.overviewState.tab = "families"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({});
    assert.equal(ov.findAll(n => (n.attrs.class ?? "").includes("insights-strip")).length, 0, "no duplicate insights-strip in overviewBlock");
    assert.ok(ov.textContent.includes("IS3") && ov.textContent.includes("Sequencing primers & adapters"), "By family tab lists families");
    for (const link of ov.findAll(n => n.attrs["data-count"] != null && n.attrs["data-list"] === "insertions" && n.attrs.href)) {
      const [, q = ""] = link.attrs.href.split("?");
      assert.equal(Number(link.attrs["data-count"]), dom.count(dom.filterFrom(new URLSearchParams(q))), `count mismatch on ${link.attrs.href}`);
    }
  });
  check("heatmap row labels separate gene name from sample count and geneHoverLines returns HGNC/fallback + locus context", () => {
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true },
      { name: "hbv", label: "hbv", kind: "virus", length: 3215, circular: true },
    ];
    const baseCall = (id, gene, extra = {}) => ({
      ...engineCall(id, { tier: 1 }), virus: "hpv18", genes: gene, where: "intron", chr: "chr8",
      start: 127000000 + id * 1000, stop: 127000300 + id * 1000, samples: ["S1", "S2", "S3", "S4"], n_samples: 4,
      breakpoint: joinFor(127000100 + id * 1000, { donor_chrom: "hpv18" }), joins: [joinFor(127000100 + id * 1000, { donor_chrom: "hpv18" })],
      ...extra,
    });
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        baseCall(1, "PCAT1", { gene_models: [{ name: "PCAT1", start: 127000000, end: 127010000, strand: "+", exons: [[127000000, 127000500], [127009000, 127010000]] }] }),
      ]),
      donor: { name: "screen_v3", length: 7857, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr8", 145138636]] },
      samples: ["S1", "S2", "S3", "S4"].map(name => ({ name, stage: "done" })),
      gene_info: { PCAT1: { name: "prostate cancer associated transcript 1", type: "RNA, long non-coding", location: "8q24.21", group: "MYC locus lncRNA" } },
    });
    dom.overviewState.tab = "heatmap"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({});
    const ths = ov.findAll(n => n.tag === "th" && n.attrs.class === "hm-row" && n.textContent.includes("HPV18"));
    assert.equal(ths.length, 1);
    assert.ok(ths[0].textContent.includes("HPV18 1"), `expected gap between donor and call count, got ${JSON.stringify(ths[0].textContent)}`);
    assert.ok(ov.findAll(n => n.tag === "th" && (n.attrs.class ?? "").includes("hm-col") && n.textContent.includes("PCAT1")).length === 1, "PCAT1 rendered as gene column header");
    const tip = dom.geneHoverLines("PCAT1").join("\n");
    assert.match(tip, /PCAT1 — prostate cancer associated transcript 1/);
    assert.match(tip, /RNA, long non-coding · 8q24\.21/);
    assert.match(tip, /chr8:127,000,000–127,010,000/);
    assert.match(tip, /1 putative insertion in 4 samples/);
    assert.match(tip, /Donors: HPV18/);
    // Fallback without DOC.gene_info
    dom.adopt({ ...documentOf(NEW_LEGEND, [baseCall(1, "CASC19")]), donor: { name: "screen_v3", length: 7857, genes: [], contigs }, samples: [{ name: "S1", stage: "done" }] });
    assert.match(dom.geneHoverLines("CASC19").join("\n"), /CASC19 — cancer susceptibility 19/);
  });
  check("O(1) donorKey/donorFromKey disambiguate duplicate labels, ofMap keeps kind/family, and kindDot/statusTag render cleanly", () => {
    const contigs = [
      { name: "seq_a", label: "IS1", kind: "bacterial_te", length: 768, circular: false, info: { Family: "IS1" } },
      { name: "seq_b", label: "IS1", kind: "bacterial_te", length: 770, circular: false, info: { Family: "IS1" } },
      { name: "seq_s", label: "IS630", kind: "shared_te", length: 1159, circular: false, info: { Family: "IS630" } },
      { name: "seq_v", label: "pUC19", kind: "vector", length: 2686, circular: true },
      { name: "seq_c", label: "Ac", kind: "control", length: 4565, circular: false },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "seq_a", outside_known_human_te: true, breakpoint: joinFor(1100, { donor_chrom: "seq_a" }), joins: [joinFor(1100, { donor_chrom: "seq_a" })] },
        { ...engineCall(2, { tier: 3, held: 1, flags: [flag("known_human_te_site", "Inside")] }), virus: "seq_s", human_repeat: { inside: true }, breakpoint: joinFor(2100, { donor_chrom: "seq_s" }), joins: [joinFor(2100, { donor_chrom: "seq_s" })] },
        { ...engineCall(3, { tier: 2 }), virus: "seq_v", breakpoint: joinFor(3100, { donor_chrom: "seq_v" }), joins: [joinFor(3100, { donor_chrom: "seq_v" })] },
        { ...engineCall(4, { tier: 1 }), virus: "seq_c", is_control: true, breakpoint: joinFor(4100, { donor_chrom: "seq_c" }), joins: [joinFor(4100, { donor_chrom: "seq_c" })] },
      ]),
      donor: { name: "screen_v3", length: 9948, genes: [], contigs },
    });
    assert.equal(dom.donorKey("seq_a"), "seq_a", "duplicate label uses contig name");
    assert.equal(dom.donorKey("seq_b"), "seq_b", "duplicate label uses contig name");
    assert.equal(dom.donorKey("seq_s"), "IS630", "unique label uses label");
    assert.equal(dom.donorFromKey("seq_b"), "seq_b");
    assert.equal(dom.donorFromKey("is630"), "seq_s", "case-insensitive lookup works");
    assert.equal(dom.donorFromKey("missing_xyz"), null);
    const keptMap = dom.ofMap({ tier: "all", kind: "bacterial_te", family: "IS1", chr: "chr1", sample: "S1" });
    same([keptMap.kind, keptMap.family, keptMap.sample, keptMap.chr], ["bacterial_te", "IS1", "S1", ""]);
    assert.equal(dom.kindDot("bacterial_te").attrs.class, "kdot k-bacterial_te");
    assert.equal(dom.statusTag(dom.TRANSFERS.find(t => t.id === 1)).textContent, "No TE in RepeatMasker");
    assert.equal(dom.statusTag(dom.TRANSFERS.find(t => t.id === 2)).textContent, "Known human TE");
    assert.equal(dom.statusTag(dom.TRANSFERS.find(t => t.id === 3)).textContent, "Vector");
    assert.equal(dom.statusTag(dom.TRANSFERS.find(t => t.id === 4)).textContent, "Neg. control");
  });
  check("Loop 2 adds crosshair data-col, omits ic-bar, renders SVG family bars, and chromosome hotspot shading with data-chr", () => {
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true },
      { name: "is6110", label: "IS6110", kind: "bacterial_te", length: 1360, circular: false, info: { Family: "IS3" } },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hpv18", genes: "MYC", chr: "chr1", start: 1000, stop: 1300, samples: ["S1"], n_samples: 1, breakpoint: joinFor(1100, { donor_chrom: "hpv18" }), joins: [joinFor(1100, { donor_chrom: "hpv18" })] },
        { ...engineCall(2, { tier: 3 }), virus: "hpv18", genes: "MYC", chr: "chr1", start: 5000, stop: 5300, samples: ["S2"], n_samples: 1, breakpoint: joinFor(5100, { donor_chrom: "hpv18" }), joins: [joinFor(5100, { donor_chrom: "hpv18" })] },
        { ...engineCall(3, { tier: 2 }), virus: "is6110", genes: "TP53", chr: "chr2", start: 2000, stop: 2300, samples: ["S1"], n_samples: 1, breakpoint: joinFor(2100, { donor_chrom: "is6110" }), joins: [joinFor(2100, { donor_chrom: "is6110" })] },
      ]),
      donor: { name: "screen_v3", length: 9217, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr2", 242193529]] },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }],
      hotspots: [{ chr: "chr1", start: 1000, stop: 5300, transfers: [1, 2] }],
    });
    dom.overviewState.tab = "heatmap"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({ tier: "all" });
    assert.equal(ov.findAll(n => (n.attrs.class ?? "").includes("ic-bar")).length, 0, "no unused insight tier mini-bars in overviewBlock");
    assert.ok(ov.findAll(n => n.tag === "th" && n.attrs["data-col"] === "0").length >= 1, "heatmap column header carries data-col");
    assert.ok(ov.findAll(n => n.tag === "td" && n.attrs["data-col"] === "0").length >= 1, "heatmap cells carry data-col");
    const stripHost = domContext.document.createElement("div");
    dom.genomeStrip(stripHost, dom.TRANSFERS, "band", { filter: { tier: "all" } });
    assert.equal(stripHost.findAll(n => n.attrs.class === "hotspot-band").length, 1, "band mode shades active hotspot");
    assert.ok(stripHost.findAll(n => n.attrs["data-chr"] === "chr1").length >= 1, "band mode tags chromosome with data-chr");
    dom.genomeStrip(stripHost, dom.TRANSFERS, "tracks", { filter: { tier: "all" } });
    assert.equal(stripHost.findAll(n => n.attrs.class === "hotspot-band").length, 1, "tracks mode shades active hotspot");
    assert.ok(stripHost.findAll(n => n.attrs["data-chr"] === "chr2").length >= 1, "tracks mode tags chromosome with data-chr");
    dom.overviewState.tab = "families";
    const ovFam = dom.overviewBlock({ tier: "all" });
    assert.equal(ovFam.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("family-bars")).length, 1, "By family tab draws SVG family bars");
  });
  check("Loop 3 adds parseAgeYears, cohortSummaryBlock, cohortPaceBlock, and copy-locus row button", () => {
    same([dom.parseAgeYears("42"), dom.parseAgeYears("60-69"), dom.parseAgeYears("18 years"), dom.parseAgeYears("unknown"), dom.parseAgeYears("")], [42, 64.5, 18, null, null]);
    const doc = {
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 2 }), samples: ["S2"], n_samples: 1 },
      ]),
      meta: { tiers: NEW_LEGEND, calling: { alpha: 0.05 }, annotated: true, finished: false, cohort_target: 300 },
      samples: [
        { name: "S1", stage: "done", donor_age: "34", tissue: "blood", study: "PRJNA1", study_title: "Cohort A" },
        { name: "S2", stage: "done", donor_age: "62-66", cell_line: "HeLa", study: "PRJNA1", study_title: "Cohort A" },
        { name: "S3", stage: "waiting", study: "PRJNA2" },
      ],
      run: {
        usage: { seconds: 3600 },
        jobs: [
          { job: "scan", sample: "S1", start: 0, end: 1200, threads: 8 },
          { job: "scan", sample: "S2", start: 200, end: 1800, threads: 8 },
        ],
      },
    };
    dom.adopt(doc);
    const byS = new Map([["S1", [doc.transfers[0]]], ["S2", [doc.transfers[1]]]]);
    const cs = dom.cohortSummaryBlock({}, byS);
    assert.ok(cs && cs.findAll(n => (n.attrs.class ?? "").includes("age-chart")).length === 1, "cohortSummaryBlock renders age chart");
    assert.equal(cs.findAll(n => (n.attrs.class ?? "").includes("age-col")).length, 6, "cohortSummaryBlock renders 6 age columns");
    assert.equal(cs.findAll(n => n.attrs.class === "reg-row").length, 3, "cohortSummaryBlock renders per-group bar rows");
    assert.ok(cs.textContent.includes("Blood / saliva") && cs.textContent.includes("Pos. ctrl (cell line)") && cs.textContent.includes("PRJNA1 (2)"));
    const pace = dom.cohortPaceBlock();
    assert.ok(pace && pace.textContent.includes("2 / 300 WGS") && pace.textContent.includes("2 samples/h") && pace.textContent.includes("Batch ETA") && pace.textContent.includes("Cohort ETA (/300)"));
    const readsCol = dom.insertionColumns({}).find(c => c.key === "reads");
    const cell = readsCol.render(dom.TRANSFERS[0]);
    assert.equal(cell.findAll(n => n.tag === "button" && n.attrs.class === "copy-locus").length, 1, "reads column includes copy-locus button");
  });
  check("Loop 4 adds O(1) common-name/family search, TE pills, depth crosshair, and clickable geneStrip links", () => {
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true, genes: [] },
      { name: "is6110", label: "IS6110", kind: "bacterial_te", length: 1360, circular: false, info: { Family: "IS3" }, genes: [] },
      { name: "p_vec", label: "Cloning vector pUC19", kind: "vector", length: 2686, circular: true, genes: [] },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hpv18", genes: "MYC", chr: "chr8", start: 1000, stop: 1300, samples: ["S1"], n_samples: 1,
          te_fingerprint: { verdict: "canonical_te_insertion", family: "IS3", class: "DNA", termini_ok: true, observed_tsd_bp: 5 },
          gene_models: [{ name: "MYC", start: 500, end: 2500, strand: "+", exons: [[600, 900], [1800, 2200]] }],
          breakpoint: joinFor(1100, { donor_chrom: "hpv18" }), joins: [joinFor(1100, { donor_chrom: "hpv18" })] },
        { ...engineCall(2, { tier: 2 }), virus: "is6110", genes: "TP53", chr: "chr17", start: 2000, stop: 2300, samples: ["S1"], n_samples: 1,
          te_fingerprint: { verdict: "terminus_matched", family: "IS3", class: "DNA", termini_ok: true },
          breakpoint: joinFor(2100, { donor_chrom: "is6110" }), joins: [joinFor(2100, { donor_chrom: "is6110" })] },
        { ...engineCall(3, { tier: 3 }), virus: "p_vec", genes: "", chr: "chr1", start: 3000, stop: 3300, samples: ["S1"], n_samples: 1,
          breakpoint: joinFor(3100, { donor_chrom: "p_vec" }), joins: [joinFor(3100, { donor_chrom: "p_vec" })] },
      ]),
      donor: { name: "screen_v3", length: 11903, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr8", 145138636], ["chr17", 83257441]] },
      samples: [{ name: "S1", stage: "done", study: "PRJNA99", cell_line: "HeLa" }],
    });
    const byCommon = dom.searchAll("papillomavirus");
    assert.ok(byCommon.some(r => r.kind === "Donor" && r.label === "HPV18" && r.count === 1), "search finds HPV18 by common name");
    const byFam = dom.searchAll("IS3");
    assert.ok(byFam.some(r => r.kind === "Family" && r.label === "IS3" && r.count === 1), "search finds IS3 family");
    const byCell = dom.searchAll("HeLa");
    assert.ok(byCell.some(r => r.kind === "Sample" && r.label === "S1" && r.count === 2), "search finds sample by cell line");
    assert.equal(dom.statusTag(dom.TRANSFERS.find(t => t.id === 1)).textContent, "TSD + TIR ✓");
    assert.equal(dom.statusTag(dom.TRANSFERS.find(t => t.id === 2)).textContent, "TIR/LTR end");
    const trackHost = domContext.document.createElement("div");
    dom.donorTrack(trackHost, { contig: contigs[0], depth: { bin: 1000, mean: [1, 5, 3, 2] } });
    assert.equal(trackHost.findAll(n => n.attrs.class === "depth-cursor").length, 1, "donorTrack renders depth crosshair");
    assert.equal(trackHost.findAll(n => n.attrs.class === "depth-hit").length, 1, "donorTrack renders depth hit zone");
    const geneHost = domContext.document.createElement("div");
    dom.geneStrip(geneHost, dom.TRANSFERS.find(t => t.id === 1));
    assert.equal(geneHost.findAll(n => n.tag === "a" && n.attrs.class === "gene-link").length, 1, "geneStrip wraps gene model in clickable link");
  });
  check("Loop 5 adds Signal & Cautions overview tab, TE termini/TSD diagram, and read-support composition strip", () => {
    const contigs = [
      { name: "is6110", label: "IS6110", kind: "bacterial_te", length: 1360, circular: false, info: { Family: "IS3" }, genes: [] },
      { name: "p_vec", label: "pUC19", kind: "vector", length: 2686, circular: true, genes: [] },
    ];
    const locus = {
      key: "S1:1", id: 1, chr: "chr1", start: 1000, stop: 1300, sample: "S1", pairs: 3, fragments: 2, split: 1, discordant: 2, shared: 0, significant: true, log10_e: -20,
      breakpoints: [joinFor(1100, { donor_chrom: "is6110" })],
      detail: [
        [0, "S1.1", [[1000, 1055, 0, 94, "+"]], [[500, 593, 56, 0, "+"]], 3],
        [0, "S1.2", [[700, 849, 0, 0, "+"]], [[520, 669, 0, 0, "+"]], 2],
        [0, "S1.3", [[700, 849, 0, 0, "+"]], [[520, 669, 0, 0, "+"]], 2], // exact duplicate
      ],
      viruses: { is6110: 2 },
    };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1, flags: [flag("short_overhang", "short")] }), virus: "is6110", loci: ["S1:1"], outside_known_human_te: true,
          te_fingerprint: { verdict: "canonical_te_insertion", family: "IS3", class: "DNA", left_at_end: true, right_at_end: false, termini_ok: true, observed_tsd_bp: 5, tsd_seq: "ATGCA", expected_tsd: [3, 5] },
          breakpoint: joinFor(1100, { donor_chrom: "is6110" }), joins: [joinFor(1100, { donor_chrom: "is6110" })] },
        { ...engineCall(2, { tier: 3, flags: [flag("lab_vector", "vector")] }), virus: "p_vec", loci: [],
          breakpoint: joinFor(2100, { donor_chrom: "p_vec" }), joins: [joinFor(2100, { donor_chrom: "p_vec" })] },
      ]),
      donor: { name: "screen_v3", length: 4046, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422]] },
      samples: [{ name: "S1", stage: "done" }],
      loci: [locus],
    });
    dom.overviewState.tab = "signal"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({ tier: "all" });
    assert.equal(ov.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("signal-funnel")).length, 0, "Signal & Cautions omits redundant Evidence tiers funnel SVG");
    assert.ok(!ov.textContent.includes("Evidence tiers"), "Signal & Cautions omits redundant Evidence tiers heading");
    assert.equal(ov.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("signal-cautions")).length, 1, "Signal & Cautions renders top cautions SVG");
    assert.equal(ov.findAll(n => n.attrs.class === "ctx-bar").length, 1, "Signal & Cautions renders context stacked bar");
    assert.ok(ov.findAll(n => n.attrs.class === "ctx-bar")[0].findAll(n => n.tag === "a" && n.attrs.href).length >= 1, "context bar segments link to filters");
    assert.ok(ov.textContent.includes("Biological — no TE in RepeatMasker (1)") && ov.textContent.includes("Lab vectors (1)"));
    assert.ok(ov.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("caution=short_overhang")).length === 1, "caution bar links to caution filter");
    assert.ok(ov.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("kind=vector")).length >= 1, "Lab vectors segment/legend links to kind=vector");

    const rb = dom.readsBlock(dom.readsOf(dom.TRANSFERS.find(t => t.id === 1), "S1"), {
      view: "", at: () => "#/x", href: () => "#/x", key: "test-rs", title: "Reads", genes: [],
    });
    rb.isConnected = true;
    dom.redrawAll();
    assert.equal(rb.findAll(n => n.attrs.class === "rs-bar").length, 1, "readsBlock renders read-support composition strip");
  });
  check("Loop 6 facetCounts and single-pass donorChoices match count(), and studyCountOf renders .stag badge", () => {
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true },
      { name: "is6110", label: "IS6110", kind: "bacterial_te", length: 1360, circular: false, info: { Family: "IS3" } },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1, flags: [flag("shared_junction", "sj")] }), virus: "hpv18", chr: "chr1", genes: "MYC", where: "intron", samples: ["S1", "S2"], n_samples: 2, n_studies: 2, breakpoint: joinFor(1100, { donor_chrom: "hpv18" }), joins: [joinFor(1100, { donor_chrom: "hpv18" })] },
        { ...engineCall(2, { tier: 2 }), virus: "is6110", chr: "chr2", genes: "TP53, MYC", where: "exon", samples: ["S1"], n_samples: 1, breakpoint: joinFor(2100, { donor_chrom: "is6110" }), joins: [joinFor(2100, { donor_chrom: "is6110" })] },
        { ...engineCall(3, { tier: 3, flags: [flag("one_sided", "one")] }), virus: "hpv18", chr: "chr1", genes: "", where: "intergenic", samples: ["S3"], n_samples: 1, breakpoint: joinFor(3100, { donor_chrom: "hpv18" }), joins: [joinFor(3100, { donor_chrom: "hpv18" })] },
      ]),
      donor: { name: "screen_v3", length: 9217, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr2", 242193529]] },
      samples: [{ name: "S1", stage: "done", study: "P1" }, { name: "S2", stage: "done", study: "P2" }, { name: "S3", stage: "done", study: "P3" }],
    });
    const fAll = { tier: "all" };
    for (const [field, val] of [["sample", "S1"], ["sample", "S2"], ["chr", "chr1"], ["chr", "chr2"], ["where", "intron"], ["where", "exon"], ["shared", true], ["caution", "any"], ["caution", "none"], ["caution", "shared_junction"]]) {
      const fast = dom.facetCounts(fAll, field);
      assert.equal(fast.counts.get(String(val)) ?? 0, dom.count({ ...fAll, [field]: val }), `facetCounts mismatch for ${field}=${val}`);
      assert.equal(fast.total, dom.count(fAll));
    }
    const dcIns = dom.donorChoices({ tier: "all" }, "insertions");
    same(dcIns.map(r => [r.name, r.count, r.usual]), [["hpv18", 2, 1], ["is6110", 1, 1]]);
    const dcGenes = dom.donorChoices({ tier: "all" }, "genes");
    same(dcGenes.map(r => [r.name, r.count, r.usual]), [["is6110", 2, 2], ["hpv18", 1, 1]]);
    assert.equal(dom.studyCountOf(dom.TRANSFERS.find(t => t.id === 1)), 2);
    const sCol = dom.insertionColumns({}).find(c => c.key === "sample");
    const rendered = domContext.document.createElement("div");
    rendered.append(...sCol.render(dom.TRANSFERS.find(t => t.id === 1)));
    assert.equal(rendered.findAll(n => n.attrs.class === "s-top").length, 1, "sample cell groups name and depth on one top line");
    assert.equal(rendered.findAll(n => n.attrs.class === "s-more").length, 1, "sample cell shows explicit +N more sample label");
    assert.equal(rendered.findAll(n => n.attrs.class === "s-more")[0].textContent, "+1 more");
    assert.equal(rendered.findAll(n => n.attrs.class === "s-meta").length, 1, "sample cell groups badges inline in .s-meta");
    assert.equal(rendered.findAll(n => n.attrs.class === "stag").length, 0, "omits duplicate multi-study badge when Study column shown");
    const stCol = dom.insertionColumns({}).find(c => c.key === "study");
    const stNode = stCol.render(dom.TRANSFERS.find(t => t.id === 1));
    same(stNode.findAll(n => (n.attrs.class ?? "").includes("st-pill")).map(n => n.textContent), ["P1", "P2"]);
    const noStCell = domContext.document.createElement("div");
    noStCell.append(...dom.insertionColumns({ study: "P1" }).find(c => c.key === "sample").render(dom.TRANSFERS.find(t => t.id === 1)));
    assert.equal(noStCell.findAll(n => n.attrs.class === "stag").length, 1, "keeps multi-study badge when Study column omitted");
    assert.equal(noStCell.findAll(n => n.attrs.class === "stag")[0].textContent, "2 studies");
  });
  check("Loop 7 Evidence Map tab renders scatter SVG with points, alpha line, and accented rings", () => {
    dom.overviewState.tab = "scatter"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({ tier: "all" });
    const svg = ov.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("evidence-scatter"))[0];
    assert.ok(svg, "Evidence Map SVG rendered");
    assert.equal(svg.findAll(n => n.attrs.class === "ev-pt").length, 3, "plots all 3 transfers");
    assert.equal(svg.findAll(n => n.attrs.class === "alpha-line").length, 1, "draws alpha threshold line");
    assert.equal(svg.findAll(n => n.attrs.class === "ev-ring").length, 1, "adds outer ring for 2-study hit");
  });
  check("Loop 8 geneLollipop and genesOverviewStrip render exons, lollipops, region bar, and top-genes bars", () => {
    const contigs = [{ name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true, genes: [] }];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hpv18", genes: "MYC", where: "intron", chr: "chr8", start: 1000, stop: 1200, samples: ["S1", "S2"], n_samples: 2,
          gene_models: [{ name: "MYC", start: 500, end: 3000, strand: "+", exons: [[600, 900], [2000, 2600]] }],
          breakpoint: joinFor(1100, { donor_chrom: "hpv18" }), joins: [joinFor(1100, { donor_chrom: "hpv18" })] },
        { ...engineCall(2, { tier: 2 }), virus: "hpv18", genes: "MYC", where: "exon", chr: "chr8", start: 2100, stop: 2300, samples: ["S1"], n_samples: 1,
          breakpoint: joinFor(2200, { donor_chrom: "hpv18" }), joins: [joinFor(2200, { donor_chrom: "hpv18" })] },
      ]),
      donor: { name: "screen_v3", length: 7857, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr8", 145138636]] },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }],
    });
    const lpHost = domContext.document.createElement("div");
    dom.geneLollipop(lpHost, "MYC", dom.TRANSFERS);
    const lpSvg = lpHost.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("gene-lollipop"))[0];
    assert.ok(lpSvg, "geneLollipop renders SVG");
    assert.equal(lpSvg.findAll(n => n.attrs.class === "lp-exon").length, 2, "draws both exons");
    assert.equal(lpSvg.findAll(n => n.tag === "circle" && !("hidden" in n.attrs)).length, 2, "draws 2 lollipop dots");
    const strip = dom.genesOverviewStrip({ tier: "all" }, [{ gene: "MYC", rows: dom.TRANSFERS, samples: 2, best: 1 }], new Map([["intron", 1], ["exon", 1]]), [{ spot: { chr: "chr8" } }]);
    assert.equal(strip.findAll(n => n.attrs.class === "reg-bar").length, 1, "renders region stacked bar");
    assert.equal(strip.findAll(n => n.attrs.class === "reg-row").length, 2, "renders region breakdown rows");
    assert.equal(strip.findAll(n => n.attrs.class === "reg-stats").length, 1, "renders region summary footer");
    assert.equal(strip.findAll(n => (n.attrs.class ?? "").includes("top-genes-chart")).length, 1, "renders top genes HTML chart");
    assert.equal(strip.findAll(n => n.attrs.class === "tg-row").length, 1, "renders top genes rows");
  });
  check("Loop 9 adds drawPile crosshair & human gene links, pairTable reach column, joinBalanceStrip, and qcSummaryFacts", () => {
    const contigs = [{ name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true, genes: [] }];
    const locus = {
      key: "S1:1", id: 1, chr: "chr8", start: 1000, stop: 1300, sample: "S1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, significant: true, log10_e: -20,
      breakpoints: [joinFor(1100, { donor_chrom: "hpv18" })],
      detail: [[0, "S1.1", [[1000, 1055, 0, 94, "+"]], [[500, 593, 56, 0, "+"]], 3]],
      viruses: { hpv18: 1 },
    };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "hpv18", chr: "chr8", loci: ["S1:1"], breakpoint: joinFor(1100, { donor_chrom: "hpv18" }), joins: [joinFor(1100, { donor_chrom: "hpv18" })] }]),
      donor: { name: "screen_v3", length: 7857, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr8", 145138636]] },
      samples: [
        { name: "S1", stage: "done", sequenced: 10_000_000, q30: 0.92, duplication: 0.08, insert_peak: 350, viral_fraction: 1e-4, alone: 5 },
        { name: "S2", stage: "done", sequenced: 12_000_000, q30: 0.90, duplication: 0.12, insert_peak: 340, viral_fraction: 2e-4, alone: 7 },
      ],
      loci: [locus],
    });
    const reads = dom.readsOf(dom.TRANSFERS[0], "S1");
    const pileHost = domContext.document.createElement("div");
    dom.drawPile(pileHost, reads, reads.pairs, "human", { genes: [{ name: "MYC", start: 900, end: 1400, strand: "+", exons: [[950, 1050]] }], whole: reads.pairs });
    assert.equal(pileHost.findAll(n => n.attrs.class === "depth-cursor").length, 1, "drawPile renders depth crosshair");
    assert.equal(pileHost.findAll(n => n.attrs.class === "depth-hit").length, 1, "drawPile renders depth hit zone");
    assert.equal(pileHost.findAll(n => n.tag === "a" && n.attrs.class === "gene-link").length, 1, "drawPile wraps human gene in clickable link");
    const pt = dom.pairTable(reads, reads.pairs);
    assert.ok(pt.textContent.includes("Reach (H / D)") && pt.textContent.includes("56 / 94 bp"), "pairTable displays H/D reach");
    const jb = dom.joinBalanceStrip([{ orientation: "+", flank: "L" }, { orientation: "-", flank: "R" }, { orientation: "+", flank: "L" }]);
    assert.ok(jb && jb.textContent.includes("Forward (+) (2)") && jb.textContent.includes("Reversed (−) (1)") && jb.textContent.includes("Left end (L) (2)"));
    const qc = dom.qcSummaryFacts(dom.TRANSFERS.length ? [{ name: "S1", sequenced: 10_000_000, q30: 0.92, duplication: 0.08, insert_peak: 350 }, { name: "S2", sequenced: 12_000_000, q30: 0.90, duplication: 0.12, insert_peak: 340 }] : [], []);
    assert.ok(qc.textContent.includes("Total sequenced") && qc.textContent.includes("Median Q30") && qc.textContent.includes("0 of 2"));
  });
  check("Loop 10 adds insertionsBed export, gcPercent, and findMotifHits (forward, reverse complement, palindrome)", () => {
    const contigs = [
      { name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true, genes: [] },
      { name: "hbv", label: "hbv", kind: "virus", length: 3215, circular: true, genes: [] },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hpv18", genes: "MYC", chr: "chr8", start: 1001, stop: 1200, orientation: "+", breakpoint: joinFor(1100, { donor_chrom: "hpv18" }), joins: [joinFor(1100, { donor_chrom: "hpv18" })] },
        { ...engineCall(2, { tier: 3 }), virus: "hpv18", genes: "", chr: "chr1", start: 500, stop: 500, orientation: null, breakpoint: null, joins: [] },
      ]),
      donor: { name: "screen_v3", length: 7857, genes: [], contigs },
    });
    const bed = dom.insertionsBed(dom.TRANSFERS, "TestRun").trim().split("\n");
    assert.equal(bed[0], 'track name="TestRun" description="Wallaby putative insertions (PA=Pass, ST=Sub-threshold, AM=Ambiguous, CP=Compartment, CT=Control, AR=Artifact)" useScore=1');
    assert.equal(bed[1], "chr8\t1000\t1200\tL1|HPV18|MYC|T1\t1000\t+");
    assert.equal(bed[2], "chr1\t499\t500\tL2|HPV18|intergenic|T3\t500\t.");
    assert.equal(dom.gcPercent("GGCCAAATTTNN"), 40);
    assert.equal(dom.gcPercent("NNN"), null);
    same(dom.findMotifHits("ATGCAATGCCAT", "ATG"), [{ pos: 1, end: 3, strand: "+" }, { pos: 6, end: 8, strand: "+" }, { pos: 10, end: 12, strand: "-" }]);
    same(dom.findMotifHits("GAATTCXXGAATTC", "GAATTC"), [{ pos: 1, end: 6, strand: "+" }, { pos: 9, end: 14, strand: "+" }], "palindromic motif is not double-counted");
    same(dom.findMotifHits("ATGCAT", "AT"), [], "motif shorter than 3 bp returns empty");
  });
  check("Age selectors, age filter, correlation stats, and Age Analysis tab render and agree", () => {
    assert.ok(Math.abs(api.parseAgeYears("4 years 7 months") - (4 + 7 / 12)) < 0.01);
    assert.ok(Math.abs(api.parseAgeYears("1Y5M") - (1 + 5 / 12)) < 0.01);
    assert.ok(Math.abs(api.parseAgeYears("5 mos") - (5 / 12)) < 0.01);
    assert.equal(api.parseAgeYears("90+"), 90);
    assert.equal(api.parseAgeYears("40-49"), 44.5);
    assert.equal(api.parseAgeYears("newborn"), 0);
    assert.equal(api.parseAgeYears("0"), null);
    assert.equal(api.parseAgeYears("2500 BP"), null);
    assert.equal(api.ageMatches(65, "60-79"), true);
    assert.equal(api.ageMatches(80, "60-79"), false);
    assert.equal(api.ageMatches(80, "80+"), true);
    assert.equal(api.ageMatches(null, "unknown"), true);
    assert.equal(api.ageMatches(null, "known"), false);

    const samples = [
      { name: "S1", stage: "done", donor_age: "12", donor_age_years: 12, sequenced: 300_000_000, study: "P1" },
      { name: "S2", stage: "done", donor_age: "28", donor_age_years: 28, sequenced: 300_000_000, study: "P1" },
      { name: "S3", stage: "done", donor_age: "45", donor_age_years: 45, sequenced: 300_000_000, study: "P2" },
      { name: "S4", stage: "done", donor_age: "66", donor_age_years: 66, sequenced: 300_000_000, study: "P2" },
      { name: "S5", stage: "done", donor_age: "74", donor_age_years: 74, sequenced: 300_000_000, study: "P3" },
      { name: "S6", stage: "done", donor_age: "84", donor_age_years: 84, sequenced: 300_000_000, study: "P3" },
      { name: "S7", stage: "done", study: "P4" },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "is6110", samples: ["S4"], n_samples: 1, chr: "chr1" },
        { ...engineCall(2, { tier: 1 }), virus: "is6110", samples: ["S5"], n_samples: 1, chr: "chr1" },
        { ...engineCall(3, { tier: 2 }), virus: "is6110", samples: ["S5"], n_samples: 1, chr: "chr2" },
        { ...engineCall(4, { tier: 1 }), virus: "is6110", samples: ["S6"], n_samples: 1, chr: "chr1" },
        { ...engineCall(5, { tier: 1 }), virus: "is6110", samples: ["S6"], n_samples: 1, chr: "chr3" },
        { ...engineCall(6, { tier: 2 }), virus: "is6110", samples: ["S6"], n_samples: 1, chr: "chr4" },
        { ...engineCall(7, { tier: 1 }), virus: "is6110", samples: ["S7"], n_samples: 1, chr: "chr1" },
      ]),
      donor: { name: "screen_v3", length: 5000, genes: [], contigs: [{ name: "is6110", label: "IS6110", kind: "bacterial_te", length: 1360, circular: false, genes: [] }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 100000], ["chr2", 100000], ["chr3", 100000], ["chr4", 100000]] },
      samples,
    });
    assert.equal(dom.count({ age: "60-79" }), 3);
    assert.equal(dom.count({ age: "80+" }), 3);
    assert.equal(dom.count({ age: "unknown" }), 1);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("age=60-79"))), 3);
    const chips = dom.ageChips({ age: "60-79" }, dom.listHref);
    assert.equal(chips.attrs["aria-label"], "Donor age");
    assert.equal(chips.findAll(n => n.attrs["data-val"] === "60-79" && n.attrs["aria-current"] === "true" && n.textContent.includes("3") && n.attrs["data-count"] === undefined).length, 1);
    assert.equal(dom.ageChips({}, dom.listHref).findAll(n => n.attrs["data-val"] === "60-79" && n.attrs["data-count"] === "3").length, 1);
    const sChips = dom.ageChips({ age: "80+" }, f => `#/samples?age=${f.age}`, "samples");
    assert.ok(sChips && /80\+\s*1/.test(sChips.textContent));
    const cs = dom.cohortSummaryBlock({ age: "80+" }, new Map([["S6", [1, 2, 3]]]));
    assert.equal(cs.findAll(n => n.attrs.role === "button").length, 6, "cohortSummaryBlock makes all 6 age bars clickable");
    assert.ok(cs.textContent.includes("Open Ageing tab"));

    dom.overviewState.tab = "age"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({ tier: "all" });
    assert.ok(ov.textContent.includes("Open Ageing tab"), "Overview age tab links to #/ageing instead of pooled scatter");
  });
  check("Live status.json telemetry updates #/run readings, KPI usage, active jobs, and charts across gaps", () => {
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [{ name: "S1", stage: "scanning" }],
      run: { threads: 32, memory_gb: 30, scan_threads: 5, jobs: [], usage: {}, telemetry: [{ t: 6.6, cpu: 3.5, memory_gb: 3.0, cores: [10, 0] }] },
    });
    dom.setLiveTelemetry([
      { t: 1800, cpu: 20, memory_gb: 12.0, gpu: 12, gpu_memory_gb: 4.1, read_mb_s: 5, write_mb_s: 2, cores: [80, 20] },
      { t: 1805, cpu: 24, memory_gb: 12.5, gpu: 12, gpu_memory_gb: 4.1, read_mb_s: 8, write_mb_s: 1, cores: [90, 30] },
      { t: 1810, cpu: 22, memory_gb: 12.2, gpu: 12, gpu_memory_gb: 4.1, read_mb_s: 4, write_mb_s: 0, cores: [85, 25] },
    ]);
    dom.setLiveStages(new Map([["S1", { stage: "scanning", since: 1700 }]]));
    const merged = dom.effectiveRunReadings();
    assert.equal(merged.length, 4);
    assert.equal(merged.at(-1).t, 1810);
    const used = dom.effectiveRunUsage(merged);
    assert.equal(used.seconds, 1803.4);
    assert.equal(used.gpu_mean, 12);
    assert.equal(used.gpu_memory_peak_gb, 4.1);
    assert.ok(used.cpu_mean > 15 && used.memory_peak_gb === 12.5);
    const jobs = dom.effectiveRunJobs(merged);
    assert.equal(jobs.length, 1);
    assert.equal(jobs[0].sample, "S1");
    assert.equal(jobs[0].start, 1700);
    assert.equal(jobs[0].end, 1810);
    const tiles = dom.usageTiles(merged, used);
    assert.ok(tiles.textContent.includes("12%") && tiles.textContent.includes("30:03"));
    const charts = dom.runCharts(merged, jobs, used);
    assert.ok(charts && charts.findAll(n => n.tag === "svg").length >= 3);
    dom.setLiveTelemetry([]);
    dom.setLiveStages(new Map());
  });
  check("multi-contig part[5], 5-element multi-contig chimeric rescue, tiny distant human hit tolerance, and joinDonor header", () => {
    const contigs = [
      { name: "Tn3", label: "Tn3", kind: "bacterial_te", length: 4957, circular: false, genes: [] },
      { name: "JQ692169.1", label: "pT2_SB", kind: "vector", length: 7000, circular: true, genes: [] },
      { name: "L09137.2", label: "pUC19", kind: "vector", length: 2686, circular: true, genes: [] },
    ];
    const bp = { flank: "L", recipient: 1054, donor: 6455, donor_chrom: "JQ692169.1", orientation: "+", fragments: 8, split: 6, clipped: 0, reach: [70, 80] };
    // (a) 6-element donor part on homologous contig pUC19 + tooltip + table + footnote + joinDonor bar
    const locus6 = {
      key: "S1:1", id: 1, chr: "chr2", start: 900, stop: 1200, sample: "S1", pairs: 3, fragments: 3, split: 2, discordant: 1, shared: 0, significant: true, log10_e: -25,
      breakpoints: [bp], viruses: { Tn3: 5, "JQ692169.1": 3, "L09137.2": 4 },
      detail: [
        // 6-element chimeric read crossing into pUC19 (homologous to pT2_SB)
        [0, "S1.p6", [[1000, 1054, 0, 95, "+"]], [[1500, 1594, 55, 0, "+", "L09137.2"]], 3],
        // 6-element hybrid pair on pUC19 with tiny 20 bp distant supplementary human hit 100 Mb away (c)
        [0, "S1.stray", [[910, 1049, 0, 10, "+"], [100559781, 100559800, 130, 0, "+"]], [[1600, 1749, 0, 0, "+", "L09137.2"]], 2],
        // 6-element hybrid pair on pUC19 with a real 50 bp distant human hit (must STILL be weak)
        [0, "S1.realFar", [[910, 1049, 0, 10, "+"], [100559751, 100559800, 100, 0, "+"]], [[1600, 1749, 0, 0, "+", "L09137.2"]], 2],
      ],
    };
    // (b) 5-element legacy multi-contig locus (no part[5])
    const locus5 = {
      key: "S1:2", id: 2, chr: "chr2", start: 900, stop: 1200, sample: "S1", pairs: 3, fragments: 3, split: 2, discordant: 1, shared: 0, significant: true, log10_e: -25,
      breakpoints: [bp], viruses: { Tn3: 5, "JQ692169.1": 3 },
      detail: [
        // chimeric read at exact human join (1054) whose 5-element donor coords (1500-1594) are on Tn3, far from pT2_SB:6455
        [0, "S1.legChim", [[1000, 1054, 0, 95, "+"]], [[1500, 1594, 55, 0, "+"]], 3],
        // chimeric read with short 24 bp donor overhang -> must still be weak
        [0, "S1.legShort", [[1000, 1054, 0, 95, "+"]], [[1500, 1523, 55, 71, "+"]], 3],
        // chimeric read with tiny 20 bp distant human hit 100 Mb away -> ignored
        [0, "S1.legStray", [[1000, 1054, 0, 95, "+"], [100559781, 100559800, 130, 0, "+"]], [[6455, 6549, 55, 0, "+"]], 3],
      ],
    };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 3, held: 1 }), virus: "Tn3", chr: "chr2", loci: ["S1:1"], breakpoint: bp, joins: [bp] },
        { ...engineCall(2, { tier: 3, held: 1 }), virus: "Tn3", chr: "chr2", loci: ["S1:2"], breakpoint: bp, joins: [bp] },
      ]),
      donor: { name: "screen_v3", length: 14643, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr2", 242193529]] },
      loci: [locus6, locus5],
    });
    // Also mirror contigs in api context to test placePair/weakness/pairLines directly
    const r6 = dom.readsOf(dom.TRANSFERS.find(t => t.id === 1), "S1"), f6 = dom.frameOf(r6);
    assert.equal(f6.joinDonor, "JQ692169.1");
    assert.equal(f6.length, 7000);
    assert.equal(f6.circular, true);
    const head = dom.genomeHead(dom.layoutOf(r6.pairs, f6, 800), f6, r6);
    assert.ok(head.textContent.includes("pT2_SB") && head.textContent.includes("6,455"), "genomeHead displays joinDonor label beside its coordinate");
    assert.ok(!head.textContent.includes("Tn3"), "genomeHead does not label pT2_SB:6,455 as Tn3");

    dom.clearDraws();
    const rb6 = dom.readsBlock(r6, { view: "", at: () => "#/x", href: () => "#/x", key: "mc6", title: "Reads", genes: [] });
    rb6.isConnected = true; dom.redrawAll(); rb6.isConnected = false;
    assert.doesNotMatch(rb6.textContent, /the results do not say which/, "6-element multi-contig footnote does not say results omit contig");
    assert.match(rb6.textContent, /pUC19|pT2_SB/);
    // S1.p6 and S1.stray are strong (2), S1.realFar is weak (1)
    assert.match(rb6.textContent, /1 weak read/);
    const pt6 = dom.pairTable(r6, r6.pairs);
    assert.ok(pt6.textContent.includes("pUC19:1,500–1,594"), "pairTable names part[5] donor contig");

    const r5 = dom.readsOf(dom.TRANSFERS.find(t => t.id === 2), "S1");
    dom.clearDraws();
    const rb5 = dom.readsBlock(r5, { view: "", at: () => "#/x", href: () => "#/x", key: "mc5", title: "Reads", genes: [] });
    rb5.isConnected = true; dom.redrawAll(); rb5.isConnected = false;
    assert.match(rb5.textContent, /pUC19|pT2_SB|Tn3/);
    // S1.legChim and S1.legStray are strong (2), S1.legShort is weak (1)
    assert.match(rb5.textContent, /1 weak read/);

    // Direct api checks on placePair, weakness, and pairLines for (a), (b), (c)
    const apiReads6 = api.readsFrom([locus6], { best: bp, donor: "Tn3" }), apiFrame6 = api.frameOf(apiReads6);
    const placedP6 = api.placePair(apiReads6.pairs[0], apiFrame6);
    const dPart = placedP6.find(p => p.genome === "donor");
    assert.equal(dPart.zone, "far");
    assert.equal(dPart.otherContig, "L09137.2");
    assert.equal(api.weakness(apiReads6.pairs[0], apiFrame6), "", "otherContig donor match is not weak when sure and reach >= 35");
    assert.equal(api.weakness(apiReads6.pairs[1], apiFrame6), "", "tiny 20 bp distant human hit ignored when primary near-join human match exists");
    assert.equal(api.weakness(apiReads6.pairs[2], apiFrame6), `a match of the pair reaches more than ${api.REACH} bases from the join`, "50 bp distant human hit is still weak");
    assert.equal(apiReads6.pairs[0].cross.donorChrom, "L09137.2", "crossOf carries donorChrom from part[5]");

    const apiReads5 = api.readsFrom([locus5], { best: bp, donor: "Tn3" }), apiFrame5 = api.frameOf(apiReads5);
    assert.equal(api.weakness(apiReads5.pairs[0], apiFrame5), "", "5-element multi-contig chimeric read at exact join is not falsely demoted");
    assert.match(api.weakness(apiReads5.pairs[1], apiFrame5), /only 24 bases/, "short overhang still weak on multi-contig locus");
    assert.equal(api.weakness(apiReads5.pairs[2], apiFrame5), "", "tiny 20 bp distant human hit ignored on chimeric read");
  });
  check("heldText covers artifact-gate causes, mitochondrial caution is not duplicated, unplaced_contig fails clean only via engineCodes, and statusTag matches canonical_transposition", () => {
    const contigs = [
      { name: "hiv1", label: "HIV-1", kind: "virus", length: 9719, circular: false, genes: [] },
      { name: "hadv5", label: "HAdV-5", kind: "virus", length: 35938, circular: false, genes: [] },
      { name: "is1", label: "IS1", kind: "bacterial_te", length: 768, circular: false, genes: [] },
      { name: "pUC19", label: "pUC19", kind: "vector", length: 2686, circular: true, genes: [] },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 3, held: 1, flags: [flag("lab_vector", "Vector")] }), virus: "pUC19", is_vector: true, human_repeat: { inside: true } },
        { ...engineCall(2, { tier: 3, held: 1, flags: [flag("mitochondrial", "On chrM")] }), virus: "hiv1", chr: "chrM" },
        { ...engineCall(3, { tier: 3, held: 2, flags: [flag("unplaced_contig", "On chrUn")] }), virus: "hiv1", chr: "chrUn_GL000220v1" },
        { ...engineCall(4, { tier: 3, held: 1, flags: [flag("low_uniqueness", "Low unique")] }), virus: "hiv1", chr: "chr1" },
        { ...engineCall(5, { tier: 3 }), virus: "hiv1", chr: "chrUn_GL000220v1" }, // old-engine style: no engine unplaced_contig flag
        { ...engineCall(6, { tier: 1 }), virus: "hiv1", human_repeat: { inside: true }, te_fingerprint: { verdict: "canonical_transposition", terminal: "LTR", termini_ok: true, observed_tsd_bp: 5 } },
        { ...engineCall(7, { tier: 1 }), virus: "is1", te_fingerprint: { verdict: "canonical_transposition", terminal: "TIR", termini_ok: true, observed_tsd_bp: 9 } },
        { ...engineCall(8, { tier: 1 }), virus: "hadv5", human_repeat: { inside: true }, te_fingerprint: { verdict: "viral_integration", terminal: "none", termini_ok: null } },
        { ...engineCall(9, { tier: 3, held: 1, flags: [flag("masked_patch", "Masked patch")] }), virus: "hiv1", chr: "chr1" },
        { ...engineCall(10, { tier: 1 }), virus: "is1", te_fingerprint: { verdict: "vector_terminus", terminal: "TIR", termini_ok: true, vector_risk: true } },
      ]),
      donor: { name: "screen_v3", length: 49111, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chrM", 16569], ["chrUn_GL000220v1", 161802]] },
    });
    const byId = id => dom.TRANSFERS.find(t => t.id === id);
    assert.equal(byId(1).v.flags[0].text, "Raw counts matched Tier 1 · Complete, lowered to Tier 3 · Moderate by gates below (reads kept).");
    assert.match(dom.evidenceBalance(byId(1)).againstItems.map(x => x.text).join(" "), /lab vector or plasmid-backbone decoy/);
    assert.match(dom.evidenceBalance(byId(2)).againstItems.map(x => x.text).join(" "), /mitochondrial DNA/);
    assert.match(dom.evidenceBalance(byId(3)).againstItems.map(x => x.text).join(" "), /unplaced, alternate, or decoy scaffold/);
    assert.match(dom.evidenceBalance(byId(4)).againstItems.map(x => x.text).join(" "), /<50% unique/);
    assert.match(dom.evidenceBalance(byId(9)).againstItems.map(x => x.text).join(" "), /short host patch between donor matches/);
    assert.equal(byId(9).v.checks.states[7], "fail", "masked_patch fails clean check when engine emits it");
    assert.equal(dom.cautionWord("masked_patch"), "donor–host–donor patch");

    // (e) mitochondrial caution NOT duplicated when engine emits it
    assert.equal(byId(2).v.flagCodes.filter(c => c === "mitochondrial").length, 1, "mitochondrial flagCode emitted once");
    assert.equal(byId(2).v.flags.filter(f => f.code === "mitochondrial").length, 1, "mitochondrial flag text emitted once");
    assert.equal(byId(2).v.checks.states[7], "fail", "chrM fails clean check");

    // unplaced_contig fails clean ONLY via engineCodes
    assert.equal(byId(3).v.checks.states[7], "fail", "unplaced_contig fails clean check when engine emits it");
    assert.equal(byId(5).v.checks.states[7], "pass", "old-engine chrUn without engine code keeps clean=pass for golden parity");
    assert.equal(dom.cautionWord("mitochondrial"), "mitochondrial DNA");
    assert.equal(dom.cautionWord("unplaced_contig"), "unplaced / decoy scaffold");

    // statusTag fixes
    assert.equal(dom.statusTag(byId(1)).textContent, "Vector", "lab vector shows Vector even inside human repeat");
    assert.equal(dom.statusTag(byId(6)).textContent, "TSD + LTR ✓", "canonical HIV-1 shows TSD + LTR ✓ even inside human repeat");
    assert.equal(dom.statusTag(byId(7)).textContent, "TSD + TIR ✓", "canonical bacterial TE shows TSD + TIR ✓");
    assert.equal(dom.statusTag(byId(8)), null, "non-TE DNA virus inside repeat does not show bogus Known human TE tag");
    assert.equal(dom.statusTag(byId(10)).textContent, "TIR end", "vector_risk terminus still displays structural TIR end pill");
    assert.equal(dom.statusTag(byId(10)).attrs.class, "dtag muted", "vector_risk terminus uses muted pill rather than green ok badge");

    // Help page documents unplaced_contig, masked_patch, artifact gate, split-vote, and WGS depth
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    assert.ok(help.textContent.includes("Unplaced / decoy scaffold") && help.textContent.includes("Donor–host–donor patch") && help.textContent.includes("Artifact & proof gate — 8 traps blocked to Tier 5") && help.textContent.includes("Vector-priority split-vote") && help.textContent.includes("12–18×"));
  });
  check("MECE sample groups classify all 5 labels, filter cohort/control shortcuts, exclude controls from age plot, and wire clipped_mates", () => {
    same(api.SAMPLE_GROUPS.map(g => g.key), ["control_cell_line", "control_primary", "primary_blood", "primary_solid", "primary_tumor"]);
    assert.equal(api.classifySampleGroup({ cell_line: "HeLa", donor_age_years: 31 }), "control_cell_line");
    assert.equal(api.classifySampleGroup({ disease: "HIV-1 infection", description: "positive control" }), "control_primary");
    assert.equal(api.classifySampleGroup({ tissue: "Peripheral blood", donor_age_years: 40 }), "primary_blood");
    assert.equal(api.classifySampleGroup({ tissue: "whole blood", disease: "prostate cancer", donor_age_years: 65 }), "primary_blood");
    assert.equal(api.classifySampleGroup({ tissue: "PBMC", disease: "AML", donor_age_years: 52 }), "primary_tumor");
    assert.equal(api.classifySampleGroup({ tissue: "Normal adjacent tissue", disease: "Wilms tumor", donor_age_years: 7 }), "primary_solid");
    assert.equal(api.classifySampleGroup({ tissue: "Colon", donor_age_years: 55 }), "primary_solid");
    assert.equal(api.classifySampleGroup({ tissue: "Mullerian adenosarcoma", donor_age_years: 60 }), "primary_tumor");
    assert.equal(api.classifySampleGroup({ tissue: "formalin-fixed biopsy (tumoral mass)", disease: "NSCLC", donor_age_years: 63 }), "primary_tumor");
    assert.equal(api.classifySampleGroup({ tissue: "Brain", disease: "Neuroepithelioma", donor_age_years: 14 }), "primary_tumor");

    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), samples: ["S_CTL"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), samples: ["S_HIV"], n_samples: 1 },
        { ...engineCall(3, { tier: 1 }), samples: ["S_BLD"], n_samples: 1 },
        { ...engineCall(4, { tier: 1 }), samples: ["S_SLD"], n_samples: 1 },
        { ...engineCall(5, { tier: 1 }), samples: ["S_TUM"], n_samples: 1 },
        { ...engineCall(6, { tier: 3, held: 2, flags: [flag("clipped_mates", "Double clipped")] }), samples: ["S_BLD"], n_samples: 1 },
      ]),
      samples: [
        { name: "S_CTL", stage: "done", cell_line: "HeLa", donor_age: "31", donor_age_years: 31, study: "PRJ1" },
        { name: "S_HIV", stage: "done", disease: "HIV-1 infection", description: "positive control", study: "PRJ2" },
        { name: "S_BLD", stage: "done", tissue: "whole blood", disease: "prostate cancer", donor_age: "65", donor_age_years: 65, study: "PRJ3" },
        { name: "S_SLD", stage: "done", tissue: "Normal colon", disease: "colorectal cancer", donor_age: "70", donor_age_years: 70, study: "PRJ4" },
        { name: "S_TUM", stage: "done", tissue: "PBMC", disease: "AML", donor_age: "52", donor_age_years: 52, study: "PRJ5" },
        { name: "S_TUM2", stage: "done", tissue: "tumor tissue", donor_age: "58", donor_age_years: 58, study: "PRJ5" },
      ],
    });
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("group=cohort"))), 3);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("group=control"))), 2);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("group=primary_tumor"))), 1);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("group=primary_blood"))), 1);
    assert.equal(dom.count(dom.filterFrom(new URLSearchParams("group=control_cell_line"))), 1);

    const chips = dom.sampleGroupChips({}, f => dom.listHref(f));
    assert.ok(chips && chips.textContent.includes("Cohort only") && chips.textContent.includes("Primary tumor") && chips.textContent.includes("Pos. ctrl (cell line)"));
    const bar = dom.sampleGroupChips({}, f => dom.listHref(f), "samples");
    assert.ok(bar && bar.textContent.includes("Cohort only") && bar.textContent.includes("Blood / saliva") && bar.textContent.includes("Solid tissue"));
    const byS = new Map(dom.TRANSFERS.map(t => [t.v.samples[0], [t]]));
    const cs = dom.cohortSummaryBlock({}, byS);
    assert.equal(cs.findAll(n => n.attrs.class === "reg-row").length, 5, "all 5 sample groups render bar rows");
    assert.ok(cs && cs.textContent.includes("Pos. ctrl (cell line)") && cs.textContent.includes("Pos. ctrl (primary)") && cs.textContent.includes("Blood / saliva") && cs.textContent.includes("Solid tissue") && cs.textContent.includes("Primary tumor") && cs.textContent.includes("1 (17%)") && cs.textContent.includes("2 (33%)"));

    dom.overviewState.tab = "cohort"; dom.overviewState.groupBy = "group"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({});
    assert.ok(ov.textContent.includes("By group") && ov.textContent.includes("Group / sample") && ov.textContent.includes("Primary tumor"));

    const ageHost = domContext.document.createElement("div");
    dom.drawOverviewAge(ageHost, {}, dom.TRANSFERS, () => {});
    assert.ok(ageHost.textContent.includes("Open Ageing tab"), `overview age tab redirects to #/ageing, got: ${ageHost.textContent}`);

    const clipped = dom.TRANSFERS.find(t => t.id === 6);
    assert.match(dom.evidenceBalance(clipped).againstItems.map(x => x.text).join(" "), /clipped on both ends/);
    assert.equal(clipped.v.checks.states[7], "fail", "clipped_mates fails clean check");
    assert.equal(dom.cautionWord("clipped_mates"), "double-clipped short mates");
  });
  check("WGS sequencing depth computes exact/fallback values, hides on RNA-seq, and appears across sample-facing views", () => {
    const q302 = [{ mate: 1, trimmed: false, points: [[151, 36]] }, { mate: 2, trimmed: false, points: [[151, 35]] }];
    const base = documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), samples: ["S_EXACT"], n_samples: 1 }]);
    dom.adopt({
      ...base,
      recipient: { name: "hg38", chromosomes: [["chr1", 3097983757]] },
      samples: [
        { name: "S_EXACT", stage: "done", sequenced: 342131395, q30: 0.91, duplication: 0.08, insert_peak: 350, quality: q302, study: "PRJ1" },
        { name: "S_NOQ", stage: "done", sequenced: 310000000, q30: 0.9, duplication: 0.1, insert_peak: 350, study: "PRJ1" },
        { name: "S_DESC", stage: "reading", description: "10x, 30x depth study | ~35x (108 Gb)", study: "PRJ2" },
      ],
    });
    const ex = dom.sampleDepthX(dom.TRANSFERS[0] ? { name: "S_EXACT", sequenced: 342131395, quality: q302 } : null);
    assert.equal(ex.exact, true);
    assert.equal(dom.formatDepthX("S_EXACT"), "33×");
    assert.equal(dom.sampleDepthX({ sequenced: 310000000 }).exact, false);
    assert.equal(dom.formatDepthX("S_NOQ"), "~30×");
    assert.equal(dom.formatDepthX("S_DESC"), "~35×");
    assert.match(dom.sampleHoverLines("S_EXACT").join("\n"), /33× WGS/);
    const sCell = dom.insertionColumns({}).find(c => c.key === "sample").render(dom.TRANSFERS[0]);
    const wrap = domContext.document.createElement("div"); wrap.append(...sCell);
    assert.ok(wrap.textContent.includes("33×"), `insertion sample cell missing 33×: ${wrap.textContent}`);
    const samplesView = dom.viewSamples({ query: new URLSearchParams() }).node;
    assert.ok(samplesView.textContent.includes("Depth") && samplesView.textContent.includes("33×") && samplesView.textContent.includes("~35×"), "viewSamples shows Depth column and values");
    const sampleView = dom.viewSample({ args: ["S_DESC"], query: new URLSearchParams() }).node;
    assert.ok(sampleView.textContent.includes("~35× WGS"), "viewSample shows estimated depth for reading sample");
    const qcView = dom.viewQuality({ args: [], query: new URLSearchParams() }).node;
    assert.ok(qcView.textContent.includes("Median depth") && qcView.textContent.includes("Depth") && qcView.textContent.includes("33×"), "viewQuality shows Median depth and Depth column");
    const qcOne = dom.viewQualityOf({ args: ["S_EXACT"], query: new URLSearchParams() }).node;
    assert.ok(qcOne.textContent.includes("WGS depth") && qcOne.textContent.includes("33× WGS"), "viewQualityOf shows WGS depth");
    const insView = dom.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    assert.ok(insView.textContent.includes("The reads in S_EXACT (33×)") && insView.textContent.includes("S_EXACT (33×)"), "viewInsertion shows sample depth");
    // RNA-seq returns null / empty string
    dom.adopt({ ...base, meta: { ...base.meta, library: "rna" }, samples: [{ name: "S_RNA", stage: "done", sequenced: 50000000, description: "| ~35x" }] });
    assert.equal(dom.sampleDepthX({ sequenced: 50000000, description: "| ~35x" }), null);
    assert.equal(dom.formatDepthX("S_RNA"), "");
  });
  check("readBar displays centered matched base counts in drawAcross, drawPile, and drawSketch while respecting narrow, hollow, sliver, and bar<9 rules", () => {
    const contigs = [{ name: "hpv18", label: "hpv18", kind: "virus", length: 7857, circular: true, genes: [] }];
    const bpL = { flank: "L", recipient: 1055, donor: 500, donor_chrom: "hpv18", orientation: "+", fragments: 5, split: 4, clipped: 0, reach: [70, 80] };
    const bpR = { flank: "R", recipient: 1060, donor: null, orientation: "+", fragments: 3, split: 0, clipped: 3, reach: [90, 0] };
    const locus = {
      key: "S1:1", id: 1, chr: "chr8", start: 900, stop: 1200, sample: "S1", pairs: 2, fragments: 2, split: 1, discordant: 1, shared: 0, significant: true, log10_e: -25,
      breakpoints: [bpL], viruses: { hpv18: 2 },
      detail: [
        [0, "S1.c", [[1000, 1055, 0, 94, "+"]], [[500, 593, 56, 0, "+"]], 3],
        [0, "S1.far", [[900, 1049, 0, 0, "+"]], [[2500, 2649, 0, 0, "+"]], 2],
      ],
    };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "hpv18", chr: "chr8", loci: ["S1:1"], breakpoint: bpL, joins: [bpL] }]),
      donor: { name: "screen_v3", length: 7857, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr8", 145138636]] },
      loci: [locus],
    });
    const reads = dom.readsOf(dom.TRANSFERS[0], "S1"), frame = dom.frameOf(reads);
    const items = reads.pairs.map(p => ({ ...p, n: 1, members: [p], weak: "" }));
    const acrossHost = domContext.document.createElement("div");
    dom.drawAcross(acrossHost, reads, items, items);
    const aNums = acrossHost.findAll(n => n.tag === "text" && (n.attrs.class ?? "").startsWith("bar-num"));
    const aPills = acrossHost.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").startsWith("bar-pill"));
    same(aNums.map(n => n.textContent).sort(), ["150", "150 bp", "56 bp", "94 bp"]);
    assert.ok(aNums.every(n => n.attrs["text-anchor"] === "middle"), "bar-num labels are centered");
    assert.equal(aPills.length, 3, "solid bars get bar-pill backdrops, hollow far bar does not");
    const farNum = aNums.find(n => n.textContent === "150");
    assert.equal(farNum.attrs.class, "bar-num hollow donor", "narrow hollow far donor bar uses bare digits and hollow class");

    const pileHost = domContext.document.createElement("div");
    dom.drawPile(pileHost, reads, items.slice(0, 1), "human", { whole: items.slice(0, 1) });
    const pNums = pileHost.findAll(n => n.tag === "text" && (n.attrs.class ?? "").startsWith("bar-num"));
    const pPills = pileHost.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").startsWith("bar-pill"));
    assert.equal(pNums.length, 1);
    assert.equal(pPills.length, 1);
    assert.ok(pNums[0].textContent === "56 bp" || pNums[0].textContent === "56", `drawPile human bar shows 56, got ${pNums[0].textContent}`);

    // Ultra-thin sliver, narrow solid bar, and bar < 9 rules via readBar + dense drawAcross
    const g = domContext.document.createElement("g");
    dom.readBar(g, { x0: 0, x1: 30, y: 10, bar: 15, genome: "human", fill: "none", hollow: false, bases: 150 });
    dom.readBar(g, { x0: 40, x1: 48, y: 10, bar: 15, genome: "donor", fill: "none", hollow: false, bases: 150 });
    dom.readBar(g, { x0: 60, x1: 200, y: 10, bar: 6, genome: "human", fill: "none", hollow: false, bases: 150 });
    same(g.findAll(n => n.tag === "text").map(n => n.textContent), ["150"], "narrow solid bar shows bare digits; sliver and bar<9 omit text");
    assert.equal(g.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").startsWith("bar-pill")).length, 1);
    const many = Array.from({ length: 95 }, (_, i) => ({ ...items[0], name: `S1.m${i}`, key: `k${i}` }));
    const denseHost = domContext.document.createElement("div");
    dom.drawAcross(denseHost, reads, many, many);
    assert.equal(denseHost.findAll(n => n.tag === "text" && (n.attrs.class ?? "").startsWith("bar-num")).length, 0, "95 rows (bar=6) omit base labels");

    // drawSketch: chimeric + cut-short solid bars get bases; hollow hybrid pair bars stay blank
    const sketchReads = dom.readsFrom([{ ...locus, detail: [], discordant: 4, breakpoints: [bpL, bpR] }], { best: bpL, donor: "hpv18" });
    const sketchHost = domContext.document.createElement("div");
    dom.drawSketch(sketchHost, sketchReads);
    const sNums = sketchHost.findAll(n => n.tag === "text" && (n.attrs.class ?? "").startsWith("bar-num"));
    const sPills = sketchHost.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").startsWith("bar-pill"));
    same(sNums.map(n => n.textContent).sort(), ["70 bp", "80 bp", "90 bp"]);
    assert.equal(sPills.length, 3, "hollow hybrid sketch bars omit both text and pill");
    assert.ok(sketchHost.textContent.includes("Hybrid pairs"), "hybrid sketch row was rendered");
    // Legacy run without join.reach must NOT display a fabricated "90 bp" placeholder label
    const legacyBp = { ...bpL, reach: null };
    const legacySketch = dom.readsFrom([{ ...locus, detail: [], discordant: 0, breakpoints: [legacyBp] }], { best: legacyBp, donor: "hpv18" });
    const legacyHost = domContext.document.createElement("div");
    dom.drawSketch(legacyHost, legacySketch);
    assert.equal(legacyHost.findAll(n => n.tag === "text" && (n.attrs.class ?? "").startsWith("bar-num")).length, 0, "sketch bar without join.reach omits placeholder 90 bp");
    assert.equal(frame.joinDonor, "hpv18");
  });
  check("Methods page (#/help, #/methods) renders live context, exact significance math, 7+ SVGs, 0-done safety, 90-check link parity, and full caution spec", () => {
    // Exact wallaby/significance.py crossovers at G=3.1e9, reach=450, alpha=0.05
    for (const [alone, want] of [[1, 2], [586, 2], [587, 3], [13355, 3], [13356, 4], [63954, 4], [63955, 5], [100000, 5], [164639, 6]]) {
      assert.equal(dom.sigNeeded(alone, 3.1e9, 450, 0.05), want, `sigNeeded(${alone}) expected ${want}`);
    }
    // Single declarative caution spec covers CAUTIONS, HELD_CAUSES, and CHECK_CAUTIONS
    const specCodes = new Set(dom.CAUTION_SPEC.map(([code]) => code));
    assert.equal(specCodes.size, dom.CAUTION_SPEC.length, "CAUTION_SPEC has no duplicate codes");
    for (const code of [...Object.keys(dom.CAUTIONS), ...dom.HELD_CAUSES.map(([c]) => c), ...Object.keys(dom.CHECK_CAUTIONS)]) {
      assert.ok(specCodes.has(code), `CAUTION_SPEC missing ${code}`);
    }
    const heldEntry = dom.CAUTION_SPEC.find(([c]) => c === "held")[3];
    assert.ok(heldEntry.includes("double-clipped host mates"), "held description mentions clipped_mates");

    // Zero finished samples graceful handling
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { tiers: NEW_LEGEND, calling: { alpha: 0.01, gap: 250, min_reads: 4, min_fragments: 3, merge_gap: 600 }, annotated: true, finished: false, cohort_target: 300 },
      samples: [{ name: "S_WAIT", stage: "reading" }],
    });
    const emptyHelp = dom.viewHelp({ query: new URLSearchParams() }).node;
    assert.ok(!/NaN|Infinity/.test(emptyHelp.textContent), "0-done help page contains no NaN/Infinity");
    assert.ok(emptyHelp.textContent.includes("0 / 300") && emptyHelp.textContent.includes("0.01") && emptyHelp.textContent.includes("250 bp") && emptyHelp.textContent.includes("600 bp"));

    // Populated run with live calling overrides, categories, depth, sample groups, and artifacts
    const q302 = [{ mate: 1, trimmed: false, points: [[151, 36]] }, { mate: 2, trimmed: false, points: [[151, 35]] }];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hv", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 3, held: 1, flags: [flag("lab_vector", "vec"), flag("unplaced_contig", "unp")] }), virus: "pv", chr: "chrUn_GL000214v1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 3, held: 2, flags: [flag("masked_patch", "mp"), flag("short_overhang", "so")] }), virus: "bt", samples: ["S2"], n_samples: 1 },
      ]),
      meta: { tiers: NEW_LEGEND, calling: { alpha: 0.05, gap: 300, min_reads: 3, min_fragments: 2, confident_split: 3, high_fragments: 5, tolerance: 3, breakpoint_mapq: 20, min_clip: 5, merge_gap: 500 }, annotated: true, finished: true, cohort_target: 50, versions: { engine: "2026.12" } },
      donor: { name: "screen_v3", length: 20000, genes: [], contigs: [
        { name: "hv", label: "HPV18", kind: "virus", length: 7857, circular: true },
        { name: "bt", label: "IS1", kind: "bacterial_te", length: 768, circular: false },
        { name: "st", label: "IS630", kind: "shared_te", length: 1200, circular: false },
        { name: "pv", label: "pUC19", kind: "vector", length: 2686, circular: true },
        { name: "ct", label: "P_dmel", kind: "control", length: 2907, circular: false },
      ] },
      recipient: { name: "hg38", chromosomes: [["chr1", 3097983757]] },
      samples: [
        { name: "S1", stage: "done", sequenced: 342131395, donor_pairs: 1200000, alone: 1200, quality: q302, tissue: "whole blood", donor_age_years: 45 },
        { name: "S2", stage: "done", sequenced: 342131395, donor_pairs: 800000, alone: 75000, quality: q302, cell_line: "HeLa" },
      ],
      loci: [{ key: "S1:1", id: 1, chr: "chr1", start: 1000, stop: 1200, sample: "S1", pairs: 10, fragments: 8, split: 4, discordant: 6, shared: 0, breakpoints: [] }],
    });
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    const svgs = help.findAll(n => n.tag === "svg" && n.attrs.role === "img");
    assert.ok(svgs.length >= 14, `expected pipeline/funnel/cat/mask/reads/chance/tree/8-trap/te SVGs, got ${svgs.length}`);
    for (const svg of svgs) {
      assert.ok(svg.attrs.viewBox && svg.attrs["aria-label"], "every Methods SVG has viewBox and aria-label");
    }
    assert.equal(help.findAll(n => n.attrs.class === "m-trap").length, 8, "8-card artifact trap gallery rendered");
    assert.equal(help.findAll(n => n.attrs.class === "m-dot-h").length, 2, "live finished samples overlaid on significance curve");
    assert.ok(!help.textContent.includes("Page ranking order") && !help.textContent.includes("byChecks"), "Methods omits removed ranking section");
    assert.ok(help.textContent.includes("33×") && help.textContent.includes("2 / 50") && help.textContent.includes("12–18×"), "live depth, cohort progress, and heterozygous coverage rendered");
    assert.equal(dom.activeChecks().length, 9);
    // Every data-count + data-list="insertions" link matches count(filterFrom(query)) and shows that integer
    for (const link of help.findAll(n => n.attrs["data-count"] != null && n.attrs["data-list"] === "insertions")) {
      const href = link.attrs.href ?? "", qStr = href.split("?")[1] ?? "";
      const want = dom.count(dom.filterFrom(new URLSearchParams(qStr)));
      assert.equal(Number(link.attrs["data-count"]), want, `Methods data-count mismatch for ${href}`);
      const nums = (link.textContent.match(/\d[\d,]*/g) ?? []).map(s => Number(s.replaceAll(",", "")));
      assert.ok(nums.includes(want), `Methods link text "${link.textContent}" missing ${want}`);
    }
    // #m-flanks: single-sided vs. dual-sided insertions section
    const flankSec = help.findAll(n => n.attrs.id === "m-flanks")[0];
    assert.ok(flankSec, "Methods #m-flanks section exists");
    assert.ok(help.findAll(n => n.tag === "button" && n.textContent === "1 vs 2 ends").length === 1, "1 vs 2 ends nav pill exists");
    const flankSvg = flankSec.findAll(n => n.tag === "svg" && n.attrs.role === "img")[0];
    assert.ok(flankSvg && flankSvg.attrs.viewBox && flankSvg.attrs["aria-label"], "#m-flanks SVG has viewBox and aria-label");
    const flankTbl = flankSec.findAll(n => n.tag === "table" && n.attrs.class === "m-tbl")[0];
    assert.ok(flankTbl, "#m-flanks comparison table renders");
    assert.equal(flankTbl.findAll(n => n.tag === "thead")[0].findAll(n => n.tag === "th").length, 3, "#m-flanks table has 3 columns");
    assert.equal(flankTbl.findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr").length, 6, "#m-flanks table has 6 aspect rows");
    for (const tok of ["≥3", "≥5", "n/a", "500 bp", "one_sided", "Tier impact & strand bias", "In this run (Tier 1–2): 0 dual-sided · 1 single-sided"]) {
      assert.ok(flankSec.textContent.includes(tok), `#m-flanks missing "${tok}": ${flankSec.textContent}`);
    }
    assert.equal(flankSec.findAll(n => n.attrs["data-count"] != null).length, 0, "#m-flanks live count line has no data-count attribute");
    // Verify dual-sided live count increments when a T1/T2 transfer has both_flanks=true
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), both_flanks: true, virus: "hv", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 2 }), both_flanks: false, virus: "hv", samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 1 }), both_flanks: true, virus: "hv", samples: ["S1"], n_samples: 1 },
        { ...engineCall(4, { tier: 3, held: 1 }), both_flanks: true, virus: "hv", samples: ["S1"], n_samples: 1 },
      ]),
      meta: { tiers: NEW_LEGEND, calling: { confident_split: 4, high_fragments: 7 }, annotated: true, finished: true },
    });
    const flankSec2 = dom.viewHelp({ query: new URLSearchParams() }).node.findAll(n => n.attrs.id === "m-flanks")[0];
    assert.ok(flankSec2.textContent.includes("In this run (Tier 1–2): 2 dual-sided · 1 single-sided"), `#m-flanks live dual/single count mismatch: ${flankSec2.textContent}`);
    assert.ok(flankSec2.textContent.includes("≥4") && flankSec2.textContent.includes("≥7"), "#m-flanks reflects live confident_split/high_fragments overrides");
    // app.js exposes #/methods alias; top bar shows all 8 tightened labels directly (no More dropdown) with compact theme toggle
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");
    const htmlSrc = readFileSync(join(root, "wallaby/site/index.html"), "utf8");
    const cssSrc = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(appSrc.includes('methods: () => address("help")'), "app.js wires #/methods alias");
    for (const lbl of ["Overview", "Reads", "Samples", "Donors", "Genes", "Run", "Methods"]) {
      assert.ok(htmlSrc.includes(`>${lbl}</a>`), `index.html top nav includes ${lbl}`);
    }
    assert.ok(!htmlSrc.includes(">Check</a>"), "index.html top nav omits Check tab");
    assert.ok(htmlSrc.includes('id="theme-btn"'), "index.html includes compact theme toggle");
    assert.ok(!/id="more|more-btn|openMore/.test(`${htmlSrc}\n${appSrc}`), "More dropdown removed from HTML and app.js");
    assert.ok(!/\.pop\b|\.themes\b/.test(cssSrc), "unused .pop and .themes CSS removed");
    assert.ok(appSrc.includes('store.set("theme", mode)') && appSrc.includes('"tab-where"') && appSrc.includes('"Genes"') && appSrc.includes('"Genome"'), "app.js keeps theme persistence and Genes/Genome tab toggle");
    // No external URLs in 49-help.js
    const helpSrc = readFileSync(join(root, "wallaby/site/js/49-help.js"), "utf8");
    assert.equal((helpSrc.match(/https?:\/\/[^\s"'`)>]+/g) ?? []).filter(u => u !== "http://www.w3.org/2000/svg").length, 0, "no external URLs in 49-help.js");
  });
  check("multi-select filter pills toggle cleanly, omit mismatched data-count, keep 90-check parity, and CSS aligns all 5 matrix square classes", () => {
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.match(css, /\.hm-empty,\s*\.hm-cell,\s*\.hm-muted-n,\s*\.cm-cell,\s*\.cell\s*\{\s*vertical-align:\s*middle;\s*\}/, "all 5 matrix square classes have vertical-align: middle");
    const contigs = [
      { name: "KSHV", label: "KSHV", kind: "virus", length: 130000, circular: true },
      { name: "HPV18", label: "HPV18", kind: "virus", length: 7857, circular: true },
      { name: "IS1", label: "IS1", kind: "bacterial_te", length: 768, circular: false },
      { name: "pUC19", label: "pUC19", kind: "vector", length: 2686, circular: true },
    ];
    const call = (id, tier, virus, sample) => ({ ...engineCall(id, { tier }), virus, samples: [sample], n_samples: 1 });
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        call(1, 1, "KSHV", "S1"),
        call(2, 2, "HPV18", "S2"),
        call(3, 3, "IS1", "S3"),
        call(4, 4, "pUC19", "S4"),
      ]),
      donor: { name: "screen_v3", length: 130000, genes: [], contigs },
      samples: [
        { name: "S1", stage: "done", tissue: "whole blood", donor_age_years: 25 },
        { name: "S2", stage: "done", tissue: "skin", donor_age_years: 65 },
        { name: "S3", stage: "done", tissue: "skin", donor_age_years: 84 },
        { name: "S4", stage: "done", cell_line: "HeLa" },
      ],
    });
    const linksOf = node => node.findAll(n => n.tag === "a");
    const byVal = (node, v) => linksOf(node).find(n => (n.attrs["data-val"] ?? "") === v);
    const qOf = a => new URLSearchParams((a.attrs.href ?? "").split("?")[1] ?? "");

    // Evidence tier multi-select (no combined chip; 1+2 both active by default)
    const tDef = dom.levelChips({});
    assert.ok(!linksOf(tDef).some(n => n.textContent.includes("Confirmed and probable")), "combined Confirmed and probable chip removed");
    same(linksOf(tDef).filter(n => n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["1", "2"]);
    assert.equal(qOf(byVal(tDef, "1")).get("tier"), "2");
    assert.equal(qOf(byVal(tDef, "2")).get("tier"), "1");
    assert.equal(qOf(byVal(tDef, "3")).get("tier"), "1,2,3");
    const tAll = dom.levelChips({ tier: "all" });
    same(linksOf(tAll).filter(n => n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["all"]);
    assert.equal(qOf(byVal(tAll, "2")).get("tier"), "2");
    const t1 = dom.levelChips({ tier: "1" });
    assert.equal(qOf(byVal(t1, "3")).get("tier"), "1,3");
    assert.equal(byVal(t1, "3").attrs["data-count"], undefined, "union toggle omits mismatched data-count");
    assert.equal(qOf(byVal(t1, "1")).get("tier"), null, "deselecting sole tier returns default");
    assert.equal(qOf(byVal(t1, "2")).get("tier"), null, "1+2 normalizes to default MAIN");
    const t13 = dom.levelChips({ tier: "1,3" });
    same(linksOf(t13).filter(n => n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["1", "3"]);
    assert.equal(qOf(byVal(t13, "1")).get("tier"), "3");
    assert.equal(qOf(byVal(dom.levelChips({ tier: "1,2,3" }), "4")).get("tier"), "1,2,3,4");

    // Category multi-select
    const k1 = dom.kindChips({ kind: "virus", tier: "all" });
    assert.equal(qOf(byVal(k1, "bacterial_te")).get("kind"), "virus,bacterial_te");
    assert.equal(byVal(k1, "bacterial_te").attrs["data-count"], undefined);
    const k12 = dom.kindChips({ kind: "virus,bacterial_te", tier: "all" });
    same(linksOf(k12).filter(n => n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["virus", "bacterial_te"]);
    assert.equal(qOf(byVal(k12, "")).get("kind"), null);
    assert.equal(dom.cleanKindFilter("bacterial_te,virus"), "virus,bacterial_te");
    assert.equal(dom.kindMatches("bacterial_te", "virus,bacterial_te"), true);
    assert.equal(dom.kindMatches("vector", "virus,bacterial_te"), false);

    // Donor multi-select (no merged donor-several chip; individual chips marked)
    const d1 = dom.donorChips({ donor: ["KSHV"], tier: "all" });
    same(qOf(byVal(d1, "HPV18")).getAll("donor"), ["KSHV", "HPV18"]);
    const d12 = dom.donorChips({ donor: ["KSHV", "HPV18"], tier: "all" });
    same(linksOf(d12).filter(n => n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["KSHV", "HPV18"]);
    assert.equal(linksOf(d12).find(n => n.attrs["data-key"] === "donor-several"), undefined);
    same(qOf(byVal(d12, "KSHV")).getAll("donor"), ["HPV18"]);

    // Age multi-select
    const a1 = dom.ageChips({ age: "60-79", tier: "all" });
    assert.equal(qOf(byVal(a1, "80+")).get("age"), "60-79,80+");
    assert.equal(api.cleanAgeFilter("80+,60-79"), "60-79,80+");
    assert.equal(api.ageFilterLabel("60-79,80+"), "age 60–79 yr and 80+ yr");
    const sa1 = dom.ageChips({ age: "60-79" }, f => dom.listHref(f), "samples");
    assert.equal(qOf(byVal(sa1, "80+")).get("age"), "60-79,80+");

    // Sample group multi-select + Cohort only preset
    const g1 = dom.sampleGroupChips({ group: "primary_blood", tier: "all" });
    assert.equal(qOf(byVal(g1, "primary_solid")).get("group"), "primary_blood,primary_solid");
    assert.equal(qOf(byVal(g1, "cohort")).get("group"), "cohort");
    const g12 = dom.sampleGroupChips({ group: "primary_blood,primary_solid", tier: "all" });
    same(linksOf(g12).filter(n => n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["primary_blood", "primary_solid"]);
    assert.equal(api.cleanGroupFilter("primary_solid,primary_blood"), "primary_blood,primary_solid");
    assert.equal(api.sampleGroupMatches("primary_solid", "primary_blood,primary_solid"), true);
    assert.equal(api.sampleGroupMatches("control_cell_line", "primary_blood,primary_solid"), false);
    const sgBar = dom.sampleGroupChips({ group: "primary_blood" }, f => dom.listHref(f), "samples");
    assert.equal(qOf(byVal(sgBar, "primary_solid")).get("group"), "primary_blood,primary_solid");

    // 90-check.js belongs() parity with multi-value filters
    const checkSrc = readFileSync(join(root, "wallaby/site/js/90-check.js"), "utf8");
    assert.match(checkSrc, /kindMatches\(raw\.kind,\s*f\.kind\)/);
    assert.match(checkSrc, /getAttribute\("data-val"\)/);
    const fnSrc = checkSrc.slice(checkSrc.indexOf("function rawRow("), checkSrc.indexOf("// Lets the browser breathe"));
    const checkBelongs = vm.runInContext(`(() => { ${fnSrc}\nreturn belongs; })()`, domContext);
    const multiF = dom.tidy({ tier: "1,3", kind: "virus,bacterial_te", donor: ["KSHV", "IS1"], group: "primary_blood,primary_solid", age: "20-39,80+" });
    const rawTransfers = [
      { id: 1, tier: 1, virus: "KSHV", samples: ["S1"], chr: "chr1", where: "", genes: "", flags: [] },
      { id: 2, tier: 2, virus: "HPV18", samples: ["S2"], chr: "chr1", where: "", genes: "", flags: [] },
      { id: 3, tier: 3, virus: "IS1", samples: ["S3"], chr: "chr1", where: "", genes: "", flags: [] },
      { id: 4, tier: 4, virus: "pUC19", samples: ["S4"], chr: "chr1", where: "", genes: "", flags: [] },
    ];
    same(rawTransfers.filter(t => checkBelongs(t, multiF)).map(t => t.id), [1, 3]);
    assert.equal(dom.count(multiF), 2);
  });
  check("compact pills, shortened labels, and hover tooltips are wired consistently across views", () => {
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.match(css, /\.chip\s*\{[^}]*min-height:\s*28px;/, ".chip uses compact 28px min-height");
    assert.match(css, /\.hm-empty,\s*\.hm-cell,\s*\.hm-muted-n,\s*\.cm-cell,\s*\.cell\s*\{\s*vertical-align:\s*middle;\s*\}/);
    const contigs = [
      { name: "hpv18", label: "HPV18", kind: "virus", length: 7857, circular: true },
      { name: "is630", label: "IS630", kind: "shared_te", length: 1200, circular: false },
      { name: "vec", label: "pUC19", kind: "vector", length: 2686, circular: true },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hpv18", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 3, held: 1 }), virus: "is630", samples: ["S2"], n_samples: 1 },
      ]),
      donor: { name: "screen_v3", length: 11743, genes: [], contigs },
      samples: [
        { name: "S1", stage: "done", tissue: "whole blood", donor_age_years: 30 },
        { name: "S2", stage: "done", cell_line: "HeLa" },
      ],
    });
    const hasTip = el => (el?.listeners?.pointermove?.length ?? 0) > 0;
    const lc = dom.levelChips({ tier: "1" });
    const t1Chips = lc.findAll(n => n.attrs["data-val"] === "1");
    assert.ok(t1Chips.every(hasTip), "levelChips attaches hover tips");
    const t1Tip = readTip(t1Chips[0]);
    assert.ok(t1Tip.includes("• Both ends") && t1Tip.includes("• Passes ≥35 bp"), `Tier 1 hover tip should be bulleted, got: ${t1Tip}`);
    const tSec = dom.viewHelp({ query: new URLSearchParams() }).node.findAll(n => n.attrs.id === "m-tiers")[0];
    const tTbls = tSec.findAll(n => n.tag === "table" && n.attrs.class === "m-tbl");
    assert.ok(tTbls.length === 2, `Methods #m-tiers renders 2 V4 tables, got ${tTbls.length}`);
    assert.equal(tTbls[0].findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr").length, 4, "Physical Grade table has 4 rows");
    assert.equal(tTbls[1].findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr").length, 6, "Final Outcome table has 6 rows");
    assert.ok(tTbls[0].textContent.includes("P1 · Complete") && tTbls[0].textContent.includes("P4 · Low"), "Grade table lists P1..P4");
    assert.ok(tTbls[1].textContent.includes("Pass") && tTbls[1].textContent.includes("Artifact"), "Outcome table lists Pass..Artifact");
    const kc = dom.kindChips({ tier: "all" });
    assert.ok(kc.textContent.includes("Shared TEs") && !kc.textContent.includes("Shared TEs (bacteria & human)"), "Shared TEs label is shortened");
    assert.ok(kc.findAll(n => n.attrs["data-val"] === "shared_te").every(hasTip), "kindChips attaches hover tips");
    const gc = dom.sampleGroupChips({ tier: "all" });
    assert.equal(gc.attrs["aria-label"], "Sample group");
    assert.equal(gc.findAll(n => n.attrs.class === "label")[0].textContent, "Group");
    assert.ok(gc.findAll(n => n.attrs["data-val"] === "cohort").every(hasTip), "sampleGroupChips attaches hover tips");
    const ac = dom.ageChips({ tier: "all" });
    assert.equal(ac.attrs["aria-label"], "Donor age");
    assert.equal(ac.findAll(n => n.attrs.class === "label")[0].textContent, "Age");
    const sgBar = dom.sampleGroupChips({}, f => dom.listHref(f), "samples");
    assert.ok(sgBar.findAll(n => n.attrs["data-val"] === "cohort").every(hasTip), "sampleGroupChips(samples) attaches hover tips");
    const cols = dom.insertionColumns({});
    assert.ok(cols.find(c => c.key === "pairs")?.tip && !cols.some(c => c.key === "checks"), "insertionColumns defines Pairs hover tip and omits Checks column");
  });
  check("sample and study columns use brown-free jewel palette, segmented bars, dots, and study pills", () => {
    const hueOf = css => { const m = /hsl\((\d+)/.exec(css); assert.ok(m, `expected hsl in ${css}`); return Number(m[1]); };
    assert.ok(dom.CAT_HUES.every(h => h >= 152 && h <= 350), "CAT_HUES must exclude brown/olive/yellow hues");
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 1 }), samples: ["S2", "S3"], n_samples: 2 },
        { ...engineCall(4, { tier: 2 }), samples: ["S1", "S4", "S5"], n_samples: 3 },
        { ...engineCall(5, { tier: 2 }), samples: ["S1", "S2", "S4", "S5"], n_samples: 4 },
      ]),
      samples: [
        { name: "S1", stage: "done", study: "PRJ1", study_title: "Study one" },
        { name: "S2", stage: "done", study: "PRJ2", study_title: "Study two" },
        { name: "S3", stage: "done", study: "PRJ2", study_title: "Study two" },
        { name: "S4", stage: "done", study: "PRJ3", study_title: "Study three" },
        { name: "S5", stage: "done", study: "PRJ4", study_title: "Study four" },
      ],
    });
    for (const k of ["S1", "S2", "UNKNOWN_X"]) {
      assert.ok(hueOf(dom.sampleColor(k)) >= 152 && hueOf(dom.sampleColor(k)) <= 350, `sample hue out of jewel range for ${k}`);
      assert.ok(hueOf(dom.studyColor(k)) >= 152 && hueOf(dom.studyColor(k)) <= 350, `study hue out of jewel range for ${k}`);
    }
    const cols = dom.insertionColumns({});
    assert.equal(cols[0].key, "sample");
    assert.equal(cols[1].key, "study", "study column sits right next to sample");
    const tbl = dom.insertionsTable({});
    const cells = tbl.findAll(n => n.tag === "td" && (n.attrs.class ?? "").includes("c-sample"));
    assert.equal(cells.length, 5);
    assert.ok(cells.every(c => (c.attrs.class ?? "").includes("has-sc") && c.style["--sc"]), "multi-sample rows get has-sc and --sc");
    assert.equal(cells[0].style["--sc"], cells[1].style["--sc"], "same single sample shares exact --sc color");
    assert.ok(!cells[0].style["--sc-bar"], "single-sample row omits --sc-bar");
    assert.notEqual(cells[0].style["--sc"], cells[2].style["--sc"], "different samples get distinct --sc colors");
    assert.ok(cells[2].style["--sc-bar"]?.startsWith("linear-gradient(to bottom,"), "multi-sample row uses segmented --sc-bar");
    assert.equal(cells[2].style["--sc-a"], "8%", "multi-sample row uses lighter wash");
    assert.equal(cells[2].findAll(n => (n.attrs.class ?? "") === "sc-dot").length, 2, "multi-sample row renders sample color dots");
    assert.equal(cells[2].findAll(n => (n.attrs.class ?? "") === "stag").length, 0, "no duplicate N studies stag when Study column shown");
    const stCells = tbl.findAll(n => n.tag === "td" && (n.attrs.class ?? "").includes("c-study"));
    assert.equal(stCells.length, 5);
    const pillsOf = cell => cell.findAll(n => (n.attrs.class ?? "").includes("st-pill"));
    same(pillsOf(stCells[0]).map(p => p.textContent), ["PRJ1"], "1-study 1-sample row shows single pill without ×1");
    same(pillsOf(stCells[2]).map(p => p.textContent), ["PRJ2×2"], "same-study 2-sample row shows ×2");
    assert.equal(pillsOf(stCells[3]).length, 3, "3-study row shows all 3 pills");
    assert.equal(pillsOf(stCells[3])[0].style["--stc"], pillsOf(stCells[0])[0].style["--stc"], "shared study reuses exact --stc color");
    same(pillsOf(stCells[4]).map(p => p.textContent), ["PRJ1", "PRJ2", "+2 more"], "4-study row shows top 2 + overflow pill");
    assert.match(readTip(pillsOf(stCells[4])[2]), /PRJ3[\s\S]*PRJ4/, "overflow pill tooltip lists remaining studies");
    const fixedTbl = dom.insertionsTable({ sample: "S1" }, { fixed: { sample: "S1" } });
    assert.ok(!dom.insertionColumns({ sample: "S1" }).some(c => c.key === "study"), "fixed.sample omits study column");
    const fixedCells = fixedTbl.findAll(n => n.tag === "td" && (n.attrs.class ?? "").includes("c-sample"));
    assert.ok(fixedCells.every(c => !(c.attrs.class ?? "").includes("has-sc") && !c.style["--sc"]), "fixed.sample table omits --sc");
    dom.adopt({ ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), samples: ["S1"], n_samples: 1 }]), samples: [{ name: "S1", stage: "done", study: "PRJ1" }] });
    assert.ok(!dom.insertionColumns({}).some(c => c.key === "study"), "single-sample doc omits study column");
    const singleCells = dom.insertionsTable({}).findAll(n => n.tag === "td" && (n.attrs.class ?? "").includes("c-sample"));
    assert.ok(singleCells.length === 1 && !(singleCells[0].attrs.class ?? "").includes("has-sc") && !singleCells[0].style["--sc"], "single-sample doc omits --sc");
  });
  check("add-on and assembled transfer donors missing from library are synthesized into CONTIGS and charts", () => {
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 2 }), virus: "HIV-1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 2 }), virus: "VIRAL|NC_032111.1", source: "assembled", samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 2 }), virus: "assembled_unknown", source: "assembled", samples: ["S2"], n_samples: 1 },
        { ...engineCall(4, { tier: 2 }), virus: "SENTINEL_insect|NC_024511.2", source: "assembled", samples: ["S1"], n_samples: 1 },
        { ...engineCall(5, { tier: 2 }), virus: "EU351020.1", samples: ["S2"], n_samples: 1 },
      ]),
      donor: { name: "screen_v3", length: 18000, genes: [], contigs: [
        { name: "HIV-1", label: "HIV-1", kind: "virus", length: 9719, circular: false },
        { name: "KSHV", label: "KSHV", kind: "virus", length: 137969, circular: true },
      ] },
      samples: [
        { name: "S1", stage: "done", cell_line: "HeLa" },
        { name: "S2", stage: "done", tissue: "whole blood", donor_age_years: 40 },
      ],
    });
    const dc = dom.donorChoices({ tier: "2" }).map(r => r.name);
    for (const dName of ["HIV-1", "VIRAL|NC_032111.1", "assembled_unknown", "SENTINEL_insect|NC_024511.2", "EU351020.1"]) {
      assert.ok(dc.includes(dName), `missing synthesized donor in donorChoices: ${dName}`);
    }
    const kc = dom.kindChips({ tier: "2" });
    assert.ok(kc.textContent.includes("Viruses & phages 2"), `expected 2 virus calls in kindChips, got: ${kc.textContent}`);
    assert.ok(kc.textContent.includes("Negative controls 1"), `expected 1 sentinel control call in kindChips, got: ${kc.textContent}`);
    assert.ok(kc.textContent.includes("Other sequences 2"), `expected 2 donor calls in kindChips, got: ${kc.textContent}`);
    dom.overviewState.tab = "cohort";
    const ov = dom.overviewBlock({ tier: "2" });
    const ovTxt = ov.textContent;
    for (const lbl of ["NC_032111.1", "Unclassified", "insect: NC_02", "EU351020.1"]) {
      assert.ok(ovTxt.includes(lbl), `expected ${lbl} in Groups × Donors matrix, got: ${ovTxt}`);
    }
    const dv = dom.viewDonor({ args: ["VIRAL|NC_032111.1"], query: new URLSearchParams() }).node;
    assert.ok(!dv.textContent.includes("0 bases"), `synthesized donor must not render '0 bases': ${dv.textContent.slice(0, 200)}`);
    assert.ok(dv.textContent.includes("NC_032111.1"), "synthesized donor view renders clean accession label");

    // Single-donor document with mismatched transfer virus name stays non-MULTI
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "other_name", samples: ["S1"], n_samples: 1 }]),
      donor: { name: "HPV16", length: 7906, genes: [], circular: true },
      samples: [{ name: "S1", stage: "done" }],
    });
    assert.equal(dom.donorChoices({ tier: "1" }).length, 1);
    assert.equal(vm.runInContext("MULTI", domContext), false, "single-donor document must stay non-MULTI");
  });
  check("UI decluttering: no #live-more/gauges, no bottom Views nav, overview notices suppression, legacy warning filter, donor chip tips, and filter.group-driven age scope", () => {
    const html = readFileSync(join(root, "wallaby/site/index.html"), "utf8");
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(!/live-more|gauges/.test(html), "index.html removes #live-more and gauges");
    assert.ok(!/live-more|paintGauges|gauges/.test(appSrc), "app.js removes #live-more and paintGauges");
    assert.ok(appSrc.includes("liveTelemetry") && appSrc.includes('stalled ? "Stopped?" : "Running"'), "app.js retains liveTelemetry streaming and stalled state");
    assert.ok(!/failed`\s*\}\s*`/.test(appSrc) && !appSrc.includes(", ${number(failed)} failed"), "batchText omits failed noise");
    assert.ok(!/#live-more|\.gauges|\.insights-strip|\.insight-card|\.ic-bar|\.signal-funnel/.test(css), "style.css removes unused selectors");

    const contigs = [
      { name: "hpv18", label: "HPV18", kind: "virus", length: 7857, circular: true, genes: [] },
      { name: "is1", label: "IS1", kind: "bacterial_te", length: 768, circular: false, genes: [] },
      { name: "vec", label: "pUC19", kind: "vector", length: 2686, circular: true, genes: [] },
    ];
    const baseDoc = {
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hpv18", samples: ["S_BLD"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), virus: "is1", samples: ["S_TUM"], n_samples: 1 },
      ]),
      meta: {
        tiers: NEW_LEGEND, calling: { alpha: 0.05 }, annotated: true, finished: false,
        note: "RNA-seq note kept",
        warnings: [
          "12 sequences are more than the page carries, so they are listed without their bases.",
          "Real run warning kept on Samples and Run.",
        ],
      },
      donor: { name: "screen_v3", length: 11311, genes: [], contigs },
      samples: [
        { name: "S_BLD", stage: "done", tissue: "whole blood", donor_age: "30", donor_age_years: 30 },
        { name: "S_TUM", stage: "done", tissue: "tumor tissue", donor_age: "65", donor_age_years: 65 },
        { name: "S_CTL", stage: "done", cell_line: "HeLa", donor_age: "31", donor_age_years: 31 },
        { name: "S_FAIL", stage: "failed", message: "boom" },
      ],
      failures: { index: "index broke" },
      loci: [],
    };
    dom.adopt(baseDoc);

    // notices({ overview: true }) keeps only META.note; notices() keeps failed/unfinished/non-legacy warnings and drops legacy library-size warning
    const ovNotices = dom.notices({ overview: true });
    assert.ok(ovNotices && ovNotices.textContent.includes("RNA-seq note kept"));
    assert.ok(!ovNotices.textContent.includes("S_FAIL") && !ovNotices.textContent.includes("failed") && !ovNotices.textContent.includes("not finished") && !ovNotices.textContent.includes("Real run warning") && !ovNotices.textContent.includes("more than the page carries"));
    const fullNotices = dom.notices();
    assert.ok(fullNotices, "notices() returns box");
    const warnFold = fullNotices.findAll(n => n.attrs.id === "warnings")[0];
    assert.ok(warnFold, "non-legacy warning fold exists");
    assert.ok("open" in warnFold.attrs, "single remaining warning auto-opens fold");
    warnFold.make();
    for (const expected of ["RNA-seq note kept", "Index failed", "not finished", "1 note on this run", "Real run warning"]) {
      assert.ok(fullNotices.textContent.includes(expected), `fullNotices missing ${expected}: ${fullNotices.textContent}`);
    }
    assert.ok(!fullNotices.textContent.includes("S_FAIL") && !fullNotices.textContent.includes("sample failed"), "redundant per-sample failed banner removed from notices()");
    assert.ok(!fullNotices.textContent.includes("more than the page carries"), "legacy library-size warning filtered out on all pages");
    assert.ok(!/p\s*\{\s*max-width:/.test(css) && !/\.notice\s+p\s*\{\s*max-width:/.test(css) && !/\.sentence\s*\{[^}]*max-width:/.test(css), "style.css removes narrow text-wrapping max-width caps");

    // viewInsertions and viewSamples suppress failed-sample banner; viewInsertions also omits Views: bottom nav and empty .after when loose === 0
    const insNoLoose = dom.viewInsertions({ query: new URLSearchParams() }).node;
    assert.ok(insNoLoose.textContent.includes("RNA-seq note kept"));
    assert.ok(!insNoLoose.textContent.includes("S_FAIL") && !insNoLoose.textContent.includes("Real run warning"));
    assert.ok(!insNoLoose.textContent.includes("Views:"), "viewInsertions removes bottom Views: nav");
    assert.ok(!insNoLoose.textContent.includes("Quick guide") && insNoLoose.findAll(n => n.attrs.id === "how").length === 0, "viewInsertions removes Quick guide fold");
    assert.equal(insNoLoose.findAll(n => (n.attrs.class ?? "").includes("after")).length, 0, "viewInsertions omits .after when loose === 0");
    const samplesNoNoise = dom.viewSamples({ query: new URLSearchParams() }).node;
    assert.ok(samplesNoNoise.textContent.includes("RNA-seq note kept"), "viewSamples keeps META.note");
    assert.ok(!samplesNoNoise.textContent.includes("1 sample failed") && !samplesNoNoise.textContent.includes("Real run warning"), "viewSamples suppresses failed-sample banner and run warnings");
    const samplesSub = samplesNoNoise.findAll(n => (n.attrs.class ?? "") === "sub")[0]?.textContent ?? "";
    assert.ok(!samplesSub.includes("confirmed and probable insertions"), `viewSamples removes redundant Count label from subtitle: ${samplesSub}`);
    assert.ok(css.includes(".pagehead .actions .menu { display: inline-flex;") && css.includes(".subtabs + .pagehead"), "style.css keeps inline pagehead menu and tight subtabs gap");

    // viewInsertions omits .after Excluded multi-map footer even when loose > 0
    dom.adopt({ ...baseDoc, loci: [{ key: "S_BLD:9", id: 9, chr: "chr1", start: 100, stop: 200, sample: "S_BLD", pairs: 4, fragments: 4, split: 0, discordant: 4, shared: 0, viruses: { hpv18: 4 } }] });
    const insWithLoose = dom.viewInsertions({ query: new URLSearchParams() }).node;
    const afters = insWithLoose.findAll(n => (n.attrs.class ?? "").includes("after"));
    assert.equal(afters.length, 0);
    assert.ok(!insWithLoose.textContent.includes("Excluded:") && !insWithLoose.textContent.includes("Views:"));

    // viewDonors removes duplicate insights-strip and enriches Category chip hover tips
    const donorsNode = dom.viewDonors({ args: [], query: new URLSearchParams("all=1") }).node;
    assert.equal(donorsNode.findAll(n => (n.attrs.class ?? "").includes("insights-strip")).length, 0, "viewDonors removes duplicate insights-strip");
    const virusChip = donorsNode.findAll(n => n.attrs["data-key"] === "kind-virus")[0];
    assert.match(readTip(virusChip), /1 in library · 1 detected · 1 calls/);
    const vecChip = donorsNode.findAll(n => n.attrs["data-key"] === "kind-vector")[0];
    assert.match(readTip(vecChip), /1 in library · 0 detected · 0 calls/);

    // drawOverviewAge retires pooled scatter plot and directs readers to #/ageing
    const ageDefault = domContext.document.createElement("div");
    dom.drawOverviewAge(ageDefault, {}, dom.TRANSFERS, () => {});
    assert.ok(ageDefault.textContent.includes("Open Ageing tab"), `overview age redirects to #/ageing: ${ageDefault.textContent}`);

    // drawOverviewSignal omits Evidence tiers and keeps clickable Repeat & biological context + Top cautions
    const sigHost = domContext.document.createElement("div");
    dom.drawOverviewSignal(sigHost, { tier: "all" }, dom.TRANSFERS);
    assert.equal(sigHost.findAll(n => (n.attrs.class ?? "").includes("signal-funnel")).length, 0);
    assert.ok(!sigHost.textContent.includes("Evidence tiers"));
    assert.ok(sigHost.textContent.includes("Repeat & biological context") && sigHost.textContent.includes("Top cautions"));
  });
  check("MECE 7-factor evidenceBalance, brief top verdict, and comprehensive bottom whyInside", () => {
    // 1. MECE invariants across EVIDENCE_FACTORS
    const ids = dom.EVIDENCE_FACTORS.map(f => f.id), labels = dom.EVIDENCE_FACTORS.map(f => f.label);
    assert.equal(new Set(ids).size, ids.length, "factor ids must be unique");
    assert.equal(new Set(labels).size, labels.length, "factor labels must be unique");
    const seenCodes = new Set();
    for (const f of dom.EVIDENCE_FACTORS) {
      for (const code of f.codes) {
        assert.ok(!seenCodes.has(code), `duplicate caution code in EVIDENCE_FACTORS: ${code}`);
        seenCodes.add(code);
      }
    }
    const allCodes = new Set([
      ...dom.CAUTION_SPEC.map(([c]) => c).filter(c => c !== "held"),
      ...Object.keys(dom.CAUTIONS),
      ...dom.HELD_CAUSES.map(([c]) => c),
      ...Object.keys(dom.CHECK_CAUTIONS),
    ]);
    for (const code of allCodes) {
      assert.ok(dom.FACTOR_CODES.has(code), `caution code missing from EVIDENCE_FACTORS: ${code}`);
    }

    const contigs = [
      { name: "hiv1", label: "HIV-1", kind: "virus", length: 9181, circular: false, genes: [{ name: "5'LTR", kind: "LTR", start: 1, end: 634 }] },
      { name: "hpv18", label: "HPV18", kind: "virus", length: 7857, circular: true, genes: [] },
      { name: "isnme4", label: "ISNme4", kind: "bacterial_te", length: 1200, circular: false, genes: [] },
      { name: "vec1", label: "pT2_SB", kind: "vector", length: 5000, circular: true, genes: [] },
    ];
    // Build 39 human parts for ISNme4 #3941-like call: 36 double-clipped (30S30M91S), 3 single-clipped, all len=30
    const isnDetail = Array.from({ length: 39 }, (_, i) => [
      0, `S1.r${i}`,
      [[2976227, 2976256, i < 36 ? 30 : 0, 91, "+"]],
      [[480 + (i % 5) * 10, 620 + (i % 5) * 10, 0, 0, "+", "isnme4"]],
      2,
    ]);
    const bpL = { flank: "L", recipient: 1000, donor: 1, donor_chrom: "hiv1", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [70, 80], microhomology: 2 };
    const bpR = { flank: "R", recipient: 1005, donor: 9181, donor_chrom: "hiv1", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [68, 75], microhomology: 0 };
    const bpOne = { flank: "L", recipient: 2000, donor: 25, donor_chrom: "hpv18", orientation: "+", fragments: 12, split: 10, clipped: 0, reach: [65, 74], microhomology: 1 };
    const bpCut = { flank: "L", recipient: 2976256, donor: null, donor_chrom: null, orientation: null, fragments: 29, split: 0, clipped: 29, reach: null };

    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        // 1. Clean dual-sided Confirmed HIV-1 with LTR + TSD
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 990, stop: 1010, samples: ["S1"], n_samples: 1, split: 20, discordant: 8, fragments: 28, reads: 30, both_flanks: true, resolved: true, significant: true, log10_e: -40, chance: "about 1 in 10^40", breakpoint: bpL, joins: [bpL, bpR], loci: ["S1:1"], why: ["20 fragments join chr1:1,000 to HIV-1:1"], te_fingerprint: { family: "HIV-1", class: "virus", terminal: "LTR", termini_ok: true, observed_tsd_bp: 5, tsd_seq: "ACGTA", verdict: "canonical_transposition" } },
        // 2. Single-sided Confirmed HPV18
        { ...engineCall(2, { tier: 1 }), virus: "hpv18", chr: "chr8", start: 1990, stop: 2010, samples: ["S1"], n_samples: 1, split: 10, discordant: 6, fragments: 16, reads: 18, both_flanks: false, resolved: true, significant: true, log10_e: -30, chance: "about 1 in 10^30", breakpoint: bpOne, joins: [bpOne], loci: ["S1:2"], flags: [flag("one_sided", "Only one end of the insertion was found.")], why: ["10 fragments join chr8:2,000 to HPV18:25"] },
        // 3. Stale Batch-1 #3941-like ISNme4 (tier 2, 0 split, 29 discordant, 36/39 double-clipped)
        { ...engineCall(3941, { tier: 2 }), virus: "isnme4", chr: "chr5", start: 2976225, stop: 2976256, samples: ["S1"], n_samples: 1, split: 0, discordant: 29, fragments: 29, reads: 39, both_flanks: false, resolved: false, significant: true, log10_e: -52.3, chance: "about 1 in 10^52", breakpoint: bpCut, joins: [bpCut], loci: ["S1:3941"], flags: [flag("unresolved", "Not resolved"), flag("known_human_te_site", "Inside L1M5")], human_repeat: { name: "L1M5", family: "LINE/L1", distance: 0, inside: true }, why: ["29 fragments end at chr5:2,976,256"] },
        // 4. Held-back lab_vector with internal break
        { ...engineCall(4, { tier: 3, held: 1 }), virus: "vec1", chr: "chr2", start: 500, stop: 600, samples: ["S1"], n_samples: 1, split: 6, discordant: 2, fragments: 8, reads: 10, both_flanks: false, resolved: true, significant: true, log10_e: -18, breakpoint: { ...bpOne, donor_chrom: "vec1", donor: 500 }, joins: [{ ...bpOne, donor_chrom: "vec1", donor: 500 }], loci: ["S1:4"], flags: [flag("lab_vector", "Lab vector")], te_fingerprint: { family: "pT2_SB", class: "vector", terminal: "TIR", termini_ok: false, vector_risk: true, verdict: "internal_break" } },
        // 5. Future unknown caution code fallback + negative observed_tsd_bp host deletion
        { ...engineCall(5, { tier: 2 }), virus: "hpv18", chr: "chr3", start: 100, stop: 200, samples: ["S1"], n_samples: 1, split: 5, discordant: 3, fragments: 8, reads: 9, both_flanks: false, resolved: true, significant: true, log10_e: -20, breakpoint: { ...bpOne, recipient: 150 }, joins: [{ ...bpOne, recipient: 150 }], loci: ["S1:5"], flags: [flag("future_custom_check", "Custom warning text")], te_fingerprint: { family: "hpv18", class: "virus", terminal: "none", termini_ok: null, observed_tsd_bp: -19, verdict: "viral_integration" } },
      ]),
      donor: { name: "screen_v3", length: 23238, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr2", 242193529], ["chr3", 198295559], ["chr5", 181538259], ["chr8", 145138636]] },
      samples: [{ name: "S1", stage: "done", alone: 120 }],
      loci: [
        { key: "S1:1", id: 1, chr: "chr1", start: 990, stop: 1010, sample: "S1", pairs: 28, fragments: 28, split: 20, discordant: 8, shared: 0, breakpoints: [bpL, bpR], detail: [[0, "S1.a", [[930, 1000, 0, 80, "+"]], [[1, 80, 70, 0, "+", "hiv1"]], 3]] },
        { key: "S1:2", id: 2, chr: "chr8", start: 1990, stop: 2010, sample: "S1", pairs: 16, fragments: 16, split: 10, discordant: 6, shared: 0, breakpoints: [bpOne], detail: [[0, "S1.b", [[1935, 2000, 0, 74, "+"]], [[25, 98, 65, 0, "+", "hpv18"]], 3]] },
        { key: "S1:3941", id: 3941, chr: "chr5", start: 2976225, stop: 2976256, sample: "S1", pairs: 29, fragments: 29, split: 0, discordant: 29, shared: 0, breakpoints: [bpCut], detail: isnDetail },
        { key: "S1:4", id: 4, chr: "chr2", start: 500, stop: 600, sample: "S1", pairs: 8, fragments: 8, split: 6, discordant: 2, shared: 0, breakpoints: [], detail: [] },
        { key: "S1:5", id: 5, chr: "chr3", start: 100, stop: 200, sample: "S1", pairs: 8, fragments: 8, split: 5, discordant: 3, shared: 0, breakpoints: [], detail: [] },
      ],
    });

    // Clean dual-sided HIV-1
    const t1 = dom.TRANSFERS.find(t => t.id === 1), b1 = dom.evidenceBalance(t1);
    assert.equal(b1.forCount, 7); assert.equal(b1.againstCount, 0); assert.equal(b1.tension, "");
    assert.match(b1.rows.find(r => r.id === "scar").forText, /Canonical transposition/);
    const v1 = dom.verdict(t1);
    assert.equal(v1.findAll(n => (n.attrs.class ?? "").includes("ev-brief")).length, 1, "top verdict renders brief strip");
    assert.ok(v1.textContent.includes("Why Tier 1 · Complete:") && v1.textContent.includes("✓ No issues found"), "clean Tier 1 verdict shows Why + No issues found");
    assert.ok(!v1.textContent.includes("for ·") && v1.findAll(n => (n.attrs.class ?? "") === "ev-meter").length === 0, "verdict omits old for-count and meter");
    assert.equal(v1.findAll(n => n.tag === "table").length, 0, "top verdict omits full MECE table");
    assert.equal(v1.findAll(n => (n.attrs.class ?? "").includes("cautions")).length, 0, "legacy .cautions removed");
    const w1 = dom.whyInside(t1);
    assert.equal(w1.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("ev-svg")).length, 0, "bottom whyInside removes redundant .ev-svg");
    assert.equal(w1.findAll(n => n.tag === "ul" && (n.attrs.class ?? "").includes("ev-rules")).length, 0, "bottom whyInside removes redundant ul.ev-rules");
    assert.equal(w1.findAll(n => n.tag === "table" && (n.attrs.class ?? "").includes("ev-bal")).length, 1, "bottom whyInside renders one unified table.ev-bal");
    assert.ok(w1.textContent.includes("about 1 in 10⁴⁰"), "keeps noise separation value in table");
    const tfoot1 = w1.findAll(n => n.tag === "tfoot")[0];
    assert.ok(tfoot1 && tfoot1.textContent.includes("Tier 1 · Complete"), "tfoot shows unified tier result");
    assert.ok(tfoot1.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("part=m-tiers")).length === 1, "links to m-tiers");

    // Single-sided HPV18 (not penalized)
    const t2 = dom.TRANSFERS.find(t => t.id === 2), b2 = dom.evidenceBalance(t2);
    assert.equal(b2.againstCount, 0); assert.equal(b2.neutralCount, 1);
    assert.match(b2.rows.find(r => r.id === "structure").note, /Only one end found/);
    assert.equal(b2.rows.find(r => r.id === "structure").againstText, "");
    const v2 = dom.verdict(t2);
    assert.ok(v2.textContent.includes("✓ No issues found") && v2.textContent.includes("1 end only · neutral"), "single-sided clean verdict marks neutral");

    // Stale Batch-1 #3941 ISNme4
    const t3 = dom.TRANSFERS.find(t => t.id === 3941), b3 = dom.evidenceBalance(t3);
    assert.equal(b3.blocking, true); assert.equal(b3.doubleClipped, true);
    assert.match(b3.tension, /Engine tier is Tier 2 · Strong, but \d+ of \d+ checks fail and most human mates are double-clipped/);
    assert.match(b3.rows.find(r => r.id === "junction").againstText, /No split read crosses the join/);
    assert.equal(b3.rows.find(r => r.id === "junction").forText, "");
    assert.match(b3.rows.find(r => r.id === "pairs").againstText, /36 of 39 human matches are clipped on both ends/);
    assert.match(b3.rows.find(r => r.id === "pairs").againstText, /None of the 39 stored pairs reach 35 bp/);
    assert.match(b3.rows.find(r => r.id === "host").againstText, /LINE\/L1: L1M5/);
    const ins3 = dom.viewInsertion({ args: ["3941"], query: new URLSearchParams() }).node;
    assert.ok(ins3.findAll(n => (n.attrs.class ?? "").includes("ev-alert")).length >= 1, "viewInsertion shows tension alert");
    assert.equal(ins3.findAll(n => (n.attrs.class ?? "").includes("cautions")).length, 0);
    const v3 = dom.verdict(t3), v3Chips = v3.findAll(n => (n.attrs.class ?? "").includes("ev-chip"));
    assert.ok(v3.textContent.includes("Why Tier 2 · Strong:") && v3.textContent.includes("Pairs only"), "broken Tier 2 explains why");
    assert.ok(!/\+\d+ more/.test(v3.textContent), "verdict never truncates against items with +N more");
    for (const lbl of ["No split read crosses the join", "36 of 39 human matches are clipped on both ends", "None of the 39 stored pairs reach 35 bp on both sides", "LINE/L1: L1M5"]) {
      assert.ok(v3.textContent.includes(lbl), `verdict missing concrete issue "${lbl}": ${v3.textContent}`);
    }
    assert.ok(v3Chips.some(n => (n.attrs.class ?? "").includes("bad") && n.textContent.includes("✕")), "blocking issues render as bad chips");
    const whyFold = ins3.findAll(n => n.attrs.id === "why")[0];
    assert.ok(whyFold, "#why fold present");
    whyFold.make();
    assert.ok(whyFold.textContent.includes("36 of 39 human matches are clipped on both ends") && whyFold.textContent.includes("LINE/L1: L1M5"));
    assert.ok(whyFold.findAll(n => (n.attrs.class ?? "").includes("ev-mk bad") && n.textContent === "✕").length >= 1, "blocking issues render red ✕ markers");

    // Held-back lab_vector
    const t4 = dom.TRANSFERS.find(t => t.id === 4), b4 = dom.evidenceBalance(t4);
    assert.match(b4.tension, /^Raw counts matched/);
    assert.match(b4.rows.find(r => r.id === "donor").againstText, /lab vector/);
    assert.match(b4.rows.find(r => r.id === "scar").againstText, /plasmid\/vector shearing risk/);
    const v4 = dom.verdict(t4);
    assert.ok(v4.textContent.includes("Held from Tier 1 · Complete"), "held-back verdict explains level drop");
    assert.ok(v4.textContent.includes("Matches a lab vector or plasmid-backbone decoy") && v4.textContent.includes("Internal break inside element body") && v4.textContent.includes("plasmid/vector shearing risk"), "held-back verdict lists blocking causes");
    assert.equal(v4.findAll(n => (n.attrs.class ?? "").includes("ev-alert")).length, 0, "held-back verdict omits duplicate alert box");

    // Future unknown flag fallback + negative observed_tsd_bp renders neutrally as host deletion
    const t5 = dom.TRANSFERS.find(t => t.id === 5), b5 = dom.evidenceBalance(t5);
    assert.equal(b5.rows.find(r => r.id === "other")?.againstText, "Custom warning text");
    assert.equal(b5.rows.find(r => r.id === "scar")?.forText, "");
    assert.equal(b5.rows.find(r => r.id === "scar")?.note, "19 bp host deletion at join");

    // Factor with BOTH forText and againstText (significant + shared_junction) plus neutral structure must never overflow bar
    const bothCall = {
      ...engineCall(6, { tier: 1, flags: [flag("shared_junction", "Same join"), flag("one_sided", "One end")] }),
      virus: "hpv18", chr: "chr8", start: 1000, stop: 1100, samples: ["S1", "S2"], n_samples: 2, both_flanks: false,
      breakpoint: { flank: "L", recipient: 1050, donor: 10, donor_chrom: "hpv18", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [60, 60] },
      joins: [{ flank: "L", recipient: 1050, donor: 10, donor_chrom: "hpv18", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [60, 60] }],
    };
    dom.adopt({ ...documentOf(NEW_LEGEND, [bothCall]), donor: { name: "screen_v3", length: 7857, genes: [], contigs: [{ name: "hpv18", label: "HPV18", kind: "virus", length: 7857 }] }, samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }] });
    const t6 = dom.TRANSFERS.find(t => t.id === 6), b6 = dom.evidenceBalance(t6);
    assert.ok(b6.forCount + b6.neutralCount + b6.againstCount > b6.rows.length, "test fixture covers overlapping for+against factor");
    const w6 = dom.whyInside(t6);
    assert.equal(w6.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("ev-svg")).length, 0, "no redundant .ev-svg");
    assert.equal(w6.findAll(n => n.tag === "ul" && (n.attrs.class ?? "").includes("ev-rules")).length, 0, "no redundant .ev-rules");
    assert.ok(w6.findAll(n => (n.attrs.class ?? "").includes("ev-mk warn") && n.textContent === "⚠").length >= 1, "non-blocking caution renders amber ⚠");
    assert.equal(w6.findAll(n => (n.attrs.class ?? "").includes("ev-mk bad")).length, 0, "non-blocking caution renders no red ✕");
    assert.ok(w6.findAll(n => n.tag === "tfoot")[0].textContent.includes("1 non-blocking caution"), "tfoot notes non-blocking caution");
    const v6 = dom.verdict(t6);
    assert.equal(v6.findAll(n => (n.attrs.class ?? "") === "ev-meter").length, 0, "old .ev-meter removed");
    assert.ok(v6.findAll(n => (n.attrs.class ?? "").includes("ev-chip warn") && n.textContent.includes("⚠")).length >= 1, "non-blocking cautions render as warn chips");
    // Assembled Probable cap, chimera_dup blocking issue, and screenshot-exact Tier 1 with non-blocking cautions
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(7, { tier: 2 }), source: "assembled", virus: "hpv18", chr: "chr1", start: 100, stop: 200, samples: ["S1"], n_samples: 1 },
        { ...engineCall(8, { tier: 3, held: 1, flags: [flag("chimera_dup", "PCR chimera")] }), virus: "hpv18", chr: "chr2", start: 100, stop: 200, samples: ["S1"], n_samples: 1 },
        { ...engineCall(9, { tier: 1, flags: [flag("lab_tool_risk", "Lab tool"), flag("shared_donor_end", "Shared donor base")] }), virus: "hpv18", chr: "chr10", start: 100, stop: 200, samples: ["S1"], n_samples: 1, shared_end: { places: 6 }, both_flanks: true, breakpoint: bpL, joins: [bpL, bpR] },
      ]),
      donor: { name: "screen_v3", length: 7857, genes: [], contigs: [{ name: "hpv18", label: "HPV18", kind: "virus", length: 7857 }] },
      samples: [{ name: "S1", stage: "done" }],
    });
    assert.ok(dom.verdict(dom.TRANSFERS.find(t => t.id === 7)).textContent.includes("Assembled contig (needs LR)"));
    const b8 = dom.evidenceBalance(dom.TRANSFERS.find(t => t.id === 8));
    assert.ok(b8.againstItems.some(it => it.block && it.text.includes("Single-start PCR chimera")), "chimera_dup surfaces as blocking againstItem");
    const ins9 = dom.viewInsertion({ args: ["9"], query: new URLSearchParams() }).node;
    const why9 = ins9.findAll(n => n.attrs.id === "why")[0];
    assert.ok(why9.findAll(n => n.tag === "summary")[0].textContent.includes("(cautions)"), "fold hint labels non-blocking cautions");
    why9.make();
    const ag9 = why9.findAll(n => n.tag === "td" && n.attrs.class === "ev-ag");
    assert.equal(ag9.reduce((a, td) => a + td.findAll(n => (n.attrs.class ?? "").includes("ev-mk warn") && n.textContent === "⚠").length, 0), 2, "two amber ⚠ markers in Against column");
    assert.equal(ag9.reduce((a, td) => a + td.findAll(n => (n.attrs.class ?? "").includes("ev-mk bad")).length, 0), 0, "zero red ✕ markers for non-blocking Tier 1 cautions");
    assert.ok(why9.findAll(n => n.tag === "tfoot")[0].textContent.includes("2 non-blocking cautions"), "tfoot counts 2 non-blocking cautions");
  });
  check("virus/family hover popups resolve hyphenated IDs, include plain-English blurbs, and attach on By family, Samples, and Genes", () => {
    const contigs = [
      { name: "NC_009333.1", label: "KSHV", kind: "virus", length: 137969, circular: true },
      { name: "AC_000008.1", label: "HAdV-5", kind: "virus", length: 35938, circular: false },
      { name: "NC_000898.1", label: "HHV-6B", kind: "virus", length: 162114, circular: false },
      { name: "is_a", label: "ISNme4", kind: "bacterial_te", length: 1200, circular: false, info: { Family: "IS1595" } },
      { name: "is_b", label: "ISEco2", kind: "bacterial_te", length: 1180, circular: false, info: { Family: "IS1595" } },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "NC_009333.1", genes: "MYC", where: "intron", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), virus: "AC_000008.1", genes: "MYC", where: "intron", samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 2 }), virus: "NC_000898.1", genes: "TERT", where: "intron", samples: ["S1"], n_samples: 1 },
        { ...engineCall(4, { tier: 1 }), virus: "is_a", genes: "TP53", where: "intron", samples: ["S1"], n_samples: 1 },
        { ...engineCall(5, { tier: 1 }), virus: "is_b", genes: "TP53", where: "intron", samples: ["S1"], n_samples: 1 },
      ]),
      donor: { name: "screen_v3", length: 338401, genes: [], contigs },
      samples: [{ name: "S1", stage: "done", sequenced: 1000 }],
    });
    assert.match(dom.donorCommonName("HHV-6B"), /Human betaherpesvirus 6B/);
    assert.match(dom.donorCommonName("HAdV-5"), /Human adenovirus 5/);
    assert.match(dom.donorCommonName("KSHV"), /Kaposi's sarcoma-associated herpesvirus/);
    assert.match(dom.donorHoverLines("NC_009333.1").join("\n"), /gammaherpesvirus.*Kaposi sarcoma/i);
    assert.match(dom.donorHoverLines("AC_000008.1").join("\n"), /HEK293/);
    assert.match(dom.familyHoverLines("IS1595", "bacterial_te", ["is_a", "is_b"]).join("\n"), /IS1595\/IS1016.*Includes: ISNme4 and ISEco2/s);

    // By family table links and SVG bars show full virus names & blurbs on hover
    dom.overviewState.tab = "families"; dom.overviewState.collapsed = false;
    const ov = dom.overviewBlock({});
    const kshvLinks = ov.findAll(n => n.tag === "a" && n.textContent === "KSHV");
    assert.equal(kshvLinks.length, 1);
    assert.match(readTip(kshvLinks[0]), /Kaposi's sarcoma-associated herpesvirus.*Kaposi sarcoma/i);
    const barLinks = ov.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("family=KSHV"));
    assert.ok(barLinks.some(el => /Kaposi's sarcoma-associated herpesvirus/.test(readTip(el))), "By family SVG bar hover shows full virus name");

    // Samples & Genes Donors columns attach hover tips
    const sView = dom.viewSamples({ query: new URLSearchParams() }).node;
    const sKshv = sView.findAll(n => (n.attrs.class ?? "") === "tipq" && n.textContent === "KSHV")[0];
    assert.ok(sKshv && /Kaposi sarcoma/i.test(readTip(sKshv)), "Samples Donors column shows virus hover popup");
    const gView = dom.viewGenes({ query: new URLSearchParams() }).node;
    const gHadv = gView.findAll(n => (n.attrs.class ?? "") === "tipq" && n.textContent === "HAdV-5")[0];
    assert.ok(gHadv && /HEK293/.test(readTip(gHadv)), "Genes Donors column shows virus hover popup");
  });
  check("TSD renders on dual-sided 1-30 bp overlaps (Across join, Host pile-up, legend) and stays hidden otherwise", () => {
    const bpL = { flank: "L", recipient: 211274647, donor: 1, donor_chrom: "hiv1", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [65, 70] };
    const bpR = { flank: "R", recipient: 211274643, donor: 635, donor_chrom: "hiv1", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [65, 70] };
    const delL = { flank: "L", recipient: 43193132, donor: 4344, donor_chrom: "hadv5", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [65, 70] };
    const delR = { flank: "R", recipient: 43193152, donor: 1, donor_chrom: "hadv5", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [65, 70] };
    const ovL = { flank: "L", recipient: 140035979, donor: 100, donor_chrom: "kshv", orientation: "+", fragments: 5, split: 5, clipped: 0, reach: [50, 50] };
    const ovR = { flank: "R", recipient: 140035891, donor: 500, donor_chrom: "kshv", orientation: "+", fragments: 5, split: 5, clipped: 0, reach: [50, 50] };
    const mkDetail = (h0, h1, d0, d1, c) => [[0, "S1.t1", [[h0, h1, 0, 50, "+"]], [[d0, d1, 50, 0, "+", c]], 3]];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 211274600, stop: 211274700, samples: ["S1"], n_samples: 1, both_flanks: true, breakpoint: bpL, joins: [bpL, bpR], loci: ["S1:1"], te_fingerprint: { family: "HIV-1", expected_tsd: [5, 5], observed_tsd_bp: 5, tsd_seq: "ACGTA", tsd_match: true } },
        { ...engineCall(2, { tier: 1 }), virus: "hadv5", chr: "chr19", start: 43193100, stop: 43193200, samples: ["S1"], n_samples: 1, both_flanks: true, breakpoint: delL, joins: [delL, delR], loci: ["S1:2"] },
        { ...engineCall(3, { tier: 1 }), virus: "kshv", chr: "chr12", start: 108689300, stop: 108689400, samples: ["S1"], n_samples: 1, both_flanks: false, breakpoint: bpL, joins: [bpL], loci: ["S1:3"] },
        { ...engineCall(4, { tier: 3 }), virus: "kshv", chr: "chr7", start: 140035850, stop: 140036000, samples: ["S1"], n_samples: 1, both_flanks: true, breakpoint: ovL, joins: [ovL, ovR], loci: ["S1:4"] },
      ]),
      donor: { name: "screen_v3", length: 200000, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9719 }, { name: "hadv5", label: "HAdV-5", kind: "virus", length: 35938 }, { name: "kshv", label: "KSHV", kind: "virus", length: 137969 }] },
      loci: [
        { key: "S1:1", id: 1, chr: "chr1", start: 211274600, stop: 211274700, sample: "S1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [bpL, bpR], detail: mkDetail(211274597, 211274647, 1, 50, "hiv1") },
        { key: "S1:2", id: 2, chr: "chr19", start: 43193100, stop: 43193200, sample: "S1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [delL, delR], detail: mkDetail(43193082, 43193132, 4344, 4393, "hadv5") },
        { key: "S1:3", id: 3, chr: "chr12", start: 108689300, stop: 108689400, sample: "S1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [bpL], detail: mkDetail(211274597, 211274647, 1, 50, "kshv") },
        { key: "S1:4", id: 4, chr: "chr7", start: 140035850, stop: 140036000, sample: "S1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [ovL, ovR], detail: mkDetail(140035929, 140035979, 100, 149, "kshv") },
      ],
    });
    // HIV-1 5 bp TSD
    const r1 = dom.readsOf(dom.TRANSFERS.find(t => t.id === 1), "S1"), f1 = dom.frameOf(r1), t1 = dom.tsdOf(f1, r1);
    assert.ok(t1 && t1.bp === 5 && t1.start === 211274643 && t1.end === 211274647 && t1.seq === "ACGTA" && t1.match === true);
    const l1 = dom.layoutOf(r1.pairs, f1, 800); l1.tsd = t1;
    const h1 = dom.genomeHead(l1, f1, r1);
    assert.equal(h1.findAll(n => (n.attrs.class ?? "") === "genome tsd").length, 2, "renders 2 green TSD caps");
    const pill = h1.findAll(n => (n.attrs.class ?? "") === "tsd-pill")[0];
    assert.ok(pill && pill.textContent.includes("TSD 5 bp (ACGTA) ✓"), `unexpected pill: ${pill?.textContent}`);
    assert.match(readTip(pill), /Target site duplication: 5 bp \(ACGTA\)/);
    const pileHost = domContext.document.createElement("div");
    dom.drawPile(pileHost, r1, r1.pairs, "human", { whole: r1.pairs });
    assert.equal(pileHost.findAll(n => (n.attrs.class ?? "") === "tsd-band").length, 1, "Host pile-up renders .tsd-band");
    dom.clearDraws();
    const rb1 = dom.readsBlock(r1, { view: "", at: () => "#/x", href: () => "#/x", key: "tsd1", title: "Reads", genes: [] });
    rb1.isConnected = true; dom.redrawAll(); rb1.isConnected = false;
    assert.ok(rb1.textContent.includes("TSD (5 bp)"), "legend shows TSD (5 bp)");

    // Deletion (-19 bp), single-sided, and large >30 bp overlap (89 bp) stay clean
    for (const id of [2, 3, 4]) {
      const r = dom.readsOf(dom.TRANSFERS.find(t => t.id === id), "S1"), f = dom.frameOf(r);
      assert.equal(dom.tsdOf(f, r), null, `call #${id} must not render TSD`);
      const h = dom.genomeHead(dom.layoutOf(r.pairs, f, 800), f, r);
      assert.equal(h.findAll(n => (n.attrs.class ?? "") === "genome tsd").length, 0);
    }
  });
  check("compact matrices use inline .hm-r/.hm-pill rows across Genes×Donors, Groups×Donors, and Donors×Samples", () => {
    const contigs = [
      { name: "hpv18", label: "HPV18", kind: "virus", length: 7857, circular: true },
      { name: "hhv6b", label: "HHV-6B", kind: "virus", length: 162114, circular: false },
      { name: "vec1", label: "pUC19", kind: "vector", length: 2686, circular: true, info: { Vector: "yes" } },
      { name: "bact1", label: "IS1", kind: "bacterial_te", length: 768, circular: false },
    ];
    const samples = [
      { name: "S1", stage: "done", study: "PRJNA1", description: "Cohort A", sequenced: 340_000_000, read_length: 150 },
      { name: "S2", stage: "done", study: "PRJNA1", description: "Cohort A", sequenced: 300_000_000, read_length: 150 },
    ];
    const call = {
      ...engineCall(1, { tier: 1 }), virus: "hpv18", genes: "PCAT1", where: "intron", chr: "chr8",
      start: 127000000, stop: 127000300, samples: ["S1", "S2", "S3", "S4"], n_samples: 4,
      breakpoint: joinFor(127000100, { donor_chrom: "hpv18" }), joins: [joinFor(127000100, { donor_chrom: "hpv18" })],
    };
    const cells = [
      { donor: "hpv18", sample: "S1", reads: 100, weak: 0, per_million: 100, insertions: 1 },
      { donor: "hhv6b", sample: "S1", reads: 20, weak: 0, per_million: 20, insertions: 0 },
      { donor: "vec1", sample: "S1", reads: 50, weak: 0, per_million: 50, insertions: 0 },
      { donor: "bact1", sample: "S1", reads: 10, weak: 0, per_million: 10, insertions: 0 },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [call]),
      donor: { name: "screen_v3", length: 173325, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr8", 145138636]] },
      samples,
      screen: { donors: contigs, cells, by_donor: [] },
    });
    // Genes × Donors (Donors as rows, Genes as columns)
    dom.overviewState.tab = "heatmap"; dom.overviewState.collapsed = false;
    const hm = dom.overviewBlock({});
    const donorTh = hm.findAll(n => n.tag === "th" && n.attrs.class === "hm-row" && n.textContent.includes("HPV18"))[0];
    assert.ok(donorTh, "HPV18 donor row exists");
    assert.ok(donorTh.textContent.includes("HPV18 1"), `expected "HPV18 1", got ${JSON.stringify(donorTh.textContent)}`);
    assert.equal(donorTh.findAll(n => (n.attrs.class ?? "") === "hm-r").length, 1, "HPV18 row uses .hm-r");
    assert.equal(donorTh.findAll(n => (n.attrs.class ?? "") === "hm-pill").length, 1, "HPV18 row uses .hm-pill");
    assert.ok(hm.findAll(n => n.tag === "th" && (n.attrs.class ?? "").includes("hm-col") && n.textContent.includes("PCAT1")).length === 1, "PCAT1 gene column exists");

    // Groups × Donors
    dom.overviewState.tab = "cohort"; dom.overviewState.groupBy = "study"; dom.overviewState.expanded = new Set(["PRJNA1"]);
    const cm = dom.overviewBlock({});
    const grpPill = cm.findAll(n => n.tag === "tr" && n.attrs.class === "cm-group")[0]?.findAll(n => (n.attrs.class ?? "") === "hm-pill")[0];
    assert.ok(grpPill && grpPill.textContent === "2 samples", `expected group .hm-pill "2 samples", got ${grpPill?.textContent}`);
    const s1Depth = cm.findAll(n => n.tag === "tr" && n.attrs.class === "cm-child").flatMap(r => r.findAll(n => (n.attrs.class ?? "") === "hm-pill")).map(p => p.textContent);
    assert.ok(s1Depth.some(t => /^~?3[234]×$/.test(t)), `expected sample depth pill (~33-34×), got ${JSON.stringify(s1Depth)}`);

    // All Donors × Samples (viewMatrix)
    const mx = dom.viewDonors({ args: ["samples"], query: new URLSearchParams() }).node;
    const tags = mx.findAll(n => n.tag === "tbody")[0].findAll(n => (n.attrs.class ?? "") === "hm-pill").map(n => n.textContent);
    assert.ok(tags.includes("telomere") && tags.includes("vector") && tags.includes("unjoined"), `expected unjoined pills, got ${JSON.stringify(tags)}`);
    assert.ok(mx.findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "a" && (n.attrs.class ?? "") === "main").length === 4, "donor links remain intact");

    // CSS guardrails
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.doesNotMatch(css, /\.heatmap thead th\.hm-col[^{]*\{[^}]*height:\s*96px/, "rotated headers must not clip at 96px");
    assert.doesNotMatch(css, /\.heatmap,\s*\.cohort-matrix\s*\{[^}]*min-width:\s*min\(100%,\s*420px\)/, "heatmap must not force 420px dead gap");
    assert.match(css, /\.hm-r\s*\{/, "defines .hm-r");
    assert.match(css, /\.hm-pill\s*\{/, "defines .hm-pill");
  });
  check("hover pop-ups appear on gene names, donor/recipient names, chromosomes, samples, studies, tags, and tiers across views", () => {
    const contigs = [
      { name: "NC_009333.1", label: "KSHV", kind: "virus", length: 137969, circular: true },
      { name: "is_x", label: "ISX1", kind: "bacterial_te", length: 1100, circular: false, info: { Family: "IS1" } },
    ];
    const bpL = { flank: "L", recipient: 108689368, donor: 137618, donor_chrom: "NC_009333.1", orientation: "+", fragments: 10, split: 10, clipped: 0, reach: [60, 60] };
    const mkDetail = [[0, "SRR1.r1", [[108689310, 108689368, 0, 50, "+"]], [[137618, 137668, 50, 0, "+", "NC_009333.1"]], 3]];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(9483, { tier: 1 }), virus: "NC_009333.1", chr: "chr12", start: 108689300, stop: 108689400, genes: "CORO1C", where: "intron", samples: ["SRR1"], n_samples: 1, breakpoint: bpL, joins: [bpL], loci: ["SRR1:1"] },
        { ...engineCall(9484, { tier: 2 }), virus: "is_x", chr: "chr12", start: 108690000, stop: 108690200, genes: "CORO1C", where: "intron", samples: ["SRR1"], n_samples: 1, outside_known_human_te: true, loci: ["SRR1:2"] },
      ]),
      donor: { name: "screen_v3", length: 139069, genes: [], contigs },
      recipient: { name: "hg38", chromosomes: [["chr12", 133275309]] },
      samples: [{ name: "SRR1", stage: "done", cell_line: "BC-3", study: "PRJNA42", study_title: "KSHV PEL study", sequenced: 410_000_000, read_length: 150 }, { name: "SRR2", stage: "done" }],
      gene_info: { CORO1C: { name: "coronin 1C", type: "gene with protein product", location: "12q24.11" } },
      hotspots: [{ chr: "chr12", start: 108689300, stop: 108690200, transfers: [9483, 9484] }],
      loci: [
        { key: "SRR1:1", id: 1, chr: "chr12", start: 108689300, stop: 108689400, sample: "SRR1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [bpL], detail: mkDetail },
        { key: "SRR1:2", id: 2, chr: "chr12", start: 108690000, stop: 108690200, sample: "SRR1", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [], detail: [] },
        { key: "SRR1:9", id: 9, chr: "chr12", start: 500000, stop: 500300, sample: "SRR1", pairs: 3, fragments: 3, split: 0, discordant: 3, shared: 0, genes: "CORO1C", viruses: { "NC_009333.1": 3 }, breakpoints: [], detail: [] },
      ],
    });
    // viewInsertion header (KSHV in CORO1C, chr12) + sub + verdict + reads tabs + genomeHead
    const ins = dom.viewInsertion({ args: ["9483"], query: new URLSearchParams() }).node;
    const h1 = ins.findAll(n => n.tag === "h1")[0];
    assert.match(readTip(h1.findAll(n => n.textContent === "KSHV")[0]), /Kaposi's sarcoma-associated herpesvirus/);
    assert.match(readTip(h1.findAll(n => n.tag === "a" && n.textContent === "CORO1C")[0]), /coronin 1C/);
    assert.match(readTip(h1.findAll(n => n.textContent === "chr12")[0]), /chr12 \(hg38\).*133,275,309 bp/s);
    const sub = ins.findAll(n => (n.attrs.class ?? "").includes("sub"))[0];
    assert.match(readTip(sub.findAll(n => n.tag === "a" && n.textContent === "SRR1")[0]), /BC-3.*PRJNA42: KSHV PEL study/s);
    assert.match(readTip(sub.findAll(n => (n.attrs.class ?? "").includes("dtag"))[0]), /Lab cell lines/);
    assert.match(readTip(ins.findAll(n => (n.attrs.class ?? "") === "level")[0]), /Tier 1 · Complete/);
    const vHost = ins.findAll(n => n.tag === "a" && n.attrs["data-key"] === "view-human")[0];
    const vDonor = ins.findAll(n => n.tag === "a" && n.attrs["data-key"] === "view-donor")[0];
    assert.match(readTip(vHost), /Host: hg38/);
    assert.match(readTip(vDonor), /Kaposi's sarcoma-associated herpesvirus/);
    assert.match(readTip(dom.statusTag(dom.TRANSFERS.find(t => t.id === 9484))), /RepeatMasker TE-only BED/);
    const r1 = dom.readsOf(dom.TRANSFERS.find(t => t.id === 9483), "SRR1"), f1 = dom.frameOf(r1);
    const gh = dom.genomeHead(dom.layoutOf(r1.pairs, f1, 800), f1, r1);
    assert.ok(gh.findAll(n => (n.attrs.class ?? "") === "genome human" && /chr12/.test(readTip(n))).length >= 1, "genomeHead human bar carries chr hover tip");
    assert.ok(gh.findAll(n => (n.attrs.class ?? "") === "genome donor" && /Kaposi/.test(readTip(n))).length >= 1, "genomeHead donor bar carries donor hover tip");

    // datasetLine Recipient + insertionsTable Chr & Evidence
    const dl = dom.datasetLine();
    assert.ok(dl.findAll(n => n.textContent === "hg38" && /Host: hg38.*1 chromosome/s.test(readTip(n))).length === 1, "datasetLine Host carries hover tip");
    const insList = dom.viewInsertions({ query: new URLSearchParams() }).node;
    assert.ok(insList.findAll(n => (n.attrs.class ?? "") === "ev" && /Tier 1 · Complete/.test(readTip(n))).length >= 1, "Evidence cell carries tier rule hover tip");
    assert.ok(insList.findAll(n => (n.attrs.class ?? "") === "h-tip" && n.textContent === "chr12" && /133,275,309 bp/.test(readTip(n))).length >= 1, "Chr column carries hover tip");

    // viewGenes, viewGene, viewDonor, viewSamples, viewQualityOf, viewPlaces
    const gList = dom.viewGenes({ query: new URLSearchParams() }).node;
    assert.ok(gList.findAll(n => n.tag === "a" && n.textContent === "CORO1C" && /coronin 1C/.test(readTip(n))).length >= 1, "Hotspots Genes column links with hover tip");
    const gOne = dom.viewGene({ args: ["CORO1C"], query: new URLSearchParams() }).node;
    assert.match(readTip(gOne.findAll(n => n.tag === "h1")[0].findAll(n => n.textContent === "CORO1C")[0]), /coronin 1C/);
    assert.match(readTip(gOne.findAll(n => (n.attrs.class ?? "").includes("sub"))[0].findAll(n => n.textContent === "chr12")[0]), /133,275,309 bp/);
    const dOne = dom.viewDonor({ args: ["NC_009333.1"], query: new URLSearchParams() }).node;
    assert.match(readTip(dOne.findAll(n => n.tag === "h1")[0].findAll(n => n.textContent === "KSHV")[0]), /Kaposi's sarcoma-associated herpesvirus/);
    const sList = dom.viewSamples({ query: new URLSearchParams() }).node;
    assert.ok(sList.findAll(n => n.textContent === "PRJNA42" && /KSHV PEL study/.test(readTip(n))).length >= 1, "Samples Study column carries hover tip");
    const qOne = dom.viewQualityOf({ args: ["SRR1"], query: new URLSearchParams() }).node;
    assert.match(readTip(qOne.findAll(n => n.tag === "h1")[0].findAll(n => n.textContent === "SRR1")[0]), /BC-3/);
    const pList = dom.viewPlaces({ query: new URLSearchParams() }).node;
    assert.ok(pList.findAll(n => n.textContent === "CORO1C" && /coronin 1C/.test(readTip(n))).length >= 1, "viewPlaces Gene carries hover tip");
    assert.ok(pList.findAll(n => n.textContent === "chr12" && /133,275,309 bp/.test(readTip(n))).length >= 1, "viewPlaces Chr carries hover tip");
    assert.ok(pList.findAll(n => n.textContent === "SRR1" && /BC-3/.test(readTip(n))).length >= 1, "viewPlaces Sample carries hover tip");
  });
  check("cross-species TE upgrade UI: source/comp filters, extraTags without statusTag collision, orthogonal modality/context, long_reads/5mC, and Methods #m-addons/#m-longread", () => {
    const bpL = { flank: "L", recipient: 1000, donor: 50, donor_chrom: "hiv1", orientation: "+", fragments: 6, split: 6, clipped: 0, reach: [70, 70] };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 900, stop: 1100, samples: ["S_ONT"], n_samples: 1, meth: { n_span: 3, n_simplex_q20: 2, n_duplex: 1, host_pct: 78, ins_pct: 72, n_cpg: 28, ok: true, cgi_masked: false }, breakpoint: bpL, joins: [bpL], loci: ["S_ONT:1"] },
        { ...engineCall(2, { tier: 2 }), virus: "is_x", chr: "chrM", start: 200, stop: 400, samples: ["S_CL"], n_samples: 1, source: "assembled", compartment: "mitochondrial", breakpoint: bpL, joins: [bpL], loci: ["S_CL:2"] },
      ]),
      donor: { name: "panel", length: 12000, genes: [{ contig: "is_x", name: "IS_cass", start: 1, end: 500, strand: "+", kind: "IS" }, { contig: "is_x", name: "phage_arm", start: 501, end: 1500, strand: "+", kind: "phage" }], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }, { name: "is_x", label: "IS_Phage", kind: "bacterial_te", length: 1500 }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 100000], ["chrM", 16569]] },
      samples: [
        { name: "S_ONT", stage: "done", modality: "ont", tissue: "colon biopsy", tissue_context: "mucosal" },
        { name: "S_CL", stage: "done", modality: "clonal", wga: true, tissue: "saliva", disease: "Chlamydia" },
      ],
      loci: [
        { key: "S_ONT:1", id: 1, chr: "chr1", start: 900, stop: 1100, sample: "S_ONT", source: "longread", pairs: 7, fragments: 7, split: 6, discordant: 1, shared: 0, breakpoints: [bpL], detail: [[0, "S_ONT.1", [[930, 1000, 0, 70, "+"]], [[50, 119, 70, 0, "+", "hiv1"]], 3]], long_reads: [["ont_r1", 4000, [0, 1500, "+"], [1500, 2500, "+", 0], [2500, 4000, "+"], 1, "789" + ".".repeat(26) + "678"]] },
        { key: "S_CL:2", id: 2, chr: "chrM", start: 200, stop: 400, sample: "S_CL", pairs: 5, fragments: 5, split: 5, discordant: 0, shared: 0, breakpoints: [bpL], detail: [], source: "assembled" },
      ],
    });
    // Source & comp filters + 90-check parity
    assert.equal(dom.count({ source: "assembled", tier: "all" }), 1);
    assert.equal(dom.count({ comp: "mitochondrial", tier: "all" }), 1);
    assert.equal(dom.count({ source: "library", comp: "nuclear", tier: "all" }), 1);
    const t1 = dom.TRANSFERS.find(t => t.id === 1), t2 = dom.TRANSFERS.find(t => t.id === 2);
    // extraTags keeps statusTag untouched while emitting 5mC ✓, Assembled (no Proven badge)
    const ex1 = dom.extraTags(t1).map(n => n.textContent);
    assert.ok(ex1.includes("5mC ✓") && !ex1.includes("Proven"), `extraTags t1: ${JSON.stringify(ex1)}`);
    assert.ok(dom.extraTags(t2).map(n => n.textContent).includes("Assembled"));
    // Modality & context orthogonal to 5 MECE SAMPLE_GROUPS
    same(api.SAMPLE_GROUPS.map(g => g.key), ["control_cell_line", "control_primary", "primary_blood", "primary_solid", "primary_tumor"]);
    assert.equal(dom.sampleModalityTag("S_ONT").textContent, "ONT");
    assert.equal(dom.sampleModalityTag("S_CL").textContent, "WGA");
    const ctxTxt = dom.ctxChips({ tier: "all" }, undefined, "samples").textContent;
    assert.ok(ctxTxt.includes("Mucosal 1") && ctxTxt.includes("Intracellular 1"), `ctxChips: ${ctxTxt}`);
    const sNode = dom.viewSamples({ query: new URLSearchParams() }).node;
    const sMetas = sNode.findAll(n => (n.attrs.class ?? "").split(" ").includes("s-meta"));
    assert.equal(sMetas.length, 2);
    assert.deepEqual(sMetas.map(m => m.textContent), ["ONT", "WGA"]);
    assert.ok(!dom.sampleDonorFacts({ name: "S_ONT", tissue: "colon biopsy", tissue_context: "mucosal" }).includes("Context:"), "no Context: in sampleDonorFacts");
    // chrM badge in insertionsTable and single-molecule long_reads row in drawAcross
    const insNode = dom.viewInsertions({ query: new URLSearchParams("tier=all") }).node;
    assert.ok(insNode.textContent.includes("chrM"), "chrM badge shown in insertions table");
    const r1 = dom.readsOf(t1, "S_ONT");
    assert.equal(r1.longReads.length, 1);
    const lrHost = domContext.document.createElement("div");
    dom.drawAcross(lrHost, r1, r1.pairs, r1.pairs);
    assert.ok(lrHost.textContent.includes("Single-molecule long reads") && lrHost.findAll(n => (n.attrs.class ?? "").includes("lr-cpg-b")).length > 0, "drawAcross renders long_reads with batched CpG stripe");
    // Methods page includes #m-addons and #m-longread with SVGs
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    assert.ok(help.findAll(n => n.attrs.id === "m-addons").length === 1 && help.findAll(n => n.attrs.id === "m-longread").length === 1, "Methods includes #m-addons and #m-longread");
    assert.ok(help.textContent.includes("Saved archives keep") && help.textContent.includes("5 false-positive guards") && help.textContent.includes("bacterial 6mA/4mC"));
  });
  check("Chromosomes dense binning, unplaced contig folding, and .chr-bar space separation (no '122' gluing in #/check)", () => {
    const denseTransfers = [];
    for (let i = 1; i <= 260; i++) {
      const chr = i === 260 ? "chrUn_KI270438v1" : (i % 2 === 0 ? "chr12" : "chr1");
      denseTransfers.push({ ...engineCall(i, { tier: i <= 5 ? 1 : 3 }), virus: "hiv1", chr, start: 1000 * i, stop: 1000 * i + 200, genes: i === 1 ? "MYC" : "", samples: ["S1"], n_samples: 1, loci: [] });
    }
    dom.adopt({
      ...documentOf(NEW_LEGEND, denseTransfers),
      donor: { name: "panel", length: 12000, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 300000], ["chr12", 300000], ["chrUn_KI270438v1", 300000]] },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }],
      loci: [],
    });
    const ov = dom.overviewBlock({ tier: "all" });
    ov.findAll(n => n.tag === "button" && n.textContent === "Chromosomes")[0].click();
    const bars = ov.findAll(n => n.attrs.class === "chr-bar");
    const chr12Bar = bars.find(n => (n.findAll(c => c.attrs.class === "chr-name")[0]?.textContent ?? "") === "12");
    assert.ok(chr12Bar && /\b12\s+129\b/.test(chr12Bar.textContent), `chr-bar must separate label & count: ${chr12Bar?.textContent}`);
    assert.ok(ov.findAll(n => n.tag === "details" && n.attrs.class === "chr-unplaced").length === 1, "unplaced contigs fold into <details class='chr-unplaced'>");
    const mainBars = ov.findAll(n => n.attrs.class === "chr-bars")[0].findAll(n => n.attrs.class === "chr-bar");
    assert.equal(mainBars.length, 2, "only canonical chr1 and chr12 stay in primary .chr-bars");
    assert.ok(ov.findAll(n => (n.attrs.class ?? "").includes("dense-bin")).length > 0, "band mode draws dense-bin histogram bars above 250 insertions");
    const trkHost = domContext.document.createElement("div");
    dom.genomeStrip(trkHost, dom.TRANSFERS, "tracks");
    assert.ok(trkHost.findAll(n => (n.attrs.class ?? "").includes("dense-bin")).length > 0, "tracks mode draws dense-bin histogram bars above 250 insertions");
  });
  check("Run page displays live download speed tile, Download (Mbps) chart with 50 Mbps line, idle state, fallback, and folded table columns", () => {
    const baseDoc = (finished, telemetry, usage = {}) => ({
      ...documentOf(NEW_LEGEND, []),
      meta: { ...documentOf(NEW_LEGEND, []).meta, finished },
      samples: [{ name: "S1", stage: finished ? "done" : "reading" }, { name: "S2", stage: "reading" }],
      run: { threads: 32, memory_gb: 30, telemetry, usage, jobs: [] },
    });
    // Live with download speed
    dom.setLiveTelemetry([]);
    dom.setLiveStages(new Map([["S1", { stage: "reading", since: 0 }], ["S2", { stage: "reading", since: 0 }]]));
    dom.adopt(baseDoc(false, [
      { t: 0, cpu: 20, cores: [20], memory_gb: 4, read_mb_s: 0, write_mb_s: 0, down_mbps: 12.0 },
      { t: 5, cpu: 40, cores: [40], memory_gb: 5, read_mb_s: 0, write_mb_s: 0, down_mbps: 48.2 },
    ]));
    const prevCreate = domContext.document.createElement;
    domContext.document.createElement = tag => {
      const node = prevCreate(tag);
      if (tag === "canvas") node.getContext = () => ({ scale() {}, fillRect() {}, fillText() {} });
      return node;
    };
    try {
      const liveRun = dom.viewRun().node;
      dom.redrawAll();
      const firstDl = liveRun.findAll(n => n.tag === "dl" && (n.attrs.class ?? "") === "facts")[0];
      const firstSvg = liveRun.findAll(n => n.tag === "svg")[0];
      const liveText = liveRun.textContent;
      assert.match(liveText, /Download48\.2 Mbps/, `live download tile missing: ${liveText}`);
      assert.match(liveText, /avg 30\.1 · peak 48\.2 Mbps · 2 active/, `live download note missing: ${liveText}`);
      assert.ok(liveText.includes("Download (Mbps)") && liveText.includes("50 Mbps"), "Download (Mbps) panel or 50 Mbps cap line missing");
      dom.setLiveTelemetry([{ t: 15, cpu: 45, cores: [45], memory_gb: 5.2, read_mb_s: 0, write_mb_s: 0, down_mbps: 112.5 }]);
      assert.equal(dom.updateRunLive(), true, "updateRunLive patches Run page in place");
      assert.equal(liveRun.findAll(n => n.tag === "dl" && (n.attrs.class ?? "") === "facts")[0], firstDl, "updateRunLive reuses facts node");
      assert.equal(liveRun.findAll(n => n.tag === "svg")[0], firstSvg, "updateRunLive reuses SVG node");
      assert.match(liveRun.textContent, /Download112\.5 Mbps/, "updateRunLive updates live download value in place");
      assert.ok(app.includes("updateRunLive()"), "app.js uses updateRunLive() inside paintStatus");
      assert.ok(app.includes('"../out/status.json"') && app.includes('first.endsWith("status.json")'), "app.js routes out_enriched status.json polling to ../out/status.json");
      // Adaptive cadence on downsampled long runs (dt=70s) + canvas textAlign reset
      dom.adopt(baseDoc(false, [0, 70, 140, 210].map(t => ({ t, cpu: 60, cores: [80], memory_gb: 5, read_mb_s: 0, write_mb_s: 0 }))));
      dom.setLiveTelemetry([{ t: 290, cpu: 70, cores: [90], memory_gb: 6, read_mb_s: 0, write_mb_s: 0 }, { t: 291, cpu: 72, cores: [95], memory_gb: 6, read_mb_s: 0, write_mb_s: 0 }]);
      const aligns = [], rects = [];
      domContext.document.createElement = tag => {
        const node = prevCreate(tag);
        if (tag === "canvas") node.getContext = () => ({ textAlign: "", scale() {}, setTransform() {}, clearRect() {}, fillRect(rx, ry, rw) { rects.push({ rx, ry, rw }); }, fillText(txt) { if (String(txt).startsWith("Per-thread")) aligns.push(this.textAlign); } });
        return node;
      };
      const longRun = dom.viewRun().node;
      dom.redrawAll();
      dom.updateRunLive();
      const linePaths = longRun.findAll(n => n.tag === "path" && n.attrs.fill === "none");
      assert.ok(linePaths.some(p => /L/.test(p.attrs.d ?? "") && p.attrs.d.split("L").length >= 5), `70s telemetry must stay connected in one path: ${linePaths.map(p => p.attrs.d).join(" | ")}`);
      assert.deepEqual(aligns, ["left", "left"], "Per-thread CPU title must reset textAlign=left on every draw");
      assert.ok(rects.some(r => r.ry >= 26 && r.rw > 100), `heatmap buckets must span ~70s cadence, not 5s: ${JSON.stringify(rects.filter(r => r.ry >= 26))}`);
      dom.setLiveTelemetry([]);
      assert.equal(liveRun.findAll(n => n.tag === "details" && /Machine usage table|Jobs table/.test(n.textContent ?? "")).length, 0, "folded usage/jobs tables removed from #/run");
      assert.equal(liveRun.findAll(n => n.attrs.id === "dataset-progress").length, 0, "Active sample progress removed from #/run");
      // Slow (<0.1 Mbps) when active download is 0 Mbps, Idle (0 Mbps) when 0 active downloads
      dom.adopt(baseDoc(false, [{ t: 0, cpu: 10, cores: [10], memory_gb: 3, read_mb_s: 0, write_mb_s: 0, down_mbps: 0 }]));
      assert.match(dom.viewRun().node.textContent, /DownloadSlow \(<0\.1 Mbps\)/, "slow <0.1 Mbps tile missing when activeDl > 0");
      dom.setLiveStages(new Map([["S1", { stage: "scanning" }]]));
      assert.match(dom.viewRun().node.textContent, /DownloadIdle \(0 Mbps\)/, "idle 0 Mbps tile missing when activeDl === 0");
      dom.setLiveStages(new Map([["S1", { stage: "reading" }], ["S2", { stage: "reading" }]]));
      // Fallback when down_mbps absent on older batch
      dom.adopt(baseDoc(false, [{ t: 0, cpu: 10, cores: [10], memory_gb: 3, read_mb_s: 0, write_mb_s: 0 }]));
      const fbText = dom.viewRun().node.textContent;
      assert.match(fbText, /Download2 downloading/, `fallback active download count missing: ${fbText}`);
      assert.ok(fbText.includes("speed starts on next batch") && !fbText.includes("Download (Mbps)"), "fallback note/no-chart mismatch");
    } finally {
      domContext.document.createElement = prevCreate;
      dom.setLiveStages(new Map());
      dom.setLiveTelemetry([]);
    }
  });
  check("Groups × Donors places +/- icon on right, Donor load (RPM) tooltips/card/glossary render, and style.css drops fold::before", () => {
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 100, stop: 300, samples: ["S1", "S2"], n_samples: 2, loci: [] }]),
      donor: { name: "panel", length: 9181, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }, { name: "kshv", label: "KSHV", kind: "virus", length: 130000 }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 100000]] },
      samples: [
        { name: "S1", stage: "done", study: "PRJ1", sample_group: "primary_blood" },
        { name: "S2", stage: "done", study: "PRJ1", sample_group: "primary_blood" },
      ],
      loci: [],
    });
    dom.overviewState.tab = ""; dom.overviewState.collapsed = false; dom.overviewState.groupBy = "group"; dom.overviewState.expanded.clear();
    const ov = dom.overviewBlock({ tier: "all" });
    const btn = ov.findAll(n => n.tag === "button" && n.attrs.class === "cm-expand")[0];
    assert.ok(btn, ".cm-expand button missing");
    assert.doesNotMatch(btn.textContent, /[▸▾]/, "triangle glyph must not appear");
    assert.equal(btn.children[0]?.tag, "b", "group label must come first");
    assert.equal(btn.children[1]?.attrs?.class, "exp-ico", ".exp-ico badge must sit to the right");
    assert.equal(btn.children[1]?.textContent, "+", "collapsed badge must show +");
    btn.click();
    const btnOpen = ov.findAll(n => n.tag === "button" && n.attrs.class === "cm-expand")[0];
    assert.equal(btnOpen.children[1]?.textContent, "−", "expanded badge must show −");
    const rpmTip = ov.findAll(n => (n.attrs.class ?? "").includes("tipq") && n.textContent === "Donor DNA in sample (reads / M):")[0];
    assert.ok(rpmTip, "Donor DNA in sample (reads / M): legend missing");
    assert.match(readTip(rpmTip), /free or background DNA.*false-positive red flag/s, "RPM hover tooltip missing plain-English explanation");
    assert.ok(ov.textContent.includes("outlined = putative insertion"), "legend missing plain-English outline label");
    const helpText = dom.viewHelp({ query: new URLSearchParams() }).node.textContent;
    assert.ok(helpText.includes("Donor DNA in sample (RPM)") && helpText.includes("Matching donor reads per million read pairs"), "Methods missing plain-English RPM card/glossary");
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.match(css, /\.exp-ico\b/, "style.css must define .exp-ico");
    assert.doesNotMatch(css, /\.fold\s*>\s*summary::before/, "style.css must remove .fold > summary::before");
  });
  check("Phase 1 & 2 add-ons: modality/context/proof filters, overview modes, long-read/5mC/assembly cards, sentinel QC, and Run add-ons panel", () => {
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 100, stop: 300, samples: ["S1"], n_samples: 1, loci: ["L1"], meth: { n_span: 3, n_duplex: 2, n_simplex_q20: 1, host_pct: 64.2, ins_pct: 58.1, n_cpg: 24, ok: true, cgi_masked: false } },
        { ...engineCall(2, { tier: 2 }), virus: "kshv", chr: "chr2", start: 500, stop: 700, samples: ["S2"], n_samples: 1, loci: [], source: "assembled", assembly: { assembly_mode: "two_flank_stubs", merged: false, contig_len: 320, tsd_bp: 5, max_depth: 11, mean_agreement: 0.95, contig_seq: "ACGTACGTACGT", classification: { status: "known_match", top_hit: "VIRAL|NC_032111.1", pident: 93.4, evalue: 1.2e-24, bits: 115, source: "mmseqs2" } } },
        { ...engineCall(3, { tier: 2 }), virus: "hiv1", chr: "chr3", start: 800, stop: 900, samples: ["S3"], n_samples: 1, loci: [] },
      ]),
      meta: { ...documentOf(NEW_LEGEND, []).meta, enriched: true, calling: { alpha: 0.05 } },
      donor: { name: "panel", length: 10000, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }, { name: "kshv", label: "KSHV", kind: "virus", length: 130000 }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 10000], ["chr2", 10000], ["chr3", 10000]] },
      samples: [
        { name: "S1", stage: "done", sequenced: 1000, sample_group: "primary_solid", modality: "ont", tissue_context: "mucosal", sentinel: { checked: 50000, status: "flora", expected: [{ sp: "mucosal_gut", reads: 40, frac: 0.0008, risk: "moderate" }], unexpected: [] } },
        { name: "S2", stage: "done", sequenced: 1000, sample_group: "primary_solid", modality: "clonal", tissue_context: "mucosal", sentinel: { checked: 50000, status: "kitome_mod", expected: [], unexpected: [{ sp: "mouse", reads: 30, frac: 0.0006, risk: "moderate" }] } },
        { name: "S3", stage: "done", sequenced: 1000, sample_group: "primary_blood", sentinel: { checked: 50000, status: "clean", expected: [], unexpected: [] } },
      ],
      loci: [{ key: "L1", sample: "S1", source: "longread", chr: "chr1", start: 100, stop: 300, pairs: 5, fragments: 5, split: 3, discordant: 2, unique: 5, shared: 0, reads: 5, viruses: { hiv1: 5 }, long_reads: [["r1", 12000, [0, 5000, "+"], [5000, 6800, "+", 0], [6800, 12000, "+"], 1, "888....22"], ["r2", 10000, [0, 4000, "+"], [4000, 5800, "+", 0], [5800, 10000, "+"], 0, "777....11"]] }],
      run: { telemetry: [{ t: 0, cpu: 20, cores: [20], memory_gb: 4 }], jobs: [] },
    });
    assert.equal(dom.count({ mod: "clonal" }), 1);
    assert.equal(dom.count({ mod: "ont,clonal" }), 2);
    assert.equal(dom.count({ ctx: "mucosal" }), 2);
    assert.equal(dom.count({ proof: "longread" }), 1);
    assert.equal(dom.count({ proof: "meth_ok" }), 1);
    assert.ok(!dom.proofChips({ tier: "all" }).textContent.includes("Proven"), "proofChips omits Proven");
    assert.equal(dom.count({ proof: "assembled" }), 1);
    const mcEl = dom.modChips({ tier: "all" });
    assert.ok(mcEl.textContent.includes("ONT") && mcEl.textContent.includes("Clonal") && mcEl.textContent.includes("HiFi"), `modChips should show core modalities incl. 0-sample HiFi: ${mcEl.textContent}`);
    assert.ok(mcEl.findAll(n => (n.attrs.class ?? "").includes("zero") && n.textContent.includes("HiFi")).length === 1, "HiFi at 0 renders as .chip.zero");
    const ccEl = dom.ctxChips({ tier: "all" });
    assert.ok(ccEl.textContent.includes("Mucosal") && ccEl.textContent.includes("Inflamed") && ccEl.textContent.includes("Intracellular"), `ctxChips should show all 5 contexts: ${ccEl.textContent}`);
    assert.ok(ccEl.findAll(n => (n.attrs.class ?? "").includes("zero") && n.textContent.includes("Inflamed")).length === 1, "Inflamed at 0 renders as .chip.zero");
    assert.ok(dom.proofChips({ tier: "all" }).textContent.includes("Assembled") && dom.proofChips({ tier: "all" }).textContent.includes("Long-read"));
    dom.overviewState.tab = ""; dom.overviewState.collapsed = false; dom.overviewState.groupBy = "modality";
    const ovMod = dom.overviewBlock({ tier: "all" }).textContent;
    assert.ok(ovMod.includes("By modality") && ovMod.includes("By context") && ovMod.includes("Modality / sample"), `overview missing modality mode: ${ovMod.slice(0, 200)}`);
    dom.overviewState.groupBy = "context";
    assert.ok(dom.overviewBlock({ tier: "all" }).textContent.includes("Context / sample"));
    const mc = dom.methCard({ n_span: 3, n_duplex: 2, n_simplex_q20: 1, host_pct: 64.2, ins_pct: 58.1, n_cpg: 24, ok: true, cgi_masked: false }).textContent;
    assert.ok(mc.includes("64.2%") && mc.includes("58.1%") && mc.includes("Concordant"), `methCard missing values: ${mc}`);
    const ac = dom.assemblyCard({ id: 2, chr: "chr2", start: 500, source: "assembled", assembly: { assembly_mode: "two_flank_stubs", contig_len: 320, tsd_bp: 5, max_depth: 11, mean_agreement: 0.95, contig_seq: "ACGTACGTACGT", classification: { top_hit: "VIRAL|NC_032111.1", pident: 93.4, evalue: 1.2e-24, bits: 115, source: "mmseqs2" } } }).textContent;
    assert.ok(ac.includes("VIRAL|NC_032111.1") && ac.includes("Copy FASTA") && ac.includes("ACGTACGTACGT"), `assemblyCard missing fields: ${ac}`);
    const qText = dom.viewQuality({ args: [] }).node.textContent;
    assert.ok(qText.includes("Background") && qText.includes("Flora") && qText.includes("Kitome mod"), `viewQuality missing Background col: ${qText.slice(0, 300)}`);
    assert.ok(dom.viewSample({ args: ["S2"], query: new URLSearchParams() }).node.textContent.includes("Background species screen"));
    assert.ok(dom.viewSamples({ query: new URLSearchParams() }).node.textContent.includes("Background: 3/3"));
    const lrHost = new FakeNode("div");
    const lrReads = dom.readsOf(dom.TRANSFERS[0], "S1");
    dom.drawPile(lrHost, lrReads, lrReads.pairs, "human", { whole: lrReads.pairs });
    assert.ok(lrHost.textContent.includes("Across join →") && lrHost.textContent.includes("long reads shown in"), `drawPile LR note missing: ${lrHost.textContent}`);
    dom.setLiveAddons({ longread: { target: 50, hifi: 13, ont: 37, done: 2, roi_bams: 1, running: true, note: "SRR1: 20 MiB/s" }, archive: { crams: 4, cram_gb: 9.1, disk_total_gb: 3844, watcher_running: true, sentinel: 4, denovo: 4, mmseqs: 4, rescan_v4: 4, screened: 4 }, enriched: { ready: true, updated: "2026-12-27T06:00:00+11:00" } });
    const prevCreate2 = domContext.document.createElement;
    domContext.document.createElement = tag => { const n = prevCreate2(tag); if (tag === "canvas") n.getContext = () => ({ scale() {}, fillRect() {}, fillText() {} }); return n; };
    try {
      const rText = dom.viewRun().node.textContent;
      assert.ok(rText.includes("Saved archives & offline screening") && rText.includes("4 files"), `run add-ons panel missing: ${rText.slice(0, 400)}`);
      dom.setLiveAddons({ longread: { target: 50, hifi: 13, ont: 37, done: 5, roi_bams: 2, running: true, note: "SRR2: 18 MiB/s" }, archive: { crams: 6, cram_gb: 14.2, disk_total_gb: 3844, watcher_running: true, sentinel: 6, denovo: 6, mmseqs: 6, rescan_v4: 6, screened: 6 }, enriched: { ready: true, updated: "2026-12-27T06:05:00+11:00" } });
      assert.equal(dom.updateRunAddons(), true);
    } finally {
      domContext.document.createElement = prevCreate2;
      dom.setLiveAddons(null);
    }
    assert.ok(!dom.datasetLine().textContent.includes("Enriched"), "datasetLine omits unexplained Enriched pill");
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 100, stop: 300, samples: ["S1"], n_samples: 1, loci: [] }]),
      donor: { name: "panel", length: 10000, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }, { name: "is1", label: "IS1", kind: "bacterial_te", length: 768 }, { name: "ctrl_Ac", label: "Ac", kind: "control", length: 4565 }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 10000]] },
      samples: [{ name: "S1", stage: "done", sequenced: 1000 }],
      loci: [],
    });
    const kcZero = dom.kindChips({});
    assert.ok(kcZero.findAll(n => (n.attrs.class ?? "").includes("zero") && n.textContent.includes("Bacterial-only TEs")).length === 1, "0-hit Bacterial-only TEs renders as .chip.zero");
    assert.ok(kcZero.findAll(n => (n.attrs.class ?? "").includes("zero") && n.textContent.includes("Negative controls")).length === 1, "0-hit Negative controls renders as .chip.zero");
  });
  check("Round 1 regressions: Run usage/pace/steps, model math, overview filters/rendering, chips, and chr strip", () => {
    // [C1+A3] Preserve 1s RUN.usage baseline, >90 strict, dt-weighted tail merge, null when absent
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [
        { name: "S1", stage: "done", reused: true, sequenced: 1000 },
        { name: "S2", stage: "done", reused: false, sequenced: 1000 },
        { name: "S3", stage: "waiting" },
      ],
      meta: { ...documentOf(NEW_LEGEND, []).meta, cohort_target: 100, finished: false },
      run: {
        usage: { seconds: 1000, cpu_mean: 40, cpu_p95: 92, cpu_over_90_share: 0.1, memory_peak_gb: 33.45, read_mb_peak: 3000, write_mb_peak: 1900, gpu_mean: 5, gpu_peak: 98, down_mbps_mean: 150, down_mbps_peak: 2150, down_mbps_now: 40 },
        telemetry: [{ t: 1, cpu: 20, memory_gb: 10, read_mb_s: 100, write_mb_s: 50, gpu: 10, down_mbps: 100 }, { t: 1000, cpu: 30, memory_gb: 12, read_mb_s: 200, write_mb_s: 60, gpu: 20, down_mbps: 200 }, { t: 1101, cpu: 90, memory_gb: 15, read_mb_s: 50, write_mb_s: 40, gpu: 100, down_mbps: 50 }],
        jobs: [],
      },
    });
    const uMerged = dom.effectiveRunUsage(dom.effectiveRunReadings());
    assert.equal(uMerged.read_mb_peak, 3000, "read peak kept from 1s baseline");
    assert.equal(uMerged.write_mb_peak, 1900, "write peak kept from 1s baseline");
    assert.equal(uMerged.memory_peak_gb, 33.45, "RAM peak kept from 1s baseline");
    assert.equal(uMerged.down_mbps_peak, 2150, "down peak kept from 1s baseline");
    assert.equal(uMerged.gpu_peak, 100, "tail peak lifts baseline peak");
    assert.equal(uMerged.cpu_p95, 92, "p95 kept from 1s baseline");
    assert.equal(uMerged.down_mbps_now, 50, "down_mbps_now from last reading");
    assert.ok(uMerged.cpu_over_90_share < 0.1, "cpu=90 is not >90");
    // Missing fields yield null, not 0
    dom.adopt({ ...documentOf(NEW_LEGEND, []), run: { usage: {}, telemetry: [{ t: 0, cpu: 50 }, { t: 10, cpu: 90 }], jobs: [] } });
    const uNull = dom.effectiveRunUsage(dom.effectiveRunReadings());
    assert.equal(uNull.memory_peak_gb, null);
    assert.equal(uNull.read_mb_peak, null);
    assert.equal(uNull.write_mb_peak, null);
    assert.equal(uNull.cpu_over_90_share, 0, "cpu=90 must not count as >90");
    // [C2] cohortPaceBlock counts fresh done only
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { ...documentOf(NEW_LEGEND, []).meta, cohort_target: 100 },
      samples: [{ name: "R1", stage: "done", reused: true }, { name: "R2", stage: "done", reused: true }, { name: "F1", stage: "done" }, { name: "W1", stage: "waiting" }],
      run: { usage: { seconds: 3600 }, telemetry: [], jobs: [] },
    });
    const paceTxt = dom.cohortPaceBlock().textContent;
    assert.ok(paceTxt.includes("3 / 100 WGS") && paceTxt.includes("1 samples/h"), `fresh pace expected: ${paceTxt}`);
    dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "R1", stage: "done", reused: true }], run: { usage: { seconds: 3600 }, telemetry: [], jobs: [] } });
    assert.ok(!dom.cohortPaceBlock().textContent.includes("Throughput"), "0 fresh hides throughput/ETA");
    // [C11c] stepTimes converts MiB->GB
    dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done", profile: { scan: [{ name: "bwa", seconds: 10, cpu_seconds: 20, memory_mb: 6926.1 }] } }], run: { telemetry: [], jobs: [] } });
    assert.ok(dom.viewRun().node.textContent.includes("7.3 GB"), "6926.1 MiB -> 7.26 GB (~7.3 GB)");
    // [C8a-c] parseAgeYears
    assert.ok(Math.abs(dom.parseAgeYears("2", "m") - 2 / 12) < 1e-6);
    assert.ok(Math.abs(dom.parseAgeYears("2", "w") - 2 / 52) < 1e-6);
    assert.ok(Math.abs(dom.parseAgeYears("2", "d") - 2 / 365) < 1e-6);
    assert.ok(Math.abs(dom.parseAgeYears("2h") - 2 / 8760) < 1e-9);
    assert.ok(Math.abs(dom.parseAgeYears("2", "h") - 2 / 8760) < 1e-9);
    assert.equal(dom.parseAgeYears("10o15"), null);
    assert.equal(dom.parseAgeYears("2ot3"), null);
    assert.equal(dom.parseAgeYears("10t12"), null);
    assert.equal(dom.parseAgeYears("10 to 12", "years"), 11);
    assert.equal(dom.parseAgeYears("0-12", "months"), 0.5);
    // [C9a-b] sampleDepthX SE/HiFi/ONT & lookahead
    assert.ok(Math.abs(dom.sampleDepthX({ sequenced: 300_000, modality: "hifi", quality: [{ mate: 1, points: [[15000, 30]] }] }).x - 300_000 * 15000 / 3.1e9) < 0.05);
    assert.ok(Math.abs(dom.sampleDepthX({ sequenced: 300_000, paired: false, quality: [{ mate: 1, points: [[150, 30]] }] }).x - 300_000 * 150 / 3.1e9) < 0.005);
    assert.equal(dom.sampleDepthX({ sequenced: 0, description: "10X Visium | 500M reads" }), null);
    assert.equal(dom.sampleDepthX({ sequenced: 0, description: "10x PBMC library" }), null);
    assert.equal(dom.sampleDepthX({ sequenced: 0, description: "5x buffer wash" }), null);
    // [C3] joinsOf / genesInStretch on linear contig never wraps
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{
        ...engineCall(1, { tier: 1 }), virus: "lin",
        breakpoint: joinFor(100, { flank: "L", donor: 131221, orientation: "-", donor_chrom: "lin" }),
        joins: [joinFor(100, { flank: "L", donor: 131221, orientation: "-", donor_chrom: "lin" }), joinFor(105, { flank: "R", donor: 131249, orientation: "-", donor_chrom: "lin" })],
      }]),
      donor: { name: "p", length: 138000, contigs: [{ name: "lin", label: "LIN", kind: "virus", length: 138000, circular: false }], genes: [{ contig: "lin", name: "G1", start: 1000, end: 2000, kind: "gene" }, { contig: "lin", name: "G2", start: 131200, end: 131300, kind: "gene" }] },
    });
    const jLin = dom.joinsOf(dom.TRANSFERS[0]);
    assert.equal(jLin.stretch.kind, "span");
    same([jLin.stretch.from, jLin.stretch.to], [131221, 131249]);
    same(dom.genesInStretch(jLin.stretch, jLin.contig).map(g => g.name), ["G2"]);
    // [V7] kindChips counts human_repeat?.inside; [A2] extraTags cgi_masked muted
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "te1", human_repeat: { inside: false, distance: 74 }, meth: { cgi_masked: true, ok: true, n_cpg: 10 } },
        { ...engineCall(2, { tier: 1 }), virus: "te1", human_repeat: { inside: true, distance: 0 }, te_fingerprint: { termini_ok: true, vector_risk: true } },
        { ...engineCall(3, { tier: 0 }), virus: "unk", genes: "G1" },
        { ...engineCall(4, { tier: 1 }), virus: "v1", genes: "G2", samples: ["S1"], n_samples: 1 },
      ]),
      donor: { name: "p", length: 5000, contigs: [{ name: "te1", label: "TE1", kind: "shared_te", length: 1000 }, { name: "unk", label: "Unk", kind: "donor", length: 0 }, { name: "v1", label: "V1", kind: "virus", length: 2000 }] },
      samples: [{ name: "S1", stage: "done", sequenced: 1_000_000, viral_fraction: 0.01, donor_age: "30", sample_group: "primary_solid" }, { name: "S2", stage: "reading", sample_group: "primary_solid" }],
      screen: { donors: [{ name: "v1", label: "V1", kind: "virus", length: 2000 }], cells: [{ donor: "v1", sample: "S1", reads: 25, per_million: 25 }] },
    });
    assert.ok(readTip(dom.kindChips({ tier: "all" }).findAll(n => n.attrs["data-val"] === "shared_te")[0]).includes("1 inside"));
    assert.equal(dom.extraTags(dom.TRANSFERS.find(t => t.id === 1)).find(n => n.textContent === "5mC ?").attrs.class, "dtag muted");
    // [C5+A1] strong RPM in viewSamples & sampleHoverLines
    assert.match(dom.sampleHoverLines("S1").join("\n"), /25 donor RPM/);
    assert.ok(dom.viewSamples({ query: new URLSearchParams() }).node.textContent.includes("25") && !dom.viewSamples({ query: new URLSearchParams() }).node.textContent.includes("10,000"));
    // [C6] cellStatsForSamples divides by sequenced count (1), not total (2)
    const cs = dom.cellStatsForSamples([{ name: "S1", sequenced: 1_000_000 }, { name: "S2" }], "v1", []);
    assert.equal(cs.meanRpm, 25);
    // [V1] Other / unclassified separate bucket; [V8] narrow single-column width; [V14] dynamic cRight / right
    const sigHost = new FakeNode("div"); sigHost.clientWidth = 600;
    dom.drawOverviewSignal(sigHost, { tier: "all" }, dom.TRANSFERS);
    assert.ok(sigHost.textContent.includes("Other / unclassified") && !sigHost.textContent.includes("Bio — virus / other (2)"));
    const cRows = Array.from({ length: 10000 }, (_, i) => ({ v: { donor: "v1", flagCodes: ["short_overhang"], samples: [`S${(i % 33) + 1}`], genes: [], tier: 1 } }));
    const sigNarrow = new FakeNode("div"); sigNarrow.clientWidth = 600;
    dom.drawOverviewSignal(sigNarrow, { tier: "all" }, cRows);
    const sigSvgN = sigNarrow.findAll(n => n.tag === "svg")[0];
    assert.equal(Number(sigSvgN?.attrs?.width), 600, "narrow signal SVG uses full width");
    const cTrack = sigSvgN.findAll(n => n.tag === "rect" && n.attrs.fill === "var(--tint)")[0];
    assert.ok(600 - (Number(cTrack.attrs.x) + Number(cTrack.attrs.width)) > 98, `cRight should grow beyond 98 for '10,000 (100%)'`);
    const sigWide = new FakeNode("div"); sigWide.clientWidth = 1000;
    dom.drawOverviewSignal(sigWide, { tier: "all" }, cRows);
    assert.equal(Number(sigWide.findAll(n => n.tag === "svg")[0]?.attrs?.width), 488, "wide signal SVG splits two columns");
    const famWide = new FakeNode("div"); famWide.clientWidth = 800;
    dom.drawOverviewFamilies(famWide, { tier: "all" }, cRows);
    const fSvg = famWide.findAll(n => n.tag === "svg")[0], fTrack = fSvg.findAll(n => n.tag === "rect" && n.attrs.fill === "var(--tint)")[0];
    assert.ok(Number(fSvg.attrs.width) - (Number(fTrack.attrs.x) + Number(fTrack.attrs.width)) > 118, `family bar right should grow beyond 118 for '10,000 (33 samples)'`);
    // [V2] drawGeneDonorHeatmap doesn't mutate selectGenes cache
    const cached = dom.selectGenes({ tier: "all" }), firstBefore = cached[0].gene;
    const hmHost = new FakeNode("div"); hmHost.clientWidth = 900;
    dom.drawGeneDonorHeatmap(hmHost, { tier: "all" }, dom.TRANSFERS, () => {});
    assert.equal(dom.selectGenes({ tier: "all" })[0].gene, firstBefore);
    // [V6] Between genes hidden when where=exon
    const hmExon = new FakeNode("div"); hmExon.clientWidth = 900;
    dom.drawGeneDonorHeatmap(hmExon, { tier: "all", where: "exon" }, [], () => {});
    assert.ok(!hmExon.textContent.includes("Between genes"));
    // [V13a-b] scatter skips ring when vector_risk is true
    const scHost = new FakeNode("div"); scHost.clientWidth = 800;
    dom.drawOverviewScatter(scHost, { tier: "all" }, [dom.TRANSFERS.find(t => t.id === 2)]);
    assert.equal(scHost.findAll(n => n.attrs.class === "ev-ring").length, 0);
    // [V9] drawCohortCanvas uses css() instead of raw light-dark()
    const origGetCS = domContext.getComputedStyle;
    domContext.getComputedStyle = el => ({ color: el?.style?.color === "var(--ink-2)" ? "rgb(1, 2, 3)" : "rgb(4, 5, 6)", getPropertyValue: () => "light-dark(#000, #fff)" });
    const fills = [];
    const origCE = domContext.document.createElement;
    domContext.document.createElement = tag => { const n = origCE(tag); if (tag === "canvas") n.getContext = () => ({ scale() {}, save() {}, restore() {}, translate() {}, rotate() {}, fillRect() {}, strokeRect() {}, beginPath() {}, arc() {}, fill() {}, fillText() {}, set fillStyle(v) { fills.push(v); } }); return n; };
    try {
      const ch = new FakeNode("div");
      dom.drawCohortCanvas(ch, { tier: "all" }, [{ name: "v1", label: "V1" }]);
      assert.ok(fills.includes("rgb(1, 2, 3)") && !fills.some(f => String(f).includes("light-dark")), `canvas must resolve colors: ${JSON.stringify(fills.slice(0, 6))}`);
    } finally {
      domContext.getComputedStyle = origGetCS;
      domContext.document.createElement = origCE;
    }
    // [V11a] genomeStrip omits single-sample hotspot; [V5] age pool honors sample/mod/ctx; [C10a/V10] & [V12]
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), chr: "chr1", start: 100, stop: 200, samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), chr: "chr1", start: 400, stop: 500, samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 1 }), chr: "chr1", start: 700, stop: 800, samples: ["S2"], n_samples: 1 },
        { ...engineCall(4, { tier: 1 }), chr: "chr1", start: 900, stop: 1000, samples: ["S3"], n_samples: 1 },
      ]),
      samples: [
        { name: "S1", stage: "done", donor_age: "20", modality: "bulk", sample_group: "primary_solid" },
        { name: "S2", stage: "done", donor_age: "50", modality: "bulk", sample_group: "primary_solid" },
        { name: "S3", stage: "done", donor_age: "80", modality: "clonal", sample_group: "primary_solid" },
      ],
      recipient: { name: "hg38", chromosomes: [["chr1", 10000]] },
      hotspots: [{ chr: "chr1", start: 100, stop: 500, transfers: [1, 2] }],
    });
    const gsHost = new FakeNode("div");
    dom.genomeStrip(gsHost, dom.TRANSFERS, "band");
    assert.equal(gsHost.findAll(n => n.attrs.class === "hotspot-band").length, 0, "1-sample hotspot excluded");
    // [V11b] dense band mode marks mixed-chr bins without bogus data-chr filter
    const mixTransfers = [];
    for (let i = 0; i < 130; i++) mixTransfers.push({ ...engineCall(i + 1, { tier: 1 }), chr: "chr1", start: 9900 + i, stop: 9950 + i, samples: ["S1"], n_samples: 1 });
    for (let i = 0; i < 130; i++) mixTransfers.push({ ...engineCall(i + 131, { tier: 1 }), chr: "chr2", start: 1 + i, stop: 50 + i, samples: ["S2"], n_samples: 1 });
    dom.adopt({ ...documentOf(NEW_LEGEND, mixTransfers), recipient: { name: "hg38", chromosomes: [["chr1", 10000], ["chr2", 10000]] }, samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }] });
    const mixHost = new FakeNode("div"); mixHost.clientWidth = 400;
    dom.genomeStrip(mixHost, dom.TRANSFERS, "band");
    const mixBins = mixHost.findAll(n => (n.attrs.class ?? "").includes("dense-bin"));
    assert.ok(mixBins.some(b => !("data-chr" in b.attrs) && readTip(b).includes("Spans multiple chromosomes")), "mixed dense bin omits data-chr");
    // restore 4-transfer age test doc
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), chr: "chr1", start: 100, stop: 200, samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), chr: "chr1", start: 400, stop: 500, samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 1 }), chr: "chr1", start: 700, stop: 800, samples: ["S2"], n_samples: 1 },
        { ...engineCall(4, { tier: 1 }), chr: "chr1", start: 900, stop: 1000, samples: ["S3"], n_samples: 1 },
      ]),
      samples: [
        { name: "S1", stage: "done", donor_age: "20", modality: "bulk", sample_group: "primary_solid" },
        { name: "S2", stage: "done", donor_age: "50", modality: "bulk", sample_group: "primary_solid" },
        { name: "S3", stage: "done", donor_age: "80", modality: "clonal", sample_group: "primary_solid" },
      ],
      recipient: { name: "hg38", chromosomes: [["chr1", 10000]] },
      hotspots: [{ chr: "chr1", start: 100, stop: 500, transfers: [1, 2] }],
    });
    const ageHost = new FakeNode("div"); ageHost.clientWidth = 800;
    dom.drawOverviewAge(ageHost, { mod: "clonal" }, dom.TRANSFERS, () => {});
    assert.ok(ageHost.textContent.includes("Open Ageing tab"), `overview age redirects to #/ageing: ${ageHost.textContent.slice(0, 200)}`);
    // [V3] donor filter preserved in By family; [V4] excluded child row shows 0
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "d1", genes: "G1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), virus: "d2", genes: "G1", samples: ["S1"], n_samples: 1 },
      ]),
      donor: { name: "p", length: 5000, contigs: [{ name: "d1", label: "D1", kind: "bacterial_te", length: 1000, info: { Family: "F1" } }, { name: "d2", label: "D2", kind: "bacterial_te", length: 1000, info: { Family: "F1" } }] },
      samples: [{ name: "S1", stage: "done", sequenced: 1000, study: "ST1" }, { name: "S2", stage: "done", sequenced: 1000, study: "ST1" }],
    });
    const famHost = new FakeNode("div"); famHost.clientWidth = 800;
    dom.drawOverviewFamilies(famHost, { donor: ["d1"] }, dom.TRANSFERS.filter(t => t.v.donor === "d1"));
    const famCnt = famHost.findAll(n => n.attrs["data-count"] != null)[0];
    assert.equal(famCnt?.attrs["data-count"], "1", "By family preserves donor filter");
    dom.overviewState.tab = "cohort"; dom.overviewState.groupBy = "study"; dom.overviewState.expanded = new Set(["ST1"]);
    const cohOv = dom.overviewBlock({ sample: "S2" });
    const s1Row = cohOv.findAll(n => n.tag === "tr" && n.attrs.class === "cm-child" && n.textContent.includes("S1"))[0];
    assert.equal(s1Row?.findAll(n => n.attrs["data-count"] != null).length ?? 0, 0, "excluded sample child row must not count");
  });
  check("Round 2 regressions: checks/homology/molecule dedup, rs-bar, genomeHead/TSD/longReads, donorTrack, te/meth/assembly, sequence", () => {
    // [C1] Negative microhomology is n/a in 13-checks.js (never triggers long_homology)
    dom.adopt(documentOf(NEW_LEGEND, [engineCall(1, { tier: 1, point: { microhomology: -24, reach: [80, 80] } })]));
    const negC = dom.TRANSFERS[0].v.checks;
    assert.equal(negC.states[at("homology")], "na");
    assert.ok(!negC.codes.includes("long_homology"));
    // [C10] pairEvidence deduplicates length-trimmed copies of the same molecule start
    const pe = dom.pairEvidence([{ chr: "chr1", detail: [
      [0, "r1", [[100, 240, 0, 0, "+"]], [[50, 190, 0, 0, "+"]], 2],
      [0, "r2", [[100, 220, 0, 0, "+"]], [[50, 175, 0, 0, "+"]], 2],
    ] }]);
    assert.equal(pe.distinct, 1, "trimmed copy sharing start coord counts as 1 molecule");
    // [C12a-b] heldText uses v.tier (T4) and joined prints both L/R split counts
    dom.adopt(documentOf(NEW_LEGEND, [{
      ...engineCall(1, { tier: 4, held: 1, flags: [flag("organism_background", "kitome")] }),
      both_flanks: true,
      breakpoint: joinFor(1100, { flank: "L", split: 5, reach: [70, 70] }),
      joins: [joinFor(1100, { flank: "L", split: 5, reach: [70, 70] }), joinFor(1104, { flank: "R", split: 1, reach: [70, 70] })],
    }]));
    const d1 = dom.TRANSFERS[0].v.detail;
    assert.match(d1.cautions[0].text, /lowered to Tier 4 · Low/, "heldText uses actual v.tier");
    assert.equal(d1.rows.find(r => r.key === "joined").value, "L 5, R 1 split fragments");
    // [V1] readsBlock rs-bar never double-counts weak or expanded PCR copies
    const dupLoc = { key: "S1:1", chr: "chr1", start: 900, stop: 1200, sample: "S1", pairs: 4, fragments: 2, split: 0, discordant: 4, shared: 0, breakpoints: [], detail: [
      [0, "s1", [[950, 1099, 0, 0, "+"]], [[50, 199, 0, 0, "+"]], 2],
      [0, "s2", [[950, 1099, 0, 0, "+"]], [[50, 199, 0, 0, "+"]], 2],
      [0, "w1", [[960, 1109, 0, 0, "+"]], [[60, 209, 0, 0, "+"]], 0],
      [0, "w2", [[960, 1109, 0, 0, "+"]], [[60, 209, 0, 0, "+"]], 0],
    ] };
    dom.adopt({ ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 2 }), loci: ["S1:1"], reads: 4, discordant: 4, fragments: 2 }]), loci: [dupLoc] });
    const rObj = dom.readsOf(dom.TRANSFERS[0], "S1");
    const rb = dom.readsBlock(rObj, { view: "", at: () => "#", href: () => "#", key: "r2-col", title: "Reads", weak: "show" });
    rb.isConnected = true; dom.redrawAll(); rb.isConnected = false;
    const rsBar = rb.findAll(n => n.attrs.class === "rs-bar")[0];
    assert.ok(rsBar && readTip(rsBar).includes("strong hybrid/other: 1 (25%)") && readTip(rsBar).includes("PCR copies: 1 (25%)") && readTip(rsBar).includes("weak pairs: 2 (50%)"), `rs-bar tip: ${readTip(rsBar)}`);
    const rbExp = dom.readsBlock(rObj, { view: "", at: () => "#", href: () => "#", key: "r2-exp", title: "Reads", copies: true, weak: "show" });
    rbExp.isConnected = true; dom.redrawAll(); rbExp.isConnected = false;
    const rsBarExp = rbExp.findAll(n => n.attrs.class === "rs-bar")[0];
    assert.ok(rsBarExp && readTip(rsBarExp).includes("strong hybrid/other: 1 (25%)") && readTip(rsBarExp).includes("PCR copies: 1 (25%)") && readTip(rsBarExp).includes("weak pairs: 2 (50%)"), `expanded rs-bar tip: ${readTip(rsBarExp)}`);
    // [V2] genomeHead offsets tsd-pill below two-line coords when tight (<150px)
    const frT = { left: { side: "left", at: 1000, donor: 10, state: "read" }, right: { side: "right", at: 1004, donor: 40, state: "read" }, joinDonor: "d", whole: 31 };
    const headTight = dom.genomeHead({ x: { from: 0, left: 100, donorL: 100, middle0: 120, middle1: 140, donorR: 140, right: 140, to: 300 }, k: 1, humanL: 100, humanR: 140, has: { hl: true, hr: true }, width: 300, narrow: false, farL: false, farR: false, zone: 34, tsd: { bp: 5, seq: "ACGTA", start: 1000, end: 1004, match: true } }, frT, { chr: "chr1", donor: "d" });
    const pillRect = headTight.findAll(n => n.attrs.class === "tsd-pill")[0].findAll(n => n.tag === "rect")[0];
    assert.equal(Number(headTight.attrs.height), 96);
    assert.ok(Number(pillRect.attrs.y) >= 69, `pill y=${pillRect.attrs.y} must clear two-line coord at y=65`);
    // [V6] negative tsd_bp -> del; [V7] single Host flanks bar
    assert.equal(dom.methCard({ n_span: 2, n_cpg: 10, host_pct: 60, ins_pct: 55, ok: true }).findAll(n => n.attrs.class === "meth-row").length, 2);
    assert.ok(dom.assemblyCard({ id: 1, chr: "chr1", start: 100, source: "assembled", assembly: { tsd_bp: -25 } }).textContent.includes("25 bp del"));
    // [V8 / L2-11] appendLongReads reserves 44px for duplex label regardless of copiesColumn (width vs full)
    const lrG = new FakeNode("div");
    dom.appendLongReads(lrG, { longReads: [["lr1", 1000, [0, 300, "+"], [300, 700, "+", 0], [700, 1000, "+"], 1, "5555"]] }, 360, 400);
    const dxText = lrG.findAll(n => n.tag === "text" && n.textContent === "duplex")[0];
    assert.ok(dxText && lrG.findAll(n => n.tag === "rect" && !/rowmark|segmark/.test(n.attrs.class ?? "")).every(r => Number(r.attrs.x) + Number(r.attrs.width) <= 355), "hR bar must not collide with duplex");
    // [V10] genesUnder sees wrapped circular gene piece
    const wrapSvg = dom.genesUnder([{ from: 1, to: 100, x0: 0, x1: 200, x: b => (b - 1) * 2 }], [{ name: "LMP-2A", start: 160000, end: 170000, pieces: [[160000, 165000], [1, 50]] }], 200, { own: false });
    assert.ok(wrapSvg && wrapSvg.textContent.includes("LMP-2A"));
    // [V13] layoutOf lowers k floor to 0.001 so narrow phone width never overflows
    const loN = dom.layoutOf([{ group: "hybrid", human: [[101, 200, 0, 0, "+"], [1800, 1900, 0, 0, "+"], [-3000, -2900, 0, 0, "+"], [5000, 5100, 0, 0, "+"]], donor: [[1, 899, 0, 0, "+"], [901, 1800, 0, 0, "+"]], n: 1 }], { left: { side: "left", at: 1000, donor: 1, up: true, state: "read" }, right: { side: "right", at: 1004, donor: 1800, up: false, state: "read" }, joinDonor: "d", whole: null }, 200);
    assert.ok(loN.k < 0.05 && loN.x.to <= 200.1, `narrow k=${loN.k}, x.to=${loN.x.to}`);
    // [V3/V4/V12/V14] donorTrack pin line matches gene axis, clamps pos<=0, adds lower peak label; geneStrip clamps narrow text
    const dtH = new FakeNode("div"); dtH.clientWidth = 600;
    dom.donorTrack(dtH, { contig: { name: "d", label: "D", length: 1000, genes: [] }, junctions: [{ pos: 0, tier: 1, flank: "L" }, { pos: 500, tier: 2, flank: "R" }], split: "flank", pins: [{ pos: 100, flank: "L" }] });
    const dtSvg = dtH.findAll(n => n.tag === "svg")[0];
    assert.ok(dtSvg.findAll(n => n.tag === "text" && n.attrs.class === "num" && n.textContent === "1").length >= 2, "split histogram draws upper and lower peak labels");
    const pinLine = dtSvg.findAll(n => n.tag === "line" && n.attrs.stroke === "var(--ink)")[0];
    const axisY = dtSvg.findAll(n => n.tag === "line" && n.attrs.class === "axis").at(-1).attrs.y1;
    assert.equal(pinLine.attrs.y2, axisY, "pin guide y2 must match final gene axis y");
    const gsN = new FakeNode("div"); gsN.clientWidth = 120;
    dom.geneStrip(gsN, { chr: "chr1", start: 100, stop: 200, v: { at: 150, tier: 1, point: null, locusText: "chr1:150" }, gene_models: [{ name: "VERY_LONG_GENE_NAME", start: 1, end: 500, strand: "+", exons: [] }] });
    assert.ok(Number(gsN.findAll(n => n.tag === "text" && n.textContent.includes("VERY_LONG_GENE_NAME"))[0].attrs.x) >= 0, "geneStrip label x must stay >= 0");
    // [V10/V11/A1] sequenceBlock sorts reversed ?region, sees wrapped gene piece, and uses tier||9 %9
    let seqApi = null;
    const prevLater = domContext.later, origSeqCE = domContext.document.createElement;
    domContext.later = fn => fn();
    domContext.document.createElement = tag => Object.assign(origSeqCE(tag), { getBoundingClientRect: () => ({ width: 820 }), querySelector: () => null, scrollIntoView() {}, remove() {}, clientHeight: 400, scrollTop: 0 });
    try {
      const seqBox = dom.sequenceBlock({ name: "c", label: "C", length: 100, circular: false, sequence: "A".repeat(100), genes: [{ name: "WG", start: 90, end: 110, pieces: [[90, 100], [1, 10]] }] }, { junctions: [{ pos: 10, transfer: 1, tier: 0, flank: "L" }], region: "50-20" }, api => { seqApi = api; });
      const seqHtml = seqBox.findAll(n => n.attrs.class === "seqline").map(n => n.innerHTML ?? "").join("");
      const seqStatus = seqBox.findAll(n => n.attrs.class === "seqstatus")[0]?.text ?? "";
      assert.ok(seqApi && seqHtml.includes("j0") && !seqHtml.includes("j4"), `ungraded join tier=0 should use j0, not j4`);
      assert.ok(seqStatus.includes("in view: WG") && seqStatus.includes("region 20–50 (31 bases"), `sequenceBlock status: ${seqStatus}`);
    } finally {
      domContext.later = prevLater;
      domContext.document.createElement = origSeqCE;
    }
  });
  check("Round 3 regressions: V1-V12 quality, css cards, runLive/labels, donorState/depthStrips, mStats, samples chips/matrix, pollAddons", () => {
    // [V1] & [V4] viewQuality uses strong RPM when SCREEN.cells exists, viewQualityOf relabels All donor pairs, qcSummaryFacts exact follows samples
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      donor: { name: "p", length: 2000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000 }, { name: "d2", label: "D2", kind: "virus", length: 1000 }] },
      samples: [
        { name: "S1", stage: "done", sequenced: 1_000_000, donor_pairs: 10000, viral_fraction: 0.01, q30: 0.92, duplication: 0.1, alone: 5, read_length: 150, estimated_depth_x: 30, donor_age: "30", sample_group: "primary_solid" },
        { name: "S2", stage: "done", sequenced: 1_000_000, donor_pairs: 20000, viral_fraction: 0.02, q30: 0.90, duplication: 0.12, alone: 6, read_length: 150, estimated_depth_x: 32, donor_age: "40", sample_group: "control_cell_line" },
      ],
      screen: { donors: [{ name: "d1", label: "D1", kind: "virus", length: 1000 }], cells: [{ sample: "S1", donor: "d1", reads: 25, per_million: 25 }] },
    });
    const qv = dom.viewQuality({ args: [], query: new URLSearchParams() }).node;
    assert.ok(qv.textContent.includes("25") && !qv.textContent.includes("10,000"), `viewQuality should show strong RPM 25, not all-pair 10,000: ${qv.textContent.slice(0, 400)}`);
    // Check outlier tooltip labels all-pair median distinctly when SCREEN.cells is set
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      donor: { name: "p", length: 1000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000 }] },
      samples: [
        ...Array.from({ length: 6 }, (_, i) => ({ name: `N${i}`, stage: "done", sequenced: 1_000_000, donor_pairs: 1000, viral_fraction: 0.001 + i * 0.00001, q30: 0.92, duplication: 0.1, alone: 5 })),
        { name: "OUT", stage: "done", sequenced: 1_000_000, donor_pairs: 100000, viral_fraction: 0.1, q30: 0.92, duplication: 0.1, alone: 5 },
      ],
      screen: { donors: [{ name: "d1", label: "D1", kind: "virus", length: 1000 }], cells: [{ sample: "OUT", donor: "d1", reads: 25, per_million: 25 }] },
    });
    const qOdd = dom.viewQuality({ args: [], query: new URLSearchParams() }).node.findAll(n => n.attrs.class === "oddone" && n.attrs.title?.includes("all-pair median"));
    assert.ok(qOdd.length === 1, "outlier tooltip labels all-pair median when SCREEN.cells is set");
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      donor: { name: "p", length: 2000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000 }, { name: "d2", label: "D2", kind: "virus", length: 1000 }] },
      samples: [
        { name: "S1", stage: "done", sequenced: 1_000_000, donor_pairs: 10000, viral_fraction: 0.01, q30: 0.92, duplication: 0.1, alone: 5, read_length: 150, estimated_depth_x: 30, donor_age: "30", sample_group: "primary_solid" },
        { name: "S2", stage: "done", sequenced: 1_000_000, donor_pairs: 20000, viral_fraction: 0.02, q30: 0.90, duplication: 0.12, alone: 6, read_length: 150, estimated_depth_x: 32, donor_age: "40", sample_group: "control_cell_line" },
      ],
      screen: { donors: [{ name: "d1", label: "D1", kind: "virus", length: 1000 }], cells: [{ sample: "S1", donor: "d1", reads: 25, per_million: 25 }] },
    });
    const qo = dom.viewQualityOf({ args: ["S1"], query: new URLSearchParams() }).node;
    assert.ok(qo.textContent.includes("All donor pairs"), "viewQualityOf relabels viral_fraction as All donor pairs");
    const qcs = dom.qcSummaryFacts([{ name: "S1", sequenced: 1e6, estimated_depth_x: 30 }, { name: "S2", sequenced: 1e6, estimated_depth_x: 32 }], []);
    assert.ok(qcs.textContent.includes("~"), `qcSummaryFacts should mark estimated depth with ~: ${qcs.textContent}`);
    // [V3] drawCurve skips empty points and scales pointer X by width / box.width
    const curHost = new FakeNode("div"); curHost.clientWidth = 400;
    dom.drawCurve(curHost, 1, [{ trimmed: false, points: [] }], false);
    assert.equal(curHost.children.length, 0, "empty points must not throw or draw");
    let curveTip = "";
    const prevShowTip = domContext.showTip;
    domContext.showTip = (_x, _y, lines) => { curveTip = lines.join(" | "); };
    try {
      dom.drawCurve(curHost, 1, [{ trimmed: false, points: [[1, 30], [100, 38]] }], false);
      const cSvg = curHost.findAll(n => n.tag === "svg")[0];
      cSvg.getBoundingClientRect = () => ({ left: 0, width: 200 });
      for (const fn of cSvg.listeners.pointermove ?? []) fn({ clientX: 197, clientY: 10 });
      assert.ok(curveTip.includes("base 100"), `scaled pointerMove should hit base 100, got: ${curveTip}`);
    } finally {
      domContext.showTip = prevShowTip;
    }
    // [V2] tablet & phone .c-study rules exist in style.css
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(css.includes(".sheet.cards .c-study { grid-column: 1 / -1; grid-row: 4; }"));
    assert.ok(css.includes(".sheet.cards .c-study { order: 11; grid-column: 1 / -1; }"));
    // [V5/V6/V7] drawHeat short title, >=3600s h:mm:ss label, runLive kept when !charts so updateRunAddons works
    const prevRun = domContext.RUN;
    try {
      dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done" }], run: { telemetry: [], jobs: [], usage: { seconds: 3700 } } });
      dom.setLiveTelemetry([]); dom.setLiveAddons({ longread: { done: 1, target: 50, hifi: 1, ont: 0, running: true }, archive: { crams: 2, cram_gb: 3.1, disk_total_gb: 1000, screened: 1 } });
      const vr = dom.viewRun().node;
      vr.isConnected = true;
      assert.equal(dom.updateRunAddons(), true, "updateRunAddons works before telemetry arrives");
      assert.equal(dom.updateRunLive(), false, "updateRunLive returns false when !charts");
      assert.ok(dom.usageTiles([{ t: 0, cores: [10] }], { seconds: 3700 }).textContent.includes("1:01:40") && !dom.usageTiles([{ t: 0, cores: [10] }], { seconds: 3700 }).textContent.includes("h:mm:ss"));
      const heatTexts = [];
      const origCE = domContext.document.createElement;
      domContext.document.createElement = tag => {
        const node = origCE(tag);
        if (tag === "canvas") node.getContext = () => ({ setTransform() {}, scale() {}, clearRect() {}, fillRect() {}, fillText(t) { heatTexts.push(String(t)); } });
        return node;
      };
      try {
        const rc = dom.runCharts([{ t: 0, cpu: 20, memory_gb: 4, cores: [20, 40] }, { t: 4000, cpu: 30, memory_gb: 5, cores: [30, 50] }], [], { seconds: 4000 });
        rc.clientWidth = 340;
        const rg = rc.findAll(n => n.attrs.class === "rungraph")[0];
        rg.clientWidth = 340;
        rc.update([{ t: 0, cpu: 20, memory_gb: 4, cores: [20, 40] }, { t: 4000, cpu: 30, memory_gb: 5, cores: [30, 50] }], [], { seconds: 4000 });
        assert.ok(heatTexts.includes("CPU (2)") && !heatTexts.includes("Per-thread CPU (2)"), `narrow heat title: ${JSON.stringify(heatTexts)}`);
        assert.ok(rc.textContent.includes("Elapsed time (h:mm:ss)"), "axis uses h:mm:ss when >= 3600s");
      } finally { domContext.document.createElement = origCE; }
    } finally {
      dom.setLiveAddons(null);
      if (prevRun !== undefined) domContext.RUN = prevRun;
    }
    // [V8] viewDonor does not mutate donorState.depth from ?sample=, depthStrips guards length 0
    dom.donorState.depth = "sum";
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      donor: { name: "p", length: 2000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000, genes: [] }, { name: "d2", label: "D2", kind: "virus", length: 0, genes: [] }] },
      samples: [{ name: "S1", stage: "done", donor_depth: { bin: 500, contigs: [{ name: "d1", mean: [1, 2] }] } }, { name: "S2", stage: "done", donor_depth: { bin: 500, contigs: [{ name: "d1", mean: [3, 4] }] } }],
    });
    dom.viewDonor({ args: ["d1"], query: new URLSearchParams("sample=S2") });
    assert.equal(dom.donorState.depth, "sum", "?sample= must not leak into global donorState.depth");
    const dsHost = new FakeNode("div");
    dom.depthStrips(dsHost, { name: "d2", label: "D2", length: 0 }, [{ sample: "S1" }], "");
    assert.equal(dsHost.children.length, 0, "depthStrips returns cleanly when contig.length is 0");
    // [V9] mStats uses stageOf(sp), respecting liveStages
    dom.setLiveStages(new Map([["S1", { stage: "scanning" }]]));
    assert.equal(dom.mStats().done.length, 1, "mStats counts live-scanning sample as not done");
    dom.setLiveStages(new Map());
    // [V10] sampleGroupChips(?group=control) & ageChips(?age=known) emit aria-current="true"
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      samples: [
        { name: "S1", stage: "done", donor_age: "30", sample_group: "primary_solid" },
        { name: "S2", stage: "done", donor_age: "40", sample_group: "control_cell_line" },
      ],
    });
    const sgCtl = dom.sampleGroupChips({ group: "control" }, f => `#/samples?group=${f.group ?? ""}`, "samples");
    assert.ok(sgCtl.findAll(n => n.attrs["aria-current"] === "true" && n.attrs["data-val"] === "control").length === 1, "control chip active");
    const saKnown = dom.ageChips({ age: "known" }, f => `#/samples?age=${f.age ?? ""}`, "samples");
    assert.ok(saKnown.findAll(n => n.attrs["aria-current"] === "true" && n.attrs["data-val"] === "known").length === 1, "known age chip active");
    // [V11] matrixBlock snaps effective top to selected option (150, not 100)
    dom.matrixState.top = 100;
    dom.adopt({
      ...documentOf(NEW_LEGEND, Array.from({ length: 151 }, (_, i) => engineCall(i + 1, { tier: 1 }))),
      samples: [{ name: "S1", stage: "done" }],
    });
    const mb = dom.matrixBlock({ tier: "all" });
    assert.ok(mb.textContent.includes("The best 150 of 151"), `matrixBlock hint should snap 100->150: ${mb.textContent}`);
    dom.matrixState.top = 40;
    // [V12] app.js pollAddons prefers ../out/addons_status.json on /out_enriched/ with fallback
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");
    assert.ok(appSrc.includes("../out/addons_status.json") && appSrc.includes('fetch("addons_status.json"') && appSrc.includes("out_enriched"));
  });
  check("Round 4 regressions: C4 rawRow/belongs parity, V1 chips, V2 unannotated, V3 teFold TSD, V4 lazy donor_junctions, V5 ungraded tier0, V6 mStats exact", () => {
    // [C4] rawRow falls back to breakpoint.donor_chrom and belongs does not allow empty raw.donor to match
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: undefined, breakpoint: joinFor(100, { donor_chrom: "NC_002" }) }]),
      donor: { name: "p", length: 2000, contigs: [{ name: "NC_001", label: "D1", kind: "virus", length: 1000 }, { name: "NC_002", label: "D2", kind: "virus", length: 1000 }] },
    });
    assert.equal(dom.rawRow(dom.TRANSFERS[0]).donor, "NC_002");
    assert.equal(dom.belongs(dom.TRANSFERS[0], dom.tidy({ donor: ["NC_001"] })), false);
    assert.equal(dom.belongs(dom.TRANSFERS[0], dom.tidy({ donor: ["NC_002"] })), true);
    // [V1] sampleGroupChips(?group=control) & ageChips(?age=known) emit aria-current="true"
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      samples: [
        { name: "S1", stage: "done", donor_age: "30", sample_group: "primary_solid" },
        { name: "S2", stage: "done", donor_age: "40", sample_group: "control_cell_line" },
      ],
    });
    const igCtl = dom.sampleGroupChips({ group: "control" }, f => `#/insertions?group=${f.group ?? ""}`);
    assert.equal(igCtl.findAll(n => n.attrs["aria-current"] === "true" && n.attrs["data-val"] === "control").length, 1, "insertions control chip active");
    const iaKnown = dom.ageChips({ age: "known" }, f => `#/insertions?age=${f.age ?? ""}`);
    assert.equal(iaKnown.findAll(n => n.attrs["aria-current"] === "true" && n.attrs["data-val"] === "known").length, 1, "insertions known age chip active");
    // [V2] empty genes & empty where renders unannotated, not between genes
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), genes: "", where: "" },
        { ...engineCall(2, { tier: 1 }), genes: "", where: "intergenic" },
      ]),
      meta: { ...documentOf(NEW_LEGEND, []).meta, annotated: true },
    });
    assert.equal(dom.geneCell(dom.TRANSFERS[0])[0].textContent, "unannotated");
    assert.equal(dom.geneCell(dom.TRANSFERS[1])[0].textContent, "between genes");
    const ovHot = new FakeNode("div");
    dom.drawOverviewHotspots(ovHot, { tier: "all" }, dom.TRANSFERS);
    assert.ok(ovHot.textContent.includes("unannotated") && ovHot.textContent.includes("between genes"), `drawOverviewHotspots: ${ovHot.textContent}`);
    // [V3] teFold shows single expected TSD value when [5, 5]
    dom.adopt(documentOf(NEW_LEGEND, [{
      ...engineCall(1, { tier: 1 }),
      te_fingerprint: { family: "HIV-1", class: "retrovirus", verdict: "canonical_transposition", terminal: "LTR", termini_ok: true, left_at_end: true, right_at_end: true, observed_tsd_bp: 5, expected_tsd: [5, 5], vector_risk: false },
    }]));
    const insNode = dom.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    const teFoldEl = insNode.findAll(n => n.attrs.id === "te-fp")[0];
    teFoldEl.make?.();
    const teFoldText = teFoldEl.textContent;
    assert.ok(teFoldText.includes("exp 5 bp") && !teFoldText.includes("5–5"), `teFold TSD: ${teFoldText}`);
    // [V4] viewDonors omits redundant library-numbers fold while rendering donor rows cleanly
    dom.adopt({
      ...documentOf(NEW_LEGEND, [engineCall(1, { tier: 1 })]),
      donor: { name: "p", length: 2000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000, genes: [] }, { name: "d2", label: "D2", kind: "virus", length: 1000, genes: [] }] },
      donor_junctions: [{ transfer: 1, contig: "d1", pos: 10, flank: "L", orientation: "+", fragments: 3 }],
    });
    const donorsNode = dom.viewDonors({ args: [], query: new URLSearchParams("all=1") }).node;
    assert.equal(donorsNode.findAll(n => n.tag === "details" && n.textContent.includes("The whole library in numbers")).length, 0, "redundant library fold removed");
    assert.ok(donorsNode.textContent.includes("D1"), "viewDonors renders donor rows");
    // Compact copy-cleanup regression checks: duplicate Full breakdown button removed (UI-3), no Excluded multi-map footer on Overview
    const insClean = dom.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    assert.equal((insClean.textContent.match(/Full breakdown/g) ?? []).length, 0, "viewInsertion omits duplicate Full breakdown button");
    const ovClean = dom.viewInsertions({ query: new URLSearchParams() }).node;
    assert.ok(!ovClean.textContent.includes("multi-map place"), "viewInsertions omits Excluded multi-map footer");
    // [V5] ungraded tier 0 stays Not graded (not Weak) in viewGenes hotspots, geneHoverLines, and genomeStrip
    const doc0 = {
      ...documentOf(null, [
        { ...engineCall(1, { tier: 0 }), chr: "chr1", start: 100, stop: 200, genes: "G0", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 0 }), chr: "chr1", start: 300, stop: 400, genes: "G0", samples: ["S2"], n_samples: 1 },
      ]),
      meta: { annotated: true, finished: true, graded: false },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }],
      recipient: { name: "hg38", chromosomes: [["chr1", 10000]] },
      hotspots: [{ chr: "chr1", start: 100, stop: 400, transfers: [1, 2] }],
    };
    dom.adopt(doc0);
    assert.ok(dom.geneHoverLines("G0").some(l => l.includes("Not graded")), `geneHoverLines tier 0: ${dom.geneHoverLines("G0")}`);
    const vg0 = dom.viewGenes({ args: [], query: new URLSearchParams() }).node;
    assert.ok(vg0.textContent.includes("Not graded") && !vg0.textContent.includes("Weak"), `viewGenes tier 0: ${vg0.textContent}`);
    // dense genomeStrip bin tip
    const dense0 = Array.from({ length: 260 }, (_, i) => ({ ...engineCall(i + 1, { tier: 0 }), chr: "chr1", start: 100 + i, stop: 120 + i, samples: ["S1"], n_samples: 1 }));
    dom.adopt({ ...doc0, transfers: dense0 });
    const gs0 = new FakeNode("div"); gs0.clientWidth = 400;
    dom.genomeStrip(gs0, dom.TRANSFERS, "band");
    const db0 = gs0.findAll(n => (n.attrs.class ?? "").includes("dense-bin"))[0];
    assert.ok(readTip(db0).includes("not graded") && !readTip(db0).includes("weak"), `genomeStrip tier 0 bin tip: ${readTip(db0)}`);
    // [V6] mStats marks median depth exact only when every defined SAMPLE_DEPTH entry is exact
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [
        { name: "S1", stage: "done", sequenced: 310_000_000, read_length: 150 },
        { name: "S2", stage: "done", estimated_depth_x: 32 },
      ],
    });
    assert.ok(dom.mStats().medDepth.startsWith("~"), `mixed cohort mStats medDepth should have ~, got ${dom.mStats().medDepth}`);
  });
  check("Round 5 regressions: V1 viewPlaces, V2 noGenes, V3 narrow SVG viewBox, V4 genomeHead twoLine, V5 geneHeatFill WCAG AA, V6 print canvas, V7 GPU tile", () => {
    // [V1] viewPlaces distinguishes intergenic vs unannotated
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { ...documentOf(NEW_LEGEND, []).meta, annotated: true },
      loci: [
        { id: 1, key: "S1:1", sample: "S1", chr: "chr1", start: 100, stop: 200, pairs: 5, shared: 5, genes: "", where: "", breakpoints: [] },
        { id: 2, key: "S1:2", sample: "S1", chr: "chr1", start: 300, stop: 400, pairs: 5, shared: 5, genes: "", where: "intergenic", breakpoints: [] },
      ],
    });
    const vpTxt = dom.viewPlaces({ query: new URLSearchParams() }).node.textContent;
    assert.ok(vpTxt.includes("unannotated") && vpTxt.includes("between genes"), `viewPlaces text: ${vpTxt}`);
    // [V2] noGenes distinguishes single unannotated call vs intergenic
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), genes: "", where: "" }]),
      meta: { ...documentOf(NEW_LEGEND, []).meta, annotated: true },
    });
    assert.ok(dom.noGenes(dom.tidy({ tier: "all" }), () => "#").textContent.includes("is unannotated."));
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), genes: "", where: "intergenic" }]),
      meta: { ...documentOf(NEW_LEGEND, []).meta, annotated: true },
    });
    assert.ok(dom.noGenes(dom.tidy({ tier: "all" }), () => "#").textContent.includes("lies between genes."));
    // [V3] drawFamilyBars & drawOverviewSignal expand SVG viewBox cleanly on 300px viewport
    const fbHost = new FakeNode("div"); fbHost.clientWidth = 300;
    dom.drawFamilyBars(fbHost, {}, [{ family: "assembled_unknown", kind: "donor", n: 11986, samples: new Set(["a", "b", "c", "d", "e", "f"]), studies: new Set(["s"]), donors: new Set(["d"]), genes: new Map(), best: 1 }], new Map());
    const fbSvg = fbHost.findAll(n => n.tag === "svg")[0];
    assert.ok(Number(fbSvg.attrs.width) >= 320, `drawFamilyBars viewBox width=${fbSvg.attrs.width}`);
    const sigHost = new FakeNode("div"); sigHost.clientWidth = 300;
    dom.adopt(documentOf(NEW_LEGEND, Array.from({ length: 10 }, (_, i) => engineCall(i + 1, { tier: 1, flags: [flag("long_homology", "long homology at join")] }))));
    dom.drawOverviewSignal(sigHost, {}, dom.TRANSFERS);
    const sigSvg = sigHost.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("signal-cautions"))[0];
    assert.ok(sigSvg && Number(sigSvg.attrs.width) >= 300 && Number(sigSvg.attrs.viewBox.split(" ")[2]) === Number(sigSvg.attrs.width), `signal-cautions width=${sigSvg?.attrs.width}`);
    // [V4] genomeHead twoLine && !tsd gives height >= 72
    const frNoTsd = { left: { side: "left", at: 1000, donor: 10, state: "read" }, right: { side: "right", at: 1050, donor: 40, state: "read" }, joinDonor: "d", whole: 31 };
    const headNoTsd = dom.genomeHead({ x: { from: 0, left: 100, donorL: 100, middle0: 120, middle1: 140, donorR: 140, right: 140, to: 300 }, k: 1, humanL: 100, humanR: 140, has: { hl: true, hr: true }, width: 300, narrow: false, farL: false, farR: false, zone: 34, tsd: null }, frNoTsd, { chr: "chr1", donor: "d" });
    assert.ok(Number(headNoTsd.attrs.height) >= 72, `twoLine without TSD height=${headNoTsd.attrs.height}`);
    // [V5] geneHeatFill WCAG AA >= 4.5:1 across all tiers 0..5 and share percents 24..100 in both light & dark modes
    const hexRgb = hx => (hx.length === 4 ? [1, 2, 3].map(i => parseInt(hx[i] + hx[i], 16)) : [1, 3, 5].map(i => parseInt(hx.slice(i, i + 2), 16)));
    const mixRgb = (a, b, s) => a.map((v, i) => v * s + b[i] * (1 - s));
    const lum = rgb => { const f = c => ((c /= 255) <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4); return 0.2126 * f(rgb[0]) + 0.7152 * f(rgb[1]) + 0.0722 * f(rgb[2]); };
    const cr = (a, b) => { const la = lum(a), lb = lum(b); return (Math.max(la, lb) + 0.05) / (Math.min(la, lb) + 0.05); };
    const lightPal = { tint: hexRgb("#f6f7f9"), 0: hexRgb("#d5d9df"), 1: hexRgb("#3c028a"), 2: hexRgb("#5329b0"), 3: hexRgb("#6247b8"), 4: hexRgb("#6a56a8"), 5: hexRgb("#9c4352") };
    const darkPal = { tint: hexRgb("#1b1c20"), 0: hexRgb("#43464d"), 1: hexRgb("#9b84f7"), 2: hexRgb("#ab98f5"), 3: hexRgb("#c2b6fe"), 4: hexRgb("#ddd9fe"), 5: hexRgb("#cf7c87") };
    for (const tier of [0, 1, 2, 3, 4, 5]) {
      for (let step = 0; step <= 200; step++) {
        const res = dom.geneHeatFill(step, tier, 200);
        const pct = Number(res.bg.match(/(\d+)%/)[1]);
        const [, lf, df] = res.fg.match(/light-dark\(([^,]+),([^)]+)\)/);
        assert.ok(cr(mixRgb(lightPal[tier], lightPal.tint, pct / 100), hexRgb(lf)) >= 4.5, `light contrast fail t${tier} p=${pct}% fg=${lf}`);
        assert.ok(cr(mixRgb(darkPal[tier], darkPal.tint, pct / 100), hexRgb(df)) >= 4.5, `dark contrast fail t${tier} p=${pct}% fg=${df}`);
      }
    }
    // [V6] drawCohortCanvas forces light palette when html.printing is active
    const cFills = [];
    const origCE = domContext.document.createElement, prevTheme = domContext.document.documentElement.dataset.theme;
    const prevContains = domContext.document.documentElement.classList.contains;
    domContext.document.documentElement.dataset.theme = "dark";
    domContext.document.documentElement.classList.contains = c => c === "printing";
    domContext.document.createElement = tag => {
      const node = origCE(tag);
      if (tag === "canvas") node.getContext = () => ({ scale() {}, save() {}, restore() {}, translate() {}, rotate() {}, fillRect() {}, fillText() {}, set fillStyle(v) { cFills.push(String(v)); }, get fillStyle() { return cFills.at(-1) ?? ""; } });
      return node;
    };
    try {
      dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done" }], screen: { donors: [{ name: "d1", label: "D1" }], cells: [] } });
      dom.drawCohortCanvas(new FakeNode("div"), {}, [{ name: "d1", label: "D1" }]);
      assert.ok(cFills.includes("#f2f3f6") && !cFills.includes("#1b1c20"), `printing canvas fills: ${JSON.stringify(cFills.slice(0, 5))}`);
    } finally {
      domContext.document.createElement = origCE;
      domContext.document.documentElement.dataset.theme = prevTheme;
      domContext.document.documentElement.classList.contains = prevContains;
    }
    // [V7] usageTiles omits null gpu_peak / gpu_memory_peak_gb
    const gpuTxt = dom.usageTiles([{ t: 0, gpu: 42 }], { gpu_mean: 42, gpu_peak: null, gpu_memory_peak_gb: null }).textContent;
    assert.ok(gpuTxt.includes("42%") && !gpuTxt.includes("VRAM") && !gpuTxt.includes("–"), `gpuTile null handling: ${gpuTxt}`);
    // Live usageTiles shows latest "now" Wallaby figures with avg/peak/p95/>90% in small print and RUN.memory_limit_gb denominator
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { ...documentOf(NEW_LEGEND, []).meta, finished: false, machine: { memory_gb: 52.6 } },
      samples: [{ name: "S1", stage: "reading" }],
      run: { threads: 32, memory_gb: 42, memory_limit_gb: 47.2, jobs: [], telemetry: [], usage: {} },
    });
    const liveR = [
      { t: 0, cpu: 40, memory_gb: 15, down_mbps: 100, gpu: 10, gpu_memory_gb: 6.0, read_mb_s: 300, write_mb_s: 200, cores: Array(32).fill(40) },
      { t: 10, cpu: 96, memory_gb: 18.2, down_mbps: 48.2, gpu: 0, gpu_memory_gb: 0, read_mb_s: 12, write_mb_s: 4, cores: Array(32).fill(96) },
    ];
    const liveU = dom.effectiveRunUsage(liveR);
    const liveDom = dom.usageTiles(liveR, liveU);
    const livePairs = liveDom.children.map(d => [d.children[0].textContent, d.children[1].children[0]?.textContent ?? "", d.children[1].children[1]?.textContent ?? ""]);
    assert.deepEqual(livePairs.map(p => p[0]), ["CPU", "Download", "Wallaby RAM", "Gate GPU", "Disk read", "Duration"]);
    assert.equal(livePairs[0][1], "96%");
    assert.ok(livePairs[0][2].includes("avg ") && livePairs[0][2].includes("p95 ") && livePairs[0][2].includes(">90% "));
    assert.equal(livePairs[1][1], "48.2 Mbps");
    assert.equal(livePairs[2][1], "18.2 GB");
    assert.ok(livePairs[2][2].includes("of 47.2 GB") && !livePairs[2][2].includes("52.6") && livePairs[2][2].includes("avg ") && livePairs[2][2].includes("peak "));
    assert.equal(livePairs[3][1], "0%");
    assert.ok(livePairs[3][2].includes("VRAM 0 GB") && livePairs[3][2].includes("avg ") && livePairs[3][2].includes("peak "));
    assert.equal(livePairs[4][1], "12 MB/s");
    assert.ok(livePairs[4][2].includes("write 4 MB/s") && livePairs[4][2].includes("peak 300 / 200"));
    assert.ok(!liveDom.textContent.includes(">90% CPU"));
  });
  check("Wallaby disk tile, chart, folded table, runtime_disk overlay, and structured hover pop-up", () => {
    const prevCE = domContext.document.createElement, prevGet = domContext.document.getElementById, prevW = domContext.innerWidth, prevH = domContext.innerHeight;
    const tipEl = new FakeNode("div"); tipEl.offsetWidth = 220; tipEl.offsetHeight = 140; tipEl.hidden = true;
    domContext.document.getElementById = id => (id === "tip" ? tipEl : prevGet(id));
    domContext.innerWidth = 1280; domContext.innerHeight = 900;
    domContext.document.createElement = tag => {
      const n = prevCE(tag);
      if (tag === "canvas") n.getContext = () => ({ setTransform() {}, scale() {}, clearRect() {}, fillRect() {}, fillText() {} });
      return n;
    };
    try {
      const t0 = 1798700000;
      dom.adopt({
        ...documentOf(NEW_LEGEND, []),
        meta: { ...documentOf(NEW_LEGEND, []).meta, finished: false, machine: { memory_gb: 52.6, disk_gb: 1081.1 } },
        samples: [{ name: "S1", stage: "scanning" }],
        run: { threads: 32, memory_gb: 42, memory_limit_gb: 47.2, started: t0, jobs: [], telemetry: [{ t: 0, cpu: 50, memory_gb: 15, cores: [50] }, { t: 100, cpu: 80, memory_gb: 20, cores: [80] }], usage: {} },
      });
      // runtime_disk overlay when status.json lacks disk_used_gb
      dom.setLiveAddons({ runtime_disk: { used_gb: 604.3, total_gb: 1081.1, ts: t0 + 100, series: [[t0, 598.1], [t0 + 100, 604.3]] } });
      const rd = dom.effectiveRunReadings();
      assert.equal(rd[0].disk_used_gb, 598.1, "overlayDisk maps nearest series point");
      assert.equal(rd[1].disk_used_gb, 604.3, "overlayDisk maps latest series point");
      const ru = dom.effectiveRunUsage(rd);
      assert.equal(ru.disk_used_now_gb, 604.3);
      assert.equal(ru.disk_used_peak_gb, 604.3);
      const dt = dom.usageTiles(rd, ru);
      const dPairs = dt.children.map(d => [d.children[0].textContent, d.children[1].children[0]?.textContent ?? "", d.children[1].children[1]?.textContent ?? ""]);
      const dRow = dPairs.find(p => p[0] === "Wallaby disk");
      assert.ok(dRow && dRow[1] === "604.3 GB" && dRow[2].includes("of 1,081 GB") && dRow[2].includes("avg ") && dRow[2].includes("peak 604.3 GB"), `diskTile: ${JSON.stringify(dRow)}`);
      // Chart panel, folded table column, no visible .readout, structured #tip hover & Gantt bar preservation
      const rc = dom.runCharts(rd, [{ job: "scan", sample: "S1", start: 0, end: 100, threads: 8 }], ru);
      rc.update(rd, [{ job: "scan", sample: "S1", start: 0, end: 100, threads: 8 }], ru);
      assert.equal(rc.findAll(n => (n.attrs.class ?? "").includes("readout")).length, 0, "visible .readout removed");
      assert.ok(rc.findAll(n => (n.attrs.class ?? "") === "sr" && n.tag === "output").length === 1, "sr-only output retained");
      assert.ok(rc.textContent.includes("Wallaby disk (GB)"), "Wallaby disk (GB) chart panel drawn");
      assert.equal(rc.findAll(n => n.tag === "details" && /Machine usage table|Jobs table/.test(n.textContent ?? "")).length, 0, "folded tables removed from runCharts");
      const stack = rc.findAll(n => (n.attrs.class ?? "") === "rungraph")[0];
      stack.getBoundingClientRect = () => ({ left: 0, top: 0, width: 900 });
      const gantt = stack.findAll(n => n.tag === "svg" && n.attrs["aria-label"] === "Jobs timeline")[0];
      const barRect = gantt.findAll(n => n.tag === "rect")[0];
      gantt.contains = el => gantt.findAll(n => n === el).length > 0;
      for (const fn of stack.listeners.pointermove ?? []) fn({ target: stack, clientX: 800, clientY: 50 });
      assert.equal(tipEl.hidden, false, "hover shows #tip");
      const kvs = tipEl.findAll(n => (n.attrs.class ?? "").split(/\s+/).includes("kv"));
      assert.ok(kvs.some(k => k.textContent.includes("Wallaby disk") && k.findAll(b => b.tag === "b")[0]?.textContent === "604.3 GB"), `structured .kv bold disk row: ${tipEl.textContent}`);
      assert.ok(kvs.some(k => k.textContent.includes("CPU") && k.findAll(b => b.tag === "b")[0]?.textContent === "80%"), `structured .kv bold CPU row: ${tipEl.textContent}`);
      tipEl.replaceChildren(new FakeNode("#text", "GANTT_BAR_TIP"));
      for (const fn of stack.listeners.pointermove ?? []) fn({ target: barRect, clientX: 200, clientY: 40 });
      assert.equal(tipEl.textContent, "GANTT_BAR_TIP", "hovering Gantt rect does not overwrite bar tooltip");
      for (const fn of stack.listeners.pointerleave ?? []) fn();
      assert.equal(tipEl.hidden, true, "pointerleave hides #tip");
    } finally {
      dom.setLiveAddons(null);
      domContext.document.createElement = prevCE; domContext.document.getElementById = prevGet;
      domContext.innerWidth = prevW; domContext.innerHeight = prevH;
    }
  });
  check("Round 6 regressions: V1 wrap gene clamp, V2 light-mode badge contrast, V3 print heatmap-wrap, V4 assemblyCard null agreement, V5 addons done, C2 effectiveRunUsage", () => {
    // [V1] sequenceBlock clamps o.gene region to contig length on circular wrap gene
    const prevLater = domContext.later, origSeqCE = domContext.document.createElement;
    domContext.later = fn => fn();
    domContext.document.createElement = tag => Object.assign(origSeqCE(tag), { getBoundingClientRect: () => ({ width: 820 }), querySelector: () => null, scrollIntoView() {}, remove() {}, clientHeight: 400, scrollTop: 0 });
    try {
      const sb = dom.sequenceBlock({ name: "c", label: "C", length: 3182, circular: true, sequence: "A".repeat(3182), genes: [{ name: "P", start: 2309, end: 4807, pieces: [[2309, 3182], [1, 1625]] }] }, { gene: "P", junctions: [] }, () => {});
      const st = sb.findAll(n => n.attrs.class === "seqstatus")[0]?.text ?? "";
      assert.ok(st.includes("region 2,309–3,182") && !st.includes("4,807"), `wrap gene region not clamped: ${st}`);
    } finally {
      domContext.later = prevLater;
      domContext.document.createElement = origSeqCE;
    }
    // [V2] & [V3] style.css light-mode badge WCAG AA >= 4.5 on --bg & --tint-2, plus print .heatmap-wrap max-height:none
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(/\.heatmap-wrap\s*\{\s*max-height:\s*none;\s*\}/.test(css), "print CSS resets .heatmap-wrap max-height");
    const hexRgb = hx => (hx.length === 4 ? [1, 2, 3].map(i => parseInt(hx[i] + hx[i], 16)) : [1, 3, 5].map(i => parseInt(hx.slice(i, i + 2), 16)));
    const mix = (a, b, s) => a.map((v, i) => v * s + b[i] * (1 - s));
    const lum = rgb => { const f = c => ((c /= 255) <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4); return 0.2126 * f(rgb[0]) + 0.7152 * f(rgb[1]) + 0.0722 * f(rgb[2]); };
    const cr = (a, b) => { const la = lum(a), lb = lum(b); return (Math.max(la, lb) + 0.05) / (Math.min(la, lb) + 0.05); };
    const checkRule = (re, tokHex, alpha, name) => {
      const m = css.match(re);
      assert.ok(m, `missing darkened light-dark rule for ${name}`);
      const fg = mix(hexRgb(tokHex), [0, 0, 0], Number(m[1]) / 100);
      for (const [bn, bh] of [["--bg", "#ffffff"], ["--tint-2", "#eceef2"]]) {
        assert.ok(cr(fg, mix(hexRgb(tokHex), hexRgb(bh), alpha)) >= 4.5, `${name} contrast <4.5 on ${bn}`);
      }
    };
    checkRule(/\.dtag\.info[^}]*light-dark\(color-mix\(in srgb,var\(--human\) (\d+)%,#000\)/, "#1f6fd6", 0.16, "dtag.info");
    for (const [cls, hx] of [["sg-ctl-cell", "#9333ea"], ["sg-ctl-prim", "#be123c"], ["sg-blood", "#0284c7"], ["sg-solid", "#0f766e"], ["sg-tumor", "#c2410c"]]) {
      checkRule(/\.dtag:is\([^)]+\)[^}]*light-dark\(color-mix\(in srgb,var\(--sg\) (\d+)%,#000\)/, hx, 0.15, `dtag.${cls}`);
    }
    // [V4] assemblyCard omits agreement text when mean_agreement is null
    const asmTxt = dom.assemblyCard({ id: 1, chr: "chr1", start: 100, source: "assembled", assembly: { max_depth: 5, mean_agreement: null, low_complexity: true } }).textContent;
    assert.ok(!asmTxt.includes("agreement") && asmTxt.includes("low complexity"), `assemblyCard null agreement: ${asmTxt}`);
    // [V5] addonsBlock says "Long-read done" when target > 0 && done >= target && !running
    const addTxt = dom.addonsBlock({ longread: { done: 50, target: 50, running: false }, archive: {} }).textContent;
    assert.ok(addTxt.includes("Long-read done") && !addTxt.includes("Long-read idle"), `addonsBlock done hint: ${addTxt}`);
    // [C2a-c] effectiveRunUsage: else uses lastT - t0 and linear p95; if recomputes cpu_p95 on live tail
    dom.adopt({ ...documentOf(NEW_LEGEND, []), run: { telemetry: [{ t: 10000, cpu: 10 }, { t: 11800, cpu: 20 }], usage: {} } });
    dom.setLiveTelemetry([]);
    const uElse = dom.effectiveRunUsage(dom.effectiveRunReadings());
    assert.equal(uElse.seconds, 1800, "sliding window seconds uses lastT - t0");
    assert.equal(uElse.cpu_p95, 19.5, "else cpu_p95 uses linear interpolation");
    dom.adopt({ ...documentOf(NEW_LEGEND, []), run: { telemetry: [{ t: 0, cpu: 10 }], usage: { seconds: 10, cpu_mean: 10, cpu_p95: 10, cpu_over_90_share: 0 } } });
    dom.setLiveTelemetry([{ t: 100, cpu: 99 }, { t: 200, cpu: 99 }]);
    const uIf = dom.effectiveRunUsage(dom.effectiveRunReadings());
    assert.ok(uIf.cpu_p95 > 90, `live tail should update cpu_p95, got ${uIf.cpu_p95}`);
    dom.setLiveTelemetry([]);
  });
  check("Round 7 regressions: C3b parseAgeYears parity, V1 circular findMotifHits", () => {
    // [C3b] JS parseAgeYears mirrors Python word-boundary + leading-space 'm' guard
    assert.equal(dom.parseAgeYears("30 m", ""), 30);
    assert.equal(dom.parseAgeYears("6", "m"), 0.5);
    assert.equal(dom.parseAgeYears("6m", ""), 0.5);
    assert.equal(dom.parseAgeYears("50", "mostly"), 50);
    assert.equal(dom.parseAgeYears("50", "chronic"), 50);
    assert.equal(dom.parseAgeYears("50", "birthday"), 50);
    // [R8 C1/V1] plural years/yrs override conflicting unit param
    assert.equal(dom.parseAgeYears("25 years", "months"), 25);
    assert.equal(dom.parseAgeYears("25 yrs", "months"), 25);
    assert.equal(dom.parseAgeYears("30yrs", "weeks"), 30);
    assert.equal(dom.parseAgeYears("30 years", "days"), 30);
    // [V1] findMotifHits circular origin wrap, non-circular default, and short contig guard
    const lin = dom.findMotifHits("AAAACCCCGGGGTTTT", "TTTAAA");
    assert.equal(lin.length, 0, "linear contig misses wrapped motif");
    const circ = dom.findMotifHits("AAAACCCCGGGGTTTT", "TTTAAA", 500, true);
    assert.ok(circ.length === 1 && circ[0].pos === 14 && circ[0].end === 19, `circular wrapped hit: ${JSON.stringify(circ)}`);
    assert.equal(dom.findMotifHits("AT", "ATGC", 500, true).length, 0, "short contig returns empty");
  });
  check("Round 9 regressions: V1 5000-sample canvas cap, V2 maxFin 180k, V3 CPU undefined threads, V4 moments 1000h/100d, V5 negative TE TSD, V6 300-job note", () => {
    // [V1] drawCohortCanvas caps canvas backing dimensions <= 32767 px on 5,000 samples
    const origCE = domContext.document.createElement;
    domContext.document.createElement = tag => {
      const node = origCE(tag);
      if (tag === "canvas") node.getContext = () => ({ scale() {}, save() {}, restore() {}, translate() {}, rotate() {}, fillRect() {}, fillText() {}, strokeRect() {}, beginPath() {}, arc() {}, fill() {} });
      return node;
    };
    try {
      dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: Array.from({ length: 5000 }, (_, i) => ({ name: `S${i}`, stage: "done" })), screen: { donors: [{ name: "d1", label: "D1" }], cells: [] } });
      const ch = new FakeNode("div");
      dom.drawCohortCanvas(ch, {}, [{ name: "d1", label: "D1" }]);
      const cv = ch.findAll(n => n.tag === "canvas")[0];
      assert.ok(cv.height <= 32767 && ch.textContent.includes("use By group or search"), `canvas height=${cv.height}`);
    } finally { domContext.document.createElement = origCE; }
    // [V2] maxFin handles 180,000 readings without stack overflow
    assert.equal(dom.maxFin(Array.from({ length: 180000 }, (_, i) => i)), 179999);
    assert.equal(dom.maxFin([null, undefined, NaN]), null);
    // [V3] drawLines omits "(undefined threads)" when cores empty and RUN.threads unset
    dom.adopt({ ...documentOf(NEW_LEGEND, []), run: { telemetry: [{ t: 0, cpu: 20, memory_gb: 2, cores: [] }], jobs: [], usage: {} } });
    const rc0 = dom.runCharts([{ t: 0, cpu: 20, memory_gb: 2, cores: [] }], [], {});
    rc0.update([{ t: 0, cpu: 20, memory_gb: 2, cores: [] }], [], {});
    assert.ok(!rc0.textContent.includes("undefined threads") && rc0.textContent.includes("CPU (%)"), `drawLines threads: ${rc0.textContent.slice(0, 120)}`);
    // [V4] moments keeps tick count <= 10 at 1,000 h and 100 d (736 px)
    assert.ok(dom.moments(3600000, 736).length <= 10, `1000h ticks=${dom.moments(3600000, 736).length}`);
    assert.ok(dom.moments(8640000, 736).length <= 10, `100d ticks=${dom.moments(8640000, 736).length}`);
    // [V5] negative teFp.observed_tsd_bp renders as "8 bp del" in fold (diagram deleted in UI-3)
    const negTe = { family: "HIV-1", class: "retrovirus", verdict: "non_terminal", terminal: "LTR", left_at_end: true, right_at_end: true, observed_tsd_bp: -8, expected_tsd: [5, 5], vector_risk: false };
    dom.adopt(documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), te_fingerprint: negTe }]));
    const insN = dom.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    const tf = insN.findAll(n => n.attrs.id === "te-fp")[0];
    tf.make?.();
    assert.ok(tf.textContent.includes("8 bp del") && !tf.textContent.includes("-8 bp"), `teFold neg TSD: ${tf.textContent}`);
  });
  check("Round 10 regressions: V1 matrixChart SVG cap, V2 cohortPaceBlock O(J) wall span, V3 drawCohortCanvas pixel-area cap", () => {
    // [V1] matrixChart caps 5,000 rows so SVG height <= 32,000 and notes truncation
    const mh = new FakeNode("div"); mh.clientWidth = 900;
    const rows5k = Array.from({ length: 5000 }, (_, i) => `S${i}`);
    dom.matrixChart(mh, { rows: rows5k, cols: ["C1", "C2"], fit: true, rowLabel: r => r, colLabel: c => c, cell: () => null, tip: () => [], ariaLabel: "m" });
    const mSvg = mh.findAll(n => n.tag === "svg")[0];
    assert.ok(Number(mSvg.attrs.height) <= 32000 && mh.textContent.includes("of 5,000 rows."), `matrixChart height=${mSvg.attrs.height}`);
    // [V2] cohortPaceBlock precomputes per-sample [minStart, maxEnd] across multi-job samples and ignores samples with no jobs
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }, { name: "S3", stage: "done" }],
      run: {
        usage: { seconds: 3600 }, telemetry: [],
        jobs: [
          { job: "download", sample: "S1", start: 10, end: 110, threads: 0 },
          { job: "scan", sample: "S1", start: 50, end: 210, threads: 4 }, // span 200
          { job: "scan", sample: "S2", start: 100, end: 500, threads: 4 }, // span 400 -> mean 300 (5 min)
          { job: "index", sample: "", start: 0, end: 9999, threads: 1 },
        ],
      },
    });
    const cp = dom.cohortPaceBlock().textContent;
    assert.ok(cp.includes("5 min") && cp.includes("2 samples"), `cohortPaceBlock O(J) wall span: ${cp}`);
    // [V3] drawCohortCanvas caps pixel area <= 268e6 on 3,000 samples × 300 donors
    const origCE = domContext.document.createElement, prevDpr = domContext.window.devicePixelRatio;
    domContext.window.devicePixelRatio = 2;
    domContext.document.createElement = tag => {
      const node = origCE(tag);
      if (tag === "canvas") node.getContext = () => ({ scale() {}, save() {}, restore() {}, translate() {}, rotate() {}, fillRect() {}, fillText() {}, strokeRect() {}, beginPath() {}, arc() {}, fill() {} });
      return node;
    };
    try {
      const d300 = Array.from({ length: 300 }, (_, i) => ({ name: `d${i}`, label: `D${i}` }));
      dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: Array.from({ length: 3000 }, (_, i) => ({ name: `S${i}`, stage: "done" })), screen: { donors: d300, cells: [] } });
      const ch = new FakeNode("div");
      dom.drawCohortCanvas(ch, {}, d300);
      const cv = ch.findAll(n => n.tag === "canvas")[0];
      assert.ok(cv.width * cv.height <= 268e6, `canvas area=${cv.width * cv.height} (>268e6)`);
    } finally { domContext.document.createElement = origCE; domContext.window.devicePixelRatio = prevDpr; }
  });
  check("Round 11 regressions: V1 qcStrip O(S), V2 fieldMenu genes single-pass, V3 viewDonor holders single-pass, V4 viewMatrix 80-col cap", () => {
    // [V1] qcStrip handles 5,000 samples fast with finite bar rects (and handles 0 positive shares)
    const s5k = Array.from({ length: 5000 }, (_, i) => ({ name: `S${i}`, stage: "done", sequenced: 1000 + i, viral_fraction: i % 10 ? 0.001 * (i + 1) : 0 }));
    const qh = new FakeNode("div"); qh.clientWidth = 900;
    const t0 = performance.now();
    dom.qcStrip(qh, s5k);
    const dt = performance.now() - t0;
    const qRects = qh.findAll(n => n.tag === "rect" && n.attrs.fill !== "transparent");
    assert.ok(dt < 1000 && qRects.length > 0 && qRects.every(r => Number.isFinite(Number(r.attrs.height))), `qcStrip 5k dt=${dt.toFixed(0)}ms`);
    const qz = new FakeNode("div"); qz.clientWidth = 400;
    dom.qcStrip(qz, [{ name: "S0", stage: "done", sequenced: 100, viral_fraction: 0 }]);
    assert.ok(qz.findAll(n => n.tag === "svg").length === 1);
    // [V2] fieldMenu("Sample", "sample", ..., "genes") computes exact per-sample distinct gene counts in one pass
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), genes: "G1, G2", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), genes: "G2, G3", samples: ["S1", "S2"], n_samples: 2 },
      ]),
      meta: { ...documentOf(NEW_LEGEND, []).meta, annotated: true },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }, { name: "S3", stage: "done" }],
    });
    const fm = dom.fieldMenu("Sample", "sample", "All samples", ["S1", "S2", "S3"].map(v => ({ value: v, text: v })), { tier: "all" }, () => "#", "genes");
    assert.ok(fm.textContent.includes("All samples") && fm.textContent.includes("3") && fm.textContent.includes("S1") && fm.textContent.includes("S2") && !fm.textContent.includes("S3"), `fieldMenu genes: ${fm.textContent}`);
    // [V3] viewDonor holders counts match exact calls per sample
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "d1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 1 }), virus: "d1", samples: ["S1", "S2"], n_samples: 2 },
      ]),
      donor: { name: "p", length: 2000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000, genes: [] }, { name: "d2", label: "D2", kind: "virus", length: 1000, genes: [] }] },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }],
    });
    const vdNode = dom.viewDonor({ args: ["d1"], query: new URLSearchParams() }).node;
    const hRows = vdNode.findAll(n => n.attrs.id === "holders")[0]?.findAll(n => n.tag === "tbody")[0]?.findAll(n => n.tag === "tr") ?? [];
    assert.ok(hRows.length === 2 && hRows[0].textContent.includes("S1") && hRows[0].textContent.includes("2") && hRows[1].textContent.includes("S2") && hRows[1].textContent.includes("1"), `viewDonor holders: ${hRows.map(r => r.textContent).join(" | ")}`);
    // [V4] viewMatrix caps displayed sample columns at 80 and notes truncation
    const s500 = Array.from({ length: 500 }, (_, i) => ({ name: `S${i}`, stage: "done" }));
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "d1", samples: ["S0"], n_samples: 1 }]),
      donor: { name: "p", length: 2000, contigs: [{ name: "d1", label: "D1", kind: "virus", length: 1000, genes: [] }, { name: "d2", label: "D2", kind: "virus", length: 1000, genes: [] }] },
      samples: s500,
    });
    const vmNode = dom.viewMatrix({ query: new URLSearchParams() }).node;
    const turned = vmNode.findAll(n => n.tag === "th" && n.attrs.class === "turned");
    assert.ok(turned.length === 80 && vmNode.textContent.includes("Showing 80 of 500 samples."), `viewMatrix cols=${turned.length}`);
  });
  check("Round 12 regressions: V1 fieldMenu hotspots single-pass, V2 gFast case-sensitive, V3 parseRegion dotted/dashed contigs", () => {
    // [V1] fieldMenu(..., "hotspots") matches hotspotsOf() incl. shared [S1,S2], [S1,S2]+[S1], and single-sample [S1]+[S1]+[S3]
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), chr: "chr1", start: 100, stop: 200, genes: "Myc", samples: ["S1", "S2"], n_samples: 2 },
        { ...engineCall(2, { tier: 1 }), chr: "chr1", start: 150, stop: 250, genes: "MYC", samples: ["S1", "S2"], n_samples: 2 },
        { ...engineCall(3, { tier: 1 }), chr: "chr1", start: 300, stop: 400, samples: ["S1"], n_samples: 1 },
        { ...engineCall(4, { tier: 1 }), chr: "chr1", start: 350, stop: 450, samples: ["S1"], n_samples: 1 },
        { ...engineCall(5, { tier: 1 }), chr: "chr1", start: 380, stop: 480, samples: ["S3"], n_samples: 1 },
        { ...engineCall(6, { tier: 1 }), chr: "NC_000001.11", start: 1000, stop: 1200, samples: ["S1"], n_samples: 1 },
        { ...engineCall(7, { tier: 1 }), chr: "chr1-alt", start: 10, stop: 20, samples: ["S1"], n_samples: 1 },
      ]),
      meta: { ...documentOf(NEW_LEGEND, []).meta, annotated: true },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }, { name: "S3", stage: "done" }],
      hotspots: [
        { chr: "chr1", start: 100, stop: 250, transfers: [1, 2] },       // active; S1=yes, S2=yes, S3=no
        { chr: "chr1", start: 300, stop: 480, transfers: [3, 4, 5] },    // active; S1=no (union {S1}), S2=no, S3=no
        { chr: "chr1", start: 100, stop: 400, transfers: [1, 3] },       // active; S1=yes (union {S1,S2}), S2=no (1 row)
      ],
    });
    const opts = node => Object.fromEntries(node.findAll(n => n.tag === "option").map(o => [o.textContent.replace(/\s*\(\d+\)$/, "").trim(), Number(o.attrs["data-count"])]));
    const hsMenu = dom.fieldMenu("Sample", "sample", "All samples", ["S1", "S2", "S3"].map(v => ({ value: v, text: v })), { tier: "all" }, () => "#", "hotspots");
    const hsCounts = opts(hsMenu);
    assert.equal(hsCounts["All samples"], dom.hotspotsOf({ tier: "all" }).length, "hotspots All samples parity");
    assert.equal(hsCounts.S1, dom.hotspotsOf({ tier: "all", sample: "S1" }).length, "hotspots S1 parity");
    assert.equal(hsCounts.S2, dom.hotspotsOf({ tier: "all", sample: "S2" }).length, "hotspots S2 parity");
    assert.equal(hsCounts.S3, undefined, "hotspots excludes S3 with 0");
    assert.equal(hsCounts["All samples"], 3); assert.equal(hsCounts.S1, 2); assert.equal(hsCounts.S2, 1);
    // [V2] gFast preserves raw gene casing to match selectGenes()
    const gMenu = dom.fieldMenu("Sample", "sample", "All samples", ["S1", "S2", "S3"].map(v => ({ value: v, text: v })), { tier: "all" }, () => "#", "genes");
    const gCounts = opts(gMenu);
    assert.equal(gCounts["All samples"], dom.selectGenes({ tier: "all" }).length, "gFast Myc+MYC parity");
    assert.equal(gCounts["All samples"], 2);
    assert.equal(gCounts.S1, 2); assert.equal(gCounts.S2, 2);
    // [V3] parseRegion accepts dotted and dashed contig names
    same(dom.parseRegion("NC_000001.11:1000-2000"), { chr: "NC_000001.11", start: 1000, stop: 2000 });
    same(dom.parseRegion("chr1-alt:10-20"), { chr: "chr1-alt", start: 10, stop: 20 });
    assert.equal(dom.select({ region: "NC_000001.11:1000-2000", tier: "all" }).length, 1);
    assert.equal(dom.select({ region: "chr1-alt:10-20", tier: "all" }).length, 1);
    assert.ok(dom.searchAll("NC_000001.11:1000-2000").length >= 1, "searchAll finds dotted contig region");
  });
  check("Run chart displays Australia/Sydney wall-clock times (AEDT summer, AEST winter) with midnight date crossing", () => {
    const origCE = domContext.document.createElement;
    domContext.document.createElement = tag => {
      const node = origCE(tag);
      if (tag === "canvas") node.getContext = () => ({ setTransform() {}, scale() {}, clearRect() {}, fillRect() {}, fillText() {} });
      return node;
    };
    try {
      // Summer (AEDT): 2026-12-26 20:40:20 AEDT, 16-hour span crosses midnight to 27 Dec 12:40:20
      dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done" }], run: { started: 1798278020, telemetry: [], jobs: [], usage: { seconds: 57600 } } });
      dom.setLiveTelemetry([]);
      const rc = dom.runCharts([{ t: 0, cpu: 20, memory_gb: 4, cores: [20] }, { t: 57600, cpu: 30, memory_gb: 5, cores: [30] }], [], { seconds: 57600 });
      rc.update([{ t: 0, cpu: 20, memory_gb: 4, cores: [20] }, { t: 57600, cpu: 30, memory_gb: 5, cores: [30] }], [], { seconds: 57600 });
      assert.ok(rc.textContent.includes("Time (AEDT)") && !rc.textContent.includes("Elapsed time"), `summer tz axis: ${rc.textContent}`);
      assert.ok(rc.textContent.includes("26 Dec 22:00") && rc.textContent.includes("27 Dec 00:00") && rc.textContent.includes("12:00"), `midnight crossing ticks: ${rc.textContent}`);
      // Winter (AEST): 2026-07-01 02:00:00 UTC = 12:00 AEST
      const winStart = Date.UTC(2026, 6, 1, 2, 0, 0) / 1000;
      dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done" }], run: { started: winStart, telemetry: [], jobs: [], usage: { seconds: 3600 } } });
      const rw = dom.runCharts([{ t: 0, cpu: 20, memory_gb: 4, cores: [20] }, { t: 3600, cpu: 30, memory_gb: 5, cores: [30] }], [], { seconds: 3600 });
      rw.update([{ t: 0, cpu: 20, memory_gb: 4, cores: [20] }, { t: 3600, cpu: 30, memory_gb: 5, cores: [30] }], [], { seconds: 3600 });
      assert.ok(rw.textContent.includes("Time (AEST)") && rw.textContent.includes("12:00"), `winter tz axis: ${rw.textContent}`);
    } finally {
      domContext.document.createElement = origCE;
    }
  });
  check("Methods SVGs cap maxWidth uniformly at 1.08x viewBox width and .m-traps caps grid width", () => {
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    const svgs = help.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").split(/\s+/).includes("m-svg"));
    assert.ok(svgs.length >= 10, `expected >= 10 .m-svg diagrams, got ${svgs.length}`);
    for (const svg of svgs) {
      const m = /^0 0 (\d+(?:\.\d+)?) \d+(?:\.\d+)?$/.exec(svg.attrs.viewBox ?? "");
      assert.ok(m, `missing valid viewBox on .m-svg: ${svg.attrs.viewBox}`);
      const w = Number(m[1]);
      assert.equal(svg.style?.maxWidth, `${Math.round(w * 1.08)}px`, `uniform 1.08x maxWidth for viewBox width ${w}`);
    }
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.match(css, /\.m-traps\{[^}]*max-width:1120px[^}]*\}/, "style.css caps .m-traps width at 1120px");
  });
  check("Methods page uses MECE Tier 1-5 evidence levels without internal code jargon", () => {
    const txt = dom.viewHelp({ query: new URLSearchParams() }).node.textContent;
    assert.doesNotMatch(txt, /\b(?:tier=3|sentinel\.py|q_mode|baseq_mean|vector_risk|1Md_1Mr|bp\.donor_chrom)\b/, "Methods leaks internal code jargon");
    assert.ok(txt.includes("5 false-positive guards"), "Methods false-positive guards card heading updated");
    assert.ok(!txt.includes("Publication-grade Proven") && !txt.includes("Above Confirmed"), "Methods removes Publication-grade Proven / Above Confirmed");
    assert.ok(txt.includes("Blocks (Tier 5)"), "Methods caution pills use Tier 5 block label");
  });
  check("Reads page expands all main sections below the reads graph by default", () => {
    const bpL = { flank: "L", recipient: 1000, donor: 50, donor_chrom: "hiv1", orientation: "+", fragments: 5, split: 5, clipped: 0, reach: [70, 70] };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", chr: "chr1", start: 900, stop: 1100, genes: "GENE1", samples: ["S1"], n_samples: 1, breakpoint: bpL, joins: [bpL], loci: ["S1:1"], te_fingerprint: { family: "HIV-1", class: "retrovirus", verdict: "unresolved", terminal: "LTR", termini_ok: null, left_at_end: null, right_at_end: null, observed_tsd_bp: null, expected_tsd: [5, 5], vector_risk: false } },
      ]),
      donor: { name: "panel", length: 10000, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }] },
      recipient: { name: "hg38", chromosomes: [["chr1", 100000]] },
      samples: [{ name: "S1", stage: "done" }, { name: "S2", stage: "done" }],
      loci: [{ key: "S1:1", id: 1, chr: "chr1", start: 900, stop: 1100, sample: "S1", pairs: 5, fragments: 5, split: 5, discordant: 0, shared: 0, breakpoints: [bpL], detail: [] }],
    });
    const insNode = dom.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    assert.equal(insNode.findAll(n => n.attrs.id === "details").length, 1, "renders consolidated #details section");
    assert.equal(insNode.findAll(n => n.attrs.id === "joins").length, 1, "renders #joins inside #details");
    assert.equal(insNode.findAll(n => n.attrs.id === "samples").length, 0, "omits 1-row #samples on single-sample locus");
    const folds = insNode.findAll(n => n.tag === "details" && (n.attrs.class ?? "").split(/\s+/).includes("fold"));
    same(folds.map(f => f.attrs.id), ["why", "te-fp", "location"], "consolidated folds for 1-sample TE/LTR locus");
    for (const f of folds) {
      f.make?.();
      assert.ok(f.findAll(n => (n.attrs.class ?? "") === "inside")[0].children.length > 0, `fold #${f.attrs.id} renders contents on open`);
    }
    const placeNode = dom.viewPlace({ args: ["S1:1"], query: new URLSearchParams() }).node;
    const pFolds = placeNode.findAll(n => n.tag === "details" && (n.attrs.class ?? "").split(/\s+/).includes("fold"));
    assert.ok(pFolds.length >= 1 && pFolds.every(f => "open" in f.attrs), "viewPlace folds should be open by default");
  });
  check("effectiveRunJobs extends matching jobs, drawGantt labels wide bars, and stageWord translates reading", () => {
    assert.equal(dom.stageWord("reading"), "downloading");
    assert.equal(dom.stageWord("waiting"), "queued");
    assert.equal(dom.stageMark("reading").textContent, "downloading");
    assert.equal(dom.jobLabel({ job: "archive", live: true }), "Human align & CRAM · running now");
    assert.equal(dom.jobLabel({ job: "human-align", live: true }), "Human align · running now");
    assert.equal(dom.jobLabel({ job: "save-cram", live: false }), "Saving CRAM");
    assert.equal(dom.jobLabel({ job: "longread", live: false }), "Long-read scan");
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [{ name: "SRR13805670", stage: "archiving" }, { name: "SRR13823320", stage: "reading" }],
      run: {
        threads: 32, memory_gb: 30, scan_threads: 5, usage: {},
        telemetry: [{ t: 0, cpu: 10, memory_gb: 4, cores: [10] }, { t: 5000, cpu: 90, memory_gb: 20, cores: [90] }],
        jobs: [
          { job: "download", sample: "SRR13823320", threads: 0, start: 0, end: 4000 },
          { job: "archive", sample: "SRR13805670", threads: 28, start: 500, end: 4000 },
        ],
      },
    });
    dom.setLiveStages(new Map([["SRR13823320", { stage: "reading", since: 0 }], ["SRR13805670", { stage: "archiving", since: 500 }]]));
    const jobs = dom.effectiveRunJobs(dom.effectiveRunReadings());
    assert.equal(jobs.length, 2, "extends existing jobs in place without duplicating");
    assert.ok(jobs.every(j => j.end === 5000 && j.live === true), `expected extended live jobs: ${JSON.stringify(jobs)}`);
    const origCE = domContext.document.createElement;
    domContext.document.createElement = tag => {
      const node = origCE(tag);
      if (tag === "canvas") node.getContext = () => ({ setTransform() {}, scale() {}, clearRect() {}, fillRect() {}, fillText() {} });
      return node;
    };
    try {
      const rc = dom.runCharts(dom.effectiveRunReadings(), jobs, {});
      dom.redrawAll();
      const ganttTexts = rc.findAll(n => n.tag === "text").map(n => n.textContent);
      assert.ok(!ganttTexts.includes("SRR13823320") && !ganttTexts.includes("SRR13805670"), "SRR IDs stay hover-only on Gantt bars");
      assert.ok(ganttTexts.includes("Jobs (2 active)") && ganttTexts.includes("↓ 0%") && ganttTexts.includes("human + CRAM"), `U12 wide live Gantt bars display title & stage pills: ${ganttTexts.join(", ")}`);
    } finally {
      domContext.document.createElement = origCE;
      dom.setLiveStages(new Map());
    }
  });
  check("isQueuedDownload suppresses phantom waiting-for-disk and queued-GB Gantt bars while keeping active pct downloads", () => {
    assert.equal(dom.isQueuedDownload({ stage: "reading", note: "waiting for disk" }), true);
    assert.equal(dom.isQueuedDownload({ stage: "reading", note: "38.2 GB" }), true);
    assert.equal(dom.isQueuedDownload({ stage: "reading", note: "1.2/38.2 GB", pct: 3.1 }), false);
    assert.equal(dom.isQueuedDownload({ stage: "reading", note: "unpacking" }), false);
    assert.equal(dom.isQueuedDownload({ stage: "waiting", note: "waiting for disk" }), false);
    assert.equal(dom.isWaitingStage({ stage: "human_align", note: "waiting for slot" }), true);
    assert.equal(dom.isWaitingStage({ stage: "waiting", note: "waiting for human-align slot" }), true);
    assert.equal(dom.isWaitingStage({ stage: "human_align", pct: 4.4, note: "25 of 608 slices aligned to hg38" }), false);
    // Single-source-of-truth: waiting-for-slot is suppressed from effectiveRunJobs; active entry matches liveStageLine
    dom.setLiveStages(new Map([
      ["SW1", { stage: "human_align", note: "waiting for slot", since: 10 }],
      ["SA1", { stage: "human_align", pct: 4.4, note: "25 of 608 slices aligned to hg38", since: 20 }],
    ]));
    const ej = dom.effectiveRunJobs([{ t: 100 }]);
    assert.ok(!ej.some(j => j.sample === "SW1"), "waiting-for-slot must not appear as running on Gantt");
    const saJob = ej.find(j => j.sample === "SA1");
    assert.ok(saJob && saJob.stage === "human_align" && saJob.note === "25 of 608 slices aligned to hg38");
    assert.equal(dom.liveStageLine("human_align", 4.4, true, "25 of 608 slices aligned to hg38"), "hg38 align 4% (25 of 608 slices aligned to hg38)");
    dom.setLiveStages(new Map());
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [{ name: "DISK_WAIT", stage: "reading" }, { name: "SLOT_WAIT", stage: "reading" }, { name: "ACT_DL", stage: "reading" }],
      run: { threads: 32, memory_gb: 30, scan_threads: 5, usage: {}, telemetry: [{ t: 0, cpu: 10 }, { t: 1000, cpu: 20 }], jobs: [] },
    });
    dom.setLiveStages(new Map([
      ["DISK_WAIT", { stage: "reading", since: 0, note: "waiting for disk", pct: null }],
      ["SLOT_WAIT", { stage: "reading", since: 0, note: "38.2 GB", pct: null }],
      ["ACT_DL", { stage: "reading", since: 100, note: "1.2/38.2 GB", pct: 3.1 }],
    ]));
    try {
      const jobs = dom.effectiveRunJobs(dom.effectiveRunReadings());
      same(jobs.map(j => j.sample), ["ACT_DL"]);
      assert.equal(jobs[0].pct, 3.1);
    } finally {
      dom.setLiveStages(new Map());
    }
  });
  check("viewAgeing explains mapping to Wallaby in plain English and viewHelp includes #m-ageing", () => {
    const baseContigs = [
      { name: "v1", label: "HPV16", kind: "virus", length: 7906 },
      { name: "fe1", label: "Mariner", kind: "foreign_euk_te", length: 1200 },
      { name: "bm1", label: "IS1", kind: "bacterial_mge", length: 800 },
      { name: "em1", label: "Candida", kind: "euk_microbe_diet", length: 5000 },
      { name: "nc1", label: "Archaea", kind: "negative_control", length: 1000 },
    ];
    // Early gathering_power state (0 hits)
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      donor: { name: "screen_v5", length: 16000, genes: [], contigs: baseContigs },
      samples: [
        { name: "B1", stage: "done", modality: "bulk", sample_group: "primary_blood", donor_age_years: 45 },
        { name: "C1", stage: "queued", modality: "clonal", sample_group: "primary_blood", donor_age_years: 70, wga: true },
        { name: "H1", stage: "queued", modality: "hifi", sample_group: "primary_blood", donor_age_years: 65 },
      ],
      ageing: {
        verdict: { status: "gathering_power", headline: "Still gathering power", summary: "Inspected 0.0 of 600 target age-70 cell-genomes so far.", survivorship_caveat: "Separates dividing clonal colonies from primary-tissue long reads." },
        calibration: { passed: false, germline_mei_recall: null, viral_pos_ctrl_ok: false },
        kpis: { n_eff_70: 0, n_eff_70_target: 600, n_eff_70_clonal: 0, n_eff_70_direct_lr: 0, foreign_k: 0, neg_ctrl_k: 0, n_samples_aged: 1, n_studies_paired: 0, bound_method: "garwood_exact", ub95_70_lethal_adj: null, ub95_70_lethal_50: null },
        paired_strata: [],
        upper_bound_only_strata: [{ study: "S1", tissue: "blood", modality: "bulk", n_samples: 1, n_donors: 1, n_eff_70: 0, foreign_k: 0, neg_ctrl_k: 0 }],
        power_curve: { target: { n_eff_70: 600, ub95_70_lethal_adj: 0.0059 }, current: { n_eff_70: 0 }, points: [{ n_eff_70: 1, ub95_70: 2.996, ub95_70_lethal_adj: 3.524, ub95_70_lethal_50: 5.991 }], by_modality: [] },
        locus_selection: { powered: false, min_hits_required: 30, n_hits: 0, bins: [], ch_drivers_excluded: { count: 0 } },
        mechanism_matrix: { rows: ["canonical_te", "break_capture", "chimera_artifact", "human_paralog", "unresolved"], cols: ["foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "virus", "human_te_control", "negative_control"], all: [[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]], young: [[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]], old: [[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]] },
      },
    });
    const early = dom.viewAgeing({ query: new URLSearchParams() }).node;
    for (const n of early.findAll(() => true)) n.isConnected = true;
    dom.redrawAll();
    const earlyTxt = early.textContent;
    assert.ok(early.findAll(n => n.attrs.class === "ag-rsvg").length === 1, "renders 4-node Logic Roadmap SVG");
    assert.ok(earlyTxt.includes("Do foreign DNA insertions rise with age — and speed up ageing?") && earlyTxt.includes("1. Can we trust a zero?") && earlyTxt.includes("2. Question A: Do foreign insertions rise with age?") && earlyTxt.includes("3. Question B: Could they speed up ageing (vs harmless passengers)?") && earlyTxt.includes("4. Full Audit & Transparency"), "all 4 numbered visual-first sections present (legacy v1 fallback)");
    assert.ok(earlyTxt.includes("Clonal colonies") && earlyTxt.includes("1 WGA excl.") && earlyTxt.includes("Scoped to long reads (pending)") && earlyTxt.includes("0.10/cell · Cell-autonomous driver"), "modality credit, WGA excl., MEI LR scope, and Q-B thresholds shown");
    assert.ok(early.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("#/insertions")).length >= 1, "links to #/insertions");
    assert.ok(early.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("part=m-ageing")).length >= 1, "links to #/help?part=m-ageing");
    assert.doesNotMatch(earlyTxt, /\b(?:3-regime survivorship|Garwood UB)\b/, "early Ageing tab avoids raw stats jargon");
    const ovAge = new FakeNode("div"); ovAge.clientWidth = 900;
    dom.drawOverviewAge(ovAge);
    assert.ok(ovAge.textContent.includes("Open Ageing tab"), "Overview age preview links to #/ageing");
    assert.ok(ovAge.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("age-ov-svg")).length === 1, "Overview age preview renders mini sufficiency ruler SVG");

    // Populated ruled_out_minor + powered locus_selection + paired_strata state (legacy v1 fallback)
    dom.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), virus: "fe1", samples: ["H1"], n_samples: 1 }]),
      donor: { name: "screen_v5", length: 16000, genes: [], contigs: baseContigs },
      samples: [{ name: "H1", stage: "done", modality: "hifi", sample_group: "primary_blood", donor_age_years: 70 }],
      ageing: {
        verdict: { status: "ruled_out_minor", headline: "Ruled out — fewer than 0.01 foreign insertions per cell by age 70", summary: "Cell-death-adjusted 95% upper limit is 0.006/cell." },
        calibration: { passed: true, germline_mei_recall: 0.92, germline_mei_pass: true, viral_pos_ctrl_ok: true },
        kpis: { n_eff_70: 600, n_eff_70_target: 600, n_eff_70_clonal: 100, n_eff_70_direct_lr: 500, foreign_k: 0, neg_ctrl_k: 0, n_samples_aged: 60, n_studies_paired: 1, slope_per_10y: 0, slope_p: 1, bound_method: "garwood_exact", ub95_70_lethal_adj: 0.006, ub95_70_lethal_50: 0.01 },
        paired_strata: [{ study: "S1", study_label: "S1 · blood (hifi)", modality: "hifi", n_samples: 20, n_donors: 20, n_eff_70: 200, foreign: { slope_per_10y: 0, ci95: [-0.01, 0.01], p: 1, hits_y: 0, hits_o: 0, young_rate: 0, old_rate: 0 }, neg_ctrl: { hits_y: 0, hits_o: 0 }, confounds: [] }],
        upper_bound_only_strata: [],
        power_curve: { target: { n_eff_70: 600, ub95_70_lethal_adj: 0.006 }, current: { n_eff_70: 600, ub95_70_lethal_adj: 0.006 }, points: [{ n_eff_70: 600, ub95_70: 0.005, ub95_70_lethal_adj: 0.006, ub95_70_lethal_50: 0.01 }], by_modality: [{ mod: "hifi", samples: 50, n_eff_70: 500, share_pct: 83.3 }] },
        locus_selection: { powered: true, min_hits_required: 30, n_hits: 32, ch_drivers_excluded: { count: 1 }, bins: [{ label: "Harmless introns", obs: 14, exp: 12.8, rr_foreign: 1.09, rr_endog_te: 1.02 }] },
        mechanism_matrix: { rows: ["canonical_te", "break_capture", "chimera_artifact", "human_paralog", "unresolved"], cols: ["foreign_euk_te", "virus"], all: [[1,0],[0,2],[0,0],[0,0],[0,0]], young: [[0,0],[0,1],[0,0],[0,0],[0,0]], old: [[1,0],[0,1],[0,0],[0,0],[0,0]] },
      },
    });
    const pop = dom.viewAgeing({ query: new URLSearchParams() }).node;
    for (const n of pop.findAll(() => true)) n.isConnected = true;
    dom.redrawAll();
    const popTxt = pop.textContent;
    assert.ok(popTxt.includes("Calibration passed ✓") && popTxt.includes("Harmless introns") && popTxt.includes("S1 · blood (hifi)"), "populated Ageing tab renders calibration, powered locus table, and paired strata");
    assert.doesNotMatch(popTxt, /\b(?:3-regime survivorship|Garwood UB)\b/, "populated Ageing tab avoids raw stats jargon");

    // Methods includes #m-ageing with valid 1.08x SVG and link back to #/ageing
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    const mAg = help.findAll(n => n.attrs.id === "m-ageing")[0];
    assert.ok(mAg, "Methods includes #m-ageing section");
    const svg = mAg.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").split(/\s+/).includes("m-svg"))[0];
    assert.ok(svg && svg.style?.maxWidth === "929px", `expected m-ageing SVG maxWidth 929px, got ${svg?.style?.maxWidth}`);
    assert.ok(mAg.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("#/ageing")).length === 1, "#m-ageing links back to #/ageing");
  });
  check("Methods and Overview datasetLine use DONOR_TOTAL and DONOR_LIB_COUNTS when compacted", () => {
    dom.adopt({
      ...documentOf(NEW_LEGEND, []),
      donor: {
        name: "screen_v5", length: 16000, genes: [],
        contigs: [{ name: "v1", label: "HPV16", kind: "virus", length: 7906 }, { name: "nc1", label: "Archaea", kind: "negative_control", length: 1000 }],
        total_contigs: 28487,
        library_counts: { virus: 1326, foreign_euk_te: 19229, bacterial_mge: 5614, euk_microbe_diet: 23, negative_control: 2295 },
      },
      samples: [{ name: "S1", stage: "done" }],
    });
    const help = dom.viewHelp({ query: new URLSearchParams() }).node;
    const hTxt = help.textContent;
    assert.ok(hTxt.includes("28,487 sequences"), `Methods hero should show 28,487 sequences, got: ${hTxt.slice(0, 300)}`);
    assert.ok(hTxt.includes("19,229 foreign eukaryotic tes") && hTxt.includes("5,614 bacterial mges") && hTxt.includes("23 microbes, fungi & diet"), "Methods hero lists all 5 library categories");
    const mDon = help.findAll(n => n.attrs.id === "m-donors")[0];
    assert.ok(mDon && mDon.textContent.includes("28,487 donor sequences"), "#m-donors uses full DONOR_TOTAL");
    assert.ok(!hTxt.includes("2 sequences") && !mDon.textContent.includes("2 donor sequences"), "does not leak compacted contig length");
    assert.ok(dom.datasetLine().textContent.includes("28,487 sequences"), "Overview datasetLine uses full DONOR_TOTAL");
  });
  check("Groups x Donors and Genes x Donors scale donor columns to available width and respect manual selector", () => {
    const prevTab = dom.overviewState.tab, prevLim = dom.overviewState.donorLimit, prevMode = dom.overviewState.donorMode, prevGrp = dom.overviewState.groupBy, prevCol = dom.overviewState.collapsed;
    const prevGet = domContext.document.getElementById;
    const viewEl = new FakeNode("div");
    viewEl.clientWidth = 928; // view - 28 = 900 -> fitDonorCols(250) = 18
    domContext.document.getElementById = id => (id === "view" ? viewEl : prevGet(id));
    try {
      const contigs = Array.from({ length: 65 }, (_, i) => ({ name: `d${i + 1}`, label: `D${i + 1}`, kind: "virus", length: 5000, circular: false }));
      const calls = contigs.map((c, i) => ({
        ...engineCall(i + 1, { tier: 1 }), virus: c.name, genes: `G${(i % 5) + 1}`, where: "intron",
        samples: [i % 2 ? "S1" : "S2"], n_samples: 1,
        breakpoint: joinFor(1000 * (i + 1), { donor_chrom: c.name }), joins: [joinFor(1000 * (i + 1), { donor_chrom: c.name })],
      }));
      dom.adopt({
        ...documentOf(NEW_LEGEND, calls),
        meta: { tiers: NEW_LEGEND, calling: { alpha: 0.05 }, annotated: true, finished: true },
        donor: { name: "multi", length: 325000, genes: [], contigs },
        samples: [
          { name: "S1", stage: "done", tissue: "whole blood", study: "PRJ1" },
          { name: "S2", stage: "done", tissue: "normal colon", study: "PRJ2" },
        ],
      });
      dom.clearDraws();
      dom.overviewState.collapsed = false;
      dom.overviewState.tab = "cohort";
      dom.overviewState.groupBy = "group";
      dom.overviewState.donorLimit = 0;
      const sec = dom.overviewBlock({});
      const hmCols = () => sec.findAll(n => n.tag === "th" && (n.attrs.class ?? "").split(/\s+/).includes("hm-col"));
      assert.equal(hmCols().length, 18, "900px width fits 18 donor columns in Groups x Donors");
      // Simulate wide monitor resize and connected redraw
      const ovHost = sec.findAll(n => (n.attrs.class ?? "").includes("overview-body"))[0];
      sec.isConnected = true;
      ovHost.clientWidth = 1650;
      viewEl.clientWidth = 1680;
      dom.redrawAll();
      assert.equal(hmCols().length, 40, "1650px width expands Groups x Donors to 40 donor columns");
      const donorSel = sec.findAll(n => n.tag === "label" && (n.attrs.class ?? "").includes("menu") && n.children[0]?.textContent === "Donors shown")[0]?.findAll(n => n.tag === "select")[0];
      assert.ok(donorSel, "Donors shown selector appears when total donors exceed fit count");
      same(donorSel.findAll(n => n.tag === "option").map(o => o.textContent), ["Fit (40)", "Top 50", "All 65"]);
      // Manual Top 50 sticks across resizes
      dom.overviewState.donorLimit = 50;
      const sec50 = dom.overviewBlock({});
      const host50 = sec50.findAll(n => (n.attrs.class ?? "").includes("overview-body"))[0];
      sec50.isConnected = true;
      host50.clientWidth = 900;
      viewEl.clientWidth = 928;
      dom.redrawAll();
      assert.equal(sec50.findAll(n => n.tag === "th" && (n.attrs.class ?? "").split(/\s+/).includes("hm-col")).length, 50, "manual Top 50 stays at 50 across resize");
      // Genes x Donors (inverted: Donors as rows, Genes as columns) caps donor rows in preview and scales gene columns with width
      dom.overviewState.tab = "heatmap";
      dom.overviewState.donorMode = "donor";
      dom.overviewState.donorLimit = 0;
      viewEl.clientWidth = 1680;
      const secHm = dom.overviewBlock({});
      const hmHost = secHm.findAll(n => (n.attrs.class ?? "").includes("overview-body"))[0];
      secHm.isConnected = true;
      hmHost.clientWidth = 1650;
      dom.redrawAll();
      assert.equal(secHm.findAll(n => n.tag === "th" && (n.attrs.class ?? "").split(/\s+/).includes("hm-col")).length, 5, "inverted Genes x Donors shows all 5 gene columns");
      assert.ok(secHm.findAll(n => n.tag === "tr" && (n.attrs.class ?? "").includes("hm-rollup")).length === 1, "65 donors roll up cleanly in preview");
    } finally {
      dom.clearDraws();
      domContext.document.getElementById = prevGet;
      dom.overviewState.tab = prevTab;
      dom.overviewState.donorLimit = prevLim;
      dom.overviewState.donorMode = prevMode;
      dom.overviewState.groupBy = prevGrp;
      dom.overviewState.collapsed = prevCol;
    }
  });
  check("Overview Genes x Donors is a screen-fitted preview linking to Genes, and Genes opens with the full heatmap", () => {
    const prevTab = dom.overviewState.tab, prevLim = dom.overviewState.donorLimit, prevMode = dom.overviewState.donorMode, prevCol = dom.overviewState.collapsed;
    try {
      const contigs = [
        { name: "d_gene", label: "D_GENE", kind: "virus", length: 5000, circular: false },
        { name: "d_inter", label: "D_INTER", kind: "virus", length: 5000, circular: false },
        { name: "d_unann", label: "D_UNANN", kind: "virus", length: 5000, circular: false },
        { name: "d_unann2", label: "D_UNANN2", kind: "virus", length: 5000, circular: false },
      ];
      const calls = [
        ...Array.from({ length: 25 }, (_, i) => ({
          ...engineCall(i + 1, { tier: 1 }), virus: "d_gene", genes: `G${String(i + 1).padStart(2, "0")}`, where: "intron",
          samples: ["S1"], n_samples: 1,
          breakpoint: joinFor(1000 * (i + 1), { donor_chrom: "d_gene" }), joins: [joinFor(1000 * (i + 1), { donor_chrom: "d_gene" })],
        })),
        ...Array.from({ length: 5 }, (_, i) => ({
          ...engineCall(40 + i, { tier: 1 }), virus: "d_inter", genes: "", where: "intergenic",
          samples: ["S1"], n_samples: 1,
          breakpoint: joinFor(40000 + 1000 * i, { donor_chrom: "d_inter" }), joins: [joinFor(40000 + 1000 * i, { donor_chrom: "d_inter" })],
        })),
        { ...engineCall(60, { tier: 1 }), virus: "d_unann", genes: "", where: "", samples: ["S1"], n_samples: 1, breakpoint: joinFor(60000, { donor_chrom: "d_unann" }), joins: [joinFor(60000, { donor_chrom: "d_unann" })] },
        { ...engineCall(61, { tier: 1 }), virus: "d_unann2", genes: "", where: "", samples: ["S1"], n_samples: 1, breakpoint: joinFor(61000, { donor_chrom: "d_unann2" }), joins: [joinFor(61000, { donor_chrom: "d_unann2" })] },
      ];
      dom.adopt({
        ...documentOf(NEW_LEGEND, calls),
        meta: { tiers: NEW_LEGEND, calling: { alpha: 0.05 }, annotated: true, finished: true },
        donor: { name: "multi", length: 20000, genes: [], contigs },
        samples: [{ name: "S1", stage: "done" }],
      });
      dom.overviewState.tab = "heatmap";
      dom.overviewState.donorMode = "donor";
      dom.overviewState.donorLimit = 0;
      dom.overviewState.collapsed = false;
      const ov = dom.overviewBlock({});
      // Inverted layout: Donors as rows (gene-hitting before intergenic, ghost unannotated donors omitted), Genes as columns
      const donorRows = ov.findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr" && !(n.attrs.class ?? "").includes("hm-rollup"));
      assert.equal(donorRows.length, 2, `ghost unannotated donors must be omitted, got ${donorRows.length}`);
      const rowLabels = donorRows.map(tr => tr.findAll(n => n.tag === "th")[0].textContent);
      assert.ok(rowLabels[0].startsWith("D_GENE") && rowLabels[1].startsWith("D_INTER"), `gene-hitting donor must come first, got ${rowLabels}`);
      const colRollup = ov.findAll(n => n.tag === "th" && (n.attrs.class ?? "").includes("hm-rollup-col"))[0]?.findAll(n => n.tag === "a")[0];
      assert.ok(colRollup && colRollup.attrs.href.includes("#/genes") && /\+\d+ more/.test(colRollup.textContent), `expected gene column rollup link to #/genes, got ${colRollup?.textContent}`);
      // No Genes shown or Donors shown dropdowns in preview, and All genes & options -> link present
      const menus = ov.findAll(n => n.tag === "label" && (n.attrs.class ?? "").includes("menu")).map(l => l.children[0]?.textContent);
      assert.ok(!menus.includes("Genes shown") && !menus.includes("Donors shown"), `preview must omit full dropdowns, got ${menus}`);
      assert.ok(ov.findAll(n => n.tag === "a" && n.textContent.includes("All genes & options →") && n.attrs.href.includes("#/genes")).length === 1, "preview links to All genes & options");

      // Genes page opens with #genes-matrix before .genes-summary and genes table, with non-blank Genes shown dropdown
      const vg = dom.viewGenes({ query: new URLSearchParams() }).node;
      const flat = [];
      vg.findAll(n => { if (n.attrs?.id === "genes-matrix" || (n.attrs?.class ?? "").includes("genes-summary") || (n.tag !== "a" && n.attrs?.["data-list"] === "genes")) flat.push(n.attrs.id || n.attrs["data-list"] || n.attrs.class); return false; });
      const iMat = flat.findIndex(x => x === "genes-matrix"), iSum = flat.findIndex(x => String(x).includes("genes-summary")), iTbl = flat.findIndex(x => x === "genes");
      assert.ok(iMat >= 0 && iSum > iMat && iTbl > iSum, `expected #genes-matrix before .genes-summary and genes table, got ${flat}`);
      const gMenu = vg.findAll(n => n.tag === "label" && (n.attrs.class ?? "").includes("menu") && n.children[0]?.textContent === "Genes shown")[0];
      assert.ok(gMenu, "Genes page includes Genes shown dropdown");
      same(gMenu.findAll(n => n.tag === "option").map(o => o.textContent), ["Top 20", "All 25"]);
      const gSel = gMenu.findAll(n => n.tag === "select")[0];
      assert.equal(gSel.value, "20", "Genes shown select value matches an actual option (never blank)");
    } finally {
      dom.overviewState.tab = prevTab;
      dom.overviewState.donorLimit = prevLim;
      dom.overviewState.donorMode = prevMode;
      dom.overviewState.collapsed = prevCol;
    }
  });
  check("By family uses container width instead of detached 600px fallback and lays out side-by-side on wide screens", () => {
    const contigs = Array.from({ length: 6 }, (_, i) => ({ name: `f${i + 1}`, label: `FAM${i + 1}`, kind: "virus", length: 5000, circular: false }));
    const calls = contigs.map((c, i) => ({
      ...engineCall(i + 1, { tier: 1 }), virus: c.name, samples: ["S1"], n_samples: 1,
      breakpoint: joinFor(1000 * (i + 1), { donor_chrom: c.name }), joins: [joinFor(1000 * (i + 1), { donor_chrom: c.name })],
    }));
    dom.adopt({ ...documentOf(NEW_LEGEND, calls), donor: { name: "multi", length: 30000, genes: [], contigs }, samples: [{ name: "S1", stage: "done" }] });

    const wideHost = new FakeNode("div"); wideHost.clientWidth = 1650;
    dom.drawOverviewFamilies(wideHost, { tier: "all" }, dom.TRANSFERS);
    const wideLayout = wideHost.findAll(n => (n.attrs.class ?? "").includes("fb-layout"))[0];
    assert.ok(wideLayout && wideLayout.style?.gridTemplateColumns === "560px minmax(0, 1fr)", `wide fb-layout grid: ${wideLayout?.style?.gridTemplateColumns}`);
    assert.equal(Number(wideLayout.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("family-bars"))[0]?.attrs?.width), 560, "wide bar chart matches 560px column");

    const narrowHost = new FakeNode("div"); narrowHost.clientWidth = 800;
    dom.drawOverviewFamilies(narrowHost, { tier: "all" }, dom.TRANSFERS);
    const narrowLayout = narrowHost.findAll(n => (n.attrs.class ?? "").includes("fb-layout"))[0];
    assert.ok(narrowLayout && !narrowLayout.style?.gridTemplateColumns, "narrow fb-layout stacks in 1 column");
    assert.equal(Number(narrowLayout.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("family-bars"))[0]?.attrs?.width), 800, "narrow bar chart uses full 800px container width");
  });
  check("Top cautions y-axis keeps full caution labels without ellipsis on wide panels", () => {
    const sigHost = new FakeNode("div"); sigHost.clientWidth = 1000;
    const rows = [
      { v: { donor: "f1", flagCodes: ["shared_junction"], samples: ["S1"], genes: [], tier: 1 } },
      { v: { donor: "f1", flagCodes: ["shared_donor_end"], samples: ["S1"], genes: [], tier: 1 } },
    ];
    dom.drawOverviewSignal(sigHost, { tier: "all" }, rows);
    const svg = sigHost.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("signal-cautions"))[0];
    assert.ok(svg, "signal-cautions SVG rendered");
    const txt = svg.textContent;
    assert.ok(txt.includes("Same join in several samples") && txt.includes("Same donor end elsewhere"), `expected full labels, got: ${txt}`);
    assert.ok(!txt.includes("..."), `unexpected ellipsis in y-axis labels: ${txt}`);
  });
  check("Reads view keeps all 4 present strong sections visible from the start with 16/8/8/8 preview rows", () => {
    const detail = [];
    for (let i = 0; i < 50; i++) detail.push([0, `c${i}`, [[940 - i, 1044, 0, 60, "+"]], [[500, 560, 104 + i, 0, "+"]], 3]);
    for (let i = 0; i < 54; i++) detail.push([0, `h${i}`, [[900 - i, 960, 0, 0, "+"]], [[520, 580, 0, 0, "+"]], 2]);
    for (let i = 0; i < 45; i++) detail.push([1, `u${i}`, [[900 - i, 960, 0, 0, "+"]], [[520, 580, 0, 0, "+"]], 2]);
    for (let i = 0; i < 33; i++) detail.push([2, `d${i}`, [[900 - i, 960, 0, 0, "+"]], [[520, 580, 0, 0, "+"]], 2]);
    const reads = dom.readsFrom([{ chr: "chr1", start: 900, stop: 1100, detail }], { best: { flank: "L", recipient: 1044, donor: 500, orientation: "+", fragments: 50, split: 50, clipped: 0, reach: [105, 61] }, donor: "d" });
    reads.sample = "S1";
    const items = reads.pairs.map(p => ({ ...p, n: 1, members: [p], weak: "" }));
    const plan = api.planRows(items, { open: false });
    assert.equal(plan.pairs.length, 40);
    same(["chimeric", "hybrid", "human2", "donor2"].map(g => plan.pairs.filter(p => p.group === g).length), [16, 8, 8, 8]);
    const host = new FakeNode("div"); host.clientWidth = 1000;
    dom.drawAcross(host, reads, plan.pairs, plan.ranked);
    const headings = host.findAll(n => n.tag === "h3" && (n.attrs.class ?? "").includes("rgroup")).map(h => h.textContent);
    same(headings, ["Chimeric reads16 / 50", "Hybrid pairs8 / 54", "Both on host8 / 45", "Both on donor8 / 33"]);
  });
  check("donorShortLabel produces compact human-readable names <= 14 chars for Dfam, dietary/microbe, and long viruses while hover retains full metadata", () => {
    const contigs = [
      { name: "DF000006143", label: "DF000006143", kind: "foreign_euk_te", length: 199, info: { Class: "DNA/CMC-EnSpm.", Organism: "Halyomorpha halys" } },
      { name: "DF002407927", label: "DF002407927", kind: "foreign_euk_te", length: 8712, info: { Class: "LINE/R1.", Organism: "Anopheles coluzzii" } },
      { name: "DF007627488", label: "DF007627488", kind: "foreign_euk_te", length: 3000, info: { Class: "LINE/L1.", Organism: "Ixodes ricinus" } },
      { name: "DF000002471", label: "DF000002471", kind: "foreign_euk_te", length: 2000, info: { Class: "Long terminal repeat of retrovirus-like element; ERV1-N5-I_DR.", Organism: "Danio rerio" } },
      { name: "DF000006774", label: "DF000006774", kind: "foreign_euk_te", length: 1200, info: { Class: "DNA/TcMar-Mariner.", Organism: "Heliconiini" } },
      { name: "DF000289866", label: "DF000289866", kind: "foreign_euk_te", length: 400, info: { Class: "Unknown/.", Organism: "Acropora millepora" } },
      { name: "NC_000845.1", label: "Sus_scrofa_mt", kind: "euk_microbe_diet", length: 16613 },
      { name: "NC_006853.1", label: "Bos_taurus_mt", kind: "euk_microbe_diet", length: 16338 },
      { name: "NC_001323.1", label: "Gallus_gallus_mt", kind: "euk_microbe_diet", length: 16775 },
      { name: "NC_007942.1", label: "Glycine_max_cp", kind: "euk_microbe_diet", length: 152218 },
      { name: "NC_002762.1", label: "Triticum_aestivum_cp", kind: "euk_microbe_diet", length: 134545 },
      { name: "NC_032089.1", label: "Candida_albicans_chr1", kind: "euk_microbe_diet", length: 3000000 },
      { name: "NC_035159.1", label: "Aedes_aegypti_mt", kind: "euk_microbe_diet", length: 16790 },
      { name: "v_bub", label: "Bubaline alphaherpesvirus 1", kind: "virus", length: 130000 },
      { name: "v_col", label: "Columbid alphaherpesvirus 1", kind: "virus", length: 130000 },
      { name: "v_fal", label: "Falconid herpesvirus 1", kind: "virus", length: 130000 },
    ];
    dom.adopt({ ...documentOf(NEW_LEGEND, []), donor: { name: "multi", length: 100000, genes: [], contigs }, samples: [{ name: "S1", stage: "done" }] });
    const expected = {
      DF000006143: "EnSpm (Halyo)",
      DF002407927: "R1 (Anoph)",
      DF007627488: "L1 (tick)",
      DF000002471: "ERV1-N5 (Dani)",
      DF000006774: "Mariner (Heli)",
      DF000289866: "TE (coral)",
      "NC_000845.1": "Pig mtDNA",
      "NC_006853.1": "Cow mtDNA",
      "NC_001323.1": "Chicken mtDNA",
      "NC_007942.1": "Soybean cpDNA",
      "NC_002762.1": "Wheat cpDNA",
      "NC_032089.1": "C. albicans",
      "NC_035159.1": "Aedes mtDNA",
      v_bub: "Bubaline HV 1",
      v_col: "Columbid HV 1",
      v_fal: "Falconid HV 1",
    };
    for (const [id, want] of Object.entries(expected)) {
      const got = dom.donorShortLabel(id, 14);
      assert.equal(got, want, `${id}: expected ${want}, got ${got}`);
      assert.ok(got.length <= 14, `${id}: ${got} exceeds 14 chars`);
      assert.ok(!got.startsWith("DF00"), `${id}: raw DF accession leaked: ${got}`);
    }
    const hov = dom.donorHoverLines("DF000006143")[0];
    assert.ok(hov.includes("DF000006143") && hov.includes("Halyomorpha halys") && hov.includes("DNA/CMC-EnSpm"), `hover missing full metadata: ${hov}`);
  });
  check("TSD & ends filter row classifies tsd, one_end, and none, supports multi-select, and stays in ofMap", () => {
    const c1 = { ...engineCall(1, { tier: 1 }), virus: "piggyBac", te_fingerprint: { observed_tsd_bp: 4, tsd_match: true, left_at_end: true, right_at_end: true } };
    const c2 = { ...engineCall(2, { tier: 2 }), virus: "K03455.1", te_fingerprint: { observed_tsd_bp: null, left_at_end: true, right_at_end: null } };
    const c3 = { ...engineCall(3, { tier: 1 }), virus: "AC_000008.1", te_fingerprint: { observed_tsd_bp: -19, left_at_end: null, right_at_end: null } };
    dom.adopt({
      ...documentOf(NEW_LEGEND, [c1, c2, c3]),
      donor: { name: "multi", length: 20000, genes: [], contigs: [
        { name: "piggyBac", label: "piggyBac", kind: "foreign_euk_te", length: 2472 },
        { name: "K03455.1", label: "HIV-1", kind: "virus", length: 9719 },
        { name: "AC_000008.1", label: "HAdV-5", kind: "virus", length: 35938 },
      ] },
    });
    const byId = id => dom.TRANSFERS.find(t => t.id === id);
    same([dom.transferTsdEnds(byId(1)), dom.transferTsdEnds(byId(2)), dom.transferTsdEnds(byId(3))], ["tsd", "one_end", "none"]);
    same(dom.select({}).map(t => t.id).sort((a, b) => a - b), [1, 2, 3]);
    same(dom.select({ tsd: "tsd" }).map(t => t.id), [1]);
    same(dom.select({ tsd: "tsd,one_end" }).map(t => t.id).sort((a, b) => a - b), [1, 2]);
    same(dom.select({ tsd: "none" }).map(t => t.id), [3]);
    assert.equal(dom.tidy({ tsd: "tsd,one_end,none" }).tsd, "");
    assert.equal(dom.tidy({ tsd: "all" }).tsd, "");
    assert.equal(dom.filterFrom(new URLSearchParams("tsd=one_end")).tsd, "one_end");
    assert.equal(dom.ofMap({ tsd: "tsd" }).tsd, "tsd");
    const box = dom.tsdChips({});
    for (const part of ["All 3", "TSD (both ends) 1", "Element end (no TSD) 1", "No TSD / end 1"]) {
      assert.ok(box.textContent.includes(part), `missing ${part} in ${box.textContent}`);
    }
    const curOf = node => node.findAll(n => n.tag === "a" && n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]);
    same(curOf(box), [""]);
  });
  // === overview-tables ===
  check("Donor pills show both context/risk and structural TSD/TIR/LTR tags side-by-side, matching transferTsdEnds, and disambiguate Sample vs Donor controls", () => {
    const contigs = [
      { name: "piggyBac", label: "piggyBac", kind: "foreign_euk_te", length: 2472 },
      { name: "pfos2a", label: "Cloning vector pFosill-2", kind: "negative_control", length: 134 },
      { name: "pfos2b", label: "Cloning vector pFosill-2", kind: "negative_control", length: 178 },
      { name: "df_te", label: "DF002407927", kind: "foreign_euk_te", length: 1200 },
      { name: "df_line", label: "DF007628765", kind: "foreign_euk_te", length: 1500 },
      { name: "hiv1", label: "HIV-1", kind: "virus", length: 9719 },
    ];
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1, flags: [flag("lab_tool_risk", "Lab tool")] }), virus: "piggyBac", samples: ["ERR1"], n_samples: 1, lab_tool_risk: true, te_fingerprint: { verdict: "canonical_vector", terminal: "TIR", termini_ok: true, observed_tsd_bp: 4, tsd_match: true, vector_risk: true, left_at_end: true, right_at_end: true } },
        { ...engineCall(2, { tier: 2, flags: [flag("lab_tool_risk", "Lab tool")] }), virus: "piggyBac", samples: ["ERR1"], n_samples: 1, lab_tool_risk: true, te_fingerprint: { verdict: "vector_terminus", terminal: "TIR", termini_ok: true, observed_tsd_bp: null, vector_risk: true, right_at_end: true } },
        { ...engineCall(3, { tier: 3, flags: [flag("lab_vector", "Vector")] }), virus: "pfos2a", samples: ["ERR1", "SRR2"], n_samples: 2, is_vector: true, te_fingerprint: { verdict: "non_terminal", terminal: "none", observed_tsd_bp: 19, vector_risk: true } },
        { ...engineCall(4, { tier: 3 }), virus: "df_te", samples: ["SRR2"], n_samples: 1, te_fingerprint: { verdict: "non_terminal", terminal: "none", observed_tsd_bp: 10 } },
        { ...engineCall(5, { tier: 3 }), virus: "df_line", samples: ["SRR2"], n_samples: 1, te_fingerprint: { verdict: "terminus_matched", terminal: "polyA", termini_ok: true, left_at_end: true } },
        { ...engineCall(6, { tier: 1 }), virus: "hiv1", samples: ["SRR2"], n_samples: 1, te_fingerprint: { verdict: "canonical_transposition", terminal: "LTR", termini_ok: true, observed_tsd_bp: 5, tsd_match: true, left_at_end: true, right_at_end: true } },
      ]),
      donor: { name: "multi", length: 20000, genes: [], contigs },
      samples: [
        { name: "ERR1", stage: "done", sample_group: "control_cell_line", cell_line: "HeLa" },
        { name: "SRR2", stage: "done", sample_group: "control_primary", disease: "HIV-1" },
      ],
    });
    const byId = id => dom.TRANSFERS.find(t => t.id === id);
    const allTags = id => [dom.statusTag(byId(id)), ...dom.extraTags(byId(id))].filter(Boolean);
    same(allTags(1).map(n => n.textContent), ["Vector", "TSD + TIR ✓"], "piggyBac shows both Vector and TSD + TIR ✓");
    same(allTags(1).map(n => n.attrs.class), ["dtag muted", "dtag ok"]);
    same(allTags(2).map(n => n.textContent), ["Vector", "TIR end"], "1-end piggyBac shows Vector and TIR end");
    same(allTags(3).map(n => n.textContent), ["Neg. control", "TSD 19 bp"], "pFosill shows Neg. control and muted TSD 19 bp");
    same(allTags(3).map(n => n.attrs.class), ["dtag bad", "dtag muted"]);
    same(allTags(4).map(n => n.textContent), ["TSD 10 bp"], "non-canonical TSD shows info TSD 10 bp");
    assert.equal(allTags(4)[0].attrs.class, "dtag info");
    same(allTags(5).map(n => n.textContent), ["1 end"], "polyA terminus shows 1 end");
    same(allTags(6).map(n => n.textContent), ["TSD + LTR ✓"], "canonical HIV-1 shows TSD + LTR ✓ once");
    // Sample vs Donor control disambiguation
    const sCol = dom.insertionColumns({}).find(c => c.key === "sample");
    const cell1 = new FakeNode("div"); cell1.append(...sCol.render(byId(1)));
    assert.ok(cell1.textContent.includes("Pos. ctrl (cell)"), `expected Pos. ctrl (cell), got ${cell1.textContent}`);
    const cell2 = new FakeNode("div"); cell2.append(...sCol.render(byId(6)));
    assert.ok(cell2.textContent.includes("Pos. ctrl (primary)"), `expected Pos. ctrl (primary), got ${cell2.textContent}`);
    assert.match(readTip(dom.statusTag(byId(3))), /Negative-control decoy/);
    assert.match(dom.familyHoverLines("Negative controls", "negative_control", ["pfos2a", "pfos2b"]).join("\n"), /Includes: pFosill-2$/m, "familyHoverLines deduplicates identical short labels");
  });
  check("Evidence Map never passes null to DOM append and includes plain-English caption and cutoff label", () => {
    dom.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", log10_e: -20, samples: ["S1"], n_samples: 1 },
      ]),
      donor: { name: "multi", length: 9719, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9719 }] },
      samples: [{ name: "S1", stage: "done" }],
    });
    const host = new FakeNode("div"); host.clientWidth = 900;
    const rawAppend = host.append.bind(host);
    const badArgs = [];
    host.append = (...args) => { for (const a of args) if (a == null) badArgs.push(a); return rawAppend(...args); };
    dom.drawOverviewScatter(host, { tier: "all" }, dom.TRANSFERS);
    assert.equal(badArgs.length, 0, `drawOverviewScatter must never pass null/undefined to host.append, got ${badArgs.length}`);
    assert.ok(!host.textContent.includes("null"), `Evidence Map must not render literal 'null': ${host.textContent}`);
    assert.ok(host.textContent.includes("Dots = insertions") && host.textContent.includes("E = 0.05 cutoff") && host.textContent.includes("Click to inspect reads"), `missing plain-English explanation: ${host.textContent}`);
  });
  check("Inverted Genes x Donors heatmap keeps Genes shown select valid across 31 and 100 genes", () => {
    const contigs = [{ name: "d1", label: "piggyBac", kind: "foreign_euk_te", length: 2472 }];
    const calls = Array.from({ length: 31 }, (_, i) => ({
      ...engineCall(i + 1, { tier: 1 }), virus: "d1", genes: `GENE${i + 1}`, where: "intron", samples: ["S1"], n_samples: 1,
      breakpoint: joinFor(1000 * (i + 1), { donor_chrom: "d1" }), joins: [joinFor(1000 * (i + 1), { donor_chrom: "d1" })],
    }));
    dom.adopt({ ...documentOf(NEW_LEGEND, calls), donor: { name: "multi", length: 2472, genes: [], contigs }, samples: [{ name: "S1", stage: "done" }] });
    const host = new FakeNode("div"); host.clientWidth = 1200;
    const st = { geneLimit: 20, donorLimit: 0, donorMode: "donor" };
    dom.drawGeneDonorHeatmap(host, { tier: "all" }, dom.TRANSFERS, () => {}, { preview: false, state: st });
    const sel = host.findAll(n => n.tag === "select")[0];
    const optVals = sel.findAll(n => n.tag === "option").map(o => o.attrs.value);
    assert.ok(optVals.includes(sel.value), `select value ${JSON.stringify(sel.value)} must match an option in ${JSON.stringify(optVals)}`);
    assert.equal(host.findAll(n => n.tag === "thead")[0].findAll(n => n.tag === "th" && (n.attrs.class ?? "").includes("hm-row"))[0].textContent, "Donor");
    // When stale geneLimit exceeds gene count (e.g. 40 > 31), select cleanly falls back to "0" (All 31)
    st.geneLimit = 40;
    const host2 = new FakeNode("div"); host2.clientWidth = 1200;
    dom.drawGeneDonorHeatmap(host2, { tier: "all" }, dom.TRANSFERS, () => {}, { preview: false, state: st });
    const sel2 = host2.findAll(n => n.tag === "select")[0];
    assert.equal(sel2.value, "0");
    assert.ok(sel2.findAll(n => n.tag === "option").some(o => o.attrs.value === "0" && o.textContent === "All 31"));
  });
  check("Bucket A Batch 1 cleanup & parity regressions", () => {
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    for (const k of ["foreign_euk_te", "bacterial_mge", "euk_microbe_diet", "human_te_control", "negative_control"]) {
      assert.ok(css.includes(`.kdot.k-${k}`), `style.css missing .kdot.k-${k}`);
    }
    assert.ok(!css.includes(".age-badge.neg") && !css.includes(".hm-inter th") && !css.includes("--s-8:"), "dead CSS selectors/vars removed");
    assert.ok(css.includes(".seqtools .check {"), ".check rule scoped to .seqtools");
    const tStart = css.indexOf("/* === tiers-ui === */");
    const tEnd = css.indexOf("/* === ", tStart + 5);
    assert.ok(tStart >= 0 && (tEnd - tStart) <= 600, "tiers-ui block preserved <= 600 B");

    dom.adopt({
      ...documentOf(NEW_LEGEND, [{
        ...engineCall(1, { tier: 5 }), virus: "piggyBac", chr: "chr1", start: 100, stop: 200,
        both_flanks: true, samples: ["S1"], n_samples: 1,
        joins: [{ flank: "L", recipient: 100, donor: 1, orientation: "+", fragments: 5, split: 5, reach: [60, 60] },
                { flank: "R", recipient: 103, donor: 2472, orientation: "+", fragments: 5, split: 5, reach: [60, 60] }],
        te_fingerprint: { family: "piggyBac", class: "DNA", terminal: "TIR", termini_ok: true, left_at_end: true, right_at_end: true, observed_tsd_bp: 4, tsd_match: true, vector_risk: true, verdict: "canonical_vector" },
      }]),
      donor: { name: "screen_v5", length: 2472, genes: [], contigs: [{ name: "piggyBac", label: "piggyBac", kind: "vector", length: 2472 }] },
      samples: [{ name: "S1", stage: "done" }],
    });
    const vecRow = dom.evidenceBalance(dom.TRANSFERS[0]).rows.find(r => r.id === "scar");
    assert.ok(vecRow?.forText.includes("Canonical vector-end join (plasmid/vector risk)") && !vecRow.forText.includes("Canonical transposition"), `canonical_vector scar text: ${vecRow?.forText}`);

    const scDoc = {
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "te1", chr: "chr1", start: 100, stop: 200, samples: ["S1"], n_samples: 1, te_fingerprint: { verdict: "canonical_transposition", termini_ok: true, vector_risk: false } },
        { ...engineCall(2, { tier: 5 }), virus: "neg1", chr: "chr1", start: 500, stop: 600, samples: ["S1"], n_samples: 1 },
      ]),
      donor: { name: "screen_v5", length: 5000, genes: [], contigs: [{ name: "te1", label: "TE1", kind: "foreign_euk_te", length: 2000 }, { name: "neg1", label: "NEG1", kind: "negative_control", length: 2000 }] },
      samples: [{ name: "S1", stage: "done" }],
    };
    dom.adopt(scDoc);
    const sigHost = domContext.document.createElement("div");
    dom.drawOverviewSignal(sigHost, { tier: "all" }, dom.TRANSFERS);
    assert.ok(sigHost.findAll(n => n.tag === "a" && (n.attrs.href ?? "").includes("kind=negative_control")).length > 0, "Negative controls bar links to kind=negative_control");
    const scHost = domContext.document.createElement("div");
    dom.drawOverviewScatter(scHost, { tier: "all" }, dom.TRANSFERS);
    const scSvg = scHost.findAll(n => n.tag === "svg")[0];
    assert.ok(scSvg && scSvg.listeners?.pointermove?.length > 0, "drawOverviewScatter wires shared attachMarks");

    const dtHost = domContext.document.createElement("div");
    dom.donorTrack(dtHost, { contig: { name: "neg1", label: "NEG1", length: 2000, genes: [] }, junctions: [{ pos: 500, tier: 5, flank: "L", orientation: "+" }] });
    const dtHit = dtHost.findAll(n => n.tag === "rect" && n.attrs.fill === "transparent")[0];
    assert.ok(dtHit && readTip(dtHit).toLowerCase().includes("blocked") && !readTip(dtHit).toLowerCase().includes("tier 4"), `donorTrack Tier 5 tip: ${dtHit ? readTip(dtHit) : "missing"}`);

    const denseT5 = Array.from({ length: 260 }, (_, i) => ({ ...engineCall(i + 1, { tier: i === 0 ? 5 : 2 }), virus: "te1", chr: "chr1", start: 1000 * i, stop: 1000 * i + 100, samples: ["S1"], n_samples: 1 }));
    dom.adopt({ ...scDoc, transfers: denseT5, recipient: { name: "hg38", chromosomes: [["chr1", 300000]] } });
    const gsHost = domContext.document.createElement("div");
    dom.genomeStrip(gsHost, dom.TRANSFERS, "band", {});
    const gsBins = gsHost.findAll(n => n.attrs.class === "chr-hit dense-bin");
    assert.ok(gsBins.some(b => readTip(b).toLowerCase().includes("blocked")), `genomeStrip dense bin tips missing Tier 5 (${gsBins.length} bins)`);

    dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S_WAIT", stage: "queued" }] });
    assert.equal(dom.viewQualityOf({ args: ["S_WAIT"] }).tab, "samples", "viewQualityOf unfinished sample highlights samples tab");

    dom.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done", sequenced: 1000 }] });
    assert.equal(dom.matrixBlock({ tier: "all" }), null, "matrixBlock returns null when empty");

    const adTxt = readTip(dom.addonsBlock({ longread: {}, archive: { screened: 4, sentinel: 2, denovo: 1, mmseqs: 1, rescan_v4: 1 } }).findAll(n => n.attrs.class === "tipq")[0]);
    assert.ok(adTxt.includes("Background screen 2") && adTxt.includes("Taxon ID 1") && !adTxt.includes("Sentinel"), `addonsBlock tip: ${adTxt}`);

    const hTxt = dom.viewHelp({ query: new URLSearchParams() }).node.textContent;
    for (const stale of ["Gate · 4 levels", "Confirmed + Probable", ".wra.cram", "screen_v4_addon", "build_screen_v3.py", "wallaby/significance.py", "META.calling", "SHOWN_LOCI", "rescan-archive", "MMseqs2 container", "evidence.start_of", "rank.molecule"]) {
      assert.ok(!hTxt.includes(stale), `49-help.js leaks stale/dev string: ${stale}`);
    }

    const s43 = readFileSync(join(root, "wallaby/site/js/43-samples.js"), "utf8");
    assert.ok(s43.includes('id: "donors-here-table"') && !s43.includes('], rows, { id: "donors-here"'), "donorsHere uses distinct inner table id");
    const s41 = readFileSync(join(root, "wallaby/site/js/41-ageing.js"), "utf8");
    assert.ok(s41.includes("f.p != null && f.p < 0.05"), "41-ageing.js guards null p-value");
    const s47 = readFileSync(join(root, "wallaby/site/js/47-sequence.js"), "utf8");
    assert.ok(s47.includes('safe === "X" || safe === "x" ? "·" : letter') && !s47.includes('">${letter}</a>'), "47-sequence.js sanitizes join base letter");
  });
}

// === run-controls ===
{
  class FakeNodeRC {
    constructor(tag, text = "") { this.tag = tag; this.text = text; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(name, value) { this.attrs[name] = String(value); }
    getAttribute(name) { return this.attrs[name] ?? null; }
    removeAttribute(name) { delete this.attrs[name]; }
    addEventListener(name, fn) { (this.listeners[name] ??= []).push(fn); }
    append(...kids) { for (const kid of kids) if (kid != null && kid !== false) this.children.push(kid instanceof FakeNodeRC ? kid : new FakeNodeRC("#text", String(kid))); }
    prepend(...kids) { const add = []; for (const kid of kids) if (kid != null && kid !== false) add.push(kid instanceof FakeNodeRC ? kid : new FakeNodeRC("#text", String(kid))); this.children.unshift(...add); }
    appendChild(kid) { this.append(kid); return kid; }
    insertBefore(kid, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, kid); else this.children.unshift(kid); return kid; }
    querySelector(sel) { if (sel === ".wrap") return this.findAll(n => (n.attrs.class ?? "").split(/\s+/).includes("wrap"))[0] ?? null; if (sel === "p") return this.findAll(n => n.tag === "p")[0] ?? null; return null; }
    click() { for (const fn of this.listeners.click ?? []) fn({ target: this, preventDefault() {} }); }
    replaceChildren(...kids) { this.children = []; this.append(...kids); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(child => child.textContent).join(""); }
    set textContent(value) { this.text = String(value); this.children = this.tag === "#text" ? [] : [new FakeNodeRC("#text", String(value))]; }
    findAll(pred, out = []) { if (pred(this)) out.push(this); for (const child of this.children) child.findAll(pred, out); return out; }
  }
  const rcFiles = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "43-samples", "48-run"].map(name => readFileSync(join(root, "wallaby/site/js", `${name}.js`), "utf8"));
  const rcCtx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: FakeNodeRC, requestAnimationFrame: run => run(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: () => null, createElement: tag => { const n = new FakeNodeRC(tag); if (tag === "canvas") n.getContext = () => ({ setTransform() {}, scale() {}, clearRect() {}, fillRect() {}, fillText() {} }); return n; }, createElementNS: (_, tag) => new FakeNodeRC(tag), createTextNode: text => new FakeNodeRC("#text", text), body: new FakeNodeRC("body"), documentElement: Object.assign(new FakeNodeRC("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "http:", hostname: "127.0.0.1" }, navigator: {}, history: {}, term: (_, label) => label, later() {}, $: () => null, say() {}, checking: false };
  rcCtx.globalThis = rcCtx;
  vm.createContext(rcCtx);
  vm.runInContext(`${rcFiles.join("\n")}\nglobalThis.__rc = { adopt, effectiveRunReadings, effectiveRunJobs, effectiveRunUsage, seriesStep, runStartEpoch, runCharts, setLive(t, s, h) { liveTelemetry = t; liveStarted = s; liveHistory = h; } };`, rcCtx, { filename: "rc-run.js" });
  const rc = rcCtx.__rc;

  check("run-controls: 24h rolling history survives batch restart, aligns job offsets, and eliminates 50s publish gaps while preserving real >3m gaps", () => {
    const batchStart = 1798482000;
    const histStart = batchStart - 20 * 3600; // 20 hours of prior batches
    const history = [];
    for (let s = 0; s <= 20 * 3600; s += 180) {
      history.push({ ep: histStart + s, cpu: 50, cores: [50, 50], memory_gb: 15, down_mbps: 120, gpu: 10, gpu_memory_gb: 7 });
    }
    rc.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { ...documentOf(NEW_LEGEND, []).meta, finished: false },
      samples: [{ name: "S1", stage: "scanning" }],
      run: { threads: 2, memory_gb: 32, started: batchStart, history, telemetry: [{ t: 0, cpu: 60, cores: [60, 60], memory_gb: 16 }], jobs: [{ job: "scan", sample: "S1", start: 10, end: 120, threads: 2 }], usage: { seconds: 120, cpu_mean: 60 } },
    });
    rc.setLive([{ t: 10, cpu: 62, cores: [62, 62], memory_gb: 16 }, { t: 62, cpu: 64, cores: [64, 64], memory_gb: 16 }], batchStart, history);
    const readings = rc.effectiveRunReadings();
    assert.ok(readings.at(-1).t > 20 * 3600, `expected >20h span across restart, got ${readings.at(-1).t}`);
    assert.equal(rc.runStartEpoch(readings), histStart);
    const jobs = rc.effectiveRunJobs(readings);
    assert.equal(jobs[0].start, 20 * 3600 + 10, "current batch job offset aligns to 24h timeline");

    // 52s publish stall stays connected (1 SVG path per panel), whereas a real 400s pause splits into 2 paths
    rc.adopt({ ...documentOf(NEW_LEGEND, []), run: { threads: 2, memory_gb: 32, telemetry: [], jobs: [], usage: {} } });
    rc.setLive([], null, []);
    const stallSeries = [
      { t: 0, cpu: 40, cores: [40], memory_gb: 10 },
      { t: 15, cpu: 42, cores: [42], memory_gb: 10 },
      { t: 67, cpu: 45, cores: [45], memory_gb: 10 }, // 52s publish stall
      { t: 82, cpu: 46, cores: [46], memory_gb: 10 },
    ];
    const chartNoGap = rc.runCharts(stallSeries, [], {});
    chartNoGap.update(stallSeries, [], {});
    const cpuPaths1 = chartNoGap.findAll(n => n.tag === "path" && n.attrs.fill === "none");
    assert.equal(cpuPaths1.length, 2, "52s stall renders 1 continuous path per panel (CPU + RAM = 2)");

    const realPauseSeries = [
      { t: 0, cpu: 40, cores: [40], memory_gb: 10 },
      { t: 15, cpu: 42, cores: [42], memory_gb: 10 },
      { t: 420, cpu: 45, cores: [45], memory_gb: 10 }, // 405s genuine pause
      { t: 435, cpu: 46, cores: [46], memory_gb: 10 },
    ];
    const chartRealGap = rc.runCharts(realPauseSeries, [], {});
    chartRealGap.update(realPauseSeries, [], {});
    const cpuPaths2 = chartRealGap.findAll(n => n.tag === "path" && n.attrs.fill === "none");
    assert.equal(cpuPaths2.length, 4, "real >3min pause splits into 2 segments per panel (CPU + RAM = 4)");
  });

  await checkLater("run-controls: interactive mountRunControls / paintRunControls / sendControl handle offline, confirm cancel, stop, resume, and bandwidth toggle", async () => {
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");
    const ctrlSlice = appSrc.slice(appSrc.indexOf("const CTRL_LOCAL ="), appSrc.indexOf("\nwindow.__boot.firstView"));
    assert.ok(ctrlSlice.includes("mountRunControls") && ctrlSlice.includes("sendControl"), "control functions present in app.js");
    const liveAside = new FakeNodeRC("aside"); liveAside.attrs.id = "live"; liveAside.hidden = true;
    const liveWrap = new FakeNodeRC("div"); liveWrap.attrs.class = "wrap";
    const liveP = new FakeNodeRC("p"); const liveState = new FakeNodeRC("strong", "Running"); liveState.attrs.id = "live-state";
    liveP.append(liveState); liveWrap.append(liveP); liveAside.append(liveWrap);
    const byId = { live: liveAside, "live-state": liveState };
    const calls = [], toasts = [];
    let allowConfirm = false;
    const ctrlCtx = {
      console, Node: FakeNodeRC, served: true, stalled: false, liveControl: null,
      location: { hostname: "127.0.0.1", protocol: "http:" },
      $: id => byId[id] ?? null,
      say(node, text) { if (node) node.textContent = text; },
      toast(msg) { toasts.push(msg); },
      confirm() { return allowConfirm; },
      document: { createElement: tag => new FakeNodeRC(tag), createTextNode: text => new FakeNodeRC("#text", text) },
      fetch: async (url, opts = {}) => {
        calls.push({ url, method: opts.method ?? "GET", body: opts.body ?? null });
        if (url.endsWith("/pause")) return { ok: true, status: 200, json: async () => ({ ok: true, state: "paused", bandwidth_mode: "scheduled", limit_kbps: 1017 }) };
        if (url.endsWith("/stop")) return { ok: true, status: 200, json: async () => ({ ok: true, state: "stopped", bandwidth_mode: "scheduled", limit_kbps: 1017 }) };
        if (url.endsWith("/resume")) return { ok: true, status: 200, json: async () => ({ ok: true, state: "running", from_stopped: true, bandwidth_mode: "scheduled", limit_kbps: 1017 }) };
        if (url.endsWith("/bandwidth")) return { ok: true, status: 200, json: async () => ({ ok: true, state: "running", bandwidth_mode: JSON.parse(opts.body).mode, limit_kbps: null }) };
        return { ok: false, status: 404, json: async () => null };
      },
      setTimeout() { return 0; },
    };
    const coreHead = readFileSync(join(root, "wallaby/site/js/00-core.js"), "utf8");
    const hSlice = coreHead.slice(coreHead.indexOf("function fillNode("), coreHead.indexOf("\nconst s ="));
    ctrlCtx.globalThis = ctrlCtx;
    vm.createContext(ctrlCtx);
    vm.runInContext(`${hSlice}\n${ctrlSlice}\nglobalThis.__ctrl = { mountRunControls, paintRunControls, sendControl, setState(v) { liveControl = v; paintRunControls(); } };`, ctrlCtx, { filename: "rc-ctrl.js" });
    const nodes = ctrlCtx.__ctrl.mountRunControls();
    assert.ok(nodes && nodes.pauseBtn.disabled && nodes.stopBtn.disabled && nodes.resumeBtn.disabled && nodes.bwBtn.disabled, "offline disables all 4 buttons");
    assert.ok(nodes.bar.title.includes("127.0.0.1:8771"), "offline tooltip mentions control daemon");

    // Online running state
    ctrlCtx.__ctrl.setState({ ok: true, state: "running", bandwidth_mode: "scheduled", limit_kbps: 1017 });
    assert.equal(liveAside.hidden, false);
    assert.equal(nodes.pauseBtn.disabled, false);
    assert.equal(nodes.stopBtn.disabled, false);
    assert.equal(nodes.resumeBtn.disabled, true);
    assert.equal(nodes.bwBtn.textContent, "Full 10pm–7am");

    // Stop cancelled by confirm() -> zero POST calls
    allowConfirm = false;
    nodes.stopBtn.click();
    assert.equal(calls.length, 0, "Stop cancelled by confirm() must not POST");

    // Stop confirmed -> POST /api/control/stop -> state becomes stopped, button becomes Restart
    allowConfirm = true;
    nodes.stopBtn.click();
    await new Promise(r => setTimeout(r, 10));
    assert.equal(calls.at(-1).url, "http://127.0.0.1:8771/api/control/stop");
    assert.equal(calls.at(-1).method, "POST");
    assert.equal(liveState.textContent, "Stopped");
    assert.equal(nodes.resumeBtn.textContent, "Restart");
    assert.equal(nodes.resumeBtn.disabled, false);

    // Restart -> POST /api/control/resume -> running
    nodes.resumeBtn.click();
    await new Promise(r => setTimeout(r, 10));
    assert.equal(calls.at(-1).url, "http://127.0.0.1:8771/api/control/resume");
    assert.equal(liveState.textContent, "Running");

    // Bandwidth toggle -> POST /api/control/bandwidth {"mode":"full_24_7"}
    nodes.bwBtn.click();
    await new Promise(r => setTimeout(r, 10));
    assert.equal(calls.at(-1).url, "http://127.0.0.1:8771/api/control/bandwidth");
    assert.equal(calls.at(-1).body, '{"mode":"full_24_7"}');
    assert.equal(nodes.bwBtn.textContent, "Full 24/7");
  });
}

// === reads-viz-fix ===
{
  class N {
    constructor(t, tx = "") { this.tag = t; this.text = tx; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...xs) { for (const x of xs) if (x != null && x !== false) this.children.push(x instanceof N ? x : new N("#text", String(x))); }
    prepend(...xs) { const a = []; for (const x of xs) if (x != null && x !== false) a.push(x instanceof N ? x : new N("#text", String(x))); this.children.unshift(...a); }
    appendChild(x) { this.append(x); return x; }
    insertBefore(x, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, x); else this.children.unshift(x); return x; }
    get firstChild() { return this.children[0] ?? null; }
    replaceChildren(...xs) { this.children = []; this.append(...xs); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    findAll(fn, out = []) { if (fn(this)) out.push(this); for (const c of this.children) c.findAll(fn, out); return out; }
  }
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "41-ageing", "42-insertion"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const ctx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: N, requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: () => null, createElement: t => new N(t), createElementNS: (_, t) => new N(t), createTextNode: tx => new N("#text", tx), body: new N("body"), documentElement: Object.assign(new N("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: () => null, say() {}, checking: false };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__rv = { adopt, get TRANSFERS() { return TRANSFERS; }, resolveTeFp, resolvedEndsOf, evidenceBalance, evidenceBalanceTable, verdict, viewInsertion, readsBlock, readsOf, redrawAll, clearDraws() { drawers.clear(); }, drawSketch, drawAcross, genomeHead, frameOf, layoutOf };`, ctx, { filename: "reads-viz-fix.js" });
  const rv = ctx.__rv, fl = (code, text) => ({ code, text });
  const contigs = [
    { name: "DF007626884", label: "DF007626884", kind: "foreign_euk_te", length: 4011, circular: false },
    { name: "DF002407927", label: "DF002407927", kind: "foreign_euk_te", length: 8712, circular: false },
    { name: "DF003449604", label: "DF003449604", kind: "foreign_euk_te", length: 4069, circular: false },
  ];
  const library = [
    { name: "DF007626884", label: "DF007626884", kind: "foreign_euk_te", length: 4011, info: { Class: "LINE/L2.", Organism: "Ixodes ricinus" } },
    { name: "DF002407927", label: "DF002407927", kind: "foreign_euk_te", length: 8712, info: { Class: "LINE/R1.", Organism: "Anopheles coluzzii" } },
    { name: "DF003449604", label: "DF003449604", kind: "foreign_euk_te", length: 4069, info: { Class: "LINE/CR1.", Organism: "Heligmosomoides polygyrus" } },
  ];
  const samps = ["SRR1", "SRR2", "SRR3", "SRR4", "SRR5", "SRR6"].map(name => ({ name, stage: "done", alone: 50 }));
  const jL2L = { recipient: 35867081, flank: "L", orientation: "-", donor_chrom: "DF007626884", donor: 4011, split: 9, clipped: 9, fragments: 9, reach: [119, 29], microhomology: 11 };
  const jL2R = { recipient: 35867071, flank: "R", orientation: "-", donor_chrom: "DF007626884", donor: 3984, split: 11, clipped: 11, fragments: 11, reach: [131, 28], microhomology: 10 };
  const jR1L = { recipient: 203619666, flank: "L", orientation: "-", donor_chrom: "DF002407927", donor: 2939, split: 81, clipped: 82, fragments: 82, reach: [132, 28], microhomology: 10 };
  const jR1R = { recipient: 203619657, flank: "R", orientation: "-", donor_chrom: "DF002407927", donor: 2914, split: 70, clipped: 72, fragments: 72, reach: [135, 27], microhomology: 11 };
  const jCR1 = { recipient: 128044287, flank: "L", orientation: "+", donor_chrom: "DF003449604", donor: 1, split: 10, clipped: 10, fragments: 10, reach: [100, 25], microhomology: 1 };

  rv.adopt({
    ...documentOf(NEW_LEGEND, [
      // 1. L2 (tick) — 2 resolved ends, short overhang (both_flanks=false), polyA L matched + R internal
      { ...engineCall(403, { tier: 3, flags: [fl("short_overhang", "short"), fl("shared_junction", "same join")] }), virus: "DF007626884", chr: "chr2", start: 35866595, stop: 35867434, samples: ["SRR1", "SRR2", "SRR3", "SRR4", "SRR5", "SRR6"], n_samples: 6, split: 19, discordant: 0, fragments: 19, reads: 42, both_flanks: false, resolved: true, orientation: "-", mechanism_class: "human_paralog", breakpoint: jL2R, joins: [jL2R, jL2L], loci: ["SRR1:403"],
        te_fingerprint: { family: "LINE", class: "LINE", terminal: "polyA", expected_tsd: [7, 20], expected_motif: "", vector_risk: false, observed_tsd_bp: 11, tsd_seq: "", tsd_match: true, left_at_end: true, right_at_end: false, termini_ok: false, verdict: "internal_fragment", notes: ["Join lies inside the element rather than at its TIR/LTR terminus."] } },
      // 2. R1 (Anoph) — stale results.json non_terminal + mechanism_class="unresolved" + both_flanks=false
      { ...engineCall(271, { tier: 3, flags: [fl("short_overhang", "short"), fl("shared_junction", "same join")] }), virus: "DF002407927", chr: "chr1", start: 203619038, stop: 203620352, samples: ["SRR1", "SRR2"], n_samples: 2, split: 149, discordant: 0, fragments: 149, reads: 328, both_flanks: false, resolved: true, orientation: "-", mechanism_class: "unresolved", breakpoint: jR1L, joins: [jR1L, jR1R], loci: ["SRR1:271"],
        te_fingerprint: { family: "DF002407927", class: "foreign_euk_te", terminal: "none", expected_tsd: [0, 0], expected_motif: "", vector_risk: false, observed_tsd_bp: 10, tsd_seq: "", tsd_match: null, left_at_end: null, right_at_end: null, termini_ok: null, verdict: "non_terminal", notes: [] } },
      // 3. CR1 (worm) — 1 end at donor base 1 (5' end of LINE/CR1)
      { ...engineCall(961, { tier: 3, flags: [fl("short_overhang", "short")] }), virus: "DF003449604", chr: "chr4", start: 128043831, stop: 128044287, samples: ["SRR1"], n_samples: 1, split: 13, discordant: 0, fragments: 14, reads: 20, both_flanks: false, resolved: true, orientation: "+", mechanism_class: "human_paralog", breakpoint: jCR1, joins: [jCR1], loci: ["SRR1:961"],
        te_fingerprint: { family: "LINE", class: "LINE", terminal: "polyA", expected_tsd: [7, 20], expected_motif: "", vector_risk: false, observed_tsd_bp: null, tsd_seq: "", tsd_match: null, left_at_end: true, right_at_end: null, termini_ok: true, verdict: "terminus_matched", notes: [] } },
      // 4. Clean Confirmed call with ONLY shared_junction against (tests no empty rows above Against(1) + inline sample links)
      { ...engineCall(10, { tier: 1, flags: [fl("shared_junction", "same join")] }), virus: "DF003449604", chr: "chr4", start: 5000, stop: 5100, samples: ["SRR1", "SRR2", "SRR3", "SRR4", "SRR5", "SRR6"], n_samples: 6, split: 10, discordant: 5, fragments: 15, reads: 16, both_flanks: true, resolved: true, orientation: "+",
        breakpoint: { ...jCR1, recipient: 5050, reach: [70, 70] }, joins: [{ ...jCR1, recipient: 5050, reach: [70, 70] }], loci: ["SRR1:10"] },
    ]),
    donor: { name: "screen_v5", length: 16792, genes: [], contigs },
    library,
    recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr2", 242193529], ["chr4", 190214555]] },
    samples: samps,
    loci: [
      { key: "SRR1:403", id: 403, sample: "SRR1", chr: "chr2", start: 35866595, stop: 35867434, pairs: 5, fragments: 5, split: 5, discordant: 0, shared: 0, breakpoints: [jL2R, jL2L], detail: [] },
      { key: "SRR1:271", id: 271, sample: "SRR1", chr: "chr1", start: 203619038, stop: 203620352, pairs: 20, fragments: 20, split: 20, discordant: 0, shared: 0, breakpoints: [jR1L, jR1R], detail: [] },
      { key: "SRR1:961", id: 961, sample: "SRR1", chr: "chr4", start: 128043831, stop: 128044287, pairs: 7, fragments: 7, split: 6, discordant: 0, shared: 0, breakpoints: [jCR1], detail: [] },
      { key: "SRR1:10", id: 10, sample: "SRR1", chr: "chr4", start: 5000, stop: 5100, pairs: 15, fragments: 15, split: 10, discordant: 5, shared: 0, breakpoints: [{ ...jCR1, recipient: 5050, reach: [70, 70] }],
        detail: [
          [0, "s1", [[4980, 5050, 0, 70, "+"]], [[1, 70, 70, 0, "+", "DF003449604"]], 3],
          [0, "w1", [[4990, 5050, 0, 20, "+"]], [[1, 20, 60, 0, "+", "DF003449604"]], 3],
          [0, "w2", [[4990, 5050, 0, 20, "+"]], [[1, 20, 60, 0, "+", "DF003449604"]], 1],
        ] },
    ],
  });

  const runRv = (name, fn) => { try { fn(); } catch (e) { failures.push(`${name}: ${e.message}`); } };
  runRv("L2 tick: 2 ends, accurate LINE polyA terminus vs internal break, non-overlapping graph badges", () => {
    const t = rv.TRANSFERS.find(x => x.id === 403), vNode = rv.verdict(t), bal = rv.evidenceBalance(t);
    assert.ok(vNode.textContent.includes("2 ends") && !vNode.textContent.includes("1 end"), `L2 ends: ${vNode.textContent}`);
    assert.ok(vNode.textContent.includes("Split reach stops short of 35 bp"), `L2 why: ${vNode.textContent}`);
    const scar = bal.rows.find(r => r.id === "scar");
    assert.ok(!scar.againstText.includes("TIR/LTR") && scar.againstText.includes("R break inside element body") && scar.againstText.includes("5'/3' end"), `L2 scar against: ${scar.againstText}`);
    assert.ok(scar.forText.includes("L at 3' polyA") && scar.forText.includes("11 bp TSD"), `L2 scar for: ${scar.forText}`);
    const ins = rv.viewInsertion({ args: ["403"], query: new URLSearchParams() }).node;
    ins.findAll(n => n.attrs.id === "reads")[0].isConnected = true;
    rv.redrawAll();
    const pills = ins.findAll(n => n.tag === "g" && /^(tsd|term)-pill/.test(n.attrs.class ?? ""));
    assert.ok(pills.some(p => p.textContent.includes("3' polyA ✓")) && pills.some(p => p.textContent.includes("internal")) && pills.some(p => p.textContent.includes("TSD 11 bp ✓")), `L2 pills: ${pills.map(p => p.textContent)}`);
    const rects = pills.map(p => p.findAll(c => c.tag === "rect")[0]).map(r => ({ x0: +r.attrs.x, x1: +r.attrs.x + +r.attrs.width, y: +r.attrs.y })).sort((a, b) => a.x0 - b.x0);
    for (let i = 1; i < rects.length; i++) if (rects[i].y === rects[i - 1].y) assert.ok(rects[i].x0 >= rects[i - 1].x1, `L2 pills overlap: ${JSON.stringify(rects)}`);
    const fpFold = ins.findAll(n => n.attrs.id === "te-fp")[0];
    fpFold.make?.();
    assert.ok(fpFold.textContent.includes("3' polyA ✓") && fpFold.textContent.includes("Internal break") && fpFold.textContent.includes("4,011") && fpFold.textContent.includes("3,984") && fpFold.textContent.includes("11 bp") && !fpFold.textContent.includes("TIR/LTR"), `L2 teFold: ${fpFold.textContent}`);
  });
  runRv("R1 Anoph: repairs stale non_terminal to LINE (R1), 2 ends, Short-reach join (never Unresolved join)", () => {
    const t = rv.TRANSFERS.find(x => x.id === 271), fp = rv.resolveTeFp(t), vNode = rv.verdict(t);
    assert.equal(fp.family, "LINE (R1)"); assert.equal(fp.terminal, "polyA");
    assert.equal(fp.left_at_end, false); assert.equal(fp.right_at_end, false); assert.equal(fp.tsd_match, true); assert.equal(fp.verdict, "internal_fragment");
    assert.ok(vNode.textContent.includes("2 ends") && vNode.textContent.includes("Short-reach join") && !vNode.textContent.includes("Unresolved join"), `R1 verdict: ${vNode.textContent}`);
    const ins = rv.viewInsertion({ args: ["271"], query: new URLSearchParams() }).node;
    const fpFold = ins.findAll(n => n.attrs.id === "te-fp")[0];
    fpFold.make?.();
    assert.ok(fpFold.textContent.includes("2,939") && fpFold.textContent.includes("2,914") && fpFold.textContent.includes("TSD: 10 bp ✓") && !fpFold.textContent.includes("non terminal"), `R1 fpFold: ${fpFold.textContent}`);
  });
  runRv("CR1 worm: 5' end terminus marker on reads graph, header badge, and diagram (never TIR/LTR end)", () => {
    const t = rv.TRANSFERS.find(x => x.id === 961), ins = rv.viewInsertion({ args: ["961"], query: new URLSearchParams() }).node;
    ins.findAll(n => n.attrs.id === "reads")[0].isConnected = true;
    rv.redrawAll();
    const titleSub = ins.findAll(n => n.attrs.class === "sub")[0].textContent;
    assert.ok(titleSub.includes("5' end") && !titleSub.includes("TIR/LTR"), `CR1 header tag: ${titleSub}`);
    const termPills = ins.findAll(n => n.tag === "g" && (n.attrs.class ?? "").includes("term-pill"));
    assert.ok(termPills.length === 1 && termPills[0].textContent.includes("5' end ✓"), `CR1 reads graph terminus badge missing: ${termPills.map(p => p.textContent)}`);
    const fpFold = ins.findAll(n => n.attrs.id === "te-fp")[0];
    fpFold.make?.();
    assert.ok(fpFold.textContent.includes("5' end ✓") && fpFold.textContent.includes("1/4,069") && !fpFold.textContent.includes("TIR/LTR"), `CR1 fpFold: ${fpFold.textContent}`);
  });
  runRv("shared_junction Against row sorts first (zero empty rows above) and links to actual samples", () => {
    const t = rv.TRANSFERS.find(x => x.id === 10), tbl = rv.evidenceBalanceTable(t);
    const bodyRows = tbl.findAll(n => n.tag === "tbody")[0].children;
    assert.ok(bodyRows[0].textContent.includes("Chance & recurrence") && bodyRows[0].textContent.includes("Exact same join recurs"), "Against row sorts to top of table");
    const links = bodyRows[0].findAll(n => n.tag === "a" && (n.attrs.href ?? "").startsWith("#/sample/"));
    assert.equal(links.length, 4, "shows first 4 clickable sample links");
    assert.ok(bodyRows[0].textContent.includes("(+2 more)"), "shows +N more overflow trigger");
    const emptyAg = bodyRows.slice(1).map(r => r.children[2]?.textContent ?? "");
    assert.ok(emptyAg.every(tx => tx === ""), `no filler dash in empty Against cells: ${JSON.stringify(emptyAg)}`);
  });
  runRv("Reads page consolidates weak-reads into ONE single toggle across Across, Host, and Donor views", () => {
    const t = rv.TRANSFERS.find(x => x.id === 10), rObj = rv.readsOf(t, "SRR1");
    for (const v of ["", "human", "donor"]) {
      for (const wk of ["", "show"]) {
        rv.clearDraws();
        const rb = rv.readsBlock(rObj, { view: v, at: () => "#/", href: () => "#/", key: `wk-${v}-${wk}`, title: "Reads", weak: wk });
        rb.isConnected = true; rv.redrawAll(); rb.isConnected = false;
        const toggles = rb.findAll(n => n.tag === "a" && (n.attrs["data-key"] === "weak" || n.attrs["data-key"] === "weak-band"));
        assert.equal(toggles.length, 1, `expected exactly 1 weak toggle in view="${v}" weak="${wk}", got ${toggles.length}`);
        assert.equal(rb.findAll(n => (n.attrs.class ?? "").includes("weakband")).length, 0, "legacy duplicate .weakband removed");
        assert.ok(!rb.textContent.includes("use Show weak below"), "legacy duplicate weak note removed");
      }
    }
  });
  // === te-crosslinks ===
  check("te-crosslinks: CACTA internal break explains unresolved/internal & bidirectional organism links work", () => {
    rv.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 2 }), virus: "D1", viruses: { D1: 20, D2: 8, D3: 2 }, chr: "chr5", start: 1000, stop: 1200, samples: ["S1"], n_samples: 1, split: 10, discordant: 2, fragments: 12, reads: 12, both_flanks: false, resolved: true, orientation: "+", genes: "G1",
          breakpoint: { recipient: 1200, flank: "R", orientation: "+", donor_chrom: "D1", donor: 500, split: 10, clipped: 10, fragments: 10, reach: [90, 60], microhomology: 0 },
          joins: [{ recipient: 1200, flank: "R", orientation: "+", donor_chrom: "D1", donor: 500, split: 10, clipped: 10, fragments: 10, reach: [90, 60], microhomology: 0 }],
          te_fingerprint: { family: "CACTA (En/Spm)", class: "DNA transposon", terminal: "TIR", expected_tsd: [3, 3], expected_motif: "", vector_risk: false, observed_tsd_bp: null, tsd_seq: "", tsd_match: null, left_at_end: null, right_at_end: false, termini_ok: false, verdict: "internal_fragment", notes: ["Join lies inside the element rather than at its TIR/LTR terminus."] } },
        { ...engineCall(2, { tier: 3 }), virus: "D2", viruses: { D2: 10 }, chr: "chr7", start: 3000, stop: 3200, samples: ["S1"], n_samples: 1, split: 5, discordant: 0, fragments: 5, reads: 5, both_flanks: false, resolved: true, orientation: "+", genes: "G2",
          breakpoint: { recipient: 3000, flank: "L", orientation: "+", donor_chrom: "D2", donor: 1, split: 5, clipped: 5, fragments: 5, reach: [80, 50], microhomology: 0 },
          joins: [{ recipient: 3000, flank: "L", orientation: "+", donor_chrom: "D2", donor: 1, split: 5, clipped: 5, fragments: 5, reach: [80, 50], microhomology: 0 }] },
      ]),
      donor: { name: "multi", length: 5000, genes: [], contigs: [
        { name: "D1", label: "OrgAlpha", kind: "foreign_euk_te", length: 2000, circular: false },
        { name: "D2", label: "OrgBeta", kind: "virus", length: 1500, circular: false },
        { name: "D3", label: "OrgGamma", kind: "virus", length: 1500, circular: false },
      ] },
      samples: [{ name: "S1", stage: "done" }],
    });
    const insA = rv.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    const teA = insA.findAll(n => n.attrs.id === "te-fp")[0]; teA.make?.();
    assert.ok(teA.findAll(n => (n.attrs.class ?? "").includes("te-lead")).length === 1, "renders .te-lead banner");
    assert.ok(teA.findAll(n => (n.attrs.class ?? "").includes("te-rows")).length === 1, "renders .te-rows table");
    const teTxt = teA.textContent.toLowerCase();
    assert.ok(teTxt.includes("unresolved") && teTxt.includes("no split read") && teTxt.includes("internal break") && teTxt.includes(">15 bp inside"), `teFold copy: ${teTxt}`);
    const xoA = insA.findAll(n => n.attrs.id === "donors-here")[0]; xoA.make?.();
    assert.ok(xoA.textContent.includes("OrgBeta") && xoA.textContent.includes("OrgGamma"), `forward orgs: ${xoA.textContent}`);
    assert.ok(xoA.findAll(n => n.tag === "a" && (n.attrs.href ?? "").startsWith("#/insertion/2")).length === 1, "forward links to #/insertion/2");
    assert.ok(insA.findAll(n => n.attrs.id === "numbers")[0].textContent.includes("Also matches"), "Numbers includes Also matches fact");
    const insB = rv.viewInsertion({ args: ["2"], query: new URLSearchParams() }).node;
    const xoB = insB.findAll(n => n.attrs.id === "donors-here")[0]; xoB.make?.();
    assert.ok(xoB.findAll(n => n.tag === "a" && (n.attrs.href ?? "").startsWith("#/insertion/1")).length === 1, `reverse links back to #/insertion/1: ${xoB.textContent}`);
  });
}

// === tiers-ui ===
{
  class TNode {
    constructor(tag, text = "") { this.tag = tag; this.text = text; this.attrs = {}; this.children = []; this.listeners = {}; this.style = {}; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...kids) { for (const k of kids) if (k != null && k !== false) this.children.push(k instanceof TNode ? k : new TNode("#text", String(k))); }
    appendChild(k) { this.append(k); return k; }
    replaceChildren(...kids) { this.children = []; this.append(...kids); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    findAll(p, o = []) { if (p(this)) o.push(this); for (const c of this.children) c.findAll(p, o); return o; }
  }
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "42-insertion", "43-samples", "45-genes", "46-donors", "47-sequence", "49-help", "90-check"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const tCtx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: TNode, requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: () => null, createElement: tag => new TNode(tag), createElementNS: (_, tag) => new TNode(tag), createTextNode: tx => new TNode("#text", tx), body: new TNode("body"), documentElement: Object.assign(new TNode("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: () => null, say() {}, checking: false };
  tCtx.globalThis = tCtx;
  vm.createContext(tCtx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__t5 = { adopt, get TRANSFERS() { return TRANSFERS; }, get V4_SCHEMA() { return V4_SCHEMA; }, get TIERS() { return TIERS; }, get MAIN() { return MAIN; }, LABELS, DEFAULT_TIERS, tierInfo, select, tidy, count, filterFrom, listHref, cautionWord, strength, tierFill, levelLegend, levelMenu, levelChips, outcomeChips, gradeChips, filterBar, evidenceBalance, verdictWhy, whyInside, viewSample, viewGene, viewDonor, rawRow, belongs };`, tCtx, { filename: "tiers-ui.js" });
  const t5 = tCtx.__t5;
  const runT5 = (name, fn) => { try { fn(); } catch (e) { failures.push(`tiers-ui (${name}): ${e.message}`); } };

  runT5("native meta.tier_schema=5 trusts tiers 1..5, keeps T5 with significant=false, and MAIN fallback never opens T5", () => {
    const mk = (id, tier, extra = {}) => ({ ...engineCall(id, { tier }), samples: ["S1"], n_samples: 1, virus: "hv", ...extra });
    t5.adopt({
      ...documentOf(t5.DEFAULT_TIERS, [
        mk(1, 1, { both_flanks: true, te_fingerprint: { family: "HIV-1", terminal: "LTR", termini_ok: true, tsd_match: true, verdict: "canonical_transposition" } }),
        mk(2, 2, { both_flanks: true }),
        mk(3, 3, { source: "assembled" }),
        mk(4, 4, { significant: false }),
        mk(5, 5, { significant: false, held: 1, flags: [flag("numt_paralog", "NUMT")] }),
      ]),
      meta: { tier_schema: 5, tiers: t5.DEFAULT_TIERS, annotated: true, finished: true },
      donor: { name: "panel", length: 10000, genes: [], contigs: [{ name: "hv", label: "HIV-1", kind: "virus", length: 9181 }] },
      samples: [{ name: "S1", stage: "done", sequenced: 1000000, tiers: { 1: 1, 5: 2 } }, { name: "S2", stage: "done", sequenced: 1000000 }],
    });
    assert.equal(t5.V4_SCHEMA, false, "native schema=5 keeps V4_SCHEMA false");
    assert.equal(t5.TIERS.length, 5);
    assert.equal(t5.TRANSFERS.find(t => t.id === 5).v.tier, 5, "Tier 5 stays Tier 5 even when significant=false");
    assert.equal(t5.cautionWord("numt_paralog"), "human mitochondrial pseudogene (NUMT)");
    same(t5.select({}).map(t => t.id).sort((a, b) => a - b), [1, 2], "default MAIN shows Tiers 1–2");

    // MAIN fallback: T3 if no T1-2; T4 if no T1-3; NEVER T5 when only T5 exists
    t5.adopt({ ...documentOf(t5.DEFAULT_TIERS, [mk(3, 3), mk(5, 5)]), meta: { tier_schema: 5, tiers: t5.DEFAULT_TIERS }, samples: [{ name: "S1", stage: "done" }] });
    same(t5.select({}).map(t => t.id), [3], "fallback opens Tier 3");
    t5.adopt({ ...documentOf(t5.DEFAULT_TIERS, [mk(4, 4), mk(5, 5)]), meta: { tier_schema: 5, tiers: t5.DEFAULT_TIERS }, samples: [{ name: "S1", stage: "done" }] });
    same(t5.select({}).map(t => t.id), [4], "fallback opens Tier 4");
    t5.adopt({ ...documentOf(t5.DEFAULT_TIERS, [mk(5, 5)]), meta: { tier_schema: 5, tiers: t5.DEFAULT_TIERS }, samples: [{ name: "S1", stage: "done" }] });
    same(t5.select({}).map(t => t.id), [], "fallback NEVER auto-opens Tier 5 Blocked");
    same(t5.select({ tier: "5" }).map(t => t.id), [5], "explicit tier=5 shows Tier 5");
    same(t5.select({ tier: "all" }).map(t => t.id), [5], "tier=all includes Tier 5");
  });

  runT5("V4_SCHEMA=6 native 2-axis adopts ev_grade, disposition, origin_tag, and defaults to Pass (all grades P1-P3)", () => {
    const mk = (id, tier, ev_grade, disposition, extra = {}) => ({ ...engineCall(id, { tier }), samples: ["S1"], n_samples: 1, virus: "hiv1", ev_grade, ev_sub: ev_grade, disposition, disp_reasons: [], origin_tag: "viral_provirus", ...extra });
    t5.adopt({
      ...documentOf(t5.DEFAULT_TIERS, [
        mk(1, 1, "P1", "pass", { ev_sub: "P1b" }),
        mk(2, 2, "P2", "pass"),
        mk(3, 3, "P3", "pass"),
        mk(4, 4, "P4", "sub_threshold", { disp_reasons: ["unproven_sparse"] }),
        mk(5, 5, "P2", "control", { disp_reasons: ["lab_vector"], origin_tag: "lab_tool", genes: "VECGENE" }),
      ]),
      meta: { tier_schema: 6, tiers: t5.DEFAULT_TIERS, annotated: true, finished: true },
      donor: { name: "screen", length: 10000, genes: [], contigs: [{ name: "hiv1", label: "HIV-1", kind: "virus", length: 9181 }] },
      samples: [{ name: "S1", stage: "done", sequenced: 1000000 }],
    });
    assert.equal(t5.V4_SCHEMA, true);
    same(t5.select({}).map(t => t.id).sort((a, b) => a - b), [1, 2, 3], "default view is Pass (all grades P1-P3)");
    same(t5.select({ disp: "pass", ev: "P1,P2" }).map(t => t.id).sort((a, b) => a - b), [1, 2], "explicit P1,P2 narrows Pass");
    same(t5.select({ disp: "control", ev: "all" }).map(t => t.id), [5], "explicit Decoy / Vector shows P2 control");
    same(t5.select({ disp: "sub_threshold,control" }).map(t => t.id).sort((a, b) => a - b), [4, 5], "multi-select Verdict combines buckets");
    assert.equal(t5.filterFrom(new URLSearchParams("tier=1,2")).disp, "");
    assert.equal(t5.filterFrom(new URLSearchParams("tier=1,2")).ev, "P1,P2");
    assert.equal(t5.filterFrom(new URLSearchParams("tier=5")).disp, "ambiguous,compartment,control,artifact");
    assert.equal(t5.rawRow(t5.TRANSFERS.find(t => t.id === 5)).disp, "control");
    // P0-1 regression: tidy({ tier: "all" }) translates inside tidy(), not only filterFrom()
    const tAll = t5.tidy({ tier: "all" });
    assert.equal(tAll.disp, "all");
    assert.equal(tAll.ev, "");
    assert.equal(t5.select({ tier: "all" }).length, 5, "select({ tier: 'all' }) returns all 5 V4 rows");
    // U2/U3/U4 regression: Verdict row (with Decoy / Vector) + Grade row (All active, no Confirmatory preset)
    const ocDef = t5.outcomeChips({});
    const oGroupDef = ocDef.findAll(n => n.attrs["aria-label"] === "Verdict")[0];
    assert.equal(oGroupDef.children[0].textContent, "Verdict", "Verdict row starts cleanly with its Verdict label");
    assert.ok(oGroupDef.textContent.includes("Decoy / Vector"), "Decoy / Vector chip present");
    same(oGroupDef.findAll(n => n.tag === "a" && n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["pass"], "default Verdict marks Pass");
    const gcDef = t5.gradeChips({});
    assert.equal(gcDef.attrs["aria-label"], "Grade", "gradeChips returns direct Grade group without preset wrapper");
    assert.equal(gcDef.children[0].textContent, "Grade", "Grade row starts cleanly with its Grade label");
    same(gcDef.findAll(n => n.tag === "a" && n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["all"], "default gradeChips marks All");
    assert.equal(gcDef.findAll(n => n.attrs["data-val"] === "conf").length, 0, "Confirmatory P1-2 preset pill removed");
    const fbDef = t5.filterBar({});
    assert.equal(fbDef.attrs.class, "filters", "filterBar uses single-column stacked .filters class");
    const fbGroups = fbDef.findAll(n => n.attrs.role === "group").map(n => n.attrs["aria-label"]);
    assert.ok(fbGroups.indexOf("Grade") === 0 && fbGroups.indexOf("Verdict") === 1, `Grade precedes Verdict in filterBar: ${fbGroups}`);
    const ocT5 = t5.outcomeChips(t5.filterFrom(new URLSearchParams("tier=5")));
    const oGroupT5 = ocT5.findAll(n => n.attrs["aria-label"] === "Verdict")[0];
    same(oGroupT5.findAll(n => n.tag === "a" && n.attrs["aria-current"] === "true").map(n => n.attrs["data-val"]), ["ambiguous", "compartment", "control", "artifact"], "tier=5 Verdict marks all 4 non-pass verdicts");
    // V4 levelMenu renders 7 distinct options (6 Verdicts + All)
    const lmV4 = t5.levelMenu({}, f => t5.listHref(f));
    const v4Opts = lmV4.findAll(n => n.tag === "option");
    assert.equal(v4Opts.length, 7, "V4 levelMenu renders 7 options (6 verdicts + All)");
    assert.equal(new Set(v4Opts.map(o => o.attrs.value ?? o.value)).size, 7, "V4 levelMenu options have 7 distinct hrefs");
    // Secondary views render non-pass calls and V4 Verdict chips
    const gNode = t5.viewGene({ args: ["VECGENE"], query: new URLSearchParams() }).node;
    assert.ok(!gNode.textContent.includes("No insertion in VECGENE"), "viewGene does not 404 on Decoy / Vector call");
    assert.ok(gNode.findAll(n => n.attrs["aria-label"] === "Verdict").length === 1, "viewGene renders V4 Verdict chips");
    const dNode = t5.viewDonor({ args: ["hiv1"], query: new URLSearchParams() }).node;
    assert.ok(dNode.findAll(n => n.attrs["aria-label"] === "Verdict").length === 1, "viewDonor renders V4 Verdict chips");
    const sNodeV4 = t5.viewSample({ args: ["S1"], query: new URLSearchParams() }).node;
    assert.ok(sNodeV4.findAll(n => n.attrs["aria-label"] === "Verdict").length === 1, "viewSample renders V4 Verdict chips");
  });

  runT5("legacy tier 1-5 fallback disabled after AUTO_TIER5 removal", () => {
    const t8 = t5.TRANSFERS.find(t => t.id === 5);
    assert.ok(t8.v.disp === "control");
  });

  runT5("levelMenu, levelChips, strength(5), levelLegend, verdictWhy, viewSample, and CSS budget", () => {
    const mk = (id, tier, extra = {}) => ({ ...engineCall(id, { tier }), samples: ["S1"], n_samples: 1, virus: "hv", ...extra });
    t5.adopt({
      ...documentOf(t5.DEFAULT_TIERS, [
        mk(1, 1, { both_flanks: true, te_fingerprint: { terminal: "LTR", termini_ok: true, tsd_match: true } }),
        mk(2, 2, { both_flanks: true }),
        mk(3, 3, { source: "assembled" }),
        mk(4, 4, { significant: false }),
        mk(5, 5, { held: 1, flags: [flag("lab_vector", "vec")] }),
      ]),
      meta: { tier_schema: 5, tiers: t5.DEFAULT_TIERS, annotated: true, finished: true },
      donor: { name: "panel", length: 10000, genes: [], contigs: [{ name: "hv", label: "HIV-1", kind: "virus", length: 9181 }] },
      samples: [{ name: "S1", stage: "done", sequenced: 1000000, tiers: { 1: 1, 5: 2 } }, { name: "S2", stage: "done", sequenced: 1000000 }],
    });
    // levelMenu exact 7 options + wide class
    const lm = t5.levelMenu({}, c => c.tier ?? "");
    assert.ok((lm.attrs.class ?? "").includes("wide"), "levelMenu uses wide class");
    const opts = lm.findAll(n => n.tag === "option").map(o => [o.attrs.value ?? o.value, o.textContent]);
    same(opts, [
      ["", "Tier 1–2 · High confidence (Complete + Strong)"],
      ["1", "Tier 1 · Complete — Both ends + TSD & outer ends, or ≥2 spanning long reads"],
      ["2", "Tier 2 · Strong — Both ends resolved, ≥5 frags (≥2 split) + ≥2 pairs, or 1-mol HiFi/duplex"],
      ["3", "Tier 3 · Moderate — ≥3 frags (≥2 split) only, ≥5 pairs only, or verified assembled"],
      ["4", "Tier 4 · Low — Clean biological call (<3 frags & <5 pairs, or within chance)"],
      ["5", "Tier 5 · Blocked — Blocked (decoy/vector, compartment/paralog, repeat/artifact, or unproven)"],
      ["all", "All tiers (Tiers 1–5)"],
    ]);
    // levelChips single row with All first (not defaulted) + 5 tiers; toggling 5th on 1,2,3,4 collapses to all; strength(5) blocked SVG icon
    const lc = t5.levelChips({});
    same(lc.findAll(n => n.tag === "a").map(a => a.attrs["data-val"]), ["all", "1", "2", "3", "4", "5"]);
    same(lc.findAll(n => n.tag === "a" && n.attrs["aria-current"] === "true").map(a => a.attrs["data-val"]), ["1", "2"]);
    const lc14 = t5.levelChips({ tier: "1,2,3,4" }), a5 = lc14.findAll(n => n.tag === "a" && n.attrs["data-val"] === "5")[0];
    assert.equal(new URLSearchParams((a5.attrs.href ?? "").split("?")[1] ?? "").get("tier"), "all", "selecting all 5 tiers collapses to all");
    const s5 = t5.strength(5);
    assert.ok(s5.findAll(n => n.tag === "circle" && n.attrs.class === "blk").length === 1 && s5.findAll(n => n.tag === "line" && n.attrs.class === "blk").length === 1, "strength(5) draws ⊘ circle + slash");
    // levelLegend & tierFill
    assert.equal(t5.tierFill(5), "var(--t5)");
    const leg = t5.levelLegend();
    same(leg.findAll(n => (n.attrs.class ?? "").startsWith("sw ")).map(n => n.attrs.class), ["sw t1", "sw t2", "sw t3", "sw t4", "sw t5"]);
    // verdictWhy & unified whyInside tfoot for all 5 tiers
    for (const id of [1, 2, 3, 4, 5]) {
      const tr = t5.TRANSFERS.find(x => x.id === id), whyTx = t5.verdictWhy(tr), tbl = t5.whyInside(tr);
      assert.ok(whyTx.length > 10, `verdictWhy(${id}) non-empty`);
      assert.equal(tbl.findAll(n => n.tag === "table" && (n.attrs.class ?? "").includes("ev-bal")).length, 1, `whyInside(${id}) renders 1 table.ev-bal`);
      const tf = tbl.findAll(n => n.tag === "tfoot")[0];
      assert.ok(tf && tf.textContent.includes(t5.tierInfo(tr.v.tier).label) && tf.textContent.includes(whyTx), `whyInside(${id}) tfoot matches tier label & verdictWhy`);
    }
    assert.ok(t5.verdictWhy(t5.TRANSFERS.find(x => x.id === 5)).includes("Decoy / Vector"));
    // 43-samples.js renders Tier 5 count on viewSample
    const sNode = t5.viewSample({ args: ["S1"], query: new URLSearchParams() }).node;
    assert.ok(sNode.textContent.includes("Tier 5 · Blocked"), "viewSample includes Tier 5 count");
    // CSS /* === tiers-ui === */ block <= 600 B and defines --t5, .blk, .sw.t5
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    const tStart = css.indexOf("/* === tiers-ui === */");
    const tEnd = css.indexOf("/* ===", tStart + 1);
    const blk = tStart < 0 ? "" : (tEnd > 0 ? css.slice(tStart, tEnd) : css.slice(tStart));
    assert.ok(blk.length > 0 && blk.length <= 600, `tiers-ui CSS block size ${blk.length} > 600 B`);
    assert.ok(css.includes("--t5:") && blk.includes(".strength .blk") && blk.includes(".legend .sw.t5"), "tiers-ui CSS defines --t5, .blk, .sw.t5");
  });
}

// === ageing-ui ===
{
  class N {
    constructor(t, tx = "") { this.tag = t; this.text = tx; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 960; this.dataset = {}; this.open = false; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...xs) { for (const x of xs) if (x != null && x !== false) this.children.push(x instanceof N ? x : new N("#text", String(x))); }
    appendChild(x) { this.append(x); return x; }
    replaceChildren(...xs) { this.children = []; this.append(...xs); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    findAll(fn, out = []) { if (fn(this)) out.push(this); for (const c of this.children) c.findAll(fn, out); return out; }
    scrollIntoView() { this.scrolled = true; }
  }
  const src41 = readFileSync(join(root, "wallaby/site/js/41-ageing.js"), "utf8");
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "41-ageing", "49-help"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const byId = new Map();
  let lsTouched = false;
  const ctx = {
    console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: N,
    requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: id => byId.get(id) ?? null, createElement: t => new N(t), createElementNS: (_, t) => new N(t), createTextNode: tx => new N("#text", tx), body: new N("body"), documentElement: Object.assign(new N("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1,
    localStorage: { getItem: () => { lsTouched = true; return null; }, setItem: () => { lsTouched = true; } },
    location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: id => byId.get(id) ?? null, say() {}, checking: false,
  };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__ag = { adopt, viewAgeing, drawOverviewAge, viewHelp, ageNorm, ageRulerSvg, redrawAll, clearDraws() { drawers.clear(); } };`, ctx, { filename: "ageing-ui.js" });
  const agVm = ctx.__ag;
  const runAg = (name, fn) => { try { fn(); } catch (e) { failures.push(`ageing-ui · ${name}: ${e.message}`); } };
  const mount = node => { byId.clear(); for (const n of node.findAll(() => true)) { n.isConnected = true; if (n.attrs.id) byId.set(n.attrs.id, n); } agVm.redrawAll(); return node; };

  const contigs = [
    { name: "v1", label: "HIV-1", kind: "virus", length: 9181 },
    { name: "fe1", label: "Mariner", kind: "foreign_euk_te", length: 1200 },
    { name: "bm1", label: "IS1", kind: "bacterial_mge", length: 800 },
    { name: "nc1", label: "Archaea", kind: "negative_control", length: 1000 },
  ];
  const v2Gathering = {
    schema_version: 2,
    verdict: {
      status: "gathering_power", qa_status: "gathering_power", qb_status: "gathering_power",
      qa_headline: "Still gathering single-cell power (1.7 of 600 age-70 cells)",
      qb_headline: "Not yet powered to rule out ageing driver (0.10/cell)",
      causal_boundary: "DNA sequencing bounds surviving cells; cannot exclude ~100% instant cell lysis prior to sampling.",
      survivorship_caveat: "Clonal colonies cover dividing cells; HiFi covers non-dividing/senescent cells.",
    },
    calibration: { passed: true, viral_pos_ctrl_ok: true, germline_mei_recall: null, germline_mei_pass: false, mei_scope: "longread_pending", neg_ctrl_raw_k: 0, neg_ctrl_floor_ok: true },
    kpis: {
      n_eff_70: 1.7, n_eff_70_target: 600, n_eff_70_clonal: 1.7, n_eff_70_hifi: 0, n_eff_70_direct_lr: 0,
      n_eff_60plus: 0.85, foreign_k: 0, foreign_k_60plus: 0, neg_ctrl_k: 0, neg_ctrl_raw_k: 0,
      n_samples_aged: 1, n_studies_paired: 0, slope_per_10y: null, score_stat: null, score_p: null, mh_rr: null, mh_p: null,
      ub95_70: 1.762, ub95_70_lethal_adj: 2.073, ub95_70_lethal_50: 3.524, ub95_70_clonal_adj: 2.073, ub95_70_direct_lr_adj: null,
      ub95_60plus: 3.525, ub95_60plus_lethal_adj: 4.147, ub95_60plus_lethal_50: 7.05,
    },
    funnel: [7755, 47, 11, 1, 0],
    bulk_lane: { n_samples_aged: 44, n_studies: 5, foreign_k_tier12: 3, vaf_available: false, hits: [{ id: 101, virus: "fe1", tier: 1, chr: "chr7", pos: 123456, genes: "EGFR", samples: ["B1"], ages: [72], vaf: null }] },
    study_coverage: [
      { study: "PRJNA1206464", label: "PRJNA1206464 · liver (Clonal)", tissue: "liver", modality: "clonal", role: "trend_eligible", n_donors: 6, n_donors_done: 1, n_done: 1, n_plan: 160, age_min: 19, age_max: 77, done_ages: [66], n_eff_70: 1.7, confounds: ["low_donor_n", "sequencer_by_donor"] },
      { study: "PRJNA999", label: "PRJNA999 · blood (Bulk)", tissue: "blood", modality: "bulk", role: "bulk_clonal_lane", n_donors: 40, n_donors_done: 20, n_done: 20, n_plan: 40, age_min: 22, age_max: 88, done_ages: [25, 72], n_eff_70: 0, confounds: [] },
    ],
    slices: {
      all: {},
      "mod:clonal": { verdict: { status: "gathering_power", qa_status: "gathering_power", qb_status: "gathering_power", qa_headline: "Clonal slice: 1.7 cells", qb_headline: "Clonal testing" }, kpis: { n_eff_70: 1.7, n_eff_70_target: 600, n_eff_70_clonal: 1.7, n_eff_70_hifi: 0, n_eff_60plus: 0.85, foreign_k: 0, ub95_70_lethal_adj: 2.073, ub95_70_lethal_50: 3.524, ub95_60plus_lethal_adj: 4.147 } },
      "mod:ont": { verdict: { status: "gathering_power", qa_status: "gathering_power", qb_status: "gathering_power", qa_headline: "ONT: 0 single-mol credit until duplex", qb_headline: "ONT uncalibrated" }, kpis: { n_eff_70: 0, n_eff_70_target: 600, n_eff_70_clonal: 0, n_eff_70_hifi: 0, n_eff_60plus: 0, foreign_k: 0, ub95_70_lethal_adj: null } },
    },
    paired_strata: [],
    upper_bound_only_strata: [],
    power_curve: { thresh_driver: 0.1, thresh_minor: 0.01, target: { n_eff_70: 600, ub95_70: 0.00499, ub95_70_lethal_adj: 0.00587, ub95_70_lethal_50: 0.00999 }, points: [{ n_eff_70: 1, ub95_70_lethal_adj: 3.524, ub95_70_lethal_50: 5.991 }, { n_eff_70: 600, ub95_70_lethal_adj: 0.00587, ub95_70_lethal_50: 0.00999 }], by_modality: [{ mod: "clonal", samples: 1, n_eff_70: 1.7 }, { mod: "hifi", samples: 0, n_eff_70: 0 }] },
    locus_selection: { powered: false, min_hits_required: 30, n_hits: 0, ch_drivers_excluded: { count: 0 }, bins: [] },
    mechanism_matrix: { rows: ["canonical_te", "break_capture", "chimera_artifact", "human_paralog", "unresolved"], cols: ["foreign_euk_te", "bacterial_mge", "virus", "negative_control"], all: [[0,0,5,0],[1,0,0,0],[0,2,0,0],[0,0,0,0],[0,0,0,0]], young: [[0,0,2,0],[0,0,0,0],[0,1,0,0],[0,0,0,0],[0,0,0,0]], old: [[0,0,3,0],[1,0,0,0],[0,1,0,0],[0,0,0,0],[0,0,0,0]] },
  };
  v2Gathering.slices.all = { verdict: v2Gathering.verdict, kpis: v2Gathering.kpis };

  runAg("schema v2 full visual-first 4-section layout, zero localStorage, Roadmap, Funnel, Swimlane, Ruler, Bulk lane, Audit", () => {
    assert.ok(!/\blocalStorage\b/.test(src41.replace(/\/\/.*$/gm, "")), "41-ageing.js must never touch localStorage");
    lsTouched = false;
    agVm.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(101, { tier: 1 }), virus: "fe1", samples: ["B1"], n_samples: 1 }, { ...engineCall(102, { tier: 1 }), virus: "v1", samples: ["V1"], n_samples: 1 }]),
      donor: { name: "screen_v5", length: 16000, genes: [], contigs },
      samples: [
        { name: "C1", stage: "done", modality: "clonal", sample_group: "primary_liver", donor_age_years: 66 },
        { name: "W1", stage: "queued", modality: "clonal", sample_group: "primary_liver", donor_age_years: 50, wga: true },
        { name: "H1", stage: "queued", modality: "hifi", sample_group: "primary_blood", donor_age_years: 70 },
        { name: "O1", stage: "queued", modality: "ont", sample_group: "primary_brain", donor_age_years: 75 },
        { name: "B1", stage: "done", modality: "bulk", sample_group: "primary_blood", donor_age_years: 72 },
      ],
      ageing: v2Gathering,
    });
    const node = mount(agVm.viewAgeing({ query: new URLSearchParams() }).node);
    assert.equal(lsTouched, false, "viewAgeing must not read or write localStorage");
    const txt = node.textContent;

    // Top strip: single-cell modality selector (excludes Bulk) + Why no Bulk?
    const modGroup = node.findAll(n => n.attrs["aria-label"] === "Single-cell modality")[0];
    const modLabels = modGroup.findAll(n => n.tag === "a").map(a => a.textContent);
    assert.deepEqual(modLabels, ["All single-cell", "Clonal", "HiFi", "ONT"]);
    assert.ok(modGroup.textContent.includes("? Why no Bulk?"), "inline Why no Bulk? visual present");

    // 4-node clickable Roadmap SVG
    const rNodes = node.findAll(n => n.attrs.class === "ag-rn");
    assert.equal(rNodes.length, 4, "4 Roadmap nodes");
    assert.deepEqual(rNodes.map(g => g.attrs["data-target"]), ["ageing-cal", "ageing-qa", "ageing-qb", "ageing-audit"]);
    assert.ok(txt.includes("Verify our detectors before trusting a zero → measure if insertions rise with age → test if that load could plausibly speed up ageing"));
    const auditFold = byId.get("ageing-audit-fold");
    assert.equal(auditFold.open, false, "Sec 4 audit fold collapsed by default");
    rNodes[3].listeners.click?.[0]?.() ?? rNodes[3].attrs.onclick?.();
    assert.equal(auditFold.open, true, "clicking Roadmap node 4 opens Sec 4 fold");

    // Dual-question hero: NO redundant SVG inside hero, shows both Age-70 & Age 60+ and 0.10/0.01 + causal_boundary
    const hero = node.findAll(n => n.attrs.class === "ag-dual")[0];
    assert.equal(hero.findAll(n => n.tag === "svg").length, 0, "no redundant SVG gauge inside hero");
    assert.ok(hero.textContent.includes("Question A") && hero.textContent.includes("Question B") && hero.textContent.includes("Age-70 ceiling (15%)") && hero.textContent.includes("Age 60+ ceiling") && hero.textContent.includes("0.10/cell · Cell-autonomous driver") && hero.textContent.includes("0.01/cell · Paracrine/SASP co-factor") && hero.textContent.includes("instant cell lysis"));

    // Section 1: 3 traffic-light gauges + 5-stage clickable funnel SVG + 4 modality cards
    assert.ok(txt.includes("Scoped to long reads (pending)") && txt.includes("0 raw Tier 1–2 alarms") && txt.includes("Tier 1 · Complete + Tier 2 · Strong"));
    const funnelEl = byId.get("ageing-funnel");
    assert.equal(funnelEl.findAll(n => n.tag === "a").length, 5, "5 clickable funnel bars");
    assert.ok(funnelEl.textContent.includes("7,755") && funnelEl.textContent.includes("47") && funnelEl.textContent.includes("0 (k)"));
    assert.ok(txt.includes("~0.85 cells") && txt.includes("1 WGA excl.") && txt.includes("~6.6 eff. cells") && txt.includes("0 single-mol") && !txt.includes("0 single-mol*") && txt.includes("0 single-cell"));

    // Section 2: Swimlane SVG with 6 donors + confounds, Age-70 & Age 60+ power curve, 15%/50% toggle, Q-A 7-method scorecard
    const swim = byId.get("ageing-swimlane");
    assert.ok(swim.textContent.includes("PRJNA1206464 · liver") && swim.textContent.includes("6 donors") && swim.textContent.includes("low donor n") && swim.textContent.includes("Age 60+"));
    assert.ok(txt.includes("Parametric sensitivity check: ×1.18 (15% loss) vs ×2.0 (50% strict stress test)"));
    for (const m of ["A1", "A2", "A3", "A4", "A5", "A6", "A7"]) assert.ok(txt.includes(m), `Q-A scorecard includes ${m}`);

    // Section 3: Sufficiency ruler SVG + Selection Paradox 3-bar key + GENCODE v50 / gnomAD v4.1 + Bulk lane + Q-B 6-method scorecard
    const ruler = byId.get("ageing-ruler");
    assert.equal(ruler.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("ag-ruler")).length, 1, "sufficiency ruler SVG rendered");
    assert.ok(ruler.textContent.includes("~2,000 SNVs") && ruler.textContent.includes("~200 Indels") && ruler.textContent.includes("~1.5 SVs") && ruler.textContent.includes("~0.20 Human L1") && ruler.textContent.includes("0.10 · Cell-autonomous driver") && ruler.textContent.includes("0.01 · Paracrine/SASP"));
    assert.ok(txt.includes("OR < 1 · Toxic / cell-killing") && txt.includes("OR ≈ 1 · Harmless passenger") && txt.includes("CH drivers · Quarantined") && txt.includes("GENCODE v50 + gnomAD v4.1") && txt.includes("3,140 constrained genes"));
    const bulkEl = byId.get("ageing-bulk");
    assert.ok(bulkEl.textContent.includes("44 aged bulk") && bulkEl.textContent.includes("3 de novo Tier 1–2 clonal hits") && bulkEl.textContent.includes("<8× ref depth") && bulkEl.textContent.includes("EGFR"));
    for (const m of ["B1", "B2", "B3", "B4", "B5", "B6"]) assert.ok(txt.includes(m), `Q-B scorecard includes ${m}`);
    assert.ok(txt.includes("ENA FASTQ-only cohort lacks DNAm/clinical clocks") && !txt.includes("Infeasible: ENA"));

    // Section 4: warning banner + real biological donor counts in audit table
    assert.ok(txt.includes("Descriptive raw counts across all tiers (Tiers 1–5) — never infer age trends from pooled counts."));
    assert.ok(txt.includes("6 (1 done)") && txt.includes("1/160"));

    // Modality slice switching & invalid mod=bulk fallback + 50% stress toggle
    const modBulk = mount(agVm.viewAgeing({ query: new URLSearchParams("mod=bulk&plethal=50") }).node);
    assert.ok(modBulk.textContent.includes("Age-70 ceiling (50%)") && modBulk.textContent.includes("3.52/cell"), "mod=bulk falls back to all and plethal=50 updates ceiling");
    const modOnt = mount(agVm.viewAgeing({ query: new URLSearchParams("mod=ont") }).node);
    assert.ok(modOnt.textContent.includes("ONT: 0 single-mol credit until duplex") && modOnt.textContent.includes("Calibration pending"), "ONT slice shows uncalibrated pending");

    // drawOverviewAge v2 preview + empty ageing fallback
    const ov = new N("div");
    agVm.drawOverviewAge(ov);
    assert.ok(ov.textContent.includes("Q-A: Gathering power") && ov.textContent.includes("Q-B: Gathering power") && ov.textContent.includes("Open Ageing tab") && ov.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("age-ov-svg")).length === 1);
  });

  runAg("schema v2 rising + powered B2 (within_exon + young_vs_old_shift) + A4 RR badge + neg_ctrl alarm", () => {
    const v2Pow = structuredClone(v2Gathering);
    v2Pow.verdict = { ...v2Pow.verdict, status: "supported", qa_status: "rising", qb_status: "plausible_test_selection", qa_headline: "Foreign insertions rise with age (+0.04/10yr)", qb_headline: "Load exceeds 0.10/cell — test selection" };
    v2Pow.calibration = { passed: true, viral_pos_ctrl_ok: true, germline_mei_recall: 0.91, germline_mei_pass: true, mei_scope: "longread", neg_ctrl_raw_k: 2, neg_ctrl_floor_ok: false };
    v2Pow.kpis = { ...v2Pow.kpis, n_eff_70: 320, n_eff_60plus: 140, foreign_k: 34, neg_ctrl_raw_k: 2, n_studies_paired: 2, slope_per_10y: 0.04, score_stat: 4.12, score_p: 0.0002, mh_rr: 3.4, mh_p: 0.004, ub95_70_lethal_adj: 0.14 };
    v2Pow.slices.all = { verdict: v2Pow.verdict, kpis: v2Pow.kpis };
    v2Pow.paired_strata = [{ study: "PRJNA1206464", study_label: "PRJNA1206464 · liver (Clonal)", modality: "clonal", n_samples: 80, n_donors: 6, n_eff_70: 120, foreign: { slope_per_10y: 0.04, ci95: [0.01, 0.07], p: 0.002 }, confounds: ["low_donor_n"] }];
    v2Pow.locus_selection = {
      powered: true, min_hits_required: 30, n_hits: 34, ch_drivers_excluded: { count: 2 },
      within_exon: { essential_obs: 1, total_exon_obs: 18, expected_essential_frac: 0.1451, or_essential_vs_nonessential: 0.35, p_value: 0.042 },
      young_vs_old_shift: { young_essential: 3, young_total: 12, old_essential: 1, old_total: 22, or_old_vs_young: 0.14, p_value: 0.031 },
      bins: [{ label: "Constrained exons (LOEUF ≤ 0.35)", genome_frac: 0.00855, obs: 1, exp: 0.3, rr_foreign: 0.35, rr_endog_te: 0.88, p_adj: 0.04 }],
    };
    agVm.adopt({ ...documentOf(NEW_LEGEND, []), donor: { name: "screen_v5", length: 16000, genes: [], contigs }, samples: [], ageing: v2Pow });
    const node = mount(agVm.viewAgeing({ query: new URLSearchParams() }).node);
    const txt = node.textContent;
    assert.ok(txt.includes("Rising with age") && txt.includes("Plausible — test selection") && txt.includes("2 alarms") && txt.includes("Young vs Old RR = 3.4") && txt.includes("OR=0.35") && txt.includes("OR=0.14") && txt.includes("Powered (34)"), "renders rising verdict, neg_ctrl alarm, A4 RR badge, and powered B2 metrics");
    assert.equal(node.findAll(n => n.attrs.id === "ageing-strata").length, 1, "renders paired strata forest plot");
  });
}

// === reads-legend ===
{
  class N {
    constructor(t, tx = "") { this.tag = t; this.text = tx; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...xs) { for (const x of xs) if (x != null && x !== false) this.children.push(x instanceof N ? x : new N("#text", String(x))); }
    prepend(...xs) { const a = []; for (const x of xs) if (x != null && x !== false) a.push(x instanceof N ? x : new N("#text", String(x))); this.children.unshift(...a); }
    appendChild(x) { this.append(x); return x; }
    insertBefore(x, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, x); else this.children.unshift(x); return x; }
    get firstChild() { return this.children[0] ?? null; }
    replaceChildren(...xs) { this.children = []; this.append(...xs); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    findAll(fn, out = []) { if (fn(this)) out.push(this); for (const c of this.children) c.findAll(fn, out); return out; }
  }
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "41-ageing", "42-insertion"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const ctx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: N, innerWidth: 1200, innerHeight: 800, requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: () => null, createElement: t => new N(t), createElementNS: (_, t) => new N(t), createTextNode: tx => new N("#text", tx), body: new N("body"), documentElement: Object.assign(new N("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: () => null, say() {}, checking: false };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__rl = { adopt, get TRANSFERS() { return TRANSFERS; }, readsBlock, readsOf, redrawAll, clearDraws() { drawers.clear(); } };`, ctx, { filename: "reads-legend.js" });
  const rl = ctx.__rl;
  const readTip = el => {
    const tipEl = new N("div");
    tipEl.offsetWidth = 100; tipEl.offsetHeight = 40;
    const prevGet = ctx.document.getElementById;
    ctx.document.getElementById = id => (id === "tip" ? tipEl : prevGet(id));
    try {
      for (const fn of el?.listeners?.pointermove ?? []) fn({ clientX: 20, clientY: 20 });
      return tipEl.textContent;
    } finally { ctx.document.getElementById = prevGet; }
  };
  const runRl = (name, fn) => { try { fn(); } catch (e) { failures.push(`reads-legend ${name}: ${e.message}`); } };
  const jL = { recipient: 5050, flank: "L", orientation: "+", donor_chrom: "D1", donor: 101, split: 4, clipped: 4, fragments: 4, reach: [70, 70], microhomology: 0 };
  const contigs = [
    { name: "D1", label: "EnSpm (Halyo)", kind: "foreign_euk_te", length: 4000, circular: false },
    { name: "D2", label: "OtherTE", kind: "foreign_euk_te", length: 2000, circular: false },
  ];
  const recip = { name: "hg38", chromosomes: [["chr5", 181538259]] };
  const renderLegend = (id, view, opts = {}) => {
    rl.clearDraws();
    const tr = rl.TRANSFERS.find(x => x.id === id);
    const rb = rl.readsBlock(rl.readsOf(tr, "S1"), { view, at: () => "#/", href: () => "#/", key: `rl-${id}-${view}-${opts.weak ?? ""}`, title: "Reads", genes: [], ...opts });
    rb.isConnected = true; rl.redrawAll(); rb.isConnected = false;
    return rb.findAll(n => n.tag === "ul" && (n.attrs.class ?? "").includes("legend"))[0];
  };
  const clsHas = (el, c) => (el.attrs.class ?? "").split(/\s+/).includes(c);

  rl.adopt({
    ...documentOf(NEW_LEGEND, [
      // 1: Host chimeric overhang + unmapped clip + paired mates + 0 hybrid
      { ...engineCall(1, { tier: 2 }), virus: "D1", chr: "chr5", start: 4800, stop: 5200, samples: ["S1"], n_samples: 1, split: 3, discordant: 0, fragments: 3, reads: 5, both_flanks: false, resolved: true, orientation: "+", breakpoint: jL, joins: [jL], loci: ["S1:1"] },
      // 2: Same + hybrid pair + weak donor-clip read
      { ...engineCall(2, { tier: 1 }), virus: "D1", chr: "chr5", start: 4800, stop: 5200, samples: ["S1"], n_samples: 1, split: 3, discordant: 1, fragments: 4, reads: 6, both_flanks: false, resolved: true, orientation: "+", breakpoint: jL, joins: [jL], loci: ["S1:2"] },
      // 3: Clean Across join (no clips, no far human)
      { ...engineCall(3, { tier: 2 }), virus: "D1", chr: "chr5", start: 4800, stop: 5200, samples: ["S1"], n_samples: 1, split: 0, discordant: 1, fragments: 1, reads: 2, both_flanks: false, resolved: true, orientation: "+", breakpoint: jL, joins: [jL], loci: ["S1:3"] },
      // 4: Across join with unmapped clip + far human mate (> REACH)
      { ...engineCall(4, { tier: 2 }), virus: "D1", chr: "chr5", start: 3000, stop: 5200, samples: ["S1"], n_samples: 1, split: 2, discordant: 0, fragments: 2, reads: 3, both_flanks: false, resolved: true, orientation: "+", breakpoint: jL, joins: [jL], loci: ["S1:4"] },
      // 5: Counts-only sketch with hybrid = 0
      { ...engineCall(5, { tier: 3 }), virus: "D1", chr: "chr5", start: 4900, stop: 5100, samples: ["S1"], n_samples: 1, split: 4, discordant: 0, fragments: 4, reads: 4, both_flanks: false, resolved: true, orientation: "+", breakpoint: jL, joins: [jL], loci: ["S1:5"] },
      // 6: Counts-only sketch with hybrid = 2
      { ...engineCall(6, { tier: 3 }), virus: "D1", chr: "chr5", start: 4900, stop: 5100, samples: ["S1"], n_samples: 1, split: 4, discordant: 2, fragments: 6, reads: 8, both_flanks: false, resolved: true, orientation: "+", breakpoint: jL, joins: [jL], loci: ["S1:6"] },
    ]),
    donor: { name: "screen_v5", length: 6000, genes: [], contigs }, recipient: recip, samples: [{ name: "S1", stage: "done", alone: 40 }],
    loci: [
      { key: "S1:1", id: 1, sample: "S1", chr: "chr5", start: 4800, stop: 5200, pairs: 3, fragments: 3, split: 2, discordant: 0, shared: 0, breakpoints: [jL], detail: [
        [0, "c1", [[4980, 5050, 0, 70, "+"]], [[101, 170, 70, 0, "+", "D1"]], 3],
        [1, "m1", [[4850, 4920, 25, 0, "+"], [5100, 5170, 0, 0, "-"]], [], 3],
      ] },
      { key: "S1:2", id: 2, sample: "S1", chr: "chr5", start: 4800, stop: 5200, pairs: 4, fragments: 4, split: 2, discordant: 1, shared: 0, breakpoints: [jL], detail: [
        [0, "c1", [[4980, 5050, 0, 70, "+"]], [[101, 170, 70, 0, "+", "D1"]], 3],
        [0, "h1", [[4860, 4940, 0, 0, "+"]], [[250, 330, 0, 0, "+", "D1"]], 3],
        [0, "w1", [[4990, 5050, 0, 20, "+"]], [[101, 120, 60, 0, "+", "D1"]], 1],
      ] },
      { key: "S1:3", id: 3, sample: "S1", chr: "chr5", start: 4800, stop: 5200, pairs: 1, fragments: 1, split: 0, discordant: 1, shared: 0, breakpoints: [jL], detail: [
        [0, "h1", [[4980, 5050, 0, 0, "+"]], [[250, 320, 0, 0, "+", "D1"]], 3],
      ] },
      { key: "S1:4", id: 4, sample: "S1", chr: "chr5", start: 3000, stop: 5200, pairs: 2, fragments: 2, split: 1, discordant: 0, shared: 0, breakpoints: [jL], detail: [
        [0, "c1", [[4980, 5050, 0, 70, "+"]], [[101, 170, 70, 0, "+", "D1"]], 3],
        [0, "f1", [[3020, 3100, 20, 0, "+"]], [[101, 180, 0, 0, "+", "D1"]], 3],
      ] },
      { key: "S1:5", id: 5, sample: "S1", chr: "chr5", start: 4900, stop: 5100, pairs: 4, fragments: 4, split: 4, discordant: 0, shared: 0, breakpoints: [jL], detail: [] },
      { key: "S1:6", id: 6, sample: "S1", chr: "chr5", start: 4900, stop: 5100, pairs: 6, fragments: 6, split: 4, discordant: 2, shared: 0, breakpoints: [jL], detail: [] },
    ],
  });

  runRl("Host view shows donor overhang, unmapped overhang, pair link, join, human only (no thick donor or mate diamond)", () => {
    const leg = renderLegend(1, "human");
    assert.ok(leg, "legend rendered");
    const keys = leg.findAll(n => n.tag === "svg" && clsHas(n, "key"));
    assert.equal(keys.length, 1, `expected only 1 thick genome swatch in Host view, got ${keys.length}`);
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "cut-donor")).length === 1, "shows .k.cut-donor");
    const ovLi = leg.children.find(li => li.textContent.includes("overhang on EnSpm (Halyo)"));
    assert.ok(ovLi && /Split-read clip extending onto/.test(readTip(ovLi.findAll(n => clsHas(n, "tipq"))[0])), `overhang tooltip: ${ovLi?.textContent}`);
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "cut-rest")).length === 1 && leg.textContent.includes("unmapped clip"), "shows .k.cut-rest unmapped clip");
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "mates")).length === 1 && leg.textContent.includes("pair link"), "shows pair link");
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "join")).length === 1 && leg.textContent.includes("join"), "shows join");
    assert.equal(leg.findAll(n => n.tag === "i" && clsHas(n, "mate")).length, 0, "omits mate diamond when 0 hybrid pairs");
    assert.equal(leg.children.filter(li => li.findAll(n => n.tag === "svg" && clsHas(n, "key")).length && li.textContent.includes("EnSpm")).length, 0, "omits thick donor swatch");
  });

  runRl("Host view shows orange mate diamond when hybrid pair is present", () => {
    const leg = renderLegend(2, "human");
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "mate") && clsHas(n, "donor")).length === 1 && leg.textContent.includes("mate on EnSpm (Halyo)"), `mate diamond missing: ${leg?.textContent}`);
  });

  runRl("Donor view shows human overhang, donor weak swatch, donor thick bar only", () => {
    const leg = renderLegend(2, "donor", { weak: "show" });
    const keys = leg.findAll(n => n.tag === "svg" && clsHas(n, "key"));
    assert.equal(keys.length, 1, `expected only 1 thick genome swatch in Donor view, got ${keys.length}`);
    assert.equal(leg.children.filter(li => li.findAll(n => n.tag === "svg" && clsHas(n, "key")).length && li.textContent.includes("human")).length, 0, "omits thick human swatch");
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "cut-human")).length === 1 && leg.textContent.includes("overhang on human"), "shows .k.cut-human");
    assert.ok(leg.findAll(n => n.tag === "i" && clsHas(n, "unsure") && clsHas(n, "donor")).length === 1, "shows orange weak swatch .k.unsure.donor");
  });

  runRl("Across join shows both genomes, unmapped overhang only with clips, and .k.far.human for off-scale human", () => {
    const clean = renderLegend(3, "");
    assert.equal(clean.findAll(n => n.tag === "svg" && clsHas(n, "key")).length, 2, "shows both genome swatches");
    assert.ok(!clean.textContent.includes("unmapped clip"), "omits unmapped clip when no clips");
    assert.equal(clean.findAll(n => n.tag === "i" && clsHas(n, "far")).length, 0, "no far swatch on clean locus");
    const far = renderLegend(4, "", { weak: "show" });
    assert.ok(far.findAll(n => n.tag === "i" && clsHas(n, "rest")).length === 1 && far.textContent.includes("unmapped clip"), "shows .k.rest unmapped clip when clips exist");
    assert.ok(far.findAll(n => n.tag === "i" && clsHas(n, "far") && clsHas(n, "human")).length === 1, "shows .k.far.human for off-scale human match");
  });

  runRl("Sketch view shows pair link and hybrid hollow swatch only when hybrid > 0", () => {
    const s0 = renderLegend(5, "");
    assert.ok(!s0.textContent.includes("pair link") && !s0.textContent.includes("hybrid (counts only)"), `sketch hybrid=0: ${s0?.textContent}`);
    const s2 = renderLegend(6, "");
    assert.ok(s2.textContent.includes("pair link") && s2.textContent.includes("hybrid (counts only)") && s2.findAll(n => n.tag === "i" && clsHas(n, "far")).length === 1, `sketch hybrid=2: ${s2?.textContent}`);
  });
}

// === reads-below ===
{
  class N {
    constructor(t, tx = "") { this.tag = t; this.tagName = t.toUpperCase(); this.text = tx; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...xs) { for (const x of xs) { const c = x instanceof N ? x : new N("#text", String(x)); c.parent = this; this.children.push(c); } }
    prepend(...xs) { const a = []; for (const x of xs) if (x != null && x !== false) { const c = x instanceof N ? x : new N("#text", String(x)); c.parent = this; a.push(c); } this.children.unshift(...a); }
    appendChild(x) { this.append(x); return x; }
    insertBefore(x, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, x); else this.children.unshift(x); x.parent = this; return x; }
    get firstChild() { return this.children[0] ?? null; }
    replaceChildren(...xs) { this.children = []; this.append(...xs); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    closest(sel) { let p = this; while (p) { if (p.tag === sel.toLowerCase()) return p; p = p.parent; } return null; }
    querySelector(sel) { const tags = sel.split(",").map(s => s.trim().toLowerCase()); return this.findAll(n => tags.includes(n.tag))[0] ?? null; }
    scrollIntoView() { this._scrolled = true; }
    focus() { this._focused = true; }
    findAll(fn, out = []) { if (fn(this)) out.push(this); for (const c of this.children) c.findAll(fn, out); return out; }
  }
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "41-ageing", "42-insertion"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const byIdMap = new Map();
  const ctx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: N, innerWidth: 1200, innerHeight: 800, requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: id => byIdMap.get(id) ?? null, createElement: t => new N(t), createElementNS: (_, t) => new N(t), createTextNode: tx => new N("#text", tx), body: new N("body"), documentElement: Object.assign(new N("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: id => byIdMap.get(id) ?? null, say() {}, checking: false };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__rb = { adopt, viewInsertion, viewPlace, showFold, redrawAll, clearDraws() { drawers.clear(); }, geneStrip };`, ctx, { filename: "reads-below.js" });
  const rb = ctx.__rb, runRb = (name, fn) => { try { fn(); } catch (e) { failures.push(`reads-below ${name}: ${e.message}`); } };
  const readTip = el => {
    const tipEl = new N("div"); tipEl.offsetWidth = 100; tipEl.offsetHeight = 40;
    byIdMap.set("tip", tipEl);
    try { for (const fn of el?.listeners?.pointermove ?? []) fn({ clientX: 20, clientY: 20 }); return tipEl.textContent; }
    finally { byIdMap.delete("tip"); }
  };
  const contigs = [
    { name: "PB1", label: "piggyBac", kind: "foreign_euk_te", length: 2472, circular: false, genes: [] },
    { name: "EN1", label: "EnSpm", kind: "foreign_euk_te", length: 4000, circular: false, genes: [] },
    { name: "ADV5", label: "HAdV-5", kind: "virus", length: 35938, circular: false, genes: [{ name: "E1A", start: 560, end: 1545 }] },
    { name: "REV1", label: "RevDonor", kind: "virus", length: 3000, circular: false, genes: [] },
    { name: "PF1", label: "pFosill-4", kind: "vector", length: 2000, circular: false, genes: [] },
    { name: "PF2", label: "pFosill-4", kind: "vector", length: 2100, circular: false, genes: [] },
  ];
  const jPbL = { recipient: 10000, flank: "L", orientation: "+", donor_chrom: "PB1", donor: 1, split: 16, clipped: 16, fragments: 16, reach: [120, 110], microhomology: 0 };
  const jPbR = { recipient: 9997, flank: "R", orientation: "+", donor_chrom: "PB1", donor: 2472, split: 12, clipped: 10, fragments: 14, reach: [115, 105], microhomology: -2 };
  const jEnClip = { recipient: 20000, flank: "R", orientation: "-", donor_chrom: "EN1", donor: 900, split: 0, clipped: 8, fragments: 8, reach: [90, 28], microhomology: 3 };
  const jEnExtra = { recipient: 20120, flank: "L", orientation: "-", donor_chrom: "EN1", donor: 950, split: 2, clipped: 2, fragments: 2, reach: [60, 40], microhomology: 0 };
  const jAdv = { recipient: 50000, flank: "L", orientation: "+", donor_chrom: "ADV5", donor: 500, split: 10, clipped: 9, fragments: 12, reach: [100, 95], microhomology: 0 };
  const jRev = { recipient: 80000, flank: "L", orientation: "+", donor_chrom: "REV1", donor: 10, split: 5, clipped: 5, fragments: 5, reach: [80, 75], microhomology: 0 };

  rb.adopt({
    ...documentOf(NEW_LEGEND, [
      // #1: Tier 1 canonical piggyBac (bare non-circular TE, 1 sample, gene_models, outside human TE)
      { ...engineCall(1, { tier: 1 }), virus: "PB1", viruses: { PB1: 30 }, chr: "chr1", start: 9800, stop: 10200, samples: ["S1"], n_samples: 1, split: 28, discordant: 9, fragments: 37, reads: 64, both_flanks: true, resolved: true, orientation: "+", genes: "GENE_A", where: "intron", outside_known_human_te: true,
        gene_models: [{ name: "GENE_A", start: 8000, end: 15000, strand: "+", exons: [[8000, 8400], [14000, 15000]] }],
        breakpoint: jPbL, joins: [jPbL, jPbR], loci: ["S1:1"],
        te_fingerprint: { family: "piggyBac", class: "DNA transposon", terminal: "TIR", expected_tsd: [4, 4], expected_motif: "TTAA", vector_risk: false, observed_tsd_bp: 4, tsd_seq: "TTAA", tsd_match: true, left_at_end: true, right_at_end: true, termini_ok: true, verdict: "canonical_transposition", notes: [] } },
      // #2: Tier 3 single-end internal break + forward cross-match to REV1 + duplicate-label pFosill-4 (x2) + clipped-only join + donor_absent with (for example ...) + extra sample bp + multi-caution Donor validity
      { ...engineCall(2, { tier: 3, held: 2, flags: [flag("donor_absent", "1 sample has more than twice as many fragments of the donor here as reads that match it well (for example S1: 12 fragments, 2 reads). A sample cannot hold an insertion."), flag("lab_tool_risk", "Lab tool")] }),
        virus: "EN1", viruses: { EN1: 8, PF1: 6, PF2: 5, REV1: 4 }, chr: "chr2", start: 19900, stop: 20100, samples: ["S1"], n_samples: 1, split: 0, discordant: 4, fragments: 8, reads: 12, both_flanks: false, resolved: true, orientation: "-", mechanism_class: "break_capture",
        breakpoint: jEnClip, joins: [jEnClip], loci: ["S1:2"],
        te_fingerprint: { family: "CACTA (En/Spm)", class: "DNA transposon", terminal: "TIR", expected_tsd: [3, 3], vector_risk: true, observed_tsd_bp: null, left_at_end: null, right_at_end: false, termini_ok: false, verdict: "internal_fragment", notes: [] } },
      // #3: Viral deletion (terminal="none", observed_tsd_bp=-19), multi-sample (S1 + S2), annotated donor (ADV5), nearby #4 + hotspot
      { ...engineCall(3, { tier: 2 }), virus: "ADV5", viruses: { ADV5: 20 }, chr: "chr3", start: 49900, stop: 50100, samples: ["S1", "S2"], n_samples: 2, split: 10, discordant: 5, fragments: 15, reads: 25, both_flanks: false, resolved: true, orientation: "+",
        by_sample: [{ sample: "S1", tier: 2, fragments: 10, split: 7, discordant: 3, breakpoint: jAdv, log10_e: -20 }, { sample: "S2", tier: 3, fragments: 5, split: 3, discordant: 2, breakpoint: jAdv, log10_e: -8 }],
        breakpoint: jAdv, joins: [jAdv], loci: ["S1:3"],
        te_fingerprint: { family: "HAdV-5", class: "virus", terminal: "none", observed_tsd_bp: -19, vector_risk: false } },
      // #4: Nearby insertion on chr3 + reverse-only cross-match target (hit by #2) + 5mC + assembly + Hi-C
      { ...engineCall(4, { tier: 1 }), virus: "REV1", viruses: { REV1: 10 }, chr: "chr3", start: 52000, stop: 52200, samples: ["S1"], n_samples: 1, split: 5, discordant: 2, fragments: 7, reads: 10, both_flanks: false, resolved: true, orientation: "+",
        breakpoint: jRev, joins: [jRev], loci: ["S1:4"], source: "assembled",
        meth: { n_span: 3, n_duplex: 2, n_simplex_q20: 1, host_pct: 64.2, ins_pct: 58.1, n_cpg: 24, ok: true, cgi_masked: false },
        assembly: { assembly_mode: "merged", contig_len: 280, max_depth: 9, mean_agreement: 0.96, contig_seq: "ACGTACGT", classification: { top_hit: "VIRAL|REV1", pident: 98.5 } },
        hic: { cis_confirmed: true, cis_contacts: 14, trans_contacts: 2, ratio: 7 } },
      // #5: Unresolved pairs-only locus, empty gene_models, no chance/log10_e/noise (minimal)
      { id: 5, rank: 5, tier: 3, chr: "chr4", start: 1000, stop: 1200, samples: ["S3"], n_samples: 1, loci: ["S3:5"], reads: 6, split: 0, discordant: 6, fragments: 6, score: 2, confidence: "low",
        virus: "REV1", resolved: false, both_flanks: false, significant: true, breakpoint: null, joins: [], flags: [] },
    ]),
    donor: { name: "screen_v5", length: 50000, genes: [], contigs },
    recipient: { name: "hg38", chromosomes: [["chr1", 100000], ["chr2", 100000], ["chr3", 100000], ["chr4", 100000]] },
    samples: [{ name: "S1", stage: "done", alone: 40 }, { name: "S2", stage: "done", alone: 12 }, { name: "S3", stage: "done" }],
    hotspots: [{ chr: "chr3", start: 49900, stop: 52200, n_samples: 2, transfers: [3, 4] }],
    loci: [
      { key: "S1:1", id: 1, sample: "S1", chr: "chr1", start: 9800, stop: 10200, pairs: 37, fragments: 37, split: 28, discordant: 9, shared: 0, breakpoints: [jPbL, jPbR], detail: [] },
      { key: "S1:2", id: 2, sample: "S1", chr: "chr2", start: 19900, stop: 20100, pairs: 8, fragments: 8, split: 0, discordant: 4, shared: 0, breakpoints: [jEnClip, jEnExtra], detail: [] },
      { key: "S1:3", id: 3, sample: "S1", chr: "chr3", start: 49900, stop: 50100, pairs: 15, fragments: 15, split: 10, discordant: 5, shared: 0, breakpoints: [jAdv], detail: [] },
      { key: "S1:4", id: 4, sample: "S1", chr: "chr3", start: 52000, stop: 52200, pairs: 7, fragments: 7, split: 5, discordant: 2, shared: 0, breakpoints: [jRev], detail: [] },
      { key: "S3:5", id: 5, sample: "S3", chr: "chr4", start: 1000, stop: 1200, pairs: 6, fragments: 6, split: 0, discordant: 6, shared: 0, breakpoints: [], detail: [] },
    ],
  });

  runRb("Tier 1 canonical piggyBac: compact Summary & joins, deduplicated bare TE donor track, Host location, no 1-row Samples", () => {
    const ins = rb.viewInsertion({ args: ["1"], query: new URLSearchParams() }).node;
    const det = ins.findAll(n => n.attrs.id === "details")[0];
    assert.ok(det && det.textContent.includes("Summary & joins") && det.textContent.includes("Copy IGV"), "renders Summary & joins + Copy IGV");
    const nums = ins.findAll(n => n.attrs.id === "numbers")[0];
    const dts = nums.findAll(n => n.tag === "dt").map(n => n.textContent);
    same(dts, ["Locus", "Support", "Repeat context", "Chance & noise"], "4 crisp key facts without duplicated Join/Gene/Samples");
    assert.ok(nums.textContent.includes("37 distinct fragments") && nums.textContent.includes("28 split · 9 hybrid"), `Support tile: ${nums.textContent}`);
    const jEl = ins.findAll(n => n.attrs.id === "joins")[0];
    const jThs = jEl.findAll(n => n.tag === "th").map(n => n.textContent);
    same(jThs, ["End", "Host base", "Donor base", "Orientation", "Support", "Reach (host / donor)", "Shared bases"], "7 plain-English joins cols");
    assert.ok(jEl.textContent.includes("Left (L)") && jEl.textContent.includes("Right (R)") && jEl.textContent.includes("+ forward") && jEl.textContent.includes("16 split") && jEl.textContent.includes("12 split / 14") && jEl.textContent.includes("none (+2 bp inserted)"), `joins copy: ${jEl.textContent}`);
    assert.equal(ins.findAll(n => n.attrs.id === "joins-extra").length, 0, "no extra breakpoints sub-fold when locus matches summary");
    const te = ins.findAll(n => n.attrs.id === "te-fp")[0];
    assert.ok(te && !("open" in te.attrs) && te.textContent.includes("Insertion scar (TSD & termini)"), "te-fp collapsed by default (UI-3) with title");
    te.make?.();
    assert.ok(!te.textContent.includes("No vector risk"), "omits noisy grey No vector risk tag");
    assert.equal(te.findAll(n => n.attrs.class === "te-rows")[0].findAll(n => n.tag === "tr").length, 2, "te-rows trimmed to L and R only");
    assert.ok(te.textContent.includes("All piggyBac joins & sequence →"), "deduped bare TE keeps donor link inside #te-fp");
    const loc = ins.findAll(n => n.attrs.id === "location")[0];
    assert.ok(loc && !("open" in loc.attrs) && loc.findAll(n => n.tag === "summary")[0].textContent.includes("Host location"), "location collapsed by default (UI-3) with Host location title");
    loc.make?.();
    assert.equal(loc.findAll(n => n.attrs.id === "genes").length, 1, "renders #genes panel");
    assert.equal(loc.findAll(n => n.attrs.id === "donor").length, 0, "omits duplicate bare #donor SVG");
    assert.equal(loc.findAll(n => n.tag === "button" && n.textContent === "Close up").length, 1, "renders Whole/Close toggle when gene_models present");
    assert.equal(ins.findAll(n => n.attrs.id === "samples").length, 0, "omits 1-row #samples");
    const why = ins.findAll(n => n.attrs.id === "why")[0];
    why.make?.();
    assert.ok(why.textContent.includes("Why Tier 1 · Complete") && why.textContent.includes("Unlikely by chance") && why.textContent.includes("E < α"), "why uses Unlikely by chance & E < α");
    assert.equal(why.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("ev-svg")).length, 0, "why omits redundant .ev-svg");
    assert.equal(why.findAll(n => n.tag === "ul" && (n.attrs.class ?? "").includes("ev-rules")).length, 0, "why omits redundant .ev-rules");
    assert.equal(why.findAll(n => n.tag === "h3").length, 0, "why omits 4 noisy h3 headings");
    assert.equal(why.findAll(n => (n.attrs.class ?? "").includes("ev-bullets")).length, 0, "why omits raw v.why prose");
    assert.equal(ins.findAll(n => n.tag === "#text" && (n.text === "null" || n.text === "undefined")).length, 0, "zero literal null/undefined text nodes in DOM");
    // geneStrip draws vertical insertion line before gene-link labels and adds halo to gene labels
    const gsHost = new N("div"); gsHost.clientWidth = 700;
    rb.geneStrip(gsHost, { chr: "chr1", start: 9800, stop: 10200, v: { at: 10000, tier: 1, point: jPbL, locusText: "chr1:10,000" }, gene_models: [{ name: "ARID5B", start: 8000, end: 15000, strand: "+", exons: [[8000, 8400]] }] });
    const gsKids = gsHost.findAll(n => n.tag === "svg")[0].children;
    const lineIdx = gsKids.findIndex(c => c.tag === "line" && c.attrs.stroke === "var(--ink)");
    const geneIdx = gsKids.findIndex(c => c.tag === "a" && c.attrs.class === "gene-link");
    assert.ok(lineIdx >= 0 && geneIdx > lineIdx, `geneStrip insertion line (${lineIdx}) must render behind gene-link (${geneIdx})`);
    assert.ok(gsKids[geneIdx].findAll(n => n.tag === "text")[0].attrs.class.includes("halo"), "geneStrip gene label carries halo");
  });

  runRb("Tier 3 single-end with cross-matches: clipped-only support, short donor_absent chip + full table detail, grouped Also matches, plain-English mechBadge, unified Against count", () => {
    const ins = rb.viewInsertion({ args: ["2"], query: new URLSearchParams() }).node;
    assert.equal(ins.findAll(n => n.tag === "#text" && (n.text === "null" || n.text === "undefined")).length, 0, "zero literal null text nodes");
    assert.ok(ins.textContent.includes("DNA break capture") && !ins.textContent.includes("break_capture"), "mechBadge resolves break_capture via MECH");
    assert.ok(ins.findAll(n => n.attrs.id === "numbers")[0].textContent.includes("pFosill-4 (×2), RevDonor") && !ins.findAll(n => n.attrs.id === "numbers")[0].textContent.includes("pFosill-4, pFosill-4"), "groups duplicate donorShortLabel in Also matches");
    const chips = ins.findAll(n => (n.attrs.class ?? "").includes("ev-chip"));
    const chip = chips.find(n => n.textContent.includes("Sample lacks enough donor reads"));
    assert.ok(chip && !chip.textContent.includes("for example"), `short donor_absent chip: ${chips.map(c => c.textContent).join(" | ")}`);
    const why = ins.findAll(n => n.attrs.id === "why")[0];
    assert.ok(ins.textContent.includes(`Against (${chips.length}):`) && why.findAll(n => n.tag === "summary")[0].textContent.includes(`${chips.length} against`) && why.textContent.includes(`Against (${chips.length})`), `unified Against (${chips.length}) across Verdict, #why hint, and table header`);
    assert.ok(why.textContent.includes("for example S1: 12 fragments, 2 reads"), "why table preserves exact donor_absent sample detail");
    assert.equal(why.findAll(n => (n.attrs.class ?? "").includes("ev-alert")).length, 0, "no duplicate .ev-alert inside #why");
    const jEl = ins.findAll(n => n.attrs.id === "joins")[0];
    const supTipEl = jEl.findAll(n => (n.attrs.class ?? "").includes("tipq") && n.textContent.includes("8 clipped / 8"))[0];
    assert.ok(supTipEl && readTip(supTipEl) === "0 split · 8 clipped · 8 fragments total", `clipped support & tip: ${supTipEl?.textContent} | ${readTip(supTipEl)}`);
    const exF = ins.findAll(n => n.attrs.id === "joins-extra")[0];
    assert.ok(exF && !("open" in exF.attrs) && exF.textContent.includes("More breakpoints in S1 (+1)"), "collapsed extra breakpoints sub-fold");
    const te = ins.findAll(n => n.attrs.id === "te-fp")[0];
    te?.make?.();
    assert.ok(te && te.textContent.includes("Vector risk"), "shows Vector risk warn badge when vector_risk=true");
    const xo = ins.findAll(n => n.attrs.id === "donors-here")[0];
    assert.ok(xo && !("open" in xo.attrs) && xo.textContent.includes("Also matches other organisms"), "cross-matches fold collapsed by default");
  });

  runRb("Viral deletion + multi-sample + annotated donor + nearby hotspot: skips blank #te-fp, shows host scar note, highlights active sample, keeps #donor", () => {
    const ins = rb.viewInsertion({ args: ["3"], query: new URLSearchParams("sample=S2") }).node;
    assert.equal(ins.findAll(n => n.attrs.id === "te-fp").length, 0, "omits blank #te-fp when terminal==='none'");
    assert.ok(ins.findAll(n => n.attrs.id === "joins")[0].textContent.includes("Host junction scar: 19 bp deletion"), "shows 1-line host deletion note under #joins");
    const loc = ins.findAll(n => n.attrs.id === "location")[0];
    assert.ok(loc.findAll(n => n.tag === "summary")[0].textContent.includes("Host & donor location"), "dynamic title includes donor for annotated virus");
    loc.make?.();
    assert.equal(loc.findAll(n => n.attrs.id === "donor").length, 1, "renders #donor panel for annotated virus");
    assert.ok(loc.findAll(n => n.attrs.id === "near")[0].textContent.includes("Hotspot"), "renders #near hotspot sub-strip");
    const smp = ins.findAll(n => n.attrs.id === "samples")[0];
    assert.ok(smp && "open" in smp.attrs, "renders #samples for multi-sample locus");
    const hereRow = smp.findAll(n => n.tag === "tr" && (n.attrs.class ?? "").includes("here"))[0];
    assert.ok(hereRow && hereRow.textContent.includes("S2") && hereRow.textContent.includes("Viewing") && !hereRow.textContent.includes("See its reads"), `active sample row: ${hereRow?.textContent}`);
    assert.ok(smp.textContent.includes("Own tier") && smp.textContent.includes("See its reads"), "other sample keeps See its reads link");
  });

  runRb("5mC + assembled + Hi-C sole ownership & reverse-only #donors-here collapsed by default", () => {
    const ins = rb.viewInsertion({ args: ["4"], query: new URLSearchParams() }).node;
    const nums = ins.findAll(n => n.attrs.id === "numbers")[0];
    assert.ok(!nums.textContent.includes("Long reads / 5mC") && !nums.textContent.includes("Ref-free assembled"), "numbers does not duplicate methCard/assemblyCard");
    assert.ok(nums.textContent.includes("cis Hi-C confirmed"), "numbers keeps Hi-C orthogonal proof tile");
    assert.equal(ins.findAll(n => n.attrs.id === "meth-card").length, 1, "renders standalone #meth-card");
    assert.equal(ins.findAll(n => n.attrs.id === "assembly-card").length, 1, "renders standalone #assembly-card");
    const xo = ins.findAll(n => n.attrs.id === "donors-here")[0];
    assert.ok(xo && !("open" in xo.attrs) && xo.findAll(n => n.tag === "summary")[0].textContent.includes("Other insertions also hitting RevDonor") && xo.textContent.includes("1 locus"), `reverse-only #donors-here collapsed: ${xo?.textContent}`);
    // showFold opens parent <details> when targeting a nested panel (#genes) or collapsed fold (#donors-here)
    const loc = ins.findAll(n => n.attrs.id === "location")[0];
    loc.make?.();
    const gPanel = loc.findAll(n => n.attrs.id === "genes")[0];
    loc.open = false; byIdMap.set("genes", gPanel); byIdMap.set("donors-here", xo);
    try {
      rb.showFold("genes"); assert.equal(loc.open, true, "showFold opens parent details for nested #genes");
      rb.showFold("donors-here"); assert.equal(xo.open, true, "showFold opens collapsed #donors-here");
    } finally { byIdMap.delete("genes"); byIdMap.delete("donors-here"); }
  });

  runRb("Unresolved minimal locus + empty gene_models + viewPlace null safety + CSS guard", () => {
    const ins = rb.viewInsertion({ args: ["5"], query: new URLSearchParams() }).node;
    const det = ins.findAll(n => n.attrs.id === "details")[0];
    assert.ok(det.findAll(n => n.tag === "h2")[0].textContent === "Summary", "unresolved section titled Summary");
    assert.ok(!ins.findAll(n => n.attrs.id === "numbers")[0].textContent.includes("Chance & noise"), "omits Chance & noise when chance and sample noise absent");
    assert.ok(ins.findAll(n => n.attrs.id === "joins")[0].textContent.includes("No split-read join resolved (crossing pairs only)."), "1-line unresolved joins note");
    const loc5 = ins.findAll(n => n.attrs.id === "location")[0];
    loc5?.make?.();
    const gp = ins.findAll(n => n.attrs.id === "genes")[0];
    assert.equal(gp.findAll(n => n.tag === "button").length, 0, "empty gene_models omits Whole/Close toggle");
    assert.equal(gp.findAll(n => n.tag === "svg").length, 0, "empty gene_models omits blank SVG");
    assert.ok(gp.textContent.includes("Intergenic — no gene within 100 kb."), `empty gene_models note: ${gp.textContent}`);
    const pl = rb.viewPlace({ args: ["S1:1"], query: new URLSearchParams() }).node;
    assert.ok(pl.findAll(n => n.attrs.id === "joins")[0].textContent.includes("Left (L)"), "viewPlace renders joins cleanly with transfer=null");
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    const rStart = css.indexOf("/* === reads-below === */");
    assert.ok(rStart > 0 && css.slice(rStart).includes("520px") && css.slice(rStart).includes("@media print"), "reads-below CSS block present with 520px responsive grid & print rules");
  });
}

// === read-segment-tooltips ===
{
  class N {
    constructor(t, tx = "") { this.tag = t; this.text = tx; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.dataset = {}; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    setAttribute(k, v) { this.attrs[k] = String(v); }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...xs) { for (const x of xs) if (x != null && x !== false) this.children.push(x instanceof N ? x : new N("#text", String(x))); }
    prepend(...xs) { const a = []; for (const x of xs) if (x != null && x !== false) a.push(x instanceof N ? x : new N("#text", String(x))); this.children.unshift(...a); }
    appendChild(x) { this.append(x); return x; }
    insertBefore(x, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, x); else this.children.unshift(x); return x; }
    get firstChild() { return this.children[0] ?? null; }
    replaceChildren(...xs) { this.children = []; this.append(...xs); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    findAll(fn, out = []) { if (fn(this)) out.push(this); for (const c of this.children) c.findAll(fn, out); return out; }
  }
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "41-ageing", "42-insertion"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const tipEl = new N("div"); tipEl.offsetWidth = 220; tipEl.offsetHeight = 60;
  const ctx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: N, innerWidth: 1400, innerHeight: 900, requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: id => (id === "tip" ? tipEl : null), createElement: t => new N(t), createElementNS: (_, t) => new N(t), createTextNode: tx => new N("#text", tx), body: new N("body"), documentElement: Object.assign(new N("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: id => (id === "tip" ? tipEl : null), say() {}, checking: false };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__st = { adopt, readsFrom, drawAcross, drawPile, frameOf, layoutOf, weakness, segmentLines, pairBrief };`, ctx, { filename: "read-segment-tooltips.js" });
  const st = ctx.__st;
  const runSt = (name, fn) => { try { fn(); } catch (e) { failures.push(`read-segment-tooltips ${name}: ${e.message}`); } };
  const fire = (svg, x, y = 10) => {
    const w = Number(svg.attrs.width) || 900, h = Number(svg.attrs.height) || 26;
    svg.getBoundingClientRect = () => ({ left: 0, top: 0, width: w, height: h });
    for (const fn of svg.listeners.pointermove ?? []) fn({ clientX: x, clientY: y, pointerType: "mouse" });
    return tipEl.textContent;
  };
  const contigs = [{ name: "K03455.1", label: "HIV-1", kind: "virus", length: 9181, circular: false }, { name: "D2", label: "Other", kind: "virus", length: 2000, circular: false }];
  st.adopt({ ...documentOf(NEW_LEGEND, []), donor: { name: "screen_v5", length: 11181, genes: [], contigs }, recipient: { name: "hg38", chromosomes: [["chr16", 90338345]] }, samples: [{ name: "SRR592257", stage: "done" }] });

  runSt("drawAcross gives distinct tooltips for 41bp host half, 50bp donor half, overlapping 96bp mate, and empty space", () => {
    const bp = { recipient: 317155, flank: "L", orientation: "-", donor_chrom: "K03455.1", donor: 9085, split: 1, clipped: 0, fragments: 1, reach: [41, 50], microhomology: 0 };
    const reads = st.readsFrom([{
      chr: "chr16", start: 317000, stop: 317300, sample: "SRR592257", pairs: 1, fragments: 1, split: 1, discordant: 0, shared: 0, breakpoints: [bp],
      detail: [[0, "SRR592257.42", [[317115, 317155, 0, 50, "+"]], [[9036, 9085, 0, 41, "-", "K03455.1"], [8980, 9075, 0, 0, "-", "K03455.1"]], 3]],
    }], { best: bp, donor: "K03455.1" });
    const fr = st.frameOf(reads);
    for (const p of reads.pairs) p.weak = st.weakness(p, fr);
    const host = new N("div"); host.clientWidth = 900;
    const { layout } = st.drawAcross(host, reads, reads.pairs, reads.pairs);
    const svg = host.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("rrows"))[0];
    const seg = svg.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").includes("segmark"))[0];
    const row = layout.placed[0];
    const hHit = row.hits.find(h => h.kind === "bar" && h.genome === "human");
    const d50Hit = row.hits.find(h => h.kind === "bar" && h.genome === "donor" && h.bases === 50);
    const d96Hit = row.hits.find(h => h.kind === "bar" && h.genome === "donor" && h.bases === 96);
    assert.ok(hHit && d50Hit && d96Hit, "all 3 bar hits recorded");
    assert.ok(d50Hit.x0 < d96Hit.x0, `expected 50bp left edge (${d50Hit.x0}) visible before 96bp (${d96Hit.x0})`);

    const tH = fire(svg, (hHit.x0 + hHit.x1) / 2);
    assert.ok(tH.includes("Split · human (41 bp)") && tH.includes("chr16:317,115–317,155"), `human half tip: ${tH}`);
    assert.equal(seg.getAttribute("hidden"), null, "segmark visible over human bar");

    const t50 = fire(svg, d50Hit.x0 + 1);
    assert.ok(t50.includes("Split · HIV-1 (50 bp)") && t50.includes("HIV-1:9,036–9,085"), `50bp donor half tip: ${t50}`);

    const overlapX = (Math.max(d50Hit.x0, d96Hit.x0) + Math.min(d50Hit.x1, d96Hit.x1)) / 2;
    const t96 = fire(svg, overlapX);
    assert.ok(t96.includes("Mate · HIV-1 (96 bp)") && t96.includes("←") && !t96.includes("Split ·"), `96bp mate tip at overlap: ${t96}`);

    const tGap = fire(svg, 5);
    assert.ok(tGap.includes("SRR592257.42"), `empty gap brief tip: ${tGap}`);
    assert.equal(seg.getAttribute("hidden"), "", "segmark hidden over empty space");
  });

  runSt("drawPile Host view gives distinct tooltips for donor overhang, unmapped overhang, and hybrid mate diamond", () => {
    const bp = { recipient: 5050, flank: "L", orientation: "+", donor_chrom: "K03455.1", donor: 101, split: 1, clipped: 0, fragments: 1, reach: [70, 70], microhomology: 0 };
    const reads = st.readsFrom([{
      chr: "chr16", start: 4800, stop: 5200, sample: "SRR592257", pairs: 3, fragments: 3, split: 1, discordant: 1, shared: 0, breakpoints: [bp],
      detail: [
        [0, "c1", [[4980, 5050, 0, 70, "+"]], [[101, 170, 70, 0, "+", "K03455.1"]], 3],
        [1, "m1", [[4850, 4920, 25, 0, "+"], [5100, 5170, 0, 0, "-"]], [], 3],
        [0, "h1", [[4860, 4940, 0, 0, "+"]], [[250, 330, 0, 0, "+", "K03455.1"]], 3],
      ],
    }], { best: bp, donor: "K03455.1" });
    const host = new N("div"); host.clientWidth = 900;
    st.drawPile(host, reads, reads.pairs, "human", { whole: reads.pairs });
    const svgs = host.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("rrows"));
    const byKind = {};
    for (const svg of svgs) {
      for (const rc of svg.findAll(n => n.tag === "rect" && /^(cut (donor|rest))$/.test(n.attrs.class ?? ""))) {
        const x = Number(rc.attrs.x) + Number(rc.attrs.width) / 2;
        byKind[rc.attrs.class] = fire(svg, x);
      }
      for (const p of svg.findAll(n => n.tag === "path" && (n.attrs.class ?? "").includes("mark donor"))) {
        const m = /^M([\d.]+)/.exec(p.attrs.d ?? "");
        if (m) byKind.mate = fire(svg, Number(m[1]));
      }
    }
    assert.ok(byKind["cut donor"]?.includes("Overhang · HIV-1 (70 bp)"), `cut donor tip: ${byKind["cut donor"]}`);
    assert.ok(byKind["cut rest"]?.includes("Unmapped clip (25 bp)"), `cut rest tip: ${byKind["cut rest"]}`);
    assert.ok(byKind.mate?.includes("Mate · HIV-1"), `mate diamond tip: ${byKind.mate}`);
  });

  runSt("style.css defines hairline border on solid read bars and .segmark outline", () => {
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(css.includes(".read:not(.hollow)"), "missing .read:not(.hollow) border rule");
    assert.ok(css.includes(".segmark"), "missing .segmark hover outline rule");
    assert.ok(!css.includes(".filters.filters-2col"), "single-column stacked filter rows (.filters-2col removed)");
    assert.ok(!css.includes(".preset-sep"), "U2 removed dead .preset-sep");
    assert.ok(css.includes("@keyframes subIn") && css.includes(".choice-sub{"), "U5 animated .choice-sub for Reason row");
    assert.ok(!css.includes(".rgroup.weakband"), "L1-4 removed dead .rgroup.weakband CSS");
  });
}

// === loop1-regressions ===
{
  // Strict real-browser-like Node mock where append(null) literally renders "null" (catches L1-3 regressions)
  class StrictN {
    constructor(t, tx = "") { this.tag = t; this.text = tx; this.attrs = {}; this.children = []; this.listeners = {}; this.style = { setProperty(k, v) { this[k] = v; } }; this.clientWidth = 900; this.scrollWidth = 900; this.scrollLeft = 0; this.offsetLeft = 0; this.offsetWidth = 80; this.dataset = {}; this.open = false; this.classList = { add() {}, remove() {}, toggle() {}, contains() { return false; } }; }
    querySelector(s) { return s === '[aria-current="true"]' ? this.findAll(n => n.attrs["aria-current"] === "true")[0] ?? null : null; }
    setAttribute(k, v) { this.attrs[k] = String(v); if (k === "open") this.open = true; }
    getAttribute(k) { return this.attrs[k] ?? null; }
    removeAttribute(k) { delete this.attrs[k]; if (k === "open") this.open = false; }
    addEventListener(k, fn) { (this.listeners[k] ??= []).push(fn); }
    append(...xs) { for (const x of xs) this.children.push(x instanceof StrictN ? x : new StrictN("#text", String(x))); }
    prepend(...xs) { this.children.unshift(...xs.map(x => (x instanceof StrictN ? x : new StrictN("#text", String(x))))); }
    appendChild(x) { this.append(x); return x; }
    insertBefore(x, ref) { const i = this.children.indexOf(ref); if (i >= 0) this.children.splice(i, 0, x); else this.children.unshift(x); return x; }
    get firstChild() { return this.children[0] ?? null; }
    getBoundingClientRect() { return { left: 0, top: 0, width: Number(this.attrs.width || this.clientWidth || 800), height: Number(this.attrs.height || 200) }; }
    replaceChildren(...xs) { this.children = []; this.append(...xs); }
    get textContent() { return this.tag === "#text" ? this.text : this.children.map(c => c.textContent).join(""); }
    set textContent(v) { this.text = String(v); this.children = []; }
    findAll(fn, out = []) { if (fn(this)) out.push(this); for (const c of this.children) c.findAll(fn, out); return out; }
    scrollIntoView() {}
  }
  const files = ["00-core", "05-pack", "10-model", "11-filter", "12-search", "13-checks", "20-ui", "30-charts", "31-donor", "32-overview", "35-reads", "40-insertions", "41-ageing", "42-insertion", "43-samples", "44-quality", "45-genes", "46-donors", "47-sequence", "48-run", "49-help"].map(n => readFileSync(join(root, "wallaby/site/js", `${n}.js`), "utf8"));
  const ctx = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, Node: StrictN, innerWidth: 1280, innerHeight: 800, requestAnimationFrame: f => f(), getComputedStyle: () => ({ getPropertyValue: () => "" }), matchMedia: () => ({ matches: false, addEventListener() {} }),
    document: { querySelector: () => null, getElementById: () => null, createElement: t => new StrictN(t), createElementNS: (_, t) => new StrictN(t), createTextNode: tx => new StrictN("#text", tx), body: new StrictN("body"), documentElement: Object.assign(new StrictN("html"), { dataset: {} }), addEventListener() {} },
    window: { devicePixelRatio: 1 }, devicePixelRatio: 1, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "http:", pathname: "/lgt_ageing/out/" }, navigator: {}, history: {}, term: (_, l) => l, later() {}, $: () => null, say() {}, checking: false };
  ctx.globalThis = ctx;
  vm.createContext(ctx);
  vm.runInContext(`${files.join("\n")}\nglobalThis.__l1 = { h, s, sLine, sAxis, sRect, sText, sNum, pNote, sMuted, joinDot, sampleArms, depthCol, liveStageLine, liveActivityItems, effectiveRunJobs, runFacts, viewTitle, searchAll, without, watch, insertionsTable, listHead, noInsertions, EV_DEF, insertionsCsv, runSub, adopt, get TRANSFERS() { return TRANSFERS; }, get SAMPLES() { return SAMPLES; }, get CONTIGS() { return CONTIGS; }, qcStrip, qcReport, qcTable, geneStrip, depthStrips, depthOfDonor, viewMatrix, select, count, tidy, filterFrom, ofMap, noGenes, listHref, gradeChips, reasonChips, verdict, donorTrack, t5Bucket, t5Chips, T5_BUCKETS, HELD_RANK, DISP_ORDER, EV_ORDER, REASON_LABEL, dispTip, evTip, reasonTip, evidenceBalance, drawSketch, readsLegend, checklistOf, chip, choiceRow, levelMenu, drawCohortDonorMatrix, overviewState, bestEvVal, viewSample, viewSamples, viewQualityOf, viewGene, sentinelBlock, donorKindBar, ageSensCard, ROLE_L, GLOSSARY, shortDonorAge, liveSampleMeta, liveJobTipLines, sampleHoverLines, isLrSample, sampleModalityTag, sampleDonorFacts, isUnscreenedLr, rpmPair, addonsBlock, datasetLine, geneHoverLines, donorTable, genomeChart, stepTimes, sampleDepthX, formatDepthX, hasLrCall, isLrOnly, isDual, lrMeta, lrSummary, isLrSingleJunc, lrP1Lbl, transferProofs, extraTags, methCard, readsOf, readsFrom, readsBlock, drawAcross, longReadTable, appendLongReads, viewInsertion, setLiveStages(v) { liveStages = v; }, setLiveJobs(v) { liveJobs = v; }, setLiveStarted(v) { liveStarted = v; }, setLiveAddons(v) { globalThis.liveAddons = v; }, setLiveControl(v) { liveControl = v; }, setLoc(p, h) { location.protocol = p; location.pathname = h; }, seriesStep, mechBadge, resolveTeFp, verdictWhy, drawGeneDonorHeatmap, viewAgeing, viewInsertions, viewDonor, viewRun, viewHelp, headline, cohortPaceBlock, runCharts, matrixState, matrixBlock, drawOverviewSignal, redrawAll, clearDraws() { drawers.clear(); } };`, ctx, { filename: "loop1.js" });
  const l1 = ctx.__l1;
  const runL1 = (name, fn) => { try { fn(); } catch (e) { failures.push(`loop1 (${name}): ${e.message}`); } };

  runL1("L1-3 zero literal null in ageing swimlane + Section 4 fold stays open on mview=young + 390px narrow swimlane", () => {
    const ag = {
      schema_version: 2,
      verdict: { status: "gathering_power", qa_status: "gathering_power", qb_status: "gathering_power", qa_headline: "Gathering", qb_headline: "Gathering" },
      calibration: { passed: true, viral_pos_ctrl_ok: true, mei_scope: "longread_pending", neg_ctrl_raw_k: 0 },
      kpis: { n_eff_70: 5, n_eff_70_target: 600, n_eff_60plus: 2, foreign_k: 0, ub95_70_lethal_adj: 0.7 },
      funnel: [10, 2, 0, 0, 0],
      study_coverage: [
        { study: "PRJNA1", tissue: "blood", modality: "clonal", role: "trend_eligible", n_donors: 4, n_done: 10, n_plan: 20, age_min: 20, age_max: 70, done_ages: [25, 65], confounds: [] },
        { study: "PRJNA2", tissue: "liver", modality: "hifi", role: "ceiling_only", n_donors: 2, n_done: 2, n_plan: 4, age_min: 60, age_max: 80, done_ages: [70], confounds: ["low_donor_n"] },
      ],
      mechanism_matrix: { rows: ["canonical_te"], cols: ["virus"], all: [[3]], young: [[1]], old: [[2]] },
      power_curve: { points: [{ n_eff_70: 5, ub95_70_lethal_adj: 0.7 }], target: { n_eff_70: 600, ub95_70_lethal_adj: 0.005 } },
    };
    l1.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done", donor_age_years: 65, modality: "clonal" }], ageing: ag });
    l1.clearDraws();
    const vAll = l1.viewAgeing({ query: new URLSearchParams() }).node;
    for (const n of vAll.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const nulls = vAll.findAll(n => n.tag === "#text" && (n.text === "null" || n.text === "undefined"));
    assert.equal(nulls.length, 0, `ageing page must contain zero literal null text nodes, found ${nulls.length}`);
    assert.equal(vAll.findAll(n => n.attrs.id === "ageing-audit-fold")[0].open, false, "Sec 4 collapsed on mview=all");
    const vYng = l1.viewAgeing({ query: new URLSearchParams("mview=young") }).node;
    assert.equal(vYng.findAll(n => n.attrs.id === "ageing-audit-fold")[0].open, true, "Sec 4 opens automatically on mview=young");
    // 390px narrow swimlane omits confounds subline and stays compact
    l1.clearDraws();
    const vNar = l1.viewAgeing({ query: new URLSearchParams() }).node;
    for (const n of vNar.findAll(() => true)) { n.isConnected = true; n.clientWidth = 390; }
    l1.redrawAll();
    const swNar = vNar.findAll(n => n.attrs.id === "ageing-swimlane")[0];
    assert.ok(!swNar.textContent.includes("low donor n"), "390px swimlane omits confounds second line");
  });

  runL1("L1-9 Tier 5 Option 1: severity-sorted flagCodes, 4 MECE buckets, t5Chips, --t5 bars, mechBadge #4992, L1-14 short_n_donor, L1-21 inner LTR", () => {
    const contigs = [
      { name: "hiv1", label: "HIV-1", kind: "virus", length: 9719, info: { Class: "LTR/Retrovirus" } },
      { name: "vec1", label: "pUC19", kind: "vector", length: 2686 },
      { name: "fe1", label: "DF000006774", kind: "foreign_euk_te", length: 2000 },
      { name: "sn1", label: "DF000006143", kind: "foreign_euk_te", length: 199 },
    ];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", samples: ["S1"], n_samples: 1, breakpoint: joinFor(1000, { donor: 634, flank: "L", donor_chrom: "hiv1" }), joins: [joinFor(1000, { donor: 634, flank: "L", donor_chrom: "hiv1" })] },
        { ...engineCall(2, { tier: 5, held: 1, flags: [flag("short_overhang", "short"), flag("lab_vector", "vec")] }), virus: "vec1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(4992, { tier: 5, held: 2, flags: [flag("donor_absent", "no donor"), flag("shared_junction", "shared")] }), virus: "fe1", chr: "chr10", mechanism_class: "human_paralog", human_repeat: { inside: false, distance: 95, family: "SINE/Alu" }, samples: ["S1"], n_samples: 1 },
        { ...engineCall(4, { tier: 5, flags: [flag("short_n_donor", "N-heavy")] }), virus: "sn1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(5, { tier: 5, flags: [flag("short_overhang", "short")] }), virus: "fe1", samples: ["S1"], n_samples: 1 },
      ]),
      meta: { tier_schema: 5, annotated: true, finished: true },
      donor: { name: "screen_v5", length: 15000, genes: [{ contig: "hiv1", name: "5' LTR", kind: "LTR", start: 1, end: 634 }, { contig: "hiv1", name: "3' LTR", kind: "LTR", start: 9086, end: 9719 }], contigs },
      samples: [{ name: "S1", stage: "done", sequenced: 1e6 }, { name: "S2", stage: "queued" }, { name: "S3", stage: "queued" }],
    });
    const byId = id => l1.TRANSFERS.find(t => t.id === id);
    // Severity-sorted flagCodes: lab_vector ahead of short_overhang
    same(byId(2).v.flagCodes.slice(0, 3), ["held", "lab_vector", "short_overhang"]);
    // 4 MECE buckets
    assert.equal(byId(2).v.t5Bucket, "decoy");
    assert.equal(byId(4992).v.t5Bucket, "compartment");
    assert.equal(byId(4).v.t5Bucket, "artifact");
    assert.equal(byId(5).v.t5Bucket, "proof");
    assert.equal(byId(1).v.t5Bucket, "");
    // t5Chips hidden on default T1-2, shown on tier=5 with exact counts
    assert.equal(l1.t5Chips({}), null, "Block reason hidden on default Tier 1-2");
    const bc = l1.t5Chips({ tier: "5" });
    assert.ok(bc && bc.textContent.includes("Decoy / Vector") && bc.textContent.includes("Compartment / Paralog") && bc.textContent.includes("Repeat / Artifact") && bc.textContent.includes("Unproven junction"));
    // Under tier=all, All blocked and Held (T1-2) link to tier=5 so clicked rows match displayed counts 1:1
    const bcAll = l1.t5Chips({ tier: "all" });
    const allBlkA = bcAll.findAll(n => n.tag === "a" && n.attrs["data-key"] === "t5-")[0];
    const heldA = bcAll.findAll(n => n.tag === "a" && n.attrs["data-key"] === "t5-held")[0];
    assert.match(allBlkA?.attrs?.href ?? "", /tier=5(?=&|$)/, "All blocked links to tier=5 under tier=all");
    assert.match(heldA?.attrs?.href ?? "", /tier=5.*caution=held|caution=held.*tier=5/, "Held (T1-2) links to tier=5&caution=held under tier=all");
    same(l1.select({ tier: "5", t5: "artifact" }).map(t => t.id), [4]);
    // mechBadge on #4992 does NOT falsely claim Human repeat / paralog
    const mb = l1.mechBadge(byId(4992));
    assert.ok(mb && mb.textContent === "Donor absent", `mechBadge(#4992) got: ${mb?.textContent}`);
    // Top cautions uses var(--t5) on blocking cautions and var(--warn) on advisory
    const sigHost = new StrictN("div");
    l1.drawOverviewSignal(sigHost, { tier: "all" }, l1.TRANSFERS);
    const rects = sigHost.findAll(n => n.tag === "rect");
    assert.ok(rects.some(r => r.attrs.fill === "var(--t5)"), "blocking cautions colored var(--t5)");
    assert.ok(rects.some(r => r.attrs.fill === "var(--warn)"), "advisory cautions colored var(--warn)");
    // L1-12a processed-sample denominator when 0 < done < total
    assert.equal(l1.headline(), "1 putative insertion in 1 processed sample");
    assert.ok(l1.viewDonor({ args: ["hiv1"], query: new URLSearchParams() }).node.textContent.includes("processed sample") || l1.headline().includes("processed sample"));
    // L1-21 resolveTeFp honors inner proviral LTR end (base 634 on HIV-1)
    const fp = l1.resolveTeFp(byId(1));
    assert.equal(fp?.termini_ok, true, "inner proviral LTR base 634 recognized as terminus");
    // L1-15 matrixState defaults to hits
    assert.equal(l1.matrixState.rows, "hits");
  });

  runL1("L1-10 active batch elapsed time in cohortPaceBlock + evidence Gantt text var(--bg)", () => {
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { cohort_target: 100 },
      samples: [
        { name: "S1", stage: "done", reused: true },
        { name: "S2", stage: "done" },
        { name: "S3", stage: "done" },
        { name: "S4", stage: "queued" },
      ],
      run: {
        started: 100000,
        usage: { seconds: 3600 },
        jobs: [{ job: "evidence", sample: "S2", start: 0, end: 3600, threads: 4 }],
        telemetry: [{ t: 0, cpu: 50 }, { t: 3600, cpu: 50 }],
        history: [{ ep: 13600, cpu: 10 }, { ep: 100000, cpu: 50 }, { ep: 103600, cpu: 50 }],
      },
    });
    const r = Object.assign([{ t: 0, cpu: 10 }, { t: 90000, cpu: 50 }], { _jobOffset: 86400 });
    const pace = l1.cohortPaceBlock({ seconds: 90000 }, r);
    // 2 freshDone in 3600s batch => 2.0 samples/h (NOT 2 / 25h = 0.1!)
    assert.ok(pace.textContent.includes("2 samples/h") && pace.textContent.includes("60 min elapsed"), `expected active batch pace, got: ${pace.textContent}`);
    const rc = l1.runCharts([{ t: 0, cpu: 50 }, { t: 3600, cpu: 50 }], [{ job: "evidence", sample: "S2", start: 0, end: 3600, threads: 4 }]);
    for (const n of rc.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const pctText = rc.findAll(n => n.tag === "text" && n.textContent === "100%")[0];
    assert.equal(pctText?.style?.fill, "var(--bg)", "evidence Gantt % text uses var(--bg) contrast");
  });

  runL1("Loop 2 UI/check/reads/methods/clarity regressions (L2-5, L2-7..L2-12, L2-19..L2-20)", () => {
    const checkSrc = readFileSync(join(root, "wallaby/site/js/90-check.js"), "utf8");
    assert.ok(checkSrc.includes("t5: transfer.v?.t5Bucket") && checkSrc.includes("csvMatches(raw.t5, f.t5)"), "L2-5: 90-check.js filters t5 bucket");
    const cssSrc = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.match(cssSrc, /\.seg\s*\{[^}]*flex-wrap:\s*wrap/, "L2-8: .seg wraps on narrow screens");
    assert.ok(cssSrc.includes(".lr-spine"), "UI-2: .lr-spine molecule connector present");
    assert.match(cssSrc, /\.dtag:is\(\.sg-ctl-cell[^}]*color-mix\(in srgb,var\(--sg\) 72%,#fff\)/, "L2-9: dark .dtag.sg-* lightened for WCAG AA");
    const seqSrc = readFileSync(join(root, "wallaby/site/js/47-sequence.js"), "utf8");
    assert.ok(seqSrc.includes("gray N = human-shared 25-mer masked") && !seqSrc.includes("tinted = repeat"), "L7-13: sequence footer says gray N = human-shared 25-mer masked");
    const chSrc = readFileSync(join(root, "wallaby/site/js/30-charts.js"), "utf8");
    assert.ok(chSrc.includes(", 12, 24)"), "L2-19: matrixChart fit clamps square >= 12px");

    const contigs = [
      { name: "hiv1", label: "HIV-1", kind: "virus", length: 9719 },
      { name: "fe1", label: "DF000006774", kind: "foreign_euk_te", length: 2000 },
    ];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "hiv1", genes: "TP53", where: "intron", samples: ["S1"], n_samples: 1 },
        { ...engineCall(2, { tier: 4 }), virus: "hiv1", fragments: 1, split: 0, discordant: 1, breakpoint: null, joins: [], samples: ["S1"], n_samples: 1 },
        { ...engineCall(3, { tier: 5, held: 1, flags: [flag("short_overhang", "short")] }), virus: "fe1", samples: ["S1"], n_samples: 1 },
        { ...engineCall(4, { tier: 5, held: 2, flags: [flag("donor_absent", "no donor")] }), virus: "fe1", samples: ["S1"], n_samples: 1 },
      ]),
      meta: { tier_schema: 5, annotated: true, finished: true },
      donor: { name: "screen_v5", length: 12000, genes: [], contigs },
      samples: [{ name: "S1", stage: "done", sequenced: 1e6 }],
    });
    // L2-5: drawGeneDonorHeatmap puts data-count on .hm-pill link, NOT on donor label link ("HIV-1")
    const hmHost = new StrictN("div");
    l1.drawGeneDonorHeatmap(hmHost, l1.tidy({ tier: "all" }), l1.TRANSFERS, () => {}, { preview: false, state: { donorMode: "donor", donorLimit: 10, geneLimit: "20" } });
    const hivMain = hmHost.findAll(n => n.tag === "a" && n.attrs.class === "main" && n.textContent.includes("HIV-1"))[0];
    const hivPill = hmHost.findAll(n => n.tag === "a" && n.attrs.class === "hm-pill" && n.attrs["data-count"] === "2")[0];
    assert.ok(hivMain && hivMain.attrs["data-count"] == null, "L2-5: donor label link omits data-count");
    assert.ok(hivPill && hivPill.textContent === "2", "L2-5: .hm-pill carries numeric data-count");

    // L2-7: t5Chips Held count matches destination under caution=short_overhang, and bucket links set tier=5 under tier=all
    const bcFilt = l1.t5Chips({ tier: "5", caution: "short_overhang" });
    const heldChip = bcFilt.findAll(n => n.tag === "a" && n.attrs["data-key"] === "t5-held")[0];
    assert.equal(heldChip?.attrs?.["data-count"], "2", "L2-7: Held (T1-2) count matches tier=5&caution=held destination (2), not filtered 1");
    const bcAll = l1.t5Chips({ tier: "all" });
    for (const k of ["decoy", "compartment", "artifact", "proof"]) {
      const a = bcAll.findAll(n => n.tag === "a" && n.attrs["data-key"] === `t5-${k}`)[0];
      if (a) assert.match(a.attrs.href, /tier=5(?=&|$)/, `L2-7: t5-${k} links to tier=5 under tier=all`);
    }

    // L2-9: Gantt archive/recipient use light-dark(#fff,#191919) and index uses light-dark(#191919,#fff)
    const rc = l1.runCharts(
      [{ t: 0, cpu: 50 }, { t: 1000, cpu: 50 }],
      [
        { job: "archive", sample: "S1", start: 0, end: 500, threads: 4 },
        { job: "index", sample: "", start: 500, end: 1000, threads: 4 },
      ],
    );
    for (const n of rc.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const ganttFills = rc.findAll(n => n.tag === "text" && n.textContent === "100%").map(n => n.style?.fill);
    assert.ok(ganttFills.includes("light-dark(#fff,#191919)") && ganttFills.includes("light-dark(#191919,#fff)"), `L2-9: unexpected Gantt fills: ${JSON.stringify(ganttFills)}`);

    // L2-20: Tier 4 pluralization ("1 pair", not "1 pairs")
    const t4 = l1.TRANSFERS.find(t => t.id === 2);
    const why4 = l1.verdictWhy(t4);
    assert.ok(why4.includes("1 pair;") && !why4.includes("1 pairs"), `L2-20: Tier 4 plural bug: ${why4}`);

    // L2-12: #/methods updated screen_v5, 29.29%, index_hop_veto, no A1/B1/PRJNA1206464 dev leaks
    const helpTxt = l1.viewHelp({ query: new URLSearchParams() }).node.textContent;
    assert.ok(helpTxt.includes("3-layer non-viral firewall (screen_v5)") && helpTxt.includes("29.29% intergenic"), "L2-12: updated Methods content");
    assert.ok(!helpTxt.includes("A1 Score") && !helpTxt.includes("PRJNA1206464") && !helpTxt.includes("29.30%"), "L2-12: removed dev IDs and rounding error");
  });

  runL1("Loop 3 V4 UI/filter/clarity/mobile/chart regressions (L3-3..L3-8, L3-12, L3-14..L3-16)", () => {
    const cssSrc = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(!cssSrc.includes("--t0:"), "L3-5: dead --t0 removed");
    assert.match(cssSrc, /\.has-sc \.s-dx,\s*\.sheet\.cards \.c-sample\.has-sc\s*\{\s*color:\s*var\(--ink-2\)/, "L3-8: light card/depth WCAG AA rule");
    assert.doesNotMatch(cssSrc, /\.st-pill b\s*\{[^}]*opacity:\s*\.85/, "L3-8: .st-pill b drops opacity .85");
    assert.ok(!cssSrc.includes(".preset-sep"), "U2: dead .preset-sep removed");
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.ag-mbar \.choice,\s*\.ag-bar \.choice,\s*\.choice-sub > \.choice\s*\{[^}]*flex-wrap:\s*wrap/, "L3-12/L8-9: mobile wraps .ag-mbar/.ag-bar/.choice-sub .choice");
    assert.match(cssSrc, /\.ctrl-btn\.bw\.on\{[^}]*color:var\(--link\)/, "L4-7: .ctrl-btn.bw.on uses WCAG AA var(--link)");
    assert.doesNotMatch(cssSrc, /tr\.queued-row\{opacity:/, "L4-7: tr.queued-row avoids failing opacity 0.72");

    const contigs = [{ name: "kshv", label: "KSHV", kind: "virus", length: 137969 }];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), virus: "kshv", genes: "TP53", where: "intron", samples: ["S1"], n_samples: 1, ev_grade: "P1", ev_sub: "P1a", disposition: "pass", disp_reasons: [], origin_tag: "viral_provirus", log10_e_cohort: -50.2, coh_sig: true },
        { ...engineCall(2, { tier: 3 }), virus: "kshv", genes: "MYC", where: "intron", samples: ["S1"], n_samples: 1, ev_grade: "P3", ev_sub: "P3", disposition: "pass", disp_reasons: [], origin_tag: "viral_episome_risk", log10_e_cohort: -4.2, coh_sig: true },
        { ...engineCall(3, { tier: 5 }), virus: "kshv", genes: "", where: "intergenic", samples: ["S1"], n_samples: 1, ev_grade: "P1", ev_sub: "P1b", disposition: "artifact", disp_reasons: ["cross_study_poly"], origin_tag: "dietary_mt", log10_e_cohort: -120.4, coh_sig: true },
        { ...engineCall(4, { tier: 5 }), virus: "kshv", genes: "", where: "intergenic", samples: ["S1"], n_samples: 1, ev_grade: "P4", ev_sub: "P4", disposition: "sub_threshold", disp_reasons: ["unproven_sparse"], proof_gap: "unresolved_ep1_of_5", origin_tag: "other" },
      ]),
      meta: { tier_schema: 6, annotated: true, finished: true },
      donor: { name: "screen_v5", length: 137969, genes: [], contigs },
      samples: [{ name: "S1", stage: "done", sequenced: 1e6 }],
    });
    // L3-3: scopeOf & ofMap translate { tier: "all" } on V4; noGenes resets disp/ev on non-default outcome
    const mapped = l1.ofMap({ tier: "all" });
    assert.equal(mapped.disp, "all", "L3-3: ofMap({ tier: 'all' }) translates to disp=all on V4");
    const ng = l1.noGenes(l1.tidy({ disp: "artifact", ev: "all" }), f => l1.listHref(f));
    const ngHref = ng.findAll(n => n.tag === "a").map(a => a.attrs.href).join(" ");
    assert.ok(ngHref.includes("disp=all"), `L3-3: noGenes recovery button resets disp=all, got ${ngHref}`);

    // L3-4 + U4: gradeChips toggling off sole active grade or completing all 4 clears grade to Grade: All (default ev="")
    const gcOne = l1.gradeChips({ ev: "P2" });
    const p2Chip = gcOne.findAll(n => n.tag === "a" && n.attrs["data-key"] === "ev-P2")[0];
    assert.equal(p2Chip?.attrs?.href, "#/insertions", `L3-4/U4: deselecting sole P2 links to default Grade: All, got ${p2Chip?.attrs?.href}`);
    const gcThree = l1.gradeChips({ ev: "P1,P2,P4" });
    const p3Chip = gcThree.findAll(n => n.tag === "a" && n.attrs["data-key"] === "ev-P3")[0];
    assert.equal(p3Chip?.attrs?.href, "#/insertions", `L3-4/U4: completing 4th grade P3 links to default Grade: All, got ${p3Chip?.attrs?.href}`);

    // L3-6 + L3-7: verdictWhy & evidenceV4 & rail on V4 (#1953 P1b Artifact + proof_gap)
    const tArt = l1.TRANSFERS.find(t => t.id === 3);
    const wArt = l1.verdictWhy(tArt);
    assert.ok(wArt.includes("Cross-study repeat (≥3)") && wArt.includes("physical grade P1") && !wArt.includes("Unproven junction") && !wArt.includes("Tier 5"), `L3-6: verdictWhy V4 artifact: ${wArt}`);
    const vNode = l1.verdict(tArt);
    assert.ok(vNode.textContent.includes("Cross-study repeat (≥3)") && !vNode.textContent.includes("Why not Pass:") && vNode.textContent.includes("Cohort E (N=1):") && !vNode.textContent.includes("10^-") && vNode.textContent.includes("Dietary mtDNA"), `L3-6/7/L8-13: V4 rail copy: ${vNode.textContent}`);
    const tSub = l1.TRANSFERS.find(t => t.id === 4);
    const wSub = l1.verdictWhy(tSub);
    assert.ok(wSub.includes("No split join (1/5 pairs)") && !wSub.includes("unresolved_ep"), `L3-7: proofGapText: ${wSub}`);

    // L3-14: donorTrack clamps right-edge pin label inward (text-anchor="end")
    const dtHost = new StrictN("div");
    dtHost.clientWidth = 700;
    l1.donorTrack(dtHost, { pins: [{ pos: 137969, flank: "R", towards: false, label: "137,969" }], contig: contigs[0] });
    const pinTxt = dtHost.findAll(n => n.tag === "text" && n.textContent === "137,969")[0];
    assert.equal(pinTxt?.attrs?.["text-anchor"], "end", "L3-14: right-edge pin label flips inward to text-anchor=end");
  });

  runL1("Loop 4 & Owner UX regressions (U1-U8, L4-3, L4-8, L4-10, L4-12..L4-14)", () => {
    // U6: all 6 Verdicts, 4 Grades, and 26 Reasons carry rich 3-line tooltips
    for (const d of l1.DISP_ORDER) { const t = l1.dispTip(d); assert.ok(Array.isArray(t) && t.length === 3 && t.every(Boolean), `U6 dispTip(${d})`); }
    for (const g of l1.EV_ORDER) { const t = l1.evTip(g); assert.ok(Array.isArray(t) && t.length === 3 && t.every(Boolean), `U6 evTip(${g})`); }
    const rKeys = Object.keys(l1.REASON_LABEL);
    assert.equal(rKeys.length, 27, "U6 all 27 REASON_LABEL keys present");
    for (const r of rKeys) { const t = l1.reasonTip(r); assert.ok(Array.isArray(t) && t.length === 3 && t.every(Boolean), `U6 reasonTip(${r})`); }

    const contigs = [{ name: "kshv", label: "KSHV", kind: "virus", length: 137969 }];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1, rank: 1 }), virus: "kshv", genes: "TP53", where: "intron", samples: ["S1", "S2"], n_samples: 2, ev_grade: "P1", disposition: "pass", disp_reasons: [] },
        { ...engineCall(2, { tier: 5, rank: 20 }), virus: "kshv", genes: "MYC", where: "intron", samples: ["S1"], n_samples: 1, ev_grade: "P4", disposition: "ambiguous", disp_reasons: ["low_uniqueness"], discordant: 0, split: 1, fragments: 6, joins: [] },
        { ...engineCall(3, { tier: 5, rank: 90 }), virus: "kshv", genes: "EGFR", where: "intron", samples: ["S1"], n_samples: 1, ev_grade: "P4", disposition: "artifact", disp_reasons: ["donor_weak_only"] },
      ]),
      meta: { tier_schema: 6, annotated: true, finished: true },
      donor: { name: "screen_v5", length: 137969, genes: [], contigs },
      samples: [{ name: "S1", stage: "done", sequenced: 1e6, tiers: { 1: 1, 5: 2 } }, { name: "S2", stage: "done", sequenced: 1e6, tiers: { 1: 1 } }],
    });

    // U1: non-split hybrid pair wording in evidenceBalance
    const bal2 = l1.evidenceBalance(l1.TRANSFERS.find(t => t.id === 2));
    const pairRow = bal2.rows.find(r => r.id === "pairs");
    assert.ok(pairRow && pairRow.againstText.includes("non-split hybrid pair") && !pairRow.againstText.includes("spanning pair"), `U1 pairs check: ${pairRow?.againstText}`);

    // U4 + U5: multi-select Verdict + animated .choice-sub Reason row on multi-verdict non-pass
    const rcMulti = l1.reasonChips({ disp: "ambiguous,artifact" });
    assert.equal(rcMulti?.attrs?.class, "choice-sub", "U5 reasonChips wrapped in animated .choice-sub");
    assert.ok(rcMulti.textContent.includes("Multi-mapping") && rcMulti.textContent.includes("Weak donor reads"), "U4 reasonChips shows combined non-Pass reasons");
    assert.equal(l1.reasonChips({}), null, "reasonChips hidden on default Pass");

    // U8-js: drawSketch renders bars when joins=[] and hybrid=0 but fragments/chimeric > 0
    const skHost = new StrictN("div");
    skHost.clientWidth = 600;
    const skRes = l1.drawSketch(skHost, { chr: "chr1", start: 100, stop: 300, donor: "kshv", joins: [], pairs: [], hybrid: 0, chimeric: 1, fragments: 6, crossing: 6 });
    assert.ok(skRes && skHost.findAll(n => n.tag === "svg").length >= 2, "U8-js drawSketch draws summary bars when joins & hybrid are empty");

    // L4-3: drawCohortDonorMatrix filtered by sample=S1 does NOT paint counts onto S2
    const cmHost = new StrictN("div");
    cmHost.clientWidth = 700;
    l1.overviewState.groupBy = "sample";
    l1.drawCohortDonorMatrix(cmHost, l1.tidy({ sample: "S1" }), l1.select({ sample: "S1" }), () => {});
    const cmRows = cmHost.findAll(n => n.tag === "tr").filter(tr => tr.children[0]?.tag === "th" && tr.children[0]?.attrs?.scope === "row");
    const s2Row = cmRows.find(tr => tr.children[0].textContent.includes("S2"));
    assert.ok(s2Row && s2Row.findAll(n => n.tag === "a" && (n.attrs.class ?? "").includes("joined")).length === 0, "L4-3: S2 row has zero joined cells when filtered by sample=S1");

    // L4-10: V4 bestEvVal sorts Ambiguous (rank 20) ahead of Artifact (rank 90), and viewSample drops T1/T5 leak
    assert.ok(l1.bestEvVal([l1.TRANSFERS.find(t => t.id === 2)], 5) < l1.bestEvVal([l1.TRANSFERS.find(t => t.id === 3)], 5), "L4-10: V4 bestEvVal sorts by rank");
    const vsTxt = l1.viewSample({ args: ["S1"], query: new URLSearchParams() }).node.textContent;
    assert.ok(vsTxt.includes("Pass (P1)") && vsTxt.includes("Non-pass") && !/\b1 T1\b/.test(vsTxt), `L4-10: viewSample uses V4 single-sample labels: ${vsTxt}`);

    // L4-14: seriesStep cache key updates when readings array tail changes
    const sA = [{ t: 0 }, { t: 10 }, { t: 20 }], sB = [{ t: 0 }, { t: 10 }, { t: 20 }], sC = [{ t: 0 }, { t: 30 }, { t: 60 }];
    assert.equal(l1.seriesStep(sA), 10);
    assert.equal(l1.seriesStep(sB), 10);
    assert.equal(l1.seriesStep(sC), 30);
  });

  runL1("Loop 5 regressions (L5-6..L5-14: #2871 sketch/donor label, U6 accuracy, V4 leaks, tabindex, copy)", () => {
    const contigs = [{ name: "DF000002471", label: "DF000002471", kind: "foreign_euk_te", length: 5000, info: { Family: "ERV1", Name: "ERV1-N5", Organism: "Danio rerio" } }];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 3, rank: 3 }), virus: "DF000002471", genes: "TP53", where: "intron", samples: ["S1"], n_samples: 1, ev_grade: "P3", disposition: "pass", disp_reasons: [], flags: [] },
        { ...engineCall(2, { tier: 5, rank: 20 }), virus: "DF000002471", genes: "MYC", where: "intron", samples: ["S1"], n_samples: 1, ev_grade: "P4", disposition: "ambiguous", disp_reasons: ["low_uniqueness"], discordant: 0, split: 1, fragments: 6, joins: [] },
      ]),
      meta: { tier_schema: 6, annotated: true, finished: true },
      donor: { name: "screen_v5", length: 5000, genes: [], contigs },
      samples: [{ name: "S1", stage: "done", sequenced: 1e6, tiers: { 3: 1, 5: 1 } }],
    });

    // L5-6: #2871 sketch legend says "crossing pairs (positions not stored)" when hybrid=0 and uses donorShortLabel (not raw DF000002471)
    const lgZero = l1.readsLegend({ donor: "DF000002471", chr: "chr1", hybrid: 0 }, "sketch", { hasHollow: true });
    assert.ok(lgZero.textContent.includes("crossing (counts only)") && !lgZero.textContent.includes("hybrid (counts only)"), `L5-6 legend hybrid=0: ${lgZero.textContent}`);
    const lgHyb = l1.readsLegend({ donor: "DF000002471", chr: "chr1", hybrid: 2 }, "sketch", { hasHollow: true });
    assert.ok(lgHyb.textContent.includes("hybrid (counts only)"), `L5-6 legend hybrid>0: ${lgHyb.textContent}`);
    const skHost = new StrictN("div"); skHost.clientWidth = 600;
    l1.drawSketch(skHost, { chr: "chr1", start: 100, stop: 300, donor: "DF000002471", joins: [], pairs: [], hybrid: 0, chimeric: 1, fragments: 6, crossing: 6 });
    assert.ok(!skHost.textContent.includes("DF000002471"), `L5-6 genomeHead uses donorShortLabel: ${skHost.textContent}`);

    // L5-7: U6 tooltip accuracy against rank.py
    assert.ok(l1.reasonTip("donor_absent")[1].includes("≥6 frags outnumber") && l1.reasonTip("donor_weak_only")[1].includes(">10× short"));
    assert.ok(l1.reasonTip("short_overhang_sub28")[1].includes("<22 unique bp") && l1.reasonTip("clipped_mates_any")[1].includes("≥55%"));
    assert.ok(l1.reasonTip("gen_masked_patch")[1].includes("≤1 hybrid") && l1.reasonTip("kitome_demoted")[1].includes("Background screen"));
    assert.ok(l1.evTip("P1")[2].includes("non-viral") && l1.evTip("P3")[2].includes("if clean") && l1.evTip("P4")[1].includes("<2 split"));

    // L5-10: checklistOf step 7 judges V4 P3 Pass with >=6 floor (not "Not judged by engine")
    const t1 = l1.TRANSFERS.find(t => t.id === 1);
    const chkP3 = l1.checklistOf(t1, t1.v, true);
    const dRow = chkP3.rows.find(r => r.key === "donor");
    assert.ok(dRow && dRow.state === "pass" && dRow.value.includes("≥6 frags judged"), `L5-10 checklist step 7 on V4 P3: ${JSON.stringify(dRow)}`);

    // L5-12: zero-count chip with tip has tabindex="0"
    const zChip = l1.chip("P1", { href: "#/insertions?ev=P1", count: 0, tip: l1.evTip("P1") });
    assert.equal(zChip.attrs.tabindex, "0", "L5-12: zero-count chip with tip gets tabindex=0");

    // L5-13: default Pass view drops stale "Default: Pass" banner; levelMenu labels "Verdict" on V4; Grade stays first!
    const vIns = l1.viewInsertions({ query: new URLSearchParams("disp=artifact") }).node;
    assert.ok(!vIns.textContent.includes("Default: Pass (Grades P1–P3)"), "L5-13: stale Default: Pass banner removed");
    const choices = vIns.findAll(n => n.attrs.role === "group" && (n.attrs.class ?? "").includes("choice"));
    assert.equal(choices[0]?.attrs?.["aria-label"], "Grade", "Standing rule: Grade remains first filter row");
    const lm = l1.levelMenu({}, () => "#/samples");
    assert.ok(lm.textContent.startsWith("Verdict") && lm.textContent.includes("All verdicts") && !lm.textContent.includes("All verdicts (all 6)"), `L5-13 levelMenu: ${lm.textContent}`);

    // U9c + U9d: liveSampleMeta / liveJobTipLines, datasetProgressBlock modality tooltip, and #/samples long-read note
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { tier_schema: 6, annotated: true, finished: false },
      donor: { name: "screen_v5", length: 5000, genes: [], contigs },
      samples: [
        { name: "SRR31908007", stage: "scanning", modality: "clonal", sample_group: "primary_blood", donor_age: "68", donor_age_years: 68, study: "PRJNA1206464", wave: "Wave 3", order: 1 },
        { name: "SRR2045977", stage: "archiving", modality: "bulk", sample_group: "primary_blood", study: "PRJNA999", wave: "Wave 2", order: 2 },
      ],
    });
    assert.deepEqual([...l1.liveJobTipLines("SRR31908007", "Scanning 42% (232 of 552 slices decoded)")], [
      "SRR31908007 · Clonal · Blood/saliva",
      "Scanning 42% (232 of 552 slices decoded)",
      "Age 68 · PRJNA1206464 · Wave 3",
    ]);
    assert.deepEqual([...l1.liveJobTipLines("SRR2045977", "Archiving 64% (32 of 50 slices archived)")], [
      "SRR2045977 · Bulk WGS · Blood/saliva",
      "Archiving 64% (32 of 50 slices archived)",
      "PRJNA999 · Wave 2",
    ]);
    // Single-source-of-truth cross-surface parity: liveActivityItems matches STAGE_DEF label/color for human_align, saving, longread
    l1.setLiveStages(new Map([
      ["HA", { stage: "human_align", pct: 48, note: "240 of 500 slices aligned to hg38" }],
      ["SV", { stage: "saving", pct: 90, note: "writing CRAM" }],
      ["LR", { stage: "longread", pct: 35, note: "minimap2 (hifi)" }],
    ]));
    const uniAct = l1.liveActivityItems().active;
    same(uniAct.map(x => x.label), ["CRAM 90%", "hg38 48%", "LR 35%"], "STAGE_DEF order & labels match top bar identically");
    same(uniAct.map(x => x.col), ["var(--ok)", "var(--k-bact)", "var(--t3)"], "STAGE_DEF colors match top bar & Gantt identically");
    l1.setLiveAddons(null);
    const sNoLr = l1.viewSamples({ query: new URLSearchParams() }).node.textContent;
    assert.ok(sNoLr.includes("Short-read WGS order:") && sNoLr.includes("Run tab →"), `U9d fallback note: ${sNoLr}`);
    // Unified long-read rows inside #/samples show the single unified queue wording
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { tier_schema: 6, annotated: true, finished: false, cohort_target: 837 },
      donor: { name: "screen_v5", length: 5000, genes: [], contigs },
      samples: [
        { name: "SRR31908007", stage: "scanning", modality: "clonal", order: 1, wave: "Wave 3" },
        { name: "SRR24181842", stage: "queued", modality: "ont", order: 2, wave: "Wave 5" },
      ],
    });
    l1.setLiveAddons({ longread: { hifi: 76, ont: 94, done: 1, target: 170, roi_bams: 3, unified: true } });
    const sUnifiedLr = l1.viewSamples({ query: new URLSearchParams() }).node.textContent;
    assert.ok(sUnifiedLr.includes("Unified queue order:") && sUnifiedLr.includes("interleaved HiFi, clonal") && sUnifiedLr.includes("3 target-locus BAMs"), `Unified LR note: ${sUnifiedLr}`);
    // U9d: pollAddons refreshes #/samples when longread signature changes
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");
    assert.ok(appSrc.includes('route.name === "samples" && sig !== prevLr'), "U9d: pollAddons triggers renderSoon() on #/samples longread change");
    l1.setLiveAddons(null);
    l1.setLiveStages(new Map());
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      samples: [{ name: "S_PROF", stage: "done", profile: { human_align: [{ name: "minimap2", seconds: 120, cpu_seconds: 2800, memory_mb: 11200 }] } }],
    });
    assert.equal(l1.stepTimes().find(r => r.step === "human_align: minimap2")?.total, 120, "stepTimes surfaces human_align tool profile");

    // Loop 6 (L6-5..L6-14) + U10 regressions
    // L6-5: active & failed rows sort ahead of 24+ done rows, no fabricated 83%, clickable <a> rows
    const manySamples = [
      ...Array.from({ length: 26 }, (_, i) => ({ name: `D${i}`, stage: "done", modality: "bulk", order: i + 1, wave: "Wave 1" })),
      { name: "ACT_CALL", stage: "evidence", modality: "clonal", disease_arm: "post_chemo", donor_age: "24 years", study: "PRJNA1058953", order: 27, wave: "Wave 4" },
      { name: "ACT_SCAN", stage: "scanning", modality: "bulk", order: 28, wave: "Wave 4" },
      { name: "ACT_FAIL", stage: "failed", modality: "bulk", order: 29, wave: "Wave 4" },
      { name: "LR_ONT1", stage: "queued", modality: "ont", order: 668, wave: "Wave LR-1" },
      { name: "LR_HIFI1", stage: "queued", modality: "hifi", order: 669, wave: "Wave LR-1" },
    ];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), disposition: "pass", ev_grade: "P1", samples: ["D0"], n_samples: 1, genes: "MYC", chr: "chr8", start: 100, stop: 200, virus: "hiv1" },
      ]),
      meta: { tier_schema: 6, annotated: true, finished: false, cohort_target: 667, dataset: "lgt_ageing", enriched: true },
      donor: { name: "screen_v5", length: 5000, genes: [], contigs },
      samples: manySamples.map((s, i) => (i === 0 ? { ...s, sentinel: { status: "clean", checked: 1000 } } : s)),
      run: { usage: { seconds: 3600 }, jobs: [{ job: "scan", sample: "D0", start: 0, end: 1800, threads: 8 }] },
    });
    const stMap = new Map(manySamples.filter(s => s.stage !== "queued").map(s => [s.name, { stage: s.stage, pct: s.name === "ACT_SCAN" ? 55 : null, note: "" }]));
    l1.setLiveStages(stMap);
    const act6 = l1.liveActivityItems();
    assert.equal(act6.failed.length, 1);
    assert.equal(act6.failed[0].href, "#/sample/ACT_FAIL", "U12: failed sorts first matching top strip");
    assert.equal(act6.active.length, 2, "U12/L6-5: shows ONLY active rows (zero green done rows)");
    assert.equal(act6.active[0].href, "#/sample/ACT_CALL", "U12/L6-5: active evidence sorts first among active");
    assert.ok(!act6.active[0].label.includes("83%") && act6.active[0].label.includes("calling"), `L6-5: no fabricated 83%, shows stage word (${act6.active[0].label})`);
    assert.equal(act6.active[1].href, "#/sample/ACT_SCAN", "U12/L6-5: active scanning sorts second among active");

    // Unified queue: isLrSample still classifies modalities & cohortPaceBlock tracks unified cohort progress
    assert.equal(l1.isLrSample(manySamples[0]), false);
    assert.equal(l1.isLrSample(manySamples[29]), true);
    const pace6 = l1.cohortPaceBlock({ seconds: 3600 }, []);
    assert.ok(pace6.textContent.includes("Cohort progress") && pace6.textContent.includes("26 / 667 WGS+LR") && pace6.textContent.includes("2 left") && pace6.textContent.includes("Cohort ETA (/667)"), `L6-6/L9-5 cohortPaceBlock: ${pace6.textContent}`);

    // L6-9 + L6-12: post-chemo arm & "24 years" stripped in liveJobTipLines; sampleDonorFacts shows Arm: post-chemo
    const cheTip = [...l1.liveJobTipLines("ACT_CALL", "Calling")];
    assert.ok(cheTip[0].includes("post-chemo") && cheTip[2].includes("Age 24") && !cheTip[2].includes("24 years"), `L6-9/L6-12 tip: ${cheTip.join(" | ")}`);
    assert.ok(l1.sampleDonorFacts(manySamples[26]).includes("Arm: post-chemo"), "L6-9: sampleDonorFacts surfaces Arm: post-chemo");

    // L6-11 + U10: td .dtag nowrap, .ctx-ont distinct violet class, Bulk WGS pill on #/samples, non-redundant facts, study-badge tabindex="0"
    const cssSrc6 = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.match(cssSrc6, /td\s+\.dtag\s*\{[^}]*white-space:\s*nowrap/, "L6-11: td .dtag nowrap");
    assert.match(cssSrc6, /\.dtag\.ctx-ont\s*\{[^}]*--k-shared/, "U10: .dtag.ctx-ont uses --k-shared");
    const bulkPillDefault = l1.sampleModalityTag(manySamples[0]);
    const bulkPillShown = l1.sampleModalityTag(manySamples[0], { showBulk: true });
    const ontPill = l1.sampleModalityTag(manySamples[29], { showBulk: true });
    assert.equal(bulkPillDefault, null, "U10: default sampleModalityTag stays null for bulk (Overview clean)");
    assert.ok(bulkPillShown && bulkPillShown.textContent === "Bulk WGS" && bulkPillShown.attrs.class.includes("muted"), "U10: {showBulk:true} renders Bulk WGS muted pill");
    assert.ok(ontPill && ontPill.textContent === "ONT" && ontPill.attrs.class.includes("ctx-ont"), "U10: ONT uses distinct .ctx-ont class");
    assert.ok(!l1.sampleDonorFacts(manySamples[26], { showMod: false }).includes("Modality:"), "U10: {showMod:false} omits redundant Modality text");
    assert.ok(l1.sampleDonorFacts(manySamples[26]).includes("Modality: Clonal"), "U10: default sampleDonorFacts keeps Modality for tooltips");
    const vs6 = l1.viewSamples({ query: new URLSearchParams() }).node;
    assert.ok(vs6.textContent.includes("Bulk WGS") && vs6.textContent.includes("Background: 1/26"), `U10/L6-13 viewSamples: ${vs6.textContent.slice(0, 350)}`);
    assert.ok(vs6.findAll(n => (n.attrs.class ?? "").includes("study-badge") && n.tag === "span").every(n => n.attrs.tabindex === "0"), "L6-11: span.study-badge is keyboard focusable");

    // L6-12: V4 secondary views use sTierWord / evTag (zero "Tier 1 · Complete" leaks)
    assert.ok(!l1.geneHoverLines("MYC").join("\n").includes("Tier 1 · Complete"), `L6-12 geneHoverLines: ${l1.geneHoverLines("MYC")}`);
    assert.ok(!l1.donorTable([{ pos: 10, contig: "hiv1", flank: "L", orientation: "+", fragments: 5, tier: 1, transfer: 1 }]).rows[0][5].includes("Tier 1 · Complete"), "L6-12 donorTable uses evTag on V4");

    // L6-13 + L7-11: out_enriched snapshot distinction on datasetLine & addonsBlock (../out/ gated on http + /out_enriched/)
    const dlTxt = l1.datasetLine().textContent;
    assert.ok(dlTxt.includes("(offline add-on pass)") && !dlTxt.includes("Enriched") && dlTxt.includes("26 / 667 samples (29 short-read · 2 HiFi/ONT)"), `L6-6/L6-13 datasetLine: ${dlTxt}`);
    const adMock = { longread: { target: 175, hifi: 73, ont: 100, done: 0 }, archive: { crams: 18, cram_gb: 12, screened: 18 }, enriched: { ready: true } };
    l1.setLoc("file:", "/C:/wallaby/outputs/lgt_ageing/out_enriched/index.html");
    const abFile = l1.addonsBlock(adMock);
    assert.ok(abFile.textContent.includes("Offline-enriched snapshot") && !abFile.textContent.includes("Open live report →"), `L7-11 file:// hides ../out/: ${abFile.textContent}`);
    l1.setLoc("http:", "/lgt_ageing/out_enriched/index.html");
    const abHttp = l1.addonsBlock(adMock);
    assert.ok(abHttp.textContent.includes("Offline-enriched snapshot") && abHttp.textContent.includes("Open live report →"), `L7-11 http out_enriched shows ../out/: ${abHttp.textContent}`);
    l1.setLoc("http:", "/lgt_ageing/out/");

    // L6-14: Methods & Ageing copy polish
    assert.ok(l1.viewHelp({ query: new URLSearchParams() }).node.textContent.includes("Pass, clonal Ambiguous & held"), "L6-14/L9-15 Methods Pass, clonal Ambiguous & held");

    // Loop 7 regressions (L7-8..L7-14)
    // L7-9: sensitivity_only role + ageSensCard + Section 2 quarantined pointer
    same([...l1.ROLE_L.sensitivity_only], ["Sensitivity arm", "warn"]);
    const ag7 = {
      schema_version: 2,
      verdict: { status: "gathering_power", qa_status: "gathering_power", qb_status: "gathering_power", qa_headline: "G", qb_headline: "G" },
      calibration: { passed: true, viral_pos_ctrl_ok: true, mei_scope: "longread_pending", neg_ctrl_raw_k: 0 },
      kpis: { n_eff_70: 6.2, n_eff_70_target: 600, foreign_k: 0, ub95_70_lethal_adj: 0.569 },
      funnel: [10, 2, 0, 0, 0],
      study_coverage: [{ study: "PRJNA1058953", tissue: "PBSC", modality: "clonal", role: "sensitivity_only", n_donors: 5, n_done: 0, n_plan: 113, age_min: 20, age_max: 70, done_ages: [], confounds: ["disease_arm"] }],
      sensitivity: {
        quarantined_samples_plan: 220, quarantined_samples_done: 0,
        non_normal_arms: [{ disease_arm: "post_chemo", study: "PRJNA1058953", modality: "clonal", n_samples_done: 0, n_samples_plan: 113, n_donors: 5, n_eff_70: 0, foreign_k: 0, ub95_70_lethal_adj: null }],
        all_arms_kpis: { n_eff_70: 6.2, foreign_k: 0, ub95_70_lethal_adj: 0.569 },
      },
      mechanism_matrix: { rows: ["canonical_te"], cols: ["virus"], all: [[1]], young: [[0]], old: [[1]] },
      power_curve: { points: [{ n_eff_70: 6.2, ub95_70_lethal_adj: 0.569 }], target: { n_eff_70: 600, ub95_70_lethal_adj: 0.005 } },
    };
    l1.adopt({ ...documentOf(NEW_LEGEND, []), samples: [{ name: "S1", stage: "done", donor_age_years: 65, modality: "clonal" }], ageing: ag7 });
    l1.clearDraws();
    const va7 = l1.viewAgeing({ query: new URLSearchParams() }).node;
    for (const n of va7.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    assert.ok(va7.textContent.includes("0/220 quarantined") && va7.textContent.includes("Quarantined non-normal & disease arms") && va7.textContent.includes("Post chemo") && va7.textContent.includes("Sensitivity arm"), "L7-9: ageSensCard + swimlane pointer + Sensitivity arm role");

    // L7-10: donorTrack spliced E1^E4 outside narrow exons, right-edge E6/E7 left-fallback, dynamic left for 5,346×
    const hpvHost = new StrictN("div"); hpvHost.clientWidth = 390;
    const hpvContig = {
      name: "NC_001526.4", label: "HPV16", length: 7906, circular: true,
      genes: [
        { name: "E1^E4", start: 865, end: 3619, parts: [[865, 880], [3358, 3619]], spliced: true, strand: "+" },
        { name: "E6", start: 7100, end: 7550, strand: "+" },
        { name: "E7", start: 7560, end: 7850, strand: "+" },
      ],
    };
    l1.donorTrack(hpvHost, { contig: hpvContig, depth: { bin: 50, mean: [5346, 1200, 50] }, arrows: true, lanes: 6 });
    const dtTexts = hpvHost.findAll(n => n.tag === "text");
    const dMaxT = dtTexts.find(t => t.textContent === "5,346×");
    assert.ok(dMaxT && Number(dMaxT.attrs.x) >= 48, `L7-10 dynamic left for 5,346×: x=${dMaxT?.attrs?.x}`);
    const e1e4 = dtTexts.find(t => t.textContent === "E1^E4");
    assert.ok(e1e4 && e1e4.attrs["text-anchor"] !== "middle", `L7-10 spliced E1^E4 not centered inside narrow exon: anchor=${e1e4?.attrs?.["text-anchor"]}`);
    const e7 = dtTexts.find(t => t.textContent === "E7");
    assert.ok(e7 && e7.attrs["text-anchor"] === "end", `L7-10 right-edge E7 uses left fallback: ${e7?.attrs?.["text-anchor"]}`);

    // L7-11: shortDonorAge strips "years" & "yrs"
    assert.equal(l1.shortDonorAge({ donor_age: "25 years" }), "25");
    assert.equal(l1.shortDonorAge({ donor_age: "61 yrs" }), "61");
    assert.equal(l1.sampleDonorFacts({ donor_age: "61 yrs" }), "Age 61");

    // L7-12 & L7-13: sentinelBlock singular/spaces/risk, viewQualityOf Strong RPM & LR reads, donorKindBar tabindex, unjoinedNote no double colon, evTag in geneHoverLines, band prefix, GLOSSARY terms
    const senNode = l1.sentinelBlock({ name: "S1", sentinel: { status: "kitome_mod", checked: 1000, unexpected: [{ sp: "arthropod_vector", reads: 1, frac: 0.00002, risk: "low" }], expected: [] } });
    assert.ok(senNode.textContent.includes("arthropod vector") && senNode.textContent.includes("1 read (") && !senNode.textContent.includes("1 reads") && senNode.textContent.includes("low contam. risk"), `L7-12 sentinelBlock: ${senNode.textContent}`);
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 2 }), id: 1, rank: 1, disposition: "pass", ev_grade: "P2", virus: "hhv6", genes: "MYC", where: "intron", samples: ["LR1"], n_samples: 1 },
        { ...engineCall(2, { tier: 5 }), id: 2, rank: 2, disposition: "artifact", ev_grade: "P4", virus: "hhv6", genes: "MYC", where: "intron", samples: ["LR1"], n_samples: 1 },
      ]),
      meta: { tier_schema: 5, v4_schema: true, annotated: true, finished: true, graded: true },
      donor: { name: "p", length: 5000, contigs: [
        { name: "hhv6", label: "HHV-6B", kind: "virus", length: 5000, genes: [], info: {} },
        { name: "bact1", label: "IS1", kind: "bacterial_mge", length: 1000, genes: [], info: {} },
      ] },
      samples: [{ name: "LR1", stage: "done", modality: "hifi", sequenced: 500000, donor_pairs: 120, viral_fraction: 0.00024, q30: 0.95, duplication: 0.01, alone: 2, read_length: 15000, estimated_depth_x: 30 }],
      screen: { donors: [{ name: "hhv6", label: "HHV-6B", kind: "virus", length: 5000 }], cells: [{ sample: "LR1", donor: "hhv6", reads: 40, per_million: 80 }] },
      genes_info: { MYC: { name: "MYC proto-oncogene", type: "protein-coding", location: "8q24.21" } },
    });
    const qoLr = l1.viewQualityOf({ args: ["LR1"], query: new URLSearchParams() }).node;
    assert.ok(qoLr.textContent.includes("Screened donor RPM") && qoLr.textContent.includes("All donor reads") && qoLr.textContent.includes("Total reads") && qoLr.textContent.includes("2 total"), `L7-12 viewQualityOf LR: ${qoLr.textContent.slice(0, 450)}`);
    const kb = l1.donorKindBar({ kind: "" }, x => `#${x.kind}`, k => (k === "virus" ? 1 : 0), k => `tip ${k}`);
    assert.ok(kb.findAll(n => n.tag === "span" && (n.attrs.class ?? "").includes("zero") && n.attrs.tabindex === "0").length >= 1, "L7-13 zero donorKindBar chip has tabindex=0");
    const kbAct = l1.donorKindBar({ kind: "virus" }, x => `#${x.kind}`, k => (k === "virus" ? 2 : 1), k => `tip ${k}`);
    assert.ok(kbAct.findAll(n => n.tag === "a" && n.attrs["data-val"] === "virus").length === 1, "L6: donorKindBar emits data-val on active chip");
    assert.ok(l1.geneHoverLines("MYC").some(l => l.includes("P2 · Pass")), `L7-13 geneHoverLines uses V4 evTag: ${l1.geneHoverLines("MYC")}`);
    const vg7 = l1.viewGene({ args: ["MYC"], query: new URLSearchParams() }).node;
    assert.ok(vg7.textContent.includes("band 8q24.21"), `L7-13 viewGene band prefix: ${vg7.textContent.slice(0, 200)}`);
    assert.ok(l1.GLOSSARY.tsd && l1.GLOSSARY.numt && l1.GLOSSARY.kitome, "L7-13 GLOSSARY includes tsd/numt/kitome");
    const vd7 = l1.viewDonor({ args: ["hhv6"], query: new URLSearchParams() }).node;
    assert.ok(!vd7.textContent.includes(": look-alike:"), "L7-13 no double colon on HHV-6");
    assert.ok(l1.viewHelp({ query: new URLSearchParams() }).node.textContent.includes("200k-read probe") && l1.viewHelp({ query: new URLSearchParams() }).node.textContent.includes("2-Axis"), "L7-13 Methods copy polish");

    l1.setLiveStages(new Map());
  });
  runL1("Loop 8 UI, budget, mobile, filter, watchlist, accessibility & clarity regressions (L8-7..L8-16)", () => {
    const cssSrc = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");

    // L8-7: unified dom() supports class shorthand on s() and h(), viewTitle helper, merged overview CSS
    const ln = l1.s("line.grid.axis", { x1: 0, x2: 10 });
    assert.equal(ln.tag, "line");
    assert.equal(ln.attrs.class, "grid axis");
    const vt = l1.viewTitle("Hello");
    assert.equal(vt.tag, "h1");
    assert.equal(vt.attrs.id, "view-title");
    assert.equal(vt.attrs.tabindex, "-1");
    assert.match(cssSrc, /\.overview-head,\s*\.overview-tools\s*\{/, "L8-7: merged .overview-head, .overview-tools");

    // L8-8, L8-9, L8-10, L8-14 CSS & app.js guards
    assert.match(cssSrc, /@media \(max-width: 860px\)[\s\S]*\.suggest\s*\{\s*position:\s*fixed;\s*left:\s*16px;\s*right:\s*16px;\s*top:\s*52px;\s*width:\s*auto;/, "L8-8: mobile fixed .suggest");
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.rcount\s*\{[^}]*flex-wrap:\s*wrap/, "L8-10: mobile .rcount wraps");
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.ev-bal tbody th\s*\{\s*width:\s*92px;\s*white-space:\s*normal;/, "L8-10: mobile .ev-bal tbody th");
    assert.match(cssSrc, /svg :focus-visible\s*\{\s*outline:\s*2px solid var\(--link\)/, "L8-14: svg :focus-visible");
    assert.ok(appSrc.includes('search: ({ query }) => listHref({ q: query.get("q") ?? "", tier: "all" })'), "L8-8: MOVED search alias");
    assert.ok(appSrc.includes("press Enter to search all calls"), "L8-15: autocomplete Enter hint");
    assert.ok(appSrc.includes("Freeze running containers in place"), "L8-16: Pause tooltip");

    // L8-8, L8-11, L8-12, L8-13, L8-15, L8-16 model/filter/search/views
    const contigs = [
      { name: "chr1_yeast", label: "chr1 yeast", kind: "euk_microbe_diet", length: 5000, genes: [], info: {} },
      { name: "HAdV5", label: "HAdV-5", kind: "virus", length: 35000, genes: [], info: {} },
    ];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 1 }), id: 1, chr: "chr1", start: 1000, stop: 1200, virus: "HAdV5", genes: "TP53", where: "exon", samples: ["S1"], n_samples: 1, fragments: 10, ev_grade: "P1", ev_sub: "P1b", disposition: "pass", disp_reasons: [], log10_e: -18.5, log10_e_cohort: -16.2, coh_sig: true, both_flanks: true },
        { ...engineCall(2, { tier: 5 }), id: 2, chr: "chr2", start: 2000, stop: 2200, virus: "HAdV5", genes: "MYC", where: "intron", samples: ["S1"], n_samples: 1, fragments: 25, ev_grade: "P4", ev_sub: "P4", disposition: "artifact", disp_reasons: ["donor_weak_only"], proof_gap: "reach_lt_35", log10_e: -0.4, log10_e_cohort: 0.2, coh_sig: false },
        { ...engineCall(3, { tier: 5 }), id: 3, chr: "chr3", start: 3000, stop: 3200, virus: "HAdV5", genes: "BRCA1", where: "intron", samples: ["S1"], n_samples: 1, fragments: 50, ev_grade: "P2", ev_sub: "P2", disposition: "ambiguous", disp_reasons: ["known_human_te_site"], log10_e: -9.1, log10_e_cohort: -7.1, coh_sig: true },
      ]),
      meta: { tier_schema: 5, v4_schema: true, annotated: true, finished: false, graded: true },
      recipient: { name: "hg38", chromosomes: [["chr1", 248956422], ["chr2", 242193529], ["chr3", 198295559]] },
      donor: { name: "screen_v5", length: 40000, contigs },
      samples: [
        { name: "S1", stage: "done", modality: "bulk", sequenced: 1000000, donor_pairs: 100 },
        { name: "LR1", stage: "queued", modality: "hifi" },
      ],
    });

    // L8-8 + L8-15 search: bare chr1 matches human Chromosome first; region includes stop coord
    const chrRes = l1.searchAll("chr1");
    assert.equal(chrRes[0].kind, "Chromosome");
    assert.equal(chrRes[0].label, "chr1");
    const regRes = l1.searchAll("chr1:50000-60000");
    assert.ok(regRes.some(x => x.kind === "Place" && x.label.includes("50,000") && x.label.includes("60,000")), `L8-15 stop coord: ${JSON.stringify(regRes)}`);

    // L8-11: tidy clears reason when disp only selects pass; without(f, "disp") clears reason
    assert.equal(l1.tidy({ disp: "pass", reason: "donor_weak_only" }).reason, "", "L8-11: tidy clears reason on disp=pass");
    assert.equal(l1.tidy({ disp: "", reason: "donor_weak_only" }).reason, "", "L8-11: tidy clears reason on default pass");
    assert.equal(l1.tidy({ disp: "artifact", reason: "donor_weak_only" }).reason, "donor_weak_only", "L8-11: keeps reason on artifact");
    assert.equal(l1.without(l1.tidy({ disp: "artifact", reason: "donor_weak_only" }), "disp").reason, "", "L8-11: without(disp) clears reason");

    // L8-12: watchlist sort pinning + Watching N pill
    l1.watch.names = ["TP53"];
    const tbl = l1.insertionsTable({ disp: "all", ev: "all" });
    const fragBtn = tbl.findAll(n => n.tag === "button" && n.attrs["data-key"] === "insertions-sort-pairs")[0];
    assert.ok(fragBtn, "L8-12 sort button exists");
    fragBtn.attrs.onclick?.();
    let bodyIds = tbl.findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr").map(tr => Number(tr.attrs["data-id"]));
    assert.equal(bodyIds[0], 1, `L8-12 watched TP53 stays pinned on descending sort: ${bodyIds}`);
    fragBtn.attrs.onclick?.();
    bodyIds = tbl.findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr").map(tr => Number(tr.attrs["data-id"]));
    assert.equal(bodyIds[0], 1, `L8-12 watched TP53 stays pinned on ascending sort: ${bodyIds}`);
    const lh = l1.listHead({ disp: "all" });
    assert.ok(lh.textContent.includes("Watching 1"), `L8-12 Watching pill shown: ${lh.textContent}`);
    l1.watch.names = [];

    // L8-13: EV_DEF.P1a/P1b, clean end-joining (NHEJ), no duplicate P4 / Why not Pass repetition
    assert.ok(l1.EV_DEF.P1 && l1.EV_DEF.P1a && l1.EV_DEF.P1b, "L8-13 EV_DEF has P1/P1a/P1b");
    assert.ok(l1.verdictWhy(l1.TRANSFERS[0]).includes("clean end-joining (NHEJ)"), `L8-13 P1b NHEJ: ${l1.verdictWhy(l1.TRANSFERS[0])}`);
    const v2Why = l1.verdictWhy(l1.TRANSFERS[1]);
    assert.ok(!v2Why.includes("physical grade P4"), `L8-13 no duplicate physical grade P4: ${v2Why}`);
    const v2Node = l1.verdict(l1.TRANSFERS[1]);
    assert.ok(!v2Node.textContent.includes("Why not Pass:"), `L8-13 no duplicate Why not Pass rail chip: ${v2Node.textContent}`);

    // L8-15: noInsertions grammar "0 Pass calls for ..."
    const empty0 = l1.noInsertions({ disp: "pass", gene: "NONEXISTENT" });
    assert.ok(empty0.textContent.includes("0 Pass calls for gene NONEXISTENT"), `L8-15 empty grammar: ${empty0.textContent}`);

    // L8-16: CSV includes log10_e & keeps fit_only_here; runSub shows WGS + LR; ageSensCard maps ulms -> ULMS (sarcoma)
    const csvLines = l1.insertionsCsv(l1.TRANSFERS).trim().split("\n");
    const hdr = csvLines[0].split(",");
    assert.ok(hdr.includes("log10_e") && hdr.includes("fit_only_here"), `L8-16 CSV columns: ${csvLines[0]}`);
    assert.equal(csvLines[1].split(",")[hdr.indexOf("log10_e")], "-18.5");
    assert.ok(l1.runSub({}, false).includes("1 WGS + 1 LR"), `L8-16 runSub: ${l1.runSub({}, false)}`);
    const sc = l1.ageSensCard({
      sensitivity: {
        quarantined_samples_plan: 10, quarantined_samples_done: 2,
        non_normal_arms: [{ disease_arm: "ulms", study: "PRJNA1", modality: "clonal", n_donors: 2, n_samples_done: 2, n_samples_plan: 10, n_eff_70: 1.5, foreign_k: 0, ub95_70_lethal_adj: 2.0 }],
        all_arms_kpis: { n_eff_70: 5.0, foreign_k: 0, ub95_70_lethal_adj: 0.7 },
      },
    });
    assert.ok(sc.textContent.includes("ULMS (sarcoma)") && sc.textContent.includes("primary healthy results") && sc.textContent.includes("combined healthy + quarantined"), `L8-16 ageSensCard: ${sc.textContent}`);
  });

  runL1("Loop 9 budget, contrast, sample partition, betterT, Gantt, mobile & clarity regressions (L9-1, L9-5..L9-7, L9-12..L9-15)", () => {
    const cssSrc = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    const appSrc = readFileSync(join(root, "wallaby/site/app.js"), "utf8");

    // L9-1: SVG/UI helpers, automatic button type="button", CSS --b1/--b2 & grouped tabular-nums
    assert.equal(l1.h("button.btn", "Go").attrs.type, "button", "L9-1: dom() defaults <button> to type='button'");
    assert.equal(l1.h("button", { type: "submit" }, "Go").attrs.type, "submit", "L9-1: explicit type overrides button default");
    assert.equal(l1.sLine(1, 2, 3, 4, { stroke: "red" }).attrs.x2, "3");
    assert.equal(l1.sAxis(0, 5, 10, 5).attrs.class, "axis");
    assert.equal(l1.sRect(1, 2, 30, 40).attrs.width, "30");
    assert.equal(l1.sText(5, 6, "hi").textContent, "hi");
    assert.equal(l1.sNum(5, 6, "42").attrs.class, "num");
    assert.equal(l1.pNote("n").attrs.class, "note");
    assert.equal(l1.sMuted("m").attrs.class, "muted");
    assert.equal(l1.joinDot("a", "", null, "b"), "a · b");
    assert.ok(cssSrc.includes("--b1: 1px solid var(--line);") && cssSrc.includes("--b2: 1px solid var(--line-2);"), "L9-1: CSS --b1/--b2 vars");
    assert.equal((cssSrc.match(/font-variant-numeric/g) ?? []).length, 1, "L9-1: all tabular-nums rules coalesced into 1");
    assert.match(cssSrc, /\.row,\s*\.ways,\s*\.seqtools \.line\s*\{\s*display:\s*flex;/, "L9-1: .row/.ways/.seqtools .line keeps display:flex (not main)");
    assert.doesNotMatch(cssSrc, /\.row,\s*\.ways,\s*main\b/, "L9-1: .row/.ways never merged into main");
    assert.match(cssSrc, /\.pagehead,\s*\.stepper,\s*\.overview-foot\s*\{\s*display:\s*flex;[^}]*justify-content:\s*space-between;/, "L9-1: .pagehead/.stepper/.overview-foot keeps justify-content:space-between");

    // L9-5: top banner drops hardcoded " WGS"; cohortPaceBlock switches to WGS+LR when LR present
    assert.ok(!appSrc.includes("WGS done") && !appSrc.includes('? " WGS" : ""'), "L9-5: app.js drops hardcoded WGS label");

    // L9-6 & L9-14 CSS: shared .ds-prog-track>i opacity .3; dead #/run progress CSS removed; mobile .choice mask + .tabs a 12px/3px
    assert.match(cssSrc, /\.ds-prog-track>i\{[^}]*opacity:\.3/, "L9-6: .ds-prog-track>i opacity .3");
    assert.ok(!cssSrc.includes(".ds-prog-grid") && !cssSrc.includes(".ds-prog-pct"), "removed #/run progress-grid CSS");
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.choice \{[^}]*mask-image:\s*linear-gradient\(/, "L9-14: mobile .choice fade mask");
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.choice-sub > \.choice \{[^}]*mask-image:\s*none/, "L9-14: wrapped .choice resets mask-image");
    assert.match(cssSrc, /@media \(max-width: 480px\)[\s\S]*\.tabs a \{ padding-inline: 3px; font-size: 12px; \}/, "L9-14: <=480px .tabs a unclipped");

    // L9-6 + L9-7 + L9-12 + L9-13 + L9-14 + L9-15 DOM behavior
    const contigs = [{ name: "HAdV5", label: "HAdV-5", kind: "virus", length: 35000, genes: [], info: {} }];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        { ...engineCall(1, { tier: 5 }), id: 1, virus: "HAdV5", genes: "APOBEC3B", where: "intron", samples: ["S_DONE"], n_samples: 1, fragments: 5, ev_grade: "P2", disposition: "ambiguous", disp_reasons: ["low_uniqueness"] },
        { ...engineCall(2, { tier: 5 }), id: 2, virus: "HAdV5", genes: "APOBEC3B", where: "intron", samples: ["S_DONE"], n_samples: 1, fragments: 80, ev_grade: "P4", disposition: "artifact", disp_reasons: ["donor_weak_only"] },
      ]),
      meta: { tier_schema: 6, v4_schema: true, annotated: true, finished: false, cohort_target: 837, machine: { cpus: 32, memory_gb: 52.6 } },
      donor: { name: "screen_v5", length: 35000, genes: [], contigs },
      samples: [
        { name: "S_DONE", stage: "done", modality: "bulk", sequenced: 1e6 },
        { name: "S_LR", stage: "longread", modality: "ont" },
        { name: "S_HA", stage: "human_align", modality: "bulk" },
        { name: "S_SV", stage: "saving", modality: "bulk" },
        { name: "S_QDL", stage: "reading", note: "waiting for disk", modality: "bulk" },
        { name: "S_WAIT", stage: "queued", modality: "hifi" },
      ],
      run: { threads: 32, memory_gb: 42, memory_limit_gb: 47.2, scan_threads: 5, usage: { seconds: 3600 }, jobs: [], telemetry: [] },
    });
    l1.setLiveStages(new Map([
      ["S_DONE", { stage: "done" }],
      ["S_LR", { stage: "longread", note: "minimap2 (ont)" }],
      ["S_HA", { stage: "human_align", pct: 40, note: "aligning" }],
      ["S_SV", { stage: "saving", pct: 80, note: "saving" }],
      ["S_QDL", { stage: "reading", note: "waiting for disk" }],
      ["S_WAIT", { stage: "queued" }],
    ]));

    // L9-6: indeterminate active longread flagged via liveActivityItems; #/run omits #dataset-progress
    const lrAct = l1.liveActivityItems().active.find(x => x.name === "S_LR");
    assert.ok(lrAct && lrAct.ind && lrAct.fillPct === 100, `L9-6 ind item: ${JSON.stringify(lrAct)}`);
    const vr9 = l1.viewRun().node;
    assert.equal(vr9.findAll(n => n.attrs.id === "dataset-progress").length, 0, "Active sample progress removed from viewRun");

    // L9-7: Processed(1) + Running(3: LR/HA/SV) + Queued(2: QDL/WAIT) === All(6) & matches ?status=running rows
    const vsAll = l1.viewSamples({ query: new URLSearchParams() }).node;
    const statusChips = vsAll.findAll(n => n.attrs.role === "group" && n.attrs["aria-label"] === "Processing status")[0].textContent;
    assert.ok(statusChips.includes("All 6") && statusChips.includes("Processed 1") && statusChips.includes("Running 3") && statusChips.includes("Queued 2"), `L9-7 status chips: ${statusChips}`);
    const vsRun = l1.viewSamples({ query: new URLSearchParams("status=running") }).node;
    const runRows = vsRun.findAll(n => n.tag === "tbody")[0].findAll(n => n.tag === "tr");
    assert.equal(runRows.length, 3, `L9-7 ?status=running renders exact 3 rows matching Running chip`);

    // L9-12: betterT keeps P2 (5 frags) over P4 (80 frags) within tier 5
    const hmHost9 = new StrictN("div");
    l1.drawGeneDonorHeatmap(hmHost9, l1.tidy({ disp: "all", ev: "all" }), l1.TRANSFERS, () => {}, { preview: false, state: { donorMode: "donor", donorLimit: 10, geneLimit: "20" } });
    const apoCell = hmHost9.findAll(n => n.tag === "a" && (n.attrs.class ?? "").includes("hm-cell"))[0];
    assert.ok(apoCell && (apoCell.attrs["aria-label"] ?? "").includes("best P2"), `L9-12 betterT must keep P2 over P4: ${apoCell?.attrs?.["aria-label"]}`);
    // Tip or bestT should prefer P2 (id=1), never overwritten by P4 (id=2)
    assert.equal(l1.sampleArms().lr.length, 2, "L9-1 sampleArms counts LR");
    assert.equal(l1.sampleArms().sr.length, 4, "L9-1 sampleArms counts SR");

    // L9-13: Gantt reads liveStages pct and suppresses finished 100% on row with live job
    l1.setLiveStages(new Map([["S_LR", { stage: "longread", pct: 37, note: "calling" }]]));
    const rc9 = l1.runCharts(
      [{ t: 0, cpu: 50, down_mbps: 40, memory_gb: 20, gpu: 5, gpu_memory_gb: 2 }, { t: 1000, cpu: 50, down_mbps: 40, memory_gb: 20, gpu: 5, gpu_memory_gb: 2 }],
      [
        { job: "download", sample: "S_LR", start: 0, end: 500, threads: 0 },
        { job: "longread", sample: "S_LR", start: 500, end: 1000, threads: 8, live: true, pct: 0 },
      ],
    );
    for (const n of rc9.findAll(() => true)) n.isConnected = true;
    l1.setLiveControl({ bandwidth_mode: "full_24_7" });
    l1.redrawAll();
    const gTexts = rc9.findAll(n => n.tag === "text").map(n => n.textContent);
    assert.ok(gTexts.includes("LR 37%") && !gTexts.includes("100%"), `L9-13/U12 liveStages LR 37% & no 100% collision: ${gTexts.join(", ")}`);
    assert.ok(gTexts.some(t => t.includes("Wallaby RAM")) && gTexts.some(t => t.includes("Gate GPU")) && gTexts.some(t => t.includes("Gate VRAM")), `L9-14 panel titles: ${gTexts.join(", ")}`);
    assert.ok(!gTexts.some(t => t.includes("50 Mbps")), `L9-14 full_24_7 hides 50 Mbps line: ${gTexts.join(", ")}`);
    l1.setLiveControl(null);
    l1.redrawAll();
    assert.ok(rc9.findAll(n => n.tag === "text").some(n => n.textContent.includes("50 Mbps")), "L9-14 default shows 50 Mbps cap line");
    const rfTxt = l1.runFacts().textContent;
    assert.ok(rfTxt.includes("WSL2 VM") && rfTxt.includes("RAM budget42 GB (47.2 GB cap)") && rfTxt.includes("Scan threads (adaptive)"), `L9-14 runFacts: ${rfTxt}`);

    // L9-15: liveStageLine strips leading "waiting for", addonsBlock says "target BAMs", Methods & Glossary synced
    assert.equal(l1.liveStageLine("waiting", 0, false, "waiting for human-align slot"), "Queued (human-align slot)");
    assert.ok(l1.addonsBlock({ longread: { unified: true, roi_bams: 4 }, archive: { crams: 2, cram_gb: 1, screened: 2 } }).textContent.includes("4 target BAMs"));
    const help9 = l1.viewHelp({ query: new URLSearchParams() }).node.textContent;
    assert.ok(help9.includes("minimap2 -ax sr") && help9.includes("P1a/b · Complete (TE scar/NHEJ/2+LR)") && help9.includes("5mC methylation & saved CRAM archives") && !help9.includes("(Profile B)"), "L9-15 Methods synced");
    assert.ok(l1.GLOSSARY.assembled[1].includes("classified by MMseqs2.") && l1.GLOSSARY.wra[0] === "Saved CRAM archive", "L9-15 Glossary synced");
    l1.setLiveStages(new Map());

    // Loop 10 regressions (L10-4, L10-5, L10-7, L10-8, L10-9, L10-10)
    // L10-4: qcStrip/geneStrip/depthStrips use role="group"; qcStrip <a> links have aria-label & spaced top-strip outlier labels
    const qSamples = [
      { name: "S_LOW1", stage: "done", sequenced: 1e6, donor_pairs: 100, viral_fraction: 1e-4 },
      { name: "S_LOW2", stage: "done", sequenced: 1.1e6, donor_pairs: 110, viral_fraction: 1e-4 },
      ...Array.from({ length: 12 }, (_, i) => ({ name: `S_OK_${i}`, stage: "done", sequenced: 100e6 + i * 1e6, donor_pairs: 1000, viral_fraction: 1e-5 })),
    ];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [{ ...engineCall(1, { tier: 1 }), id: 1, virus: "HAdV5", genes: "MYC", where: "exon", samples: ["S_OK_0"], n_samples: 1, gene_models: [{ name: "MYC", start: 100, end: 500, strand: "+", exons: [[100, 200], [300, 500]] }] }]),
      donor: { name: "screen_v5", length: 35000, genes: [], contigs: [{ name: "HAdV5", label: "HAdV-5", kind: "virus", length: 35000, genes: [], info: {} }] },
      samples: qSamples.map((s, idx) => ({ ...s, donor_depth: { bin: 100, contigs: [{ name: "HAdV5", length: 35000, reads: 10 + idx, strong: 10 + idx, mean: [idx + 1, 2] }] } })),
    });
    const qcHost = new StrictN("div"); qcHost.clientWidth = 400;
    l1.qcStrip(qcHost, l1.SAMPLES);
    const qcSvg = qcHost.findAll(n => n.tag === "svg")[0];
    assert.equal(qcSvg.attrs.role, "group", "L10-4 qcStrip uses role=group");
    const qcLinks = qcSvg.findAll(n => n.tag === "a");
    assert.equal(qcLinks.length, qSamples.length * 2, "L10-4 qcStrip renders all sample links");
    assert.ok(qcLinks.every(a => (a.attrs["aria-label"] ?? "").includes(":")), "L10-4 every qcStrip <a> has descriptive aria-label");
    const oddLbls = qcSvg.findAll(n => n.tag === "text" && (n.attrs.class ?? "").includes("halo"));
    assert.ok(oddLbls.length >= 1 && oddLbls.every(t => Number(t.attrs.y) === 34 || Number(t.attrs.y) === 140), `L10-4 outlier labels in top strip: ${oddLbls.map(t => t.attrs.y)}`);
    for (const py of [34, 140]) {
      const xs = oddLbls.filter(t => Number(t.attrs.y) === py).map(t => Number(t.attrs.x)).sort((a, b) => a - b);
      for (let i = 1; i < xs.length; i++) assert.ok(xs[i] - xs[i - 1] >= 76, `L10-4 outlier spacing >=76px: ${xs}`);
    }
    const gHost = new StrictN("div"); gHost.clientWidth = 700;
    l1.geneStrip(gHost, l1.TRANSFERS[0]);
    assert.equal(gHost.findAll(n => n.tag === "svg")[0].attrs.role, "group", "L10-4 geneStrip uses role=group");
    const dHost = new StrictN("div"); dHost.clientWidth = 700;
    l1.depthStrips(dHost, l1.CONTIGS[0], [{ sample: "S_OK_0" }], "S_OK_0");
    assert.equal(dHost.findAll(n => n.tag === "svg")[0].attrs.role, "group", "L10-4 depthStrips uses role=group");

    // L10-5: depthOfDonor typed-array sum equals exact per-bin sum across all samples
    const summed = l1.depthOfDonor("HAdV5", "sum");
    assert.equal(summed.bin, 100);
    same([...summed.mean], [qSamples.reduce((a, _, i) => a + i + 1, 0), qSamples.length * 2], "L10-5 depthOfDonor sum exact");

    // L10-7: 90-check.js slices BOTH donors.slice(0, 20) and samples.slice(0, 20)
    const chkSrc = readFileSync(join(root, "wallaby/site/js/90-check.js"), "utf8");
    assert.ok(chkSrc.includes("donors.slice(0, 20)") && chkSrc.includes("samples.slice(0, 20)"), "L10-7 90-check.js slices both donors and samples to 20");

    // L10-8: mobile .choice scroll-padding-left + tightened .choice > .label fade
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.choice \{[^}]*scroll-padding-left:\s*84px;/, "L10-8 mobile .choice scroll-padding-left");
    assert.match(cssSrc, /@media \(max-width: 760px\)[\s\S]*\.choice > \.label \{[^}]*calc\(100% - 6px\)/, "L10-8 mobile .choice > .label fade");

    // L10-9: viewMatrix prioritizes done/call-bearing samples before .slice(0, 80)
    const mSamples = [
      ...Array.from({ length: 85 }, (_, i) => ({ name: `Q_${i}`, stage: "queued" })),
      { name: "DONE_LATE", stage: "done", sequenced: 1e6, donor_depth: { bin: 100, contigs: [{ name: "HAdV5", length: 35000, reads: 5, strong: 5, mean: [1] }] } },
    ];
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      donor: { name: "screen_v5", length: 35000, genes: [], contigs: [{ name: "HAdV5", label: "HAdV-5", kind: "virus", length: 35000, genes: [], info: {} }] },
      samples: mSamples,
      screen: { donors: [{ name: "HAdV5", label: "HAdV-5", kind: "virus" }], cells: [{ donor: "HAdV5", sample: "DONE_LATE", reads: 5, per_million: 5 }] },
    });
    const vm10 = l1.viewMatrix({ query: new URLSearchParams() }).node;
    const thNames = vm10.findAll(n => n.tag === "th" && (n.attrs.class ?? "").includes("turned")).map(n => n.textContent);
    assert.equal(thNames[0], "DONE_LATE", `L10-9 viewMatrix prioritizes done sample before queued: first=${thNames[0]}`);
    assert.equal(thNames.length, 80, "L10-9 viewMatrix caps at 80 columns");

    // L10-10: updated Methods, Ageing, and Insertion copy (under V4 schema)
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { tier_schema: 6, v4_schema: true },
      donor: { name: "screen_v5", length: 35000, genes: [], contigs: [{ name: "HAdV5", label: "HAdV-5", kind: "virus", length: 35000, genes: [], info: {} }] },
      samples: [{ name: "S1", stage: "done", sequenced: 1e6 }],
      ageing: {
        schema_version: 2,
        verdict: { status: "gathering_power", qa_status: "gathering_power", qb_status: "gathering_power", qa_headline: "G", qb_headline: "G" },
        calibration: { passed: true, viral_pos_ctrl_ok: true, mei_scope: "longread_pending", neg_ctrl_raw_k: 0 },
        kpis: { n_eff_70: 5, n_eff_70_target: 600, foreign_k: 0, ub95_70_lethal_adj: 0.7 },
        funnel: [1, 0, 0, 0, 0],
        bulk_lane: { n_samples_aged: 10, n_studies: 1, foreign_k_tier12: 0, vaf_available: false, hits: [] },
        power_curve: { points: [{ n_eff_70: 5, ub95_70_lethal_adj: 0.7 }], target: { n_eff_70: 600, ub95_70_lethal_adj: 0.005 } },
      },
    });
    const h10 = l1.viewHelp({ query: new URLSearchParams() }).node.textContent;
    assert.ok(h10.includes("5 bp–10 kb") && h10.includes("clean NHEJ") && h10.includes("HiFi & ONT minimap2 (-Y -y --secondary=no -M 0.8)") && h10.includes("~6.6 eff. cells or exact span; incl. senescent, canonical TSD+ends ≤5 kb") && h10.includes("Non-scar/non-LR; ≥55% of ≥3 host molecules"), "L10-10 Methods copy synced");
    const ag10 = l1.viewAgeing({ query: new URLSearchParams() }).node.textContent;
    assert.ok(ag10.includes("canonical TSD+ends ≤5 kb") && ag10.includes("Archive 1-kb VAF active (≥8× ref guard)."), "L10-10 Ageing copy synced");
    const s42 = readFileSync(join(root, "wallaby/site/js/42-insertion.js"), "utf8");
    assert.ok(s42.includes("Read alignments not stored for this call.") && s42.includes("loci keep reads"), "L10-10 Insertion read-retention copy synced");

    // U12: single-source-of-truth liveActivityItems(), cross-surface parity, stale-live clear & <5s download sliver filter
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { tier_schema: 6, finished: false },
      donor: { name: "screen_v5", length: 35000, genes: [], contigs: [{ name: "HAdV5", label: "HAdV-5", kind: "virus", length: 35000, genes: [], info: {} }] },
      samples: [
        { name: "DONE_A", stage: "done" },
        { name: "FAIL_B", stage: "failed", message: "boom" },
        { name: "ACT_HA", stage: "human_align" },
        { name: "ACT_DL2", stage: "reading" },
        { name: "ACT_DL1", stage: "reading" },
        { name: "WAIT_Q", stage: "waiting", note: "waiting for long-read slot" },
      ],
      run: {
        threads: 32, memory_gb: 42, scan_threads: 5, usage: { seconds: 1000 },
        telemetry: [{ t: 0, cpu: 10, memory_gb: 4 }, { t: 1000, cpu: 50, memory_gb: 18 }],
        jobs: [
          { job: "download", sample: "DONE_A", start: 0, end: 1.7, threads: 0 }, // <5s already-on-disk sliver -> filtered!
          { job: "scan", sample: "DONE_A", start: 2, end: 400, threads: 8, live: true }, // stale live:true -> cleared!
          { job: "human-align", sample: "ACT_HA", start: 200, end: 900, threads: 16 },
          { job: "download", sample: "ACT_DL1", start: 100, end: 950, threads: 0 },
        ],
      },
    });
    l1.setLiveStages(new Map([
      ["DONE_A", { stage: "done" }],
      ["FAIL_B", { stage: "failed", message: "boom" }],
      ["ACT_HA", { stage: "human_align", pct: 69, note: "aligning", since: 200 }],
      ["ACT_DL2", { stage: "reading", pct: 12, note: "12/100 GB", since: 300 }],
      ["ACT_DL1", { stage: "reading", pct: 55, note: "55/100 GB", since: 100 }],
      ["WAIT_Q", { stage: "waiting", note: "waiting for long-read slot" }],
    ]));
    const act12 = l1.liveActivityItems();
    same(act12.active.map(x => x.name), ["ACT_HA", "ACT_DL1", "ACT_DL2"], "U12 active sort: stagePri then -pct then name");
    same(act12.failed.map(x => x.name), ["FAIL_B"], "U12 failed list");
    same(act12.active.map(x => x.label), ["hg38 69%", "↓ 55%", "↓ 12%"], "U12 canonical labels");
    const ej12 = l1.effectiveRunJobs([{ t: 0 }, { t: 1000 }]);
    assert.ok(!ej12.some(j => j.sample === "DONE_A" && j.job === "download"), "U12 filters finished <5s download sliver");
    const doneScan = ej12.find(j => j.sample === "DONE_A" && j.job === "scan");
    assert.ok(doneScan && !doneScan.live, "U12 clears stale live:true on RUN.jobs when liveStages is non-empty");
    const liveEj = ej12.filter(j => j.live);
    same(liveEj.map(j => j.sample), ["ACT_HA", "ACT_DL1", "ACT_DL2"], "U12 effectiveRunJobs matches active order");
    const rc12 = l1.runCharts([{ t: 0, cpu: 10, memory_gb: 4 }, { t: 1000, cpu: 50, memory_gb: 18 }], ej12, {});
    for (const n of rc12.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const ganttSvg12 = rc12.findAll(n => n.tag === "svg" && n.attrs["aria-label"] === "Jobs timeline")[0];
    const g12Texts = ganttSvg12.findAll(n => n.tag === "text").map(n => n.textContent);
    assert.ok(g12Texts.includes("Jobs (3 active · 1 earlier)"), `U12 Gantt active+earlier title: ${g12Texts.join(", ")}`);
    assert.ok(g12Texts.includes("hg38 69%") && g12Texts.includes("↓ 55%") && g12Texts.includes("↓ 12%"), `U12 Gantt live labels: ${g12Texts.join(", ")}`);
    const g12Rects = ganttSvg12.findAll(n => n.tag === "rect");
    // Last row (y = 26 + 3*22 = 92) is dimmed earlier DONE_A scan (fill-opacity 0.45, stroke var(--bg), stroke-dasharray none)
    const earlierBar = g12Rects.find(r => Number(r.attrs.y) === 92);
    assert.ok(earlierBar && earlierBar.attrs["fill-opacity"] === "0.45" && earlierBar.attrs.stroke === "var(--bg)" && earlierBar.attrs["stroke-dasharray"] === "none", `U12 dimmed earlier bar: ${JSON.stringify(earlierBar?.attrs)}`);
    assert.equal(rc12.findAll(n => n.tag === "details" && /Machine usage table|Jobs table/.test(n.textContent ?? "")).length, 0, "folded tables removed from runCharts");
    // Cross-restart regression: RUN.jobs uses RUN.started (not liveStarted) so old jobs never stretch past now
    l1.adopt({
      ...documentOf(NEW_LEGEND, []),
      meta: { generated: "2026-12-31T22:38:34Z", finished: false },
      samples: [{ name: "OLD_S", state: "done" }, { name: "NEW_S", state: "running" }],
      run: {
        started: 100000,
        threads: 32,
        jobs: [{ job: "scan", sample: "OLD_S", start: 0, end: 15258, threads: 8 }],
      },
    });
    l1.setLiveStages(new Map([["NEW_S", { stage: "reading", pct: 40, note: "4/10 GB", since: 200 }]]));
    const rs = [{ t: 0, cpu: 50, memory_gb: 10 }, { t: 83157, cpu: 90, memory_gb: 25 }];
    rs._startEpoch = 44285; // windowStart
    rs._jobOffset = 80077;  // liveStarted (124362) - windowStart (44285)
    const ejXr = l1.effectiveRunJobs(rs);
    const oldJ = ejXr.find(j => j.sample === "OLD_S");
    assert.ok(oldJ && oldJ.start === 55715 && oldJ.end === 70973, `cross-restart old job placed at RUN.started offset: ${JSON.stringify(oldJ)}`);
    assert.ok(ejXr.every(j => j.end <= 83157), `no job extends past nowT (83157): ${JSON.stringify(ejXr)}`);
    // Live jobs from status.json + row separation + narrow live bar left-halo label
    l1.setLiveStarted(124362);
    l1.setLiveJobs([{ job: "download", sample: "OLD_S", start: 2000, end: 3000, threads: 0, live: true, pct: 25 }]);
    l1.setLiveStages(new Map([["OLD_S", { stage: "reading", pct: 25, note: "2.5/10 GB", since: 2000 }]]));
    const ejLj = l1.effectiveRunJobs(rs);
    const oldBar = ejLj.find(j => j.sample === "OLD_S" && j._old);
    const liveBar = ejLj.find(j => j.sample === "OLD_S" && j.live);
    assert.ok(oldBar && liveBar && !liveBar._old && liveBar.start === 82077 && liveBar.end === 83157, `liveJobs separated from _old: old=${JSON.stringify(oldBar)} live=${JSON.stringify(liveBar)}`);
    const rcLj = l1.runCharts([{ t: 0, cpu: 50, memory_gb: 10 }, { t: 83157, cpu: 90, memory_gb: 25 }], ejLj, {});
    for (const n of rcLj.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const gLj = rcLj.findAll(n => n.tag === "svg" && n.attrs["aria-label"] === "Jobs timeline")[0];
    const gLjTexts = gLj.findAll(n => n.tag === "text");
    assert.ok(gLjTexts.some(t => t.textContent === "Jobs (1 active · 1 earlier)"), `separated active+earlier rows: ${gLjTexts.map(t => t.textContent).join(", ")}`);
    const haloLbl = gLjTexts.find(t => t.textContent === "↓ 25%");
    assert.ok(haloLbl && haloLbl.attrs["text-anchor"] === "end" && (haloLbl.attrs.class ?? "").includes("halo"), `narrow live bar left halo label: ${JSON.stringify(haloLbl?.attrs)}`);
    l1.setLiveJobs([]);
    l1.setLiveStarted(undefined);
    l1.setLiveStages(new Map());
  });

  runL1("LR frontend 7-11: stepTimes dict/list, LR depth, junction-aligned LR viewer + table + hover, LR/dual checks & verdict, #/samples cross-filter", () => {
    const bpL = { recipient: 21143679, flank: "L", orientation: "+", donor_chrom: "DF1", donor: 980, split: 31, fragments: 31, reach: [11149, 1634], microhomology: 0 };
    const bpR = { recipient: 21143680, flank: "R", orientation: "+", donor_chrom: "DF1", donor: 1051, split: 31, fragments: 31, reach: [11149, 1634], microhomology: 0 };
    const lrTuple = ["LR.1", 10000, [0, 4000, "+"], [4000, 5000, "+", 0], [5000, 10000, "+"], 1, "8888222299"];
    const lrTupleShort = ["LR.2", 8000, [0, 3500, "-"], [3500, 4000, "-", 0], [4000, 8000, "-"], 0, "1111....99"];
    const lrMeth = { n_span: 31, n_simplex_q20: 29, n_duplex: 2, min_flank: 11149, min_mapq: 60, local_depth: 36, platform: "ont", ok: true, cgi_masked: false, n_cpg: 20 };
    const dualMeth = { n_span: 2, n_simplex_q20: 0, n_duplex: 2, min_flank: 4200, min_mapq: 60, local_depth: 40, platform: "hifi", ok: true, cgi_masked: false, n_cpg: 14, lr_sample: "S_LR2" };
    l1.adopt({
      ...documentOf(NEW_LEGEND, [
        {
          ...engineCall(1, { tier: 1, rank: 1 }), virus: "DF1", source: "longread", chr: "chr3", start: 21143629, stop: 21143730,
          samples: ["S_LR1"], n_samples: 1, loci: ["S_LR1:lr1"], fragments: 31, split: 31, discordant: 0, reads: 31,
          both_flanks: true, breakpoint: bpL, joins: [bpL, bpR], meth: lrMeth, ev_grade: "P1", ev_sub: "P1b", disposition: "pass",
          clipped_unverified: true, canonical_scar: null, log10_e: -205.1, significant: true,
        },
        {
          ...engineCall(2, { tier: 1, rank: 2 }), virus: "hpv18", chr: "chr1", start: 1000, stop: 1200,
          samples: ["S_SR1"], n_samples: 1, loci: ["S_SR1:1"], fragments: 10, split: 6, discordant: 4,
          both_flanks: true, breakpoint: joinFor(1050, { donor_chrom: "hpv18" }), joins: [joinFor(1050, { donor_chrom: "hpv18" })],
          meth: dualMeth, ev_grade: "P1", ev_sub: "P1b", disposition: "pass", canonical_scar: null,
        },
      ]),
      meta: { tier_schema: 6, annotated: true, finished: false, cohort_target: 4 },
      donor: { name: "screen_v5", length: 50000, genes: [], contigs: [{ name: "DF1", label: "DF1", kind: "foreign_euk_te", length: 5000 }, { name: "hpv18", label: "HPV18", kind: "virus", length: 7857 }] },
      samples: [
        { name: "S_LR1", stage: "done", modality: "ont", sample_group: "primary_solid", tissue_context: "mucosal", donor_age_years: 65, sequenced: 100, longread_summary: { total_q20_bp: 72210327696 }, profile: { longread: { platform: "ont", seconds: 13461, n_calls: 84283 } } },
        { name: "S_LR2", stage: "running", modality: "hifi", sample_group: "primary_blood", donor_age_years: 28, sequenced: 100, longread_summary: { total_q20_bp: 31e9 }, profile: { longread: [{ name: "minimap2 (hifi)", seconds: 420, n_calls: 12 }] } },
        { name: "S_SR1", stage: "done", modality: "clonal", sample_group: "primary_blood", donor_age_years: 28, sequenced: 1e6 },
        { name: "S_Q1", stage: "queued", modality: "bulk", sample_group: "primary_solid", donor_age_years: 65 },
      ],
      loci: [
        { key: "S_LR1:lr1", sample: "S_LR1", source: "longread", chr: "chr3", start: 21143629, stop: 21143730, pairs: 31, fragments: 31, split: 31, discordant: 0, shared: 0, reads: 31, viruses: { DF1: 31 }, breakpoints: [bpL, bpR], meth: lrMeth, long_reads: [lrTuple, lrTupleShort] },
        { key: "S_SR1:1", sample: "S_SR1", chr: "chr1", start: 1000, stop: 1200, pairs: 10, fragments: 10, split: 6, discordant: 4, shared: 0, reads: 10, viruses: { hpv18: 10 }, breakpoints: [joinFor(1050, { donor_chrom: "hpv18" })], detail: [[0, "S_SR1.1", [[980, 1050, 0, 70, "+"]], [[50, 119, 70, 0, "+", "hpv18"]], 3]], long_reads: [lrTuple] },
      ],
    });

    // 7. stepTimes normalizes dict and list profile.longread
    const stRows = l1.stepTimes();
    assert.equal(stRows.find(r => r.step === "longread: ont")?.total, 13461, "7: stepTimes handles legacy dict profile.longread");
    assert.equal(stRows.find(r => r.step === "longread: minimap2 (hifi)")?.total, 420, "7: stepTimes handles list profile.longread");

    // 8. sampleDepthX LR depth + helpers + EV_DEF P1a/P1b
    const d1 = l1.sampleDepthX(l1.SAMPLES[0]);
    assert.ok(d1?.exact && Math.abs(d1.x - 72210327696 / 3.1e9) < 0.01, "8: sampleDepthX uses longread_summary.total_q20_bp");
    assert.equal(l1.formatDepthX(d1), "23×", "8: formatDepthX formats 23.3x as 23x");
    assert.ok(l1.EV_DEF.P1b[1].includes("≥2 spanning long reads") && !l1.EV_DEF.P1a[1].includes("≥2 spanning long reads"), "8: P1a/P1b EV_DEF updated");
    const tLr = l1.TRANSFERS.find(t => t.id === 1), tDual = l1.TRANSFERS.find(t => t.id === 2);
    assert.ok(l1.isLrOnly(tLr) && !l1.isDual(tLr) && l1.hasLrCall(tLr), "8: tLr is LR-only");
    assert.ok(!l1.isLrOnly(tDual) && l1.isDual(tDual) && l1.hasLrCall(tDual), "8: tDual is dual");

    // 9. LR-only tabs (Across join | Table), fallback from human/donor, longReadTable, junction alignment, paired header, hover popups, drawSketch clamp
    l1.clearDraws();
    const rbLr = l1.readsBlock(l1.readsOf(tLr, "S_LR1"), { view: "human", at: v => `#/insertion/1?view=${v}`, href: () => "#/", key: "lr-1", title: "Reads", genes: [] });
    for (const n of rbLr.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const navLinks = rbLr.findAll(n => n.tag === "a" && n.attrs["data-key"]?.startsWith("view-"));
    same(navLinks.map(a => a.textContent), ["Across join", "Table"], "9: LR-only shows only Across join & Table tabs");
    assert.equal(navLinks[0].attrs["aria-current"], "true", "9: view=human falls back to Across join on LR-only");
    assert.ok(!rbLr.textContent.includes("Summary sketch only") && rbLr.textContent.includes("aligned at join") && rbLr.textContent.includes("median 750 bp insert"), `9: LR-only renders aligned LR viewer: ${rbLr.textContent}`);
    // Verify pickRows wired on lrSvg & per-segment hover popups work
    const lrSvg = rbLr.findAll(n => n.tag === "svg" && (n.attrs.class ?? "").includes("lr-rows"))[0];
    assert.ok(lrSvg && lrSvg.findAll(n => (n.attrs.class ?? "").includes("segmark")).length === 1, "9: lrSvg has pickRows segmark");
    const tipEl = new StrictN("div"); tipEl.offsetWidth = 120; tipEl.offsetHeight = 40;
    const prevGet = ctx.document.getElementById;
    ctx.document.getElementById = id => (id === "tip" ? tipEl : prevGet(id));
    try {
      const bars = lrSvg.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").includes("read "));
      const midX = r => Number(r.attrs.x) + Number(r.attrs.width) / 2;
      for (const fn of lrSvg.listeners.pointermove ?? []) fn({ clientX: midX(bars[0]), clientY: 11 });
      assert.ok(tipEl.textContent.includes("Human left") && tipEl.textContent.includes("4,000 bp"), `9: left flank hover popup: ${tipEl.textContent}`);
      for (const fn of lrSvg.listeners.pointermove ?? []) fn({ clientX: Number(bars[1].attrs.x) + 1, clientY: 11 });
      assert.ok(tipEl.textContent.includes("DF1") && tipEl.textContent.includes("1,000 bp"), `9: donor hover popup: ${tipEl.textContent}`);
      const cpgPath = lrSvg.findAll(n => n.tag === "path" && (n.attrs.class ?? "").includes("lr-cpg-b"))[0];
      const cxM = /^M([\d.]+)/.exec(cpgPath?.attrs?.d ?? "");
      assert.ok(cxM, `9: batched CpG path rendered (got ${JSON.stringify(cpgPath?.attrs)})`);
      for (const fn of lrSvg.listeners.pointermove ?? []) fn({ clientX: Number(cxM[1]), clientY: 16 });
      assert.ok(tipEl.textContent.includes("5mC CpG"), `9: CpG tick hover priority: ${tipEl.textContent}`);
    } finally { ctx.document.getElementById = prevGet; }

    // LR-only Table tab
    l1.clearDraws();
    const rbTbl = l1.readsBlock(l1.readsOf(tLr, "S_LR1"), { view: "table", at: v => `#/insertion/1?view=${v}`, href: () => "#/", key: "lr-1t", title: "Reads", genes: [] });
    for (const n of rbTbl.findAll(() => true)) n.isConnected = true;
    l1.redrawAll();
    const ths = rbTbl.findAll(n => n.tag === "th").map(x => x.textContent);
    same(ths, ["Read ID", "Length", "Left Host", "Insert", "Right Host", "Strand", "Chemistry", "5mC"], "9: longReadTable columns");
    assert.ok(rbTbl.textContent.includes("LR.1") && rbTbl.textContent.includes("ONT duplex"), "9: longReadTable row contents");

    // Paired lr_sample header note on dual read viewer (real backend attaches paired LR reads to source=="longread" loci, never onto SR loci)
    const dualHost = new StrictN("div");
    const dualSrView = l1.readsOf(tDual, "S_SR1");
    assert.equal(dualSrView.longReads.length, 0, "L6-3: readsOf(tDual, S_SR1) must not leak non-LR S_SR1:1.long_reads");
    l1.drawAcross(dualHost, { ...dualSrView, longReads: [lrTuple], longReadsTotal: 1 }, dualSrView.pairs);
    assert.ok(dualHost.textContent.includes("from paired HIFI S_LR2"), `9: paired lr_sample header note: ${dualHost.textContent}`);

    // drawSketch clamps bars inside [0, W]
    const skHost = new StrictN("div"); skHost.clientWidth = 300;
    l1.drawSketch(skHost, { chr: "chr1", start: 1, stop: 100, donor: "DF1", joins: [{ flank: "L", recipient: 50, donor: 10, orientation: "+", reach: [5000, 5000], split: 5 }], pairs: [], hybrid: 2, chimeric: 5, fragments: 7, crossing: 7 });
    assert.ok(skHost.findAll(n => n.tag === "rect" && (n.attrs.class ?? "").includes("read ")).every(r => Number(r.attrs.x) >= 0 && Number(r.attrs.x) + Number(r.attrs.width) <= 300.1), "9: drawSketch clamps bars to [0, W]");
    const css = readFileSync(join(root, "wallaby/site/style.css"), "utf8");
    assert.ok(css.includes(".lr-cpg-bg") && !css.includes(".lr-rows.lr-aligned"), "UI-2: batched 5mC stripe replaces redundant .lr-aligned override");

    // 10. checklistOf + EVIDENCE_FACTORS + verdict for LR-only & Dual
    assert.equal(tLr.v.checks.failed, 0, `10: LR-only checks failed=0 (got ${JSON.stringify(tLr.v.checks)})`);
    const chkLr = l1.checklistOf(tLr, tLr.v, true);
    assert.equal(chkLr.rows.find(r => r.key === "pairs")?.state, "na", "10: LR-only checklist pairs is na");
    assert.equal(chkLr.rows.find(r => r.key === "donor")?.state, "na", "10: LR-only checklist donor is na");
    const balLr = l1.evidenceBalance(tLr);
    assert.equal(balLr.tension, "", "10: LR-only bal.tension is empty");
    const lrSpanRow = balLr.rows.find(r => r.id === "pairs");
    assert.ok(lrSpanRow?.label === "Single-molecule span" && lrSpanRow.forText.includes("31 spanning long reads") && !balLr.rows.some(r => r.againstText.includes("0 non-split hybrid")), `10: Single-molecule span row: ${JSON.stringify(lrSpanRow)}`);
    const vLrNode = l1.verdict(tLr);
    assert.ok(!vLrNode.textContent.includes("Clipped stats unverified") && vLrNode.textContent.includes("31 spanning long reads"), `10: LR-only verdict suppresses clipped chip & shows spanning long reads: ${vLrNode.textContent}`);
    const vLrWhy = l1.verdictWhy(tLr);
    assert.ok(vLrWhy.startsWith("P1 · Complete (≥2 long reads) — 31 spanning long reads") && !vLrWhy.includes("NHEJ") && !vLrWhy.includes("TSD &"), `10: non-scar LR-only verdictWhy avoids NHEJ/TSD claims: ${vLrWhy}`);
    const balDual = l1.evidenceBalance(tDual);
    const lrConf = balDual.rows.find(r => r.id === "longread");
    assert.ok(lrConf?.label === "Long-read confirmation" && lrConf.forText.includes("HIFI: 2 spanning reads") && lrConf.forText.includes("paired S_LR2"), `10: dual Long-read confirmation row: ${JSON.stringify(lrConf)}`);
    assert.ok(l1.verdictWhy(tDual).includes("Long-read") === false && l1.verdictWhy(tDual).includes("clean end-joining (NHEJ)") === false, "10: dual with n_span=2 uses P1 >=2 long reads label");

    // 11. #/samples cross-filtering without status= leak into #/insertions
    const vs = l1.viewSamples({ query: new URLSearchParams("status=done&mod=ont") }).node;
    const statusChips = vs.findAll(n => n.attrs["aria-label"] === "Processing status")[0].findAll(n => n.tag === "a");
    same(statusChips.map(a => a.textContent), ["All 1", "Processed 1", "Running 0", "Queued 0"], "11: Status counts cross-filter by mod=ont");
    const modChipsS = vs.findAll(n => n.attrs["aria-label"] === "Modality")[0].findAll(n => (n.attrs.class ?? "").includes("chip"));
    const ontChip = modChipsS.find(a => a.textContent.startsWith("ONT")), clChip = modChipsS.find(a => a.textContent.startsWith("Clonal")), hifiChip = modChipsS.find(a => a.textContent.startsWith("HiFi"));
    assert.ok(ontChip.textContent.includes("1") && clChip.textContent.includes("1") && hifiChip.textContent.includes("0"), `11: Modality counts cross-filter by status=done: ${modChipsS.map(a => a.textContent)}`);
    const insLinks = vs.findAll(n => n.tag === "a" && (n.attrs.href ?? "").startsWith("#/insertions"));
    assert.ok(insLinks.every(a => !a.attrs.href.includes("status=")), "11: #/insertions links never leak status=");
    assert.ok(!statusChips[0].attrs.href.includes("status="), "11: Status: All link clears status=");
  });

  runL1("Screened vs unscreened LR isUnscreenedLr and rpmPair", () => {
    const legacy = { name: "LR_LEG", modality: "hifi", donor_depth: null, donor_pairs: 0, viral_fraction: 0, sequenced: 1_000_000 };
    const screenedZero = { name: "LR_SCR0", modality: "hifi", donor_depth: null, donor_pairs: 0, viral_fraction: 0, sequenced: 1_000_000, longread_summary: { donor_screen_candidates: 42, donor_screen_unmapped: 0 } };
    const screenedHit = { name: "LR_SCR1", modality: "ont", donor_depth: null, donor_pairs: 5, viral_fraction: 5e-6, sequenced: 1_000_000, longread_summary: { donor_screen_candidates: 42, donor_screen_unmapped: 2 } };
    assert.equal(l1.isUnscreenedLr(legacy), true, "legacy unscreened LR");
    same(l1.rpmPair(legacy), ["n/a", -1], "legacy unscreened rpmPair");
    assert.equal(l1.isUnscreenedLr(screenedZero), false, "screened 0-hit LR");
    same(l1.rpmPair(screenedZero), ["0", 0], "screened 0-hit rpmPair");
    assert.equal(l1.isUnscreenedLr(screenedHit), false, "screened hit LR");
    const [hitLabel, hitVal] = l1.rpmPair(screenedHit);
    assert.ok(hitLabel === "5" && hitVal === 5, `screened hit rpmPair: ${hitLabel} ${hitVal}`);
    // UI-2: sampleHoverLines matches rpmPair on screened LR sample
    const tip = l1.sampleHoverLines(screenedHit).join(" ");
    assert.ok(tip.includes("5 ") && tip.includes("RPM"), `sampleHoverLines must show screened LR RPM, got: ${tip}`);
    // UI-3: readsFrom deduplicates overlapping LR reads by ID and keeps representative n_span
    const rf = l1.readsFrom([
      { sample: "LR_SCR1", source: "longread", split: 2, meth: { n_span: 23 }, long_reads: [["r1", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""], ["r2", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""]] },
      { sample: "LR_SCR1", source: "longread", split: 1, meth: { n_span: 19, sv_type: "duplication" }, long_reads: [["r1", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""]] },
    ]);
    assert.equal(rf.longReads.length, 2, "readsFrom deduplicates overlapping LR read IDs");
    assert.equal(rf.lrSpanTotal, 23, "readsFrom uses representative meth.n_span");
    // UI-4: qcTable labels mixed modality & excludes LR synthetic alone=0 from qcReport
    const tbl = l1.qcTable([legacy, screenedHit]);
    assert.equal(tbl.rows[0][3], "n/a (LR direct)");
    l1.adopt({ ...documentOf(NEW_LEGEND, []), samples: [
      { name: "SR1", stage: "done", modality: "clonal", sequenced: 1e6, donor_pairs: 10, viral_fraction: 1e-5, alone: 2000 },
      { name: "SR2", stage: "done", modality: "clonal", sequenced: 1e6, donor_pairs: 10, viral_fraction: 1e-5, alone: 2200 },
      { name: "LR1", stage: "done", modality: "ont", sequenced: 1e6, donor_pairs: 10, viral_fraction: 1e-5, alone: 0 },
      { name: "LR2", stage: "done", modality: "hifi", sequenced: 1e6, donor_pairs: 10, viral_fraction: 1e-5, alone: 0 },
    ] });
    assert.equal(l1.qcReport().alone.median, 2100, "LR synthetic alone=0 excluded from SR alone median");
    // L4: lrSummary/readsFrom ignores polluted SR long_reads, ranks meth, sums max-per-sample n_span, and allows depth == n_span
    const mixedLoci = [
      { sample: "SR_P", source: null, split: 9, meth: null, long_reads: [["ONT1.1/1", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""]] },
      { sample: "ONT1", source: "longread", split: 1, meth: { n_span: 1, local_depth: 39, sv_type: "duplication", host_delta: 500 }, long_reads: [["ONT1.1/1", 1000, [0, 300, "+"], [300, 700, "+"], [700, 1000, "+"], 0, ""]] },
    ];
    const ls1 = l1.lrSummary(mixedLoci);
    assert.equal(ls1.n, 1, "lrSummary excludes polluted SR locus");
    assert.equal(ls1.loci, 1, "lrSummary counts only true LR loci");
    assert.equal(ls1.anyDepthIssue, false, "lrSummary accepts local_depth >= n_span");
    assert.equal(l1.readsFrom(mixedLoci).lrSpanTotal, 1, "readsFrom agrees with lrSummary on mixed SR+LR");
    assert.equal(l1.lrSummary([{ sample: "H1", source: "longread", meth: { n_span: 10, local_depth: 10 } }]).anyDepthIssue, false, "100% clonal local_depth == n_span is valid");
    assert.equal(l1.lrSummary([{ sample: "H1", source: "longread", meth: { n_span: 10, local_depth: 9 } }]).anyDepthIssue, true, "local_depth < n_span still warns");
    const multiLr = [
      { sample: "S1", source: "longread", meth: { n_span: 2, sv_type: "duplication" } },
      { sample: "S2", source: "longread", meth: { n_span: 3 } },
    ];
    const rfMulti = l1.readsFrom(multiLr);
    assert.equal(rfMulti.lrSpanTotal, 5, "readsFrom sums max-per-sample n_span across distinct LR samples");
    assert.equal(rfMulti.meth.n_span, 3, "readsFrom selects best-ranked meth (dual-end over sa_complex)");
    assert.equal(l1.isLrSingleJunc({ n_span: 2, sv_type: "duplication", host_delta: 16569 }), true, "non-collinear SV flagged");
    assert.equal(l1.isLrSingleJunc({ n_span: 2, junction_type: "single_junction" }), true, "single_junction flagged");
    assert.equal(l1.isLrSingleJunc({ n_span: 2, platform: "hifi" }), false, "dual-end LR allowed");
    assert.equal(l1.lrP1Lbl({ meth: { n_span: 2, sv_type: "duplication", host_delta: 16569 } }, { evGrade: "P1", loci: [] }), null, "non-collinear SV not labeled P1 Complete (>=2 long reads)");
    assert.equal(l1.lrP1Lbl({ meth: { n_span: 2, platform: "hifi" } }, { evGrade: "P1", loci: [] }), "P1 · Complete (≥2 long reads)", "dual-end LR P1 gets Complete label");
    l1.adopt({ ...documentOf(NEW_LEGEND, [{ id: 901, chr: "chr1", start: 100, stop: 200, source: "longread", loci: ["LR1:1"], samples: ["LR1"], fragments: 1, reads: 1, split: 1, discordant: 0, shared: 0, pairs: 1, tier: 4, ev_grade: "P4", disposition: "sub_threshold", disp_reasons: [], flags: [], meth: { n_span: 1, platform: "hifi", min_flank: 6800, min_mapq: 60 }, breakpoints: [] }]), samples: [{ name: "LR1", stage: "done", modality: "hifi", sequenced: 1e6, donor_pairs: 1, viral_fraction: 1e-6, alone: 0 }], loci: [{ key: "LR1:1", sample: "LR1", source: "longread", chr: "chr1", start: 100, stop: 200, fragments: 1, reads: 1, split: 1, discordant: 0, shared: 0, pairs: 1, meth: { n_span: 1, platform: "hifi", min_flank: 6800, min_mapq: 60 }, viruses: { D: 1 } }] });
    const bal1 = l1.evidenceBalance(l1.TRANSFERS[0]);
    const lr1Chips = bal1.againstItems.filter(x => /Only 1 spanning long read/.test(x.text));
    assert.equal(lr1Chips.length, 1, `single-read LR-only must not duplicate against-chip: ${JSON.stringify(lr1Chips)}`);
    // L5-2: Mixed SR+LR transfer (no external lr_sample) must NOT leak t.meth or stale long_reads onto SR-only sample
    const mixMeth = { n_span: 23, n_simplex_q20: 23, n_duplex: 0, platform: "hifi", ok: null, n_cpg: 0 };
    const mixLr = ["LR_MIX.1", 8000, [0, 3500, "+"], [3500, 4500, "+", 0], [4500, 8000, "+"], 0, ""];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [{
        ...engineCall(2061, { tier: 2, rank: 1 }), virus: "hpv18", chr: "chr8", start: 1000, stop: 1200,
        samples: ["SR_ONLY", "LR_SRC"], n_samples: 2, loci: ["SR_ONLY:1", "LR_SRC:lr1"], fragments: 30, split: 30, discordant: 0,
        meth: mixMeth, ev_grade: "P2", disposition: "pass",
      }]),
      meta: { tier_schema: 6, annotated: true, finished: true },
      donor: { name: "screen_v5", length: 8000, genes: [], contigs: [{ name: "hpv18", label: "HPV18", kind: "virus", length: 7857 }] },
      samples: [{ name: "SR_ONLY", stage: "done", modality: "clonal" }, { name: "LR_SRC", stage: "done", modality: "hifi" }],
      loci: [
        { key: "SR_ONLY:1", sample: "SR_ONLY", chr: "chr8", start: 1000, stop: 1200, pairs: 7, fragments: 7, split: 7, discordant: 0, shared: 0, reads: 7, viruses: { hpv18: 7 }, long_reads: [mixLr] },
        { key: "LR_SRC:lr1", sample: "LR_SRC", source: "longread", chr: "chr8", start: 1000, stop: 1200, pairs: 23, fragments: 23, split: 23, discordant: 0, shared: 0, reads: 23, viruses: { hpv18: 23 }, meth: mixMeth, long_reads: [mixLr] },
      ],
    });
    const tMix = l1.TRANSFERS[0], rSrOnly = l1.readsOf(tMix, "SR_ONLY"), rLrSrc = l1.readsOf(tMix, "LR_SRC");
    assert.equal(rSrOnly.meth, null, "L5-2: SR-only sample in mixed transfer gets meth=null");
    assert.equal(rSrOnly.longReads.length, 0, "L5-2: stale non-LR long_reads dropped on SR-only sample");
    assert.equal(rLrSrc.meth?.n_span, 23, "L5-2: LR sample keeps its own meth");
    assert.equal(rLrSrc.longReads.length, 1, "L5-2: LR sample keeps its own long_reads");
    // L6 UI regressions: transferProofs, readsFrom paired lr_sample guard, modbase_available=false copy
    const staleSrTr = { meth: null, source: null, v: { loci: [{ sample: "SR1", source: null, long_reads: [["LR.1"]] }] } };
    same(l1.transferProofs(staleSrTr), [], "L6: transferProofs excludes stale non-LR long_reads");
    const pairedStale = l1.readsFrom([{ sample: "SR1", source: null, long_reads: [["LR.1"]] }], { meth: { lr_sample: "LR2", n_span: 2 } });
    assert.equal(pairedStale.longReads.length, 0, "L6: readsFrom ignores stale SR long_reads when meth.lr_sample != l.sample");
    const noModTr = { meth: { n_span: 2, n_cpg: 0, modbase_available: false }, v: { donor: "hpv18", loci: [], flagCodes: [] } };
    assert.equal(l1.extraTags(noModTr).length, 0, "L6: extraTags skips 5mC ? when modbase_available === false");
    const mc = l1.methCard({ n_span: 2, n_cpg: 0, modbase_available: false });
    assert.match(mc.textContent, /No MM\/ML/, "L6: methCard shows No MM/ML when modbase_available === false");
  });

  runL1("Filter-aware sample default, modality-labeled dropdown & unified lrSummary().n", () => {
    const lr25 = [["r1", 9000, [0, 3000, "+"], [3000, 6000, "+", 0], [6000, 9000, "+"], 0, ""], ["r2", 9000, [0, 3000, "+"], [3000, 6000, "+", 0], [6000, 9000, "+"], 0, ""], ["r3", 9000, [0, 3000, "+"], [3000, 6000, "+", 0], [6000, 9000, "+"], 0, ""]];
    l1.adopt({
      ...documentOf(NEW_LEGEND, [{
        ...engineCall(2061, { tier: 2, rank: 1 }), virus: "hpv18", chr: "chr8", start: 1000, stop: 1200,
        samples: ["S_BULK", "S_HIFI", "S_CLONE"], n_samples: 3, loci: ["S_BULK:1", "S_HIFI:lr1", "S_CLONE:2"],
        fragments: 50, split: 50, discordant: 0, ev_grade: "P2", disposition: "pass",
        meth: { n_span: 2, n_simplex_q20: 2, n_duplex: 0, platform: "hifi", min_flank: 600, min_mapq: 60 },
        by_sample: [
          { sample: "S_BULK", locus: "S_BULK:1", reads: 40, fragments: 40, split: 40, discordant: 0, tier: 2 },
          { sample: "S_HIFI", locus: "S_HIFI:lr1", reads: 7, fragments: 7, split: 7, discordant: 0, tier: 2 },
          { sample: "S_CLONE", locus: "S_CLONE:2", reads: 3, fragments: 3, split: 3, discordant: 0, tier: 2 },
        ],
      }]),
      meta: { tier_schema: 6, annotated: false, finished: true },
      donor: { name: "screen_v5", length: 8000, genes: [], contigs: [{ name: "hpv18", label: "HPV18", kind: "virus", length: 7857 }] },
      samples: [
        { name: "S_BULK", stage: "done", modality: "bulk" },
        { name: "S_HIFI", stage: "done", modality: "hifi" },
        { name: "S_CLONE", stage: "done", modality: "clonal" },
      ],
      loci: [
        { key: "S_BULK:1", sample: "S_BULK", chr: "chr8", start: 1000, stop: 1200, pairs: 40, fragments: 40, split: 40, discordant: 0, shared: 0, reads: 40, viruses: { hpv18: 40 }, detail: [] },
        { key: "S_HIFI:lr1", sample: "S_HIFI", source: "longread", chr: "chr8", start: 1000, stop: 1200, pairs: 7, fragments: 7, split: 7, discordant: 0, shared: 0, reads: 7, viruses: { hpv18: 7 }, meth: { n_span: 2, platform: "hifi" }, long_reads: lr25 },
        { key: "S_CLONE:2", sample: "S_CLONE", chr: "chr8", start: 1000, stop: 1200, pairs: 3, fragments: 3, split: 3, discordant: 0, shared: 0, reads: 3, viruses: { hpv18: 3 }, detail: [] },
      ],
    });
    const t2061 = l1.TRANSFERS[0];
    // 1. Unified lrSummary().n (3 stored IDs > raw meth.n_span=2) in 13-checks.js junction factor
    const jRow = l1.evidenceBalance(t2061).rows.find(r => r.id === "junction");
    assert.ok(jRow?.forText.includes("Long-read span: 3 uninterrupted read(s)"), `13-checks junction must use lrSummary().n=3, got: ${jRow?.forText}`);
    // 2. Overview table filtered to HiFi shows S_HIFI first and links with ?sample=S_HIFI
    const tblHifi = l1.insertionsTable({ mod: "hifi" });
    const rowHref = tblHifi.findAll(n => n.tag === "a" && n.textContent === "Reads")[0]?.attrs?.href ?? "";
    assert.ok(rowHref.includes("sample=S_HIFI"), `HiFi-filtered Reads link must pass sample=S_HIFI, got: ${rowHref}`);
    assert.ok(tblHifi.textContent.replaceAll("\u200b", "").includes("S_HIFI"), "HiFi-filtered table displays S_HIFI as lead sample");
    // 3. viewInsertion respects lastList.filter (mod=hifi), labels heading with share count, and includes modality on dropdown options
    const vi = l1.viewInsertion({ args: ["2061"], query: new URLSearchParams("") }).node;
    assert.ok(vi.textContent.includes("Reads in sample (3 share locus)"), `Expected share-locus heading: ${vi.textContent.slice(0, 300)}`);
    const opts = vi.findAll(n => n.tag === "option" && n.textContent.includes("frag")).map(o => o.textContent);
    assert.ok(opts.length === 3 && opts[0].startsWith("S_HIFI · HiFi ·"), `Expected S_HIFI · HiFi first in dropdown, got: ${JSON.stringify(opts)}`);
    assert.ok(opts.some(o => o.includes("· Bulk WGS ·")) && opts.some(o => o.includes("· Clonal ·")), `Expected modality labels on all dropdown options: ${JSON.stringify(opts)}`);
  });
}

if (failures.length) { console.error(failures.join("\n")); process.exit(1); }
console.log("the page's rules hold");
