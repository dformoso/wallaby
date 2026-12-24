// Checks parts of the page's code that no document test reaches: the reads graph's rules (35-reads.js: copies, weak evidence, the read that crosses a join, the words of the
// pop-up, why a donor match is not drawn to scale, the order in which a long list of rows is cut, the column of the x N badges), the checklist's order and the share of split
// reads (13-checks.js), and the live page's poll (app.js) against a pretend server.
//
//   node tools/page-units.mjs [root of the repository]        prints what failed and exits 1 if anything did (tests/test_page_units.py runs it)
//
// The page's modules are run in a context that has no document, as in tools/rank-table.mjs; nothing is drawn.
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
globalThis.__api = { mergeCopies, weakness, pairLines, crossOf, readsFrom, shareText, byChecks, SHORT, GROUPS, frameOf, planRows, strengthOf, layoutOf, groupedRows, copiesColumn, badgeWidth, FIRST_ROWS, LOOSE };`, context, { filename: "page.js" });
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
  assert.match(api.pairLines(reads.pairs[0], reads).join("\n"), /One read runs from human into KSHV across the join: 56 bases on human, then 94 bases on KSHV/);
});
check("where they fit together in more than one way, the page does not guess: no lengths, and weak if any way is short", () => {
  const reads = api.readsFrom([place([onDonor(500, 593, 56, 0), onDonor(700, 720, 56, 74)])], { donor: "KSHV" }), pair = reads.pairs[0];
  assert.equal(pair.cross.unclear, true);
  assert.equal(pair.cross.least, 21);
  const text = api.pairLines(pair, reads).join("\n");
  assert.match(text, /more than one way: which two make that read is not known/);
  assert.doesNotMatch(text, /56 bases on human/);
  assert.match(text, /KSHV: 500–593, 94 bases/, "every match is still listed");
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

// ---------- the words of the pop-up ----------
const hybrid = (humanMatches, donorMatches) => ({ name: "S1.9", n: 1, group: "hybrid", sure: true, cross: null, human: humanMatches, donor: donorMatches, weak: "" });
const reads = { chr: "chr19", donor: "KSHV" };
check("a hybrid pair with one match on each genome says which read each belongs to", () => {
  const lines = api.pairLines(hybrid([[43192943, 43193093, 0, 0, "+"]], [[4102, 4252, 0, 0, "+"]]), reads);
  same(lines.slice(2), ["One read matches human, chr19: 43,192,943–43,193,093, 151 bases", "Its partner matches KSHV: 4,102–4,252, 151 bases"]);
});
check("the same stretch matched again and again is one line that says how often, and a reverse match is explained once", () => {
  const lines = api.pairLines(hybrid([[100, 249, 0, 0, "-"]], [[25766, 25785, 0, 0, "+"], [25766, 25785, 0, 0, "+"], [25766, 25785, 0, 0, "+"]]), reads);
  assert.equal(lines.filter(text => text.startsWith("KSHV: 25,766–25,785")).length, 1);
  assert.ok(lines.includes("KSHV: 25,766–25,785, 20 bases, matched 3 times"));
  assert.equal(lines.filter(text => text.startsWith("Reverse:")).length, 1);
  assert.ok(lines.some(text => /^The same stretch matches more than once/.test(text)));
});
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
check("a long list is ordered before it is cut: the 40 rows drawn are the chimeric reads with the longest overhang, the longest first", () => {
  const { items } = longPlace(), plan = api.planRows(items, { open: false }), overs = plan.pairs.map(overhang);
  assert.equal(plan.pairs.length, api.FIRST_ROWS);
  assert.ok(plan.pairs.every(pair => pair.group === "chimeric" && !pair.weak));
  same(overs, Array.from({ length: 40 }, (_, at) => 95 - at), "95 down to 56, none missing");
  assert.ok(plan.ranked.filter(pair => !plan.pairs.includes(pair)).every(pair => pair.group !== "chimeric" || overhang(pair) < 56), "no chimeric row that is left out is longer than one that is drawn");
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
check("the weak band is ordered before it is cut too, and an open band always draws its rows however many strong rows there are", () => {
  const { items } = longPlace(), plan = api.planRows(items, { open: true }), weak = plan.pairs.filter(pair => pair.weak), strong = plan.pairs.filter(pair => !pair.weak);
  assert.equal(strong.length, 40);
  assert.equal(weak.length, 40);
  assert.equal(plan.ranked.length, 105 + 80);
  same(weak.slice(0, 30).map(pair => pair.group), Array(30).fill("chimeric"));
  same(weak.slice(0, 30).map(pair => reachOf(pair)), [...weak.slice(0, 30).map(pair => reachOf(pair))].sort((a, b) => b - a), "the weak chimeric reads that come nearest to 35 bases first");
  same(weak.slice(30).map(matchOf), Array.from({ length: 10 }, (_, at) => 79 - at), "of the weak pairs the ones with the longest matches");
  const hidden = plan.ranked.filter(pair => pair.weak && !plan.pairs.includes(pair));
  assert.equal(hidden.length, 80 - 40);
  assert.ok(Math.max(...hidden.map(matchOf)) < 70, "a weak pair that is left out has a shorter match than every weak pair that is drawn");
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
  assert.equal(groups[0].rows.length, 40);
});

// ---------- the x N badges ----------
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
const call = (reads_, resolved, failed, tier = 2, bonus = false, fragments = 5, rank = 1) => ({ v: { checks: { reads: reads_, resolved, failed, bonus }, tier, fragments, rank } });
check("reads kept first, a join read through before pairs alone, then the fewest failed checks", () => {
  const order = [call(false, true, 0), call(true, false, 0), call(true, true, 4), call(true, true, 1)].sort(api.byChecks);
  same(order.map(each => [each.v.checks.reads, each.v.checks.resolved, each.v.checks.failed]), [[true, true, 1], [true, true, 4], [true, false, 0], [false, true, 0]]);
  const tie = [call(true, true, 1, 2, false, 5, 2), call(true, true, 1, 1, false, 3, 3), call(true, true, 1, 1, true, 3, 4), call(true, true, 1, 1, true, 9, 5)].sort(api.byChecks);
  same(tie.map(each => each.v.rank), [5, 4, 3, 2], "equal failures: the engine's level, then the LTR end, then the fragments");
});

// ---------- the live page's poll: results.page.json first, results.json when it is not there or cannot be read ----------
const app = readFileSync(join(root, "wallaby/site/app.js"), "utf8"), polled = app.slice(app.indexOf("function poll("), app.indexOf("\nfunction paintStatus"));
function pollScenario(files) {
  const calls = [], used = [], timers = [];
  const server = { ...files }; // the files that the pretend server has: name: {body, html: true when it answers with a web page}
  const fetch = async (url, options = {}) => {
    const file = server[url], method = options.method ?? "GET";
    calls.push(`${method} ${url}`);
    if (!file) return { ok: false, status: 404, statusText: "Not Found", headers: new Map(), json: async () => { throw new Error("no"); } };
    const headers = new Map(Object.entries({ etag: file.etag ?? `"${url}-${file.body?.generated}"` }));
    return { ok: true, status: 200, statusText: "OK", headers, json: async () => { if (file.html) throw new SyntaxError("Unexpected token <"); return file.body; } };
  };
  const context = { META: { finished: false }, fetch, setTimeout: (fn, ms) => { timers.push([fn, ms]); return timers.length; }, $: () => ({ classList: { toggle() {} } }), say() {}, console };
  context.globalThis = context;
  vm.createContext(context);
  vm.runInContext(`${polled}\nglobalThis.__poll = poll;`, context);
  context.__poll("results.page.json", 4000, body => used.push(body.name), { ask: true, instead: "results.json" });
  return { calls, used, timers, server, async tick(times = 1) { for (let i = 0; i < times; i++) { const [fn] = timers.shift(); await fn(); } } };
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
await checkLater("poll: neither is there: no update, and the poll goes on, less often after trouble", async () => {
  const s = pollScenario({});
  await s.tick(4);
  same(s.used, []);
  assert.equal(s.timers.at(-1)[1], 5000, "after three failures it asks every 5 s");
});

if (failures.length) { console.error(failures.join("\n")); process.exit(1); }
console.log("the page's rules hold");
