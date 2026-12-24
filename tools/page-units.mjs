// Checks parts of the page's code that no document test reaches: the reads graph's rules (35-reads.js: copies, weak evidence, the read that crosses a join, the words of the
// pop-up), the checklist's order and the share of split reads (13-checks.js), and the live page's poll (app.js) against a pretend server.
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
globalThis.__api = { mergeCopies, weakness, pairLines, crossOf, readsFrom, shareText, byChecks, SHORT, GROUPS, frameOf };`, context, { filename: "page.js" });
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
