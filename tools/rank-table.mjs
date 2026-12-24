// Ranks the insertions of a results document with the page's own code (wallaby/site/js: the checks of 13-checks.js and the order of 10-model.js), without a browser.
//
//   node tools/rank-table.mjs RESULTS [how many = 20] [engine]       results.json, results.page.json or a .gz of one; "engine": the engine's own order
//   node tools/rank-table.mjs tests/fixtures/top200_results.json.gz --accept    checks the acceptance of the ranking (see tests/test_ranking.py)
//   node tools/rank-table.mjs RESULTS --json                         every insertion, in the page's order, with the state of each check and its cautions
//   IDS=1715,6770 node tools/rank-table.mjs RESULTS                  also says what each of these insertions failed
//
// The page's modules are run in a context that has no document, only the few names that the model reads; nothing is drawn.
import { readFileSync } from "node:fs";
import { gunzipSync } from "node:zlib";
import vm from "node:vm";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const root = join(dirname(fileURLToPath(import.meta.url)), "..");
const [path, ...rest] = process.argv.slice(2), accept = rest.includes("--accept"), asJson = rest.includes("--json"), engine = rest.includes("engine"), count = Number(rest.find(each => /^\d+$/.test(each)) ?? 20);
if (!path) { console.error("usage: node tools/rank-table.mjs RESULTS [how many] [engine] [--accept]"); process.exit(2); }
const files = ["00-core", "05-pack", "10-model", "11-filter", "13-checks"].map(name => readFileSync(join(root, "wallaby/site/js", `${name}.js`), "utf8"));
const element = () => new Proxy(function () {}, { get: (_, key) => (key === "style" ? {} : key === Symbol.toPrimitive ? () => "" : element()), apply: () => element(), set: () => true });
const context = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, requestAnimationFrame: run => run(), getComputedStyle: () => ({}), matchMedia: () => ({ matches: false, addEventListener() {} }),
  document: { querySelector: () => null, getElementById: () => null, createElement: element, body: element(), documentElement: element(), addEventListener() {} }, window: {}, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {} };
context.globalThis = context;
vm.createContext(context);
vm.runInContext(`${files.join("\n")}\n;globalThis.__api = { adopt, get TRANSFERS() { return TRANSFERS; }, donorLabel, CHECKS };`, context, { filename: "page.js" });
const api = context.__api, bytes = readFileSync(path), text = (path.endsWith(".gz") ? gunzipSync(bytes) : bytes).toString("utf8");
api.adopt(JSON.parse(text));
const byEngine = [...api.TRANSFERS].sort((a, b) => a.v.rank - b.v.rank), rows = engine ? byEngine : api.TRANSFERS;
const line = (transfer, at) => ({ at, id: transfer.id, engine: transfer.v.rank, level: transfer.v.tier, where: `${transfer.chr}:${transfer.v.point?.recipient ?? transfer.start}`, donor: api.donorLabel(transfer.v.donor), samples: transfer.v.nsamples,
  fragments: transfer.v.fragments, split: transfer.v.chimeric, pairs: transfer.v.hybrid, failed: transfer.v.checks.failed, of: transfer.v.checks.applicable, checks: transfer.v.checks.fingerprint, cautions: transfer.v.flagCodes.join(",") });
if (asJson) {
  console.log(JSON.stringify(rows.map(transfer => ({ id: transfer.id, place: transfer.v.place, engine: transfer.v.rank, level: transfer.v.tier, failed: transfer.v.checks.failed, applicable: transfer.v.checks.applicable, fingerprint: transfer.v.checks.fingerprint, reads: transfer.v.checks.reads,
    states: Object.fromEntries(transfer.v.checks.states.map((state, at) => [context.__api.CHECKS[at].key, state])), ltr: transfer.v.checks.bonus, cautions: transfer.v.flagCodes }))));
  process.exit(0);
}
if (!accept) {
  console.table(rows.slice(0, count).map((transfer, at) => line(transfer, at + 1)));
  for (const id of (process.env.IDS ?? "").split(",").filter(Boolean).map(Number)) {
    const transfer = api.TRANSFERS.find(each => each.id === id);
    console.log(`${id}: place ${transfer.v.place}, engine rank ${transfer.v.rank}, ${transfer.v.checks.fingerprint}`, transfer.v.detail.rows.map(row => `${row.key} ${row.state}${row.value ? ` (${row.value})` : ""}`).join("; "), "|", transfer.v.checks.codes.join(","));
  }
  process.exit(0);
}

// The acceptance: the known sites are in the first 15; the pile-ups of the mitochondrial genome and of KSHV that the engine ranked first are not in the first 10
const top = (list, n) => list.slice(0, n), place = list => id => list.findIndex(each => each.id === id) + 1, at = place(api.TRANSFERS), problems = [];
const known = [["HeLa, HPV18 near PCAT1 on chr8 at 127.2 Mb", api.TRANSFERS.filter(each => each.chr === "chr8" && api.donorLabel(each.v.donor) === "HPV18" && each.v.at > 127.1e6 && each.v.at < 127.3e6)],
  ["HEK293, adenovirus on chr19", api.TRANSFERS.filter(each => each.chr === "chr19" && api.donorLabel(each.v.donor) === "HAdV-5")], ["HIV-1 on chr1", api.TRANSFERS.filter(each => each.chr === "chr1" && api.donorLabel(each.v.donor) === "HIV-1")]];
for (const [name, found] of known) { const best = Math.min(...found.map(each => at(each.id))); if (!found.length || best > 15) problems.push(`${name}: best place ${found.length ? best : "none"}, wanted 15 or better`); }
const first = new Set(top(api.TRANSFERS, 10).map(each => each.id));
for (const each of top(byEngine, 40)) if ((/^(chr)?(m|mt)$/i.test(each.chr) || (api.donorLabel(each.v.donor) === "KSHV" && (each.v.flagCodes.includes("low_uniqueness") || each.v.checks.states[1] === "fail"))) && first.has(each.id)) problems.push(`${each.id} (${each.chr}, ${api.donorLabel(each.v.donor)}) is in the first 10`);
for (const id of [1715, 2566, 6770]) if (at(id) && at(id) <= 20) problems.push(`${id} is in the first 20`);
console.log(JSON.stringify({ insertions: api.TRANSFERS.length, first_ten: top(api.TRANSFERS, 10).map(each => each.id), problems }));
process.exit(problems.length ? 1 : 0);
