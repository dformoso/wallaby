// Ranks the insertions of a results document with the page's own code (wallaby/site/js: the checks of 13-checks.js and the order of 10-model.js), without a browser.
//
//   node tools/rank-table.mjs RESULTS [how many = 20] [engine]       results.json, results.page.json or a .gz of one; "engine": the engine's own order
//   node tools/rank-table.mjs tests/fixtures/top200_results.json.gz --accept    checks the acceptance of the ranking (see tests/test_ranking.py)
//   node tools/rank-table.mjs RESULTS --json                         every insertion, in the page's order, with the state of each check, its cautions and `held`
//   node tools/rank-table.mjs RESULTS --lists                        the rows of the lists that the page opens (the default list, the calls that the engine's checks held back), by id
//   IDS=1715,6770 node tools/rank-table.mjs RESULTS                  also says what each of these insertions failed
//
// For results made with the engine's new tier rule (calls lowered to Possible carry `held`, and the cautions short_overhang, short_mates and donor_absent say which check lowered them),
// --accept also holds the page to what the rule asks of it: each of those cautions fails the check of the same name, a held call is told by the caution "held back" first of its cautions,
// is not in the default list and is found by the filter (caution=held, or the old form held=1), and among calls that fail as many checks a held call is never above one that is not.
//
// The page's modules are run in a context that has no document, only the few names that the model reads; nothing is drawn.
import { readFileSync } from "node:fs";
import { gunzipSync } from "node:zlib";
import vm from "node:vm";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const root = join(dirname(fileURLToPath(import.meta.url)), "..");
const [path, ...rest] = process.argv.slice(2), accept = rest.includes("--accept"), asJson = rest.includes("--json"), asLists = rest.includes("--lists"), engine = rest.includes("engine"), count = Number(rest.find(each => /^\d+$/.test(each)) ?? 20);
if (!path) { console.error("usage: node tools/rank-table.mjs RESULTS [how many] [engine] [--accept]"); process.exit(2); }
const files = ["00-core", "05-pack", "10-model", "11-filter", "13-checks"].map(name => readFileSync(join(root, "wallaby/site/js", `${name}.js`), "utf8"));
const element = () => new Proxy(function () {}, { get: (_, key) => (key === "style" ? {} : key === Symbol.toPrimitive ? () => "" : element()), apply: () => element(), set: () => true });
const context = { console, performance, URL, URLSearchParams, Intl, structuredClone, setTimeout, clearTimeout, requestAnimationFrame: run => run(), getComputedStyle: () => ({}), matchMedia: () => ({ matches: false, addEventListener() {} }),
  document: { querySelector: () => null, getElementById: () => null, createElement: element, body: element(), documentElement: element(), addEventListener() {} }, window: {}, localStorage: { getItem: () => null, setItem() {} }, location: { hash: "", protocol: "file:" }, navigator: {}, history: {} };
context.globalThis = context;
vm.createContext(context);
vm.runInContext(`${files.join("\n")}\n;globalThis.__api = { adopt, get TRANSFERS() { return TRANSFERS; }, donorLabel, CHECKS, select, count, filterFrom, get PROVEN() { return PROVEN_BY_ENGINE; } };`, context, { filename: "page.js" });
const api = context.__api, bytes = readFileSync(path), text = (path.endsWith(".gz") ? gunzipSync(bytes) : bytes).toString("utf8");
api.adopt(JSON.parse(text));
const byEngine = [...api.TRANSFERS].sort((a, b) => a.v.rank - b.v.rank), rows = engine ? byEngine : api.TRANSFERS;
const line = (transfer, at) => ({ at, id: transfer.id, engine: transfer.v.rank, level: transfer.v.tier, where: `${transfer.chr}:${transfer.v.point?.recipient ?? transfer.start}`, donor: api.donorLabel(transfer.v.donor), samples: transfer.v.nsamples,
  fragments: transfer.v.fragments, split: transfer.v.chimeric, pairs: transfer.v.hybrid, failed: transfer.v.checks.failed, of: transfer.v.checks.applicable, checks: transfer.v.checks.fingerprint, cautions: transfer.v.flagCodes.join(",") });
if (asJson) {
  console.log(JSON.stringify(rows.map(transfer => ({ id: transfer.id, place: transfer.v.place, engine: transfer.v.rank, level: transfer.v.tier, held: transfer.v.held, resolved: transfer.v.checks.resolved, failed: transfer.v.checks.failed, applicable: transfer.v.checks.applicable, fingerprint: transfer.v.checks.fingerprint, reads: transfer.v.checks.reads,
    states: Object.fromEntries(transfer.v.checks.states.map((state, at) => [context.__api.CHECKS[at].key, state])), ltr: transfer.v.checks.bonus, cautions: transfer.v.flagCodes }))));
  process.exit(0);
}
// The lists that the page opens: the default one (confirmed and probable), and the calls that the engine's checks held back, as the address asks for them
const heldAsked = { caution: "held", tier: "all" }, ids = list => list.map(each => each.id);
if (asLists) {
  console.log(JSON.stringify({ engine_checks: api.PROVEN, insertions: api.TRANSFERS.length, default: ids(api.select({})), held: ids(api.select(heldAsked)), held_old_address: ids(api.select(api.filterFrom(new URLSearchParams("held=1&tier=all")))),
    possible: api.count({ tier: "3" }), possible_held: api.count({ tier: "3", caution: "held" }), all: api.count({ tier: "all" }) }));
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

// Results made with the engine's new tier rule: what the page owes to the engine's checks (see the head of this file)
const extra = {};
if (api.PROVEN) {
  const heldCalls = api.TRANSFERS.filter(each => each.v.held), main = api.select({}), listed = api.select(heldAsked), key = name => api.CHECKS.findIndex(each => each.key === name);
  Object.assign(extra, { default_list: main.length, held: heldCalls.length });
  // every caution of the engine fails the check of the same name, whatever the page's own numbers say
  for (const [code, check] of [["short_overhang", "reach"], ["short_mates", "pairs"], ["donor_absent", "donor"]]) {
    for (const each of api.TRANSFERS) if (each.v.engineCodes.includes(code) && each.v.checks.states[key(check)] !== "fail") problems.push(`${each.id} has the caution ${code} and the check ${check} does not fail`);
  }
  // a call that is Confirmed, Probable or held back has been told its check of the donor, one that is neither has not (not known, not counted)
  for (const each of api.TRANSFERS) {
    const told = (each.v.tier >= 1 && each.v.tier <= 2) || each.v.held > 0 || each.v.engineCodes.includes("donor_absent"), state = each.v.checks.states[key("donor")];
    if (told ? state === "na" : state !== "na") problems.push(`${each.id} has the check of the donor ${state}, ${told ? "and the engine told it" : "and the engine did not"}`);
  }
  // the default list is the engine's: levels 1 and 2 only, none of them held back; each held call is Possible, says so first, and is found by the filter in both of its forms
  if (main.length !== api.TRANSFERS.filter(each => each.v.tier >= 1 && each.v.tier <= 2).length || main.some(each => each.v.held)) problems.push("the default list is not the confirmed and probable calls alone");
  if (listed.length !== heldCalls.length || api.select(api.filterFrom(new URLSearchParams("held=1&tier=all"))).length !== heldCalls.length) problems.push(`the filter lists ${listed.length} calls and ${heldCalls.length} were held back`);
  for (const each of heldCalls) {
    if (each.v.tier !== 3) problems.push(`${each.id} is held back and its level is ${each.v.tier}`);
    if (each.v.flagCodes[0] !== "held" || each.v.flags[0].code !== "held") problems.push(`${each.id} does not say first that it was held back`);
    if (!/^Held back: the engine's earlier rule would have called this (confirmed|probable), /.test(each.v.flags[0].text)) problems.push(`${each.id}: the words of the caution are not the words`);
  }
  for (const id of [16023, 6770, 1715, 2566]) { // the places of the real run that the engine's checks lowered: not in the default list, held back, and found by the filter
    const found = api.TRANSFERS.find(each => each.id === id);
    if (found && (!found.v.held || main.includes(found) || !listed.includes(found))) problems.push(`${id} should be held back, out of the default list and found by the filter`);
  }
  // among calls that fail as many checks (and keep their reads, and have or have not a join read through), a held call is never above one that is not
  const first = new Map();
  for (const each of api.TRANSFERS) {
    const group = [each.v.checks.reads, each.v.checks.resolved, each.v.checks.failed].join();
    if (each.v.held) { if (!first.has(group)) first.set(group, each.id); } else if (first.has(group)) problems.push(`${each.id} is not held back and stands below ${first.get(group)}, which is, and fails as many checks`);
  }
}
console.log(JSON.stringify({ insertions: api.TRANSFERS.length, first_ten: top(api.TRANSFERS, 10).map(each => each.id), ...extra, problems }));
process.exit(problems.length ? 1 : 0);
