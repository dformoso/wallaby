// 90-check: the numbers of this page, checked on the results it holds.
//
// Every number that leads to a list carries data-count (the number) and data-list (which list). The check goes to a page, takes every such number on
// it, follows it as a reader would, and looks at what is there: how many rows the list says it has, how many are drawn, what the heading counts, which
// choices are marked, and whether each row belongs there by the raw document, read a second time by other code than the list's own. It goes on from the
// pages it reaches. Run it at #/check (linked from the bottom of Methods), or as wallabyCheck({ most: 20000 }) in the console, which gives the report back.

let checking = false; // while it runs, drawings are made at once and nothing is announced
let plainNumbers = []; // the numbers written into the page for a reader without the script, read before the script takes their place
function readPrelude() { plainNumbers = [...document.querySelectorAll("#prelude [data-plain]")].map(node => ({ ask: node.dataset.plain, value: Number(node.textContent.replace(/[^\d]/g, "")) })); }

// What the document itself says of an insertion, without the page's own working out
function rawRow(transfer) { const n = Number(transfer.tier) || 0, tier = n === 5 ? 5 : n && transfer.significant === false ? 4 : n; return { tier, disp: transfer.v?.disp ?? "", ev: transfer.v?.evGrade ?? "", reason: transfer.v?.dispReasons ?? [], t5: transfer.v?.t5Bucket ?? "", kind: CONTIG.get(transfer.virus)?.kind ?? "", family: donorFamily(transfer.virus), donor: transfer.virus || transfer.breakpoint?.donor_chrom || transfer.joins?.find(j => j.donor_chrom)?.donor_chrom || CONTIGS[0]?.name || "", samples: transfer.samples ?? [], chr: transfer.chr, where: transfer.where ?? "", genes: (transfer.genes ?? "").split(", "), source: transfer.source === "assembled" ? "assembled" : "library", comp: transfer.compartment === "mitochondrial" || MITOCHONDRIAL.test(transfer.chr ?? "") ? "mitochondrial" : "nuclear", flags: [...(transfer.flags ?? []).map(flag => flag.code), ...(transfer.v?.checks.codes ?? [])] }; } // the cautions that the checks add (13-checks.js) are the page's own, and the lists ask for them like the engine's
function belongs(transfer, f) {
  const raw = rawRow(transfer), tiers = V4_SCHEMA || f.tier === "all" || !GRADED ? null : f.tier ? f.tier.split(",").map(Number) : MAIN;
  const ds = dispOf(f), es = evOf(f);
  return (!ds || ds.includes(raw.disp)) && (!es || es.includes(raw.ev)) && (!f.reason || f.reason.split(",").some(r => raw.reason.includes(r))) && (!tiers || tiers.includes(raw.tier)) && (!f.t5 || csvMatches(raw.t5, f.t5)) && kindMatches(raw.kind, f.kind) && (!f.family || raw.family.toLowerCase() === f.family.toLowerCase()) && (!f.donor.length || f.donor.includes(raw.donor)) && (!f.sample || raw.samples.includes(f.sample)) && (!f.group || raw.samples.some(name => sampleGroupMatches(SAMPLE_GROUP.get(name) ?? "", f.group))) && (!f.age || raw.samples.some(name => ageMatches(SAMPLE_AGE.get(name) ?? null, f.age))) && (!f.mod || raw.samples.some(name => modMatches(SAMPLE_MOD.get(name) ?? "bulk", f.mod))) && (!f.ctx || raw.samples.some(name => ctxMatches(SAMPLE_CTX.get(name) ?? "other", f.ctx))) && (!f.proof || proofMatches(transfer, f.proof)) && (!f.tsd || tsdMatches(transferTsdEnds(transfer), f.tsd)) && (!f.chr || raw.chr === f.chr) && (!f.where || f.where.split(",").includes(raw.where || "unknown")) && (!f.source || raw.source === f.source) && (!f.comp || raw.comp === f.comp)
    && (!f.gene || raw.genes.some(gene => gene.toUpperCase() === f.gene.toUpperCase())) && (!f.shared || raw.samples.length > 1) && (!f.caution || (f.caution === "any" ? raw.flags.length > 0 : f.caution === "none" ? !raw.flags.length : raw.flags.includes(f.caution)));
}

// Joins separate text nodes with a space so adjacent spans (e.g. chr label "12" + count "2") do not glue into "122"
function nodeWords(node) {
  const out = [];
  (function walk(el) {
    for (const c of el.childNodes ?? []) {
      if (c.nodeType === 3) { const s = c.nodeValue.trim(); if (s) out.push(s); }
      else walk(c);
    }
  })(node);
  return out.length ? out.join(" ") : (node.textContent ?? "").trim().replace(/\s+/g, " ");
}

// Lets the browser breathe between pages. Not a timer: those are slowed to one a second in a window that is not on screen.
const breathe = () => new Promise(done => { const { port1, port2 } = new MessageChannel(); port1.onmessage = done; port2.postMessage(0); });

async function wallabyCheck({ most = 1500, progress = () => {} } = {}) {
  const started = performance.now(), problems = [], visited = new Map(), promised = new Map(), queue = [], queued = new Set();
  let numbers = 0, drawn = 0;
  const wrong = (at, what) => { if (problems.length < 200) problems.push({ at, what }); };
  const push = hash => { if (!queued.has(hash)) { queued.add(hash); queue.push(hash); } };

  // where to begin: every kind of page, and the list for every donor and every sample at every evidence level, which is where a number once went wrong
  const levels = GRADED ? ["", "1", "2", "3", "4", "5", "all"] : [""], donors = MULTI ? donorChoices({}).map(row => row.name) : [], samples = SAMPLES.map(sample => sample.name);
  for (const page of ["insertions", "samples", "quality", "donors", "donors?all=1", "genes", "genome", "places", "run", "help", ...(SCREEN && MULTI ? ["donors/samples"] : [])]) push(`#/${page}`);
  for (const tier of levels) for (const page of ["insertions", "samples", "donors", "genes", "genome"]) push(address(page, { tier }));
  for (const tier of levels) for (const donor of donors) push(listHref({ tier, donor: [donor] }));
  for (const tier of levels) for (const sample of samples) push(listHref({ tier, sample }));
  for (const donor of donors.slice(0, 5)) for (const sample of samples.slice(0, 5)) for (const tier of levels) push(listHref({ tier, sample, donor: [donor] }));
  for (const donor of donors.slice(0, 3)) for (const tier of levels) push(`#/insertions?tier=${tier}&virus=${encodeURIComponent(donorKey(donor))}`); // as the pages before this one wrote it
  for (const sample of samples.slice(0, 6)) { push(sampleHref(sample)); push(qualityHref(sample)); push(address(`sample/${encodeURIComponent(sample)}`, { tier: "all" })); }
  for (const contig of CONTIGS.filter(isFound).slice(0, 6)) push(donorHref(contig.name));
  for (const row of selectGenes({ tier: "all" }).slice(0, 6)) push(geneHref(row.gene, { tier: "all" }));
  for (const tier of levels) for (const transfer of select({ tier }).slice(0, 4)) for (const view of ["", "human", "donor", "table"]) push(insertionHref(transfer, { view }));
  for (const locus of selectPlaces({}).slice(0, 2)) push(placeHref(locus));

  const back = location.hash;
  checking = true;
  try {
    for (const { ask, value } of plainNumbers) { numbers++; const now = count(filterFrom(new URLSearchParams(ask))); if (now !== value) wrong("the page before its script ran", `says ${value} for ${ask || "the first list"}, and the list has ${now}`); }
    while (queue.length && visited.size < most) {
      const hash = queue.shift(), made = render({ at: hash, keep: true }), view = $("view"), seen = {};
      const page = route.name === "sample" ? { sample: route.args[0] } : route.name === "gene" ? { gene: route.args[0] } : route.name === "donor" && MULTI ? { donor: [route.args[0]], sample: "" } : {}, filter = tidy({ ...filterFrom(route.query), ...page });
      if (made.title === "Not drawn") wrong(hash, view.textContent.slice(0, 200));
      if (drawers.size) try { redrawAll(); drawn++; } catch (error) { wrong(hash, `a drawing failed: ${error.message}`); }
      // what the page shows
      for (const node of view.querySelectorAll("[data-list][data-rows]")) {
        const name = node.dataset.list, rows = Number(node.dataset.rows), lines = node.querySelectorAll("tbody tr[data-id], tbody tr.go").length, whole = !node.querySelector(".pager");
        seen[name] = rows;
        if (whole ? lines !== rows : lines >= rows) wrong(hash, `the list of ${name} says ${rows} rows and ${lines} are drawn`);
        if (!rows && TRANSFERS.length && !node.querySelector("a[href]")) wrong(hash, `an empty list of ${name} without a way out`);
        if (name !== "insertions") continue;
        for (const line of node.querySelectorAll("tbody tr[data-id]")) if (!belongs(BY_ID.get(Number(line.dataset.id)), filter)) { wrong(hash, `insertion ${line.dataset.id} is listed and does not belong`); break; }
        if (!filter.q && !filter.region) { const second = TRANSFERS.filter(transfer => belongs(transfer, filter)).length; if (second !== rows) wrong(hash, `the document has ${second} such insertions and the list ${rows}`); }
      }
      // the heading of a list counts its rows; a page has one such list, of the kind that it is about
      const about = ["insertions", "genes", "places"].find(name => name in seen);
      for (const total of view.querySelectorAll("[data-total]")) if (Number(total.dataset.total) !== seen[about]) wrong(hash, `the heading counts ${total.dataset.total} and the list has ${seen[about] ?? "no rows"}`);
      // what is marked as chosen has to be what the address asks
      for (const [group, field] of [["Evidence level", "tier"], ["Outcome", "disp"], ["Grade", "ev"], ["Reason", "reason"], ["Category", "kind"], ["Donor", "donor"], ["Sample group", "group"], ["Donor age", "age"], ["Modality", "mod"], ["Tissue context", "ctx"], ["Proof", "proof"], ["TSD & ends", "tsd"]]) {
        const box = view.querySelector(`.choice[aria-label="${group}"]`), marked = box && [...box.querySelectorAll('a[aria-current="true"]')];
        if (!box) continue;
        const vals = marked.map(el => el.getAttribute("data-val") ?? "");
        const got = tidy({ ...filter, [field]: field === "donor" ? vals.filter(Boolean) : vals.join(","), ...page })[field];
        if (!marked.length || String(got) !== String(filter[field])) wrong(hash, `the choice marked under ${group} is not what the address asks`);
      }
      for (const menu_ of view.querySelectorAll('select[data-key^="menu-"], select[data-key="level"]')) {
        const chosen = tidy(filterFrom(parseHash(menu_.value).query));
        if (menu_.dataset.key === "level") {
          const mismatch = V4_SCHEMA ? (chosen.disp !== filter.disp || chosen.ev !== filter.ev) : (chosen.tier !== filter.tier);
          if (mismatch) wrong(hash, `the menu for level shows something else than the address asks`);
        } else {
          const field = menu_.dataset.key.slice(5);
          if (String(chosen[field]) !== String(filter[field]) && !(field in page)) wrong(hash, `the menu for ${field} shows something else than the address asks`);
        }
      }
      visited.set(hash, seen);
      // the numbers on it, and where they lead
      for (const node of view.querySelectorAll("[data-count]")) {
        const target = node.getAttribute("href") ?? node.value, value = Number(node.dataset.count), text = nodeWords(node);
        if (node.offsetParent === null && node.tagName === "A" && !node.closest("details")) continue; // not shown at this width
        numbers++;
        const said = text.match(/\d[\d,]*/g)?.map(found => Number(found.replaceAll(",", ""))) ?? [];
        if (said.length && !said.includes(value)) wrong(hash, `"${text}" stands for ${value}`);
        const list = promised.get(target) ?? [];
        list.push({ from: hash, text, value, name: node.dataset.list });
        promised.set(target, list);
        push(target);
      }
      if (visited.size % 20 === 0) { progress(visited.size, queue.length, problems.length); await breathe(); }
    }
  } finally {
    checking = false;
    try { history.replaceState(null, "", back); } catch { /* the address did not change */ }
  }
  let followed = 0;
  for (const [target, list] of promised) {
    const seen = visited.get(target);
    if (!seen) continue;
    for (const { from, text, value, name } of list) { followed++; if (seen[name] !== value) wrong(from, `"${text}" leads to ${target}, which lists ${seen[name] ?? "no such list"} instead of ${value}`); }
  }
  return { ok: !problems.length, pages: visited.size, numbers, followed, notFollowed: numbers - followed - plainNumbers.length, drawn, plain: plainNumbers.length, samples: SAMPLES.length, insertions: TRANSFERS.length, seconds: Math.round((performance.now() - started) / 100) / 10, problems };
}
window.wallabyCheck = wallabyCheck;

function viewCheck() {
  const root = h("div", { class: "stack prose" }), out = h("div", { class: "stack-s", role: "status" });
  const run = async most => {
    const report = await wallabyCheck({ most, progress: (done, left, bad) => say(note, `${number(done)} pages visited, ${number(left)} to go${bad ? `, ${number(bad)} problems so far` : ""}…`) });
    lastCheck = report;
    render({ keep: true });
  }, note = h("p", null, ""), button = (text, most, main) => h("button", { class: main ? "btn main" : "btn", type: "button", onclick: () => { $("announce").textContent = "The check has begun"; showChecking(note); run(most); } }, text);
  root.append(pageHead("Check the numbers", "Audits every insertion count across the site by opening its linked list and recounting."),
    h("div", { class: "row" }, button("Check now", 1500, true), button("Deep check (20,000 pages)", 20000)), out);
  if (lastCheck) {
    const { ok, pages, numbers, followed, notFollowed, drawn, seconds, problems, plain } = lastCheck;
    out.append(notice(ok ? "good" : "bad", h("p", null, bold(ok ? "All checks passed." : `${plural(problems.length, "problem")} found.`), notFollowed > 0 ? ` (${number(notFollowed)} links outside the page cap were skipped.)` : "")));
    out.append(facts([
      { label: "Pages", value: number(pages) },
      { label: "Numbers checked", value: number(numbers) },
      { label: "Lists matched", value: number(followed) },
      { label: "Drawings", value: number(drawn) },
      plain ? { label: "Plain HTML", value: number(plain) } : null,
      { label: "Time", value: `${number(seconds)} s` },
    ]));
    if (problems.length) out.append(tableFrom({ head: ["Where", "What"], rows: problems.map(each => [h("a", { href: each.at.startsWith("#") ? each.at : "#/" }, short(each.at, 70)), h("span", { class: "wrapok" }, each.what)]) }));
  }
  return finish("Check the numbers", root, "check");
}
let lastCheck = null;
// While the check goes through the pages, a sheet over them says how far it is
function showChecking(note) {
  document.querySelector(".checking")?.remove();
  document.body.append(h("div", { class: "checking" }, h("div", null, h("h2", null, "Checking the numbers"), note)));
  const wait = setInterval(() => { if (!checking) { clearInterval(wait); document.querySelector(".checking")?.remove(); } }, 200);
}
