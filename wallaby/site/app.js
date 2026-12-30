// app: the addresses, the top bar, search and the keys, a run in progress, and the start.
// The page is one file: the results are inside it, compressed, so it opens from a folder as well as from a server.

const VIEWS = {
  "": viewInsertions, insertions: viewInsertions, ageing: viewAgeing, insertion: viewInsertion, places: viewPlaces, place: viewPlace,
  samples: viewSamples, sample: viewSample, quality: viewQuality, donors: viewDonors, donor: viewDonor,
  genes: viewGenes, gene: viewGene, genome: viewGenome, run: viewRun, help: viewHelp, check: viewCheck,
};
// Addresses of the page before this one, and what they are called now
const MOVED = {
  verdict: () => address("ageing"),
  site: ({ args }) => address(`insertion/${args[0]}`), locus: ({ args }) => address(`place/${encodeURIComponent(args[0] ?? "")}`),
  library: ({ args, query }) => (args[0] ? donorHref(args[0], Object.fromEntries(query)) : address("donors", { q: query.get("q"), all: true })),
  screen: ({ query }) => address("donors/samples", { q: query.get("q") }),
  how: () => address("help"),
  methods: () => address("help"),
  search: ({ query }) => listHref({ q: query.get("q") ?? "", tier: "all" }),
  donor: ({ args, query }) => { const name = query.get("show") && donorFromKey(query.get("show")); return args[0] ? null : name ? donorHref(name) : CONTIGS.length === 1 ? donorHref(CONTIGS[0].name) : address("donors"); },
};
let route = { name: "", args: [], query: new URLSearchParams() };

// ---------- Where the reader is: a hash that holds the page and all that was asked of it. There is no other state behind a list. ----------

function parseHash(hash = location.hash) {
  const [path, query = ""] = hash.replace(/^#\/?/, "").split("?");
  const parts = path.split("/").filter(Boolean).map(piece => { try { return decodeURIComponent(piece); } catch { return piece; } });
  return { name: parts[0] ?? "", args: parts.slice(1), query: new URLSearchParams(query) };
}
const pathOf = hash => hash.replace(/^#\/?/, "").split("?")[0].replace(/^insertions$/, "");
// Goes to an address. `replace` makes no step in the history, for what is typed letter by letter.
function goTo(hash, { replace = false } = {}) {
  if (hash === location.hash) return;
  clicked = true;
  if (!replace) { location.hash = hash; return; }
  try { history.replaceState(null, "", hash); } catch { location.hash = hash; return; }
  render({ keep: true });
}

const positions = new Map(); // where each page was scrolled to, for going back
let clicked = false; // the last move was made here, forward; not with the browser's own back and forward
let current = ""; // the address that is drawn
let firstDraw = true;

// Draws the page that an address asks for. `keep`: the reader stays where they are on it. `at`: another address than the browser's, for the check of the numbers.
function render({ keep = false, at } = {}) {
  const started = performance.now(), focused = focusedPart();
  route = parseHash(at ?? location.hash);
  const moved = MOVED[route.name]?.(route);
  if (moved) { route = parseHash(moved); if (at == null) try { history.replaceState(null, "", moved); } catch { /* the address stays as it was; the page is the right one */ } }
  const here = window.scrollY;
  hideTip();
  closeTerms();
  forgetDraws();
  if (typeof runLive !== "undefined") runLive = null;
  let made;
  try {
    made = (VIEWS[route.name] ?? viewMissing)(route);
  } catch (error) {
    console.error(error);
    made = finish("Not drawn", h("div.stack", pageHead("This page could not be drawn"), notice("bad", h("p", error?.message ?? String(error)), h("p", "The other pages may still work."))), "");
  }
  $("view").replaceChildren(made.node);
  if (checking) return made;
  document.title = `${made.title} · ${META.title ?? "Wallaby"}`;
  current = location.hash;
  drawBar(made.tab);
  const target = keep ? here : clicked ? 0 : positions.get(location.hash) ?? 0;
  window.scrollTo({ top: target, behavior: "instant" });
  const built = Math.round(performance.now() - started);
  window.__timing = { page: route.name || "insertions", built, drawn: null }; // milliseconds, for whoever wants to know how fast the page is
  later(() => {
    const drawing = performance.now();
    redrawAll();
    if (target) window.scrollTo({ top: target, behavior: "instant" }); // the drawings have made the page longer
    window.__timing.drawn = Math.round(performance.now() - drawing);
    if (keep && focused && (!document.activeElement || document.activeElement === document.body)) restoreFocus(focused); // a button that the drawings made, such as the band of weak reads
  });
  if (keep) restoreFocus(focused);
  else { if (!firstDraw && !target) $("view-title")?.focus({ preventScroll: true }); announce(made.title); }
  firstDraw = false;
  clicked = false;
  return made;
}
// What has the focus, by its name, so that a page drawn again gives it back: a chip that was pressed, a field being typed in
function focusedPart() {
  const node = document.activeElement, key = node?.dataset?.key;
  return key ? { key, from: node.selectionStart, to: node.selectionEnd, value: node.value } : null;
}
function restoreFocus(part) {
  if (!part) return;
  const node = [...$("view").querySelectorAll("[data-key]")].find(each => each.dataset.key === part.key);
  if (!node) return;
  node.focus({ preventScroll: true });
  if (part.from != null && node.setSelectionRange) { if (node.value.trim() === part.value.trim()) node.value = part.value; try { node.setSelectionRange(part.from, part.to); } catch { /* a field without a caret */ } }
}
const viewMissing = () => notFound("There is no such page", "This address is not one of the pages here.", h("a", { href: listHref({}) }, "The putative insertions"), "");

addEventListener("hashchange", event => {
  const before = new URL(event.oldURL).hash;
  if (location.hash === current) return;
  positions.set(before, window.scrollY);
  render({ keep: clicked && pathOf(before) === pathOf(location.hash) }); // the same page asked something else: the reader stays where they are
});
document.addEventListener("click", event => { if (event.target.closest?.('a[href^="#/"]')) clicked = true; }, true);

// ---------- The top bar ----------

const THEMES = [["auto", "◐", "System"], ["light", "☀", "Light"], ["dark", "☾", "Dark"]];
function drawBar(tab) {
  const first = BY_ID.get(lastInsertion) ?? select({})[0] ?? TRANSFERS[0];
  const barTab = tab === "quality" ? "samples" : ["genes", "genome"].includes(tab) ? "where" : tab;
  $("tab-reads").hidden = !first;
  if (first) $("tab-reads").href = insertionHref(first);
  const ageTab = $("tab-ageing");
  if (ageTab) ageTab.hidden = !HAS_AGES && !DOC?.ageing;
  $("tab-donors").textContent = MULTI ? "Donors" : "Donor";
  $("tab-where").href = address(ANNOTATED ? "genes" : "genome");
  $("tab-where").textContent = ANNOTATED ? "Genes" : "Genome";
  $("fixture").hidden = !META.fixture;
  for (const link of $("tabs").children) if (link.dataset.view === barTab) link.setAttribute("aria-current", "page"); else link.removeAttribute("aria-current");
}
function paintTheme(mode) {
  const i = Math.max(0, THEMES.findIndex(([k]) => k === mode)), [, glyph, label] = THEMES[i], [, , nextLabel] = THEMES[(i + 1) % THEMES.length];
  const btn = $("theme-btn");
  if (!btn) return;
  btn.textContent = glyph;
  btn.setAttribute("aria-label", `Theme: ${label} (click for ${nextLabel})`);
  btn.title = `Theme: ${label} (click for ${nextLabel})`;
}
function applyTheme(mode) {
  store.set("theme", mode);
  if (mode === "auto") document.documentElement.removeAttribute("data-theme"); else document.documentElement.dataset.theme = mode;
  paintTheme(mode);
  later(redrawAll);
}
function wireBar() {
  $("lens").append(icon("search"));
  $("theme-btn").onclick = () => {
    const cur = store.get("theme", "auto"), i = Math.max(0, THEMES.findIndex(([k]) => k === cur));
    applyTheme(THEMES[(i + 1) % THEMES.length][0]);
  };
  applyTheme(store.get("theme", "auto"));
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => redrawAll());
  document.addEventListener("click", event => {
    if (!event.target.closest?.(".search")) $("suggest").hidden = true;
    if (!event.target.closest?.(".term, #explain")) closeTerms();
  });
  addEventListener("scroll", () => { hideTip(); closeTerms(); }, { passive: true });
}

function wireSearch() {
  const input = $("search"), box = $("suggest");
  let found = [], active = 0;
  const close = () => { box.hidden = true; input.setAttribute("aria-expanded", "false"); input.removeAttribute("aria-activedescendant"); };
  const draw = () => {
    if (!input.value.trim()) return close();
    box.hidden = false;
    input.setAttribute("aria-expanded", "true");
    box.replaceChildren(...found.map((each, at) => h("a", { href: each.href, id: `match-${at}`, role: "option", "aria-selected": String(at === active), "data-count": each.count, "data-list": each.count != null ? "insertions" : undefined, onclick: () => { input.value = ""; close(); } },
      h("span.kind", each.kind), h("span", each.label, h("small", each.sub)))));
    if (!found.length) box.append(h("p", "Nothing by that name — press Enter to search all calls."));
    if (found.length) input.setAttribute("aria-activedescendant", `match-${active}`); else input.removeAttribute("aria-activedescendant");
  };
  let lastQuery = "";
  const runSearch = debounce(() => { if (!input.value.trim()) return; found = searchAll(input.value); lastQuery = input.value; active = 0; draw(); }, 70);
  const leave = () => { input.value = ""; lastQuery = ""; close(); input.blur(); };
  input.addEventListener("input", () => { if (!input.value.trim()) { lastQuery = ""; found = []; close(); return; } runSearch(); });
  input.addEventListener("focus", () => { if (input.value.trim()) { if (input.value !== lastQuery) { found = searchAll(input.value); lastQuery = input.value; active = 0; } draw(); } });
  input.addEventListener("keydown", event => {
    if (event.key === "ArrowDown" || event.key === "ArrowUp") { active = clamp(active + (event.key === "ArrowDown" ? 1 : -1), 0, Math.max(0, found.length - 1)); draw(); event.preventDefault(); }
    else if (event.key === "Enter" && input.value.trim()) { if (input.value !== lastQuery) { found = searchAll(input.value); lastQuery = input.value; active = 0; } const target = found[active]?.href ?? listHref({ q: input.value, tier: "all" }); leave(); goTo(target); event.preventDefault(); }
    else if (event.key === "Escape") leave();
  });
}

document.addEventListener("keydown", event => {
  if (event.key === "Escape") { closeTerms(); hideTip(); return; }
  if (event.target.closest?.("input, textarea, select, [contenteditable]") || event.ctrlKey || event.metaKey || event.altKey) return;
  if (event.key === "/") { $("search").focus(); event.preventDefault(); }
  else if (event.key === "?") goTo(address("help", { part: "keys" }));
  else if (event.key === "j" || event.key === "k") step(event.key === "j" ? 1 : -1);
});
// j and k: the next and the previous insertion on the page of one, the next and the previous row in a table
function step(way) {
  if (route.name === "insertion") { const link = document.querySelector(`[data-key="step${way}"][href]`); if (link) goTo(link.getAttribute("href")); return; }
  const links = [...document.querySelectorAll("#view tr.go a.see, #view tr.go td:first-child a")], at = links.indexOf(document.activeElement);
  const next = links[clamp((at < 0 ? (way > 0 ? -1 : links.length) : at) + way, 0, links.length - 1)];
  next?.focus({ preventScroll: true });
  next?.scrollIntoView({ block: "nearest" });
}

function drawFoot() {
  const when = META.generated ? new Date(META.generated).toLocaleString(undefined, { dateStyle: "medium", timeStyle: "short" }) : "";
  const foot = $("foot");
  say(foot, when ? `Updated ${when}` : "");
  const bar = foot?.closest?.("footer");
  if (bar) bar.hidden = !when;
}

// ---------- A run in progress: status.json each second, and results.json when it has changed ----------

const served = location.protocol === "http:" || location.protocol === "https:";
let changed = performance.now(), lastTime = null, moving = false, pendingRender = false, lastRunPaint = 0, liveAddons = null; // moving: the time in status.json has changed while this page watched
const SKEW = 120; // seconds that the clock of the reader's machine may differ from the engine's, and that a busy run may be silent

// How long the run has been silent, in seconds. A page that has just been opened has only the engine's own time to go by. Once that time has been seen
// to change, this page's own stopwatch says it better, whatever the two clocks think.
function silence(status) {
  const watched = (performance.now() - changed) / 1000;
  return moving || !finite(status.time) ? watched : Math.max(watched, Date.now() / 1000 - status.time);
}
function ago(seconds) {
  const minutes = Math.floor(seconds / 60), hours = Math.floor(minutes / 60), days = Math.floor(hours / 24);
  return days ? `${plural(days, "day")}${hours % 24 ? ` ${hours % 24} h` : ""}` : hours ? `${hours} h ${minutes % 60} min` : `${minutes} min`;
}
// The time of the last news, with the date when that was not today
function newsTime(seconds) {
  const when = new Date(seconds * 1000), today = when.toDateString() === new Date().toDateString();
  return when.toLocaleString(undefined, { ...(today ? {} : { day: "numeric", month: "short" }), hour: "2-digit", minute: "2-digit", hourCycle: "h23" });
}

function follow() {
  if (!served || META.finished !== false || following) return;
  following = true;
  $("live").hidden = false;
  const statusUrl = /\/out_enriched(\/|$)/.test(String(location.pathname ?? "")) ? "../out/status.json" : "status.json";
  poll(statusUrl, 1000, paintStatus, statusUrl !== "status.json" ? { instead: "status.json" } : undefined);
  poll("results.page.json", 4000, update, { ask: true, instead: "results.json" }); // the packed form of results.json; a run that does not write it, or not yet, has the whole results.json instead
  render({ keep: true });
}
const onVis = fn => document.addEventListener("visibilitychange", () => !document.hidden && fn(), { once: true });

// Asks for a file every so often until the run has finished; after trouble it asks less often. `ask`: first ask whether the file is another one than
// before, because the results of many samples are large and need not be fetched and read again when nothing is new. `instead`: a file to ask for when the first
// is not there or cannot be read, for that time only: the first is asked for again at the next one.
function poll(first, every, use, { ask = false, instead = "" } = {}) {
  let trouble = 0;
  const known = new Map(); // what each file looked like when it was last read
  const markOf = response => response.headers.get("etag") ?? [response.headers.get("last-modified"), response.headers.get("content-length")].filter(Boolean).join(" ");
  const read = async url => { // true when the file was there and is taken in (or is the same as the one that was)
    try {
      if (ask) {
        const head = await fetch(url, { method: "HEAD", cache: "no-store" }).catch(() => null), mark = head?.ok ? markOf(head) : "";
        if (mark && mark === known.get(url)) return true;
        if (mark) known.set(url, mark);
      }
      const response = await fetch(url, { cache: "no-store" });
      if (!response.ok) throw new Error(response.statusText);
      use(await response.json());
      return true;
    } catch {
      known.delete(url);
      return false;
    }
  };
  const tick = async () => {
    if (META.finished !== false) return;
    if (typeof document !== "undefined" && document.hidden) return onVis(tick);
    const found = (await read(first)) || (instead !== "" && (await read(instead)));
    trouble = found ? 0 : trouble + 1;
    if (first.endsWith("status.json")) {
      $("live").classList.toggle("lost", trouble > 2);
      if (trouble > 2) { say($("live-state"), "No contact"); say($("live-count"), ""); say($("live-active"), "The run cannot be followed: status.json cannot be read, so this may be a saved copy of a run that has stopped. Trying again."); }
    }
    setTimeout(tick, trouble > 2 ? 5000 : every);
  };
  setTimeout(tick, first.endsWith("status.json") ? 0 : every);
}

function pctOf(each) {
  if (each?.stage === "waiting" || each?.stage === "queued") return null;
  if (finite(each?.pct)) return clamp(each.pct, 0, 100);
  const m = /(?<!\.)\b(\d+)\s*(?:of|\/)\s*(\d+)\b(?!\.)/.exec(each?.note ?? "");
  return m && Number(m[2]) > 0 ? clamp(100 * Number(m[1]) / Number(m[2]), 0, 100) : null;
}

function paintStatus(status) {
  const entries = Object.entries(status.samples ?? {});
  const isLr = n => typeof isLrSample === "function" && typeof BY_SAMPLE !== "undefined" && isLrSample(BY_SAMPLE.get(n));
  let total = 0, done = 0, failed = 0, different = false, pctMoved = false;
  const workingEntries = [], failedEntries = [], effCounts = new Map(), nextStages = new Map();
  for (const pair of entries) {
    const [name, each] = pair, st = each.stage, qd = isQueuedDownload(each), eff = qd ? "waiting" : st;
    const prev = liveStages.get(name), pct = pctOf(each);
    if (prev?.stage !== st) different = true;
    if (prev?.pct !== pct) pctMoved = true;
    nextStages.set(name, { stage: st, since: each.since, message: each.message, note: each.note, pct, reused: Boolean(each.reused) });
    if (isLr(name)) continue;
    total++;
    effCounts.set(eff, (effCounts.get(eff) ?? 0) + 1);
    if (st === "done") done++;
    else if (st === "failed") { failed++; failedEntries.push(pair); }
    else if (st !== "queued" && st !== "waiting" && !qd) workingEntries.push(pair);
  }
  if (status.time !== lastTime) { moving = lastTime != null; [lastTime, changed] = [status.time, performance.now()]; }
  const silent = silence(status), was = stalled;
  stalled = silent > SKEW;
  $("live").classList.toggle("stalled", stalled && (!liveControl || liveControl.state === "running"));
  say($("live-state"), ({ paused: "Paused", stopped: "Stopped" })[liveControl?.state] ?? (stalled ? "Stopped?" : "Running"));
  const target = status.cohort_target || META.cohort_target || 0;
  const batchText = `${number(done)} of ${plural(total, "sample")} done`;
  say($("live-count"), target > total ? `${number(done)} of ${number(target)} WGS done (${batchText} in batch).` : `${batchText}.`);
  const activeCount = workingEntries.length;
  const queuedCount = Math.max(0, total - done - failed - activeCount);
  const denom = Math.max(target, total);
  const bar = $("live-bar");
  let cohort = $("live-cohort");
  if (denom > 0) {
    if (!cohort && bar?.parentElement) {
      const track = h("span.cohort-track", h("b.ct-done"), h("b.ct-work"), h("b.ct-fail"), h("i.ct-batch"));
      if (typeof tipOn === "function") tipOn(track, () => track.dataset?.tip || "");
      cohort = h("div.cohort-bar", { id: "live-cohort", role: "progressbar", "aria-valuemin": "0", "aria-valuemax": String(denom) },
        track,
        h("small.cohort-pct"));
      bar.parentElement.insertBefore(cohort, bar);
    }
    if (cohort) {
      const pct = clamp(done / denom * 100, 0, 100);
      cohort.hidden = false;
      cohort.setAttribute("aria-valuenow", String(done));
      cohort.setAttribute("aria-valuemax", String(denom));
      cohort.setAttribute("aria-label", `${number(done)} of ${number(denom)}${target > total ? " WGS" : ""} done (${fixed(pct, 1)}%)`);
      const track = cohort.firstElementChild;
      const [ctDone, ctWork, ctFail, ctBatch] = track.children;
      ctDone.style.width = `${pct}%`;
      ctWork.style.width = `${clamp(activeCount / denom * 100, 0, 100)}%`;
      ctWork.style.minWidth = activeCount ? "3px" : "0";
      ctFail.style.width = `${clamp(failed / denom * 100, 0, 100)}%`;
      ctFail.style.minWidth = failed ? "3px" : "0";
      if (target > total) {
        ctBatch.hidden = false;
        ctBatch.style.left = `${(total / denom * 100).toFixed(2)}%`;
      } else {
        ctBatch.hidden = true;
      }
      if (track.dataset) track.dataset.tip = `${number(done)} done · ${number(activeCount)} active${failed ? ` · ${number(failed)} failed` : ""} · ${number(queuedCount)} queued${target > total ? ` (batch ${number(total)} of ${number(target)} WGS)` : ""}`;
      say(cohort.lastElementChild, `${fixed(pct, 1)}% of ${number(denom)}${target > total ? " WGS" : ""}`);
    }
  } else if (cohort) {
    cohort.hidden = true;
  }
  const stagePri = { evidence: 0, aligning: 1, archiving: 2, scanning: 3, reading: 4 };
  const items = [];
  if (failed > 0 && failed <= 3) {
    for (const [name, each] of failedEntries) {
      items.push({ key: `f:${name}`, stage: "failed", ind: false, fillPct: 100, href: sampleHref(name), label: "! failed", tip: liveJobTipLines(name, `Failed${each.message ? ` — ${each.message}` : ""}`).join("\n") });
    }
  } else if (failed > 3) {
    const names = failedEntries.map(([name]) => name);
    items.push({ key: "f:many", stage: "failed", ind: false, fillPct: 100, href: "#/samples", label: `! ${number(failed)} failed`, tip: `Failed (${number(failed)}): ${names.slice(0, 8).join(", ")}${failed > 8 ? ` …+${failed - 8}` : ""}` });
  }
  const sortedWork = [...workingEntries].sort(([an, ae], [bn, be]) => {
    const pa = stagePri[ae.stage] ?? 9, pb = stagePri[be.stage] ?? 9;
    if (pa !== pb) return pa - pb;
    const qa = pctOf(ae) ?? -1, qb = pctOf(be) ?? -1;
    return (qb - qa) || an.localeCompare(bn);
  });
  for (const [name, each] of sortedWork) {
    const p = pctOf(each), hasPct = p != null, pct = hasPct ? p : 0;
    const label = each.stage === "reading" ? `↓ ${Math.round(pct)}%`
      : each.stage === "scanning" ? (hasPct ? `scan ${Math.round(pct)}%` : "scanning")
        : each.stage === "archiving" ? (hasPct ? `archive ${Math.round(pct)}%` : "archiving")
          : each.stage === "aligning" ? "aligning"
            : each.stage === "evidence" ? "calling"
              : stageWord(each.stage);
    const ind = !hasPct && each.stage !== "reading";
    const fillPct = hasPct ? pct : (each.stage === "reading" ? 0 : 100);
    const stLine = `${upper(stageWord(each.stage))}${hasPct ? ` ${Math.round(pct)}%` : ""}${each.note ? ` (${each.note})` : ""}`;
    items.push({ key: `w:${name}`, stage: each.stage, ind, fillPct, href: sampleHref(name), label, tip: liveJobTipLines(name, stLine).join("\n") });
  }
  bar.hidden = items.length === 0;
  const sig = items.map(it => it.key).join("|");
  if ((bar.dataset?.sig ?? "") !== sig) {
    bar.replaceChildren(...items.map(it => {
      const el = h("a", { class: `live-job st-${it.stage}${it.ind ? " ind" : ""}`, href: it.href }, h("i"), h("span", it.label));
      if (typeof tipOn === "function") tipOn(el, () => (el.dataset?.tip || "").split("\n").filter(Boolean));
      return el;
    }));
    if (bar.dataset) bar.dataset.sig = sig;
  }
  items.forEach((it, idx) => {
    const el = bar.children[idx];
    if (!el) return;
    const c = `live-job st-${it.stage}${it.ind ? " ind" : ""}`, w = `${it.fillPct.toFixed(1)}%`, k = `${c}|${it.href}|${w}|${it.label}|${it.tip}`;
    if (el._s === k) return;
    el._s = k; el.setAttribute("class", c); el.setAttribute("href", it.href); el.firstElementChild.style.width = w; say(el.lastElementChild, it.label); if (el.dataset) el.dataset.tip = it.tip;
  });
  bar.setAttribute("aria-label", `${done} of ${total} samples done. ${STAGES.slice(0, -1).map(stage => `${effCounts.get(stage) ?? 0} ${stageWord(stage)}`).join(", ")}.`);
  const readings = status.telemetry ?? [], quiet = performance.now() - changed > 8000, open = total - done - failed;
  const activeSummary = [failed ? `${number(failed)} failed` : "", activeCount ? `${number(activeCount)} active` : "", queuedCount ? `${number(queuedCount)} queued` : ""].filter(Boolean).join(" · ") || (done + failed === total && total ? "Finishing up." : "Starting.");
  say($("live-active"), stalled ? `Last news ${ago(silent)} ago${finite(status.time) ? ` (${newsTime(status.time)})` : ""}.${open ? ` ${plural(open, "sample")} not finished.` : ""} This page follows the run again if it goes on.` : quiet ? `No news from the run for ${Math.round((performance.now() - changed) / 1000)} s. It may have stopped.` : activeSummary);
  liveStages = nextStages;
  const hi = Array.isArray(status.history) ? status.history : [];
  if (hi.length) liveHistory = hi;
  if (readings.length) {
    if (status.started != null && liveStarted != null && Math.abs(status.started - liveStarted) > 5) {
      if (!hi.length && liveTelemetry.length) liveHistory = [...liveHistory, ...liveTelemetry.filter(r => finite(r?.t)).map(r => ({ ...r, ep: +(liveStarted + r.t).toFixed(1) }))].slice(-1200);
      liveTelemetry = [];
    }
    if (status.started != null) liveStarted = status.started;
    for (const r of readings) {
      if (!finite(r?.t)) continue;
      const last = liveTelemetry.at(-1);
      if (!last || r.t > last.t + 0.05) liveTelemetry.push(r);
      else if (Math.abs(r.t - last.t) <= 0.05) liveTelemetry[liveTelemetry.length - 1] = r;
    }
    if (liveTelemetry.length > 3600) liveTelemetry = liveTelemetry.slice(-3600);
  }
  const refreshRun = route.name === "run" && (readings.length > 0 || hi.length > 0 || entries.length > 0) && (different || pctMoved || was !== stalled || performance.now() - lastRunPaint >= 3000);
  if (refreshRun) {
    lastRunPaint = performance.now();
    if (was === stalled && typeof updateRunLive === "function" && updateRunLive()) return;
  }
  if (((different || was !== stalled) && ["", "insertions", "samples", "sample", "quality"].includes(route.name)) || refreshRun) renderSoon();
}

// New results: take them in and draw them, with everything the reader chose as it was. Locus IDs follow the genome, so they move when a new
// insertion is found before them: the reader stays at the same place, and the address gets its new number.
function update(next) {
  if (next.meta?.generated === META.generated) return;
  if (DOC?.donor?.contigs?.length > (next.donor?.contigs?.length ?? 0) && (next.donor?.total_contigs ?? 0) >= DOC.donor.contigs.length) {
    next = { ...next, donor: { ...next.donor, contigs: DOC.donor.contigs }, library: DOC.library?.length >= DOC.donor.contigs.length ? DOC.library : next.library, ...(next.screen && DOC.screen?.donors?.length >= DOC.donor.contigs.length ? { screen: { ...next.screen, donors: DOC.screen.donors } } : {}) };
    delete next.donor.total_contigs;
    delete next.donor.library_counts;
  }
  const seen = route.name === "insertion" ? BY_ID.get(Number(route.args[0])) : null, last = BY_ID.get(lastInsertion);
  adopt(next);
  shownOrder.clear();
  const again = old => old && TRANSFERS.filter(each => each.chr === old.chr && each.v.donor === old.v.donor && each.stop >= old.start && each.start <= old.stop).sort((a, b) => Math.abs(a.v.at - old.v.at) - Math.abs(b.v.at - old.v.at))[0];
  lastInsertion = again(last)?.id ?? null;
  const now = again(seen);
  if (now && now.id !== seen.id) { try { history.replaceState(null, "", insertionHref(now, Object.fromEntries(route.query))); } catch { /* the address keeps the old number */ } }
  if (META.finished !== false) { following = stalled = false; liveStages.clear(); liveTelemetry = []; liveStarted = null; if (!liveControl) $("live").hidden = true; }
  drawFoot();
  renderSoon();
}
// Not while the reader types or has a menu open, which a redraw would interrupt
function renderSoon() {
  if (document.activeElement?.closest?.("#view input, #view select, #view textarea") || route.name === "check") { pendingRender = true; return; }
  render({ keep: true });
}
document.addEventListener("focusout", () => { if (pendingRender) { pendingRender = false; later(() => renderSoon()); } });

// ---------- The start ----------

try {
  const unpacked = await unpack($("data").textContent);
  window.__boot = { unpacked: Math.round(performance.now()) };
  adopt(unpacked);
  window.__boot.adopted = Math.round(performance.now());
} catch (error) {
  $("loading").textContent = `This page could not read its results: ${error.message}`;
  throw error;
}
readPrelude();
wireBar();
wireSearch();
drawFoot();
render();
function pollAddons() {
  if (!served) return;
  let prevLr = "";
  const tick = async () => {
    if (document.hidden) return onVis(tick);
    try {
      const en = /\/out_enriched(\/|$)/.test(String(location.pathname ?? "")), url = en ? "../out/addons_status.json" : "addons_status.json";
      let r = await fetch(url, { cache: "no-store" });
      if (!r.ok && en) r = await fetch("addons_status.json", { cache: "no-store" });
      if (r.ok) {
        liveAddons = await r.json();
        const lr = liveAddons?.longread, sig = lr ? `${lr.done}|${lr.target}|${lr.hifi}|${lr.ont}` : "";
        if (route.name === "run" && typeof updateRunAddons === "function") updateRunAddons();
        else if (route.name === "samples" && sig !== prevLr) renderSoon();
        prevLr = sig;
      }
    } catch { /* optional file */ }
    setTimeout(tick, 15000);
  };
  setTimeout(tick, 0);
}
const CTRL_LOCAL = location.protocol === "http:" && /^(127\.0\.0\.1|localhost)$/.test(location.hostname);
const CTRL_BASE = CTRL_LOCAL ? `${location.protocol}//${location.hostname}:8771/api/control` : "";
let ctrlBusy = false, ctrlNodes = null;
function mountRunControls() {
  const wrap = CTRL_LOCAL && !ctrlNodes ? $("live")?.querySelector?.(".wrap") : null;
  if (!wrap) return ctrlNodes;
  const p = wrap.querySelector("p"), mk = (id, c, t, fn, x) => h("button", { type: "button", id, class: c ? `ctrl-btn ${c}` : "ctrl-btn", onclick: fn, ...x }, t);
  const pauseBtn = mk("ctrl-pause", "", "Pause", () => sendControl("pause"));
  const stopBtn = mk("ctrl-stop", "danger", "Stop & free RAM", () => { if (confirm("Stop all Wallaby work and containers to free RAM?")) sendControl("stop"); });
  const resumeBtn = mk("ctrl-resume", "ok", "Resume", () => sendControl("resume"));
  const bwBtn = mk("ctrl-bw", "bw", "Full 10pm–7am", () => sendControl("bandwidth", { mode: liveControl?.bandwidth_mode === "full_24_7" ? "scheduled" : "full_24_7" }), { "aria-pressed": "false" });
  const note = h("span.ctrl-note.muted"), bar = h("div.live-ctrl.offline", { id: "live-ctrl", role: "group", "aria-label": "Run controls" }, note, pauseBtn, stopBtn, resumeBtn, bwBtn);
  if (p) { const hd = h("div.live-head"); wrap.insertBefore(hd, p); hd.append(p, bar); } else wrap.prepend(bar);
  ctrlNodes = { bar, note, pauseBtn, stopBtn, resumeBtn, bwBtn };
  paintRunControls();
  return ctrlNodes;
}
function paintRunControls() {
  if (!ctrlNodes) return;
  const c = liveControl, on = !!c, dis = !on || ctrlBusy, st = c?.state ?? "", b24 = c?.bandwidth_mode === "full_24_7", off = "Control server offline (127.0.0.1:8771)", live = $("live");
  if (live) {
    live.classList.toggle("paused", st === "paused"); live.classList.toggle("stopped", st === "stopped");
    if (on) { live.hidden = false; if (st === "paused" || st === "stopped" || !stalled) say($("live-state"), ({ paused: "Paused", stopped: "Stopped" })[st] ?? "Running"); }
  }
  const { bar, note, pauseBtn: pb, stopBtn: sb, resumeBtn: rb, bwBtn: bb } = ctrlNodes;
  const s = (e, d, t, l) => { e.disabled = d; e.title = on ? t : off; if (l != null) say(e, l); };
  bar.classList.toggle("offline", !on); bar.title = on ? "" : off;
  say(note, ctrlBusy ? "Working…" : on ? "" : "Controls offline");
  s(pb, dis || st !== "running", "Freeze running containers in place (RAM preserved; instant Resume)");
  s(sb, dis || st === "stopped", "Stop daemons & containers cleanly (frees RAM; Restart resumes saved progress)");
  s(rb, dis || st === "running", st === "stopped" ? "Start daemons and resume run from last completed sample" : "Unfreeze paused containers", st === "stopped" ? "Restart" : "Resume");
  bb.classList.toggle("on", b24); bb.setAttribute("aria-pressed", String(b24));
  s(bb, dis, b24 ? "Full speed 24/7 (click to restore 50 Mbps daytime cap 7am–10pm)" : "50 Mbps daytime cap 7am–10pm, full speed 10pm–7am (click for 24/7 full speed)", b24 ? "Full 24/7" : "Full 10pm–7am");
}
async function sendControl(a, body) {
  if (!CTRL_BASE || ctrlBusy) return;
  ctrlBusy = true; paintRunControls();
  try {
    const url = `${CTRL_BASE}/${a}`, r = await fetch(url, { method: "POST", cache: "no-store", ...(body ? { headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) } : {}) });
    const d = await r.json().catch(() => null);
    if (!r.ok || !d) throw new Error(d?.error || `HTTP ${r.status}`);
    liveControl = d;
    toast(d.ok === false && d.errors?.[0] ? `Partial: ${d.errors[0]}` : ({ pause: "Paused", stop: "Stopped", resume: d.from_stopped ? "Restarted" : "Resumed", bandwidth: d.bandwidth_mode === "full_24_7" ? "Full 24/7" : "Full 10pm–7am" }[a] || "Done"));
  } catch (e) { toast(`Control error: ${e?.message || "offline"}`); }
  finally { ctrlBusy = false; paintRunControls(); }
}
function pollControl() {
  if (!CTRL_LOCAL) return;
  mountRunControls();
  const t = async () => {
    if (document.hidden) return onVis(t);
    let ok = false;
    try { const url = `${CTRL_BASE}/status`, r = await fetch(url, { cache: "no-store" }); if (r.ok) { const d = await r.json(); if (typeof d?.state === "string") { liveControl = d; ok = true; } } } catch {}
    if (!ok) liveControl = null;
    paintRunControls();
    setTimeout(t, ok ? 5000 : 12000);
  };
  setTimeout(t, 0);
}
window.__boot.firstView = Math.round(performance.now()); // milliseconds since the page began to load
follow();
pollAddons();
pollControl();

// On paper every fold is open and the drawings are as wide as the paper (A4 or Letter, upright): they are made again for it, and once more for the screen
addEventListener("beforeprint", () => {
  document.documentElement.classList.add("printing");
  for (const box of document.querySelectorAll("#view details.fold")) box.make?.();
  redrawAll();
});
addEventListener("afterprint", () => { document.documentElement.classList.remove("printing"); redrawAll(); });

let width = 0;
const resized = debounce(() => { hideTip(); closeTerms(); redrawAll(); }, 60); // after the observer has finished, so that a redraw that changes the page does not loop
new ResizeObserver(() => {
  if (document.body.clientWidth === width) return;
  width = document.body.clientWidth;
  resized();
}).observe(document.body);
