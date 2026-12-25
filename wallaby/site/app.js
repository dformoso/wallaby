// app: the addresses, the top bar, search and the keys, a run in progress, and the start.
// The page is one file: the results are inside it, compressed, so it opens from a folder as well as from a server.

const VIEWS = {
  "": viewInsertions, insertions: viewInsertions, insertion: viewInsertion, places: viewPlaces, place: viewPlace,
  samples: viewSamples, sample: viewSample, quality: viewQuality, donors: viewDonors, donor: viewDonor,
  genes: viewGenes, gene: viewGene, genome: viewGenome, run: viewRun, help: viewHelp, check: viewCheck,
};
// Addresses of the page before this one, and what they are called now
const MOVED = {
  site: ({ args }) => address(`insertion/${args[0]}`), locus: ({ args }) => address(`place/${encodeURIComponent(args[0] ?? "")}`),
  library: ({ args, query }) => (args[0] ? donorHref(args[0], Object.fromEntries(query)) : address("donors", { q: query.get("q"), all: true })),
  screen: ({ query }) => address("donors/samples", { q: query.get("q") }),
  how: () => address("help"),
  methods: () => address("help"),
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
  let made;
  try {
    made = (VIEWS[route.name] ?? viewMissing)(route);
  } catch (error) {
    console.error(error);
    made = finish("Not drawn", h("div", { class: "stack" }, pageHead("This page could not be drawn"), notice("bad", h("p", null, error?.message ?? String(error)), h("p", null, "The other pages may still work."))), "");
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

const MORE = () => [
  ["Where (genes & chromosomes)", address(ANNOTATED ? "genes" : "genome"), "where"],
  ["Run & machine", address("run"), "run"],
  ["Methods & how it works", address("help"), "help"],
  ["Check the numbers", address("check"), "check"],
];
function drawBar(tab) {
  const first = BY_ID.get(lastInsertion) ?? select({})[0] ?? TRANSFERS[0];
  const barTab = tab === "quality" ? "samples" : ["genes", "genome"].includes(tab) ? "where" : tab;
  const more = MORE().some(each => each[2] === barTab);
  $("tab-reads").hidden = !first;
  if (first) $("tab-reads").href = insertionHref(first);
  $("tab-donors").textContent = MULTI ? "Donors" : "Donor";
  $("fixture").hidden = !META.fixture;
  for (const link of $("tabs").children) if (link.dataset.view === (more ? "more" : barTab)) link.setAttribute("aria-current", "page"); else link.removeAttribute("aria-current");
  $("more").replaceChildren(h("ul", null, MORE().map(([text, href, name]) => h("li", null, h("a", { href, "aria-current": name === barTab ? "page" : undefined, onclick: () => openMore(false) }, text)))),
    h("div", { class: "themes" }, h("span", null, "Colours"), seg("Colours of the page", [["auto", "As the system"], ["light", "Light"], ["dark", "Dark"]], store.get("theme", "auto"), mode => { applyTheme(mode); drawBar(tab); })));
}
function openMore(open) {
  $("more").hidden = !open;
  $("more-btn").setAttribute("aria-expanded", String(open));
  if (!open) return;
  const pop = $("more"), button = $("more-btn").getBoundingClientRect(), bar = pop.offsetParent.getBoundingClientRect(); // under its button, and inside the window
  pop.style.left = `${clamp(button.left - bar.left, 8, Math.max(8, bar.width - pop.offsetWidth - 8))}px`;
  pop.querySelector("a")?.focus();
}
function applyTheme(mode) {
  store.set("theme", mode);
  if (mode === "auto") document.documentElement.removeAttribute("data-theme"); else document.documentElement.dataset.theme = mode;
  later(redrawAll);
}
function wireBar() {
  $("lens").append(icon("search"));
  $("more-btn").append(icon("chevron"));
  $("more-btn").onclick = () => openMore($("more").hidden);
  applyTheme(store.get("theme", "auto"));
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => redrawAll());
  document.addEventListener("click", event => {
    if (!event.target.closest?.(".search")) $("suggest").hidden = true;
    if (!event.target.closest?.("#more, #more-btn")) openMore(false);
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
      h("span", { class: "kind" }, each.kind), h("span", null, each.label, h("small", null, each.sub)))));
    if (!found.length) box.append(h("p", null, "Nothing by that name."));
    if (found.length) input.setAttribute("aria-activedescendant", `match-${active}`); else input.removeAttribute("aria-activedescendant");
  };
  let lastQuery = "";
  const runSearch = debounce(() => { if (!input.value.trim()) return; found = searchAll(input.value); lastQuery = input.value; active = 0; draw(); }, 70);
  const leave = () => { input.value = ""; lastQuery = ""; close(); input.blur(); };
  input.addEventListener("input", () => { if (!input.value.trim()) { lastQuery = ""; found = []; close(); return; } runSearch(); });
  input.addEventListener("focus", () => { openMore(false); if (input.value.trim()) { if (input.value !== lastQuery) { found = searchAll(input.value); lastQuery = input.value; active = 0; } draw(); } });
  input.addEventListener("keydown", event => {
    if (event.key === "ArrowDown" || event.key === "ArrowUp") { active = clamp(active + (event.key === "ArrowDown" ? 1 : -1), 0, Math.max(0, found.length - 1)); draw(); event.preventDefault(); }
    else if (event.key === "Enter" && input.value.trim()) { if (input.value !== lastQuery) { found = searchAll(input.value); lastQuery = input.value; active = 0; } const target = found[active]?.href ?? listHref({ q: input.value, tier: "all" }); leave(); goTo(target); event.preventDefault(); }
    else if (event.key === "Escape") leave();
  });
}

document.addEventListener("keydown", event => {
  if (event.key === "Escape") { openMore(false); closeTerms(); hideTip(); return; }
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
  say($("foot"), [META.dataset && `Dataset ${META.dataset}`, `${DONOR.name} into ${RECIP.name}`, META.library === "rna" ? "RNA reads" : "", when && `written ${when}`, "Keys: / search, j/k rows, ? help"].filter(Boolean).join(" · "));
}

// ---------- A run in progress: status.json each second, and results.json when it has changed ----------

const served = location.protocol === "http:" || location.protocol === "https:";
let changed = performance.now(), lastTime = null, moving = false, pendingRender = false, lastRunPaint = 0; // moving: the time in status.json has changed while this page watched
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
  poll("status.json", 1000, paintStatus);
  poll("results.page.json", 4000, update, { ask: true, instead: "results.json" }); // the packed form of results.json; a run that does not write it, or not yet, has the whole results.json instead
  render({ keep: true });
}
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
    const found = (await read(first)) || (instead !== "" && (await read(instead)));
    trouble = found ? 0 : trouble + 1;
    if (first === "status.json") {
      $("live").classList.toggle("lost", trouble > 2);
      if (trouble > 2) { say($("live-state"), "No contact"); say($("live-count"), ""); say($("live-active"), "The run cannot be followed: status.json cannot be read, so this may be a saved copy of a run that has stopped. Trying again."); }
    }
    setTimeout(tick, trouble > 2 ? 5000 : every);
  };
  setTimeout(tick, first === "status.json" ? 0 : every);
}

function paintStatus(status) {
  const entries = Object.entries(status.samples ?? {}), total = entries.length, count_ = stage => entries.filter(([, each]) => each.stage === stage).length, done = count_("done"), failed = count_("failed");
  if (status.time !== lastTime) { moving = lastTime != null; [lastTime, changed] = [status.time, performance.now()]; }
  const silent = silence(status), was = stalled;
  stalled = silent > SKEW;
  $("live").classList.toggle("stalled", stalled);
  $("live-more").hidden = stalled; // what the machine did when the run was last heard of is not what it does now
  say($("live-state"), stalled ? "Stopped?" : "Running");
  const target = status.cohort_target || META.cohort_target || 0;
  const batchText = `${number(done)} of ${plural(total, "sample")} done${failed ? `, ${number(failed)} failed` : ""}`;
  say($("live-count"), target > total ? `${number(done)} of ${number(target)} WGS done (${batchText} in batch).` : `${batchText}.`);
  const bar = $("live-bar");
  let cohort = $("live-cohort");
  if (target > total) {
    if (!cohort && bar?.parentElement) {
      cohort = h("div", { id: "live-cohort", class: "cohort-bar", role: "progressbar", "aria-valuemin": "0", "aria-valuemax": String(target) },
        h("span", { class: "cohort-track" }, h("b")),
        h("small", { class: "cohort-pct" }));
      bar.parentElement.insertBefore(cohort, bar);
    }
    if (cohort) {
      const pct = clamp(done / target * 100, 0, 100);
      cohort.hidden = false;
      cohort.setAttribute("aria-valuenow", String(done));
      cohort.setAttribute("aria-valuemax", String(target));
      cohort.setAttribute("aria-label", `${number(done)} of ${number(target)} WGS done (${fixed(pct, 1)}%)`);
      cohort.firstElementChild.firstElementChild.style.width = `${pct}%`;
      say(cohort.lastElementChild, `${fixed(pct, 1)}% of ${number(target)} WGS`);
    }
  } else if (cohort) {
    cohort.hidden = true;
  }
  if (bar.children.length !== total) bar.replaceChildren(...entries.map(() => h("span", null, h("b"))));
  entries.forEach(([name, each], index) => {
    const segment = bar.children[index];
    segment.firstElementChild.style.setProperty("--fill", each.stage === "failed" ? 0 : Math.max(0, STAGES.indexOf(each.stage)) / (STAGES.length - 1));
    segment.classList.toggle("failed", each.stage === "failed");
    segment.title = `${name}: ${each.stage}${each.note ? `, ${each.note}` : ""}`;
  });
  bar.setAttribute("aria-label", `${done} of ${total} samples done. ${STAGES.slice(0, -1).map(stage => `${count_(stage)} ${stage}`).join(", ")}.`);
  const readings = status.telemetry ?? [], now = readings.at(-1), working = ([, each]) => !["waiting", "done", "failed"].includes(each.stage), quiet = performance.now() - changed > 8000, open = total - done - failed;
  const words = ([name, each]) => `${name} ${each.stage}${each.note ? ` (${each.note})` : now && each.since != null ? ` for ${clock(Math.max(0, now.t - each.since))}` : ""}`;
  say($("live-active"), stalled ? `Last news ${ago(silent)} ago${finite(status.time) ? ` (${newsTime(status.time)})` : ""}.${open ? ` ${plural(open, "sample")} not finished.` : ""} This page follows the run again if it goes on.` : quiet ? `No news from the run for ${Math.round((performance.now() - changed) / 1000)} s. It may have stopped.` : [...entries.filter(working).slice(0, 3).map(words), entries.filter(working).length > 3 ? `and ${entries.filter(working).length - 3} more` : ""].filter(Boolean).join(", ") || (done + failed === total && total ? "Finishing up." : "Starting."));
  paintGauges(status, now, readings);
  // the status file is newer than the results, so what it says of a sample goes into the page at once; the bar shows the seconds, the page only what changed
  const different = entries.some(([name, each]) => liveStages.get(name)?.stage !== each.stage);
  liveStages = new Map(entries.map(([name, each]) => [name, { stage: each.stage, since: each.since, message: each.message, note: each.note }]));
  if (readings.length) {
    if (status.started != null && liveStarted != null && Math.abs(status.started - liveStarted) > 5) liveTelemetry = [];
    if (status.started != null) liveStarted = status.started;
    for (const r of readings) {
      if (!finite(r?.t)) continue;
      const last = liveTelemetry.at(-1);
      if (!last || r.t > last.t + 0.05) liveTelemetry.push(r);
      else if (Math.abs(r.t - last.t) <= 0.05) liveTelemetry[liveTelemetry.length - 1] = r;
    }
    if (liveTelemetry.length > 3600) liveTelemetry = liveTelemetry.slice(-3600);
  }
  const refreshRun = route.name === "run" && readings.length > 0 && (different || was !== stalled || performance.now() - lastRunPaint >= 3000);
  if (refreshRun) lastRunPaint = performance.now();
  if (((different || was !== stalled) && ["", "insertions", "samples", "sample", "quality"].includes(route.name)) || refreshRun) renderSoon();
}
function paintGauges(status, now, readings) {
  const box = $("gauges"), memory = META.machine?.memory_gb ?? RUN.memory_gb;
  box.replaceChildren();
  if (!$("live-more").open) return;
  const gauge = (label, text, line) => {
    const item = h("div", null, h("dt", null, label), h("dd", null, text));
    if (line) item.append(s("svg", { viewBox: "0 0 120 20", preserveAspectRatio: "none", "aria-hidden": "true" }, s("path", { d: `M${line.map((value, at) => `${at * 120 / Math.max(1, line.length - 1)} ${19 - clamp(value ?? 0, 0, 100) * 0.18}`).join("L")}` })));
    box.append(item);
  };
  if (now) {
    gauge("Processor", `${Math.round(now.cpu)}%`, readings.map(reading => reading.cpu));
    gauge("Memory", memory ? `${fixed(now.memory_gb)} of ${fixed(memory)} GB` : `${fixed(now.memory_gb)} GB`, memory ? readings.map(reading => 100 * reading.memory_gb / memory) : null);
    if (now.gpu != null) gauge("Graphics card", `${Math.round(now.gpu)}%, ${fixed(now.gpu_memory_gb ?? 0)} GB`, readings.map(reading => reading.gpu));
  }
  if (status.threads) gauge("Threads reserved", `${status.busy} of ${status.threads}`);
}

// New results: take them in and draw them, with everything the reader chose as it was. Locus IDs follow the genome, so they move when a new
// insertion is found before them: the reader stays at the same place, and the address gets its new number.
function update(next) {
  if (next.meta?.generated === META.generated) return;
  const seen = route.name === "insertion" ? BY_ID.get(Number(route.args[0])) : null, last = BY_ID.get(lastInsertion);
  adopt(next);
  shownOrder.clear();
  const again = old => old && TRANSFERS.filter(each => each.chr === old.chr && each.v.donor === old.v.donor && each.stop >= old.start && each.start <= old.stop).sort((a, b) => Math.abs(a.v.at - old.v.at) - Math.abs(b.v.at - old.v.at))[0];
  lastInsertion = again(last)?.id ?? null;
  const now = again(seen);
  if (now && now.id !== seen.id) { try { history.replaceState(null, "", insertionHref(now, Object.fromEntries(route.query))); } catch { /* the address keeps the old number */ } }
  if (META.finished !== false) { following = stalled = false; liveStages.clear(); liveTelemetry = []; liveStarted = null; $("live").hidden = true; }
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
window.__boot.firstView = Math.round(performance.now()); // milliseconds since the page began to load
follow();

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
