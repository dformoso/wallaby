// 20-ui: the parts that the views are made of: the evidence mark, numbers that lead to their list, chips and menus, tables, folds, notices.

// ---------- How sure: the evidence level in a word, with a mark like the bars of a signal ----------

function strength(tier) {
  const mark = s("svg.strength", { viewBox: "0 0 19 12", "aria-hidden": "true" });
  if (tier === 5) {
    mark.append(s("circle.blk", { cx: 9.5, cy: 6, r: 4.8 }), s("line.blk", { x1: 6.2, y1: 9.3, x2: 12.8, y2: 2.7 }));
    return mark;
  }
  for (let bar = 0; bar < 4; bar++) mark.append(s("rect", { x: bar * 5, y: 12 - (3 + bar * 3), width: 3.4, height: 3 + bar * 3, rx: 0.8, class: bar < 5 - tier && tier ? `on t${tier}` : "off" }));
  return mark;
}
const DISP_PATHS = {
  pass: "M2.3 6.2 4.8 8.7 9.7 3.3",
  sub_threshold: "M6 2a4 4 0 1 0 0 8 4 4 0 1 0 0-8z",
  ambiguous: "M1.5 6q1.5-2.5 3 0t3 0 3 0",
  compartment: "M6 1.5 10.5 6 6 10.5 1.5 6z",
  control: "M6 1.3 10 3v3c0 2.5-1.7 4-4 4.8C3.7 10 2 8.5 2 6V3z",
  artifact: "M6 1.6a4.4 4.4 0 1 0 0 8.8 4.4 4.4 0 1 0 0-8.8zM3 9 9 3",
};
function dispMark(disp) {
  const cls = DISP_DEF[disp] ? `dm dm-${disp}` : "dm dm-artifact";
  return s("svg", { class: cls, viewBox: "0 0 12 12", "aria-hidden": "true" }, s("path", { d: DISP_PATHS[disp] ?? DISP_PATHS.artifact }));
}
const PG_FMT = [[/^unresolved_ep(\d+)_of_(\d+)$/, "No split join ($1/$2 pairs)"], [/^overhang_(\d+)_of_(\d+)$/, "Overhang $1/$2 bp"], [/^clear_(\d+)_of_(\d+)$/, "Unique overhang $1/$2 bp"], [/^split_(\d+)_of_(\d+)$/, "$1/$2 split frags"], [/^frags_(\d+)_of_(\d+)$/, "$1/$2 frags"]];
function proofGapText(g) {
  if (!g) return "";
  for (const [re, to] of PG_FMT) if (re.test(g)) return g.replace(re, to);
  return g.replaceAll("_", " ");
}
function evidenceV4(v, more = "") {
  const g = v.evGrade || "P4", d = v.disp || "artifact", dLbl = DISP_DEF[d]?.[0] ?? d;
  const sub = more || (d !== "pass" && v.dispReasons?.length ? v.dispReasons.slice(0, 2).map(r => REASON_LABEL[r] ?? r.replaceAll("_", " ")).join(" + ") : "");
  const tip = () => [
    `${EV_DEF[v.evSub]?.[0] ?? (v.evSub && v.evSub !== g ? `${v.evSub} · ${EV_DEF[g]?.[0]?.split(" · ")[1] ?? ""}` : EV_DEF[g]?.[0] ?? g)} · ${dLbl}`,
    EV_DEF[g]?.[1] || "", DISP_DEF[d]?.[1] || "",
    v.originTag ? `Origin: ${ORIGIN_LABEL[v.originTag] ?? v.originTag}` : "",
    v.dispReasons?.length ? `Reasons: ${v.dispReasons.map(r => REASON_LABEL[r] ?? r).join(", ")}` : "",
    v.proofGap ? `Proof gap: ${proofGapText(v.proofGap)}` : "",
  ].filter(Boolean);
  return tipOn(h("span", { class: `ev ev2 d-${d}` },
    h("span", { class: `ev-pill g-${g} d-${d}` }, h("b", g), " · ", dispMark(d), h("span.w", dLbl)),
    sub ? h("small", sub) : null), tip);
}
const T4_NAME = { 1: "Pass (P1)", 2: "Pass (P2)", 3: "Pass (P3)", 4: "Sub-threshold", 5: "Non-pass" };
const sTierWord = tier => (V4_SCHEMA ? (T4_NAME[tier] ?? "Not graded") : tier ? tierInfo(tier).label : "Not graded");
function evidence(tier, more) {
  return tipOn(h("span.ev", strength(tier), h("span.w", sTierWord(tier)), more ? h("small", more) : null),
    () => (V4_SCHEMA ? [sTierWord(tier), more ? `Cautions: ${more}` : ""].filter(Boolean) : tierTip(tier, more ? `Cautions: ${more}` : "")));
}
// The five MECE tiers as a key for charts, with whatever else a chart needs to say
function levelLegend(...extra) {
  return h("div.legend", [1, 2, 3, 4, 5].map(tier => h("span", h("i", { class: `sw t${tier}` }), sTierWord(tier))), ...extra);
}
const tierFill = tier => (tier >= 1 && tier <= 5 ? `var(--t${tier})` : "var(--quiet)");
const kindDot = kind => h("i", { class: `kdot k-${kind || "donor"}`, "aria-hidden": "true" });

// ---------- Numbers that lead to a list ----------

// Every list that a number can lead to: the function that picks its rows, and its address
const LISTS = {
  insertions: { rows: filter => select(filter), href: filter => listHref(filter) },
  places: { rows: filter => selectPlaces(filter), href: filter => placesHref(filter) },
  samples: { rows: () => SAMPLES, href: () => address("samples") },
  donors: { rows: ask => selectDonors(ask), href: ask => address("donors", donorAsk(ask)) },
  genes: { rows: filter => selectGenes(filter), href: filter => address("genes", askOf(filter)) },
  hotspots: { rows: filter => hotspotsOf(filter), href: filter => address("genes", askOf(filter)) },
};
const sizeOf = (list, filter) => LISTS[list].rows(filter).length; // the rows of any of these lists under a filter
// A number of rows as a link to those rows. `words` is what stands beside the number, or a function that makes the whole text from it.
// `at` keeps the reader on a page that shows the same list; `none` is what stands there when there is nothing, which is never a link.
function tallyLink(found, filter, words = "", { list = "insertions", at, none = "none", ...props } = {}) {
  if (!found) return h("span.none", none);
  const text = typeof words === "function" ? words(found) : [bold(number(found)), words ? ` ${words}` : ""];
  return h("a", { href: (at ?? LISTS[list].href)(filter), "data-count": found, "data-list": list, ...props }, text);
}
function tally(filter, words = "", opts = {}) {
  return tallyLink(sizeOf(opts.list ?? "insertions", filter), filter, words, opts);
}
const insertionWord = count => (count === 1 ? "putative insertion" : "putative insertions");
const insertionTally = (filter, props) => tally(filter, found => [bold(number(found)), ` ${insertionWord(found)}`], props);

// ---------- Choices: each is a link to the address with that choice made ----------
// The number on a choice counts the rows of the list on the page that it leads to: insertions as a rule, genes on the page of genes. `list` says which.

function chip(label, { href, count: found, current = false, key, val, mark, title, list = "insertions", exactCount = true, tip, class: cls = "" } = {}) {
  const inside = [mark ?? null, h("span.l", label), " ", found != null ? h("span.n", number(found)) : null]; // the space is for those who hear the page
  const cName = cls ? `chip ${cls}` : "chip";
  const node = !found && found != null && !current
    ? h("span", { class: `${cName} zero`, tabindex: tip ? "0" : undefined, title: tip ? undefined : title === "" ? undefined : (title ?? "None under these conditions") }, inside)
    : h("a", { class: cName, href, "aria-current": current ? "true" : undefined, "data-key": key, "data-val": val, title: tip ? undefined : (title || undefined), ...(found != null && exactCount ? { "data-count": found, "data-list": list } : {}) }, inside);
  return tip ? tipOn(node, tip) : node;
}
const choiceRow = (aria, lbl, cls, ...kids) => h("div", { class: cls ? `choice ${cls}` : "choice", role: "group", "aria-label": aria }, h("span.label", lbl), ...kids);
// A menu whose entries are addresses. options: [{text, href, current, count, title, group}]
function menu(label, options, { key, wide, list = "insertions" } = {}) {
  const makeOpt = option => h("option", { value: option.href, selected: option.current, title: option.title || undefined, ...(option.count != null ? { "data-count": option.count, "data-list": list } : {}) }, option.count != null ? `${option.text} (${number(option.count)})` : option.text);
  let kids;
  if (options.some(option => option.group)) {
    const loose = [], groups = new Map();
    for (const option of options) {
      if (!option.group) loose.push(makeOpt(option));
      else {
        let bucket = groups.get(option.group);
        if (!bucket) { bucket = []; groups.set(option.group, bucket); }
        bucket.push(makeOpt(option));
      }
    }
    kids = [...loose, ...[...groups.entries()].map(([gLabel, items]) => h("optgroup", { label: gLabel }, items))];
  } else {
    kids = options.map(makeOpt);
  }
  const control = h("select", { "data-key": key, onchange: () => goTo(options.find(o => o.href === control.value)?.href ?? control.value, { keep: true }) }, kids);
  control.value = options.find(option => option.current)?.href ?? options[0]?.href ?? "";
  return h("label", { class: `menu${wide ? " wide" : ""}` }, h("span", label), control);
}
// The same kind of choice for what only changes a drawing: nothing is counted, so it stays out of the address
function seg(label, options, value, onChange) {
  const box = h("div.seg", { role: "group", "aria-label": label });
  for (const [key, text] of options) box.append(h("button", { type: "button", "aria-pressed": String(key === value), onclick: () => onChange(key) }, text));
  return box;
}
function choose(label, options, value, onChange) {
  const control = h("select", { onchange: event => onChange(event.target.value) }, options.map(([key, text]) => h("option", { value: key }, text)));
  control.value = value;
  return h("label.menu", h("span", label), control);
}

// Which evidence levels a page of totals counts, for the pages that are not the list itself. `at` makes the page's address from a filter.
const TIER_OPT = {
  "1,2": "Tier 1–2 · High confidence (Complete + Strong)",
  1: `${LABELS[1]} — Both ends + TSD & outer ends, or ≥2 spanning long reads`,
  2: `${LABELS[2]} — Both ends resolved, ≥5 frags (≥2 split) + ≥2 pairs, or 1-mol HiFi/duplex`,
  3: `${LABELS[3]} — ≥3 frags (≥2 split) only, ≥5 pairs only, or verified assembled`,
  4: `${LABELS[4]} — Clean biological call (<3 frags & <5 pairs, or within chance)`,
  5: `${LABELS[5]} — Blocked (decoy/vector, compartment/paralog, repeat/artifact, or unproven)`,
  all: "All tiers (Tiers 1–5)",
};
function levelMenu(filter, at) {
  if (!GRADED) return null;
  return menu(V4_SCHEMA ? "Verdict" : "Count", tierChoices(filter).map(choice => {
    if (V4_SCHEMA) {
      const ds = dispOf(choice), es = evOf(choice);
      const text = !ds ? "All verdicts" : ds.length === 1 && !es ? `${DISP_DEF[ds[0]][0]} — ${DISP_DEF[ds[0]][1]}` : upper(tierWords(choice));
      return { text, href: at(choice), current: sameFilter(choice, filter) };
    }
    const k = choice.tier === "all" ? "all" : (tiersOf(choice) ?? []).join(",");
    return { text: TIER_OPT[k] ?? upper(tierWords(choice)), href: at(choice), current: sameFilter(choice, filter) };
  }), { key: "level", wide: true });
}

// ---------- Blocks of a page ----------

function block(title, { id, hint, actions, class: name = "" } = {}, ...body) {
  const box = h("section", { class: `block ${name}`.trim(), id, "aria-labelledby": id && title ? `${id}-title` : undefined });
  if (title || actions) box.append(h("header", title ? h("h2", { id: id ? `${id}-title` : undefined }, title) : null, hint ? h("p.hint", hint) : null, actions ? h("div.actions", actions) : null));
  return fillNode(box, body);
}
// Something that most readers do not need at first: closed, and named so that one knows what is in it. `draw` makes the inside when it is first opened.
// `counted`: there are numbers in it that lead to lists, so the check of the numbers looks inside although it is closed.
function fold(title, inside, { id, hint, open = false, remember, counted = false } = {}) {
  const isOpen = remember ? store.get(`fold.${remember}`, open) : (id && openFolds.has(id) ? openFolds.get(id) : open);
  const box = h("details.fold", { id, open: isOpen }, h("summary", h("span.t", title), hint ? h("span.hint", hint) : null));
  const body = h("div.inside");
  let made = false;
  const make = () => { if (!made) { made = true; fillNode(body, [typeof inside === "function" ? inside() : inside]); if (box.isConnected) later(redrawAll); } };
  if (isOpen || box.open || (counted && checking)) make();
  let last = box.open; // a fold made open says "toggle" too: only what the reader does is remembered
  box.addEventListener("toggle", () => {
    if (box.open) make();
    if (box.open === last) return;
    last = box.open;
    if (remember) store.set(`fold.${remember}`, last); else if (id) openFolds.set(id, last);
  });
  box.make = make; // for printing, which shows what is in every fold
  box.append(body);
  return box;
}
const openFolds = new Map(); // the folds that the reader opened or closed, kept while the page is redrawn

const viewTitle = (...kids) => h("h1", { id: "view-title", tabindex: "-1" }, ...kids);
function pageHead(title, sub, ...actions) {
  return h("div.pagehead", h("div", viewTitle(title), sub ? h("p.sub", sub) : null), actions.length ? h("div.actions", ...actions) : null);
}
function facts(items) {
  const box = h("dl.facts");
  for (const item of items) {
    if (!item || item.value == null || item.value === "") continue;
    box.append(h("div", { class: item.odd ? "odd" : "" }, h("dt", item.term ? term(item.term, item.label) : item.label), h("dd", item.value, item.note ? h("small", item.note) : null)));
  }
  return box;
}
function empty(title, ...content) {
  return h("div.empty", h("h3", title), ...content.map(each => (typeof each === "string" ? h("p", each) : each)));
}
const finish = (title, node, tab) => ({ title, node, tab });
const notFound = (title, text, back, tab) => finish("Not found", h("div.stack", pageHead(title, text), h("p", back)), tab);

// ---------- A chart, with a table behind it that says the same ----------

const chartMode = new Map(); // which of the two each chart shows, kept across a redraw
// `draw(host)` draws into host; `table()` gives {head: [..], rows: [[..]], note?}
function chart(id, title, { hint, note, draw, table, actions, legend, level = "h2" }) {
  const host = h("div.chartbody"), box = h("section.block.chartblock", { id, "aria-labelledby": `${id}-title` });
  let mode = chartMode.get(id) ?? "chart", toggle = null;
  const redraw = () => { host.replaceChildren(); if (mode === "table" && table) host.append(tableFrom(table())); else draw(host); };
  const makeToggle = () => seg(`${title}: chart or table`, [["chart", "Chart"], ["table", "Table"]], mode, key => {
    mode = key;
    chartMode.set(id, key);
    const next = makeToggle();
    toggle.replaceWith(next);
    toggle = next;
    redraw();
  });
  if (table) toggle = makeToggle();
  box.append(h("header", h(level, { id: `${id}-title` }, title), hint ? h("p.hint", hint) : null, h("div.actions", actions ?? null, toggle)), host);
  if (legend) box.append(legend);
  if (note) box.append(h("p.note", note));
  box.redraw = redraw;
  registerDraw(redraw, box); // drawn once the view is on the page, where the width is known
  return box;
}
function tableFrom({ head, rows, note }) {
  const right = head.map((_, at) => at > 0 && rows.length > 0 && rows.slice(0, 20).every(row => typeof row[at] === "number" || row[at] === "" || row[at] === "–"));
  const box = h("div", h("div.tablewrap", h("table", h("thead", h("tr", head.map((text, at) => h("th", { scope: "col", class: right[at] ? "r" : "" }, text)))),
    h("tbody", rows.slice(0, 400).map(row => h("tr", row.map((cell, at) => h(at === 0 ? "th" : "td", { class: right[at] ? "r" : "", scope: at === 0 ? "row" : undefined }, cell instanceof Node ? cell : typeof cell === "number" ? number(cell) : cell ?? ""))))))));
  if (rows.length > 400) box.append(h("p.note", `The first 400 of ${number(rows.length)} rows.`));
  if (note) box.append(h("p.note", note));
  return box;
}

// Charts draw to the width they are given, so they are asked to draw again when the page changes width
const drawers = new Map();
const registerDraw = (work, key = work) => { drawers.set(key, work); };
const forgetDraws = () => { drawers.clear(); };
function redrawAll() { for (const [key, work] of [...drawers]) if (!(key instanceof Node) || key.isConnected) work(); }

// ---------- A table whose columns sort ----------

// columns: [{key, label, numeric?, render(row), value(row), wrap?, title?}]; `list` names the list it is, for the numbers that lead to it; `rowHref(row)` makes the
// whole row a way to its page
const tableStates = new Map(); // how each table is sorted and how much of it is drawn, kept across a redraw
function sortableTable(columns, rows, { id, list, initial, limit = 100, rowClass, rowHref, nothing = "Nothing to show.", label, class: name = "", pin } = {}) {
  const state = (id && tableStates.get(id)) || { key: initial?.key ?? null, descending: initial?.descending ?? false, limit };
  if (id) tableStates.set(id, state);
  const wrap = h("div", { class: `sheet ${name}`.trim(), "data-list": list, "data-rows": list ? rows.length : undefined });
  const pinFn = typeof pin === "function" ? pin : null;
  const draw = () => {
    const column = columns.find(each => each.key === state.key), value = column?.value;
    const ordered = value ? rows.map((row, at) => [value(row), at, row, pinFn ? (pinFn(row) ? 0 : 1) : 0]).sort(([x, i, , px], [y, j, , py]) => {
      if (px !== py) return px - py;
      const order = typeof x === "string" || typeof y === "string" ? String(x ?? "").localeCompare(String(y ?? ""), "en", { numeric: true }) : (x ?? -Infinity) - (y ?? -Infinity);
      return (state.descending ? -order : order) || i - j; // rows that are equal keep the order they came in
    }).map(each => each[2]) : rows;
    const head = h("tr", columns.map(each => {
      const th = h("th", { scope: "col", class: `c-${each.key}${each.numeric ? " r" : ""}`, title: each.tip ? undefined : each.title, "data-tip": each.tip ? "" : undefined, "aria-sort": each.key === state.key ? (state.descending ? "descending" : "ascending") : undefined },
        each.value ? h("button", { type: "button", "data-key": `${id}-sort-${each.key}`, onclick: () => { state.descending = each.key === state.key ? !state.descending : Boolean(each.numeric); state.key = each.key; draw(); wrap.querySelector(`[data-key="${id}-sort-${each.key}"]`)?.focus(); } }, each.label) : each.label ?? "");
      return each.tip ? tipOn(th, each.tip) : th;
    }));
    const body = h("tbody", ordered.slice(0, state.limit).map(row => {
      const href = rowHref?.(row), line = h("tr", { class: `${href ? "go " : ""}${rowClass?.(row) ?? ""}`.trim(), "data-id": row.id },
        columns.map(each => {
          const st = each.cellStyle?.(row);
          const cls = `c-${each.key}${each.numeric ? " r" : ""}${each.wrap ? " wrapok" : ""}${st?.["--sc"] ? " has-sc" : ""}`;
          return h("td", { class: cls, style: st, "data-label": each.label }, each.render(row));
        }));
      if (href) line.addEventListener("click", event => { if (!event.target.closest("a, button") && !String(getSelection())) goTo(href); });
      return line;
    }));
    if (!rows.length) body.append(h("tr", h("td", { colspan: columns.length }, nothing)));
    wrap.replaceChildren(h("div.tablewrap", h("table", { "aria-label": label }, h("thead", head), body)));
    if (ordered.length > state.limit) {
      const more = Math.min(limit, ordered.length - state.limit);
      wrap.append(h("div.pager", h("span", `${number(state.limit)} of ${number(ordered.length)} rows drawn`),
        h("button.btn", { type: "button", onclick: () => { state.limit += limit; draw(); } }, `Show ${number(more)} more`),
        ordered.length > state.limit + limit ? h("button.btn.quiet", { type: "button", "data-all": "", onclick: () => { state.limit = ordered.length; draw(); } }, "Show all") : null));
    }
    shownOrder.set(id, ordered);
  };
  draw();
  return wrap;
}
const shownOrder = new Map(); // the rows of each table as the reader last saw them ordered

// ---------- Notices: what the reader must know ----------

function notice(kind, ...content) {
  return h("div", { class: `notice ${kind}`, role: kind === "bad" ? "alert" : "note" }, icon(kind === "note" ? "info" : "warn"), h("div", ...content));
}
// The cautions of the document: the note on RNA, samples that failed, a run that has not finished, and the run's own warnings behind a fold
function notices({ overview = false } = {}) {
  const box = h("div.notices");
  if (META.note) box.append(notice("warn", h("p", META.note)));
  if (!overview) {
    for (const [key, message] of Object.entries(FAILURES)) {
      if (!BY_SAMPLE.has(key)) box.append(notice("bad", h("p", bold(`${upper(key)} failed. `), "This belongs to the run, not to one sample."), h("pre", message)));
    }
    if (META.finished === false && !following) {
      const done = SAMPLES.filter(sample => ["done", "failed"].includes(stageOf(sample))).length;
      box.append(notice("note", h("p", `The run had not finished when this page was written: ${number(done)} of ${number(SAMPLES.length)} samples were done, so more insertions may appear.`)));
    }
    const warnings = (META.warnings ?? []).filter(text => !/more than the page carries.*without their bases/i.test(String(text)));
    if (warnings.length) box.append(fold(plural(warnings.length, "note on this run", "notes on this run"), () => h("ul.plain", warnings.map(text => h("li", text))), { id: "warnings", open: warnings.length === 1 }));
  }
  return box.children.length ? box : null;
}

// ---------- The state of a sample: from the results, or from the run in progress ----------

let liveStages = new Map(); // what status.json says each sample is doing, which is newer than results.json
let liveTelemetry = [], liveStarted = null; // live machine readings merged from status.json so #/run stays fresh during long scans
let following = false;
let stalled = false; // the run has been silent for so long that it has probably stopped
const stageOf = sample => liveStages.get(sample.name)?.stage ?? sample.stage ?? "done";
const noteOf = sample => liveStages.get(sample.name)?.note ?? sample.note ?? "";
const messageOf = sample => liveStages.get(sample.name)?.message || sample.message || FAILURES[sample.name] || "";
const stageKind = stage => (stage === "done" || stage === "failed" ? stage : stage === "waiting" || stage === "queued" ? "" : "work");
// What a sample was doing when the run fell silent is not what it is doing now
const stageWord = s => ({ queued: "queued", waiting: "queued", reading: "downloading", evidence: "calling", done: "processed" })[s] ?? s;
const isQueuedDownload = each => each?.stage === "reading" && !finite(each?.pct) && (each?.note === "waiting for disk" || /^\d+(?:\.\d+)?\s*GB$/i.test(String(each?.note ?? "").trim()));
const stageMark = stage => { const kind = stageKind(stage), halted = stalled && kind === "work", w = stageWord(stage); return h("span.stage", h("i", { class: halted ? "" : kind, "aria-hidden": "true" }), halted ? `stopped? (${w})` : w); };
