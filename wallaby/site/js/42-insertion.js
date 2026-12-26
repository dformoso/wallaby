// 42-insertion: single putative insertion view, reads, checks, and links.

// Turn donor base mentions into links
function withDonorLinks(text, transfer) {
  const relevant = new Map(), relNames = new Set();
  const addContig = name => {
    const contig = name ? CONTIG.get(name) : null;
    if (!contig) return;
    for (const tok of [contig.label, contig.id]) if (tok) { relevant.set(tok, contig); relNames.add(tok); }
  };
  if (transfer?.v) {
    addContig(transfer.v.donor);
    for (const [name] of transfer.v.donors ?? []) addContig(name);
    for (const join of transfer.v.joins ?? []) addContig(join.donor_chrom);
  }
  const relAlt = [...relNames].sort((a, b) => b.length - a.length).map(label => label.replace(/[.*+?^${}()|[\]\\]/g, "\\$&")).join("|");
  const pattern = new RegExp(`(^|[^\\w])(${relAlt ? `${relAlt}|` : ""}[A-Za-z0-9_.|-]+):(\\d[\\d,]*)`, "g"), parts = [];
  let last = 0;
  for (const found of text.matchAll(pattern)) {
    const at = found.index + found[1].length, base = Number(found[3].replaceAll(",", ""));
    const contig = relevant.get(found[2]) ?? CONTIG.get(donorFromKey(found[2]));
    if (!contig || !base) continue;
    parts.push(text.slice(last, at), h("a", { href: donorHref(contig.name, { at: base, site: transfer?.id }) }, `${contig.label}:${found[3]}`));
    last = at + found[2].length + 1 + found[3].length;
  }
  parts.push(text.slice(last));
  return parts;
}

// ---------- The verdict: is there an insertion here, where, and how do the reads show it ----------

function verdict(transfer) {
  const v = transfer.v, { point } = v, host = HOST(), label = donorLabel(point?.donor_chrom ?? v.donor), spot = spotText(transfer), where = spot ? ` (${spot})` : "", say_ = [];
  const countsText = point?.donor != null
    ? ([v.chimeric && `${number(v.chimeric)} split`, v.hybrid && `${number(v.hybrid)} hybrid`].filter(Boolean).join(", ") || `${number(v.fragments)} frags`)
    : `${number(v.chimeric)} split, ${number(v.hybrid)} hybrid`;
  const endsText = point?.donor != null ? (transfer.both_flanks ? " · 2 ends" : " · 1 end") : "";
  const samplesText = SAMPLES.length > 1 && v.nsamples > 1 ? ` · ${number(v.nsamples)} samples` : "";
  if (point?.donor != null) {
    const part = featureText(point.donor, point.donor_chrom ?? v.donor);
    say_.push(hTip(upper(host), recipientHoverLines), " meets ", hTip(label, () => donorHoverLines(point.donor_chrom ?? v.donor)), " at ", tipOn(bold(place(transfer.chr, point.recipient)), () => chrHoverLines(transfer.chr)), " ↔ ", bold(number(point.donor)), `${part ? ` (${part})` : ""}${where} · ${countsText}${endsText}${samplesText}`);
  } else if (point) {
    say_.push(`Reads stop at `, tipOn(bold(place(transfer.chr, point.recipient)), () => chrHoverLines(transfer.chr)), `${where} · ${countsText} · `, hTip(label, () => donorHoverLines(v.donor)), ` base unknown${samplesText}`);
  } else {
    say_.push(`Crossing pairs at `, tipOn(bold(region(transfer.chr, transfer.start, transfer.stop)), () => chrHoverLines(transfer.chr)), `${where} · ${countsText} · join not resolved${samplesText}`);
  }
  const bal = evidenceBalance(transfer), tot = Math.max(1, bal.forCount + bal.neutralCount + bal.againstCount);
  const segs = [["ok", bal.forCount], ["neut", bal.neutralCount], ["warn", bal.againstCount]].filter(([, n]) => n > 0);
  const agRows = bal.rows.filter(r => r.againstText);
  const neutRow = !agRows.length ? bal.rows.find(r => !r.forText && !r.againstText && r.note) : null;
  const chips = agRows.length
    ? [...agRows.slice(0, 3).map(r => tipOn(h("span", { class: "ev-chip warn", tabindex: "0" }, r.label), () => [r.label, r.againstText])), agRows.length > 3 ? h("span", { class: "ev-chip neut" }, `+${number(agRows.length - 3)} more`) : null]
    : neutRow ? [tipOn(h("span", { class: "ev-chip neut", tabindex: "0" }, neutRow.id === "structure" && /Only one end/.test(neutRow.note) ? "1 end only" : neutRow.label), () => [neutRow.label, neutRow.note])] : [];
  return h("div", { class: `verdict t${v.tier}` }, tipOn(h("p", { class: "level" }, strength(v.tier), h("b", null, v.tier ? tierInfo(v.tier).label : "Not graded")), () => tierTip(v.tier)),
    h("div", null, h("p", { class: "sentence" }, say_),
      h("div", { class: "ev-brief" },
        h("span", { class: "ev-meter", "aria-hidden": "true" }, segs.map(([cls, n]) => h("i", { class: cls, style: { width: `${(n / tot * 100).toFixed(1)}%` } }))),
        h("span", { class: "ev-counts" }, h("span", { class: "ev-ok" }, `✓ ${number(bal.forCount)} for`), " · ", h("span", { class: bal.againstCount ? "ev-warn" : "ev-neut" }, `✕ ${number(bal.againstCount)} against`)),
        ...chips.filter(Boolean),
        h("button", { class: "link ev-more", type: "button", onclick: showWhy }, "Full breakdown ↓")),
      bal.tension ? h("p", { class: `ev-alert${v.tier <= 2 ? " warn" : ""}` }, icon("warn"), h("span", null, bal.tension)) : null,
      h("p", { class: "rankline" }, `Rank #${number(v.place)}/${number(TRANSFERS.length)} · ${number(v.checks.passed)}/${number(v.checks.applicable)} checks · `, h("button", { class: "link", type: "button", onclick: showWhy }, "Full breakdown"), " · ", h("button", { class: "link", type: "button", onclick: showRank }, "How rank works"))));
}
// Open rank-explanation or evidence-breakdown fold and focus its summary
function showFold(id) {
  const box = $(id);
  if (!box) return;
  box.open = true;
  box.scrollIntoView({ block: "start" });
  box.querySelector("summary")?.focus({ preventScroll: true });
}
const showRank = () => showFold("rank");
const showWhy = () => showFold("why");
function evidenceBalanceTable(transfer, bal = evidenceBalance(transfer)) {
  const v = transfer.v;
  const cell = (txt, cls, mk, note) => (txt ? h("td", { class: cls }, h("span", { class: `ev-mk ${mk}`, "aria-hidden": "true" }, mk === "ok" ? "✓" : "✕"), txt) : h("td", { class: cls }, note ? h("span", { class: "ev-neut" }, note) : h("span", { class: "ev-dash" }, "–")));
  return h("div", { class: "ev-box" },
    bal.tension ? h("p", { class: `ev-alert${v.tier <= 2 ? " warn" : ""}` }, icon("warn"), h("span", null, bal.tension)) : null,
    h("div", { class: "tablewrap ev-wrap" }, h("table", { class: "ev-bal", "aria-label": "Evidence for and against this insertion" },
      h("thead", null, h("tr", null, h("th", { scope: "col" }, "Factor"), h("th", { scope: "col" }, `For (${number(bal.forCount)})`), h("th", { scope: "col" }, `Against (${number(bal.againstCount)})`))),
      h("tbody", null, bal.rows.map(row => h("tr", null, h("th", { scope: "row" }, row.label), cell(row.forText, "ev-for", "ok", !row.againstText ? row.note : ""), cell(row.againstText, "ev-ag", "warn", "")))))));
}

// ---------- The reads ----------

const READ_VIEWS = [["", "Across join"], ["human", "Host"], ["donor", "Donor"], ["table", "Table"]];
const readState = new Map(); // for each place: the rows of identical copies that were opened one by one, and whether all rows are drawn
// View-tab strip with horizontal scroll arrows on narrow screens
function viewStrip(links) {
  const strip = h("nav", { class: "views", "aria-label": "Ways to look at the reads" }, links), box = h("div", { class: "viewstrip" }, strip);
  const arrow = (side, way) => h("button", { class: `more ${side}`, type: "button", tabindex: "-1", "aria-hidden": "true", onclick: () => { strip.scrollLeft += way * strip.clientWidth * 0.7; edges(); } }, icon(side));
  const edges = () => { box.classList.toggle("before", strip.scrollLeft > 4); box.classList.toggle("after", strip.scrollLeft + strip.clientWidth < strip.scrollWidth - 4); };
  box.append(arrow("left", -1), arrow("right", 1));
  strip.addEventListener("scroll", edges, { passive: true });
  let placed = false;
  registerDraw(() => {
    const chosen = strip.querySelector('[aria-current="true"]');
    if (!placed && chosen) { placed = true; strip.scrollLeft = Math.max(0, chosen.offsetLeft - (strip.clientWidth - chosen.offsetWidth) / 2); }
    edges();
  }, box);
  return box;
}
// Reads graph block (`at(view)` builds URLs; `key` keeps open state)
function readsBlock(reads, { view = "", at, href, key, title, choice, genes, copies = false, weak = "" }) {
  const box = h("section", { class: "block reads", id: "reads", "aria-labelledby": "reads-title" }), state = readState.get(key) ?? { more: false, spread: new Set() }, host = h("div", { class: "graphhost" }), foot = h("div", { class: "graphfoot" }), label = donorLabel(reads.donor), human = HOST();
  readState.set(key, state);
  box.append(h("header", null, h("h2", { id: "reads-title" }, title), choice ?? null,
    reads.pairs.length ? viewStrip( READ_VIEWS.map(([name, text]) => { const el = h("a", { href: at(name), "aria-current": name === view ? "true" : undefined, "data-key": `view-${name}` }, name === "human" ? `${text}: ${human}` : name === "donor" ? `${text}: ${donorShortLabel(reads.donor, 16)}` : text); return name === "human" ? tipOn(el, recipientHoverLines) : name === "donor" ? tipOn(el, () => donorHoverLines(reads.donor)) : el; })) : null), host, foot);
  if (!reads.pairs.length) {
    let drawn = true;
    registerDraw(() => { drawn = drawSketch(host, reads); if (!drawn) host.replaceChildren(h("p", { class: "note" }, "No join or count to draw.")); }, box);
    foot.append(h("p", { class: "note" }, `Counts only — single reads stored for ${number(LOCI.filter(locus => locus.detail?.length).length)}/${number(LOCI.length)} loci `, tipQ("?", "The results file omits individual reads here; each bar summarizes the count for one read kind.")), readsLegend(reads, "sketch"));
    return box;
  }
  const draw = () => {
    // One row per distinct pair; exact copies merged unless every=true; weak band collapsed while strong rows exist.
    const frame = frameOf(reads), items = mergeCopies(reads.pairs, { spread: state.spread, every: copies });
    for (const item of items) item.weak = weakness(item, frame);
    const strong = items.filter(item => !item.weak), faint = items.filter(item => item.weak), faintPairs = sum(faint, "n"), open = weak === "show" ? true : weak === "hide" ? false : !strong.length;
    // Order strongest first, then cap strong and weak bands separately (planRows, 35-reads.js).
    const table = view === "table", { ranked, pairs } = planRows(items, { open, more: state.more, table });
    const drawnWeak = pairs.filter(item => item.weak).length;
    let layout = null;
    const band = { count: faintPairs, rows: faint.length, open, href: href({ weak: open ? "hide" : "show" }) };
    if (view === "table") host.replaceChildren(pairTable(reads, ranked));
    else if (view) drawPile(host, reads, pairs, view, { genes: view === "human" ? genes ?? [] : contigOf(frame.joinDonor ?? reads.donor)?.genes ?? [], whole: ranked });
    else ({ layout } = drawAcross(host, reads, pairs, ranked, { band, onSpread: name => { state.spread.add(name); readState.set(key, state); draw(); } }));
    if (view && view !== "table" && !ranked.length && faintPairs) host.append(h("p", { class: "note" }, "All reads are weak and hidden — use Show weak below."));
    // Count distinct stored pairs (engine fragments are counted across the whole locus).
    const distinct = new Set(reads.pairs.map(pair => pair.key)).size, merged = reads.pairs.length - distinct, still = reads.pairs.length - items.length; // copies, and those that are still one row with another
    const copiesNote = !merged ? "" : still === merged ? "merged into ×N rows" : !still ? "expanded one by one" : `${number(still)} merged into ×N rows, ${number(merged - still)} expanded`;
    const strongKeys = new Set(strong.map(i => i.key)).size, strongChimeric = new Set(strong.filter(i => i.group === "chimeric").map(i => i.key)).size, strongOther = strongKeys - strongChimeric, strongDup = Math.max(0, sum(strong, "n") - strongKeys), compTotal = strongKeys + strongDup + faintPairs;
    const compSegs = compTotal ? [
      ["strong chimeric", strongChimeric, "rs-chim"],
      ["strong hybrid/other", strongOther, "rs-hyb"],
      ["PCR copies", strongDup, "rs-dup"],
      ["weak pairs", faintPairs, "rs-weak"],
    ].filter(([, n]) => n > 0) : [];
    const rsBar = compSegs.length ? tipOn(h("div", { class: "rs-bar", "aria-hidden": "true" }, compSegs.map(([, n, cls]) => h("i", { class: cls, style: { width: `${(n / compTotal * 100).toFixed(1)}%` } }))), () => ["Read-support composition", ...compSegs.map(([lbl, n]) => `${lbl}: ${number(n)} (${percent(n / compTotal)})`)]) : null;
    const countParts = [
      tipOn(h("span", { tabindex: "0" }, bold(merged > 0 || reads.pairs.length > 1 ? `${number(distinct)} distinct` : plural(distinct, "read pair"))),
        [plural(reads.pairs.length, "stored pair"), merged > 0 ? `${plural(merged, "identical PCR copy", "identical PCR copies")} ${copiesNote}` : "All stored pairs are distinct"]),
      merged > 0 ? tipQ(`${plural(merged, "copy", "copies")}${!still ? " (expanded)" : still < merged ? ` (${number(still)} merged)` : ""}`,
        `Identical PCR copies ${copiesNote}. ${still ? "Click ×N or Expand copies to show each." : "Click Merge copies to collapse."}`) : null,
      !strong.length ? "0 strong" : null,
      faintPairs ? tipQ(`${plural(faintPairs, "weak read")}${!open && !table ? " hidden" : ""}`,
        table ? "Marked in the table." : !open ? "Hidden (fits other places, <35 bp match, or off-join). Toggle Show to inspect." : `Drawn faint${view ? "" : " below"} (fits other places, <35 bp match, or off-join).`) : null,
    ].filter(Boolean);
    host.prepend(...[h("p", { class: "rcount" }, countParts.flatMap((part, i) => (i ? ["·", part] : [part]))), rsBar].filter(Boolean));
    const buttons = [], drawn = new Set(pairs), left = ranked.filter(item => !drawn.has(item));
    // what the cut leaves out, by kind, so that no kind of row is missing without a word
    const leftOut = [...Object.keys(GROUPS).map(name => [`${number(left.filter(item => !item.weak && item.group === name).length)} ${GROUPS[name].many}`, left.some(item => !item.weak && item.group === name)]), [`${number(left.filter(item => item.weak).length)} weak`, left.some(item => item.weak)]].filter(([, any]) => any).map(([text]) => text);
    if (pairs.length < ranked.length) buttons.push(h("button", { class: "btn", type: "button", onclick: () => { state.more = true; draw(); } }, reads.kept < reads.crossing ? `Show ${number(ranked.length)} kept` : `Show all ${number(ranked.length)} rows`));
    if (merged > 0 || copies) buttons.push(h("a", { class: "btn", href: href({ copies: copies ? "" : "1" }), "aria-pressed": String(copies), "data-key": "copies" }, copies ? "Merge copies" : "Expand copies"));
    if (view && view !== "table" && faintPairs) buttons.push(h("a", { class: "btn", href: href({ weak: open ? "hide" : "show" }), "data-key": "weak" }, open ? "Hide weak" : `Show ${number(faintPairs)} weak`));
    const hasPartContigs = reads.pairs.some(pair => pair.donor.some(part => part[5]));
    const metaParts = [
      leftOut.length ? `Not shown: ${leftOut.join(", ")}` : null,
      reads.kept < reads.crossing ? tipOn(h("span", { class: "tipq", tabindex: "0" }, `${number(reads.kept)}/${number(reads.crossing)} stored`), "Per-locus cap keeps join-spanning reads first; numbers below count all pairs.") : null,
      reads.others.length ? `Also matches ${listOf(reads.others.map(donorLabel), 3)}${hasPartContigs ? " (each match names its sequence)" : "; the results do not say which"}` : null,
      view === "table" ? null : tipQ("Notes", [
        "Read graph notes",
        view ? "• Each bar is one read" : "• One row per pair (identical copies merged)",
        ...(faintPairs ? ["• Faint bars: weak reads (multi-mapping, <35 bp, or off-join)"] : []),
        "• R1/R2 mate order and extra-match links are not stored",
      ]),
    ].filter(Boolean);
    foot.replaceChildren(...[buttons.length ? h("div", { class: "row" }, buttons) : null, view === "table" ? null : readsLegend(reads, view, { weak: drawnWeak > 0, farOther: Boolean(layout?.farOther), farAway: Boolean(layout?.farAway), farPast: Boolean(layout?.farPast), farGuess: Boolean(layout?.farGuess), farHuman: Boolean(layout && (layout.farL || layout.farR)), copies: merged > 0 && !copies, pale: layout && layout.x.middle1 > layout.x.middle0 && !layout.whole, tsd: layout?.tsd ?? null }),
      metaParts.length ? h("p", { class: "note" }, metaParts.flatMap((part, i) => (i ? [" · ", part] : [part]))) : null].filter(Boolean));
  };
  registerDraw(draw, box);
  return box;
}
function readsLegend(reads, view, { weak = false, farOther = false, farAway = false, farPast = false, farGuess = false, farHuman = false, copies = false, pale = false, tsd = null } = {}) {
  const human = HOST(), label = donorLabel(reads.donor), item = (mark, text, tip) => h("li", null, mark, tip ? tipOn(h("span", { class: "tipq", tabindex: "0" }, text), tip) : h("span", null, text)), sample = name => { const svg = s("svg", { class: "key", width: 34, height: 12, "aria-hidden": "true" }), fill = arrows(svg, 12, 11); readBar(svg, { x0: 1, x1: 33, y: 6, bar: 11, genome: name, fill: fill(true) }); return svg; };
  return h("ul", { class: "legend keys", "aria-label": "Key to the graph" },
    item(sample("human"), human), item(sample("donor"), donorShortLabel(reads.donor, 18)),
    item(h("i", { class: "k mates" }), "pair link"),
    view === "sketch" ? null : item(h("i", { class: "k rest" }), "unmapped"),
    item(h("i", { class: "k join" }), "join"),
    tsd ? item(h("i", { class: "k tsd" }), `TSD (${number(tsd.bp)} bp)`, () => tsdTip(tsd, reads.chr)) : null,
    pale ? item(h("i", { class: "k pale" }), "unseen body") : null,
    farAway || farPast || farOther ? item(h("i", { class: "k far" }), `${donorShortLabel(reads.donor, 14)} off-scale`, `A match on ${farOther && !farAway && !farPast ? "another donor sequence" : label}: ${[farOther ? "homologous donor contig" : "", farAway ? "away from join" : "", farPast ? `past the ${farGuess ? "estimated " : ""}insertion end` : ""].filter(Boolean).join(", or ")}`) : null,
    farHuman ? item(h("i", { class: "k far" }), `${reads.chr}: >${number(REACH)} bp`, `A match on ${reads.chr} reaches more than ${number(REACH)} bases from the join`) : null,
    view === "human" || view === "donor" ? item(h("i", { class: `k mate ${view === "human" ? "donor" : "human"}` }), `mate on ${view === "human" ? donorShortLabel(reads.donor, 14) : human}`) : null,
    copies ? item(h("i", { class: "k copies" }, "×N"), "copies", "Click ×N to expand identical PCR copies") : null,
    reads.longReads?.length ? item(h("i", { class: "k cpg" }), "5mC CpG", "Single-molecule mammalian 5mC methylation decile ticks (0–9)") : null,
    weak ? item(h("i", { class: "k unsure" }), "weak", "Faint bars are weak evidence") : null,
    h("li", { class: "say" }, "arrows = strand"));
}

// ---------- What stands behind the folds ----------

function evidenceVisuals(transfer, bal) {
  const v = transfer.v, seen = v.detail.pairs, res = v.checks.resolved, X = 148, W = 304, H = 16;
  const tot = Math.max(1, bal.forCount + bal.neutralCount + bal.againstCount), els = [];
  let y = 14;
  els.push(s("text", { x: X - 10, y: y + 12, "text-anchor": "end", class: "strong" }, "Evidence summary"));
  let cx = X;
  for (const [col, n, lbl] of [["var(--ok)", bal.forCount, "For"], ["var(--line-2)", bal.neutralCount, "Neutral"], ["var(--warn)", bal.againstCount, "Against"]]) {
    if (!n) continue;
    const sw = (n / tot) * W;
    els.push(tipOn(s("rect", { x: cx.toFixed(1), y, width: Math.max(2, sw).toFixed(1), height: H, rx: 3, fill: col }), `${lbl}: ${number(n)}`));
    cx += sw;
  }
  const bLbl = `${bal.forCount} for · ${bal.againstCount} against${bal.neutralCount ? ` · ${bal.neutralCount} neutral` : ""}`;
  els.push(s("text", { x: X + W + 12, y: y + 12, class: "num" }, bLbl));
  y += 38;
  const barRow = (label, val, max, thr, thrLbl, ok, valLbl) => {
    const bw = clamp(max > 0 ? (val / max) * W : 0, 0, W), tx = X + clamp(max > 0 ? (thr / max) * W : 0, 0, W);
    const tAnchor = tx - X < 20 ? "start" : X + W - tx < 20 ? "end" : "middle", tX = tAnchor === "start" ? X : tAnchor === "end" ? X + W : tx;
    els.push(
      s("text", { x: X - 10, y: y + 12, "text-anchor": "end" }, label),
      s("rect", { x: X, y: y + 2, width: W, height: 12, rx: 3, fill: "var(--tint)" }),
      s("rect", { x: X, y: y + 2, width: bw.toFixed(1), height: 12, rx: 3, fill: ok ? "var(--ok)" : "var(--warn)" }),
      s("line", { x1: tx.toFixed(1), x2: tx.toFixed(1), y1: y - 1, y2: y + 15, stroke: "var(--ink-2)", "stroke-width": 1.5, "stroke-dasharray": "3 2" }),
      s("text", { x: tX.toFixed(1), y: y - 5, "text-anchor": tAnchor, class: "ev-thr" }, thrLbl),
      s("text", { x: X + W + 12, y: y + 12, class: "num" }, valLbl),
    );
    y += 36;
  };
  if (res && v.point?.reach) {
    const [hr, dr] = v.point.reach, mx = Math.max(120, hr, dr);
    barRow("Host reach", hr, mx, REACH_MIN, "35 bp", hr >= REACH_MIN, `${number(hr)} bp`);
    barRow("Donor reach", dr, mx, REACH_MIN, "35 bp", dr >= REACH_MIN, `${number(dr)} bp`);
  } else if (!res && seen?.hParts >= 3) {
    const pct = seen.dClip / seen.hParts;
    barRow("Double-clipped mates", pct, 1, 0.5, "50%", pct < 0.5, `${number(seen.dClip)}/${number(seen.hParts)} (${Math.round(pct * 100)}%)`);
    if (seen.stored > 0) barRow("Pairs ≥35 bp both", seen.longPairs / seen.stored, 1, 0.01, ">0", seen.longPairs > 0, `${number(seen.longPairs)}/${number(seen.stored)}`);
  }
  if (v.fragments > 0) {
    const sh = v.chimeric / v.fragments;
    barRow("Split-read share", sh, 1, SPLIT_SHARE, "10%", sh >= SPLIT_SHARE, shareText(sh));
  }
  if (transfer.log10_e != null) {
    const sep = Math.max(0, -transfer.log10_e), thr = Math.max(0, -Math.log10(ALPHA)), mx = Math.max(20, thr * 4, Math.min(60, sep));
    barRow("Noise separation", Math.min(sep, mx), mx, thr, `α=${ALPHA}`, v.significant, transfer.chance ? tidyChance(transfer.chance) : chanceWords(transfer.log10_e));
  }
  return s("svg", { class: "chart ev-svg", viewBox: `0 0 680 ${y - 6}`, role: "img", "aria-label": `Evidence summary bars: ${bLbl}` }, els);
}
function tierCriteriaList(transfer, bal) {
  const v = transfer.v, info = tierInfo(v.tier), codes = new Set(v.flagCodes);
  const items = [];
  const add = (state, head, body) => items.push(h("li", null, h("span", { class: `ev-mk ${state === "pass" ? "ok" : state === "fail" ? "warn" : "neut"}`, "aria-hidden": "true" }, state === "pass" ? "✓" : state === "fail" ? "✕" : "·"), h("span", null, bold(`${head}: `), body)));
  if (!PROVEN_BY_ENGINE) {
    add("neut", info.label, info.rule ? `${upper(info.rule)}.` : "Legacy run rules apply.");
    return h("ul", { class: "ev-rules" }, items);
  }
  const many = META.calling?.high_fragments ?? 5, some = META.calling?.confident_split ?? 3;
  const p = v.point, r = p?.reach, res = v.checks.resolved, pairs = v.counted ?? v.hybrid, frags = p?.fragments ?? 0;
  const reachOk = res && !codes.has("short_overhang") && (!r || Math.min(...r) >= REACH_MIN);
  const donorOk = !codes.has("donor_absent"), cleanIdx = activeChecks().findIndex(c => c.key === "clean"), cleanOk = cleanIdx < 0 || v.checks.states[cleanIdx] !== "fail";
  if (v.tier === 1) {
    add(reachOk && frags >= many && pairs >= 1 ? "pass" : "neut", "Path A (single-sided)", `≥${number(many)} proven split fragments + ≥1 counted pair (here: ${number(frags)} split, ${number(pairs)} pairs)`);
    add(reachOk && frags >= some && transfer.both_flanks ? "pass" : "neut", "Path B (dual-sided)", `≥${number(some)} proven split fragments + both ends found (here: ${number(frags)} split, ${transfer.both_flanks ? "2 ends" : "1 end"})`);
    add(reachOk ? "pass" : "fail", "Join proof", `≥35 bp reach on each side with ≥30 unique bp (here: ${r ? `${number(r[0])}/${number(r[1])} bp` : "not resolved"})`);
    add(donorOk && cleanOk ? "pass" : "fail", "Donor & artifact gate", donorOk && cleanOk ? "donor reads present and locus passes artifact gate" : "see failing rows in table above");
  } else if (v.tier === 2) {
    add(reachOk && frags >= some ? "pass" : "neut", "Path A (split reads)", `≥${number(some)} proven split fragments with ≥35 bp reach (here: ${number(frags)} split${r ? `, ${number(r[0])}/${number(r[1])} bp` : ""})`);
    add(pairs >= some + 2 && !bal.doubleClipped ? "pass" : "fail", "Path B (pairs only)", `≥${number(some + 2)} counted spanning pairs with ≥30 bp mates (here: ${number(pairs)} pairs${bal.doubleClipped ? ", double-clipped!" : ""})`);
    add(donorOk && !bal.blocking ? "pass" : "fail", "Donor & artifact gate", donorOk && !bal.blocking ? "donor reads present and no blocking artifact" : "failed — review table above");
  } else if (v.tier === 3) {
    add(v.held ? "fail" : "neut", v.held ? "Held-back call" : "Modest support", v.held ? `lowered from ${tierInfo(v.held).label} by the proof or artifact gate` : "2 split fragments, ≥2 spanning pairs, or 1 split + 1 pair");
    add(v.significant ? "pass" : "fail", "Random-noise check", `E < α (${ALPHA})`);
  } else {
    add("neut", info.label || "Weak", `1 uniquely placed read/pair, or E ≥ α (${ALPHA})`);
  }
  return h("ul", { class: "ev-rules" }, items);
}
function whyInside(transfer) {
  const v = transfer.v, bal = evidenceBalance(transfer), words = tidyChance(transfer.chance ?? (transfer.log10_e != null ? chanceWords(transfer.log10_e) : "")), noise = v.rows.map(row => BY_SAMPLE.get(row.sample)?.alone).filter(value => value != null), info = tierInfo(v.tier);
  const notes = v.why.filter(text => !/^unrelated fragments/.test(text));
  return h("div", { class: "stack-s why-full" },
    h("h3", null, "Evidence summary & proof thresholds"),
    evidenceVisuals(transfer, bal),
    h("h3", null, "For & against breakdown"),
    evidenceBalanceTable(transfer, bal),
    h("h3", null, `What ${info.label} requires`),
    tierCriteriaList(transfer, bal),
    h("h3", null, "Engine notes & chance test"),
    notes.length ? h("ul", { class: "ev-bullets" }, notes.map(text => h("li", null, withDonorLinks(tidyChance(text), transfer)))) : null,
    words ? facts([
      { label: "By chance", value: words, note: v.significant ? `below α = ${ALPHA}` : `within chance (α = ${ALPHA})` },
      noise.length ? { label: "Sample noise", value: noise.length > 1 ? `${number(least(noise))}–${number(top(noise))}` : number(noise[0]), note: "stray donor fragments" } : null,
      { label: "What it rules out", value: "Random placement only", note: "repeats need the artifact gate" },
    ]) : null,
    transfer.confidence ? h("p", { class: "muted" }, `Best single place confidence: ${transfer.confidence}; the evidence tier above is the better guide.`) : null,
    h("p", null, h("a", { href: address("help", { part: "m-tiers" }) }, "Full methods & tier rules →")));
}
// How this insertion's place in the list is made: each check with what it found, the cautions that failures add, and the order
function rankInside(transfer) {
  const v = transfer.v, { rows, bonusRow: bonus, cautions } = v.detail, mark = state => (state === "pass" ? h("span", { class: "check yes" }, icon("check"), h("span", { class: "sr" }, "yes")) : state === "fail" ? h("span", { class: "check no" }, icon("x"), h("span", { class: "sr" }, "no")) : h("span", { class: "check na" }, "–", h("span", { class: "sr" }, "does not apply")));
  const list = [...rows, ...(bonus ? [bonus] : [])], held = count(HELD_ALL);
  const links = [
    h("a", { href: address("help", { part: "m-chk" }) }, "Full ranking rules (Methods) →"),
    held ? tally(HELD_ALL, n => `Show ${number(n)} held-back ${n === 1 ? "call" : "calls"}`) : null,
  ].filter(Boolean).flatMap((el, i) => (i ? [" · ", el] : [el]));
  return h("div", { class: "stack-s" },
    facts([
      { label: "Check rank", value: `#${number(v.place)} / ${number(TRANSFERS.length)}`, note: "default list order" },
      { label: "Engine rank", value: `#${number(v.rank)}`, note: v.tier ? `${tierInfo(v.tier).label}${v.held ? ` (held from ${tierInfo(v.held).label})` : ""}` : "not graded" },
      { label: "Checks", value: `${number(v.checks.passed)} / ${number(v.checks.applicable)} passed`, note: `${number(v.checks.failed)} failed · n/a excluded` },
      { label: "Sort factors", value: `${v.checks.reads ? "Reads stored" : "Counts only"} · ${v.checks.resolved ? "Exact join" : "Pairs only"}`, note: `${plural(v.fragments, "fragment")}${v.checks.bonus ? " · LTR end" : ""}${v.held ? " · held back" : ""}` },
    ]),
    h("div", { class: "tablewrap" }, h("table", { "aria-label": "The checks of this insertion" }, h("thead", null, h("tr", null, ["", "Check", "What it found"].map(text => h("th", { scope: "col" }, text)))),
      h("tbody", null, list.map(row => h("tr", null, h("td", null, mark(row.state)), h("td", null, row.label), h("td", null, row.value || "")))))),
    cautions.length ? h("ul", { class: "plain" }, cautions.map(flag => h("li", null, icon("warn"), " ", flag.text))) : null,
    !v.checks.reads ? h("p", { class: "muted small" }, "Counts only: reads are stored for the highest-ranked insertions, which always sort above counts-only rows.") : null,
    h("p", { class: "small" }, links));
}
function joinsTable(joins, chr, donor, transfer) {
  if (!joins.length) return h("p", null, "No join was found: no read crosses between the genomes, and too few reads are cut short at one base. The read pairs still point at this place.");
  const overlap = join => (join.microhomology == null ? "–" : join.microhomology > 0 ? plural(Math.round(join.microhomology), "base") : join.microhomology < 0 ? `none; ${plural(Math.round(-join.microhomology), "extra base")}` : "none");
  const heads = [[`${upper(HOST())} lies`], [`Base on ${HOST()}`], [`Base on the donor`], ["Donor runs"], ["Chimeric fragments", 1], ["Cut short here", 1], ["Fragments in all", 1], ["Longest match, human / donor", 1], [term("overlap", "Shared bases")], ["Gene"]];
  return h("div", { class: "tablewrap" }, h("table", { "aria-label": "The joins found at this place" }, h("thead", null, h("tr", null, heads.map(([label, right]) => h("th", { scope: "col", class: right ? "r" : "" }, label)))),
    h("tbody", null, joins.map(join => h("tr", null, h("td", null, join.flank === "L" ? "to the left" : "to the right"), h("td", null, hTip(place(chr, join.recipient), () => chrHoverLines(chr))),
      h("td", null, join.donor != null ? tipOn(h("a", { href: donorHref(join.donor_chrom ?? donor, { at: join.donor, site: transfer?.id }) }, donorPlace(join, donor)), () => donorHoverLines(join.donor_chrom ?? donor)) : h("span", { class: "muted" }, "not known")),
      h("td", null, join.orientation === "+" ? "forward" : join.orientation === "-" ? "reversed" : "not known"), h("td", { class: "r" }, number(join.split)), h("td", { class: "r" }, number(join.clipped)), h("td", { class: "r" }, number(join.fragments)),
      h("td", { class: "r" }, join.reach ? `${number(join.reach[0])} / ${number(join.reach[1])}` : "–"), h("td", null, overlap(join)), h("td", null, join.genes ? [geneListTips(geneNames(join.genes), 4), join.where ? `, ${WHERE[join.where] ?? join.where}` : ""] : join.where ? WHERE[join.where] ?? join.where : "–"))))));
}
function samplesTable(transfer, at) {
  return sortableTable([
    { key: "sample", label: "Sample", render: r => tipOn(h("a", { href: sampleHref(r.sample) }, r.sample), () => sampleHoverLines(r.sample)), value: r => r.sample },
    ...(HAS_DEPTH ? [{ key: "depth", label: "Depth", numeric: true, render: r => formatDepthX(r.sample) || "–", value: r => SAMPLE_DEPTH.get(r.sample)?.x ?? -1 }] : []),
    { key: "own", label: "This sample alone", render: row => evidence(row.tier ?? 0), value: row => row.tier ?? 9 },
    { key: "fragments", label: "DNA fragments", numeric: true, render: row => number(row.fragments), value: row => row.fragments },
    { key: "chimeric", label: "Chimeric", numeric: true, render: row => number(row.split), value: row => row.split },
    { key: "hybrid", label: "Hybrid", numeric: true, render: row => number(row.discordant), value: row => row.discordant },
    { key: "join", label: "Join", render: row => (row.breakpoint ? `${number(row.breakpoint.recipient)}${row.breakpoint.donor != null ? ` | ${donorLabel(transfer.v.donor)} ${number(row.breakpoint.donor)}` : ""}` : "–"), value: row => row.breakpoint?.recipient ?? 0 },
    { key: "chance", label: "By chance", render: row => (row.log10_e != null ? chanceWords(row.log10_e) : "–"), value: row => row.log10_e ?? 99 },
    { key: "reads", label: "", render: row => h("a", { class: "see", href: at(row.sample) }, "See its reads") },
  ], transfer.v.rows, { id: `samples-of-${transfer.id}`, limit: 40, label: "The samples that have this insertion" });
}
function genesInside(transfer) {
  const host = h("div"), models = transfer.gene_models ?? [];
  let close = false;
  const pick = () => { const control = seg("How much of the genes to draw", [["whole", "Whole genes"], ["close", "Close up"]], close ? "close" : "whole", key => { close = key === "close"; holder.replaceChildren(pick()); geneStrip(host, transfer, close); }); return control; };
  const holder = h("div", null, pick());
  registerDraw(() => geneStrip(host, transfer, close), host);
  return h("div", { class: "stack-s" }, holder, host, h("p", { class: "note" }, models.length ? `${transfer.v.genes.length ? "" : "Intergenic: nearest gene each side. "}Boxes = exons · line = intron · arrows = strand` : "No gene within 100 kb."));
}
function donorInside(transfer) {
  const { left, right, stretch, towards, contig } = joinsOf(transfer), host = h("div"), label = contig?.label ?? DONOR.name;
  if (stretch?.kind === "rough") { // where the reads really match, when they are kept: a single stray match far away does not count for all that lies between
    const pairs = transfer.v.samples.flatMap(sample => readsOf(transfer, sample).pairs), groups = matchGroups(pairs.some(pair => pair.sure) ? pairs.filter(pair => pair.sure) : pairs, contig?.name);
    if (groups.length) stretch.boxes = groups.map(group => [group.from, group.to]);
  }
  const pins = [left, right].filter(join => join?.donor != null).map(join => ({ pos: join.donor, flank: join.flank, towards: towards(join), label: number(join.donor) }));
  registerDraw(() => donorTrack(host, { pins, stretch, lanes: 3, contig }), host);
  const note = stretch?.kind === "wrap" ? `Spans circular end→1 of ${label} (ends shaded; inner gap unknown)`
    : stretch?.kind === "rough" ? `Shaded: read matches on ${label} (full span unknown)` : stretch ? `Shaded: inserted ${label} stretch${genesInStretch(stretch, contig).length ? ` (${listOf(genesInStretch(stretch, contig).map(gene => gene.name))})` : ""}` : "";
  return h("div", { class: "stack-s" }, host, note ? h("p", { class: "note" }, note) : null, h("p", null, h("a", { href: donorHref(contig?.name ?? transfer.v.donor, { at: left?.donor ?? right?.donor, site: transfer.id }) }, `${label}: all its genes, joins and bases`)));
}
function nearbyInside(transfer, near) {
  const spot = (DOC?.hotspots ?? []).find(each => each.transfers?.includes(transfer.id));
  return h("div", { class: "stack-s" }, h("ul", { class: "plain" }, near.slice(0, 12).map(other => h("li", null, tipOn(h("a", { href: insertionHref(other) }, `${donorShortLabel(other.v.donor, 28)} at ${other.v.locusText}`), () => insertionTip(other)), `, ${distance(Math.abs(other.v.at - transfer.v.at))} away, ${tierWord(other.v.tier)}, ${plural(other.v.nsamples, "sample")}`))),
    near.length > 12 ? h("p", null, `and ${number(near.length - 12)} more.`) : null,
    spot ? h("p", null, "This stretch is a ", term("hotspot", "hotspot"), ": ", insertionTally({ region: `${spot.chr}:${spot.start}-${spot.stop}`, tier: "all" }), ` of ${plural(spot.n_samples, "sample")} within ${distance(spot.stop - spot.start)}.`) : null);
}

// ---------- The page ----------

// Previous/next stepper and jump menu within the originating list
function stepper(transfer) {
  let order = shownOrder.get("insertions") ?? [];
  if (!order.includes(transfer)) { order = select({}); lastList = { filter: tidy({}), href: listHref({}) }; }
  if (!order.includes(transfer)) { const filter = { tier: String(transfer.v.tier || "all") }; order = select(filter); lastList = { filter: tidy(filter), href: listHref(filter) }; }
  shownOrder.set("insertions", order);
  const at = order.indexOf(transfer), step = (offset, label, key) => { const other = order[at + offset]; return h("a", { class: "btn", href: other ? insertionHref(other) : undefined, "aria-disabled": other ? undefined : "true", "data-key": `step${offset}`, "aria-label": `${label} insertion (key ${key})`, title: `${label} (${key})` }, offset < 0 ? icon("left") : null, label, offset > 0 ? icon("right") : null); };
  const from = clamp(at - 60, 0, Math.max(0, order.length - 120)), near = order.slice(from, from + 120);
  const jump = h("select", { "aria-label": "Jump to another insertion of the list", "data-key": "jump", onchange: event => goTo(insertionHref(BY_ID.get(Number(event.target.value)))) }, near.map(each => h("option", { value: each.id, selected: each === transfer }, `${each.id} · ${MULTI ? `${donorShortLabel(each.v.donor, 14)} · ` : ""}${each.v.point ? "join at " : "about "}${each.v.locusText}`)));
  jump.value = String(transfer.id);
  return h("div", { class: "stepper" }, h("a", { class: "back", href: lastList.href, "data-count": order.length === count(lastList.filter) ? order.length : undefined, "data-list": "insertions" }, icon("left"), `List (${number(order.length)})`),
    h("div", { class: "steps" }, h("span", { class: "muted" }, `${number(at + 1)} of ${number(order.length)}`), step(-1, "Prev", "k"), jump, step(1, "Next", "j")));
}

function teFingerprintDiagram(teFp) {
  const W = 540, H = 96;
  const endColor = ok => (ok === true ? "var(--ok)" : ok === false ? "var(--warn)" : "var(--ink-3)");
  const endWord = (side, ok) => `${side}: ${ok === true ? "TIR/LTR end" : ok === false ? "internal break" : teFp.terminal === "none" ? "n/a" : "unresolved"}`;
  const svg = s("svg", { class: "chart te-diagram", viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": `TE termini schematic for ${teFp.family}: ${endWord("Left", teFp.left_at_end)}, ${endWord("Right", teFp.right_at_end)}` });
  // Host flanks
  svg.append(
    s("rect", { x: 14, y: 34, width: 102, height: 18, rx: 3, fill: "var(--human)" }),
    s("rect", { x: 424, y: 34, width: 102, height: 18, rx: 3, fill: "var(--human)" }),
    s("text", { x: 65, y: 26, "text-anchor": "middle", class: "te-lbl" }, upper(HOST())),
    s("text", { x: 475, y: 26, "text-anchor": "middle", class: "te-lbl" }, upper(HOST())));
  // Donor TE body + TIR/LTR end caps
  svg.append(
    s("rect", { x: 120, y: 31, width: 300, height: 24, rx: 4, fill: "var(--donor)", "fill-opacity": 0.28, stroke: "var(--donor)", "stroke-width": 1.5 }),
    s("rect", { x: 120, y: 31, width: 22, height: 24, rx: 3, fill: "var(--donor-soft)", stroke: "var(--donor)", "stroke-width": 1.5 }),
    s("rect", { x: 398, y: 31, width: 22, height: 24, rx: 3, fill: "var(--donor-soft)", stroke: "var(--donor)", "stroke-width": 1.5 }),
    s("text", { x: 270, y: 47, "text-anchor": "middle", class: "strong te-body-lbl" }, short(`${teFp.family || "Element"} (${teFp.class || "TE"})`, 36)));
  // Left & right join pins
  for (const [px, ok, side] of [[118, teFp.left_at_end, "L"], [422, teFp.right_at_end, "R"]]) {
    const col = endColor(ok);
    svg.append(
      s("line", { x1: px, x2: px, y1: 16, y2: 64, stroke: col, "stroke-width": 2, "stroke-dasharray": ok == null ? "3 2" : "none" }),
      s("circle", { cx: px, cy: 16, r: 5, fill: ok == null ? "var(--bg)" : col, stroke: col, "stroke-width": 2 }),
      s("text", { x: px, y: 76, "text-anchor": "middle", class: "te-end-lbl", style: { fill: col } }, endWord(side, ok)));
  }
  const tsd = teFp.observed_tsd_bp != null ? `TSD: ${teFp.observed_tsd_bp < 0 ? `${number(-teFp.observed_tsd_bp)} bp del` : `${teFp.observed_tsd_bp} bp`}${teFp.tsd_seq ? ` (${teFp.tsd_seq})` : ""}` : "TSD: needs both ends";
  const e0 = teFp.expected_tsd?.[0], e1 = teFp.expected_tsd?.[1], exp = e1 ? ` · expected ${e0 === e1 ? e1 : `${e0}–${e1}`} bp${teFp.expected_motif ? ` ${teFp.expected_motif}` : ""}` : "";
  svg.append(s("text", { x: 270, y: 90, "text-anchor": "middle", class: "te-tsd-lbl" }, `${tsd}${exp}`));
  return svg;
}

function methCard(meth) {
  if (!meth) return null;
  const tag = meth.cgi_masked ? ["CGI-masked", "muted"] : meth.ok === true ? ["Concordant (5mC ✓)", "ok"] : meth.ok === false ? ["Discordant (5mC ✕)", "warn"] : ["Insufficient CpG", "muted"];
  const bar = (lbl, pct, cls) => h("div", { class: "meth-row" }, h("span", { class: "meth-lbl" }, lbl), h("span", { class: "meth-track", "aria-hidden": "true" }, pct != null ? h("i", { class: cls, style: { width: `${clamp(pct, 0, 100).toFixed(1)}%` } }) : null), h("span", { class: "meth-val" }, pct != null ? `${fixed(pct, 1)}%` : "n/a"));
  return block("Long-read 5mC methylation", { id: "meth-card", hint: [h("small", { class: `dtag ${tag[1]}` }, tag[0]), ` · ${number(meth.n_cpg ?? 0)} CpG · ${number(meth.n_span ?? 0)} spanning (${number(meth.n_duplex ?? 0)} duplex, ${number(meth.n_simplex_q20 ?? 0)} Q20+)`] },
    h("div", { class: "meth-bars", role: "img", "aria-label": `5mC methylation: host ${meth.host_pct ?? "n/a"}%, insert ${meth.ins_pct ?? "n/a"}%` },
      bar("Host flanks", meth.host_pct, "human"), bar("Inserted DNA", meth.ins_pct, "donor")));
}
function assemblyCard(transfer) {
  const asm = transfer.assembly;
  if (transfer.source !== "assembled" && !asm) return null;
  const cls = asm?.classification, seq = asm?.contig_seq || "", fasta = seq ? `>wallaby_${transfer.id}_${transfer.chr}_${transfer.start}\n${seq}` : "";
  return block("Ref-free assembled contig", { id: "assembly-card", hint: cls?.top_hit ? `MMseqs2: ${cls.top_hit}` : "Unclassified overhang contig", actions: fasta ? h("button", { class: "btn quiet", type: "button", onclick: () => copyText(fasta, "Contig FASTA copied") }, icon("copy"), "Copy FASTA") : null },
    facts([
      asm?.assembly_mode ? { label: "Assembly mode", value: String(asm.assembly_mode).replaceAll("_", " "), note: asm.merged ? "merged" : "flank stubs" } : null,
      asm?.contig_len ? { label: "Contig length", value: `${number(asm.contig_len)} bp` } : null,
      asm?.tsd_bp != null ? { label: "TSD / overhang", value: asm.tsd_bp < 0 ? `${number(-asm.tsd_bp)} bp del` : `${number(asm.tsd_bp)} bp` } : null,
      asm?.max_depth ? { label: "Depth / consensus", value: `${number(asm.max_depth)}×`, note: [asm.mean_agreement != null ? `${Math.round(asm.mean_agreement * 100)}% agreement` : "", asm.low_complexity ? "low complexity" : ""].filter(Boolean).join(" · ") } : null,
      cls?.top_hit ? { label: "Top match", value: cls.top_hit, note: `${cls.source ?? "mmseqs2"}${cls.pident != null ? ` · ${fixed(cls.pident, 1)}% id` : ""}` } : { label: "Classification", value: "Novel / unclassified" },
      cls?.evalue != null ? { label: "E-value / bits", value: Number(cls.evalue).toExponential(1), note: cls.bits != null ? `${number(cls.bits)} bits` : "" } : null,
    ]),
    seq ? h("pre", { class: "asm-seq" }, seq) : null);
}

function viewInsertion(route) {
  const transfer = BY_ID.get(Number(route.args[0]));
  if (!transfer) return notFound("There is no such insertion", `These results have no insertion with the locus ID ${route.args[0] ?? ""}.`, h("a", { href: listHref({}) }, "All putative insertions"), "insertions");
  const v = transfer.v, label = donorLabel(v.donor), shortLabel = donorShortLabel(v.donor, 40), root = h("div", { class: "stack" });
  const keeps = row => v.loci.some(locus => locus.sample === row.sample && locus.detail?.length);
  const sample = v.samples.includes(route.query.get("sample")) ? route.query.get("sample") : (v.rows.find(keeps) ?? v.rows[0])?.sample ?? v.samples[0] ?? "";
  const view = READ_VIEWS.some(([name]) => name === route.query.get("view")) ? route.query.get("view") : "", at = more => insertionHref(transfer, { sample: route.query.get("sample"), view, copies: route.query.get("copies"), weak: route.query.get("weak"), ...more });
  lastInsertion = transfer.id;
  const tag = statusTag(transfer), exTags = extraTags(transfer), sampleDepth = sample ? formatDepthX(sample) : "";
  root.append(stepper(transfer),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, MULTI ? kindDot(CONTIG.get(v.donor)?.kind) : null, hTip(shortLabel, () => donorHoverLines(v.donor)), " in ", v.genes.length ? [tipOn(h("a", { class: "h-tip", href: geneHref(v.genes[0], { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, v.genes[0]), () => geneHoverLines(v.genes[0])), ", "] : null, hTip(transfer.chr, () => chrHoverLines(transfer.chr)), watch.has(transfer) ? h("span", { class: "star", title: "On your watchlist" }, icon("star")) : null),
      h("p", { class: "sub" }, [donorCommonName(v.donor) !== shortLabel ? hTip(donorCommonName(v.donor), () => donorHoverLines(v.donor)) : null, `Putative insertion ${transfer.id}`, sample ? [tipOn(h("a", { class: "h-tip", href: sampleHref(sample) }, sample), () => sampleHoverLines(sample)), sampleDepth ? ` (${sampleDepth})` : ""] : null].filter(Boolean).flatMap((p, i) => (i ? [" · ", p] : [p])), HAS_SAMPLE_GROUPS && sample ? [" ", sampleGroupTag(BY_SAMPLE.get(sample))] : null, sample ? [" ", sampleModalityTag(sample), " ", sampleContextTag(sample)] : null, tag || exTags.length ? [" ", tag, ...exTags] : null)),
    verdict(transfer));
  if (META.note) root.append(notice("warn", h("p", null, META.note)));

  // the reads, first and largest
  const reads = readsOf(transfer, sample), several = v.rows.length > 1;
  const choice = several ? menu("Sample", v.rows.map(row => ({ text: `${row.sample}: ${plural(row.fragments, "fragment")}${keeps(row) ? "" : ", counts only"}`, href: at({ sample: row.sample }), current: row.sample === sample })), { key: "reads-sample" }) : null;
  root.append(readsBlock(reads, { view, at: name => at({ view: name }), href: at, copies: route.query.get("copies") === "1", weak: route.query.get("weak") ?? "", key: `${transfer.id} ${sample}`, title: several ? "The reads in" : ["The reads in ", hTip(sample, () => sampleHoverLines(sample)), sampleDepth ? ` (${sampleDepth})` : ""], choice, genes: transfer.gene_models ?? [] }));

  // the numbers, in the owner's words
  const { left, right } = joinsOf(transfer), joinAt = [left, right].filter(Boolean), sureText = v.sure != null ? `, ${v.sure === v.fragments ? "all" : number(v.sure)} fit only here` : "";
  root.append(block("Numbers", { id: "numbers" }, facts([
    { label: "Locus", value: hTip(region(transfer.chr, transfer.start, transfer.stop), () => chrHoverLines(transfer.chr)), note: `${number(transfer.stop - transfer.start + 1)} bp span` },
    { label: "Crossing pairs", term: "crossing", value: number(v.crossing), note: `${plural(v.fragments, "fragment")}${sureText}; ${plural(v.reads, "read")} on ${HOST()}` },
    { label: "Chimeric", term: "chimeric", value: number(v.chimeric), note: "split read through join" },
    { label: "Hybrid", term: "hybrid", value: number(v.hybrid), note: "one mate on each genome" },
    { label: "Host join", term: "join", value: joinAt.length ? joinAt.map(join => number(join.recipient)).join(" and ") : "not known", note: joinAt.length ? transfer.chr : "" },
    { label: "Donor join", value: joinAt.some(join => join.donor != null) ? joinAt.filter(join => join.donor != null).map(join => number(join.donor)).join(" and ") : "not known", note: v.orientation ? [v.orientation === "+" ? "forward (" : "reversed (", hTip(shortLabel, () => donorHoverLines(v.donor)), ")"] : "direction unknown" },
    ANNOTATED ? { label: "Gene", value: v.genes.length ? h("span", null, v.genes.slice(0, 3).flatMap((g, i) => [i ? ", " : "", tipOn(h("a", { href: geneHref(g, { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, g), () => geneHoverLines(g))]), v.genes.length > 3 ? ` +${number(v.genes.length - 3)} more` : null) : "none", note: v.genes.length ? WHERE[v.where] ?? v.where : spotText(transfer) } : null,
    SAMPLES.length > 1 ? { label: "Samples", value: `${number(v.nsamples)} / ${number(SAMPLES.length)}` } : null,
    transfer.outside_known_human_te ? { label: "Repeat context", value: "Outside human TEs", note: "No RepeatMasker TE within 500 bp" }
      : transfer.human_repeat ? { label: "Repeat context", value: `${transfer.human_repeat.inside ? "Inside" : `${number(transfer.human_repeat.distance)} bp from`} ${transfer.human_repeat.family}`, note: transfer.human_repeat.name } : null,
    transfer.source === "assembled" ? { label: "Source", value: "Ref-free assembled", note: transfer.assembly?.classification?.top_hit ? `MMseqs2/k-mer: ${transfer.assembly.classification.top_hit}` : "Unclassified contig" } : null,
    transfer.meth ? { label: "Long reads / 5mC", value: `${number(transfer.meth.n_span ?? 0)} span (${number(transfer.meth.n_duplex ?? 0)} duplex, ${number(transfer.meth.n_simplex_q20 ?? 0)} Q20+)`, note: transfer.meth.cgi_masked ? `CGI-masked · ${number(transfer.meth.n_cpg ?? 0)} CpG` : `5mC host ${transfer.meth.host_pct ?? "–"}% vs ins ${transfer.meth.ins_pct ?? "–"}% · ${number(transfer.meth.n_cpg ?? 0)} CpG${transfer.meth.ok === true ? " ✓" : transfer.meth.ok === false ? " (discordant)" : ""}` } : null,
    transfer.grade === "publication_proven" || transfer.hic?.cis_confirmed ? { label: "Orthogonal proof", value: transfer.grade === "publication_proven" ? "Publication-grade Proven" : "cis Hi-C confirmed", note: transfer.hic?.cis_confirmed ? `cis ${number(transfer.hic.cis_contacts)} vs trans ${number(transfer.hic.trans_contacts)} (${transfer.hic.ratio}×)` : "clonal PCR + Sanger" } : null,
  ])));
  const mCard = methCard(transfer.meth);
  if (mCard) root.append(mCard);
  const aCard = assemblyCard(transfer);
  if (aCard) root.append(aCard);

  const jmp = (href, txt, tip) => h("li", null, tipOn(h("a", { class: "pill", href }, txt), tip));
  root.append(h("div", { class: "goon" }, h("h2", null, "Jump to"), h("ul", null,
    jmp(sampleHref(sample), sample, () => [...sampleHoverLines(sample), "Click: open sample page"]),
    jmp(qualityHref(sample), "QC", `Quality control of ${sample}`),
    jmp(donorHref(v.donor, { at: v.point?.donor, site: transfer.id }), shortLabel, () => [...donorHoverLines(v.donor), v.point?.donor != null ? "Click: donor map at this join" : "Click: donor map, genes & sequence"]),
    v.genes.slice(0, 4).map(name => jmp(geneHref(name, { tier: MAIN?.includes(v.tier) ? "" : "all" }), name, () => geneHoverLines(name))),
    h("li", null, tipOn(h("button", { class: "pill", type: "button", onclick: () => copyText(igvLocus(transfer), "Copied for IGV") }, "Copy IGV"), `Copy ${igvLocus(transfer)} for IGV`)))));

  // everything else is here, closed
  const near = (BY_CHR.get(transfer.chr) ?? []).filter(other => other !== transfer && Math.abs(other.v.at - v.at) <= 50_000).sort((a, b) => a.v.tier - b.v.tier || Math.abs(a.v.at - v.at) - Math.abs(b.v.at - v.at));
  const teFp = transfer.te_fingerprint;
  const teFold = teFp ? fold("Mechanistic fingerprint (TSD & termini)", () => h("div", { class: "stack-s" },
    teFingerprintDiagram(teFp),
    facts([
      { label: "Family / class", value: `${teFp.family} (${teFp.class})` },
      { label: "Verdict", value: String(teFp.verdict || "").replaceAll("_", " ") },
      { label: "Element termini", value: teFp.terminal === "none" ? "not applicable (no TIR/LTR)" : teFp.termini_ok == null ? "unresolved" : teFp.termini_ok ? "at TIR/LTR end" : "internal break", note: teFp.terminal === "none" ? "" : `L: ${teFp.left_at_end == null ? "–" : teFp.left_at_end ? "end" : "internal"}, R: ${teFp.right_at_end == null ? "–" : teFp.right_at_end ? "end" : "internal"}` },
      { label: "TSD", value: teFp.observed_tsd_bp == null ? "needs both ends" : `${teFp.observed_tsd_bp < 0 ? `${number(-teFp.observed_tsd_bp)} bp del` : `${teFp.observed_tsd_bp} bp`}${teFp.tsd_seq ? ` (${teFp.tsd_seq})` : ""}`, note: teFp.expected_tsd?.[1] ? `expected ${teFp.expected_tsd[0] === teFp.expected_tsd[1] ? teFp.expected_tsd[1] : `${teFp.expected_tsd[0]}–${teFp.expected_tsd[1]}`} bp${teFp.expected_motif ? ` ${teFp.expected_motif}` : ""}` : "" },
      { label: "Vector / plasmid risk", value: teFp.vector_risk ? "Yes (engineered/backbone)" : "No" },
      teFp.notes?.length ? { label: "Notes", value: teFp.notes.join(" ") } : null,
    ])), { id: "te-fp", hint: String(teFp.verdict || "").replaceAll("_", " "), open: Boolean(teFp.termini_ok || teFp.observed_tsd_bp != null) }) : null;
  const bal = evidenceBalance(transfer);
  root.append(h("div", { class: "folds" },
    teFold,
    fold(`Why is it ${v.tier ? tierWord(v.tier) : "listed"}?`, () => whyInside(transfer), { id: "why", hint: `${number(bal.forCount)} for · ${number(bal.againstCount)} against · charts, table & rules`, open: Boolean(bal.tension && v.tier >= 1 && v.tier <= 2) }),
    fold("How this rank is made", () => rankInside(transfer), { id: "rank", hint: `${v.checks.passed} of ${v.checks.applicable} checks passed`, counted: true }),
    fold("The joins, base by base", () => h("div", { class: "stack-s" }, joinsTable(v.joins, transfer.chr, v.donor, transfer), several || reads.joins.length > v.joins.length ? h("div", null, h("h3", null, `As seen in ${sample}`), joinsTable(reads.joins.slice(0, 9), transfer.chr, v.donor, transfer), reads.joins.length > 9 ? h("p", { class: "note" }, `The 9 best supported of ${number(reads.joins.length)}.`) : null) : null), { id: "joins", hint: plural(v.joins.length, "join") }),
    several || SAMPLES.length > 1 ? fold("The samples that have it", () => samplesTable(transfer, name => at({ sample: name })), { id: "samples", hint: `${number(v.nsamples)} of ${number(SAMPLES.length)}`, open: several }) : null,
    ANNOTATED || transfer.gene_models?.length ? fold("The genes around it", () => genesInside(transfer), { id: "genes", hint: spotText(transfer) }) : null,
    CONTIGS.length ? fold(`Where on ${shortLabel}`, () => donorInside(transfer), { id: "donor", hint: v.joinText ? v.joinText.split(":").at(-1) : "" }) : null,
    v.donors.length > 1 ? fold("Other donors among its reads", () => h("ul", { class: "plain" }, v.donors.map(([name, fragments]) => h("li", null, tipOn(h("a", { href: donorHref(name) }, donorShortLabel(name, 36)), () => donorHoverLines(name)), `: ${plural(fragments, "fragment")}`))), { id: "donors-here", hint: plural(v.donors.length, "donor") }) : null,
    near.length ? fold("Other insertions nearby", () => nearbyInside(transfer, near), { id: "near", hint: `${number(near.length)} within 50 kb` }) : null));
  return finish(`${shortLabel} in ${v.name}, insertion ${transfer.id}`, root, "reads");
}
let lastInsertion = null; // the insertion that "Reads" in the top bar goes back to

// Non-insertion locus (reads fit multiple places)
function viewPlace(route) {
  const locus = BY_KEY.get(route.args[0]);
  if (!locus) return notFound("There is no such place", "", h("a", { href: placesHref({}) }, "All places that do not count"), "insertions");
  const transfer = BY_LOCUS_KEY.get(locus.key), root = h("div", { class: "stack" }), view = READ_VIEWS.some(([name]) => name === route.query.get("view")) ? route.query.get("view") : "";
  const reads = readsFrom([locus], { donor: transfer?.v.donor ?? donorOfLocus(locus) }), shortLabel = donorShortLabel(reads.donor, 40);
  root.append(h("div", { class: "stepper" }, h("a", { class: "back", href: placesHref({}) }, icon("left"), "All places that do not count")),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, hTip(shortLabel, () => donorHoverLines(reads.donor)), " reads at ", hTip(region(locus.chr, locus.start, locus.stop), () => chrHoverLines(locus.chr))),
      h("p", { class: "sub" }, "In ", tipOn(h("a", { class: "h-tip", href: sampleHref(locus.sample) }, locus.sample), () => sampleHoverLines(locus.sample)), locus.genes ? [", in ", geneListTips(geneNames(locus.genes), 4)] : locus.nearest ? [", near ", hTip(locus.nearest, () => geneHoverLines(locus.nearest, { link: false }))] : null)),
    transfer ? h("p", null, h("a", { href: insertionHref(transfer) }, `This place is part of insertion ${transfer.id}`)) : h("p", { class: "sentence" }, `Excluded: reads align to multiple ${HOST()} loci.`),
    readsBlock(reads, { view, at: name => address(`place/${encodeURIComponent(locus.key)}`, { view: name, copies: route.query.get("copies"), weak: route.query.get("weak") }), href: more => address(`place/${encodeURIComponent(locus.key)}`, { view, copies: route.query.get("copies"), weak: route.query.get("weak"), ...more }),
      copies: route.query.get("copies") === "1", weak: route.query.get("weak") ?? "", key: locus.key, title: ["The reads in ", hTip(locus.sample, () => sampleHoverLines(locus.sample))] }),
    block("The numbers", { id: "numbers" }, facts([
      { label: "Read pairs that cross", term: "crossing", value: number(locus.pairs), note: plural(locus.fragments, "distinct fragment") }, { label: "Fit only here", term: "sure", value: number(locus.unique) },
      { label: "Chimeric reads", term: "chimeric", value: number(locus.split) }, { label: "Hybrid pairs", term: "hybrid", value: number(locus.discordant) }, { label: "By chance", term: "chance", value: chanceWords(locus.log10_e) }])),
    h("div", { class: "folds" }, fold("The joins, base by base", () => joinsTable((locus.breakpoints ?? []).slice(0, 9), locus.chr, reads.donor), { id: "joins", hint: plural(locus.breakpoints?.length ?? 0, "join") })));
  return finish(`Place ${locus.chr}:${number(locus.start)}`, root, "insertions");
}
