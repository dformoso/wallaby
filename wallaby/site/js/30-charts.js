// 30-charts: charts of the whole run: where the insertions lie, which sample has which, the samples side by side.
// A chart is drawn into a host element at the width the host has, and again when the width changes.

const widthOf = host => Math.max(300, Math.floor(host.clientWidth || 600));

// Round positions between two ends, at most one per `gap` pixels
function ticks(from, to, pixels, gap = 110) {
  const rough = Math.max(1e-9, (to - from) / Math.max(1, Math.floor(pixels / gap)));
  const power = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 5, 10].map(times => times * power).find(each => each >= rough);
  const found = [];
  for (let tick = Math.ceil(from / step) * step; tick <= to; tick += step) found.push(tick);
  return found;
}
const median = list => { const sorted = [...list].sort((a, b) => a - b), mid = sorted.length >> 1; return sorted.length ? (sorted.length % 2 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2) : 0; };
// Indices of values far from the rest, by distance from the median in units of the median absolute deviation
function outliers(values, { log = false, floor = 0.15, limit = 4 } = {}) {
  const used = values.map(value => (finite(value) && (!log || value > 0) ? (log ? Math.log10(value) : value) : null));
  const known = used.filter(value => value != null);
  if (known.length < 6) return new Set();
  const centre = median(known), spread = Math.max(1.4826 * median(known.map(value => Math.abs(value - centre))), log ? floor : Math.abs(centre) * floor);
  return new Set(used.flatMap((value, at) => (value != null && Math.abs(value - centre) > limit * spread ? [at] : [])));
}

// A dot that is the mark of one insertion on a chart: its tier's colour, a ring of the page's colour around it so that neighbours stay apart
function dot(parent, x, y, tier, radius = 5) {
  return parent.appendChild(s("circle", { cx: x, cy: y, r: radius, fill: tierFill(tier), stroke: "var(--bg)", "stroke-width": 2 }));
}
function insertionTip(transfer) {
  const v = transfer.v, shortName = donorShortLabel(v.donor, 28), fullName = donorCommonName(v.donor);
  return [`${shortName} at ${v.locusText}`, fullName && fullName !== shortName ? short(fullName, 72) : "", `${tierInfo(v.tier).label}, ${plural(v.nsamples, "sample")}, ${plural(v.crossing, "read pair")}`, spotText(transfer)].filter(Boolean);
}

// ---------- Where the insertions lie ----------

let genomeMode = store.get("genome-mode", "band");
// The mark nearest the pointer, or the one that the arrow keys have come to, says what it is
const CANON_CHR = /^(?:chr)?(?:[1-9]|1\d|2[0-2]|X|Y|M|MT)$/i;
function attachMarks(svg, marks, { ring = 5, filter = null, tipFor = insertionTip, pullOf = m => m.pull ?? 0, ringOf = () => ring + 5, clickChr = Boolean(filter) } = {}) {
  let chosen = -1;
  const focus = svg.appendChild(s("circle", { class: "focusring", r: ring + 5, hidden: "" }));
  const chrOf = event => (clickChr ? event?.target?.getAttribute?.("data-chr") || "" : "");
  const show = (index, event) => {
    chosen = index;
    if (index < 0) {
      focus.setAttribute("hidden", "");
      const chr = event ? chrOf(event) : "";
      if (chr) { svg.style.cursor = "pointer"; showTip(event.clientX, event.clientY, [`${chr}`, "Click to filter insertions on this chromosome"]); return; }
      svg.style.cursor = "";
      hideTip();
      return;
    }
    const mark = marks[index];
    focus.removeAttribute("hidden");
    focus.setAttribute("cx", mark.x);
    focus.setAttribute("cy", mark.y);
    focus.setAttribute("r", ringOf(mark));
    svg.style.cursor = "pointer";
    if (event) showTip(event.clientX, event.clientY, tipFor(mark.transfer));
    else { const box = svg.getBoundingClientRect(); showTip(box.left + mark.x, box.top + mark.y + 12, tipFor(mark.transfer)); }
  };
  const near = event => {
    const box = svg.getBoundingClientRect();
    const px = event.clientX - box.left, py = event.clientY - box.top;
    let best = -1, away = 18;
    marks.forEach((mark, at) => {
      const gap = Math.hypot(mark.x - px, mark.y - py) - pullOf(mark);
      if (gap < away || (gap === away && best >= 0 && mark.transfer.v.rank < marks[best].transfer.v.rank)) { away = gap; best = at; }
    });
    return best;
  };
  svg.addEventListener("pointermove", event => show(near(event), event));
  svg.addEventListener("pointerleave", () => show(-1));
  svg.addEventListener("click", event => {
    const at = near(event);
    if (at >= 0) { goTo(insertionHref(marks[at].transfer)); return; }
    const chr = chrOf(event);
    if (chr) goTo(listHref({ ...(filter ?? {}), chr }));
  });
  const order = marks.map((mark, at) => at).sort((a, b) => marks[a].x - marks[b].x || marks[a].transfer.v.rank - marks[b].transfer.v.rank);
  svg.addEventListener("keydown", event => {
    const step = { ArrowRight: 1, ArrowLeft: -1 }[event.key];
    if (step && order.length) { const now = order.indexOf(chosen); show(order[clamp((now < 0 ? (step > 0 ? -1 : order.length) : now) + step, 0, order.length - 1)]); event.preventDefault(); }
    else if (event.key === "Enter" && chosen >= 0) goTo(insertionHref(marks[chosen].transfer));
    else if (event.key === "Escape") show(-1);
  });
  svg.addEventListener("focus", () => { if (chosen < 0 && order.length) show(order[0]); });
  svg.addEventListener("blur", () => show(-1));
}

function genomeStrip(host, transfers, mode = "band", { filter = null } = {}) {
  host.replaceChildren();
  if (!CHROM.size) { host.append(h("p", { class: "muted" }, "Chromosome lengths unavailable.")); return; }
  const placed = transfers.filter(transfer => CHROM.has(transfer.chr));
  const placedIds = new Set(placed.map(transfer => transfer.id));
  const activeSpots = (DOC?.hotspots ?? []).filter(spot => {
    if (!CHROM.has(spot.chr)) return false;
    const hit = (spot.transfers ?? []).map(id => BY_ID.get(id)).filter(t => t && placedIds.has(t.id));
    return hit.length >= 2 && new Set(hit.flatMap(t => t.v.samples)).size >= 2;
  });
  const off = transfers.length - placed.length;
  const width = widthOf(host), narrow = width < 560;
  const marks = [];
  let svg;
  const dense = placed.length > 250;
  const binTip = (chr, b) => {
    const mixed = b.chrs?.size > 1, lbl = mixed ? [...b.chrs].map(chromosomeLabel).join("/") : chr;
    const counts = [1, 2, 3, 4, 5, 0].filter(t => b.tiers[t]).map(t => `${b.tiers[t]} ${tierInfo(t).label.toLowerCase()}`).join(" · ");
    const topLine = b.top ? `Top: ${donorShortLabel(b.top.v.donor, 26)}${b.top.v.genes[0] ? ` in ${b.top.v.genes[0]}` : ""}` : "";
    return [`${lbl} · ${plural(b.count, "insertion")}`, ...(counts ? [counts] : []), ...(topLine ? [topLine] : []), mixed ? "Spans multiple chromosomes" : "Click to filter this chromosome"];
  };
  const makeBin = (x, y, w, h, chr, b) => {
    const ok = !(b.chrs?.size > 1) && chr;
    const r = s("rect", { class: "chr-hit dense-bin", x, y, width: w, height: h, rx: 1, fill: tierFill(b.bestTier % 9), "fill-opacity": 0.85, ...(ok ? { "data-chr": chr } : {}) });
    tipOn(r, () => binTip(chr, b));
    if (ok) r.addEventListener("click", () => goTo(listHref({ ...(filter ?? {}), chr })));
    return r;
  };
  const addIntoBin = (bins, bi, t) => {
    let b = bins.get(bi);
    if (!b) { b = { count: 0, bestTier: 9, chr: t.chr, chrs: new Set(), top: t, tiers: [0, 0, 0, 0, 0, 0] }; bins.set(bi, b); }
    b.count++;
    b.chrs.add(t.chr);
    b.chr = b.chrs.size === 1 ? t.chr : "";
    const tr = t.v.tier || 9;
    b.tiers[tr % 9] = (b.tiers[tr % 9] ?? 0) + 1;
    if (tr < b.bestTier) b.bestTier = tr;
    if (t.v.rank < b.top.v.rank) b.top = t;
  };
  if (mode === "tracks") {
    const canon = [...CHROM.keys()].filter(name => CANON_CHR.test(name));
    const names = dense && CHROM.size > 28 && canon.length ? canon : [...CHROM.keys()].filter(name => CHROM.get(name).length > 1e6 || placed.some(transfer => transfer.chr === name));
    const row = 21, label = 36, longest = top(names.map(name => CHROM.get(name).length)), scale = (width - label - 10) / longest, height = names.length * row + 10;
    svg = s("svg", { class: "chart", width, height, viewBox: `0 0 ${width} ${height}`, tabindex: "0", role: "group", "aria-label": ariaOf(placed, off) });
    names.forEach((name, at) => {
      const y = 6 + at * row, base = y + 16, chromosome = CHROM.get(name);
      const axis = s("rect", { x: label, y: base, width: Math.max(1, chromosome.length * scale), height: 4, rx: 2, fill: "var(--line-2)", class: "chr-hit", "data-chr": name });
      const lbl = s("text", { x: label - 8, y: base - 1, "text-anchor": "end", class: "num chr-hit", "data-chr": name }, chromosomeLabel(name));
      if (dense) {
        for (const el of [axis, lbl]) { tipOn(el, () => [name, "Click to filter insertions on this chromosome"]); el.addEventListener("click", () => goTo(listHref({ ...(filter ?? {}), chr: name }))); }
      }
      svg.append(lbl, axis);
    });
    const shownSpots = dense ? [...activeSpots].sort((a, b) => (b.transfers?.length ?? 0) - (a.transfers?.length ?? 0)).slice(0, 12) : activeSpots;
    for (const spot of shownSpots) {
      const at = names.indexOf(spot.chr);
      if (at < 0) continue;
      const base = 6 + at * row + 16, cx = label + (spot.start + spot.stop) / 2 * scale, w = Math.max(4, (spot.stop - spot.start) * scale);
      svg.append(s("rect", { class: "hotspot-band", x: cx - w / 2, y: base - 9, width: w, height: 14, rx: 3, fill: "var(--warn)", "fill-opacity": dense ? 0.14 : 0.18, "pointer-events": "none" }));
    }
    if (dense) {
      const binW = 3, byChr = new Map();
      for (const transfer of placed) {
        const at = names.indexOf(transfer.chr);
        if (at < 0) continue;
        let bins = byChr.get(transfer.chr);
        if (!bins) { bins = new Map(); byChr.set(transfer.chr, bins); }
        const bi = Math.max(0, Math.floor(transfer.v.at * scale / binW));
        addIntoBin(bins, bi, transfer);
      }
      let maxRowBin = 1;
      for (const bins of byChr.values()) for (const b of bins.values()) if (b.count > maxRowBin) maxRowBin = b.count;
      const denom = Math.log1p(maxRowBin);
      for (const [name, bins] of byChr) {
        const base = 6 + names.indexOf(name) * row + 16;
        for (const [bi, b] of bins) {
          const h = Math.max(3, Math.round(14 * Math.log1p(b.count) / denom));
          svg.append(makeBin(label + bi * binW, base - h, binW - 0.5, h, name, b));
        }
      }
    } else {
      for (const transfer of [...placed].sort((a, b) => b.v.tier - a.v.tier)) {
        const at = names.indexOf(transfer.chr), x = label + transfer.v.at * scale, base = 6 + at * row + 16, lift = 4 + 2.0 * Math.min(transfer.v.nsamples, 5);
        svg.append(s("line", { x1: x, x2: x, y1: base, y2: base - lift, stroke: tierFill(transfer.v.tier), "stroke-width": 1.5 }));
        dot(svg, x, base - lift, transfer.v.tier, 3.6);
        marks.push({ transfer, x, y: base - lift });
      }
    }
  } else {
    const left = 8, right = 8, height = narrow ? 124 : 138, base = height - 30, scale = (width - left - right) / GENOME, room = base - 28;
    svg = s("svg", { class: "chart", width, height, viewBox: `0 0 ${width} ${height}`, tabindex: "0", role: "group", "aria-label": ariaOf(placed, off) });
    for (const [name, chromosome] of CHROM) {
      const x = left + chromosome.offset * scale, wide = chromosome.length * scale;
      const axis = s("rect", { x: x + 0.5, y: base, width: Math.max(1, wide - 1), height: 8, rx: 2, fill: chromosome.index % 2 ? "var(--line-2)" : "var(--quiet)", class: "chr-hit", "data-chr": name });
      if (dense) { tipOn(axis, () => [name, "Click to filter insertions on this chromosome"]); axis.addEventListener("click", () => goTo(listHref({ ...(filter ?? {}), chr: name }))); }
      svg.append(axis);
      if (wide >= 13) {
        const lbl = s("text", { x: x + wide / 2, y: base + 24, "text-anchor": "middle", class: "num chr-hit", "data-chr": name }, chromosomeLabel(name));
        if (dense) { tipOn(lbl, () => [name, "Click to filter insertions on this chromosome"]); lbl.addEventListener("click", () => goTo(listHref({ ...(filter ?? {}), chr: name }))); }
        svg.append(lbl);
      }
    }
    const shownSpots = dense ? [...activeSpots].sort((a, b) => (b.transfers?.length ?? 0) - (a.transfers?.length ?? 0)).slice(0, 12) : activeSpots;
    for (const spot of shownSpots) {
      const offset = CHROM.get(spot.chr).offset, cx = left + (offset + (spot.start + spot.stop) / 2) * scale, w = Math.max(4, (spot.stop - spot.start) * scale);
      svg.append(s("rect", { class: "hotspot-band", x: cx - w / 2, y: base - room - 8, width: w, height: room + 16, rx: 2, fill: "var(--warn)", "fill-opacity": dense ? 0.14 : 0.16, "pointer-events": "none" }));
    }
    if (dense) {
      const binW = 3, nBins = Math.max(40, Math.floor((width - left - right) / binW)), bins = new Map();
      for (const transfer of placed) {
        const bi = clamp(Math.floor((CHROM.get(transfer.chr).offset + transfer.v.at) * scale / binW), 0, nBins - 1);
        addIntoBin(bins, bi, transfer);
      }
      const maxBin = Math.max(1, top([...bins.values()].map(b => b.count)));
      const denom = Math.log1p(maxBin);
      const peakMarks = [];
      for (const [bi, b] of bins) {
        const h = Math.max(4, Math.round(room * Math.log1p(b.count) / denom));
        const x = left + bi * binW;
        svg.append(makeBin(x, base - h, binW - 0.5, h, b.chr, b));
        peakMarks.push({ transfer: b.top, x: x + binW / 2, y: base - h });
      }
      svg.append(s("text", { x: left, y: 12, class: "num", fill: "var(--ink-3)" }, `${plural(placed.length, "insertion")} · peak ${number(maxBin)}/bin (log)`));
      const taken = [];
      for (const mark of [...peakMarks].sort((a, b) => a.transfer.v.rank - b.transfer.v.rank)) {
        const name = mark.transfer.v.genes[0];
        if (!name || taken.length >= (narrow ? 4 : 7)) continue;
        const half = name.length * 3.4 + 4, x = clamp(mark.x, left + half, width - right - half);
        if (taken.some(each => Math.abs(each.x - x) < each.half + half + 4 && Math.abs(each.y - mark.y) < 16)) continue;
        taken.push({ x, y: mark.y, half });
        svg.append(s("text", { x, y: Math.max(22, mark.y - 6), "text-anchor": "middle", class: "strong halo" }, name));
      }
    } else {
      for (const transfer of [...placed].sort((a, b) => b.v.tier - a.v.tier || a.v.nsamples - b.v.nsamples)) {
        const x = left + (CHROM.get(transfer.chr).offset + transfer.v.at) * scale, lift = Math.min(room, 16 + 13 * Math.min(transfer.v.nsamples - 1, 4));
        svg.append(s("line", { x1: x, x2: x, y1: base, y2: base - lift, stroke: tierFill(transfer.v.tier), "stroke-width": 1.5 }));
        dot(svg, x, base - lift, transfer.v.tier);
        marks.push({ transfer, x, y: base - lift });
      }
      // names above the strongest marks, as many as fit without touching
      const taken = [];
      for (const mark of [...marks].sort((a, b) => a.transfer.v.rank - b.transfer.v.rank)) {
        const name = mark.transfer.v.genes[0];
        if (!name || taken.length >= (narrow ? 4 : 9)) continue;
        const half = name.length * 3.4 + 4, x = clamp(mark.x, left + half, width - right - half);
        if (taken.some(each => Math.abs(each.x - x) < each.half + half + 4 && Math.abs(each.y - mark.y) < 16)) continue;
        taken.push({ x, y: mark.y, half });
        svg.append(s("text", { x, y: mark.y - 12, "text-anchor": "middle", class: "strong halo" }, name));
      }
    }
  }
  host.append(svg);
  if (!dense) attachMarks(svg, marks, { filter });
  if (off) host.append(h("p", { class: "note" }, tipQ(`${plural(off, "insertion")} off map`, "On reference contigs not drawn here; see Table view.")));
}
const ariaOf = (placed, off) => `${plural(placed.length, "insertion")} on chromosomes${off ? `, ${off} off map` : ""}. Color: evidence tier; height: samples; shaded: 50 kb hotspots. Click a chromosome to filter; arrow keys step, Enter opens.`;

function genomeChart(transfers, filter = null) {
  const modes = [["band", "Single row"], ["tracks", "Per chr"]];
  const holder = chart("genome", "Where they lie", {
    legend: levelLegend(h("span", null, "height = samples"), h("span", null, h("i", { class: "sw hotspot-sw" }), "50 kb hotspot")),
    draw: host => genomeStrip(host, transfers, genomeMode, { filter }),
    table: () => ({
      head: ["Place", "Donor", "Gene", "Evidence", "Samples", "Read pairs"],
      rows: [...transfers].sort((a, b) => a.v.position - b.v.position).map(transfer => [h("a", { href: insertionHref(transfer) }, transfer.v.locusText), donorShortLabel(transfer.v.donor, 28), transfer.v.genes[0] ?? "–", tierInfo(transfer.v.tier).label, transfer.v.nsamples, transfer.v.crossing]),
    }),
    actions: (() => {
      let box = null;
      const make = () => seg("Chromosome layout", modes, genomeMode, key => { genomeMode = key; store.set("genome-mode", key); const next = make(); box.replaceWith(next); box = next; holder.redraw(); });
      return box = make();
    })(),
  });
  return holder;
}

// ---------- Which sample has which insertion ----------

// rows and columns are lists of anything; `cell(row, col)` gives {tier, ...} or null.
// `row` and `col`: {items, label(item), href(item), size} ; `tip(row, col, cell)` gives the tooltip
function matrixChart(host, { rows, cols, cell, rowLabel, colLabel, rowHref, colHref, tip, cellHref, size = 16, hideColLabels = false, fit = false, ariaLabel }) {
  host.replaceChildren();
  const longest = labels => top(labels.map(text => Math.min(text.length, 22)));
  const left = clamp(longest(rows.map(rowLabel)) * 6.4 + 16, 80, 190), headRoom = hideColLabels ? 8 : clamp(longest(cols.map(colLabel)) * 5.9 + 20, 40, 150);
  const rightPad = hideColLabels ? 8 : Math.max(16, Math.round(headRoom * 0.45));
  if (fit) size = clamp(Math.floor((widthOf(host) - left - rightPad - 4) / Math.max(1, cols.length)) - 3, 10, 24);
  const step = size + 3, maxR = Math.max(1, Math.floor((32000 - headRoom - 8) / step)), shownRows = rows.slice(0, maxR);
  const width = left + cols.length * step + rightPad, height = headRoom + shownRows.length * step + 8;
  const holder = h("div", { class: "matrixwrap" });
  const svg = s("svg", { class: "chart", width, height, viewBox: `0 0 ${width} ${height}`, role: "group", tabindex: "0", style: { width: `${width}px`, maxWidth: "none" }, "aria-label": ariaLabel });
  const defs = svg.appendChild(s("defs"));
  defs.append(s("pattern", { id: "empty-cell", x: left, y: headRoom, width: step, height: step, patternUnits: "userSpaceOnUse" }, s("circle", { cx: step / 2 - 1.5, cy: step / 2 - 1.5, r: 1.2, fill: "var(--line-2)" })));
  svg.append(s("rect", { x: left, y: headRoom, width: cols.length * step, height: shownRows.length * step, fill: "url(#empty-cell)" }));
  const band = svg.appendChild(s("rect", { fill: "var(--tint-2)", opacity: 0.8, hidden: "" })), band2 = svg.appendChild(s("rect", { fill: "var(--tint-2)", opacity: 0.8, hidden: "" }));
  shownRows.forEach((row, at) => {
    const label = rowLabel(row), clipped = label.length > 22 ? `${label.slice(0, 21)}…` : label;
    const text = s("text", { x: left - 8, y: headRoom + at * step + size - 3, "text-anchor": "end", class: "num" }, clipped);
    svg.append(rowHref ? s("a", { href: rowHref(row) }, text) : text);
  });
  if (!hideColLabels) {
    cols.forEach((col, at) => {
      const label = colLabel(col), clipped = label.length > 20 ? `${label.slice(0, 19)}…` : label;
      const x = left + at * step + size / 2;
      const text = s("text", { x, y: headRoom - 6, transform: `rotate(-55 ${x} ${headRoom - 6})`, "text-anchor": "start", class: "num", style: { fill: "var(--ink-2)" } }, clipped);
      svg.append(colHref ? s("a", { href: colHref(col) }, text) : text);
    });
  }
  const filled = [];
  shownRows.forEach((row, r) => cols.forEach((col, c) => {
    const value = cell(row, col);
    if (!value) return;
    const x = left + c * step, y = headRoom + r * step;
    filled.push({ r, c, value });
    svg.append(s("rect", { x, y, width: size, height: size, rx: 4, fill: tierFill(value.tier), stroke: value.weak ? "var(--ink-3)" : "none", "stroke-dasharray": value.weak ? "2 2" : "none" }));
  }));
  const ring = svg.appendChild(s("rect", { class: "focusring", rx: 5, hidden: "" }));
  let at = null;
  const mark = (r, c, event) => {
    at = r == null ? null : { r, c };
    if (r == null) { ring.setAttribute("hidden", ""); band.setAttribute("hidden", ""); band2.setAttribute("hidden", ""); svg.style.cursor = ""; hideTip(); return; }
    band.removeAttribute("hidden"); band2.removeAttribute("hidden");
    Object.entries({ x: left, y: headRoom + r * step - 1.5, width: cols.length * step, height: step }).forEach(([k, v]) => band.setAttribute(k, v));
    Object.entries({ x: left + c * step - 1.5, y: headRoom, width: step, height: shownRows.length * step }).forEach(([k, v]) => band2.setAttribute(k, v));
    const value = cell(shownRows[r], cols[c]);
    ring.removeAttribute("hidden");
    Object.entries({ x: left + c * step - 1, y: headRoom + r * step - 1, width: size + 2, height: size + 2 }).forEach(([k, v]) => ring.setAttribute(k, v));
    svg.style.cursor = value ? "pointer" : "";
    const content = tip(shownRows[r], cols[c], value);
    if (event) showTip(event.clientX, event.clientY, content);
    else { const box = svg.getBoundingClientRect(); showTip(box.left + left + c * step, box.top + headRoom + r * step + step, content); }
  };
  const locate = event => {
    const box = svg.getBoundingClientRect(), c = Math.floor((event.clientX - box.left - left) / step), r = Math.floor((event.clientY - box.top - headRoom) / step);
    return r >= 0 && r < shownRows.length && c >= 0 && c < cols.length ? [r, c] : [null, null];
  };
  svg.addEventListener("pointermove", event => mark(...locate(event), event));
  svg.addEventListener("pointerleave", () => mark(null));
  svg.addEventListener("click", event => { const [r, c] = locate(event); if (r != null) { const value = cell(shownRows[r], cols[c]); if (value && cellHref) goTo(cellHref(shownRows[r], cols[c], value)); } });
  svg.addEventListener("keydown", event => {
    const move = { ArrowRight: [0, 1], ArrowLeft: [0, -1], ArrowDown: [1, 0], ArrowUp: [-1, 0] }[event.key];
    if (move) { const now = at ?? { r: 0, c: -1 }; mark(clamp(now.r + move[0], 0, shownRows.length - 1), clamp(now.c + move[1], 0, cols.length - 1)); event.preventDefault(); }
    else if (event.key === "Enter" && at) { const value = cell(shownRows[at.r], cols[at.c]); if (value && cellHref) goTo(cellHref(shownRows[at.r], cols[at.c], value)); }
    else if (event.key === "Escape") mark(null);
  });
  svg.addEventListener("focus", () => { if (!at && filled.length) mark(filled[0].r, filled[0].c); });
  svg.addEventListener("blur", () => mark(null));
  holder.append(svg);
  host.append(holder);
  if (shownRows.length < rows.length) host.append(h("p", { class: "note" }, `Showing ${number(shownRows.length)} of ${number(rows.length)} rows.`));
  if (width > widthOf(host)) host.append(h("p", { class: "note" }, "Scroll →"));
}

// ---------- The samples side by side: reads and how much of them reach the donor ----------

function qcStrip(host, samples) {
  host.replaceChildren();
  const width = widthOf(host), left = 2, right = 2, count = samples.length, panelHeight = 80, gap = 26;
  const height = 2 * panelHeight + gap + 28;
  const svg = s("svg", { class: "chart", width, height, viewBox: `0 0 ${width} ${height}`, role: "img",
    "aria-label": `Read pairs sequenced and donor read share for ${plural(count, "sample")}. See Table view for numbers.` });
  const column = (width - left - right) / Math.max(1, count), barWidth = clamp(column * 0.68, 3, 22);
  const reads = samples.map(sample => sample.sequenced), shares = samples.map(sample => sample.viral_fraction);
  const oddReads = outliers(reads, { log: true, floor: 0.2 }), oddShares = outliers(shares, { log: true, floor: 0.35 });
  let maxR = 1, minS = Infinity, maxS = -Infinity;
  for (const v of reads) if (finite(v) && v > maxR) maxR = v;
  for (const v of shares) if (finite(v) && v > 0) { if (v < minS) minS = v; if (v > maxS) maxS = v; }
  const lowS = minS < Infinity ? Math.log10(minS / 2) : 0, spanS = minS < Infinity ? Math.max(1e-6, Math.log10(maxS) - lowS) : 1;
  const panels = [
    { title: "Sequenced pairs", values: reads, odd: oddReads, y: 24, format: value => `${fixed(value / 1e6, 0)} M`, scale: value => value / maxR },
    { title: "Donor read share (log₁₀)", tip: "Share of sequenced pairs matching a donor; each step up is 10×.", values: shares, odd: oddShares, y: 24 + panelHeight + gap, format: fractionText,
      scale: value => (value > 0 && minS < Infinity ? (Math.log10(value) - lowS) / spanS : 0) },
  ];
  for (const panel of panels) {
    const titleEl = s("text", { x: left, y: panel.y - 8, class: "strong" }, panel.title);
    if (panel.tip) tipOn(titleEl, panel.tip);
    svg.append(titleEl, s("line", { class: "axis", x1: left, x2: width - right, y1: panel.y + panelHeight, y2: panel.y + panelHeight }));
    samples.forEach((sample, at) => {
      const value = panel.values[at], x = left + at * column + (column - barWidth) / 2;
      const link = s("a", { href: qualityHref(sample.name) });
      const tall = finite(value) ? Math.max(2, panel.scale(value) * (panelHeight - 20)) : 0;
      if (tall) link.append(s("rect", { x, y: panel.y + panelHeight - tall, width: barWidth, height: tall, rx: Math.min(3, barWidth / 3), fill: panel.odd.has(at) ? "var(--warn)" : "var(--ink-3)" }));
      link.append(s("rect", { x: left + at * column, y: panel.y, width: column, height: panelHeight, fill: "transparent" }));
      tipOn(link, () => [sample.name, sampleDonorFacts(sample), `${plural(sample.sequenced ?? 0, "pair")} sequenced`, `${fractionText(sample.viral_fraction)} reach a donor (${plural(sample.donor_pairs ?? 0, "pair")})`, panel.odd.has(at) ? "unlike most samples" : ""].filter(Boolean));
      svg.append(link);
      if (panel.odd.has(at) && tall) svg.append(s("text", { x: clamp(x + barWidth / 2, 40, width - 40), y: panel.y + panelHeight - tall - 6, "text-anchor": "middle", class: "strong halo" }, sample.name.length > 14 ? `${sample.name.slice(0, 13)}…` : sample.name));
    });
  }
  host.append(svg);
}
function qcTable(samples) {
  return {
    head: ["Sample", "Read pairs", "Pairs that reach a donor", "Their share"],
    rows: samples.map(sample => [h("a", { href: qualityHref(sample.name) }, sample.name), sample.sequenced ?? "", sample.donor_pairs ?? "", fractionText(sample.viral_fraction)]),
  };
}
