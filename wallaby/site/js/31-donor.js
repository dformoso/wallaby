// 31-donor: charts along a genome: the donor with its genes, joins and depth, and the genes round one insertion.

// A letter in a circle: solid for what was found in full, a ring when only half of it was, dashed when not at all
function badge(svg, x, y, letter, kind = "solid") {
  const solid = kind === "solid";
  svg.append(s("circle", solid ? { cx: x, cy: y, r: 11, fill: "var(--ink)" }
    : { cx: x, cy: y, r: 10, fill: "var(--bg)", stroke: "var(--ink)", "stroke-width": 2, "stroke-dasharray": kind === "none" ? "3 2.5" : "none" }));
  svg.append(s("text", { x, y: y + 4.5, "text-anchor": "middle", class: "strong", style: solid ? { fill: "var(--bg)", fontWeight: 700 } : null }, letter));
}

// ---------- The donor genome: its genes, the joins found on it, and how deep the reads lie ----------

// o: {junctions: [{pos, tier, flank, orientation}], split: "none"|"flank"|"orientation", depth: {bin, mean}, pins: [{pos, flank, towards, label}],
//     stretch: {kind, from, to, boxes?: [[from, to]]}, lanes, aria, contig: the donor sequence to draw (the first when not said), arrows: strands on the genes, sequence: draw it as a clickable map}
function donorTrack(host, o = {}) {
  host.replaceChildren();
  const contig = o.contig ?? CONTIGS[0], length = contig?.length != null ? contig.length : DONOR.length, label = contig?.label ?? DONOR.name;
  if (!length) { host.append(h("p.muted", "Donor length unavailable.")); return; }
  const dMax = o.depth?.mean?.length ? `${compact(o.depthMax ?? (top(o.depth.mean) || 1))}×` : "";
  const width = widthOf(host), left = o.junctions || o.depth ? Math.max(42, Math.ceil(dMax.length * 7.5 + 12)) : o.pins ? 34 : 10, right = o.pins ? 34 : 12, plot = width - left - right;
  const x = base => left + (base - 0.5) / length * plot;
  const svg = s("svg", { class: "chart", width, role: "img", "aria-label": o.aria ?? `${label} (${plural(length, "base")}) with genes. See Table view for rows.` });
  const behind = svg.appendChild(s("g")), over = svg.appendChild(s("g")), pinLines = [];
  let y = 6, shadeTop = null;

  if (o.junctions) { // a histogram of where the joins lie along the donor, each insertion in the colour of its tier
    const split = o.split ?? "none", two = split !== "none";
    const side = join => (split === "flank" ? (join.flank === "R" ? 1 : 0) : split === "orientation" ? (join.orientation === "-" ? 1 : 0) : 0);
    const bins = clamp(Math.round(plot / 9), 24, 120), size = Math.ceil(length / bins), bw = plot / bins;
    const counts = [0, 1].map(() => Array.from({ length: bins }, () => [0, 0, 0, 0, 0, 0]));
    for (const join of o.junctions) counts[side(join)][clamp(Math.floor((join.pos - 1) / size), 0, bins - 1)][clamp(join.tier ?? 0, 0, 5)]++;
    const peak = Math.max(1, top(counts.flatMap(rows => rows.map(cell => sum(cell, value => value)))));
    if (!two) y += 18; // room for the name above the bars
    const half = two ? 58 : 82, mid = y + half + (two ? 2 : 0), scale = half / peak;
    const names = split === "flank" ? ["left ends", "right ends"] : ["forward", "reversed"];
    for (const group of two ? [0, 1] : [0]) {
      const direction = group === 0 ? -1 : 1;
      counts[group].forEach((cell, at) => {
        let used = 0;
        for (const tier of [1, 2, 3, 4, 5, 0]) {
          const count = cell[tier];
          if (!count) continue;
          const tall = Math.max(2, count * scale - 1);
          svg.append(s("rect", { x: left + at * bw + 0.75, y: direction < 0 ? mid - used - tall : mid + used + 1, width: Math.max(2, bw - 1.5), height: tall, rx: 1.5, fill: tierFill(tier) }));
          used += count * scale;
        }
      });
      if (two) svg.append(s("text", { x: left + 2, y: direction < 0 ? y + 11 : mid + half - 2 }, names[group]));
    }
    svg.append(s("line", { class: "axis", x1: left, x2: width - right, y1: mid, y2: mid }), two ? "" : s("text", { x: left + 2, y: y - 8 }, `joins / ${distance(size)} bin`));
    for (const value of unique([0, peak])) {
      if (!two || value) {
        svg.append(s("text", { x: left - 6, y: mid - value * scale + 4, "text-anchor": "end", class: "num" }, String(value)));
        if (two) svg.append(s("text", { x: left - 6, y: mid + value * scale + 4, "text-anchor": "end", class: "num" }, String(value)));
      }
    }
    // a pointer area for each bin, so that one can read what lies in it
    for (let at = 0; at < bins; at++) {
      const total = [0, 1].map(group => sum(counts[group][at], value => value));
      if (!total[0] && !total[1]) continue;
      const area = s("rect", { x: left + at * bw, y: y, width: bw, height: two ? 2 * half + 2 : half, fill: "transparent" });
      tipOn(area, () => [`${label} bases ${number(at * size + 1)}–${number(Math.min(length, (at + 1) * size))}`,
        ...[0, 1].flatMap(group => (total[group] ? [`${two ? `${names[group]}: ` : ""}${plural(total[group], "join")}${[1, 2, 3, 4, 5].map(tier => (counts[group][at][tier] ? ` · ${counts[group][at][tier]} ${sTierWord(tier)}` : "")).join("")}`] : []))]);
      over.append(area);
    }
    y = mid + (two ? half : 0) + 14;
  }

  if (o.pins?.length) { // the joins of one insertion or one sample, as pins with a letter on them
    const top0 = y;
    shadeTop = top0;
    let last = -99, row = 0;
    for (const pin of [...o.pins].sort((a, b) => a.pos - b.pos)) {
      const px = x(pin.pos), near = Math.abs(px - last) < 40;
      row = near ? row + 1 : 0;
      last = px;
      const cy = top0 + 14 + row * 26;
      const ln = s("line", { x1: px, x2: px, y1: cy, y2: top0 + 70 + 60, stroke: "var(--ink)", "stroke-width": 1.5, "stroke-dasharray": pin.certain === false ? "3 3" : "none", opacity: 0.8 });
      pinLines.push(ln); over.append(ln);
      badge(over, px, cy, pin.flank ?? "", pin.certain === false ? "ring" : "solid");
      const dir = pin.towards == null ? 0 : pin.towards ? 1 : -1;
      if (dir) over.append(s("path", { d: `M${px + dir * 16} ${cy - 5}L${px + dir * 24} ${cy}L${px + dir * 16} ${cy + 5}Z`, fill: "var(--ink)" }));
      let labelSide = dir > 0 ? -1 : 1;
      const text = pin.label ?? number(pin.pos), estW = text.length * 7 + 22;
      if (labelSide > 0 && px + estW > width - right) labelSide = -1;
      else if (labelSide < 0 && px - estW < left) labelSide = 1;
      over.append(s("text", { x: px + labelSide * 18, y: cy + 4.5, "text-anchor": labelSide > 0 ? "start" : "end", class: "strong halo num" }, text));
    }
    y = top0 + 14 + 26 * row + 24;
  }

  if (o.depth?.mean?.length) {
    const tall = 56, mean = o.depth.mean, bin = o.depth.bin ?? 50, peak = o.depthMax ?? (top(mean) || 1);
    const points = mean.map((value, at) => `${x(at * bin + bin / 2)} ${y + tall - clamp(value / peak, 0, 1) * (tall - 4)}`);
    const line = points.join("L");
    svg.append(s("path", { d: `M${x(bin / 2)} ${y + tall}L${line}L${x(Math.min(length, (mean.length - 0.5) * bin))} ${y + tall}Z`, fill: "var(--donor)", "fill-opacity": 0.18 }),
      s("path", { d: `M${line}`, fill: "none", stroke: "var(--donor)", "stroke-width": 1.75, "stroke-linejoin": "round" }),
      s("line", { class: "axis", x1: left, x2: width - right, y1: y + tall, y2: y + tall }),
      s("text", { x: left - 6, y: y + 10, "text-anchor": "end", class: "num" }, dMax), s("text", { x: left - 6, y: y + tall + 3, "text-anchor": "end", class: "num" }, "0"));
    svg.append(s("text", { x: left + 2, y: y + 10 }, o.depthLabel ?? "depth"));
    const dCursor = s("line", { class: "depth-cursor", x1: left, x2: left, y1: y, y2: y + tall, hidden: "" });
    const dHit = s("rect", { class: "depth-hit", x: left, y, width: Math.max(1, plot), height: tall, fill: "transparent" });
    dHit.addEventListener("pointermove", event => {
      const box = svg.getBoundingClientRect();
      const px = clamp((event.clientX - box.left) * (width / Math.max(1, box.width)), left, width - right);
      const bi = clamp(Math.floor((px - left) / Math.max(1, plot) * mean.length), 0, mean.length - 1);
      dCursor.removeAttribute("hidden");
      dCursor.setAttribute("x1", px);
      dCursor.setAttribute("x2", px);
      const mid = bi * bin + Math.round(bin / 2);
      const feat = featureText(mid, contig);
      showTip(event.clientX, event.clientY, [
        `${donorShortLabel(contig?.name ?? "", 28)} bases ${number(bi * bin + 1)}–${number(Math.min(length, (bi + 1) * bin))}`,
        `Mean depth: ${fixed(mean[bi], 1)}×`,
        feat || "",
        o.onPick ? "Click for sequence" : "",
      ].filter(Boolean));
    });
    dHit.addEventListener("pointerleave", () => { dCursor.setAttribute("hidden", ""); hideTip(); });
    over.append(dCursor, dHit);
    y += tall + 10;
  }

  // genes, on as many lines as they need
  const geneTop = y;
  shadeTop ??= geneTop - 2;
  const taken = [], limit = o.lanes ?? 3;
  let hidden = 0;
  // each gene is drawn from its pieces; one that runs across the end of a circular sequence is two drawings, one at each end
  const drawn = [];
  for (const gene of contig?.genes ?? DONOR.genes ?? []) {
    const pieces = gene.pieces ?? (gene.parts?.length > 1 ? gene.parts : [[gene.start, gene.end]]);
    if (!pieces.length) continue; // a gene with no usable stretch is left out
    if (gene.wraps) pieces.forEach((piece, at) => drawn.push({ gene, pieces: [piece], extra: at > 0 }));
    else drawn.push({ gene, pieces, extra: false });
  }
  for (const { gene, pieces, extra } of drawn.sort((a, b) => a.pieces[0][0] - b.pieces[0][0] || b.pieces.at(-1)[1] - a.pieces.at(-1)[1])) {
    const first = pieces[0][0], last = pieces.at(-1)[1], text = extra ? `${gene.name} …` : gene.name;
    const x0 = x(first), x1 = x(last + 1), span = Math.max(3, x1 - x0), label = text.length * 7.2 + (o.arrows && gene.strand ? 24 : 10);
    const wide = pieces.reduce((best, each) => (each[1] - each[0] > best[1] - best[0] ? each : best));
    const centre = (x(wide[0]) + x(wide[1] + 1)) / 2, pIn = (pieces.length === 1 && span >= label) || (x(wide[1] + 1) - x(wide[0])) >= label;
    const pR = !pIn && x1 + label <= width, pL = !pIn && !pR && x0 - label >= left;
    let lane = taken.findIndex(end => end + 4 <= (pL ? x0 - label : x0));
    if (lane < 0) lane = taken.length;
    if (lane >= limit) { hidden++; continue; }
    taken[lane] = pR ? x0 + span + label : x0 + span;
    const top1 = geneTop + lane * 22, isLtr = gene.kind === "LTR", isIs = gene.kind === "IS", isPhage = gene.kind === "phage";
    const style = isLtr ? { fill: "var(--donor-soft)", stroke: "var(--donor)", "stroke-width": 1 } : isIs ? { fill: "color-mix(in srgb, var(--k-bact) 22%, var(--bg))", stroke: "var(--k-bact)", "stroke-width": 1 } : isPhage ? { fill: "color-mix(in srgb, var(--k-virus) 22%, var(--bg))", stroke: "var(--k-virus)", "stroke-width": 1 } : { fill: "var(--quiet)" };
    const part = (a, b) => svg.append(s("rect", { x: x(a), y: top1, width: Math.max(2, x(b + 1) - x(a)), height: 18, rx: 4, ...style }));
    if (pieces.length > 1) svg.append(s("line", { x1: x(pieces[0][1] + 1), x2: x(pieces.at(-1)[0]), y1: top1 + 9, y2: top1 + 9, stroke: "var(--ink-3)", "stroke-width": 1.2 }));
    pieces.forEach(([a, b]) => part(a, b));
    if (o.arrows && gene.strand && span > 16) { // the strand: a small arrowhead at the end that the gene reads towards
      const plus = gene.strand !== "-", tip = plus ? x1 - 1 : x0 + 1, dir = plus ? -1 : 1;
      svg.append(s("path", { d: `M${tip} ${top1 + 9}L${tip + dir * 7} ${top1 + 3}L${tip + dir * 7} ${top1 + 15}Z`, fill: "var(--ink-2)", opacity: 0.8 }));
    }
    if (pIn) svg.append(s("text", { x: centre, y: top1 + 13, "text-anchor": "middle", class: "strong" }, text));
    else if (pR) svg.append(s("text", { x: x1 + 4, y: top1 + 13 }, text));
    else if (pL) svg.append(s("text", { x: x0 - 4, y: top1 + 13, "text-anchor": "end" }, text));
    const area = s("rect", { x: x0, y: top1, width: span, height: 18, fill: "transparent" });
    tipOn(area, () => [gene.name, `${isLtr ? "long terminal repeat" : isIs ? "IS / transposon cassette" : isPhage ? "phage / prophage" : "gene"}, bases ${number(gene.start)}–${number(gene.end)}${gene.wraps ? ", wraps end→1" : ""}${gene.spliced ? `, in ${gene.parts.length} parts` : ""}`]);
    over.append(area);
  }
  y = geneTop + Math.max(1, taken.length) * 22 + 6;
  svg.append(s("line", { class: "axis", x1: left, x2: width - right, y1: y, y2: y }));
  for (const tick of ticks(0, length, plot, 90)) {
    svg.append(s("line", { class: "axis", x1: x(tick || 1), x2: x(tick || 1), y1: y, y2: y + 4 }), s("text", { x: x(tick || 1), y: y + 17, "text-anchor": tick ? "middle" : "start", class: "num" }, tick ? number(tick) : "1"));
  }
  if (hidden) svg.append(s("text", { x: left, y: y + 36 }, `+${hidden} more`));
  if (contig?.circular && o.circular !== false) { // the two ends are one place: say so, and draw the ends as a join
    for (const [px, sign] of [[left, -1], [width - right, 1]]) svg.append(s("path", { d: `M${px} ${y - 14}q${sign * 10} 0 ${sign * 10} 10`, fill: "none", stroke: "var(--ink-3)", "stroke-width": 1.5, "stroke-dasharray": "3 2" }));
    svg.append(s("text", { x: width - right, y: y + (hidden ? 36 : 34), "text-anchor": "end" }, `circular · ${number(length)} → 1`));
  }
  const bottom = y + (hidden || contig?.circular ? 44 : 24);

  // the stretch of donor that an insertion holds, behind everything
  if (o.stretch) {
    const { kind, from, to } = o.stretch, boxes = o.stretch.boxes ?? (kind === "wrap" ? [[from, length], [1, to]] : [[from, to]]);
    for (const [a, b] of boxes) {
      behind.append(s("rect", { x: x(a), y: shadeTop - 4, width: Math.max(3, x(b + 1) - x(a)), height: y - shadeTop + 6, fill: "var(--donor)", "fill-opacity": kind === "rough" ? 0.07 : 0.15,
        stroke: kind === "rough" ? "var(--donor)" : "none", "stroke-dasharray": "4 3", "stroke-opacity": 0.6 }));
    }
  }
  for (const ln of pinLines) ln.setAttribute("y2", y);
  svg.setAttribute("height", bottom);
  svg.setAttribute("viewBox", `0 0 ${width} ${bottom}`);
  if (o.onPick) { // a click on the map names a base of the sequence
    svg.style.cursor = "pointer";
    svg.addEventListener("click", event => {
      const box = svg.getBoundingClientRect(), px = (event.clientX - box.left) * (width / box.width);
      if (px >= left && px <= width - right) o.onPick(clamp(Math.round((px - left) / plot * length + 0.5), 1, length));
    });
  }
  host.append(svg);
}
function donorTable(junctions) {
  return {
    head: ["Donor base", "Feature", "End", "Strand", "Fragments", "Evidence", "Insertion"],
    rows: [...junctions].sort((a, b) => a.pos - b.pos).map(join => [number(join.pos), featureText(join.pos, join.contig).replace(/^in /, "") || "–", join.flank === "L" ? "left" : join.flank === "R" ? "right" : "–", join.orientation === "+" ? "forward" : join.orientation === "-" ? "reversed" : "–", join.fragments ?? "–", V4_SCHEMA && BY_ID.has(join.transfer) ? evTag(BY_ID.get(join.transfer).v) : sTierWord(join.tier), BY_ID.has(join.transfer) ? h("a", { href: insertionHref(BY_ID.get(join.transfer)) }, String(join.transfer)) : ""]),
  };
}

// ---------- The genes round one insertion ----------

function drawGeneModel(parent, model, x, y, { low = -Infinity, high = Infinity, stroke = 1.5, first = 14, step = 26, pad = 8, exonCls = "" } = {}) {
  const inside = base => clamp(base, low, high), x0 = x(inside(model.start)), x1 = x(inside(model.end));
  parent.append(s("line", { x1: x0, x2: x1, y1: y, y2: y, stroke: "var(--ink-3)", "stroke-width": stroke }));
  const arrow = model.strand === "-" ? -1 : model.strand === "+" ? 1 : 0;
  if (arrow) {
    let path = "";
    for (let at2 = x0 + first; at2 < x1 - pad; at2 += step) path += `M${at2 - arrow * 3} ${y - 3.5}L${at2 + arrow * 2} ${y}L${at2 - arrow * 3} ${y + 3.5}`;
    if (path) parent.append(s("path", { d: path, fill: "none", stroke: "var(--ink-3)", "stroke-width": 1.3 }));
  }
  const ex = exonCls ? { class: exonCls } : {};
  for (const [a, b] of model.exons ?? []) {
    if (b < low || a > high) continue;
    parent.append(s("rect", { ...ex, x: x(inside(a)), y: y - 7, width: Math.max(2, x(inside(b)) - x(inside(a))), height: 14, rx: 2, fill: "var(--ink-2)" }));
  }
  if (!model.exons?.length) parent.append(s("rect", { ...ex, x: x0, y: y - 4, width: Math.max(2, x1 - x0), height: 8, rx: 2, fill: "var(--ink-3)" }));
  return { x0, x1, arrow };
}

function geneStrip(host, transfer, zoomed = false) {
  host.replaceChildren();
  const models = transfer.gene_models ?? [], at = transfer.v.at;
  const width = widthOf(host), left = 12, right = 12, plot = width - left - right;
  let low = at - 5000, high = at + 5000;
  if (!zoomed && models.length) {
    low = Math.min(transfer.start, ...models.map(each => each.start));
    high = Math.max(transfer.stop, ...models.map(each => each.end));
  } else if (zoomed) { low = at - 3000; high = at + 3000; }
  const pad = Math.max(0.04 * (high - low), 200);
  low = Math.max(1, Math.floor(low - pad));
  high = Math.ceil(high + pad);
  const x = base => left + (base - low) / (high - low) * plot, inside = base => clamp(base, low, high);
  const lanes = Math.max(1, models.length), top0 = 40, laneHeight = 38, baseline = top0 + lanes * laneHeight + 6, height = baseline + 44;
  const svg = chartSvg(width, height, { role: "img",
    "aria-label": models.length ? `Genes at ${transfer.v.locusText}: ${models.map(each => each.name).join(", ")}.` : `No gene drawn at ${transfer.v.locusText}.` });
  if (!transfer.v.point) {
    svg.append(s("rect", { x: x(transfer.start), y: top0 - 12, width: Math.max(4, x(transfer.stop) - x(transfer.start)), height: baseline - top0 + 12, fill: "var(--donor)", "fill-opacity": 0.1, stroke: "var(--donor)", "stroke-dasharray": "4 3", "stroke-opacity": 0.6 }));
  }
  const px = x(at);
  svg.append(s("line", { x1: px, x2: px, y1: top0 - 14, y2: baseline, stroke: "var(--ink)", "stroke-width": 2 }));
  models.forEach((model, lane) => {
    const y = top0 + lane * laneHeight + 22, startsIn = model.start >= low, endsIn = model.end <= high;
    const link = s("a", { class: "gene-link", href: geneHref(model.name, { tier: MAIN?.includes(transfer.v.tier) ? "" : "all" }) });
    link.append(s("rect", { x: x(inside(model.start)), y: y - 24, width: Math.max(24, x(inside(model.end)) - x(inside(model.start))), height: 34, fill: "transparent" }));
    const { x0, arrow } = drawGeneModel(link, model, x, y, { low, high });
    const label = `${model.name} ${arrow < 0 ? "←" : arrow > 0 ? "→" : ""}${!startsIn || !endsIn ? " …" : ""}`;
    link.append(s("text", { x: clamp(x0, left, Math.max(left, width - right - label.length * 6.4)), y: y - 14, class: "strong halo" }, label));
    tipOn(link, () => geneHoverLines(model.name));
    svg.append(link);
  });
  dot(svg, px, top0 - 16, transfer.v.tier, 6);
  const words = `${transfer.v.point ? "" : "~"}${transfer.v.locusText}`, est = words.length * 7.4 + 14;
  const anchor = px + est <= width - 4 ? "start" : px - est >= 4 ? "end" : "middle";
  const tx = anchor === "start" ? px + 12 : anchor === "end" ? px - 12 : clamp(px, est / 2 + 4, Math.max(est / 2 + 4, width - est / 2 - 4));
  svg.append(s("text", { x: tx, y: top0 - 14, "text-anchor": anchor, class: "strong halo" }, words));
  svg.append(s("line", { class: "axis", x1: left, x2: width - right, y1: baseline, y2: baseline }));
  for (const tick of ticks(low, high, plot, 120)) {
    const tx = x(tick);
    svg.append(s("line", { class: "axis", x1: tx, x2: tx, y1: baseline, y2: baseline + 4 }), s("text", { x: clamp(tx, left + 22, width - right - 22), y: baseline + 18, "text-anchor": "middle", class: "num" }, number(tick)));
  }
  svg.append(s("text", { x: left, y: baseline + 38 }, `${transfer.chr} · ${distance(high - low)}`));
  host.append(svg);
}

// ---------- Lollipop plot of all insertions inside one human gene ----------

function geneLollipop(host, sym, transfers) {
  host.replaceChildren();
  if (!transfers.length) return;
  const up = sym.toUpperCase();
  const entry = GENE_MODELS_BY_NAME.get(up) ?? (() => {
    for (const t of transfers) {
      const m = (t.gene_models ?? []).find(each => String(each.name ?? "").toUpperCase() === up);
      if (m) return { chr: t.chr, model: m };
    }
    return null;
  })();
  const model = entry?.model ?? null;
  const chr = entry?.chr ?? transfers[0].chr;
  let low = Math.min(...transfers.map(t => Math.min(t.start, t.v.at)));
  let high = Math.max(...transfers.map(t => Math.max(t.stop, t.v.at)));
  if (model) {
    low = Math.min(low, model.start);
    high = Math.max(high, model.end);
  }
  const pad = Math.max(200, Math.round((high - low) * 0.05));
  low = Math.max(1, low - pad);
  high = high + pad;

  const width = widthOf(host), left = 16, right = 16, plot = Math.max(80, width - left - right);
  const height = 158, baseY = 104;
  const x = pos => left + (pos - low) / Math.max(1, high - low) * plot;
  const svg = chartSvg(width, height, { class: "chart gene-lollipop", tabindex: "0", role: "group", "aria-label": `${plural(transfers.length, "insertion")} along ${sym} on ${chr}. Arrow keys step between marks, Enter opens one.` });

  // Gene backbone + strand + exons
  if (model) drawGeneModel(svg, model, x, baseY, { stroke: 2, first: 18, step: 28, pad: 10, exonCls: "lp-exon" });
  else svg.append(s("line", { x1: left, x2: width - right, y1: baseY, y2: baseY, stroke: "var(--line-2)", "stroke-width": 4 }));

  // Lollipop stems & dots (draw weaker tiers first so Tier 1–2 sit on top)
  const maxS = Math.max(1, top(transfers.map(t => t.v.nsamples)));
  const marks = [];
  for (const transfer of [...transfers].sort((a, b) => b.v.tier - a.v.tier || a.v.nsamples - b.v.nsamples)) {
    const px = x(transfer.v.at);
    const stem = 18 + Math.round(clamp((transfer.v.nsamples - 1) / Math.max(1, maxS - 1), 0, 1) * 46);
    const cy = baseY - stem;
    svg.append(s("line", { x1: px, x2: px, y1: baseY - 2, y2: cy, stroke: tierFill(transfer.v.tier), "stroke-width": 1.6 }));
    dot(svg, px, cy, transfer.v.tier, 5);
    marks.push({ transfer, x: px, y: cy });
  }
  // Labels above top non-overlapping peaks
  const taken = [];
  for (const mark of [...marks].sort((a, b) => a.transfer.v.tier - b.transfer.v.tier || b.transfer.v.nsamples - a.transfer.v.nsamples || a.transfer.v.rank - b.transfer.v.rank)) {
    if (taken.length >= 6) break;
    const text = donorShortLabel(mark.transfer.v.donor, 16);
    const half = text.length * 3.4 + 4, lx = clamp(mark.x, left + half, width - right - half);
    if (taken.some(each => Math.abs(each.x - lx) < each.half + half + 6 && Math.abs(each.y - mark.y) < 15)) continue;
    taken.push({ x: lx, y: mark.y, half });
    svg.append(s("text", { x: lx, y: mark.y - 10, "text-anchor": "middle", class: "strong halo" }, text));
  }

  // Ruler & caption
  svg.append(s("line", { class: "axis", x1: left, x2: width - right, y1: baseY + 14, y2: baseY + 14 }));
  for (const tick of ticks(low, high, plot, 120)) {
    const tx = x(tick);
    svg.append(s("line", { class: "axis", x1: tx, x2: tx, y1: baseY + 14, y2: baseY + 18 }),
      s("text", { x: clamp(tx, left + 22, width - right - 22), y: baseY + 31, "text-anchor": "middle", class: "num" }, number(tick)));
  }
  svg.append(s("text", { x: left, y: height - 2 }, `${chr} · ${distance(high - low)}${model?.strand && model.strand !== "." ? ` · ${model.strand === "-" ? "−" : "+"} strand` : ""}`));
  host.append(svg);
  attachMarks(svg, marks);
}
