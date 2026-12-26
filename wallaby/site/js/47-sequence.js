// 47-sequence: the bases of a donor sequence, in a viewer that draws only the lines in view, so that a genome of 170,000 bases scrolls as lightly
// as one of 3,000.

const COMPLEMENT = { A: "T", T: "A", C: "G", G: "C", U: "A", R: "Y", Y: "R", K: "M", M: "K", B: "V", V: "B", D: "H", H: "D", S: "S", W: "W", N: "N",
  a: "t", t: "a", c: "g", g: "c", u: "a", r: "y", y: "r", k: "m", m: "k", b: "v", v: "b", d: "h", h: "d", s: "s", w: "w", n: "n" };
function reverseComplement(text) {
  const out = new Array(text.length);
  for (let from = 0, to = text.length - 1; to >= 0; from++, to--) out[from] = COMPLEMENT[text[to]] ?? text[to];
  return out.join("");
}
const fastaOf = (name, label, text) => `>${name} ${label}\n${text.replace(/(.{70})/g, "$1\n").replace(/\n$/, "")}\n`;
function gcPercent(seq) {
  let gc = 0, total = 0;
  for (let i = 0; i < seq.length; i++) {
    const ch = seq[i].toUpperCase();
    if (ch === "G" || ch === "C") { gc++; total++; }
    else if (ch === "A" || ch === "T" || ch === "U") total++;
  }
  return total ? gc / total * 100 : null;
}
function findMotifHits(sequence, motif, maxHits = 500, circular = false) {
  const clean = String(motif ?? "").toUpperCase().replace(/[^ACGTU]/g, "").replaceAll("U", "T");
  if (clean.length < 3) return [];
  const hay = String(sequence ?? "").toUpperCase().replaceAll("U", "T");
  const src = circular && hay.length >= clean.length ? hay + hay.slice(0, clean.length - 1) : hay;
  const rc = reverseComplement(clean);
  const hits = [];
  const scan = (needle, strand) => {
    let idx = src.indexOf(needle);
    while (idx >= 0 && idx < hay.length && hits.length < maxHits) {
      hits.push({ pos: idx + 1, end: idx + needle.length, strand });
      idx = src.indexOf(needle, idx + 1);
    }
  };
  scan(clean, "+");
  if (rc !== clean) scan(rc, "-");
  return hits.sort((a, b) => a.pos - b.pos || (a.strand === "+" ? -1 : 1));
}

// ---------- The block with the tools and the viewer ----------

const GENE_LANE = 15, TEXT_LINE = 22;
const seqMemory = new Map(); // where each sequence was left, so that a redraw while a run goes on does not lose the place
function sequenceBlock(contig, o, ready) {
  const box = block("The sequence", { id: "sequence" });
  if (!contig.sequence) {
    box.append(h("p", { class: "note" }, `The bases of ${contig.label} are not in these results. The FASTA file that the run was given has them.`));
    return box;
  }
  const sequence = contig.sequence, length = sequence.length, wholeGc = gcPercent(sequence);
  const lanes = assignLanes(contig.genes), laneCount = Math.max(1, ...[...lanes.values()].map(lane => lane + 1)), lineH = TEXT_LINE + (contig.genes.length ? laneCount * GENE_LANE + 4 : 4);
  const state = { per: 80, region: null, mark: o.at ?? null, anchor: null, rc: Boolean(o.rc), colour: true };
  let motifHits = [], motifIdx = -1;
  const bySite = new Map();
  for (const join of o.junctions) bySite.set(join.pos, [...(bySite.get(join.pos) ?? []), join]);

  const status = h("p", { class: "seqstatus", role: "status" });
  const preview = h("div", { class: "seqpreview", hidden: true });
  const view = h("div", { class: "seqview", tabindex: "0", role: "region", "aria-label": `The ${plural(length, "base")} of ${contig.label}. Scroll to read; the buttons above copy a region or all of it.` });
  const spacer = h("div", { class: "seqspacer" }), ruler = h("div", { class: "seqruler", "aria-hidden": "true" });
  view.append(ruler, spacer);
  const lines = new Map(); // line number: element, for the lines in view
  let per = 80, total = 1;

  const colEdge = column => column + Math.floor(column / 10); // the width of the bases before this one, in characters: groups of ten with a gap between
  function lineHtml(index) {
    const first = index * per + 1, last = Math.min(length, first + per - 1), region = state.region, flags = [];
    let html = "";
    for (let p = first; p <= last; p++) {
      if ((p - first) % 10 === 0) html += `<span class="g" data-p="${p}">`;
      const letter = sequence[p - 1], safe = /^[A-Za-z]$/.test(letter) ? letter.toUpperCase() : "x";
      const joins = bySite.get(p);
      let cls = safe + (region && p >= region[0] && p <= region[1] ? " sel" : "") + (state.mark === p ? " mark" : "");
      if (joins) { const best = Math.min(...joins.map(join => join.tier || 9)) % 9; html += `<a class="${cls} j j${best}" href="${insertionHref({ id: joins[0].transfer })}" title="${joins.slice(0, 6).map(join => `insertion ${join.transfer}, ${tierWord(join.tier)}, ${join.flank === "L" ? "left" : "right"} end`).join("; ")}${joins.length > 6 ? ` and ${joins.length - 6} more` : ""}">${letter}</a>`; }
      else html += `<i class="${cls}">${safe === "X" ? "·" : letter}</i>`;
      if ((p - first) % 10 === 9 || p === last) html += "</span>";
    }
    let bars = "";
    for (const gene of contig.genes) {
      const pieces = gene.pieces ?? [[gene.start, gene.end]];
      const lane = lanes.get(gene) ?? 0, top = TEXT_LINE + lane * GENE_LANE;
      if (gene.spliced && !gene.wraps) {
        for (let k = 1; k < pieces.length; k++) {
          const a = Math.max(first, pieces[k - 1][1] + 1), b = Math.min(last, pieces[k][0] - 1);
          if (b >= a) bars += `<span class="fintron" style="left:${SEQ_GUTTER + colEdge(a - first)}ch;width:${colEdge(b - first) - colEdge(a - first) + 1}ch;top:${top + 6}px"></span>`;
        }
      }
      for (const [start, end] of pieces) {
        const a = Math.max(first, start), b = Math.min(last, end);
        if (b < a) continue;
        const begins = start >= first;
        const label = begins || a === first ? `${gene.name}${gene.strand === "-" ? " ◂" : gene.strand === "+" ? " ▸" : ""}` : "";
        bars += `<span class="fbar${gene.kind === "LTR" ? " ltr" : ""}" title="${escapeHtml(gene.name)}, bases ${number(gene.start)}–${number(gene.end)}${gene.strand ? `, ${gene.strand} strand` : ""}" style="left:${SEQ_GUTTER + colEdge(a - first)}ch;width:${colEdge(b - first) - colEdge(a - first) + 1}ch;top:${top}px"><b>${escapeHtml(label)}</b></span>`;
      }
    }
    const wrapNote = contig.circular && last === length ? `<span class="seqwrap" style="left:${SEQ_GUTTER + colEdge(last - first) + 2}ch"><b>↻ continues at base 1</b></span>` : "";
    return `<span class="gut" aria-hidden="true">${number(first)}</span><span class="bases" style="left:${SEQ_GUTTER}ch">${html}</span>${bars}${wrapNote}`;
  }
  const lineNode = index => {
    const node = h("div", { class: "seqline", style: { top: `${index * lineH}px`, height: `${lineH}px` } });
    node.innerHTML = lineHtml(index);
    return node;
  };
  function paint() {
    const top0 = view.scrollTop - (view.querySelector(".seqruler")?.offsetHeight ?? 0), height = view.clientHeight || 400;
    const first = clamp(Math.floor(top0 / lineH) - 3, 0, total - 1), last = clamp(Math.ceil((top0 + height) / lineH) + 3, 0, total - 1);
    for (const [index, node] of lines) if (index < first || index > last) { node.remove(); lines.delete(index); }
    for (let index = first; index <= last; index++) if (!lines.has(index)) { const node = lineNode(index); lines.set(index, node); spacer.append(node); }
    const shownFrom = clamp(Math.floor(Math.max(0, top0) / lineH), 0, total - 1) * per + 1, shownTo = Math.min(length, shownFrom + Math.floor(height / lineH) * per - 1);
    const here = contig.genes.filter(gene => (gene.pieces ?? [[gene.start, gene.end]]).some(([a, b]) => b >= shownFrom && a <= shownTo)).map(gene => gene.name);
    const mark = state.mark != null ? ` · base ${number(state.mark)}${bySite.get(state.mark) ? `, where insertion ${bySite.get(state.mark)[0].transfer} joins` : ""}${featureText(state.mark, contig) ? `, ${featureText(state.mark, contig)}` : ""}` : "";
    const regGc = state.region ? gcPercent(sequence.slice(state.region[0] - 1, state.region[1])) : null;
    const region = state.region ? ` · region ${number(state.region[0])}–${number(state.region[1])} (${plural(state.region[1] - state.region[0] + 1, "base")}${regGc != null ? `, ${fixed(regGc, 1)}% GC` : ""})` : "";
    seqMemory.set(contig.name, { scrollTop: view.scrollTop, region: state.region, mark: state.mark });
    say(status, `Bases ${number(shownFrom)}–${number(shownTo)} of ${number(length)}${wholeGc != null ? ` · ${fixed(wholeGc, 1)}% GC` : ""}${here.length ? ` · in view: ${here.slice(0, 8).join(", ")}${here.length > 8 ? ` and ${here.length - 8} more` : ""}` : ""}${mark}${region}`);
  }
  const redraw = () => { for (const node of lines.values()) node.remove(); lines.clear(); paint(); };
  function layout() {
    const width = view.clientWidth || 600, charWidth = measureChar(view) || 8.2;
    const fit = Math.floor((width - 24) / charWidth) - SEQ_GUTTER - 2; // characters left for the bases
    per = clamp(Math.floor((fit + 1) / 11) * 10, 20, 100);
    total = Math.ceil(length / per);
    spacer.style.height = `${total * lineH}px`;
    ruler.replaceChildren(h("span", { class: "gut" }, "base"), ...Array.from({ length: per / 10 }, (_, group) => h("span", { class: "tick", style: { left: `${SEQ_GUTTER + colEdge(group * 10 + 9)}ch` } }, h("b", null, String((group + 1) * 10)))));
    if (state.per !== per) { const keep = Math.floor(view.scrollTop / lineH) * state.per; state.per = per; view.scrollTop = Math.floor(keep / per) * lineH; }
    redraw();
  }

  // going to a base, a gene or a join; the region and the copies
  const jump = (base, { region, keepRegion } = {}) => {
    base = clamp(Math.round(base), 1, length);
    state.mark = base;
    if (region) state.region = region; else if (!keepRegion) state.region = state.region;
    view.scrollTop = Math.max(0, Math.floor((base - 1) / per) * lineH - Math.max(0, view.clientHeight / 2 - lineH));
    redraw();
    view.scrollIntoView({ block: "nearest", behavior: "instant" });
    syncInputs();
  };
  const setRegion = (from, to) => {
    const a = clamp(Math.round(Math.min(from, to)), 1, length), b = clamp(Math.round(Math.max(from, to)), 1, length);
    state.region = [a, b];
    redraw();
    syncInputs();
  };
  const regionText = () => { if (!state.region) return ""; const piece = sequence.slice(state.region[0] - 1, state.region[1]); return state.rc ? reverseComplement(piece) : piece; };
  const syncInputs = () => {
    from.value = state.region ? state.region[0] : "";
    to.value = state.region ? state.region[1] : "";
    dlRegionBtn.disabled = !state.region;
    preview.hidden = !(state.rc && state.region);
    if (!preview.hidden) { const text = regionText(); preview.replaceChildren(h("b", null, `Reverse complement of ${number(state.region[0])}–${number(state.region[1])}`), h("code", null, text.length > 4000 ? `${text.slice(0, 4000)}…` : text)); }
  };
  const goInput = h("input", { class: "small", type: "number", min: 1, max: length, placeholder: "Base", "aria-label": "Go to a base", style: { width: "110px" },
    onkeydown: event => { if (event.key === "Enter") { jump(Number(goInput.value)); event.preventDefault(); } } });
  const from = h("input", { class: "small", type: "number", min: 1, max: length, placeholder: "From", "aria-label": "Region from base", style: { width: "96px" }, onchange: () => { if (from.value && to.value) setRegion(Number(from.value), Number(to.value)); } });
  const to = h("input", { class: "small", type: "number", min: 1, max: length, placeholder: "To", "aria-label": "Region to base", style: { width: "96px" }, onchange: () => { if (from.value && to.value) setRegion(Number(from.value), Number(to.value)); } });
  const pick = (label, options, onChange) => { const control = h("select", { "aria-label": label, onchange: event => onChange(event.target.value) }, options.map(([value, words]) => h("option", { value }, words))); return control; };
  const geneSelect = contig.genes.length ? pick("Go to a gene and select it", [["", "A gene…"], ...[...contig.genes].sort((a, b) => a.start - b.start || b.end - a.end).map((gene, at) => [String(at), `${gene.name} (${number(gene.start)}–${number(gene.end)})`])], value => {
    if (value === "") return;
    const gene = [...contig.genes].sort((a, b) => a.start - b.start || b.end - a.end)[Number(value)];
    state.mark = gene.start;
    setRegion(gene.start, gene.end);
    jump(gene.start);
    geneSelect.value = "";
  }) : null;
  const joinSelect = o.junctions.length ? pick("Go to a join found on this sequence", [["", "A join…"], ...[...o.junctions].sort((a, b) => a.tier - b.tier || a.pos - b.pos).slice(0, 300).map((join, at) => [String(at), `base ${number(join.pos)}: insertion ${join.transfer}, ${tierWord(join.tier)}`])], value => {
    if (value === "") return;
    jump([...o.junctions].sort((a, b) => a.tier - b.tier || a.pos - b.pos)[Number(value)].pos);
    joinSelect.value = "";
  }) : null;
  const copy = (text, what) => copyText(text, `Copied ${what}`);
  const motifStatus = h("span", { class: "small muted" }, "");
  const goHit = delta => {
    if (!motifHits.length) return;
    motifIdx = (motifIdx + delta + motifHits.length) % motifHits.length;
    const hit = motifHits[motifIdx];
    if (hit.end > length) { state.region = null; state.mark = hit.pos; redraw(); syncInputs(); }
    else setRegion(hit.pos, hit.end);
    jump(hit.pos);
    say(motifStatus, `Hit ${number(motifIdx + 1)} of ${number(motifHits.length)} (${hit.strand} strand, base ${number(hit.pos)})`);
  };
  const runMotif = () => {
    motifHits = findMotifHits(sequence, motifInput.value, 500, Boolean(contig.circular));
    motifIdx = -1;
    if (!motifInput.value.trim()) { say(motifStatus, ""); return; }
    if (motifInput.value.replace(/[^ACGTUacgtu]/g, "").length < 3) { say(motifStatus, "Enter ≥3 bases (A/C/G/T)"); return; }
    if (!motifHits.length) { say(motifStatus, "0 hits"); return; }
    const fwd = motifHits.filter(h_ => h_.strand === "+").length, rev = motifHits.length - fwd;
    say(motifStatus, `${number(motifHits.length)}${motifHits.length >= 500 ? "+" : ""} hits (${fwd} +, ${rev} −)`);
  };
  const motifInput = h("input", { class: "small", type: "search", placeholder: "DNA motif (≥3 bp, e.g. ATGC)", "aria-label": "Find a DNA motif on either strand", style: { width: "210px" },
    oninput: runMotif, onkeydown: event => { if (event.key === "Enter") { runMotif(); if (motifHits.length) goHit(1); event.preventDefault(); } } });
  const dlRegionBtn = h("button", { class: "btn quiet", type: "button", disabled: !state.region, onclick: () => { if (state.region) download(`${contig.name.replace(/[^\w.-]+/g, "_")}_${state.region[0]}-${state.region[1]}${state.rc ? "_rc" : ""}.fasta`, fastaOf(`${contig.name}:${state.region[0]}-${state.region[1]}${state.rc ? ":rc" : ""}`, contig.label, regionText()), "text/plain"); } }, "Download the region");
  const tools = h("div", { class: "seqtools" },
    h("div", { class: "line" }, h("span", { class: "label" }, "Go to"), goInput, h("button", { class: "btn", type: "button", onclick: () => jump(Number(goInput.value) || 1) }, "Go"), geneSelect, joinSelect),
    h("div", { class: "line" }, h("span", { class: "label" }, "Find"), motifInput,
      h("button", { class: "btn quiet", type: "button", onclick: () => goHit(-1) }, "Prev"),
      h("button", { class: "btn quiet", type: "button", onclick: () => goHit(1) }, "Next"), motifStatus),
    h("div", { class: "line" }, h("span", { class: "label" }, "Region"), from, "–", to,
      h("button", { class: "btn", type: "button", onclick: () => { if (state.region) copy(regionText(), `${plural(state.region[1] - state.region[0] + 1, "base")}${state.rc ? " (reverse complement)" : ""}`); else toast("Choose a region first: shift-click two bases, or fill in From and To."); } }, icon("copy"), "Copy region"),
      h("label", { class: "check" }, h("input", { type: "checkbox", checked: state.rc, onchange: event => { state.rc = event.target.checked; syncInputs(); } }), "reverse complement"),
      h("button", { class: "btn quiet", type: "button", onclick: () => { state.region = null; redraw(); syncInputs(); } }, "Clear")),
    h("div", { class: "line" }, h("button", { class: "btn", type: "button", onclick: () => copy(sequence, plural(length, "base")) }, icon("copy"), "Copy the whole sequence"),
      h("button", { class: "btn", type: "button", onclick: () => download(`${contig.name.replace(/[^\w.-]+/g, "_")}.fasta`, fastaOf(contig.name, contig.label, sequence), "text/plain") }, icon("download"), "Download as FASTA"),
      dlRegionBtn,
      h("label", { class: "check" }, h("input", { type: "checkbox", checked: state.colour, onchange: event => { state.colour = event.target.checked; view.classList.toggle("plain", !state.colour); } }), "colour the bases")));
  // a click marks a base, a shift-click ends a region
  view.addEventListener("click", event => {
    const letter = event.target.closest?.("i, a.j");
    if (!letter || letter.tagName === "A") return;
    const group = letter.parentNode, base = Number(group.dataset.p) + [...group.children].indexOf(letter);
    if (event.shiftKey && state.anchor != null) setRegion(state.anchor, base);
    else { state.anchor = base; state.mark = base; redraw(); }
  });
  let waiting = false;
  view.addEventListener("scroll", () => { if (!waiting) { waiting = true; requestAnimationFrame(() => { waiting = false; paint(); }); } });
  let last = 0;
  if (typeof ResizeObserver === "function") new ResizeObserver(() => { if (Math.abs(view.clientWidth - last) > 4) { last = view.clientWidth; debounced(); } }).observe(view);
  const debounced = debounce(layout, 80);

  box.append(tools, status, view, preview,
    h("ul", { class: "ev-bullets small muted" },
      h("li", null, bold("Layout: "), "10-base groups; left number = first base on the line.", contig.circular ? ` Circular: base ${number(length)} wraps to 1.` : ""),
      h("li", null, bold("Genes & repeats: "), "boxes = coding · thin line = intron · ▸/◂ = strand · tinted = repeat."),
      h("li", null, bold("Joins: "), "colored underline = insertion join (darker = stronger); click to open."),
      h("li", null, bold("Select: "), "click a base to mark it; Shift-click another to select a range.")));
  ready({ jump, setRegion });
  later(() => {
    layout();
    if (o.region && /^\d+-\d+$/.test(o.region)) { const [a, b] = o.region.split("-").map(Number); state.region = [clamp(Math.min(a, b), 1, length), clamp(Math.max(a, b), 1, length)]; }
    if (o.gene) { const gene = contig.genes.find(each => each.name === o.gene); if (gene) { setRegion(gene.start, gene.end); state.mark = clamp(gene.start, 1, length); } }
    const left = seqMemory.get(contig.name);
    if (state.mark != null || state.region) { jump(state.mark ?? state.region[0]); box.scrollIntoView({ block: "start", behavior: "instant" }); }
    else if (left) { state.region = left.region; state.mark = left.mark; view.scrollTop = left.scrollTop; redraw(); }
    syncInputs();
  });
  return box;
}
const SEQ_GUTTER = 10; // characters of the number at the left of each line
const escapeHtml = text => String(text).replace(/[&<>"']/g, each => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[each]);
function measureChar(host) {
  const probe = h("span", { class: "seqprobe" }, "0".repeat(100));
  host.append(probe);
  const width = probe.getBoundingClientRect().width / 100;
  probe.remove();
  return width;
}
// Each gene on the first line of the sequence where all its pieces fit, so that genes that overlap are drawn on different lines
function assignLanes(genes) {
  const lanes = new Map(), taken = [[], [], [], []];
  for (const gene of [...genes].sort((a, b) => (a.pieces?.[0]?.[0] ?? a.start) - (b.pieces?.[0]?.[0] ?? b.start) || b.end - a.end)) {
    const pieces = gene.pieces ?? [[gene.start, gene.end]];
    let lane = taken.findIndex(row => pieces.every(([a, b]) => row.every(([c, d]) => d < a || c > b)));
    if (lane < 0) lane = 3;
    taken[lane].push(...pieces);
    lanes.set(gene, lane);
  }
  return lanes;
}
