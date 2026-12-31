// Wallaby results page. The script files are joined in the order of their names into one module, so they share one scope.
// 00-core: tools for the DOM, for numbers and words, tooltips, icons and what the page remembers.

const $ = id => document.getElementById(id);
const SVGNS = "http://www.w3.org/2000/svg";

// ---------- Building the page: text only ever goes in as text ----------

function fillNode(node, kids) {
  for (const kid of kids.flat(Infinity)) {
    if (kid == null || kid === false) continue;
    node.append(kid instanceof Node ? kid : document.createTextNode(String(kid)));
  }
  return node;
}
function setProps(node, props) {
  for (const [name, value] of Object.entries(props ?? {})) {
    if (value == null) continue;
    if (name === "class") { if (value) node.setAttribute("class", value); }
    else if (name === "text") node.textContent = value;
    else if (name === "style" && typeof value === "object") { for (const [key, each] of Object.entries(value)) if (key.startsWith("--")) node.style.setProperty(key, each); else node.style[key] = each; }
    else if (name.startsWith("on") && typeof value === "function") node.addEventListener(name.slice(2), value);
    else if (value === false && !name.startsWith("aria-")) continue;
    else node.setAttribute(name, value === true && !name.startsWith("aria-") ? "" : String(value));
  }
}
const dom = (ns, tag, props, kids) => {
  const [t, ...cls] = tag.split("."), node = ns ? document.createElementNS(ns, t) : document.createElement(t);
  if (cls.length) node.setAttribute("class", cls.join(" "));
  if (!ns && t === "button") node.setAttribute("type", "button");
  if (props && typeof props === "object" && !Array.isArray(props) && !(props instanceof Node)) setProps(node, props);
  else if (props != null) kids.unshift(props);
  return fillNode(node, kids);
};
const h = (tag, props, ...kids) => dom(0, tag, props, kids);
const s = (tag, props, ...kids) => dom(SVGNS, tag, props, kids);
const sLine = (x1, y1, x2, y2, p) => s("line", { x1, y1, x2, y2, ...p });
const sAxis = (x1, y1, x2, y2, p) => s("line.axis", { x1, y1, x2, y2, ...p });
const sRect = (x, y, width, height, p) => s("rect", { x, y, width, height, ...p });
const sText = (x, y, t, p) => s("text", { x, y, ...p }, t);
const sNum = (x, y, t, p) => s("text.num", { x, y, ...p }, t);
const pNote = (...k) => h("p.note", ...k);
const sMuted = (...k) => h("span.muted", ...k);
const chartSvg = (w, hh, props = {}, ...kids) => s("svg.chart", { width: w, height: hh, viewBox: `0 0 ${w} ${hh}`, ...props }, ...kids);
const say = (node, text) => { if (node.textContent !== text) node.textContent = text; };
const bold = text => h("b", text);

// ---------- Numbers and words ----------

const nf = new Intl.NumberFormat("en-US");
const finite = value => typeof value === "number" && Number.isFinite(value);
const number = value => (finite(value) ? nf.format(value) : "–");
const fixed = (value, digits = 1) => (finite(value) ? String(Number(value.toFixed(digits))) : "–");
const sig = (value, digits = 2) => (finite(value) ? Number(value.toPrecision(digits)) : value);
const plural = (count, one, many = `${one}s`) => `${number(count)} ${count === 1 ? one : many}`;
const clamp = (value, low, high) => Math.min(high, Math.max(low, value));
const sum = (list, key) => list.reduce((all, each) => all + ((typeof key === "function" ? key(each) : each?.[key]) ?? 0), 0);
const top = list => list.reduce((most, value) => Math.max(most, value), 0);
const least = list => list.reduce((low, value) => Math.min(low, value), Infinity);
const unique = list => [...new Set(list)];
const upper = text => (text ? text[0].toUpperCase() + text.slice(1) : text);
const geneNames = text => (text ?? "").split(", ").filter(Boolean);
const SUPER = "⁰¹²³⁴⁵⁶⁷⁸⁹";
const superscript = digits => String(digits).replace(/\d/g, digit => SUPER[digit]);

// A share from 0 to 1 as a percentage, with enough digits to tell small ones apart
function percent(share) {
  if (!finite(share)) return "–";
  const value = 100 * share;
  return `${Number(value >= 10 ? value.toFixed(0) : value >= 1 ? value.toFixed(1) : value.toPrecision(2))}%`;
}
// What part of a sample's read pairs reach the donor: HIV in a genome is about one in a million, so "per million"
function fractionText(share) {
  if (!finite(share)) return "–";
  if (share === 0) return "none";
  if (share >= 0.01) return percent(share);
  const million = share * 1e6;
  if (million >= 0.01) return `${nf.format(sig(million, million >= 100 ? 3 : 2))} per million`;
  return `${nf.format(sig(million * 1000, 2))} per billion`;
}
// Reads per million; `reads` tells a rate that is too small to show from none at all
const perMillion = (value, reads = value) => (!reads ? "–" : value < 0.1 ? "under 0.1" : value >= 100 ? number(Math.round(value)) : fixed(value, value < 10 ? 1 : 0));
const compact = value => (value >= 1e6 ? `${fixed(value / 1e6)}M` : value >= 1e4 ? `${Math.round(value / 1e3)}k` : value >= 10 ? number(Math.round(value)) : fixed(value)); // for the axis of a chart
function distance(count) {
  if (!finite(count)) return "–";
  if (count >= 1e6) return `${fixed(count / 1e6)} Mb`;
  return count >= 1e3 ? `${count >= 1e5 ? Math.round(count / 1e3) : fixed(count / 1e3)} kb` : plural(count, "base");
}
function clock(seconds) {
  if (!finite(seconds)) return "–";
  const total = Math.round(seconds), two = value => String(value).padStart(2, "0");
  const hours = Math.floor(total / 3600), minutes = Math.floor(total % 3600 / 60);
  return hours ? `${hours}:${two(minutes)}:${two(total % 60)}` : `${minutes}:${two(total % 60)}`;
}
function duration(seconds) {
  if (!finite(seconds)) return "–";
  if (seconds < 90) return `${Math.round(seconds)} s`;
  if (seconds < 5400) return `${Math.round(seconds / 60)} min`;
  return `${fixed(seconds / 3600)} h`;
}
const size = gigabytes => (finite(gigabytes) ? (gigabytes >= 1000 ? `${fixed(gigabytes / 1000, 2)} TB` : `${fixed(gigabytes)} GB`) : "–");
// Names as a part of a sentence: "A, B and 3 more"
function listOf(names, most = 6) {
  const shown = names.slice(0, most), rest = names.length - shown.length;
  return rest > 0 ? `${shown.join(", ")} and ${number(rest)} more` : shown.length > 1 ? `${shown.slice(0, -1).join(", ")} and ${shown.at(-1)}` : shown[0] ?? "";
}
// The chance of a pile-up in words, as the engine words it: "about 1 in 10⁴⁰"
function chanceWords(log10e) {
  if (!finite(log10e)) return "";
  if (log10e >= 0) return "no better than chance";
  const power = -log10e;
  if (power > 300) return `less than 1 in 10${superscript(300)}`;
  return power < 9 ? `about 1 in ${nf.format(Math.round(10 ** power))}` : `about 1 in 10${superscript(Math.round(power))}`;
}
const tidyChance = text => (text ?? "").replace(/10\^(\d+)/g, (_, power) => `10${superscript(power)}`);
const place = (chr, position) => `${chr}:${number(position)}`;
const region = (chr, start, stop) => `${chr}:${number(start)}–${number(stop)}`;
const short = (text, most) => (text.length > most ? `${text.slice(0, most - 1)}…` : text);

// ---------- What the page remembers, and where it fails quietly when it cannot ----------
// Only habits of the reader are kept here (the colours, a fold that was closed, watched genes), never what a list shows: that is in the address.

const store = {
  get(key, fallback) {
    try { const value = localStorage.getItem(`wallaby.${key}`); return value == null ? fallback : JSON.parse(value); } catch { return fallback; }
  },
  set(key, value) {
    try { localStorage.setItem(`wallaby.${key}`, JSON.stringify(value)); } catch { /* a page opened where storage is closed just forgets */ }
  },
};

// ---------- Icons: 16 by 16, drawn with the colour of the text ----------

const ICONS = {
  search: [["circle", { cx: 7, cy: 7, r: 4.8 }], ["path", { d: "M10.6 10.6L14 14" }]],
  warn: [["path", { d: "M8 2L14.6 13.5H1.4L8 2z" }], ["path", { d: "M8 6.4v3.2M8 11.6v.2" }]],
  star: [["path", { d: "M8 1.8l1.9 4 4.3.5-3.2 3 .9 4.3L8 11.4l-3.9 2.2.9-4.3-3.2-3 4.3-.5L8 1.8z", fill: "currentColor" }]],
  copy: [["rect", { x: 5.5, y: 5.5, width: 8, height: 8, rx: 1.5 }], ["path", { d: "M10.5 5.5V3.5a1 1 0 0 0-1-1h-6a1 1 0 0 0-1 1v6a1 1 0 0 0 1 1h2" }]],
  download: [["path", { d: "M8 2.5v8M4.7 7.4L8 10.7l3.3-3.3M2.8 13.5h10.4" }]],
  x: [["path", { d: "M3.5 3.5l9 9M12.5 3.5l-9 9" }]],
  info: [["circle", { cx: 8, cy: 8, r: 6.4 }], ["path", { d: "M8 7.2v4.2M8 4.8v.2" }]],
  left: [["path", { d: "M13 8H3M7 4L3 8l4 4" }]],
  right: [["path", { d: "M3 8h10M9 4l4 4-4 4" }]],
};
function icon(name, extra = "") {
  const node = s("svg", { class: `ico ${extra}`.trim(), viewBox: "0 0 16 16", fill: "none", stroke: "currentColor", "stroke-width": 1.6, "stroke-linecap": "round", "stroke-linejoin": "round", "aria-hidden": "true" });
  for (const [tag, attributes] of ICONS[name] ?? []) node.append(s(tag, attributes));
  return node;
}

// ---------- Tooltips: one for the whole page, near the pointer or beside what has focus ----------
// A tooltip only ever repeats or adds detail: what it says is also written somewhere, in a table or in the text.

const tipNode = () => $("tip");
function showTip(x, y, content) {
  const tip = tipNode();
  tip.replaceChildren(...textLines(content));
  tip.style.left = tip.style.top = "0px";
  tip.hidden = false;
  const width = tip.offsetWidth, height = tip.offsetHeight;
  tip.style.left = `${clamp(x + 14, 8, Math.max(8, innerWidth - width - 8))}px`;
  tip.style.top = `${y + 18 + height > innerHeight - 8 ? Math.max(8, y - height - 14) : y + 18}px`;
}
// The first line in bold, the rest quieter
function textLines(content) {
  const lines = Array.isArray(content) ? content : String(content).split("\n");
  return lines.map((line, at) => (line instanceof Node ? line : at === 0 ? h("b", line) : h("span.l", line)));
}
const hideTip = () => { tipNode().hidden = true; };
// Gives an element a tooltip for the pointer and for the keyboard. `content` may be a function, asked when it is needed.
function tipOn(node, content) {
  if (!node?.addEventListener) return node;
  const get = () => (typeof content === "function" ? content() : content);
  node.addEventListener("pointermove", event => showTip(event.clientX, event.clientY, get()));
  node.addEventListener("pointerleave", hideTip);
  node.addEventListener("focus", () => { const box = node.getBoundingClientRect(); showTip(box.left, box.bottom - 14, get()); });
  node.addEventListener("blur", hideTip);
  return node;
}
const tipQ = (label, lines) => tipOn(h("span.tipq", { tabindex: "0" }, label), lines);
const hTip = (label, lines) => tipOn(h("span.h-tip", { tabindex: "0" }, label), lines);

// ---------- The few words that need explaining ----------

const GLOSSARY = {
  insertion: ["Putative insertion", "A place in the human genome where reads suggest that a piece of donor DNA is built in. “Putative” because reads can mislead: the evidence level says how sure they make us."],
  crossing: ["Read pair that crosses", "The two ends of one DNA fragment are read as a pair (R1 and R2). A pair crosses when, taken together, its two reads match both genomes. Every read pair counted for an insertion crosses."],
  chimeric: ["Chimeric read", "One read that runs from one genome straight into the other. It shows the exact base where they meet. Also called a split read."],
  hybrid: ["Hybrid pair", "A read pair with one read on human and the other on the donor. The join lies somewhere between the two reads."],
  join: ["Join", "The base where human DNA stops and donor DNA begins. Also called a junction or breakpoint. An insertion has two: one at each end."],
  fragment: ["DNA fragment", "One piece of DNA that went into the sequencer. Copies made of it along the way count once, so fragments count independent molecules."],
  sure: ["Fits only here", "The human part of the read matches one place in the genome much better than any other. Reads that fit several places cannot say where the donor DNA sits, so they do not count as evidence."],
  overlap: ["Shared bases", "Bases at the join that match both genomes, so the exact join could be a few bases to either side. Also called microhomology."],
  chance: ["Chance", "How often unrelated fragments would pile up like this somewhere in the genome. It rules out chance and nothing else: a stretch of human DNA that resembles the donor piles reads up just as a real insertion does."],
  alone: ["Stray fragments", "Fragments that cross between the genomes but landed alone, with no other near them. They are the sample's background noise: the more there are, the more fragments a place needs before chance can be ruled out."],
  viral: ["Reads that reach a donor", "Read pairs in which at least one read matches a donor sequence, out of all the pairs sequenced."],
  rpm: ["Donor DNA in sample (RPM)", "How much donor DNA is in a sample (reads / million, depth-adjusted). Orange without an outline = free or background DNA; almost no donor DNA beside an insertion is a false-positive red flag."],
  hotspot: ["Hotspot", "A stretch of a chromosome in which insertions of two or more samples lie close together (no more than 50 kb between neighbours)."],
  own: ["This sample alone", "The evidence level that the reads of this one sample would give. The level of an insertion pools the reads of all its samples."],
  duplication: ["Duplication", "The share of reads that are copies of the same DNA fragment."],
  q30: ["Bases at quality 30", "The share of bases that the sequencer calls with less than 1 error in 1,000."],
  insert: ["Fragment length", "The most common length of the DNA fragments, as far as the read pairs show it. Also called the insert size."],
  assembled: ["Ref-free contig", "An insertion discovered directly from opposing soft-clip overhangs in saved archives without pre-selecting a donor reference, then classified by MMseqs2."],
  five_mc: ["5mC CpG", "Mammalian DNA methylation on CG dinucleotides measured by native PacBio HiFi or ONT reads. Real integrated DNA adopts flanking host methylation; bacterial 6mA/4mC are excluded."],
  wra: ["Saved CRAM archive", "Lossless cleaned read archive keeping both mates of unmapped, split, discordant, clipped (≥8 bp; ≥5 bp at MAPQ=0), indel (≥3 bp), or NM > 3.5% pairs; drops Q-scores and clean ref pairs."],
  tsd: ["TSD (target site duplication)", "Short (1–30 bp) host sequence duplicated on both sides of an active transposon or retrovirus insertion."],
  numt: ["NUMT (nuclear mtDNA)", "Ancient mitochondrial segment already embedded in the human nuclear reference; mimics mtDNA insertion unless filtered."],
  kitome: ["Kitome (reagent DNA)", "Trace microbial or vector DNA from extraction kits and reagents rather than the biological tissue."],
};
// A word with its explanation: a button, so that touch and the keyboard get it as the pointer does. The text opens in place, below.
function term(key, label) {
  const [, text] = GLOSSARY[key] ?? ["", ""];
  const button = h("button.term", { "aria-expanded": "false", onclick: event => {
    event.preventDefault();
    event.stopPropagation();
    const open = button.getAttribute("aria-expanded") === "true";
    closeTerms();
    if (!open) { button.setAttribute("aria-expanded", "true"); const box = button.getBoundingClientRect(); openTerm(box, text); }
  } }, label);
  return button;
}
function openTerm(box, text) {
  const pop = $("explain");
  pop.replaceChildren(h("p", text));
  pop.hidden = false;
  pop.style.left = `${clamp(box.left, 12, Math.max(12, innerWidth - pop.offsetWidth - 12))}px`;
  pop.style.top = `${box.bottom + 8 + pop.offsetHeight > innerHeight ? Math.max(8, box.top - pop.offsetHeight - 8) : box.bottom + 8}px`;
  announce(text);
}
function closeTerms() {
  $("explain").hidden = true;
  document.querySelectorAll('.term[aria-expanded="true"]').forEach(node => node.setAttribute("aria-expanded", "false"));
}

// ---------- Small messages ----------

function announce(message) {
  const node = $("announce");
  node.textContent = "";
  setTimeout(() => { node.textContent = message; }, 30);
}
let toastTimer = 0;
function toast(message) {
  document.querySelectorAll(".toast").forEach(node => node.remove());
  document.body.append(h("div.toast", { role: "status" }, message));
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => document.querySelectorAll(".toast").forEach(node => node.remove()), 2200);
}
async function copyText(text, what = "Copied") {
  try {
    await navigator.clipboard.writeText(text);
  } catch {
    const area = h("textarea", { "aria-hidden": "true", style: { position: "fixed", opacity: "0" } });
    area.value = text;
    document.body.append(area);
    area.select();
    try { document.execCommand("copy"); } catch { /* nothing more to try */ }
    area.remove();
  }
  toast(`${what}: ${short(text, 80)}`);
}
// Runs work after the browser has painted. A page that is not painted (a background tab) gets no frames, so a timer backs it up.
function later(work) {
  let waiting = true;
  const once = () => { if (waiting) { waiting = false; work(); } };
  requestAnimationFrame(() => setTimeout(once));
  setTimeout(once, 150);
}
const debounce = (work, wait) => { let timer = 0; return (...args) => { clearTimeout(timer); timer = setTimeout(() => work(...args), wait); }; };

async function unpack(text) {
  const bytes = Uint8Array.fromBase64?.(text) ?? Uint8Array.from(atob(text), char => char.charCodeAt(0));
  const unpacked = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
  return new Response(unpacked).json();
}

// A colour of the page as a canvas needs it, resolved for light or dark
let probe = null;
function css(name) {
  probe ??= document.body.appendChild(h("i", { hidden: "" }));
  probe.style.color = `var(${name})`;
  return getComputedStyle(probe).color;
}
