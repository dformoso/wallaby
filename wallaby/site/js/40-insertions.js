// 40-insertions: landing page summary and putative insertions table.

// Columns: original Wallaby order, then donor and evidence.

const breakable = name => name.replaceAll("_", "_\u200b"); // a long name such as chr17_KI270729v1_random may go over two lines
// `fixed`: what the page of the table is about, and so does not need a column of its own
const dtag = (cls, text, tip) => tipOn(h("small", { class: `dtag ${cls}`, tabindex: "0" }, text), tip);
function contextTag(t) {
  const kind = CONTIG.get(t.v.donor)?.kind, codes = t.v.flagCodes;
  if (t.is_control || kind === "control" || kind === "negative_control") return dtag("bad", "Neg. control", "Negative-control donor (archaea, synthetic decoy, or plasmid) — measures false-positive background");
  if (kind === "human_te_control") return dtag("info", "Human TE ctrl", "Endogenous human mobile element positive-control comparator");
  if (codes.includes("index_hop_veto")) return dtag("bad", "Index-hop", "Exact join seen at ≥10× higher depth in another sample of the same study");
  if (codes.includes("ch_cancer_driver")) return dtag("warn", "CH driver", "Lies in a clonal-hematopoiesis cancer driver gene (excluded from selection test)");
  if (t.is_vector || kind === "vector" || codes.includes("lab_tool_risk")) return dtag("muted", "Vector", !t.is_vector && kind !== "vector" && codes.includes("lab_tool_risk") ? "Common lab transposon tool (e.g. piggyBac/Tol2) — verify against vector carry-over" : "Lab vector, plasmid or sequencing adapter decoy");
  if (t.human_repeat?.inside && (kind === "shared_te" || kind === "bacterial_te")) return dtag("warn", "Known human TE", () => ["Inside annotated human repeat", `${t.human_repeat.family || "TE"}${t.human_repeat.name ? ` (${t.human_repeat.name})` : ""}`]);
  return null;
}
function tsdEndTag(t) {
  const kind = CONTIG.get(t.v.donor)?.kind, fp = t.te_fingerprint, obs = observedTsdBp(t);
  const muted = Boolean(t.is_control || t.is_vector || kind === "control" || kind === "negative_control" || kind === "vector");
  if (fp?.verdict === "canonical_transposition" || fp?.verdict === "canonical_te_insertion" || fp?.verdict === "canonical_vector") {
    return dtag("ok", fp.terminal === "LTR" ? "TSD + LTR ✓" : "TSD + TIR ✓", () => [fp.verdict === "canonical_vector" ? "Canonical transposition (lab-tool vector)" : "Canonical transposition", joinDot(obs != null ? `${obs} bp TSD` : "", fp.terminal ? `${fp.terminal} end matched` : "")]);
  }
  if (obs != null && obs >= 1 && obs <= 30) {
    const note = fp?.termini_ok && fp.terminal && fp.terminal !== "none" ? `${fp.terminal} end matched` : fp?.verdict === "internal_fragment" ? "internal break" : "";
    return dtag(muted ? "muted" : "info", `TSD ${obs} bp`, () => [`${obs} bp target-site duplication observed`, joinDot(note, "Both insertion ends resolved")]);
  }
  if (fp?.verdict === "terminus_matched" || fp?.verdict === "vector_terminus" || fp?.left_at_end === true || fp?.right_at_end === true || fp?.termini_ok === true || Boolean(t.v?.checks?.bonus)) {
    const term = fp?.terminal && fp.terminal !== "none" ? fp.terminal : t.v?.checks?.bonus ? "LTR" : "";
    const lbl = term === "LTR" ? "LTR end" : term === "TIR" ? "TIR end" : term === "polyA" ? "1 end" : fp?.verdict === "terminus_matched" ? "TIR/LTR end" : "1 end";
    return dtag(muted || fp?.vector_risk ? "muted" : "ok", lbl, term === "polyA" ? "One element terminus matched (non-LTR end; TSD requires both ends)" : fp?.vector_risk ? "Breakpoint at a lab-tool / vector terminal repeat end" : "Breakpoint falls at the element's outer terminal repeat end");
  }
  return null;
}
function statusTag(t) {
  const kind = CONTIG.get(t.v.donor)?.kind;
  return contextTag(t) ?? tsdEndTag(t) ?? (t.outside_known_human_te && (kind === "shared_te" || kind === "bacterial_te") ? dtag("ok", "Outside human TE", "No RepeatMasker human TE within 500 bp of breakpoint") : null);
}
function extraTags(t) {
  const out = [];
  if (contextTag(t)) { const te = tsdEndTag(t); if (te) out.push(te); }
  if (t.source === "assembled") out.push(dtag("info", "Assembled", "Assembled directly from clipped reads without a reference library, then matched by sequence search"));
  const m = t.meth;
  if (m) {
    const lbl = m.cgi_masked ? "5mC ?" : m.ok === true ? "5mC ✓" : m.ok === false ? "5mC ✕" : "5mC ?";
    const cls = m.cgi_masked ? "muted" : m.ok === true ? "ok" : m.ok === false ? "warn" : "muted";
    const tip = m.cgi_masked ? `CpG-island masked (${number(m.n_cpg ?? 0)} CpG)` : `${m.host_pct != null ? `Host ${m.host_pct}%` : "Host n/a"} vs ${m.ins_pct != null ? `ins ${m.ins_pct}%` : "ins n/a"} (${number(m.n_cpg ?? 0)} CpG)`;
    out.push(dtag(cls, lbl, tip));
  }
  return out;
}
const CAT_HUES = [212, 162, 298, 350, 152, 256, 332, 272, 192, 240, 314, 176];
const jewel = h => `light-dark(hsl(${h} 70% 42%),hsl(${h} 80% 64%))`;
const hIdx = s => { let h = 0; for (let i = 0; i < s.length; i++) h = (h * 31 + s.charCodeAt(i)) >>> 0; return h % 12; };
const scDot = c => h("i.sc-dot", { style: { background: c } });
const scDots = cs => h("span.sc-dots", { "aria-hidden": "true" }, cs.map(scDot));
const sDx = s => `${s}${formatDepthX(s) ? ` (${formatDepthX(s)})` : ""}`;
const capL = (xs, n, fn) => [...xs.slice(0, n).map(fn), ...(xs.length > n ? [`…+${xs.length - n} more`] : [])];
let scDoc, scMap, stMap, stTot, stMeta;
function ensureColors() {
  if (scDoc === DOC) return;
  scDoc = DOC; scMap = new Map(); stMap = new Map(); stTot = new Map(); stMeta = new Map();
  const sW = new Map(), stW = new Map(), add = (m, k, w = 1) => m.set(k, (m.get(k) ?? 0) + w);
  for (const s of SAMPLES) if (s.study) { add(stTot, s.study); if (!stMeta.has(s.study)) { const d = s.study_title || shortStudyDesc(s); if (d) stMeta.set(s.study, d); } }
  for (const t of TRANSFERS) {
    const w = t.v.tier === 1 || t.v.tier === 2 ? 1e6 : 1, seen = new Set();
    for (const s of t.v.samples) if (s) { add(sW, s, w); const st = BY_SAMPLE.get(s)?.study; if (st && !seen.has(st)) { seen.add(st); add(stW, st, w); } }
  }
  const fill = (m, w, rest, off) => unique([...[...w.keys()].sort((x, y) => (w.get(y) - w.get(x)) || x.localeCompare(y)), ...rest]).forEach((k, i) => m.set(k, jewel(CAT_HUES[(i + off) % 12])));
  fill(scMap, sW, SAMPLES.map(s => s.name), 0);
  fill(stMap, stW, SAMPLES.map(s => s.study).filter(Boolean), 6);
}
const sampleColor = s => (ensureColors(), scMap.get(s) ?? jewel(CAT_HUES[hIdx(`${s}`)]));
const studyColor = s => (ensureColors(), stMap.get(s) ?? jewel(CAT_HUES[(hIdx(`${s}`) + 6) % 12]));
const sampleBar = ss => { const l = unique(ss).slice(0, 5), n = l.length; return n < 2 ? "" : `linear-gradient(to bottom,${l.map((s, i) => `${sampleColor(s)} ${(i * 100 / n).toFixed(1)}% ${((i + 1) * 100 / n).toFixed(1)}%`).join(",")})`; };
function studyBucketsOf(t) {
  const p = BY_SAMPLE.get(t.v.samples[0])?.study || "", g = new Map();
  for (const s of unique(t.v.samples)) { const k = BY_SAMPLE.get(s)?.study || ""; (g.get(k) ?? g.set(k, []).get(k)).push(s); }
  return [...g].map(([study, samples]) => ({ study, samples })).sort((a, b) => (!a.study - !b.study) || (b.samples.length - a.samples.length) || (a.study === p ? -1 : b.study === p ? 1 : 0) || a.study.localeCompare(b.study));
}
function insertionColumns(fx = {}) {
  const showSt = !fx.sample && !fx.study && SAMPLES.length > 1 && SAMPLES.some(s => s.study), pad = n => `~${String(1e6 - n).padStart(7, "0")}`;
  return [
    fx.sample ? (SAMPLES.length > 1 ? { key: "sample", label: "Also in", render: ({ v }) => (v.nsamples > 1 ? plural(v.nsamples - 1, "more sample") : "–"), value: ({ v }) => v.nsamples } : null)
      : { key: "sample", label: "Sample", cellStyle: ({ v }) => { if (SAMPLES.length < 2 || !v.samples[0]) return null; const bar = v.nsamples > 1 ? sampleBar(v.samples) : ""; return { "--sc": sampleColor(v.samples[0]), ...(bar ? { "--sc-bar": bar, "--sc-a": "8%" } : {}) }; }, render: t => {
        const { v } = t, sn = v.samples[0], st = studyCountOf(t), dx = sn ? formatDepthX(sn) : "";
        const top = h("div.s-top", sn ? tipOn(h("span", breakable(sn)), () => sampleHoverLines(sn)) : "–", dx ? h("span.s-dx", dx) : null);
        const more = v.nsamples > 1 ? tipOn(h("span.s-more", { tabindex: "0" }, scDots(unique(v.samples).slice(0, 5).map(sampleColor)), `+${v.nsamples - 1} more`), () => {
          const bs = studyBucketsOf(t), ns = bs.filter(b => b.study).length || 1;
          return [`${plural(v.nsamples, "sample")} across ${plural(ns, "study", "studies")}`, ...capL(bs, 10, b => `${b.study || "No study"} (${b.samples.length}): ${b.samples.slice(0, 4).map(sDx).join(", ")}${b.samples.length > 4 ? `, +${b.samples.length - 4}` : ""}`)];
        }) : null;
        const meta = [sn && sampleGroupTag(BY_SAMPLE.get(sn), { quietNormal: true }), sn && sampleModalityTag(sn), more, !showSt && st >= 2 && tipOn(h("small.stag", `${st} studies`), () => unique(v.samples.map(s => BY_SAMPLE.get(s)?.study).filter(Boolean)))].filter(Boolean);
        return [top, meta.length ? h("div.s-meta", meta) : null].filter(Boolean);
      }, value: ({ v }) => (v.nsamples > 1 ? pad(v.nsamples) : v.samples[0] ?? "") },
    ...(showSt ? [{ key: "study", label: "Study", tip: ["BioProject / study", "Color-coded per study; ×N = multiple samples from one study"], render: t => {
      const bs = studyBucketsOf(t).filter(b => b.study);
      if (!bs.length) return "–";
      const sh = bs.length <= 3 ? bs : bs.slice(0, 2), rs = bs.length <= 3 ? [] : bs.slice(2);
      return h("div.st-list", ...sh.map(b => { const c = studyColor(b.study); return tipOn(h("span.st-pill", { style: { "--stc": c }, tabindex: "0" }, scDot(c), b.study, b.samples.length > 1 ? h("b", `×${b.samples.length}`) : null), () => (ensureColors(), [b.study, stMeta.get(b.study) || "", `${b.samples.length} of ${plural(stTot.get(b.study) ?? b.samples.length, "sample")} in study${bs.length === 1 && t.v.nsamples > 1 ? " (single study)" : ""}`, ...capL(b.samples, 10, sDx)].filter(Boolean))); }), rs.length ? tipOn(h("span.st-pill.st-more", { tabindex: "0" }, scDots(rs.slice(0, 3).map(b => studyColor(b.study))), `+${rs.length} more`), () => [`${plural(bs.length, "study", "studies")} (${plural(t.v.nsamples, "sample")})`, ...capL(rs, 12, b => `${b.study}${b.samples.length > 1 ? ` ×${b.samples.length}` : ""}${stMeta.get(b.study) ? ` — ${short(stMeta.get(b.study), 50)}` : ""}`)]) : null);
    }, value: t => { const n = studyBucketsOf(t).filter(b => b.study); return !n.length ? "~~" : n.length === 1 ? n[0].study : `${pad(n.length)}|${n[0].study}`; } }] : []),
    { key: "id", label: "ID", render: ({ id }) => String(id), value: ({ id }) => id },
    { key: "chr", label: "Chr", render: ({ chr }) => [hTip(breakable(chr), () => chrHoverLines(chr)), MITOCHONDRIAL.test(chr) ? [" ", tipOn(h("small.dtag.warn", { tabindex: "0" }, "chrM"), V4_SCHEMA ? "Mitochondrial genome (chrM → Compartment verdict, excluded from nuclear Pass)" : "Mitochondrial lane (blocked to Tier 5 · Blocked; candidate foreign→mtDNA)")] : null], value: ({ v }) => v.position },
    { key: "start", label: "Start", numeric: true, render: ({ start }) => number(start), value: ({ start }) => start },
    { key: "end", label: "End", numeric: true, render: ({ stop }) => number(stop), value: ({ stop }) => stop },
    { key: "pairs", label: "Crossing pairs", numeric: true, tip: ["Crossing read pairs", "Pairs whose reads together match host and donor DNA"], render: ({ v }) => number(v.crossing), value: ({ v }) => v.crossing },
    ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: geneCell, value: ({ v }) => v.genes[0] ?? `~${v.nearest}` }] : []),
    ...(MULTI && !fx.donor?.length ? [{ key: "donor", label: "Donor", render: t => { const { v } = t, st = statusTag(t), ex = extraTags(t); return [kindDot(CONTIG.get(v.donor)?.kind), tipOn(h("span", donorShortLabel(v.donor)), () => donorHoverLines(v.donor)), st || ex.length ? h("span.d-tags", st, ex) : null]; }, value: ({ v }) => donorLabel(v.donor) }] : []),
    { key: "evidence", label: "Evidence", render: ({ v }) => (V4_SCHEMA ? evidenceV4(v) : evidence(v.tier, v.flagCodes.slice(0, 2).map(cautionWord).join(", ") + (v.flagCodes.length > 2 ? `, ${v.flagCodes.length - 2} more` : ""))), value: ({ v }) => (V4_SCHEMA ? (DISP_ORDER.indexOf(v.disp) * 10 + (EV_RANK[v.evGrade] || 9)) * 1e7 - v.fragments : (v.tier || 9) * 1e7 - v.fragments) },
    { key: "reads", label: "", render: t => h("span.row-acts", h("a.see", { href: insertionHref(t), "aria-label": `See the reads of insertion ${t.id}, ${donorLabel(t.v.donor)} at ${t.v.locusText}` }, "Reads"), h("button.copy-locus", { title: `Copy ${igvLocus(t)}`, "aria-label": `Copy locus ${igvLocus(t)}`, onclick: ev => { ev.stopPropagation(); copyText(igvLocus(t), "Locus copied"); } }, icon("copy"))) },
  ].filter(Boolean);
}
function geneCell(t) {
  const { genes: gs, where: w, nearest: nr } = t.v;
  if (!gs.length) return [sMuted(w === "intergenic" ? "between genes" : "unannotated"), nr ? [" ", tipOn(h("small", `near ${nr}`), () => geneHoverLines(nr))] : null];
  return [watch.has(t) ? h("span.star", { title: "On your watchlist" }, icon("star")) : null, tipOn(h("span", short(gs[0], 22)), () => geneHoverLines(gs[0])), " ", h("small", WHERE[w] ?? w, gs.length > 1 ? [WHERE[w] || w ? " " : "", tipOn(h("span", `and ${plural(gs.length - 1, "more gene")}`), () => gs.slice(1).map(g => { const i = geneInfoOf(g); return i?.name ? `${g} — ${i.name}` : g; }))] : null)];
}

// Last viewed list for previous/next navigation
let lastList = { filter: {}, href: "" };
// Filtered insertions table (`fixed`: conditions implied by current page)
function insertionsTable(filter, { at = listHref, fixed = {}, limit = 100 } = {}) {
  const found = select(filter), rows = watch.names.length ? [...found.filter(watch.has), ...found.filter(transfer => !watch.has(transfer))] : found;
  lastList = { filter: tidy(filter), href: at(filter) };
  if (!rows.length) { shownOrder.set("insertions", []); return h("div", { "data-list": "insertions", "data-rows": 0 }, noInsertions(filter, { at, fixed })); }
  return sortableTable(insertionColumns(fixed), rows, { id: "insertions", list: "insertions", limit, rowHref: insertionHref, class: "cards", label: `Putative insertions, ${tierWords(filter)}`, pin: watch.names.length ? watch.has : null });
}
// An empty list says why it is empty, and leads to what there is
function noInsertions(filter, { at = listHref, fixed = {} } = {}) {
  const f = tidy(filter), ways = waysOut(f, fixed), asked = conditions(f).map(each => each.text), sample = f.sample && BY_SAMPLE.get(f.sample), text = [];
  if (f.sample && !sample) text.push(`No sample is called ${f.sample} in these results.`);
  else if (sample && stageOf(sample) !== "done") text.push(stageOf(sample) === "failed" ? "This sample failed, so nothing of it is in the results." : `This sample is not finished yet (${stageWord(stageOf(sample))}).`);
  for (const name of f.donor) if (!CONTIG.has(name)) text.push(`No donor is called ${name} in these results.`);
  if (!TRANSFERS.length) { // nothing at all: say what was looked at
    const done = SAMPLES.filter(each => stageOf(each) === "done");
    return empty("Nothing to list", done.length ? `${plural(done.length, "sample")} ${done.length === 1 ? "was" : "were"} checked. ${plural(sum(done, "donor_pairs"), "read pair")} reach ${MULTI ? "a donor" : DONOR.name}, and ${number(sum(done, "crossing"))} of them also match ${HOST()} DNA, but no place in the genome has enough of these to count as an insertion.` : "No sample has finished yet.");
  }
  if (!ways.length && TRANSFERS.length) { // nothing here at any level: then the way is out of this page
    const all = count({}) ? {} : { tier: "all" };
    text.push("There is none at any evidence level.");
    ways.push({ filter: all, count: count(all), text: `the ${number(count(all))} of the whole run`, href: listHref(all) });
  }
  return empty(`0 ${GRADED ? `${tierWords(f)}${V4_SCHEMA ? " calls" : ""}` : "found"}${asked.length ? ` for ${listOf(asked)}` : ""}`, ...text,
    ways.length ? h("p.ways", "There are: ", ways.slice(0, 5).map(way => h("a.btn", { href: way.href ?? at(way.filter), "data-count": way.count, "data-list": "insertions" }, `Show ${way.text}`))) : "");
}

// ---------- What the list shows, and the choices ----------

function listHead(filter, { at = listHref, fixed = {} } = {}) {
  const f = tidy(filter), found = count(f), loose = conditions(f).filter(({ field }) => !(field in fixed));
  return h("div.listhead",
    h("p", { role: "status", "data-total": found }, bold(number(found)), ` ${insertionWord(found)}`, GRADED ? `: ${tierWords(f)}` : ""),
    loose.map(({ field, text }) => {
      const pill = h("a.pill", { href: at(without(f, field)), "aria-label": `Leave out the condition: ${text}` }, text, icon("x"));
      const tipFn = field === "donor" ? () => (f.donor.length === 1 ? donorHoverLines(f.donor[0]) : f.donor.map(donorCommonName))
        : field === "sample" ? () => sampleHoverLines(f.sample)
        : field === "gene" ? () => geneHoverLines(f.gene, { link: false })
        : field === "family" ? () => familyHoverLines(f.family)
        : field === "chr" ? () => chrHoverLines(f.chr)
        : field === "group" ? () => SG_TIPS[f.group] || sampleGroupLabel(f.group)
        : field === "mod" ? () => MOD_TIPS[f.mod] || modFilterLabel(f.mod)
        : field === "ctx" ? () => `Barrier / tissue context: ${ctxFilterLabel(f.ctx)}`
        : field === "proof" ? () => PROOF_TIPS[f.proof] || proofFilterLabel(f.proof)
        : field === "kind" ? () => KIND_TIPS[f.kind] || "" : null;
      return tipFn && typeof pill?.addEventListener === "function" ? tipOn(pill, tipFn) : pill;
    }),
    loose.length > 1 ? h("a.small", { href: at({ ...fixed, ...scopeOf(f) }) }, "Clear") : null,
    watch.names.length > 0 && !fixed.gene ? tipOn(h("button.pill", { onclick: () => showFold("more-filters") }, icon("star"), `Watching ${number(watch.names.length)}`), () => [`Watchlist (${watch.names.length})`, watch.names.join(", "), "Pinned to top across all sorts — click to edit"]) : null,
    found ? h("div.row.end",
      tipOn(h("button.btn.quiet", { onclick: () => download(`${f.sample || META.dataset_title || META.dataset || "wallaby"}-insertions.bed`, insertionsBed(select(f), f.sample || META.dataset_title || META.dataset || "Wallaby"), "text/plain") }, icon("download"), "BED"), "Download IGV/UCSC 6-column BED track (PA=Pass, ST=Sub-threshold, AM=Ambiguous, CP=Compartment, CT=Control, AR=Artifact)"),
      tipOn(h("button.btn.quiet", { onclick: () => download(`${f.sample || META.dataset_title || META.dataset || "wallaby"}-insertions.csv`, insertionsCsv(select(f), f.sample)) }, icon("download"), "CSV"), "Download filtered table as CSV")) : null);
}

const rpmLabel = () => (SCREEN?.cells ? "Donor RPM" : "All-pair RPM");
const isUnscreenedLr = s => isLrSample(s) && s.donor_depth == null && !s.donor_pairs && s.longread?.donor_screen_candidates == null;
const rpmPair = s => (isUnscreenedLr(s) ? ["n/a", -1] : isLrSample(s) ? [s.viral_fraction == null ? "–" : (s.donor_pairs ? perMillion(s.viral_fraction * 1e6, s.donor_pairs) : "0"), s.viral_fraction != null ? s.viral_fraction * 1e6 : -1] : SCREEN?.cells ? (s.sequenced === undefined ? ["–", -1] : (r => [r?.reads ? perMillion(r.rpm, r.reads) : "0", r?.rpm ?? 0])(sampleStrongRpm(s))) : [s.viral_fraction == null ? "–" : perMillion(s.viral_fraction * 1e6), s.viral_fraction ?? -1]);
const barRow = (lbl, cls, pct, val, href, barCls = cls) => h(href ? "a" : "div", { class: "reg-row", role: "listitem", href },
  h("span.reg-lbl", h("i", { class: `sw ${cls}`, "aria-hidden": "true" }), lbl),
  h("span.tg-track", { "aria-hidden": "true" }, h("i", { class: barCls, style: { width: `${Math.max(3, pct).toFixed(1)}%` } })),
  h("span.tg-val", val));
const DONOR_CHIPS = 5, toggleIn = (l, x) => (l.includes(x) ? l.filter(y => y !== x) : [...l, x]), curOf = (v, ...p) => (!v || p.includes(v) ? [] : v.split(","));
const mChip = (label, fld, k, cur, base, at, n, o = {}, all, em = "") => {
  const nx = toggleIn(cur, k), single = tidy({ ...base, [fld]: fld === "donor" ? [k] : k });
  const tgt = tidy({ ...base, [fld]: fld === "donor" ? nx : !nx.length || (all && nx.length === all.length && all.every(x => nx.includes(x))) ? em : nx.join(",") });
  return chip(label, { href: at(tgt), count: n, current: cur.includes(k), key: `${fld}-${k}`, val: k, ...o, exactCount: o.exactCount !== false && sameFilter(tgt, single) });
};
function outcomeChips(filter, at = listHref) {
  if (!V4_SCHEMA || !GRADED) return levelChips(filter, at);
  const f = tidy(filter), curD = f.disp === "all" ? [] : (dispOf(f) ?? []);
  const baseD = { ...f, disp: "all", reason: "" }, allD = tidy(baseD);
  const dCounts = new Map(DISP_ORDER.map(d => [d, 0]));
  for (const t of select(baseD)) dCounts.set(t.v.disp, (dCounts.get(t.v.disp) ?? 0) + 1);
  return choiceRow("Verdict", "Verdict", "",
    chip("All", { href: at(allD), count: count(allD), current: f.disp === "all", key: "disp-all", val: "all", tip: ["All verdicts (all 6)", "Shows Pass, Sub-threshold, Ambiguous, Compartment, Decoy / Vector, and Artifact.", "Click individual verdicts to multi-select or compare buckets."] }),
    DISP_ORDER.map(d => mChip(DISP_DEF[d][0], "disp", d, curD, baseD, at, dCounts.get(d) ?? 0, { mark: dispMark(d), tip: dispTip(d) }, DISP_ORDER, "all")));
}
function gradeChips(filter, at = listHref) {
  if (!V4_SCHEMA || !GRADED) return null;
  const f = tidy(filter), curE = evOf(f) ?? [], baseE = { ...f, ev: "all" };
  const gCounts = new Map(EV_ORDER.map(g => [g, 0]));
  for (const t of select(baseE)) gCounts.set(t.v.evGrade, (gCounts.get(t.v.evGrade) ?? 0) + 1);
  return choiceRow("Grade", "Grade", "",
    chip("All", { href: at(baseE), count: count(baseE), current: !evOf(f), key: "ev-all", val: "all", tip: ["All physical grades (P1–P4)", "Includes every physical evidence grade matching the selected Verdict(s).", "Click P1–P4 to narrow to specific proof levels."] }),
    EV_ORDER.map(g => mChip(g, "ev", g, curE, baseE, at, gCounts.get(g) ?? 0, { tip: evTip(g) }, EV_ORDER, "all")));
}
function reasonChips(filter, at = listHref) {
  if (!V4_SCHEMA || !GRADED) return t5Chips(filter, at);
  const f = tidy(filter), ds = dispOf(f);
  if ((!ds || !ds.some(d => d !== "pass")) && !f.reason) return null;
  const baseR = { ...f, reason: "" }, rows = select(baseR);
  if (!rows.length && !f.reason) return null;
  const rCounts = new Map();
  for (const t of rows) for (const r of t.v.dispReasons) rCounts.set(r, (rCounts.get(r) ?? 0) + 1);
  const keys = [...rCounts.keys()].sort((a, b) => (rCounts.get(b) ?? 0) - (rCounts.get(a) ?? 0));
  if (!keys.length) return null;
  const cur = curOf(f.reason);
  return h("div.choice-sub", choiceRow("Reason", "Reason", "wide-choice",
    chip("All", { href: at(baseR), count: rows.length, current: !f.reason, key: "reason-", val: "", tip: ["All reasons", "Shows every call in the selected Verdict(s) regardless of specific reason.", "Click reason chips to isolate one or more exclusion causes."] }),
    keys.map(k => mChip(REASON_LABEL[k] ?? k.replaceAll("_", " "), "reason", k, cur, baseR, at, rCounts.get(k) ?? 0, { tip: reasonTip(k) ?? CAUTIONS[k] }, keys))));
}
function levelChips(filter, at = listHref) {
  if (!GRADED) return null;
  const f = tidy(filter), cur = f.tier === "all" ? [] : (tiersOf(f) ?? []).map(String), allC = tidy({ ...f, tier: "all" });
  return choiceRow("Evidence level", "Evidence", "wide-choice",
    chip("All", { href: at(allC), count: count(allC), current: f.tier === "all", key: "tier-all", val: "all", tip: "Show all 5 tiers (including Tier 5 · Blocked)" }),
    [1, 2, 3, 4, 5].map(n => { const info = tierInfo(n); return mChip(info.label, "tier", String(n), cur, f, at, count(tidy({ ...f, tier: String(n) })), { mark: strength(n), tip: tierTip(n) }); }));
}
function t5Chips(filter, at = listHref) {
  if (!GRADED) return null;
  const f = tidy(filter), ts = tiersOf(f);
  if (ts && !ts.includes(5) && !f.t5) return null;
  const rest = without(f, "t5"), base = select(rest).filter(t => t.v.tier === 5);
  if (!base.length && !f.t5) return null;
  const cur = curOf(f.t5), allKeys = T5_BUCKETS.map(b => b[0]), counts = new Map(allKeys.map(k => [k, 0]));
  for (const t of base) counts.set(t.v.t5Bucket, (counts.get(t.v.t5Bucket) ?? 0) + 1);
  const only5 = ts?.length === 1 && ts[0] === 5, rest5 = { ...rest, tier: "5" };
  const heldCnt = f.caution && f.caution !== "held" ? count({ ...rest5, caution: "held" }) : base.filter(t => t.v.held > 0).length;
  return choiceRow("Block reason", "Block reason", "wide-choice",
    chip("All blocked", { href: at(rest5), count: base.length, current: only5 && !f.t5 && f.caution !== "held", key: "t5-", val: "", exactCount: true }),
    T5_BUCKETS.map(([k, lbl, tip]) => mChip(lbl, "t5", k, cur, rest5, at, counts.get(k) ?? 0, { tip }, allKeys)),
    heldCnt ? chip("Held (T1–2)", { href: at({ ...rest5, caution: f.caution === "held" ? "" : "held" }), count: heldCnt, current: only5 && f.caution === "held", key: "t5-held", val: "held", tip: "Pre-gate Tier 1–2 calls lowered to Tier 5 (reads kept)", exactCount: f.caution !== "held" }) : null);
}
function kindChips(filter, at = listHref, list = "insertions") {
  if (!MULTI || KINDS.length < 2) return null;
  const f = tidy(filter), b = { ...f, kind: "", family: "", donor: [] }, cur = curOf(f.kind, "bio");
  const byKind = new Map();
  for (const t of select(b)) {
    const k = CONTIG.get(t.v.donor)?.kind ?? "donor";
    let bucket = byKind.get(k);
    if (!bucket) { bucket = []; byKind.set(k, bucket); }
    bucket.push(t);
  }
  const kindTip = k => {
    const matched = byKind.get(k) ?? [], n = matched.length;
    const donorsHit = unique(matched.map(t => t.v.donor));
    const samplesHit = unique(matched.flatMap(t => t.v.samples)).length;
    let detail = "";
    if (k === "virus") detail = `${plural(donorsHit.length, "donor")} · ${plural(samplesHit, "sample")}`;
    else if (k === "bacterial_te") detail = `${plural(unique(matched.map(t => donorFamily(t.v.donor))).length, "family", "families")} · ${plural(samplesHit, "sample")}`;
    else if (k === "shared_te") detail = `${number(matched.filter(t => t.outside_known_human_te).length)} outside human TE · ${number(matched.filter(t => t.human_repeat?.inside).length)} inside`;
    else if (k === "vector") detail = `decoy sink (${plural(donorsHit.length, "vector")})`;
    else if (k === "control") detail = n === 0 ? "0 hits (clean)" : `${plural(n, "hit")} — check artifact`;
    else detail = `${plural(donorsHit.length, "donor")} · ${plural(samplesHit, "sample")}`;
    const pre = list === "insertions" ? "" : `${plural(n, "call")} · `;
    return KIND_TIPS[k] ? [KIND_TIPS[k], `${pre}${detail}`] : `${pre}${detail}`;
  };
  const chips = [chip("All", { href: at(b), count: sizeOf(list, b), current: !f.kind, key: "kind-", val: "", list })];
  if (KINDS.some(k => !isBioKind(k))) { const bf = { ...b, kind: "bio" }, nb = sizeOf(list, bf); chips.push(chip("Biological only", { href: at(bf), count: nb, current: f.kind === "bio", key: "kind-bio", val: "bio", list, tip: KIND_TIPS.bio })); }
  for (const k of KINDS) { const n = sizeOf(list, { ...b, kind: k }); chips.push(mChip(kindName(k), "kind", k, cur, b, at, n, { mark: kindDot(k), list, tip: kindTip(k) })); }
  return choiceRow("Category", "Category", "wide-choice", chips);
}
function donorChips(filter, at = listHref, list = "insertions") {
  if (!MULTI || byDonor.size < 2) return null;
  const f = tidy(filter), rest = without(f, "donor"), all = donorChoices(f, list), rows = all.filter(r => r.count || r.usual), shown = rows.slice(0, DONOR_CHIPS);
  for (const name of f.donor) if (!shown.some(r => r.name === name)) shown.push(rows.find(r => r.name === name) ?? { name, count: sizeOf(list, { ...rest, donor: [name] }) });
  const more = all.filter(r => r.count && !shown.some(e => e.name === r.name)), multi = f.donor.length > 0;
  return choiceRow("Donor", "Donor", "wide-choice",
    chip("All", { href: at(rest), count: sizeOf(list, rest), current: !multi, key: "donor-", val: "", list }),
    shown.map(r => { const node = mChip(donorShortLabel(r.name), "donor", r.name, f.donor, f, at, r.count, { title: "", list }); return typeof node?.addEventListener === "function" ? tipOn(node, () => [...donorHoverLines(r.name), ...(!r.count ? ["None under these conditions"] : [])]) : node; }),
    more.length ? menu("More donors", [{ text: `${number(more.length)} more`, href: at(f), current: true }, ...more.map(r => ({ text: donorShortLabel(r.name, 28) + (multi ? ` (${number(r.count)})` : ""), title: donorCommonName(r.name), group: kindName(CONTIG.get(r.name)?.kind ?? "donor"), href: at({ ...f, donor: toggleIn(f.donor, r.name) }), count: multi ? null : r.count }))], { key: "donor-more", list }) : null);
}
const sampleStatusOf = s => {
  const st = stageOf(s);
  if (st === "done" || st === "failed") return st;
  return st === "queued" || st === "waiting" || isWaitingStage({ stage: st, note: noteOf(s), pct: liveStages.get(s.name)?.pct }) ? "queued" : "running";
};
function filterSamples(f, statusQ = "", skip = "") {
  return SAMPLES.filter(s =>
    (skip === "status" || !statusQ || sampleStatusOf(s) === statusQ)
    && (skip === "group" || !f.group || sampleGroupMatches(SAMPLE_GROUP.get(s.name) ?? "", f.group))
    && (skip === "age" || !f.age || ageMatches(SAMPLE_AGE.get(s.name) ?? null, f.age))
    && (skip === "mod" || !f.mod || modMatches(SAMPLE_MOD.get(s.name) ?? "bulk", f.mod))
    && (skip === "ctx" || !f.ctx || ctxMatches(SAMPLE_CTX.get(s.name) ?? "other", f.ctx)));
}
function sampleGroupChips(f, at = listHref, list = "insertions", statusQ = "") {
  if (!HAS_SAMPLE_GROUPS) return null;
  f = tidy(f); const isS = list === "samples", rest = without(f, "group"), cur = curOf(f.group, "cohort", "control"), ex = { list, exactCount: !isS };
  const p = SAMPLE_GROUPS.filter(g => SAMPLES.some(s => SAMPLE_GROUP.get(s.name) === g.key) || cur.includes(g.key));
  const base = isS ? filterSamples(f, statusQ, "group") : list === "insertions" ? select(rest) : null;
  const nOf = c => (isS ? base.filter(s => sampleGroupMatches(SAMPLE_GROUP.get(s.name) ?? "", c)).length : base ? base.filter(t => t.v.samples.some(n => sampleGroupMatches(SAMPLE_GROUP.get(n) ?? "", c))).length : sizeOf(list, { ...rest, group: c }));
  return choiceRow("Sample group", "Group", "",
    chip("All", { href: at(rest), count: base ? base.length : sizeOf(list, rest), current: !f.group, key: "group-", val: "", ...ex }),
    p.some(g => g.role === "control") && p.some(g => g.role === "cohort") ? chip("Cohort only", { href: at({ ...rest, group: "cohort" }), count: nOf("cohort"), current: f.group === "cohort", key: "group-cohort", val: "cohort", tip: SG_TIPS.cohort, ...ex }) : null,
    f.group === "control" ? chip("Pos. controls only", { href: at(rest), count: nOf("control"), current: true, key: "group-control", val: "control", ...ex }) : null,
    p.map(g => mChip(g.label, "group", g.key, cur, rest, at, nOf(g.key), { mark: h("i", { class: `kdot ${g.cls}`, "aria-hidden": "true" }), tip: SG_TIPS[g.key], ...ex })));
}
function ageChips(filter, at = listHref, list = "insertions", statusQ = "") {
  if (!HAS_AGES) return null;
  const f = tidy(filter), isS = list === "samples", rest = without(f, "age"), cur = curOf(f.age, "known"), ex = { list, exactCount: !isS };
  const std = [...AGE_GROUPS.map(g => g.key), ...(SAMPLES.some(s => SAMPLE_AGE.get(s.name) == null) ? ["unknown"] : [])], keys = unique([...std, ...cur]), counts = new Map(keys.map(k => [k, 0]));
  let total = 0, nKnown = 0;
  if (isS) { const baseS = filterSamples(f, statusQ, "age"); total = baseS.length; for (const s of baseS) { const a = SAMPLE_AGE.get(s.name) ?? null; if (ageMatches(a, "known")) nKnown++; for (const k of keys) if (ageMatches(a, k)) counts.set(k, (counts.get(k) ?? 0) + 1); } }
  else if (list === "insertions") { const base = select(rest); total = base.length; for (const t of base) { const ages = t.v.samples.map(n => SAMPLE_AGE.get(n) ?? null); if (ages.some(a => ageMatches(a, "known"))) nKnown++; for (const k of keys) if (ages.some(a => ageMatches(a, k))) counts.set(k, (counts.get(k) ?? 0) + 1); } }
  else { total = sizeOf(list, rest); if (f.age === "known") nKnown = sizeOf(list, { ...rest, age: "known" }); for (const k of keys) counts.set(k, sizeOf(list, { ...rest, age: k })); }
  const lbl = k => AGE_GROUPS.find(g => g.key === k)?.label ?? (k === "unknown" ? "No age" : k === "known" ? "With age" : `${k.replace("-", "–")}y`);
  return choiceRow("Donor age", "Age", "",
    chip("All", { href: at(rest), count: total, current: !f.age, key: "age-", val: "", ...ex }), f.age === "known" ? chip(lbl("known"), { href: at(rest), count: nKnown, current: true, key: "age-known", val: "known", ...ex }) : null, keys.map(k => mChip(lbl(k), "age", k, cur, rest, at, counts.get(k) ?? 0, ex, std)));
}
// A menu of one field of the filter: everything, then each value with the rows it would leave
function fieldMenu(label, field, everything, values, filter, at, list = "insertions") {
  const f = tidy(filter), rest = without(f, field);
  let gFast = null;
  if (list === "genes" && field === "sample") {
    const allG = new Set(), byS = new Map();
    for (const t of select(rest)) for (const g of t.v.genes) { allG.add(g); for (const sn of t.v.samples) { let st = byS.get(sn); if (!st) byS.set(sn, st = new Set()); st.add(g); } }
    gFast = { total: allG.size, counts: new Map([...byS].map(([sn, st]) => [sn, st.size])) };
  } else if (list === "hotspots" && field === "sample") {
    const inside = new Set(select(rest)), counts = new Map();
    let total = 0;
    for (const s of DOC?.hotspots ?? []) {
      const rows = (s.transfers ?? []).map(id => BY_ID.get(id)).filter(t => inside.has(t));
      if (rows.length < 2) continue;
      const seen = new Set(), sc = new Map();
      for (const t of rows) { const u = unique(t.v.samples); for (const sn of u) { seen.add(sn); const e = sc.get(sn) ?? [0, 0]; e[0]++; e[1] |= u.length > 1; sc.set(sn, e); } }
      if (seen.size > 1) { total++; for (const [sn, [n, m]] of sc) if (n > 1 && m) counts.set(sn, (counts.get(sn) ?? 0) + 1); }
    }
    gFast = { total, counts };
  }
  const fast = gFast ?? (list === "insertions" && FACET_FIELDS.has(field) ? facetCounts(f, field) : null);
  const countOf = v => (fast ? (fast.counts.get(String(v)) ?? 0) : sizeOf(list, { ...f, [field]: v }));
  const total = fast ? fast.total : sizeOf(list, rest);
  const opts = [{ text: everything, href: at(rest), count: total, current: !f[field] }, ...values.map(({ value: v, text }) => ({ text, href: at({ ...f, [field]: v }), count: countOf(v), current: String(f[field]) === String(v) }))];
  if (!opts.some(o => o.current)) opts.push({ text: conditions(f).find(e => e.field === field)?.text ?? String(f[field]), href: at(f), count: sizeOf(list, f), current: true });
  return menu(label, opts.filter(o => o.count || o.current), { key: `menu-${field}`, list });
}
function searchField(filter, at = listHref) {
  const f = tidy(filter);
  const input = h("input", { type: "search", value: f.q, "data-key": "list-search", placeholder: "Gene, place, sample or ID", autocomplete: "off", spellcheck: "false",
    oninput: debounce(() => { if (input.isConnected) goTo(at({ ...f, q: input.value }), { keep: true, replace: true }); }, 220) });
  return h("label.menu.grow", h("span", "Find in this table"), input);
}
function moreFilters(filter, at = listHref) {
  const f = tidy(filter), on = conditions(f).filter(({ field }) => ["sample", "chr", "where", "source", "comp", "caution", "shared"].includes(field)).length;
  return fold("More filters", () => {
    const fc = facetCounts(f, "caution").counts, cOrd = c => (c === "held" ? 0 : HELD_RANK.has(c) ? 1 : 2);
    const codes = unique(TRANSFERS.flatMap(t => t.v.flagCodes)).sort((a, b) => cOrd(a) - cOrd(b) || (fc.get(b) ?? 0) - (fc.get(a) ?? 0) || (HELD_RANK.get(a) ?? 999) - (HELD_RANK.get(b) ?? 999) || a.localeCompare(b));
    const srcs = unique(TRANSFERS.map(t => t.v.source)), comps = unique(TRANSFERS.map(t => t.v.comp));
    return h("div.menus",
      SAMPLES.length > 1 ? fieldMenu("Sample", "sample", "All samples", SAMPLES.map(s => ({ value: s.name, text: s.name })), f, at) : null,
      fieldMenu("Chromosome", "chr", "All chromosomes", [...unique(TRANSFERS.map(t => t.chr))].sort((a, b) => (CHROM.get(a)?.index ?? 999) - (CHROM.get(b)?.index ?? 999)).map(c => ({ value: c, text: c })), f, at),
      ANNOTATED ? fieldMenu("Gene region", "where", "Anywhere", unique(TRANSFERS.map(t => t.v.where).filter(Boolean)).sort().map(w => ({ value: w, text: upper(WHERE[w] ?? w) })), f, at) : null,
      srcs.length > 1 || f.source ? fieldMenu("Source", "source", "Any source", [{ value: "library", text: "Library match" }, { value: "assembled", text: "Ref-free assembled" }], f, at) : null,
      comps.length > 1 || f.comp ? fieldMenu("Compartment", "comp", "Nuclear + chrM", [{ value: "nuclear", text: "Nuclear" }, { value: "mitochondrial", text: "Mitochondrial (chrM)" }], f, at) : null,
      SAMPLES.length > 1 ? fieldMenu("Seen in", "shared", "Any number of samples", [{ value: true, text: "2 or more samples" }], f, at) : null,
      codes.length ? fieldMenu("Cautions", "caution", "With or without", [{ value: "none", text: "Without cautions" }, { value: "any", text: "With a caution" }, ...codes.map(c => ({ value: c, text: upper(cautionWord(c)) }))], f, at) : null,
      ANNOTATED ? watchField() : null);
  }, { id: "more-filters", hint: on ? `${on} on` : `${SAMPLES.length > 1 ? "sample, " : ""}chromosome, ${ANNOTATED ? "place in a gene, " : ""}cautions`, counted: true });
}
// Genes to watch: their rows come first, with a star. No row comes or goes.
function watchField() {
  const box = h("div.watch"), add = txt => { for (const n of txt.split(/[\s,;]+/)) watch.add(n); render({ keep: true }); };
  box.append(h("label.menu", h("span", "Genes to watch, listed first"), h("input", { type: "text", "data-key": "watch", placeholder: "Such as MYC, then Enter", autocomplete: "off", spellcheck: "false", onkeydown: e => { if (e.key === "Enter" && e.target.value.trim()) { const t = e.target.value; e.target.value = ""; add(t); } } })),
    ...watch.names.map(n => h("button.pill", { "aria-label": `Stop watching ${n}`, onclick: () => { watch.remove(n); render({ keep: true }); } }, icon("star"), n, icon("x"))));
  return box;
}
function facetChips(enabled, label, fld, order, labels, tips, f, at, list, matchFn, allKeysFn, statusQ = "") {
  if (!enabled) return null;
  f = tidy(f); const isS = list === "samples", rest = without(f, fld), cur = curOf(f[fld]), ex = { list, exactCount: !isS };
  const present = order.filter(k => allKeysFn(k) || cur.includes(k));
  if (present.length < (fld === "proof" ? 1 : 2) && !cur.length) return null;
  const base = isS ? filterSamples(f, statusQ, fld) : list === "insertions" ? select(rest) : null;
  const nOf = k => (base ? base.filter(x => matchFn(x, k)).length : sizeOf(list, { ...rest, [fld]: k }));
  return choiceRow(label, label === "Tissue context" ? "Context" : label, "",
    chip("All", { href: at(rest), count: base ? base.length : sizeOf(list, rest), current: !f[fld], key: `${fld}-`, val: "", ...ex }),
    present.map(k => mChip(labels[k] ?? k, fld, k, cur, rest, at, nOf(k), { tip: tips?.[k], ...ex }, fld === "proof" ? null : present)));
}
const modChips = (f, at = listHref, list = "insertions", statusQ = "") => facetChips(HAS_MODALITIES, "Modality", "mod", MOD_ORDER, MOD_LABEL, MOD_TIPS, f, at, list, (x, k) => (list === "samples" ? modMatches(SAMPLE_MOD.get(x.name) ?? "bulk", k) : x.v.samples.some(n => modMatches(SAMPLE_MOD.get(n) ?? "bulk", k))), k => activeModKeys().includes(k), statusQ);
const ctxChips = (f, at = listHref, list = "insertions", statusQ = "") => facetChips(HAS_CONTEXTS, "Tissue context", "ctx", CTX_ORDER, CTX_LABEL, null, f, at, list, (x, k) => (list === "samples" ? ctxMatches(SAMPLE_CTX.get(x.name) ?? "other", k) : x.v.samples.some(n => ctxMatches(SAMPLE_CTX.get(n) ?? "other", k))), k => activeCtxKeys().includes(k), statusQ);
const proofChips = (f, at = listHref, list = "insertions") => facetChips(HAS_PROOFS, "Proof", "proof", PROOF_ORDER, PROOF_LABEL, PROOF_TIPS, f, at, list, (t, k) => transferProofs(t).includes(k), k => TRANSFERS.some(t => transferProofs(t).includes(k)));
const tsdChips = (f, at = listHref, list = "insertions") => facetChips(TRANSFERS.length > 0, "TSD & ends", "tsd", TSD_ORDER, TSD_LABEL, TSD_TIPS, f, at, list, (t, k) => t.v.tsdEnds === k, () => true);
function filterBar(filter, { at = listHref } = {}) {
  const f = tidy(filter);
  return h("div.filters", gradeChips(f, at), outcomeChips(f, at), reasonChips(f, at), kindChips(f, at), donorChips(f, at), sampleGroupChips(f, at), ageChips(f, at), modChips(f, at), ctxChips(f, at), proofChips(f, at), tsdChips(f, at),
    h("div.menus.line.finder", moreFilters(f, at), searchField(f, at)));
}

// ---------- The first page ----------

// The answer in one line
function headline() {
  const rows = select({}), nS = unique(rows.flatMap(t => t.v.samples)).length, done = SAMPLES.filter(s => stageOf(s) === "done").length;
  const partial = done > 0 && done < SAMPLES.length, denom = partial ? done : SAMPLES.length, word = partial ? "processed sample" : "sample";
  const where = denom === 1 ? `in 1 ${word}` : `in ${number(nS)} of ${plural(denom, word)}`;
  if (!rows.length) return TRANSFERS.length ? "No passing biological insertion found" : "No putative insertion found";
  const k = V4_SCHEMA ? (MAIN_EV === "P1,P2" ? "confirmatory" : MAIN_DISP === "pass" ? "passing" : "sub-threshold") : (MAIN?.[0] === 3 ? "moderate" : MAIN?.[0] === 4 ? "low-support" : "putative");
  return `${number(rows.length)} ${k} ${rows.length === 1 ? "insertion" : "insertions"} ${where}${following ? " so far" : ""}`;
}
function datasetLine() {
  const part = (k, v) => h("div", h("dt", k), h("dd", v));
  const { sr: srSamples, lr: lrSamples, doneSr, doneLr } = sampleArms();
  const lrTot = lrSamples.length || addonsOf()?.longread?.target || 0;
  const dTot = DONOR_TOTAL || CONTIGS.length;
  const dTip = () => [DONOR.name, ...(DONOR_LIB_COUNTS ? Object.entries(DONOR_LIB_COUNTS).filter(([, n]) => n > 0).map(([k, n]) => `${number(n)} ${kindName(k)}`) : KINDS.map(k => `${number(CONTIGS.filter(c => c.kind === k).length)} ${kindName(k)}`))];
  const dDd = MULTI ? tipQ(`${number(dTot)} sequences`, dTip) : CONTIGS[0] ? tipOn(h("span.h-tip", { tabindex: "0" }, DONOR.name), () => donorHoverLines(CONTIGS[0].name)) : DONOR.name;
  const isEnr = Boolean(META.enriched || /\/out_enriched(\/|$)/.test(String(location.pathname ?? "")));
  const dsBase = META.dataset_title || META.dataset;
  const ds = dsBase ? `${dsBase}${isEnr ? " (offline add-on pass)" : ""}` : "";
  const cohTxt = META.cohort_target > 0
    ? `${number(doneSr + doneLr)} / ${number(META.cohort_target)} ${lrTot ? `samples (${number(srSamples.length)} short-read · ${number(lrTot)} HiFi/ONT)` : "WGS"}`
    : "";
  return h("dl.dataset", ds ? part("Dataset", ds) : null, cohTxt ? part("Cohort", cohTxt) : null, part("Donor", dDd), part("Host", tipQ(RECIP.name, recipientHoverLines)));
}

function viewInsertions(route) {
  const filter = filterFrom(route.query), root = h("div.stack");
  const subTxt = V4_SCHEMA
    ? (!(filter.disp || filter.ev) && MAIN_DISP === "sub_threshold" ? "No passing call found; showing Sub-threshold calls (Artifact & Decoy / Vector stay hidden)." : null)
    : (MAIN?.[0] === 3 ? "No Tier 1–2 call found; showing Tier 3 · Moderate calls."
      : MAIN?.[0] === 4 ? "No Tier 1–3 call found; showing Tier 4 · Low clean calls (Tier 5 · Blocked stays hidden)." : null);
  root.append(h("div.answer", h("h1", { id: "view-title", tabindex: "-1", "data-answer": count({}) }, headline()), datasetLine(),
    subTxt ? h("p.sub", subTxt) : null));
  const warn = notices({ overview: true });
  if (warn) root.append(warn);
  if (TRANSFERS.length) {
    root.append(filterBar(filter));
    const overview = overviewBlock(filter);
    if (overview) root.append(overview);
    if (!select({}).length && sameFilter(filter, {})) root.append(insertionsTable(filter)); // nothing worth listing: the empty table says what there is
    else root.append(h("section.stack-s", { "aria-label": "Putative insertions" }, listHead(filter), insertionsTable(filter)));
  } else root.append(insertionsTable(filter));
  return finish("Putative insertions", root, "insertions");
}

// ---------- Places where reads of both genomes gather but nothing counts as an insertion ----------

function viewPlaces(route) {
  const filter = filterFrom(route.query), rows = selectPlaces(filter), asked = conditions(filter), root = h("div.stack");
  root.append(pageHead("Excluded sites", `Multi-mapping ${HOST()}/donor clusters excluded from calls.`),
    h("div.listhead", h("p", { role: "status", "data-total": rows.length }, bold(number(rows.length)), ` ${rows.length === 1 ? "place" : "places"}`), asked.map(({ field, text }) => { const pill = h("a.pill", { href: placesHref(without(filter, field)), "aria-label": `Leave out the condition: ${text}` }, text, icon("x")); return field === "donor" && typeof pill?.addEventListener === "function" ? tipOn(pill, () => (filter.donor.length === 1 ? donorHoverLines(filter.donor[0]) : filter.donor.map(donorCommonName))) : pill; })),
    rows.length ? sortableTable([
      { key: "sample", label: "Sample", render: l => hTip(breakable(l.sample), () => sampleHoverLines(l.sample)), value: l => l.sample },
      { key: "chr", label: "Chr", render: l => hTip(breakable(l.chr), () => chrHoverLines(l.chr)), value: l => (CHROM.get(l.chr)?.index ?? 999) * 1e10 + l.start },
      { key: "start", label: "Start", numeric: true, render: l => number(l.start), value: l => l.start },
      { key: "end", label: "End", numeric: true, render: l => number(l.stop), value: l => l.stop },
      { key: "pairs", label: "Pairs", numeric: true, tip: ["Crossing read pairs", "Pairs whose reads together match host and donor DNA"], render: l => number(l.pairs), value: l => l.pairs },
      ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: l => (l.genes ? geneListTips(geneNames(l.genes), 3) : l.nearest ? sMuted("near ", hTip(l.nearest, () => geneHoverLines(l.nearest, { link: false }))) : sMuted(l.where === "intergenic" ? "between genes" : "unannotated")), value: l => l.genes || `~${l.nearest ?? ""}` }] : []),
      ...(MULTI ? [{ key: "donor", label: "Donor", render: l => tipOn(h("span", donorShortLabel(donorOfLocus(l))), () => donorHoverLines(donorOfLocus(l))), value: l => donorLabel(donorOfLocus(l)) }] : []),
      { key: "reads", label: "", render: l => h("a.see", { href: placeHref(l) }, "Reads") },
    ], rows, { id: "places", list: "places", initial: { key: "pairs", descending: true }, rowHref: placeHref, class: "cards", label: "Excluded sites" })
      : h("div", { "data-list": "places", "data-rows": 0 }, empty("No such place", h("p.ways", asked.length ? h("a.btn", { href: placesHref({}) }, "Show all of them") : h("a.btn", { href: listHref({}) }, "The putative insertions")))));
  return finish("Excluded sites", root, "insertions");
}
