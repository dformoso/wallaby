// 49-help: live, visual, plain-English Methods guide (#/help and #/methods).

const CDEF = { gap: 300, min_reads: 3, min_fragments: 2, min_types: 1, tolerance: 3, breakpoint_mapq: 20, min_clip: 5, min_clip_fragments: 3, merge_gap: 500, confident_split: 3, high_fragments: 5, resolved_share: 0.25, shown_pairs: 600, alpha: 0.05 };
const cVal = k => (finite(META.calling?.[k]) ? META.calling[k] : CDEF[k]);

// Exact port of wallaby/significance.py (log10_chains, needed).
function sigLog10(k, alone, G, r) {
  const rate = Math.max(alone, 1) / Math.max(G, 1), q = -Math.expm1(-rate * r);
  return Math.log10(Math.max(G, 1) * rate) - rate * r / Math.LN10 + (Math.max(k, 1) - 1) * Math.log10(Math.max(q, 1e-300));
}
function sigNeeded(alone, G, r, a) {
  const lim = Math.log10(Math.max(a, 1e-300));
  let k = 2;
  while (sigLog10(k, alone, G, r) >= lim && k < 100) k++;
  return k;
}

// Single dictionary covering engine warn(), sentinel.py, held, and CHECK_CAUTIONS.
const CAUTION_SPEC = [
  ["unresolved", "p", "w", "No split join; pairs only."],
  ["single_fragment", "p", "w", "One fragment only."],
  ["short_overhang", "p", "5", "Reach <35 bp (<30 unique)."],
  ["short_mates", "p", "5", "Too few counted pairs (≥30 bp mates)."],
  ["donor_absent", "p", "5", "Too few strong donor reads (fewer strong donor reads than locus count)."],
  ["held", "p", "w", "Raw P1–2 lowered by gate (incl. double-clipped host mates, NUMT, vectors). Reads kept."],
  ["lab_vector", "a", "5", "Lab vector, adapter, or plasmid backbone."],
  ["negative_control", "a", "5", "Negative-control decoy (archaea/synthetic)."],
  ["numt_paralog", "a", "5", "mtDNA hitting human NUMT pseudogene."],
  ["mitochondrial", "a", "5", "chrM/MT (not nuclear)."],
  ["unplaced_contig", "a", "5", "Unplaced/alt/decoy scaffold."],
  ["masked_patch", "a", "5", "Donor|host|donor inward patch."],
  ["clipped_mates", "a", "5", "Double-clipped unique host molecules."],
  ["short_n_donor", "a", "5", "<500 bp donor, ≥25% N / <150 non-N."],
  ["contig_unverified", "a", "5", "Assembled contig lacks full support."],
  ["long_homology_cap", "a", "5", "Microhomology >20 bp."],
  ["chimera_dup", "a", "5", "PCR dup (>4×) at 1 host start."],
  ["low_uniqueness", "a", "5", "<50% unique fragments."],
  ["known_human_te_site", "a", "5", "Inside RepeatMasker TE (shared/overlap)."],
  ["could_be_chance", "q", "4", "Within noise (E≥α)."],
  ["one_sided", "q", "w", "One end (L or R) only."],
  ["duplicates", "q", "w", "Reads >4× fragments."],
  ["strand_bias", "q", "w", "Strand skew (p<0.001)."],
  ["shared_donor_end", "q", "w", "Same donor base joins ≥2 host sites."],
  ["shared_junction", "q", "w", "Same join in multiple samples."],
  ["organism_background", "c", "5", "Kitome/reagent organism DNA."],
  ["flora_chimera_risk", "c", "w", "Expected flora present."],
  ["index_hop_veto", "c", "5", "≥10× higher in same-study/batch donor."],
  ["lab_tool_risk", "a", "w", "Lab TE tool (piggyBac/Tol2/SB)."],
  ["clipped_unverified", "p", "w", "Legacy locus lacks pre-cap clip stats."],
  ["weak_unverified", "p", "w", "Local donor depth cell missing."],
  ["ch_cancer_driver", "q", "w", "CH driver gene (excl. selection test)."],
  ["short_donor_overhang", "u", "u", "Donor reach <35 bp."],
  ["short_host_overhang", "u", "u", "Host reach <35 bp."],
  ["few_split_reads", "u", "u", "<10% split reads."],
  ["pairs_one_stretch", "u", "u", "Pairs clustered on one short stretch."],
  ["recurs_like_repeat", "u", "u", "Unresolved locus in ≥5 samples."],
  ["other_species", "u", "u", "Non-human TE (not lab tool)."],
  ["long_homology", "u", "u", ">10 shared bases at join."],
  ["wide_gap", "u", "u", "L/R joins >25 bp apart."],
];
const CAUTION_HELP = CAUTION_SPEC.map(([c, , , t]) => [c, t]);
const CG_NAME = { p: "Proof gates", a: "Artifact gate", q: "Evidence & noise", c: "Contamination", u: "Page checks" };
const SC_LBL = { 5: ["Blocks (Tier 5)", "bad"], 4: ["Low (Tier 4)", "warn"], w: ["Flag only", "muted"], u: ["Checklist", "muted"] };
const scLbl = sc => (V4_SCHEMA && sc === 5 ? ["Blocks Pass", "bad"] : V4_SCHEMA && sc === 4 ? ["Sub-threshold", "warn"] : SC_LBL[sc]);
const K_VAR = { virus: "k-virus", foreign_euk_te: "k-shared", bacterial_mge: "k-bact", euk_microbe_diet: "k-vec", human_te_control: "ok", negative_control: "k-ctrl", bacterial_te: "k-bact", shared_te: "k-shared", transposon: "k-bact", vector: "k-vec", control: "k-ctrl", donor: "edge" };
const K_KEYS = Object.keys(K_VAR), kLbl = k => (k === "donor" ? "Other" : KIND_NAMES[k] ?? k);

// Compact theme-aware SVG builder; short colour/class/anchor aliases keep SVG specs small.
const V_MAP = { h: "human", d: "donor", t: "tint", t2: "tint-2", hg: "human-ground", dg: "donor-ground", l2: "line-2", i3: "ink-3", e: "edge" };
const C_MAP = { b: "m-sb", s: "m-ss", n: "m-sm", p: "m-pt" }, A_MAP = { m: "middle", e: "end" };
const V = c => (!c || c === "none" || /^(#|rgb|var\(|color-mix)/.test(c) ? c : `var(--${V_MAP[c] ?? c})`);
const MX = (c, p = 20) => `color-mix(in srgb,var(--${V_MAP[c] ?? c}) ${p}%,var(--bg))`;
const DK = c => `color-mix(in srgb,var(--${V_MAP[c] ?? c}) 74%,#000)`;
function mD(w, hh, lbl, ops, cls = "", arrow = "") {
  const kids = [];
  if (arrow) kids.push(s("defs", null, s("marker", { id: arrow, viewBox: "0 0 8 8", refX: 7, refY: 4, markerWidth: 6, markerHeight: 6, orient: "auto" }, s("path", { d: "M0,1 L7,4 L0,7 Z", fill: "var(--edge)" }))));
  for (const op of ops) {
    if (!op) continue;
    if (!Array.isArray(op)) { kids.push(op); continue; }
    const [k, a, b, c, d, f, st, ex] = op;
    if (k === "r" || k === "bt") {
      kids.push(sRect(a, b, Math.max(0, c), Math.max(0, d), { rx: ex?.rx ?? 3, fill: V(f), ...(st ? { stroke: V(st) } : {}), ...ex }));
      if (k === "bt") kids.push(sText(a + c / 2, b + d * 0.66, ex?.tx ?? "", { class: C_MAP[ex?.tc] ?? ex?.tc ?? "m-sb", "text-anchor": "middle" }));
    }
    else if (k === "t") kids.push(sText(a, b, c, { class: C_MAP[d] ?? (d || "m-ss"), ...(f ? { "text-anchor": A_MAP[f] ?? f } : {}), ...st }));
    else if (k === "l") kids.push(sLine(a, b, c, d, { stroke: V(f || "e"), ...(st ? st : {}) }));
    else if (k === "c") kids.push(s("circle", { cx: a, cy: b, r: c, fill: V(d), ...f }));
    else if (k === "pl") { kids.push(sRect(a - c / 2, b, c, d, { rx: 2, fill: DK(f) }), s("text.m-pt", { x: a, y: b + d * 0.72, "text-anchor": "middle" }, st)); }
  }
  return s("svg", { class: `m-svg ${cls}`.trim(), viewBox: `0 0 ${w} ${hh}`, style: { maxWidth: `${Math.round(w * 1.08)}px` }, role: "img", "aria-label": lbl }, kids);
}
const mSec = (id, t, lead, ...k) => h("section.block.m-sec", { id, "aria-labelledby": `${id}-t` }, h("header.m-sh", h("h2", { id: `${id}-t` }, t), lead ? h("p.m-lead", lead) : null), k);
const mFold = (t, ...k) => h("details.m-fold", h("summary", t), h("div.m-fb", k));
const mPill = (t, c = "muted") => h("span", { class: `m-b ${c}` }, t);
const mJump = (id, t) => h("button.m-p", { onclick: () => $(id)?.scrollIntoView({ behavior: "smooth", block: "start" }) }, t);
const mLI = (b, t) => h("li", bold(b), t);
const mArr = id => ({ "stroke-width": 1.6, "marker-end": `url(#${id})` });
const mDash = { "stroke-dasharray": "3 2" };

const mTbl = (cols, rows, mapRow) => h("div.tablewrap", h("table.m-tbl",
  h("thead", h("tr", cols.map(c => (Array.isArray(c) ? h("th", { scope: "col", class: c[1] }, c[0]) : h("th", { scope: "col" }, c))))),
  h("tbody", rows.map(mapRow ?? (([a, ...rest]) => h("tr", h("th", { scope: "row" }, a), ...rest.map(x => h("td", x))))))));

function mStats() {
  const done = SAMPLES.filter(sp => stageOf(sp) === "done"), byKind = new Map(), gc = new Map(SAMPLE_GROUPS.map(g => [g.key, 0]));
  if (DONOR_LIB_COUNTS) {
    for (const [k, cnt] of Object.entries(DONOR_LIB_COUNTS)) byKind.set(k || "donor", Number(cnt) || 0);
  } else {
    for (const c of CONTIGS) byKind.set(c.kind || "donor", (byKind.get(c.kind || "donor") ?? 0) + 1);
  }
  let ungrp = 0;
  for (const sp of SAMPLES) { const k = SAMPLE_GROUP.get(sp.name) ?? ""; if (gc.has(k)) gc.set(k, gc.get(k) + 1); else ungrp++; }
  const ds = SAMPLES.map(sp => SAMPLE_DEPTH.get(sp.name)).filter(Boolean), dx = ds.map(x => x.x).filter(finite), d = dx.length ? median(dx) : null;
  const cautCounts = facetCounts({ tier: "all" }, "caution").counts;
  return { done, target: Math.max(SAMPLES.length, META.cohort_target || 0), donorTotal: DONOR_TOTAL || CONTIGS.length, byKind, gc, ungrp, medDepth: d != null ? formatDepthX({ x: d, exact: ds.length > 0 && ds.every(x => x.exact) }) : "", seq: sum(done, "sequenced"), touch: sum(done, "donor_pairs"), cross: sum(LOCI, "pairs"), held: TRANSFERS.filter(t => t.v.held > 0).length, t12: TRANSFERS.filter(t => t.v.tier === 1 || t.v.tier === 2).length, G: GENOME >= 2.5e9 ? GENOME : 3.1e9, cautCounts };
}

function mHero(m, host) {
  const kindOrder = [...K_KEYS.filter(k => (m.byKind.get(k) ?? 0) > 0), ...[...m.byKind.keys()].filter(k => (m.byKind.get(k) ?? 0) > 0 && !(k in K_VAR))];
  const srN = SAMPLES.filter(s => !isLrSample(s)).length, lrN = SAMPLES.length - srN, lrDone = m.done.filter(isLrSample).length;
  const tiles = [
    ["Host & library", GENOME ? `${host} · ${fixed(GENOME / 1e9, 2)} Gb` : host, `${META.library === "rna" ? "RNA-seq" : "WGS (DNA)"} · ${RECIP.chromosomes.length ? plural(RECIP.chromosomes.length, "contig") : "ref"}`],
    ["Donor panel", plural(m.donorTotal, "sequence"), MULTI || m.donorTotal > 1 ? kindOrder.map(k => `${number(m.byKind.get(k) ?? 0)} ${kindName(k).toLowerCase()}`).join(", ") : `${DONOR.name} (${distance(DONOR.length)})`],
    ["Cohort", `${number(m.done.length)} / ${number(m.target)}`, lrN ? `${number(srN)} short-read + ${number(lrN)} HiFi/ONT${lrDone ? ` (${number(lrDone)} LR done)` : ""}` : m.target > SAMPLES.length ? `${number(SAMPLES.length)} in batch` : plural(SAMPLES.length, "sample")],
    ["Median depth", m.medDepth || (META.library === "rna" ? "RNA-seq" : "pending"), m.medDepth ? "reported / read len / est." : "pending reads"],
  ];
  const nav = [["m-pipe", "Pipeline"], ["m-donors", "Donors"], ["m-reads", "Reads"], ["m-flanks", "1 vs 2 ends"], ["m-chance", "Chance"], ["m-tiers", V4_SCHEMA ? "2-Axis" : "Levels"], ["m-traps", "8 traps"], ["m-te", "TE scars"], ["m-addons", "Add-ons"], ["m-longread", "5mC & archive"], ["m-ageing", "Ageing test"], ["m-groups", "Groups & depth"], ["m-thr", "Thresholds"], ["m-caut", "Cautions"], ["m-words", "Glossary"], ["keys", "Keys"]];
  return [h("div.m-ctx", { role: "region", "aria-label": "Live run context" }, tiles.map(([k, v, d]) => h("div.m-tile", h("span.m-tk", k), h("b.m-tv", v), h("small.m-td", d)))), h("nav.m-nav", { "aria-label": "Methods sections" }, nav.map(([id, t]) => mJump(id, t)))];
}

function mPipe(m, host) {
  const st = [["1. Fetch/stream", "SRA or FASTQ", "aria2c · 250 MB slices", "t", "l2"], ["2. K-mer gate", "CPU / CUDA GPU", "Drops ~99% non-donor", "t", "l2"], ["3. Quality trim (fastp)", "Adapters, poly-G, Q20", "min length 10 bp", "t", "l2"], ["4. Donor align", "bwa mem (-T 20)", "+500 bp circ. pad", "dg", "d"], ["5. Host align", `→ ${short(host, 8)}`, "bwa mem · hg38 no-EBV", "hg", "h"], ["6. Call & grade", "E-value + proof", V4_SCHEMA ? "Gate · 2-axis" : "Gate · 5 tiers", "t2", "e"]];
  const flow = mD(920, 108, "6-stage pipeline flowchart", st.flatMap(([a, b, c, bg, bd], i) => { const x = 8 + i * 152; return [["r", x, 12, 136, 82, bg, bd, { rx: 8 }], ["t", x + 68, 38, a, "b", "m"], ["t", x + 68, 58, b, "s", "m"], ["t", x + 68, 76, c, "n", "m"], i < 5 ? ["l", x + 138, 53, x + 150, 53, "e", mArr("ma-p")] : null]; }), "", "ma-p");
  const rows = [["Sequenced pairs", m.seq, "i3"], ["Donor-touching pairs", m.touch, "d"], ["Crossing pairs (in loci)", m.cross, "h"], ["Candidate loci", LOCI.length, "t4"], ["Merged transfers", TRANSFERS.length, "t3"], ["Held back (gate/proof)", m.held, "warn"], [V4_SCHEMA ? "Pass · P1–2 (high confidence)" : "Tier 1–2 (Complete + Strong)", m.t12, "t1"]];
  const lmax = Math.log10(Math.max(1, ...rows.map(r => r[1])) + 1);
  const funnel = mD(760, 224, "Log-scale cohort filtering funnel", [...rows.flatMap(([l, v, col], i) => { const y = 10 + i * 29; return [["t", 192, y + 16, l, "s", "e"], ["r", 204, y + 3, 410, 18, "t", "", { rx: 4 }], ["r", 204, y + 3, v > 0 ? Math.max(8, Math.log10(v + 1) / lmax * 410) : 4, 18, col, "", { rx: 4, opacity: v > 0 ? 0.9 : 0.3 }], ["t", 624, y + 16, v > 0 ? number(v) : m.done.length ? "0" : "0 (pending)", "m-sb m-num"]]; }), ["t", 204, 219, "Log₁₀ bar scale (0 → billions)", "n"]]);
  return mSec("m-pipe", "1. How reads flow through Wallaby", "Only pairs sharing a k-mer with the donor library reach the human aligner, keeping screening fast without losing real junctions.", flow,
    h("h3.m-sub", m.done.length ? `Live filtering funnel (${plural(m.done.length, "finished sample")})` : "Live filtering funnel (waiting for finished samples)"), funnel,
    h("div.m-row", h("span.muted.small", "Live lists:"),
      h("span.m-kv", "Merged: ", tally({ tier: "all" }, n => `${number(n)} all`, { none: "0" })),
      h("span.m-kv", "Held back: ", tallyLink(m.cautCounts.get("held") ?? 0, { caution: "held", tier: "all" }, n => `${number(n)} held`, { none: "0" })),
      GRADED ? h("span.m-kv", V4_SCHEMA ? "Pass · P1–2: " : "Tier 1–2: ", tally({ tier: "1,2" }, n => `${number(n)} calls`, { none: "0" })) : null),
    mFold("Exact stage parameters, tools & reference", h("ul.plain.small",
      mLI("Fetch/stream: ", "SRA fallback if ENA <1.5 MB/s; 250 MB slices (≥200k spots)."),
      mLI("K-mer gate: ", "auto_seed k∈[15,31] (≤0.5% FP), Bloom + exact table (CPU/CUDA)."),
      mLI("fastp: ", "200k-read probe; trims adapters, poly-G, Q3, Q20 window, min 10 bp."),
      mLI("Align: ", "bwa mem (donor/host), minimap2 -ax sr (keeps unusual reads + 1-kb depth in CRAM), minimap2 (LR); hg38 no-EBV, GENCODE v50."),
      mLI("Filter & reads: ", `5 bp–10 kb, GC 10–90%, Q≥20, DUST≤7; keeps ${V4_SCHEMA ? "P1–2, Pass, clonal Ambiguous & held" : "Tier 1–2/held"} + 300 others (≤600/locus).`),
      mLI("Add-ons: ", "saved CRAMs run ref-free assembly, background screen & re-ranking."))));
}

function mDonors(m) {
  const present = K_KEYS.filter(k => (m.byKind.get(k) ?? 0) > 0), tot = Math.max(1, m.donorTotal);
  let ax = 20;
  const segs = present.map(k => { const n = m.byKind.get(k) ?? 0, w = (n / tot) * 720, x = ax, txt = number(n), pw = Math.max(24, txt.length * 7 + 12); ax += w; return { lbl: kLbl(k), v: K_VAR[k], n, x, w, txt, pw }; });
  const cat = mD(760, 72, "Donor library counts by category", [["t", 20, 19, `${plural(m.donorTotal, "donor sequence")} in this run`, "b"], ...(segs.length ? segs.flatMap(g => [["r", g.x, 28, Math.max(1, g.w - 1.5), 22, g.v], g.w >= g.pw + 6 ? ["r", g.x + g.w / 2 - g.pw / 2, 32, g.pw, 14, "rgb(0 0 0 / 0.56)"] : null, g.w >= g.pw + 6 ? ["t", g.x + g.w / 2, 42.5, g.txt, "p", "m"] : null]) : [["bt", 20, 28, 720, 22, "l2", "", { tx: "No donor contigs", tc: "s" }]]), ["t", 20, 65, "Exact counts and shares shown in the legend below.", "n"]]);
  const ds = { "stroke-dasharray": "3 2", tx: "NNNNNN", tc: "m-sb m-mono-svg" };
  const mask = mD(760, 162, "Shared 25-mer masking schematic", [
    ["t", 20, 20, "Strict kinds (virus, bacterial MGE, foreign TE, negative control) — 0 shared 25-mers", "b"],
    ["r", 20, 30, 290, 26, "dg", "d", { rx: 4 }], ["bt", 128, 30, 74, 26, "hg", "h", { tx: "25-mer" }], ["t", 74, 47, "unique", "s", "m"], ["t", 256, 47, "unique", "s", "m"],
    ["l", 322, 43, 368, 43, "e", mArr("ma-m")],
    ["r", 380, 30, 356, 26, "dg", "d", { rx: 4 }], ["bt", 508, 30, 86, 26, "t2", "e", ds], ["t", 444, 47, "unique", "s", "m"], ["t", 666, 47, "unique", "s", "m"],
    ["t", 20, 92, "Human TE control / shared TEs — keeps unique/low-copy bases for RepeatMasker scoring", "b"],
    ["r", 20, 102, 290, 26, MX("k-shared", 16), "k-shared", { rx: 4 }], ["bt", 72, 102, 82, 26, "hg", "h", { tx: "dust / 25-mer", tc: "s" }], ["bt", 190, 102, 76, 26, MX("k-shared", 28), "k-shared", { tx: "low-copy", tc: "s" }],
    ["l", 322, 115, 368, 115, "e", mArr("ma-m")],
    ["r", 380, 102, 356, 26, MX("k-shared", 16), "k-shared", { rx: 4 }], ["bt", 436, 102, 86, 26, "t2", "e", ds], ["bt", 584, 102, 104, 26, MX("ok", 20), "ok", { tx: "kept & scored" }],
    ["t", 20, 152, "Refs: hg38 + hs1, mammalian Dfam 4.0, GENCODE v50 CDS; k = 25, SDUST ≥ 2.0.", "n"],
  ], "", "ma-m");
  return mSec("m-donors", "2. Donor panel & shared 25-mer masking", "Human-like stretches inside viruses, vectors, and bacterial MGEs are masked to N so human DNA cannot mimic donor DNA.", cat,
    h("div.m-row", present.map(k => { const n = m.byKind.get(k) ?? 0; return h("span.m-leg", h("i.m-dot", { style: { background: V(K_VAR[k]) } }), `${kLbl(k)}: `, bold(number(n)), ` (${percent(n / tot)})`); })),
    mask, mFold("Masking drop thresholds & 3-layer firewall", h("ul.plain.small",
      mLI("3-layer non-viral firewall (screen_v5): ", "poly-A/T (≥10 bp) + SDUST ≥2, 25-mers vs hg38+hs1, 150 bp bwa -T 30 vs hg38/Dfam/CDS; drops non-viral >50% masked."),
      mLI("Human TE / shared TEs: ", "keeps low-copy sequence for RepeatMasker scoring."),
      mLI("Legacy screen_v3: ", "exempted <50-copy shared TEs; dropped >2% virus/vector or >70% masked."))));
}

function mReads() {
  const svg = mD(820, 322, "Read evidence types, PCR dedup, and diploid 30x WGS bar", [
    ["l", 368, 14, 368, 222, "i3", { "stroke-width": 1.4, "stroke-dasharray": "4 3" }], ["t", 368, 11, "join", "n", "m"],
    ["t", 18, 34, "Chimeric (split) read", "b"], ["t", 18, 50, "Exact base proof", "n"],
    ["r", 256, 28, 112, 18, "h"], ["pl", 312, 28, 50, 18, "h", "56 bp"], ["r", 368, 28, 188, 18, "d"], ["pl", 462, 28, 50, 18, "d", "94 bp"], ["t", 572, 41, "≥35 bp reach · ≥30 bp clear"],
    ["t", 18, 88, "Hybrid pair", "b"], ["t", 18, 104, "Spanning evidence", "n"],
    ["r", 216, 82, 124, 18, "h"], ["pl", 278, 82, 54, 18, "h", "150 bp"], ["l", 340, 91, 410, 91, "i3", { "stroke-width": 1.8 }], ["r", 410, 82, 124, 18, "d"], ["pl", 472, 82, 54, 18, "d", "150 bp"], ["t", 572, 95, "≥30 bp each mate · unique host"],
    ["t", 18, 142, "Clipped reads", "b"], ["t", 18, 158, "Hints at host break", "n"],
    ["r", 240, 136, 128, 18, "h"], ["pl", 304, 136, 48, 18, "h", "82 bp"], ["bt", 368, 136, 36, 18, "t2", "e", { ...mDash, tx: "clip", tc: "n" }], ["t", 572, 149, "≥5 bp clip · ≥3 frags"],
    ["t", 18, 198, "PCR duplicate collapse", "b"], ["t", 18, 214, "Exact copies count ×1", "n"],
    ...[182, 190, 198].flatMap(y => [["r", 228, y, 80, 7, "h", "", { rx: 2, opacity: 0.45 }], ["l", 308, y + 3.5, 344, y + 3.5, "i3", { opacity: 0.5 }], ["r", 344, y, 72, 7, "d", "", { rx: 2, opacity: 0.45 }]]),
    ["l", 426, 194, 466, 194, "e", mArr("ma-r")], ["r", 478, 185, 62, 18, "h"], ["r", 540, 185, 58, 18, "d"], ["bt", 606, 186, 34, 16, "bg", "i3", { rx: 8, tx: "×3" }], ["t", 650, 198, "1 molecule"],
    ["l", 18, 234, 802, 234, "line"],
    ["t", 18, 256, "Diploid ~30× WGS — heterozygous insertions yield ~12–18× junction fragments", "b"],
    ["t", 18, 280, "Allele 1 (reference)"], ["r", 188, 267, 442, 18, "h", "", { rx: 4, opacity: 0.85 }], ["pl", 409, 267, 152, 18, "h", "no insertion (~15× reads)"],
    ["t", 18, 306, "Allele 2 (inserted)"], ["r", 188, 293, 165, 18, "h", "", { rx: 4 }], ["r", 353, 293, 112, 18, "d"], ["r", 465, 293, 165, 18, "h", "", { rx: 4 }], ["pl", 409, 293, 50, 18, "d", "donor"], ["t", 642, 306, "~12–18× junction frags", "b"],
  ], "", "ma-r");
  return mSec("m-reads", "3. How reads prove an insertion", "Three read patterns establish evidence; exact PCR copies collapse so one molecule counts once.", svg,
    mFold("Exact PCR dedup keys & evidence rules", h("ul.plain.small",
      mLI("Molecule key: ", "sorted (chrom, strand, 5') across both mates; copies count ×1."),
      mLI("Rules: ", "min_seg=20, max_ov=30, max_gap=5, min_uniq=15, min_map=30, mapq=20."))));
}

function mFlanks() {
  const cs = cVal("confident_split"), hf = cVal("high_fragments");
  const t12 = TRANSFERS.filter(t => t.v.tier === 1 || t.v.tier === 2), dual = t12.filter(t => t.both_flanks).length, single = t12.length - dual;
  const fk = c => ({ style: { fill: V(c) } }), os = () => h("code.mono", "one_sided"), tsd = x => ["bt", x, 74, 32, 22, DK("h"), "ok", { tx: "TSD", tc: "p", "stroke-width": 1.8 }];
  const hm = (x, w) => [["r", x, 74, w, 22, "h"], ["pl", x + w / 2, 76, 48, 18, "h", "Human"]];
  const jn = (x, c, lbl) => [["l", x, 50, x, 112, c, mDash], ["t", x, 45, lbl, "n", "m", fk(c)]];
  const svg = mD(820, 178, "Dual-sided versus single-sided insertion junctions", [
    ["r", 14, 10, 386, 158, "t", "ok", { rx: 10 }], ["t", 207, 30, "Dual-sided (both ends found)", "b", "m", fk("ok")],
    ...hm(30, 72), tsd(104), ["bt", 138, 71, 138, 28, "dg", "d", { tx: "Donor" }], tsd(278), ...hm(312, 72),
    ...jn(137, "ok", "L"), ...jn(277, "ok", "R"), ["l", 137, 114, 277, 114, "ok"],
    ["t", 207, 130, "L & R ≤500 bp on host (ideally ≤25 bp gap)", "s", "m"], ["t", 207, 148, "Same donor contig · exact ends + TSD scar", "n", "m"],
    ["r", 420, 10, 386, 158, "t", "warn", { rx: 10 }], ["t", 613, 30, "Single-sided (one end found)", "b", "m", fk("warn")],
    ...hm(436, 96), ["bt", 534, 71, 134, 28, "dg", "d", { tx: "Donor" }], ["bt", 670, 74, 120, 22, "t2", "warn", { ...mDash, tx: "end not found", tc: "s" }],
    ...jn(533, "ok", "L"), ...jn(669, "warn", "?"),
    ["t", 613, 130, "Only one join resolved within 500 bp on host", "s", "m"], ["t", 613, 148, "Deletion/rearrangement >500 bp, repeat, or low cov.", "n", "m"],
  ]);
  const t2 = V4_SCHEMA ? "P2" : "Tier 2", t1 = V4_SCHEMA ? "P1" : "Tier 1", t3 = V4_SCHEMA ? "P3" : "Tier 3";
  const rows = [
    ["What it means", "L (Human → Donor) and R (Donor → Human) joins (≥35 bp, ≥30 clear) ≤500 bp apart on one donor contig.", "One proven join within that 500 bp window."],
    ["Strength of evidence", "Stronger proof — fixes span, host gap, and TSD scar.", "Real when strong; thin single-end joins are easier to mimic."],
    [`Bar to reach ${t2}`, `≥${number(cs)} frags (≥2 split/end) + ≥1 pair (+TSD/ends or clean NHEJ for ${t1}).`, ["≥", bold(number(hf)), " frags (≥2 split) ", bold("and"), ` ≥2 pairs (else ${t3}).`]],
    [`${V4_SCHEMA ? "Grade" : "Tier"} impact & strand bias`, "Host-gap (≤25 bp) and strand_bias (n≥6) apply.", ["Host-gap n/a; ", os(), " is info-only; strand_bias skipped."]],
    ["TE / retrovirus scars", "Can confirm both outer ends + TSD.", "One outer end only; TSD needs both."],
    ["Common causes", "Clean integration (HAdV-5, HIV-1, cut-and-paste TE).", "Deletion >500 bp (HeLa HPV18/KSHV), repeat, or low cov."],
  ];
  return mSec("m-flanks", "4. Single-sided vs. dual-sided insertions", `Both ends give stronger proof; strong single-sided joins reach ${t2} (${t1} needs TSD+ends, clean NHEJ, or ≥2 long reads).`, svg,
    mTbl(["Aspect", "Dual-sided (both ends)", "Single-sided (one end)"], rows),
    h("div.m-card", h("h3", "Why single-sided doesn't hurt the checklist score"),
      h("ul.ev-bullets.small",
        h("li", bold("Real biology: "), "viral deletions often exceed 500 bp."),
        h("li", bold(`Higher ${t2} bar: `), `≥${number(hf)} frags + ≥2 pairs single-sided vs ≥${number(cs)} frags + ≥1 pair dual-sided.`),
        h("li", bold("Neutral host-gap: "), bold("n/a"), ", plus ", os(), " badge."))),
    h("div.m-row", h("span.m-kv", `In this run (${V4_SCHEMA ? "Pass · P1–2" : "Tier 1–2"}): ${number(dual)} dual-sided · ${number(single)} single-sided`)));
}

function mChance(m) {
  const G = m.G, r = cVal("gap") + 150, a = cVal("alpha"), px = 62, py = 24, pw = 668, ph = 186;
  const xOf = v => px + (clamp(Math.log10(Math.max(v, 10)), 1, 6) - 1) / 5 * pw;
  const yMax = Math.max(10, Math.ceil(Math.max(10, sigNeeded(1e6, G, r, a)) / 2) * 2), yOf = k => py + ph - clamp(k - 1, 0, yMax - 1) / (yMax - 1) * ph;
  const pts = []; let prev = null;
  for (let i = 0; i <= 150; i++) { const n = Math.round(10 ** (1 + i / 30)), k = sigNeeded(n, G, r, a), x = xOf(n); if (prev != null && k !== prev) pts.push(`${fixed(x, 1)},${fixed(yOf(prev), 1)}`); pts.push(`${fixed(x, 1)},${fixed(yOf(k), 1)}`); prev = k; }
  const cross = []; let last = sigNeeded(1, G, r, a);
  for (let e = 1; e < 6; e += 0.02) { const n = Math.round(10 ** e), k = sigNeeded(n, G, r, a); if (k > last && k <= 6) { let lo = Math.max(1, Math.round(10 ** (e - 0.02))), hi = n; while (lo < hi) { const mid = (lo + hi) >> 1; if (sigNeeded(mid, G, r, a) >= k) hi = mid; else lo = mid + 1; } cross.push([lo, k]); last = k; } }
  const dots = m.done.filter(sp => finite(sp.alone) && sp.alone >= 0).map((sp, i) => { const k = sigNeeded(sp.alone, G, r, a); return tipOn(s("circle.m-dot-h", { cx: fixed(xOf(sp.alone), 1), cy: fixed(yOf(k) + ((i % 3) - 1) * 4, 1), r: 4.5, fill: "var(--donor)", stroke: "var(--bg)", "stroke-width": 1.4 }), () => [sp.name, `${number(sp.alone)} stray fragments`, `needs ≥${k} for E < ${a}`]); });
  const ys = Array.from({ length: Math.floor((yMax - 2) / (yMax > 12 ? 2 : 1)) + 1 }, (_, i) => 2 + i * (yMax > 12 ? 2 : 1));
  const svg = mD(760, 256, `Minimum fragments for E < ${a} vs sample noise`, [
    s("polygon", { points: `${px},${py} ${pts.join(" ")} ${px + pw},${py}`, fill: "var(--ok)", opacity: 0.1 }),
    ...ys.flatMap(k => [["l", px, yOf(k), px + pw, yOf(k), "line"], ["t", px - 10, yOf(k) + 4, String(k), "m-sm m-num", "e"]]),
    ...[[10, "10"], [100, "100"], [1e3, "1k"], [1e4, "10k"], [1e5, "100k"], [1e6, "1M"]].flatMap(([v, l]) => [["l", xOf(v), py, xOf(v), py + ph, "line"], ["t", xOf(v), py + ph + 17, l, "m-sm m-num", "m"]]),
    ["l", px, py + ph, px + pw, py + ph], ["l", px, py, px, py + ph],
    s("polyline", { points: pts.join(" "), fill: "none", stroke: "var(--t1)", "stroke-width": 2.3 }),
    ...cross.flatMap(([n, k]) => [["c", xOf(n), yOf(k), 3.5, "t1"], ["t", xOf(n) + 5, yOf(k) - 7, `${number(n)} → ${k}`, "m-ss m-num"]]),
    ...dots,
    ["t", px + pw - 8, py + 18, `Pass zone (E < ${a})`, "b", "e", { style: { fill: "var(--ok)" } }],
    ["t", px + pw / 2, 245, "Sample noise: stray fragments landing alone (log₁₀)", "s", "m"],
    ["t", 16, py + ph / 2, "Min frags", "s", "m", { transform: `rotate(-90 16 ${py + ph / 2})` }],
  ]);
  return mSec("m-chance", "5. Significance & chance math", "Wallaby separates random matches inside one read from random stray fragments colliding at one place.",
    h("div.m-two",
      h("div.m-card", h("h3", "1. Inside one read"), h("p.small", "Chance rate 2L/4ᵃ. For a 9 kb donor in 300 M reads, 20 bp hits ~10 reads; 24 bp hits ~0.04. Independent fragments must agree at one base.")),
      h("div.m-card", h("h3", "2. At one place"), h("p.small", "Noise λ = max(alone, 1) / G. Threshold k rises logarithmically with stray fragments, staying sensitive in infected samples."))),
    svg, pNote(dots.length ? `Orange dots show ${plural(dots.length, "finished sample")} with stray-fragment counts.` : "No finished samples report stray-fragment noise yet; curve uses this run's G, reach, and α."),
    mFold("Exact equations", h("ul.plain.small",
      mLI("Single: ", `reach = gap+150 = ${number(r)} bp. E(k) = G·λ·e^(−λr)·q^(k−1), q = 1−e^(−λr), cutoff log₁₀(α) = ${fixed(Math.log10(a), 3)}.`),
      mLI("Joint: ", "log₁₀(E) = log₁₀(G/r) + Σ fᵢ·log₁₀(1−e^(−rateᵢ·r)). Chance cannot rule out repeats/homology — the artifact gate does."))));
}

function mTiers() {
  const svg = mD(860, 210, "Automated 2-Axis Evidence Grade × Disposition model", [
    ["r", 10, 14, 240, 182, "t", "t1", { rx: 8 }],
    ["t", 130, 36, "Axis 1 · Physical Grade", "b", "m"],
    ["t", 130, 52, "donor-label & noise-blind", "n", "m"],
    ...[["P1a/b", 66, "t1", "Complete (TE scar/NHEJ/2+LR)"], ["P2", 100, "t2", "Strong (2-end/5f+2p/1LR)"], ["P3", 134, "t3", "Moderate (3f/2s+1p/5p/asm)"], ["P4", 168, "t4", "Low (sparse / <35 bp)"]].flatMap(([g, y, c, d]) => [
      ["r", 22, y, 216, 26, "bg", c, { rx: 5 }], ["t", 30, y + 17, `${g} · ${d}`, "s"],
    ]),
    ["l", 250, 105, 290, 105, "e", mArr("ma-t")], ["t", 270, 96, "×", "b", "m"],
    ["r", 294, 14, 556, 182, "t", "l2", { rx: 8 }],
    ["t", 572, 36, "Axis 2 · 6 Automated Final Verdicts (MECE, zero manual review)", "b", "m"],
    ...[["Decoy / Vector", 62, 308, "bad", "Vector / neg ctrl / index-hop / kitome"], ["Compartment", 62, 582, "t2", "chrM / NUMT / human TE / chrEBV"],
      ["Artifact", 108, 308, "t5", "Weak donor / clipped / patch / ≥3-study repeat"], ["Ambiguous", 108, 582, "warn", "Multi-map / <80 bp donor / absent"],
      ["Sub-threshold", 154, 308, "e", "Clean P4 sparse or E ≥ α"], ["Pass (P1–P3)", 154, 582, "ok", "Proven nuclear integration"],
    ].flatMap(([lbl, y, x, c, d]) => [
      ["r", x, y, 256, 36, "bg", c, { rx: 6, "stroke-width": 1.6 }],
      ["t", x + 10, y + 15, lbl, "b"], ["t", x + 10, y + 29, d, "n"],
    ]),
  ], "", "ma-t");
  return mSec("m-tiers", "6. Automated 2-Axis classification (zero manual review)", "Every call gets a physical Evidence Grade (P1–P4) and a final automated Verdict in strict priority order. Pass holds P1–P3 and opens by default.", svg,
    mTbl(["Grade", "Physical rule"], EV_ORDER, g => h("tr", h("th", { scope: "row" }, EV_DEF[g][0]), h("td", EV_DEF[g][1]))),
    mTbl(["Verdict", "Final policy rule"], DISP_ORDER, d => h("tr", h("th", { scope: "row" }, dispMark(d), " ", DISP_DEF[d][0]), h("td", DISP_DEF[d][1]))),
    h("p.small.muted", bold("5 false-positive guards: "), "kitome/index-hop, >4× dup/>20 bp MH, NUMT/chrM/repeat/vector, unverified contigs, mammalian 5mC & Hi-C."));
}

function mAddons() {
  const px = 54, py = 20, pw = 660, ph = 132, xOf = i => px + i * (pw / 4), yOf = p => py + ph - (p / 100) * ph;
  const pts = [[0, "5% VAF", 0.4, 8.2], [1, "10% VAF", 5.4, 32.7], [2, "20% VAF", 37.7, 76.6], [3, "30% VAF", 72.1, 94.0], [4, "50% clonal", 97.2, 99.6]];
  const poly = idx => pts.map(([i, , a, b]) => `${xOf(i).toFixed(0)},${yOf(idx ? b : a).toFixed(1)}`).join(" ");
  const svg = mD(760, 190, "Bulk 37.3x WGS sensitivity vs clonal founding heterozygous insertion", [
    ...[0, 25, 50, 75, 100].flatMap(p => [["l", px, yOf(p), px + pw, yOf(p), "line"], ["t", px - 8, yOf(p) + 4, `${p}%`, "m-sm m-num", "e"]]),
    s("polyline", { points: poly(1), fill: "none", stroke: "var(--t2)", "stroke-width": 2, "stroke-dasharray": "4 2" }),
    s("polyline", { points: poly(0), fill: "none", stroke: "var(--t1)", "stroke-width": 2.4 }),
    ...pts.flatMap(([i, lbl, t1, t2]) => [["c", xOf(i), yOf(t1), 4, "t1"], ["t", xOf(i), yOf(t1) - 8, `${t1}%`, "m-ss m-num", "m"], ["c", xOf(i), yOf(t2), 3.2, "t2"], ["t", xOf(i), py + ph + 20, lbl, "s", "m"]]),
    ["t", px + 8, py + 14, "Solid: ≥5 split (high support) · Dashed: ≥3 split (moderate support)", "n"],
  ]);
  const rows = [
    ["Clonal & long reads", "Clonal/organoid/crypt colonies (het ~50% VAF; WGA flagged) + HiFi/ONT Q20+ single-molecule reads."],
    ["Tissue & intracellular", "Mucosal & intracellular WGS, plus cell-line subclones & tumor–normal WGS."],
    ["Ref-free saved archives", "Scans saved archives per chrom (TSD/del −25 to +30 bp, mate-bridges >~200 bp gaps, low-complexity mask) and classifies contigs by MMseqs2."],
    ["Phage, IS & chrM", `Phage/ICE/composite screening with IS/phage edge profiles (≥100 Mb panel shifts auto_seed to k=22). ${V4_SCHEMA ? "chrM calls route to Compartment (Section 6)." : "chrM calls block to Tier 5 (Section 6)."}`],
    ["5mC & Hi-C", "Strict mammalian 5mC CpG (no 6mA/4mC, CpG-island-masked) + optional cis Hi-C hook. Background screening feeds re-ranking."],
  ];
  return mSec("m-addons", "Cross-species transposon add-ons & clonality math", "At 37.3× bulk WGS (150 bp, ≥35 bp overhangs), rare somatic jumps are mostly invisible unless sampled clonally or with long reads.", svg,
    mTbl(["Limitation", "Plain-English upgrade"], rows));
}

function mLongRead() {
  const ticks = [42, 74, 108, 146, 290, 326, 360, 412, 466, 610, 646, 682, 720];
  const svg = mD(760, 126, "Single-molecule host-insert-host read with 5mC CpG concordance vs unmethylated contaminant", [
    ["t", 16, 22, "Real integrated DNA — single molecule spans both flanks, 5mC CpG stripe matches flanking host", "b"],
    ["r", 16, 34, 228, 22, "h"], ["r", 244, 34, 272, 22, "d"], ["r", 516, 34, 228, 22, "h"],
    ["pl", 130, 34, 60, 18, "h", "host L"], ["pl", 380, 34, 84, 18, "d", "insert (5mC)"], ["pl", 630, 34, 60, 18, "h", "host R"],
    ["r", 17, 51, 726, 4, "", "", { class: "lr-cpg-bg" }],
    ...ticks.map(x => ["l", x, 51, x, 55, "", { stroke: "var(--ok)", "stroke-width": 2.2 }]),
    ["t", 16, 82, "Unmethylated contaminant / bacterial 6mA — skipped or discordant (CpG-island-masked loci marked ?)", "s"],
    ["r", 16, 94, 228, 20, "h"], ["r", 244, 94, 272, 20, "d", "", { opacity: 0.45 }], ["r", 516, 94, 228, 20, "h"],
    ["r", 17, 109, 726, 4, "", "", { class: "lr-cpg-bg" }],
    ...[42, 74, 108, 146, 610, 646, 682, 720].map(x => ["l", x, 109, x, 113, "", { stroke: "var(--ok)", "stroke-width": 2.2 }]),
    ...[290, 326, 360, 412, 466].map(x => ["l", x, 109, x, 113, "", { stroke: "var(--ink-3)", "stroke-width": 2.2 }]),
  ]);
  const rows = [
    ["Saved archives keep", "Both primary mates if either is unmapped, split, discordant, end-clipped ≥8 bp (≥5 bp MAPQ=0), indel ≥3 bp, or NM>3.5%."],
    ["Saved archives drop", "Post-trim Q-scores, original read names, extra secondary records, and clean ref-spanning pairs."],
    ["Long-read alignment", "HiFi & ONT minimap2 (-Y -y --secondary=no -M 0.8) keeps 5mC/duplex tags, calls 50 bp–25 kb CIGAR-I/SA inserts (+MMseqs2), archives ROI BAMs."],
  ];
  return mSec("m-longread", "5mC methylation & saved CRAM archives", "Uninterrupted host→insert→host reads with strict mammalian 5mC CpG scoring (bacterial 6mA/4mC dropped) and selective archive retention.", svg,
    mTbl(["Topic", "What Wallaby stores, checks & enforces"], rows));
}

function mAgeing() {
  const flow = mD(860, 148, "Four-step ageing pipeline: calibration, Q-A accumulation, Q-B impact, full audit", [
    ["r", 12, 16, 184, 58, "t", "ok", { rx: 8 }], ["t", 104, 41, "1. Assay & Funnel", "b", "m"], ["t", 104, 59, V4_SCHEMA ? "Controls · TE recall · Pass P1–2 k" : "Controls · TE recall · T1–2 k", "n", "m"],
    ["l", 196, 45, 224, 45, "e", mArr("ma-ag")],
    ["r", 228, 16, 184, 58, "hg", "h", { rx: 8 }], ["t", 320, 41, "2. Q-A: Rise?", "b", "m"], ["t", 320, 59, "Trend score · Age-70 & 60+", "n", "m"],
    ["l", 412, 45, 440, 45, "e", mArr("ma-ag")],
    ["r", 444, 16, 184, 58, "dg", "d", { rx: 8 }], ["t", 536, 41, "3. Q-B: Impact?", "b", "m"], ["t", 536, 59, "Effect ruler · LOEUF · Bulk", "n", "m"],
    ["l", 628, 45, 656, 45, "e", mArr("ma-ag")],
    ["r", 660, 16, 186, 58, "t2", "l2", { rx: 8 }], ["t", 753, 41, "4. Full Audit", "b", "m"], ["t", 753, 59, V4_SCHEMA ? "All verdicts matrix & strata" : "Tiers 1–5 matrix & strata", "n", "m"],
    ["r", 12, 96, 260, 38, "t", "k-virus", { rx: 8, "stroke-dasharray": "4 2" }], ["t", 142, 119, "Viruses → positive baseline", "s", "m"],
    ["r", 296, 96, 268, 38, "t", "k-ctrl", { rx: 8, "stroke-dasharray": "4 2" }], ["t", 430, 119, "Neg. controls → label-blind alarm", "s", "m"],
    ["r", 588, 96, 258, 38, "t", "e", { rx: 8, "stroke-dasharray": "4 2" }], ["t", 717, 119, "Bulk WGS → Ageing Sec 3", "s", "m"],
  ], "", "ma-ag");
  const rows = [
    [V4_SCHEMA ? "Strict lock & V4 verdicts" : "Strict lock & MECE tiers", `Only ${V4_SCHEMA ? "Pass · P1–P2" : "Tier 1 · Complete and Tier 2 · Strong"} non-viral biological calls in aged primary cells with effective cell exposure (n_eff > 0) count (excl. positive/negative controls, lab tools, NUMTs & joins shared across ≥2 donors or studies). ${V4_SCHEMA ? "All verdicts" : "Tiers 1–5"} stay in Ageing Sec 4.`],
    ["Assay scope & ONT", "Clonal (~0.85 cells; dividing, all mechanisms incl. NHEJ; WGA excl.); PacBio HiFi (~6.6 eff. cells or exact span; incl. senescent, canonical TSD+ends ≤5 kb); ONT = 0 single-mol credit until duplex; Bulk → Ageing Sec 3."],
    ["Q-A (Age trend & ceiling)", "Within-study exact stratified Poisson trend score on background-adjusted foreign calls (k_f − k_neg) with donor permutation (handles k=0), paired with dual Age-70 & Age 60+ upper bounds (no linearity assumed)."],
    ["Q-B (Impact & selection)", "Sufficiency ruler vs 0.10 cell-autonomous & 0.01 paracrine/SASP bars (×1.18/×2.0 cell-loss sensitivity) + purifying selection (k≥30) on GENCODE v50 + gnomAD v4.1 (3,140 LOEUF ≤ 0.35 / pLI ≥ 0.90 genes; 26 clonal-hematopoiesis drivers quarantined)."],
    ["Honest boundaries", "Clustered by biological donor (not replicate BioSamples). No ATAC/mappability model claimed. DNA sequencing cannot exclude ~100% instant cell lysis."],
  ];
  return mSec("m-ageing", "How the Ageing tab tests lateral gene transfer", "Separates Q-A (accumulation) from Q-B (sufficiency & selection) with exact donor-level statistics and honest assay boundaries.", flow,
    mTbl(["Rule", "How the Ageing tab handles it"], rows),
    mFold("Exact equations, GENCODE v50 baseline & cutoffs", h("ul.plain.small",
      mLI("Dual exposure: ", "Age-70 N_eff,70 = Σ(n_eff · age)/70 AND Age 60+ N_eff,60+ = Σ(n_eff | age ≥ 60)."),
      mLI("Trend score: ", "T = Σ_s Σ_d (k_f − k_neg)(age_d − ā_s), exact biological-donor permutation within matched strata; β/10y = 10·T / Σ S_xx."),
      mLI("Upper bound: ", "Exact Garwood UB (2.996 / N_eff at k=0), or Zech background-adjusted bound if raw neg-ctrl alarms > 0."),
      mLI("Cell-loss sensitivity: ", "limit / (1 − p_loss) at 15% (×1.18) & 50% (×2.0) vs 0.10 (driver) & 0.01 (paracrine/SASP)."),
      mLI("Genomic baseline: ", "GENCODE v50 hg38 (2.93 Gb, excl. 26 CH drivers): 0.86% constrained exons (3,140 gnomAD v4.1 genes), 5.04% other exons, 64.81% introns, 29.29% intergenic (14.51% within-exon)."))),
    h("div.m-row", h("a", { href: address("ageing") }, "Open Ageing tab →")));
}

function mTrapSvg(k) {
  const S = [
    ["Short overhang", [["l", 128, 10, 128, 58, "i3", mDash], ["r", 24, 26, 86, 16, "h"], ["r", 110, 26, 18, 16, "t4", "", { rx: 1 }], ["r", 128, 26, 22, 16, "d", "", { rx: 2 }], ["t", 119, 20, "shared", "n", "m"], ["t", 139, 55, "<35 bp", "n", "m"]]],
    ["Short mates", [["r", 28, 26, 72, 16, "h"], ["l", 100, 34, 146, 34, "i3", { "stroke-dasharray": "2 2" }], ["r", 146, 26, 26, 16, "d", "", { rx: 2 }], ["t", 159, 20, "21 bp", "n", "m"], ["t", 110, 58, "<30 bp fails to count", "n", "m"]]],
    ["Donor absent", [["t", 22, 23, "Frags", "n"], ["r", 100, 13, 98, 12, "h", "", { rx: 2 }], ["t", 22, 46, "≥30 bp", "n"], ["r", 100, 36, 22, 12, "d", "", { rx: 2 }], ["t", 110, 62, V4_SCHEMA ? "≥6 frags (>2× donor)" : "≥3 frags (>2× donor)", "n", "m"]]],
    ["Double-clipped mate", [["bt", 22, 25, 48, 16, "t2", "e", { "stroke-dasharray": "2 2", tx: "30S", tc: "s" }], ["r", 70, 25, 48, 16, "h", "", { rx: 2 }], ["pl", 94, 25, 36, 16, "h", "30M"], ["bt", 118, 25, 80, 16, "t2", "e", { "stroke-dasharray": "2 2", tx: "91S", tc: "s" }], ["t", 110, 58, V4_SCHEMA ? "≥55% clips ≥5 bp both ends" : "≥50% clips ≥5 bp both ends", "n", "m"]]],
    ["Masked patch", [["r", 24, 25, 62, 16, "d"], ["r", 86, 25, 48, 16, "h", "", { rx: 2 }], ["r", 134, 25, 62, 16, "d"], ["pl", 55, 25, 22, 16, "d", "D"], ["pl", 110, 25, 38, 16, "h", "host"], ["pl", 165, 25, 22, 16, "d", "D"], ["t", 110, 58, V4_SCHEMA ? "L>R · ≤1 hybrid" : "L>R · 0 discordant", "n", "m"]]],
    ["Vector split-vote", [["bt", 18, 22, 54, 22, MX("k-bact"), "k-bact", { tx: "Tn3:5", tc: "s" }], ["bt", 82, 9, 56, 14, "t2", "k-vec", { tx: "pUC19", tc: "n" }], ["bt", 82, 26, 56, 14, "t2", "k-vec", { tx: "pT2_SB", tc: "n" }], ["bt", 82, 43, 56, 14, "t2", "k-vec", { tx: "pBR322", tc: "n" }], ["l", 140, 33, 154, 33], ["bt", 156, 22, 46, 22, MX("k-vec", 24), "k-vec", { tx: "sink" }], ["t", 110, 66, "≥40% vec → lab_vector", "n", "m"]]],
    ["Repeat, chrM, unplaced", [["bt", 18, 17, 56, 14, "t2", "e", { tx: "rep 1", tc: "n" }], ["bt", 18, 35, 56, 14, "t2", "e", { tx: "rep 2", tc: "n" }], ["bt", 90, 17, 54, 32, MX("warn", 18), "warn", { tx: "chrM" }], ["bt", 152, 17, 52, 32, MX("warn", 18), "warn", { tx: "chrUn" }], ["t", 110, 63, "<50% uniq · MT · decoy", "n", "m"]]],
    ["Human TE and control", [["r", 20, 23, 96, 20, "hg", "h"], ["bt", 46, 23, 44, 20, MX("k-shared", 24), "k-shared", { tx: "TE" }], ["bt", 130, 23, 70, 20, MX("k-ctrl", 22), "k-ctrl", { tx: "ctrl TE" }], ["t", 110, 58, "0 bp inside · control TE", "n", "m"]]],
  ][k];
  return mD(220, 70, S[0], S[1], "m-tsvg");
}

function mTraps(m) {
  const cards = [
    ["1. Short overhang", 0, ["short_overhang"], "Reach <35 bp (<30 unique bp past shared bases); blocks unless ≥5 counted pairs."],
    ["2. Few pairs count", 1, ["short_mates"], "Human mate <30 bp or >50 bp outside locus, or donor mate <30 bp."],
    ["3. Donor absent", 2, ["donor_absent"], V4_SCHEMA ? "Per sample: ≥6 frags outnumber strong (≥30 bp) donor reads by >2×." : "Per sample: ≥3 frags outnumber strong (≥30 bp) donor reads by >2×."],
    ["4. Double-clipped mates", 3, ["clipped_mates"], V4_SCHEMA ? "Non-scar/non-LR; ≥55% of ≥3 host molecules clipped ≥5 bp both ends (p<0.01)." : "Unresolved; ≥50% of ≥3 unique host parts clipped ≥5 bp both ends."],
    ["5. Masked patch & N-heavy donor", 4, ["masked_patch", "short_n_donor"], V4_SCHEMA ? "Donor|host|donor sandwich (≤1 hybrid pair), or <500 bp donor with ≥25% N / <150 non-N bp." : "Donor|host|donor sandwich (0 discordant), or <500 bp donor with ≥25% N / <150 non-N bp."],
    ["6. Vector-priority split-vote", 5, ["lab_vector"], "≥40% vector votes & >non-vector top, vector split≥2, or plasmid internal break."],
    ["7. Repeat / chrM / unplaced", 6, ["low_uniqueness", "mitochondrial", "unplaced_contig"], "<50% unique, chrM/MT, or unplaced/alt/decoy scaffolds."],
    ["8. Human TE, NUMT & control", 7, ["known_human_te_site", "numt_paralog", "negative_control"], "Shared TE inside repeat, mtDNA→NUMT pseudogene, or negative control."],
  ];
  const pillLbl = V4_SCHEMA ? "Blocks Pass" : "Blocks (Tier 5)";
  return mSec("m-traps", V4_SCHEMA ? "7. Artifact & proof gate — 8 traps blocked from Pass" : "7. Artifact & proof gate — 8 traps blocked to Tier 5", V4_SCHEMA ? "Each trap routes a call out of Pass (reads kept if P1–P2). Pass holds clean nuclear integrations only." : "Each trap blocks to Tier 5 · Blocked (reads kept if held). Tiers 1–2 hold clean nuclear calls only.",
    h("div.m-traps", cards.map(([t, k, codes, d]) => h("article.m-trap", h("div.m-th", h("b", t), mPill(pillLbl, "bad")), mTrapSvg(k), h("p.small", d), h("div.m-tf", codes.map(c => h("span.m-kv", `${cautionWord(c)}: `, tallyLink(m.cautCounts.get(c) ?? 0, { caution: c, tier: "all" }, number, { none: "0" }))))))));
}

function mTe() {
  const svg = mD(820, 192, "Canonical transposition versus internal random break", [
    ["r", 14, 10, 384, 170, "t", "ok", { rx: 10 }], ["t", 206, 31, "Canonical transposition ✓", "b", "m", { style: { fill: V("ok") } }],
    ["r", 32, 78, 70, 22, "h"], ["bt", 104, 78, 34, 22, DK("h"), "ok", { tx: "TSD", tc: "p", "stroke-width": 1.8 }],
    ["r", 140, 75, 132, 28, "dg", "d"], ["bt", 140, 75, 26, 28, DK("d"), "", { tx: "TIR", tc: "p" }], ["bt", 246, 75, 26, 28, DK("d"), "", { tx: "TIR", tc: "p" }], ["t", 206, 93, "TE / LTR", "b", "m"],
    ["bt", 274, 78, 34, 22, DK("h"), "ok", { tx: "TSD", tc: "p", "stroke-width": 1.8 }], ["r", 310, 78, 70, 22, "h"],
    ["l", 139, 50, 139, 118, "ok", mDash], ["l", 273, 50, 273, 118, "ok", mDash],
    ["t", 206, 132, "Outer TIR/LTR ends (±15 bp tolerance)", "s", "m"], ["t", 206, 150, "Staggered cut duplicates TSD flanks", "n", "m"], ["t", 206, 168, "MH-adjusted: [obs − mhL − mhR, obs]", "n", "m"],
    ["r", 422, 10, 384, 170, "t", "warn", { rx: 10 }], ["t", 614, 31, "Internal random break", "b", "m", { style: { fill: V("warn") } }],
    ["r", 442, 78, 92, 22, "h"], ["bt", 536, 75, 156, 28, "dg", "warn", { "stroke-dasharray": "4 2", tx: "middle fragment", tc: "s" }], ["r", 694, 78, 92, 22, "h"],
    ["l", 535, 50, 535, 118, "warn", mDash], ["l", 693, 50, 693, 118, "warn", mDash],
    ["t", 614, 132, "Joins lie inside body, not at TIR/LTR end", "s", "m"], ["t", 614, 150, "No matching TSD duplication", "n", "m"], ["t", 614, 168, V4_SCHEMA ? "plasmid-risk + internal → Decoy / Vector (lab vector)" : "plasmid-risk + internal → Tier 5 · Blocked (lab vector)", "n", "m"],
  ]);
  const ex = [["HIV-1", "5 bp TSD · LTR", "1/634/9086/9719 & 1/180/8632/9181"], ["HTLV-1", "6 bp TSD · LTR", "1/404/7927/8507"], ["Tn5/Tn10/IS1", "9 bp TSD · TIR", "Tn5/Tn10 carry plasmid risk"], ["IS26", "8 bp TSD · TIR", "bacterial IS6"], ["piggyBac", "4 bp TTAA · TIR", "plasmid-risk element"], ["DNA viruses", "terminal: none", "viral integration (no warning)"]];
  return mSec("m-te", "8. Mechanistic TE fingerprinting (TIR/LTR & TSD)", "Active transposition leaves staggered TSDs at exact outer ends; plasmid shearing breaks randomly inside.", svg,
    h("div.m-ex-g", ex.map(([a, b, c]) => h("div.m-ex", h("b", a), h("span.m-ok", b), h("small.muted", c)))));
}

function mGroups(m) {
  const tot = Math.max(1, SAMPLES.length);
  return mSec("m-groups", "9. Sample groups, depth & Donor RPM", "Five sample groups; use Cohort only to exclude lab controls.",
    h("div.m-gg", SAMPLE_GROUPS.map(g => { const n = m.gc.get(g.key) ?? 0; return h("div.m-tile", h("span", { class: `dtag ${g.cls}` }, g.label), h("b.m-tv", number(n)), h("small.muted", `${g.role === "cohort" ? "Cohort only" : "Pos. control"} · ${percent(n / tot)}`)); })),
    m.ungrp ? pNote(`${plural(m.ungrp, "sample")} lacked metadata and ${m.ungrp === 1 ? "is" : "are"} ungrouped.`) : null,
    h("div.m-two",
      h("div.m-card", h("h3", "WGS depth formula"),
        h("ul.ev-bullets.small",
          h("li", bold("Formula: "), "Depth = sequenced × (R1 + R2) / genome."),
          h("li", bold("Exact vs estimate: "), "explicit depth_x or read-length curves give exact values (33×); fallbacks show a tilde (~42×)."),
          h("li", bold("RNA-seq: "), "depth is hidden on RNA-seq runs."))),
      h("div.m-card", h("h3", "Donor DNA in sample (RPM)"),
        h("ul.ev-bullets.small",
          h("li", bold("Meaning: "), "Matching donor reads per million read pairs (adjusts for 30× vs 60× depth)."),
          h("li", bold("Heatmap colors: "), "orange without outline = free or background DNA; outlined number = putative insertions in human DNA."),
          h("li", bold("Red flag: "), "almost no donor DNA beside an insertion flags a likely false positive.")))),
    mFold("Group precedence rules", h("ol.how.small",
      h("li", "Valid sample_group wins; all metadata empty → ungrouped."),
      h("li", "No age + cell_line/HeLa/HEK293/293T/BC-3/PEL → Pos. ctrl (cell line); DOID:526/HIV-1/positive control/LV- → Pos. ctrl (primary)."),
      h("li", "Non-empty cell_line → Pos. ctrl (cell line)."),
      h("li", "Blood/PBMC/saliva/marrow → Primary tumor if hematologic malignancy (not normal/adjacent), else Blood / saliva; else tumor regex → Primary tumor, or Solid tissue."))));
}

function mThresholds() {
  const tbl = rows => mTbl(["Parameter", ["Value", "r"], "Role"], rows, ([k, v, d]) => h("tr", h("th", { scope: "row" }, h("code.mono", k)), h("td.r.m-num", bold(v)), h("td", d)));
  const t2 = V4_SCHEMA ? "P2" : "Tier 2", t3 = V4_SCHEMA ? "P3" : "Tier 3";
  return mSec("m-thr", "10. Live calling thresholds", "Live calling settings for this run (with engine defaults for older runs).",
    tbl([["gap", `${number(cVal("gap"))} bp`, "Max host gap chaining primary reads."], ["min_reads", number(cVal("min_reads")), "Min host reads per locus."], ["min_fragments", number(cVal("min_fragments")), "Min distinct molecules per locus."], ["confident_split", number(cVal("confident_split")), V4_SCHEMA ? `Dual-end ${t2} (+≥1 pair) & split-only ${t3}.` : `Dual-end ${t2} (+≥1 pair), split-only ${t3}, & donor_absent floor.`], ["high_fragments", number(cVal("high_fragments")), `Single-end ${t2} floor (+≥2 pairs). Pairs-only ${t3} = confident_split+2 (${number(cVal("confident_split") + 2)}). See Section 6.`], ["alpha", String(cVal("alpha")), "Chance cutoff (E < α)."], ["tolerance", `±${number(cVal("tolerance"))} bp`, "Breakpoint pooling tolerance."], ["breakpoint_mapq", number(cVal("breakpoint_mapq")), "Min MAPQ for split breakpoint."], ["min_clip", `${number(cVal("min_clip"))} bp`, `Min soft-clip (min_clip_fragments=${cVal("min_clip_fragments")}).`], ["merge_gap", `${number(cVal("merge_gap"))} bp`, "Cross-sample merge distance."]]),
    mFold("Fixed proof, repeat & stats constants", tbl([["MIN_REACH / MIN_CLEAR", "35 / 30 bp", "Reach & unique bases past homology."], ["MIN_MATE / EXACT_MARGIN", "30 / 50 bp", "Counted mate floor & host margin."], ["PRESENCE_SCORE / MARGIN", "AS≥30 / 2×", V4_SCHEMA ? "donor_absent: ≥6 frags (>2× donor reads)." : "donor_absent: frags >2× donor reads."], ["HOTSPOT_GAP / END_TOL", "50 kb / ±15 bp", "Hotspot radius & TE outer-end window."], ["RepeatMasker flank", "500 bp", "shared_te caps at 0 bp (inside)."], ["strand_bias / duplicates", "p<0.001 / >4×", "dual-ended ≥6 frags; reads/frags >4×."]])));
}

function mCautions(m) {
  const st = { q: "", grp: "all" }, host = h("div");
  const draw = () => {
    const q = st.q.trim().toLowerCase(), list = CAUTION_SPEC.filter(([c, g, , t]) => (st.grp === "all" || g === st.grp) && (!q || c.includes(q) || cautionWord(c).toLowerCase().includes(q) || t.toLowerCase().includes(q)));
    if (!list.length) { host.replaceChildren(h("p.muted.small", "No cautions match.")); return; }
    host.replaceChildren(h("dl.words.m-cdl", list.flatMap(([c, g, sc, t]) => {
      const [sl, scol] = scLbl(sc), n = m.cautCounts.get(c) ?? 0;
      return [h("dt", h("span", upper(cautionWord(c))), h("span.m-cm", mPill(sl, scol), h("code.mono.muted", c), n ? tallyLink(n, { caution: c, tier: "all" }, x => `${number(x)} hits`, { class: "small" }) : h("span.muted.small", "0"))), h("dd", t, h("small.muted", ` · ${CG_NAME[g]}`))];
    })));
  };
  const inp = h("input", { type: "search", placeholder: "Filter cautions (vector, chrM, overhang)…", "aria-label": "Filter cautions", oninput: e => { st.q = e.target.value; draw(); } });
  const chips = h("div.m-row", { role: "group", "aria-label": "Caution groups" }, [["all", "All"], ...Object.entries(CG_NAME)].map(([k, l]) => { const b = h("button.m-p", { "aria-pressed": String(k === "all"), onclick: () => { st.grp = k; if (chips.children) for (const ch of chips.children) ch.setAttribute("aria-pressed", String(ch === b)); draw(); } }, l); return b; }));
  draw();
  return mSec("m-caut", "Cautions", `Short label in tables; full sentence on each insertion page. Held back sorts first on calls lowered from ${V4_SCHEMA ? "P1–P2 (excluded by a gate)" : "Tier 1–2"}.`, h("div.m-ct", inp, chips), host);
}

function viewHelp(route) {
  const host = HOST(), part = route.query.get("part"), m = mStats();
  const root = h("div.stack.m-page",
    pageHead("Methods & how it works", "Plain-English visual guide to how Wallaby screens reads, blocks artifacts, and scores evidence — live from this run."),
    ...mHero(m, host), mPipe(m, host), mDonors(m), mReads(), mFlanks(), mChance(m), mTiers(), mTraps(m), mTe(), mAddons(), mLongRead(), mAgeing(), mGroups(m), mThresholds(), mCautions(m),
    mSec("m-words", "Glossary", null, h("dl.words", Object.values(GLOSSARY).flatMap(([w, t]) => [h("dt", w), h("dd", t)]))),
    mSec("keys", "Keyboard shortcuts", null, h("dl.keylist", [["/", "Search gene, place, sample, donor, or ID"], ["j  k", "Next / previous insertion"], ["↑  ↓", "Step read pairs in focused reads graph"], ["←  →", "Step marks in focused chart"], ["Esc", "Close popovers"], ["?", "This list"]].flatMap(([k, t]) => [h("dt", k.split("  ").map(x => h("kbd", x))), h("dd", t)]))),
    h("p.small.muted", h("a", { href: address("check") }, "Run page self-check →")));
  if (part) later(() => $(part)?.scrollIntoView({ block: "start", behavior: "instant" }));
  return finish("Methods & how it works", root, "help");
}
