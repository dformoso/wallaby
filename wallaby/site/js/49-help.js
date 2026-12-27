// 49-help: live, visual, plain-English Methods guide (#/help and #/methods).

const CDEF = { gap: 300, min_reads: 3, min_fragments: 2, min_types: 1, tolerance: 3, breakpoint_mapq: 20, min_clip: 5, min_clip_fragments: 3, merge_gap: 500, confident_split: 3, high_fragments: 5, resolved_share: 0.25, shown_pairs: 600, alpha: 0.05 };
const cVal = k => (finite(META.calling?.[k]) ? META.calling[k] : CDEF[k]);
const midVal = a => { const x = [...a].sort((p, q) => p - q), m = x.length >> 1; return x.length ? (x.length % 2 ? x[m] : (x[m - 1] + x[m]) / 2) : null; };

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
  ["unresolved", "p", "w", "No read crosses the join; locus spans only crossing pairs."],
  ["single_fragment", "p", "w", "Best join rests on one DNA fragment."],
  ["short_overhang", "p", "3", "No read reaches ≥35 bp each side with ≥30 unique bases past shared bases. No Confirmed; Probable needs ≥5 counted pairs."],
  ["short_mates", "p", "3", "Too few pairs count (unique human mate ≥30 bp within 50 bp + donor mate ≥30 bp; copies count ×1)."],
  ["donor_absent", "p", "3", "≥3 fragments yet >2× as many fragments as strong virus reads (AS≥30). Also caps that sample's row."],
  ["held", "p", "3", "Lowered from Confirmed/Probable to Possible by proof or artifact gates (short overhang, few pairs count, donor absent, lab vector, negative control, mitochondrial DNA, unplaced/decoy scaffold, low uniqueness, known human TE site, masked donor patch, double-clipped host mates, unverified contig, >20 bp homology, single-start chimera, or organism background). Reads kept."],
  ["lab_vector", "a", "3", "Lab vector, adapter, or plasmid backbone (incl. split-vote sinks & plasmid-risk internal breaks)."],
  ["negative_control", "a", "3", "Non-human eukaryotic control TE (plant, insect, worm)."],
  ["mitochondrial", "a", "3", "chrM/MT cross-maps to many viruses and TEs."],
  ["unplaced_contig", "a", "3", "Unplaced/alt/decoy scaffold (chrUn_*, *_random, *_alt, *_fix, *_decoy, chrEBV, EBV, hs37d5, HLA-*, GL*, KI*)."],
  ["masked_patch", "a", "3", "Donor|host|donor sandwich (L>R, start≥R−5, stop≤L+5, 0 discordant)."],
  ["clipped_mates", "a", "3", "Unresolved; ≥50% of ≥3 unique hybrid-pair host parts clipped ≥5 bp both ends (e.g. 30S30M91S)."],
  ["contig_unverified", "a", "3", "Ref-free .wra.cram contig lacks full support (needs ≥5 frags, both flanks, consensus ≥0.90 mean, MMseqs2/BLAST hit)."],
  ["long_homology_cap", "a", "3", "Shared microhomology >20 bp at join (beyond MMEJ); caps at Possible."],
  ["chimera_dup", "a", "3", "Single-sample PCR duplication (>4× reads/frags, ≥2 frags) at 1 host start; caps at Possible."],
  ["low_uniqueness", "a", "3", "<50% unique fragments (repeat pile-up). Capped even when resolved."],
  ["known_human_te_site", "a", "3", "≤500 bp from RepeatMasker TE. Only shared TEs inside (0 bp) cap; flanks & bacterial TEs warn."],
  ["could_be_chance", "q", "4", "Within stray-fragment random noise (E≥α)."],
  ["one_sided", "q", "w", "Only one insertion end (L or R) found."],
  ["duplicates", "q", "w", "Reads >4× distinct fragments: heavy PCR duplication."],
  ["strand_bias", "q", "w", "Two-sided (both_flanks) human strand skew (≥6 frags, binomial p<0.001). One-sided skipped."],
  ["shared_donor_end", "q", "w", "Same donor base joins ≥2 host places in one sample (≥3 transfers); also polyclonal retrovirus LTRs."],
  ["shared_junction", "q", "w", "Same base join in multiple samples; check shared origin or contamination."],
  ["organism_background", "c", "3", "Unexpected reagent/organism DNA (caps at Possible; Weak if ≥0.5% or batch-wide identical contaminant join)."],
  ["flora_chimera_risk", "c", "w", "Expected sample flora (e.g. oral in saliva, gut in colon) detected: elevated chimera risk; verify with single-molecule read."],
  ["index_hop_veto", "c", "4", "Same exact join appears at ≥10× higher depth in another sample of the same study (Illumina index-hopping veto)."],
  ["lab_tool_risk", "a", "3", "Donor is a common lab tool or vector element; internal break caps at Possible."],
  ["ch_cancer_driver", "q", "w", "Lies in a clonal-hematopoiesis myeloid cancer driver gene (excluded from the ageing locus-selection test)."],
  ["short_donor_overhang", "u", "u", "No read reaches ≥35 bp into donor (older runs)."],
  ["short_host_overhang", "u", "u", "No read reaches ≥35 bp into host (older runs)."],
  ["few_split_reads", "u", "u", "<10% of fragments are split reads."],
  ["pairs_one_stretch", "u", "u", "Unresolved locus needs ≥3 distinct unique pairs, ≥3 host places, ≥35 donor bp."],
  ["recurs_like_repeat", "u", "u", "Unresolved locus in ≥5 samples (repeat-like)."],
  ["other_species", "u", "u", "Transposon of another species not marked as human-cell tool."],
  ["long_homology", "u", "u", ">10 shared bases (microhomology) at join."],
  ["wide_gap", "u", "u", "L and R joins >25 bp apart on host."],
];
const CAUTION_HELP = CAUTION_SPEC.map(([c, , , t]) => [c, t]);
const CG_NAME = { p: "Proof gates", a: "Artifact gate", q: "Evidence & noise", c: "Contamination", u: "Page checks" };
const SC_LBL = { 3: ["Caps at Possible", "warn"], 4: ["Caps at Weak", "bad"], w: ["Flag only", "muted"], u: ["Checklist", "muted"] };
const K_META = [["virus", "Viruses & phages", "k-virus"], ["foreign_euk_te", "Foreign eukaryotic TEs", "k-shared"], ["bacterial_mge", "Bacterial MGEs", "k-bact"], ["euk_microbe_diet", "Microbes, fungi & diet", "k-vec"], ["human_te_control", "Human TE controls", "ok"], ["negative_control", "Negative controls", "k-ctrl"], ["bacterial_te", "Bacterial-only TE", "k-bact"], ["shared_te", "Shared TE", "k-shared"], ["transposon", "Transposons", "k-bact"], ["vector", "Lab vectors", "k-vec"], ["control", "Negative controls", "k-ctrl"], ["donor", "Other", "edge"]];

// Compact theme-aware SVG builder; colour tokens resolve to var(--<name>) when bare.
const V = c => (!c || c === "none" || /^(#|rgb|var\(|color-mix)/.test(c) ? c : `var(--${c})`);
const MX = (c, p = 20) => `color-mix(in srgb,var(--${c}) ${p}%,var(--bg))`;
const DK = c => `color-mix(in srgb,var(--${c}) 74%,#000)`;
function mD(w, hh, lbl, ops, cls = "", arrow = "") {
  const kids = [];
  if (arrow) kids.push(s("defs", null, s("marker", { id: arrow, viewBox: "0 0 8 8", refX: 7, refY: 4, markerWidth: 6, markerHeight: 6, orient: "auto" }, s("path", { d: "M0,1 L7,4 L0,7 Z", fill: "var(--edge)" }))));
  for (const op of ops) {
    if (!op) continue;
    if (!Array.isArray(op)) { kids.push(op); continue; }
    const [k, a, b, c, d, f, st, ex] = op;
    if (k === "r") kids.push(s("rect", { x: a, y: b, width: Math.max(0, c), height: Math.max(0, d), rx: ex?.rx ?? 3, fill: V(f), ...(st ? { stroke: V(st) } : {}), ...ex }));
    else if (k === "t") kids.push(s("text", { x: a, y: b, class: d || "m-ss", ...(f ? { "text-anchor": f } : {}), ...st }, c));
    else if (k === "l") kids.push(s("line", { x1: a, y1: b, x2: c, y2: d, stroke: V(f || "edge"), ...(st ? st : {}) }));
    else if (k === "c") kids.push(s("circle", { cx: a, cy: b, r: c, fill: V(d), ...f }));
    else if (k === "bt") { kids.push(s("rect", { x: a, y: b, width: Math.max(0, c), height: Math.max(0, d), rx: ex?.rx ?? 3, fill: V(f), ...(st ? { stroke: V(st) } : {}), ...ex }), s("text", { x: a + c / 2, y: b + d * 0.66, class: ex?.tc || "m-sb", "text-anchor": "middle" }, ex?.tx ?? "")); }
    else if (k === "pl") { kids.push(s("rect", { x: a - c / 2, y: b, width: c, height: d, rx: 2, fill: DK(f) }), s("text", { x: a, y: b + d * 0.72, class: "m-pt", "text-anchor": "middle" }, st)); }
  }
  return s("svg", { class: `m-svg ${cls}`.trim(), viewBox: `0 0 ${w} ${hh}`, style: { maxWidth: `${Math.round(w * 1.08)}px` }, role: "img", "aria-label": lbl }, kids);
}
const mSec = (id, t, lead, ...k) => h("section", { class: "block m-sec", id, "aria-labelledby": `${id}-t` }, h("header", { class: "m-sh" }, h("h2", { id: `${id}-t` }, t), lead ? h("p", { class: "m-lead" }, lead) : null), k);
const mFold = (t, ...k) => h("details", { class: "m-fold" }, h("summary", null, t), h("div", { class: "m-fb" }, k));
const mPill = (t, c = "muted") => h("span", { class: `m-b ${c}` }, t);
const mJump = (id, t) => h("button", { class: "m-p", type: "button", onclick: () => $(id)?.scrollIntoView({ behavior: "smooth", block: "start" }) }, t);
const mLI = (b, t) => h("li", null, bold(b), t);
const mArr = id => ({ "stroke-width": 1.6, "marker-end": `url(#${id})` });
const mDash = { "stroke-dasharray": "3 2" };

function mStats() {
  const done = SAMPLES.filter(sp => stageOf(sp) === "done"), byKind = new Map(), gc = new Map(SAMPLE_GROUPS.map(g => [g.key, 0]));
  if (DONOR_LIB_COUNTS) {
    for (const [k, cnt] of Object.entries(DONOR_LIB_COUNTS)) byKind.set(k || "donor", Number(cnt) || 0);
  } else {
    for (const c of CONTIGS) byKind.set(c.kind || "donor", (byKind.get(c.kind || "donor") ?? 0) + 1);
  }
  let ungrp = 0;
  for (const sp of SAMPLES) { const k = SAMPLE_GROUP.get(sp.name) ?? ""; if (gc.has(k)) gc.set(k, gc.get(k) + 1); else ungrp++; }
  const ds = SAMPLES.map(sp => SAMPLE_DEPTH.get(sp.name)).filter(Boolean), d = midVal(ds.map(x => x.x).filter(finite));
  return { done, target: META.cohort_target || SAMPLES.length, donorTotal: DONOR_TOTAL || CONTIGS.length, byKind, gc, ungrp, medDepth: d != null ? formatDepthX({ x: d, exact: ds.length > 0 && ds.every(x => x.exact) }) : "", seq: sum(done, "sequenced"), touch: sum(done, "donor_pairs"), cross: sum(LOCI, "pairs"), held: TRANSFERS.filter(t => t.v.held > 0).length, t12: TRANSFERS.filter(t => t.v.tier === 1 || t.v.tier === 2).length, G: GENOME >= 2.5e9 ? GENOME : 3.1e9 };
}

function mHero(m, host) {
  const ver = META.versions ? Object.entries(META.versions).map(([k, v]) => `${k} ${v}`).join(" · ") : `results v${DOC?.version ?? 3}`;
  const kindOrder = [...K_META.map(([k]) => k).filter(k => (m.byKind.get(k) ?? 0) > 0), ...[...m.byKind.keys()].filter(k => (m.byKind.get(k) ?? 0) > 0 && !K_META.some(([km]) => km === k))];
  const tiles = [
    ["Host & library", GENOME ? `${host} · ${fixed(GENOME / 1e9, 2)} Gb` : host, `${META.library === "rna" ? "RNA-seq" : "WGS (DNA)"} · ${RECIP.chromosomes.length ? plural(RECIP.chromosomes.length, "contig") : "ref"}`],
    ["Donor panel", plural(m.donorTotal, "sequence"), MULTI || m.donorTotal > 1 ? kindOrder.map(k => `${number(m.byKind.get(k) ?? 0)} ${k.replaceAll("_", " ")}`).join(", ") : `${DONOR.name} (${distance(DONOR.length)})`],
    ["Cohort", `${number(m.done.length)} / ${number(m.target)}`, m.target > SAMPLES.length ? `${number(SAMPLES.length)} in batch` : plural(SAMPLES.length, "sample")],
    ["Median depth", m.medDepth || (META.library === "rna" ? "RNA-seq" : "pending"), m.medDepth ? "explicit / R1+R2 / est." : "pending reads"],
  ];
  const nav = [["m-pipe", "Pipeline"], ["m-donors", "Donors"], ["m-reads", "Reads"], ["m-flanks", "1 vs 2 ends"], ["m-chance", "Chance"], ["m-tiers", "Levels"], ["m-traps", "8 traps"], ["m-te", "TE scars"], ["m-addons", "Add-ons"], ["m-longread", "5mC & archive"], ["m-ageing", "Ageing test"], ["m-groups", "Groups & depth"], ["m-thr", "Thresholds"], ["m-chk", "Checklist"], ["m-caut", "Cautions"], ["m-words", "Glossary"], ["keys", "Keys"]];
  return [h("div", { class: "m-ctx", role: "region", "aria-label": "Live run context" }, tiles.map(([k, v, d]) => h("div", { class: "m-tile" }, h("span", { class: "m-tk" }, k), h("b", { class: "m-tv" }, v), h("small", { class: "m-td" }, d)))), h("nav", { class: "m-nav", "aria-label": "Methods sections" }, nav.map(([id, t]) => mJump(id, t)))];
}

function mPipe(m, host) {
  const st = [["1. Fetch/stream", "SRA or FASTQ", "aria2c · 250 MB slices", "tint", "line-2"], ["2. K-mer gate", "CPU / CUDA GPU", "Drops ~99% non-donor", "tint", "line-2"], ["3. Trim (fastp)", "LEAD/TRAIL:3", "SLIDE 4:20 · min 10", "tint", "line-2"], ["4. Donor align", "bwa -T 20", "bwa-mem2 ungated", "donor-ground", "donor"], ["5. Host align", `→ ${short(host, 8)}`, "bwa (>1 GB) · no EBV", "human-ground", "human"], ["6. Call & rank", "E-value + proof", "Gate · 4 levels", "tint-2", "edge"]];
  const flow = mD(920, 108, "6-stage pipeline flowchart", st.flatMap(([a, b, c, bg, bd], i) => { const x = 8 + i * 152; return [["r", x, 12, 136, 82, bg, bd, { rx: 8 }], ["t", x + 68, 38, a, "m-sb", "middle"], ["t", x + 68, 58, b, "m-ss", "middle"], ["t", x + 68, 76, c, "m-sm", "middle"], i < 5 ? ["l", x + 138, 53, x + 150, 53, "edge", mArr("ma-p")] : null]; }), "", "ma-p");
  const rows = [["Sequenced pairs", m.seq, "ink-3"], ["Donor-touching pairs", m.touch, "donor"], ["Crossing pairs (in loci)", m.cross, "human"], ["Candidate loci", LOCI.length, "t4"], ["Merged transfers", TRANSFERS.length, "t3"], ["Held back (gate/proof)", m.held, "warn"], ["Confirmed + Probable", m.t12, "t1"]];
  const lmax = Math.log10(Math.max(1, ...rows.map(r => r[1])) + 1);
  const funnel = mD(760, 224, "Log-scale cohort filtering funnel", [...rows.flatMap(([l, v, col], i) => { const y = 10 + i * 29; return [["t", 192, y + 16, l, "m-ss", "end"], ["r", 204, y + 3, 410, 18, "tint", "", { rx: 4 }], ["r", 204, y + 3, v > 0 ? Math.max(8, Math.log10(v + 1) / lmax * 410) : 4, 18, col, "", { rx: 4, opacity: v > 0 ? 0.9 : 0.3 }], ["t", 624, y + 16, v > 0 ? number(v) : m.done.length ? "0" : "0 (pending)", "m-sb m-num"]]; }), ["t", 204, 219, "Log₁₀ bar scale (0 → billions)", "m-sm"]]);
  return mSec("m-pipe", "1. How reads flow through Wallaby", "Only pairs sharing a k-mer with the donor library reach the human aligner, keeping screening fast without losing real junctions.", flow,
    h("h3", { class: "m-sub" }, m.done.length ? `Live filtering funnel (${plural(m.done.length, "finished sample")})` : "Live filtering funnel (waiting for finished samples)"), funnel,
    h("div", { class: "m-row" }, h("span", { class: "muted small" }, "Live lists:"),
      h("span", { class: "m-kv" }, "Merged: ", tally({ tier: "all" }, n => `${number(n)} all`, { none: "0" })),
      h("span", { class: "m-kv" }, "Held back: ", tally({ caution: "held", tier: "all" }, n => `${number(n)} held`, { none: "0" })),
      GRADED ? h("span", { class: "m-kv" }, "Confirmed + Probable: ", tally({ tier: "1,2" }, n => `${number(n)} calls`, { none: "0" })) : null),
    mFold("Exact stage parameters, tools & reference", h("ul", { class: "plain small" },
      mLI("Fetch/stream: ", "switches to SRA if ENA probe <1.5 MB/s; streams 250 MB slices (≥200k spots) via named pipes into /dev/shm."),
      mLI("K-mer gate: ", "auto_seed k∈[15,31] (false-hit ≤0.5%), 2-bit k−3 Bloom sieve (every 4th base) + exact hash table (CPU numba + libisal.so.2). CUDA/CuPy GPU auto-enables at ≥1,048,576 slots (3 GB VRAM default)."),
      mLI("fastp: ", "200k first-look pass detects adapters & --trim_poly_g; trims Q3 front/tail w1, Q20 right w4, minlen 10, N limit 50."),
      mLI("Align: ", "donor bwa mem (gated; avoids bwa-mem2 512-read bug) or bwa-mem2, -p -Y -K 100000000 -k <seed> -T 20, +500 bp circular pad, samtools -G 12 (fails >0.5% unpaired). Host uses bwa mem -T 20 (seed 19) for refs >1 GB (e.g. hg38.analysisSet.noEBV, 194 contigs, GENCODE v50), else donor aligner."),
      mLI("ReadFilter & kept reads: ", "5–10k bp, GC 10–90%, Q≥20, DUST≤7 (w64/s32). Keeps SHOWN_LOCI=300 + all Confirmed, Probable & held loci (≤600 pairs/locus, split-first)."),
      mLI("Offline .wra.cram branch: ", "Profile B archives stream into denovo-scan (MMseqs2 KB–MB contigs), sentinel-scan, and rescan-archive; outputs merge during re-ranking."))));
}

function mDonors(m) {
  const present = K_META.filter(([k]) => (m.byKind.get(k) ?? 0) > 0), tot = Math.max(1, m.donorTotal);
  let ax = 20;
  const segs = present.map(([k, lbl, v]) => { const n = m.byKind.get(k) ?? 0, w = (n / tot) * 720, x = ax, txt = number(n), pw = Math.max(24, txt.length * 7 + 12); ax += w; return { lbl, v, n, x, w, txt, pw }; });
  const cat = mD(760, 72, "Donor library counts by category", [["t", 20, 19, `${plural(m.donorTotal, "donor sequence")} in this run`, "m-sb"], ...(segs.length ? segs.flatMap(g => [["r", g.x, 28, Math.max(1, g.w - 1.5), 22, g.v], g.w >= g.pw + 6 ? ["r", g.x + g.w / 2 - g.pw / 2, 32, g.pw, 14, "rgb(0 0 0 / 0.56)"] : null, g.w >= g.pw + 6 ? ["t", g.x + g.w / 2, 42.5, g.txt, "m-pt", "middle"] : null]) : [["bt", 20, 28, 720, 22, "line-2", "", { tx: "No donor contigs", tc: "m-ss" }]]), ["t", 20, 65, "Exact counts and shares shown in the legend below.", "m-sm"]]);
  const ds = { "stroke-dasharray": "3 2", tx: "NNNNNN", tc: "m-sb m-mono-svg" };
  const mask = mD(760, 162, "Shared 25-mer masking schematic", [
    ["t", 20, 20, "Strict kinds (virus, bacterial_te, vector, control) — 0 shared 25-mers remain", "m-sb"],
    ["r", 20, 30, 290, 26, "donor-ground", "donor", { rx: 4 }], ["bt", 128, 30, 74, 26, "human-ground", "human", { tx: "25-mer" }], ["t", 74, 47, "unique", "m-ss", "middle"], ["t", 256, 47, "unique", "m-ss", "middle"],
    ["l", 322, 43, 368, 43, "edge", mArr("ma-m")],
    ["r", 380, 30, 356, 26, "donor-ground", "donor", { rx: 4 }], ["bt", 508, 30, 86, 26, "tint-2", "edge", ds], ["t", 444, 47, "unique", "m-ss", "middle"], ["t", 666, 47, "unique", "m-ss", "middle"],
    ["t", 20, 92, "shared_te — keeps unique/low-copy shared bases for RepeatMasker scoring", "m-sb"],
    ["r", 20, 102, 290, 26, MX("k-shared", 16), "k-shared", { rx: 4 }], ["bt", 72, 102, 82, 26, "human-ground", "human", { tx: "dust / ≥50×", tc: "m-ss" }], ["bt", 190, 102, 76, 26, MX("k-shared", 28), "k-shared", { tx: "low-copy", tc: "m-ss" }],
    ["l", 322, 115, 368, 115, "edge", mArr("ma-m")],
    ["r", 380, 102, 356, 26, MX("k-shared", 16), "k-shared", { rx: 4 }], ["bt", 436, 102, 86, 26, "tint-2", "edge", ds], ["bt", 584, 102, 104, 26, MX("ok", 20), "ok", { tx: "kept & scored" }],
    ["t", 20, 152, "Ref: hg38.analysisSet.noEBV + hs1 (T2T-CHM13v2), k = 25, dust = 2.0, high-copy = 50.", "m-sm"],
  ], "", "ma-m");
  return mSec("m-donors", "2. Donor panel & shared 25-mer masking", "Human-like stretches inside viruses, vectors, and bacterial-only TEs are masked to N so human DNA cannot mimic donor DNA.", cat,
    h("div", { class: "m-row" }, present.map(([k, lbl, v]) => { const n = m.byKind.get(k) ?? 0; return h("span", { class: "m-leg" }, h("i", { class: "m-dot", style: { background: V(v) } }), `${lbl}: `, bold(number(n)), ` (${percent(n / tot)})`); })),
    mask, mFold("Masking drop thresholds & iterative bwa note", h("ul", { class: "plain small" },
      mLI("Strict kinds: ", "0 shared 25-mers left. Drops bacterial_te >50% masked; virus/vector/control share >2% or >50% masked."),
      mLI("shared_te: ", "masks only dust≥2.0 or ≥50 copies; drops share >50% or >70% masked."),
      mLI("Builders: ", "build_screen_v3.py uses exact 25-mer masking; make_donor_library.py/check_human.py also support iterative bwa masking (150 bp, step 100, ≥35 bp, ≤10% mismatch)."))));
}

function mReads() {
  const svg = mD(820, 322, "Read evidence types, PCR dedup, and diploid 30x WGS bar", [
    ["l", 368, 14, 368, 222, "ink-3", { "stroke-width": 1.4, "stroke-dasharray": "4 3" }], ["t", 368, 11, "join", "m-sm", "middle"],
    ["t", 18, 34, "Chimeric (split) read", "m-sb"], ["t", 18, 50, "Exact base proof", "m-sm"],
    ["r", 256, 28, 112, 18, "human"], ["pl", 312, 28, 50, 18, "human", "56 bp"], ["r", 368, 28, 188, 18, "donor"], ["pl", 462, 28, 50, 18, "donor", "94 bp"], ["t", 572, 41, "≥35 bp reach · ≥30 bp clear"],
    ["t", 18, 88, "Hybrid pair", "m-sb"], ["t", 18, 104, "Spanning evidence", "m-sm"],
    ["r", 216, 82, 124, 18, "human"], ["pl", 278, 82, 54, 18, "human", "150 bp"], ["l", 340, 91, 410, 91, "ink-3", { "stroke-width": 1.8 }], ["r", 410, 82, 124, 18, "donor"], ["pl", 472, 82, 54, 18, "donor", "150 bp"], ["t", 572, 95, "≥30 bp each mate · unique host"],
    ["t", 18, 142, "Cut-short (clipped)", "m-sb"], ["t", 18, 158, "Hints at host break", "m-sm"],
    ["r", 240, 136, 128, 18, "human"], ["pl", 304, 136, 48, 18, "human", "82 bp"], ["bt", 368, 136, 36, 18, "tint-2", "edge", { ...mDash, tx: "clip", tc: "m-sm" }], ["t", 572, 149, "≥5 bp clip · ≥3 frags"],
    ["t", 18, 198, "PCR duplicate collapse", "m-sb"], ["t", 18, 214, "Exact copies count ×1", "m-sm"],
    ...[182, 190, 198].flatMap(y => [["r", 228, y, 80, 7, "human", "", { rx: 2, opacity: 0.45 }], ["l", 308, y + 3.5, 344, y + 3.5, "ink-3", { opacity: 0.5 }], ["r", 344, y, 72, 7, "donor", "", { rx: 2, opacity: 0.45 }]]),
    ["l", 426, 194, 466, 194, "edge", mArr("ma-r")], ["r", 478, 185, 62, 18, "human"], ["r", 540, 185, 58, 18, "donor"], ["bt", 606, 186, 34, 16, "bg", "ink-3", { rx: 8, tx: "×3" }], ["t", 650, 198, "1 molecule"],
    ["l", 18, 234, 802, 234, "line"],
    ["t", 18, 256, "Diploid ~30× WGS — heterozygous insertions yield ~12–18× junction fragments", "m-sb"],
    ["t", 18, 280, "Allele 1 (reference)"], ["r", 188, 267, 442, 18, "human", "", { rx: 4, opacity: 0.85 }], ["pl", 409, 267, 152, 18, "human", "no insertion (~15× reads)"],
    ["t", 18, 306, "Allele 2 (inserted)"], ["r", 188, 293, 165, 18, "human", "", { rx: 4 }], ["r", 353, 293, 112, 18, "donor"], ["r", 465, 293, 165, 18, "human", "", { rx: 4 }], ["pl", 409, 293, 50, 18, "donor", "donor"], ["t", 642, 306, "~12–18× junction frags", "m-sb"],
  ], "", "ma-r");
  return mSec("m-reads", "3. How reads prove an insertion", "Three read patterns establish evidence; exact PCR copies collapse so one molecule counts once.", svg,
    mFold("Exact PCR dedup keys & evidence Rules", h("ul", { class: "plain small" },
      mLI("evidence.start_of: ", "sorted (chrom, strand, start if '+' else end) over primary segments of both mates."),
      mLI("clonality / rank.molecule: ", "primary segments without chrom (clonality); all stored parts on locus chrom (rank.molecule)."),
      mLI("Rules: ", "min_segment=20, max_overlap=30, max_gap=5, min_unique=15, min_mapped=30, unique_mapq=20."))));
}

function mFlanks() {
  const cs = cVal("confident_split"), hf = cVal("high_fragments"), nc = activeChecks().length, M = "middle";
  const t12 = TRANSFERS.filter(t => t.v.tier === 1 || t.v.tier === 2), dual = t12.filter(t => t.both_flanks).length, single = t12.length - dual;
  const fk = c => ({ style: { fill: V(c) } }), os = () => h("code", { class: "mono" }, "one_sided"), tsd = x => ["bt", x, 74, 32, 22, DK("human"), "ok", { tx: "TSD", tc: "m-pt", "stroke-width": 1.8 }];
  const hm = (x, w) => [["r", x, 74, w, 22, "human"], ["pl", x + w / 2, 76, 48, 18, "human", "Human"]];
  const jn = (x, c, lbl) => [["l", x, 50, x, 112, c, mDash], ["t", x, 45, lbl, "m-sm", M, fk(c)]];
  const svg = mD(820, 178, "Dual-sided versus single-sided insertion junctions", [
    ["r", 14, 10, 386, 158, "tint", "ok", { rx: 10 }], ["t", 207, 30, "Dual-sided (both ends found)", "m-sb", M, fk("ok")],
    ...hm(30, 72), tsd(104), ["bt", 138, 71, 138, 28, "donor-ground", "donor", { tx: "Donor" }], tsd(278), ...hm(312, 72),
    ...jn(137, "ok", "L"), ...jn(277, "ok", "R"), ["l", 137, 114, 277, 114, "ok"],
    ["t", 207, 130, "L & R ≤500 bp on host (ideally ≤25 bp gap)", "m-ss", M], ["t", 207, 148, "Same donor contig · exact ends + TSD scar", "m-sm", M],
    ["r", 420, 10, 386, 158, "tint", "warn", { rx: 10 }], ["t", 613, 30, "Single-sided (one end found)", "m-sb", M, fk("warn")],
    ...hm(436, 96), ["bt", 534, 71, 134, 28, "donor-ground", "donor", { tx: "Donor" }], ["bt", 670, 74, 120, 22, "tint-2", "warn", { ...mDash, tx: "end not found", tc: "m-ss" }],
    ...jn(533, "ok", "L"), ...jn(669, "warn", "?"),
    ["t", 613, 130, "Only one join resolved within 500 bp on host", "m-ss", M], ["t", 613, 148, "Deletion/rearrangement >500 bp, repeat, or low cov.", "m-sm", M],
  ]);
  const rows = [
    ["What it means", "L (Human → Donor) and R (Donor → Human) proven joins (≥35 bp reach, ≥30 bp clear) on one donor contig ≤500 bp apart (not a masked-patch sandwich).", "Only one proven join resolved within that 500 bp window."],
    ["Strength of evidence", "Stronger structural proof — pins down span, host gap, and TSD scar.", "Still real when well supported, but easier for chimeric artifacts to mimic when thin."],
    ["Bar to reach Confirmed", `Lower — ≥${number(cs)} proven split frags (even with 0 hybrid pairs).`, ["Stricter — ≥", bold(number(hf)), " proven split frags ", bold("and"), " ≥1 counted spanning pair (else Probable)."]],
    ["Checklist score & ranking", `Host-gap (≤25 bp) runs (at most ${nc}/${nc} checks); two-sided strand_bias runs (n≥6).`, ["Host-gap ", bold("n/a"), ` (at most ${nc - 1}/${nc - 1} checks — not a fail); `, os(), " badge is transparency only; strand_bias skipped (one flank clusters on one strand)."]],
    ["TE / retrovirus scars", "Can confirm both outer TIR/LTR ends + TSD length (TSD + TIR/LTR ✓).", "Can confirm one outer end (TIR/LTR end); TSD needs both ends."],
    ["Common causes", "Clean integration (HEK293 HAdV-5, HIV-1, canonical cut-and-paste TE).", "Host deletion/rearrangement >500 bp (HeLa HPV18 & KSHV), repeat flank, or low/subclonal coverage."],
  ];
  const tbl = h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" },
    h("thead", null, h("tr", null, ["Aspect", "Dual-sided (both ends)", "Single-sided (one end)"].map(t => h("th", { scope: "col" }, t)))),
    h("tbody", null, rows.map(([a, d, o]) => h("tr", null, h("th", { scope: "row" }, a), h("td", null, d), h("td", null, o))))));
  return mSec("m-flanks", "4. Single-sided vs. dual-sided insertions", "Both ends give stronger proof; well-supported single-sided joins can still reach Confirmed.", svg, tbl,
    h("div", { class: "m-card" }, h("h3", null, "Why single-sided doesn't hurt the checklist score"),
      h("ul", { class: "ev-bullets small" },
        h("li", null, bold("Real biology: "), "viral and cancer integrations often delete kb of host DNA or sit beside repeats — failing ", os(), " would bury real controls (HeLa HPV18 & KSHV)."),
        h("li", null, bold("Higher Confirmed bar: "), `single-sided calls need ≥${number(hf)} split fragments + ≥1 spanning pair (vs. ≥${number(cs)} split when both ends are found).`),
        h("li", null, bold("Neutral host-gap check: "), "host-gap is marked ", bold("n/a"), " (not a fail), and ", os(), " flags which calls show one end only."))),
    h("div", { class: "m-row" }, h("span", { class: "m-kv" }, `In this run (Confirmed/Probable): ${number(dual)} dual-sided · ${number(single)} single-sided`)));
}

function mChance(m) {
  const G = m.G, r = cVal("gap") + 150, a = cVal("alpha"), px = 62, py = 24, pw = 668, ph = 186;
  const xOf = v => px + (clamp(Math.log10(Math.max(v, 10)), 1, 6) - 1) / 5 * pw;
  const yMax = Math.max(10, Math.ceil(Math.max(10, sigNeeded(1e6, G, r, a)) / 2) * 2), yOf = k => py + ph - clamp(k - 1, 0, yMax - 1) / (yMax - 1) * ph;
  const pts = []; let prev = null;
  for (let i = 0; i <= 150; i++) { const n = Math.round(10 ** (1 + i / 30)), k = sigNeeded(n, G, r, a), x = xOf(n); if (prev != null && k !== prev) pts.push(`${fixed(x, 1)},${fixed(yOf(prev), 1)}`); pts.push(`${fixed(x, 1)},${fixed(yOf(k), 1)}`); prev = k; }
  const cross = []; let last = sigNeeded(1, G, r, a);
  for (let e = 1; e < 6; e += 0.02) { const n = Math.round(10 ** e), k = sigNeeded(n, G, r, a); if (k > last && k <= 6) { let lo = Math.max(1, Math.round(10 ** (e - 0.02))), hi = n; while (lo < hi) { const mid = (lo + hi) >> 1; if (sigNeeded(mid, G, r, a) >= k) hi = mid; else lo = mid + 1; } cross.push([lo, k]); last = k; } }
  const dots = m.done.filter(sp => finite(sp.alone) && sp.alone >= 0).map((sp, i) => { const k = sigNeeded(sp.alone, G, r, a); return tipOn(s("circle", { cx: fixed(xOf(sp.alone), 1), cy: fixed(yOf(k) + ((i % 3) - 1) * 4, 1), r: 4.5, fill: "var(--donor)", stroke: "var(--bg)", "stroke-width": 1.4, class: "m-dot-h" }), () => [sp.name, `${number(sp.alone)} stray fragments`, `needs ≥${k} for E < ${a}`]); });
  const ys = Array.from({ length: Math.floor((yMax - 2) / (yMax > 12 ? 2 : 1)) + 1 }, (_, i) => 2 + i * (yMax > 12 ? 2 : 1));
  const svg = mD(760, 256, `Minimum fragments for E < ${a} vs sample noise`, [
    s("polygon", { points: `${px},${py} ${pts.join(" ")} ${px + pw},${py}`, fill: "var(--ok)", opacity: 0.1 }),
    ...ys.flatMap(k => [["l", px, yOf(k), px + pw, yOf(k), "line"], ["t", px - 10, yOf(k) + 4, String(k), "m-sm m-num", "end"]]),
    ...[[10, "10"], [100, "100"], [1e3, "1k"], [1e4, "10k"], [1e5, "100k"], [1e6, "1M"]].flatMap(([v, l]) => [["l", xOf(v), py, xOf(v), py + ph, "line"], ["t", xOf(v), py + ph + 17, l, "m-sm m-num", "middle"]]),
    ["l", px, py + ph, px + pw, py + ph], ["l", px, py, px, py + ph],
    s("polyline", { points: pts.join(" "), fill: "none", stroke: "var(--t1)", "stroke-width": 2.3 }),
    ...cross.flatMap(([n, k]) => [["c", xOf(n), yOf(k), 3.5, "t1"], ["t", xOf(n) + 5, yOf(k) - 7, `${number(n)} → ${k}`, "m-ss m-num"]]),
    ...dots,
    ["t", px + pw - 8, py + 18, `Pass zone (E < ${a})`, "m-sb", "end", { style: { fill: "var(--ok)" } }],
    ["t", px + pw / 2, 245, "Sample noise: stray fragments landing alone (log₁₀)", "m-ss", "middle"],
    ["t", 16, py + ph / 2, "Min frags", "m-ss", "middle", { transform: `rotate(-90 16 ${py + ph / 2})` }],
  ]);
  return mSec("m-chance", "5. Significance & chance math", "Wallaby separates random matches inside one read from random stray fragments colliding at one place.",
    h("div", { class: "m-two" },
      h("div", { class: "m-card" }, h("h3", null, "1. Inside one read"), h("p", { class: "small" }, "Chance rate 2L/4ᵃ. For a 9 kb donor in 300 M reads, 20 bp hits ~10 reads; 24 bp hits ~0.04. Independent fragments must agree at one base.")),
      h("div", { class: "m-card" }, h("h3", null, "2. At one place"), h("p", { class: "small" }, "Noise λ = max(alone, 1) / G. Threshold k rises logarithmically with stray fragments, staying sensitive in infected samples."))),
    svg, h("p", { class: "note" }, dots.length ? `Orange dots show ${plural(dots.length, "finished sample")} with stray-fragment counts.` : "No finished samples report stray-fragment noise yet; curve uses this run's G, reach, and α."),
    mFold("Exact equations (wallaby/significance.py)", h("ul", { class: "plain small" },
      mLI("Single: ", `reach = gap+150 = ${number(r)} bp. E(k) = G·λ·e^(−λr)·q^(k−1), q = 1−e^(−λr), cutoff log₁₀(α) = ${fixed(Math.log10(a), 3)}.`),
      mLI("Joint: ", "log₁₀(E) = log₁₀(G/r) + Σ fᵢ·log₁₀(1−e^(−rateᵢ·r)). Chance cannot rule out repeats/homology — the artifact gate does."))));
}

function mTiers() {
  const a = cVal("alpha"), M = "middle";
  const svg = mD(880, 244, "Evidence level decision tree and proof floor", [
    ["r", 12, 82, 134, 62, "tint", "line-2", { rx: 8 }], ["t", 79, 108, "Candidate locus", "m-sb", M], ["t", 79, 126, `≥${cVal("min_reads")}r · ≥${cVal("min_fragments")}f`, "m-sm", M],
    ["l", 146, 113, 178, 113, "edge", mArr("ma-t")],
    ["r", 182, 82, 128, 62, "tint-2", "edge", { rx: 8 }], ["t", 246, 108, `E < α (${a})?`, "m-sb", M], ["t", 246, 126, "Not chance", "m-sm", M],
    ["l", 246, 144, 246, 182, "edge", mArr("ma-t")], ["t", 254, 168, "NO", "m-sm"],
    ["r", 178, 186, 136, 46, "tint", "t4", { rx: 8, "stroke-width": 2 }], ["t", 246, 206, "Weak", "m-sb", M], ["t", 246, 222, "could be chance", "m-sm", M],
    ["l", 310, 113, 344, 113, "edge", mArr("ma-t")], ["t", 327, 104, "YES", "m-sm", M],
    ["r", 348, 68, 168, 90, "human-ground", "human", { rx: 8 }], ["t", 432, 91, "Proof floor", "m-sb", M], ["t", 432, 110, "≥35 bp reach (≥30 clear)", "m-sm", M], ["t", 432, 126, "≥5 counted pairs (≥30 bp)", "m-sm", M], ["t", 432, 142, "donor present (AS ≥ 30)", "m-sm", M],
    ["l", 516, 113, 550, 113, "edge", mArr("ma-t")],
    ["r", 554, 58, 148, 110, "donor-ground", "warn", { rx: 8 }], ["t", 628, 80, "Artifact gate", "m-sb", M], ["t", 628, 98, "vector · control · chrM", "m-sm", M], ["t", 628, 114, "unplaced · <50% uniq", "m-sm", M], ["t", 628, 130, "masked patch · clipped", "m-sm", M], ["t", 628, 146, "shared TE in repeat", "m-sm", M],
    ["l", 702, 88, 738, 56, "ok", mArr("ma-t")], ["t", 712, 58, "PASS", "m-sm", "end", { style: { fill: V("ok") } }],
    ["r", 742, 20, 126, 54, "tint", "t1", { rx: 8, "stroke-width": 2.2 }], ["t", 805, 42, "Confirmed", "m-sb", M], ["t", 805, 59, "Probable", "m-ss", M],
    ["l", 702, 138, 738, 176, "warn", mArr("ma-t")], ["t", 708, 174, "FAIL", "m-sm", "end", { style: { fill: V("warn") } }],
    ["r", 742, 158, 126, 68, "tint", "t3", { rx: 8, "stroke-width": 2, "stroke-dasharray": "5 3" }], ["t", 805, 180, "Possible (held)", "m-sb", M], ["t", 805, 197, "lowered from top", "m-sm", M], ["t", 805, 213, "reads kept for audit", "m-sm", M],
    ["l", 432, 158, 432, 204, "edge", mDash], ["l", 432, 204, 520, 204, "edge", mArr("ma-t")], ["t", 424, 196, "below top levels", "m-sm", "end"],
    ["r", 524, 184, 178, 40, "tint", "t3", { rx: 8, "stroke-width": 1.6 }], ["t", 613, 202, "Possible (not held)", "m-sm", M], ["t", 613, 216, "e.g. 2 split · 2 pairs", "m-sm", M],
  ], "", "ma-t");
  return mSec("m-tiers", "6. Evidence levels & false-positive guards", PROVEN_BY_ENGINE ? "Confirmed and Probable pass the proof floor and artifact gate; lower levels catch modest or chance-level calls." : "Older engine run: page checklist still runs beside engine levels.", svg,
    h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" },
      h("thead", null, h("tr", null, ["Level", "Requirements"].map(t => h("th", { scope: "col" }, t)))),
      h("tbody", null, TIERS.map(t => h("tr", null, h("th", { scope: "row" }, evidence(t.tier)), h("td", null, h("ul", { class: "ev-bullets small" }, tierBullets(t.tier).map(b => h("li", null, "• ", b))))))))),
    h("div", { class: "m-card" }, h("h3", null, "5 false-positive guards"),
      h("ul", { class: "plain small" },
        mLI("1. Reagent vs normal flora: ", "Unexpected contaminants cap at Possible (Weak if ≥0.5% or recurring identical joins; never germline). Expected flora only warn."),
        mLI("2. PCR chimeras & long overlap: ", ">4× dup reads at 1 host start or >20 bp shared join sequence cap at Possible (>10 bp warns)."),
        mLI("3. Mitochondrial, human repeats & vectors: ", "chrM, shared TEs in RepeatMasker repeats, <50% unique reads, or plasmid/vector backbones cap at Possible."),
        mLI("4. Archived-read assembly: ", "Quality-dropped archives omit base scores (no fake Q40), require ≥85%/col (≥95% at ≥20×) and ≥90% mean; clean contigs cap at Probable until long reads confirm."),
        mLI("5. Methylation & Hi-C guards: ", "Mammalian 5mC CpG only (6mA/4mC skipped), CGI-masked, local host baseline. Trans-only Hi-C never upgrades."))));
}

function mAddons() {
  const M = "middle", px = 54, py = 20, pw = 660, ph = 132, xOf = i => px + i * (pw / 4), yOf = p => py + ph - (p / 100) * ph;
  const pts = [[0, "5% VAF", 0.4, 8.2], [1, "10% VAF", 5.4, 32.7], [2, "20% VAF", 37.7, 76.6], [3, "30% VAF", 72.1, 94.0], [4, "50% clonal", 97.2, 99.6]];
  const poly = idx => pts.map(([i, , a, b]) => `${xOf(i).toFixed(0)},${yOf(idx ? b : a).toFixed(1)}`).join(" ");
  const svg = mD(760, 184, "Bulk 37.3x WGS sensitivity vs clonal founding heterozygous insertion", [
    ...[0, 25, 50, 75, 100].flatMap(p => [["l", px, yOf(p), px + pw, yOf(p), "line"], ["t", px - 8, yOf(p) + 4, `${p}%`, "m-sm m-num", "end"]]),
    s("polyline", { points: poly(1), fill: "none", stroke: "var(--t2)", "stroke-width": 2, "stroke-dasharray": "4 2" }),
    s("polyline", { points: poly(0), fill: "none", stroke: "var(--t1)", "stroke-width": 2.4 }),
    ...pts.flatMap(([i, lbl, t1, t2]) => [["c", xOf(i), yOf(t1), 4, "t1"], ["t", xOf(i), yOf(t1) - 8, `${t1}%`, "m-ss m-num", M], ["c", xOf(i), yOf(t2), 3.2, "t2"], ["t", xOf(i), py + ph + 16, lbl, "m-ss", M]]),
    ["t", px + 8, py + 14, "Solid: Confirmed (≥5 split) · Dashed: Probable (≥3 split)", "m-sm"],
  ]);
  const rows = [
    ["Clonal & long reads", "Add clonal/organoid/crypt TOMLs (founding het ~50% VAF; WGA/MDA/PTA flagged) + open HiFi/ONT R10.4.1 (Q20+ simplex/duplex, ~5–20%)."],
    ["Tissue & intracellular", "Add open mucosal (colon, gastric, oral, CF) & intracellular (Chlamydia, Salmonella, Mycobacterium, Rickettsia) runs; fallback to cell-line subclones & tumor–normal WGS where dbGaP/EGA blocks."],
    ["Ref-free .wra.cram", "Offline denovo-scan streams CRAM ('rc') per chrom, allows −25≤tsd_bp≤30 (overhang≠ref), mate-bridges >~200 bp stubs, masks low-complexity, feeds KB–MB contigs to separate MMseqs2 container (12G split-mem)."],
    ["Phage+IS & chrM", "Sibling screen_v4_addon (phages/ICEs/composites, IS/phage edge profiles; ≥100 MB shifts auto_seed to 22). chrM stays at Possible (mitochondrial watch lane)."],
    ["5mC & Hi-C", "Strict mammalian 5mC CpG (no 6mA/4mC, CGI-masked, local host baseline) + optional cis Hi-C hook (skips low-VAF). Background screening feeds re-ranking."],
  ];
  const tbl = h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" },
    h("thead", null, h("tr", null, ["Gap", "Plain-English upgrade"].map(t => h("th", { scope: "col" }, t)))),
    h("tbody", null, rows.map(([a, b]) => h("tr", null, h("th", { scope: "row" }, a), h("td", null, b))))));
  return mSec("m-addons", "Cross-species transposon add-ons & clonality math", "At 37.3× bulk WGS (150 bp, ≥35 bp overhangs), rare somatic jumps are mostly invisible unless sampled clonally or with long reads.", svg, tbl);
}

function mLongRead() {
  const ticks = [42, 74, 108, 146, 290, 326, 360, 412, 466, 610, 646, 682, 720];
  const svg = mD(760, 126, "Single-molecule host-insert-host read with 5mC CpG concordance vs unmethylated contaminant", [
    ["t", 16, 22, "Real integrated DNA — single molecule spans both flanks, 5mC CpG matches flanking host", "m-sb"],
    ["r", 16, 36, 228, 20, "human"], ["r", 244, 36, 272, 20, "donor"], ["r", 516, 36, 228, 20, "human"],
    ["pl", 130, 36, 60, 20, "human", "host L"], ["pl", 380, 36, 84, 20, "donor", "insert (5mC)"], ["pl", 630, 36, 60, 20, "human", "host R"],
    ...ticks.map(x => ["c", x, 31, 3.2, "ok"]),
    ["t", 16, 82, "Unmethylated contaminant / bacterial 6mA — skipped or discordant (CGI-masked loci marked ?)", "m-ss"],
    ["r", 16, 94, 228, 18, "human"], ["r", 244, 94, 272, 18, "donor", "", { opacity: 0.45 }], ["r", 516, 94, 228, 18, "human"],
    ...[42, 74, 108, 146, 610, 646, 682, 720].map(x => ["c", x, 89, 3, "ok"]),
    ...[290, 326, 360, 412, 466].map(x => ["c", x, 89, 3, "line-2"]),
  ]);
  const rows = [
    ["Profile B .wra.cram keeps", "Both primary mates if either is unmapped/half-mapped, supplementary/split, discordant, end-clipped ≥8 bp (≥5 bp MAPQ=0), indel ≥3 bp, or NM>3.5%."],
    ["Profile B drops", "Post-fastp Q-scores (omitted on rescan instead of fake Q40), original QNAMEs (sequential integers), 0x900 extra records, and clean ref-spanning pairs."],
    ["Long-read tag rule", "ONT: samtools fastq -T MM,ML,Mm,Ml,dx | minimap2 -ax map-ont -Y -y (-y copies tags, -Y soft-clips). Keeps dx:i:1 duplex & Q20+ simplex. Only ROI BAM slices are archived."],
  ];
  const tbl = h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" },
    h("thead", null, h("tr", null, ["Topic", "What Wallaby stores, checks & enforces"].map(t => h("th", { scope: "col" }, t)))),
    h("tbody", null, rows.map(([a, b]) => h("tr", null, h("th", { scope: "row" }, a), h("td", null, b))))));
  return mSec("m-longread", "Long-read 5mC methylation & Profile B .wra.cram archive", "Uninterrupted host→insert→host reads with strict mammalian 5mC CpG scoring (bacterial 6mA/4mC dropped) and selective archive retention.", svg, tbl);
}

function mAgeing() {
  const M = "middle";
  const flow = mD(860, 148, "Ageing verdict pipeline from Overview calls to 4-state verdict", [
    ["r", 12, 16, 184, 58, "tint", "line-2", { rx: 8 }], ["t", 104, 41, "Overview calls", "m-sb", M], ["t", 104, 59, "Confirmed + Probable bio", "m-sm", M],
    ["l", 196, 45, 224, 45, "edge", mArr("ma-ag")],
    ["r", 228, 16, 184, 58, "human-ground", "human", { rx: 8 }], ["t", 320, 41, "Aged primary cells", "m-sb", M], ["t", 320, 59, "Clonal + HiFi + gated ONT", "m-sm", M],
    ["l", 412, 45, 440, 45, "edge", mArr("ma-ag")],
    ["r", 444, 16, 184, 58, "donor-ground", "donor", { rx: 8 }], ["t", 536, 41, "2-gate calibration", "m-sb", M], ["t", 536, 59, "Viral + ≥85% MEI recall", "m-sm", M],
    ["l", 628, 45, 656, 45, "edge", mArr("ma-ag")],
    ["r", 660, 16, 186, 58, "tint-2", "ok", { rx: 8, "stroke-width": 1.8 }], ["t", 753, 41, "4-state verdict", "m-sb", M], ["t", 753, 59, "Rise · <0.10 · <0.01 · gather", "m-sm", M],
    ["r", 12, 96, 260, 38, "tint", "k-virus", { rx: 8, "stroke-dasharray": "4 2" }], ["t", 142, 119, "Viruses → positive baseline only", "m-ss", M],
    ["r", 296, 96, 268, 38, "tint", "k-ctrl", { rx: 8, "stroke-dasharray": "4 2" }], ["t", 430, 119, "Negative controls → FP noise floor", "m-ss", M],
    ["r", 588, 96, 258, 38, "tint", "warn", { rx: 8, "stroke-dasharray": "4 2" }], ["t", 717, 119, "Possible / Weak → excluded", "m-ss", M],
  ], "", "ma-ag");
  const rows = [
    ["Evidence levels", "Only Confirmed and Probable (non-chimera, non-human-paralog) count. Possible (incl. held back) and Weak stay in Overview & the breakdown matrix only."],
    ["Donor categories", "Foreign eukaryotic TEs, Bacterial MGEs, and Microbes, fungi & diet form the test signal. Viruses & phages serve as Wave 0 positive baselines; Human TE controls check recall & supply the ~0.2/cell LINE-1 yardstick; Negative controls measure the false-positive floor."],
    ["Single-cell power", "Clonal colonies (~0.85 cells; WGA excluded), PacBio HiFi (~10.2 cells), ONT (~6.0 cells once single-molecule FP < 0.001/sample), Bulk WGS (0 single-cell credit; spots clonal expansions & viral baselines). Each sample is scaled by age / 70."],
    ["Same-study age slopes", "Computed strictly inside one (study, tissue, modality, prep, sequencer, disease arm) with ≥10 aged samples spanning ≥25 yr (≥3 per young/old third); uses donor-clustered bootstrap 95% CIs and 400 donor-level permutations."],
    ["Cell-death & survivorship", "Separates dividing clonal colonies from primary long reads (which also capture non-dividing/senescent cells), and inflates upper limits by 1 / (1 − p_lethal) (15% default, 50% strict) for insertions that kill cells before sampling."],
    ["Harmless vs. essential spots", "Hard-gated at ≥30 Confirmed/Probable foreign calls; excludes 26 clonal-hematopoiesis cancer genes (DNMT3A, TET2, ASXL1, TP53, etc.) that expand clonally in blood."],
  ];
  const tbl = h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" },
    h("thead", null, h("tr", null, ["Rule", "How the Ageing tab handles it"].map(t => h("th", { scope: "col" }, t)))),
    h("tbody", null, rows.map(([a, b]) => h("tr", null, h("th", { scope: "row" }, a), h("td", null, b))))));
  return mSec("m-ageing", "How the Ageing tab tests lateral gene transfer", "Bridges Overview calls and Samples into an exact test of whether non-viral foreign DNA accumulates with human age.", flow, tbl,
    mFold("Exact ageing equations & statistical cutoffs", h("ul", { class: "plain small" },
      mLI("Common currency: ", "age-70 cell-genomes = Σ(n_eff × age) / 70 across aged primary samples."),
      mLI("Zero-background 95% limit: ", "exact one-sided Garwood Poisson upper bound (2.996 / age-70 cells when k = 0)."),
      mLI("With negative controls (b > 0): ", "conservative background-adjusted Poisson ratio P(X ≤ k | s + b) / P(X ≤ k | b) = 0.05."),
      mLI("Cell-death allowance: ", "limit_adj = limit / (1 − p_lethal), with p_lethal = 0.15 (default, ×1.18) or 0.50 (strict, ×2.0)."),
      mLI("Verdict cutoffs: ", "Supported if same-study slope > 0 (p < 0.01), ≥2 studies, ≥4 foreign calls; Major driver ruled out ≤ 0.10 / cell; Minor co-factor ruled out ≤ 0.01 / cell."),
      mLI("Age-70 human benchmarks: ", "~2,000 SNVs, ~200 indels, ~1.5 SVs, and ~0.20 endogenous LINE-1 insertions per cell."))),
    h("div", { class: "m-row" }, h("a", { href: address("ageing") }, "Open Ageing verdict tab →")));
}

function mTrapSvg(k) {
  const S = [
    ["Short overhang", [["l", 128, 10, 128, 58, "ink-3", mDash], ["r", 24, 26, 86, 16, "human"], ["r", 110, 26, 18, 16, "t4", "", { rx: 1 }], ["r", 128, 26, 22, 16, "donor", "", { rx: 2 }], ["t", 119, 20, "shared", "m-sm", "middle"], ["t", 139, 55, "<35 bp", "m-sm", "middle"]]],
    ["Short mates", [["r", 28, 26, 72, 16, "human"], ["l", 100, 34, 146, 34, "ink-3", { "stroke-dasharray": "2 2" }], ["r", 146, 26, 26, 16, "donor", "", { rx: 2 }], ["t", 159, 20, "21 bp", "m-sm", "middle"], ["t", 110, 58, "<30 bp fails to count", "m-sm", "middle"]]],
    ["Donor absent", [["t", 22, 23, "Frags", "m-sm"], ["r", 100, 13, 98, 12, "human", "", { rx: 2 }], ["t", 22, 46, "AS≥30", "m-sm"], ["r", 100, 36, 22, 12, "donor", "", { rx: 2 }], ["t", 110, 62, "≥3 & >2× donor reads", "m-sm", "middle"]]],
    ["Double-clipped mate", [["bt", 22, 25, 48, 16, "tint-2", "edge", { "stroke-dasharray": "2 2", tx: "30S", tc: "m-ss" }], ["r", 70, 25, 48, 16, "human", "", { rx: 2 }], ["pl", 94, 25, 36, 16, "human", "30M"], ["bt", 118, 25, 80, 16, "tint-2", "edge", { "stroke-dasharray": "2 2", tx: "91S", tc: "m-ss" }], ["t", 110, 58, "≥50% clips ≥5 bp both ends", "m-sm", "middle"]]],
    ["Masked patch", [["r", 24, 25, 62, 16, "donor"], ["r", 86, 25, 48, 16, "human", "", { rx: 2 }], ["r", 134, 25, 62, 16, "donor"], ["pl", 55, 25, 22, 16, "donor", "D"], ["pl", 110, 25, 38, 16, "human", "host"], ["pl", 165, 25, 22, 16, "donor", "D"], ["t", 110, 58, "L>R · 0 discordant", "m-sm", "middle"]]],
    ["Vector split-vote", [["bt", 18, 22, 54, 22, MX("k-bact"), "k-bact", { tx: "Tn3:5", tc: "m-ss" }], ["bt", 82, 9, 56, 14, "tint-2", "k-vec", { tx: "pUC19", tc: "m-sm" }], ["bt", 82, 26, 56, 14, "tint-2", "k-vec", { tx: "pT2_SB", tc: "m-sm" }], ["bt", 82, 43, 56, 14, "tint-2", "k-vec", { tx: "pBR322", tc: "m-sm" }], ["l", 140, 33, 154, 33], ["bt", 156, 22, 46, 22, MX("k-vec", 24), "k-vec", { tx: "sink" }], ["t", 110, 66, "≥40% vec → lab_vector", "m-sm", "middle"]]],
    ["Repeat, chrM, unplaced", [["bt", 18, 17, 56, 14, "tint-2", "edge", { tx: "rep 1", tc: "m-sm" }], ["bt", 18, 35, 56, 14, "tint-2", "edge", { tx: "rep 2", tc: "m-sm" }], ["bt", 90, 17, 54, 32, MX("warn", 18), "warn", { tx: "chrM" }], ["bt", 152, 17, 52, 32, MX("warn", 18), "warn", { tx: "chrUn" }], ["t", 110, 63, "<50% uniq · MT · decoy", "m-sm", "middle"]]],
    ["Human TE and control", [["r", 20, 23, 96, 20, "human-ground", "human"], ["bt", 46, 23, 44, 20, MX("k-shared", 24), "k-shared", { tx: "TE" }], ["bt", 130, 23, 70, 20, MX("k-ctrl", 22), "k-ctrl", { tx: "ctrl TE" }], ["t", 110, 58, "0 bp inside · control TE", "m-sm", "middle"]]],
  ][k];
  return mD(220, 70, S[0], S[1], "m-tsvg");
}

function mTraps() {
  const cards = [
    ["1. Short overhang", 0, ["short_overhang"], "No read reaches ≥35 bp each side with ≥30 unique bases past shared bases."],
    ["2. Few pairs count", 1, ["short_mates"], "Hybrid pair fails if human mate <30 bp or outside 50 bp margin, or donor mate <30 bp."],
    ["3. Donor absent", 2, ["donor_absent"], "Per sample on winning virus contig: ≥3 frags yet >2× AS≥30 reads."],
    ["4. Double-clipped mates", 3, ["clipped_mates"], "Unresolved locus; ≥50% of ≥3 unique human-side parts clipped ≥5 bp both ends (30S30M91S)."],
    ["5. Masked donor repeat patch", 4, ["masked_patch"], "Donor|host|donor sandwich (L>R, start≥R−5, stop≤L+5) with 0 discordant pairs."],
    ["6. Vector-priority split-vote", 5, ["lab_vector"], "≥40% vector votes & >non-vector top, vector split≥2, or plasmid-risk internal break."],
    ["7. Repeat / chrM / unplaced", 6, ["low_uniqueness", "mitochondrial", "unplaced_contig"], "<50% unique (even resolved), chrM/MT, or (chr)Un(_|$), _(random|alt|fix|decoy), chrEBV, EBV, hs37d5, HLA-*, GL*, KI*."],
    ["8. Human TE & control", 7, ["known_human_te_site", "negative_control"], "Shared TE in RepeatMasker repeat (0 bp; flanks & bacterial TEs warn) or control TE."],
  ];
  return mSec("m-traps", "7. Confirmed/Probable artifact gate — 8 traps", "Each trap caps at Possible (reads kept). Confirmed & Probable hold nuclear candidates only.",
    h("div", { class: "m-traps" }, cards.map(([t, k, codes, d]) => h("article", { class: "m-trap" }, h("div", { class: "m-th" }, h("b", null, t), mPill("Caps at Possible", "warn")), mTrapSvg(k), h("p", { class: "small" }, d), h("div", { class: "m-tf" }, codes.map(c => h("span", { class: "m-kv" }, `${cautionWord(c)}: `, tally({ caution: c, tier: "all" }, number, { none: "0" }))))))));
}

function mTe() {
  const svg = mD(820, 192, "Canonical transposition versus internal random break", [
    ["r", 14, 10, 384, 170, "tint", "ok", { rx: 10 }], ["t", 206, 31, "Canonical transposition ✓", "m-sb", "middle", { style: { fill: V("ok") } }],
    ["r", 32, 78, 70, 22, "human"], ["bt", 104, 78, 34, 22, DK("human"), "ok", { tx: "TSD", tc: "m-pt", "stroke-width": 1.8 }],
    ["r", 140, 75, 132, 28, "donor-ground", "donor"], ["bt", 140, 75, 26, 28, DK("donor"), "", { tx: "TIR", tc: "m-pt" }], ["bt", 246, 75, 26, 28, DK("donor"), "", { tx: "TIR", tc: "m-pt" }], ["t", 206, 93, "TE / LTR", "m-sb", "middle"],
    ["bt", 274, 78, 34, 22, DK("human"), "ok", { tx: "TSD", tc: "m-pt", "stroke-width": 1.8 }], ["r", 310, 78, 70, 22, "human"],
    ["l", 139, 50, 139, 118, "ok", mDash], ["l", 273, 50, 273, 118, "ok", mDash],
    ["t", 206, 132, "Outer TIR/LTR ends (±15 bp tolerance)", "m-ss", "middle"], ["t", 206, 150, "Staggered cut duplicates TSD flanks", "m-sm", "middle"], ["t", 206, 168, "MH-adjusted: [obs − mhL − mhR, obs]", "m-sm", "middle"],
    ["r", 422, 10, 384, 170, "tint", "warn", { rx: 10 }], ["t", 614, 31, "Internal random break", "m-sb", "middle", { style: { fill: V("warn") } }],
    ["r", 442, 78, 92, 22, "human"], ["bt", 536, 75, 156, 28, "donor-ground", "warn", { "stroke-dasharray": "4 2", tx: "middle fragment", tc: "m-ss" }], ["r", 694, 78, 92, 22, "human"],
    ["l", 535, 50, 535, 118, "warn", mDash], ["l", 693, 50, 693, 118, "warn", mDash],
    ["t", 614, 132, "Joins lie inside body, not at TIR/LTR end", "m-ss", "middle"], ["t", 614, 150, "No matching TSD duplication", "m-sm", "middle"], ["t", 614, 168, "plasmid-risk + internal → Possible (lab vector)", "m-sm", "middle"],
  ]);
  const ex = [["HIV-1", "5 bp TSD · LTR", "1/634/9086/9719 & 1/180/8632/9181"], ["HTLV-1", "6 bp TSD · LTR", "1/404/7927/8507"], ["Tn5/Tn10/IS1", "9 bp TSD · TIR", "Tn5/Tn10 carry plasmid risk"], ["IS26", "8 bp TSD · TIR", "bacterial IS6"], ["piggyBac", "4 bp TTAA · TIR", "plasmid-risk element"], ["DNA viruses", "terminal: none", "viral integration (no warning)"]];
  return mSec("m-te", "8. Mechanistic TE fingerprinting (TIR/LTR & TSD)", "Active transposition leaves staggered TSDs at exact outer ends; plasmid shearing breaks randomly inside.", svg,
    h("div", { class: "m-ex-g" }, ex.map(([a, b, c]) => h("div", { class: "m-ex" }, h("b", null, a), h("span", { class: "m-ok" }, b), h("small", { class: "muted" }, c)))));
}

function mGroups(m) {
  const tot = Math.max(1, SAMPLES.length);
  return mSec("m-groups", "9. Sample groups, depth & Donor RPM", "Five sample groups; use Cohort only to exclude lab controls.",
    h("div", { class: "m-gg" }, SAMPLE_GROUPS.map(g => { const n = m.gc.get(g.key) ?? 0; return h("div", { class: "m-tile" }, h("span", { class: `dtag ${g.cls}` }, g.label), h("b", { class: "m-tv" }, number(n)), h("small", { class: "muted" }, `${g.role === "cohort" ? "Cohort only" : "Control"} · ${percent(n / tot)}`)); })),
    m.ungrp ? h("p", { class: "note" }, `${plural(m.ungrp, "sample")} lacked metadata and ${m.ungrp === 1 ? "is" : "are"} ungrouped.`) : null,
    h("div", { class: "m-two" },
      h("div", { class: "m-card" }, h("h3", null, "WGS depth formula"),
        h("ul", { class: "ev-bullets small" },
          h("li", null, bold("Formula: "), "Depth = sequenced × (R1 + R2) / genome."),
          h("li", null, bold("Exact vs estimate: "), "explicit depth_x or read-length curves give exact values (33×); fallbacks show a tilde (~42×)."),
          h("li", null, bold("RNA-seq: "), "depth is hidden on RNA-seq runs."))),
      h("div", { class: "m-card" }, h("h3", null, "Donor DNA in sample (RPM)"),
        h("ul", { class: "ev-bullets small" },
          h("li", null, bold("Meaning: "), "Matching donor reads per million read pairs (adjusts for 30× vs 60× depth)."),
          h("li", null, bold("Heatmap colors: "), "orange without outline = free or background DNA; outlined number = putative insertions in human DNA."),
          h("li", null, bold("Red flag: "), "almost no donor DNA beside an insertion flags a likely false positive.")))),
    mFold("Group precedence rules", h("ol", { class: "how small" },
      h("li", null, "Valid sample_group wins; all metadata empty → ungrouped."),
      h("li", null, "No age + cell_line/HeLa/HEK293/293T/BC-3/PEL → Control (cell line); DOID:526/HIV-1/positive control/LV- → Control (primary)."),
      h("li", null, "Non-empty cell_line → Control (cell line)."),
      h("li", null, "Blood/PBMC/saliva/marrow → Primary tumor if hematologic malignancy (not normal/adjacent), else Blood / saliva; else tumor regex → Primary tumor, or Solid tissue."))));
}

function mThresholds() {
  const tbl = rows => h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" }, h("thead", null, h("tr", null, ["Parameter", "Value", "Role"].map((t, i) => h("th", { scope: "col", class: i === 1 ? "r" : "" }, t)))),
    h("tbody", null, rows.map(([k, v, d]) => h("tr", null, h("th", { scope: "row" }, h("code", { class: "mono" }, k)), h("td", { class: "r m-num" }, bold(v)), h("td", null, d))))));
  return mSec("m-thr", "10. Live calling thresholds", "Populated directly from META.calling (with engine defaults for older runs).",
    tbl([["gap", `${number(cVal("gap"))} bp`, "Max host gap chaining primary reads."], ["min_reads", number(cVal("min_reads")), "Min host reads per locus."], ["min_fragments", number(cVal("min_fragments")), "Min distinct molecules per locus."], ["confident_split", number(cVal("confident_split")), "Split floor (Confirmed w/ both flanks, Probable, & donor_absent)."], ["high_fragments", number(cVal("high_fragments")), `Confirmed split floor (+≥1 pair). Probable pairs-only = confident_split+2 (${number(cVal("confident_split") + 2)}).`], ["alpha", String(cVal("alpha")), "Chance cutoff (E < α)."], ["tolerance", `±${number(cVal("tolerance"))} bp`, "Breakpoint pooling tolerance."], ["breakpoint_mapq", number(cVal("breakpoint_mapq")), "Min MAPQ for split breakpoint."], ["min_clip", `${number(cVal("min_clip"))} bp`, `Min soft-clip (min_clip_fragments=${cVal("min_clip_fragments")}).`], ["merge_gap", `${number(cVal("merge_gap"))} bp`, "Cross-sample merge distance."]]),
    mFold("Fixed proof, repeat & stats constants", tbl([["MIN_REACH / MIN_CLEAR", "35 / 30 bp", "Reach & unique bases past homology."], ["MIN_MATE / EXACT_MARGIN", "30 / 50 bp", "Counted mate floor & host margin."], ["PRESENCE_SCORE / MARGIN", "AS≥30 / 2×", "donor_absent: frags >2× virus reads."], ["HOTSPOT_GAP / END_TOL", "50 kb / ±15 bp", "Hotspot radius & TE outer-end window."], ["RepeatMasker flank", "500 bp", "shared_te caps at 0 bp (inside)."], ["strand_bias / duplicates", "p<0.001 / >4×", "both_flanks n≥6; reads/frags."]])));
}

function mChecks() {
  const list = activeChecks();
  return mSec("m-chk", `11. Page ranking order & live ${list.length}-check checklist`, "Engine levels never change; default sorting puts the best-evidenced calls first.",
    h("div", { class: "m-card" },
      h("p", { class: "small" }, "Order (", bold("byChecks"), "): ", ["reads stored", "join read through", "fewest failed checks", "not held back", "evidence level", "LTR end bonus", "fragments", "engine rank"].flatMap((t, i) => [i ? " → " : "", bold(t)]), "."),
      h("ul", { class: "ev-bullets" },
        h("li", null, bold("N/A & engine checks: "), "inapplicable checks are excluded from passed/total; engine proof and donor checks count alongside page checks."),
        h("li", null, bold("Ties & bonus: "), PROVEN_BY_ENGINE ? "LTR end bonus (±5 bp) and all 9 checks active; held-back calls sort after non-held ties." : "Legacy run: 9th donor check omitted; held-back calls sort after non-held ties."))),
    h("ol", { class: "m-cl" }, list.map((c, i) => h("li", null, h("span", { class: "m-cn" }, String(i + 1)), h("code", { class: "mono" }, c.key), h("span", null, c.label)))));
}

function mCautions() {
  const st = { q: "", grp: "all" }, host = h("div");
  const draw = () => {
    const q = st.q.trim().toLowerCase(), list = CAUTION_SPEC.filter(([c, g, , t]) => (st.grp === "all" || g === st.grp) && (!q || c.includes(q) || cautionWord(c).toLowerCase().includes(q) || t.toLowerCase().includes(q)));
    if (!list.length) { host.replaceChildren(h("p", { class: "muted small" }, "No cautions match.")); return; }
    host.replaceChildren(h("dl", { class: "words m-cdl" }, list.flatMap(([c, g, sc, t]) => {
      const [sl, scol] = SC_LBL[sc], n = count({ caution: c, tier: "all" });
      return [h("dt", null, h("span", null, upper(cautionWord(c))), h("span", { class: "m-cm" }, mPill(sl, scol), h("code", { class: "mono muted" }, c), n ? tally({ caution: c, tier: "all" }, x => `${number(x)} hits`, { class: "small" }) : h("span", { class: "muted small" }, "0"))), h("dd", null, t, h("small", { class: "muted" }, ` · ${CG_NAME[g]}`))];
    })));
  };
  const inp = h("input", { type: "search", placeholder: "Filter cautions (vector, chrM, overhang)…", "aria-label": "Filter cautions", oninput: e => { st.q = e.target.value; draw(); } });
  const chips = h("div", { class: "m-row", role: "group", "aria-label": "Caution groups" }, [["all", "All"], ...Object.entries(CG_NAME)].map(([k, l]) => { const b = h("button", { class: "m-p", type: "button", "aria-pressed": String(k === "all"), onclick: () => { st.grp = k; if (chips.children) for (const ch of chips.children) ch.setAttribute("aria-pressed", String(ch === b)); draw(); } }, l); return b; }));
  draw();
  return mSec("m-caut", "Cautions", "Short label in tables; full sentence on each insertion page. Held back sorts first on calls lowered from Confirmed or Probable.", h("div", { class: "m-ct" }, inp, chips), host);
}

function viewHelp(route) {
  const host = HOST(), part = route.query.get("part"), m = mStats();
  const root = h("div", { class: "stack m-page" },
    pageHead("Methods & how it works", "Plain-English visual guide to how Wallaby screens reads, blocks artifacts, and scores evidence — live from this run."),
    ...mHero(m, host), mPipe(m, host), mDonors(m), mReads(), mFlanks(), mChance(m), mTiers(), mTraps(), mTe(), mAddons(), mLongRead(), mAgeing(), mGroups(m), mThresholds(), mChecks(), mCautions(),
    mSec("m-words", "Glossary", null, h("dl", { class: "words" }, Object.values(GLOSSARY).flatMap(([w, t]) => [h("dt", null, w), h("dd", null, t)]))),
    mSec("keys", "Keyboard shortcuts", null, h("dl", { class: "keylist" }, [["/", "Search gene, place, sample, donor, or ID"], ["j  k", "Next / previous insertion"], ["↑  ↓", "Step read pairs in focused reads graph"], ["←  →", "Step marks in focused chart"], ["Esc", "Close popovers"], ["?", "This list"]].flatMap(([k, t]) => [h("dt", null, k.split("  ").map(x => h("kbd", null, x))), h("dd", null, t)]))),
    h("p", { class: "small muted" }, h("a", { href: address("check") }, "Run page self-check →")));
  if (part) later(() => $(part)?.scrollIntoView({ block: "start", behavior: "instant" }));
  return finish("Methods & how it works", root, "help");
}
