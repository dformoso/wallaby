// 41-ageing: visual-first, plain-English ageing page (#/ageing, alias #/verdict).
// Reads schema_version 2 with graceful v1 fallback. URL-hash-only (zero localStorage).

const BIO_K = "foreign_euk_te,bacterial_mge,euk_microbe_diet", L10 = Math.log10;
const LYSIS_C = "DNA sequencing bounds surviving cells; cannot exclude ~100% instant cell lysis prior to sampling.";
const QA_B = { gathering_power: ["Gathering power", "info"], rising: ["Rising with age", "bad"], flat_bounded: ["Flat & bounded", "ok"] };
const QB_B = { gathering_power: ["Gathering power", "info"], ruled_out_driver: ["Driver ruled out", "ok"], ruled_out_minor: ["Driver & co-factor ruled out", "ok"], plausible_test_selection: ["Plausible — test selection", "bad"] };
const MECH = {
  canonical_te: ["Clean TE / LTR jump", "Outer TE/LTR ends + TSD."],
  break_capture: ["DNA break capture", "Internal fragment in host break."],
  chimera_artifact: ["Chimera / lab artifact", "PCR chimera, vector, or repeat."],
  human_paralog: ["Human repeat / paralog", "Human repeat or NUMT."],
  unresolved: ["Unresolved join", "Spanning pairs / unclear ends."],
};
const SC_MODS = [
  ["all", "All single-cell", "Clonal + HiFi single-cell assays (ONT adds 0 until duplex)."],
  ["clonal", "Clonal", "Colonies (~0.85 cells; dividing, all mechanisms incl. NHEJ; WGA excl.)."],
  ["hifi", "HiFi", "PacBio HiFi (~6.6 eff. cells; ~10.2× span × 0.65 geometry; incl. senescent, canonical TSD+ends ≤5 kb)."],
  ["ont", "ONT", "Nanopore (0 single-mol credit until duplex; clonal ≥2-read hits only)."],
];
const ROLE_L = { trend_eligible: ["Trend-eligible", "ok"], ceiling_only: ["Ceiling-only", "info"], sensitivity_only: ["Sensitivity arm", "warn"], ont_uncalibrated: ["ONT uncal.", "warn"], bulk_clonal_lane: ["Bulk clonal lane", "m"], unaged_single_cell: ["Unaged", "m"], unaged_bulk: ["Unaged bulk", "m"] };
const CONF_L = { low_donor_n: "low donor n", sequencer_by_donor: "sequencer by donor", disease_arm: "disease/chemo arm", wga: "WGA", cultured_cells: "cultured", ont_no_duplex: "no ONT duplex" };
const QA_M = [
  ["★ A1 · Within-study trend score", "Chosen", "2222", "Donor-permuted Poisson score on (k_f−k_neg); valid at k=0."],
  ["★ A3 · Age-70 & Age 60+ ceiling", "Chosen", "2222", "Exact 95% UB; Age 60+ needs no linearity; splits Clonal/HiFi."],
  ["A4 · Young vs Old rate ratio", "Secondary", "0212", "Exact binomial (<35 vs ≥65); drops middle ages; auto at k≥3."],
  ["A2 · Poisson / NB GLM", "Skip", "0222", "Log-link breaks (log 0 = −∞) at k=0."],
  ["A5 · Spearman rank", "Skip", "0122", "Collapses on zero ties; ignores exposure."],
  ["A6 · Ratio to human L1", "Skip", "0221", "0/0 noisy; benchmark only."],
  ["A7 · Longitudinal biopsies", "Infeasible", "1220", "0 repeat-biopsy donors in cohort."],
];
const QB_M = [
  ["★ B1 · Sufficiency vs somatic load", "Chosen", "2222", "Ceiling vs 0.10 driver & 0.01 paracrine/SASP bars."],
  ["★ B2 · Constrained-exon selection", "Chosen (k≥30)", "2022", "Depletion in 3,140 gnomAD v4.1 genes; 26 CH drivers quarantined."],
  ["B3 · Bulk clonal sweeps", "Exploratory", "1022", "Blind to <15% VAF & senescent cells; dedicated lane."],
  ["B4 · Brain vs Blood", "Confounded", "1001", "ONT brain vs HiFi blood confound + AD reverse causation."],
  ["B5 · Epigenetic / SNV clocks", "Infeasible", "2010", "ENA FASTQ-only cohort lacks DNAm/clinical clocks."],
  ["B6 · Single-locus 5mC", "Mechanism", "1021", "Local silencing only; cannot prove organismal load."],
];
const DEF_BINS = [["Constrained exons (LOEUF ≤ 0.35)", 0.008554], ["Other exons", 0.050394], ["Introns", 0.648103], ["Intergenic", 0.29295]].map(([label, genome_frac]) => ({ label, genome_frac }));

const aN = number, aF = fixed, aCl = clamp, aH3 = t => h("h3", t), aSpn = (c, ...k) => h("span", c ? { class: c } : null, ...k);
const aR0 = v => (v == null || !Number.isFinite(v) ? "–" : v >= 1 ? aF(v, 2) : v >= 0.01 ? aF(v, 3) : v === 0 ? "0" : aF(v, 4));
const aS0 = v => (v == null || !Number.isFinite(v) ? "–" : `${v > 0 ? "+" : v < 0 ? "−" : ""}${aR0(Math.abs(v))}`);
const aP0 = p => (p == null || !Number.isFinite(p) ? "–" : p < 0.0001 ? "< 0.0001" : aF(p, p < 0.01 ? 4 : 3));
const aPc = f => (f != null ? `${aF(f * 100, f < 0.05 ? 2 : 1)}%` : "–");
const aCf = c => (c ?? []).map(x => CONF_L[x] ?? x).join(", ");
const aSp = x => (x.age_min != null ? `${aF(x.age_min, 0)}–${aF(x.age_max, 0)}y` : "unaged");
const aHr = p => address("ageing", { mod: p.mod !== "all" ? p.mod : "", plethal: p.plethal === "50" ? "50" : "", mview: p.mview !== "all" ? p.mview : "" });
const aV = c => (!c || c === "none" || c === "transparent" || /^(#|var\(|color)/.test(c) ? c : `var(--${c === "info" ? "human" : c === "m" ? "edge" : c})`);
const aA = (href, t) => h("a", { href }, t);
const aTag = (t, c = "m") => aSpn(`dtag ${c === "m" ? "muted" : c}`, t);
const aD = (c, ...k) => h("div", { class: c }, ...k);
const aSm = (...k) => h("small.muted", ...k);
const aPm = (...k) => h("p.small.muted", ...k);
const aK = (l, v, sub, tip) => { const n = aD("age-kpi", aSpn("k-lbl", l), h("b.k-val.num", v), sub ? h("small.k-sub", sub) : null); return tip ? tipOn(n, tip) : n; };
const aCard = (t, p, pc, v, d) => h("article.age-check", aD("age-check-top", bold(t), aTag(p, pc)), aD("small num", v), aSm(d));
const aBox = (id, t, p, pc, sub, ...b) => h("section.ag-box", { id }, aD("age-check-top", aH3(t), aTag(p, pc)), aPm(...sub), ...b);
const aChrt = (id, t, hint, draw) => chart(id, t, { level: "h3", hint, draw: ho => { ho.replaceChildren(); draw(ho); } });
const aSvg = (w, hh, cls, lbl, ...k) => s("svg", { class: cls, width: w, height: hh, viewBox: `0 0 ${w} ${hh}`, role: "img", "aria-label": lbl }, ...k);
const aL = (x1, y1, x2, y2, st, sw, da, cls) => sLine(x1, y1, x2, y2, { stroke: aV(st), "stroke-width": sw, "stroke-dasharray": da, class: cls });
const aR = (x, y, w, hh, f, st, rx, op, sw) => sRect(x, y, Math.max(0, w), Math.max(0, hh), { fill: aV(f), stroke: aV(st), rx, opacity: op, "stroke-width": sw });
const aT = (x, y, tx, cls, anc, f, tr) => sText(x, y, tx, { class: cls || "age-ax", "text-anchor": { m: "middle", e: "end", s: "start" }[anc] ?? anc, style: f ? { fill: aV(f) } : null, transform: tr });
const aC = (cx, cy, r, f, st, sw) => s("circle", { cx, cy, r, fill: aV(f), stroke: aV(st), "stroke-width": sw });
const aPl = (pts, f, st, sw, op) => s("polygon", { points: pts, fill: aV(f), stroke: aV(st), "stroke-width": sw, opacity: op });
const aCh = (aria, lbl, items, cur, mk, ex) => choiceRow(aria, lbl, "", items.map(([k, l, t]) => tipOn(h("a.chip", { href: mk(k), "aria-current": cur === k ? "true" : undefined }, l), t)), ex ?? null);
const aUb = (k, p, b) => k?.[p === "50" ? `${b}_lethal_50` : `${b}_lethal_adj`] ?? k?.[b];

function ageNorm(ag, mod = "all") {
  const sl = (mod !== "all" && ag.slices?.[`mod:${mod}`]) || ag.slices?.all || ag, rv = sl.verdict ?? ag.verdict ?? {}, rk = sl.kpis ?? ag.kpis ?? {}, rc = ag.calibration ?? {}, st = rv.status || "gathering_power";
  const qa = rv.qa_status ?? (st === "supported" ? "rising" : st.startsWith("ruled_out") ? "flat_bounded" : "gathering_power"), qb = rv.qb_status ?? (st === "supported" ? "plausible_test_selection" : st), neg = rc.neg_ctrl_raw_k ?? rk.neg_ctrl_raw_k ?? rk.neg_ctrl_k ?? 0;
  const vo = Boolean(rc.viral_pos_ctrl_ok), mrq = rc.germline_mei_required ?? rc.mei_scope !== "longread_no_truth", pass = mod === "clonal" ? vo : mod === "hifi" || mod === "ont" ? vo && (!mrq || Boolean(rc.germline_mei_pass)) : Boolean(rc.passed);
  const verdict = { ...rv, status: st, qa_status: qa, qb_status: qb, qa_headline: rv.qa_headline ?? rv.headline ?? QA_B[qa]?.[0], qb_headline: rv.qb_headline ?? rv.summary ?? QB_B[qb]?.[0], causal_boundary: rv.causal_boundary ?? LYSIS_C };
  const cal = { ...rc, passed: pass, mei_scope: rc.mei_scope ?? (rc.germline_mei_recall != null ? "longread" : "longread_pending"), neg_ctrl_raw_k: neg };
  const kpis = { ...rk, n_eff_70_hifi: rk.n_eff_70_hifi ?? rk.n_eff_70_direct_lr ?? 0, n_eff_60plus: rk.n_eff_60plus ?? null, score_p: rk.score_p ?? rk.slope_p ?? null, neg_ctrl_raw_k: neg };
  const funnel = ag.funnel?.length === 5 ? ag.funnel : [TRANSFERS.length, select({ tier: "1,2" }).length, select({ tier: "1,2", kind: BIO_K }).length, kpis.foreign_k ?? 0, kpis.foreign_k ?? 0];
  const studyCoverage = ag.study_coverage?.length ? ag.study_coverage : [...(ag.paired_strata ?? []), ...(ag.upper_bound_only_strata ?? [])].map(x => ({ ...x, label: x.study_label || x.study, tissue: x.tissue || "–", modality: x.modality || "bulk", role: x.foreign ? "trend_eligible" : x.modality === "bulk" ? "bulk_clonal_lane" : "ceiling_only", n_done: x.n_samples, n_plan: x.n_samples, age_min: x.age_young_med ?? x.med_age ?? null, age_max: x.age_old_med ?? x.med_age ?? null, done_ages: x.med_age != null ? [x.med_age] : [] }));
  const bs = ag.bulk_lane ? [] : SAMPLES.filter(x => stageOf(x) === "done" && (SAMPLE_MOD.get(x.name) || "bulk") === "bulk" && !/^control_/.test(x.sample_group || "") && sampleAgeYears(x) != null);
  return { verdict, cal, kpis, funnel, studyCoverage, bulkLane: ag.bulk_lane ?? { n_samples_aged: bs.length, n_studies: unique(bs.map(x => x.study).filter(Boolean)).length, foreign_k_tier12: 0, vaf_available: false, hits: [] } };
}

const aVT = () => (V4_SCHEMA ? "Pass · P1–2" : "Tier 1–2"), aVA = () => (V4_SCHEMA ? "all verdicts" : "Tiers 1–5");
function ageRoadmap(v, cal, k, fn) {
  const [qaL, qaC] = QA_B[v.qa_status] ?? ["Pending", "m"], [qbL, qbC] = QB_B[v.qb_status] ?? ["Pending", "m"];
  const svg = s("svg.ag-rsvg", { viewBox: "0 0 960 64", role: "navigation", "aria-label": "Four-step ageing roadmap" });
  [["ageing-cal", "1", "1. Assay Ready & Funnel", cal.passed ? `Calibrated ✓ · ${aN(fn[4])} de novo` : "Calibration pending", cal.passed ? "ok" : "warn"],
   ["ageing-qa", "2", "2. Q-A: Rise with Age?", `${qaL} · ${aF(k.n_eff_70 ?? 0, 1)} eff. cells`, qaC],
   ["ageing-qb", "3", "3. Q-B: Speed Up Ageing?", qbL, qbC],
   ["ageing-audit", "4", "4. Full Audit", `${aN(fn[0])} calls · ${aVA()}`, "m"]].forEach(([id, n, t, sub, tn], i) => {
    const x = 4 + i * 246, w = 214, subTn = tn === "m" ? "ink-2" : tn, dotTn = tn === "m" ? "ink-2" : tn;
    const go = () => { if (id === "ageing-audit") { const f = $("ageing-audit-fold"); if (f) f.open = true; if (typeof openFolds !== "undefined") openFolds.set("ageing-audit-fold", true); } $(id)?.scrollIntoView?.({ behavior: "smooth", block: "start" }); };
    svg.append(s("g.ag-rn", { role: "button", tabindex: "0", "data-target": id, "aria-label": `Jump to ${t}`, onclick: go, onkeydown: e => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); go(); } } },
      aR(x, 5, w, 54, "tint", tn, 9, null, 1.4), aC(x + 19, 23, 9, dotTn), aT(x + 19, 27, n, "ag-rnum", "m"), aT(x + 34, 27, t, "ag-rtit"), aT(x + 14, 48, short(sub, 28), "ag-rsub", null, subTn)));
    if (i < 3) svg.append(s("path", { d: `M${x + w + 3},32 H${x + 239} M${x + 236},28 L${x + 244},32 L${x + 236},36 Z`, stroke: "var(--edge)", fill: "var(--edge)", "stroke-width": 1.6 }));
  });
  return aD("ag-road", h("p.small.muted.ag-m0", bold("Why this order? "), "Verify our detectors before trusting a zero → measure if insertions rise with age → test if that load could plausibly speed up ageing."), svg);
}

function ageSec1(ag, cal, k, fn) {
  const neg = cal.neg_ctrl_raw_k ?? 0, vo = cal.viral_pos_ctrl_ok, lrNT = cal.mei_scope === "longread_no_truth" || (cal.germline_mei_hits_total ?? 0) > 0, lrP = !lrNT && cal.mei_scope === "longread_pending", mr = cal.germline_mei_recall, hm = mr != null, mp = cal.germline_mei_pass, scP = "Scoped to long reads (pending)";
  const vt = aVT(), cards = [
    aCard("Positive viral controls", vo ? "Passed ✓" : "Pending", vo ? "ok" : "warn", tally({ tier: "1,2", kind: "virus" }, n => `${aN(n)} ${vt} viral`, { none: `0 ${vt} viral` }), "Viral baselines (HIV-1, HPV18, KSHV, HAdV-5, HBV)."),
    aCard("Inherited human TE recall", hm ? (mp ? "Passed ✓" : "Below 85%") : lrNT ? "Active (no truth BED)" : lrP ? scP : "Pending", hm ? (mp ? "ok" : "bad") : lrNT || lrP ? "info" : "warn", hm ? `${aF(mr * 100, 1)}% (≥85%)` : lrNT ? `${aN(cal.germline_mei_hits_total ?? 0)} MEIs found` : lrP ? scP : "Pending (≥85%)", lrNT ? "Germline MEI calling active; configure mei_truth_bed for % recall." : lrP ? "Activates with HiFi/ONT; Wave 0 unaffected." : "Mobile-element recall."),
    aCard("Negative-control false-positive check", neg === 0 ? "Clean (0)" : `${aN(neg)} alarm${neg === 1 ? "" : "s"}`, neg === 0 ? "ok" : "bad", neg === 0 ? `0 ${V4_SCHEMA ? "unflagged" : "raw"} ${vt} alarms` : `${aN(neg)} ${V4_SCHEMA ? "unflagged" : "raw"} alarms (bg-adj.)`, "Label-blind archaea & decoys; 0 = clean."),
  ];
  const scH = listHref({ tier: "1,2", kind: BIO_K, group: "cohort" }), fd = [
    [`All calls (${aVA()})`, fn[0], "ink-3", listHref({ tier: "all" })],
    [V4_SCHEMA ? "Pass · P1–2 (high confidence)" : "Tier 1 · Complete + Tier 2 · Strong", fn[1], "t2", listHref({ tier: "1,2" })],
    ["Non-viral foreign biological", fn[2], "human", listHref({ tier: "1,2", kind: BIO_K })],
    ["Aged single-cell assays (Clonal/HiFi)", fn[3], "t1", scH],
    ["De novo somatic hits (k)", fn[4], fn[4] > 0 ? "donor" : "ok", scH],
  ];
  const fCh = aChrt("ageing-funnel", "Live filtering funnel (Overview → de novo somatic k)", "Log-scaled; click any bar for Overview (drops viruses, lab tools, NUMTs & shared joins).", ho => {
    const w = widthOf(ho), narrow = w < 460, rH = 28, l = narrow ? aCl(Math.round(w * 0.42), 130, 168) : aCl(Math.round(w * 0.3), 172, 236), pW = Math.max(narrow ? 90 : 120, w - l - (narrow ? 62 : 80)), mL = Math.log1p(Math.max(1, fn[0])), mid = l + pW / 2, bW = v => (v > 0 ? Math.max(14, (Math.log1p(v) / mL) * pW) : 6);
    const svg = aSvg(w, fd.length * rH + 8, "chart", "Live filtering funnel");
    fd.forEach(([lb, v, f, href], i) => {
      const y = 4 + i * rH, bw = bW(v), bx = mid - bw / 2;
      if (i > 0) { const pb = bW(fd[i - 1][1]); svg.append(aPl(`${mid - pb / 2},${y - 7} ${mid + pb / 2},${y - 7} ${bx + bw},${y + 3} ${bx},${y + 3}`, "tint-2", null, null, 0.55)); }
      svg.append(tipOn(s("a", { href }, aR(0, y, w, rH - 3, "transparent", null, 4), aT(l - 8, y + 15, narrow ? short(lb, 22) : lb, "fb-label", "e"), aR(l, y + 3, pW, 17, "tint", null, 5), aR(bx, y + 3, bw, 17, f, null, 5, v > 0 ? 0.88 : 0.35), aT(l + pW + 8, y + 15, `${aN(v)}${i === 4 ? " (k)" : ""}`, "num strong")), `${lb}: ${aN(v)}`));
    });
    ho.append(svg);
  });
  const byM = new Map((ag.power_curve?.by_modality ?? []).map(m => [m.mod, m]));
  const mods = [["clonal", "Clonal colonies", "~0.85 cells", "ok", byM.get("clonal")?.scope || "Dividing · all mechanisms incl. NHEJ (WGA excl.)."], ["hifi", "PacBio HiFi", "~6.6 eff. cells", "info", byM.get("hifi")?.scope || "Incl. non-dividing & senescent cells · canonical TSD+ends ≤5 kb."], ["ont", "ONT long reads", "0 single-mol", "warn", byM.get("ont")?.scope || "0 until duplex; clonal ≥2-read hits only."], ["bulk", "Bulk WGS", "0 single-cell", "m", "≥15% VAF clones (variant allele fraction); Section 3 Clonal-Sweep lane."]].map(([mk, lb, cr, tn, sc]) => {
    let d = 0, t = 0, wga = 0;
    for (const x of SAMPLES) { const m = SAMPLE_MOD.get(x.name) || "bulk", isW = mk === "clonal" && (m === "wga" || x.wga); if (isW || m === mk) { t++; if (isW) wga++; if (stageOf(x) === "done") d++; } }
    const ne = byM.get(mk)?.n_eff_70 ?? (mk === "clonal" ? k.n_eff_70_clonal : mk === "hifi" ? k.n_eff_70_hifi : 0) ?? 0;
    return aCard(lb, cr, tn, [bold(`${aN(d)}/${aN(t)}`), " done", wga ? ` (${aN(wga)} WGA excl.)` : "", mk === "clonal" || mk === "hifi" ? ` · ${aF(ne, 1)} effective age-70 cells` : ""], sc);
  });
  return [aD("age-checks-3", cards), fCh, h("div.ag-m4", { "aria-label": "Modality scope and credit" }, mods)];
}

function ageSwimAndForest(ag, k, sc) {
  const pr = ag.paired_strata ?? [];
  const bar = aD("ag-bar",
    tipOn(aTag("Within-study age trend (A1)", "info"), "Exact Stratified Poisson Linear-Trend Score Test on (k_f − k_neg), donor-permuted; valid at k=0."),
    aSpn("num small", k.slope_per_10y != null ? [bold(`${aS0(k.slope_per_10y)}/10yr`), ` · T=${k.score_stat != null ? aF(k.score_stat, 2) : "0"} · exact p=${aP0(k.score_p)} · ${plural(pr.length, "stratum", "strata")}`] : "Pending — activates at ≥10 done samples spanning ≥25 yr (≥5 donors)."),
    k.mh_rr != null ? tipOn(aTag(`Young vs Old RR = ${aR0(k.mh_rr)} (p=${aP0(k.mh_p)})`, "warn"), "Secondary A4 binomial (<35 vs ≥65 yr), auto at k≥3.") : null);
  const swim = aChrt("ageing-swimlane", "Study age-coverage swimlane (biological donors)", "Age span, done ages (dots), real donors, role & confounds. Shaded = Age 60+.", ho => {
    if (!sc.length) { ho.append(aPm("No study coverage yet.")); return; }
    const sh = sc.slice(0, 14), w = widthOf(ho), narrow = w < 560, rH = 32, tP = 22;
    const l = narrow ? aCl(Math.round(w * 0.36), 112, 160) : aCl(Math.round(w * 0.3), 170, 236);
    const rG = narrow ? aCl(Math.round(w * 0.24), 76, 118) : aCl(Math.round(w * 0.24), 132, 190);
    const pW = Math.max(88, w - l - rG), xO = a => l + (aCl(a, 0, 100) / 100) * pW, bY = tP + sh.length * rH;
    const svg = aSvg(w, bY + 20, "chart", "Study age-coverage swimlane", aR(xO(60), tP - 4, xO(100) - xO(60), bY - tP + 6, "human", 0, 0, 0.06), aT(xO(80), 12, "Age 60+", 0, "m"));
    for (const a of [0, 20, 40, 60, 80, 100]) { const x = xO(a); svg.append(aL(x, tP - 4, x, bY, 0, 0, 0, "grid"), aT(x, bY + 14, `${a}y`, "num age-ax", "m")); }
    sh.forEach((x, i) => {
      const y = tP + i * rH, cy = y + rH / 2, [rL, rT] = ROLE_L[x.role] ?? [x.role, "m"], cf = aCf(x.confounds);
      const subLbl = narrow ? `${MOD_LABEL[x.modality] ?? x.modality} · ${x.n_donors}d` : `${MOD_LABEL[x.modality] ?? x.modality} · ${plural(x.n_donors, "donor")} · ${aN(x.n_done)}/${aN(x.n_plan)}`;
      const g = s("g", null, aT(l - 8, y + 12, short(`${x.study} · ${x.tissue}`, narrow ? 15 : 26), "fb-label", "e"), aT(l - 8, y + 25, subLbl, "age-ax num", "e"));
      if (x.age_min != null && x.age_max != null) {
        const x1 = xO(x.age_min), byA = new Map();
        g.append(aR(x1, cy - 4, Math.max(6, xO(x.age_max) - x1), 8, rT, rT, 4, 0.32, 1.2));
        for (const a of x.done_ages ?? []) byA.set(Math.round(a), (byA.get(Math.round(a)) ?? 0) + 1);
        for (const [a, c] of byA) g.append(aC(xO(a), cy, aCl(3.5 + Math.log2(c) * 1.1, 3.5, 6), rT, "bg", 1.2));
      } else g.append(aT(l + pW / 2, cy + 4, "Unaged", 0, "m"));
      g.append(aT(l + pW + 8, y + (narrow ? 19 : 12), short(rL, narrow ? 12 : 20), "ag-rsub", 0, rT === "m" ? "ink-2" : rT));
      if (cf && !narrow) g.append(aT(l + pW + 8, y + 25, short(cf, 26)));
      svg.append(tipOn(g, [x.label || x.study, `${aSp(x)} · N_eff,70=${aF(x.n_eff_70 ?? 0, 2)}`, cf ? `Confounds: ${cf}` : ""].filter(Boolean)));
    });
    ho.append(svg);
    if (sc.length > sh.length) ho.append(aPm(`+${aN(sc.length - sh.length)} more in Section 4.`));
    const qP = ag.sensitivity?.quarantined_samples_plan ?? 0, qD = ag.sensitivity?.quarantined_samples_done ?? 0;
    if (qP > 0) ho.append(aPm(aTag(`${aN(qD)}/${aN(qP)} quarantined`, "warn"), " Post-chemo/disease arms excluded from primary healthy results — ", h("a", { href: location.hash || "#/ageing", onclick: e => { e?.preventDefault?.(); const f = $("ageing-audit-fold"); if (f) f.open = true; if (typeof openFolds !== "undefined") openFolds.set("ageing-audit-fold", true); $("ageing-sens")?.scrollIntoView?.({ behavior: "smooth", block: "start" }); } }, "Section 4 sensitivity →")));
  });
  const forest = pr.length ? aChrt("ageing-strata", "Within-study slope forest plot (95% CI)", "Net (foreign − neg-control) change per +10 yr.", ho => {
    const w = widthOf(ho), narrow = w < 520, rH = narrow ? 36 : 30, l = narrow ? aCl(Math.round(w * 0.34), 100, 140) : aCl(Math.round(w * 0.32), 174, 236), rPad = narrow ? 86 : 106, pW = Math.max(80, w - l - rPad), tP = 12, hh = tP + pr.length * rH + 24;
    const mx = Math.max(0.05, ...pr.flatMap(x => [x.foreign?.slope_per_10y ?? 0, ...(x.foreign?.ci95 ?? [])]).map(Math.abs)) * 1.15, xO = v => l + ((aCl(v, -mx, mx) + mx) / (2 * mx)) * pW;
    const svg = aSvg(w, hh, "chart", "Within-study slope forest plot", aL(xO(0), tP - 4, xO(0), tP + pr.length * rH, 0, 0, "4 3", "grid"));
    pr.forEach((x, i) => {
      const y = tP + i * rH + rH / 2, f = x.foreign ?? {}, sl = f.slope_per_10y ?? 0, ci = f.ci95, cf = x.confounds?.length ? " *" : "";
      svg.append(tipOn(s("g", null, aT(l - 8, y + 4, short(x.study_label || x.study, narrow ? 16 : 30), "fb-label", "e"), ci ? aL(xO(ci[0]), y, xO(ci[1]), y, "t1", 2.2) : null, aC(xO(sl), y, 5, sl > 0 && f.p != null && f.p < 0.05 ? "bad" : "ok", "bg", 1.2), narrow ? aT(l + pW + 8, y - 1, `${aS0(sl)}${cf}`, "num fb-val") : aT(l + pW + 10, y + 4, `${aS0(sl)} (p=${aP0(f.p)})${cf}`, "num fb-val"), narrow ? aT(l + pW + 8, y + 11, `p=${aP0(f.p)}`, "num age-ax") : null),
        [x.study_label, `${plural(x.n_donors, "donor")} · N_eff,70=${aF(x.n_eff_70, 1)}`, ci ? `95% CI: [${aS0(ci[0])}, ${aS0(ci[1])}]` : ""].filter(Boolean)));
    });
    svg.append(aT(l + pW / 2, hh - 6, narrow ? "Insertions/cell per +10 yr (95% CI)" : "Foreign insertions / cell per +10 yr (95% CI) · * = study confounds (hover)", 0, "m"));
    ho.append(svg);
  }) : null;
  return [bar, swim, forest];
}

function agePower(ag, k, st, cav) {
  const pc = ag.power_curve ?? {}, pts = pc.points ?? [], pl = st.plethal, ub70 = aUb(k, pl, "ub95_70"), ub60 = aUb(k, pl, "ub95_60plus"), sc = pl === "50" ? 1.7 : 1;
  const split = aD("age-checks-3",
    aK("Clonal · Dividing (all mechanisms)", k.ub95_70_clonal_adj != null ? `≤ ${aR0(k.ub95_70_clonal_adj * sc)}/cell` : "Pending", `${aF(k.n_eff_70_clonal ?? 0, 1)} effective age-70 cells · incl. NHEJ`, "Dividing colonies bound TEs & NHEJ."),
    aK("HiFi · Incl. senescent (TSD+ends ≤5 kb)", k.ub95_70_direct_lr_adj != null ? `≤ ${aR0(k.ub95_70_direct_lr_adj * sc)}/cell` : "Waiting for HiFi", `${aF(k.n_eff_70_hifi ?? 0, 1)} effective age-70 cells · ONT: 0 until duplex`, (ag.power_curve?.by_modality ?? []).find(m => m.mod === "hifi")?.scope || "Incl. non-dividing & senescent cells · canonical TSD+ends ≤5 kb."),
    aK("Elderly-only · Age 60+ (no linearity)", ub60 != null ? `≤ ${aR0(ub60)}/cell` : "Waiting for Age 60+", `${aF(k.n_eff_60plus ?? 0, 1)} elderly cells (≥60 yr)`, "Zero linearity assumption (donors ≥60 yr only)."));
  const lethal = aD("ag-bar",
    aCh("Cell-loss adjustment", "Cell-loss adjustment", [["15", "Assume 15% cell loss (×1.18)", "Baseline sensitivity (×1.18)."], ["50", "Assume 50% cell loss (×2.0)", "Strict stress test (×2.0)."]], pl, v => aHr({ ...st, plethal: v })),
    aSm("Parametric sensitivity check: ×1.18 (15% loss) vs ×2.0 (50% strict stress test) if lethal insertions remove cells before sampling."));
  const c = aChrt("ageing-power", "Single-cell ceiling & power curve (Age-70 & Age 60+)", cav ? tipQ("Why Clonal & HiFi are split, and cell-loss scope", cav) : "95% Poisson ceiling vs cell-genomes.", ho => {
    if (!pts.length) { ho.append(aPm("No power curve points.")); return; }
    const w = widthOf(ho), hh = 218, mL = 48, mT = 14, pW = Math.max(120, w - mL - 18), pH = hh - mT - 34, xM = L10(Math.max(2000, pc.target?.n_eff_70 ?? 600)), y0 = -3, y1 = L10(5);
    const sx = n => mL + (aCl(L10(Math.max(1, n)), 0, xM) / xM) * pW, sy = v => mT + pH - ((aCl(L10(Math.max(0.001, v)), y0, y1) - y0) / (y1 - y0)) * pH;
    const svg = aSvg(w, hh, "chart", "Single-cell ceiling curve");
    for (const yv of [0.001, 0.01, 0.1, 0.2, 1, 5]) { const y = sy(yv); svg.append(aL(mL, y, mL + pW, y, 0, 0, 0, "grid"), aT(mL - 7, y + 4, String(yv), "num age-ax", "e")); }
    for (const xv of [1, 10, 100, 600, 2000]) svg.append(aT(sx(xv), mT + pH + 15, aN(xv), "num age-ax", "m"));
    for (const [v, l, col, dy] of [[0.2, "0.20 · human L1", "ink-3", -5], [pc.thresh_driver ?? 0.1, "0.10 · cell-autonomous driver", "warn", 12], [pc.thresh_minor ?? 0.01, "0.01 · paracrine/SASP co-factor", "ok", -4]]) { const y = sy(v); svg.append(aL(mL, y, mL + pW, y, col, 1.4, "6 4"), aT(mL + pW - 4, y + dy, l, "halo", "e", col)); }
    svg.append(s("polyline", { points: pts.map(p => `${sx(p.n_eff_70).toFixed(1)},${sy(aUb(p, pl, "ub95_70")).toFixed(1)}`).join(" "), fill: "none", stroke: "var(--t1)", "stroke-width": 2.4 }));
    if ((k.n_eff_70 ?? 0) > 0 && ub70 != null) svg.append(tipOn(aC(sx(k.n_eff_70), sy(ub70), 6, "donor", "bg", 2), `Age-70: ${aF(k.n_eff_70, 1)} · ≤ ${aR0(ub70)}/cell`));
    if ((k.n_eff_60plus ?? 0) > 0 && ub60 != null) { const dx = sx(k.n_eff_60plus), dy = sy(ub60); svg.append(tipOn(aPl(`${dx},${dy - 6.5} ${dx + 6.5},${dy} ${dx},${dy + 6.5} ${dx - 6.5},${dy}`, "human", "bg", 1.6), `Age 60+: ${aF(k.n_eff_60plus, 1)} · ≤ ${aR0(ub60)}/cell`)); }
    const tu = aUb(pc.target, pl, "ub95_70");
    if (pc.target?.n_eff_70 > 0 && tu != null) svg.append(tipOn(aC(sx(pc.target.n_eff_70), sy(tu), 5, "bg", "ok", 2), `Target ${aN(pc.target.n_eff_70)}: ≤ ${aR0(tu)}/cell`));
    svg.append(aT(14, mT + pH / 2, "95% ceiling (/ cell)", 0, "m", 0, `rotate(-90 14 ${mT + pH / 2})`), aT(mL + pW / 2, hh - 5, "Effective diploid cell-genomes (log scale)", 0, "m"));
    const ld = (bg, bd, t) => aSpn(null, h("i.m-dot", { style: { background: aV(bg), border: bd ? `2px solid ${aV(bd)}` : null } }), t);
    ho.append(svg, aD("legend small", ld("donor", "", "Age-70"), ld("human", "", "Age 60+"), ld("bg", "ok", `Target (${aN(pc.target?.n_eff_70 ?? 600)})`)));
  });
  return [split, lethal, c];
}

function ageScorecard(w) {
  const qa = w === "qa", rows = qa ? QA_M : QB_M, cols = qa ? ["k=0", "Batch", "All ages", "Feasible"] : ["Impact", "k=0", "Confound", "Feasible"];
  return h("details.m-fold",
    h("summary", qa ? "Why we picked these Q-A tests — 7 methods compared (★ A1 + A3 chosen; A4 secondary)" : "Why we picked these Q-B tests — 6 methods compared (★ B1 + B2 chosen; B3 lane)"),
    aD("m-fb", tableFrom({ head: ["Method", "Role", ...cols, "Why"], rows: rows.map(([nm, rl, sc, why]) => [nm.startsWith("★") ? bold(nm) : nm, aTag(rl, nm.startsWith("★") ? "ok" : rl === "Infeasible" ? "bad" : "m"), ...[...sc].map(v => aSpn(`ag-d d${v}`, v === "2" ? "●" : v === "1" ? "◐" : "○")), aSm(why)]) })));
}

function ageRulerSvg(k, st, { mini = false, target = null, width = 760 } = {}) {
  const pl = st?.plethal, ub = aUb(k, pl, "ub95_70"), tgt = aUb(target, pl, "ub95_70") ?? 0.0059;
  const w = Math.max(320, Math.floor(width)), hh = mini ? 114 : 150, mL = 22, pW = w - 44, ty = mini ? 58 : 78;
  const xO = v => mL + ((aCl(L10(Math.max(1e-4, v)), -4, 4) + 4) / 8) * pW, x0 = xO(1e-4), x1 = xO(0.01), x2 = xO(0.1), x3 = xO(1e4);
  const svg = aSvg(w, hh, `chart ${mini ? "age-ov-svg" : "ag-ruler"}`, "Log-scale biological sufficiency ruler", aR(x0, ty - 7, x1 - x0, 14, "ok", 0, 6, 0.16), aR(x1, ty - 7, x2 - x1, 14, "warn", 0, 0, 0.18), aR(x2, ty - 7, x3 - x2, 14, "line-2", 0, 6, 0.45));
  ["10⁻⁴", "10⁻³", "0.01", "0.1", "1", "10", "100", "1k", "10⁴"].forEach((l, i) => { const x = xO(10 ** (i - 4)); svg.append(aL(x, ty - 7, x, ty + 9, "line-2"), aT(x, ty + 21, l, "num age-ax", "m")); });
  for (const [v, col, l, dy] of [[0.01, "ok", mini ? "0.01 SASP (1%)" : "0.01 · Paracrine/SASP (1% cells)", -28], [0.1, "warn", mini ? "0.10 Driver (10%)" : "0.10 · Cell-autonomous driver (10%)", -13]]) { const x = xO(v); svg.append(aL(x, ty + dy + 4, x, ty + 10, col, 1.6, "4 2"), aT(x, ty + dy, l, "halo ag-rsub", "m", col)); }
  for (const [v, l, dy, an] of (mini ? [[0.2, "~0.20 L1", 35, "s"], [2000, "~2,000 SNVs", 35, "e"]] : [[0.2, "~0.20 Human L1", 50, "m"], [1.5, "~1.5 SVs", 36, "m"], [200, "~200 Indels", -14, "m"], [2000, "~2,000 SNVs", 36, "e"]])) { const x = xO(v); svg.append(aL(x, dy > 0 ? ty + 7 : ty - 7, x, ty + dy + (dy > 0 ? -10 : 4), "ink-3"), tipOn(aC(x, ty, 4, "ink-2", "bg", 1.2), `${l} / cell by age 70`), aT(x, ty + dy, l, 0, an)); }
  if (tgt > 0) { const x = xO(tgt); svg.append(aL(x, ty + 7, x, ty + (mini ? 25 : 35), "ok", 1.2), tipOn(aC(x, ty, 4.5, "bg", "ok", 2), `Target: ≤ ${aR0(tgt)}/cell`), aT(x, ty + (mini ? 36 : 47), mini ? "Target (~0.005)" : `Phase 1 target (~${aR0(tgt)})`, 0, mini ? "e" : "m", "ok")); }
  if (ub != null && ub > 0) {
    const ux = xO(ub), py = mini ? 17 : 21, anc = ux > w - 130 ? "e" : ux < 130 ? "s" : "m";
    const ceilFill = "light-dark(color-mix(in srgb,var(--donor) 68%,#000),var(--donor))";
    svg.append(aL(x0, ty, ux, ty, "donor", 3), aL(ux, py + 5, ux, ty - 6, "donor", 2), tipOn(aPl(`${ux},${ty - 4} ${ux - 6},${ty - 13} ${ux + 6},${ty - 13}`, "donor"), `Live 95% ceiling (${pl === "50" ? "50%" : "15%"}): ≤ ${aR0(ub)}/cell`), aT(ux, py, `← Live 95% ceiling: ≤ ${aR0(ub)} / cell`, "halo ag-rtit", anc, ceilFill));
  } else svg.append(aT(mL + pW / 2, mini ? 18 : 21, "Live ceiling appears once aged clonal or HiFi runs finish", 0, "m"));
  if (!mini) svg.append(aT(mL + pW / 2, hh - 5, "Events per human cell by age 70 (log₁₀ scale — left is rarer)", 0, "m"));
  return svg;
}

function ageLocusCard(ag) {
  const ls = ag.locus_selection ?? {}, bins = ls.bins?.length ? ls.bins : DEF_BINS, we = ls.within_exon ?? {}, yo = ls.young_vs_old_shift ?? {}, ch = ls.ch_drivers_excluded?.count ?? 0, nd = ls.min_hits_required ?? 30, hv = ls.n_hits ?? 0;
  const orT = (v, fb) => (v != null ? `OR=${aF(v, 2)}` : fb), pS = p => (p != null ? ` · p=${aP0(p)}` : "");
  const key = aD("age-checks-3", [["bad", "26%", "OR < 1 · Toxic / cell-killing", "Depleted in essential exons."], ["info", "62%", "OR ≈ 1 · Harmless passenger", "Random across genome."], ["warn", "92%", "CH drivers · Quarantined", "26 blood-clone genes excluded."]].map(([c, w, t, d]) => aD(`ag-px ${c}`, aSpn("ag-pxb", h("i", { style: { width: w } })), bold(t), aSm(d))));
  const body = !ls.powered
    ? aD("stack-s", h("p.small", `${aN(hv)}/${aN(nd)} de novo ${aVT()} single-cell hits needed.${ch ? ` ${plural(ch, "CH hit")} quarantined.` : ""}`), h("div.ds-prog-track", { role: "progressbar", "aria-valuenow": String(hv), "aria-valuemax": String(nd) }, h("i", { style: { width: `${aCl(hv / Math.max(1, nd) * 100, 0, 100).toFixed(1)}%` } })), aD("m-row", bins.map(b => aTag(`${b.label}${b.genome_frac != null ? ` · ${aPc(b.genome_frac)}` : ""}`))))
    : aD("stack-s", aD("age-checks-3",
      aK("Within-exon constrained", orT(we.or_essential_vs_nonessential, "Few exons"), `${aN(we.essential_obs ?? 0)}/${aN(we.total_exon_obs ?? 0)} (exp ${aPc(we.expected_essential_frac ?? 0.1451)})${pS(we.p_value)}`),
      aK("Young → Old shift", orT(yo.or_old_vs_young, "Pending"), `Y ${aN(yo.young_essential ?? 0)}/${aN(yo.young_total ?? 0)} vs O ${aN(yo.old_essential ?? 0)}/${aN(yo.old_total ?? 0)}${pS(yo.p_value)}`),
      aK("Blood-clone (CH) drivers", aN(ch), "Excluded from ageing test", "Clonal-hematopoiesis (CH) blood-clone driver genes excluded from selection tests.")),
      tableFrom({ head: ["GENCODE v50", "Genome", "Obs", "Exp", tipQ("Foreign RR", "Observed / expected foreign enrichment vs genome share"), tipQ("TE RR", "Observed / expected endogenous TE enrichment vs genome share"), "p"], rows: bins.map(b => [b.label, aPc(b.genome_frac), aN(b.obs), aF(b.exp, 1), b.rr_foreign != null ? aF(b.rr_foreign, 2) : "–", b.rr_endog_te != null ? aF(b.rr_endog_te, 2) : "–", aP0(b.p_adj)]) }));
  return aBox("ageing-locus", "Functional gene selection (Method B2)", ls.powered ? `Powered (${aN(hv)})` : `Gated: ${aN(hv)}/${aN(nd)}`, ls.powered ? "ok" : "m", ["GENCODE v50 + gnomAD v4.1 (3,140 constrained genes, LOEUF ≤ 0.35 / pLI ≥ 0.90; 14.5% of exon bp)."], key, body);
}

function ageBulkCard(bk) {
  const hits = bk.hits ?? [];
  return aBox("ageing-bulk", "Bulk WGS Clonal-Sweep Lane (Method B3 · exploratory)", `${aN(bk.n_samples_aged ?? 0)} aged bulk · ${plural(bk.n_studies ?? 0, "study", "studies")}`, "m",
    [`${plural(bk.foreign_k_tier12 ?? 0, `de novo ${aVT()} clonal hit`)} (≥15% VAF; separate from single-cell ceilings). `, bk.vaf_available ? "Local VAF shown." : hits.length ? "Local VAF omitted (<8× ref depth)." : "Archive 1-kb VAF active (≥8× ref guard)."],
    hits.length ? tableFrom({ head: ["Donor", V4_SCHEMA ? "Grade" : "Tier", "Locus", "Gene", "Sample (age)", tipQ("VAF", "Variant allele fraction — share of local host reads carrying the insertion.")], rows: hits.slice(0, 8).map(x => [x.id != null ? aA(address(`insertion/${x.id}`), donorShortLabel(x.virus || x.label, 22)) : donorShortLabel(x.virus || x.label, 22), x.ev_grade ?? (V4_SCHEMA ? `P${x.tier}` : `Tier ${x.tier}`), x.chr && x.pos != null ? place(x.chr, x.pos) : x.chr || "–", x.genes || x.where || "–", `${(x.samples ?? []).join(", ")}${x.ages?.length ? ` (${x.ages.map(a => `${aF(a, 0)}y`).join(", ")})` : ""}`, x.vaf != null ? percent(x.vaf) : "<8× ref (n/a)"]) }) : aPm("0 aged bulk clonal hits so far."));
}

function ageSensCard(ag) {
  const sn = ag.sensitivity, arms = sn?.non_normal_arms ?? [], ak = sn?.all_arms_kpis;
  if (!sn || (!sn.quarantined_samples_plan && !arms.length)) return null;
  const ub = x => (x?.ub95_70_lethal_adj != null ? `≤ ${aR0(x.ub95_70_lethal_adj)}/cell` : "–");
  const armLbl = raw => ({ ulms: "ULMS (sarcoma)" })[String(raw || "").toLowerCase()] ?? upper(String(raw || "").replaceAll("_", " "));
  return aBox("ageing-sens", "Quarantined non-normal & disease arms (sensitivity)", `${aN(sn.quarantined_samples_done ?? 0)}/${aN(sn.quarantined_samples_plan ?? 0)} done`, "warn",
    ["Excluded from primary healthy results; combined healthy + quarantined sensitivity: ", ak ? `${aF(ak.n_eff_70 ?? 0, 1)} age-70 cells · ${aN(ak.foreign_k ?? 0)} de novo · ${ub(ak)}` : "pending", "."],
    arms.length ? tableFrom({
      head: ["Arm", "Study", "Modality", "Donors", "Done/plan", tipQ("Age-70 N_eff", "Effective age-70 diploid cell-genomes contributed"), tipQ("k", "De novo foreign single-cell hits"), "95% ceiling"],
      rows: arms.map(x => [armLbl(x.disease_arm), x.study, MOD_LABEL[x.modality] ?? x.modality, aN(x.n_donors), `${aN(x.n_samples_done)}/${aN(x.n_samples_plan)}`, aF(x.n_eff_70 ?? 0, 2), aN(x.foreign_k ?? 0), ub(x)]),
    }) : null);
}

function ageAuditSec(ag, st, sc) {
  const mm = ag.mechanism_matrix ?? {}, rows = mm.rows ?? [], cols = mm.cols ?? [], mat = mm[st.mview] ?? mm.all ?? [], mx = Math.max(1, ...mat.flatMap(r => r)), allLbl = aVA(), mT = `Descriptive split across ${allLbl} (never for inference).`, th = (s2, c, k) => h("th", { scope: s2, class: c }, k);
  const matBlk = rows.length && cols.length ? aD("stack-s",
    aD("age-check-top", aH3(`Mechanism × Donor Matrix (${allLbl})`), aCh("Descriptive age split", "Age split", [["all", "All ages", mT], ["young", "Younger (< median)", mT], ["old", "Older (≥ median)", mT]], st.mview, v => aHr({ ...st, mview: v }))),
    h("p.notice.warn.small", bold(`Descriptive raw counts across ${V4_SCHEMA ? "all verdicts" : "all tiers (Tiers 1–5)"} — never infer age trends from pooled counts. `), "Click any cell for Overview."),
    aD("tablewrap", h("table.heatmap", { "aria-label": "Mechanism by donor matrix" },
      h("thead", h("tr", th("col", "hm-row", "Mechanism"), cols.map(c => th("col", "hm-col", aSpn(null, kindName(c)))))),
      h("tbody", rows.map((rk, ri) => h("tr", tipOn(th("row", "hm-row", MECH[rk]?.[0] ?? rk), MECH[rk]?.[1] || ""), cols.map((ck, ci) => {
        const val = mat[ri]?.[ci] ?? 0, hf = val ? geneHeatFill(val, 1, mx) : null;
        return h("td.hm-td", val ? h("a.hm-cell", { href: listHref({ kind: ck, tier: "all" }), style: { "--hm-bg": hf.bg, "--hm-fg": hf.fg } }, aN(val)) : aSpn("hm-empty"));
      }))))))) : aPm("No mechanism matrix yet.");
  const pM = new Map((ag.paired_strata ?? []).map(x => [`${x.study}|${x.modality}`, x]));
  const audTbl = sc.length ? aD("stack-s", aH3(`Study & Stratum Audit (${aN(sc.length)} cohorts, biological donors)`), tableFrom({
    head: ["Study & tissue", "Role", "Modality", "Donors", "Done/plan", "Ages", tipQ("Age-70 N_eff", "Effective age-70 diploid cell-genomes contributed"), "Slope/10y", "Confounds"],
    rows: sc.map(x => { const ps = pM.get(`${x.study}|${x.modality}`); return [x.label || x.study, ROLE_L[x.role]?.[0] ?? x.role, MOD_LABEL[x.modality] ?? x.modality, `${aN(x.n_donors)}${x.n_donors_done != null ? ` (${aN(x.n_donors_done)} done)` : ""}`, `${aN(x.n_done)}/${aN(x.n_plan)}`, aSp(x), aF(x.n_eff_70 ?? 0, 2), ps?.foreign?.slope_per_10y != null ? `${aS0(ps.foreign.slope_per_10y)} (p=${aP0(ps.foreign.p)})` : "–", aCf(x.confounds) || "clean"]; }),
  })) : null;
  const isOpen = st.mview !== "all" || (typeof openFolds !== "undefined" && Boolean(openFolds.get("ageing-audit-fold")));
  const det = h("details.fold", { id: "ageing-audit-fold", open: isOpen, ontoggle: e => { if (typeof openFolds !== "undefined") openFolds.set("ageing-audit-fold", Boolean(e.target?.open)); } },
    h("summary", h("span.t", { id: "ageing-audit-t" }, "4. Full Audit & Transparency"), aSpn("hint", `Mechanism × Donor (${allLbl}), Sensitivity & Study audit`)),
    aD("inside stack", matBlk, ageSensCard(ag), audTbl));
  det.open = isOpen;
  return h("section.block.age-step", { id: "ageing-audit", "aria-labelledby": "ageing-audit-t" }, det);
}

function viewAgeing(route) {
  const ag = DOC?.ageing ?? null, root = aD("stack age-story"), q = n => route.query.get(n);
  const mod = SC_MODS.some(([k]) => k === q("mod")) ? q("mod") : "all", pl = q("plethal") === "50" ? "50" : "15", mv = ["all", "young", "old"].includes(q("mview")) ? q("mview") : "all", st = { mod, plethal: pl, mview: mv };
  if (!ag) {
    root.append(pageHead("Do foreign DNA insertions rise with age?", "Single-cell audit across human age"), empty("No ageing analysis yet", "Process samples with donor ages to populate."));
    return finish("Ageing verdict", root, "ageing");
  }
  const { verdict: v, cal, kpis: k, funnel: fn, studyCoverage: sc, bulkLane: bk } = ageNorm(ag, mod), pc = ag.power_curve ?? {};
  const ub70 = aUb(k, pl, "ub95_70"), ub60 = aUb(k, pl, "ub95_60plus"), qas = v.qa_status, qbs = v.qb_status, [qaL, qaC] = QA_B[qas] ?? ["Pending", "m"], [qbL, qbC] = QB_B[qbs] ?? ["Pending", "m"];
  const fH = listHref({ tier: "1,2", kind: BIO_K, group: "cohort" });
  const noBulk = tipOn(h("span.tipq.small", { tabindex: "0" }, "? Why no Bulk?"), ["Why no Bulk?", "30× bulk WGS sees ≥15% VAF clones; runs in Section 3."]);

  root.append(pageHead("Do foreign DNA insertions rise with age — and speed up ageing?",
    [bold("Q-A (rise?)"), " vs ", bold("Q-B (ageing impact?)"), ` · ${aVT()} single-cell calls. `, aA(address("help", { part: "m-ageing" }), "Methods →")],
    aD("ag-mbar", aCh("Single-cell modality", "Assay", SC_MODS, mod, mk => aHr({ ...st, mod: mk }), noBulk), aSm("Filters Q-A & Q-B (Bulk in Section 3)."))),
    ageRoadmap(v, cal, k, fn));

  const dO = cal.passed && ub70 != null && ub70 <= (pc.thresh_driver ?? 0.1), mO = cal.passed && ub70 != null && ub70 <= (pc.thresh_minor ?? 0.01);
  const hCard = (vc, ql, pL, pC, ex, title, sub, kids, ft) => h("article", { class: `verdict-card v-${vc}` }, aD("vc-top", aSm(bold(ql)), aSpn(`vc-pill ${pC}`, pL), ex), h("h2.vc-head", title), h("p.vc-sub", sub), aD("ag-m3", ...kids), ft);
  const hero = h("section.ag-dual", { "aria-label": "Dual-question ageing verdict" },
    hCard(qas === "rising" ? "supported" : qas === "flat_bounded" ? "ruled_out_driver" : "gathering_power", "Question A", qaL, qaC, aTag(cal.passed ? "Calibration passed ✓" : "Calibration pending", cal.passed ? "ok" : "warn"), "Do foreign insertions increase with age?", v.qa_headline, [
      aK("Within-study slope", k.slope_per_10y != null ? `${aS0(k.slope_per_10y)}/10yr` : "Pending", k.score_p != null ? `exact p=${aP0(k.score_p)}` : `${plural(k.n_studies_paired ?? 0, "cohort")} paired`, "Exact Stratified Poisson Linear-Trend Score Test."),
      aK(`Age-70 ceiling (${pl}%)`, ub70 != null ? `≤ ${aR0(ub70)}/cell` : "Pending", [aA(fH, `${aN(k.foreign_k ?? 0)} de novo`), ` · ${aF(k.n_eff_70 ?? 0, 1)}/${aN(k.n_eff_70_target ?? 600)} effective age-70 cells`], "Exact 95% upper bound (UB) across effective age-70 diploid cell-genomes (N_eff)."),
      aK("Age 60+ ceiling", ub60 != null ? `≤ ${aR0(ub60)}/cell` : "Pending", `${aF(k.n_eff_60plus ?? 0, 1)} elderly cells (≥60 yr)`, "Elderly-only 95% upper bound (UB) across effective cells (N_eff) at age ≥60 yr; no linearity assumption."),
    ]),
    hCard(qbs === "plausible_test_selection" ? "supported" : qbs.startsWith("ruled_out") ? "ruled_out_minor" : "gathering_power", "Question B", qbL, qbC, null, "Could they speed up ageing?", v.qb_headline, [
      aK("0.10/cell · Cell-autonomous driver", dO ? "Ruled out ✓" : "Testing", "10% of cells hit by age 70"),
      aK("0.01/cell · Paracrine/SASP co-factor", mO ? "Ruled out ✓" : "Testing", "1% of cells hit (senescent fraction)", "Senescence-associated secretory phenotype (SASP): whether 1% damaged cells trigger paracrine ageing."),
    ], h("p.ag-bnd.small.muted", bold("Causal scope: "), v.causal_boundary)));

  const ruler = aChrt("ageing-ruler", "Biological sufficiency ruler (Method B1 · age-70 events / cell)", `Log scale 10⁻⁴ to 10⁴ at ${pl}% cell loss (toggle in Section 2).`, ho => {
    const rw = widthOf(ho);
    ho.append(ageRulerSvg(k, st, { mini: rw < 520, target: pc.target, width: rw }), aPm(ub70 != null ? `Live ceiling (≤ ${aR0(ub70)}/cell) vs somatic load (~2,000 SNVs, ~0.20 human L1) & ageing bars (0.10 driver, 0.01 paracrine/SASP). ` : "Ceiling joins once clonal or HiFi runs finish. ", bold("Caveat: "), LYSIS_C));
  });
  const sec = (id, t, l, ...b) => h("section.block.age-step", { id, "aria-labelledby": `${id}-t` }, aD("stack-s", h("h2", { id: `${id}-t` }, t), h("p.age-step-lead", l)), ...b);
  root.append(hero,
    sec("ageing-cal", "1. Can we trust a zero?", "Verify positive recall & false-positive floor, trace Overview calls to de novo k, and check assay credit.", ...ageSec1(ag, cal, k, fn)),
    sec("ageing-qa", "2. Question A: Do foreign insertions rise with age?", "Within-study donor-clustered trend plus dual Age-70 & Age 60+ single-cell ceilings.", ...ageSwimAndForest(ag, k, sc), ...agePower(ag, k, st, v.survivorship_caveat), ageScorecard("qa")),
    sec("ageing-qb", "3. Question B: Could they speed up ageing (vs harmless passengers)?", "Sufficiency vs somatic load, constrained-exon selection (k≥30), and bulk clonal sweeps.", ruler, ageLocusCard(ag), ageBulkCard(bk), ageScorecard("qb")),
    ageAuditSec(ag, st, sc));
  return finish("Ageing verdict", root, "ageing");
}
