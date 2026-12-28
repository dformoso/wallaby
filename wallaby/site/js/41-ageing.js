// 41-ageing: calm, narrative-driven LGT-and-human-ageing verdict page (#/ageing, alias #/verdict).
// All filters live strictly in the URL hash query (?mod=..., ?plethal=15|50, ?mview=all|young|old). Zero localStorage.

const AGE_VERDICT_BADGE = {
  gathering_power: ["Gathering data", "info"],
  supported: ["Supported", "bad"],
  ruled_out_driver: ["Major driver ruled out", "ok"],
  ruled_out_minor: ["Ruled out", "ok"],
};
const MECH_LABELS = {
  canonical_te: "Clean TE / LTR jump",
  break_capture: "DNA break capture",
  chimera_artifact: "Chimera / lab artifact",
  human_paralog: "Human repeat / paralog",
  unresolved: "Unresolved join",
};
const MECH_TIPS = {
  canonical_te: "Joins sit at exact outer transposon/LTR ends with matching target-site duplication.",
  break_capture: "Foreign DNA fragment captured inside a host double-strand break (internal ends).",
  chimera_artifact: "PCR chimera, vector, or low-uniqueness artifact (excluded from ageing verdict).",
  human_paralog: "Maps inside an existing human transposon or repeat (excluded from ageing verdict).",
  unresolved: "Spanning pairs only or ambiguous ends — inspect read graph.",
};
const AGE_MODS = [
  ["all", "All", "All modalities combined"],
  ["clonal", "Clonal", "Single-cell colonies & organoids (~0.85 effective cells each; WGA excluded)"],
  ["hifi", "HiFi", "PacBio HiFi long reads (~10.2 cells/sample; sees non-dividing & senescent cells)"],
  ["ont", "ONT", "Nanopore long reads (~6.0 cells/sample once single-molecule FP check passes)"],
  ["bulk", "Bulk", "Bulk short-read WGS (detects clonal expansions & viral baselines; 0 single-cell credit)"],
];
const AGE_COMPARTMENTS = [
  "Essential exons & regulatory (~8%)",
  "Non-essential exons (~2%)",
  "Harmless introns (~40%)",
  "Between genes (~50%)",
];
const fmtRate = v => (v == null || !Number.isFinite(v) ? "–" : v >= 1 ? fixed(v, 2) : v >= 0.01 ? fixed(v, 3) : v === 0 ? "0" : fixed(v, 4));
const fmtSlope = v => (v == null || !Number.isFinite(v) ? "–" : `${v > 0 ? "+" : v < 0 ? "−" : ""}${fmtRate(Math.abs(v))}`);

function ageingData() {
  return DOC?.ageing ?? null;
}

function ageingHref(params = {}) {
  return address("ageing", {
    mod: params.mod && params.mod !== "all" ? params.mod : "",
    plethal: params.plethal === "50" ? "50" : "",
    mview: params.mview && params.mview !== "all" ? params.mview : "",
  });
}

function ageTbl(head, rows) {
  return h("div", { class: "tablewrap" }, h("table", { class: "m-tbl" },
    h("thead", null, h("tr", null, head.map(t => h("th", { scope: "col" }, t)))),
    h("tbody", null, rows.map(cells => h("tr", null, cells.map((cell, i) => h(i === 0 ? "th" : "td", i === 0 ? { scope: "row" } : null, cell)))))));
}

function ageStep(id, title, lead, ...body) {
  return h("section", { class: "block age-step", id, "aria-labelledby": `${id}-t` },
    h("div", { class: "stack-s" },
      h("h2", { id: `${id}-t` }, title),
      lead ? h("p", { class: "age-step-lead" }, lead) : null),
    ...body);
}

function ageingCalStep(cal, kpis) {
  const viralPill = cal.viral_pos_ctrl_ok ? ["Passed ✓", "ok"] : ["Pending", "warn"];
  const meiPill = cal.germline_mei_pass ? ["Passed ✓", "ok"] : ["Pending", "warn"];
  const negHits = kpis.neg_ctrl_k ?? 0;
  const negPill = negHits === 0 ? ["Clean (0 hits)", "ok"] : [`${number(negHits)} hits`, "warn"];
  return ageStep("ageing-cal", "1. First, prove our detectors work",
    "Before trusting a 'no effect' verdict, two positive checks must pass — and negative controls set our false-positive floor.",
    h("div", { class: "age-checks-3" },
      h("article", { class: "age-check" },
        h("div", { class: "age-check-top" }, bold("Wave 0 viral baselines"), h("span", { class: `dtag ${viralPill[1]}` }, viralPill[0])),
        h("div", { class: "k-val num" }, tally({ tier: "1,2", kind: "virus", tsd: "all" }, n => `${number(n)} verified`, { none: "0 verified" })),
        h("small", { class: "muted" }, "Proves we detect real integrations (HIV-1, HPV18, KSHV, HAdV-5, HBV).")),
      h("article", { class: "age-check" },
        h("div", { class: "age-check-top" }, bold("Inherited human TE recall"), h("span", { class: `dtag ${meiPill[1]}` }, meiPill[0])),
        h("div", { class: "k-val num" }, cal.germline_mei_recall != null ? `${fixed(cal.germline_mei_recall * 100, 1)}%` : "Pending (need ≥85%)"),
        h("small", { class: "muted" }, "Proves clonal and long-read runs catch real mobile-element jumps.")),
      h("article", { class: "age-check" },
        h("div", { class: "age-check-top" }, bold("Negative controls (noise floor)"), h("span", { class: `dtag ${negPill[1]}` }, negPill[0])),
        h("div", { class: "k-val small" }, kpis.bound_method === "feldman_cousins_bg" ? "Background-adjusted bound active" : "Exact zero-background bound active"),
        h("small", { class: "muted" }, "Archaea, synthetic decoys, and lab vectors — any hit widens the upper limit."))));
}

function ageingMapStep() {
  const modStats = key => {
    let total = 0, done = 0, wga = 0;
    for (const sp of SAMPLES) {
      const m = SAMPLE_MOD.get(sp.name) || "bulk";
      if (key === "clonal" && (m === "wga" || sp.wga)) {
        total++;
        wga++;
        if (stageOf(sp) === "done") done++;
        continue;
      }
      if (m !== key) continue;
      total++;
      if (stageOf(sp) === "done") done++;
    }
    return `${number(done)} / ${number(total)}${wga ? ` (${number(wga)} WGA excl.)` : ""}`;
  };
  const callRows = [
    ["Confirmed & Probable · Foreign biological", bold("Counted in verdict"), "High-confidence non-viral foreign insertions (aged samples only; excludes chimeras & human paralogs).", tally({ tier: "1,2", kind: "foreign_euk_te,bacterial_mge,euk_microbe_diet", group: "cohort", tsd: "all" }, number, { none: "0" })],
    ["Confirmed & Probable · Viruses & phages", "Positive baseline", "Wave 0 calibration only — kept out of non-viral LGT counts.", tally({ tier: "1,2", kind: "virus", tsd: "all" }, number, { none: "0" })],
    ["Confirmed & Probable · Negative controls", "False-positive floor", "Archaea, synthetic decoys & lab vectors — raises noise floor if > 0.", tally({ tier: "1,2", kind: "negative_control", tsd: "all" }, number, { none: "0" })],
    ["Possible & Weak (incl. Held back)", "Excluded from verdict", "Stay in Overview & Chapter 6 below for inspection without inflating rates.", [tally({ tier: "3,4", tsd: "all" }, number, { none: "0" }), " (", tally({ caution: "held", tier: "all", tsd: "all" }, n => `${number(n)} held`, { none: "0 held" }), ")"]],
  ];
  const modRows = [
    ["Clonal colonies / organoids", "~0.85 cells (0 if WGA)", "Whole colony inherits 1 founding cell's insertions (~50% VAF); WGA excluded for chimera noise.", modStats("clonal")],
    ["PacBio HiFi long reads", "~10.2 cells", "Single 15–25 kb read spans host→insert→host, catching non-dividing & senescent cells too.", modStats("hifi")],
    ["ONT long reads", "~6.0 cells (gated)", "Credited only once single-molecule negative-control FP rate < 0.001/sample.", modStats("ont")],
    ["Bulk short-read WGS", "0 single-cell", "30× bulk cannot spot 1-in-a-million single-cell hits; detects clonal expansions & runs Wave 0 viral controls.", modStats("bulk")],
  ];
  return ageStep("ageing-map", "2. What counts here — and what stays separate",
    "This tab filters Overview down to high-confidence non-viral foreign calls in aged primary cells, while keeping baselines and lower-confidence calls separate.",
    h("div", { class: "age-subcard" },
      h("h3", null, "Which calls from Overview count"),
      ageTbl(["Source", "Role here", "Why", "Overview"], callRows)),
    h("div", { class: "age-subcard" },
      h("h3", null, "Which samples supply single-cell power"),
      ageTbl(["Modality", "Credit", "Why", "Done / plan"], modRows)));
}

function viewAgeing(route) {
  const ag = ageingData();
  const root = h("div", { class: "stack age-story" });
  const mod = AGE_MODS.some(([k]) => k === route.query.get("mod")) ? route.query.get("mod") : "all";
  const plethal = route.query.get("plethal") === "50" ? "50" : "15";
  const mview = ["all", "young", "old"].includes(route.query.get("mview")) ? route.query.get("mview") : "all";
  const state = { mod, plethal, mview };

  if (!ag) {
    root.append(pageHead("Does foreign DNA accelerate human ageing?", "LGT and human ageing analysis"),
      empty("No ageing analysis yet", "Re-run or process samples with donor ages to populate this verdict page."));
    return finish("Ageing verdict", root, "ageing");
  }

  const sliceKey = mod !== "all" && ag.slices?.[`mod:${mod}`] ? `mod:${mod}` : "all";
  const activeSlice = ag.slices?.[sliceKey] ?? { verdict: ag.verdict, kpis: ag.kpis };
  const verdict = activeSlice.verdict ?? ag.verdict ?? {};
  const kpis = activeSlice.kpis ?? ag.kpis ?? {};
  const cal = ag.calibration ?? {};
  const ubShown = plethal === "50" ? kpis.ub95_70_lethal_50 : kpis.ub95_70_lethal_adj;
  const [vLabel, vCls] = AGE_VERDICT_BADGE[verdict.status] ?? ["Pending", "muted"];
  const foreignOverviewHref = listHref({ tier: "1,2", kind: "foreign_euk_te,bacterial_mge,euk_microbe_diet", group: "cohort" });
  const donorCount = DONOR_TOTAL || CONTIGS.length;

  root.append(pageHead("Does foreign DNA accelerate human ageing?",
    ["A step-by-step test of whether non-viral foreign insertions accumulate in human cells with age. ", h("a", { href: address("help", { part: "m-ageing" }) }, "Full ageing math in Methods →")],
    h("div", { class: "menus" },
      h("div", { class: "choice", role: "group", "aria-label": "Modality" },
        h("span", { class: "label" }, "Modality"),
        AGE_MODS.map(([k, lbl, tip]) => tipOn(h("a", { class: "chip", href: ageingHref({ ...state, mod: k }), "aria-current": mod === k ? "true" : undefined }, lbl), tip))))));

  const hero = h("section", { class: `verdict-card age-hero v-${verdict.status || "gathering_power"}`, "aria-label": "Headline ageing verdict" },
    h("div", { class: "vc-top" },
      h("span", { class: `vc-pill ${vCls}` }, vLabel),
      h("span", { class: `dtag ${cal.passed ? "ok" : "warn"}` }, cal.passed ? "Calibration passed ✓" : "Calibration pending")),
    h("h2", { class: "vc-head" }, verdict.headline || vLabel),
    h("p", { class: "vc-sub" }, verdict.summary || ""),
    h("div", { class: "age-kpis-3" },
      kpiBox("Single-cell progress", `${fixed(kpis.n_eff_70 ?? 0, 1)} / ${number(kpis.n_eff_70_target ?? 600)} age-70 cells`, `Clonal ${fixed(kpis.n_eff_70_clonal ?? 0, 1)} · Long-read ${fixed(kpis.n_eff_70_direct_lr ?? 0, 1)}`),
      kpiBox(`Current 95% ceiling (${plethal}% lethal)`, ubShown != null ? `≤ ${fmtRate(ubShown)} / cell` : "Waiting for clonal/HiFi", [h("a", { href: foreignOverviewHref }, plural(kpis.foreign_k ?? 0, "foreign call")), ` across ${number(kpis.n_samples_aged ?? 0)} aged samples`]),
      kpiBox("Same-study age trend", kpis.slope_per_10y != null ? `${fmtSlope(kpis.slope_per_10y)} / 10 yr` : "Waiting for paired cohorts", `${plural(kpis.n_studies_paired ?? 0, "eligible study", "eligible studies")}${kpis.slope_p != null ? ` · p = ${fmtRate(kpis.slope_p)}` : ""}`)),
    h("div", { class: "age-links" },
      h("a", { href: listHref({ tier: "all" }) }, "Overview (all calls) →"),
      h("a", { href: address("samples") }, "Samples & queue order →"),
      donorCount ? h("a", { href: address("donors", { all: true }) }, `Screened donors (${number(donorCount)}) →`) : null,
      h("a", { href: address("help", { part: "m-ageing" }) }, "Ageing methods & equations →")));

  const flipRules = h("div", { class: "age-rules", role: "region", "aria-label": "How the verdict flips" },
    h("div", { class: "age-rule" }, bold("Supported"), h("span", { class: "muted" }, "Same-study slope > 0 (p < 0.01), ≥2 eligible studies, ≥4 foreign calls.")),
    h("div", { class: "age-rule" }, bold("Major driver ruled out"), h("span", { class: "muted" }, "Calibration passed & 95% upper limit ≤ 0.10 / cell by age 70 (below human LINE-1 at ~0.20).")),
    h("div", { class: "age-rule" }, bold("Minor co-factor ruled out"), h("span", { class: "muted" }, "Calibration passed & 95% upper limit ≤ 0.01 / cell by age 70 (< 1 in 100 cells).")));

  const allStrata = [
    ...(ag.paired_strata ?? []).map(st => ({ ...st, kind: "Same-study trend" })),
    ...(ag.upper_bound_only_strata ?? []).map(st => ({ ...st, kind: "Upper-bound only" })),
  ];

  root.append(
    hero,
    ageingCalStep(cal, kpis),
    ageingMapStep(),
    ageStep("ageing-trend-step", "3. Do foreign insertions rise with age?",
      "Young and old donors are compared strictly inside the same study, tissue, modality, and prep so lab differences never fake an age trend.",
      ageingStrataChart(ag)),
    ageStep("ageing-power-step", "4. If not rising, how rare must they be?",
      "Each inspected age-70 cell-genome pushes the maximum plausible rate down — crossing a dashed line rules out that hypothesis once Chapter 1 calibration passes.",
      ageingPowerChart(ag, state, verdict.survivorship_caveat),
      flipRules),
    ageStep("ageing-locus-step", "5. Do surviving insertions avoid critical DNA?",
      "If insertions into critical genes kill the cell, survivors should cluster in harmless introns or between genes — tested once ≥30 verified foreign calls arrive (excluding 26 blood-clone cancer genes).",
      ageingLocusChart(ag)),
    ageStep("ageing-breakdown-step", "6. Full breakdown across all calls",
      "Includes every evidence level (Confirmed through Weak) so real biology and lab artifacts sit side by side. Click any count to inspect in Overview.",
      ageingMatrixChart(ag, state),
      allStrata.length ? fold(`Study & stratum breakdown (${number(allStrata.length)})`, () => tableFrom({
        head: ["Study & tissue", "Analysis role", "Modality", "Samples", "Donors", "Age-70 cells", "Foreign calls", "Neg controls", "Trend / 10 yr", "Notes"],
        rows: allStrata.map(st => [
          st.study_label || st.study,
          st.kind,
          MOD_LABEL[st.modality] ?? st.modality,
          number(st.n_samples),
          number(st.n_donors),
          fixed(st.n_eff_70 ?? 0, 1),
          st.foreign ? `${number(st.foreign.hits_y + st.foreign.hits_o)}` : number(st.foreign_k ?? 0),
          st.neg_ctrl ? `${number(st.neg_ctrl.hits_y + st.neg_ctrl.hits_o)}` : number(st.neg_ctrl_k ?? 0),
          st.foreign?.slope_per_10y != null ? fmtSlope(st.foreign.slope_per_10y) : "–",
          (st.confounds ?? []).join(", ") || "clean",
        ]),
      }), { id: "ageing-strata-table", hint: `${number(ag.paired_strata?.length ?? 0)} eligible for trend · ${number(ag.upper_bound_only_strata?.length ?? 0)} upper-bound only` }) : null),
  );

  return finish("Ageing verdict", root, "ageing");
}

const kpiBox = (lbl, val, sub) => h("div", { class: "age-kpi" }, h("span", { class: "k-lbl" }, lbl), h("b", { class: "k-val num" }, val), h("small", { class: "k-sub" }, sub));

function ageingStrataChart(ag) {
  const paired = ag.paired_strata ?? [];
  const ubOnly = ag.upper_bound_only_strata ?? [];
  return chart("ageing-strata", "Same-study age slopes", {
    hint: paired.length ? "Requires ≥10 aged samples spanning ≥25 yr within one study, tissue, modality, prep, and sequencer." : "Waiting for ≥10 aged samples spanning ≥25 yr within one study.",
    draw: host => {
      host.replaceChildren();
      if (!paired.length) {
        host.append(h("p", { class: "muted small" }, ubOnly.length
          ? `${plural(ubOnly.length, "study group")} processed so far — narrow-age studies still count toward the power curve in Chapter 4.`
          : "Waiting for processed aged samples. Narrow-age studies still count toward the power curve in Chapter 4."));
        return;
      }
      const w = widthOf(host), rowH = 38, left = Math.min(260, Math.round(w * 0.34)), right = 96, topPad = 24, botPad = 34;
      const plotW = Math.max(120, w - left - right), hh = topPad + paired.length * rowH + botPad;
      const vals = paired.flatMap(st => [st.foreign?.slope_per_10y ?? 0, ...(st.foreign?.ci95 ?? [])]);
      const maxAbs = Math.max(0.05, ...vals.map(Math.abs)) * 1.15;
      const xOf = v => left + ((clamp(v, -maxAbs, maxAbs) + maxAbs) / (2 * maxAbs)) * plotW;
      const svg = s("svg", { class: "chart", width: w, height: hh, viewBox: `0 0 ${w} ${hh}`, role: "img", "aria-label": "Change in foreign insertions per cell per 10 years of age with 95% confidence intervals" });
      svg.append(s("line", { class: "grid", x1: xOf(0), x2: xOf(0), y1: topPad - 6, y2: topPad + paired.length * rowH, "stroke-dasharray": "4 3" }));
      paired.forEach((st, i) => {
        const y = topPad + i * rowH + rowH / 2, f = st.foreign ?? {}, sl = f.slope_per_10y ?? 0, ci = f.ci95;
        const g = s("g");
        g.append(s("text", { x: left - 10, y: y + 4, "text-anchor": "end", class: "fb-label" }, short(st.study_label || st.study, 32)));
        if (ci) g.append(s("line", { x1: xOf(ci[0]), x2: xOf(ci[1]), y1: y, y2: y, stroke: "var(--t1)", "stroke-width": 2.2 }));
        g.append(s("circle", { cx: xOf(sl), cy: y, r: 5, fill: sl > 0 && f.p < 0.05 ? "var(--bad)" : "var(--ok)", stroke: "var(--bg)", "stroke-width": 1.2 }));
        g.append(s("text", { x: left + plotW + 10, y: y + 4, class: "num fb-val" }, `${fmtSlope(sl)}${st.confounds?.length ? " *" : ""}`));
        tipOn(g, [st.study_label, `n=${st.n_samples} (${st.n_donors} donors) · age-70 cells=${fixed(st.n_eff_70, 1)}`, `Trend / 10 yr: ${fmtSlope(sl)} (p=${fmtRate(f.p)})`, ci ? `95% CI: [${fmtSlope(ci[0])}, ${fmtSlope(ci[1])}]` : "", st.confounds?.length ? `Confound: ${st.confounds.join(", ")}` : ""].filter(Boolean));
        svg.append(g);
      });
      svg.append(s("text", { x: left + plotW / 2, y: hh - 8, "text-anchor": "middle", class: "age-ax" }, "Change in foreign insertions / cell per +10 years of age (95% CI)"));
      host.append(svg);
    },
    table: () => ({
      head: ["Study & tissue", "Samples", "Young rate", "Old rate", "Trend / 10 yr", "p-value", "Confounds"],
      rows: paired.map(st => [st.study_label, number(st.n_samples), fmtRate(st.foreign?.young_rate), fmtRate(st.foreign?.old_rate), fmtSlope(st.foreign?.slope_per_10y), fmtRate(st.foreign?.p), (st.confounds ?? []).join(", ") || "none"]),
    }),
  });
}

function ageingPowerChart(ag, state, survCaveat) {
  const pc = ag.power_curve ?? {}, pts = pc.points ?? [], field = state.plethal === "50" ? "ub95_70_lethal_50" : "ub95_70_lethal_adj";
  return chart("ageing-power", "Power & falsification curve", {
    hint: survCaveat ? tipOn(h("span", { class: "tipq", tabindex: "0" }, "About dividing vs. senescent cells & cell-death allowance"), survCaveat) : "95% upper limit against age-70 cell-genomes inspected.",
    actions: h("div", { class: "choice", role: "group", "aria-label": "Cell-death allowance" },
      h("span", { class: "label" }, "Cell-death allowance"),
      [["15", "15% lethal (default)", "Assumes 15% of foreign insertions kill the cell before sampling (inflates upper limit by ×1.18)."],
        ["50", "50% lethal (strict)", "Stress test assuming half of foreign insertions kill the cell before sampling (inflates upper limit by ×2.0)."]]
        .map(([k, lbl, tip]) => tipOn(h("a", { class: "chip", href: ageingHref({ ...state, plethal: k }), "aria-current": state.plethal === k ? "true" : undefined }, lbl), tip))),
    draw: host => {
      host.replaceChildren();
      if (!pts.length) { host.append(h("p", { class: "muted small" }, "No power curve points.")); return; }
      const w = widthOf(host), hh = 264, mL = 68, mR = 24, mT = 20, mB = 42, pW = Math.max(120, w - mL - mR), pH = hh - mT - mB;
      const xMin = Math.log10(1), xMax = Math.log10(Math.max(2000, pc.target?.n_eff_70 ?? 600));
      const yMin = Math.log10(0.001), yMax = Math.log10(5);
      const sx = ne => mL + ((clamp(Math.log10(Math.max(1, ne)), xMin, xMax) - xMin) / (xMax - xMin)) * pW;
      const sy = v => mT + pH - ((clamp(Math.log10(Math.max(0.001, v)), yMin, yMax) - yMin) / (yMax - yMin)) * pH;
      const svg = s("svg", { class: "chart", width: w, height: hh, viewBox: `0 0 ${w} ${hh}`, role: "img", "aria-label": "Power curve of maximum insertions per cell vs age-70 cell-genomes inspected" });
      for (const yv of [0.001, 0.01, 0.1, 0.2, 1, 5]) {
        const yy = sy(yv);
        svg.append(s("line", { class: "grid", x1: mL, x2: mL + pW, y1: yy, y2: yy }));
        svg.append(s("text", { x: mL - 8, y: yy + 4, "text-anchor": "end", class: "num age-ax" }, String(yv)));
      }
      for (const xv of [1, 10, 100, 600, 2000]) {
        const xx = sx(xv);
        svg.append(s("text", { x: xx, y: mT + pH + 16, "text-anchor": "middle", class: "num age-ax" }, number(xv)));
      }
      for (const [val, lbl, col] of [[0.2, "0.20 · human LINE-1 reference", "var(--ink-3)"], [pc.thresh_driver ?? 0.1, "0.10 · major driver bar", "var(--warn)"], [pc.thresh_minor ?? 0.01, "0.01 · minor co-factor bar", "var(--ok)"]]) {
        const yy = sy(val);
        svg.append(s("line", { x1: mL, x2: mL + pW, y1: yy, y2: yy, stroke: col, "stroke-dasharray": "6 4", "stroke-width": 1.4 }),
          s("text", { x: mL + pW - 4, y: yy - 4, "text-anchor": "end", class: "halo", style: { fill: col } }, lbl));
      }
      const linePts = pts.map(p => `${sx(p.n_eff_70).toFixed(1)},${sy(p[field] ?? p.ub95_70).toFixed(1)}`).join(" ");
      svg.append(s("polyline", { points: linePts, fill: "none", stroke: "var(--t1)", "stroke-width": 2.4 }));
      if (pc.current?.n_eff_70 > 0 && pc.current?.[field] != null) {
        const cx = sx(pc.current.n_eff_70), cy = sy(pc.current[field]);
        svg.append(tipOn(s("circle", { cx, cy, r: 6, fill: "var(--donor)", stroke: "var(--bg)", "stroke-width": 2 }), [`Current: ${fixed(pc.current.n_eff_70, 1)} age-70 cells`, `Max rate (${state.plethal}% lethal): ≤ ${fmtRate(pc.current[field])}/cell`]));
      }
      if (pc.target?.n_eff_70 > 0 && pc.target?.[field] != null) {
        svg.append(tipOn(s("circle", { cx: sx(pc.target.n_eff_70), cy: sy(pc.target[field]), r: 5, fill: "var(--bg)", stroke: "var(--ok)", "stroke-width": 2 }), [`Phase target: ${number(pc.target.n_eff_70)} age-70 cells`, `Expected max rate (0 hits): ≤ ${fmtRate(pc.target[field])}/cell`]));
      }
      svg.append(s("text", { x: 16, y: mT + pH / 2, "text-anchor": "middle", class: "age-ax", transform: `rotate(-90 16 ${mT + pH / 2})` }, "Max insertions / cell"));
      svg.append(s("text", { x: mL + pW / 2, y: hh - 8, "text-anchor": "middle", class: "age-ax" }, "Age-70 equivalent diploid cell-genomes inspected (log scale)"));
      host.append(svg);
      const mods = (pc.by_modality ?? []).filter(m => m.samples > 0 || m.n_eff_70 > 0);
      host.append(h("div", { class: "legend small" },
        h("span", null, h("i", { class: "m-dot", style: { background: "var(--donor)" } }), "Current"),
        h("span", null, h("i", { class: "m-dot", style: { background: "var(--bg)", border: "2px solid var(--ok)" } }), `Phase target (${number(pc.target?.n_eff_70 ?? 600)})`),
        ...mods.map(m => h("span", null, `${MOD_LABEL[m.mod] ?? m.mod}: ${fixed(m.n_eff_70, 1)} age-70 cells (${m.share_pct}%)`))));
    },
    table: () => ({
      head: ["Age-70 cells", "95% limit (no death adj.)", "95% limit (15% lethal)", "95% limit (50% lethal)"],
      rows: pts.map(p => [number(p.n_eff_70), fmtRate(p.ub95_70), fmtRate(p.ub95_70_lethal_adj), fmtRate(p.ub95_70_lethal_50)]),
    }),
  });
}

function ageingLocusChart(ag) {
  const ls = ag.locus_selection ?? {};
  return chart("ageing-locus", "Harmless vs. essential DNA compartments", {
    hint: "Excludes 26 blood-clone cancer genes (DNMT3A, TET2, ASXL1, etc.).",
    draw: host => {
      host.replaceChildren();
      const ch = ls.ch_drivers_excluded?.count ?? 0;
      if (!ls.powered) {
        const need = ls.min_hits_required ?? 30, have = ls.n_hits ?? 0;
        const pct = clamp(have / Math.max(1, need) * 100, 0, 100);
        host.append(
          h("p", { class: "small" }, `${number(have)} / ${number(need)} Confirmed or Probable non-viral foreign calls needed before comparing compartments.${ch ? ` ${plural(ch, "blood-clone cancer gene hit")} excluded.` : ""}`),
          h("div", { class: "ds-prog-track", role: "progressbar", "aria-valuenow": String(have), "aria-valuemax": String(need) }, h("i", { style: { width: `${pct.toFixed(1)}%` } })),
          h("div", { class: "age-comp-list" }, AGE_COMPARTMENTS.map(lbl => h("span", { class: "dtag muted" }, lbl))));
        return;
      }
      const bins = ls.bins ?? [];
      host.append(tableFrom({
        head: ["DNA compartment", "Observed", "Expected", "Foreign ratio", "Human TE ratio"],
        rows: bins.map(b => [b.label, number(b.obs), fixed(b.exp, 1), b.rr_foreign != null ? fixed(b.rr_foreign, 2) : "–", b.rr_endog_te != null ? fixed(b.rr_endog_te, 2) : "–"]),
      }));
    },
    table: () => ({
      head: ["DNA compartment", "Observed", "Expected", "Foreign ratio", "Human TE ratio"],
      rows: (ls.bins ?? []).map(b => [b.label, number(b.obs), fixed(b.exp, 1), b.rr_foreign != null ? fixed(b.rr_foreign, 2) : "–", b.rr_endog_te != null ? fixed(b.rr_endog_te, 2) : "–"]),
    }),
  });
}

function ageingMatrixChart(ag, state) {
  const mm = ag.mechanism_matrix ?? {};
  const rows = mm.rows ?? [], cols = mm.cols ?? [];
  const mat = mm[state.mview] ?? mm.all ?? [];
  return chart("ageing-matrix", "Mechanism × donor category", {
    hint: "Click any count to open those calls in Overview.",
    actions: h("div", { class: "choice", role: "group", "aria-label": "Age split" },
      [["all", "All ages"], ["young", "Younger (< median)"], ["old", "Older (≥ median)"]].map(([k, lbl]) => h("a", { class: "chip", href: ageingHref({ ...state, mview: k }), "aria-current": state.mview === k ? "true" : undefined }, lbl))),
    draw: host => {
      host.replaceChildren();
      if (!rows.length || !cols.length) { host.append(h("p", { class: "muted small" }, "No matrix data yet.")); return; }
      const maxV = Math.max(1, ...mat.flatMap(r => r));
      host.append(h("div", { class: "tablewrap" }, h("table", { class: "heatmap", "aria-label": "Mechanism by donor category matrix" },
        h("thead", null, h("tr", null, h("th", { scope: "col", class: "hm-row" }, "Mechanism"), cols.map(c => h("th", { scope: "col", class: "hm-col" }, h("span", null, kindName(c)))))),
        h("tbody", null, rows.map((rk, ri) => h("tr", null,
          tipOn(h("th", { scope: "row", class: "hm-row" }, MECH_LABELS[rk] ?? rk), MECH_TIPS[rk] || ""),
          cols.map((ck, ci) => {
            const val = mat[ri]?.[ci] ?? 0;
            if (!val) return h("td", { class: "hm-td" }, h("span", { class: "hm-empty" }));
            const p = Math.round(clamp(0.24 + 0.76 * Math.log1p(val) / Math.log1p(maxV), 0.24, 1) * 100);
            return h("td", { class: "hm-td" }, h("a", { class: "hm-cell", href: listHref({ kind: ck, tier: "all" }), style: { "--hm-bg": `color-mix(in srgb, var(--t1) ${p}%, var(--tint))`, "--hm-fg": p >= 62 ? "#fff" : "var(--ink)" } }, number(val)));
          })))))));
    },
    table: () => ({
      head: ["Mechanism", ...cols.map(c => kindName(c))],
      rows: rows.map((rk, ri) => [MECH_LABELS[rk] ?? rk, ...cols.map((_, ci) => number(mat[ri]?.[ci] ?? 0))]),
    }),
  });
}
