// 41-ageing: conclusive LGT-and-human-ageing verdict page (#/ageing, alias #/verdict).
// All filters live strictly in the URL hash query (?mod=..., ?plethal=15|50, ?mview=all|young|old). Zero localStorage.

const AGE_VERDICT_BADGE = {
  gathering_power: ["Gathering power", "info"],
  supported: ["Supported", "bad"],
  ruled_out_driver: ["Driver ruled out", "ok"],
  ruled_out_minor: ["Ruled out", "ok"],
};
const MECH_LABELS = {
  canonical_te: "Canonical TE / LTR",
  break_capture: "DSB / break capture",
  chimera_artifact: "Chimera / artifact",
  human_paralog: "Human paralog / TE",
  unresolved: "Unresolved",
};
const AGE_MODS = [["all", "All"], ["clonal", "Clonal"], ["hifi", "HiFi"], ["ont", "ONT"], ["bulk", "Bulk"]];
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

function viewAgeing(route) {
  const ag = ageingData();
  const root = h("div", { class: "stack" });
  const mod = AGE_MODS.some(([k]) => k === route.query.get("mod")) ? route.query.get("mod") : "all";
  const plethal = route.query.get("plethal") === "50" ? "50" : "15";
  const mview = ["all", "young", "old"].includes(route.query.get("mview")) ? route.query.get("mview") : "all";
  const state = { mod, plethal, mview };

  if (!ag) {
    root.append(pageHead("Ageing verdict", "LGT and human ageing analysis"),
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

  root.append(pageHead("LGT & human ageing verdict", "Does foreign DNA transfer accelerate human ageing? Within-study slopes and exact Poisson bounds.",
    h("div", { class: "menus" },
      h("div", { class: "choice", role: "group", "aria-label": "Modality" },
        h("span", { class: "label" }, "Modality"),
        AGE_MODS.map(([k, lbl]) => h("a", { class: "chip", href: ageingHref({ ...state, mod: k }), "aria-current": mod === k ? "true" : undefined }, lbl))))));

  // Headline verdict card + 4 KPI cards
  const calText = cal.passed ? "Calibration passed" : "Waiting on calibration";
  const calTip = [
    `Germline MEI recall: ${cal.germline_mei_recall != null ? `${fixed(cal.germline_mei_recall * 100, 1)}%` : "pending"} (need ≥85%)`,
    `Viral positive controls: ${cal.viral_pos_ctrl_ok ? "detected" : "pending Wave 0"}`,
    cal.single_mol_neg_fp_per_sample != null ? `Long-read neg ctrl FP/sample: ${fmtRate(cal.single_mol_neg_fp_per_sample)}` : "",
    cal.human_te_age_slope_10y != null ? `Endogenous human TE slope: ${fmtSlope(cal.human_te_age_slope_10y)} / 10 yr (comparator only)` : "",
  ].filter(Boolean);
  const survTip = verdict.survivorship_caveat || "Dividing-cell clonal bounds vs unexpanded primary-tissue long-read bounds.";

  const card = h("section", { class: `verdict-card v-${verdict.status || "gathering_power"}`, "aria-label": "Headline ageing verdict" },
    h("div", { class: "vc-top" },
      h("span", { class: `vc-pill ${vCls}` }, vLabel),
      tipOn(h("span", { class: `dtag ${cal.passed ? "ok" : "warn"}`, tabindex: "0" }, calText), calTip),
      tipOn(h("span", { class: "dtag info", tabindex: "0" }, "3-regime survivorship"), survTip),
      kpis.bound_method === "feldman_cousins_bg" ? h("span", { class: "dtag muted" }, "Background-adjusted UB") : h("span", { class: "dtag muted" }, "Exact Garwood UB")),
    h("h2", { class: "vc-head" }, verdict.headline || vLabel),
    h("p", { class: "vc-sub" }, verdict.summary || ""),
    h("div", { class: "vc-kpis" },
      kpiBox("Age-70 cell-genomes", `${fixed(kpis.n_eff_70 ?? 0, 1)} / ${number(kpis.n_eff_70_target ?? 600)}`, `Clonal ${fixed(kpis.n_eff_70_clonal ?? 0, 1)} · Direct LR ${fixed(kpis.n_eff_70_direct_lr ?? 0, 1)}`),
      kpiBox(`95% upper bound (${plethal}% lethal)`, ubShown != null ? `${fmtRate(ubShown)} / cell` : "pending", `${number(kpis.foreign_k ?? 0)} foreign hits · ${number(kpis.n_samples_aged ?? 0)} aged samples`),
      kpiBox("Within-study slope", kpis.slope_per_10y != null ? `${fmtSlope(kpis.slope_per_10y)} / 10 yr` : "pending", `${number(kpis.n_studies_paired ?? 0)} paired strata${kpis.slope_p != null ? ` · p = ${fmtRate(kpis.slope_p)}` : ""}`),
      kpiBox("Controls", `${cal.viral_pos_ctrl_ok ? "Viral ✓" : "Viral …"} · ${number(kpis.neg_ctrl_k ?? 0)} neg`, `MEI recall: ${cal.germline_mei_recall != null ? `${fixed(cal.germline_mei_recall * 100, 1)}%` : "pending"}`)));
  root.append(card);

  // 4 core visualisations
  root.append(ageingStrataChart(ag), ageingPowerChart(ag, state), ageingLocusChart(ag), ageingMatrixChart(ag, state));

  // Collapsible study table
  const allStrata = [
    ...(ag.paired_strata ?? []).map(st => ({ ...st, kind: "Paired" })),
    ...(ag.upper_bound_only_strata ?? []).map(st => ({ ...st, kind: "Upper-bound only" })),
  ];
  if (allStrata.length) {
    root.append(fold(`Study & stratum breakdown (${number(allStrata.length)})`, () => tableFrom({
      head: ["Stratum", "Role", "Modality", "Samples", "Donors", "Age-70 n_eff", "Foreign", "Neg ctrl", "Slope / 10 yr", "Notes"],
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
    }), { id: "ageing-strata-table", hint: `${number(ag.paired_strata?.length ?? 0)} paired · ${number(ag.upper_bound_only_strata?.length ?? 0)} UB-only` }));
  }

  return finish("Ageing verdict", root, "ageing");
}

const kpiBox = (lbl, val, sub) => h("div", { class: "age-kpi" }, h("span", { class: "k-lbl" }, lbl), h("b", { class: "k-val num" }, val), h("small", { class: "k-sub" }, sub));

function ageingStrataChart(ag) {
  const paired = ag.paired_strata ?? [];
  const ubOnly = ag.upper_bound_only_strata ?? [];
  return chart("ageing-strata", "Within-study age trend", {
    hint: paired.length ? "Each row stays strictly inside one study, tissue, modality, prep, sequencer, and disease arm." : "No study yet meets the ≥10 samples, ≥25 yr span gate.",
    draw: host => {
      host.replaceChildren();
      if (!paired.length) {
        host.append(h("p", { class: "muted small" }, ubOnly.length
          ? `${plural(ubOnly.length, "stratum", "strata")} processed so far contribute to the Poisson upper bound only (need ≥10 aged samples spanning ≥25 yr within one study).`
          : "Waiting for processed aged samples."));
        return;
      }
      const w = widthOf(host), rowH = 38, left = Math.min(260, Math.round(w * 0.34)), right = 96, topPad = 24, botPad = 32;
      const plotW = Math.max(120, w - left - right), hh = topPad + paired.length * rowH + botPad;
      const vals = paired.flatMap(st => [st.foreign?.slope_per_10y ?? 0, ...(st.foreign?.ci95 ?? [])]);
      const maxAbs = Math.max(0.05, ...vals.map(Math.abs)) * 1.15;
      const xOf = v => left + ((clamp(v, -maxAbs, maxAbs) + maxAbs) / (2 * maxAbs)) * plotW;
      const svg = s("svg", { class: "chart", width: w, height: hh, viewBox: `0 0 ${w} ${hh}`, role: "img", "aria-label": "Within-study foreign insertion slope per 10 years with 95% confidence intervals" });
      svg.append(s("line", { class: "grid", x1: xOf(0), x2: xOf(0), y1: topPad - 6, y2: topPad + paired.length * rowH, "stroke-dasharray": "4 3" }));
      paired.forEach((st, i) => {
        const y = topPad + i * rowH + rowH / 2, f = st.foreign ?? {}, sl = f.slope_per_10y ?? 0, ci = f.ci95;
        const g = s("g");
        g.append(s("text", { x: left - 10, y: y + 4, "text-anchor": "end", class: "fb-label" }, short(st.study_label || st.study, 32)));
        if (ci) g.append(s("line", { x1: xOf(ci[0]), x2: xOf(ci[1]), y1: y, y2: y, stroke: "var(--t1)", "stroke-width": 2.2 }));
        g.append(s("circle", { cx: xOf(sl), cy: y, r: 5, fill: sl > 0 && f.p < 0.05 ? "var(--bad)" : "var(--ok)", stroke: "var(--bg)", "stroke-width": 1.2 }));
        g.append(s("text", { x: left + plotW + 10, y: y + 4, class: "num fb-val" }, `${fmtSlope(sl)}${st.confounds?.length ? " *" : ""}`));
        tipOn(g, [st.study_label, `n=${st.n_samples} (${st.n_donors} donors) · n_eff_70=${fixed(st.n_eff_70, 1)}`, `Slope/10y: ${fmtSlope(sl)} (p=${fmtRate(f.p)})`, ci ? `95% CI: [${fmtSlope(ci[0])}, ${fmtSlope(ci[1])}]` : "", st.confounds?.length ? `Confound: ${st.confounds.join(", ")}` : ""].filter(Boolean));
        svg.append(g);
      });
      svg.append(s("text", { x: left + plotW / 2, y: hh - 6, "text-anchor": "middle", class: "age-ax" }, "Foreign insertions / cell per +10 yr (donor-clustered 95% CI)"));
      host.append(svg);
    },
    table: () => ({
      head: ["Stratum", "Samples", "Young rate", "Old rate", "Slope / 10 yr", "p-value", "Confounds"],
      rows: paired.map(st => [st.study_label, number(st.n_samples), fmtRate(st.foreign?.young_rate), fmtRate(st.foreign?.old_rate), fmtSlope(st.foreign?.slope_per_10y), fmtRate(st.foreign?.p), (st.confounds ?? []).join(", ") || "none"]),
    }),
  });
}

function ageingPowerChart(ag, state) {
  const pc = ag.power_curve ?? {}, pts = pc.points ?? [], field = state.plethal === "50" ? "ub95_70_lethal_50" : "ub95_70_lethal_adj";
  return chart("ageing-power", "Power & falsification curve", {
    hint: "95% upper bound on foreign insertions per cell by age 70 against age-70 equivalent cell-genomes inspected.",
    actions: h("div", { class: "choice", role: "group", "aria-label": "Lethality assumption" },
      h("span", { class: "label" }, "Lethal loss"),
      [["15", "15% (default)"], ["50", "50% (strict)"]].map(([k, lbl]) => h("a", { class: "chip", href: ageingHref({ ...state, plethal: k }), "aria-current": state.plethal === k ? "true" : undefined }, lbl))),
    draw: host => {
      host.replaceChildren();
      if (!pts.length) { host.append(h("p", { class: "muted small" }, "No power curve points.")); return; }
      const w = widthOf(host), hh = 260, mL = 62, mR = 24, mT = 20, mB = 42, pW = Math.max(120, w - mL - mR), pH = hh - mT - mB;
      const xMin = Math.log10(1), xMax = Math.log10(Math.max(2000, pc.target?.n_eff_70 ?? 600));
      const yMin = Math.log10(0.001), yMax = Math.log10(5);
      const sx = ne => mL + ((clamp(Math.log10(Math.max(1, ne)), xMin, xMax) - xMin) / (xMax - xMin)) * pW;
      const sy = v => mT + pH - ((clamp(Math.log10(Math.max(0.001, v)), yMin, yMax) - yMin) / (yMax - yMin)) * pH;
      const svg = s("svg", { class: "chart", width: w, height: hh, viewBox: `0 0 ${w} ${hh}`, role: "img", "aria-label": "Power curve of 95% upper bound vs age-70 cell-genomes" });
      for (const yv of [0.001, 0.01, 0.1, 0.2, 1, 5]) {
        const yy = sy(yv);
        svg.append(s("line", { class: "grid", x1: mL, x2: mL + pW, y1: yy, y2: yy }));
        svg.append(s("text", { x: mL - 8, y: yy + 4, "text-anchor": "end", class: "num age-ax" }, String(yv)));
      }
      for (const xv of [1, 10, 100, 600, 2000]) {
        const xx = sx(xv);
        svg.append(s("text", { x: xx, y: mT + pH + 16, "text-anchor": "middle", class: "num age-ax" }, number(xv)));
      }
      // Threshold bands
      for (const [val, lbl, col] of [[pc.thresh_driver ?? 0.1, "0.10 driver bar", "var(--warn)"], [pc.thresh_minor ?? 0.01, "0.01 minor bar", "var(--ok)"], [0.2, "human L1 (~0.2)", "var(--ink-3)"]]) {
        const yy = sy(val);
        svg.append(s("line", { x1: mL, x2: mL + pW, y1: yy, y2: yy, stroke: col, "stroke-dasharray": "6 4", "stroke-width": 1.4 }),
          s("text", { x: mL + pW - 4, y: yy - 4, "text-anchor": "end", class: "halo", style: { fill: col } }, lbl));
      }
      const linePts = pts.map(p => `${sx(p.n_eff_70).toFixed(1)},${sy(p[field] ?? p.ub95_70).toFixed(1)}`).join(" ");
      svg.append(s("polyline", { points: linePts, fill: "none", stroke: "var(--t1)", "stroke-width": 2.4 }));
      if (pc.current?.n_eff_70 > 0 && pc.current?.[field] != null) {
        const cx = sx(pc.current.n_eff_70), cy = sy(pc.current[field]);
        svg.append(tipOn(s("circle", { cx, cy, r: 6, fill: "var(--donor)", stroke: "var(--bg)", "stroke-width": 2 }), [`Current: ${fixed(pc.current.n_eff_70, 1)} n_eff_70`, `95% UB (${state.plethal}% lethal): ${fmtRate(pc.current[field])}/cell`]));
      }
      if (pc.target?.n_eff_70 > 0 && pc.target?.[field] != null) {
        svg.append(tipOn(s("circle", { cx: sx(pc.target.n_eff_70), cy: sy(pc.target[field]), r: 5, fill: "var(--bg)", stroke: "var(--ok)", "stroke-width": 2 }), [`Phase target: ${number(pc.target.n_eff_70)} n_eff_70`, `Expected 95% UB (0 hits): ${fmtRate(pc.target[field])}/cell`]));
      }
      svg.append(s("text", { x: mL + pW / 2, y: hh - 8, "text-anchor": "middle", class: "age-ax" }, "Age-70 equivalent diploid cell-genomes (n_eff_70, log scale)"));
      host.append(svg);
      const mods = (pc.by_modality ?? []).filter(m => m.samples > 0 || m.n_eff_70 > 0);
      if (mods.length) host.append(h("div", { class: "legend small" }, mods.map(m => h("span", null, `${MOD_LABEL[m.mod] ?? m.mod}: ${fixed(m.n_eff_70, 1)} n_eff_70 (${m.share_pct}%)`))));
    },
    table: () => ({
      head: ["n_eff_70", "95% UB (raw)", "95% UB (15% lethal)", "95% UB (50% lethal)"],
      rows: pts.map(p => [number(p.n_eff_70), fmtRate(p.ub95_70), fmtRate(p.ub95_70_lethal_adj), fmtRate(p.ub95_70_lethal_50)]),
    }),
  });
}

function ageingLocusChart(ag) {
  const ls = ag.locus_selection ?? {};
  return chart("ageing-locus", "Harmless vs essential locus placement", {
    hint: ls.adjustment || "Excludes clonal-hematopoiesis cancer driver genes.",
    draw: host => {
      host.replaceChildren();
      const ch = ls.ch_drivers_excluded?.count ?? 0;
      if (!ls.powered) {
        const pct = clamp((ls.n_hits ?? 0) / Math.max(1, ls.min_hits_required ?? 30) * 100, 0, 100);
        host.append(
          h("p", { class: "small" }, `Underpowered (${number(ls.n_hits ?? 0)} / ${number(ls.min_hits_required ?? 30)} verified somatic foreign hits needed before computing enrichment odds ratios).${ch ? ` ${plural(ch, "CH driver hit")} excluded.` : ""}`),
          h("div", { class: "ds-prog-track", role: "progressbar", "aria-valuenow": String(ls.n_hits ?? 0), "aria-valuemax": String(ls.min_hits_required ?? 30) }, h("i", { style: { width: `${pct.toFixed(1)}%` } })));
        return;
      }
      const bins = ls.bins ?? [];
      host.append(tableFrom({
        head: ["Compartment", "Observed", "Expected", "Foreign RR", "Endog TE RR"],
        rows: bins.map(b => [b.label, number(b.obs), fixed(b.exp, 1), b.rr_foreign != null ? fixed(b.rr_foreign, 2) : "–", b.rr_endog_te != null ? fixed(b.rr_endog_te, 2) : "–"]),
      }));
    },
    table: () => ({
      head: ["Compartment", "Observed", "Expected", "Foreign RR", "Endog TE RR"],
      rows: (ls.bins ?? []).map(b => [b.label, number(b.obs), fixed(b.exp, 1), b.rr_foreign != null ? fixed(b.rr_foreign, 2) : "–", b.rr_endog_te != null ? fixed(b.rr_endog_te, 2) : "–"]),
    }),
  });
}

function ageingMatrixChart(ag, state) {
  const mm = ag.mechanism_matrix ?? {};
  const rows = mm.rows ?? [], cols = mm.cols ?? [];
  const mat = mm[state.mview] ?? mm.all ?? [];
  return chart("ageing-matrix", "Mechanism × donor category", {
    hint: "Click any non-zero cell to inspect matching insertions.",
    actions: h("div", { class: "choice", role: "group", "aria-label": "Age split" },
      [["all", "All"], ["young", "Young (<median)"], ["old", "Old (≥median)"]].map(([k, lbl]) => h("a", { class: "chip", href: ageingHref({ ...state, mview: k }), "aria-current": state.mview === k ? "true" : undefined }, lbl))),
    draw: host => {
      host.replaceChildren();
      if (!rows.length || !cols.length) { host.append(h("p", { class: "muted small" }, "No matrix data yet.")); return; }
      const maxV = Math.max(1, ...mat.flatMap(r => r));
      host.append(h("div", { class: "tablewrap" }, h("table", { class: "heatmap", "aria-label": "Mechanism by donor category matrix" },
        h("thead", null, h("tr", null, h("th", { scope: "col", class: "hm-row" }, "Mechanism"), cols.map(c => h("th", { scope: "col", class: "hm-col" }, h("span", null, kindName(c)))))),
        h("tbody", null, rows.map((rk, ri) => h("tr", null,
          h("th", { scope: "row", class: "hm-row" }, MECH_LABELS[rk] ?? rk),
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
