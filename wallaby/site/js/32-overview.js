// 32-overview: overview tabs (Genes×Donors, Groups×Donors, Chromosomes, Hotspots).

const overviewState = { tab: "", collapsed: false, geneLimit: 20, donorLimit: 0, donorMode: "auto", groupBy: "", ageMetric: "count", expanded: new Set() };
const availW = host => Math.max(300, Math.floor((typeof host?.clientWidth === "number" && host.clientWidth > 0 ? host.clientWidth : 0) || Math.max(0, (typeof $("view")?.clientWidth === "number" ? $("view").clientWidth : 0) - 28) || 600));
const fitDonorCols = (host, rowW = 250) => clamp(Math.floor((availW(host) - rowW) / 35), 10, 48);
const fitGeneRows = () => clamp(Math.floor(((typeof window?.innerHeight === "number" && window.innerHeight > 0 ? window.innerHeight : 900) - 420) / 30), 6, 12);
function donorColOpts(autoCols, total, cur) {
  if (total <= autoCols) return [];
  const vals = [50, 80, 120].filter(n => n > autoCols && n < total);
  if (cur > autoCols && cur < total && !vals.includes(cur)) vals.push(cur);
  vals.sort((a, b) => a - b);
  const out = [[0, `Fit (${autoCols})`], ...vals.map(n => [n, `Top ${n}`])];
  if (total <= 120) out.push([total, `All ${number(total)}`]);
  return out.length > 1 ? out : [];
}
function effDonorLimit(autoCols, total, cur) {
  if (!cur || cur <= autoCols) return { limit: autoCols, sel: 0 };
  if (cur >= total) return { limit: total, sel: total <= 120 ? total : 0 };
  return { limit: cur, sel: cur };
}
const rpmShade = rate => clamp(0.15 + 0.85 * (Math.log10(Math.max(rate, 1e-9)) - Math.log10(0.2)) / (Math.log10(2e5) - Math.log10(0.2)), 0.15, 1);
const RPM_TIP = [
  "How much donor DNA is in the sample (matching reads per million, adjusted for depth).",
  "Orange with no outline: free virus, bacteria, or reagent — not inserted in human DNA.",
  "Outlined with a number: putative insertions in human DNA. Almost no donor DNA beside one is a false-positive red flag.",
];
const KIND_FILL = { virus: "var(--k-virus)", bacterial_te: "var(--k-bact)", transposon: "var(--k-bact)", shared_te: "var(--k-shared)", vector: "var(--k-vec)", control: "var(--k-ctrl)", donor: "var(--edge)" };

function wireCrosshair(table) {
  if (!table || typeof table.addEventListener !== "function" || typeof table.querySelectorAll !== "function") return;
  let activeRow = null, activeCol = null, activeColNodes = [];
  const clear = () => {
    if (activeRow) { activeRow.classList.remove("hl"); activeRow = null; }
    for (const node of activeColNodes) node.classList.remove("hl");
    activeColNodes = [];
    activeCol = null;
  };
  table.addEventListener("pointerover", event => {
    const cell = event.target?.closest?.("td[data-col], th[data-col]");
    if (!cell || !table.contains(cell)) { clear(); return; }
    const tr = cell.closest("tr"), col = cell.getAttribute("data-col");
    if (tr !== activeRow) {
      if (activeRow) activeRow.classList.remove("hl");
      activeRow = tr?.closest("tbody") ? tr : null;
      if (activeRow) activeRow.classList.add("hl");
    }
    if (col !== activeCol) {
      for (const node of activeColNodes) node.classList.remove("hl");
      activeCol = col;
      activeColNodes = col != null ? [...table.querySelectorAll(`th[data-col="${col}"], td[data-col="${col}"]`)] : [];
      for (const node of activeColNodes) node.classList.add("hl");
    }
  });
  table.addEventListener("pointerleave", clear);
}

function subtabs(label, items) {
  return h("nav", { class: "subtabs", "aria-label": label },
    items.map(([text, href, current]) => h("a", { href, "aria-current": current ? "page" : undefined }, text)));
}

function shortStudyDesc(sample) {
  const raw = String(sample?.description ?? "").trim();
  if (!raw) return "";
  const head = raw.split("|")[0].trim();
  return short(head, 48);
}

// Group samples by study metadata (or singletons <=24, else one row).
function studyGroups(samples = SAMPLES) {
  const hasStudy = samples.some(sample => sample.study);
  if (!hasStudy) {
    if (samples.length <= 24) return samples.map(sample => ({ key: sample.name, label: sample.name, sub: shortStudyDesc(sample), samples: [sample], single: true }));
    return [{ key: "__all__", label: "All samples", sub: plural(samples.length, "sample"), samples: [...samples], single: false }];
  }
  const groups = new Map();
  for (const sample of samples) {
    const key = sample.study || "__none__";
    let group = groups.get(key);
    if (!group) {
      group = { key, label: sample.study || "Other samples", sub: shortStudyDesc(sample), samples: [], single: false };
      groups.set(key, group);
    } else if (!group.sub) group.sub = shortStudyDesc(sample);
    group.samples.push(sample);
  }
  return [...groups.values()].map(group => ({ ...group, single: group.samples.length === 1 }));
}

function activeDonors(rows, { includeReads = false, limit = overviewState.donorLimit, filter = null } = {}) {
  const counts = new Map();
  for (const transfer of rows) counts.set(transfer.v.donor, (counts.get(transfer.v.donor) ?? 0) + 1);
  const pool = CONTIGS.filter(contig => counts.has(contig.name) || (includeReads && READS.has(contig.name)));
  const bioFirst = kindBioFirst(filter?.kind);
  const bioRank = contig => (bioFirst ? (isBioKind(contig.kind) ? 0 : 1) : 0);
  const ordered = pool.sort((a, b) => (bioRank(a) - bioRank(b))
    || (counts.get(b.name) ?? 0) - (counts.get(a.name) ?? 0)
    || donorReads(b.name).samples - donorReads(a.name).samples
    || donorReads(b.name).peak - donorReads(a.name).peak
    || a.index - b.index);
  return { shown: limit > 0 ? ordered.slice(0, limit) : ordered, total: ordered.length, counts };
}

function overviewTabs(rows) {
  const tabs = [];
  if (SAMPLES.length > 1 || MULTI) tabs.push(["cohort", SAMPLES.length > 1 ? "Groups × Donors" : "Donor depth"]);
  if (MULTI) tabs.push(["families", "By family"]);
  if (HAS_AGES) tabs.push(["age", "Age Analysis"]);
  if (ANNOTATED || MULTI) tabs.push(["heatmap", ANNOTATED ? (MULTI ? "Genes × Donors" : "Genes") : "Donors"]);
  tabs.push(["signal", "Signal & Cautions"]);
  tabs.push(["scatter", "Evidence Map"]);
  tabs.push(["chroms", "Chromosomes"]);
  tabs.push(["hotspots", SAMPLES.length > 1 ? "Recurrence & Hotspots" : "Top sites"]);
  return tabs;
}

function pickOverviewTab(tabs, rows) {
  if (tabs.some(([key]) => key === overviewState.tab)) return overviewState.tab;
  if (SAMPLES.length > 1 && MULTI && tabs.some(([key]) => key === "cohort")) return "cohort";
  if (ANNOTATED && MULTI && rows.length && tabs.some(([key]) => key === "heatmap")) return "heatmap";
  return tabs[0]?.[0] ?? "chroms";
}

function overviewBlock(filter) {
  if (!TRANSFERS.length) return null;
  const f = tidy(filter), rows = select(f), tabs = overviewTabs(rows);
  const active = pickOverviewTab(tabs, rows);
  overviewState.tab = active;
  const host = h("div", { class: "overview-body" });
  const section = h("section", { class: "block overview", id: "overview", "aria-label": "Summary charts" });

  const redraw = () => {
    const toggle = h("button", { class: "btn quiet small", type: "button", "data-key": "overview-toggle", onclick: () => { overviewState.collapsed = !overviewState.collapsed; redraw(); } }, overviewState.collapsed ? "Show charts" : "Hide");
    const switcher = overviewState.collapsed ? null : seg("Summary chart", tabs, overviewState.tab, key => { overviewState.tab = key; redraw(); });
    const head = h("header", { class: "overview-head" }, h("h2", null, "Charts"), switcher, h("div", { class: "actions" }, toggle));
    if (overviewState.collapsed) {
      section.replaceChildren(head);
      return;
    }
    host.replaceChildren();
    if (!rows.length && overviewState.tab !== "cohort" && overviewState.tab !== "age") {
      host.append(h("p", { class: "muted overview-empty" }, "No insertions match."));
    } else if (overviewState.tab === "heatmap") {
      drawGeneDonorHeatmap(host, f, rows, redraw, { preview: true });
    } else if (overviewState.tab === "families") {
      drawOverviewFamilies(host, f, rows);
    } else if (overviewState.tab === "age") {
      drawOverviewAge(host, f, rows, redraw);
    } else if (overviewState.tab === "cohort") {
      drawCohortDonorMatrix(host, f, rows, redraw);
    } else if (overviewState.tab === "signal") {
      drawOverviewSignal(host, f, rows);
    } else if (overviewState.tab === "scatter") {
      drawOverviewScatter(host, f, rows);
    } else if (overviewState.tab === "chroms") {
      drawOverviewChromosomes(host, f, rows);
    } else {
      drawOverviewHotspots(host, f, rows);
    }
    section.replaceChildren(head, host);
  };
  redraw();
  registerDraw(() => {
    if (overviewState.collapsed) return;
    const t = overviewState.tab;
    if (t === "chroms" || t === "families" || t === "age" || t === "signal" || t === "scatter"
      || (t === "cohort" && ((overviewState.groupBy === "sample" && SAMPLES.length > 48) || (!overviewState.donorLimit && fitDonorCols(host, 250) !== host._cols)))
      || (t === "heatmap" && (fitDonorCols(host, 220) !== host._cols || fitGeneRows() !== host._rows))) redraw();
  }, section);
  return section;
}

// ---------- Tab 1: Genes × Donors heatmap ----------

function geneHeatFill(n, bestTier, maxCount) {
  const p = Math.round(clamp(0.24 + 0.76 * Math.log1p(n) / Math.log1p(Math.max(1, maxCount)), 0.24, 1) * 100);
  const lf = (bestTier === 1 && p >= 60) || (bestTier === 2 && p >= 78) ? "#fff" : "#000";
  const df = (bestTier === 2 && p >= 83) || (bestTier === 3 && p >= 60) || (bestTier === 4 && p >= 46) ? "#000" : "#fff";
  return { bg: `color-mix(in srgb, ${tierFill(bestTier)} ${p}%, var(--tint))`, fg: `light-dark(${lf},${df})` };
}

function drawGeneDonorHeatmap(host, filter, rows, redraw, { preview = false, state = overviewState } = {}) {
  const autoCols = fitDonorCols(host, 220);
  const reqLimit = preview ? autoCols : (state.donorLimit > autoCols ? state.donorLimit : autoCols);
  const visRows = ANNOTATED ? (() => { const kept_ = rows.filter(t => t.v.genes.length > 0 || t.v.where === "intergenic"); return kept_.length ? kept_ : rows; })() : rows;
  const geneHits = new Map();
  for (const t of visRows) if (t.v.genes.length) geneHits.set(t.v.donor, (geneHits.get(t.v.donor) ?? 0) + 1);
  const distinctActive = unique(visRows.map(t => t.v.donor)).length;
  const colMode = state.donorMode === "auto" ? (distinctActive > autoCols ? "family" : "donor") : state.donorMode;
  const bioFirst = kindBioFirst(filter?.kind);
  const cols = (() => {
    if (colMode === "family" && MULTI) {
      const buckets = new Map();
      for (const transfer of visRows) {
        const fam = donorFamily(transfer.v.donor), ck = CONTIG.get(transfer.v.donor)?.kind ?? "donor";
        let cur = buckets.get(fam);
        if (!cur) { cur = { key: fam, label: fam, isFamily: true, kind: ck, n: 0, gn: 0, members: new Set() }; buckets.set(fam, cur); }
        cur.n++;
        if (transfer.v.genes.length) cur.gn++;
        cur.members.add(transfer.v.donor);
      }
      const list = [...buckets.values()].sort((a, b) =>
        ((b.gn > 0) - (a.gn > 0))
        || (bioFirst ? (isBioKind(a.kind) ? 0 : 1) - (isBioKind(b.kind) ? 0 : 1) : 0)
        || (b.gn - a.gn)
        || (b.n - a.n)
        || a.label.localeCompare(b.label));
      return { shown: list.slice(0, reqLimit), total: list.length, isFamily: true };
    }
    const { shown: allDonors, total: donorTotal } = activeDonors(visRows, { includeReads: false, limit: 0, filter });
    const ordered = allDonors.sort((a, b) => {
      const ga = geneHits.get(a.name) ?? 0, gb = geneHits.get(b.name) ?? 0;
      return ((gb > 0) - (ga > 0)) || (gb - ga);
    });
    return { shown: ordered.slice(0, reqLimit).map(c => ({ key: c.name, label: donorShortLabel(c.name, 14), isFamily: false, contig: c })), total: donorTotal, isFamily: false };
  })();
  const { sel: selLim } = effDonorLimit(autoCols, cols.total, state.donorLimit);
  const dOpts = preview ? [] : donorColOpts(autoCols, cols.total, state.donorLimit);
  if (!cols.shown.length) {
    host.append(h("p", { class: "muted overview-empty" }, "No donors match."));
    return;
  }
  const colKeyOf = transfer => (cols.isFamily ? donorFamily(transfer.v.donor) : transfer.v.donor);
  const colFilterOf = (baseFilter, col) => (col.isFamily ? { ...baseFilter, family: col.key } : { ...baseFilter, donor: MULTI ? [col.key] : [] });

  const allGenes = ANNOTATED ? [...selectGenes(filter)].sort((a, b) => b.samples - a.samples || b.rows.length - a.rows.length || a.best - b.best || a.gene.localeCompare(b.gene)) : [];
  const limit = preview ? fitGeneRows() : (state.geneLimit > 0 ? state.geneLimit : allGenes.length);
  host._cols = autoCols;
  host._rows = limit;
  const shownGenes = allGenes.slice(0, limit);
  const restGenes = allGenes.slice(shownGenes.length);
  const intergenicCount = ANNOTATED && (!filter.where || filter.where.split(",").includes("intergenic")) ? count({ ...filter, where: "intergenic" }) : 0;

  // Build lookup: gene -> colKey -> { count, bestTier }
  const matrix = new Map();
  let maxCell = 1;
  for (const row of shownGenes) {
    const cellMap = new Map();
    for (const transfer of row.rows) {
      const ck = colKeyOf(transfer);
      const cur = cellMap.get(ck) ?? { n: 0, best: 9 };
      cur.n++;
      cur.best = Math.min(cur.best, transfer.v.tier || 9);
      cellMap.set(ck, cur);
      if (cur.n > maxCell) maxCell = cur.n;
    }
    matrix.set(row.gene, cellMap);
  }

  const controls = h("div", { class: "overview-tools" },
    MULTI ? seg("Columns", [["donor", "By donor"], ["family", "By family"]], colMode, value => { state.donorMode = value; redraw(); }) : null,
    !preview && dOpts.length ? choose(cols.isFamily ? "Families shown" : "Donors shown", dOpts.map(([v, t]) => [String(v), t]), String(selLim), value => { state.donorLimit = Number(value); redraw(); }) : null,
    !preview && allGenes.length > 15 ? choose("Genes shown", [[15, "Top 15"], [25, "Top 25"], [40, "Top 40"], [0, `All ${number(allGenes.length)}`]].map(([v, t]) => [String(v), t]), String(state.geneLimit), value => { state.geneLimit = Number(value); redraw(); }) : null,
    h("span", { class: "muted small" }, cols.total > cols.shown.length ? `${number(cols.shown.length)} of ${number(cols.total)} ${cols.isFamily ? "families" : "donors"}` : plural(cols.shown.length, cols.isFamily ? "family" : "donor", cols.isFamily ? "families" : "donors"), ANNOTATED ? ` · ${shownGenes.length < allGenes.length ? `${number(shownGenes.length)} of ${plural(allGenes.length, "gene")}` : plural(allGenes.length, "gene")}` : ""),
    preview && ANNOTATED ? h("a", { class: "small", href: address("genes", askOf(filter)) }, "All genes & options →") : null,
    GRADED ? levelLegend() : null);

  const headerCells = cols.shown.map((col, ci) => {
    const cellFilter = colFilterOf(filter, col);
    const n = count(cellFilter);
    const link = h("a", { href: listHref(cellFilter), "data-count": n, "data-list": "insertions" },
      h("span", { class: "hm-rot" }, short(col.label, 16)), h("small", { class: "hm-tot" }, number(n)));
    tipOn(link, () => (col.isFamily ? familyHoverLines(col.label, "", [...col.members], [plural(n, "insertion")]) : [...donorHoverLines(col.contig.name), `${plural(n, "insertion")}`]));
    return h("th", { scope: "col", class: "hm-col", "data-col": ci }, link);
  });

  const bodyRows = [];
  for (const row of shownGenes) {
    const cellMap = matrix.get(row.gene);
    bodyRows.push(h("tr", null,
      h("th", { scope: "row", class: "hm-row" },
        h("span", { class: "hm-r" },
          tipOn(h("a", { class: "main", href: geneHref(row.gene, askOf(filter)) }, short(row.gene, 20)), () => geneHoverLines(row.gene)),
          " ",
          h("small", { class: "hm-pill" }, plural(row.samples, "sample")))),
      cols.shown.map((col, ci) => {
        const cell = cellMap.get(col.key);
        if (!cell) return h("td", { class: "hm-td", "data-col": ci }, h("span", { class: "hm-empty", "aria-hidden": "true" }));
        const cellFilter = colFilterOf({ ...filter, gene: row.gene }, col);
        const n = count(cellFilter);
        const bt = cell.best % 9, fill = geneHeatFill(n, bt, maxCell);
        const link = h("a", {
          class: "hm-cell",
          href: listHref(cellFilter),
          "data-count": n,
          "data-list": "insertions",
          style: { "--hm-bg": fill.bg, "--hm-fg": fill.fg },
          "aria-label": `${row.gene} with ${col.label}: ${plural(n, "insertion")}, best ${tierWord(bt)}`,
        }, number(n));
        tipOn(link, () => [`${row.gene} × ${col.isFamily ? donorCommonName(col.label) : donorCommonName(col.contig.name)}`, `${plural(n, "insertion")}, best ${tierWord(bt)}`]);
        return h("td", { class: "hm-td", "data-col": ci }, link);
      })));
  }

  if (restGenes.length) {
    const restSet = new Set(restGenes.map(each => each.gene));
    const perCol = new Map();
    for (const transfer of rows) {
      if (transfer.v.genes.some(gene => restSet.has(gene))) {
        const ck = colKeyOf(transfer);
        perCol.set(ck, (perCol.get(ck) ?? 0) + 1);
      }
    }
    bodyRows.push(h("tr", { class: "hm-rollup" },
      h("th", { scope: "row", class: "hm-row" },
        h("span", { class: "hm-r" },
          preview && ANNOTATED ? h("a", { class: "muted", href: address("genes", askOf(filter)) }, `${number(restGenes.length)} more genes →`) : h("span", { class: "muted" }, `${number(restGenes.length)} more genes`),
          " ",
          h("small", { class: "hm-pill" }, "other"))),
      cols.shown.map((col, ci) => {
        const n = perCol.get(col.key) ?? 0;
        return h("td", { class: "hm-td", "data-col": ci }, n ? h("span", { class: "hm-muted-n", title: `${plural(n, "insertion")} in the other ${number(restGenes.length)} genes` }, number(n)) : h("span", { class: "hm-empty", "aria-hidden": "true" }));
      })));
  }

  if (intergenicCount) {
    const interFilter = { ...filter, where: "intergenic" };
    bodyRows.push(h("tr", { class: "hm-inter" },
      h("th", { scope: "row", class: "hm-row" },
        h("span", { class: "hm-r" },
          tipOn(h("a", { class: "main", href: listHref(interFilter), "data-count": intergenicCount, "data-list": "insertions" }, "Between genes"), "Intergenic insertions outside annotated genes"),
          " ",
          h("small", { class: "hm-pill" }, `${number(intergenicCount)} total`))),
      cols.shown.map((col, ci) => {
        const cellFilter = colFilterOf(interFilter, col);
        const n = count(cellFilter);
        if (!n) return h("td", { class: "hm-td", "data-col": ci }, h("span", { class: "hm-empty", "aria-hidden": "true" }));
        const cellBest = least(select(cellFilter).map(transfer => transfer.v.tier || 9)) % 9;
        const fill = geneHeatFill(n, cellBest, Math.max(maxCell, n));
        const link = h("a", {
          class: "hm-cell",
          href: listHref(cellFilter),
          "data-count": n,
          "data-list": "insertions",
          style: { "--hm-bg": fill.bg, "--hm-fg": fill.fg },
          "aria-label": `Between genes with ${col.label}: ${plural(n, "insertion")}`,
        }, number(n));
        tipOn(link, () => [`Between genes × ${col.isFamily ? donorCommonName(col.label) : donorCommonName(col.contig.name)}`, `${plural(n, "insertion")}, best ${tierWord(cellBest)}`]);
        return h("td", { class: "hm-td", "data-col": ci }, link);
      })));
  }

  if (!ANNOTATED) {
    bodyRows.push(h("tr", null,
      h("th", { scope: "row", class: "hm-row" }, h("span", null, "All insertions")),
      cols.shown.map((col, ci) => {
        const cellFilter = colFilterOf(filter, col);
        const n = count(cellFilter);
        const fill = geneHeatFill(n, 2, Math.max(1, rows.length));
        const link = h("a", { class: "hm-cell", href: listHref(cellFilter), "data-count": n, "data-list": "insertions", style: { "--hm-bg": fill.bg, "--hm-fg": fill.fg } }, number(n));
        return h("td", { class: "hm-td", "data-col": ci }, link);
      })));
  }

  const table = h("table", { class: "heatmap", "aria-label": cols.isFamily ? "Genes by donor families heatmap" : "Genes by donors heatmap" },
    h("thead", null, h("tr", null, h("th", { scope: "col", class: "hm-row" }, ANNOTATED ? "Gene" : "Scope"), headerCells)),
    h("tbody", null, bodyRows));
  wireCrosshair(table);
  host.append(controls, h("div", { class: "tablewrap heatmap-wrap" }, table));
}

function drawFamilyBars(barHost, filter, items, libCounts, explicitW = 0) {
  barHost.replaceChildren();
  if (!items.length) return;
  const width = explicitW > 0 ? Math.max(300, Math.floor(explicitW)) : widthOf(barHost), narrow = width < 520;
  const maxLbl = top(items.map(each => short(each.family, narrow ? 16 : 24).length));
  const left = clamp(Math.round(maxLbl * 7.2 + 16), 84, narrow ? 136 : 186);
  const fmtVal = r => `${number(r.n)} (${r.samples.size} ${r.samples.size === 1 ? "sample" : "samples"})`;
  const right = Math.max(narrow ? 88 : 118, Math.ceil(top(items.map(r => fmtVal(r).length)) * 6.8 + 18)), barH = 14, rowH = 21, topPad = 4;
  const plotW = Math.max(60, width - left - right), vw = Math.max(width, left + plotW + right);
  const height = topPad + items.length * rowH + 4;
  const maxN = Math.max(1, top(items.map(each => each.n)));
  const svg = s("svg", { class: "chart family-bars", width: vw, height, viewBox: `0 0 ${vw} ${height}`, role: "group", "aria-label": `Top ${plural(items.length, "donor family", "donor families")} by putative insertions` });
  items.forEach((row, at) => {
    const y = topPad + at * rowH;
    const famFilter = { ...filter, kind: row.kind, family: row.family };
    const totalInLib = libCounts.get(`${row.kind}\0${row.family}`) ?? row.donors.size;
    const topGenes = [...row.genes.entries()].sort((a, b) => b[1] - a[1]).slice(0, 3).map(([g]) => g);
    const barW = Math.max(3, row.n / maxN * plotW);
    const link = s("a", { href: listHref(famFilter) },
      s("rect", { x: 0, y: y - 2, width: vw, height: rowH - 2, rx: 4, fill: "transparent" }),
      s("text", { x: left - 10, y: y + 11, "text-anchor": "end", class: "fb-label" }, short(row.family, narrow ? 16 : 24)),
      s("rect", { x: left, y: y + 1, width: plotW, height: barH, rx: 4, fill: "var(--tint)" }),
      s("rect", { x: left, y: y + 1, width: barW, height: barH, rx: 4, fill: KIND_FILL[row.kind] ?? "var(--edge)" }),
      s("text", { x: left + plotW + 10, y: y + 11, class: "num fb-val" }, `${number(row.n)} (${row.samples.size} ${row.samples.size === 1 ? "sample" : "samples"})`));
    tipOn(link, () => familyHoverLines(row.family, row.kind, [...row.donors], [
      `${plural(row.n, "insertion")} across ${plural(row.samples.size, "sample")} (${plural(row.studies.size, "study", "studies")})`,
      `${number(row.donors.size)} of ${number(totalInLib)} library donors hit · best ${tierWord(row.best % 9)}`,
      topGenes.length ? `Top genes: ${topGenes.join(", ")}` : "",
    ]));
    svg.append(link);
  });
  const kindsShown = unique(items.map(each => each.kind));
  barHost.append(svg, h("div", { class: "legend fb-legend" }, kindsShown.map(kind => h("span", null, kindDot(kind), kindName(kind)))));
}

function drawOverviewFamilies(host, filter, rows) {
  const libCounts = new Map();
  for (const c of CONTIGS) {
    const key = `${c.kind}\0${donorFamily(c.name)}`;
    libCounts.set(key, (libCounts.get(key) ?? 0) + 1);
  }
  const byFam = new Map();
  for (const transfer of rows) {
    const kind = CONTIG.get(transfer.v.donor)?.kind ?? "donor";
    const family = donorFamily(transfer.v.donor);
    const key = `${kind}\0${family}`;
    let cur = byFam.get(key);
    if (!cur) { cur = { kind, family, donors: new Set(), samples: new Set(), studies: new Set(), genes: new Map(), n: 0, best: 9 }; byFam.set(key, cur); }
    cur.n++;
    cur.donors.add(transfer.v.donor);
    for (const sName of transfer.v.samples) {
      cur.samples.add(sName);
      cur.studies.add(BY_SAMPLE.get(sName)?.study || sName);
    }
    for (const g of transfer.v.genes) cur.genes.set(g, (cur.genes.get(g) ?? 0) + 1);
    cur.best = Math.min(cur.best, transfer.v.tier || 9);
  }
  const bioFirst = kindBioFirst(filter?.kind);
  const ordered = [...byFam.values()].sort((a, b) => (bioFirst ? (isBioKind(a.kind) ? 0 : 1) - (isBioKind(b.kind) ? 0 : 1) : 0)
    || b.n - a.n || b.samples.size - a.samples.size || a.best - b.best || a.family.localeCompare(b.family));
  if (!ordered.length) {
    host.append(h("p", { class: "muted overview-empty" }, "No families match."));
    return;
  }
  const shown = ordered.slice(0, 80);
  const totalW = availW(host), wide = totalW >= 960;
  const barW = wide ? clamp(Math.round(totalW * 0.40), 380, 560) : totalW;
  const barHost = h("div", { class: "fb-host" });
  drawFamilyBars(barHost, filter, ordered.slice(0, 12), libCounts, barW);
  const famTable = tableFrom({
      head: ["Family", "Kind", "Donors hit", "Samples", "Studies", "Insertions", "Best", ANNOTATED ? "Top genes" : ""].filter(Boolean),
      rows: shown.map(row => {
        const famFilter = { ...filter, kind: row.kind, family: row.family };
        const n = count(famFilter);
        const totalInLib = libCounts.get(`${row.kind}\0${row.family}`) ?? row.donors.size;
        const topGenes = [...row.genes.entries()].sort((a, b) => b[1] - a[1]).slice(0, 3).map(([g]) => g);
        return [
          tipOn(h("a", { class: "main", href: listHref(famFilter) }, row.family), () => familyHoverLines(row.family, row.kind, [...row.donors], [`${plural(row.n, "insertion")} · ${plural(row.samples.size, "sample")}`])),
          hTip(kindName(row.kind), () => KIND_TIPS[row.kind] || ""),
          `${number(row.donors.size)} / ${number(totalInLib)}`,
          row.samples.size,
          row.studies.size,
          h("a", { href: listHref(famFilter), "data-count": n, "data-list": "insertions" }, bold(number(n))),
          evidence(row.best % 9),
          ...(ANNOTATED ? [topGenes.length ? h("span", null, topGenes.flatMap((g, i) => [i ? ", " : "", tipOn(h("a", { href: geneHref(g, askOf(filter)) }, g), () => geneHoverLines(g))])) : "–"] : []),
        ];
      }),
    });
  host.append(
    h("p", { class: "muted small" }, shown.length < ordered.length ? `${number(shown.length)} of ${plural(ordered.length, "family", "families")}` : plural(ordered.length, "family", "families"), bioFirst ? [" · ", tipQ("bio first", "Biological donors sorted ahead of vectors and controls.")] : null),
    h("div", { class: "fb-layout", style: wide ? { gridTemplateColumns: `${barW}px minmax(0, 1fr)` } : null }, barHost, famTable));
}

function drawOverviewSignal(host, filter, rows) {
  const total = Math.max(1, rows.length);
  const full = widthOf(host), width = full >= 864 ? Math.max(280, Math.floor((full - 24) / 2)) : Math.max(280, full);

  // Panel 1: Repeat & biological context (clickable filter links where applicable)
  const ctx = { out: 0, inTe: 0, bioOther: 0, other: 0, vec: 0, ctrl: 0 };
  let bioOtherVirus = false, bioOtherNonVirus = false;
  for (const t of rows) {
    const kind = CONTIG.get(t.v.donor)?.kind;
    if (kind === "control") ctx.ctrl++;
    else if (kind === "vector") ctx.vec++;
    else if (isBioKind(kind)) {
      if (t.outside_known_human_te) ctx.out++;
      else if (t.human_repeat) ctx.inTe++;
      else { ctx.bioOther++; if (kind === "virus") bioOtherVirus = true; else bioOtherNonVirus = true; }
    } else ctx.other++;
  }
  const hasBio = KINDS.some(isBioKind);
  const bioOtherTarget = bioOtherVirus && !bioOtherNonVirus && KINDS.includes("virus") ? { ...filter, kind: "virus" } : hasBio ? { ...filter, kind: "bio" } : null;
  const ctxItems = [
    ["Bio — outside human TE", ctx.out, "ctx-out", hasBio ? { ...filter, kind: "bio" } : null, "filter to biological donors"],
    ["Bio — inside/near human TE", ctx.inTe, "ctx-in", hasBio ? { ...filter, kind: "bio" } : null, "filter to biological donors"],
    ["Bio — virus / other", ctx.bioOther, "ctx-bio", bioOtherTarget, bioOtherTarget?.kind === "virus" ? `filter to ${kindName("virus").toLowerCase()}` : "filter to biological donors"],
    ["Other / unclassified", ctx.other, "ctx-other", KINDS.includes("donor") ? { ...filter, kind: "donor" } : null, "filter to other sequences"],
    ["Lab vectors", ctx.vec, "ctx-vec", KINDS.includes("vector") ? { ...filter, kind: "vector" } : null, "filter to lab vectors"],
    ["Negative controls", ctx.ctrl, "ctx-ctrl", KINDS.includes("control") ? { ...filter, kind: "control" } : null, "filter to negative controls"],
  ].filter(([, n]) => n > 0);
  const leftPanel = h("div", { class: "stack-s signal-panel" },
    h("h3", null, "Repeat & biological context"),
    h("div", { class: "ctx-bar", role: "img", "aria-label": ctxItems.map(([lbl, n]) => `${lbl}: ${n}`).join(", ") },
      ctxItems.map(([lbl, n, cls, target, action]) => {
        const segEl = target
          ? h("a", { class: cls, href: listHref(target), style: { width: `${(n / total * 100).toFixed(1)}%` }, "aria-label": `${lbl} (${number(n)}) — ${action}` })
          : h("i", { class: cls, style: { width: `${(n / total * 100).toFixed(1)}%` } });
        return tipOn(segEl, [lbl, `${plural(n, "insertion")} (${percent(n / total)})${target ? ` — ${action}` : ""}`]);
      })),
    h("div", { class: "legend small" }, ctxItems.map(([lbl, n, cls, target, action]) => {
      const text = `${lbl} (${number(n)})`;
      if (!target) return h("span", null, h("i", { class: `sw ${cls}` }), text);
      return tipOn(h("a", { class: "reg-link", href: listHref(target) }, h("i", { class: `sw ${cls}` }), text), [lbl, `${plural(n, "insertion")} (${percent(n / total)}) — ${action}`]);
    })));

  // Panel 2: Top cautions clickable SVG bar chart
  const flagCounts = new Map();
  for (const t of rows) for (const code of t.v.flagCodes) flagCounts.set(code, (flagCounts.get(code) ?? 0) + 1);
  const topFlags = [...flagCounts.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0])).slice(0, 10);
  const helpMap = typeof CAUTION_HELP !== "undefined" ? new Map(CAUTION_HELP) : new Map();
  let rightBody;
  if (!topFlags.length) {
    rightBody = h("p", { class: "muted small" }, "No cautions.");
  } else {
    const lblCap = width < 380 ? 22 : 34;
    const maxLbl = top(topFlags.map(([code]) => short(upper(cautionWord(code)), lblCap).length));
    const cFmt = cnt => `${number(cnt)} (${percent(cnt / total)})`;
    const cLeft = clamp(Math.round(maxLbl * 6.8 + 16), 92, width < 380 ? 152 : 220), cRight = Math.max(98, Math.ceil(top(topFlags.map(([, cnt]) => cFmt(cnt).length)) * 7.2 + 18)), cRowH = 21, cBarH = 13, cPlotW = Math.max(60, width - cLeft - cRight), cW = Math.max(width, cLeft + cPlotW + cRight);
    const cSvg = s("svg", { class: "chart signal-cautions", width: cW, height: 8 + topFlags.length * cRowH, viewBox: `0 0 ${cW} ${8 + topFlags.length * cRowH}`, role: "group", "aria-label": "Top cautions across matching insertions" });
    topFlags.forEach(([code, cnt], i) => {
      const y = 4 + i * cRowH;
      const barW = Math.max(3, cnt / total * cPlotW);
      const label = upper(cautionWord(code));
      const link = s("a", { href: listHref({ ...filter, caution: code }) },
        s("rect", { x: 0, y: y - 2, width: cW, height: cRowH - 2, rx: 4, fill: "transparent" }),
        s("text", { x: cLeft - 10, y: y + 10.5, "text-anchor": "end", class: "fb-label" }, short(label, lblCap)),
        s("rect", { x: cLeft, y: y + 1, width: cPlotW, height: cBarH, rx: 4, fill: "var(--tint)" }),
        s("rect", { x: cLeft, y: y + 1, width: barW, height: cBarH, rx: 4, fill: "var(--warn)", "fill-opacity": 0.78 }),
        s("text", { x: cLeft + cPlotW + 10, y: y + 10.5, class: "num fb-val" }, `${number(cnt)} (${percent(cnt / total)})`));
      tipOn(link, () => [label, `${plural(cnt, "insertion")} (${percent(cnt / total)}) — click to filter`, helpMap.get(code) ? short(helpMap.get(code), 110) : ""].filter(Boolean));
      cSvg.append(link);
    });
    rightBody = cSvg;
  }
  const rightPanel = h("div", { class: "stack-s signal-panel" },
    h("h3", null, "Top cautions"),
    rightBody);
  host.append(h("div", { class: "two signal-grid" }, leftPanel, rightPanel));
}

function drawOverviewScatter(host, filter, rows) {
  const plotted = rows.slice(0, 400);
  if (!plotted.length) {
    host.append(h("p", { class: "muted overview-empty" }, "No insertions match."));
    return;
  }
  const width = widthOf(host), height = 260, left = 56, right = 18, topPad = 14, bottom = 40;
  const plotW = Math.max(80, width - left - right), plotH = height - topPad - bottom;
  const xRaw = t => Math.max(1, t.v.fragments || t.v.crossing || 1);
  const yRaw = t => (finite(t.log10_e) ? clamp(-t.log10_e, 0, 300) : 0);
  const maxX = Math.max(10, top(plotted.map(xRaw)));
  const maxY = Math.max(10, top(plotted.map(yRaw)));
  const xMinL = 0, xMaxL = Math.log10(maxX) * 1.06;
  const yMaxL = Math.log1p(maxY) * 1.08;
  const xPos = v => left + (Math.log10(Math.max(1, v)) - xMinL) / Math.max(1e-6, xMaxL - xMinL) * plotW;
  const yPos = v => topPad + plotH - Math.log1p(Math.max(0, v)) / Math.max(1e-6, yMaxL) * plotH;

  const svg = s("svg", { class: "chart evidence-scatter", width, height, viewBox: `0 0 ${width} ${height}`, tabindex: "0", role: "group", "aria-label": `Evidence map of ${plural(plotted.length, "putative insertion")}: distinct fragments versus statistical significance. Arrow keys step through points, Enter opens one.` });

  // Grid & ticks
  const xTicks = [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000, 10000].filter(v => Math.log10(v) <= xMaxL);
  for (const tv of xTicks) {
    const px = xPos(tv);
    svg.append(s("line", { class: "grid", x1: px, x2: px, y1: topPad, y2: topPad + plotH }),
      s("text", { x: px, y: topPad + plotH + 16, "text-anchor": "middle", class: "num" }, tv >= 1000 ? `${tv / 1000}k` : String(tv)));
  }
  const yTicks = [0, 1, 2, 5, 10, 25, 50, 100, 200, 300].filter(v => Math.log1p(v) <= yMaxL);
  for (const tv of yTicks) {
    const py = yPos(tv);
    svg.append(s("line", { class: "grid", x1: left, x2: left + plotW, y1: py, y2: py }),
      s("text", { x: left - 8, y: py + 4, "text-anchor": "end", class: "num" }, String(tv)));
  }
  svg.append(s("line", { class: "axis", x1: left, x2: left + plotW, y1: topPad + plotH, y2: topPad + plotH }),
    s("line", { class: "axis", x1: left, x2: left, y1: topPad, y2: topPad + plotH }),
    s("text", { x: left + plotW / 2, y: height - 8, "text-anchor": "middle", class: "sc-axis-lbl" }, "Distinct fragments (log)"),
    s("text", { x: 14, y: topPad + plotH / 2, "text-anchor": "middle", transform: `rotate(-90 14 ${topPad + plotH / 2})`, class: "sc-axis-lbl" }, "Significance (−log₁₀ E)"));

  // Alpha threshold line
  const alphaY = -Math.log10(Math.max(1e-12, ALPHA));
  if (Math.log1p(alphaY) <= yMaxL) {
    const py = yPos(alphaY);
    svg.append(s("line", { class: "alpha-line", x1: left, x2: left + plotW, y1: py, y2: py }),
      s("text", { x: left + plotW - 4, y: py - 5, "text-anchor": "end", class: "halo alpha-lbl" }, `α = ${ALPHA}`));
  }

  // Draw weak/vector first so high-tier biological points sit on top
  const ordered = [...plotted].sort((a, b) => {
    const ba = isBioKind(CONTIG.get(a.v.donor)?.kind) ? 1 : 0;
    const bb = isBioKind(CONTIG.get(b.v.donor)?.kind) ? 1 : 0;
    return ba - bb || b.v.tier - a.v.tier || a.v.nsamples - b.v.nsamples;
  });
  const marks = [];
  for (const t of ordered) {
    const kind = CONTIG.get(t.v.donor)?.kind ?? "donor";
    const px = xPos(xRaw(t)), py = yPos(yRaw(t));
    const r = clamp(3.8 + Math.log2(Math.max(1, t.v.nsamples)) * 1.8, 3.8, 10.5);
    const accented = studyCountOf(t) >= 2 || Boolean(t.te_fingerprint?.termini_ok && !t.te_fingerprint?.vector_risk);
    if (accented) svg.append(s("circle", { class: "ev-ring", cx: px, cy: py, r: r + 2.5, fill: "none", stroke: "var(--ink)", "stroke-width": 1.2, opacity: 0.72 }));
    svg.append(s("circle", { class: "ev-pt", cx: px, cy: py, r, fill: KIND_FILL[kind] ?? "var(--edge)", "fill-opacity": 0.82, stroke: "var(--bg)", "stroke-width": 1.5 }));
    marks.push({ transfer: t, x: px, y: py, r });
  }

  const tipFor = t => {
    const studies = studyCountOf(t);
    const status = [
      t.is_control ? "Negative control" : "",
      t.human_repeat?.inside ? "Known human TE site" : t.outside_known_human_te ? "Outside known human TE" : "",
      t.te_fingerprint?.verdict === "canonical_te_insertion" ? "TSD + TIR matched" : t.te_fingerprint?.termini_ok && !t.te_fingerprint?.vector_risk ? "TIR/LTR end matched" : "",
      t.source === "assembled" ? "Ref-free assembled" : "",
      t.grade === "publication_proven" ? "Publication-grade Proven" : "",
      t.meth?.n_span ? `${t.meth.n_span} long read${t.meth.n_span === 1 ? "" : "s"}${t.meth.cgi_masked ? " · CGI-masked" : t.meth.ok === true ? " · 5mC ✓" : t.meth.ok === false ? " · 5mC ✕" : ""}` : "",
    ].filter(Boolean).join(" · ");
    return [
      `${donorCommonName(t.v.donor)} at ${t.v.locusText}`,
      `${tierInfo(t.v.tier).label} · ${plural(t.v.fragments, "fragment")} · ${plural(t.v.nsamples, "sample")}${studies > 1 ? ` (${plural(studies, "study", "studies")})` : ""}`,
      [t.chance ? tidyChance(t.chance) : "", t.v.genes.length ? t.v.genes[0] : ""].filter(Boolean).join(" · "),
      status,
    ].filter(Boolean);
  };
  let chosen = -1;
  const focus = svg.appendChild(s("circle", { class: "focusring", r: 9, hidden: "" }));
  const show = (index, event) => {
    chosen = index;
    if (index < 0) { focus.setAttribute("hidden", ""); svg.style.cursor = ""; hideTip(); return; }
    const mark = marks[index];
    focus.removeAttribute("hidden");
    focus.setAttribute("cx", mark.x);
    focus.setAttribute("cy", mark.y);
    focus.setAttribute("r", mark.r + 4.5);
    svg.style.cursor = "pointer";
    if (event) showTip(event.clientX, event.clientY, tipFor(mark.transfer));
    else { const box = svg.getBoundingClientRect(); showTip(box.left + mark.x, box.top + mark.y + 12, tipFor(mark.transfer)); }
  };
  const near = event => {
    const box = svg.getBoundingClientRect(), px = event.clientX - box.left, py = event.clientY - box.top;
    let best = -1, away = 18;
    marks.forEach((mark, at) => {
      const gap = Math.hypot(mark.x - px, mark.y - py) - mark.r * 0.4;
      if (gap < away || (gap === away && best >= 0 && mark.transfer.v.rank < marks[best].transfer.v.rank)) { away = gap; best = at; }
    });
    return best;
  };
  svg.addEventListener("pointermove", event => show(near(event), event));
  svg.addEventListener("pointerleave", () => show(-1));
  svg.addEventListener("click", event => { const at = near(event); if (at >= 0) goTo(insertionHref(marks[at].transfer)); });
  const navOrder = marks.map((_, at) => at).sort((a, b) => marks[a].x - marks[b].x || marks[a].transfer.v.rank - marks[b].transfer.v.rank);
  svg.addEventListener("keydown", event => {
    const step = { ArrowRight: 1, ArrowLeft: -1 }[event.key];
    if (step && navOrder.length) { const now = navOrder.indexOf(chosen); show(navOrder[clamp((now < 0 ? (step > 0 ? -1 : navOrder.length) : now) + step, 0, navOrder.length - 1)]); event.preventDefault(); }
    else if (event.key === "Enter" && chosen >= 0) goTo(insertionHref(marks[chosen].transfer));
    else if (event.key === "Escape") show(-1);
  });
  svg.addEventListener("focus", () => { if (chosen < 0 && navOrder.length) show(navOrder[0]); });
  svg.addEventListener("blur", () => show(-1));

  const kindsShown = unique(plotted.map(t => CONTIG.get(t.v.donor)?.kind ?? "donor"));
  host.append(svg,
    h("div", { class: "legend fb-legend" },
      kindsShown.map(kind => h("span", null, kindDot(kind), kindName(kind))),
      h("span", null, "size = samples"),
      h("span", null, h("i", { class: "sw ev-ring-sw" }), tipQ("ring = 2+ studies / TIR·LTR", "Outlined points appear in 2+ studies or match a TIR/LTR end."))),
    rows.length > plotted.length ? h("p", { class: "note small" }, tipQ(`Top ${number(plotted.length)} / ${number(rows.length)} shown`, "Filter above to inspect the remaining matching insertions.")) : null);
}

// ---------- Tab 2: Groups × Donors cohort matrix ----------

function cellStatsForSamples(samples, donorName, donorTransfers) {
  let maxRpm = 0, sumRpm = 0, readSamples = 0, readsTotal = 0, seqCount = 0;
  const sampleSet = new Set(samples.map(sample => sample.name));
  const dReads = READS.get(donorName);
  for (const sample of samples) {
    if (sample.sequenced != null && sample.sequenced > 0) seqCount++;
    const info = dReads?.get(sample.name);
    if (info) {
      readSamples++;
      readsTotal += info.reads ?? 0;
      sumRpm += info.per_million ?? 0;
      if ((info.per_million ?? 0) > maxRpm) maxRpm = info.per_million;
    }
  }
  const insertions = donorTransfers.filter(transfer => transfer.v.samples.some(name => sampleSet.has(name))).length;
  return { maxRpm, meanRpm: readSamples ? sumRpm / Math.max(readSamples, seqCount) : 0, readSamples, readsTotal, insertions };
}

const sampleGroupBuckets = (samples = SAMPLES) => SAMPLE_GROUPS.map(g => ({ key: `sg:${g.key}`, label: g.label, sub: g.role === "control" ? "positive control" : "cohort", samples: samples.filter(s => SAMPLE_GROUP.get(s.name) === g.key) })).filter(g => g.samples.length).map(g => ({ ...g, single: g.samples.length === 1 }));
const bucketBy = (samples, pfx, order, labels, fn) => order.map(k => ({ key: `${pfx}:${k}`, label: labels[k] ?? k, sub: "", samples: samples.filter(s => fn(s) === k) })).filter(g => g.samples.length).map(g => ({ ...g, single: g.samples.length === 1 }));
const modalityBuckets = (samples = SAMPLES) => bucketBy(samples, "mod", MOD_ORDER, MOD_LABEL, s => SAMPLE_MOD.get(s.name) ?? "bulk");
const contextBuckets = (samples = SAMPLES) => bucketBy(samples, "ctx", CTX_ORDER, CTX_LABEL, s => SAMPLE_CTX.get(s.name) ?? "other");

function drawCohortDonorMatrix(host, filter, rows, redraw) {
  const autoCols = fitDonorCols(host, 250);
  const reqLimit = overviewState.donorLimit > autoCols ? overviewState.donorLimit : autoCols;
  host._cols = autoCols;
  const { shown: donors, total: donorTotal } = activeDonors(rows, { includeReads: true, limit: reqLimit, filter });
  if (!donors.length) {
    host.append(h("p", { class: "muted overview-empty" }, "No donor reads or calls."));
    return;
  }
  const { sel: selLim } = effDonorLimit(autoCols, donorTotal, overviewState.donorLimit);
  const dOpts = donorColOpts(autoCols, donorTotal, overviewState.donorLimit);
  const transfersByDonor = groupedBy(rows, transfer => transfer.v.donor);
  const canStudy = SAMPLES.some(sample => sample.study) || SAMPLES.length > 24;
  const grpOpts = [...(HAS_SAMPLE_GROUPS ? [["group", "By group"]] : []), ...(HAS_MODALITIES ? [["modality", "By modality"]] : []), ...(HAS_CONTEXTS ? [["context", "By context"]] : []), ...(canStudy ? [["study", "By study"]] : []), ["sample", "By sample"]];
  if (!grpOpts.some(([k]) => k === overviewState.groupBy)) overviewState.groupBy = grpOpts[0][0];
  const groups = overviewState.groupBy === "group" ? sampleGroupBuckets(SAMPLES) : overviewState.groupBy === "modality" ? modalityBuckets(SAMPLES) : overviewState.groupBy === "context" ? contextBuckets(SAMPLES) : studyGroups(SAMPLES);
  const grouped = overviewState.groupBy !== "sample";

  const controls = h("div", { class: "overview-tools" },
    grpOpts.length > 1 ? seg("Group cohort rows", grpOpts, overviewState.groupBy, key => { overviewState.groupBy = key; redraw(); }) : null,
    dOpts.length ? choose("Donors shown", dOpts.map(([v, t]) => [String(v), t]), String(selLim), value => { overviewState.donorLimit = Number(value); redraw(); }) : null,
    h("span", { class: "muted small" },
      grouped ? `${plural(groups.length, "group")} · ${plural(SAMPLES.length, "sample")}` : plural(SAMPLES.length, "sample"),
      donorTotal > donors.length ? ` · top ${number(donors.length)} of ${number(donorTotal)} donors` : ` · ${plural(donors.length, "donor")}`),
    SCREEN && MULTI ? h("a", { class: "small", href: address("donors/samples") }, "All donors × samples →") : null);
  host.append(controls);

  if (!grouped && SAMPLES.length > 48) {
    drawCohortCanvas(host, filter, donors);
    return;
  }

  const head = h("tr", null,
    h("th", { scope: "col", class: "cm-row" }, ({ group: "Group / sample", modality: "Modality / sample", context: "Context / sample", study: "Study / sample" })[overviewState.groupBy] ?? "Sample"),
    donors.map((contig, ci) => {
      const link = h("a", { href: donorHref(contig.name) }, h("span", { class: "hm-rot" }, donorShortLabel(contig.name, 14)));
      tipOn(link, () => donorHoverLines(contig.name));
      return h("th", { scope: "col", class: "hm-col", "data-col": ci }, link);
    }));

  const bodyRows = [];
  const renderSampleRow = (sample, indented) => {
    const sLink = h("a", { class: indented ? "" : "main", href: sampleHref(sample.name) }, sample.name);
    const sDx = formatDepthX(sample);
    tipOn(sLink, () => sampleHoverLines(sample));
    bodyRows.push(h("tr", { class: indented ? "cm-child" : "" },
      h("th", { scope: "row", class: "cm-row" },
        h("span", { class: "hm-r" },
          sLink,
          sDx ? [" ", h("small", { class: "hm-pill" }, sDx)] : null)),
      donors.map((contig, ci) => {
        const info = READS.get(contig.name)?.get(sample.name);
        const inF = (!filter.sample || filter.sample === sample.name) && (!filter.donor.length || filter.donor.includes(contig.name));
        const cellFilter = { ...filter, sample: sample.name, donor: MULTI ? [contig.name] : [] };
        const n = inF ? count(cellFilter) : 0;
        if (!info && !n) return h("td", { class: "hm-td", "data-col": ci }, h("span", { class: "hm-empty", "aria-hidden": "true" }));
        const level = info ? rpmShade(info.per_million) : 0;
        const link = h("a", {
          class: `cm-cell${n ? " joined" : ""}`,
          href: n ? listHref(cellFilter) : donorHref(contig.name, { sample: sample.name }),
          ...(n ? { "data-count": n, "data-list": "insertions" } : {}),
          style: { "--level": level },
          "aria-label": `${sample.name} × ${contig.label}: ${info ? `${perMillion(info.per_million, info.reads)} RPM` : "no strong reads"}, ${n ? plural(n, "insertion") : "no insertion"}`,
        }, n ? h("b", null, number(n)) : "");
        tipOn(link, () => [
          `${donorCommonName(contig.name)} in ${sample.name}${sDx ? ` (${sDx})` : ""}`,
          sampleDonorFacts(sample) || "",
          info ? `${plural(info.reads, "read")} (${perMillion(info.per_million, info.reads)} per million)` : "only short matches",
          n ? `${plural(n, "insertion")} matching current filter` : "no insertion",
        ].filter(Boolean));
        return h("td", { class: "hm-td", "data-col": ci }, link);
      })));
  };

  if (grouped) {
    for (const group of groups) {
      if (group.single) {
        renderSampleRow(group.samples[0], false);
        continue;
      }
      const isOpen = overviewState.expanded.has(group.key);
      const toggleBtn = h("button", {
        type: "button",
        class: "cm-expand",
        "aria-expanded": String(isOpen),
        onclick: () => { if (isOpen) overviewState.expanded.delete(group.key); else overviewState.expanded.add(group.key); redraw(); },
      }, h("b", null, group.label), h("span", { class: "exp-ico", "aria-hidden": "true" }, isOpen ? "−" : "+"));
      const ages = unique(group.samples.map(s => s.donor_age).filter(Boolean));
      const sexes = unique(group.samples.map(s => s.donor_sex).filter(Boolean));
      const lines = unique(group.samples.map(s => s.cell_line).filter(Boolean));
      const mods = unique(group.samples.map(s => sampleModality(s)).filter(Boolean));
      const ctxs = unique(group.samples.map(s => sampleContext(s)).filter(Boolean));
      tipOn(toggleBtn, () => [
        group.label,
        group.samples[0]?.study_title ? short(group.samples[0].study_title, 90) : (group.sub || ""),
        `${plural(group.samples.length, "sample")}${mods.length ? ` · ${mods.join("/")}` : ""}${ctxs.length ? ` · ${ctxs.join("/")}` : ""}${lines.length ? ` · ${listOf(lines, 3)}` : ""}${sexes.length ? ` · ${sexes.join("/")}` : ""}${ages.length ? ` · Age ${listOf(ages, 4)}` : ""}`,
      ].filter(Boolean));
      bodyRows.push(h("tr", { class: "cm-group" },
        h("th", { scope: "row", class: "cm-row" },
          h("span", { class: "hm-r" },
            toggleBtn,
            " ",
            h("small", { class: "hm-pill" }, plural(group.samples.length, "sample")))),
        donors.map((contig, ci) => {
          const stats = cellStatsForSamples(group.samples, contig.name, transfersByDonor.get(contig.name) ?? []);
          if (!stats.readSamples && !stats.insertions) return h("td", { class: "hm-td", "data-col": ci }, h("span", { class: "hm-empty", "aria-hidden": "true" }));
          const cell = h("button", {
            type: "button",
            class: `cm-cell cm-btn${stats.insertions ? " joined" : ""}`,
            style: { "--level": stats.maxRpm ? rpmShade(stats.maxRpm) : 0 },
            "aria-label": `${group.label} × ${contig.label}: max ${perMillion(stats.maxRpm, stats.readsTotal)} RPM across ${stats.readSamples} samples, ${stats.insertions} insertions`,
            onclick: () => { if (isOpen) overviewState.expanded.delete(group.key); else overviewState.expanded.add(group.key); redraw(); },
          }, stats.insertions ? h("b", null, number(stats.insertions)) : "");
          tipOn(cell, () => [
            `${group.label} × ${donorCommonName(contig.name)}`,
            stats.readSamples ? `Reads in ${stats.readSamples} of ${group.samples.length} samples (max ${perMillion(stats.maxRpm, stats.readsTotal)} RPM, mean ${perMillion(stats.meanRpm, stats.readsTotal)})` : "no strong reads",
            stats.insertions ? `${plural(stats.insertions, "insertion")} — click to ${isOpen ? "collapse" : "expand"}` : `no insertion — click to ${isOpen ? "collapse" : "expand"}`,
          ]);
          return h("td", { class: "hm-td", "data-col": ci }, cell);
        })));
      if (isOpen) {
        const cap = 30;
        for (const sample of group.samples.slice(0, cap)) renderSampleRow(sample, true);
        if (group.samples.length > cap) {
          bodyRows.push(h("tr", { class: "cm-child cm-more" }, h("th", { scope: "row", class: "cm-row", colspan: donors.length + 1 },
            h("span", { class: "muted small" }, tipQ(`+${number(group.samples.length - cap)} more samples`, `Switch to “By sample” for all ${number(group.samples.length)} samples in ${group.label}.`)))));
        }
      }
    }
  } else {
    for (const sample of SAMPLES) renderSampleRow(sample, false);
  }

  const cohortTable = h("table", { class: "cohort-matrix", "aria-label": "Cohort groups by donors matrix" }, h("thead", null, head), h("tbody", null, bodyRows));
  wireCrosshair(cohortTable);
  host.append(
    h("div", { class: "tablewrap heatmap-wrap" }, cohortTable),
    h("div", { class: "legend" }, h("span", null, tipQ("Donor DNA in sample (reads / M):", RPM_TIP)), [0.2, 10, 1000, 100000].map(rate => h("span", null, h("i", { class: "cell", style: { "--level": rpmShade(rate) } }), rate < 1 ? "<1" : number(rate))), h("span", null, h("i", { class: "cell joined", style: { "--level": 0.4 } }), "outlined = inserted in human DNA")));
}

function drawCohortCanvas(host, filter, donors) {
  const wrap = h("div", { class: "matrixwrap" });
  const canvas = h("canvas", { class: "cohort-canvas", role: "img", "aria-label": `${plural(SAMPLES.length, "sample")} by ${plural(donors.length, "donor")} cohort canvas.` });
  wrap.append(canvas);
  host.append(wrap,
    h("div", { class: "legend" },
      h("span", null, tipQ("Donor DNA in sample (reads / M):", RPM_TIP)),
      [0.2, 10, 1000, 100000].map(rate => h("span", null, h("i", { class: "cell", style: { "--level": rpmShade(rate) } }), rate < 1 ? "<1" : number(rate))),
      h("span", null, h("i", { class: "cell joined", style: { "--level": 0.4 } }), tipQ("dot = inserted in human DNA", "Outlined dot marks a putative insertion into human DNA. Click any tile to open."))));

  const left = 132, top = 74, cellW = 28, cellH = 12, gap = 2, dpr = Math.max(1, Math.min(2, window.devicePixelRatio || 1));
  const maxR0 = Math.max(1, Math.floor((32767 / dpr - top - 12) / (cellH + gap))), maxC = Math.max(1, Math.floor((32767 / dpr - left - 12) / (cellW + gap)));
  const dCols = donors.slice(0, maxC), cssW = left + dCols.length * (cellW + gap) + 12;
  const maxR = Math.max(1, Math.min(maxR0, Math.floor(((Math.floor(268e6 / Math.max(1, Math.round(cssW * dpr))) - 1) / dpr - top - 12) / (cellH + gap))));
  const sRows = SAMPLES.slice(0, maxR);
  if (sRows.length < SAMPLES.length || dCols.length < donors.length) host.append(h("p", { class: "note" }, `Showing ${number(sRows.length)} of ${plural(SAMPLES.length, "sample")}${dCols.length < donors.length ? `, ${number(dCols.length)} of ${number(donors.length)} donors` : ""} (use By group or search).`));
  const cssH = top + sRows.length * (cellH + gap) + 12;
  canvas.width = Math.round(cssW * dpr);
  canvas.height = Math.round(cssH * dpr);
  canvas.style.width = `${cssW}px`;
  canvas.style.height = `${cssH}px`;

  const ctx = canvas.getContext?.("2d");
  if (!ctx) { host.append(h("p", { class: "muted" }, "Canvas drawing is unavailable in this browser.")); return; }
  ctx.scale(dpr, dpr);

  const dark = !document.documentElement.classList.contains("printing") && (document.documentElement.dataset.theme === "dark" || (!document.documentElement.dataset.theme && matchMedia("(prefers-color-scheme: dark)").matches));
  const colText = css("--ink-2") || (dark ? "#b0b4bc" : "#50555e");
  const colInk = css("--ink") || (dark ? "#ecedf0" : "#17181c");
  const colEmpty = dark ? "#1b1c20" : "#f2f3f6";
  const donorRGB = dark ? [236, 116, 52] : [232, 112, 42];
  const baseRGB = dark ? [27, 28, 32] : [246, 247, 249];

  // Precompute insertion counts per sample × donor
  const insCounts = new Map();
  for (const transfer of select(filter)) {
    const donor = transfer.v.donor;
    for (const sName of transfer.v.samples) {
      const k = `${sName}\0${donor}`;
      insCounts.set(k, (insCounts.get(k) ?? 0) + 1);
    }
  }

  ctx.font = "11px system-ui, -apple-system, sans-serif";
  ctx.textBaseline = "middle";

  // Donor headers
  dCols.forEach((contig, c) => {
    const x = left + c * (cellW + gap) + cellW / 2;
    ctx.save();
    ctx.translate(x, top - 8);
    ctx.rotate(-Math.PI / 3);
    ctx.fillStyle = colText;
    ctx.textAlign = "left";
    ctx.fillText(donorShortLabel(contig.name, 14), 0, 0);
    ctx.restore();
  });

  // Rows
  sRows.forEach((sample, r) => {
    const y = top + r * (cellH + gap);
    ctx.fillStyle = colText;
    ctx.textAlign = "right";
    ctx.fillText(short(sample.name, 16), left - 8, y + cellH / 2);
    dCols.forEach((contig, c) => {
      const x = left + c * (cellW + gap);
      const info = READS.get(contig.name)?.get(sample.name);
      const n = insCounts.get(`${sample.name}\0${contig.name}`) ?? 0;
      if (!info && !n) {
        ctx.fillStyle = colEmpty;
        ctx.fillRect(x, y, cellW, cellH);
        return;
      }
      if (info) {
        const t = rpmShade(info.per_million);
        const rC = Math.round(baseRGB[0] + (donorRGB[0] - baseRGB[0]) * t);
        const gC = Math.round(baseRGB[1] + (donorRGB[1] - baseRGB[1]) * t);
        const bC = Math.round(baseRGB[2] + (donorRGB[2] - baseRGB[2]) * t);
        ctx.fillStyle = `rgb(${rC},${gC},${bC})`;
      } else {
        ctx.fillStyle = colEmpty;
      }
      ctx.fillRect(x, y, cellW, cellH);
      if (n) {
        ctx.strokeStyle = colInk;
        ctx.lineWidth = 1.4;
        ctx.strokeRect(x + 0.7, y + 0.7, cellW - 1.4, cellH - 1.4);
        ctx.fillStyle = colInk;
        ctx.beginPath();
        ctx.arc(x + cellW / 2, y + cellH / 2, 2.2, 0, Math.PI * 2);
        ctx.fill();
      }
    });
  });

  const locate = event => {
    const box = canvas.getBoundingClientRect();
    const px = event.clientX - box.left, py = event.clientY - box.top;
    const c = Math.floor((px - left) / (cellW + gap));
    const r = Math.floor((py - top) / (cellH + gap));
    if (r < 0 || r >= sRows.length || c < 0 || c >= dCols.length) return null;
    if (px - left - c * (cellW + gap) > cellW || py - top - r * (cellH + gap) > cellH) return null;
    return [r, c];
  };
  canvas.addEventListener("pointermove", event => {
    const hit = locate(event);
    if (!hit) { canvas.style.cursor = ""; hideTip(); return; }
    const [r, c] = hit, sample = sRows[r], contig = dCols[c];
    const info = READS.get(contig.name)?.get(sample.name);
    const n = insCounts.get(`${sample.name}\0${contig.name}`) ?? 0;
    canvas.style.cursor = info || n ? "pointer" : "";
    showTip(event.clientX, event.clientY, [
      `${donorCommonName(contig.name)} in ${sample.name}${sample.study ? ` (${sample.study})` : ""}`,
      sampleDonorFacts(sample) || "",
      info ? `${plural(info.reads, "read")} (${perMillion(info.per_million, info.reads)} RPM)` : "no strong reads",
      n ? `${plural(n, "insertion")} — click to open` : "no insertion",
    ].filter(Boolean));
  });
  canvas.addEventListener("pointerleave", hideTip);
  canvas.addEventListener("click", event => {
    const hit = locate(event);
    if (!hit) return;
    const [r, c] = hit, sample = sRows[r], contig = dCols[c];
    const n = insCounts.get(`${sample.name}\0${contig.name}`) ?? 0;
    if (n) goTo(listHref({ ...filter, sample: sample.name, donor: MULTI ? [contig.name] : [] }));
    else if (READS.get(contig.name)?.has(sample.name)) goTo(donorHref(contig.name, { sample: sample.name }));
  });
}

// ---------- Tab 3: Chromosomes ----------

const CANON_CHR = /^(?:chr)?(?:[1-9]|1\d|2[0-2]|X|Y|M|MT)$/i;
function drawOverviewChromosomes(host, filter, rows) {
  const stripHost = h("div");
  host.append(stripHost);
  genomeStrip(stripHost, rows, "band", { filter });
  const counts = new Map();
  for (const transfer of rows) counts.set(transfer.chr, (counts.get(transfer.chr) ?? 0) + 1);
  const ordered = [...counts.entries()].sort((a, b) => (CHROM.get(a[0])?.index ?? 999) - (CHROM.get(b[0])?.index ?? 999));
  const peak = Math.max(1, top(ordered.map(([, n]) => n)));
  const makeBar = ([chr, n]) => {
    const chrFilter = { ...filter, chr };
    const link = h("a", { class: "chr-bar", href: listHref(chrFilter), "data-count": n, "data-list": "insertions" },
      h("span", { class: "chr-name" }, chromosomeLabel(chr)), " ",
      h("span", { class: "chr-track" }, h("i", { style: { width: `${Math.max(4, Math.round(n / peak * 100))}%` } })), " ",
      h("span", { class: "chr-n" }, number(n)));
    tipOn(link, () => [`${chr}`, `${plural(n, "insertion")}`]);
    return link;
  };
  const main = ordered.filter(([chr]) => CANON_CHR.test(chr));
  const extra = ordered.filter(([chr]) => !CANON_CHR.test(chr));
  if (main.length) host.append(h("div", { class: "chr-bars", "aria-label": "Insertions per chromosome" }, main.map(makeBar)));
  if (extra.length) {
    const extraTotal = extra.reduce((sum, [, n]) => sum + n, 0);
    host.append(h("details", { class: "chr-unplaced" },
      h("summary", null, `Unplaced & alt contigs (${plural(extra.length, "contig")} · ${plural(extraTotal, "insertion")})`),
      h("div", { class: "chr-bars chr-bars-extra", "aria-label": "Insertions on unplaced and alt contigs" }, extra.map(makeBar))));
  }
  const heightNote = rows.length > 250 ? "height = log density" : "height = samples";
  host.append(h("div", { class: "overview-foot" }, levelLegend(h("span", null, heightNote), h("span", null, h("i", { class: "sw hotspot-sw" }), "50 kb hotspot")), h("a", { class: "small", href: address("genome", askOf(filter)) }, "Full chromosome map →")));
}

// ---------- Tab 4: Recurrence & Hotspots ----------

function drawOverviewHotspots(host, filter, rows) {
  const hasStudy = SAMPLES.some(sample => sample.study);
  const recurrent = rows.filter(transfer => transfer.v.nsamples >= 2).sort((a, b) => (hasStudy ? studyCountOf(b) - studyCountOf(a) : 0) || b.v.nsamples - a.v.nsamples || a.v.rank - b.v.rank).slice(0, 10);
  const spots = hotspotsOf(filter).slice(0, 10);

  const left = h("div", { class: "stack-s" },
    h("h3", null, SAMPLES.length > 1 ? "Top recurrent sites" : "Top sites"),
    SAMPLES.length > 1
      ? (recurrent.length
        ? tableFrom({
            head: ["Place", ANNOTATED ? "Gene" : "Donor", "Samples", ...(hasStudy ? ["Studies"] : []), "Evidence"],
            rows: recurrent.map(t => [tipOn(h("a", { href: insertionHref(t) }, t.v.locusText), () => chrHoverLines(t.chr)), ANNOTATED ? (t.v.genes[0] ? tipOn(h("a", { href: geneHref(t.v.genes[0], askOf(filter)) }, t.v.genes[0]), () => geneHoverLines(t.v.genes[0])) : t.v.where === "intergenic" ? "between genes" : "unannotated") : tipOn(h("span", null, donorShortLabel(t.v.donor)), () => donorHoverLines(t.v.donor)), t.v.nsamples, ...(hasStudy ? [studyCountOf(t)] : []), evidence(t.v.tier)]),
          })
        : h("p", { class: "muted" }, "No shared sites (2+ samples)."))
      : (rows.length
        ? tableFrom({
            head: ["Place", ANNOTATED ? "Gene" : "Donor", "Pairs", "Evidence"],
            rows: rows.slice(0, 10).map(t => [tipOn(h("a", { href: insertionHref(t) }, t.v.locusText), () => chrHoverLines(t.chr)), ANNOTATED ? (t.v.genes[0] ? tipOn(h("a", { href: geneHref(t.v.genes[0], askOf(filter)) }, t.v.genes[0]), () => geneHoverLines(t.v.genes[0])) : t.v.where === "intergenic" ? "between genes" : "unannotated") : tipOn(h("span", null, donorShortLabel(t.v.donor)), () => donorHoverLines(t.v.donor)), t.v.crossing, evidence(t.v.tier)]),
          })
        : h("p", { class: "muted" }, "None match.")));

  const right = SAMPLES.length > 1 ? h("div", { class: "stack-s" },
    h("h3", null, "Top 50 kb hotspots"),
    spots.length
      ? tableFrom({
          head: ["Stretch", "Samples", "Insertions", ANNOTATED ? "Genes" : "Length"],
          rows: spots.map(row => [
            h("a", { href: listHref({ ...filter, region: row.area }) }, region(row.spot.chr, row.spot.start, row.spot.stop)),
            row.samples,
            tally({ ...filter, region: row.area }),
            ANNOTATED ? (unique(row.rows.flatMap(t => t.v.genes)).length ? geneListTips(unique(row.rows.flatMap(t => t.v.genes)), 3, filter) : "none") : distance(row.spot.stop - row.spot.start),
          ]),
        })
      : h("p", { class: "muted" }, "No 50 kb hotspots."),
    h("p", { class: "small" }, h("a", { href: address("genes", askOf(filter)) }, ANNOTATED ? "All genes & hotspots →" : "All hotspots →"))) : null;

  host.append(h("div", { class: "two" }, left, right));
}

// ---------- Tab: Age Analysis ----------

const fmtP = p => (p == null ? "–" : p < 0.001 ? "< 0.001" : fixed(p, p < 0.01 ? 3 : 2));
const fmtSigned = (v, d = 2) => (v == null || !Number.isFinite(v) ? "–" : `${v > 0 ? "+" : v < 0 ? "−" : ""}${fixed(Math.abs(v), d)}`);
const metricFmt = (v, metric) => (v == null || !Number.isFinite(v) ? "–" : metric === "count" ? fixed(v, v >= 10 || Number.isInteger(v) ? 0 : 1) : metric === "rate" ? fixed(v, v >= 10 ? 1 : 2) : perMillion(v));
const ageRangeOf = code => {
  if (!code || code === "known" || code === "unknown") return null;
  if (code.endsWith("+")) return [Number(code.slice(0, -1)), Infinity];
  const m = /^(\d+)-(\d+)$/.exec(code);
  return m ? [Number(m[1]), Number(m[2]) + 1] : null;
};

function drawOverviewAge(host, filter, _rows, redraw) {
  const baseFilter = without(filter, "age");
  const doneSamples = SAMPLES.filter(sample => stageOf(sample) === "done");
  const basePool = (doneSamples.length ? doneSamples : SAMPLES).filter(sample => SAMPLE_AGE.get(sample.name) != null);
  const poolSamples = (filter.group ? basePool.filter(s => sampleGroupMatches(SAMPLE_GROUP.get(s.name) ?? "", filter.group)) : basePool.filter(s => sampleGroupInfo(SAMPLE_GROUP.get(s.name))?.role !== "control")).filter(s => (!filter.sample || s.name === filter.sample) && (!filter.mod || modMatches(SAMPLE_MOD.get(s.name) ?? "bulk", filter.mod)) && (!filter.ctx || ctxMatches(SAMPLE_CTX.get(s.name) ?? "other", filter.ctx)));
  if (!poolSamples.length) {
    host.append(h("p", { class: "muted overview-empty" }, filter.group || filter.sample || filter.mod || filter.ctx ? "No aged samples match." : "No aged samples yet."));
    return;
  }
  const hasControls = (!filter.group || filter.group === "cohort") && SAMPLES.some(s => sampleGroupInfo(SAMPLE_GROUP.get(s.name))?.role === "control");
  const grpOf = s => SAMPLE_GROUP.get(s.name) || "primary_solid";
  const scopeGroups = SAMPLE_GROUPS.map(g => g.key).filter(k => poolSamples.some(s => grpOf(s) === k));

  const insBySample = new Map();
  for (const t of select(baseFilter)) {
    for (const sName of unique(t.v.samples)) insBySample.set(sName, (insBySample.get(sName) ?? 0) + 1);
  }
  const donorAllowed = dName => {
    const k = CONTIG.get(dName)?.kind;
    if (!kindMatches(k, baseFilter.kind)) return false;
    if (baseFilter.family && donorFamily(dName).toLowerCase() !== baseFilter.family.toLowerCase()) return false;
    if (baseFilter.donor.length && !baseFilter.donor.includes(dName)) return false;
    return true;
  };
  const metric = overviewState.ageMetric;
  const metricLabel = metric === "count" ? "Insertions / sample" : metric === "rate" ? "Insertions / 30× depth" : "Donor reads (RPM)";

  const pts = poolSamples.map(sample => {
    const x = SAMPLE_AGE.get(sample.name), count_ = insBySample.get(sample.name) ?? 0;
    let y = count_;
    if (metric === "rate") { const dx = SAMPLE_DEPTH.get(sample.name)?.x; y = dx > 0 ? count_ / (dx / 30) : count_; }
    else if (metric === "rpm") {
      y = 0;
      const sr = SAMPLE_READS.get(sample.name);
      if (sr) for (const [dName, info] of sr) if (donorAllowed(dName)) y += info.per_million ?? 0;
    }
    const kind = grpOf(sample);
    return { sample, x, y, count: count_, kind, inFilter: ageMatches(x, filter.age) };
  });

  const stats = ageCorrelationStats(pts);
  const studyCount = unique(poolSamples.map(sample => sample.study).filter(Boolean)).length;

  const controls = h("div", { class: "overview-tools age-tools" },
    seg("Metric", [["count", "Insertions"], ["rate", "Per 30× depth"], ["rpm", "Donor RPM"]], metric, v => { overviewState.ageMetric = v; redraw(); }),
    filter.age ? h("span", { class: "small muted" }, `${ageFilterLabel(filter.age)} · `, h("a", { href: listHref(baseFilter) }, "Clear age")) : null);

  let badgeCls = "muted", badgeTxt = `Need ≥6 aged samples (n=${number(stats.n)})`;
  if (stats.n >= 6) {
    if (stats.zeroVar) { badgeCls = "flat"; badgeTxt = "All 0 in selection"; }
    else if (stats.pSpearman != null && stats.pSpearman < 0.05) {
      badgeCls = stats.rho >= 0 ? "pos" : "neg";
      badgeTxt = stats.rho >= 0 ? "Significant positive age trend" : "Significant negative age trend";
    } else { badgeCls = "flat"; badgeTxt = "No significant age trend"; }
  }

  const pctPos = g => (g.n ? `${Math.round(g.nonzero / g.n * 100)}% pos` : "n=0");
  const kpis = h("div", { class: "age-kpis" },
    h("div", { class: "age-kpi" },
      h("span", { class: "k-lbl" }, "Spearman ρ"),
      h("b", { class: "k-val num" }, stats.rho == null ? "–" : fmtSigned(stats.rho, 2)),
      h("small", { class: "k-sub" }, `p = ${fmtP(stats.pSpearman)}`)),
    h("div", { class: "age-kpi" },
      h("span", { class: "k-lbl" }, "Trend / +10 yr"),
      h("b", { class: "k-val num" }, stats.zeroVar ? "0" : fmtSigned(stats.slopeDecade, 2)),
      h("small", { class: "k-sub" }, `r = ${stats.r == null ? "–" : fmtSigned(stats.r, 2)} (p = ${fmtP(stats.pPearson)})`)),
    h("div", { class: "age-kpi" },
      h("span", { class: "k-lbl" }, "<40y vs 60+y"),
      h("b", { class: "k-val num" }, `${metricFmt(stats.young.mean, metric)} vs ${metricFmt(stats.older.mean, metric)}`),
      h("small", { class: "k-sub" }, `${pctPos(stats.young)} (n=${stats.young.n}) · ${pctPos(stats.older)} (n=${stats.older.n})`)),
    h("div", { class: "age-kpi" },
      h("span", { class: "k-lbl" }, "Aged samples"),
      h("b", { class: "k-val num" }, `${number(stats.n)} (${Math.round(stats.minX)}–${Math.round(stats.maxX)}y)`),
      h("small", { class: "k-sub" }, studyCount ? plural(studyCount, "BioProject") : "Recorded ages")));

  // Decade aggregation
  const decades = AGE_DECADES.map(d => {
    const sub = pts.filter(p => p.x >= d.min && p.x < d.max);
    const ys = sub.map(p => p.y).sort((a, b) => a - b);
    const mean = sub.length ? ys.reduce((a, b) => a + b, 0) / sub.length : 0;
    const med = ys.length ? (ys.length % 2 ? ys[(ys.length - 1) / 2] : (ys[ys.length / 2 - 1] + ys[ys.length / 2]) / 2) : 0;
    const pos = sub.filter(p => p.y > 0).length;
    const totIns = sub.reduce((a, p) => a + p.count, 0);
    return { ...d, n: sub.length, mean, med, pos, pct: sub.length ? pos / sub.length : 0, totIns, midX: d.max === Infinity ? Math.max(85, stats.maxX) : (d.min + d.max) / 2 };
  });

  // Chart dimensions
  const niceAx = m => { const r = Math.max(1e-6, m) / 4, p = 10 ** Math.floor(Math.log10(r)), st = [1, 2, 5, 10].map(k => k * p).find(v => v >= r), max = Math.ceil(Math.max(m, st) / st) * st, dec = st < 0.25 ? 2 : st < 1 ? 1 : 0, list = []; for (let v = 0; v <= max + st * 1e-6; v += st) list.push(Number(v.toFixed(dec))); return { max, list, dec }; };
  const totalW = widthOf(host), wide = totalW >= 740;
  const chartW = wide ? Math.max(330, Math.floor((totalW - 20) / 2)) : Math.max(300, totalW - 8);
  const maxX = Math.max(90, Math.ceil(stats.maxX / 10) * 10);
  const spAx = niceAx(Math.max(1, ...pts.map(p => p.y), ...decades.map(d => d.mean))), maxY = spAx.max;

  // Graph 1: Scatter plot (per-sample burden vs age)
  const spH = 204, mL = 42, mR = 16, mT = 18, mB = 34;
  const pW = chartW - mL - mR, pH = spH - mT - mB;
  const sx = x => mL + (clamp(x, 0, maxX) / maxX) * pW;
  const sy = y => mT + pH - (clamp(y, 0, maxY) / maxY) * pH;
  const scSvg = s("svg", { class: "chart age-scatter", width: chartW, height: spH, viewBox: `0 0 ${chartW} ${spH}`, role: "img", "aria-label": `${metricLabel} plotted against donor age for ${plural(pts.length, "sample")}` });
  const band = ageRangeOf(filter.age);
  if (band) {
    const bx0 = sx(band[0]), bx1 = sx(band[1] === Infinity ? maxX : band[1]);
    scSvg.append(s("rect", { x: bx0, y: mT, width: Math.max(2, bx1 - bx0), height: pH, fill: "var(--t2)", "fill-opacity": 0.1 }));
  }
  for (const yv of spAx.list) {
    const yy = sy(yv);
    scSvg.append(s("line", { class: "grid", x1: mL, x2: mL + pW, y1: yy, y2: yy }));
    scSvg.append(s("text", { x: mL - 6, y: yy + 3.5, "text-anchor": "end", class: "num age-ax" }, fixed(yv, spAx.dec)));
  }
  for (let xv = 0; xv <= maxX; xv += maxX > 100 ? 25 : 20) {
    scSvg.append(s("text", { x: sx(xv), y: mT + pH + 16, "text-anchor": "middle", class: "num age-ax" }, String(xv)));
  }
  scSvg.append(s("text", { x: mL + pW / 2, y: spH - 4, "text-anchor": "middle", class: "age-ax" }, "Donor age (years)"));
  scSvg.append(s("line", { class: "axis", x1: mL, x2: mL + pW, y1: mT + pH, y2: mT + pH }));
  scSvg.append(s("line", { class: "axis", x1: mL, x2: mL, y1: mT, y2: mT + pH }));

  // Decade mean polyline
  const meanPts = decades.filter(d => d.n > 0).map(d => `${sx(d.midX).toFixed(1)},${sy(d.mean).toFixed(1)}`);
  if (meanPts.length >= 2) scSvg.append(s("polyline", { points: meanPts.join(" "), fill: "none", stroke: "var(--ink-2)", "stroke-width": 1.6, "stroke-opacity": 0.6 }));

  if (stats.n >= 3 && !stats.zeroVar) {
    let x0 = stats.minX, x1 = stats.maxX, y0 = stats.intercept + stats.slope * x0, y1 = stats.intercept + stats.slope * x1;
    const cl = (b, hi) => { if (Math.abs(stats.slope) < 1e-12) return; const xb = (b - stats.intercept) / stats.slope; if (hi ? y0 > b : y0 < b) { x0 = xb; y0 = b; } if (hi ? y1 > b : y1 < b) { x1 = xb; y1 = b; } };
    if (!((y0 < 0 && y1 < 0) || (y0 > maxY && y1 > maxY))) { cl(0, 0); cl(maxY, 1); if (x0 < x1) scSvg.append(s("line", { x1: sx(x0), y1: sy(y0), x2: sx(x1), y2: sy(y1), stroke: "var(--t1)", "stroke-width": 2, "stroke-dasharray": stats.pPearson != null && stats.pPearson < 0.05 ? "none" : "5 4" })); }
  }

  const kindColor = { control_cell_line: "var(--sg-ctl-cell)", control_primary: "var(--sg-ctl-prim)", primary_blood: "var(--sg-blood)", primary_solid: "var(--sg-solid)", primary_tumor: "var(--sg-tumor)" };
  for (const pt of pts) {
    const dot = s("circle", {
      class: "age-pt", cx: sx(pt.x), cy: sy(pt.y), r: pt.inFilter ? 4.2 : 3.2,
      fill: kindColor[pt.kind], "fill-opacity": pt.inFilter ? 0.85 : 0.25,
      stroke: "var(--bg)", "stroke-width": 1,
    });
    dot.addEventListener("click", () => goTo(sampleHref(pt.sample.name)));
    tipOn(dot, () => [
      `${pt.sample.name} (${formatAgeShort(pt.x)})`,
      sampleDonorFacts(pt.sample) || pt.kind,
      `${metricLabel}: ${metricFmt(pt.y, metric)}`,
      `${plural(pt.count, "matching insertion")}`,
      "Click to open sample",
    ].filter(Boolean));
    scSvg.append(dot);
  }

  // Graph 2: Decade comparison bars (mean metric + % positive)
  const dcH = 204, dL = 42, dR = 10, dT = 22, dB = 46;
  const dw = chartW - dL - dR, dh = dcH - dT - dB, colW = dw / decades.length, bW = Math.min(28, colW - 8);
  const dcAx = niceAx(Math.max(1, ...decades.map(d => d.mean))), dcMaxNice = dcAx.max;
  const dcSvg = s("svg", { class: "chart age-decades", width: chartW, height: dcH, viewBox: `0 0 ${chartW} ${dcH}`, role: "img", "aria-label": `Average ${metricLabel} by donor age decade` });
  dcSvg.append(s("line", { class: "axis", x1: dL, x2: dL + dw, y1: dT + dh, y2: dT + dh }));
  for (const yv of dcAx.list) {
    const yy = dT + dh - (yv / dcMaxNice) * dh;
    dcSvg.append(s("line", { class: "grid", x1: dL, x2: dL + dw, y1: yy, y2: yy }));
    dcSvg.append(s("text", { x: dL - 6, y: yy + 3.5, "text-anchor": "end", class: "num age-ax" }, fixed(yv, dcAx.dec)));
  }
  decades.forEach((d, i) => {
    const cx = dL + i * colW + colW / 2, x = cx - bW / 2, active = filter.age === d.key;
    const bh = d.n && d.mean > 0 ? Math.max(3, d.mean / dcMaxNice * dh) : 0;
    const g = s("g", { class: `age-col${d.n ? " go" : ""}${active ? " active" : ""}` });
    if (d.n) {
      g.setAttribute("role", "button");
      g.setAttribute("tabindex", "0");
      g.setAttribute("aria-label", `Filter insertions to age ${d.label}`);
      const open = () => goTo(listHref({ ...baseFilter, age: active ? "" : d.key }));
      g.addEventListener("click", open);
      g.addEventListener("keydown", ev => { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); open(); } });
    }
    g.append(s("rect", { x: dL + i * colW, y: dT, width: colW, height: dh, fill: "transparent" }));
    if (bh) g.append(s("rect", { x, y: dT + dh - bh, width: bW, height: bh, rx: 3, fill: active ? "var(--t1)" : "var(--t2)" }));
    if (d.n) g.append(s("text", { x: cx, y: dT + dh - bh - 5, "text-anchor": "middle", class: "num age-pct-lbl" }, `${Math.round(d.pct * 100)}%`));
    g.append(s("text", { x: cx, y: dT + dh + 15, "text-anchor": "middle", class: "age-lbl" }, d.label));
    g.append(s("text", { x: cx, y: dT + dh + 30, "text-anchor": "middle", class: "num age-n-sub" }, `n=${d.n}`));
    tipOn(g, () => [
      `Age ${d.label} (${plural(d.n, "sample")})`,
      d.n ? `Mean: ${metricFmt(d.mean, metric)} · Median: ${metricFmt(d.med, metric)}` : "No finished samples",
      d.n ? `${number(d.pos)} of ${number(d.n)} samples > 0 (${Math.round(d.pct * 100)}%)` : "",
      `${plural(d.totIns, "matching insertion")}`,
      d.n ? (active ? "Click to clear decade filter" : "Click to filter list to this decade") : "",
    ].filter(Boolean));
    dcSvg.append(g);
  });

  host.append(h("div", { class: "age-panel" },
    controls,
    h("div", { class: "age-verdict" }, h("span", { class: `age-badge ${badgeCls}` }, badgeTxt), h("span", { class: "small muted" }, `${metricLabel} · ${plural(stats.n, "aged sample")}`, hasControls ? [" · ", tipQ("controls excluded", "Positive-control cell lines and primary controls are excluded from age trend stats.")] : null)),
    kpis,
    h("div", { class: "age-charts" },
      h("div", { class: "age-card" },
        h("h3", null, `${metricLabel} by donor age`),
        scSvg,
        h("div", { class: "legend small" },
          scopeGroups.map(k => h("span", null, h("i", { class: `sw ${sampleGroupInfo(k).cls}` }), sampleGroupInfo(k).label)),
          h("span", null, h("i", { class: "sw", style: { background: "var(--t1)" } }), tipQ("Linear fit (dashed: ns)", "OLS fit: solid when Pearson p < 0.05, dashed otherwise.")))),
      h("div", { class: "age-card" },
        h("h3", null, "By decade"),
        dcSvg,
        h("div", { class: "legend small" },
          tipQ("mean · % > 0", "Bar height = decade mean; label above = % samples > 0. Click a bar to filter."))))));
}
