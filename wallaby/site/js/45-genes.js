// 45-genes: the human genes that insertions fall in, the stretches where those of several samples gather, and all of them along the chromosomes.

// The genes of the rows that a filter keeps: {gene, rows, samples, donors, best}, strongest first
function selectGenes(filter) {
  const f = tidy(filter), key = `genes ${address("", askOf(f))}`;
  if (!kept.has(key)) {
    const table = new Map();
    for (const transfer of select(f)) for (const gene of transfer.v.genes) { const row = table.get(gene); if (row) row.rows.push(transfer); else table.set(gene, { gene, rows: [transfer] }); }
    kept.set(key, [...table.values()].map(row => ({ ...row, samples: unique(row.rows.flatMap(transfer => transfer.v.samples)).length, donors: unique(row.rows.map(transfer => donorShortLabel(transfer.v.donor, 20))), donorIds: unique(row.rows.map(transfer => transfer.v.donor)), best: least(row.rows.map(transfer => transfer.v.tier || 9)) }))
      .sort((a, b) => a.best - b.best || b.samples - a.samples || b.rows.length - a.rows.length || a.gene.localeCompare(b.gene)));
  }
  return kept.get(key);
}
// The document's hotspots as far as the filter's rows still make one: two insertions or more, of two samples or more
function hotspotsOf(filter) {
  const f = tidy(filter), key = `hotspots ${address("", askOf(f))}`;
  if (!kept.has(key)) {
    const inside = new Set(select(f));
    kept.set(key, (DOC?.hotspots ?? []).map(spot => { const rows = (spot.transfers ?? []).map(id => BY_ID.get(id)).filter(transfer => inside.has(transfer)); return { spot, area: `${spot.chr}:${spot.start}-${spot.stop}`, rows, samples: unique(rows.flatMap(transfer => transfer.v.samples)).length }; })
      .filter(row => row.rows.length > 1 && row.samples > 1).sort((a, b) => b.samples - a.samples || b.rows.length - a.rows.length));
  }
  return kept.get(key);
}

// What these two pages can be asked: the evidence level, category, family, donor and sample
const ofMap = filter => tidy({ tier: filter.tier, kind: filter.kind, family: filter.family, donor: filter.donor, sample: filter.sample, tsd: filter.tsd });
const mapFilters = (filter, at, list) => h("div", { class: "filters" }, kindChips(filter, at, list), donorChips(filter, at, list), tsdChips(filter, at, list), SAMPLES.length > 1 ? h("div", { class: "menus line" }, fieldMenu("Sample", "sample", "All samples", SAMPLES.map(sample => ({ value: sample.name, text: sample.name })), filter, at, list)) : null);

function genesOverviewStrip(filter, genes, whereCounts, spots = []) {
  const wTot = Math.max(1, sum([...whereCounts.values()], v => v));
  const buckets = [
    ["intron", "Intron", "reg-intron"],
    ["exon", "Exon", "reg-exon"],
    ["intergenic", "Between genes", "reg-inter"],
  ];
  const knownKeys = new Set(buckets.map(([k]) => k));
  const otherN = [...whereCounts.entries()].filter(([k]) => !knownKeys.has(k)).reduce((a, [, v]) => a + v, 0);
  const regItems = [...buckets.map(([k, lbl, cls]) => [k, lbl, whereCounts.get(k) ?? 0, cls]), ...(otherN ? [["", "Other", otherN, "reg-other"]] : [])].filter(([, , n]) => n > 0);
  const recurrent = genes.filter(g => g.samples >= 2).length;
  const leftCard = h("div", { class: "cs-card" },
    h("h3", null, "Regions"),
    h("div", { class: "reg-bar", role: "img", "aria-label": regItems.map(([, lbl, n]) => `${lbl}: ${n}`).join(", ") },
      regItems.map(([, , n, cls]) => h("i", { class: cls, style: { width: `${(n / wTot * 100).toFixed(1)}%` } }))),
    h("div", { class: "reg-rows", role: "list", "aria-label": "Insertion counts by genomic region" }, regItems.map(([key, lbl, n, cls]) => {
      const share = n / wTot * 100;
      const body = [
        h("span", { class: "reg-lbl" }, h("i", { class: `sw ${cls}`, "aria-hidden": "true" }), lbl),
        h("span", { class: "tg-track", "aria-hidden": "true" }, h("i", { class: cls, style: { width: `${Math.max(3, share).toFixed(1)}%` } })),
        h("span", { class: "tg-val" }, `${number(n)} (${percent(n / wTot)})`),
      ];
      return key ? h("a", { class: "reg-row", role: "listitem", href: listHref({ ...filter, where: key }) }, body)
        : h("div", { class: "reg-row", role: "listitem" }, body);
    })),
    h("div", { class: "reg-stats" },
      h("span", null, "Genes hit ", h("b", null, number(genes.length))),
      h("span", null, "Recurrent (2+ samples) ", h("b", null, number(recurrent))),
      h("span", null, "50 kb hotspots ", spots.length ? h("a", { href: "#hotspots" }, h("b", null, number(spots.length))) : h("b", null, "0"))));

  const topGenes = [...genes].sort((a, b) => b.samples - a.samples || b.rows.length - a.rows.length || a.best - b.best || a.gene.localeCompare(b.gene)).slice(0, 8);
  const maxS = Math.max(1, top(topGenes.map(g => g.samples)));
  const gList = h("div", { class: "top-genes-chart", role: "list", "aria-label": `Top ${plural(topGenes.length, "gene")} by sample count` },
    topGenes.map(row => {
      const link = h("a", { class: "tg-row", role: "listitem", href: geneHref(row.gene, askOf(filter)) },
        h("span", { class: "tg-lbl" }, short(row.gene, 18)),
        h("span", { class: "tg-track", "aria-hidden": "true" }, h("i", { style: { width: `${Math.max(4, row.samples / maxS * 100).toFixed(1)}%`, background: tierFill(row.best) } })),
        h("span", { class: "tg-val" }, `${number(row.samples)} (${number(row.rows.length)})`));
      tipOn(link, () => geneHoverLines(row.gene));
      return link;
    }));
  const rightCard = h("div", { class: "cs-card" },
    h("h3", null, "Top genes ", tipQ("(samples / calls)", "Bar length = distinct samples; parentheses = putative insertions.")),
    gList);
  return h("section", { class: "cohort-summary genes-summary", "aria-label": "Gene region breakdown and top genes" }, leftCard, rightCard);
}

const genesMatrixState = { collapsed: false, geneLimit: 20, donorLimit: 0, donorMode: "auto" };

function genesMatrixBlock(filter, rows) {
  if (!ANNOTATED || !rows.length) return null;
  const host = h("div", { class: "overview-body" });
  const section = h("section", { class: "block overview", id: "genes-matrix", "aria-label": "Genes by donors heatmap" });
  const redraw = () => {
    const toggle = h("button", { class: "btn quiet small", type: "button", onclick: () => { genesMatrixState.collapsed = !genesMatrixState.collapsed; redraw(); } }, genesMatrixState.collapsed ? "Show chart" : "Hide");
    const head = h("header", { class: "overview-head" }, h("h2", null, MULTI ? "Genes × Donors" : "Genes"), h("div", { class: "actions" }, toggle));
    if (genesMatrixState.collapsed) { section.replaceChildren(head); return; }
    host.replaceChildren();
    drawGeneDonorHeatmap(host, filter, rows, redraw, { preview: false, state: genesMatrixState });
    section.replaceChildren(head, host);
  };
  redraw();
  registerDraw(() => { if (!genesMatrixState.collapsed && !genesMatrixState.donorLimit && fitDonorCols(host, 220) !== host._cols) redraw(); }, section);
  return section;
}

function viewGenes(route) {
  const filter = ofMap(filterFrom(route.query)), at = other => address("genes", askOf(ofMap(other))), genes = selectGenes(filter), spots = hotspotsOf(filter), all = sizeOf("hotspots", { tier: "all" }), root = h("div", { class: "stack" });
  root.append(subtabs("Location views", [[ANNOTATED ? "Genes & Hotspots" : "Hotspots", address("genes", askOf(filter)), true], ["Along the Chromosomes", address("genome", askOf(filter)), false]]),
    pageHead(ANNOTATED ? "Genes hit" : "Hotspots", ANNOTATED ? `${HOST()} genes hit by ${levelled(filter)}` : "2+ sample clusters (unannotated)", levelMenu(filter, at)));
  if (ANNOTATED || all) root.append(mapFilters(filter, at, ANNOTATED ? "genes" : "hotspots"));
  if (ANNOTATED) {
    const rows = select(filter);
    const whereCounts = new Map();
    for (const transfer of rows) if (transfer.v.where) whereCounts.set(transfer.v.where, (whereCounts.get(transfer.v.where) ?? 0) + 1);
    const where = [...whereCounts.keys()].sort((a, b) => (whereCounts.get(b) ?? 0) - (whereCounts.get(a) ?? 0));
    if (!genes.length && where.length) root.append(h("p", { class: "sentence" }, "Of ", insertionTally(filter), ", ", where.flatMap((name, i) => [i ? (i === where.length - 1 ? " and " : ", ") : "", tally({ ...filter, where: name }, found => `${number(found)} ${found === 1 ? "lies" : "lie"} ${name === "intergenic" ? "between genes" : name === "intron" ? "in an intron" : name === "exon" ? "in an exon" : `in ${name}`}`)]), "."));
    if (genes.length) {
      root.append(genesMatrixBlock(filter, rows));
      root.append(genesOverviewStrip(filter, genes, whereCounts, spots));
    }
    root.append(h("div", { class: "listhead" }, h("p", { role: "status", "data-total": genes.length }, bold(number(genes.length)), ` ${genes.length === 1 ? "gene" : "genes"} hit by ${levelled(filter)}`)));
    root.append(!genes.length ? noGenes(filter, at) : sortableTable([
      { key: "gene", label: "Gene", render: row => tipOn(h("a", { class: "main", href: geneHref(row.gene, askOf(filter)) }, row.gene), () => geneHoverLines(row.gene)), value: row => row.gene },
      { key: "found", label: "Calls", numeric: true, render: row => tally({ ...filter, gene: row.gene }), value: row => row.rows.length },
      { key: "samples", label: "Samples", numeric: true, render: row => number(row.samples), value: row => row.samples },
      ...(MULTI ? [{ key: "donors", label: "Donors", wrap: true, render: row => donorNameList(row.donorIds, 3), value: row => row.donors.join() }] : []),
      { key: "best", label: "Best", render: row => evidence(row.best % 9), value: row => row.best },
      { key: "place", label: "Place", render: row => `${row.rows[0].v.locusText}${row.rows.length > 1 ? ` and ${number(row.rows.length - 1)} more` : ""}`, value: row => row.rows[0].v.position },
    ], genes, { id: "genes", list: "genes", rowHref: row => geneHref(row.gene, askOf(filter)), label: "Genes hit" }));
  }
  if (SAMPLES.length > 1) root.append(block(ANNOTATED ? "Hotspots" : null, { id: "hotspots", hint: tipQ("50 kb clusters", "A hotspot groups insertions from 2+ samples with ≤50 kb between neighbours.") },
    !spots.length ? h("p", { "data-list": "hotspots", "data-rows": 0 }, all ? ["None here. At all levels: ", tally({ tier: "all" }, n => plural(n, "hotspot"), { list: "hotspots", at }), "."]
      : ["None in this run. ", !TRANSFERS.length ? null : tally(count(filter) ? filter : { tier: "all" }, n => `Show ${plural(n, "insertion")}`)]) : sortableTable([
      { key: "area", label: "Stretch", render: row => h("a", { class: "main", href: listHref({ ...filter, region: row.area }) }, region(row.spot.chr, row.spot.start, row.spot.stop)), value: row => genomePosition(row.spot.chr, row.spot.start) ?? 0 },
      { key: "samples", label: "Samples", numeric: true, render: row => number(row.samples), value: row => row.samples },
      { key: "found", label: "Calls", numeric: true, render: row => tally({ ...filter, region: row.area }), value: row => row.rows.length },
      { key: "span", label: "Length", numeric: true, render: row => distance(row.spot.stop - row.spot.start), value: row => row.spot.stop - row.spot.start },
      { key: "genes", label: "Genes", wrap: true, render: row => (unique(row.rows.flatMap(transfer => transfer.v.genes)).length ? geneListTips(unique(row.rows.flatMap(transfer => transfer.v.genes)), 5, filter) : ANNOTATED ? "none" : "–"), value: row => row.spot.genes ?? "" },
      { key: "best", label: "Best", render: row => evidence(least(row.rows.map(transfer => transfer.v.tier || 9)) % 9), value: row => least(row.rows.map(transfer => transfer.v.tier || 9)) },
    ], spots, { id: "hotspots", list: "hotspots", limit: 50, rowHref: row => listHref({ ...filter, region: row.area }), label: "Hotspots" })));
  return finish(ANNOTATED ? "Genes hit" : "Hotspots", root, "genes");
}

// No gene: why, and where to go on
function noGenes(filter, at) {
  if (!TRANSFERS.length) return h("div", { "data-list": "genes", "data-rows": 0 }, empty("No gene is hit", "This run found no insertion."));
  const found = count(filter), wide = { ...filter, tier: "all" }, whose = filter.donor.length ? ` of ${listOf(filter.donor.map(donorLabel))}` : "", where = filter.sample ? ` in ${filter.sample}` : "";
  return h("div", { "data-list": "genes", "data-rows": 0 }, empty("No gene is hit", found === 1 ? `The one ${levelled(filter, 1)}${whose}${where} ${select(filter)[0]?.v.where === "intergenic" ? "lies between genes." : "is unannotated."}` : found ? `None of the ${number(found)} ${levelled(filter)}${whose}${where} lies in a gene.` : `There is no ${levelled(filter, 1)}${whose}${where}.`,
    h("p", { class: "ways" }, found ? tally(filter, n => `Show the ${plural(n, "insertion")}`, { class: "btn" }) : null,
      selectGenes(wide).length ? tally(wide, n => `Show ${plural(n, "gene")} at every evidence level`, { list: "genes", at, class: "btn" }) : count(wide) ? tally(wide, n => `Show the ${plural(n, "insertion")} at every evidence level`, { class: "btn" }) : h("a", { class: "btn", href: at({}) }, "Show the genes of every donor and sample"))));
}

function viewGene(route) {
  const name = route.args[0] ?? "", fixed_ = { gene: name }, filter = tidy({ ...filterFrom(route.query), ...fixed_ }), at = other => address(`gene/${encodeURIComponent(name)}`, { ...askOf(other), gene: "" });
  const all = select({ gene: name, tier: "all" }), root = h("div", { class: "stack" });
  if (!all.length) return notFound(`No insertion in ${name || "this gene"}`, "No insertions found in this gene.", h("a", { href: address("genes") }, "All genes hit"), "genes");
  const sym = all[0].v.genes.find(gene => gene.toUpperCase() === name.toUpperCase()) ?? name;
  const gInfo = geneInfoOf(sym);
  const idParts = [gInfo?.ncbi ? `NCBI Gene ${gInfo.ncbi}` : "", gInfo?.ensembl ? `Ensembl ${gInfo.ensembl}` : ""].filter(Boolean);
  root.append(h("div", { class: "stepper" }, h("a", { class: "back", href: address("genes", { tier: askOf(filter).tier }) }, icon("left"), "All genes hit")),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, "Gene ", hTip(sym, () => geneHoverLines(sym, { link: false }))),
      h("p", { class: "sub" }, [gInfo?.name ? upper(gInfo.name) : "", gInfo?.type, gInfo?.location].filter(Boolean).join(" · "), [gInfo?.name, gInfo?.type, gInfo?.location].some(Boolean) ? " · " : null, "On ", unique(all.map(transfer => transfer.chr)).flatMap((c, i) => [i ? ", " : "", hTip(c, () => chrHoverLines(c))])),
      gInfo?.group ? h("p", { class: "sub small" }, gInfo.group) : null,
      idParts.length ? h("p", { class: "sub small" }, idParts.join(" · ")) : null),
    h("div", { class: "filters" }, levelChips(filter, at), donorChips(filter, at), tsdChips(filter, at)),
    select(filter).length ? chart("gene-map", `Insertions along ${sym}`, { draw: host => geneLollipop(host, sym, select(filter)), legend: levelLegend(h("span", null, "height = samples")) }) : null,
    listHead(filter, { at, fixed: fixed_ }), insertionsTable(filter, { at, fixed: fixed_ }));
  return finish(`Gene ${name}`, root, "genes");
}

function viewGenome(route) {
  const filter = ofMap(filterFrom(route.query)), at = other => address("genome", askOf(ofMap(other))), rows = select(filter), root = h("div", { class: "stack" });
  root.append(subtabs("Location views", [[ANNOTATED ? "Genes & Hotspots" : "Hotspots", address("genes", askOf(filter)), false], ["Along the Chromosomes", address("genome", askOf(filter)), true]]),
    pageHead("Along the chromosomes", [rows.length ? insertionTally(filter) : "No insertions", " · ", tipQ("map guide", "Hover a mark to inspect, click to open reads, or click a chromosome to filter.")], levelMenu(filter, at)), mapFilters(filter, at));
  if (rows.length) root.append(genomeChart(rows, filter));
  root.append(h("section", { class: "stack-s", "aria-label": "Insertions on chromosomes" }, listHead(filter, { at }), insertionsTable(filter, { at, limit: 25 })));
  return finish("Along the chromosomes", root, "genome");
}
