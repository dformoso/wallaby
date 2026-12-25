// 45-genes: the human genes that insertions fall in, the stretches where those of several samples gather, and all of them along the chromosomes.

// The genes of the rows that a filter keeps: {gene, rows, samples, donors, best}, strongest first
function selectGenes(filter) {
  const f = tidy(filter), key = `genes ${address("", askOf(f))}`;
  if (!kept.has(key)) {
    const table = new Map();
    for (const transfer of select(f)) for (const gene of transfer.v.genes) { const row = table.get(gene); if (row) row.rows.push(transfer); else table.set(gene, { gene, rows: [transfer] }); }
    kept.set(key, [...table.values()].map(row => ({ ...row, samples: unique(row.rows.flatMap(transfer => transfer.v.samples)).length, donors: unique(row.rows.map(transfer => donorShortLabel(transfer.v.donor, 20))), best: least(row.rows.map(transfer => transfer.v.tier || 9)) }))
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
const ofMap = filter => tidy({ tier: filter.tier, kind: filter.kind, family: filter.family, donor: filter.donor, sample: filter.sample });
const mapFilters = (filter, at, list) => h("div", { class: "filters" }, kindChips(filter, at, list), donorChips(filter, at, list), SAMPLES.length > 1 ? h("div", { class: "menus line" }, fieldMenu("Sample", "sample", "All samples", SAMPLES.map(sample => ({ value: sample.name, text: sample.name })), filter, at, list)) : null);

function viewGenes(route) {
  const filter = ofMap(filterFrom(route.query)), at = other => address("genes", askOf(ofMap(other))), genes = selectGenes(filter), spots = hotspotsOf(filter), all = sizeOf("hotspots", { tier: "all" }), root = h("div", { class: "stack" });
  root.append(subtabs("Location views", [[ANNOTATED ? "Genes & Hotspots" : "Hotspots", address("genes", askOf(filter)), true], ["Along the Chromosomes", address("genome", askOf(filter)), false]]),
    pageHead(ANNOTATED ? "Genes hit" : "Hotspots", ANNOTATED ? `The ${HOST()} genes that the ${levelled(filter)} fall in.` : `Where the insertions of several samples lie close together. No gene file was given to this run, so genes are not named.`, levelMenu(filter, at)));
  if (ANNOTATED || all) root.append(mapFilters(filter, at, ANNOTATED ? "genes" : "hotspots"));
  if (ANNOTATED) {
    const whereCounts = new Map();
    for (const transfer of select(filter)) if (transfer.v.where) whereCounts.set(transfer.v.where, (whereCounts.get(transfer.v.where) ?? 0) + 1);
    const where = [...whereCounts.keys()].sort((a, b) => (whereCounts.get(b) ?? 0) - (whereCounts.get(a) ?? 0));
    if (where.length) root.append(h("p", { class: "sentence" }, "Of ", insertionTally(filter), ", ", where.flatMap((name, i) => [i ? (i === where.length - 1 ? " and " : ", ") : "", tally({ ...filter, where: name }, found => `${number(found)} ${found === 1 ? "lies" : "lie"} ${name === "intergenic" ? "between genes" : name === "intron" ? "in an intron" : name === "exon" ? "in an exon" : `in ${name}`}`)]), "."));
    root.append(h("div", { class: "listhead" }, h("p", { role: "status", "data-total": genes.length }, bold(number(genes.length)), ` ${genes.length === 1 ? "gene" : "genes"} hit by ${levelled(filter)}`)));
    root.append(!genes.length ? noGenes(filter, at) : sortableTable([
      { key: "gene", label: "Gene", render: row => tipOn(h("a", { class: "main", href: geneHref(row.gene, askOf(filter)) }, row.gene), () => geneHoverLines(row.gene)), value: row => row.gene },
      { key: "found", label: "Putative insertions", numeric: true, render: row => tally({ ...filter, gene: row.gene }), value: row => row.rows.length },
      { key: "samples", label: "Samples", numeric: true, render: row => number(row.samples), value: row => row.samples },
      ...(MULTI ? [{ key: "donors", label: "Donors", wrap: true, render: row => listOf(row.donors, 3), value: row => row.donors.join() }] : []),
      { key: "best", label: "Best evidence", render: row => evidence(row.best % 9), value: row => row.best },
      { key: "place", label: "Place", render: row => `${row.rows[0].v.locusText}${row.rows.length > 1 ? ` and ${number(row.rows.length - 1)} more` : ""}`, value: row => row.rows[0].v.position },
    ], genes, { id: "genes", list: "genes", rowHref: row => geneHref(row.gene, askOf(filter)), label: "Genes hit" }));
  }
  if (SAMPLES.length > 1) root.append(block(ANNOTATED ? "Hotspots" : null, { id: "hotspots" }, h("p", null, "A hotspot is a stretch of a chromosome in which insertions of 2 or more samples lie close together, with no more than 50 kb between neighbours."),
    !spots.length ? h("p", { "data-list": "hotspots", "data-rows": 0 }, all ? ["There is none among these insertions. At every evidence level there ", all === 1 ? "is " : "are ", tally({ tier: "all" }, n => plural(n, "hotspot"), { list: "hotspots", at }), "."]
      : ["There is none in this run. ", !TRANSFERS.length ? null : tally(count(filter) ? filter : { tier: "all" }, n => `Show the ${plural(n, "insertion")}`)]) : sortableTable([
      { key: "area", label: "Stretch", render: row => h("a", { class: "main", href: listHref({ ...filter, region: row.area }) }, region(row.spot.chr, row.spot.start, row.spot.stop)), value: row => genomePosition(row.spot.chr, row.spot.start) ?? 0 },
      { key: "samples", label: "Samples", numeric: true, render: row => number(row.samples), value: row => row.samples },
      { key: "found", label: "Putative insertions", numeric: true, render: row => tally({ ...filter, region: row.area }), value: row => row.rows.length },
      { key: "span", label: "Length", numeric: true, render: row => distance(row.spot.stop - row.spot.start), value: row => row.spot.stop - row.spot.start },
      { key: "genes", label: "Genes", wrap: true, render: row => listOf(unique(row.rows.flatMap(transfer => transfer.v.genes)), 5) || (ANNOTATED ? "none" : "–"), value: row => row.spot.genes ?? "" },
      { key: "best", label: "Best evidence", render: row => evidence(least(row.rows.map(transfer => transfer.v.tier || 4))), value: row => least(row.rows.map(transfer => transfer.v.tier || 4)) },
    ], spots, { id: "hotspots", list: "hotspots", limit: 50, rowHref: row => listHref({ ...filter, region: row.area }), label: "Hotspots" })));
  return finish(ANNOTATED ? "Genes hit" : "Hotspots", root, "genes");
}

// No gene: why, and where to go on
function noGenes(filter, at) {
  if (!TRANSFERS.length) return h("div", { "data-list": "genes", "data-rows": 0 }, empty("No gene is hit", "This run found no insertion."));
  const found = count(filter), wide = { ...filter, tier: "all" }, whose = filter.donor.length ? ` of ${listOf(filter.donor.map(donorLabel))}` : "", where = filter.sample ? ` in ${filter.sample}` : "";
  return h("div", { "data-list": "genes", "data-rows": 0 }, empty("No gene is hit", found === 1 ? `The one ${levelled(filter, 1)}${whose}${where} lies between genes.` : found ? `None of the ${number(found)} ${levelled(filter)}${whose}${where} lies in a gene.` : `There is no ${levelled(filter, 1)}${whose}${where}.`,
    h("p", { class: "ways" }, found ? tally(filter, n => `Show the ${plural(n, "insertion")}`, { class: "btn" }) : null,
      selectGenes(wide).length ? tally(wide, n => `Show ${plural(n, "gene")} at every evidence level`, { list: "genes", at, class: "btn" }) : count(wide) ? tally(wide, n => `Show the ${plural(n, "insertion")} at every evidence level`, { class: "btn" }) : h("a", { class: "btn", href: at({}) }, "Show the genes of every donor and sample"))));
}

function viewGene(route) {
  const name = route.args[0] ?? "", fixed_ = { gene: name }, filter = tidy({ ...filterFrom(route.query), ...fixed_ }), at = other => address(`gene/${encodeURIComponent(name)}`, { ...askOf(other), gene: "" });
  const all = select({ gene: name, tier: "all" }), root = h("div", { class: "stack" });
  if (!all.length) return notFound(`No insertion in ${name || "this gene"}`, "No putative insertion at any evidence level lies in a gene of this name.", h("a", { href: address("genes") }, "All genes hit"), "genes");
  const sym = all[0].v.genes.find(gene => gene.toUpperCase() === name.toUpperCase()) ?? name;
  const gInfo = geneInfoOf(sym);
  const idParts = [gInfo?.ncbi ? `NCBI Gene ${gInfo.ncbi}` : "", gInfo?.ensembl ? `Ensembl ${gInfo.ensembl}` : ""].filter(Boolean);
  root.append(h("div", { class: "stepper" }, h("a", { class: "back", href: address("genes", { tier: askOf(filter).tier }) }, icon("left"), "All genes hit")),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, `Gene ${sym}`),
      h("p", { class: "sub" }, [gInfo?.name ? upper(gInfo.name) : "", gInfo?.type, gInfo?.location, `On ${unique(all.map(transfer => transfer.chr)).join(", ")}`].filter(Boolean).join(" · ")),
      gInfo?.group ? h("p", { class: "sub small" }, gInfo.group) : null,
      idParts.length ? h("p", { class: "sub small" }, idParts.join(" · ")) : null),
    h("div", { class: "filters" }, levelChips(filter, at), donorChips(filter, at)), listHead(filter, { at, fixed: fixed_ }), insertionsTable(filter, { at, fixed: fixed_ }));
  return finish(`Gene ${name}`, root, "genes");
}

function viewGenome(route) {
  const filter = ofMap(filterFrom(route.query)), at = other => address("genome", askOf(ofMap(other))), rows = select(filter), root = h("div", { class: "stack" });
  root.append(subtabs("Location views", [[ANNOTATED ? "Genes & Hotspots" : "Hotspots", address("genes", askOf(filter)), false], ["Along the Chromosomes", address("genome", askOf(filter)), true]]),
    pageHead("Along the chromosomes", ["Where ", rows.length ? insertionTally(filter) : "no insertion", " lie in the genome. Point at a mark to see what it is, and click it for its reads."], levelMenu(filter, at)), mapFilters(filter, at));
  if (rows.length) root.append(genomeChart(rows, filter));
  root.append(h("section", { class: "stack-s", "aria-label": "The insertions drawn above" }, listHead(filter, { at }), insertionsTable(filter, { at, limit: 25 })));
  return finish("Along the chromosomes", root, "genome");
}
