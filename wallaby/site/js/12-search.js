// 12-search: the search box of the top bar: anything the page knows by name. A number shown beside a match is the number of rows its page lists.

function searchAll(text) {
  const query = text.trim().toLowerCase().replaceAll(",", "");
  if (!query) return [];
  const found = [], add = (kind, label, sub, href, score, count_) => found.push({ kind, label, sub, href, score, count: count_ });
  // what is said of a name: its rows at the level the lists open with, or, when it has none there, at every level
  const rows = filter => { const main = count(filter); return main ? { count: main, text: `${number(main)} ${insertionWord(main)}`, tier: "" } : { count: count({ ...filter, tier: "all" }), text: `${plural(count({ ...filter, tier: "all" }), "place")} with weaker evidence`, tier: "all" }; };
  const said = (filter, none) => { const all = rows(filter); return all.count ? { ...all, sub: all.text } : { count: undefined, sub: none, tier: "" }; };
  const near = item => `${donorShortLabel(item.v.donor, 20)}, ${tierWord(item.v.tier)}${item.v.genes.length ? `, in ${item.v.genes[0]}` : ""}`;

  const area = parseRegion(query);
  if (area) {
    for (const transfer of TRANSFERS.filter(each => overlaps(each, area, 1500)).slice(0, 5)) add("Insertion", transfer.v.locusText, near(transfer), insertionHref(transfer), 0);
    if (!found.length) add("Place", `${area.chr}:${number(area.start)}`, "no insertion here", listHref({ region: `${area.chr}:${area.start}-${area.stop}`, tier: "all" }), 5);
  }
  const id = /^#?(\d+)$/.exec(query);
  if (id && BY_ID.has(Number(id[1]))) { const transfer = BY_ID.get(Number(id[1])); add("Locus ID", `${transfer.id}: ${transfer.v.locusText}`, near(transfer), insertionHref(transfer), 1); }
  for (const sample of SAMPLES) {
    const name = sample.name.toLowerCase(), accession = (sample.accession ?? "").toLowerCase();
    if (!name.includes(query) && !accession.includes(query)) continue;
    const all = said({ sample: sample.name }, stageOf(sample) === "done" ? "no insertion" : stageOf(sample));
    add("Sample", sample.name, all.sub, address(`sample/${encodeURIComponent(sample.name)}`, { tier: all.tier }), name.startsWith(query) ? 1 : 3, all.count);
  }
  for (const contig of CONTIGS) {
    const label = contig.label.toLowerCase();
    if (!label.includes(query) && !contig.id.toLowerCase().includes(query) && !contig.name.toLowerCase().includes(query)) continue;
    const all = said({ donor: MULTI ? [contig.name] : [] }, READS.get(contig.name)?.size ? "reads, but no insertion" : "not found in these samples");
    add("Donor", donorShortLabel(contig.name, 44), all.sub, donorHref(contig.name, { tier: all.tier }), label === query ? 0 : label.startsWith(query) ? 1 : 3, all.count);
  }
  const genes = new Set(TRANSFERS.flatMap(transfer => transfer.v.genes));
  for (const gene of genes) {
    const name = gene.toLowerCase();
    if (!name.includes(query)) continue;
    const all = said({ gene }, "");
    add("Gene", gene, all.sub, geneHref(gene, { tier: all.tier }), name === query ? 0 : name.startsWith(query) ? 1 : 3, all.count);
    if (found.length > 400) break; // a single letter finds nearly everything: enough to choose the best ten from
  }
  return found.sort((a, b) => a.score - b.score || (b.count ?? 0) - (a.count ?? 0)).slice(0, 10);
}
