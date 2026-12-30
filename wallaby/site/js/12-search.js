// 12-search: the search box of the top bar: anything the page knows by name. A number shown beside a match is the number of rows its page lists.

function searchAll(text) {
  const query = text.trim().toLowerCase().replaceAll(",", "");
  if (!query) return [];
  const found = [], add = (kind, label, sub, href, score, count_) => found.push({ kind, label, sub, href, score, count: count_ });
  const fastSaid = (mainN, allN, none) => (mainN > 0 ? { count: mainN, sub: `${number(mainN)} ${insertionWord(mainN)}`, tier: "" } : allN > 0 ? { count: allN, sub: V4_SCHEMA ? `${plural(allN, "call")} outside Pass` : `${plural(allN, "place")} with weaker evidence`, tier: "all" } : { count: undefined, sub: none, tier: "" });
  const near = item => `${donorShortLabel(item.v.donor, 20)}, ${evTag(item.v)}${item.v.genes.length ? `, in ${item.v.genes[0]}` : ""}`;

  const area = parseRegion(query);
  if (area) {
    const pool = BY_CHR.get(area.chr) ?? TRANSFERS;
    for (const transfer of pool.filter(each => overlaps(each, area, 1500)).slice(0, 5)) add("Insertion", transfer.v.locusText, near(transfer), insertionHref(transfer), 0);
    if (!found.length) add("Place", area.stop > area.start ? region(area.chr, area.start, area.stop) : `${area.chr}:${number(area.start)}`, "no insertion here", listHref({ region: `${area.chr}:${area.start}-${area.stop}`, tier: "all" }), 5);
  }
  const chrHit = CHROM.has(query) ? query : [...CHROM.keys()].find(k => k.toLowerCase() === query);
  if (chrHit) {
    const hits = BY_CHR.get(chrHit) ?? [], all = fastSaid(count({ chr: chrHit }), hits.length, "no insertion");
    add("Chromosome", chrHit, all.sub, listHref({ chr: chrHit, tier: all.tier }), 0, all.count);
  }
  const id = /^#?(\d+)$/.exec(query);
  if (id && BY_ID.has(Number(id[1]))) { const transfer = BY_ID.get(Number(id[1])); add("Locus ID", `${transfer.id}: ${transfer.v.locusText}`, near(transfer), insertionHref(transfer), 1); }
  for (const sample of SAMPLES) {
    const name = sample.name.toLowerCase(), accession = (sample.accession ?? "").toLowerCase(), study = (sample.study ?? "").toLowerCase(), cellLine = (sample.cell_line ?? "").toLowerCase();
    if (!name.includes(query) && !accession.includes(query) && !study.includes(query) && !cellLine.includes(query)) continue;
    const all = fastSaid(SAMPLE_MAIN_COUNTS.get(sample.name) ?? 0, bySample.get(sample.name)?.length ?? 0, stageOf(sample) === "done" ? "no insertion" : stageWord(stageOf(sample)));
    add("Sample", sample.name, sample.cell_line ? `${sample.cell_line} · ${all.sub}` : all.sub, address(`sample/${encodeURIComponent(sample.name)}`, scopeOf(tidy({ tier: all.tier }))), name.startsWith(query) ? 1 : study === query ? 2 : 3, all.count);
  }
  if (MULTI) {
    for (const entry of FAMILY_COUNTS.values()) {
      const famLower = entry.family.toLowerCase();
      if (!famLower.includes(query)) continue;
      const all = fastSaid(entry.main, entry.all, "no insertion");
      add("Family", entry.family, all.sub, listHref({ family: entry.family, tier: all.tier }), famLower === query ? 0 : famLower.startsWith(query) ? 1 : 2, all.count);
    }
  }
  let donorMatches = 0;
  for (const contig of CONTIGS) {
    const label = contig.label.toLowerCase(), common = donorCommonName(contig.name).toLowerCase();
    if (!label.includes(query) && !contig.id.toLowerCase().includes(query) && !contig.name.toLowerCase().includes(query) && !common.includes(query)) continue;
    const mainN = MULTI ? (DONOR_MAIN_COUNTS.get(contig.name) ?? 0) : MAIN_TOTAL;
    const allN = MULTI ? (byDonor.get(contig.name)?.length ?? 0) : TRANSFERS.length;
    const all = fastSaid(mainN, allN, READS.get(contig.name)?.size ? "reads, but no insertion" : "not found in these samples");
    const score = label === query ? 0 : label.startsWith(query) ? 1 : common.includes(query) ? 2 : 3;
    add("Donor", donorShortLabel(contig.name, 44), all.sub, donorHref(contig.name, scopeOf(tidy({ tier: all.tier }))), score, all.count);
    if (++donorMatches > 400) break;
  }
  let geneMatches = 0;
  for (const [up, hits] of BY_GENE) {
    if (!up.toLowerCase().includes(query)) continue;
    const gene = hits[0].v.genes.find(g => g.toUpperCase() === up) ?? up;
    const all = fastSaid(GENE_MAIN_COUNTS.get(up) ?? 0, hits.length, "");
    add("Gene", gene, all.sub, geneHref(gene, scopeOf(tidy({ tier: all.tier }))), up.toLowerCase() === query ? 0 : up.toLowerCase().startsWith(query) ? 1 : 3, all.count);
    if (++geneMatches > 400) break; // a single letter finds nearly everything: enough to choose the best ten from
  }
  return found.sort((a, b) => a.score - b.score || (b.count ?? 0) - (a.count ?? 0)).slice(0, 10);
}
