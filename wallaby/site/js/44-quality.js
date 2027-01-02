// 44-quality: cohort and per-sample QC reports.

// ---------- How unlike the others a sample is ----------

const QC_KEYS = {
  sequenced: { log: true, floor: 0.2 }, alone: { log: true, floor: 0.45 }, viral_fraction: { log: true, floor: 0.35 }, duplication: { floor: 0.35 }, q30: { floor: 0.04 }, gc: { floor: 0.02 }, insert_peak: { floor: 0.08 },
};
let qcMemo = null;
const SR_ONLY_QC = new Set(["alone", "q30", "duplication", "gc", "insert_peak"]);
function qcReport() {
  if (qcMemo?.samples === SAMPLES) return qcMemo.report;
  const report = {};
  for (const [key, options] of Object.entries(QC_KEYS)) {
    const values = SAMPLES.map(sample => ((key === "viral_fraction" && isUnscreenedLr(sample)) || (SR_ONLY_QC.has(key) && isLrSample(sample)) ? null : sample[key])), odd = outliers(values, options);
    report[key] = { median: median(values.filter(finite)), odd: new Set([...odd].map(at => SAMPLES[at].name)) };
  }
  qcMemo = { samples: SAMPLES, report };
  return report;
}
const isOdd = (sample, key) => qcReport()[key].odd.has(sample.name);

const QC_COLUMNS = () => [
  { key: "sequenced", label: HAS_MODALITIES ? "Total reads / pairs" : "Total pairs", tip: HAS_MODALITIES ? "Q20 long reads or sequenced short-read pairs" : "Total sequenced read pairs", format: number }, { key: "q30", label: "Q30", term: "q30", tip: GLOSSARY.q30, format: percent }, { key: "duplication", label: "Dup", term: "duplication", tip: GLOSSARY.duplication, format: percent },
  { key: "gc", label: "GC", tip: "GC base fraction (~41% in human DNA)", format: percent }, { key: "insert_peak", label: "Insert", term: "insert", tip: GLOSSARY.insert, format: value => (value == null ? "–" : `${number(value)} bp`) },
  { key: "viral_fraction", label: rpmLabel(), term: "viral", tip: SCREEN?.cells ? ["Donor DNA in sample (≥30 bp reads / M sequenced pairs)", "Outlier check uses all-pair donor fraction (incl. 20–29 bp)."] : GLOSSARY.viral, format: fractionText, cell: value => (value == null ? "–" : perMillion(value * 1e6)) }, { key: "alone", label: "Stray hits", term: "alone", tip: GLOSSARY.alone, format: number },
];

function qcSummaryFacts(known, odd) {
  const rep = qcReport();
  const fragMed = rep.insert_peak.median;
  const dxs = known.map(s => SAMPLE_DEPTH.get(s.name) ?? sampleDepthX(s)), medDepth = median(dxs.map(d => d?.x).filter(finite));
  return facts([
    { label: "Total sequenced", value: `${compact(sum(known, "sequenced"))} ${HAS_MODALITIES ? "reads / pairs" : "pairs"}`, note: plural(known.length, "sample") },
    { label: HAS_MODALITIES ? "Median / sample" : "Median pairs / sample", value: compact(rep.sequenced.median) },
    finite(medDepth) && medDepth > 0 ? { label: "Median depth", value: formatDepthX({ x: medDepth, exact: dxs.every(d => d?.exact) }) } : null,
    { label: "Median Q30", value: percent(rep.q30.median) },
    { label: "Median duplication", value: percent(rep.duplication.median) },
    finite(fragMed) && fragMed > 0 ? { label: "Median fragment", value: `${number(Math.round(fragMed))} bp` } : null,
    { label: "Outlier samples", value: `${number(odd.length)} of ${number(known.length)}`, odd: odd.length > 0, note: odd.length ? "flagged below" : "within typical spread" },
  ]);
}

function viewQuality(route) {
  if (route.args[0]) return viewQualityOf(route);
  const cols = QC_COLUMNS(), known = SAMPLES.filter(sample => sample.sequenced !== undefined), odd = known.filter(sample => cols.some(column => isOdd(sample, column.key))), root = h("div.stack");
  root.append(subtabs("Samples views", [["Holdings & Cohort", address("samples"), false], ["Quality Control", qualityHref(), true]]),
    pageHead("Quality control", known.length ? `${plural(known.length, "sample")}${known.length < 6 ? "" : odd.length ? ` · ${plural(odd.length, "outlier")} flagged` : " · no outliers"}` : "No samples read yet."));
  if (!known.length) return finish("Quality control", root, "samples");
  if (known.length >= 2) root.append(qcSummaryFacts(known, odd));
  root.append(sortableTable([
    { key: "name", label: "Sample", render: sample => tipOn(h("a.main", { href: qualityHref(sample.name) }, sample.name), () => sampleHoverLines(sample)), value: sample => sample.name },
    ...depthCol(),
    ...(HAS_SENTINEL ? [{ key: "sentinel", label: "Background", tip: "Background species & reagent-kit DNA (kitome) screen", render: sample => { const sb = sentinelBadge(sample); return sb ? tipOn(h("small", { class: `dtag ${sb.cls}`, tabindex: "0" }, sb.label), sb.tip) : "–"; }, value: sample => ({ kitome_high: 3, kitome_mod: 2, flora: 1, clean: 0 })[sample.sentinel?.status] ?? -1 }] : []),
    ...cols.map(column => { const isR = column.key === "viral_fraction", sr = isR && SCREEN?.cells, show = column.cell ?? column.format, txt = s => (isR ? rpmPair(s)[0] : show(s[column.key])); return { key: column.key, label: column.label, tip: column.tip, numeric: true, value: s => (isR ? rpmPair(s)[1] : s[column.key] ?? -1),
      render: s => (isOdd(s, column.key) ? h("span.oddone", { title: `${sr ? "Strong RPM shown; unlike" : "Unlike"} most samples, whose ${sr ? "all-pair " : ""}median is ${show(qcReport()[column.key].median)}` }, icon("warn"), txt(s)) : txt(s)) }; }),
  ], known, { id: "quality", limit: 60, rowHref: sample => qualityHref(sample.name), label: "Quality figures of every sample" }));
  if (known.length >= 6) root.append(chart("qc", "The samples side by side", { hint: tipQ("colored = outlier", "One bar per sample; highlighted bars lie >4 MAD from the median."), draw: host => qcStrip(host, known), table: () => qcTable(known) }));
  root.append(h("div.folds", fold("What these figures mean", () => h("dl.words", ["q30", "duplication", "insert", "viral", "alone"].flatMap(key => [h("dt", GLOSSARY[key][0]), h("dd", GLOSSARY[key][1])])), { id: "qc-words" })));
  return finish("Quality control", root, "samples");
}

function viewQualityOf(route) {
  const sample = BY_SAMPLE.get(route.args[0]);
  if (!sample) return notFound("There is no such sample", `No sample is called ${route.args[0]} in these results.`, h("a", { href: qualityHref() }, "Quality of all samples"), "samples");
  const name = sample.name, cols = QC_COLUMNS(), root = h("div.stack"), fact = (key, note) => { const column = cols.find(each => each.key === key); return { label: column.label, term: column.term, value: sample[key] == null ? null : column.format(sample[key]), odd: isOdd(sample, key), note: isOdd(sample, key) ? `unlike most samples (median ${column.format(qcReport()[key].median)})` : note }; };
  fillNode(root, [sampleSteps(sample, qualityHref, qualityHref(), "All samples"), h("div.title", viewTitle("Quality control of ", hTip(name, () => sampleHoverLines(sample))), h("p.sub", formatDepthX(sample) ? `${formatDepthX(sample)} WGS · ` : null, h("a", { href: sampleHref(name) }, "Sample overview"))), stageNotice(sample)]);
  if (sample.sequenced === undefined) return finish(`Quality of ${name}`, root, "samples");

  const lr = isLrSample(sample), u = lr ? "read" : "pair", kept = sample.trimmed != null && sample.sequenced ? `${number(sample.trimmed)} after trimming (${percent(sample.trimmed / sample.sequenced)})` : "";
  const dx = SAMPLE_DEPTH.get(name) ?? sampleDepthX(sample);
  root.append(block("Sequencing", { id: "fastq" }, facts([dx ? { label: "WGS depth", value: formatDepthX(dx), note: dx.exact ? `read len × ${u}s / genome` : "from metadata" } : null, { ...fact("sequenced", kept), label: `Total ${u}s` }, fact("q30", ""), fact("duplication", ""), fact("gc", "~41% human"), fact("insert_peak", "peak length"),
    { label: "Adapters trimmed", value: sample.adapter_trimmed != null ? plural(sample.adapter_trimmed, u) : null }, { label: "Downloaded", value: sample.input_gb ? size(sample.input_gb) : null, note: sample.accession }]),
    sample.quality?.length ? qualityCurves(sample) : null));

  const donorsCount = SAMPLE_READS.get(name)?.size ?? 0, sr = SCREEN?.cells ? sampleStrongRpm(sample) : null, unscrLr = isUnscreenedLr(sample), scrLr = isLrSample(sample) && !unscrLr;
  const lrUnm = sample.longread_summary?.donor_screen_unmapped ?? 0;
  const allD = unscrLr ? { label: `All donor ${u}s`, value: "n/a (LR direct)", note: "direct hg38 alignment" } : { ...fact("viral_fraction", plural(sample.donor_pairs ?? 0, u)), label: `All donor ${u}s` };
  if (!unscrLr && allD.odd) allD.note = `all-${u} outlier (${allD.note.slice(allD.note.indexOf("median"))})`;
  const rpmFact = scrLr
    ? { label: "Screened donor RPM", term: "rpm", value: sample.donor_pairs && sample.viral_fraction != null ? perMillion(sample.viral_fraction * 1e6, sample.donor_pairs) : "0", note: `clip/SA/unmapped pre-screen${lrUnm ? ` · ${number(lrUnm)} unmapped` : ""}` }
    : sr ? { label: "Strong donor RPM", term: "rpm", value: unscrLr ? "n/a (LR direct)" : sr.reads ? perMillion(sr.rpm, sr.reads) : "0", note: unscrLr ? "not k-mer screened" : `${plural(sr.reads, "read")} ≥30 bp / M` } : null;
  root.append(block("Donor reads", { id: "to-donor" }, facts([rpmFact, allD, MULTI ? { label: "Donors with reads", value: number(donorsCount), note: `of ${number(CONTIGS.length)}` } : null])), ...depthCharts(sample));
  const lrBlk = lrFactsBlock(sample); if (lrBlk) root.append(lrBlk);

  const mC = count({ sample: name }), aC = count({ sample: name, tier: "all" });
  root.append(block("Host alignment", { id: "to-human" }, facts([
    { label: "Crossing pairs", term: "crossing", value: number(sample.crossing) }, { label: "Chimeric reads", term: "chimeric", value: number(sample.split), note: "pre-calling" },
    fact("alone", "stray hits"), { label: "Candidate loci", value: number(sample.loci) },
    { label: "Putative insertions", value: tally({ sample: name }), note: aC > mC ? `${tierWords({})} · ${number(aC)} total` : tierWords({}) }])));
  const senBlk = sentinelBlock(sample);
  if (senBlk) root.append(senBlk);
  return finish(`Quality of ${name}`, root, "samples");
}

// Donor read-depth tracks with insertion joins marked
function depthCharts(sample) {
  const depth = sample.donor_depth;
  if (!depth) return [];
  const mineByDonor = new Map();
  for (const transfer of select({ sample: sample.name })) {
    let bucket = mineByDonor.get(transfer.v.donor);
    if (!bucket) { bucket = []; mineByDonor.set(transfer.v.donor, bucket); }
    bucket.push(transfer);
  }
  const joinsOn = contig => (mineByDonor.get(contig.name) ?? []).flatMap(transfer => {
    const own = transfer.v.own.get(sample.name)?.breakpoint, join = own?.donor != null && transfer.v.joins.find(each => each.donor === own.donor);
    return own?.donor != null ? [{ pos: own.donor, tier: transfer.v.tier, flank: join?.flank, orientation: join?.orientation, contig: contig.name, transfer: transfer.id, fragments: join?.fragments }] : [];
  });
  const dMap = DEPTH_BY_SAMPLE.get(sample.name), sReads = SAMPLE_READS.get(sample.name);
  const candidates = MULTI ? [...new Set([...(dMap?.keys() ?? []), ...mineByDonor.keys()])].map(name => CONTIG.get(name)).filter(Boolean) : CONTIGS;
  const rows = candidates.map(contig => ({ contig, reads: sReads?.get(contig.name), mean: (dMap?.get(contig.name) ?? (MULTI ? null : depth))?.mean ?? [], joins: joinsOn(contig) }))
    .filter(row => row.mean.length && (row.reads || row.joins.length)).sort((a, b) => b.joins.length - a.joins.length || (b.reads?.per_million ?? 0) - (a.reads?.per_million ?? 0));
  const draw = ({ contig, reads, mean, joins }, at) => {
    const sLabel = donorShortLabel(contig.name, 32);
    return chart(`depth-${at}`, `Read depth along ${sLabel}`, { level: "h3", hint: `${reads ? plural(reads.reads, "read") : "Short matches"}${joins.length ? ` · ${plural(joins.length, "join")} marked` : ""}`,
      actions: h("a.btn", { href: donorHref(contig.name, { sample: sample.name }) }, "This donor"), legend: joins.length ? levelLegend() : undefined,
      draw: host => donorTrack(host, { junctions: joins.length ? joins : null, depth: { bin: depth.bin, mean }, lanes: 4, depthLabel: "mean depth", contig, aria: `Read depth of ${sample.name} along ${sLabel} with genes${joins.length ? " and insertion joins" : ""}.` }),
      table: () => ({ head: ["Bases", "Mean depth"], rows: mean.map((value, bin) => [`${number(bin * depth.bin + 1)}–${number(Math.min(contig.length, (bin + 1) * depth.bin))}`, value]) }) });
  };
  const first = rows.slice(0, 2).map(draw), rest = rows.slice(2);
  return rest.length ? [...first, h("div.folds", fold(`Read depth along ${plural(rest.length, "more donor")}`, () => h("div.stack", rest.slice(0, 12).map((row, at) => draw(row, at + 2)), rest.length > 12 ? pNote(tipQ(`+${number(rest.length - 12)} more donors`, listOf(rest.slice(12).map(row => donorShortLabel(row.contig.name, 26)), 20))) : null), { id: "more-depth", hint: listOf(rest.map(row => donorShortLabel(row.contig.name, 26)), 4) }))] : first;
}

// Mean quality along each read, before and after trimming
function qualityCurves(sample) {
  const reads = [1, 2].map(mate => ({ mate, lines: sample.quality.filter(line => line.mate === mate) })).filter(each => each.lines.length), trimmed = sample.quality.some(line => line.trimmed);
  return chart("curves", "Quality along the read", { level: "h3", hint: tipQ(trimmed ? "Dark = trimmed · Q≥30 good" : "Mean Q · Q≥30 good", `Mean base quality per cycle${trimmed ? " (dark after trimming, pale before)" : ""}. Above 30 is <1 error in 1,000 bases.`),
    draw: host => { host.replaceChildren(h("div.two", reads.map(({ mate, lines }) => { const half = h("div"); later(() => drawCurve(half, mate, lines, trimmed)); return half; }))); },
    table: () => ({ head: ["Base", ...reads.flatMap(({ mate, lines }) => lines.map(line => `R${mate}${trimmed ? (line.trimmed ? ", trimmed" : ", as sequenced") : ""}`))], rows: (reads[0]?.lines[0]?.points ?? []).filter((_, at) => at % 5 === 0).map(([base]) => [String(base), ...reads.flatMap(({ lines }) => lines.map(line => line.points.find(point => point[0] === base)?.[1] ?? "–"))]) }) });
}
function drawCurve(host, mate, lines, trimmed) {
  lines = lines.filter(l => l.points?.length);
  if (!lines.length) return;
  const width = widthOf(host), left = 26, right = width - 6, last = top(lines.flatMap(line => line.points.map(point => point[0]))), lowest = Math.min(20, least(lines.flatMap(line => line.points.map(point => point[1]))));
  const x = position => left + (position - 1) / Math.max(1, last - 1) * (right - left), y = quality => 164 - (quality - lowest) / (41 - lowest) * 130;
  const svg = chartSvg(width, 196, { role: "img", "aria-label": `Mean quality of R${mate} along its ${last} bases.` });
  svg.append(s("text.strong", { x: left, y: 14 }, `R${mate}`), sNum(right, 14, "Phred Q", { "text-anchor": "end", style: { fill: "var(--ink-3)" } }));
  for (const tick of [20, 30, 40]) svg.append(s("line.grid", { x1: left, x2: right, y1: y(tick), y2: y(tick) }), sNum(left - 6, y(tick) + 4, String(tick), { "text-anchor": "end" }));
  for (const { trimmed: after, points } of [...lines].sort((a, b) => a.trimmed - b.trimmed)) svg.append(s("path", { d: `M${points.map(([position, quality]) => `${x(position)} ${y(quality)}`).join("L")}`, fill: "none", stroke: after || !trimmed ? "var(--ink)" : "var(--edge)", "stroke-width": 2, "stroke-linejoin": "round" }));
  svg.append(sText(left, 188, "base 1"), sText(right, 188, `base ${number(last)}`, { "text-anchor": "end" }));
  svg.addEventListener("pointermove", event => {
    const box = svg.getBoundingClientRect(), position = 1 + clamp(((event.clientX - box.left) * width / Math.max(1, box.width) - left) / (right - left), 0, 1) * (last - 1);
    showTip(event.clientX, event.clientY, lines.map(line => { const [base, quality] = line.points.reduce((best, point) => (Math.abs(point[0] - position) < Math.abs(best[0] - position) ? point : best)); return `Quality ${quality} at base ${base}${trimmed ? (line.trimmed ? ", after trimming" : ", before") : ""}`; }));
  });
  svg.addEventListener("pointerleave", hideTip);
  host.replaceChildren(svg);
}
