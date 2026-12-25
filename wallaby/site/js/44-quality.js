// 44-quality: cohort and per-sample QC reports.

// ---------- How unlike the others a sample is ----------

const QC_KEYS = {
  sequenced: { log: true, floor: 0.2 }, alone: { log: true, floor: 0.45 }, viral_fraction: { log: true, floor: 0.35 }, duplication: { floor: 0.35 }, q30: { floor: 0.04 }, gc: { floor: 0.02 }, insert_peak: { floor: 0.08 },
};
let qcMemo = null;
function qcReport() {
  if (qcMemo?.samples === SAMPLES) return qcMemo.report;
  const report = {};
  for (const [key, options] of Object.entries(QC_KEYS)) {
    const values = SAMPLES.map(sample => sample[key]), odd = outliers(values, options);
    report[key] = { median: median(values.filter(finite)), odd: new Set([...odd].map(at => SAMPLES[at].name)) };
  }
  qcMemo = { samples: SAMPLES, report };
  return report;
}
const isOdd = (sample, key) => qcReport()[key].odd.has(sample.name);

const QC_COLUMNS = () => [
  { key: "sequenced", label: "Read pairs sequenced", format: number }, { key: "q30", label: "Bases at quality 30", term: "q30", format: percent }, { key: "duplication", label: "Duplication", term: "duplication", format: percent },
  { key: "gc", label: "GC", format: percent }, { key: "insert_peak", label: "Fragment length", term: "insert", format: value => (value == null ? "–" : `${number(value)} bases`) },
  { key: "viral_fraction", label: "Reads that reach a donor", term: "viral", format: fractionText, heading: "Reads that reach a donor, per million", cell: value => (value == null ? "–" : perMillion(value * 1e6)) }, { key: "alone", label: "Stray fragments", term: "alone", format: number },
];

function qcSummaryFacts(known, odd) {
  const rep = qcReport();
  const fragMed = rep.insert_peak.median;
  const medDepth = median(known.map(s => (SAMPLE_DEPTH.get(s.name) ?? sampleDepthX(s))?.x).filter(finite));
  return facts([
    { label: "Total sequenced", value: `${compact(sum(known, "sequenced"))} pairs`, note: `across ${plural(known.length, "sample")}` },
    { label: "Median pairs / sample", value: compact(rep.sequenced.median) },
    finite(medDepth) && medDepth > 0 ? { label: "Median depth", value: formatDepthX({ x: medDepth, exact: true }) } : null,
    { label: "Median Q30", value: percent(rep.q30.median) },
    { label: "Median duplication", value: percent(rep.duplication.median) },
    finite(fragMed) && fragMed > 0 ? { label: "Median fragment", value: `${number(Math.round(fragMed))} bases` } : null,
    { label: "Outlier samples", value: `${number(odd.length)} of ${number(known.length)}`, odd: odd.length > 0, note: odd.length ? "flagged with warning icon below" : "all within typical spread" },
  ]);
}

function viewQuality(route) {
  if (route.args[0]) return viewQualityOf(route);
  const known = SAMPLES.filter(sample => sample.sequenced !== undefined), odd = known.filter(sample => QC_COLUMNS().some(column => isOdd(sample, column.key))), root = h("div", { class: "stack" });
  root.append(subtabs("Samples views", [["Holdings & Cohort", address("samples"), false], ["Quality Control", qualityHref(), true]]),
    pageHead("Quality control", known.length ? `How good the reads of each sample are. ${known.length < 6 ? "" : odd.length ? `Figures with a sign are unlike those of most samples: ${listOf(odd.map(sample => sample.name), 4)}. ` : "No sample stands out from the others. "}Choose a sample for its full report.` : "No sample has been read yet."));
  if (!known.length) return finish("Quality control", root, "samples");
  if (known.length >= 2) root.append(qcSummaryFacts(known, odd));
  root.append(sortableTable([
    { key: "name", label: "Sample", render: sample => tipOn(h("a", { class: "main", href: qualityHref(sample.name) }, sample.name), () => sampleHoverLines(sample)), value: sample => sample.name },
    ...(HAS_DEPTH ? [{ key: "depth", label: "Depth", numeric: true, render: sample => formatDepthX(sample) || "–", value: sample => SAMPLE_DEPTH.get(sample.name)?.x ?? -1 }] : []),
    ...QC_COLUMNS().map(column => { const show = column.cell ?? column.format; return { key: column.key, label: column.heading ?? column.label, numeric: true, value: sample => sample[column.key] ?? -1,
      render: sample => (isOdd(sample, column.key) ? h("span", { class: "oddone", title: `Unlike most samples, whose median is ${show(qcReport()[column.key].median)}` }, icon("warn"), show(sample[column.key])) : show(sample[column.key])) }; }),
  ], known, { id: "quality", limit: 60, rowHref: sample => qualityHref(sample.name), label: "Quality figures of every sample" }));
  if (known.length >= 6) root.append(chart("qc", "The samples side by side", { hint: "One bar for each sample; one in colour is unlike most of the others.", draw: host => qcStrip(host, known), table: () => qcTable(known) }));
  root.append(h("div", { class: "folds" }, fold("What these figures mean", () => h("dl", { class: "words" }, ["q30", "duplication", "insert", "viral", "alone"].flatMap(key => [h("dt", null, GLOSSARY[key][0]), h("dd", null, GLOSSARY[key][1])])), { id: "qc-words" })));
  return finish("Quality control", root, "samples");
}

function viewQualityOf(route) {
  const sample = BY_SAMPLE.get(route.args[0]);
  if (!sample) return notFound("There is no such sample", `No sample is called ${route.args[0]} in these results.`, h("a", { href: qualityHref() }, "Quality of all samples"), "samples");
  const name = sample.name, root = h("div", { class: "stack" }), fact = (key, note) => { const column = QC_COLUMNS().find(each => each.key === key); return { label: column.label, term: column.term, value: sample[key] == null ? null : column.format(sample[key]), odd: isOdd(sample, key), note: isOdd(sample, key) ? `unlike most samples (median ${column.format(qcReport()[key].median)})` : note }; };
  fillNode(root, [sampleSteps(sample, qualityHref, qualityHref(), "All samples"), h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, `Quality control of ${name}`), h("p", { class: "sub" }, formatDepthX(sample) ? `${formatDepthX(sample)} WGS · ` : null, h("a", { href: sampleHref(name) }, "What this sample holds"))), stageNotice(sample)]);
  if (sample.sequenced === undefined) return finish(`Quality of ${name}`, root, "quality");

  const kept = sample.trimmed != null && sample.sequenced ? `${number(sample.trimmed)} left after trimming (${percent(sample.trimmed / sample.sequenced)})` : "";
  const dx = SAMPLE_DEPTH.get(name) ?? sampleDepthX(sample);
  root.append(block("The reads as sequenced", { id: "fastq" }, facts([dx ? { label: "WGS depth", value: formatDepthX(dx), note: dx.exact ? "read length × sequenced pairs / genome" : "estimated from metadata" } : null, fact("sequenced", kept), fact("q30", "higher is better"), fact("duplication", "copies of the same fragment"), fact("gc", "about 41% in the human genome"), fact("insert_peak", "the most common length"),
    { label: "Adapters cut from", value: sample.adapter_trimmed != null ? plural(sample.adapter_trimmed, "pair") : null }, { label: "Downloaded", value: sample.input_gb ? size(sample.input_gb) : null, note: sample.accession }]),
    sample.quality?.length ? qualityCurves(sample) : null));

  const donorsCount = SAMPLE_READS.get(name)?.size ?? 0;
  root.append(block("Reads mapped to the donor", { id: "to-donor" }, facts([fact("viral_fraction", `${plural(sample.donor_pairs ?? 0, "pair")}`), MULTI ? { label: "Donors with reads", value: number(donorsCount), note: `of ${number(CONTIGS.length)} searched for` } : null])), ...depthCharts(sample));

  root.append(block(`Reads mapped to ${HOST()}`, { id: "to-human" }, facts([
    { label: "Read pairs that cross", term: "crossing", value: number(sample.crossing), note: "one side on each genome" }, { label: "Chimeric reads", term: "chimeric", value: number(sample.split), note: "before places are called" },
    fact("alone", "the background noise"), { label: "Places where they gather", value: number(sample.loci), note: "with enough reads to look at" },
    { label: "Putative insertions", value: tally({ sample: name }), note: tierWords({}) }])));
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
    return chart(`depth-${at}`, `Read depth along ${sLabel}`, { level: "h3", hint: `${reads ? plural(reads.reads, "read") : "Only short matches"}${joins.length ? `; ${plural(joins.length, "join")} of this sample marked` : ""}`,
      actions: h("a", { class: "btn", href: donorHref(contig.name, { sample: sample.name }) }, "This donor"), legend: joins.length ? levelLegend() : undefined,
      draw: host => donorTrack(host, { junctions: joins.length ? joins : null, depth: { bin: depth.bin, mean }, lanes: 4, depthLabel: "mean depth", contig, aria: `Depth of the reads of ${sample.name} along ${sLabel}, with its genes${joins.length ? " and the joins of its insertions" : ""}.` }),
      table: () => ({ head: ["Bases", "Mean depth"], rows: mean.map((value, bin) => [`${number(bin * depth.bin + 1)}–${number(Math.min(contig.length, (bin + 1) * depth.bin))}`, value]) }) });
  };
  const first = rows.slice(0, 2).map(draw), rest = rows.slice(2);
  return rest.length ? [...first, h("div", { class: "folds" }, fold(`Read depth along ${plural(rest.length, "more donor")}`, () => h("div", { class: "stack" }, rest.slice(0, 12).map((row, at) => draw(row, at + 2)), rest.length > 12 ? h("p", { class: "note" }, `And ${listOf(rest.slice(12).map(row => donorShortLabel(row.contig.name, 26)), 20)}, on their own pages.`) : null), { id: "more-depth", hint: listOf(rest.map(row => donorShortLabel(row.contig.name, 26)), 4) }))] : first;
}

// Mean quality along each read, before and after trimming
function qualityCurves(sample) {
  const reads = [1, 2].map(mate => ({ mate, lines: sample.quality.filter(line => line.mate === mate) })).filter(each => each.lines.length), trimmed = sample.quality.some(line => line.trimmed);
  return chart("curves", "Quality along the read", { level: "h3", hint: `The mean quality of each base from the first to the last${trimmed ? ", dark after trimming and pale before" : ""}. Above 30 is good.`,
    draw: host => { host.replaceChildren(h("div", { class: "two" }, reads.map(({ mate, lines }) => { const half = h("div"); later(() => drawCurve(half, mate, lines, trimmed)); return half; }))); },
    table: () => ({ head: ["Base", ...reads.flatMap(({ mate, lines }) => lines.map(line => `R${mate}${trimmed ? (line.trimmed ? ", trimmed" : ", as sequenced") : ""}`))], rows: (reads[0]?.lines[0]?.points ?? []).filter((_, at) => at % 5 === 0).map(([base]) => [String(base), ...reads.flatMap(({ lines }) => lines.map(line => line.points.find(point => point[0] === base)?.[1] ?? "–"))]) }) });
}
function drawCurve(host, mate, lines, trimmed) {
  const width = widthOf(host), left = 26, right = width - 6, last = top(lines.flatMap(line => line.points.map(point => point[0]))), lowest = Math.min(20, least(lines.flatMap(line => line.points.map(point => point[1]))));
  const x = position => left + (position - 1) / Math.max(1, last - 1) * (right - left), y = quality => 164 - (quality - lowest) / (41 - lowest) * 130;
  const svg = s("svg", { class: "chart", width, height: 196, viewBox: `0 0 ${width} 196`, role: "img", "aria-label": `Mean quality of R${mate} along its ${last} bases.` });
  svg.append(s("text", { x: left, y: 14, class: "strong" }, `R${mate}`));
  for (const tick of [20, 30, 40]) svg.append(s("line", { class: "grid", x1: left, x2: right, y1: y(tick), y2: y(tick) }), s("text", { x: left - 6, y: y(tick) + 4, "text-anchor": "end", class: "num" }, String(tick)));
  for (const { trimmed: after, points } of [...lines].sort((a, b) => a.trimmed - b.trimmed)) svg.append(s("path", { d: `M${points.map(([position, quality]) => `${x(position)} ${y(quality)}`).join("L")}`, fill: "none", stroke: after || !trimmed ? "var(--ink)" : "var(--edge)", "stroke-width": 2, "stroke-linejoin": "round" }));
  svg.append(s("text", { x: left, y: 188 }, "base 1"), s("text", { x: right, y: 188, "text-anchor": "end" }, `base ${number(last)}`));
  svg.addEventListener("pointermove", event => {
    const position = 1 + clamp((event.clientX - svg.getBoundingClientRect().left - left) / (right - left), 0, 1) * (last - 1);
    showTip(event.clientX, event.clientY, lines.map(line => { const [base, quality] = line.points.reduce((best, point) => (Math.abs(point[0] - position) < Math.abs(best[0] - position) ? point : best)); return `Quality ${quality} at base ${base}${trimmed ? (line.trimmed ? ", after trimming" : ", before") : ""}`; }));
  });
  svg.addEventListener("pointerleave", hideTip);
  host.replaceChildren(svg);
}
