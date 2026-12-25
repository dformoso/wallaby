// 43-samples: what each sample holds, which insertions samples share, and one sample in full.

const ofPage = filter => tidy({ tier: filter.tier, kind: filter.kind, donor: filter.donor, group: filter.group, age: filter.age }); // what a page of totals can be asked

function sampleGroupBar(filter, at) {
  if (!HAS_SAMPLE_GROUPS) return null;
  const f = tidy(filter), rest = without(f, "group"), present = SAMPLE_GROUPS.filter(g => SAMPLES.some(s => SAMPLE_GROUP.get(s.name) === g.key) || f.group === g.key);
  const gChip = (t, k, n, m = null) => h("a", { class: "chip", href: at({ ...rest, group: k }), "aria-current": f.group === k ? "true" : undefined }, m, t, h("small", null, number(n)));
  return h("div", { class: "choice", role: "group", "aria-label": "Sample group" }, h("span", { class: "label" }, "Sample group"),
    gChip("All", "", SAMPLES.length),
    present.some(g => g.role === "control") && present.some(g => g.role === "cohort") ? gChip("Cohort only", "cohort", SAMPLES.filter(s => sampleGroupMatches(SAMPLE_GROUP.get(s.name) ?? "", "cohort")).length) : null,
    present.map(g => gChip(g.label, g.key, SAMPLES.filter(s => SAMPLE_GROUP.get(s.name) === g.key).length, h("i", { class: `kdot ${g.cls}`, "aria-hidden": "true" }))));
}

function sampleAgeChips(filter, at) {
  if (!HAS_AGES) return null;
  const f = tidy(filter), rest = without(f, "age");
  const hasUnknown = SAMPLES.some(sample => SAMPLE_AGE.get(sample.name) == null);
  const standardKeys = [...AGE_GROUPS.map(g => g.key), ...(hasUnknown ? ["unknown"] : [])];
  const keys = f.age && !standardKeys.includes(f.age) ? [...standardKeys, f.age] : standardKeys;
  const labelOf = k => AGE_GROUPS.find(g => g.key === k)?.label ?? (k === "unknown" ? "No age" : k === "known" ? "With age" : `${k.replace("-", "–")}y`);
  const sChip = (text, key, cnt) => h("a", { class: "chip", href: at({ ...rest, age: key }), "aria-current": f.age === key ? "true" : undefined }, text, h("small", null, number(cnt)));
  return h("div", { class: "choice", role: "group", "aria-label": "Donor age" }, h("span", { class: "label" }, "Donor age"),
    sChip("All", "", SAMPLES.length),
    keys.map(k => sChip(labelOf(k), k, SAMPLES.filter(sample => ageMatches(SAMPLE_AGE.get(sample.name) ?? null, k)).length)));
}

function cohortSummaryBlock(filter, bySampleFiltered = new Map()) {
  if (SAMPLES.length < 2) return null;
  const hasMeta = SAMPLES.some(sample => sample.donor_age || sample.donor_age_years != null || sample.cell_line || sample.tissue || sample.study);
  if (!hasMeta) return null;

  const brackets = [...AGE_GROUPS.map(g => ({ key: g.key, label: g.label, total: 0, withIns: 0, ins: 0 })), { key: "unknown", label: "Unrecorded", total: 0, withIns: 0, ins: 0 }];
  const gCounts = new Map();
  const studyMap = new Map();
  for (const sample of SAMPLES) {
    const hits = bySampleFiltered.get(sample.name)?.length ?? 0;
    const age = SAMPLE_AGE.get(sample.name) ?? null;
    let idx = brackets.length - 1;
    if (age != null) {
      const found = AGE_GROUPS.findIndex(g => age >= g.min && age < g.max);
      if (found >= 0) idx = found;
    }
    brackets[idx].total++;
    if (hits) brackets[idx].withIns++;
    brackets[idx].ins += hits;
    const gCode = SAMPLE_GROUP.get(sample.name) ?? "";
    gCounts.set(gCode, (gCounts.get(gCode) ?? 0) + 1);
    if (sample.study) {
      let st = studyMap.get(sample.study);
      if (!st) { st = { study: sample.study, title: sample.study_title || "", count: 0, tissues: new Set(), ages: [] }; studyMap.set(sample.study, st); }
      st.count++;
      if (!st.title && sample.study_title) st.title = sample.study_title;
      if (sample.tissue) st.tissues.add(sample.tissue);
      if (age != null) st.ages.push(age);
    }
  }

  const maxB = Math.max(1, top(brackets.map(b => b.total)));
  const svgW = 380, svgH = 112, left = 4, right = 4, plotW = svgW - left - right, colW = plotW / brackets.length, barW = Math.min(36, colW - 10), baseY = 82, maxH = 62;
  const ageSvg = s("svg", { class: "chart age-chart", width: svgW, height: svgH, viewBox: `0 0 ${svgW} ${svgH}`, role: "img", "aria-label": "Cohort samples by donor age bracket, highlighting samples with matching putative insertions" });
  ageSvg.append(s("line", { class: "axis", x1: left, x2: svgW - right, y1: baseY, y2: baseY }));
  brackets.forEach((b, i) => {
    const cx = left + i * colW + colW / 2, x = cx - barW / 2;
    const totalH = b.total ? Math.max(3, b.total / maxB * maxH) : 0;
    const hitH = b.withIns ? Math.max(2, b.withIns / maxB * maxH) : 0;
    const active = filter.age === b.key;
    const g = s("g", { class: `age-col${b.total ? " go" : ""}${active ? " active" : ""}` });
    if (b.total) {
      g.setAttribute("role", "button");
      g.setAttribute("tabindex", "0");
      g.setAttribute("aria-label", `Filter samples to age ${b.label} (${b.total})`);
      const open = () => goTo(address("samples", askOf(ofPage({ ...filter, age: active ? "" : b.key }))));
      g.addEventListener("click", open);
      g.addEventListener("keydown", ev => { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); open(); } });
    }
    g.append(s("rect", { x: left + i * colW, y: 10, width: colW, height: baseY - 10, fill: "transparent" }));
    if (totalH) g.append(s("rect", { x, y: baseY - totalH, width: barW, height: totalH, rx: 3, fill: "var(--line-2)", stroke: active ? "var(--ink)" : "none", "stroke-width": active ? 1.8 : 0 }));
    if (hitH) g.append(s("rect", { x, y: baseY - hitH, width: barW, height: hitH, rx: 3, fill: "var(--t2)" }));
    if (b.total) g.append(s("text", { x: cx, y: baseY - totalH - 5, "text-anchor": "middle", class: "num age-n" }, number(b.total)));
    g.append(s("text", { x: cx, y: baseY + 16, "text-anchor": "middle", class: "age-lbl" }, b.label));
    tipOn(g, () => [
      `Age ${b.label}`,
      `${plural(b.total, "sample")}`,
      b.total ? `${number(b.withIns)} with ≥1 matching insertion (${percent(b.withIns / b.total)})` : "No samples",
      b.ins ? `${plural(b.ins, "matching insertion")}` : "",
      b.total ? (active ? "Click to clear age filter" : "Click to filter samples") : "",
    ].filter(Boolean));
    ageSvg.append(g);
  });

  const tot = SAMPLES.length;
  const sources = [
    ...SAMPLE_GROUPS.map(g => ({ key: g.key, lbl: g.label, n: gCounts.get(g.key) ?? 0, cls: g.cls })),
    { key: "", lbl: "Unclassified", n: gCounts.get("") ?? 0, cls: "src-unknown" },
  ].filter(s => s.n > 0);
  const topStudies = [...studyMap.values()].sort((a, b) => b.count - a.count || a.study.localeCompare(b.study)).slice(0, 5);

  return h("section", { class: "cohort-summary", "aria-label": "Cohort composition and donor age" },
    h("div", { class: "cs-card" },
      h("h3", null, "Donor age distribution"),
      ageSvg,
      h("div", { class: "legend small" },
        h("span", null, h("i", { class: "sw src-total" }), "All samples"),
        h("span", null, h("i", { class: "sw t2" }), "With ≥1 matching insertion"),
        HAS_AGES && TRANSFERS.length ? h("a", { class: "age-jump", href: listHref(filter), onclick: () => { overviewState.tab = "age"; overviewState.collapsed = false; } }, "Open Age Analysis chart →") : null)),
    h("div", { class: "cs-card" },
      h("h3", null, "Sample groups & studies"),
      h("div", { class: "src-bar", role: "img", "aria-label": sources.map(s => `${s.lbl}: ${s.n}`).join(", ") },
        sources.map(s => h(s.key ? "a" : "i", { class: s.cls, style: { width: `${(s.n / tot * 100).toFixed(1)}%` }, ...(s.key ? { href: address("samples", askOf(ofPage({ ...filter, group: filter.group === s.key ? "" : s.key }))), title: `${s.lbl} (${number(s.n)})` } : {}) }))),
      h("div", { class: "legend small" },
        sources.map(s => h(s.key ? "a" : "span", s.key ? { class: "sg-leg", href: address("samples", askOf(ofPage({ ...filter, group: filter.group === s.key ? "" : s.key }))) } : null, h("i", { class: `sw ${s.cls}` }), `${s.lbl} (${number(s.n)})`))),
      studyMap.size ? h("div", { class: "cs-studies" },
        h("span", { class: "muted small" }, `${plural(studyMap.size, "BioProject")}: `),
        topStudies.map(st => {
          const ageSpan = st.ages.length ? `Age ${Math.round(least(st.ages))}${top(st.ages) !== least(st.ages) ? `–${Math.round(top(st.ages))}` : ""}` : "";
          const badge = h("span", { class: "study-badge" }, `${st.study} (${number(st.count)})`);
          tipOn(badge, () => [st.study, st.title ? short(st.title, 90) : "", [plural(st.count, "sample"), st.tissues.size ? listOf([...st.tissues], 3) : "", ageSpan].filter(Boolean).join(" · ")].filter(Boolean));
          return badge;
        }),
        studyMap.size > topStudies.length ? h("span", { class: "muted small" }, `+${number(studyMap.size - topStudies.length)} more`) : null) : null));
}

function viewSamples(route) {
  const filter = ofPage(filterFrom(route.query)), at = other => address("samples", askOf(ofPage(other))), root = h("div", { class: "stack" });
  const stages = groupedBy(SAMPLES, stageOf), done = stages.get("done")?.length ?? 0, state = done === SAMPLES.length ? "all done" : [...stages].map(([stage, list]) => `${number(list.length)} ${stage}`).join(", ");
  root.append(subtabs("Samples views", [["Holdings & Cohort", address("samples", askOf(filter)), true], ["Quality Control", qualityHref(), false]]),
    pageHead("Samples", SAMPLES.length ? `${plural(SAMPLES.length, "sample")}, ${state}${META.cohort_target > SAMPLES.length ? ` (${number(done)} / ${number(META.cohort_target)} cohort target)` : ""}. Counting the ${levelled(filter)}.` : "This run has no samples.", levelMenu(filter, at)));
  const warn = notices();
  if (warn) root.append(warn);
  if (!SAMPLES.length) return finish("Samples", root, "samples");
  const hasStudy = SAMPLES.some(sample => sample.study);
  const bySampleFiltered = new Map();
  for (const transfer of select(filter)) {
    for (const sName of transfer.v.samples) {
      let bucket = bySampleFiltered.get(sName);
      if (!bucket) { bucket = []; bySampleFiltered.set(sName, bucket); }
      bucket.push(transfer);
    }
  }
  const donorsOf = sample => unique((bySampleFiltered.get(sample.name) ?? []).map(transfer => donorShortLabel(transfer.v.donor, 20)));
  const shownSamples = SAMPLES.filter(sample => (!filter.age || ageMatches(SAMPLE_AGE.get(sample.name) ?? null, filter.age)) && (!filter.group || sampleGroupMatches(SAMPLE_GROUP.get(sample.name) ?? "", filter.group)));
  const groupBar = sampleGroupBar(filter, at);
  if (groupBar) root.append(groupBar);
  const ageBar = sampleAgeChips(filter, at);
  if (ageBar) root.append(ageBar);
  const summary = cohortSummaryBlock(filter, bySampleFiltered);
  if (summary) root.append(summary);
  root.append(sortableTable([
    { key: "name", label: "Sample", render: sample => [tipOn(h("a", { class: "main", href: sampleHref(sample.name) }, sample.name), () => sampleHoverLines(sample)), sample.accession && sample.accession !== sample.name ? h("small", null, sample.accession) : null, sampleDonorFacts(sample) ? h("small", null, sampleDonorFacts(sample)) : shortStudyDesc(sample) ? h("small", { title: sample.description }, shortStudyDesc(sample)) : null], value: sample => sample.name },
    ...(HAS_SAMPLE_GROUPS ? [{ key: "group", label: "Group", render: sample => sampleGroupTag(sample) ?? "–", value: sample => SAMPLE_GROUPS.findIndex(g => g.key === SAMPLE_GROUP.get(sample.name)) }] : []),
    ...(HAS_AGES ? [{ key: "age", label: "Age", numeric: true, render: sample => formatAgeShort(SAMPLE_AGE.get(sample.name) ?? null), value: sample => SAMPLE_AGE.get(sample.name) ?? -1 }] : []),
    ...(hasStudy ? [{ key: "study", label: "Study", render: sample => sample.study || "–", value: sample => sample.study || "" }] : []),
    { key: "found", label: "Putative insertions", numeric: true, render: sample => (sample.sequenced === undefined ? "–" : tally({ ...filter, sample: sample.name })), value: sample => bySampleFiltered.get(sample.name)?.length ?? 0 },
    ...(MULTI ? [{ key: "donors", label: "Donors in them", wrap: true, render: sample => listOf(donorsOf(sample), 3) || "–", value: sample => donorsOf(sample).length }] : []),
    { key: "reach", label: "Reads that reach a donor, per million", numeric: true, render: sample => (sample.viral_fraction == null ? "–" : perMillion(sample.viral_fraction * 1e6)), value: sample => sample.viral_fraction ?? -1 },
    { key: "pairs", label: "Read pairs sequenced", numeric: true, render: sample => number(sample.sequenced), value: sample => sample.sequenced ?? -1 },
    { key: "state", label: "State", render: sample => [stageMark(stageOf(sample)), noteOf(sample) ? h("small", null, noteOf(sample)) : null], value: sample => STAGES.indexOf(stageOf(sample)) },
    { key: "quality", label: "", render: sample => (sample.sequenced === undefined ? "" : h("a", { class: "see", href: qualityHref(sample.name) }, "Quality")) },
  ], shownSamples, { id: "samples", list: "samples", limit: 60, rowHref: sample => sampleHref(sample.name), rowClass: sample => (stageOf(sample) === "failed" ? "failed" : ""), label: "All samples" }));
  if (SAMPLES.length > 1 && TRANSFERS.length) root.append(sharedBlock(filter, at), matrixBlock(filter));
  return finish("Samples", root, "samples");
}

// The insertions that more than one sample has: the nearest thing to a place that is hit again and again
function sharedBlock(filter, at) {
  const shared = { ...filter, shared: true }, rows = select(shared), box = block("Insertions that samples share", { id: "shared" });
  if (!rows.length) {
    const more = count({ ...shared, tier: "all" });
    box.append(h("p", null, count(filter) ? count(filter) === 1 ? `The one ${levelled(filter, 1)} is seen in one sample only.` : `None of the ${number(count(filter))} ${levelled(filter)} is seen in more than one sample.` : "There is none at this level.", more ? [" At every evidence level there ", more === 1 ? "is " : "are ", tally({ ...shared, tier: "all" }), "."] : null));
    return box;
  }
  const best = [...rows].sort((a, b) => b.v.nsamples - a.v.nsamples || a.v.rank - b.v.rank);
  box.append(h("p", null, tally(shared, found => plural(found, "insertion")), ` ${rows.length === 1 ? "is" : "are"} seen in 2 or more samples. A place that many samples share can be a real site they have in common, or a stretch where reads go wrong in every sample.`),
    sortableTable([
      { key: "place", label: "Place", render: transfer => h("a", { class: "main", href: insertionHref(transfer) }, transfer.v.locusText), value: transfer => transfer.v.position },
      ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: geneCell, value: transfer => transfer.v.genes[0] ?? "~" }] : []), ...(MULTI ? [{ key: "donor", label: "Donor", render: transfer => tipOn(h("span", null, donorShortLabel(transfer.v.donor)), () => donorHoverLines(transfer.v.donor)), value: transfer => donorLabel(transfer.v.donor) }] : []),
      { key: "evidence", label: "Evidence", render: transfer => evidence(transfer.v.tier), value: transfer => transfer.v.rank },
      { key: "samples", label: "Samples", numeric: true, render: transfer => number(transfer.v.nsamples), value: transfer => transfer.v.nsamples },
    ], best, { id: "shared", limit: 10, rowHref: insertionHref, label: "Insertions that samples share, most samples first" }));
  return box;
}

// Which sample has which insertion: a row for each sample, a column for each of the best places, a square where the sample has it
const matrixState = { top: 40, columns: "rank", rows: "dataset" };
function matrixBlock(filter) {
  const shown = select(filter);
  if (!shown.length) return h("div");
  const sizes = [20, 40, 80, 150].filter(size_ => size_ < shown.length), sites = () => {
    const list = shown.slice(0, matrixState.top);
    return matrixState.columns === "shared" ? list.sort((a, b) => b.v.nsamples - a.v.nsamples || a.v.rank - b.v.rank) : matrixState.columns === "position" ? list.sort((a, b) => a.v.position - b.v.position) : list;
  };
  const lines = () => {
    const list = [...SAMPLES], has = new Map(list.map(sample => [sample.name, sites().filter(transfer => transfer.v.own.has(sample.name)).length]));
    return matrixState.rows === "found" ? list.sort((a, b) => has.get(b.name) - has.get(a.name)) : matrixState.rows === "name" ? list.sort((a, b) => a.name.localeCompare(b.name, "en", { numeric: true })) : list;
  };
  const again = (key, value) => { matrixState[key] = value; box.redraw(); };
  const siteName = transfer => `${donorShortLabel(transfer.v.donor, 16)} ${transfer.v.genes[0] ?? `${chromosomeLabel(transfer.chr)}:${fixed(transfer.v.at / 1e6, 1)}M`}`;
  const box = chart("matrix", "Which sample has which insertion", {
    hint: shown.length > matrixState.top ? `The best ${number(matrixState.top)} of ${number(shown.length)}.` : "",
    legend: levelLegend(h("span", null, "each square in the level of that sample alone")),
    draw: host => matrixChart(host, { rows: lines(), cols: sites(), size: 16, fit: true, rowLabel: sample => sample.name, colLabel: siteName, rowHref: sample => sampleHref(sample.name), colHref: transfer => insertionHref(transfer),
      cellHref: (sample, transfer) => insertionHref(transfer, { sample: sample.name }), cell: (sample, transfer) => { const row = transfer.v.own.get(sample.name); return row ? { tier: row.tier ?? transfer.v.tier } : null; },
      tip: (sample, transfer, value) => [`${donorCommonName(transfer.v.donor)} in ${sample.name}`, value ? `${tierInfo(value.tier).label} from this sample alone, ${plural(transfer.v.own.get(sample.name).fragments, "fragment")}` : "not found in this sample", transfer.v.locusText],
      ariaLabel: `Which of ${plural(SAMPLES.length, "sample")} has each of ${plural(sites().length, "insertion")}. Arrow keys move over the squares and Enter opens the insertion. The table view lists the same.` }),
    table: () => ({ head: ["Insertion", "Place", "Evidence", "Samples that have it, each with its own level"], rows: sites().map(transfer => [h("a", { href: insertionHref(transfer) }, siteName(transfer)), transfer.v.locusText, tierInfo(transfer.v.tier).label, h("span", { class: "wrapok" }, transfer.v.rows.map(row => `${row.sample} (${tierWord(row.tier)})`).join(", "))]) }),
    actions: h("div", { class: "menus" }, sizes.length ? choose("Show", [...sizes.map(size_ => [String(size_), `The best ${size_}`]), [String(shown.length), `All ${number(shown.length)}`]], String(sizes.includes(matrixState.top) ? matrixState.top : shown.length <= matrixState.top ? shown.length : sizes.at(-1)), value => again("top", Number(value))) : null,
      choose("Columns by", [["rank", "Evidence"], ["shared", "Samples that have it"], ["position", "Position"]], matrixState.columns, value => again("columns", value)), choose("Rows by", [["dataset", "Order of the run"], ["found", "Most of these"], ["name", "Name"]], matrixState.rows, value => again("rows", value))) });
  return box;
}

// ---------- One sample ----------

// The way to the other samples: back to all, the previous and the next, and a menu
function sampleSteps(sample, href, all, text) {
  const at = SAMPLES.indexOf(sample), one = (offset, label) => { const other = SAMPLES[at + offset]; return h("a", { class: "btn", href: other ? href(other.name) : undefined, "aria-disabled": other ? undefined : "true", "aria-label": `${label} sample${other ? `: ${other.name}` : ""}`, "data-key": `sample${offset}` }, offset < 0 ? icon("left") : null, label, offset > 0 ? icon("right") : null); };
  const jump = h("select", { "aria-label": "Jump to another sample", "data-key": "jump", onchange: event => goTo(href(event.target.value)) }, SAMPLES.map(each => h("option", { value: each.name }, each.name)));
  jump.value = sample.name;
  return h("div", { class: "stepper" }, h("a", { class: "back", href: all }, icon("left"), text), SAMPLES.length > 1 ? h("div", { class: "steps" }, h("span", { class: "muted" }, `${number(at + 1)} of ${number(SAMPLES.length)}`), one(-1, "Previous"), jump, one(1, "Next")) : null);
}
function stageNotice(sample) {
  const stage = stageOf(sample);
  if (stage === "failed") return notice("bad", h("p", null, bold("This sample failed. "), "Nothing of it is in the results."), h("pre", null, messageOf(sample) || "No message was recorded."));
  if (stage !== "done") return notice("note", h("p", null, `${stalled ? "This sample was not finished when the run was last heard of" : "This sample is still being worked on"} (${stage}${noteOf(sample) ? `, ${noteOf(sample)}` : ""}). What it holds will appear here when it is done.`));
  return null;
}

function viewSample(route) {
  const sample = BY_SAMPLE.get(route.args[0]);
  if (!sample) return notFound("There is no such sample", `No sample is called ${route.args[0] ?? ""} in these results.`, h("a", { href: address("samples") }, "All samples"), "samples");
  const name = sample.name, fixed_ = { sample: name }, filter = tidy({ ...filterFrom(route.query), ...fixed_ }), at = other => address(`sample/${encodeURIComponent(name)}`, { ...askOf(other), sample: "" }), root = h("div", { class: "stack" });
  fillNode(root, [sampleSteps(sample, sampleHref, address("samples"), "All samples"),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, name), h("p", { class: "sub" }, sampleGroupTag(sample) ? [sampleGroupTag(sample), " · "] : null, [sample.study ? `Study ${sample.study}` : "", sample.accession && sample.accession !== name ? `Accession ${sample.accession}` : "", sample.sequenced ? `${number(sample.sequenced)} read pairs sequenced` : ""].filter(Boolean).join(" · "), sample.sequenced ? [" · ", h("a", { href: qualityHref(name) }, "Quality control of this sample")] : null), sampleDonorFacts(sample) ? h("p", { class: "sub small" }, sampleDonorFacts(sample)) : null, sample.description ? h("p", { class: "sub small" }, sample.description) : null), stageNotice(sample)]);
  if (sample.sequenced === undefined) return finish(name, root, "samples");
  root.append(h("section", { class: "stack-s", "aria-label": "Its putative insertions" }, h("h2", null, "Its putative insertions"), h("div", { class: "filters" }, levelChips(filter, at), donorChips(filter, at)), listHead(filter, { at, fixed: fixed_ }), insertionsTable(filter, { at, fixed: fixed_, limit: 25 })));
  const own = sample.tiers ?? {}, mine = [1, 2, 3, 4].filter(tier => own[tier]);
  if (SAMPLES.length > 1 && mine.length) root.append(h("p", { class: "note" }, "The level of an insertion pools the reads of all its samples. ", term("own", "From this sample alone"), ` they would be ${mine.map(tier => `${number(own[tier])} ${tierWord(tier)}`).join(", ")}.`));
  if (MULTI) root.append(donorsHere(sample, filter));
  const jobs = (RUN.jobs ?? []).filter(job => job.sample === name);
  if (jobs.length) root.append(h("div", { class: "folds" }, fold("Its steps in the run", () => { const host = h("div"); registerDraw(() => sampleTimeline(host, jobs), host); return h("div", null, host, tableFrom(jobsTable(jobs))); }, { id: "steps", hint: duration(wallTime(name)) })));
  return finish(name, root, "samples");
}
// The reads of a donor in a sample, as a cell: their number, or that there are only matches too short to say that it is there
const readsCell = (donor, sample) => { const reads = READS.get(donor)?.get(sample)?.reads; return reads ? number(reads) : onlyShort(donor, sample) ? h("span", { class: "muted" }, "only short matches") : "0"; };
// The donors that this sample has reads of: joined to human or only there
function donorsHere(sample, filter) {
  const foundByDonor = new Map();
  for (const transfer of select({ tier: filter.tier, sample: sample.name })) {
    foundByDonor.set(transfer.v.donor, (foundByDonor.get(transfer.v.donor) ?? 0) + 1);
  }
  const sReads = SAMPLE_READS.get(sample.name);
  const names = new Set([...foundByDonor.keys(), ...(sReads?.keys() ?? [])]);
  const rows = [];
  for (const dName of names) {
    const contig = CONTIG.get(dName);
    if (!contig) continue;
    rows.push({ contig, reads: sReads?.get(dName), found: foundByDonor.get(dName) ?? 0 });
  }
  rows.sort((a, b) => b.found - a.found || (b.reads?.per_million ?? 0) - (a.reads?.per_million ?? 0));
  return block("Donors found in it", { id: "donors-here", hint: rows.length ? `A donor with reads and no insertion is in the DNA without being joined to ${HOST()} DNA.` : "" }, sortableTable([
    { key: "name", label: "Donor", render: row => tipOn(h("a", { class: "main", href: donorHref(row.contig.name, { sample: sample.name }) }, donorShortLabel(row.contig.name, 36)), () => donorHoverLines(row.contig.name)), value: row => row.contig.label },
    { key: "found", label: "Putative insertions", numeric: true, render: row => tally({ tier: filter.tier, sample: sample.name, donor: [row.contig.name] }), value: row => row.found },
    { key: "reads", label: "Reads", numeric: true, render: row => readsCell(row.contig.name, sample.name), value: row => row.reads?.reads ?? 0 },
    { key: "rate", label: "Per million read pairs", numeric: true, render: row => perMillion(row.reads?.per_million, row.reads?.reads), value: row => row.reads?.per_million ?? 0 },
  ], rows, { id: "donors-here", limit: 10, rowHref: row => donorHref(row.contig.name, { sample: sample.name }), nothing: "No read of this sample matches a donor.", label: `Donors found in ${sample.name}` }));
}

// ---------- The steps of a sample in the run ----------

const JOBS = {
  download: ["Download", "var(--line-2)"], unpack: ["Unpacking", "var(--quiet)"], scan: ["Search for donor reads", "var(--donor)"],
  recipient: ["Alignment to human", "var(--human)"], evidence: ["Evidence and places", "var(--ink)"], index: ["Genome index", "var(--edge)"],
};
const jobKind = job => job.job.split(" ")[0];
const wallTime = name => { const jobs = (RUN.jobs ?? []).filter(job => job.sample === name); return jobs.length ? top(jobs.map(job => job.end)) - least(jobs.map(job => job.start)) : null; };
function sampleTimeline(host, jobs) {
  host.replaceChildren();
  const width = widthOf(host), first = least(jobs.map(job => job.start)), last = top(jobs.map(job => job.end)), span = Math.max(1, last - first), x = moment => 2 + (moment - first) / span * (width - 4);
  const svg = s("svg", { class: "chart", width, height: 56, viewBox: `0 0 ${width} 56`, role: "img", "aria-label": `The steps of this sample in the run: ${jobs.map(job => `${job.job} took ${clock(job.end - job.start)}`).join(", ")}.` });
  for (const job of jobs) {
    const [name, fill] = JOBS[jobKind(job)] ?? [job.job, "var(--quiet)"], from = x(job.start), bar = s("rect", { x: from, y: 8, width: Math.max(3, x(job.end) - from - 1), height: 20, rx: 3, fill, "fill-opacity": job.threads === 0 ? 0.5 : 1 });
    tipOn(bar, () => [name, `${clock(job.start)} to ${clock(job.end)}, took ${clock(job.end - job.start)}`, job.threads === 0 ? "uses no threads: it waits on the line" : plural(job.threads, "thread"), job.gb ? size(job.gb) : ""].filter(Boolean));
    svg.append(bar);
  }
  svg.append(s("line", { class: "axis", x1: 2, x2: width - 2, y1: 36, y2: 36 }));
  for (const tick of ticks(first, last, width, 120)) svg.append(s("line", { class: "axis", x1: x(tick), x2: x(tick), y1: 36, y2: 40 }), s("text", { x: clamp(x(tick), 16, width - 20), y: 53, "text-anchor": "middle", class: "num" }, clock(tick)));
  host.append(svg, h("div", { class: "legend" }, unique(jobs.map(jobKind)).map(kind => h("span", null, h("i", { style: { background: JOBS[kind]?.[1] ?? "var(--quiet)" } }), JOBS[kind]?.[0] ?? kind))));
}
const jobsTable = jobs => ({ head: ["Step", "Threads", "Start", "End", "Took"], rows: jobs.map(job => [JOBS[jobKind(job)]?.[0] ?? job.job, job.threads, clock(job.start), clock(job.end), clock(job.end - job.start)]) });
