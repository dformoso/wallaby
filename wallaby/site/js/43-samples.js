// 43-samples: sample holdings, shared insertions, matrix, and sample page.

const ofPage = filter => tidy({ ...scopeOf(filter), kind: filter.kind, donor: filter.donor, group: filter.group, age: filter.age, mod: filter.mod, ctx: filter.ctx }); // what a page of totals can be asked

function sentinelBlock(sample) {
  const sen = sample?.sentinel, sb = sentinelBadge(sample);
  if (!sen || !sb) return null;
  const listRows = (arr, kind) => arr.map(x => h("li", h("small", { class: `dtag ${kind === "unexp" ? (x.risk === "high" ? "bad" : x.risk === "moderate" ? "warn" : "muted") : "info"}` }, kind === "unexp" ? "Unexpected" : "Flora"), " ", bold(String(x.sp).replaceAll("_", " ")), ` — ${plural(x.reads, "read")} (${(x.frac * 100).toFixed(x.frac >= 0.01 ? 2 : 3)}%, ${x.risk} contam. risk)`));
  const items = [...listRows(sen.unexpected ?? [], "unexp"), ...listRows(sen.expected ?? [], "exp")];
  return block("Background species screen", { id: "sentinel", hint: [h("small", { class: `dtag ${sb.cls}` }, sb.label), ` · ${number(sen.checked)} unmapped reads checked`] },
    items.length ? h("ul.ev-bullets", items) : h("p.muted.small", "No diagnostic non-human organism k-mers detected."));
}

function cohortSummaryBlock(filter, byS = new Map()) {
  if (SAMPLES.length < 2) return null;
  const hasMeta = SAMPLES.some(s => s.donor_age || s.donor_age_years != null || s.cell_line || s.tissue || s.study) || HAS_MODALITIES || HAS_SENTINEL;
  if (!hasMeta) return null;

  const brackets = [...AGE_GROUPS.map(g => ({ key: g.key, label: g.label, total: 0, withIns: 0, ins: 0 })), { key: "unknown", label: "Unrecorded", total: 0, withIns: 0, ins: 0 }];
  const gCounts = new Map(), gHits = new Map(), studyMap = new Map();
  for (const s of SAMPLES) {
    const hits = byS.get(s.name)?.length ?? 0, age = SAMPLE_AGE.get(s.name) ?? null;
    let idx = brackets.length - 1;
    if (age != null) { const f = AGE_GROUPS.findIndex(g => age >= g.min && age < g.max); if (f >= 0) idx = f; }
    brackets[idx].total++;
    if (hits) brackets[idx].withIns++;
    brackets[idx].ins += hits;
    const gC = SAMPLE_GROUP.get(s.name) ?? "";
    gCounts.set(gC, (gCounts.get(gC) ?? 0) + 1);
    if (hits) gHits.set(gC, (gHits.get(gC) ?? 0) + 1);
    if (s.study) {
      let st = studyMap.get(s.study);
      if (!st) { st = { study: s.study, title: s.study_title || "", count: 0, tissues: new Set(), ages: [] }; studyMap.set(s.study, st); }
      st.count++;
      if (!st.title && s.study_title) st.title = s.study_title;
      if (s.tissue) st.tissues.add(s.tissue);
      if (age != null) st.ages.push(age);
    }
  }

  const maxB = Math.max(1, top(brackets.map(b => b.total))), maxH = 90;
  const ageChart = h("div.age-chart", { role: "img", "aria-label": "Cohort samples by donor age bracket, highlighting samples with matching putative insertions" },
    brackets.map(b => {
      const totalH = b.total ? Math.max(4, Math.round(b.total / maxB * maxH)) : 0;
      const hitH = b.withIns ? Math.min(totalH, Math.max(3, Math.round(b.withIns / maxB * maxH))) : 0;
      const active = filter.age === b.key;
      const open = () => goTo(address("samples", askOf(ofPage({ ...filter, age: active ? "" : b.key }))));
      const col = h("div", {
        class: `age-col${b.total ? " go" : ""}${active ? " active" : ""}`,
        ...(b.total ? { role: "button", tabindex: "0", "aria-label": `Filter samples to age ${b.label} (${b.total})`, onclick: open, onkeydown: ev => { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); open(); } } } : {}),
      },
        h("span.age-n", b.total ? number(b.total) : ""),
        h("div.age-well", { "aria-hidden": "true" },
          totalH ? h("div.age-bar", { style: { height: `${totalH}px` } },
            hitH ? h("i.age-hit", { style: { height: `${hitH}px` } }) : null) : null),
        h("span.age-lbl", b.label));
      return tipOn(col, () => [
        `Age ${b.label}`,
        `${plural(b.total, "sample")}`,
        b.total ? `${number(b.withIns)} with ≥1 matching insertion (${percent(b.withIns / b.total)})` : "No samples",
        b.ins ? `${plural(b.ins, "matching insertion")}` : "",
        b.total ? (active ? "Click to clear age filter" : "Click to filter samples") : "",
      ].filter(Boolean));
    }));

  const tot = SAMPLES.length;
  const sources = [
    ...SAMPLE_GROUPS.map(g => ({ key: g.key, lbl: g.label, n: gCounts.get(g.key) ?? 0, withIns: gHits.get(g.key) ?? 0, cls: g.cls })),
    { key: "", lbl: "Unclassified", n: gCounts.get("") ?? 0, withIns: gHits.get("") ?? 0, cls: "src-unknown" },
  ].filter(s => s.n > 0);
  const allStudies = [...studyMap.values()].sort((a, b) => b.count - a.count || a.study.localeCompare(b.study));
  const topStudies = allStudies.slice(0, 5), restStudies = allStudies.slice(5);

  const grpHref = k => address("samples", askOf(ofPage({ ...filter, group: toggleIn(curOf(filter.group, "cohort", "control"), k).join(",") })));
  const grpRows = h("div.reg-rows.sg-rows", { role: "list", "aria-label": "Sample counts by group" }, sources.map(s =>
    tipOn(barRow(s.lbl, s.cls, s.n / tot * 100, `${number(s.n)} (${percent(s.n / tot)})`, s.key ? grpHref(s.key) : null),
      () => [s.lbl, SG_TIPS[s.key] || "", `${plural(s.n, "sample")} (${percent(s.n / tot)})${s.withIns ? ` · ${number(s.withIns)} with ≥1 insertion` : ""}`].filter(Boolean))));
  return h("section.cohort-summary", { "aria-label": "Cohort composition and donor age" },
    h("div.cs-card",
      h("h3", "Donor age distribution"),
      ageChart,
      h("div.legend.small.cs-foot",
        h("span", h("i.sw.src-total"), "All samples"),
        h("span", h("i.sw.t2"), "With ≥1 matching call (current filter)"),
        HAS_AGES && (TRANSFERS.length || DOC?.ageing) ? h("a.age-jump", { href: address("ageing") }, "Open Ageing tab →") : null)),
    h("div.cs-card",
      h("h3", "Sample groups & studies"),
      h("div.src-bar", { role: "img", "aria-label": sources.map(s => `${s.lbl}: ${s.n}`).join(", ") },
        sources.map(s => h(s.key ? "a" : "i", { class: s.cls, style: { width: `${(s.n / tot * 100).toFixed(1)}%` }, ...(s.key ? { href: grpHref(s.key), title: `${s.lbl} (${number(s.n)})` } : {}) }))),
      grpRows,
      studyMap.size ? h("div.cs-studies.cs-foot",
        h("span.muted.small", `${plural(studyMap.size, "BioProject")}: `),
        topStudies.map(st => {
          const ageSpan = st.ages.length ? `Age ${Math.round(least(st.ages))}${top(st.ages) !== least(st.ages) ? `–${Math.round(top(st.ages))}` : ""}` : "";
          const badge = h("span.study-badge", { tabindex: "0" }, `${st.study} (${number(st.count)})`);
          tipOn(badge, () => [st.study, st.title ? short(st.title, 90) : "", joinDot(plural(st.count, "sample"), st.tissues.size ? listOf([...st.tissues], 3) : "", ageSpan)].filter(Boolean));
          return badge;
        }),
        restStudies.length ? tipOn(h("span.muted.small.tipq", { tabindex: "0" }, `+${number(restStudies.length)} more`), () => [...restStudies.slice(0, 15).map(st => `${st.study} (${number(st.count)})`), ...(restStudies.length > 15 ? [`…and ${number(restStudies.length - 15)} more`] : [])]) : null) : null,
      HAS_MODALITIES || HAS_SENTINEL ? h("div.mod-strip.small",
        HAS_MODALITIES ? MOD_ORDER.map(k => [k, SAMPLES.filter(s => (SAMPLE_MOD.get(s.name) ?? "bulk") === k).length]).filter(([, n]) => n > 0).map(([k, n]) => h("a.study-badge", { href: address("samples", askOf(ofPage({ ...filter, mod: k }))) }, `${MOD_LABEL[k]} (${number(n)})`)) : null,
        HAS_SENTINEL ? tipOn(h("span.muted.tipq", { tabindex: "0" }, `Background: ${number(SAMPLES.filter(s => s.sentinel).length)}/${number(SAMPLES.filter(s => stageOf(s) === "done").length || SAMPLES.length)}`), "Processed samples screened for reagent-kit DNA (kitome) & background species k-mers") : null) : null));
}

function viewSamples(route) {
  const filter = ofPage(filterFrom(route.query)), statusQ = ["done", "running", "queued", "failed"].includes(route.query.get("status")) ? route.query.get("status") : "";
  const at = (other, st = statusQ) => address("samples", { ...askOf(ofPage(other)), ...(st ? { status: st } : {}) }), root = h("div.stack");
  const isQ = s => sampleStatusOf(s) === "queued";
  const stages = groupedBy(SAMPLES, stageOf), done = stages.get("done")?.length ?? 0, failed = stages.get("failed")?.length ?? 0;
  const { sr: srSamples, lr: lrSamples, doneSr, doneLr } = sampleArms();
  const totalTarget = Math.max(SAMPLES.length, META.cohort_target || 0);
  const state = done === SAMPLES.length ? "all processed" : [...stages].map(([stage, list]) => `${number(list.length)} ${stageWord(stage)}`).join(", ");
  const target = !lrSamples.length && META.cohort_target > SAMPLES.length ? ` (${number(done)}/${number(META.cohort_target)} target)` : "";
  const sub = !SAMPLES.length ? "No samples."
    : lrSamples.length
      ? [`${number(done)} of ${number(totalTarget)} processed · `, tipQ(`${number(srSamples.length)} short-read + ${number(lrSamples.length)} HiFi/ONT`, `${number(doneSr)}/${number(srSamples.length)} short-read · ${number(doneLr)}/${number(lrSamples.length)} HiFi/ONT · ${state}`)]
      : done === SAMPLES.length ? `${plural(SAMPLES.length, "sample")} · all processed${target}` : [`${plural(SAMPLES.length, "sample")} · `, tipQ(`${number(done)} processed${target}`, state)];
  root.append(subtabs("Samples views", [["Holdings & Cohort", address("samples", { ...askOf(filter), ...(statusQ ? { status: statusQ } : {}) }), true], ["Quality Control", qualityHref(), false]]),
    pageHead("Samples", sub, levelMenu(filter, other => at(other, statusQ))));
  const warn = notices({ overview: true });
  if (warn) root.append(warn);
  if (!SAMPLES.length) return finish("Samples", root, "samples");
  const hasStudy = SAMPLES.some(sample => sample.study);
  const hasOrder = SAMPLES.some(sample => sample.order != null);
  const hasWave = SAMPLES.some(sample => sample.wave);
  const byS = new Map();
  for (const t of select(filter)) for (const sn of t.v.samples) (byS.get(sn) ?? byS.set(sn, []).get(sn)).push(t);
  const donorIdsOf = s => unique((byS.get(s.name) ?? []).map(t => t.v.donor));
  const shownSamples = filterSamples(filter, statusQ), stPool = filterSamples(filter, "", "status"), stC = groupedBy(stPool, sampleStatusOf);
  const statusBar = choiceRow("Processing status", "Status", "",
    [["", "All", stPool.length], ["done", "Processed", stC.get("done")?.length ?? 0], ["running", "Running", stC.get("running")?.length ?? 0], ["queued", "Queued", stC.get("queued")?.length ?? 0], ...(failed || statusQ === "failed" ? [["failed", "Failed", stC.get("failed")?.length ?? 0]] : [])].map(([k, lbl, n]) =>
      h("a.chip", { href: at(filter, k), "aria-current": statusQ === k ? "true" : undefined }, lbl, " ", h("small", number(n)))));
  const bars = [statusBar, sampleGroupChips(filter, at, "samples", statusQ), ageChips(filter, at, "samples", statusQ), modChips(filter, at, "samples", statusQ), ctxChips(filter, at, "samples", statusQ)].filter(Boolean);
  root.append(h("div.filters", ...bars));
  if (hasOrder || hasWave) {
    const lr = addonsOf()?.longread, hasLr = SAMPLES.some(isLrSample);
    root.append(h("p.small.muted.order-note", hasLr ? "Unified queue order: positive controls (Wave 0) → interleaved HiFi, clonal, barrier/solid & remaining WGS waves. " : "Short-read WGS order: positive controls (Wave 0) → interleaved clonal & matched bulk WGS waves. ", lr?.roi_bams ? `${number(lr.roi_bams)} target-locus BAMs · ` : "", h("a", { href: address("run") }, "Run tab →")));
  }
  const summary = cohortSummaryBlock(filter, byS);
  if (summary) root.append(summary);
  const sIdx = new Map(SAMPLES.map((s, i) => [s, i])), ordOf = s => (s.order != null ? s.order : (sIdx.get(s) ?? 0) + 1);
  root.append(sortableTable([
    ...(hasOrder ? [{ key: "order", label: "#", numeric: true, render: s => number(ordOf(s)), value: s => ordOf(s) }] : []),
    ...(hasWave ? [{ key: "wave", label: "Wave", render: s => (s.wave ? h("small.dtag.info", s.wave) : "–"), value: s => String(s.wave || "~") }] : []),
    { key: "name", label: "Sample", render: s => { const mt = sampleModalityTag(s, { showBulk: true }), fc = sampleDonorFacts(s, { showMod: false }); return [tipOn(h("a.main", { href: sampleHref(s.name) }, s.name), () => sampleHoverLines(s)), mt ? h("div.s-meta", mt) : null, s.accession && s.accession !== s.name ? h("small", s.accession) : null, fc ? h("small", fc) : shortStudyDesc(s) ? h("small", { title: s.description }, shortStudyDesc(s)) : null]; }, value: s => s.name },
    ...(HAS_SAMPLE_GROUPS ? [{ key: "group", label: "Group", render: s => sampleGroupTag(s) ?? "–", value: s => SAMPLE_GROUPS.findIndex(g => g.key === SAMPLE_GROUP.get(s.name)) }] : []),
    ...(HAS_AGES ? [{ key: "age", label: "Age", numeric: true, render: s => formatAgeShort(SAMPLE_AGE.get(s.name) ?? null), value: s => SAMPLE_AGE.get(s.name) ?? -1 }] : []),
    ...(hasStudy ? [{ key: "study", label: "Study", render: s => (s.study ? hTip(s.study, () => [s.study, s.study_title || shortStudyDesc(s) || "BioProject accession"]) : "–"), value: s => s.study || "" }] : []),
    { key: "found", label: "Calls", numeric: true, tip: "Matching putative insertions in this sample", render: s => (s.sequenced === undefined ? "–" : tallyLink(byS.get(s.name)?.length ?? 0, { ...filter, sample: s.name })), value: s => byS.get(s.name)?.length ?? 0 },
    ...(MULTI ? [{ key: "donors", label: "Donors", wrap: true, render: s => donorNameList(donorIdsOf(s), 3), value: s => donorIdsOf(s).length }] : []),
    { key: "reach", label: rpmLabel(), numeric: true, tip: SCREEN?.cells ? ["Donor DNA in sample", "Strong (≥30 bp) reads/M."] : ["All donor pairs/M", "Incl. 20–29 bp matches."], render: s => rpmPair(s)[0], value: s => rpmPair(s)[1] },
    ...depthCol(),
    { key: "pairs", label: HAS_MODALITIES ? "Total reads / pairs" : "Total pairs", numeric: true, tip: HAS_MODALITIES ? "Q20 long reads or sequenced short-read pairs" : "Total sequenced read pairs", render: s => (s.sequenced === undefined ? "–" : number(s.sequenced)), value: s => s.sequenced ?? -1 },
    { key: "state", label: "State", render: s => { const st = stageOf(s); return [st === "done" ? h("small.dtag.ok", "Processed") : stageMark(st), noteOf(s) ? h("small", noteOf(s)) : null]; }, value: s => STAGES.indexOf(stageOf(s)) },
    { key: "quality", label: "", render: s => (s.sequenced === undefined ? "" : h("a.see", { href: qualityHref(s.name) }, "Quality")) },
  ], shownSamples, { id: "samples", list: "samples", initial: hasOrder ? { key: "order", descending: false } : undefined, limit: SAMPLES.length <= 1000 ? 1000 : 100, rowHref: s => sampleHref(s.name), rowClass: s => { const st = stageOf(s); return st === "done" ? "processed-row" : st === "failed" ? "failed" : isQ(s) ? "queued-row" : "active-row"; }, label: "All samples" }));
  const doneSamples = SAMPLES.filter(sample => stageOf(sample) === "done");
  if (doneSamples.length > 1 && TRANSFERS.length) {
    root.append(sharedBlock(filter));
    const mb = matrixBlock(filter);
    if (mb) root.append(mb);
  }
  return finish("Samples", root, "samples");
}

// Insertions present in >=2 samples
function sharedBlock(filter) {
  const shared = { ...filter, shared: true }, rows = select(shared), box = block("Insertions that samples share", { id: "shared" });
  if (!rows.length) {
    const wide = { ...shared, disp: "all", ev: "all", tier: "all" }, more = count(wide);
    box.append(h("p", count(filter) ? count(filter) === 1 ? `The one ${levelled(filter, 1)} is seen in one sample only.` : `None of the ${number(count(filter))} ${levelled(filter)} is seen in more than one sample.` : "There is none at this level.", more ? [" At every evidence level there ", more === 1 ? "is " : "are ", tally(wide), "."] : null));
    return box;
  }
  const best = [...rows].sort((a, b) => b.v.nsamples - a.v.nsamples || (a.v.tier || 9) - (b.v.tier || 9) || b.v.fragments - a.v.fragments || a.id - b.id);
  box.append(h("p", tally(shared, found => plural(found, "insertion")), " in 2+ samples · ", tipQ("why shared?", "Shared sites may be real recurrent integrations or stretches where reads misalign in every sample.")),
    sortableTable([
      { key: "place", label: "Place", render: t => tipOn(h("a.main", { href: insertionHref(t) }, t.v.locusText), () => chrHoverLines(t.chr)), value: t => t.v.position },
      ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: geneCell, value: t => t.v.genes[0] ?? "~" }] : []), ...(MULTI ? [{ key: "donor", label: "Donor", render: t => tipOn(h("span", donorShortLabel(t.v.donor)), () => donorHoverLines(t.v.donor)), value: t => donorLabel(t.v.donor) }] : []),
      { key: "evidence", label: "Evidence", render: t => (V4_SCHEMA ? evidenceV4(t.v) : evidence(t.v.tier)), value: t => (V4_SCHEMA ? (DISP_ORDER.indexOf(t.v.disp) * 10 + (EV_RANK[t.v.evGrade] || 9)) * 1e7 - t.v.fragments : (t.v.tier || 9) * 1e7 - t.v.fragments) },
      { key: "samples", label: "Samples", numeric: true, render: t => number(t.v.nsamples), value: t => t.v.nsamples },
    ], best, { id: "shared", limit: 10, rowHref: insertionHref, label: "Insertions that samples share, most samples first" }));
  return box;
}

// Sample × top-insertions matrix
const matrixState = { top: 40, columns: "rank", rows: "hits" };
function matrixBlock(filter) {
  const shown = select(filter);
  if (!shown.length) return null;
  const sizes = [20, 40, 80, 150].filter(size_ => size_ < shown.length), effTop = sizes.length ? (sizes.includes(matrixState.top) ? matrixState.top : shown.length <= matrixState.top ? shown.length : sizes.at(-1)) : shown.length, sites = () => {
    const list = shown.slice(0, effTop);
    return matrixState.columns === "shared" ? list.sort((a, b) => b.v.nsamples - a.v.nsamples || (a.v.tier || 9) - (b.v.tier || 9) || b.v.fragments - a.v.fragments || a.id - b.id) : matrixState.columns === "position" ? list.sort((a, b) => a.v.position - b.v.position) : list;
  };
  const lines = () => {
    const curSites = sites(), list = SAMPLES.filter(sample => stageOf(sample) === "done"), has = new Map(list.map(sample => [sample.name, curSites.filter(transfer => transfer.v.own.has(sample.name)).length]));
    if (matrixState.rows === "hits") {
      const withHits = list.filter(sample => (has.get(sample.name) ?? 0) > 0).sort((a, b) => has.get(b.name) - has.get(a.name));
      return withHits.length ? withHits : list;
    }
    return matrixState.rows === "found" ? list.sort((a, b) => has.get(b.name) - has.get(a.name)) : matrixState.rows === "name" ? list.sort((a, b) => a.name.localeCompare(b.name, "en", { numeric: true })) : list;
  };
  const again = (key, value) => { matrixState[key] = value; box.redraw(); };
  const siteName = transfer => `${donorShortLabel(transfer.v.donor, 16)} ${transfer.v.genes[0] ?? `${chromosomeLabel(transfer.chr)}:${fixed(transfer.v.at / 1e6, 1)}M`}`;
  const box = chart("matrix", "Which sample has which insertion", {
    hint: shown.length > effTop ? `The best ${number(effTop)} of ${number(shown.length)}.` : "",
    legend: levelLegend(h("span", "each square in the level of that sample alone")),
    draw: host => matrixChart(host, { rows: lines(), cols: sites(), size: 16, fit: true, rowLabel: sample => sample.name, colLabel: siteName, rowHref: sample => sampleHref(sample.name), colHref: transfer => insertionHref(transfer),
      cellHref: (sample, transfer) => insertionHref(transfer, { sample: sample.name }), cell: (sample, transfer) => { const row = transfer.v.own.get(sample.name); return row ? { tier: row.tier ?? transfer.v.tier } : null; },
      tip: (sample, transfer, value) => [`${donorCommonName(transfer.v.donor)} in ${sample.name}`, value ? `${sTierWord(value.tier)} from this sample alone, ${plural(transfer.v.own.get(sample.name).fragments, "fragment")}` : "not found in this sample", transfer.v.locusText],
      ariaLabel: `Which of ${plural(SAMPLES.length, "sample")} has each of ${plural(sites().length, "insertion")}. Arrow keys move over the squares and Enter opens the insertion. The table view lists the same.` }),
    table: () => ({ head: ["Insertion", "Place", "Evidence", "Samples that have it, each with its own level"], rows: sites().map(transfer => [h("a", { href: insertionHref(transfer) }, siteName(transfer)), transfer.v.locusText, sTierWord(transfer.v.tier), h("span.wrapok", transfer.v.rows.map(row => `${row.sample} (${sTierWord(row.tier)})`).join(", "))]) }),
    actions: h("div.menus", sizes.length ? choose("Show", [...sizes.map(size_ => [String(size_), `The best ${size_}`]), [String(shown.length), `All ${number(shown.length)}`]], String(effTop), value => again("top", Number(value))) : null,
      choose("Columns by", [["rank", "Evidence"], ["shared", "Samples that have it"], ["position", "Position"]], matrixState.columns, value => again("columns", value)), choose("Rows by", [["hits", "With hits only"], ["dataset", "Order of the run"], ["found", "Most of these"], ["name", "Name"]], matrixState.rows, value => again("rows", value))) });
  return box;
}

// ---------- One sample ----------

// Sample prev/next stepper and jump select
function sampleSteps(sample, href, all, text) {
  const at = SAMPLES.indexOf(sample), one = (offset, label) => { const other = SAMPLES[at + offset]; return h("a.btn", { href: other ? href(other.name) : undefined, "aria-disabled": other ? undefined : "true", "aria-label": `${label} sample${other ? `: ${other.name}` : ""}`, "data-key": `sample${offset}` }, offset < 0 ? icon("left") : null, label, offset > 0 ? icon("right") : null); };
  const jump = h("select", { "aria-label": "Jump to another sample", "data-key": "jump", onchange: event => goTo(href(event.target.value)) }, SAMPLES.map(each => h("option", { value: each.name }, each.name)));
  jump.value = sample.name;
  return h("div.stepper", h("a.back", { href: all }, icon("left"), text), SAMPLES.length > 1 ? h("div.steps", sMuted(`${number(at + 1)} of ${number(SAMPLES.length)}`), one(-1, "Previous"), jump, one(1, "Next")) : null);
}
function stageNotice(sample) {
  const stage = stageOf(sample);
  if (stage === "failed") return notice("bad", h("p", bold("This sample failed. "), "Nothing of it is in the results."), h("pre", messageOf(sample) || "No message was recorded."));
  if (stage !== "done") return notice("note", h("p", `${stalled ? "This sample was not finished when the run was last heard of" : "This sample is still being worked on"} (${stageWord(stage)}${noteOf(sample) ? `, ${noteOf(sample)}` : ""}). What it holds will appear here when it is done.`));
  return null;
}

const lrFactsBlock = s => { const m = s?.longread_summary; if (!m) return null; return block("Long-read summary", { id: "lr-summary" }, facts([
  { label: "Platform", value: String(m.platform || s.modality || "").toUpperCase() },
  m.mean_q20_read_len ? { label: "Mean Q20 read", value: `${number(Math.round(m.mean_q20_read_len))} bp` } : null,
  { label: "Effective cells", value: fixed(m.n_eff_lr ?? 0, 2) },
  { label: "5mC modbase", value: m.modbase_available ? "Available" : "No MM/ML" },
  { label: "Germline MEIs", value: number(m.germline_mei_hits ?? 0) },
  { label: "Somatic human TEs", value: number(m.human_te_somatic_k ?? 0) },
])); };
function viewSample(route) {
  const sample = BY_SAMPLE.get(route.args[0]);
  if (!sample) return notFound("There is no such sample", `No sample is called ${route.args[0] ?? ""} in these results.`, h("a", { href: address("samples") }, "All samples"), "samples");
  const name = sample.name, fixed_ = { sample: name }, filter = tidy({ ...filterFrom(route.query), ...fixed_ }), at = other => address(`sample/${encodeURIComponent(name)}`, { ...askOf(other), sample: "" }), root = h("div.stack");
  fillNode(root, [sampleSteps(sample, sampleHref, address("samples"), "All samples"),
    h("div.title", viewTitle(hTip(name, () => sampleHoverLines(sample))), h("p.sub", sampleGroupTag(sample) ? [sampleGroupTag(sample), " · "] : null, sampleModalityTag(sample, { showBulk: true }) ? [sampleModalityTag(sample, { showBulk: true }), " · "] : null, [sample.study ? hTip(`Study ${sample.study}`, () => [sample.study, sample.study_title || shortStudyDesc(sample) || "BioProject accession"]) : null, sample.accession && sample.accession !== name ? `Accession ${sample.accession}` : null, formatDepthX(sample) ? `${formatDepthX(sample)} WGS` : null, sample.sequenced ? `${number(sample.sequenced)} ${isLrSample(sample) ? "Q20 reads" : "pairs"}` : null].filter(Boolean).flatMap((p, i) => (i ? [" · ", p] : [p])), sample.sequenced ? [" · ", h("a", { href: qualityHref(name) }, "QC →")] : null), sampleDonorFacts(sample, { showMod: false }) ? h("p.sub.small", sampleDonorFacts(sample, { showMod: false })) : null, sample.description ? h("p.sub.small", sample.description) : null), stageNotice(sample)]);
  if (sample.sequenced === undefined) return finish(name, root, "samples");
  const lrBlk = lrFactsBlock(sample); if (lrBlk) root.append(lrBlk);
  root.append(h("section.stack-s", { "aria-label": "Its putative insertions" }, h("h2", "Putative insertions"), h("div.filters", gradeChips(filter, at), outcomeChips(filter, at), reasonChips(filter, at), donorChips(filter, at), tsdChips(filter, at)), listHead(filter, { at, fixed: fixed_ }), insertionsTable(filter, { at, fixed: fixed_, limit: 25 })));
  const own = sample.tiers ?? {}, mine = [1, 2, 3, 4, 5].filter(tier => own[tier]);
  if (SAMPLES.length > 1 && mine.length) root.append(pNote(tipQ("From this sample alone", V4_SCHEMA ? "Pooled verdicts combine reads across samples; this shows single-sample counts. Non-pass = Ambiguous, Compartment, Decoy / Vector, or Artifact." : "Listed levels pool reads across samples; this shows single-sample counts."), `: ${mine.map(tier => `${number(own[tier])} ${V4_SCHEMA ? T4_NAME[tier] : tierWord(tier)}`).join(", ")}.`));
  if (MULTI) root.append(donorsHere(sample, filter));
  const senBlk = sentinelBlock(sample);
  if (senBlk) root.append(senBlk);
  const jobs = (RUN.jobs ?? []).filter(job => job.sample === name);
  if (jobs.length) root.append(h("div.folds", fold("Run steps", () => { const host = h("div"); registerDraw(() => sampleTimeline(host, jobs), host); return h("div", host, tableFrom(jobsTable(jobs))); }, { id: "steps", hint: duration(wallTime(name)) })));
  return finish(name, root, "samples");
}
// Read count cell (or short-match note)
const readsCell = (donor, sample) => { const reads = READS.get(donor)?.get(sample)?.reads; return reads ? number(reads) : onlyShort(donor, sample) ? sMuted("only short matches") : "0"; };
// The donors that this sample has reads of: joined to human or only there
function donorsHere(sample, filter) {
  const foundByDonor = new Map();
  for (const transfer of select({ ...scopeOf(filter), sample: sample.name })) {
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
  return block("Donors in sample", { id: "donors-here" }, sortableTable([
    { key: "name", label: "Donor", render: row => tipOn(h("a.main", { href: donorHref(row.contig.name, { sample: sample.name }) }, donorShortLabel(row.contig.name, 36)), () => donorHoverLines(row.contig.name)), value: row => row.contig.label },
    { key: "found", label: "Calls", numeric: true, tip: `Reads with no calls mean the donor is in the DNA without a ${HOST()} junction (episome, vector, or contamination).`, render: row => tallyLink(row.found, { ...scopeOf(filter), sample: sample.name, donor: [row.contig.name] }), value: row => row.found },
    { key: "reads", label: "Reads", numeric: true, render: row => readsCell(row.contig.name, sample.name), value: row => row.reads?.reads ?? 0 },
    { key: "rate", label: "RPM", numeric: true, tip: "Donor DNA in this sample (reads / million, depth-adjusted)", render: row => perMillion(row.reads?.per_million, row.reads?.reads), value: row => row.reads?.per_million ?? 0 },
  ], rows, { id: "donors-here-table", limit: 10, rowHref: row => donorHref(row.contig.name, { sample: sample.name }), nothing: "No read of this sample matches a donor.", label: `Donors found in ${sample.name}` }));
}

// Steps of one sample in the run (JOBS comes from 10-model.js STAGE_DEF)

const jobKind = job => job.job.split(" ")[0];
const jobLabel = j => (JOBS[jobKind(j)]?.[0] ?? j.job) + (j.live ? " · running now" : "");
const wallTime = name => { const jobs = (RUN.jobs ?? []).filter(job => job.sample === name); return jobs.length ? top(jobs.map(job => job.end)) - least(jobs.map(job => job.start)) : null; };
function sampleTimeline(host, jobs) {
  host.replaceChildren();
  const width = widthOf(host), first = least(jobs.map(job => job.start)), last = top(jobs.map(job => job.end)), span = Math.max(1, last - first), x = moment => 2 + (moment - first) / span * (width - 4);
  const svg = chartSvg(width, 56, { role: "img", "aria-label": `The steps of this sample in the run: ${jobs.map(job => `${job.job} took ${clock(job.end - job.start)}`).join(", ")}.` });
  for (const job of jobs) {
    const [name, fill, desc] = JOBS[jobKind(job)] ?? [job.job, "var(--quiet)", ""], from = x(job.start), bar = sRect(from, 8, Math.max(3, x(job.end) - from - 1), 20, { rx: 3, fill, "fill-opacity": job.threads === 0 ? 0.5 : 1 });
    tipOn(bar, () => [name, desc, `${clock(job.start)} to ${clock(job.end)}, took ${clock(job.end - job.start)}`, job.threads === 0 ? "network I/O (0 CPU threads)" : plural(job.threads, "thread"), job.gb ? size(job.gb) : ""].filter(Boolean));
    svg.append(bar);
  }
  svg.append(sAxis(2, 36, width - 2, 36));
  for (const tick of ticks(first, last, width, 120)) svg.append(sAxis(x(tick), 36, x(tick), 40), sNum(clamp(x(tick), 16, width - 20), 53, clock(tick), { "text-anchor": "middle" }));
  host.append(svg, h("div.legend", unique(jobs.map(jobKind)).map(kind => { const item = h("span", h("i", { style: { background: JOBS[kind]?.[1] ?? "var(--quiet)" } }), JOBS[kind]?.[0] ?? kind); return JOBS[kind]?.[2] ? tipOn(item, JOBS[kind][2]) : item; })));
}
const jobsTable = jobs => ({ head: ["Step", "Threads", "Start", "End", "Took"], rows: jobs.map(job => [JOBS[jobKind(job)]?.[0] ?? job.job, job.threads, clock(job.start), clock(job.end), clock(job.end - job.start)]) });
