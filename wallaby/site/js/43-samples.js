// 43-samples: sample holdings, shared insertions, matrix, and sample page.

const ofPage = filter => tidy({ tier: filter.tier, kind: filter.kind, donor: filter.donor, group: filter.group, age: filter.age, mod: filter.mod, ctx: filter.ctx }); // what a page of totals can be asked

function sampleGroupBar(f, at) {
  if (!HAS_SAMPLE_GROUPS) return null;
  f = tidy(f); const rest = without(f, "group"), cur = curOf(f.group, "cohort", "control"), p = SAMPLE_GROUPS.filter(g => SAMPLES.some(s => SAMPLE_GROUP.get(s.name) === g.key) || cur.includes(g.key));
  const c = (t, k, tgt, on, n, m = null, tip = null) => { const el = h("a", { class: "chip", href: at({ ...rest, group: tgt }), "aria-current": on ? "true" : undefined, "data-val": k }, m, t, h("small", null, number(n))); return tip ? tipOn(el, tip) : el; };
  return h("div", { class: "choice", role: "group", "aria-label": "Sample group" }, h("span", { class: "label" }, "Group"), c("All", "", "", !f.group, SAMPLES.length), p.some(g => g.role === "control") && p.some(g => g.role === "cohort") ? c("Cohort only", "cohort", "cohort", f.group === "cohort", SAMPLES.filter(s => sampleGroupMatches(SAMPLE_GROUP.get(s.name) ?? "", "cohort")).length, null, SG_TIPS.cohort) : null, f.group === "control" ? c("Controls only", "control", "", true, SAMPLES.filter(s => sampleGroupMatches(SAMPLE_GROUP.get(s.name) ?? "", "control")).length) : null, p.map(g => c(g.label, g.key, toggleIn(cur, g.key).join(","), cur.includes(g.key), SAMPLES.filter(s => SAMPLE_GROUP.get(s.name) === g.key).length, h("i", { class: `kdot ${g.cls}`, "aria-hidden": "true" }), SG_TIPS[g.key])));
}
function sampleAgeChips(f, at) {
  if (!HAS_AGES) return null;
  f = tidy(f); const rest = without(f, "age"), cur = curOf(f.age, "known"), std = [...AGE_GROUPS.map(g => g.key), ...(SAMPLES.some(s => SAMPLE_AGE.get(s.name) == null) ? ["unknown"] : [])], keys = unique([...std, ...cur]);
  const lbl = k => AGE_GROUPS.find(g => g.key === k)?.label ?? (k === "unknown" ? "No age" : k === "known" ? "With age" : `${k.replace("-", "–")}y`), c = (t, k, tgt, on, n) => h("a", { class: "chip", href: at({ ...rest, age: tgt }), "aria-current": on ? "true" : undefined, "data-val": k }, t, h("small", null, number(n)));
  return h("div", { class: "choice", role: "group", "aria-label": "Donor age" }, h("span", { class: "label" }, "Age"), c("All", "", "", !f.age, SAMPLES.length), f.age === "known" ? c(lbl("known"), "known", "", true, SAMPLES.filter(s => ageMatches(SAMPLE_AGE.get(s.name) ?? null, "known")).length) : null, keys.map(k => { const nx = toggleIn(cur, k); return c(lbl(k), k, nx.length === std.length && std.every(x => nx.includes(x)) ? "" : nx.join(","), cur.includes(k), SAMPLES.filter(s => ageMatches(SAMPLE_AGE.get(s.name) ?? null, k)).length); }));
}
function sampleFacetBar(on, label, fld, order, labels, tips, f, at, getVal, keysFn) {
  if (!on) return null;
  f = tidy(f); const rest = without(f, fld), cur = curOf(f[fld]);
  const allowed = keysFn ? keysFn() : order.filter(k => SAMPLES.some(s => getVal(s) === k));
  const present = order.filter(k => allowed.includes(k) || cur.includes(k));
  if (present.length < 2 && !cur.length) return null;
  const c = (t, k, tgt, act, n, tip) => {
    const inside = [t, " ", h("small", null, number(n))];
    const el = !n && !act
      ? h("span", { class: "chip zero", title: tip ? undefined : "No samples yet" }, inside)
      : h("a", { class: "chip", href: at({ ...rest, [fld]: tgt }), "aria-current": act ? "true" : undefined, "data-val": k }, inside);
    return tip ? tipOn(el, tip) : el;
  };
  return h("div", { class: "choice", role: "group", "aria-label": label }, h("span", { class: "label" }, label === "Tissue context" ? "Context" : label), c("All", "", "", !f[fld], SAMPLES.length), present.map(k => { const nx = toggleIn(cur, k); return c(labels[k] ?? k, k, nx.length === present.length && present.every(x => nx.includes(x)) ? "" : nx.join(","), cur.includes(k), SAMPLES.filter(s => getVal(s) === k).length, tips?.[k]); }));
}
const sampleModBar = (f, at) => sampleFacetBar(HAS_MODALITIES, "Modality", "mod", MOD_ORDER, MOD_LABEL, MOD_TIPS, f, at, s => SAMPLE_MOD.get(s.name) ?? "bulk", activeModKeys);
const sampleCtxBar = (f, at) => sampleFacetBar(HAS_CONTEXTS, "Tissue context", "ctx", CTX_ORDER, CTX_LABEL, null, f, at, s => SAMPLE_CTX.get(s.name) ?? "other", activeCtxKeys);
function sentinelBlock(sample) {
  const sen = sample?.sentinel, sb = sentinelBadge(sample);
  if (!sen || !sb) return null;
  const listRows = (arr, kind) => arr.map(x => h("li", null, h("small", { class: `dtag ${kind === "unexp" ? (x.risk === "high" ? "bad" : x.risk === "moderate" ? "warn" : "muted") : "info"}` }, kind === "unexp" ? "Unexpected" : "Flora"), " ", bold(x.sp), ` — ${number(x.reads)} reads (${(x.frac * 100).toFixed(x.frac >= 0.01 ? 2 : 3)}%, ${x.risk})`));
  const items = [...listRows(sen.unexpected ?? [], "unexp"), ...listRows(sen.expected ?? [], "exp")];
  return block("Background species screen", { id: "sentinel", hint: [h("small", { class: `dtag ${sb.cls}` }, sb.label), ` · ${number(sen.checked)} unmapped reads checked`] },
    items.length ? h("ul", { class: "ev-bullets" }, items) : h("p", { class: "muted small" }, "No diagnostic non-human organism k-mers detected."));
}

function cohortSummaryBlock(filter, bySampleFiltered = new Map()) {
  if (SAMPLES.length < 2) return null;
  const hasMeta = SAMPLES.some(sample => sample.donor_age || sample.donor_age_years != null || sample.cell_line || sample.tissue || sample.study) || HAS_MODALITIES || HAS_SENTINEL;
  if (!hasMeta) return null;

  const brackets = [...AGE_GROUPS.map(g => ({ key: g.key, label: g.label, total: 0, withIns: 0, ins: 0 })), { key: "unknown", label: "Unrecorded", total: 0, withIns: 0, ins: 0 }];
  const gCounts = new Map(), gHits = new Map();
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
    if (hits) gHits.set(gCode, (gHits.get(gCode) ?? 0) + 1);
    if (sample.study) {
      let st = studyMap.get(sample.study);
      if (!st) { st = { study: sample.study, title: sample.study_title || "", count: 0, tissues: new Set(), ages: [] }; studyMap.set(sample.study, st); }
      st.count++;
      if (!st.title && sample.study_title) st.title = sample.study_title;
      if (sample.tissue) st.tissues.add(sample.tissue);
      if (age != null) st.ages.push(age);
    }
  }

  const maxB = Math.max(1, top(brackets.map(b => b.total))), maxH = 90;
  const ageChart = h("div", { class: "age-chart", role: "img", "aria-label": "Cohort samples by donor age bracket, highlighting samples with matching putative insertions" },
    brackets.map(b => {
      const totalH = b.total ? Math.max(4, Math.round(b.total / maxB * maxH)) : 0;
      const hitH = b.withIns ? Math.min(totalH, Math.max(3, Math.round(b.withIns / maxB * maxH))) : 0;
      const active = filter.age === b.key;
      const open = () => goTo(address("samples", askOf(ofPage({ ...filter, age: active ? "" : b.key }))));
      const col = h("div", {
        class: `age-col${b.total ? " go" : ""}${active ? " active" : ""}`,
        ...(b.total ? { role: "button", tabindex: "0", "aria-label": `Filter samples to age ${b.label} (${b.total})`, onclick: open, onkeydown: ev => { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); open(); } } } : {}),
      },
        h("span", { class: "age-n" }, b.total ? number(b.total) : ""),
        h("div", { class: "age-well", "aria-hidden": "true" },
          totalH ? h("div", { class: "age-bar", style: { height: `${totalH}px` } },
            hitH ? h("i", { class: "age-hit", style: { height: `${hitH}px` } }) : null) : null),
        h("span", { class: "age-lbl" }, b.label));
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
  const grpRows = h("div", { class: "reg-rows sg-rows", role: "list", "aria-label": "Sample counts by group" }, sources.map(s => {
    const share = s.n / tot * 100;
    const body = [
      h("span", { class: "reg-lbl" }, h("i", { class: `sw ${s.cls}`, "aria-hidden": "true" }), s.lbl),
      h("span", { class: "tg-track", "aria-hidden": "true" }, h("i", { class: s.cls, style: { width: `${Math.max(3, share).toFixed(1)}%` } })),
      h("span", { class: "tg-val" }, `${number(s.n)} (${percent(s.n / tot)})`),
    ];
    const row = s.key ? h("a", { class: "reg-row", role: "listitem", href: grpHref(s.key) }, body)
      : h("div", { class: "reg-row", role: "listitem" }, body);
    return tipOn(row, () => [s.lbl, SG_TIPS[s.key] || "", `${plural(s.n, "sample")} (${percent(s.n / tot)})${s.withIns ? ` · ${number(s.withIns)} with ≥1 insertion` : ""}`].filter(Boolean));
  }));
  return h("section", { class: "cohort-summary", "aria-label": "Cohort composition and donor age" },
    h("div", { class: "cs-card" },
      h("h3", null, "Donor age distribution"),
      ageChart,
      h("div", { class: "legend small cs-foot" },
        h("span", null, h("i", { class: "sw src-total" }), "All samples"),
        h("span", null, h("i", { class: "sw t2" }), "With ≥1 matching insertion"),
        HAS_AGES && (TRANSFERS.length || DOC?.ageing) ? h("a", { class: "age-jump", href: address("ageing") }, "Open Ageing Verdict page →") : null)),
    h("div", { class: "cs-card" },
      h("h3", null, "Sample groups & studies"),
      h("div", { class: "src-bar", role: "img", "aria-label": sources.map(s => `${s.lbl}: ${s.n}`).join(", ") },
        sources.map(s => h(s.key ? "a" : "i", { class: s.cls, style: { width: `${(s.n / tot * 100).toFixed(1)}%` }, ...(s.key ? { href: grpHref(s.key), title: `${s.lbl} (${number(s.n)})` } : {}) }))),
      grpRows,
      studyMap.size ? h("div", { class: "cs-studies cs-foot" },
        h("span", { class: "muted small" }, `${plural(studyMap.size, "BioProject")}: `),
        topStudies.map(st => {
          const ageSpan = st.ages.length ? `Age ${Math.round(least(st.ages))}${top(st.ages) !== least(st.ages) ? `–${Math.round(top(st.ages))}` : ""}` : "";
          const badge = h("span", { class: "study-badge" }, `${st.study} (${number(st.count)})`);
          tipOn(badge, () => [st.study, st.title ? short(st.title, 90) : "", [plural(st.count, "sample"), st.tissues.size ? listOf([...st.tissues], 3) : "", ageSpan].filter(Boolean).join(" · ")].filter(Boolean));
          return badge;
        }),
        restStudies.length ? tipOn(h("span", { class: "muted small tipq", tabindex: "0" }, `+${number(restStudies.length)} more`), () => [...restStudies.slice(0, 15).map(st => `${st.study} (${number(st.count)})`), ...(restStudies.length > 15 ? [`…and ${number(restStudies.length - 15)} more`] : [])]) : null) : null,
      HAS_MODALITIES || HAS_SENTINEL ? h("div", { class: "mod-strip small" },
        HAS_MODALITIES ? MOD_ORDER.map(k => [k, SAMPLES.filter(s => (SAMPLE_MOD.get(s.name) ?? "bulk") === k).length]).filter(([, n]) => n > 0).map(([k, n]) => h("a", { class: "study-badge", href: address("samples", askOf(ofPage({ ...filter, mod: k }))) }, `${MOD_LABEL[k]} (${number(n)})`)) : null,
        HAS_SENTINEL ? h("span", { class: "muted" }, `Background: ${number(SAMPLES.filter(s => s.sentinel).length)}/${number(SAMPLES.length)}`) : null) : null));
}

function viewSamples(route) {
  const filter = ofPage(filterFrom(route.query)), statusQ = ["done", "running", "queued", "failed"].includes(route.query.get("status")) ? route.query.get("status") : "";
  const at = (other, st = statusQ) => address("samples", { ...askOf(ofPage(other)), ...(st ? { status: st } : {}) }), root = h("div", { class: "stack" });
  const stages = groupedBy(SAMPLES, stageOf), done = stages.get("done")?.length ?? 0, failed = stages.get("failed")?.length ?? 0;
  const activeCnt = SAMPLES.filter(s => ["reading", "scanning", "archiving", "aligning", "evidence"].includes(stageOf(s))).length;
  const queuedCnt = SAMPLES.filter(s => ["queued", "waiting"].includes(stageOf(s))).length;
  const state = done === SAMPLES.length ? "all processed" : [...stages].map(([stage, list]) => `${number(list.length)} ${stageWord(stage)}`).join(", ");
  const target = META.cohort_target > SAMPLES.length ? ` (${number(done)}/${number(META.cohort_target)} target)` : "";
  const sub = !SAMPLES.length ? "No samples." : done === SAMPLES.length ? `${plural(SAMPLES.length, "sample")} · all processed${target}` : [`${plural(SAMPLES.length, "sample")} · `, tipOn(h("span", { class: "tipq", tabindex: "0" }, `${number(done)} processed${target}`), state)];
  root.append(subtabs("Samples views", [["Holdings & Cohort", address("samples", { ...askOf(filter), ...(statusQ ? { status: statusQ } : {}) }), true], ["Quality Control", qualityHref(), false]]),
    pageHead("Samples", sub, levelMenu(filter, other => at(other, statusQ))));
  const warn = notices({ overview: true });
  if (warn) root.append(warn);
  if (!SAMPLES.length) return finish("Samples", root, "samples");
  const hasStudy = SAMPLES.some(sample => sample.study);
  const hasOrder = SAMPLES.some(sample => sample.order != null);
  const hasWave = SAMPLES.some(sample => sample.wave);
  const bySampleFiltered = new Map();
  for (const transfer of select(filter)) {
    for (const sName of transfer.v.samples) {
      let bucket = bySampleFiltered.get(sName);
      if (!bucket) { bucket = []; bySampleFiltered.set(sName, bucket); }
      bucket.push(transfer);
    }
  }
  const statusMatch = s => {
    const st = stageOf(s);
    if (!statusQ) return true;
    if (statusQ === "done") return st === "done";
    if (statusQ === "failed") return st === "failed";
    if (statusQ === "queued") return st === "queued" || st === "waiting";
    return !["done", "failed", "queued", "waiting"].includes(st);
  };
  const donorIdsOf = sample => unique((bySampleFiltered.get(sample.name) ?? []).map(transfer => transfer.v.donor));
  const shownSamples = SAMPLES.filter(sample => statusMatch(sample) && (!filter.age || ageMatches(SAMPLE_AGE.get(sample.name) ?? null, filter.age)) && (!filter.group || sampleGroupMatches(SAMPLE_GROUP.get(sample.name) ?? "", filter.group)) && (!filter.mod || modMatches(SAMPLE_MOD.get(sample.name) ?? "bulk", filter.mod)) && (!filter.ctx || ctxMatches(SAMPLE_CTX.get(sample.name) ?? "other", filter.ctx)));
  const statusBar = h("div", { class: "choice", role: "group", "aria-label": "Processing status" },
    h("span", { class: "label" }, "Status"),
    [["", "All", SAMPLES.length], ["done", "Processed", done], ["running", "Running", activeCnt], ["queued", "Queued", queuedCnt], ...(failed ? [["failed", "Failed", failed]] : [])].map(([k, lbl, n]) =>
      h("a", { class: "chip", href: at(filter, k), "aria-current": statusQ === k ? "true" : undefined }, lbl, " ", h("small", null, number(n)))));
  const bars = [statusBar, sampleGroupBar(filter, at), sampleAgeChips(filter, at), sampleModBar(filter, at), sampleCtxBar(filter, at)].filter(Boolean);
  root.append(h("div", { class: "filters" }, ...bars));
  if (hasOrder || hasWave) root.append(h("p", { class: "small muted order-note" }, "Processing order: Wave 0 viral baselines first (HIV-1, HPV16/18, HBV, KSHV, HAdV-5/SV40) → interleaved clonal, HiFi, ONT, and matched bulk WGS waves. Outlined green rows are processed."));
  const summary = cohortSummaryBlock(filter, bySampleFiltered);
  if (summary) root.append(summary);
  const orderOf = sample => (sample.order != null ? sample.order : SAMPLES.indexOf(sample) + 1);
  root.append(sortableTable([
    ...(hasOrder ? [{ key: "order", label: "#", numeric: true, render: sample => number(orderOf(sample)), value: sample => orderOf(sample) }] : []),
    ...(hasWave ? [{ key: "wave", label: "Wave", render: sample => (sample.wave ? h("small", { class: "dtag info" }, sample.wave) : "–"), value: sample => String(sample.wave || "~") }] : []),
    { key: "name", label: "Sample", render: sample => [tipOn(h("a", { class: "main", href: sampleHref(sample.name) }, sample.name), () => sampleHoverLines(sample)), sampleModalityTag(sample) || sampleContextTag(sample) ? h("div", { class: "s-meta" }, sampleModalityTag(sample), sampleContextTag(sample)) : null, sample.accession && sample.accession !== sample.name ? h("small", null, sample.accession) : null, sampleDonorFacts(sample) ? h("small", null, sampleDonorFacts(sample)) : shortStudyDesc(sample) ? h("small", { title: sample.description }, shortStudyDesc(sample)) : null], value: sample => sample.name },
    ...(HAS_SAMPLE_GROUPS ? [{ key: "group", label: "Group", render: sample => sampleGroupTag(sample) ?? "–", value: sample => SAMPLE_GROUPS.findIndex(g => g.key === SAMPLE_GROUP.get(sample.name)) }] : []),
    ...(HAS_AGES ? [{ key: "age", label: "Age", numeric: true, render: sample => formatAgeShort(SAMPLE_AGE.get(sample.name) ?? null), value: sample => SAMPLE_AGE.get(sample.name) ?? -1 }] : []),
    ...(hasStudy ? [{ key: "study", label: "Study", render: sample => (sample.study ? hTip(sample.study, () => [sample.study, sample.study_title || shortStudyDesc(sample) || "BioProject accession"]) : "–"), value: sample => sample.study || "" }] : []),
    { key: "found", label: "Calls", numeric: true, tip: "Matching putative insertions in this sample", render: sample => (sample.sequenced === undefined ? "–" : tally({ ...filter, sample: sample.name })), value: sample => bySampleFiltered.get(sample.name)?.length ?? 0 },
    ...(MULTI ? [{ key: "donors", label: "Donors", wrap: true, render: sample => donorNameList(donorIdsOf(sample), 3), value: sample => donorIdsOf(sample).length }] : []),
    { key: "reach", label: SCREEN?.cells ? "Donor RPM" : "All-pair RPM", numeric: true, tip: SCREEN?.cells ? ["Donor DNA in sample", "Strong (≥30 bp) reads/M."] : ["All donor pairs/M", "Incl. 20–29 bp matches."], render: s => (SCREEN?.cells ? (s.sequenced === undefined ? "–" : (r => r?.reads ? perMillion(r.rpm, r.reads) : "0")(sampleStrongRpm(s))) : s.viral_fraction == null ? "–" : perMillion(s.viral_fraction * 1e6)), value: s => (SCREEN?.cells ? (s.sequenced === undefined ? -1 : (sampleStrongRpm(s)?.rpm ?? 0)) : (s.viral_fraction ?? -1)) },
    ...(HAS_DEPTH ? [{ key: "depth", label: "Depth", numeric: true, render: sample => formatDepthX(sample) || "–", value: sample => SAMPLE_DEPTH.get(sample.name)?.x ?? -1 }] : []),
    { key: "pairs", label: "Pairs", numeric: true, tip: "Total sequenced read pairs", render: sample => (sample.sequenced === undefined ? "–" : number(sample.sequenced)), value: sample => sample.sequenced ?? -1 },
    { key: "state", label: "State", render: sample => { const st = stageOf(sample); return [st === "done" ? h("small", { class: "dtag ok" }, "Processed") : stageMark(st), noteOf(sample) ? h("small", null, noteOf(sample)) : null]; }, value: sample => STAGES.indexOf(stageOf(sample)) },
    { key: "quality", label: "", render: sample => (sample.sequenced === undefined ? "" : h("a", { class: "see", href: qualityHref(sample.name) }, "Quality")) },
  ], shownSamples, { id: "samples", list: "samples", initial: hasOrder ? { key: "order", descending: false } : undefined, limit: SAMPLES.length <= 1000 ? SAMPLES.length : 100, rowHref: sample => sampleHref(sample.name), rowClass: sample => { const st = stageOf(sample); return st === "done" ? "processed-row" : st === "failed" ? "failed" : st === "queued" || st === "waiting" ? "queued-row" : "active-row"; }, label: "All samples" }));
  const doneSamples = SAMPLES.filter(sample => stageOf(sample) === "done");
  if (doneSamples.length > 1 && TRANSFERS.length) root.append(sharedBlock(filter, at), matrixBlock(filter));
  return finish("Samples", root, "samples");
}

// Insertions present in >=2 samples
function sharedBlock(filter, at) {
  const shared = { ...filter, shared: true }, rows = select(shared), box = block("Insertions that samples share", { id: "shared" });
  if (!rows.length) {
    const more = count({ ...shared, tier: "all" });
    box.append(h("p", null, count(filter) ? count(filter) === 1 ? `The one ${levelled(filter, 1)} is seen in one sample only.` : `None of the ${number(count(filter))} ${levelled(filter)} is seen in more than one sample.` : "There is none at this level.", more ? [" At every evidence level there ", more === 1 ? "is " : "are ", tally({ ...shared, tier: "all" }), "."] : null));
    return box;
  }
  const best = [...rows].sort((a, b) => b.v.nsamples - a.v.nsamples || a.v.rank - b.v.rank);
  box.append(h("p", null, tally(shared, found => plural(found, "insertion")), " in 2+ samples · ", tipQ("why shared?", "Shared sites may be real recurrent integrations or stretches where reads misalign in every sample.")),
    sortableTable([
      { key: "place", label: "Place", render: transfer => tipOn(h("a", { class: "main", href: insertionHref(transfer) }, transfer.v.locusText), () => chrHoverLines(transfer.chr)), value: transfer => transfer.v.position },
      ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: geneCell, value: transfer => transfer.v.genes[0] ?? "~" }] : []), ...(MULTI ? [{ key: "donor", label: "Donor", render: transfer => tipOn(h("span", null, donorShortLabel(transfer.v.donor)), () => donorHoverLines(transfer.v.donor)), value: transfer => donorLabel(transfer.v.donor) }] : []),
      { key: "evidence", label: "Evidence", render: transfer => evidence(transfer.v.tier), value: transfer => (transfer.v.tier || 9) * 1e7 - transfer.v.fragments },
      { key: "samples", label: "Samples", numeric: true, render: transfer => number(transfer.v.nsamples), value: transfer => transfer.v.nsamples },
    ], best, { id: "shared", limit: 10, rowHref: insertionHref, label: "Insertions that samples share, most samples first" }));
  return box;
}

// Sample × top-insertions matrix
const matrixState = { top: 40, columns: "rank", rows: "dataset" };
function matrixBlock(filter) {
  const shown = select(filter);
  if (!shown.length) return h("div");
  const sizes = [20, 40, 80, 150].filter(size_ => size_ < shown.length), effTop = sizes.length ? (sizes.includes(matrixState.top) ? matrixState.top : shown.length <= matrixState.top ? shown.length : sizes.at(-1)) : shown.length, sites = () => {
    const list = shown.slice(0, effTop);
    return matrixState.columns === "shared" ? list.sort((a, b) => b.v.nsamples - a.v.nsamples || a.v.rank - b.v.rank) : matrixState.columns === "position" ? list.sort((a, b) => a.v.position - b.v.position) : list;
  };
  const lines = () => {
    const list = SAMPLES.filter(sample => stageOf(sample) === "done"), has = new Map(list.map(sample => [sample.name, sites().filter(transfer => transfer.v.own.has(sample.name)).length]));
    return matrixState.rows === "found" ? list.sort((a, b) => has.get(b.name) - has.get(a.name)) : matrixState.rows === "name" ? list.sort((a, b) => a.name.localeCompare(b.name, "en", { numeric: true })) : list;
  };
  const again = (key, value) => { matrixState[key] = value; box.redraw(); };
  const siteName = transfer => `${donorShortLabel(transfer.v.donor, 16)} ${transfer.v.genes[0] ?? `${chromosomeLabel(transfer.chr)}:${fixed(transfer.v.at / 1e6, 1)}M`}`;
  const box = chart("matrix", "Which sample has which insertion", {
    hint: shown.length > effTop ? `The best ${number(effTop)} of ${number(shown.length)}.` : "",
    legend: levelLegend(h("span", null, "each square in the level of that sample alone")),
    draw: host => matrixChart(host, { rows: lines(), cols: sites(), size: 16, fit: true, rowLabel: sample => sample.name, colLabel: siteName, rowHref: sample => sampleHref(sample.name), colHref: transfer => insertionHref(transfer),
      cellHref: (sample, transfer) => insertionHref(transfer, { sample: sample.name }), cell: (sample, transfer) => { const row = transfer.v.own.get(sample.name); return row ? { tier: row.tier ?? transfer.v.tier } : null; },
      tip: (sample, transfer, value) => [`${donorCommonName(transfer.v.donor)} in ${sample.name}`, value ? `${tierInfo(value.tier).label} from this sample alone, ${plural(transfer.v.own.get(sample.name).fragments, "fragment")}` : "not found in this sample", transfer.v.locusText],
      ariaLabel: `Which of ${plural(SAMPLES.length, "sample")} has each of ${plural(sites().length, "insertion")}. Arrow keys move over the squares and Enter opens the insertion. The table view lists the same.` }),
    table: () => ({ head: ["Insertion", "Place", "Evidence", "Samples that have it, each with its own level"], rows: sites().map(transfer => [h("a", { href: insertionHref(transfer) }, siteName(transfer)), transfer.v.locusText, tierInfo(transfer.v.tier).label, h("span", { class: "wrapok" }, transfer.v.rows.map(row => `${row.sample} (${tierWord(row.tier)})`).join(", "))]) }),
    actions: h("div", { class: "menus" }, sizes.length ? choose("Show", [...sizes.map(size_ => [String(size_), `The best ${size_}`]), [String(shown.length), `All ${number(shown.length)}`]], String(effTop), value => again("top", Number(value))) : null,
      choose("Columns by", [["rank", "Evidence"], ["shared", "Samples that have it"], ["position", "Position"]], matrixState.columns, value => again("columns", value)), choose("Rows by", [["dataset", "Order of the run"], ["found", "Most of these"], ["name", "Name"]], matrixState.rows, value => again("rows", value))) });
  return box;
}

// ---------- One sample ----------

// Sample prev/next stepper and jump select
function sampleSteps(sample, href, all, text) {
  const at = SAMPLES.indexOf(sample), one = (offset, label) => { const other = SAMPLES[at + offset]; return h("a", { class: "btn", href: other ? href(other.name) : undefined, "aria-disabled": other ? undefined : "true", "aria-label": `${label} sample${other ? `: ${other.name}` : ""}`, "data-key": `sample${offset}` }, offset < 0 ? icon("left") : null, label, offset > 0 ? icon("right") : null); };
  const jump = h("select", { "aria-label": "Jump to another sample", "data-key": "jump", onchange: event => goTo(href(event.target.value)) }, SAMPLES.map(each => h("option", { value: each.name }, each.name)));
  jump.value = sample.name;
  return h("div", { class: "stepper" }, h("a", { class: "back", href: all }, icon("left"), text), SAMPLES.length > 1 ? h("div", { class: "steps" }, h("span", { class: "muted" }, `${number(at + 1)} of ${number(SAMPLES.length)}`), one(-1, "Previous"), jump, one(1, "Next")) : null);
}
function stageNotice(sample) {
  const stage = stageOf(sample);
  if (stage === "failed") return notice("bad", h("p", null, bold("This sample failed. "), "Nothing of it is in the results."), h("pre", null, messageOf(sample) || "No message was recorded."));
  if (stage !== "done") return notice("note", h("p", null, `${stalled ? "This sample was not finished when the run was last heard of" : "This sample is still being worked on"} (${stageWord(stage)}${noteOf(sample) ? `, ${noteOf(sample)}` : ""}). What it holds will appear here when it is done.`));
  return null;
}

function viewSample(route) {
  const sample = BY_SAMPLE.get(route.args[0]);
  if (!sample) return notFound("There is no such sample", `No sample is called ${route.args[0] ?? ""} in these results.`, h("a", { href: address("samples") }, "All samples"), "samples");
  const name = sample.name, fixed_ = { sample: name }, filter = tidy({ ...filterFrom(route.query), ...fixed_ }), at = other => address(`sample/${encodeURIComponent(name)}`, { ...askOf(other), sample: "" }), root = h("div", { class: "stack" });
  fillNode(root, [sampleSteps(sample, sampleHref, address("samples"), "All samples"),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, hTip(name, () => sampleHoverLines(sample))), h("p", { class: "sub" }, sampleGroupTag(sample) ? [sampleGroupTag(sample), " · "] : null, sampleModalityTag(sample) ? [sampleModalityTag(sample), " "] : null, sampleContextTag(sample) ? [sampleContextTag(sample), " · "] : null, [sample.study ? hTip(`Study ${sample.study}`, () => [sample.study, sample.study_title || shortStudyDesc(sample) || "BioProject accession"]) : null, sample.accession && sample.accession !== name ? `Accession ${sample.accession}` : null, formatDepthX(sample) ? `${formatDepthX(sample)} WGS` : null, sample.sequenced ? `${number(sample.sequenced)} pairs` : null].filter(Boolean).flatMap((p, i) => (i ? [" · ", p] : [p])), sample.sequenced ? [" · ", h("a", { href: qualityHref(name) }, "QC →")] : null), sampleDonorFacts(sample) ? h("p", { class: "sub small" }, sampleDonorFacts(sample)) : null, sample.description ? h("p", { class: "sub small" }, sample.description) : null), stageNotice(sample)]);
  if (sample.sequenced === undefined) return finish(name, root, "samples");
  root.append(h("section", { class: "stack-s", "aria-label": "Its putative insertions" }, h("h2", null, "Putative insertions"), h("div", { class: "filters" }, levelChips(filter, at), donorChips(filter, at), tsdChips(filter, at)), listHead(filter, { at, fixed: fixed_ }), insertionsTable(filter, { at, fixed: fixed_, limit: 25 })));
  const own = sample.tiers ?? {}, mine = [1, 2, 3, 4, 5].filter(tier => own[tier]);
  if (SAMPLES.length > 1 && mine.length) root.append(h("p", { class: "note" }, tipOn(h("span", { class: "tipq", tabindex: "0" }, "From this sample alone"), "Listed levels pool reads across samples; this shows tiers from this sample alone."), `: ${mine.map(tier => `${number(own[tier])} ${tierWord(tier)}`).join(", ")}.`));
  if (MULTI) root.append(donorsHere(sample, filter));
  const senBlk = sentinelBlock(sample);
  if (senBlk) root.append(senBlk);
  const jobs = (RUN.jobs ?? []).filter(job => job.sample === name);
  if (jobs.length) root.append(h("div", { class: "folds" }, fold("Run steps", () => { const host = h("div"); registerDraw(() => sampleTimeline(host, jobs), host); return h("div", null, host, tableFrom(jobsTable(jobs))); }, { id: "steps", hint: duration(wallTime(name)) })));
  return finish(name, root, "samples");
}
// Read count cell (or short-match note)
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
  return block("Donors in sample", { id: "donors-here" }, sortableTable([
    { key: "name", label: "Donor", render: row => tipOn(h("a", { class: "main", href: donorHref(row.contig.name, { sample: sample.name }) }, donorShortLabel(row.contig.name, 36)), () => donorHoverLines(row.contig.name)), value: row => row.contig.label },
    { key: "found", label: "Calls", numeric: true, tip: `Reads with no calls mean the donor is in the DNA without a ${HOST()} junction (episome, vector, or contamination).`, render: row => tally({ tier: filter.tier, sample: sample.name, donor: [row.contig.name] }), value: row => row.found },
    { key: "reads", label: "Reads", numeric: true, render: row => readsCell(row.contig.name, sample.name), value: row => row.reads?.reads ?? 0 },
    { key: "rate", label: "RPM", numeric: true, tip: "Donor DNA in this sample (reads / million, depth-adjusted)", render: row => perMillion(row.reads?.per_million, row.reads?.reads), value: row => row.reads?.per_million ?? 0 },
  ], rows, { id: "donors-here", limit: 10, rowHref: row => donorHref(row.contig.name, { sample: sample.name }), nothing: "No read of this sample matches a donor.", label: `Donors found in ${sample.name}` }));
}

// Steps of one sample in the run

const JOBS = {
  download: ["Downloading", "var(--line-2)", "Fetching raw sequencing reads from the archive"],
  unpack: ["Unpacking", "var(--quiet)", "Extracting compressed read files"],
  scan: ["Scanning for foreign DNA", "var(--donor)", "Checking all reads against the donor library and keeping matches"],
  archive: ["Saving compact backup", "var(--ok)", "Saving only unusual/non-human reads (~1 GB) to disk before deleting the raw download, so we can re-screen later without re-downloading"],
  "mm2-index": ["Building backup index", "var(--edge)", "One-time human genome index used to create compact backups"],
  recipient: ["Mapping to human genome", "var(--human)", "Placing donor-matching reads on human chromosomes"],
  evidence: ["Finding insertion sites", "var(--ink)", "Checking split reads, read pairs, and confidence scores"],
  index: ["Building genome index", "var(--edge)", "One-time search index for the reference genome"],
};
const jobKind = job => job.job.split(" ")[0];
const jobLabel = j => (JOBS[jobKind(j)]?.[0] ?? j.job) + (j.live ? " · running now" : "");
const wallTime = name => { const jobs = (RUN.jobs ?? []).filter(job => job.sample === name); return jobs.length ? top(jobs.map(job => job.end)) - least(jobs.map(job => job.start)) : null; };
function sampleTimeline(host, jobs) {
  host.replaceChildren();
  const width = widthOf(host), first = least(jobs.map(job => job.start)), last = top(jobs.map(job => job.end)), span = Math.max(1, last - first), x = moment => 2 + (moment - first) / span * (width - 4);
  const svg = s("svg", { class: "chart", width, height: 56, viewBox: `0 0 ${width} 56`, role: "img", "aria-label": `The steps of this sample in the run: ${jobs.map(job => `${job.job} took ${clock(job.end - job.start)}`).join(", ")}.` });
  for (const job of jobs) {
    const [name, fill, desc] = JOBS[jobKind(job)] ?? [job.job, "var(--quiet)", ""], from = x(job.start), bar = s("rect", { x: from, y: 8, width: Math.max(3, x(job.end) - from - 1), height: 20, rx: 3, fill, "fill-opacity": job.threads === 0 ? 0.5 : 1 });
    tipOn(bar, () => [name, desc, `${clock(job.start)} to ${clock(job.end)}, took ${clock(job.end - job.start)}`, job.threads === 0 ? "uses no threads: it waits on the line" : plural(job.threads, "thread"), job.gb ? size(job.gb) : ""].filter(Boolean));
    svg.append(bar);
  }
  svg.append(s("line", { class: "axis", x1: 2, x2: width - 2, y1: 36, y2: 36 }));
  for (const tick of ticks(first, last, width, 120)) svg.append(s("line", { class: "axis", x1: x(tick), x2: x(tick), y1: 36, y2: 40 }), s("text", { x: clamp(x(tick), 16, width - 20), y: 53, "text-anchor": "middle", class: "num" }, clock(tick)));
  host.append(svg, h("div", { class: "legend" }, unique(jobs.map(jobKind)).map(kind => { const item = h("span", null, h("i", { style: { background: JOBS[kind]?.[1] ?? "var(--quiet)" } }), JOBS[kind]?.[0] ?? kind); return JOBS[kind]?.[2] ? tipOn(item, JOBS[kind][2]) : item; })));
}
const jobsTable = jobs => ({ head: ["Step", "Threads", "Start", "End", "Took"], rows: jobs.map(job => [JOBS[jobKind(job)]?.[0] ?? job.job, job.threads, clock(job.start), clock(job.end), clock(job.end - job.start)]) });
