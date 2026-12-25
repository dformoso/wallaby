// 40-insertions: the first page: what was found, in one line, and the one table of putative insertions.

// ---------- The table: the columns of the first Wallaby, in its order, then the donor and how sure it is ----------

const breakable = name => name.replaceAll("_", "_\u200b"); // a long name such as chr17_KI270729v1_random may go over two lines
// `fixed`: what the page of the table is about, and so does not need a column of its own
function statusTag(transfer) {
  const kind = CONTIG.get(transfer.v.donor)?.kind;
  if (transfer.is_control || kind === "control") return h("small", { class: "dtag bad" }, "Control");
  if (transfer.is_vector || kind === "vector") return h("small", { class: "dtag muted" }, "Vector");
  if (transfer.human_repeat?.inside && (kind === "shared_te" || kind === "bacterial_te")) return h("small", { class: "dtag warn" }, "Known human TE");
  const fp = transfer.te_fingerprint;
  if (fp?.verdict === "canonical_transposition" || fp?.verdict === "canonical_te_insertion") return h("small", { class: "dtag ok" }, fp.terminal === "LTR" ? "TSD + LTR ✓" : "TSD + TIR ✓");
  if (fp?.verdict === "terminus_matched" || (fp?.termini_ok && !fp?.vector_risk)) return h("small", { class: "dtag ok" }, fp.terminal === "LTR" ? "LTR end" : fp.terminal === "TIR" ? "TIR end" : "TIR/LTR end");
  if (transfer.outside_known_human_te && (kind === "shared_te" || kind === "bacterial_te")) return h("small", { class: "dtag ok" }, "Outside human TE");
  return null;
}
function insertionColumns(fixed = {}) {
  const small = text => (text ? h("small", null, text) : null);
  return [
    fixed.sample ? (SAMPLES.length > 1 ? { key: "sample", label: "Also in", render: ({ v }) => (v.nsamples > 1 ? plural(v.nsamples - 1, "more sample") : "–"), value: ({ v }) => v.nsamples } : null)
      : { key: "sample", label: "Sample", render: transfer => { const { v } = transfer, sName = v.samples[0], studies = studyCountOf(transfer); const tag = sName ? tipOn(h("span", null, breakable(sName)), () => sampleHoverLines(sName)) : "–"; return [tag, sName ? sampleGroupTag(BY_SAMPLE.get(sName), { quietNormal: true }) : null, v.nsamples > 1 ? small(`and ${number(v.nsamples - 1)} more`) : null, studies >= 2 ? h("small", { class: "stag" }, `${number(studies)} studies`) : null]; }, value: ({ v }) => (v.nsamples > 1 ? `~${String(1e6 - v.nsamples).padStart(7, "0")}` : v.samples[0] ?? "") },
    { key: "id", label: "Locus ID", render: ({ id }) => String(id), value: ({ id }) => id },
    { key: "chr", label: "Chromosome", render: ({ chr }) => breakable(chr), value: ({ v }) => v.position },
    { key: "start", label: "Start", numeric: true, render: ({ start }) => number(start), value: ({ start }) => start },
    { key: "end", label: "End", numeric: true, render: ({ stop }) => number(stop), value: ({ stop }) => stop },
    { key: "pairs", label: "Read pairs that cross", numeric: true, render: ({ v }) => number(v.crossing), value: ({ v }) => v.crossing },
    ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: geneCell, value: ({ v }) => v.genes[0] ?? `~${v.nearest}` }] : []),
    ...(MULTI && !fixed.donor?.length ? [{ key: "donor", label: "Donor", render: transfer => { const { v } = transfer; return [kindDot(CONTIG.get(v.donor)?.kind), tipOn(h("span", null, donorShortLabel(v.donor)), () => donorHoverLines(v.donor)), statusTag(transfer)]; }, value: ({ v }) => donorLabel(v.donor) }] : []),
    { key: "evidence", label: "Evidence", render: ({ v }) => evidence(v.tier, v.flagCodes.slice(0, 2).map(cautionWord).join(", ") + (v.flagCodes.length > 2 ? `, ${v.flagCodes.length - 2} more` : "")), value: ({ v }) => v.rank },
    { key: "checks", label: "Checks", title: `One mark for each check of the numbers of the insertion${PROVEN_BY_ENGINE ? " and of the engine's own checks" : ""}: filled passed, dashed failed, a short bar does not apply. Open the insertion to see what each one asked.`, render: ({ v }) => fingerprint(v.checks), value: ({ v }) => v.place },
    { key: "reads", label: "", render: transfer => h("span", { class: "row-acts" }, h("a", { class: "see", href: insertionHref(transfer), "aria-label": `See the reads of insertion ${transfer.id}, ${donorLabel(transfer.v.donor)} at ${transfer.v.locusText}` }, "See reads"), h("button", { class: "copy-locus", type: "button", title: `Copy ${igvLocus(transfer)}`, "aria-label": `Copy locus ${igvLocus(transfer)}`, onclick: event => { event.stopPropagation(); copyText(igvLocus(transfer), "Locus copied"); } }, icon("copy"))) },
  ].filter(Boolean);
}
// The checks of an insertion as a row of small marks: solid passed, a dashed frame failed, a short bar does not apply (13-checks.js)
function fingerprint(checks) {
  const list = [...checks.states.map((state, at) => ({ state, label: CHECKS[at].label })), ...(checks.bonus ? [{ state: "pass", label: BONUS.label }] : [])];
  const compact = list.length > 8, cell = compact ? 5 : 6, gap = compact ? 1.5 : 2, width = list.length * (cell + gap) - gap;
  const svg = s("svg", { class: "fp", width, height: 12, viewBox: `0 0 ${width} 12`, role: "img", "aria-label": `${checks.passed} of ${checks.applicable} checks passed` });
  list.forEach((row, at) => {
    const na = row.state === "na", box = s("rect", { x: at * (cell + gap), y: na ? 5 : 1, width: cell, height: na ? 2 : 10, rx: compact ? 1.5 : 2, class: `fpc ${row.state}` }, s("title", null, `${row.label}: ${{ pass: "yes", fail: "no", na: "does not apply" }[row.state]}`));
    svg.append(box);
  });
  return h("span", { class: "fingerprint" }, svg, h("small", null, `${checks.passed}/${checks.applicable}`));
}
function geneCell(transfer) {
  const { genes, where, nearest } = transfer.v;
  if (!genes.length) return [h("span", { class: "muted" }, "between genes"), nearest ? [" ", tipOn(h("small", null, `near ${nearest}`), () => geneHoverLines(nearest))] : null];
  return [watch.has(transfer) ? h("span", { class: "star", title: "On your watchlist" }, icon("star")) : null, tipOn(h("span", null, short(genes[0], 22)), () => geneHoverLines(genes[0])), " ", h("small", null, [WHERE[where] ?? where, genes.length > 1 ? `and ${plural(genes.length - 1, "more gene")}` : ""].filter(Boolean).join(" "))];
}

// The list the reader last looked at, for "previous", "next" and the way back from an insertion: {filter, href}
let lastList = { filter: {}, href: "" };
// The insertions that a filter keeps, as the table. `at` makes an address of the page the table is on; `fixed` is what that page itself asks.
function insertionsTable(filter, { at = listHref, fixed = {}, limit = 100 } = {}) {
  const found = select(filter), rows = watch.names.length ? [...found.filter(watch.has), ...found.filter(transfer => !watch.has(transfer))] : found;
  lastList = { filter: tidy(filter), href: at(filter) };
  if (!rows.length) { shownOrder.set("insertions", []); return h("div", { "data-list": "insertions", "data-rows": 0 }, noInsertions(filter, { at, fixed })); }
  return sortableTable(insertionColumns(fixed), rows, { id: "insertions", list: "insertions", limit, rowHref: insertionHref, class: "cards", label: `Putative insertions, ${tierWords(filter)}` });
}
// An empty list says why it is empty, and leads to what there is
function noInsertions(filter, { at = listHref, fixed = {} } = {}) {
  const f = tidy(filter), ways = waysOut(f, fixed), asked = conditions(f).map(each => each.text), sample = f.sample && BY_SAMPLE.get(f.sample), text = [];
  if (f.sample && !sample) text.push(`No sample is called ${f.sample} in these results.`);
  else if (sample && stageOf(sample) !== "done") text.push(stageOf(sample) === "failed" ? "This sample failed, so nothing of it is in the results." : `This sample is not finished yet (${stageOf(sample)}).`);
  for (const name of f.donor) if (!CONTIG.has(name)) text.push(`No donor is called ${name} in these results.`);
  if (!TRANSFERS.length) { // nothing at all: say what was looked at
    const done = SAMPLES.filter(each => stageOf(each) === "done");
    return empty("Nothing to list", done.length ? `${plural(done.length, "sample")} ${done.length === 1 ? "was" : "were"} checked. ${plural(sum(done, "donor_pairs"), "read pair")} reach ${MULTI ? "a donor" : DONOR.name}, and ${number(sum(done, "crossing"))} of them also match ${HOST()} DNA, but no place in the genome has enough of these to count as an insertion.` : "No sample has finished yet.");
  }
  if (!ways.length && TRANSFERS.length) { // nothing here at any level: then the way is out of this page
    const all = count({}) ? {} : { tier: "all" };
    text.push("There is none at any evidence level.");
    ways.push({ filter: all, count: count(all), text: `the ${number(count(all))} of the whole run`, href: listHref(all) });
  }
  return empty(`0 ${GRADED ? tierWords(f) : "found"}${asked.length ? ` for ${listOf(asked)}` : ""}`, ...text,
    ways.length ? h("p", { class: "ways" }, "There are: ", ways.slice(0, 5).map(way => h("a", { class: "btn", href: way.href ?? at(way.filter), "data-count": way.count, "data-list": "insertions" }, `Show ${way.text}`))) : "");
}

// ---------- What the list shows, and the choices ----------

// The calls of a list that the engine's checks held back (it called them confirmed or probable by its earlier rule and they lowered them to possible), as a link to only those.
// Not where the list is of one caution already (the number would no longer be of these rows), and not on a page that cannot ask for a caution (the map of the chromosomes).
function heldLink(filter, at) {
  const f = tidy(filter), only = { ...f, caution: "held" };
  if (f.caution || !count(only) || !parseHash(at(only)).query.has("caution")) return null;
  return h("span", { class: "small heldlink" }, tally(only, found => [bold(number(found)), ` of these ${found === 1 ? "was" : "were"} held back by the checks: show only ${found === 1 ? "it" : "them"}`], { at }));
}
function listHead(filter, { at = listHref, fixed = {} } = {}) {
  const f = tidy(filter), found = count(f), loose = conditions(f).filter(({ field }) => !(field in fixed));
  return h("div", { class: "listhead" },
    h("p", { role: "status", "data-total": found }, bold(number(found)), ` ${insertionWord(found)}`, GRADED ? `: ${tierWords(f)}` : ""),
    loose.map(({ field, text }) => { const pill = h("a", { class: "pill", href: at(without(f, field)), "aria-label": `Leave out the condition: ${text}` }, text, icon("x")); return field === "donor" && typeof pill?.addEventListener === "function" ? tipOn(pill, () => (f.donor.length === 1 ? donorHoverLines(f.donor[0]) : f.donor.map(donorCommonName))) : pill; }),
    loose.length > 1 ? h("a", { class: "small", href: at({ ...fixed, tier: f.tier }) }, "Clear") : null,
    heldLink(f, at),
    found ? h("a", { class: "small order", href: at({ ...f, order: f.order ? "" : "engine" }), "data-key": "order" }, f.order ? "Ordered by the engine's level: order by checks instead" : "Ordered by fewest failed checks: order by the engine's level instead") : null,
    found ? h("div", { class: "row end" },
      h("button", { class: "btn quiet", type: "button", title: "Download as IGV/UCSC 6-column BED track", onclick: () => download(`${f.sample || META.dataset || "wallaby"}-insertions.bed`, insertionsBed(select(f), f.sample || META.dataset || "Wallaby"), "text/plain") }, icon("download"), "BED"),
      h("button", { class: "btn quiet", type: "button", onclick: () => download(`${f.sample || META.dataset || "wallaby"}-insertions.csv`, insertionsCsv(select(f), f.sample)) }, icon("download"), "Download as CSV")) : null);
}

const DONOR_CHIPS = 5;
function levelChips(filter, at = listHref) {
  if (!GRADED) return null;
  return h("div", { class: "choice", role: "group", "aria-label": "Evidence level" }, h("span", { class: "label" }, "Evidence"),
    tierChoices(filter).map(choice => { const tiers = tiersOf(choice); return chip(tiers ? upper(tierWords(choice)) : "All", { href: at(choice), count: count(choice), current: sameFilter(choice, filter), key: `tier-${choice.tier}`, mark: tiers?.length === 1 ? strength(tiers[0]) : null }); }));
}
function kindChips(filter, at = listHref, list = "insertions") {
  if (!MULTI || KINDS.length < 2) return null;
  const f = tidy(filter), base = { ...f, kind: "", family: "", donor: [] };
  const hasNonBio = KINDS.some(kind => !isBioKind(kind));
  const chips = [chip("All", { href: at(base), count: sizeOf(list, base), current: !f.kind, key: "kind-", list })];
  if (hasNonBio) {
    const bioFilter = { ...base, kind: "bio" };
    const nBio = sizeOf(list, bioFilter);
    if (nBio || sizeOf(list, { ...NO_FILTER, kind: "bio" }) || f.kind === "bio") {
      chips.push(chip("Biological only", { href: at(bioFilter), count: nBio, current: f.kind === "bio", key: "kind-bio", list }));
    }
  }
  for (const kind of KINDS) {
    const kf = { ...base, kind }, n = sizeOf(list, kf), usual = sizeOf(list, { ...NO_FILTER, kind });
    if (n || usual || f.kind === kind) chips.push(chip(kindName(kind), { href: at(kf), count: n, current: f.kind === kind, key: `kind-${kind}`, mark: kindDot(kind), list }));
  }
  return h("div", { class: "choice", role: "group", "aria-label": "Category" }, h("span", { class: "label" }, "Category"), chips);
}
function donorChips(filter, at = listHref, list = "insertions") {
  if (!MULTI || byDonor.size < 2) return null;
  const f = tidy(filter), rest = without(f, "donor"), all = donorChoices(f, list), rows = all.filter(row => row.count || row.usual), chosen = f.donor.length === 1 ? f.donor[0] : "";
  let shown = rows.slice(0, DONOR_CHIPS);
  if (chosen && !shown.some(row => row.name === chosen)) shown = [...shown.slice(0, DONOR_CHIPS - 1), rows.find(row => row.name === chosen) ?? { name: chosen, count: sizeOf(list, f) }];
  const more = all.filter(row => row.count && !shown.some(each => each.name === row.name));
  return h("div", { class: "choice", role: "group", "aria-label": "Donor" }, h("span", { class: "label" }, "Donor"),
    chip("All", { href: at(rest), count: sizeOf(list, rest), current: !f.donor.length, key: "donor-", list }),
    shown.map(row => { const node = chip(donorShortLabel(row.name), { href: at({ ...f, donor: [row.name] }), count: row.count, current: row.name === chosen, title: "", key: `donor-${row.name}`, list }); return typeof node?.addEventListener === "function" ? tipOn(node, () => [...donorHoverLines(row.name), ...(!row.count ? ["None under these conditions"] : [])]) : node; }),
    f.donor.length > 1 ? (() => { const node = chip(f.donor.map(name => donorShortLabel(name, 18)).join(" or "), { href: at(f), count: sizeOf(list, f), current: true, title: "", key: "donor-several", list }); return typeof node?.addEventListener === "function" ? tipOn(node, () => f.donor.map(donorCommonName)) : node; })() : null,
    more.length ? menu("More donors", [{ text: `${number(more.length)} more`, href: at(f), current: true }, ...more.map(row => ({ text: donorShortLabel(row.name, 28), title: donorCommonName(row.name), group: kindName(CONTIG.get(row.name)?.kind ?? "donor"), href: at({ ...f, donor: [row.name] }), count: row.count }))], { key: "donor-more", list }) : null);
}
function sampleGroupChips(f, at = listHref, list = "insertions") {
  if (!HAS_SAMPLE_GROUPS) return null;
  f = tidy(f); const rest = without(f, "group"), p = SAMPLE_GROUPS.filter(g => SAMPLES.some(s => SAMPLE_GROUP.get(s.name) === g.key) || f.group === g.key), base = list === "insertions" ? select(rest) : null, nOf = c => (base ? base.filter(t => t.v.samples.some(n => sampleGroupMatches(SAMPLE_GROUP.get(n) ?? "", c))).length : sizeOf(list, { ...rest, group: c }));
  return h("div", { class: "choice", role: "group", "aria-label": "Sample group" }, h("span", { class: "label" }, "Sample group"), chip("All", { href: at(rest), count: base ? base.length : sizeOf(list, rest), current: !f.group, key: "group-", list }), p.some(g => g.role === "control") && p.some(g => g.role === "cohort") ? chip("Cohort only", { href: at({ ...rest, group: "cohort" }), count: nOf("cohort"), current: f.group === "cohort", key: "group-cohort", list }) : null, p.map(g => chip(g.label, { href: at({ ...rest, group: g.key }), count: nOf(g.key), current: f.group === g.key, key: `group-${g.key}`, mark: h("i", { class: `kdot ${g.cls}`, "aria-hidden": "true" }), list })));
}
function ageChips(filter, at = listHref, list = "insertions") {
  if (!HAS_AGES) return null;
  const f = tidy(filter), rest = without(f, "age");
  const hasUnknown = SAMPLES.some(sample => SAMPLE_AGE.get(sample.name) == null);
  const standardKeys = [...AGE_GROUPS.map(g => g.key), ...(hasUnknown ? ["unknown"] : [])];
  const keys = f.age && !standardKeys.includes(f.age) ? [...standardKeys, f.age] : standardKeys;
  const counts = new Map(keys.map(k => [k, 0]));
  let total = 0;
  if (list === "insertions") {
    const base = select(rest);
    total = base.length;
    for (const t of base) {
      const ages = t.v.samples.map(name => SAMPLE_AGE.get(name) ?? null);
      for (const k of keys) if (ages.some(a => ageMatches(a, k))) counts.set(k, (counts.get(k) ?? 0) + 1);
    }
  } else {
    total = sizeOf(list, rest);
    for (const k of keys) counts.set(k, sizeOf(list, { ...rest, age: k }));
  }
  const labelOf = k => AGE_GROUPS.find(g => g.key === k)?.label ?? (k === "unknown" ? "No age" : k === "known" ? "With age" : `${k.replace("-", "–")}y`);
  return h("div", { class: "choice", role: "group", "aria-label": "Donor age" }, h("span", { class: "label" }, "Donor age"),
    chip("All", { href: at(rest), count: total, current: !f.age, key: "age-", list }),
    keys.map(k => chip(labelOf(k), { href: at({ ...rest, age: k }), count: counts.get(k) ?? 0, current: f.age === k, key: `age-${k}`, list })));
}
// A menu of one field of the filter: everything, then each value with the rows it would leave
function fieldMenu(label, field, everything, values, filter, at, list = "insertions") {
  const f = tidy(filter), rest = without(f, field);
  const fast = list === "insertions" && FACET_FIELDS.has(field) ? facetCounts(f, field) : null;
  const countOf = value => (fast ? (fast.counts.get(String(value)) ?? 0) : sizeOf(list, { ...f, [field]: value }));
  const totalCount = fast ? fast.total : sizeOf(list, rest);
  const options = [{ text: everything, href: at(rest), count: totalCount, current: !f[field] }, ...values.map(({ value, text }) => ({ text, href: at({ ...f, [field]: value }), count: countOf(value), current: String(f[field]) === String(value) }))];
  if (!options.some(option => option.current)) options.push({ text: conditions(f).find(each => each.field === field)?.text ?? String(f[field]), href: at(f), count: sizeOf(list, f), current: true });
  return menu(label, options.filter(option => option.count || option.current), { key: `menu-${field}`, list });
}
function searchField(filter, at = listHref) {
  const f = tidy(filter);
  const input = h("input", { type: "search", value: f.q, "data-key": "list-search", placeholder: "Gene, place, sample or ID", autocomplete: "off", spellcheck: "false",
    oninput: debounce(event => { if (input.isConnected) goTo(at({ ...f, q: input.value }), { keep: true, replace: true }); }, 220) });
  return h("label", { class: "menu grow" }, h("span", null, "Find in this table"), input);
}
function moreFilters(filter, at = listHref) {
  const f = tidy(filter), on = conditions(f).filter(({ field }) => ["sample", "chr", "where", "caution", "shared"].includes(field)).length;
  const codes = unique(TRANSFERS.flatMap(transfer => transfer.v.flagCodes));
  return fold("More filters", () => h("div", { class: "menus" },
    SAMPLES.length > 1 ? fieldMenu("Sample", "sample", "All samples", SAMPLES.map(sample => ({ value: sample.name, text: sample.name })), f, at) : null,
    fieldMenu("Chromosome", "chr", "All chromosomes", [...unique(TRANSFERS.map(transfer => transfer.chr))].sort((a, b) => (CHROM.get(a)?.index ?? 999) - (CHROM.get(b)?.index ?? 999)).map(chr => ({ value: chr, text: chr })), f, at),
    ANNOTATED ? fieldMenu("Lies in", "where", "Anywhere", unique(TRANSFERS.map(transfer => transfer.v.where).filter(Boolean)).sort().map(where => ({ value: where, text: upper(WHERE[where] ?? where) })), f, at) : null,
    SAMPLES.length > 1 ? fieldMenu("Seen in", "shared", "Any number of samples", [{ value: true, text: "2 or more samples" }], f, at) : null,
    codes.length ? fieldMenu("Cautions", "caution", "With or without", [{ value: "none", text: "Without cautions" }, { value: "any", text: "With a caution" }, ...codes.map(code => ({ value: code, text: upper(cautionWord(code)) }))], f, at) : null,
    ANNOTATED ? watchField() : null), { id: "more-filters", hint: on ? `${on} on` : `${SAMPLES.length > 1 ? "sample, " : ""}chromosome, ${ANNOTATED ? "place in a gene, " : ""}cautions`, counted: true });
}
// Genes to watch: their rows come first, with a star. No row comes or goes.
function watchField() {
  const box = h("div", { class: "watch" }), add = text => { for (const name of text.split(/[\s,;]+/)) watch.add(name); render({ keep: true }); };
  box.append(h("label", { class: "menu" }, h("span", null, "Genes to watch, listed first"), h("input", { type: "text", "data-key": "watch", placeholder: "Such as MYC, then Enter", autocomplete: "off", spellcheck: "false", onkeydown: event => { if (event.key === "Enter" && event.target.value.trim()) { const text = event.target.value; event.target.value = ""; add(text); } } })),
    ...watch.names.map(name => h("button", { class: "pill", type: "button", "aria-label": `Stop watching ${name}`, onclick: () => { watch.remove(name); render({ keep: true }); } }, icon("star"), name, icon("x"))));
  return box;
}
function filterBar(filter, { at = listHref } = {}) {
  const f = tidy(filter);
  return h("div", { class: "filters" }, levelChips(f, at), kindChips(f, at), donorChips(f, at), ageChips(f, at), sampleGroupChips(f, at),
    h("div", { class: "menus line finder" }, moreFilters(f, at), searchField(f, at)));
}

// ---------- The first page ----------

// The answer in one line
function headline() {
  const rows = select({}), samples = unique(rows.flatMap(transfer => transfer.v.samples)).length, where = SAMPLES.length === 1 ? "in 1 sample" : `in ${number(samples)} of ${plural(SAMPLES.length, "sample")}`;
  if (!rows.length) return TRANSFERS.length ? "No confirmed, probable or possible insertion" : "No putative insertion found";
  return `${number(rows.length)} ${MAIN && MAIN[0] === 3 ? "possible" : "putative"} ${rows.length === 1 ? "insertion" : "insertions"} ${where}${following ? " so far" : ""}`;
}
// The calls that the engine's checks held back, told under the headline when the table that opens does not hold them: how many, and the way to them
const HELD_ALL = { caution: "held", tier: "all" };
function heldNote(filter) {
  if (filter?.caution === "held") return null;
  const found = count(HELD_ALL);
  if (!found || count({ caution: "held" })) return null; // none; or some are in the table that opens, which says so in its own head
  return h("p", { class: "sub", "data-held": found }, tally(HELD_ALL, n => [bold(number(n)), ` more ${n === 1 ? "was" : "were"} held back by the checks: show ${n === 1 ? "it" : "them"}`]),
    ". The engine's earlier rule called ", found === 1 ? "it" : "them", " confirmed or probable; its checks lowered ", found === 1 ? "it" : "them", " to possible, and the reads are kept.");
}
function howToRead() {
  const host = HOST(), donors = MULTI ? "a donor" : DONOR.name, held = count(HELD_ALL);
  return fold("How to read this page", () => h("ol", { class: "how" },
    h("li", null, bold("Each row is one putative insertion: "), `a place in the ${host} genome where reads suggest that DNA of ${donors} is built in.`),
    h("li", null, bold("Evidence says how sure the reads make us. "), "The table opens with ", levelled({}), "; the buttons above it show the others."),
    h("li", null, bold("Click a row to see its reads, "), `drawn as ${upper(host)} | Donor | ${upper(host)}. A read that changes colour shows the base where the two genomes meet. `, h("a", { href: address("help") }, "What the words mean")),
    h("li", null, bold("Checks are the row of small marks. "), `Each mark is one check of the numbers (is the join read through, how far do the reads reach, and so on): filled passed, dashed failed, a short bar does not apply.${PROVEN_BY_ENGINE ? " Some are the engine's own (the join read through on its own, the pairs that can be shown to count, the donor in every sample that shows the place): where the engine says one failed, the mark fails too." : ""} The table opens with the insertions whose reads are kept, those with a join read through first, then the fewest failed checks; an insertion's own page says what each mark asked.`),
    held ? h("li", null, bold("Held back is a caution on a call that the engine lowered. "), `Its earlier rule called the call confirmed or probable; the engine's checks found that the join is not read through on its own, or that too few pairs can be shown to count, or that a sample that shows the place lacks the donor, and lowered it to possible. Such a call comes after the calls that fail as many checks and are not held back. `,
      tally(HELD_ALL, n => `Show the ${plural(n, "call")} held back`)) : null), { id: "how", remember: "how", counted: true });
}
function datasetLine() {
  const part = (label, value) => h("div", null, h("dt", null, label), h("dd", null, value));
  const done = SAMPLES.filter(sample => stageOf(sample) === "done").length;
  return h("dl", { class: "dataset" }, META.dataset ? part("Dataset", META.dataset) : null, META.cohort_target > 0 ? part("Cohort", `${number(done)} / ${number(META.cohort_target)} WGS`) : null, part("Donor", MULTI ? `${DONOR.name} (${number(CONTIGS.length)} sequences)` : DONOR.name), part("Recipient", RECIP.name));
}

function viewInsertions(route) {
  const filter = filterFrom(route.query), root = h("div", { class: "stack" });
  root.append(h("div", { class: "answer" }, h("h1", { id: "view-title", tabindex: "-1", "data-answer": count({}) }, headline()), datasetLine(),
    MAIN?.[0] === 3 ? h("p", { class: "sub" }, "None is confirmed or probable, so the table opens with the possible ones: places to look at, not findings.") : null, heldNote(filter)));
  const warn = notices();
  if (warn) root.append(warn);
  root.append(howToRead());
  if (TRANSFERS.length) {
    root.append(filterBar(filter));
    const overview = overviewBlock(filter);
    if (overview) root.append(overview);
    if (!select({}).length && sameFilter(filter, {})) root.append(insertionsTable(filter)); // nothing worth listing: the empty table says what there is
    else root.append(h("section", { class: "stack-s", "aria-label": "Putative insertions" }, listHead(filter), insertionsTable(filter)));
  } else root.append(insertionsTable(filter));
  const loose = selectPlaces(filter).length;
  root.append(h("div", { class: "after" },
    TRANSFERS.length ? h("p", null, bold("Read pairs that cross "), `are pairs whose two reads, taken together, match both genomes: ${HOST()} and donor.`) : null,
    loose ? h("p", null, "Not in this table: ", tally(filter, found => plural(found, "more place"), { list: "places" }), ` where reads of both genomes gather. Every one of those reads fits several places in the ${HOST()} genome, so none of them counts as an insertion.`) : null,
    TRANSFERS.length ? h("p", null, "The same insertions, seen another way: ", h("a", { href: address("samples") }, "sample by sample"), ", ", h("a", { href: address("donors") }, "donor by donor"), ANNOTATED ? [", ", h("a", { href: address("genes") }, "gene by gene")] : null, ", ", h("a", { href: address("genome") }, "along the chromosomes"), ".") : null));
  return finish("Putative insertions", root, "insertions");
}

// ---------- Places where reads of both genomes gather but nothing counts as an insertion ----------

function viewPlaces(route) {
  const filter = filterFrom(route.query), rows = selectPlaces(filter), asked = conditions(filter), root = h("div", { class: "stack" });
  root.append(pageHead("Places that do not count as insertions", `Reads of both genomes gather here, but every read fits several places in the ${HOST()} genome, so they cannot say where the donor DNA sits. They are kept so that nothing is hidden.`),
    h("div", { class: "listhead" }, h("p", { role: "status", "data-total": rows.length }, bold(number(rows.length)), ` ${rows.length === 1 ? "place" : "places"}`), asked.map(({ field, text }) => { const pill = h("a", { class: "pill", href: placesHref(without(filter, field)), "aria-label": `Leave out the condition: ${text}` }, text, icon("x")); return field === "donor" && typeof pill?.addEventListener === "function" ? tipOn(pill, () => (filter.donor.length === 1 ? donorHoverLines(filter.donor[0]) : filter.donor.map(donorCommonName))) : pill; })),
    rows.length ? sortableTable([
      { key: "sample", label: "Sample", render: locus => breakable(locus.sample), value: locus => locus.sample },
      { key: "chr", label: "Chromosome", render: locus => breakable(locus.chr), value: locus => (CHROM.get(locus.chr)?.index ?? 999) * 1e10 + locus.start },
      { key: "start", label: "Start", numeric: true, render: locus => number(locus.start), value: locus => locus.start },
      { key: "end", label: "End", numeric: true, render: locus => number(locus.stop), value: locus => locus.stop },
      { key: "pairs", label: "Read pairs that cross", numeric: true, render: locus => number(locus.pairs), value: locus => locus.pairs },
      ...(ANNOTATED ? [{ key: "gene", label: "Gene", render: locus => (locus.genes ? short(locus.genes, 40) : h("span", { class: "muted" }, locus.nearest ? `near ${locus.nearest}` : "between genes")), value: locus => locus.genes || `~${locus.nearest ?? ""}` }] : []),
      ...(MULTI ? [{ key: "donor", label: "Donor", render: locus => tipOn(h("span", null, donorShortLabel(donorOfLocus(locus))), () => donorHoverLines(donorOfLocus(locus))), value: locus => donorLabel(donorOfLocus(locus)) }] : []),
      { key: "reads", label: "", render: locus => h("a", { class: "see", href: placeHref(locus) }, "See reads") },
    ], rows, { id: "places", list: "places", initial: { key: "pairs", descending: true }, rowHref: placeHref, class: "cards", label: "Places that do not count as insertions" })
      : h("div", { "data-list": "places", "data-rows": 0 }, empty("No such place", h("p", { class: "ways" }, asked.length ? h("a", { class: "btn", href: placesHref({}) }, "Show all of them") : h("a", { class: "btn", href: listHref({}) }, "The putative insertions")))));
  return finish("Places that do not count", root, "insertions");
}
