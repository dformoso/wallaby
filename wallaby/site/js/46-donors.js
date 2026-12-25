// 46-donors: the donor sequences that the run looked for: which were found, in which samples, and each one with its genes, joins, depth and bases.

// ---------- The list ----------

// What the list of donors is asked: {q, kind, family, all: also those that no sample has, tier: the evidence level that its insertions are counted at}
const donorAsk = ask => ({ q: ask.q, kind: ask.kind, family: ask.family || "", all: ask.all, tier: tidy({ tier: ask.tier }).tier });
const donorAskFrom = query => ({ q: query.get("q") ?? "", kind: KINDS.includes(query.get("kind")) ? query.get("kind") : "", family: query.get("family") ?? "", all: query.get("all") === "1", tier: filterFrom(query).tier });
const isFound = contig => READS.has(contig.name) || byDonor.has(contig.name);
function selectDonors({ q = "", kind = "", family = "", all = false } = {}) {
  const text = q.trim().toLowerCase(), fam = family.trim().toLowerCase();
  return CONTIGS.filter(contig => (all || isFound(contig)) && (!kind || contig.kind === kind) && (!fam || donorFamily(contig.name).toLowerCase() === fam) && (!text || `${contig.label} ${contig.id} ${contig.name} ${donorFamily(contig.name)} ${Object.values(contig.info ?? {}).join(" ")}`.toLowerCase().includes(text)));
}

function viewDonors(route) {
  if (route.args[0] === "samples") return viewMatrix(route);
  if (!MULTI && CONTIGS.length === 1) return viewDonor({ ...route, args: [CONTIGS[0].name] });
  const ask = donorAskFrom(route.query), at = more => address("donors", donorAsk({ ...ask, ...more }));
  const donorCounts = new Map(), insByKind = new Map();
  for (const transfer of select({ tier: ask.tier })) {
    donorCounts.set(transfer.v.donor, (donorCounts.get(transfer.v.donor) ?? 0) + 1);
    const kind = CONTIG.get(transfer.v.donor)?.kind ?? "donor";
    insByKind.set(kind, (insByKind.get(kind) ?? 0) + 1);
  }
  const rows = selectDonors(ask).map(contig => ({ contig, ...donorReads(contig.name), found: donorCounts.get(contig.name) ?? 0 })).sort((a, b) => b.found - a.found || b.perMillion - a.perMillion || a.contig.index - b.contig.index);
  const root = h("div", { class: "stack" }), joined = donorCounts.size, choice = more => ({ ...ask, ...more }), donorChip = (label, more, current, key) => { const other = choice(more), n = selectDonors(other).length; return n || current ? h("a", { class: "chip", href: at(more), "aria-current": current ? "true" : undefined, "data-key": key, "data-count": n, "data-list": "donors" }, h("span", { class: "l" }, label), " ", h("span", { class: "n" }, number(n))) : null; };
  if (SCREEN && MULTI) root.append(subtabs("Donors views", [["Donors & Library", address("donors", { tier: ask.tier }), true], ["All Donors × Samples", address("donors/samples", { tier: ask.tier }), false]]));
  root.append(pageHead("Donors", CONTIGS.length ? `The run looked for ${number(CONTIGS.length)} donor sequences. Reads of these samples match ${number(READS.size)} of them well, and ${number(joined)} ${joined === 1 ? "has" : "have"} ${levelled({ tier: ask.tier }).replace("every", "any")}${joined > READS.size ? ", some of which rest on short matches only" : ""}.` : "The donor is not described in these results.", levelMenu(tidy({ tier: ask.tier }), other => at({ tier: other.tier }))));
  if (!CONTIGS.length) return finish("Donors", root, "donors");
  if (KINDS.length > 1) {
    const libByKind = new Map(), foundByKind = new Map();
    for (const c of CONTIGS) {
      libByKind.set(c.kind, (libByKind.get(c.kind) ?? 0) + 1);
      if (isFound(c)) foundByKind.set(c.kind, (foundByKind.get(c.kind) ?? 0) + 1);
    }
    root.append(h("div", { class: "insights-strip", role: "group", "aria-label": "Library summary by category" }, KINDS.map(kind => h("a", { class: `insight-card${ask.kind === kind ? " active" : ""}`, href: at({ kind: ask.kind === kind ? "" : kind, family: "" }), "aria-current": ask.kind === kind ? "true" : undefined },
      h("span", { class: "ic-k" }, kindDot(kind), kindName(kind)), h("b", { class: "ic-n" }, number(libByKind.get(kind) ?? 0)), h("small", { class: "ic-d" }, `${number(foundByKind.get(kind) ?? 0)} detected · ${number(insByKind.get(kind) ?? 0)} calls`)))));
  }
  const famStats = new Map();
  for (const c of selectDonors({ ...ask, family: "" })) {
    const fam = donorFamily(c.name);
    let st = famStats.get(fam);
    if (!st) { st = { fam, count: 0, found: 0 }; famStats.set(fam, st); }
    st.count++;
    if (isFound(c)) st.found++;
  }
  const famList = [...famStats.values()].sort((a, b) => b.count - a.count || b.found - a.found || a.fam.localeCompare(b.fam)).slice(0, 80);
  if (ask.family && !famList.some(item => item.fam.toLowerCase() === ask.family.toLowerCase())) famList.unshift({ fam: ask.family, count: 0, found: 0 });
  const famMenu = famList.length > 1 ? menu("Family", [
    { text: "All families", href: at({ family: "" }), current: !ask.family },
    ...famList.map(item => ({ text: short(item.fam, 30), title: item.fam, href: at({ family: item.fam }), current: ask.family.toLowerCase() === item.fam.toLowerCase(), count: item.count })),
  ], { key: "donor-family", list: "donors" }) : null;
  root.append(h("p", { class: "note" }, `A donor with reads but no insertion is in the DNA of a sample without being joined to ${HOST()} DNA: a virus that lives beside the chromosomes, a laboratory vector, or contamination. `, SCREEN && MULTI ? h("a", { href: address("donors/samples") }, "See every donor in every sample") : null),
    h("div", { class: "filters" }, h("div", { class: "choice" }, h("span", { class: "label" }, "Show"), donorChip("Found in the samples", { all: false }, !ask.all, "found"), donorChip("All that were looked for", { all: true }, ask.all, "all")),
      KINDS.length > 1 ? h("div", { class: "choice" }, h("span", { class: "label" }, "Kind"), donorChip("Any", { kind: "", family: "" }, !ask.kind, "kind-"), KINDS.map(kind => donorChip(kindName(kind), { kind, family: "" }, ask.kind === kind, `kind-${kind}`))) : null,
      h("div", { class: "menus line" }, famMenu, donorSearch(ask, at))));
  root.append(rows.length ? sortableTable([
    { key: "name", label: "Donor", render: row => tipOn(h("a", { class: "main", href: donorHref(row.contig.name, { tier: ask.tier }) }, donorShortLabel(row.contig.name, 42)), () => donorHoverLines(row.contig.name)), value: row => row.contig.label },
    { key: "kind", label: "Kind", render: row => upper(KIND_WORD[row.contig.kind] ?? row.contig.kind), value: row => row.contig.kind },
    { key: "found", label: "Putative insertions", numeric: true, render: row => tally({ tier: ask.tier, donor: [row.contig.name] }), value: row => row.found },
    { key: "samples", label: "Samples with reads", numeric: true, render: row => (row.samples ? number(row.samples) : h("span", { class: "muted" }, SAMPLES.some(sample => onlyShort(row.contig.name, sample.name)) ? "only short matches" : "none")), value: row => row.samples },
    { key: "rate", label: "Reads per million", numeric: true, render: row => perMillion(row.peak, row.reads), value: row => row.peak },
    { key: "length", label: "Length", numeric: true, render: row => `${number(row.contig.length)} bases`, value: row => row.contig.length },
    { key: "shape", label: "Shape", render: row => (row.contig.circular ? "circular" : "linear"), value: row => (row.contig.circular ? 1 : 0) },
    { key: "genes", label: "Genes", numeric: true, render: row => (row.contig.genes.length ? number(row.contig.genes.length) : "–"), value: row => row.contig.genes.length },
  ], rows, { id: "donors", list: "donors", rowHref: row => donorHref(row.contig.name, { tier: ask.tier }), label: "Donor sequences" })
    : h("div", { "data-list": "donors", "data-rows": 0 }, empty("No donor by that name", h("p", { class: "ways" }, h("a", { class: "btn", href: address("donors", { all: true }) }, `Show all ${number(CONTIGS.length)}`)))));
  if (SAMPLES.length > 1) root.append(h("p", { class: "note" }, "Reads per million: the most that one sample has, for each million read pairs sequenced."));
  const joins = CONTIGS.flatMap(contig => (byDonor.has(contig.name) ? joinsAlong(contig.name, { tier: ask.tier }) : []));
  root.append(h("div", { class: "folds" }, fold("The whole library in numbers", () => facts([{ label: "Sequences", value: number(CONTIGS.length), note: KINDS.map(kind => `${number(CONTIGS.filter(contig => contig.kind === kind).length)} ${kindName(kind).toLowerCase()}`).join(", ") },
    { label: "Bases in all", value: number(sum(CONTIGS, "length")), note: `carried in this page for ${number(CONTIGS.filter(contig => contig.sequence).length)} of them` }, { label: "Genes marked", value: number(sum(CONTIGS, contig => contig.genes.length)) },
    { label: "Joins read through", value: number(joins.length), note: `of the ${levelled({ tier: ask.tier })}, on ${plural(unique(joins.map(join => join.contig)).length, "donor")}` }]), { id: "library" })));
  return finish("Donors", root, "donors");
}

function donorSearch(ask, at) {
  const input = h("input", { type: "search", value: ask.q, "data-key": "donor-search", placeholder: "Find a donor by name or accession", autocomplete: "off", spellcheck: "false", oninput: debounce(() => { if (input.isConnected) goTo(at({ q: input.value }), { replace: true }); }, 220) });
  return h("label", { class: "menu grow" }, h("span", null, "Find a donor"), input);
}

// ---------- Every donor in every sample ----------

const shadeOf = rate => clamp(0.15 + 0.85 * (Math.log10(Math.max(rate, 1e-9)) - Math.log10(0.2)) / (Math.log10(2e5) - Math.log10(0.2)), 0.15, 1); // on a log scale: each step darker is about ten times more
// What to say of a donor that has reads and no insertion
function unjoinedNote(contig) {
  const words = Object.entries(contig.info ?? {}).map(([key, value]) => `${key} ${value}`).join(" ").toLowerCase();
  if (/hhv.?6|herpesvirus 6|herpesvirus type 6/i.test(`${contig.label} ${words}`)) return "a known look-alike: human telomere repeats match its ends";
  if (/(tool|vector).*(yes|true|known|works)|(yes|true).*(tool|vector)/i.test(words)) return "a known laboratory tool: probably a vector";
  return "in the DNA, not joined";
}
function viewMatrix(route) {
  const ask = donorAskFrom(route.query), at = more => address("donors/samples", donorAsk({ ...ask, ...more })), rank = new Map((SCREEN?.by_donor ?? []).map((each, i) => [each.donor, i]));
  const donorCounts = new Map(), pairCounts = new Map();
  for (const transfer of select({ tier: ask.tier })) {
    donorCounts.set(transfer.v.donor, (donorCounts.get(transfer.v.donor) ?? 0) + 1);
    for (const sName of transfer.v.samples) {
      const k = `${transfer.v.donor}\0${sName}`;
      pairCounts.set(k, (pairCounts.get(k) ?? 0) + 1);
    }
  }
  const kindCounts = new Map();
  let kindTotal = 0;
  for (const contig of selectDonors({ ...ask, kind: "" })) {
    if (donorReads(contig.name).samples || donorCounts.get(contig.name)) {
      kindTotal++;
      kindCounts.set(contig.kind, (kindCounts.get(contig.kind) ?? 0) + 1);
    }
  }
  const rows = selectDonors(ask).map(contig => ({ contig, ...donorReads(contig.name), found: donorCounts.get(contig.name) ?? 0 })).filter(row => row.samples || row.found).sort((a, b) => b.found - a.found || (rank.get(a.contig.name) ?? 1e6) - (rank.get(b.contig.name) ?? 1e6) || b.perMillion - a.perMillion);
  const root = h("div", { class: "stack" });
  root.append(subtabs("Donors views", [["Donors & Library", address("donors", { tier: ask.tier }), false], ["All Donors × Samples", address("donors/samples", { tier: ask.tier }), true]]),
    pageHead("Every donor in every sample", `The stronger the colour of a square, the more reads of that donor the sample has. A number is how many ${levelled({ tier: ask.tier })} were found there with it.`, levelMenu(tidy({ tier: ask.tier }), other => at({ tier: other.tier }))));
  root.append(h("div", { class: "filters" }, KINDS.length > 1 ? h("div", { class: "choice" }, h("span", { class: "label" }, "Kind"), [["Any", ""], ...KINDS.map(kind => [kindName(kind), kind])].map(([label, kind]) => { const n = kind ? kindCounts.get(kind) ?? 0 : kindTotal; return n || ask.kind === kind ? h("a", { class: "chip", href: at({ kind }), "aria-current": ask.kind === kind ? "true" : undefined, "data-key": `kind-${kind}` }, kind ? kindDot(kind) : null, h("span", { class: "l" }, label), " ", h("span", { class: "n" }, number(n))) : null; })) : null,
    h("div", { class: "menus line" }, donorSearch(ask, at))));
  const square = (contig, sample) => {
    const reads = READS.get(contig.name)?.get(sample.name), found = pairCounts.get(`${contig.name}\0${sample.name}`) ?? 0;
    if (!reads && !found) return null;
    const words = `${contig.label} in ${sample.name}: ${reads ? `${plural(reads.reads, "read")}, ${perMillion(reads.per_million, reads.reads)} per million read pairs` : "only short matches"}, ${found ? `${number(found)} ${insertionWord(found)}` : "no insertion"}`;
    const node = h("a", { class: `cell${found ? " joined" : ""}`, href: found ? listHref({ tier: ask.tier, donor: [contig.name], sample: sample.name }) : donorHref(contig.name, { sample: sample.name }), "aria-label": words, style: { "--level": reads ? shadeOf(reads.per_million) : 0 }, ...(found ? { "data-count": found, "data-list": "insertions" } : {}) }, found ? h("b", null, number(found)) : "");
    return tipOn(node, () => [
      `${donorCommonName(contig.name)} in ${sample.name}`,
      reads ? `${plural(reads.reads, "read")}, ${perMillion(reads.per_million, reads.reads)} per million read pairs` : "only short matches",
      found ? `${number(found)} ${insertionWord(found)}` : "no insertion",
    ]);
  };
  const limit = matrixAll ? rows.length : 60;
  root.append(rows.length ? h("div", { class: "tablewrap" }, h("table", { class: `squares${SAMPLES.length > 24 ? " many" : ""}`, "aria-label": "Each donor in each sample" },
    h("thead", null, h("tr", null, h("th", { scope: "col" }, "Donor"), SAMPLES.map(sample => h("th", { class: "turned", scope: "col" }, tipOn(h("a", { href: sampleHref(sample.name) }, sample.name), () => sampleHoverLines(sample)))), h("th", { class: "r", scope: "col" }, "Samples"), h("th", { class: "r", scope: "col" }, "Insertions"))),
    h("tbody", null, rows.slice(0, limit).map(row => h("tr", null, h("th", { scope: "row" }, tipOn(h("a", { class: "main", href: donorHref(row.contig.name) }, donorShortLabel(row.contig.name, 26)), () => donorHoverLines(row.contig.name)), !row.found && !byDonor.has(row.contig.name) ? h("small", null, unjoinedNote(row.contig)) : null),
      SAMPLES.map(sample => h("td", { class: "sq" }, square(row.contig, sample))), h("td", { class: "r" }, row.samples ? number(row.samples) : "–"), h("td", { class: "r" }, tally({ tier: ask.tier, donor: [row.contig.name] }))))))) : empty("No such donor in these samples", h("p", { class: "ways" }, h("a", { class: "btn", href: at({ q: "", kind: "" }) }, "Show every donor that was found"))));
  if (rows.length > limit) root.append(h("div", { class: "pager" }, h("span", null, `${number(limit)} of ${number(rows.length)} donors drawn`), h("button", { class: "btn", type: "button", onclick: () => { matrixAll = true; render({ keep: true }); } }, "Show all")));
  root.append(h("div", { class: "legend" }, h("span", null, "Reads per million read pairs:"), [0.2, 10, 1000, 100000].map(rate => h("span", null, h("i", { class: "cell", style: { "--level": shadeOf(rate) } }), rate < 1 ? "under 1" : number(rate)))));
  return finish("Every donor in every sample", root, "donors");
}
let matrixAll = false;

// ---------- One donor ----------

const donorState = { split: "none", depth: "sum" };
// The read depth along a donor: of one sample, or of all of them added
function depthOfDonor(name, which) {
  if (which === "none") return null;
  const of = sample => (DEPTH_BY_SAMPLE.get(sample?.name)?.get(name) ?? (MULTI ? null : sample?.donor_depth))?.mean ?? [];
  if (which !== "sum") { const sample = BY_SAMPLE.get(which), mean = of(sample); return mean.length ? { bin: sample.donor_depth.bin, mean } : null; }
  const used = SAMPLES.filter(sample => of(sample).length);
  if (!used.length) return null;
  return { bin: used[0].donor_depth.bin, mean: Array.from({ length: top(used.map(sample => of(sample).length)) }, (_, at) => sum(used, sample => of(sample)[at] ?? 0)) };
}
// Every join that was read through, of the rows that a filter keeps, on one donor
function joinsAlong(name, filter) {
  const ids = new Set(select({ ...filter, donor: MULTI ? [name] : [] }).map(transfer => transfer.id));
  const table = DOC?.donor_junctions ?? TRANSFERS.flatMap(transfer => transfer.v.joins.filter(join => join.donor != null).map(join => ({ transfer: transfer.id, contig: join.donor_chrom ?? transfer.v.donor, pos: join.donor, flank: join.flank, orientation: join.orientation, fragments: join.fragments })));
  return table.filter(join => ids.has(join.transfer) && (!MULTI || (join.contig ?? BY_ID.get(join.transfer).v.donor) === name)).map(join => ({ ...join, contig: join.contig || name, tier: BY_ID.get(join.transfer).v.tier }));
}
const safeLink = text => (/^https?:\/\/[^\s]+$/i.test(String(text)) ? String(text) : null);

function joinBalanceStrip(joins) {
  const fwd = joins.filter(j => j.orientation === "+").length, rev = joins.filter(j => j.orientation === "-").length;
  const left = joins.filter(j => j.flank === "L").length, right = joins.filter(j => j.flank === "R").length;
  const bar = (label, aLbl, a, aCls, bLbl, b, bCls) => {
    const tot = a + b;
    if (!tot) return null;
    return h("div", { class: "jb-item" },
      h("span", { class: "muted small" }, label),
      h("div", { class: "jb-bar", role: "img", "aria-label": `${label}: ${aLbl} ${a}, ${bLbl} ${b}` },
        a ? h("i", { class: aCls, style: { width: `${(a / tot * 100).toFixed(1)}%` } }) : null,
        b ? h("i", { class: bCls, style: { width: `${(b / tot * 100).toFixed(1)}%` } }) : null),
      h("div", { class: "legend small" },
        h("span", null, h("i", { class: `sw ${aCls}` }), `${aLbl} (${number(a)})`),
        h("span", null, h("i", { class: `sw ${bCls}` }), `${bLbl} (${number(b)})`)));
  };
  const items = [bar("Orientation", "Forward (+)", fwd, "jb-fwd", "Reversed (−)", rev, "jb-rev"), bar("Insertion ends", "Left end (L)", left, "jb-left", "Right end (R)", right, "jb-right")].filter(Boolean);
  return items.length ? h("div", { class: "join-balance", "aria-label": "Join orientation and end balance" }, items) : null;
}

function viewDonor(route) {
  const contig = CONTIG.get(route.args[0]) ?? CONTIG.get(donorFromKey(route.args[0] ?? ""));
  if (!contig) return notFound("There is no such donor", `No donor is called ${route.args[0] ?? ""} in these results.`, h("a", { href: address("donors", { all: true }) }, "All donors"), "donors");
  const name = contig.name, label = contig.label, shortLabel = donorShortLabel(name, 48), query = route.query, fixed_ = { donor: MULTI ? [name] : [] }, filter = tidy({ ...filterFrom(query), ...fixed_ }), at = other => address(`donor/${encodeURIComponent(name)}`, { ...askOf(other), donor: [] });
  const reads = donorReads(name), info = Object.entries(contig.info ?? {}).filter(([key]) => !["length", "accession", "name"].includes(key.toLowerCase())), sample = BY_SAMPLE.has(query.get("sample")) ? query.get("sample") : "", site = BY_ID.get(Number(query.get("site"))), root = h("div", { class: "stack" });
  const listed = tidy({ ...filter, sample: "" }); // "sample" says here whose reads come first; it does not narrow the list
  if (MULTI) root.append(h("div", { class: "stepper" }, h("a", { class: "back", href: address("donors") }, icon("left"), "All donors"), site ? h("a", { class: "back", href: insertionHref(site) }, `Back to insertion ${site.id}`) : null));
  root.append(h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, `Donor ${shortLabel}`), h("p", { class: "sub" }, [donorCommonName(name) !== shortLabel ? donorCommonName(name) : "", contig.kind === "donor" ? "" : upper(KIND_WORD[contig.kind] ?? ""), plural(contig.length, "base"), contig.circular ? "circular" : "linear", name !== label ? name : ""].filter(Boolean).join(" · "))));
  const all = count({ ...fixed_, tier: "all" }), mainOnes = count(fixed_);
  root.append(h("p", { class: "sentence" }, reads.samples ? `Reads of it were found in ${number(reads.samples)} of ${plural(SAMPLES.length, "sample")}` : SAMPLES.some(each => onlyShort(name, each.name)) ? "The samples have only short matches to it" : "No sample has reads of it", mainOnes ? `, and it has ${number(mainOnes)} ${levelled({}, mainOnes)} in ${HOST()} DNA.` : all ? `. It has no ${levelled({}, 1)}; the places with weaker evidence are below.` : reads.samples ? `, but no insertion: ${unjoinedNote(contig)}.` : "."));

  // where along it the joins lie, and how deep the reads
  let viewer = null;
  const joins = joinsAlong(name, listed), unread = select(listed).filter(transfer => !transfer.v.joins.some(join => join.donor != null)).length, genesHit = ANNOTATED ? selectGenes(ofMap(listed)).length : 0, whose = [["sum", "All samples added"], ["none", "None"], ...SAMPLES.filter(each => depthOfDonor(name, each.name)).map(each => [each.name, each.name])];
  if (sample) donorState.depth = sample;
  if (!whose.some(([key]) => key === donorState.depth)) donorState.depth = "sum";
  const ltrs = contig.genes.filter(gene => gene.kind === "LTR");
  const balance = joins.length >= 2 ? joinBalanceStrip(joins) : null;
  if (balance) root.append(balance);
  const map = chart("donor-map", `Genes, joins and reads along ${shortLabel}`, { hint: contig.sequence ? "Click the map to read the bases there." : "",
    actions: h("div", { class: "menus" }, joins.length ? choose("Joins", [["none", "All together"], ["flank", "Left and right ends apart"], ["orientation", "Forward and reversed apart"]], donorState.split, value => { donorState.split = value; map.redraw(); }) : null, whose.length > 2 ? choose("Reads of", whose, donorState.depth, value => { donorState.depth = value; map.redraw(); }) : null),
    legend: joins.length ? levelLegend() : undefined,
    draw: host => donorTrack(host, { junctions: joins.length ? joins : null, split: donorState.split, depth: depthOfDonor(name, donorState.depth), depthLabel: donorState.depth === "sum" ? "reads, all samples added" : "mean depth", lanes: 8, contig, arrows: true, onPick: contig.sequence ? base => viewer?.jump(base) : null,
      aria: `${shortLabel}, ${plural(contig.length, "base")}, with its genes, ${plural(joins.length, "join")} and the depth of the reads. The table view lists the joins.` }),
    table: () => donorTable(joins),
    note: [joins.length ? `${plural(joins.length, "join")} of the ${levelled(listed)} ${joins.length === 1 ? "was" : "were"} read through to the base on ${shortLabel}: ${number(joins.filter(join => join.orientation === "+").length)} with the donor forward and ${number(joins.filter(join => join.orientation === "-").length)} reversed; ${number(joins.filter(join => join.flank === "L").length)} at the left end and ${number(joins.filter(join => join.flank === "R").length)} at the right end. ` : "", unread ? `For ${plural(unread, "insertion")} no read runs through the join, so the base on ${shortLabel} is not known. ` : "",
      contig.genes.length ? "Boxes are genes, and tinted boxes are repeats at the ends (LTR). " : `No gene is marked on ${shortLabel}. `,
      ltrs.length >= 2 && ltrs[0].start <= 10 && ltrs.at(-1).end >= contig.length - 10 ? `This reference is the RNA form of the genome, ${ltrs[0].name} at the start and ${ltrs.at(-1).name} at the end, with no complete LTR: in a provirus human DNA meets it at base ${number(ltrs.at(-1).start)} and at base ${number(ltrs[0].end)}, so joins gather there and not at the two ends.` : ""].join("") });
  root.append(map);

  if (all) root.append(h("section", { class: "stack-s", "aria-label": "Its putative insertions" }, h("h2", null, `Putative insertions of ${shortLabel}`), h("div", { class: "filters" }, levelChips(listed, at)), listHead(listed, { at, fixed: fixed_ }), insertionsTable(listed, { at, fixed: fixed_, limit: 25 }),
    genesHit ? h("p", { class: "note" }, "They fall in ", tally(ofMap(listed), found => plural(found, `${HOST()} gene`), { list: "genes" }), ".") : null));

  const holders = SAMPLES.map(each => ({ sample: each.name, reads: READS.get(name)?.get(each.name), found: count({ ...fixed_, tier: listed.tier, sample: each.name }) })).filter(row => row.reads || row.found).sort((a, b) => (b.sample === sample) - (a.sample === sample) || b.found - a.found || (b.reads?.per_million ?? 0) - (a.reads?.per_million ?? 0));
  if (holders.length) {
    const drawn = holders.filter(row => depthOfDonor(name, row.sample)).slice(0, 16);
    root.append(block("The samples that have it", { id: "holders" }, sortableTable([
      { key: "sample", label: "Sample", render: row => h("a", { class: "main", href: sampleHref(row.sample) }, row.sample), value: row => row.sample },
      { key: "found", label: "Putative insertions", numeric: true, render: row => tally({ ...fixed_, tier: listed.tier, sample: row.sample }), value: row => row.found },
      { key: "reads", label: "Reads", numeric: true, render: row => readsCell(name, row.sample), value: row => row.reads?.reads ?? 0 },
      { key: "rate", label: "Per million read pairs", numeric: true, render: row => perMillion(row.reads?.per_million, row.reads?.reads), value: row => row.reads?.per_million ?? 0 },
    ], holders, { id: `holders-${name}`, limit: 10, rowHref: row => sampleHref(row.sample), rowClass: row => (row.sample === sample ? "here" : ""), label: `Samples with reads of ${label}` }),
      drawn.length ? h("div", { class: "folds" }, fold("Read depth, sample by sample", () => { const host = h("div"); registerDraw(() => depthStrips(host, contig, drawn, sample), host); return h("div", null, host, h("p", { class: "note" }, `Each strip is one sample, as long as the map above and drawn to its own height; the number is its deepest point.${holders.length > drawn.length ? " Depth is kept only for the donors with the most reads." : ""}`)); }, { id: "strips", hint: plural(drawn.length, "sample") })) : null));
  }

  root.append(h("div", { class: "folds" }, info.length ? fold("About this sequence", () => facts([{ label: "Name", value: name }, ...info.map(([key, value]) => ({ label: upper(String(key).replaceAll("_", " ")), value: safeLink(value) ? h("a", { href: safeLink(value), target: "_blank", rel: "noopener noreferrer" }, String(value).replace(/^https?:\/\//, "")) : String(value) }))]), { id: "about", hint: contig.info?.Virus ?? contig.info?.Organism ?? "" }) : null,
    contig.genes.length ? fold("Its genes as a table", () => tableFrom({ head: ["Name", "Kind", "Strand", "From", "To", "Parts"], rows: contig.genes.map(gene => [gene.name, gene.kind ?? "gene", gene.strand ?? "–", number(gene.start), number(gene.end), gene.parts?.length > 1 ? gene.parts.map(([a, b]) => `${number(a)}–${number(b)}`).join(", ") : "–"]) }), { id: "gene-table", hint: number(contig.genes.length) }) : null));
  root.append(sequenceBlock(contig, { at: query.get("at") ? Number(query.get("at")) : null, region: query.get("region"), gene: query.get("gene"), rc: query.get("rc") === "1", junctions: joinsAlong(name, { tier: "all" }) }, made => { viewer = made; }));
  return finish(`Donor ${shortLabel}`, root, "donors");
}

// Each sample's depth as a small strip on the scale of the map
function depthStrips(host, contig, rows, chosen) {
  host.replaceChildren();
  const width = widthOf(host), left = width < 560 ? 84 : 128, right = 12, plot = width - left - right, line = 42, length = contig.length, height = rows.length * line + 28, x = base => left + (base - 0.5) / length * plot;
  const svg = s("svg", { class: "chart", width, height, viewBox: `0 0 ${width} ${height}`, role: "img", "aria-label": `The depth of the reads along ${contig.label} in each of ${plural(rows.length, "sample")}.` });
  rows.forEach((row, at) => {
    const { mean, bin } = depthOfDonor(contig.name, row.sample), peak = top(mean) || 1, y0 = at * line + 4, tall = line - 12, link = s("a", { href: sampleHref(row.sample) }), points = mean.map((value, i) => `${x(i * bin + bin / 2)} ${y0 + tall - clamp(value / peak, 0, 1) * (tall - 2)}`);
    if (row.sample === chosen) link.append(s("rect", { x: 0, y: y0 - 3, width, height: line - 4, rx: 4, fill: "var(--tint-2)" }));
    link.append(s("text", { x: 4, y: y0 + 18, class: "strong" }, short(row.sample, width < 560 ? 11 : 16)), s("path", { d: `M${x(bin / 2)} ${y0 + tall}L${points.join("L")}L${x(Math.min(length, (mean.length - 0.5) * bin))} ${y0 + tall}Z`, class: "depth donor" }), s("path", { d: `M${points.join("L")}`, class: "depthline donor" }),
      s("line", { class: "axis", x1: left, x2: width - right, y1: y0 + tall, y2: y0 + tall }), s("text", { x: width - right, y: y0 + 10, "text-anchor": "end", class: "num halo" }, `up to ${compact(peak)}`));
    svg.append(link);
  });
  for (const tick of ticks(0, length, plot, 90)) svg.append(s("line", { class: "axis", x1: x(tick || 1), x2: x(tick || 1), y1: height - 24, y2: height - 20 }), s("text", { x: x(tick || 1), y: height - 8, "text-anchor": tick ? "middle" : "start", class: "num" }, tick ? number(tick) : "1"));
  host.append(svg);
}
