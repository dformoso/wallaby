// 42-insertion: one putative insertion: what the reads say in plain words, the reads themselves, the numbers behind it, and the way on.

// A reason as the engine wrote it ("... join chr1:2,285,954 to HPV16:223"), with each place on a donor sequence made a link to its base
function withDonorLinks(text, transfer) {
  const relevant = new Map(), relNames = new Set();
  const addContig = name => {
    const contig = name ? CONTIG.get(name) : null;
    if (!contig) return;
    for (const tok of [contig.label, contig.id]) if (tok) { relevant.set(tok, contig); relNames.add(tok); }
  };
  if (transfer?.v) {
    addContig(transfer.v.donor);
    for (const [name] of transfer.v.donors ?? []) addContig(name);
    for (const join of transfer.v.joins ?? []) addContig(join.donor_chrom);
  }
  const relAlt = [...relNames].sort((a, b) => b.length - a.length).map(label => label.replace(/[.*+?^${}()|[\]\\]/g, "\\$&")).join("|");
  const pattern = new RegExp(`(^|[^\\w])(${relAlt ? `${relAlt}|` : ""}[A-Za-z0-9_.|-]+):(\\d[\\d,]*)`, "g"), parts = [];
  let last = 0;
  for (const found of text.matchAll(pattern)) {
    const at = found.index + found[1].length, base = Number(found[3].replaceAll(",", ""));
    const contig = relevant.get(found[2]) ?? CONTIG.get(donorFromKey(found[2]));
    if (!contig || !base) continue;
    parts.push(text.slice(last, at), h("a", { href: donorHref(contig.name, { at: base, site: transfer?.id }) }, `${contig.label}:${found[3]}`));
    last = at + found[2].length + 1 + found[3].length;
  }
  parts.push(text.slice(last));
  return parts;
}

// ---------- The verdict: is there an insertion here, where, and how do the reads show it ----------

function verdict(transfer) {
  const v = transfer.v, { point } = v, host = HOST(), label = donorLabel(point?.donor_chrom ?? v.donor), spot = spotText(transfer), where = spot ? `, ${spot}` : "", say_ = [];
  if (point?.donor != null) {
    const part = featureText(point.donor, point.donor_chrom ?? v.donor);
    say_.push(`${upper(host)} DNA meets ${label} DNA at base `, bold(place(transfer.chr, point.recipient)), `${where}. On the ${label} side the join is at base `, bold(number(point.donor)), part ? ` (${part}).` : ".");
  } else if (point) say_.push(`Reads stop matching ${host} DNA at base `, bold(place(transfer.chr, point.recipient)), `${where}, and their partners match ${label}. No read runs through this join, so its base on ${label} is not known.`);
  else say_.push(`Read pairs with one read on ${host} DNA and the other on ${label} gather at `, bold(region(transfer.chr, transfer.start, transfer.stop)), `${where}. No read runs through the join, so its exact base is not known.`);
  const aside = v.chimeric > 0 && point?.donor == null ? ", though at another base than most" : ""; // a chimeric read shows a join of its own when the main one is not read through
  const seen = [v.chimeric ? `${plural(v.chimeric, "DNA fragment")} ${v.chimeric === 1 ? "has" : "have"} a read that crosses from one genome into the other${aside}` : "", v.hybrid ? `${v.chimeric ? number(v.hybrid) + " more" : plural(v.hybrid, "DNA fragment")} ${v.hybrid === 1 ? "has" : "have"} one read on each genome` : ""].filter(Boolean);
  if (seen.length) say_.push(` ${seen.join(", and ")}.`);
  if (transfer.both_flanks) say_.push(" Both ends of the insertion were found.");
  if (SAMPLES.length > 1 && v.nsamples > 1) say_.push(` It is seen in ${number(v.nsamples)} of ${plural(SAMPLES.length, "sample")}.`);
  return h("div", { class: `verdict t${v.tier}` }, h("p", { class: "level" }, strength(v.tier), h("b", null, v.tier ? tierInfo(v.tier).label : "Not graded")),
    h("div", null, h("p", { class: "sentence" }, say_), v.flags.length ? cautions(v.flags) : null,
      h("p", { class: "rankline" }, `By its checks it stands ${number(v.place)} of ${number(TRANSFERS.length)}: ${number(v.checks.passed)} of ${number(v.checks.applicable)} passed. `, h("button", { class: "link", type: "button", onclick: showRank }, "How this rank is made"))));
}
// Opens the fold that says how the rank was made, and goes there
function showRank() {
  const box = $("rank");
  if (!box) return;
  box.open = true;
  box.scrollIntoView({ block: "start" });
  box.querySelector("summary")?.focus({ preventScroll: true });
}
// What speaks against it, in full: the first two, and the rest behind a fold, so that the reads stay in sight
function cautions(flags) {
  const item = flag => h("li", null, icon("warn"), h("span", null, flag.text)), rest = flags.slice(2);
  return h("div", { class: "cautions" }, h("ul", null, flags.slice(0, 2).map(item)), rest.length ? h("details", null, h("summary", null, `${plural(rest.length, "more caution")}: ${rest.map(flag => cautionWord(flag.code)).join(", ")}`), h("ul", null, rest.map(item))) : null);
}

// ---------- The reads ----------

const READ_VIEWS = [["", "Across the insertion"], ["human", "Reads at locus"], ["donor", "Reads mapped to donor"], ["table", "As a table"]];
const readState = new Map(); // for each place: the rows of identical copies that were opened one by one, and whether all rows are drawn
// The names of the views in one line. Where they do not fit, on a phone, the line scrolls sideways: an arrow at its edge says that there is more, and is a way there.
function viewStrip(links) {
  const strip = h("nav", { class: "views", "aria-label": "Ways to look at the reads" }, links), box = h("div", { class: "viewstrip" }, strip);
  const arrow = (side, way) => h("button", { class: `more ${side}`, type: "button", tabindex: "-1", "aria-hidden": "true", onclick: () => { strip.scrollLeft += way * strip.clientWidth * 0.7; edges(); } }, icon(side));
  const edges = () => { box.classList.toggle("before", strip.scrollLeft > 4); box.classList.toggle("after", strip.scrollLeft + strip.clientWidth < strip.scrollWidth - 4); };
  box.append(arrow("left", -1), arrow("right", 1));
  strip.addEventListener("scroll", edges, { passive: true });
  let placed = false;
  registerDraw(() => {
    const chosen = strip.querySelector('[aria-current="true"]');
    if (!placed && chosen) { placed = true; strip.scrollLeft = Math.max(0, chosen.offsetLeft - (strip.clientWidth - chosen.offsetWidth) / 2); }
    edges();
  }, box);
  return box;
}
// The block with the graph. `at(view)` makes the address of each view; `key` names the place, so that what was opened stays open
function readsBlock(reads, { view = "", at, href, key, title, choice, genes, copies = false, weak = "" }) {
  const box = h("section", { class: "block reads", id: "reads", "aria-labelledby": "reads-title" }), state = readState.get(key) ?? { more: false, spread: new Set() }, host = h("div", { class: "graphhost" }), foot = h("div", { class: "graphfoot" }), label = donorLabel(reads.donor), human = HOST();
  readState.set(key, state);
  box.append(h("header", null, h("h2", { id: "reads-title" }, title), choice ?? null,
    reads.pairs.length ? viewStrip( READ_VIEWS.map(([name, text]) => h("a", { href: at(name), "aria-current": name === view ? "true" : undefined, "data-key": `view-${name}` }, name === "human" ? `${text}: ${human}` : name === "donor" ? `${text}: ${donorShortLabel(reads.donor, 16)}` : text))) : null), host, foot);
  if (!reads.pairs.length) {
    let drawn = true;
    registerDraw(() => { drawn = drawSketch(host, reads); if (!drawn) host.replaceChildren(h("p", { class: "note" }, "There is no join and no count to draw for this place.")); }, box);
    foot.append(h("p", { class: "note" }, `The single reads of this place are not in the results file, which holds them for ${number(LOCI.filter(locus => locus.detail?.length).length)} of ${number(LOCI.length)} places. The drawing shows the counts instead, with one bar for all the reads of a kind.`), readsLegend(reads, "sketch"));
    return box;
  }
  const draw = () => {
    // one row for each distinct pair: only exact copies are merged (the address can ask for every copy); the weak pairs are one band, closed while there is anything better
    const frame = frameOf(reads), items = mergeCopies(reads.pairs, { spread: state.spread, every: copies });
    for (const item of items) item.weak = weakness(item, frame);
    const strong = items.filter(item => !item.weak), faint = items.filter(item => item.weak), faintPairs = sum(faint, "n"), open = weak === "show" ? true : weak === "hide" ? false : !strong.length;
    // A long list is ordered first (the strongest rows of each kind first) and cut after, the strong rows and the weak ones each by themselves: what is left out is the weakest, and when the band
    // is open, its rows are drawn however many strong rows there are (planRows, 35-reads.js)
    const table = view === "table", { ranked, pairs } = planRows(items, { open, more: state.more, table });
    const drawnWeak = pairs.filter(item => item.weak).length;
    let layout = null;
    const band = { count: faintPairs, rows: faint.length, open, href: href({ weak: open ? "hide" : "show" }) };
    if (view === "table") host.replaceChildren(pairTable(reads, ranked));
    else if (view) drawPile(host, reads, pairs, view, { genes: view === "human" ? genes ?? [] : contigOf(frame.joinDonor ?? reads.donor)?.genes ?? [], whole: ranked });
    else ({ layout } = drawAcross(host, reads, pairs, ranked, { band, onSpread: name => { state.spread.add(name); readState.set(key, state); draw(); } }));
    if (view && view !== "table" && !ranked.length && faintPairs) host.append(h("p", { class: "note" }, "Every read here is weak evidence, and the weak reads are not drawn. The button below draws them."));
    // the pairs that the results keep, and how many of them differ from every other (the engine's "fragments" are counted another way, from where the matches start, and stand in "The numbers")
    const distinct = new Set(reads.pairs.map(pair => pair.key)).size, merged = reads.pairs.length - distinct, still = reads.pairs.length - items.length; // copies, and those that are still one row with another
    const copiesNote = !merged ? "" : still === merged ? "merged into rows marked ×N" : !still ? "drawn one by one" : `${number(still)} merged into rows marked ×N, ${number(merged - still)} drawn one by one`;
    const strongChimeric = strong.filter(i => i.group === "chimeric").length;
    const strongOther = strong.length - strongChimeric;
    const compTotal = strongChimeric + strongOther + merged + faintPairs;
    const compSegs = compTotal ? [
      ["strong chimeric", strongChimeric, "rs-chim"],
      ["strong hybrid/other", strongOther, "rs-hyb"],
      ["PCR copies", merged, "rs-dup"],
      ["weak pairs", faintPairs, "rs-weak"],
    ].filter(([, n]) => n > 0) : [];
    const rsBar = compSegs.length ? tipOn(h("div", { class: "rs-bar", "aria-hidden": "true" }, compSegs.map(([, n, cls]) => h("i", { class: cls, style: { width: `${(n / compTotal * 100).toFixed(1)}%` } }))), () => ["Read-support composition", ...compSegs.map(([lbl, n]) => `${lbl}: ${number(n)} (${percent(n / compTotal)})`)]) : null;
    host.prepend(...[h("p", { class: "rcount" }, bold(`${plural(reads.pairs.length, "read pair")}${merged > 0 ? `, ${number(distinct)} distinct` : reads.pairs.length > 1 ? ", all distinct" : ""}`),
      merged > 0 ? ` (${plural(merged, "identical copy", "identical copies")}${still === merged || !still ? " " : ": "}${copiesNote})` : "",
      !strong.length ? ". No strong reads: every pair here is weak evidence." : faintPairs ? `. ${plural(faintPairs, "weak read")}, ${table ? "marked in the table" : !open ? "not drawn" : view ? "drawn faint" : "drawn faint below"}.` : ""), rsBar].filter(Boolean));
    const buttons = [], drawn = new Set(pairs), left = ranked.filter(item => !drawn.has(item));
    // what the cut leaves out, by kind, so that no kind of row is missing without a word
    const leftOut = [...Object.keys(GROUPS).map(name => [`${number(left.filter(item => !item.weak && item.group === name).length)} ${GROUPS[name].many}`, left.some(item => !item.weak && item.group === name)]), [`${number(left.filter(item => item.weak).length)} weak`, left.some(item => item.weak)]].filter(([, any]) => any).map(([text]) => text);
    if (pairs.length < ranked.length) buttons.push(h("button", { class: "btn", type: "button", onclick: () => { state.more = true; draw(); } }, reads.kept < reads.crossing ? `Draw the ${number(ranked.length)} rows that are kept` : `Draw all ${number(ranked.length)} rows`));
    if (merged > 0 || copies) buttons.push(h("a", { class: "btn", href: href({ copies: copies ? "" : "1" }), "aria-pressed": String(copies), "data-key": "copies" }, copies ? "Merge identical copies" : "Show every copy separately"));
    if (view && view !== "table" && faintPairs) buttons.push(h("a", { class: "btn", href: href({ weak: open ? "hide" : "show" }), "data-key": "weak" }, `${plural(faintPairs, "weak read")} – ${open ? "hide" : "show"}`));
    const hasPartContigs = reads.pairs.some(pair => pair.donor.some(part => part[5]));
    foot.replaceChildren(...[buttons.length ? h("div", { class: "row" }, buttons) : null, leftOut.length ? h("p", { class: "note" }, `Not drawn yet: ${listOf(leftOut)} rows.`) : null, view === "table" ? null : readsLegend(reads, view, { weak: drawnWeak > 0, farOther: Boolean(layout?.farOther), farAway: Boolean(layout?.farAway), farPast: Boolean(layout?.farPast), farGuess: Boolean(layout?.farGuess), farHuman: Boolean(layout && (layout.farL || layout.farR)), copies: merged > 0 && !copies, pale: layout && layout.x.middle1 > layout.x.middle0 && !layout.whole }),
      reads.kept < reads.crossing ? h("p", { class: "note" }, bold(`${number(reads.kept)} of its ${number(reads.crossing)} read pairs are here. `), "The results file holds no more of one place; those that run through a join come first. The numbers below count them all.") : null,
      h("p", { class: "note" }, view === "table" ? "" : view ? "Each bar is a read; read pairs share a row where there is room. " : "Each row is one read pair; copies that are the same to the base and the strand are one row. ", !strong.length ? `Every read here is weak evidence. ` : faintPairs ? `Weak reads fit other places in the ${human} genome too, match only a few bases, or have a match that does not fit at the join; they are kept apart so that they do not count as evidence. ` : "", reads.others.length ? `Some fragments match ${listOf(reads.others.map(donorLabel), 3)} instead of ${label}${hasPartContigs ? " (each match names its sequence)" : "; the results do not say which"}. ` : "", view === "table" ? "" : "The results do not say which of the two reads is R1, nor which read a match belongs to.")].filter(Boolean));
  };
  registerDraw(draw, box);
  return box;
}
function readsLegend(reads, view, { weak = false, farOther = false, farAway = false, farPast = false, farGuess = false, farHuman = false, copies = false, pale = false } = {}) {
  const human = HOST(), label = donorLabel(reads.donor), item = (mark, text) => h("li", null, mark, h("span", null, text)), sample = name => { const svg = s("svg", { class: "key", width: 34, height: 12, "aria-hidden": "true" }), fill = arrows(svg, 12, 11); readBar(svg, { x0: 1, x1: 33, y: 6, bar: 11, genome: name, fill: fill(true) }); return svg; };
  return h("ul", { class: "legend keys", "aria-label": "Key to the graph" },
    item(sample("human"), `matches ${human}`), item(sample("donor"), `matches ${label}`),
    item(h("i", { class: "k mates" }), "links the two reads of a pair"),
    view === "sketch" ? null : item(h("i", { class: "k rest" }), view ? "rest of the read, in the colour of what it matches" : "rest of the read: no match here"),
    item(h("i", { class: "k join" }), "the join: where the two genomes meet"),
    pale ? item(h("i", { class: "k pale" }), "the insertion goes on: not seen by these reads") : null,
    farAway || farPast || farOther ? item(h("i", { class: "k far" }), `a match on ${farOther && !farAway && !farPast ? "another donor sequence" : label} that is not drawn to scale: ${[farOther ? "it matches another homologous donor sequence" : "", farAway ? "it does not lie next to the join" : "", farPast ? `it overlaps or lies next to the join but reaches past the ${farGuess ? "estimated " : ""}end of the insertion${farGuess ? " (where an end was not read through, its place on the donor is the nearest of the matches)" : ""}` : ""].filter(Boolean).join(", or ")} (the partner of a hybrid pair, or another match of the pair)`) : null,
    farHuman ? item(h("i", { class: "k far" }), `a match of the pair on ${reads.chr} reaches more than ${number(REACH)} bases from the join: a caution, since the pair is not sure to belong here`) : null,
    view === "human" || view === "donor" ? item(h("i", { class: `k mate ${view === "human" ? "donor" : "human"}` }), `its partner lies on ${view === "human" ? label : human}`) : null,
    copies ? item(h("i", { class: "k copies" }, "×N"), "identical copies, probably PCR duplicates: click to show each one") : null,
    weak ? item(h("i", { class: "k unsure" }), "faint: weak evidence") : null,
    h("li", { class: "say" }, "Arrows point the way each read was sequenced."));
}

// ---------- What stands behind the folds ----------

function whyInside(transfer) {
  const v = transfer.v, words = tidyChance(transfer.chance ?? ""), noise = v.rows.map(row => BY_SAMPLE.get(row.sample)?.alone).filter(value => value != null), info = tierInfo(v.tier);
  return h("div", { class: "stack-s" },
    info.rule ? h("p", null, bold(`${info.label} means: `), `${upper(info.rule)}.`) : null,
    h("ul", { class: "plain" }, v.why.filter(text => !/^unrelated fragments/.test(text)).map(text => h("li", null, withDonorLinks(tidyChance(text), transfer)))),
    words ? h("p", null, bold("Chance: "), `unrelated fragments would pile up like this ${words}${v.significant ? "." : ", so this many fragments is within what chance gives here."} That rules out chance only. A stretch of ${HOST()} DNA that resembles the donor piles reads up just the same.`,
      noise.length ? ` ${v.rows.length === 1 ? "This sample has" : "These samples have"} ${noise.length > 1 ? `${number(least(noise))} to ${number(top(noise))}` : number(noise[0])} stray fragments, the background noise that the count is measured against.` : "") : null,
    transfer.confidence ? h("p", { class: "muted" }, `The best single place was called with ${transfer.confidence} confidence; the evidence level above is the better guide.`) : null,
    h("p", null, h("a", { href: address("help", { part: "evidence" }) }, "The four evidence levels and their rules")));
}
// How this insertion's place in the list is made: each check with what it found, the cautions that failures add, and the order
function rankInside(transfer) {
  const v = transfer.v, { rows, bonusRow: bonus, cautions } = v.detail, mark = state => (state === "pass" ? h("span", { class: "check yes" }, icon("check"), h("span", { class: "sr" }, "yes")) : state === "fail" ? h("span", { class: "check no" }, icon("x"), h("span", { class: "sr" }, "no")) : h("span", { class: "check na" }, "–", h("span", { class: "sr" }, "does not apply")));
  const list = [...rows, ...(bonus ? [bonus] : [])], held = count(HELD_ALL);
  return h("div", { class: "stack-s" },
    h("p", null, bold(`${number(v.checks.passed)} of ${number(v.checks.applicable)} checks passed`), `${v.checks.failed ? `, ${number(v.checks.failed)} failed` : ""}. A check that does not apply (the gap, when only one end was found) or that the results cannot answer is left out of the count. `
      + (PROVEN_BY_ENGINE ? `Some checks are the engine's own (the join read through on its own, the pairs that can be shown to count, the donor in every sample that shows the place): where its caution says one failed, that check fails here too, and the table says which of the two failed, the page's numbers or the engine's check, and why. ` : "")
      + `The list opens with the insertions whose reads are in the results file (one without reads is never above one with reads); among those, a join read through comes before pairs alone, and then the fewest failed checks come first. `
      + (PROVEN_BY_ENGINE || held ? `Among calls that fail as many checks, one that the engine's checks held back (it called it confirmed or probable before) comes after one that they did not, whatever its level. ` : "")
      + `Where those are equal, the engine's level (here ${tierWord(v.tier) || "none"}), a join at the end of an LTR of a retrovirus, and then the fragments (${number(v.fragments)}) decide. This one stands ${number(v.place)} of ${number(TRANSFERS.length)} in that order and ${number(v.rank)} in the engine's.`),
    held ? h("p", null, tally(HELD_ALL, n => `${number(n)} ${n === 1 ? "call was" : "calls were"} held back by the checks in these results: show ${n === 1 ? "it" : "them"}`)) : null,
    h("div", { class: "tablewrap" }, h("table", { "aria-label": "The checks of this insertion" }, h("thead", null, h("tr", null, ["", "Check", "What it found"].map(text => h("th", { scope: "col" }, text)))),
      h("tbody", null, list.map(row => h("tr", null, h("td", null, mark(row.state)), h("td", null, row.label), h("td", null, row.value || "")))))),
    cautions.length ? h("ul", { class: "plain" }, cautions.map(flag => h("li", null, icon("warn"), " ", flag.text))) : null,
    !v.checks.reads ? h("p", { class: "muted" }, "Its reads are not in the results file, which holds them for the insertions that rank highest: an insertion without reads is never listed above one with reads.") : null,
    h("p", null, h("a", { href: listHref({ order: "engine" }) }, "Order the list by the engine's level instead")));
}
function joinsTable(joins, chr, donor, transfer) {
  if (!joins.length) return h("p", null, "No join was found: no read crosses between the genomes, and too few reads are cut short at one base. The read pairs still point at this place.");
  const overlap = join => (join.microhomology == null ? "–" : join.microhomology > 0 ? plural(Math.round(join.microhomology), "base") : join.microhomology < 0 ? `none; ${plural(Math.round(-join.microhomology), "extra base")}` : "none");
  const heads = [[`${upper(HOST())} lies`], [`Base on ${HOST()}`], [`Base on the donor`], ["Donor runs"], ["Chimeric fragments", 1], ["Cut short here", 1], ["Fragments in all", 1], ["Longest match, human / donor", 1], [term("overlap", "Shared bases")], ["Gene"]];
  return h("div", { class: "tablewrap" }, h("table", { "aria-label": "The joins found at this place" }, h("thead", null, h("tr", null, heads.map(([label, right]) => h("th", { scope: "col", class: right ? "r" : "" }, label)))),
    h("tbody", null, joins.map(join => h("tr", null, h("td", null, join.flank === "L" ? "to the left" : "to the right"), h("td", null, place(chr, join.recipient)),
      h("td", null, join.donor != null ? h("a", { href: donorHref(join.donor_chrom ?? donor, { at: join.donor, site: transfer?.id }) }, donorPlace(join, donor)) : h("span", { class: "muted" }, "not known")),
      h("td", null, join.orientation === "+" ? "forward" : join.orientation === "-" ? "reversed" : "not known"), h("td", { class: "r" }, number(join.split)), h("td", { class: "r" }, number(join.clipped)), h("td", { class: "r" }, number(join.fragments)),
      h("td", { class: "r" }, join.reach ? `${number(join.reach[0])} / ${number(join.reach[1])}` : "–"), h("td", null, overlap(join)), h("td", null, join.genes ? `${short(join.genes, 40)}${join.where ? `, ${WHERE[join.where] ?? join.where}` : ""}` : join.where ? WHERE[join.where] ?? join.where : "–"))))));
}
function samplesTable(transfer, at) {
  return sortableTable([
    { key: "sample", label: "Sample", render: row => tipOn(h("a", { href: sampleHref(row.sample) }, row.sample), () => sampleHoverLines(row.sample)), value: row => row.sample },
    { key: "own", label: "This sample alone", render: row => evidence(row.tier ?? 0), value: row => row.tier ?? 9 },
    { key: "fragments", label: "DNA fragments", numeric: true, render: row => number(row.fragments), value: row => row.fragments },
    { key: "chimeric", label: "Chimeric", numeric: true, render: row => number(row.split), value: row => row.split },
    { key: "hybrid", label: "Hybrid", numeric: true, render: row => number(row.discordant), value: row => row.discordant },
    { key: "join", label: "Join", render: row => (row.breakpoint ? `${number(row.breakpoint.recipient)}${row.breakpoint.donor != null ? ` | ${donorLabel(transfer.v.donor)} ${number(row.breakpoint.donor)}` : ""}` : "–"), value: row => row.breakpoint?.recipient ?? 0 },
    { key: "chance", label: "By chance", render: row => (row.log10_e != null ? chanceWords(row.log10_e) : "–"), value: row => row.log10_e ?? 99 },
    { key: "reads", label: "", render: row => h("a", { class: "see", href: at(row.sample) }, "See its reads") },
  ], transfer.v.rows, { id: `samples-of-${transfer.id}`, limit: 40, label: "The samples that have this insertion" });
}
function genesInside(transfer) {
  const host = h("div"), models = transfer.gene_models ?? [];
  let close = false;
  const pick = () => { const control = seg("How much of the genes to draw", [["whole", "Whole genes"], ["close", "Close up"]], close ? "close" : "whole", key => { close = key === "close"; holder.replaceChildren(pick()); geneStrip(host, transfer, close); }); return control; };
  const holder = h("div", null, pick());
  registerDraw(() => geneStrip(host, transfer, close), host);
  return h("div", { class: "stack-s" }, holder, host, h("p", { class: "note" }, models.length ? `${transfer.v.genes.length ? "" : "The insertion lies between genes, so the nearest gene on each side is drawn. "}Boxes are exons, the line between them is intron, and small arrows show which way the gene reads.` : "No gene lies within 100 kb of this place in the gene file."));
}
function donorInside(transfer) {
  const { left, right, stretch, towards, contig } = joinsOf(transfer), host = h("div"), label = contig?.label ?? DONOR.name;
  if (stretch?.kind === "rough") { // where the reads really match, when they are kept: a single stray match far away does not count for all that lies between
    const pairs = transfer.v.samples.flatMap(sample => readsOf(transfer, sample).pairs), groups = matchGroups(pairs.some(pair => pair.sure) ? pairs.filter(pair => pair.sure) : pairs, contig?.name);
    if (groups.length) stretch.boxes = groups.map(group => [group.from, group.to]);
  }
  const pins = [left, right].filter(join => join?.donor != null).map(join => ({ pos: join.donor, flank: join.flank, towards: towards(join), label: number(join.donor) }));
  registerDraw(() => donorTrack(host, { pins, stretch, lanes: 3, contig }), host);
  const note = stretch?.kind === "wrap" ? `The two joins lie near the two ends of the ${label} reference, so the inserted DNA runs past its end and on from its start${(contig?.genes ?? []).some(gene => gene.kind === "LTR") ? ", as a provirus does from one LTR to the other" : ""}. The joins cannot say how much lies between them, so only the ends are shaded.`
    : stretch?.kind === "rough" ? `Shaded: where the reads of this insertion match ${label}. How far the inserted DNA goes beyond that is not known.` : stretch ? `The shaded stretch is the ${label} DNA that this insertion holds, from join to join${genesInStretch(stretch, contig).length ? `: ${listOf(genesInStretch(stretch, contig).map(gene => gene.name))}` : ""}.` : "";
  return h("div", { class: "stack-s" }, host, note ? h("p", { class: "note" }, note) : null, h("p", null, h("a", { href: donorHref(contig?.name ?? transfer.v.donor, { at: left?.donor ?? right?.donor, site: transfer.id }) }, `${label}: all its genes, joins and bases`)));
}
function nearbyInside(transfer, near) {
  const spot = (DOC?.hotspots ?? []).find(each => each.transfers?.includes(transfer.id));
  return h("div", { class: "stack-s" }, h("ul", { class: "plain" }, near.slice(0, 12).map(other => h("li", null, h("a", { href: insertionHref(other) }, `${donorShortLabel(other.v.donor, 28)} at ${other.v.locusText}`), `, ${distance(Math.abs(other.v.at - transfer.v.at))} away, ${tierWord(other.v.tier)}, ${plural(other.v.nsamples, "sample")}`))),
    near.length > 12 ? h("p", null, `and ${number(near.length - 12)} more.`) : null,
    spot ? h("p", null, "This stretch is a ", term("hotspot", "hotspot"), ": ", insertionTally({ region: `${spot.chr}:${spot.start}-${spot.stop}`, tier: "all" }), ` of ${plural(spot.n_samples, "sample")} within ${distance(spot.stop - spot.start)}.`) : null);
}

// ---------- The page ----------

// Previous and next in the list the reader came from, and a menu to jump within it, as the first Wallaby had for its locus IDs
function stepper(transfer) {
  let order = shownOrder.get("insertions") ?? [];
  if (!order.includes(transfer)) { order = select({}); lastList = { filter: tidy({}), href: listHref({}) }; }
  if (!order.includes(transfer)) { const filter = { tier: String(transfer.v.tier || "all") }; order = select(filter); lastList = { filter: tidy(filter), href: listHref(filter) }; }
  shownOrder.set("insertions", order);
  const at = order.indexOf(transfer), step = (offset, label, key) => { const other = order[at + offset]; return h("a", { class: "btn", href: other ? insertionHref(other) : undefined, "aria-disabled": other ? undefined : "true", "data-key": `step${offset}`, "aria-label": `${label} insertion (key ${key})`, title: `${label} (${key})` }, offset < 0 ? icon("left") : null, label, offset > 0 ? icon("right") : null); };
  const from = clamp(at - 60, 0, Math.max(0, order.length - 120)), near = order.slice(from, from + 120);
  const jump = h("select", { "aria-label": "Jump to another insertion of the list", "data-key": "jump", onchange: event => goTo(insertionHref(BY_ID.get(Number(event.target.value)))) }, near.map(each => h("option", { value: each.id, selected: each === transfer }, `${each.id} · ${MULTI ? `${donorShortLabel(each.v.donor, 14)} · ` : ""}${each.v.point ? "join at " : "about "}${each.v.locusText}`)));
  jump.value = String(transfer.id);
  return h("div", { class: "stepper" }, h("a", { class: "back", href: lastList.href, "data-count": order.length === count(lastList.filter) ? order.length : undefined, "data-list": "insertions" }, icon("left"), `Back to the list (${number(order.length)})`),
    h("div", { class: "steps" }, h("span", { class: "muted" }, `${number(at + 1)} of ${number(order.length)}`), step(-1, "Previous", "k"), jump, step(1, "Next", "j")));
}

function teFingerprintDiagram(teFp) {
  const W = 540, H = 96;
  const endColor = ok => (ok === true ? "var(--ok)" : ok === false ? "var(--warn)" : "var(--ink-3)");
  const endWord = (side, ok) => `${side}: ${ok === true ? "TIR/LTR end" : ok === false ? "internal break" : teFp.terminal === "none" ? "n/a" : "unresolved"}`;
  const svg = s("svg", { class: "chart te-diagram", viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": `TE termini schematic for ${teFp.family}: ${endWord("Left", teFp.left_at_end)}, ${endWord("Right", teFp.right_at_end)}` });
  // Host flanks
  svg.append(
    s("rect", { x: 14, y: 34, width: 102, height: 18, rx: 3, fill: "var(--human)" }),
    s("rect", { x: 424, y: 34, width: 102, height: 18, rx: 3, fill: "var(--human)" }),
    s("text", { x: 65, y: 26, "text-anchor": "middle", class: "te-lbl" }, upper(HOST())),
    s("text", { x: 475, y: 26, "text-anchor": "middle", class: "te-lbl" }, upper(HOST())));
  // Donor TE body + TIR/LTR end caps
  svg.append(
    s("rect", { x: 120, y: 31, width: 300, height: 24, rx: 4, fill: "var(--donor)", "fill-opacity": 0.28, stroke: "var(--donor)", "stroke-width": 1.5 }),
    s("rect", { x: 120, y: 31, width: 22, height: 24, rx: 3, fill: "var(--donor-soft)", stroke: "var(--donor)", "stroke-width": 1.5 }),
    s("rect", { x: 398, y: 31, width: 22, height: 24, rx: 3, fill: "var(--donor-soft)", stroke: "var(--donor)", "stroke-width": 1.5 }),
    s("text", { x: 270, y: 47, "text-anchor": "middle", class: "strong te-body-lbl" }, `${teFp.family || "Element"} (${teFp.class || "TE"})`));
  // Left & right join pins
  for (const [px, ok, side] of [[118, teFp.left_at_end, "L"], [422, teFp.right_at_end, "R"]]) {
    const col = endColor(ok);
    svg.append(
      s("line", { x1: px, x2: px, y1: 16, y2: 64, stroke: col, "stroke-width": 2, "stroke-dasharray": ok == null ? "3 2" : "none" }),
      s("circle", { cx: px, cy: 16, r: 5, fill: ok == null ? "var(--bg)" : col, stroke: col, "stroke-width": 2 }),
      s("text", { x: px, y: 76, "text-anchor": "middle", class: "te-end-lbl", style: { fill: col } }, endWord(side, ok)));
  }
  const tsd = teFp.observed_tsd_bp != null ? `TSD: ${teFp.observed_tsd_bp} bp${teFp.tsd_seq ? ` (${teFp.tsd_seq})` : ""}` : "TSD: needs both ends";
  const exp = teFp.expected_tsd?.[1] ? ` · expected ${teFp.expected_tsd[0]}–${teFp.expected_tsd[1]} bp${teFp.expected_motif ? ` ${teFp.expected_motif}` : ""}` : "";
  svg.append(s("text", { x: 270, y: 90, "text-anchor": "middle", class: "te-tsd-lbl" }, `${tsd}${exp}`));
  return svg;
}

function viewInsertion(route) {
  const transfer = BY_ID.get(Number(route.args[0]));
  if (!transfer) return notFound("There is no such insertion", `These results have no insertion with the locus ID ${route.args[0] ?? ""}.`, h("a", { href: listHref({}) }, "All putative insertions"), "insertions");
  const v = transfer.v, label = donorLabel(v.donor), shortLabel = donorShortLabel(v.donor, 40), root = h("div", { class: "stack" });
  const keeps = row => v.loci.some(locus => locus.sample === row.sample && locus.detail?.length);
  const sample = v.samples.includes(route.query.get("sample")) ? route.query.get("sample") : (v.rows.find(keeps) ?? v.rows[0])?.sample ?? v.samples[0] ?? "";
  const view = READ_VIEWS.some(([name]) => name === route.query.get("view")) ? route.query.get("view") : "", at = more => insertionHref(transfer, { sample: route.query.get("sample"), view, copies: route.query.get("copies"), weak: route.query.get("weak"), ...more });
  lastInsertion = transfer.id;
  const tag = statusTag(transfer);
  root.append(stepper(transfer),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, MULTI ? kindDot(CONTIG.get(v.donor)?.kind) : null, `${shortLabel} in ${v.genes.length ? `${v.genes[0]}, ${transfer.chr}` : transfer.chr}`, watch.has(transfer) ? h("span", { class: "star", title: "On your watchlist" }, icon("star")) : null), h("p", { class: "sub" }, [donorCommonName(v.donor) !== shortLabel ? donorCommonName(v.donor) : "", `Putative insertion ${transfer.id}`].filter(Boolean).join(" · "), HAS_SAMPLE_GROUPS && sample ? [" ", sampleGroupTag(BY_SAMPLE.get(sample))] : null, tag ? [" ", tag] : null)),
    verdict(transfer));
  if (META.note) root.append(notice("warn", h("p", null, META.note)));

  // the reads, first and largest
  const reads = readsOf(transfer, sample), several = v.rows.length > 1;
  const choice = several ? menu("Sample", v.rows.map(row => ({ text: `${row.sample}: ${plural(row.fragments, "fragment")}${keeps(row) ? "" : ", counts only"}`, href: at({ sample: row.sample }), current: row.sample === sample })), { key: "reads-sample" }) : null;
  root.append(readsBlock(reads, { view, at: name => at({ view: name }), href: at, copies: route.query.get("copies") === "1", weak: route.query.get("weak") ?? "", key: `${transfer.id} ${sample}`, title: several ? "The reads in" : `The reads in ${sample}`, choice, genes: transfer.gene_models ?? [] }));

  // the numbers, in the owner's words
  const { left, right } = joinsOf(transfer), joinAt = [left, right].filter(Boolean), sureText = v.sure != null ? `, ${v.sure === v.fragments ? "all" : number(v.sure)} fit only here` : "";
  root.append(block("The numbers", { id: "numbers" }, facts([
    { label: "Place", value: region(transfer.chr, transfer.start, transfer.stop), note: `${number(transfer.stop - transfer.start + 1)} bases covered by the reads` },
    { label: "Read pairs that cross", term: "crossing", value: number(v.crossing), note: `${plural(v.fragments, "distinct fragment")}${sureText}; ${plural(v.reads, "read")} on ${HOST()}` },
    { label: "Chimeric reads", term: "chimeric", value: number(v.chimeric), note: "fragments with a read through the join" },
    { label: "Hybrid pairs", term: "hybrid", value: number(v.hybrid), note: "fragments with one read on each genome" },
    { label: `Join on ${HOST()}`, term: "join", value: joinAt.length ? joinAt.map(join => number(join.recipient)).join(" and ") : "not known", note: joinAt.length ? `on ${transfer.chr}` : "" },
    { label: `Join on ${shortLabel}`, value: joinAt.some(join => join.donor != null) ? joinAt.filter(join => join.donor != null).map(join => number(join.donor)).join(" and ") : "not known", note: v.orientation ? `the donor reads ${v.orientation === "+" ? "forward" : "backwards"} here` : "its direction is not known" },
    ANNOTATED ? { label: "Gene", value: v.genes.length ? h("span", null, v.genes.slice(0, 3).flatMap((g, i) => [i ? ", " : "", tipOn(h("a", { href: geneHref(g, { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, g), () => geneHoverLines(g))]), v.genes.length > 3 ? ` and ${number(v.genes.length - 3)} more` : null) : "none", note: v.genes.length ? WHERE[v.where] ?? v.where : spotText(transfer) } : null,
    SAMPLES.length > 1 ? { label: "Seen in", value: `${number(v.nsamples)} of ${number(SAMPLES.length)} samples` } : null,
    transfer.outside_known_human_te ? { label: "Human repeat context", value: "Outside known human TE sites", note: "No RepeatMasker TE within 500 bp" }
      : transfer.human_repeat ? { label: "Human repeat context", value: `${transfer.human_repeat.inside ? "Inside" : `Near (${number(transfer.human_repeat.distance)} bp)`} ${transfer.human_repeat.family}: ${transfer.human_repeat.name}`, note: "Known hg38 RepeatMasker TE site" } : null,
  ])));

  // the way on: the sample's quality, the sample, the donor, the genes, a genome browser
  root.append(h("div", { class: "goon" }, h("h2", null, "From here"), h("ul", null,
    h("li", null, h("a", { href: qualityHref(sample) }, `Quality control of ${sample}`), ": how good its reads are"),
    h("li", null, h("a", { href: sampleHref(sample) }, `Sample ${sample}`), ": all its insertions and donors"),
    h("li", null, h("a", { href: donorHref(v.donor, { at: v.point?.donor, site: transfer.id }) }, `Donor ${shortLabel}`), v.point?.donor != null ? ": its genes and bases, opened at this join" : ": its genes and bases"),
    v.genes.slice(0, 4).map(name => h("li", null, tipOn(h("a", { href: geneHref(name, { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, `Gene ${name}`), () => geneHoverLines(name)), ": every insertion in it")),
    h("li", null, h("button", { class: "link", type: "button", onclick: () => copyText(igvLocus(transfer), "Copied for IGV") }, "Copy the place for IGV"), `: ${igvLocus(transfer)}`))));

  // everything else is here, closed
  const near = (BY_CHR.get(transfer.chr) ?? []).filter(other => other !== transfer && Math.abs(other.v.at - v.at) <= 50_000).sort((a, b) => a.v.tier - b.v.tier || Math.abs(a.v.at - v.at) - Math.abs(b.v.at - v.at));
  const teFp = transfer.te_fingerprint;
  const teFold = teFp ? fold("Mechanistic fingerprint (TSD & termini)", () => h("div", { class: "stack-s" },
    teFingerprintDiagram(teFp),
    facts([
      { label: "Family / class", value: `${teFp.family} (${teFp.class})` },
      { label: "Verdict", value: String(teFp.verdict || "").replaceAll("_", " ") },
      { label: "Element termini", value: teFp.terminal === "none" ? "not applicable (no TIR/LTR)" : teFp.termini_ok == null ? "unresolved" : teFp.termini_ok ? "at TIR/LTR end" : "internal break", note: teFp.terminal === "none" ? "" : `L: ${teFp.left_at_end == null ? "–" : teFp.left_at_end ? "end" : "internal"}, R: ${teFp.right_at_end == null ? "–" : teFp.right_at_end ? "end" : "internal"}` },
      { label: "TSD", value: teFp.observed_tsd_bp == null ? "needs both ends" : `${teFp.observed_tsd_bp} bp${teFp.tsd_seq ? ` (${teFp.tsd_seq})` : ""}`, note: teFp.expected_tsd?.[1] ? `expected ${teFp.expected_tsd[0]}–${teFp.expected_tsd[1]} bp${teFp.expected_motif ? ` ${teFp.expected_motif}` : ""}` : "" },
      { label: "Vector / plasmid risk", value: teFp.vector_risk ? "Yes (engineered/backbone)" : "No" },
      teFp.notes?.length ? { label: "Notes", value: teFp.notes.join(" ") } : null,
    ])), { id: "te-fp", hint: String(teFp.verdict || "").replaceAll("_", " "), open: Boolean(teFp.termini_ok || teFp.observed_tsd_bp != null) }) : null;
  root.append(h("div", { class: "folds" },
    teFold,
    fold(`Why is it ${v.tier ? tierWord(v.tier) : "listed"}?`, () => whyInside(transfer), { id: "why", hint: "the rule, the reasons, chance" }),
    fold("How this rank is made", () => rankInside(transfer), { id: "rank", hint: `${v.checks.passed} of ${v.checks.applicable} checks passed`, counted: true }),
    fold("The joins, base by base", () => h("div", { class: "stack-s" }, joinsTable(v.joins, transfer.chr, v.donor, transfer), several || reads.joins.length > v.joins.length ? h("div", null, h("h3", null, `As seen in ${sample}`), joinsTable(reads.joins.slice(0, 9), transfer.chr, v.donor, transfer), reads.joins.length > 9 ? h("p", { class: "note" }, `The 9 best supported of ${number(reads.joins.length)}.`) : null) : null), { id: "joins", hint: plural(v.joins.length, "join") }),
    several || SAMPLES.length > 1 ? fold("The samples that have it", () => samplesTable(transfer, name => at({ sample: name })), { id: "samples", hint: `${number(v.nsamples)} of ${number(SAMPLES.length)}`, open: several }) : null,
    ANNOTATED || transfer.gene_models?.length ? fold("The genes around it", () => genesInside(transfer), { id: "genes", hint: spotText(transfer) }) : null,
    CONTIGS.length ? fold(`Where on ${shortLabel}`, () => donorInside(transfer), { id: "donor", hint: v.joinText ? v.joinText.split(":").at(-1) : "" }) : null,
    v.donors.length > 1 ? fold("Other donors among its reads", () => h("ul", { class: "plain" }, v.donors.map(([name, fragments]) => h("li", null, h("a", { href: donorHref(name) }, donorShortLabel(name, 36)), `: ${plural(fragments, "fragment")}`))), { id: "donors-here", hint: plural(v.donors.length, "donor") }) : null,
    near.length ? fold("Other insertions nearby", () => nearbyInside(transfer, near), { id: "near", hint: `${number(near.length)} within 50 kb` }) : null));
  return finish(`${shortLabel} in ${v.name}, insertion ${transfer.id}`, root, "reads");
}
let lastInsertion = null; // the insertion that "Reads" in the top bar goes back to

// A place that does not count as an insertion: its reads and joins, drawn as for an insertion
function viewPlace(route) {
  const locus = BY_KEY.get(route.args[0]);
  if (!locus) return notFound("There is no such place", "", h("a", { href: placesHref({}) }, "All places that do not count"), "insertions");
  const transfer = BY_LOCUS_KEY.get(locus.key), root = h("div", { class: "stack" }), view = READ_VIEWS.some(([name]) => name === route.query.get("view")) ? route.query.get("view") : "";
  const reads = readsFrom([locus], { donor: transfer?.v.donor ?? donorOfLocus(locus) }), shortLabel = donorShortLabel(reads.donor, 40);
  root.append(h("div", { class: "stepper" }, h("a", { class: "back", href: placesHref({}) }, icon("left"), "All places that do not count")),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, `${shortLabel} reads at ${region(locus.chr, locus.start, locus.stop)}`), h("p", { class: "sub" }, `In ${locus.sample}${locus.genes ? `, in ${short(locus.genes, 60)}` : locus.nearest ? `, near ${locus.nearest}` : ""}`)),
    transfer ? h("p", null, h("a", { href: insertionHref(transfer) }, `This place is part of insertion ${transfer.id}`)) : h("p", { class: "sentence" }, `This does not count as an insertion: reads of both genomes gather here, but each of them fits several places in the ${HOST()} genome.`),
    readsBlock(reads, { view, at: name => address(`place/${encodeURIComponent(locus.key)}`, { view: name, copies: route.query.get("copies"), weak: route.query.get("weak") }), href: more => address(`place/${encodeURIComponent(locus.key)}`, { view, copies: route.query.get("copies"), weak: route.query.get("weak"), ...more }),
      copies: route.query.get("copies") === "1", weak: route.query.get("weak") ?? "", key: locus.key, title: `The reads in ${locus.sample}` }),
    block("The numbers", { id: "numbers" }, facts([
      { label: "Read pairs that cross", term: "crossing", value: number(locus.pairs), note: plural(locus.fragments, "distinct fragment") }, { label: "Fit only here", term: "sure", value: number(locus.unique) },
      { label: "Chimeric reads", term: "chimeric", value: number(locus.split) }, { label: "Hybrid pairs", term: "hybrid", value: number(locus.discordant) }, { label: "By chance", term: "chance", value: chanceWords(locus.log10_e) }])),
    h("div", { class: "folds" }, fold("The joins, base by base", () => joinsTable((locus.breakpoints ?? []).slice(0, 9), locus.chr, reads.donor), { id: "joins", hint: plural(locus.breakpoints?.length ?? 0, "join") })));
  return finish(`Place ${locus.chr}:${number(locus.start)}`, root, "insertions");
}
