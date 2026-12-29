// 35-reads: the reads behind one insertion in one sample, drawn the way they lie: Human | Donor | Human.
//
// Of each read pair the results keep where its parts match (locus.detail): on human and on the donor, the first and the last base, how many bases of
// the read were cut off before and after the match, and the strand. That is all that is drawn, to scale; nothing is aligned or worked out anew.
// The results do not keep which of the two reads is R1, nor the bases of the reads, so neither is claimed here.

const REACH = 900; // bases from a join that are drawn to scale: a DNA fragment is seldom longer. What lies further is drawn as a mark at the edge
const LOOSE = 35; // bases by which a match may run over the join (bases that both genomes share)
const FIRST_ROWS = 40; // rows that a long list draws first: the strong rows and, when the band is open, the weak ones, each by themselves

// ---------- What there is to draw ----------

// A match along its read, as the read was sequenced: [first base, one past the last, length of the read]
function alongRead([start, end, before, after, strand]) {
  const length = end - start + 1, first = strand === "-" ? after : before;
  return [first, first + length, before + length + after];
}
// Where a match on human and a match on the donor follow each other along one read, by the engine's own rule (segments.join), or null.
// flank "L": human lies left of the join and the donor right of it; "R": the other way round.
function crossOf(human, donor) {
  const [h0, h1, hn] = alongRead(human), [d0, d1, dn] = alongRead(donor);
  if (Math.abs(hn - dn) > 12 || h1 - h0 < 20 || d1 - d0 < 20) return null;
  let donorFirst, gap;
  if (d1 <= h0 + 30 && h0 - d1 <= 5 && d0 < h0) { donorFirst = true; gap = h0 - d1; }
  else if (h1 <= d0 + 30 && d0 - h1 <= 5 && h0 < d0) { donorFirst = false; gap = d0 - h1; } else return null;
  const both = Math.max(0, -gap);
  if (d1 - d0 - both < 15 || h1 - h0 - both < 15) return null;
  const up = human[4] === "+", along = donor[4] === "+";
  return { at: donorFirst === up ? human[0] : human[1], donor: donorFirst === along ? donor[1] : donor[0], flank: up !== donorFirst ? "L" : "R", reach: [h1 - h0, d1 - d0], donorChrom: donor[5] ?? null }; // reach: bases of the read that match each genome
}

// The kinds of evidence, in the order they are drawn, with the names of the first Wallaby (chimeric, hybrid)
const GROUPS = {
  chimeric: { title: "Chimeric reads", one: "One read crosses straight from host into donor", many: "chimeric" },
  hybrid: { title: "Hybrid pairs", one: "One mate on host, one on donor", many: "hybrid" },
  human2: { title: "Both on human", one: "Both mates on host; one also matches donor", many: "both on human" },
  donor2: { title: "Both on donor", one: "Both mates on donor; one also matches host", many: "both on the donor" },
  other: { title: "Other pairs", one: "Crosses between genomes elsewhere", many: "other" },
};

// Two pairs are copies of one another when every match of one is a match of the other, to the base and to the strand (and both fit only here or neither does).
const partKey = part => part.join(","), copyKey = pair => `${pair.group}|${pair.sure ? 1 : 0}|${pair.human.map(partKey).sort().join(";")}|${pair.donor.map(partKey).sort().join(";")}`;
const SHORT = 35; // bases that a match must reach at a join to count as strong evidence: the engine's MIN_REACH
const longest = parts => top(parts.map(part => part[1] - part[0] + 1));
// How far the weaker side of a pair reaches, in bases, or null when it has no match on one of the genomes: for a read that crosses the join the shorter side of it (the least of any way, where
// its matches fit together in more than one), for any other pair the shorter of its longest matches on the two genomes
const reachOf = pair => { const { cross } = pair; return cross ? (cross.unclear ? cross.least : Math.min(...cross.reach)) : pair.human.length && pair.donor.length ? Math.min(longest(pair.human), longest(pair.donor)) : null; };
// What is said of a donor match that is not drawn to scale (see placePair): it lies at the join but reaches past the end of the insertion, or it does not lie next to the join. Where the end that it is
// measured from was not read through, the donor base of that end is a guess (the nearest of the donor matches, `nearestDonor`), so it is the estimated end that the match reaches past
const pastWords = part => (part.past ? `${part.covers ? "overlaps" : "lies next to"} the join but reaches ${plural(part.past, "base")} past the ${part.estimated ? "estimated " : ""}end of the insertion${part.covers ? ` (up to ${LOOSE} are allowed)` : ""}` : "does not lie next to the join");
// Why a pair is weak evidence, or "": it fits other places too, or a match is under 35 bases (at the join, for a read that crosses it), or a match of the pair does not fit at the join
function weakness(pair, frame) {
  if (!pair.sure) return "it fits other places too";
  const { cross } = pair, reach = reachOf(pair) ?? SHORT;
  if (reach < SHORT) {
    if (cross?.unclear) return `the results do not say which two matches make the read that crosses the join, and one way of pairing them reaches only ${reach} bases`;
    if (cross) return `only ${reach} bases of the read reach into ${cross.reach[1] <= cross.reach[0] ? "the donor" : HOST()} at the join`;
    return `a ${longest(pair.donor) <= longest(pair.human) ? "donor" : HOST()} match of only ${reach} bases`;
  }
  const placed = placePair(pair, frame), nearHuman = placed.some(part => part.genome === "human" && part.zone !== "far" && part.part[1] - part.part[0] + 1 >= 30);
  const crossAtJoin = Boolean(cross) && [frame.left, frame.right].some(end => end && Math.abs(cross.at - end.at) <= 3);
  const fars = placed.filter(part => {
    if (part.zone !== "far") return false;
    if (part.genome === "donor") return !part.otherContig && !(frame.multiContig && !part.part[5] && crossAtJoin);
    return !(nearHuman && part.part[1] - part.part[0] + 1 < 30);
  }), far = fars[0];
  if (!far) return "";
  if (far.genome !== "donor") return `a match of the pair reaches more than ${number(REACH)} bases from the join`; // that is all that the results say: not that the read belongs to another place
  return `a match of the pair on the donor ${pastWords(fars.find(part => part.genome === "donor" && part.past) ?? far)}`; // the match that lies at the join, if there is one: it says more
}
// The order of a long list of rows, in which it is cut and in which the table lists it: the strong rows before the weak ones; among the strong rows the kinds as GROUPS has them, and in each kind the
// strongest first. Strong is what the owner asked for: a read across the join by the donor bases it reaches (the longest overhang first); any other row by how far the weaker side of its matches reaches.
// The weak rows are one list for all kinds, by how far the weaker side of their matches reaches, so that a cut leaves out only the weakest of them (a weak hybrid pair with matches of 137 bases is not
// below chimeric reads that reach 20 to 34).
// A read across the join whose stored matches fit together in more than one way (`cross.unclear`) has no overhang that the page can name: the first way's is one of several, and it is not shown. Such a read
// stands where the least donor overhang of its ways puts it (`cross.leastDonor`, a length that holds whichever way is right; the page never shows more of it), and where that is a tie, after the clear row.
const GROUP_ORDER = Object.keys(GROUPS);
const overhangOf = pair => (pair.cross ? (pair.cross.unclear ? pair.cross.leastDonor : pair.cross.reach[1]) : 0);
const strengthOf = pair => (pair.cross && !pair.weak ? overhangOf(pair) : reachOf(pair) ?? longest([...pair.human, ...pair.donor]));
const byStrength = (a, b) => Boolean(a.weak) - Boolean(b.weak) || (a.weak ? 0 : GROUP_ORDER.indexOf(a.group) - GROUP_ORDER.indexOf(b.group)) || strengthOf(b) - strengthOf(a) || Number(Boolean(a.cross?.unclear)) - Number(Boolean(b.cross?.unclear));
// The rows of one place that are drawn, `items` being the rows (each with its `weak` text, "" for a strong one). `open`: the band of weak rows is open; `more`: the whole list was asked for; `table`: the table lists
// everything. Returns the strong and the weak rows, `ranked` (every row that can be drawn, in order) and `pairs` (the rows that are drawn). Each list is ordered first and cut after: what a cut hides is the weakest.
const MIN_PER_GROUP = 8; // preview rows guaranteed to every present strong section (5 groups × 8 = 40 = FIRST_ROWS)
function capStrong(ordered) {
  if (ordered.length <= FIRST_ROWS) return ordered;
  const byGroup = GROUP_ORDER.map(name => ordered.filter(item => item.group === name)).filter(g => g.length);
  const take = byGroup.map(g => Math.min(g.length, MIN_PER_GROUP));
  let spare = FIRST_ROWS - take.reduce((a, b) => a + b, 0);
  for (let i = 0; i < byGroup.length && spare > 0; i++) {
    const add = Math.min(byGroup[i].length - take[i], spare);
    take[i] += add;
    spare -= add;
  }
  return byGroup.flatMap((g, i) => g.slice(0, take[i]));
}
function planRows(items, { open = false, more = false, table = false } = {}) {
  const strong = items.filter(item => !item.weak), faint = items.filter(item => item.weak), rank = list => [...list].sort(byStrength), cap = (list, grouped = false) => (more || table ? list : grouped ? capStrong(list) : list.slice(0, FIRST_ROWS));
  const ranked = table ? rank(items) : rank([...strong, ...(open ? faint : [])]);
  return { strong, faint, ranked, pairs: table ? ranked : [...cap(rank(strong), true), ...(open ? cap(rank(faint)) : [])] };
}
// Pairs that are copies of one another become one row with the number of copies (`n`) and the pairs themselves (`members`), unless `every`, or the row was opened (`spread`)
function mergeCopies(pairs, { spread = new Set(), every = false } = {}) {
  const items = [], found = new Map();
  for (const pair of pairs) {
    const same = !every && !spread.has(pair.key) && found.get(pair.key);
    if (same) { same.n++; same.members.push(pair); continue; }
    const item = { ...pair, n: 1, members: [pair] };
    items.push(item);
    if (!every && !spread.has(pair.key)) found.set(pair.key, item);
  }
  return items;
}

// The reads of one sample at one place: {pairs, joins, loci, ...}. `best` is the join that the engine chose for the insertion.
function readsFrom(loci, { best = null, donor } = {}) {
  const pairs = [], seen = new Set(), chr = loci[0]?.chr ?? "", start = least(loci.map(locus => locus.start)), stop = top(loci.map(locus => locus.stop));
  for (const locus of loci) {
    for (const [kind, name, human, onDonor, flags = 2] of locus.detail ?? []) {
      if (seen.has(name)) continue; // a pair can touch two places of one insertion
      seen.add(name);
      // The results keep the matches of both reads of a pair together, without saying which read each is of. A read that runs from one genome into the other is one human
      // match followed along the read by one donor match; where more than one such two fit, the first is drawn, and `unclear` says that it is a guess (`least`: the least reach of any)
      let cross = null;
      if (flags & 1) {
        const found = [];
        for (const a of human) for (const b of onDonor) { const one = crossOf(a, b); if (one && one.at >= start - 50 && one.at <= stop + 50) found.push({ ...one, parts: [a, b] }); }
        if (found.length) cross = { ...found[0], unclear: found.some(one => one.at !== found[0].at || one.donor !== found[0].donor || (one.parts[1][5] ?? "") !== (found[0].parts[1][5] ?? "")), least: least(found.map(one => Math.min(...one.reach))), leastDonor: least(found.map(one => one.reach[1])) };
      }
      const pair = { name, human, donor: onDonor, sure: Boolean(flags & 2), cross, group: cross ? "chimeric" : ["hybrid", "human2", "donor2", "other"][kind] ?? "other" };
      pair.key = copyKey(pair);
      pairs.push(pair);
    }
  }
  const joins = loci.flatMap(locus => locus.breakpoints ?? []).sort((a, b) => (b.fragments ?? 0) - (a.fragments ?? 0));
  const near = best && joins.find(join => join.flank === best.flank && Math.abs(join.recipient - best.recipient) <= 3 && (join.donor != null) === (best.donor != null));
  const names = unique(loci.flatMap(locus => Object.keys(locus.viruses ?? {}))), mainDonor = donor ?? donorOfLocus(loci[0] ?? {});
  const longReads = loci.flatMap(locus => locus.long_reads ?? []).slice(0, 10);
  return { loci, pairs, joins, longReads, best: near ?? joins[0] ?? null, chr, start, stop, donor: mainDonor, others: names.filter(name => name !== mainDonor), sample: loci[0]?.sample ?? "",
    crossing: sum(loci, "pairs"), fragments: sum(loci, "fragments"), chimeric: sum(loci, "split"), hybrid: sum(loci, "discordant"), shared: sum(loci, "shared"),
    kept: sum(loci, locus => locus.detail?.length ?? 0) }; // read pairs in the file, which holds so many of a place at most: fewer than `crossing` when there are thousands
}
function readsOf(transfer, sample) {
  const loci = transfer.v.loci.filter(locus => locus.sample === sample);
  return { ...readsFrom(loci.length ? loci : transfer.v.lead ? [transfer.v.lead] : [], { best: transfer.v.point, donor: transfer.v.donor }), teFp: typeof resolveTeFp === "function" ? resolveTeFp(transfer) : (transfer.te_fingerprint ?? null) };
}
function tsdOf(frame, reads) {
  if (frame?.left?.state !== "read" || frame?.right?.state !== "read") return null;
  const bp = frame.left.at - frame.right.at + 1;
  if (bp < 1 || bp > 30) return null;
  const fp = reads?.teFp;
  return { bp, start: frame.right.at, end: frame.left.at, seq: fp?.tsd_seq || "", match: fp?.tsd_match ?? null, expected: fp?.expected_tsd ?? null, motif: fp?.expected_motif || "", family: fp?.family || "" };
}
function tsdTip(t, chr) {
  const e = typeof expBp === "function" ? expBp(t.expected) : (t.expected?.[1] ? (t.expected[0] === t.expected[1] ? `${t.expected[1]}` : `${t.expected[0]}–${t.expected[1]}`) : "");
  return [`Target site duplication: ${number(t.bp)} bp${t.seq ? ` (${t.seq})` : ""}`, `${chr}:${number(t.start)}–${number(t.end)} · duplicated at both ends`, ...(e ? [`Expected (${t.family || "TE"}): ${e} bp${t.motif ? ` ${t.motif}` : ""}${t.match ? " ✓" : t.match === false ? " (outside)" : ""}`] : [])];
}
const termTip = m => [`${m.side}: ${m.atEnd ? m.lbl : "internal"}${m.family ? ` (${m.family})` : ""}`, `Donor ${number(m.pos)}${m.len ? `/${number(m.len)} (${m.dist ? `${number(m.dist)} bp in` : "end"})` : ""}`];
const frameTerms = (fr, r) => {
  const fp = r?.teFp, c = contigOf(fr?.joinDonor ?? r?.donor), g = (e, k) => (e?.state === "read" ? teEndMeta(fp, e.join ?? { donor: e.donor }, k, c) : null);
  return !fp || fp.terminal === "none" || typeof teEndMeta !== "function" ? {} : { left: g(fr?.left, "L"), right: g(fr?.right, "R") };
};

// ---------- Where the two ends of the insertion lie ----------

// {left, right, way}: each end is null (not found) or {at: human base, donor: donor base or null, state}, with state "read" (a read runs through, both bases
// are known), "cut" (reads stop at one human base, the donor base is not known) or "near" (only pairs point at it). `way`: "+" when the donor reads forward.
function frameOf(reads) {
  const trusted = reads.pairs.some(pair => pair.sure) ? reads.pairs.filter(pair => pair.sure) : reads.pairs, { left, right } = endsOf(reads.joins, reads.best);
  // a hybrid pair points at the join: from human it reads towards the donor, and the donor read comes back towards it
  const votes = { L: [], R: [], "+": 0, "-": 0 };
  for (const pair of trusted) {
    if (pair.group !== "hybrid" || !pair.human.length || !pair.donor.length) continue;
    votes[mainOf(pair.human)[4] === "-" ? "R" : "L"].push(pair);
    votes[mainOf(pair.human)[4] === mainOf(pair.donor)[4] ? "-" : "+"]++;
  }
  const way = left?.orientation ?? right?.orientation ?? (votes["-"] > votes["+"] ? "-" : "+");
  const end = join => join && { at: join.recipient, donor: join.donor ?? null, state: join.donor != null ? "read" : "cut", join };
  const ends = { left: end(left), right: end(right) };
  const pointL = votes.L.filter(pair => !ends.right || mainOf(pair.human)[1] <= ends.right.at + LOOSE), pointR = votes.R.filter(pair => !ends.left || mainOf(pair.human)[0] >= ends.left.at - LOOSE);
  if (!ends.left && pointL.length) ends.left = { at: ends.right ? ends.right.at - 1 : top(pointL.map(pair => mainOf(pair.human)[1])), donor: null, state: "near", from: pointL };
  if (!ends.right && pointR.length) ends.right = { at: ends.left && ends.left.state !== "near" ? ends.left.at + 1 : least(pointR.map(pair => mainOf(pair.human)[0])), donor: null, state: "near", from: pointR };
  if (!ends.left && !ends.right) { // nothing says where the ends are (every read fits several places, or the reads are not kept): the middle of the place stands in
    const at = Math.round((reads.start + reads.stop) / 2);
    ends[votes.L.length > votes.R.length ? "left" : "right"] = { at, donor: null, state: "near", from: trusted };
  }
  const joinDonor = reads.best?.donor_chrom ?? ends.left?.join?.donor_chrom ?? ends.right?.join?.donor_chrom ?? reads.donor;
  const multiContig = Boolean(reads.others?.length) || (Boolean(joinDonor) && Boolean(reads.donor) && joinDonor !== reads.donor);
  // an end whose donor base is not known is drawn where the donor matches come nearest to it
  for (const [side, each] of Object.entries(ends)) {
    if (!each) continue;
    each.side = side;
    each.anchor = each.donor ?? nearestDonor(each.from ?? trusted, (side === "right") === (way === "+"), joinDonor) ?? null;
  }
  const { length = 0, circular = false } = contigOf(joinDonor) ?? {};
  let whole = null; // the length of the insertion, when both ends were read through and it is short enough to draw in one piece
  if (ends.left?.donor != null && ends.right?.donor != null) {
    whole = (way === "+" ? ends.right.donor - ends.left.donor : ends.left.donor - ends.right.donor) + 1;
    if (whole <= 0 && circular) whole += length;
    if (whole < 20 || whole > REACH) whole = null;
  }
  return { ...ends, way, known: Boolean(left?.orientation ?? right?.orientation), whole, length, circular, joinDonor, multiContig };
}
// The longest match of a list: a read can also have short ones that say less
const mainOf = parts => parts.reduce((best, part) => (part[1] - part[0] > best[1] - best[0] ? part : best));
// The end of the largest group of donor matches: the highest base or the lowest
function nearestDonor(pairs, highest, contig) {
  const all = pairs.flatMap(pair => pair.donor), mine = contig ? all.filter(part => !part[5] || part[5] === contig) : all;
  const parts = (mine.length ? mine : all).sort((a, b) => a[0] - b[0]), groups = [];
  for (const part of parts) { const last = groups.at(-1); if (last && part[0] - last.end <= 1000) { last.parts.push(part); last.end = Math.max(last.end, part[1]); } else groups.push({ parts: [part], end: part[1] }); }
  const main = groups.reduce((best, group) => (!best || group.parts.length > best.parts.length ? group : best), null);
  return main && (highest ? main.end : main.parts[0][0]);
}

// ---------- Where each match is drawn ----------

// How far a match lies from an end, in bases: [nearest, furthest], counted away from the join
function humanSpan([start, end], at, side) { return side === "left" ? [at - end, at - start + 1] : [start - at, end - at + 1]; }
function donorSpan([start, end], from, { way, length, circular }) {
  const up = (from.side === "left") === (way === "+"), span = up ? [start - from.anchor, end - from.anchor + 1] : [from.anchor - end, from.anchor - start + 1];
  if (circular && span[1] < 0) return [span[0] + length, span[1] + length]; // past the end of a circular genome and on from its start
  return span;
}

// A donor match that fits at neither end is not drawn to scale. When it lies at a join (it covers it, or lies within LOOSE bases of it) and goes on past the end of the insertion, this says by how many
// bases (`past`: the smallest over the ends, so the nearest to fitting) and whether it covers the join (`covers`); any other match is just not next to a join, and gets neither. `spans`: where it lies
// as seen from each end ([nearest, furthest] from `donorSpan`), `whole`: the length of the insertion where both ends were read through. A match may run LOOSE bases over the join; past that, or
// wholly outside it, or further than LOOSE past the other end of the insertion, it reaches past the end. Each of `spans` may have a third member, true where the end that it is measured from was not read
// through, so that its donor base is the nearest of the matches and not a base that a read joins (`estimated`: the end that the match reaches past is then an estimate, as the words say).
function overrun(spans, whole) {
  let found = null;
  for (const [near, far, estimated] of spans) {
    if (near > LOOSE + 1 || far < -LOOSE) continue; // it lies away from this join
    const past = Math.max(near < -LOOSE || far <= 0 ? -near : 0, whole && far - whole > LOOSE ? far - whole : 0);
    if (past > 0 && (!found || past < found.past)) found = { past, covers: near <= 0 && far > 0, estimated: Boolean(estimated) };
  }
  return found ?? {};
}
// Every match of a pair with the part of the picture it belongs to: {genome, part, zone: "left"|"right"|"far", from: the end it is measured from, span}
function placePair(pair, frame) {
  const { left, right } = frame, out = [];
  const siteL = left ? left.at : right.at - 1, siteR = right ? right.at : left.at + 1; // where human stops on the left, and goes on at the right
  let prefer = pair.cross ? (pair.cross.flank === "L" ? "left" : "right") : pair.human.length && mainOf(pair.human)[4] === "-" ? "right" : "left"; // the end that the pair speaks of
  if (!frame[prefer]) prefer = prefer === "left" ? "right" : "left";
  const room = frame.whole ? frame.whole + LOOSE : REACH, fits = span => span[0] >= -LOOSE && span[1] > 0 && span[1] <= room;
  for (const part of pair.human) {
    // bases of human that both ends keep (a repeat at the join) can be drawn on either side: on the side of the pair's own end
    const spanL = humanSpan(part, siteL, "left"), spanR = humanSpan(part, siteR, "right"), inL = spanL[0] >= -LOOSE, inR = spanR[0] >= -LOOSE;
    if (inL && (!inR || prefer === "left")) out.push({ genome: "human", part, zone: "left", span: spanL });
    else if (inR) out.push({ genome: "human", part, zone: "right", span: spanR });
    else { // the read matches human on both sides of the place, as it would without an insertion: one piece on each side
      if (spanL[1] > 0) out.push({ genome: "human", part, zone: "left", span: [0, spanL[1]], through: true });
      if (spanR[1] > 0) out.push({ genome: "human", part, zone: "right", span: [0, spanR[1]], through: true });
      if (spanL[1] <= 0 && spanR[1] <= 0) out.push({ genome: "human", part, zone: prefer, span: [0, part[1] - part[0] + 1], between: true }); // between two ends that are not known to the base: at the edge
    }
  }
  for (const part of pair.donor) {
    if (part[5] && frame.joinDonor && part[5] !== frame.joinDonor) { out.push({ genome: "donor", part, zone: "far", otherContig: part[5] }); continue; }
    const tries = [prefer, prefer === "left" ? "right" : "left"].map(side => frame[side]).filter(end => end?.anchor != null).map(end => ({ end, span: donorSpan(part, end, frame) }));
    const good = tries.filter(each => fits(each.span)), pick = good.length > 1 && !pair.cross ? good.reduce((a, b) => (b.span[0] < a.span[0] ? b : a)) : good[0];
    out.push(pick ? { genome: "donor", part, zone: pick.end.side, span: pick.span } : { genome: "donor", part, zone: "far", ...overrun(tries.map(each => [...each.span, each.end.state !== "read"]), frame.whole) });
  }
  for (const each of out) if (each.genome === "human" && each.span[1] > REACH) { each.edge = each.zone; each.zone = "far"; }
  return out;
}

// The picture's scale and borders for a width in pixels: the same bases are as long everywhere in it. `least_`: bases that each part has to have room for
function layoutOf(pairs, fr, width, least_ = {}) {
  const placed = pairs.map(pair => ({ pair, parts: placePair(pair, fr) })), all = placed.flatMap(e => e.parts), nr = width < 560;
  const fur = (g, z) => top(all.filter(e => e.genome === g && e.zone === z).map(e => e.span[1]));
  const has = { hl: Boolean(fr.left) || fur("human", "left") > 0, hr: Boolean(fr.right) || fur("human", "right") > 0 };
  const rm = (g, sd, n, on) => (on ? clamp(Math.max(fur(g, sd), least_[n] ?? 0) + 12, 110, REACH + 12) : 0);
  const b = { hl: rm("human", "left", "hl", has.hl), dl: fr.whole ? 0 : rm("donor", "left", "dl", fr.left), dr: fr.whole ? 0 : rm("donor", "right", "dr", fr.right), hr: rm("human", "right", "hr", has.hr) };
  const dFar = all.filter(e => e.genome === "donor" && e.zone === "far"), farDonor = dFar.length > 0, farL = all.some(e => e.edge === "left"), farR = all.some(e => e.edge === "right");
  const farOther = dFar.some(e => e.otherContig), farPast = dFar.some(e => e.past), farAway = dFar.some(e => !e.past && !e.otherContig), farGuess = dFar.some(e => e.past && e.estimated);
  const stub = nr ? 34 : 92, gap = nr ? 12 : 20, zone = nr ? 34 : 72, op = e => (e && e.state !== "read" ? gap : 0), bf = e => (e?.state === "near" ? gap : 0);
  const mid = fr.whole ? 0 : farDonor ? zone : fr.left && fr.right ? (nr ? 22 : 40) : (nr ? 16 : 28);
  const sp = (has.hl ? 0 : stub) + (has.hr ? 0 : stub) + op(fr.left) + op(fr.right) + bf(fr.left) + bf(fr.right) + mid + (farL ? zone : 0) + (farR ? zone : 0);
  const k = Math.max(0.001, (width - sp) / Math.max(1, b.hl + b.dl + b.dr + b.hr + (fr.whole ?? 0))), x = { from: farL ? zone : 0 };
  x.left = x.from + (has.hl ? b.hl * k : stub) + bf(fr.left); x.donorL = x.left + op(fr.left); x.middle0 = x.donorL + b.dl * k;
  x.middle1 = fr.whole ? x.donorL + fr.whole * k : x.middle0 + mid; x.donorR = fr.whole ? x.middle1 : x.middle1 + b.dr * k;
  x.right = x.donorR + op(fr.right); x.to = x.right + bf(fr.right) + (has.hr ? b.hr * k : stub);
  const humanL = x.left - bf(fr.left), humanR = x.right + bf(fr.right);
  const spot = e => {
    if (e.zone === "far") {
      if (e.genome === "human") return e.edge === "left" ? [4, zone - 10] : [width - zone + 10, width - 4];
      const m = fr.whole ? (x.donorL + x.donorR) / 2 : (x.middle0 + x.middle1) / 2, hf = Math.min(18, zone / 2 - 4);
      return [m - hf, m + hf];
    }
    const [n, f] = [Math.max(0, e.span[0]) * k, e.span[1] * k];
    return e.genome === "human" ? (e.zone === "left" ? [humanL - f, humanL - n] : [humanR + n, humanR + f]) : (e.zone === "left" ? [x.donorL + n, x.donorL + f] : [x.donorR - f, x.donorR - n]);
  };
  for (const row of placed) {
    for (const e of row.parts) { [e.x0, e.x1] = spot(e); const fw = e.part[4] !== "-"; e.right = e.genome === "human" || fr.way === "+" ? fw : !fw; }
    row.parts.sort((a, c) => a.x0 - c.x0);
    row.side = row.pair.cross ? row.pair.cross.flank : row.parts.some(e => e.genome === "human" && e.zone === "right") ? "R" : "L";
  }
  return { placed, k, x, humanL, humanR, has, stub, zone, farDonor, farOther, farPast, farAway, farGuess, farL, farR, width, narrow: nr, whole: Boolean(fr.whole) };
}

// The rows to draw, grouped: the owner's two kinds first, in each the left end before the right one, then as they lie
function groupedRows(layout) {
  return Object.keys(GROUPS).map(name => ({ name, ...GROUPS[name], rows: layout.placed.filter(row => row.pair.group === name).sort((a, b) => (name === "chimeric" ? byOverhang(a, b) : 0) || (a.side === b.side ? 0 : a.side === "L" ? -1 : 1) || a.parts[0].x0 - b.parts[0].x0 || b.parts.at(-1).x1 - a.parts.at(-1).x1) })).filter(group => group.rows.length);
}
// the chimeric reads with the longest stretch on the donor first: they say the most (a read that fits together in more than one way by the least of its ways, and after a clear read of the same length);
// the rest as they lie
const byOverhang = (a, b) => overhangOf(b.pair) - overhangOf(a.pair) || Number(Boolean(a.pair.cross?.unclear)) - Number(Boolean(b.pair.cross?.unclear));

// ---------- Words ----------

const HOST = () => (/human|hg\d|grch|chm13|t2t/i.test(RECIP.name) ? "human" : RECIP.name);
function matchWords([start, end, , , strand], genome) { return `${genome}: ${number(start)}–${number(end)}, ${plural(end - start + 1, "base")}${strand === "-" ? ", reverse" : ""}`; }
// What a row says when it is pointed at. The results keep the matches of a pair without saying which of its two reads each belongs to, so only the one read that runs
// from one genome into the other (the stored matches that follow each other along a read) is named; the rest are matches of the pair, the same ones counted once.
function pairLines(pair, reads) {
  const human = `${upper(HOST())}, ${reads.chr}`, label = donorLabel(reads.donor), donorOf = part => (part?.[5] ? (CONTIG.get(part[5])?.label ?? part[5]) : label), { cross } = pair, named = Boolean(cross) && !cross.unclear, used = new Set(named ? cross.parts : []), lines = [];
  lines.push(pair.n > 1 ? `${pair.name} and ${plural(pair.n - 1, "identical copy", "identical copies")}, probably PCR duplicates` : pair.name, `${GROUPS[pair.group].title}: ${GROUPS[pair.group].one}`);
  if (named) { const cl = donorOf(cross.donorChrom ? [0, 0, 0, 0, "+", cross.donorChrom] : cross.parts[1]); lines.push(`One read runs from ${HOST()} into ${cl} across the join: ${plural(cross.reach[0], "base")} on ${HOST()}, then ${plural(cross.reach[1], "base")} on ${cl}`); }
  else if (cross) lines.push(`One read runs from ${HOST()} into ${label} across the join, but the stored matches fit together in more than one way: which two make that read is not known`);
  const counted = new Map();
  for (const part of pair.human) if (!used.has(part)) { const text = matchWords(part, human); counted.set(text, (counted.get(text) ?? 0) + 1); }
  for (const part of pair.donor) if (!used.has(part)) { const text = matchWords(part, donorOf(part)); counted.set(text, (counted.get(text) ?? 0) + 1); }
  if (pair.group === "hybrid" && !cross && pair.human.length === 1 && pair.donor.length === 1) { // one match on each genome: one for each read of the pair
    lines.push(`One read matches ${matchWords(pair.human[0], `${HOST()}, ${reads.chr}`)}`, `Its partner matches ${matchWords(pair.donor[0], donorOf(pair.donor[0]))}`);
  } else {
    if (counted.size) lines.push(named ? "The pair's other matches, which the results do not tie to a read:" : "Matches of the pair (the results do not say which read each is of):");
    for (const [text, times] of counted) lines.push(times > 1 ? `${text}, matched ${times} times` : text);
    if ([...counted.values()].some(times => times > 1)) lines.push("The same stretch matches more than once: a repeat, which says little about where the DNA joined.");
  }
  if (lines.some(text => text.endsWith(", reverse"))) lines.push("Reverse: that match is on the opposite strand.");
  if (!pair.sure) lines.push(`Could also belong to another place in the ${HOST()} genome`);
  else if (pair.weak) lines.push(`Weak evidence: ${pair.weak}`);
  return lines;
}
function pairBrief(pair, reads) {
  const { cross } = pair, named = Boolean(cross) && !cross.unclear;
  const line2 = named ? `Split read: ${number(cross.reach[0])} bp ${HOST()} ↔ ${number(cross.reach[1])} bp ${donorShortLabel(cross.donorChrom ?? reads.donor, 20)}` : `${GROUPS[pair.group].title} — ${GROUPS[pair.group].one}`;
  const line3 = !pair.sure ? `Maps to multiple ${HOST()} loci (ambiguous)` : pair.weak ? `Weak: ${pair.weak}` : "Hover a coloured bar to inspect that segment.";
  return [`${pair.name}${pair.n > 1 ? ` (×${number(pair.n)} identical copies)` : ""}`, line2, line3];
}
function segmentLines(hit, pair, reads) {
  const hu = HOST(), dId = hit.part?.[5] || pair.cross?.donorChrom || reads.donor, dLbl = donorShortLabel(dId, 24);
  const bp = hit.bases ?? (hit.part ? hit.part[1] - hit.part[0] + 1 : 0);
  if (hit.kind === "cut-other") return [`Chimeric overhang on ${hit.otherLabel} (${number(bp)} bp)`, `Clipped part of this split read that extends past the join and maps to ${hit.otherLabel} instead of ${hit.ownLabel}.`, `Read pair ${pair.name}${pair.n > 1 ? ` (×${number(pair.n)} copies)` : ""}`];
  if (hit.kind === "cut-rest" || hit.kind === "rest") return [`Unmapped overhang (${number(bp)} bp)`, `Clipped bases past this alignment that did not match either ${hu} or ${dLbl}.`, `Read pair ${pair.name}`];
  if (hit.kind === "mate") return [`Paired mate on ${hit.otherLabel}`, `This read's partner from the same DNA fragment aligns on ${hit.otherLabel} instead of ${hit.ownLabel}.`, `Read pair ${pair.name}`];
  const { cross } = pair, named = Boolean(cross) && !cross.unclear;
  const isCrossH = named && hit.part === cross.parts[0], isCrossD = named && hit.part === cross.parts[1];
  const genomeLabel = hit.genome === "human" ? hu : dLbl;
  const where = hit.genome === "human" ? `${upper(hu)}, ${reads.chr}:${number(hit.part[0])}–${number(hit.part[1])}` : `${dLbl}:${number(hit.part[0])}–${number(hit.part[1])}`;
  const dir = hit.part[4] === "-" ? "reverse ← (opposite strand)" : "forward →";
  const otherCount = named ? pair.human.length + pair.donor.length - 2 : 0;
  const dupTimes = (hit.genome === "human" ? pair.human : pair.donor).filter(x => x[0] === hit.part[0] && x[1] === hit.part[1] && x[4] === hit.part[4] && (x[5] ?? "") === (hit.part[5] ?? "")).length;
  let title, desc;
  if (isCrossH) { title = `Split read — ${hu} half (${number(bp)} bp)`; desc = `Crosses straight across the join into ${dLbl} (continues ${number(cross.reach[1])} bp on ${dLbl}).`; }
  else if (isCrossD) { title = `Split read — ${dLbl} half (${number(bp)} bp)`; desc = `Same read as the ${number(cross.reach[0])} bp ${hu} bar; crosses straight across the join.`; }
  else if (cross && cross.unclear) { title = `Split-read candidate — ${genomeLabel} (${number(bp)} bp)`; desc = "Part of a chimeric pair; multiple alignments fit, so exact pairing is uncertain."; }
  else if (named && otherCount === 1) { title = `Paired mate — ${genomeLabel} (${number(bp)} bp)`; desc = `The other read from the same DNA fragment, mapped wholly on ${genomeLabel}${hit.overlaps ? " (overlaps the split read on a short fragment)" : ""}.`; }
  else if (named) { title = `Other match in pair — ${genomeLabel} (${number(bp)} bp)`; desc = `Additional alignment from this read pair on ${genomeLabel}${dupTimes > 1 ? ` (matched ${dupTimes}× — repeat)` : ""}${hit.overlaps ? " (overlaps another segment)" : ""}.`; }
  else if (pair.group === "hybrid" && pair.human.length === 1 && pair.donor.length === 1) { title = `Hybrid mate — ${genomeLabel} (${number(bp)} bp)`; desc = `One read of the pair maps to ${genomeLabel}; its partner maps to ${hit.genome === "human" ? dLbl : hu}.`; }
  else { title = `Read match — ${genomeLabel} (${number(bp)} bp)`; desc = `${GROUPS[pair.group].one}${dupTimes > 1 ? ` (matched ${dupTimes}× — repeat)` : ""}${hit.overlaps ? " (overlaps its mate)" : ""}.`; }
  const out = [hit.far ? `${title} · Off-scale` : title, desc];
  if (hit.far) out.push(hit.otherContig ? "Aligns to another homologous donor contig." : hit.past ? `${upper(pastWords(hit))}.` : hit.genome === "human" ? `More than ${number(REACH)} bp from the join (drawn at edge).` : "Away from the join (drawn off-scale).");
  out.push(`${where} · ${dir}`, `Read pair ${pair.name}${pair.n > 1 ? ` · ×${number(pair.n)} identical copies` : ""}${!pair.sure ? " · maps elsewhere too" : pair.weak ? ` · weak: ${pair.weak}` : ""}`);
  return out;
}

// ---------- Drawing ----------

let drawing = 0; // each drawing names its own patterns
// The arrows that a read is made of, one pattern for each way it can point
function arrows(svg, row, bar) {
  const id = `ar${++drawing}`, defs = svg.appendChild(s("defs")), high = Math.max(2, bar / 2 - 1.8), step = Math.max(6, bar * 0.72);
  for (const [name, path] of [["r", `M${step / 2 - high / 2} ${row / 2 - high}l${high} ${high}l${-high} ${high}`], ["l", `M${step / 2 + high / 2} ${row / 2 - high}l${-high} ${high}l${high} ${high}`]])
    defs.append(s("pattern", { id: `${id}${name}`, width: step, height: row, patternUnits: "userSpaceOnUse" }, s("path", { d: path, class: "arrow" })));
  return right => `url(#${id}${right ? "r" : "l"})`;
}
function readBar(parent, { x0, x1, y, bar, genome, fill, hollow, bases = 0 }) {
  const wide = Math.max(3, x1 - x0), box = { x: x0, y: y - bar / 2, width: wide, height: bar, rx: Math.min(2.5, bar / 3) };
  parent.append(s("rect", { ...box, class: `read ${genome}${hollow ? " hollow" : ""}` }));
  if (!hollow && wide > 7) parent.append(s("rect", { ...box, fill }));
  if (bases > 0 && bar >= 9) {
    const font = bar >= 14 ? 10.5 : bar >= 12 ? 9.5 : 7;
    const longTxt = `${bases} bp`, shortTxt = String(bases), tw = str => str.length * font * 0.62 + 6;
    const label = wide >= tw(longTxt) + 4 ? longTxt : wide >= tw(shortTxt) + 2 ? shortTxt : "";
    if (label) {
      const cx = x0 + wide / 2, cy = y + font * 0.34;
      if (!hollow) {
        const pw = Math.min(wide - 2, tw(label)), ph = Math.min(bar - 1, font + 2.5);
        parent.append(s("rect", { x: cx - pw / 2, y: y - ph / 2, width: pw, height: ph, rx: 2, class: `bar-pill ${genome}` }));
      }
      parent.append(s("text", { x: cx, y: cy, "text-anchor": "middle", class: hollow ? `bar-num hollow ${genome}` : "bar-num", style: { fontSize: `${font}px` } }, label));
    }
  }
}
const rowHeight = rows => (rows <= 12 ? { row: 26, bar: 15 } : rows <= 30 ? { row: 21, bar: 13 } : rows <= 90 ? { row: 15, bar: 9 } : { row: 9, bar: 6 });

// Rows that answer the pointer and the arrow keys: each segment (or row fallback) says what it is
function pickRows(host, svg, rows, height, lines, { width = 0, hitsOf = null } = {}) {
  const mark = svg.insertBefore(s("rect", { x: 0, width: "100%", height, class: "rowmark", hidden: "" }), svg.firstChild);
  const seg = svg.appendChild(s("rect", { class: "segmark", hidden: "" }));
  const pick = (at, event) => {
    if (at == null || at < 0 || at >= rows.length) { mark.setAttribute("hidden", ""); seg.setAttribute("hidden", ""); hideTip(); return; }
    mark.removeAttribute("hidden");
    mark.setAttribute("y", at * height);
    const box = svg.getBoundingClientRect();
    let hit = null;
    if (event && hitsOf) {
      const px = (event.clientX - box.left) * ((width || box.width || 1) / Math.max(1, box.width));
      const hits = hitsOf(rows[at]) ?? [];
      for (let j = hits.length - 1; j >= 0; j--) if (px >= hits[j].x0 - 2 && px <= hits[j].x1 + 2) { hit = hits[j]; break; }
    }
    if (hit) {
      seg.removeAttribute("hidden");
      seg.setAttribute("x", hit.x0 - 1);
      seg.setAttribute("y", at * height + (height - hit.h) / 2 - 1);
      seg.setAttribute("width", Math.max(5, hit.x1 - hit.x0 + 2));
      seg.setAttribute("height", hit.h + 2);
      seg.setAttribute("rx", 3);
    } else seg.setAttribute("hidden", "");
    showTip(event?.clientX ?? box.left + 40, event?.clientY ?? box.top + (at + 1) * height, lines(rows[at], hit));
  };
  const at = event => Math.floor((event.clientY - svg.getBoundingClientRect().top) / height);
  svg.addEventListener("pointermove", event => pick(at(event), event));
  svg.addEventListener("pointerleave", event => { if (event.pointerType === "mouse") pick(null); });
  svg.addEventListener("click", event => pick(at(event), event)); // a tap
  return pick;
}
// One list of rows over several drawings, for the arrow keys
function stepRows(host, pickers) {
  let now = -1;
  const all = pickers.flatMap(({ pick, count: rows }, which) => Array.from({ length: rows }, (_, at) => ({ pick, at, which })));
  host.addEventListener("keydown", event => {
    const step = { ArrowDown: 1, ArrowUp: -1 }[event.key];
    if (event.key === "Escape") { all[now]?.pick(null); now = -1; return; }
    if (!step || !all.length) return;
    all[now]?.pick(null);
    now = clamp(now < 0 ? (step > 0 ? 0 : all.length - 1) : now + step, 0, all.length - 1);
    all[now].pick(all[now].at);
    announce($("tip").innerText);
    event.preventDefault();
  });
  host.addEventListener("blur", () => { all[now]?.pick(null); now = -1; });
}
// `whole`: every row that could be drawn, of which a long list draws the first; the heading says how many of how many, and how many pairs the rows are
function groupHeading(group, whole) {
  const all = whole.filter(pair => pair.group === group.name), pairs = sum(all, "n"), drawn = group.rows.length, distinct = new Set(all.map(pair => pair.key)).size, copies = pairs - distinct; // opened copy rows still count as copies
  return h("h3", { class: "rgroup" },
    tipOn(h("span", { class: "t tipq", tabindex: "0" }, group.title), [group.title, group.one]),
    h("span", { class: "n" }, drawn < all.length ? `${number(drawn)} / ${number(all.length)}` : number(drawn)),
    copies > 0 ? tipOn(h("span", { class: "d tipq", tabindex: "0" }, `· ${plural(copies, "copy", "copies")}`), [`${plural(pairs, "pair")} · ${number(distinct)} distinct`, `${plural(copies, "identical copy", "identical copies")}`]) : null);
}

// The ×N badge of a row of identical copies: its width, from the number of characters
const badgeWidth = n => `×${n}`.length * 7.4 + 10;
// Its shape for rows `row` pixels apart: as high as the pitch allows (16 at most), and one pixel less than the pitch so that the badges of two neighbouring rows never touch (rows 9 px apart,
// as in a list of more than 90, get badges of 8); the text goes down with it below a pitch of 14 (7 to 12 px), and the badge with the text, never wider than the column that `copiesColumn` leaves for it
function badgeShape(row, n) {
  const high = Math.min(16, row - 1), font = Math.min(12, Math.max(7, high - 1));
  return { high, font, wide: badgeWidth(n) * font / 12, down: font * 0.34 }; // down: from the middle of the row to the baseline of the text
}
// The badges stand in a column of their own at the right of the rows, where no read and no marker reaches. `full`: the width of the rows. The picture (the reads, the markers, the ground) is as much
// narrower as the widest badge needs, plus 12 for the gap and the margin, and not narrower where no row stands for copies: {width of the picture, room of the column}
const copiesColumn = (pairs, full) => { const most = top(pairs.map(pair => pair.n ?? 1)), room = most > 1 ? Math.ceil(badgeWidth(most)) + 12 : 0; return { width: full - room, room }; };
// The main picture: human, the donor in it, human again, and one row for each distinct read pair. A row that stands for identical copies says how many (`onSpread`
// opens it). The weak pairs are one band at the bottom, which `band` describes: {count, open, href}.
function drawAcross(host, r, pairs, whole = pairs, { band = null, onSpread = null } = {}) {
  host.replaceChildren();
  const full = Math.max(280, Math.floor(host.clientWidth || 800)), { width: W } = copiesColumn(pairs, full);
  const fr = frameOf(r), layout = layoutOf(pairs, fr, W), { row, bar } = rowHeight(pairs.length);
  layout.tsd = tsdOf(fr, r); layout.terms = frameTerms(fr, r);
  const str = layout.placed.filter(e => !e.pair.weak), weak = layout.placed.filter(each => each.pair.weak).sort((a, b) => byStrength(a.pair, b.pair) || a.parts[0].x0 - b.parts[0].x0);
  const gps = groupedRows({ placed: str }), sW = whole.filter(p => !p.weak), pks = [];
  const gr = h("div", { class: "rgraph", tabindex: "0", role: "group", "aria-label": `The read pairs of ${r.sample} at this place, one row each: ${gps.map(g => `${g.rows.length} ${GROUPS[g.name].many}`).join(", ")}${band?.count ? `; ${plural(band.count, "weak pair")} ${band.open ? "below" : "not drawn"}` : ""}. Arrow keys go through them. The table view lists the same.` });
  backdrop(gr, layout, fr); gr.append(genomeHead(layout, fr, r));
  let hasMates = false, hasRest = false;
  const rOf = rows => {
    const svg = s("svg", { class: "rrows", width: full, height: rows.length * row, viewBox: `0 0 ${full} ${rows.length * row}`, "aria-hidden": "true" }), fl = arrows(svg, row, bar);
    rows.forEach((e, i) => {
      const y = i * row + row / 2, ln = s("g", { class: e.pair.weak ? "unsure" : "" });
      e.hits = [];
      if (e.parts.length > 1) {
        let end = e.parts[0].x1;
        for (let j = 1; j < e.parts.length; j++) { if (e.parts[j].x0 > end + 0.5) hasMates = true; end = Math.max(end, e.parts[j].x1); }
        ln.append(s("line", { x1: e.parts[0].x0, x2: top(e.parts.map(p => p.x1)), y1: y, y2: y, class: "mates" }));
      }
      for (const p of e.parts) {
        if (p.zone === "far" || p.through) continue;
        const [, , bf, af] = p.part, [l_, r_] = p.genome === "donor" && fr.way === "-" ? [af, bf] : [bf, af], sw = Math.max(2, bar / 3.4);
        if (l_ > 4) { const x0 = Math.max(0, p.x0 - l_ * layout.k); hasRest = true; ln.append(s("line", { x1: x0, x2: p.x0, y1: y, y2: y, class: "rest", "stroke-width": sw })); e.hits.push({ kind: "rest", x0, x1: p.x0, h: Math.max(6, sw + 2), bases: l_, pair: e.pair }); }
        if (r_ > 4) { const x1 = Math.min(W, p.x1 + r_ * layout.k); hasRest = true; ln.append(s("line", { x1: p.x1, x2: x1, y1: y, y2: y, class: "rest", "stroke-width": sw })); e.hits.push({ kind: "rest", x0: p.x1, x1, h: Math.max(6, sw + 2), bases: r_, pair: e.pair }); }
      }
      for (const p of e.parts) {
        const overlaps = e.parts.some(o => o !== p && p.x0 < o.x1 - 1 && o.x0 < p.x1 - 1);
        readBar(ln, { ...p, y, bar, fill: fl(p.right), hollow: p.zone === "far", bases: p.part[1] - p.part[0] + 1 });
        e.hits.push({ kind: "bar", x0: p.x0, x1: Math.max(p.x0 + 3, p.x1), h: bar, genome: p.genome, part: p.part, bases: p.part[1] - p.part[0] + 1, far: p.zone === "far", otherContig: p.otherContig, past: p.past, covers: p.covers, estimated: p.estimated, overlaps, pair: e.pair });
      }
      svg.append(ln);
      if (e.pair.n > 1) {
        const { wide: w, high: hi, font: fn, down: dn } = badgeShape(row, e.pair.n), ed = full - 4;
        const bg = s("g", { class: "copies", role: "button" }, s("title", null, `${plural(e.pair.n, "identical copy", "identical copies")}, probably PCR duplicates. Click to show each one.`),
          s("rect", { x: ed - w, y: y - hi / 2, width: w, height: hi, rx: hi / 2 }), s("text", { x: ed - w / 2, y: y + dn, "text-anchor": "middle", style: fn < 12 ? { fontSize: `${fn}px` } : undefined }, `×${e.pair.n}`));
        bg.addEventListener("click", ev => { ev.stopPropagation(); onSpread?.(e.pair.key); });
        svg.append(bg);
      }
    });
    return svg;
  };
  const rowTip = (e, hit) => (hit ? segmentLines(hit, hit.pair, r) : pairBrief(e.pair, r)), rowOpts = { width: full, hitsOf: e => e.hits };
  for (const g of gps) { const svg = rOf(g.rows); gr.append(groupHeading(g, sW), svg); pks.push({ pick: pickRows(host, svg, g.rows, row, rowTip, rowOpts), count: g.rows.length }); }
  if (band?.open && weak.length) {
    gr.append(h("h3", { class: "rgroup" }, tipOn(h("span", { class: "t tipq", tabindex: "0" }, "Weak reads"), "Fits other places, <35 bp match, or off-join"), h("span", { class: "n" }, weak.length < band.rows ? `${number(weak.length)} / ${number(band.rows)}` : number(weak.length))));
    const svg = rOf(weak); gr.append(svg); pks.push({ pick: pickRows(host, svg, weak, row, rowTip, rowOpts), count: weak.length });
  }
  appendLongReads(gr, r, W, full); stepRows(gr, pks); host.append(gr);
  layout.hasHuman = true; layout.hasDonor = true;
  layout.hasMates = hasMates; layout.hasRest = hasRest;
  layout.hasJoin = [fr.left, fr.right].some(e => e && e.state !== "near");
  layout.joinDonor = fr.joinDonor ?? r.donor;
  return { frame: fr, layout };
}
function appendLongReads(graph, reads, width, full) {
  const list = reads.longReads;
  if (!list?.length) return;
  const lrH = 22, lrSvg = s("svg", { class: "rrows lr-rows", width: full, height: list.length * lrH, viewBox: `0 0 ${full} ${list.length * lrH}`, role: "img", "aria-label": `${plural(list.length, "single-molecule long read")}` }), lrFill = arrows(lrSvg, lrH, 12);
  const fmtBp = bp => (bp >= 1000 ? `${fixed(bp / 1000, 1)} kb` : `${number(Math.round(bp))} bp`);
  const medIns = median(list.map(lr => Math.max(0, lr[3][1] - lr[3][0]))), medL = median(list.map(lr => Math.max(0, lr[2][1] - lr[2][0]))), medR = median(list.map(lr => Math.max(0, lr[4][1] - lr[4][0]))), nDx = list.filter(lr => lr[5]).length, inW = width - 12 - (nDx && full === width ? 20 : 0);
  list.forEach((lr, idx) => {
    const [name, rLen, hL, dSpan, hR, dx, bins = ""] = lr, y = idx * lrH + lrH / 2, len = Math.max(1, rLen || 1), px = q => 6 + (q / len) * inW;
    const g = s("g");
    readBar(g, { x0: px(hL[0]), x1: px(hL[1]), y, bar: 12, genome: "human", fill: lrFill(hL[2] !== "-") });
    readBar(g, { x0: px(dSpan[0]), x1: px(dSpan[1]), y, bar: 12, genome: "donor", fill: lrFill(dSpan[2] !== "-") });
    readBar(g, { x0: px(hR[0]), x1: px(hR[1]), y, bar: 12, genome: "human", fill: lrFill(hR[2] !== "-") });
    for (let bi = 0; bi < bins.length; bi++) {
      const ch = bins[bi];
      if (ch === ".") continue;
      const lv = Number(ch) / 9;
      g.append(s("circle", { cx: (6 + ((bi + 0.5) / bins.length) * inW).toFixed(1), cy: (y - 7).toFixed(1), r: 2.3, class: "lr-cpg", style: { fill: `color-mix(in srgb, var(--ok) ${Math.round(lv * 100)}%, var(--line-2))` } }));
    }
    if (dx) g.append(s("text", { x: full - 6, y: y + 4, "text-anchor": "end", class: "m-sm" }, "dx"));
    tipOn(g, [name, `${number(len)} bp · ins ${fmtBp(dSpan[1] - dSpan[0])} · flanks ${fmtBp(hL[1] - hL[0])} / ${fmtBp(hR[1] - hR[0])} · ${dx ? "ONT duplex (dx:i:1)" : "Q20+ single-molecule"}`, bins ? `5mC CpG bins: ${bins}` : "no CpG bins"]);
    lrSvg.append(g);
  });
  const sumTxt = `median ${fmtBp(medIns)} insert · flanks ${fmtBp(medL)} / ${fmtBp(medR)}${nDx ? ` · ${number(nDx)} duplex` : ""}`;
  graph.append(h("h3", { class: "rgroup" }, tipOn(h("span", { class: "t tipq", tabindex: "0" }, "Single-molecule long reads"), "Continuous host→donor→host spanning reads with mammalian 5mC CpG ticks"), h("span", { class: "n" }, `${number(list.length)} · ${sumTxt}`)), lrSvg);
}
// The ground that the rows lie on: a tint for each genome, and a line at each join
function backdrop(graph, { x, humanL, humanR, has, farL, farR, width }, frame) {
  const strip = (name, from, to) => { if (to > from) graph.append(h("i", { class: `ground ${name}`, style: { left: `${from}px`, width: `${to - from}px` } })); };
  strip(has.hl ? "human" : "blank", 0, humanL);
  strip("donor", x.left, x.right);
  strip(has.hr ? "human" : "blank", humanR, width);
  for (const [end, at] of [[frame.left, x.left], [frame.right, x.right]]) if (end && end.state !== "near") graph.append(h("i", { class: "joinline", style: { left: `${at}px` } }));
}
// The two genomes above the rows, with the bases where they meet
function genomeHead({ x, k, humanL: hL, humanR: hR, has, width: W, narrow: nr, farL, farR, zone, tsd: pT, terms: pM }, fr, r) {
  const tsd = pT ?? tsdOf(fr, r), tm = pM ?? frameTerms(fr, r), y = 24, bar = 12, low = 52, tight = fr.left && fr.right && x.right - x.left < 150;
  const wid = w => w.length * 6.6 + 2, ins = (a, an, w) => (an === "end" ? Math.max(a, wid(w)) : an === "start" ? Math.min(a, W - wid(w)) : a);
  const lbl = donorLabel(fr.joinDonor ?? r.donor), f0 = farL ? zone : 0, t0 = farR ? W - zone : W, ex = typeof expBp === "function" ? expBp(tsd?.expected) : "";
  const pTx = tsd ? (tsd.match === false && ex ? `${number(tsd.bp)} bp dup (exp ${ex})` : `TSD ${number(tsd.bp)} bp${tsd.seq && !nr ? ` (${tsd.seq})` : ""}${tsd.match ? " ✓" : ""}`) : "", pw = tsd ? pTx.length * 6.4 + 14 : 0;
  const oOf = e => (e ? (e.donor != null ? number(e.donor) : "unknown") : ""), lO = oOf(fr.left), rO = oOf(fr.right);
  const lEx = fr.left ? ins(x.donorL + 5, "start", lO) + wid(lO) : 0, rSx = fr.right ? ins(x.donorR - 5, "end", rO) - wid(rO) : W;
  const hasT = Boolean(tm.left || tm.right), tl = m => (m ? (m.atEnd ? `${m.lbl} ✓` : "internal") : ""), lTx = tl(tm.left), rTx = tl(tm.right), lw = lTx ? lTx.length * 6 + 12 : 0, rw = rTx ? rTx.length * 6 + 12 : 0;
  const inl = Boolean(tsd && !tight && !hasT && rSx - lEx >= pw + 10);
  const jl = [[fr.left, hL, x.donorL, 1], [fr.right, hR, x.donorR, -1]].filter(([e]) => e).map(([e, hm, dn, w]) => {
    const mine = `${e.state === "near" ? (nr ? "~" : "near ") : ""}${number(e.at)}`, oth = oOf(e);
    const ah = ins(hm - w * 5, w > 0 ? "end" : "start", mine), ad = ins(dn + w * 5, w > 0 ? "start" : "end", oth);
    return { hm, dn, w, mine, oth, meet: w > 0 ? ah + 3 > ad : ad + 3 > ah };
  });
  const two = Boolean((tight && fr.right) || jl.some(j => j.meet)), rY = two ? 70 : 57, stT = Boolean(tsd && hasT && lw + pw + rw + 24 > W);
  const H = Math.max(tsd && !inl ? (two ? 96 : 82) : two ? 72 : 66, hasT ? rY + (stT ? 41 : 21) : 0);
  const svg = s("svg", { class: "rhead", width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": headWords(fr, r) });
  const tx = (a, hy, w, an, c = "") => svg.append(s("text", { x: ins(a, an, w), y: hy, "text-anchor": an, class: c }, w));
  const hTip = () => chrHoverLines(r.chr), dTip = () => donorHoverLines(fr.joinDonor ?? r.donor);
  for (const [on, a, b] of [[has.hl, f0, hL], [has.hr, hR, t0]]) {
    const rc = s("rect", { x: a, y, width: Math.max(0, b - a), height: bar, class: on ? "genome human" : "genome none" });
    svg.append(on ? tipOn(rc, hTip) : rc);
    if (on && b - a > 60) tipOn(tx((a + b) / 2, 15, nr ? upper(HOST()) : `${upper(HOST())}, ${r.chr}`, "middle", "strong"), hTip);
    else if (!on) { tx((a + b) / 2, 15, nr ? "?" : upper(HOST()), "middle"); if (!nr) tx((a + b) / 2, 52, "end not found", "middle"); }
  }
  if (tsd) {
    const tw = Math.max(8, Math.min(26, tsd.bp * k)), wC = tsd.match === false ? " warn" : "";
    for (const [cx, cw] of [has.hl && hL > f0 ? [Math.max(f0, hL - tw), Math.min(tw, hL - f0)] : null, has.hr && t0 > hR ? [hR, Math.min(tw, t0 - hR)] : null].filter(Boolean))
      svg.append(tipOn(s("rect", { x: cx, y, width: cw, height: bar, rx: 1, class: `genome tsd${wC ? " tsd-warn" : ""}` }), () => tsdTip(tsd, r.chr)), s("path", { d: `M${cx + 1} 23v-3h${Math.max(2, cw - 2)}v3`, class: `tsd-arc${wC}` }));
  }
  for (const [on, a] of [[farL, zone / 2 - 3], [farR, W - zone / 2 + 3]]) if (on) tx(a, 35, nr ? "…" : "elsewhere", "middle");
  const st = (a, b, n = "") => { if (b > a) svg.append(tipOn(s("rect", { x: a, y, width: b - a, height: bar, class: `genome donor ${n}`.trim() }), dTip)); };
  if (fr.whole) st(x.donorL, x.donorR); else { if (fr.left) st(x.donorL, x.middle0); if (fr.right) st(x.middle1, x.donorR); st(x.middle0, x.middle1, "gap"); }
  const cW = Math.min(5, Math.max(3, (x.donorR - x.donorL) / 6));
  for (const [m, cx] of [[tm.left, x.donorL], [tm.right, x.donorR - cW]]) if (m && x.donorR > x.donorL) svg.append(tipOn(s("rect", { x: cx, y, width: cW, height: bar, rx: 1, class: `genome ${m.atEnd ? "term-ok" : "term-warn"}` }), () => termTip(m)));
  tipOn(tx((x.left + x.right) / 2, 15, short(lbl, nr ? 12 : 30), "middle", "strong"), dTip);
  const nt = (a, w, rm) => { for (let i = 100; i < rm; i += 100) svg.append(s("line", { x1: a + w * i * k, x2: a + w * i * k, y1: 32, y2: 36, class: "notch" })); };
  if (has.hl) nt(hL, -1, (hL - f0) / k); if (has.hr) nt(hR, 1, (t0 - hR) / k);
  if (fr.whole) nt(x.donorL, 1, fr.whole); else { if (fr.left) nt(x.donorL, 1, (x.middle0 - x.donorL) / k); if (fr.right) nt(x.donorR, -1, (x.donorR - x.middle1) / k); }
  for (const j of jl) { tx(j.hm - j.w * 5, low, j.mine, j.w > 0 ? "end" : "start", "num"); tx(j.dn + j.w * 5, (tight && j.w < 0) || j.meet ? 65 : low, j.oth, j.w > 0 ? "start" : "end", "num"); }
  const cx = tsd ? clamp((x.left + x.right) / 2, pw / 2 + 4, W - pw / 2 - 4) : (x.left + x.right) / 2;
  const pill = (c, px, py, w_, t_, tip) => svg.append(tipOn(s("g", { class: c, role: "note" }, s("rect", { x: Math.round(px), y: py, width: Math.round(w_), height: 16, rx: 8 }), s("text", { x: Math.round(px + w_ / 2), y: py + 11.5, "text-anchor": "middle" }, t_)), tip));
  if (tsd) pill(`tsd-pill${tsd.match === false ? " warn" : tsd.match == null ? " neut" : ""}`, cx - pw / 2, inl ? 41 : stT ? rY + 20 : rY, pw, pTx, () => tsdTip(tsd, r.chr));
  const tp = (m, px, w_, t_) => pill(`term-pill ${m.atEnd ? "ok" : "warn"}`, px, rY, w_, t_, () => termTip(m));
  if (tm.left && tm.right) {
    const oT = tsd && !stT, inA = x.donorR - x.donorL >= (oT ? lw + pw + rw + 28 : lw + rw + 14);
    const lx = inA ? x.donorL + 4 : clamp(Math.min(hL - lw - 4, oT ? cx - pw / 2 - lw - 6 : hL), 4, W - lw - 4);
    const rx = inA ? x.donorR - rw - 4 : clamp(Math.max(hR + 4, oT ? cx + pw / 2 + 6 : hR), 4, W - rw - 4);
    tp(tm.left, lx, lw, lTx); tp(tm.right, Math.min(W - rw - 4, Math.max(lx + lw + 4, rx)), rw, rTx);
  } else if (tm.left) tp(tm.left, clamp(x.donorL + 4, 4, W - lw - 4), lw, lTx);
  else if (tm.right) tp(tm.right, clamp(x.donorR - rw - 4, 4, W - rw - 4), rw, rTx);
  return svg;
}
function headWords(frame, reads) {
  const label = donorLabel(frame.joinDonor ?? reads.donor), tsd = tsdOf(frame, reads), side = (end, name) => (!end ? `the ${name} end was not found` : `at the ${name} end ${HOST()} base ${number(end.at)}${end.state === "near" ? ", about," : ""} meets ${end.donor != null ? `${label} base ${number(end.donor)}` : `${label} at a base that is not known`}`);
  return `${upper(HOST())} ${reads.chr}, ${label}, ${HOST()} again: ${side(frame.left, "left")}, ${side(frame.right, "right")}${tsd ? `, with a ${number(tsd.bp)} bp target site duplication${tsd.seq ? ` (${tsd.seq})` : ""}` : ""}.`;
}

// Read depth: the number of reads over each base from one position to another
function depthOf(parts, from, to) {
  const change = new Int32Array(Math.max(0, to - from) + 2);
  for (const [start, end] of parts) {
    if (end < from || start > to) continue;
    change[Math.max(start, from) - from]++;
    change[Math.min(end, to) - from + 1]--;
  }
  for (let base = 1; base < change.length; base++) change[base] += change[base - 1];
  return change.subarray(0, -1);
}
// One point for each pixel, at the deepest base under it
function depthPath(depths, x0, x1, y) {
  const columns = Math.max(1, Math.round(x1 - x0)), points = [];
  for (let column = 0; column < columns; column++) {
    const first = Math.floor(depths.length * column / columns), last = Math.max(first + 1, Math.floor(depths.length * (column + 1) / columns));
    points.push(`${x0 + column} ${y(top(depths.subarray(first, last)))}`);
  }
  return points.join("L");
}

// The matches on the donor in groups of those that lie together: [{from, to, n}]
function matchGroups(pairs, contig = null) {
  const all = pairs.flatMap(pair => pair.donor), parts = contig ? all.filter(part => !part[5] || part[5] === contig) : all, groups = [];
  for (const part of parts.sort((a, b) => a[0] - b[0])) { const last = groups.at(-1); if (last && part[0] - last.to <= 1500) { last.to = Math.max(last.to, part[1]); last.n++; } else groups.push({ from: part[0], to: part[1], n: 1 }); }
  return groups;
}
// The stretches of one genome that the reads lie on, each with room at its ends: the whole place on human, up to three groups of matches on the donor
function stretchesOf(reads, genome, pairs, contig = reads.donor) {
  if (genome === "human") return [{ from: Math.max(1, reads.start - PADDING), to: reads.stop + PADDING }];
  const end = contigOf(contig)?.length || Infinity, groups = matchGroups(pairs, contig).filter(group => group.from <= end), few = sum(groups, "n") * 0.03; // a stray match far away gets no room of its own; one past the end of this donor lies on another sequence
  return groups.sort((a, b) => b.n - a.n).slice(0, 3).filter((group, at) => !at || group.n > few).sort((a, b) => a.from - b.from).map(({ from, to, n }) => ({ from: Math.max(1, from - PADDING), to: Math.min(end, to + PADDING), n }));
}

// The same reads piled up on one genome, as a genome browser shows them: depth on top, a track for each kind of evidence, the genes below
function drawPile(host, r, pairs, genome, { genes = [], whole = pairs } = {}) {
  host.replaceChildren();
  const ev = whole.flatMap(i => i.members ?? [i]), W = Math.max(280, Math.floor(host.clientWidth || 800)), own = genome === "human", fr = frameOf(r), pD = fr.joinDonor ?? r.donor, st = stretchesOf(r, genome, ev, pD), { row, bar } = rowHeight(pairs.length);
  if (!st.length) {
    if (r.longReads?.length) { const g = h("div", { class: "rgraph pile" }); appendLongReads(g, r, W, W); host.append(g); return { hasHuman: true, hasDonor: true, hasJoin: false, hasMates: false, hasCutOther: false, hasRest: false, hasMate: false, tsd: null, joinDonor: pD }; }
    host.append(h("p", { class: "note" }, "No reads on this genome."));
    return { empty: true };
  }
  const k = (W - 18 * (st.length - 1)) / sum(st, e => e.to - e.from + 1);
  let at = 0;
  for (const e of st) { e.x0 = at; e.x1 = at + (e.to - e.from + 1) * k; e.x = b => e.x0 + (b - e.from) * k; at = e.x1 + 18; }
  const pOf = q => (own ? q.human : q.donor.filter(p => !p[5] || p[5] === pD)), col = own ? "human" : "donor", oth = own ? "donor" : "human", sD = donorShortLabel(pD, 26), ttl = own ? `${upper(HOST())}, ${r.chr}` : sD;
  const gr = h("div", { class: "rgraph pile", tabindex: "0", role: "group", "aria-label": `The same ${plural(pairs.length, "read pair")} on ${ttl} alone, with the read depth above them. Arrow keys go through them. The table view lists the same.` });
  const mks = [fr.left, fr.right].filter(e => e && e.state !== "near" && (own || e.donor != null)).map(e => {
    const b = own ? e.at : e.donor, on = st.find(s_ => b >= s_.from && b <= s_.to);
    return on && { b, px: on.x(b + (e.side === "left" ? 1 : 0)) };
  }).filter(Boolean).sort((a, c) => a.px - c.px);
  const nms = mks.map(({ b, px }, i) => { const w = `join ${number(b)}`, hf = w.length * 3.7 + 4; return { w, px, hf, x: clamp(px, hf, W - hf), y: i && px - mks[i - 1].px < 2 * hf ? 36 : 18 }; });
  const dp = st.map(e => depthOf(ev.flatMap(pOf), e.from, e.to)), dm = Math.max(1, ...dp.map(top)), fl = 76, hi = fl + (mks.length > 1 ? 44 : 26);
  const hd = s("svg", { class: "rhead", width: W, height: hi, viewBox: `0 0 ${W} ${hi}`, role: "img", "aria-label": `${ttl}: ${st.map(e => `bases ${number(e.from)} to ${number(e.to)}`).join("; ")}. Up to ${plural(dm, "read")} deep.` });
  st.forEach((e, i) => {
    const path = depthPath(dp[i], e.x0, e.x1, v => fl - v / dm * 44);
    hd.append(s("text", { x: e.x0, y: 14, class: "strong" }, i ? `${number(e.from)}–${number(e.to)}` : `${ttl}: ${number(e.from)}–${number(e.to)}`),
      s("path", { d: `M${e.x0} ${fl}L${path}L${e.x1} ${fl}Z`, class: `depth ${col}` }), s("path", { d: `M${path}`, class: `depthline ${col}` }), s("line", { class: "axis", x1: e.x0, x2: e.x1, y1: fl, y2: fl }));
    for (const tk of ticks(e.from, e.to, e.x1 - e.x0, 105)) {
      const px = e.x(tk + 0.5);
      if (px < e.x0 + 30 || px > e.x1 - 30 || nms.some(n => Math.abs(n.x - px) < n.hf + 34)) continue;
      hd.append(s("line", { class: "axis", x1: px, x2: px, y1: fl, y2: fl + 5 }), s("text", { x: px, y: fl + 18, "text-anchor": "middle", class: "num" }, number(tk)));
    }
    const dc = s("line", { class: "depth-cursor", x1: e.x0, x2: e.x0, y1: 24, y2: fl, hidden: "" }), dh = s("rect", { class: "depth-hit", x: e.x0, y: 24, width: Math.max(1, e.x1 - e.x0), height: fl - 24, fill: "transparent" });
    dh.addEventListener("pointermove", ev_ => {
      const bx = hd.getBoundingClientRect(), px = clamp((ev_.clientX - bx.left) * (W / Math.max(1, bx.width)), e.x0, e.x1), b = clamp(Math.round(e.from + (px - e.x0) / Math.max(1e-6, k)), e.from, e.to);
      dc.removeAttribute("hidden"); dc.setAttribute("x1", px); dc.setAttribute("x2", px);
      showTip(ev_.clientX, ev_.clientY, [`${own ? r.chr : donorShortLabel(pD, 24)}:${number(b)}`, `${plural(dp[i][b - e.from] ?? 0, "read")} deep`]);
    });
    dh.addEventListener("pointerleave", () => { dc.setAttribute("hidden", ""); hideTip(); });
    hd.append(dc, dh);
  });
  hd.append(s("text", { x: W, y: 14, "text-anchor": "end" }, `max ${number(dm)}×${r.kept < r.crossing ? ` (${number(ev.length)} kept)` : ""}`));
  const pT = own ? tsdOf(fr, r) : null;
  let drawnTsd = null, hasMates = false, hasCutOther = false, hasRest = false, hasMate = false;
  if (pT) {
    const on = st.find(e => pT.end >= e.from && pT.start <= e.to);
    if (on) {
      drawnTsd = pT;
      const x0 = on.x(pT.start), x1 = on.x(pT.end + 1), bw = Math.max(4, x1 - x0), cx = (x0 + x1) / 2;
      hd.append(tipOn(s("rect", { x: (cx - bw / 2).toFixed(1), y: 22, width: bw.toFixed(1), height: fl - 22, class: "tsd-band" }), () => tsdTip(pT, r.chr)),
        tipOn(s("text", { x: clamp(cx, 28, W - 28).toFixed(1), y: 26, "text-anchor": "middle", class: "tsd-lbl" }, `TSD ${number(pT.bp)} bp`), () => tsdTip(pT, r.chr)));
    }
  }
  for (const { w, px, hf, x, y } of nms) { gr.append(h("i", { class: "joinline", style: { left: `${px}px` } })); hd.append(s("rect", { x: x - hf, y: fl + y - 13, width: 2 * hf, height: 18, class: "plate" }), s("text", { x, y: fl + y, "text-anchor": "middle", class: "strong num" }, w)); }
  gr.append(hd);
  const pks = [];
  for (const [nm, gp] of Object.entries(GROUPS)) {
    const mn = pairs.filter(q => q.group === nm && pOf(q).length), ls = [];
    if (!mn.length) continue;
    for (const q of mn) for (const e of st) {
      const ps = pOf(q).filter(p => p[1] >= e.from && p[0] <= e.to);
      if (!ps.length) continue;
      const f0 = least(ps.map(p => e.x(p[0] - p[2]))), t0 = top(ps.map(p => e.x(p[1] + 1 + p[3])));
      let ln = ls.find(o => o.end + 12 < f0 || o.start > t0 + 12 || o.free?.(f0, t0));
      if (!ln) ls.push(ln = { start: Infinity, end: -Infinity, items: [], free: (a, b) => ln.items.every(i => i.to + 12 < a || i.from > b + 12) });
      ln.items.push({ pair: q, parts: ps, stretch: e, from: f0, to: t0 }); ln.start = Math.min(ln.start, f0); ln.end = Math.max(ln.end, t0);
    }
    const svg = s("svg", { class: "rrows", width: W, height: ls.length * row, viewBox: `0 0 ${W} ${ls.length * row}`, "aria-hidden": "true" }), fill = arrows(svg, row, bar);
    ls.forEach((ln, n) => {
      const y = n * row + row / 2;
      ln.hits = [];
      for (const { pair: q, parts: ps, stretch: e } of ln.items) {
        const g = s("g", { class: q.weak ? "unsure" : "" }), inS = px => clamp(px, e.x0, e.x1);
        if (ps.length > 1) {
          const sp = [...ps].sort((u, v) => u[0] - v[0]);
          let end = inS(e.x(sp[0][1] + 1));
          for (let j = 1; j < sp.length; j++) { if (inS(e.x(sp[j][0])) > end + 0.5) hasMates = true; end = Math.max(end, inS(e.x(sp[j][1] + 1))); }
          g.append(s("line", { x1: inS(least(ps.map(p => e.x(p[0])))), x2: inS(top(ps.map(p => e.x(p[1] + 1)))), y1: y, y2: y, class: "mates" }));
        }
        const ownLabel = own ? HOST() : sD, otherLabel = own ? sD : HOST();
        for (const p of ps) {
          const [a, b, bf, af, sd] = p, pt = q.cross ? (own ? q.donor : q.human).find(o => (own ? crossOf(p, o) : crossOf(o, p))) : null;
          const cB = pt && (own ? crossOf(p, pt).flank === "R" : crossDonorSide(pt, p) === "before"), cA = pt && !cB;
          if (bf > 4) { const x0 = inS(e.x(a - bf)), w = Math.max(0, inS(e.x(a)) - x0); if (w > 0) { if (cB) hasCutOther = true; else hasRest = true; g.append(s("rect", { x: x0, y: y - bar / 4, width: w, height: bar / 2, class: `cut ${cB ? oth : "rest"}` })); ln.hits.push({ kind: cB ? "cut-other" : "cut-rest", x0, x1: x0 + w, h: Math.max(6, bar / 2), bases: bf, ownLabel, otherLabel, pair: q }); } }
          if (af > 4) { const x0 = inS(e.x(b + 1)), w = Math.max(0, inS(e.x(b + 1 + af)) - x0); if (w > 0) { if (cA) hasCutOther = true; else hasRest = true; g.append(s("rect", { x: x0, y: y - bar / 4, width: w, height: bar / 2, class: `cut ${cA ? oth : "rest"}` })); ln.hits.push({ kind: cA ? "cut-other" : "cut-rest", x0, x1: x0 + w, h: Math.max(6, bar / 2), bases: af, ownLabel, otherLabel, pair: q }); } }
          const x0 = inS(e.x(a)), x1 = inS(e.x(b + 1));
          const overlaps = ps.some(o => o !== p && x0 < inS(e.x(o[1] + 1)) - 1 && inS(e.x(o[0])) < x1 - 1);
          readBar(g, { x0, x1, y, bar, genome: col, fill: fill(sd !== "-"), bases: b - a + 1 });
          ln.hits.push({ kind: "bar", x0, x1: Math.max(x0 + 3, x1), h: bar, genome: col, part: p, bases: b - a + 1, overlaps, pair: q });
          if (q.group === "hybrid" && p === mainOf(ps)) {
            const px = sd === "-" ? e.x(a - (bf > 4 ? bf : 0)) - 8 : e.x(b + 1 + (af > 4 ? af : 0)) + 8;
            if (px > e.x0 + 4 && px < e.x1 - 4) { hasMate = true; g.append(s("path", { d: `M${px} ${y - 4}l4 4l-4 4l-4 -4z`, class: `mark ${oth}` })); ln.hits.push({ kind: "mate", x0: px - 5, x1: px + 5, h: 10, ownLabel, otherLabel, pair: q }); }
          }
        }
        svg.append(g);
      }
    });
    gr.append(groupHeading({ ...gp, name: nm, rows: mn }, whole), svg);
    pks.push({ pick: pickRows(host, svg, ls, row, (ln, hit) => (hit ? segmentLines(hit, hit.pair, r) : ln.items.length === 1 ? pairBrief(ln.items[0].pair, r) : [plural(ln.items.length, "read pair"), "Hover a bar to inspect an individual read."]), { width: W, hitsOf: ln => ln.hits }), count: ls.length });
  }
  appendLongReads(gr, r, W, W); stepRows(gr, pks);
  const trk = genesUnder(st, genes, W, { own });
  if (trk) gr.append(h("h3", { class: "rgroup" }, h("span", { class: "t" }, own ? "Genes" : `Genes of ${sD}`)), trk);
  host.append(gr);
  const away = ev.flatMap(pOf).filter(p => !st.some(e => p[1] >= e.from && p[0] <= e.to)).length;
  if (away) host.append(h("p", { class: "note" }, `${plural(away, "match", "matches")} off-window on ${own ? r.chr : sD} `, tipQ("(in table)", "Switch to the Table tab to inspect matches outside the plotted window.")));
  return { hasHuman: own || Boolean(r.longReads?.length), hasDonor: !own || Boolean(r.longReads?.length), hasJoin: mks.length > 0, hasMates, hasCutOther, hasRest, hasMate, tsd: drawnTsd, joinDonor: pD };
}
// On which side of a donor match the read goes on into human, as the donor's own bases run
function crossDonorSide(human, donor) {
  const [h0] = alongRead(human), [d0] = alongRead(donor), humanFirst = h0 < d0;
  return humanFirst === (donor[4] !== "-") ? "before" : "after";
}
// Genes in the stretches shown: a line from start to end, a box for each exon
function genesUnder(stretches, genes, width, { own = true } = {}) {
  const lanes = [];
  for (const gene of genes) for (const each of stretches) for (const [gs, ge] of gene.pieces ?? [[gene.start, gene.end]]) {
    const from = Math.max(each.from, gs), to = Math.min(each.to, ge);
    if (to < from) continue;
    const x0 = each.x(from), x1 = each.x(to + 1), long = Math.max(x1 - x0, gene.name.length * 7 + 14);
    let lane = lanes.find(one => one.end + 8 < x0);
    if (!lane) lanes.push(lane = { items: [] });
    lane.items.push({ gene, each, x0, x1 });
    lane.end = x0 + long;
  }
  if (!lanes.length) return null;
  const row = 34, svg = s("svg", { class: "rrows", width, height: lanes.length * row, viewBox: `0 0 ${width} ${lanes.length * row}`, role: "img", "aria-label": `Genes here: ${unique(lanes.flatMap(lane => lane.items.map(item => item.gene.name))).join(", ")}.` });
  lanes.forEach((lane, n) => {
    for (const { gene, each, x0, x1 } of lane.items) {
      const y = n * row + 8;
      const target = own ? s("a", { class: "gene-link", href: geneHref(gene.name, { tier: "all" }) }) : s("g");
      if (own) target.append(s("rect", { x: x0, y: y - 7, width: Math.max(24, x1 - x0), height: 32, fill: "transparent" }));
      target.append(s("line", { x1: x0, x2: x1, y1: y, y2: y, class: "geneline" }));
      let boxes = 0;
      for (const [a, b] of gene.exons ?? gene.pieces ?? [[gene.start, gene.end]]) if (b >= each.from && a <= each.to) { boxes++; target.append(s("rect", { x: Math.max(each.x0, each.x(a)), y: y - 5, width: Math.max(2, Math.min(each.x1, each.x(b + 1)) - Math.max(each.x0, each.x(a))), height: 10, rx: 1.5, class: "exon" })); }
      target.append(s("text", { x: x0, y: y + 19, class: "strong" }, `${gene.name}${gene.strand === "-" ? " ←" : gene.strand === "+" ? " →" : ""}${gene.exons && !boxes ? " (intron)" : ""}`));
      if (own) tipOn(target, () => geneHoverLines(gene.name));
      svg.append(target);
    }
  });
  return svg;
}

// Every read pair as a row of text: what the pictures show, to read or to copy
function pairTable(reads, pairs) {
  const spans = (parts, chr) => parts.map(([start, end, , , strand, contig]) => {
    const who = chr ?? (contig ? (CONTIG.get(contig)?.label ?? contig) : "");
    return `${who ? `${who}:` : ""}${number(start)}–${number(end)} ${strand === "-" ? "reverse" : "forward"}`;
  }).join("; ");
  const hasContig = pairs.some(pair => pair.donor.some(part => part[5]));
  const reachPair = pair => {
    if (pair.cross && !pair.cross.unclear) return `${number(pair.cross.reach[0])} / ${number(pair.cross.reach[1])} bp`;
    if (pair.human.length && pair.donor.length) return `${number(longest(pair.human))} / ${number(longest(pair.donor))} bp`;
    return "–";
  };
  return sortableTable([
    { key: "name", label: "Read pair", render: pair => h("span", { class: "mono" }, pair.name), value: pair => pair.name },
    { key: "kind", label: "Kind", render: pair => upper(GROUPS[pair.group].many), value: pair => Object.keys(GROUPS).indexOf(pair.group) },
    { key: "human", label: `Matches ${HOST()} at`, wrap: true, render: pair => spans(pair.human, reads.chr), value: pair => pair.human[0]?.[0] ?? 0 },
    { key: "donor", label: hasContig ? "Matches donor at" : `Matches ${donorShortLabel(reads.best?.donor_chrom ?? reads.donor, 22)} at`, wrap: true, render: pair => spans(pair.donor), value: pair => pair.donor[0]?.[0] ?? 0 },
    { key: "reach", label: "Reach (H / D)", numeric: true, render: reachPair, value: pair => reachOf(pair) ?? 0 },
    { key: "copies", label: "Copies", render: pair => number(pair.n ?? 1), value: pair => pair.n ?? 1 },
    { key: "sure", label: "Unique", render: pair => (pair.sure ? "yes" : "no"), value: pair => (pair.sure ? 0 : 1) },
    { key: "weak", label: "Weak reason", wrap: true, render: pair => pair.weak || "", value: pair => pair.weak || "" },
  ], pairs, { id: "pairs", limit: 50, label: "The read pairs, one row each" });
}

// When the single reads are not kept: the joins and the counts, with one bar for all the reads of a kind. A chimeric bar is as long as the longest match on each side,
// which the results do keep; where the reads of hybrid pairs lie is not known, so theirs are hollow.
function drawSketch(host, r) {
  host.replaceChildren();
  const fr = frameOf(r), W = Math.max(280, Math.floor(host.clientWidth || 800)), rows = [], main = fr.right ?? fr.left;
  for (const end of [fr.left, fr.right].filter(e => e?.join)) {
    const { join: j } = end, hR = Boolean(j.reach), [hu, dn] = j.reach ?? [90, 0];
    rows.push(j.donor != null ? { end, human: [0, hu], donor: [0, dn], hR, title: GROUPS.chimeric.title, n: j.split ?? 0, words: "Longest match per side" }
      : { end, human: [0, hu], hR, title: "Clipped reads", n: j.fragments ?? 0, words: "Clipped at join" });
  }
  if (r.hybrid) rows.push({ end: main, human: [60, 180], donor: [60, 180], pair: true, title: GROUPS.hybrid.title, n: r.hybrid, words: "Positions not stored" });
  if (!rows.length) return null;
  const rc = (sd, g) => top(rows.filter(q => q.end.side === sd && q[g]).map(q => q[g][1])), hi = 34, bar = 15;
  const lo = layoutOf([], fr, W, { hl: rc("left", "human"), dl: rc("left", "donor"), dr: rc("right", "donor"), hr: rc("right", "human") }), k = lo.k;
  const gr = h("div", { class: "rgraph", role: "group", "aria-label": `${headWords(fr, r)} ${rows.map(q => `${q.title}: ${q.n} ${q.words}`).join(". ")}.` });
  lo.tsd = tsdOf(fr, r); lo.terms = frameTerms(fr, r); backdrop(gr, lo, fr); gr.append(genomeHead(lo, fr, r));
  for (const { end, human: hu, donor: dn, pair, hR, title, n, words } of rows) {
    const rt = end.side === "right", y = 17, svg = s("svg", { class: "rrows", width: W, height: hi, viewBox: `0 0 ${W} ${hi}`, "aria-hidden": "true" }), fl = arrows(svg, hi, bar);
    const [h0, h1] = rt ? [lo.humanR + hu[0] * k, lo.humanR + hu[1] * k] : [lo.humanL - hu[1] * k, lo.humanL - hu[0] * k];
    const [d0, d1] = !dn ? [] : rt ? [lo.x.donorR - dn[1] * k, lo.x.donorR - dn[0] * k] : [lo.x.donorL + dn[0] * k, lo.x.donorL + dn[1] * k];
    if (pair) svg.append(s("line", { x1: Math.min(h0, d0), x2: Math.max(h1, d1), y1: y, y2: y, class: "mates" }));
    if (!dn) svg.append(s("line", { x1: rt ? h0 - 60 * k : h1, x2: rt ? h0 : h1 + 60 * k, y1: y, y2: y, class: "rest", "stroke-width": 5 }));
    readBar(svg, { x0: h0, x1: h1, y, bar, genome: "human", fill: fl(!rt), hollow: pair, bases: pair || !hR ? 0 : hu[1] - hu[0] });
    if (dn) readBar(svg, { x0: d0, x1: d1, y, bar, genome: "donor", fill: fl(!rt), hollow: pair, bases: pair || !hR ? 0 : dn[1] - dn[0] });
    gr.append(h("h3", { class: "rgroup" }, tipOn(h("span", { class: "t tipq", tabindex: "0" }, title), [title, words]), h("span", { class: "n" }, number(n))), svg);
  }
  host.append(gr);
  return { hasHuman: true, hasDonor: rows.some(q => q.donor), hasMates: Boolean(r.hybrid), hasRest: rows.some(q => !q.donor), hasHollow: Boolean(r.hybrid), hasJoin: [fr.left, fr.right].some(e => e && e.state !== "near"), pale: lo.x.middle1 > lo.x.middle0 && !lo.whole, tsd: lo.tsd, terms: lo.terms, joinDonor: fr.joinDonor ?? r.donor };
}
