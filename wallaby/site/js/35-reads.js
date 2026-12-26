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
function planRows(items, { open = false, more = false, table = false } = {}) {
  const strong = items.filter(item => !item.weak), faint = items.filter(item => item.weak), rank = list => [...list].sort(byStrength), cap = list => (more || table ? list : list.slice(0, FIRST_ROWS));
  const ranked = table ? rank(items) : rank([...strong, ...(open ? faint : [])]);
  return { strong, faint, ranked, pairs: table ? ranked : [...cap(rank(strong)), ...(open ? cap(rank(faint)) : [])] };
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
  return { ...readsFrom(loci.length ? loci : transfer.v.lead ? [transfer.v.lead] : [], { best: transfer.v.point, donor: transfer.v.donor }), teFp: transfer.te_fingerprint ?? null };
}
function tsdOf(frame, reads) {
  if (frame?.left?.state !== "read" || frame?.right?.state !== "read") return null;
  const bp = frame.left.at - frame.right.at + 1;
  if (bp < 1 || bp > 30) return null;
  const fp = reads?.teFp;
  return { bp, start: frame.right.at, end: frame.left.at, seq: fp?.tsd_seq || "", match: fp?.tsd_match ?? null, expected: fp?.expected_tsd ?? null, family: fp?.family || "" };
}
function tsdTip(tsd, chr) {
  const exp = tsd.expected?.[1] ? `Expected for ${tsd.family || "family"}: ${tsd.expected[0] === tsd.expected[1] ? `${tsd.expected[0]} bp` : `${tsd.expected[0]}–${tsd.expected[1]} bp`}${tsd.match === true ? " ✓ matches" : tsd.match === false ? " (outside range)" : ""}` : "";
  return [`Target site duplication: ${number(tsd.bp)} bp${tsd.seq ? ` (${tsd.seq})` : ""}`, `${chr}:${number(tsd.start)}–${number(tsd.end)} · duplicated at both insertion ends`, ...(exp ? [exp] : [])];
}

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
function layoutOf(pairs, frame, width, least_ = {}) {
  const placed = pairs.map(pair => ({ pair, parts: placePair(pair, frame) })), all = placed.flatMap(each => each.parts), narrow = width < 560;
  const furthest = (genome, zone) => top(all.filter(each => each.genome === genome && each.zone === zone).map(each => each.span[1]));
  const roomy = (bases, on) => (on ? clamp(bases + 12, 110, REACH + 12) : 0);
  const has = { hl: Boolean(frame.left) || furthest("human", "left") > 0, hr: Boolean(frame.right) || furthest("human", "right") > 0 };
  const room = (genome, side, name, on) => roomy(Math.max(furthest(genome, side), least_[name] ?? 0), on);
  const bases = { hl: room("human", "left", "hl", has.hl), dl: frame.whole ? 0 : room("donor", "left", "dl", frame.left), dr: frame.whole ? 0 : room("donor", "right", "dr", frame.right), hr: room("human", "right", "hr", has.hr) };
  const farDonor = all.some(each => each.genome === "donor" && each.zone === "far"), farL = all.some(each => each.edge === "left"), farR = all.some(each => each.edge === "right");
  const farOther = all.some(each => each.genome === "donor" && each.zone === "far" && each.otherContig);
  const farPast = all.some(each => each.genome === "donor" && each.zone === "far" && each.past), farAway = all.some(each => each.genome === "donor" && each.zone === "far" && !each.past && !each.otherContig); // why the donor matches are not to scale: see overrun()
  const farGuess = all.some(each => each.genome === "donor" && each.zone === "far" && each.past && each.estimated); // and whether an end that one of them reaches past is an estimate
  const stub = narrow ? 34 : 92, gap = narrow ? 12 : 20, zone = narrow ? 34 : 72;
  const open = end => (end && end.state !== "read" ? gap : 0), before = end => (end?.state === "near" ? gap : 0);
  const middle = frame.whole ? 0 : frame.left && frame.right ? (farDonor ? zone : narrow ? 22 : 40) : farDonor ? zone : narrow ? 16 : 28;
  const spare = (has.hl ? 0 : stub) + (has.hr ? 0 : stub) + open(frame.left) + open(frame.right) + before(frame.left) + before(frame.right) + middle + (farL ? zone : 0) + (farR ? zone : 0);
  const k = Math.max(0.05, (width - spare) / Math.max(1, bases.hl + bases.dl + bases.dr + bases.hr + (frame.whole ?? 0)));
  // the borders, from left to right
  const x = { from: farL ? zone : 0 };
  x.left = x.from + (has.hl ? bases.hl * k : stub) + before(frame.left); // human ends, the donor begins
  x.donorL = x.left + open(frame.left);
  x.middle0 = x.donorL + bases.dl * k;
  x.middle1 = frame.whole ? x.donorL + frame.whole * k : x.middle0 + middle;
  x.donorR = frame.whole ? x.middle1 : x.middle1 + bases.dr * k;
  x.right = x.donorR + open(frame.right); // the donor ends, human goes on
  x.to = x.right + before(frame.right) + (has.hr ? bases.hr * k : stub);
  const humanL = x.left - before(frame.left), humanR = x.right + before(frame.right);
  const spot = each => {
    if (each.zone === "far") {
      if (each.genome === "human") return each.edge === "left" ? [4, zone - 10] : [width - zone + 10, width - 4];
      const mid = frame.whole ? (x.donorL + x.donorR) / 2 : !frame.left ? x.middle0 + (x.middle1 - x.middle0) / 2 : !frame.right ? x.middle0 + (x.middle1 - x.middle0) / 2 : (x.middle0 + x.middle1) / 2, half = Math.min(18, zone / 2 - 4);
      return [mid - half, mid + half];
    }
    const [near, far] = [Math.max(0, each.span[0]) * k, each.span[1] * k];
    if (each.genome === "human") return each.zone === "left" ? [humanL - far, humanL - near] : [humanR + near, humanR + far];
    return each.zone === "left" ? [x.donorL + near, x.donorL + far] : [x.donorR - far, x.donorR - near];
  };
  // each match as pixels, with the way it points: human is always drawn forward, the donor as it lies in the insertion
  for (const row of placed) {
    for (const each of row.parts) {
      [each.x0, each.x1] = spot(each);
      const forward = each.part[4] !== "-";
      each.right = each.genome === "human" || frame.way === "+" ? forward : !forward;
    }
    row.parts.sort((a, b) => a.x0 - b.x0);
    row.side = row.pair.cross ? row.pair.cross.flank : row.parts.some(each => each.genome === "human" && each.zone === "right") ? "R" : "L";
  }
  return { placed, k, x, humanL, humanR, has, stub, zone, farDonor, farOther, farPast, farAway, farGuess, farL, farR, width, narrow, whole: Boolean(frame.whole) };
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

// Rows that answer the pointer and the arrow keys: each says what it is
function pickRows(host, svg, rows, height, lines) {
  const mark = svg.insertBefore(s("rect", { x: 0, width: "100%", height, class: "rowmark", hidden: "" }), svg.firstChild);
  const pick = (at, event) => {
    if (at == null || at < 0 || at >= rows.length) { mark.setAttribute("hidden", ""); hideTip(); return; }
    mark.removeAttribute("hidden");
    mark.setAttribute("y", at * height);
    const box = svg.getBoundingClientRect();
    showTip(event?.clientX ?? box.left + 40, event?.clientY ?? box.top + (at + 1) * height, lines(rows[at]));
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
function groupHeading(group, reads, whole) {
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
function drawAcross(host, reads, pairs, whole = pairs, { band = null, onSpread = null } = {}) {
  host.replaceChildren();
  const full = Math.max(280, Math.floor(host.clientWidth || 800)), { width } = copiesColumn(pairs, full); // `width`: the picture's; the rows' drawings are `full` wide, with the badges in the column right of it
  const frame = frameOf(reads), layout = layoutOf(pairs, frame, width), { row, bar } = rowHeight(pairs.length);
  layout.tsd = tsdOf(frame, reads);
  const strong = layout.placed.filter(each => !each.pair.weak), weak = layout.placed.filter(each => each.pair.weak).sort((a, b) => byStrength(a.pair, b.pair) || a.parts[0].x0 - b.parts[0].x0);
  const groups = groupedRows({ placed: strong }), strongWhole = whole.filter(pair => !pair.weak);
  const graph = h("div", { class: "rgraph", tabindex: "0", role: "group", "aria-label": `The read pairs of ${reads.sample} at this place, one row each: ${groups.map(group => `${group.rows.length} ${GROUPS[group.name].many}`).join(", ")}${band?.count ? `; ${plural(band.count, "weak pair")} ${band.open ? "below" : "not drawn"}` : ""}. Arrow keys go through them. The table view lists the same.` });
  backdrop(graph, layout, frame);
  graph.append(genomeHead(layout, frame, reads));
  const pickers = [];
  const rowsOf = rows => {
    const svg = s("svg", { class: "rrows", width: full, height: rows.length * row, viewBox: `0 0 ${full} ${rows.length * row}`, "aria-hidden": "true" }), fill = arrows(svg, row, bar);
    rows.forEach((each, at) => {
      const y = at * row + row / 2, line = s("g", { class: each.pair.weak ? "unsure" : "" }), shown = each.parts.filter(part => part.zone !== "far");
      line.append(s("line", { x1: each.parts[0].x0, x2: top(each.parts.map(part => part.x1)), y1: y, y2: y, class: "mates" }));
      for (const part of shown) { // the rest of the read, where it did not match this genome: behind the matches, so that it shows only where nothing else explains it
        if (part.through) continue;
        const [, , before, after] = part.part, flipped = part.genome === "donor" && frame.way === "-", [l, r] = flipped ? [after, before] : [before, after];
        if (l > 4) line.append(s("line", { x1: Math.max(0, part.x0 - l * layout.k), x2: part.x0, y1: y, y2: y, class: "rest", "stroke-width": Math.max(2, bar / 3.4) }));
        if (r > 4) line.append(s("line", { x1: part.x1, x2: Math.min(width, part.x1 + r * layout.k), y1: y, y2: y, class: "rest", "stroke-width": Math.max(2, bar / 3.4) }));
      }
      for (const part of each.parts) readBar(line, { ...part, y, bar, fill: fill(part.right), hollow: part.zone === "far", bases: part.part[1] - part.part[0] + 1 });
      svg.append(line);
      if (each.pair.n > 1) { // identical copies: one row and the number of them, which opens them one by one. The badge stands right of the picture (see `full`), not on the row's reads
        const words = `×${each.pair.n}`, { wide, high, font, down } = badgeShape(row, each.pair.n), edge = full - 4, badge = s("g", { class: "copies", role: "button" }, s("title", null, `${plural(each.pair.n, "identical copy", "identical copies")}, probably PCR duplicates. Click to show each one.`),
          s("rect", { x: edge - wide, y: y - high / 2, width: wide, height: high, rx: high / 2 }), s("text", { x: edge - wide / 2, y: y + down, "text-anchor": "middle", style: font < 12 ? { fontSize: `${font}px` } : undefined }, words));
        badge.addEventListener("click", event => { event.stopPropagation(); onSpread?.(each.pair.key); });
        svg.append(badge);
      }
    });
    return svg;
  };
  for (const group of groups) {
    const svg = rowsOf(group.rows);
    graph.append(groupHeading(group, reads, strongWhole), svg);
    pickers.push({ pick: pickRows(host, svg, group.rows, row, each => pairLines(each.pair, reads)), count: group.rows.length });
  }
  if (band?.count) {
    graph.append(h("h3", { class: "rgroup weakband" }, h("a", { class: "t", href: band.href, "aria-expanded": String(band.open), "data-key": "weak-band" }, `${plural(band.count, "weak read")} – ${band.open ? "hide" : "show"}`),
      band.open && weak.length < band.rows ? h("span", { class: "n" }, `${number(weak.length)} / ${number(band.rows)}`) : null,
      tipQ("?", "Fits other places, <35 bp match, or off-join")));
    if (band.open && weak.length) {
      const svg = rowsOf(weak);
      graph.append(svg);
      pickers.push({ pick: pickRows(host, svg, weak, row, each => pairLines(each.pair, reads)), count: weak.length });
    }
  }
  if (reads.longReads?.length) {
    const lrH = 22, lrSvg = s("svg", { class: "rrows lr-rows", width: full, height: reads.longReads.length * lrH, viewBox: `0 0 ${full} ${reads.longReads.length * lrH}`, role: "img", "aria-label": `${plural(reads.longReads.length, "single-molecule long read")}` }), lrFill = arrows(lrSvg, lrH, 12);
    reads.longReads.forEach((lr, idx) => {
      const [name, rLen, hL, dSpan, hR, dx, bins = ""] = lr, y = idx * lrH + lrH / 2, len = Math.max(1, rLen || 1), px = q => 6 + (q / len) * (width - 12);
      const g = s("g");
      readBar(g, { x0: px(hL[0]), x1: px(hL[1]), y, bar: 12, genome: "human", fill: lrFill(hL[2] !== "-") });
      readBar(g, { x0: px(dSpan[0]), x1: px(dSpan[1]), y, bar: 12, genome: "donor", fill: lrFill(dSpan[2] !== "-") });
      readBar(g, { x0: px(hR[0]), x1: px(hR[1]), y, bar: 12, genome: "human", fill: lrFill(hR[2] !== "-") });
      for (let bi = 0; bi < bins.length; bi++) {
        const ch = bins[bi];
        if (ch === ".") continue;
        const lv = Number(ch) / 9;
        g.append(s("circle", { cx: (6 + ((bi + 0.5) / bins.length) * (width - 12)).toFixed(1), cy: (y - 7).toFixed(1), r: 2.3, class: "lr-cpg", style: { fill: `color-mix(in srgb, var(--ok) ${Math.round(lv * 100)}%, var(--line-2))` } }));
      }
      if (dx) g.append(s("text", { x: full - 6, y: y + 4, "text-anchor": "end", class: "m-sm" }, "dx"));
      tipOn(g, [name, `${number(len)} bp · ${dx ? "ONT duplex (dx:i:1)" : "Q20+ single-molecule"}`, bins ? `5mC CpG bins: ${bins}` : "no CpG bins"]);
      lrSvg.append(g);
    });
    graph.append(h("h3", { class: "rgroup" }, tipOn(h("span", { class: "t tipq", tabindex: "0" }, "Single-molecule long reads"), "Continuous host→donor→host spanning reads with mammalian 5mC CpG ticks"), h("span", { class: "n" }, number(reads.longReads.length))), lrSvg);
  }
  stepRows(graph, pickers);
  host.append(graph);
  return { frame, layout };
}
// The ground that the rows lie on: a tint for each genome, and a line at each join
function backdrop(graph, { x, humanL, humanR, has, farL, farR, width }, frame) {
  const strip = (name, from, to) => { if (to > from) graph.append(h("i", { class: `ground ${name}`, style: { left: `${from}px`, width: `${to - from}px` } })); };
  strip(has.hl ? "human" : "blank", farL ? 0 : 0, humanL);
  strip("donor", x.left, x.right);
  strip(has.hr ? "human" : "blank", humanR, width);
  for (const [end, at] of [[frame.left, x.left], [frame.right, x.right]]) if (end && end.state !== "near") graph.append(h("i", { class: "joinline", style: { left: `${at}px` } }));
}
// The two genomes above the rows, with the bases where they meet
function genomeHead({ x, k, humanL, humanR, has, width, narrow, farL, farR, zone, farDonor, tsd: preTsd }, frame, reads) {
  const tsd = preTsd ?? tsdOf(frame, reads);
  const y = 24, bar = 12, low = y + bar + 16, tight = frame.left && frame.right && x.right - x.left < 150;
  const wide = words => words.length * 6.6 + 2, inside = (at, anchor, words) => (anchor === "end" ? Math.max(at, wide(words)) : anchor === "start" ? Math.min(at, width - wide(words)) : at);
  const label = donorLabel(frame.joinDonor ?? reads.donor), from = farL ? zone : 0, to = farR ? width - zone : width;
  const pillText = tsd ? `TSD ${number(tsd.bp)} bp${tsd.seq && !narrow ? ` (${tsd.seq})` : ""}${tsd.match === true ? " ✓" : ""}` : "", pw = tsd ? pillText.length * 6.4 + 14 : 0;
  const leftOther = frame.left ? (frame.left.donor != null ? number(frame.left.donor) : "unknown") : "", rightOther = frame.right ? (frame.right.donor != null ? number(frame.right.donor) : "unknown") : "";
  const leftEndX = frame.left ? inside(x.donorL + 5, "start", leftOther) + wide(leftOther) : 0, rightStartX = frame.right ? inside(x.donorR - 5, "end", rightOther) - wide(rightOther) : width;
  const pillInline = Boolean(tsd && !tight && rightStartX - leftEndX >= pw + 10);
  const high = tsd && !pillInline ? 82 : 66, svg = s("svg", { class: "rhead", width, height: high, viewBox: `0 0 ${width} ${high}`, role: "img", "aria-label": headWords(frame, reads) });
  const text = (at, high_, words, anchor, name = "") => svg.append(s("text", { x: inside(at, anchor, words), y: high_, "text-anchor": anchor, class: name }, words));
  // human on the left and on the right; hollow where no end was found
  const hTipFn = () => chrHoverLines(reads.chr), dTipFn = () => donorHoverLines(frame.joinDonor ?? reads.donor);
  for (const [on, a, b] of [[has.hl, from, humanL], [has.hr, humanR, to]]) {
    const r = s("rect", { x: a, y, width: Math.max(0, b - a), height: bar, class: on ? "genome human" : "genome none" });
    svg.append(on ? tipOn(r, hTipFn) : r);
    if (on && b - a > 60) { const t = text((a + b) / 2, 15, narrow ? upper(HOST()) : `${upper(HOST())}, ${reads.chr}`, "middle", "strong"); tipOn(t, hTipFn); }
    else if (!on) { text((a + b) / 2, 15, narrow ? "?" : upper(HOST()), "middle"); if (!narrow) text((a + b) / 2, y + bar + 16, "end not found", "middle"); }
  }
  if (tsd) {
    const tw = Math.max(8, Math.min(26, tsd.bp * k));
    const cap = (cx, cw) => tipOn(s("rect", { x: cx, y, width: cw, height: bar, rx: 1, class: "genome tsd" }), () => tsdTip(tsd, reads.chr));
    if (has.hl && humanL > from) svg.append(cap(Math.max(from, humanL - tw), Math.min(tw, humanL - from)));
    if (has.hr && to > humanR) svg.append(cap(humanR, Math.min(tw, to - humanR)));
  }
  for (const [on, at] of [[farL, zone / 2 - 3], [farR, width - zone / 2 + 3]]) if (on) text(at, y + bar - 1, narrow ? "…" : "elsewhere", "middle");
  const stretch = (a, b, name = "") => { if (b > a) svg.append(tipOn(s("rect", { x: a, y, width: b - a, height: bar, class: `genome donor ${name}`.trim() }), dTipFn)); };
  if (frame.whole) stretch(x.donorL, x.donorR);
  else {
    if (frame.left) stretch(x.donorL, x.middle0);
    if (frame.right) stretch(x.middle1, x.donorR);
    stretch(x.middle0, x.middle1, "gap");
  }
  tipOn(text((x.left + x.right) / 2, 15, short(label, narrow ? 12 : 30), "middle", "strong"), dTipFn);
  // a notch every 100 bases, counted from the join
  const notch = (start, way, room) => { for (let at = 100; at < room; at += 100) svg.append(s("line", { x1: start + way * at * k, x2: start + way * at * k, y1: y + bar - 4, y2: y + bar, class: "notch" })); };
  if (has.hl) notch(humanL, -1, (humanL - from) / k);
  if (has.hr) notch(humanR, 1, (to - humanR) / k);
  if (frame.whole) notch(x.donorL, 1, frame.whole); else { if (frame.left) notch(x.donorL, 1, (x.middle0 - x.donorL) / k); if (frame.right) notch(x.donorR, -1, (x.donorR - x.middle1) / k); }
  // the join in numbers: the last human base and the first donor base, or the other way round
  for (const [end, human, donor, way] of [[frame.left, humanL, x.donorL, 1], [frame.right, humanR, x.donorR, -1]]) {
    if (!end) continue;
    const mine = `${end.state === "near" ? (narrow ? "~" : "near ") : ""}${number(end.at)}`, other = end.donor != null ? number(end.donor) : "unknown";
    const atHuman = inside(human - way * 5, way > 0 ? "end" : "start", mine), atDonor = inside(donor + way * 5, way > 0 ? "start" : "end", other), meet = way > 0 ? atHuman + 3 > atDonor : atDonor + 3 > atHuman; // the two would run into each other: the second goes on a line below
    text(human - way * 5, low, mine, way > 0 ? "end" : "start", "num");
    text(donor + way * 5, (tight && way < 0) || meet ? low + 13 : low, other, way > 0 ? "start" : "end", "num");
  }
  if (tsd) {
    const cx = clamp((x.left + x.right) / 2, pw / 2 + 4, width - pw / 2 - 4), py = pillInline ? low - 11 : low + 5;
    svg.append(tipOn(s("g", { class: "tsd-pill", role: "note" },
      s("rect", { x: (cx - pw / 2).toFixed(1), y: py, width: pw.toFixed(1), height: 16, rx: 8 }),
      s("text", { x: cx.toFixed(1), y: py + 11.5, "text-anchor": "middle" }, pillText)), () => tsdTip(tsd, reads.chr)));
  }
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
function drawPile(host, reads, pairs, genome, { genes = [], whole = pairs } = {}) {
  host.replaceChildren();
  const everyone = whole.flatMap(item => item.members ?? [item]); // the depth counts every pair, the copies of a row too
  const width = Math.max(280, Math.floor(host.clientWidth || 800)), own = genome === "human", frame = frameOf(reads), pileDonor = frame.joinDonor ?? reads.donor, stretches = stretchesOf(reads, genome, everyone, pileDonor), { row, bar } = rowHeight(pairs.length);
  if (!stretches.length) { host.append(h("p", { class: "note" }, "No reads on this genome.")); return; }
  const gap = 18, bases = sum(stretches, each => each.to - each.from + 1), k = (width - gap * (stretches.length - 1)) / bases;
  let at = 0;
  for (const each of stretches) { each.x0 = at; each.x1 = at + (each.to - each.from + 1) * k; each.x = base => each.x0 + (base - each.from) * k; at = each.x1 + gap; }
  const partsOf = pair => (own ? pair.human : pair.donor.filter(part => !part[5] || part[5] === pileDonor)), color = own ? "human" : "donor", other = own ? "donor" : "human", shortDonor = donorShortLabel(pileDonor, 26), title = own ? `${upper(HOST())}, ${reads.chr}` : shortDonor;
  const graph = h("div", { class: "rgraph pile", tabindex: "0", role: "group", "aria-label": `The same ${plural(pairs.length, "read pair")} on ${title} alone, with the read depth above them. Arrow keys go through them. The table view lists the same.` });

  // the ruler and the depth
  const marks = [frame.left, frame.right].filter(end => end && end.state !== "near" && (own || end.donor != null)).map(end => {
    const base = own ? end.at : end.donor, on = stretches.find(each => base >= each.from && base <= each.to);
    return on && { base, px: on.x(base + (end.side === "left" ? 1 : 0)) };
  }).filter(Boolean).sort((a, b) => a.px - b.px);
  const names = marks.map(({ base, px }, at) => { const words = `join ${number(base)}`, half = words.length * 3.7 + 4; return { words, px, half, x: clamp(px, half, width - half), y: at && px - marks[at - 1].px < 2 * half ? 36 : 18 }; }); // two joins close together stand on two lines
  const deep = stretches.map(each => depthOf(everyone.flatMap(partsOf), each.from, each.to)), // of every pair, also when only the first of a long list are drawn below
     deepest = Math.max(1, ...deep.map(each => top(each))), floor = 76, high = floor + (marks.length > 1 ? 44 : 26), head = s("svg", { class: "rhead", width, height: high, viewBox: `0 0 ${width} ${high}`, role: "img",
    "aria-label": `${title}: ${stretches.map(each => `bases ${number(each.from)} to ${number(each.to)}`).join("; ")}. Up to ${plural(deepest, "read")} deep.` });
  stretches.forEach((each, which) => {
    const y = reads_ => floor - reads_ / deepest * 44, path = depthPath(deep[which], each.x0, each.x1, y);
    head.append(s("text", { x: each.x0, y: 14, class: "strong" }, which ? `${number(each.from)}–${number(each.to)}` : `${title}: ${number(each.from)}–${number(each.to)}`));
    head.append(s("path", { d: `M${each.x0} ${floor}L${path}L${each.x1} ${floor}Z`, class: `depth ${color}` }), s("path", { d: `M${path}`, class: `depthline ${color}` }), s("line", { class: "axis", x1: each.x0, x2: each.x1, y1: floor, y2: floor }));
    for (const tick of ticks(each.from, each.to, each.x1 - each.x0, 105)) {
      const px = each.x(tick + 0.5);
      if (px < each.x0 + 30 || px > each.x1 - 30 || names.some(name => Math.abs(name.x - px) < name.half + 34)) continue; // the join is named there
      head.append(s("line", { class: "axis", x1: px, x2: px, y1: floor, y2: floor + 5 }), s("text", { x: px, y: floor + 18, "text-anchor": "middle", class: "num" }, number(tick)));
    }
    const dCursor = s("line", { class: "depth-cursor", x1: each.x0, x2: each.x0, y1: 24, y2: floor, hidden: "" });
    const dHit = s("rect", { class: "depth-hit", x: each.x0, y: 24, width: Math.max(1, each.x1 - each.x0), height: floor - 24, fill: "transparent" });
    dHit.addEventListener("pointermove", event => {
      const box = head.getBoundingClientRect();
      const px = clamp((event.clientX - box.left) * (width / Math.max(1, box.width)), each.x0, each.x1);
      const b = clamp(Math.round(each.from + (px - each.x0) / Math.max(1e-6, k)), each.from, each.to);
      dCursor.removeAttribute("hidden");
      dCursor.setAttribute("x1", px);
      dCursor.setAttribute("x2", px);
      showTip(event.clientX, event.clientY, [`${own ? reads.chr : donorShortLabel(pileDonor, 24)}:${number(b)}`, `${plural(deep[which][b - each.from] ?? 0, "read")} deep`]);
    });
    dHit.addEventListener("pointerleave", () => { dCursor.setAttribute("hidden", ""); hideTip(); });
    head.append(dCursor, dHit);
  });
  head.append(s("text", { x: width, y: 14, "text-anchor": "end" }, `max ${number(deepest)}×${reads.kept < reads.crossing ? ` (${number(everyone.length)} kept)` : ""}`));
  const pileTsd = own ? tsdOf(frame, reads) : null;
  if (pileTsd) {
    const on = stretches.find(each => pileTsd.end >= each.from && pileTsd.start <= each.to);
    if (on) {
      const tx0 = on.x(pileTsd.start), tx1 = on.x(pileTsd.end + 1), bw = Math.max(4, tx1 - tx0), cx = (tx0 + tx1) / 2;
      head.append(tipOn(s("rect", { x: (cx - bw / 2).toFixed(1), y: 22, width: bw.toFixed(1), height: floor - 22, class: "tsd-band" }), () => tsdTip(pileTsd, reads.chr)));
      head.append(tipOn(s("text", { x: clamp(cx, 28, width - 28).toFixed(1), y: 14, "text-anchor": "middle", class: "tsd-lbl" }, `TSD ${number(pileTsd.bp)} bp`), () => tsdTip(pileTsd, reads.chr)));
    }
  }
  for (const { words, px, half, x, y } of names) {
    graph.append(h("i", { class: "joinline", style: { left: `${px}px` } }));
    head.append(s("rect", { x: x - half, y: floor + y - 13, width: 2 * half, height: 18, class: "plate" }), s("text", { x, y: floor + y, "text-anchor": "middle", class: "strong num" }, words));
  }
  graph.append(head);

  // a track for each kind, its pairs packed into as few lines as they need
  const pickers = [];
  for (const [name, group] of Object.entries(GROUPS)) {
    const mine = pairs.filter(pair => pair.group === name && partsOf(pair).length), lines = [];
    if (!mine.length) continue;
    for (const pair of mine) for (const each of stretches) {
      const parts = partsOf(pair).filter(part => part[1] >= each.from && part[0] <= each.to);
      if (!parts.length) continue;
      const from = least(parts.map(part => each.x(part[0] - part[2]))), to = top(parts.map(part => each.x(part[1] + 1 + part[3])));
      let line = lines.find(one => one.end + 12 < from || one.start > to + 12 || one.free?.(from, to));
      if (!line) lines.push(line = { start: Infinity, end: -Infinity, items: [], free: (a, b) => line.items.every(item => item.to + 12 < a || item.from > b + 12) });
      line.items.push({ pair, parts, stretch: each, from, to });
      line.start = Math.min(line.start, from);
      line.end = Math.max(line.end, to);
    }
    const svg = s("svg", { class: "rrows", width, height: lines.length * row, viewBox: `0 0 ${width} ${lines.length * row}`, "aria-hidden": "true" }), fill = arrows(svg, row, bar);
    lines.forEach((line, n) => {
      const y = n * row + row / 2;
      for (const { pair, parts, stretch } of line.items) {
        const g = s("g", { class: pair.weak ? "unsure" : "" }), inside = px => clamp(px, stretch.x0, stretch.x1);
        if (parts.length > 1) g.append(s("line", { x1: inside(least(parts.map(part => stretch.x(part[0])))), x2: inside(top(parts.map(part => stretch.x(part[1] + 1)))), y1: y, y2: y, class: "mates" }));
        for (const part of parts) {
          const [start, end, before, after, strand] = part, partner = pair.cross ? (own ? pair.donor : pair.human).find(each => (own ? crossOf(part, each) : crossOf(each, part))) : null;
          const cutBefore = partner && (own ? crossOf(part, partner).flank === "R" : crossDonorSide(partner, part) === "before"), cutAfter = partner && !cutBefore;
          // the end of the read that ran on: in the colour of the other genome where it matched that one, grey where it matched neither
          if (before > 4) g.append(s("rect", { x: inside(stretch.x(start - before)), y: y - bar / 4, width: Math.max(0, inside(stretch.x(start)) - inside(stretch.x(start - before))), height: bar / 2, class: `cut ${cutBefore ? other : "rest"}` }));
          if (after > 4) g.append(s("rect", { x: inside(stretch.x(end + 1)), y: y - bar / 4, width: Math.max(0, inside(stretch.x(end + 1 + after)) - inside(stretch.x(end + 1))), height: bar / 2, class: `cut ${cutAfter ? other : "rest"}` }));
          readBar(g, { x0: inside(stretch.x(start)), x1: inside(stretch.x(end + 1)), y, bar, genome: color, fill: fill(strand !== "-"), bases: end - start + 1 });
          if (pair.group === "hybrid" && part === mainOf(parts)) { // its mate lies on the other genome, in the direction that this read points
            const px = strand === "-" ? stretch.x(start - (before > 4 ? before : 0)) - 8 : stretch.x(end + 1 + (after > 4 ? after : 0)) + 8;
            if (px > stretch.x0 + 4 && px < stretch.x1 - 4) g.append(s("path", { d: `M${px} ${y - 4}l4 4l-4 4l-4 -4z`, class: `mark ${other}` }));
          }
        }
        svg.append(g);
      }
    });
    graph.append(groupHeading({ ...group, name, rows: mine }, reads, whole), svg);
    pickers.push({ pick: pickRows(host, svg, lines, row, line => line.items.length === 1 ? pairLines(line.items[0].pair, reads) : [plural(line.items.length, "read pair"), ...line.items.slice(0, 4).map(item => `${item.pair.name}: ${number(item.parts[0][0])}–${number(item.parts.at(-1)[1])}`)]), count: lines.length });
  }
  if (reads.longReads?.length) {
    const lrH = 22, lrSvg = s("svg", { class: "rrows lr-rows", width: full, height: reads.longReads.length * lrH, viewBox: `0 0 ${full} ${reads.longReads.length * lrH}`, role: "img", "aria-label": `${plural(reads.longReads.length, "single-molecule long read")}` }), lrFill = arrows(lrSvg, lrH, 12);
    reads.longReads.forEach((lr, idx) => {
      const [name, rLen, hL, dSpan, hR, dx, bins = ""] = lr, y = idx * lrH + lrH / 2, len = Math.max(1, rLen || 1), px = q => 6 + (q / len) * (width - 12);
      const g = s("g");
      readBar(g, { x0: px(hL[0]), x1: px(hL[1]), y, bar: 12, genome: "human", fill: lrFill(hL[2] !== "-") });
      readBar(g, { x0: px(dSpan[0]), x1: px(dSpan[1]), y, bar: 12, genome: "donor", fill: lrFill(dSpan[2] !== "-") });
      readBar(g, { x0: px(hR[0]), x1: px(hR[1]), y, bar: 12, genome: "human", fill: lrFill(hR[2] !== "-") });
      for (let bi = 0; bi < bins.length; bi++) {
        const ch = bins[bi];
        if (ch === ".") continue;
        const lv = Number(ch) / 9;
        g.append(s("circle", { cx: (6 + ((bi + 0.5) / bins.length) * (width - 12)).toFixed(1), cy: (y - 7).toFixed(1), r: 2.3, class: "lr-cpg", style: { fill: `color-mix(in srgb, var(--ok) ${Math.round(lv * 100)}%, var(--line-2))` } }));
      }
      if (dx) g.append(s("text", { x: full - 6, y: y + 4, "text-anchor": "end", class: "m-sm" }, "dx"));
      tipOn(g, [name, `${number(len)} bp · ${dx ? "ONT duplex (dx:i:1)" : "Q20+ single-molecule"}`, bins ? `5mC CpG bins: ${bins}` : "no CpG bins"]);
      lrSvg.append(g);
    });
    graph.append(h("h3", { class: "rgroup" }, tipOn(h("span", { class: "t tipq", tabindex: "0" }, "Single-molecule long reads"), "Continuous host→donor→host spanning reads with mammalian 5mC CpG ticks"), h("span", { class: "n" }, number(reads.longReads.length))), lrSvg);
  }
  stepRows(graph, pickers);
  const track = genesUnder(stretches, genes, width, { own });
  if (track) graph.append(h("h3", { class: "rgroup" }, h("span", { class: "t" }, own ? "Genes" : `Genes of ${shortDonor}`)), track);
  host.append(graph);
  const away = everyone.flatMap(partsOf).filter(part => !stretches.some(each => part[1] >= each.from && part[0] <= each.to)).length;
  if (away) host.append(h("p", { class: "note" }, `${plural(away, "match", "matches")} off-window on ${own ? reads.chr : shortDonor} `, tipQ("(in table)", "Switch to the Table tab to inspect matches outside the plotted window.")));
}
// On which side of a donor match the read goes on into human, as the donor's own bases run
function crossDonorSide(human, donor) {
  const [h0] = alongRead(human), [d0] = alongRead(donor), humanFirst = h0 < d0;
  return humanFirst === (donor[4] !== "-") ? "before" : "after";
}
// Genes in the stretches shown: a line from start to end, a box for each exon
function genesUnder(stretches, genes, width, { own = true } = {}) {
  const lanes = [];
  for (const gene of genes) for (const each of stretches) {
    const from = Math.max(each.from, gene.start), to = Math.min(each.to, gene.end);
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
function drawSketch(host, reads) {
  host.replaceChildren();
  const frame = frameOf(reads), width = Math.max(280, Math.floor(host.clientWidth || 800)), rows = [], main = frame.right ?? frame.left;
  for (const end of [frame.left, frame.right].filter(each => each?.join)) {
    const { join } = end, hasReach = Boolean(join.reach), [human, donor] = join.reach ?? [90, 0];
    if (join.donor != null) rows.push({ end, human: [0, human], donor: [0, donor], hasReach, title: GROUPS.chimeric.title, n: join.split ?? 0, words: "Longest match per side" });
    else rows.push({ end, human: [0, human], hasReach, title: "Reads cut short", n: join.fragments ?? 0, words: "Clipped at join" });
  }
  if (reads.hybrid) rows.push({ end: main, human: [60, 180], donor: [60, 180], pair: true, title: GROUPS.hybrid.title, n: reads.hybrid, words: "Positions not stored" });
  if (!rows.length) return false;
  const reach = (side, genome) => top(rows.filter(row => row.end.side === side && row[genome]).map(row => row[genome][1])), high = 34, bar = 15;
  const layout = layoutOf([], frame, width, { hl: reach("left", "human"), dl: reach("left", "donor"), dr: reach("right", "donor"), hr: reach("right", "human") }), k = layout.k, graph = h("div", { class: "rgraph", role: "group", "aria-label": `${headWords(frame, reads)} ${rows.map(row => `${row.title}: ${row.n} ${row.words}`).join(". ")}.` });
  backdrop(graph, layout, frame);
  graph.append(genomeHead(layout, frame, reads));
  for (const { end, human, donor, pair, hasReach, title, n, words } of rows) {
    const right = end.side === "right", y = high / 2, svg = s("svg", { class: "rrows", width, height: high, viewBox: `0 0 ${width} ${high}`, "aria-hidden": "true" }), fill = arrows(svg, high, bar);
    const [h0, h1] = right ? [layout.humanR + human[0] * k, layout.humanR + human[1] * k] : [layout.humanL - human[1] * k, layout.humanL - human[0] * k], [d0, d1] = !donor ? [] : right ? [layout.x.donorR - donor[1] * k, layout.x.donorR - donor[0] * k] : [layout.x.donorL + donor[0] * k, layout.x.donorL + donor[1] * k];
    if (pair) svg.append(s("line", { x1: Math.min(h0, d0), x2: Math.max(h1, d1), y1: y, y2: y, class: "mates" }));
    if (!donor) svg.append(s("line", { x1: right ? h0 - 60 * k : h1, x2: right ? h0 : h1 + 60 * k, y1: y, y2: y, class: "rest", "stroke-width": 5 }));
    readBar(svg, { x0: h0, x1: h1, y, bar, genome: "human", fill: fill(!right), hollow: pair, bases: pair || !hasReach ? 0 : human[1] - human[0] });
    if (donor) readBar(svg, { x0: d0, x1: d1, y, bar, genome: "donor", fill: fill(!right), hollow: pair, bases: pair || !hasReach ? 0 : donor[1] - donor[0] });
    graph.append(h("h3", { class: "rgroup" }, tipOn(h("span", { class: "t tipq", tabindex: "0" }, title), [title, words]), h("span", { class: "n" }, number(n))), svg);
  }
  host.append(graph);
  return true;
}
