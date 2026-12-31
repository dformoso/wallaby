// 05-pack: the packed form of a results document (wallaby/pack.py; docs/results-format.md, "The packed form") made into the objects that the rest of the page reads.
// Each insertion and each place is a small object with its numbers at once. What is longer (the joins, the reasons and the cautions in words, the genes round it,
// each sample's share, the reads) is made from the columns when it is first asked for, so a page of tens of thousands of insertions builds the rest only for what is looked at.
// A document that is not packed is returned as it is.

const memo = (object, name, value) => { Object.defineProperty(object, name, { value, writable: true, configurable: true, enumerable: true }); return value; };
const lazy = (proto, name, make) => Object.defineProperty(proto, name, { configurable: true, get() { return memo(this, name, make(this)); } });
const groupDigits = value => String(value).replace(/\B(?=(\d{3})+(?!\d))/g, ",");
// A text from its template and its numbers: \u0001 stands for a plain number and \u0002 for one written with commas
const filled = (template, numbers) => { if (template.startsWith("\u0003")) return template.slice(1); let at = 0; return template.replace(/[\u0001\u0002]/g, mark => (mark === "\u0001" ? String(numbers[at++]) : groupDigits(numbers[at++]))); };
const stretches = numbers => { const out = []; let at = 0; for (let place = 0; place < numbers.length; place += 2) { const first = at + numbers[place]; at = first + numbers[place + 1]; out.push([first, at]); } return out; };
const RANKED = { low: 0, medium: 1, high: 2 };
const TIER_LABELS_V4 = { 1: "Confirmed", 2: "Probable", 3: "Possible", 4: "Weak" };
const TIER_LABELS = { 1: "Tier 1 · Complete", 2: "Tier 2 · Strong", 3: "Tier 3 · Moderate", 4: "Tier 4 · Low", 5: "Tier 5 · Blocked" };
function tierLabelsOf(doc) {
  const mt = doc?.meta?.tiers;
  if (Array.isArray(mt) && mt.length) {
    const out = {};
    for (const e of mt) if (e && typeof e.tier === "number" && e.label) out[e.tier] = e.label;
    if (Object.keys(out).length) return out;
  }
  return doc?.meta?.tier_schema >= 5 ? TIER_LABELS : TIER_LABELS_V4;
}

// The columns of one table of the packed document. A column is dense (a value for each row, the rows that lack it listed in `m`) or sparse (`s`: the rows that have it).
class PackedTable {
  constructor(table, words) {
    this.n = table.n;
    this.words = words;
    this.columns = Object.entries(table.k).map(([name, kind]) => {
      const sparse = table.s?.[name];
      return { name, kind, dense: table.c[name] ?? null, at: sparse ? new Map(sparse.at.map((row, index) => [row, sparse.v[index]])) : null, missing: table.m?.[name] ? new Set(table.m[name]) : null };
    });
  }
  // The value of a column in a row, or undefined when the row does not have it
  cell(column, index) {
    const raw = column.dense ? (column.missing?.has(index) ? undefined : column.dense[index]) : column.at.get(index);
    return raw === undefined ? undefined : this.decode(column.kind, raw);
  }
  // A property of the prototype that reads a column when it is first asked for
  lazyColumn(proto, name) {
    const column = this.columns.find(each => each.name === name);
    if (column) lazy(proto, name, row => this.cell(column, row._i));
  }
  decode(kind, raw) {
    if (kind === "s") return raw < 0 ? null : this.words[raw];
    if (raw == null) return null;
    if (kind === "ls") return raw.map(each => this.words[each]);
    if (kind === "ds") { const out = {}; for (let place = 0; place < raw.length; place += 2) out[this.words[raw[place]]] = raw[place + 1]; return out; }
    if (kind === "b") return raw === 1;
    if (kind === "se") return { donor: raw[0], places: raw[1] };
    return raw;
  }
  // One row as an object with the prototype `proto`; `skip`: the columns that are not read; `base`: what a column of the kind `near` is counted from
  row(index, proto = Object.prototype, skip = null, base = 0) {
    const out = Object.create(proto);
    for (const column of this.columns) {
      if (skip?.has(column.name)) continue;
      const value = this.cell(column, index);
      if (value === undefined) continue;
      out[column.name] = column.kind === "near" && value != null ? value + base : value;
    }
    for (const column of this.columns) if (column.kind === "span" && out[column.name] != null) out[column.name] += out.start;
    return out;
  }
  rows(proto) { return Array.from({ length: this.n }, (_, index) => this.row(index, proto)); }
}

// What an insertion is when it only adds up its places (`members`), as wallaby/pack.py's `derived` says it
const DERIVED_FROM_PLACES = {
  rank: (members, at) => at + 1,
  tier_label: (members, at, row, labels = TIER_LABELS) => labels[row.tier] ?? null,
  chr: members => members[0].chr ?? null,
  start: members => Math.min(...members.map(each => each.start)),
  stop: members => Math.max(...members.map(each => each.stop)),
  samples: members => [...new Set(members.map(each => each.sample))].sort(),
  n_samples: members => new Set(members.map(each => each.sample)).size,
  reads: members => members.reduce((total, each) => total + each.reads, 0),
  split: members => members.reduce((total, each) => total + each.split, 0),
  discordant: members => members.reduce((total, each) => total + each.discordant, 0),
  fragments: members => members.reduce((total, each) => total + each.fragments, 0),
  score: members => members.reduce((total, each) => total + each.score, 0),
  confidence: members => members.reduce((best, each) => (RANKED[each.confidence] > RANKED[best] ? each.confidence : best), members[0].confidence),
  donor: members => [Math.min(...members.map(each => each.donor[0])), Math.max(...members.map(each => each.donor[1]))],
  genes: members => [...new Set(members.flatMap(each => (each.genes ?? "").split(", ")).filter(Boolean))].join(", "),
  where: members => members[0].where ?? "",
};
// the two that need the insertion's own joins and cautions are made when asked for
const DERIVED_LATE = new Set(["shared_end", "breakpoint_genes"]);

const PACK_FORMAT = 1; // the form that wallaby/pack.py writes (FORMAT there); another one is not guessed at
function inflate(doc) {
  const box = doc?.pack;
  if (!box) return doc;
  if (box.v !== PACK_FORMAT) throw new Error(`these results are packed in form ${box.v}, which this page does not read (it reads form ${PACK_FORMAT}): the page and wallaby/pack.py are of different versions`);
  const words = box.texts, tierLabels = tierLabelsOf(doc), out = { ...doc };
  delete out.pack;
  const dc = doc.donor?.contigs ?? [];
  out.samples = (doc.samples ?? []).map(sample => {
    const dd = sample.donor_depth, eb = dd?.empty;
    if (!sample.mean_of_contigs && !eb) return sample;
    let depth = dd;
    if (eb) {
      let p = 0;
      const em = eb.n.map((v, i) => {
        const c = typeof v === "number" ? dc[p += v] : null;
        return { name: c ? c.name : v, length: c?.length ?? 0, reads: eb.r[i], strong: 0, mean: [] };
      });
      for (let i = 0; i < (eb.s?.length ?? 0); i += 2) em[eb.s[i]].strong = eb.s[i + 1];
      for (let i = 0; i < (eb.l?.length ?? 0); i += 2) em[eb.l[i]].length = eb.l[i + 1];
      const kept = dd.contigs ?? [], kp = eb.p ?? [];
      let full = em;
      if (kept.length) {
        full = new Array(em.length + kept.length);
        for (let i = 0, ki = 0, ei = 0; i < full.length; i++) full[i] = ki < kp.length && kp[ki] === i ? kept[ki++] : em[ei++];
      }
      depth = { ...dd, contigs: full };
      delete depth.empty;
    }
    if (!sample.mean_of_contigs) return { ...sample, donor_depth: depth };
    const rest = { ...sample };
    delete rest.mean_of_contigs;
    return { ...rest, donor_depth: { ...depth, mean: (depth.contigs ?? []).flatMap(contig => contig.mean ?? []) } };
  });

  // ----- The places -----
  const Locus = class {}, placeTable = new PackedTable(box.loci, words), joinTable = new PackedTable(box.place_joins, words), counts = box.loci.nb, where = new Int32Array(counts.length + 1);
  for (let at = 0; at < counts.length; at++) where[at + 1] = where[at] + Math.max(0, counts[at]);
  const joinFollows = Object.entries(box.place_joins.follows ?? {}).map(([name, found]) => ({ name, others: new Map(found.x), missing: new Set(found.a) }));
  const noDetail = new Set(box.loci.no_detail ?? []), reads = new Map(box.details);
  Object.defineProperty(Locus.prototype, "has_reads", { configurable: true, get() { return reads.has(this._i); } }); // whether the results keep the reads of this place, without making them
  const placeLazy = new Set(["types", "kinds", "viruses"]);
  lazy(Locus.prototype, "breakpoints", locus => {
    const count = counts[locus._i];
    if (count < 0) return undefined;
    return Array.from({ length: count }, (_, at) => {
      const row = where[locus._i] + at, join = joinTable.row(row, Object.prototype, null, locus.start);
      for (const { name, others, missing } of joinFollows) { if (others.has(row)) join[name] = others.get(row); else if (!missing.has(row)) join[name] = locus[name]; }
      return join;
    });
  });
  lazy(Locus.prototype, "detail", locus => {
    if (noDetail.has(locus._i)) return undefined;
    return (reads.get(locus._i) ?? []).map(([kind, name, human, onDonor, flags]) => [kind, typeof name === "number" ? `${locus.sample}.${name}` : name,
      human.map(([a, b, ...rest]) => [a + locus.start, b + locus.start, ...rest]), onDonor, flags]);
  });
  for (const name of placeLazy) placeTable.lazyColumn(Locus.prototype, name);
  const loci = Array.from({ length: placeTable.n }, (_, index) => {
    const locus = placeTable.row(index, Locus.prototype, placeLazy);
    locus._i = index;
    locus.key = box.loci.keyed ? `${locus.sample}:${locus.id}` : box.loci.keys[index];
    return locus;
  });

  // ----- The insertions -----
  const table = box.transfers, tt = new PackedTable(table, words), rel = table.rel, n = tt.n;
  const joinsTable = new PackedTable(box.joins, words), models = new PackedTable(box.models, words), share = box.by_sample;
  const joinAt = new Int32Array(n + 1), shareAt = new Int32Array(n + 1);
  for (let at = 0; at < n; at++) {
    const kind = rel.jn[at], best = rel.bk[at];
    joinAt[at + 1] = joinAt[at] + (kind >= 0 ? kind + (best === kind ? 1 : 0) : kind === -3 && best >= 0 ? 1 : 0);
    shareAt[at + 1] = shareAt[at] + (rel.nb[at] ?? 0);
  }
  const follows = Object.entries(table.follows ?? {}).map(([name, found]) => ({ name, others: new Map(found.x), missing: new Set(found.a) }));
  const sharedRows = new Map(share.x), modelCache = new Map();
  const Transfer = class {};
  const modelOf = id => { let found = modelCache.get(id); if (!found) { found = models.row(id); if ("ex" in found) { found.exons = found.ex == null ? null : stretches(found.ex); delete found.ex; } modelCache.set(id, found); } return found; };
  lazy(Transfer.prototype, "loci", transfer => (rel.lo[transfer._i] ? rel.lo[transfer._i].map(at => loci[at].key) : undefined));
  lazy(Transfer.prototype, "joins", transfer => {
    const kind = rel.jn[transfer._i];
    if (kind === -3) return undefined;
    if (kind === -1) return (transfer._m[0]?.breakpoints ?? []).slice(0, 4);
    return Array.from({ length: kind }, (_, at) => joinsTable.row(joinAt[transfer._i] + at));
  });
  lazy(Transfer.prototype, "breakpoint", transfer => {
    const at = transfer._i, best = rel.bk[at], kind = rel.jn[at];
    if (best === -3) return undefined;
    if (best === -1) return null;
    const joins = transfer.joins;
    return joins && best < joins.length ? joins[best] : joinsTable.row(joinAt[at] + (kind >= 0 ? kind : 0));
  });
  lazy(Transfer.prototype, "by_sample", transfer => {
    const at = transfer._i, count = rel.nb[at];
    if (count == null) return undefined;
    return Array.from({ length: count }, (_, index) => {
      const row = shareAt[at] + index;
      if (sharedRows.has(row)) return { ...sharedRows.get(row) };
      const locus = transfer._m[share.l[row]], join = share.k[row] < 0 ? null : locus.breakpoints[share.k[row]];
      const found = { sample: locus.sample, locus: locus.key, reads: locus.reads, fragments: locus.fragments, split: locus.split, discordant: locus.discordant, score: locus.score, confidence: locus.confidence, tier: share.t[row] };
      if (locus.log10_e !== undefined) found.log10_e = locus.log10_e;
      found.breakpoint = join ? { recipient: join.recipient, donor: join.donor ?? null } : null;
      return found;
    });
  });
  lazy(Transfer.prototype, "flags", transfer => rel.fl[transfer._i]?.map(([word, ...numbers]) => ({ code: box.flags[word][0], text: filled(box.flags[word][1], numbers) })));
  lazy(Transfer.prototype, "why", transfer => rel.wy[transfer._i]?.map(([word, ...numbers]) => filled(box.why[word], numbers)));
  lazy(Transfer.prototype, "gene_models", transfer => rel.gm[transfer._i]?.map(modelOf));
  const wordsOfFlags = transfer => (rel.fl[transfer._i] ?? []).map(([word]) => box.flags[word][0]);
  Object.defineProperty(Transfer.prototype, "flag_codes", { configurable: true, get() { return memo(this, "flag_codes", wordsOfFlags(this)); } });
  const eagerSkip = new Set(["viruses"]);
  tt.lazyColumn(Transfer.prototype, "viruses");
  for (const { name, others, missing } of follows) {
    if (DERIVED_LATE.has(name)) {
      lazy(Transfer.prototype, name, transfer => {
        if (others.has(transfer._i)) return others.get(transfer._i);
        if (missing.has(transfer._i)) return undefined;
        if (name === "breakpoint_genes") return transfer.breakpoint?.genes ?? "";
        const flag = (rel.fl[transfer._i] ?? []).find(([word]) => box.flags[word][0] === "shared_donor_end");
        return flag ? { donor: flag[1], places: flag[2] } : undefined;
      });
    }
  }
  const transfers = Array.from({ length: n }, (_, index) => {
    const members = (rel.lo[index] ?? []).map(at => loci[at]), transfer = tt.row(index, Transfer.prototype, eagerSkip);
    transfer._i = index;
    transfer._m = members;
    for (const { name, others, missing } of follows) {
      if (DERIVED_LATE.has(name)) continue;
      if (others.has(index)) transfer[name] = others.get(index); else if (!missing.has(index)) transfer[name] = DERIVED_FROM_PLACES[name](members, index, transfer, tierLabels);
    }
    return transfer;
  });
  out.transfers = transfers;
  out.loci = loci;

  // ----- The tables that are read as they are -----
  if (box.hotspots) out.hotspots = new PackedTable(box.hotspots, words).rows();
  if (box.donor_junctions === true) {
    // the joins that were read through, on the donor, in the order of the insertions
    Object.defineProperty(out, "donor_junctions", { configurable: true, enumerable: true, get() {
      return memo(out, "donor_junctions", transfers.flatMap(transfer => (transfer.joins ?? []).filter(join => join.donor != null && (join.split ?? 0) > 0)
        .map(join => ({ transfer: transfer.id, contig: join.donor_chrom || transfer.virus || "", pos: join.donor, flank: join.flank, orientation: join.orientation ?? null, fragments: join.fragments, tier: transfer.tier }))));
    } });
  } else if (box.donor_junctions) out.donor_junctions = new PackedTable(box.donor_junctions, words).rows();
  if (box.genes && box.genes !== true) out.genes = new PackedTable(box.genes, words).rows();
  return out;
}
