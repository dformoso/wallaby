// 13-checks: trust checklist per insertion and default sort order. Engine tiers stay unchanged; failed checks appear as cautions.
// The engine proves tiers 1-2 directly; engine cautions fail matching checks and mark lowered calls held.

const REACH_MIN = 35, SPLIT_MIN = 2, SPLIT_SHARE = 0.1, PAIRS_MIN = 2, PAIRS_ONLY_MIN = 3, PAIRS_ONLY_BASES = 35, HOMOLOGY_MAX = 10, GAP_MAX = 25, REPEAT_SAMPLES = 5;
const MITOCHONDRIAL = /^(chr)?(m|mt)$/i;

// The checks in display order; the last exists only for engines that verify donor reads.
const CHECKS = [
  { key: "joined", label: "Exact base join read through by ≥2 split fragments" },
  { key: "reach", label: "Reads reach ≥35 bp into both genomes at join" },
  { key: "share", label: "≥10% of fragments are split reads" },
  { key: "pairs", label: "≥2 distinct pairs span it (or ≥3 unique, ≥3 places, ≥35 donor bp)" },
  { key: "homology", label: "≤10 shared bases at join" },
  { key: "gap", label: "Two ends ≤25 bp apart on host" },
  { key: "chance", label: "Unlikely by random chance" },
  { key: "clean", label: "Not a known misleading site or donor" },
  { key: "donor", label: "Sample holds enough donor reads" },
];
const ENGINE_ONLY = new Set(["donor"]); // checks that results made before the engine's new tier rule cannot answer: they are not among the checks of such a document (never taken as passed)

// True if the engine proves tiers 1-2 (legend mentions donor reads, or any call has held/counted_pairs).
const NEW_TIER_RULE = /fragments of the donor here/;
let PROVEN_BY_ENGINE = false;
const engineProves = doc => doc.meta?.tier_schema >= 5 || (Array.isArray(doc.meta?.tiers) && doc.meta.tiers.some(each => NEW_TIER_RULE.test(each?.rule ?? ""))) || (Array.isArray(doc.transfers) && doc.transfers.some(transfer => transfer?.held != null || transfer?.counted_pairs != null));
// Checks applicable to this document
const activeChecks = () => (PROVEN_BY_ENGINE ? CHECKS : CHECKS.filter(check => !ENGINE_ONLY.has(check.key)));
// Causes for engine-held calls, sorted severity-first (Decoy/Vector -> Compartment/Paralog -> Repeat/Artifact -> Proof floor)
const HELD_CAUSES = [
  ["lab_vector", "lab vector / plasmid decoy"],
  ["negative_control", "negative-control element"],
  ["numt_paralog", "human NUMT pseudogene"],
  ["mitochondrial", "mitochondrial genome (chrM)"],
  ["unplaced_contig", "unplaced / alt / decoy scaffold"],
  ["known_human_te_site", "inside known human TE"],
  ["donor_absent", "too few donor reads in sample"],
  ["organism_background", "kitome / reagent DNA"],
  ["index_hop_veto", "index-hopping veto (≥10× same study)"],
  ["short_n_donor", "short N-heavy donor (<500 bp)"],
  ["low_uniqueness", "<50% unique fragments"],
  ["masked_patch", "donor–host–donor patch"],
  ["clipped_mates", "double-clipped short mates"],
  ["long_homology_cap", "microhomology >20 bp"],
  ["chimera_dup", "single-start PCR chimera (>4×)"],
  ["contig_unverified", "unverified assembled contig"],
  ["short_overhang", "overhang <35 bp (<30 unique)"],
  ["short_mates", "too few counted pairs (<30 bp)"],
];
const HELD_RANK = new Map(HELD_CAUSES.map(([code], idx) => [code, idx]));
// MECE 4-bucket sub-classification of Tier 5 · Blocked calls (priority order)
const T5_BUCKETS = [
  ["decoy", "Decoy / Vector", "Vector, plasmid, or negative control", new Set(["lab_vector", "negative_control"])],
  ["compartment", "Compartment / Paralog", "NUMT, chrM, unplaced, human TE, or donor absent", new Set(["numt_paralog", "mitochondrial", "unplaced_contig", "known_human_te_site", "donor_absent"])],
  ["artifact", "Repeat / Artifact", "Low uniqueness, short-N, patch, clipped, MH>20, chimera, kitome, index-hop", new Set(["short_n_donor", "low_uniqueness", "masked_patch", "clipped_mates", "long_homology_cap", "chimera_dup", "contig_unverified", "organism_background", "index_hop_veto"])],
  ["proof", "Unproven junction", "Overhang <35 bp or mates <30 bp", new Set(["short_overhang", "short_mates"])],
];
function t5Bucket(v) {
  if (v?.tier !== 5) return "";
  const cs = v.engineCodes ?? v.flagCodes ?? [], kind = CONTIG.get(v.donor)?.kind;
  if (cs.some(c => T5_BUCKETS[0][3].has(c)) || v.transfer?.is_vector || v.transfer?.is_control || kind === "vector" || kind === "control" || kind === "negative_control") return "decoy";
  if (cs.some(c => T5_BUCKETS[1][3].has(c)) || v.transfer?.numt_paralog || MITOCHONDRIAL.test(v.transfer?.chr ?? "")) return "compartment";
  if (cs.some(c => T5_BUCKETS[2][3].has(c))) return "artifact";
  return "proof";
}
const heldText = v => (V4_SCHEMA
  ? `Raw counts matched ${v.evGrade || "P1–P2"}, placed in ${DISP_DEF[v.disp]?.[0] ?? v.disp} by gates below (reads kept).`
  : `Raw counts matched ${tierWord(v.held)}, lowered to ${tierWord(v.tier)} by gates below (reads kept).`);
// The cautions that the checks add, beside the engine's own
const CHECK_CAUTIONS = {
  short_donor_overhang: "Best join reaches only {n} bp into donor (<35 bp).",
  short_host_overhang: "Best join reaches only {n} bp into host (<35 bp).",
  few_split_reads: "Under 10% of fragments are split reads.",
  pairs_one_stretch: "Spanning pairs cover {n} donor bp across {m} places.",
  recurs_like_repeat: "Unresolved locus recurs in {n} samples (repeat-like).",
  mitochondrial: "On chrM/MT (not nuclear DNA).",
  other_species: "Non-human element (not marked as a lab tool).",
  long_homology: "{n} shared bases at join (>10 bp).",
  wide_gap: "Two ends are {n} bp apart on host (>25 bp).",
};
const CHECK_WORDS = { short_donor_overhang: "short overhang on the donor", short_host_overhang: "short overhang on the host", few_split_reads: "few split reads", pairs_one_stretch: "pairs on one short stretch", recurs_like_repeat: "recurs like a repeat", mitochondrial: "mitochondrial DNA", other_species: "non-human TE (not a lab tool)", long_homology: "long shared bases at the join", wide_gap: "ends far apart",
  held: "held back" }; // held: the engine's checks lowered a call that its earlier rule made confirmed or probable (heldText)

// Outer end of each LTR of the donor annotation
const ltrEnds = contig => (contig?.genes ?? []).filter(gene => gene.kind === "LTR").map(gene => (gene.start <= 1 ? gene.end : gene.end >= (contig.length || Infinity) ? gene.start : null)).filter(end => end != null);

const expBp = e => (e?.[1] ? (e[0] === e[1] ? `${e[1]}` : `${e[0]}–${e[1]}`) : "");
function resolvedEndsOf(j, p) {
  const { left: l, right: r } = endsOf(j ?? [], p ?? null), ok = x => Boolean(x?.donor != null && (x.split ?? 0) > 0);
  return { left: ok(l) ? l : null, right: ok(r) ? r : null, count: Number(ok(l)) + Number(ok(r)) };
}
const TE_FB = [[/line\/r2\b/, "R2", "LINE", "polyA", 0, 0], [/line\/r1(?:\b|-)/, "LINE (R1)", "LINE", "polyA", 7, 20], [/line\//, "LINE", "LINE", "polyA", 7, 20], [/ple\//, "Penelope (PLE)", "PLE", "polyA", 6, 12], [/sine\//, "SINE", "SINE", "polyA", 7, 20], [/long terminal repeat|ltr\//, "LTR", "LTR", "LTR", 4, 6], [/rc\/helitron/, "Helitron", "Helitron", "rolling-circle", 0, 0], [/dna\/tcmar/, "Tc1/mariner", "DNA", "TIR", 2, 2, "TA"], [/dna\/(piggybac|kolobok)/, "DNA", "DNA", "TIR", 4, 4, "TTAA"], [/dna\/(pif|harb|cmc|academ)/, "DNA", "DNA", "TIR", 3, 3], [/dna\/(hat|p\b|merlin)/, "DNA", "DNA", "TIR", 8, 8], [/dna\/mule/, "Mutator", "DNA", "TIR", 9, 11], [/dna\//, "DNA", "DNA", "TIR", 2, 10]];
function resolveTeFp(tr) {
  const raw = tr?.te_fingerprint ?? null, c = CONTIG.get(tr?.v?.donor ?? tr?.virus), s = String(c?.info?.Class ?? "").toLowerCase();
  const p = (!raw || raw.terminal === "none") && s ? TE_FB.find(r => r[0].test(s)) : null;
  if (!p) return raw;
  const [, family, cls, terminal, lo, hi, expected_motif = ""] = p, len = c.length || 0, ltrs = ltrEnds(c), { left: l, right: r } = resolvedEndsOf(tr?.v?.joins ?? tr?.joins, tr?.v?.point ?? tr?.breakpoint);
  const near = x => len > 0 && x != null && (x <= 15 || len - x <= 15 || ltrs.some(e => Math.abs(x - e) <= 15)), lE = l ? near(l.donor) : null, rE = r ? near(r.donor) : null, tOk = l && r ? (lE && rE) : (l ? lE : r ? rE : null);
  const obs = raw?.observed_tsd_bp ?? (l && r ? l.recipient - r.recipient + 1 : null), mh = (l?.microhomology > 0 ? l.microhomology : 0) + (r?.microhomology > 0 ? r.microhomology : 0);
  const tM = obs != null && hi > 0 ? (obs - mh <= hi && obs >= lo) : null, vec = Boolean(raw?.vector_risk);
  return { ...(raw ?? {}), family, class: cls, terminal, expected_tsd: [lo, hi], expected_motif, left_at_end: lE, right_at_end: rE, termini_ok: tOk, observed_tsd_bp: obs, tsd_match: tM,
    verdict: !(l || r) ? "unresolved" : tOk && tM ? (vec ? "canonical_vector" : "canonical_transposition") : tOk ? (vec ? "vector_terminus" : "terminus_matched") : "internal_fragment" };
}
function termLbl(t, p, len) {
  const i5 = p != null && p <= 15, i3 = p != null && len > 0 && len - p <= 15;
  return t === "TIR" || t === "LTR" ? (i5 ? `5' ${t}` : i3 ? `3' ${t}` : `${t} end`) : t === "polyA" ? (i5 ? "5' end" : i3 ? "3' polyA" : "5'/3' end") : t === "rolling-circle" ? (i5 ? "5' end" : i3 ? "3' end" : "element end") : t === "none" ? (p == null ? "element end" : "n/a") : "TIR/LTR end";
}
const teEndMeta = (fp, j, side, c) => {
  const atEnd = side === "L" ? fp?.left_at_end : fp?.right_at_end, len = c?.length || 0, pos = j?.donor;
  return !fp || fp.terminal === "none" || atEnd == null || pos == null ? null : { atEnd, pos, len, dist: len ? Math.min(Math.max(0, pos - 1), Math.max(0, len - pos)) : null, side, terminal: fp.terminal, family: fp.family || "", lbl: atEnd ? termLbl(fp.terminal, pos, len) : "internal" };
};

// Distinct spanning pairs, host places, and donor bases covered from stored reads
function pairEvidence(loci) {
  const seen = new Set(), places = new Set(), bases = [];
  let stored = 0, hParts = 0, dClip = 0, longPairs = 0;
  for (const locus of loci) {
    for (const [kind, , human, donor, flags = 2] of locus.detail ?? []) {
      stored++;
      if (kind === 0 && (flags & 2)) {
        for (const p of human) {
          if (typeof p[2] === "number" && typeof p[3] === "number") {
            hParts++;
            if (p[2] >= 5 && p[3] >= 5) dClip++;
          }
        }
      }
      if (!(flags & 2) || (flags & 1) || !human.length || !donor.length) continue; // a pair that matches both genomes, fits only here and is no split read
      const key = [...human, ...donor].map(p => `${p[4]}:${p[4] === "+" ? p[0] : p[1]}`).sort().join(",");
      if (seen.has(key)) continue;
      seen.add(key);
      places.add(`${locus.chr}:${human[0][0]}:${human[0][4]}`);
      if (Math.max(...human.map(p => p[1] - p[0] + 1)) >= REACH_MIN && Math.max(...donor.map(p => p[1] - p[0] + 1)) >= REACH_MIN) longPairs++;
      for (const part of donor) bases.push([part[0], part[1]]);
    }
  }
  bases.sort((a, b) => a[0] - b[0]);
  let covered = 0, end = -Infinity;
  for (const [first, last] of bases) { if (last > end) { covered += last - Math.max(first - 1, end); end = last; } }
  return { distinct: seen.size, places: places.size, covered, stored, hParts, dClip, longPairs };
}

// Checklist for one insertion (light form without words; full rows/cautions when words=true).
const NONE = Object.freeze([]);
// Percentage with extra decimal if rounding would cross SPLIT_SHARE
function shareText(fraction) {
  let text = fixed(100 * fraction, 1);
  if ((Number(text) >= 100 * SPLIT_SHARE) !== (fraction >= SPLIT_SHARE)) text = fixed(100 * fraction, 2);
  return `${text}%`;
}
function checklistOf(t, v, words = false) {
  const pt = v.point, res = Boolean(pt && pt.donor != null && (pt.split ?? 0) > 0), both = Boolean(t.both_flanks), cg = CONTIG.get(v.donor);
  const lr = isLrOnly(t, v) ? lrMeta(t, v) : null, stored = v.loci.some(l => l.has_reads ?? l.detail?.length), seen = !lr && stored ? pairEvidence(v.loci) : null;
  const states = [], rows = [], cautions = [];
  const put = (k, st, val) => { states.push(st); if (words) rows.push({ ...CHECKS.find(e => e.key === k), state: st, value: val() }); };
  const caution = (c, ns = {}) => cautions.push(words ? { code: c, text: CHECK_CAUTIONS[c].replace(/\{(\w)\}/g, (_, n) => number(ns[n])) } : { code: c });
  const said = c => (v.transfer.flags ?? []).find(f => f.code === c)?.text ?? "";
  if (v.held) cautions.push(words ? { code: "held", text: heldText(v) } : { code: "held" });
  const rE = res ? resolvedEndsOf(v.joins, pt) : { left: null, right: null, count: 0 }, ends = rE.count === 2 ? rE : { left: pt, right: null };
  if (lr) {
    const n = lrSummary(v.loci, lr).n || (lr.n_span == null ? (v.fragments ?? 0) : 0), mf = lr.min_flank ?? 0, mq = lr.min_mapq ?? 0, obs = t.te_fingerprint?.observed_tsd_bp ?? observedTsdBp(t), sm = () => "Single-molecule span";
    put("joined", n >= SPLIT_MIN ? "pass" : "fail", () => plural(n, "spanning long read"));
    put("reach", mf >= 500 && mq >= 30 ? "pass" : "fail", () => (lr.min_flank != null ? `${number(mf)} bp · MAPQ ${number(mq)}` : "flank <500 bp or MAPQ <30"));
    for (const k of ["share", "pairs", "homology"]) put(k, "na", sm);
    put("gap", obs == null ? "na" : Math.abs(obs) <= 30 ? "pass" : "fail", () => (obs == null ? "1 end" : plural(Math.abs(obs), "base")));
    if (obs != null && Math.abs(obs) > 30) caution("wide_gap", { n: Math.abs(obs) });
  } else {
    const resE = [ends.left, ends.right].filter(e => e && e.donor != null && (e.split ?? 0) > 0);
    put("joined", resE.length && resE.every(e => e.split >= SPLIT_MIN) ? "pass" : "fail", () => (res ? (resE.length > 1 ? `L ${number(ends.left.split)}, R ${number(ends.right.split)} split fragments` : plural(pt.split, "split fragment")) : "no split read at the best join"));
    const reach = res ? pt.reach : null, sh = reach ? Math.min(...reach) : null, sN = Boolean(reach) && sh < REACH_MIN, sE = res && v.engineCodes.includes("short_overhang");
    put("reach", sN || sE ? "fail" : !res || !reach ? "na" : "pass", () => {
      const ns = reach ? `${number(reach[0])} and ${number(reach[1])} bases` : res ? "not known: these results do not keep it" : "";
      return !sE ? ns : `${ns} · ${sN ? "page (<35 bp) & engine failed" : reach ? "page passed, engine failed" : "engine failed"}: ${said("short_overhang")}`;
    });
    if (reach && !sE) {
      if (reach[1] < REACH_MIN) caution("short_donor_overhang", { n: reach[1] });
      if (reach[0] < REACH_MIN) caution("short_host_overhang", { n: reach[0] });
    }
    const fr = v.fragments ? v.chimeric / v.fragments : 0;
    put("share", !v.fragments ? "na" : fr >= SPLIT_SHARE ? "pass" : "fail", () => (v.fragments ? `${number(v.chimeric)} of ${number(v.fragments)} fragments (${shareText(fr)})` : "not known: these results do not count the fragments"));
    if (v.fragments && fr < SPLIT_SHARE && v.chimeric > 0) caution("few_split_reads");
    const dist = Math.max(v.hybrid, seen?.distinct ?? 0);
    let pOk = dist >= PAIRS_MIN, pNote = () => plural(dist, "distinct pair");
    if (!res) {
      pOk = Boolean(seen) && seen.distinct >= PAIRS_ONLY_MIN && seen.places >= PAIRS_ONLY_MIN && seen.covered >= PAIRS_ONLY_BASES;
      pNote = () => (seen ? `${number(seen.distinct)} distinct ${seen.distinct === 1 ? "pair" : "pairs"} of the ${number(seen.stored)} stored fit${seen.distinct === 1 ? "s" : ""} only here, in ${plural(seen.places, "place")}, on ${plural(seen.covered, "base")} of the donor`
        : `${plural(v.hybrid, "pair")}; their reads are not in the results, so this cannot be checked`);
      if (seen && !pOk && seen.covered < PAIRS_ONLY_BASES) caution("pairs_one_stretch", { n: seen.covered, m: seen.places });
    }
    const fM = v.engineCodes.includes("short_mates"), unk = !res && !seen;
    put("pairs", fM ? "fail" : unk ? "na" : pOk ? "pass" : "fail", () => {
      if (!fM) return pNote();
      const cnt = v.counted != null ? `${v.counted ? number(v.counted) : "0"} of ${number(v.hybrid)} pairs counted (need ≥30 bp human mate)` : said("short_mates");
      return `${pNote()} · ${unk ? "engine failed" : pOk ? "page passed, engine failed" : "page & engine failed"}: ${cnt}`;
    });
    const hom = res && pt.microhomology != null && pt.microhomology >= 0 ? pt.microhomology : null;
    put("homology", !res || hom == null ? "na" : hom <= HOMOLOGY_MAX ? "pass" : "fail", () => (hom == null ? "" : plural(hom, "base")));
    if (hom != null && hom > HOMOLOGY_MAX) caution("long_homology", { n: hom });
    const gap = (both || rE.count === 2) && ends.left && ends.right ? Math.abs(ends.right.recipient - ends.left.recipient) : null;
    put("gap", gap == null ? "na" : gap <= GAP_MAX ? "pass" : "fail", () => (gap == null ? "only one end was found" : plural(gap, "base")));
    if (gap != null && gap > GAP_MAX) caution("wide_gap", { n: gap });
  }
  put("chance", v.significant ? "pass" : "fail", () => (t.chance ? tidyChance(t.chance) : v.significant ? "" : "within what chance gives"));
  const why = [], ec = v.engineCodes;
  if (MITOCHONDRIAL.test(t.chr) || ec.includes("mitochondrial")) { why.push("on the mitochondrial genome"); if (!ec.includes("mitochondrial")) caution("mitochondrial"); }
  for (const [k, msg] of [
    ["unplaced_contig", "on an unplaced, alternate, or decoy scaffold"],
    ["masked_patch", "reads span only a short host segment enclosed by donor matches (masked donor patch)"],
    ["clipped_mates", "human-side matches of unresolved pairs are clipped on both ends"],
    ["short_n_donor", "donor contig is a short N-heavy fragment"],
    ["known_human_te_site", "overlaps or lies near a known human reference transposon"],
    ["organism_background", "bulk DNA from the donor organism was detected in the sample"],
    ["low_uniqueness", "most reads fit other places too"],
  ]) if (ec.includes(k)) why.push(msg);
  if (cg?.kind === "vector" || ec.includes("lab_vector")) why.push("matches a lab vector or plasmid-backbone decoy");
  if (cg?.kind === "control" || cg?.kind === "negative_control" || ec.includes("negative_control")) why.push("matches a negative-control element (expected absent in human DNA)");
  if (ec.includes("numt_paralog") || t.numt_paralog) why.push("matches a human nuclear mitochondrial pseudogene (NUMT)");
  if (cg?.kind === "transposon" && String(cg.info?.["Tool in human cells"]).toLowerCase() !== "true") { why.push(`an element of ${cg.info?.Organism ?? "another species"}`); caution("other_species"); }
  put("clean", why.length ? "fail" : "pass", () => why.join("; "));
  if (!res && !lr && v.nsamples >= REPEAT_SAMPLES) caution("recurs_like_repeat", { n: v.nsamples });
  if (PROVEN_BY_ENGINE) {
    if (lr) put("donor", "na", () => "Single-molecule span");
    else {
      const ab = ec.includes("donor_absent"), j = V4_SCHEMA || (v.tier >= 1 && v.tier <= 2) || v.held > 0;
      put("donor", ab ? "fail" : j ? "pass" : "na", () => (ab ? said("donor_absent") : j ? `Donor DNA present in all showing samples (≥${V4_SCHEMA ? 6 : 3} frags judged)` : "Not judged by engine (only Tier 1–2 and held-back calls)"));
    }
  }
  const bonus = res && ltrEnds(cg).some(e => Math.abs(pt.donor - e) <= 5), cnt = st => states.filter(e => e === st).length;
  const light = { states, passed: cnt("pass"), failed: cnt("fail"), applicable: states.length - cnt("na"), bonus, resolved: res, reads: stored, codes: cautions.length ? cautions.map(f => f.code) : NONE,
    fingerprint: states.map(s => ({ pass: "+", fail: "-", na: "." }[s])).join("") + (bonus ? "*" : "") };
  return words ? { ...light, rows, cautions, pairs: seen } : light;
}

// Default table order: MECE tier (1 -> 5), then most supporting fragments, then fewest cautions, then locus ID.
const byChecks = (a, b) => (a.v.tier - b.v.tier) || (b.v.fragments - a.v.fragments) || (a.v.flagCodes.length - b.v.flagCodes.length) || (a.id - b.id);

// ---------- MECE 7-factor evidence balance table ----------

const B = t => [t, 1];
const evOut = (f = [], a = [], note = "") => {
  const against = a.filter(Boolean).map(x => (Array.isArray(x) ? { text: x[0], block: true } : { text: x, block: false }));
  return { forText: f.filter(Boolean).join("; "), againstText: against.map(x => x.text).join("; "), note, block: against.some(x => x.block), against };
};
const lr5mC = lr => (lr.cgi_masked ? "5mC CGI-masked" : lr.ok === true ? "5mC ✓" : lr.ok === false ? "5mC discordant" : "5mC insufficient CpG");
const EVIDENCE_FACTORS = [
  {
    id: "junction", label: "Junction proof",
    codes: ["unresolved", "single_fragment", "short_overhang", "short_donor_overhang", "short_host_overhang", "few_split_reads", "long_homology", "long_homology_cap", "contig_unverified", "clipped_unverified", "weak_unverified"],
    eval(t, v, c) {
      const a = [], f = [], p = v.point, { has: H, lrOnly, lr } = c;
      if (lrOnly) {
        const n = lrSummary(v.loci, lr).n || (lr.n_span == null ? (v.fragments ?? 0) : 0), mf = lr.min_flank, mq = lr.min_mapq;
        if (n >= 2) f.push(`Long-read span: ${number(n)} read(s)${lr.n_duplex ? ` (${number(lr.n_duplex)} duplex)` : ""}`);
        else if (n === 1 && (v.evGrade === "P2" || v.tier === 2)) f.push("1-mol HiFi/duplex read");
        if (mf != null && mf < 500) a.push(B(`Flank <500 bp (${number(mf)} bp)`));
        if (mq != null && mq < 30) a.push(B(`MAPQ <30 (${number(mq)})`));
        if (mf >= 500 && mq >= 30) f.push(`Flanks ≥${number(mf)} bp · MAPQ ≥${number(mq)}`);
        return evOut(f, a);
      }
      if (!c.res || H("unresolved")) a.push(B(`No split read crosses the join (position known only within ${number(Math.max(1, (t.stop ?? 0) - (t.start ?? 0) + 1))} bp)`));
      if (H("contig_unverified")) a.push(B("Assembled contig lacks full support (≥5 frags, 2 flanks, ≥0.90 consensus, sequence hit)"));
      if (H("long_homology_cap")) a.push(B(V4_SCHEMA ? "Shared microhomology >20 bp blocks Pass (Artifact)" : "Shared microhomology >20 bp blocks call (Tier 5)"));
      if (H("single_fragment") || (c.res && (p?.split ?? 0) === 1)) a.push("Only 1 split fragment crosses the best join");
      if (H("short_overhang")) a.push(B("Split reach stops short of 35 bp (<30 unique bp past shared bases)"));
      else {
        const sides = [H("short_donor_overhang") && "donor", H("short_host_overhang") && HOST()].filter(Boolean);
        if (sides.length) a.push(B(`Split overhang stops short of 35 bp on ${sides.join(" and ")}`));
      }
      if (H("few_split_reads")) a.push(`Low split-read share (${shareText(v.fragments ? v.chimeric / v.fragments : 0)}, under 10%)`);
      if (H("long_homology") && p?.microhomology > 0) a.push(`Long shared sequence at join (${number(p.microhomology)} bp, >10 bp)`);
      if (c.res && !H("short_overhang") && !H("short_donor_overhang") && !H("short_host_overhang")) {
        const r = p?.reach ? ` · reach ${number(p.reach[0])}/${number(p.reach[1])} bp (≥35)` : "";
        const sh = v.fragments && v.chimeric / v.fragments >= SPLIT_SHARE ? ` · ${shareText(v.chimeric / v.fragments)} split` : "";
        f.push(`${plural(p.split, "split fragment")} across exact join${r}${sh}`);
      }
      const lm = lrMeta(t, v), lmN = lrSummary(v.loci, lm).n;
      if (lmN >= 2) f.push(`Long-read span: ${number(lmN)} uninterrupted read(s)${lm.n_duplex ? ` (${number(lm.n_duplex)} duplex)` : ""}`);
      else if (lmN === 1 && (v.evGrade === "P2" || v.tier === 2)) f.push("1-mol verified HiFi/duplex long read");
      if (t.source === "assembled" && !H("contig_unverified")) f.push("Verified assembled contig (≥5 frags, 2 flanks, ≥0.90 consensus)");
      return evOut(f, a);
    },
  },
  {
    id: "pairs", label: "Spanning pairs",
    codes: ["short_mates", "pairs_one_stretch", "clipped_mates", "duplicates", "chimera_dup"],
    eval(_, v, c) {
      if (c.lrOnly) {
        const f = [], a = [], m = c.lr, n = lrSummary(v.loci, m).n || (m.n_span == null ? (v.fragments ?? 0) : 0);
        const ch = m.platform === "hifi" ? "HiFi" : m.n_duplex ? `${number(m.n_duplex)} duplex${m.n_simplex_q20 ? `+${number(m.n_simplex_q20)} Q20+` : ""}` : m.n_simplex_q20 ? `${number(m.n_simplex_q20)} ONT Q20+` : "";
        const dp = m.local_depth != null ? `, ${number(m.local_depth)}× depth${n ? ` (${fixed(n / Math.max(1, m.local_depth) * 100, 0)}% VAF)` : ""}` : "";
        const sp = [ch, m.min_flank != null ? `≥${number(m.min_flank)} bp` : "", m.min_mapq != null ? `MAPQ ≥${number(m.min_mapq)}` : ""].filter(Boolean).join(", ");
        if (n >= 2 || (n === 1 && (v.evGrade === "P2" || v.tier === 2))) f.push(`${plural(n, "spanning long read")}${sp ? ` (${sp})` : ""}${dp} · ${lr5mC(m)}`);
        else a.push(`Only ${plural(n, "spanning long read")}${sp ? ` (${sp})` : ""}`);
        if (m.ok === false && !m.cgi_masked) a.push("5mC discordant");
        return { ...evOut(f, a), label: "Single-molecule span" };
      }
      const a = [], f = [], s = c.seen, st = c.state("pairs"), { has: H } = c;
      if (H("clipped_mates") || (!c.res && c.dClip)) a.push(B(c.dClip ? `${number(s.dClip)} of ${number(s.hParts)} human matches are clipped on both ends (embedded short hits, not full human mates)` : "Most human-side matches of unresolved pairs are clipped on both ends"));
      if (H("short_mates")) a.push(B(`${v.counted != null ? `Only ${number(v.counted)} of ${number(v.hybrid)}` : "Too few"} hybrid pairs meet the ≥30 bp mate floor`));
      if (H("pairs_one_stretch") || (!c.res && s && st === "fail")) a.push(B(s ? `Pairs cluster at ${plural(s.places, "host coordinate")} across ${plural(s.covered, "donor base")} (need ≥3 places & ≥35 bp)` : "Pairs span too little of the donor"));
      if (!c.res && s && s.stored > 0 && s.longPairs === 0) a.push(B(`None of the ${number(s.stored)} stored pairs reach 35 bp on both sides`));
      if (H("chimera_dup")) a.push(B("Single-start PCR chimera (>4× reads from 1 host start)"));
      if (H("duplicates")) a.push(`Heavy PCR duplication (${number(v.reads)} reads from ${number(v.fragments)} fragments, >4×)`);
      const distinct = Math.max(v.hybrid, s?.distinct ?? 0);
      if (!a.length && st === "fail") a.push(`${distinct ? `Only ${plural(distinct, "non-split hybrid pair")}` : "0 non-split hybrid pairs"} across the join${v.chimeric ? ` (${plural(v.chimeric, "split fragment")} counted separately)` : ""} (checklist expects ≥2)`);
      if (st === "pass" && !a.some(Array.isArray)) f.push(`${plural(distinct, "distinct non-split hybrid pair")} span the join${!c.res && s ? ` across ${plural(s.places, "host place")} and ${plural(s.covered, "donor base")}` : ""}`);
      return evOut(f, a, !f.length && !a.length && st === "na" ? "Reads not stored — non-split hybrid pairs cannot be verified" : "");
    },
  },
  {
    id: "structure", label: "Insertion structure",
    codes: ["one_sided", "wide_gap", "masked_patch", "strand_bias"],
    eval(t, _, c) {
      const a = [], f = [], { has: H } = c;
      if (H("masked_patch")) a.push(B("A short host patch between donor matches (masked repeat)"));
      if (H("wide_gap") && c.gap != null) a.push(`Ends ${number(c.gap)} bp apart on host (>25 bp)`);
      if (H("strand_bias")) a.push("Strong human-strand imbalance (p < 0.001)");
      if (t.both_flanks && !H("masked_patch") && !H("wide_gap")) f.push(`Both insertion ends found${c.gap != null ? `, ${plural(c.gap, "base")} apart on host` : ""}`);
      const note = !f.length && !a.length ? (c.twoEnds && !H("masked_patch") && !H("wide_gap") ? `Both ends resolved (${plural(c.gap, "base")} apart on host; reach <35 bp)` : H("one_sided") || (c.res && !t.both_flanks) ? "Only one end found (common in viral deletions or beside repeats; does not fail checks)" : "Ends not base-resolved") : "";
      return evOut(f, a, note);
    },
  },
  {
    id: "stats", label: "Chance & recurrence",
    codes: ["could_be_chance", "shared_junction", "recurs_like_repeat", "index_hop_veto", "ch_cancer_driver"],
    eval(t, v, c) {
      const a = [], f = [], { has: H } = c;
      if (H("could_be_chance") || !v.significant) a.push(B("Within random stray-fragment noise (E ≥ α)"));
      if (H("index_hop_veto")) a.push(B("Same exact join at ≥10× higher depth in same study (index-hopping veto)"));
      if (H("ch_cancer_driver")) a.push("Clonal-hematopoiesis driver gene (excluded from ageing selection test)");
      if (H("recurs_like_repeat")) a.push(B(`Unresolved locus recurs in ${number(v.nsamples)} samples like a genomic repeat`));
      if (H("shared_junction")) a.push("Exact same join recurs across multiple samples — check shared origin or contamination");
      if (v.significant && !H("could_be_chance") && !H("index_hop_veto")) {
        const ch = t.chance ? tidyChance(t.chance) : (t.log10_e != null ? chanceWords(t.log10_e) : "");
        const rec = v.nsamples > 1 && !H("recurs_like_repeat") && !H("shared_junction") ? ` · seen in ${plural(v.nsamples, "sample")}${c.studies > 1 ? ` (${plural(c.studies, "study", "studies")})` : ""}` : "";
        f.push(`Unlikely by chance (${ch ? `${ch} · ` : ""}E < α)${rec}`);
      }
      return evOut(f, a);
    },
  },
  {
    id: "donor", label: "Donor validity",
    codes: ["donor_absent", "lab_vector", "lab_tool_risk", "negative_control", "short_n_donor", "other_species", "shared_donor_end", "organism_background", "flora_chimera_risk"],
    eval(t, _, c) {
      const a = [], f = [], k = c.contig?.kind, { has: H } = c;
      if (!c.lrOnly && H("donor_absent")) {
        const dt = (t.flags ?? []).find(fl => fl.code === "donor_absent")?.text ?? "";
        const ex = /\(for example [^)]+\)/.exec(dt);
        a.push(B(ex ? `Sample lacks enough donor reads ${ex[0]}` : (dt ? dt.split(/\.\s/)[0] : "Sample lacks enough donor reads")));
      }
      if (H("lab_vector") || k === "vector") a.push(B("Matches a lab vector or plasmid-backbone decoy"));
      if (H("lab_tool_risk")) a.push(V4_SCHEMA ? "Lab-tool / vector element (internal break blocks Pass → Decoy / Vector)" : "Lab-tool / vector element (internal break blocks to Tier 5)");
      if (H("negative_control") || k === "control" || k === "negative_control") a.push(B("Negative-control element"));
      if (H("short_n_donor")) a.push(B("Short N-heavy donor (<500 bp, ≥25% N or <150 non-N)"));
      if (H("other_species")) a.push(`Element of ${c.contig?.info?.Organism ?? "another species"} (not human-cell tool)`);
      if (H("organism_background")) a.push(B("Unexpected bulk kitome/organism DNA in sample"));
      if (H("flora_chimera_risk")) a.push("Expected sample flora present (chimera risk)");
      if (H("shared_donor_end")) a.push(`Same donor base joins ${t.shared_end?.places ?? "multiple"} other host sites in this sample`);
      if (!a.some(Array.isArray) && !H("other_species")) {
        const kw = KIND_WORD[k] ?? "donor";
        const ok = PROVEN_BY_ENGINE && c.state("donor") === "pass" ? " · donor reads present in sample" : "";
        f.push(`${isBioKind(k) ? `Biological donor (${kw})` : `Donor sequence (${kw})`}${ok}`);
      }
      return evOut(f, a);
    },
  },
  {
    id: "host", label: "Host locus & repeats",
    codes: ["low_uniqueness", "mitochondrial", "unplaced_contig", "known_human_te_site", "numt_paralog"],
    eval(t, _, c) {
      const a = [], f = [], hr = t.human_repeat, { has: H } = c;
      if (H("low_uniqueness")) a.push(B("Most reads map to multiple genome sites (<50% unique)"));
      if (H("mitochondrial") || MITOCHONDRIAL.test(t.chr)) a.push(B("On mitochondrial DNA (chrM/MT), not nuclear genome"));
      if (H("unplaced_contig")) a.push(B("On an unplaced, alternate, or decoy scaffold"));
      if (H("numt_paralog") || t.numt_paralog) a.push(B("Mitochondrial donor aligns to a human nuclear mitochondrial pseudogene (NUMT)"));
      if (H("known_human_te_site")) {
        const txt = hr ? `Lies ${hr.inside ? "inside" : `within ${number(hr.distance)} bp of`} a known human repeat (${hr.family}: ${hr.name})` : "Overlaps or lies near a known human reference transposon";
        a.push(c.contig?.kind === "shared_te" && hr?.inside ? B(txt) : txt);
      }
      if (!a.length) f.push(`Unique nuclear locus (${t.chr})${t.outside_known_human_te ? ` · ${repeatContextLabel(t)} (TE-only BED)` : ""}`);
      return evOut(f, a);
    },
  },
  {
    id: "scar", label: "Mechanistic scar", codes: [],
    eval(t, v, c) {
      const fp = resolveTeFp(t), bon = Boolean(v.checks.bonus);
      if (!bon && !(fp && (fp.termini_ok != null || fp.observed_tsd_bp != null))) return null;
      const a = [], f = [], obs = fp?.observed_tsd_bp, tsd = obs > 0 ? `${number(obs)} bp TSD${fp.tsd_seq ? ` (${fp.tsd_seq})` : ""}` : "", len = c.contig?.length || 0, { left: l, right: r } = c.rEnds, tp = termLbl(fp?.terminal);
      const note = !bon && fp?.termini_ok == null ? (obs < 0 ? `${number(-obs)} bp host deletion at join` : obs === 0 ? "Blunt join (0 bp gap)" : "") : "", ps = j => (j?.donor != null ? `${number(j.donor)}${len ? `/${number(len)}` : ""}` : "");
      if (fp?.termini_ok === false) {
        const one = fp.left_at_end != null && fp.right_at_end != null && fp.left_at_end !== fp.right_at_end, oL = fp.left_at_end, oJ = oL ? l : r, bJ = oL ? r : l;
        const cs = one ? (ps(bJ) ? `${ps(bJ)}, ` : "") : (len && (l || r) ? `${[l && `L ${number(l.donor)}`, r && `R ${number(r.donor)}`].filter(Boolean).join(", ")}/${number(len)} bp; ` : "");
        const tx = `${one ? `${oL ? "R" : "L"} break` : "Internal break"} inside element body (${cs}not at ${tp})${fp.vector_risk ? " — plasmid/vector shearing risk" : ""}`;
        a.push(fp.vector_risk ? B(tx) : tx);
        if (one) f.push(`${oL ? "L" : "R"} at ${termLbl(fp.terminal, oJ?.donor, len)}${ps(oJ) ? ` (${ps(oJ)})` : ""}${tsd ? `; ${tsd}` : ""}`);
        else if (tsd && fp.tsd_match) f.push(`${tsd} (expected ${expBp(fp.expected_tsd)} bp)`);
      }
      if (fp?.verdict === "canonical_vector") f.push(`Canonical vector-end join (plasmid/vector risk): outer ${tp}s${tsd ? ` + ${tsd}` : ""}`);
      else if (/^canonical_/.test(fp?.verdict ?? "")) f.push(`Canonical transposition: outer ${tp}s${tsd ? ` + ${tsd}` : ""}`);
      else if (fp?.termini_ok) { const j = fp.left_at_end && !fp.right_at_end ? l : fp.right_at_end && !fp.left_at_end ? r : null; f.push(`Join matches ${j ? termLbl(fp.terminal, j.donor, len) : tp}${ps(j) ? ` (${ps(j)})` : ""}${tsd ? `; ${tsd}` : ""}`); }
      else if (bon && v.point?.donor != null) f.push(`Join at outer LTR end (base ${number(v.point.donor)})`);
      else if (tsd && fp?.termini_ok !== false) f.push(tsd);
      return evOut(f, a, note);
    },
  },
  { id: "longread", label: "Long-read confirmation", codes: [], eval(_, v, c) {
    if (!c.dual) return null;
    const m = c.lr, n = lrSummary(v.loci, m).n, pr = m.lr_sample && !v.samples.includes(m.lr_sample) ? ` · paired ${m.lr_sample}` : "";
    return evOut([`${m.platform ? m.platform.toUpperCase() : "LR"}: ${plural(n, "spanning read")}${m.min_flank != null ? ` (≥${number(m.min_flank)} bp)` : ""}${pr} · ${lr5mC(m)}`], m.ok === false && !m.cgi_masked ? ["5mC discordant"] : []);
  } },
];
const FACTOR_CODES = new Set(EVIDENCE_FACTORS.flatMap(f => f.codes));

function evidenceBalance(transfer) {
  const v = transfer.v, detail = v.detail, codes = new Set(v.flagCodes);
  const stateMap = new Map(activeChecks().map((ch, i) => [ch.key, v.checks.states[i]]));
  const res = v.checks.resolved, rEnds = res ? resolvedEndsOf(v.joins, v.point) : { left: null, right: null, count: 0 };
  const twoEnds = rEnds.count === 2, gap = twoEnds ? Math.abs(rEnds.right.recipient - rEnds.left.recipient) : null;
  const seen = detail.pairs, dClip = Boolean(!res && seen && seen.hParts >= 3 && seen.dClip >= 0.5 * seen.hParts);
  const lrOnly = isLrOnly(transfer, v), dual = isDual(transfer, v), lr = lrOnly || dual ? lrMeta(transfer, v) : null;
  const ctx = { has: code => codes.has(code), state: key => stateMap.get(key) ?? "na", res, twoEnds, rEnds, gap, seen, dClip, lrOnly, dual, lr, contig: CONTIG.get(v.donor), studies: studyCountOf(transfer) };
  const rows = [];
  for (const fac of EVIDENCE_FACTORS) {
    const out = fac.eval(transfer, v, ctx);
    if (out) rows.push({ id: fac.id, label: out.label ?? fac.label, ...out });
  }
  const extras = v.flags.filter(flag => flag.code !== "held" && !FACTOR_CODES.has(flag.code));
  if (extras.length) rows.push({ id: "other", label: "Other cautions", ...evOut([], extras.map(f => f.text)) });
  const againstItems = rows.flatMap(r => r.against.map(it => ({ ...it, label: r.label }))).sort((a, b) => b.block - a.block);
  const forCount = rows.filter(r => r.forText).length, againstCount = rows.filter(r => r.againstText).length, neutralCount = rows.filter(r => !r.forText && !r.againstText && r.note).length, blocking = rows.some(r => r.block);
  const tension = v.tier >= 1 && v.tier <= 2 && (blocking || v.checks.failed >= 2)
    ? `Engine ${V4_SCHEMA ? `grade is ${v.evGrade} · ${DISP_DEF[v.disp]?.[0] ?? v.disp}` : `tier is ${tierInfo(v.tier).label}`}, but ${number(v.checks.failed)} of ${number(v.checks.applicable)} checks fail${dClip ? " and most human mates are double-clipped" : ""} — review the evidence against before treating this as real.`
    : v.held ? heldText(v) : "";
  return { rows, againstItems, forCount, againstCount, neutralCount, blocking, doubleClipped: dClip, tension };
}
