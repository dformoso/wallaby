// 42-insertion: single putative insertion view, reads, checks, and links.

// ---------- The verdict: is there an insertion here, where, and how do the reads show it ----------

function mechBadge(tr) {
  const mc = tr.mechanism_class, res = mc === "unresolved" && tr.v.checks.resolved, sr = res && tr.v.flagCodes.includes("short_overhang");
  if (!mc) return null;
  if (mc === "human_paralog") {
    const hasParalog = Boolean(tr.numt_paralog || tr.human_repeat?.inside || tr.v.flagCodes.some(c => c === "numt_paralog" || c === "known_human_te_site" || c === "masked_patch" || c === "short_n_donor" || c === "long_homology_cap"));
    if (!hasParalog) {
      if (tr.v.flagCodes.includes("donor_absent")) return tipOn(h("small", { class: "dtag warn", tabindex: "0" }, "Donor absent"), "Sample lacks sufficient donor reads to support this insertion.");
      return null;
    }
  }
  const m = typeof MECH !== "undefined" ? MECH[mc] : null;
  const l = res ? (sr ? "Short-reach join" : "Mechanism unclear") : (m?.[0] || mc.replaceAll("_", " "));
  const t = res ? (sr ? "Split join resolved, overhang <35 bp." : "Resolved join; mechanism unclear.") : (m?.[1] || "");
  return t ? tipOn(h("small", { class: "dtag info", tabindex: "0" }, l), t) : h("small.dtag.info", l);
}
function readsStatusTag(tr) {
  const b = statusTag(tr), fp = resolveTeFp(tr), tx = b?.textContent ?? "";
  if (!fp || fp.terminal === "none" || fp.vector_risk || (b && !/^(TIR\/LTR end|TIR end|LTR end|1 end|TSD \+ (?:TIR|LTR) ✓)$/.test(tx))) return b;
  const mk = (s_, tp) => tipOn(h("small", { class: "dtag ok", tabindex: "0" }, s_), tp);
  if (/^canonical_/.test(fp.verdict ?? "")) return mk(`TSD + ${fp.terminal === "LTR" || fp.terminal === "TIR" ? fp.terminal : "5'/3' end"} ✓`, `Canonical (${termLbl(fp.terminal)})`);
  if (fp.verdict === "terminus_matched" || fp.termini_ok) {
    const { left: l, right: r } = resolvedEndsOf(tr.v.joins, tr.v.point), j = fp.left_at_end && !fp.right_at_end ? l : fp.right_at_end && !fp.left_at_end ? r : null;
    return mk(j ? termLbl(fp.terminal, j.donor, CONTIG.get(tr.v.donor)?.length || 0) : termLbl(fp.terminal), `Join at ${termLbl(fp.terminal)}`);
  }
  return b;
}

function verdict(transfer) {
  const v = transfer.v, { point } = v, host = HOST(), label = donorShortLabel(point?.donor_chrom ?? v.donor, 28), spot = spotText(transfer), where = spot ? ` (${spot})` : "", say_ = [];
  const countsText = [v.chimeric && `${number(v.chimeric)} split`, v.hybrid && `${number(v.hybrid)} hybrid`].filter(Boolean).join(", ") || `${number(v.fragments)} frags`;
  const rEnds = resolvedEndsOf(v.joins, point);
  const endsText = point?.donor != null ? (rEnds.count === 2 || transfer.both_flanks ? " · 2 ends" : " · 1 end") : "";
  const samplesText = SAMPLES.length > 1 && v.nsamples > 1 ? ` · ${number(v.nsamples)} samples` : "";
  if (point?.donor != null) {
    const part = featureText(point.donor, point.donor_chrom ?? v.donor);
    say_.push(hTip(upper(host), recipientHoverLines), " meets ", hTip(label, () => donorHoverLines(point.donor_chrom ?? v.donor)), " at ", tipOn(bold(place(transfer.chr, point.recipient)), () => chrHoverLines(transfer.chr)), " ↔ ", bold(number(point.donor)), `${part ? ` (${part})` : ""}${where} · ${countsText}${endsText}${samplesText}`);
  } else if (point) {
    say_.push(`Reads stop at `, tipOn(bold(place(transfer.chr, point.recipient)), () => chrHoverLines(transfer.chr)), `${where} · ${countsText} · `, hTip(label, () => donorHoverLines(v.donor)), ` base unknown${samplesText}`);
  } else {
    say_.push(`Crossing pairs at `, tipOn(bold(region(transfer.chr, transfer.start, transfer.stop)), () => chrHoverLines(transfer.chr)), `${where} · ${countsText} · join not resolved${samplesText}`);
  }
  const brief = s => s.replace(/\s*\([^)]*(?:need|expect|position|embedded|verify|under|or <30|for example)[^)]*\)|\s*—\s*(?:join not|check shared).*/g, "").trim();
  const bal = evidenceBalance(transfer), agItems = bal.againstItems;
  const neutRow = !agItems.length ? bal.rows.find(r => !r.forText && !r.againstText && r.note) : null;
  const chips = agItems.length
    ? [h("span.ev-lbl", `Against (${number(agItems.length)}):`),
      ...agItems.map(it => tipOn(h("button", { class: `ev-chip ${it.block ? "bad" : "warn"}`, type: "button", onclick: showWhy }, it.block ? "✕ " : "⚠ ", brief(it.text)), () => [it.label, it.text]))]
    : [h("span.ev-chip.ok", "✓ No issues found"),
      neutRow?.id === "structure" && /Only one end/.test(neutRow.note) ? tipOn(h("span", { class: "ev-chip neut", tabindex: "0" }, "1 end only · neutral"), () => [neutRow.label, neutRow.note]) : null];
  const nDone = SAMPLES.filter(s => stageOf(s) === "done").length || SAMPLES.length;
  const ec = (c, tx, tp) => { const n = h("span", { class: `ev-chip ${c}`, ...(tp ? { tabindex: "0" } : {}) }, tx); return tp ? tipOn(n, tp) : n; };
  const v4Rail = V4_SCHEMA ? h("div.ev-rail",
    v.disp !== "pass" && v.dispReasons?.length ? ec(v.disp === "sub_threshold" ? "neut" : v.disp === "ambiguous" ? "warn" : "bad", `Why not Pass: ${v.dispReasons.map(r => REASON_LABEL[r] ?? r).join(" + ")}${v.dispReasons.includes("within_chance") && finite(transfer.log10_e) ? ` (Sample E=${Math.pow(10, transfer.log10_e).toPrecision(2)} ≥ α=${ALPHA})` : ""}`) : null,
    v.log10ECohort != null ? ec(v.cohSig ? "ok" : "neut", `Cohort E (N=${nDone}): ${v.log10ECohort < -3 ? `10⁻${superscript(Math.round(-v.log10ECohort))}` : Math.pow(10, v.log10ECohort).toPrecision(2)}`, `Bonferroni-adjusted across ${plural(nDone, "tested sample")} (Ageing v2 FWER ${v.cohSig ? "<" : "≥"} α=${ALPHA})`) : null,
    v.originTag ? ec("neut", `Origin: ${ORIGIN_LABEL[v.originTag] ?? v.originTag}`, "Non-blocking donor origin / viral copy-number tag") : null,
    transfer.clipped_unverified ? ec("warn", "⚠ Clipped stats unverified (legacy)") : null,
    transfer.weak_unverified ? ec("warn", "⚠ Local weak-donor depth absent") : null,
  ) : null;
  const v4Lbl = V4_SCHEMA ? evTag(v) : "";
  return h("div", { class: `verdict ${V4_SCHEMA ? `d-${v.disp}` : `t${v.tier}`}` }, tipOn(h("p.level", V4_SCHEMA ? dispMark(v.disp) : strength(v.tier), h("b", V4_SCHEMA ? v4Lbl : v.tier ? tierInfo(v.tier).label : "Not graded"), mechBadge(transfer)), () => (V4_SCHEMA ? [EV_DEF[v.evSub]?.[0] ?? EV_DEF[v.evGrade]?.[0] ?? v.evGrade, EV_DEF[v.evGrade]?.[1] || "", DISP_DEF[v.disp]?.[1] || ""] : tierTip(v.tier))),
    h("div", h("p.sentence", say_),
      v.tier ? h("p.ev-why", bold(V4_SCHEMA ? `Why ${v4Lbl}: ` : `Why ${tierInfo(v.tier).label}: `), verdictWhy(transfer)) : null,
      v4Rail,
      h("div.ev-brief",
        ...chips.filter(Boolean),
        h("button", { class: "link ev-more", type: "button", onclick: showWhy }, "Full breakdown ↓")),
      bal.tension && !v.held ? h("p", { class: `ev-alert${v.tier <= 2 ? " warn" : ""}` }, icon("warn"), h("span", bal.tension)) : null));
}
function verdictWhy(t) {
  const v = t.v, hi = META.calling?.high_fragments ?? 5, lo = META.calling?.confident_split ?? 3;
  const f = v.point?.fragments ?? v.chimeric, sp = v.point?.split ?? v.chimeric, p = v.counted ?? v.hybrid, fp = resolveTeFp(t), both = `Both ends (${number(f)} frags, ${plural(p, "pair")})`;
  if (V4_SCHEMA) {
    const gLbl = EV_DEF[v.evSub]?.[0] ?? EV_DEF[v.evGrade]?.[0] ?? v.evGrade;
    if (v.disp === "pass") {
      const w = v.evGrade === "P1" ? (t.meth?.n_span >= 2 ? `${number(t.meth.n_span)} spanning long reads` : `${both} + ${v.evSub === "P1b" ? "clean NHEJ" : `TSD & ${fp?.terminal === "polyA" ? "5'/3' ends" : `${fp?.terminal || "outer"} ends`}`} ✓`)
        : v.evGrade === "P2" ? (t.meth?.n_span === 1 ? "1-mol HiFi/duplex read" : t.both_flanks ? both : `1 end (${number(f)} frags, ${number(sp)} split, ${plural(p, "pair")})`)
          : t.source === "assembled" ? "Verified assembled contig" : !v.checks.resolved ? `Pairs only (${number(p)} spanning)` : `${number(f)} frags, ${number(sp)} split, ${plural(p, "pair")}`;
      return `${gLbl} — ${w}`;
    }
    const rs = (v.dispReasons ?? []).map(r => REASON_LABEL[r] ?? r.replaceAll("_", " "));
    return `${rs.length ? listOf(rs, 4) : (DISP_DEF[v.disp]?.[1] ?? v.disp)}${v.proofGap ? ` (${proofGapText(v.proofGap)})` : ""} · physical grade ${gLbl}`;
  }
  if (v.tier === 1) return t.meth?.n_span >= 2 ? `${number(t.meth.n_span)} spanning long reads` : t.both_flanks ? `${both} + TSD & ${fp?.terminal === "polyA" ? "5'/3' ends" : `${fp?.terminal || "outer"} ends`} ✓` : `1 end (${number(f)} frags, ${plural(p, "pair")})`;
  if (v.tier === 2) return t.meth?.n_span === 1 ? "1-mol verified HiFi/duplex long read (6-gate)" : t.source === "assembled" && !(t.meth?.n_span >= 2) ? "Verified assembled contig — needs long reads to confirm" : !v.checks.resolved ? `Pairs only (${number(p)} spanning) — no split join` : t.both_flanks ? `${both} — needs TSD + ends or ≥2 long reads for Tier 1` : `1 end (${number(f)} frags, ${number(sp)} split, ${plural(p, "pair")}) — needs both ends + TSD or ≥2 long reads for Tier 1`;
  if (v.tier === 3) return v.held > 0 ? `Lowered from ${tierInfo(v.held).label} by gate below` : t.source === "assembled" && !(t.meth?.n_span >= 2) ? "Verified assembled contig — caps at Tier 3 until long reads confirm" : !v.checks.resolved ? `Pairs only (${number(p)} spanning) — needs a proven split join for Tier 2` : `Incomplete (${number(f)} frags, ${number(sp)} split, ${number(p)} pairs) — needs ≥${number(hi)} frags + ≥2 pairs or both ends for Tier 2`;
  if (v.tier === 4) return !v.significant ? `Clean call within random noise (E ≥ ${ALPHA})` : `Clean low support (${number(f)} frags, ${plural(p, "pair")}; needs ≥${number(lo)} frags or ≥${number(lo + 2)} pairs for Tier 3)`;
  const cs = HELD_CAUSES.filter(([code]) => v.engineCodes.includes(code)).map(([code]) => cautionWord(code));
  const bkt = T5_BUCKETS.find(b => b[0] === v.t5Bucket)?.[1] ?? "Blocked";
  return `${bkt}${v.held > 0 ? ` (lowered from ${tierInfo(v.held).label})` : ""}${cs.length ? ` — ${listOf(cs, 3)}` : ""}`;
}
// Open rank-explanation or evidence-breakdown fold and focus its summary
function showFold(id) {
  const box = $(id);
  if (!box) return;
  const det = box.tagName === "DETAILS" ? box : box.closest?.("details");
  if (det) { det.open = true; det.make?.(); }
  box.scrollIntoView({ block: "start" });
  (box.querySelector?.("summary, h2, h3") ?? det?.querySelector?.("summary"))?.focus({ preventScroll: true });
}
const showWhy = () => showFold("why");
function sharedSamplesInline(tr) {
  const ids = unique([...(tr.v.rows ?? []).map(r => r.sample), ...(tr.v.samples ?? [])]);
  if (ids.length < 2) return null;
  const sh = ids.slice(0, ids.length <= 5 ? ids.length : 4), rest = ids.slice(sh.length);
  return h("div.ev-samples", "Seen in: ", ...sh.flatMap((id, i) => [i ? ", " : "", tipOn(h("a", { href: sampleHref(id) }, id), () => sampleHoverLines(id))]),
    rest.length ? [" ", tipOn(h("button", { class: "link ev-smore", type: "button", onclick: () => showFold("samples") }, `(+${number(rest.length)} more)`),
      () => [`${number(ids.length)} samples`, ...rest.slice(0, 15).map(id => `${id}${formatDepthX(id) ? ` (${formatDepthX(id)})` : ""}`), ...(rest.length > 15 ? [`…+${number(rest.length - 15)}`] : [])])] : null);
}
function evidenceBalanceTable(tr, bal = evidenceBalance(tr)) {
  const v = tr.v, agN = bal.againstItems.length, ag = agN > 0, blkN = bal.againstItems.filter(it => it.block).length, cautN = agN - blkN;
  const sh = ["shared_junction", "recurs_like_repeat", "index_hop_veto"].some(c => v.flagCodes.includes(c));
  const rows = [...bal.rows].sort((a, b) => (Number(b.block) - Number(a.block)) || (Number(Boolean(b.againstText)) - Number(Boolean(a.againstText))));
  const mk = (c, ch) => h("span", { class: `ev-mk ${c}`, "aria-hidden": "true" }, ch);
  const status = !agN ? [] : blkN === 0
    ? [" · ", h("span.ev-caut-note", plural(cautN, "non-blocking caution"))]
    : cautN > 0 ? [" · ", h("span.ev-blk-note", plural(blkN, "hard block")), `, ${plural(cautN, "caution")}`]
      : [" · ", h("span.ev-blk-note", plural(blkN, "hard block"))];
  return h("div.ev-box",
    h("div.tablewrap.ev-wrap", h("table", { class: "ev-bal", "aria-label": "Evidence for and against this insertion" },
      h("thead", h("tr", h("th", { scope: "col" }, "Check"), h("th", { scope: "col" }, `For (${number(bal.forCount)})`), ag ? h("th", { scope: "col" }, `Against (${number(agN)})`) : null)),
      h("tbody", rows.map(r => h("tr", h("th", { scope: "row" }, r.label),
        h("td.ev-for", r.forText ? h("div.ev-fi", mk("ok", "✓"), h("span", r.forText)) : !r.againstText && r.note ? h("span.ev-neut", r.note) : h("span.ev-dash", "–")),
        ag ? h("td.ev-ag", r.against.length ? [...r.against.map(it => h("div", { class: `ev-ai${it.block ? " blk" : ""}` }, tipOn(mk(it.block ? "bad" : "warn", it.block ? "✕" : "⚠"), it.block ? (V4_SCHEMA ? "Blocks Pass" : "Blocks tier") : (V4_SCHEMA ? "Caution — does not block Pass" : "Caution — does not block tier")), h("span", it.text))), r.id === "stats" && sh ? sharedSamplesInline(tr) : null] : null) : null))),
      h("tfoot", h("tr", h("th", { scope: "row" }, "Result"),
        h("td", { colspan: ag ? 2 : 1 }, h("div.ev-res",
          h("span", ...(v.tier ? [h("b", { class: V4_SCHEMA ? (v.disp === "artifact" || v.disp === "control" ? "ev-t5" : "") : (v.tier === 5 ? "ev-t5" : "") }, evTag(v)), " — ", verdictWhy(tr)] : ["Not graded"]), ...status),
          h("a", { class: "ev-rules-link", href: address("help", { part: "m-tiers" }) }, V4_SCHEMA ? "Scoring rules →" : "Tier rules →"))))))));
}

// ---------- The reads ----------

const READ_VIEWS = [["", "Across join"], ["human", "Host"], ["donor", "Donor"], ["table", "Table"]];
const readState = new Map(); // for each place: the rows of identical copies that were opened one by one, and whether all rows are drawn
// View-tab strip with horizontal scroll arrows on narrow screens
function viewStrip(links) {
  const strip = h("nav", { class: "views", "aria-label": "Ways to look at the reads" }, links), box = h("div.viewstrip", strip);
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
// Reads graph block (`at(view)` builds URLs; `key` keeps open state)
function readsBlock(r, { view = "", at, href, key, title, choice, genes, copies = false, weak = "" }) {
  const box = h("section", { class: "block reads", id: "reads", "aria-labelledby": "reads-title" }), st = readState.get(key) ?? { more: false, spread: new Set() }, host = h("div.graphhost"), foot = h("div.graphfoot"), hu = HOST();
  readState.set(key, st);
  box.append(h("header", h("h2", { id: "reads-title" }, title), choice ?? null,
    r.pairs.length ? viewStrip(READ_VIEWS.map(([nm, tx]) => { const el = h("a", { href: at(nm), "aria-current": nm === view ? "true" : undefined, "data-key": `view-${nm}` }, nm === "human" ? `${tx}: ${hu}` : nm === "donor" ? `${tx}: ${donorShortLabel(r.donor, 16)}` : tx); return nm === "human" ? tipOn(el, recipientHoverLines) : nm === "donor" ? tipOn(el, () => donorHoverLines(r.donor)) : el; })) : null), host, foot);
  if (!r.pairs.length) {
    registerDraw(() => {
      const sk = drawSketch(host, r);
      if (!sk) { host.replaceChildren(h("p.note", "Individual read alignments were not stored for this call (reads are saved for Pass, Clonal Ambiguous, and top-ranked loci).")); foot.replaceChildren(); return; }
      foot.replaceChildren(h("p.note", `Summary sketch only (reads stored for Pass/top loci; ${number(LOCI.filter(l => l.detail?.length).length)}/${number(LOCI.length)} cohort loci)`), readsLegend(r, "sketch", sk));
    }, box);
    return box;
  }
  const draw = () => {
    const fr = frameOf(r), items = mergeCopies(r.pairs, { spread: st.spread, every: copies });
    for (const i of items) i.weak = weakness(i, fr);
    const str = items.filter(i => !i.weak), fnt = items.filter(i => i.weak), fP = sum(fnt, "n"), open = weak === "show" ? true : weak === "hide" ? false : !str.length;
    const tbl = view === "table", { ranked, pairs } = planRows(items, { open, more: st.more, table: tbl }), dW = pairs.filter(i => i.weak).length;
    let lo = null, pl = null;
    const band = { count: fP, rows: fnt.length, open, href: href({ weak: open ? "hide" : "show" }) };
    if (tbl) host.replaceChildren(pairTable(r, ranked));
    else if (view) pl = drawPile(host, r, pairs, view, { genes: view === "human" ? genes ?? [] : contigOf(fr.joinDonor ?? r.donor)?.genes ?? [], whole: ranked });
    else ({ layout: lo } = drawAcross(host, r, pairs, ranked, { band, onSpread: nm => { st.spread.add(nm); readState.set(key, st); draw(); } }));
    const dist = new Set(r.pairs.map(p => p.key)).size, mrg = r.pairs.length - dist, stl = r.pairs.length - items.length;
    const cN = !mrg ? "" : stl === mrg ? "merged into ×N rows" : !stl ? "expanded one by one" : `${number(stl)} merged into ×N rows, ${number(mrg - stl)} expanded`;
    const sK = new Set(str.map(i => i.key)).size, sCh = new Set(str.filter(i => i.group === "chimeric").map(i => i.key)).size, sO = sK - sCh, sD = Math.max(0, sum(str, "n") - sK), cT = sK + sD + fP;
    const segs = cT ? [["strong chimeric", sCh, "rs-chim"], ["strong hybrid/other", sO, "rs-hyb"], ["PCR copies", sD, "rs-dup"], ["weak pairs", fP, "rs-weak"]].filter(([, n]) => n > 0) : [];
    const rsBar = segs.length ? tipOn(h("div", { class: "rs-bar", "aria-hidden": "true" }, segs.map(([, n, c]) => h("i", { class: c, style: { width: `${(n / cT * 100).toFixed(1)}%` } }))), () => ["Read-support composition", ...segs.map(([l, n]) => `${l}: ${number(n)} (${percent(n / cT)})`)]) : null;
    const cP = [
      tipOn(h("span", { tabindex: "0" }, bold(mrg > 0 || r.pairs.length > 1 ? `${number(dist)} distinct pairs` : plural(dist, "read pair"))), [plural(r.pairs.length, "stored pair"), mrg > 0 ? `${plural(mrg, "identical PCR copy", "identical PCR copies")} ${cN}` : "All stored pairs are distinct"]),
      mrg > 0 ? tipQ(`+${plural(mrg, "PCR copy", "PCR copies")}${!stl ? " (expanded)" : stl < mrg ? ` (${number(stl)} merged)` : ""}`, `Identical PCR copies ${cN}. ${stl ? "Click ×N or Expand copies to show each." : "Click Merge copies to collapse."}`) : null,
      !str.length ? "0 strong" : null,
      fP ? (tbl ? tipQ(plural(fP, "weak read"), "Marked in the Weak reason column below.")
        : tipOn(h("a", { class: `weak-toggle${open ? " on" : ""}`, href: href({ weak: open ? "hide" : "show" }), "aria-expanded": String(open), "data-key": "weak" },
          `${plural(fP, "weak read")} ${open ? "shown · Hide" : "hidden · Show"}`), "Ambiguous locus, <35 bp match, or outside join window. Click to toggle.")) : null,
    ].filter(Boolean);
    host.prepend(...[h("p.rcount", cP.flatMap((p, i) => (i ? ["·", p] : [p]))), rsBar].filter(Boolean));
    const btns = [], dr = new Set(pairs), lf = ranked.filter(i => !dr.has(i));
    const lO = [...Object.keys(GROUPS).map(nm => [`${number(lf.filter(i => !i.weak && i.group === nm).length)} ${GROUPS[nm].many}`, lf.some(i => !i.weak && i.group === nm)]), [`${number(lf.filter(i => i.weak).length)} weak`, lf.some(i => i.weak)]].filter(([, a]) => a).map(([tx]) => tx);
    if (pairs.length < ranked.length) btns.push(h("button", { class: "btn", type: "button", onclick: () => { st.more = true; draw(); } }, r.kept < r.crossing ? `Show ${number(ranked.length)} kept` : `Show all ${number(ranked.length)} rows`));
    if (mrg > 0 || copies) btns.push(h("a", { class: "btn", href: href({ copies: copies ? "" : "1" }), "aria-pressed": String(copies), "data-key": "copies" }, copies ? "Merge copies" : "Expand copies"));
    const mP = [lO.length ? `Not shown: ${lO.join(", ")}` : null, r.kept < r.crossing ? tipOn(h("span", { class: "tipq", tabindex: "0" }, `${number(r.kept)}/${number(r.crossing)} stored`), "Per-locus cap keeps join-spanning reads first; numbers below count all pairs.") : null,
      r.others.length ? `Also matches ${listOf(r.others.map(d => donorShortLabel(d, 22)), 3)}${r.pairs.some(p => p.donor.some(x => x[5])) ? " (each match names its sequence)" : "; individual contig tags not stored"}` : null].filter(Boolean);
    const lg = lo ? { hasHuman: true, hasDonor: true, hasMates: lo.hasMates, hasRest: lo.hasRest, hasJoin: lo.hasJoin, joinDonor: lo.joinDonor, weak: dW > 0, farOther: Boolean(lo.farOther), farAway: Boolean(lo.farAway), farPast: Boolean(lo.farPast), farGuess: Boolean(lo.farGuess), farHuman: Boolean(lo.farL || lo.farR), copies: mrg > 0 && !copies, pale: lo.x.middle1 > lo.x.middle0 && !lo.whole, tsd: lo.tsd ?? null, terms: lo.terms ?? null }
      : pl && !pl.empty ? { ...pl, weak: dW > 0 } : null;
    foot.replaceChildren(...[btns.length ? h("div.row", btns) : null, tbl || !lg ? null : readsLegend(r, view, lg),
      mP.length ? h("p.note", mP.flatMap((p, i) => (i ? [" · ", p] : [p]))) : null].filter(Boolean));
  };
  registerDraw(draw, box);
  return box;
}
function readsLegend(r, view, { hasHuman = true, hasDonor = view !== "human", hasMates = false, hasRest = false, hasCutOther = false, hasMate = false, hasHollow = false, hasJoin = true, joinDonor = null, weak = false, farOther = false, farAway = false, farPast = false, farGuess = false, farHuman = false, copies = false, pale = false, tsd = null, terms = null } = {}) {
  const pile = view === "human" || view === "donor", sk = view === "sketch", hu = HOST(), dId = joinDonor ?? r.donor, lbl = donorLabel(dId), dLbl = donorShortLabel(dId, 18), dShort = donorShortLabel(dId, 14);
  const it = (mk, tx, tp) => h("li", mk, tp ? tipOn(h("span", { class: "tipq", tabindex: "0" }, tx), tp) : h("span", tx)), sm = nm => { const svg = s("svg", { class: "key", width: 34, height: 12, "aria-hidden": "true" }); readBar(svg, { x0: 1, x1: 33, y: 6, bar: 11, genome: nm, fill: arrows(svg, 12, 11)(true) }); return svg; };
  const tl = [terms?.left, terms?.right].filter(Boolean), tOk = tl.find(t => t.atEnd), oth = view === "human" ? "donor" : "human";
  return h("ul", { class: "legend keys", "aria-label": "Key to the graph" },
    hasHuman ? it(sm("human"), hu) : null, hasDonor ? it(sm("donor"), dLbl) : null,
    pile && hasCutOther ? it(h("i", { class: `k cut-${oth}` }), view === "human" ? `overhang on ${dShort}` : `overhang on ${hu}`, view === "human" ? `Soft-clipped part of a chimeric read that extends past the join and maps to ${lbl} instead of ${hu}` : `Soft-clipped part of a chimeric read that extends past the join and maps to ${hu} instead of ${lbl}`) : null,
    hasRest ? it(h("i", { class: pile ? "k cut-rest" : "k rest" }), "unmapped overhang", "Soft-clipped read bases extending past the match that did not align to either genome") : null,
    hasMates ? it(h("i.k.mates"), "pair link") : null, hasJoin ? it(h("i.k.join"), "join") : null,
    pile && hasMate ? it(h("i", { class: `k mate ${oth}` }), `mate on ${view === "human" ? dShort : hu}`, view === "human" ? `This read's paired mate aligns on ${lbl} instead of ${hu}` : `This read's paired mate aligns on ${hu} instead of ${lbl}`) : null,
    sk && hasHollow ? it(h("i.k.far"), r.hybrid ? "hybrid (positions not stored)" : "crossing pairs (positions not stored)", `${r.hybrid ? "One mate on each genome" : "Summary crossing count"}; read positions not stored for counts-only loci`) : null,
    tsd ? it(h("i", { class: `k tsd${tsd.match === false ? " warn" : ""}` }), `TSD (${number(tsd.bp)} bp)`, () => tsdTip(tsd, r.chr)) : null,
    tOk ? it(h("i.k.term-ok"), termLbl(tOk.terminal), "Join hits within 15 bp of outer terminus") : null,
    tl.some(t => !t.atEnd) ? it(h("i.k.term-warn"), "internal break", "Join breaks >15 bp inside element") : null,
    pale ? it(h("i.k.pale"), "unseen body", "Interior of the inserted sequence not directly covered by stored reads") : null,
    farAway || farPast || farOther ? it(h("i.k.far"), `${dShort} off-scale`, `A match on ${farOther && !farAway && !farPast ? "another donor sequence" : lbl}: ${[farOther ? "homologous donor contig" : "", farAway ? "away from join" : "", farPast ? `past the ${farGuess ? "estimated " : ""}insertion end` : ""].filter(Boolean).join(", or ")}`) : null,
    farHuman ? it(h("i.k.far.human"), `${r.chr}: >${number(REACH)} bp`, `A match on ${r.chr} reaches more than ${number(REACH)} bases from the join`) : null,
    copies ? it(h("i.k.copies", "×N"), "copies", "Click ×N to expand identical PCR copies") : null,
    r.longReads?.length ? it(h("i.k.cpg"), "5mC CpG", "Single-molecule mammalian 5mC methylation decile ticks (0–9)") : null,
    weak ? it(h("i", { class: `k unsure${view === "donor" ? " donor" : ""}` }), "weak", "Faint bars: multi-mapping, <35 bp reach, or >900 bp from join") : null);
}

// ---------- What stands behind the folds ----------

function whyInside(t) {
  return evidenceBalanceTable(t);
}
function joinsTable(js, chr, d, tr) {
  if (!js.length) return h("p.note", "No split-read join resolved (crossing pairs only).");
  const ov = j => (j.microhomology == null ? "–" : j.microhomology > 0 ? `${number(Math.round(j.microhomology))} bp` : j.microhomology < 0 ? `none (+${number(Math.round(-j.microhomology))} bp inserted)` : "0 bp");
  const sup = j => {
    const sp = j.split ?? 0, cl = j.clipped ?? 0, fr = j.fragments ?? 0;
    const tx = sp > 0 ? (sp === fr && cl === sp ? `${number(sp)} split` : `${number(sp)} split / ${number(fr)}`) : cl > 0 ? `${number(cl)} clipped / ${number(fr)}` : plural(fr, "frag");
    return tipOn(h("span", { class: "tipq", tabindex: "0" }, tx), `${number(sp)} split · ${number(cl)} clipped · ${plural(fr, "fragment")} total`);
  };
  const tw = tr?.v?.where ?? tr?.where ?? "", tg = tr?.genes ?? "", reg = Boolean(tr) && js.some(j => ((j.where ?? "") && j.where !== tw) || ((j.genes ?? "") && j.genes !== tg));
  const hd = [["End"], ["Host base"], ["Donor base"], ["Orientation"], ["Support", 1], ["Reach (host / donor)", 1], [term("overlap", "Shared bases")], ...(reg ? [["Region"]] : [])];
  return h("div.tablewrap", h("table", { "aria-label": "The joins found at this place" }, h("thead", h("tr", hd.map(([l, r]) => h("th", { scope: "col", class: r ? "r" : "" }, l)))),
    h("tbody", js.map(j => h("tr", h("td", j.flank === "L" ? "Left (L)" : j.flank === "R" ? "Right (R)" : "–"),
      h("td", hTip(place(chr, j.recipient), () => chrHoverLines(chr))),
      h("td", j.donor != null ? tipOn(h("a", { href: donorHref(j.donor_chrom ?? d, { at: j.donor, site: tr?.id }) }, donorPlace(j, d)), () => donorHoverLines(j.donor_chrom ?? d)) : h("span.muted", "not known")),
      h("td", j.orientation === "+" ? "+ forward" : j.orientation === "-" ? "− reversed" : h("span.muted", "unknown")),
      h("td.r", sup(j)),
      h("td.r", j.reach ? `${number(j.reach[0])} / ${number(j.reach[1])} bp` : "–"),
      h("td", ov(j)),
      reg ? h("td", j.genes ? [geneListTips(geneNames(j.genes), 4), j.where ? `, ${WHERE[j.where] ?? j.where}` : ""] : j.where ? WHERE[j.where] ?? j.where : "–") : null)))));
}
function samplesTable(tr, at, cur = "") {
  return sortableTable([
    { key: "sample", label: "Sample", render: r => tipOn(h("a", { href: sampleHref(r.sample) }, r.sample), () => sampleHoverLines(r.sample)), value: r => r.sample },
    ...(HAS_DEPTH ? [{ key: "depth", label: "Depth", numeric: true, render: r => formatDepthX(r.sample) || "–", value: r => SAMPLE_DEPTH.get(r.sample)?.x ?? -1 }] : []),
    { key: "own", label: V4_SCHEMA ? "In sample" : "Own tier", render: r => evidence(r.tier ?? 0), value: r => r.tier ?? 9 },
    { key: "fragments", label: "Fragments", numeric: true, render: r => h("span", number(r.fragments), h("small", `${number(r.split)} split · ${number(r.discordant)} hybrid`)), value: r => r.fragments },
    { key: "join", label: "Join", render: r => (r.breakpoint ? `${number(r.breakpoint.recipient)}${r.breakpoint.donor != null ? ` | ${donorShortLabel(tr.v.donor, 18)} ${number(r.breakpoint.donor)}` : ""}` : "–"), value: r => r.breakpoint?.recipient ?? 0 },
    { key: "chance", label: "By chance", render: r => (r.log10_e != null ? chanceWords(r.log10_e) : "–"), value: r => r.log10_e ?? 99 },
    { key: "reads", label: "", render: r => (r.sample === cur ? h("span.muted", "Viewing") : h("a", { class: "see", href: at(r.sample) }, "See its reads")) },
  ], tr.v.rows, { id: `samples-of-${tr.id}`, limit: 40, rowClass: r => (r.sample === cur ? "here" : ""), label: "The samples that have this insertion" });
}
function genesPanel(tr) {
  const v = tr.v, ms = tr.gene_models ?? [], host = h("div"), sp = spotText(tr);
  const tb = v.genes.length
    ? [h("h3", "Host genes"), h("span.loc-meta", ...v.genes.flatMap((g, i) => [i ? ", " : "", tipOn(h("a", { href: geneHref(g, { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, g), () => geneHoverLines(g))]), v.where ? ` (${WHERE[v.where] ?? v.where})` : "")]
    : [h("h3", "Host genes"), ms.length && sp ? h("span.loc-meta", sp) : null];
  if (!ms.length) return h("div", { class: "loc-panel", id: "genes" }, h("div.loc-head", h("div.row", ...tb)), !v.genes.length ? h("p.note", sp || "Intergenic — no gene within 100 kb.") : null);
  let cl = false;
  const pk = () => seg("How much of the genes to draw", [["whole", "Whole genes"], ["close", "Close up"]], cl ? "close" : "whole", k => { cl = k === "close"; hd.replaceChildren(pk()); geneStrip(host, tr, cl); }), hd = h("div", pk());
  registerDraw(() => geneStrip(host, tr, cl), host);
  return h("div", { class: "loc-panel", id: "genes" }, h("div.loc-head", h("div.row", ...tb), hd), host, h("p.note", `${v.genes.length ? "" : "Intergenic: nearest gene each side. "}Boxes = exons · line = intron · arrows = strand`));
}
function donorPanel(tr) {
  const { left: l, right: r, stretch: st, towards: tw, contig: cg } = joinsOf(tr), host = h("div"), lb = donorShortLabel(cg?.name ?? tr.v.donor, 28);
  if (st?.kind === "rough") {
    const ps = tr.v.samples.flatMap(sm => readsOf(tr, sm).pairs), gs = matchGroups(ps.some(p => p.sure) ? ps.filter(p => p.sure) : ps, cg?.name);
    if (gs.length) st.boxes = gs.map(g => [g.from, g.to]);
  }
  const pins = [l, r].filter(j => j?.donor != null).map(j => ({ pos: j.donor, flank: j.flank, towards: tw(j), label: number(j.donor) }));
  registerDraw(() => donorTrack(host, { pins, stretch: st, lanes: 3, contig: cg }), host);
  const note = st?.kind === "wrap" ? `Spans circular end→1 of ${lb} (ends shaded; inner gap unknown)` : st?.kind === "rough" ? `Shaded: read matches on ${lb} (full span unknown)` : st ? `Shaded: inserted ${lb} stretch${genesInStretch(st, cg).length ? ` (${listOf(genesInStretch(st, cg).map(g => g.name))})` : ""}` : "";
  return h("div", { class: "loc-panel", id: "donor" },
    h("div.loc-head", h("h3", `On ${donorShortLabel(cg?.name ?? tr.v.donor, 28)}`), h("a", { class: "small", href: donorHref(cg?.name ?? tr.v.donor, { at: l?.donor ?? r?.donor, site: tr.id }) }, "All genes & joins →")),
    host, note ? h("p.note", note) : null);
}
function nearbyStrip(tr, near, hd = true) {
  const sp = (DOC?.hotspots ?? []).find(e => e.transfers?.includes(tr.id));
  return h("div", { class: "loc-near", id: "near" },
    hd ? h("h3", `Nearby insertions (${number(near.length)} within 50 kb)`) : null,
    sp ? h("p.note", term("hotspot", "Hotspot"), ": ", insertionTally({ region: `${sp.chr}:${sp.start}-${sp.stop}`, tier: "all" }), ` of ${plural(sp.n_samples, "sample")} within ${distance(sp.stop - sp.start)}.`) : null,
    h("ul.plain", near.slice(0, 12).map(o => h("li", tipOn(h("a", { href: insertionHref(o) }, `${donorShortLabel(o.v.donor, 28)} at ${o.v.locusText}`), () => insertionTip(o)), `, ${distance(Math.abs(o.v.at - tr.v.at))} away, ${evTag(o.v)}, ${plural(o.v.nsamples, "sample")}`))),
    near.length > 12 ? h("p.note", `and ${number(near.length - 12)} more.`) : null);
}

// ---------- The page ----------

// Previous/next stepper and jump menu within the originating list
function stepper(tr) {
  let ord = shownOrder.get("insertions") ?? [];
  if (!ord.includes(tr)) { ord = select({}); lastList = { filter: tidy({}), href: listHref({}) }; }
  if (!ord.includes(tr)) { const f = V4_SCHEMA ? { disp: tr.v.disp, ev: "all" } : { tier: String(tr.v.tier || "all") }; ord = select(f); lastList = { filter: tidy(f), href: listHref(f) }; }
  shownOrder.set("insertions", ord);
  const i = ord.indexOf(tr), st = (o, l, k) => { const x = ord[i + o]; return h("a", { class: "btn", href: x ? insertionHref(x) : undefined, "aria-disabled": x ? undefined : "true", "data-key": `step${o}`, "aria-label": `${l} insertion (key ${k})`, title: `${l} (${k})` }, o < 0 ? icon("left") : null, l, o > 0 ? icon("right") : null); };
  const fr = clamp(i - 60, 0, Math.max(0, ord.length - 120)), jp = h("select", { "aria-label": "Jump to another insertion of the list", "data-key": "jump", onchange: e => goTo(insertionHref(BY_ID.get(Number(e.target.value)))) }, ord.slice(fr, fr + 120).map(e => h("option", { value: e.id, selected: e === tr }, `${e.id} · ${MULTI ? `${donorShortLabel(e.v.donor, 14)} · ` : ""}${e.v.point ? "join at " : "about "}${e.v.locusText}`)));
  jp.value = String(tr.id);
  return h("div.stepper", h("a", { class: "back", href: lastList.href, "data-count": ord.length === count(lastList.filter) ? ord.length : undefined, "data-list": "insertions" }, icon("left"), `List (${number(ord.length)})`),
    h("div.steps", h("span.muted", `${number(i + 1)} of ${number(ord.length)}`), st(-1, "Prev", "k"), jp, st(1, "Next", "j")));
}

const teWhy=(o,s_,t,j,l)=>[o===true?`At ${termLbl(t,j?.donor,l)} ✓`:o===false?"Internal break":t==="none"?"n/a":"Unresolved",o==null?t==="none"?"no TE ends":`no split read (${s_})`:`${j?.donor!=null?`base ${number(j.donor)}${l?`/${number(l)}`:""}, `:""}${o?"≤15 bp of tip":">15 bp inside body"}`];
function teFingerprintDiagram(fp, ctx) {
  const {left:l,right:r,length:len=0,chr="",orientation:o}=ctx??{},rev=o==="-",t=fp.terminal,obs=fp.observed_tsd_bp,tC=fp.tsd_match===false?"var(--warn)":"var(--ok)";
  const R=(x,y,w,h_,c,rx=0,f)=>s("rect",{x:Math.round(x),y,width:Math.round(w),height:h_,...(c?{class:c}:{}),...(rx?{rx}:{}),...(f?{fill:f}:{})});
  const T=(x,y,tx,c,a="middle",f)=>s("text",{x:Math.round(x),y,"text-anchor":a,class:c,...(f?{style:{fill:f}}:{})},tx);
  const wOf=(k,ok,j)=>`${k}: ${ok===true?termLbl(t,j?.donor,len):ok===false?"internal break":t==="none"?"n/a":"unresolved"}${ok!=null&&j?.donor!=null?` (${number(j.donor)})`:""}`;
  const svg=s("svg",{class:"chart te-diagram",viewBox:"0 0 740 150",role:"img","aria-label":`TE: ${wOf("L",fp.left_at_end,l)}, ${wOf("R",fp.right_at_end,r)}`}),mx=p=>156+((rev?len-p:p-1)/Math.max(1,len-1))*428,sc=len>0&&(l?.donor!=null||r?.donor!=null);
  svg.append(R(14,49,134,18,"te-h",3),R(592,49,134,18,"te-h",3),T(64,38,upper(HOST()),"te-lbl"),T(676,38,upper(HOST()),"te-lbl"),T(370,18,short(`${fp.family||"Element"} (${fp.class||"TE"})`,36),"strong te-body-lbl"),R(156,46,428,24,sc?"te-d sc":"te-d",4));
  if(obs>0)for(const cx of[122,592])svg.append(tipOn(s("g",{class:"te-tsd-cap"},T(cx+13,44,"TSD","te-cap-lbl","middle",tC),R(cx,49,26,18,"",2,tC),T(cx+13,61,fp.tsd_seq&&fp.tsd_seq.length<=6?fp.tsd_seq:`${obs}bp`,"te-cap-num")),`${number(obs)} bp duplicated on both flanks`));
  else if(obs<0)for(const cx of[144,592])svg.append(R(cx,49,4,18,"",0,"var(--warn)"));
  if(sc){const xL=l?.donor!=null?clamp(mx(l.donor),156,584):null,xR=r?.donor!=null?clamp(mx(r.donor),156,584):null,a=xL!=null&&xR!=null?Math.min(xL,xR):(xL??156),sw=Math.max(6,(xL!=null&&xR!=null?Math.max(xL,xR):(xR??584))-a);svg.append(tipOn(R(Math.min(a,584-sw),47,sw,22,"te-ins",3),`${l?.donor!=null?`L ${number(l.donor)}`:"L –"} · ${r?.donor!=null?`R ${number(r.donor)}`:"R –"} / ${number(len)} bp`));}
  if(t!=="none"){const c5=t==="LTR"||t==="TIR"?`5' ${t}`:t==="polyA"||t==="rolling-circle"?"5'":"end",c3=t==="LTR"||t==="TIR"?`3' ${t}`:t==="polyA"?"3' pA":t==="rolling-circle"?"3'":"end";for(const[cx,tx]of[[156,rev?c3:c5],[550,rev?c5:c3]])svg.append(R(cx,46,34,24,tx.includes("pA")?"te-cap pa":"te-cap",3),T(cx+17,61.5,tx,"te-cap-lbl"));}
  const pxL=sc&&l?.donor!=null?clamp(mx(l.donor),156,584):156,pxR=sc&&r?.donor!=null?clamp(mx(r.donor),156,584):584,cl=pxR-pxL<185;
  for(const[px,ok,k,j]of[[pxL,fp.left_at_end,"L",l],[pxR,fp.right_at_end,"R",r]]){const col=ok===true?"var(--ok)":ok===false?"var(--warn)":"var(--ink-3)",x_=Math.round(px),lx=Math.round(cl?(k==="L"?clamp(px-10,155,545):clamp(px+10,195,585)):clamp(px,78,662));svg.append(tipOn(s("g",{class:"te-pin-g"},s("line",{x1:x_,x2:x_,y1:28,y2:84,stroke:col,class:ok==null?"te-pin u":"te-pin"}),s("circle",{cx:x_,cy:28,r:5,fill:ok==null?"var(--bg)":col,stroke:col,class:"te-pin"}),cl?s("line",{x1:x_,x2:k==="L"?lx+4:lx-4,y1:84,y2:93,stroke:col}):null,T(lx,97,wOf(k,ok,j),"te-end-lbl",cl?(k==="L"?"end":"start"):"middle",col)),()=>teWhy(ok,k==="L"?"left":"right",t,j,len).join(" — ")));}
  if(len>0)svg.append(T(163,81,rev?`${number(len)} bp ←`:"1","te-scale halo","start"),T(577,81,rev?"1":`${number(len)} bp`,"te-scale halo","end"));
  const ex=expBp(fp.expected_tsd),sp=obs>0&&l?.recipient!=null&&r?.recipient!=null?` · ${chr?`${chr}:`:""}${number(Math.min(l.recipient,r.recipient))}–${number(Math.max(l.recipient,r.recipient))}`:"";
  svg.append(T(370,118,`${obs!=null?`TSD: ${obs<0?`${number(-obs)} bp del`:`${obs} bp`}${fp.tsd_seq?` (${fp.tsd_seq})`:""}${fp.tsd_match?" ✓":fp.tsd_match===false?" (outside)":""}`:"TSD: needs both ends"}${ex?` · expected ${ex} bp${fp.expected_motif?` ${fp.expected_motif}`:""}`:""}${sp}`,"te-tsd-lbl"));
  let kx=68;
  for(const[sh,col,tx,tp]of[["r","var(--human)",upper(HOST())],["r",tC,"TSD (duplicated host)"],["r","var(--donor)","Inserted span"],["d","var(--ok)","Terminus","≤15 bp of tip"],["d","var(--warn)","Internal",">15 bp inside"],["o","var(--ink-3)","Unresolved","No split read"]]){const g=s("g",tp?{class:"te-key-g"}:{},sh==="r"?R(kx,133,10,8,"",1.5,col):s("circle",{cx:kx+4,cy:137,r:3.5,fill:sh==="o"?"var(--bg)":col,stroke:col,"stroke-width":1.5}),T(kx+14,140.5,tx,"te-key","start"));svg.append(tp?tipOn(g,tp):g);kx+=34+tx.length*5.8;}
  return svg;
}

function methCard(meth) {
  if (!meth) return null;
  const tag = meth.cgi_masked ? ["CGI-masked", "muted", "Overlaps CpG island (normally unmethylated)"] : meth.ok === true ? ["Concordant (5mC ✓)", "ok"] : meth.ok === false ? ["Discordant (5mC ✕)", "warn"] : ["Insufficient CpG", "muted"];
  const tagEl = h("small", { class: `dtag ${tag[1]}`, ...(tag[2] ? { tabindex: "0" } : {}) }, tag[0]);
  const bar = (lbl, pct, cls) => h("div.meth-row", h("span.meth-lbl", lbl), h("span", { class: "meth-track", "aria-hidden": "true" }, pct != null ? h("i", { class: cls, style: { width: `${clamp(pct, 0, 100).toFixed(1)}%` } }) : null), h("span.meth-val", pct != null ? `${fixed(pct, 1)}%` : "n/a"));
  return block("Long-read 5mC methylation", { id: "meth-card", hint: [tag[2] ? tipOn(tagEl, tag[2]) : tagEl, ` · ${number(meth.n_cpg ?? 0)} CpG · ${number(meth.n_span ?? 0)} spanning (${number(meth.n_duplex ?? 0)} duplex, ${number(meth.n_simplex_q20 ?? 0)} Q20+ simplex)`] },
    h("div", { class: "meth-bars", role: "img", "aria-label": `5mC methylation: host ${meth.host_pct ?? "n/a"}%, insert ${meth.ins_pct ?? "n/a"}%` },
      bar("Host flanks", meth.host_pct, "human"), bar("Inserted DNA", meth.ins_pct, "donor")));
}
function assemblyCard(transfer) {
  const asm = transfer.assembly;
  if (transfer.source !== "assembled" && !asm) return null;
  const cls = asm?.classification, seq = asm?.contig_seq || "", fasta = seq ? `>wallaby_${transfer.id}_${transfer.chr}_${transfer.start}\n${seq}` : "";
  const modeLbl = ({ two_flank_stubs: "Flank stubs", mate_bridged: "Mate-bridged", merged: "Merged" })[asm?.assembly_mode] ?? String(asm?.assembly_mode ?? "").replaceAll("_", " ");
  return block("Ref-free assembled contig", { id: "assembly-card", hint: cls?.top_hit ? `MMseqs2: ${cls.top_hit}` : "Unclassified overhang contig", actions: fasta ? h("button", { class: "btn quiet", type: "button", onclick: () => copyText(fasta, "Contig FASTA copied") }, icon("copy"), "Copy FASTA") : null },
    facts([
      asm?.assembly_mode ? { label: "Assembly mode", value: modeLbl, note: asm.merged ? "merged" : "flank stubs" } : null,
      asm?.contig_len ? { label: "Contig length", value: `${number(asm.contig_len)} bp` } : null,
      asm?.tsd_bp != null ? { label: "TSD / overhang", value: asm.tsd_bp < 0 ? `${number(-asm.tsd_bp)} bp del` : `${number(asm.tsd_bp)} bp` } : null,
      asm?.max_depth ? { label: "Depth / consensus", value: `${number(asm.max_depth)}×`, note: [asm.mean_agreement != null ? `${Math.round(asm.mean_agreement * 100)}% agreement` : "", asm.low_complexity ? "low complexity" : ""].filter(Boolean).join(" · ") } : null,
      cls?.top_hit ? { label: "Top match", value: cls.top_hit, note: `${cls.source ?? "mmseqs2"}${cls.pident != null ? ` · ${fixed(cls.pident, 1)}% identity` : ""}${cls.tstart != null && cls.tend != null ? ` · pos ${number(cls.tstart)}–${number(cls.tend)}` : ""}` } : { label: "Classification", value: "Novel / unclassified" },
      cls?.evalue != null ? { label: "E-value / bitscore", value: Number(cls.evalue).toExponential(1), note: cls.bits != null ? `${number(cls.bits)} bits` : "" } : null,
    ]),
    seq ? h("pre.asm-seq", seq) : null);
}

let xoD,xoR;
function otherOrganismsFold(tr){
  if(xoD!==DOC){xoD=DOC;xoR=new Map();for(const t of TRANSFERS)for(const k in t.viruses)if(k!==t.v.donor)(xoR.get(k)??xoR.set(k,[]).get(k)).push(t);}
  const v=tr.v,f=v.donors.filter(d=>d[0]!==v.donor),my=new Set(v.samples),so=a=>[...a].sort((x,y)=>y.v.samples.some(z=>my.has(z))-x.v.samples.some(z=>my.has(z))||(x.v.tier||9)-(y.v.tier||9)||y.v.fragments-x.v.fragments),rv=so((xoR.get(v.donor)??[]).filter(o=>o!==tr));
  if(!f.length&&!rv.length)return null;
  const dLbl=donorShortLabel(v.donor,24),lk=(o,x)=>tipOn(h("a",{href:insertionHref(o)},`#${o.id}${x?` · ${donorShortLabel(o.v.donor,20)}`:""} (${o.chr}${!x&&o.v.genes[0]?` · ${o.v.genes[0]}`:""}, ${V4_SCHEMA?o.v.evGrade:`T${o.v.tier||"?"}`})`),()=>insertionTip(o));
  return fold(f.length?"Also matches other organisms":`Other insertions also hitting ${dLbl}`,()=>{
    const sn=new Set(),rs=f.slice(0,12).map(([nm,fr])=>{const c=CONTIG.get(nm),ins=so((byDonor.get(nm)??[]).filter(o=>o!==tr)),sh=ins.slice(0,3);sh.forEach(o=>sn.add(o.id));return[h("span", kindDot(c?.kind),tipOn(h("a",{href:donorHref(nm)},donorCommonName(nm)),()=>donorHoverLines(nm))),kindName(c?.kind??"donor"),fr,ins.length?h("div.xo-links",sh.map(o=>lk(o)),ins.length>3?h("a",{href:listHref({donor:[nm],tier:"all"})},`All ${number(ins.length)} →`):null):h("span.muted","None")];}),rx=rv.filter(o=>!sn.has(o.id));
    return h("div.stack-s",f.length?[h("h3", "Reads also match"),tableFrom({head:["Organism","Category","Frags","Insertions"],rows:rs,note:f.length>12?`Top 12 of ${number(f.length)}.`:""})]:null,rx.length?[f.length?h("h3", `Other insertions whose reads also hit ${dLbl}`):null,h("div.xo-links",rx.slice(0,6).map(o=>lk(o,1)),rx.length>6?h("span.muted",`+${rx.length-6} more`):null)]:null);
  },{id:"donors-here",hint:f.length?[plural(f.length,"other"),rv.length&&`${rv.length} reverse`].filter(Boolean).join(" · "):plural(rv.length,"locus","loci"),open:false});
}

function viewInsertion(route) {
  const tr = BY_ID.get(Number(route.args[0]));
  if (!tr) return notFound("There is no such insertion", `These results have no insertion with the locus ID ${route.args[0] ?? ""}.`, h("a", { href: listHref({}) }, "All putative insertions"), "insertions");
  const v = tr.v, sL = donorShortLabel(v.donor, 40), root = h("div.stack"), q = route.query;
  const keeps = r => v.loci.some(l => l.sample === r.sample && l.detail?.length);
  const sm = v.samples.includes(q.get("sample")) ? q.get("sample") : (v.rows.find(keeps) ?? v.rows[0])?.sample ?? v.samples[0] ?? "";
  const vw = READ_VIEWS.some(([n]) => n === q.get("view")) ? q.get("view") : "", at = m => insertionHref(tr, { sample: q.get("sample"), view: vw, copies: q.get("copies"), weak: q.get("weak"), ...m });
  lastInsertion = tr.id;
  const tag = readsStatusTag(tr), exT = extraTags(tr), sDx = sm ? formatDepthX(sm) : "";
  root.append(stepper(tr),
    h("div.title", h("h1", { id: "view-title", tabindex: "-1" }, MULTI ? kindDot(CONTIG.get(v.donor)?.kind) : null, hTip(sL, () => donorHoverLines(v.donor)), " in ", v.genes.length ? [tipOn(h("a", { class: "h-tip", href: geneHref(v.genes[0], { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, v.genes[0]), () => geneHoverLines(v.genes[0])), ", "] : null, hTip(tr.chr, () => chrHoverLines(tr.chr)), watch.has(tr) ? h("span", { class: "star", title: "On your watchlist" }, icon("star")) : null),
      h("p.sub", [donorCommonName(v.donor) !== sL ? hTip(donorCommonName(v.donor), () => donorHoverLines(v.donor)) : null, `Putative insertion ${tr.id}`, sm ? [tipOn(h("a", { class: "h-tip", href: sampleHref(sm) }, sm), () => sampleHoverLines(sm)), sDx ? ` (${sDx})` : ""] : null].filter(Boolean).flatMap((p, i) => (i ? [" · ", p] : [p])), HAS_SAMPLE_GROUPS && sm ? [" ", sampleGroupTag(BY_SAMPLE.get(sm))] : null, sm ? [" ", sampleModalityTag(sm, { showBulk: true }), " ", sampleContextTag(sm)] : null, tag || exT.length ? [" ", tag, ...exT] : null)),
    verdict(tr));
  if (META.note) root.append(notice("warn", h("p", META.note)));

  const reads = readsOf(tr, sm), sev = v.rows.length > 1;
  const choice = sev ? menu("Sample", v.rows.map(r => ({ text: `${r.sample}: ${plural(r.fragments, "fragment")}${keeps(r) ? "" : ", counts only"}`, href: at({ sample: r.sample }), current: r.sample === sm })), { key: "reads-sample" }) : null;
  root.append(readsBlock(reads, { view: vw, at: n => at({ view: n }), href: at, copies: q.get("copies") === "1", weak: q.get("weak") ?? "", key: `${tr.id} ${sm}`, title: sev ? "The reads in" : ["The reads in ", hTip(sm, () => sampleHoverLines(sm)), sDx ? ` (${sDx})` : ""], choice, genes: tr.gene_models ?? [] }));

  const { left: l, right: r } = joinsOf(tr), cg = CONTIG.get(v.donor), fwd = v.donors.filter(([n]) => n !== v.donor);
  const fp = resolveTeFp(tr), sT = Boolean(fp && fp.terminal !== "none");
  const ch = tidyChance(tr.chance ?? (tr.log10_e != null ? chanceWords(tr.log10_e) : ""));
  const nv = v.rows.map(rw => BY_SAMPLE.get(rw.sample)?.alone).filter(x => x != null);
  const nr = nv.length ? (nv.length > 1 && least(nv) !== top(nv) ? `${number(least(nv))}–${number(top(nv))}` : number(nv[0])) : "";
  const sup = [`${number(v.chimeric)} split`, `${number(v.hybrid)} hybrid${v.counted != null && v.counted < v.hybrid ? ` (${number(v.counted)} counted)` : ""}`, v.sure != null ? (v.sure === v.fragments ? "all unique" : `${number(v.sure)} unique`) : "", v.crossing !== v.fragments ? plural(v.crossing, "crossing pair") : "", v.reads ? plural(v.reads, "read") : ""].filter(Boolean).join(" · ");
  const fMap = new Map();
  for (const [d] of fwd) { const k = donorShortLabel(d, 18); fMap.set(k, (fMap.get(k) ?? 0) + 1); }
  const fL = [...fMap], fMore = fL.slice(2).reduce((a, [, n]) => a + n, 0);
  const nf = facts([
    { label: "Locus", value: hTip(region(tr.chr, tr.start, tr.stop), () => chrHoverLines(tr.chr)), note: `${number(tr.stop - tr.start + 1)} bp span` },
    { label: "Support", value: plural(v.fragments, "distinct fragment"), note: sup },
    tr.outside_known_human_te ? { label: "Repeat context", value: "Outside human TEs", note: "No RepeatMasker TE within 500 bp" }
      : tr.human_repeat ? { label: "Repeat context", value: `${tr.human_repeat.inside ? "Inside" : `${number(tr.human_repeat.distance)} bp from`} ${tr.human_repeat.family}`, note: tr.human_repeat.name } : null,
    (ch || nr) ? { label: "Chance & noise", value: ch || `${nr} stray fragments`, note: ch ? [v.significant ? `below α = ${ALPHA}` : `within chance (α = ${ALPHA})`, nr ? `${nr} stray fragments` : ""].filter(Boolean).join(" · ") : "sample noise (stray donor fragments)" } : null,
    fL.length ? { label: "Also matches", value: h("span", fL.slice(0, 2).map(([k, n]) => (n > 1 ? `${k} (×${number(n)})` : k)).join(", "), " ", h("button", { class: "link", type: "button", onclick: () => showFold("donors-here") }, fMore ? `+${number(fMore)} ↓` : "↓")) } : null,
    tr.hic?.cis_confirmed ? { label: "Orthogonal proof", value: "cis Hi-C confirmed", note: `cis ${number(tr.hic.cis_contacts)} vs trans ${number(tr.hic.trans_contacts)} (${tr.hic.ratio}×)` } : null,
  ]);
  nf.setAttribute("id", "numbers");
  const ob = !sT && fp?.observed_tsd_bp != null ? fp.observed_tsd_bp : null;
  const sN = ob != null ? h("p.note", "Host junction scar: ", bold(ob < 0 ? `${number(-ob)} bp deletion` : ob > 0 ? `${number(ob)} bp duplication` : "blunt join (0 bp)"), fp.tsd_seq ? ` (${fp.tsd_seq})` : "") : null;
  const jk = j => `${j.flank ?? ""}|${j.recipient ?? ""}|${j.donor ?? ""}|${j.donor_chrom ?? v.donor ?? ""}`, mk = new Set(v.joins.map(jk));
  const exJ = reads.joins.filter(j => !mk.has(jk(j)));
  const exF = exJ.length ? fold(`More breakpoints in ${sm} (+${number(exJ.length)})`, () => h("div.stack-s", joinsTable(exJ.slice(0, 9), tr.chr, v.donor, tr), exJ.length > 9 ? h("p.note", `Showing 9 best supported of ${number(exJ.length)} extra breakpoints.`) : null), { id: "joins-extra", open: false }) : null;
  for (const el of [block(v.joins.length ? "Summary & joins" : "Summary", { id: "details", actions: h("button", { class: "btn quiet", type: "button", title: `Copy ${igvLocus(tr)} for IGV`, onclick: () => copyText(igvLocus(tr), "Copied for IGV") }, icon("copy"), "Copy IGV") }, nf, h("div", { id: "joins" }, joinsTable(v.joins, tr.chr, v.donor, tr), sN, exF)), methCard(tr.meth), assemblyCard(tr)]) if (el) root.append(el);

  const near = (BY_CHR.get(tr.chr) ?? []).filter(o => o !== tr && Math.abs(o.v.at - v.at) <= 50_000).sort((a, b) => a.v.tier - b.v.tier || Math.abs(a.v.at - v.at) - Math.abs(b.v.at - v.at));
  const tL = cg?.length || 0, sD = CONTIGS.length > 0 && !(sT && !(cg?.genes?.length) && !cg?.circular), sG = Boolean(ANNOTATED || tr.gene_models?.length);
  const tP = fp?.termini_ok === false && fp.left_at_end != null && fp.right_at_end != null && fp.left_at_end !== fp.right_at_end;
  const exN = (fp?.notes ?? []).map(n => (fp?.terminal === "polyA" ? n.replace(/TIR\/LTR terminus/g, "5'/3' end") : n)).filter(n => !/^Join lies inside/.test(n));
  const oF = (t, fn, o) => fold(t, fn, { ...o, open: true });
  const fpLbl = ({ canonical_transposition: "TSD + ends", canonical_vector: "Vector + TSD", terminus_matched: "End matched", vector_end: "Vector end", vector_terminus: "Vector end", lab_vector: "Lab vector", internal_fragment: "Internal", viral_integration: "Viral integration", non_terminal: "No TE ends", unresolved: "Unresolved" })[fp?.verdict] ?? String(fp?.verdict || "").replaceAll("_", " ");
  const teFold = sT ? oF("Insertion scar (TSD & termini)", () => {
    const lO = fp.left_at_end, rO = fp.right_at_end, ob2 = fp.observed_tsd_bp, un = lO == null || rO == null, t = fp.terminal;
    const [lc, lt, lm] = /^canonical_/.test(fp.verdict ?? "") ? ["ok", "Full scar", "Both tips + TSD matched."] : fp.termini_ok ? ["ok", "End matched", `≤15 bp of tip${ob2 == null ? "; need other end for TSD." : "."}`] : tP ? ["warn", "1 end, 1 internal", "One tip; other >15 bp inside."] : lO === false || rO === false ? ["warn", "Internal break", `>15 bp inside body${un ? "; unresolved = no split read yet, no TSD." : "."}`] : ["muted", "Unresolved", "No split read yet; TSD unknown."];
    const br = (ok, s_, j) => { const [a, b] = teWhy(ok, s_, t, j, tL); return [bold(a), ` — ${b}`]; }, rw = (k, x) => h("tr", h("th", { scope: "row" }, k), h("td", x));
    return h("div.stack-s",
      h("p.te-lead", h("small", { class: `dtag ${lc}` }, lt), fp.vector_risk ? h("small.dtag.warn", "Vector risk") : null, lm),
      teFingerprintDiagram(fp, { left: l, right: r, length: tL, chr: tr.chr, orientation: l?.orientation ?? r?.orientation ?? v.orientation }),
      h("div.tablewrap", h("table.te-rows", h("tbody", rw("Left (L)", br(lO, "left", l)), rw("Right (R)", br(rO, "right", r)), exN.length ? rw("Notes", exN.join(" ")) : null))),
      !sD ? h("p.note", h("a", { href: donorHref(cg?.name ?? v.donor, { at: l?.donor ?? r?.donor, site: tr.id }) }, `All ${cg?.label ?? sL} joins & sequence →`)) : null);
  }, { id: "te-fp", hint: tP ? "1 end matched, 1 internal" : fpLbl }) : null;
  const lT = sG && sD ? "Host & donor location" : sG ? "Host location" : sD ? "Donor location" : "Nearby insertions";
  const lH = [sG ? spotText(tr) : "", sD ? (v.joinText ? `${sL} ${v.joinText.split(":").at(-1)}` : sL) : "", near.length ? `${number(near.length)} nearby` : ""].filter(Boolean).join(" · ");
  const locFold = sG || sD || near.length ? oF(lT, () => h("div.stack-s",
    sG || sD ? h("div.loc-grid", sG ? genesPanel(tr) : null, sD ? donorPanel(tr) : null) : null,
    near.length ? nearbyStrip(tr, near, lT !== "Nearby insertions") : null), { id: "location", hint: lH, counted: Boolean(near.length) }) : null;
  const bal = evidenceBalance(tr), agN = bal.againstItems.length, blkN = bal.againstItems.filter(it => it.block).length;
  const whyHint = `${number(bal.forCount)} for · ${number(agN)} against${agN ? (blkN ? ` (${number(blkN)} blocking)` : " (cautions)") : ""}`;
  root.append(h("div.folds",
    oF(v.tier ? `Why ${evTag(v)}` : "Why it is listed", () => whyInside(tr), { id: "why", hint: whyHint }),
    teFold, locFold,
    sev ? fold("Samples", () => samplesTable(tr, n => at({ sample: n }), sm), { id: "samples", hint: `${number(v.nsamples)} of ${number(SAMPLES.length)}`, open: v.rows.length <= 8 }) : null,
    otherOrganismsFold(tr)));
  return finish(`${sL} in ${v.name}, insertion ${tr.id}`, root, "reads");
}
let lastInsertion = null;

// Non-insertion locus (reads fit multiple places)
function viewPlace(route) {
  const lc = BY_KEY.get(route.args[0]);
  if (!lc) return notFound("There is no such place", "", h("a", { href: placesHref({}) }, "All excluded sites"), "insertions");
  const tr = BY_LOCUS_KEY.get(lc.key), root = h("div.stack"), q = route.query, vw = READ_VIEWS.some(([n]) => n === q.get("view")) ? q.get("view") : "";
  const reads = readsFrom([lc], { donor: tr?.v.donor ?? donorOfLocus(lc) }), sL = donorShortLabel(reads.donor, 40), pHref = m => address(`place/${encodeURIComponent(lc.key)}`, { view: vw, copies: q.get("copies"), weak: q.get("weak"), ...m });
  root.append(h("div.stepper", h("a", { class: "back", href: placesHref({}) }, icon("left"), "All excluded sites")),
    h("div.title", h("h1", { id: "view-title", tabindex: "-1" }, hTip(sL, () => donorHoverLines(reads.donor)), " reads at ", hTip(region(lc.chr, lc.start, lc.stop), () => chrHoverLines(lc.chr))),
      h("p.sub", "In ", tipOn(h("a", { class: "h-tip", href: sampleHref(lc.sample) }, lc.sample), () => sampleHoverLines(lc.sample)), lc.genes ? [", in ", geneListTips(geneNames(lc.genes), 4)] : lc.nearest ? [", near ", hTip(lc.nearest, () => geneHoverLines(lc.nearest, { link: false }))] : null)),
    tr ? h("p", h("a", { href: insertionHref(tr) }, `This place is part of insertion ${tr.id}`)) : h("p.sentence", `Excluded: reads align to multiple ${HOST()} loci.`),
    readsBlock(reads, { view: vw, at: n => pHref({ view: n }), href: pHref, copies: q.get("copies") === "1", weak: q.get("weak") ?? "", key: lc.key, title: ["The reads in ", hTip(lc.sample, () => sampleHoverLines(lc.sample))] }),
    block("Numbers", { id: "numbers" }, facts([
      { label: "Support", value: plural(lc.fragments, "distinct fragment"), note: [`${number(lc.split)} split`, `${number(lc.discordant)} hybrid`, lc.unique != null ? `${number(lc.unique)} unique` : "", lc.pairs !== lc.fragments ? plural(lc.pairs, "crossing pair") : ""].filter(Boolean).join(" · ") },
      { label: "Chance & noise", term: "chance", value: chanceWords(lc.log10_e) }])),
    h("div.folds", fold("Joins", () => joinsTable((lc.breakpoints ?? []).slice(0, 9), lc.chr, reads.donor), { id: "joins", hint: plural(lc.breakpoints?.length ?? 0, "join"), open: true })));
  return finish(`Place ${lc.chr}:${number(lc.start)}`, root, "insertions");
}
