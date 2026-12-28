// 42-insertion: single putative insertion view, reads, checks, and links.

// Turn donor base mentions into links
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

function mechBadge(tr) {
  const mc = tr.mechanism_class, res = mc === "unresolved" && tr.v.checks.resolved, sr = res && tr.v.flagCodes.includes("short_overhang");
  if (!mc) return null;
  const l = res ? (sr ? "Short-reach join" : "Mechanism unclear") : ((typeof MECH_LABELS !== "undefined" && MECH_LABELS[mc]) || mc);
  const t = res ? (sr ? "Split join resolved, overhang <35 bp." : "Resolved join; mechanism unclear.") : ((typeof MECH_TIPS !== "undefined" && MECH_TIPS[mc]) || "");
  return t ? tipOn(h("small", { class: "dtag info", tabindex: "0" }, l), t) : h("small", { class: "dtag info" }, l);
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
  const v = transfer.v, { point } = v, host = HOST(), label = donorLabel(point?.donor_chrom ?? v.donor), spot = spotText(transfer), where = spot ? ` (${spot})` : "", say_ = [];
  const countsText = point?.donor != null
    ? ([v.chimeric && `${number(v.chimeric)} split`, v.hybrid && `${number(v.hybrid)} hybrid`].filter(Boolean).join(", ") || `${number(v.fragments)} frags`)
    : `${number(v.chimeric)} split, ${number(v.hybrid)} hybrid`;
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
  const brief = s => s.replace(/\s*\([^)]*(?:need|expect|position|embedded|verify|under|or <30)[^)]*\)|\s*—\s*(?:join not|check shared).*/g, "").trim();
  const bal = evidenceBalance(transfer), agItems = bal.againstItems;
  const neutRow = !agItems.length ? bal.rows.find(r => !r.forText && !r.againstText && r.note) : null;
  const chips = agItems.length
    ? [h("span", { class: "ev-lbl" }, `Against (${number(agItems.length)}):`),
      ...agItems.map(it => tipOn(h("button", { class: `ev-chip ${it.block ? "bad" : "warn"}`, type: "button", onclick: showWhy }, it.block ? "✕ " : "⚠ ", brief(it.text)), () => [it.label, it.text]))]
    : [h("span", { class: "ev-chip ok" }, "✓ No issues found"),
      neutRow?.id === "structure" && /Only one end/.test(neutRow.note) ? tipOn(h("span", { class: "ev-chip neut", tabindex: "0" }, "1 end only · neutral"), () => [neutRow.label, neutRow.note]) : null];
  return h("div", { class: `verdict t${v.tier}` }, tipOn(h("p", { class: "level" }, strength(v.tier), h("b", null, v.tier ? tierInfo(v.tier).label : "Not graded"), mechBadge(transfer)), () => tierTip(v.tier)),
    h("div", null, h("p", { class: "sentence" }, say_),
      v.tier ? h("p", { class: "ev-why" }, bold(`Why ${tierInfo(v.tier).label}: `), verdictWhy(transfer)) : null,
      h("div", { class: "ev-brief" },
        ...chips.filter(Boolean),
        h("button", { class: "link ev-more", type: "button", onclick: showWhy }, "Full breakdown ↓")),
      bal.tension && !v.held ? h("p", { class: `ev-alert${v.tier <= 2 ? " warn" : ""}` }, icon("warn"), h("span", null, bal.tension)) : null,
      h("p", { class: "rankline" }, `Rank #${number(v.place)}/${number(TRANSFERS.length)} · ${number(v.checks.passed)}/${number(v.checks.applicable)} checks · `, h("button", { class: "link", type: "button", onclick: showRank }, "How rank works"))));
}
function verdictWhy(t) {
  const v = t.v, hi = META.calling?.high_fragments ?? 5, lo = META.calling?.confident_split ?? 3;
  const f = v.point?.fragments ?? v.chimeric, sp = v.point?.split ?? v.chimeric, p = v.counted ?? v.hybrid, fp = resolveTeFp(t);
  if (v.tier === 1) return t.meth?.n_span >= 2 ? `${number(t.meth.n_span)} spanning long reads` : t.both_flanks ? `Both ends (${number(f)} frags, ${plural(p, "pair")}) + TSD & ${fp?.terminal === "polyA" ? "5'/3' ends" : `${fp?.terminal || "outer"} ends`} ✓` : `1 end (${number(f)} frags, ${plural(p, "pair")})`;
  if (v.tier === 2) return t.meth?.n_span === 1 ? "1-mol verified HiFi/duplex long read (6-gate)" : t.source === "assembled" && !(t.meth?.n_span >= 2) ? "Verified assembled contig — needs long reads to confirm" : !v.checks.resolved ? `Pairs only (${number(p)} spanning) — no split join` : t.both_flanks ? `Both ends (${number(f)} frags, ${plural(p, "pair")}) — needs TSD + ends or ≥2 long reads for Tier 1` : `1 end (${number(f)} frags, ${number(sp)} split, ${plural(p, "pair")}) — needs both ends + TSD or ≥2 long reads for Tier 1`;
  if (v.tier === 3) return v.held > 0 ? `Lowered from ${tierInfo(v.held).label} by gate below` : t.source === "assembled" && !(t.meth?.n_span >= 2) ? "Verified assembled contig — caps at Tier 3 until long reads confirm" : !v.checks.resolved ? `Pairs only (${number(p)} spanning) — needs a proven split join for Tier 2` : `Incomplete (${number(f)} frags, ${number(sp)} split, ${number(p)} pairs) — needs ≥${number(hi)} frags + ≥2 pairs or both ends for Tier 2`;
  if (v.tier === 4) return !v.significant ? `Clean call within random noise (E ≥ ${ALPHA})` : `Clean low support (${number(f)} frags, ${number(p)} pairs; needs ≥${number(lo)} frags or ≥${number(lo + 2)} pairs for Tier 3)`;
  const cs = HELD_CAUSES.filter(([code]) => v.engineCodes.includes(code)).map(([code]) => cautionWord(code));
  return `${v.held > 0 ? `Lowered from ${tierInfo(v.held).label} — ` : ""}Blocked by gate${cs.length ? ` (${listOf(cs, 3)})` : " below"}`;
}
// Open rank-explanation or evidence-breakdown fold and focus its summary
function showFold(id) {
  const box = $(id);
  if (!box) return;
  box.open = true;
  box.scrollIntoView({ block: "start" });
  box.querySelector("summary")?.focus({ preventScroll: true });
}
const showRank = () => showFold("rank");
const showWhy = () => showFold("why");
function sharedSamplesInline(tr) {
  const ids = unique([...(tr.v.rows ?? []).map(r => r.sample), ...(tr.v.samples ?? [])]);
  if (ids.length < 2) return null;
  const sh = ids.slice(0, ids.length <= 5 ? ids.length : 4), rest = ids.slice(sh.length);
  return h("div", { class: "ev-samples" }, "Seen in: ", ...sh.flatMap((id, i) => [i ? ", " : "", tipOn(h("a", { href: sampleHref(id) }, id), () => sampleHoverLines(id))]),
    rest.length ? [" ", tipOn(h("button", { class: "link ev-smore", type: "button", onclick: () => showFold("samples") }, `(+${number(rest.length)} more)`),
      () => [`${number(ids.length)} samples`, ...rest.slice(0, 15).map(id => `${id}${formatDepthX(id) ? ` (${formatDepthX(id)})` : ""}`), ...(rest.length > 15 ? [`…+${number(rest.length - 15)}`] : [])])] : null);
}
function evidenceBalanceTable(tr, bal = evidenceBalance(tr)) {
  const v = tr.v, ag = bal.againstCount > 0, sh = ["shared_junction", "recurs_like_repeat", "index_hop_veto"].some(c => v.flagCodes.includes(c));
  const rows = [...bal.rows].sort((a, b) => (Number(b.block) - Number(a.block)) || (Number(Boolean(b.againstText)) - Number(Boolean(a.againstText))));
  const mk = (c, ch) => h("span", { class: `ev-mk ${c}`, "aria-hidden": "true" }, ch);
  return h("div", { class: "ev-box" },
    bal.tension ? h("p", { class: `ev-alert${v.tier <= 2 ? " warn" : ""}` }, icon("warn"), h("span", null, bal.tension)) : null,
    h("div", { class: "tablewrap ev-wrap" }, h("table", { class: "ev-bal", "aria-label": "Evidence for and against this insertion" },
      h("thead", null, h("tr", null, h("th", { scope: "col" }, "Factor"), h("th", { scope: "col" }, `For (${number(bal.forCount)})`), ag ? h("th", { scope: "col" }, `Against (${number(bal.againstCount)})`) : null)),
      h("tbody", null, rows.map(r => h("tr", null, h("th", { scope: "row" }, r.label),
        h("td", { class: "ev-for" }, r.forText ? [mk("ok", "✓"), r.forText] : !r.againstText && r.note ? h("span", { class: "ev-neut" }, r.note) : h("span", { class: "ev-dash" }, "–")),
        ag ? h("td", { class: "ev-ag" }, r.againstText ? [mk("warn", "✕"), r.againstText, r.id === "stats" && sh ? sharedSamplesInline(tr) : null] : null) : null))))));
}

// ---------- The reads ----------

const READ_VIEWS = [["", "Across join"], ["human", "Host"], ["donor", "Donor"], ["table", "Table"]];
const readState = new Map(); // for each place: the rows of identical copies that were opened one by one, and whether all rows are drawn
// View-tab strip with horizontal scroll arrows on narrow screens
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
// Reads graph block (`at(view)` builds URLs; `key` keeps open state)
function readsBlock(r, { view = "", at, href, key, title, choice, genes, copies = false, weak = "" }) {
  const box = h("section", { class: "block reads", id: "reads", "aria-labelledby": "reads-title" }), st = readState.get(key) ?? { more: false, spread: new Set() }, host = h("div", { class: "graphhost" }), foot = h("div", { class: "graphfoot" }), hu = HOST();
  readState.set(key, st);
  box.append(h("header", null, h("h2", { id: "reads-title" }, title), choice ?? null,
    r.pairs.length ? viewStrip(READ_VIEWS.map(([nm, tx]) => { const el = h("a", { href: at(nm), "aria-current": nm === view ? "true" : undefined, "data-key": `view-${nm}` }, nm === "human" ? `${tx}: ${hu}` : nm === "donor" ? `${tx}: ${donorShortLabel(r.donor, 16)}` : tx); return nm === "human" ? tipOn(el, recipientHoverLines) : nm === "donor" ? tipOn(el, () => donorHoverLines(r.donor)) : el; })) : null), host, foot);
  if (!r.pairs.length) {
    const sf = frameOf(r);
    registerDraw(() => { if (!drawSketch(host, r)) host.replaceChildren(h("p", { class: "note" }, "No join or count to draw.")); }, box);
    foot.append(h("p", { class: "note" }, `Counts only (${number(LOCI.filter(l => l.detail?.length).length)}/${number(LOCI.length)} loci store reads)`), readsLegend(r, "sketch", { tsd: tsdOf(sf, r), terms: frameTerms(sf, r) }));
    return box;
  }
  const draw = () => {
    const fr = frameOf(r), items = mergeCopies(r.pairs, { spread: st.spread, every: copies });
    for (const i of items) i.weak = weakness(i, fr);
    const str = items.filter(i => !i.weak), fnt = items.filter(i => i.weak), fP = sum(fnt, "n"), open = weak === "show" ? true : weak === "hide" ? false : !str.length;
    const tbl = view === "table", { ranked, pairs } = planRows(items, { open, more: st.more, table: tbl }), dW = pairs.filter(i => i.weak).length;
    let lo = null;
    const band = { count: fP, rows: fnt.length, open, href: href({ weak: open ? "hide" : "show" }) };
    if (tbl) host.replaceChildren(pairTable(r, ranked));
    else if (view) drawPile(host, r, pairs, view, { genes: view === "human" ? genes ?? [] : contigOf(fr.joinDonor ?? r.donor)?.genes ?? [], whole: ranked });
    else ({ layout: lo } = drawAcross(host, r, pairs, ranked, { band, onSpread: nm => { st.spread.add(nm); readState.set(key, st); draw(); } }));
    const dist = new Set(r.pairs.map(p => p.key)).size, mrg = r.pairs.length - dist, stl = r.pairs.length - items.length;
    const cN = !mrg ? "" : stl === mrg ? "merged into ×N rows" : !stl ? "expanded one by one" : `${number(stl)} merged into ×N rows, ${number(mrg - stl)} expanded`;
    const sK = new Set(str.map(i => i.key)).size, sCh = new Set(str.filter(i => i.group === "chimeric").map(i => i.key)).size, sO = sK - sCh, sD = Math.max(0, sum(str, "n") - sK), cT = sK + sD + fP;
    const segs = cT ? [["strong chimeric", sCh, "rs-chim"], ["strong hybrid/other", sO, "rs-hyb"], ["PCR copies", sD, "rs-dup"], ["weak pairs", fP, "rs-weak"]].filter(([, n]) => n > 0) : [];
    const rsBar = segs.length ? tipOn(h("div", { class: "rs-bar", "aria-hidden": "true" }, segs.map(([, n, c]) => h("i", { class: c, style: { width: `${(n / cT * 100).toFixed(1)}%` } }))), () => ["Read-support composition", ...segs.map(([l, n]) => `${l}: ${number(n)} (${percent(n / cT)})`)]) : null;
    const cP = [
      tipOn(h("span", { tabindex: "0" }, bold(mrg > 0 || r.pairs.length > 1 ? `${number(dist)} distinct` : plural(dist, "read pair"))), [plural(r.pairs.length, "stored pair"), mrg > 0 ? `${plural(mrg, "identical PCR copy", "identical PCR copies")} ${cN}` : "All stored pairs are distinct"]),
      mrg > 0 ? tipQ(`${plural(mrg, "copy", "copies")}${!stl ? " (expanded)" : stl < mrg ? ` (${number(stl)} merged)` : ""}`, `Identical PCR copies ${cN}. ${stl ? "Click ×N or Expand copies to show each." : "Click Merge copies to collapse."}`) : null,
      !str.length ? "0 strong" : null,
      fP ? (tbl ? tipQ(plural(fP, "weak read"), "Marked in the Weak reason column below.")
        : tipOn(h("a", { class: `weak-toggle${open ? " on" : ""}`, href: href({ weak: open ? "hide" : "show" }), "aria-expanded": String(open), "data-key": "weak" },
          `${plural(fP, "weak read")} ${open ? "shown · Hide" : "hidden · Show"}`), "Fits other places, <35 bp match, or off-join. Click to toggle.")) : null,
    ].filter(Boolean);
    host.prepend(...[h("p", { class: "rcount" }, cP.flatMap((p, i) => (i ? ["·", p] : [p]))), rsBar].filter(Boolean));
    const btns = [], dr = new Set(pairs), lf = ranked.filter(i => !dr.has(i));
    const lO = [...Object.keys(GROUPS).map(nm => [`${number(lf.filter(i => !i.weak && i.group === nm).length)} ${GROUPS[nm].many}`, lf.some(i => !i.weak && i.group === nm)]), [`${number(lf.filter(i => i.weak).length)} weak`, lf.some(i => i.weak)]].filter(([, a]) => a).map(([tx]) => tx);
    if (pairs.length < ranked.length) btns.push(h("button", { class: "btn", type: "button", onclick: () => { st.more = true; draw(); } }, r.kept < r.crossing ? `Show ${number(ranked.length)} kept` : `Show all ${number(ranked.length)} rows`));
    if (mrg > 0 || copies) btns.push(h("a", { class: "btn", href: href({ copies: copies ? "" : "1" }), "aria-pressed": String(copies), "data-key": "copies" }, copies ? "Merge copies" : "Expand copies"));
    const mP = [lO.length ? `Not shown: ${lO.join(", ")}` : null, r.kept < r.crossing ? tipOn(h("span", { class: "tipq", tabindex: "0" }, `${number(r.kept)}/${number(r.crossing)} stored`), "Per-locus cap keeps join-spanning reads first; numbers below count all pairs.") : null,
      r.others.length ? `Also matches ${listOf(r.others.map(donorLabel), 3)}${r.pairs.some(p => p.donor.some(x => x[5])) ? " (each match names its sequence)" : "; the results do not say which"}` : null].filter(Boolean);
    foot.replaceChildren(...[btns.length ? h("div", { class: "row" }, btns) : null, tbl ? null : readsLegend(r, view, { weak: dW > 0, farOther: Boolean(lo?.farOther), farAway: Boolean(lo?.farAway), farPast: Boolean(lo?.farPast), farGuess: Boolean(lo?.farGuess), farHuman: Boolean(lo && (lo.farL || lo.farR)), copies: mrg > 0 && !copies, pale: lo && lo.x.middle1 > lo.x.middle0 && !lo.whole, tsd: lo?.tsd ?? null, terms: lo?.terms ?? null }),
      mP.length ? h("p", { class: "note" }, mP.flatMap((p, i) => (i ? [" · ", p] : [p]))) : null].filter(Boolean));
  };
  registerDraw(draw, box);
  return box;
}
function readsLegend(r, view, { weak = false, farOther = false, farAway = false, farPast = false, farGuess = false, farHuman = false, copies = false, pale = false, tsd = null, terms = null } = {}) {
  const hu = HOST(), lbl = donorLabel(r.donor), it = (mk, tx, tp) => h("li", null, mk, tp ? tipOn(h("span", { class: "tipq", tabindex: "0" }, tx), tp) : h("span", null, tx)), sm = nm => { const svg = s("svg", { class: "key", width: 34, height: 12, "aria-hidden": "true" }); readBar(svg, { x0: 1, x1: 33, y: 6, bar: 11, genome: nm, fill: arrows(svg, 12, 11)(true) }); return svg; };
  const tl = [terms?.left, terms?.right].filter(Boolean);
  return h("ul", { class: "legend keys", "aria-label": "Key to the graph" },
    it(sm("human"), hu), it(sm("donor"), donorShortLabel(r.donor, 18)), it(h("i", { class: "k mates" }), "pair link"),
    view === "sketch" ? null : it(h("i", { class: "k rest" }), "unmapped"), it(h("i", { class: "k join" }), "join"),
    tsd ? it(h("i", { class: `k tsd${tsd.match === false ? " warn" : ""}` }), `TSD (${number(tsd.bp)} bp)`, () => tsdTip(tsd, r.chr)) : null,
    tl.some(t => t.atEnd) ? it(h("i", { class: "k term-ok" }), termLbl(tl[0].terminal), "Join hits within 15 bp of outer terminus") : null,
    tl.some(t => !t.atEnd) ? it(h("i", { class: "k term-warn" }), "internal break", "Join breaks >15 bp inside element") : null,
    pale ? it(h("i", { class: "k pale" }), "unseen body") : null,
    farAway || farPast || farOther ? it(h("i", { class: "k far" }), `${donorShortLabel(r.donor, 14)} off-scale`, `A match on ${farOther && !farAway && !farPast ? "another donor sequence" : lbl}: ${[farOther ? "homologous donor contig" : "", farAway ? "away from join" : "", farPast ? `past the ${farGuess ? "estimated " : ""}insertion end` : ""].filter(Boolean).join(", or ")}`) : null,
    farHuman ? it(h("i", { class: "k far" }), `${r.chr}: >${number(REACH)} bp`, `A match on ${r.chr} reaches more than ${number(REACH)} bases from the join`) : null,
    view === "human" || view === "donor" ? it(h("i", { class: `k mate ${view === "human" ? "donor" : "human"}` }), `mate on ${view === "human" ? donorShortLabel(r.donor, 14) : hu}`) : null,
    copies ? it(h("i", { class: "k copies" }, "×N"), "copies", "Click ×N to expand identical PCR copies") : null,
    r.longReads?.length ? it(h("i", { class: "k cpg" }), "5mC CpG", "Single-molecule mammalian 5mC methylation decile ticks (0–9)") : null,
    weak ? it(h("i", { class: "k unsure" }), "weak", "Faint bars are weak evidence") : null);
}

// ---------- What stands behind the folds ----------

function evidenceVisuals(tr, bal) {
  const v = tr.v, sn = v.detail.pairs, res = v.checks.resolved, X = 148, W = 304, els = [];
  let y = 14, cx = X;
  els.push(s("text", { x: 138, y: 26, "text-anchor": "end", class: "strong" }, "Evidence summary"));
  const tot = Math.max(1, bal.forCount + bal.neutralCount + bal.againstCount);
  for (const [col, n, lbl] of [["var(--ok)", bal.forCount, "For"], ["var(--line-2)", bal.neutralCount, "Neutral"], ["var(--warn)", bal.againstCount, "Against"]]) {
    if (!n) continue;
    const sw = (n / tot) * W;
    els.push(tipOn(s("rect", { x: cx.toFixed(1), y: 14, width: Math.max(2, sw).toFixed(1), height: 16, rx: 3, fill: col }), `${lbl}: ${number(n)}`));
    cx += sw;
  }
  const bL = `${bal.forCount} for · ${bal.againstCount} against${bal.neutralCount ? ` · ${bal.neutralCount} neutral` : ""}`;
  els.push(s("text", { x: 464, y: 26, class: "num" }, bL));
  y += 38;
  const bRow = (lb, val, mx, thr, tL, ok, vL) => {
    const bw = clamp(mx > 0 ? (val / mx) * W : 0, 0, W), tx = X + clamp(mx > 0 ? (thr / mx) * W : 0, 0, W);
    const tA = tx - X < 20 ? "start" : X + W - tx < 20 ? "end" : "middle", tX = tA === "start" ? X : tA === "end" ? 452 : tx;
    els.push(s("text", { x: 138, y: y + 12, "text-anchor": "end" }, lb), s("rect", { x: X, y: y + 2, width: W, height: 12, rx: 3, fill: "var(--tint)" }),
      s("rect", { x: X, y: y + 2, width: bw.toFixed(1), height: 12, rx: 3, fill: ok ? "var(--ok)" : "var(--warn)" }),
      s("line", { x1: tx.toFixed(1), x2: tx.toFixed(1), y1: y - 1, y2: y + 15, stroke: "var(--ink-2)", "stroke-width": 1.5, "stroke-dasharray": "3 2" }),
      s("text", { x: tX.toFixed(1), y: y - 5, "text-anchor": tA, class: "ev-thr" }, tL), s("text", { x: 464, y: y + 12, class: "num" }, vL));
    y += 36;
  };
  if (res && v.point?.reach) { const [hr, dr] = v.point.reach, mx = Math.max(120, hr, dr); bRow("Host reach", hr, mx, REACH_MIN, "35 bp", hr >= REACH_MIN, `${number(hr)} bp`); bRow("Donor reach", dr, mx, REACH_MIN, "35 bp", dr >= REACH_MIN, `${number(dr)} bp`); }
  else if (!res && sn?.hParts >= 3) { bRow("Double-clipped mates", sn.dClip / sn.hParts, 1, 0.5, "50%", sn.dClip < 0.5 * sn.hParts, `${number(sn.dClip)}/${number(sn.hParts)} (${Math.round(sn.dClip / sn.hParts * 100)}%)`); if (sn.stored > 0) bRow("Pairs ≥35 bp both", sn.longPairs / sn.stored, 1, 0.01, ">0", sn.longPairs > 0, `${number(sn.longPairs)}/${number(sn.stored)}`); }
  if (v.fragments > 0) { const sh = v.chimeric / v.fragments; bRow("Split-read share", sh, 1, SPLIT_SHARE, "10%", sh >= SPLIT_SHARE, shareText(sh)); }
  if (tr.log10_e != null) { const sep = Math.max(0, -tr.log10_e), thr = Math.max(0, -Math.log10(ALPHA)), mx = Math.max(20, thr * 4, Math.min(60, sep)); bRow("Noise separation", Math.min(sep, mx), mx, thr, `α=${ALPHA}`, v.significant, tr.chance ? tidyChance(tr.chance) : chanceWords(tr.log10_e)); }
  return s("svg", { class: "chart ev-svg", viewBox: `0 0 680 ${y - 6}`, role: "img", "aria-label": `Evidence summary bars: ${bL}` }, els);
}
function tierCriteriaList(transfer, bal) {
  const v = transfer.v, info = tierInfo(v.tier), codes = new Set(v.flagCodes), items = [];
  const add = (st, head, body) => items.push(h("li", null, h("span", { class: `ev-mk ${st === "pass" ? "ok" : st === "fail" ? "warn" : "neut"}`, "aria-hidden": "true" }, st === "pass" ? "✓" : st === "fail" ? "✕" : "·"), h("span", null, bold(`${head}: `), body)));
  if (!PROVEN_BY_ENGINE) { add("neut", info.label, info.rule ? `${upper(info.rule)}.` : "Legacy run rules."); return h("ul", { class: "ev-rules" }, items); }
  const hf = META.calling?.high_fragments ?? 5, cs = META.calling?.confident_split ?? 3, p = v.point, r = p?.reach, res = v.checks.resolved, pairs = v.counted ?? v.hybrid, fr = p?.fragments ?? 0, sp = p?.split ?? 0;
  const rOk = res && !codes.has("short_overhang") && (!r || Math.min(...r) >= REACH_MIN), dOk = !codes.has("donor_absent"), fp = resolveTeFp(transfer), nS = transfer.meth?.n_span ?? 0;
  if (v.tier === 1) {
    add(nS >= 2 ? "pass" : "neut", "Long reads", `≥2 spanning (${number(nS)})`);
    add(rOk && transfer.both_flanks && pairs >= 1 && fp?.termini_ok && fp?.tsd_match ? "pass" : "neut", "Canonical scar", `Both ends (≥2 split each, ≥${number(cs)}f, ≥1p) + TSD & outer ends`);
    add((rOk || nS >= 2) && dOk && !bal.blocking ? "pass" : "fail", "Gates", dOk && !bal.blocking ? `≥35 bp overhang, donor present, clean${r ? ` (${number(r[0])}/${number(r[1])} bp)` : ""}` : "see failing rows above");
  } else if (v.tier === 2) {
    add(rOk && transfer.both_flanks && fr >= cs && pairs >= 1 ? "pass" : "neut", "Dual-end", `Both ends (≥2 split each, ≥${number(cs)}f, ≥1p; here ${number(fr)}f, ${number(pairs)}p)`);
    add(rOk && fr >= hf && sp >= 2 && pairs >= 2 ? "pass" : "neut", "Single-end", `≥${number(hf)}f (≥2 split) + ≥2p (here ${number(fr)}f, ${number(sp)}s, ${number(pairs)}p)`);
    add(nS === 1 ? "pass" : "neut", "1-mol LR", `Verified HiFi/duplex (${number(nS)})`);
    add(dOk && !bal.blocking ? "pass" : "fail", "Gates", dOk && !bal.blocking ? "Clean (needs TSD+ends or ≥2 LR for Tier 1)" : "failed — see above");
  } else if (v.tier === 3) {
    add(rOk && fr >= cs && sp >= 2 ? "pass" : "neut", "Split-only", `≥${number(cs)}f (≥2 split; here ${number(fr)}f, ${number(pairs)}p)`);
    add(pairs >= cs + 2 && !bal.doubleClipped ? "pass" : "neut", "Pairs-only", `≥${number(cs + 2)} counted pairs (${number(pairs)}p)`);
    add(transfer.source === "assembled" && !codes.has("contig_unverified") ? "pass" : "neut", "Assembled", "Verified contig (≥5f, 2 ends, ≥0.90 cons., DB hit)");
  } else if (v.tier === 4) {
    add(v.significant ? "pass" : "fail", "Clean low", v.significant ? `Below Tier 3 (<${number(cs)}f & <${number(cs + 2)}p)` : `Within chance (E ≥ ${ALPHA})`);
  } else {
    add("fail", "Blocked", `${v.held ? `Lowered from ${tierInfo(v.held).label} — ` : ""}failed hard gate or proof floor`);
  }
  return h("ul", { class: "ev-rules" }, items);
}
function whyInside(transfer) {
  const v = transfer.v, bal = evidenceBalance(transfer), words = tidyChance(transfer.chance ?? (transfer.log10_e != null ? chanceWords(transfer.log10_e) : "")), noise = v.rows.map(row => BY_SAMPLE.get(row.sample)?.alone).filter(value => value != null), info = tierInfo(v.tier);
  const notes = v.why.filter(text => !/^unrelated fragments/.test(text));
  return h("div", { class: "stack-s why-full" },
    h("h3", null, "Evidence summary & proof thresholds"),
    evidenceVisuals(transfer, bal),
    h("h3", null, "For & against breakdown"),
    evidenceBalanceTable(transfer, bal),
    h("h3", null, `What ${info.label} requires`),
    tierCriteriaList(transfer, bal),
    h("h3", null, "Engine notes & chance test"),
    notes.length ? h("ul", { class: "ev-bullets" }, notes.map(text => h("li", null, withDonorLinks(tidyChance(text), transfer)))) : null,
    words ? facts([
      { label: "By chance", value: words, note: v.significant ? `below α = ${ALPHA}` : `within chance (α = ${ALPHA})` },
      noise.length ? { label: "Sample noise", value: noise.length > 1 ? `${number(least(noise))}–${number(top(noise))}` : number(noise[0]), note: "stray donor fragments" } : null,
    ]) : null,
    h("p", null, h("a", { href: address("help", { part: "m-tiers" }) }, "Full methods & tier rules →")));
}
// How this insertion's place in the list is made: each check with what it found, the cautions that failures add, and the order
function rankInside(transfer) {
  const v = transfer.v, { rows, bonusRow: bonus, cautions } = v.detail, mark = state => (state === "pass" ? h("span", { class: "check yes" }, icon("check"), h("span", { class: "sr" }, "yes")) : state === "fail" ? h("span", { class: "check no" }, icon("x"), h("span", { class: "sr" }, "no")) : h("span", { class: "check na" }, "–", h("span", { class: "sr" }, "does not apply")));
  const list = [...rows, ...(bonus ? [bonus] : [])], held = count(HELD_ALL);
  const links = [
    h("a", { href: address("help", { part: "m-chk" }) }, "Full ranking rules (Methods) →"),
    held ? tally(HELD_ALL, n => `Show ${number(n)} held-back ${n === 1 ? "call" : "calls"}`) : null,
  ].filter(Boolean).flatMap((el, i) => (i ? [" · ", el] : [el]));
  return h("div", { class: "stack-s" },
    facts([
      { label: "Check rank", value: `#${number(v.place)} / ${number(TRANSFERS.length)}`, note: "default list order" },
      { label: "Engine rank", value: `#${number(v.rank)}`, note: v.tier ? `${tierInfo(v.tier).label}${v.held ? ` (held from ${tierInfo(v.held).label})` : ""}` : "not graded" },
      { label: "Checks", value: `${number(v.checks.passed)} / ${number(v.checks.applicable)} passed`, note: `${number(v.checks.failed)} failed · n/a excluded` },
      { label: "Sort factors", value: `${v.checks.reads ? "Reads stored" : "Counts only"} · ${v.checks.resolved ? "Exact join" : "Pairs only"}`, note: `${plural(v.fragments, "fragment")}${v.checks.bonus ? " · LTR end" : ""}${v.held ? " · held back" : ""}` },
    ]),
    h("div", { class: "tablewrap" }, h("table", { "aria-label": "The checks of this insertion" }, h("thead", null, h("tr", null, ["", "Check", "What it found"].map(text => h("th", { scope: "col" }, text)))),
      h("tbody", null, list.map(row => h("tr", null, h("td", null, mark(row.state)), h("td", null, row.label), h("td", null, row.value || "")))))),
    cautions.length ? h("ul", { class: "plain" }, cautions.map(flag => h("li", null, icon("warn"), " ", flag.text))) : null,
    h("p", { class: "small" }, links));
}
function joinsTable(joins, chr, donor, transfer) {
  if (!joins.length) return h("p", null, "No join was found: no read crosses between the genomes, and too few reads are cut short at one base. The read pairs still point at this place.");
  const overlap = join => (join.microhomology == null ? "–" : join.microhomology > 0 ? plural(Math.round(join.microhomology), "base") : join.microhomology < 0 ? `none; ${plural(Math.round(-join.microhomology), "extra base")}` : "none");
  const heads = [[`${upper(HOST())} lies`], [`Base on ${HOST()}`], [`Base on the donor`], ["Donor runs"], ["Chimeric fragments", 1], ["Cut short here", 1], ["Fragments in all", 1], ["Longest match, human / donor", 1], [term("overlap", "Shared bases")], ["Gene"]];
  return h("div", { class: "tablewrap" }, h("table", { "aria-label": "The joins found at this place" }, h("thead", null, h("tr", null, heads.map(([label, right]) => h("th", { scope: "col", class: right ? "r" : "" }, label)))),
    h("tbody", null, joins.map(join => h("tr", null, h("td", null, join.flank === "L" ? "to the left" : "to the right"), h("td", null, hTip(place(chr, join.recipient), () => chrHoverLines(chr))),
      h("td", null, join.donor != null ? tipOn(h("a", { href: donorHref(join.donor_chrom ?? donor, { at: join.donor, site: transfer?.id }) }, donorPlace(join, donor)), () => donorHoverLines(join.donor_chrom ?? donor)) : h("span", { class: "muted" }, "not known")),
      h("td", null, join.orientation === "+" ? "forward" : join.orientation === "-" ? "reversed" : "not known"), h("td", { class: "r" }, number(join.split)), h("td", { class: "r" }, number(join.clipped)), h("td", { class: "r" }, number(join.fragments)),
      h("td", { class: "r" }, join.reach ? `${number(join.reach[0])} / ${number(join.reach[1])}` : "–"), h("td", null, overlap(join)), h("td", null, join.genes ? [geneListTips(geneNames(join.genes), 4), join.where ? `, ${WHERE[join.where] ?? join.where}` : ""] : join.where ? WHERE[join.where] ?? join.where : "–"))))));
}
function samplesTable(transfer, at) {
  return sortableTable([
    { key: "sample", label: "Sample", render: r => tipOn(h("a", { href: sampleHref(r.sample) }, r.sample), () => sampleHoverLines(r.sample)), value: r => r.sample },
    ...(HAS_DEPTH ? [{ key: "depth", label: "Depth", numeric: true, render: r => formatDepthX(r.sample) || "–", value: r => SAMPLE_DEPTH.get(r.sample)?.x ?? -1 }] : []),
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
  return h("div", { class: "stack-s" }, holder, host, h("p", { class: "note" }, models.length ? `${transfer.v.genes.length ? "" : "Intergenic: nearest gene each side. "}Boxes = exons · line = intron · arrows = strand` : "No gene within 100 kb."));
}
function donorInside(transfer) {
  const { left, right, stretch, towards, contig } = joinsOf(transfer), host = h("div"), label = contig?.label ?? DONOR.name;
  if (stretch?.kind === "rough") { // where the reads really match, when they are kept: a single stray match far away does not count for all that lies between
    const pairs = transfer.v.samples.flatMap(sample => readsOf(transfer, sample).pairs), groups = matchGroups(pairs.some(pair => pair.sure) ? pairs.filter(pair => pair.sure) : pairs, contig?.name);
    if (groups.length) stretch.boxes = groups.map(group => [group.from, group.to]);
  }
  const pins = [left, right].filter(join => join?.donor != null).map(join => ({ pos: join.donor, flank: join.flank, towards: towards(join), label: number(join.donor) }));
  registerDraw(() => donorTrack(host, { pins, stretch, lanes: 3, contig }), host);
  const note = stretch?.kind === "wrap" ? `Spans circular end→1 of ${label} (ends shaded; inner gap unknown)`
    : stretch?.kind === "rough" ? `Shaded: read matches on ${label} (full span unknown)` : stretch ? `Shaded: inserted ${label} stretch${genesInStretch(stretch, contig).length ? ` (${listOf(genesInStretch(stretch, contig).map(gene => gene.name))})` : ""}` : "";
  return h("div", { class: "stack-s" }, host, note ? h("p", { class: "note" }, note) : null, h("p", null, h("a", { href: donorHref(contig?.name ?? transfer.v.donor, { at: left?.donor ?? right?.donor, site: transfer.id }) }, `${label}: all its genes, joins and bases`)));
}
function nearbyInside(transfer, near) {
  const spot = (DOC?.hotspots ?? []).find(each => each.transfers?.includes(transfer.id));
  return h("div", { class: "stack-s" }, h("ul", { class: "plain" }, near.slice(0, 12).map(other => h("li", null, tipOn(h("a", { href: insertionHref(other) }, `${donorShortLabel(other.v.donor, 28)} at ${other.v.locusText}`), () => insertionTip(other)), `, ${distance(Math.abs(other.v.at - transfer.v.at))} away, ${tierWord(other.v.tier)}, ${plural(other.v.nsamples, "sample")}`))),
    near.length > 12 ? h("p", null, `and ${number(near.length - 12)} more.`) : null,
    spot ? h("p", null, "This stretch is a ", term("hotspot", "hotspot"), ": ", insertionTally({ region: `${spot.chr}:${spot.start}-${spot.stop}`, tier: "all" }), ` of ${plural(spot.n_samples, "sample")} within ${distance(spot.stop - spot.start)}.`) : null);
}

// ---------- The page ----------

// Previous/next stepper and jump menu within the originating list
function stepper(transfer) {
  let order = shownOrder.get("insertions") ?? [];
  if (!order.includes(transfer)) { order = select({}); lastList = { filter: tidy({}), href: listHref({}) }; }
  if (!order.includes(transfer)) { const filter = { tier: String(transfer.v.tier || "all") }; order = select(filter); lastList = { filter: tidy(filter), href: listHref(filter) }; }
  shownOrder.set("insertions", order);
  const at = order.indexOf(transfer), step = (offset, label, key) => { const other = order[at + offset]; return h("a", { class: "btn", href: other ? insertionHref(other) : undefined, "aria-disabled": other ? undefined : "true", "data-key": `step${offset}`, "aria-label": `${label} insertion (key ${key})`, title: `${label} (${key})` }, offset < 0 ? icon("left") : null, label, offset > 0 ? icon("right") : null); };
  const from = clamp(at - 60, 0, Math.max(0, order.length - 120)), near = order.slice(from, from + 120);
  const jump = h("select", { "aria-label": "Jump to another insertion of the list", "data-key": "jump", onchange: event => goTo(insertionHref(BY_ID.get(Number(event.target.value)))) }, near.map(each => h("option", { value: each.id, selected: each === transfer }, `${each.id} · ${MULTI ? `${donorShortLabel(each.v.donor, 14)} · ` : ""}${each.v.point ? "join at " : "about "}${each.v.locusText}`)));
  jump.value = String(transfer.id);
  return h("div", { class: "stepper" }, h("a", { class: "back", href: lastList.href, "data-count": order.length === count(lastList.filter) ? order.length : undefined, "data-list": "insertions" }, icon("left"), `List (${number(order.length)})`),
    h("div", { class: "steps" }, h("span", { class: "muted" }, `${number(at + 1)} of ${number(order.length)}`), step(-1, "Prev", "k"), jump, step(1, "Next", "j")));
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
  if(len>0)svg.append(T(156,81,rev?`${number(len)} bp ←`:"1","te-scale","start"),T(584,81,rev?"1":`${number(len)} bp`,"te-scale","end"));
  const pxL=sc&&l?.donor!=null?clamp(mx(l.donor),156,584):156,pxR=sc&&r?.donor!=null?clamp(mx(r.donor),156,584):584,cl=pxR-pxL<185;
  for(const[px,ok,k,j]of[[pxL,fp.left_at_end,"L",l],[pxR,fp.right_at_end,"R",r]]){const col=ok===true?"var(--ok)":ok===false?"var(--warn)":"var(--ink-3)",x_=Math.round(px),lx=Math.round(cl?(k==="L"?clamp(px-10,155,545):clamp(px+10,195,585)):clamp(px,78,662));svg.append(tipOn(s("g",{class:"te-pin-g"},s("line",{x1:x_,x2:x_,y1:28,y2:84,stroke:col,class:ok==null?"te-pin u":"te-pin"}),s("circle",{cx:x_,cy:28,r:5,fill:ok==null?"var(--bg)":col,stroke:col,class:"te-pin"}),cl?s("line",{x1:x_,x2:k==="L"?lx+4:lx-4,y1:84,y2:93,stroke:col}):null,T(lx,97,wOf(k,ok,j),"te-end-lbl",cl?(k==="L"?"end":"start"):"middle",col)),()=>teWhy(ok,k==="L"?"left":"right",t,j,len).join(" — ")));}
  const ex=expBp(fp.expected_tsd),sp=obs>0&&l?.recipient!=null&&r?.recipient!=null?` · ${chr?`${chr}:`:""}${number(Math.min(l.recipient,r.recipient))}–${number(Math.max(l.recipient,r.recipient))}`:"";
  svg.append(T(370,118,`${obs!=null?`TSD: ${obs<0?`${number(-obs)} bp del`:`${obs} bp`}${fp.tsd_seq?` (${fp.tsd_seq})`:""}${fp.tsd_match?" ✓":fp.tsd_match===false?" (outside)":""}`:"TSD: needs both ends"}${ex?` · expected ${ex} bp${fp.expected_motif?` ${fp.expected_motif}`:""}`:""}${sp}`,"te-tsd-lbl"));
  let kx=82;
  for(const[sh,col,tx,tp]of[["r","var(--human)",upper(HOST())],["r",tC,"TSD (duplicated host)"],["r","var(--donor)","Inserted span"],["d","var(--ok)","Terminus","≤15 bp of tip"],["d","var(--warn)","Internal",">15 bp inside"],["o","var(--ink-3)","Unresolved","No split read"]]){const g=s("g",tp?{class:"te-key-g"}:{},sh==="r"?R(kx,133,10,8,"",1.5,col):s("circle",{cx:kx+4,cy:137,r:3.5,fill:sh==="o"?"var(--bg)":col,stroke:col,"stroke-width":1.5}),T(kx+14,140.5,tx,"te-key","start"));svg.append(tp?tipOn(g,tp):g);kx+=22+tx.length*5.6;}
  return svg;
}

function methCard(meth) {
  if (!meth) return null;
  const tag = meth.cgi_masked ? ["CGI-masked", "muted"] : meth.ok === true ? ["Concordant (5mC ✓)", "ok"] : meth.ok === false ? ["Discordant (5mC ✕)", "warn"] : ["Insufficient CpG", "muted"];
  const bar = (lbl, pct, cls) => h("div", { class: "meth-row" }, h("span", { class: "meth-lbl" }, lbl), h("span", { class: "meth-track", "aria-hidden": "true" }, pct != null ? h("i", { class: cls, style: { width: `${clamp(pct, 0, 100).toFixed(1)}%` } }) : null), h("span", { class: "meth-val" }, pct != null ? `${fixed(pct, 1)}%` : "n/a"));
  return block("Long-read 5mC methylation", { id: "meth-card", hint: [h("small", { class: `dtag ${tag[1]}` }, tag[0]), ` · ${number(meth.n_cpg ?? 0)} CpG · ${number(meth.n_span ?? 0)} spanning (${number(meth.n_duplex ?? 0)} duplex, ${number(meth.n_simplex_q20 ?? 0)} Q20+)`] },
    h("div", { class: "meth-bars", role: "img", "aria-label": `5mC methylation: host ${meth.host_pct ?? "n/a"}%, insert ${meth.ins_pct ?? "n/a"}%` },
      bar("Host flanks", meth.host_pct, "human"), bar("Inserted DNA", meth.ins_pct, "donor")));
}
function assemblyCard(transfer) {
  const asm = transfer.assembly;
  if (transfer.source !== "assembled" && !asm) return null;
  const cls = asm?.classification, seq = asm?.contig_seq || "", fasta = seq ? `>wallaby_${transfer.id}_${transfer.chr}_${transfer.start}\n${seq}` : "";
  return block("Ref-free assembled contig", { id: "assembly-card", hint: cls?.top_hit ? `MMseqs2: ${cls.top_hit}` : "Unclassified overhang contig", actions: fasta ? h("button", { class: "btn quiet", type: "button", onclick: () => copyText(fasta, "Contig FASTA copied") }, icon("copy"), "Copy FASTA") : null },
    facts([
      asm?.assembly_mode ? { label: "Assembly mode", value: String(asm.assembly_mode).replaceAll("_", " "), note: asm.merged ? "merged" : "flank stubs" } : null,
      asm?.contig_len ? { label: "Contig length", value: `${number(asm.contig_len)} bp` } : null,
      asm?.tsd_bp != null ? { label: "TSD / overhang", value: asm.tsd_bp < 0 ? `${number(-asm.tsd_bp)} bp del` : `${number(asm.tsd_bp)} bp` } : null,
      asm?.max_depth ? { label: "Depth / consensus", value: `${number(asm.max_depth)}×`, note: [asm.mean_agreement != null ? `${Math.round(asm.mean_agreement * 100)}% agreement` : "", asm.low_complexity ? "low complexity" : ""].filter(Boolean).join(" · ") } : null,
      cls?.top_hit ? { label: "Top match", value: cls.top_hit, note: `${cls.source ?? "mmseqs2"}${cls.pident != null ? ` · ${fixed(cls.pident, 1)}% id` : ""}${cls.tstart != null && cls.tend != null ? ` · ${number(cls.tstart)}–${number(cls.tend)}` : ""}` } : { label: "Classification", value: "Novel / unclassified" },
      cls?.evalue != null ? { label: "E-value / bits", value: Number(cls.evalue).toExponential(1), note: cls.bits != null ? `${number(cls.bits)} bits` : "" } : null,
    ]),
    seq ? h("pre", { class: "asm-seq" }, seq) : null);
}

let xoD,xoR;
function otherOrganismsFold(tr){
  if(xoD!==DOC){xoD=DOC;xoR=new Map();for(const t of TRANSFERS)for(const k in t.viruses)if(k!==t.v.donor)(xoR.get(k)??xoR.set(k,[]).get(k)).push(t);}
  const v=tr.v,f=v.donors.filter(d=>d[0]!==v.donor),my=new Set(v.samples),so=a=>[...a].sort((x,y)=>y.v.samples.some(z=>my.has(z))-x.v.samples.some(z=>my.has(z))||(x.v.tier||9)-(y.v.tier||9)||y.v.fragments-x.v.fragments),rv=so((xoR.get(v.donor)??[]).filter(o=>o!==tr));
  if(!f.length&&!rv.length)return null;
  const lk=(o,x)=>tipOn(h("a",{href:insertionHref(o)},`#${o.id}${x?` · ${donorShortLabel(o.v.donor,20)}`:""} (${o.chr}${!x&&o.v.genes[0]?` · ${o.v.genes[0]}`:""}, T${o.v.tier||"?"})`),()=>insertionTip(o));
  return fold("Also matches other organisms",()=>{
    const sn=new Set(),rs=f.slice(0,12).map(([nm,fr])=>{const c=CONTIG.get(nm),ins=so((byDonor.get(nm)??[]).filter(o=>o!==tr)),sh=ins.slice(0,3);sh.forEach(o=>sn.add(o.id));return[h("span",null,kindDot(c?.kind),tipOn(h("a",{href:donorHref(nm)},donorCommonName(nm)),()=>donorHoverLines(nm))),kindName(c?.kind??"donor"),fr,ins.length?h("div",{class:"xo-links"},sh.map(o=>lk(o)),ins.length>3?h("a",{href:listHref({donor:[nm],tier:"all"})},`All ${number(ins.length)} →`):null):h("span",{class:"muted"},"None")];}),rx=rv.filter(o=>!sn.has(o.id));
    return h("div",{class:"stack-s"},f.length?[h("h3",null,"Reads also match"),tableFrom({head:["Organism","Category","Frags","Insertions"],rows:rs,note:f.length>12?`Top 12 of ${number(f.length)}.`:""})]:null,rx.length?[h("h3",null,`Also matched by (${donorShortLabel(v.donor,24)})`),h("div",{class:"xo-links"},rx.slice(0,6).map(o=>lk(o,1)),rx.length>6?h("span",{class:"muted"},`+${rx.length-6} more`):null)]:null);
  },{id:"donors-here",hint:[f.length&&plural(f.length,"other"),rv.length&&`${rv.length} reverse`].filter(Boolean).join(" · "),open:true});
}

function viewInsertion(route) {
  const transfer = BY_ID.get(Number(route.args[0]));
  if (!transfer) return notFound("There is no such insertion", `These results have no insertion with the locus ID ${route.args[0] ?? ""}.`, h("a", { href: listHref({}) }, "All putative insertions"), "insertions");
  const v = transfer.v, label = donorLabel(v.donor), shortLabel = donorShortLabel(v.donor, 40), root = h("div", { class: "stack" });
  const keeps = row => v.loci.some(locus => locus.sample === row.sample && locus.detail?.length);
  const sample = v.samples.includes(route.query.get("sample")) ? route.query.get("sample") : (v.rows.find(keeps) ?? v.rows[0])?.sample ?? v.samples[0] ?? "";
  const view = READ_VIEWS.some(([name]) => name === route.query.get("view")) ? route.query.get("view") : "", at = more => insertionHref(transfer, { sample: route.query.get("sample"), view, copies: route.query.get("copies"), weak: route.query.get("weak"), ...more });
  lastInsertion = transfer.id;
  const tag = readsStatusTag(transfer), exTags = extraTags(transfer), sampleDepth = sample ? formatDepthX(sample) : "";
  root.append(stepper(transfer),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, MULTI ? kindDot(CONTIG.get(v.donor)?.kind) : null, hTip(shortLabel, () => donorHoverLines(v.donor)), " in ", v.genes.length ? [tipOn(h("a", { class: "h-tip", href: geneHref(v.genes[0], { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, v.genes[0]), () => geneHoverLines(v.genes[0])), ", "] : null, hTip(transfer.chr, () => chrHoverLines(transfer.chr)), watch.has(transfer) ? h("span", { class: "star", title: "On your watchlist" }, icon("star")) : null),
      h("p", { class: "sub" }, [donorCommonName(v.donor) !== shortLabel ? hTip(donorCommonName(v.donor), () => donorHoverLines(v.donor)) : null, `Putative insertion ${transfer.id}`, sample ? [tipOn(h("a", { class: "h-tip", href: sampleHref(sample) }, sample), () => sampleHoverLines(sample)), sampleDepth ? ` (${sampleDepth})` : ""] : null].filter(Boolean).flatMap((p, i) => (i ? [" · ", p] : [p])), HAS_SAMPLE_GROUPS && sample ? [" ", sampleGroupTag(BY_SAMPLE.get(sample))] : null, sample ? [" ", sampleModalityTag(sample), " ", sampleContextTag(sample)] : null, tag || exTags.length ? [" ", tag, ...exTags] : null)),
    verdict(transfer));
  if (META.note) root.append(notice("warn", h("p", null, META.note)));

  // the reads, first and largest
  const reads = readsOf(transfer, sample), several = v.rows.length > 1;
  const choice = several ? menu("Sample", v.rows.map(row => ({ text: `${row.sample}: ${plural(row.fragments, "fragment")}${keeps(row) ? "" : ", counts only"}`, href: at({ sample: row.sample }), current: row.sample === sample })), { key: "reads-sample" }) : null;
  root.append(readsBlock(reads, { view, at: name => at({ view: name }), href: at, copies: route.query.get("copies") === "1", weak: route.query.get("weak") ?? "", key: `${transfer.id} ${sample}`, title: several ? "The reads in" : ["The reads in ", hTip(sample, () => sampleHoverLines(sample)), sampleDepth ? ` (${sampleDepth})` : ""], choice, genes: transfer.gene_models ?? [] }));

  // the numbers, in the owner's words
  const { left, right } = joinsOf(transfer), joinAt = [left, right].filter(Boolean), sureText = v.sure != null ? `, ${v.sure === v.fragments ? "all" : number(v.sure)} fit only here` : "";
  const fwd = v.donors.filter(([n]) => n !== v.donor);
  root.append(block("Numbers", { id: "numbers", actions: h("button", { class: "btn quiet", type: "button", title: `Copy ${igvLocus(transfer)} for IGV`, onclick: () => copyText(igvLocus(transfer), "Copied for IGV") }, icon("copy"), "Copy IGV") }, facts([
    { label: "Locus", value: hTip(region(transfer.chr, transfer.start, transfer.stop), () => chrHoverLines(transfer.chr)), note: `${number(transfer.stop - transfer.start + 1)} bp span` },
    { label: "Crossing pairs", term: "crossing", value: number(v.crossing), note: `${plural(v.fragments, "fragment")}${sureText}; ${plural(v.reads, "read")} on ${HOST()}` },
    { label: "Chimeric", term: "chimeric", value: number(v.chimeric), note: "split read through join" },
    { label: "Hybrid", term: "hybrid", value: number(v.hybrid), note: "one mate on each genome" },
    { label: "Host join", term: "join", value: joinAt.length ? joinAt.map(join => number(join.recipient)).join(" and ") : "not known", note: joinAt.length ? transfer.chr : "" },
    { label: "Donor join", value: joinAt.some(join => join.donor != null) ? joinAt.filter(join => join.donor != null).map(join => number(join.donor)).join(" and ") : "not known", note: v.orientation ? [v.orientation === "+" ? "forward (" : "reversed (", hTip(shortLabel, () => donorHoverLines(v.donor)), ")"] : "direction unknown" },
    ANNOTATED ? { label: "Gene", value: v.genes.length ? h("span", null, v.genes.slice(0, 3).flatMap((g, i) => [i ? ", " : "", tipOn(h("a", { href: geneHref(g, { tier: MAIN?.includes(v.tier) ? "" : "all" }) }, g), () => geneHoverLines(g))]), v.genes.length > 3 ? ` +${number(v.genes.length - 3)} more` : null) : "none", note: v.genes.length ? WHERE[v.where] ?? v.where : spotText(transfer) } : null,
    SAMPLES.length > 1 ? { label: "Samples", value: `${number(v.nsamples)} / ${number(SAMPLES.length)}` } : null,
    fwd.length ? { label: "Also matches", value: h("span", null, fwd.slice(0, 2).map(([d]) => donorShortLabel(d, 18)).join(", "), " ", h("button", { class: "link", type: "button", onclick: () => showFold("donors-here") }, fwd.length > 2 ? `+${fwd.length - 2} ↓` : "↓")) } : null,
    transfer.outside_known_human_te ? { label: "Repeat context", value: "Outside human TEs", note: "No RepeatMasker TE within 500 bp" }
      : transfer.human_repeat ? { label: "Repeat context", value: `${transfer.human_repeat.inside ? "Inside" : `${number(transfer.human_repeat.distance)} bp from`} ${transfer.human_repeat.family}`, note: transfer.human_repeat.name } : null,
    transfer.source === "assembled" ? { label: "Source", value: "Ref-free assembled", note: transfer.assembly?.classification?.top_hit ? `MMseqs2/k-mer: ${transfer.assembly.classification.top_hit}` : "Unclassified contig" } : null,
    transfer.meth ? { label: "Long reads / 5mC", value: `${number(transfer.meth.n_span ?? 0)} span (${number(transfer.meth.n_duplex ?? 0)} duplex, ${number(transfer.meth.n_simplex_q20 ?? 0)} Q20+)`, note: transfer.meth.cgi_masked ? `CGI-masked · ${number(transfer.meth.n_cpg ?? 0)} CpG` : `5mC host ${transfer.meth.host_pct ?? "–"}% vs ins ${transfer.meth.ins_pct ?? "–"}% · ${number(transfer.meth.n_cpg ?? 0)} CpG${transfer.meth.ok === true ? " ✓" : transfer.meth.ok === false ? " (discordant)" : ""}` } : null,
    transfer.hic?.cis_confirmed ? { label: "Orthogonal proof", value: "cis Hi-C confirmed", note: `cis ${number(transfer.hic.cis_contacts)} vs trans ${number(transfer.hic.trans_contacts)} (${transfer.hic.ratio}×)` } : null,
  ])));
  const mCard = methCard(transfer.meth);
  if (mCard) root.append(mCard);
  const aCard = assemblyCard(transfer);
  if (aCard) root.append(aCard);

  // supporting sections below the reads graph, expanded by default
  const near = (BY_CHR.get(transfer.chr) ?? []).filter(other => other !== transfer && Math.abs(other.v.at - v.at) <= 50_000).sort((a, b) => a.v.tier - b.v.tier || Math.abs(a.v.at - v.at) - Math.abs(b.v.at - v.at));
  const teFp=resolveTeFp(transfer),teLen=CONTIG.get(v.donor)?.length||0,tePart=teFp?.termini_ok===false&&teFp.left_at_end!=null&&teFp.right_at_end!=null&&teFp.left_at_end!==teFp.right_at_end;
  const teHint=teFp?(tePart?"1 end matched, 1 internal":String(teFp.verdict||"").replaceAll("_"," ")):"",extraNotes=(teFp?.notes??[]).map(n=>teFp?.terminal==="polyA"?n.replace(/TIR\/LTR terminus/g,"5'/3' end"):n).filter(n=>!/^Join lies inside/.test(n));
  const oFold=(t,fn,o)=>fold(t,fn,{...o,open:true});
  const teFold=teFp?oFold("Mechanistic fingerprint (TSD & termini)",()=>{
    const lO=teFp.left_at_end,rO=teFp.right_at_end,ob=teFp.observed_tsd_bp,ex=expBp(teFp.expected_tsd),un=lO==null||rO==null,t=teFp.terminal;
    const [lc,lt,lm]=/^canonical_/.test(teFp.verdict??"")?["ok","Full scar","Both tips + TSD matched."]:teFp.termini_ok?["ok","End matched",`≤15 bp of tip${ob==null?"; need other end for TSD.":"."}`]:tePart?["warn","1 end, 1 internal","One tip; other >15 bp inside."]:lO===false||rO===false?["warn","Internal break",`>15 bp inside body${un?"; unresolved = no split read yet, no TSD.":"."}`]:t==="none"?["muted","No TE ends","No TIR/LTR/polyA."]:["muted","Unresolved","No split read yet; TSD unknown."];
    const br=(ok,s_,j)=>{const [a,b]=teWhy(ok,s_,t,j,teLen);return[bold(a),` — ${b}`];},rw=(k,x)=>h("tr",null,h("th",{scope:"row"},k),h("td",null,x));
    return h("div",{class:"stack-s"},h("p",{class:"te-lead"},h("small",{class:`dtag ${lc}`},lt),lm),teFingerprintDiagram(teFp,{left,right,length:teLen,chr:transfer.chr,orientation:left?.orientation??right?.orientation??v.orientation}),
      h("div",{class:"tablewrap"},h("table",{class:"te-rows"},h("tbody",null,rw("Element",[bold(`${teFp.family} (${teFp.class})`)," ",h("small",{class:`dtag ${teFp.vector_risk?"warn":"muted"}`},teFp.vector_risk?"Vector risk":"No vector risk")]),rw("Left (L)",br(lO,"left",left)),rw("Right (R)",br(rO,"right",right)),
        rw("TSD",[bold(ob==null?"Needs both ends":`${ob<0?`${number(-ob)} bp del`:`${ob} bp`}${teFp.tsd_seq?` (${teFp.tsd_seq})`:""}${teFp.tsd_match?" ✓":""}`),ex?` · expected ${ex} bp${teFp.expected_motif?` ${teFp.expected_motif}`:""}`:""]),extraNotes.length?rw("Notes",extraNotes.join(" ")):null))));
  },{id:"te-fp",hint:teHint}):null;
  const bal = evidenceBalance(transfer);
  root.append(h("div", { class: "folds" },
    teFold,
    otherOrganismsFold(transfer),
    oFold(`Why is it ${v.tier ? tierWord(v.tier) : "listed"}?`, () => whyInside(transfer), { id: "why", hint: `${number(bal.forCount)} for · ${number(bal.againstCount)} against · charts, table & rules` }),
    oFold("How this rank is made", () => rankInside(transfer), { id: "rank", hint: `${v.checks.passed} of ${v.checks.applicable} checks passed`, counted: true }),
    oFold("Joins", () => h("div", { class: "stack-s" }, joinsTable(v.joins, transfer.chr, v.donor, transfer), several || reads.joins.length > v.joins.length ? h("div", null, h("h3", null, `As seen in ${sample}`), joinsTable(reads.joins.slice(0, 9), transfer.chr, v.donor, transfer), reads.joins.length > 9 ? h("p", { class: "note" }, `The 9 best supported of ${number(reads.joins.length)}.`) : null) : null), { id: "joins", hint: plural(v.joins.length, "join") }),
    several || SAMPLES.length > 1 ? oFold("Samples", () => samplesTable(transfer, name => at({ sample: name })), { id: "samples", hint: `${number(v.nsamples)} of ${number(SAMPLES.length)}` }) : null,
    ANNOTATED || transfer.gene_models?.length ? oFold("Nearby genes", () => genesInside(transfer), { id: "genes", hint: spotText(transfer) }) : null,
    CONTIGS.length ? oFold(`Where on ${shortLabel}`, () => donorInside(transfer), { id: "donor", hint: v.joinText ? v.joinText.split(":").at(-1) : "" }) : null,
    near.length ? oFold("Nearby insertions", () => nearbyInside(transfer, near), { id: "near", hint: `${number(near.length)} within 50 kb` }) : null));
  return finish(`${shortLabel} in ${v.name}, insertion ${transfer.id}`, root, "reads");
}
let lastInsertion = null; // the insertion that "Reads" in the top bar goes back to

// Non-insertion locus (reads fit multiple places)
function viewPlace(route) {
  const locus = BY_KEY.get(route.args[0]);
  if (!locus) return notFound("There is no such place", "", h("a", { href: placesHref({}) }, "All excluded sites"), "insertions");
  const transfer = BY_LOCUS_KEY.get(locus.key), root = h("div", { class: "stack" }), view = READ_VIEWS.some(([name]) => name === route.query.get("view")) ? route.query.get("view") : "";
  const reads = readsFrom([locus], { donor: transfer?.v.donor ?? donorOfLocus(locus) }), shortLabel = donorShortLabel(reads.donor, 40);
  root.append(h("div", { class: "stepper" }, h("a", { class: "back", href: placesHref({}) }, icon("left"), "All excluded sites")),
    h("div", { class: "title" }, h("h1", { id: "view-title", tabindex: "-1" }, hTip(shortLabel, () => donorHoverLines(reads.donor)), " reads at ", hTip(region(locus.chr, locus.start, locus.stop), () => chrHoverLines(locus.chr))),
      h("p", { class: "sub" }, "In ", tipOn(h("a", { class: "h-tip", href: sampleHref(locus.sample) }, locus.sample), () => sampleHoverLines(locus.sample)), locus.genes ? [", in ", geneListTips(geneNames(locus.genes), 4)] : locus.nearest ? [", near ", hTip(locus.nearest, () => geneHoverLines(locus.nearest, { link: false }))] : null)),
    transfer ? h("p", null, h("a", { href: insertionHref(transfer) }, `This place is part of insertion ${transfer.id}`)) : h("p", { class: "sentence" }, `Excluded: reads align to multiple ${HOST()} loci.`),
    readsBlock(reads, { view, at: name => address(`place/${encodeURIComponent(locus.key)}`, { view: name, copies: route.query.get("copies"), weak: route.query.get("weak") }), href: more => address(`place/${encodeURIComponent(locus.key)}`, { view, copies: route.query.get("copies"), weak: route.query.get("weak"), ...more }),
      copies: route.query.get("copies") === "1", weak: route.query.get("weak") ?? "", key: locus.key, title: ["The reads in ", hTip(locus.sample, () => sampleHoverLines(locus.sample))] }),
    block("Numbers", { id: "numbers" }, facts([
      { label: "Crossing pairs", term: "crossing", value: number(locus.pairs), note: plural(locus.fragments, "distinct fragment") }, { label: "Fit only here", term: "sure", value: number(locus.unique) },
      { label: "Chimeric reads", term: "chimeric", value: number(locus.split) }, { label: "Hybrid pairs", term: "hybrid", value: number(locus.discordant) }, { label: "By chance", term: "chance", value: chanceWords(locus.log10_e) }])),
    h("div", { class: "folds" }, fold("Joins", () => joinsTable((locus.breakpoints ?? []).slice(0, 9), locus.chr, reads.donor), { id: "joins", hint: plural(locus.breakpoints?.length ?? 0, "join"), open: true })));
  return finish(`Place ${locus.chr}:${number(locus.start)}`, root, "insertions");
}
