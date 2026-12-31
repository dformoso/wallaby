// 48-run: how the run went: the machine over time, the schedule of jobs, settings, versions, time by step, failures.

const GUTTER = 52, EDGE = 12, RUN_WINDOW_S = 86400;
let liveHistory = [], liveControl = null;
const MOMENTS = [1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 14400, 28800];
const RUN_TZ = "Australia/Sydney";
const tzParts = (ep, o) => new Intl.DateTimeFormat("en-AU", { timeZone: RUN_TZ, hourCycle: "h23", ...o }).formatToParts(new Date(ep * 1000));
const partVal = (ps, k) => ps.find(p => p.type === k)?.value ?? "";
const tzOffsetSec = ep => {
  const ps = tzParts(ep, { year: "numeric", month: "2-digit", day: "2-digit", hour: "2-digit", minute: "2-digit", second: "2-digit" });
  return Math.round(Date.UTC(+partVal(ps, "year"), +partVal(ps, "month") - 1, +partVal(ps, "day"), +partVal(ps, "hour"), +partVal(ps, "minute"), +partVal(ps, "second")) / 1000 - Math.floor(ep));
};
const tzLabel = ep => partVal(tzParts(ep, { timeZoneName: "short" }), "timeZoneName") || "AEST";
const wallDayKey = ep => {
  const ps = tzParts(ep, { year: "numeric", month: "2-digit", day: "2-digit" });
  return `${partVal(ps, "year")}-${partVal(ps, "month")}-${partVal(ps, "day")}`;
};
const wallClock = (ep, { withSec = false, withDate = false } = {}) => {
  const ps = tzParts(ep, { ...(withDate ? { day: "numeric", month: "short" } : {}), hour: "2-digit", minute: "2-digit", ...(withSec ? { second: "2-digit" } : {}) });
  const hm = `${partVal(ps, "hour")}:${partVal(ps, "minute")}${withSec ? `:${partVal(ps, "second")}` : ""}`;
  return withDate ? `${partVal(ps, "day")} ${partVal(ps, "month")} ${hm}` : hm;
};
function runStartEpoch(readings) {
  if (finite(readings?._startEpoch)) return readings._startEpoch;
  if (typeof liveStarted !== "undefined" && finite(liveStarted)) return liveStarted;
  if (finite(RUN.started)) return RUN.started;
  const gen = META.generated ? Date.parse(META.generated) / 1000 : NaN;
  const lastBase = RUN.telemetry?.at(-1)?.t ?? RUN.usage?.seconds ?? readings?.at(-1)?.t;
  return finite(gen) && finite(lastBase) ? gen - lastBase : null;
}
// Moments of a run, at most one per 90 pixels
function stepOf(end, pixels) {
  const cap = Math.max(1, pixels / 90);
  let step = MOMENTS.find(size => end / size <= cap) ?? MOMENTS.at(-1);
  while (end / step > cap) step *= 2;
  return step;
}
function moments(end, pixels) {
  const step = stepOf(end, pixels), found = [];
  for (let moment = 0; moment <= end; moment += step) found.push(moment);
  return found;
}
function axisMoments(startEpoch, end, pixels) {
  if (startEpoch == null) return { step: null, ticks: moments(end, pixels) };
  const step = stepOf(end, pixels), off = tzOffsetSec(startEpoch), first = Math.ceil((startEpoch + off) / step) * step - off - startEpoch, ticks = [];
  for (let m = first; m <= end; m += step) if (m >= 0) ticks.push(m);
  return { step, ticks: ticks.length ? ticks : [0, end] };
}
function seriesStep(readings) {
  const s = readings?.length >= 2 ? readings : (RUN.telemetry ?? []);
  const k = s.length ? `${s.length}|${s[0].t}|${s.at(-1).t}` : "";
  if (k && seriesStep._k === k) return seriesStep._v;
  const d = [];
  for (let i = 1; i < s.length; i++) if (s[i].t > s[i - 1].t) d.push(s[i].t - s[i - 1].t);
  const v = d.length ? Math.max(5, d.sort((a, b) => a - b)[Math.floor((d.length - 1) * 0.75)] || 5) : 5;
  seriesStep._k = k; seriesStep._v = v;
  return v;
}

function overlayDisk(o) {
  const rd = addonsOf()?.runtime_disk;
  if (!rd || !o.length || o.some(r => finite(r?.disk_used_gb))) return o;
  const se = finite(o._startEpoch) ? o._startEpoch : runStartEpoch(o), tag = a => { if (o._startEpoch != null) a._startEpoch = o._startEpoch; if (o._jobOffset != null) a._jobOffset = o._jobOffset; return a; };
  const ps = Array.isArray(rd.series) && se != null ? rd.series.filter(p => Array.isArray(p) && finite(p[0]) && finite(p[1])).sort((a, b) => a[0] - b[0]) : [];
  if (ps.length) {
    let j = 0, ch = 0;
    const m = o.map(r => { const e = se + r.t; while (j + 1 < ps.length && Math.abs(ps[j + 1][0] - e) <= Math.abs(ps[j][0] - e)) j++; return Math.abs(ps[j][0] - e) <= 300 ? (ch = 1, { ...r, disk_used_gb: ps[j][1] }) : r; });
    if (ch) return tag(m);
  }
  if (finite(rd.used_gb) && (liveStages.size > 0 || META.finished === false) && (!finite(rd.ts) || se == null || Math.abs(rd.ts - se - o.at(-1).t) <= 300)) {
    const m = o.slice(); m[m.length - 1] = { ...m.at(-1), disk_used_gb: rd.used_gb }; return tag(m);
  }
  return o;
}

function effectiveRunReadings() {
  const h = liveHistory.length ? liveHistory : (RUN.history ?? []), base = RUN.telemetry ?? [];
  if (h.length) {
    const st = typeof liveStarted !== "undefined" && finite(liveStarted) ? liveStarted : finite(RUN.started) ? RUN.started : null, pts = h.filter(r => finite(r?.ep));
    if (st != null) {
      let last = pts.at(-1)?.ep ?? -Infinity;
      for (const r of (liveTelemetry.length ? liveTelemetry : base)) if (finite(r?.t)) { const ep = +(st + r.t).toFixed(1); if (ep > last + 0.5) { pts.push({ ...r, ep }); last = ep; } }
    }
    if (pts.length) {
      pts.sort((a, b) => a.ep - b.ep);
      const ws = Math.max(pts[0].ep, pts.at(-1).ep - RUN_WINDOW_S), out = pts.filter(r => r.ep >= ws).map(r => ({ ...r, t: Math.max(0, +(r.ep - ws).toFixed(1)) }));
      out._startEpoch = ws; out._jobOffset = st != null ? Math.max(0, +(st - ws).toFixed(1)) : 0;
      return overlayDisk(out);
    }
  }
  const lb = base.at(-1)?.t ?? -1, ex = liveTelemetry.filter(r => finite(r?.t) && r.t > lb + 0.5);
  return overlayDisk(ex.length ? [...base, ...ex] : base);
}

const maxFin = a => { let m = -Infinity, ok = 0; for (const x of a) if (finite(x) && x > m) { m = x; ok = 1; } return ok ? m : null; };
function effectiveRunUsage(r) {
  const u = RUN.usage ?? {};
  if (!r.length) return u;
  const lastT = r.at(-1).t, t0 = r[0].t, lastOf = f => r.map(x => x[f]).filter(finite).at(-1), dn = lastOf("down_mbps"), dk = lastOf("disk_used_gb");
  const avgW = (rows, ws, fn, b, bw = 0) => {
    let v0 = finite(b) ? b : null, same = 1, s = v0 != null ? v0 * bw : 0, tw = v0 != null ? bw : 0;
    for (let i = 0; i < rows.length; i++) { const v = fn(rows[i]); if (finite(v)) { if (v0 == null) v0 = v; else if (v !== v0) same = 0; s += v * ws[i]; tw += ws[i]; } }
    return tw > 0 ? (same ? v0 : s / tw) : null;
  };
  const dts = a => { const w = a.map((x, i) => (i ? Math.max(0, x.t - a[i - 1].t) : 1)); if (a.length > 1) w[0] = seriesStep(a); return w; };
  const over90 = x => (finite(x.cpu) ? +(x.cpu > 90) : null), pk = (a, f) => maxFin(a.map(x => x[f])), p95 = a => { if (!a.length) return null; const s = [...a].sort((x, y) => x - y), p = 0.95 * (s.length - 1), lo = Math.floor(p), hi = Math.min(s.length - 1, lo + 1); return s[lo] + (s[hi] - s[lo]) * (p - lo); };
  if (!r._jobOffset && u.seconds != null && u.cpu_mean != null) {
    const be = t0 + u.seconds, bw = Math.max(0, u.seconds), ex = r.filter(x => finite(x.t) && x.t > be + 0.5);
    let p = be; const ew = ex.map(x => { const d = Math.max(0, x.t - p); p = x.t; return d; }), o = { ...u };
    if (ex.length) {
      o.seconds = Math.max(u.seconds, lastT - t0);
      o.cpu_mean = avgW(ex, ew, x => x.cpu, u.cpu_mean, bw);
      o.cpu_over_90_share = avgW(ex, ew, over90, u.cpu_over_90_share, bw);
      const cs = r.map(x => x.cpu).filter(finite); if (cs.length) { const cp = p95(cs); o.cpu_p95 = u.cpu_p95 != null ? Math.max(u.cpu_p95, cp) : cp; }
      for (const [k, f] of [["memory_peak_gb", "memory_gb"], ["read_mb_peak", "read_mb_s"], ["write_mb_peak", "write_mb_s"], ["gpu_peak", "gpu"], ["gpu_memory_peak_gb", "gpu_memory_gb"], ["disk_used_peak_gb", "disk_used_gb"]]) { const m = maxFin([u[k], ...ex.map(x => x[f])]); if (m != null) o[k] = m; }
      const g = avgW(ex, ew, x => x.gpu, u.gpu_mean, bw); if (g != null) o.gpu_mean = g;
      if (u.memory_mean_gb != null) o.memory_mean_gb = avgW(ex, ew, x => x.memory_gb, u.memory_mean_gb, bw);
    }
    const rw = dts(r);
    if (o.memory_mean_gb == null) { const mm = avgW(r, rw, x => x.memory_gb); if (mm != null) o.memory_mean_gb = mm; }
    for (const [f, mk, pkK, nk, cur] of [["down_mbps", "down_mbps_mean", "down_mbps_peak", "down_mbps_now", dn], ["disk_used_gb", "disk_used_mean_gb", "disk_used_peak_gb", "disk_used_now_gb", dk]]) {
      if (u[mk] != null) { if (ex.length) o[mk] = avgW(ex, ew, x => x[f], u[mk], bw); const m = maxFin([u[pkK], ...ex.map(x => x[f])]); if (m != null) o[pkK] = m; }
      else if (cur != null) { o[mk] = avgW(r, rw, x => x[f]); o[pkK] = pk(r, f); }
      if (cur != null) o[nk] = cur;
    }
    return o;
  }
  const rw = dts(r), cs = r.map(x => x.cpu).filter(finite), gm = avgW(r, rw, x => x.gpu), gp = pk(r, "gpu"), gmp = pk(r, "gpu_memory_gb");
  return { ...u, seconds: Math.max(0, lastT - t0), cpu_mean: avgW(r, rw, x => x.cpu), cpu_over_90_share: avgW(r, rw, over90),
    cpu_p95: p95(cs),
    memory_mean_gb: avgW(r, rw, x => x.memory_gb), memory_peak_gb: pk(r, "memory_gb"), read_mb_peak: pk(r, "read_mb_s"), write_mb_peak: pk(r, "write_mb_s"),
    ...(gm != null ? { gpu_mean: gm, gpu_peak: gp } : {}), ...(gmp != null ? { gpu_memory_peak_gb: gmp } : {}),
    ...(dk != null ? { disk_used_now_gb: dk, disk_used_mean_gb: avgW(r, rw, x => x.disk_used_gb), disk_used_peak_gb: pk(r, "disk_used_gb") } : {}),
    ...(dn != null ? { down_mbps_now: dn, down_mbps_mean: avgW(r, rw, x => x.down_mbps), down_mbps_peak: pk(r, "down_mbps") } : {}) };
}

function effectiveRunJobs(readings) {
  const off = finite(readings?._jobOffset) ? readings._jobOffset : 0, hasLive = liveStages.size > 0;
  const base = (RUN.jobs ?? []).map(j => {
    const c = { ...j, start: (j.start ?? 0) + off, end: (j.end ?? 0) + off };
    if (hasLive) delete c.live;
    return c;
  });
  if (hasLive && readings.length) {
    const nowT = readings.at(-1).t;
    liveActivityItems().active.forEach((it, order) => {
      const k = STAGE_TO_JOB[it.stage];
      if (!k) return;
      const patch = { live: true, liveOrder: order, stage: it.stage, note: it.note, pct: it.pct, label: it.label, stageLine: it.stageLine, tipLines: it.tipLines };
      const m = base.findLast(j => j.sample === it.name && jobKind(j) === k);
      if (m) { Object.assign(m, patch); m.end = Math.max(m.end ?? 0, nowT); return; }
      const start = clamp(off + (finite(it.since) ? it.since : 0), 0, nowT);
      base.push({ job: k, sample: it.name, start, end: Math.max(nowT, start + 1), threads: k === "download" ? 0 : (RUN.scan_threads || 1), ...patch });
    });
  }
  return base.filter(j => !(!j.live && jobKind(j) === "download" && (j.end - j.start) < 5));
}

let runLive = null;
const kids = n => n.childNodes ?? n.children ?? [];
const runSub = (u, live) => {
  const srN = SAMPLES.filter(s => !isLrSample(s)).length, lrN = SAMPLES.length - srN;
  const cnt = !SAMPLES.length ? "No samples" : lrN > 0 ? `${plural(SAMPLES.length, "sample")} (${number(srN)} WGS + ${number(lrN)} LR)` : plural(SAMPLES.length, "sample");
  return `${cnt}${u.seconds != null ? ` · ${duration(u.seconds)}` : ""}${RUN.threads ? ` · ${RUN.threads} threads` : ""}${live ? " · live" : ""}`;
};
function patchFacts(o, n) {
  const a = o.children ?? [], b = n.children ?? [];
  if (a.length === b.length && [...a].every((r, i) => r.children?.[0]?.textContent === b[i].children?.[0]?.textContent)) {
    for (let i = 0; i < a.length; i++) if (a[i].children?.[1] && b[i].children?.[1]) a[i].children[1].replaceChildren(...kids(b[i].children[1]));
  } else o.replaceChildren(...kids(n));
}
function jobsBlock(jobs) {
  if (!jobs.length) return [null, ""];
  const ks = unique(jobs.map(jobKind)).map(k => { const l = jobs.filter(j => jobKind(j) === k); return { kind: k, count: l.length, total: sum(l, j => j.end - j.start), most: top(l.map(j => j.end - j.start)) }; });
  return [block("Jobs by kind", { id: "jobs", hint: [`${plural(jobs.length, "job")} · `, tipQ("downloads", "Downloads use 0 CPU threads (network-bound) and are drawn lighter.")] }, sortableTable([
    { key: "kind", label: "Job", render: r => JOBS[r.kind]?.[0] ?? r.kind, value: r => r.kind },
    { key: "count", label: "Count", numeric: true, render: r => number(r.count), value: r => r.count },
    { key: "total", label: "Total", numeric: true, render: r => duration(r.total), value: r => r.total },
    { key: "most", label: "Longest", numeric: true, render: r => duration(r.most), value: r => r.most },
  ], ks, { initial: { key: "total", descending: true }, limit: 20, label: "Jobs by kind", id: "jobs-table" })), ks.map(k => `${k.kind}:${k.count}:${duration(k.total)}:${duration(k.most)}`).join("|")];
}
function datasetProgressBlock() {
  const { active, failed } = liveActivityItems();
  const shown = [...failed, ...active].slice(0, 24);
  if (!shown.length) return null;
  const items = shown.map(it => {
    const track = h(it.ind ? "div.ds-prog-track.ind" : "div.ds-prog-track", { role: "progressbar", ...(it.hasPct ? { "aria-valuenow": String(Math.round(it.pct)), "aria-valuemin": "0", "aria-valuemax": "100" } : {}), "aria-label": `${it.name}: ${it.hasPct ? `${Math.round(it.pct)}% ` : ""}${stageWord(it.stage)}` },
      h("i", { style: { width: `${clamp(it.fillPct, 0, 100).toFixed(1)}%`, background: it.col } }),
      h("span.ds-prog-pct", it.label));
    return tipOn(h("a.ds-prog-row", { href: it.href }, track), it.tipLines);
  });
  return block("Active sample progress", { id: "dataset-progress", hint: "Hover or click any bar for sample ID, modality & stage" }, h("div.ds-prog-grid", items));
}
function updateRunLive() {
  if (!runLive || runLive.root.isConnected === false) return false;
  const r = effectiveRunReadings(), u = effectiveRunUsage(r), j = effectiveRunJobs(r);
  if (!r.length || !runLive.charts) return false;
  if (runLive.sub) runLive.sub.textContent = runSub(u, (liveTelemetry.length > 0 || liveHistory.length > 0) && (r.length > (RUN.telemetry?.length ?? 0) || Boolean(r._jobOffset)));
  patchFacts(runLive.tiles, usageTiles(r, u));
  runLive.charts.update(r, j, u);
  if (runLive.progHost) {
    const pb = datasetProgressBlock();
    runLive.progHost.hidden = !pb;
    runLive.progHost.replaceChildren(...(pb ? [pb] : []));
  }
  const np = cohortPaceBlock(u, r);
  if (Boolean(runLive.pace) !== Boolean(np)) return false;
  if (runLive.pace) { const dl = p => p.querySelector?.("dl.facts") ?? p.children?.find?.(n => n.tag === "dl"); patchFacts(dl(runLive.pace), dl(np)); }
  const [nj, sig] = jobsBlock(j);
  if (Boolean(runLive.jobs) !== Boolean(nj)) return false;
  if (runLive.jobs && sig !== runLive.sig) { runLive.jobs.replaceChildren(...kids(nj)); runLive.sig = sig; }
  return true;
}

function addonsBlock(data) {
  if (!data) return null;
  const lr = data.longread ?? {}, ar = data.archive ?? {}, en = data.enriched ?? {}, uni = Boolean(lr.unified || SAMPLES.some(isLrSample));
  const lrPct = lr.target ? ` (${fixed(clamp((lr.done ?? 0) / lr.target * 100, 0, 100), 1)}%)` : "";
  const disk = ar.disk_total_gb ? `${fixed(ar.cram_gb ?? 0, 1)} / ${number(ar.disk_total_gb)} GB` : `${fixed(ar.cram_gb ?? 0, 1)} GB`;
  const isHttp = location.protocol === "http:" || location.protocol === "https:", pth = String(location.pathname ?? "");
  const isEnr = Boolean(META.enriched || /\/out_enriched(\/|$)/.test(pth));
  const enHref = isHttp && /\/out(\/|$)/.test(pth) ? "../out_enriched/" : "";
  const liveHref = isHttp && /\/out_enriched(\/|$)/.test(pth) ? "../out/" : "";
  const hint = joinDot(isEnr ? "Offline-enriched snapshot" : "", !uni ? (lr.running ? "Long-read active" : lr.target && lr.done >= lr.target ? "Long-read done" : "Long-read idle") : "", ar.watcher_running ? "archive watcher active" : "watcher idle");
  const act = isEnr ? (liveHref ? h("a.btn.quiet", { href: liveHref }, "Open live report →") : null) : (en.ready && enHref ? h("a.btn.quiet", { href: enHref }, "Open enriched report →") : null);
  return block(uni ? "Saved archives & offline screening" : "Long-read & offline add-ons", { id: "addons", hint, actions: act },
    facts([
      !uni ? { label: "Long-read cohort", value: `${number(lr.done ?? 0)} / ${number(lr.target ?? 0)}`, note: `${number(lr.hifi ?? 0)} HiFi · ${number(lr.ont ?? 0)} ONT${lrPct}` } : null,
      !uni && lr.note ? { label: "Long-read activity", value: short(lr.note, 48), note: lr.roi_bams ? `${number(lr.roi_bams)} target-locus BAMs` : "" } : null,
      { label: "Saved archives", value: `${number(ar.crams ?? 0)} files`, note: `${disk}${uni && lr.roi_bams ? ` · ${number(lr.roi_bams)} target BAMs` : ""}` },
      { label: "Offline screening", value: tipQ(`${number(ar.screened ?? 0)} archives`, `Background screen ${number(ar.sentinel ?? 0)} · Ref-free assembly ${number(ar.denovo ?? 0)} · Taxon ID ${number(ar.mmseqs ?? 0)}${ar.rescan_v4 ? ` · V4 rescan ${number(ar.rescan_v4)}` : ""}`) },
    ]));
}
function updateRunAddons() {
  if (!runLive?.addonsHost || runLive.root.isConnected === false) return false;
  const blk = addonsBlock(addonsOf());
  runLive.addonsHost.hidden = !blk;
  runLive.addonsHost.replaceChildren(...(blk ? [blk] : []));
  updateRunLive();
  return true;
}
function viewRun() {
  const root = h("div.stack"), readings = effectiveRunReadings(), used = effectiveRunUsage(readings), jobs = effectiveRunJobs(readings);
  const liveMore = (liveTelemetry.length > 0 || liveHistory.length > 0) && (readings.length > (RUN.telemetry?.length ?? 0) || Boolean(readings._jobOffset)), sub = h("span", runSub(used, liveMore)), head = pageHead("Run & machine", sub);
  root.append(head);
  const warn = notices();
  if (warn) root.append(warn);
  let tiles = null, charts = null;
  if (readings.length) { tiles = usageTiles(readings, used); charts = runCharts(readings, jobs, used); root.append(tiles, charts); }
  else root.append(empty("No machine readings", "Not recorded for this run."));
  const progHost = h("div"), pb = datasetProgressBlock();
  progHost.hidden = !pb;
  if (pb) progHost.append(pb);
  root.append(progHost);
  const pace = cohortPaceBlock(used, readings);
  if (pace) root.append(pace);
  const addonsHost = h("div"), ab = addonsBlock(addonsOf());
  addonsHost.hidden = !ab;
  if (ab) addonsHost.append(ab);
  root.append(addonsHost);
  root.append(runFacts());
  const steps = stepTimes();
  if (steps.length) {
    const totalStepSec = Math.max(1e-6, sum(steps, "total"));
    root.append(block("Time by step", { id: "steps", hint: tipQ("cumulative", "Summed across all samples.") }, sortableTable([
      { key: "step", label: "Step", render: row => row.step, value: row => row.step },
      { key: "samples", label: "Samples", numeric: true, render: row => number(row.count), value: row => row.count },
      { key: "mean", label: "Mean time", numeric: true, render: row => duration(row.mean), value: row => row.mean },
      { key: "total", label: "Total time", numeric: true, render: row => h("span.step-total", h("span.step-bar", { "aria-hidden": "true" }, h("i", { style: { width: `${Math.max(2, row.total / totalStepSec * 100).toFixed(1)}%` } })), duration(row.total)), value: row => row.total },
      { key: "cpu", label: "Processor time", numeric: true, render: row => (row.cpu ? duration(row.cpu) : "–"), value: row => row.cpu },
      { key: "memory", label: "Peak memory", numeric: true, render: row => (row.memory ? `${fixed(row.memory * 1048576 / 1e9)} GB` : "–"), value: row => row.memory },
    ], steps, { initial: { key: "total", descending: true }, limit: 30, label: "Time by step", id: "steps-table" })));
  }
  const [jb, sig] = jobsBlock(jobs);
  if (jb) root.append(jb);
  runLive = { root, sub, tiles, charts, progHost, pace, addonsHost, jobs: jb, sig };
  return finish("The run", root, "run");
}

function usageTiles(readings, used = RUN.usage ?? {}) {
  const lastFin = f => { for (let i = readings.length - 1; i >= 0; i--) if (finite(readings[i]?.[f])) return readings[i][f]; return null; };
  const threads = readings[0].cores?.length || RUN.threads, memory = RUN.memory_limit_gb ?? RUN.memory_gb ?? META.machine?.memory_gb;
  const activeDl = liveStages.size ? [...liveStages.values()].filter(v => v.stage === "reading").length : SAMPLES.filter(s => stageOf(s) === "reading").length;
  const isLive = liveStages.size > 0 || META.finished === false;
  const cpuNow = lastFin("cpu"), memNow = lastFin("memory_gb"), gpuNow = lastFin("gpu"), vramNow = lastFin("gpu_memory_gb");
  const readNow = lastFin("read_mb_s"), writeNow = lastFin("write_mb_s"), downNow = used.down_mbps_now ?? lastFin("down_mbps");
  const cpuSub = joinDot(threads ? `${threads} threads` : "", isLive && cpuNow != null && used.cpu_mean != null ? `avg ${fixed(used.cpu_mean)}%` : "", used.cpu_p95 != null ? `p95 ${fixed(used.cpu_p95)}%` : "", used.cpu_over_90_share != null ? `>90% ${percent(used.cpu_over_90_share)}` : "");
  const ramSub = joinDot(memory ? `of ${fixed(memory)} GB` : "", used.memory_mean_gb != null ? `avg ${fixed(used.memory_mean_gb)} GB` : "", isLive && memNow != null && used.memory_peak_gb != null ? `peak ${fixed(used.memory_peak_gb)} GB` : "");
  const dlTile = downNow != null
    ? (isLive
      ? ["Download", downNow >= 0.1 ? `${fixed(downNow, 1)} Mbps` : activeDl ? "Slow (<0.1 Mbps)" : "Idle (0 Mbps)", `avg ${fixed(used.down_mbps_mean ?? 0, 1)} · peak ${fixed(used.down_mbps_peak ?? 0, 1)} Mbps${activeDl ? ` · ${activeDl} active` : ""}`]
      : ["Download", `${fixed(used.down_mbps_mean ?? 0, 1)} Mbps avg`, `peak ${fixed(used.down_mbps_peak ?? 0, 1)} Mbps`])
    : ["Download", activeDl ? `${activeDl} downloading` : "Idle", activeDl ? "speed starts on next batch" : "no download data"];
  const gpuTile = (gpuNow != null || used.gpu_mean != null)
    ? (isLive && gpuNow != null
      ? ["Gate GPU", `${fixed(gpuNow)}%`, joinDot(used.gpu_mean != null ? `avg ${fixed(used.gpu_mean)}%` : "", used.gpu_peak != null ? `peak ${fixed(used.gpu_peak)}%` : "", vramNow != null ? `VRAM ${fixed(vramNow)} GB${used.gpu_memory_peak_gb != null ? ` (peak ${fixed(used.gpu_memory_peak_gb)})` : ""}` : used.gpu_memory_peak_gb != null ? `${fixed(used.gpu_memory_peak_gb)} GB VRAM` : "")]
      : ["Gate GPU", used.gpu_mean != null && `${fixed(used.gpu_mean)}% avg`, joinDot(used.gpu_peak != null ? `peak ${fixed(used.gpu_peak)}%` : "", used.gpu_memory_peak_gb != null ? `${fixed(used.gpu_memory_peak_gb)} GB VRAM` : "")])
    : null;
  const ioTile = isLive && (readNow != null || writeNow != null)
    ? ["Disk read", `${number(Math.round(readNow ?? 0))} MB/s`, joinDot(writeNow != null ? `write ${number(Math.round(writeNow))} MB/s` : "", (used.read_mb_peak != null || used.write_mb_peak != null) ? `peak ${number(Math.round(used.read_mb_peak ?? 0))} / ${number(Math.round(used.write_mb_peak ?? 0))}` : "")]
    : ["Disk read", used.read_mb_peak != null && `${number(Math.round(used.read_mb_peak))} MB/s peak`, used.write_mb_peak != null ? `write ${number(Math.round(used.write_mb_peak))} MB/s` : ""];
  const rd = addonsOf()?.runtime_disk, dNow = used.disk_used_now_gb ?? lastFin("disk_used_gb") ?? (isLive && finite(rd?.used_gb) ? rd.used_gb : null);
  const dCap = META.machine?.disk_gb ?? (isLive && finite(rd?.total_gb) ? rd.total_gb : null);
  const diskTile = (dNow != null || used.disk_used_peak_gb != null)
    ? [tipQ("Wallaby disk", "Disk used by Wallaby processes & containers (reads, scratch, indexes, /dev/shm, outputs)."), isLive && dNow != null ? `${fixed(dNow)} GB` : used.disk_used_peak_gb != null && `${fixed(used.disk_used_peak_gb)} GB peak`, joinDot(dCap ? `of ${number(Math.round(dCap))} GB` : "", used.disk_used_mean_gb != null ? `avg ${fixed(used.disk_used_mean_gb)} GB` : "", isLive && dNow != null && used.disk_used_peak_gb != null ? `peak ${fixed(used.disk_used_peak_gb)} GB` : "")]
    : null;
  const tiles = [
    ["CPU", isLive && cpuNow != null ? `${fixed(cpuNow)}%` : used.cpu_mean != null && `${fixed(used.cpu_mean)}% avg`, cpuSub],
    dlTile,
    ["Wallaby RAM", isLive && memNow != null ? `${fixed(memNow)} GB` : used.memory_peak_gb != null && `${fixed(used.memory_peak_gb)} GB peak`, ramSub],
    diskTile,
    gpuTile,
    ioTile,
    ["Duration", used.seconds != null && clock(used.seconds), ""],
  ].filter(Boolean);
  return facts(tiles.map(([label, value, note]) => ({ label, value: value || null, note })));
}

function cohortPaceBlock(used = RUN.usage ?? {}, readings = RUN.telemetry ?? []) {
  const doneSamples = SAMPLES.filter(sample => stageOf(sample) === "done");
  if (!doneSamples.length) return null;
  const done = doneSamples.length;
  const failed = SAMPLES.filter(sample => stageOf(sample) === "failed").length;
  const batchSamples = liveStages.size ? SAMPLES.filter(s => liveStages.has(s.name)) : SAMPLES.filter(s => stageOf(s) !== "queued");
  const batchTotal = batchSamples.length || SAMPLES.length;
  const target = META.cohort_target || SAMPLES.length;
  const remainingBatch = Math.max(0, batchTotal - done - failed);
  const remainingCohort = Math.max(0, target - done);
  const spans = new Map();
  for (const j of RUN.jobs ?? []) {
    if (!j.sample) continue;
    const sp = spans.get(j.sample);
    if (sp) { if (j.start < sp[0]) sp[0] = j.start; if (j.end > sp[1]) sp[1] = j.end; }
    else spans.set(j.sample, [j.start, j.end]);
  }
  const walls = doneSamples.map(s => (sp => (sp ? sp[1] - sp[0] : null))(spans.get(s.name))).filter(finite);
  const meanWall = walls.length ? sum(walls, x => x) / walls.length : null;
  const elapsedSec = finite(readings?._jobOffset) && readings._jobOffset > 0 && readings.length
    ? Math.max(RUN.usage?.seconds ?? 0, readings.at(-1).t - readings._jobOffset)
    : (used.seconds || (readings.at(-1)?.t ?? 0));
  const isReused = s => Boolean(liveStages.get(s.name)?.reused ?? s.reused);
  const freshDone = doneSamples.filter(s => !isReused(s));
  const ratePerHour = elapsedSec > 60 && freshDone.length ? freshDone.length / (elapsedSec / 3600) : null;
  const etaBatch = remainingBatch > 0 && ratePerHour ? remainingBatch / ratePerHour * 3600 : null;
  const etaCohort = target > batchTotal && remainingCohort > 0 && ratePerHour ? remainingCohort / ratePerHour * 3600 : null;
  const items = [
    { label: "Cohort progress", value: `${number(done)} / ${number(target)} ${SAMPLES.some(isLrSample) ? "WGS+LR" : META.library === "rna" ? "RNA-seq" : "WGS"}`, note: `${fixed(clamp(done / Math.max(1, target) * 100, 0, 100), 1)}%${failed ? ` · ${number(failed)} failed` : ""}` },
    ratePerHour ? { label: "Throughput", value: `${fixed(ratePerHour, 1)} samples/h`, note: `${duration(elapsedSec)} elapsed` } : null,
    meanWall != null ? { label: "Mean wall / sample", value: duration(meanWall), note: plural(walls.length, "sample") } : null,
    etaBatch != null ? { label: "Batch ETA", value: duration(etaBatch), note: `${number(remainingBatch)} left` } : null,
    etaCohort != null ? { label: `Cohort ETA (/${number(target)})`, value: duration(etaCohort), note: `${number(remainingCohort)} remaining` } : null,
  ];
  return block("Cohort pace & ETA", { id: "pace", hint: tipQ("batch projection", "Extrapolated from completed samples in this batch.") }, facts(items));
}

function runFacts() {
  const machine = META.machine ?? {};
  const rows = [
    ["WSL2 VM", [machine.cpus && `${machine.cpus} threads`, machine.memory_gb && `${machine.memory_gb} GB`, machine.gpu].filter(Boolean).join(", ")],
    ["System", machine.system],
    ["Threads allowed", RUN.threads ? `${RUN.threads}` : ""], ["RAM budget", RUN.memory_gb ? `${RUN.memory_gb} GB${RUN.memory_limit_gb ? ` (${RUN.memory_limit_gb} GB cap)` : ""}` : ""],
    ["Scan threads (adaptive)", RUN.scan_threads], ["Samples at once", RUN.samples_in_flight], ["Downloads at once", RUN.downloads], ["Disk allowed for reads", RUN.disk_gb ? `${RUN.disk_gb} GB` : ""],
    ["Aligner", RUN.aligner], ["Calling", META.calling ? `gap ${META.calling.gap} bp, merge ${META.calling.merge_gap} bp, E-value cutoff α = ${META.calling.alpha ?? "–"}` : ""],
    ...Object.entries(META.versions ?? {}),
  ];
  const list = h("dl.pairs");
  for (const [name, value] of rows) if (value !== undefined && value !== "" && value !== null) list.append(h("div", h("dt", name), h("dd", String(value))));
  return block("Settings and versions", { id: "settings" }, list);
}

// Time by step, from what each sample's tools took
function stepTimes() {
  const steps = new Map();
  for (const sample of SAMPLES) {
    for (const [phase, tools] of Object.entries(sample.profile ?? {})) {
      for (const tool of Array.isArray(tools) ? tools : tools && typeof tools === "object" ? [tools] : []) {
        const key = `${phase}: ${tool.name || tool.platform || phase}`, row = steps.get(key) ?? { step: key, count: 0, total: 0, cpu: 0, memory: 0 };
        row.count++;
        row.total += tool.seconds ?? 0;
        row.cpu += tool.cpu_seconds ?? 0;
        row.memory = Math.max(row.memory, tool.memory_mb ?? 0);
        steps.set(key, row);
      }
    }
  }
  return [...steps.values()].map(row => ({ ...row, mean: row.total / Math.max(1, row.count) }));
}

// ---------- The charts of the run, on one scale of time ----------

function runCharts(readings, jobs = RUN.jobs ?? [], used = RUN.usage ?? {}) {
  const holder = block("Machine usage", { id: "machine", hint: "Hover or use ←/→ to inspect" });
  const srReadout = h("output.sr", { "aria-live": "polite" });
  const stack = h("div.rungraph", { tabindex: "0", role: "group", "aria-label": "Run charts over time (use arrow keys to inspect)" });
  const lines = s("svg", { role: "img", "aria-label": "Machine usage over the run" }), gantt = s("svg", { role: "img", "aria-label": "Jobs timeline" });
  const legend = h("ul.legend", { style: { paddingLeft: `${GUTTER}px` } }), heat = h("canvas", { role: "img" }), axis = s("svg", { role: "img", "aria-label": "Run time" }), cursor = h("div.cursor", { hidden: "" });
  stack.append(lines, gantt, legend, heat, axis, cursor);
  holder.append(srReadout, stack);
  let frame = null, cursorAt = 0, lastPtr = null;

  const grid = (svg, from, to) => { for (const moment of frame.axis.ticks) svg.append(s("line.grid", { x1: frame.x(moment), x2: frame.x(moment), y1: from, y2: to })); };
  const draw = () => {
    const width = stack.clientWidth || 800, end = Math.max(1, readings.at(-1).t, top(jobs.map(job => job.end ?? 0))), startEpoch = runStartEpoch(readings);
    frame = { width, end, startEpoch, step: seriesStep(readings), axis: axisMoments(startEpoch, end, width - GUTTER - EDGE), x: moment => GUTTER + moment / end * (width - GUTTER - EDGE) };
    drawLines(); drawGantt(); drawHeat(); drawAxis();
  };

  const drawLines = () => {
    lines.replaceChildren();
    const { width, x, step } = frame, threads = readings[0].cores?.length || RUN.threads, gpu = readings.some(r => r.gpu != null), hasDn = readings.some(r => finite(r.down_mbps)), hasDk = readings.some(r => finite(r.disk_used_gb));
    const mem = Math.max(1, RUN.memory_limit_gb ?? RUN.memory_gb ?? META.machine?.memory_gb ?? 0, top(readings.map(r => r.memory_gb ?? 0)));
    const dnMax = hasDn ? Math.max(60, Math.ceil(top(readings.map(r => r.down_mbps ?? 0)) * 1.15 / 10) * 10) : 60;
    const dkMax = hasDk ? Math.max(10, Math.ceil(top(readings.map(r => r.disk_used_gb ?? 0)) * 1.15 / 10) * 10) : 100;
    const panels = [
      { title: threads ? `CPU (${threads} threads)` : "CPU", unit: "%", value: r => r.cpu, max: 100, height: 112, line: 90 },
      ...(hasDn ? [{ title: "Download", unit: "Mbps", value: r => r.down_mbps, max: dnMax, height: 82, line: liveControl?.bandwidth_mode === "full_24_7" ? null : 50, lineLabel: width < 520 ? "50 Mbps cap" : "50 Mbps shared day cap (7am–10pm)" }] : []),
      { title: "Wallaby RAM", unit: "GB", value: r => r.memory_gb, max: mem, height: 82 },
      ...(hasDk ? [{ title: "Wallaby disk", unit: "GB", value: r => r.disk_used_gb, max: dkMax, height: 82 }] : []),
      ...(gpu ? [{ title: "Gate GPU", unit: "%", value: r => r.gpu, max: 100, height: 82 },
        { title: "Gate VRAM", unit: "GB", value: r => r.gpu_memory_gb, max: Math.max(1, Math.ceil(top(readings.map(r => r.gpu_memory_gb ?? 0)) * 1.25)), height: 74 }] : []),
    ];
    const total = panels.reduce((a, p) => a + p.height + 8, 0);
    lines.setAttribute("height", total); grid(lines, 0, total);
    let at = 0;
    for (const p of panels) {
      const base = at + p.height - 4, ceil = at + 26, y = v => base - clamp(v / p.max, 0, 1) * (base - ceil);
      lines.append(s("text.strong", { x: GUTTER, y: at + 16 }, `${p.title} (${p.unit})`));
      for (const t of [0, p.max / 2, p.max]) lines.append(sLine(GUTTER, y(t), width - EDGE, y(t), { stroke: t ? "var(--line-2)" : "var(--edge)", "stroke-dasharray": t ? "2 4" : "none" }), sNum(GUTTER - 8, y(t) + 4, number(Number(fixed(t))), { "text-anchor": "end" }));
      const valid = readings.filter(r => p.value(r) != null);
      if (valid.length) {
        const segs = [], cut = Math.max(180, step * 4);
        for (const r of valid) { const prev = segs.at(-1)?.at(-1); if (!prev || r.t - prev.t > cut) segs.push([r]); else segs.at(-1).push(r); }
        for (const seg of segs) {
          const line = seg.map(r => `${x(r.t)} ${y(p.value(r))}`).join("L");
          lines.append(s("path", { d: `M${x(seg[0].t)} ${base}L${line}L${x(seg.at(-1).t)} ${base}Z`, fill: "var(--ink)", "fill-opacity": 0.1 }), s("path", { d: `M${line}`, fill: "none", stroke: "var(--ink)", "stroke-width": 1.75, "stroke-linejoin": "round" }));
        }
      }
      if (p.line) lines.append(sLine(GUTTER, y(p.line), width - EDGE, y(p.line), { stroke: "var(--ink-2)", "stroke-dasharray": "6 4" }), s("text.halo", { x: width - EDGE, y: y(p.line) - 5, "text-anchor": "end" }, p.lineLabel ?? `${p.line}${p.unit}`));
      at += p.height + 8;
    }
  };

  const drawGantt = () => {
    gantt.replaceChildren();
    const actOrd = new Map(liveActivityItems().active.map((it, i) => [it.name, i])), owners = new Map();
    for (const j of jobs) {
      const k = j.sample || j.job, o = owners.get(k) ?? { k, start: j.start, end: j.end, jobs: [], live: false, ord: 1e9 };
      o.start = Math.min(o.start, j.start); o.end = Math.max(o.end, j.end); o.jobs.push(j);
      if (j.live) { o.live = true; o.ord = Math.min(o.ord, actOrd.get(k) ?? j.liveOrder ?? 1e6); }
      owners.set(k, o);
    }
    const liveR = [...owners.values()].filter(o => o.live).sort((a, b) => a.ord - b.ord || a.start - b.start).map(o => ({ end: o.end, jobs: o.jobs, live: true })), oldR = [];
    for (const o of [...owners.values()].filter(o => !o.live).sort((a, b) => a.start - b.start)) {
      let row = oldR.find(e => e.end <= o.start);
      if (!row) oldR.push(row = { end: 0, jobs: [], live: false });
      row.jobs.push(...o.jobs); row.end = o.end;
    }
    const lN = liveR.length, eN = oldR.length, rows = [...liveR, ...oldR];
    gantt.setAttribute("height", 28 + rows.length * 22); grid(gantt, 0, 28 + rows.length * 22);
    gantt.append(s("text.strong", { x: GUTTER, y: 18 }, lN > 0 ? `Jobs (${number(lN)} active${eN > 0 ? ` · ${number(eN)} earlier` : ""})` : `Jobs (${plural(rows.length, "row")})`));
    rows.forEach((row, idx) => {
      for (const j of row.jobs) {
        const from = frame.x(j.start), to = Math.max(from + 2, frame.x(j.end)), bw = to - from, wait = j.threads === 0, dim = lN > 0 && !j.live, jk = jobKind(j);
        const bar = sRect(from, 26 + idx * 22, bw, 17, {
          rx: 2, fill: (JOBS[jk] ?? [0, "var(--quiet)"])[1],
          "fill-opacity": dim ? (wait ? 0.22 : 0.45) : (j.live ? (wait ? 0.72 : 1) : (wait ? 0.55 : 1)),
          stroke: !dim && wait ? "var(--ink-3)" : "var(--bg)", "stroke-dasharray": !dim && wait ? "3 2" : "none", "stroke-width": 1,
        });
        const ls = j.live && j.sample ? liveStages.get(j.sample) : null, pv = finite(ls?.pct) ? clamp(ls.pct, 0, 100) : (j.live ? (finite(j.pct) ? clamp(j.pct, 0, 100) : null) : 100), pt = pv != null ? `${Math.round(pv)}%` : "";
        const lbl = j.live ? (ls && !isWaitingStage(ls) ? stagePill(ls.stage, pv ?? 0, pv != null) : (j.label || stagePill(j.stage || jk, pv ?? 0, pv != null))) : "";
        tipOn(bar, () => {
          const st = frame.startEpoch, sp = `${st != null ? `${wallClock(st + j.start)}–${wallClock(st + j.end)}` : `${clock(j.start)}–${clock(j.end)}`}, ${wait ? "network" : plural(j.threads, "thread")}`;
          if (j.live && j.sample) return [...(j.tipLines ?? liveJobTipLines(j.sample, liveStageLine(ls?.stage || j.stage || jk, pv ?? 0, pv != null, ls?.note ?? j.note))), sp, j.gb ? size(j.gb) : ""].filter(Boolean);
          return [`${jobLabel(j)}${j.sample ? ` · ${j.sample}` : ""}${pt ? ` · ${pt}` : ""}`, JOBS[jk]?.[2] || "", sp, j.gb ? size(j.gb) : ""].filter(Boolean);
        });
        gantt.append(bar);
        const bt = j.live ? (lbl && bw >= 56 ? lbl : (pt && bw >= 28 ? pt : "")) : (!row.live && pt && bw >= 30 ? pt : "");
        if (bt) {
          const fill = wait ? "var(--ink)" : jk === "evidence" ? "var(--bg)" : /^(archive|save-cram|human-align|longread|recipient)$/.test(jk) ? "light-dark(#fff,#191919)" : /^(index|mm2-index)$/.test(jk) ? "light-dark(#191919,#fff)" : "#191919";
          gantt.append(s("text.strong.num", { x: from + bw / 2, y: 38 + idx * 22, "text-anchor": "middle", style: { fill } }, bt));
        }
      }
    });
    legend.replaceChildren(...unique(jobs.map(jobKind)).map(k => { const it = h("span", h("i", { style: { background: JOBS[k]?.[1] ?? "var(--quiet)", height: "12px" } }), JOBS[k]?.[0] ?? k); return h("li", JOBS[k]?.[2] ? tipOn(it, JOBS[k][2]) : it); }));
  };

  const drawHeat = () => {
    const thN = top(readings.map(r => r.cores?.length ?? 0));
    heat.hidden = !thN; if (!thN) return;
    const { width, x, step } = frame, cell = clamp(Math.floor(192 / thN), 3, 10), t0 = 26, ht = t0 + thN * cell + 6, sc = devicePixelRatio || 1;
    const W = Math.round(width * sc), H = Math.round(ht * sc);
    if (heat.width !== W || heat.height !== H) { heat.width = W; heat.height = H; }
    heat.style.height = `${ht}px`;
    const cx = heat.getContext("2d");
    if (cx.setTransform) cx.setTransform(sc, 0, 0, sc, 0, 0); else cx.scale(sc, sc);
    cx.clearRect?.(0, 0, width, ht);
    const ink = css("--ink"), q = css("--ink-2");
    cx.font = "600 13px system-ui, sans-serif"; cx.fillStyle = ink; cx.textAlign = "left";
    cx.fillText(width < 380 ? `CPU (${thN})` : `Per-thread CPU (${thN})`, GUTTER, 16);
    cx.font = "12px system-ui, sans-serif"; cx.fillStyle = q; cx.textAlign = "right"; cx.fillText("busy", width - EDGE, 16);
    for (const [at, lv] of [0.1, 0.3, 0.5, 0.75, 1].entries()) { cx.globalAlpha = lv; cx.fillStyle = ink; cx.fillRect(width - EDGE - 48 - (5 - at) * 14, 4, 12, 12); }
    cx.globalAlpha = 1; cx.fillStyle = q; cx.fillText("idle", width - EDGE - 48 - 5 * 14 - 6, 16);
    for (let t = 0; t < thN; t++) if (!t || (t + 1) % 8 === 0 || t === thN - 1) cx.fillText(String(t + 1), GUTTER - 8, t0 + t * cell + cell / 2 + 4);
    cx.fillStyle = ink;
    const mx = Math.max(180, step * 4);
    readings.forEach((r, i) => {
      const dt = i + 1 < readings.length ? readings[i + 1].t - r.t : step;
      const nt = i + 1 < readings.length ? (dt <= mx ? readings[i + 1].t : r.t + Math.min(step, dt)) : Math.min(frame.end, r.t + step);
      const from = x(r.t), to = x(nt);
      r.cores?.forEach((b, t) => { if (b) { cx.globalAlpha = Math.min(1, b / 100); cx.fillRect(from, t0 + t * cell, Math.max(1, to - from) + 0.5, cell - (cell > 5 ? 1 : 0)); } });
    });
    cx.globalAlpha = 1;
    heat.setAttribute("aria-label", `Per-thread CPU busy share (${thN} threads, avg ${fixed(used.cpu_mean ?? 0)}%)`);
  };
  const drawAxis = () => {
    axis.replaceChildren(); axis.setAttribute("height", 46);
    const { startEpoch: se, end, width, x, axis: ax } = frame;
    if (se == null) {
      for (const m of ax.ticks) axis.append(sAxis(x(m), 0, x(m), 6), sNum(Math.min(x(m), width - 14), 22, clock(m), { "text-anchor": m ? "middle" : "start" }));
      axis.append(sText(GUTTER, 40, `Elapsed time (${end >= 3600 ? "h:mm:ss" : "mm:ss"})`));
      return;
    }
    const md = wallDayKey(se) !== wallDayKey(se + end), ws = (ax.step ?? 60) < 60;
    let pd = null, pr = -Infinity;
    for (const m of ax.ticks) {
      const ep = se + m, d = wallDayKey(ep), sd = md && (pd == null || d !== pd), px = x(m);
      const anchor = px <= GUTTER + 24 ? "start" : px >= width - 28 ? "end" : "middle", tx = anchor === "end" ? Math.min(px, width - 4) : px;
      const sp = s => { const w = s.length * 6.5; return anchor === "start" ? [tx, tx + w] : anchor === "end" ? [tx - w, tx] : [tx - w / 2, tx + w / 2]; };
      let txt = wallClock(ep, { withSec: ws, withDate: sd }), [lx, rx] = sp(txt);
      if (sd && lx < pr + 6) { txt = wallClock(ep, { withSec: ws, withDate: false }); [lx, rx] = sp(txt); }
      if (lx < pr + 6) continue;
      pd = d; pr = rx;
      axis.append(sAxis(px, 0, px, 6), sNum(tx, 22, txt, { "text-anchor": anchor }));
    }
    axis.append(sText(GUTTER, 40, `Time (${tzLabel(se + end)})`));
  };

  const atMoment = (m, ptr = null) => {
    const r = readings.reduce((a, b) => (Math.abs(b.t - m) < Math.abs(a.t - m) ? b : a));
    cursor.hidden = false; cursor.style.left = `${frame.x(m)}px`;
    const busy = jobs.filter(j => j.start <= m && m < j.end), st = frame.startEpoch, md = st != null && wallDayKey(st) !== wallDayKey(st + frame.end);
    const title = st != null ? `${wallClock(st + m, { withSec: true, withDate: md })} ${tzLabel(st + m)}` : clock(m);
    const ms = [
      ["CPU", `${fixed(r.cpu)}%`],
      ...(finite(r.down_mbps) ? [["Download", `${fixed(r.down_mbps, 1)} Mbps`]] : []),
      ["Wallaby RAM", `${fixed(r.memory_gb)} GB`],
      ...(finite(r.disk_used_gb) ? [["Wallaby disk", `${fixed(r.disk_used_gb)} GB`]] : []),
      ...(r.gpu != null ? [["Gate GPU", `${fixed(r.gpu)}%`], ["Gate VRAM", `${fixed(r.gpu_memory_gb ?? 0)} GB`]] : []),
    ];
    const rows = [
      h("b", title), ...(st != null ? [h("span.tip-sub", `${clock(m)} elapsed`)] : []),
      ...ms.map(([k, v], i) => h(i ? "div.kv" : "div.kv.tip-sep", h("span", k), h("b", v))),
      busy.length
        ? h("div.tip-sep", h("span.tip-sub", "Running"), ...busy.slice(0, 4).map(j => h("span.tip-job", h("b", `${jobLabel(j)}${j.sample ? ` ${j.sample}` : ""}`), ` · ${j.threads === 0 ? "network" : plural(j.threads, "thread")}`)), busy.length > 4 ? h("span.tip-sub", `+${busy.length - 4} more`) : null)
        : h("div.kv.tip-sep", h("span", "Jobs"), h("b", "No job running")),
    ];
    srReadout.textContent = `${title}: ${ms.map(([k, v]) => `${k} ${v}`).join(", ")}. ${busy.length ? busy.slice(0, 4).map(j => `${jobLabel(j)} ${j.sample || ""}`).join(", ") : "No job running."}`;
    if (!ptr?.overBar && $("tip")) {
      const box = ptr && finite(ptr.x) && finite(ptr.y) ? null : stack.getBoundingClientRect?.() ?? { left: 0, top: 0 };
      showTip(box ? box.left + frame.x(m) : ptr.x, box ? box.top + 28 : ptr.y, rows);
    }
    return m;
  };
  const offTip = (hide = true) => { lastPtr = null; if (hide || document.activeElement !== stack) cursor.hidden = true; if ($("tip")) hideTip(); };
  stack.addEventListener("pointermove", e => {
    if (!frame) return;
    const b = stack.getBoundingClientRect?.() ?? { left: 0, width: frame.width };
    lastPtr = { x: e.clientX, y: e.clientY, overBar: Boolean(e.target && gantt.contains?.(e.target) && /^rect$/i.test(e.target.tagName ?? e.target.tag ?? "")) };
    cursorAt = atMoment(clamp((e.clientX - b.left - GUTTER) / (b.width - GUTTER - EDGE), 0, 1) * frame.end, lastPtr);
  });
  stack.addEventListener("pointerleave", () => offTip(false));
  stack.addEventListener("focus", () => { lastPtr = null; if (frame) atMoment(cursorAt); });
  stack.addEventListener("blur", () => offTip());
  stack.addEventListener("keydown", event => {
    const step = { ArrowRight: 1, ArrowLeft: -1 }[event.key];
    if (event.key === "Home") cursorAt = 0; else if (event.key === "End") cursorAt = frame.end; else if (step) cursorAt = clamp(cursorAt + step * frame.end / 100, 0, frame.end); else return;
    lastPtr = null;
    atMoment(cursorAt);
    event.preventDefault();
  });

  holder.append(foldedTables(() => readings, () => jobs));
  holder.update = (r, j, u) => { readings = r; jobs = j; used = u; draw(); if (!cursor.hidden && frame) atMoment(clamp(cursorAt, 0, frame.end), lastPtr); };
  registerDraw(draw, "run");
  return holder;
}

// The same charts as tables, in a few steps of time, for those who cannot read the charts
function foldedTables(getR, getJ) {
  const box = h("div.folds"), fn = v => (typeof v === "function" ? v() : v);
  const foldT = (title, build) => fold(title, () => tableFrom(build()), { id: title });
  box.append(foldT("Machine usage table", () => {
    const r = fn(getR), step = Math.ceil(r.length / Math.min(12, r.length)), gpu = r.some(x => x.gpu != null), dn = r.some(x => finite(x.down_mbps)), dk = r.some(x => finite(x.disk_used_gb)), st = runStartEpoch(r);
    const multiDay = st != null && r.length > 0 && wallDayKey(st) !== wallDayKey(st + r.at(-1).t), fmtT = t => (st != null ? wallClock(st + t, { withDate: multiDay }) : clock(t));
    const avg = (c, f) => { const v = c.map(x => x[f]).filter(finite); return v.length ? v.reduce((a, b) => a + b, 0) / v.length : null; };
    const pk = (c, f) => maxFin(c.map(x => x[f])), fmt = (v, u, d = 1) => (v == null ? "–" : `${fixed(v, d)}${u}`), rows = [];
    for (let i = 0; i < r.length; i += step) {
      const c = r.slice(i, i + step);
      rows.push([fmtT(c[0].t), fmtT(c.at(-1).t), fmt(avg(c, "cpu"), "%"), fmt(pk(c, "cpu"), "%"), fmt(pk(c, "memory_gb"), " GB"), ...(dk ? [fmt(pk(c, "disk_used_gb"), " GB")] : []), ...(dn ? [fmt(avg(c, "down_mbps"), " Mbps"), fmt(pk(c, "down_mbps"), " Mbps")] : []), ...(gpu ? [fmt(avg(c, "gpu"), "%"), fmt(pk(c, "gpu_memory_gb"), " GB")] : [])]);
    }
    return { head: ["From", "To", "CPU average", "CPU peak", "RAM peak", ...(dk ? ["Disk peak"] : []), ...(dn ? ["Down avg", "Down peak"] : []), ...(gpu ? ["GPU average", "VRAM peak"] : [])], rows };
  }));
  if (fn(getJ).length) box.append(foldT("Jobs table", () => {
    const all = fn(getJ), r = fn(getR), st = runStartEpoch(r), multiDay = st != null && all.length > 0 && wallDayKey(st) !== wallDayKey(st + top(all.map(j => j.end ?? 0))), fmtT = t => (st != null ? wallClock(st + t, { withDate: multiDay }) : clock(t));
    return { head: ["Job", "Sample", "Threads", "Start", "End", "Took"], rows: all.slice(0, 300).map(j => [jobLabel(j), j.sample || "–", j.threads, fmtT(j.start), fmtT(j.end), clock(j.end - j.start)]), note: all.length > 300 ? `The first 300 of ${number(all.length)} jobs.` : undefined };
  }));
  return box;
}
