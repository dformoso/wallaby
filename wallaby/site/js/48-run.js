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
      return out;
    }
  }
  const lb = base.at(-1)?.t ?? -1, ex = liveTelemetry.filter(r => finite(r?.t) && r.t > lb + 0.5);
  return ex.length ? [...base, ...ex] : base;
}

const maxFin = a => { let m = -Infinity, ok = 0; for (const x of a) if (finite(x) && x > m) { m = x; ok = 1; } return ok ? m : null; };
function effectiveRunUsage(r) {
  const u = RUN.usage ?? {};
  if (!r.length) return u;
  const lastT = r.at(-1).t, t0 = r[0].t, dn = r.map(x => x.down_mbps).filter(finite).at(-1);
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
      for (const [k, f] of [["memory_peak_gb", "memory_gb"], ["read_mb_peak", "read_mb_s"], ["write_mb_peak", "write_mb_s"], ["gpu_peak", "gpu"], ["gpu_memory_peak_gb", "gpu_memory_gb"]]) { const m = maxFin([u[k], ...ex.map(x => x[f])]); if (m != null) o[k] = m; }
      const g = avgW(ex, ew, x => x.gpu, u.gpu_mean, bw); if (g != null) o.gpu_mean = g;
      if (u.memory_mean_gb != null) o.memory_mean_gb = avgW(ex, ew, x => x.memory_gb, u.memory_mean_gb, bw);
    }
    if (o.memory_mean_gb == null) { const mm = avgW(r, dts(r), x => x.memory_gb); if (mm != null) o.memory_mean_gb = mm; }
    if (u.down_mbps_mean != null) {
      if (ex.length) o.down_mbps_mean = avgW(ex, ew, x => x.down_mbps, u.down_mbps_mean, bw);
      const dp = maxFin([u.down_mbps_peak, ...ex.map(x => x.down_mbps)]); if (dp != null) o.down_mbps_peak = dp;
    } else if (dn != null) { const rw = dts(r); o.down_mbps_mean = avgW(r, rw, x => x.down_mbps); o.down_mbps_peak = pk(r, "down_mbps"); }
    if (dn != null) o.down_mbps_now = dn;
    return o;
  }
  const rw = dts(r), cs = r.map(x => x.cpu).filter(finite), gm = avgW(r, rw, x => x.gpu), gp = pk(r, "gpu"), gmp = pk(r, "gpu_memory_gb");
  return { ...u, seconds: Math.max(0, lastT - t0), cpu_mean: avgW(r, rw, x => x.cpu), cpu_over_90_share: avgW(r, rw, over90),
    cpu_p95: p95(cs),
    memory_mean_gb: avgW(r, rw, x => x.memory_gb), memory_peak_gb: pk(r, "memory_gb"), read_mb_peak: pk(r, "read_mb_s"), write_mb_peak: pk(r, "write_mb_s"),
    ...(gm != null ? { gpu_mean: gm, gpu_peak: gp } : {}), ...(gmp != null ? { gpu_memory_peak_gb: gmp } : {}),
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
  const tiles = [
    ["CPU", isLive && cpuNow != null ? `${fixed(cpuNow)}%` : used.cpu_mean != null && `${fixed(used.cpu_mean)}% avg`, cpuSub],
    dlTile,
    ["Wallaby RAM", isLive && memNow != null ? `${fixed(memNow)} GB` : used.memory_peak_gb != null && `${fixed(used.memory_peak_gb)} GB peak`, ramSub],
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
  const holder = block("Machine usage", { id: "machine" });
  const readout = h("output.readout", { "aria-live": "polite" }, "Hover or use ←/→ to inspect.");
  const stack = h("div.rungraph", { tabindex: "0", role: "group", "aria-label": "Run charts over time (use arrow keys to inspect)" });
  const lines = s("svg", { role: "img", "aria-label": "Machine usage over the run" }), gantt = s("svg", { role: "img", "aria-label": "Jobs timeline" });
  const legend = h("ul.legend", { style: { paddingLeft: `${GUTTER}px` } }), heat = h("canvas", { role: "img" }), axis = s("svg", { role: "img", "aria-label": "Run time" }), cursor = h("div.cursor", { hidden: "" });
  stack.append(lines, gantt, legend, heat, axis, cursor);
  holder.append(readout, stack);
  let frame = null, cursorAt = 0;

  const grid = (svg, from, to) => { for (const moment of frame.axis.ticks) svg.append(s("line.grid", { x1: frame.x(moment), x2: frame.x(moment), y1: from, y2: to })); };
  const draw = () => {
    const width = stack.clientWidth || 800, end = Math.max(1, readings.at(-1).t, top(jobs.map(job => job.end ?? 0))), startEpoch = runStartEpoch(readings);
    frame = { width, end, startEpoch, step: seriesStep(readings), axis: axisMoments(startEpoch, end, width - GUTTER - EDGE), x: moment => GUTTER + moment / end * (width - GUTTER - EDGE) };
    drawLines(); drawGantt(); drawHeat(); drawAxis();
  };

  // processor, memory and graphics card, one small chart each so that none needs a scale of its own
  const drawLines = () => {
    lines.replaceChildren();
    const { width, x, step } = frame, threads = readings[0].cores?.length || RUN.threads, graphics = readings.some(reading => reading.gpu != null), hasDown = readings.some(reading => finite(reading.down_mbps));
    const memory = Math.max(1, RUN.memory_limit_gb ?? RUN.memory_gb ?? META.machine?.memory_gb ?? 0, top(readings.map(reading => reading.memory_gb ?? 0)));
    const downMax = hasDown ? Math.max(60, Math.ceil(top(readings.map(reading => reading.down_mbps ?? 0)) * 1.15 / 10) * 10) : 60;
    const panels = [
      { title: threads ? `CPU (${threads} threads)` : "CPU", unit: "%", value: reading => reading.cpu, max: 100, height: 112, line: 90 },
      ...(hasDown ? [{ title: "Download", unit: "Mbps", value: reading => reading.down_mbps, max: downMax, height: 82, line: liveControl?.bandwidth_mode === "full_24_7" ? null : 50, lineLabel: width < 520 ? "50 Mbps cap" : "50 Mbps shared day cap (7am–10pm)" }] : []),
      { title: "Wallaby RAM", unit: "GB", value: reading => reading.memory_gb, max: memory, height: 82 },
      ...(graphics ? [{ title: "Gate GPU", unit: "%", value: reading => reading.gpu, max: 100, height: 82 },
        { title: "Gate VRAM", unit: "GB", value: reading => reading.gpu_memory_gb, max: Math.max(1, Math.ceil(top(readings.map(reading => reading.gpu_memory_gb ?? 0)) * 1.25)), height: 74 }] : []),
    ];
    const total = panels.reduce((all, panel) => all + panel.height + 8, 0);
    lines.setAttribute("height", total);
    grid(lines, 0, total);
    let at = 0;
    for (const panel of panels) {
      const base = at + panel.height - 4, ceiling = at + 26, y = value => base - clamp(value / panel.max, 0, 1) * (base - ceiling);
      lines.append(s("text.strong", { x: GUTTER, y: at + 16 }, `${panel.title} (${panel.unit})`));
      for (const tick of [0, panel.max / 2, panel.max]) {
        lines.append(sLine(GUTTER, y(tick), width - EDGE, y(tick), { stroke: tick ? "var(--line-2)" : "var(--edge)", "stroke-dasharray": tick ? "2 4" : "none" }), sNum(GUTTER - 8, y(tick) + 4, number(Number(fixed(tick))), { "text-anchor": "end" }));
      }
      const valid = readings.filter(reading => panel.value(reading) != null);
      if (valid.length) {
        const segs = [], gapCut = Math.max(180, step * 4);
        for (const reading of valid) {
          const prev = segs.at(-1)?.at(-1);
          if (!prev || reading.t - prev.t > gapCut) segs.push([reading]);
          else segs.at(-1).push(reading);
        }
        for (const seg of segs) {
          const pts = seg.map(reading => `${x(reading.t)} ${y(panel.value(reading))}`);
          const line = pts.join("L");
          lines.append(s("path", { d: `M${x(seg[0].t)} ${base}L${line}L${x(seg.at(-1).t)} ${base}Z`, fill: "var(--ink)", "fill-opacity": 0.1 }), s("path", { d: `M${line}`, fill: "none", stroke: "var(--ink)", "stroke-width": 1.75, "stroke-linejoin": "round" }));
        }
      }
      if (panel.line) lines.append(sLine(GUTTER, y(panel.line), width - EDGE, y(panel.line), { stroke: "var(--ink-2)", "stroke-dasharray": "6 4" }), s("text.halo", { x: width - EDGE, y: y(panel.line) - 5, "text-anchor": "end" }, panel.lineLabel ?? `${panel.line}${panel.unit}`));
      at += panel.height + 8;
    }
  };

  // jobs packed into rows: live rows come first in exact liveActivityItems().active order, followed by dimmed earlier rows
  const drawGantt = () => {
    gantt.replaceChildren();
    const actOrder = new Map(liveActivityItems().active.map((it, i) => [it.name, i]));
    const owners = new Map();
    for (const job of jobs) {
      const key = job.sample || job.job;
      const own = owners.get(key) ?? { key, start: job.start, end: job.end, jobs: [], live: false, ord: 1e9 };
      own.start = Math.min(own.start, job.start);
      own.end = Math.max(own.end, job.end);
      own.jobs.push(job);
      if (job.live) { own.live = true; own.ord = Math.min(own.ord, actOrder.get(key) ?? job.liveOrder ?? 1e6); }
      owners.set(key, own);
    }
    const liveRows = [...owners.values()].filter(o => o.live).sort((a, b) => a.ord - b.ord || a.start - b.start).map(o => ({ end: o.end, jobs: o.jobs, live: true }));
    const earlierRows = [];
    for (const own of [...owners.values()].filter(o => !o.live).sort((a, b) => a.start - b.start)) {
      let row = earlierRows.find(each => each.end <= own.start);
      if (!row) earlierRows.push(row = { end: 0, jobs: [], live: false });
      row.jobs.push(...own.jobs);
      row.end = own.end;
    }
    const liveCount = liveRows.length, earlierCount = earlierRows.length, rows = [...liveRows, ...earlierRows];
    gantt.setAttribute("height", 28 + rows.length * 22);
    grid(gantt, 0, 28 + rows.length * 22);
    const title = liveCount > 0 ? `Jobs (${number(liveCount)} active${earlierCount > 0 ? ` · ${number(earlierCount)} earlier` : ""})` : `Jobs (${plural(rows.length, "row")})`;
    gantt.append(s("text.strong", { x: GUTTER, y: 18 }, title));
    rows.forEach((row, index) => {
      const rowHasLive = row.live;
      for (const job of row.jobs) {
        const from = frame.x(job.start), to = Math.max(from + 2, frame.x(job.end)), bw = to - from, wait = job.threads === 0, dim = liveCount > 0 && !job.live;
        const bar = sRect(from, 26 + index * 22, bw, 17, {
          rx: 2, fill: (JOBS[jobKind(job)] ?? [0, "var(--quiet)"])[1],
          "fill-opacity": dim ? (wait ? 0.22 : 0.45) : (job.live ? (wait ? 0.72 : 1) : (wait ? 0.55 : 1)),
          stroke: !dim && wait ? "var(--ink-3)" : "var(--bg)",
          "stroke-dasharray": !dim && wait ? "3 2" : "none", "stroke-width": 1,
        });
        const ls = job.live && job.sample ? liveStages.get(job.sample) : null;
        const pctVal = finite(ls?.pct) ? clamp(ls.pct, 0, 100) : (job.live ? (finite(job.pct) ? clamp(job.pct, 0, 100) : null) : 100);
        const pctTxt = pctVal != null ? `${Math.round(pctVal)}%` : "";
        const liveLbl = job.live ? (ls && !isWaitingStage(ls) ? stagePill(ls.stage, pctVal ?? 0, pctVal != null) : (job.label || stagePill(job.stage || jobKind(job), pctVal ?? 0, pctVal != null))) : "";
        tipOn(bar, () => {
          const st = frame.startEpoch, spanTxt = `${st != null ? `${wallClock(st + job.start)}–${wallClock(st + job.end)}` : `${clock(job.start)}–${clock(job.end)}`}, ${wait ? "network" : plural(job.threads, "thread")}`;
          if (job.live && job.sample) {
            const lines = job.tipLines ?? liveJobTipLines(job.sample, liveStageLine(ls?.stage || job.stage || jobKind(job), pctVal ?? 0, pctVal != null, ls?.note ?? job.note));
            return [...lines, spanTxt, job.gb ? size(job.gb) : ""].filter(Boolean);
          }
          return [`${jobLabel(job)}${job.sample ? ` · ${job.sample}` : ""}${pctTxt ? ` · ${pctTxt}` : ""}`, JOBS[jobKind(job)]?.[2] || "", spanTxt, job.gb ? size(job.gb) : ""].filter(Boolean);
        });
        gantt.append(bar);
        const barTxt = job.live ? (liveLbl && bw >= 56 ? liveLbl : (pctTxt && bw >= 28 ? pctTxt : "")) : (!rowHasLive && pctTxt && bw >= 30 ? pctTxt : "");
        if (barTxt) {
          const jk = jobKind(job), txtFill = wait ? "var(--ink)" : jk === "evidence" ? "var(--bg)" : /^(archive|save-cram|human-align|longread|recipient)$/.test(jk) ? "light-dark(#fff,#191919)" : /^(index|mm2-index)$/.test(jk) ? "light-dark(#191919,#fff)" : "#191919";
          gantt.append(s("text.strong.num", { x: from + bw / 2, y: 38 + index * 22, "text-anchor": "middle", style: { fill: txtFill } }, barTxt));
        }
      }
    });
    legend.replaceChildren(...unique(jobs.map(jobKind)).map(kind => { const item = h("span", h("i", { style: { background: JOBS[kind]?.[1] ?? "var(--quiet)", height: "12px" } }), JOBS[kind]?.[0] ?? kind); return h("li", JOBS[kind]?.[2] ? tipOn(item, JOBS[kind][2]) : item); }));
  };

  // each processor thread over time, on a canvas because there can be thousands of cells
  const drawHeat = () => {
    const threads = top(readings.map(reading => reading.cores?.length ?? 0));
    heat.hidden = !threads;
    if (!threads) return;
    const { width, x } = frame, cell = clamp(Math.floor(192 / threads), 3, 10), top0 = 26, height = top0 + threads * cell + 6, scale = devicePixelRatio || 1;
    const W = Math.round(width * scale), H = Math.round(height * scale);
    if (heat.width !== W || heat.height !== H) { heat.width = W; heat.height = H; }
    heat.style.height = `${height}px`;
    const context = heat.getContext("2d");
    if (context.setTransform) context.setTransform(scale, 0, 0, scale, 0, 0); else context.scale(scale, scale);
    context.clearRect?.(0, 0, width, height);
    const ink = css("--ink"), quiet = css("--ink-2");
    context.font = "600 13px system-ui, sans-serif";
    context.fillStyle = ink;
    context.textAlign = "left";
    context.fillText(width < 380 ? `CPU (${threads})` : `Per-thread CPU (${threads})`, GUTTER, 16);
    context.font = "12px system-ui, sans-serif";
    context.fillStyle = quiet;
    context.textAlign = "right";
    context.fillText("busy", width - EDGE, 16);
    for (const [at, level] of [0.1, 0.3, 0.5, 0.75, 1].entries()) { context.globalAlpha = level; context.fillStyle = ink; context.fillRect(width - EDGE - 48 - (5 - at) * 14, 4, 12, 12); }
    context.globalAlpha = 1;
    context.fillStyle = quiet;
    context.fillText("idle", width - EDGE - 48 - 5 * 14 - 6, 16);
    for (let thread = 0; thread < threads; thread++) if (thread === 0 || (thread + 1) % 8 === 0 || thread === threads - 1) context.fillText(String(thread + 1), GUTTER - 8, top0 + thread * cell + cell / 2 + 4);
    context.fillStyle = ink;
    const { step } = frame, maxSpan = Math.max(180, step * 4);
    readings.forEach((reading, index) => {
      const dt = index + 1 < readings.length ? readings[index + 1].t - reading.t : step;
      const nextT = index + 1 < readings.length ? (dt <= maxSpan ? readings[index + 1].t : reading.t + Math.min(step, dt)) : Math.min(frame.end, reading.t + step);
      const from = x(reading.t), to = x(nextT);
      reading.cores?.forEach((busy, thread) => {
        if (!busy) return;
        context.globalAlpha = Math.min(1, busy / 100);
        context.fillRect(from, top0 + thread * cell, Math.max(1, to - from) + 0.5, cell - (cell > 5 ? 1 : 0));
      });
    });
    context.globalAlpha = 1;
    heat.setAttribute("aria-label", `Per-thread CPU busy share (${threads} threads, avg ${fixed(used.cpu_mean ?? 0)}%)`);
  };
  const drawAxis = () => {
    axis.replaceChildren();
    axis.setAttribute("height", 46);
    const { startEpoch, end, width, x, axis: ax } = frame;
    if (startEpoch == null) {
      for (const moment of ax.ticks) {
        axis.append(sAxis(x(moment), 0, x(moment), 6), sNum(Math.min(x(moment), width - 14), 22, clock(moment), { "text-anchor": moment ? "middle" : "start" }));
      }
      axis.append(sText(GUTTER, 40, `Elapsed time (${end >= 3600 ? "h:mm:ss" : "mm:ss"})`));
      return;
    }
    const multiDay = wallDayKey(startEpoch) !== wallDayKey(startEpoch + end), withSec = (ax.step ?? 60) < 60;
    let prevDay = null, prevR = -Infinity;
    for (const moment of ax.ticks) {
      const ep = startEpoch + moment, day = wallDayKey(ep), showDate = multiDay && (prevDay == null || day !== prevDay), px = x(moment);
      const anchor = px <= GUTTER + 24 ? "start" : px >= width - 28 ? "end" : "middle";
      const tx = anchor === "end" ? Math.min(px, width - 4) : px;
      const spanOf = txt => { const w = txt.length * 6.5; return anchor === "start" ? [tx, tx + w] : anchor === "end" ? [tx - w, tx] : [tx - w / 2, tx + w / 2]; };
      let txt = wallClock(ep, { withSec, withDate: showDate }), [lx, rx] = spanOf(txt);
      if (showDate && lx < prevR + 6) { txt = wallClock(ep, { withSec, withDate: false }); [lx, rx] = spanOf(txt); }
      if (lx < prevR + 6) continue;
      prevDay = day;
      prevR = rx;
      axis.append(sAxis(px, 0, px, 6), sNum(tx, 22, txt, { "text-anchor": anchor }));
    }
    axis.append(sText(GUTTER, 40, `Time (${tzLabel(startEpoch + end)})`));
  };

  // what the charts say at one moment, from a pointer or the arrow keys
  const atMoment = moment => {
    const reading = readings.reduce((best, each) => (Math.abs(each.t - moment) < Math.abs(best.t - moment) ? each : best));
    cursor.hidden = false;
    cursor.style.left = `${frame.x(moment)}px`;
    const busy = jobs.filter(job => job.start <= moment && moment < job.end);
    const st = frame.startEpoch, multiDay = st != null && wallDayKey(st) !== wallDayKey(st + frame.end);
    const when = st != null ? `${wallClock(st + moment, { withSec: true, withDate: multiDay })} ${tzLabel(st + moment)} (${clock(moment)} elapsed)` : clock(moment);
    const words = [`${when}: CPU ${fixed(reading.cpu)}%`, `RAM ${fixed(reading.memory_gb)} GB`];
    if (finite(reading.down_mbps)) words.push(`Down ${fixed(reading.down_mbps, 1)} Mbps`);
    if (reading.gpu != null) words.push(`GPU ${fixed(reading.gpu)}%`, `VRAM ${fixed(reading.gpu_memory_gb ?? 0)} GB`);
    const named = busy.slice(0, 4).map(job => `${jobLabel(job)}${job.sample ? ` ${job.sample}` : ""} (${job.threads === 0 ? "network" : plural(job.threads, "thread")})`);
    readout.textContent = `${words.join(", ")}. ${busy.length ? `Running: ${named.join(", ")}${busy.length > 4 ? ` and ${busy.length - 4} more` : ""}.` : "No job running."}`;
    return moment;
  };
  stack.addEventListener("pointermove", event => { if (frame) { const box = stack.getBoundingClientRect(); cursorAt = atMoment(clamp((event.clientX - box.left - GUTTER) / (box.width - GUTTER - EDGE), 0, 1) * frame.end); } });
  stack.addEventListener("pointerleave", () => { if (document.activeElement !== stack) cursor.hidden = true; });
  stack.addEventListener("focus", () => { if (frame) atMoment(cursorAt); });
  stack.addEventListener("blur", () => { cursor.hidden = true; });
  stack.addEventListener("keydown", event => {
    const step = { ArrowRight: 1, ArrowLeft: -1 }[event.key];
    if (event.key === "Home") cursorAt = 0; else if (event.key === "End") cursorAt = frame.end; else if (step) cursorAt = clamp(cursorAt + step * frame.end / 100, 0, frame.end); else return;
    atMoment(cursorAt);
    event.preventDefault();
  });

  holder.append(foldedTables(() => readings, () => jobs));
  holder.update = (r, j, u) => { readings = r; jobs = j; used = u; draw(); if (!cursor.hidden && frame) atMoment(clamp(cursorAt, 0, frame.end)); };
  registerDraw(draw, "run");
  return holder;
}

// The same charts as tables, in a few steps of time, for those who cannot read the charts
function foldedTables(getR, getJ) {
  const box = h("div.folds"), fn = v => (typeof v === "function" ? v() : v);
  const foldT = (title, build) => fold(title, () => tableFrom(build()), { id: title });
  box.append(foldT("Machine usage table", () => {
    const r = fn(getR), step = Math.ceil(r.length / Math.min(12, r.length)), gpu = r.some(x => x.gpu != null), dn = r.some(x => finite(x.down_mbps)), st = runStartEpoch(r);
    const multiDay = st != null && r.length > 0 && wallDayKey(st) !== wallDayKey(st + r.at(-1).t), fmtT = t => (st != null ? wallClock(st + t, { withDate: multiDay }) : clock(t));
    const avg = (c, f) => { const v = c.map(x => x[f]).filter(finite); return v.length ? v.reduce((a, b) => a + b, 0) / v.length : null; };
    const pk = (c, f) => maxFin(c.map(x => x[f])), fmt = (v, u, d = 1) => (v == null ? "–" : `${fixed(v, d)}${u}`), rows = [];
    for (let i = 0; i < r.length; i += step) {
      const c = r.slice(i, i + step);
      rows.push([fmtT(c[0].t), fmtT(c.at(-1).t), fmt(avg(c, "cpu"), "%"), fmt(pk(c, "cpu"), "%"), fmt(pk(c, "memory_gb"), " GB"), ...(dn ? [fmt(avg(c, "down_mbps"), " Mbps"), fmt(pk(c, "down_mbps"), " Mbps")] : []), ...(gpu ? [fmt(avg(c, "gpu"), "%"), fmt(pk(c, "gpu_memory_gb"), " GB")] : [])]);
    }
    return { head: ["From", "To", "CPU average", "CPU peak", "RAM peak", ...(dn ? ["Down avg", "Down peak"] : []), ...(gpu ? ["GPU average", "VRAM peak"] : [])], rows };
  }));
  if (fn(getJ).length) box.append(foldT("Jobs table", () => {
    const all = fn(getJ), r = fn(getR), st = runStartEpoch(r), multiDay = st != null && all.length > 0 && wallDayKey(st) !== wallDayKey(st + top(all.map(j => j.end ?? 0))), fmtT = t => (st != null ? wallClock(st + t, { withDate: multiDay }) : clock(t));
    return { head: ["Job", "Sample", "Threads", "Start", "End", "Took"], rows: all.slice(0, 300).map(j => [jobLabel(j), j.sample || "–", j.threads, fmtT(j.start), fmtT(j.end), clock(j.end - j.start)]), note: all.length > 300 ? `The first 300 of ${number(all.length)} jobs.` : undefined };
  }));
  return box;
}
