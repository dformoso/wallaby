// 48-run: how the run went: the machine over time, the schedule of jobs, settings, versions, time by step, failures.

const GUTTER = 52, EDGE = 12;
const MOMENTS = [1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 14400, 28800];
// Moments of a run, at most one per 90 pixels
function moments(end, pixels) {
  const step = MOMENTS.find(size => end / size <= Math.max(1, pixels / 90)) ?? MOMENTS.at(-1), found = [];
  for (let moment = 0; moment <= end; moment += step) found.push(moment);
  return found;
}

function effectiveRunReadings() {
  const base = RUN.telemetry ?? [];
  if (!liveTelemetry.length) return base;
  const lastBase = base.length ? base.at(-1).t : -1;
  const extra = liveTelemetry.filter(reading => finite(reading?.t) && reading.t > lastBase + 0.5);
  return extra.length ? [...base, ...extra] : base;
}

function effectiveRunUsage(readings) {
  const used = RUN.usage ?? {};
  if (!readings.length) return used;
  const downs = readings.map(r => r.down_mbps).filter(finite);
  const net = downs.length ? { down_mbps_now: downs.at(-1), down_mbps_mean: downs.reduce((a, b) => a + b, 0) / downs.length, down_mbps_peak: top(downs) } : {};
  const lastT = readings.at(-1).t;
  if (used.seconds != null && used.seconds >= lastT - 5 && used.cpu_mean != null) return { ...used, ...net };
  const cpus = readings.map(r => r.cpu).filter(finite).sort((a, b) => a - b);
  const gpus = readings.map(r => r.gpu).filter(finite);
  const gmem = readings.map(r => r.gpu_memory_gb).filter(finite);
  const computed = {
    seconds: lastT,
    cpu_mean: cpus.length ? cpus.reduce((a, b) => a + b, 0) / cpus.length : null,
    cpu_over_90_share: cpus.length ? cpus.filter(v => v >= 90).length / cpus.length : null,
    cpu_p95: cpus.length ? cpus[Math.min(cpus.length - 1, Math.floor((cpus.length - 1) * 0.95))] : null,
    memory_peak_gb: top(readings.map(r => r.memory_gb ?? 0)),
    read_mb_peak: top(readings.map(r => r.read_mb_s ?? 0)),
    write_mb_peak: top(readings.map(r => r.write_mb_s ?? 0)),
    ...(gpus.length ? { gpu_mean: gpus.reduce((a, b) => a + b, 0) / gpus.length, gpu_peak: top(gpus) } : {}),
    ...(gmem.length ? { gpu_memory_peak_gb: top(gmem) } : {}),
  };
  return { ...used, ...computed, ...net };
}

function effectiveRunJobs(readings) {
  const base = [...(RUN.jobs ?? [])];
  if (!liveStages.size || !readings.length) return base;
  const nowT = readings.at(-1).t;
  const stageKind = { reading: "download", scanning: "scan", archiving: "archive", aligning: "recipient", evidence: "evidence" };
  for (const [sampleName, info] of liveStages) {
    const kind = stageKind[info.stage];
    if (!kind) continue;
    if (base.some(job => job.sample === sampleName && jobKind(job) === kind && (job.end ?? 0) >= nowT - 10)) continue;
    const start = clamp(finite(info.since) ? info.since : 0, 0, nowT);
    base.push({ job: `${kind} (live)`, sample: sampleName, start, end: Math.max(nowT, start + 1), threads: kind === "download" ? 0 : (RUN.scan_threads || 1), live: true });
  }
  return base;
}

function viewRun() {
  const root = h("div", { class: "stack" }), readings = effectiveRunReadings(), used = effectiveRunUsage(readings), jobs = effectiveRunJobs(readings);
  const liveMore = liveTelemetry.length > 0 && readings.length > (RUN.telemetry?.length ?? 0);
  root.append(pageHead("Run & machine", `${SAMPLES.length ? plural(SAMPLES.length, "sample") : "No samples"}${used.seconds != null ? ` · ${duration(used.seconds)}` : ""}${RUN.threads ? ` · ${RUN.threads} threads` : ""}${liveMore ? " · live" : ""}`));
  const warn = notices();
  if (warn) root.append(warn);
  if (readings.length) {
    root.append(usageTiles(readings, used));
    root.append(runCharts(readings, jobs, used));
  } else root.append(empty("No machine readings", "Not recorded for this run."));
  const pace = cohortPaceBlock(used, readings);
  if (pace) root.append(pace);
  root.append(runFacts());
  const steps = stepTimes();
  if (steps.length) {
    const totalStepSec = Math.max(1e-6, sum(steps, "total"));
    root.append(block("Time by step", { id: "steps", hint: tipQ("cumulative", "Summed across all samples.") }, sortableTable([
      { key: "step", label: "Step", render: row => row.step, value: row => row.step },
      { key: "samples", label: "Samples", numeric: true, render: row => number(row.count), value: row => row.count },
      { key: "mean", label: "Mean time", numeric: true, render: row => duration(row.mean), value: row => row.mean },
      { key: "total", label: "Total time", numeric: true, render: row => h("span", { class: "step-total" }, h("span", { class: "step-bar", "aria-hidden": "true" }, h("i", { style: { width: `${Math.max(2, row.total / totalStepSec * 100).toFixed(1)}%` } })), duration(row.total)), value: row => row.total },
      { key: "cpu", label: "Processor time", numeric: true, render: row => (row.cpu ? duration(row.cpu) : "–"), value: row => row.cpu },
      { key: "memory", label: "Peak memory", numeric: true, render: row => (row.memory ? `${fixed(row.memory / 1000)} GB` : "–"), value: row => row.memory },
    ], steps, { initial: { key: "total", descending: true }, limit: 30, label: "Time by step", id: "steps-table" })));
  }
  if (jobs.length) {
    const kinds = unique(jobs.map(jobKind)).map(kind => { const list = jobs.filter(job => jobKind(job) === kind); return { kind, count: list.length, total: sum(list, job => job.end - job.start), most: top(list.map(job => job.end - job.start)) }; });
    root.append(block("Jobs by kind", { id: "jobs", hint: [`${plural(jobs.length, "job")} · `, tipQ("downloads", "Downloads use 0 CPU threads (network-bound) and are drawn lighter.")] }, sortableTable([
      { key: "kind", label: "Job", render: row => (JOBS[row.kind]?.[0] ?? row.kind), value: row => row.kind },
      { key: "count", label: "Count", numeric: true, render: row => number(row.count), value: row => row.count },
      { key: "total", label: "Total", numeric: true, render: row => duration(row.total), value: row => row.total },
      { key: "most", label: "Longest", numeric: true, render: row => duration(row.most), value: row => row.most },
    ], kinds, { initial: { key: "total", descending: true }, limit: 20, label: "Jobs by kind", id: "jobs-table" })));
  }
  return finish("The run", root, "run");
}

function usageTiles(readings, used = RUN.usage ?? {}) {
  const threads = readings[0].cores?.length || RUN.threads, memory = META.machine?.memory_gb ?? RUN.memory_gb;
  const activeDl = liveStages.size ? [...liveStages.values()].filter(v => v.stage === "reading").length : SAMPLES.filter(s => stageOf(s) === "reading").length;
  const isLive = liveStages.size > 0 || META.finished === false;
  const dlTile = used.down_mbps_now != null
    ? (isLive
      ? ["Download", used.down_mbps_now >= 0.1 ? `${fixed(used.down_mbps_now, 1)} Mbps` : "Idle (0 Mbps)", `avg ${fixed(used.down_mbps_mean ?? 0, 1)} · peak ${fixed(used.down_mbps_peak ?? 0, 1)} Mbps${activeDl ? ` · ${activeDl} active` : ""}`]
      : ["Download", `${fixed(used.down_mbps_mean ?? 0, 1)} Mbps avg`, `peak ${fixed(used.down_mbps_peak ?? 0, 1)} Mbps`])
    : ["Download", activeDl ? `${activeDl} downloading` : "Idle", activeDl ? "speed starts on next batch" : "no download data"];
  const tiles = [
    ["Avg CPU", used.cpu_mean != null && `${fixed(used.cpu_mean)}%`, threads ? `of ${threads} threads` : ""],
    dlTile,
    [">90% CPU", used.cpu_over_90_share != null && percent(used.cpu_over_90_share), used.cpu_p95 != null ? `p95 ${fixed(used.cpu_p95)}%` : ""],
    ["Peak RAM", used.memory_peak_gb != null && `${fixed(used.memory_peak_gb)} GB`, memory ? `of ${fixed(memory)} GB` : ""],
    ["Avg GPU", used.gpu_mean != null ? `${fixed(used.gpu_mean)}%` : !readings.some(reading => reading.gpu != null) && "None seen",
      used.gpu_mean != null ? `peak ${fixed(used.gpu_peak)}% · ${fixed(used.gpu_memory_peak_gb)} GB VRAM` : "no data"],
    ["Peak disk read", used.read_mb_peak != null && `${number(Math.round(used.read_mb_peak))} MB/s`, used.write_mb_peak != null ? `write ${number(Math.round(used.write_mb_peak))} MB/s` : ""],
    ["Duration", used.seconds != null && clock(used.seconds), "mm:ss"],
  ];
  return facts(tiles.map(([label, value, note]) => ({ label, value: value || null, note })));
}

function cohortPaceBlock(used = RUN.usage ?? {}, readings = RUN.telemetry ?? []) {
  const doneSamples = SAMPLES.filter(sample => stageOf(sample) === "done");
  if (!doneSamples.length) return null;
  const done = doneSamples.length;
  const failed = SAMPLES.filter(sample => stageOf(sample) === "failed").length;
  const target = META.cohort_target || SAMPLES.length;
  const remainingBatch = Math.max(0, SAMPLES.length - done - failed);
  const remainingCohort = Math.max(0, target - done);
  const walls = doneSamples.map(sample => wallTime(sample.name)).filter(finite);
  const meanWall = walls.length ? sum(walls, x => x) / walls.length : null;
  const elapsedSec = used.seconds || (readings.at(-1)?.t ?? 0);
  const ratePerHour = elapsedSec > 60 ? done / (elapsedSec / 3600) : null;
  const etaBatch = remainingBatch > 0 && ratePerHour ? remainingBatch / ratePerHour * 3600 : null;
  const etaCohort = target > SAMPLES.length && remainingCohort > 0 && ratePerHour ? remainingCohort / ratePerHour * 3600 : null;
  const items = [
    { label: "Cohort progress", value: `${number(done)} / ${number(target)} WGS`, note: `${fixed(clamp(done / Math.max(1, target) * 100, 0, 100), 1)}%${failed ? ` · ${number(failed)} failed` : ""}` },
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
    ["Machine", [machine.cpus && `${machine.cpus} threads`, machine.memory_gb && `${machine.memory_gb} GB`, machine.gpu].filter(Boolean).join(", ")],
    ["System", machine.system],
    ["Threads allowed", RUN.threads ? `${RUN.threads}` : ""], ["Memory allowed", RUN.memory_gb ? `${RUN.memory_gb} GB` : ""],
    ["Threads for each scan", RUN.scan_threads], ["Samples at once", RUN.samples_in_flight], ["Downloads at once", RUN.downloads], ["Disk allowed for reads", RUN.disk_gb ? `${RUN.disk_gb} GB` : ""],
    ["Aligner", RUN.aligner], ["Calling", META.calling ? `gap ${META.calling.gap}, merge ${META.calling.merge_gap}, alpha ${META.calling.alpha ?? "–"}` : ""],
    ...Object.entries(META.versions ?? {}),
  ];
  const list = h("dl", { class: "pairs" });
  for (const [name, value] of rows) if (value !== undefined && value !== "" && value !== null) list.append(h("div", null, h("dt", null, name), h("dd", null, String(value))));
  return block("Settings and versions", { id: "settings" }, list);
}

// Time by step, from what each sample's tools took
function stepTimes() {
  const steps = new Map();
  for (const sample of SAMPLES) {
    for (const [phase, tools] of Object.entries(sample.profile ?? {})) {
      for (const tool of tools ?? []) {
        const key = `${phase}: ${tool.name}`, row = steps.get(key) ?? { step: key, count: 0, total: 0, cpu: 0, memory: 0 };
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
  const holder = block("The machine over time", { id: "machine" });
  const readout = h("output", { class: "readout", "aria-live": "polite" }, "Hover or use ←/→ to inspect.");
  const stack = h("div", { class: "rungraph", tabindex: "0", role: "group", "aria-label": "Charts of the run over time, aligned: processor, memory, graphics card, schedule of jobs and each processor thread. Left and right arrow keys read a moment in time." });
  const lines = s("svg", { role: "img", "aria-label": "Processor, memory and graphics card use over the run" }), gantt = s("svg", { role: "img", "aria-label": "Schedule of jobs over the run" });
  const legend = h("ul", { class: "legend", style: { paddingLeft: `${GUTTER}px` } }), heat = h("canvas", { role: "img" }), axis = s("svg", { role: "img", "aria-label": "Time since the run began" }), cursor = h("div", { class: "cursor", hidden: "" });
  stack.append(lines, gantt, legend, heat, axis, cursor);
  holder.append(readout, stack);
  let frame = null, cursorAt = 0;

  const grid = (svg, from, to) => { for (const moment of moments(frame.end, frame.width - GUTTER - EDGE)) svg.append(s("line", { class: "grid", x1: frame.x(moment), x2: frame.x(moment), y1: from, y2: to })); };
  const draw = () => {
    const width = stack.clientWidth || 800, end = Math.max(1, readings.at(-1).t, top(jobs.map(job => job.end ?? 0)));
    frame = { width, end, x: moment => GUTTER + moment / end * (width - GUTTER - EDGE) };
    drawLines(); drawGantt(); drawHeat(); drawAxis();
  };

  // processor, memory and graphics card, one small chart each so that none needs a scale of its own
  const drawLines = () => {
    lines.replaceChildren();
    const { width, x } = frame, threads = readings[0].cores?.length || RUN.threads, graphics = readings.some(reading => reading.gpu != null), hasDown = readings.some(reading => finite(reading.down_mbps));
    const memory = Math.max(1, META.machine?.memory_gb ?? RUN.memory_gb ?? 0, top(readings.map(reading => reading.memory_gb ?? 0)));
    const downMax = hasDown ? Math.max(60, Math.ceil(top(readings.map(reading => reading.down_mbps ?? 0)) * 1.15 / 10) * 10) : 60;
    const panels = [
      { title: `CPU (${threads} threads)`, unit: "%", value: reading => reading.cpu, max: 100, height: 112, line: 90 },
      ...(hasDown ? [{ title: "Download", unit: "Mbps", value: reading => reading.down_mbps, max: downMax, height: 82, line: 50, lineLabel: "50 Mbps" }] : []),
      { title: "RAM", unit: "GB", value: reading => reading.memory_gb, max: memory, height: 82 },
      ...(graphics ? [{ title: "GPU", unit: "%", value: reading => reading.gpu, max: 100, height: 82 },
        { title: "VRAM", unit: "GB", value: reading => reading.gpu_memory_gb, max: Math.max(1, Math.ceil(top(readings.map(reading => reading.gpu_memory_gb ?? 0)) * 1.25)), height: 74 }] : []),
    ];
    const total = panels.reduce((all, panel) => all + panel.height + 8, 0);
    lines.setAttribute("height", total);
    grid(lines, 0, total);
    let at = 0;
    for (const panel of panels) {
      const base = at + panel.height - 4, ceiling = at + 26, y = value => base - clamp(value / panel.max, 0, 1) * (base - ceiling);
      lines.append(s("text", { x: GUTTER, y: at + 16, class: "strong" }, `${panel.title} (${panel.unit})`));
      for (const tick of [0, panel.max / 2, panel.max]) {
        lines.append(s("line", { x1: GUTTER, x2: width - EDGE, y1: y(tick), y2: y(tick), stroke: tick ? "var(--line-2)" : "var(--edge)", "stroke-dasharray": tick ? "2 4" : "none" }), s("text", { x: GUTTER - 8, y: y(tick) + 4, "text-anchor": "end", class: "num" }, number(Number(fixed(tick)))));
      }
      const valid = readings.filter(reading => panel.value(reading) != null);
      if (valid.length) {
        const segs = [];
        for (const reading of valid) {
          const prev = segs.at(-1)?.at(-1);
          if (!prev || reading.t - prev.t > 30) segs.push([reading]);
          else segs.at(-1).push(reading);
        }
        for (const seg of segs) {
          const pts = seg.map(reading => `${x(reading.t)} ${y(panel.value(reading))}`);
          const line = pts.join("L");
          lines.append(s("path", { d: `M${x(seg[0].t)} ${base}L${line}L${x(seg.at(-1).t)} ${base}Z`, fill: "var(--ink)", "fill-opacity": 0.1 }), s("path", { d: `M${line}`, fill: "none", stroke: "var(--ink)", "stroke-width": 1.75, "stroke-linejoin": "round" }));
        }
      }
      if (panel.line) lines.append(s("line", { x1: GUTTER, x2: width - EDGE, y1: y(panel.line), y2: y(panel.line), stroke: "var(--ink-2)", "stroke-dasharray": "6 4" }), s("text", { x: width - EDGE, y: y(panel.line) - 5, "text-anchor": "end", class: "halo" }, panel.lineLabel ?? `${panel.line}${panel.unit}`));
      at += panel.height + 8;
    }
  };

  // jobs packed into as few rows as they need: a sample's steps share a row, and a row is reused once it is free
  const drawGantt = () => {
    gantt.replaceChildren();
    const owners = new Map();
    for (const job of jobs) {
      const own = owners.get(job.sample || job.job) ?? { start: job.start, end: job.end, jobs: [] };
      own.start = Math.min(own.start, job.start);
      own.end = Math.max(own.end, job.end);
      own.jobs.push(job);
      owners.set(job.sample || job.job, own);
    }
    const rows = [];
    for (const own of [...owners.values()].sort((a, b) => a.start - b.start)) {
      let row = rows.find(each => each.end <= own.start);
      if (!row) rows.push(row = { end: 0, jobs: [] });
      row.jobs.push(...own.jobs);
      row.end = own.end;
    }
    gantt.setAttribute("height", 28 + rows.length * 22);
    grid(gantt, 0, 28 + rows.length * 22);
    gantt.append(s("text", { x: GUTTER, y: 18, class: "strong" }, `Jobs (${plural(rows.length, "row")})`));
    rows.forEach((row, index) => {
      for (const job of row.jobs) {
        const from = frame.x(job.start), to = Math.max(from + 2, frame.x(job.end)), wait = job.threads === 0;
        const bar = s("rect", { x: from, y: 26 + index * 22, width: to - from, height: 17, rx: 2, fill: (JOBS[jobKind(job)] ?? [0, "var(--quiet)"])[1], "fill-opacity": wait ? 0.55 : 1, stroke: wait ? "var(--ink-3)" : "var(--bg)", "stroke-dasharray": wait ? "3 2" : "none", "stroke-width": 1 });
        tipOn(bar, () => [`${job.job}${job.sample ? ` ${job.sample}` : ""}`, `${clock(job.start)}–${clock(job.end)}, ${wait ? "0 threads (network-bound)" : plural(job.threads, "thread")}`, job.gb ? size(job.gb) : ""].filter(Boolean));
        gantt.append(bar);
        if (jobKind(job) === "scan" && job.sample && to - from > job.sample.length * 7 + 16) gantt.append(s("text", { x: from + 8, y: 38 + index * 22, style: { fill: "#191919" }, class: "strong" }, job.sample));
      }
    });
    legend.replaceChildren(...unique(jobs.map(jobKind)).map(kind => h("li", null, h("span", null, h("i", { style: { background: JOBS[kind]?.[1] ?? "var(--quiet)", height: "12px" } }), JOBS[kind]?.[0] ?? kind))));
  };

  // each processor thread over time, on a canvas because there can be thousands of cells
  const drawHeat = () => {
    const threads = top(readings.map(reading => reading.cores?.length ?? 0));
    heat.hidden = !threads;
    if (!threads) return;
    const { width, x } = frame, cell = clamp(Math.floor(192 / threads), 3, 10), top0 = 26, height = top0 + threads * cell + 6, scale = devicePixelRatio || 1;
    heat.width = width * scale;
    heat.height = height * scale;
    heat.style.height = `${height}px`;
    const context = heat.getContext("2d");
    context.scale(scale, scale);
    const ink = css("--ink"), quiet = css("--ink-2");
    context.font = "600 13px system-ui, sans-serif";
    context.fillStyle = ink;
    context.fillText(`Per-thread CPU (${threads})`, GUTTER, 16);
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
    readings.forEach((reading, index) => {
      const from = x(reading.t), to = index + 1 < readings.length ? Math.min(x(readings[index + 1].t), x(reading.t + 5)) : x(Math.min(frame.end, reading.t + 5));
      reading.cores?.forEach((busy, thread) => {
        if (!busy) return;
        context.globalAlpha = Math.min(1, busy / 100);
        context.fillRect(from, top0 + thread * cell, Math.max(1, to - from) + 0.5, cell - (cell > 5 ? 1 : 0));
      });
    });
    context.globalAlpha = 1;
    heat.setAttribute("aria-label", `Busy share of each of ${threads} processor threads over the run, one row per thread. The average over all threads was ${fixed(used.cpu_mean ?? 0)} percent.`);
  };
  const drawAxis = () => {
    axis.replaceChildren();
    axis.setAttribute("height", 46);
    for (const moment of moments(frame.end, frame.width - GUTTER - EDGE)) {
      axis.append(s("line", { class: "axis", x1: frame.x(moment), x2: frame.x(moment), y1: 0, y2: 6 }), s("text", { x: Math.min(frame.x(moment), frame.width - 14), y: 22, "text-anchor": moment ? "middle" : "start", class: "num" }, clock(moment)));
    }
    axis.append(s("text", { x: GUTTER, y: 40 }, "Elapsed time (mm:ss)"));
  };

  // what the charts say at one moment, from a pointer or the arrow keys
  const atMoment = moment => {
    const reading = readings.reduce((best, each) => (Math.abs(each.t - moment) < Math.abs(best.t - moment) ? each : best));
    cursor.hidden = false;
    cursor.style.left = `${frame.x(moment)}px`;
    const busy = jobs.filter(job => job.start <= moment && moment < job.end);
    const words = [`${clock(moment)}: CPU ${fixed(reading.cpu)}%`, `RAM ${fixed(reading.memory_gb)} GB`];
    if (finite(reading.down_mbps)) words.push(`Down ${fixed(reading.down_mbps, 1)} Mbps`);
    if (reading.gpu != null) words.push(`GPU ${fixed(reading.gpu)}%`, `VRAM ${fixed(reading.gpu_memory_gb ?? 0)} GB`);
    const named = busy.slice(0, 4).map(job => `${job.job}${job.sample ? ` ${job.sample}` : ""} (${job.threads === 0 ? "no threads" : plural(job.threads, "thread")})`);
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

  holder.append(foldedTables(readings, jobs));
  registerDraw(draw, "run");
  return holder;
}

// The same charts as tables, in a few steps of time, for those who cannot read the charts
function foldedTables(readings, jobs) {
  const box = h("div", { class: "folds" }), size1 = Math.ceil(readings.length / Math.min(12, readings.length)), graphics = readings.some(reading => reading.gpu != null), hasDown = readings.some(reading => finite(reading.down_mbps));
  const mean = (chunk, field) => chunk.reduce((all, reading) => all + (reading[field] ?? 0), 0) / chunk.length, peak = (chunk, field) => top(chunk.map(reading => reading[field] ?? 0));
  const rows = [];
  for (let at = 0; at < readings.length; at += size1) {
    const chunk = readings.slice(at, at + size1);
    rows.push([clock(chunk[0].t), clock(readings[Math.min(readings.length - 1, at + size1)].t), `${fixed(mean(chunk, "cpu"))}%`, `${fixed(peak(chunk, "cpu"))}%`, `${fixed(peak(chunk, "memory_gb"))} GB`, ...(hasDown ? [`${fixed(mean(chunk, "down_mbps"), 1)} Mbps`, `${fixed(peak(chunk, "down_mbps"), 1)} Mbps`] : []), ...(graphics ? [`${fixed(mean(chunk, "gpu"))}%`, `${fixed(peak(chunk, "gpu_memory_gb"))} GB`] : [])]);
  }
  const folded = (title, table) => fold(title, () => tableFrom(table), { id: title });
  box.append(folded("Machine usage table", { head: ["From", "To", "CPU average", "CPU peak", "RAM peak", ...(hasDown ? ["Down avg", "Down peak"] : []), ...(graphics ? ["GPU average", "VRAM peak"] : [])], rows }));
  if (jobs.length) box.append(folded("Jobs table", { head: ["Job", "Sample", "Threads", "Start", "End", "Took"], rows: jobs.slice(0, 300).map(job => [job.job, job.sample || "–", job.threads, clock(job.start), clock(job.end), clock(job.end - job.start)]) }));
  return box;
}
