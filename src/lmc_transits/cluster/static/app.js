"use strict";

// ---------------------------------------------------------------- helpers
const $ = (s, el = document) => el.querySelector(s);
const esc = (x) => String(x ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const num = (x, d = 2) => (x === null || x === undefined || Number.isNaN(x) ? "–" : Number(x).toFixed(d));
const int = (x) => (x === null || x === undefined ? "–" : Number(x).toLocaleString());
const ago = (ts) => {
  if (!ts) return "–";
  const s = Date.now() / 1000 - ts;
  if (s < 60) return `${Math.max(0, Math.round(s))}s ago`;
  if (s < 3600) return `${Math.round(s / 60)}m ago`;
  if (s < 86400) return `${(s / 3600).toFixed(1)}h ago`;
  return `${(s / 86400).toFixed(1)}d ago`;
};
const dur = (s) => (s == null ? "–" : s < 120 ? `${s.toFixed(1)} s` : s < 7200 ? `${(s / 60).toFixed(1)} min` : `${(s / 3600).toFixed(1)} h`);

// Estimated completion from the job's recent throughput (server: Store.job_eta).
function finishAt(ts) {
  const d = new Date(ts * 1000), now = new Date();
  const t = d.toLocaleTimeString([], { hour: "2-digit", minute: "2-digit" });
  return d.toDateString() === now.toDateString() ? t : `${d.toLocaleDateString([], { weekday: "short", month: "short", day: "numeric" })} ${t}`;
}
function etaText(e, long = false) {
  if (!e) return "";
  if (!e.eta_s) {
    if (e.state === "starting") return "just started: no rate yet";
    return e.behind ? `queued behind ${e.behind.join(", ")}: starts ~${finishAt(e.starts_at)}` : "waiting for workers (none online?)";
  }
  const w = e.workers.length;
  return `≈ ${dur(e.eta_s)} left · done ~${finishAt(e.finish_at)}` + (long ? ` · ${int(Math.round(e.rate_per_h))} tasks/h over the last ${Math.round(e.window_s / 60)} min on ${w} worker${w === 1 ? "" : "s"}` : "");
}

function token() { try { return localStorage.getItem("lmc_token"); } catch { return null; } }
function setToken(t) { try { t ? localStorage.setItem("lmc_token", t) : localStorage.removeItem("lmc_token"); } catch {} }

async function api(path, opts = {}) {
  const headers = { ...(opts.headers || {}) };
  if (opts.auth) headers.Authorization = `Bearer ${token()}`;
  if (opts.body) headers["Content-Type"] = "application/json";
  const r = await fetch(path, { method: opts.method || "GET", headers, body: opts.body ? JSON.stringify(opts.body) : undefined });
  if (!r.ok) throw new Error(`${r.status} ${await r.text()}`);
  return r.json();
}

function toast(msg) {
  const t = $("#toast");
  t.textContent = msg;
  t.classList.remove("hidden");
  clearTimeout(toast._t);
  toast._t = setTimeout(() => t.classList.add("hidden"), 3000);
}

async function act(path, body) {
  if (!token()) { toast("Set the admin token first"); return; }
  try { await api(path, { method: "POST", body, auth: true }); toast("Done"); refresh(); }
  catch (e) { toast(`Failed: ${e.message}`); }
}

// ---------------------------------------------------------------- auth button
async function renderAuth() {
  const b = $("#authbtn");
  if (!token()) { b.textContent = "Set admin token"; return; }
  try { await api("/api/auth/check", { auth: true }); b.textContent = "Admin ✓"; }
  catch { b.textContent = "Token rejected"; }
}
$("#authbtn").onclick = () => {
  const t = prompt("Admin token (from ~/.config/lmc-transits/token on the coordinator). Leave empty to clear.", "");
  if (t === null) return;
  setToken(t.trim() || null);
  renderAuth(); refresh();
};

// ---------------------------------------------------------------- router
let timer = null;
let chart = null;
const routes = [
  [/^#?\/?$/, overview, "overview"],
  [/^#\/job\/(.+)$/, jobView, "overview"],
  [/^#\/candidates$/, candidates, "candidates"],
  [/^#\/sky(?:\/([^/]+))?(?:\/(\d+))?(?:\/(globe|inside|galaxy))?$/, skyPage, "sky"],
  [/^#\/guide(?:\/([A-Za-z0-9._-]+))?$/, guidePage, "guide"],
  [/^#\/shortlist$/, shortlistPage, "shortlist"],
  [/^#\/findings$/, findingsPage, "findings"],
];
function route() {
  clearInterval(timer);
  stopSky();
  document.body.classList.remove("fullbleed");
  const h = location.hash || "#/";
  for (const [re, fn, nav] of routes) {
    const m = h.match(re);
    if (m) {
      document.querySelectorAll("nav a").forEach((a) => a.classList.toggle("active", a.dataset.nav === nav));
      current = () => fn(...m.slice(1).map((x) => (x === undefined ? undefined : decodeURIComponent(x))));
      current();
      // pages that poll on their own (or shouldn't be re-rendered under the user) are excluded
      if (fn !== candidates && fn !== skyPage && fn !== guidePage && fn !== shortlistPage && fn !== findingsPage) timer = setInterval(() => current(), 5000);
      return;
    }
  }
}
let current = () => {};
function refresh() { current(); }
window.addEventListener("hashchange", route);

// ---------------------------------------------------------------- overview
function progress(c, total) {
  const pct = (n) => (total ? (100 * (n || 0)) / total : 0);
  const d = pct(c.done), r = pct(c.leased), f = pct((c.failed || 0) + (c.cancelled || 0));
  return `<div class="bar" title="${int(c.done || 0)} done, ${int(c.leased || 0)} running, ${int(c.pending || 0)} pending, ${int(c.failed || 0)} failed">
    <span class="done" style="left:0;width:${d}%"></span>
    <span class="run" style="left:${d}%;width:${r}%"></span>
    <span class="fail" style="left:${d + r}%;width:${f}%"></span></div>`;
}

function workerRow(w, admin, serverVer) {
  const st = w.stats || {};
  const state = !w.online ? "off" : st.draining ? "drain" : "on";
  const gpu = st.gpu ? `${num(st.gpu.util, 0)}% · ${num(st.gpu.temp_c, 0)}°C` : (w.info.gpu ? "idle" : "–");
  const ver = w.info.code_version || "?";
  return `<tr>
    <td><span class="dot ${state}"></span><b>${esc(w.id)}</b><div class="muted">${esc(w.info.platform || "")}</div></td>
    <td>${w.online ? (st.draining ? "draining" : "online") : "offline"}<div class="muted">${ago(w.last_seen)}</div></td>
    <td>${int(w.info.slots)} CPU${w.info.gpu_slots ? ` + ${w.info.gpu_slots} GPU` : ""}<div class="muted">${esc(w.info.gpu || "")}</div></td>
    <td>${int(w.leased)}</td>
    <td>${int(w.done_24h)}</td>
    <td>${num(st.cpu_percent, 0)}% / ${num(st.mem_percent, 0)}%${st.disk_free_gb != null ? `<div class="muted" style="${st.disk_low ? "color:var(--bad)" : ""}" title="free disk where the cache lives · cache size / limit">disk ${num(st.disk_free_gb, 0)} GB free · cache ${num(st.cache_gb, 1)}/${num(st.cache_max_gb, 0)} GB${st.disk_low ? " · paused: low disk" : ""}</div>` : ""}</td>
    <td>${gpu}</td>
    <td class="mono">${esc(ver)}${w.stale_code ? ` <span class="pill warn" title="coordinator runs ${esc(serverVer)}">stale</span>` : ""}</td>
    <td>${admin ? `<div class="actions">
      <button class="btn small" onclick="act('/api/workers/${encodeURIComponent(w.id)}/command',{command:'drain'})">Drain</button>
      <button class="btn small danger" onclick="act('/api/workers/${encodeURIComponent(w.id)}/command',{command:'stop'})">Stop</button>
      <button class="btn small" onclick="act('/api/workers/${encodeURIComponent(w.id)}/command',{command:null})">Clear</button></div>` : ""}</td>
  </tr>`;
}

function jobRow(j, admin) {
  const c = j.counts, disp = j.dispositions || {};
  const ds = Object.entries(disp).map(([k, v]) => `<span class="pill ${esc(k)}">${esc(k)} ${int(v)}</span>`).join(" ")
    + knownSummary(j.candidates_known);
  return `<tr class="click" title="${esc(Guide.jobShort(j))}" onclick="location.hash='#/job/${encodeURIComponent(j.id)}'">
    <td><b>${esc(j.id)}</b><div class="muted">${esc(j.kind)}${j.description ? " · " + esc(j.description) : ""}</div></td>
    <td><span class="pill ${esc(j.status)}">${esc(j.status)}</span></td>
    <td>${progress(c, j.total)}<div class="muted">${int(c.done || 0)} / ${int(j.total)} tasks${c.failed ? ` · <span style="color:var(--bad)">${int(c.failed)} failed</span>` : ""}</div>${j.eta ? `<div class="muted">${esc(etaText(j.eta))}</div>` : ""}</td>
    <td>${ds || '<span class="muted">–</span>'}</td>
    <td onclick="event.stopPropagation()">${admin ? `<div class="actions">
      ${j.status === "active" ? `<button class="btn small" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'pause'})">Pause</button>` : `<button class="btn small" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'resume'})">Resume</button>`}
      ${c.failed ? `<button class="btn small" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'retry'})">Retry failed</button>` : ""}
      <button class="btn small danger" onclick="if(confirm('Cancel all pending tasks of ${esc(j.id)}?'))act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'cancel'})">Cancel</button></div>` : ""}</td>
  </tr>`;
}

// Known-object check summary of a job's candidates ("12 new · 40 known …").
const KNOWN_LABEL = { new: "new", known_planet: "known planet", toi: "TOI", known_fp: "known FP", known_eb: "known EB",
  contaminated: "contaminated", known_host: "known host, new period", known_variable: "known variable",
  known_pc: "candidate elsewhere", known_binary: "known binary",
  systematic: "systematic", unchecked: "not checked" };
function knownPill(k) {
  if (!k) return '<span class="pill known unchecked">not checked</span>';
  return `<span class="pill known k-${esc(k)}" title="known-object check">${esc(KNOWN_LABEL[k] || k)}</span>`;
}
function knownSummary(kn) {
  if (!kn || !Object.keys(kn).length) return "";
  const order = ["new", "known_host", "known_pc", "toi", "known_planet", "contaminated", "known_eb", "known_fp", "known_binary", "known_variable", "systematic"];
  return `<div class="muted" style="margin-top:4px;font-size:12px">candidates: ${order.filter((k) => kn[k])
    .map((k) => `<span class="kdot k-${k}"></span>${int(kn[k])} ${esc(KNOWN_LABEL[k])}`).join(" · ")}</div>`;
}

async function overview() {
  let d;
  try { d = await api("/api/overview"); } catch (e) { $("#view").innerHTML = `<div class="panel">Coordinator unreachable: ${esc(e.message)}</div>`; return; }
  $("#codever").textContent = `code ${d.code_version}`;
  const admin = !!token();
  const online = d.workers.filter((w) => w.online);
  const cpu = online.reduce((a, w) => a + (w.info.slots || 0), 0);
  const gpu = online.reduce((a, w) => a + (w.info.gpu_slots || 0), 0);
  const t = d.totals;
  const objs24 = d.throughput.reduce((a, r) => a + (r.objs || 0), 0);
  const cands = d.jobs.reduce((a, j) => a + ((j.dispositions || {}).candidate || 0), 0);
  const html = `
  <div class="grid cards">
    <div class="card"><div class="k">Workers online</div><div class="v">${online.length}<span class="muted" style="font-size:15px"> / ${d.workers.length}</span></div><div class="s">${cpu} CPU · ${gpu} GPU slots</div></div>
    <div class="card"><div class="k">Running</div><div class="v">${int(t.leased || 0)}</div><div class="s">${int(t.pending || 0)} pending</div></div>
    <div class="card"><div class="k">Tasks done</div><div class="v">${int(t.done || 0)}</div><div class="s" style="${t.failed ? "color:var(--bad)" : ""}">${int(t.failed || 0)} failed</div></div>
    <div class="card"><div class="k">Stars searched, 24 h</div><div class="v">${int(objs24)}</div><div class="s">across all jobs</div></div>
    <div class="card"><div class="k">Candidates</div><div class="v">${int(cands)}</div><div class="s"><a href="#/candidates">review →</a></div></div>
    <div class="card hi"><div class="k">Shortlist</div><div class="v" id="ov-short">…</div><div class="s"><a href="#/shortlist">survived every check →</a></div></div>
  </div>
  ${nowRunning(d.jobs)}
  <div class="panel"><h2>Jobs</h2>${d.jobs.length ? `<table><thead><tr><th>Job</th><th>Status</th><th>Progress</th><th>Results</th><th></th></tr></thead><tbody>${d.jobs.map((j) => jobRow(j, admin)).join("")}</tbody></table>` : '<div class="empty">No jobs yet. Submit one with <span class="mono">lmc halo …</span> or <span class="mono">lmc sim submit</span>.</div>'}</div>
  <div class="panel"><h2>Workers</h2>${d.workers.length ? `<table><thead><tr><th>Worker</th><th>State</th><th>Slots</th><th>Running</th><th>Done 24h</th><th>CPU / mem / disk</th><th>GPU</th><th>Code</th><th></th></tr></thead><tbody>${d.workers.map((w) => workerRow(w, admin, d.code_version)).join("")}</tbody></table>` : '<div class="empty">No workers have connected yet. Start one with <span class="mono">lmc worker</span>.</div>'}</div>
  <div class="grid two">
    <div class="panel"><h2>Throughput, last 24 h <span class="muted">(stars per 10 min)</span></h2><div class="chartbox"><canvas id="tput"></canvas></div></div>
    <div class="panel"><h2>Activity</h2><div class="events">${d.events.map((e) => `<div class="${esc(e.level)}"><span class="muted">${new Date(e.ts * 1000).toLocaleTimeString()}</span> ${esc(e.message)}</div>`).join("")}</div></div>
  </div>`;
  $("#view").innerHTML = html;
  drawThroughput(d.throughput);
  shortlistCount().then((n) => { const el = $("#ov-short"); if (el) el.textContent = n == null ? "–" : int(n); });
}

// What the cluster is doing right now, in words.
function nowRunning(jobs) {
  const act = jobs.filter((j) => j.status === "active" && ((j.counts.pending || 0) + (j.counts.leased || 0)) > 0);
  const body = act.length ? act.map((j) => {
    const left = (j.counts.pending || 0) + (j.counts.leased || 0);
    return `<div class="now"><a href="#/job/${encodeURIComponent(j.id)}"><b>${esc(j.id)}</b></a>
      <span class="muted">${int(j.counts.done || 0)} / ${int(j.total)} done · ${int(j.counts.leased || 0)} running · ${int(left)} left</span>
      ${j.eta ? `<div class="muted">${esc(etaText(j.eta, true))}</div>` : ""}
      <div>${esc(Guide.jobShort(j))}</div></div>`;
  }).join("") : '<div class="muted">Nothing queued: the workers are idle.</div>';
  return `<div class="panel"><h2>Happening now <a class="muted" style="font-size:13px;font-weight:normal" href="#/guide">how the search works →</a></h2>${body}</div>`;
}

function drawThroughput(rows) {
  const el = $("#tput");
  if (!el || !window.Chart) return;
  const kinds = [...new Set(rows.map((r) => r.kind))];
  const buckets = [...new Set(rows.map((r) => r.b))].sort((a, b) => a - b);
  const css = getComputedStyle(document.documentElement);
  const palette = [css.getPropertyValue("--accent"), css.getPropertyValue("--ok"), css.getPropertyValue("--warn"), "#9b6bd6"];
  const data = {
    labels: buckets.map((b) => new Date(b * 1000).toLocaleTimeString([], { hour: "2-digit", minute: "2-digit" })),
    datasets: kinds.map((k, i) => ({ label: k, backgroundColor: palette[i % palette.length].trim(),
      data: buckets.map((b) => { const r = rows.find((x) => x.b === b && x.kind === k); return r ? (r.objs || r.n) : 0; }) })),
  };
  if (chart) chart.destroy();
  chart = new Chart(el, { type: "bar", data, options: { animation: false, maintainAspectRatio: false,
    plugins: { legend: { labels: { color: css.getPropertyValue("--muted") } } },
    scales: { x: { stacked: true, ticks: { color: css.getPropertyValue("--muted"), maxTicksLimit: 12 }, grid: { display: false } },
              y: { stacked: true, ticks: { color: css.getPropertyValue("--muted") }, grid: { color: css.getPropertyValue("--border") } } } } });
}

// ---------------------------------------------------------------- job view
async function jobView(id) {
  let j;
  try { j = await api(`/api/jobs/${encodeURIComponent(id)}`); } catch (e) { $("#view").innerHTML = `<div class="panel">${esc(e.message)}</div>`; return; }
  const admin = !!token();
  const s = j.stats || {};
  const e = j.eta;
  $("#view").innerHTML = `
  <div class="panel"><a href="#/">← Overview</a>
    <h2 style="margin-top:10px">${esc(j.id)} <span class="pill ${esc(j.status)}">${esc(j.status)}</span></h2>
    <div class="muted">${esc(j.kind)} · created ${new Date(j.created * 1000).toLocaleString()}${j.description ? " · " + esc(j.description) : ""}</div>
    <div style="margin:12px 0">${progress(j.counts, j.total)}</div>
    <div class="grid cards">
      <div class="card"><div class="k">Done</div><div class="v">${int(j.counts.done || 0)}</div><div class="s">of ${int(j.total)} tasks</div></div>
      <div class="card"><div class="k">Running</div><div class="v">${int(j.counts.leased || 0)}</div><div class="s">${int(j.counts.pending || 0)} pending</div></div>
      <div class="card"><div class="k">Stars searched</div><div class="v">${int(s.objs || 0)}</div><div class="s">mean ${dur(s.mean)} per task</div></div>
      <div class="card"><div class="k">Estimated finish</div><div class="v">${e && e.eta_s ? dur(e.eta_s) : "–"}</div><div class="s">${e ? (e.eta_s ? `~${esc(finishAt(e.finish_at))} · ${int(Math.round(e.rate_per_h))} tasks/h on ${e.workers.length} worker${e.workers.length === 1 ? "" : "s"} (last ${Math.round(e.window_s / 60)} min)` : esc(etaText(e))) : "finished"}</div></div>
    </div>
    <div class="actions">
      <a class="btn" href="#/candidates" onclick="sessionStorage.setItem('job','${esc(j.id)}')">View results</a>
      ${admin ? `${j.status === "active" ? `<button class="btn" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'pause'})">Pause</button>` : `<button class="btn" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'resume'})">Resume</button>`}
      <button class="btn" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'retry'})">Retry failed</button>` : ""}
    </div>
  </div>
  <div class="panel"><h2>What this job does</h2>${Guide.jobInfo(j)}</div>
  <div class="panel"><h2>Running (${j.running.length})</h2>${j.running.length ? `<table><thead><tr><th>Working on</th><th>Worker</th><th>Started</th><th>Attempt</th><th>Task</th></tr></thead><tbody>
    ${j.running.map((r) => `<tr><td>${esc(r.what || "")}</td><td>${esc(r.worker_id)}</td><td>${ago(r.started)}</td><td>${r.attempts}</td><td class="mono muted">${esc(r.id)}</td></tr>`).join("")}</tbody></table>` : '<div class="empty">Nothing running.</div>'}</div>
  <div class="panel"><h2>Just finished</h2>${(j.recent || []).length ? `<table><thead><tr><th>Worked on</th><th>Outcome</th><th>Worker</th><th>Took</th><th>Finished</th></tr></thead><tbody>
    ${j.recent.map((r) => `<tr><td>${esc(r.what || "")}</td><td>${r.results.length ? r.results.map((x) => `<span class="pill ${esc(x.disposition)}">${esc(x.disposition)}</span>${x.snr != null ? ` SNR ${num(x.snr, 1)}` : ""}${x.period != null ? ` · P ${num(x.period, 3)} d` : ""}`).join("<br>") : '<span class="muted">nothing found (noise)</span>'}</td>
      <td>${esc(r.worker_id || "")}</td><td>${dur(r.runtime_s)}</td><td>${ago(r.finished)}</td></tr>`).join("")}</tbody></table>` : '<div class="empty">Nothing finished yet.</div>'}</div>
  <div class="panel"><h2>Failed (${j.failures.length})</h2>${j.failures.length ? j.failures.map((f) => `<details><summary class="mono">${esc(f.id)} · ${esc(f.worker_id || "")} · ${ago(f.finished)} · ${esc((f.error || "").trim().split("\n").pop().slice(0, 160))}</summary><pre>${esc(f.error)}</pre></details>`).join("") : '<div class="empty">No failures.</div>'}</div>
  ${j.retrying.length ? `<div class="panel"><h2>Waiting to retry (${j.retrying.length})</h2>${j.retrying.map((f) => `<details><summary class="mono">${esc(f.id)} · attempt ${f.attempts} · ${esc((f.error || "").trim().split("\n").pop().slice(0, 160))}</summary><pre>${esc(f.error)}</pre></details>`).join("")}</div>` : ""}`;
}

// ---------------------------------------------------------------- results / candidates
let candState = { job: "", disposition: "candidate", known: "", vet: "", min_snr: "", q: "", sort: "snr", offset: 0 };

async function candidates() {
  const saved = sessionStorage.getItem("job");
  if (saved) { candState.job = saved; sessionStorage.removeItem("job"); }
  let jobs = [];
  try { jobs = (await api("/api/overview")).jobs; } catch {}
  const p = new URLSearchParams();
  for (const [k, v] of Object.entries(candState)) if (v !== "" && v !== null) p.set(k, v);
  p.set("limit", 200);
  let d;
  try { d = await api(`/api/results?${p}`); } catch (e) { $("#view").innerHTML = `<div class="panel">${esc(e.message)}</div>`; return; }
  const opts = (vals, cur) => vals.map(([v, l]) => `<option value="${esc(v)}" ${v === cur ? "selected" : ""}>${esc(l)}</option>`).join("");
  let helpOpen = false;
  try { helpOpen = localStorage.getItem("lmc_results_help") === "1"; } catch {}
  $("#view").innerHTML = `
  <details class="panel info" ${helpOpen ? "open" : ""} ontoggle="try{localStorage.setItem('lmc_results_help',this.open?'1':'0')}catch{}"><summary><b>What am I looking at?</b></summary>${Guide.RESULTS_HELP}</details>
  <div class="panel">
    <div class="filters">
      <select id="f-job">${opts([["", "All jobs"], ...jobs.map((j) => [j.id, j.id])], candState.job)}</select>
      <select id="f-disp">${opts([["", "Any disposition"], ["candidate", "candidate"], ["likely_eb", "likely_eb"], ["insufficient_events", "insufficient_events"]], candState.disposition)}</select>
      <select id="f-known" title="known-object check">${opts([["", "Any known status"], ...Object.entries(KNOWN_LABEL).map(([k, l]) => [k, l])], candState.known)}</select>
      <select id="f-vet" title="deep vetting">${opts([["", "Any vetting"], ["pass", "vetting: pass"], ["warn", "vetting: warn"], ["fail", "vetting: fail"], ["unchecked", "not vetted"]], candState.vet)}</select>
      <input id="f-snr" type="number" step="0.5" placeholder="min SNR" value="${esc(candState.min_snr)}" style="width:100px">
      <input id="f-q" placeholder="id or flag contains…" value="${esc(candState.q)}">
      <select id="f-sort">${opts([["snr", "Sort: SNR"], ["period", "Sort: period"], ["depth", "Sort: depth"], ["object_id", "Sort: id"], ["vet", "Sort: vetting"]], candState.sort)}</select>
      <button class="btn" id="f-go">Apply</button>
      <span class="muted">${int(d.total)} rows${d.total > 200 ? " (showing 200)" : ""}</span>
    </div>
    ${d.rows.length ? `<table><thead><tr><th>Object</th><th>Job</th><th>Disposition</th><th>SNR</th><th>Period (d)</th><th>Depth (ppt)</th><th>Duration (h)</th><th>Population</th><th>Known check</th><th>Vetting</th><th>Review</th><th>Flags</th></tr></thead><tbody>
    ${d.rows.map((r, i) => `<tr class="click" data-i="${i}">
      <td class="mono">${esc(r.extra.tic ? "TIC " + r.extra.tic : r.object_id)}</td><td class="muted">${esc(r.job_id)}</td>
      <td><span class="pill ${esc(r.disposition)}">${esc(r.disposition)}</span></td>
      <td>${num(r.snr, 1)}</td><td>${num(r.period, 4)}</td><td>${num(r.depth * 1000, 2)}</td><td>${num(r.duration * 24, 2)}</td>
      <td>${esc(r.extra.population || "")}</td><td>${knownPill(r.known)}</td><td>${vetPill(r.vet)}</td><td>${r.review ? `<span class="pill">${esc(REVIEW_LABEL[r.review] || r.review)}</span>` : '<span class="muted">–</span>'}</td><td class="muted" style="max-width:260px">${esc(r.flags || "")}</td></tr>`).join("")}</tbody></table>`
      : '<div class="empty">No results match.</div>'}
  </div>`;
  const apply = () => {
    candState = { job: $("#f-job").value, disposition: $("#f-disp").value, known: $("#f-known").value, vet: $("#f-vet").value, min_snr: $("#f-snr").value, q: $("#f-q").value, sort: $("#f-sort").value, offset: 0 };
    candidates();
  };
  $("#f-go").onclick = apply;
  ["#f-job", "#f-disp", "#f-known", "#f-vet", "#f-sort"].forEach((s) => ($(s).onchange = apply));
  $("#f-q").onkeydown = (e) => { if (e.key === "Enter") apply(); };
  document.querySelectorAll("tr[data-i]").forEach((tr) => (tr.onclick = () => showResult(d.rows[+tr.dataset.i])));
}

function matchTable(ms) {
  if (!ms || !ms.length) return '<div class="empty">No catalogue matches: nothing known at this position or period.</div>';
  return `<table><thead><tr><th>Catalogue</th><th>Object</th><th>Relation</th><th>Type / disposition</th><th>Period (d)</th><th>Ratio</th><th>Sep (″)</th></tr></thead><tbody>
    ${ms.map((m) => `<tr><td>${esc(m.catalog)}</td><td class="mono">${esc(m.name)}</td><td>${esc(m.relation)}</td><td>${esc(m.disposition || "")}</td>
      <td>${num(m.period, 5)}</td><td>${m.ratio ? `<b>${esc(m.ratio)}</b>` : "–"}</td><td>${num(m.sep_arcsec, 1)}</td></tr>`).join("")}</tbody></table>`;
}

function vetPill(v) {
  if (!v) return '<span class="pill vet unchecked">–</span>';
  return `<span class="pill vet v-${esc(v)}" title="deep vetting">${esc(v)}</span>`;
}

const VET_TEST = {
  events: "Individual transits", halves: "First vs second half", shape: "Transit shape", aperture: "Aperture size (QLP)",
  centroid: "Centroid shift (SPOC)", pixels: "Difference image (TESScut)", neighbours: "Neighbours that could mimic it",
  gaia_rv: "Gaia binarity", null: "Null test (inverted light curves)", ztf: "ZTF (ground-based, 1″ pixels)",
  atlas: "ATLAS (ground-based, south)", products: "Other reductions (TGLC, TESS-SPOC, QLP)", detrending: "Detrending robustness",
  physics: "Transit fit vs the star", timing: "Transit times (incl. odd/even)", single_event: "No single transit dominates",
  asymmetry: "Symmetric dip", model_fit: "Transit beats a straight line", ephem: "Ephemeris shared with other stars", badtimes: "Transits outside camera-wide bad times", deblend: "Which star dims (deblended light curves)", leo: "LEO-Vetter (independent vetter)", triceratops: "TRICERATOPS false-positive probability",
};

function vetPane(r) {
  const vd = r.vet_detail;
  if (!vd) return '<div class="empty">Not vetted yet. Run <span class="mono">lmc halo vet</span> and <span class="mono">lmc halo vet-report</span> (docs/vetting.md).</div>';
  const nums = (t) => Object.entries(t).filter(([k]) => !["test", "verdict", "reason", "can_mimic", "sectors", "stars"].includes(k))
    .map(([k, v]) => `${esc(k)}=${esc(typeof v === "number" ? (Math.abs(v) >= 100 || Number.isInteger(v) ? Math.round(v) : v.toPrecision(3)) : v)}`).join(" · ");
  const rows = vd.tests.map((t) => `<tr><td>${esc(VET_TEST[t.test] || t.test)}</td><td>${vetPill(t.verdict)}</td>
    <td>${esc(t.reason)}<div class="muted mono" style="font-size:11px">${nums(t)}</div></td></tr>`).join("");
  const imgs = (vd.files || []).map((f) => `<img src="/api/files/${encodeURIComponent(vd.vet_job)}/${encodeURIComponent(f)}" alt="${esc(f)}">`).join("");
  return `<div class="note v-${esc(r.vet)}">Overall: <b>${esc(r.vet)}</b>. ${r.vet === "pass" ? "Every test passed or could not be run. Still not a planet: see docs/vetting.md for what is left (spectroscopy, statistical validation)." : r.vet === "warn" ? "No test failed, but some raise doubts (below)." : "At least one test failed: very likely not a planet on this star."}</div>
    <table><thead><tr><th>Test</th><th>Verdict</th><th>Result</th></tr></thead><tbody>${rows}</tbody></table>${imgs}`;
}

// ---------------------------------------------------------------- follow-up plan
async function followupPane(el, r) {
  el.innerHTML = '<div class="muted">loading…</div>';
  let p;
  try { p = await api(`/api/followup/${encodeURIComponent(r.job_id)}/${encodeURIComponent(r.object_id)}.json`); }
  catch { el.innerHTML = `<div class="empty">No follow-up plan for this candidate yet. Plans are made for candidates that survive vetting: <span class="mono">lmc halo followup --job ${esc(r.job_id)} --tics ${esc(r.object_id)}</span>. How to use one: <a href="#/guide/followup">followup.md</a>.</div>`; return; }
  const e = p.ephemeris;
  const fmt = (x) => (typeof x === "number" ? (Math.abs(x) < 1e-3 && x !== 0 ? x.toExponential(2) : String(x)) : esc(String(x ?? "–")));
  const ctoi = Object.entries(p.ctoi).map(([k, v]) => `<tr><td>${esc(k)}</td><td class="mono">${fmt(v)}</td></tr>`).join("");
  el.innerHTML = `<div class="info">What to observe, when, from where, and with what, to confirm or rule out this candidate. How to request it: <a href="#/guide/followup">followup.md</a>.</div>
    <p><b>Ephemeris</b>: P = <span class="mono">${e.period.toFixed(6)} ± ${e.sigma_period.toPrecision(2)}</span> d, mid-transit <span class="mono">${e.t_ref_bjd.toFixed(5)}</span> BJD_TDB ± ${(e.sigma_t_ref * 1440).toFixed(1)} min (${e.n_transits_timed} transits timed); depth ${Math.round(e.depth_ppm)} ppm; duration ${e.duration_h.toFixed(2)} h.</p>
    <h3>What to ask for</h3><ol>${p.recommendations.map((x) => `<li><b>${esc(x.type)}</b>: ${esc(x.why)}.<div class="muted">${esc(x.feasibility)}</div>
      ${x.neighbours_to_check && x.neighbours_to_check.length ? `<div class="muted" style="font-size:12px">Check for eclipses: ${x.neighbours_to_check.slice(0, 8).map((n) => `${esc(n.sep_arcsec)}″ G=${esc(n.g)} (needs ${(100 * n.eclipse_depth_needed).toFixed(1)}%)`).join(" · ")}</div>` : ""}</li>`).join("")}</ol>
    <h3>Next observable transits</h3>${p.observable.length ? `<table><thead><tr><th>Mid-transit (UTC)</th><th>±</th><th>Site</th><th>Lowest alt.</th></tr></thead><tbody>
      ${p.observable.slice(0, 15).map((o) => `<tr><td class="mono">${esc(o.utc)}</td><td>${Math.round(o.sigma_min)} min</td><td>${esc(o.site)}</td><td>${Math.round(o.min_alt)}°</td></tr>`).join("")}</tbody></table>` : '<div class="empty">No transit fully observable from the listed sites in the next year (add your own site in ~/.config/lmc-transits/sites.json).</div>'}
    <h3>CTOI fields</h3><table><tbody>${ctoi}</tbody></table>
    ${p.finding_chart ? `<h3>Finding chart</h3><img src="/api/followup/${encodeURIComponent(r.job_id)}/${encodeURIComponent(p.finding_chart)}" alt="finding chart">` : ""}
    <p class="muted">Plan made ${new Date(p.made * 1000).toLocaleString()}.</p>`;
}

// ---------------------------------------------------------------- human review
const REVIEW_LABEL = { pc: "planet candidate", fp: "likely false positive", unsure: "unsure" };
const REVIEW_CHECKS = [
  ["lc", "Individual transits look real: similar depths, not at gaps or ramps (Light curve, Vetting → individual transits)"],
  ["shape", "Transit shape is plausible: flat-bottomed or grazing, duration fits the star"],
  ["oddeven", "Odd and even transits match; no secondary eclipse (Light curve)"],
  ["pixels", "Difference images centred on the target (Vetting → images)"],
  ["neighbours", "Neighbours checked: none could fake it, or ground-based data (ZTF/ATLAS) clears them"],
  ["catalogues", "No catalogue match explains it (Known objects); ExoFOP checked for recent activity"],
  ["star", "Star is a plausible host (dwarf/subgiant, size, density consistent)"],
];

function reviewPane(el, r) {
  const rd = r.review_detail || {};
  const checks = rd.checks || {};
  let who = "";
  try { who = localStorage.getItem("lmc_reviewer") || ""; } catch {}
  el.innerHTML = `<div class="info">A person's verdict, after looking at everything above. Automatic tests catch most impostors; a human catches what they weren't built for.
      ${r.review ? `<div class="note">Last review: <b>${esc(REVIEW_LABEL[r.review] || r.review)}</b> by ${esc(rd.reviewer || "?")}, ${rd.ts ? new Date(rd.ts * 1000).toLocaleString() : ""}</div>` : ""}</div>
    <div class="review">
      ${REVIEW_CHECKS.map(([k, label]) => `<label class="chk"><input type="checkbox" data-k="${k}" ${checks[k] ? "checked" : ""}> ${esc(label)}</label>`).join("")}
      <div style="margin:10px 0"><b>Verdict</b>
        ${Object.entries(REVIEW_LABEL).map(([k, l]) => `<label class="chk inline"><input type="radio" name="rv" value="${k}" ${r.review === k ? "checked" : ""}> ${esc(l)}</label>`).join("")}</div>
      <textarea id="rv-notes" rows="4" placeholder="Notes: what you looked at, what convinced you">${esc(rd.notes || "")}</textarea>
      <div class="actions" style="margin-top:8px"><input id="rv-who" placeholder="Your name" value="${esc(rd.reviewer || who)}" style="width:160px">
        <button class="btn" id="rv-save">Save review</button> <span class="muted" id="rv-msg">${token() ? "" : "Saving needs the admin token (top right)."}</span></div>
    </div>`;
  $("#rv-save").onclick = async () => {
    const v = el.querySelector("input[name=rv]:checked");
    if (!v) { $("#rv-msg").textContent = "Pick a verdict first."; return; }
    const detail = { checks: Object.fromEntries([...el.querySelectorAll("input[data-k]")].map((c) => [c.dataset.k, c.checked])),
      notes: $("#rv-notes").value, reviewer: $("#rv-who").value, ts: Date.now() / 1000 };
    try { localStorage.setItem("lmc_reviewer", detail.reviewer); } catch {}
    try {
      await api(`/api/jobs/${encodeURIComponent(r.job_id)}/annotations`, { method: "POST", auth: true,
        body: { kind: "review", rows: [{ object_id: r.object_id, status: v.value, detail }] } });
      r.review = v.value; r.review_detail = detail;
      $("#rv-msg").textContent = "Saved.";
    } catch (e) { $("#rv-msg").textContent = `Not saved: ${e.message}`; }
  };
}

const KNOWN_HELP = {
  new: "No catalogue explains this signal. See the Vetting tab for the deep-vetting tests (docs/vetting.md).",
  known_planet: "This star hosts a confirmed planet at this period: a recovery, which validates the pipeline.",
  toi: "Already a TESS Object of Interest at this period, still under follow-up.",
  known_fp: "Already a TOI at this period, and TFOP dispositioned it a false positive / false alarm.",
  known_eb: "The star is a catalogued eclipsing binary.",
  contaminated: "A nearby catalogued variable/EB/TOI has a matching period: its light very likely leaks into our aperture.",
  known_host: "The star hosts a known planet or TOI, but at a different period: possibly an additional planet. Worth a close look.",
  known_variable: "The star is a catalogued (non-eclipsing) variable.",
  known_pc: "Already listed as a planet candidate at this period outside the TOI process (a CTOI, a published TESS candidate list, Gaia, Kepler/K2 or SIMBAD).",
  known_binary: "The star is a catalogued binary (Gaia DR3 orbit, or SIMBAD) at another period. A planet is still possible, but blends and companions need care.",
  systematic: "The period lies in a pile-up of the whole job's period distribution (e.g. TESS's 13.7-day orbit): very likely instrumental.",
};

function showResult(r) {
  const x = r.extra || {};
  const sid = x.gaia_dr3 ? String(x.gaia_dr3) : null;
  const links = [];
  if (x.tic) {
    links.push(`<a target="_blank" rel="noopener" href="https://exofop.ipac.caltech.edu/tess/target.php?id=${encodeURIComponent(x.tic)}">ExoFOP</a>`);
    links.push(`<a target="_blank" rel="noopener" href="https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html?searchQuery=TIC%20${encodeURIComponent(x.tic)}">MAST</a>`);
  }
  if (sid) {
    links.push(`<a target="_blank" rel="noopener" href="https://vizier.cds.unistra.fr/viz-bin/VizieR-5?-source=I/355/gaiadr3&Source=${encodeURIComponent(sid)}">Gaia DR3</a>`);
    links.push(`<a target="_blank" rel="noopener" href="https://simbad.cds.unistra.fr/simbad/sim-id?Ident=Gaia+DR3+${encodeURIComponent(sid)}">SIMBAD</a>`);
    links.push(`<a href="#/sky/${encodeURIComponent(r.job_id)}/${encodeURIComponent(sid)}" onclick="$('#drawer').classList.add('hidden')">Open in Sky view</a>`);
  }
  const kd = r.known_detail || {};
  const kv = Object.entries({ disposition: r.disposition, "known check": r.known || "not run", SNR: num(r.snr, 2), "period (d)": num(r.period, 6),
    "depth (ppt)": num(r.depth * 1000, 3), "duration (h)": num(r.duration * 24, 2), flags: r.flags || "–", ...x })
    .map(([k, v]) => `<div>${esc(k)}</div><div class="mono">${esc(typeof v === "object" ? JSON.stringify(v) : v)}</div>`).join("");
  const dr = $("#drawer");
  dr.innerHTML = `<button class="btn small close" onclick="$('#drawer').classList.add('hidden')">Close</button>
    <h2>${esc(x.tic ? "TIC " + x.tic : "Object " + r.object_id)} <span class="pill ${esc(r.disposition)}">${esc(r.disposition)}</span> ${r.disposition === "candidate" || r.known ? knownPill(r.known) : ""} ${r.vet ? vetPill(r.vet) : ""}</h2>
    <div class="actions" style="margin-bottom:10px">${links.join(" · ")}</div>
    ${r.known ? `<div class="note k-${esc(r.known)}">${esc(KNOWN_HELP[r.known] || "")}</div>` : ""}
    <div class="tabs" id="dtabs">
      <button data-t="lc" class="on">Light curve</button>
      ${sid ? `<button data-t="sky">Sky position</button><button data-t="orbit">Galactic orbit</button><button data-t="real">Real sky</button>` : ""}
      <button data-t="known">Known objects${kd.matches ? ` (${kd.matches.length})` : ""}</button>
      <button data-t="vet">Vetting${r.vet ? ` (${esc(r.vet)})` : ""}</button>
      <button data-t="review">Review${r.review ? ` (${esc(REVIEW_LABEL[r.review] || r.review)})` : ""}</button>
      <button data-t="followup">Follow-up</button>
      <button data-t="details">Details</button>
    </div>
    <div id="dpane"></div>`;
  dr.classList.remove("hidden");
  const panes = {
    lc: (el) => { el.innerHTML = r.plot ? `<img src="/api/files/${encodeURIComponent(r.job_id)}/${encodeURIComponent(r.plot)}" alt="Diagnostic plot">` : '<div class="empty">No diagnostic plot for this object (plots are made for candidates and likely EBs with SNR ≥ 9).</div>'; },
    details: (el) => { el.innerHTML = `<div class="kv">${kv}</div>`; },
    vet: (el) => { el.innerHTML = vetPane(r); },
    review: (el) => reviewPane(el, r),
    followup: (el) => followupPane(el, r),
    known: (el) => { el.innerHTML = `${matchTable(kd.matches)}<p class="muted" style="font-size:12px">Neighbour rows are listed only when their period matches ours (ratio n:m within 0.3%). Catalogues and rules: docs/known-objects.md.</p>`; },
    sky: (el) => drawerSky(el, r.job_id, sid, "globe"),
    orbit: (el) => drawerSky(el, r.job_id, sid, "galaxy"),
    real: async (el) => {
      el.innerHTML = '<div class="aladin" id="aladin"></div><div class="muted" style="font-size:12px;margin-top:6px">DSS2 colour imagery (CDS Aladin Lite). Cyan: one TESS pixel (21″). Purple: neighbour search radius. Yellow: the star\'s motion from the DSS epoch (~1990) to Gaia (2016). Pink: catalogue matches.</div>';
      try {
        const st = await api(`/api/star/${encodeURIComponent(sid)}`);
        await waitSky();
        await window.Sky.mountAladin($("#aladin"), st, kd.matches || []);
      } catch (e) { $("#aladin").innerHTML = `<div class="empty">Could not load imagery: ${esc(e.message)}</div>`; }
    },
  };
  const show = (t) => {
    document.querySelectorAll("#dtabs button").forEach((b) => b.classList.toggle("on", b.dataset.t === t));
    const pane = $("#dpane");
    pane.innerHTML = `<div id="dhelp">${Guide.helpBox(Guide.HELP[t] || "", Guide.candidateStory(r, t))}</div><div id="dbody"></div>`;
    panes[t]($("#dbody"));
  };
  document.querySelectorAll("#dtabs button").forEach((b) => (b.onclick = () => show(b.dataset.t)));
  show("lc");
}

function waitSky() {
  if (window.Sky) return Promise.resolve(window.Sky);
  return new Promise((res, rej) => {
    window.addEventListener("sky-ready", () => res(window.Sky), { once: true });
    setTimeout(() => rej(new Error("3D module did not load (offline? the CDN is needed for three.js)")), 15000);
  });
}

async function drawerSky(el, job, sid, mode) {
  el.innerHTML = `<div class="sky-mini" id="skymini"><div class="empty" style="padding:20px">Loading 3D view…</div></div>
    <div class="muted" style="font-size:12px;margin-top:6px" id="skycap"></div>`;
  try {
    const Sky = await waitSky();
    const data = await Sky.loadSky(job);
    if (!data.supported) { el.innerHTML = `<div class="empty">${esc(data.reason)}</div>`; return; }
    const box = $("#skymini");
    box.innerHTML = "";
    const v = new Sky.SkyView(box, { mode, frame: "galactic", compact: true, colorBy: "status" });
    v.setData(data);
    v.focus(sid);
    if (mode === "galaxy") {
      $("#skycap").textContent = "Computing orbit…";
      const o = await api(`/api/orbit/${encodeURIComponent(sid)}?gyr=1`);
      v.showOrbit(o, sid);
      $("#skycap").innerHTML = `Orbit over the next 1 Gyr in the MWPotential2014 model (galpy), drawn bright→faint with time. Pericentre ${num(o.rperi, 2)} kpc, apocentre ${num(o.rap, 1)} kpc, max height ${num(o.zmax, 1)} kpc, eccentricity ${num(o.e, 2)}. The disc is schematic. <a href="#/sky/${encodeURIComponent(job)}/${encodeURIComponent(sid)}/galaxy" onclick="$('#drawer').classList.add('hidden')">Full screen →</a>`;
    } else {
      $("#skycap").innerHTML = `Galactic coordinates, seen from outside the celestial sphere (east-west mirrored, like a desk globe). Drag to rotate. <a href="#/sky/${encodeURIComponent(job)}/${encodeURIComponent(sid)}" onclick="$('#drawer').classList.add('hidden')">Full screen →</a>`;
    }
  } catch (e) { el.innerHTML = `<div class="empty">3D view unavailable: ${esc(e.message)}</div>`; }
}

// ---------------------------------------------------------------- sky page
let skyState = { view: null, poll: null, replay: null };
function stopSky() {
  clearTimeout(skyState.poll);
  cancelAnimationFrame(skyState.replay?.raf || 0);
  skyState.view?.dispose?.();
  skyState = { view: null, poll: null, replay: null };
}

async function skyPage(job, sid, mode) {
  stopSky();
  document.body.classList.add("fullbleed");
  let jobs = [];
  try { jobs = (await api("/api/overview")).jobs.filter((j) => j.kind === "tess_search"); } catch {}
  if (!job) job = (jobs.find((j) => j.status === "active" && (j.counts.leased || j.counts.pending)) || jobs[0])?.id;
  const o = (vals, cur) => vals.map(([v, l]) => `<option value="${esc(v)}" ${v === cur ? "selected" : ""}>${esc(l)}</option>`).join("");
  $("#view").innerHTML = `
  <div class="skypage">
    <div id="skycanvas" class="sky-full"></div>
    <aside class="skypanel" id="skypanel">
      <button class="btn small collapse" id="sp-toggle" title="Hide / show panel">☰</button>
      <div class="sp-body">
        <h2>Search sky</h2>
        <label>Job <select id="sp-job">${o(jobs.map((j) => [j.id, j.id]), job)}</select></label>
        <div class="seg" id="sp-mode">
          <button data-v="globe" class="on">Globe</button><button data-v="inside">Planetarium</button><button data-v="galaxy">Galaxy</button>
        </div>
        <div class="row2">
          <label>Frame <select id="sp-frame">${o([["galactic", "Galactic"], ["equatorial", "Equatorial"]], "galactic")}</select></label>
          <label>Colour <select id="sp-color">${o([["status", "Search status"], ["population", "Population"], ["known", "Known check"]], "status")}</select></label>
        </div>
        <div class="checks">
          <label><input type="checkbox" id="sp-mw" checked> Milky Way</label>
          <label><input type="checkbox" id="sp-grid" checked> Grid</label>
          <label><input type="checkbox" id="sp-labels" checked> Labels</label>
          <label><input type="checkbox" id="sp-only"> Results only</label>
        </div>
        <div class="find"><input id="sp-find" placeholder="Find TIC or Gaia DR3 id…"><button class="btn small" id="sp-go">Go</button></div>
        <div id="sp-galaxybtns" class="actions hidden"><button class="btn small" id="sp-whole">Whole galaxy</button><button class="btn small" id="sp-local">Solar neighbourhood</button></div>
        <h3>Legend</h3><div id="sp-legend" class="legend"></div>
        <h3>Running now <span class="muted" id="sp-nrun"></span></h3><div id="sp-running" class="running"></div>
        <h3>Replay</h3>
        <div class="replay">
          <button class="btn small" id="sp-play">▶ Replay search</button>
          <select id="sp-speed">${o([["600", "10 min/s"], ["3600", "1 h/s"], ["14400", "4 h/s"]], "3600")}</select>
          <input type="range" id="sp-t" min="0" max="1000" value="1000">
          <div class="muted" id="sp-tlabel">live</div>
        </div>
      </div>
    </aside>
    <div class="skyinfo hidden" id="skyinfo"></div>
  </div>`;
  if (!job) { $("#skycanvas").innerHTML = '<div class="empty" style="padding:40px">No Track A search job yet. Run <span class="mono">lmc halo run</span>.</div>'; return; }
  let Sky, data;
  try {
    Sky = await waitSky();
    $("#skycanvas").innerHTML = '<div class="empty" style="padding:40px">Loading stars…</div>';
    Sky.forgetSky(job);
    data = await Sky.loadSky(job);
  } catch (e) { $("#skycanvas").innerHTML = `<div class="empty" style="padding:40px">${esc(e.message)}</div>`; return; }
  if (!data.supported) { $("#skycanvas").innerHTML = `<div class="empty" style="padding:40px">${esc(data.reason)}</div>`; return; }
  $("#skycanvas").innerHTML = "";
  const v = new Sky.SkyView($("#skycanvas"), { mode: "globe", frame: "galactic", onSelect: (s) => select(s, true) });
  skyState.view = v;
  v.setData(data);

  const legendItems = () => {
    const by = v.opts.colorBy, c = v.counts || {};
    let items;
    if (by === "population") items = [...new Set(data.pop.map((k) => data.vocab.population[k]))].map((p) => [p, p.replace("_", " ")]);
    else if (by === "known") items = [["new", "new"], ["known_host", "known host, new period"], ["toi", "TOI"], ["known_planet", "known planet"], ["contaminated", "contaminated"], ["known_eb", "known EB"], ["known_fp", "known FP"], ["known_pc", "candidate elsewhere"], ["known_binary", "known binary"], ["known_variable", "known variable"], ["systematic", "systematic"], ["unchecked", "not checked"]];
    else items = [["leased", `searching now (${int(c.running || 0)})`], ["candidate", `candidate (${int(c.candidate || 0)})`], ["likely_eb", `likely EB (${int(c.likely_eb || 0)})`], ["insufficient_events", `too few transits (${int(c.insufficient_events || 0)})`], ["done", `searched, nothing (${int(c.done || 0)})`], ["pending", `queued (${int(c.pending || 0)})`], ["none", `not searched (${int(c.none || 0)})`]];
    $("#sp-legend").innerHTML = items.map(([k, l]) => `<div><span class="sw" style="background:${Sky.cssColor(k)}"></span>${esc(l)}</div>`).join("")
      + `<div class="muted" style="margin-top:6px">${int(data.n)} stars · ${by === "known" ? "colour applies to candidates" : "hover a star for details, click to select"}</div>`;
  };
  legendItems();

  async function select(s, fly) {
    v.focus(s, { fly });
    const box = $("#skyinfo");
    box.classList.remove("hidden");
    box.innerHTML = '<div class="muted">Loading…</div>';
    let st;
    try { st = await api(`/api/star/${encodeURIComponent(s)}`); } catch (e) { box.innerHTML = esc(e.message); return; }
    const res = (st.results || []).find((r) => r.job_id === job) || (st.results || [])[0];
    const i = v.indexOf(s);
    box.innerHTML = `<button class="btn small close" onclick="$('#skyinfo').classList.add('hidden')">×</button>
      <h3>${i !== undefined && data.tic[i] ? "TIC " + data.tic[i] : "Gaia DR3 " + esc(s)}</h3>
      <div class="muted mono" style="font-size:11px">Gaia DR3 ${esc(s)}</div>
      <div class="kv" style="margin-top:8px">
        <div>population</div><div>${esc(st.population || "–")}${st.gse_kin ? " · GSE-like orbit" : ""}${st.retro_kin ? " · retrograde" : ""}</div>
        <div>distance</div><div>${st.distance_pc ? int(Math.round(st.distance_pc)) + " pc" : "–"}</div>
        <div>G · BP−RP</div><div>${num(st.phot_g_mean_mag, 2)} · ${num(st.bp_rp, 2)}</div>
        <div>[M/H] (GSP-Phot)</div><div>${num(st.mh_gspphot, 2)}</div>
        <div>v<sub>Toomre</sub></div><div>${num(st.v_toomre, 0)} km/s</div>
        <div>orbit e · L<sub>z</sub></div><div>${num(st.ecc, 2)} · ${num(st.lz, 0)} kpc km/s</div>
        ${res ? `<div>result</div><div><span class="pill ${esc(res.disposition)}">${esc(res.disposition)}</span> ${res.known ? knownPill(res.known) : ""}</div>
        <div>SNR · P</div><div>${num(res.snr, 1)} · ${num(res.period, 4)} d</div>` : `<div>result</div><div>${i !== undefined && data.statusName(i) === "done" ? "searched: no signal" : esc(i !== undefined ? data.statusName(i) : "–")}</div>`}
      </div>
      <div class="actions" style="margin-top:10px">
        ${res ? `<button class="btn small" id="si-open">Open result</button>` : ""}
        <button class="btn small" id="si-orbit">Show Galactic orbit</button>
      </div>`;
    if (res) $("#si-open").onclick = () => showResult(res);
    $("#si-orbit").onclick = async () => {
      setMode("galaxy");
      v.focus(s, { fly: false });
      try { v.showOrbit(await api(`/api/orbit/${encodeURIComponent(s)}?gyr=1`), s); } catch (e) { toast(e.message); }
    };
    const want = `#/sky/${encodeURIComponent(job)}/${encodeURIComponent(s)}${v.opts.mode !== "globe" ? "/" + v.opts.mode : ""}`;
    if (location.hash !== want) history.replaceState(null, "", want);
  }

  function setMode(m) {
    document.querySelectorAll("#sp-mode button").forEach((b) => b.classList.toggle("on", b.dataset.v === m));
    $("#sp-galaxybtns").classList.toggle("hidden", m !== "galaxy");
    $("#sp-frame").disabled = m === "galaxy";
    v.set("mode", m);
    if (v.focusSid) history.replaceState(null, "", `#/sky/${encodeURIComponent(job)}/${encodeURIComponent(v.focusSid)}${m !== "globe" ? "/" + m : ""}`);
  }
  document.querySelectorAll("#sp-mode button").forEach((b) => (b.onclick = () => setMode(b.dataset.v)));
  $("#sp-frame").onchange = (e) => v.set("frame", e.target.value);
  $("#sp-color").onchange = (e) => { v.set("colorBy", e.target.value); legendItems(); };
  $("#sp-mw").onchange = (e) => v.set("milkyway", e.target.checked);
  $("#sp-grid").onchange = (e) => v.set("grid", e.target.checked);
  $("#sp-labels").onchange = (e) => v.set("labels", e.target.checked);
  $("#sp-only").onchange = (e) => v.set("onlyResults", e.target.checked);
  $("#sp-job").onchange = (e) => { location.hash = `#/sky/${encodeURIComponent(e.target.value)}`; };
  $("#sp-whole").onclick = () => v.viewWholeGalaxy();
  $("#sp-local").onclick = () => v.viewSolarNeighbourhood();
  $("#sp-toggle").onclick = () => $("#skypanel").classList.toggle("collapsed");
  const find = () => {
    const q = $("#sp-find").value.trim().replace(/^(tic|gaia( dr3)?)\s*/i, "");
    if (!q) return;
    let s = data.index.has(q) ? q : null;
    if (!s) { const i = data.tic.findIndex((t) => String(t) === q); if (i >= 0) s = data.sid[i]; }
    if (s) select(s, true); else toast("Not in this job's target list");
  };
  $("#sp-go").onclick = find;
  $("#sp-find").onkeydown = (e) => { if (e.key === "Enter") find(); };

  // live polling
  let since = Date.now() / 1000 - 5;
  const runningList = (live) => {
    $("#sp-nrun").textContent = live.running.length ? `(${live.running.length})` : "";
    $("#sp-running").innerHTML = live.running.length ? live.running.slice(0, 40).map((r) => {
      const i = data.index.get(r.sid);
      return `<div class="click" data-sid="${esc(r.sid)}"><span class="sw pulse" style="background:${Sky.cssColor("leased")}"></span>${i !== undefined && data.tic[i] ? "TIC " + data.tic[i] : esc(r.sid)} <span class="muted">· ${esc(r.worker_id)} · ${ago(r.started)}</span></div>`;
    }).join("") : '<div class="muted">Nothing running. Use Replay to watch the search unfold.</div>';
    document.querySelectorAll("#sp-running [data-sid]").forEach((d) => (d.onclick = () => select(d.dataset.sid, true)));
  };
  const poll = async () => {
    if (!$("#skycanvas")) return;
    try {
      const live = await api(`/api/sky/${encodeURIComponent(job)}/live?since=${since}`);
      since = live.now - 1;
      v.applyLive(live); legendItems();
      runningList(live);
      skyState.poll = setTimeout(poll, live.running.length ? 3000 : 15000);
    } catch { skyState.poll = setTimeout(poll, 15000); }
  };
  poll();

  // replay: re-run the job's history (task start/finish times) at speed
  const tmax = Math.max(0, ...data.finished.filter((x) => x != null));
  const rp = (skyState.replay = { on: false, t: tmax, raf: 0 });
  const label = () => { $("#sp-tlabel").textContent = rp.on || rp.t < tmax ? `${new Date((data.t0 + rp.t) * 1000).toLocaleString()} (${dur(rp.t)} into the run)` : "live"; };
  const setT = (t, live = false) => {
    rp.t = Math.max(0, Math.min(tmax, t));
    $("#sp-t").value = tmax ? Math.round((1000 * rp.t) / tmax) : 1000;
    v.setReplay(live ? null : rp.t);
    label(); legendItems();
  };
  $("#sp-t").oninput = (e) => { rp.on = false; $("#sp-play").textContent = "▶ Replay search"; const t = (+e.target.value / 1000) * tmax; setT(t, +e.target.value >= 1000); };
  $("#sp-play").onclick = () => {
    if (!tmax) { toast("Nothing has finished in this job yet"); return; }
    rp.on = !rp.on;
    $("#sp-play").textContent = rp.on ? "❚❚ Pause" : "▶ Replay search";
    if (rp.on && rp.t >= tmax) setT(0);
    let last = performance.now();
    const step = (now) => {
      if (!rp.on) return;
      const dt = (now - last) / 1000; last = now;
      const t = rp.t + dt * +$("#sp-speed").value;
      if (t >= tmax) { rp.on = false; $("#sp-play").textContent = "▶ Replay search"; setT(tmax, true); return; }
      setT(t);
      rp.raf = requestAnimationFrame(step);
    };
    rp.raf = requestAnimationFrame(step);
  };

  if (mode && mode !== "globe") setMode(mode);
  if (sid) {
    await select(sid, true);
    if (mode === "galaxy") $("#si-orbit")?.click();
  }
}

document.addEventListener("keydown", (e) => { if (e.key === "Escape") $("#drawer").classList.add("hidden"); });

renderAuth();
// ---------------------------------------------------------------- shortlist
const SEARCH_JOB = "halo-search-v1";
const UNEXPLAINED = ["new", "known_host"];
const ALREADY_KNOWN = ["known_planet", "toi", "known_pc", "known_fp"];

async function allCandidates() {
  const d = await api(`/api/results?job=${SEARCH_JOB}&disposition=candidate&limit=2000`);
  return d.rows;
}
const lcFirst = (t) => t.charAt(0).toLowerCase() + t.slice(1);
const isShort = (r) => UNEXPLAINED.includes(r.known) && (r.vet === "pass" || r.vet === "warn");

async function shortlistCount() {
  try {
    const [p, w, h1, h2] = await Promise.all(["known=new&vet=pass", "known=new&vet=warn", "known=known_host&vet=pass", "known=known_host&vet=warn"]
      .map((q) => api(`/api/results?job=${SEARCH_JOB}&disposition=candidate&limit=1&${q}`)));
    return p.total + w.total + h1.total + h2.total;
  } catch { return null; }
}

// Short, plain-language phrasing of a test outcome for the cards.
const DOUBT = {
  shape: "V-shaped dip (typical of a grazing eclipsing binary)",
  gaia_rv: "Gaia sees signs of a companion star",
  pixels: "pixel images not fully centred on the target",
  neighbours: "nearby stars could produce the dip",
  aperture: "dip somewhat deeper in a larger aperture",
  events: "individual transits not fully consistent",
  halves: "first and second half of the data disagree",
  null: "noise produces some signals like this",
  ztf: "ZTF ground-based data ambiguous",
  centroid: "light centre shifts in transit",
};
const STRENGTH = {
  events: "transits consistent and away from data gaps", halves: "seen in both halves of the data",
  shape: "flat-bottomed, planet-like shape", aperture: "same depth in small and large apertures",
  centroid: "no centroid shift", pixels: "pixel images put the dip on the target",
  gaia_rv: "no sign of a stellar companion in Gaia", ztf: "ZTF (ground-based, 1″ pixels) sees the dip on the target",
  null: "noise rarely produces signals like this", neighbours: "no neighbour bright enough to fake it",
};

function funnelHTML(rows) {
  const total = rows.length;
  const unexpl = rows.filter((r) => UNEXPLAINED.includes(r.known));
  const vetted = unexpl.filter((r) => r.vet);
  const short = rows.filter(isShort);
  const firstFail = {};
  for (const r of unexpl) {
    const f = ((r.vet_detail || {}).tests || []).find((t) => t.verdict === "fail");
    if (f) firstFail[f.test] = (firstFail[f.test] || 0) + 1;
  }
  const knownCount = {};
  for (const r of rows) if (!UNEXPLAINED.includes(r.known)) knownCount[r.known || "unchecked"] = (knownCount[r.known || "unchecked"] || 0) + 1;
  const stage = (n, label, sub, w) => `<div class="fstage"><div class="fbar" style="width:${Math.max(4, 100 * w)}%"></div>
    <div class="fnum">${int(n)}</div><div><b>${label}</b><div class="muted">${sub}</div></div></div>`;
  const reasons = Object.entries(firstFail).sort((a, b) => b[1] - a[1]).map(([k, n]) => `${n} ${esc(lcFirst(VET_TEST[k] || k))}`).join(" · ");
  const kn = Object.entries(knownCount).sort((a, b) => b[1] - a[1]).map(([k, n]) => `${n} ${esc(KNOWN_LABEL[k] || k)}`).join(" · ");
  return `<div class="funnel">
    ${stage(total, "Candidates from the search", "periodic, transit-like dips at SNR ≥ 9 among 20,961 halo stars", 1)}
    ${stage(unexpl.length, "Not explained by any catalogue", `removed: ${kn}`, unexpl.length / total)}
    ${stage(short.length, "Survived deep vetting and the null test", `removed (first failed test): ${reasons || "–"}${vetted.length < unexpl.length ? ` · ${unexpl.length - vetted.length} not vetted yet` : ""}`, short.length / total)}
  </div>`;
}

function shortCard(r, i) {
  const x = r.extra || {}, vd = r.vet_detail || {};
  const tests = vd.tests || [];
  const doubts = tests.filter((t) => t.verdict === "warn");
  const good = tests.filter((t) => t.verdict === "pass");
  const imgs = [];
  if (r.plot) imgs.push([`/api/files/${encodeURIComponent(r.job_id)}/${encodeURIComponent(r.plot)}`, "Light curve and fold"]);
  for (const f of vd.files || []) imgs.push([`/api/files/${encodeURIComponent(vd.vet_job)}/${encodeURIComponent(f)}`, f.includes("pixels") ? "Pixel difference images" : "Individual transits"]);
  return `<div class="panel scard">
    <div class="shead">
      <div><span class="rank">#${i + 1}</span> <b class="mono">TIC ${esc(x.tic || r.object_id)}</b> ${vetPill(r.vet)} ${knownPill(r.known)}
        ${r.review ? `<span class="pill" title="human review by ${esc((r.review_detail || {}).reviewer || "?")}">reviewed: ${esc(REVIEW_LABEL[r.review] || r.review)}</span>` : '<span class="pill muted" title="no human review yet">not reviewed</span>'}
        <div class="muted">${esc(x.population || "unclassified")} halo star · T = ${num(x.Tmag, 1)} · ${x.Teff ? `${int(Math.round(x.Teff))} K` : ""} · R★ = ${num(x.rad, 2)} R<sub>☉</sub></div></div>
      <button class="btn" data-open="${i}">Full details →</button>
    </div>
    <div class="sfacts">
      <div><div class="k">Period</div><div class="v">${num(r.period, 4)} d</div></div>
      <div><div class="k">Depth</div><div class="v">${num(r.depth * 100, 2)}%</div></div>
      <div><div class="k">Duration</div><div class="v">${num(r.duration * 24, 1)} h</div></div>
      <div><div class="k">SNR</div><div class="v">${num(r.snr, 1)}</div></div>
      <div><div class="k">Size if dark</div><div class="v">${x.rp_rjup != null ? `${num(x.rp_rjup, 2)} R<sub>J</sub>` : "–"}</div></div>
      <div><div class="k">Sectors</div><div class="v">${int(x.n_sectors)}</div></div>
    </div>
    <div class="grid two" style="gap:14px">
      <div><b>Doubts</b>${doubts.length ? `<ul class="doubts">${doubts.map((t) => `<li><b>${esc(DOUBT[t.test] || t.test)}</b><div class="muted">${esc(t.reason)}</div></li>`).join("")}</ul>` : '<div class="muted">none</div>'}</div>
      <div><b>In its favour</b>${good.length ? `<ul class="good">${good.map((t) => `<li>${esc(STRENGTH[t.test] || t.test)}</li>`).join("")}</ul>` : '<div class="muted">–</div>'}
        <div class="muted" style="font-size:12px">Not testable here: ${tests.filter((t) => t.verdict === "n/a").map((t) => esc(lcFirst(VET_TEST[t.test] || t.test))).join(", ") || "–"}</div></div>
    </div>
    <div class="sthumbs">${imgs.map(([u, cap]) => `<figure><a href="${u}" target="_blank"><img src="${u}" loading="lazy" alt="${esc(cap)}"></a><figcaption>${esc(cap)}</figcaption></figure>`).join("")}</div>
  </div>`;
}

async function shortlistPage() {
  $("#view").innerHTML = '<div class="panel muted">loading…</div>';
  let rows;
  try { rows = await allCandidates(); } catch (e) { $("#view").innerHTML = `<div class="panel">${esc(e.message)}</div>`; return; }
  let null_ = null;
  try { null_ = await api(`/api/jobs/${SEARCH_JOB}-null-invert`); } catch {}
  const nullNote = null_ && (null_.counts.done || 0) < null_.total
    ? `<div class="note">The null test is still running (${int(null_.counts.done)} / ${int(null_.total)} stars). Its verdicts, and so this list, can still change.</div>` : "";
  const short = rows.filter(isShort).sort((a, b) => (a.vet === b.vet ? b.snr - a.snr : a.vet === "pass" ? -1 : 1));
  const known = rows.filter((r) => ALREADY_KNOWN.includes(r.known)).sort((a, b) => b.snr - a.snr);
  $("#view").innerHTML = `
  <div class="panel">
    <h2>Shortlist: candidates that survived every check so far</h2>
    <p>Signals that no catalogue explains and that failed none of the vetting tests. <b>None of these is a confirmed planet.</b> Each still has the doubts listed on its card. The next steps (statistical validation, submission as a community TOI, ground-based follow-up) are in <a href="#/guide/vetting">the vetting guide</a>; every rejected candidate and the reason is in <a href="#/guide/candidates">the ledger</a>.</p>
    ${nullNote}
    ${funnelHTML(rows)}
  </div>
  ${short.length ? short.map(shortCard).join("") : '<div class="panel empty">No candidate has survived every check yet.</div>'}
  <div id="sl-ebs"></div>
  <div class="panel"><h2>Already-known signals we recovered</h2>
    <p class="muted">Not discoveries, but a check on the pipeline: these were found by the search and are already catalogued as TESS Objects of Interest, community candidates or false positives. How they fare in vetting shows whether the tests behave.</p>
    <table><thead><tr><th>Object</th><th>Known as</th><th>Period</th><th>Depth</th><th>SNR</th><th>Vetting</th><th>Main doubt or failure</th></tr></thead><tbody>
    ${known.map((r, i) => {
      const m = ((r.known_detail || {}).matches || []).find((x) => x.relation === "same" && x.ratio) || {};
      const t = ((r.vet_detail || {}).tests || []).find((x) => x.verdict === "fail") || ((r.vet_detail || {}).tests || []).find((x) => x.verdict === "warn");
      return `<tr class="click" data-k="${i}"><td class="mono">TIC ${esc(r.object_id)}</td><td>${knownPill(r.known)} ${esc(m.name || "")} ${m.disposition ? `<span class="muted">(${esc(m.disposition)})</span>` : ""}</td>
        <td>${num(r.period, 4)} d</td><td>${num(r.depth * 100, 2)}%</td><td>${num(r.snr, 1)}</td><td>${vetPill(r.vet)}</td><td class="muted">${t ? esc(t.reason) : "–"}</td></tr>`;
    }).join("")}</tbody></table>
  </div>`;
  document.querySelectorAll("button[data-open]").forEach((b) => (b.onclick = () => showResult(short[+b.dataset.open])));
  document.querySelectorAll("tr[data-k]").forEach((tr) => (tr.onclick = () => showResult(known[+tr.dataset.k])));
  shortlistEBs();
}

// Strong eclipsing-binary findings: not planets, but probably new discoveries. Ranked by the
// number of independent lines of evidence that the eclipses are real and on the halo star.
function ebEvidence(r) {
  const ev = [];
  if (r.location === "target") ev.push(["on target", r.location_evidence === "pixels" ? "TESS difference image centred on the star" : `located by ${r.location_evidence}`]);
  for (const g of ["ztf", "atlas"]) if (r[g] === "pass") ev.push([`${g.toUpperCase()} confirms`, r[`${g}_reason`] || "eclipses seen from the ground at the TESS ephemeris"]);
  if (r.rv_variable) ev.push(["Gaia RV variable", "Gaia's radial velocities vary: an independent sign of a binary"]);
  if (r.real && !r.real_note) ev.push(["consistent eclipses", "eclipse depths and timing hold up across the data"]);
  if (r.n_events >= 10) ev.push([`${int(r.n_events)} eclipses`, "many eclipses observed"]);
  return ev;
}
async function shortlistEBs() {
  const el = $("#sl-ebs");
  if (!el) return;
  let f;
  try { f = await api(`/api/findings/${SEARCH_JOB}`); } catch { return; }
  const pop = { accreted: 0, unclassified: 1, in_situ: 2 };
  const ebs = (f.notable || []).filter((r) => r.disposition === "likely_eb" && ["new", "known_host"].includes(r.known) && r.location === "target" && r.real)
    .map((r) => ({ ...r, ev: ebEvidence(r) }))
    .sort((a, c) => c.ev.length - a.ev.length || (pop[a.population] ?? 3) - (pop[c.population] ?? 3) || c.snr - a.snr);
  if (!ebs.length) return;
  const thumbs = (r) => (r.files || []).map((fl) => `<a target="_blank" href="/api/files/${encodeURIComponent(r.vet_job)}/${encodeURIComponent(fl)}">${fl.includes("pixels") ? "pixels" : "eclipses"}</a>`).join(" · ");
  el.innerHTML = `<div class="panel"><h2>Strong eclipsing-binary findings (${ebs.length})</h2>
    <p>Not planets, but very probably <b>new discoveries</b>: eclipsing binaries on halo stars that no catalogue lists, with the eclipses placed on the star itself. Binaries in the accreted halo are rare and useful (masses and radii of old, metal-poor stars). Ranked by the number of independent lines of evidence; ZTF/ATLAS columns fill in as the ground checks finish. More (few-transit events, eclipsing neighbours) on <a href="#/findings">Findings</a>.</p>
    <table><thead><tr><th>Object</th><th>Population</th><th>[M/H]</th><th>G</th><th>Period</th><th>Depth</th><th>Type</th><th>Evidence</th><th>Figures</th></tr></thead><tbody>
    ${ebs.map((r) => `<tr><td class="mono">TIC ${esc(r.tic)}</td><td>${esc(r.population || "")}</td><td>${num(r.mh, 2)}</td><td>${num(r.g, 1)}</td>
      <td>${num(r.period_true || r.period, 4)} d${r.period_true && Math.abs(r.period_true - r.period) > 1e-4 ? ` <span class="muted">(found ${num(r.period, 4)})</span>` : ""}</td>
      <td>${num(100 * r.depth, 1)}%</td><td class="muted">${esc(r.eb_type || "")}</td>
      <td>${r.ev.map(([k, t]) => `<span class="pill pass" title="${esc(t)}">${esc(k)}</span>`).join(" ")}</td><td>${thumbs(r)}</td></tr>`).join("")}
    </tbody></table></div>`;
}

// ---------------------------------------------------------------- findings (non-planet)
async function findingsPage() {
  $("#view").innerHTML = '<div class="panel muted">loading…</div>';
  let f, ebjob = null;
  try { f = await api(`/api/findings/${SEARCH_JOB}`); } catch (e) { $("#view").innerHTML = `<div class="panel">${esc(e.message)}</div>`; return; }
  try { ebjob = await api(`/api/jobs/${SEARCH_JOB}-ebvet-v1`); } catch {}
  const n = f.notable || [], b = f.byproducts || [];
  const ebs = n.filter((r) => r.disposition === "likely_eb" && ["new", "known_host"].includes(r.known));
  const goodEB = ebs.filter((r) => r.location === "target" && r.real);
  const ctrl = n.filter((r) => r.known === "known_eb");
  const few = n.filter((r) => r.disposition === "insufficient_events" && ["new", "known_host"].includes(r.known));
  const newNb = b.filter((r) => r.status === "not in any catalogue");
  const newNbC = newNb.filter((r) => (r.ztf_validation || {}).confirmed);
  const running = ebjob && (ebjob.counts.done || 0) < ebjob.total;
  const pct = (x) => `${num(100 * x, 1)}%`;
  const thumbs = (r) => (r.files || []).map((fl) => `<a target="_blank" href="/api/files/${encodeURIComponent(r.vet_job)}/${encodeURIComponent(fl)}">${fl.includes("pixels") ? "pixels" : "transits"}</a>`).join(" · ");
  const pop = { accreted: 0, unclassified: 1, in_situ: 2 };
  goodEB.sort((a, c) => (pop[a.population] ?? 3) - (pop[c.population] ?? 3) || c.depth - a.depth);
  $("#view").innerHTML = `
  <div class="panel">
    <h2>Findings that aren't planets</h2>
    <p>Most signals the search found are not planets, but many are real: eclipsing binaries and other variable stars. Those that no catalogue lists are small discoveries in their own right. This page collects them. Planet candidates are on the <a href="#/shortlist">Shortlist</a>. Method: <a href="#/guide/vetting">vetting guide, By-products</a>; full tables: <a href="#/guide/notable">notable.md</a>, <a href="#/guide/byproducts">byproducts.md</a>.</p>
    ${running ? `<div class="note">Vetting of the halo-star eclipsing binaries is still running (${int(ebjob.counts.done)} / ${int(ebjob.total)}). Rebuild this page's data with <span class="mono">lmc halo notable</span> when it finishes.</div>` : ""}
    <div class="grid cards">
      <div class="card hi"><div class="k">New halo eclipsing binaries</div><div class="v">${int(goodEB.length)}</div><div class="s">uncatalogued, on the halo star, consistent (of ${int(ebs.length)} vetted)</div></div>
      <div class="card"><div class="k">Few-transit events</div><div class="v">${int(few.length)}</div><div class="s">1–2 eclipses or transits; long periods</div></div>
      <div class="card hi"><div class="k">New EBs among neighbours</div><div class="v">${int(newNbC.length)}</div><div class="s">confirmed in ZTF (${int(newNb.length)} uncatalogued in total)</div></div>
      <div class="card"><div class="k">Controls</div><div class="v">${int(ctrl.filter((r) => r.location === "target").length)} / ${int(ctrl.length)}</div><div class="s">catalogued halo EBs placed on the target</div></div>
    </div>
  </div>
  <div class="panel"><h2>New eclipsing binaries on halo stars</h2>
    <p class="muted">The eclipses are on the halo star itself: the TESS difference image is centred on it and/or ZTF sees them. No catalogue lists them. Accreted (dwarf-galaxy) stars first. "Duty" = eclipse length / period: large for close or contact binaries, small for detached ones (the most useful for masses and radii).</p>
    ${goodEB.length ? `<table><thead><tr><th>TIC</th><th>Population</th><th>[M/H]</th><th>G</th><th>Dist (kpc)</th><th>Period (d)</th><th>Depth</th><th>Duty</th><th>Evidence</th><th>Period note</th><th>Figures</th></tr></thead><tbody>
    ${goodEB.map((r) => `<tr><td class="mono">${esc(r.tic)}</td><td>${esc(r.population || "")}</td><td>${num(r.mh, 2)}</td><td>${num(r.g, 1)}</td><td>${num(r.dist_kpc, 2)}</td>
      <td>${num(r.period_true, 5)}${r.period_true !== r.period ? ` <span class="muted">(found ${num(r.period, 4)})</span>` : ""}</td><td>${pct(r.depth)}</td><td>${num(r.duty, 3)}</td><td>${esc(r.location_evidence)}</td><td class="muted">${esc(r.period_note)}</td><td>${thumbs(r)}</td></tr>`).join("")}</tbody></table>` : '<div class="empty">None yet.</div>'}
  </div>
  <div class="panel"><h2>Few-transit events on halo stars</h2>
    <p class="muted">Only one or two eclipses or transits in the data, so the period is uncertain (often a multiple of the true one). Long-period eclipsing binaries, and possibly long-period transiting planets.</p>
    ${few.length ? `<table><thead><tr><th>TIC</th><th>Population</th><th>P (d)</th><th>Depth</th><th>Duration (h)</th><th>Location</th><th>Consistent</th><th>Figures</th></tr></thead><tbody>
    ${few.sort((a, c) => a.depth - c.depth).map((r) => `<tr><td class="mono">${esc(r.tic)}</td><td>${esc(r.population || "")}</td><td>${num(r.period, 3)}</td><td>${pct(r.depth)}</td><td>${num(r.duration_h, 1)}</td>
      <td>${esc(r.location)}${r.location_evidence ? ` <span class="muted">(${esc(r.location_evidence)})</span>` : ""}</td><td>${r.real ? "yes" : "no"}</td><td>${thumbs(r)}</td></tr>`).join("")}</tbody></table>` : '<div class="empty">None yet.</div>'}
  </div>
  <div class="panel"><h2>Uncatalogued eclipsing binaries among the neighbours</h2>
    <p class="muted">Stars whose eclipses leaked into a halo target's TESS pixels, traced by ZTF or the pixel test, and in no catalogue at their own position. These are ordinary field stars, not halo stars. "Confirmed" means the eclipse shows in the star's own ZTF light curve.</p>
    ${newNb.length ? `<table><thead><tr><th>Gaia DR3</th><th>G</th><th>Found via</th><th>Sep (″)</th><th>Period (d)</th><th>Evidence</th><th>ZTF</th></tr></thead><tbody>
    ${newNb.sort((a, c) => ((c.ztf_validation || {}).confirmed ? 1 : 0) - ((a.ztf_validation || {}).confirmed ? 1 : 0)).map((r) => `<tr><td class="mono">${esc(r.source_id)}</td><td>${num(r.g, 1)}</td><td class="mono">TIC ${esc(r.tic)}</td><td>${num(r.sep_arcsec, 1)}</td><td>${num(r.period, 5)}</td><td>${esc(r.evidence)}</td>
      <td>${(r.ztf_validation || {}).confirmed ? `<b>confirmed</b> <span class="muted">${esc((r.ztf_validation || {}).summary || "")}</span>` : `<span class="muted">${esc((r.ztf_validation || {}).summary || (r.ztf_validation || {}).ztf || "")}</span>`}</td></tr>`).join("")}</tbody></table>` : '<div class="empty">None yet (run <span class="mono">lmc halo byproducts</span>).</div>'}
  </div>`;
}

// ---------------------------------------------------------------- guide
async function guidePage(doc) {
  if (doc) {
    $("#view").innerHTML = `<div class="panel guide doc"><a href="#/guide">← Guide</a><div id="docbody" class="muted">loading…</div></div>`;
    try {
      const md = await (await fetch(`/api/guide/${encodeURIComponent(doc)}`)).text();
      let html = window.marked ? marked.parse(md) : `<pre>${esc(md)}</pre>`;
      // links between docs stay inside the dashboard
      html = html.replace(/href="(?:\.\/)?([A-Za-z0-9._-]+)\.md(#[^"]*)?"/g, (m, name) => `href="#/guide/${name}"`);
      $("#docbody").className = "";
      $("#docbody").innerHTML = html;
    } catch (e) { $("#docbody").textContent = `Could not load ${doc}: ${e.message}`; }
    return;
  }
  $("#view").innerHTML = Guide.guideIndexHTML(await guideStats());
  try {
    const d = await api("/api/guide");
    $("#doclist").innerHTML = `<ul>${d.docs.map((n) => `<li><a href="#/guide/${encodeURIComponent(n)}">${esc(n)}</a></li>`).join("")}</ul>`;
  } catch (e) { $("#doclist").textContent = e.message; }
}

// Live numbers for the Guide's pipeline steps.
async function guideStats() {
  const out = {};
  try {
    const ov = await api("/api/overview");
    const by = Object.fromEntries(ov.jobs.map((j) => [j.id, j]));
    const s = by["halo-search-v1"];
    const inv = by["halo-inventory-v2"];
    if (inv) out.inventory = `${int(inv.counts.done || 0)} / ${int(inv.total)} batches`;
    if (s) {
      out.search = `${int(s.total)} stars → ${int((s.dispositions || {}).candidate || 0)} candidates`;
      const k = s.candidates_known || {};
      const unexplained = (k.new || 0) + (k.known_host || 0);
      if (Object.keys(k).length) out.known = `${int(unexplained)} unexplained`;
    }
    const n = by["halo-search-v1-null-invert"];
    if (n) out.null = `${int(n.counts.done || 0)} / ${int(n.total)} stars`;
    const q = async (p) => (await api(`/api/results?job=halo-search-v1&disposition=candidate&limit=1&${p}`)).total;
    const [nv, sp] = await Promise.all([q("vet=fail"), q("known=new&vet=pass"), ]);
    const sw = await q("known=new&vet=warn");
    out.vet = `${int(nv)} candidates rejected`;
    out.shortlist = `${int(sp + sw)} left (${int(sp)} clean, ${int(sw)} with warnings)`;
  } catch {}
  return out;
}

route();
