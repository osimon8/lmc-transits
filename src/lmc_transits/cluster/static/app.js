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
  [/^#?\/?$/, overview],
  [/^#\/job\/(.+)$/, jobView],
  [/^#\/candidates$/, candidates],
];
function route() {
  clearInterval(timer);
  const h = location.hash || "#/";
  for (const [re, fn] of routes) {
    const m = h.match(re);
    if (m) {
      document.querySelectorAll("nav a").forEach((a) => a.classList.toggle("active",
        (a.dataset.nav === "overview" && fn !== candidates) || (a.dataset.nav === "candidates" && fn === candidates)));
      current = () => fn(...m.slice(1).map(decodeURIComponent));
      current();
      if (fn !== candidates) timer = setInterval(() => current(), 5000);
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
    <td>${num(st.cpu_percent, 0)}% / ${num(st.mem_percent, 0)}%</td>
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
  const ds = Object.entries(disp).map(([k, v]) => `<span class="pill ${esc(k)}">${esc(k)} ${int(v)}</span>`).join(" ");
  return `<tr class="click" onclick="location.hash='#/job/${encodeURIComponent(j.id)}'">
    <td><b>${esc(j.id)}</b><div class="muted">${esc(j.kind)}${j.description ? " · " + esc(j.description) : ""}</div></td>
    <td><span class="pill ${esc(j.status)}">${esc(j.status)}</span></td>
    <td>${progress(c, j.total)}<div class="muted">${int(c.done || 0)} / ${int(j.total)} tasks${c.failed ? ` · <span style="color:var(--bad)">${int(c.failed)} failed</span>` : ""}</div></td>
    <td>${ds || '<span class="muted">–</span>'}</td>
    <td onclick="event.stopPropagation()">${admin ? `<div class="actions">
      ${j.status === "active" ? `<button class="btn small" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'pause'})">Pause</button>` : `<button class="btn small" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'resume'})">Resume</button>`}
      ${c.failed ? `<button class="btn small" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'retry'})">Retry failed</button>` : ""}
      <button class="btn small danger" onclick="if(confirm('Cancel all pending tasks of ${esc(j.id)}?'))act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'cancel'})">Cancel</button></div>` : ""}</td>
  </tr>`;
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
  </div>
  <div class="panel"><h2>Jobs</h2>${d.jobs.length ? `<table><thead><tr><th>Job</th><th>Status</th><th>Progress</th><th>Results</th><th></th></tr></thead><tbody>${d.jobs.map((j) => jobRow(j, admin)).join("")}</tbody></table>` : '<div class="empty">No jobs yet. Submit one with <span class="mono">lmc halo …</span> or <span class="mono">lmc sim submit</span>.</div>'}</div>
  <div class="panel"><h2>Workers</h2>${d.workers.length ? `<table><thead><tr><th>Worker</th><th>State</th><th>Slots</th><th>Running</th><th>Done 24h</th><th>CPU / mem</th><th>GPU</th><th>Code</th><th></th></tr></thead><tbody>${d.workers.map((w) => workerRow(w, admin, d.code_version)).join("")}</tbody></table>` : '<div class="empty">No workers have connected yet. Start one with <span class="mono">lmc worker</span>.</div>'}</div>
  <div class="grid two">
    <div class="panel"><h2>Throughput, last 24 h <span class="muted">(stars per 10 min)</span></h2><div class="chartbox"><canvas id="tput"></canvas></div></div>
    <div class="panel"><h2>Activity</h2><div class="events">${d.events.map((e) => `<div class="${esc(e.level)}"><span class="muted">${new Date(e.ts * 1000).toLocaleTimeString()}</span> ${esc(e.message)}</div>`).join("")}</div></div>
  </div>`;
  $("#view").innerHTML = html;
  drawThroughput(d.throughput);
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
  const rate = s.t1 && s.t0 && s.t1 > s.t0 ? (s.n / (s.t1 - s.t0)) : null;
  const remaining = (j.counts.pending || 0) + (j.counts.leased || 0);
  const eta = rate ? remaining / rate : null;
  $("#view").innerHTML = `
  <div class="panel"><a href="#/">← Overview</a>
    <h2 style="margin-top:10px">${esc(j.id)} <span class="pill ${esc(j.status)}">${esc(j.status)}</span></h2>
    <div class="muted">${esc(j.kind)} · created ${new Date(j.created * 1000).toLocaleString()}${j.description ? " · " + esc(j.description) : ""}</div>
    <div style="margin:12px 0">${progress(j.counts, j.total)}</div>
    <div class="grid cards">
      <div class="card"><div class="k">Done</div><div class="v">${int(j.counts.done || 0)}</div><div class="s">of ${int(j.total)} tasks</div></div>
      <div class="card"><div class="k">Running</div><div class="v">${int(j.counts.leased || 0)}</div><div class="s">${int(j.counts.pending || 0)} pending</div></div>
      <div class="card"><div class="k">Stars searched</div><div class="v">${int(s.objs || 0)}</div><div class="s">mean ${dur(s.mean)} per task</div></div>
      <div class="card"><div class="k">ETA</div><div class="v">${eta ? dur(eta) : "–"}</div><div class="s">at the current rate</div></div>
    </div>
    <div class="actions">
      <a class="btn" href="#/candidates" onclick="sessionStorage.setItem('job','${esc(j.id)}')">View results</a>
      ${admin ? `${j.status === "active" ? `<button class="btn" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'pause'})">Pause</button>` : `<button class="btn" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'resume'})">Resume</button>`}
      <button class="btn" onclick="act('/api/jobs/${encodeURIComponent(j.id)}/action',{action:'retry'})">Retry failed</button>` : ""}
    </div>
    <h2 style="margin-top:16px">Config</h2><pre>${esc(JSON.stringify(j.config, null, 2))}</pre>
  </div>
  <div class="panel"><h2>Running (${j.running.length})</h2>${j.running.length ? `<table><thead><tr><th>Task</th><th>Worker</th><th>Started</th><th>Attempt</th></tr></thead><tbody>
    ${j.running.map((r) => `<tr><td class="mono">${esc(r.id)}</td><td>${esc(r.worker_id)}</td><td>${ago(r.started)}</td><td>${r.attempts}</td></tr>`).join("")}</tbody></table>` : '<div class="empty">Nothing running.</div>'}</div>
  <div class="panel"><h2>Failed (${j.failures.length})</h2>${j.failures.length ? j.failures.map((f) => `<details><summary class="mono">${esc(f.id)} · ${esc(f.worker_id || "")} · ${ago(f.finished)} · ${esc((f.error || "").trim().split("\n").pop().slice(0, 160))}</summary><pre>${esc(f.error)}</pre></details>`).join("") : '<div class="empty">No failures.</div>'}</div>
  ${j.retrying.length ? `<div class="panel"><h2>Waiting to retry (${j.retrying.length})</h2>${j.retrying.map((f) => `<details><summary class="mono">${esc(f.id)} · attempt ${f.attempts} · ${esc((f.error || "").trim().split("\n").pop().slice(0, 160))}</summary><pre>${esc(f.error)}</pre></details>`).join("")}</div>` : ""}`;
}

// ---------------------------------------------------------------- results / candidates
let candState = { job: "", disposition: "candidate", min_snr: "", q: "", sort: "snr", offset: 0 };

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
  $("#view").innerHTML = `
  <div class="panel">
    <div class="filters">
      <select id="f-job">${opts([["", "All jobs"], ...jobs.map((j) => [j.id, j.id])], candState.job)}</select>
      <select id="f-disp">${opts([["", "Any disposition"], ["candidate", "candidate"], ["likely_eb", "likely_eb"], ["insufficient_events", "insufficient_events"]], candState.disposition)}</select>
      <input id="f-snr" type="number" step="0.5" placeholder="min SNR" value="${esc(candState.min_snr)}" style="width:100px">
      <input id="f-q" placeholder="id or flag contains…" value="${esc(candState.q)}">
      <select id="f-sort">${opts([["snr", "Sort: SNR"], ["period", "Sort: period"], ["depth", "Sort: depth"], ["object_id", "Sort: id"]], candState.sort)}</select>
      <button class="btn" id="f-go">Apply</button>
      <span class="muted">${int(d.total)} rows${d.total > 200 ? " (showing 200)" : ""}</span>
    </div>
    ${d.rows.length ? `<table><thead><tr><th>Object</th><th>Job</th><th>Disposition</th><th>SNR</th><th>Period (d)</th><th>Depth (ppt)</th><th>Duration (h)</th><th>Population</th><th>Flags</th></tr></thead><tbody>
    ${d.rows.map((r, i) => `<tr class="click" data-i="${i}">
      <td class="mono">${esc(r.extra.tic ? "TIC " + r.extra.tic : r.object_id)}</td><td class="muted">${esc(r.job_id)}</td>
      <td><span class="pill ${esc(r.disposition)}">${esc(r.disposition)}</span></td>
      <td>${num(r.snr, 1)}</td><td>${num(r.period, 4)}</td><td>${num(r.depth * 1000, 2)}</td><td>${num(r.duration * 24, 2)}</td>
      <td>${esc(r.extra.population || "")}</td><td class="muted" style="max-width:260px">${esc(r.flags || "")}</td></tr>`).join("")}</tbody></table>`
      : '<div class="empty">No results match.</div>'}
  </div>`;
  const apply = () => {
    candState = { job: $("#f-job").value, disposition: $("#f-disp").value, min_snr: $("#f-snr").value, q: $("#f-q").value, sort: $("#f-sort").value, offset: 0 };
    candidates();
  };
  $("#f-go").onclick = apply;
  ["#f-job", "#f-disp", "#f-sort"].forEach((s) => ($(s).onchange = apply));
  $("#f-q").onkeydown = (e) => { if (e.key === "Enter") apply(); };
  document.querySelectorAll("tr[data-i]").forEach((tr) => (tr.onclick = () => showResult(d.rows[+tr.dataset.i])));
}

function showResult(r) {
  const x = r.extra || {};
  const links = [];
  if (x.tic) {
    links.push(`<a target="_blank" rel="noopener" href="https://exofop.ipac.caltech.edu/tess/target.php?id=${encodeURIComponent(x.tic)}">ExoFOP</a>`);
    links.push(`<a target="_blank" rel="noopener" href="https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html?searchQuery=TIC%20${encodeURIComponent(x.tic)}">MAST</a>`);
  }
  if (x.gaia_dr3) links.push(`<a target="_blank" rel="noopener" href="https://vizier.cds.unistra.fr/viz-bin/VizieR-5?-source=I/355/gaiadr3&Source=${encodeURIComponent(x.gaia_dr3)}">Gaia DR3</a>`);
  const kv = Object.entries({ disposition: r.disposition, SNR: num(r.snr, 2), "period (d)": num(r.period, 6),
    "depth (ppt)": num(r.depth * 1000, 3), "duration (h)": num(r.duration * 24, 2), flags: r.flags || "–", ...x })
    .map(([k, v]) => `<div>${esc(k)}</div><div class="mono">${esc(typeof v === "object" ? JSON.stringify(v) : v)}</div>`).join("");
  const dr = $("#drawer");
  dr.innerHTML = `<button class="btn small close" onclick="$('#drawer').classList.add('hidden')">Close</button>
    <h2>${esc(x.tic ? "TIC " + x.tic : "Object " + r.object_id)}</h2>
    <div class="actions" style="margin-bottom:12px">${links.join(" · ")}</div>
    ${r.plot ? `<img src="/api/files/${encodeURIComponent(r.job_id)}/${encodeURIComponent(r.plot)}" alt="Diagnostic plot">` : '<div class="empty">No diagnostic plot for this object (plots are made for candidates).</div>'}
    <h2 style="margin-top:14px">Details</h2><div class="kv">${kv}</div>`;
  dr.classList.remove("hidden");
}
document.addEventListener("keydown", (e) => { if (e.key === "Escape") $("#drawer").classList.add("hidden"); });

renderAuth();
route();
