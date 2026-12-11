# Operations runbook

How to run, extend and look after the system day to day. For *how it works* (jobs,
tasks, leases, crash recovery, GPU) see [cluster.md](cluster.md); for the science
pipeline see [track-a.md](track-a.md).

Commands assume the repo at `~/dev/lmc-transits` on orion and `lmc` meaning
`~/dev/lmc-transits/.venv/bin/lmc`. Any machine with the token can run `lmc` against
the coordinator with `--coordinator http://<coordinator-host>:8770` (or `$LMC_COORDINATOR`).

## Where everything lives

| What | Where |
|---|---|
| Code | `~/dev/lmc-transits` (git) |
| Bulk data (`$LMC_TRANSITS_DATA`) | `~/fast/astro-scratch/lmc-transits/` |
| ↳ coordinator state | `cluster/coordinator.sqlite` (jobs, tasks, leases, workers, result rows, annotations, events) |
| ↳ worker wheels served to other machines | `cluster/dist/<code version>/` |
| ↳ halo target list and Gaia query caches | `halo/targets.parquet`, `halo/gaia_fast_rvs.parquet`, `halo/gaia_dr2_ids.parquet` |
| ↳ per-job outputs | `jobs/<job>/results/<task>.parquet` (full per-star rows), `jobs/<job>/files/` (plots), `jobs/<job>/known.parquet`, `jobs/<job>/known_meta.json`, `jobs/<job>/vetting.parquet`, `jobs/<job>/null_test.csv` |
| ↳ reference catalogues | `catalogs/` (whole catalogues, plus per-star caches of cone searches and Gaia/SIMBAD queries `near_*.parquet`; `*.meta.json` has retrieval times) |
| ↳ orion worker's download cache | `cache/tess/` (light curves), `cache/tesscut/` (pixel cutouts for vetting); safe to delete, re-downloads |
| Admin/worker token | `~/.config/lmc-transits/token` (mode 600; never commit it) |
| Other Linux workers | code + venv in `~/.local/share/lmc-transits/`, cache in `~/.cache/lmc-transits/` |
| Windows worker | `%LOCALAPPDATA%\lmc-transits\`, token in `%USERPROFILE%\.config\lmc-transits\token` |
| Logs | `journalctl --user -u lmc-coordinator -f`, `journalctl --user -u lmc-worker -f`; also the dashboard's Activity panel |

## Services on orion

Two systemd *user* units, installed from `deploy/systemd/`:

| Unit | Runs |
|---|---|
| `lmc-coordinator` | `lmc coordinator serve` on port 8770: the task queue, API and dashboard |
| `lmc-worker` | `~/.local/share/lmc-transits/worker.sh --slots 10` (installed copy of the coordinator's code): 10 CPU slots + the RTX 2060 |

```bash
systemctl --user status lmc-coordinator lmc-worker
systemctl --user restart lmc-coordinator     # after changing code (workers then update themselves)
systemctl --user stop lmc-worker             # drains: finishes running tasks first (up to 15 min)
journalctl --user -u lmc-worker -n 100
```

They survive logout and reboot only with lingering enabled, a one-time root step:
`sudo loginctl enable-linger owen`. Check it with `loginctl show-user owen -p Linger`.

Long-running pipeline commands (like `lmc halo run`) are best started as transient
units so they also survive the session that started them:

```bash
systemd-run --user --unit=lmc-halo-run --working-directory=$HOME/dev/lmc-transits \
    --property=Restart=on-failure .venv/bin/lmc halo run
journalctl --user -u lmc-halo-run -f
```

## Everyday commands

```bash
lmc jobs                                  # every job's progress + online workers
lmc job halo-search-v1 pause|resume|cancel|retry
lmc halo run                              # Track A end to end; re-run any time, only missing work is added
lmc halo known                            # (re)run the known-object check on the search results
lmc halo null                             # null test: the search again on inverted light curves
lmc halo vet                              # deep vetting of every candidate (TESScut pixels, Gaia)
lmc halo vet-report                       # null test + deep vetting -> verdicts on the dashboard
lmc halo collect --job halo-search-v1     # all per-star rows -> one parquet file
lmc node drain|stop|resume|forget <id>    # manage a worker node (below)
```

Dashboard: <http://<coordinator-host>:8770> (tailnet) or <http://orion:8770> (LAN). Reading
is open to anyone who can reach the port; the buttons need the token (**Set admin
token**, stored in that browser only). See [dashboard.md](dashboard.md).

## Adding a worker node

Any machine can be a worker. Requirements:

- it is on the tailnet (Tailscale running and logged in to the same account), so
  `curl http://<coordinator-host>:8770/dist/info` works from it;
- it has the token;
- it has some free disk for the download cache. TESS light curves are ~0.2–2 MB each,
  and the TESScut pixel cutouts that vetting downloads are 10–30 MB each; orion's cache
  reached 218 GB after a night of vetting. **The cache is capped**: by default it is
  trimmed to 20 GB, least recently used first, and the worker keeps at least 10 GB of the
  disk free, pausing new tasks if it can't. Change this with `--cache-max-gb` and
  `--min-free-gb` (or `LMC_CACHE_MAX_GB` / `LMC_MIN_FREE_GB`). `--cache-max-gb 0` keeps
  nothing between tasks, which costs re-downloads. The dashboard's Workers table shows
  each worker's free disk and cache size;
- for GPU use, an NVIDIA GPU with a driver new enough for CUDA 12 (`nvidia-smi` works).
  The bootstrap scripts detect this and install the `[gpu]` extra (CuPy).

Nothing is opened on the worker: it only makes outbound HTTP requests to the
coordinator (and to MAST for TESS data). The code comes from the coordinator, so every
node runs exactly the coordinator's version.

**Choosing `--slots`.** One slot = one task in its own process, roughly one CPU core and
≤1 GB RAM for Track A. Default is cores − 1. On machines you also use, leave headroom:
`--slots 6` on an 8-core laptop. Each GPU gets one extra GPU slot automatically.

### Linux

```bash
mkdir -p ~/.config/lmc-transits ~/.local/share/lmc-transits
scp orion:~/.config/lmc-transits/token ~/.config/lmc-transits/token && chmod 600 ~/.config/lmc-transits/token
curl -fsSL http://<coordinator-host>:8770/bootstrap/worker.sh -o ~/.local/share/lmc-transits/worker.sh
bash ~/.local/share/lmc-transits/worker.sh --slots 6        # first run in the foreground; Ctrl-C drains
```

When that works, make it a service (starts at login, restarts after crashes and code
updates):

```bash
mkdir -p ~/.config/systemd/user
curl -fsSL http://<coordinator-host>:8770/bootstrap/lmc-worker-remote.service -o ~/.config/systemd/user/lmc-worker-remote.service
# optional: add worker options to ExecStart, e.g. ... worker.sh --slots 6
systemctl --user daemon-reload && systemctl --user enable --now lmc-worker-remote
journalctl --user -u lmc-worker-remote -f
```

For it to run without you logged in, enable lingering on the laptop too
(`sudo loginctl enable-linger $USER`). On battery, `--exit-when-idle 30` lets it stop
when there's no work.

### macOS (the laptop)

The Linux bootstrap script works on macOS as is (it installs `uv` and Python 3.12 in
your home directory; nothing system-wide). A Mac has no NVIDIA GPU, so the worker uses
CPU slots only; Apple Silicon is fine.

In Terminal (Tailscale running and logged in):

```bash
mkdir -p ~/.config/lmc-transits ~/.local/share/lmc-transits
pbpaste > ~/.config/lmc-transits/token && chmod 600 ~/.config/lmc-transits/token   # after copying the token (see below)
curl -fsSL http://<coordinator-host>:8770/bootstrap/worker.sh -o ~/.local/share/lmc-transits/worker.sh
caffeinate -i bash ~/.local/share/lmc-transits/worker.sh --slots 6    # first run in the foreground; Ctrl-C drains
```

`caffeinate -i` stops the Mac from idle-sleeping while the worker runs. With the lid
closed, a MacBook sleeps regardless unless it's on power with an external display, so
leave it open. Use about two fewer slots than performance cores
(`sysctl -n hw.perflevel0.physicalcpu`).

To run it in the background at every login (a LaunchAgent; restarts after crashes and
code updates, stays stopped after **Drain/Stop** on the dashboard):

```bash
curl -fsSL http://<coordinator-host>:8770/bootstrap/com.lmc-transits.worker.plist -o ~/Library/LaunchAgents/com.lmc-transits.worker.plist
# optional: edit "--slots 6" in that file
launchctl load -w ~/Library/LaunchAgents/com.lmc-transits.worker.plist
tail -f /tmp/lmc-worker.log
# to remove: launchctl unload -w ~/Library/LaunchAgents/com.lmc-transits.worker.plist
```

**Getting the token onto another machine.** On orion, `cat ~/.config/lmc-transits/token`
and copy it, or from the other machine `ssh orion cat .config/lmc-transits/token`.
Never put it in a file inside the repository.

### Windows (the desktop)

In PowerShell (Tailscale running):

```powershell
iwr http://<coordinator-host>:8770/bootstrap/worker.ps1 -OutFile $env:USERPROFILE\lmc-worker.ps1
$env:LMC_TOKEN = "<paste the token from orion>"     # saved to %USERPROFILE%\.config\lmc-transits\token
powershell -ExecutionPolicy Bypass -File $env:USERPROFILE\lmc-worker.ps1 --slots 10
```

To start it at login: Task Scheduler → Create Task → Triggers: *At log on* → Actions:
`powershell.exe` with arguments
`-ExecutionPolicy Bypass -File %USERPROFILE%\lmc-worker.ps1 --slots 10`. Tick
*Run whether user is logged on or not* if you want it to run without a session.
An NVIDIA GPU is used automatically. Windows may ask once to allow Python through the
firewall; outbound access is all it needs, so you can decline inbound.

Disk: the cache lives in `%USERPROFILE%\.cache\lmc-transits` (light curves in `tess\`,
pixel cutouts in `tesscut\`), capped at 20 GB with 10 GB kept free by default. For a
tighter budget, add e.g. `--cache-max-gb 5 --min-free-gb 30` to the worker arguments (the
command above and the Task Scheduler action). The cache can be deleted at any time while
the worker is stopped; it only costs re-downloads. Ran out of disk on 2026-10-18 before
the cap existed.

For overnight runs, stop the PC from sleeping: Settings → System → Power & battery →
Screen and sleep → *When plugged in, put my device to sleep after*: **Never** (the screen
can still turn off). Use about two fewer slots than logical cores if you're using the PC
at the same time. The GPU slot is extra.

### EC2 (rented capacity)

One-time: AWS credentials (`aws configure`, IAM user allowed to run/describe/terminate
instances and read SSM parameters) and a Tailscale auth key (admin console → Settings →
Keys → *reusable, ephemeral, pre-approved*) in `~/.config/lmc-transits/tailscale-authkey`
(`chmod 600`). Then:

```bash
lmc ec2 launch --count 4 --instance-type c7a.8xlarge --dry-run     # prints the request; no cost
lmc ec2 launch --count 4 --instance-type c7a.8xlarge               # spot, us-east-1
lmc ec2 list
```

Instances join the tailnet, run the same bootstrap script, exit after 20 idle minutes
(`--idle-minutes`) and then power off, which **terminates** them. A hard shutdown timer
(`--max-hours`, default 6) caps the cost whatever happens. GPU: add
`--gpu --instance-type g4dn.xlarge`. For sizing: the first full Track A pass took 58
CPU-hours (5.9 h on orion alone). Check current spot prices before launching
(`aws ec2 describe-spot-price-history --instance-types c7a.8xlarge --product-descriptions Linux/UNIX --max-items 5`).

### Several workers on one machine

Give each a distinct `--name` (the worker id is `hostname` or `hostname-name`), e.g.
a CPU-only and a GPU-only worker: `lmc worker --name cpu --gpu no` and
`lmc worker --name gpu --slots 0`.

### Checking a new node

It appears on the dashboard's Workers table within seconds, with its slots, GPU, and
code version. `lmc jobs` lists it too. A **stale** badge means it runs older code than the
coordinator; with `--auto-update` (all bootstrap scripts) it updates itself after its
current tasks.

## Removing a worker node

| Goal | Do this | What happens to its work |
|---|---|---|
| Pause it for a while | Dashboard **Drain**, or `lmc node drain <id>` | Finishes and uploads its running tasks, then exits with code 3. Service managers leave it stopped (`RestartPreventExitStatus=3`). Start the service (or reboot) to rejoin. |
| Stop it right now | Dashboard **Stop**, `lmc node stop <id>`, or a second Ctrl-C | Running tasks are released back to the queue immediately; partial work is lost (it is redone elsewhere). |
| Cancel a drain/stop that hasn't happened yet | Dashboard **Clear**, or `lmc node resume <id>` | |
| Remove it for good | Drain it, then on that machine: `systemctl --user disable --now lmc-worker-remote` (Linux) or delete the scheduled task (Windows), and optionally delete `~/.local/share/lmc-transits`, `~/.cache/lmc-transits` (Linux) or `%LOCALAPPDATA%\lmc-transits` (Windows). Finally `lmc node forget <id>` on orion. | `forget` only removes it from the Workers list; it refuses while the node is online or still holds tasks. Its finished results stay. |
| EC2 instance | `lmc ec2 terminate [<instance ids>]` (default: all) | Tasks it held are requeued when their leases expire (10 min). Drain first if you want to keep its in-progress work. |
| The machine just died | Nothing | Its leases expire after 10 minutes and the tasks are requeued. If it comes back under the same id, its old tasks are requeued at once. |

A worker that loses the coordinator keeps working and holds finished results in its
outbox until the coordinator is reachable again, so taking orion down for a while
loses nothing.

## Updating code

**orion's worker runs an installed copy, not the checkout.** Since 2026-10-18 the
`lmc-worker` unit runs `~/.local/share/lmc-transits/worker.sh`, which installs the
coordinator's wheel into `~/.local/share/lmc-transits/venv`, like every other worker.
Editing the checkout no longer affects it. It updates when the coordinator restarts.
Before that it ran from the checkout, and any uncommitted edit made its code version
"dirty", so it drained and restarted over and over and stopped taking tasks.

**The coordinator runs a released snapshot, not the checkout** (since 2026-10-18). Before,
it ran from the checkout: the dashboard's JavaScript was served straight from the working
tree, so a half-finished edit was live the moment it was saved, and the worker wheel was
built from uncommitted edits. Now `lmc-coordinator` runs
`~/.local/share/lmc-transits/coordinator/current`, a snapshot of one commit with its own
venv. Editing the checkout changes nothing that's running. Docs are the exception: the
dashboard's Guide reads `docs/` from the checkout (`LMC_DOCS_DIR`), because analysis runs
regenerate them.

### Releasing

```bash
.venv/bin/pytest && git commit ...              # 1. commit
.venv/bin/python scripts/release_coordinator.py # 2. release HEAD
.venv/bin/python scripts/release_coordinator.py --rollback   # if needed
.venv/bin/python scripts/release_coordinator.py --status
```

A release:
1. snapshots HEAD (`git archive`) into `coordinator/releases/<commit>`, with its own venv;
2. runs the unit tests in the snapshot;
3. starts it on port 8771 against a **copy** of the queue database (no lease reaper), and
   runs `scripts/smoke_dashboard.py` against it:
   - every read-only API route for every job;
   - `node --check` on the dashboard's JavaScript;
   - every page in headless Chrome, failing on JavaScript errors or server errors shown on
     the page;
4. only if all of that passes, points `current` at it, installs the unit file if it
   changed, restarts the service, and rolls back automatically if the live site doesn't
   come up within 90 s.

It keeps the last 5 releases. `scripts/smoke_dashboard.py` with no argument checks the
live dashboard at any time.

### How updates reach workers

1. Release as above.
2. Workers notice within ~20 s, finish their current tasks, exit with code 75, and
   their wrapper (or systemd for orion's worker) reinstalls the new wheel and restarts.

The version is the released commit. Results record the `code_version` of the worker that
produced them (`tasks.code_version`); check `lmc jobs`/the job page before mixing results
from different versions in one analysis.

**Changing search settings means a new job id** (`--job halo-search-v2`). The
coordinator refuses to add tasks to an existing job with a different config, so a job's
results always come from one configuration.

## Interruptions

Everything is designed to be stopped at any point and resumed by re-running the same
command. Details in [cluster.md](cluster.md#picking-up-after-an-interruption). In short:
re-run `lmc halo run` (it skips finished work); workers and the coordinator restart
themselves under systemd.

### Memory

Workers also claim only as many tasks as memory allows: (available memory − 4 GB) ÷ 1 GB
per task (`--min-free-mem-gb` / `LMC_MIN_FREE_MEM_GB`, `LMC_TASK_MEM_GB`). On 2026-10-18
orion ran out of memory with 10 slots plus the coordinator, TRICERATOPS and its
home-server services: swap filled, the OOM killer fired from NetworkManager, and
Tailscale stalled, dropping remote connections. orion's worker now runs 6 slots.

## New TESS data (weekly refresh)

`lmc-refresh.timer` runs `lmc halo refresh` daily at 09:30 (`src/lmc_transits/halo/refresh.py`).
Each run advances a small state machine (`<data>/jobs/refresh_state.json`):
1. at most every 6 days, it submits a fresh light-curve inventory, `halo-inventory-r<date>`;
2. once that's done, it finds the stars that gained TESS sectors since the previous
   inventory and searches only those, with all their data, as `halo-search-v2-r<date>`
   (the v2 config);
3. once that search is done, it runs the known-object check and submits deep vetting
   (`<search>-vet`).

Alerts announce the finished jobs and any candidate that survives. `lmc halo refresh
--force` starts a new inventory now.

```bash
cp deploy/systemd/lmc-refresh.* ~/.config/systemd/user/
systemctl --user daemon-reload && systemctl --user enable --now lmc-refresh.timer
systemctl --user list-timers lmc-refresh.timer       # next run
journalctl --user -u lmc-refresh -n 50               # what the last run did
```

## Performance notes (2026-10-18)

Measured, then fixed:
- **Downloads** were ~0.7 s per light-curve file, nearly all connection setup, fetched one
  sector at a time. A keep-alive HTTP client per process and a parallel `tess.prefetch()`
  (8 threads) bring that to ~0.1 s per file: ~5× faster downloads.
- **TESScut** cutouts now come straight from the FFI cubes in the AWS open-data bucket
  (astrocut, range requests): bit-identical to the TESScut service's, ~2 s each, and no
  throttle. The service remains the fallback.
- **Transit model** compiled with numba (identical to 1e-15): a vetting task's compute
  went from 14 s to 7 s, together with skipping depth measurements for neighbours too faint
  to matter in the deblending.
- **Several stars per task** (`submit_search(per_task=...)`; default 10 for the
  single-transit search, 4 for BLS): each task has ~1 s of fixed cost. `jobs.repack()`
  re-chunks a queued job's remaining work. In a batch, one failing star is recorded as
  `disposition = "error"` instead of failing the others.
- **Update drains** wait at most 90 s (`LMC_DRAIN_GRACE_S`), then return running tasks to
  the queue: one slow inventory task once idled all of orion's slots for 11+ minutes.
- **Dashboard**: job summaries are cached for 10 s on the coordinator (they took ~1 s per
  poll, in the process that also serves the workers).

## Alerts

The coordinator can tell you when:
- a job finishes;
- a worker goes offline;
- ≥ 10 tasks fail or retry within 10 minutes (at most one alert an hour);
- a candidate that no catalogue explains passes vetting (pass or warn) in a science job.

Calibration, injection and control jobs don't count as science jobs.

Every alert goes into the event log on the Overview page. **Nothing is sent anywhere until
you create `~/.config/lmc-transits/alerts.json`:**

```json
{"webhooks": ["https://ntfy.sh/<a-long-random-topic-name>"],
 "events": ["job_done", "worker_offline", "failures", "candidate"]}
```

- **ntfy** (simplest; free phone app): pick a long random topic name, since anyone who
  knows it can read it, and subscribe to it in the app.
- **Discord**: a channel's webhook URL (`https://discord.com/api/webhooks/...`).
- **Slack**: an incoming-webhook URL (`https://hooks.slack.com/services/...`).

The file is read on every check (once a minute), so no restart is needed. Code:
`src/lmc_transits/cluster/alerts.py`.

## Backups

Irreplaceable: nothing yet. All inputs are public and re-downloadable, and the outputs
can be recomputed (~60 CPU-hours for Track A). Worth keeping anyway, because recomputing
is slow:

```bash
# consistent copy of the live database (safe while the coordinator runs)
sqlite3 ~/fast/astro-scratch/lmc-transits/cluster/coordinator.sqlite ".backup '/path/to/backup/coordinator.sqlite'"
# results, plots, annotations, catalogues (skip the download cache)
rsync -a --exclude cache/ ~/fast/astro-scratch/lmc-transits/ /path/to/backup/lmc-transits/
```

The home-network backup setup is described in `~/network/README.md`.

## Rotating the token

```bash
lmc coordinator init --force && systemctl --user restart lmc-coordinator
```

Then put the new token on every worker (same path) and in the dashboard
(**Set admin token**). Workers with the old token get HTTP 401 and keep retrying
until they have the new one.

## Troubleshooting

| Symptom | Likely cause / fix |
|---|---|
| Worker can't connect | `curl http://<coordinator-host>:8770/dist/info` from that machine. Fails: Tailscale isn't up there, or the coordinator is down (`systemctl --user status lmc-coordinator`). HTTP 401: wrong token. |
| Tasks stuck "running" with no worker | The worker died; leases expire after 10 min and the reaper requeues them. Restarting the worker under the same id requeues them at once. |
| Many failures with MAST/HTTP errors | MAST is slow or down. Tasks retry with backoff (inventory: 6 attempts, search: 4). When MAST is back: `lmc job <id> retry`. |
| A job won't accept new tasks: "409 job exists with a different config" | Intended: use a new job id for a new config. |
| Dashboard 3D views / imagery blank | They load three.js and Aladin Lite from jsDelivr: the browser needs internet access. The rest of the dashboard works offline. |
| Sky page slow to load | It fetches every target (~1.2 MB gzipped for 30k stars) once per visit. |
| `lmc halo known` slow | First run queries Gaia and VizieR for every star (~10 min). Later runs use the per-star cache in `catalogs/near_*.parquet` and only query new stars. `--refresh` forces fresh downloads. |
| Disk filling up | The download caches: `du -sh ~/fast/astro-scratch/lmc-transits/cache ~/.cache/lmc-transits`. Safe to delete while workers are stopped. |
| Worker shows **stale** forever | It was started without `--auto-update` (e.g. by hand). Restart it. |
