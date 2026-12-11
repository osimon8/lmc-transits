# Distributed processing: how it works

This page explains the design: the coordinator, workers, jobs, leases, crash recovery,
the GPU path and the HTTP API. To *operate* it (start services, add or remove nodes,
update code, troubleshoot) see [operations.md](operations.md). For the dashboard see
[dashboard.md](dashboard.md).

```
              ┌──────────────── orion (coordinator host) ───────────────┐
 browser ───▶ │ coordinator :8770                                      │
 (tailnet)    │   ├─ dashboard (/)            read-only, no token      │
              │   ├─ admin + worker API       bearer token             │
              │   ├─ SQLite: jobs, tasks, leases, workers, results,    │
              │   │          annotations, events                       │
              │   └─ results: DATA_DIR/jobs/<job>/{results,files}/     │
              │ worker (10 CPU slots + RTX 2060)                       │
              └──────────────────────▲─────────────────────────────────┘
                     pull tasks /    │   \ upload results
       ┌─────────────────────────────┼──────────────────────────────┐
   laptop worker              desktop worker                 EC2 workers (spot)
   (Linux, systemd)           (Windows, PowerShell)          (Tailscale, auto-terminate)
```

Workers **pull** work over HTTP, so they need only outbound access to the coordinator
through Tailscale. Nothing has to be opened on the laptop, desktop or EC2.
Each worker downloads its own input data (from MAST for TESS, or from the
coordinator for simulations) and caches it locally.

The coordinator is one process (FastAPI + uvicorn) with one SQLite database in WAL
mode. Claims run in `BEGIN IMMEDIATE` transactions, so two workers can never claim the
same task. At this scale (tens of workers, tasks of seconds to minutes) SQLite is far
from being a bottleneck, and a single file makes backup and recovery trivial.

## Concepts

- **Job:** a named batch of work with a fixed config, e.g. `halo-search-v1`. To change
  the config, make a new job id; reusing an id with a different config is refused
  (HTTP 409), so one job's results always come from one configuration.
- **Task:** one unit of work, e.g. one star's TESS search. A task's id is a hash of
  (job, kind, payload), so re-submitting a job only adds tasks that don't exist yet.
  Task kinds are registered in `cluster/tasks.py` (`HANDLERS`): `sleep` (smoke test),
  `sim_search` (Track B), `tess_inventory`, `tess_search` and `tess_vet` (Track A).
- **Lease:** a claimed task belongs to a worker until the lease expires (10 min,
  `LMC_LEASE_S`). The worker's heartbeat (every 20 s) keeps it alive. If a worker
  disappears, its tasks go back to the queue, up to `max_attempts` times.
- **Slots:** a worker runs one task per slot, each in its own process
  (`ProcessPoolExecutor`, spawn, recycled every 50 tasks). GPU slots (one per GPU)
  claim `requires_gpu` tasks, then `prefers_gpu` tasks, then anything; CPU slots never
  take `requires_gpu` tasks.
- **Priority:** higher-priority jobs are claimed first; within Track A, accreted-halo
  stars go first (priority 2), then unclassified (1), then in-situ (0).
- **Result bundle:** a finished task uploads one zip: `result.parquet` (the full
  per-object output), `results.json` (compact rows for the dashboard's results table),
  `summary.json` (timings, counts, code version) and `files/*` (plots). The upload is
  written atomically and is idempotent: a second upload of a finished task is ignored.
- **Annotations:** facts added to results after the search, keyed by
  (job, object, kind), e.g. the known-object check (`kind = "known"`). Re-running a
  check replaces its own rows only.
- **Worker commands:** the coordinator can ask a worker to `drain` (finish running
  tasks, then exit with code 3) or `stop` (release running tasks, exit with code 3).
  The command is delivered with the next heartbeat and cleared when the worker
  re-registers.

## Picking up after an interruption

| What stops | What happens |
|---|---|
| A worker is killed or crashes | Its leases expire and the tasks are requeued. If it restarts under the same name, its old tasks are requeued immediately. |
| A worker is stopped with Ctrl-C / SIGTERM | It drains: finishes running tasks, uploads them, then exits. A second Ctrl-C returns running tasks to the queue straight away. |
| A task's process dies (out of memory, segfault) | Recorded as a retryable failure; the worker carries on with fresh processes. |
| The coordinator goes down | Workers keep computing. Finished results wait in the worker's local **outbox** (`<cache>/outbox/`) and are uploaded when it's back. Task state is in SQLite (WAL mode). |
| The whole machine reboots | systemd restarts everything (after `loginctl enable-linger`). Cached downloads are reused. |
| A task fails | It's retried up to `max_attempts` times, then marked failed with the traceback, which shows in the dashboard. `lmc job <id> retry` (or the dashboard button) requeues it. |
| You re-run a submit command | Only missing tasks are added. Finished work is never redone. |
| The code changes mid-job | Workers finish their current tasks on the old version, then update. Each task records the version that ran it. |

`tests/test_cluster.py` checks this: it hard-kills a worker mid-task, restarts the
coordinator, and checks that every task finishes exactly once.

## Exit codes

| Code | Meaning | Restarted by wrapper / systemd? |
|---|---|---|
| 0 | normal exit (`--exit-when-idle`, or a Ctrl-C drain) | systemd: yes (`Restart=always`); wrapper scripts: no |
| 3 | drained or stopped by a coordinator command | no (`RestartPreventExitStatus=3`): start the service to rejoin |
| 75 | coordinator runs newer code (`--auto-update`) | yes, after reinstalling the coordinator's wheel |
| other | crash | systemd: yes, after 10–30 s |

## GPU

The coarse BLS search (the hot loop: fold the light curve at ~10⁵–10⁶ trial periods)
has a CUDA version (`detect/gpu.py`, via CuPy). Peak refinement and vetting stay on the
CPU in float64, so results are identical. The tests check that both backends return the
same peaks.

| Light curve | CPU (1 core, numba) | RTX 2060 |
|---|---|---|
| Rubin sim, ~630 points, 2.5×10⁵ periods | ~1.1 s | ~0.15 s |
| TESS, 12 sectors at 10 min (~35k points) | ~10–15 s | ~0.8 s |

A worker with a GPU gets one GPU slot per GPU (`--gpu auto`, the default, when CuPy and
`nvidia-smi` are present). Jobs that benefit are submitted with `prefers_gpu`, so GPU
slots take them first and CPU slots take them when the GPU is busy. For many stars, TESS
tasks are mostly download time from MAST; the GPU matters most for long multi-sector
light curves and for injection-recovery runs, which repeat the search hundreds of times
per star.

## Security model

- The coordinator listens on all interfaces; UFW on orion admits only the LAN and
  `tailscale0`.
- GET endpoints (dashboard, results, sky data, plots) are open to anyone who can reach
  the port. Everything that changes state, and everything workers do, needs the bearer
  token. The token is compared in constant time.
- EC2 workers have no inbound rules at all and reach orion only over Tailscale. Their
  token and Tailscale key travel in the instance user-data (readable by anyone in the
  AWS account with EC2 describe access).
- Uploaded file names are restricted to `[A-Za-z0-9._-]`, and job ids likewise, so
  bundles can't write outside their job directory.

## HTTP API

Worker and admin endpoints need `Authorization: Bearer <token>`. Interactive docs:
<http://<coordinator-host>:8770/api/docs>.

| Method + path | Auth | Purpose |
|---|---|---|
| `POST /api/workers/register` | ✓ | worker start-up; requeues tasks still leased to this id |
| `POST /api/workers/heartbeat` | ✓ | extend leases; returns pending command and lost tasks |
| `POST /api/tasks/claim` | ✓ | claim up to `n_cpu` + `n_gpu` tasks |
| `POST /api/tasks/{id}/complete` | ✓ | upload a result bundle (zip) |
| `POST /api/tasks/{id}/fail`, `POST /api/tasks/release` | ✓ | report failure / hand tasks back |
| `GET /api/data/{dataset}/lightcurves`, `/objects` | ✓ | simulated data for Track B workers |
| `POST /api/jobs` | ✓ | submit a job (idempotent) |
| `POST /api/jobs/{id}/action` | ✓ | pause / resume / cancel / retry |
| `POST /api/jobs/{id}/annotations` | ✓ | store annotations: `known` (known-object check), `vet` (deep vetting + null test) |
| `POST /api/workers/{id}/command` | ✓ | drain / stop / clear |
| `DELETE /api/workers/{id}` | ✓ | forget an offline, idle worker |
| `GET /api/overview`, `/api/jobs/{id}` | | dashboard data |
| `GET /api/results?job&disposition&known&vet&min_snr&q&sort&limit&offset` | | result rows with known-object status and vetting verdict |
| `GET /api/sky/{job}`, `/api/sky/{job}/live?since=` | | 3D view data: every target + its state; what's running |
| `GET /api/star/{gaia_dr3_id}` | | everything known about one star |
| `GET /api/orbit/{gaia_dr3_id}?gyr=1` | | Galactic orbit (galpy) |
| `GET /api/files/{job}/{name}` | | plots |
| `GET /api/guide`, `/api/guide/{doc}` | | the project's docs/*.md, for the dashboard's Guide page |
| `GET /dist/info`, `/dist/{wheel}`, `/bootstrap/{script}` | | worker installation |

Gaia DR3 source ids are returned as strings: they exceed 2⁵³ and JavaScript (and any
float64) would round them.

## CLI reference

```
lmc coordinator init [--force] | serve [--host H] [--port P]
lmc worker [--slots N] [--gpu auto|yes|no] [--name X] [--kinds a,b] [--cache-dir D]
           [--exit-when-idle MIN] [--auto-update]
lmc jobs                                  # progress of all jobs + online workers
lmc job <id> pause|resume|cancel|retry
lmc node drain|stop|resume|forget <worker id>
lmc test-job -n 24 --seconds 5            # smoke-test the cluster
lmc sim submit --dataset sim-dev-v1       # Track B search on the cluster
lmc halo targets | inventory | search | run | known | null | vet | vet-report | collect
lmc ec2 launch | list | terminate
```

`--coordinator URL` (before the subcommand) or `$LMC_COORDINATOR` points the CLI at a
remote coordinator.
