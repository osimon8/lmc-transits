# Distributed processing: coordinator, workers, dashboard

```
              ┌──────────────── orion (100.115.244.62) ───────────────┐
 browser ───▶ │ coordinator :8770                                      │
 (tailnet)    │   ├─ dashboard (/)            read-only, no token      │
              │   ├─ admin + worker API       bearer token             │
              │   ├─ SQLite: jobs, tasks, leases, workers, results     │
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

## Concepts

- **Job:** a named batch of work with a fixed config, e.g. `halo-search-v1`. To change
  the config, make a new job id; reusing an id with a different config is refused.
- **Task:** one unit of work, e.g. one star's TESS search. A task's id is a hash of
  (job, kind, payload), so re-submitting a job only adds tasks that don't exist yet.
- **Lease:** a claimed task belongs to a worker until the lease expires (10 min).
  The worker's heartbeat (every 20 s) keeps it alive. If a worker disappears, its tasks
  go back to the queue, up to `max_attempts` times.

## Picking up after an interruption

| What stops | What happens |
|---|---|
| A worker is killed or crashes | Its leases expire and the tasks are requeued. If it restarts under the same name, its old tasks are requeued immediately. |
| A worker is stopped with Ctrl-C / SIGTERM | It drains: finishes running tasks, uploads them, then exits. A second Ctrl-C returns running tasks to the queue straight away. |
| The coordinator goes down | Workers keep computing. Finished results wait in the worker's local **outbox** (`<cache>/outbox/`) and are uploaded when it's back. Task state is in SQLite (WAL mode). |
| The whole machine reboots | systemd restarts everything (after `loginctl enable-linger`). Cached downloads are reused. |
| A task fails | It's retried up to `max_attempts` times, then marked failed with the traceback, which shows in the dashboard. `lmc job <id> retry` (or the dashboard button) requeues it. |
| You re-run a submit command | Only missing tasks are added. Finished work is never redone. |

`tests/test_cluster.py` checks this: it hard-kills a worker mid-task, restarts the
coordinator, and checks that every task finishes exactly once.

## Setup

### orion (coordinator + worker)

```bash
cd ~/dev/lmc-transits
.venv/bin/lmc coordinator init                    # creates ~/.config/lmc-transits/token
mkdir -p ~/.config/systemd/user
cp deploy/systemd/lmc-coordinator.service deploy/systemd/lmc-worker.service ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable --now lmc-coordinator lmc-worker
sudo loginctl enable-linger owen                  # once: keep them running without a login session
```

Dashboard: http://100.115.244.62:8770 (tailnet) or http://orion:8770 (LAN). Click
**Set admin token** and paste the token to enable the pause/retry/drain buttons.
UFW already allows the LAN and `tailscale0`, and nothing else.

Logs: `journalctl --user -u lmc-coordinator -f`, `journalctl --user -u lmc-worker -f`.

After changing code, `systemctl --user restart lmc-coordinator`. Workers started with
`--auto-update` (all of the deploy scripts) notice the new version, drain, and
reinstall. Without systemd, run `lmc coordinator serve` and `lmc worker` in two
terminals.

### Laptop (Linux)

Needs Tailscale up. Copy the token over first (it's a secret, so use scp or a password
manager, not chat):

```bash
mkdir -p ~/.config/lmc-transits ~/.local/share/lmc-transits
scp orion:~/.config/lmc-transits/token ~/.config/lmc-transits/token
curl -fsSL http://100.115.244.62:8770/bootstrap/worker.sh -o ~/.local/share/lmc-transits/worker.sh
bash ~/.local/share/lmc-transits/worker.sh --slots 6      # try it in the foreground first
```

To run it as a service: copy `deploy/systemd/lmc-worker-remote.service` to
`~/.config/systemd/user/` and `systemctl --user enable --now lmc-worker-remote`.

The script installs `uv`, a Python 3.12 virtualenv in `~/.local/share/lmc-transits`, and
the package straight from the coordinator, so every machine runs the same code. On a
laptop, use fewer slots than cores so it stays usable; `--exit-when-idle 30` is useful
on battery.

### Desktop (Windows)

Needs Tailscale running. In PowerShell:

```powershell
iwr http://100.115.244.62:8770/bootstrap/worker.ps1 -OutFile $env:USERPROFILE\lmc-worker.ps1
$env:LMC_TOKEN = "<contents of ~/.config/lmc-transits/token on orion>"
powershell -ExecutionPolicy Bypass -File $env:USERPROFILE\lmc-worker.ps1 --slots 10
```

The token is saved to `%USERPROFILE%\.config\lmc-transits\token` on the first run. To
start it automatically: Task Scheduler → Create Task → trigger "At log on" → action
`powershell.exe -ExecutionPolicy Bypass -File %USERPROFILE%\lmc-worker.ps1 --slots 10`.
An NVIDIA GPU is detected and used automatically.

### EC2 (extra capacity, on demand)

One-time setup:
1. AWS credentials: `aws configure`, or `~/.aws/credentials` with keys for an IAM user
   that can run, describe and terminate instances and read SSM parameters.
2. A Tailscale auth key (admin console → Settings → Keys): **reusable, ephemeral,
   pre-approved**. Save it to `~/.config/lmc-transits/tailscale-authkey` (`chmod 600`).

Then:

```bash
lmc ec2 launch --count 4 --instance-type c7a.8xlarge --dry-run   # see exactly what would be requested
lmc ec2 launch --count 4 --instance-type c7a.8xlarge             # spot, us-east-1
lmc ec2 list
lmc ec2 terminate                                                 # all lmc-transits instances
```

Cost guards:
- spot pricing by default;
- each worker exits after 20 idle minutes and the instance terminates itself;
- a hard shutdown timer (`--max-hours`, default 6).

Instances get no inbound rules and talk to orion only over Tailscale. The token and
Tailscale key travel in the instance's user-data, which anyone in your AWS account with
EC2 describe access can read. That's fine for a personal account, but rotate both if
the account is shared.

For GPU instances, use `--gpu --instance-type g4dn.xlarge` (NVIDIA T4). See the GPU
section on when that pays off.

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

## Dashboard

- **Overview:**
  - workers: online/offline, slots, CPU/memory/GPU load, code version (flags stale workers);
  - job progress bars;
  - throughput chart (stars per 10 min, last 24 h);
  - activity log (connections, failures, requeues).
- **Job page:** running tasks, failures with full tracebacks, retry/pause/cancel, ETA.
- **Results:** filter by job, disposition and SNR. Click a row for the diagnostic plot
  (light curve, periodogram, fold, odd/even) and links to ExoFOP, MAST and Gaia.

## CLI reference

```
lmc coordinator init | serve
lmc worker [--slots N] [--gpu auto|yes|no] [--name X] [--exit-when-idle MIN] [--auto-update]
lmc jobs                                  # progress of all jobs + online workers
lmc job <id> pause|resume|cancel|retry
lmc test-job -n 24 --seconds 5            # smoke-test the cluster
lmc sim submit --dataset sim-dev-v1       # Track B search on the cluster
lmc halo targets | inventory | search | run | collect
lmc ec2 launch | list | terminate
```

`--coordinator URL` (before the subcommand) or `$LMC_COORDINATOR` points the CLI at a
remote coordinator.
