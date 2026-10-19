"""Task-kind registry shared by the coordinator (to validate submissions) and workers.

A handler is ``fn(payload: dict, ctx: TaskContext) -> TaskResult`` and must be safe to run
twice on the same payload (tasks can be retried after a worker dies mid-way).
"""

from __future__ import annotations

import importlib
from dataclasses import dataclass, field
from pathlib import Path

# kind -> "module:function". Modules are imported lazily inside the worker process so
# a worker without e.g. astroquery can still run other kinds.
HANDLERS = {
    "sleep": "lmc_transits.cluster.builtin:sleep_task",
    "sim_search": "lmc_transits.cluster.builtin:sim_search",
    "tess_inventory": "lmc_transits.halo.handlers:tess_inventory",
    "tess_search": "lmc_transits.halo.handlers:tess_search",
    "tess_vet": "lmc_transits.halo.vet:tess_vet",
    "tess_inject": "lmc_transits.halo.inject:tess_inject",
    "tess_features": "lmc_transits.halo.features:tess_features",
}


@dataclass
class TaskContext:
    task_id: str
    job_id: str
    job_config: dict
    cache_dir: Path
    gpu: bool = False
    coordinator: object = None   # client.Coordinator, for fetching shared data
    log: object = print


@dataclass
class TaskResult:
    table: object = None                  # pyarrow.Table with the full per-object output
    results: list = field(default_factory=list)   # compact per-object rows for the dashboard
    files: dict = field(default_factory=dict)     # name -> bytes (plots etc.)
    summary: dict = field(default_factory=dict)


class PermanentError(Exception):
    """Raise from a handler when retrying cannot help (bad payload, missing data)."""


def resolve(kind):
    target = HANDLERS[kind]
    mod, fn = target.split(":")
    return getattr(importlib.import_module(mod), fn)
