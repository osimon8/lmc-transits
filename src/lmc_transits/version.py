"""Code version reported by workers and the coordinator (to spot stale workers)."""

from __future__ import annotations

import functools
import hashlib
import subprocess
from pathlib import Path


@functools.lru_cache(maxsize=1)
def code_version():
    try:
        from ._build import CODE_VERSION  # written into wheels built by the coordinator
        return CODE_VERSION
    except ImportError:
        pass
    root = Path(__file__).resolve().parents[2]
    try:
        h = subprocess.run(["git", "-C", str(root), "rev-parse", "--short=10", "HEAD"],
                           capture_output=True, text=True, timeout=5).stdout.strip()
        # Uncommitted edits get their own version (hash of the diff), so workers running
        # older uncommitted code are still told to update.
        diff = subprocess.run(["git", "-C", str(root), "diff", "HEAD", "--", "src", "pyproject.toml"],
                              capture_output=True, text=True, timeout=5).stdout
        if not h:
            return "unknown"
        return h + (f"-dirty-{hashlib.sha1(diff.encode()).hexdigest()[:6]}" if diff else "")
    except (OSError, subprocess.SubprocessError):
        return "unknown"
