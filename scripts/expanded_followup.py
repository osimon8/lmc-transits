#!/usr/bin/env python
"""Known-object check + vetting of the expanded halo search, once SIMBAD is reachable.

Run by deploy/systemd/lmc-expanded-followup.timer (every 6 h). CDS Strasbourg has been
offline since Nov 2026 and its SIMBAD mirrors are overloaded, so this probes SIMBAD first
and exits quietly if no mirror answers. After one successful run it writes a marker and
does nothing on later runs (disable the timer then).
"""
import sys
import time

from lmc_transits import config
from lmc_transits.cluster.client import Coordinator
from lmc_transits.halo.jobs import known_check, submit_vet
from lmc_transits.halo.known import simbad_search

JOB, VET_JOB, INVENTORY = "expanded-search-v5", "expanded-search-v5-vet-v1", "expanded-inventory-v1"
MARKER = config.DATA_DIR / "jobs" / JOB / "followup.done"


def main():
    if MARKER.exists():
        print(f"already done ({MARKER.read_text().strip()}); disable lmc-expanded-followup.timer")
        return 0
    try:
        simbad_search("SELECT TOP 1 main_id FROM basic WHERE main_id = 'HD 8745'", attempts=3)
    except Exception as e:
        print(f"SIMBAD still unavailable ({type(e).__name__}); will retry")
        return 0
    coord = Coordinator("http://127.0.0.1:8770")
    if known_check(coord, JOB) is None:
        print("no results in the search job?")
        return 1
    submit_vet(coord, JOB, VET_JOB, INVENTORY)
    MARKER.write_text(time.strftime("%Y-%m-%d %H:%M %Z"))
    print(f"known-object check done; vetting submitted as {VET_JOB}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
