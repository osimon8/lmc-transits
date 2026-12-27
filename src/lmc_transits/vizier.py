"""A VizieR client that falls back to a mirror when the main CDS server is down.

In December 2026 vizier.cds.unistra.fr began returning 404 for /viz-bin/votable (the
endpoint astroquery uses) and TAPVizieR stopped responding, while the CfA mirror kept
working. ``vizier(...)`` takes the same arguments as ``astroquery.vizier.Vizier`` and
points it at the first server that answers. Set ``LMC_VIZIER_SERVER`` to force one.
"""
import os

import httpx

SERVERS = ["vizier.cds.unistra.fr", "vizier.cfa.harvard.edu", "vizier.iucaa.in", "vizier.nao.ac.jp"]
PROBE = "https://{}/viz-bin/votable?-source=B/vsx/vsx&-out.max=1"
_server = None


def server(log=print):
    """The first VizieR server that answers a one-row query (checked once per process)."""
    global _server
    if _server is None:
        if os.environ.get("LMC_VIZIER_SERVER"):
            _server = os.environ["LMC_VIZIER_SERVER"]
        else:
            for h in SERVERS:
                try:
                    if httpx.get(PROBE.format(h), timeout=20).status_code == 200:
                        _server = h
                        break
                except httpx.HTTPError:
                    pass
                log(f"  VizieR server {h} is not answering; trying the next")
            else:
                raise RuntimeError(f"no VizieR server answered: {SERVERS}")
    return _server


def vizier(log=print, **kw):
    from astroquery.vizier import Vizier
    return Vizier(vizier_server=server(log), **kw)
