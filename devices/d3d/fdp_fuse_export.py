"""Run OMAS `fuse_data_export.py` through the FDP Pelican stack (no GA cluster access needed).

OMAS normally talks thin-client MDSplus to atlas.gat.com. Under `fdp run`, MDSplus
trees resolve as local trees over Pelican (`default_tree_path`) and the ptdata2/pthead2
TDI functions read PTDATA from the FDP index. This shim swaps OMAS's cached
`MDSplus.Connection` for an object with the same `openTree/get/getMany` interface
backed by local `MDSplus.Tree` objects, then calls `fuse_export` unchanged.

Usage (inside the FDP project):
    fdp run python -I fdp_fuse_export.py OUT.h5 SHOT \
        [--EFIT_TREE EFIT02] [--PROFILES_TREE ZIPFIT01] [--CER_ANALYSIS_TYPE CERQUICK]
"""
import argparse
import os
import sys

# FDP_OMAS_ROOT selects an OMAS source checkout (python -I ignores PYTHONPATH);
# without it the OMAS installed in the environment is used.
OMAS_ROOT = os.environ.get("FDP_OMAS_ROOT", "")
if OMAS_ROOT:
    sys.path.insert(0, OMAS_ROOT)

import MDSplus
import numpy as np

from omas.utilities import omas_mds


import re

_DIM_OF_PTDATA = re.compile(r'dim_of\(\s*ptdata2\(\s*"(?P<sig>[^"]+)"\s*,\s*(?P<shot>\d+)\s*\)\s*,\s*0\s*\)', re.I)


class LocalConnection:
    """Mimics the subset of MDSplus.Connection that omas_mds uses."""

    def __init__(self):
        self.tree = None
        self.key = None

    def openTree(self, treename, shot):
        if self.key != (treename, shot):
            self.tree = MDSplus.Tree(treename, shot, "readonly")
            self.key = (treename, shot)

    def reconnect(self):
        self.tree = None
        self.key = None

    def _execute(self, expr):
        if self.tree is not None:
            return self.tree.tdiExecute(expr)
        return MDSplus.Data.execute(expr)

    def get(self, expr):
        out = self._execute(expr)
        # Over FDP, ptdata2 occasionally returns a 1-element time base (e.g. BTI66M053);
        # take the time base from the ptdata reader when it disagrees with the data length.
        m = _DIM_OF_PTDATA.fullmatch(expr.strip())
        if m:
            t = np.asarray(MDSplus.Data.data(out))
            n = np.size(MDSplus.Data.execute(f'data(ptdata2("{m["sig"]}",{m["shot"]}))').data())
            if t.size != n and n > 1:
                print(f"fdp shim: {m['sig']} time base {t.size} != data {n}, using ptdata reader", file=sys.stderr)
                from toksearch_d3d import PtDataSignal
                out = PtDataSignal(m["sig"], fetch_units=False).fetch(int(m["shot"]))["times"]
        return out

    def getMany(self):
        return _Many(self)


class _Many:
    def __init__(self, conn):
        self.conn = conn
        self.items = []

    def append(self, name, expr):
        self.items.append((name, expr))

    def execute(self):
        out = {}
        for name, expr in self.items:
            try:
                val = self.conn.get(expr)
                # a local tree hands back lazy nodes: evaluate here, so that a missing node becomes a per-item
                # error (as on the server) instead of failing the whole query later inside OMAS
                MDSplus.Data.data(val)
                out[str(name)] = {"value": val}
            except Exception as excp:  # same contract as the server-side getMany
                print(f"fdp shim: {expr!r} -> {excp!r}"[:300], file=sys.stderr)
                out[str(name)] = {"error": str(excp)}
        return out


def _get_cached_connection(server, pulse, treename):
    conn = omas_mds._mds_connection_cache.setdefault("fdp-local", LocalConnection())
    if treename is not None:
        try:
            conn.openTree(treename, pulse)
        except Exception:
            conn.reconnect()
            raise
    else:
        conn.reconnect()
    return conn


omas_mds.get_cached_connection = _get_cached_connection
# d3d.py imports the module-level names directly, so patch the copies too
from omas.machine_mappings import d3d as _d3d  # noqa: E402

for _mod in (_d3d,):
    if hasattr(_mod, "get_cached_connection"):
        _mod.get_cached_connection = _get_cached_connection

import omas as _omas  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(_omas.__file__), "examples"))
from fuse_data_export import fuse_export  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("shot", type=int)
    p.add_argument("--EFIT_TREE", default="EFIT02")
    p.add_argument("--PROFILES_TREE", default="ZIPFIT01")
    p.add_argument("--EFIT_RUN_ID", default="")
    p.add_argument("--PROFILES_RUN_ID", default="")
    p.add_argument("--CER_ANALYSIS_TYPE", default="CERQUICK")
    p.add_argument("--PULL_GSLITE_MIN", action="store_true")
    a = p.parse_args()
    fuse_export(a.out, "d3d", a.shot, a.EFIT_TREE, a.PROFILES_TREE, a.EFIT_RUN_ID, a.PROFILES_RUN_ID,
                CER_analysis_type=a.CER_ANALYSIS_TYPE, pull_gslite_min=a.PULL_GSLITE_MIN)
    # reported for the fetch stage: without channels it fetches the next charge-exchange analysis as well
    import h5py
    with h5py.File(a.out, "r") as f:
        channels = f.get("charge_exchange/channel")
        print(f"CER channels: {0 if channels is None else len(channels)}", flush=True)


if __name__ == "__main__":
    main()
