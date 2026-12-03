"""Gas flows of the DIII-D valves GASA..GASE for one shot, through the Fusion Data Platform.

    fdp run python -I fdp_gas_valves.py SHOT OUT.json [DT_MS]

The calibrated flows (MDSplus tags \\gasa_cal..\\gase_cal of the d3d tree, Torr L/s) are averaged over bins of DT_MS
(default 10 ms) and written as {"shot", "units", "time" [s], "GASA": [...], ...}. They are inputs of the fuse29
pedestal predictor that the IMAS export of the shot does not carry.
"""
import json
import sys

import numpy as np
from toksearch import MdsSignal


def main(shot, out, dt_ms=10.0, t0_ms=-100.0, t1_ms=10000.0):
    edges = np.arange(t0_ms, t1_ms + dt_ms, dt_ms)
    res = {"shot": shot, "units": "Torr.L/s", "time": (0.5e-3 * (edges[:-1] + edges[1:])).tolist()}
    for v in "abcde":
        r = MdsSignal(rf"\gas{v}_cal", "d3d").fetch(shot)
        t, d = np.asarray(r["times"], dtype=float), np.asarray(r["data"], dtype=float)
        keep = (t >= edges[0]) & (t < edges[-1]) & np.isfinite(d)
        k = np.floor((t[keep] - edges[0]) / dt_ms).astype(int)
        total = np.bincount(k, weights=d[keep], minlength=len(edges) - 1)
        count = np.bincount(k, minlength=len(edges) - 1)
        res[f"GAS{v.upper()}"] = np.where(count > 0, total / np.maximum(count, 1), 0.0).tolist()
    with open(out, "w") as f:
        json.dump(res, f)
    print(f"gas valves of {shot}: " + ", ".join(f"{k} max {max(res[k]):.3g}" for k in res if k.startswith("GAS")) + f" Torr L/s -> {out}")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 10.0)
