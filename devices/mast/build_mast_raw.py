"""FAIR MAST archive -> flat JSON of raw inputs for one time slice (read by the MAST prepare stage of VVUQ).

Run:  python build_mast_raw.py --shot 30440 --time 0.225 [--window 0.025] [--out DIR] [--e-ss keV] [--e-sw keV]
Needs numpy, xarray, zarr and s3fs. The archive is public; no credentials are used.

Level 2: EFIT equilibrium, limiter, summary scalars.   Level 1: Thomson (ayc) and CXRS (act) with
uncertainties, NBI power by energy fraction (anb).  Everything is stored as found (EFIT COCOS 3, psi in Wb/rad);
conversions to IMAS conventions happen on the Julia side.
"""
import argparse, json, warnings
import numpy as np
import s3fs, xarray as xr
warnings.filterwarnings("ignore")

ap = argparse.ArgumentParser()
ap.add_argument("--shot", type=int, default=30440)
ap.add_argument("--time", type=float, default=0.225, help="slice time [s]")
ap.add_argument("--window", type=float, default=0.025, help="keep raw diagnostic data within +-window [s]")
ap.add_argument("--out", default=".")
ap.add_argument("--e-ss", type=float, default=None, help="south beam energy [keV] (shot table nbi_energy_ss_max_power)")
ap.add_argument("--e-sw", type=float, default=None, help="south-west beam energy [keV]")
a = ap.parse_args()

fs = s3fs.S3FileSystem(anon=True, client_kwargs={"endpoint_url": "https://s3.echo.stfc.ac.uk"})
def l2(g): return xr.open_zarr(fs.get_mapper(f"mast/level2/shots/{a.shot}.zarr/{g}"), consolidated=False)
def l1(g):
    m = fs.get_mapper(f"mast/level1/shots/{a.shot}.zarr/{g}")
    try: return xr.open_zarr(m, consolidated=True)
    except Exception: return xr.open_zarr(m, consolidated=False)
def L(x):  # numpy -> nested lists with NaN/inf as None
    x = np.asarray(x, float)
    return np.where(np.isfinite(x), x, np.nan).astype(object).tolist() if False else json.loads(json.dumps(np.where(np.isfinite(x), x, -9.9e99).tolist()).replace("-9.9e+99", "null"))

out = dict(shot=a.shot, time=a.time, window=a.window, source="FAIR MAST s3://mast level1+level2")

# ---------------- equilibrium (level 2 EFIT): slice + neighbours at +-10 ms (the profile fit needs >1 time) ----------------
eq = l2("equilibrium")
k0 = int(np.argmin(np.abs(eq.time.values - a.time)))
def eq_slice(k):
    sel = eq.isel(time=k).load()
    assert sel.psi.dims == ("z", "major_radius"), sel.psi.dims
    return dict(
        time=float(eq.time.values[k]), cocos=3, psi_units="Wb/rad",
        r=L(sel.major_radius), z=L(sel.z), psi_zr=L(sel.psi),
        psi_axis=float(sel.psi_axis), psi_boundary=float(sel.psi_boundary),
        psi_norm=L(sel.psi_norm), pressure=L(sel.pressure), f=L(sel.f),
        lcfs_r=L(sel.lcfs_r), lcfs_z=L(sel.lcfs_z), x_point_r=L(sel.x_point_r), x_point_z=L(sel.x_point_z),
        ip=float(sel.ip), b0=float(sel.bvac_val), r0=float(sel.bvac_r),
        rmag=float(sel.magnetic_axis_r), zmag=float(sel.magnetic_axis_z),
        r_out=float(sel.rpsi100_out), r_in=float(sel.rpsi100_in),
        q95=float(sel.q95), q_axis=float(sel.q_axis), plasma_energy=float(sel.plasma_energy), wmhd=float(sel.wmhd),
        li=float(sel.li), beta_tor_normal=float(sel.beta_tor_normal), volume=float(sel.volume))
dt = float(np.median(np.diff(eq.time.values)))
n = max(1, int(round(0.010 / dt)))
out["equilibrium_slices"] = [eq_slice(k) for k in (k0 - n, k0, k0 + n)]
out["equilibrium"] = out["equilibrium_slices"][1]
# stored energy time derivative from the EFIT plasma_energy trace (+-20 ms linear fit)
m = np.abs(eq.time.values - a.time) <= 0.02
pe = eq.plasma_energy.values[m]; tt = eq.time.values[m]; g = np.isfinite(pe)
out["equilibrium"]["dwdt"] = float(np.polyfit(tt[g], pe[g], 1)[0]) if g.sum() > 2 else None

# ---------------- limiter ----------------
w = l2("wall").load()
out["wall"] = dict(r=L(w.limiter_r), z=L(w.limiter_z))

# ---------------- Thomson (level 1 ayc) ----------------
ts = l1("ayc")
m = np.abs(ts.time.values - a.time) <= a.window
ts = ts.isel(time=np.flatnonzero(m))[["te", "te_error", "ne", "ne_error", "radius"]].load()
out["thomson"] = dict(time=L(ts.time), radius=L(np.nanmedian(ts.radius.values, axis=0)),
                      te=L(ts.te), te_error=L(ts.te_error), ne=L(ts.ne), ne_error=L(ts.ne_error),
                      layout="[time][channel]", z=0.015)

# ---------------- CXRS (level 1 act, south beam, carbon) ----------------
cx = l1("act")
m = np.abs(cx.time.values - a.time) <= a.window
cx = cx.isel(time=np.flatnonzero(m))[["ss_temperature", "ss_temperature_error", "ss_velocity", "ss_velocity_error"]].load()
out["cxrs"] = dict(time=L(cx.time), radius=L(cx.majorradius), species="C",
                   ti=L(cx.ss_temperature), ti_error=L(cx.ss_temperature_error),
                   v_tor=L(cx.ss_velocity), v_tor_error=L(cx.ss_velocity_error), layout="[time][channel]", z=0.0)

# ---------------- NBI (level 1 anb) ----------------
nb = l1("anb").load()
t = nb.time.values
beams = {}
for b in ("ss", "sw"):
    if f"{b}_sum_power" not in nb: continue
    p = np.nan_to_num(nb[f"{b}_sum_power"].values * 1e6)             # no value while a beam is off
    if not np.nanmax(p) > 1e4: continue
    keep = (t >= -0.01) & (t <= a.time + 0.05)
    idx = np.flatnonzero(keep)[::max(1, int(round(4e-4 / np.median(np.diff(t)))))]   # ~2.5 kHz is plenty
    j = (t >= a.time - 0.01) & (t <= a.time + 0.01)
    fr = np.array([np.nanmean(nb[f"{b}_{c}_power"].values[j]) for c in ("full", "half", "third")])
    if not np.nanmean(p[j]) > 1e4: continue                           # beam off at this slice
    beams[b] = dict(time=L(t[idx]), power=L(np.clip(p[idx], 0, None)), power_at_slice=float(np.nanmean(p[j])),
                    power_fractions=L(np.clip(fr, 0, None) / np.clip(fr, 0, None).sum()))
for b, en in (("ss", a.e_ss), ("sw", a.e_sw)):
    if b in beams and en is not None and np.isfinite(en): beams[b]["energy"] = en * 1e3
out["nbi"] = beams

# ---------------- summary scalars (level 2) ----------------
su = l2("summary").load()
def at(v):
    j = np.abs(su.time.values - a.time) <= 0.01
    return float(np.nanmean(su[v].values[j])) if v in su else None
out["summary"] = {v: at(v) for v in ("ip", "power_ohm", "power_nbi", "power_radiated", "neutron_rates_total", "line_average_n_e")}

fn = f"{a.out}/mast_raw_{a.shot}_{int(round(a.time*1e3)):04d}.json"
json.dump(out, open(fn, "w"))
e = out["equilibrium"]
print(f"wrote {fn}")
print(f"EFIT t={e['time']:.3f}s Ip={e['ip']/1e6:.3f} MA B0={e['b0']:.3f} T @ {e['r0']} m  Rmag={e['rmag']:.3f}  Rout={e['r_out']:.3f}  W={e['plasma_energy']/1e3:.0f} kJ (wmhd {e['wmhd']/1e3:.0f}) dW/dt={e['dwdt']}")
print(f"Thomson: {len(out['thomson']['time'])} times x {len(out['thomson']['radius'])} ch | CXRS: {len(out['cxrs']['time'])} times x {len(out['cxrs']['radius'])} ch")
print("NBI:", {b: (round(v['power_at_slice']/1e6, 3), [round(x, 3) for x in v['power_fractions']]) for b, v in beams.items()})
print("summary:", out["summary"])
