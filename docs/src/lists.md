# Slice lists

A list holds one slice per line; `#` starts a comment and columns after the mode are ignored:

```
# device shot time_ms mode
D3D 149705 2100 L
```

The lists shipped with the package are in [`lists_dir`](@ref):

| File | Content |
|------|---------|
| `d3d_Lmode_100.txt` | 100 L-mode DIII-D time slices, one per shot |
| `d3d_Hmode_100.txt` | 100 H-mode DIII-D time slices, one per shot |
| `d3d_reference_metrics.csv` | per-slice errors of the reference runs that the slices were selected from |

## How the DIII-D slices were selected

The pool is a database of 7577 DIII-D time slices that had been flux-matched with six transport models:
five TGLF-NN models (SAT0-quench, SAT0, SAT1, SAT2, SAT3) and the SAT3 model with the GKNN correction,
on rho = 0.1 to 0.75 with electron and ion temperature, density and rotation evolved. A slice counts as
converged for a model when it passes the gate [`converged`](@ref) with the default tolerances.

The last column of each list gives the criterion a slice met: `all6` (converged for all six models) or
`sat3+gknn` (converged for the SAT3 TGLF-NN and the GKNN runs; used to fill a list where fewer than
100 shots met `all6`). Further conditions: one slice per shot; shot 148980 or later (earlier shots lack
the charge-exchange impurity data the profile fit needs); the FDP export of the shot loads in FUSE.
Within a shot the slice with the smallest spread of errors between the models is taken, and the shots
are drawn evenly over the shot-number range with a fixed random seed.
