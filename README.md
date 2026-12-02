[![CI](https://github.com/ProjectTorreyPines/VVUQ.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ProjectTorreyPines/VVUQ.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/github/ProjectTorreyPines/VVUQ.jl/graph/badge.svg)](https://codecov.io/github/ProjectTorreyPines/VVUQ.jl)
[![docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://projecttorreypines.github.io/VVUQ.jl/dev)

# VVUQ.jl

Validation of [FUSE](https://github.com/ProjectTorreyPines/FUSE.jl) transport models against experiment, on frozen
lists of time slices.

The package takes plain-text lists of time slices, fetches the DIII-D data from scratch through the Fusion Data
Platform (FDP), runs the FUSE flux matcher on every slice and compares the predicted profiles and stored energy with
the measured ones. The lists are frozen, so a rerun (for example with a newly trained transport model) is scored on the
same slices as the previous one.

## Contents

| Path | Content |
|------|---------|
| `lists/d3d_Lmode_100.txt`, `lists/d3d_Hmode_100.txt` | 100 L-mode and 100 H-mode DIII-D time slices, one per shot |
| `lists/d3d_reference_metrics.csv` | per-slice errors of the reference runs that the slices were selected from |
| `src/` | the workflow: lists, convergence gate, the four stages, figures, command line |
| `python/fdp_fuse_export.py` | exports one DIII-D shot through FDP into the file `FUSE.case_parameters(:D3D, ...)` reads |
| `scripts/run_fluxmatch_validation.jl` | command-line script |
| `scripts/run_perlmutter.sbatch` | example batch launcher |

A list holds one slice per line; `#` starts a comment and columns after the mode are ignored:

```
# device shot time_ms mode
D3D 149705 2100 L
```

## How the slices were selected

The pool is a database of 7577 DIII-D time slices that had been flux-matched with six transport models:
five TGLF-NN models (SAT0-quench, SAT0, SAT1, SAT2, SAT3) and the SAT3 model with the GKNN correction,
on rho = 0.1 to 0.75 with electron and ion temperature, density and rotation evolved. A slice counts as
converged for a model when, for the electron and the ion heat flux and at every radius,

    |Q_model + Q_neoclassical - Q_target| <= max(0.3 |Q_target|, 0.15 max_rho |Q_target|).

The last column of each list gives the criterion a slice met: `all6` (converged for all six models) or
`sat3+gknn` (converged for the SAT3 TGLF-NN and the GKNN runs; used to fill a list where fewer than
100 shots met `all6`). Further conditions: one slice per shot; shot 148980 or later (earlier shots lack
the charge-exchange impurity data the profile fit needs); the FDP export of the shot loads in FUSE.
Within a shot the slice with the smallest spread of errors between the models is taken, and the shots
are drawn evenly over the shot-number range with a fixed random seed.

## Run it

Install the package in a Julia environment that has the FUSE registry. The fetch stage also needs the FDP environment
with OMAS and a valid `fdp login`.

From the command line:

```bash
julia --project=. scripts/run_fluxmatch_validation.jl lists/d3d_Lmode_100.txt lists/d3d_Hmode_100.txt \
      --workdir WORK --reference lists/d3d_reference_metrics.csv
```

or from Julia:

```julia
using VVUQ
validate(joinpath.(lists_dir(), ["d3d_Lmode_100.txt", "d3d_Hmode_100.txt"]);
    workdir="WORK", reference=joinpath(lists_dir(), "d3d_reference_metrics.csv"))
```

Stages (`--stage fetch,prepare,run,analyze`, or the `stages` keyword; each one skips what is already done):

| Stage | What it does | Output in `WORK/` |
|-------|--------------|-------------------|
| `fetch` | FDP export of each shot (about 5 minutes and 50 MB per shot) | `h5/` |
| `prepare` | FUSE loads the shot, fits the profiles, computes the sources and writes one input per listed time | `db/fuse_prepared_inputs/` |
| `run` | `FUSE.StudyTGLFdb` flux-matches every input with every model | `results/<model setup>/` |
| `analyze` | convergence gate, error table, figures | `analysis/<setup>/` |

The fetch stage starts the exporter with the command in the environment variable `VVUQ_FDP_PYTHON` (default
`fdp run python -I`); `FDP_OMAS_ROOT` selects an OMAS source checkout. `--shots a,b,c` restricts fetch
and prepare to some shots, so they can be spread over several jobs.

Useful options: `--models` (TGLF-NN model names), `--fidelity TGLFNN,GKNN`, `--neoclassical
hirshmansigmar|yanccnn`, `--rho_end`, `--n_workers`. The keywords of `validate` are documented in `?Settings`.

Fetch and prepare read DIII-D data only. `--database DIR` validates an existing folder of prepared inputs
(`DIR/fuse_prepared_inputs/ods_<shot>_<time_ms>.json`, any device) and skips those two stages.

## Output

`analysis/<setup>/metrics.json` and the printed table give, per mode and model, how many slices were
listed, prepared, run and converged, and the mean relative error of Te, Ti, ne (averaged over
rho <= `rho_end`) and of the thermal stored energy over the converged slices. Errors are scored on
converged slices only, because an unconverged flux match keeps the measured profiles. With
`--reference`, the errors of the reference runs on the same slices are printed next to them.
`slice_errors.csv` has one line per slice and model.

Figures: `flux_convergence.png` (predicted against target heat fluxes), `wth.png` (stored energy),
`profile_errors.png`, `quad_profile_<mode>mode_<fidelity>` (every converged slice with mean and spread) and
`compare_profiles_<mode>mode` (the runs side by side on the slices that converged for all of them).

The convergence gate is also available on its own as `converged(row; tol=0.3, floor=0.15)`.
