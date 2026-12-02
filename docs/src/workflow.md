# Workflow

A validation run has four stages. Each one skips what is already done, so an interrupted run can be restarted with the
same command. Select stages with `--stage fetch,prepare,run,analyze` or the `stages` keyword of [`validate`](@ref).

| Stage | What it does | Output in the work folder |
|-------|--------------|---------------------------|
| `fetch` | FDP export of each shot (about 5 minutes and 50 MB per shot) | `h5/` |
| `prepare` | FUSE loads the shot, fits the profiles, computes the sources and writes one input per listed time | `db/fuse_prepared_inputs/` |
| `run` | `FUSE.StudyTGLFdb` flux-matches every input with every model | `results/<model setup>/` |
| `analyze` | convergence gate, error table, figures | `analysis/<setup>/` |

The outcome of fetch and prepare is recorded per shot in `status/`, and the export logs are in `logs/`.

## Fetch

The exporter `python/fdp_fuse_export.py` runs inside the FDP environment. The command that starts its Python is read
from the environment variable `VVUQ_FDP_PYTHON` (default `fdp run python -I`), for example

```bash
export VVUQ_FDP_PYTHON="pixi run --manifest-path $FDP_PROJECT/pixi.toml -e omas fdp run python -I"
```

`FDP_OMAS_ROOT` selects an OMAS source checkout. A batch job cannot answer the login prompt, so run `fdp login` before
submitting. `--shots a,b,c` restricts fetch and prepare to some shots, so they can be spread over several jobs.

## Prepare

For each shot FUSE reads the exported file, fits the profiles and computes the heating and current-drive sources at
every listed time. The listed time is matched to the nearest equilibrium time; a slice is rejected when the two are
more than `max_dt` apart. The charge-exchange analyses in `CER_analysis_types` are tried in order.

Fetch and prepare read DIII-D data only. For another device, pass a folder of prepared inputs
(`DIR/fuse_prepared_inputs/ods_<shot>_<time_ms>.json`) with `--database DIR`; the run then starts at the run stage.

## Run

Electron and ion temperature, density and rotation are flux-matched on rho = 0.1:0.05:`rho_end`. Every TGLF-NN model in
`models` is run with every entry of `fidelity` (`TGLFNN`, `GKNN`), with the neoclassical model given by
`neoclassical`. `--resume` keeps existing results and runs only the missing cases.

## Analyze

A slice counts as flux-matched when it passes the convergence gate [`converged`](@ref). Errors are scored on converged
slices only, because an unconverged flux match keeps the measured profiles.

  - `metrics.json` and the printed table: per mode and model, how many slices were listed, prepared, run and converged,
    and the mean relative error of Te, Ti, ne (averaged over rho <= `rho_end`) and of the thermal stored energy
  - `slice_errors.csv`: one line per slice and model; with `reference`, the errors of the reference runs on the same
    slices are added
  - `flux_convergence.png`: predicted against target heat fluxes
  - `wth.png`: predicted against measured thermal stored energy
  - `profile_errors.png`: mean relative error profiles
  - `quad_profile_<mode>mode_<fidelity>`: every converged slice with mean and spread
  - `compare_profiles_<mode>mode`: the runs side by side on the slices that converged for all of them
