# Core transport validation

Flux-matching predictions of FUSE against experiment: for every listed time slice the measured profiles are taken as
the starting point and as the boundary condition, the turbulent and neoclassical transport models are flux-matched
against the heating sources, and the predicted temperature, density and rotation profiles and the thermal stored energy
are compared with the measured ones.

## Files

| Path | Content |
|------|---------|
| `lists/d3d_Lmode_100.txt`, `lists/d3d_Hmode_100.txt` | 100 L-mode and 100 H-mode DIII-D time slices, one per shot. Not in the repository: see "DIII-D lists and reference results" |
| `lists/mast_100.txt` | 100 MAST time slices, one per shot, with the beam energies |
| `reference/*.csv` | per-slice errors of the reference runs on the listed slices (the DIII-D file is not in the repository) |
| `run.jl` | command line |
| `src/` | the stages |
| `workflow.toml` | lists and reference files with checksums and origin addresses, table of input uncertainties |
| `launchers/` | example batch launcher; optional launcher for the FUSE container |

## Run it

```bash
julia --project=. run.jl d3d_Lmode_100 d3d_Hmode_100 --workdir WORK_D3D --reference d3d_reference_metrics
julia --project=. run.jl lists/mast_100.txt --workdir WORK_MAST --reference reference/mast_reference_metrics.csv
```

### DIII-D lists and reference results

The DIII-D lists and the DIII-D reference file hold data with restricted access (the confinement mode of each slice
and measured stored energies), so they are kept in the origin of the Fusion Data Platform and not in this repository.
`workflow.toml` declares them with their checksum and, once they are published, their `origin` address. Give them to
`run.jl` by name, as above: with `VVUQ_LIST_SOURCE=origin` they are downloaded from the origin, otherwise copies are
expected at `lists/` and `reference/` of this folder (git ignores them there). The checksum is verified in both cases. The MAST list and reference file are public
and are part of the repository.

One run handles one device. From Julia: `include("src/CoreTransport.jl"); CoreTransport.validate(lists; workdir="WORK")`.

Stages (`--stage fetch,prepare,run,uq,analyze`; default all but `uq`; each one skips what is already done):

| Stage | What it does | Output in the work folder |
|-------|--------------|---------------------------|
| `fetch` | raw data of each shot or slice | `h5/` (DIII-D), `raw/` (MAST) |
| `prepare` | profile fits and sources, one FUSE input per listed slice | `db/fuse_prepared_inputs/` |
| `run` | flux match of every input with every model | `results/<fidelity>_<setup>/` |
| `uq` | propagation of the input uncertainties (optional) | `uq/<fidelity>_<setup>/` |
| `analyze` | acceptance, error tables, figures | `analysis/<setup>/` |

`--database DIR` validates an existing folder of prepared inputs (`DIR/fuse_prepared_inputs/ods_<shot>_<time_ms>.json`)
and skips fetch and prepare. `--shots a,b,c` restricts fetch and prepare to some shots, so they can be spread over jobs.
`--runs TGLFNN:model,GKNN:model` selects the models; `--help` lists everything.

### Time per stage

Measured on one CPU node (128 cores) for the frozen lists. Each run writes its own stage times to the `timings` entry of
the run manifest.

| Stage | DIII-D (195 shots, 200 slices) | MAST (100 slices) | Parallel over |
|-------|-------------------------------|-------------------|---------------|
| `fetch` | median 8 min and 150 MB per shot | median 3 min and 0.6 MB per slice | `--n_fetch` simultaneous fetches (default 4) |
| `prepare` | 16 min on 30 processes (3.4 h on one) | 2.4 min on one process | `--n_workers`, at most `--n_prepare` (default 30); DIII-D only |
| `run` | 9.6 min on 60 processes | 6.6 min on 60 processes | `--n_workers` |
| `analyze` | 1.4 min | 0.9 min | - |

The fetch time is set by the data servers and varies a lot from shot to shot. A DIII-D shot without channels in the first
charge-exchange analysis (`--CER_ANALYSIS_TYPE`, default `CERAUTO,CERQUICK`) is exported a second time with the next
one, which doubles its fetch time. In the DIII-D prepare stage a process
needs a few minutes before its first shot and about 20 s per shot afterwards; with 60 processes starting together the
first shot took over half an hour each and the stage 45 min, hence the limit of 30. A MAST slice is prepared in a second
or two, so that stage stays in one process.

## Container (optional)

The workflow does not need a container: the native installation above is the supported route, and a run is identified
by its manifest (commit, lists, settings, package versions), whatever it ran in. The container is a shortcut for trying
the workflow with the released models, without installing and precompiling FUSE. To validate a model of your own, use
the native installation and add your package checkout to it with `Pkg.develop`; the image's packages are fixed.

`launchers/run_container.sh` runs the workflow in the FUSE container image (`ghcr.io/projecttorreypines/fuse`), which
carries FUSE, its packages and a compiled system image. It takes the arguments of `run.jl`; on first use it adds VVUQ
to a copy of the image's environment (once per user and image version).

```bash
launchers/run_container.sh lists/mast_100.txt --workdir WORK_MAST --reference reference/mast_reference_metrics.csv
```

- **Versions.** The image fixes the package versions of its FUSE release; a native installation resolves the current
  ones. Results of the two agree only if the versions in their manifests agree.
- **Image.** With `podman-hpc` (NERSC) the launcher uses the shared image store of project m3739 if the user can read
  it, else the user's own store, else it pulls the image from the registry (about 20 GB, once). With `podman` or
  `docker` the image is pulled by the first run. `FUSE_IMAGE_VERSION` selects the tag (default `v1.2.2`).
- **Folders.** The checkout, the current folder, the home folder, the work folder and the folders of all paths on the
  command line are visible in the container under the same names; `VVUQ_CONTAINER_MOUNTS=/a:/b` adds more.
- **MAST fetch.** A python environment with numpy, xarray, zarr and s3fs is created next to the Julia environment on
  first use (`VVUQ_CONTAINER_CACHE`, default `~/.cache/vvuq_container`).
- **DIII-D fetch.** Source the setup of the FDP environment before calling the launcher (`FDP_PROJECT` set, `pixi` on
  the PATH, valid `fdp login`). The FDP folders are mounted and the exporter runs its python from inside the container.
- **Batch jobs.** Call the launcher from the job script in place of `julia`; the options are the same.

## Devices

| | DIII-D | MAST |
|---|---|---|
| data source | Fusion Data Platform (FDP); needs `fdp login` | public FAIR MAST archive; no credentials |
| fetch command | `VVUQ_FDP_PYTHON` (default `fdp run python -I`) | `VVUQ_MAST_PYTHON` (default `python`; needs numpy, xarray, zarr, s3fs) |
| profiles | Thomson and charge exchange fitted by FUSE on EFIT02 | Thomson and charge exchange fitted by FUSE on the archive EFIT |
| sources | FUSE beam, EC and ohmic sources | FUSE beam (on-axis geometry) and ohmic sources |
| flux-matching grid | rho = 0.1 to 0.75 | rho = 0.2 to 0.75 |
| evolved | Te, Ti, electron density, rotation | Te, Ti |
| neoclassical model | Hirshman-Sigmar (`--neoclassical yanccnn` for the Yancc-NN surrogate) | Yancc-NN surrogate |
| models | TGLF-NN SAT3 (DIII-D) and GKNN on it | TGLF-NN SAT3 (DIII-D + MAST-U + NSTX), GKNN on it, TGLF-NN SAT3 (MAST-U) |
| convergence gate scored at | every radius | rho >= 0.3 |
| extra acceptance | none | fitted thermal energy within 0.45-1.1 of the EFIT stored energy |
| assumed, not measured | none | flat Zeff of 1.5 with carbon as the only impurity; pure deuterium beam |

The Yancc-NN surrogates are large files that the NeoclassicalTransport package downloads on first use; the run and uq
stages do this once before the worker processes start. `--yanccnn_model` takes a model name or the path of a model.

The flux matcher uses the `simple` solver of `ActorFluxMatcher`, in which the relative change of a normalized gradient
per iteration is limited to 0.25, and stops after 500 iterations; `--algorithm`, `--step_limit` and `--max_iterations`
change these. A slice that has not matched by then is counted as not flux-matched (next section).

## Acceptance

A slice counts as flux-matched when, for the electron and the ion heat flux and at every scored radius with a positive
target,

    |Q_model + Q_neoclassical - Q_target| <= max(0.3 |Q_target|, 0.15 max_rho |Q_target|).

Errors are scored on flux-matched slices only, because an unconverged flux match keeps the measured profiles.

## How the slices were selected

**DIII-D.** The pool is a database of 7577 time slices that had been flux-matched with six transport models: five
TGLF-NN models (SAT0-quench, SAT0, SAT1, SAT2, SAT3) and the SAT3 model with the GKNN correction, on rho = 0.1 to 0.75
with electron and ion temperature, density and rotation evolved. The last column of each list gives the criterion a
slice met: `all6` (flux-matched for all six models) or `sat3+gknn` (flux-matched for the SAT3 TGLF-NN and the GKNN
runs; used to fill a list where fewer than 100 shots met `all6`). Further conditions: one slice per shot; shot 148980
or later (earlier shots lack the charge-exchange impurity data the profile fit needs); the FDP export of the shot loads
in FUSE. Within a shot the slice with the smallest spread of errors between the models is taken, and the shots are
drawn evenly over the shot-number range with a fixed random seed.

**MAST.** The pool is a set of stationary beam-heated phases of the FAIR MAST archive, one per shot, that were
flux-matched with the three models of the table above. The 100 listed slices are drawn, evenly over the shot-number
range and with a fixed random seed, from those that are flux-matched for all three models. Only these 100 slices and
their reference errors are published here.

## Uncertainty quantification

The measured inputs are uncertain, and the `uq` stage asks how much of the difference between prediction and
measurement that uncertainty can explain. The data do not yet carry uncertainties from an integrated data analysis, so
a fixed table stands in for them (`[uncertainties]` in `workflow.toml`, 1 sigma):

| Input | 1 sigma | What is scaled |
|-------|---------|----------------|
| Ti, rotation | 20 % | ion temperature profile; toroidal rotation profile |
| Te, ne | 12.5 % | electron temperature profile; electron and thermal ion density profiles |
| NB power | 10 % | beam sources (heat, particles, torque, driven current) |
| EC power | 5 % | EC sources (heat, driven current) |
| Ip, Bt | 2 % | consistent rescaling of the stored equilibrium |

Each input is a scale factor with nominal value 1. The flux match is run once on a FUSE `dd` whose numbers carry
derivatives (forward-mode automatic differentiation), which gives every predicted quantity y together with
dy/dln(input). The band is the linear combination of independent inputs,

    sigma_y = sqrt( sum_k (dy/dln(theta_k) * sigma_k)^2 ).

`analyze` then reports, per mode and model, the band of the predicted thermal stored energy, the share of each input in
it, and the deviation from the measurement in sigma (`uq_summary.json`, `uq_slices.csv`).

The measured profiles are also the starting point and the boundary condition of the flux match, so measurement and
prediction share inputs and their uncertainties are correlated. The deviation is therefore scored with the sigma of
the difference between prediction and measurement, in which the shared part cancels, and not with the two bands
side by side.

Figures of the uncertainty analysis:

| File | Content |
|------|---------|
| `wth_uq[_<mode>mode]` | predicted against measured thermal stored energy with 1 sigma error bars on both axes, equality and ±20 % lines. The two error bars of a point are correlated. |
| `compare_profiles_uq[_<mode>mode]` | top: mean measured and predicted profiles; shaded = typical 1 sigma of one slice from the inputs (rms over the slices), dotted = slice-to-slice spread of the measurement. Bottom: prediction / measurement − 1 with the band of that ratio; where the line leaves the band, the inputs do not explain the difference. The band closes where the profile is not evolved. |
| `uq_slices/uq_<shot>_<time_ms>.png` | one slice: measured profiles with error bars from the table, every model with its propagated band |

Limits to keep in mind:
- Each input is one factor for a whole profile: fully correlated along the radius, and independent of the other inputs.
- The measured profiles are the boundary condition of the flux match, so their uncertainty enters the prediction directly.
- Zeff is not varied.
- The band is linear. `--ensemble N` adds N sampled runs per slice, whose spread is reported next to the linear band.

## Output of `analyze`

`metrics.json` and the printed table give, per mode and model, how many slices were listed, prepared, run and
flux-matched, the mean relative error of Te, Ti, ne (averaged over rho <= `rho_end`) and of the thermal stored energy,
and the median and rms deviation of the predicted-to-measured stored energy ratio. With `--reference`, the errors of
the reference runs on the same slices are printed next to them. `slice_errors.csv` has one line per slice and model.

Figures: `flux_convergence.png` (predicted against target heat fluxes), `wth.png` (stored energy),
`profile_errors.png`, `quad_profile_<mode>mode_<fidelity>` (every flux-matched slice with mean and spread) and
`compare_profiles_<mode>mode` (the runs side by side on the slices that are flux-matched for all of them).
