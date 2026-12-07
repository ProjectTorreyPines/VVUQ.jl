# Notes for agents that run these workflows

Read the README of the workflow folder first (`workflows/<name>/README.md`); it lists the stages, options and outputs.

## How to run `core_transport`

1. Install the Julia environment of the workflow once, as in the top-level README:

   ```bash
   cd workflows/core_transport
   julia --project=. -e 'using Pkg; Pkg.develop(path="../.."); Pkg.instantiate(); Pkg.precompile()'
   ```

   This installs and precompiles FUSE and its packages from the Julia registry. It takes a while; do it once, on a
   compute node, before the first run, and not from several jobs at the same time.
2. Run the workflow:

   ```bash
   julia --project=. run.jl <lists> --workdir <WORK> [options]
   ```

Optional: where a container runtime is present (`podman-hpc`, `podman` or `docker`),
`launchers/run_container.sh <lists> --workdir <WORK> [options]` runs the same command in the published FUSE container
and skips step 1. Use it only for a quick test with the released models; it fixes the package versions of its FUSE
release.

To validate a model under development, use the native installation and add the checkout to the workflow environment
(for example `Pkg.develop(path="/path/to/TurbulentTransport")`) before the run.

- One run handles one device. Use a new `--workdir` per device and per rerun; every stage skips what is already there.
- DIII-D data come through the Fusion Data Platform: source the FDP setup before the run and check that `fdp login`
  is valid. Do not start a login from a batch job. MAST data are public and need no credentials.
- Run the stages on a compute node (batch or interactive allocation), not on a login node. The fetch stage is the
  slowest; `--n_fetch` sets how many shots are fetched at a time.
- The DIII-D lists and the DIII-D reference file are not in the repository (restricted data). Give them by name
  (`d3d_Lmode_100 d3d_Hmode_100 --reference d3d_reference_metrics`): they come from the FDP origin with
  `VVUQ_LIST_SOURCE=origin`, or from copies in `lists/` and `reference/` of the workflow folder. Never add them, or any
  measured value, stored energy or confinement-mode label of a DIII-D shot, to the repository.
- Pass `--reference reference/<device>_reference_metrics.csv` to get the comparison with the reference runs, and report
  the tables in `<WORK>/analysis/<setup>/` together with the run manifest in `<WORK>/manifests/`.
- Reproducibility rests on the run manifest (repository commit, list checksums, settings, package versions), not on a
  fixed image: keep the manifest with every result, and compare its package versions with those of the reference
  before comparing numbers.
- The lists are frozen: do not edit them. Their checksums are in `workflow.toml` and are checked by every run.

## How to run `neoclassical`

Same installation step in `workflows/neoclassical`, then:

```bash
julia --project=. run.jl mast_100 --workdir WORK_NEO --reference mast_neoclassical_metrics
```

- It runs the flux matches of `core_transport` twice, with `--candidate` (default `yanccnn`) and `--baseline`
  (`hirshmansigmar`), and compares the predicted ion temperature of the two on the slices flux-matched with both.
- Report the table printed at the end together with that of the reference; the figure is `ti_comparison.png` in
  `analysis/neoclassical_<candidate>_vs_<baseline>/`.

## How to run `whole_shot`

Same installation step in `workflows/whole_shot`, then:

```bash
julia --project=. run.jl d3d_200000 --workdir <WORK>
```

- It simulates one discharge twice: as a series of stationary slices and as one time-dependent simulation. The
  time-dependent simulation is one long task per model; give the job hours, not minutes, and one node.
- To check the installation first, run a small piece: `--mode stationary --slices 3040` or
  `--mode time_dependent --t_start 3.0 --t_end 3.2 --fidelity TGLFNN`.
- Models: `--fidelity TGLFNN,GKNN,FINN` and `--pedestal none,dynamic,fuse29`. `FINN` and `fuse29` have no linear band:
  add `--ensemble 30` (at least 3) to get one. `--fidelity FINN --pedestal fuse29` is the fully predictive combination
  the digital twin runs, with no measured L-H times. The fuse29 files are downloaded on first use; set
  `FUSE_PEDESTAL_NN_DIR` to a folder that already holds them to skip the download.
- Report `<WORK>/analysis/<shot>/phase_metrics.csv` with the run manifest. The figures and movies in that folder show
  measured DIII-D profiles: keep them in the work folder and do not add them to a public repository.
