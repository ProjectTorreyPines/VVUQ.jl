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
