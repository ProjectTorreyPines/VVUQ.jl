[![CI](https://github.com/ProjectTorreyPines/VVUQ.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/ProjectTorreyPines/VVUQ.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/github/ProjectTorreyPines/VVUQ.jl/graph/badge.svg)](https://codecov.io/github/ProjectTorreyPines/VVUQ.jl)
[![docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://projecttorreypines.github.io/VVUQ.jl/dev)

# VVUQ.jl

Verification, validation and uncertainty quantification of [FUSE](https://github.com/ProjectTorreyPines/FUSE.jl)
models against experiment.

The repository is a collection of validation workflows. Each workflow has its own folder with its scripts, its frozen
lists of discharges and time slices, and a README. A workflow can be rerun at any time (for example with a newly
trained model) and is then scored on the same slices as before.

## Workflows

| Folder | What is validated | Devices | Status |
|--------|-------------------|---------|--------|
| [`workflows/core_transport`](workflows/core_transport) | flux-matched temperature, density and rotation profiles and thermal stored energy from TGLF-NN and GKNN, with input-uncertainty bands | DIII-D (100 L-mode + 100 H-mode slices), MAST (100 slices) | working |
| [`workflows/whole_shot`](workflows/whole_shot) | a whole discharge simulated as a series of stationary slices and as one time-dependent simulation: thermal stored energy and profiles through ramp, L-H transition and flat-top, with input-uncertainty bands | DIII-D (one discharge) | working |
| [`workflows/neoclassical`](workflows/neoclassical) | the ion temperature predicted with a candidate neoclassical model (Yancc-NN) against a baseline (Hirshman-Sigmar), with the same flux match otherwise | MAST (100 slices) | working |
| [`workflows/pedestal`](workflows/pedestal) | pedestal height and width from EPED-NN | DIII-D | skeleton |

Planned: heating and current-drive sources (TORBEAM, RABBIT and the simple beam model against each other), the L-H
power threshold, equilibrium solvers.

## Layout

| Path | Content |
|------|---------|
| `src/` | shared library `VVUQ`: slice lists, list checksums, convergence gate, error metrics, uncertainty propagation, stage bookkeeping, run manifest. No heavy dependencies. |
| `ext/VVUQFUSEExt/` | the part of the library that needs FUSE, loaded together with it: DIII-D and MAST data into a FUSE `dd`, the flux-matching case runner, seeding of uncertain inputs |
| `devices/` | data fetchers shared by the workflows (DIII-D through the Fusion Data Platform, MAST from the public FAIR MAST archive) |
| `workflows/<name>/` | one validation workflow: `README.md`, `workflow.toml`, `run.jl`, `src/`, `lists/`, `reference/` |
| `provenance/` | registration of runs in the Common Metadata Framework, publication of lists |

## What every workflow has in common

- **Stages.** `fetch` (raw data) → `prepare` (model inputs) → `run` (the models) → `uq` (optional: propagation of input
  uncertainties) → `analyze` (acceptance, metrics, figures). Each stage skips what is already done.
- **`workflow.toml`.** Name, version, stages, the lists with their checksums and their address in the FDP origin, and
  the table of input uncertainties.
- **Frozen lists.** One slice per line, `device shot time_ms [mode [extra ...]]`. The copy in the repository is used
  by default; with `VVUQ_LIST_SOURCE=origin` a list is downloaded from the FDP origin. Lists and reference results with
  restricted data (the DIII-D ones) are kept in the origin only and are not in the repository. The checksum in `workflow.toml`
  is checked in both cases.
- **Run manifest.** Every run writes `manifests/run_manifest_<time>.json` into its work folder: workflow and repository
  commit, lists with checksums, settings, package versions, and the result files with checksums. `provenance/record_cmf.py`
  registers a manifest in the Common Metadata Framework, so that a published result can be traced to the lists and
  scripts that produced it.

## Running a workflow

Each workflow folder is a Julia project that depends on `VVUQ` and on what the workflow needs:

```bash
cd workflows/core_transport
julia --project=. -e 'using Pkg; Pkg.develop(path="../.."); Pkg.instantiate()'
julia --project=. run.jl lists/mast_100.txt --workdir WORK
```

This native installation is the supported route. It is also the one to use for testing a model of your own: add your
checkout to the environment (for example `Pkg.develop(path="/path/to/TurbulentTransport")`) and run as above; the run
manifest records what was used. As an option, workflows built on FUSE can also run from the published FUSE container,
which saves the installation and precompilation of FUSE and is a quick way to try a workflow with the released models:
`workflows/core_transport/launchers/run_container.sh` takes the arguments of `run.jl`.

See the README of the workflow for its options and output.

## Adding a workflow

1. Create `workflows/<name>/` with `README.md`, `workflow.toml` (name, version, stages, lists), `Project.toml` and `run.jl`.
2. Put the frozen lists in `lists/` and record their checksums in `workflow.toml`.
3. Implement the stages in `src/`, using the shared pieces of `VVUQ` (lists, gate, metrics, status files, manifest) and,
   for DIII-D or MAST data, the fetchers in `devices/` and the functions of the FUSE extension.
4. Add tests in `test/` and a line to the table above.
