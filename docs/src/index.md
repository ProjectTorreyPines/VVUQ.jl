# VVUQ.jl

Verification, validation and uncertainty quantification of [FUSE](https://github.com/ProjectTorreyPines/FUSE.jl)
models against experiment.

The repository is a collection of validation workflows. Each workflow has its own folder with its scripts, its frozen
lists of discharges and time slices, and a README. A workflow can be rerun at any time (for example with a newly
trained model) and is then scored on the same slices as before.

| Workflow | What is validated | Devices | Status |
|----------|-------------------|---------|--------|
| Core transport | flux-matched profiles and thermal stored energy from TGLF-NN and GKNN, with input-uncertainty bands | DIII-D, MAST | working |
| Whole shot | stationary slices and a time-dependent simulation of a whole discharge, with input-uncertainty bands | DIII-D | working |
| Neoclassical | ion temperature predicted with a candidate neoclassical model (Yancc-NN) against a baseline (Hirshman-Sigmar) | MAST | working |
| Pedestal | pedestal height and width from EPED-NN | DIII-D | skeleton |

## What every workflow has in common

- **Stages.** `fetch` (raw data) → `prepare` (model inputs) → `run` (the models) → `uq` (optional: propagation of input
  uncertainties) → `analyze` (acceptance, metrics, figures). Each stage skips what is already done.
- **`workflow.toml`.** Name, version, stages, the lists with their checksums and their address in the FDP origin, and
  the table of input uncertainties.
- **Frozen lists.** One slice per line, `device shot time_ms [mode [extra ...]]`, verified against a checksum.
- **Run manifest.** Every run records the workflow, the repository commit, the lists, the settings, the package
  versions and the result files, for registration in the Common Metadata Framework.

## The shared library

The package `VVUQ` itself is small and has no heavy dependencies: lists, checksums, the convergence gate, error
metrics, linear propagation of input uncertainties, stage bookkeeping and the run manifest. The functions that need
FUSE (DIII-D and MAST data into a FUSE `dd`, the flux-matching case runner, seeding of uncertain inputs) are in a
package extension that loads together with FUSE. See the [API Reference](@ref).
