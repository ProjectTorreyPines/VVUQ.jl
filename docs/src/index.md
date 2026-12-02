# VVUQ.jl

Validation of [FUSE](https://github.com/ProjectTorreyPines/FUSE.jl) transport models against experiment, on frozen
lists of time slices.

The package takes plain-text lists of time slices, fetches the DIII-D data from scratch through the Fusion Data
Platform (FDP), runs the FUSE flux matcher on every slice and compares the predicted profiles and stored energy with
the measured ones. The lists are frozen, so a rerun (for example with a newly trained transport model) is scored on the
same slices as the previous one.

## Quick start

Install the package in a Julia environment that has the FUSE registry. The fetch stage also needs the FDP environment
with OMAS and a valid `fdp login`.

```julia
using VVUQ
validate(joinpath.(lists_dir(), ["d3d_Lmode_100.txt", "d3d_Hmode_100.txt"]);
    workdir="WORK", reference=joinpath(lists_dir(), "d3d_reference_metrics.csv"))
```

The same run from the command line:

```bash
julia --project=. scripts/run_fluxmatch_validation.jl lists/d3d_Lmode_100.txt lists/d3d_Hmode_100.txt \
      --workdir WORK --reference lists/d3d_reference_metrics.csv
```

  - [Workflow](@ref): the four stages, their options and their output
  - [Slice lists](@ref): the list format and how the shipped DIII-D slices were selected
  - [API Reference](@ref)
