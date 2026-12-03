#!/usr/bin/env julia

# Core transport validation: flux-matching predictions against frozen lists of experimental time slices.
#
#   julia --project=. run.jl d3d_Lmode_100 d3d_Hmode_100 --workdir WORK      (lists by name: see README.md)
#   julia --project=. run.jl lists/mast_100.txt --workdir WORK_MAST
#
# `--help` lists the options; see README.md for the stages, the lists and the uncertainty propagation.

include(joinpath(@__DIR__, "src", "CoreTransport.jl"))
CoreTransport.main(ARGS)
