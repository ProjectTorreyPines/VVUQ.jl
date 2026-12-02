#!/usr/bin/env julia

# Core transport validation: flux-matching predictions against frozen lists of experimental time slices.
#
#   julia --project=. run.jl lists/d3d_Lmode_100.txt lists/d3d_Hmode_100.txt --workdir WORK
#   julia --project=. run.jl lists/mast_100.txt --workdir WORK_MAST
#
# `--help` lists the options; see README.md for the stages, the lists and the uncertainty propagation.

include(joinpath(@__DIR__, "src", "CoreTransport.jl"))
CoreTransport.main(ARGS)
