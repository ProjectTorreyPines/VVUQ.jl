#!/usr/bin/env julia

# Whole-shot validation: one discharge simulated as a series of stationary slices and as one time-dependent
# simulation, each with uncertainty bands from the input uncertainties.
#
#   julia --project=. run.jl d3d_200000 --workdir WORK
#
# `--help` lists the options; see README.md for the stages and the outputs.

include(joinpath(@__DIR__, "src", "WholeShot.jl"))
WholeShot.main(ARGS)
