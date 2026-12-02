#!/usr/bin/env julia

# Pedestal validation (skeleton): EPED-NN predictions against the measured pedestal.
#
#   julia --project=. run.jl LIST... --workdir WORK [--stage fetch,prepare,run,analyze]
#
# See README.md for what is implemented.

include(joinpath(@__DIR__, "src", "Pedestal.jl"))
Pedestal.main(ARGS)
