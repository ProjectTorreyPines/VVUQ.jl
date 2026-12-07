#!/usr/bin/env julia

# Neoclassical model validation: the ion temperature predicted with a candidate neoclassical model (Yancc-NN) against
# a baseline (Hirshman-Sigmar), on a frozen list of time slices.
#
#   julia --project=. run.jl mast_100 --workdir WORK --reference mast_neoclassical_metrics
#
# `--help` lists the options; see README.md for the stages and the outputs.

include(joinpath(@__DIR__, "src", "Neoclassical.jl"))
Neoclassical.main(ARGS)
