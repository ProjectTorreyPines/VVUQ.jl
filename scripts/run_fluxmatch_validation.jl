#!/usr/bin/env julia

# Flux-matching validation of FUSE transport models against frozen lists of experimental time slices.
#
#   julia --project=.. run_fluxmatch_validation.jl ../lists/d3d_Lmode_100.txt ../lists/d3d_Hmode_100.txt --workdir WORK
#
# `--help` lists the options; see the README for the stages and the list format.

import VVUQ
VVUQ.main(ARGS)
