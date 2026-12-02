"""
    VVUQ

Validation of FUSE transport models against frozen lists of experimental time slices.

The workflow has four stages, each of which skips what is already done:

  - `fetch`    DIII-D shot data through the Fusion Data Platform (FDP)
  - `prepare`  one single-time FUSE input per listed (shot, time)
  - `run`      `FUSE.StudyTGLFdb` flux-matches every input with every model
  - `analyze`  convergence gate, error metrics and figures

See [`validate`](@ref) for the Julia entry point and [`main`](@ref) for the command line.
"""
module VVUQ

import FUSE
import JSON
import LaTeXStrings
import ArgParse
using Plots
using Distributed
using Printf
using Statistics
using Dates

const IMAS = FUSE.IMAS

include("lists.jl")
include("settings.jl")
include("gate.jl")
include("fetch.jl")
include("prepare.jl")
include("run.jl")
include("plots.jl")
include("analyze.jl")
include("cli.jl")

export Slice, Settings, read_lists, lists_dir, converged, validate

end
