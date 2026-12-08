"""
    WholeShot

Whole-shot validation: one discharge simulated with FUSE as a series of stationary slices and as one time-dependent
simulation, each on a data structure of dual numbers, so that every result comes with a 1 sigma band from the
uncertainties of the inputs. See the README of this folder.
"""
module WholeShot

import VVUQ
import VVUQ: Slice
import FUSE
import ForwardDiff
import JSON
import ArgParse
import Logging
import Random
using Plots
using Distributed
using Printf
using Statistics
using Dates

const IMAS = FUSE.IMAS
const WORKFLOW_DIR = normpath(joinpath(@__DIR__, ".."))
const DEVICES_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "devices"))

include("settings.jl")
include("fetch.jl")
include("prepare.jl")
include("simulate.jl")
include("replay.jl")
include("run.jl")
include("analyze.jl")
include("plots.jl")
include("cli.jl")

end
