"""
    CoreTransport

Core transport validation: FUSE flux-matching predictions of temperature, density and rotation profiles and of the
thermal stored energy against experiment, on frozen lists of time slices. See the README of this folder.
"""
module CoreTransport

import VVUQ
import VVUQ: Slice, key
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
const WORKFLOW_DIR = normpath(joinpath(@__DIR__, ".."))
const DEVICES_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "devices"))

include("settings.jl")
include("fetch.jl")
include("prepare.jl")
include("run.jl")
include("plots.jl")
include("uq_plots.jl")
include("analyze.jl")
include("cli.jl")

end
