"""
    Neoclassical

Validation of a neoclassical transport model in the profile prediction: the same flux match of the temperatures is run
with a candidate model (Yancc-NN) and with a baseline (Hirshman-Sigmar) on a frozen list of time slices, and the
predicted ion temperature of the two is compared with the measured one. The flux matches are those of the core
transport workflow, whose stages are reused. See the README of this folder.
"""
module Neoclassical

import VVUQ
import VVUQ: Slice, key
import JSON
import ArgParse
using Printf
using Statistics
using Dates

include(joinpath(@__DIR__, "..", "..", "core_transport", "src", "CoreTransport.jl"))
using Plots

const WORKFLOW_DIR = normpath(joinpath(@__DIR__, ".."))
const STAGES = ("fetch", "prepare", "run", "analyze")
const RHO_POINTS = (0.2, 0.3, 0.5, 0.7)      # radii at which the predicted over the measured ion temperature is tabulated
const MODEL_LABEL = Dict("yanccnn" => "Yancc-NN", "hirshmansigmar" => "Hirshman-Sigmar", "changhinton" => "Chang-Hinton", "neo" => "NEO")
const MODEL_COLOR = ("#2f74d0", "#e2603a")   # candidate, baseline
label_of(model) = get(MODEL_LABEL, model, model)
rho_name(rho) = "Ti_ratio_" * replace(@sprintf("%.2f", rho), "." => "p")
const COLUMNS = ["shot", "time_ms", "neoclassical", "converged", "mre_Te", "mre_Ti", rho_name.(RHO_POINTS)..., "Wth_ratio", "Qi_neo", "Qi_neo_share"]

include("metrics.jl")
include("plots.jl")
include("cli.jl")

end
