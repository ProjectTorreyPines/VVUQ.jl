"""
    Pedestal

Skeleton of the pedestal validation workflow: EPED-NN predictions of pedestal height and width against the measured
pedestal. The stages are outlined; `prepare`, `run`, `uq` and `analyze` are not implemented yet. See the README.

FUSE is loaded by the stages that need it, so the command line and the metrics work without it.
"""
module Pedestal

import VVUQ
import VVUQ: Slice, key
import ArgParse
import JSON
using Printf
using Statistics

const WORKFLOW_DIR = normpath(joinpath(@__DIR__, ".."))
const STAGES = ("fetch", "prepare", "run", "uq", "analyze")

not_implemented(stage, todo) = error("pedestal workflow: the $stage stage is not implemented yet. To do: $todo")

"""
    fetch_stage(slices, workdir)

DIII-D shot data through FDP, as in the core transport workflow (`devices/d3d/fdp_fuse_export.py`).
"""
fetch_stage(slices, workdir) = not_implemented("fetch", "call the DIII-D exporter per shot, as CoreTransport.fetch_stage does")

"""
    prepare_stage(slices, workdir)

For every listed phase: the FUSE `dd` (`VVUQ.prepare_d3d_shot`) and the measured pedestal height and width, e.g. from
`IMAS.pedestal_finder(cp1d.pressure, cp1d.grid.psi_norm)`; written to `workdir/db/`.
"""
prepare_stage(slices, workdir) = not_implemented("prepare", "build the dd per phase and extract the measured pedestal (fit method and ELM-cycle averaging as in the reference paper)")

"""
    run_stage(slices, workdir, models)

EPED-NN prediction for every prepared phase and every model of `[models]` in `workflow.toml`, e.g.
`act.ActorEPED.nn_model = :fixed_nesep_ratio; pped, wped, sigma = FUSE.run_EPED(dd; ...)`.
"""
run_stage(slices, workdir, models) = not_implemented("run", "call FUSE.run_EPED on each prepared dd for each nn_model and store height, width and the ensemble spread")

"""
    uq_stage(slices, workdir, inputs)

Input-uncertainty band of the predicted height: one EPED-NN evaluation on `VVUQ.seeded_dd(dd, names)`.
"""
uq_stage(slices, workdir, inputs) = not_implemented("uq", "evaluate EPED-NN on a seeded dual-number dd and store the derivatives")

"""
    regime_metrics(measured, predicted)

Metrics of one regime from measured and predicted pedestal heights: number of phases, median of measured over
predicted, median absolute relative error [%] and the fraction of phases within 20 %.
"""
function regime_metrics(measured::AbstractVector, predicted::AbstractVector)
    ratio = measured ./ predicted
    return (n=length(ratio), median_ratio=median(ratio), mare=VVUQ.median_absolute_relative_error(predicted, measured),
        f20=VVUQ.fraction_within(predicted ./ measured, 0.2))
end

"""
    analyze_stage(slices, workdir)

Per regime (fourth column of the list) and model: [`regime_metrics`](@ref) and the figures of measured against
predicted height.
"""
analyze_stage(slices, workdir) = not_implemented("analyze", "collect the prepared and predicted pedestals and report regime_metrics per regime and model")

function parse_commandline(args)
    s = ArgParse.ArgParseSettings(; description="Pedestal validation (skeleton) from lists of `device shot time_ms regime` lines.")
    ArgParse.@add_arg_table! s begin
        "lists"
        help = "one or more list files"
        nargs = '+'
        "--workdir"
        help = "folder for data, results and analysis"
        default = "vvuq_pedestal_work"
        "--stage"
        help = "comma-separated subset of fetch,prepare,run,uq,analyze"
        default = "fetch,prepare,run,analyze"
    end
    return ArgParse.parse_args(args, s)
end

"""
    main(args=ARGS)

Command-line entry point, used by `run.jl`.
"""
function main(args=ARGS)
    a = parse_commandline(args)
    wf = VVUQ.load_workflow(WORKFLOW_DIR)
    slices = VVUQ.read_lists(a["lists"])
    stages = VVUQ.select_stages(String.(split(a["stage"], ","; keepempty=false)), STAGES)
    workdir = abspath(a["workdir"])
    println("pedestal ($(get(wf, "status", ""))): $(length(slices)) phases in regimes $(join(sort(unique(s.mode for s in slices)), ", ")); stages: $(join(stages, ", "))")
    "fetch" in stages && fetch_stage(slices, workdir)
    "prepare" in stages && prepare_stage(slices, workdir)
    "run" in stages && run_stage(slices, workdir, wf["models"])
    "uq" in stages && uq_stage(slices, workdir, VVUQ.uncertain_inputs(wf["uncertainties"]))
    "analyze" in stages && analyze_stage(slices, workdir)
    return nothing
end

end
