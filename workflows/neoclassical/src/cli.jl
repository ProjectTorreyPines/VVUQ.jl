default_model(device, fidelity) = (runs = [m for (f, m) in CoreTransport.DEVICE_DEFAULTS[uppercase(device)].runs if f == fidelity];
    isempty(runs) ? error("no default model for $fidelity on $device: give --model") : first(runs))
comparison_dir(workdir, candidate, baseline) = joinpath(abspath(workdir), "analysis", "neoclassical_$(candidate)_vs_$(baseline)")

"""
    compare_stage(slices, device, candidate, baseline, runs; reference="", kw...)

Per-slice metrics of the two neoclassical models, their comparison (printed, with that of the reference file when one
is given) and the figure, written to `workdir/analysis/neoclassical_<candidate>_vs_<baseline>/`. Returns that folder.
"""
function compare_stage(slices, device, candidate, baseline, runs; reference="", kw...)
    records = Dict{String,Any}()
    rows = Dict{String,Any}[]
    cfg = nothing
    for neo in (candidate, baseline)
        cfg = CoreTransport.Settings(device; kw..., runs, neoclassical=neo)
        records[neo] = CoreTransport.load_records(slices, cfg)
        isempty(records[neo]) && error("no results with neoclassical=$neo in $(joinpath(CoreTransport.workdir(cfg), "results")): run the `run` stage first")
        append!(rows, slice_metrics(records[neo], neo, cfg.rho_end))
    end
    out = comparison_dir(cfg.workdir, candidate, baseline)
    mkpath(out)
    write_slice_metrics(joinpath(out, "slice_metrics.csv"), rows)
    s = summarize(rows, candidate, baseline)
    fidelity, model = runs[1]
    run_label = "$(CoreTransport.device_title(device)), $(get(CoreTransport.FIDELITY_LABEL, fidelity, fidelity)) $model, $(length(slices)) listed slices"
    println()
    print_summary(stdout, s; title=run_label)
    if !isempty(reference)
        ref = summarize(read_slice_metrics(reference), candidate, baseline)
        s["reference"] = ref
        println()
        print_summary(stdout, ref; title="reference ($(basename(reference)))")
    end
    open(io -> JSON.print(io, s, 2), joinpath(out, "metrics.json"), "w")
    if s["n_common"] >= 2
        pick(neo) = (by = Dict(r.key => r for r in records[neo] if r.pe !== nothing); [by[k] for k in s["common"] if haskey(by, k)])
        a, b = pick(candidate), pick(baseline)
        keep = intersect([r.key for r in a], [r.key for r in b])
        a, b = [r for r in a if r.key in keep], [r for r in b if r.key in keep]
        comparison_figure(a, b, (label_of(candidate), label_of(baseline)), (cfg.rho_start, cfg.rho_end), joinpath(out, "ti_comparison");
            title="$run_label: the $(length(a)) flux-matched with both neoclassical models")
    else
        @warn "fewer than two slices are flux-matched with both models: no figure"
    end
    println("\ncomparison written to $out")
    return out
end

"""
    validate(lists; stages=STAGES, candidate="yanccnn", baseline="hirshmansigmar", fidelity="GKNN", model="", reference="", kw...)

Run the workflow on one or more lists of one device. The flux matches use the transport model `fidelity` with the
TGLF-NN `model` (default: that of the device in the core transport workflow) and the two `ActorNeoclassical` models
`candidate` and `baseline`. The other keywords are those of `CoreTransport.Settings` (`workdir`, `database`,
`yanccnn_model`, `n_workers`, `resume`, `algorithm`, ...). Returns the folder of the comparison, or `nothing` when the
`analyze` stage is not run.
"""
function validate(lists; stages=collect(STAGES), candidate="yanccnn", baseline="hirshmansigmar", fidelity="GKNN", model="", reference="", kw...)
    candidate == baseline && error("candidate and baseline are the same neoclassical model ($candidate)")
    wf = VVUQ.load_workflow(WORKFLOW_DIR)
    lists = [VVUQ.resolve_declared(wf, "lists", l) for l in (lists isa AbstractString ? [lists] : collect(lists))]
    isempty(reference) || (reference = VVUQ.resolve_declared(wf, "reference", reference))
    slices = VVUQ.read_lists(lists)
    device = VVUQ.single_device(slices)
    stages = VVUQ.select_stages(stages, STAGES)
    runs = [(String(fidelity), isempty(model) ? default_model(device, fidelity) : String(model))]
    kw = (; (k => v for (k, v) in pairs(kw) if v !== nothing)...)
    println("neoclassical validation: $(label_of(candidate)) against $(label_of(baseline)) with $(runs[1][1]) $(runs[1][2]); stages: $(join(stages, ", "))")
    t0 = time()
    # the flux matches are those of the core transport workflow: inputs once, then one set of results per neoclassical model
    first_stages = [s for s in stages if s in ("fetch", "prepare")]
    isempty(first_stages) || CoreTransport.validate(lists; stages=first_stages, kw..., runs, neoclassical=candidate)
    model_stages = [s for s in stages if s in ("run", "analyze")]
    for neo in (candidate, baseline)
        isempty(model_stages) || CoreTransport.validate(lists; stages=model_stages, kw..., runs, neoclassical=neo)
    end
    "analyze" in stages || return nothing
    out = compare_stage(slices, device, candidate, baseline, runs; reference, kw...)
    settings = Dict{String,Any}("candidate" => candidate, "baseline" => baseline, "fidelity" => runs[1][1], "model" => runs[1][2], "reference" => reference)
    foreach(((k, v),) -> settings[string(k)] = v, pairs(kw))
    packages = VVUQ.package_versions(["VVUQ", "FUSE", "IMAS", "IMASdd", "TurbulentTransport", "NeoclassicalTransport", "GACODE"])
    VVUQ.write_manifest(joinpath(abspath(get(kw, :workdir, "vvuq_work")), "manifests", "neoclassical_manifest_$(Dates.format(Dates.now(), "yyyymmdd_HHMMSS")).json");
        workflow=wf, lists, stages, settings, outputs=[joinpath(out, f) for f in ("metrics.json", "slice_metrics.csv")], packages,
        timings=Dict{String,Any}("wall_seconds" => round(time() - t0; digits=1), "n_slices" => length(slices)))
    return out
end

function parse_commandline(args)
    s = ArgParse.ArgParseSettings(; description="Neoclassical model validation: the ion temperature predicted with a candidate neoclassical model against a baseline, " *
                                                 "from lists of `device shot time_ms mode` lines (one device per run).")
    ArgParse.@add_arg_table! s begin
        "lists"
        help = "one or more lists, by name (mast_100) or as files"
        nargs = '+'
        "--workdir"
        help = "folder for data, results and analysis"
        default = "vvuq_work"
        "--stage"
        help = "comma-separated subset of fetch,prepare,run,analyze"
        default = "fetch,prepare,run,analyze"
        "--candidate"
        help = "neoclassical model under validation (an `ActorNeoclassical` model)"
        default = "yanccnn"
        "--baseline"
        help = "neoclassical model it is compared with"
        default = "hirshmansigmar"
        "--yanccnn_model"
        help = "Yancc-NN surrogate, name or path stem (default: that of the device)"
        "--fidelity"
        help = "turbulent transport model of the flux match (an `ActorTGLF` model: GKNN, TGLFNN)"
        default = "GKNN"
        "--model"
        help = "TGLF-NN model name (default: that of the device)"
        default = ""
        "--database"
        help = "existing folder with fuse_prepared_inputs/ (skips fetch and prepare)"
        default = ""
        "--algorithm"
        help = "solver of the flux matcher (an `ActorFluxMatcher` algorithm)"
        default = "simple"
        "--step_limit"
        help = "largest relative change of a normalized gradient per iteration of the `simple` solver"
        arg_type = Float64
        default = 0.25
        "--max_iterations"
        help = "iteration limit of the flux matcher"
        arg_type = Int
        default = 500
        "--n_workers"
        help = "worker processes of the run stage"
        arg_type = Int
        default = 8
        "--resume"
        help = "keep existing results, run only missing cases"
        action = :store_true
        "--reference"
        help = "per-slice metrics of a reference run, by name (mast_neoclassical_metrics) or as a file: its comparison is printed next to that of the run"
        default = ""
    end
    return ArgParse.parse_args(args, s)
end

function main(args)
    a = parse_commandline(args)
    return validate(a["lists"]; stages=String.(split(a["stage"], ","; keepempty=false)), candidate=a["candidate"], baseline=a["baseline"],
        fidelity=a["fidelity"], model=a["model"], reference=a["reference"], workdir=a["workdir"], database=a["database"],
        yanccnn_model=a["yanccnn_model"], algorithm=Symbol(a["algorithm"]), step_limit=a["step_limit"], max_iterations=a["max_iterations"],
        n_workers=a["n_workers"], resume=a["resume"])
end
