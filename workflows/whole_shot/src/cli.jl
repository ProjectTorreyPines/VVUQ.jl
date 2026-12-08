"""
    validate(lists; stages=STAGES, kw...)

Run the workflow on one or more list files; the keywords are those of [`Settings`](@ref). Returns the settings.
"""
function validate(lists; stages=collect(STAGES), kw...)
    wf = VVUQ.load_workflow(WORKFLOW_DIR)
    # names or files; what workflow.toml declares is found (local copy or FDP origin) and checked there
    lists = [VVUQ.resolve_declared(wf, "lists", l) for l in (lists isa AbstractString ? [lists] : collect(lists))]
    haskey(kw, :reference) && !isempty(kw[:reference]) && (kw = merge(values(kw), (; reference=VVUQ.resolve_declared(wf, "reference", kw[:reference]))))
    slices = VVUQ.read_lists(lists)
    cfg = check(Settings(; (k => v for (k, v) in pairs(kw) if v !== nothing)...))
    stages = VVUQ.select_stages(stages, STAGES)
    println("shots: $(join((s.shot for s in slices), ", ")); modes: $(join(cfg.modes, ", ")); stages: $(join(stages, ", ")); workdir: $(workdir(cfg))")
    timings = Dict{String,Any}()
    function timed(stage, f)
        stage in stages || return nothing
        t0 = time()
        result = f()
        timings[stage] = Dict("wall_seconds" => round(time() - t0; digits=1))
        @printf("[%s] stage finished in %.0f s\n", stage, time() - t0)
        return result
    end
    timed("fetch", () -> fetch_stage(slices, cfg))
    timed("prepare", () -> prepare_stage(slices, cfg))
    timed("run", () -> run_stage(slices, cfg))
    out = timed("analyze", () -> analyze_stage(slices, cfg))
    haskey(timings, "run") && (timings["run"]["parallel_tasks"] = cfg.n_workers)
    settings = Dict{String,Any}(string(f) => getfield(cfg, f) for f in fieldnames(Settings))
    outputs = out === nothing ? String[] : [joinpath(out, f) for f in ("metrics.json", "phase_metrics.csv")]
    packages = VVUQ.package_versions(["VVUQ", "FUSE", "IMAS", "IMASdd", "TurbulentTransport", "NeoclassicalTransport", "FRESCO", "QED", "EPEDNN", "ForwardDiff"])
    file = joinpath(workdir(cfg), "manifests", "run_manifest_$(Dates.format(Dates.now(), "yyyymmdd_HHMMSS")).json")
    VVUQ.write_manifest(file; workflow=wf, lists, stages, settings, outputs, packages, timings)
    return cfg
end

function parse_commandline(args)
    s = ArgParse.ArgParseSettings(; description="Whole-shot validation from lists of `device shot time_ms mode t_start_ms=... t_end_ms=...` lines.")
    ArgParse.@add_arg_table! s begin
        "lists"
        help = "list name(s) declared in workflow.toml, or list file(s); one discharge per line"
        nargs = '+'
        "--workdir"
        help = "folder for data, results and analysis"
        default = "vvuq_work"
        "--stage"
        help = "comma-separated stages: fetch,prepare,run,analyze"
        default = "fetch,prepare,run,analyze"
        "--mode"
        help = "comma-separated simulations: stationary, time_dependent, replay (fitted profiles replayed with current diffusion and equilibrium evolved; writes an IMAS file)"
        default = "stationary,time_dependent"
        "--fidelity"
        help = "comma-separated core transport models: TGLFNN, GKNN (flux match) and/or FINN (direct prediction)"
        default = "TGLFNN,GKNN"
        "--model"
        help = "TGLF-NN model name"
        default = "sat3_em_d3d_azf-1_withnegD"
        "--pedestal"
        help = "comma-separated: none (measured pedestal; stationary only), dynamic (EPED-NN / WPED with the measured L-H times), fuse29 (pedestal and L-H transition from the fuse29 predictor)"
        default = "none"
        "--slices"
        help = "comma-separated subset of the prepared slice times in ms (stationary)"
        default = ""
        "--t_start"
        help = "start [s] of the time-dependent simulation (default: start of the shot)"
        arg_type = Float64
        "--t_end"
        help = "end [s] of the time-dependent simulation (default: last equilibrium time)"
        arg_type = Float64
        "--ensemble"
        help = "runs with sampled inputs: a check of the linear band (time-dependent), and the band itself for FINN and fuse29"
        arg_type = Int
        default = 0
        "--algorithm"
        help = "solver of the flux matcher, in the stationary solves and in the time-dependent simulation (an `ActorFluxMatcher` algorithm)"
        default = "simple"
        "--step_limit"
        help = "largest relative change of a normalized gradient per iteration of the `simple` solver"
        arg_type = Float64
        default = 0.25
        "--max_iterations"
        help = "iteration limit of the flux matcher in the stationary solves"
        arg_type = Int
        default = 500
        "--finn_relax"
        help = "time-dependent simulation with FINN: relaxation of the predicted gradients towards the present ones (1.0 = none)"
        arg_type = Float64
        default = 0.7
        "--fresco_grid"
        help = "grid points in R and in Z of the equilibrium solver (FRESCO)"
        arg_type = Int
        default = 65
        "--n_workers"
        help = "worker processes of the run stage"
        arg_type = Int
        default = 16
        "--EFIT_TREE"
        default = "EFIT02"
        "--PROFILES_TREE"
        default = "ZIPFIT01"
        "--CER_ANALYSIS_TYPE"
        default = "CERAUTO"
        "--reference"
        help = "csv of reference phase metrics (file, or a name declared in workflow.toml), printed next to the results"
        default = ""
    end
    return ArgParse.parse_args(args, s)
end

"""
    main(args=ARGS)

Command-line entry point, used by `run.jl`; `--help` lists the options.
"""
function main(args=ARGS)
    a = parse_commandline(args)
    csv(x) = String.(split(x, ","; keepempty=false))
    return validate(a["lists"]; stages=csv(a["stage"]), workdir=a["workdir"], modes=csv(a["mode"]), fidelities=csv(a["fidelity"]), model=a["model"],
        pedestals=csv(a["pedestal"]), slices_ms=parse.(Int, csv(a["slices"])), t_start=a["t_start"], t_end=a["t_end"], ensemble=a["ensemble"],
        algorithm=a["algorithm"], step_limit=a["step_limit"], max_iterations=a["max_iterations"], finn_relax=a["finn_relax"], fresco_grid=a["fresco_grid"], n_workers=a["n_workers"], EFIT_tree=a["EFIT_TREE"], PROFILES_tree=a["PROFILES_TREE"],
        CER_analysis_type=a["CER_ANALYSIS_TYPE"], reference=a["reference"])
end
