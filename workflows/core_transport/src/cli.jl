"""
    validate(lists; stages=["fetch", "prepare", "run", "analyze"], kw...)

Run the workflow on one or more list files of one device; the keywords are those of [`Settings`](@ref). The `uq` stage
runs only when it is named. With `database` set, fetch and prepare are skipped. Returns the settings.
"""
function validate(lists; stages=["fetch", "prepare", "run", "analyze"], kw...)
    wf = VVUQ.load_workflow(WORKFLOW_DIR)
    # names or files; lists declared in workflow.toml are found (repository copy or FDP origin) and checked there
    lists = [VVUQ.resolve_declared(wf, "lists", l) for l in (lists isa AbstractString ? [lists] : collect(lists))]
    haskey(kw, :reference) && !isempty(kw[:reference]) && (kw = merge(values(kw), (; reference=VVUQ.resolve_declared(wf, "reference", kw[:reference]))))
    slices = VVUQ.read_lists(lists)
    cfg = Settings(VVUQ.single_device(slices); kw...)
    stages = VVUQ.select_stages(stages, STAGES)
    isempty(cfg.database) || (stages = filter(st -> st in ("run", "uq", "analyze"), stages))
    println("$(cfg.device): $(length(slices)) slices on $(length(unique(s.shot for s in slices))) shots; stages: $(join(stages, ", ")); workdir: $(workdir(cfg))")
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
    timed("uq", () -> uq_stage(slices, cfg))
    out = timed("analyze", () -> analyze_stage(slices, cfg))
    for (stage, n) in (("fetch", cfg.n_fetch), ("prepare", cfg.device == "D3D" ? min(cfg.n_workers, cfg.n_prepare) : 1), ("run", cfg.n_workers), ("uq", cfg.n_workers))
        haskey(timings, stage) && (timings[stage]["parallel_tasks"] = n)
    end
    timings["n_slices"] = length(slices)
    timings["n_shots"] = length(unique(s.shot for s in slices))
    write_run_manifest(lists, stages, cfg, out, timings)
    return cfg
end

# record of the run for the provenance tools (provenance/record_cmf.py)
function write_run_manifest(lists, stages, cfg::Settings, analysis, timings)
    settings = Dict{String,Any}(string(f) => getfield(cfg, f) for f in fieldnames(Settings))
    settings["runs"] = ["$f:$m" for (f, m) in cfg.runs]
    outputs = analysis === nothing ? String[] : [joinpath(analysis, f) for f in ("metrics.json", "slice_errors.csv", "uq_summary.json", "uq_slices.csv")]
    packages = VVUQ.package_versions(["VVUQ", "FUSE", "IMAS", "IMASdd", "TurbulentTransport", "NeoclassicalTransport", "GACODE", "ForwardDiff"])
    file = joinpath(workdir(cfg), "manifests", "run_manifest_$(Dates.format(Dates.now(), "yyyymmdd_HHMMSS")).json")
    return VVUQ.write_manifest(file; workflow=VVUQ.load_workflow(WORKFLOW_DIR), lists, stages, settings, outputs, packages, timings)
end

function parse_commandline(args)
    s = ArgParse.ArgParseSettings(; description="Core transport validation from lists of `device shot time_ms mode` lines (one device per run). " *
                                                 "Options without a stated default take the default of the device.")
    ArgParse.@add_arg_table! s begin
        "lists"
        help = "one or more list files"
        nargs = '+'
        "--workdir"
        help = "folder for data, results and analysis"
        default = "vvuq_work"
        "--stage"
        help = "comma-separated subset of fetch,prepare,run,uq,analyze"
        default = "fetch,prepare,run,analyze"
        "--shots"
        help = "comma-separated subset of shots (fetch and prepare only), e.g. to spread shots over jobs"
        default = ""
        "--database"
        help = "existing folder with fuse_prepared_inputs/ (skips fetch and prepare)"
        default = ""
        "--runs"
        help = "comma-separated fidelity:model pairs, e.g. TGLFNN:modelA,GKNN:modelA"
        "--models"
        help = "comma-separated TGLF-NN model names, each run with every --fidelity (alternative to --runs)"
        "--fidelity"
        help = "comma-separated ActorTGLF models (TGLFNN, GKNN), used with --models"
        default = "TGLFNN,GKNN"
        "--neoclassical"
        help = "ActorNeoclassical model (hirshmansigmar, yanccnn, ...)"
        "--yanccnn_model"
        help = "Yancc-NN flux surrogate (name or path stem) used with --neoclassical yanccnn"
        "--rho_start"
        help = "first radius of the flux-matching grid rho_start:0.05:rho_end"
        arg_type = Float64
        "--rho_end"
        help = "last radius of the flux-matching grid"
        arg_type = Float64
        default = 0.75
        "--evolve_rotation"
        help = "flux_match or fixed"
        "--evolve_densities"
        help = "flux_match or fixed"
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
        help = "worker processes of the prepare (DIII-D), run and uq stages"
        arg_type = Int
        default = 8
        "--n_prepare"
        help = "upper limit of worker processes in the prepare stage"
        arg_type = Int
        default = 30
        "--resume"
        help = "run and uq stages: keep existing results and only run the missing cases"
        action = :store_true
        "--EFIT_TREE"
        default = "EFIT02"
        "--PROFILES_TREE"
        default = "ZIPFIT01"
        "--CER_ANALYSIS_TYPE"
        help = "CER analyses tried in this order by prepare; fetch exports the first one"
        default = "CERAUTO,CERQUICK"
        "--zeff"
        help = "assumed flat effective charge (MAST)"
        arg_type = Float64
        default = 1.5
        "--n_fetch"
        help = "number of simultaneous fetches"
        arg_type = Int
        default = 4
        "--fetch_timeout"
        help = "seconds allowed for one fetch"
        arg_type = Int
        default = 1800
        "--max_dt"
        help = "largest accepted distance [s] between a listed time and the nearest equilibrium time"
        arg_type = Float64
        default = 0.05
        "--gate_tol"
        help = "convergence gate: relative flux mismatch allowed at each radius"
        arg_type = Float64
        default = 0.3
        "--gate_floor"
        help = "convergence gate: absolute mismatch allowed, as a fraction of the peak target flux"
        arg_type = Float64
        default = 0.15
        "--gate_rho_min"
        help = "convergence gate: innermost radius that is scored"
        arg_type = Float64
        "--reference"
        help = "csv of reference per-slice errors (shot,time_ms,mode,model,mre_Te,mre_Ti,mre_ne,re_Wth,...)"
        default = ""
        "--uncertainties"
        help = "input uncertainties of the uq stage as name=sigma pairs, e.g. Te=0.125,Ti=0.2 (default: workflow.toml)"
        "--ensemble"
        help = "uq stage: sampled Float64 runs per slice, as a check of the linear band (0 = off)"
        arg_type = Int
        default = 0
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
    sym(x) = x === nothing ? nothing : Symbol(x)
    runs = if a["runs"] !== nothing
        [Tuple(String.(split(r, ":"; limit=2))) for r in csv(a["runs"])]
    elseif a["models"] !== nothing
        [(f, m) for f in csv(a["fidelity"]) for m in csv(a["models"])]
    else
        nothing
    end
    uncertainties = a["uncertainties"] === nothing ? nothing : Dict{String,Float64}(String(first(split(p, "="))) => parse(Float64, last(split(p, "="))) for p in csv(a["uncertainties"]))
    return validate(a["lists"]; stages=csv(a["stage"]), workdir=a["workdir"], database=a["database"], shots=parse.(Int, csv(a["shots"])), runs,
        neoclassical=a["neoclassical"], yanccnn_model=a["yanccnn_model"], rho_start=a["rho_start"], rho_end=a["rho_end"],
        evolve_rotation=sym(a["evolve_rotation"]), evolve_densities=sym(a["evolve_densities"]), algorithm=sym(a["algorithm"]), step_limit=a["step_limit"], max_iterations=a["max_iterations"], n_workers=a["n_workers"], n_prepare=a["n_prepare"], resume=a["resume"],
        EFIT_tree=a["EFIT_TREE"], PROFILES_tree=a["PROFILES_TREE"], CER_analysis_types=csv(a["CER_ANALYSIS_TYPE"]), zeff=a["zeff"],
        n_fetch=a["n_fetch"], fetch_timeout=a["fetch_timeout"], max_dt=a["max_dt"], gate_tol=a["gate_tol"], gate_floor=a["gate_floor"],
        gate_rho_min=a["gate_rho_min"], reference=a["reference"], uncertainties, ensemble=a["ensemble"])
end
