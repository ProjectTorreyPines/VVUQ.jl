"""
    validate(lists; stages=["fetch", "prepare", "run", "analyze"], kw...)

Run the validation workflow on one or more list files (see [`read_lists`](@ref)); the keywords are those of
[`Settings`](@ref). With `database` set, only the run and analyze stages are executed. Returns the slices.

    validate(joinpath.(lists_dir(), ["d3d_Lmode_100.txt", "d3d_Hmode_100.txt"]); workdir="work")
"""
function validate(lists; stages=collect(STAGES), kw...)
    cfg = Settings(; kw...)
    stages = String.(stages)
    for st in stages
        st in STAGES || error("unknown stage $st")
    end
    slices = read_lists(lists)
    isempty(cfg.database) || (stages = filter(st -> st in ("run", "analyze"), stages))
    println("$(length(slices)) slices on $(length(unique(s.shot for s in slices))) shots; stages: $(join(stages, ", ")); workdir: $(workdir(cfg))")
    "fetch" in stages && fetch_stage(slices, cfg)
    "prepare" in stages && prepare_stage(slices, cfg)
    "run" in stages && run_stage(cfg)
    "analyze" in stages && analyze_stage(slices, cfg)
    return slices
end

function parse_commandline(args)
    s = ArgParse.ArgParseSettings(; description="Flux-matching validation from lists of `device shot time_ms mode` lines.")
    ArgParse.@add_arg_table! s begin
        "lists"
        help = "one or more list files"
        nargs = '+'
        "--workdir"
        help = "folder for data, results and analysis"
        default = "vvuq_work"
        "--stage"
        help = "comma-separated subset of fetch,prepare,run,analyze"
        default = "fetch,prepare,run,analyze"
        "--shots"
        help = "comma-separated subset of shots (fetch and prepare only), e.g. to spread shots over jobs"
        default = ""
        "--database"
        help = "existing folder with fuse_prepared_inputs/ (skips fetch and prepare)"
        default = ""
        "--models"
        help = "comma-separated TGLF-NN model names"
        default = "sat3_em_d3d_azf-1_withnegD"
        "--fidelity"
        help = "comma-separated ActorTGLF models to run each TGLF-NN model with (TGLFNN, GKNN)"
        default = "TGLFNN,GKNN"
        "--neoclassical"
        help = "ActorNeoclassical model (hirshmansigmar, yanccnn, ...)"
        default = "hirshmansigmar"
        "--yanccnn_model"
        help = "Yancc-NN flux surrogate (name or path stem) used with --neoclassical yanccnn"
        default = "yanccnn_d3d_flux"
        "--rho_end"
        help = "flux matching on rho = 0.1:0.05:rho_end"
        arg_type = Float64
        default = 0.75
        "--n_workers"
        help = "local worker processes for the run stage"
        arg_type = Int
        default = 8
        "--resume"
        help = "run stage: keep existing results and only run the missing cases"
        action = :store_true
        "--EFIT_TREE"
        default = "EFIT02"
        "--PROFILES_TREE"
        default = "ZIPFIT01"
        "--CER_ANALYSIS_TYPE"
        help = "CER analyses tried in this order by prepare; fetch exports the first one"
        default = "CERAUTO,CERQUICK"
        "--n_fetch"
        help = "number of simultaneous exports in the fetch stage"
        arg_type = Int
        default = 4
        "--fetch_timeout"
        help = "seconds allowed for one export"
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
        "--reference"
        help = "csv of reference per-slice errors (shot,time_ms,mode,model,mre_Te,mre_Ti,mre_ne,re_Wth,...)"
        default = ""
    end
    return ArgParse.parse_args(args, s)
end

"""
    main(args=ARGS)

Command-line entry point, used by `scripts/run_fluxmatch_validation.jl`; `--help` lists the options.
"""
function main(args=ARGS)
    a = parse_commandline(args)
    csv(x) = String.(split(x, ","; keepempty=false))
    return validate(a["lists"]; stages=csv(a["stage"]), workdir=a["workdir"], database=a["database"], shots=parse.(Int, csv(a["shots"])),
        models=csv(a["models"]), fidelity=csv(a["fidelity"]), neoclassical=a["neoclassical"], yanccnn_model=a["yanccnn_model"],
        rho_end=a["rho_end"], n_workers=a["n_workers"], resume=a["resume"], EFIT_tree=a["EFIT_TREE"], PROFILES_tree=a["PROFILES_TREE"],
        CER_analysis_types=csv(a["CER_ANALYSIS_TYPE"]), n_fetch=a["n_fetch"], fetch_timeout=a["fetch_timeout"], max_dt=a["max_dt"],
        gate_tol=a["gate_tol"], gate_floor=a["gate_floor"], reference=a["reference"])
end
