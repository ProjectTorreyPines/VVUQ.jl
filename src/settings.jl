"""
    Settings(; kw...)

Options of a validation run.

  - `workdir`: folder for data, results and analysis
  - `database`: existing folder with `fuse_prepared_inputs/` (then fetch and prepare are skipped)
  - `shots`: subset of shots for fetch and prepare (empty = all), e.g. to spread shots over jobs
  - `models`: TGLF-NN model names
  - `fidelity`: `ActorTGLF` models each TGLF-NN model is run with (`"TGLFNN"`, `"GKNN"`)
  - `neoclassical`, `yanccnn_model`: `ActorNeoclassical` model and its surrogate
  - `rho_end`: flux matching on rho = 0.1:0.05:rho_end
  - `n_workers`: local worker processes of the run stage; `resume`: keep existing results, run only missing cases
  - `EFIT_tree`, `PROFILES_tree`, `CER_analysis_types`: data sources; prepare tries the CER analyses in order, fetch exports the first
  - `n_fetch`, `fetch_timeout`: simultaneous exports and seconds allowed for one
  - `max_dt`: largest accepted distance [s] between a listed time and the nearest equilibrium time
  - `gate_tol`, `gate_floor`: convergence gate, see [`converged`](@ref)
  - `reference`: csv of reference per-slice errors (`shot,time_ms,mode,model,mre_Te,mre_Ti,mre_ne,re_Wth,...`)
"""
Base.@kwdef struct Settings
    workdir::String = "vvuq_work"
    database::String = ""
    shots::Vector{Int} = Int[]
    models::Vector{String} = ["sat3_em_d3d_azf-1_withnegD"]
    fidelity::Vector{String} = ["TGLFNN", "GKNN"]
    neoclassical::String = "hirshmansigmar"
    yanccnn_model::String = "yanccnn_d3d_flux"
    rho_end::Float64 = 0.75
    n_workers::Int = 8
    resume::Bool = false
    EFIT_tree::String = "EFIT02"
    PROFILES_tree::String = "ZIPFIT01"
    CER_analysis_types::Vector{String} = ["CERAUTO", "CERQUICK"]
    n_fetch::Int = 4
    fetch_timeout::Int = 1800
    max_dt::Float64 = 0.05
    gate_tol::Float64 = 0.3
    gate_floor::Float64 = 0.15
    reference::String = ""
end

const STAGES = ("fetch", "prepare", "run", "analyze")

workdir(cfg::Settings) = abspath(cfg.workdir)
database(cfg::Settings) = isempty(cfg.database) ? joinpath(workdir(cfg), "db") : abspath(cfg.database)
prepared_dir(cfg::Settings) = joinpath(database(cfg), "fuse_prepared_inputs")
h5dir(cfg::Settings) = joinpath(workdir(cfg), "h5")
h5name(cfg::Settings, shot, cer) = "D3D_$(shot)_$(cfg.EFIT_tree)_$(cfg.PROFILES_tree)_$(cer).h5"
run_tag(cfg::Settings) = "$(cfg.neoclassical)_rho$(replace(@sprintf("%.2f", cfg.rho_end), "." => "p"))"
results_dir(cfg::Settings, fidelity) = joinpath(workdir(cfg), "results", "$(fidelity)_$(run_tag(cfg))")

selected_shots(slices, cfg::Settings) = sort(unique(s.shot for s in slices if isempty(cfg.shots) || s.shot in cfg.shots))

status_file(cfg::Settings, stage, shot) = joinpath(workdir(cfg), "status", "$(stage)_$(shot).txt")
function set_status(cfg::Settings, stage, shot, text)
    mkpath(dirname(status_file(cfg, stage, shot)))
    write(status_file(cfg, stage, shot), text * "\n")
    println("[$stage] $shot: $text")
    return text
end
oneline(e) = first(replace(sprint(showerror, e), '\n' => ' '), 300)

# fetch and prepare read DIII-D data only; other devices enter through `database`
function d3d_only(slices, cfg::Settings, stage)
    other = sort(unique(s.device for s in slices if uppercase(s.device) != "D3D"))
    isempty(other) || error("the $stage stage supports D3D only, the lists also hold $(join(other, ", ")): pass prepared inputs with `database`")
    return nothing
end
