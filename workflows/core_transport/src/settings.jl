# Per-device defaults. A run handles one device; every value can be overridden through `Settings` / the command line.
const DEVICE_DEFAULTS = Dict(
    "D3D" => (
        runs=[("TGLFNN", "sat3_em_d3d_azf-1_withnegD"), ("GKNN", "sat3_em_d3d_azf-1_withnegD")],
        neoclassical="hirshmansigmar", yanccnn_model="yanccnn_d3d_flux",
        rho_start=0.1, evolve_rotation=:flux_match, evolve_densities=:flux_match, lump_ions=true,
        gate_rho_min=0.0, wth_fit_over_efit=nothing),
    "MAST" => (
        runs=[("GKNN", "sat3_em_d3d+mastu+nstx_azf-1"), ("TGLFNN", "sat3_em_d3d+mastu+nstx_azf-1"), ("TGLFNN", "sat3_em_mastu_azf-1")],
        neoclassical="yanccnn", yanccnn_model="yanccnn_mastu+nstx_flux",
        rho_start=0.2, evolve_rotation=:fixed, evolve_densities=:fixed, lump_ions=nothing,
        gate_rho_min=0.3, wth_fit_over_efit=(0.45, 1.1)))

"""
    Settings(device; kw...)

Options of a validation run for one device (`"D3D"` or `"MAST"`). Values not given take the device default.

  - `workdir`: folder for data, results and analysis
  - `database`: existing folder with `fuse_prepared_inputs/` (then fetch and prepare are skipped)
  - `shots`: subset of shots for fetch and prepare (empty = all), e.g. to spread shots over jobs
  - `runs`: `(fidelity, model)` pairs; fidelity is the `ActorTGLF` model (`"TGLFNN"`, `"GKNN"`), model the TGLF-NN name
  - `neoclassical`, `yanccnn_model`: `ActorNeoclassical` model and its surrogate (name or path stem)
  - `rho_start`, `rho_end`: flux matching on rho = rho_start:0.05:rho_end
  - `evolve_rotation`, `evolve_densities`: `:flux_match` or `:fixed`
  - `algorithm`, `step_limit`: solver of the flux matcher (an `ActorFluxMatcher` algorithm) and the largest relative
    change of a normalized gradient per iteration of the `simple` solver
  - `max_iterations`: iteration limit of the flux matcher
  - `n_workers`: worker processes of the prepare (DIII-D), run and uq stages; `n_prepare`: upper limit for prepare, where
    more than about 30 processes starting together slow each other down; `resume`: keep existing results, run only missing cases
  - `EFIT_tree`, `PROFILES_tree`, `CER_analysis_types`: DIII-D data sources; prepare tries the CER analyses in order
  - `zeff`: assumed flat effective charge (MAST)
  - `n_fetch`, `fetch_timeout`: simultaneous fetches and seconds allowed for one
  - `max_dt`: largest accepted distance [s] between a listed time and the nearest equilibrium time
  - `gate_tol`, `gate_floor`, `gate_rho_min`: convergence gate, see `VVUQ.converged`
  - `wth_fit_over_efit`: accepted range of fitted thermal energy over EFIT stored energy, or `nothing`
  - `reference`: csv of reference per-slice errors
  - `uncertainties`: `name => sigma` table of the uq stage (default: the `[uncertainties]` section of `workflow.toml`)
  - `ensemble`: members per slice of the optional sampling check of the uq stage (0 = off)
"""
Base.@kwdef struct Settings
    device::String
    workdir::String = "vvuq_work"
    database::String = ""
    shots::Vector{Int} = Int[]
    runs::Vector{Tuple{String,String}}
    neoclassical::String
    yanccnn_model::String
    rho_start::Float64
    rho_end::Float64 = 0.75
    evolve_rotation::Symbol
    evolve_densities::Symbol
    lump_ions::Union{Nothing,Bool}
    algorithm::Symbol = :simple
    step_limit::Float64 = 0.25
    max_iterations::Int = 500
    n_workers::Int = 8
    n_prepare::Int = 30
    resume::Bool = false
    EFIT_tree::String = "EFIT02"
    PROFILES_tree::String = "ZIPFIT01"
    CER_analysis_types::Vector{String} = ["CERAUTO", "CERQUICK"]
    zeff::Float64 = 1.5
    n_fetch::Int = 4
    fetch_timeout::Int = 1800
    max_dt::Float64 = 0.05
    gate_tol::Float64 = 0.3
    gate_floor::Float64 = 0.15
    gate_rho_min::Float64
    wth_fit_over_efit::Union{Nothing,Tuple{Float64,Float64}}
    reference::String = ""
    uncertainties::Dict{String,Float64} = default_uncertainties()
    ensemble::Int = 0
end

function Settings(device::AbstractString; kw...)
    device = uppercase(device)
    haskey(DEVICE_DEFAULTS, device) || error("no defaults for device $device; known: $(join(sort(collect(keys(DEVICE_DEFAULTS))), ", "))")
    given = Dict{Symbol,Any}(k => v for (k, v) in kw if v !== nothing)
    return Settings(; device, merge(Dict{Symbol,Any}(pairs(DEVICE_DEFAULTS[device])), given)...)
end

default_uncertainties() = Dict{String,Float64}(k => Float64(v) for (k, v) in get(VVUQ.load_workflow(WORKFLOW_DIR), "uncertainties", Dict()))

const STAGES = ("fetch", "prepare", "run", "uq", "analyze")

workdir(cfg::Settings) = abspath(cfg.workdir)
database(cfg::Settings) = isempty(cfg.database) ? joinpath(workdir(cfg), "db") : abspath(cfg.database)
prepared_dir(cfg::Settings) = joinpath(database(cfg), "fuse_prepared_inputs")
prepared_meta_dir(cfg::Settings) = joinpath(database(cfg), "prepared_meta")
rawdir(cfg::Settings) = joinpath(workdir(cfg), cfg.device == "D3D" ? "h5" : "raw")
h5name(cfg::Settings, shot, cer) = "D3D_$(shot)_$(cfg.EFIT_tree)_$(cfg.PROFILES_tree)_$(cer).h5"
mast_rawname(s::Slice) = @sprintf("mast_raw_%d_%04d.json", s.shot, s.time_ms)
run_tag(cfg::Settings) = "$(cfg.neoclassical)_rho$(replace(@sprintf("%.2f", cfg.rho_end), "." => "p"))"
results_dir(cfg::Settings, fidelity) = joinpath(workdir(cfg), "results", "$(fidelity)_$(run_tag(cfg))")
uq_dir(cfg::Settings, fidelity) = joinpath(workdir(cfg), "uq", "$(fidelity)_$(run_tag(cfg))")
rho_transport(cfg::Settings) = cfg.rho_start:0.05:cfg.rho_end
fidelities(cfg::Settings) = unique(first.(cfg.runs))
models_of(cfg::Settings, fidelity) = [m for (f, m) in cfg.runs if f == fidelity]

selected_shots(slices, cfg::Settings) = sort(unique(s.shot for s in slices if isempty(cfg.shots) || s.shot in cfg.shots))
set_status(cfg::Settings, stage, id, text) = VVUQ.set_status(workdir(cfg), stage, id, text)
