"""
    Settings(; kw...)

Options of a whole-shot validation run.

  - `workdir`: folder for data, results and analysis
  - `modes`: `"stationary"` (a series of stationary solves on single time slices), `"time_dependent"` (one
    simulation of the discharge in time) and/or `"replay"` (the time-dependent simulation with the fitted profiles
    replayed in place of the transport and pedestal models, so that current diffusion and equilibrium give a current
    profile and an equilibrium consistent with the measured pressure; written as an IMAS file, see `replay`)
  - `fidelities`: core transport: an `ActorTGLF` model in a flux match (`"TGLFNN"`, `"GKNN"`) or `"FINN"`, the network
    that predicts the flux-matched gradients directly; `model`: the TGLF-NN name; `finn_model`: the FINN name
  - `pedestals`: `"none"` (measured profiles outside rho = 0.8; stationary solves only), `"dynamic"` (EPED-NN in
    H-mode, WPED in L-mode, switched at the measured times of the transitions) and/or `"fuse29"` (the pedestal predictor
    of the digital twin: density and temperatures at rho = 0.85 and the confinement mode from the actuators, no measured
    transition times). The time-dependent simulation always predicts the pedestal: it runs the listed options other
    than `"none"`, `"dynamic"` when there is none
  - `stride`, `paux_min`, `ip_min`: stationary slices are every `stride`-th equilibrium time of the listed range with
    at least `paux_min` [W] of deposited beam and EC power and `ip_min` [A] of plasma current
  - `slices_ms`: subset of the prepared slice times (empty = all)
  - `dt`: time step [s] of the time-dependent simulation; `t_start`, `t_end`: its window [s] (default: the whole shot)
  - `finn_relax`: relaxation of the gradients that FINN predicts towards the present ones in the time-dependent
    simulation (1.0 = none), against a step-to-step alternation of the profiles; ignored with a
    warning by a FUSE whose `ActorFINN` has no `relax` option. The stationary solves are not relaxed
  - `fresco_grid`: number of grid points in R and in Z of the equilibrium solver (FRESCO)
  - `ensemble`: runs with sampled inputs (0 = off); `seed`. For a time-dependent simulation they check the linear band.
    FINN and the fuse29 predictor do not run on dual numbers, so with them the ensemble is the only band, also for
    the stationary solves (which get an ensemble only in that case)
  - `algorithm`, `step_limit`: solver of the flux matcher, in the stationary solves and at every step of the
    time-dependent simulation, and the largest relative change of a normalized gradient per iteration (`:simple` only)
  - `max_iterations`: iteration limit of the flux matcher in the stationary solves (a time step takes up to 100)
  - `n_workers`: worker processes of the run stage
  - `EFIT_tree`, `PROFILES_tree`, `CER_analysis_type`: DIII-D data sources; `fetch_timeout`: seconds allowed for the export
  - `gate_tol`, `gate_floor`: convergence gate of the stationary solves, see `VVUQ.converged`
  - `uncertainties`: `name => sigma` table (default: the `[uncertainties]` section of `workflow.toml`)
  - `reference`: csv of reference phase metrics
"""
Base.@kwdef struct Settings
    workdir::String = "vvuq_work"
    modes::Vector{String} = ["stationary", "time_dependent"]
    fidelities::Vector{String} = ["TGLFNN", "GKNN"]
    model::String = "sat3_em_d3d_azf-1_withnegD"
    finn_model::String = "finn_sat3_d3d_withnegD"
    pedestals::Vector{String} = ["none"]
    stride::Int = 4
    paux_min::Float64 = 0.5e6
    ip_min::Float64 = 0.3e6
    slices_ms::Vector{Int} = Int[]
    dt::Float64 = 0.025
    finn_relax::Float64 = 0.7
    fresco_grid::Int = 65
    t_start::Union{Nothing,Float64} = nothing
    t_end::Union{Nothing,Float64} = nothing
    ensemble::Int = 0
    seed::Int = 1
    algorithm::String = "simple"
    step_limit::Float64 = 0.25
    max_iterations::Int = 500
    n_workers::Int = 16
    EFIT_tree::String = "EFIT02"
    PROFILES_tree::String = "ZIPFIT01"
    CER_analysis_type::String = "CERAUTO"
    fetch_timeout::Int = 3600
    gate_tol::Float64 = 0.3
    gate_floor::Float64 = 0.15
    uncertainties::Dict{String,Float64} = default_uncertainties()
    reference::String = ""
end

default_uncertainties() = Dict{String,Float64}(k => Float64(v) for (k, v) in get(VVUQ.load_workflow(WORKFLOW_DIR), "uncertainties", Dict()))

const STAGES = ("fetch", "prepare", "run", "analyze")
const MODES = ("stationary", "time_dependent", "replay")
const PEDESTALS = ("none", "dynamic", "fuse29")

# whether a combination runs on dual numbers (the linear band); the two networks below convert their inputs to floats
linear_band(fidelity, pedestal) = fidelity != "FINN" && pedestal != "fuse29"
# FINN is not trained on the current ramp: it is run and judged from the start of the current flat-top only
after_ramp_only(fidelity) = fidelity == "FINN"
# pedestal options of the time-dependent simulation
function time_dependent_pedestals(cfg)
    p = [x for x in cfg.pedestals if x != "none"]
    return isempty(p) ? ["dynamic"] : p
end

function check(cfg::Settings)
    all(in(MODES), cfg.modes) || error("modes are $(join(MODES, ", "))")
    all(in(PEDESTALS), cfg.pedestals) || error("pedestals are $(join(PEDESTALS, ", "))")
    0.0 < cfg.finn_relax <= 1.0 || error("finn_relax is in (0, 1]")
    cfg.fresco_grid >= 17 || error("fresco_grid is at least 17")
    return cfg
end

workdir(cfg::Settings) = abspath(cfg.workdir)
rawdir(cfg::Settings) = joinpath(workdir(cfg), "h5")
h5name(cfg::Settings, shot) = "D3D_$(shot)_$(cfg.EFIT_tree)_$(cfg.PROFILES_tree)_$(cfg.CER_analysis_type).h5"
database(cfg::Settings, shot) = joinpath(workdir(cfg), "db", string(shot))
prepared_dir(cfg::Settings, shot) = joinpath(database(cfg, shot), "fuse_prepared_inputs")
lh_file(cfg::Settings, shot) = joinpath(database(cfg, shot), "LH_analysis.json")
discharge_file(cfg::Settings, shot) = joinpath(database(cfg, shot), "discharge.json")
stationary_dir(cfg::Settings, shot, pedestal, fidelity) = joinpath(workdir(cfg), "results", string(shot), "stationary_$(pedestal)_$(lowercase(fidelity))")
actuators_file(cfg::Settings, shot) = joinpath(database(cfg, shot), "actuators.json")
gas_file(cfg::Settings, shot) = joinpath(rawdir(cfg), "D3D_$(shot)_gas_valves.json")
function time_dependent_dir(cfg::Settings, shot, pedestal, fidelity)
    window = cfg.t_start === nothing && cfg.t_end === nothing ? "" :
             @sprintf("_%s_%s", cfg.t_start === nothing ? "start" : string(round(Int, 1e3 * cfg.t_start)), cfg.t_end === nothing ? "end" : string(round(Int, 1e3 * cfg.t_end)))
    return joinpath(workdir(cfg), "results", string(shot), "time_dependent_$(pedestal)_$(lowercase(fidelity))$(window)")
end
function replay_dir(cfg::Settings, shot)
    window = cfg.t_start === nothing && cfg.t_end === nothing ? "" :
             @sprintf("_%s_%s", cfg.t_start === nothing ? "start" : string(round(Int, 1e3 * cfg.t_start)), cfg.t_end === nothing ? "end" : string(round(Int, 1e3 * cfg.t_end)))
    return joinpath(workdir(cfg), "results", string(shot), "replay$(window)")
end
analysis_dir(cfg::Settings, shot) = joinpath(workdir(cfg), "analysis", string(shot))
inputs_of(cfg::Settings) = VVUQ.uncertain_inputs(cfg.uncertainties)
set_status(cfg::Settings, stage, id, text) = VVUQ.set_status(workdir(cfg), stage, id, text)

# range [s] of the stationary slices of a listed discharge
function slice_range(s::Slice)
    t0 = parse(Float64, VVUQ.extra_value(s, "t_start_ms", string(s.time_ms))) / 1e3
    t1 = parse(Float64, VVUQ.extra_value(s, "t_end_ms", "1e9")) / 1e3
    return t0, t1
end

# prepared slice times [ms] of a shot, restricted to `cfg.slices_ms` when that is given
function prepared_slices(cfg::Settings, shot)
    dir = prepared_dir(cfg, shot)
    isdir(dir) || error("$dir not found: run the prepare stage")
    all_ms = sort([parse(Int, m.captures[1]) for m in (match(Regex("^ods_$(shot)_(\\d+)\\.json\$"), f) for f in readdir(dir)) if m !== nothing])
    return isempty(cfg.slices_ms) ? all_ms : [t for t in all_ms if t in cfg.slices_ms]
end
