# The two simulations of a discharge. Each runs once on Float64 and once on a `dd` of dual numbers seeded with the
# uncertain inputs (`VVUQ.seeded_dd`), which returns every result together with its derivative with respect to the
# logarithm of each input.

values_of(v) = Float64[ForwardDiff.value(x) for x in v]

# non-finite numbers become `null` in the output files
jsonable(x::AbstractFloat) = isfinite(x) ? x : nothing
jsonable(x::AbstractDict) = Dict(string(k) => jsonable(v) for (k, v) in x)
jsonable(x::Union{AbstractArray,Tuple}) = [jsonable(v) for v in x]
jsonable(x::Symbol) = string(x)
jsonable(x) = x
partials_of(v, k) = Float64[ForwardDiff.partials(x, k) for x in v]

const OUT_RHO = [0.0, 0.2, 0.4, 0.6, 0.7]

# scalar outputs of a slice: W_th [MJ], then Te, Ti [keV], ne [1e19 m^-3] and rotation [krad/s] at OUT_RHO
function outputs(dd::IMAS.DD)
    cp1d = dd.core_profiles.profiles_1d[]
    rho = ForwardDiff.value.(cp1d.grid.rho_tor_norm)
    names = ["W_th [MJ]"]
    vals = eltype(dd)[1.5 * IMAS.trapz(cp1d.grid.volume, cp1d.pressure_thermal) / 1e6]
    for (label, prof, scale) in (("Te [keV]", cp1d.electrons.temperature, 1e-3), ("Ti [keV]", cp1d.t_i_average, 1e-3),
        ("ne [1e19]", cp1d.electrons.density_thermal, 1e-19), ("rot [krad/s]", cp1d.rotation_frequency_tor_sonic, 1e-3))
        for r in OUT_RHO
            push!(names, "$label @ $r")
            push!(vals, prof[argmin(abs.(rho .- r))] * scale)
        end
    end
    return names, vals
end

function slice_profiles(dd)
    cp1d = dd.core_profiles.profiles_1d[]
    return Dict("Te" => cp1d.electrons.temperature, "Ti" => cp1d.t_i_average, "ne" => cp1d.electrons.density_thermal,
        "rot" => cp1d.rotation_frequency_tor_sonic, "pressure_thermal" => cp1d.pressure_thermal)
end

# ---------------------------------------------------------------------------------------------------------------------
# options shared by the two simulations
# ---------------------------------------------------------------------------------------------------------------------

# core transport: a flux match with an ActorTGLF model, or FINN, which predicts the flux-matched gradients of Te, Ti and
# the electron density in one pass (rotation is not predicted: `rotation` says where it comes from)
finn_has_relax(act) = :relax in fieldnames(typeof(act.ActorFINN))

function core_transport!(act, cfg::Settings, fidelity::AbstractString, rho_transport; rotation::Symbol)
    if fidelity == "FINN"
        act.ActorCoreTransport.model = :FINN
        act.ActorFINN.finn_model = cfg.finn_model
        act.ActorFINN.rho_transport = rho_transport
        act.ActorFINN.evolve_rotation = rotation
        act.ActorFINN.warn_nn_train_bounds = false
        finn_has_relax(act) && (act.ActorFINN.relax = 1.0)      # relaxed only in the time-dependent simulation
        act.ActorFluxMatcher.rho_transport = rho_transport      # the pedestal actor takes its matching radius from here
    else
        act.ActorTGLF.model = Symbol(fidelity)
        act.ActorTGLF.tglfnn_model = cfg.model
    end
    return act
end

# fuse29 pedestal predictor, as the digital twin runs it: electron density, Te and Ti at rho = 0.85 and the confinement
# mode from the actuators (heating, beam torque, coil currents, field), read from the data of the discharge; its
# recurrent state is built up from the start of the discharge. No measured transition times.
function fuse29_pedestal!(act)
    act.ActorPedestal.ne_from = :nn_predictor
    act.ActorPedestal.nn_model = :fuse29
    act.ActorPedestal.nn_ped_quantities = :all
    act.ActorPedestal.fpe_source = :dd
    act.ActorPedestal.nn_warmup_time = 0.0
    act.ActorPedestal.density_match = :ne_ped
    act.ActorPedestal.T_ratio_pedestal = 1.0
    act.ActorPedestal.mode_transitions = missing
    act.ActorEPED.ped_factor = 1.0
    act.ActorWPED.ped_to_core_fraction = missing
    return act
end

# confinement mode against time as the pedestal actor recorded it: [(time, "L_mode" | "H_mode")] at its changes
function simulated_modes(dd, t_start)
    out = Tuple{Float64,String}[]
    try
        h = dd.summary.global_quantities.h_mode.value
        for (t, v) in zip(dd.summary.time, h)
            t < t_start - 1e-9 && continue
            mode = v > 0.5 ? "H_mode" : "L_mode"
            (isempty(out) || out[end][2] != mode) && push!(out, (t, mode))
        end
    catch
    end
    return out
end

# ---------------------------------------------------------------------------------------------------------------------
# stationary slices
# ---------------------------------------------------------------------------------------------------------------------

# Actor settings of a stationary solve: flux match of Te, Ti, density and rotation on rho = 0.1:0.025:0.8 (FINN: Te, Ti
# and density, measured rotation; to rho = 0.85 with a predicted pedestal), free-boundary equilibrium, sources frozen at
# those of the slice, sawtooth flattening
function stationary_act(cfg::Settings, fidelity::AbstractString, pedestal::AbstractString, lh::AbstractDict)
    _, act = FUSE.study_parameters(:TGLFdb)
    act.ActorFluxMatcher.evolve_rotation = :flux_match
    act.ActorFluxMatcher.rho_transport = 0.1:0.025:0.80
    act.ActorFluxMatcher.max_iterations = cfg.max_iterations
    act.ActorFluxMatcher.algorithm = Symbol(cfg.algorithm)
    cfg.algorithm == "simple" && (act.ActorFluxMatcher.step_limit = cfg.step_limit)
    act.ActorFluxMatcher.step_size = 1.0
    act.ActorFluxMatcher.z_max = (core=20.0, edge=100.0, rho_transition=0.80)
    core_transport!(act, cfg, fidelity, pedestal == "none" ? (0.1:0.025:0.80) : (0.1:0.025:0.85); rotation=:fixed)
    if pedestal == "none"
        act.ActorPedestal.model = :none
    elseif pedestal == "fuse29"
        act.ActorPedestal.model = :WPED         # applied once per slice, see `run_stationary!`
        fuse29_pedestal!(act)
    else
        act.ActorFluxMatcher.evolve_pedestal = true
        act.ActorPedestal.model = :EPED
        act.ActorPedestal.density_match = :ne_line
        act.ActorPedestal.T_ratio_pedestal = 1.0
        act.ActorEPED.ped_factor = 0.8
        act.ActorPedestal.mode_transitions = Dict(parse(Float64, t) => Symbol(m) for (t, m) in lh["mode_transitions"])
        act.ActorWPED.ped_to_core_fraction = lh["W_ped_to_core_fraction"]
    end
    act.ActorEquilibrium.model = :FRESCO
    act.ActorFRESCO.nR = act.ActorFRESCO.nZ = cfg.fresco_grid
    act.ActorCurrent.model = :none
    for m in (:nb_model, :ec_model, :lh_model, :ic_model, :pellet_model)
        setproperty!(act.ActorSources, m, :none)
    end
    act.ActorNeutralFueling.τp_over_τe = 0.25
    act.ActorSawteethSource.flat_factor = 1.0
    act.ActorSawteethSource.period = 0.25
    return act
end

function run_stationary!(dd::IMAS.DD, act0, pedestal::AbstractString, cfg::Settings)
    act = deepcopy(act0)
    act.ActorFluxMatcher.evolve_densities = FUSE.setup_density_evolution_electron_flux_match_impurities_fixed(dd.core_profiles.profiles_1d[])
    mode = "fitted"
    if pedestal == "dynamic"
        mt = act.ActorPedestal.mode_transitions
        mode = string(mt[IMAS.nearest_causal_time(sort!(collect(keys(mt))), dd.global_time).causal_time])
        act.ActorPedestal.model = mode == "H_mode" ? :EPED : :WPED
    end
    info = Dict{String,Any}()
    if pedestal == "fuse29"
        # The prediction depends on the actuators only, not on the core solution: it is applied once, and the core is
        # then solved inside it with the edge held. (The stationary actor reads the pedestal density from the pulse
        # schedule, so the predictor cannot run inside it.) A first call on a copy gives the confinement mode, which
        # selects the shape of the edge.
        rho = act.ActorFluxMatcher.rho_transport
        apply(d) = FUSE.ActorPedestal(d, act; ip_from=:core_profiles, βn_from=:core_profiles, ne_from=:nn_predictor, zeff_from=:pulse_schedule,
            rho_nml=rho[end-1], rho_ped=rho[end])
        mode = string(apply(deepcopy(dd)).state[end])
        act.ActorPedestal.model = mode == "H_mode" ? :EPED : :WPED
        nn = apply(dd).nn_prediction
        info["fuse29"] = Dict("hmode_prob" => nn.hmode_prob, "ne_1e19" => nn.ne, "te_keV" => nn.te_ped, "ti_keV" => nn.ti_ped, "rho" => nn.rho_ref, "ticks" => nn.n_ticks)
        act.ActorPedestal.model = :none
        act.ActorPedestal.ne_from = :pulse_schedule
    end
    info["pedestal_mode"] = mode
    actor = FUSE.ActorStationaryPlasma(dd, act)
    fm = actor.actor_tr.tr_actor
    for (k, v) in actor.ad_info
        info["stationary_" * string(k)] = v
    end
    if !(fm isa FUSE.ActorFluxMatcher)
        # FINN: no iteration to judge
        info["gate_converged"] = true
        return info
    end
    info["fm_error"] = IMAS.force_float64(fm.error)
    for (k, v) in fm.ad_info
        info["fm_" * string(k)] = v
    end
    # the gate of the workflows: electron and ion heat flux against their targets at every radius with a positive target
    n = length(fm.par.rho_transport)
    targets = ForwardDiff.value.(FUSE.flux_match_targets(dd, fm.par))
    fluxes = ForwardDiff.value.(FUSE.flux_match_fluxes(dd, fm.par))
    info["Qe_target"], info["Qe_model"] = targets[1:n], fluxes[1:n]
    info["Qi_target"], info["Qi_model"] = targets[n+1:2n], fluxes[n+1:2n]
    info["gate_converged"] = heat_flux_gate(info["Qe_model"], info["Qe_target"], cfg) && heat_flux_gate(info["Qi_model"], info["Qi_target"], cfg)
    return info
end

function heat_flux_gate(model, target, cfg::Settings)
    scored = target .> 0.0
    pass = (abs.(model .- target) .<= cfg.gate_tol .* abs.(target)) .| (abs.(model .- target) .<= cfg.gate_floor * maximum(abs, target))
    return any(scored) && all(isfinite, model) && all(isfinite, target) && all(pass[scored])
end

"""
    stationary_slice(cfg, shot, tms, fidelity, pedestal; member=0)

Stationary solve of the prepared slice at `tms` [ms]. `member = 0`: on Float64 and, where the combination allows it
(`linear_band`), on dual numbers; writes `slice_<tms>.json` with the experimental values, the results, the derivatives
of the outputs and of the profiles with respect to the logarithm of every uncertain input, and the convergence gate.
`member > 0`: one Float64 solve with every input drawn from its distribution, written to
`slice_<tms>_ens_<member>.json`. Returns a one-line report.
"""
function stationary_slice(cfg::Settings, shot::Integer, tms::Integer, fidelity::AbstractString, pedestal::AbstractString; member::Int=0)
    outdir = stationary_dir(cfg, shot, pedestal, fidelity)
    outfile = joinpath(outdir, member == 0 ? "slice_$(tms).json" : @sprintf("slice_%d_ens_%02d.json", tms, member))
    id = member == 0 ? "$tms" : "$tms member $member"
    isfile(outfile) && return "$id: ok (already there)"
    try
        FUSE.logging(Logging.Warn; actors=Logging.Warn)
        inputs = inputs_of(cfg)
        names = Symbol[i.name for i in inputs]
        act = stationary_act(cfg, fidelity, pedestal, JSON.parsefile(lh_file(cfg, shot)))
        dd0 = FUSE.preprocess_dd(joinpath(prepared_dir(cfg, shot), "ods_$(shot)_$(tms).json"))
        onames, y_exp = outputs(dd0)
        profiles_exp = Dict(k => values_of(v) for (k, v) in slice_profiles(dd0))
        scale = member == 0 ? Dict{Symbol,Float64}() : VVUQ.sample_factors(inputs, Random.MersenneTwister(hash((cfg.seed, shot, tms, member))))
        t0 = time()
        dd_f = deepcopy(dd0)
        isempty(scale) || VVUQ.apply_theta!(dd_f, scale)
        if pedestal == "fuse29"
            # Every input is scaled once: the slice and the actuator history each on their own, and the history is put
            # in place afterwards. (Scaling the slice after the history is in it applies the beam power factor twice.)
            history = deepcopy(read_actuators(actuators_file(cfg, shot)))
            isempty(scale) || VVUQ.apply_theta!(history, scale)
            with_actuator_history!(dd_f, history)
            act.ActorReplay.replay_dd = history          # the measured coil currents are read from here
        end
        info_f = run_stationary!(dd_f, act, pedestal, cfg)
        t_f = time() - t0
        res = Dict{String,Any}(
            "shot" => shot, "slice_ms" => tms, "time" => dd0.global_time, "workflow" => "stationary", "pedestal" => pedestal, "fidelity" => fidelity,
            "theta" => names, "sigma" => [i.sigma for i in inputs], "outputs" => onames, "scale" => scale,
            "y_exp" => values_of(y_exp), "y_float64" => values_of(outputs(dd_f)[2]),
            "rho" => values_of(dd0.core_profiles.profiles_1d[].grid.rho_tor_norm), "info_float64" => info_f, "t_float64" => t_f)
        prof = Dict{String,Any}(k => Dict{String,Any}("exp" => profiles_exp[k], "float64" => values_of(v)) for (k, v) in slice_profiles(dd_f))
        report = @sprintf("%s: ok  float %.0f s  gate %s", id, t_f, info_f["gate_converged"])

        if member == 0 && linear_band(fidelity, pedestal)
            t0 = time()
            dd_d = VVUQ.seeded_dd(dd0, names)
            info_d = run_stationary!(dd_d, act, pedestal, cfg)
            res["t_dual"] = time() - t0
            y_d = outputs(dd_d)[2]
            for (k, v) in slice_profiles(dd_d)
                prof[k]["dual"] = values_of(v)
                prof[k]["dlntheta"] = [partials_of(v, j) for j in eachindex(names)]
            end
            res["y_dual"] = values_of(y_d)
            res["dy_dlntheta"] = [partials_of(y_d, j) for j in eachindex(names)]
            res["info_dual"] = info_d
            report *= @sprintf("  dual %.0f s  gate %s", res["t_dual"], info_d["gate_converged"])
        end
        res["profiles"] = prof
        mkpath(outdir)
        open(io -> JSON.print(io, jsonable(res)), outfile, "w")
        return report
    catch e
        isa(e, InterruptException) && rethrow(e)
        return "$id: FAILED $(VVUQ.oneline(e))"
    end
end

# ---------------------------------------------------------------------------------------------------------------------
# time-dependent simulation
# ---------------------------------------------------------------------------------------------------------------------

# Actor settings of the time-dependent simulation: current diffusion, free-boundary equilibrium, transport, sources and
# sawteeth evolved; pedestal predicted, either by EPED-NN in H-mode and WPED in L-mode with the measured times of the
# transitions ("dynamic") or by the fuse29 predictor, which also decides the confinement mode ("fuse29"); rotation
# replayed from the measurement
function time_dependent_act!(act, ini, lh, cfg::Settings, fidelity::AbstractString, pedestal::AbstractString; earliest_start::Real=-Inf)
    act.ActorPedestal.model = :dynamic
    act.ActorPedestal.density_ratio_L_over_H = 1.0
    act.ActorPedestal.zeff_ratio_L_over_H = 1.0
    act.ActorPedestal.rotation_model = :replay
    if pedestal == "fuse29"
        act.ActorPedestal.tau_n = 0.3
        act.ActorPedestal.tau_t = 0.15
        fuse29_pedestal!(act)
    else
        act.ActorPedestal.tau_n = lh.tau_n
        act.ActorPedestal.tau_t = lh.tau_t
        act.ActorWPED.ped_to_core_fraction = lh.W_ped_to_core_fraction
        act.ActorEPED.ped_factor = 0.8
        act.ActorPedestal.T_ratio_pedestal = 1.0
        act.ActorPedestal.mode_transitions = lh.mode_transitions
    end
    act.ActorEquilibrium.model = :FRESCO
    act.ActorFRESCO.nR = act.ActorFRESCO.nZ = cfg.fresco_grid
    act.ActorNeutralFueling.τp_over_τe = 0.25
    act.ActorFluxMatcher.evolve_plasma_sources = true
    act.ActorFluxMatcher.algorithm = Symbol(cfg.algorithm)      # the solver of the stationary solves, at every time step
    cfg.algorithm == "simple" && (act.ActorFluxMatcher.step_limit = cfg.step_limit)
    act.ActorFluxMatcher.max_iterations = -100                  # per time step; negative: no warning when the limit is reached
    act.ActorFluxMatcher.evolve_pedestal = false
    act.ActorFluxMatcher.evolve_Te = :flux_match
    act.ActorFluxMatcher.evolve_Ti = :flux_match
    act.ActorFluxMatcher.evolve_densities = :flux_match
    act.ActorFluxMatcher.evolve_rotation = :replay
    act.ActorFluxMatcher.relax = 1.0
    act.ActorSawteethSource.flat_factor = 1.0
    act.ActorSawteethSource.period = 0.25
    core_transport!(act, cfg, fidelity, 0.1:0.025:0.85; rotation=:replay)
    if fidelity == "FINN"
        if finn_has_relax(act)
            act.ActorFINN.relax = cfg.finn_relax
        elseif cfg.finn_relax < 1.0
            @warn "this FUSE has no `relax` option in ActorFINN: the time-dependent FINN run is not relaxed (finn_relax = $(cfg.finn_relax) ignored)" maxlog = 1
        end
    end
    t_start = max(cfg.t_start === nothing ? ini.time.simulation_start : cfg.t_start, earliest_start)
    t_end = cfg.t_end === nothing ? ini.general.dd.equilibrium.time[end] : cfg.t_end
    act.ActorDynamicPlasma.Nt = Int(ceil((t_end - t_start) / cfg.dt))
    act.ActorDynamicPlasma.Δt = t_end - t_start
    act.ActorDynamicPlasma.evolve_current = true
    act.ActorDynamicPlasma.evolve_equilibrium = true
    act.ActorDynamicPlasma.evolve_transport = true
    act.ActorDynamicPlasma.evolve_sources = true
    act.ActorDynamicPlasma.evolve_pf_active = false
    act.ActorDynamicPlasma.evolve_pedestal = true
    act.ActorDynamicPlasma.evolve_sawteeth = true
    act.ActorPFactive.boundary_weight = 1.0
    act.ActorPFactive.magnetic_probe_weight = 0.0
    act.ActorPFactive.flux_loop_weight = 0.0
    act.ActorPFactive.strike_points_weight = 0.0
    act.ActorPFactive.x_points_weight = 1.0
    return t_start, t_end
end

# one flux match with the L-mode pedestal to start from (not with FINN, which needs no starting point), then the evolution
function evolve!(dd, act0, replay)
    act = deepcopy(act0)
    act.ActorReplay.replay_dd = replay
    if act.ActorCoreTransport.model == :FluxMatcher
        model = act.ActorPedestal.model
        act.ActorPedestal.model = :WPED
        FUSE.ActorFluxMatcher(dd, act; verbose=false, evolve_plasma_sources=true, evolve_pedestal=true, max_iterations=1000, do_plot=false)
        act.ActorPedestal.model = model
    end
    return FUSE.ActorDynamicPlasma(dd, act; verbose=false)
end

const TRACES = ("Te0", "Ti0", "ne0", "Wth", "q0")

# Thermal stored energy [J] from densities and temperatures, the same way for experiment and simulation (independent of
# how complete a stored `pressure_thermal` is)
function thermal_energy(cp)
    p = cp.electrons.density_thermal .* cp.electrons.temperature
    for ion in cp.ion
        (ismissing(ion, :density_thermal) || ismissing(ion, :temperature)) && continue
        p = p .+ ion.density_thermal .* ion.temperature
    end
    return 1.5 * IMAS.mks.e * IMAS.trapz(cp.grid.volume, p)
end

electron_energy(cp) = 1.5 * IMAS.mks.e * IMAS.trapz(cp.grid.volume, cp.electrons.density_thermal .* cp.electrons.temperature)

function traces(dd, times; q_from_equilibrium=false)
    out = Dict(k => eltype(dd)[] for k in TRACES)
    for t in times
        cp = dd.core_profiles.profiles_1d[t]
        push!(out["Te0"], cp.electrons.temperature[1])
        push!(out["Ti0"], cp.t_i_average[1])
        push!(out["ne0"], cp.electrons.density_thermal[1])
        push!(out["Wth"], thermal_energy(cp))
        push!(out["q0"], abs(q_from_equilibrium ? dd.equilibrium.time_slice[t].profiles_1d.q[1] : cp.q[1]))
    end
    return out
end

function td_profiles(dd, times, nθ)
    out = Dict{String,Any}()
    dual = eltype(dd) <: ForwardDiff.Dual
    for t in times
        cp = dd.core_profiles.profiles_1d[t]
        p = Dict{String,Any}("rho" => values_of(cp.grid.rho_tor_norm))
        for (k, v) in (("Te", cp.electrons.temperature), ("Ti", cp.t_i_average), ("ne", cp.electrons.density_thermal))
            p[k] = Dict("value" => values_of(v), "dlntheta" => dual ? [partials_of(v, j) for j in 1:nθ] : nothing)
        end
        out[@sprintf("%.3f", t)] = p
    end
    return out
end

"""
    time_dependent(cfg, shot, fidelity, pedestal; member=0)

Time-dependent simulation of the discharge from its export. `member = 0`: a Float64 run and, where the combination
allows it (`linear_band`), a run on dual numbers, written
to `traces.json`. With FINN the simulation starts at the start of the current flat-top (`ip_flat_top`) (time traces of Te0, Ti0, ne0, W_th and q0 of experiment and simulation, their derivatives with respect
to the logarithm of every uncertain input, and profiles at about 40 times). `member > 0`: one Float64 run with every
input drawn from its distribution, written to `traces_ens_<member>.json`. Returns a one-line report.
"""
function time_dependent(cfg::Settings, shot::Integer, fidelity::AbstractString, pedestal::AbstractString; member::Int=0)
    outdir = time_dependent_dir(cfg, shot, pedestal, fidelity)
    outfile = joinpath(outdir, member == 0 ? "traces.json" : @sprintf("traces_ens_%02d.json", member))
    id = member == 0 ? "$pedestal $fidelity" : "$pedestal $fidelity member $member"
    isfile(outfile) && return "$id: ok (already there)"
    try
        FUSE.logging(Logging.Warn; actors=Logging.Warn)
        inputs = inputs_of(cfg)
        names = Symbol[i.name for i in inputs]
        dd, ini, act = load_shot(cfg, shot; pedestal)
        # The measured magnetics histories are three quarters of the data and of its replay copy, and the simulation
        # does not use them (same traces without): drop them before the copies and the conversion to dual numbers
        empty!(dd.magnetics)
        dd_exp = deepcopy(dd)
        lh = FUSE.LH_analysis(dd; do_plot=false)
        # FINN takes over at the start of the current flat-top (it is not trained on the ramp)
        earliest_start = after_ramp_only(fidelity) ? ip_flat_top(dd)[1] : -Inf
        t_start, t_end = time_dependent_act!(act, ini, lh, cfg, fidelity, pedestal; earliest_start)
        t_start < t_end || return "$id: skipped (window ends before the start of the current flat-top at $(t_start) s)"
        empty!(act.ActorReplay.replay_dd.magnetics)
        dd.global_time = t_start
        replay0 = act.ActorReplay.replay_dd
        act.ActorReplay.replay_dd = IMAS.dd()      # every run gets its own replay data; the settings are copied without them
        scale = member == 0 ? Dict{Symbol,Float64}() : VVUQ.sample_factors(inputs, Random.MersenneTwister(hash((cfg.seed, shot, member))))
        res = Dict{String,Any}("shot" => shot, "fidelity" => fidelity, "pedestal" => pedestal, "t_start" => t_start, "t_end" => t_end, "theta" => names,
            "sigma" => [i.sigma for i in inputs], "scale" => scale, "mode_transitions" => Dict(string(k) => string(v) for (k, v) in lh.mode_transitions))
        simulated(d) = [t for t in d.core_profiles.time if t_start < t <= d.global_time + 1e-9]
        some(times) = times[1:max(1, length(times) ÷ 40):end]

        ddf = deepcopy(dd)
        rep = deepcopy(replay0)
        if !isempty(scale)
            VVUQ.apply_theta!(ddf, scale)
            VVUQ.apply_theta!(rep, scale)
        end
        t0 = time()
        evolve!(ddf, act, rep)
        res["t_float64"] = time() - t0
        times = simulated(ddf)
        res["time"] = times
        res["float64"] = Dict(k => values_of(v) for (k, v) in traces(ddf, times))
        # confinement mode of the simulation: the measured transitions, or what the predictor decided
        res["simulated_modes"] = pedestal == "fuse29" ? [[t, m] for (t, m) in simulated_modes(ddf, t_start)] : nothing
        if pedestal == "fuse29"
            h = FUSE.pedestal_nn_history(ddf)
            h === nothing || (res["fuse29"] = Dict("time" => h["time"], "is_h_mode" => h["is_h_mode"], "predictions" => h["predictions"], "inputs" => h["inputs"]))
        end
        res["experiment"] = Dict(k => values_of(v) for (k, v) in traces(dd_exp, times; q_from_equilibrium=true))
        res["profiles_float64"] = td_profiles(ddf, some(times), length(names))
        # electron share of the measured thermal energy (for the uncertainty of the measured W_th) and measured profiles
        res["experiment_electron_fraction"] = [electron_energy(dd_exp.core_profiles.profiles_1d[t]) for t in times] ./ res["experiment"]["Wth"]
        res["profiles_experiment"] = td_profiles(dd_exp, some(times), 0)
        report = @sprintf("%s: ok  float %.1f min", id, res["t_float64"] / 60)

        if member == 0 && linear_band(fidelity, pedestal)
            ddd = VVUQ.seeded_dd(dd, names)
            t0 = time()
            evolve!(ddd, act, VVUQ.seeded_dd(replay0, names))
            res["t_dual"] = time() - t0
            times_d = simulated(ddd)
            tr = traces(ddd, times_d)
            res["time_dual"] = times_d
            res["dual"] = Dict(k => values_of(v) for (k, v) in tr)
            res["dlntheta"] = Dict(k => [partials_of(v, j) for j in eachindex(names)] for (k, v) in tr)
            res["profiles_dual"] = td_profiles(ddd, some(times_d), length(names))
            report *= @sprintf("  dual %.1f min", res["t_dual"] / 60)
        end
        mkpath(outdir)
        open(io -> JSON.print(io, jsonable(res)), outfile, "w")
        return report
    catch e
        isa(e, InterruptException) && rethrow(e)
        return "$id: FAILED $(VVUQ.oneline(e))"
    end
end
