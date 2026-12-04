# experimental state of a discharge as FUSE loads it from the export: (dd, ini, act)
function load_shot(cfg::Settings, shot; pedestal="dynamic")
    isfile(joinpath(rawdir(cfg), h5name(cfg, shot))) || error("no export $(h5name(cfg, shot)) in $(rawdir(cfg)): run the fetch stage")
    ini, act = FUSE.case_parameters(:D3D, shot; data_dir=rawdir(cfg), use_local_cache=true, EFIT_tree=cfg.EFIT_tree, PROFILES_tree=cfg.PROFILES_tree,
        CER_analysis_type=cfg.CER_analysis_type)
    if pedestal == "fuse29"
        # the predictor gives the density at the pedestal, so that is what the pulse schedule has to carry
        ini.core_profiles.ne_setting = :ne_ped
        act.ActorPedestal.density_match = :ne_ped
    end
    dd = IMAS.dd()
    FUSE.init!(dd, ini, act)
    act.ActorNeutralFueling.τp_over_τe = 0.25
    isfile(gas_file(cfg, shot)) && gas_valves!(dd, JSON.parsefile(gas_file(cfg, shot)))
    return dd, ini, act
end

"""
    ip_flat_top(t, ip; fraction)

First and last time at which the plasma current is at least `fraction` of its flat-top value, the median of the
samples above 90 % of the largest current.
"""
function ip_flat_top(t::AbstractVector, ip::AbstractVector; fraction::Real=phase_rules()["ip_flat_top_fraction"])
    a = abs.(ip)
    flat = median(a[a.>=0.9*maximum(a)])
    k = findall(>=(fraction * flat), a)
    return Float64(t[first(k)]), Float64(t[last(k)])
end
ip_flat_top(dd::IMAS.DD; kw...) = ip_flat_top(dd.equilibrium.time, [ts.global_quantities.ip for ts in dd.equilibrium.time_slice]; kw...)

phase_rules() = get(VVUQ.load_workflow(WORKFLOW_DIR), "phases", Dict())

const TORR_L_PER_S = 0.133322368      # [Pa m^3/s]

# measured flows of the valves GASA..GASE (file of the fetch stage, Torr L/s) as `gas_injection.valve[].flow_rate` and as
# the scheduled flows `pulse_schedule.density_control.valve[].flow_rate.reference`. The pedestal predictor reads the
# scheduled ones: a time-dependent simulation trims every other time series of `dd` to its start time, which would hold
# each flow at its start value. The section has one time base for all its references, and the predictor is sensitive to
# the gas of a short puff, so the section moves to the samples of the gas (between its first and last time) and its
# other references follow by linear interpolation.
function gas_valves!(dd, gas)
    time = Float64.(gas["time"])
    dc = dd.pulse_schedule.density_control
    if ismissing(dc, :time) || isempty(dc.time)
        dc.time = time
    elseif dc.time != time
        old = dc.time
        new = vcat(old[1], filter(t -> old[1] < t < old[end], time), old[end])
        retime!(dc, old, new)
        dc.time = new
    end
    for name in sort!([k for k in keys(gas) if startswith(k, "GAS")])
        flow = Float64.(gas[name]) .* TORR_L_PER_S
        valve = named_valve!(dd.gas_injection.valve, name)
        valve.flow_rate.time = time
        valve.flow_rate.data = flow
        named_valve!(dc.valve, name).flow_rate.reference = IMAS.interp1d(time, flow, :linear).(dc.time)
    end
    return dd
end

# every series of `ids` on the times `old` (all but `time` itself) onto the times `new`: linear, integers by the last value
function retime!(ids, old, new)
    for field in keys(ids)
        field === :time && continue
        if fieldtype(typeof(ids), field) <: Union{IMAS.IDS,IMAS.IDSvector}
            sub = getproperty(ids, field)
            sub isa IMAS.IDSvector ? foreach(x -> retime!(x, old, new), sub) : retime!(sub, old, new)
        elseif !ismissing(ids, field)
            v = getproperty(ids, field)
            (v isa AbstractVector{<:Real} && length(v) == length(old)) || continue
            setproperty!(ids, field, eltype(v) <: Integer ? v[clamp.(searchsortedlast.(Ref(old), new), 1, length(old))] : IMAS.interp1d(old, v, :linear).(new))
        end
    end
    return ids
end

function named_valve!(valves, name)
    k = findfirst(v -> !ismissing(v, :name) && v.name == name, valves)
    k === nothing && (resize!(valves, length(valves) + 1); k = length(valves); valves[k].name = name)
    return valves[k]
end

const SLICE_IDS = (:equilibrium, :core_profiles, :core_sources, :summary, :pulse_schedule, :nbi, :ec_launchers, :wall, :pf_active, :pf_passive)

"""
    prepare_stage(slices, cfg)

Inputs of the stationary solves: one single-time file per selected equilibrium time of the listed range in
`workdir/db/<shot>/fuse_prepared_inputs/`, with the sources computed from the measured actuators, the history of
confinement modes in `LH_analysis.json`, the start and end of the current flat-top in `discharge.json`, and the actuators over the whole discharge in `actuators.json` (the fuse29
pedestal predictor is recurrent: for a slice it needs the heating, the beams and the coil currents from the start of
the discharge). The time-dependent simulation reads the export itself.
"""
function prepare_stage(slices, cfg::Settings)
    for s in slices
        shot = s.shot
        have_slices = isfile(lh_file(cfg, shot)) && isdir(prepared_dir(cfg, shot)) && !isempty(readdir(prepared_dir(cfg, shot)))
        if have_slices && isfile(actuators_file(cfg, shot)) && isfile(discharge_file(cfg, shot))
            set_status(cfg, "prepare", shot, "ok (already there)")
            continue
        end
        mkpath(prepared_dir(cfg, shot))
        dd, _, act = load_shot(cfg, shot)
        isfile(actuators_file(cfg, shot)) || write_actuators(actuators_file(cfg, shot), dd)
        open(io -> JSON.print(io, Dict("ip_flat_top" => collect(ip_flat_top(dd))), 2), discharge_file(cfg, shot), "w")
        if have_slices
            set_status(cfg, "prepare", shot, "ok (slices already there, actuators and current flat-top added)")
            continue
        end
        lh = FUSE.LH_analysis(dd; do_plot=false)
        t0, t1 = slice_range(s)
        n = 0
        for t in dd.equilibrium.time[2:cfg.stride:end]
            t0 <= t <= t1 || continue
            ip = abs(dd.equilibrium.time_slice[t].global_quantities.ip)
            dd.global_time = t
            FUSE.ActorSources(dd, act)
            IMAS.intrinsic_sources!(dd)
            # deposited beam and EC power (source identifiers 2 and 3), not an instantaneous sample of the injected power
            paux = sum((src.profiles_1d[t].electrons.power_inside[end] + src.profiles_1d[t].total_ion_power_inside[end]
                        for src in dd.core_sources.source if src.identifier.index in (2, 3) && !isempty(src.profiles_1d)); init=0.0)
            (ip < cfg.ip_min || paux < cfg.paux_min) && continue
            dd1 = IMAS.dd()
            dd1.global_time = t
            for ids in SLICE_IDS
                IMAS.copy_timeslice!(getproperty(dd1, ids), getproperty(dd, ids), t, :constant; slice_pulse_schedule=true)
            end
            dd1.dataset_description.data_entry.pulse = shot
            dd1.dataset_description.data_entry.machine = "DIII-D"
            IMAS.imas2json(dd1, joinpath(prepared_dir(cfg, shot), "ods_$(shot)_$(round(Int, 1000 * t)).json"))
            n += 1
        end
        open(lh_file(cfg, shot), "w") do io
            JSON.print(io, Dict("mode_transitions" => Dict(string(t) => string(m) for (t, m) in lh.mode_transitions),
                    "tau_n" => lh.tau_n, "tau_t" => lh.tau_t, "W_ped_to_core_fraction" => lh.W_ped_to_core_fraction), 2)
        end
        set_status(cfg, "prepare", shot, "ok $n slices")
    end
    return nothing
end

const ACTUATOR_IDS = (:nbi, :ec_launchers, :pf_active, :gas_injection)
const ACTUATOR_DT = 0.01     # [s] the histories are stored as means over this interval

# means of a time trace over intervals of `dt` (unchanged when it is already that coarse)
function thinned(t, y; dt=ACTUATOR_DT)
    n = length(t)
    (n < 3 || (t[end] - t[1]) / (n - 1) >= dt) && return collect(t), collect(y)
    bin = floor.(Int, (t .- t[1]) ./ dt) .+ 1
    st, sy, c = zeros(bin[end]), zeros(bin[end]), zeros(Int, bin[end])
    for k in 1:n
        st[bin[k]] += t[k]; sy[bin[k]] += y[k]; c[bin[k]] += 1
    end
    keep = c .> 0
    return st[keep] ./ c[keep], sy[keep] ./ c[keep]
end

function thin!(signal)
    (ismissing(signal, :time) || ismissing(signal, :data)) && return signal
    t, y = thinned(signal.time, signal.data)
    :data_σ in fieldnames(typeof(signal)) && empty!(signal, :data_σ)       # stored as `data_error_upper`
    signal.time, signal.data = t, y
    return signal
end

# The actuators of the whole discharge, as loaded (before any actor changes the coil currents): beam and EC powers, coil
# currents, gas flows and the requested beam power, as means over ACTUATOR_DT. The pedestal predictor averages them over
# its 50 ms ticks, so nothing it uses is lost, and the file stays small enough for every worker process to hold.
function write_actuators(file, dd)
    a = IMAS.dd()
    for ids in ACTUATOR_IDS
        fill!(getproperty(a, ids), getproperty(dd, ids))
    end
    foreach(u -> thin!(u.power_launched), a.nbi.unit)
    foreach(b -> thin!(b.power_launched), a.ec_launchers.beam)
    foreach(c -> thin!(c.current), a.pf_active.coil)
    foreach(v -> thin!(v.flow_rate), a.gas_injection.valve)
    ps = dd.pulse_schedule.nbi
    if !isempty(ps.unit) && !ismissing(ps, :time)
        resize!(a.pulse_schedule.nbi.unit, length(ps.unit))
        for (k, unit) in enumerate(ps.unit)
            ismissing(unit.power, :reference) && continue
            a.pulse_schedule.nbi.time, a.pulse_schedule.nbi.unit[k].power.reference = thinned(ps.time, unit.power.reference)
        end
    end
    a.global_time = dd.global_time
    IMAS.imas2json(a, file)
    return file
end

const ACTUATORS = Dict{String,Any}()
read_actuators(file) = get!(() -> IMAS.json2imas(file; show_warnings=false), ACTUATORS, file)

# a prepared slice with the actuator histories of the discharge in place of its single-time ones
function with_actuator_history!(dd, a)
    t = dd.global_time
    for ids in (:nbi, :ec_launchers, :gas_injection)
        fill!(getproperty(dd, ids), getproperty(a, ids))
    end
    fill!(dd.pulse_schedule.nbi, a.pulse_schedule.nbi)
    dd.global_time = t
    return dd
end
