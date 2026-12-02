const SLICE_IDS = (:equilibrium, :core_profiles, :core_sources, :summary, :pulse_schedule, :nbi, :ec_launchers, :wall, :pf_active, :pf_passive)

function prepare_shot(shot, slices, cfg::Settings)
    entries = sort([s for s in slices if s.shot == shot]; by=s -> s.time_ms)   # sources are added to dd in time order
    prepared = prepared_dir(cfg)
    mkpath(prepared)
    all(isfile(joinpath(prepared, "ods_$(key(s)).json")) for s in entries) && return set_status(cfg, "prepare", shot, "ok (already there)")
    cers = [c for c in cfg.CER_analysis_types if isfile(joinpath(h5dir(cfg), h5name(cfg, shot, c)))]
    isempty(cers) && return set_status(cfg, "prepare", shot, "FAILED no exported file in $(h5dir(cfg))")

    dd, act, used, err = nothing, nothing, "", ""
    for cer in cers
        try
            ini, act = FUSE.case_parameters(:D3D, shot; data_dir=h5dir(cfg), use_local_cache=true,
                EFIT_tree=cfg.EFIT_tree, PROFILES_tree=cfg.PROFILES_tree, CER_analysis_type=cer)
            dd = IMAS.dd()
            FUSE.init!(dd, ini, act)
            used = cer
            break
        catch e
            dd = nothing
            err = "$cer: $(oneline(e))"
        end
    end
    dd === nothing && return set_status(cfg, "prepare", shot, "FAILED " * err)
    act.ActorNeutralFueling.τp_over_τe = 0.25

    notes = String[]
    for s in entries
        try
            t_listed = s.time_ms / 1e3
            t = dd.equilibrium.time[argmin(abs.(dd.equilibrium.time .- t_listed))]
            abs(t - t_listed) <= cfg.max_dt || error(@sprintf("nearest equilibrium time %.3f s is too far from %.3f s", t, t_listed))
            dd.global_time = t
            FUSE.ActorSources(dd, act)
            IMAS.intrinsic_sources!(dd)

            dd1 = IMAS.dd()
            dd1.global_time = t
            for ids in SLICE_IDS
                IMAS.copy_timeslice!(getproperty(dd1, ids), getproperty(dd, ids), t, :constant; slice_pulse_schedule=true)
            end
            dd1.dataset_description.data_entry.pulse = shot
            dd1.dataset_description.data_entry.machine = "DIII-D"
            cp1d = dd1.core_profiles.profiles_1d[]
            wth = IMAS.energy_thermal(cp1d)
            if ismissing(dd1.summary.global_quantities.energy_thermal, :value)
                dd1.summary.time = [t]
                dd1.summary.global_quantities.energy_thermal.value = [wth]
            end
            IMAS.imas2json(dd1, joinpath(prepared, "ods_$(key(s)).json"))
            ip = abs(dd1.equilibrium.time_slice[].global_quantities.ip)
            push!(notes, @sprintf("%d ms ok (t=%.3f s, Ip=%.2f MA, Wth=%.0f kJ)", s.time_ms, t, ip / 1e6, wth / 1e3))
        catch e
            push!(notes, "$(s.time_ms) ms FAILED $(oneline(e))")
        end
    end
    return set_status(cfg, "prepare", shot, (any(occursin("FAILED", n) for n in notes) ? "FAILED " : "ok ") * "[$used] " * join(notes, "; "))
end

"""
    prepare_stage(slices, cfg)

FUSE loads each exported shot, fits the profiles, computes the sources and writes one single-time input per listed slice
into `database/fuse_prepared_inputs/ods_<shot>_<time_ms>.json`.
"""
function prepare_stage(slices, cfg::Settings)
    d3d_only(slices, cfg, "prepare")
    return [prepare_shot(shot, slices, cfg) for shot in selected_shots(slices, cfg)]
end
