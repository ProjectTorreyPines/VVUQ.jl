function VVUQ.prepare_d3d_shot(shot::Integer, slices; h5dir, h5name, outdir, EFIT_tree="EFIT02", PROFILES_tree="ZIPFIT01",
    CER_analysis_types=["CERAUTO", "CERQUICK"], max_dt=0.05)
    entries = sort([s for s in slices if s.shot == shot]; by=s -> s.time_ms)   # sources are added to dd in time order
    mkpath(outdir)
    all(isfile(joinpath(outdir, "ods_$(VVUQ.key(s)).json")) for s in entries) && return (true, "ok (already there)")
    cers = [c for c in CER_analysis_types if isfile(joinpath(h5dir, h5name(shot, c)))]
    isempty(cers) && return (false, "FAILED no exported file in $h5dir")

    dd, act, used, err = nothing, nothing, "", ""
    for cer in cers
        try
            ini, act = FUSE.case_parameters(:D3D, shot; data_dir=h5dir, use_local_cache=true, EFIT_tree, PROFILES_tree, CER_analysis_type=cer)
            dd = IMAS.dd()
            FUSE.init!(dd, ini, act)
            used = cer
            break
        catch e
            dd = nothing
            err = "$cer: $(VVUQ.oneline(e))"
        end
    end
    dd === nothing && return (false, "FAILED " * err)
    act.ActorNeutralFueling.τp_over_τe = 0.25

    notes = String[]
    for s in entries
        try
            t_listed = s.time_ms / 1e3
            t = dd.equilibrium.time[argmin(abs.(dd.equilibrium.time .- t_listed))]
            abs(t - t_listed) <= max_dt || error(@sprintf("nearest equilibrium time %.3f s is too far from %.3f s", t, t_listed))
            dd.global_time = t
            FUSE.ActorSources(dd, act)
            IMAS.intrinsic_sources!(dd)
            dd1, wth = single_time_dd(dd, t, shot, "DIII-D")
            IMAS.imas2json(dd1, joinpath(outdir, "ods_$(VVUQ.key(s)).json"))
            ip = abs(dd1.equilibrium.time_slice[].global_quantities.ip)
            push!(notes, @sprintf("%d ms ok (t=%.3f s, Ip=%.2f MA, Wth=%.0f kJ)", s.time_ms, t, ip / 1e6, wth / 1e3))
        catch e
            push!(notes, "$(s.time_ms) ms FAILED $(VVUQ.oneline(e))")
        end
    end
    failed = any(occursin("FAILED", n) for n in notes)
    return (!failed, (failed ? "FAILED " : "ok ") * "[$used] " * join(notes, "; "))
end
