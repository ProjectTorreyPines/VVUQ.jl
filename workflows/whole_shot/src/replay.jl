# ---------------------------------------------------------------------------------------------------------------------
# replay: the time-dependent simulation with the fitted profiles in place of the transport and pedestal models
# ---------------------------------------------------------------------------------------------------------------------

# version of the ITER data dictionary that the data structure of FUSE follows (stamped on the file for its readers)
const DATA_DICTIONARY = "3.41.0"
const REPLAY_TRACES = ("ip", "li_3", "q_95")

"""
    imas_ready!(dd; comment="")

Prepare a data structure for a file in the layout of the ITER access layer, so that its readers accept it. Every filled
IDS gets the version of the data dictionary, `comment`, and `homogeneous_time`: 1 with a time base of its own, 0
without one and for `core_sources` (its sources hold different numbers of time slices; each slice carries its time).
Time traces of `core_profiles.global_quantities` that do not have the length of the time base are removed. Returns the
names of what was removed.
"""
function imas_ready!(dd::IMAS.DD; comment::AbstractString="")
    removed = String[]
    for name in keys(dd)
        ids = getproperty(dd, name)
        isempty(ids) && continue
        ids.ids_properties.version_put.data_dictionary = DATA_DICTIONARY
        ids.ids_properties.version_put.access_layer_language = "julia (IMASdd)"
        isempty(comment) || (ids.ids_properties.comment = String(comment))
        has_time = hasproperty(ids, :time) && !ismissing(ids, :time) && !isempty(ids.time)
        ids.ids_properties.homogeneous_time = has_time && name != :core_sources ? 1 : 0
    end
    if !isempty(dd.core_profiles) && !ismissing(dd.core_profiles, :time)
        gq = dd.core_profiles.global_quantities
        for f in collect(keys(gq))
            v = try
                getproperty(gq, f)
            catch
                continue      # a derived quantity that cannot be evaluated: not stored, nothing to remove
            end
            if v isa AbstractVector{<:Real} && length(v) != length(dd.core_profiles.time)
                empty!(gq, f)
                push!(removed, "core_profiles.global_quantities.$f")
            end
        end
    end
    return removed
end

"""
    write_imas(dd, dir; shot, run=0, comment="")

Write `dd` to `dir/master.h5` in the HDF5 layout of the ITER access layer (open the folder:
`imas.DBEntry("imas:hdf5?path=<dir>", "r")`), with the quantities of the ITER data dictionary only, and to
`dir/fuse.h5` with everything in the layout of FUSE. Returns `dir`.
"""
function write_imas(dd::IMAS.DD, dir::AbstractString; shot::Integer, run::Integer=0, comment::AbstractString="")
    mkpath(dir)
    IMAS.IMASdd.imas2hdf(dd, joinpath(dir, "fuse.h5"); freeze=true)
    imas_ready!(dd; comment)
    IMAS.IMASdd.imas2h5i(dd, joinpath(dir, "master.h5"); freeze=true, strict=true, shot=Int(shot), run=Int(run))
    return dir
end

# plasma current, internal inductance and q95 of the equilibrium at the given times (NaN where one is not there)
function equilibrium_traces(dd, times)
    out = Dict(k => Float64[] for k in REPLAY_TRACES)
    for t in times
        gq = dd.equilibrium.time_slice[t].global_quantities
        for k in REPLAY_TRACES
            push!(out[k], try
                Float64(getproperty(gq, Symbol(k)))
            catch
                NaN
            end)
        end
    end
    return out
end

"""
    replay(cfg, shot)

The time-dependent simulation of the discharge with the fitted profiles replayed: core transport and pedestal are not
predicted, the current is diffused (QED) and the equilibrium re-solved (FRESCO) at every step with the sources
recomputed. The result is a current profile and an equilibrium that are consistent with the measured pressure, for
work that starts from the experiment. Written to `results/<shot>/replay/`:

  - `imas/master.h5`: the whole run in the layout of the ITER access layer (`write_imas`), `imas/fuse.h5` in that of FUSE
  - `traces.json`: Te0, Ti0, ne0, W_th and q0 of the run and of the experiment, and plasma current, internal
    inductance and q95 of the equilibrium of the run and of the reconstruction

The equilibrium is labelled with its solver (`equilibrium.code.name`; its first time slice is the reconstruction that
the run starts from). Its current density on the (R, Z) grid is left as the solver gives it: it includes the current
of the coils that lie inside the grid. The measured magnetics histories are not carried (they are not used and are three quarters
of the data). Returns a one-line report.
"""
function replay(cfg::Settings, shot::Integer)
    outdir = replay_dir(cfg, shot)
    outfile = joinpath(outdir, "traces.json")
    isfile(outfile) && isfile(joinpath(outdir, "imas", "master.h5")) && return "replay: ok (already there)"
    try
        FUSE.logging(Logging.Warn; actors=Logging.Warn)
        dd, ini, act = load_shot(cfg, shot; pedestal="dynamic")
        empty!(dd.magnetics)
        dd_exp = deepcopy(dd)
        lh = FUSE.LH_analysis(dd; do_plot=false)
        # the settings of the time-dependent simulation (the transport model named here is not run), then the two replays
        t_start, t_end = time_dependent_act!(act, ini, lh, cfg, "TGLFNN", "dynamic")
        act.ActorCoreTransport.model = :replay
        act.ActorPedestal.model = :replay
        empty!(act.ActorReplay.replay_dd.magnetics)
        dd.global_time = t_start
        rep = act.ActorReplay.replay_dd
        act.ActorReplay.replay_dd = IMAS.dd()
        t0 = time()
        evolve!(dd, act, rep)
        minutes = (time() - t0) / 60
        times = [t for t in dd.core_profiles.time if t_start < t <= dd.global_time + 1e-9]
        res = Dict{String,Any}("shot" => shot, "t_start" => t_start, "t_end" => t_end, "time" => times, "minutes" => minutes,
            "run" => merge(Dict{String,Any}(k => values_of(v) for (k, v) in traces(dd, times)), equilibrium_traces(dd, times)),
            "experiment" => merge(Dict{String,Any}(k => values_of(v) for (k, v) in traces(dd_exp, times; q_from_equilibrium=true)), equilibrium_traces(dd_exp, times)))
        # the equilibria are those of this run, not the reconstruction it starts from (which is the first time slice only)
        dd.equilibrium.code.name = "FRESCO"
        comment = "FUSE run with the fitted profiles replayed: current diffusion (QED) and equilibrium (FRESCO) evolved, sources recomputed"
        write_imas(dd, joinpath(outdir, "imas"); shot, comment)
        open(io -> JSON.print(io, jsonable(res)), outfile, "w")
        return @sprintf("replay: ok  %.1f min, to %.3f s", minutes, dd.global_time)
    catch e
        isa(e, InterruptException) && rethrow(e)
        return "replay: FAILED $(VVUQ.oneline(e))"
    end
end

"""
    replay_summary(cfg, shot)

Print how the replay run of `shot` compares with the experiment (ratio of run to reconstruction of plasma current,
internal inductance, q95 and q0: median and range over the run) and where its IMAS file is. Returns whether there is
a replay run.
"""
function replay_summary(cfg::Settings, shot)
    file = joinpath(replay_dir(cfg, shot), "traces.json")
    isfile(file) || return false
    d = JSON.parsefile(file)
    println("\nshot $shot: replay run (fitted profiles; current and equilibrium evolved), $(d["t_start"]) to $(d["time"][end]) s, $(length(d["time"])) steps")
    @printf("%-6s %28s\n", "", "run / reconstruction: median (min to max)")
    for k in ("ip", "li_3", "q_95", "q0")
        r = [abs(a) / abs(b) for (a, b) in zip(d["run"][k], d["experiment"][k]) if a !== nothing && b !== nothing && isfinite(a) && isfinite(b) && b != 0]
        isempty(r) ? @printf("%-6s %28s\n", k, "not available") : @printf("%-6s %10.3f (%.3f to %.3f)\n", k, median(r), minimum(r), maximum(r))
    end
    println("IMAS file: ", joinpath(replay_dir(cfg, shot), "imas", "master.h5"))
    return true
end
