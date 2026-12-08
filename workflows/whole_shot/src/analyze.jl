"""
    phases(transitions, flat_top; early_H_mode_duration)

Phases `name => (start, end)` [s] of a discharge from its measured confinement-mode transitions (`(time, mode)` pairs)
and the start and end of its current flat-top:

  - `current_ramp`: before the current flat-top
  - `L_mode`: from the start of the current flat-top to the first L-H transition
  - `early_H_mode`: the first `early_H_mode_duration` seconds of the H-mode
  - `flat_top`: from then to the first back-transition or the end of the current flat-top, whichever is first

Without an L-H transition the L-mode phase lasts to the end of the current flat-top and there is no H-mode phase.
"""
function phases(transitions, flat_top; early_H_mode_duration::Real=phase_rules()["early_H_mode_duration"])
    tr = sort([(Float64(t), String(m)) for (t, m) in transitions])
    f0, f1 = Float64.(flat_top)
    k = findfirst(x -> x[2] == "H_mode" && x[1] > 0, tr)
    k === nothing && return ["current_ramp" => (-Inf, f0), "L_mode" => (f0, f1)]
    t_lh = tr[k][1]
    j = findfirst(x -> x[2] == "L_mode" && x[1] > t_lh, tr)
    t_end = min(f1, j === nothing ? Inf : tr[j][1])
    t_stat = min(t_lh + early_H_mode_duration, t_end)
    return ["current_ramp" => (-Inf, min(f0, t_lh)), "L_mode" => (min(f0, t_lh), t_lh), "early_H_mode" => (t_lh, t_stat), "flat_top" => (t_stat, t_end)]
end

# phases of a prepared discharge
function phases(cfg::Settings, shot)
    (isfile(lh_file(cfg, shot)) && isfile(discharge_file(cfg, shot))) || error("$(discharge_file(cfg, shot)) or $(lh_file(cfg, shot)) not found: run the prepare stage")
    lh = JSON.parsefile(lh_file(cfg, shot))
    return phases([(parse(Float64, t), m) for (t, m) in lh["mode_transitions"]], JSON.parsefile(discharge_file(cfg, shot))["ip_flat_top"])
end

numbers(x) = Float64[v === nothing ? NaN : v for v in x]
interp(x, y, xi) = IMAS.interp1d(x, y).(xi)

# 1 sigma of a measured thermal energy relative to its value: electron and ion parts in quadrature with the density
measured_sigma(sig, fe) = sqrt((get(sig, "Te", 0.0) * fe)^2 + (get(sig, "Ti", 0.0) * (1 - fe))^2 + get(sig, "ne", 0.0)^2)

"""
    load_stationary(dir, cfg)

The stationary solves of one folder as time series: time, measured and predicted W_th [MJ], 1 sigma of the prediction
and of the measurement, and whether the slice is usable. With a run on dual numbers the band is the linear one and a
usable slice has a converged flux match on Float64 and on dual numbers, a well-conditioned Jacobian and a converged
derivative iteration. Without one (FINN, fuse29) the band is the spread of the ensemble of the slice, where at least
three members are there. `rows` are the slice files, `band` is "linear", "ensemble" or "none".
"""
function load_stationary(dir::AbstractString, cfg::Settings)
    sigma = Dict(i.name => i.sigma for i in inputs_of(cfg))
    sig = Dict(string(k) => v for (k, v) in sigma)
    rows = sort([JSON.parsefile(joinpath(dir, f)) for f in readdir(dir) if occursin(r"^slice_\d+\.json$", f)]; by=r -> r["time"])
    t, wexp, w, s, sexp, ok = Float64[], Float64[], Float64[], Float64[], Float64[], Bool[]
    members = Dict{Int,Vector{Any}}()
    for f in readdir(dir)
        m = match(r"^slice_(\d+)_ens_\d+\.json$", f)
        m === nothing && continue
        r = JSON.parsefile(joinpath(dir, f))
        get(r["info_float64"], "gate_converged", false) === true && push!(get!(members, parse(Int, m.captures[1]), Any[]), r)
    end
    linear = !isempty(rows) && all(r -> haskey(r, "y_dual"), rows)
    band = linear ? "linear" : any(v -> length(v) >= 3, values(members)) ? "ensemble" : "none"
    for r in rows
        if linear
            σ = [get(sigma, Symbol(n), 0.0) for n in r["theta"]]
            dW = numbers([d[1] for d in r["dy_dlntheta"]])
            sW = VVUQ.linear_sigma(dW, σ)
            i = r["info_dual"]
            good = get(i, "gate_converged", false) === true && get(r["info_float64"], "gate_converged", false) === true &&
                   something(get(i, "fm_jacobian_cond", Inf), Inf) < 1e4 && get(i, "stationary_sensitivity_converged", true) === true &&
                   isfinite(sW) && sW < 10 * abs(r["y_dual"][1])
            wr = r["y_dual"][1]
        else
            ms = get(members, r["slice_ms"], Any[])
            sW = length(ms) >= 3 ? std(Float64[m["y_float64"][1] for m in ms]) : NaN
            good = get(r["info_float64"], "gate_converged", false) === true
            wr = r["y_float64"][1]
        end
        rr = numbers(r["rho"])
        P = r["profiles"]
        pe = numbers(P["ne"]["exp"]) .* numbers(P["Te"]["exp"]) .* IMAS.mks.e
        fe = IMAS.trapz(rr, pe .* rr) / IMAS.trapz(rr, numbers(P["pressure_thermal"]["exp"]) .* rr)
        push!(t, r["time"]); push!(wexp, r["y_exp"][1]); push!(w, wr); push!(s, sW); push!(ok, good)
        push!(sexp, r["y_exp"][1] * measured_sigma(sig, fe))
    end
    return (; t, wexp, w, s, sexp, ok, rows, band, members)
end

"""
    load_time_dependent(dir, cfg)

A time-dependent simulation as time series: time, measured and predicted W_th [MJ], the linear 1 sigma from the dual
run, the spread of the ensemble where one was run, and the band that applies: the linear one where it is usable over
nearly the whole simulation (sigma below half of W_th), else the ensemble spread, else none. `modes` is the confinement
mode of the simulation (the measured transitions, or those the fuse29 predictor decided), `modes_measured` the measured
one.
"""
function load_time_dependent(dir::AbstractString, cfg::Settings)
    sigma = Dict(i.name => i.sigma for i in inputs_of(cfg))
    d = JSON.parsefile(joinpath(dir, "traces.json"))
    t = numbers(d["time"])
    w = numbers(d["float64"]["Wth"]) ./ 1e6
    wexp = numbers(d["experiment"]["Wth"]) ./ 1e6
    σ = [get(sigma, Symbol(n), 0.0) for n in d["theta"]]
    td = numbers(get(d, "time_dual", d["time"]))
    s_lin = fill(NaN, length(t))
    if haskey(d, "dlntheta") && length(td) > 1
        P = reduce(hcat, [numbers(p) for p in d["dlntheta"]["Wth"]])      # time in rows, inputs in columns
        s_lin = interp(td, VVUQ.linear_sigma(P, σ) ./ 1e6, clamp.(t, td[1], td[end]))
    end
    members = [JSON.parsefile(joinpath(dir, f)) for f in readdir(dir) if occursin(r"^traces_ens_\d+\.json$", f)]
    members = [m for m in members if length(m["time"]) == length(t)]
    s_ens = length(members) >= 3 ? vec(std(reduce(hcat, [numbers(m["float64"]["Wth"]) ./ 1e6 for m in members]); dims=2)) : fill(NaN, length(t))
    usable = isfinite.(s_lin) .& (s_lin ./ abs.(w) .< 0.5)
    band = mean(usable) > 0.95 ? "linear" : (length(members) >= 3 ? "ensemble" : "none")
    s = band == "linear" ? ifelse.(usable, s_lin, NaN) : band == "ensemble" ? s_ens : fill(NaN, length(t))
    sig = Dict(string(k) => v for (k, v) in sigma)
    fe = haskey(d, "experiment_electron_fraction") ? numbers(d["experiment_electron_fraction"]) : fill(0.5, length(t))
    sexp = wexp .* measured_sigma.(Ref(sig), fe)
    modes_measured = sort([(parse(Float64, k), String(v)) for (k, v) in d["mode_transitions"]])
    sim = get(d, "simulated_modes", nothing)
    modes = sim === nothing ? modes_measured : [(Float64(x[1]), String(x[2])) for x in sim]
    return (; t, wexp, w, s, sexp, s_lin, s_ens, band, n_members=length(members), modes, modes_measured, data=d, members)
end

"""
    phase_metrics(t, w, wexp, s, lo, hi; valid)

Over the times `lo <= t < hi`: number of points, mean relative error of W_th [%], mean 1 sigma [% of the prediction]
and mean deviation from the measurement in sigma. Points that are not `valid` or have no band are left out.
"""
function phase_metrics(t, w, wexp, s, lo, hi; valid=trues(length(t)))
    m = valid .& (t .>= lo) .& (t .< hi) .& isfinite.(w) .& isfinite.(wexp)
    n = count(m)
    n == 0 && return (n=0, error=NaN, sigma=NaN, deviation=NaN)
    b = m .& isfinite.(s) .& (s .> 0)
    return (n=n, error=100 * mean(w[m] ./ wexp[m] .- 1), sigma=any(b) ? 100 * mean(s[b] ./ abs.(w[b])) : NaN,
        deviation=any(b) ? mean(VVUQ.deviation_in_sigma.(w[b], wexp[b], s[b])) : NaN)
end

verdict(z) = !isfinite(z) ? "no band" : abs(z) <= 1 ? "inside" : abs(z) <= 2 ? "marginal" : "outside"

function read_reference(file)
    ref = Dict{NTuple{4,String},Vector{Float64}}()
    isempty(file) && return ref
    lines = readlines(file)
    col = Dict(n => i for (i, n) in enumerate(split(lines[1], ',')))
    for l in lines[2:end]
        f = split(l, ',')
        ref[(f[col["mode"]], f[col["pedestal"]], f[col["model"]], f[col["phase"]])] = parse.(Float64, [f[col[c]] for c in ("wth_error_percent", "sigma_percent", "deviation_sigma")])
    end
    return ref
end

"""
    analyze_stage(slices, cfg)

Phase table of every simulation that is there (`analysis/<shot>/phase_metrics.csv` and `metrics.json`): mean error of
the thermal stored energy, mean 1 sigma from the inputs and mean deviation in sigma per phase of the discharge
(`phases`), printed next to the reference when one is given. FINN is judged from the start of the current flat-top. Figures and movies of the stored energy and the profiles with their bands.
Returns the analysis folder of the last discharge.
"""
function analyze_stage(slices, cfg::Settings)
    out = nothing
    reference = read_reference(cfg.reference)
    for s in slices
        shot = s.shot
        out = analysis_dir(cfg, shot)
        mkpath(out)
        records = Dict{String,Any}[]
        shot_phases = phases(cfg, shot)
        handoff = JSON.parsefile(discharge_file(cfg, shot))["ip_flat_top"][1]
        function add!(mode, pedestal, fidelity, series, valid, band)
            after_ramp_only(fidelity) && (valid = valid .& (series.t .>= handoff - 1e-9))
            for (phase, (lo, hi)) in shot_phases
                m = phase_metrics(series.t, series.w, series.wexp, series.s, lo, hi; valid)
                m.n == 0 && continue
                push!(records, Dict("shot" => shot, "mode" => mode, "pedestal" => pedestal, "model" => fidelity, "phase" => phase, "n" => m.n,
                    "wth_error_percent" => m.error, "sigma_percent" => m.sigma, "deviation_sigma" => m.deviation, "band" => band, "verdict" => verdict(m.deviation)))
            end
        end
        stationary = Dict{Tuple{String,String},Any}()
        dynamic = Dict{Tuple{String,String},Any}()
        for fidelity in cfg.fidelities
            for pedestal in cfg.pedestals
                dir = stationary_dir(cfg, shot, pedestal, fidelity)
                (isdir(dir) && any(f -> occursin(r"^slice_\d+\.json$", f), readdir(dir))) || continue
                d = load_stationary(dir, cfg)
                stationary[(pedestal, fidelity)] = d
                add!("stationary", pedestal, fidelity, d, d.ok, d.band)
            end
            for pedestal in time_dependent_pedestals(cfg)
                dir = time_dependent_dir(cfg, shot, pedestal, fidelity)
                isfile(joinpath(dir, "traces.json")) || continue
                d = load_time_dependent(dir, cfg)
                dynamic[(pedestal, fidelity)] = d
                add!("time_dependent", pedestal, fidelity, d, trues(length(d.t)), d.band)
            end
        end
        replayed = replay_summary(cfg, shot)
        if isempty(records)
            replayed || error("no results for shot $shot in $(joinpath(workdir(cfg), "results")): run the run stage")
            continue
        end

        num(x) = isfinite(x) ? @sprintf("%.2f", x) : "NaN"
        open(joinpath(out, "phase_metrics.csv"), "w") do io
            println(io, "shot,mode,pedestal,model,phase,n,wth_error_percent,sigma_percent,deviation_sigma,band,verdict")
            for r in records
                println(io, join((r["shot"], r["mode"], r["pedestal"], r["model"], r["phase"], r["n"], num(r["wth_error_percent"]), num(r["sigma_percent"]),
                        num(r["deviation_sigma"]), r["band"], r["verdict"]), ","))
            end
        end
        open(io -> JSON.print(io, [Dict(k => (v isa Float64 && !isfinite(v) ? nothing : v) for (k, v) in r) for r in records], 2), joinpath(out, "metrics.json"), "w")

        println("\nshot $shot: thermal stored energy against experiment, by phase")
        @printf("%-15s %-9s %-7s %-13s %4s %9s %8s %10s  %-9s %s\n", "mode", "pedestal", "model", "phase", "n", "error %", "1σ %", "dev. [σ]", "band", "verdict")
        for r in records
            @printf("%-15s %-9s %-7s %-13s %4d %+9.1f %8.1f %+10.2f  %-9s %s\n", r["mode"], r["pedestal"], r["model"], r["phase"], r["n"], r["wth_error_percent"],
                r["sigma_percent"], r["deviation_sigma"], r["band"], r["verdict"])
            ref = get(reference, (r["mode"], r["pedestal"], r["model"], r["phase"]), nothing)
            ref === nothing || @printf("%-49s %4s %+9.1f %8.1f %+10.2f\n", "    reference", "", ref...)
        end
        try
            make_figures(out, shot, stationary, dynamic, cfg)
        catch e
            isa(e, InterruptException) && rethrow(e)
            println("figures failed: ", VVUQ.oneline(e))
        end
        println("\nanalysis written to $out")
    end
    return out
end
