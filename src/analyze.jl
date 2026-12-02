"""
    analyze_stage(slices, cfg)

Convergence gate, per-slice and summary error tables and figures, written to `workdir/analysis/<setup>/`. Returns that folder.
"""
function analyze_stage(slices, cfg::Settings)
    out = joinpath(workdir(cfg), "analysis", run_tag(cfg))
    mkpath(out)
    ENV["GKSwstype"] = "100"
    modes = unique(s.mode for s in slices)
    mode_of = Dict(key(s) => s.mode for s in slices)
    prepared = prepared_dir(cfg)
    n_prepared = Dict(m => count(s -> s.mode == m && isfile(joinpath(prepared, "ods_$(key(s)).json")), slices) for m in modes)
    inside = RHO_ERR .<= cfg.rho_end + 1e-6
    tol, floor = cfg.gate_tol, cfg.gate_floor

    records = []     # one per (fidelity, model, slice)
    for fidelity in cfg.fidelity, model in cfg.models
        file = joinpath(results_dir(cfg, fidelity), "data_frame_$(model).json")
        isfile(file) || (@warn "no results for $fidelity $model ($file)"; continue)
        for row in load_rows(file)
            shot, time_ms = round(Int, row["shot"]), round(Int, row["timef"])   # JSON may hand back floats
            k = "$(shot)_$(time_ms)"
            haskey(mode_of, k) || continue
            ok = converged(row; tol, floor)
            pe = try
                profile_errors(joinpath(prepared, "ods_$k.json"), joinpath(results_dir(cfg, fidelity), "ods_$k", "result_dd_$(model).json"))
            catch e
                @warn "profiles of $k ($fidelity $model): $(oneline(e))"
                nothing
            end
            push!(records, (; fidelity=String(fidelity), model=String(model), key=k, shot, time_ms, mode=mode_of[k],
                converged=ok, wth_exp=Float64(row["WTH_exp"]), wth=Float64(row["WTH"]), row, pe))
        end
    end
    isempty(records) && error("nothing to analyze in $(joinpath(workdir(cfg), "results"))")
    rmean(v) = mean(v[inside])
    re_wth(r) = 100 * abs(r.wth - r.wth_exp) / r.wth_exp

    # per-slice table
    reference = Dict{Tuple{String,String},Vector{Float64}}()
    if !isempty(cfg.reference)
        lines = readlines(cfg.reference)
        col = Dict(n => i for (i, n) in enumerate(split(lines[1], ',')))
        for l in lines[2:end]
            f = split(l, ',')
            reference[("$(f[col["shot"]])_$(f[col["time_ms"]])", f[col["model"]])] = parse.(Float64, [f[col[c]] for c in ("mre_Te", "mre_Ti", "mre_ne", "re_Wth")])
        end
    end
    open(joinpath(out, "slice_errors.csv"), "w") do io
        println(io, "shot,time_ms,mode,fidelity,model,converged,mre_Te,mre_Ti,mre_ne,re_Wth,Wth_exp,Wth_pred,ref_mre_Te,ref_mre_Ti,ref_mre_ne,ref_re_Wth")
        for r in records
            e = r.pe === nothing ? (NaN, NaN, NaN) : (rmean(r.pe.Te), rmean(r.pe.Ti), rmean(r.pe.ne))
            ref = get(reference, (r.key, r.fidelity), fill(NaN, 4))
            @printf(io, "%d,%d,%s,%s,%s,%s,%.3f,%.3f,%.3f,%.3f,%.6g,%.6g,%.3f,%.3f,%.3f,%.3f\n", r.shot, r.time_ms, r.mode, r.fidelity, r.model,
                r.converged, e..., re_wth(r), r.wth_exp, r.wth, ref...)
        end
    end

    # summary: errors over the converged slices only (an unconverged flux match keeps the input profiles)
    summary = []
    println("\nmode  fidelity model                           listed prepared ran converged   Te    Ti    ne   Wth  [mean relative error %, rho <= $(cfg.rho_end)]")
    for mode in modes, fidelity in unique(r.fidelity for r in records), model in unique(r.model for r in records)
        rs = [r for r in records if r.mode == mode && r.fidelity == fidelity && r.model == model]
        kept = [r for r in rs if r.converged && r.pe !== nothing]
        m(q) = isempty(kept) ? NaN : mean(rmean(getfield(r.pe, q)) for r in kept)
        wth = isempty(kept) ? NaN : mean(re_wth.(kept))
        ref = [reference[(r.key, fidelity)] for r in kept if haskey(reference, (r.key, fidelity))]
        rec = Dict("mode" => mode, "fidelity" => fidelity, "model" => model, "N_listed" => count(s -> s.mode == mode, slices),
            "N_prepared" => n_prepared[mode], "N_ran" => length(rs), "N_converged" => length(kept),
            "mre_Te" => m(:Te), "mre_Ti" => m(:Ti), "mre_ne" => m(:ne), "mre_Wth" => wth,
            "wth_ratio_median" => isempty(kept) ? NaN : median(r.wth / r.wth_exp for r in kept),
            "reference_on_same_slices" => isempty(ref) ? nothing : Dict(zip(("mre_Te", "mre_Ti", "mre_ne", "mre_Wth"), mean(ref))),
            "neoclassical" => cfg.neoclassical, "rho_end" => cfg.rho_end, "gate_tol" => tol, "gate_floor" => floor)
        push!(summary, rec)
        @printf("%-5s %-8s %-31s %6d %8d %3d %9d %5.1f %5.1f %5.1f %5.1f\n", mode, fidelity, model, rec["N_listed"], rec["N_prepared"], rec["N_ran"],
            rec["N_converged"], rec["mre_Te"], rec["mre_Ti"], rec["mre_ne"], rec["mre_Wth"])
        if !isempty(ref)
            @printf("%-46s reference, same %3d slices:      %5.1f %5.1f %5.1f %5.1f\n", "", length(ref), mean(ref)...)
        end
    end
    open(io -> JSON.print(io, summary, 2), joinpath(out, "metrics.json"), "w")

    # figures: one column per (fidelity, model), colours = modes
    runs = unique((r.fidelity, r.model) for r in records)
    colors = Dict(m => c for (m, c) in zip(modes, (:royalblue, :crimson, :seagreen, :darkorange)))
    panel_title(f, m) = "$f $m"
    # 1) flux-match convergence: predicted against target heat fluxes at every radius
    panels = []
    for (f, m) in runs, ch in ("Qe", "Qi")
        p = plot(; xscale=:log10, yscale=:log10, xlabel="$ch target [W/m²]", ylabel="$ch model + neoclassical [W/m²]", title=panel_title(f, m), titlefontsize=7, legend=:topleft)
        lo, hi = Inf, -Inf
        for mode in modes, (conv, alpha) in ((false, 0.15), (true, 0.7))
            x, y = Float64[], Float64[]
            for r in records
                (r.fidelity == f && r.model == m && r.mode == mode && r.converged == conv) || continue
                t = Float64.(r.row["$(ch)_target"])
                q = Float64.(r.row["$(ch)_TGLF"]) .+ Float64.(r.row["$(ch)_neoc"])
                good = (t .> 0) .& (q .> 0)
                append!(x, t[good]); append!(y, q[good])
            end
            isempty(x) && continue
            lo, hi = min(lo, minimum(x)), max(hi, maximum(x))
            scatter!(p, x, y; ms=2, msw=0, alpha, color=colors[mode], label=conv ? "$mode converged" : "$mode not converged")
        end
        isfinite(lo) && plot!(p, [lo, hi], [lo, hi]; color=:black, label="")
        push!(panels, p)
    end
    savefig(plot(panels...; layout=(length(runs), 2), size=(900, 420 * length(runs))), joinpath(out, "flux_convergence.png"))
    # 2) thermal stored energy
    panels = []
    for (f, m) in runs
        p = plot(; xlabel="W_th experiment [MJ]", ylabel="W_th flux-matched [MJ]", title=panel_title(f, m), titlefontsize=7, legend=:topleft, aspect_ratio=1)
        top = 0.0
        for mode in modes
            kept = [r for r in records if r.fidelity == f && r.model == m && r.mode == mode && r.converged]
            isempty(kept) && continue
            x, y = [r.wth_exp for r in kept] ./ 1e6, [r.wth for r in kept] ./ 1e6
            top = max(top, maximum(x), maximum(y))
            scatter!(p, x, y; ms=3, msw=0, alpha=0.7, color=colors[mode], label=@sprintf("%s  N=%d  MRE %.1f %%", mode, length(kept), mean(re_wth.(kept))))
        end
        plot!(p, [0, top], [0, top]; color=:black, label="")
        push!(panels, p)
    end
    savefig(plot(panels...; layout=(1, length(runs)), size=(480 * length(runs), 460)), joinpath(out, "wth.png"))
    # 3) mean relative error profiles
    panels = []
    for (f, m) in runs, q in (:Te, :Ti, :ne)
        p = plot(; xlabel="rho", ylabel="$q mean relative error [%]", title=panel_title(f, m), titlefontsize=7, xlims=(0, 1))
        for mode in modes
            kept = [r for r in records if r.fidelity == f && r.model == m && r.mode == mode && r.converged && r.pe !== nothing]
            isempty(kept) && continue
            plot!(p, RHO_ERR, mean(getfield(r.pe, q) for r in kept); lw=2, color=colors[mode], label="$mode (N=$(length(kept)))")
        end
        vline!(p, [cfg.rho_end]; color=:gray, ls=:dash, label="")
        push!(panels, p)
    end
    savefig(plot(panels...; layout=(length(runs), 3), size=(1200, 330 * length(runs))), joinpath(out, "profile_errors.png"))

    # 4) profiles in the style of the database studies: every converged slice per run, and the runs side by side
    device = first(slices).device
    several_models = length(unique(r.model for r in records)) > 1
    run_label(f, m) = get(FIDELITY_LABEL, f, f) * " " * model_label(m)
    for mode in modes
        for (f, m) in runs
            kept = [r for r in records if r.fidelity == f && r.model == m && r.mode == mode && r.converged && r.pe !== nothing]
            isempty(kept) && continue
            quad_profile_plot(kept, run_label(f, m), several_models ? model_label(m) : get(FIDELITY_LABEL, f, f), device, joinpath(out, "quad_profile_$(mode)mode_$(f)" * (several_models ? "_$m" : "")))
        end
        length(runs) in 2:4 || continue
        by_run = [Dict(r.key => r for r in records if r.fidelity == f && r.model == m && r.mode == mode && r.converged && r.pe !== nothing) for (f, m) in runs]
        common = sort(collect(reduce(intersect, keys.(by_run))))
        isempty(common) && continue
        labels = [several_models ? run_label(f, m) : get(FIDELITY_LABEL, f, f) for (f, m) in runs]
        title = "$(device_title(device)): $(length(common)) $(mode)-mode profiles" * (several_models ? "" : " predicted with $(model_label(runs[1][2]))")
        compare_profile_plot([(labels[i], [by_run[i][k] for k in common]) for i in eachindex(runs)], title, cfg.rho_end, joinpath(out, "compare_profiles_$(mode)mode"))
        open(joinpath(out, "compare_profiles_$(mode)mode.txt"), "w") do io
            println(io, "# $(length(common)) slices converged for every run; mean relative error [%] over rho <= $(cfg.rho_end): Te Ti ne")
            for (i, lab) in enumerate(labels)
                rs = [by_run[i][k] for k in common]
                @printf(io, "%-28s %6.1f %6.1f %6.1f\n", lab, (mean(rmean(getfield(r.pe, q)) for r in rs) for q in (:Te, :Ti, :ne))...)
            end
            foreach(k -> println(io, k), common)
        end
    end
    println("\nanalysis written to $out")
    return out
end
