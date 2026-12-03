const FONT = "Computer Modern"
const FIDELITY_LABEL = Dict("TGLFNN" => "TGLF-NN", "GKNN" => "GKNN", "FINN" => "FINN")
const FIDELITY_COLOR = Dict("TGLFNN" => :darkorange, "GKNN" => :royalblue, "FINN" => :seagreen)
const PANELS = (("Te", "Te [keV]", 1e-3), ("Ti", "Ti [keV]", 1e-3), ("ne", "ne [10^19 m^-3]", 1e-19), ("rot", "rotation [krad/s]", 1e-3))
const PEDESTAL_LABEL = Dict("none" => "measured pedestal (boundary at rho = 0.8)", "dynamic" => "predicted pedestal (EPED-NN / WPED, measured L-H times)",
    "fuse29" => "predicted pedestal and confinement mode (fuse29)")

band!(p, sp, x, y, s; color, label, lw=2, alpha=0.2) = plot!(p, x, y; subplot=sp, ribbon=s, fillalpha=alpha, color, lw, label)

# W_th(t) of the measurement (grey band) and of every model, with a cursor at `tc` when it is given
function wth_panel!(p, sp, series, tc=nothing; shade=nothing)
    first_series = first(values(series))
    if shade !== nothing
        edges = [[tm for (tm, _) in shade]; first_series.t[end]]
        for ((tm, mode), t1) in zip(shade, edges[2:end])
            mode == "H_mode" && vspan!(p, [tm, t1]; subplot=sp, color=:gray90, linecolor=:gray90, label=nothing)
        end
    end
    band!(p, sp, first_series.t, first_series.wexp, first_series.sexp; color=:black, label="experiment ± 1σ")
    for (fidelity, d) in sort(collect(series); by=first)
        keep = hasproperty(d, :ok) ? d.ok : trues(length(d.t))
        s = [isfinite(x) ? x : 0.0 for x in d.s[keep]]
        band!(p, sp, d.t[keep], d.w[keep], s; color=FIDELITY_COLOR[fidelity], label=FIDELITY_LABEL[fidelity] * " ± 1σ")
    end
    tc === nothing || vline!(p, [tc]; subplot=sp, color=:gray30, lw=1.5, label=nothing)
    plot!(p; subplot=sp, xlabel="time [s]", ylabel="W_th [MJ]", ylims=(0, Inf), legend=:topright)
end

function stationary_frame(series, pedestal, k)
    p = plot(; layout=@layout([grid(2, 2); a{0.25h}]), size=(1040, 760), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=2Plots.mm)
    ref = first(values(series))
    tc = ref.t[k]
    for (sp, (q, label, scale)) in enumerate(PANELS)
        drawn = false
        for (fidelity, d) in sort(collect(series); by=first)
            i = findfirst(r -> isapprox(r["time"], tc; atol=1e-6), d.rows)
            i === nothing && continue
            r = d.rows[i]
            rho = numbers(r["rho"])
            P = r["profiles"][q]
            σ = Dict(n => v for (n, v) in zip(r["theta"], r["sigma"]))
            if !drawn
                e = numbers(P["exp"]) .* scale
                band!(p, sp, rho, e, abs.(e) .* get(σ, q, 0.0); color=:black, label="experiment (fit)")
                drawn = true
            end
            y = numbers(get(P, "dual", P["float64"])) .* scale
            if d.ok[i] && haskey(P, "dlntheta")
                s = sqrt.(sum((numbers(P["dlntheta"][j]) .* r["sigma"][j] .* scale) .^ 2 for j in eachindex(r["sigma"])))
                band!(p, sp, rho, y, s; color=FIDELITY_COLOR[fidelity], label=FIDELITY_LABEL[fidelity] * " ± 1σ")
            elseif d.ok[i]
                ys = [numbers(m["profiles"][q]["float64"]) .* scale for m in get(d.members, r["slice_ms"], Any[])]
                if length(ys) >= 3
                    band!(p, sp, rho, y, vec(std(reduce(hcat, ys); dims=2)); color=FIDELITY_COLOR[fidelity], label=FIDELITY_LABEL[fidelity] * " ± 1σ")
                else
                    plot!(p, rho, y; subplot=sp, color=FIDELITY_COLOR[fidelity], lw=2, label=FIDELITY_LABEL[fidelity])
                end
            else
                plot!(p, rho, y; subplot=sp, color=FIDELITY_COLOR[fidelity], ls=:dash, lw=1.5, label=FIDELITY_LABEL[fidelity] * " (not converged)")
            end
        end
        ymax = 1.2 * maximum(maximum(numbers(r["profiles"][q]["exp"])) for d in values(series) for r in d.rows) * scale
        plot!(p; subplot=sp, title=label, titlefontsize=10, xlabel="rho", xlims=(0, 1), ylims=(0, ymax), legend=:topright, legendfontsize=7)
    end
    wth_panel!(p, 5, series, tc)
    plot!(p; plot_title=@sprintf("Stationary solves, %s, t = %.2f s", PEDESTAL_LABEL[pedestal], tc), plot_titlefontsize=11)
    return p
end

function time_dependent_frame(series, pedestal, key)
    p = plot(; layout=@layout([grid(1, 3); a{0.42h}]), size=(1040, 688), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=3Plots.mm)
    ref = first(values(series))
    tc = parse(Float64, key)
    for (sp, (q, label, scale)) in enumerate(PANELS[1:3])
        E = get(get(ref.data, "profiles_experiment", Dict()), key, nothing)
        if E !== nothing
            e = numbers(E[q]["value"]) .* scale
            σq = get(Dict(zip(ref.data["theta"], ref.data["sigma"])), q, 0.0)
            band!(p, sp, numbers(E["rho"]), e, abs.(e) .* σq; color=:black, label="experiment (fit)")
        end
        for (fidelity, d) in sort(collect(series); by=first)
            profiles = get(d.data, "profiles_dual", d.data["profiles_float64"])
            haskey(profiles, key) || continue
            P = profiles[key]
            y = numbers(P[q]["value"]) .* scale
            s = zero(y)
            if d.band == "linear" && P[q]["dlntheta"] !== nothing
                s = sqrt.(sum((numbers(P[q]["dlntheta"][j]) .* d.data["sigma"][j] .* scale) .^ 2 for j in eachindex(d.data["sigma"])))
            elseif d.band == "ensemble"
                ys = [numbers(m["profiles_float64"][key][q]["value"]) .* scale for m in d.members if haskey(m["profiles_float64"], key)]
                length(ys) > 2 && (s = vec(std(reduce(hcat, ys); dims=2)))
            end
            band!(p, sp, numbers(P["rho"]), y, s; color=FIDELITY_COLOR[fidelity], label=FIDELITY_LABEL[fidelity] * (d.band == "none" ? "" : " ± 1σ"))
        end
        plot!(p; subplot=sp, title=label, titlefontsize=10, xlabel="rho", xlims=(0, 1), ylims=(0, Inf), legend=:topright, legendfontsize=7)
    end
    wth_panel!(p, 4, series, tc; shade=ref.modes)
    plot!(p; plot_title=@sprintf("Time-dependent simulation, %s, t = %.2f s (shaded: H-mode)", PEDESTAL_LABEL[pedestal], tc), plot_titlefontsize=11)
    return p
end

"""
    make_figures(out, shot, stationary, dynamic, cfg)

Stored energy against time with the uncertainty bands (`wth_*.png`) and movies of the profiles (`movie_*.gif`), for the
stationary solves of each pedestal option and for the time-dependent simulation. The figures show measured profiles:
they stay in the work folder.
"""
function make_figures(out, shot, stationary, all_dynamic, cfg::Settings)
    for pedestal in cfg.pedestals
        series = Dict(f => d for ((ped, f), d) in stationary if ped == pedestal)
        isempty(series) && continue
        p = plot(; size=(900, 380), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=4Plots.mm, title="Shot $shot: stationary solves, $(PEDESTAL_LABEL[pedestal])", titlefontsize=10)
        wth_panel!(p, 1, series)
        savefig(p, joinpath(out, "wth_stationary_$(pedestal).png"))
        n = length(first(values(series)).t)
        anim = Plots.Animation()
        for k in 1:n
            Plots.frame(anim, stationary_frame(series, pedestal, k))
        end
        gif(anim, joinpath(out, "movie_stationary_$(pedestal).gif"); fps=4, show_msg=false)
    end
    for pedestal in time_dependent_pedestals(cfg)
        dynamic = Dict(f => d for ((ped, f), d) in all_dynamic if ped == pedestal)
        isempty(dynamic) && continue
        ref = first(values(dynamic))
        p = plot(; size=(900, 380), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=4Plots.mm, title="Shot $shot: time-dependent simulation, $(PEDESTAL_LABEL[pedestal]) (shaded: H-mode)", titlefontsize=10)
        wth_panel!(p, 1, dynamic; shade=ref.modes)
        savefig(p, joinpath(out, "wth_time_dependent_$(pedestal).png"))
        keys_sorted = sort(collect(keys(get(ref.data, "profiles_dual", ref.data["profiles_float64"]))); by=k -> parse(Float64, k))
        anim = Plots.Animation()
        for key in keys_sorted
            Plots.frame(anim, time_dependent_frame(dynamic, pedestal, key))
        end
        gif(anim, joinpath(out, "movie_time_dependent_$(pedestal).gif"); fps=4, show_msg=false)
    end
    return nothing
end
