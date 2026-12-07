const FONT = "Computer Modern"
const FIDELITY_LABEL = Dict("TGLFNN" => "TGLF-NN", "GKNN" => "GKNN", "FINN" => "FINN")
const FIDELITY_COLOR = Dict("TGLFNN" => "#e2603a", "GKNN" => "#2f74d0", "FINN" => "#3a8f4f")
const PANELS = (("Te", raw"$T_e\ [\mathrm{keV}]\ \ \ \mathrm{versus}\ \rho$", 1e-3), ("Ti", raw"$T_i\ [\mathrm{keV}]\ \ \ \mathrm{versus}\ \rho$", 1e-3),
    ("ne", raw"$n_e\ [10^{19}\ \mathrm{m^{-3}}]\ \ \ \mathrm{versus}\ \rho$", 1e-19), ("rot", raw"$\mathrm{rotation\ [krad/s]}\ \ \ \mathrm{versus}\ \rho$", 1e-3))
const PEDESTAL_LABEL = Dict("none" => "measured pedestal (boundary at ρ = 0.8)", "dynamic" => "predicted pedestal (EPED-NN / WPED, measured L-H times)",
    "fuse29" => "predicted pedestal and confinement mode (fuse29)")
const MODE_LABEL = Dict("H_mode" => "H-mode", "L_mode" => "L-mode")
const BACKGROUND = "#f8f8f7"
# one look for every panel: axes on the left and below only, faint grid, legend without a box, title on the left
const PANEL_STYLE = (framestyle=:axes, grid=true, gridalpha=0.12, tick_direction=:out, titlelocation=:left, titlefontsize=10, tickfontsize=8, guidefontsize=9,
    legendfontsize=7, foreground_color_legend=nothing, background_color_legend=nothing, background_color_inside=BACKGROUND)

band!(p, sp, x, y, s; color, label, lw=2, alpha=0.22) = plot!(p, x, y; subplot=sp, ribbon=s, fillalpha=alpha, color, lw, label)
percent(x) = isinteger(100x) ? string(Int(100x)) : string(round(100x; digits=1))
# what the band of a model is: the linear propagation of the input uncertainties, or the spread of an ensemble of n
band_label(fidelity, kind, n=0) = FIDELITY_LABEL[fidelity] * (kind == "ensemble" && n > 0 ? " ± 1σ (ensemble of $n)" : kind == "none" ? "" : " ± 1σ")
members_of(d) = hasproperty(d, :n_members) ? d.n_members : d.members isa AbstractDict ? maximum(length, values(d.members); init=0) : length(d.members)
top_of(values) = (m = maximum(values; init=0.0); m > 0 ? 1.15 * m : 1.0)
# the series that covers the longest time: its measurement and time axis are drawn (FINN starts later than the others)
longest(series) = argmax(d -> d.t[end] - d.t[1], collect(values(series)))
# stored profiles of a time-dependent run at the time nearest to `tc`, or `nothing` when none is within `tol` seconds
function profiles_near(profiles, tc; tol=0.08)
    isempty(profiles) && return nothing
    k = argmin(k -> abs(parse(Float64, k) - tc), collect(keys(profiles)))
    return abs(parse(Float64, k) - tc) <= tol ? profiles[k] : nothing
end

# W_th(t) of the measurement (grey band) and of every model, with a cursor at `tc` when it is given
function wth_panel!(p, sp, series, tc=nothing; shade=nothing, title="thermal stored energy [MJ]")
    first_series = longest(series)
    if shade !== nothing
        edges = [[tm for (tm, _) in shade]; first_series.t[end]]
        for ((tm, mode), t1) in zip(shade, edges[2:end])
            mode == "H_mode" && vspan!(p, [tm, t1]; subplot=sp, color=:gray92, linecolor=:gray92, label=nothing)
        end
    end
    band!(p, sp, first_series.t, first_series.wexp, first_series.sexp; color=:black, label="experiment ± 1σ", lw=1.8, alpha=0.10)
    top = maximum(first_series.wexp .+ first_series.sexp)
    for (fidelity, d) in sort(collect(series); by=first)
        keep = hasproperty(d, :ok) ? d.ok : trues(length(d.t))
        s = [isfinite(x) ? x : 0.0 for x in d.s[keep]]
        kind = hasproperty(d, :band) ? d.band : "linear"
        band!(p, sp, d.t[keep], d.w[keep], s; color=FIDELITY_COLOR[fidelity], label=band_label(fidelity, kind, members_of(d)), lw=1.2, alpha=0.3)
        any(keep) && (top = max(top, maximum(d.w[keep] .+ s)))
    end
    tc === nothing || vline!(p, [tc]; subplot=sp, color=:gray25, lw=1.3, label=nothing)
    plot!(p; subplot=sp, PANEL_STYLE..., title, xlabel="time [s]", xlims=extrema(first_series.t), ylims=(0, 1.22 * top), legend=:topright, legend_columns=-1, legendfontsize=length(series) > 2 ? 6 : 7)
end

function stationary_frame(series, pedestal, k)
    p = plot(; layout=@layout([grid(2, 2); a{0.25h}]), size=(1040, 760), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=2Plots.mm, background_color=BACKGROUND)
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
                σq = get(σ, q, 0.0)
                band!(p, sp, rho, e, abs.(e) .* σq; color=:black, label="experiment (fit)" * (σq > 0 ? " ± $(percent(σq)) %" : ""), alpha=0.12)
                drawn = true
            end
            y = numbers(get(P, "dual", P["float64"])) .* scale
            if d.ok[i] && haskey(P, "dlntheta")
                s = sqrt.(sum((numbers(P["dlntheta"][j]) .* r["sigma"][j] .* scale) .^ 2 for j in eachindex(r["sigma"])))
                band!(p, sp, rho, y, s; color=FIDELITY_COLOR[fidelity], label=band_label(fidelity, "linear"))
            elseif d.ok[i]
                ys = [numbers(m["profiles"][q]["float64"]) .* scale for m in get(d.members, r["slice_ms"], Any[])]
                if length(ys) >= 3
                    band!(p, sp, rho, y, vec(std(reduce(hcat, ys); dims=2)); color=FIDELITY_COLOR[fidelity], label=band_label(fidelity, "ensemble", length(ys)))
                else
                    plot!(p, rho, y; subplot=sp, color=FIDELITY_COLOR[fidelity], lw=2, label=FIDELITY_LABEL[fidelity])
                end
            else
                plot!(p, rho, y; subplot=sp, color=FIDELITY_COLOR[fidelity], ls=:dash, lw=1.5, label=FIDELITY_LABEL[fidelity] * " (not converged)")
            end
        end
        ymax = 1.2 * maximum(maximum(numbers(r["profiles"][q]["exp"])) for d in values(series) for r in d.rows) * scale
        pedestal == "none" && vline!(p, [0.8]; subplot=sp, color=:gray25, ls=:dot, lw=1, label=nothing)
        plot!(p; subplot=sp, PANEL_STYLE..., title=label, xlims=(0, 1), ylims=(0, ymax), legend=:topright)
    end
    wth_panel!(p, 5, series, tc)
    plot!(p; plot_title=@sprintf("Stationary solves with input-uncertainty bands · %s · t = %.2f s", PEDESTAL_LABEL[pedestal], tc), plot_titlefontsize=10, plot_titlelocation=:left)
    return p
end

# upper axis limit of each profile panel of the time-dependent movie: the same in every frame
function time_dependent_tops(series)
    ref = longest(series)
    tops = Dict{String,Float64}()
    for (q, _, scale) in PANELS[1:3]
        vals = Float64[]
        for E in values(get(ref.data, "profiles_experiment", Dict()))
            push!(vals, maximum(numbers(E[q]["value"])) * scale)
        end
        for d in values(series), P in values(get(d.data, "profiles_dual", d.data["profiles_float64"]))
            push!(vals, maximum(numbers(P[q]["value"])) * scale)
        end
        tops[q] = top_of(vals)
    end
    return tops
end

function time_dependent_frame(series, pedestal, key, tops)
    p = plot(; layout=@layout([grid(1, 3); a{0.42h}]), size=(1040, 688), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=3Plots.mm, background_color=BACKGROUND)
    ref = longest(series)
    tc = parse(Float64, key)
    for (sp, (q, label, scale)) in enumerate(PANELS[1:3])
        E = get(get(ref.data, "profiles_experiment", Dict()), key, nothing)
        if E !== nothing
            e = numbers(E[q]["value"]) .* scale
            σq = get(Dict(zip(ref.data["theta"], ref.data["sigma"])), q, 0.0)
            band!(p, sp, numbers(E["rho"]), e, abs.(e) .* σq; color=:black, label="experiment (fit)" * (σq > 0 ? " ± $(percent(σq)) %" : ""), alpha=0.12)
        end
        for (fidelity, d) in sort(collect(series); by=first)
            P = profiles_near(get(d.data, "profiles_dual", d.data["profiles_float64"]), tc)
            P === nothing && continue
            y = numbers(P[q]["value"]) .* scale
            s = zero(y)
            if d.band == "linear" && P[q]["dlntheta"] !== nothing
                s = sqrt.(sum((numbers(P[q]["dlntheta"][j]) .* d.data["sigma"][j] .* scale) .^ 2 for j in eachindex(d.data["sigma"])))
            elseif d.band == "ensemble"
                ys = [numbers(M[q]["value"]) .* scale for M in (profiles_near(m["profiles_float64"], tc) for m in d.members) if M !== nothing]
                length(ys) > 2 && (s = vec(std(reduce(hcat, ys); dims=2)))
            end
            band!(p, sp, numbers(P["rho"]), y, s; color=FIDELITY_COLOR[fidelity], label=band_label(fidelity, d.band, d.n_members))
        end
        plot!(p; subplot=sp, PANEL_STYLE..., title=label, xlims=(0, 1), ylims=(0, tops[q]), legend=:topright)
    end
    wth_panel!(p, 4, series, tc; shade=ref.modes, title="thermal stored energy [MJ]   (shaded: H-mode)")
    i = findlast(m -> m[1] <= tc + 1e-9, ref.modes)
    mode = i === nothing ? "" : " · " * get(MODE_LABEL, ref.modes[i][2], replace(ref.modes[i][2], "_" => " "))
    models = join([FIDELITY_LABEL[f] for f in sort(collect(keys(series)))], ", ", " and ")
    plot!(p; plot_title=@sprintf("Time-dependent simulation · %s · %s · t = %.2f s%s", PEDESTAL_LABEL[pedestal], models, tc, mode),
        plot_titlefontsize=10, plot_titlelocation=:left)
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
        p = plot(; size=(900, 380), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=4Plots.mm, background_color=BACKGROUND)
        wth_panel!(p, 1, series; title="Shot $shot: thermal stored energy [MJ] · stationary solves · $(PEDESTAL_LABEL[pedestal])")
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
        ref = longest(dynamic)
        p = plot(; size=(900, 380), fontfamily=FONT, left_margin=4Plots.mm, bottom_margin=4Plots.mm, background_color=BACKGROUND)
        wth_panel!(p, 1, dynamic; shade=ref.modes, title="Shot $shot: thermal stored energy [MJ] · time-dependent simulation · $(PEDESTAL_LABEL[pedestal]) (shaded: H-mode)")
        savefig(p, joinpath(out, "wth_time_dependent_$(pedestal).png"))
        keys_sorted = sort(collect(keys(get(ref.data, "profiles_dual", ref.data["profiles_float64"]))); by=k -> parse(Float64, k))
        anim = Plots.Animation()
        tops = time_dependent_tops(dynamic)
        for key in keys_sorted
            Plots.frame(anim, time_dependent_frame(dynamic, pedestal, key, tops))
        end
        gif(anim, joinpath(out, "movie_time_dependent_$(pedestal).gif"); fps=4, show_msg=false)
    end
    return nothing
end
