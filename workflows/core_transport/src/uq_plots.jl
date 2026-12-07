# Figures of the input-uncertainty bands. `rows` are the records of `analyze_uq`; `r.u` holds, on the grid `r.u["rho"]`,
# every profile q (Te, Ti, ne, rot) as measured (`q_input`) and as flux-matched (`q`) with the derivatives `dq_input`
# and `dq` with respect to the logarithm of each input.

const UQ_QUANTITIES = (:Te, :Ti, :ne, :rot)
const UQ_SCALE = (Te=1.0, Ti=1.0, ne=1e-18, rot=1.0)
const UQ_YLABEL = (Te=PROFILE_YLABEL.Te, Ti=PROFILE_YLABEL.Ti, ne=PROFILE_YLABEL.ne, rot=PROFILE_YLABEL.w0)
const UQ_STYLES = [(color=:darkorange, linestyle=:dashdot), (color=:green, linestyle=:dash), (color=:red, linestyle=:dot), (color=:blue, linestyle=:dashdotdot)]

values_of(r, q, suffix="") = abs.(Float64.(r.u[string(q)*suffix])) .* getfield(UQ_SCALE, q)
derivs_of(r, q, suffix="") = reduce(hcat, [Float64.(v) for v in r.u["d"*string(q)*suffix]]) .* getfield(UQ_SCALE, q) .* sign.(Float64.(r.u[string(q)*suffix]))
# 1 sigma of a profile, and of the ratio prediction / measurement (the inputs they share cancel)
sigma_profile(r, q, suffix="") = VVUQ.linear_sigma(derivs_of(r, q, suffix), r.sigmas)
function sigma_ratio(r, q)
    y, y0 = values_of(r, q), values_of(r, q, "_input")
    d = derivs_of(r, q) ./ y .- derivs_of(r, q, "_input") ./ y0
    return (y ./ y0) .* VVUQ.linear_sigma(d, r.sigmas)
end
rms(vs) = sqrt.(mean([v .^ 2 for v in vs]))
# Short name of a transport model for figure labels: saturation rule and training set ("SAT3 joint", "SAT3 MAST-U")
function short_model(model)
    sat = match(r"sat(\d)", model)
    set = occursin("d3d+mastu+nstx", model) ? "joint" : occursin("mastu", model) ? "MAST-U" : occursin("nstx", model) ? "NSTX" : occursin("d3d", model) ? "DIII-D" : ""
    (sat === nothing || isempty(set)) && return model_label(model)
    return "SAT$(sat.captures[1]) $set" * (occursin("negD", model) ? " negD" : "")
end
# Label of a run among `runs`: the fidelity alone where it says which run is meant, with the short model name otherwise
function uq_label(f, m, runs)
    name = get(FIDELITY_LABEL, f, f)
    return count(r -> r[1] == f, runs) > 1 ? name * " " * short_model(m) : length(unique(last.(runs))) > 1 && f != "GKNN" ? name * " " * short_model(m) : name
end

# One colour per run in the figures that show the runs side by side
const RUN_COLORS = ["#c8501e", "#1f5fa8", "#3a8f4f", "#7a4fa3"]

# predicted against measured thermal stored energy with 1 sigma error bars from the inputs on both axes; one panel and
# one colour per run, the same axes in every panel
function wth_uq_plot(rows, runs, file)
    sets = [(f, m, [r for r in rows if r.fidelity == f && r.model == m && r.converged]) for (f, m) in runs]
    sets = [s for s in sets if !isempty(s[3])]
    isempty(sets) && return
    top = 1.05 * maximum(max(r.wth_exp + r.sigma_exp, r.wth + r.sigma) for (_, _, kept) in sets for r in kept) / 1e3
    panels = []
    for (i, (f, m, kept)) in enumerate(sets)
        color = RUN_COLORS[mod1(i, length(RUN_COLORS))]
        x, y = [r.wth_exp for r in kept] ./ 1e3, [r.wth for r in kept] ./ 1e3
        ex, ey = [r.sigma_exp for r in kept] ./ 1e3, [r.sigma for r in kept] ./ 1e3
        ratio = VVUQ.ratio_statistics(y ./ x)
        p = plot(; xlabel="measured thermal energy [kJ]", ylabel="flux-matched thermal energy [kJ]",
            title=@sprintf("%s\n%d slices, median %.2f, rms %.0f %%", uq_label(f, m, runs), length(kept), ratio.median, ratio.rms_deviation),
            titlefontsize=10, titlelocation=:left, xlims=(0, top), ylims=(0, top), aspect_ratio=1, legend=false, fontfamily=FONT,
            guidefontsize=11, tickfontsize=10, grid=false, framestyle=:axes)
        plot!(p, [0, top], [0, 1.2 * top]; color=:grey60, lw=0.7, linestyle=:dash)
        plot!(p, [0, top], [0, 0.8 * top]; color=:grey60, lw=0.7, linestyle=:dash)
        plot!(p, [0, top], [0, top]; color=:black, lw=1)
        scatter!(p, x, y; xerror=ex, yerror=ey, ms=3, msw=0.4, markerstrokecolor=color, markerstrokealpha=0.45, color, alpha=0.9)
        i == 1 && annotate!(p, 0.04 * top, 0.93 * top, text(LaTeXStrings.latexstring(raw"\mathrm{bars:}\ 1\sigma\ \mathrm{from\ inputs}"), 9, :left))
        push!(panels, p)
    end
    fig = plot(panels...; layout=(1, length(panels)), size=(430 * length(panels), 450), dpi=300, left_margin=4Plots.mm, bottom_margin=4Plots.mm)
    savefig(fig, file * ".png"); savefig(fig, file * ".pdf")
end

# Mean profiles with the input bands (top) and prediction / measurement - 1 with the band of that ratio (bottom), on the
# slices that are flux-matched for every run. Shaded: typical 1 sigma of one slice from the inputs (rms over the slices);
# dotted: slice-to-slice spread of the measurement.
function compare_profile_uq_plot(by_run, labels, common, title, cfg, file)
    rho = Float64.(first(values(by_run[1])).u["rho"])
    marker_rho = collect(rho_transport(cfg))
    p = plot(; layout=Plots.grid(2, 4; heights=[0.62, 0.38]), size=(1300, 620), dpi=300, tickfont=font(9, FONT), guidefont=font(13, FONT), legendfont=font(9, FONT),
        plot_title=title, plot_titlefont=font(10, FONT), fontfamily=FONT, left_margin=5Plots.mm, bottom_margin=5Plots.mm)
    for (col, q) in enumerate(UQ_QUANTITIES)
        recs0 = [by_run[1][k] for k in common]
        e = mean([values_of(r, q, "_input") for r in recs0]); se = rms([sigma_profile(r, q, "_input") for r in recs0])
        spread = length(recs0) > 1 ? std([values_of(r, q, "_input") for r in recs0]) : zero(e)
        top = maximum(e .+ max.(se, spread))
        plot!(p, rho, e; subplot=col, ribbon=se, fillalpha=0.18, color=:black, lw=1.2, label=col == 2 ? " Experiment" : "")
        plot!(p, rho, e .+ spread; subplot=col, color=:black, lw=0.6, linestyle=:dot, label=col == 2 ? " slice-to-slice spread" : "")
        plot!(p, rho, max.(e .- spread, 0); subplot=col, color=:black, lw=0.6, linestyle=:dot, label="")
        for (i, lab) in enumerate(labels)
            recs = [by_run[i][k] for k in common]
            st = UQ_STYLES[mod1(i, length(UQ_STYLES))]
            m = mean([values_of(r, q) for r in recs]); sm = rms([sigma_profile(r, q) for r in recs])
            top = max(top, maximum(m .+ sm))
            plot!(p, rho, m; subplot=col, ribbon=sm, fillalpha=0.18, color=st.color, linestyle=st.linestyle, lw=1.2, label=col == 2 ? " $lab" : "")
            ratio = mean([values_of(r, q) ./ values_of(r, q, "_input") .- 1 for r in recs]); sr = rms([sigma_ratio(r, q) for r in recs])
            plot!(p, rho, 100 .* ratio; subplot=4 + col, ribbon=100 .* sr, fillalpha=0.18, color=st.color, linestyle=st.linestyle, lw=1.2, label="")
        end
        plot!(p; subplot=col, ylim=(0, 1.05 * top), ylabel=LaTeXStrings.LaTeXString(getfield(UQ_YLABEL, q)), xlim=(0, 1))
        hline!(p, [0.0]; subplot=4 + col, color=:black, lw=0.8, label="")
        vline!(p, [first(marker_rho), last(marker_rho)]; subplot=4 + col, color=:grey, lw=0.6, linestyle=:dash, label="")
        plot!(p; subplot=4 + col, xlabel=LaTeXStrings.latexstring(raw"\rho"), ylabel=col == 1 ? "pred. / exp. - 1 [%]" : "", guidefontsize=11, xlim=(0, 1), ylim=(-60, 60))
    end
    savefig(p, file * ".png"); savefig(p, file * ".pdf")
end

# one slice: measured profiles with error bars from the table, every model with its propagated band
function slice_uq_plot(recs, labels, title, file)
    rho = Float64.(recs[1].u["rho"])
    bars = 1:2:length(rho)
    p = plot(; layout=(2, 2), size=(760, 560), dpi=200, tickfont=font(9, FONT), guidefont=font(13, FONT), legendfont=font(9, FONT), plot_title=title,
        plot_titlefont=font(10, FONT), fontfamily=FONT)
    for (sp, q) in enumerate(UQ_QUANTITIES)
        e, se = values_of(recs[1], q, "_input"), sigma_profile(recs[1], q, "_input")
        top = maximum(e .+ se)
        scatter!(p, rho[bars], e[bars]; subplot=sp, yerror=se[bars], color=:black, markerstrokecolor=:black, ms=2.5, msw=0.6, label=sp == 2 ? " Experiment" : "")
        for (i, r) in enumerate(recs)
            st = UQ_STYLES[mod1(i, length(UQ_STYLES))]
            m, sm = values_of(r, q), sigma_profile(r, q)
            top = max(top, maximum(m .+ sm))
            plot!(p, rho, m; subplot=sp, ribbon=sm, fillalpha=0.2, color=st.color, linestyle=r.converged ? :solid : :dot, lw=1.5,
                label=sp == 2 ? " $(labels[i])" * (r.converged ? "" : " (not flux-matched)") : "")
        end
        plot!(p; subplot=sp, ylim=(0, 1.05 * top), xlim=(0, 1), xlabel=LaTeXStrings.latexstring(raw"\rho"), ylabel=LaTeXStrings.LaTeXString(getfield(UQ_YLABEL, q)))
    end
    savefig(p, file * ".png")
end

function uq_figures(rows, cfg::Settings, out)
    runs = unique((r.fidelity, r.model) for r in rows)
    labels = [uq_label(f, m, runs) for (f, m) in runs]
    device = device_title(cfg.device)
    for mode in unique(r.mode for r in rows)
        sub = [r for r in rows if r.mode == mode]
        tag = mode == "all" ? "" : "_$(mode)mode"
        wth_uq_plot(sub, runs, joinpath(out, "wth_uq$tag"))
        by_run = [Dict(r.key => r for r in sub if r.fidelity == f && r.model == m && r.converged) for (f, m) in runs]
        common = sort(collect(reduce(intersect, keys.(by_run))))
        if !isempty(common)
            title = "$device: $(length(common)) $(mode == "all" ? "" : "$(mode)-mode ")slices flux-matched by every model; shaded: 1 sigma of one slice from the input uncertainties"
            compare_profile_uq_plot(by_run, labels, common, title, cfg, joinpath(out, "compare_profiles_uq$tag"))
        end
    end
    mkpath(joinpath(out, "uq_slices"))
    for k in unique(r.key for r in rows)
        recs = [r for (f, m) in runs for r in rows if r.key == k && r.fidelity == f && r.model == m]
        labs = [uq_label(r.fidelity, r.model, runs) for r in recs]
        slice_uq_plot(recs, labs, "$device $(recs[1].shot), $(recs[1].time_ms) ms: 1 sigma from the input uncertainties", joinpath(out, "uq_slices", "uq_$k"))
    end
    return nothing
end
