# Figure of the comparison, from the records of the slices that are flux-matched with both models.

const FONT = "Computer Modern"
const BACKGROUND = "#f8f8f7"
const PANEL_STYLE = (framestyle=:axes, grid=true, gridalpha=0.12, tick_direction=:out, titlelocation=:left, titlefontsize=10, tickfontsize=8, guidefontsize=9,
    legendfontsize=7, foreground_color_legend=nothing, background_color_legend=nothing, background_color_inside=BACKGROUND)

quantile_band(columns, q) = [quantile(c, q) for c in columns]

"""
    comparison_figure(candidate, baseline, labels, rho_range, file)

`candidate` and `baseline` are the records of the same slices, in the same order. Left: mean and standard deviation of
the measured (fit) and the two predicted ion temperatures. Middle: predicted over measured ion temperature, median
and 16-84 % range. Right: neoclassical share of the ion heat flux at the flux-matching radii, median and 16-84 % range.
The flux-matching range `rho_range` is marked.
"""
function comparison_figure(candidate, baseline, labels, rho_range, file; title="")
    ENV["GKSwstype"] = "100"
    rho = collect(CoreTransport.RHO_ERR)
    p = plot(; layout=(1, 3), size=(1300, 430), fontfamily=FONT, left_margin=5Plots.mm, bottom_margin=6Plots.mm, top_margin=3Plots.mm, background_color=BACKGROUND)
    columns(profiles) = [[v[i] for v in profiles] for i in eachindex(rho)]
    # 1) ion temperature profiles
    fit = columns([r.pe.exp.Ti ./ 1e3 for r in candidate])
    plot!(p, rho, mean.(fit); subplot=1, ribbon=std.(fit), fillalpha=0.12, color=:black, lw=2, label="fit")
    for (recs, label, color) in zip((candidate, baseline), labels, MODEL_COLOR)
        y = columns([r.pe.pred.Ti ./ 1e3 for r in recs])
        plot!(p, rho, mean.(y); subplot=1, ribbon=std.(y), fillalpha=0.22, color, lw=2, label)
    end
    plot!(p; subplot=1, PANEL_STYLE..., title="ion temperature [keV], mean ± std", xlabel=raw"$\rho$", xlims=(0, 1), ylims=(0, Inf), legend=:topright)
    # 2) predicted over measured ion temperature
    hline!(p, [1.0]; subplot=2, color=:black, lw=1, label=nothing)
    top = 1.5
    for (recs, label, color) in zip((candidate, baseline), labels, MODEL_COLOR)
        y = columns([r.pe.pred.Ti ./ r.pe.exp.Ti for r in recs])
        med, lo, hi = median.(y), quantile_band(y, 0.16), quantile_band(y, 0.84)
        plot!(p, rho, med; subplot=2, ribbon=(med .- lo, hi .- med), fillalpha=0.22, color, lw=2, label)
        top = max(top, 1.05 * maximum(hi[rho .<= rho_range[2]]))
    end
    plot!(p; subplot=2, PANEL_STYLE..., title="predicted / fitted ion temperature", xlabel=raw"$\rho$", xlims=(0, 1), ylims=(0.5, top), legend=:topright)
    # 3) neoclassical share of the ion heat flux at the flux-matching radii
    for (recs, label, color) in zip((candidate, baseline), labels, MODEL_COLOR)
        x = Float64.(recs[1].row["rho"])
        share = [[Float64(r.row["Qi_neoc"][i]) / Float64(r.row["Qi_target"][i]) for r in recs] for i in eachindex(x)]
        share = [[v for v in c if isfinite(v)] for c in share]
        med, lo, hi = median.(share), quantile_band(share, 0.16), quantile_band(share, 0.84)
        plot!(p, x, med; subplot=3, ribbon=(med .- lo, hi .- med), fillalpha=0.22, color, lw=2, marker=:circle, ms=3, markerstrokewidth=0, label)
    end
    plot!(p; subplot=3, PANEL_STYLE..., title="neoclassical share of the ion heat flux", xlabel=raw"$\rho$", xlims=(0, 1), ylims=(0, Inf), legend=:topright)
    for sp in 1:3
        vline!(p, collect(rho_range); subplot=sp, color=:gray40, ls=:dot, lw=1, label=nothing)
    end
    isempty(title) || plot!(p; plot_title=title, plot_titlefontsize=10, plot_titlelocation=:left)
    savefig(p, file * ".png"); savefig(p, file * ".pdf")
    return file * ".png"
end
