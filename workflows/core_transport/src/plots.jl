const RHO_ERR = 0.0:0.025:1.0

# relative error profiles [%] of the flux-matched result against the input, on RHO_ERR
function profile_errors(input_file, result_file)
    # a file holds one time slice (DIII-D) or the slice it was saved at among neighbours (MAST)
    function current(file)
        dd = IMAS.json2imas(file; show_warnings=false)
        length(dd.core_profiles.profiles_1d) == 1 && return dd.core_profiles.profiles_1d[1]
        return dd.core_profiles.profiles_1d[argmin(abs.(dd.core_profiles.time .- VVUQ.stored_global_time(file)))]
    end
    cp0 = current(input_file)
    cp1 = current(result_file)
    on(cp, y) = IMAS.interp1d(cp.grid.rho_tor_norm, y).(RHO_ERR)
    err(y0, y1) = abs.(y0 .- y1) ./ abs.(y0) .* 100
    # profiles themselves: experiment (exp) and flux-matched (pred); ne in 1e18 m^-3, w0 = |toroidal rotation frequency|
    prof(cp) = (Te=on(cp, cp.electrons.temperature), Ti=on(cp, cp.ion[1].temperature), ne=on(cp, cp.electrons.density) ./ 1e18,
        w0=abs.(on(cp, cp.rotation_frequency_tor_sonic)))
    e, m = prof(cp0), prof(cp1)
    return (Te=err(e.Te, m.Te), Ti=err(e.Ti, m.Ti), ne=err(e.ne, m.ne), exp=e, pred=m)
end

# ---- profile figures -------------------------------------------------------------------------------------------------
const FONT = "Computer Modern"
const FIDELITY_LABEL = Dict("TGLFNN" => "TGLF-NN", "GKNN" => "GKNN")
const PROFILE_YLABEL = (Te=raw"$T_e\ [\mathrm{eV}]$", Ti=raw"$T_i\ [\mathrm{eV}]$", ne=raw"$n_e\ [10^{18}\mathrm{m^{-3}}]$", w0=raw"$\omega_{0}\ [\mathrm{s^{-1}}]$")
model_label(model) = uppercase(replace(replace(model, "_withnegD" => " negD"), "_" => " "))
device_title(device) = uppercase(device) == "D3D" ? "DIII-D" : uppercase(device)
mean_std(data) = (mean(data), length(data) > 1 ? std(data) : zero(first(data)))

# predicted against experimental thermal stored energy as a 2D histogram in subplot `sp`
function wth_hist2d!(p, sp, x, y, label)
    valid = (x .> 0) .& isfinite.(x) .& isfinite.(y)
    x, y = x[valid], y[valid]
    n = length(x)
    mre = n == 0 ? NaN : round(100 * mean(abs.(y .- x) ./ x); digits=2)
    lo, hi = log10(min(minimum(x), minimum(y))), log10(max(maximum(x), maximum(y)))
    pad = max(0.06 * (hi - lo), 0.02)
    lo, hi = lo - pad, hi + pad
    bins = 10 .^ range(lo, hi; length=round(Int, (hi - lo) / 0.015) + 1)
    tk = Float64[]
    for st in (1.0, 0.5, 0.25)
        tk = collect(ceil(lo / st) * st:st:hi)
        length(tk) >= 2 && break
    end
    ticks = (10 .^ tk, [LaTeXStrings.latexstring("10^{", isinteger(t) ? string(Int(t)) : string(t), "}") for t in tk])
    lim = [bins[1], bins[end]]
    magma = cgrad(:magma; rev=true)
    histogram2d!(p, x, y; subplot=sp, xscale=:log10, yscale=:log10, bins=(bins, bins), xticks=ticks, yticks=ticks, cmin=1,
        color=cgrad([magma[i] for i in range(0.2, 1.0; length=100)]), colorbar=true, show_empty_bins=false, grid=false,
        xlabel=LaTeXStrings.latexstring(raw"W_\mathrm{th,exp}\ [\mathrm{J}]"), ylabel=LaTeXStrings.latexstring(raw"W_\mathrm{th,pred}\ [\mathrm{J}]"), xlim=lim, ylim=lim)
    plot!(p, lim, lim; subplot=sp, linestyle=:dash, color=:black, label=nothing)
    at(f) = lim[1] * (lim[2] / lim[1])^f
    for (k, lab) in enumerate((label, "N = $n", "MRE = $mre%"))
        annotate!(p, at(0.97), at(0.21 - 0.07 * (k - 1)), text(lab, :right, 9, FONT); subplot=sp)
    end
    plot!(p; subplot=sp, legend=false)
end

# every converged slice (experiment grey, prediction orange), their mean and 1-sigma band, and the stored energy
function quad_profile_plot(kept, label, short_label, device, file)
    p = plot(; layout=(2, 2), size=(780, 560), dpi=300, guidefontsize=14, tickfontsize=10, legendfontsize=9, fontfamily=FONT)
    for (sp, q) in enumerate((:Te, :Ti, :ne))
        for r in kept
            plot!(p, RHO_ERR, getfield(r.pe.exp, q); subplot=sp, color=:grey, lw=1.0, alpha=0.25, label="")
            plot!(p, RHO_ERR, getfield(r.pe.pred, q); subplot=sp, color=:orange, lw=1.0, alpha=0.25, label="")
        end
        e, se = mean_std([getfield(r.pe.exp, q) for r in kept])
        m, sm = mean_std([getfield(r.pe.pred, q) for r in kept])
        top = 1.05 * maximum(max(maximum(getfield(r.pe.exp, q)), maximum(getfield(r.pe.pred, q))) for r in kept)
        plot!(p, RHO_ERR, e; subplot=sp, ribbon=se, color=:black, lw=2, label=sp == 2 ? " $(device_title(device)) Experiment" : "", ylim=(0, top))
        plot!(p, RHO_ERR, m; subplot=sp, ribbon=sm, color=:darkorange, lw=2, label=sp == 2 ? " $label" : "")
        plot!(p; subplot=sp, xlabel=LaTeXStrings.latexstring(raw"\rho"), ylabel=LaTeXStrings.LaTeXString(getfield(PROFILE_YLABEL, q)))
    end
    wth_hist2d!(p, 4, [r.wth_exp for r in kept], [r.wth for r in kept], short_label)
    savefig(p, file * ".png"); savefig(p, file * ".pdf")
end

# mean and 1-sigma band of the experiment and of every series, on the slices that converged for all of them
function compare_profile_plot(series, title, rho_end, file)   # series = [(label, records in the same slice order)]
    styles = [(color=:darkorange, linestyle=:dashdot, marker=:circle), (color=:green, linestyle=:dash, marker=:utriangle),
        (color=:red, linestyle=:dot, marker=:star4), (color=:blue, linestyle=:dashdotdot, marker=:diamond)]
    marker_rho = collect(0.1:0.05:rho_end+1e-9)
    p = plot(; layout=(2, 2), size=(700, 520), dpi=300, tickfont=font(9, FONT), guidefont=font(14, FONT), legendfont=font(10, FONT),
        plot_title=title, plot_titlefont=font(10, FONT), fontfamily=FONT)
    for (sp, q) in enumerate((:Te, :Ti, :ne, :w0))
        top = 0.0
        function band!(data, label, color, linestyle, marker)
            avg, sd = mean_std(data)
            top = max(top, maximum(avg .+ sd))
            plot!(p, RHO_ERR, avg; subplot=sp, ribbon=sd, fillalpha=0.15, color, linestyle, lw=0.75, label=sp == 2 ? " $label" : "")
            scatter!(p, marker_rho, IMAS.interp1d(RHO_ERR, avg).(marker_rho); subplot=sp, color, markerstrokecolor=color, marker, markersize=2, label="")
        end
        band!([getfield(r.pe.exp, q) for r in series[1][2]], "Experiment", :black, :solid, :rect)
        for (i, (label, recs)) in enumerate(series)
            band!([getfield(r.pe.pred, q) for r in recs], label, styles[i].color, styles[i].linestyle, styles[i].marker)
        end
        plot!(p; subplot=sp, ylim=(0, 1.05 * top), xlabel=LaTeXStrings.latexstring(raw"\rho"), ylabel=LaTeXStrings.LaTeXString(getfield(PROFILE_YLABEL, q)))
    end
    savefig(p, file * ".png"); savefig(p, file * ".pdf")
end
