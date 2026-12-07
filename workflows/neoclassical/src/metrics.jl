# Per-slice metrics of one neoclassical model and the comparison of two models. A row is a `Dict` with the keys of
# `COLUMNS`; the same rows are written to `slice_metrics.csv`, read back from a reference file and summarised.

at_rho(profile, rho) = profile[argmin(abs.(CoreTransport.RHO_ERR .- rho))]
finite_mean(v) = (w = [x for x in v if isfinite(x)]; isempty(w) ? NaN : mean(w))
finite_median(v) = (w = [x for x in v if isfinite(x)]; isempty(w) ? NaN : median(w))

"""
    slice_metrics(records, neoclassical, rho_end)

One row per record of `CoreTransport.load_records`, for the runs with the neoclassical model `neoclassical`:

  - `converged`: the convergence gate of the flux match
  - `mre_Te`, `mre_Ti`: mean relative error [%] of the predicted temperatures over rho <= `rho_end`
  - `Ti_ratio_<rho>`: predicted over measured ion temperature at the radii of `RHO_POINTS`
  - `Wth_ratio`: predicted over measured thermal stored energy
  - `Qi_neo`: neoclassical ion heat flux of the flux-matched state, mean over the flux-matching radii
  - `Qi_neo_share`: its share of the ion heat flux to be carried (the target), mean over those radii
"""
function slice_metrics(records, neoclassical::AbstractString, rho_end::Real)
    inside = CoreTransport.RHO_ERR .<= rho_end + 1e-6
    rows = Dict{String,Any}[]
    for r in records
        row = Dict{String,Any}("shot" => r.shot, "time_ms" => r.time_ms, "neoclassical" => String(neoclassical), "converged" => r.converged,
            "Wth_ratio" => r.wth / r.wth_exp)
        row["mre_Te"] = r.pe === nothing ? NaN : mean(r.pe.Te[inside])
        row["mre_Ti"] = r.pe === nothing ? NaN : mean(r.pe.Ti[inside])
        for rho in RHO_POINTS
            row[rho_name(rho)] = r.pe === nothing ? NaN : at_rho(r.pe.pred.Ti, rho) / at_rho(r.pe.exp.Ti, rho)
        end
        neo, target = Float64.(r.row["Qi_neoc"]), Float64.(r.row["Qi_target"])
        row["Qi_neo"] = mean(neo)
        row["Qi_neo_share"] = finite_mean(neo ./ target)
        push!(rows, row)
    end
    return rows
end

function write_slice_metrics(file, rows)
    cell(x) = x isa AbstractFloat ? @sprintf("%.6g", x) : string(x)
    open(file, "w") do io
        println(io, join(COLUMNS, ","))
        for r in rows
            println(io, join((cell(r[c]) for c in COLUMNS), ","))
        end
    end
    return file
end

function read_slice_metrics(file)
    lines = [l for l in readlines(file) if !isempty(strip(l)) && !startswith(l, "#")]
    names = String.(split(lines[1], ','))
    missing_columns = setdiff(COLUMNS, names)
    isempty(missing_columns) || error("$file lacks the column(s) $(join(missing_columns, ", "))")
    rows = Dict{String,Any}[]
    for l in lines[2:end]
        f = Dict(zip(names, String.(split(l, ','))))
        row = Dict{String,Any}("shot" => parse(Int, f["shot"]), "time_ms" => parse(Int, f["time_ms"]), "neoclassical" => f["neoclassical"],
            "converged" => f["converged"] == "true")
        for c in COLUMNS[5:end]
            row[c] = parse(Float64, f[c])
        end
        push!(rows, row)
    end
    return rows
end

slice_key(row) = "$(row["shot"])_$(row["time_ms"])"

"""
    summarize(rows, candidate, baseline)

Comparison of the neoclassical models `candidate` and `baseline` from the rows of [`slice_metrics`](@ref). Each model
is scored on the slices that are flux-matched with both (`n_common`), so that the two see the same plasmas: median of
the predicted over the measured ion temperature at the radii of `RHO_POINTS`, mean of the relative temperature errors,
median of the predicted over the measured stored energy and of the neoclassical share of the ion heat flux.
`Qi_neo_baseline_over_candidate` is the median over those slices of the ratio of the neoclassical ion heat fluxes.
"""
function summarize(rows, candidate::AbstractString, baseline::AbstractString)
    of(model) = Dict(slice_key(r) => r for r in rows if r["neoclassical"] == model)
    by = Dict(m => of(m) for m in (candidate, baseline))
    flux_matched(m) = Set(k for (k, r) in by[m] if r["converged"])
    common = sort!(collect(intersect(flux_matched(candidate), flux_matched(baseline))))
    out = Dict{String,Any}("candidate" => String(candidate), "baseline" => String(baseline), "n_common" => length(common), "common" => common, "models" => Dict{String,Any}())
    for m in (candidate, baseline)
        rs = [by[m][k] for k in common]
        d = Dict{String,Any}("n_run" => length(by[m]), "n_converged" => length(flux_matched(m)))
        for c in ("mre_Te", "mre_Ti")
            d[c] = finite_mean([r[c] for r in rs])
        end
        for c in (rho_name.(RHO_POINTS)..., "Wth_ratio", "Qi_neo_share")
            d[c] = finite_median([r[c] for r in rs])
        end
        out["models"][m] = d
    end
    out["Qi_neo_baseline_over_candidate"] = finite_median([by[baseline][k]["Qi_neo"] / by[candidate][k]["Qi_neo"] for k in common])
    return out
end

function print_summary(io::IO, s; title="")
    isempty(title) || println(io, title)
    @printf(io, "%-18s %4s %9s   %s   %7s %7s %7s %9s\n", "neoclassical", "ran", "converged", join((@sprintf("Ti/fit@%.1f", rho) for rho in RHO_POINTS), " "),
        "Ti err", "Te err", "Wth", "Qi share")
    for m in (s["candidate"], s["baseline"])
        d = s["models"][m]
        @printf(io, "%-18s %4d %9d   %s   %6.1f%% %6.1f%% %7.2f %8.0f%%\n", label_of(m), d["n_run"], d["n_converged"],
            join((@sprintf("%10.2f", d[rho_name(rho)]) for rho in RHO_POINTS), " "), d["mre_Ti"], d["mre_Te"], d["Wth_ratio"], 100 * d["Qi_neo_share"])
    end
    @printf(io, "scored on the %d slices flux-matched with both; neoclassical ion heat flux, %s over %s: %.2f (median)\n", s["n_common"],
        label_of(s["baseline"]), label_of(s["candidate"]), s["Qi_neo_baseline_over_candidate"])
    return nothing
end
