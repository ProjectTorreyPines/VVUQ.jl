# rows of a DataFrame written by JSON.jl (row-wise, or column-wise with or without a column index)
function load_rows(file)
    raw = JSON.parsefile(file; allownan=true)
    raw isa AbstractVector && return raw
    if haskey(raw, "columns")
        lookup = raw["colindex"]["lookup"]
        names = sort(collect(keys(lookup)); by=n -> lookup[n])
        return [Dict(n => raw["columns"][k][i] for (k, n) in enumerate(names)) for i in eachindex(raw["columns"][1])]
    end
    ks = collect(keys(raw))
    return [Dict(k => raw[k][i] for k in ks) for i in eachindex(raw[ks[1]])]
end

function channel_converged(row, ch; tol, floor)
    pred = Float64.(row["$(ch)_TGLF"]) .+ Float64.(row["$(ch)_neoc"])
    target = Float64.(row["$(ch)_target"])
    scored = target .> 0.0
    (any(scored) && all(isfinite, pred) && all(isfinite, target)) || return false
    miss = abs.(pred .- target)
    return all((miss.<=tol.*abs.(target))[scored] .| (miss.<=floor*maximum(abs.(target)))[scored])
end

"""
    converged(row; tol=0.3, floor=0.15)

Convergence gate of a flux-matched slice. `row` holds the radial arrays `Qe_TGLF`, `Qe_neoc`, `Qe_target` and the same
for `Qi`. The slice counts as flux-matched when, for the electron and the ion heat flux and at every radius with a
positive target,

    |Q_model + Q_neoclassical - Q_target| <= max(tol * |Q_target|, floor * max_rho |Q_target|).
"""
converged(row; tol=0.3, floor=0.15) = channel_converged(row, "Qe"; tol, floor) && channel_converged(row, "Qi"; tol, floor)
