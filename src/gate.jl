# rows of a table written by JSON.jl (row-wise, or column-wise with or without a column index)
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

"""
    stored_global_time(file)

The `global_time` written in a FUSE `dd` JSON file, or `nothing`. A file with several time slices is read back at its
last time, so the slice it was saved at has to be restored from this value.
"""
function stored_global_time(file::AbstractString)
    endswith(file, ".json") || return nothing
    m = match(r"\"global_time\"\s*:\s*([-+0-9.eE]+)", read(file, String))
    return m === nothing ? nothing : parse(Float64, m.captures[1])
end

function channel_converged(row, ch; tol, floor, rho_min)
    pred = Float64.(row["$(ch)_TGLF"]) .+ Float64.(row["$(ch)_neoc"])
    target = Float64.(row["$(ch)_target"])
    scored = target .> 0.0
    if rho_min > 0
        scored = scored .& (Float64.(row["rho"]) .>= rho_min - 1e-9)
    end
    (any(scored) && all(isfinite, pred[scored]) && all(isfinite, target)) || return false
    miss = abs.(pred .- target)
    return all((miss.<=tol.*abs.(target))[scored] .| (miss.<=floor*maximum(abs.(target)))[scored])
end

"""
    converged(row; tol=0.3, floor=0.15, rho_min=0.0)

Convergence gate of a flux-matched slice. `row` holds the radial arrays `Qe_TGLF`, `Qe_neoc`, `Qe_target` and the same
for `Qi` (and `rho` when `rho_min > 0`). The slice counts as flux-matched when, for the electron and the ion heat flux
and at every radius with `rho >= rho_min` and a positive target,

    |Q_model + Q_neoclassical - Q_target| <= max(tol * |Q_target|, floor * max_rho |Q_target|).
"""
function converged(row; tol=0.3, floor=0.15, rho_min=0.0)
    return channel_converged(row, "Qe"; tol, floor, rho_min) && channel_converged(row, "Qi"; tol, floor, rho_min)
end
