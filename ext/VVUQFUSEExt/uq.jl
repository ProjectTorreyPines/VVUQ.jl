# Uncertain inputs as dimensionless scale factors with nominal value 1.

# multiply a stored field by `s`; fields that are empty or given by an expression are left alone
function scale_field!(node, field::Symbol, s)
    if IMAS.hasdata(node, field)
        setproperty!(node, field, getproperty(node, field) .* s)
    end
    return node
end

# scale every filled real-valued array/scalar leaf below `ids` (times excluded) for which `select(node, field)` is true
function scale_leaves!(ids, s; select=(node, field) -> true)
    IMAS._foreach_leaf(ids, ids) do node, _, field
        (field === :time || field === :rho_tor_norm) && return
        value = IMAS.getraw(node, field)
        (value isa Real || value isa AbstractArray{<:Real}) || return
        (value isa Integer || value isa AbstractArray{<:Integer}) && return
        select(node, field) || return
        setproperty!(node, field, value .* s)
    end
    return ids
end

# smallest fraction of the nominal impurity content that a scaled Zeff keeps
const ZEFF_FLOOR = 0.01
# a Zeff target times `s`, not below what `ZEFF_FLOOR` of the nominal impurity content gives
scaled_zeff(zeff, s) = max(1.0 + ZEFF_FLOOR * (zeff - 1.0), zeff * s)

"""
    scale_zeff!(cp1d, s)

Multiply Zeff by `s` at fixed ion charge density: the impurity densities are scaled by a common profile
`f(ρ)` and the main-ion density takes up the charge difference. With Zeff = Σ n Z² / Σ n Z over the
thermal ions, f = 1 + (s - 1) Σ n Z² / Σ_imp n Z (Z - Z_main). For `s = 1` nothing changes. A sampled factor
cannot ask for a negative impurity density: `f` is kept at `ZEFF_FLOOR` or above, so that a trace of the impurities
stays where the scaled Zeff would fall below that of the main ions alone (the transport models need every density
positive).
"""
function scale_zeff!(cp1d, s)
    ions = [ion for ion in cp1d.ion if !ismissing(ion, :density_thermal)]
    main = findfirst(IMAS.is_hydrogenic, ions)
    Z = [IMAS.avgZ(ion) for ion in ions]
    nZ2 = sum(ion.density_thermal .* Z[k] .^ 2 for (k, ion) in enumerate(ions))
    den = sum(ion.density_thermal .* Z[k] .* (Z[k] .- Z[main]) for (k, ion) in enumerate(ions) if k != main)
    f = max.(ZEFF_FLOOR, 1.0 .+ (s - 1.0) .* nZ2 ./ den)
    dcharge = sum(ion.density_thermal .* Z[k] .* (1.0 .- f) for (k, ion) in enumerate(ions) if k != main)
    for (k, ion) in enumerate(ions)
        if k == main
            ion.density_thermal = ion.density_thermal .+ dcharge ./ Z[main]
        else
            ion.density_thermal = ion.density_thermal .* f
        end
    end
    return cp1d
end

# Multiply the inputs selected by each key of `factors` by its value; absent keys are left at nominal. Works on all
# time slices present in the dd. The same function serves seeding (dual factors), finite differences and ensembles,
# so that all three perturb exactly the same thing.
function VVUQ.apply_theta!(dd::IMAS.DD, factors::AbstractDict{Symbol})
    f(name) = get(factors, name, nothing)

    for cp1d in dd.core_profiles.profiles_1d
        # Zeff first, while the densities are still nominal
        if f(:Zeff) !== nothing
            scale_zeff!(cp1d, f(:Zeff))
        end
        if f(:Te) !== nothing
            cp1d.electrons.temperature = cp1d.electrons.temperature .* f(:Te)
        end
        if f(:ne) !== nothing
            cp1d.electrons.density_thermal = cp1d.electrons.density_thermal .* f(:ne)
        end
        for ion in cp1d.ion
            if f(:Ti) !== nothing && !ismissing(ion, :temperature)
                ion.temperature = ion.temperature .* f(:Ti)
            end
            if f(:ne) !== nothing && !ismissing(ion, :density_thermal)
                ion.density_thermal = ion.density_thermal .* f(:ne)
            end
            if f(:rot) !== nothing && IMAS.hasdata(ion, :rotation_frequency_tor)
                ion.rotation_frequency_tor = ion.rotation_frequency_tor .* f(:rot)
            end
        end
        if f(:rot) !== nothing && IMAS.hasdata(cp1d, :rotation_frequency_tor_sonic)
            cp1d.rotation_frequency_tor_sonic = cp1d.rotation_frequency_tor_sonic .* f(:rot)
        end
    end

    # targets that the pedestal models read
    ped = dd.summary.local.pedestal
    dc = dd.pulse_schedule.density_control
    if f(:ne) !== nothing
        IMAS.hasdata(ped.n_e, :value) && (ped.n_e.value = ped.n_e.value .* f(:ne))
        for field in (:n_e_line, :n_e_pedestal)
            node = getproperty(dc, field)
            IMAS.hasdata(node, :reference) && (node.reference = node.reference .* f(:ne))
        end
    end
    if f(:Zeff) !== nothing
        IMAS.hasdata(ped.zeff, :value) && (ped.zeff.value = scaled_zeff.(ped.zeff.value, f(:Zeff)))
        for field in (:zeff, :zeff_pedestal)
            node = getproperty(dc, field)
            IMAS.hasdata(node, :reference) && (node.reference = scaled_zeff.(node.reference, f(:Zeff)))
        end
    end
    if f(:Te) !== nothing && IMAS.hasdata(ped.t_e, :value)
        ped.t_e.value = ped.t_e.value .* f(:Te)
    end
    if f(:Ti) !== nothing && IMAS.hasdata(ped.t_i_average, :value)
        ped.t_i_average.value = ped.t_i_average.value .* f(:Ti)
    end

    # equilibrium scalars: each is a consistent rescaling of the stored equilibrium, so that a workflow that keeps
    # the equilibrium and one that re-solves it start from the same perturbed state
    if f(:B0) !== nothing
        s = f(:B0)
        scale_field!(dd.equilibrium.vacuum_toroidal_field, :b0, s)
        scale_field!(dd.core_profiles.vacuum_toroidal_field, :b0, s)
        scale_field!(dd.pulse_schedule.tf.b_field_tor_vacuum_r, :reference, s)
        for eqt in dd.equilibrium.time_slice
            e1 = eqt.profiles_1d
            scale_field!(e1, :f, s)
            scale_field!(e1, :f_df_dpsi, s^2)
            scale_field!(e1, :phi, s)
            scale_field!(e1, :q, s)
            for e2 in eqt.profiles_2d
                scale_field!(e2, :b_field_tor, s)
                scale_field!(e2, :phi, s)
            end
        end
        for cp1d in dd.core_profiles.profiles_1d
            scale_field!(cp1d, :q, s)
        end
    end
    if f(:Ip) !== nothing
        s = f(:Ip)
        scale_field!(dd.pulse_schedule.flux_control.i_plasma, :reference, s)
        scale_field!(dd.core_profiles.global_quantities, :ip, s)
        for eqt in dd.equilibrium.time_slice
            e1 = eqt.profiles_1d
            for field in (:psi, :j_tor, :j_parallel, :dpsi_drho_tor)
                scale_field!(e1, field, s)
            end
            for field in (:dpressure_dpsi, :f_df_dpsi, :q)
                scale_field!(e1, field, 1 / s)
            end
            for field in (:ip, :psi_axis, :psi_boundary)
                scale_field!(eqt.global_quantities, field, s)
            end
            scale_field!(eqt.boundary, :psi, s)
            scale_field!(eqt.boundary_separatrix, :psi, s)
            for e2 in eqt.profiles_2d
                for field in (:psi, :j_tor, :b_field_r, :b_field_z)
                    scale_field!(e2, field, s)
                end
            end
        end
        for cp1d in dd.core_profiles.profiles_1d
            scale_field!(cp1d.grid, :psi, s)
            for field in (:j_tor, :j_total, :j_ohmic, :j_non_inductive, :j_bootstrap)
                scale_field!(cp1d, field, s)
            end
            scale_field!(cp1d, :q, 1 / s)
        end
        for coil in dd.pf_active.coil
            scale_field!(coil.current, :data, s)
        end
    end

    # auxiliary sources that are prescribed in core_sources (IMAS identifier index: 2 = NBI, 3 = EC)
    for (name, index) in ((:Pnb, 2), (:Pec, 3))
        f(name) === nothing && continue
        for source in dd.core_sources.source
            if source.identifier.index == index
                for cs1d in source.profiles_1d
                    scale_leaves!(cs1d, f(name); select=(node, field) -> !(node isa IMAS.core_sources__source___profiles_1d___grid) && !(field in (:z_n, :a, :z_ion, :atoms_n, :multiplicity)))
                end
            end
        end
    end
    # and the actuator powers that the source actors read, when present
    if f(:Pnb) !== nothing
        for unit in dd.pulse_schedule.nbi.unit
            IMAS.hasdata(unit.power, :reference) && (unit.power.reference = unit.power.reference .* f(:Pnb))
        end
        # the launched power itself: the pedestal predictors take the injected torque from it
        for unit in dd.nbi.unit
            scale_field!(unit.power_launched, :data, f(:Pnb))
        end
    end
    if f(:Pec) !== nothing
        for beam in dd.pulse_schedule.ec.beam
            IMAS.hasdata(beam.power_launched, :reference) && (beam.power_launched.reference = beam.power_launched.reference .* f(:Pec))
        end
        # the launched power itself: the pedestal predictors read it from here, not from the pulse schedule
        for beam in dd.ec_launchers.beam
            scale_field!(beam.power_launched, :data, f(:Pec))
        end
    end
    return dd
end

function VVUQ.seeded_dd(dd0::IMAS.DD{Float64}, names::Vector{Symbol})
    D = IMAS.InputsDual{length(names)}
    dd = IMAS.retype(D, dd0)
    VVUQ.apply_theta!(dd, Dict(name => IMAS.seed(D, k) for (k, name) in enumerate(names)))
    return dd
end
