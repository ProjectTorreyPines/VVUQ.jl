# Raw FAIR MAST data (devices/mast/build_mast_raw.py) -> FUSE dd.
# Not in the archive and therefore assumed: a flat Zeff with carbon as the only impurity, deuterium from
# quasi-neutrality, a pure deuterium beam, and the on-axis MAST beam geometry of FUSE.

nn(x) = x === nothing ? NaN : Float64(x)
vec1(x) = Float64[nn(v) for v in x]
mat(x) = permutedims(reduce(hcat, [vec1(r) for r in x]))    # [row][col] -> Matrix[row, col]

# EFIT psi(R,Z), p(psi), F(psi) from the archive (COCOS 3, psi in Wb/rad, array order [z, R]) -> dd.equilibrium (COCOS 11)
# and the limiter -> dd.wall. `zcrop` drops grid rows with |Z| > zcrop.
function mast_equilibrium!(dd, raw; zcrop::Float64=Inf)
    t0 = raw["equilibrium"]["time"]
    dd.global_time = t0
    slices = raw["equilibrium_slices"]
    c311 = -2pi    # COCOS 3 (decreasing outward for Ip > 0, per radian) -> COCOS 11 (Wb, increasing outward)
    for s in slices
        eqt = resize!(dd.equilibrium.time_slice, s["time"])
        R = vec1(s["r"]); Z = vec1(s["z"]); kz = abs.(Z) .<= zcrop
        p2 = resize!(eqt.profiles_2d, 1)[1]
        p2.grid_type.index = 1
        p2.grid.dim1 = R
        p2.grid.dim2 = Z[kz]
        p2.psi = collect(transpose(mat(s["psi_zr"])))[:, kz] .* c311
        pa = s["psi_axis"] * c311; pb = s["psi_boundary"] * c311
        p1 = eqt.profiles_1d
        p1.psi = pa .+ vec1(s["psi_norm"]) .* (pb - pa)
        p1.pressure = vec1(s["pressure"])
        p1.f = vec1(s["f"])
        eqt.global_quantities.ip = s["ip"]
        eqt.global_quantities.psi_axis = pa
        eqt.global_quantities.psi_boundary = pb
        eqt.global_quantities.magnetic_axis.r = s["rmag"]
        eqt.global_quantities.magnetic_axis.z = s["zmag"]
        lr = vec1(s["lcfs_r"]); lz = vec1(s["lcfs_z"]); ok = isfinite.(lr) .& isfinite.(lz)
        eqt.boundary.outline.r = lr[ok]
        eqt.boundary.outline.z = lz[ok]
    end
    dd.equilibrium.time = Float64[s["time"] for s in slices]
    dd.equilibrium.vacuum_toroidal_field.r0 = raw["equilibrium"]["r0"]
    dd.equilibrium.vacuum_toroidal_field.b0 = Float64[s["b0"] for s in slices]

    d2d = resize!(dd.wall.description_2d, 1)[1]
    d2d.limiter.type.index = 0
    unit = resize!(d2d.limiter.unit, 1)[1]
    unit.outline.r = vec1(raw["wall"]["r"])
    unit.outline.z = vec1(raw["wall"]["z"])
    return dd
end

function setdata!(leaf, t, y, dy, ok)
    leaf.time = t[ok]
    leaf.data = y[ok]
    setproperty!(leaf, :data_σ, dy[ok])
    return leaf
end

function VVUQ.prepare_mast_slice(rawfile::AbstractString, outfile::AbstractString; zeff::Float64=1.5, beam_energy::Float64=65e3,
    rho_averaging::Float64=0.25, time_averaging::Float64=0.02)
    raw = JSON.parsefile(rawfile)
    shot = raw["shot"]
    info = Dict{String,Any}("shot" => shot, "zeff" => zeff)

    # 1. equilibrium. The full +-2 m map breaks the x-point finder and the crop that works depends on the shape, so try
    #    a list of crops and keep the first for which all slices trace.
    dd = IMAS.dd()
    for zcrop in (1.8, 1.7, 1.6, 1.9, 1.5, 1.4, 2.0, 1.3, Inf)
        dd = IMAS.dd()
        mast_equilibrium!(dd, raw; zcrop)
        try
            IMAS.flux_surfaces(dd.equilibrium, IMAS.first_wall(dd.wall)...)
            info["zcrop"] = zcrop
            break
        catch err
            isa(err, InterruptException) && rethrow()
            zcrop == Inf && rethrow()
        end
    end
    t0 = dd.global_time
    e = raw["equilibrium"]

    # 2. raw diagnostics
    ts = raw["thomson"]
    tts = vec1(ts["time"]); rts = vec1(ts["radius"])
    TE = mat(ts["te"]); DTE = mat(ts["te_error"]); NE = mat(ts["ne"]); DNE = mat(ts["ne_error"])
    for ic in eachindex(rts)
        isfinite(rts[ic]) || continue
        okt = isfinite.(TE[:, ic]) .& isfinite.(DTE[:, ic]) .& (TE[:, ic] .> 0) .& (DTE[:, ic] .> 0) .& (DTE[:, ic] .< TE[:, ic])
        okn = isfinite.(NE[:, ic]) .& isfinite.(DNE[:, ic]) .& (NE[:, ic] .> 0) .& (DNE[:, ic] .> 0) .& (DNE[:, ic] .< NE[:, ic])
        ok = okt .& okn
        sum(ok) >= 2 || continue
        ch = resize!(dd.thomson_scattering.channel, length(dd.thomson_scattering.channel) + 1)[end]
        ch.name = @sprintf("core_%03d", ic)
        ch.position.r = rts[ic]
        ch.position.z = ts["z"]
        setdata!(ch.t_e, tts, TE[:, ic], DTE[:, ic], ok)
        setdata!(ch.n_e, tts, NE[:, ic], DNE[:, ic], ok)
    end

    cx = raw["cxrs"]
    tcx = vec1(cx["time"]); rcx = vec1(cx["radius"])
    TI = mat(cx["ti"]); DTI = mat(cx["ti_error"]); VT = mat(cx["v_tor"]); DVT = mat(cx["v_tor_error"])
    # fully stripped carbon: Zeff = 1 + Z (Z - 1) nC / ne. The fitter is fed the fraction for a nominal Zeff of 1.5
    # (very small fractions break its CXRS time averaging); the requested Zeff is imposed after the fit.
    nC_over_ne = (1.5 - 1.0) / 30.0
    for ic in eachindex(rcx)
        isfinite(rcx[ic]) || continue
        ok = isfinite.(TI[:, ic]) .& isfinite.(DTI[:, ic]) .& (TI[:, ic] .> 0) .& (TI[:, ic] .< 2e4) .& (DTI[:, ic] .> 0) .& (DTI[:, ic] .< TI[:, ic]) .&
             isfinite.(VT[:, ic]) .& isfinite.(DVT[:, ic]) .& (abs.(VT[:, ic]) .< 1e6) .& (DVT[:, ic] .> 0) .& (DVT[:, ic] .< 1e5)
        sum(ok) >= 2 || continue
        ch = resize!(dd.charge_exchange.channel, length(dd.charge_exchange.channel) + 1)[end]
        ch.name = @sprintf("ss_%03d", ic)
        ch.position.r.time = copy(tcx); ch.position.r.data = fill(rcx[ic], length(tcx))
        # exactly 0.0 here is turned into NaN by the fitter's outlier removal, so use the Thomson laser height
        # (1.5 cm above the midplane; immaterial for the mapping). The nanometre offset per channel keeps the heights
        # of two channels from being equal: the fitter's time averaging keys a dictionary on these records, which
        # compare by content, and can then leave one of two equal records with its old time base.
        ch.position.z.time = copy(tcx); ch.position.z.data = fill(Float64(ts["z"]) + 1e-9 * ic, length(tcx))
        ion = resize!(ch.ion, 1)[1]
        setdata!(ion.t_i, tcx, TI[:, ic], DTI[:, ic], ok)
        setdata!(ion.velocity_tor, tcx, VT[:, ic], DVT[:, ic], ok)
        ion.n_i_over_n_e.time = tcx[ok]
        # assumed impurity fraction; a +-1 % deterministic ripple is added because a perfectly constant signal has zero
        # variance, which makes the fitter's outlier removal flag every point
        ion.n_i_over_n_e.data = nC_over_ne .* (1.0 .+ 0.01 .* sin.(7.3 .* ic .+ 2.1 .* (1:sum(ok))))
        setproperty!(ion.n_i_over_n_e, :data_σ, fill(0.1 * nC_over_ne, sum(ok)))
    end

    # Edge CXRS filter: outside rho 0.85 some slices carry spurious hot points (Ti ~ 1 keV where Thomson Te < 100 eV),
    # which the fit follows. Drop edge channels with Ti > 3 Te (local Thomson median).
    _, _, RHO = IMAS.ρ_interpolant(dd.equilibrium.time_slice[])
    dte = IMAS.getdata(Val(:t_e), dd, t0, time_averaging)
    tev = IMAS.Measurements.value.(dte.data)
    te_at(ρ) = (m = isfinite.(dte.rho) .& (abs.(dte.rho .- ρ) .< 0.05); any(m) ? median(tev[m]) : NaN)
    dropped = 0
    for k in reverse(eachindex(dd.charge_exchange.channel))
        ch = dd.charge_exchange.channel[k]
        ρ = RHO(ch.position.r.data[1], ch.position.z.data[1])
        ti = median(ch.ion[1].t_i.data)
        if isfinite(ρ) && ρ > 0.85 && ti > 3 * te_at(ρ)
            popat!(dd.charge_exchange.channel, k)
            dropped += 1
        end
    end
    info["cxrs_edge_dropped"] = dropped

    # 3. profile fits
    _, act = FUSE.study_parameters(:TGLFdb)
    FUSE.ActorFitProfiles(dd, act; time_averaging, rho_averaging, time_basis_ids=:equilibrium, use_interferometer=false)
    for cp in dd.core_profiles.profiles_1d
        cp.ion[2].density_thermal = cp.electrons.density_thermal .* ((zeff - 1.0) / 30.0)     # impose the requested flat Zeff
        IMAS.enforce_quasi_neutrality!(cp, :D)
        cp.rotation_frequency_tor_sonic = IMAS.ωtor2sonic(cp)
        for ion in cp.ion
            IMAS.freeze!(ion, :rotation_frequency_tor)
        end
    end
    cp1d = dd.core_profiles.profiles_1d[]

    # 4. NBI hardware and sources
    for (name, b) in raw["nbi"]
        nbu = resize!(dd.nbi.unit, length(dd.nbi.unit) + 1)[end]
        nbu.name = uppercase(name)
        nbu.species.a = 2.0
        nbu.species.z_n = 1.0
        FUSE.add_beam_examples!(nbu, :mast_onaxis)               # geometry: R_tan 0.705 m, midplane, co-current
        nbu.beam_power_fraction.time = [t0]
        nbu.beam_power_fraction.data = reshape(vec1(b["power_fractions"]), 3, 1)   # measured full / half / third power
        tb = vec1(b["time"])
        if ismissing(dd.pulse_schedule.nbi, :time)
            dd.pulse_schedule.nbi.time = tb
        end
        @assert dd.pulse_schedule.nbi.time == tb
        ps = resize!(dd.pulse_schedule.nbi.unit, length(dd.nbi.unit))[end]
        ps.name = nbu.name
        ps.power.reference = replace(vec1(b["power"]), NaN => 0.0)       # the archive has no value while a beam is off
        ps.energy.reference = fill(Float64(get(b, "energy", beam_energy)), length(tb))   # per-beam energy when the raw file has it
        info["beam_energy_" * name] = Float64(get(b, "energy", beam_energy))
    end
    dd.pulse_schedule.tf.time = dd.equilibrium.time
    dd.pulse_schedule.tf.b_field_tor_vacuum_r.reference = dd.equilibrium.vacuum_toroidal_field.b0 .* dd.equilibrium.vacuum_toroidal_field.r0

    act.ActorSources.nb_model = :NBsimple
    act.ActorSources.ec_model = :none
    act.ActorSources.ic_model = :none
    act.ActorSources.lh_model = :none
    act.ActorSources.pellet_model = :none
    act.ActorSources.neutral_model = :none
    resize!(act.ActorSimpleNB.actuator, length(dd.nbi.unit))
    act.ActorSimpleNB.power_fractions = :beam_power_fraction
    FUSE.ActorSources(dd, act)

    # 5. bookkeeping and output
    dd.dataset_description.data_entry.pulse = shot
    dd.dataset_description.data_entry.machine = "MAST"
    dd.summary.time = [t0]
    dd.summary.local.pedestal.n_e.value = [IMAS.interp1d(cp1d.grid.rho_tor_norm, cp1d.electrons.density_thermal)(0.9)]
    dd.summary.local.pedestal.zeff.value = [IMAS.interp1d(cp1d.grid.rho_tor_norm, cp1d.zeff)(0.9)]
    wth_fit = IMAS.@ddtime(dd.summary.global_quantities.energy_thermal.value)
    dd.summary.global_quantities.energy_thermal.value = [wth_fit]
    info["time"] = t0
    info["wth_fit"] = wth_fit
    info["w_efit"] = nn(e["plasma_energy"])
    info["wth_fit_over_efit"] = wth_fit / nn(e["plasma_energy"])
    mkpath(dirname(outfile))
    IMAS.imas2json(dd, outfile)
    return info
end
