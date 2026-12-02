const SLICE_IDS = (:equilibrium, :core_profiles, :core_sources, :summary, :pulse_schedule, :nbi, :ec_launchers, :wall, :pf_active, :pf_passive)

# single-time copy of `dd` at time `t`, with the thermal stored energy of the profiles in `summary`
function single_time_dd(dd, t, shot, machine)
    dd1 = IMAS.dd()
    dd1.global_time = t
    for ids in SLICE_IDS
        IMAS.copy_timeslice!(getproperty(dd1, ids), getproperty(dd, ids), t, :constant; slice_pulse_schedule=true)
    end
    dd1.dataset_description.data_entry.pulse = shot
    dd1.dataset_description.data_entry.machine = machine
    wth = IMAS.energy_thermal(dd1.core_profiles.profiles_1d[])
    if ismissing(dd1.summary.global_quantities.energy_thermal, :value)
        dd1.summary.time = [t]
        dd1.summary.global_quantities.energy_thermal.value = [wth]
    end
    return dd1, wth
end
