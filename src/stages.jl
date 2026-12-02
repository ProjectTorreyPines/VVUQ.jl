status_file(workdir, stage, id) = joinpath(workdir, "status", "$(stage)_$(id).txt")

"""
    set_status(workdir, stage, id, text)

Record the outcome of one item of a stage in `workdir/status/<stage>_<id>.txt` and print it.
"""
function set_status(workdir, stage, id, text)
    mkpath(dirname(status_file(workdir, stage, id)))
    write(status_file(workdir, stage, id), text * "\n")
    println("[$stage] $id: $text")
    return text
end

oneline(e) = first(replace(sprint(showerror, e), '\n' => ' '), 300)

"""
    select_stages(requested, available)

Check the requested stage names against the stages a workflow has and return them in workflow order.
"""
function select_stages(requested, available)
    requested = String.(requested)
    for st in requested
        st in available || error("unknown stage $st; available: $(join(available, ", "))")
    end
    return [st for st in available if st in requested]
end
