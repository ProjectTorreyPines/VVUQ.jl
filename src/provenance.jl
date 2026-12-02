function git_commit(dir)
    try
        return strip(read(pipeline(`git -C $dir rev-parse HEAD`; stderr=devnull), String))
    catch
        return ""
    end
end

"""
    package_versions(names)

Versions of the named packages among the loaded modules (`name => version`), for the run manifest.
"""
function package_versions(names)
    out = Dict{String,String}()
    for m in values(Base.loaded_modules)
        n = string(nameof(m))
        n in names || continue
        v = pkgversion(m)
        out[n] = v === nothing ? "unknown" : string(v)
    end
    return out
end

"""
    write_manifest(file; workflow, lists, stages, settings, outputs=String[], packages=Dict(), timings=Dict())

Write the record of one run: the workflow (name, version, repository commit), the lists with their checksums and
origins, the stages that ran with their wall-clock times, the settings, the package versions, and the output files with
their checksums. This file
is what `provenance/record_cmf.py` registers in the Common Metadata Framework.
"""
function write_manifest(file::AbstractString; workflow::AbstractDict, lists, stages, settings::AbstractDict, outputs=String[], packages=Dict{String,String}(),
    timings=Dict{String,Any}())
    entry(path) = Dict("path" => abspath(path), "sha256" => sha256_file(path))
    declared = get(workflow, "lists", Dict())
    origin_of(path) = something((get(e, "origin", "") for (_, e) in declared if basename(get(e, "file", "")) == basename(path))..., "")
    manifest = Dict(
        "workflow" => Dict("name" => get(workflow, "name", ""), "version" => get(workflow, "version", ""),
            "commit" => git_commit(get(workflow, "dir", pwd()))),
        "time" => string(Dates.now()),
        "lists" => [merge(entry(l), Dict("origin" => origin_of(l))) for l in lists],
        "stages" => collect(stages),
        "timings" => timings,
        "host" => Dict("name" => gethostname(), "cpu_threads" => Sys.CPU_THREADS),
        "settings" => settings,
        "packages" => packages,
        "outputs" => [entry(o) for o in outputs if isfile(o)])
    mkpath(dirname(abspath(file)))
    open(io -> JSON.print(io, manifest, 2), file, "w")
    return file
end
