"""
    sha256_file(file)

Hexadecimal SHA-256 checksum of a file.
"""
sha256_file(file::AbstractString) = bytes2hex(open(SHA.sha256, file))

"""
    load_workflow(dir)

The `workflow.toml` of a workflow folder as a dictionary, with `"dir"` set to the folder.
"""
function load_workflow(dir::AbstractString)
    wf = TOML.parsefile(joinpath(dir, "workflow.toml"))
    wf["dir"] = abspath(dir)
    return wf
end

"""
    resolve_list(workflow, name; cache=mktempdir())

Path of the list `name` declared under `[lists.<name>]` in `workflow.toml` (keys `file`, `origin`, `sha256`).

The copy in the workflow folder is used by default. With the environment variable `VVUQ_LIST_SOURCE=origin` the list is
downloaded from its `origin` URL with the command in `VVUQ_ORIGIN_GET` (default `pelican object get`). In both cases
the checksum is compared with `sha256` when that is given, so a list cannot change unnoticed.

Lists that hold data with restricted access are not in the repository: they come from the origin, or from a copy placed
at `file` in the workflow folder.
"""
resolve_list(workflow::AbstractDict, name::AbstractString; cache::AbstractString=mktempdir()) = resolve_entry(workflow, "lists", "list", name; cache)

"""
    resolve_reference(workflow, name; cache=mktempdir())

Path of the reference results `name` declared under `[reference.<name>]` in `workflow.toml`, found and checked like a
list (see [`resolve_list`](@ref)).
"""
resolve_reference(workflow::AbstractDict, name::AbstractString; cache::AbstractString=mktempdir()) =
    resolve_entry(workflow, "reference", "reference file", name; cache)

function resolve_entry(workflow::AbstractDict, section::AbstractString, what::AbstractString, name::AbstractString; cache::AbstractString=mktempdir())
    haskey(get(workflow, section, Dict()), name) || error("workflow $(get(workflow, "name", "?")) declares no $what `$name`")
    entry = workflow[section][name]
    origin = get(entry, "origin", "")
    if get(ENV, "VVUQ_LIST_SOURCE", "local") == "origin"
        isempty(origin) && error("$what `$name` has no origin")
        file = joinpath(cache, basename(entry["file"]))
        run(`$(split(get(ENV, "VVUQ_ORIGIN_GET", "pelican object get"))) $origin $file`)
    else
        file = joinpath(workflow["dir"], entry["file"])
    end
    isfile(file) || error("$what `$name` not found at $file. It is not part of the repository: " *
                          (isempty(origin) ? "it is not published yet, ask the maintainers of the workflow for a copy and place it there" :
                           "run with VVUQ_LIST_SOURCE=origin to download it from $origin, or place a copy there"))
    expected = get(entry, "sha256", "")
    if !isempty(expected)
        got = sha256_file(file)
        got == expected || error("$what `$name` ($file) has checksum $got, workflow.toml expects $expected")
    end
    return file
end

"""
    resolve_declared(workflow, section, argument; cache=mktempdir())

File behind a command-line `argument` of a workflow, where `section` is `"lists"` or `"reference"`. A name or a file
name declared in that section of `workflow.toml` is resolved as [`resolve_list`](@ref) does (repository copy or FDP
origin, with the checksum check); this is how lists with restricted access, which are not in the repository, are
given. A path to an existing file is used as it is, checked against the declared checksum when a declared file has
that name. Anything else is an error.
"""
function resolve_declared(workflow::AbstractDict, section::AbstractString, argument::AbstractString; cache::AbstractString=mktempdir())
    what = section == "lists" ? "list" : "reference file"
    declared = get(workflow, section, Dict())
    names = sort!(collect(keys(declared)))
    k = findfirst(n -> n == argument || basename(get(declared[n], "file", "")) == basename(argument), names)
    name = k === nothing ? nothing : names[k]
    if isfile(argument)
        expected = name === nothing ? "" : get(declared[name], "sha256", "")
        isempty(expected) || sha256_file(argument) == expected ||
            error("$what $argument has checksum $(sha256_file(argument)), workflow.toml expects $expected for `$name`")
        return String(argument)
    end
    name === nothing && error("$what $argument not found, and workflow $(get(workflow, "name", "?")) declares none of that name")
    return resolve_entry(workflow, section, what, name; cache)
end

