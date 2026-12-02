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

The copy in the repository is used by default. With the environment variable `VVUQ_LIST_SOURCE=origin` the list is
downloaded from its `origin` URL with the command in `VVUQ_ORIGIN_GET` (default `pelican object get`). In both cases
the checksum is compared with `sha256` when that is given, so a list cannot change unnoticed.
"""
function resolve_list(workflow::AbstractDict, name::AbstractString; cache::AbstractString=mktempdir())
    haskey(get(workflow, "lists", Dict()), name) || error("workflow $(get(workflow, "name", "?")) declares no list `$name`")
    entry = workflow["lists"][name]
    if get(ENV, "VVUQ_LIST_SOURCE", "local") == "origin"
        origin = get(entry, "origin", "")
        isempty(origin) && error("list `$name` has no origin")
        file = joinpath(cache, basename(entry["file"]))
        run(`$(split(get(ENV, "VVUQ_ORIGIN_GET", "pelican object get"))) $origin $file`)
    else
        file = joinpath(workflow["dir"], entry["file"])
    end
    isfile(file) || error("list `$name` not found at $file")
    expected = get(entry, "sha256", "")
    if !isempty(expected)
        got = sha256_file(file)
        got == expected || error("list `$name` ($file) has checksum $got, workflow.toml expects $expected")
    end
    return file
end
