"""
    Slice(device, shot, time_ms, mode)

One time slice of a validation list.
"""
struct Slice
    device::String
    shot::Int
    time_ms::Int
    mode::String
end

key(s::Slice) = "$(s.shot)_$(s.time_ms)"

"""
    lists_dir()

Folder with the frozen lists shipped with the package.
"""
lists_dir() = joinpath(pkgdir(@__MODULE__), "lists")

"""
    read_lists(files)

Read one or more list files. A list holds one slice per line, `device shot time_ms [mode]`; `#` starts a comment and
further columns are ignored. A slice that appears twice is kept once.
"""
function read_lists(files)
    slices = Slice[]
    for file in files, line in eachline(file)
        line = strip(first(split(line, '#')))
        isempty(line) && continue
        f = split(line)
        length(f) >= 3 || error("$file: expected `device shot time_ms [mode]`, got `$line`")
        push!(slices, Slice(f[1], parse(Int, f[2]), parse(Int, f[3]), length(f) >= 4 ? f[4] : "all"))
    end
    return unique(key, slices)
end
read_lists(file::AbstractString) = read_lists([file])
