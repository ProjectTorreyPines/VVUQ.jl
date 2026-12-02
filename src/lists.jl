"""
    Slice(device, shot, time_ms, mode[, extra])

One time slice of a validation list. `extra` holds the columns after the mode, as written in the list.
"""
struct Slice
    device::String
    shot::Int
    time_ms::Int
    mode::String
    extra::Tuple{Vararg{String}}
end
Slice(device, shot, time_ms, mode) = Slice(device, shot, time_ms, mode, ())

key(s::Slice) = "$(s.shot)_$(s.time_ms)"

"""
    extra_value(s::Slice, name, default)

Value of a `name=value` token among the extra columns of a slice, or `default`.
"""
function extra_value(s::Slice, name::AbstractString, default)
    for token in s.extra
        parts = split(token, "="; limit=2)
        length(parts) == 2 && parts[1] == name && return String(parts[2])
    end
    return default
end

"""
    read_lists(files)

Read one or more list files. A list holds one slice per line, `device shot time_ms [mode [extra ...]]`; `#` starts a
comment. A slice that appears twice is kept once.
"""
function read_lists(files)
    slices = Slice[]
    for file in files, line in eachline(file)
        line = strip(first(split(line, '#')))
        isempty(line) && continue
        f = split(line)
        length(f) >= 3 || error("$file: expected `device shot time_ms [mode]`, got `$line`")
        push!(slices, Slice(f[1], parse(Int, f[2]), parse(Int, f[3]), length(f) >= 4 ? f[4] : "all", Tuple(String.(f[5:end]))))
    end
    return unique(key, slices)
end
read_lists(file::AbstractString) = read_lists([file])

"""
    single_device(slices)

The device all slices belong to (upper case); an error if the lists mix devices.
"""
function single_device(slices)
    devices = sort(unique(uppercase(s.device) for s in slices))
    length(devices) == 1 || error("one run handles one device, the lists hold $(join(devices, ", ")): run them separately")
    return devices[1]
end
