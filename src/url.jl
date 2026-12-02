# Decode URL query components (`+` as space and `%XX` percent-encoding)
function _unescape_url(s::AbstractString)
    bytes = codeunits(replace(s, '+' => ' '))
    out = UInt8[]
    i = 1
    while i <= length(bytes)
        b = bytes[i]
        if b == UInt8('%') && i + 2 <= length(bytes)
            h = tryparse(UInt8, String(bytes[i+1:i+2]); base=16)
            if h !== nothing
                push!(out, h)
                i += 3
                continue
            end
        end
        push!(out, b)
        i += 1
    end
    return String(out)
end

# Parse URL query parameters into a Dict, retaining the first value for duplicate keys
function _query_params(url::AbstractString)
    parts = split(url, '?'; limit=2)
    params = Dict{String, String}()
    length(parts) == 2 || return params
    query = first(split(parts[2], '#'; limit=2))
    for kv in split(query, '&')
        k, v = occursin('=', kv) ? split(kv, '='; limit=2) : (kv, "")
        get!(params, _unescape_url(k), _unescape_url(v))
    end
    return params
end

# Extract URL path stripped of leading/trailing slashes (e.g. "n2" or "")
function _url_path(url::AbstractString)
    s = first(split(url, ['?', '#']; limit=2))
    s = replace(s, r"^[A-Za-z][A-Za-z0-9+.-]*://" => "")
    i = findfirst('/', s)
    return i === nothing ? "" : String(strip(s[i:end], '/'))
end
