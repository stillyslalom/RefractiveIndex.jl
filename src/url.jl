# Decode a URL query component: `+` is a space, `%XX` is a byte. Catalog ids contain
# spaces (e.g. "C6H12_n - polymethylpentene") but no `+`.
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

# The query parameters of a URL as a Dict, decoded. The first occurrence of a key wins.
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

# The path of a URL without its leading and trailing slashes: "n2" for
# https://refractiveindex.info/n2?shelf=..., "" for https://refractiveindex.info/?shelf=...
function _url_path(url::AbstractString)
    s = first(split(url, ['?', '#']; limit=2))
    s = replace(s, r"^[A-Za-z][A-Za-z0-9+.-]*://" => "")
    i = findfirst('/', s)
    return i === nothing ? "" : String(strip(s[i:end], '/'))
end
