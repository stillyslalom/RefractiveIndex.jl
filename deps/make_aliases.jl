# Detect renamed pages between two refractiveindex.info database releases and update
# `src/aliases.jl`:
#
#     julia --project=. deps/make_aliases.jl OLD/database NEW/database [src/aliases.jl]
#
# `OLD/database` and `NEW/database` are the `database/` directories (containing
# `catalog-nk.yml` and `data/`) of the previous and new releases. Each `(shelf, book, page)`
# removed in `NEW` is matched against `NEW` entries with identical numerical `DATA` and
# matching `REFERENCES` (comparing normalized alphanumeric text or DOIs to accommodate
# HTML-to-Markdown reformatting). Ties are broken in favor of newly added pages, then pages
# within the same shelf/book.
#
# Existing entries in `RI.PAGE_ALIASES` are carried forward (updating transitive renames and
# dropping entries whose targets were deleted). Unmatched removals are printed to `stderr`
# for manual inspection.

using RefractiveIndex
using YAML

const RI = RefractiveIndex

length(ARGS) in (2, 3) || error("usage: julia --project=. deps/make_aliases.jl OLD/database NEW/database [OUTPUT]")
const OLD_ROOT, NEW_ROOT = ARGS[1], ARGS[2]
const OUTPUT = get(ARGS, 3, nothing)

const Key = NTuple{3, String}
const old = RI.read_catalog(joinpath(OLD_ROOT, "catalog-nk.yml"))
const new = RI.read_catalog(joinpath(NEW_ROOT, "catalog-nk.yml"))

# Parse whitespace-separated tokens, normalizing numeric literals (e.g. 1E-5 == 1.0e-05)
tokens(s) = Any[something(tryparse(Float64, t), String(t)) for t in split(string(s))]

# Canonicalize a DATA block for order-independent comparison of fields within each entry
function data_fingerprint(yaml)
    entries = something(get(yaml, "DATA", nothing), [])
    return [sort!([string(k) => tokens(v) for (k, v) in entry if v !== nothing]; by=first) for entry in entries]
end

# Strip links/markup from REFERENCES to lowercase alphanumeric text, and extract any DOIs
function reference_fingerprint(yaml)
    s = string(something(get(yaml, "REFERENCES", nothing), ""))
    dois = Set(lowercase(rstrip(m.match, ('.', ','))) for m in eachmatch(r"10\.\d{4,9}/[^\s\"<>)\]]+", s))
    s = replace(s, r"\]\([^)]*\)" => "]", r"<[^>]*>" => " ", r"&#?\w+;" => " ")
    return (text = lowercase(filter(c -> isletter(c) || isnumeric(c), s)), dois = dois)
end

same_references(a, b) = a.text == b.text || (!isempty(a.dois) && a.dois == b.dois)

function fingerprint(root, catalog, key)
    path = joinpath(root, "data", catalog[key].path)
    isfile(path) || return nothing
    # Suppress YAML.jl error logs on upstream files with duplicate keys
    yaml = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        YAML.load_file(path; dicttype=Dict{String, Any})
    end
    return (data = data_fingerprint(yaml), references = reference_fingerprint(yaml))
end

const removed = sort!([k for k in keys(old) if !haskey(new, k)])
const added = Set(k for k in keys(new) if !haskey(old, k))

# Restrict candidate scan to newly added pages and books that had removals
books = Set(k[2] for k in removed)
candidates = sort!([k for k in keys(new) if k in added || k[2] in books])
println(stderr, "$(length(removed)) pages removed, $(length(added)) added; comparing with $(length(candidates)) pages")
by_data = Dict{Any, Vector{Key}}()
for k in candidates
    f = fingerprint(NEW_ROOT, new, k)
    f === nothing || push!(get!(by_data, f.data, Key[]), k)
end

renamed = Dict{Key, Key}()
unmatched = Pair{Key, String}[]
for k in removed
    f = fingerprint(OLD_ROOT, old, k)
    f === nothing && (push!(unmatched, k => "data file missing in OLD"); continue)
    same = get(by_data, f.data, Key[])
    isempty(same) && (push!(unmatched, k => "no page in NEW with matching data"); continue)
    refs = filter(c -> same_references(fingerprint(NEW_ROOT, new, c).references, f.references), same)
    isempty(refs) && (push!(unmatched, k => "matching data with different references: " * join(map(repr, same), ", ")); continue)
    for prefer in (c -> c in added, c -> c[1:2] == k[1:2], c -> c[2] == k[2])
        preferred = filter(prefer, refs)
        isempty(preferred) || (refs = preferred)
    end
    if length(refs) == 1
        renamed[k] = only(refs)
    else
        push!(unmatched, k => "multiple matches: " * join(map(repr, refs), ", "))
    end
end

# Report cases where multiple old pages were consolidated into one target page
for (target, sources) in Iterators.filter(p -> length(p[2]) > 1,
        Dict(t => [s for (s, u) in renamed if u == t] for t in unique(values(renamed))))
    println(stderr, "Note: ", join(map(repr, sort(sources)), ", "), " all map to ", repr(target))
end

# Carry forward existing aliases, updating chained renames and pruning deleted targets
table = Dict{Key, Key}()
for (from, to) in RI.PAGE_ALIASES
    if haskey(new, to)
        table[from] = to
    elseif haskey(renamed, to)
        table[from] = renamed[to]
    else
        println(stderr, "Dropped ", repr(from), " => ", repr(to), ": ", repr(to), " was removed")
    end
end
merge!(table, renamed)

version(root) = basename(dirname(abspath(root)))
io = IOBuffer()
print(io, """
    # Upstream page renames: old (shelf, book, page) => current (shelf, book, page).
    # When an old ID is absent from the active database and its replacement is present,
    # `RefractiveMaterial` loads the renamed page and emits a deprecation warning.
    # Regenerate with `deps/make_aliases.jl` when updating the bundled database.
    #
    # Last generated for $(version(OLD_ROOT)) -> $(version(NEW_ROOT)).
    const PAGE_ALIASES = Dict{NTuple{3, String}, NTuple{3, String}}(
    """)
for from in sort!(collect(keys(table)))
    println(io, "    ", repr(from), " => ", repr(table[from]), ",")
end
println(io, ")")
if OUTPUT === nothing
    print(String(take!(io)))
else
    write(OUTPUT, take!(io))
end

println(stderr, "$(length(renamed)) of $(length(removed)) removed pages matched; $(length(table)) entries in the table")
isempty(unmatched) || println(stderr, "Not matched:")
for (k, why) in unmatched
    println(stderr, "  ", repr(k), ": ", why)
end
