# Finds the pages of the refractiveindex.info database that were renamed between two copies
# of it, for the table of renamed pages in src/aliases.jl. Run it from the package folder
# when the included database moves to a new release:
#
#     julia --project=. deps/make_aliases.jl OLD/database NEW/database [src/aliases.jl]
#
# OLD is the release the package included until now, NEW the one it moves to (the
# `database/` folders, with catalog-nk.yml and data/). A page whose (shelf, book, page) is
# in OLD but not in NEW is matched to the page of NEW with the same data: the same DATA
# block (formula type, ranges, coefficients and tables, compared number by number) and the
# same REFERENCES (the same letters and digits, since the database changed them from HTML to
# Markdown, or else the same DOIs). Other fields (COMMENTS/NOTES, CONDITIONS, file names)
# may differ. Among several such pages, it prefers pages new in NEW, then pages of the same
# book.
#
# The table is written to the given file (or printed), with the entries already in
# src/aliases.jl: an entry whose target was itself renamed now points to the new id, and one
# whose target was removed is dropped. The pages that were removed without a match are
# listed on stderr; check them by hand.

using RefractiveIndex
using YAML

const RI = RefractiveIndex

length(ARGS) in (2, 3) || error("usage: julia --project=. deps/make_aliases.jl OLD/database NEW/database [OUTPUT]")
const OLD_ROOT, NEW_ROOT = ARGS[1], ARGS[2]
const OUTPUT = get(ARGS, 3, nothing)

const Key = NTuple{3, String}
const old = RI.read_catalog(joinpath(OLD_ROOT, "catalog-nk.yml"))
const new = RI.read_catalog(joinpath(NEW_ROOT, "catalog-nk.yml"))

# A whitespace-separated field as tokens, numbers parsed (so 1E-5 and 1.0e-05 are the same)
tokens(s) = Any[something(tryparse(Float64, t), String(t)) for t in split(string(s))]

# The DATA block: per entry, its fields as tokens, in a fixed order
function data_fingerprint(yaml)
    entries = something(get(yaml, "DATA", nothing), [])
    return [sort!([string(k) => tokens(v) for (k, v) in entry if v !== nothing]; by=first) for entry in entries]
end

# The REFERENCES text without link targets and markup, lowercase letters and digits only;
# and the DOIs in it
function reference_fingerprint(yaml)
    s = string(something(get(yaml, "REFERENCES", nothing), ""))
    dois = Set(lowercase(rstrip(m.match, ('.', ','))) for m in eachmatch(r"10\.\d{4,9}/[^\s\"<>)\]]+", s))
    s = replace(s, r"\]\([^)]*\)" => "]", r"<[^>]*>" => " ", r"&#?\w+;" => " ")
    return (text = lowercase(filter(c -> isletter(c) || isnumeric(c), s)), dois = dois)
end

# Same references: the same text up to markup, or the same DOIs (the database also edits the
# text of references, e.g. punctuation and author lists)
same_references(a, b) = a.text == b.text || (!isempty(a.dois) && a.dois == b.dois)

function fingerprint(root, catalog, key)
    path = joinpath(root, "data", catalog[key].path)
    isfile(path) || return nothing
    # Some data files have duplicate keys, which YAML.jl logs as errors
    yaml = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        YAML.load_file(path; dicttype=Dict{String, Any})
    end
    return (data = data_fingerprint(yaml), references = reference_fingerprint(yaml))
end

const removed = sort!([k for k in keys(old) if !haskey(new, k)])
const added = Set(k for k in keys(new) if !haskey(old, k))

# Pages of NEW to compare with: the new ones and those of the books that lost pages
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
    isempty(same) && (push!(unmatched, k => "no page of NEW with the same data"); continue)
    refs = filter(c -> same_references(fingerprint(NEW_ROOT, new, c).references, f.references), same)
    isempty(refs) && (push!(unmatched, k => "same data but other references: " * join(map(repr, same), ", ")); continue)
    for prefer in (c -> c in added, c -> c[1:2] == k[1:2], c -> c[2] == k[2])
        preferred = filter(prefer, refs)
        isempty(preferred) || (refs = preferred)
    end
    if length(refs) == 1
        renamed[k] = only(refs)
    else
        push!(unmatched, k => "several matches: " * join(map(repr, refs), ", "))
    end
end

# Two removed pages with the same target were merged into one page; note them
for (target, sources) in Iterators.filter(p -> length(p[2]) > 1,
        Dict(t => [s for (s, u) in renamed if u == t] for t in unique(values(renamed))))
    println(stderr, "Note: ", join(map(repr, sort(sources)), ", "), " all map to ", repr(target))
end

# The entries already in the table, updated for this change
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
    # Pages of the refractiveindex.info database that were renamed: old (shelf, book, page) =>
    # current. `RefractiveMaterial` loads the current page, with a deprecation warning, when
    # given an old id that is not in the database but whose current id is. Generate the
    # entries with `deps/make_aliases.jl` when the included database moves to a new release,
    # and merge them into this table (the script prints the whole table, old entries included).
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
