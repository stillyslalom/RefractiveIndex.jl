const CatalogIndex = Dict{NTuple{3, String}, NamedTuple{(:name, :path), Tuple{String, String}}}

# The pages of a catalog file (catalog-nk.yml or catalog-n2.yml) by (shelf, book, page): their
# names and data file paths relative to `data/`. A page listed twice in a book keeps its
# first entry.
function read_catalog(file::AbstractString)
    index = CatalogIndex()
    for shelf in YAML.load_file(file; dicttype=Dict{String, Any})
        haskey(shelf, "DIVIDER") && continue
        for book in shelf["content"]
            haskey(book, "DIVIDER") && continue
            for page in book["content"]
                haskey(page, "DIVIDER") && continue
                key = (string(shelf["SHELF"]), string(book["BOOK"]), string(page["PAGE"]))
                get!(index, key, (name = string(page["name"]), path = string(page["data"])))
            end
        end
    end
    return index
end

# Ids with spaces as underscores. Most ids use underscores for spaces, a few contain spaces
# (e.g. the book "C6H12_n - polymethylpentene"); ids written either way find the page.
_underscored(s::AbstractString) = replace(s, ' ' => '_')
_underscored(key::NTuple{3, String}) = map(_underscored, key)

const NormalizedIndex = Dict{NTuple{3, String}, Vector{NTuple{3, String}}}

# The (shelf, book, page) keys of a catalog by their `_underscored` form. More than one key
# per entry if the catalog has ids that differ only in spaces and underscores.
function normalized_index(index::CatalogIndex)
    normalized = NormalizedIndex()
    for key in keys(index)
        push!(get!(Vector{NTuple{3, String}}, normalized, _underscored(key)), key)
    end
    foreach(sort!, values(normalized))
    return normalized
end

"""
    RefractiveIndex.Database(path)

A copy of the refractiveindex.info database. `path` is its `database/` folder, the one with
`catalog-nk.yml` and `data/`, e.g. in a clone of
[refractiveindex.info-database](https://github.com/polyanskiy/refractiveindex.info-database).
Pass it as `database=` to [`RefractiveMaterial`](@ref) to load pages from it instead of
from the copy included with the package ([`RefractiveIndex.default_database()`](@ref)).

`keys(db)` lists the `(shelf, book, page)` of all pages of the n,k catalog
(`catalog-nk.yml`), and `length(db)` counts them. The pages of the nonlinear refractive
index catalog (`catalog-n2.yml`), loaded with [`NonlinearMaterial`](@ref), are listed by
`keys(db.n2)`; a copy of the database without `catalog-n2.yml` has none.

# Examples
```julia-repl
julia> db = RefractiveIndex.Database("refractiveindex.info-database/database")
RefractiveIndex.Database("refractiveindex.info-database", 3586 pages)

julia> RefractiveMaterial("main", "Ar", "Peck-15C"; database=db)
```
"""
struct Database
    root::String         # the database/ folder
    version::String
    nk::CatalogIndex
    normalized::NormalizedIndex  # the keys of `nk` by their `_underscored` form
    n2::CatalogIndex             # the nonlinear index catalog (catalog-n2.yml), maybe empty
    normalized_n2::NormalizedIndex
end

Database(root::String, version::String, nk::CatalogIndex, n2::CatalogIndex=CatalogIndex()) =
    Database(root, version, nk, normalized_index(nk), n2, normalized_index(n2))

function Database(root::AbstractString; version::AbstractString=basename(dirname(abspath(root))))
    catalog = joinpath(root, "catalog-nk.yml")
    isfile(catalog) || throw(ArgumentError(
        "No catalog-nk.yml in $root. Pass the database/ folder of refractiveindex.info-database, " *
        "the folder with catalog-nk.yml and data/."))
    return Database(String(root), String(version), read_catalog(catalog), _read_n2_catalog(root))
end

# The n2 catalog of the database in folder `root`; empty if there is none (releases before
# the n2 database was added)
function _read_n2_catalog(root)
    catalog = joinpath(root, "catalog-n2.yml")
    return isfile(catalog) ? read_catalog(catalog) : CatalogIndex()
end

# The index of catalog `:nk` or `:n2` of `db`, and its keys by `_underscored` form
function _catalog(db::Database, catalog::Symbol)
    catalog === :nk && return db.nk, db.normalized
    catalog === :n2 && return db.n2, db.normalized_n2
    throw(ArgumentError("catalog must be :nk or :n2, got $(repr(catalog))"))
end

Base.keys(db::Database) = keys(db.nk)
Base.length(db::Database) = length(db.nk)
Base.show(io::IO, db::Database) = print(io, "RefractiveIndex.Database(", repr(db.version), ", ", length(db), " pages)")

# The database included with the package (an artifact). Its folder name, e.g.
# `refractiveindex.info-database-2026-05-24`, and its catalog are read when the package is
# precompiled. Its location is looked up at run time, so a moved depot or a system image
# still finds it.
#
# DB_VERSION is computed with `artifact_hash`/`artifact_path` rather than the `artifact"..."`
# macro, so that the macro's lookup code is first compiled in the precompile workload and
# cached (PrecompileTools does not cache code that was compiled before the workload ran).
const DB_VERSION = let dir = artifact_path(artifact_hash("refractiveindex.info", joinpath(@__DIR__, "..", "Artifacts.toml")))
    only(filter(d -> isdir(joinpath(dir, d)), readdir(dir)))
end
_default_root() = joinpath(artifact"refractiveindex.info", DB_VERSION, "database")
const DEFAULT_INDEX = CatalogIndex()
const DEFAULT_NORMALIZED = NormalizedIndex()
const DEFAULT_N2_INDEX = CatalogIndex()
const DEFAULT_N2_NORMALIZED = NormalizedIndex()
const DEFAULT_DATABASE = Ref{Database}()

# Filled in the precompile workload, so that the YAML code it compiles is cached with the
# package (PrecompileTools only caches code first compiled inside the workload); otherwise
# when the module is loaded.
function _load_default_index!()
    isempty(DEFAULT_INDEX) || return
    merge!(DEFAULT_INDEX, read_catalog(joinpath(_default_root(), "catalog-nk.yml")))
    merge!(DEFAULT_NORMALIZED, normalized_index(DEFAULT_INDEX))
    merge!(DEFAULT_N2_INDEX, _read_n2_catalog(_default_root()))
    merge!(DEFAULT_N2_NORMALIZED, normalized_index(DEFAULT_N2_INDEX))
    return
end

"""
    RefractiveIndex.default_database()

The copy of the refractiveindex.info database included with the package; its release is
`RefractiveIndex.DB_VERSION`.
"""
default_database() = DEFAULT_DATABASE[]

_set_default_database!() =
    (DEFAULT_DATABASE[] = Database(_default_root(), DB_VERSION, DEFAULT_INDEX, DEFAULT_NORMALIZED,
                                   DEFAULT_N2_INDEX, DEFAULT_N2_NORMALIZED))

## Looking up pages

# The catalog key of page `key` of `db`: `key` itself if the catalog has it; otherwise the
# key that matches it with spaces and underscores counted as the same; otherwise, for a
# renamed page (see `PAGE_ALIASES`), its current key if `db` has it, with a deprecation
# warning. Throws a `KeyError` if there is none, after logging similar pages if any.
# `catalog` is the catalog to look in: `:nk` (`RefractiveMaterial`) or `:n2`
# (`NonlinearMaterial`, called with no aliases: renamed n2 pages are not tracked).
function _resolve(db::Database, key::NTuple{3, String}, aliases=PAGE_ALIASES; catalog::Symbol=:nk)
    index, normalized = _catalog(db, catalog)
    what = catalog === :n2 ? "n2 page" : "page"
    haskey(index, key) && return key
    found = get(normalized, _underscored(key), nothing)
    if found !== nothing
        length(found) == 1 && return only(found)
        throw(ArgumentError(
            "$(repr(key)) matches more than one $what of $db when spaces and underscores are " *
            "counted as the same: $(join(map(repr, found), ", ")). Use one of them as written."))
    end
    new = _renamed(index, key, aliases)
    if new !== nothing
        loader = catalog === :n2 ? :NonlinearMaterial : :RefractiveMaterial
        Base.depwarn("Page $(repr(key)) of the refractiveindex.info database was renamed to " *
                     "$(repr(new)). The old id is deprecated; use $loader$(repr(new)).", loader)
        return new
    end
    # The id of a page of the other catalog, e.g. an n2 page given to RefractiveMaterial
    other, _ = _catalog(db, catalog === :n2 ? :nk : :n2)
    if haskey(other, key)
        @info "No $what $(repr(key)) in $db, but there is " * (catalog === :n2 ?
            "an n,k page with this id: load it with RefractiveMaterial." :
            "an n2 (nonlinear refractive index) page with this id: load it with NonlinearMaterial.")
        throw(KeyError(key))
    end
    similar = _similar_pages(db, key, aliases; catalog)
    isempty(similar) ||
        @info "No $what $(repr(key)) in $db. Similar pages:\n" * join(map(k -> "  " * repr(k), similar), "\n")
    throw(KeyError(key))
end

# The current key of renamed page `key` (written with spaces or underscores), if catalog
# `index` has it
function _renamed(index::CatalogIndex, key::NTuple{3, String}, aliases)
    new = get(aliases, key, nothing)
    if new === nothing
        normalized = _underscored(key)
        for (old, current) in aliases
            _underscored(old) == normalized && (new = current; break)
        end
    end
    return new !== nothing && haskey(index, new) ? new : nothing
end

# Edit (Levenshtein) distance between two strings, by characters
function _distance(a::AbstractString, b::AbstractString)
    a, b = collect(a), collect(b)
    d = collect(0:length(b))
    for i in eachindex(a)
        prev, d[1] = d[1], i
        for j in eachindex(b)
            prev, d[j+1] = d[j+1], min(d[j+1] + 1, d[j] + 1, prev + (a[i] != b[j]))
        end
    end
    return d[end]
end

# How far catalog id `b` is from id `a`, or `nothing` if they are not close: equal up to
# case and spaces/underscores (0), one or two edits apart (one for short ids), or, with
# `stem=true`, equal up to the last `-suffix` (3; e.g. pages "Kato-α" and "Kato-x").
function _closeness(a::AbstractString, b::AbstractString; stem::Bool=false)
    a, b = lowercase(_underscored(a)), lowercase(_underscored(b))
    a == b && return 0
    d = _distance(a, b)
    d <= (min(length(a), length(b)) <= 3 ? 1 : 2) && return d
    if stem
        i, j = findlast('-', a), findlast('-', b)
        i !== nothing && j !== nothing && a[1:i] == b[1:j] && return 3
    end
    return nothing
end

# Up to `limit` pages of `db` with ids close to `key`, closest first. A book with the same
# name on another shelf counts as close (books are sometimes moved between shelves). The old
# ids of renamed pages count too, for a database older than the id `key`. `catalog` is
# `:nk` or `:n2`, as for `_resolve`.
function _similar_pages(db::Database, key::NTuple{3, String}, aliases=PAGE_ALIASES; limit=5, catalog::Symbol=:nk)
    index, _ = _catalog(db, catalog)
    shelf, book, page = key
    scored = Tuple{Int, NTuple{3, String}}[]
    for (old, new) in aliases
        _underscored(new) == _underscored(key) && haskey(index, old) && push!(scored, (0, old))
    end
    books = Dict{String, Union{Nothing, Int}}()
    shelves = Dict{String, Union{Nothing, Int}}()
    for k in keys(index)
        b = get!(() -> _closeness(book, k[2]), books, k[2])
        b === nothing && continue
        s = b == 0 ? 0 : get!(() -> _closeness(shelf, k[1]), shelves, k[1])
        s === nothing && continue
        p = _closeness(page, k[3]; stem=true)
        p === nothing || push!(scored, (s + b + p, k))
    end
    sort!(scored)
    similar = unique!([k for (_, k) in scored])
    return similar[1:min(end, limit)]
end
