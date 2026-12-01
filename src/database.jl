const CatalogIndex = Dict{NTuple{3, String}, NamedTuple{(:name, :path), Tuple{String, String}}}

# The pages of a catalog file (catalog-nk.yml) by (shelf, book, page): their names and data
# file paths relative to `data/`. A page listed twice in a book keeps its first entry.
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

"""
    RefractiveIndex.Database(path)

A copy of the refractiveindex.info database. `path` is its `database/` folder, the one with
`catalog-nk.yml` and `data/`, e.g. in a clone of
[refractiveindex.info-database](https://github.com/polyanskiy/refractiveindex.info-database).
Pass it as `database=` to [`RefractiveMaterial`](@ref) to load pages from it instead of
from the copy included with the package ([`RefractiveIndex.default_database()`](@ref)).

`keys(db)` lists the `(shelf, book, page)` of all pages.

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
end

function Database(root::AbstractString; version::AbstractString=basename(dirname(abspath(root))))
    catalog = joinpath(root, "catalog-nk.yml")
    isfile(catalog) || throw(ArgumentError(
        "No catalog-nk.yml in $root. Pass the database/ folder of refractiveindex.info-database, " *
        "the folder with catalog-nk.yml and data/."))
    return Database(String(root), String(version), read_catalog(catalog))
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
const DEFAULT_DATABASE = Ref{Database}()

# Filled in the precompile workload, so that the YAML code it compiles is cached with the
# package (PrecompileTools only caches code first compiled inside the workload); otherwise
# when the module is loaded.
_load_default_index!() =
    isempty(DEFAULT_INDEX) && merge!(DEFAULT_INDEX, read_catalog(joinpath(_default_root(), "catalog-nk.yml")))

"""
    RefractiveIndex.default_database()

The copy of the refractiveindex.info database included with the package; its release is
`RefractiveIndex.DB_VERSION`.
"""
default_database() = DEFAULT_DATABASE[]

_set_default_database!() = (DEFAULT_DATABASE[] = Database(_default_root(), DB_VERSION, DEFAULT_INDEX))
