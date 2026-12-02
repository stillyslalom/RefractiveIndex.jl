## Nonlinear refractive index (`catalog-n2.yml`)

"""
    NonlinearMaterial(shelf, book, page; database=RefractiveIndex.default_database())

Load nonlinear refractive index (`n₂`) data from the
[refractiveindex.info n₂ catalog](https://refractiveindex.info/n2) (`catalog-n2.yml`, listed
in `keys(database.n2)`). Calling a `NonlinearMaterial` returns `n₂` in m²/W, defined via the
intensity-dependent refractive index `n = n₀ + n₂I` (`I` in W/m²):

    m(λ)                         # wavelength in µm
    m(λ_unitful)                 # any Unitful.jl length
    m(λ, "nm")                   # numeric value + unit string
    m(2u"eV"), m(2, "eV")        # photon energy, frequency (THz), or wavenumber (cm⁻¹)

Wavelength and spectral unit conversions work identically to [`RefractiveMaterial`](@ref).
Entries store tabulated `n₂` values interpolated linearly across wavelength. Many entries
report `n₂` at a single wavelength (`λrange(m) == (λ, λ)`), and self-defocusing media have
`n₂ < 0`. Evaluating outside `λrange(m)` throws a `DomainError`; pass `extrapolate=true` to
clamp to the nearest endpoint value instead.

Catalog IDs and `/n2` URLs (`https://refractiveindex.info/n2?shelf=...&book=...&page=...`)
treat spaces and underscores interchangeably like `RefractiveMaterial`.

Fields: `name`, `id`, `reference`, `notes`, `n2` (`RefractiveIndex.LinearTable`), `n2range`,
`conditions` (e.g. `:n2_method`, `:pulse_duration` in s, `:temperature` in K), `properties`,
and `data`. See also [`λrange`](@ref), [`conditions`](@ref), and [`showmetadata`](@ref).

# Examples
```julia-repl
julia> SiO2 = NonlinearMaterial("main", "SiO2", "Milam")
SiO2 (Milam 1998)
  n2: tabulated (m²/W), 0.351–1.053 µm

julia> SiO2(1.053) # n2 in m²/W at λ in µm
2.74e-20

julia> using Unitful

julia> SiO2(800u"nm") # interpolated between 0.527 and 1.053 µm
2.8650570342205325e-20

julia> Adair = NonlinearMaterial("main", "SiO2", "Adair") # single-wavelength entry
SiO2 (Adair et al. 1989)
  n2: 2.46e-20 m²/W at 1.064 µm

julia> conditions(Adair)
Dict{Symbol, Any} with 2 entries:
  :n2_method      => "TWM"
  :pulse_duration => 3.0e-9

julia> Adair(0.8)
ERROR: DomainError with 0.8:
λ = 0.8 µm is outside the data of SiO2 (Adair et al. 1989): its n2 data is at 1.064 µm only. [...]

julia> Adair(0.8; extrapolate=true)
2.46e-20

julia> NonlinearMaterial("https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam")
SiO2 (Milam 1998)
  n2: tabulated (m²/W), 0.351–1.053 µm
```
"""
struct NonlinearMaterial
    name::String
    id::NTuple{3, String}             # (shelf, book, page), or ("", "", "")
    reference::String
    notes::String                     # NOTES (formerly COMMENTS)
    n2::LinearTable                   # n2 (m²/W) vs. λ (µm)
    n2range::Tuple{Float64, Float64}  # valid λ range in µm
    conditions::Dict{Symbol, Any}     # CONDITIONS (merged with legacy SPECS)
    properties::Dict{Symbol, Any}     # PROPERTIES
    data::Vector{Dict{Symbol, Any}}   # raw YAML DATA entries
end

const NO_ALIASES = Dict{NTuple{3, String}, NTuple{3, String}}()

function NonlinearMaterial(shelf, book, page; database::Database=default_database())
    isempty(database.n2) && throw(ArgumentError(
        "$database has no n2 catalog (catalog-n2.yml); use a newer database release."))
    key = _resolve(database, (String(shelf), String(book), String(page)), NO_ALIASES; catalog=:n2)
    metadata = database.n2[key]
    path = joinpath(database.root, "data", metadata.path)
    isfile(path) || error("Data file for n2 page $(join(key, '/')) not found: $path")
    return _load_nonlinear(path, string(key[2], " ($(metadata.name))"), key)
end

"""
    NonlinearMaterial(url::String; database=RefractiveIndex.default_database())

Extract `(shelf, book, page)` from a refractiveindex.info `n₂` URL (e.g.
`"https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam"`) and load the entry from
the local database. Standard `n,k` URLs without `/n2` are rejected; load those with
[`RefractiveMaterial`](@ref).
"""
function NonlinearMaterial(url::String; database::Database=default_database())
    _url_path(url) == "n2" || throw(ArgumentError(
        "Not a refractiveindex.info n2 URL: $url. Expected e.g. " *
        "https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam; use " *
        "RefractiveMaterial for n,k URLs."))
    query = _query_params(url)
    absent = filter(k -> !haskey(query, k), ["shelf", "book", "page"])
    isempty(absent) || throw(ArgumentError(
        "Invalid refractiveindex.info n2 URL (missing $(join(absent, ", "))): $url. " *
        "Expected e.g. https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam"))
    NonlinearMaterial(query["shelf"], query["book"], query["page"]; database)
end

function _load_nonlinear(path, name, id=("", "", ""))
    yaml = try
        YAML.load_file(path; dicttype=Dict{Symbol, Any})
    catch e
        error("Failed to load $path: ", sprint(showerror, e))
    end
    reference = _text(yaml, :REFERENCES)
    notes = haskey(yaml, :NOTES) ? _text(yaml, :NOTES) : _text(yaml, :COMMENTS)
    conditions = merge(_block(yaml, :SPECS), _block(yaml, :CONDITIONS))
    props = _block(yaml, :PROPERTIES)
    data = Dict{Symbol, Any}[Dict{Symbol, Any}(d) for d in something(get(yaml, :DATA, nothing), [])]
    n2, n2range = try
        _n2_table(data)
    catch e
        e isa ArgumentError ? throw(ArgumentError("$path: $(e.msg)")) : rethrow()
    end
    return NonlinearMaterial(name, id, reference, notes, n2, n2range, conditions, props, data)
end

function _n2_table(data)
    for datum in data
        type = string(datum[:type])
        type == "tabulated n2" || throw(ArgumentError("Unsupported data type \"$type\" in n2 entry"))
        raw = try
            readdlm(IOBuffer(string(datum[:data])), Float64)
        catch e
            throw(ArgumentError("Malformed n2 table: " * first(split(sprint(showerror, e), '\n'))))
        end
        return _n2_columns(raw)
    end
    throw(ArgumentError("No n2 data"))
end

# Function barrier past type-unstable `readdlm`
function _n2_columns(raw::Matrix{Float64})
    size(raw, 2) == 2 || throw(ArgumentError(
        "Expected 2 columns in n2 table (λ in µm, n2 in m²/W), got $(size(raw, 2))"))
    raw = _clean_table(raw)
    λ = raw[:, 1]
    return LinearTable(λ, raw[:, 2]), (first(λ), last(λ))
end

## Evaluation

(m::NonlinearMaterial)(λ::Real; extrapolate::Bool=false) = _n2(m, Float64(λ), extrapolate)
(m::NonlinearMaterial)(λ::AbstractQuantity; extrapolate::Bool=false) = _n2(m, _wavelength(λ), extrapolate)
(m::NonlinearMaterial)(λ::Real, unit::AbstractString; extrapolate::Bool=false) =
    _n2(m, _wavelength(λ, unit), extrapolate)

function _n2(m::NonlinearMaterial, λ::Float64, extrapolate::Bool)
    extrapolate || _inrange(λ, m.n2range) || _throw_range(m, λ, m.n2range, "n2")
    return m.n2(λ)
end

@noinline function _throw_range(m::NonlinearMaterial, λ, (lo, hi), what)
    data = lo == hi ? "is at $(lo) µm only" : "range is $(lo)–$(hi) µm"
    throw(DomainError(λ, "λ = $λ µm is outside the data of $(m.name): its $what data $data. " *
        "Pass `extrapolate=true` to clamp to the nearest endpoint (see `NonlinearMaterial` docs)."))
end

"""
    λrange(m::NonlinearMaterial)

Return the wavelength interval `(λmin, λmax)` in µm of `m`'s `n₂` data (`λmin == λmax` for
single-wavelength entries).
"""
λrange(m::NonlinearMaterial) = m.n2range

conditions(m::NonlinearMaterial) = m.conditions
properties(m::NonlinearMaterial) = m.properties

## Display

function show(io::IO, m::NonlinearMaterial)
    if all(!isempty, m.id)
        print(io, "NonlinearMaterial(", join(map(repr, m.id), ", "), ")")
    else
        print(io, "NonlinearMaterial(<", m.name, ">)")
    end
end

function _describe_n2(m::NonlinearMaterial)
    lo, hi = m.n2range
    lo == hi && return "$(m.n2.y[1]) m²/W at $(lo) µm"
    return "tabulated (m²/W), $(lo)–$(hi) µm"
end

function show(io::IO, ::MIME"text/plain", m::NonlinearMaterial)
    println(io, m.name)
    print(io, "  n2: ", _describe_n2(m))
end

function showmetadata(io::IO, m::NonlinearMaterial)
    println(io, "Name: ", m.name)
    println(io, "Reference: ", rstrip(m.reference))
    println(io, "Notes: ", rstrip(m.notes))
    println(io, "n2: ", _describe_n2(m))
    println(io, "Conditions: ", m.conditions)
    isempty(m.properties) || println(io, "Properties: ", m.properties)
end
showmetadata(m::NonlinearMaterial) = showmetadata(stdout, m)
