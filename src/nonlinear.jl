## Nonlinear refractive index (the n2 catalog of the database)

"""
    NonlinearMaterial(shelf, book, page; database=RefractiveIndex.default_database())

Load the nonlinear refractive index n₂ data of a page of the
[refractiveindex.info n2 database](https://refractiveindex.info/n2) (the pages of
`catalog-n2.yml`, listed by `keys(database.n2)`). Call the material at a wavelength to get
n₂ in m²/W, the coefficient of the intensity-dependent index n = n₀ + n₂I (I in W/m²):

    m(λ)                         # λ in µm
    m(λ_with_units)              # any Unitful.jl length
    m(λ, "nm")                   # value and unit string
    m(2u"eV"), m(2, "eV")        # photon energy, frequency (THz) or wavenumber (cm⁻¹)

Wavelengths and spectral units are handled as by [`RefractiveMaterial`](@ref). The data are
tables of n₂ against wavelength, interpolated linearly. Most pages give n₂ at a single
wavelength (`λrange(m)` is then `(λ, λ)`), and some values are negative (self-defocusing).
Wavelengths outside the range of the data throw a `DomainError`; pass `extrapolate=true` to
get the end values of the table instead. n₂ depends strongly on wavelength and pulse
duration; an extrapolated value is not measured data.

The page is identified by its shelf, book and page as in the website's URLs
(`https://refractiveindex.info/n2?shelf=...&book=...&page=...`), which are matched as for
`RefractiveMaterial` (spaces and underscores count as the same). There is no table of
renamed n2 pages. Fields: `name`, `id`, `reference`, `notes`, `n2` (a
`RefractiveIndex.LinearTable`), `n2range`, `conditions` (the `CONDITIONS` block, e.g.
`:n2_method`, `:pulse_duration` in s, `:temperature` in K), `properties` and `data` (the raw
`DATA` entries). See also [`conditions`](@ref) and [`showmetadata`](@ref).

# Examples
```julia-repl
julia> SiO2 = NonlinearMaterial("main", "SiO2", "Milam")
SiO2 (Milam 1998)
  n2: tabulated (m²/W), 0.351–1.053 µm

julia> SiO2(1.053) # n2 in m²/W at λ in µm
2.74e-20

julia> using Unitful

julia> SiO2(800u"nm") # interpolated between the values at 0.527 and 1.053 µm
2.8650570342205325e-20

julia> Adair = NonlinearMaterial("main", "SiO2", "Adair") # a single wavelength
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
    id::NTuple{3, String}             # (shelf, book, page), or empty strings
    reference::String
    notes::String                     # the NOTES (formerly COMMENTS) field
    n2::LinearTable                   # n2 in m²/W against λ in µm
    n2range::Tuple{Float64, Float64}  # wavelength range of `n2` in µm
    conditions::Dict{Symbol, Any}     # CONDITIONS (and legacy SPECS)
    properties::Dict{Symbol, Any}     # PROPERTIES
    data::Vector{Dict{Symbol, Any}}   # the raw DATA entries
end

const NO_ALIASES = Dict{NTuple{3, String}, NTuple{3, String}}()

function NonlinearMaterial(shelf, book, page; database::Database=default_database())
    isempty(database.n2) && throw(ArgumentError(
        "$database has no n2 catalog (catalog-n2.yml): it is a release from before the n2 " *
        "database was added, or a partial copy."))
    key = _resolve(database, (String(shelf), String(book), String(page)), NO_ALIASES; catalog=:n2)
    metadata = database.n2[key]
    path = joinpath(database.root, "data", metadata.path)
    isfile(path) || error("Data file for n2 page $(join(key, '/')) not found: $path")
    return _load_nonlinear(path, string(key[2], " ($(metadata.name))"), key)
end

"""
    NonlinearMaterial(url::String; database=RefractiveIndex.default_database())

Load the n2 page of a refractiveindex.info n2 URL, e.g.
`"https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam"`, from the local
database, as `NonlinearMaterial(shelf, book, page)`. The URL must be an n2 URL (path `/n2`):
for an n,k URL (`https://refractiveindex.info/?shelf=...`) use [`RefractiveMaterial`](@ref).
"""
function NonlinearMaterial(url::String; database::Database=default_database())
    _url_path(url) == "n2" || throw(ArgumentError(
        "Not a refractiveindex.info n2 URL: $url. Expected e.g. " *
        "https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam; for n,k pages " *
        "(https://refractiveindex.info/?shelf=...) use RefractiveMaterial."))
    query = _query_params(url)
    absent = filter(k -> !haskey(query, k), ["shelf", "book", "page"])
    isempty(absent) || throw(ArgumentError(
        "Invalid refractiveindex.info n2 URL (no $(join(absent, ", ")) parameter): $url. " *
        "Expected e.g. https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam"))
    NonlinearMaterial(query["shelf"], query["book"], query["page"]; database)
end

# The path of a URL without its leading and trailing slashes: "n2" for
# https://refractiveindex.info/n2?shelf=..., "" for https://refractiveindex.info/?shelf=...
function _url_path(url::AbstractString)
    s = first(split(url, ['?', '#']; limit=2))
    s = replace(s, r"^[A-Za-z][A-Za-z0-9+.-]*://" => "")
    i = findfirst('/', s)
    return i === nothing ? "" : String(strip(s[i:end], '/'))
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

# The n2 table of the DATA entries of a file, with its wavelength range: the first
# `tabulated n2` entry (the files have one).
function _n2_table(data)
    for datum in data
        type = string(datum[:type])
        type == "tabulated n2" || throw(ArgumentError("Unsupported data type \"$type\" in an n2 page"))
        raw = try
            readdlm(IOBuffer(string(datum[:data])), Float64)
        catch e
            throw(ArgumentError("Cannot read the n2 table: " * first(split(sprint(showerror, e), '\n'))))
        end
        return _n2_columns(raw)
    end
    throw(ArgumentError("No n2 data"))
end

# (A function barrier: `readdlm` is not type-stable.)
function _n2_columns(raw::Matrix{Float64})
    size(raw, 2) == 2 || throw(ArgumentError(
        "The n2 table must have two columns (wavelength in µm, n2 in m²/W), got $(size(raw, 2))"))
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
        "Pass `extrapolate=true` to get the value at the nearest end of the data instead (see " *
        "the documentation of `NonlinearMaterial`)."))
end

"""
    λrange(m::NonlinearMaterial)

The wavelength range `(λmin, λmax)` in µm of the n2 data of `m`; `λmin == λmax` for a page
with a single wavelength.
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
