module RefractiveIndex

using PrecompileTools
using DelimitedFiles: readdlm
using Serialization
using Scratch
using Pkg.Artifacts
using YAML
# using Interpolations
# using Interpolations: deduplicate_knots!
using BasicInterpolators
using Unitful: @u_str, uparse, uconvert, ustrip, AbstractQuantity

import Base: getindex, show

export RefractiveMaterial, dispersion, extinction, showmetadata, specifications, properties

const RI_INFO_ROOT = Ref{String}()
const RI_LIB = Dict{Tuple{String, String, String}, NamedTuple{(:name, :path), Tuple{String, String}}}()

const DB_ARTIFACT_DIR = artifact"refractiveindex.info"
const DB_ARTIFACT_HASH = string(artifact_hash("refractiveindex.info", joinpath(@__DIR__, "..", "Artifacts.toml")))
# The upstream tarball unpacks to a single top-level folder, e.g. `refractiveindex.info-database-2026-05-24`
# for a release tag or `refractiveindex.info-database-<sha>` for a commit.
const DB_VERSION = only(filter(d -> isdir(joinpath(DB_ARTIFACT_DIR, d)), readdir(DB_ARTIFACT_DIR)))
# Bump when the contents of the index cache change, so stale caches are not reused.
const DB_INDEX_FORMAT = 2
const DB_INDEX_CACHE_PATH = joinpath(@get_scratch!("index-v$(DB_INDEX_FORMAT)-$(DB_ARTIFACT_HASH)"), "RI_index_cache.jls")

RI_INFO_ROOT[] = joinpath(DB_ARTIFACT_DIR, DB_VERSION, "database")

include("init.jl")
include("dispersionformulas.jl")

_init_cache()
copy!(RI_LIB, Serialization.deserialize(DB_INDEX_CACHE_PATH))

struct RefractiveMaterial{DF<:DispersionFormula}
    name::String
    reference::String
    comment::String
    dispersion::DF
    λrange::Tuple{Float64, Float64}
    specs::Dict{Symbol, Any}
    data::Dict{Symbol, Any}
    properties::Dict{Symbol, Any}
end

# Constructor from before the `properties` field was added
RefractiveMaterial(name, reference, comment, dispersion::DF, λrange, specs, data) where {DF<:DispersionFormula} =
    RefractiveMaterial{DF}(name, reference, comment, dispersion, λrange, specs, data, Dict{Symbol, Any}())

const DISPERSIONFORMULAE = Dict(
    "formula 1" => Sellmeier,
    "formula 2" => Sellmeier2,
    "formula 3" => Polynomial,
    "formula 4" => RIInfo,
    "formula 5" => Cauchy,
    "formula 6" => Gases,
    "formula 7" => Herzberger,
    "formula 8" => Retro,
    "formula 9" => Exotic,
    "tabulated nk" => TabulatedNK,
    "tabulated n" => TabulatedN,
    "tabulated k" => TabulatedK,
)

function str2tuple(str)
    arr = parse.(Float64, split(str))
    ntuple(i -> arr[i], length(arr))
end

# Number of coefficients each formula can evaluate without indexing past the end
_valid_ncoefs(::Type{<:Union{Sellmeier, Sellmeier2, Polynomial, Cauchy, Gases}}, N) = isodd(N)
_valid_ncoefs(::Type{<:RIInfo}, N) = N in (1, 5) || (N >= 9 && isodd(N))
_valid_ncoefs(::Type{<:Herzberger}, N) = N >= 3
_valid_ncoefs(::Type{<:Retro}, N) = N >= 4
_valid_ncoefs(::Type{<:Exotic}, N) = N >= 6

function DispersionFormula(data)
    DF = DISPERSIONFORMULAE[data[:type]]
    if haskey(data, :coefficients)
        λrange = str2tuple(data[:wavelength_range])
        coefs = str2tuple(data[:coefficients])
        _valid_ncoefs(DF, length(coefs)) || throw(ArgumentError(
            "Invalid $(data[:type]) data: $(length(coefs)) coefficients ($(data[:coefficients]))"))
        return DF(coefs), λrange
    else
        raw = readdlm(IOBuffer(data[:data]), Float64)
        λrange = extrema(@view raw[:, 1])
        return DF(raw), λrange
    end
end

"""
    RefractiveMaterial(shelf, book, page)

Load the refractive index data for the material corresponding to the specified
shelf, book, and page within the [refractiveindex.info](https://refractiveindex.info/) database. The data
can be queried by calling the returned `RefractiveMaterial` object at a given wavelength.
In the case of database entries with multiple types of dispersion data (e.g. both 
raw dispersion data and dispersion formula coefficients), a vector of `RefractiveMaterial`s
is returned for each data type.

# Examples
```julia-repl
julia> MgLiTaO3 = RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o")
Mg-LiTaO3 (Moutzouris et al. 2011: n(o) 0.450–1.551 µm; 8 mol.% Mg) - Polynomial

julia> MgLiTaO3(0.45) # default unit is microns
2.2373000025056826

julia> using Unitful

julia> MgLiTaO3(450u"nm") # auto-conversion from generic Unitful.jl length units
2.2373000025056826

julia> MgLiTaO3(450e-9, "m") # strings can be used to specify units (parsing is cached)
2.2373000025056826

julia> Hikari_F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1")
2-element Vector{RefractiveMaterial}:
 HIKARI-optical (F1) - Polynomial
 HIKARI-optical (F1) - TabulatedK
```
"""
function RefractiveMaterial(shelf, book, page)
    metadata = RI_LIB[(shelf, book, page)]
    path = joinpath(RI_INFO_ROOT[], "data", metadata.path)
    isfile(path) || error("Data file for $shelf/$book/$page not found: $path")
    return _load_material(path, string(book, " ($(metadata.name))"))
end

# A text field of a data file. A key that is present but empty (`NOTES:`) loads as `nothing`.
_text(yaml, key) = string(something(get(yaml, key, nothing), ""))

# A mapping block of a data file, as a Dict{Symbol, Any}. Empty if missing or empty.
_block(yaml, key) = Dict{Symbol, Any}(something(get(yaml, key, nothing), Dict{Symbol, Any}()))

function _load_material(path, name)
    yaml = try
        YAML.load_file(path; dicttype=Dict{Symbol, Any})
    catch e
        error("Failed to load $path: ", sprint(showerror, e))
    end
    reference = _text(yaml, :REFERENCES)
    # The COMMENTS field was renamed to NOTES in the database `develop` branch (Nov 2026)
    comment = haskey(yaml, :NOTES) ? _text(yaml, :NOTES) : _text(yaml, :COMMENTS)
    # Older database releases store measurement conditions under SPECS; current releases
    # use CONDITIONS (temperature in K, pressure in Pa). Merge both, CONDITIONS winning.
    specs = merge(_block(yaml, :SPECS), _block(yaml, :CONDITIONS))
    props = _block(yaml, :PROPERTIES)
    data = get(yaml, :DATA, Dict{Symbol, Any}[])
    materials = map(data) do datum
        DF, λrange = DispersionFormula(datum)
        RefractiveMaterial(name, reference, comment, DF, λrange, specs, datum, props)
    end
    return length(materials) == 1 ? only(materials) : materials
end

"""
    RefractiveMaterial(url::String)

Extracts the shelf, book, and page from a refractiveindex.info URL and loads
the corresponding data from the local database (does not require an active internet connection). 

!!! warning 
    The refractiveindex.info website is regularly updated and may contain materials not yet
    available in the local copy of the database, which is updated on a roughly annual basis.
    Future versions of this package may allow these new entries to be automatically downloaded
    on demand.

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C")
Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C) - Gases

julia> showmetadata(Ar)
Name: Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
Reference: E. R. Peck and D. J. Fisher.
Dispersion of argon.
<a href="https://doi.org/10.1364/JOSA.54.001362"><i>J. Opt. Soc. Am.</i> <b>54</b>, 1362-1364 (1964)</a>
Comments: 15 °C, 760 torr (101.325 kPa)
Dispersion Formula: Gases
Wavelength Range: (0.4679, 2.0587)
Specifications: Dict{Symbol, Any}(:temperature => 288.15, :pressure => 101325)
```
"""
function RefractiveMaterial(url::String)
    query = _query_params(url)
    absent = filter(k -> !haskey(query, k), ["shelf", "book", "page"])
    isempty(absent) || throw(ArgumentError(
        "Invalid refractiveindex.info URL (no $(join(absent, ", ")) parameter): $url. " *
        "Expected e.g. https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C"))
    RefractiveMaterial(query["shelf"], query["book"], query["page"])
end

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

show(io::IO, ::MIME"text/plain", m::RefractiveMaterial{DF}) where {DF} = print(io, m.name, " - ", nameof(typeof(m.dispersion)))

"""
    showmetadata(rm::RefractiveMaterial)

Prints the metadata for the material `rm` to the terminal. `Comments` shows the `NOTES`
field of the database file (called `COMMENTS` in database releases up to 2026-05-24).

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C) - Gases

julia> showmetadata(Ar)
Name: Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
Reference: E. R. Peck and D. J. Fisher.
Dispersion of argon.
<a href="https://doi.org/10.1364/JOSA.54.001362"><i>J. Opt. Soc. Am.</i> <b>54</b>, 1362-1364 (1964)</a>
Comments: 15 °C, 760 torr (101.325 kPa)
Dispersion Formula: Gases
Wavelength Range: (0.4679, 2.0587)
Specifications: Dict{Symbol, Any}(:temperature => 288.15, :pressure => 101325)
```
"""
function showmetadata(rm::RefractiveMaterial)
    println("Name: ", rm.name)
    println("Reference: ", rstrip(rm.reference))
    println("Comments: ", rstrip(rm.comment))
    println("Dispersion Formula: ", nameof(typeof(rm.dispersion)))
    println("Wavelength Range: ", rm.λrange)
    println("Specifications: ", rm.specs)
    isempty(rm.properties) || println("Properties: ", rm.properties)
end

"""
    specifications(rm::RefractiveMaterial)

Returns a `Dict` containing the measurement specifications for the material `rm`.

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("main", "Ar", "Borzsonyi");

julia> specs = specifications(Ar)
Dict{Symbol, Any} with 2 entries:
  :temperature => 273
  :pressure    => 100000
```

Current refractiveindex.info releases give `temperature` in K and `pressure` in Pa
(the `CONDITIONS` block). Pages from older database releases may instead carry a
`SPECS` block with unit strings such as `"15 °C"`; both are merged into the result.
"""
function specifications(rm::RefractiveMaterial)
    rm.specs
end

"""
    properties(rm::RefractiveMaterial)

Returns a `Dict` with the material properties listed for the page of `rm` (the `PROPERTIES`
block of the database file), or an empty `Dict` if there are none. Catalog glasses list
e.g. `:nd`, `:Vd`, `:glass_code`, `:density` and `:thermal_dispersion` coefficients.

# Examples
```julia-repl
julia> BAF2 = RefractiveMaterial("specs", "CDGM-optical", "BAF2")[1];

julia> properties(BAF2)[:nd]
1.569703
```
"""
properties(rm::RefractiveMaterial) = rm.properties

"""
    dispersion(m::RefractiveMaterial, λ::Float64)

Returns the refractive index of the material `m` at the wavelength `λ` (in microns). An error is thrown if the material does not have refractive index data.
"""
dispersion(m::RefractiveMaterial, λ::Float64) = m.dispersion(λ)
dispersion(m::RefractiveMaterial{T}, λ::Float64) where {T <: Union{TabulatedN, TabulatedNK}} = m.dispersion.n(λ)
dispersion(m::RefractiveMaterial{TabulatedK}, λ::Float64) = throw(ArgumentError("Material does not have refractive index data"))

"""
    extinction(m::RefractiveMaterial, λ::Float64)

Returns the extinction coefficient of the material `m` at the wavelength `λ` (in microns). An error is thrown if the material does not have extinction data.
"""
extinction(m::RefractiveMaterial{T}, λ::Float64) where {T <: Union{TabulatedK, TabulatedNK}} = m.dispersion.k(λ)
extinction(m::RefractiveMaterial, λ::Float64) = throw(ArgumentError("Material does not have extinction data"))

(m::RefractiveMaterial)(λ::Float64) = dispersion(m, λ)
(m::RefractiveMaterial)(λ::AbstractQuantity) = dispersion(m, ustrip(Float64, u"μm", λ))

const DIM_TO_MICRON = Dict("nm" => 1e-3, "um" => 1.0, "mm" => 1e3, "cm" => 1e4, "m" => 1e6)
_to_micron(dim) = get!(DIM_TO_MICRON, dim) do
    ustrip(Float64, u"μm", 1.0*uparse(dim))::Float64
end
    
# ustrip(Float64, uparse(dim), 1.0u"μm")
(m::RefractiveMaterial)(λ, dim::String) = m(λ*_to_micron(dim))#*_dim_to_micron(dim))

# (m::RefractiveMaterial{T})(λ::Float64) where {T <: Union{TabulatedN, TabulatedNK}} = m.dispersion.n(λ)

include("precompile.jl")

end
