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
)

function str2tuple(str)
    arr = parse.(Float64, split(string(str)))
    ntuple(i -> arr[i], length(arr))
end

# Number of coefficients each formula can evaluate without indexing past the end
_valid_ncoefs(::Type{<:Union{Sellmeier, Sellmeier2, Polynomial, Cauchy, Gases}}, N) = isodd(N)
_valid_ncoefs(::Type{<:RIInfo}, N) = N in (1, 5) || (N >= 9 && isodd(N))
_valid_ncoefs(::Type{<:Herzberger}, N) = N >= 3
_valid_ncoefs(::Type{<:Retro}, N) = N >= 4
_valid_ncoefs(::Type{<:Exotic}, N) = N >= 6

# A formula entry of a data file: the formula and its wavelength range in µm
function _formula(datum)
    type = string(datum[:type])
    DF = get(DISPERSIONFORMULAE, type) do
        throw(ArgumentError("Unsupported dispersion formula \"$type\""))
    end
    coefs = str2tuple(datum[:coefficients])
    _valid_ncoefs(DF, length(coefs)) || throw(ArgumentError(
        "Invalid $type data: $(length(coefs)) coefficients ($(datum[:coefficients]))"))
    λmin, λmax = str2tuple(datum[:wavelength_range])
    return DF(coefs), (λmin, λmax)
end

const NO_RANGE = (NaN, NaN)

# The n and k data of the DATA entries of a file, with their wavelength ranges. Each
# quantity comes from the first entry that provides it: a file with a formula and a
# `tabulated nk` table takes n from the formula and k from the table.
function _sources(data)
    n, nrange = nothing, NO_RANGE
    k, krange = nothing, NO_RANGE
    for datum in data
        type = string(datum[:type])
        if startswith(type, "formula ")
            n === nothing && ((n, nrange) = _formula(datum))
        elseif type in ("tabulated n", "tabulated k", "tabulated nk")
            raw = _clean_table(readdlm(IOBuffer(datum[:data]), Float64))
            λ = raw[:, 1]
            range = (first(λ), last(λ))
            if type != "tabulated k" && n === nothing
                n, nrange = TabulatedN(LinearTable(λ, raw[:, 2])), range
            end
            if type != "tabulated n" && k === nothing
                k, krange = TabulatedK(LinearTable(λ, raw[:, type == "tabulated k" ? 2 : 3])), range
            end
        else
            throw(ArgumentError("Unsupported data type \"$type\""))
        end
    end
    n === nothing && k === nothing && throw(ArgumentError("No refractive index or extinction data"))
    return n, nrange, k, krange
end

struct RefractiveMaterial{N<:Union{Nothing, DispersionFormula}, K<:Union{Nothing, TabulatedK}}
    name::String
    id::NTuple{3, String}             # (shelf, book, page), or empty strings
    reference::String
    comment::String                   # the NOTES (formerly COMMENTS) field
    n::N                              # refractive index data, or `nothing`
    k::K                              # extinction coefficient data, or `nothing`
    nrange::Tuple{Float64, Float64}   # wavelength range of `n` in µm (NaN if none)
    krange::Tuple{Float64, Float64}   # wavelength range of `k` in µm (NaN if none)
    specs::Dict{Symbol, Any}          # CONDITIONS (and legacy SPECS)
    properties::Dict{Symbol, Any}     # PROPERTIES
    data::Vector{Dict{Symbol, Any}}   # the raw DATA entries
end

"""
    RefractiveMaterial(shelf, book, page)

Load the refractive index (n) and extinction coefficient (k) data of a page of the
[refractiveindex.info](https://refractiveindex.info/) database, identified by its shelf,
book, and page (as in the website's URLs). Call the material at a wavelength to get n:

    m(λ)                         # λ in µm
    m(λ_with_units)              # any Unitful.jl length
    m(λ, "nm")                   # value and unit string

See also [`dispersion`](@ref), [`extinction`](@ref), [`permittivity`](@ref) and
[`λrange`](@ref).

A page may give n and k as separate entries, with different wavelength ranges (e.g. n as
a formula and k as a table). They are combined into one material; `m.n` and `m.k` hold the
n and k data, or `nothing` if the page has none.

Wavelengths outside the range of the data throw a `DomainError`. Pass `extrapolate=true`
to evaluate anyway: formulas are evaluated outside their range and tables return their
end values.

!!! warning
    Extrapolated values are not measured data. Dispersion formulas are fits valid only in
    their stated range, and can be far off, or fail (e.g. `sqrt` of a negative number),
    outside it. Tables are held constant beyond their ends. Use `extrapolate=true` only when
    you have checked that the result is acceptable for your use.

# Examples
```julia-repl
julia> MgLiTaO3 = RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o")
Mg-LiTaO3 (Moutzouris et al. 2011: n(o) 0.450–1.551 µm; 8 mol.% Mg)
  n: Polynomial formula, 0.45–1.551 µm
  k: none

julia> MgLiTaO3(0.45) # default unit is microns
2.2373000025056826

julia> using Unitful

julia> MgLiTaO3(450u"nm") # auto-conversion from generic Unitful.jl length units
2.2373000025056826

julia> MgLiTaO3(450e-9, "m") # strings can be used to specify units (parsing is cached)
2.2373000025056826

julia> F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1")
HIKARI-optical (F1)
  n: Polynomial formula, 0.4–0.7 µm
  k: tabulated, 0.33–0.7 µm

julia> extinction(F1, 0.35)
4.5265e-7

julia> F1(0.35)
ERROR: DomainError with 0.35:
λ = 0.35 µm is outside the refractive index data range 0.4–0.7 µm of HIKARI-optical (F1). [...]

julia> F1(0.35; extrapolate=true)
1.6814091270241491
```
"""
function RefractiveMaterial(shelf, book, page)
    key = (String(shelf), String(book), String(page))
    metadata = RI_LIB[key]
    path = joinpath(RI_INFO_ROOT[], "data", metadata.path)
    isfile(path) || error("Data file for $shelf/$book/$page not found: $path")
    return _load_material(path, string(book, " ($(metadata.name))"), key)
end

# A text field of a data file. A key that is present but empty (`NOTES:`) loads as `nothing`.
_text(yaml, key) = string(something(get(yaml, key, nothing), ""))

# A mapping block of a data file, as a Dict{Symbol, Any}. Empty if missing or empty.
_block(yaml, key) = Dict{Symbol, Any}(something(get(yaml, key, nothing), Dict{Symbol, Any}()))

function _load_material(path, name, id=("", "", ""))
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
    data = Dict{Symbol, Any}[Dict{Symbol, Any}(d) for d in something(get(yaml, :DATA, nothing), [])]
    n, nrange, k, krange = try
        _sources(data)
    catch e
        e isa ArgumentError ? throw(ArgumentError("$path: $(e.msg)")) : rethrow()
    end
    return RefractiveMaterial(name, id, reference, comment, n, k, nrange, krange, specs, props, data)
end

"""
    RefractiveMaterial(url::String)

Extracts the shelf, book, and page from a refractiveindex.info URL and loads
the corresponding data from the local database (does not require an active internet connection).

!!! warning
    The refractiveindex.info website is regularly updated and may contain materials not yet
    available in the local copy of the database, which is updated on a roughly annual basis.

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C")
Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
  n: Gases formula, 0.4679–2.0587 µm
  k: none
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

# Fields renamed in v0.6
function Base.getproperty(m::RefractiveMaterial, s::Symbol)
    if s === :λrange
        Base.depwarn("`m.λrange` is deprecated, use `λrange(m)` (or `λrange(m, :n)`, `λrange(m, :k)`).", :getproperty)
        return λrange(m)
    elseif s === :dispersion
        Base.depwarn("`m.dispersion` is deprecated, use `m.n` (refractive index) or `m.k` (extinction coefficient).", :getproperty)
        n = getfield(m, :n)
        return n === nothing ? getfield(m, :k) : n
    end
    return getfield(m, s)
end

## Display

function show(io::IO, m::RefractiveMaterial)
    id = getfield(m, :id)
    if all(!isempty, id)
        print(io, "RefractiveMaterial(", join(map(repr, id), ", "), ")")
    else
        print(io, "RefractiveMaterial(<", m.name, ">)")
    end
end

_describe(::Nothing, _) = "none"
_describe(::Tabulated, (lo, hi)) = "tabulated, $(lo)–$(hi) µm"
_describe(f::DispersionFormula, (lo, hi)) = "$(nameof(typeof(f))) formula, $(lo)–$(hi) µm"

function show(io::IO, ::MIME"text/plain", m::RefractiveMaterial)
    println(io, m.name)
    println(io, "  n: ", _describe(m.n, m.nrange))
    print(io, "  k: ", _describe(m.k, m.krange))
end

"""
    showmetadata([io::IO=stdout], rm::RefractiveMaterial)

Prints the metadata for the material `rm` to `io` (the terminal by default). `Comments` shows the `NOTES`
field of the database file (called `COMMENTS` in database releases up to 2026-05-24).

# Examples
```julia-repl
julia> showmetadata(RefractiveMaterial("main", "Ar", "Peck-15C"))
Name: Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
Reference: E. R. Peck and D. J. Fisher.
Dispersion of argon.
<a href="https://doi.org/10.1364/JOSA.54.001362"><i>J. Opt. Soc. Am.</i> <b>54</b>, 1362-1364 (1964)</a>
Comments: 15 °C, 760 torr (101.325 kPa)
n: Gases formula, 0.4679–2.0587 µm
k: none
Specifications: Dict{Symbol, Any}(:temperature => 288.15, :pressure => 101325)
```
"""
function showmetadata(io::IO, rm::RefractiveMaterial)
    println(io, "Name: ", rm.name)
    println(io, "Reference: ", rstrip(rm.reference))
    println(io, "Comments: ", rstrip(rm.comment))
    println(io, "n: ", _describe(rm.n, rm.nrange))
    println(io, "k: ", _describe(rm.k, rm.krange))
    println(io, "Specifications: ", rm.specs)
    isempty(rm.properties) || println(io, "Properties: ", rm.properties)
end
showmetadata(rm::RefractiveMaterial) = showmetadata(stdout, rm)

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
specifications(rm::RefractiveMaterial) = rm.specs

"""
    properties(rm::RefractiveMaterial)

Returns a `Dict` with the material properties listed for the page of `rm` (the `PROPERTIES`
block of the database file), or an empty `Dict` if there are none. Catalog glasses list
e.g. `:nd`, `:Vd`, `:glass_code`, `:density` and `:thermal_dispersion` coefficients.

# Examples
```julia-repl
julia> BAF2 = RefractiveMaterial("specs", "CDGM-optical", "BAF2");

julia> properties(BAF2)[:nd]
1.569703
```
"""
properties(rm::RefractiveMaterial) = rm.properties

## Wavelength ranges

"""
    λrange(m::RefractiveMaterial, quantity=:nk)

The wavelength range `(λmin, λmax)` in µm of the data of `m`:

- `:n`: the refractive index data, where [`dispersion`](@ref) is valid.
- `:k`: the extinction coefficient data, where [`extinction`](@ref) is valid.
- `:nk` (default): where all the data of `m` is valid, i.e. the overlap of the n and k
  ranges, or the range of whichever one `m` has. For a material with n data, this is where
  [`permittivity`](@ref) is valid.

Throws an `ArgumentError` if `m` has no data for `quantity`, or if its n and k ranges do
not overlap (for `:nk`).

# Examples
```julia-repl
julia> F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1");

julia> λrange(F1, :n), λrange(F1, :k), λrange(F1)
((0.4, 0.7), (0.33, 0.7), (0.4, 0.7))
```
"""
function λrange(m::RefractiveMaterial, quantity::Symbol=:nk)
    hasn, hask = m.n !== nothing, m.k !== nothing
    if quantity === :n
        hasn || _throw_no_data(m, "refractive index")
        return m.nrange
    elseif quantity === :k
        hask || _throw_no_data(m, "extinction")
        return m.krange
    elseif quantity === :nk
        (hasn && hask) || return hasn ? m.nrange : m.krange
        lo, hi = max(m.nrange[1], m.krange[1]), min(m.nrange[2], m.krange[2])
        lo <= hi || throw(ArgumentError(
            "The n data ($(m.nrange[1])–$(m.nrange[2]) µm) and k data ($(m.krange[1])–$(m.krange[2]) µm) " *
            "of $(m.name) do not overlap. Use λrange(m, :n) or λrange(m, :k)."))
        return (lo, hi)
    end
    throw(ArgumentError("quantity must be :n, :k or :nk, got $(repr(quantity))"))
end

@noinline _throw_no_data(m, what) = throw(ArgumentError("$(m.name) has no $what data"))

# Within the range, allowing for rounding at the ends (e.g. from unit conversion)
@inline _inrange(λ, (lo, hi)) = (lo <= λ <= hi) || isapprox(λ, lo) || isapprox(λ, hi)

@noinline _throw_range(m, λ, (lo, hi), what) = throw(DomainError(λ,
    "λ = $λ µm is outside the $what data range $(lo)–$(hi) µm of $(m.name). " *
    "Pass `extrapolate=true` to evaluate outside the range (see the documentation of " *
    "`RefractiveMaterial` for caveats)."))

## Evaluation

"""
    dispersion(m::RefractiveMaterial, λ; extrapolate=false)

Returns the refractive index of the material `m` at the wavelength `λ` (in µm, or a Unitful
length). Same as `m(λ)`. Throws an `ArgumentError` if `m` has no refractive index data and
a `DomainError` if `λ` is outside its range, unless `extrapolate=true` (see
[`RefractiveMaterial`](@ref) for the caveats).
"""
function dispersion(m::RefractiveMaterial, λ::Real; extrapolate::Bool=false)
    n = m.n
    n === nothing && _throw_no_data(m, "refractive index")
    λ = Float64(λ)
    extrapolate || _inrange(λ, m.nrange) || _throw_range(m, λ, m.nrange, "refractive index")
    return n(λ)
end

"""
    extinction(m::RefractiveMaterial, λ; extrapolate=false)

Returns the extinction coefficient of the material `m` at the wavelength `λ` (in µm, or a
Unitful length). Throws an `ArgumentError` if `m` has no extinction data and a
`DomainError` if `λ` is outside its range, unless `extrapolate=true` (see
[`RefractiveMaterial`](@ref) for the caveats).
"""
function extinction(m::RefractiveMaterial, λ::Real; extrapolate::Bool=false)
    k = m.k
    k === nothing && _throw_no_data(m, "extinction")
    λ = Float64(λ)
    extrapolate || _inrange(λ, m.krange) || _throw_range(m, λ, m.krange, "extinction")
    return k(λ)
end

"""
    permittivity(m::RefractiveMaterial, λ; convention=:physics, extrapolate=false)

Returns the complex relative permittivity ε = (n ± ik)² of the material `m` at the
wavelength `λ` (in µm, or a Unitful length). If `m` has no extinction data, k = 0.

The sign of the imaginary part depends on the time convention of the fields:

- `convention=:physics` (default): fields ∝ exp(-iωt), ε = (n + ik)², Im(ε) ≥ 0 for
  absorbing media.
- `convention=:engineering`: fields ∝ exp(+jωt), ε = (n - jk)², Im(ε) ≤ 0 for absorbing
  media.

Throws a `DomainError` if `λ` is outside the range of the n or k data, unless
`extrapolate=true` (see [`RefractiveMaterial`](@ref) for the caveats).

# Examples
```julia-repl
julia> SiO = RefractiveMaterial("main", "SiO", "Hass");

julia> permittivity(SiO, 0.6)
3.8633404437869827 + 0.003931076923076923im

julia> permittivity(SiO, 0.6; convention=:engineering)
3.8633404437869827 - 0.003931076923076923im
```
"""
function permittivity(m::RefractiveMaterial, λ::Real; convention::Symbol=:physics, extrapolate::Bool=false)
    convention in (:physics, :engineering) ||
        throw(ArgumentError("convention must be :physics or :engineering, got $(repr(convention))"))
    n = dispersion(m, λ; extrapolate)
    k = m.k === nothing ? 0.0 : extinction(m, λ; extrapolate)
    ñ = convention === :physics ? complex(n, k) : complex(n, -k)
    return ñ * ñ
end

# Lengths with units: a Unitful quantity, or a value and a unit string
const DIM_TO_MICRON = Dict("nm" => 1e-3, "um" => 1.0, "μm" => 1.0, "µm" => 1.0, "mm" => 1e3, "cm" => 1e4, "m" => 1e6)
_to_micron(dim) = get!(DIM_TO_MICRON, dim) do
    ustrip(Float64, u"μm", 1.0*uparse(dim))::Float64
end

for f in (:dispersion, :extinction, :permittivity)
    @eval $f(m::RefractiveMaterial, λ::AbstractQuantity; kw...) = $f(m, ustrip(Float64, u"μm", λ); kw...)
    @eval $f(m::RefractiveMaterial, λ::Real, unit::AbstractString; kw...) = $f(m, λ * _to_micron(unit); kw...)
end

(m::RefractiveMaterial)(λ; kw...) = dispersion(m, λ; kw...)
(m::RefractiveMaterial)(λ, unit::AbstractString; kw...) = dispersion(m, λ, unit; kw...)
