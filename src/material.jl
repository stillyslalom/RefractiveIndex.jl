parse_numbers(str) = parse.(Float64, split(string(str)))

# A formula entry of a data file: the formula and its wavelength range in µm
function _formula(datum)
    type = string(datum[:type])
    m = match(r"^formula (\d)$", type)
    m === nothing && throw(ArgumentError("Unsupported dispersion formula \"$type\""))
    f = Formula(parse(Int, m[1]), parse_numbers(datum[:coefficients]))
    λmin, λmax = parse_numbers(datum[:wavelength_range])
    return f, (λmin, λmax)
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
                n, nrange = LinearTable(λ, raw[:, 2]), range
            end
            if type != "tabulated n" && k === nothing
                k, krange = LinearTable(λ, raw[:, type == "tabulated k" ? 2 : 3]), range
            end
        else
            throw(ArgumentError("Unsupported data type \"$type\""))
        end
    end
    n === nothing && k === nothing && throw(ArgumentError("No refractive index or extinction data"))
    return n, nrange, k, krange
end

# One concrete type for all materials, so collections of materials (e.g. the layers of a
# multilayer stack) are type-stable. The small Unions below are split by the compiler.
struct RefractiveMaterial
    name::String
    id::NTuple{3, String}             # (shelf, book, page), or empty strings
    reference::String
    notes::String                     # the NOTES (formerly COMMENTS) field
    n::Union{Nothing, Formula, LinearTable}  # refractive index data, or `nothing`
    k::Union{Nothing, LinearTable}           # extinction coefficient data, or `nothing`
    nrange::Tuple{Float64, Float64}   # wavelength range of `n` in µm (NaN if none)
    krange::Tuple{Float64, Float64}   # wavelength range of `k` in µm (NaN if none)
    thermal::Union{Nothing, ThermalDispersion}  # temperature coefficients of n, or `nothing`
    conditions::Dict{Symbol, Any}     # CONDITIONS (and legacy SPECS)
    properties::Dict{Symbol, Any}     # PROPERTIES
    data::Vector{Dict{Symbol, Any}}   # the raw DATA entries
end

"""
    RefractiveMaterial(shelf, book, page; database=RefractiveIndex.default_database())

Load the refractive index (n) and extinction coefficient (k) data of a page of the
[refractiveindex.info](https://refractiveindex.info/) database, identified by its shelf,
book, and page (as in the website's URLs). By default the page comes from the copy of the
database included with the package; pass a [`RefractiveIndex.Database`](@ref) to use
another one. Call the material at a wavelength to get n:

    m(λ)                         # λ in µm
    m(λ_with_units)              # any Unitful.jl length
    m(λ, "nm")                   # value and unit string
    m(2u"eV"), m(2, "eV")        # photon energy, frequency (THz) or wavenumber (cm⁻¹)
    m(λ; T=313.15)               # at another temperature in K (catalog glasses, see `dispersion`)

A photon energy E, frequency f or wavenumber ν̃ (a Unitful quantity, or a unit string
such as `"eV"`, `"meV"`, `"THz"`, `"Hz"`, `"cm-1"`, `"cm^-1"` or `"1/cm"`) is converted to
the vacuum wavelength λ = hc/E = c/f = 1/ν̃. Angular frequencies are rejected: Unitful.jl
treats `rad` as dimensionless, so ω in rad/s cannot be told apart from f in Hz; pass
f = ω/2π instead.

See also [`dispersion`](@ref), [`extinction`](@ref), [`permittivity`](@ref) and
[`λrange`](@ref).

Ids are matched as written in the catalog (`keys(database)`). If there is no such page,
spaces and underscores count as the same: most ids use underscores for spaces but a few
contain spaces, e.g. `RefractiveMaterial("organic", "C6H12_n_-_polymethylpentene", "Smith")`
loads the book `"C6H12_n - polymethylpentene"`. A page renamed in a newer release of the
database also loads by its old id, with a deprecation warning that gives the new id
(deprecation warnings are shown with `julia --depwarn=yes`, and in tests). `m.id` is the
id in the catalog. An id that is not found throws a `KeyError`; similar ids, if any, are
logged.

A page may give n and k as separate entries, with different wavelength ranges (e.g. n as
a formula and k as a table). They are combined into one material: `m.n` holds the n data
(a `RefractiveIndex.Formula` or `RefractiveIndex.LinearTable`) and `m.k` the k data (a
`LinearTable`), or `nothing` if the page has none. All materials have the same concrete
type, so a `Vector{RefractiveMaterial}` (e.g. the layers of a stack) is type-stable.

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
function RefractiveMaterial(shelf, book, page; database::Database=default_database())
    key = _resolve(database, (String(shelf), String(book), String(page)))
    metadata = database.nk[key]
    path = joinpath(database.root, "data", metadata.path)
    isfile(path) || error("Data file for $(join(key, '/')) not found: $path")
    return _load_material(path, string(key[2], " ($(metadata.name))"), key)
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
    notes = haskey(yaml, :NOTES) ? _text(yaml, :NOTES) : _text(yaml, :COMMENTS)
    # Older database releases store measurement conditions under SPECS; current releases
    # use CONDITIONS (temperature in K, pressure in Pa). Merge both, CONDITIONS winning.
    conditions = merge(_block(yaml, :SPECS), _block(yaml, :CONDITIONS))
    props = _block(yaml, :PROPERTIES)
    data = Dict{Symbol, Any}[Dict{Symbol, Any}(d) for d in something(get(yaml, :DATA, nothing), [])]
    n, nrange, k, krange = try
        _sources(data)
    catch e
        e isa ArgumentError ? throw(ArgumentError("$path: $(e.msg)")) : rethrow()
    end
    thermal = _thermal(props, conditions)
    return RefractiveMaterial(name, id, reference, notes, n, k, nrange, krange, thermal, conditions, props, data)
end

"""
    RefractiveMaterial(url::String; database=RefractiveIndex.default_database())

Extracts the shelf, book, and page from a refractiveindex.info URL and loads
the corresponding data from the local database (does not require an active internet connection).
The ids are matched as by `RefractiveMaterial(shelf, book, page)`.

!!! warning
    The refractiveindex.info website is regularly updated and may contain materials not yet
    available in the local copy of the database, which is updated on a roughly annual basis.
    To use a newer copy, clone the [database repository](https://github.com/polyanskiy/refractiveindex.info-database)
    and pass `database=RefractiveIndex.Database("path/to/database")`.

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C")
Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
  n: Gases formula, 0.4679–2.0587 µm
  k: none
```
"""
function RefractiveMaterial(url::String; database::Database=default_database())
    _url_path(url) == "n2" && throw(ArgumentError(
        "$url is a page of the n2 (nonlinear refractive index) database; load it with " *
        "NonlinearMaterial(url)."))
    query = _query_params(url)
    absent = filter(k -> !haskey(query, k), ["shelf", "book", "page"])
    isempty(absent) || throw(ArgumentError(
        "Invalid refractiveindex.info URL (no $(join(absent, ", ")) parameter): $url. " *
        "Expected e.g. https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C"))
    RefractiveMaterial(query["shelf"], query["book"], query["page"]; database)
end

# Fields renamed or removed in v0.6
function Base.getproperty(m::RefractiveMaterial, s::Symbol)
    if s === :λrange
        Base.depwarn("`m.λrange` is deprecated, use `λrange(m)` (or `λrange(m, :n)`, `λrange(m, :k)`).", :getproperty)
        return λrange(m)
    elseif s === :comment
        Base.depwarn("`m.comment` is deprecated, use `m.notes`.", :getproperty)
        return getfield(m, :notes)
    elseif s === :specs
        Base.depwarn("`m.specs` is deprecated, use `conditions(m)`.", :getproperty)
        return getfield(m, :conditions)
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
_describe(::LinearTable, (lo, hi)) = "tabulated, $(lo)–$(hi) µm"
_describe(f::Formula, (lo, hi)) = "$(formula_name(f)) formula, $(lo)–$(hi) µm"

function show(io::IO, ::MIME"text/plain", m::RefractiveMaterial)
    println(io, m.name)
    println(io, "  n: ", _describe(m.n, m.nrange))
    print(io, "  k: ", _describe(m.k, m.krange))
end

"""
    showmetadata([io::IO=stdout], rm::RefractiveMaterial)

Prints the metadata for the material `rm` to `io` (the terminal by default). `Notes` is
the `NOTES` field of the database file (called `COMMENTS` in releases up to 2026-05-24).

# Examples
```julia-repl
julia> showmetadata(RefractiveMaterial("main", "Ar", "Peck-15C"))
Name: Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
Reference: E. R. Peck and D. J. Fisher.
Dispersion of argon.
<a href="https://doi.org/10.1364/JOSA.54.001362"><i>J. Opt. Soc. Am.</i> <b>54</b>, 1362-1364 (1964)</a>
Notes: 15 °C, 760 torr (101.325 kPa)
n: Gases formula, 0.4679–2.0587 µm
k: none
Conditions: Dict{Symbol, Any}(:temperature => 288.15, :pressure => 101325)
```
"""
function showmetadata(io::IO, rm::RefractiveMaterial)
    println(io, "Name: ", rm.name)
    println(io, "Reference: ", rstrip(rm.reference))
    println(io, "Notes: ", rstrip(rm.notes))
    println(io, "n: ", _describe(rm.n, rm.nrange))
    println(io, "k: ", _describe(rm.k, rm.krange))
    println(io, "Conditions: ", rm.conditions)
    isempty(rm.properties) || println(io, "Properties: ", rm.properties)
end
showmetadata(rm::RefractiveMaterial) = showmetadata(stdout, rm)

"""
    conditions(rm::RefractiveMaterial)

Returns a `Dict` with the measurement conditions of the data of `rm` (the `CONDITIONS`
block of the database file), e.g. `:temperature` in K and `:pressure` in Pa.

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("main", "Ar", "Borzsonyi");

julia> conditions(Ar)
Dict{Symbol, Any} with 2 entries:
  :temperature => 273
  :pressure    => 100000
```

Pages from older database releases may instead carry a `SPECS` block with unit strings
such as `"15 °C"`; both are merged into the result.
"""
conditions(rm::RefractiveMaterial) = getfield(rm, :conditions)

"""
    specifications(rm::RefractiveMaterial)

Deprecated alias of [`conditions`](@ref), the name used by the database.
"""
function specifications(rm::RefractiveMaterial)
    Base.depwarn("`specifications(m)` is deprecated, use `conditions(m)`.", :specifications)
    return conditions(rm)
end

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
    dispersion(m::RefractiveMaterial, λ; extrapolate=false, T=nothing)

Returns the refractive index of the material `m` at the wavelength `λ` (in µm, or a Unitful
length). Same as `m(λ)`. Throws an `ArgumentError` if `m` has no refractive index data and
a `DomainError` if `λ` is outside its range, unless `extrapolate=true` (see
[`RefractiveMaterial`](@ref) for the caveats).

`λ` may also be a value and a unit string (`dispersion(m, 532, "nm")`), or a photon energy,
frequency or wavenumber, as a Unitful quantity or with a unit string
(`dispersion(m, 2u"eV")`, `dispersion(m, 500, "THz")`, `dispersion(m, 20000, "cm-1")`),
converted to the vacuum wavelength. The same holds for [`extinction`](@ref) and
[`permittivity`](@ref).

# Temperature

By default the index is that of the data, at the temperature `conditions(m)[:temperature]`
(K). Catalog glasses (shelf `specs`: SCHOTT, OHARA, CDGM, HOYA, HIKARI, SUMITA) give
temperature coefficients (`m.thermal`, from the `thermal_dispersion` property), and
`T` evaluates the index at another temperature: `T` in kelvin, or a Unitful temperature such
as `40u"°C"`. The change is computed with the SCHOTT model (Technical Information TIE-19),
whose constants the catalogs list for each glass:

- The result is the index **relative to air** at temperature `T` and normal pressure
  (101 325 Pa), like the catalog value at the reference temperature: the change of the
  absolute index is applied and the result is divided by the index of air at `T` (TIE-19
  eqs. 3–9). Its temperature coefficient is the `Δn_rel/ΔT` of the glass data sheets.
- `T = conditions(m)[:temperature]` returns the data value exactly.
- The model is stated valid from -100 °C to +140 °C, and from 0.365 to 1.014 µm.
  Temperatures outside -100 °C to +140 °C, and wavelengths at or below the resonance
  wavelength λ_TK of the model, throw a `DomainError` unless `extrapolate=true`; the
  wavelength is otherwise checked against the range of the n data, as without `T`.

Throws an `ArgumentError` if `T` is given and `m` has no temperature coefficients.

# Examples
```julia-repl
julia> NBK7 = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7");

julia> conditions(NBK7)[:temperature]
293

julia> NBK7(0.58756), NBK7(0.58756; T=293)
(1.5168001097398938, 1.5168001097398938)

julia> NBK7(0.58756; T=333.15)
1.5169156887390853

julia> using Unitful

julia> NBK7(587.56u"nm"; T=60u"°C")
1.5169156887390853
```
"""
function dispersion(m::RefractiveMaterial, λ::Real; extrapolate::Bool=false,
                    T::Union{Nothing, Real, AbstractQuantity}=nothing)
    n = m.n
    n === nothing && _throw_no_data(m, "refractive index")
    λ = Float64(λ)
    extrapolate || _inrange(λ, m.nrange) || _throw_range(m, λ, m.nrange, "refractive index")
    T === nothing && return n(λ)
    return _at_temperature(m, n(λ), λ, _kelvin(T), extrapolate)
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
    permittivity(m::RefractiveMaterial, λ; convention=:physics, extrapolate=false, T=nothing)

Returns the complex relative permittivity ε = (n ± ik)² of the material `m` at the
wavelength `λ` (in µm, or a Unitful length). If `m` has no extinction data, k = 0.

The sign of the imaginary part depends on the time convention of the fields:

- `convention=:physics` (default): fields ∝ exp(-iωt), ε = (n + ik)², Im(ε) ≥ 0 for
  absorbing media.
- `convention=:engineering`: fields ∝ exp(+jωt), ε = (n - jk)², Im(ε) ≤ 0 for absorbing
  media.

Throws a `DomainError` if `λ` is outside the range of the n or k data, unless
`extrapolate=true` (see [`RefractiveMaterial`](@ref) for the caveats).

`T` evaluates n at another temperature, as in [`dispersion`](@ref); k has no temperature
model and is the value of the data.

# Examples
```julia-repl
julia> SiO = RefractiveMaterial("main", "SiO", "Hass");

julia> permittivity(SiO, 0.6)
3.8633404437869827 + 0.003931076923076923im

julia> permittivity(SiO, 0.6; convention=:engineering)
3.8633404437869827 - 0.003931076923076923im
```
"""
function permittivity(m::RefractiveMaterial, λ::Real; convention::Symbol=:physics, extrapolate::Bool=false,
                      T::Union{Nothing, Real, AbstractQuantity}=nothing)
    convention in (:physics, :engineering) ||
        throw(ArgumentError("convention must be :physics or :engineering, got $(repr(convention))"))
    n = dispersion(m, λ; extrapolate, T)
    k = m.k === nothing ? 0.0 : extinction(m, λ; extrapolate)
    ñ = convention === :physics ? complex(n, k) : complex(n, -k)
    return ñ * ñ
end

# Methods for wavelengths with units (Unitful quantities, unit strings) are in units.jl
(m::RefractiveMaterial)(λ; kw...) = dispersion(m, λ; kw...)
(m::RefractiveMaterial)(λ, unit::AbstractString; kw...) = dispersion(m, λ, unit; kw...)
