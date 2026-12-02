parse_numbers(str) = parse.(Float64, split(string(str)))

function _formula(datum)
    type = string(datum[:type])
    m = match(r"^formula (\d)$", type)
    m === nothing && throw(ArgumentError("Unsupported dispersion formula \"$type\""))
    f = Formula(parse(Int, m[1]), parse_numbers(datum[:coefficients]))
    λmin, λmax = parse_numbers(datum[:wavelength_range])
    return f, (λmin, λmax)
end

const NO_RANGE = (NaN, NaN)

# Extract `n` and `k` sources and their wavelength intervals from YAML `DATA` entries.
# Each quantity uses the first entry that defines it (e.g. formula `n` + tabulated `k`).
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

# Non-parametric concrete type so heterogeneous `Vector{RefractiveMaterial}` collections
# (such as multilayer thin-film stacks) compile via small-Union splitting without boxing.
struct RefractiveMaterial
    name::String
    id::NTuple{3, String}                       # (shelf, book, page), or ("", "", "")
    reference::String
    notes::String                               # NOTES (formerly COMMENTS)
    n::Union{Nothing, Formula, LinearTable}
    k::Union{Nothing, LinearTable}
    nrange::Tuple{Float64, Float64}             # valid λ range of `n` in µm (NaN if absent)
    krange::Tuple{Float64, Float64}             # valid λ range of `k` in µm (NaN if absent)
    thermal::Union{Nothing, ThermalDispersion}  # dn/dT parameters for `n`
    conditions::Dict{Symbol, Any}               # CONDITIONS (merged with legacy SPECS)
    properties::Dict{Symbol, Any}               # PROPERTIES
    data::Vector{Dict{Symbol, Any}}             # raw YAML DATA entries
end

"""
    RefractiveMaterial(shelf, book, page; database=RefractiveIndex.default_database())

Load refractive index (`n`) and extinction coefficient (`k`) data from the
[refractiveindex.info](https://refractiveindex.info/) database for the specified `shelf`,
`book`, and `page`. Pass a [`RefractiveIndex.Database`](@ref) via `database` to query an
external database directory instead of the bundled release.

Calling the returned `RefractiveMaterial` evaluates `n` at a given wavelength or spectral
coordinate:

    m(λ)                         # wavelength in µm
    m(λ_unitful)                 # any Unitful.jl length
    m(λ, "nm")                   # numeric value + unit string
    m(2u"eV"), m(2, "eV")        # photon energy, frequency (THz), or wavenumber (cm⁻¹)
    m(λ; T=313.15)               # temperature-adjusted index in K (see `dispersion`)

Photon energies `E`, frequencies `f`, and spectroscopic wavenumbers `ν̃` (as Unitful
quantities or unit strings such as `"eV"`, `"meV"`, `"THz"`, `"Hz"`, `"cm-1"`, `"cm^-1"`,
or `"1/cm"`) are converted to vacuum wavelength via `λ = hc/E = c/f = 1/ν̃`. Angular units
(`rad/s`, `rad/m`, `Hz2π`, `rps`) throw an `ArgumentError`: because Unitful.jl treats `rad`
as dimensionless, `ω` cannot be distinguished from `f = ω/2π` by dimension alone.

See also [`dispersion`](@ref), [`extinction`](@ref), [`permittivity`](@ref), and
[`λrange`](@ref).

Catalog IDs (`keys(database)`) are matched exact-first, falling back to treating spaces and
underscores interchangeably (for example,
`RefractiveMaterial("organic", "C6H12_n_-_polymethylpentene", "Smith")` resolves the book
`"C6H12_n - polymethylpentene"`). Pages renamed in newer database releases also resolve via
their former IDs with a deprecation warning. `m.id` stores the canonical `(shelf, book, page)`
tuple. Unknown IDs log close matches (when available) before throwing a `KeyError`.

When a page provides `n` and `k` in separate `DATA` entries (such as a dispersion formula
for `n` and a table for `k`, potentially with different wavelength intervals), both are
merged into a single `RefractiveMaterial` with `m.n` (`Formula` or `LinearTable`) and `m.k`
(`LinearTable`), or `nothing` when absent.

Evaluating outside a quantity's valid wavelength range throws a `DomainError`. Pass
`extrapolate=true` to evaluate dispersion formulas beyond their stated bounds or clamp
tabulated data to its endpoint values.

!!! warning
    Dispersion formulas are empirical fits that can diverge or fail (for example, taking
    `sqrt` of a negative value) outside their fitted interval, while tabulated data is held
    constant past its endpoints. Verify extrapolated values before relying on them.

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

# Empty YAML keys (`NOTES:`) parse as `nothing`; normalize to `""` / empty `Dict`
_text(yaml, key) = string(something(get(yaml, key, nothing), ""))
_block(yaml, key) = Dict{Symbol, Any}(something(get(yaml, key, nothing), Dict{Symbol, Any}()))

function _load_material(path, name, id=("", "", ""))
    yaml = try
        YAML.load_file(path; dicttype=Dict{Symbol, Any})
    catch e
        error("Failed to load $path: ", sprint(showerror, e))
    end
    reference = _text(yaml, :REFERENCES)
    # Upstream `develop` renamed `COMMENTS` to `NOTES`
    notes = haskey(yaml, :NOTES) ? _text(yaml, :NOTES) : _text(yaml, :COMMENTS)
    # Merge legacy `SPECS` with `CONDITIONS` (giving precedence to `CONDITIONS`)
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

Extract `(shelf, book, page)` from a refractiveindex.info URL and load the corresponding
entry from the local database (no internet connection required).

!!! warning
    The refractiveindex.info website may include entries added since the bundled database
    release (`RefractiveIndex.DB_VERSION`). To use newer upstream data, clone the
    [database repository](https://github.com/polyanskiy/refractiveindex.info-database) and
    pass `database=RefractiveIndex.Database("path/to/database")`.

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
        "$url is an n2 (nonlinear refractive index) URL; load it with NonlinearMaterial(url)."))
    query = _query_params(url)
    absent = filter(k -> !haskey(query, k), ["shelf", "book", "page"])
    isempty(absent) || throw(ArgumentError(
        "Invalid refractiveindex.info URL (missing $(join(absent, ", "))): $url. " *
        "Expected e.g. https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C"))
    RefractiveMaterial(query["shelf"], query["book"], query["page"]; database)
end

# Deprecated v0.5 field aliases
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

Print the metadata for material `rm` to `io` (`stdout` by default).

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

Return a `Dict{Symbol, Any}` of measurement conditions for `rm` (from the YAML `CONDITIONS`
block, merged with any legacy `SPECS` entries), such as `:temperature` (in K) and
`:pressure` (in Pa).

# Examples
```julia-repl
julia> Ar = RefractiveMaterial("main", "Ar", "Borzsonyi");

julia> conditions(Ar)
Dict{Symbol, Any} with 2 entries:
  :temperature => 273
  :pressure    => 100000
```
"""
conditions(rm::RefractiveMaterial) = getfield(rm, :conditions)

"""
    specifications(rm::RefractiveMaterial)

Deprecated alias for [`conditions`](@ref).
"""
function specifications(rm::RefractiveMaterial)
    Base.depwarn("`specifications(m)` is deprecated, use `conditions(m)`.", :specifications)
    return conditions(rm)
end

"""
    properties(rm::RefractiveMaterial)

Return a `Dict{Symbol, Any}` of material properties from the YAML `PROPERTIES` block (or an
empty `Dict` if absent), such as `:nd`, `:Vd`, `:glass_code`, `:density`, and
`:thermal_dispersion` for optical catalog glasses.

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

Return the valid wavelength interval `(λmin, λmax)` in µm for `m`:

- `:n`: refractive index range (valid domain of [`dispersion`](@ref)).
- `:k`: extinction coefficient range (valid domain of [`extinction`](@ref)).
- `:nk` (default): overlapping range across all quantities present on `m` (valid domain of
  [`permittivity`](@ref) when `n` is present).

Throws an `ArgumentError` if `m` lacks data for `quantity`, or if `quantity == :nk` and the
`n` and `k` ranges are disjoint.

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
            "Disjoint n ($(m.nrange[1])–$(m.nrange[2]) µm) and k ($(m.krange[1])–$(m.krange[2]) µm) " *
            "wavelength ranges for $(m.name); query λrange(m, :n) or λrange(m, :k) separately."))
        return (lo, hi)
    end
    throw(ArgumentError("quantity must be :n, :k, or :nk, got $(repr(quantity))"))
end

@noinline _throw_no_data(m, what) = throw(ArgumentError("$(m.name) has no $what data"))

# Allow floating-point rounding tolerance at range endpoints (e.g. after unit conversion)
@inline _inrange(λ, (lo, hi)) = (lo <= λ <= hi) || isapprox(λ, lo) || isapprox(λ, hi)

@noinline _throw_range(m, λ, (lo, hi), what) = throw(DomainError(λ,
    "λ = $λ µm is outside the $what data range $(lo)–$(hi) µm of $(m.name). " *
    "Pass `extrapolate=true` to evaluate outside this range (see `RefractiveMaterial` docs)."))

## Evaluation

"""
    dispersion(m::RefractiveMaterial, λ; extrapolate=false, T=nothing)

Return the refractive index `n` of material `m` at wavelength `λ` (equivalent to `m(λ)`).
Throws an `ArgumentError` if `m` has no refractive index data, and a `DomainError` if `λ`
falls outside `λrange(m, :n)` unless `extrapolate=true` (see [`RefractiveMaterial`](@ref)).

`λ` may be given in µm (`Real`), as a Unitful length/energy/frequency/wavenumber
(`dispersion(m, 532u"nm")`, `dispersion(m, 2u"eV")`), or with a unit string
(`dispersion(m, 532, "nm")`, `dispersion(m, 500, "THz")`, `dispersion(m, 20000, "cm-1")`).
[`extinction`](@ref) and [`permittivity`](@ref) accept the same spectral inputs.

# Temperature dependence

When `T=nothing` (default), `dispersion` returns the catalog index at its reference
temperature `conditions(m)[:temperature]` (in K). For catalog glasses with SCHOTT thermal
dispersion coefficients (`m.thermal`, parsed from `properties(m)[:thermal_dispersion]`),
passing `T` (in K or any Unitful temperature such as `40u"°C"`) evaluates the
temperature-shifted index via the SCHOTT TIE-19 model:

- Returns the refractive index **relative to ambient air** at temperature `T` and standard
  pressure (101.325 kPa), matching glass catalog conventions (`Δn_rel/ΔT` in data sheets;
  TIE-19 eqs. 3–9).
- Evaluating at `T = conditions(m)[:temperature]` reproduces `m(λ)` identically.
- Throws a `DomainError` when `T` falls outside the TIE-19 validity range (-100 °C to
  +140 °C) or when `λ ≤ |λ_TK|` (the thermal pole wavelength), unless `extrapolate=true`.

Throws an `ArgumentError` if `T` is specified for a material without `formula A` thermal
dispersion coefficients.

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

Return the extinction coefficient `k` of material `m` at wavelength `λ` (in µm, as a Unitful
spectral quantity, or with a unit string). Throws an `ArgumentError` if `m` has no
extinction data, and a `DomainError` if `λ` falls outside `λrange(m, :k)` unless
`extrapolate=true`.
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

Return the complex relative permittivity `ε = (n ± ik)²` of material `m` at wavelength `λ`
(taking `k = 0` when `m` has no extinction data).

The sign of the imaginary part follows the chosen harmonic time dependence:

- `convention=:physics` (default): `exp(-iωt)` fields, `ε = (n + ik)²` (`Im(ε) ≥ 0` for
  lossy media).
- `convention=:engineering`: `exp(+jωt)` fields, `ε = (n - jk)²` (`Im(ε) ≤ 0` for lossy
  media).

Throws a `DomainError` if `λ` falls outside the valid range of `n` or `k` unless
`extrapolate=true`. Passing `T` adjusts `n` for temperature as in [`dispersion`](@ref),
leaving `k` at its tabulated value.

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

# Unitful and unit-string methods are defined in units.jl
(m::RefractiveMaterial)(λ; kw...) = dispersion(m, λ; kw...)
(m::RefractiveMaterial)(λ, unit::AbstractString; kw...) = dispersion(m, λ, unit; kw...)
