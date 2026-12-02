## Unit conversions for wavelength and spectral coordinates
#
# Converts `(value, "unit")` pairs to vacuum wavelength in µm, supporting length, photon
# energy (`λ = hc/E`), frequency (`λ = c/f`), and spectroscopic wavenumber (`λ = 1/ν̃`).
# Unitful quantities convert via `ext/RefractiveIndexUnitfulExt.jl`.

# Exact 2019 SI conversion factors from `h`, `c`, and `e`
const HC_EV_UM = 6.62607015e-34 * 299792458 / 1.602176634e-19 * 1e6
const C_UM_THZ = 299.792458

# Convert a plain number (µm) or, with Unitful loaded, a spectral quantity to µm
_µm(λ::Real) = Float64(λ)
_µm(λ) = throw(ArgumentError(
    "Expected a wavelength in µm (a Real) or a Unitful spectral quantity, got $(repr(λ))"))

_unitful_ext() = Base.get_extension(@__MODULE__, :RefractiveIndexUnitfulExt)

# Precomputed string-unit conversion: `factor * x` for lengths, `factor / x` for reciprocal units
struct UnitConversion
    reciprocal::Bool
    factor::Float64
end

@inline _apply(c::UnitConversion, x::Real) = c.reciprocal ? c.factor / x : x * c.factor

# Common units; with Unitful loaded, other strings are parsed once under a lock
const UNIT_STRINGS = Dict{String, UnitConversion}(
    # lengths
    "nm" => UnitConversion(false, 1e-3), "um" => UnitConversion(false, 1.0),
    "μm" => UnitConversion(false, 1.0), "µm" => UnitConversion(false, 1.0),
    "mm" => UnitConversion(false, 1e3), "cm" => UnitConversion(false, 1e4),
    "m" => UnitConversion(false, 1e6), "Å" => UnitConversion(false, 1e-4),
    "pm" => UnitConversion(false, 1e-6),
    # photon energies and frequencies
    "eV" => UnitConversion(true, HC_EV_UM), "meV" => UnitConversion(true, HC_EV_UM / 1e-3),
    "THz" => UnitConversion(true, C_UM_THZ), "PHz" => UnitConversion(true, C_UM_THZ / 1e3),
    "GHz" => UnitConversion(true, C_UM_THZ / 1e-3), "Hz" => UnitConversion(true, C_UM_THZ / 1e-12),
    # spectroscopic wavenumbers ("cm-1" is not valid `uparse` syntax)
    "cm-1" => UnitConversion(true, 1e4), "cm^-1" => UnitConversion(true, 1e4),
    "cm⁻¹" => UnitConversion(true, 1e4), "1/cm" => UnitConversion(true, 1e4),
)
const PARSED_UNITS = Dict{String, UnitConversion}()
const PARSED_UNITS_LOCK = ReentrantLock()

function UnitConversion(str::AbstractString)
    c = get(UNIT_STRINGS, str, nothing)
    c === nothing || return c
    ext = _unitful_ext()
    ext === nothing && throw(ArgumentError(
        "Unknown unit \"$str\". Use one of $(join(sort!(collect(keys(UNIT_STRINGS))), ", ")), " *
        "or run `using Unitful` to parse arbitrary Unitful.jl unit strings."))
    @lock PARSED_UNITS_LOCK get!(() -> ext.parse_unit(str), PARSED_UNITS, str)
end

_wavelength(x::Real, str::AbstractString) = _apply(UnitConversion(str), x)

for f in (:dispersion, :extinction, :permittivity)
    @eval $f(m::RefractiveMaterial, λ::Number; kw...) = $f(m, _µm(λ); kw...)
    @eval $f(m::RefractiveMaterial, λ::Real, unit::AbstractString; kw...) = $f(m, _wavelength(λ, unit); kw...)
end
