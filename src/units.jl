## Unit conversions for wavelength and spectral coordinates
#
# Converts Unitful quantities and `(value, "unit")` pairs to vacuum wavelength in µm,
# supporting length, photon energy (`λ = hc/E`), frequency (`λ = c/f`), and spectroscopic
# wavenumber (`λ = 1/ν̃`).

# Exact 2019 SI conversion factors derived from Unitful's `h`, `c0`, and `e`
const HC_EV_UM = ustrip(Float64, u"eV*μm", Unitful.h * Unitful.c0)
const C_UM_THZ = ustrip(Float64, u"μm*THz", Unitful.c0)

const LENGTH_DIM = typeof(dimension(u"m"))
const ENERGY_DIM = typeof(dimension(u"J"))
const FREQUENCY_DIM = typeof(dimension(u"Hz"))
const WAVENUMBER_DIM = typeof(dimension(u"m^-1"))

# Convert directly through eV, THz, and cm⁻¹ to avoid intermediate rescaling on common inputs
_wavelength(x::AbstractQuantity) = _wavelength(x, dimension(x))
_wavelength(x, ::LENGTH_DIM) = ustrip(Float64, u"μm", x)
_wavelength(x, ::ENERGY_DIM) = (_check_angle(x); HC_EV_UM / ustrip(Float64, u"eV", x))
_wavelength(x, ::FREQUENCY_DIM) = (_check_angle(x); C_UM_THZ / ustrip(Float64, u"THz", x))
_wavelength(x, ::WAVENUMBER_DIM) = (_check_angle(x); 1e4 / ustrip(Float64, u"cm^-1", x))
_wavelength(x, _) = _throw_dimension(x)

@noinline _throw_dimension(x) = throw(ArgumentError(
    "Expected a wavelength (length), photon energy, frequency, or wavenumber, got $x " *
    "(dimension $(dimension(x)))"))

# Unitful treats plane angles (`rad`, `°`) as dimensionless (`NoDims`), giving `rad/s` and
# `rad/m` the same dimensions as `Hz` and `m^-1` while differing by 2π. Reject angular unit
# factors (plus `Hz2π`, `rps`, and `rpm`) via compile-time unit type inspection.
_isangle(::Unitful.Unit{name, D}) where {name, D} =
    D === NoDims || name in (:AngHertz, :RevolutionsPerSecond, :RevolutionsPerMinute)
_hasangle(::Unitful.Units{N}) where {N} = any(_isangle, N)
_check_angle(x) = _hasangle(unit(x)) ? _throw_angle(x) : nothing

@noinline _throw_angle(x) = throw(ArgumentError(
    "Ambiguous angular unit $(unit(x)): Unitful.jl treats angles (rad, °) as dimensionless, " *
    "so angular frequency ω (rad/s) and angular wavenumber (rad/m) share dimensions with " *
    "frequency f (Hz) and wavenumber 1/λ, differing by 2π. Convert to cyclic units first " *
    "(e.g. ω / 2π in Hz)."))

# Precomputed string-unit conversion: `factor * x` for lengths, `factor / x` for reciprocal units
struct UnitConversion
    reciprocal::Bool
    factor::Float64
end

const SPECTRAL_DIMS = Union{LENGTH_DIM, ENERGY_DIM, FREQUENCY_DIM, WAVENUMBER_DIM}

function UnitConversion(u)
    q = 1.0 * u
    q isa AbstractQuantity && dimension(q) isa SPECTRAL_DIMS || throw(ArgumentError(
        "\"$u\" is not a unit of length, photon energy, frequency, or wavenumber"))
    return UnitConversion(!(dimension(q) isa LENGTH_DIM), _wavelength(q))
end

@inline _apply(c::UnitConversion, x::Real) = c.reciprocal ? c.factor / x : x * c.factor

# Fast-path table for common units; arbitrary Unitful strings are parsed once under a lock
const UNIT_STRINGS = Dict{String, UnitConversion}(
    # lengths
    "nm" => UnitConversion(false, 1e-3), "um" => UnitConversion(false, 1.0),
    "μm" => UnitConversion(false, 1.0), "µm" => UnitConversion(false, 1.0),
    "mm" => UnitConversion(false, 1e3), "cm" => UnitConversion(false, 1e4),
    "m" => UnitConversion(false, 1e6), "Å" => UnitConversion(false, 1e-4),
    "pm" => UnitConversion(false, 1e-6),
    # photon energies and frequencies
    "eV" => UnitConversion(u"eV"), "meV" => UnitConversion(u"meV"),
    "THz" => UnitConversion(u"THz"), "PHz" => UnitConversion(u"PHz"),
    "GHz" => UnitConversion(u"GHz"), "Hz" => UnitConversion(u"Hz"),
    # spectroscopic wavenumbers ("cm-1" is not valid `uparse` syntax)
    "cm-1" => UnitConversion(u"cm^-1"), "cm^-1" => UnitConversion(u"cm^-1"),
    "cm⁻¹" => UnitConversion(u"cm^-1"), "1/cm" => UnitConversion(u"cm^-1"),
)
const PARSED_UNITS = Dict{String, UnitConversion}()
const PARSED_UNITS_LOCK = ReentrantLock()

function UnitConversion(str::AbstractString)
    c = get(UNIT_STRINGS, str, nothing)
    c === nothing || return c
    @lock PARSED_UNITS_LOCK get!(PARSED_UNITS, str) do
        u = try
            uparse(str)
        catch e
            throw(ArgumentError("Cannot parse unit \"$str\": " * sprint(showerror, e)))
        end
        UnitConversion(u)
    end
end

_wavelength(x::Real, str::AbstractString) = _apply(UnitConversion(str), x)

for f in (:dispersion, :extinction, :permittivity)
    @eval $f(m::RefractiveMaterial, λ::AbstractQuantity; kw...) = $f(m, _wavelength(λ); kw...)
    @eval $f(m::RefractiveMaterial, λ::Real, unit::AbstractString; kw...) = $f(m, _wavelength(λ, unit); kw...)
end
