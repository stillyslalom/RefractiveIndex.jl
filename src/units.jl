## Wavelengths with units
#
# `m(λ)`, `dispersion`, `extinction` and `permittivity` take a wavelength in µm, a Unitful
# quantity, or a value and a unit string. Besides lengths, the quantity may be a photon
# energy E, a frequency f or a wavenumber ν̃, converted to the vacuum wavelength
# λ = hc/E = c/f = 1/ν̃.

# hc in eV⋅µm and c in µm⋅THz, from the exact SI values of h, c and e in Unitful
# (equal to the correctly rounded values of 6.62607015e-34 * 299792458 / 1.602176634e-19 * 1e6
# and 299792458 / 1e6).
const HC_EV_UM = ustrip(Float64, u"eV*μm", Unitful.h * Unitful.c0)
const C_UM_THZ = ustrip(Float64, u"μm*THz", Unitful.c0)

const LENGTH_DIM = typeof(dimension(u"m"))
const ENERGY_DIM = typeof(dimension(u"J"))
const FREQUENCY_DIM = typeof(dimension(u"Hz"))
const WAVENUMBER_DIM = typeof(dimension(u"m^-1"))

# The vacuum wavelength in µm of a Unitful quantity. Each method converts to the unit
# given, so the common inputs (eV, THz, cm⁻¹) are not rescaled before the division.
_wavelength(x::AbstractQuantity) = _wavelength(x, dimension(x))
_wavelength(x, ::LENGTH_DIM) = ustrip(Float64, u"μm", x)
_wavelength(x, ::ENERGY_DIM) = (_check_angle(x); HC_EV_UM / ustrip(Float64, u"eV", x))
_wavelength(x, ::FREQUENCY_DIM) = (_check_angle(x); C_UM_THZ / ustrip(Float64, u"THz", x))
_wavelength(x, ::WAVENUMBER_DIM) = (_check_angle(x); 1e4 / ustrip(Float64, u"cm^-1", x))
_wavelength(x, _) = _throw_dimension(x)

@noinline _throw_dimension(x) = throw(ArgumentError(
    "Expected a wavelength (length), photon energy, frequency or wavenumber, got $x " *
    "(dimension $(dimension(x)))"))

# Unitful treats angles (rad, °) as dimensionless, so an angular frequency ω in rad/s has
# the dimension of a frequency in Hz, and an angular wavenumber in rad/m that of 1/λ. Taken
# as f or 1/λ, they would give a wavelength 2π times too long. Rather than guess, units with
# an angle are rejected, as are `Hz2π`, `rps` and `rpm`, which Unitful defines through 2π
# rad. All of these are known from the type of the quantity, so the check costs nothing.
_isangle(::Unitful.Unit{name, D}) where {name, D} =
    D === NoDims || name in (:AngHertz, :RevolutionsPerSecond, :RevolutionsPerMinute)
_hasangle(::Unitful.Units{N}) where {N} = any(_isangle, N)
_check_angle(x) = _hasangle(unit(x)) ? _throw_angle(x) : nothing

@noinline _throw_angle(x) = throw(ArgumentError(
    "Ambiguous spectral unit $(unit(x)): angles (rad, °) are dimensionless in " *
    "Unitful.jl, so an angular frequency ω (rad/s) or angular wavenumber (rad/m) cannot be " *
    "told apart from a frequency f (Hz) or wavenumber 1/λ, and would give a wavelength " *
    "off by 2π. Convert to a frequency or wavenumber first, e.g. ω / 2π in Hz."))

# A unit string: λ = factor * x for lengths, λ = factor / x for energies, frequencies and
# wavenumbers, where factor is the wavelength in µm for x = 1 in either case.
struct UnitConversion
    reciprocal::Bool
    factor::Float64
end

const SPECTRAL_DIMS = Union{LENGTH_DIM, ENERGY_DIM, FREQUENCY_DIM, WAVENUMBER_DIM}

function UnitConversion(u)
    q = 1.0 * u
    q isa AbstractQuantity && dimension(q) isa SPECTRAL_DIMS || throw(ArgumentError(
        "\"$u\" is not a unit of length (wavelength), photon energy, frequency or wavenumber"))
    return UnitConversion(!(dimension(q) isa LENGTH_DIM), _wavelength(q))
end

@inline _apply(c::UnitConversion, x::Real) = c.reciprocal ? c.factor / x : x * c.factor

# Common units are in a constant table; others are parsed by Unitful once and cached.
# The cache is locked, as materials may be evaluated from several threads.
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
    # wavenumbers ("cm-1" does not parse as a Unitful expression)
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
