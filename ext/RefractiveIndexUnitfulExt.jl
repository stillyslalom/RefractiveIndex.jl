module RefractiveIndexUnitfulExt

# Converts Unitful quantities to vacuum wavelength in µm, supporting length, photon energy
# (`λ = hc/E`), frequency (`λ = c/f`), and spectroscopic wavenumber (`λ = 1/ν̃`)

using RefractiveIndex
using RefractiveIndex: HC_EV_UM, C_UM_THZ, UnitConversion
using Unitful: Unitful, @u_str, uparse, ustrip, unit, dimension, NoDims, AbstractQuantity
using PrecompileTools: @compile_workload

const LENGTH_DIM = typeof(dimension(u"m"))
const ENERGY_DIM = typeof(dimension(u"J"))
const FREQUENCY_DIM = typeof(dimension(u"Hz"))
const WAVENUMBER_DIM = typeof(dimension(u"m^-1"))
const SPECTRAL_DIMS = Union{LENGTH_DIM, ENERGY_DIM, FREQUENCY_DIM, WAVENUMBER_DIM}

RefractiveIndex._µm(x::AbstractQuantity) = _wavelength(x, dimension(x))
RefractiveIndex._kelvin(T::AbstractQuantity) = ustrip(Float64, u"K", T)
RefractiveIndex._pascal(p::AbstractQuantity) = ustrip(Float64, u"Pa", p)

# Convert directly through eV, THz, and cm⁻¹ to avoid intermediate rescaling on common inputs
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

# Parse a unit string missing from `UNIT_STRINGS` (called by `UnitConversion(str)`)
function parse_unit(str::AbstractString)
    u = try
        uparse(str)
    catch e
        throw(ArgumentError("Cannot parse unit \"$str\": " * sprint(showerror, e)))
    end
    q = 1.0 * u
    q isa AbstractQuantity && dimension(q) isa SPECTRAL_DIMS || throw(ArgumentError(
        "\"$u\" is not a unit of length, photon energy, frequency, or wavenumber"))
    return UnitConversion(!(dimension(q) isa LENGTH_DIM), RefractiveIndex._µm(q))
end

@compile_workload begin
    m = RefractiveMaterial(; n=([0.5u"μm", 700u"nm"], [1.5, 1.49]))
    m(550u"nm"); m(2u"eV"); m(500u"THz"); m(16000u"cm^-1")
end

end
