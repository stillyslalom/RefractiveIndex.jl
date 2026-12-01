# Temperature dependence of the refractive index of catalog glasses: `thermal_dispersion`
# entries of `type: formula A` in the PROPERTIES block. These are the six constants
# D0 D1 D2 E0 E1 λ_TK of the SCHOTT dn/dT model (SCHOTT Technical Information TIE-19, the
# `TD` line of Zemax AGF catalogs), with the reference temperature T0 in the CONDITIONS block.

"""
    ThermalDispersion

The temperature coefficients of the refractive index of a glass (a `thermal_dispersion`
entry of type `formula A`): the constants `D0`, `D1`, `D2`, `E0`, `E1` and `λtk` (µm) of the
SCHOTT model (Technical Information TIE-19), and the reference temperature `T0` (K) of the
refractive index data. The change of the absolute refractive index from `T0` to `T` is

    Δn_abs(λ, T) = (n² - 1) / 2n · (D0 ΔT + D1 ΔT² + D2 ΔT³ + (E0 ΔT + E1 ΔT²) / (λ² - λtk²))

with ΔT = T - T0 and n = n(λ, T0).
"""
struct ThermalDispersion
    D0::Float64
    D1::Float64
    D2::Float64
    E0::Float64
    E1::Float64
    λtk::Float64   # µm
    T0::Float64    # K
end

# Temperature range of the model in K: -100 °C to +140 °C (SCHOTT TIE-19)
const THERMAL_T_RANGE = (173.15, 413.15)

# The temperature model of a page, or `nothing`. The first `formula A` entry with six
# coefficients is used, with the reference temperature of the CONDITIONS block. Other types
# (`constant`, `dn/dT`: single values, at unspecified wavelengths and conventions) and
# malformed entries are ignored, so they never prevent loading the page.
function _thermal(props, conditions)
    entries = get(props, :thermal_dispersion, nothing)
    entries isa AbstractVector || return nothing
    T0 = get(conditions, :temperature, nothing)
    T0 isa Real || return nothing
    for e in entries
        e isa AbstractDict && get(e, :type, nothing) == "formula A" || continue
        c = tryparse.(Float64, split(string(get(e, :coefficients, ""))))
        length(c) == 6 && !any(isnothing, c) || continue
        return ThermalDispersion(c..., Float64(T0))
    end
    return nothing
end

# Change of the absolute refractive index from T0 to T (K) at λ (µm), for n0 = n(λ, T0)
@inline function _Δn_abs(t::ThermalDispersion, n0, λ, T)
    ΔT = T - t.T0
    return (n0^2 - 1) / (2n0) *
           (ΔT * (t.D0 + ΔT * (t.D1 + ΔT * t.D2)) + ΔT * (t.E0 + ΔT * t.E1) / (λ^2 - t.λtk^2))
end

# Refractive index of air at λ (µm), T (K) and normal pressure 101 325 Pa, as given in
# SCHOTT TIE-19 (Edlén 1953 at 15 °C, with the temperature dependence of a perfect gas)
@inline function _n_air(λ, T)
    σ2 = 1 / λ^2
    n15 = (6432.8 + 2949810 / (146 - σ2) + 25540 / (41 - σ2)) * 1e-8   # n - 1 at 15 °C
    return 1 + n15 / (1 + 3.4785e-3 * (T - 288.15))
end

# Index relative to air at T, from the index n0 relative to air at T0 (TIE-19 eqs. 3–5):
# n_rel(T) = (n0 n_air(T0) + Δn_abs) / n_air(T), written to return n0 exactly at T = T0
@inline function _n_at(t::ThermalDispersion, n0, λ, T)
    a0, a = _n_air(λ, t.T0), _n_air(λ, T)
    return n0 + (n0 * (a0 - a) + _Δn_abs(t, n0, λ, T)) / a
end

_kelvin(T::Real) = Float64(T)
_kelvin(T::AbstractQuantity) = ustrip(Float64, u"K", T)

@noinline _throw_no_thermal(m) = throw(ArgumentError(
    "$(m.name) has no temperature coefficients of the refractive index (formula A " *
    "thermal_dispersion data); evaluate it without `T`."))

@noinline _throw_temperature(m, T) = throw(DomainError(T,
    "T = $T K is outside the range $(THERMAL_T_RANGE[1])–$(THERMAL_T_RANGE[2]) K (-100 °C " *
    "to +140 °C) of the temperature model of $(m.name). T is in kelvin (or a Unitful " *
    "temperature such as 25u\"°C\"). Pass `extrapolate=true` to evaluate anyway."))

@noinline _throw_pole(m, λ, t) = throw(DomainError(λ,
    "λ = $λ µm is at or below λ_TK = $(abs(t.λtk)) µm, the resonance of the temperature model " *
    "of $(m.name), where the model does not apply. Pass `extrapolate=true` to evaluate anyway."))

# n at temperature T (K) from the value n0 at the reference temperature
function _at_temperature(m, n0, λ, T, extrapolate)
    t = m.thermal
    t === nothing && _throw_no_thermal(m)
    if !extrapolate
        THERMAL_T_RANGE[1] <= T <= THERMAL_T_RANGE[2] || _throw_temperature(m, T)
        λ > abs(t.λtk) || _throw_pole(m, λ, t)
    end
    return _n_at(t, n0, λ, T)
end
