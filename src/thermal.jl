# Temperature- and pressure-dependent refractive index:
# - Optical catalog glasses (`thermal_dispersion` entries of `type: formula A` in
#   `PROPERTIES`) follow SCHOTT Technical Information TIE-19 (`TD` lines in Zemax AGF
#   catalogs) with reference temperature `T0` from `CONDITIONS`.
# - Gases (`temperature` and `pressure` in `CONDITIONS`) scale with ideal-gas density.

"""
    ThermalDispersion

SCHOTT TIE-19 thermal dispersion parameters (`formula A`): constants `D0`, `D1`, `D2`, `E0`,
`E1`, thermal pole wavelength `λtk` (µm), and reference temperature `T0` (K). Models the
change in absolute refractive index from `T0` to `T` (`ΔT = T - T0`, `n = n(λ, T0)`) as:

    Δn_abs(λ, T) = (n² - 1) / 2n · (D0 ΔT + D1 ΔT² + D2 ΔT³ + (E0 ΔT + E1 ΔT²) / (λ² - λtk²))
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

# Stated TIE-19 validity interval: -100 °C to +140 °C
const THERMAL_T_RANGE = (173.15, 413.15)

# Parse the first valid 6-coefficient `formula A` entry. Single-value `constant`/`dn/dT`
# entries (which lack standardized wavelengths/conventions) and malformed entries are ignored
# so they do not block loading the material.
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

@inline function _Δn_abs(t::ThermalDispersion, n0, λ, T)
    ΔT = T - t.T0
    return (n0^2 - 1) / (2n0) *
           (ΔT * (t.D0 + ΔT * (t.D1 + ΔT * t.D2)) + ΔT * (t.E0 + ΔT * t.E1) / (λ^2 - t.λtk^2))
end

# Standard-air refractive index at λ (µm), T (K), and 101.325 kPa per SCHOTT TIE-19
# (Edlén 1953 at 15 °C scaled with ideal-gas density)
@inline function _n_air(λ, T)
    σ2 = 1 / λ^2
    n15 = (6432.8 + 2949810 / (146 - σ2) + 25540 / (41 - σ2)) * 1e-8
    return 1 + n15 / (1 + 3.4785e-3 * (T - 288.15))
end

# Convert `n0` (relative to air at `T0`) to index relative to air at `T` (TIE-19 eqs. 3–5),
# arranged so `T == T0` returns `n0` identically.
@inline function _n_at(t::ThermalDispersion, n0, λ, T)
    a0, a = _n_air(λ, t.T0), _n_air(λ, T)
    return n0 + (n0 * (a0 - a) + _Δn_abs(t, n0, λ, T)) / a
end

## Gases

"""
    IdealGas

Reference temperature `T0` (K) and pressure `p0` (Pa) of gas refractive index data, read
from `CONDITIONS`. Scales the Lorentz–Lorenz function `L = (n² - 1) / (n² + 2)`, which is
proportional to number density, by the ideal-gas density ratio:

    L(λ, T, p) = L(λ, T0, p0) · (p / p0) · (T0 / T)
"""
struct IdealGas
    T0::Float64    # K
    p0::Float64    # Pa
end

# Treat data with a reference pressure (and temperature) in `CONDITIONS` as a gas
function _ideal_gas(conditions)
    T0, p0 = get(conditions, :temperature, nothing), get(conditions, :pressure, nothing)
    T0 isa Real && p0 isa Real && T0 > 0 && p0 > 0 || return nothing
    return IdealGas(T0, p0)
end

# Pick the temperature model for `n`: SCHOTT coefficients first, then gas conditions
function _temperature_model(props, conditions)
    t = _thermal(props, conditions)
    return t === nothing ? _ideal_gas(conditions) : t
end

# Scale `n0` to density ratio `r = ρ/ρ0` at constant `L`/ρ. With `L0 = L(n0)`,
#     n² - n0² = (n0² - 1)(r - 1) / (1 - r L0).
# Add the change to `n0` as a difference, so `r == 1` returns `n0` identically and `n - 1`
# (~1e-4 at 1 atm) keeps full precision.
@inline function _n_density(m, n0, r)
    L0 = (n0 - 1) * (n0 + 1) / (n0^2 + 2)
    d = 1 - r * L0
    d > 0 || _throw_density(m, r)
    s = (n0 - 1) * (n0 + 1) * (r - 1) / d
    return n0 + s / (sqrt(n0^2 + s) + n0)
end

## Evaluation

_kelvin(T::Real) = Float64(T)
_kelvin(T) = throw(ArgumentError("T must be in K (a Real) or a Unitful temperature, got $(repr(T))"))
_pascal(p::Real) = Float64(p)
_pascal(p) = throw(ArgumentError("p must be in Pa (a Real) or a Unitful pressure, got $(repr(p))"))

@noinline _throw_no_thermal(m) = throw(ArgumentError(
    "$(m.name) has no temperature model: neither SCHOTT `formula A` thermal_dispersion " *
    "coefficients nor gas reference conditions (`temperature` and `pressure` in CONDITIONS). " *
    "Evaluate without `T`."))

@noinline _throw_no_pressure(m) = throw(ArgumentError(
    "$(m.name) is not gas data (no `temperature` and `pressure` in CONDITIONS); " *
    "`p` applies only to gases. Evaluate without `p`."))

@noinline _throw_temperature(m, T) = throw(DomainError(T,
    "T = $T K is outside the valid temperature range $(THERMAL_T_RANGE[1])–$(THERMAL_T_RANGE[2]) K " *
    "(-100 °C to +140 °C) for $(m.name). Note that plain numbers are in kelvin (or pass e.g. " *
    "25u\"°C\"). Pass `extrapolate=true` to evaluate outside this range."))

@noinline _throw_pole(m, λ, t) = throw(DomainError(λ,
    "λ = $λ µm is at or below the thermal pole λ_TK = $(abs(t.λtk)) µm of $(m.name). " *
    "Pass `extrapolate=true` to evaluate anyway."))

@noinline _throw_gas_state(m, T, p) = throw(DomainError((T, p),
    "Gas state T = $T K, p = $p Pa of $(m.name) must have T > 0 and p ≥ 0. Note that plain " *
    "numbers are in kelvin and pascal (or pass e.g. 25u\"°C\", 2u\"bar\")."))

@noinline _throw_density(m, r) = throw(DomainError(r,
    "Density ratio ρ/ρ0 = $r exceeds the Lorentz–Lorenz limit for $(m.name)."))

# Adjust `n0 = n(λ)` at the data conditions to temperature `T` and pressure `p`
_at_conditions(m, ::Nothing, n0, λ, T, p, extrapolate) =
    T === nothing ? _throw_no_pressure(m) : _throw_no_thermal(m)

function _at_conditions(m, t::ThermalDispersion, n0, λ, T, p, extrapolate)
    p === nothing || _throw_no_pressure(m)
    TK = _kelvin(T)
    if !extrapolate
        THERMAL_T_RANGE[1] <= TK <= THERMAL_T_RANGE[2] || _throw_temperature(m, TK)
        λ > abs(t.λtk) || _throw_pole(m, λ, t)
    end
    return _n_at(t, n0, λ, TK)
end

function _at_conditions(m, g::IdealGas, n0, λ, T, p, extrapolate)
    TK = T === nothing ? g.T0 : _kelvin(T)
    pPa = p === nothing ? g.p0 : _pascal(p)
    TK > 0 && pPa >= 0 || _throw_gas_state(m, TK, pPa)
    return _n_density(m, n0, (pPa / g.p0) * (g.T0 / TK))
end
