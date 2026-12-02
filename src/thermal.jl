# Temperature-dependent refractive index for optical catalog glasses (`thermal_dispersion`
# entries of `type: formula A` in `PROPERTIES`), following SCHOTT Technical Information
# TIE-19 (`TD` lines in Zemax AGF catalogs) with reference temperature `T0` from `CONDITIONS`.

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

_kelvin(T::Real) = Float64(T)
_kelvin(T) = throw(ArgumentError("T must be in K (a Real) or a Unitful temperature, got $(repr(T))"))

@noinline _throw_no_thermal(m) = throw(ArgumentError(
    "$(m.name) has no SCHOTT `formula A` thermal_dispersion coefficients; evaluate without `T`."))

@noinline _throw_temperature(m, T) = throw(DomainError(T,
    "T = $T K is outside the valid temperature range $(THERMAL_T_RANGE[1])–$(THERMAL_T_RANGE[2]) K " *
    "(-100 °C to +140 °C) for $(m.name). Note that plain numbers are in kelvin (or pass e.g. " *
    "25u\"°C\"). Pass `extrapolate=true` to evaluate outside this range."))

@noinline _throw_pole(m, λ, t) = throw(DomainError(λ,
    "λ = $λ µm is at or below the thermal pole λ_TK = $(abs(t.λtk)) µm of $(m.name). " *
    "Pass `extrapolate=true` to evaluate anyway."))

function _at_temperature(m, n0, λ, T, extrapolate)
    t = m.thermal
    t === nothing && _throw_no_thermal(m)
    if !extrapolate
        THERMAL_T_RANGE[1] <= T <= THERMAL_T_RANGE[2] || _throw_temperature(m, T)
        λ > abs(t.λtk) || _throw_pole(m, λ, t)
    end
    return _n_at(t, n0, λ, T)
end
