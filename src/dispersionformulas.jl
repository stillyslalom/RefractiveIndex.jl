# Dispersion formulas defined by refractiveindex.info:
# https://refractiveindex.info/database/doc/Dispersion%20formulas.pdf

const FORMULA_NAMES = ("Sellmeier", "Sellmeier-2", "Polynomial", "RefractiveIndex.INFO",
                       "Cauchy", "Gases", "Herzberger", "Retro", "Exotic")

const MAXC = 17  # max raw coefficients (formula 1: C₁ + 8 Sellmeier pole pairs)
const MAXR = 8   # max rational resonance terms
const MAXL = 8   # max degree in x = λ^g or 1/x for Horner evaluation

"""
    RefractiveIndex.Formula(kind, coefficients)

Construct one of the nine [refractiveindex.info dispersion formulas](https://refractiveindex.info/database/doc/Dispersion%20formulas.pdf)
(`kind` in `1:9`) from its coefficient vector `[C₁, C₂, …]` (at most 17 coefficients, with
`λ` in µm):

| kind | name                 | formula                                                             | coefficients         |
|:-----|:---------------------|:--------------------------------------------------------------------|:---------------------|
| 1    | Sellmeier            | n² - 1 = C₁ + Σ C₂ᵢ λ² / (λ² - C₂ᵢ₊₁²)                              | odd number           |
| 2    | Sellmeier-2          | n² - 1 = C₁ + Σ C₂ᵢ λ² / (λ² - C₂ᵢ₊₁)                               | odd number           |
| 3    | Polynomial           | n² = C₁ + Σ C₂ᵢ λ^C₂ᵢ₊₁                                             | odd number           |
| 4    | RefractiveIndex.INFO | n² = C₁ + Σᵢ₌₂,₆ Cᵢ λ^Cᵢ₊₁ / (λ² - Cᵢ₊₂^Cᵢ₊₃) + Σᵢ₌₁₀,₁₂,… Cᵢ λ^Cᵢ₊₁ | 1, 5, or odd ≥ 9     |
| 5    | Cauchy               | n = C₁ + Σ C₂ᵢ λ^C₂ᵢ₊₁                                              | odd number           |
| 6    | Gases                | n - 1 = C₁ + Σ C₂ᵢ / (C₂ᵢ₊₁ - λ⁻²)                                  | odd number           |
| 7    | Herzberger           | n = C₁ + C₂ L + C₃ L² + C₄ λ² + C₅ λ⁴ + …, L = 1/(λ² - 0.028)       | ≥ 3                  |
| 8    | Retro                | (n² - 1)/(n² + 2) = C₁ + C₂ λ² / (λ² - C₃) + C₄ λ²                  | 4                    |
| 9    | Exotic               | n² = C₁ + C₂ / (λ² - C₃) + C₄ (λ - C₅) / ((λ - C₅)² + C₆)           | 6                    |

For example, `Formula(2, [0, B₁, C₁, B₂, C₂])` represents the two-term Sellmeier model
`n² - 1 = B₁λ²/(λ² - C₁) + B₂λ²/(λ² - C₂)`, and `Formula(5, [A, B, -2, C, -4])` represents
the Cauchy model `n = A + B/λ² + C/λ⁴`.

Calling `f(λ)` evaluates the formula at `λ` (in µm) without bounds checking; pass
`n=(f, (λmin, λmax))` to [`RefractiveMaterial`](@ref) to attach a valid wavelength interval.

# Automatic differentiation

`Formula{T}` takes its coefficient type `T` from `coefficients` (promoted to at least
`Float64`), so a formula built from dual numbers propagates derivatives with respect to its
coefficients. Use it directly as a curve-fitting model, e.g. with LsqFit.jl and ForwardDiff.jl:

    sellmeier(λ, p) = RefractiveIndex.Formula(2, [0; p]).(λ)
    fit = curve_fit(sellmeier, λ, n, p0)

Exponent coefficients (formulas 3, 4 and 5) are differentiated too. Evaluation is also
generic in `λ`, so `ForwardDiff.derivative(f, λ)` gives `dn/dλ`. `RefractiveMaterial` stores
`Formula{Float64}`; build it from the fitted values, e.g. `Formula(2, [0; coef(fit)])`.

# Implementation

All nine formula types share one struct (`f.kind` and `f.coefs[1:f.ncoefs]`), so
`Formula{Float64}` is a single concrete type and heterogeneous material collections remain
type-stable. For `Formula{Float64}` with integer exponents within fixed tuple bounds,
formulas 1–6 and 8 are compiled at construction into Horner polynomials in `x = λ^g` and
`1/x` plus rational pole terms:

    S(λ) = Σᵢ pos[i] xⁱ⁻¹ + Σᵢ neg[i] x⁻ⁱ + Σⱼ B[j] λ^pw[j] / (λ² - P[j])

followed by the formula's output transform (`sqrt(S)`, identity, or Lorentz–Lorenz inversion
for `Retro`). Formulas with non-integer exponents, formula 7, formula 9, and all formulas
with non-`Float64` coefficients fall back to direct evaluation.
"""
struct Formula{T<:Real}
    kind::Int                         # formula number 1–9
    ncoefs::Int
    coefs::NTuple{MAXC, T}            # zero-padded raw coefficients
    fast::Bool                        # true when compiled Horner representation is active
    g::Int
    npos::Int
    nneg::Int
    pos::NTuple{MAXL + 1, T}          # coefficients of x^0 … x^MAXL
    neg::NTuple{MAXL, T}              # coefficients of x^-1 … x^-MAXL
    nres::Int
    B::NTuple{MAXR, T}
    P::NTuple{MAXR, T}
    pw::NTuple{MAXR, Int}
end

_pad(v, N, ::Type{T}=Float64) where {T} = ntuple(i -> i <= length(v) ? T(v[i]) : zero(T), N)
_padi(v, N) = ntuple(i -> i <= length(v) ? Int(v[i]) : 0, N)

function Formula(kind::Integer, c::AbstractVector{<:Real})
    N = length(c)
    1 <= kind <= 9 || throw(ArgumentError("Unknown dispersion formula $kind"))
    _valid_ncoefs(kind, N) && N <= MAXC ||
        throw(ArgumentError("Invalid formula $kind data: $N coefficients ($(join(c, ' ')))"))
    T = float(mapreduce(typeof, promote_type, c; init=Float64))
    T === Float64 || return _direct_formula(kind, convert(Vector{T}, c))
    c = Float64.(c)
    poly = Pair{Float64, Float64}[]      # λ exponent => coefficient
    res = NTuple{3, Float64}[]           # (B, P, numerator λ power)
    fast = true
    if kind in (1, 2)       # n² - 1 = C₁ + Σ B λ²/(λ² - C)   (C squared for formula 1)
        push!(poly, 0.0 => 1 + c[1])
        for i in 2:2:N
            push!(res, (c[i], kind == 1 ? c[i+1]^2 : c[i+1], 2.0))
        end
    elseif kind in (3, 5)   # n² (3) or n (5) = C₁ + Σ C λ^e
        push!(poly, 0.0 => c[1])
        for i in 2:2:N
            push!(poly, c[i+1] => c[i])
        end
    elseif kind == 4        # n² = C₁ + Σ C λ^p / (λ² - D^q) + Σ E λ^e
        push!(poly, 0.0 => c[1])
        for i in 2:4:min(N, 9)
            push!(res, (c[i], c[i+2]^c[i+3], c[i+1]))
        end
        for i in 10:2:N
            push!(poly, c[i+1] => c[i])
        end
    elseif kind == 6        # n - 1 = C₁ + Σ B/(C - λ⁻²) = C₁ + Σ (B/C) λ²/(λ² - 1/C)
        push!(poly, 0.0 => 1 + c[1])
        any(iszero, c[3:2:N]) && (fast = false)
        for i in 2:2:N
            push!(res, (c[i] / c[i+1], 1 / c[i+1], 2.0))
        end
    elseif kind == 8        # S = C₁ + C₂ λ²/(λ² - C₃) + C₄ λ²;  n² = (2S + 1)/(1 - S)
        append!(poly, [0.0 => c[1], 2.0 => c[4]])
        push!(res, (c[2], c[3], 2.0))
    else                    # formulas 7 and 9 use direct evaluation
        fast = false
    end

    # Group integer polynomial powers in x = λ^g
    g, npos, nneg = 1, 0, 0
    pos, neg = zeros(MAXL + 1), zeros(MAXL)
    exps = [e for (e, _) in poly if e != 0]
    if fast && all(isinteger, exps) && all(r -> isinteger(r[3]), res)
        g = isempty(exps) ? 1 : gcd(Int.(exps))
        for (e, v) in poly
            k = Int(e) ÷ g
            if k >= 0
                k <= MAXL ? (pos[k+1] += v; npos = max(npos, k)) : (fast = false)
            else
                -k <= MAXL ? (neg[-k] += v; nneg = max(nneg, -k)) : (fast = false)
            end
        end
    else
        fast = false
    end
    length(res) <= MAXR || (fast = false)
    fast || (res = NTuple{3, Float64}[])
    Formula(kind, N, _pad(c, MAXC), fast, g, npos, nneg, Tuple(pos), Tuple(neg),
            length(res), _pad(first.(res), MAXR), _pad(getindex.(res, 2), MAXR), _padi(last.(res), MAXR))
end

# Build a formula with non-Float64 coefficients (e.g. ForwardDiff duals during a fit). It
# skips the compiled form, so derivatives propagate through every coefficient, exponents
# included.
function _direct_formula(kind, c::Vector{T}) where {T}
    z = ntuple(_ -> zero(T), MAXR)
    return Formula{T}(kind, length(c), _pad(c, MAXC, T), false, 1, 0, 0,
                      ntuple(_ -> zero(T), MAXL + 1), ntuple(_ -> zero(T), MAXL), 0, z, z,
                      ntuple(_ -> 0, MAXR))
end

formula_name(f::Formula) = FORMULA_NAMES[f.kind]

_valid_ncoefs(kind, N) =
    kind in (1, 2, 3, 5, 6) ? isodd(N) :
    kind == 4 ? (N in (1, 5) || (N >= 9 && isodd(N))) :
    kind == 7 ? N >= 3 :
    kind == 8 ? N >= 4 :
    N >= 6  # formula 9

@inline _ipow(λ, λ2, p) = p == 2 ? λ2 : p == 0 ? one(λ) : p == 1 ? λ : p == 4 ? λ2 * λ2 : Base.power_by_squaring(λ, p)

# Generic in `λ` (Float64, or a dual number for dn/dλ); the coefficients are Float64
@inline function _compiled(f::Formula{Float64}, λ::R) where {R<:Real}
    λ2 = λ * λ
    s = convert(R, @inbounds f.pos[1])
    if f.npos > 0 || f.nneg > 0
        x = f.g == 2 ? λ2 : f.g == 1 ? λ : Base.power_by_squaring(λ, f.g)
        @inbounds if f.npos > 0
            p = zero(R)
            for i in f.npos+1:-1:2
                p = muladd(p, x, f.pos[i])
            end
            s = muladd(p, x, s)
        end
        @inbounds if f.nneg > 0
            y = inv(x)
            t = zero(R)
            for i in f.nneg:-1:1
                t = muladd(t, y, f.neg[i])
            end
            s = muladd(t, y, s)
        end
    end
    @inbounds for j in 1:f.nres
        pw = f.pw[j]
        num = pw == 2 ? λ2 : _ipow(λ, λ2, pw)
        s += f.B[j] * num / (λ2 - f.P[j])
    end
    return s
end

# Fallback evaluation directly from raw coefficients, generic in `λ` and the coefficient type
function _direct(f::Formula, λ::Real)
    c, N = f.coefs, f.ncoefs
    k = f.kind
    if k in (1, 2)
        s = 1 + c[1]
        for i in 2:2:N
            s += c[i] * λ^2 / (λ^2 - (k == 1 ? c[i+1]^2 : c[i+1]))
        end
        return s
    elseif k in (3, 5)
        s = c[1]
        for i in 2:2:N
            s += c[i] * λ^c[i+1]
        end
        return s
    elseif k == 4
        s = c[1]
        for i in 2:4:min(N, 9)
            s += c[i] * λ^c[i+1] / (λ^2 - c[i+2]^c[i+3])
        end
        for i in 10:2:N
            s += c[i] * λ^c[i+1]
        end
        return s
    elseif k == 6
        s = 1 + c[1]
        for i in 2:2:N
            s += c[i] / (c[i+1] - 1 / λ^2)
        end
        return s
    elseif k == 7
        L = 1 / (λ^2 - 0.028)
        s = c[1] + c[2] * L + c[3] * L^2
        for i in 4:N
            s += c[i] * λ^(2 * (i - 3))
        end
        return s
    elseif k == 8
        return c[1] + c[2] * λ^2 / (λ^2 - c[3]) + c[4] * λ^2
    else # 9
        return c[1] + c[2] / (λ^2 - c[3]) + c[4] * (λ - c[5]) / ((λ - c[5])^2 + c[6])
    end
end

(f::Formula)(λ::Real) = _evaluate(f, float(λ))

function _evaluate(f::Formula, λ::Real)
    s = f isa Formula{Float64} && f.fast ? _compiled(f, λ) : _direct(f, λ)
    k = f.kind
    k in (5, 6, 7) && return s
    k == 8 && return sqrt((2s + 1) / (1 - s))
    return sqrt(s)  # 1, 2, 3, 4, 9
end

"""
    LinearTable(x, y)

Piecewise-linear interpolant of `y` over strictly increasing `x`, clamping to endpoint
values outside `[first(x), last(x)]`. Bounds checking is performed by the caller.
"""
struct LinearTable
    x::Vector{Float64}
    y::Vector{Float64}
end

function (t::LinearTable)(x0::Float64)
    x, y = t.x, t.y
    i = searchsortedlast(x, x0)
    i < 1 && return @inbounds y[1]
    i >= length(x) && return @inbounds y[end]
    @inbounds xa, xb, ya, yb = x[i], x[i+1], y[i], y[i+1]
    return ya + (yb - ya) * ((x0 - xa) / (xb - xa))
end

# Sort rows by wavelength and average duplicate wavelengths (e.g. spliced spectral ranges)
# so knots are strictly increasing.
#
# Uses concrete `Matrix{Float64}` loops rather than `sortslices`/`permutedims`, which hit
# `Any`-dispatched Base internals susceptible to method invalidation when `LibGit2` (Revise)
# is loaded.
function _clean_table(raw::Matrix{Float64})
    λ = raw[:, 1]
    if !issorted(λ)
        p = sortperm(λ)
        raw = raw[p, :]
        λ = λ[p]
    end
    nrows, ncols = size(raw)
    nunique = nrows - count(i -> λ[i] == λ[i+1], 1:nrows-1)
    nunique == nrows && return raw
    out = zeros(nunique, ncols)
    r = 0
    i = 1
    while i <= nrows
        j = i
        while j < nrows && λ[j+1] == λ[i]
            j += 1
        end
        r += 1
        for c in 1:ncols
            s = 0.0
            for k in i:j
                s += raw[k, c]
            end
            out[r, c] = s / (j - i + 1)
        end
        i = j + 1
    end
    return out
end
