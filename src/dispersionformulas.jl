# Dispersion formulas of the refractiveindex.info database, see
# https://refractiveindex.info/database/doc/Dispersion%20formulas.pdf

const FORMULA_NAMES = ("Sellmeier", "Sellmeier-2", "Polynomial", "RefractiveIndex.INFO",
                       "Cauchy", "Gases", "Herzberger", "Retro", "Exotic")

const MAXC = 17  # most coefficients of any formula (formula 1: C0 + 8 Sellmeier terms)
const MAXR = 8   # most resonance terms
const MAXL = 8   # highest power of x = λ^g (or 1/x) in a polynomial part

"""
    Formula

A refractiveindex.info dispersion formula (types 1–9, see `FORMULA_NAMES`); `f.kind` is the
formula number and `f.coefs[1:f.ncoefs]` its coefficients. All formulas share this one
concrete type, so collections of materials are type-stable. At construction, formulas 1–6 and 8
are compiled into a common form

    S(λ) = Σᵢ pos[i] xⁱ⁻¹ + Σᵢ neg[i] x⁻ⁱ + Σⱼ B[j] λ^pw[j] / (λ² - P[j]),   x = λ^g

evaluated with Horner's rule, followed by a formula-specific output step (`sqrt(S)` for n²
formulas, `S` for n formulas, the Retro transform). Formulas whose exponents are not
integers, or exceed the fixed sizes, are evaluated directly from their coefficients.
"""
struct Formula
    kind::Int                         # formula number 1–9
    ncoefs::Int
    coefs::NTuple{MAXC, Float64}      # coefficients as in the database, zero-padded
    fast::Bool                        # compiled form below is valid
    g::Int
    npos::Int
    nneg::Int
    pos::NTuple{MAXL + 1, Float64}    # coefficients of x^0 … x^MAXL
    neg::NTuple{MAXL, Float64}        # coefficients of x^-1 … x^-MAXL
    nres::Int
    B::NTuple{MAXR, Float64}
    P::NTuple{MAXR, Float64}
    pw::NTuple{MAXR, Int}
end

_pad(v, N) = ntuple(i -> i <= length(v) ? Float64(v[i]) : 0.0, N)
_padi(v, N) = ntuple(i -> i <= length(v) ? Int(v[i]) : 0, N)

function Formula(kind::Integer, c::AbstractVector{<:Real})
    N = length(c)
    1 <= kind <= 9 || throw(ArgumentError("Unknown dispersion formula $kind"))
    _valid_ncoefs(kind, N) && N <= MAXC ||
        throw(ArgumentError("Invalid formula $kind data: $N coefficients ($(join(c, ' ')))"))
    c = Float64.(c)
    poly = Pair{Float64, Float64}[]      # exponent of λ => coefficient
    res = NTuple{3, Float64}[]           # (B, P, power of λ in the numerator)
    fast = true
    if kind in (1, 2)       # n² - 1 = C0 + Σ B λ²/(λ² - C)   (C squared for formula 1)
        push!(poly, 0.0 => 1 + c[1])
        for i in 2:2:N
            push!(res, (c[i], kind == 1 ? c[i+1]^2 : c[i+1], 2.0))
        end
    elseif kind in (3, 5)   # n² (3) or n (5) = C0 + Σ C λ^e
        push!(poly, 0.0 => c[1])
        for i in 2:2:N
            push!(poly, c[i+1] => c[i])
        end
    elseif kind == 4        # n² = C0 + Σ C λ^p / (λ² - D^q) + Σ E λ^e
        push!(poly, 0.0 => c[1])
        for i in 2:4:min(N, 9)
            push!(res, (c[i], c[i+2]^c[i+3], c[i+1]))
        end
        for i in 10:2:N
            push!(poly, c[i+1] => c[i])
        end
    elseif kind == 6        # n - 1 = C0 + Σ B/(C - λ⁻²) = C0 + Σ (B/C) λ²/(λ² - 1/C)
        push!(poly, 0.0 => 1 + c[1])
        any(iszero, c[3:2:N]) && (fast = false)
        for i in 2:2:N
            push!(res, (c[i] / c[i+1], 1 / c[i+1], 2.0))
        end
    elseif kind == 8        # S = C0 + C1 λ²/(λ² - C2) + C3 λ²;  n² = (2S + 1)/(1 - S)
        append!(poly, [0.0 => c[1], 2.0 => c[4]])
        push!(res, (c[2], c[3], 2.0))
    else                    # 7 and 9 are evaluated directly
        fast = false
    end

    # Polynomial part as powers of x = λ^g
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

formula_name(f::Formula) = FORMULA_NAMES[f.kind]

# Number of coefficients each formula can evaluate without indexing past the end
_valid_ncoefs(kind, N) =
    kind in (1, 2, 3, 5, 6) ? isodd(N) :
    kind == 4 ? (N in (1, 5) || (N >= 9 && isodd(N))) :
    kind == 7 ? N >= 3 :
    kind == 8 ? N >= 4 :
    N >= 6  # 9

# λ^p for a small integer p
@inline _ipow(λ, λ2, p) = p == 2 ? λ2 : p == 0 ? 1.0 : p == 1 ? λ : p == 4 ? λ2 * λ2 : Base.power_by_squaring(λ, p)

@inline function _compiled(f::Formula, λ::Float64)
    λ2 = λ * λ
    s = @inbounds f.pos[1]
    if f.npos > 0 || f.nneg > 0
        x = f.g == 2 ? λ2 : f.g == 1 ? λ : Base.power_by_squaring(λ, f.g)
        @inbounds if f.npos > 0
            p = 0.0
            for i in f.npos+1:-1:2
                p = muladd(p, x, f.pos[i])
            end
            s = muladd(p, x, s)
        end
        @inbounds if f.nneg > 0
            y = inv(x)
            t = 0.0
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

# Direct evaluation from the coefficients (as in the dispersion formula document)
function _direct(f::Formula, λ::Float64)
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

function (f::Formula)(λ::Float64)
    s = f.fast ? _compiled(f, λ) : _direct(f, λ)
    k = f.kind
    k in (5, 6, 7) && return s
    k == 8 && return sqrt((2s + 1) / (1 - s))
    return sqrt(s)  # 1, 2, 3, 4, 9
end

"""
    LinearTable(x, y)

Piecewise-linear interpolation of `y` over strictly increasing `x`. Outside the table it
returns the end values; range checks are done by the caller.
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

# Sort a table by wavelength (several database tables are not in order) and average rows
# that repeat a wavelength (e.g. where two measured ranges were spliced), so the
# wavelengths are strictly increasing.
#
# Written with concretely typed operations only: `sortslices` and `permutedims` reach
# methods called on values of type `Any` inside Base, whose precompiled code is discarded
# when packages that add such methods (e.g. LibGit2, loaded by Revise) are loaded, and then
# everything that loads a material is compiled again on first use.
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
