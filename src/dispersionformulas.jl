abstract type DispersionFormula end

getindex(d::DispersionFormula, i) = getindex(d.coefs, i)

struct Sellmeier{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Sellmeier{N})(λ) where {N}
    rhs = c[1]
    for i = 2:2:N
        rhs += c[i]*λ^2 / (λ^2 - c[i+1]^2)
    end
    return sqrt(rhs + 1)
end

struct Sellmeier2{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Sellmeier2{N})(λ) where {N}
    rhs = c[1]
    for i = 2:2:N
        rhs += c[i]*λ^2 / (λ^2 - c[i+1])
    end
    return sqrt(rhs + 1)
end

struct Polynomial{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Polynomial{N})(λ) where {N}
    rhs = c[1]
    for i = 2:2:N
        rhs += c[i]*λ^c[i+1]
    end
    return sqrt(rhs)
end

struct RIInfo{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::RIInfo{N})(λ) where {N}
    rhs = c[1]
    for i = 2:4:min(N, 9)
        rhs += (c[i]*λ^c[i+1]) / (λ^2 - c[i+2]^c[i+3])
    end
    for i = 10:2:N
        rhs += c[i]*λ^c[i+1]
    end
    return sqrt(rhs)
end

struct Cauchy{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Cauchy{N})(λ) where {N}
    rhs = c[1]
    for i = 2:2:N
        rhs += c[i]*λ^c[i+1]
    end
    return rhs
end

struct Gases{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Gases{N})(λ) where {N}
    rhs = c[1]
    for i = 2:2:N
        rhs += c[i] / (c[i+1] - 1/λ^2)
    end
    return rhs + 1
end

struct Herzberger{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Herzberger{N})(λ) where {N}
    rhs = c[1]
    rhs += c[2] / (λ^2 - 0.028)
    rhs += c[3] * (1/(λ^2 - 0.028))^2
    for i = 4:N
        pow = 2*(i - 3)
        rhs += c[i]*λ^pow
    end
    return rhs
end

struct Retro{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Retro{N})(λ) where {N}
    rhs = c[1] + c[2]*λ^2 / (λ^2 - c[3]) + c[4]*λ^2
    return sqrt((-2rhs - 1) / (rhs - 1))
end

struct Exotic{N} <: DispersionFormula
    coefs::NTuple{N,Float64}
end

function (c::Exotic{N})(λ) where {N}
    rhs = c[1] + c[2]/(λ^2 - c[3]) + c[4]*(λ - c[5]) / ((λ - c[5])^2 + c[6])
    return sqrt(rhs)
end

abstract type Tabulated <: DispersionFormula end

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
function _clean_table(raw::AbstractMatrix{Float64})
    if !issorted(@view raw[:, 1])
        raw = sortslices(raw, dims=1, by=first)
    end
    if any(i -> raw[i, 1] == raw[i+1, 1], 1:size(raw, 1)-1)
        rows = Vector{Float64}[]
        i = 1
        while i <= size(raw, 1)
            j = i
            while j < size(raw, 1) && raw[j+1, 1] == raw[i, 1]
                j += 1
            end
            push!(rows, vec(sum(raw[i:j, :], dims=1)) ./ (j - i + 1))
            i = j + 1
        end
        raw = permutedims(reduce(hcat, rows))
    end
    return raw
end

"Refractive index `n` from tabulated data."
struct TabulatedN <: Tabulated
    n::LinearTable
end

"Extinction coefficient `k` from tabulated data."
struct TabulatedK <: Tabulated
    k::LinearTable
end

(t::TabulatedN)(λ) = t.n(λ)
(t::TabulatedK)(λ) = t.k(λ)
