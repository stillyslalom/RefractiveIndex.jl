# Custom materials

You can construct a [`RefractiveMaterial`](@ref) directly from tabulated measurements or
dispersion formula coefficients. Custom materials support the same unit conversions,
wavelength bounds checks, [`permittivity`](@ref), [`λrange`](@ref), and metadata functions
as catalog entries, and share the same concrete `RefractiveMaterial` type.

As a running example, consider refractive index measurements of an N-BK7 glass sample at ten
spectral lines (taken from the SCHOTT catalog and rounded to five decimal places):

```@example own
using RefractiveIndex

λ = [0.4047, 0.4358, 0.4861, 0.5461, 0.5876, 0.6438, 0.6563, 0.7065, 0.8521, 1.014]  # µm
n = [1.53023, 1.52669, 1.52238, 1.51872, 1.51680, 1.51472, 1.51432, 1.51289, 1.50980, 1.50731]
nothing # hide
```

## Tabulated data

Passing `n=(λ, n)` creates a linearly interpolated material spanning `extrema(λ)`:

```@example own
sample = RefractiveMaterial(; n=(λ, n), name="glass sample")
```

```@example own
sample(0.55), sample(550, "nm")
```

```@example own
try # hide
sample(1.55)
catch e; showerror(stdout, e); end # hide
```

Extinction data can be supplied via `k=(λ, k)` on the same or an independent wavelength
grid. Wavelength vectors may contain plain numbers in µm or Unitful quantities (length,
photon energy, frequency, or wavenumber).

## Fitting a dispersion formula

With only ten points over 0.4–1.0 µm, linear interpolation deviates from the underlying
N-BK7 dispersion curve by up to `2 × 10⁻⁴` between widely spaced lines. Fitting an analytic
dispersion formula produces a smooth curve across the measured interval.

Dispersion models are specified as `n=(formula, (λmin, λmax))`, where `formula` is a
[`RefractiveIndex.Formula`](@ref) using the refractiveindex.info formula numbering (1–9) and
coefficient ordering.

### Cauchy fit (linear least squares)

The three-term Cauchy model `n(λ) = A + B/λ² + C/λ⁴` is linear in its parameters, so
ordinary least squares (`\`) suffices. This corresponds to database formula 5
(`n = C₁ + C₂ λ^C₃ + C₄ λ^C₅`):

```@example own
X = [λ .^ 0  λ .^ -2  λ .^ -4]
A, B, C = X \ n

cauchy = RefractiveMaterial(; n=(RefractiveIndex.Formula(5, [A, B, -2, C, -4]), extrema(λ)),
                            name="glass sample (Cauchy fit)")
```

Over 0.4–1.0 µm, three Cauchy terms leave a maximum residual several times larger than the
`10⁻⁵` rounding of the input data:

```@example own
maximum(abs, cauchy.(λ) .- n)
```

### Sellmeier fit (nonlinear least squares)

A two-term Sellmeier model, `n² - 1 = B₁λ²/(λ² - C₁) + B₂λ²/(λ² - C₂)`, captures glass
dispersion across the visible and near-IR much more accurately. This is database formula 2
(`n² - 1 = C₁ + C₂λ²/(λ² - C₃) + C₄λ²/(λ² - C₅)`) with `C₁ = 0`. Because the resonance poles
`C₁` and `C₂` enter nonlinearly, we fit the parameters with
[LsqFit.jl](https://github.com/JuliaNLSolvers/LsqFit.jl), starting from typical UV
(`~0.1 µm`, `C₁ ≈ 0.01 µm²`) and IR (`~10 µm`, `C₂ ≈ 100 µm²`) poles. `Formula` accepts
ForwardDiff dual numbers as coefficients, so it serves directly as the model and the fitted
formula is exactly the one evaluated during the fit:

```@example own
using LsqFit

sellmeier(λ, p) = RefractiveIndex.Formula(2, [0; p]).(λ)
fit = curve_fit(sellmeier, λ, n, [1.0, 0.01, 1.0, 100.0])
coef(fit)
```

```@example own
fitted = RefractiveMaterial(; n=(RefractiveIndex.Formula(2, [0; coef(fit)]), extrema(λ)),
                            name="glass sample (Sellmeier fit)")
```

Both the residuals at the measured lines and the maximum deviation against the full SCHOTT
catalog formula are now at the `10⁻⁵` rounding level:

```@example own
NBK7 = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7")
λfine = range(extrema(λ)...; length=200)
maximum(abs, fitted.(λ) .- n), maximum(abs, fitted.(λfine) .- NBK7.(λfine))
```

### Extrapolation pitfalls

Empirical dispersion fits can diverge rapidly outside the fitted wavelength interval.
Evaluating these fits at 1.55 µm with `extrapolate=true` and comparing against the SCHOTT
catalog formula (valid out to 2.5 µm) shows errors of `1.4 × 10⁻³` for Sellmeier and
`4 × 10⁻³` for Cauchy, roughly two orders of magnitude worse than their in-band accuracy:

```@example own
λrange(NBK7)
```

```@example own
fitted(1.55; extrapolate=true) - NBK7(1.55), cauchy(1.55; extrapolate=true) - NBK7(1.55)
```

## Combining with catalog materials

Because `RefractiveMaterial` has no type parameters, custom and catalog materials can be
stored together in concrete arrays without boxing or dynamic dispatch:

```@example own
layers = [RefractiveMaterial("main", "SiO2", "Malitson"), fitted, RefractiveMaterial("main", "Ag", "Johnson")]
eltype(layers)
```

```@example own
[permittivity(m, 0.633) for m in layers]
```

Optional metadata keywords (`name`, `reference`, `notes`, `conditions`, and `properties`)
populate the same fields used by catalog entries and [`showmetadata`](@ref).

## Loading YAML files

Passing a `.yml` or `.yaml` file path to `RefractiveMaterial` loads a local file formatted
according to the
[refractiveindex.info YAML schema](https://github.com/polyanskiy/refractiveindex.info-database)
(`REFERENCES`, `NOTES`, `CONDITIONS`, `PROPERTIES`, and `DATA`), using the filename stem as
the material name:

```@example own
file = joinpath(mktempdir(), "glass-sample.yml")
write(file, """
    REFERENCES: Our measurements, 2026
    CONDITIONS:
        temperature: 293
    DATA:
      - type: formula 2
        wavelength_range: $(join(extrema(λ), ' '))
        coefficients: 0 $(join(coef(fit), ' '))
    """)

from_file = RefractiveMaterial(file)
```

```@example own
from_file(0.55) == fitted(0.55)
```
