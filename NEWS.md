# RefractiveIndex.jl release notes

## v0.6.0 (unreleased)

### Breaking changes

- **One material per page** ([#15](https://github.com/stillyslalom/RefractiveIndex.jl/issues/15)).
  `RefractiveMaterial(shelf, book, page)` always returns a single `RefractiveMaterial`.
  Pages with n and k in separate entries (e.g. n as a formula and k as a table) used to
  return a `Vector` with one material per entry; their n and k data are now combined.
  `m.n` and `m.k` hold the refractive index and extinction coefficient data (or `nothing`),
  each with its own wavelength range. When a page has more than one source for a quantity,
  the first one is used (e.g. `organic/polyvinylpyrrolidone/Konig` takes n from its formula
  and k from its n,k table).

  Migration: replace `m[1]`/`m[2]` with `m`, and `extinction(m[2], λ)` with `extinction(m, λ)`.
- **Wavelength range checks** ([#16](https://github.com/stillyslalom/RefractiveIndex.jl/issues/16)).
  Dispersion formulas used to be evaluated at any wavelength, while tables threw an error
  outside their range. Both now throw a `DomainError` outside the range of the data. Pass
  `extrapolate=true` to `m(λ)`, `dispersion`, `extinction` or `permittivity` to evaluate
  anyway: formulas are evaluated outside their stated range and tables return their end
  values. Extrapolated values are not measured data; see the docstring of
  `RefractiveMaterial`.
- **One concrete material type.** `RefractiveMaterial` no longer has type parameters, and
  the per-formula types (`Sellmeier`, `Polynomial`, ...) and `TabulatedN`/`TabulatedK`
  are replaced by `RefractiveIndex.Formula` (with `f.kind` the formula number 1–9) and
  `RefractiveIndex.LinearTable`. A `Vector{RefractiveMaterial}`, e.g. the layers of a
  multilayer stack, is now concrete: evaluating a 6-layer stack of mixed materials went
  from 212 ns with 17 allocations to 34 ns with none.
- **Julia 1.10 or newer** is required (was 1.6, which CI no longer tested).
- `m.λrange` and `m.dispersion` still work but are deprecated: use `λrange(m)` and
  `m.n`/`m.k`.
- Names now follow the database: `conditions(m)` replaces `specifications(m)` and the
  `notes` field replaces `comment` (the `CONDITIONS` and `NOTES` fields of the data files).
  `showmetadata` prints them as "Conditions" and "Notes". The old names still work but
  are deprecated.
- `show(io, m)` prints the call that loads the material, e.g.
  `RefractiveMaterial("main", "Ar", "Peck-15C")`. The REPL display lists the n and k data
  with their ranges.

### New features

- **Other copies of the database.** `RefractiveIndex.Database(path)` loads the `database/`
  folder of any copy of the database, e.g. a clone of the upstream repository for data
  newer than the included release. Pass it as `RefractiveMaterial(...; database=db)` (also
  for URLs). `RefractiveIndex.default_database()` is the included copy, and
  `keys(db)` lists its pages.

- `permittivity(m, λ; convention=:physics)`: the complex relative permittivity (n + ik)²,
  or (n - jk)² with `convention=:engineering`. Uses k = 0 for materials without k data.
- `λrange(m, quantity=:nk)`: the wavelength range of the n data (`:n`), the k data (`:k`),
  or where both apply (`:nk`).
- `dispersion`, `extinction` and `permittivity` accept any `Real` wavelength in µm, a
  Unitful length, or a value and a unit string, like calling the material.
- `showmetadata(io, m)` prints to any `IO`.
- **Spectral units.** `m(x)`, `dispersion`, `extinction` and `permittivity` accept a photon
  energy, frequency or wavenumber instead of a wavelength, converted to the vacuum
  wavelength λ = hc/E = c/f = 1/ν̃ with the exact SI values of h and c: Unitful quantities
  (`m(2u"eV")`, `m(500u"THz")`, `m(16000u"cm^-1")`, any unit of energy, frequency or
  inverse length) or unit strings (`m(2, "eV")`, `"meV"`, `"THz"`, `"GHz"`, `"PHz"`,
  `"Hz"`, `"cm-1"`, `"cm^-1"`, `"1/cm"`, or anything Unitful parses to such a unit). As
  for lengths, this is allocation-free. Angular frequencies and wavenumbers (`rad/s`,
  `rad/m`, `Hz2π`, `rps`, ...) throw an `ArgumentError`: Unitful treats `rad` as
  dimensionless, so ω would be taken as f and give a wavelength off by 2π. Quantities of
  any other dimension (e.g. `m(2, "kg")`) also throw an `ArgumentError`, instead of a
  Unitful `DimensionError`.

### Performance

- Dispersion formulas are compiled when loaded into a polynomial in λ² (or λ) and 1/λ²,
  evaluated with Horner's rule, plus resonance terms. Polynomial-type formulas (3, 4, 5;
  most glass catalogs) are about 3–4× faster (21.6 → 5.3 ns for a typical 6-term
  glass), and agree with direct evaluation to within a few ulp. Sellmeier-type formulas
  take about 5–6 ns, up from 3 ns, in exchange for the single concrete type.

### Other changes

- Unit strings (`m(λ, "inch")`) are safe to use from several threads: uncommon units are
  parsed once under a lock. `"Å"` and `"pm"` are recognized without parsing.

- The location of the included database is looked up when the package is loaded instead
  of when it is precompiled, so a moved depot or a system image (PackageCompiler) still
  finds it.
- Dependencies: BasicInterpolators.jl, Scratch.jl, Serialization and Pkg are no longer
  needed (tables use a built-in linear interpolation; the catalog index is part of the
  precompiled package; artifacts come from the lighter Artifacts stdlib). `using
  RefractiveIndex` takes about 0.3 s instead of 0.47 s.

## v0.5.2

- New `properties(m)` for the `PROPERTIES` block (nd, Vd, glass code, density,
  thermal dispersion coefficients, ...).
- Reads the `NOTES` field (renamed from `COMMENTS` in the database `develop` branch).
- Fixed `NaN` from tables with a single wavelength or with repeated wavelengths.
- Formula data with too few coefficients throws an `ArgumentError` when loaded.
- Malformed URLs and missing or unreadable data files throw clear errors.
- HTTP.jl is no longer a dependency.
