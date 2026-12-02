# RefractiveIndex.jl release notes

## v0.6.1 (unreleased)

- **Gas temperature and pressure**: Gas data (pages with `temperature` and `pressure` in
  `CONDITIONS`, such as `main/Ar/Peck-15C` or `other/air/Ciddor`) evaluates at other states
  via `m(λ; T, p)`, `dispersion`, and `permittivity`. `T` is in K and `p` in Pa, or any
  Unitful temperature and pressure (`m(λ; T=25u"°C", p=2u"bar")`); an omitted keyword keeps
  its reference value. The Lorentz–Lorenz function `(n² - 1) / (n² + 2)` scales with
  ideal-gas density `p/T`. `m.thermal` holds the reference state as a
  `RefractiveIndex.IdealGas`. Custom materials with `conditions` `:temperature` and
  `:pressure` gain the same model. Passing `p` to a non-gas material throws an
  `ArgumentError`.

- **Unitful.jl as a package extension**: Unitful is now a weak dependency, loaded through
  `RefractiveIndexUnitfulExt` after `using Unitful`. Without it, `using RefractiveIndex`
  loads in ~0.13 s instead of ~0.21 s. Common unit strings (`"nm"`, `"µm"`, `"Å"`, `"eV"`,
  `"THz"`, `"cm-1"`, ...) work without Unitful. Other strings (such as `"inch"`) need
  `using Unitful` and otherwise throw an `ArgumentError`.

## v0.6.0 (2026-12-01)

### Breaking changes

- **Single `RefractiveMaterial` per page** ([#15](https://github.com/stillyslalom/RefractiveIndex.jl/issues/15)):
  `RefractiveMaterial(shelf, book, page)` now always returns a single `RefractiveMaterial`
  instead of a `Vector` when a page contains multiple `DATA` blocks. Refractive index and
  extinction data are stored separately in `m.n` and `m.k` (or `nothing` if absent), each
  with its own wavelength range. When a page defines multiple sources for the same quantity,
  the first entry is used (for example, `organic/polyvinylpyrrolidone/Konig` takes `n` from
  its dispersion formula and `k` from its tabulated data).

  *Migration:* Replace `m[1]`/`m[2]` indexing with `m`, and `extinction(m[2], λ)` with
  `extinction(m, λ)`. Until then, `m[i]` still returns the material of `DATA` entry `i`, as
  in v0.5, with a deprecation warning. `length`, iteration, and `m isa Vector` are not
  supported.
- **Wavelength bounds checking** ([#16](https://github.com/stillyslalom/RefractiveIndex.jl/issues/16)):
  Evaluating dispersion formulas outside their stated wavelength range now throws a
  `DomainError`, matching tabulated data. Pass `extrapolate=true` to `m(λ)`, `dispersion`,
  `extinction`, or `permittivity` to extrapolate formulas or clamp tabulated data to its
  endpoints. To make a material extrapolate by default, including when another package
  evaluates it without the keyword, construct it with
  `RefractiveMaterial(...; extrapolate=true)` or copy it with
  `RefractiveMaterial(m; extrapolate=true)`. The call-site keyword still overrides it.
- **Concrete `RefractiveMaterial` type**: `RefractiveMaterial` is no longer parameterized by
  formula type. Per-formula structs (`Sellmeier`, `Polynomial`, etc.) and
  `TabulatedN`/`TabulatedK` are replaced by `RefractiveIndex.Formula` (`f.kind` in `1:9`)
  and `RefractiveIndex.LinearTable`. Heterogeneous collections like
  `Vector{RefractiveMaterial}` are now concrete and type-stable, reducing evaluation of a
  mixed 6-layer stack from 212 ns (17 allocations) to 34 ns (0 allocations).
- **Minimum Julia version**: Julia 1.10 or newer is now required (up from 1.6).
- **Deprecations**:
  - `m.λrange` and `m.dispersion` are deprecated in favor of `λrange(m)` and `m.n`/`m.k`.
  - Following upstream database naming changes, `conditions(m)` replaces `specifications(m)`
    and `m.notes` replaces `m.comment` (corresponding to `CONDITIONS` and `NOTES` in the
    YAML schema). `showmetadata` now labels these fields `"Conditions"` and `"Notes"`.
- **Display format**: `show(io, m)` prints a reconstructible call such as
  `RefractiveMaterial("main", "Ar", "Peck-15C")`, while multi-line REPL display summarizes
  available `n` and `k` sources and wavelength ranges.

### New features

- **Custom materials and local YAML files**: `RefractiveMaterial(; n, k, name, reference,
  notes, conditions, properties)` constructs a material from `(λ, val)` vectors or a
  `(RefractiveIndex.Formula(kind, coefficients), (λmin, λmax))` dispersion model.
  `RefractiveMaterial(path)` loads a local `.yml`/`.yaml` file in the refractiveindex.info
  format. See the new *Custom materials* documentation page for examples including Cauchy
  and Sellmeier fits.
- **Automatic differentiation through dispersion formulas**: `RefractiveIndex.Formula{T}`
  takes its coefficient type from its input, so a formula built from ForwardDiff dual
  numbers serves directly as a curve-fitting model, with exponent coefficients
  differentiated too. Evaluation is generic in `λ`, so `ForwardDiff.derivative(m.n, λ)`
  gives `dn/dλ`. Materials store `Formula{Float64}`, whose evaluation speed is unchanged.
- **Nonlinear refractive index (`n₂`)**: `NonlinearMaterial(shelf, book, page)` and
  `NonlinearMaterial(url)` load entries from the [n₂ catalog](https://refractiveindex.info/n2)
  (`catalog-n2.yml`). Calling `m(λ)` returns `n₂` in m²/W via linear interpolation, with the
  same unit support, bounds checking, and `extrapolate` keyword as `RefractiveMaterial`.
  Available entries are listed in `keys(db.n2)`.
- **Catalog search**: `RefractiveIndex.search(query; shelf, book, quantity, λ, database)`
  searches the `n,k` catalog across IDs, book/page titles, section dividers, and `about.yml`
  material aliases (so `"sapphire"` matches `main/Al2O3`). Results can be filtered by
  available data (`quantity=:n`, `:k`, or `:nk`) and wavelength or interval coverage (`λ`),
  returning a `Vector{RefractiveIndex.PageMatch}` loadable via `RefractiveMaterial(match)`.
- **Anisotropic crystal components**: `RefractiveIndex.optical_components` loads all
  polarization components or principal axes of an anisotropic dataset as a `NamedTuple`
  (e.g. `(o = ..., e = ...)` for uniaxial crystals or `(alpha = ..., beta = ..., gamma = ...)`
  for biaxial crystals) given any single component page, URL, or `PageMatch`. Siblings are
  matched by page ID or data file name, so pages with inconsistent catalog IDs still pair
  (5PCH `Wu-30.4-o` with `Wu-30.4C-e`).
  `conditions(m)[:optical_component]` provides a consistent component key across both
  released (`direction`) and upstream `develop` (`optical_component`) schemas. Biaxial
  field names follow the database labels and will change with the next database release,
  which replaces principal indices (`alpha`/`beta`/`gamma`) with crystal axes
  (`a`/`b`/`c`, `x`/`y`/`z`).
- **Temperature-dependent dispersion**: `m(λ; T)`, `dispersion(m, λ; T)`, and
  `permittivity(m, λ; T)` evaluate `n` at temperature `T` (in K or any Unitful temperature)
  for catalog glasses with SCHOTT `formula A` thermal dispersion constants (`m.thermal`).
  Following SCHOTT TIE-19, the returned index is relative to air at temperature `T` and
  standard pressure (101.325 kPa), checking that `T` lies within -100 °C to +140 °C unless
  `extrapolate=true`.
- **Spectral unit conversions**: `m(x)`, `dispersion`, `extinction`, and `permittivity`
  accept photon energy, frequency, and spectroscopic wavenumber inputs as Unitful quantities
  (`2u"eV"`, `500u"THz"`, `16000u"cm^-1"`) or unit strings (`"eV"`, `"meV"`, `"THz"`,
  `"GHz"`, `"PHz"`, `"Hz"`, `"cm-1"`, `"cm^-1"`, `"1/cm"`), converting to vacuum wavelength
  with zero allocations. Angular units (`rad/s`, `rad/m`, `Hz2π`, `rps`) throw an
  `ArgumentError` to prevent `2π` ambiguities.
- **Permittivity and wavelength ranges**:
  - `permittivity(m, λ; convention=:physics)` returns `(n + ik)²`, or `(n - jk)²` with
    `convention=:engineering` (using `k = 0` when extinction data is absent).
  - `λrange(m, quantity=:nk)` returns `(λmin, λmax)` in µm for `:n`, `:k`, or their overlap
    `:nk`.
  - `dispersion`, `extinction`, and `permittivity` accept `Real`, Unitful, and
    `(value, "unit")` inputs consistently with `m(λ)`.
  - `showmetadata(io, m)` accepts an explicit `IO` stream.
- **External database directories**: `RefractiveIndex.Database(path)` indexes any local
  `database/` directory (such as a clone of the upstream repository) for use via
  `database=db`. `RefractiveIndex.default_database()` returns the bundled database.
- **Flexible page lookup and aliases**: Lookup treats spaces and underscores interchangeably
  when no exact ID matches (e.g. `"C6H12_n_-_polymethylpentene"` resolves
  `"C6H12_n - polymethylpentene"`), logs close matches before throwing a `KeyError`, and
  resolves upstream page renames recorded in `RefractiveIndex.PAGE_ALIASES` with a
  deprecation warning.

### Performance and internals

- **Horner-compiled dispersion formulas**: Formulas 1–6 and 8 are compiled at load time into
  polynomials in `λ²` (or `λ`) and `1/λ²` plus rational pole terms. Polynomial-type formulas
  (3, 4, and 5, used by most glass catalogs) evaluate 3–4× faster (21.6 ns → 5.3 ns for a
  typical 6-term glass); Sellmeier-type formulas take ~5–6 ns (up from ~3 ns) in exchange
  for a single concrete `RefractiveMaterial` type.
- **Thread-safe unit string caching**: Uncached unit strings parsed via Unitful are now
  protected by a lock, and `"Å"` and `"pm"` are handled directly in the fast-path lookup
  table.
- **Relocatable artifact lookup**: The bundled database path is resolved in `__init__()`
  rather than at precompile time, supporting relocated depots and PackageCompiler sysimages.
- **Reduced dependencies**: Dropped BasicInterpolators.jl, Scratch.jl, Serialization, and
  Pkg in favor of built-in linear interpolation, precompiled catalog dicts, and the
  `Artifacts` stdlib, reducing `using RefractiveIndex` load time from ~0.47 s to ~0.30 s.

## v0.5.2

- Added `properties(m)` to access the `PROPERTIES` block (e.g. `nd`, `Vd`, glass code,
  density, and thermal dispersion coefficients).
- Support the `NOTES` field (renamed from `COMMENTS` in the upstream `develop` branch).
- Fixed `NaN` interpolation results for single-point tables and duplicate wavelengths.
- Reject dispersion formulas with truncated coefficient lists at load time with an
  `ArgumentError`.
- Improved error messages for malformed URLs and missing or unreadable data files.
- Removed HTTP.jl dependency.
