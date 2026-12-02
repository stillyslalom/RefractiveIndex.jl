# RefractiveIndex

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://stillyslalom.github.io/RefractiveIndex.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://stillyslalom.github.io/RefractiveIndex.jl/dev)
[![Build Status](https://github.com/stillyslalom/RefractiveIndex.jl/workflows/CI/badge.svg)](https://github.com/stillyslalom/RefractiveIndex.jl/actions)

Provides an offline interface to [refractiveindex.info](http://refractiveindex.info).

### Examples
```julia
julia> using RefractiveIndex

julia> MgLiTaO3 = RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o")
Mg-LiTaO3 (Moutzouris et al. 2011: n(o) 0.450–1.551 µm; 8 mol.% Mg)
  n: Polynomial formula, 0.45–1.551 µm
  k: none

julia> MgLiTaO3(0.45) # default unit is microns
2.2373000025056826

julia> using Unitful

julia> MgLiTaO3(450u"nm") # auto-conversion from generic Unitful.jl length units
2.2373000025056826

julia> MgLiTaO3(450e-9, "m") # strings can be used to specify units (parsing is cached)
2.2373000025056826

julia> MgLiTaO3(2.5u"eV"), MgLiTaO3(20000, "cm-1") # photon energy, frequency, or wavenumber
(2.2122670410362435, 2.210467372618741)

julia> Ar = RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C")
Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
  n: Gases formula, 0.4679–2.0587 µm
  k: none

julia> Ar(532, "nm")
1.0002679711455778
```

Unitful.jl support loads as a package extension. Common unit strings (`"nm"`, `"µm"`, `"Å"`, `"eV"`, `"THz"`, `"cm-1"`, ...) work without it; `using Unitful` adds quantity arguments and parses any other unit string.

Database entries with both refractive index (`n`) and extinction coefficient (`k`) data are combined into a single `RefractiveMaterial`, even when `n` and `k` come from separate tables or formulas with different wavelength ranges:
```julia
julia> SiO = RefractiveMaterial("main", "SiO", "Hass")
SiO (Hass and Salzberg 1954: n,k 0.24–14.0 µm)
  n: tabulated, 0.24–14.0 µm
  k: tabulated, 0.24–14.0 µm

julia> SiO(0.6), extinction(SiO, 0.6)
(1.9655384615384617, 0.001)

julia> permittivity(SiO, 0.6) # (n + ik)²; use convention=:engineering for (n - jk)²
3.8633404437869827 + 0.003931076923076923im

julia> F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1");

julia> λrange(F1, :n), λrange(F1, :k), λrange(F1) # n range, k range, overlap (µm)
((0.4, 0.7), (0.33, 0.7), (0.4, 0.7))
```

Evaluating a material outside its valid wavelength range throws a `DomainError`. Pass `extrapolate=true` to extrapolate dispersion formulas or clamp tabulated data to its endpoints. Passed to the constructor, `RefractiveMaterial(...; extrapolate=true)` makes it the material's default, which also applies when another package (e.g. a transfer-matrix solver) evaluates the material.

Catalog glasses with thermal dispersion coefficients (SCHOTT, OHARA, CDGM, HOYA, HIKARI, and SUMITA) can be evaluated at arbitrary temperatures via the `T` keyword (in K or any Unitful temperature). Following the SCHOTT TIE-19 model (valid from -100 °C to +140 °C), the returned index is relative to air at temperature `T`:
```julia
julia> NBK7 = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7");

julia> conditions(NBK7)[:temperature] # reference temperature (K)
293

julia> NBK7(0.58756), NBK7(0.58756; T=333.15), NBK7(0.58756; T=60u"°C")
(1.5168001097398938, 1.5169156887390853, 1.5169156887390853)
```

Gas data (pages with a reference `temperature` and `pressure` in `conditions(m)`) can be evaluated at other temperatures and pressures via `T` and `p` (in Pa or any Unitful pressure). The Lorentz–Lorenz function `(n² - 1) / (n² + 2)` scales with ideal-gas density `p/T`:
```julia
julia> Ar = RefractiveMaterial("main", "Ar", "Peck-15C");

julia> conditions(Ar) # reference temperature (K) and pressure (Pa)
Dict{Symbol, Any} with 2 entries:
  :temperature => 288.15
  :pressure    => 101325

julia> Ar(0.8), Ar(0.8; p=2u"bar"), Ar(0.8; T=25u"°C", p=2u"bar")
(1.000265153441268, 1.0005233947525676, 1.0005058385242864)
```

Use `RefractiveIndex.search` to query the catalog by material name, formula, author, or common alias (e.g. `"sapphire"` for Al₂O₃). Results can be filtered by available data (`quantity=:n`, `:k`, or `:nk`) and required wavelength or interval (`λ`):
```julia
julia> matches = RefractiveIndex.search("sapphire"; quantity=:nk, λ=10)
6 matches:
1  main/Al2O3/Querry-o             Querry 1985: α-Al2O3 (Sapphire); n,k(o) 0.21–55.6 µm [Crystal] (Al2O3 (Aluminium sesquioxide, Sapphire, Alumina))
2  main/Al2O3/Querry-e             Querry 1985: α-Al2O3 (Sapphire); n,k(e) 0.21–55.6 µm [Crystal] (Al2O3 (Aluminium sesquioxide, Sapphire, Alumina))
3  main/Al2O3/Rodriguez_de_Marcos  Rodríguez de Marcos et al. 2025: n,k 3.1e-6–993 µm [Thin film] (Al2O3 (Aluminium sesquioxide, Sapphire, Alumina))
4  main/Al2O3/Franta               Franta et al. 2015: n,k 0.114–125 µm [Thin film] (Al2O3 (Aluminium sesquioxide, Sapphire, Alumina))
5  main/Al2O3/Kischkat             Kischkat et al. 2012: n,k 1.54–14.3 µm [Thin film] (Al2O3 (Aluminium sesquioxide, Sapphire, Alumina))
6  main/Al2O3/Querry               Querry 1985: Thin film (oxidized Al mirror); n,k 0.21–12.5 µm [Thin film] (Al2O3 (Aluminium sesquioxide, Sapphire, Alumina))

julia> Al2O3 = RefractiveMaterial(matches[1])
Al2O3 (Querry 1985: α-Al2O3 (Sapphire); n,k(o) 0.21–55.6 µm)
  n: tabulated, 0.21–55.5556 µm
  k: tabulated, 0.21–55.5556 µm

julia> RefractiveIndex.search("argon"; λ=(1550, "nm"))
2 matches:
1  main/Ar/Peck-0C   Peck and Fisher 1964: n 0.47–2.06 µm; 0 °C [Gas] (Ar (Argon))
2  main/Ar/Peck-15C  Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C [Gas] (Ar (Argon))
```

Nonlinear refractive index data (`n = n₀ + n₂I`) from the [n₂ database](https://refractiveindex.info/n2) can be loaded with `NonlinearMaterial` by `(shelf, book, page)` or URL. Calling a `NonlinearMaterial` returns `n₂` in m²/W, linearly interpolated across tabulated wavelengths when multiple points are available. Measurement details such as the technique and pulse duration (in seconds) are stored in `conditions`:
```julia
julia> SiO2 = NonlinearMaterial("main", "SiO2", "Milam")
SiO2 (Milam 1998)
  n2: tabulated (m²/W), 0.351–1.053 µm

julia> SiO2(1.053), SiO2(800u"nm")
(2.74e-20, 2.8650570342205325e-20)

julia> conditions(NonlinearMaterial("https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Adair"))
Dict{Symbol, Any} with 2 entries:
  :n2_method      => "TWM"
  :pulse_duration => 3.0e-9
```
All available n₂ entries are listed in `keys(RefractiveIndex.default_database().n2)`.

For anisotropic crystals, the database stores each polarization component or principal axis as a separate entry. `RefractiveIndex.optical_components` loads the full set of components as a `NamedTuple` given any single component:
```julia
julia> LiNbO3 = RefractiveIndex.optical_components("main", "LiNbO3", "Zelmon-e")
(o = RefractiveMaterial("main", "LiNbO3", "Zelmon-o"), e = RefractiveMaterial("main", "LiNbO3", "Zelmon-e"))

julia> LiNbO3.o(1.064), LiNbO3.e(1.064)
(2.232105615040773, 2.1555364752263153)

julia> keys(RefractiveIndex.optical_components("main", "KTiOPO4", "Kato-α"))
(:alpha, :beta, :gamma)
```

Custom materials can be constructed from tabulated measurements, dispersion formulas, or local YAML files in the refractiveindex.info format. Because `RefractiveMaterial` is a single concrete type, custom and catalog materials can be combined in type-stable collections without performance overhead. See [Custom materials](https://stillyslalom.github.io/RefractiveIndex.jl/dev/own_data/) in the documentation for details and curve-fitting examples:
```julia
julia> sample = RefractiveMaterial(; n=([0.4047, 0.5876, 1.014], [1.53024, 1.51680, 1.50731]), name="glass sample")
glass sample
  n: tabulated, 0.4047–1.014 µm
  k: none

julia> sellmeier = RefractiveIndex.Formula(2, [0, 1.2696, 0.0089245, 0.051358, 7.0525]);  # database formula 2

julia> fitted = RefractiveMaterial(; n=(sellmeier, (0.4047, 1.014)), name="glass sample (Sellmeier fit)");

julia> fitted(0.55)
1.5185168410579333

julia> RefractiveMaterial("measurements/glass-sample.yml")  # local YAML file in database format
```

### How to cite
If you use RefractiveIndex.jl in published work, please cite both this package (see [CITATION.cff](CITATION.cff)) and the refractiveindex.info database paper, and note the database version (`RefractiveIndex.DB_VERSION`):

> M. N. Polyanskiy, *Refractiveindex.info database of optical constants*, Scientific Data **11**, 94 (2024). https://doi.org/10.1038/s41597-023-02898-2

Primary literature citations for individual datasets are available in each material's `reference` field.

### Related projects
Database repository: https://github.com/polyanskiy/refractiveindex.info-database

Python database interface: https://github.com/toftul/refractiveindex
