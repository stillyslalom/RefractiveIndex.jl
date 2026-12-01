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

julia> MgLiTaO3(2.5u"eV"), MgLiTaO3(20000, "cm-1") # photon energy, frequency or wavenumber
(2.2122670410362435, 2.210467372618741)

julia> Ar = RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C")
Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)
  n: Gases formula, 0.4679–2.0587 µm
  k: none

julia> Ar(532, "nm")
1.0002679711455778
```

Pages with both refractive index (n) and extinction coefficient (k) data load as a single material, even when n and k come from separate entries with different wavelength ranges:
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

Wavelengths outside the range of the data throw a `DomainError`. `extrapolate=true` evaluates them anyway (formulas outside their stated range; tables held at their end values). Extrapolated values are not measured data and can be far off; check them before relying on them.

Catalog glasses (SCHOTT, OHARA, CDGM, HOYA, HIKARI, SUMITA) can be evaluated at other temperatures from their dn/dT constants, with `T` in kelvin or a Unitful temperature. The result is relative to air, like the catalog data (SCHOTT TIE-19 model, valid from -100 °C to +140 °C):
```julia
julia> NBK7 = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7");

julia> conditions(NBK7)[:temperature] # K, temperature of the data
293

julia> NBK7(0.58756), NBK7(0.58756; T=333.15), NBK7(0.58756; T=60u"°C")
(1.5168001097398938, 1.5169156887390853, 1.5169156887390853)
```

To find pages without knowing their ids, `RefractiveIndex.search` matches words against the ids and names of the n,k catalog and the other names of each material (e.g. "sapphire" for Al₂O₃), and can keep only the pages with n or k data (`quantity=:n`, `:k`, `:nk`) covering a wavelength or an interval (`λ`, in µm, with Unitful units, or as `(value, "unit")`):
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

The [n₂ database](https://refractiveindex.info/n2) of nonlinear refractive indices (n = n₀ + n₂I) is loaded with `NonlinearMaterial`, by shelf, book and page or by its URL. Calling it gives n₂ in m²/W, interpolated between the tabulated wavelengths; most pages give a single wavelength. `conditions` gives the measurement method and pulse duration (s):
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
`keys(RefractiveIndex.default_database().n2)` lists the n₂ pages.

### How to cite
If you use this package in published work, please cite the database paper and this package (see [CITATION.cff](CITATION.cff), or "Cite this repository" on GitHub), and state the database release (`RefractiveIndex.DB_VERSION`):

> M. N. Polyanskiy, *Refractiveindex.info database of optical constants*, Scientific Data **11**, 94 (2024). https://doi.org/10.1038/s41597-023-02898-2

The original publications of the data are listed in the `reference` of each material.

### Related projects
Database repository: https://github.com/polyanskiy/refractiveindex.info-database

Python database interface: https://github.com/toftul/refractiveindex
