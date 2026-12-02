using RefractiveIndex
using Test
using Logging
using Aqua
using Unitful
using ForwardDiff

midrange((λmin, λmax)) = λmin + 0.5(λmax - λmin)

# Bytes allocated by `f(args...)` after warmup. Wrapped in a function specialized on `f`
# and argument types so Julia 1.10 `@testset` result boxing is not counted.
function allocated(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

function testRM(material, n_ref)
    n = material(midrange(λrange(material, :n)))
    # Compare only fractional parts
    isapprox(n_ref % 1, n % 1, rtol=1e-3)
end

@testset "RefractiveIndex.jl" begin
    @testset "Measurement conditions" begin
        specs = conditions(RefractiveMaterial("main", "Ar", "Borzsonyi"))
        @test specs[:temperature] == 273
        @test specs[:pressure] == 100000
    end

    @testset "Dispersion formulas" begin
        # Sellmeier
        @test testRM(RefractiveMaterial("main", "Ar", "Grace-liquid-90K"), 1.2281)

        # Sellmeier-2
        @test testRM(RefractiveMaterial("main", "CdTe", "Marple"), 2.7273)

        # Polynomial
        @test testRM(RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o"), 2.1337)

        # RefractiveIndex.INFO
        @test testRM(RefractiveMaterial("main", "ZnTe", "Li"), 2.6605)

        # Cauchy
        @test testRM(RefractiveMaterial("main", "SF6", "Vukovic"), 1.00072071)

        # Gases
        @test testRM(RefractiveMaterial("main", "He", "Mansfield"), 1.000034724)

        # Herzberger
        @test testRM(RefractiveMaterial("main", "Si", "Edwards"), 3.4208)

        # Retro
        @test testRM(RefractiveMaterial("main", "AgBr", "Schröter"), 2.2600)

        # Exotic
        @test testRM(RefractiveMaterial("organic", "urea","Rosker-e"), 1.6000)
    end

    @testset "Tabular data" begin
        # RefractiveNK
        @test testRM(RefractiveMaterial("main", "ZnO", "Stelling"), 1.5970)
    end

    @testset "Reference values (toftul/refractiveindex)" begin
        # Values from the test suite of the Python package (https://github.com/toftul/refractiveindex),
        # at the wavelength (µm) given; one per dispersion formula plus tabulated data
        for (key, λ, n_ref, atol) in [
            (("main", "MgAl2O4", "Tropf"),      0.5, 1.72299,  1e-4),  # formula 1
            (("main", "Ar", "Borzsonyi"),       0.5, 1.00028,  1e-5),  # formula 2
            (("main", "BeAl6O10", "Pestryakov-α"), 0.5, 1.74817, 1e-4), # formula 3
            (("main", "BeAl2O4", "Walling-α"),  0.5, 1.74856,  1e-4),  # formula 4
            (("main", "SiC", "Shaffer"),        0.5, 2.6906,   1e-3),  # formula 5
            (("main", "Ar", "Bideau-Mehu"),     0.5, 1.000283, 1e-5),  # formula 6
            # toftul evaluates formulas outside their range; 2.0 µm is below this one's (2.4373 µm)
            (("main", "Si", "Edwards"),         2.0, 3.45229,  1e-4),  # formula 7, extrapolated
            (("main", "AgBr", "Schröter"),      0.5, 2.30945,  1e-4),  # formula 8
            (("organic", "urea", "Rosker-e"),   0.5, 1.61670,  1e-4),  # formula 9
        ]
            @test RefractiveMaterial(key...)(λ; extrapolate=(key[2] == "Si")) ≈ n_ref atol=atol
        end
        SiO = RefractiveMaterial("main", "SiO", "Hass")
        @test SiO(0.6) ≈ 1.96553846 atol=1e-7
        @test extinction(SiO, 0.6) ≈ 0.001 atol=1e-7
        @test permittivity(SiO, 0.6) ≈ 3.8633404437869827 + 0.003931076923076923im
    end

    @testset "Combined n and k data (#15)" begin
        # n as a formula, k as a table, with different ranges
        F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1")
        @test F1 isa RefractiveMaterial
        @test F1.n isa RefractiveIndex.Formula && F1.n.kind == 3
        @test RefractiveIndex.formula_name(F1.n) == "Polynomial"
        @test F1.k isa RefractiveIndex.LinearTable
        @test λrange(F1, :n) == (0.4, 0.7)
        @test λrange(F1, :k) == (0.33, 0.7)
        @test λrange(F1) == (0.4, 0.7)
        @test extinction(F1, 0.35) ≈ 4.5265e-7 rtol=1e-3
        @test_throws DomainError F1(0.35)  # k data only at 0.35 µm
        @test_throws DomainError permittivity(F1, 0.35)

        # Formula and tabulated n,k: n from the formula, k from the table
        PVP = RefractiveMaterial("organic", "polyvinylpyrrolidone", "Konig")
        @test PVP.n isa RefractiveIndex.Formula && PVP.n.kind == 5
        @test PVP(0.5) ≈ 1.5151 + 0.00279 * 0.5^-2 + 5.0756e-4 * 0.5^-4
        @test extinction(PVP, 0.5) == 0.0026427

        # n only: k = 0 in the permittivity, extinction throws
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test Ar.k === nothing
        @test permittivity(Ar, 0.5) == complex(Ar(0.5)^2)
        @test_throws ArgumentError extinction(Ar, 0.5)
        @test_throws ArgumentError λrange(Ar, :k)
        @test λrange(Ar) == λrange(Ar, :n) == (0.4679, 2.0587)

        # k only: n and permittivity throw, λrange gives the k range
        BaF2 = RefractiveMaterial("main", "BaF2", "Bosomworth-5K")
        @test BaF2.n === nothing
        @test_throws ArgumentError BaF2(100.0)
        @test_throws ArgumentError permittivity(BaF2, 100.0)
        @test λrange(BaF2) == λrange(BaF2, :k)

        # n and k ranges that do not overlap
        J = RefractiveMaterial("specs", "HIKARI-optical", "J-SF03HS")
        @test_throws ArgumentError λrange(J)
        @test_throws ArgumentError λrange(J, :x)
    end

    @testset "Wavelength range and extrapolation (#16)" begin
        Si = RefractiveMaterial("main", "Si", "Edwards")  # formula
        λmin, λmax = λrange(Si)
        @test_throws DomainError Si(100.0)
        @test_throws DomainError Si(λmin - 0.01)
        @test Si(λmin) isa Float64 && Si(λmax) isa Float64
        @test Si(λmax * (1 + 1e-12)) ≈ Si(λmax)  # rounding at the ends is accepted
        @test Si(100.0; extrapolate=true) ≈ 3.2374297894136768
        @test dispersion(Si, 100.0; extrapolate=true) == Si(100.0; extrapolate=true)
        @test Si(100u"μm"; extrapolate=true) == Si(100.0; extrapolate=true)
        @test Si(1e-4, "m"; extrapolate=true) == Si(100.0; extrapolate=true)

        SiO = RefractiveMaterial("main", "SiO", "Hass")  # tables: held at the end values
        λmin, λmax = λrange(SiO, :n)
        @test_throws DomainError SiO(100.0)
        @test_throws DomainError extinction(SiO, 100.0)
        @test SiO(100.0; extrapolate=true) == SiO(λmax)
        @test SiO(0.1; extrapolate=true) == SiO(λmin)
        @test extinction(SiO, 100.0; extrapolate=true) == extinction(SiO, λrange(SiO, :k)[2])
        @test permittivity(SiO, 100.0; extrapolate=true) == permittivity(SiO, λmax)
        @test_throws DomainError SiO(NaN)

        # A unit conversion that rounds just outside the range is accepted
        MgLiTaO3 = RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o")
        @test MgLiTaO3(450u"nm") ≈ MgLiTaO3(0.45)
    end

    @testset "Type stability" begin
        @test isconcretetype(RefractiveMaterial)
        mats = [RefractiveMaterial(k...) for k in [("main", "Ar", "Peck-15C"), ("main", "SiO", "Hass"),
                                                   ("specs", "HIKARI-optical", "F1"), ("main", "Si", "Edwards")]]
        @test eltype(mats) === RefractiveMaterial
        for m in mats
            λ = midrange(λrange(m))
            @test (@inferred m(λ)) isa Float64
            @test (@inferred permittivity(m, λ)) isa ComplexF64
        end
        stack(ms, λ) = sum(m -> m(λ; extrapolate=true), ms)
        @test allocated(stack, mats, 3.0) == 0
        # Glass (ThermalDispersion) and gas (IdealGas) temperature models at one call site
        heated = [mats[1], RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7")]
        stack_T(ms, λ, T) = sum(m -> m(λ; T), ms)
        @test (@inferred stack_T(heated, 0.8, 300.0)) isa Float64
        @test allocated(stack_T, heated, 0.8, 300.0) == 0
    end

    @testset "Formula evaluation" begin
        # Compiled (Horner) form against direct evaluation of the formula from its coefficients
        F = RefractiveIndex.Formula
        cases = [
            (1, [0.0, 1.03961212, 0.0774464, 0.231792344, 0.141484701, 1.01046945, 10.1755]),  # N-BK7, squared poles
            (2, [0.0, 1.03961212, 0.00600069867, 0.231792344, 0.0200179144, 1.01046945, 103.560653]),
            (3, [2.41667247, -0.00746725517, 2, 0.0168668464, -2, -1.29697272e-05, -4, 5.15992602e-05, -6, -1.81803614e-06, -8]),
            (3, [2.0, 0.1, 1.5]),       # non-integer exponent: direct evaluation
            (4, [2.3, 0.1, 2, 0.05, 2, 0.02, 0, 0.3, 1, 0.01, 2, -0.002, -2]),
            (5, [1.5151, 0.00279, -2, 5.0756e-4, -4]),
            (5, [1.4, 0.01, -1, 0.001, 3]),  # odd exponents: x = λ
            (6, [6.432135e-5, 2.8606021e-2, 144]),
            (8, [0.0, 0.5, 0.01, 0.001]),
        ]
        for (kind, c) in cases, λ in (0.45, 0.8, 1.6)
            f = F(kind, c)
            @test f.fast == !(kind == 3 && c[3] == 1.5)
            s = RefractiveIndex._direct(f, λ)
            ref = kind in (5, 6) ? s : kind == 8 ? sqrt((2s + 1) / (1 - s)) : sqrt(s)
            @test f(λ) ≈ ref rtol=1e-14
        end
        @test !F(7, [3.4, 0.14, 0, -2e-5, 2e-8]).fast
        @test_throws ArgumentError F(10, [1.0])
        @test_throws ArgumentError F(1, zeros(19))  # too many coefficients
    end

    @testset "Permittivity conventions" begin
        SiO = RefractiveMaterial("main", "SiO", "Hass")
        n, k = SiO(0.6), extinction(SiO, 0.6)
        @test permittivity(SiO, 0.6) == (n + im * k)^2
        @test permittivity(SiO, 0.6; convention=:physics) == (n + im * k)^2
        @test permittivity(SiO, 0.6; convention=:engineering) == (n - im * k)^2
        @test imag(permittivity(SiO, 0.6)) > 0
        @test permittivity(SiO, 600u"nm") == permittivity(SiO, 0.6)
        @test permittivity(SiO, 600, "nm") ≈ permittivity(SiO, 0.6)
        @test_throws ArgumentError permittivity(SiO, 0.6; convention=:other)
    end

    @testset "Display" begin
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test repr(Ar) == "RefractiveMaterial(\"main\", \"Ar\", \"Peck-15C\")"
        @test eval(Meta.parse(repr(Ar)))(0.5) == Ar(0.5)
        @test repr(MIME"text/plain"(), Ar) ==
              "Ar (Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C)\n  n: Gases formula, 0.4679–2.0587 µm\n  k: none"
        F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1")
        @test occursin("k: tabulated, 0.33–0.7 µm", repr(MIME"text/plain"(), F1))
        @test occursin("RefractiveMaterial(\"main\", \"Ar\", \"Peck-15C\")", repr(MIME"text/plain"(), [Ar, F1]))
        @test occursin("\nNotes: 15 °C, 760 torr (101.325 kPa)\nn: Gases formula, 0.4679–2.0587 µm\nk: none\nConditions: ",
                       sprint(showmetadata, Ar))
    end

    @testset "Deprecated fields" begin
        F1 = RefractiveMaterial("specs", "HIKARI-optical", "F1")
        @test (@test_deprecated F1.λrange) == λrange(F1)
        @test (@test_deprecated F1.dispersion) === F1.n
        BaF2 = RefractiveMaterial("main", "BaF2", "Bosomworth-5K")
        @test (@test_deprecated BaF2.dispersion) === BaF2.k
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test (@test_deprecated Ar.comment) == Ar.notes
        @test (@test_deprecated Ar.specs) == conditions(Ar)
        @test (@test_deprecated specifications(Ar)) == conditions(Ar)

        # v0.5 indexing: pages with several DATA entries loaded as a Vector, one per entry
        n1 = @test_deprecated F1[1]                       # formula n
        @test n1 isa RefractiveMaterial && n1.k === nothing && n1.n isa RefractiveIndex.Formula
        @test n1(0.5) == F1(0.5) && λrange(n1) == λrange(F1, :n)
        k2 = @test_deprecated F1[end]                     # tabulated k
        @test k2.n === nothing && extinction(k2, 0.35) == extinction(F1, 0.35)
        @test λrange(k2) == λrange(F1, :k) && k2.thermal === nothing
        PVP = RefractiveMaterial("organic", "polyvinylpyrrolidone", "Konig")
        nk = @test_deprecated PVP[2]                      # tabulated nk keeps both
        @test nk.n isa RefractiveIndex.LinearTable && nk.k isa RefractiveIndex.LinearTable
        ZnS = @test_deprecated RefractiveMaterial("main", "ZnS", "Amotchkina")[1]
        @test ZnS.k === nothing && λrange(ZnS) == (0.4, 14.0) && ZnS(2.0) isa Float64
        @test_throws BoundsError F1[3]
        @test_throws ArgumentError Ar[1]                  # single entry: never a Vector
        @test_throws ArgumentError RefractiveMaterial(; n=([0.5, 0.6], [1.5, 1.4]))[1]
    end

    @testset "Default extrapolation" begin
        λ = 5.0                                           # outside air/Ciddor (0.23–1.69 µm)
        air = RefractiveMaterial("other", "air", "Ciddor")
        airx = RefractiveMaterial("other", "air", "Ciddor"; extrapolate=true)
        @test !air.extrapolate && airx.extrapolate
        @test_throws DomainError air(λ)
        @test airx(λ) == air(λ; extrapolate=true) == dispersion(airx, λ)
        @test airx(5u"μm") == airx(5000, "nm") == airx(λ)
        @test permittivity(airx, λ) == permittivity(air, λ; extrapolate=true)
        @test_throws DomainError airx(λ; extrapolate=false)  # the call-site keyword wins
        @test_throws DomainError permittivity(airx, λ; extrapolate=false)

        # Copies with a new default
        off = RefractiveMaterial(airx; extrapolate=false)
        @test !off.extrapolate && off.id == air.id && off.n == air.n
        @test RefractiveMaterial(air; extrapolate=true)(λ) == airx(λ)
        @test RefractiveMaterial(airx).extrapolate

        # Every constructor accepts it
        SiO = RefractiveMaterial("main", "SiO", "Hass"; extrapolate=true)
        @test extinction(SiO, 100.0) == extinction(SiO, λrange(SiO, :k)[2])
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=other&book=air&page=Ciddor"; extrapolate=true).extrapolate
        @test RefractiveMaterial(first(RefractiveIndex.search("Ciddor"; book="air")); extrapolate=true).extrapolate
        @test RefractiveMaterial(; n=([0.5, 0.6], [1.5, 1.4]), extrapolate=true)(1.0) == 1.4
        file = joinpath(mktempdir(), "Ciddor.yml")
        cp(joinpath(RefractiveIndex.default_database().root, "data",
                    RefractiveIndex.default_database().nk[("other", "air", "Ciddor")].path), file)
        @test RefractiveMaterial(file; extrapolate=true)(λ) == airx(λ)
        LiNbO3 = RefractiveIndex.optical_components("main", "LiNbO3", "Zelmon-o"; extrapolate=true)
        @test all(m -> m.extrapolate, LiNbO3)
        F1x = RefractiveMaterial("specs", "HIKARI-optical", "F1"; extrapolate=true)
        @test (@test_deprecated F1x[1]).extrapolate         # indexing keeps the default

        # Temperature range of catalog glasses
        NBK7x = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7"; extrapolate=true)
        @test NBK7x(0.58756; T=500) == RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7")(0.58756; T=500, extrapolate=true)

        # Display
        @test sprint(show, airx) == "RefractiveMaterial(\"other\", \"air\", \"Ciddor\"; extrapolate=true)"
        @test sprint(show, air) == "RefractiveMaterial(\"other\", \"air\", \"Ciddor\")"
        @test endswith(sprint(show, MIME"text/plain"(), airx), "\n  extrapolate: true")
        @test !occursin("extrapolate", sprint(show, MIME"text/plain"(), air))
        @test occursin("Extrapolate: true", sprint(showmetadata, airx))
        @test sprint(show, RefractiveMaterial(; n=([0.5, 0.6], [1.5, 1.4]), name="s", extrapolate=true)) ==
              "RefractiveMaterial(<s>; extrapolate=true)"
        @test isconcretetype(RefractiveMaterial)
    end

    @testset "Metadata" begin
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test occursin("Peck", Ar.reference)
        @test strip(Ar.notes) == "15 °C, 760 torr (101.325 kPa)"
        @test conditions(Ar) == Dict(:temperature => 288.15, :pressure => 101325)
        @test isempty(properties(Ar))

        BAF2 = RefractiveMaterial("specs", "CDGM-optical", "BAF2")
        @test properties(BAF2)[:nd] == 1.569703
        @test properties(BAF2)[:thermal_dispersion][1][:type] == "formula A"
        @test conditions(BAF2)[:temperature] == 293
        @test length(BAF2.data) == 2

        # Data file in the format of the database `develop` branch (Nov 2026):
        # COMMENTS renamed to NOTES, Markdown text, empty fields
        mktempdir() do dir
            path = joinpath(dir, "page.yml")
            write(path, """
                REFERENCES: |
                    [*J. Opt. Soc. Am.* **54**, 1362 (1964)](https://doi.org/10.1364/JOSA.54.001362)
                NOTES: |
                    15 °C
                CONDITIONS:
                    temperature: 288.15
                PROPERTIES:
                DATA:
                  - type: formula 6
                    wavelength_range: 0.4679 2.0587
                    coefficients: 6.432135E-5 2.8606021E-2 144
                """)
            m = RefractiveIndex._load_material(path, "test")
            @test m.notes == "15 °C\n"
            @test startswith(m.reference, "[*J. Opt. Soc. Am.*")
            @test conditions(m) == Dict(:temperature => 288.15)
            @test isempty(properties(m))
            @test m(0.5) ≈ RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)
            @test repr(m) == "RefractiveMaterial(<test>)"
        end
    end

    @testset "Database objects" begin
        db = RefractiveIndex.default_database()
        @test db.version == RefractiveIndex.DB_VERSION
        @test isfile(joinpath(db.root, "catalog-nk.yml"))
        @test length(db) == length(collect(keys(db))) > 3000
        @test ("main", "Ar", "Peck-15C") in keys(db)
        @test RefractiveIndex.RI_LIB === db.nk
        # Another copy of the database, from its database/ folder
        copy = RefractiveIndex.Database(db.root; version="copy")
        @test copy.version == "copy" && length(copy) == length(db)
        @test repr(copy) == "RefractiveIndex.Database(\"copy\", $(length(db)) pages)"
        @test RefractiveMaterial("main", "Ar", "Peck-15C"; database=copy)(0.5) ==
              RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C"; database=copy)(0.5) ==
              RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)
        @test RefractiveIndex.Database(db.root).version == RefractiveIndex.DB_VERSION
        @test_throws ArgumentError RefractiveIndex.Database(dirname(db.root))
        # Only the pages in its catalog
        mktempdir() do dir
            write(joinpath(dir, "catalog-nk.yml"), """
                - SHELF: main
                  content:
                    - BOOK: Ar
                      content:
                        - PAGE: Peck-15C
                          name: "Peck"
                          data: main/Ar/nk/Peck-15C.yml
                        - PAGE: Peck-15C
                          name: "duplicate entry, ignored"
                          data: main/Ar/nk/other.yml
                """)
            mkpath(joinpath(dir, "data", "main", "Ar", "nk"))
            cp(joinpath(db.root, "data", db.nk[("main", "Ar", "Peck-15C")].path), joinpath(dir, "data", "main", "Ar", "nk", "Peck-15C.yml"))
            small = RefractiveIndex.Database(dir)
            @test collect(keys(small)) == [("main", "Ar", "Peck-15C")]
            @test small.nk[("main", "Ar", "Peck-15C")].name == "Peck"
            @test RefractiveMaterial("main", "Ar", "Peck-15C"; database=small)(0.5) ==
                  RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)
            @test_throws KeyError RefractiveMaterial("main", "Ar", "Borzsonyi"; database=small)
        end
    end

    @testset "URLs" begin
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar&page=Peck-15C")(0.5) == Ar(0.5)
        # Parameter order and fragments do not matter
        @test RefractiveMaterial("https://refractiveindex.info/?page=Peck-15C&book=Ar&shelf=main#x")(0.5) == Ar(0.5)
        # Percent-encoded UTF-8 and `+` for spaces
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=AgBr&page=Schr%C3%B6ter")(0.5) ==
              RefractiveMaterial("main", "AgBr", "Schröter")(0.5)
        @test RefractiveIndex._unescape_url("C6H12_n+-+polymethylpentene") == "C6H12_n - polymethylpentene"
        @test RefractiveIndex._unescape_url("100%") == "100%"
        @test_throws ArgumentError RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=Ar")
        # An n2 URL is not loaded as the n,k page with the same id (main/AgBr/Polyanskiy is in both)
        @test_throws ArgumentError RefractiveMaterial("https://refractiveindex.info/n2?shelf=main&book=AgBr&page=Polyanskiy")
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=AgBr&page=Polyanskiy") isa RefractiveMaterial
        @test_throws KeyError RefractiveMaterial("main", "Ar", "no-such-page")
    end

    @testset "Table and formula edge cases" begin
        clean = RefractiveIndex._clean_table
        table(raw) = (r = clean(raw); RefractiveIndex.LinearTable(r[:, 1], r[:, 2]))
        # Single wavelength
        CR39 = RefractiveMaterial("other", "CR-39", "mono")
        @test CR39(0.58929) == 1.452
        @test λrange(CR39) == (0.58929, 0.58929)
        @test_throws DomainError CR39(0.6)
        @test CR39(0.6; extrapolate=true) == 1.452
        # Repeated wavelength at the start of the table: rows are averaged
        T = table([0.3 1.0; 0.3 2.0; 0.4 3.0])
        @test T(0.3) == 1.5
        @test T(0.35) ≈ 2.25
        @test T(0.4) == 3.0
        # Unsorted rows
        @test table([0.4 3.0; 0.3 1.0])(0.35) ≈ 2.0
        # Truncated coefficient lists are rejected at load time
        bad = Dict{Symbol, Any}(:type => "formula 2", :wavelength_range => "0.7 13.5",
                                :coefficients => "3.6453 2.2057 0.1879 1.8377")
        @test_throws ArgumentError RefractiveIndex._sources([bad])
        bad[:coefficients] *= " 1600"
        @test RefractiveIndex._sources([bad])[1].kind == 2
        @test_throws ArgumentError RefractiveIndex._sources([Dict{Symbol, Any}(:type => "tabulated n2", :data => "1 2")])
        @test_throws ArgumentError RefractiveIndex._sources(Dict{Symbol, Any}[])
    end

    @testset "Spectral units (photon energy, frequency, wavenumber)" begin
        RI = RefractiveIndex
        # Constants from the exact SI values: hc/e in eV⋅µm, c in µm⋅THz
        @test RI.HC_EV_UM == Float64(big"6.62607015e-34" * 299792458 / big"1.602176634e-19" * 10^6)
        @test RI.C_UM_THZ == 299.792458

        # The same wavelength as a length, photon energy E = hc/λ, frequency f = c/λ and
        # wavenumber 1/λ, with Unitful and with unit strings
        energy(λ) = uconvert(u"eV", Unitful.h * Unitful.c0 / λ)
        freq(λ) = uconvert(u"THz", Unitful.c0 / λ)
        wavenumber(λ) = uconvert(u"cm^-1", 1 / λ)
        mats = [RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o"),    # formula
                RefractiveMaterial("main", "SiO", "Hass"),                     # tables n, k
                RefractiveMaterial("specs", "HIKARI-optical", "F1"),           # formula n, table k
                RefractiveMaterial("main", "Ar", "Peck-15C")]                  # gas
        for m in mats, λ in range(λrange(m)..., length=5)[2:4]
            λu = λ * u"μm"
            n = m(λ)
            for x in (energy(λu), freq(λu), wavenumber(λu), uconvert(u"J", energy(λu)),
                      uconvert(u"meV", energy(λu)), uconvert(u"PHz", freq(λu)), uconvert(u"m^-1", wavenumber(λu)))
                @test m(x) ≈ n rtol=1e-12
                @test dispersion(m, x) ≈ n rtol=1e-12
                @test permittivity(m, x) ≈ permittivity(m, λ) rtol=1e-12
                m.k === nothing || @test extinction(m, x) ≈ extinction(m, λ) rtol=1e-12
                # The same value with a unit string
                @test m(ustrip(x), string(unit(x))) ≈ n rtol=1e-12
            end
            for (x, u) in ((ustrip(energy(λu)), "eV"), (ustrip(freq(λu)), "THz"),
                           (ustrip(wavenumber(λu)), "cm-1"), (ustrip(wavenumber(λu)), "1/cm"),
                           (ustrip(wavenumber(λu)), "cm⁻¹"), (1e3 * ustrip(freq(λu)), "GHz"),
                           (1e12 * ustrip(freq(λu)), "Hz"))
                @test m(x, u) ≈ n rtol=1e-12
                @test permittivity(m, x, u) ≈ permittivity(m, λ) rtol=1e-12
                m.k === nothing || @test extinction(m, x, u) ≈ extinction(m, λ) rtol=1e-12
            end
        end
        # Round numbers: E [eV] = 1.2398419843320025 / λ [µm]
        MgLiTaO3 = mats[1]
        @test MgLiTaO3(2u"eV") == MgLiTaO3(2, "eV") == MgLiTaO3(2000, "meV") == MgLiTaO3(RI.HC_EV_UM / 2)
        @test MgLiTaO3(2u"eV") ≈ MgLiTaO3(619.92099216600125u"nm")
        @test MgLiTaO3(500u"THz") ≈ MgLiTaO3(599.584916u"nm")
        @test MgLiTaO3(20000u"cm^-1") ≈ MgLiTaO3(500u"nm")
        @test MgLiTaO3(20000, "cm-1") == MgLiTaO3(0.5)

        # extrapolate= is passed through; range errors report λ in µm
        F1 = mats[3]
        E = energy(0.35u"μm")
        @test_throws DomainError F1(E)
        @test_throws DomainError F1(ustrip(E), "eV")
        @test_throws DomainError permittivity(F1, E)
        @test F1(E; extrapolate=true) ≈ F1(0.35; extrapolate=true)
        @test F1(ustrip(E), "eV"; extrapolate=true) ≈ F1(0.35; extrapolate=true)
        @test permittivity(F1, E; extrapolate=true, convention=:engineering) ≈
              permittivity(F1, 0.35; extrapolate=true, convention=:engineering)
        @test extinction(F1, E) ≈ extinction(F1, 0.35)

        # Quantities that are not a spectral coordinate
        @test_throws ArgumentError MgLiTaO3(2u"kg")
        @test_throws ArgumentError MgLiTaO3(2u"m/s")
        @test_throws ArgumentError MgLiTaO3(2, "kg")
        @test_throws ArgumentError MgLiTaO3(2, "1")
        @test_throws ArgumentError MgLiTaO3(2, "not_a_unit")
        @test_throws ArgumentError dispersion(MgLiTaO3, 2, "kg")
        # Angular frequencies and wavenumbers are rejected rather than taken as f or 1/λ
        ω = 2π * freq(0.6u"μm")
        @test_throws ArgumentError MgLiTaO3(ustrip(u"s^-1", ω) * u"rad/s")
        @test_throws ArgumentError MgLiTaO3(ustrip(u"s^-1", ω), "rad/s")
        @test_throws ArgumentError MgLiTaO3(ustrip(u"s^-1", ω) * u"°/s")
        @test_throws ArgumentError MgLiTaO3(1e5u"rad/cm")
        @test_throws ArgumentError MgLiTaO3(1e15u"Hz2π")
        @test_throws ArgumentError MgLiTaO3(1e15u"rps")
        @test_throws ArgumentError MgLiTaO3(2u"eV/rad")
        @test occursin("2π", sprint(showerror, try MgLiTaO3(1e15u"rad/s") catch e e end))

        # Type-stable and allocation-free, like lengths
        mats2 = mats[1:3]
        for x in (2.0u"eV", 2u"eV", 500.0u"THz", 16000.0u"cm^-1", 3.2e-19u"J")
            @test (@inferred MgLiTaO3(x)) isa Float64
            @test (@inferred permittivity(mats[3], x; extrapolate=true)) isa ComplexF64
        end
        stack(ms, x) = sum(m -> m(x; extrapolate=true), ms)
        stacks(ms, x, u) = sum(m -> m(x, u; extrapolate=true), ms)
        @test allocated(stack, mats2, 2.0u"eV") == 0
        @test allocated(stack, mats2, 500.0u"THz") == 0
        @test allocated(stacks, mats2, 2.0, "eV") == 0

        # Uncached spectral unit strings from several threads at once
        units = ["zJ", "MHz", "m^-1", "μm^-1", "kHz", "μeV", "eV", "cm-1", "nm"]
        tounit(λ, u) = (q = uparse(u == "cm-1" ? "cm^-1" : u); d = dimension(q);
                        d == dimension(u"m") ? ustrip(Float64, q, λ) :
                        d == dimension(u"J") ? ustrip(Float64, q, Unitful.h * Unitful.c0 / λ) :
                        d == dimension(u"Hz") ? ustrip(Float64, q, Unitful.c0 / λ) : ustrip(Float64, q, 1 / λ))
        vals = Vector{Float64}(undef, 900)
        Threads.@threads for i in eachindex(vals)
            u = units[mod1(i, length(units))]
            vals[i] = MgLiTaO3(tounit(0.45u"μm", u), u)
        end
        @test all(v -> v ≈ 2.2373000025056826, vals)
        @test all(u -> haskey(RI.PARSED_UNITS, u), units[1:6])
    end

    @testset "Page IDs" begin
        db = RefractiveIndex.default_database()
        # Spaces and underscores match interchangeably; `m.id` stores the canonical catalog key
        key = ("organic", "C6H12_n - polymethylpentene", "Smith")
        @test key in keys(db)
        m = RefractiveMaterial("organic", "C6H12_n_-_polymethylpentene", "Smith")
        @test m.id == key
        @test repr(m) == "RefractiveMaterial(\"organic\", \"C6H12_n - polymethylpentene\", \"Smith\")"
        @test startswith(m.name, "C6H12_n - polymethylpentene (")
        @test RefractiveMaterial(key...)(50.0) == m(50.0)
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=organic&book=C6H12_n_-_polymethylpentene&page=Smith").id == key
        @test RefractiveMaterial("https://refractiveindex.info/?shelf=organic&book=C6H12_n+-+polymethylpentene&page=Smith").id == key
        @test length(db.normalized) == length(db)  # no ambiguous ids in the included database

        # Not found: a KeyError, after logging similar pages if there are any
        @test_logs (:info, r"Similar pages:\n  \(\"main\", \"BeAl2O4\", \"Walling-α\"\)") #=
            =# @test_throws KeyError RefractiveMaterial("main", "BeAl2O4", "Walling-a")
        @test_logs @test_throws KeyError RefractiveMaterial("main", "Ar", "no-such-page")
        similar = RefractiveIndex._similar_pages
        @test similar(db, ("mian", "ar", "Peck-15C"))[1] == ("main", "Ar", "Peck-15C")
        @test similar(db, ("other", "BeAl2O4", "Walling-α"))[1] == ("main", "BeAl2O4", "Walling-α")  # other shelf
        @test similar(db, ("main", "As2S3", "Slavich-abinitio-a")) ==  # same up to the last `-suffix`
              [("main", "As2S3", "Slavich-abinitio-$s") for s in ("alpha", "beta", "gamma")]
        @test isempty(similar(db, ("main", "Ar", "no-such-page")))
        @test RefractiveIndex._distance("kitten", "sitting") == 3
        @test RefractiveIndex._distance("", "αβ") == 2

        # The table of renamed pages is up to date with the included database
        for (old, new) in RefractiveIndex.PAGE_ALIASES
            @test !(old in keys(db))
            @test new in keys(db)
        end

        # Ambiguous ids and renamed pages, in a small database
        mktempdir() do dir
            write(joinpath(dir, "catalog-nk.yml"), """
                - SHELF: main
                  content:
                    - BOOK: Ar
                      content:
                        - PAGE: Peck-a
                          name: "Peck"
                          data: main/Ar/nk/Peck-15C.yml
                        - PAGE: Peck b c
                          name: "Peck, with spaces"
                          data: main/Ar/nk/Peck-15C.yml
                        - PAGE: Peck_b_c
                          name: "Peck, with underscores"
                          data: main/Ar/nk/Peck-15C.yml
                    - BOOK: Ar gas
                      content:
                        - PAGE: Peck
                          name: "Peck"
                          data: main/Ar/nk/Peck-15C.yml
                """)
            mkpath(joinpath(dir, "data", "main", "Ar", "nk"))
            cp(joinpath(db.root, "data", db.nk[("main", "Ar", "Peck-15C")].path), joinpath(dir, "data", "main", "Ar", "nk", "Peck-15C.yml"))
            small = RefractiveIndex.Database(dir)
            Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
            @test RefractiveMaterial("main", "Ar_gas", "Peck"; database=small).id == ("main", "Ar gas", "Peck")
            @test RefractiveMaterial("main", "Ar gas", "Peck"; database=small)(0.5) == Ar(0.5)
            @test RefractiveMaterial("main", "Ar", "Peck b c"; database=small).id == ("main", "Ar", "Peck b c")
            @test RefractiveMaterial("main", "Ar", "Peck_b_c"; database=small).id == ("main", "Ar", "Peck_b_c")
            err = try
                RefractiveMaterial("main", "Ar", "Peck_b c"; database=small)
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("(\"main\", \"Ar\", \"Peck b c\"), (\"main\", \"Ar\", \"Peck_b_c\")", err.msg)

            # Renamed pages: an old id loads the current page if the database has it
            aliases = RefractiveIndex.PAGE_ALIASES
            @test !haskey(aliases, ("main", "Ar", "Peck-α"))
            aliases[("main", "Ar", "Peck-α")] = ("main", "Ar", "Peck-a")
            aliases[("main", "Ar gas", "Peck old")] = ("main", "Ar gas", "Peck")
            aliases[("main", "Ar", "Peck-a")] = ("main", "Ar", "Peck_b_c")  # the old id is in `small`
            try
                m = @test_deprecated r"renamed to \(\"main\", \"Ar\", \"Peck-a\"\)" RefractiveMaterial("main", "Ar", "Peck-α"; database=small)
                @test m.id == ("main", "Ar", "Peck-a")
                @test m(0.5) == Ar(0.5)
                # With spaces or underscores
                @test (@test_deprecated RefractiveMaterial("main", "Ar_gas", "Peck_old"; database=small)).id == ("main", "Ar gas", "Peck")
                # A page with the old id is loaded as is
                @test RefractiveMaterial("main", "Ar", "Peck-a"; database=small).id == ("main", "Ar", "Peck-a")
                # Not in a database without the current page
                @test_logs (:info,) @test_throws KeyError RefractiveMaterial("main", "Ar", "Peck-α")
                # The old id of a page is suggested for its new id, in an older database
                @test similar(small, ("main", "Ar", "Peck-new"), Dict(("main", "Ar", "Peck-a") => ("main", "Ar", "Peck-new")))[1] ==
                      ("main", "Ar", "Peck-a")
            finally
                delete!(aliases, ("main", "Ar", "Peck-α"))
                delete!(aliases, ("main", "Ar gas", "Peck old"))
                delete!(aliases, ("main", "Ar", "Peck-a"))
            end
        end
    end

    @testset "Temperature dependence" begin
        NBK7 = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7")
        t = NBK7.thermal
        @test t isa RefractiveIndex.ThermalDispersion
        @test (t.D0, t.D1, t.D2, t.E0, t.E1, t.λtk) == (1.86e-6, 1.31e-8, -1.37e-11, 4.34e-7, 6.27e-10, 0.17)
        @test t.T0 == conditions(NBK7)[:temperature] == 293

        # The SCHOTT model (TIE-19 eqs. 3–9), written out
        λ, T = 0.5, 353.15
        n0 = NBK7(λ)
        ΔT = T - 293
        Δabs = (n0^2 - 1) / (2n0) * (1.86e-6ΔT + 1.31e-8ΔT^2 - 1.37e-11ΔT^3 +
                                     (4.34e-7ΔT + 6.27e-10ΔT^2) / (λ^2 - 0.17^2))
        nair(TC) = 1 + (6432.8 + 2949810 / (146 - λ^-2) + 25540 / (41 - λ^-2)) * 1e-8 / (1 + 3.4785e-3 * (TC - 15))
        @test NBK7(λ; T) ≈ (n0 * nair(293 - 273.15) + Δabs) / nair(T - 273.15) rtol=1e-15
        @test 2.9e-6 < (NBK7(λ; T) - n0) / ΔT < 3.7e-6  # data sheet: 3.1 (e), 3.7 (g) at +60/+80 °C

        # Default and reference temperature: the data value, unchanged
        @test NBK7(λ; T=nothing) === n0
        @test NBK7(λ; T=293) === n0
        @test permittivity(NBK7, λ; T=293) === permittivity(NBK7, λ)
        @test permittivity(NBK7, λ; T) == complex(NBK7(λ; T), extinction(NBK7, λ))^2  # k as tabulated

        # Units: K or °C, any wavelength input
        @test NBK7(λ; T=80u"°C") == NBK7(λ; T=353.15) == NBK7(λ; T=353.15u"K")
        @test NBK7(500u"nm"; T=80u"°C") == NBK7(500, "nm"; T=80u"°C") == dispersion(NBK7, λ; T)
        @test_throws Unitful.DimensionError NBK7(λ; T=1u"m")

        # SCHOTT N-BK7 data sheet (catalog 2017-01-20 and 2023): temperature coefficients in
        # 1e-6/K, relative to air (rel) and vacuum (abs), mean over each temperature range,
        # at 1060.0 nm, e (546.07 nm) and g (435.83 nm). The data sheet rounds to 0.1e-6/K.
        nabs(λ, T) = NBK7(λ; T) * RefractiveIndex._n_air(λ, T)   # absolute index
        for ((T1, T2), rel, abs) in [((-40, -20), (2.4, 2.9, 3.3), (0.3, 0.8, 1.2)),
                                     ((20, 40), (2.4, 3.0, 3.5), (1.1, 1.6, 2.1)),
                                     ((60, 80), (2.5, 3.1, 3.7), (1.5, 2.1, 2.7))]
            for (i, λ) in enumerate((1.06, 0.54607, 0.43583))
                T1K, T2K = T1 + 273.15, T2 + 273.15
                @test (NBK7(λ; T=T2K) - NBK7(λ; T=T1K)) / 20 * 1e6 ≈ rel[i] atol=0.055
                @test (nabs(λ, T2K) - nabs(λ, T1K)) / 20 * 1e6 ≈ abs[i] atol=0.055
            end
        end
        # OHARA S-BSL7 (T0 = 25 °C), data sheet in the OHARA catalog 2017-11-30: relative
        # temperature coefficients in 1e-6/K at t, C', He-Ne, D, e, F', g. These are measured
        # values, not the model; they agree with it within 0.1e-6/K.
        SBSL7 = RefractiveMaterial("specs", "OHARA-optical", "S-BSL7")
        @test SBSL7.thermal.T0 == 298
        λs = (1.01398, 0.64385, 0.6328, 0.58929, 0.54607, 0.47999, 0.435835)
        for ((T1, T2), rel) in [((-40, -20), (2.1, 2.3, 2.3, 2.4, 2.5, 2.7, 3.0)),
                                ((0, 20), (2.2, 2.5, 2.5, 2.6, 2.7, 3.0, 3.2)),
                                ((20, 40), (2.2, 2.6, 2.6, 2.7, 2.8, 3.1, 3.3)),
                                ((60, 80), (2.4, 2.7, 2.7, 2.9, 3.0, 3.3, 3.6))]
            for (i, λ) in enumerate(λs)
                dndT = (SBSL7(λ; T=(T2)u"°C") - SBSL7(λ; T=(T1)u"°C")) / 20 * 1e6
                @test dndT ≈ rel[i] atol=0.1
            end
        end

        # Temperature range of the model (-100 °C to +140 °C), resonance λ_TK
        @test_throws DomainError NBK7(λ; T=20)     # 20 K: T is in kelvin
        @test_throws DomainError NBK7(λ; T=150u"°C")
        @test NBK7(λ; T=-100u"°C") isa Float64 && NBK7(λ; T=140u"°C") isa Float64
        @test NBK7(λ; T=150u"°C", extrapolate=true) > NBK7(λ; T=140u"°C")
        @test_throws DomainError NBK7(3.0; T=300)  # the n data range still applies
        NIFSV = RefractiveMaterial("specs", "HIKARI-misc", "NIFS-V")  # n data below λ_TK = 0.235 µm
        @test_throws DomainError NIFSV(0.2; T=300)
        @test NIFSV(0.3; T=300) isa Float64

        # Pages without temperature coefficients (or with other types: single dn/dT values)
        @test_throws ArgumentError RefractiveMaterial("main", "Ar", "Grace-liquid-90K")(0.5; T=80)
        @test_throws ArgumentError NBK7(λ; T=300, p=1e5)  # TIE-19 fixes standard pressure
        @test_throws ArgumentError NBK7(λ; p=1e5)
        CaF2 = RefractiveMaterial("specs", "CRYSTRAN-optical", "CaF2")  # type: constant
        @test properties(CaF2)[:thermal_dispersion][1][:type] == "constant"
        @test CaF2.thermal === nothing
        @test_throws ArgumentError CaF2(0.5; T=300)
        @test_throws MethodError extinction(NBK7, λ; T=300)  # no temperature model for k
        _thermal = RefractiveIndex._thermal
        props(e) = Dict{Symbol, Any}(:thermal_dispersion => [e])
        A = Dict{Symbol, Any}(:type => "formula A", :coefficients => "1 2 3 4 5 6")
        @test _thermal(props(A), Dict{Symbol, Any}(:temperature => 293)) == RefractiveIndex.ThermalDispersion(1:6..., 293)
        @test _thermal(props(A), Dict{Symbol, Any}()) === nothing                     # no T0
        @test _thermal(props(A), Dict{Symbol, Any}(:temperature => "20 °C")) === nothing
        A[:coefficients] = "1 2 3 4 5"
        @test _thermal(props(A), Dict{Symbol, Any}(:temperature => 293)) === nothing  # malformed
        @test _thermal(props(Dict{Symbol, Any}(:type => "formula B")), Dict{Symbol, Any}(:temperature => 293)) === nothing

        # Type-stable and allocation-free
        @test (@inferred NBK7(λ; T=300.0)) isa Float64
        @test (@inferred NBK7(λ; T=25u"°C")) isa Float64
        @test (@inferred permittivity(NBK7, λ; T=300)) isa ComplexF64
        at(m, λ, T) = m(λ; T)
        @test allocated(at, NBK7, λ, 300.0) == 0
        @test allocated(at, NBK7, λ, 25u"°C") == 0
    end

    @testset "Gas temperature and pressure" begin
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test Ar.thermal == RefractiveIndex.IdealGas(288.15, 101325)
        λ = 0.8
        n0 = Ar(λ)

        # Lorentz–Lorenz function scales with ideal-gas density p/T
        L(n) = (n - 1) * (n + 1) / (n^2 + 2)
        for (T, p) in [(250.0, 101325.0), (350.0, 5e4), (288.15, 2e6)]
            @test L(Ar(λ; T, p)) ≈ L(n0) * (p / 101325) * (288.15 / T) rtol=1e-11
        end
        @test (Ar(λ; p=101.325) - 1) / (n0 - 1) ≈ 1e-3 rtol=1e-4  # n - 1 ∝ density to O(n - 1)
        @test Ar(λ; p=0) ≈ 1 atol=1e-15  # vacuum

        # Reference conditions and omitted keywords: the data value, unchanged
        @test Ar(λ; T=288.15) === Ar(λ; p=101325) === Ar(λ; T=288.15, p=101325) === n0
        @test Ar(λ; T=300) === Ar(λ; T=300, p=101325)
        @test Ar(λ; p=2e5) === Ar(λ; T=288.15, p=2e5)
        @test permittivity(Ar, λ; T=300, p=2e5) == complex(Ar(λ; T=300, p=2e5))^2

        # Units: K or °C, Pa or any Unitful pressure, any wavelength input
        @test Ar(λ; T=25u"°C", p=2u"bar") == Ar(λ; T=298.15, p=2e5)
        @test Ar(λ; p=1u"atm") === n0
        @test Ar(800u"nm"; p=760u"Torr") ≈ Ar(800, "nm"; p=101325) == n0
        @test_throws Unitful.DimensionError Ar(λ; p=1u"m")
        @test_throws ArgumentError Ar(λ; p=2im)

        # Peck and Fisher 1964 measured Ar at 0 °C and 15 °C; scaling the 0 °C data to 15 °C
        # reproduces the 15 °C data within 2e-4 of n - 1 (the non-ideal gas correction)
        Ar0 = RefractiveMaterial("main", "Ar", "Peck-0C")
        for λ in (0.5, 1.0, 2.0)
            @test Ar0(λ; T=288.15) - 1 ≈ Ar(λ) - 1 rtol=2.5e-4
        end
        # Borzsonyi et al. 2008 data (0 °C, 1000 mbar) agrees at 15 °C, 1 atm
        @test RefractiveMaterial("main", "Ar", "Borzsonyi")(λ; T=288.15, p=101325) - 1 ≈ n0 - 1 rtol=5e-4

        # Gas pages across shelves and data types (formula 2, 5, 6, tabulated)
        for key in [("main", "He", "Ermolov"), ("main", "Ar", "Larsen"), ("organic", "methane", "Loria"),
                    ("other", "air", "Ciddor"), ("main", "Xe", "Borzsonyi")]
            m = RefractiveMaterial(key...)
            @test m.thermal isa RefractiveIndex.IdealGas
            λm = midrange(λrange(m, :n))
            @test 1 < m(λm) < m(λm; p=10u"bar") < m(λm; p=10u"bar", T=-50u"°C")
        end

        # Invalid states and the Lorentz–Lorenz pole
        @test_throws DomainError Ar(λ; T=0)
        @test_throws DomainError Ar(λ; T=-300u"°C")
        @test_throws DomainError Ar(λ; p=-1)
        @test_throws DomainError Ar(λ; p=1e12)
        @test_throws DomainError Ar(0.3; p=2e5)  # the n data range still applies
        @test Ar(0.3; p=2e5, extrapolate=true) > Ar(0.3; extrapolate=true)

        # Custom gas data
        gas = RefractiveMaterial(; n=([0.5, 1.0], [1.0003, 1.0002]),
                                 conditions=Dict(:temperature => 273.15, :pressure => 101325))
        @test gas.thermal == RefractiveIndex.IdealGas(273.15, 101325)
        @test L(gas(0.5; p=2 * 101325)) ≈ 2L(1.0003) rtol=1e-12
        _ideal_gas = RefractiveIndex._ideal_gas
        @test _ideal_gas(Dict{Symbol, Any}(:temperature => 293)) === nothing
        @test _ideal_gas(Dict{Symbol, Any}(:pressure => 101325)) === nothing
        @test _ideal_gas(Dict{Symbol, Any}(:temperature => 293, :pressure => "1 atm")) === nothing
        @test _ideal_gas(Dict{Symbol, Any}(:temperature => 293, :pressure => 0)) === nothing

        # Type-stable and allocation-free
        @test (@inferred Ar(λ; T=300.0, p=1e5)) isa Float64
        @test (@inferred Ar(λ; p=2u"bar")) isa Float64
        @test (@inferred permittivity(Ar, λ; T=300.0)) isa ComplexF64
        at(m, λ, T, p) = m(λ; T, p)
        @test allocated(at, Ar, λ, 300.0, 1e5) == 0
        @test allocated(at, Ar, λ, 25u"°C", 2u"bar") == 0
    end

    @testset "Nonlinear refractive index (n2)" begin
        db = RefractiveIndex.default_database()
        @test length(db.n2) > 200
        @test ("main", "SiO2", "Milam") in keys(db.n2)
        @test !(("main", "SiO2", "Milam") in keys(db))  # keys(db) are the n,k pages
        @test isconcretetype(NonlinearMaterial)

        # A table: the values of its rows (m²/W), linear in between
        SiO2 = NonlinearMaterial("main", "SiO2", "Milam")
        @test SiO2.id == ("main", "SiO2", "Milam")
        @test SiO2.name == "SiO2 (Milam 1998)"
        @test occursin("Milam", SiO2.reference)
        @test strip(SiO2.notes) == "Fused silica."
        @test isempty(conditions(SiO2)) && isempty(properties(SiO2))
        @test SiO2.data == [Dict{Symbol, Any}(:type => "tabulated n2", :data => "0.351 3.60e-20\n0.527 3.00e-20\n1.053 2.74e-20\n")]
        @test λrange(SiO2) == (0.351, 1.053)
        @test SiO2(0.351) == 3.60e-20
        @test SiO2(0.527) == 3.00e-20
        @test SiO2(1.053) == 2.74e-20
        @test SiO2(0.79) ≈ 3.00e-20 + (2.74e-20 - 3.00e-20) * (0.79 - 0.527) / (1.053 - 0.527)
        @test SiO2(800u"nm") == SiO2(0.8)
        @test SiO2(800, "nm") ≈ SiO2(0.8)
        @test SiO2(1053u"nm") ≈ 2.74e-20
        @test SiO2(RefractiveIndex.HC_EV_UM / 0.8, "eV") ≈ SiO2(0.8)
        @test SiO2(uconvert(u"THz", Unitful.c0 / 0.8u"μm")) ≈ SiO2(0.8)
        @test (@inferred SiO2(0.8)) isa Float64
        @test (@inferred SiO2(800.0u"nm")) isa Float64
        n2sum(ms, λ) = sum(m -> m(λ; extrapolate=true), ms)
        ms = [SiO2, NonlinearMaterial("main", "SiO2", "Adair")]
        @test eltype(ms) === NonlinearMaterial
        @test allocated(n2sum, ms, 0.8) == 0

        # Outside the data: a DomainError, or the end values with extrapolate=true
        @test_throws DomainError SiO2(2.0)
        @test_throws DomainError SiO2(0.3)
        @test_throws DomainError SiO2(2u"μm")
        @test_throws DomainError SiO2(2, "μm")
        @test_throws DomainError SiO2(NaN)
        @test SiO2(1.053 * (1 + 1e-12)) ≈ 2.74e-20  # rounding at the ends is accepted
        @test SiO2(2.0; extrapolate=true) == 2.74e-20
        @test SiO2(0.3; extrapolate=true) == 3.60e-20
        @test SiO2(2u"μm"; extrapolate=true) == 2.74e-20
        @test SiO2(2, "μm"; extrapolate=true) == 2.74e-20
        @test occursin("n2 data range is 0.351–1.053 µm", sprint(showerror, try SiO2(2.0) catch e e end))

        # Most pages give a single wavelength
        Adair = NonlinearMaterial("main", "SiO2", "Adair")
        @test λrange(Adair) == (1.064, 1.064)
        @test Adair(1.064) == 2.46e-20
        @test Adair(1064u"nm") ≈ 2.46e-20
        @test_throws DomainError Adair(0.8)
        @test occursin("n2 data is at 1.064 µm only", sprint(showerror, try Adair(0.8) catch e e end))
        @test Adair(0.8; extrapolate=true) == 2.46e-20
        @test conditions(Adair) == Dict(:n2_method => "TWM", :pulse_duration => 3.0e-9)
        @test NonlinearMaterial("main", "CdS", "Sheik-Bahae")(0.532) == -5.38e-17  # self-defocusing
        Ar = NonlinearMaterial("main", "Ar", "Shaw")  # a gas, with temperature and pressure
        @test Ar(0.248) == 2.9e-23
        @test conditions(Ar)[:temperature] == 300 && conditions(Ar)[:pressure] == 101325
        AMTIR = NonlinearMaterial("glass", "AMTIR-1", "Ensley")
        @test AMTIR(2.0) == 3.8e-18 && AMTIR(3.9) == 7.5e-18
        @test conditions(AMTIR) == Dict(:n2_method => "Z-scan", :pulse_duration => 100e-15)

        # Display
        @test repr(SiO2) == "NonlinearMaterial(\"main\", \"SiO2\", \"Milam\")"
        @test eval(Meta.parse(repr(SiO2)))(0.8) == SiO2(0.8)
        @test repr(MIME"text/plain"(), SiO2) == "SiO2 (Milam 1998)\n  n2: tabulated (m²/W), 0.351–1.053 µm"
        @test repr(MIME"text/plain"(), Adair) == "SiO2 (Adair et al. 1989)\n  n2: 2.46e-20 m²/W at 1.064 µm"
        @test occursin("\nNotes: Fused silica.\nn2: tabulated (m²/W), 0.351–1.053 µm\nConditions: ", sprint(showmetadata, SiO2))
        @test occursin("NonlinearMaterial(\"main\", \"SiO2\", \"Milam\")", repr(MIME"text/plain"(), [SiO2, Adair]))

        # URLs: the n2 URLs of the website (path /n2)
        @test NonlinearMaterial("https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam").id == SiO2.id
        @test NonlinearMaterial("https://refractiveindex.info/n2/?page=Milam&book=SiO2&shelf=main#x").id == SiO2.id
        @test NonlinearMaterial("refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam").id == SiO2.id
        @test_throws ArgumentError NonlinearMaterial("https://refractiveindex.info/?shelf=main&book=SiO2&page=Milam")
        @test_throws ArgumentError NonlinearMaterial("https://refractiveindex.info/n2?shelf=main&book=SiO2")
        @test RefractiveIndex._url_path("https://refractiveindex.info/?shelf=main") == ""
        @test RefractiveIndex._url_path("https://refractiveindex.info") == ""

        # Ids of the other catalog are pointed out; similar ids are logged as for n,k pages
        @test_logs (:info, r"an n2 \(nonlinear refractive index\) page with this id: load it with NonlinearMaterial") #=
            =# @test_throws KeyError RefractiveMaterial("main", "SiO2", "Milam")
        @test_logs (:info, r"an n,k page with this id: load it with RefractiveMaterial") #=
            =# @test_throws KeyError NonlinearMaterial("main", "Ar", "Peck-15C")
        @test_logs (:info, r"^No n2 page .* Similar pages:\n  \(\"main\", \"SiO2\", \"Milam\"\)") #=
            =# @test_throws KeyError NonlinearMaterial("main", "SiO2", "Milan")
        @test_logs @test_throws KeyError NonlinearMaterial("main", "SiO2", "no-such-page")
        @test RefractiveIndex._similar_pages(db, ("main", "sio2", "Milam"); catalog=:n2)[1] == ("main", "SiO2", "Milam")
        @test_throws ArgumentError RefractiveIndex._similar_pages(db, ("main", "SiO2", "Milam"); catalog=:x)
        # An id in both catalogs: each loads its own page
        @test ("main", "AgBr", "Polyanskiy") in keys(db) && ("main", "AgBr", "Polyanskiy") in keys(db.n2)
        @test RefractiveMaterial("main", "AgBr", "Polyanskiy") isa RefractiveMaterial
        @test NonlinearMaterial("main", "AgBr", "Polyanskiy") isa NonlinearMaterial

        # Other copies of the database: without catalog-n2.yml (releases before the n2
        # database), then with one
        mktempdir() do dir
            write(joinpath(dir, "catalog-nk.yml"), """
                - SHELF: main
                  content:
                    - BOOK: Ar
                      content:
                        - PAGE: Peck-15C
                          name: "Peck"
                          data: main/Ar/nk/Peck-15C.yml
                """)
            mkpath(joinpath(dir, "data", "main", "Ar", "nk"))
            cp(joinpath(db.root, "data", db.nk[("main", "Ar", "Peck-15C")].path), joinpath(dir, "data", "main", "Ar", "nk", "Peck-15C.yml"))
            old = RefractiveIndex.Database(dir)
            @test isempty(old.n2) && isempty(keys(old.n2))
            @test_throws ArgumentError NonlinearMaterial("main", "SiO2", "Milam"; database=old)
            @test RefractiveMaterial("main", "Ar", "Peck-15C"; database=old)(0.5) == RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)

            write(joinpath(dir, "catalog-n2.yml"), """
                - DIVIDER: "Research data"
                - SHELF: main
                  content:
                    - BOOK: SiO2
                      content:
                        - DIVIDER: "Fused silica"
                        - PAGE: Milam
                          name: "Milam"
                          data: main/SiO2/n2/Milam.yml
                        - PAGE: Milam fused
                          name: "with a space"
                          data: main/SiO2/n2/Milam.yml
                        - PAGE: bad
                          name: "unreadable table"
                          data: main/SiO2/n2/bad.yml
                        - PAGE: missing
                          name: "no data file"
                          data: main/SiO2/n2/missing.yml
                """)
            mkpath(joinpath(dir, "data", "main", "SiO2", "n2"))
            cp(joinpath(db.root, "data", db.n2[("main", "SiO2", "Milam")].path), joinpath(dir, "data", "main", "SiO2", "n2", "Milam.yml"))
            write(joinpath(dir, "data", "main", "SiO2", "n2", "bad.yml"), """
                REFERENCES: x
                DATA:
                  - type: tabulated n2
                    data: |
                        2.0 1.80-17
                """)
            small = RefractiveIndex.Database(dir)
            @test collect(keys(small)) == [("main", "Ar", "Peck-15C")]
            @test sort!(collect(keys(small.n2))) == [("main", "SiO2", k) for k in ("Milam", "Milam fused", "bad", "missing")]
            @test NonlinearMaterial("main", "SiO2", "Milam"; database=small)(0.8) == SiO2(0.8)
            @test NonlinearMaterial("main", "SiO2", "Milam_fused"; database=small).id == ("main", "SiO2", "Milam fused")
            @test NonlinearMaterial("https://refractiveindex.info/n2?shelf=main&book=SiO2&page=Milam+fused"; database=small).name ==
                  "SiO2 (with a space)"
            @test_throws ArgumentError NonlinearMaterial("main", "SiO2", "bad"; database=small)
            @test occursin("1.80-17", sprint(showerror, try NonlinearMaterial("main", "SiO2", "bad"; database=small) catch e e end))
            @test_throws ErrorException NonlinearMaterial("main", "SiO2", "missing"; database=small)
            @test_throws KeyError NonlinearMaterial("main", "SiO2", "Adair"; database=small)
        end

        # Data files in the format of the database `develop` branch (NOTES); unsorted rows
        # and repeated wavelengths are handled as for n,k tables
        mktempdir() do dir
            path = joinpath(dir, "page.yml")
            write(path, """
                REFERENCES: |
                    Test
                NOTES: |
                    Z-scan, 100 fs
                CONDITIONS:
                    n2_method: Z-scan
                    pulse_duration: 100e-15
                    temperature: 293
                DATA:
                  - type: tabulated n2
                    data: |
                        1.5 2.0e-20
                        1.0 3.0e-20
                        1.0 1.0e-20
                """)
            m = RefractiveIndex._load_nonlinear(path, "test")
            @test m.notes == "Z-scan, 100 fs\n"
            @test repr(m) == "NonlinearMaterial(<test>)"
            @test λrange(m) == (1.0, 1.5)
            @test m(1.0) ≈ 2.0e-20
            @test m(1.25) ≈ 2.0e-20
            @test conditions(m) == Dict(:n2_method => "Z-scan", :pulse_duration => 1.0e-13, :temperature => 293)
        end
        n2table(type, data) = RefractiveIndex._n2_table([Dict{Symbol, Any}(:type => type, :data => data)])
        @test n2table("tabulated n2", "1.0 2.0e-20\n")[2] == (1.0, 1.0)
        @test_throws ArgumentError n2table("tabulated n", "1.0 1.5")
        @test_throws ArgumentError n2table("tabulated n2", "1.0 1.5 2.0")
        @test_throws ArgumentError n2table("tabulated n2", "1.0 x")
        @test_throws ArgumentError RefractiveIndex._n2_table(Dict{Symbol, Any}[])
    end

    @testset "Search" begin
        search = RefractiveIndex.search
        ids(matches) = [m.id for m in matches]
        books(matches) = [m.id[2] for m in matches]
        # Ranking: book id, then a whole word of the book name or of the about.yml names,
        # then part of the book id, then elsewhere; ties in catalog order
        SiO2 = search("SiO2")
        @test SiO2 isa Vector{RefractiveIndex.PageMatch}
        @test SiO2[1].id == ("main", "SiO2", "Malitson")
        n = count(m -> m.id[1:2] == ("main", "SiO2"), SiO2)
        @test n > 10 && all(m -> m.id[1:2] == ("main", "SiO2"), SiO2[1:n])
        @test ("glass", "fused_silica", "Malitson") in ids(SiO2)   # data in main/SiO2, whose about.yml names SiO2
        @test all(m -> !occursin('<', m.name * m.bookname * m.divider), SiO2)  # HTML removed
        @test ids(search("sio2")) == ids(SiO2)                   # case
        @test search("silica")[1].id[1:2] == ("main", "SiO2")    # "Silica" in the book name
        @test "fused_silica" in books(search("silica"))
        fused = search("fused silica")
        @test fused[1].id == ("glass", "fused_silica", "Malitson")  # the whole query is the book id
        @test ids(search("Fused_Silica")) == ids(fused)          # spaces and underscores
        @test "SiO2" in books(fused)
        # about.yml names: "Sapphire" is a name of Al2O3; "Argon" of Ar
        sapphire = search("sapphire")
        @test sapphire[1].id[1:2] == ("main", "Al2O3")
        @test issorted(books(sapphire); by = !=("Al2O3"))       # all of Al2O3 first
        @test ("3d", "crystals", "sapphire") in ids(sapphire)
        @test search("argon")[1].id[1:2] == ("main", "Ar")
        @test search("corundum")[1].id[1:2] == ("main", "Al2O3")  # only in about.yml
        @test search("Al2O3")[1].id[1:2] == ("main", "Al2O3")
        # All words must match
        @test ids(search("SiO2 Malitson")) == [("main", "SiO2", "Malitson"), ("glass", "fused_silica", "Malitson")]
        @test isempty(search("Unobtainium"))
        @test length(search()) == length(RefractiveIndex.default_database())
        # shelf and book filters
        @test all(m -> m.id[1] == "glass", search(shelf="glass"))
        @test Set(books(search(shelf="main", book=["SiO2", "SiO"]))) == Set(["SiO2", "SiO"])
        @test Set(m.id[1] for m in search("Malitson"; shelf=("main", "glass"))) == Set(["main", "glass"])
        @test ids(search(shelf="glass", book="fused silica")) == ids(search(shelf="glass", book="fused_silica"))
        @test !isempty(search(shelf=:popular_glass))
        @test_throws "Shelves: " search(shelf="mian2")
        @test_throws "Did you mean \"main\"" search(shelf="mian")
        @test_throws "Did you mean \"SiO2\"" search(book="sio2")
        @test_throws ArgumentError search(book=["SiO2", "Unobtainium"])
        # quantity: pages with n, k, or both
        has(quantity) = Set(m.id[3] for m in search(; book=["SiO2", "H2O"], shelf="main", quantity))
        @test "Malitson" in has(:n) && "Malitson" ∉ has(:k) && "Malitson" ∉ has(:nk)  # n only
        @test "Wang" ∉ has(:n) && "Wang" in has(:k) && "Wang" ∉ has(:nk)              # k only
        @test "Franta" in has(:n) && "Franta" in has(:k) && "Franta" in has(:nk)      # n and k
        Peck(; kw...) = ids(search("Peck"; book="Ar", kw...))
        @test Peck() == Peck(quantity=:n) == [("main", "Ar", "Peck-0C"), ("main", "Ar", "Peck-15C")]
        @test isempty(Peck(quantity=:k)) && isempty(Peck(quantity=:nk))
        @test_throws ArgumentError search("Ar"; quantity=:eps)
        # λ filter: single wavelength or full interval coverage (0.4679–2.0587 µm for Peck)
        @test Peck(λ=0.5) == Peck(λ=500u"nm") == Peck(λ=(500, "nm")) == Peck(λ=2u"eV") == Peck()
        @test Peck(λ=(0.5, 2)) == Peck(λ=(500u"nm", 2u"μm")) == Peck(λ=((500, 2000), "nm")) == Peck()
        @test Peck(λ=((2.5, 0.7), "eV")) == Peck()                # reciprocal units: any order
        @test Peck(λ=0.4679) == Peck(λ=2.0587) == Peck()          # ends included
        @test isempty(Peck(λ=0.45)) && isempty(Peck(λ=(0.45, 0.5))) && isempty(Peck(λ=3))
        @test isempty(Peck(λ=0.5, quantity=:k))
        @test Peck(λ=0.5, quantity=:n) == Peck()
        # λrange(m) without quantity: the overlap of n (0.4–0.7 µm) and k (0.33–0.7 µm) for F1
        @test ("specs", "HIKARI-optical", "F1") ∉ ids(search("F1"; book="HIKARI-optical", λ=0.35))
        @test ("specs", "HIKARI-optical", "F1") in ids(search("F1"; book="HIKARI-optical", λ=0.35, quantity=:k))
        @test_throws ArgumentError search("Ar"; λ=(1, 2, 3))
        @test_throws ArgumentError search("Ar"; λ=1u"kg")
        # Pages that fail to load are skipped, with a warning
        bad = @test_logs (:warn, r"Skipped 1 page that could not be loaded: main/AgGaSe2/Boyd-o") search(book="AgGaSe2", λ=1)
        @test !isempty(bad) && ("main", "AgGaSe2", "Boyd-o") ∉ ids(bad)
        # Loading and display
        m = sapphire[1]
        @test RefractiveMaterial(m).id == m.id
        @test RefractiveMaterial(m)(0.5) == RefractiveMaterial(m.id...)(0.5)
        @test repr(m) == "PageMatch(\"main\", \"Al2O3\", \"Malitson-o\")"
        @test repr(MIME"text/plain"(), search("Peck"; book="Ar")) == """
            2 matches:
            1  main/Ar/Peck-0C   Peck and Fisher 1964: n 0.47–2.06 µm; 0 °C [Gas] (Ar (Argon))
            2  main/Ar/Peck-15C  Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C [Gas] (Ar (Argon))"""
        @test repr(MIME"text/plain"(), search("Peck-15C"; book="Ar")) ==
              "1 match:\n1  main/Ar/Peck-15C  Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C [Gas] (Ar (Argon))"
        @test repr(MIME"text/plain"(), search("Unobtainium")) == "No matches"
        limited = sprint(show, MIME"text/plain"(), SiO2; context=(:limit => true, :displaysize => (10, 80)))
        @test countlines(IOBuffer(limited)) == 7 && endswith(limited, "\n⋮  ($(length(SiO2) - 5) more)")
        @test countlines(IOBuffer(repr(MIME"text/plain"(), SiO2))) == length(SiO2) + 1
        # Another database: about.yml names, HTML, a page that fails to load
        mktempdir() do dir
            write(joinpath(dir, "catalog-nk.yml"), """
                - DIVIDER: "Research data"
                - SHELF: main
                  name: "MAIN"
                  content:
                    - BOOK: Ux
                      name: "Ux<sub>2</sub> (test material)"
                      content:
                        - DIVIDER: "Bulk &amp; film"
                        - PAGE: Good
                          name: "Good 2020: n 0.4–2.06 µm"
                          data: main/Ux/nk/Good.yml
                        - PAGE: Broken
                          name: "Broken"
                          data: main/Ux/nk/Broken.yml
                """)
            mkpath(joinpath(dir, "data", "main", "Ux", "nk"))
            cp(joinpath(RefractiveIndex.default_database().root, "data", "main", "Ar", "nk", "Peck-15C.yml"),
               joinpath(dir, "data", "main", "Ux", "nk", "Good.yml"))
            write(joinpath(dir, "data", "main", "Ux", "nk", "Broken.yml"), "DATA:\n  - type: formula 2\n")
            write(joinpath(dir, "data", "main", "Ux", "about.yml"), """
                NAMES:
                  - Unobtainium
                  - Ux<sub>2</sub>
                ABOUT: |
                    Not a real material (argon data).
                """)
            db = RefractiveIndex.Database(dir)
            # The index is built once per database, from any thread
            indexes = Vector{Any}(undef, 8)
            Threads.@threads for i in eachindex(indexes)
                indexes[i] = RefractiveIndex._search_index(db)
            end
            @test all(x -> x === indexes[1], indexes)
            found = search("unobtainium"; database=db)
            @test ids(found) == [("main", "Ux", "Good"), ("main", "Ux", "Broken")]
            @test found[1].bookname == "Ux2 (test material)" && found[1].divider == "Bulk & film"
            @test found[1].database === db
            @test RefractiveMaterial(found[1])(0.5) == RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)
            @test ids(search("ux2 bulk"; database=db)) == ids(found)
            @test isempty(search("argon"; database=db))           # ABOUT text is not searched
            @test isempty(search("Unobtainium"))                  # the default database
            @test ids(@test_logs (:warn, r"main/Ux/Broken") search(λ=0.5; database=db)) == [("main", "Ux", "Good")]
        end
    end

    @testset "Custom materials" begin
        λ = [0.4047, 0.4861, 0.5876, 0.6563, 0.8521, 1.014]
        n = [1.53024, 1.52238, 1.51680, 1.51432, 1.50980, 1.50731]
        m = RefractiveMaterial(; n=(λ, n), name="sample")
        @test m.n isa RefractiveIndex.LinearTable && m.k === nothing
        @test m.id == ("", "", "") && m.name == "sample"
        @test λrange(m) == (0.4047, 1.014)
        @test m(0.5876) == 1.51680
        @test m(0.55) ≈ 1.52238 + (1.51680 - 1.52238) * (0.55 - 0.4861) / (0.5876 - 0.4861)
        @test m(550u"nm") == m(550, "nm") == m(0.55)
        @test_throws DomainError m(1.55)
        @test m(1.55; extrapolate=true) == 1.50731
        @test sprint(show, m) == "RefractiveMaterial(<sample>)"
        @test sprint(show, MIME"text/plain"(), m) == "sample\n  n: tabulated, 0.4047–1.014 µm\n  k: none"
        @test eltype([m, RefractiveMaterial("main", "Ar", "Peck-15C")]) === RefractiveMaterial
        @test RefractiveMaterial(; n=(λ, n)).name == "custom material"

        # Unsorted wavelengths, Unitful lengths and photon energies, repeated wavelengths
        @test RefractiveMaterial(; n=(reverse(λ), reverse(n))).n.x == λ
        @test RefractiveMaterial(; n=(λ .* 1000u"nm", n))(0.55) ≈ m(0.55)
        E = RefractiveIndex.HC_EV_UM ./ λ .* u"eV"
        @test RefractiveMaterial(; n=(E, n)).n.x ≈ λ
        @test RefractiveMaterial(; n=([0.5, 0.6, 0.6, 0.7], [1.5, 1.4, 1.6, 1.45]))(0.6) ≈ 1.5
        @test RefractiveMaterial(; n=([0.5], [1.5]))(0.5) == 1.5

        # n and k with different ranges; k only
        nk = RefractiveMaterial(; n=(λ, n), k=([0.3, 2.0], [1e-6, 1e-5]))
        @test λrange(nk, :k) == (0.3, 2.0) && λrange(nk) == λrange(nk, :n) == (0.4047, 1.014)
        @test extinction(nk, 0.3) == 1e-6
        @test permittivity(nk, 0.5876) == complex(1.51680, extinction(nk, 0.5876))^2
        konly = RefractiveMaterial(; k=([1.0, 2.0], [0.1, 0.2]))
        @test konly.n === nothing && extinction(konly, 1.5) ≈ 0.15
        @test_throws ArgumentError konly(1.5)

        # Formulas
        NBK7 = RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7")
        f = RefractiveMaterial(; n=(NBK7.n, λrange(NBK7, :n)))
        @test f(0.5876) == NBK7(0.5876)
        @test_throws DomainError f(3.0)
        @test RefractiveMaterial(; n=(NBK7.n, (300u"nm", 2.5u"μm"))).nrange == (0.3, 2.5)
        cauchy = RefractiveIndex.Formula(5, [1.5046, 0.00420, -2])
        @test RefractiveMaterial(; n=(cauchy, (0.4, 1.0)))(0.55) ≈ 1.5046 + 0.0042 / 0.55^2
        sellmeier = RefractiveIndex.Formula(2, [0, 1.2696, 0.0089245, 0.051358, 7.0525])
        @test sellmeier(0.55) ≈ sqrt(1 + 1.2696 * 0.55^2 / (0.55^2 - 0.0089245) + 0.051358 * 0.55^2 / (0.55^2 - 7.0525))
        @test_throws ArgumentError RefractiveIndex.Formula(2, [0, 1.0])     # even number of coefficients
        @test_throws ArgumentError RefractiveIndex.Formula(10, [1.0])

        # Coefficient types: integers promote to Float64, other floats stay generic
        @test RefractiveIndex.Formula(5, [1, 0, -2]) isa RefractiveIndex.Formula{Float64}
        big = RefractiveIndex.Formula(2, BigFloat[0, 1.2696, 0.0089245, 0.051358, 7.0525])
        @test big isa RefractiveIndex.Formula{BigFloat} && !big.fast
        @test big(0.55) isa BigFloat && big(0.55) ≈ sellmeier(0.55)
        @test RefractiveMaterial(; n=(big, (0.4, 1.0))).n isa RefractiveIndex.Formula{Float64}

        # Metadata and database-format thermal dispersion coefficients
        t = RefractiveMaterial(; n=(NBK7.n, λrange(NBK7, :n)), name="my N-BK7", reference="SCHOTT",
                               notes="melt 123", conditions=Dict("temperature" => 293),
                               properties=properties(NBK7))
        @test conditions(t) == Dict{Symbol, Any}(:temperature => 293)
        @test properties(t)[:nd] == properties(NBK7)[:nd]
        @test t.thermal == NBK7.thermal
        @test t(0.58756; T=333.15) == NBK7(0.58756; T=333.15)
        @test occursin("Reference: SCHOTT\nNotes: melt 123", sprint(showmetadata, t))
        @test conditions(RefractiveMaterial(; n=(λ, n), conditions=Dict(:direction => "o")))[:optical_component] == "o"

        # Invalid data
        @test_throws ArgumentError RefractiveMaterial()
        @test_throws ArgumentError RefractiveMaterial(; n=λ)
        @test_throws ArgumentError RefractiveMaterial(; n=(λ, n, n))
        @test_throws ArgumentError RefractiveMaterial(; n=(λ, n[1:end-1]))
        @test_throws ArgumentError RefractiveMaterial(; n=(Float64[], Float64[]))
        @test_throws ArgumentError RefractiveMaterial(; n=(-λ, n))
        @test_throws ArgumentError RefractiveMaterial(; n=(λ, fill(NaN, length(λ))))
        @test_throws ArgumentError RefractiveMaterial(; n=(cauchy, 0.5))
        @test_throws ArgumentError RefractiveMaterial(; n=(cauchy, (1.0, 0.5)))
        @test_throws ArgumentError RefractiveMaterial(; k=(cauchy, (0.4, 1.0)))
        @test_throws ArgumentError RefractiveMaterial(; n=(λ, n .* u"m"))     # values with units

        # Database-format YAML files
        db = RefractiveIndex.default_database()
        page = joinpath(db.root, "data", db.nk[("main", "SiO", "Hass")].path)
        dir = mktempdir()
        for name in ("Hass.yml", "Hass.YAML")
            cp(page, joinpath(dir, name))
            SiO = RefractiveMaterial(joinpath(dir, name))
            @test SiO.name == "Hass" && SiO.id == ("", "", "")
            @test SiO(0.6) == RefractiveMaterial("main", "SiO", "Hass")(0.6)
            @test extinction(SiO, 0.6) == 0.001
        end
        write(joinpath(dir, "fit.yml"), """
            REFERENCES: Our measurements
            CONDITIONS:
                temperature: 293
                optical_component: e
            DATA:
              - type: formula 5
                wavelength_range: 0.4 1.0
                coefficients: 1.5046 0.0042 -2
            """)
        fit = RefractiveMaterial(joinpath(dir, "fit.yml"))
        @test fit(0.55) == RefractiveMaterial(; n=(cauchy, (0.4, 1.0)))(0.55)
        @test conditions(fit)[:optical_component] == "e" && fit.reference == "Our measurements"
        @test_throws ArgumentError RefractiveMaterial(joinpath(dir, "missing.yml"))
    end

    @testset "Automatic differentiation" begin
        Formula = RefractiveIndex.Formula
        central(f, x, h=1e-6) = (f(x + h) - f(x - h)) / 2h

        # Gradient with respect to Sellmeier coefficients, against central differences
        p = [1.2696, 0.0089245, 0.051358, 7.0525]
        sellmeier(p) = Formula(2, [0; p])(0.55)
        g = ForwardDiff.gradient(sellmeier, p)
        for i in eachindex(p)
            @test g[i] ≈ central(x -> sellmeier(setindex!(copy(p), x, i)), p[i]) rtol=1e-6
        end
        @test Formula(2, [0; ForwardDiff.Dual.(p, 1.0)]) isa Formula{<:ForwardDiff.Dual}

        # Exponents are differentiated: d/de (C₂ λ^e) = C₂ λ^e log λ
        @test ForwardDiff.derivative(e -> Formula(5, [1.5, 0.004, e])(0.55), -2.0) ≈ 0.004 * 0.55^-2 * log(0.55)
        @test ForwardDiff.derivative(e -> Formula(3, [2.3, 0.01, e])(0.55), 2.0) ≈
              0.01 * 0.55^2 * log(0.55) / (2 * Formula(3, [2.3, 0.01, 2.0])(0.55))

        # dn/dλ through compiled and direct database formulas. The reference difference is taken
        # in BigFloat: dn/dλ of a gas (~1e-6 on n ≈ 1) is lost to cancellation in Float64.
        bigcentral(f, x) = (h = big"1e-20"; Float64((f(big(x) + h) - f(big(x) - h)) / 2h))
        for key in (("specs", "SCHOTT-optical", "N-BK7"), ("main", "Si", "Edwards"), ("main", "Ar", "Peck-15C"))
            m = RefractiveMaterial(key...)
            λ = sum(λrange(m, :n)) / 2
            @test ForwardDiff.derivative(m.n, λ) ≈ bigcentral(m.n, λ) rtol=1e-12
        end

        # Materials store Float64 formulas
        err = try RefractiveMaterial(; n=(Formula(2, [0; ForwardDiff.Dual.(p, 1.0)]), (0.4, 1.0))) catch e; e end
        @test err isa ArgumentError && occursin("Float64", err.msg)
    end

    @testset "Optical components" begin
        components = RefractiveIndex.optical_components
        ids(c) = map(m -> m.id[3], c)

        LiNbO3 = components("main", "LiNbO3", "Zelmon-e")
        @test LiNbO3 isa NamedTuple{(:o, :e), Tuple{RefractiveMaterial, RefractiveMaterial}}
        @test ids(LiNbO3) == (o = "Zelmon-o", e = "Zelmon-e")
        @test ids(components("main", "LiNbO3", "Zelmon-o")) == ids(LiNbO3)
        @test LiNbO3.o(1.064) == RefractiveMaterial("main", "LiNbO3", "Zelmon-o")(1.064)
        @test conditions(LiNbO3.o)[:optical_component] == conditions(LiNbO3.o)[:direction] == "o"

        # Biaxial: alpha/beta/gamma labels with Greek tokens in page IDs
        @test ids(components("main", "KTiOPO4", "Kato-β")) == (alpha = "Kato-α", beta = "Kato-β", gamma = "Kato-γ")
        # Infix component token; other temperatures in the book are excluded
        @test ids(components("main", "YVO4", "Shi-e-80C")) == (o = "Shi-o-80C", e = "Shi-e-80C")
        # Unlabeled pages fall back to -o/-e ID tokens
        @test !haskey(conditions(RefractiveMaterial("main", "SiO2", "Radhakrishnan-o")), :optical_component)
        @test ids(components("main", "SiO2", "Radhakrishnan-o")) == (o = "Radhakrishnan-o", e = "Radhakrishnan-e")

        # Each override must still disagree with upstream. Drop it once upstream is fixed.
        for (key, label) in RefractiveIndex.COMPONENT_LABEL_FIXES
            @test string(conditions(RefractiveMaterial(key...))[:optical_component]) != label
        end
        MgLiTaO3 = components("other", "Mg-LiTaO3", "Moutzouris-e")
        @test ids(MgLiTaO3) == (o = "Moutzouris-o", e = "Moutzouris-e")
        @test MgLiTaO3.o(0.45) < MgLiTaO3.e(0.45)

        # Match on data file names when catalog IDs disagree (Wu-30.4-o is stored as Wu-30.4C-o.yml)
        @test ids(components("other", "5PCH", "Wu-30.4-o")) == (o = "Wu-30.4-o", e = "Wu-30.4C-e")
        @test ids(components("other", "5PCH", "Wu-30.4C-e")) == (o = "Wu-30.4-o", e = "Wu-30.4C-e")
        @test ids(components("other", "5PCH", "Wu-25.0C-o")) == (o = "Wu-25.0C-o", e = "Wu-25.0C-e")

        # URL and PageMatch methods
        @test ids(components("https://refractiveindex.info/?shelf=main&book=LiNbO3&page=Zelmon-o")) == ids(LiNbO3)
        @test ids(components(first(RefractiveIndex.search("Zelmon"; book="LiNbO3")))) == ids(LiNbO3)

        # Isotropic page, single-component page, unknown page
        @test_throws ArgumentError components("main", "Ar", "Peck-15C")
        err = try components("main", "Al2O3", "Malitson") catch e; e end
        @test err isa ArgumentError && occursin("Malitson-e, Malitson-o", err.msg)
        @test_throws ArgumentError components("other", "MgO-LiNbO3", "Gayer-1-e")
        @test_throws KeyError with_logger(() -> components("main", "LiNbO3", "Zelmon-x"), NullLogger())
        # Skip siblings that fail to load, with a warning
        logs, err = Test.collect_test_logs(min_level=Logging.Warn) do
            try components("main", "AgGaSe2", "Boyd-e") catch e; e end
        end
        @test err isa ArgumentError && any(l -> occursin("Boyd-o", l.message), logs)

        # Group every labeled page of the bundled database. Expected failures are
        # single-component datasets and pages whose sibling fails to load.
        single = Set([
            ("3d", "crystals", "sapphire"), ("main", "Al2O3", "Malitson"), ("main", "BN", "Lee"),
            ("main", "GaN", "Kawashima"), ("main", "GaN", "Lin-wurtzite"), ("main", "MoS2", "Islam-1L"),
            ("main", "MoS2", "Islam-fewL"), ("other", "MgO-LiNbO3", "Gayer-1-e"),
            ("main", "AgGaSe2", "Boyd-e"),  # Boyd-o fails to load
        ])
        failed, ngroups = Set{NTuple{3, String}}(), Set()
        with_logger(NullLogger()) do
            for key in keys(RefractiveIndex.default_database())
                m = try RefractiveMaterial(key...) catch; continue end
                RefractiveIndex._component(m) === nothing && continue
                try
                    push!(ngroups, sort!([m.id for m in components(key...)]))
                catch e
                    e isa ArgumentError ? push!(failed, key) : rethrow()
                end
            end
        end
        @test failed == single
        @test length(ngroups) == 197
    end

    @testset "Unit parsing" begin
        MgLiTaO3 = RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o")
        @test MgLiTaO3(450e-9, "m") ≈ 2.2373000025056826
        @test MgLiTaO3(1.771653543e-5, "inch") ≈ 2.2373000025056826
        @test MgLiTaO3(450, "nm") ≈ 2.2373000025056826   # integer wavelength
        @test MgLiTaO3(450u"nm") ≈ 2.2373000025056826
        @test MgLiTaO3(4500, "Å") ≈ 2.2373000025056826
        # Unit strings from several threads at once (uncached units are parsed under a lock)
        units = ["mm", "inch", "ft", "nm", "μm", "cm"]
        vals = Vector{Float64}(undef, 600)
        Threads.@threads for i in eachindex(vals)
            u = units[mod1(i, length(units))]
            vals[i] = MgLiTaO3(ustrip(Float64, uparse(u), 0.45u"μm"), u)
        end
        @test all(v -> v ≈ 2.2373000025056826, vals)
    end
end

# Load every page and evaluate its n and k data mid-range. Errors if the page has no
# reference, logs a warning while loading (e.g. a duplicate YAML key), or gives a
# non-finite value.
function check_page(key, database)
    logs, m = Test.collect_test_logs(min_level=Logging.Warn) do
        RefractiveMaterial(key...; database)
    end
    isempty(logs) || error("logged while loading: ", first(logs).message)
    isempty(strip(m.reference)) && error("empty REFERENCES")
    for (has, f, q) in ((m.n !== nothing, dispersion, :n), (m.k !== nothing, extinction, :k))
        has || continue
        λ = midrange(λrange(m, q))
        v = f(m, λ)
        isfinite(v) || error("non-finite $q = $v at $λ µm")
    end
    # Temperature coefficients (glass catalogs): a plausible dn/dT 20 K above the reference
    if m.thermal !== nothing && m.n !== nothing
        λ = midrange(λrange(m, :n))
        dndT = (m(λ; T=m.thermal.T0 + 20) - m(λ)) / 20
        abs(dndT) < 1e-4 || error("dn/dT = $dndT /K at $λ µm")
    end
    # The compiled form of a formula agrees with direct evaluation across its range
    if m.n isa RefractiveIndex.Formula && m.n.fast
        for λ in range(λrange(m, :n)..., length=7)
            a = m.n(λ)
            s = RefractiveIndex._direct(m.n, λ)
            b = m.n.kind in (5, 6) ? s : m.n.kind == 8 ? sqrt((2s + 1) / (1 - s)) : sqrt(s)
            isapprox(a, b; rtol=1e-13) || error("compiled formula $a ≠ direct $b at $λ µm")
        end
    end
    return true
end

# Load an n2 page and evaluate it at both ends and mid-range: a finite, nonzero value of a
# plausible size in m²/W (gases ~1e-23, semiconductors up to ~1e-16)
function check_n2_page(key, database)
    logs, m = Test.collect_test_logs(min_level=Logging.Warn) do
        NonlinearMaterial(key...; database)
    end
    isempty(logs) || error("logged while loading: ", first(logs).message)
    isempty(strip(m.reference)) && error("empty REFERENCES")
    for λ in (λrange(m)..., midrange(λrange(m)))
        v = m(λ)
        isfinite(v) && 0 < abs(v) < 1e-14 || error("n2 = $v m²/W at $λ µm")
    end
    return true
end

# Errors in the data files of the pinned database release. Each is reported as Broken;
# when a database update fixes one, its test reports an Unexpected Pass: remove it here.
const UPSTREAM_DATA_ERRORS = Set([
    # formula 2 with 4 coefficients (the last one, 1600, is missing); fixed on upstream `develop`
    ("main", "AgGaSe2", "Boyd-o"),
])
const UPSTREAM_N2_DATA_ERRORS = Set([
    # n2 written "1.80-17" (for 1.80e-17); fixed on upstream `develop`
    ("main", "InP", "Ensley"),
])

# Set REFRACTIVEINDEX_DATABASE to the database/ folder of another copy of the database
# (e.g. a clone of the upstream `develop` branch) to check all of its pages instead.
const SWEEP_DATABASE = haskey(ENV, "REFRACTIVEINDEX_DATABASE") ?
    RefractiveIndex.Database(ENV["REFRACTIVEINDEX_DATABASE"]) : RefractiveIndex.default_database()

@testset "Database: $(SWEEP_DATABASE.version)" begin
    @test length(SWEEP_DATABASE) > 3000
    known = SWEEP_DATABASE === RefractiveIndex.default_database() ? UPSTREAM_DATA_ERRORS : Set()
    failures = String[]
    for key in sort!(collect(keys(SWEEP_DATABASE)))
        if key in known
            @test_broken check_page(key, SWEEP_DATABASE)
            continue
        end
        try
            check_page(key, SWEEP_DATABASE)
        catch e
            push!(failures, string(join(key, "/"), ": ", first(split(sprint(showerror, e), '
'))))
        end
    end
    # The pages of the n2 catalog
    known_n2 = SWEEP_DATABASE === RefractiveIndex.default_database() ? UPSTREAM_N2_DATA_ERRORS : Set()
    for key in sort!(collect(keys(SWEEP_DATABASE.n2)))
        if key in known_n2
            @test_broken check_n2_page(key, SWEEP_DATABASE)
            continue
        end
        try
            check_n2_page(key, SWEEP_DATABASE)
        catch e
            push!(failures, string("n2 page ", join(key, "/"), ": ", first(split(sprint(showerror, e), '\n'))))
        end
    end
    isempty(failures) || @error "Pages that failed to load or evaluate" failures
    @test isempty(failures)
end

@testset "Aqua" begin
    Aqua.test_all(RefractiveIndex; ambiguities=false)
end
