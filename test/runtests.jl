using RefractiveIndex
using Test
using Logging
using Aqua

function midrange(material)
    λmin, λmax = material.λrange
    return λmin + 0.5(λmax - λmin)
end

function testRM(material, n_ref)
    n = material(midrange(material))
    # Compare only fractional parts
    isapprox(n_ref % 1, n % 1, rtol=1e-3)
end

@testset "RefractiveIndex.jl" begin
    @testset "Measurement conditions" begin
        specs = specifications(RefractiveMaterial("main", "Ar", "Borzsonyi"))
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

    @testset "Multiple dispersion data entries" begin # (https://github.com/stillyslalom/RefractiveIndex.jl/issues/14)
        # Hikari-F1 (Polynomial, TabulatedK)
        HikariF1 = @test_nowarn RefractiveMaterial("specs", "HIKARI-optical", "F1") 
        @test length(HikariF1) == 2
        @test isapprox(extinction(HikariF1[2], 0.35), 4.5265e-7, rtol=1e-3)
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
            (("main", "Si", "Edwards"),         2.0, 3.45229,  1e-4),  # formula 7
            (("main", "AgBr", "Schröter"),      0.5, 2.30945,  1e-4),  # formula 8
            (("organic", "urea", "Rosker-e"),   0.5, 1.61670,  1e-4),  # formula 9
        ]
            @test RefractiveMaterial(key...)(λ) ≈ n_ref atol=atol
        end
        SiO_n, SiO_k = RefractiveMaterial("main", "SiO", "Hass")  # separate tabulated n and k
        @test SiO_n(0.6) ≈ 1.96553846 atol=1e-7
        @test extinction(SiO_k, 0.6) ≈ 0.001 atol=1e-7
    end

    @testset "Metadata" begin
        Ar = RefractiveMaterial("main", "Ar", "Peck-15C")
        @test occursin("Peck", Ar.reference)
        @test strip(Ar.comment) == "15 °C, 760 torr (101.325 kPa)"
        @test specifications(Ar) == Dict(:temperature => 288.15, :pressure => 101325)
        @test isempty(properties(Ar))

        BAF2 = RefractiveMaterial("specs", "CDGM-optical", "BAF2")
        @test length(BAF2) == 2
        @test properties(BAF2[1])[:nd] == 1.569703
        @test properties(BAF2[1]) === properties(BAF2[2])
        @test specifications(BAF2[1])[:temperature] == 293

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
            @test m.comment == "15 °C
"
            @test startswith(m.reference, "[*J. Opt. Soc. Am.*")
            @test specifications(m) == Dict(:temperature => 288.15)
            @test isempty(properties(m))
            @test m(0.5) ≈ RefractiveMaterial("main", "Ar", "Peck-15C")(0.5)
        end

        # Old 7-argument constructor still works
        m = RefractiveMaterial(Ar.name, Ar.reference, Ar.comment, Ar.dispersion, Ar.λrange, Ar.specs, Ar.data)
        @test isempty(properties(m)) && m(0.5) == Ar(0.5)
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
        @test_throws KeyError RefractiveMaterial("main", "Ar", "no-such-page")
    end

    @testset "Table and formula edge cases" begin
        # Single wavelength
        CR39 = RefractiveMaterial("other", "CR-39", "mono")
        @test CR39(0.58929) == 1.452
        # Repeated wavelength at the start of the table: rows are averaged
        T = RefractiveIndex.TabulatedN([0.3 1.0; 0.3 2.0; 0.4 3.0])
        @test T.n(0.3) == 1.5
        @test T.n(0.35) ≈ 2.25
        # Unsorted rows
        @test RefractiveIndex.TabulatedN([0.4 3.0; 0.3 1.0]).n(0.35) ≈ 2.0
        # Truncated coefficient lists are rejected at load time
        bad = Dict{Symbol, Any}(:type => "formula 2", :wavelength_range => "0.7 13.5",
                                :coefficients => "3.6453 2.2057 0.1879 1.8377")
        @test_throws ArgumentError RefractiveIndex.DispersionFormula(bad)
        bad[:coefficients] *= " 1600"
        @test RefractiveIndex.DispersionFormula(bad)[1] isa RefractiveIndex.Sellmeier2
    end

    @testset "Unit parsing" begin
        MgLiTaO3 = RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o")
        @test MgLiTaO3(450e-9, "m") ≈ 2.2373000025056826
        @test MgLiTaO3(1.771653543e-5, "inch") ≈ 2.2373000025056826
    end
end

# Load every page and evaluate it mid-range. Errors if the page has no reference,
# logs a warning while loading (e.g. a duplicate YAML key), or gives a non-finite value.
function check_page(key)
    logs, ms = Test.collect_test_logs(min_level=Logging.Warn) do
        RefractiveMaterial(key...)
    end
    isempty(logs) || error("logged while loading: ", first(logs).message)
    for m in (ms isa AbstractVector ? ms : [ms])
        isempty(strip(m.reference)) && error("empty REFERENCES")
        λ = midrange(m)
        v = m.dispersion isa RefractiveIndex.TabulatedK ? extinction(m, λ) : m(λ)
        isfinite(v) || error("non-finite value $v at $λ µm")
    end
    return true
end

# Errors in the data files of the pinned database release. Each is reported as Broken;
# when a database update fixes one, its test reports an Unexpected Pass: remove it here.
const UPSTREAM_DATA_ERRORS = Set([
    # formula 2 with 4 coefficients (the last one, 1600, is missing); fixed on upstream `develop`
    ("main", "AgGaSe2", "Boyd-o"),
])

@testset "Database" begin
    @test length(RefractiveIndex.RI_LIB) > 3000
    failures = String[]
    for key in sort!(collect(keys(RefractiveIndex.RI_LIB)))
        if key in UPSTREAM_DATA_ERRORS
            @test_broken check_page(key)
            continue
        end
        try
            check_page(key)
        catch e
            push!(failures, string(join(key, "/"), ": ", first(split(sprint(showerror, e), '\n'))))
        end
    end
    isempty(failures) || @error "Pages that failed to load or evaluate" failures
    @test isempty(failures)
end

@testset "Aqua" begin
    Aqua.test_all(RefractiveIndex; ambiguities=false)
end

