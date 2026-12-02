## Precompilation
@setup_workload begin
    midrange((λmin, λmax)) = λmin + 0.5(λmax - λmin)

    function exercise(material)
        show(stdout, MIME"text/plain"(), material)
        show(stdout, material)
        material.n === nothing || material(midrange(λrange(material, :n)))
        material.k === nothing || extinction(material, midrange(λrange(material, :k)))
        material.n === nothing || permittivity(material, midrange(λrange(material)))
        material.thermal === nothing || material(midrange(λrange(material, :n)); T=material.thermal.T0 + 10)
        material.thermal isa IdealGas && material(midrange(λrange(material, :n)); p=2e5)
    end

    function exercise_n2(material)
        show(stdout, MIME"text/plain"(), material)
        show(stdout, material)
        material(midrange(λrange(material)))
    end

    @compile_workload begin
        _load_default_index!()
        _set_default_database!()
        redirect_stdout(devnull) do
            exercise(RefractiveMaterial("main", "Ar", "Grace-liquid-90K"))
            exercise(RefractiveMaterial("main", "CdTe", "Marple"))
            exercise(RefractiveMaterial("other", "Mg-LiTaO3", "Moutzouris-o"))
            exercise(RefractiveMaterial("main", "ZnTe", "Li"))
            exercise(RefractiveMaterial("main", "SF6", "Vukovic"))
            exercise(RefractiveMaterial("main", "He", "Mansfield"))
            exercise(RefractiveMaterial("main", "Si", "Edwards"))
            exercise(RefractiveMaterial("main", "AgBr", "Schröter"))
            exercise(RefractiveMaterial("organic", "urea","Rosker-e"))
            exercise(RefractiveMaterial("main", "ZnO", "Stelling"))
            exercise(RefractiveMaterial("main", "SiO", "Hass"))                 # tabulated n + tabulated k
            exercise(RefractiveMaterial("specs", "HIKARI-optical", "F1"))       # formula + tabulated k
            exercise(RefractiveMaterial("specs", "SCHOTT-optical", "N-BK7"))    # thermal dispersion
            exercise(RefractiveMaterial("https://refractiveindex.info/?shelf=main&book=MgAl2O4&page=Tropf"))
            exercise_n2(NonlinearMaterial("main", "SiO2", "Milam"))             # n2 catalog
            exercise(RefractiveMaterial(; n=([0.5, 0.6], [1.5, 1.49]), k=([0.5, 0.6], [0.0, 1e-6])))
            optical_components("main", "LiNbO3", "Zelmon-o")
            show(stdout, MIME"text/plain"(), search("Peck"; book="Ar", λ=0.5))
        end
        empty!(SEARCH_INDEXES)  # rebuilt lazily at runtime from the active artifact path
    end
end
