# Point Artifacts.toml at a release of the refractiveindex.info database.
#
#   julia --project=deps -e 'using Pkg; Pkg.instantiate()'
#   julia --project=deps deps/add_artifact.jl v2026-05-24
#
# The argument is an upstream release tag (https://github.com/polyanskiy/refractiveindex.info-database/releases).
# RefractiveIndex.DB_VERSION is derived from the artifact's folder name, so nothing in src/
# needs to change. See deps/README.md for the rest of the update procedure.
using ArtifactUtils, Artifacts

tag = only(ARGS)
occursin(r"^v\d{4}-\d{2}-\d{2}$", tag) || error("Expected an upstream release tag like v2026-05-24, got $(repr(tag))")

add_artifact!(
    joinpath(@__DIR__, "..", "Artifacts.toml"),
    "refractiveindex.info",
    "https://github.com/polyanskiy/refractiveindex.info-database/archive/$tag.tar.gz",
    force=true,
    clear=false,
)
println("Artifacts.toml now points at refractiveindex.info-database $tag")
