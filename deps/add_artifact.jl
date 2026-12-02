# Update Artifacts.toml to point at a refractiveindex.info-database release tag:
#
#   julia --project=deps -e 'using Pkg; Pkg.instantiate()'
#   julia --project=deps deps/add_artifact.jl v2026-05-24
#
# `RefractiveIndex.DB_VERSION` is read directly from the extracted artifact directory,
# so no changes in `src/` are required. See `deps/README.md` for the full update checklist.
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
