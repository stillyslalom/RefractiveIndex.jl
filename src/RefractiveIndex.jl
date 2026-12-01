module RefractiveIndex

using PrecompileTools
using DelimitedFiles: readdlm
using Serialization
using Scratch
using Pkg.Artifacts
using YAML
using Unitful: @u_str, uparse, ustrip, AbstractQuantity

import Base: getindex, show

export RefractiveMaterial, dispersion, extinction, permittivity, λrange
export showmetadata, specifications, properties

const RI_INFO_ROOT = Ref{String}()
const RI_LIB = Dict{Tuple{String, String, String}, NamedTuple{(:name, :path), Tuple{String, String}}}()

const DB_ARTIFACT_DIR = artifact"refractiveindex.info"
const DB_ARTIFACT_HASH = string(artifact_hash("refractiveindex.info", joinpath(@__DIR__, "..", "Artifacts.toml")))
# The upstream tarball unpacks to a single top-level folder, e.g. `refractiveindex.info-database-2026-05-24`
# for a release tag or `refractiveindex.info-database-<sha>` for a commit.
const DB_VERSION = only(filter(d -> isdir(joinpath(DB_ARTIFACT_DIR, d)), readdir(DB_ARTIFACT_DIR)))
# Bump when the contents of the index cache change, so stale caches are not reused.
const DB_INDEX_FORMAT = 2
const DB_INDEX_CACHE_PATH = joinpath(@get_scratch!("index-v$(DB_INDEX_FORMAT)-$(DB_ARTIFACT_HASH)"), "RI_index_cache.jls")

RI_INFO_ROOT[] = joinpath(DB_ARTIFACT_DIR, DB_VERSION, "database")

include("init.jl")
include("dispersionformulas.jl")
include("url.jl")
include("material.jl")

_init_cache()
copy!(RI_LIB, Serialization.deserialize(DB_INDEX_CACHE_PATH))

include("precompile.jl")

end
