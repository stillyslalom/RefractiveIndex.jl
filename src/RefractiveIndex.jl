module RefractiveIndex

using PrecompileTools
using DelimitedFiles: readdlm
using Artifacts: @artifact_str, artifact_hash, artifact_path
using YAML
using Unitful: Unitful, @u_str, uparse, ustrip, unit, dimension, NoDims, AbstractQuantity

import Base: show

export RefractiveMaterial, NonlinearMaterial, dispersion, extinction, permittivity, λrange
export showmetadata, conditions, properties, specifications

include("database.jl")
include("aliases.jl")
include("dispersionformulas.jl")
include("url.jl")
include("thermal.jl")
include("material.jl")
include("units.jl")
include("nonlinear.jl")
include("search.jl")

# `search` is public but not exported, as the name is too generic: `RefractiveIndex.search`
@static if VERSION >= v"1.11.0-DEV.469"
    eval(Meta.parse("public search, PageMatch"))
end

# Pages of the included database by (shelf, book, page), for code that lists them.
# Same as `keys(default_database())`.
const RI_LIB = DEFAULT_INDEX

include("precompile.jl")            # loads the catalog and runs a workload

_load_default_index!()               # if the precompile workload did not run
_set_default_database!()
__init__() = _set_default_database!()  # at run time, with the artifact's current location

end
