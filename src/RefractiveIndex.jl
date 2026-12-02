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
include("components.jl")

# Public API left unexported to avoid name collisions
@static if VERSION >= v"1.11.0-DEV.469"
    eval(Meta.parse("public search, PageMatch, optical_components, Formula"))
end

# Legacy alias for the bundled n,k catalog index (same keys as `default_database()`)
const RI_LIB = DEFAULT_INDEX

include("precompile.jl")

_load_default_index!()  # fallback when precompile workloads are disabled
_set_default_database!()
__init__() = _set_default_database!()  # resolve artifact path at runtime for relocatability

end
