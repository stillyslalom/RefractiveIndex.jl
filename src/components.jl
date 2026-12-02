## Optical components of anisotropic crystals
#
# Anisotropic crystal datasets store each polarization or principal axis as a separate
# catalog page, tagged via `optical_component` (formerly `direction`) in `CONDITIONS` and
# distinguished by a hyphenated token in the page ID (e.g. "Zelmon-o"/"Zelmon-e",
# "Kato-α"/"Kato-β"/"Kato-γ", "Shi-o-20C"/"Shi-e-20C").

const COMPONENT_FAMILIES = (("o", "e"), ("alpha", "beta", "gamma"), ("a", "b", "c"), ("x", "y", "z"))

const COMPONENT_TOKENS = Dict("alpha" => ("alpha", "α"), "beta" => ("beta", "β"), "gamma" => ("gamma", "γ"))
_component_tokens(label) = get(COMPONENT_TOKENS, label, (label,))

_component_family(label) = something(findfirst(f -> label in f, COMPONENT_FAMILIES), 0)
_component_order(label) = (f = _component_family(label); f == 0 ? (0, 0) : (f, findfirst(==(label), COMPONENT_FAMILIES[f])))

# Overrides for upstream pages with mislabeled `CONDITIONS` (verified in test/runtests.jl;
# remove entries once corrected upstream).
const COMPONENT_LABEL_FIXES = Dict(
    # Marked `e` in CONDITIONS/NOTES, whereas page ID, catalog title, and n(o) < n(e) values are ordinary
    ("other", "Mg-LiTaO3", "Moutzouris-o") => "o",
)

# Return `m`'s component label from `CONDITIONS`, falling back to an `-o`/`-e` ID token
function _component(m::RefractiveMaterial)
    fixed = get(COMPONENT_LABEL_FIXES, m.id, nothing)
    fixed === nothing || return fixed
    label = get(m.conditions, :optical_component, nothing)
    label === nothing || return string(label)
    parts = split(m.id[3], '-')
    i = findall(p -> p == "o" || p == "e", parts)
    length(i) == 1 && only(i) > 1 && return String(parts[only(i)])
    return nothing
end

# Replace the component token in `page` with "*" (e.g. "Shi-o-20C" -> "Shi-*-20C"),
# or return `nothing` if `label` does not appear as a non-leading `-`-delimited token.
function _component_stem(page::AbstractString, label)
    parts = split(page, '-')
    tokens = _component_tokens(label)
    i = findlast(p -> p in tokens, parts)
    (i === nothing || i == 1) && return nothing
    parts[i] = "*"
    return join(parts, '-')
end

function _matches_stem(page::AbstractString, stem::AbstractString)
    a, b = split(page, '-'), split(stem, '-')
    length(a) == length(b) || return false
    return all(i -> b[i] == "*" ? a[i] != b[i] : a[i] == b[i], eachindex(a))
end

# Return the page ID of `key` plus its data file name when the two differ. Matching on both
# recovers siblings whose catalog IDs are inconsistent but whose file names agree
# (e.g. 5PCH page "Wu-30.4-o" is stored as Wu-30.4C-o.yml, next to Wu-30.4C-e.yml).
function _component_names(database::Database, key)
    file = first(splitext(basename(database.nk[key].path)))
    return file == key[3] ? (key[3],) : (key[3], file)
end

# Collect the wildcard stems of `key` for component `label`, from its page ID and file name
_component_stems(database::Database, key, label) =
    Set(stem for name in _component_names(database, key)
             for stem in (_component_stem(name, label),) if stem !== nothing)

"""
    RefractiveIndex.optical_components(shelf, book, page; database=RefractiveIndex.default_database(), extrapolate=false)
    RefractiveIndex.optical_components(url; database, extrapolate)
    RefractiveIndex.optical_components(match::RefractiveIndex.PageMatch; extrapolate)

Load all polarization components or principal axes of an anisotropic crystal dataset as a
`NamedTuple` of [`RefractiveMaterial`](@ref)s, such as `(o = …, e = …)` for uniaxial
crystals or `(alpha = …, beta = …, gamma = …)` for biaxial crystals. Given any single
component page (e.g. `"Zelmon-o"` or `"Shi-o-20C"`), sibling components are matched from
pages in the same book whose IDs differ only in the component token (`"Zelmon-e"`,
`"Shi-e-20C"`). Data file names are matched the same way, which pairs pages whose catalog
IDs are inconsistent (5PCH `"Wu-30.4-o"`, stored as `Wu-30.4C-o.yml`, with `"Wu-30.4C-e"`).

Field names follow `conditions(m)[:optical_component]`: `o` and `e` for uniaxial crystals,
and `alpha`, `beta`, `gamma` (or crystal axes `a`, `b`, `c` / `x`, `y`, `z` in newer
upstream schemas) for biaxial crystals. Unlabeled pages fall back to `-o` or `-e` tokens in
the page ID.

!!! note
    Biaxial field names will change with the next database release. The bundled release
    labels principal indices (`alpha`, `beta`, `gamma`, ordered nα < nβ < nγ). Upstream
    `develop` labels crystal axes instead (`a`, `b`, `c` or `x`, `y`, `z`), mapped
    differently for each crystal, so no fixed renaming applies. Uniaxial `o`/`e` names are
    unaffected.

Each returned component is an independent `RefractiveMaterial` with its own wavelength
range. `extrapolate` sets the default of every component (see [`RefractiveMaterial`](@ref)). Throws an `ArgumentError` if the seed page has no component label or no matching
sibling components exist in the book.

# Examples
```julia-repl
julia> LiNbO3 = RefractiveIndex.optical_components("main", "LiNbO3", "Zelmon-e")
(o = RefractiveMaterial("main", "LiNbO3", "Zelmon-o"), e = RefractiveMaterial("main", "LiNbO3", "Zelmon-e"))

julia> LiNbO3.o(1.064), LiNbO3.e(1.064)
(2.232105615040773, 2.1555364752263153)

julia> KTP = RefractiveIndex.optical_components("main", "KTiOPO4", "Kato-α");

julia> keys(KTP)
(:alpha, :beta, :gamma)
```
"""
function optical_components(shelf, book, page; database::Database=default_database(),
                            extrapolate::Bool=false)
    seed = RefractiveMaterial(shelf, book, page; database, extrapolate)
    s, b, p = seed.id
    label = _component(seed)
    label === nothing && throw(ArgumentError(
        "$(join(seed.id, '/')) is not labeled as an optical component (missing " *
        "optical_component in CONDITIONS and no -o or -e token in page ID)." *
        _component_hint(database, seed.id)))
    stems = _component_stems(database, seed.id, label)
    isempty(stems) && throw(ArgumentError(
        "Cannot match sibling components for $(join(seed.id, '/')) (component $label): " *
        "neither the page ID nor the data file name contains a separable component token." *
        _component_hint(database, seed.id)))
    family = _component_family(label)
    found = Dict{String, RefractiveMaterial}(label => seed)
    candidates = [key for key in keys(database) if key[1] == s && key[2] == b && key[3] != p &&
                  any(name -> any(stem -> _matches_stem(name, stem), stems), _component_names(database, key))]
    for key in sort!(candidates)
        m = try
            RefractiveMaterial(key...; database, extrapolate)
        catch e
            e isa InterruptException && rethrow()
            @warn "Skipping $(join(key, '/')), which failed to load" exception = e
            continue
        end
        l = _component(m)
        (l === nothing || _component_family(l) != family ||
         isdisjoint(_component_stems(database, key, l), stems)) && continue
        haskey(found, l) && throw(ArgumentError(
            "Multiple pages match component $l: $(join(found[l].id, '/')) and $(join(key, '/'))"))
        found[l] = m
    end
    length(found) > 1 || throw(ArgumentError(
        "No sibling optical components found for $(join(seed.id, '/')) (component $label) in $b " *
        "(expected pages matching $(join(sort!([replace(st, "*" => "<component>") for st in stems]), " or ")))."))
    labels = sort!(collect(keys(found)); by=l -> (_component_order(l), l))
    return NamedTuple{Tuple(Symbol.(labels))}(Tuple(found[l] for l in labels))
end

optical_components(url::String; database::Database=default_database(), extrapolate::Bool=false) =
    optical_components(_url_id(url)...; database, extrapolate)
optical_components(match::PageMatch; extrapolate::Bool=false) =
    optical_components(match.id...; database=match.database, extrapolate)

# Suggest suffixed component pages (e.g. "Malitson-o", "Malitson-e") when given a bare stem ("Malitson")
function _component_hint(database, id)
    s, b, p = id
    pages = sort!([key[3] for key in keys(database) if key[1] == s && key[2] == b &&
                   any(l -> any(t -> key[3] == "$p-$t", _component_tokens(l)), Iterators.flatten(COMPONENT_FAMILIES))])
    isempty(pages) && return ""
    return " Pages with component labels: " * join(pages, ", ") * "."
end
