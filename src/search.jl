## Catalog search

"""
    RefractiveIndex.PageMatch

Catalog search result returned by [`RefractiveIndex.search`](@ref). Pass directly to
`RefractiveMaterial(match)` or `RefractiveIndex.optical_components(match)` to load the
corresponding entry.

Fields: `id` (`(shelf, book, page)`), `name` (catalog page title), `bookname`, `divider`
(section heading within the book, or `""`), and `database`.
"""
struct PageMatch
    id::NTuple{3, String}
    name::String
    bookname::String
    divider::String
    database::Database
end

RefractiveMaterial(match::PageMatch; extrapolate::Bool=false) =
    RefractiveMaterial(match.id...; database=match.database, extrapolate)

# Indexed catalog entry with HTML stripped for display and lowercased/space-normalized
# strings (`text`, `book`, `names`) precomputed for query matching.
struct SearchEntry
    id::NTuple{3, String}
    name::String
    bookname::String
    divider::String
    text::String     # newline-joined book/page IDs, titles, divider, and about.yml aliases
    book::String     # normalized book ID
    names::String    # newline-joined book title and about.yml aliases
end

struct SearchIndex
    entries::Vector{SearchEntry}  # catalog order
    # Cached (n, k, nk_overlap, any_overlap) wavelength intervals per loaded page, or
    # exception type name if loading failed
    ranges::Dict{NTuple{3, String}, Union{String, NTuple{4, NTuple{2, Float64}}}}
end

const SEARCH_INDEXES = Dict{String, SearchIndex}()
const SEARCH_LOCK = ReentrantLock()

const HTML_ENTITIES = ("&amp;" => "&", "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"", "&#39;" => "'", "&nbsp;" => " ")

# Strip HTML markup (e.g. "SiO<sub>2</sub>" -> "SiO2") and decode common entities
_plaintext(s) = replace(replace(string(s), r"<[^>]*>" => ""), HTML_ENTITIES...)

_searchable(s::AbstractString) = lowercase(replace(s, '_' => ' '))

# Collect `NAMES` aliases from `about.yml` in `dir` and its parent directories under `data/`
function _about_names!(cache::Dict{String, Vector{String}}, data::String, dir::AbstractString)
    (isempty(dir) || dir == ".") && return String[]
    get(cache, dir, nothing) !== nothing && return cache[dir]
    names = String[]
    file = joinpath(data, dir, "about.yml")
    if isfile(file)
        about = try
            YAML.load_file(file; dicttype=Dict{String, Any})
        catch e
            @debug "Cannot read $file" exception = e
            nothing
        end
        list = about isa AbstractDict ? get(about, "NAMES", nothing) : nothing
        list isa AbstractVector && append!(names, (_plaintext(x) for x in list if x !== nothing))
    end
    append!(names, _about_names!(cache, data, dirname(dir)))
    return cache[dir] = unique!(names)
end

function SearchIndex(db::Database)
    catalog = YAML.load_file(joinpath(db.root, "catalog-nk.yml"); dicttype=Dict{String, Any})
    data = joinpath(db.root, "data")
    about = Dict{String, Vector{String}}()
    entries = SearchEntry[]
    seen = Set{NTuple{3, String}}()
    for shelf in catalog
        haskey(shelf, "DIVIDER") && continue
        for book in shelf["content"]
            haskey(book, "DIVIDER") && continue
            bookname = _plaintext(something(get(book, "name", nothing), ""))
            divider = ""
            for page in book["content"]
                if haskey(page, "DIVIDER")
                    divider = _plaintext(page["DIVIDER"])
                    continue
                end
                id = (string(shelf["SHELF"]), string(book["BOOK"]), string(page["PAGE"]))
                (id in seen || !haskey(db.nk, id)) && continue
                push!(seen, id)
                name = _plaintext(something(get(page, "name", nothing), ""))
                names = _about_names!(about, data, dirname(db.nk[id].path))
                text = _searchable(join((id[2], id[3], bookname, name, divider, names...), '\n'))
                push!(entries, SearchEntry(id, name, bookname, divider, text, _searchable(id[2]),
                                           _searchable(join((bookname, names...), '\n'))))
            end
        end
    end
    return SearchIndex(entries, Dict{NTuple{3, String}, Union{String, NTuple{4, NTuple{2, Float64}}}}())
end

_search_index(db::Database) = @lock SEARCH_LOCK get!(() -> SearchIndex(db), SEARCH_INDEXES, db.root)

function _wholeword(word::AbstractString, text::AbstractString)
    isword(c) = isletter(c) || isnumeric(c)
    for r in findall(word, text; overlap=true)
        before = prevind(text, first(r))
        after = nextind(text, last(r))
        (before < 1 || !isword(text[before])) && (after > ncodeunits(text) || !isword(text[after])) &&
            return true
    end
    return false
end

# Relevance tier: 0 = exact book ID, 1 = whole-word title/alias match, 2 = book ID substring, 3 = other
_tier(e::SearchEntry, w::AbstractString) =
    w == e.book ? 0 : _wholeword(w, e.names) ? 1 : occursin(w, e.book) ? 2 : 3

function _tier(e::SearchEntry, words::Vector{<:AbstractString}, phrase::AbstractString)
    best = 3
    for w in words
        occursin(w, e.text) || return nothing
        best = min(best, _tier(e, w))
    end
    length(words) > 1 && (best = min(best, _tier(e, phrase)))
    return best
end

_search_ids(::Nothing, _, _) = nothing
_search_ids(id::Union{AbstractString, Symbol}, what, ids) = _search_ids((id,), what, ids)
function _search_ids(given, what, ids)
    found = Set{String}()
    for id in given
        id = string(id)
        same = filter(v -> _underscored(v) == _underscored(id), ids)
        if isempty(same)
            close = sort!([(d, v) for v in ids for d in (_closeness(id, v),) if d !== nothing])
            hint = isempty(close) ? (what == "shelf" ? " Shelves: $(join(map(repr, ids), ", "))." : "") :
                " Did you mean $(join((repr(v) for (_, v) in first(close, 3)), " or "))?"
            throw(ArgumentError("No $what $(repr(id)) in the catalog.$hint"))
        end
        union!(found, same)
    end
    return found
end

_micron(x::Real) = Float64(x)
_micron(x::AbstractQuantity) = _wavelength(x)
_search_λ(::Nothing) = nothing
_search_λ(λ::Union{Real, AbstractQuantity}) = (w = _micron(λ); (w, w))
_search_λ((x, u)::Tuple{Real, AbstractString}) = (w = _wavelength(x, u); (w, w))
_search_λ(((a, b), u)::Tuple{Tuple{Real, Real}, AbstractString}) = minmax(_wavelength(a, u), _wavelength(b, u))
_search_λ((a, b)::Tuple{Union{Real, AbstractQuantity}, Union{Real, AbstractQuantity}}) = minmax(_micron(a), _micron(b))
_search_λ(λ) = throw(ArgumentError(
    "λ must be a wavelength (µm or Unitful), a (value, unit) tuple such as " *
    "(1550, \"nm\"), or an interval (min, max) / ((min, max), unit); got $(repr(λ))"))

function _page_ranges(db::Database, id)
    m = try
        RefractiveMaterial(id...; database=db)
    catch e
        e isa InterruptException && rethrow()
        return string(nameof(typeof(e)))
    end
    nk(m) = try
        λrange(m)
    catch e
        e isa ArgumentError || rethrow()
        NO_RANGE  # disjoint n and k ranges
    end
    n = m.n === nothing ? NO_RANGE : m.nrange
    k = m.k === nothing ? NO_RANGE : m.krange
    return (n, k, m.n === nothing || m.k === nothing ? NO_RANGE : nk(m), nk(m))
end

# Populate and return cached wavelength ranges for `ids` (single-threaded: YAML.jl loading
# contends under `@threads`, benchmarking at 3.2 s on 1 thread vs. 6.7 s on 8 threads).
function _ranges(db::Database, index::SearchIndex, ids)
    todo = @lock SEARCH_LOCK filter(id -> !haskey(index.ranges, id), ids)
    loaded = [_page_ranges(db, id) for id in todo]
    @lock SEARCH_LOCK begin
        for (id, r) in zip(todo, loaded)
            index.ranges[id] = r
        end
        [index.ranges[id] for id in ids]
    end
end

"""
    RefractiveIndex.search(query=nothing; shelf=nothing, book=nothing, quantity=nothing, λ=nothing,
                           database=RefractiveIndex.default_database())

Search the `n,k` catalog by text, shelf, book, available optical constants, and wavelength
coverage. Returns a `Vector{RefractiveIndex.PageMatch}` ordered by relevance; pass any
element to `RefractiveMaterial(match)` to load it.

- `query`: whitespace-separated search terms (e.g. `"SiO2"`, `"sapphire"`, or
  `"SiO2 Malitson"`). Every term must match (case-insensitively, treating spaces and
  underscores as equivalent) across the book/page IDs, titles, section divider, or material
  aliases in `about.yml` (such as `"Sapphire"` and `"Corundum"` for `Al2O3`). If `nothing`,
  all entries match.
- `shelf`, `book`: restrict results to a shelf or book ID (or collection of IDs), e.g.
  `shelf="glass"`. Unknown IDs throw an `ArgumentError` suggesting close matches.
- `quantity`: require refractive index data (`:n`), extinction data (`:k`), or overlapping
  `n` and `k` data (`:nk`).
- `λ`: require coverage of a single wavelength or an entire wavelength interval. Accepts a
  number in µm, a Unitful spectral quantity, a `(value, "unit")` tuple such as
  `(1550, "nm")`, or a 2-tuple interval such as `(0.4, 0.7)`, `(400u"nm", 700u"nm")`, or
  `((400, 700), "nm")`. Checked against `λrange(m, quantity)` when `quantity` is set, or
  `λrange(m)` otherwise.

Matches are ranked by exact book ID match, whole-word match in the book title or `about.yml`
aliases, substring match in the book ID, and finally page/divider matches, preserving
catalog order within each tier.

Text indexes are built lazily on first search per database. Filtering by `quantity` or `λ`
loads candidate pages once (~3 s for the full catalog) and caches their wavelength ranges;
malformed upstream pages are skipped with a warning.

Only `catalog-nk.yml` is searched (not the `n₂` catalog used by [`NonlinearMaterial`](@ref)).
In the REPL, output is truncated to the terminal height; call
`show(stdout, MIME"text/plain"(), matches)` to print every match.

# Examples
```julia-repl
julia> RefractiveIndex.search("fused silica")
11 matches:
 1  glass/fused_silica/Malitson              Malitson 1965: n 0.21–3.71 µm (Fused silica (fused quartz))
 2  main/SiO2/Malitson                       Malitson 1965: n 0.21–6.7 µm [Fused silica] (SiO2 (Silicon dioxide, Silica, Quartz))
 3  main/SiO2/Nyakuchena                     Nyakuchena et al. 2023: n 1.10–1.65 µm [Fused silica] (SiO2 (Silicon dioxide, Silica, Quartz))
 4  main/SiO2/Arosa                          Arosa and de la Fuente 2020: n 0.26–1.7 µm [Fused silica] (SiO2 (Silicon dioxide, Silica, Quartz))
 5  main/SiO2/Franta                         Franta et al. 2016: n,k 0.0248–125 µm [Fused silica] (SiO2 (Silicon dioxide, Silica, Quartz))
 6  main/SiO2/Popova                         Popova et al. 1972: n,k 7–50 µm [Fused silica] (SiO2 (Silicon dioxide, Silica, Quartz))
 7  specs/CRYSTRAN-optical/fused_silica-uv   SiO2 - Fused silica (UV grade) (CRYSTRAN - Optical materials)
 8  specs/CRYSTRAN-optical/fused_silica-vis  SiO2 - Fused silica (visible grade) (CRYSTRAN - Optical materials)
 9  specs/CRYSTRAN-optical/fused_silica-ir   SiO2 - Fused silica (infrared grade) (CRYSTRAN - Optical materials)
10  specs/Cargille/Cargille-06350            Fused silica matching liquid 06350 (CARGILLE)
11  specs/Cargille/Cargille-50350            Fused silica matching liquid 50350 (CARGILLE)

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

julia> Al2O3(10), extinction(Al2O3, 10)
(0.89, 0.094)

julia> RefractiveIndex.search("argon"; λ=(1550, "nm"))
2 matches:
1  main/Ar/Peck-0C   Peck and Fisher 1964: n 0.47–2.06 µm; 0 °C [Gas] (Ar (Argon))
2  main/Ar/Peck-15C  Peck and Fisher 1964: n 0.47–2.06 µm; 15 °C [Gas] (Ar (Argon))
```
"""
function search(query::Union{Nothing, AbstractString}=nothing; shelf=nothing, book=nothing,
                quantity::Union{Nothing, Symbol}=nothing, λ=nothing, database::Database=default_database())
    quantity in (nothing, :n, :k, :nk) ||
        throw(ArgumentError("quantity must be :n, :k, or :nk, got $(repr(quantity))"))
    interval = _search_λ(λ)
    index = _search_index(database)
    shelves = _search_ids(shelf, "shelf", unique(e.id[1] for e in index.entries))
    books = _search_ids(book, "book", unique(e.id[2] for e in index.entries))
    words = split(_searchable(_plaintext(something(query, ""))))
    phrase = join(words, ' ')
    ranked = Tuple{Int, Int}[]
    for (i, e) in enumerate(index.entries)
        shelves === nothing || e.id[1] in shelves || continue
        books === nothing || e.id[2] in books || continue
        tier = _tier(e, words, phrase)
        tier === nothing || push!(ranked, (tier, i))
    end
    found = [index.entries[i] for (_, i) in sort!(ranked)]
    if quantity !== nothing || interval !== nothing
        q = quantity === :n ? 1 : quantity === :k ? 2 : quantity === :nk ? 3 : 4
        lo, hi = something(interval, (NaN, NaN))
        ranges = _ranges(database, index, [e.id for e in found])
        failed = [string(join(e.id, '/'), " (", r, ")") for (e, r) in zip(found, ranges) if r isa String]
        isempty(failed) || @warn "Skipped $(length(failed)) page$(length(failed) == 1 ? "" : "s") that could not be loaded: " *
            "$(join(failed, ", ")). Call RefractiveMaterial(shelf, book, page) to inspect the error."
        keep = map(ranges) do r
            r isa String && return false
            range = r[q]
            isnan(range[1]) && return false
            interval === nothing || (_inrange(lo, range) && _inrange(hi, range))
        end
        found = found[keep]
    end
    return [PageMatch(e.id, e.name, e.bookname, e.divider, database) for e in found]
end

## Display

function show(io::IO, m::PageMatch)
    print(io, "PageMatch(", join(map(repr, m.id), ", "), ")")
end

_matchline(m::PageMatch) = string(m.name, isempty(m.divider) ? "" : " [$(m.divider)]",
                                  isempty(m.bookname) ? "" : " ($(m.bookname))")

function show(io::IO, ::MIME"text/plain", m::PageMatch)
    print(io, join(m.id, '/'), "  ", _matchline(m))
end

function show(io::IO, ::MIME"text/plain", matches::AbstractVector{PageMatch})
    n = length(matches)
    if n == 0
        print(io, "No matches")
        return
    end
    print(io, n, n == 1 ? " match:" : " matches:")
    shown = get(io, :limit, false) ? min(n, max(displaysize(io)[1] - 5, 1)) : n
    shown == n - 1 && (shown = n)  # avoid replacing a single final row with "... (1 more)"
    indices = collect(eachindex(matches))[1:shown]
    paths = [join(matches[i].id, '/') for i in indices]
    iw, pw = maximum(i -> ndigits(i), indices), maximum(textwidth, paths)
    for (i, path) in zip(indices, paths)
        print(io, "\n", lpad(i, iw), "  ", rpad(path, pw), "  ", _matchline(matches[i]))
    end
    shown < n && print(io, "\n", lpad("⋮", iw), "  (", n - shown, " more)")
end
