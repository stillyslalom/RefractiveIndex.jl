# Pages of the refractiveindex.info database that were renamed: old (shelf, book, page) =>
# current. `RefractiveMaterial` loads the current page, with a deprecation warning, when
# given an old id that is not in the database but whose current id is. Generate the
# entries with `deps/make_aliases.jl` when the included database moves to a new release,
# and merge them into this table (the script prints the whole table, old entries included).
#
# Empty: the included release (2026-05-24) is the first one this table is used with.
const PAGE_ALIASES = Dict{NTuple{3, String}, NTuple{3, String}}(
)
