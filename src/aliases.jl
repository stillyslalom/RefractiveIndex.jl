# Upstream page renames: old (shelf, book, page) => current (shelf, book, page).
# When an old ID is absent from the active database and its replacement is present,
# `RefractiveMaterial` loads the renamed page and emits a deprecation warning.
# Regenerate with `deps/make_aliases.jl` when updating the bundled database.
#
# Empty for the 2026-05-24 baseline release.
const PAGE_ALIASES = Dict{NTuple{3, String}, NTuple{3, String}}(
)
