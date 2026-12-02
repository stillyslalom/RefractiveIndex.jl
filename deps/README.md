# Database update procedure

The `Update database` GitHub Actions workflow (`.github/workflows/UpdateDatabase.yml`) checks weekly
for new [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database/releases)
releases and opens a pull request after updating `Artifacts.toml`, regenerating page aliases, and
running the test suite.

To update manually:

1. Instantiate the `deps` environment and point `Artifacts.toml` at the new release tag:
   ```sh
   julia --project=deps -e 'using Pkg; Pkg.instantiate()'
   julia --project=deps deps/add_artifact.jl v2026-05-24
   ```
   `RefractiveIndex.DB_VERSION` is derived automatically from the artifact directory, so no
   changes in `src/` are needed.
2. Run the test suite: `julia --project -e 'using Pkg; Pkg.test()'`.
   - Remove any entries in `UPSTREAM_DATA_ERRORS` or `UPSTREAM_N2_DATA_ERRORS`
     (`test/runtests.jl`) that now report an `Unexpected Pass`.
   - Update any unit test page IDs that were renamed upstream.
3. Update `src/aliases.jl` for pages renamed upstream so existing user code continues to
   resolve with a deprecation warning. Given local checkouts of the old and new `database/`
   directories, run:
   ```sh
   julia --project deps/make_aliases.jl OLD/database NEW/database src/aliases.jl
   ```
   This matches removed pages against the new release by comparing `DATA` and `REFERENCES`,
   updates `src/aliases.jl` (preserving transitive aliases), and prints any unmatched
   removals to `stderr` for manual review. The `Page IDs` testset verifies that all old IDs
   in `PAGE_ALIASES` are absent from the bundled database and all target IDs are present.
4. Bump `version` in `Project.toml` and add an entry to `NEWS.md` noting the database release.
