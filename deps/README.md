# Database update procedure

The `Update database` workflow (`.github/workflows/UpdateDatabase.yml`) checks every week
for a new release of the [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database/releases)
and opens a pull request that runs steps 1–3 below and the tests, with the results in the
pull request description. To do it by hand:

1. Instantiate this environment and point `Artifacts.toml` at the new release tag:
   ```
   julia --project=deps -e 'using Pkg; Pkg.instantiate()'
   julia --project=deps deps/add_artifact.jl v2026-05-24
   ```
   `RefractiveIndex.DB_VERSION` is derived from the artifact, so `src/` needs no change.
2. Run the tests: `julia --project -e 'using Pkg; Pkg.test()'`.
   - The `Database` testset loads every page. Pages listed in `UPSTREAM_DATA_ERRORS`
     (test/runtests.jl) that the new release fixes report an "Unexpected Pass": remove them.
   - Unit tests that use page ids renamed upstream fail with a `KeyError`: update the ids.
3. Pages renamed or removed upstream: add aliases from the old ids to the new ones so that
   existing code keeps working. With the `database/` folders of the old and the new
   release, run
   ```
   julia --project deps/make_aliases.jl OLD/database NEW/database src/aliases.jl
   ```
   It matches each removed page to the page of the new release with the same data and
   references, rewrites the table in `src/aliases.jl` (keeping its entries), and lists the
   removed pages it could not match; check those by hand. The `Page ids` testset checks
   that every old id in the table is gone from the included database and every new one is
   in it.
4. Bump the version in `Project.toml` and add a NEWS.md entry naming the database release.
