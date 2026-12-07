# Agent instructions for HGCM.jl

## Project and workspace

HGCM.jl finds electron flash centers in individual Julia matrices and in
sequences of matrices. Keep the package focused on centroiding and
preprocessing helpers such as scalar background estimation.

Keep experiment inputs read-only. Store local datasets, analysis scripts,
and generated outputs under the ignored `results/` directory or outside this
checkout. Use a new output path for each run.

## Git workflow

Branch from `main` using `feature/<name>` or `fix/<name>`. The owner has
authorized agents to commit, push the branch, and open a PR. Do not merge the
PR or fast-forward local `main`; after opening a PR, wait for the owner to
review and merge. All changes reach `main` through PRs. Run CI only when
requested. Preserve unrelated edits and dataset settings.

## Development

Read the [README](README.md) for the Julia API. The centroiding code is in
`src/HGCM.jl` and `src/labeling.jl`. Run the tests from the checkout root
with a Julia version supported by `Project.toml`.

```shell
julia --project=. -e "using Pkg; Pkg.test()"
```

Use the synthetic tests in `test/runtests.jl` for routine verification.

## Frame conventions

- Keep the Julia image index order `image[x, y]` and zero-based output positions.
- Preserve detection order and reuse the workspace across frames. Each call
  replaces the output vector, including when a frame has no detections.
