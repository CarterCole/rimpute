# Releasing

`rimpute` is published to [crates.io](https://crates.io/crates/rimpute) by
`.github/workflows/release.yml` when a `v*` tag is pushed. CI (`ci.yml`) runs the tests
and a `cargo publish --dry-run` on every push to `main` and every pull request.

## Cutting a release

1. Bump `version` in `Cargo.toml` (e.g. `0.1.1`), run `cargo test` so `Cargo.lock` follows,
   and commit.
2. Tag and push: `git tag v0.1.1 && git push origin main v0.1.1`.

The workflow checks the tag equals the crate version, runs the tests, publishes, and creates a
GitHub release with generated notes. crates.io versions cannot be deleted, only yanked.

## One-time setup (crates.io owner)

Preferred: **Trusted Publishing** (no stored token).

1. Sign in at crates.io with the account that owns `rimpute`.
2. https://crates.io/crates/rimpute/settings → *Trusted Publishing* → *Add*:
   - Publisher: GitHub
   - Repository owner: `CarterCole`
   - Repository name: `rimpute`
   - Workflow filename: `release.yml`
   - Environment: `release`
3. Optional: in GitHub → Settings → Environments → `release` (created on the first run),
   add required reviewers or restrict it to `v*` tags.

Fallback, if Trusted Publishing isn't set up: create a crates.io API token at
https://crates.io/settings/tokens with scope **publish-update** and crate restriction
`rimpute`, and store it as the repository Actions secret `CARGO_REGISTRY_TOKEN`
(GitHub → Settings → Secrets and variables → Actions). Delete the secret once Trusted
Publishing works.
