# Contributing to vcf-parity

## Workflow

`main` is protected: every change goes through a pull request, up to date with `main`, and the `ci` and `lint` checks must pass.

1. Branch from an up-to-date `main` (or fork the repo).
2. Make the change, with tests. Test VCFs in `tests/data/` are small and written by hand.
3. Add a line to `CHANGELOG.md` under `Unreleased` (add that section if missing), starting with a link to your PR, in PR number order.
4. Open a pull request against `main`.

## Development

You need Rust and [prek](https://prek.j178.dev) for the Git hooks (`cargo fmt`, `cargo clippy`, prettier).

```bash
prek install
cargo test
```

## Releasing

1. In a pull request, set the version in `Cargo.toml` and `Cargo.lock`, and turn `Unreleased` in `CHANGELOG.md` into `## [x.y.z](https://github.com/maxulysse/vcf-parity/releases/tag/x.y.z) - Codename`, followed by one line explaining the codename.
2. Once it is merged, run `cargo publish` from `main`.
3. Tag that commit with the bare version (`x.y.z`, no `v`) and publish its GitHub release, titled `x.y.z - Codename`.

Codenames are Libra Gold Saints from Saint Seiya, in order of appearance.
