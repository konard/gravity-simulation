# Contributing to Gravity Simulation

Contributions to the Rust solver, WebAssembly interface, visualization, tests,
and documentation are welcome.

## Development setup

1. Install stable Rust with `rustup`.
2. Install the required components and tools:

   ```bash
   rustup component add rustfmt clippy
   rustup target add wasm32-unknown-unknown
   cargo install rust-script --locked
   cargo install wasm-pack --locked
   ```

3. Build and test the native library:

   ```bash
   cargo build
   cargo test
   cargo run --example basic_usage
   ```

4. Build the browser package when changing `src/wasm.rs` or `web/`:

   ```bash
   mkdir -p target/site
   cp web/index.html web/styles.css web/app.js target/site/
   wasm-pack build \
     --target web \
     --release \
     --out-dir target/site/pkg \
     -- \
     --features web
   python3 -m http.server --directory target/site 8000
   ```

## Workflow

Create a focused branch, add a reproducing test before a bug fix, and keep
changes scoped. FMM changes should normally compare against
`direct_accelerations` on a deterministic body distribution. For performance
work, report both elapsed time and solver counters so accuracy is not exchanged
silently for speed.

Run all local quality checks before opening a pull request:

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --all-features
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo test --all-features --verbose
cargo test --doc --verbose
rust-script scripts/check-cargo-lock.rs
rust-script scripts/check-file-size.rs
rust-script scripts/check-crate-size.rs
```

CI runs tests on Linux, macOS, and Windows and builds the WebAssembly site on
Linux. Keep each test deterministic and fast; add an explicit deadline around
new network, IO, or asynchronous tests that could hang.

## Code style

- Follow standard Rust idioms and `rustfmt`.
- Document all public APIs and any non-obvious mathematical convention.
- Keep functions focused, use meaningful names, and keep source files below
  1,000 lines.
- Avoid `unsafe`; the crate forbids unsafe Rust.
- Preserve stable body ordering in public acceleration results.
- Treat the 2D logarithmic kernel, softening rule, and complex coefficient signs
  as public behavior. Add direct-solver comparisons when changing them.
- Keep generated `web/pkg/` artifacts out of git.

## Tests

Use the smallest level that proves the behavior:

- module unit tests for multipole and local translation identities;
- integration tests for the public simulation API;
- deterministic FMM-versus-direct error tests for numerical changes;
- a locally rendered browser check for UI or WebAssembly changes.

UI changes should include a current screenshot in the pull request. If a
browser regression is fixed, include before and after evidence and add an
automated browser or visual regression check when practical.

## Changelog and releases

Every user-facing change needs a uniquely named Markdown fragment in
`changelog.d/`:

```markdown
---
bump: minor
---

### Added

- Describe the new behavior.
```

Use `major` for breaking API changes, `minor` for backward-compatible features,
and `patch` for fixes. Do not modify the version in `Cargo.toml`; the release
workflow chooses the highest requested bump, updates the changelog and version,
publishes the crate, and deploys the site after merge.

## Pull requests

A pull request should explain:

1. the problem or use case;
2. the implemented behavior and important numerical tradeoffs;
3. the automated tests and local commands run;
4. before/after screenshots for visual changes.

Ensure the branch includes the current `main`, CI passes, and no unrelated files
or generated WebAssembly artifacts are committed.

## License

By contributing, you agree that your contribution is released under the
[Unlicense](LICENSE).
