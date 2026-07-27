# Gravity Simulation

[![CI/CD Pipeline](https://github.com/konard/gravity-simulation/actions/workflows/release.yml/badge.svg)](https://github.com/konard/gravity-simulation/actions/workflows/release.yml)
[![Crates.io](https://img.shields.io/crates/v/gravity-simulation.svg)](https://crates.io/crates/gravity-simulation)
[![Docs.rs](https://img.shields.io/docsrs/gravity-simulation)](https://docs.rs/gravity-simulation)
[![License: Unlicense](https://img.shields.io/badge/license-Unlicense-blue.svg)](LICENSE)

An adaptive two-dimensional fast multipole method (FMM) implemented once in
Rust and used from native applications and WebAssembly.

[Launch the interactive simulation](https://konard.github.io/gravity-simulation/)
· [Read the Rust API documentation](https://docs.rs/gravity-simulation)

## What it provides

- A reusable Rust library for bodies, exact reference forces, FMM forces, and
  time integration.
- A genuine complex-expansion FMM with P2M, M2M, M2L, L2L, and P2P passes.
- An adaptive quadtree and dual-tree interaction traversal for non-uniform
  particle distributions.
- Tunable expansion order, well-separation ratio, leaf capacity, softening, and
  maximum tree depth.
- A velocity-Verlet (kick-drift-kick) symplectic integrator.
- A `wasm-bindgen` interface and interactive browser visualization.
- Live statistics for tree depth, cell count, M2L translations, and exact
  near-field interactions.

The implementation follows the logarithmic-potential formulation illustrated
in Keyframe Codes' video
[The Fastest Gravity Algorithm You've Never Heard Of](https://www.youtube.com/watch?v=FhMftauQZqU)
and its
[animation source](https://github.com/keyframe41/Videos/tree/main/Fast-Multipole-Method).

## Install

```bash
cargo add gravity-simulation
```

The crate supports Rust 1.70 and newer. Its default feature set is native-only.
Enable `web` when compiling the WebAssembly wrapper:

```bash
wasm-pack build --target web --release -- --features web
```

## Rust example

```rust
use gravity_simulation::{
    Body, FmmConfig, Simulation, SimulationConfig, Vec2,
};

fn main() -> Result<(), gravity_simulation::SimulationError> {
    let bodies = vec![
        Body::new(Vec2::new(-1.0, 0.0), Vec2::new(0.0, 0.35), 1.0),
        Body::new(Vec2::new(1.0, 0.0), Vec2::new(0.0, -0.35), 1.0),
    ];
    let config = SimulationConfig {
        fmm: FmmConfig {
            expansion_order: 8,
            theta: 0.5,
            softening: 0.01,
            ..FmmConfig::default()
        },
        time_step: 0.002,
    };
    let mut simulation = Simulation::new(bodies, config)?;

    let stats = simulation.step_many(100)?;
    println!(
        "{} cells, {} M2L translations, {} direct interactions",
        stats.node_count,
        stats.multipole_interactions,
        stats.direct_interactions,
    );
    Ok(())
}
```

Run the repository's complete example with:

```bash
cargo run --example basic_usage
```

For accuracy checks or small systems, `direct_accelerations` evaluates the
softened kernel in `O(N²)`. `fmm_accelerations` uses that kernel for exact
near-field work and the unsoftened logarithmic expansion in the far field; it
returns accelerations in the same body order together with solver statistics.

## Algorithm

For source masses at complex positions `zᵢ`, this project models the
two-dimensional logarithmic potential

```text
Φ(z) = Σ mᵢ log|z - zᵢ|
```

Its attractive acceleration is the negative gradient of that potential. The
direct near-field kernel is softened by `ε`:

```text
aᵢⱼ = G mⱼ (rⱼ - rᵢ) / (|rⱼ - rᵢ|² + ε²)
```

The far field represents each source cell around center `c` with moments

```text
Mₖ = Σ mᵢ (zᵢ - c)ᵏ
```

and translates those moments into polynomial local expansions for
well-separated target cells. The adaptive solve runs these passes:

1. **P2M** — form multipole moments in populated leaves.
2. **M2M** — shift and combine child moments toward the root.
3. **M2L** — translate accepted source multipoles to target local expansions.
4. **L2L** — shift accumulated local expansions down to leaves.
5. **P2P** — evaluate exact softened interactions between neighboring leaves.

The dual-tree traversal accepts an M2L interaction when

```text
(target radius + source radius) / center distance ≤ θ
```

where a smaller `theta` is stricter. Work approaches `O(N)` for well-behaved
distributions at a fixed expansion order, while exact error depends on
distribution, `theta`, and `expansion_order`.

## Configuration

`FmmConfig::default()` is intended as a balanced starting point:

| Field | Default | Effect |
| --- | ---: | --- |
| `expansion_order` | `8` | More coefficients improve far-field accuracy |
| `leaf_capacity` | `12` | Smaller leaves trade tree work for fewer P2P pairs |
| `theta` | `0.5` | Smaller values require greater cell separation |
| `softening` | `0.01` | Regularizes close and coincident bodies |
| `gravitational_constant` | `1.0` | Scales all acceleration |
| `max_depth` | `24` | Bounds subdivision for coincident distributions |

The library rejects non-finite bodies, negative mass, and invalid
configuration values with `SimulationError`.

## WebAssembly API

With the `web` feature and `wasm32-unknown-unknown` target,
`WasmSimulation` accepts flat JavaScript typed arrays:

```js
import init, { WasmSimulation } from "./pkg/gravity_simulation.js";

await init();
const simulation = new WasmSimulation(
  new Float64Array([-1, 0, 1, 0]), // positions
  new Float64Array([0, 0.3, 0, -0.3]), // velocities
  new Float64Array([1, 1]), // masses
  0.002, // time step
  1.0, // G
  0.01, // softening
  0.5, // theta
  8, // expansion order
  12, // leaf capacity
);

simulation.step(1);
const positions = simulation.positions();
```

The wrapper also exposes `body_count`, `node_count`, `tree_depth`,
`multipole_interactions`, and `direct_interactions`.

## Develop and test

Install Rust, `rustfmt`, Clippy, `rust-script`, and the WebAssembly target:

```bash
rustup component add rustfmt clippy
rustup target add wasm32-unknown-unknown
cargo install rust-script --locked
cargo install wasm-pack --locked
```

Run the same core checks used by CI:

```bash
cargo fmt --all -- --check
cargo clippy --all-targets --all-features
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo test --all-features --verbose
cargo test --doc --verbose
rust-script scripts/check-file-size.rs
rust-script scripts/check-crate-size.rs
```

Build and serve the interactive site locally:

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

Then open <http://localhost:8000>.

## Publishing

The CI/CD workflow publishes:

- the native library to crates.io after a changelog-driven release;
- versioned API documentation to docs.rs through crates.io;
- the interactive WebAssembly application plus a copy of Rust API docs to
  GitHub Pages after a successful build on `main`.

Before the first Pages deployment, set **Settings → Pages → Source** to
**GitHub Actions**. GitHub does not expose that one-time setting to workflows.
The application is deployed at the Pages root and repository-built API docs are
available under `/api/`.

User-facing changes require a file in `changelog.d/`; version numbers are
managed by the release workflow and should not be edited in pull requests.

## License

[Unlicense](LICENSE) — free and unencumbered software released into the public
domain.
