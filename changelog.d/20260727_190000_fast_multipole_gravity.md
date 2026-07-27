---
bump: minor
---

### Added

- Implement an adaptive two-dimensional fast multipole gravity solver with exact
  reference forces, complex P2M/M2M/M2L/L2L expansions, near-field interactions,
  and a symplectic simulation API for native Rust.
- Expose the same simulation engine through WebAssembly and add an interactive
  GitHub Pages visualization with live solver telemetry.
