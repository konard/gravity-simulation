//! Fast multipole gravity for native Rust and WebAssembly.
//!
//! The solver implements the two-dimensional logarithmic potential described
//! in the [Fast Multipole Method reference video][video]. It builds an adaptive
//! quadtree and performs P2M, M2M, M2L, L2L, and P2P passes. Increasing
//! [`FmmConfig::expansion_order`] improves far-field accuracy, while decreasing
//! [`FmmConfig::theta`] applies a stricter well-separation criterion.
//!
//! [video]: https://www.youtube.com/watch?v=FhMftauQZqU
//!
//! # Example
//!
//! ```
//! use gravity_simulation::{Body, FmmConfig, Simulation, SimulationConfig, Vec2};
//!
//! let bodies = vec![
//!     Body::new(Vec2::new(-1.0, 0.0), Vec2::new(0.0, 0.25), 1.0),
//!     Body::new(Vec2::new(1.0, 0.0), Vec2::new(0.0, -0.25), 1.0),
//! ];
//! let config = SimulationConfig {
//!     fmm: FmmConfig {
//!         softening: 0.02,
//!         ..FmmConfig::default()
//!     },
//!     ..SimulationConfig::default()
//! };
//! let mut simulation = Simulation::new(bodies, config)?;
//! simulation.step()?;
//! assert_eq!(simulation.bodies().len(), 2);
//! # Ok::<(), gravity_simulation::SimulationError>(())
//! ```

mod body;
mod direct;
mod error;
mod fmm;
mod simulation;
mod vector;

#[cfg(all(feature = "web", target_arch = "wasm32"))]
mod wasm;

pub use body::Body;
pub use direct::direct_accelerations;
pub use error::SimulationError;
pub use fmm::{fmm_accelerations, FmmConfig, FmmOutput, FmmStats};
pub use simulation::{Simulation, SimulationConfig};
pub use vector::Vec2;
