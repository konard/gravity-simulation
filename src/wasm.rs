use wasm_bindgen::prelude::*;

use crate::{Body, FmmConfig, Simulation, SimulationConfig, SimulationError, Vec2};

/// Browser-facing wrapper around [`Simulation`].
#[wasm_bindgen]
pub struct WasmSimulation {
    inner: Simulation,
}

#[wasm_bindgen]
impl WasmSimulation {
    /// Creates a browser simulation from flat `[x, y, ...]` arrays.
    ///
    /// `velocities` may be empty to initialize every velocity to zero.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        positions: &[f64],
        velocities: &[f64],
        masses: &[f64],
        time_step: f64,
        gravitational_constant: f64,
        softening: f64,
        theta: f64,
        expansion_order: usize,
        leaf_capacity: usize,
    ) -> Result<WasmSimulation, JsValue> {
        console_error_panic_hook::set_once();
        let bodies = decode_bodies(positions, velocities, masses).map_err(js_error)?;
        let config = SimulationConfig {
            fmm: FmmConfig {
                expansion_order,
                leaf_capacity,
                theta,
                softening,
                gravitational_constant,
                ..FmmConfig::default()
            },
            time_step,
        };
        let inner = Simulation::new(bodies, config).map_err(js_error)?;

        Ok(Self { inner })
    }

    /// Advances the simulation and returns the number of direct interactions.
    pub fn step(&mut self, steps: usize) -> Result<usize, JsValue> {
        self.inner
            .step_many(steps)
            .map(|stats| stats.direct_interactions)
            .map_err(js_error)
    }

    /// Returns the current positions as `[x, y, ...]`.
    #[must_use]
    pub fn positions(&self) -> Vec<f64> {
        self.inner
            .bodies()
            .iter()
            .flat_map(|body| [body.position.x, body.position.y])
            .collect()
    }

    /// Returns the current velocities as `[x, y, ...]`.
    #[must_use]
    pub fn velocities(&self) -> Vec<f64> {
        self.inner
            .bodies()
            .iter()
            .flat_map(|body| [body.velocity.x, body.velocity.y])
            .collect()
    }

    /// Returns the number of bodies.
    #[must_use]
    pub fn body_count(&self) -> usize {
        self.inner.bodies().len()
    }

    /// Returns M2L translations from the latest force evaluation.
    #[must_use]
    pub fn multipole_interactions(&self) -> usize {
        self.inner.last_stats().multipole_interactions
    }

    /// Returns direct ordered particle interactions from the latest evaluation.
    #[must_use]
    pub fn direct_interactions(&self) -> usize {
        self.inner.last_stats().direct_interactions
    }

    /// Returns the number of cells in the latest adaptive quadtree.
    #[must_use]
    pub fn node_count(&self) -> usize {
        self.inner.last_stats().node_count
    }

    /// Returns the maximum populated quadtree depth.
    #[must_use]
    pub fn tree_depth(&self) -> usize {
        self.inner.last_stats().tree_depth
    }
}

fn decode_bodies(
    positions: &[f64],
    velocities: &[f64],
    masses: &[f64],
) -> Result<Vec<Body>, SimulationError> {
    if positions.len() != masses.len() * 2 {
        return Err(SimulationError::InvalidConfig(
            "positions must contain exactly two values per mass",
        ));
    }
    if !velocities.is_empty() && velocities.len() != positions.len() {
        return Err(SimulationError::InvalidConfig(
            "velocities must be empty or match positions",
        ));
    }

    Ok(masses
        .iter()
        .enumerate()
        .map(|(index, &mass)| {
            let offset = index * 2;
            let velocity = if velocities.is_empty() {
                Vec2::ZERO
            } else {
                Vec2::new(velocities[offset], velocities[offset + 1])
            };
            Body::new(
                Vec2::new(positions[offset], positions[offset + 1]),
                velocity,
                mass,
            )
        })
        .collect())
}

fn js_error(error: SimulationError) -> JsValue {
    JsValue::from_str(&error.to_string())
}
