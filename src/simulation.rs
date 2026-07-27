use crate::{fmm_accelerations, Body, FmmConfig, FmmStats, SimulationError};

/// Integrator and force-solver settings for [`Simulation`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SimulationConfig {
    /// Fast multipole solver settings.
    pub fmm: FmmConfig,
    /// Duration advanced by one [`Simulation::step`] call.
    pub time_step: f64,
}

impl Default for SimulationConfig {
    fn default() -> Self {
        Self {
            fmm: FmmConfig::default(),
            time_step: 0.002,
        }
    }
}

/// A collection of bodies advanced with a kick-drift-kick symplectic integrator.
#[derive(Clone, Debug)]
pub struct Simulation {
    bodies: Vec<Body>,
    config: SimulationConfig,
    last_stats: FmmStats,
}

impl Simulation {
    /// Creates a simulation and validates its initial state.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError`] for invalid bodies, solver settings, or a
    /// non-positive time step.
    pub fn new(bodies: Vec<Body>, config: SimulationConfig) -> Result<Self, SimulationError> {
        validate_time_step(config.time_step)?;
        let initial = fmm_accelerations(&bodies, &config.fmm)?;

        Ok(Self {
            bodies,
            config,
            last_stats: initial.stats,
        })
    }

    /// Returns all bodies in stable input order.
    #[must_use]
    pub fn bodies(&self) -> &[Body] {
        &self.bodies
    }

    /// Returns the active configuration.
    #[must_use]
    pub const fn config(&self) -> &SimulationConfig {
        &self.config
    }

    /// Returns counters from the latest force evaluation.
    #[must_use]
    pub const fn last_stats(&self) -> FmmStats {
        self.last_stats
    }

    /// Advances the system by one time step.
    ///
    /// A full step performs two FMM force evaluations around a drift. This
    /// velocity-Verlet form is symplectic and substantially more stable for
    /// orbital systems than forward Euler integration.
    ///
    /// # Errors
    ///
    /// Returns [`SimulationError`] if the current body state is invalid.
    pub fn step(&mut self) -> Result<FmmStats, SimulationError> {
        let first = fmm_accelerations(&self.bodies, &self.config.fmm)?;
        let half_step = self.config.time_step * 0.5;

        for (body, acceleration) in self.bodies.iter_mut().zip(first.accelerations) {
            body.velocity += acceleration * half_step;
            body.position += body.velocity * self.config.time_step;
        }

        let second = fmm_accelerations(&self.bodies, &self.config.fmm)?;
        for (body, acceleration) in self.bodies.iter_mut().zip(second.accelerations) {
            body.velocity += acceleration * half_step;
        }
        self.last_stats = second.stats;

        Ok(self.last_stats)
    }

    /// Advances the system by `steps` time steps.
    ///
    /// # Errors
    ///
    /// Returns the first [`SimulationError`] raised by [`Simulation::step`].
    pub fn step_many(&mut self, steps: usize) -> Result<FmmStats, SimulationError> {
        for _ in 0..steps {
            self.step()?;
        }
        Ok(self.last_stats)
    }
}

fn validate_time_step(time_step: f64) -> Result<(), SimulationError> {
    if !time_step.is_finite() || time_step <= 0.0 {
        return Err(SimulationError::InvalidConfig(
            "time_step must be finite and positive",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Vec2;

    #[test]
    fn symmetric_pair_keeps_center_of_mass_fixed() {
        let bodies = vec![
            Body::new(Vec2::new(-1.0, 0.0), Vec2::new(0.0, 0.3), 1.0),
            Body::new(Vec2::new(1.0, 0.0), Vec2::new(0.0, -0.3), 1.0),
        ];
        let config = SimulationConfig {
            fmm: FmmConfig {
                leaf_capacity: 4,
                softening: 0.01,
                ..FmmConfig::default()
            },
            time_step: 0.005,
        };
        let mut simulation = Simulation::new(bodies, config).unwrap();

        simulation.step_many(100).unwrap();
        let center = (simulation.bodies()[0].position + simulation.bodies()[1].position) * 0.5;

        assert!(center.length() < 1.0e-12);
    }

    #[test]
    fn rejects_zero_time_step() {
        let config = SimulationConfig {
            time_step: 0.0,
            ..SimulationConfig::default()
        };

        assert!(matches!(
            Simulation::new(Vec::new(), config),
            Err(SimulationError::InvalidConfig(_))
        ));
    }
}
