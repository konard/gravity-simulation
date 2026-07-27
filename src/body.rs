use crate::{SimulationError, Vec2};

/// A point mass in the two-dimensional simulation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Body {
    /// Current position.
    pub position: Vec2,
    /// Current velocity.
    pub velocity: Vec2,
    /// Gravitational mass. Mass must be finite and non-negative.
    pub mass: f64,
}

impl Body {
    /// Creates a point mass.
    #[must_use]
    pub const fn new(position: Vec2, velocity: Vec2, mass: f64) -> Self {
        Self {
            position,
            velocity,
            mass,
        }
    }
}

pub fn validate_bodies(bodies: &[Body]) -> Result<(), SimulationError> {
    for (index, body) in bodies.iter().enumerate() {
        if !body.position.is_finite() {
            return Err(SimulationError::InvalidBody {
                index,
                reason: "position components must be finite",
            });
        }
        if !body.velocity.is_finite() {
            return Err(SimulationError::InvalidBody {
                index,
                reason: "velocity components must be finite",
            });
        }
        if !body.mass.is_finite() || body.mass < 0.0 {
            return Err(SimulationError::InvalidBody {
                index,
                reason: "mass must be finite and non-negative",
            });
        }
    }

    Ok(())
}
