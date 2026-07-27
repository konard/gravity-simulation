use crate::body::validate_bodies;
use crate::{Body, SimulationError, Vec2};

pub fn validate_force_parameters(
    gravitational_constant: f64,
    softening: f64,
) -> Result<(), SimulationError> {
    if !gravitational_constant.is_finite() || gravitational_constant <= 0.0 {
        return Err(SimulationError::InvalidConfig(
            "gravitational_constant must be finite and positive",
        ));
    }
    if !softening.is_finite() || softening < 0.0 {
        return Err(SimulationError::InvalidConfig(
            "softening must be finite and non-negative",
        ));
    }
    Ok(())
}

pub fn pair_acceleration(
    target: Vec2,
    source: &Body,
    gravitational_constant: f64,
    softening_squared: f64,
) -> Vec2 {
    let displacement = source.position - target;
    let denominator = displacement.length_squared() + softening_squared;

    if denominator == 0.0 {
        Vec2::ZERO
    } else {
        displacement * (gravitational_constant * source.mass / denominator)
    }
}

/// Computes all accelerations by evaluating every ordered body pair.
///
/// This is an `O(n²)` reference implementation of the softened 2D
/// logarithmic-potential force. It is useful for small systems and for measuring
/// FMM error. Coincident bodies exert zero force on each other when `softening`
/// is zero.
///
/// # Errors
///
/// Returns [`SimulationError`] when a body or force parameter is invalid.
pub fn direct_accelerations(
    bodies: &[Body],
    gravitational_constant: f64,
    softening: f64,
) -> Result<Vec<Vec2>, SimulationError> {
    validate_bodies(bodies)?;
    validate_force_parameters(gravitational_constant, softening)?;

    let mut accelerations = vec![Vec2::ZERO; bodies.len()];
    let softening_squared = softening * softening;

    for (target_index, target) in bodies.iter().enumerate() {
        for (source_index, source) in bodies.iter().enumerate() {
            if target_index != source_index {
                accelerations[target_index] += pair_acceleration(
                    target.position,
                    source,
                    gravitational_constant,
                    softening_squared,
                );
            }
        }
    }

    Ok(accelerations)
}
