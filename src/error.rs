/// An invalid configuration or body prevented a gravity calculation.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum SimulationError {
    /// A body contains a non-finite component or a negative mass.
    #[error("invalid body at index {index}: {reason}")]
    InvalidBody {
        /// Index in the input body slice.
        index: usize,
        /// Human-readable validation failure.
        reason: &'static str,
    },
    /// A solver or integrator setting is outside its supported range.
    #[error("invalid configuration: {0}")]
    InvalidConfig(&'static str),
}
