use gravity_simulation::{Body, FmmConfig, Simulation, SimulationConfig, Vec2};

fn main() -> Result<(), gravity_simulation::SimulationError> {
    let bodies = vec![
        Body::new(Vec2::new(-1.0, 0.0), Vec2::new(0.0, 0.35), 1.0),
        Body::new(Vec2::new(1.0, 0.0), Vec2::new(0.0, -0.35), 1.0),
        Body::new(Vec2::new(0.0, 1.5), Vec2::new(-0.25, 0.0), 0.4),
    ];
    let config = SimulationConfig {
        fmm: FmmConfig {
            expansion_order: 8,
            theta: 0.5,
            ..FmmConfig::default()
        },
        time_step: 0.002,
    };
    let mut simulation = Simulation::new(bodies, config)?;

    let stats = simulation.step_many(100)?;
    for (index, body) in simulation.bodies().iter().enumerate() {
        println!(
            "{index}: position=({:.4}, {:.4}) velocity=({:.4}, {:.4})",
            body.position.x, body.position.y, body.velocity.x, body.velocity.y
        );
    }
    println!(
        "{} M2L translations, {} direct interactions",
        stats.multipole_interactions, stats.direct_interactions
    );

    Ok(())
}
