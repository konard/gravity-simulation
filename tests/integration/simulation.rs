use gravity_simulation::{Body, FmmConfig, Simulation, SimulationConfig, Vec2};

#[test]
fn public_api_advances_a_small_orbital_system() {
    let bodies = vec![
        Body::new(Vec2::new(-0.5, 0.0), Vec2::new(0.0, 0.5), 1.0),
        Body::new(Vec2::new(0.5, 0.0), Vec2::new(0.0, -0.5), 1.0),
    ];
    let config = SimulationConfig {
        fmm: FmmConfig {
            softening: 0.01,
            ..FmmConfig::default()
        },
        time_step: 0.001,
    };
    let mut simulation = Simulation::new(bodies.clone(), config).unwrap();

    let stats = simulation.step_many(10).unwrap();

    assert_ne!(simulation.bodies()[0].position, bodies[0].position);
    assert_eq!(stats.body_count, bodies.len());
    assert!(simulation
        .bodies()
        .iter()
        .all(|body| body.position.x.is_finite() && body.position.y.is_finite()));
}
