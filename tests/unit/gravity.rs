use gravity_simulation::{direct_accelerations, fmm_accelerations, Body, FmmConfig, Vec2};

fn test_bodies() -> Vec<Body> {
    let mut bodies = Vec::new();

    for row in 0..12 {
        for column in 0..12 {
            let x = f64::from(column).mul_add(0.31, -1.7);
            let y = f64::from(row).mul_add(0.29, -1.6);
            let offset = f64::from((row * 17 + column * 11) % 7) * 0.013;
            bodies.push(Body::new(
                Vec2::new(x + offset, y - offset * 0.5),
                Vec2::ZERO,
                0.5 + f64::from((row + column) % 5) * 0.2,
            ));
        }
    }

    bodies
}

#[test]
fn direct_solver_attracts_two_bodies_symmetrically() {
    let bodies = [
        Body::new(Vec2::new(-1.0, 0.0), Vec2::ZERO, 2.0),
        Body::new(Vec2::new(1.0, 0.0), Vec2::ZERO, 2.0),
    ];

    let acceleration = direct_accelerations(&bodies, 1.0, 0.0).unwrap();

    assert!((acceleration[0].x - 1.0).abs() < 1.0e-12);
    assert!(acceleration[0].y.abs() < 1.0e-12);
    assert!((acceleration[1].x + 1.0).abs() < 1.0e-12);
    assert!(acceleration[1].y.abs() < 1.0e-12);
}

#[test]
fn fmm_matches_direct_gravity_while_reducing_particle_interactions() {
    let bodies = test_bodies();
    let config = FmmConfig {
        expansion_order: 10,
        leaf_capacity: 4,
        theta: 0.45,
        softening: 0.01,
        gravitational_constant: 1.0,
        ..FmmConfig::default()
    };

    let exact =
        direct_accelerations(&bodies, config.gravitational_constant, config.softening).unwrap();
    let approximation = fmm_accelerations(&bodies, &config).unwrap();

    let squared_error: f64 = exact
        .iter()
        .zip(&approximation.accelerations)
        .map(|(expected, actual)| (*expected - *actual).length_squared())
        .sum();
    let squared_signal: f64 = exact.iter().map(|value| value.length_squared()).sum();
    let relative_rms_error = (squared_error / squared_signal).sqrt();

    assert!(
        relative_rms_error < 0.01,
        "relative RMS acceleration error was {relative_rms_error}"
    );
    assert!(approximation.stats.multipole_interactions > 0);
    assert!(
        approximation.stats.direct_interactions < bodies.len() * (bodies.len() - 1),
        "FMM did not reduce direct particle interactions"
    );
}
