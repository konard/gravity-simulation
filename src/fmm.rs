use num_complex::Complex64;

use crate::body::validate_bodies;
use crate::direct::{pair_acceleration, validate_force_parameters};
use crate::{Body, SimulationError, Vec2};

const MIN_ROOT_HALF_SIZE: f64 = 1.0e-9;
const SQRT_2: f64 = std::f64::consts::SQRT_2;

/// Accuracy and tree settings for the fast multipole solver.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FmmConfig {
    /// Number of complex coefficients retained in each expansion.
    ///
    /// Supported values are 1 through 32. Higher values improve accuracy at a
    /// cost proportional to the square of the order for translations.
    pub expansion_order: usize,
    /// Maximum number of bodies in a leaf before it is subdivided.
    pub leaf_capacity: usize,
    /// Maximum accepted ratio of combined cell radii to center distance.
    ///
    /// Smaller values use more direct interactions. Values must be in `(0, 1)`.
    pub theta: f64,
    /// Softening length used for direct, near-field interactions.
    pub softening: f64,
    /// Multiplier applied to all gravitational accelerations.
    pub gravitational_constant: f64,
    /// Maximum adaptive quadtree depth.
    pub max_depth: usize,
}

impl Default for FmmConfig {
    fn default() -> Self {
        Self {
            expansion_order: 8,
            leaf_capacity: 12,
            theta: 0.5,
            softening: 0.01,
            gravitational_constant: 1.0,
            max_depth: 24,
        }
    }
}

impl FmmConfig {
    fn validate(self) -> Result<(), SimulationError> {
        if !(1..=32).contains(&self.expansion_order) {
            return Err(SimulationError::InvalidConfig(
                "expansion_order must be between 1 and 32",
            ));
        }
        if self.leaf_capacity == 0 {
            return Err(SimulationError::InvalidConfig(
                "leaf_capacity must be greater than zero",
            ));
        }
        if !self.theta.is_finite() || self.theta <= 0.0 || self.theta >= 1.0 {
            return Err(SimulationError::InvalidConfig(
                "theta must be finite and between zero and one",
            ));
        }
        if self.max_depth == 0 || self.max_depth > 64 {
            return Err(SimulationError::InvalidConfig(
                "max_depth must be between 1 and 64",
            ));
        }
        validate_force_parameters(self.gravitational_constant, self.softening)
    }
}

/// Work counters from one FMM acceleration calculation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FmmStats {
    /// Number of input bodies.
    pub body_count: usize,
    /// Number of adaptive quadtree cells, including leaves.
    pub node_count: usize,
    /// Deepest populated quadtree level, where the root is level zero.
    pub tree_depth: usize,
    /// Number of accepted source-cell to target-cell M2L translations.
    pub multipole_interactions: usize,
    /// Number of ordered particle pairs evaluated in the near field.
    pub direct_interactions: usize,
}

/// Accelerations and work counters returned by [`fmm_accelerations`].
#[derive(Clone, Debug, PartialEq)]
pub struct FmmOutput {
    /// Acceleration for each input body in input order.
    pub accelerations: Vec<Vec2>,
    /// Work performed to produce `accelerations`.
    pub stats: FmmStats,
}

#[derive(Clone, Debug)]
struct Node {
    center: Complex64,
    half_size: f64,
    bodies: Vec<usize>,
    children: Vec<usize>,
    multipole: Vec<Complex64>,
    local: Vec<Complex64>,
}

impl Node {
    fn is_leaf(&self) -> bool {
        self.children.is_empty()
    }

    fn radius(&self) -> f64 {
        self.half_size * SQRT_2
    }
}

#[derive(Debug)]
struct Tree {
    nodes: Vec<Node>,
    root: usize,
    expansion_order: usize,
    max_depth: usize,
}

#[derive(Debug, Default)]
struct Interactions {
    multipole_pairs: Vec<(usize, usize)>,
    direct_pairs: Vec<(usize, usize)>,
}

impl Tree {
    fn build(bodies: &[Body], config: &FmmConfig) -> Self {
        let (center, half_size) = root_bounds(bodies);
        let indices = (0..bodies.len()).collect();
        let mut nodes = Vec::new();
        let mut max_depth = 0;
        let root = build_node(
            &mut nodes,
            bodies,
            indices,
            center,
            half_size,
            0,
            config,
            &mut max_depth,
        );

        Self {
            nodes,
            root,
            expansion_order: config.expansion_order,
            max_depth,
        }
    }

    fn collect_interactions(&self, theta: f64) -> Interactions {
        let mut interactions = Interactions::default();
        collect_interaction_pair(&self.nodes, self.root, self.root, theta, &mut interactions);
        interactions
    }

    fn add_multipole_interactions(&mut self, pairs: &[(usize, usize)]) {
        for &(target_index, source_index) in pairs {
            let source_center = self.nodes[source_index].center;
            let source_multipole = self.nodes[source_index].multipole.clone();
            let target_center = self.nodes[target_index].center;
            add_multipole_to_local(
                &mut self.nodes[target_index].local,
                target_center - source_center,
                &source_multipole,
                self.expansion_order,
            );
        }
    }

    fn propagate_local_expansions(&mut self) {
        propagate_local(self.root, &mut self.nodes, self.expansion_order);
    }
}

/// Computes accelerations with an adaptive two-dimensional fast multipole method.
///
/// The implementation uses a dual-tree interaction pass. Well-separated cells
/// exchange truncated complex expansions (M2L), while neighboring leaf cells
/// use the exact softened pair kernel (P2P).
///
/// # Errors
///
/// Returns [`SimulationError`] when a body or configuration field is invalid.
pub fn fmm_accelerations(
    bodies: &[Body],
    config: &FmmConfig,
) -> Result<FmmOutput, SimulationError> {
    validate_bodies(bodies)?;
    config.validate()?;

    if bodies.is_empty() {
        return Ok(FmmOutput {
            accelerations: Vec::new(),
            stats: FmmStats::default(),
        });
    }

    let mut tree = Tree::build(bodies, config);
    let interactions = tree.collect_interactions(config.theta);
    tree.add_multipole_interactions(&interactions.multipole_pairs);
    tree.propagate_local_expansions();

    let mut accelerations = vec![Vec2::ZERO; bodies.len()];
    evaluate_local_expansions(
        &tree,
        bodies,
        config.gravitational_constant,
        &mut accelerations,
    );
    let direct_interactions = evaluate_direct_pairs(
        &tree.nodes,
        &interactions.direct_pairs,
        bodies,
        config,
        &mut accelerations,
    );

    Ok(FmmOutput {
        accelerations,
        stats: FmmStats {
            body_count: bodies.len(),
            node_count: tree.nodes.len(),
            tree_depth: tree.max_depth,
            multipole_interactions: interactions.multipole_pairs.len(),
            direct_interactions,
        },
    })
}

fn root_bounds(bodies: &[Body]) -> (Complex64, f64) {
    let mut minimum = bodies[0].position;
    let mut maximum = bodies[0].position;

    for body in &bodies[1..] {
        minimum.x = minimum.x.min(body.position.x);
        minimum.y = minimum.y.min(body.position.y);
        maximum.x = maximum.x.max(body.position.x);
        maximum.y = maximum.y.max(body.position.y);
    }

    let center = Complex64::new((minimum.x + maximum.x) * 0.5, (minimum.y + maximum.y) * 0.5);
    let span = (maximum.x - minimum.x).max(maximum.y - minimum.y);
    let padding_factor = 8.0f64.mul_add(f64::EPSILON, 1.0);
    let half_size = (span * 0.5)
        .max(MIN_ROOT_HALF_SIZE)
        .mul_add(padding_factor, MIN_ROOT_HALF_SIZE);
    (center, half_size)
}

#[allow(clippy::too_many_arguments)]
fn build_node(
    nodes: &mut Vec<Node>,
    bodies: &[Body],
    body_indices: Vec<usize>,
    center: Complex64,
    half_size: f64,
    depth: usize,
    config: &FmmConfig,
    max_populated_depth: &mut usize,
) -> usize {
    *max_populated_depth = (*max_populated_depth).max(depth);
    let node_index = nodes.len();
    nodes.push(Node {
        center,
        half_size,
        bodies: Vec::new(),
        children: Vec::new(),
        multipole: vec![Complex64::default(); config.expansion_order + 1],
        local: vec![Complex64::default(); config.expansion_order + 1],
    });

    if body_indices.len() <= config.leaf_capacity || depth >= config.max_depth {
        nodes[node_index].bodies = body_indices;
        nodes[node_index].multipole =
            particle_to_multipole(&nodes[node_index], bodies, config.expansion_order);
        return node_index;
    }

    let mut quadrants: [Vec<usize>; 4] = std::array::from_fn(|_| Vec::new());
    for body_index in body_indices {
        let position = bodies[body_index].position;
        let x_bit = usize::from(position.x >= center.re);
        let y_bit = usize::from(position.y >= center.im);
        quadrants[x_bit + 2 * y_bit].push(body_index);
    }

    let child_half_size = half_size * 0.5;
    for (quadrant, indices) in quadrants.into_iter().enumerate() {
        if indices.is_empty() {
            continue;
        }
        let x_direction = if quadrant & 1 == 0 { -1.0 } else { 1.0 };
        let y_direction = if quadrant & 2 == 0 { -1.0 } else { 1.0 };
        let child_center =
            center + Complex64::new(x_direction * child_half_size, y_direction * child_half_size);
        let child_index = build_node(
            nodes,
            bodies,
            indices,
            child_center,
            child_half_size,
            depth + 1,
            config,
            max_populated_depth,
        );
        nodes[node_index].children.push(child_index);
    }

    nodes[node_index].multipole = children_to_multipole(nodes, node_index, config.expansion_order);
    node_index
}

fn particle_to_multipole(node: &Node, bodies: &[Body], order: usize) -> Vec<Complex64> {
    let mut expansion = vec![Complex64::default(); order + 1];

    for &body_index in &node.bodies {
        let body = &bodies[body_index];
        let displacement = Complex64::new(body.position.x, body.position.y) - node.center;
        let mut power = Complex64::new(1.0, 0.0);
        for coefficient in &mut expansion {
            *coefficient += power * body.mass;
            power *= displacement;
        }
    }

    expansion
}

fn children_to_multipole(nodes: &[Node], node_index: usize, order: usize) -> Vec<Complex64> {
    let node = &nodes[node_index];
    let mut expansion = vec![Complex64::default(); order + 1];

    for &child_index in &node.children {
        let child = &nodes[child_index];
        let displacement = child.center - node.center;
        for (target_order, coefficient) in expansion.iter_mut().enumerate() {
            for source_order in 0..=target_order {
                *coefficient += child.multipole[source_order]
                    * binomial(target_order, source_order)
                    * complex_power(displacement, target_order - source_order);
            }
        }
    }

    expansion
}

fn collect_interaction_pair(
    nodes: &[Node],
    target_index: usize,
    source_index: usize,
    theta: f64,
    interactions: &mut Interactions,
) {
    let target = &nodes[target_index];
    let source = &nodes[source_index];

    if target_index == source_index {
        if target.is_leaf() {
            interactions.direct_pairs.push((target_index, source_index));
        } else {
            for &target_child in &target.children {
                for &source_child in &source.children {
                    collect_interaction_pair(
                        nodes,
                        target_child,
                        source_child,
                        theta,
                        interactions,
                    );
                }
            }
        }
        return;
    }

    let distance = (target.center - source.center).norm();
    if distance > 0.0 && (target.radius() + source.radius()) / distance <= theta {
        interactions
            .multipole_pairs
            .push((target_index, source_index));
        return;
    }

    if target.is_leaf() && source.is_leaf() {
        interactions.direct_pairs.push((target_index, source_index));
    } else if !target.is_leaf() && (source.is_leaf() || target.half_size >= source.half_size) {
        for &target_child in &target.children {
            collect_interaction_pair(nodes, target_child, source_index, theta, interactions);
        }
    } else {
        for &source_child in &source.children {
            collect_interaction_pair(nodes, target_index, source_child, theta, interactions);
        }
    }
}

fn add_multipole_to_local(
    target_local: &mut [Complex64],
    displacement: Complex64,
    source_multipole: &[Complex64],
    order: usize,
) {
    for (local_order, local_coefficient) in target_local.iter_mut().enumerate().skip(1) {
        let sign = if local_order % 2 == 1 { 1.0 } else { -1.0 };
        let local_order_float = usize_as_f64(local_order);
        let mut coefficient =
            source_multipole[0] / (local_order_float * complex_power(displacement, local_order));

        for (multipole_order, multipole_coefficient) in
            source_multipole.iter().enumerate().skip(1).take(order)
        {
            coefficient += *multipole_coefficient
                * (binomial(multipole_order + local_order - 1, local_order)
                    / usize_as_f64(multipole_order))
                / complex_power(displacement, multipole_order + local_order);
        }

        *local_coefficient += coefficient * sign;
    }
}

fn propagate_local(node_index: usize, nodes: &mut [Node], order: usize) {
    let parent_center = nodes[node_index].center;
    let parent_local = nodes[node_index].local.clone();
    let children = nodes[node_index].children.clone();

    for child_index in children {
        let displacement = nodes[child_index].center - parent_center;
        for child_order in 0..=order {
            let mut translated = Complex64::default();
            for (parent_order, parent_coefficient) in
                parent_local.iter().enumerate().skip(child_order)
            {
                translated += *parent_coefficient
                    * binomial(parent_order, child_order)
                    * complex_power(displacement, parent_order - child_order);
            }
            nodes[child_index].local[child_order] += translated;
        }
        propagate_local(child_index, nodes, order);
    }
}

fn evaluate_local_expansions(
    tree: &Tree,
    bodies: &[Body],
    gravitational_constant: f64,
    accelerations: &mut [Vec2],
) {
    for node in tree.nodes.iter().filter(|node| node.is_leaf()) {
        for &body_index in &node.bodies {
            let body = &bodies[body_index];
            let displacement = Complex64::new(body.position.x, body.position.y) - node.center;
            let mut derivative = Complex64::default();
            let mut power = Complex64::new(1.0, 0.0);

            for order in 1..=tree.expansion_order {
                derivative += node.local[order] * usize_as_f64(order) * power;
                power *= displacement;
            }

            accelerations[body_index] += Vec2::new(
                -gravitational_constant * derivative.re,
                gravitational_constant * derivative.im,
            );
        }
    }
}

fn evaluate_direct_pairs(
    nodes: &[Node],
    direct_pairs: &[(usize, usize)],
    bodies: &[Body],
    config: &FmmConfig,
    accelerations: &mut [Vec2],
) -> usize {
    let mut interaction_count = 0;
    let softening_squared = config.softening * config.softening;

    for &(target_node_index, source_node_index) in direct_pairs {
        for &target_index in &nodes[target_node_index].bodies {
            for &source_index in &nodes[source_node_index].bodies {
                if target_index == source_index {
                    continue;
                }
                accelerations[target_index] += pair_acceleration(
                    bodies[target_index].position,
                    &bodies[source_index],
                    config.gravitational_constant,
                    softening_squared,
                );
                interaction_count += 1;
            }
        }
    }

    interaction_count
}

fn complex_power(value: Complex64, exponent: usize) -> Complex64 {
    let exponent = u32::try_from(exponent).expect("FMM expansion exponent fits in u32");
    value.powu(exponent)
}

fn usize_as_f64(value: usize) -> f64 {
    let value = u32::try_from(value).expect("FMM expansion order fits in u32");
    f64::from(value)
}

fn binomial(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    let mut result = 1.0;

    for index in 0..k {
        result *= usize_as_f64(n - index) / usize_as_f64(index + 1);
    }

    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translated_child_moments_match_direct_parent_moments() {
        let bodies = vec![
            Body::new(Vec2::new(-0.8, -0.7), Vec2::ZERO, 1.0),
            Body::new(Vec2::new(-0.6, -0.3), Vec2::ZERO, 2.0),
            Body::new(Vec2::new(0.7, 0.4), Vec2::ZERO, 0.5),
            Body::new(Vec2::new(0.2, 0.9), Vec2::ZERO, 1.5),
        ];
        let config = FmmConfig {
            expansion_order: 6,
            leaf_capacity: 1,
            ..FmmConfig::default()
        };
        let tree = Tree::build(&bodies, &config);
        let root = &tree.nodes[tree.root];
        let direct_root = Node {
            center: root.center,
            half_size: root.half_size,
            bodies: (0..bodies.len()).collect(),
            children: Vec::new(),
            multipole: Vec::new(),
            local: Vec::new(),
        };
        let expected = particle_to_multipole(&direct_root, &bodies, config.expansion_order);

        for (actual, expected) in root.multipole.iter().zip(expected) {
            assert!((*actual - expected).norm() < 1.0e-11);
        }
    }

    #[test]
    fn empty_input_has_empty_output() {
        let output = fmm_accelerations(&[], &FmmConfig::default()).unwrap();

        assert!(output.accelerations.is_empty());
        assert_eq!(output.stats, FmmStats::default());
    }

    #[test]
    fn rejects_invalid_config() {
        let config = FmmConfig {
            theta: 1.0,
            ..FmmConfig::default()
        };

        assert_eq!(
            fmm_accelerations(&[], &config),
            Err(SimulationError::InvalidConfig(
                "theta must be finite and between zero and one"
            ))
        );
    }
}
