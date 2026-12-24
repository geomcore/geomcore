//! Crossings with swept surfaces that samples and grids lost (#613): two
//! hits of a curve closer than its samples, and a curve of two surfaces
//! running along an extrusion's rulings.

use geomcore::*;

const TOL: Tolerance = Tolerance::DEFAULT;

/// The wall over a profile with a narrow fold at `x = 0`, open downwards.
fn folded_wall() -> ExtrusionSurface {
    let poles = [
        [-3.0, 0.0],
        [-0.02, 0.0],
        [-0.004, 0.0],
        [-0.004, 2.0],
        [0.004, 2.0],
        [0.004, 0.0],
        [0.02, 0.0],
        [3.0, 0.0],
    ]
    .map(|[x, y]| Point::new(x, y, 0.0))
    .to_vec();
    let last = poles.len() - 1;
    let knots: Vec<f64> = (0..=last).map(|i| i as f64).collect();
    let mut multiplicities = vec![1; poles.len()];
    (multiplicities[0], multiplicities[last]) = (2, 2);
    let profile = BSplineCurve::new(1, poles, knots, multiplicities, false).unwrap();
    ExtrusionSurface::new(profile.into(), Vector::Z).unwrap()
}

#[test]
fn test_an_ellipse_meets_both_sides_of_a_narrow_fold() {
    let wall = folded_wall();
    let normal = Vector::new(0.0, 0.3, 1.0);
    let ellipse = Ellipse::new(Point::new(0.37, -0.5, 1.0), normal, Vector::X, 4.0, 1.7).unwrap();
    let found = ellipse.intersect(&wall, TOL);
    assert!(found.is_complete(), "{:?}", found.completeness());
    let mut across: Vec<f64> = found.hits().iter().map(|hit| hit.point.x).collect();
    across.sort_by(f64::total_cmp);
    // Both sides of the fold.
    for side in [-0.004, 0.004] {
        assert!(
            across.iter().any(|x| (x - side).abs() < 1e-7),
            "{side}: {across:?}"
        );
    }
}

#[test]
fn test_an_arc_on_its_own_wall_is_one_overlap() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let wall = ExtrusionSurface::new(circle.into(), Vector::Z).unwrap();
    let arc = TrimmedCurve::new(circle, 0.4, 2.9).unwrap();
    let found = arc.intersect(&wall, TOL);
    assert!(found.hits().is_empty());
    assert_eq!(found.overlaps().len(), 1);
}

#[test]
fn test_a_cylinder_meets_a_wall_along_its_rulings() {
    let point = |[x, y, z]: [f64; 3]| Point::new(x, y, z);
    let vector = |[x, y, z]: [f64; 3]| Vector::new(x, y, z);
    // The axis and the rulings are 4 degrees apart.
    let cylinder = Cylinder::new(
        point([5.4541023, -7.6632468, 3.150734]),
        vector([
            -0.16830109452232622,
            0.5919992807322766,
            -0.7881697743475411,
        ]),
        3.5521721,
    )
    .unwrap();
    let circle = Circle::new(
        point([6.7055631, -8.4221132, -1.5203973999999998]),
        vector([0.4299121793224844, 0.17758529145866803, -0.8852338574228463]),
        0.9139876,
    )
    .unwrap();
    let rulings = vector([0.11426350062742659, -0.6239418034260956, 0.7730721042449776]);
    let wall = ExtrusionSurface::new(circle.into(), rulings).unwrap();
    let cylinder = TrimmedSurface::new(cylinder, (0.5760838, 2.1901324), (0.0, 4.0)).unwrap();
    let wall = TrimmedSurface::new(wall, (0.6283185, 5.0265482), (0.0, 3.0)).unwrap();
    let shared = point([7.487190814179056, -9.031888490643757, 0.3804794776104852]);
    assert!(cylinder.project_point(shared, TOL).distance <= TOL.confusion);
    assert!(wall.project_point(shared, TOL).distance <= TOL.confusion);
    let found = cylinder.intersect(&wall, TOL);
    let away = found
        .curves()
        .iter()
        .map(|piece| piece.curve.project_point(shared, TOL).distance)
        .fold(f64::INFINITY, f64::min);
    assert!(away <= 1e-6, "the shared point is {away} from the curves");
}

#[test]
fn test_an_open_cone_meets_a_wall_along_its_circles() {
    let point = |[x, y, z]: [f64; 3]| Point::new(x, y, z);
    let vector = |[x, y, z]: [f64; 3]| Vector::new(x, y, z);
    let cone = Cone::new(
        point([1.0376497, -6.3677266, -4.2321366]),
        vector([0.14083950027707215, 0.7157959014081782, -0.6839594013455464]),
        1.0206341,
        0.7100454,
    )
    .unwrap();
    let circle = Circle::new(
        point([-4.5332971, -5.3498679, -7.6694601]),
        vector([-0.7862722973859042, -0.1334506995563205, 0.603296597994238]),
        4.392749,
    )
    .unwrap();
    let rulings = vector([0.7023406060615647, -0.6086256052527554, -0.3691782031861999]);
    let wall = ExtrusionSurface::new(circle.into(), rulings).unwrap();
    let cone = TrimmedSurface::new(cone, (0.6200661, 2.7360242), (0.0, 3.0)).unwrap();
    let wall = TrimmedSurface::new(wall, (0.6283185, 5.0265482), (0.0, 3.0)).unwrap();
    let found = cone.intersect(&wall, TOL);
    assert_eq!(found.curves().len(), 1);
}
