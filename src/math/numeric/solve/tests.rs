use super::*;

#[test]
fn test_solve_2x2() {
    let x = solve_2x2([[2.0, 1.0], [1.0, 3.0]], [5.0, 6.0], 1e-12).unwrap();
    assert!((x[0] - 1.8).abs() < 1e-12);
    assert!((x[1] - 1.4).abs() < 1e-12);
    assert!(solve_2x2([[1.0, 2.0], [2.0, 4.0]], [1.0, 2.0], 1e-12).is_none());
}

#[test]
fn test_solve_3x3() {
    let x = solve_3x3(
        [[3.0, 2.0, -1.0], [2.0, -2.0, 4.0], [-1.0, 0.5, -1.0]],
        [1.0, -2.0, 0.0],
        1e-12,
    )
    .unwrap();
    assert!((x[0] - 1.0).abs() < 1e-9);
    assert!((x[1] + 2.0).abs() < 1e-9);
    assert!((x[2] + 2.0).abs() < 1e-9);
    assert!(solve_3x3([[1.0, 2.0, 3.0]; 3], [1.0, 2.0, 3.0], 1e-12).is_none());
}

#[test]
fn test_solve_4x4() {
    // Needs a row swap: the first pivot is zero.
    let a = [
        [0.0, 1.0, 2.0, 1.0],
        [1.0, 0.0, 1.0, 0.0],
        [2.0, 1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0, 3.0],
    ];
    let x = solve_4x4(a, [10.0, 4.0, 6.0, 16.0], 1e-12).unwrap();
    for (xi, want) in x.iter().zip([1.0, 0.0, 3.0, 4.0]) {
        assert!((xi - want).abs() < 1e-12, "{x:?}");
    }
    assert!(solve_4x4([[1.0, 2.0, 3.0, 4.0]; 4], [1.0; 4], 1e-12).is_none());
}

#[test]
fn test_newton_3d() {
    // Intersection of x^2 + y^2 = 2, y = x, z = 1 near (1, 1, 1).
    let x = newton_3d(
        |v| [v[0] * v[0] + v[1] * v[1] - 2.0, v[1] - v[0], v[2] - 1.0],
        |v| {
            [
                [2.0 * v[0], 2.0 * v[1], 0.0],
                [-1.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]
        },
        [1.2, 0.8, 0.5],
        1e-12,
        50,
    )
    .unwrap();
    assert!((x[0] - 1.0).abs() < 1e-9);
    assert!((x[1] - 1.0).abs() < 1e-9);
    assert!((x[2] - 1.0).abs() < 1e-9);
}

#[test]
fn test_polish_root_sqrt2() {
    let x = polish_root(|x| x * x - 2.0, |x| 2.0 * x, 1.4, 8);
    assert!((x - std::f64::consts::SQRT_2).abs() < 1e-15);
    // A flat function leaves the candidate unchanged.
    assert_eq!(polish_root(|_| 1.0, |_| 0.0, 0.5, 8), 0.5);
    // A step that would increase |f| is refused.
    assert_eq!(
        polish_root(|x: f64| x.atan(), |x| 1.0 / (1.0 + x * x), 3.0, 8),
        3.0
    );
}

#[test]
fn test_brent_minimum() {
    // min of (x - 2)^4 + (x - 2)^2 at x = 2.
    let x = brent_minimum(|x| (x - 2.0).powi(4) + (x - 2.0).powi(2), -5.0, 5.0, 1e-10);
    assert!((x - 2.0).abs() < 1e-7);
}

#[test]
fn test_brent_minimum_evaluates_no_parameter_twice() {
    let evaluated = std::cell::RefCell::new(Vec::new());
    let distance = |x: f64| {
        evaluated.borrow_mut().push(x);
        (x - 0.3).abs()
    };
    let x = brent_minimum(distance, 0.0, 1.0, 1e-13);
    assert!((x - 0.3).abs() < 1e-12);
    let mut parameters = evaluated.into_inner();
    let evaluations = parameters.len();
    parameters.sort_unstable_by(f64::total_cmp);
    parameters.dedup();
    assert_eq!(parameters.len(), evaluations);
}

#[test]
fn test_brent_minimum_until_stops_at_a_value_low_enough() {
    let last = std::cell::Cell::new(f64::INFINITY);
    let distance = |x: f64| {
        assert!(last.get() > 1e-3, "evaluated after a value low enough");
        last.set((x - 0.3).abs());
        last.get()
    };
    let x = brent_minimum_until(distance, 0.0, 1.0, 1e-13, 1e-3);
    assert_eq!((x - 0.3).abs(), last.get());
}

#[test]
fn test_solve_3x3_verdict_does_not_depend_on_the_units_of_the_unknowns() {
    // A Newton step on `C(t) - S(u, v)` for a segment crossing a plane at
    // a slope of 1e-8: the column of `t` is the segment's derivative, a
    // length, those of the plane's `u` and `v` have no unit. Scaling the
    // model scales the first column alone, and the verdict stays (#429).
    let slope = 1e-8;
    for scale in [1.0, 2f64.powi(20), 2f64.powi(-20)] {
        let along = 200.0 * scale;
        let jacobian = [
            [along, -1.0, 0.0],
            [0.0, 0.0, -1.0],
            [along * slope, 0.0, 0.0],
        ];
        let step = solve_3x3(jacobian, [0.0, 0.0, -scale * 1e-6], 1e-14).unwrap();
        assert!(
            (step[0] * along + 100.0 * scale).abs() <= 1e-9 * scale,
            "{step:?}"
        );
    }
}

/// A valley oblique to the parameters and falling ever faster towards the
/// bound `x = 0`: the step along it is far longer than the box, and cutting
/// it at the bound without correcting the other parameter goes uphill.
#[test]
fn test_newton_min_2d_follows_an_oblique_valley_to_a_bound() {
    let mut evaluations = 0;
    let [x, y] = newton_min_2d(
        |x, y| {
            evaluations += 1;
            // Stiff across the valley `3x + y = 5`, slightly concave along it.
            let (across, along) = (3.0 * x + y - 5.0, x - 3.0 * y - 4.0);
            let k = -1e-3;
            (
                0.5 * across * across + 0.5 * k * along * along,
                [3.0 * across + k * along, across - 3.0 * k * along],
                [[9.0 + k, 3.0 - 3.0 * k], [3.0 - 3.0 * k, 1.0 + 9.0 * k]],
            )
        },
        [0.9, 2.3],
        [Some((0.0, 1.0)), None],
        1e-14,
        100,
    );
    // On `x = 0`, the derivative in `y` vanishes: (1 + 9k) y = 5 - 12k.
    assert_eq!(x, 0.0);
    assert!((y - (5.0 + 12e-3) / (1.0 - 9e-3)).abs() < 1e-12, "{y}");
    assert!(evaluations <= 8, "{evaluations} evaluations");
}

/// A step from one end of a closed shape to the other lands on the point
/// it left. The rounding of `f` there is no progress: from the end, where
/// the shape is concave, the search goes on to the minimum.
#[test]
fn test_newton_min_1d_does_not_jump_to_the_other_end_of_a_closed_shape() {
    let end = std::f64::consts::TAU;
    let minimum = newton_min_1d(
        |t| {
            let phase = t - 1.2;
            // The last digit of `f` favours the far end.
            let f = 1.0 - phase.cos() - if t >= end { 1e-13 } else { 0.0 };
            (f, phase.sin(), 1e-3 * phase.cos().min(0.0))
        },
        0.0,
        Some((0.0, end)),
        1e-14,
        100,
    );
    assert!((minimum - 1.2).abs() < 1e-6, "{minimum}");
}
