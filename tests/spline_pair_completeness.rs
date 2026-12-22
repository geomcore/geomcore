//! Completeness of the numeric intersection of trimmed Bézier and B-spline
//! curves on the shapes that used to stop short (#554): one spline twice,
//! or run backwards, over overlapping ranges, and a spline whose range
//! ends within confusion of the other curve. The cases in the plane are
//! rows of a sweep checked at 60 digits.

use geomcore::prelude::*;
use geomcore::{
    BSplineCurve, BSplineCurve2D, BezierCurve2D, Curve, Curve2D, Line2D, Point, Point2D, Tolerance,
    TrimmedCurve, TrimmedCurve2D, Vector2D,
};

fn tolerance(confusion: f64) -> Tolerance {
    Tolerance {
        confusion,
        ..Tolerance::DEFAULT
    }
}

fn points(coordinates: &[(f64, f64)]) -> Vec<Point2D> {
    coordinates
        .iter()
        .map(|&(x, y)| Point2D::new(x, y))
        .collect()
}

fn trimmed(curve: impl Into<Curve2D>, (low, high): (f64, f64)) -> TrimmedCurve2D {
    TrimmedCurve2D::new(curve.into(), low, high).unwrap()
}

fn quartic_bezier() -> BezierCurve2D {
    BezierCurve2D::new(
        4,
        points(&[
            (-48.51277502338514, 37.78601238154257),
            (-50.07212322631121, 37.3184304073158),
            (-49.93793339825191, 38.06129816524133),
            (-50.067315600703374, 38.61300258514831),
            (-50.26453199118196, 39.14986169433637),
        ]),
    )
    .unwrap()
}

fn cubic_bspline() -> BSplineCurve2D {
    BSplineCurve2D::new(
        3,
        points(&[
            (42.38982896905682, 9.783460149502355),
            (42.18973321535863, 10.355161082168408),
            (41.680109188194635, 10.842641991857123),
            (41.494278861317085, 11.481623687396347),
            (41.08489006977088, 11.947281806852546),
        ]),
        vec![0.0, 0.25305879149249655, 1.0],
        vec![4, 1, 4],
        false,
    )
    .unwrap()
}

/// Checks that `range` is `expected` to within `1e-12`.
fn assert_range(range: (f64, f64), expected: (f64, f64)) {
    assert!(
        (range.0 - expected.0).abs() <= 1e-12 && (range.1 - expected.1).abs() <= 1e-12,
        "range {range:?}, expected {expected:?}"
    );
}

#[test]
fn test_a_bezier_against_itself_over_overlapping_ranges_overlaps_over_their_common_range() {
    let first = trimmed(quartic_bezier(), (0.11204835654814868, 0.2894696395616043));
    let second = trimmed(quartic_bezier(), (0.1787360119505017, 0.3675624796236723));
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    let common = (0.1787360119505017, 0.2894696395616043);
    assert_range(overlap.first_range, common);
    assert_range(overlap.second_range, common);
    assert!(overlap.same_direction);
}

#[test]
fn test_a_bspline_against_itself_over_nested_ranges_overlaps_over_the_inner_range() {
    let first = trimmed(cubic_bspline(), (0.0, 1.0));
    let second = trimmed(cubic_bspline(), (0.6900258485690829, 1.0));
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    assert_range(overlap.first_range, (0.6900258485690829, 1.0));
    assert_range(overlap.second_range, (0.6900258485690829, 1.0));
    assert!(overlap.same_direction);
}

#[test]
fn test_a_bspline_against_its_reversal_overlaps_over_the_mirrored_common_range() {
    // The reversal runs `1 - u`: its range (0.05, 0.5) is (0.5, 0.95) on
    // the curve, which meets (0.2, 0.9) over (0.5, 0.9).
    let curve = cubic_bspline();
    let first = trimmed(curve.clone(), (0.2, 0.9));
    let second = trimmed(curve.reversed(), (0.05, 0.5));
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    assert_range(overlap.first_range, (0.5, 0.9));
    assert_range(overlap.second_range, (0.1, 0.5));
    assert!(!overlap.same_direction);
}

#[test]
fn test_a_copy_moved_by_a_third_of_confusion_overlaps_over_the_common_range() {
    let tol = tolerance(1e-7);
    let curve = cubic_bspline();
    let moved = BSplineCurve2D::new(
        3,
        curve
            .poles()
            .iter()
            .map(|p| Point2D::new(p.x + 2e-8, p.y - 2.5e-8))
            .collect(),
        curve.knots().to_vec(),
        curve.multiplicities().to_vec(),
        false,
    )
    .unwrap();
    let first = trimmed(curve, (0.1, 0.8));
    let second = trimmed(moved, (0.3, 0.9));
    let result = first.intersect(&second, tol);
    assert!(result.is_complete(), "{result:?}");
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    assert_range(overlap.first_range, (0.3, 0.8));
    assert_range(overlap.second_range, (0.3, 0.8));
}

#[test]
fn test_a_spatial_bspline_against_its_reversal_overlaps_over_the_mirrored_common_range() {
    let curve = BSplineCurve::new(
        3,
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 2.0, 0.5),
            Point::new(3.0, 2.5, 1.0),
            Point::new(4.0, 1.0, 1.5),
            Point::new(6.0, 0.5, 1.0),
            Point::new(7.0, 2.0, 0.0),
        ],
        vec![0.0, 0.3, 0.7, 1.0],
        vec![4, 1, 1, 4],
        false,
    )
    .unwrap();
    let first = TrimmedCurve::new(Curve::from(curve.clone()), 0.1, 0.75).unwrap();
    let second = TrimmedCurve::new(Curve::from(curve.reversed()), 0.2, 0.6).unwrap();
    let result = first.intersect(&second, Tolerance::DEFAULT);
    assert!(result.is_complete(), "{result:?}");
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    assert_range(overlap.first_range, (0.4, 0.75));
    assert_range(overlap.second_range, (0.25, 0.6));
    assert!(!overlap.same_direction);
}

#[test]
fn test_a_bezier_crossing_itself_keeps_its_crossing_beside_the_overlap() {
    // The control polygon crosses itself: the curve has a loop, closed
    // where its points at 0.5 - sqrt(0.15) and 0.5 + sqrt(0.15) coincide.
    let looped = BezierCurve2D::new(
        3,
        points(&[(0.0, 0.0), (2.0, 1.0), (-1.0, 1.0), (1.0, 0.0)]),
    )
    .unwrap();
    let crossing = (0.5 - 0.15f64.sqrt(), 0.5 + 0.15f64.sqrt());
    assert!(
        looped
            .point_at(crossing.0)
            .distance(looped.point_at(crossing.1))
            < 1e-12
    );
    let first = trimmed(looped.clone(), (0.0, 0.6));
    let second = trimmed(looped, (0.4, 1.0));
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    assert_range(overlap.first_range, (0.4, 0.6));
    assert!(
        result.hits().iter().any(|hit| {
            (hit.first_parameter - crossing.0).abs() < 1e-9
                && (hit.second_parameter - crossing.1).abs() < 1e-9
        }),
        "the loop's crossing is missing: {result:?}"
    );
}

#[test]
fn test_a_bezier_ending_within_confusion_of_a_line_meets_it_once_at_that_end() {
    let bezier = BezierCurve2D::new(
        2,
        points(&[
            (-23.167334735559905, 6.43637118150601),
            (-23.732151379876157, 5.485692334560245),
            (-24.96269725164468, 5.607947081671537),
        ]),
    )
    .unwrap();
    let line = Line2D::new(
        Point2D::new(-23.42106135657016, 6.097783479564747),
        Vector2D::new(0.2314772017803638, -0.9728403286541595),
    )
    .unwrap();
    let first = trimmed(bezier, (0.0, 0.20083835281036955));
    let second = trimmed(line, (-2.2439500245320527, 2.4911829199145035));
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    assert!(result.overlaps().is_empty(), "{result:?}");
    let [hit] = result.hits() else {
        panic!("expected one hit, got {result:?}");
    };
    assert!((hit.first_parameter - 0.200838353).abs() < 1e-8, "{hit:?}");
    assert!(hit.second_parameter.abs() < 1e-7, "{hit:?}");
}

#[test]
fn test_moved_reversed_bezier_is_within_confusion_on_the_shared_range() {
    let first = trimmed(
        BezierCurve2D::new(
            4,
            points(&[
                (-18.344135188781756, -15.291826507475124),
                (-17.748545275016745, -15.709725445791303),
                (-17.784289616141262, -14.964166192727017),
                (-17.57860677973274, -14.551237035704137),
                (-17.64464844786796, -13.731087047992867),
            ]),
        )
        .unwrap(),
        (0.09238098785945142, 0.8186788826363915),
    );
    let second = trimmed(
        BezierCurve2D::new(
            4,
            points(&[
                (-17.644648564109588, -13.731087041643079),
                (-17.578606825724577, -14.551237023697558),
                (-17.784289626763723, -14.964166198338162),
                (-17.74854522177847, -15.70972544834077),
                (-18.344135171338536, -15.291826561039734),
            ]),
        )
        .unwrap(),
        (0.16877124322656578, 0.8755793871112414),
    );
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("{result:?}")
    };
    assert!(!overlap.same_direction);
    assert_range(
        overlap.first_range,
        (1.0 - 0.8755793871112414, 0.8186788826363915),
    );
    assert_range(
        overlap.second_range,
        (1.0 - 0.8186788826363915, 0.8755793871112414),
    );
}
#[test]
fn test_circle_ending_near_a_bezier_has_one_contact() {
    let first = trimmed(
        BezierCurve2D::new(
            5,
            points(&[
                (-45.0870646603461, 43.09237365392876),
                (-45.447567252374164, 43.27437656844412),
                (-45.033914901541465, 43.84888109035256),
                (-44.49064045489143, 44.420535611864885),
                (-45.61428283905503, 44.3807336367154),
                (-45.74977465603306, 44.670778333663506),
            ]),
        )
        .unwrap(),
        (0.0, 1.0),
    );
    let frame = geomcore::Frame2D::from_x(
        Point2D::new(-45.09853108402188, 44.04309127396973),
        Vector2D::new(-0.11750707665298711, 0.993072045189305),
    )
    .unwrap();
    let second = trimmed(
        geomcore::Circle2D::from_frame(frame, 0.28291238270256047).unwrap(),
        (0.17307618293548063, 2.489548671254164),
    );
    let result = first.intersect(&second, tolerance(1e-7));
    assert!(result.is_complete(), "{result:?}");
    let [hit] = result.hits() else {
        panic!("{result:?}")
    };
    assert!((hit.second_parameter - 0.17307618293548063).abs() < 1e-8);
}

#[test]
fn test_moved_bspline_keeps_both_separated_approaches() {
    let spline = |poles: &[(f64, f64)]| {
        trimmed(
            BSplineCurve2D::new(
                2,
                points(poles),
                vec![0.0, 0.35816872291635793, 0.8022224069418333, 1.0],
                vec![3, 1, 1, 3],
                false,
            )
            .unwrap(),
            (0.0, 1.0),
        )
    };

    let first = spline(&[
        (26.714798324310433, 44.691752456871285),
        (26.64943107848732, 45.15924668649274),
        (25.548523554019607, 44.556145863317376),
        (25.893074773921548, 45.60406479950959),
        (26.031847937936718, 46.30145246131718),
    ]);
    let second = spline(&[
        (26.714798434554133, 44.69175252241663),
        (26.649431201431014, 45.159246753813854),
        (25.548523660579402, 44.556145960545855),
        (25.893074908949213, 45.60406488737795),
        (26.031848091909687, 46.30145254541562),
    ]);
    for (a, b) in [(&first, &second), (&second, &first)] {
        let result = a.intersect(b, tolerance(1e-7));
        assert!(result.is_complete(), "{result:?}");
        assert!(result.hits().is_empty());
        let [left, right] = result.overlaps() else {
            panic!("{result:?}")
        };
        for (o, lo, hi) in [(left, 0.18766, 0.51129), (right, 0.74035, 0.83799)] {
            for (start, end) in [o.first_range, o.second_range] {
                assert!(
                    (start - lo).abs() < 1e-4 && (end - hi).abs() < 1e-4,
                    "{result:?}"
                );
            }
        }
    }
}

#[test]
fn test_matching_ends_do_not_prove_an_overlap_through_the_middle() {
    let tol = tolerance(1e-7);
    let curve = |shift: f64| {
        trimmed(
            BezierCurve2D::new(
                2,
                points(&[(0.0, 0.0), (0.5, 0.5 + shift * tol.confusion), (1.0, 0.0)]),
            )
            .unwrap(),
            (0.0, 1.0),
        )
    };
    // The middle pole moves by more than confusion, but its Bernstein
    // weight reaches only one half. Subdivision proves the tighter bound.
    let first = curve(0.0);
    let close = first.intersect(&curve(1.5), tol);
    assert!(close.is_complete(), "{close:?}");
    let [overlap] = close.overlaps() else {
        panic!("{close:?}")
    };
    assert_range(overlap.first_range, (0.0, 1.0));
    let apart = first.intersect(&curve(3.0), tol);
    assert!(
        apart
            .overlaps()
            .iter()
            .all(|o| o.first_range.1 < 0.5 || o.first_range.0 > 0.5),
        "{apart:?}"
    );
}

#[test]
fn test_a_tangential_shift_can_hide_an_overlap_from_the_pole_distance() {
    let tol = tolerance(1e-7);
    let line = |dx: f64, dy: f64| {
        trimmed(
            BezierCurve2D::new(2, points(&[(1. + dx, dy), (0.5 + dx, dy), (dx, dy)])).unwrap(),
            (0.1, 0.9),
        )
    };
    let first = trimmed(
        BezierCurve2D::new(2, points(&[(0., 0.), (0.5, 0.), (1., 0.)])).unwrap(),
        (0., 1.),
    );
    let shifted = first.intersect(&line(4e-7, 0.8e-7), tol);
    assert!(shifted.is_complete(), "{shifted:?}");
    let [run] = shifted.overlaps() else {
        panic!("{shifted:?}")
    };
    assert!(!run.same_direction);
    assert!((run.first_range.0 - 0.1000004).abs() < tol.confusion);
    assert!((run.first_range.1 - 0.9000004).abs() < tol.confusion);
    let clear = first.intersect(&line(4e-7, 1.1e-7), tol);
    assert!(
        clear.is_complete() && clear.overlaps().is_empty() && clear.hits().is_empty(),
        "{clear:?}"
    );
}
