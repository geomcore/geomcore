use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use super::{Curve3DToUvApproximationError, curve_3d_to_uv_within};
use crate::CurveApproximation2D;
use crate::PointExtrema;
use crate::geometry::curves::{
    BSplineCurve, Circle, Ellipse, Line, Line2D, ParametricCurve, ParametricCurve2D,
    PointParametrization, TrimmedCurve, TrimmedCurve2D,
};
use crate::geometry::surfaces::{BSplineSurface, Cone, Cylinder, ParametricSurface, Plane, Sphere};
use crate::{Frame, Point, Point2D, Tolerance, Vector, Vector2D, uv_curve_to_3d_within};

const TOL: Tolerance = Tolerance::DEFAULT;

/// The largest same-parameter distance between the surface's image of the
/// UV curve and the 3D curve, at 2 000 parameters.
fn measured_deviation(
    surface: &impl ParametricSurface,
    curve: &(impl ParametricCurve + ?Sized),
    approximation: &CurveApproximation2D,
) -> f64 {
    let (first, last) = curve.bounds();
    let uv_curve = approximation.curve();
    (0..=2000)
        .map(|k| {
            let t = first + (last - first) * (k as f64 / 2000.0);
            let uv = uv_curve.point_at(t);
            surface.point_at(uv.x, uv.y).distance(curve.point_at(t))
        })
        .fold(0.0, f64::max)
}

/// Checks the result's shape and that it is within its deviation, and
/// returns it.
fn approximated(
    surface: &impl ParametricSurface,
    curve: &(impl ParametricCurve + ?Sized),
    max_deviation: f64,
) -> CurveApproximation2D {
    let approximation = curve_3d_to_uv_within(surface, curve, max_deviation, TOL).unwrap();
    let uv_curve = approximation.curve();
    assert_eq!(uv_curve.degree(), 5);
    assert_eq!(uv_curve.bounds(), curve.bounds());
    assert!(!uv_curve.is_periodic());
    assert!(approximation.deviation() <= max_deviation);
    assert!(measured_deviation(surface, curve, &approximation) <= max_deviation);
    approximation
}

#[test]
fn an_ellipse_across_a_cylinder_seam_has_one_continuous_uv_curve() {
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let ellipse = Ellipse::new(
        Point::ORIGIN,
        Vector::new(0.0, 1.0, 1.0),
        Vector::new(0.0, 1.0, -1.0),
        2.0 * 2f64.sqrt(),
        2.0,
    )
    .unwrap();
    let approximation = approximated(&cylinder, &ellipse, 1e-7);
    let uv_curve = approximation.curve();
    // `u` rises steadily from π/2 by one turn: no jump at the seam.
    let mut previous = uv_curve.point_at(0.0).x;
    assert!((previous - FRAC_PI_2).abs() < 1e-9);
    for k in 1..=400 {
        let u = uv_curve.point_at(TAU * (k as f64 / 400.0)).x;
        assert!(u > previous && u - previous < 0.1, "u jumps at step {k}");
        previous = u;
    }
    assert!((previous - FRAC_PI_2 - TAU).abs() < 1e-9);
}

#[test]
fn a_helix_maps_back_to_its_slanted_line() {
    // Three turns of a helix of pitch 4 on a radius-5 cylinder, as a
    // B-spline within 1e-10, then back to UV: the line it came from.
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 5.0).unwrap();
    let slope = Vector2D::new(TAU, 4.0);
    let line = Line2D::new(Point2D::new(1.0, 0.0), slope).unwrap();
    let turns = TrimmedCurve2D::new(line, 0.0, 3.0 * slope.magnitude()).unwrap();
    let helix = uv_curve_to_3d_within(&cylinder, &turns, 1e-10, TOL)
        .unwrap()
        .into_curve();
    let approximation = approximated(&cylinder, &helix, 1e-7);
    let uv_curve = approximation.curve();
    for k in 0..=300 {
        let t = turns.bounds().1 * (k as f64 / 300.0);
        let (found, expected) = (uv_curve.point_at(t), turns.point_at(t));
        assert!(
            found.distance(expected) < 1e-7,
            "at {t}: {found:?} against {expected:?}"
        );
    }
}

#[test]
fn a_curve_on_a_spline_surface_maps_back_to_its_uv_curve() {
    // A curved patch, and the 3D curve of its diagonal.
    let poles = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let (x, y) = (i as f64, j as f64);
                    Point::new(x, y, (x * 0.7).sin() + (y * 0.9).cos())
                })
                .collect()
        })
        .collect();
    let surface = BSplineSurface::new(
        3,
        3,
        poles,
        vec![0.0, 1.0],
        vec![4, 4],
        vec![0.0, 1.0],
        vec![4, 4],
        false,
        false,
    )
    .unwrap();
    let diagonal = Line2D::new(Point2D::new(0.1, 0.2), Vector2D::new(0.7, 0.6)).unwrap();
    let diagonal = TrimmedCurve2D::new(diagonal, 0.0, 1.0).unwrap();
    let curve = uv_curve_to_3d_within(&surface, &diagonal, 1e-10, TOL)
        .unwrap()
        .into_curve();
    let approximation = approximated(&surface, &curve, 1e-6);
    let uv_curve = approximation.curve();
    for k in 0..=100 {
        let t = k as f64 / 100.0;
        assert!(uv_curve.point_at(t).distance(diagonal.point_at(t)) < 1e-5);
    }
}

#[test]
fn a_polyline_keeps_its_corners() {
    // A degree-1 B-spline on a plane: C0 at its knot, kept by a knot of
    // multiplicity 5, and linear on each span, which degree 5 holds.
    let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    let polyline = BSplineCurve::new(
        1,
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.0, 1.0, 0.0),
        ],
        vec![0.0, 1.0, 2.0],
        vec![2, 1, 2],
        false,
    )
    .unwrap();
    let approximation = approximated(&plane, &polyline, 1e-9);
    let uv_curve = approximation.curve();
    let corner = uv_curve
        .knots()
        .iter()
        .position(|&knot| knot == 1.0)
        .unwrap();
    assert_eq!(uv_curve.multiplicities()[corner], 5);
    assert!(approximation.deviation() < 1e-12);
}

#[test]
fn the_degenerate_pairs_are_refused() {
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let coaxial = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    for deviation in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            curve_3d_to_uv_within(&cylinder, &coaxial, deviation, TOL),
            Err(Curve3DToUvApproximationError::InvalidDeviation)
        );
    }
    let axis = Line::new(Point::ORIGIN, Vector::Z).unwrap();
    assert_eq!(
        curve_3d_to_uv_within(&cylinder, &axis, 1e-6, TOL),
        Err(Curve3DToUvApproximationError::Unbounded)
    );
    let wider = Circle::new(Point::ORIGIN, Vector::Z, 2.5).unwrap();
    let Err(Curve3DToUvApproximationError::CurveNotOnSurface { distance }) =
        curve_3d_to_uv_within(&cylinder, &wider, 1e-6, TOL)
    else {
        panic!("a wider circle is off the cylinder");
    };
    assert!((distance - 0.5).abs() < 1e-12, "{distance}");
    // A ruling of a cone that lingers at its apex, as the fourth power of
    // the parameter: the UV curve has no one-sided limit there to read.
    let cone = Cone::from_apex(Point::ORIGIN, Vector::Z, 0.5).unwrap();
    let start = cone.point_at(1.0, 2.0);
    let mut poles = vec![Point::ORIGIN; 5];
    poles[0] = start;
    let lingering = BSplineCurve::new(4, poles, vec![0.0, 1.0], vec![5, 5], false).unwrap();
    assert_eq!(
        curve_3d_to_uv_within(&cone, &lingering, 1e-6, TOL),
        Err(Curve3DToUvApproximationError::SingularParametrization)
    );
}

#[test]
fn a_curve_within_confusion_but_beyond_the_deviation_is_refused_at_once() {
    // A circle 3e-8 outside a cylinder: within the confusion distance,
    // where the projection snaps the distance to zero, but three times a
    // deviation of 1e-8, which no number of spans reaches. It is refused
    // with its distance before any span is built, not after splitting
    // spans up to the most a curve gets (#404).
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let outside = Circle::new(Point::ORIGIN, Vector::Z, 2.0 + 3e-8).unwrap();
    let Err(Curve3DToUvApproximationError::CurveNotOnSurface { distance }) =
        curve_3d_to_uv_within(&cylinder, &outside, 1e-8, TOL)
    else {
        panic!("a circle 3e-8 outside the cylinder is off it at a deviation of 1e-8");
    };
    assert!((distance - 3e-8).abs() < 1e-12, "{distance}");
    // A circle 3e-9 outside, within half the deviation, is mapped.
    let near = Circle::new(Point::ORIGIN, Vector::Z, 2.0 + 3e-9).unwrap();
    let approximation = approximated(&cylinder, &near, 1e-8);
    assert!(approximation.deviation() < 4e-9);
}

/// The UV curve's point at `t` on a sphere centered at the origin, its `u`
/// brought into `[0, 2π)`.
fn uv_in_period(approximation: &CurveApproximation2D, t: f64) -> Point2D {
    let uv = approximation.curve().point_at(t);
    Point2D::new(uv.x.rem_euclid(TAU), uv.y)
}

#[test]
fn a_meridian_maps_up_to_the_pole_at_its_own_u() {
    // A meridian of a sphere in the plane `y = 0`, through its south pole
    // at `π/2`: its `u` is constant, the angle of its start.
    let sphere = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    let meridian = Circle::new(Point::ORIGIN, Vector::Y, 1.0).unwrap();
    let pole = Point::new(0.0, 0.0, -1.0);
    assert!(meridian.point_at(FRAC_PI_2).distance(pole) < 1e-15);
    let ending = TrimmedCurve::new(meridian, 0.0, FRAC_PI_2).unwrap();
    let starting = TrimmedCurve::new(meridian, FRAC_PI_2, PI).unwrap();
    let across = TrimmedCurve::new(meridian, 0.0, PI).unwrap();
    for (curve, deviation) in [(ending, 1e-6), (starting, 1e-6), (across, 1e-6)] {
        let approximation = approximated(&sphere, &curve, deviation);
        let (first, last) = curve.bounds();
        let (u, _) = sphere.parameters_of(curve.point_at(first + 0.3), TOL);
        if curve != across {
            for t in [first, 0.5 * (first + last), last] {
                let uv = uv_in_period(&approximation, t);
                assert!((uv.x - u.rem_euclid(TAU)).abs() < 1e-9, "{uv:?} {u}");
            }
        }
        let at_pole = approximation.curve().point_at(FRAC_PI_2);
        assert!((at_pole.y + FRAC_PI_2).abs() < 1e-12);
        assert!(sphere.point_at(at_pole.x, at_pole.y).distance(pole) < 1e-12);
    }
}

#[test]
fn a_circle_through_a_pole_takes_the_limit_of_u_there() {
    // A small circle on a sphere through its south pole, whose tangent there
    // is the y direction: leaving the pole, `u` starts at `π/2`; reaching
    // it, `u` ends at `3π/2`.
    let sphere = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    let frame = Frame::new(
        Point::new(-0.5, 0.0, -0.5),
        Vector::new(1.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, -1.0),
    )
    .unwrap();
    let circle = Circle::from_frame(frame, FRAC_1_SQRT_2).unwrap();
    assert!(circle.point_at(0.0).distance(Point::new(0.0, 0.0, -1.0)) < 1e-15);
    let leaving = TrimmedCurve::new(circle, 0.0, PI).unwrap();
    let approximation = approximated(&sphere, &leaving, 1e-6);
    let start = uv_in_period(&approximation, 0.0);
    assert!(
        start.distance(Point2D::new(FRAC_PI_2, -FRAC_PI_2)) < 1e-9,
        "{start:?}"
    );
    let reaching = TrimmedCurve::new(circle, PI, TAU).unwrap();
    let approximation = approximated(&sphere, &reaching, 1e-6);
    let end = uv_in_period(&approximation, TAU);
    assert!(
        end.distance(Point2D::new(3.0 * FRAC_PI_2, -FRAC_PI_2)) < 1e-9,
        "{end:?}"
    );
}

#[test]
fn a_ruling_maps_up_to_the_apex_at_its_own_u() {
    // A ruling of a cone at `u = 1`, run to its apex at constant speed, and
    // as a quadratic that slows to a stop there.
    let cone = Cone::from_apex(Point::ORIGIN, Vector::Z, 0.5).unwrap();
    let start = cone.point_at(1.0, 2.0);
    let line = Line::new(start, Point::ORIGIN - start).unwrap();
    let to_apex = TrimmedCurve::new(line, 0.0, start.distance(Point::ORIGIN)).unwrap();
    let slowing = BSplineCurve::new(
        2,
        vec![start, Point::ORIGIN, Point::ORIGIN],
        vec![0.0, 1.0],
        vec![3, 3],
        false,
    )
    .unwrap();
    let curves: [&dyn ParametricCurve; 2] = [&to_apex, &slowing];
    for curve in curves {
        let approximation = approximated(&cone, curve, 1e-6);
        let (first, last) = curve.bounds();
        for t in [first, 0.5 * (first + last), last] {
            let uv = approximation.curve().point_at(t);
            assert!((uv.x - 1.0).abs() < 1e-9, "{uv:?}");
        }
        let end = approximation.curve().point_at(last);
        assert!(cone.point_at(end.x, end.y).distance(Point::ORIGIN) < 1e-12);
    }
}

/// The poles of a pipe section from an industrial model (#533): a clamped,
/// non-periodic cubic B-spline surface, `u` along the pipe and `v` around it,
/// whose first and last `v` rows coincide.
const PIPE_POLES: [[[f64; 3]; 23]; 4] = [
    [
        [0.07, 0.0, 0.068],
        [0.07, 0.00852718005974373, 0.068],
        [0.07, 0.0255795589065526, 0.0718863858726909],
        [0.07, 0.0438034386526296, 0.086432104669106],
        [0.07, 0.053857041824737203, 0.103863779044987],
        [0.07, 0.05769536613272291, 0.120675743767361],
        [0.07, 0.0564076557782359, 0.13787511551154402],
        [0.07, 0.0501060308715807, 0.153928735124044],
        [0.07, 0.0393527402169308, 0.16741242942522502],
        [0.07, 0.0274778254203539, 0.175507728103411],
        [0.07, 0.0168635826718875, 0.17967049260256202],
        [0.07, 0.00574848866946508, 0.182211070458288],
        [0.07, -0.0086228288716636, 0.182210247250795],
        [0.07, -0.025104110461860302, 0.177128749381714],
        [0.07, -0.039352228462916, 0.167411709436921],
        [0.07, -0.0501069396291628, 0.153929172334241],
        [0.07, -0.0564060278748127, 0.137874702419231],
        [0.07, -0.0576976351873385, 0.120675255781161],
        [0.07, -0.053855440692013, 0.103864020337],
        [0.07, -0.0438037821571507, 0.0864323951154371],
        [0.07, -0.0255791985010526, 0.07188630818769759],
        [0.07, -0.00852718005974374, 0.068],
        [0.07, -1.3960973510279802e-17, 0.068],
    ],
    [
        [
            0.06933481646457351,
            -2.2451857984368098e-18,
            0.06862222222222221,
        ],
        [
            0.06933481646457351,
            0.008434095832970692,
            0.06862222222222221,
        ],
        [
            0.0693337865969649,
            0.025296802944276903,
            0.07248279938581101,
        ],
        [0.0693334193758587, 0.043300755647522206, 0.0868763719601589],
        [0.06933334192816411, 0.0532316085330994, 0.104109725122075],
        [0.069333331436534, 0.0570210534917291, 0.120726626740237],
        [0.06933333521962391, 0.0557459558625591, 0.137724257617238],
        [0.06933334226864049, 0.0495168328362781, 0.153588715193135],
        [0.06933334834504651, 0.0388893167248089, 0.166913077347527],
        [0.0693333519156466, 0.027154023966612803, 0.174912592547153],
        [
            0.0693333536853713,
            0.016664800184702698,
            0.17902607642052498,
        ],
        [0.0693333547600318, 0.00568070718071601, 0.181536571856321],
        [0.06933335475047371, -0.00852115595126405, 0.181535757229477],
        [0.0693333526331599, -0.0248082189089508, 0.176514432670896],
        [0.0693333483428809, -0.0388888095651542, 0.166912367643879],
        [0.0693333423072351, -0.0495177272898527, 0.15358914920821498],
        [0.0693333351637082, -0.0557443476205368, 0.13772385138860901],
        [0.06933333167875731, -0.0570232716347712, 0.120726160180241],
        [0.0693333417902884, -0.0532300205980721, 0.10410997346760001],
        [0.069333419295005, -0.0433011422091913, 0.086876616687796],
        [
            0.0693337866084873,
            -0.025296427975297298,
            0.07248274017430541,
        ],
        [
            0.06933481646457351,
            -0.0084340958329707,
            0.06862222222222221,
        ],
        [
            0.06933481646457351,
            -1.15525014719567e-17,
            0.06862222222222221,
        ],
    ],
    [
        [
            0.0686696329291471,
            -4.49037159687363e-18,
            0.0692444444444445,
        ],
        [0.0686696329291471, 0.00834101160619767, 0.0692444444444445],
        [0.0686675731939299, 0.0250140469820012, 0.0730792128989311],
        [0.0686668387517174, 0.0427980726424148, 0.08732063925121171],
        [0.06866668385632811, 0.0526061752414616, 0.104355671199162],
        [0.06866666287306801, 0.0563467408507353, 0.120777509713114],
        [0.0686666704392479, 0.0550842559468822, 0.13757339972293098],
        [0.0686666845372809, 0.0489276348009755, 0.153248695262226],
        [0.06866669669009291, 0.0384258932326871, 0.16641372526983],
        [0.06866670383129321, 0.0268302225128716, 0.174317456990896],
        [0.0686667073707426, 0.016466017697517897, 0.178381660238487],
        [0.06866670952006361, 0.005612925691966941, 0.180862073254354],
        [0.0686667095009473, -0.00841948303086451, 0.180861267208158],
        [0.0686667052663198, -0.0245123273560413, 0.175900115960078],
        [0.0686666966857619, -0.0384253906673925, 0.166413025850836],
        [0.0686666846144702, -0.0489285149505427, 0.15324912608218802],
        [0.0686666703274164, -0.0550826673662609, 0.137573000357988],
        [0.0686666633575147, -0.056348908082204, 0.12077706457932],
        [0.0686666835805768, -0.052604600504131196, 0.104355926598199],
        [
            0.06866683859001001,
            -0.042798502261231906,
            0.0873208382601548,
        ],
        [
            0.0686675732169745,
            -0.025013657449542103,
            0.0730791721609132,
        ],
        [
            0.0686696329291471,
            -0.008341011606197681,
            0.0692444444444445,
        ],
        [
            0.0686696329291471,
            -9.14402943363357e-18,
            0.0692444444444445,
        ],
    ],
    [
        [
            0.0680044493937206,
            -6.73555739531044e-18,
            0.0698666666666667,
        ],
        [0.0680044493937206, 0.00824792737942463, 0.0698666666666667],
        [0.06800135979089479, 0.0247312910197254, 0.0736756264120512],
        [0.06800025812757611, 0.0422953896373075, 0.0877649065422646],
        [0.0680000257844922, 0.0519807419498238, 0.10460161727625],
        [0.06799999430960191, 0.055672428209741595, 0.12082839268599],
        [
            0.0680000056588718,
            0.054422556031205306,
            0.13742254182862498,
        ],
        [0.0680000268059213, 0.0483384367656728, 0.152908675331317],
        [0.0680000450351394, 0.0379624697405652, 0.16591437319213198],
        [0.0680000557469399, 0.0265064210591304, 0.173722321434638],
        [0.0680000610561139, 0.016267235210333, 0.17773724405645],
        [0.0680000642800954, 0.00554514420321786, 0.180187574652386],
        [0.068000064251421, -0.00831781011046496, 0.180186777186839],
        [
            0.0680000578994797,
            -0.024216435803131802,
            0.17528579924926002,
        ],
        [0.0680000450286429, -0.0379619717696308, 0.165913684057793],
        [0.0680000269217053, -0.0483393026112326, 0.152909102956162],
        [0.0680000054911247, -0.054420987111985, 0.137422149327366],
        [0.0679999950362721, -0.0556745445296368, 0.1208279689784],
        [0.0680000253708652, -0.051979180410190305, 0.104601879728799],
        [
            0.0680002578850151,
            -0.042295862313272405,
            0.0877650598325137,
        ],
        [0.06800135982546181, -0.0247308869237868, 0.0736756041475211],
        [0.0680044493937206, -0.00824792737942464, 0.0698666666666667],
        [
            0.0680044493937206,
            -6.73555739531044e-18,
            0.0698666666666667,
        ],
    ],
];
const PIPE_V_KNOTS: [f64; 21] = [
    0.0,
    0.07142857142857145,
    0.14285714285714274,
    0.19047619047619035,
    0.23809523809523872,
    0.2857142857142855,
    0.3333333333333339,
    0.3809523809523807,
    0.42857142857142905,
    0.45238095238095244,
    0.47619047619047583,
    0.5238095238095242,
    0.571428571428571,
    0.6190476190476194,
    0.6666666666666661,
    0.7142857142857146,
    0.7619047619047614,
    0.8095238095238098,
    0.8571428571428565,
    0.9285714285714284,
    1.0,
];
const PIPE_V_MULTIPLICITIES: [u32; 21] = [
    4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4,
];

/// The pipe section of `PIPE_POLES`: closed in `v`, not periodic.
fn pipe() -> BSplineSurface {
    let poles = PIPE_POLES
        .iter()
        .map(|row| row.iter().map(|&[x, y, z]| Point::new(x, y, z)).collect())
        .collect();
    BSplineSurface::new(
        3,
        3,
        poles,
        vec![0.0, 1.0],
        vec![4, 4],
        PIPE_V_KNOTS.to_vec(),
        PIPE_V_MULTIPLICITIES.to_vec(),
        false,
        false,
    )
    .unwrap()
}

/// The UV curve's `v` at `count + 1` evenly spaced parameters.
fn v_along(approximation: &CurveApproximation2D, count: usize) -> Vec<f64> {
    let uv_curve = approximation.curve();
    let (first, last) = uv_curve.bounds();
    (0..=count)
        .map(|k| {
            uv_curve
                .point_at(first + (last - first) * (k as f64 / count as f64))
                .y
        })
        .collect()
}

#[test]
fn a_curve_on_the_seam_of_a_closed_spline_surface_keeps_one_side() {
    // The inversion lands on either side of the seam, `v = 0` or `v = 1`,
    // both right: the UV curve must not jump between them (#533).
    let surface = pipe();
    assert!(surface.is_v_closed(TOL) && !surface.is_v_periodic());
    let [first_row, .., last_row] = PIPE_POLES;
    let point = |[x, y, z]: [f64; 3]| Point::new(x, y, z);
    // A segment along the seam: at `v = 0` or `v = 1` over its length.
    let seam = TrimmedCurve::segment(point(first_row[22]), point(last_row[22])).unwrap();
    let approximation = approximated(&surface, &seam, 1e-6);
    let along = v_along(&approximation, 50);
    assert!(
        along.iter().all(|v| v.abs() < 1e-9) || along.iter().all(|v| (v - 1.0).abs() < 1e-9),
        "{along:?}"
    );
    // The cross-section at the end of the pipe, starting and ending on the
    // seam: once around, from `v = 0` to `v = 1`.
    let section = BSplineCurve::new(
        3,
        last_row.iter().copied().map(point).collect(),
        PIPE_V_KNOTS.to_vec(),
        PIPE_V_MULTIPLICITIES.to_vec(),
        false,
    )
    .unwrap();
    let approximation = approximated(&surface, &section, 1e-6);
    let along = v_along(&approximation, 200);
    assert!(
        along[0].abs() < 1e-9 && (along[200] - 1.0).abs() < 1e-9,
        "{along:?}"
    );
    assert!(along.windows(2).all(|pair| pair[1] > pair[0]), "{along:?}");
    // The halves of the section, the first ending on the seam, the second
    // starting there: each within the domain.
    for (start, end) in [(0.5, 1.0), (0.0, 0.5)] {
        let half = TrimmedCurve::new(section.clone(), start, end).unwrap();
        let approximation = approximated(&surface, &half, 1e-6);
        let along = v_along(&approximation, 50);
        assert!(
            along.iter().all(|v| (-1e-9..=1.0 + 1e-9).contains(v)),
            "{start} to {end}: {along:?}"
        );
    }
    // Across the seam, from `v = 0.9` to `v = 0.1` at `u = 0.5`: the UV
    // curve leaves the domain by a part of one span, as on a periodic
    // surface, and its image, read back into the domain, stays on the
    // curve.
    let points: Vec<Point> = (0..=40)
        .map(|k| surface.point_at(0.5, (0.9 + 0.2 * (k as f64 / 40.0)).rem_euclid(1.0)))
        .collect();
    let across = BSplineCurve::interpolate(&points, 3, PointParametrization::Centripetal).unwrap();
    let approximation = curve_3d_to_uv_within(&surface, &across, 1e-6, TOL).unwrap();
    assert!(approximation.deviation() <= 1e-6);
    let (first, last) = across.bounds();
    for k in 0..=2000 {
        let t = first + (last - first) * (k as f64 / 2000.0);
        let uv = approximation.curve().point_at(t);
        let image = surface.point_at(uv.x, uv.y.rem_euclid(1.0));
        assert!(image.distance(across.point_at(t)) <= 1e-6, "{t}: {uv:?}");
    }
    let along = v_along(&approximation, 100);
    let (start, end) = (along[0], along[100]);
    assert!((end - start - 0.2).abs() < 1e-6, "{along:?}");
    assert!(along.windows(2).all(|pair| pair[1] > pair[0]), "{along:?}");
}

#[test]
fn an_end_within_reach_of_a_collapsed_side_takes_the_limit_from_inside() {
    // A rational patch whose `u = 1` side is one point, from an industrial
    // model, and two of its boundary curves ending within 1e-8 of that pole
    // (#534): along `v = 0` into it, and out of it along `v = 1`. Their UV
    // curves end at the corners, not at the inversion's arbitrary `v`.
    let row = |points: [[f64; 3]; 3]| points.map(|[x, y, z]| Point::new(x, y, z)).to_vec();
    let pole = [3.12305488934, -0.13320991692800002, 0.14126864258500002];
    let poles = vec![
        row([
            [3.12314494144, -0.132850197259, 0.14094424202],
            [3.1232234376299997, -0.13299286495800003, 0.140904807242],
            [3.12321200259, -0.133129622437, 0.140808695556],
        ]),
        row([
            [3.123095347, -0.132967172588, 0.141042513477],
            [3.1231394899100002, -0.133057769382, 0.140997030699],
            [3.12314110898, -0.133157817967, 0.140949999894],
        ]),
        row([
            [3.123065889, -0.133088668848, 0.141152424118],
            [3.12307743627, -0.133136743167, 0.141129061891],
            [3.12308897732, -0.133184837539, 0.141105738069],
        ]),
        row([pole; 3]),
    ];
    let weights = vec![
        vec![1.0, 0.948183277687, 1.0],
        vec![1.0, 0.982061040074, 1.0],
        vec![1.0, 0.999980969953, 1.0],
        vec![1.0, 1.0, 1.0],
    ];
    let surface = BSplineSurface::new_rational(
        3,
        2,
        poles,
        weights,
        vec![0.0, 1.0],
        vec![4, 4],
        vec![0.0, 1.0],
        vec![3, 3],
        false,
        false,
    )
    .unwrap();
    let cubic = |points: [[f64; 3]; 4]| {
        BSplineCurve::new(
            3,
            points.map(|[x, y, z]| Point::new(x, y, z)).to_vec(),
            vec![0.0, 1.0],
            vec![4, 4],
            false,
        )
        .unwrap()
    };
    let into_pole = cubic([
        [3.12305613444, -0.133196966081, 0.14125625389000002],
        [3.1230556959599998, -0.133201283201, 0.141260375299],
        [3.12305528095, -0.13320560022199998, 0.141264504945],
        pole,
    ]);
    let out_of_pole = cubic([
        pole,
        [3.12308897732, -0.133184837539, 0.141105738069],
        [3.12314110898, -0.133157817967, 0.140949999894],
        [3.12321200259, -0.133129622437, 0.140808695556],
    ]);
    for (curve, corner, constant_v) in [
        (&into_pole, (1.0, Point2D::new(1.0, 0.0)), 0.0),
        (&out_of_pole, (0.0, Point2D::new(1.0, 1.0)), 1.0),
    ] {
        let approximation = approximated(&surface, curve, 1e-7);
        let (t, expected) = corner;
        let found = approximation.curve().point_at(t);
        assert!(found.distance(expected) < 1e-6, "{found:?}");
        let along = v_along(&approximation, 64);
        assert!(
            along.iter().all(|v| (v - constant_v).abs() < 1e-6),
            "{along:?}"
        );
    }
}

#[test]
fn a_generator_ending_beside_the_apex_of_a_spline_cone_maps_at_its_own_v() {
    // A half cone as a rational B-spline, its apex a collapsed row of
    // poles, and generators ending 3e-8 beside the apex: at constant `v`
    // (#534).
    let w = FRAC_1_SQRT_2;
    let arc = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)];
    let apex = Point::new(0.0, 0.0, 1.0);
    let weights = vec![1.0, w, 1.0, w, 1.0];
    let surface = BSplineSurface::new_rational(
        1,
        2,
        vec![
            arc.iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect(),
            vec![apex; 5],
        ],
        vec![weights.clone(), weights],
        vec![0.0, 1.0],
        vec![2, 2],
        vec![0.0, 0.5, 1.0],
        vec![3, 2, 3],
        false,
        false,
    )
    .unwrap();
    for v in [0.2, 0.7] {
        for end in [apex, Point::new(3e-8, 0.0, 1.0)] {
            let generator = TrimmedCurve::segment(surface.point_at(0.0, v), end).unwrap();
            let approximation = approximated(&surface, &generator, 1e-6);
            let along = v_along(&approximation, 64);
            assert!(
                along.iter().all(|found| (found - v).abs() < 1e-6),
                "{along:?}"
            );
        }
    }
}

#[test]
fn an_iso_line_into_a_collapsed_bspline_side_maps_for_every_deviation() {
    // A bicubic patch whose row of poles at `u = 0` is one point, as at a
    // cone's apex. The iso line `v = 0.3` runs from the far side into the
    // apex at a steady speed (#553). It must map at every deviation, tight
    // or loose; an earlier reach test took the whole line for collapsed
    // once the deviation reached the line's length.
    let apex = Point::new(0.0, 0.0, 10.0);
    let radii: [(f64, i32); 3] = [(1.0, 1), (2.2, 2), (3.0, 3)];
    let angles: [f64; 4] = [0.0, 0.5, 1.0, 1.5];
    let net: Vec<Vec<Point>> = std::iter::once(vec![apex; 4])
        .chain(radii.iter().map(|&(r, ring)| {
            angles
                .iter()
                .map(|&a| {
                    Point::new(
                        r * a.cos(),
                        r * a.sin(),
                        10.0 - 3.0 * ring as f64 + 0.3 * (3.0 * a).sin(),
                    )
                })
                .collect()
        }))
        .collect();
    let surface = BSplineSurface::new(
        3,
        3,
        net.clone(),
        vec![0.0, 1.0],
        vec![4, 4],
        vec![0.0, 1.0],
        vec![4, 4],
        false,
        false,
    )
    .unwrap();
    let v: f64 = 0.3;
    let weights: Vec<f64> = (0..4)
        .map(|j| {
            let c = [1.0, 3.0, 3.0, 1.0][j];
            c * v.powi(j as i32) * (1.0 - v).powi(3 - j as i32)
        })
        .collect();
    let iso_poles: Vec<Point> = (0..4)
        .rev()
        .map(|i| {
            (0..4).fold(Point::ORIGIN, |sum, j| {
                sum + weights[j] * (net[i][j] - Point::ORIGIN)
            })
        })
        .collect();
    let iso = BSplineCurve::new(3, iso_poles, vec![0.0, 1.0], vec![4, 4], false).unwrap();
    let tight = Tolerance {
        confusion: 1e-13,
        ..Tolerance::DEFAULT
    };
    for max_deviation in [1e-6, 1e-3, 1.0, 8.0, 36.0, 40.0, 56.0, 72.0, 76.0, 100.0] {
        let approximation = curve_3d_to_uv_within(&surface, &iso, max_deviation, tight)
            .unwrap_or_else(|error| panic!("max_deviation {max_deviation}: {error:?}"));
        assert!(approximation.deviation() <= max_deviation);
        let uv_curve = approximation.curve();
        let (first, last) = (uv_curve.point_at(0.0), uv_curve.point_at(1.0));
        assert!(
            first.distance(Point2D::new(1.0, v)) < 1e-9,
            "max_deviation {max_deviation}: start {first:?}"
        );
        assert!(
            last.distance(Point2D::new(0.0, v)) < 1e-9,
            "max_deviation {max_deviation}: end {last:?}"
        );
        for k in 0..=32 {
            let t = k as f64 / 32.0;
            let uv = uv_curve.point_at(t);
            assert!(
                uv.distance(Point2D::new(1.0 - t, v)) < 1e-8,
                "max_deviation {max_deviation} at {t}: {uv:?}"
            );
        }
    }
}

#[test]
fn a_curve_starting_beside_an_apex_or_a_pole_maps_as_from_it() {
    // A cone's generator and a circle on a sphere starting a little off
    // the apex or the pole, within the confusion distance or a share of
    // the deviation: mapped as if they started on it, about as closely
    // (#534).
    let cone = Cone::from_apex(Point::ORIGIN, Vector::new(0.2, -0.3, 1.0), PI / 3.0).unwrap();
    let end = cone.point_at(PI, 3.666);
    let direction = Vector::new(0.6, 0.3, -0.5).normalized().unwrap();
    for offset in [0.0, 1e-13, 3e-12, 1e-10, 1e-8] {
        let generator = TrimmedCurve::segment(Point::ORIGIN + offset * direction, end).unwrap();
        let approximation = approximated(&cone, &generator, 5e-4);
        assert!(
            approximation.deviation() < 1e-6,
            "{offset}: {approximation:?}"
        );
    }
    let radius = 0.3;
    let sphere = Sphere::new(Point::ORIGIN, radius).unwrap();
    let pole = Point::new(0.0, 0.0, radius);
    let equator = Point::new(radius, 0.0, 0.0);
    let middle = Point::new(radius * FRAC_1_SQRT_2, 0.0, radius * FRAC_1_SQRT_2);
    let side = Vector::new(-0.4, 0.9, 0.0);
    for offset in [0.0, 1e-12, 1e-10, 1.45e-8, 1e-6] {
        let start = Point::ORIGIN
            + radius
                * ((pole + offset * side) - Point::ORIGIN)
                    .normalized()
                    .unwrap();
        let circle = Circle::from_three_points(start, middle, equator, TOL).unwrap();
        let first = circle.parameter_of(start, TOL);
        let mut last = circle.parameter_of(equator, TOL);
        if last < first {
            last += TAU;
        }
        let arc = TrimmedCurve::new(circle, first, last).unwrap();
        let approximation = approximated(&sphere, &arc, 5e-4);
        assert!(
            approximation.deviation() < 1e-6 + 2.0 * offset,
            "{offset}: {approximation:?}"
        );
    }
}

#[test]
fn a_loop_from_a_pole_back_to_it_reads_both_ends_on_the_pole() {
    // A circle through a sphere's south pole, from just past the pole round
    // to just before it: its ends are as close as the gap, but the loop is
    // the circle's size. The reach toward the pole is capped by the
    // curve's extent, not by the distance between its ends, so both ends
    // are still read on the pole and the deviation stays that of the
    // closed loop (#553's cap).
    let sphere = Sphere::new(Point::ORIGIN, 1.0).unwrap();
    let frame = Frame::new(
        Point::new(-0.5, 0.0, -0.5),
        Vector::new(1.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, -1.0),
    )
    .unwrap();
    let circle = Circle::from_frame(frame, FRAC_1_SQRT_2).unwrap();
    for gap in [1e-9, 1e-7, 1e-6, 1e-5, 3e-5] {
        let pole_loop = TrimmedCurve::new(circle, gap, TAU - gap).unwrap();
        let approximation = approximated(&sphere, &pole_loop, 5e-4);
        assert!(approximation.deviation() < 1e-4, "{gap}: {approximation:?}");
        for parameter in [gap, TAU - gap] {
            let uv = uv_in_period(&approximation, parameter);
            assert!((uv.y + FRAC_PI_2).abs() < 1e-8, "{gap}: {uv:?}");
        }
    }
}

#[test]
fn an_ellipse_around_a_full_turn_patch_maps_as_on_its_basis() {
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let ellipse = Ellipse::new(
        Point::ORIGIN,
        Vector::new(0.0, 1.0, 1.0),
        Vector::new(0.0, 1.0, -1.0),
        2.0 * 2f64.sqrt(),
        2.0,
    )
    .unwrap();
    let patch = cylinder.trimmed((0.0, TAU), (-5.0, 5.0)).unwrap();
    approximated(&patch, &ellipse, 1e-4);
}

#[test]
fn test_a_curve_nearly_the_asked_deviation_off_its_surface_is_mapped_in_few_spans() {
    // A slanted cut of a cylinder, moved off it by 0.6 to 0.9 of the asked
    // deviation: more than the half a span is held to while splitting helps.
    let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
    let normal = Vector::new(0.0, 1.0, 1.0);
    let major_axis = Vector::new(0.0, 1.0, -1.0);
    for off in [6e-9, 9e-9] {
        let (major, minor) = ((2.0 + off) * 2f64.sqrt(), 2.0 + off);
        let ellipse = Ellipse::new(Point::ORIGIN, normal, major_axis, major, minor).unwrap();
        let mapped = curve_3d_to_uv_within(&cylinder, &ellipse, 1e-8, Tolerance::DEFAULT).unwrap();
        assert!(
            mapped.deviation() <= 1e-8,
            "{off:e}: {}",
            mapped.deviation()
        );
        let pole_count = mapped.curve().poles().len();
        assert!(pole_count < 1000, "{off:e}: {pole_count} poles");
    }
}
