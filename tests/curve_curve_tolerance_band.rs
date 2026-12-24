//! Curve–curve intersections of trimmed curves that come within a few
//! confusions of each other (#524, #541): every answer must stay within
//! confusion of both curves, and a stretch where they stay within
//! confusion of each other inside both ranges must be answered, by an
//! overlap or a hit joined to it. The cases are rows of a sweep checked at
//! 60 digits; each test states the true stretch or contact.

use geomcore::prelude::*;
use geomcore::{
    Circle, Circle2D, Ellipse, Ellipse2D, Frame, Frame2D, GenericCurveCurveIntersection, Hyperbola,
    Line, Line2D, Parabola, Point, Point2D, TierPoint, Tolerance, TrimmedCurve, TrimmedCurve2D,
    Vector, Vector2D,
};

fn tolerance(confusion: f64) -> Tolerance {
    Tolerance {
        confusion,
        ..Tolerance::DEFAULT
    }
}

fn segment(origin: [f64; 3], direction: [f64; 3], (low, high): (f64, f64)) -> TrimmedCurve {
    let [x, y, z] = origin;
    let [u, v, w] = direction;
    let line = Line::new(Point::new(x, y, z), Vector::new(u, v, w)).unwrap();
    TrimmedCurve::new(line.into(), low, high).unwrap()
}

fn segment_2d(origin: [f64; 2], direction: [f64; 2], (low, high): (f64, f64)) -> TrimmedCurve2D {
    let line = Line2D::new(
        Point2D::new(origin[0], origin[1]),
        Vector2D::new(direction[0], direction[1]),
    )
    .unwrap();
    TrimmedCurve2D::new(line.into(), low, high).unwrap()
}

fn frame(origin: [f64; 3], x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> Frame {
    let point = |p: [f64; 3]| Point::new(p[0], p[1], p[2]);
    let vector = |v: [f64; 3]| Vector::new(v[0], v[1], v[2]);
    Frame::from_axes(point(origin), vector(x), vector(y), vector(z)).unwrap()
}

fn frame_2d(origin: [f64; 2], x: [f64; 2], y: [f64; 2]) -> Frame2D {
    Frame2D::new(
        Point2D::new(origin[0], origin[1]),
        Vector2D::new(x[0], x[1]),
        Vector2D::new(y[0], y[1]),
    )
    .unwrap()
}

/// Checks that every hit lies within confusion of both curves at its two
/// parameters, and every overlap within confusion of the second curve at
/// its ends and at points along it, and returns the result.
macro_rules! checked {
    ($first:expr, $second:expr, $tol:expr) => {{
        let (first, second, tol) = (&$first, &$second, $tol);
        let result = first.intersect(second, tol);
        assert!(result.is_complete(), "{result:?}");
        let slack = 1.0 + 1e-6;
        for hit in result.hits() {
            let at_first = first.point_at(hit.first_parameter);
            let at_second = second.point_at(hit.second_parameter);
            let on_first = at_first.distance(hit.point);
            let on_second = at_second.distance(hit.point);
            assert!(
                on_first <= slack * tol.confusion && on_second <= slack * tol.confusion,
                "hit {hit:?} lies {on_first:e} from the first curve and {on_second:e} from the second"
            );
            let gap = at_first.distance(at_second);
            assert!(
                gap <= slack * tol.confusion,
                "hit {hit:?} leaves a gap of {gap:e} between the curves"
            );
        }
        for overlap in result.overlaps() {
            let (low, high) = overlap.first_range;
            for k in 0..=64 {
                let s = low + (high - low) * f64::from(k) / 64.0;
                let gap = second.project_point(first.point_at(s), tol).distance;
                assert!(
                    gap <= slack * tol.confusion,
                    "overlap {overlap:?} strays {gap:e} from the second curve at {s}"
                );
            }
        }
        result
    }};
}

/// The one overlap of `result`, on the first curve.
fn only_overlap<P: TierPoint>(result: &GenericCurveCurveIntersection<P>) -> (f64, f64) {
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    overlap.first_range
}

// #541: nearly parallel segments.

#[test]
fn test_segments_a_few_nanoradians_apart_overlap_where_they_stay_within_confusion() {
    // Within tol from the range start -2.50501 to -1.40938; the carriers
    // pass within 0.278 tol at -3.0542, outside the first range.
    let first = segment(
        [-13.164341563268323, 27.18382701259182, 23.258323981817995],
        [
            -0.7619734829383016,
            -0.5232808854314549,
            -0.38154098893951927,
        ],
        (-2.5050104837661906, 1.003468622626127),
    );
    let second = segment(
        [-13.164341430867939, 27.183826892954425, 23.258323945205866],
        [0.7619734452178535, 0.5232809238426774, 0.38154101159008963],
        (0.13873061213135163, 3.180398588996206),
    );
    let result = checked!(first, second, tolerance(1e-7));
    let (low, high) = only_overlap(&result);
    assert_eq!(low, -2.5050104837661906);
    assert!((high - -1.409377).abs() < 1e-5, "{high}");
    assert!(!result.overlaps()[0].same_direction);
}

#[test]
fn test_segments_a_few_nanoradians_apart_overlap_over_the_whole_stretch_they_face() {
    // Within 0.69-0.73 tol over the whole stretch where they face each
    // other, -0.92590 (range start) to 0.98219; the carriers pass nearest
    // at 21.700, outside both ranges.
    let first = segment(
        [3.0523047719538208, -15.346569160289292, -1.5604165548754194],
        [-0.2082173395684308, 0.4194710677511256, -0.8835663884636941],
        (-0.9258957668586176, 2.609644604090441),
    );
    let second = segment(
        [3.05230470590638, -15.346569038721555, -1.5604166641364898],
        [0.20821734015342644, -0.4194710655631502, 0.8835663893645727],
        (-0.9821924995387633, 2.3996297870801326),
    );
    let (low, high) = only_overlap(&checked!(first, second, tolerance(1e-7)));
    assert_eq!(low, -0.9258957668586176);
    assert!((high - 0.98219).abs() < 1e-4, "{high}");
}

#[test]
fn test_2d_segments_a_few_nanoradians_apart_overlap_where_they_stay_within_confusion() {
    // Within 0.066-0.168 tol from 191.99 to the range end 2539.15; the
    // lines cross at -1322.30, outside the second range.
    let first = segment_2d(
        [35402.313494182905, 21618.43839554757],
        [0.9813151203663445, -0.19240747007428488],
        (-2234.050205230798, 2539.1545606748214),
    );
    let second = segment_2d(
        [35402.313472329144, 21618.438405696346],
        [-0.9813151212036562, 0.19240746580383436],
        (-2970.5938854675423, -191.98705654141034),
    );
    let (low, high) = only_overlap(&checked!(first, second, tolerance(1e-4)));
    assert!((low - 191.98705).abs() < 1e-3, "{low}");
    assert_eq!(high, 2539.1545606748214);
}

#[test]
fn test_2d_lines_crossing_outside_both_ranges_overlap_where_they_stay_within_confusion() {
    // #524: lines 5.06e-8 rad apart, within tol over -0.5441 to 0.3150,
    // crossing at -1.7328, outside both ranges.
    let first = segment_2d(
        [37.0872940557128, 33.53577576826848],
        [0.9998843661015633, -0.01520705184035023],
        (-0.6638990060480494, 2.002668162601115),
    );
    let second = segment_2d(
        [37.087294077320806, 33.53577585202849],
        [0.9998843668702248, -0.015207001299722744],
        (-0.5441160211127436, 0.32748659703195604),
    );
    let (low, high) = only_overlap(&checked!(first, second, tolerance(1e-7)));
    assert!((low - -0.5441).abs() < 1e-3, "{low}");
    assert!((high - 0.3150).abs() < 1e-3, "{high}");
}

#[test]
fn test_segments_crossing_at_an_angle_still_meet_at_a_point() {
    let first = segment([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], (-1.0, 1.0));
    let second = segment([0.0, -0.5, 0.0], [1e-3, 1.0, 0.0], (0.0, 1.0));
    let result = checked!(first, second, Tolerance::DEFAULT);
    assert!(result.overlaps().is_empty());
    assert_eq!(result.hits().len(), 1);
}

#[test]
fn test_segments_crossing_at_a_shallow_angle_beyond_a_range_meet_where_they_stay_within_confusion()
{
    // Carriers crossing at 1e-6 rad at x = 1.05, past the first segment's
    // end at 1: within 1e-7 from x = 0.95 to the end.
    let first = segment([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], (-1.0, 1.0));
    let second = segment([1.05, 0.0, 0.0], [1.0, 1e-6, 0.0], (-2.0, 2.0));
    let (low, high) = only_overlap(&checked!(first, second, Tolerance::DEFAULT));
    assert!((low - 0.95).abs() < 1e-6, "{low}");
    assert_eq!(high, 1.0);
}

#[test]
fn test_parallel_segments_meeting_only_beyond_their_ranges_do_not_meet() {
    let first = segment([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], (0.0, 1.0));
    let second = segment([3.0, 5e-8, 0.0], [1.0, 1e-9, 0.0], (0.0, 1.0));
    let result = checked!(first, second, Tolerance::DEFAULT);
    assert!(
        result.hits().is_empty() && result.overlaps().is_empty(),
        "{result:?}"
    );
}

// #524: contacts the closed forms merge at the section's critical point.

/// Whether `result` has a hit within `window` of `parameter` on the first
/// curve.
fn has_hit_near<P: TierPoint>(
    result: &GenericCurveCurveIntersection<P>,
    parameter: f64,
    window: f64,
) -> bool {
    result
        .hits()
        .iter()
        .any(|hit| (hit.first_parameter - parameter).abs() <= window)
}

#[test]
fn test_a_line_touching_an_ellipse_inside_its_range_end_meets_it() {
    // Within 0.370 tol at -2.53e-5 on the line. The ellipse's nearest
    // point, at 5.4356242, is 251 tol inside its range end 5.4356815.
    let line = segment(
        [-46.30857811800227, -37.020014105645345, 37.001059450424606],
        [-0.1577249194584134, 0.6591772815421966, 0.7352606077306716],
        (-1.0143301069168067, 2.853331314857103),
    );
    let ellipse = Ellipse::from_frame(
        frame(
            [-46.03967436930726, -37.29358930665586, 36.89550977117324],
            [-0.414492905813267, 0.716634629428746, 0.5609192802302289],
            [0.757573460851222, -0.06981384565646348, 0.6490057614294018],
            [0.5042599353948083, 0.6939458443266155, -0.5139660326300216],
        ),
        0.554073068482808,
        0.2058499050737601,
    )
    .unwrap();
    let ellipse: TrimmedCurve =
        TrimmedCurve::new(ellipse.into(), 2.0684816226635045, 5.435681498351347).unwrap();
    let result = checked!(line, ellipse, tolerance(1e-7));
    assert!(has_hit_near(&result, -2.53e-5, 1e-3), "{result:?}");
}

#[test]
fn test_a_2d_crossing_inside_a_range_end_is_kept() {
    // The circle and the ellipse cross at 1.3369654 on the circle; on the
    // ellipse, the crossing is 2,556 tol inside its range end 6.0570289.
    let circle = Circle2D::from_frame(
        frame_2d(
            [18321.990009934416, -21472.83568147893],
            [-0.644006180864974, -0.765020286664158],
            [0.7650202866641581, -0.644006180864974],
        ),
        1914.5208628008174,
    )
    .unwrap();
    let ellipse = Ellipse2D::from_frame(
        frame_2d(
            [18798.995469803096, -22653.968992981827],
            [0.919260425267303, -0.39364993399894954],
            [0.39364993399894954, 0.919260425267303],
        ),
        769.1416051998133,
        302.8632626043505,
    )
    .unwrap();
    let circle: TrimmedCurve2D =
        TrimmedCurve2D::new(circle.into(), 0.30788553514114425, 1.697207121546798).unwrap();
    let ellipse: TrimmedCurve2D =
        TrimmedCurve2D::new(ellipse.into(), 0.7944520318977721, 6.057028943769641).unwrap();
    let result = checked!(circle, ellipse, tolerance(1e-4));
    assert!(has_hit_near(&result, 1.3369654, 1e-3), "{result:?}");
}

#[test]
fn test_a_2d_line_grazing_an_ellipse_just_past_its_range_end_meets_it_at_that_end() {
    // The line grazes the ellipse 2.5 tol past the ellipse's range start
    // 3.6736156; at that end they are still within tol of each other, and
    // the hit is read there.
    let line = segment_2d(
        [-44275.2332220527, -41656.81014543647],
        [-0.25410019465028766, -0.9671779004292261],
        (-1184.6081216363045, 1379.6763159642871),
    );
    let ellipse = Ellipse2D::from_frame(
        frame_2d(
            [-44010.10146210398, -42242.19921097003],
            [0.23738810114382394, -0.9714148904743686],
            [0.9714148904743686, 0.23738810114382394],
        ),
        732.8930480394358,
        233.77449744267497,
    )
    .unwrap();
    let ellipse: TrimmedCurve2D =
        TrimmedCurve2D::new(ellipse.into(), 3.673615560539716, 6.034925755302261).unwrap();
    let result = checked!(line, ellipse, tolerance(1e-4));
    let [hit] = result.hits() else {
        panic!("expected one hit, got {result:?}");
    };
    let past_start = hit.second_parameter - 3.673615560539716;
    assert!((0.0..=1e-6).contains(&past_start), "{hit:?}");
    assert!(hit.first_parameter.abs() <= 1e-3, "{hit:?}");
}

#[test]
fn test_2d_circles_crossing_twice_at_a_range_end_keep_the_crossing_inside() {
    // The circles cross at 3.6053323 and 3.6054828; on the second circle
    // the first crossing falls 863 tol of arc inside its range end.
    let first = Circle2D::from_frame(
        frame_2d(
            [-50.738226193272325, -37.528346496479266],
            [-0.9111286125578895, 0.41212213162888456],
            [-0.41212213162888456, -0.9111286125578895],
        ),
        1.1507177527646901,
    )
    .unwrap();
    let second = Circle2D::from_frame(
        frame_2d(
            [-49.848434074688775, -37.493597633479524],
            [0.6996178475770528, -0.714517226770392],
            [0.714517226770392, 0.6996178475770528],
        ),
        0.26024738384490337,
    )
    .unwrap();
    let first: TrimmedCurve2D =
        TrimmedCurve2D::new(first.into(), 1.1129551384785579, 6.316423169128897).unwrap();
    let second: TrimmedCurve2D =
        TrimmedCurve2D::new(second.into(), -2.0002963944201877, 0.8349658511394809).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(has_hit_near(&result, 3.6053323, 2e-4), "{result:?}");
}

#[test]
fn test_a_near_tangent_circle_and_parabola_crossing_twice_meet_twice() {
    // Coplanar; they cross at 3.8733060 and 3.8736629 and part by up to
    // 1.50 tol between.
    let circle = Circle::from_frame(
        frame(
            [14932.78318544841, -45951.529466540036, -22491.43456667653],
            [-0.289275346460609, 0.7741578592366507, 0.5630269824015726],
            [0.2967500486526667, 0.6317220661598664, -0.7161470796919788],
            [
                -0.9100874587393974,
                -0.04008541017421974,
                -0.4124730019485275,
            ],
        ),
        1439.6595197948495,
    )
    .unwrap();
    let parabola = Parabola::from_frame(
        frame(
            [14919.481759072243, -47403.67355539187, -22320.962190472947],
            [0.1937170786892903, -0.92102597202531, -0.3379124920433104],
            [-0.3663529867072913, -0.387432986135664, 0.8459794148705096],
            [
                -0.9100874587393977,
                -0.04008541017421971,
                -0.41247300194852754,
            ],
        ),
        95.3995964946682,
    )
    .unwrap();
    let circle: TrimmedCurve =
        TrimmedCurve::new(circle.into(), 2.800693238083905, 4.780842353704935).unwrap();
    let parabola: TrimmedCurve =
        TrimmedCurve::new(parabola.into(), -671.2320008565314, 510.82683759688496).unwrap();
    let result = checked!(circle, parabola, tolerance(1e-4));
    assert_eq!(result.hits().len(), 2, "{result:?}");
    assert!(has_hit_near(&result, 3.8733060, 1e-6), "{result:?}");
    assert!(has_hit_near(&result, 3.8736629, 1e-6), "{result:?}");
}

#[test]
fn test_a_merged_contact_is_read_where_the_curves_come_nearest() {
    // Within 0.526 tol at 0.6162219 on the circle; the ellipse's nearest
    // point, at 3.5109474, is 3,587 tol inside its range start. The merged
    // vertex, at 0.6160073, lies 1.093 tol from the ellipse.
    let circle = Circle::from_frame(
        frame(
            [28801.553942178896, -49190.666066818245, 33737.20397226287],
            [0.3738484326318398, -0.6008546608957689, 0.7065486719954593],
            [0.7447873572193409, 0.648475812015787, 0.15738778147205676],
            [-0.5527469058664615, 0.4673893427436021, 0.6899406208832445],
        ),
        1671.081130008059,
    )
    .unwrap();
    let ellipse = Ellipse::from_frame(
        frame(
            [29290.416130754402, -48652.41139262708, 33764.22442956684],
            [-0.3511848987752113, 0.6201649283317394, -0.7014731844764511],
            [
                -0.7557380663479231,
                -0.6300338593734404,
                -0.17865416624224026,
            ],
            [-0.5527469058664614, 0.46738934274360217, 0.6899406208832444],
        ),
        1583.9154747022285,
        812.0417891103112,
    )
    .unwrap();
    let circle: TrimmedCurve =
        TrimmedCurve::new(circle.into(), 0.0, std::f64::consts::TAU).unwrap();
    let ellipse: TrimmedCurve =
        TrimmedCurve::new(ellipse.into(), 3.5105694354530206, 3.940104961127157).unwrap();
    let result = checked!(circle, ellipse, tolerance(1e-4));
    assert!(has_hit_near(&result, 0.6162219, 1e-5), "{result:?}");
}

#[test]
fn test_a_line_near_tangent_to_a_parabola_meets_it_within_confusion_of_both() {
    // The line is within tol of the parabola over -0.001493 to 0.001494;
    // the merged root's second parameter put the parabola's point 2.885
    // tol from the hit.
    let line = segment(
        [12.577205867542197, -42.02944231735761, -14.070547865626146],
        [0.2254672598254861, -0.6319093337883247, 0.7415221565253343],
        (-0.5799514112817747, 2.3214559237217465),
    );
    let x = [0.3418475400514303, -0.7766046566731724, 0.5291743253355458];
    let y = [-0.36803350630991793, 0.4074855850574223, 0.8357672141234291];
    let z = [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ];
    let parabola = Parabola::from_frame(
        frame(
            [12.475583168189328, -41.60028851788324, -14.878079823732532],
            x,
            y,
            z,
        ),
        0.06727577384961342,
    )
    .unwrap();
    let parabola: TrimmedCurve =
        TrimmedCurve::new(parabola.into(), -1.0702963397353409, 3.251975601450033).unwrap();
    let result = checked!(line, parabola, tolerance(1e-7));
    assert!(has_hit_near(&result, 0.0, 1.5e-3), "{result:?}");
}

// #524: conics in different planes that pass within confusion.

#[test]
fn test_an_ellipse_and_a_parabola_in_different_planes_meet_where_they_pass_within_confusion() {
    // Within 0.757 tol at 0.7041932 and again at 0.7053994 on the
    // ellipse, both far inside the ranges; the ellipse pierces the
    // parabola's plane more than tol from the parabola.
    let ellipse = Ellipse::from_frame(
        frame(
            [0.13565784328687613, 0.2512806089354491, -0.134985454349152],
            [
                -0.030278882172057233,
                0.5170518378747453,
                0.8554183691298423,
            ],
            [
                0.9286639708387869,
                0.33107713556777635,
                -0.16724580583731533,
            ],
            [
                -0.36968421464859363,
                0.7893322033558396,
                -0.4901920584679726,
            ],
        ),
        0.00599602894409946,
        0.004483332212056746,
    )
    .unwrap();
    let parabola = Parabola::from_frame(
        frame(
            [
                0.13681697544954294,
                0.2554737405600606,
                -0.12978363117170094,
            ],
            [0.4718321762461391, 0.8199236940991195, -0.32419058177819676],
            [0.4865058080041674, -0.5487633447851988, -0.679831516037888],
            [
                -0.7353138759992527,
                0.16304578275752604,
                -0.6578218425135647,
            ],
        ),
        0.002674431760352262,
    )
    .unwrap();
    let ellipse: TrimmedCurve =
        TrimmedCurve::new(ellipse.into(), 0.06617194886670752, 2.635697971018234).unwrap();
    let parabola: TrimmedCurve =
        TrimmedCurve::new(parabola.into(), -0.02355818493279936, 0.013083594698302508).unwrap();
    let result = checked!(ellipse, parabola, tolerance(1e-9));
    assert!(has_hit_near(&result, 0.7041932, 2e-4), "{result:?}");
    assert!(has_hit_near(&result, 0.7053994, 2e-4), "{result:?}");
}

#[test]
fn test_an_ellipse_and_a_hyperbola_in_different_planes_meet_where_they_pass_within_confusion() {
    // Within 0.539 tol at 4.7795271 on the ellipse.
    let ellipse = Ellipse::from_frame(
        frame(
            [
                -0.3252702183428453,
                0.30406768436670245,
                -0.48105418513772863,
            ],
            [
                0.9622616325875724,
                -0.21606967819334497,
                -0.1654280647753714,
            ],
            [0.2717509930829418, 0.7310858911925769, 0.625831301116835],
            [
                -0.014281043671071192,
                -0.6471686904235867,
                0.7622130528448626,
            ],
        ),
        0.007578624188627616,
        0.00328309306705593,
    )
    .unwrap();
    let hyperbola = Hyperbola::from_frame(
        frame(
            [
                -0.32059208691185953,
                0.29081500629948015,
                -0.48382034301606874,
            ],
            [-0.40412165630990365, 0.91336709027133, 0.0494595320501972],
            [0.9018685701513912, 0.4068943752666856, -0.1451552601507054],
            [
                -0.15270484299597534,
                -0.014054386703729764,
                -0.9881719006022975,
            ],
        ),
        0.011794254209096423,
        0.0022211851677959296,
    )
    .unwrap();
    let ellipse: TrimmedCurve =
        TrimmedCurve::new(ellipse.into(), 2.812910100618455, 9.09609540779804).unwrap();
    let hyperbola: TrimmedCurve =
        TrimmedCurve::new(hyperbola.into(), -0.9066836592302854, 1.1540799959335957).unwrap();
    let result = checked!(ellipse, hyperbola, tolerance(1e-9));
    assert!(has_hit_near(&result, 4.7795271, 1e-3), "{result:?}");
}

#[test]
fn test_a_line_passing_within_confusion_of_a_circle_it_does_not_pierce_meets_it() {
    // The line pierces the circle's plane more than tol from the circle,
    // and passes within 0.869 tol of it at -0.171 on the line.
    let line = segment(
        [-6373.982267407527, 30563.86093553098, 16234.322338747177],
        [-0.606418608900175, -0.23149364159291633, 0.7607017580376867],
        (-1777.6531851035804, 1530.6839082902995),
    );
    let circle = Circle::from_frame(
        frame(
            [-6288.756092393129, 30716.958393496505, 16348.853198754543],
            [0.332323723453852, -0.15288861122789932, -0.9306911493006539],
            [
                -0.6504331088875772,
                -0.7517366134151713,
                -0.10876044737831222,
            ],
            [-0.683006378954552, 0.6414960144910441, -0.3492637251411853],
        ),
        209.3315066992443,
    )
    .unwrap();
    let circle: TrimmedCurve =
        TrimmedCurve::new(circle.into(), 1.2319629863095218, 7.5151482934891085).unwrap();
    let result = checked!(line, circle, tolerance(1e-4));
    assert!(has_hit_near(&result, -0.171, 0.03), "{result:?}");
}

#[test]
fn test_a_line_running_near_an_ellipse_plane_meets_the_ellipse_where_it_passes_within_confusion() {
    // Within 0.529 tol at -3.6e-6 on the line, the curves within tol of
    // each other from -0.711 to 0.970.
    let line = segment(
        [31634.08484591929, 45813.514646641524, 35403.664372252024],
        [-0.13510629854577402, 0.928102016507272, -0.3469480293190839],
        (-615.789321574149, 2744.45578479101),
    );
    let ellipse = Ellipse::from_frame(
        frame(
            [32009.93151051855, 46899.584032579834, 34467.553068863235],
            [-0.4236892676777493, -0.5773529029316583, 0.6979620547931527],
            [
                0.6635285165605167,
                -0.7223595160301631,
                -0.19474762466245643,
            ],
            [0.6166176385457142, 0.38060524835721327, 0.6891460895610244],
        ),
        1586.8251469084908,
        838.94693210087,
    )
    .unwrap();
    let ellipse: TrimmedCurve =
        TrimmedCurve::new(ellipse.into(), 0.4340814919231396, 2.1602487477854826).unwrap();
    let result = checked!(line, ellipse, tolerance(1e-4));
    assert!(has_hit_near(&result, 0.0, 0.97), "{result:?}");
}

#[test]
fn test_circles_touching_inside_near_a_range_start_meet_where_they_come_nearest() {
    // Coplanar circles, the smaller inside; within 0.537 tol at 6.1815780
    // on the first, 2,214 tol inside the second's range start.
    let first = Circle::from_frame(
        frame(
            [16.068431860194227, -2.3446940824315314, 5.619139408117367],
            [
                -0.8392648072240734,
                -0.4954942264991977,
                0.22387508762946517,
            ],
            [0.5281989759392404, -0.6452987067762446, 0.5519016405571233],
            [-0.12899777196477777, 0.5814422159930152, 0.803296037765191],
        ),
        0.266816721778496,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), 0.54729630255548, 6.830481609735067).unwrap();
    let second = Circle::from_frame(
        frame(
            [16.981194199276075, -1.9063130857081751, 5.4484067642042096],
            [-0.8325358228387404, -0.5035940228901026, 0.2308184650316876],
            [0.538742683029983, -0.6389976600665255, 0.5490339806525281],
            [-0.12899777196477782, 0.5814422159930153, 0.803296037765191],
        ),
        1.2936869530452195,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 6.168134765061085, 6.594281426622084).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(has_hit_near(&result, 6.1815780, 1e-5), "{result:?}");
}

#[test]
fn test_circles_crossing_shallowly_just_before_a_range_start_meet_inside_it() {
    // The circles cross 1,000 tol before the first's range start, at so
    // shallow an angle that they stay within confusion past it: nearest,
    // at 0.2 tol, at 6.0157393 on the first.
    let first = Circle::from_frame(
        frame(
            [36.53020389573273, -35.885229764898064, -23.980188069815963],
            [
                0.08492662482252124,
                -0.8550494565364581,
                -0.5115446170892257,
            ],
            [0.4732479691590223, -0.41717894060614114, 0.7758853595742086],
            [
                -0.8768259964685787,
                -0.30798077600955154,
                0.3692208194636899,
            ],
        ),
        1.3448919913167385,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), 6.015694982626846, 8.826931930822694).unwrap();
    let second = Circle::from_frame(
        frame(
            [36.65350270773684, -36.775419272938954, -24.98883631079805],
            [
                0.9840966467991678,
                0.12602920095378264,
                -0.12518158916384306,
            ],
            [
                -0.17762782309480202,
                0.7039936099834477,
                -0.6876346075969964,
            ],
            [
                0.0014649987153013966,
                0.6989346447339869,
                0.7151840435645498,
            ],
        ),
        0.20659766171895685,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 2.229101271372424, 3.579308716288394).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(has_hit_near(&result, 6.0157393, 1e-4), "{result:?}");
}

#[test]
fn test_circles_in_different_planes_passing_within_confusion_twice_meet_at_both() {
    // Within tol at 5.35114 (0.66 tol) and 5.35190 (0.60 tol) on the
    // first, 1.46 tol apart between them.
    let first = Circle::from_frame(
        frame(
            [47.598467674737094, -43.02068308045571, -44.13474885835245],
            [-0.5975895593886824, 0.21532445791262975, 0.7723484293596206],
            [
                -0.7599081172956756,
                -0.4593926365989122,
                -0.4598891808977913,
            ],
            [0.25578579275984453, -0.8617388138312746, 0.4381550467116475],
        ),
        0.814809219906725,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), 4.553902973653639, 6.831439486216491).unwrap();
    let second = Circle::from_frame(
        frame(
            [48.01509099173442, -42.493553099875164, -42.855632187366524],
            [
                -0.8356954383488522,
                -0.056144241989811584,
                0.546315804653599,
            ],
            [0.5257496076096199, 0.20575323167655363, 0.825380492714109],
            [
                -0.1587466044400656,
                0.9769920325908723,
                -0.14242922394194746,
            ],
        ),
        0.6500898090392324,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 0.894273995991635, 5.813485392009758).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(has_hit_near(&result, 5.35114, 2e-4), "{result:?}");
    assert!(has_hit_near(&result, 5.35190, 2e-4), "{result:?}");
}

#[test]
fn test_circles_passing_within_confusion_where_one_crosses_the_others_plane_meet_again_past_a_hump()
{
    // The first crosses the second's plane 0.8 tol off the second, at
    // 4.44219, and comes within 0.759 tol again at 4.440661, a hump past.
    let first = Circle::from_frame(
        frame(
            [19096.300670600405, 47245.42001197423, -10523.066854208177],
            [-0.35679827035703526, 0.2653398456094421, 0.8957062914829758],
            [0.9228808265257692, 0.24880230930433278, 0.29391902101759987],
            [-0.14486536612089587, 0.931499960932253, -0.333649289646884],
        ),
        426.15478214878516,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), 2.3489542757826385, 6.998937066543865).unwrap();
    let second = Circle::from_frame(
        frame(
            [19404.30339218203, 49476.126524560445, -10828.814561459732],
            [-0.5910697234465634, -0.5903373959985729, 0.5496711206807459],
            [-0.2629466948457722, 0.7852410884110557, 0.5605849344574869],
            [
                -0.7625585995151372,
                0.18681057774292295,
                -0.6193595000876857,
            ],
        ),
        2451.3050955032695,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 4.075348452621271, 6.385420529532688).unwrap();
    let result = checked!(first, second, tolerance(1e-4));
    assert!(has_hit_near(&result, 4.44219, 2e-4), "{result:?}");
    assert!(has_hit_near(&result, 4.440661, 2e-4), "{result:?}");
}

#[test]
fn test_circles_passing_within_confusion_far_along_from_where_they_cross_planes_meet() {
    // Each crosses the other's plane 49 tol and more off the other; they
    // pass within 0.856 tol at 0.95656 on the first.
    let first = Circle::from_frame(
        frame(
            [40.811530322095486, -36.88739187850978, -13.286135236078305],
            [-0.6777017492596109, 0.6138442702179318, -0.4048648551937776],
            [0.15192572423876288, 0.6555888791580556, 0.7396768185084698],
            [0.7194712734814304, 0.43977088744583726, -0.5375524655232361],
        ),
        1.0675758608199772,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), -1.0578850486744136, 2.0844067098857018).unwrap();
    let second = Circle::from_frame(
        frame(
            [40.62316292871558, -36.246587643452564, -13.021643904569826],
            [
                -0.5095424789714578,
                -0.18456427202586706,
                -0.8404180457457963,
            ],
            [
                -0.47675223440885767,
                0.8736481956823618,
                0.09719124017685583,
            ],
            [0.716291678794179, 0.4501942466008594, -0.5331522964573082],
        ),
        0.34923299252631657,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 1.1092841188095568, 7.392469425989143).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(has_hit_near(&result, 0.95656, 1e-4), "{result:?}");
}

#[test]
fn test_a_circle_crossing_an_ellipse_plane_far_from_it_meets_it_where_the_ellipse_crosses_its_plane()
 {
    // The circle crosses the ellipse's plane far from the ellipse; the
    // ellipse crosses the circle's plane 3 tol off the circle, and they
    // pass within 0.434 tol at 2.746047 on the circle.
    let first = Circle::from_frame(
        frame(
            [0.4576010949398127, -0.470677940232016, 0.47459991696160564],
            [
                -0.8002590684517358,
                0.44475094383660707,
                0.40222135860394964,
            ],
            [
                -0.593751064744332,
                -0.6815792656748724,
                -0.42767905924545097,
            ],
            [0.083935072977463, -0.5810734054820862, 0.8095113346740236],
        ),
        0.023009665439041944,
    )
    .unwrap();
    let first: TrimmedCurve = TrimmedCurve::new(first.into(), 0.0, std::f64::consts::TAU).unwrap();
    let second = Ellipse::from_frame(
        frame(
            [
                0.47347377602666124,
                -0.49053793129506756,
                0.46008926239786546,
            ],
            [
                0.8825027060841233,
                -0.42271171785406597,
                -0.20616444247993926,
            ],
            [
                -0.47023733700514947,
                -0.7855125604417381,
                -0.4023019565880463,
            ],
            [0.00811299208092442, 0.4519787837688063, -0.8919917927774704],
        ),
        0.006625191033136559,
        0.0053949488440359055,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 3.856574632593413, 10.139759939772999).unwrap();
    let result = checked!(first, second, tolerance(1e-9));
    assert!(answers(&result, 2.746047, 2e-3), "{result:?}");
}

// #524: near-coincident conics.

/// Whether `result` answers the contact at `parameter` on the first curve:
/// an overlap holding it, or a hit within `window` of it.
fn answers<P: TierPoint>(
    result: &GenericCurveCurveIntersection<P>,
    parameter: f64,
    window: f64,
) -> bool {
    has_hit_near(result, parameter, window)
        || result
            .overlaps()
            .iter()
            .any(|overlap| overlap.first_range.0 <= parameter && parameter <= overlap.first_range.1)
}

#[test]
fn test_near_coincident_hyperbolas_meet_over_the_stretch_they_stay_within_confusion() {
    // Within tol from the range start 0.57217 to 1.60619, closest 0.394
    // tol at 0.9511364.
    let first = Hyperbola::from_frame(
        frame(
            [-38.54236044743283, -21.74413081031094, -0.9601067098843872],
            [
                0.49053483458822766,
                -0.7381440257057543,
                -0.4631619299666188,
            ],
            [
                -0.28800630740484146,
                0.36430691315229824,
                -0.8856256770918918,
            ],
            [
                0.8224523955527933,
                0.5678238021995439,
                -0.033884903793948234,
            ],
        ),
        1.0333288687339306,
        0.4589119767282379,
    )
    .unwrap();
    let second = Hyperbola::from_frame(
        frame(
            [-38.54236045182472, -21.74413079527316, -0.9601067074598698],
            [0.4905348377732973, -0.73814402657251, -0.46316192521195726],
            [-0.2880063084926261, 0.3643069065391992, -0.8856256794584773],
            [0.8224523932722035, 0.5678238053156639, -0.03388490693013363],
        ),
        1.033328821410951,
        0.4589119767282379,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), 0.5721725779377047, 2.47066527806696).unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), -0.9654387914192915, 1.606228426749873).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(answers(&result, 0.9511364, 1e-3), "{result:?}");
}

#[test]
fn test_2d_near_coincident_ellipses_meet_over_the_stretch_they_stay_within_confusion() {
    // Within tol from 2.46717 to the range end 2.71419, closest 0.047 tol
    // at 2.4671671.
    let first = Ellipse2D::from_frame(
        frame_2d(
            [-29418.781683159243, 45689.375003474015],
            [-0.3022584963249786, 0.9532259970224075],
            [-0.9532259970224075, -0.3022584963249786],
        ),
        2290.624305838004,
        1158.2335659545413,
    )
    .unwrap();
    let second = Ellipse2D::from_frame(
        frame_2d(
            [-29418.781583721375, 45689.375015681966],
            [-0.30225842650810497, 0.953226019160642],
            [0.9532260191606419, 0.3022584265081049],
        ),
        2290.6242954503987,
        1158.2335659545413,
    )
    .unwrap();
    let first: TrimmedCurve2D =
        TrimmedCurve2D::new(first.into(), 2.2011455604195542, 2.7141869655935893).unwrap();
    let second: TrimmedCurve2D =
        TrimmedCurve2D::new(second.into(), -2.926043436547587, -2.4671670167552664).unwrap();
    let result = checked!(first, second, tolerance(1e-4));
    assert!(answers(&result, 2.4671671, 1e-6), "{result:?}");
}

#[test]
fn test_near_coincident_ellipses_overlap_only_where_they_stay_within_confusion() {
    // Within tol over 2.04734–3.54478 and 6.87267–8.33052 only.
    let first = Ellipse::from_frame(
        frame(
            [
                0.46879417912583876,
                -0.36146989137626534,
                0.10214891024104651,
            ],
            [
                0.10383118362461213,
                -0.06480352789289404,
                0.9924815303469113,
            ],
            [
                -0.9789783125604437,
                -0.18279578141690928,
                0.0904829587960521,
            ],
            [
                0.17555782193744207,
                -0.9810128465360771,
                -0.08242115073065262,
            ],
        ),
        0.02698035786688383,
        0.011971207478423234,
    )
    .unwrap();
    let second = Ellipse::from_frame(
        frame(
            [
                0.46879417950159813,
                -0.36146989162240317,
                0.1021489100036096,
            ],
            [0.1038311870589179, -0.06480354408099064, 0.9924815289306291],
            [0.9789783143827671, 0.1827957709600569, -0.09048296020464215],
            [
                -0.17555780974429033,
                0.9810128474151916,
                0.08242116623857033,
            ],
        ),
        0.026980357032809783,
        0.011971207478423234,
    )
    .unwrap();
    let first: TrimmedCurve =
        TrimmedCurve::new(first.into(), 2.047338664053976, 8.330523971233562).unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), -9.828023121801664, -6.209909621703467).unwrap();
    let result = checked!(first, second, tolerance(1e-9));
    assert!(answers(&result, 3.0, 1e-6), "{result:?}");
    assert!(answers(&result, 7.5, 1e-6), "{result:?}");
}

#[test]
fn test_2d_near_coincident_circles_overlap_only_where_they_stay_within_confusion() {
    // Within tol over -9.45980 (range start) to -6.02039 only.
    let first = Circle2D::from_frame(
        frame_2d(
            [-15241.24087947851, 39167.255891371125],
            [-0.8107946985940557, 0.5853306388117526],
            [0.5853306388117526, 0.8107946985940558],
        ),
        972.4931216843196,
    )
    .unwrap();
    let second = Circle2D::from_frame(
        frame_2d(
            [-15241.240856099868, 39167.255931452986],
            [-0.8107946602924735, 0.5853306918667537],
            [-0.5853306918667537, -0.8107946602924735],
        ),
        972.4932053338365,
    )
    .unwrap();
    let first: TrimmedCurve2D =
        TrimmedCurve2D::new(first.into(), -9.459802258367718, -5.296744102924481).unwrap();
    let second: TrimmedCurve2D =
        TrimmedCurve2D::new(second.into(), 2.9122596630298085, 9.195444970209394).unwrap();
    let result = checked!(first, second, tolerance(1e-4));
    assert!(answers(&result, -7.5, 1e-6), "{result:?}");
}

#[test]
fn test_near_coincident_ellipses_overlap_across_the_second_ones_seam() {
    // The second's range is a whole turn from 2.0292: the first's stretch
    // from 0 to 2.0463 maps past 2π on it, not back to its range start.
    let first = Ellipse::from_frame(
        frame(
            [-25.983534771734696, -8.160315985774384, 43.02212080266867],
            [
                -0.5404448809748384,
                -0.8179400843831737,
                0.19721396752598358,
            ],
            [
                0.8326621873452816,
                -0.48629247575405443,
                0.26494020040447486,
            ],
            [-0.12080154135384084, 0.30739818864827306, 0.943882058957737],
        ),
        2.3406756984401857,
        1.8828751379641182,
    )
    .unwrap();
    let first: TrimmedCurve = TrimmedCurve::new(first.into(), 0.0, std::f64::consts::TAU).unwrap();
    let second = Ellipse::from_frame(
        frame(
            [-25.983534735437264, -8.160315988143985, 43.022120699728895],
            [
                -0.5404449114342829,
                -0.8179400522928716,
                0.19721401714869222,
            ],
            [0.8326621669982995, -0.4862924849938586, 0.26494024739211286],
            [
                -0.12080154533153213,
                0.30739825941867727,
                0.9438820354005482,
            ],
        ),
        2.3406756984401857,
        1.8828750602277906,
    )
    .unwrap();
    let second: TrimmedCurve =
        TrimmedCurve::new(second.into(), 2.029199112164365, 8.312384419343951).unwrap();
    let result = checked!(first, second, tolerance(1e-7));
    assert!(answers(&result, 1.0, 0.0), "{result:?}");
    assert!(answers(&result, 6.0, 0.0), "{result:?}");
}

// #552: conics in crossing planes passing within confusion.

/// Checks the two approaches of a crossing-plane pair of #552, each at
/// its parameter on the first curve, and that no other hit is reported.
macro_rules! checked_552_pair {
    ($first:expr, $second:expr, $tol:expr, $approaches:expr) => {{
        let result = checked!($first, $second, $tol);
        assert_eq!(result.hits().len(), 2, "{result:?}");
        assert!(result.overlaps().is_empty(), "{result:?}");
        for (parameter, window) in $approaches {
            assert!(has_hit_near(&result, parameter, window), "{result:?}");
        }
        result
    }};
}

#[test]
fn test_552_line_circle_scale_0_01_reports_both_approaches_and_not_the_crossing() {
    // The line crosses the circle's plane 1.0013 tol from the circle at
    // t = 0; the two approaches, 0.989 tol apart, sit either side at
    // t = ±2.56e-6.
    let tol = tolerance(1e-9);
    let line = Line::new(
        Point::new(
            0.050869947009573056,
            0.35624601422873453,
            0.22401382851853271,
        ),
        Vector::new(0.9067146953118721, -0.11725991762708518, 0.4051155057802504),
    )
    .unwrap();
    let circle = Circle::from_frame(
        frame(
            [0.04248339589435116, 0.3442666419542643, 0.23931689355695202],
            [0.9383904878153436, -0.0664048678523749, 0.3391366773193222],
            [-0.3139151106869833, -0.5741498581656087, 0.7561806951058659],
            [
                0.14450119605062262,
                -0.8160528989556499,
                -0.5596222569251686,
            ],
        ),
        0.02116656339152193,
    )
    .unwrap();
    let first = TrimmedCurve::new(line, -0.014841586837094651, 0.01420031065249585).unwrap();
    let second = TrimmedCurve::new(circle, 0.7245993376043822, 5.065230705251975).unwrap();
    checked_552_pair!(first, second, tol, [(-2.56e-6, 1e-6), (2.56e-6, 1e-6)]);
}

#[test]
fn test_552_line_circle_scale_1000_reports_both_approaches_and_not_the_crossing() {
    // The line crosses the circle's plane 1.172 tol from the circle at
    // t = 0; the two approaches, 0.899 tol apart, sit either side at
    // t = -0.4363 and 0.4362.
    let tol = tolerance(1e-4);
    let line = Line::new(
        Point::new(25165.855757558562, 23786.91288723144, 41850.27444212486),
        Vector::new(
            -0.8461208891907362,
            0.46467902948651024,
            -0.26106098986741155,
        ),
    )
    .unwrap();
    let circle = Circle::from_frame(
        frame(
            [24506.36143002199, 23002.61852608081, 42591.736367779034],
            [0.01956956579007536, -0.7729067367613842, 0.6342177925316005],
            [
                0.9936809396446812,
                -0.055086559672404486,
                -0.0977939728731902,
            ],
            [0.11052249672194142, 0.632123917608191, 0.7669446723890986],
        ),
        1264.8384839694656,
    )
    .unwrap();
    let first = TrimmedCurve::new(line, -986.9501716747599, 634.7851788703503).unwrap();
    let second = TrimmedCurve::new(circle, 0.6095060176360774, 4.7916913108938175).unwrap();
    checked_552_pair!(first, second, tol, [(-0.4363, 1e-2), (0.4362, 1e-2)]);
}

#[test]
fn test_552_circle_parabola_reports_both_approaches() {
    // The circle passes within tol of the parabola twice, 0.996 tol
    // apart, around 11.15288 and 11.15351 on the circle.
    let tol = tolerance(1e-7);
    let circle = Circle::from_frame(
        frame(
            [47.165221812515746, -30.294756601375582, -1.714767984647875],
            [0.16200074621448593, -0.9241269771885319, 0.3460420325023197],
            [
                -0.9070128260771223,
                -0.2775777044795397,
                -0.3166675722385561,
            ],
            [
                0.3886945993418761,
                -0.26256417883682465,
                -0.8831628164920682,
            ],
        ),
        2.4220740654405497,
    )
    .unwrap();
    let parabola = Parabola::from_frame(
        frame(
            [49.2543600433171, -30.558977468857258, -0.6637524880172487],
            [
                -0.8597298821769196,
                0.4609473989965691,
                -0.21998187436777075,
            ],
            [-0.502991443324461, -0.8388974664857056, 0.2079679029712037],
            [-0.08867997313055247, 0.2894452212114793, 0.9530778175382125],
        ),
        0.4835937506809073,
    )
    .unwrap();
    let first = TrimmedCurve::new(circle, 5.935688423024005, 12.21887373020359).unwrap();
    let second = TrimmedCurve::new(parabola, -2.2321797723546855, -0.049621299184600565).unwrap();
    checked_552_pair!(first, second, tol, [(11.15288, 1e-4), (11.15351, 1e-4)]);
}

#[test]
fn test_552_parabola_hyperbola_reports_both_approaches() {
    // The curves pass within tol of each other twice, 0.936 tol apart,
    // around 0.75525 and 0.75613 on the parabola.
    let tol = tolerance(1e-7);
    let parabola = Parabola::from_frame(
        frame(
            [49.73058852200711, -46.73108188563092, 8.74098967767124],
            [
                -0.028437737849651396,
                0.48242566067845455,
                -0.8754751721122371,
            ],
            [
                0.3105208467612007,
                -0.8282346705648259,
                -0.46648058287680216,
            ],
            [
                -0.9501410941500749,
                -0.2851189442905029,
                -0.12625010421369048,
            ],
        ),
        0.712767606430524,
    )
    .unwrap();
    let hyperbola = Hyperbola::from_frame(
        frame(
            [50.17557173250202, -48.200275200220496, 6.7588307385755275],
            [0.01563164065863554, 0.5606286571336557, 0.8279197790914488],
            [
                0.9884116932475684,
                0.11637404220160633,
                -0.09746490113437474,
            ],
            [
                -0.15098998795216187,
                0.8198491270362936,
                -0.5523128030708987,
            ],
        ),
        1.234582183069845,
        0.2511853538299615,
    )
    .unwrap();
    let first = TrimmedCurve::new(parabola, -2.1380002005483436, 1.673027725977033).unwrap();
    let second = TrimmedCurve::new(hyperbola, -1.1965922735039882, -0.5078524347060617).unwrap();
    checked_552_pair!(first, second, tol, [(0.75525, 1e-4), (0.75613, 1e-4)]);
}

#[test]
fn test_552_parabola_hyperbola_scale_1000_reports_both_approaches() {
    // The curves pass within tol of each other twice, 0.709 tol apart,
    // around -419.60 and -419.25 on the parabola.
    let tol = tolerance(1e-4);
    let parabola = Parabola::from_frame(
        frame(
            [48098.48597194064, 24219.123409162847, 41951.39819847284],
            [0.26372315435143723, 0.2203966098568064, 0.9390822286799781],
            [0.88712635164691, -0.4376882871006734, -0.14640969759043193],
            [0.37875709111853106, 0.8716962187015069, -0.3109481761144831],
        ),
        122.29881064348862,
    )
    .unwrap();
    let hyperbola = Hyperbola::from_frame(
        frame(
            [47624.391342430914, 24403.673261338565, 42988.44127398595],
            [0.2935477563234482, 0.4924776895347362, -0.8193262110222017],
            [
                0.05777041710883125,
                -0.8646582448153008,
                -0.49902775331638105,
            ],
            [
                -0.9541971985205894,
                0.09915566037020396,
                -0.28226912929331754,
            ],
        ),
        515.3260590720505,
        393.7294706321088,
    )
    .unwrap();
    let first = TrimmedCurve::new(parabola, -1192.1653364591773, 1081.3086381031924).unwrap();
    let second = TrimmedCurve::new(hyperbola, -0.28187414887833495, 1.285132726991748).unwrap();
    checked_552_pair!(first, second, tol, [(-419.60, 0.1), (-419.25, 0.1)]);
}

#[test]
fn test_552_parabola_parabola_scale_0_01_reports_both_approaches() {
    // The curves pass within tol of each other twice, 0.026 tol apart,
    // around -0.0039425 and -0.0039392 on the first parabola.
    let tol = tolerance(1e-9);
    let first_parabola = Parabola::from_frame(
        frame(
            [-0.2717329309860908, 0.4669846442663141, -0.4671810305773776],
            [0.469907897073149, 0.8787840580052263, 0.08321747210867331],
            [
                0.33276532361903494,
                -0.08903751784026076,
                -0.9387968682380466,
            ],
            [-0.817590244355331, 0.46883995116959937, -0.3342682942222878],
        ),
        0.0005616884507362055,
    )
    .unwrap();
    let second_parabola = Parabola::from_frame(
        frame(
            [-0.2678872791055739, 0.4771380437710576, -0.4600555022753413],
            [
                -0.10575551026936383,
                -0.8097110846574325,
                0.5772206956013884,
            ],
            [
                -0.36182176271017075,
                -0.5093521451669728,
                -0.7807979279193229,
            ],
            [0.9262293366531702, -0.2914246928396552, -0.2391042959177882],
        ),
        0.003680378468728187,
    )
    .unwrap();
    let first =
        TrimmedCurve::new(first_parabola, -0.022857133906328004, 0.005628043420568859).unwrap();
    let second =
        TrimmedCurve::new(second_parabola, -0.01437201266847658, 0.011502447084538707).unwrap();
    checked_552_pair!(first, second, tol, [(-0.0039425, 1e-5), (-0.0039392, 1e-5)]);
}

#[test]
fn test_552_two_circles_report_only_the_closer_approach() {
    // At confusion 0.0285 the circles come within tol once, at gap
    // 0.02756; the second approach, at gap 0.0807, is past tol.
    let first = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let second = Circle::new(
        Point::new(-0.48452, -0.01951, 0.53063),
        Vector::new(-0.96563, -0.18482, 0.18277),
        1.00783,
    )
    .unwrap();
    let result = checked!(first, second, tolerance(0.0285));
    let [hit] = result.hits() else {
        panic!("expected one hit, got {result:?}");
    };
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(hit.multiplicity, 1);
    let gap = first
        .point_at(hit.first_parameter)
        .distance(second.point_at(hit.second_parameter));
    assert!((gap - 0.02756).abs() < 1e-4, "{gap}");
    assert!(has_hit_near(&result, 4.26863, 1e-3), "{result:?}");
}

/// Tilts out of one plane at which two curves meeting `0.1` either side of
/// the crossing of their planes still pass within a confusion of `1e-7`.
const SLIGHT_TILTS: [f64; 6] = [0.0, 5e-8, 1e-7, 2e-7, 5e-7, 9e-7];

/// Checks that `result` holds the two hits at `-parameter` and `parameter`
/// on the first curve, which may start its parameters at zero, and nothing
/// else.
fn assert_meets_either_side(
    result: &GenericCurveCurveIntersection<Point>,
    parameter: f64,
    window: f64,
    context: &str,
) {
    assert!(result.overlaps().is_empty(), "{context}: {result:?}");
    let [one, other] = result.hits() else {
        panic!("{context}: expected two hits, got {result:?}");
    };
    let near = |hit: f64, expected: f64| {
        (hit - expected).abs() <= window || (hit - expected - std::f64::consts::TAU).abs() <= window
    };
    let (low, high) = (one.first_parameter, other.first_parameter);
    assert!(
        (near(low, -parameter) && near(high, parameter))
            || (near(low, parameter) && near(high, -parameter)),
        "{context}: hits at {low} and {high}, not at {parameter} either side"
    );
}

#[test]
fn test_a_line_tilted_just_out_of_a_circle_plane_keeps_both_hits() {
    // The line crosses the plane at x = 0, midway between the contacts at
    // x = 0.0999, where the two are farther apart than anywhere between.
    for scale in [1e-3, 1.0, 1e3] {
        let circle = Circle::new(Point::ORIGIN, Vector::Z, scale).unwrap();
        for tilt in SLIGHT_TILTS {
            let origin = Point::new(0.0, 0.995 * scale, 0.0);
            let line = Line::new(origin, Vector::new(1.0, 0.0, tilt)).unwrap();
            let result = checked!(line, circle, tolerance(1e-7 * scale));
            let half_chord = (1.0 - 0.995f64.powi(2)).sqrt() * scale;
            let context = format!("scale {scale:e}, tilt {tilt:e}");
            assert_meets_either_side(&result, half_chord, 1e-5 * scale, &context);
        }
    }
}

#[test]
fn test_a_line_crossing_a_circle_plane_at_one_contact_keeps_the_other() {
    // The line crosses the plane on the circle, and is within confusion of
    // it again a chord of 0.2 further on, by 0.2 times the tilt.
    let tol = tolerance(1e-7);
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let half_chord = (1.0 - 0.995f64.powi(2)).sqrt();
    for tilt in [1e-7, 2e-7, 4e-7] {
        let origin = Point::new(0.0, 0.995, -tilt * half_chord);
        let line = Line::new(origin, Vector::new(1.0, 0.0, tilt)).unwrap();
        let result = checked!(line, circle, tol);
        assert_meets_either_side(&result, half_chord, 1e-5, &format!("tilt {tilt:e}"));
    }
}

#[test]
fn test_circles_tilted_just_out_of_one_plane_keep_both_hits() {
    for scale in [1e-3, 1.0, 1e3] {
        let first = Circle::new(Point::ORIGIN, Vector::Z, scale).unwrap();
        for tilt in SLIGHT_TILTS {
            let centre = Point::new(1.99 * scale, 0.0, 0.0);
            let second = Circle::new(centre, Vector::new(0.0, -tilt, 1.0), scale).unwrap();
            let result = checked!(first, second, tolerance(1e-7 * scale));
            let context = format!("scale {scale:e}, tilt {tilt:e}");
            assert_meets_either_side(&result, 0.995f64.acos(), 1e-5, &context);
        }
    }
}

#[test]
fn test_lines_tilted_just_out_of_the_plane_of_a_conic_keep_both_hits() {
    let tol = tolerance(1e-7);
    let frame = Frame::from_axes(Point::ORIGIN, Vector::X, Vector::Y, Vector::Z).unwrap();
    let ellipse = Ellipse::from_frame(frame, 2.0, 1.0).unwrap();
    let parabola = Parabola::from_frame(frame, 1.0).unwrap();
    let hyperbola = Hyperbola::from_frame(frame, 1.0, 1.0).unwrap();
    for tilt in [0.0, 5e-8, 1e-7, 2e-7, 4e-7] {
        let along_x = Line::new(Point::new(0.0, 0.995, 0.0), Vector::new(1.0, 0.0, tilt)).unwrap();
        let result = checked!(along_x, ellipse, tol);
        let half_chord = 2.0 * (1.0 - 0.995f64.powi(2)).sqrt();
        assert_meets_either_side(
            &result,
            half_chord,
            1e-5,
            &format!("ellipse, tilt {tilt:e}"),
        );

        let along_y = |x: f64| Line::new(Point::new(x, 0.0, 0.0), Vector::new(0.0, 1.0, tilt));
        let result = checked!(along_y(0.01).unwrap(), parabola, tol);
        assert_meets_either_side(&result, 0.2, 1e-5, &format!("parabola, tilt {tilt:e}"));

        let result = checked!(along_y(1.01).unwrap(), hyperbola, tol);
        let half_chord = (1.01f64.powi(2) - 1.0).sqrt();
        assert_meets_either_side(
            &result,
            half_chord,
            1e-5,
            &format!("hyperbola, tilt {tilt:e}"),
        );
    }
}

#[test]
fn test_a_circle_and_an_ellipse_tilted_just_out_of_one_plane_keep_both_hits() {
    let tol = tolerance(1e-7);
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    let frame = |tilt: f64| {
        let (y, z) = (Vector::new(0.0, 1.0, tilt), Vector::new(0.0, -tilt, 1.0));
        Frame::from_axes(Point::new(2.99, 0.0, 0.0), Vector::X, y, z).unwrap()
    };
    let flat = checked!(
        circle,
        Ellipse::from_frame(frame(0.0), 2.0, 1.0).unwrap(),
        tol
    );
    let [near_start, _] = flat.hits() else {
        panic!("expected two hits in one plane, got {flat:?}");
    };
    let angle = near_start.first_parameter;
    for tilt in SLIGHT_TILTS {
        let ellipse = Ellipse::from_frame(frame(tilt), 2.0, 1.0).unwrap();
        let context = format!("tilt {tilt:e}");
        let result = checked!(circle, ellipse, tol);
        assert_meets_either_side(&result, angle, 1e-5, &context);
        let reversed = checked!(ellipse, circle, tol);
        assert_eq!(reversed.hits().len(), 2, "{context}: {reversed:?}");
    }
}

#[test]
fn test_a_line_touching_a_circle_just_out_of_its_plane_meets_it_once() {
    let circle = Circle::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    for tilt in [0.0, 1e-7, 5e-7, 1e-5, 1e-4] {
        let line = Line::new(Point::new(0.0, 1.0, 0.0), Vector::new(1.0, 0.0, tilt)).unwrap();
        let result = checked!(line, circle, tolerance(1e-7));
        assert_eq!(result.hits().len(), 1, "tilt {tilt:e}: {result:?}");
    }
}
