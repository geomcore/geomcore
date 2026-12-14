//! Curve–curve intersections of trimmed curves that come within a few
//! confusions of each other (#524, #541): every answer must stay within
//! confusion of both curves, and a stretch where they stay within
//! confusion of each other inside both ranges must be answered, by an
//! overlap or a hit joined to it. The cases are rows of a sweep checked at
//! 60 digits; each test states the true stretch or contact.

use geomcore::prelude::*;
use geomcore::{
    Circle, Circle2D, Ellipse, Ellipse2D, Frame, Frame2D, GenericCurveCurveIntersection, Line,
    Line2D, Parabola, Point, Point2D, TierPoint, Tolerance, TrimmedCurve, TrimmedCurve2D, Vector,
    Vector2D,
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
            let on_first = first.point_at(hit.first_parameter).distance(hit.point);
            let on_second = second.point_at(hit.second_parameter).distance(hit.point);
            assert!(
                on_first <= slack * tol.confusion && on_second <= slack * tol.confusion,
                "hit {hit:?} lies {on_first:e} from the first curve and {on_second:e} from the second"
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
