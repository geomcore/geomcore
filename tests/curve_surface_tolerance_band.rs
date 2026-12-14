//! Curve–surface intersections of trimmed curves that come within a few
//! confusions of the surface (#525), and their answers under an exact
//! power-of-two scale (#542). Every hit must lie within confusion of the
//! surface, every overlap must stay within it, and each true contact (a
//! crossing, or a dip within confusion) must be answered by a hit on the
//! stretch within confusion around it, or by an overlap meeting that
//! stretch. The cases are rows of a sweep checked at 50 digits; each test
//! states the true contacts and their stretches, in the curve's parameter.

use geomcore::prelude::*;
use geomcore::{
    Circle, Cone, CurveSurfaceIntersection, Cylinder, ElementaryCurve, ElementarySurface, Ellipse,
    Frame, Hyperbola, Line, Parabola, Plane, Point, Sphere, Tolerance, Torus, TrimmedCurve, Vector,
};

/// A sweep row read: the tolerance, the trimmed curve and the surface.
struct Case {
    tol: Tolerance,
    curve: TrimmedCurve<ElementaryCurve>,
    surface: ElementarySurface,
    /// The curve's kind, whose parameter scales with the model when it is
    /// a length (a line's, a parabola's).
    kind: &'static str,
}

/// How many sizes follow a kind's frame in a row.
fn sizes(kind: &str) -> usize {
    match kind {
        "line" | "plane" => 0,
        "circle" | "parabola" | "sphere" | "cylinder" => 1,
        _ => 2,
    }
}

/// Which of a kind's sizes are lengths: a cone's first size is its
/// half-angle.
fn is_length(kind: &str, index: usize) -> bool {
    !(kind == "cone" && index == 0)
}

fn parameter_is_length(kind: &str) -> bool {
    matches!(kind, "line" | "parabola")
}

/// The kind as a static name.
fn kind_name(word: &str) -> &'static str {
    [
        "line",
        "circle",
        "ellipse",
        "parabola",
        "hyperbola",
        "plane",
        "sphere",
        "cylinder",
        "cone",
        "torus",
    ]
    .into_iter()
    .find(|&k| k == word)
    .unwrap()
}

/// Reads a row `tol kind origin x y z sizes low high kind origin x y z
/// sizes`, with every length scaled by `scale` about the world origin.
fn case_scaled(row: &str, scale: f64) -> Case {
    let mut words = row.split_whitespace();
    let number =
        |words: &mut std::str::SplitWhitespace| -> f64 { words.next().unwrap().parse().unwrap() };
    let tol = number(&mut words) * scale;
    let shape = |words: &mut std::str::SplitWhitespace| {
        let kind = kind_name(words.next().unwrap());
        let triple =
            |words: &mut std::str::SplitWhitespace| [number(words), number(words), number(words)];
        let o = triple(words).map(|c| c * scale);
        let (x, y, z) = (triple(words), triple(words), triple(words));
        let frame = Frame::from_axes(
            Point::new(o[0], o[1], o[2]),
            Vector::new(x[0], x[1], x[2]),
            Vector::new(y[0], y[1], y[2]),
            Vector::new(z[0], z[1], z[2]),
        )
        .unwrap();
        let values: Vec<f64> = (0..sizes(kind))
            .map(|i| {
                let value = number(words);
                if is_length(kind, i) {
                    value * scale
                } else {
                    value
                }
            })
            .collect();
        (kind, frame, values)
    };
    let (kind, frame, values) = shape(&mut words);
    let (mut low, mut high) = (number(&mut words), number(&mut words));
    if parameter_is_length(kind) {
        (low, high) = (low * scale, high * scale);
    }
    let mut shift = 0.0;
    let basis = match kind {
        "line" => {
            ElementaryCurve::Line(Line::new(frame.origin(), frame.x_direction().vector()).unwrap())
        }
        "circle" => ElementaryCurve::Circle(Circle::from_frame(frame, values[0]).unwrap()),
        "ellipse" if values[0] < values[1] => {
            // Major semi-axis along x: turned a quarter turn.
            shift = std::f64::consts::FRAC_PI_2;
            let turned = Frame::from_axes(
                frame.origin(),
                frame.y_direction().vector(),
                -frame.x_direction().vector(),
                frame.z_direction().vector(),
            )
            .unwrap();
            ElementaryCurve::Ellipse(Ellipse::from_frame(turned, values[1], values[0]).unwrap())
        }
        "ellipse" => {
            ElementaryCurve::Ellipse(Ellipse::from_frame(frame, values[0], values[1]).unwrap())
        }
        "parabola" => ElementaryCurve::Parabola(Parabola::from_frame(frame, values[0]).unwrap()),
        _ => {
            ElementaryCurve::Hyperbola(Hyperbola::from_frame(frame, values[0], values[1]).unwrap())
        }
    };
    assert_eq!(shift, 0.0, "the cases below give ellipses with a >= b");
    let curve = TrimmedCurve::new(basis, low, high).unwrap();
    let (surface_kind, frame, values) = shape(&mut words);
    let surface = match surface_kind {
        "plane" => ElementarySurface::Plane(Plane::from_frame(frame)),
        "sphere" => ElementarySurface::Sphere(Sphere::from_frame(frame, values[0]).unwrap()),
        "cylinder" => ElementarySurface::Cylinder(Cylinder::from_frame(frame, values[0]).unwrap()),
        "cone" => ElementarySurface::Cone(Cone::from_frame(frame, values[0], values[1]).unwrap()),
        _ => ElementarySurface::Torus(Torus::from_frame(frame, values[0], values[1]).unwrap()),
    };
    Case {
        tol: Tolerance {
            confusion: tol,
            ..Tolerance::DEFAULT
        },
        curve,
        surface,
        kind,
    }
}

impl Case {
    /// The curve's range.
    fn range(&self) -> (f64, f64) {
        (self.curve.start_parameter(), self.curve.end_parameter())
    }
}

fn case(row: &str) -> Case {
    case_scaled(row, 1.0)
}

/// The distance from `point` to the surface.
fn off_surface(surface: &ElementarySurface, point: Point, tol: Tolerance) -> f64 {
    surface.project_point(point, tol).distance
}

/// Intersects the case, checks that every hit lies within confusion of
/// the surface and every overlap stays within it, and that each contact
/// `(parameter, stretch)` is answered: by a hit on the stretch or an
/// overlap meeting it. Returns the result.
fn answered(case: &Case, contacts: &[(f64, (f64, f64))]) -> CurveSurfaceIntersection {
    let (curve, surface, tol) = (&case.curve, &case.surface, case.tol);
    let result = curve.intersect(surface, tol);
    assert!(result.is_complete(), "{result:?}");
    // A point is placed to the rounding of its coordinates.
    let slack = |point: Point| {
        let largest = point.x.abs().max(point.y.abs()).max(point.z.abs());
        tol.confusion * (1.0 + 1e-6) + 16.0 * f64::EPSILON * largest
    };
    let (low, high) = case.range();
    for hit in result.hits() {
        assert!(
            (low..=high).contains(&hit.curve_parameter),
            "hit {hit:?} outside the range {low}..{high}"
        );
        let off = off_surface(surface, hit.point, tol);
        assert!(
            off <= slack(hit.point),
            "hit {hit:?} lies {off:e} off the surface"
        );
        let along = curve.point_at(hit.curve_parameter).distance(hit.point);
        assert!(
            along <= slack(hit.point),
            "hit {hit:?} lies {along:e} off the curve"
        );
    }
    for overlap in result.overlaps() {
        let (start, end) = overlap.curve_range;
        for k in 0..=256 {
            let t = start + (end - start) * f64::from(k) / 256.0;
            let point = curve.point_at(t);
            let off = off_surface(surface, point, tol);
            assert!(
                off <= slack(point),
                "overlap {overlap:?} strays {off:e} at {t}"
            );
        }
    }
    for &(parameter, (first, last)) in contacts {
        // The stretch, widened by a rounding of its ends.
        let widen = 1e-12 * (1.0 + first.abs().max(last.abs()));
        let on_stretch = |t: f64| first - widen <= t && t <= last + widen;
        let found = result
            .hits()
            .iter()
            .any(|hit| on_stretch(hit.curve_parameter))
            || result.overlaps().iter().any(|overlap| {
                overlap.curve_range.0 <= last + widen && overlap.curve_range.1 >= first - widen
            });
        assert!(
            found,
            "the contact at {parameter} is not answered: {result:?}"
        );
    }
    result
}

/// The one overlap of a result, over the whole range.
fn assert_whole_range_overlap(case: &Case, result: &CurveSurfaceIntersection) {
    assert!(result.hits().is_empty(), "{result:?}");
    let [overlap] = result.overlaps() else {
        panic!("expected one overlap, got {result:?}");
    };
    assert_eq!(overlap.curve_range, case.range());
}

/// The parameters and multiplicities of the hits.
fn hits(result: &CurveSurfaceIntersection) -> Vec<(f64, u32)> {
    result
        .hits()
        .iter()
        .map(|hit| (hit.curve_parameter, hit.multiplicity))
        .collect()
}

// Open conics lying along a surface.

const HYPERBOLA_ALONG_A_CONE: &str = "9.999999999999999e-05 hyperbola -24390.213104625585 41577.012958604966 -33406.491256745445 0.7163797563570006 -0.11273539811419601 -0.6885425002815138 -0.697522973197351 -0.13860422676194067 -0.7030295656554226 -0.016178582874038158 0.983910360925099 -0.17792879227497055 430.7086933629391 207.15086198037912 -0.43682081847573223 1.4069613723864574 cone -24278.277849170347 41873.65273047608 -33576.03325452663 -0.4044378360656955 -0.6967628690167708 -0.5924116314844062 -0.6199392418974206 0.6850872411046839 -0.3825321011774366 0.6723878145193809 0.21254876248779075 -0.7090258461091243 0.5501439427729801 298.27838157460565";

#[test]
fn test_a_hyperbola_lying_along_a_cone_overlaps_it_over_its_range() {
    // Within tol of the cone over its whole range: farthest 0.749 tol at
    // the range start, closest 0.202 tol at 1.12156.
    let case = case(HYPERBOLA_ALONG_A_CONE);
    let result = answered(&case, &[(1.1215647291897344, case.range())]);
    assert_whole_range_overlap(&case, &result);
}

#[test]
fn test_a_parabola_lying_along_a_cone_meets_it_where_it_stays_within_confusion() {
    // Within tol from the range start -0.0075670 to 0.022567, crossing
    // the cone at -0.0045589 and 0.0034473 there; beyond, it leaves it.
    let case = case(
        "1e-09 parabola -0.018153425084544532 0.44333692787342216 -0.3933487600973429 0.43694296297941443 0.4734339303982858 -0.7648144615855543 0.5553312607524352 -0.8108649445342619 -0.18467602052394116 -0.7075931302195358 -0.3440324915950228 -0.6172143928919998 0.003350204802716928 -0.007567013132867233 0.025267133302457695 cone -0.013142975766994951 0.4454453013434166 -0.3875393811608794 -0.7761774333672129 0.603013732798439 0.18418205663956208 0.6176506087284268 0.7858839033058191 0.029903445657878665 -0.12671352520109985 0.1369705390998473 -0.9824371501270743 0.7061557822556441 0.0",
    );
    let result = answered(
        &case,
        &[(
            -0.004558908079299442,
            (-0.007567013132867233, 0.022566905523337572),
        )],
    );
    assert!(result.overlaps().is_empty(), "{result:?}");
}

#[test]
fn test_a_hyperbola_along_a_cone_overlaps_it_only_where_it_stays_within_confusion() {
    // Within tol only from -1.19682 to the range end 0.92584; at the
    // range start -1.35149 it is 1.207 tol off. The whole range used to be
    // one overlap.
    let case = case(
        "1e-09 hyperbola -0.42446383916287966 -0.2081589050205528 0.07375118556199976 0.8700102319418181 0.23273218759136088 0.4346468971193554 -0.3345218878744679 0.9262544643618696 0.17363114289380221 -0.3621840731581744 -0.2964597714845062 0.8837048721388316 0.0034562425609070565 0.0022049992140843505 -1.3514925030316687 0.9258418307089002 cone -0.43530650857139047 -0.212177494164986 0.07429906517394279 0.20712082412462743 -0.12780510141209775 -0.9699313482236661 0.27906139897538607 -0.9425221020522909 0.18378471847471786 -0.9376703577568375 -0.3087360412973748 -0.1595504841364956 0.6321133336645006 0.009293162035312639",
    );
    answered(
        &case,
        &[(
            -0.4269355286354894,
            (-1.1968163255993413, 0.9258418307089002),
        )],
    );
}

#[test]
fn test_a_parabola_lying_along_a_plane_overlaps_it_at_every_scale() {
    // Within tol of the plane over its whole range at scale 1000, closest
    // 0.129 tol at 1193.57 (#542: one point at a scale of 2^-10, nothing
    // as given).
    let row = "9.999999999999999e-05 parabola 22958.499306703347 11583.645259236342 39362.79803687847 -0.508874254010521 0.08853078108966266 0.8562764123838109 0.3744887588138449 -0.8728766733230451 0.31280102731698306 0.7751162255605941 0.4798422803048398 0.4110306836533618 155.68604614427338 -1631.5581559446284 3482.838201459933 plane 23492.736861840156 10596.819452179965 39507.37249071885 -0.4275924710186976 0.8773277050338361 -0.21785494419036405 -0.4651446198470246 -0.006890723790074492 0.8852078855009234 0.7751162244176619 0.47984228232379783 0.4110306834517315";
    for scale in [1.0, 2f64.powi(-10), 2f64.powi(10)] {
        let case = case_scaled(row, scale);
        let range = case.range();
        let result = answered(&case, &[(1193.5735153498638 * scale, range)]);
        assert_whole_range_overlap(&case, &result);
    }
}

// Lines and closed conics lying along a surface.

#[test]
fn test_a_segment_lying_along_a_cone_overlaps_it() {
    // Within 0.26 tol of the cone over its whole range, 0.017 long,
    // crossing it at -0.0099384.
    let case = case(
        "1e-09 line 0.4668618830308187 -0.06201118113182805 0.08501902632801606 0.8061335390034677 -0.5529272432496001 -0.2107609569302208 -0.4286456318445539 -0.3001143130345044 -0.8521703593838562 0.4079358277895286 0.7773048711954822 -0.4789420608188918 -0.01005716855317114 0.006899157284655186 cone 0.45365587285705317 -0.050513017964938456 0.09279808928280055 -0.434735340685643 -0.7177142460693878 0.5439590467562683 0.056292118356658524 -0.6245001856797048 -0.7789933988789214 0.8987971856708598 -0.3080353536123159 0.3118939562657117 0.5932347700709858 0.00533401733784371",
    );
    let result = answered(&case, &[(-0.009938444591315893, case.range())]);
    assert_whole_range_overlap(&case, &result);
}

#[test]
fn test_a_long_segment_lying_along_a_cone_overlaps_it() {
    // A segment 2.41 long within 0.0975 tol of the cone over its whole
    // range, crossing it at -0.110187.
    let case = case(
        "1e-07 line -45.334602368816896 21.355305062106254 -13.45818944744027 -0.7339762143338661 -0.6497218468225687 0.1978394261859787 -0.305900897836672 0.5763218659808695 0.7578111555625495 -0.6063856507989324 0.49569610504198974 -0.6217570377175928 -1.1011824069859963 1.3050051286373603 cone -43.713835135067384 22.67973272949108 -13.974014706544715 -0.7983223517552331 0.35645028709705784 -0.4854117999352908 0.6018841231901957 0.44491386048455345 -0.6631645037246043 -0.020418739911247125 -0.8215807018042455 -0.5697264479408346 1.119567787123584 0.28326018269662523",
    );
    let result = answered(&case, &[(-0.1101869403264144, case.range())]);
    assert_whole_range_overlap(&case, &result);
}

#[test]
fn test_a_segment_lying_along_a_cylinder_overlaps_it() {
    // Within 0.018 tol of the cylinder over its whole range, 3.40 long,
    // crossing it at -0.5681085.
    let case = case(
        "1e-07 line 34.4305579238808 17.525528593354018 -21.5532775971449 0.3850450708360633 -0.7890618531825822 -0.4786665700431984 0.5991681759342747 -0.18075869117527266 0.7799511475164302 -0.7019528405615615 -0.5871181204976317 0.4031805082229093 -2.186016521582716 1.2138858726388202 cylinder 33.178185589208255 17.612232355274088 -20.569875892955825 0.3532784065113803 -0.3531343366650605 0.866308552284293 -0.8526046329558747 -0.5026704018835458 0.14278587791659406 0.3850450718486836 -0.7890618526695877 -0.47866657007428437 1.2246897358216688",
    );
    let result = answered(&case, &[(-0.568108480521555, case.range())]);
    assert_whole_range_overlap(&case, &result);
}

#[test]
fn test_an_arc_lying_along_a_plane_overlaps_it() {
    // A circle arc of radius 0.756 within tol of the plane over its whole
    // range (farthest 0.754 tol, at the range start), crossing it at
    // 5.32913 and 6.09778.
    let case = case(
        "1e-07 circle -0.5173618176242298 -35.576310853052014 45.687315163324506 0.9393244108618086 0.0875027958825943 0.33168194384356403 0.24489287238547117 -0.8481317086635471 -0.4697872771949507 0.24020227354025914 0.5225092013277672 -0.8180996285990537 0.7559363294383014 4.404354636870561 6.2282208470951455 plane 1.133493275181607 -34.850188049605755 46.635787421138645 -0.5145056337985501 -0.6461295191840589 -0.5637380572823952 -0.8231566484212011 0.5563280164297181 0.11363217104038129 0.24020217515569542 0.5225091220010921 -0.8180997081506144",
    );
    let result = answered(&case, &[(6.09778180330314, case.range())]);
    assert_whole_range_overlap(&case, &result);
}

#[test]
fn test_a_circle_tilted_against_a_plane_meets_it_where_it_stays_within_confusion() {
    // A full turn within tol only over 2.29775-5.98314, where it crosses
    // the plane twice; on the other side it goes 1.668 tol below it. The
    // whole turn used to be one overlap.
    let case = case(
        "1e-07 circle 16.522988780858483 33.34471256284642 23.604393249858347 -0.6335284348137895 -0.6175383768065742 -0.46614169031903985 -0.5621234145562001 -0.04662041885329827 0.8257383383091896 -0.5316568339540728 0.7851578756638977 -0.31759742000351143 2.229999502590218 1.552008745720179 7.835194052899765 plane 14.85657248488485 32.987446195225246 25.51074040653947 -0.8209751812105333 -0.5699133849341006 -0.03461914945933369 -0.20818452937665108 0.24233410806608618 0.9475934686330615 -0.5316568005438794 0.7851578909625567 -0.317597438111008",
    );
    let result = answered(
        &case,
        &[(
            3.541_791_817_728_674,
            (2.2977533870121314, 5.983144625815329),
        )],
    );
    assert!(result.overlaps().is_empty(), "{result:?}");
}

// Crossings next to a range end.

#[test]
fn test_an_ellipse_crossing_a_sphere_just_after_its_range_start_meets_it() {
    // 0.415 tol off the sphere at the range start 5.8352653, crossing it
    // at 5.8353998: the only crossing in the range.
    let case = case(
        "1e-09 ellipse -0.13362558190006082 -0.45843216711014245 -0.3040457101420188 -0.923130526195087 -0.0956620053016077 -0.37239604233726376 0.08757812370616176 0.8907770303371348 -0.4459219152181955 0.3743796253201958 -0.4442578789007917 -0.8139255698033324 0.02364931211655822 0.019360432824401436 5.8352653015634415 8.591824116534195 sphere -0.1679197588942597 -0.4781345530638603 -0.3115594933784246 -0.05542063063640358 -0.5004841207231285 -0.863970021820121 0.9983283915466504 -0.04198928632341793 -0.0397155192075846 -0.016400497911384197 -0.8647268613487424 0.5019745799641768 0.01753915284653924",
    );
    answered(
        &case,
        &[(5.835399779431069, (5.8352653015634415, 5.835513702294462))],
    );
}

#[test]
fn test_a_circle_crossing_a_cylinder_just_after_its_range_start_meets_it() {
    // Scale 1000: crosses the cylinder at 4.5404688, 2,904 tol of arc
    // after the range start 4.5403558, the only crossing in the range.
    let case = case(
        "9.999999999999999e-05 circle -32565.755796131914 -19059.673148682024 15053.280172350858 -0.20233058359346442 0.6992484152177147 -0.6856485898463166 -0.8719885755278126 -0.44731213815080906 -0.19886622441211046 -0.44575582900474164 0.5576410179304119 0.7002415554862691 2568.512938303988 4.540355779496725 5.6349771389037855 cylinder -30555.093285203908 -17788.637855903333 16242.210784534067 -0.5384678694153493 -0.7355317868969364 -0.4111512423324222 -0.03229912937878754 0.5055863287716474 -0.8621712303252644 0.8420267928330232 -0.4509716782941114 -0.29599902960639224 346.6036344301099",
    );
    answered(
        &case,
        &[(4.540468829643148, (4.5404107384827, 4.540505922431827))],
    );
}

#[test]
fn test_an_arc_crossing_a_cylinder_near_its_range_start_meets_it() {
    // Scale 1000: starts 0.259 tol off the cylinder and crosses it at
    // 4.7032403, 1,271 tol of arc after the range start.
    let case = case(
        "9.999999999999999e-05 circle 34255.003679980335 49009.09007041684 32398.43668341298 -0.41528181997740304 -0.17322222674472249 0.8930481902774652 -0.2460712061715227 0.9664956759906539 0.07304156203601472 -0.8757796363752401 -0.1894206125345628 -0.44399308559648004 208.58863545184258 4.70263082762638 7.372384680927768 cylinder 33715.57894230153 49519.72193704033 32066.88006356494 0.5907808274747763 -0.13158253111396345 -0.7960301824641208 0.15576062072720853 0.986652444798293 -0.047492970050590326 0.7916543708708323 -0.095932219192482 0.6033907244911147 654.2175781524497",
    );
    answered(
        &case,
        &[(4.703240289073437, (4.70263082762638, 4.703975281673642))],
    );
}

// Near-tangent crossings.

#[test]
fn test_a_hyperbola_near_tangent_to_a_cylinder_meets_it_at_both_crossings() {
    // Scale 1000: crosses at -1.0934874 and -1.0929732 and goes 1.378 tol
    // to the other side between.
    let case = case(
        "9.999999999999999e-05 hyperbola 42654.93689106651 4895.243074155115 -13087.23959477582 -0.25077888609826643 -0.9665246005414404 0.054223120857451755 -0.3556639473726574 0.14408822721087644 0.9234401655324109 -0.9003405504733264 0.21229408688759083 -0.3798922397811671 1587.168400201752 339.1972656662582 -2.4054743097445974 -0.5073381505650034 cylinder 42800.8456104958 1595.686287871537 -13457.010399386461 0.2868695450051311 0.7009656860047131 -0.6529570975129154 -0.8708236604413988 -0.09323203526782402 -0.48267374075586766 -0.39921424894909796 0.7070748861639488 0.5836720729932574 508.56934230703354",
    );
    let result = answered(
        &case,
        &[
            (-1.093_487_350_564_624, (-1.0934874, -1.0934873)),
            (-1.0929731682739345, (-1.0929732, -1.0929731)),
        ],
    );
    assert_eq!(result.hits().len(), 2, "{result:?}");
}

#[test]
fn test_a_circle_near_tangent_to_a_cylinder_meets_it_at_both_crossings() {
    // Scale 1000: crosses the cylinder at 0.59997128 and 0.60033687, and
    // goes 1.460 tol inside between.
    let case = case(
        "9.999999999999999e-05 circle 8601.517828156959 43708.659037376194 -40194.85966410438 0.2691762998002174 0.645628367782371 0.7146384612799224 -0.06085198856439062 -0.7291418707090261 0.6816517937090029 0.9611665595065315 -0.22697167905625004 -0.15697994073372515 2747.1604615325846 -0.7357408905683118 1.1684900775478886 cylinder 8510.298755045496 44074.182489303865 -37615.67687313827 0.9000059564838133 -0.13913053660411667 0.41307623034726537 -0.030136301292300553 -0.9652830577698265 -0.2594617924222245 0.4348345451296115 0.22106856892553584 -0.8729533814558138 591.7891000682523",
    );
    answered(
        &case,
        &[
            (0.5999712761074162, (0.5999712, 0.5999713)),
            (0.6003368688350056, (0.6003368, 0.6003369)),
        ],
    );
}

const HYPERBOLA_NEAR_TANGENT_TO_A_SPHERE: &str = "9.999999999999999e-05 hyperbola -29939.262601249957 -35774.249717622115 19823.628944038195 0.24572165730503817 0.9243934042931142 -0.2917493808573592 0.4935333453119648 0.13973906494061497 0.8584275338050986 0.8342935359910482 -0.35492228421009253 -0.421882054577632 507.7662494980807 1416.448007317553 -1.4313608635105992 -0.46101058678965434 sphere -30794.78862753543 -36478.578842390976 18448.399094453664 -0.18861344421905327 -0.97479282062364 -0.1191802228577966 -0.13966168593084102 -0.09349968018128758 0.9857750368562556 -0.9720697413986206 0.20257533578055575 -0.11850591204920485 1217.5949644163823";

#[test]
fn test_a_hyperbola_near_tangent_to_a_sphere_meets_it_twice_at_every_scale() {
    // Crosses at -0.8756775 and -0.8751786 and goes 1.19 tol to the other
    // side between (#542: two points at a scale of 2^-10, nothing as
    // given).
    for scale in [1.0, 2f64.powi(-10), 2f64.powi(10)] {
        let case = case_scaled(HYPERBOLA_NEAR_TANGENT_TO_A_SPHERE, scale);
        let result = answered(
            &case,
            &[
                (-0.8756774956621326, (-0.8756775, -0.8756774)),
                (-0.8751785849738216, (-0.8751786, -0.8751785)),
            ],
        );
        assert_eq!(result.hits().len(), 2, "scale {scale}: {result:?}");
    }
}

// The same answer, scaled, at every scale (ADR 0051, #542).

/// The answer of `row` at a scale of 2^-10 and 2^10 is the answer as
/// given, scaled: the same multiplicities and overlaps, and the same
/// parameters (scaled where they are lengths) to a rounding of the
/// stretch they stand for.
fn assert_scale_invariant(row: &str) {
    let given = case(row);
    let reference = given.curve.intersect(&given.surface, given.tol);
    for power in [-10, 10] {
        let scale = 2f64.powi(power);
        let moved = case_scaled(row, scale);
        let result = moved.curve.intersect(&moved.surface, moved.tol);
        let unit = if parameter_is_length(given.kind) {
            scale
        } else {
            1.0
        };
        let (expected, got) = (hits(&reference), hits(&result));
        assert_eq!(
            expected.len(),
            got.len(),
            "2^{power}: {reference:?} against {result:?}"
        );
        for (&(t, m), &(s, n)) in expected.iter().zip(&got) {
            assert_eq!(m, n, "2^{power}: {reference:?} against {result:?}");
            assert!(
                (t * unit - s).abs() <= 1e-9 * (1.0 + s.abs()),
                "2^{power}: {t} against {s}"
            );
        }
        assert_eq!(
            reference.overlaps().len(),
            result.overlaps().len(),
            "2^{power}: {reference:?} against {result:?}"
        );
    }
}

#[test]
fn test_near_contacts_answer_alike_at_every_scale() {
    for row in [
        HYPERBOLA_ALONG_A_CONE,
        HYPERBOLA_NEAR_TANGENT_TO_A_SPHERE,
        "9.999999999999999e-05 parabola 22958.499306703347 11583.645259236342 39362.79803687847 -0.508874254010521 0.08853078108966266 0.8562764123838109 0.3744887588138449 -0.8728766733230451 0.31280102731698306 0.7751162255605941 0.4798422803048398 0.4110306836533618 155.68604614427338 -1631.5581559446284 3482.838201459933 plane 23492.736861840156 10596.819452179965 39507.37249071885 -0.4275924710186976 0.8773277050338361 -0.21785494419036405 -0.4651446198470246 -0.006890723790074492 0.8852078855009234 0.7751162244176619 0.47984228232379783 0.4110306834517315",
    ] {
        assert_scale_invariant(row);
    }
}
