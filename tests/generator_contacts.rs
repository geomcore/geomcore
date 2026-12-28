//! Surfaces that stay within confusion of each other along a generator
//! without crossing there meet in a tangent curve, beside the curve they
//! cross along elsewhere (#616).

use geomcore::prelude::*;
use geomcore::{
    Cone, Frame, IntersectionCurve, Plane, Point, SurfaceSurfaceIntersection, Tolerance, Vector,
};

fn frame([origin, x, y, z]: [[f64; 3]; 4]) -> Frame {
    let vector = |[x, y, z]: [f64; 3]| Vector::new(x, y, z);
    let origin = Point::new(origin[0], origin[1], origin[2]);
    Frame::from_axes(origin, vector(x), vector(y), vector(z)).unwrap()
}

/// A plane and a cone of a sweep of nearly tangent pairs, turned 4e-12 to
/// 3e-11 rad past the angle at which the plane holds a generator, read with
/// a confusion of 1e-7 per 8 units of extent.
struct Pair {
    plane: Plane,
    cone: Cone,
    extent: f64,
}

impl Pair {
    fn new(plane: [[f64; 3]; 4], cone: [[f64; 3]; 4], (angle, radius): (f64, f64)) -> Pair {
        Pair {
            plane: Plane::from_frame(frame(plane)),
            cone: Cone::from_frame(frame(cone), angle, radius).unwrap(),
            extent: if radius > 10.0 { 8000.0 } else { 8.0 },
        }
    }

    fn tolerance(&self) -> Tolerance {
        Tolerance::new(self.extent / 8.0 * 1e-7, 1e-12, 1e-9).unwrap()
    }

    /// The tangent curves of `result`, each checked to stay within
    /// confusion of both surfaces along its range.
    fn tangent_curves<'r>(
        &self,
        result: &'r SurfaceSurfaceIntersection,
    ) -> Vec<&'r IntersectionCurve> {
        let tol = self.tolerance();
        let curves: Vec<_> = result.curves().iter().filter(|c| c.tangent).collect();
        for curve in &curves {
            let (start, end) = curve.parameter_range;
            for step in 0..=16 {
                let point = curve
                    .curve
                    .point_at(start + (end - start) * f64::from(step) / 16.0);
                assert!(self.plane.contains(point, tol), "{point:?} off the plane");
                assert!(self.cone.contains(point, tol), "{point:?} off the cone");
            }
        }
        curves
    }
}

fn cones_with_a_reference_circle() -> [Pair; 4] {
    [
        Pair::new(
            [
                [-12.11908546073677, -38.635332602562876, -5.330165315465607],
                [-0.3111661173649558, 0.679479672760712, -0.6644418873829481],
                [
                    -0.46934133342740514,
                    0.49806958315291344,
                    0.7291401806747921,
                ],
                [0.8263742252397541, 0.538733760444692, 0.16392551728305538],
            ],
            [
                [-12.951762064308515, -36.80146207439783, -4.43217329314304],
                [
                    -0.26582637439510665,
                    -0.6114365529609782,
                    -0.7453064338774688,
                ],
                [0.26233277826214685, 0.6980662211124549, -0.6662469995362384],
                [
                    0.9276410146846764,
                    -0.37262433179406595,
                    -0.02516456297673303,
                ],
            ],
            (0.5964490610236404, 0.5403724186212842),
        ),
        Pair::new(
            [
                [3.5719580790137897, -25.5133151226973, 5.711907105058437],
                [-0.26701946488465994, 0.4531178865787405, -0.850520303246857],
                [
                    0.8921304545997308,
                    -0.21751771220419427,
                    -0.39596628247002436,
                ],
                [
                    -0.36442263561473187,
                    -0.8645057696394335,
                    -0.34615880302506163,
                ],
            ],
            [
                [4.081555866005023, -25.2605690938628, 3.7904484646522256],
                [
                    -0.39181333343306396,
                    -0.09197338516256738,
                    -0.9154360754120456,
                ],
                [0.7453473457456282, -0.6150572280638728, -0.2572196345466888],
                [-0.5393882144930657, -0.7830999314443355, 0.3095397412899662],
            ],
            (0.873233177817392, 0.40619533246550443),
        ),
        Pair::new(
            [
                [3555.754332040614, 30732.978518741304, 25835.661733867382],
                [-0.9285529002790285, 0.1467184236834201, -0.3409739220750716],
                [
                    -0.36744366842788345,
                    -0.2329507278818187,
                    0.9003994163212182,
                ],
                [0.05267505971201421, 0.9613571982001192, 0.2702178298209658],
            ],
            [
                [6016.204904924987, 30894.15083152518, 25793.198357367848],
                [-0.2924909348766935, -0.6805850841495474, 0.671753672299684],
                [0.34462684610619115, 0.5802485005082011, 0.7379322561054531],
                [-0.8920097476809643, 0.4473428449088435, 0.06483046468293197],
            ],
            (0.412158436274646, 298.0318148505955),
        ),
        Pair::new(
            [
                [-29959.711346852902, 16208.29309149164, -32188.29310743331],
                [-0.11283380517745845, 0.4573646498031144, 0.8820918940335241],
                [0.8008145054806919, 0.5673861668554193, -0.19175261529593068],
                [-0.5881876063135727, 0.6847558066724142, -0.4302845860677802],
            ],
            [
                [-29801.2959371952, 15428.640623470596, -32739.473699573242],
                [-0.4966925285760171, 0.661426920523485, 0.5619706049817749],
                [
                    -0.7947945016943583,
                    -0.6067662723676719,
                    0.011678646901807126,
                ],
                [0.3487093806211404, -0.4408504502933618, 0.8270747537816404],
            ],
            (1.0408989782049818, 771.3701739745245),
        ),
    ]
}

/// The pair of the sweep whose cone is placed at its apex.
fn cone_placed_at_its_apex() -> Pair {
    Pair::new(
        [
            [3.3645174214009117, 22.46893669116797, -33.289572488029705],
            [-0.05505095884796907, 0.9186476135969102, 0.3912236623245343],
            [-0.6089775250916531, 0.279615344528301, -0.7422678984285691],
            [-0.7912747726694971, -0.2791089771702472, 0.5440426573347115],
        ],
        [
            [4.267868452086409, 23.05747178770851, -31.673772171096648],
            [0.9315074204130626, 0.20989532811310604, 0.2970486104187221],
            [0.0701437149636338, -0.9050263609358169, 0.4195320551070838],
            [0.3568946412689643, -0.3699611293738361, -0.8577616089485082],
        ],
        (0.7020721343716899, 0.0),
    )
}

#[test]
fn test_a_plane_a_hair_past_tangent_touches_the_cone_between_the_branches_of_its_hyperbola() {
    for pair in cones_with_a_reference_circle() {
        let tol = pair.tolerance();
        for result in [
            pair.plane.intersect(&pair.cone, tol),
            pair.cone.intersect(&pair.plane, tol),
        ] {
            assert!(result.is_complete());
            assert_eq!(result.curves().len(), 3, "the two branches and the contact");
            let tangent = pair.tangent_curves(&result);
            assert_eq!(tangent.len(), 1);
            // From the apex out past the region the pair is read in.
            let (start, end) = tangent[0].parameter_range;
            let ends = [start, end].map(|t| tangent[0].curve.point_at(t));
            let from_apex = ends.map(|end| end.distance(pair.cone.apex()));
            assert!(from_apex[0].min(from_apex[1]) <= 2.0 * tol.confusion);
            assert!(ends[0].distance(ends[1]) > pair.extent);
        }
    }
}

#[test]
fn test_trimmed_faces_touch_along_a_generator_a_hair_past_tangent() {
    let mut pairs = Vec::from(cones_with_a_reference_circle());
    // Untrimmed, a cone placed at its apex is judged across the model
    // (ADR 0062), so the contact is read only once trimmed.
    pairs.push(cone_placed_at_its_apex());
    for pair in pairs {
        let tol = pair.tolerance();
        let extent = pair.extent;
        let face = pair
            .plane
            .trimmed((-extent, extent), (-extent, extent))
            .unwrap();
        let result = face.intersect(&pair.cone, tol);
        assert!(result.is_complete());
        let tangent = pair.tangent_curves(&result);
        assert_eq!(tangent.len(), 1);
        let (start, end) = tangent[0].parameter_range;
        let length = tangent[0]
            .curve
            .point_at(start)
            .distance(tangent[0].curve.point_at(end));
        assert!(length > 0.5 * extent, "{length}");
    }
}
