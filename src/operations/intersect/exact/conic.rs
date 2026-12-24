//! Exact intersections of a conic with a quadric or with another conic.
//!
//! Every pair is solved the same way. The quadric's section by the
//! conic's plane, or the other conic's implicit equation when the two are
//! coplanar, is an [`ImplicitConic`] in the conic's frame coordinates
//! `(α, β)`; substituting the conic's parametrization into it gives one
//! equation in the curve parameter:
//!
//! - circle or ellipse, `(a cos t, b sin t)`: a double-angle trigonometric
//!   equation, first order when the section has no second-degree terms
//!   left (a plane, or a sphere cut by a circle);
//! - parabola, `(t²/4f, t)`: a quartic in `t`, quadratic for a plane;
//! - hyperbola, `(a cosh t, b sinh t)`: a quartic in `u = eᵗ`, quadratic
//!   for a plane.
//!
//! Each quadric writes its section once and each conic its substitution
//! once, instead of one derivation per pair. The same module decides when
//! the whole conic lies on the quadric and keeps only hits verified on it.
//!
//! Two conics in crossing planes can only meet on the line where the
//! planes cross: the hits of one conic on the other's plane, kept when
//! they lie on the other conic.

use super::near_section::{NEAR, closed_reads_near, near_over_range, read_stretches};
use super::nearest_approach::{
    NearestApproach, approaches_over_humps, nearest_approaches, nearly_coplanar,
};
use crate::Direction;
use crate::geometry::curves::{ParametricCurve, PointExtrema};
use crate::geometry::surfaces::ParametricSurface;
use crate::math::numeric::{
    QuadraticSolution, RealRoot, quadratic_roots, roots_with_tangency, solve_quadratic, solve_trig,
    solve_trig_linear,
};
use crate::operations::intersect::implicit::{Implicit, QuadricEquation};
use crate::operations::intersect::one_contact::curves_stay_together;
use crate::operations::intersect::results::sort_by_parameter;
use crate::operations::intersect::{
    ConicConicIntersection, ConicSurfaceHit, ConicSurfaceIntersection, CurveCurveHit,
};
use crate::{
    Circle, Cone, Cylinder, Ellipse, Frame, Hyperbola, InlineList, IntersectExact, Parabola, Plane,
    Point, Sphere, Tolerance, Torus,
};

/// The shape of a conic in its own frame: what its parametrization
/// substitutes into a section.
#[derive(Debug, Clone, Copy)]
pub(crate) enum ConicShape {
    /// `(a cos t, b sin t)` about the center; a circle has `a = b`.
    Ellipse { a: f64, b: f64 },
    /// `(t²/4f, t)` about the apex.
    Parabola { focal: f64 },
    /// `(a cosh t, b sinh t)` about the center.
    Hyperbola { a: f64, b: f64 },
}

impl ConicShape {
    /// One Newton step on the squared distance from `(x, y)`, a point in
    /// the conic's own plane coordinates, from `t`, its parameter as
    /// `parameter_of` inverts it. A point's offset from the plane is
    /// orthogonal to every derivative, so it does not enter. That
    /// inversion gives the step its trigonometric values without a sine:
    /// `t = atan2(y / b, x / a)` on an ellipse, `sinh t = y / b` on a
    /// hyperbola.
    #[inline]
    fn foot_step(self, t: f64, x: f64, y: f64) -> f64 {
        let (point, first, second) = match self {
            ConicShape::Ellipse { a, b } => {
                let (u, v) = (x / a, y / b);
                let length = (u * u + v * v).sqrt();
                if length == 0.0 {
                    return t;
                }
                let (cos, sin) = (u / length, v / length);
                let point = (a * cos, b * sin);
                (point, (-a * sin, b * cos), (-point.0, -point.1))
            }
            ConicShape::Parabola { focal } => (
                (t * t / (4.0 * focal), t),
                (t / (2.0 * focal), 1.0),
                (1.0 / (2.0 * focal), 0.0),
            ),
            ConicShape::Hyperbola { a, b } => {
                let sinh = y / b;
                let cosh = (1.0 + sinh * sinh).sqrt();
                let point = (a * cosh, b * sinh);
                (point, (a * sinh, b * cosh), point)
            }
        };
        let offset = (point.0 - x, point.1 - y);
        let slope = offset.0 * first.0 + offset.1 * first.1;
        let curvature =
            first.0 * first.0 + first.1 * first.1 + offset.0 * second.0 + offset.1 * second.1;
        if curvature > 0.0 {
            t - slope / curvature
        } else {
            t
        }
    }

    /// Five distinct parameters, enough to decide whether the whole conic
    /// lies on a quadric (see [`conic_lies_on`]).
    fn samples(self) -> [f64; 5] {
        match self {
            ConicShape::Ellipse { .. } => CLOSED_CONIC_SAMPLES,
            ConicShape::Parabola { focal: f } => [-8.0 * f, -4.0 * f, 0.0, 4.0 * f, 8.0 * f],
            ConicShape::Hyperbola { .. } => [-1.0, -0.5, 0.0, 0.5, 1.0],
        }
    }

    /// How far the conic reaches from its origin: the lever arm of a turn
    /// about it (ADR 0006). Parabolas and hyperbolas are unbounded.
    pub(crate) fn extent(self) -> f64 {
        match self {
            ConicShape::Ellipse { a, b } => a.max(b),
            ConicShape::Parabola { .. } | ConicShape::Hyperbola { .. } => f64::INFINITY,
        }
    }

    /// The least radius of curvature, at the end of the major axis or at
    /// the apex.
    pub(crate) fn least_radius(self) -> f64 {
        match self {
            ConicShape::Ellipse { a, b } => {
                let (long, short) = (a.max(b), a.min(b));
                short * short / long
            }
            ConicShape::Parabola { focal } => 2.0 * focal,
            ConicShape::Hyperbola { a, b } => b * b / a,
        }
    }

    /// The implicit equation in the conic's own frame coordinates.
    fn implicit(self) -> ImplicitConic {
        match self {
            ConicShape::Ellipse { a, b } => ImplicitConic::ellipse(a, b),
            ConicShape::Parabola { focal } => ImplicitConic::parabola(focal),
            ConicShape::Hyperbola { a, b } => ImplicitConic::hyperbola(a, b),
        }
    }

    /// Which of two coplanar conics substitutes into the other's implicit
    /// equation: the lower rank. A bounded angle (the trigonometric
    /// equation) beats a polynomial parameter, which beats `u = eᵗ`.
    fn rank(self) -> u8 {
        match self {
            ConicShape::Ellipse { .. } => 0,
            ConicShape::Parabola { .. } => 1,
            ConicShape::Hyperbola { .. } => 2,
        }
    }
}

/// A conic: a curve with a frame (origin at the center, or at the apex for
/// a parabola) and a [`ConicShape`] in it.
pub(crate) trait Conic: PointExtrema {
    fn frame(&self) -> Frame;
    fn shape(&self) -> ConicShape;
    /// The parameter to report for a hit found at `t`: in the curve's
    /// bounds, with the seam of a closed conic snapped to their start.
    #[inline]
    fn parameter_in_bounds(&self, t: f64, _tol: Tolerance) -> f64 {
        t
    }

    /// The parameter of the foot of `point`, a point within a few
    /// tolerances of the conic. `parameter_of` inverts the conic's
    /// equation, which is exact on the curve only: off it, the parameter
    /// can map several tolerances from `point`. One Newton step on the
    /// squared distance takes it to the foot, at a fraction of the cost of
    /// [`project_point`](PointExtrema::project_point).
    #[inline]
    fn foot_parameter(&self, point: Point, tol: Tolerance) -> f64 {
        let frame = self.frame();
        let w = point - frame.origin();
        self.shape().foot_step(
            self.parameter_of(point, tol),
            w.dot(frame.x_direction()),
            w.dot(frame.y_direction()),
        )
    }
}

impl Conic for Circle {
    #[inline]
    fn frame(&self) -> Frame {
        Circle::frame(self)
    }
    #[inline]
    fn parameter_in_bounds(&self, t: f64, tol: Tolerance) -> f64 {
        Circle::parameter_in_bounds(self, t, tol)
    }
    /// The angle of `point` about the centre, already its foot's.
    #[inline]
    fn foot_parameter(&self, point: Point, tol: Tolerance) -> f64 {
        self.parameter_of(point, tol)
    }
    #[inline]
    fn shape(&self) -> ConicShape {
        ConicShape::Ellipse {
            a: self.radius(),
            b: self.radius(),
        }
    }
}

impl Conic for Ellipse {
    #[inline]
    fn frame(&self) -> Frame {
        Ellipse::frame(self)
    }
    #[inline]
    fn parameter_in_bounds(&self, t: f64, tol: Tolerance) -> f64 {
        Ellipse::parameter_in_bounds(self, t, tol)
    }
    #[inline]
    fn shape(&self) -> ConicShape {
        ConicShape::Ellipse {
            a: self.major_radius(),
            b: self.minor_radius(),
        }
    }
}

impl Conic for Parabola {
    #[inline]
    fn frame(&self) -> Frame {
        Parabola::frame(self)
    }
    #[inline]
    fn shape(&self) -> ConicShape {
        ConicShape::Parabola {
            focal: self.focal_distance(),
        }
    }
}

impl Conic for Hyperbola {
    #[inline]
    fn frame(&self) -> Frame {
        Hyperbola::frame(self)
    }
    #[inline]
    fn shape(&self) -> ConicShape {
        ConicShape::Hyperbola {
            a: self.major_radius(),
            b: self.minor_radius(),
        }
    }
}

/// A plane, sphere, cylinder or cone, through its section by a plane
/// (see [`QuadricEquation`]).
pub(crate) trait Quadric:
    ParametricSurface + Implicit<Equation: QuadricEquation> + Sized
{
    /// Whether every section is first degree, which only the plane's is.
    const LINEAR: bool = false;

    /// For a circle or ellipse of semi-axes `a`, `b` centered at `origin`
    /// whose section leaves a first-order trigonometric equation, the
    /// number of equation units per unit of distance for
    /// [`solve_trig_linear`]; `None` when the double-angle terms remain.
    fn linear_trig_scale(&self, _origin: Point, _a: f64, _b: f64) -> Option<f64> {
        None
    }

    /// Whether the whole unbounded conic lies on the surface, for a conic
    /// whose stretches are not read (a plane's test is exact and goes
    /// first). Only an ellipse or a circle can lie on a sphere or a
    /// cylinder, and those are read by their stretches: by default none
    /// does.
    fn holds<C: Conic>(&self, _conic: &C, _tol: Tolerance) -> bool {
        false
    }

    /// Whether the circle or ellipse `conic` reads as within `distance`
    /// of the surface all along, to read its stretches
    /// ([`near_section`]): by default at its five samples.
    #[inline]
    fn reads_within<C: Conic>(&self, conic: &C, distance: f64) -> bool {
        let equation = self.equation();
        conic
            .shape()
            .samples()
            .iter()
            .all(|&t| equation.signed_distance(conic.point_at(t)).abs() <= distance)
    }
}

impl Quadric for Plane {
    const LINEAR: bool = true;

    #[inline]
    fn linear_trig_scale(&self, _origin: Point, _a: f64, _b: f64) -> Option<f64> {
        Some(1.0)
    }

    /// Any conic lies on a plane when both its centre offset and the
    /// farthest point its tilt can move are together within confusion.
    // Left to `#[inline]`, whether it is inlined into
    // `intersect_conic_quadric` turns on changes elsewhere in the crate,
    // 4–7% of the plane's conic intersections.
    #[inline(always)]
    fn holds<C: Conic>(&self, conic: &C, tol: Tolerance) -> bool {
        lies_in_plane(self, conic.frame(), conic.shape().extent(), tol)
    }

    /// Along an ellipse the distance to a plane is `E + C cos t + D sin t`,
    /// farthest at `|E| + hypot(C, D)`: no sample can miss a dip. Compared
    /// squared, without the root.
    #[inline]
    fn reads_within<C: Conic>(&self, conic: &C, distance: f64) -> bool {
        let ConicShape::Ellipse { a, b } = conic.shape() else {
            return false;
        };
        let (frame, normal) = (conic.frame(), self.normal_direction());
        let room = distance - (frame.origin() - self.frame().origin()).dot(normal).abs();
        let (c, d) = (
            a * frame.x_direction().dot(normal),
            b * frame.y_direction().dot(normal),
        );
        room >= 0.0 && c * c + d * d <= room * room
    }
}

impl Quadric for Sphere {
    /// On a circle, `α² + β²` is constant, so the section's second-degree
    /// terms fold into the constant.
    #[inline]
    fn linear_trig_scale(&self, _origin: Point, a: f64, b: f64) -> Option<f64> {
        if a == b {
            // `|p-c|²-r²` moves by `2|p-c|` per unit of distance from the
            // sphere, `2r` where the conic meets it.
            Some(2.0 * self.radius())
        } else {
            None
        }
    }
}

impl Quadric for Cylinder {}

impl Quadric for Cone {
    /// A cone holds the circles and ellipses that are its plane sections,
    /// and also parabolas and hyperbolas. A circle or an ellipse reaches
    /// this only when its stretches were not read, a sample more than a
    /// few tolerances from the cone: it does not lie on it. An unbounded
    /// parabola or hyperbola lies on it when five samples do.
    // Left to the compiler, whether it is inlined into
    // `intersect_conic_quadric` turns on changes elsewhere in the crate:
    // 2% of a hyperbola against a cone, its points' `sinh` and `cosh`
    // computed again when it is not.
    #[inline(always)]
    fn holds<C: Conic>(&self, conic: &C, tol: Tolerance) -> bool {
        let shape = conic.shape();
        !matches!(shape, ConicShape::Ellipse { .. })
            && conic_lies_on(conic, self, shape.samples(), tol)
    }
}

impl ImplicitConic {
    /// The same conic in coordinates `(α, β)` of the same plane, where its
    /// own coordinates are `u = u0 + p*α + q*β` and `v = v0 + r*α + s*β`.
    #[inline]
    fn pulled_back(&self, (u0, p, q): (f64, f64, f64), (v0, r, s): (f64, f64, f64)) -> Self {
        let (a2, b2, c2, d1, e1) = (self.a2, self.b2, self.c2, self.d1, self.e1);
        ImplicitConic {
            a2: a2 * p * p + b2 * r * r + c2 * p * r,
            b2: a2 * q * q + b2 * s * s + c2 * q * s,
            c2: 2.0 * (a2 * p * q + b2 * r * s) + c2 * (p * s + q * r),
            d1: 2.0 * (a2 * u0 * p + b2 * v0 * r) + c2 * (u0 * r + v0 * p) + d1 * p + e1 * r,
            e1: 2.0 * (a2 * u0 * q + b2 * v0 * s) + c2 * (u0 * s + v0 * q) + d1 * q + e1 * s,
            f0: a2 * u0 * u0 + b2 * v0 * v0 + c2 * u0 * v0 + d1 * u0 + e1 * v0 + self.f0,
        }
    }

    /// Coefficients `(a2, b2, c1, d1, e)` of
    /// `a2*cos2t + b2*sin2t + c1*cos t + d1*sin t + e = 0` for the ellipse
    /// `(a cos t, b sin t)` substituted into the implicit equation (see
    /// [`solve_trig`]).
    #[inline]
    fn ellipse_substitute(&self, a: f64, b: f64) -> (f64, f64, f64, f64, f64) {
        let (qa, qb) = (self.a2 * a * a, self.b2 * b * b);
        (
            (qa - qb) / 2.0,
            self.c2 * a * b / 2.0,
            self.d1 * a,
            self.e1 * b,
            self.f0 + (qa + qb) / 2.0,
        )
    }

    /// Ascending coefficients of the quartic in `t` for the parabola
    /// `(t²/4f, t)` substituted into the implicit equation.
    #[inline]
    fn parabola_substitute(&self, focal: f64) -> [f64; 5] {
        let k = 1.0 / (4.0 * focal);
        [
            self.f0,
            self.e1,
            self.b2 + self.d1 * k,
            self.c2 * k,
            self.a2 * k * k,
        ]
    }

    /// Ascending coefficients of the quartic in `u = eᵗ` for the hyperbola
    /// `(a cosh t, b sinh t)` substituted into the implicit equation and
    /// multiplied by `4u²`.
    #[inline]
    fn hyperbola_substitute(&self, a: f64, b: f64) -> [f64; 5] {
        let (qa, qb, qc) = (self.a2 * a * a, self.b2 * b * b, self.c2 * a * b);
        let (da, eb) = (2.0 * self.d1 * a, 2.0 * self.e1 * b);
        [
            qa + qb - qc,
            da - eb,
            2.0 * (qa - qb) + 4.0 * self.f0,
            da + eb,
            qa + qb + qc,
        ]
    }
}

/// Intersects a conic with a quadric: [`ConicSurfaceIntersection::Coincident`]
/// when the whole conic lies on it, else the hits verified on it.
#[inline]
pub(crate) fn intersect_conic_quadric<C: Conic, S: Quadric>(
    conic: &C,
    quadric: &S,
    tol: Tolerance,
) -> ConicSurfaceIntersection {
    intersect_conic_quadric_in(conic, quadric, None, tol)
}

/// [`intersect_conic_quadric`] for the conic restricted to `range`.
///
/// A conic within a few tolerances of the quadric is read by its
/// stretches within the tolerance ([`near_section`]): over the range,
/// each contact at its parameter in it, the range wholly within the
/// tolerance an overlap; or, without a range, around a closed conic. Its
/// samples are those of the range, or of the turn. Every other answer is
/// over the whole conic, its hits clipped to the range by the caller.
#[inline]
pub(crate) fn intersect_conic_quadric_in<C: Conic, S: Quadric>(
    conic: &C,
    quadric: &S,
    range: Option<(f64, f64)>,
    tol: Tolerance,
) -> ConicSurfaceIntersection {
    // A plane's test is exact, so it goes first: a conic lying in the
    // plane need not read its stretches. Another surface's samples can
    // miss where the conic leaves it.
    if S::LINEAR && quadric.holds(conic, tol) {
        return ConicSurfaceIntersection::Coincident;
    }
    match range {
        Some(range) => {
            if let Some(near) = near_over_range(conic, quadric, range, tol) {
                return near;
            }
        }
        None => {
            if matches!(conic.shape(), ConicShape::Ellipse { .. })
                && quadric.reads_within(conic, NEAR * tol.confusion)
            {
                return read_stretches(conic, quadric, None, tol);
            }
            // An unbounded conic has no stretch to read: its samples
            // decide whether it lies on the quadric.
            if !S::LINEAR && quadric.holds(conic, tol) {
                return ConicSurfaceIntersection::Coincident;
            }
        }
    }
    let frame = conic.frame();
    let origin = frame.origin();
    let section = quadric.equation().section(
        origin,
        frame.x_direction().vector(),
        frame.y_direction().vector(),
    );
    let touches = |t: f64| quadric.contains(conic.point_at(t), tol);
    let candidates = section_candidates(
        conic,
        section,
        S::LINEAR,
        |a, b| quadric.linear_trig_scale(origin, a, b),
        touches,
        tol,
    );
    let mut hits = verify_conic_hits(conic, quadric, &candidates, tol);
    if hits.is_empty() {
        return ConicSurfaceIntersection::Empty;
    }
    for h in &mut hits {
        h.parameter = conic.parameter_in_bounds(h.parameter, tol);
    }
    hits.sort_unstable_by(|x, y| x.parameter.total_cmp(&y.parameter));
    ConicSurfaceIntersection::Hits(hits)
}

/// Intersects a circle with a torus: [`ConicSurfaceIntersection::Coincident`]
/// when the whole circle lies on it, else the hits verified on it.
///
/// With `Q` the circle point less the torus centre, the torus is
/// `(|Q|² + R² − r²)² − 4R²|Q|² + 4R²(Q·a)² = 0`. Along the circle
/// `c + ρ (cos t x + sin t y)`, both `|Q|²` and `Q·a` are first-degree
/// trigonometric polynomials `k0 + k1 cos t + k2 sin t`, so the equation
/// is `A cos 2t + B sin 2t + C cos t + D sin t + E = 0`: a quartic in
/// `tan(t/2)`, at most four hits. The torus being bicircular, the other
/// four points Bezout allows a circle and a quartic surface lie at the
/// circular points at infinity. A circle on the torus (a tube, latitude or
/// Villarceau circle) makes the equation vanish: one within a few
/// tolerances of the torus is read by its stretches within the tolerance,
/// as a conic near a quadric is.
pub(crate) fn intersect_circle_torus(
    circle: &Circle,
    torus: &Torus,
    tol: Tolerance,
) -> ConicSurfaceIntersection {
    intersect_circle_torus_in(circle, torus, None, tol)
}

/// [`intersect_circle_torus`] for the circle restricted to `range`: a
/// circle within a few tolerances of the torus, at five samples of the
/// range or of the turn, is read by its stretches within the tolerance
/// ([`near_section`]), as a conic against a quadric is.
pub(crate) fn intersect_circle_torus_in(
    circle: &Circle,
    torus: &Torus,
    range: Option<(f64, f64)>,
    tol: Tolerance,
) -> ConicSurfaceIntersection {
    match range {
        Some(range) => {
            if let Some(near) = near_over_range(circle, torus, range, tol) {
                return near;
            }
        }
        None if closed_reads_near(circle, torus, tol) => {
            return read_stretches(circle, torus, None, tol);
        }
        None => {}
    }
    let frame = circle.frame();
    let [a2, b2, c1, d1, e] = torus.equation().along_circle(
        frame.origin(),
        frame.x_direction().vector(),
        frame.y_direction().vector(),
        circle.radius(),
    );
    let touches = |t: f64| torus.contains(circle.point_at(t), tol);
    let candidates = solve_trig(a2, b2, c1, d1, e, touches);
    let mut hits = verify_conic_hits(circle, torus, &candidates, tol);
    if hits.is_empty() {
        return ConicSurfaceIntersection::Empty;
    }
    for h in &mut hits {
        h.parameter = circle.parameter_in_bounds(h.parameter, tol);
    }
    hits.sort_unstable_by(|x, y| x.parameter.total_cmp(&y.parameter));
    ConicSurfaceIntersection::Hits(hits)
}

/// Intersects two conics: [`ConicConicIntersection::Coincident`] when
/// they are the same curve, else their hits, ordered by the first conic's
/// parameter. The conic of lower [`ConicShape::rank`] substitutes into the
/// other's equation, which yields its parameter; the other's is recovered
/// from the point. The hits come back in the callers' order.
pub(crate) fn intersect_conic_conic<A: Conic, B: Conic>(
    first: &A,
    second: &B,
    tol: Tolerance,
) -> ConicConicIntersection {
    let mut hits = if second.shape().rank() < first.shape().rank() {
        let Some(mut hits) = conic_conic_hits(second, first, tol) else {
            return ConicConicIntersection::Coincident;
        };
        for h in hits.iter_mut() {
            (h.first_parameter, h.second_parameter) = (h.second_parameter, h.first_parameter);
        }
        hits
    } else {
        let Some(hits) = conic_conic_hits(first, second, tol) else {
            return ConicConicIntersection::Coincident;
        };
        hits
    };
    if hits.is_empty() {
        return ConicConicIntersection::Empty;
    }
    sort_by_parameter(&mut hits, |hit| hit.first_parameter);
    ConicConicIntersection::Hits(hits.to_vec())
}

/// Whether the points `first(s)` and `second(t)` stand within the point
/// tolerance of `point`: the true distance between the curves there.
#[inline]
fn stands_together<A: Conic, B: Conic>(
    first: &A,
    s: f64,
    second: &B,
    t: f64,
    point: Point,
    tol: Tolerance,
) -> bool {
    first.point_at(s).distance(second.point_at(t)) <= point_tolerance(point, tol).confusion
}

/// Adds to `hits` each approach of `conic` and `other` farther than
/// confusion from every hit already there, while room remains.
fn keep_approaches<A: Conic, B: Conic>(
    hits: &mut InlineList<CurveCurveHit, 4>,
    approaches: &[NearestApproach],
    conic: &A,
    other: &B,
    tol: Tolerance,
) {
    for near in approaches {
        let in_bounds = |tol: Tolerance| {
            (
                conic.parameter_in_bounds(near.first_parameter, tol),
                other.parameter_in_bounds(near.second_parameter, tol),
            )
        };
        let (mut first_parameter, mut second_parameter) = in_bounds(tol);
        // An approach within confusion of a seam stands on it, unless that
        // takes the curves' points farther than confusion apart: it then
        // keeps the parameters it was found at.
        if !stands_together(
            conic,
            first_parameter,
            other,
            second_parameter,
            near.point,
            tol,
        ) {
            (first_parameter, second_parameter) = in_bounds(Tolerance {
                confusion: 0.0,
                ..tol
            });
        }
        let confusion = point_tolerance(near.point, tol).confusion;
        if hits.len() < 4
            && hits
                .iter()
                .all(|k| k.point.distance(near.point) > confusion)
        {
            hits.push(CurveCurveHit {
                first_parameter,
                point: near.point,
                second_parameter,
                multiplicity: 1,
            });
        }
    }
}

/// Whether a figure placed by `frame` and reaching `extent` from its origin
/// lies in `plane`: its origin's offset and the farthest its tilt can move
/// a point are together within confusion (ADR 0062).
#[inline(always)]
pub(crate) fn lies_in_plane(plane: &Plane, frame: Frame, extent: f64, tol: Tolerance) -> bool {
    let normal = plane.normal_direction();
    let offset = (frame.origin() - plane.frame().origin()).dot(normal).abs();
    let tilt = frame.z_direction().cross(normal).magnitude();
    offset + tilt * tol.reach(extent) <= tol.confusion
}

/// The hits of `conic` on `other` in crossing planes (see
/// [`conic_conic_hits`]). Kept out of line: the coplanar solve stays small.
#[inline(never)]
fn crossing_planes_hits<A: Conic, B: Conic>(
    conic: &A,
    other: &B,
    tol: Tolerance,
) -> InlineList<CurveCurveHit, 4> {
    let mut hits = InlineList::new();
    let (frame, other_frame) = (conic.frame(), other.frame());
    let normal = frame.z_direction();
    let plane = Plane::from_frame(other_frame);
    let hit = |t: f64, p: Point, multiplicity: u32| CurveCurveHit {
        first_parameter: conic.parameter_in_bounds(t, tol),
        point: p,
        second_parameter: other.parameter_in_bounds(other.foot_parameter(p, tol), tol),
        multiplicity,
    };
    // Crossing planes: the hits of `conic` on the other's plane that
    // lie on the other conic. They are tangent only where both conics
    // run along the line the planes share: `conic` grazes the plane
    // and the other conic's tangent lies in `conic`'s plane.
    let along_tolerance = tol.angular_for_extent(other.shape().extent());
    if let ConicSurfaceIntersection::Hits(on_plane) = intersect_conic_quadric(conic, &plane, tol) {
        // The crossings more than confusion from the other conic, and
        // the parameters of those within it but not on it.
        let mut apart: InlineList<(f64, Point), 4> = InlineList::new();
        let mut near_misses: InlineList<(f64, f64), 4> = InlineList::new();
        for h in on_plane {
            if other.contains(h.point, point_tolerance(h.point, tol)) {
                let mut found = hit(h.parameter, h.point, 1);
                // Off the other conic though within confusion: the
                // curves pass near tangency and may come within
                // confusion again, a hump away.
                let off = other.point_at(found.second_parameter).distance(h.point);
                if off > NEAR_MISS * tol.confusion {
                    near_misses.push((h.parameter, found.second_parameter));
                }
                if h.multiplicity >= 2 {
                    let along = other.derivative(found.second_parameter, 1);
                    if along.dot(normal).abs() <= along_tolerance * along.magnitude() {
                        found.multiplicity = h.multiplicity;
                    }
                }
                hits.push(found);
            } else {
                apart.push((h.parameter, h.point));
            }
        }
        // The curves may pass within confusion of each other away from
        // where `conic` crosses the other's plane: searched from each
        // crossing apart, kept where no hit stands already, as the
        // search from a crossing far from the other conic may end at
        // another where they meet.
        let searched = apart.iter().map(|&(parameter, point)| {
            let start = other.foot_parameter(point, tol);
            nearest_approaches(conic, parameter, other, start, tol)
        });
        let beyond_near_misses = near_misses
            .iter()
            .map(|&(parameter, start)| approaches_over_humps(conic, parameter, other, start, tol));
        for approaches in searched.chain(beyond_near_misses) {
            keep_approaches(&mut hits, &approaches, conic, other, tol);
        }
        // Crossing the other's plane only far from the other conic,
        // `conic` may still pass near it where the other crosses
        // `conic`'s plane: searched from there too.
        if hits.is_empty()
            && !apart.is_empty()
            && let ConicSurfaceIntersection::Hits(on_own_plane) =
                intersect_conic_quadric(other, &Plane::from_frame(frame), tol)
        {
            for h in on_own_plane {
                let start = conic.foot_parameter(h.point, tol);
                let approaches = nearest_approaches(conic, start, other, h.parameter, tol);
                keep_approaches(&mut hits, &approaches, conic, other, tol);
            }
        }
    }
    hits
}

/// The hits of `conic` on `other`, with `conic`'s parameter first, or
/// `None` when they are the same curve. The solve yields `conic`'s
/// parameter; `other`'s is recovered from the point.
fn conic_conic_hits<A: Conic, B: Conic>(
    conic: &A,
    other: &B,
    tol: Tolerance,
) -> Option<InlineList<CurveCurveHit, 4>> {
    let mut hits = InlineList::new();
    let (frame, other_frame) = (conic.frame(), other.frame());
    let normal = frame.z_direction();
    let hit = |t: f64, p: Point, multiplicity: u32| CurveCurveHit {
        first_parameter: conic.parameter_in_bounds(t, tol),
        point: p,
        second_parameter: other.parameter_in_bounds(other.foot_parameter(p, tol), tol),
        multiplicity,
    };
    // Coplanar when either conic lies in the other's plane: solving in
    // `conic`'s plane then moves neither by more than the confusion
    // tolerance.
    let plane = Plane::from_frame(other_frame);
    if !plane.holds(conic, tol) && !Plane::from_frame(frame).holds(other, tol) {
        if normal.is_parallel(other_frame.z_direction(), tol.angular) {
            // Distinct parallel planes.
            return Some(hits);
        }
        let mut hits = crossing_planes_hits(conic, other, tol);
        let turn = normal.cross(other_frame.z_direction());
        let least_radius = conic
            .shape()
            .least_radius()
            .min(other.shape().least_radius());
        if nearly_coplanar(turn.dot(turn), least_radius, tol) {
            keep_flattened_approaches(&mut hits, conic, other, tol);
        }
        return Some(hits);
    }
    if same_conic(conic, other, tol) {
        return None;
    }
    let (ox, oy) = (other_frame.x_direction(), other_frame.y_direction());
    let section = section_by_flattened(conic, other);
    let touches = |t: f64| other.contains(conic.point_at(t), tol);
    let candidates = section_candidates(conic, section, false, |_, _| None, touches, tol);
    // The other conic's equation at `conic`'s point at `t`: its sign says
    // on which side of the other conic the point lies.
    let implicit = other.shape().implicit();
    let side = |t: f64| {
        let offset = conic.point_at(t) - other_frame.origin();
        implicit.value(offset.dot(ox), offset.dot(oy))
    };
    for (k, &(t, multiplicity)) in candidates.iter().enumerate() {
        let p = conic.point_at(t);
        if other.contains(p, point_tolerance(p, tol)) {
            hits.push(hit(t, p, multiplicity));
        } else if multiplicity >= 2 {
            // Two crossings merged by the root clustering though the
            // conics part by more than confusion between them: the
            // crossings on either side, short of the neighbouring
            // candidates.
            let before = k
                .checked_sub(1)
                .map_or(f64::NEG_INFINITY, |j| candidates[j].0);
            let after = candidates.get(k + 1).map_or(f64::INFINITY, |next| next.0);
            let speed = conic.derivative(t, 1).magnitude();
            for &crossing in split_crossings(side, t, (before, after), tol.confusion / speed).iter()
            {
                let p = conic.point_at(crossing);
                if hits.len() < 4 && other.contains(p, point_tolerance(p, tol)) {
                    hits.push(hit(crossing, p, 1));
                }
            }
        }
    }
    Some(hits)
}

/// The implicit equation of `other`, flattened into `conic`'s plane, in
/// `conic`'s frame coordinates.
#[inline(always)]
fn section_by_flattened<A: Conic, B: Conic>(conic: &A, other: &B) -> ImplicitConic {
    let (frame, other_frame) = (conic.frame(), other.frame());
    // The other conic's own coordinates, affine in `conic`'s.
    let (x, y) = (frame.x_direction(), frame.y_direction());
    let (ox, oy) = (other_frame.x_direction(), other_frame.y_direction());
    let w = frame.origin() - other_frame.origin();
    other.shape().implicit().pulled_back(
        (w.dot(ox), x.dot(ox), y.dot(ox)),
        (w.dot(oy), x.dot(oy), y.dot(oy)),
    )
}

/// Adds to `hits` the approaches of two [nearly coplanar](nearly_coplanar)
/// conics reached from where they meet flattened into one plane, those
/// that are not one contact with a hit already there: they may pass within
/// confusion of each other away from where one crosses the other's plane.
#[cold]
#[inline(never)]
fn keep_flattened_approaches<A: Conic, B: Conic>(
    hits: &mut InlineList<CurveCurveHit, 4>,
    conic: &A,
    other: &B,
    tol: Tolerance,
) {
    let (centre, normal) = (other.frame().origin(), other.frame().z_direction());
    let touches = |t: f64| {
        let p = conic.point_at(t);
        other.contains(p - normal * (p - centre).dot(normal), tol)
    };
    let section = section_by_flattened(conic, other);
    for &(t, _) in section_candidates(conic, section, false, |_, _| None, touches, tol).iter() {
        let start = other.foot_parameter(conic.point_at(t), tol);
        for near in nearest_approaches(conic, t, other, start, tol).iter() {
            let parameters = (near.first_parameter, near.second_parameter);
            if !hits.iter().any(|kept| {
                let kept = (kept.first_parameter, kept.second_parameter);
                curves_stay_together(conic, other, kept, parameters, tol)
            }) {
                keep_approaches(hits, &[*near], conic, other, tol);
            }
        }
    }
}

/// The most doublings of the step that looks for a sign change of the
/// side function on either side of a merged root.
const SPLIT_STEPS: u32 = 64;

/// The fraction of confusion a crossing of the other conic's plane may
/// stand off that conic and still be read as crossing it, not passing it
/// near tangency: well above the rounding of the plane section.
const NEAR_MISS: f64 = 1e-3;

/// The crossings on either side of `t`, a root the clustering merged
/// where the curves stand apart: the nearest change of sign of `side` each
/// way, short of the neighbouring roots `(before, after)`, bisected to the
/// last bit. The search steps out from `step` (about a confusion's length)
/// doubling. Empty when either side keeps the sign at `t`: the curves then
/// come near without meeting there.
fn split_crossings(
    side: impl Fn(f64) -> f64,
    t: f64,
    (before, after): (f64, f64),
    step: f64,
) -> InlineList<f64, 2> {
    let mut crossings = InlineList::new();
    let at = side(t);
    if !(at != 0.0) || !step.is_finite() || step <= 0.0 {
        return crossings;
    }
    let bracket = |direction: f64, limit: f64| {
        let mut step = step;
        let mut inner = t;
        for _ in 0..SPLIT_STEPS {
            let mut next = t + direction * step;
            if (next - limit) * direction >= 0.0 {
                next = 0.5 * (inner + limit);
            }
            if side(next) * at < 0.0 {
                return Some((inner, next));
            }
            if next == inner {
                return None;
            }
            inner = next;
            step *= 2.0;
        }
        None
    };
    let (Some(left), Some(right)) = (bracket(-1.0, before), bracket(1.0, after)) else {
        return crossings;
    };
    for (mut same, mut opposite) in [left, right] {
        loop {
            let middle = 0.5 * (same + opposite);
            if middle == same || middle == opposite {
                break;
            }
            if side(middle) * at > 0.0 {
                same = middle;
            } else {
                opposite = middle;
            }
        }
        crossings.push(opposite);
    }
    crossings.sort_unstable_by(f64::total_cmp);
    crossings
}

/// Whether two coplanar conics are the same curve: the same shape and
/// size about the same origin, with the same axis unless the shape is a
/// circle (a parabola or a hyperbola branch opens along its axis, so the
/// axes also point the same way).
fn same_conic<A: Conic, B: Conic>(first: &A, second: &B, tol: Tolerance) -> bool {
    let close = |x: f64, y: f64| (x - y).abs() <= tol.confusion;
    let (f1, f2) = (first.frame(), second.frame());
    let (x1, x2) = (f1.x_direction(), f2.x_direction());
    let parallel = x1.is_parallel(x2, tol.angular_for_extent(first.shape().extent()));
    let same_way = parallel && x1.dot(x2) > 0.0;
    f1.origin().distance(f2.origin()) <= tol.confusion
        && match (first.shape(), second.shape()) {
            (ConicShape::Ellipse { a: a1, b: b1 }, ConicShape::Ellipse { a: a2, b: b2 }) => {
                close(a1, a2) && close(b1, b2) && (close(a1, b1) || parallel)
            }
            (ConicShape::Parabola { focal: f1 }, ConicShape::Parabola { focal: f2 }) => {
                close(f1, f2) && same_way
            }
            (ConicShape::Hyperbola { a: a1, b: b1 }, ConicShape::Hyperbola { a: a2, b: b2 }) => {
                close(a1, a2) && close(b1, b2) && same_way
            }
            _ => false,
        }
}

/// The tolerance to check a point against: a point far from the origin
/// cannot be placed (nor its distance measured) more finely than its
/// coordinates' rounding, so at least a few ulps of its largest
/// coordinate.
fn point_tolerance(p: Point, tol: Tolerance) -> Tolerance {
    let coord = p.x.abs().max(p.y.abs()).max(p.z.abs());
    Tolerance {
        confusion: tol.confusion.max(16.0 * f64::EPSILON * coord),
        ..tol
    }
}

/// Implements [`IntersectExact`] between two conics with
/// [`intersect_conic_conic`].
macro_rules! conic_conic {
    ($($a:ty => $b:ty),* $(,)?) => {$(
        impl IntersectExact<$b> for $a {
            type Output = ConicConicIntersection;

            /// Intersects with another conic; see [`ConicConicIntersection`].
            fn intersect_exact(&self, other: &$b, tol: Tolerance) -> ConicConicIntersection {
                intersect_conic_conic(self, other, tol)
            }
        }
    )*};
}

conic_conic!(
    Circle => Ellipse,
    Circle => Parabola,
    Circle => Hyperbola,
    Ellipse => Circle,
    Ellipse => Ellipse,
    Ellipse => Parabola,
    Ellipse => Hyperbola,
    Parabola => Circle,
    Parabola => Ellipse,
    Parabola => Parabola,
    Parabola => Hyperbola,
    Hyperbola => Circle,
    Hyperbola => Ellipse,
    Hyperbola => Parabola,
    Hyperbola => Hyperbola,
);

/// The hit candidates of `conic` on the `section` in its frame
/// coordinates: its parametrization substituted and solved, with
/// `touches(t)` deciding grazing contact. A `linear` section (a plane's)
/// leaves a quadratic; `trig_scale(a, b)`, for a circle or ellipse of
/// semi-axes `a` and `b`, says whether it leaves a first-order
/// trigonometric equation and its scale.
// Inlined into each solver, as it was before the stretch reader made
// `intersect_conic_quadric_in` larger: outlined, a parabola against a
// plane paid 6% for its call and the closure it takes.
#[inline(always)]
fn section_candidates<C: Conic>(
    conic: &C,
    section: ImplicitConic,
    linear: bool,
    trig_scale: impl FnOnce(f64, f64) -> Option<f64>,
    touches: impl Fn(f64) -> bool,
    tol: Tolerance,
) -> Candidates {
    match conic.shape() {
        ConicShape::Ellipse { a, b } => {
            let (a2, b2, c1, d1, e) = section.ellipse_substitute(a, b);
            match trig_scale(a, b) {
                Some(scale) => solve_trig_linear(c1, d1, e, scale, tol),
                None => solve_trig(a2, b2, c1, d1, e, touches),
            }
        }
        ConicShape::Parabola { focal } => {
            let q = section.parabola_substitute(focal);
            if linear {
                // The quadratic `q[2]*t² + q[1]*t + q[0]`. Times `4f`, its
                // leading coefficient is a direction's component, without
                // unit, as `solve_quadratic` reads it, and the others
                // lengths: the tolerances are read in its units instead
                // (#542).
                // `1 / 4f` as `parabola_substitute` forms it, so that the
                // two share one division.
                let per_length = 1.0 / (4.0 * focal);
                let tol = Tolerance {
                    angular: tol.angular * per_length,
                    confusion: tol.confusion * per_length,
                    ..tol
                };
                let vertex = -q[1] / (2.0 * q[2]);
                quadratic_candidates(
                    solve_quadratic(q[2], q[1], q[0], tol).touching_at(vertex, touches),
                )
            } else {
                root_candidates(&roots_with_tangency(&q, touches))
            }
        }
        ConicShape::Hyperbola { a, b } => {
            let q = section.hyperbola_substitute(a, b);
            let touches_u = |u: f64| u > 0.0 && touches(u.ln());
            let u_roots = if linear {
                // `q[0]` and `q[4]` vanish: the quadratic
                // `(q[3]*u² + q[2]*u + q[1]) / 2` in `u = eᵗ`, whose
                // coefficients are lengths: its leading one is read against
                // the angular tolerance times the hyperbola's size (#542).
                let (qa, qb, qc) = (q[3] / 2.0, q[2] / 2.0, q[1] / 2.0);
                let tol = Tolerance {
                    angular: tol.angular * (a + b),
                    ..tol
                };
                quadratic_candidates(
                    solve_quadratic(qa, qb, qc, tol).touching_at(-qb / (2.0 * qa), touches_u),
                )
            } else {
                root_candidates(&roots_with_tangency(&q, touches_u))
            };
            let mut candidates = Candidates::new();
            for &(u, multiplicity) in u_roots.iter().filter(|&&(u, _)| u > 0.0) {
                candidates.push((u.ln(), multiplicity));
            }
            candidates
        }
    }
}

/// The parameters where `conic` meets the curve `section` of a surface,
/// with no classification by a tolerance: the band edges of
/// [`near_section`], where roots apart by rounding alone only split a
/// stretch, and a root far along a conic nearly in a plane must not be
/// dropped by a fallback to the linear equation.
pub(super) fn section_edges<C: Conic>(
    conic: &C,
    section: ImplicitConic,
    linear: bool,
) -> InlineList<f64, 4> {
    let mut edges = InlineList::new();
    match conic.shape() {
        ConicShape::Ellipse { a, b } => {
            // The full trigonometric solve: the first-order one of a
            // circle on a sphere reads equations this flat as no
            // equation at all.
            let (a2, b2, c1, d1, e) = section.ellipse_substitute(a, b);
            for &(t, _) in &solve_trig(a2, b2, c1, d1, e, |_| false) {
                edges.push(t);
            }
        }
        ConicShape::Parabola { focal } => {
            let q = section.parabola_substitute(focal);
            if linear {
                for &t in &quadratic_roots(q[2], q[1], q[0]) {
                    edges.push(t);
                }
            } else {
                for root in &roots_with_tangency(&q, |_| false) {
                    edges.push(root.value);
                }
            }
        }
        ConicShape::Hyperbola { a, b } => {
            let q = section.hyperbola_substitute(a, b);
            let mut push = |u: f64| {
                if u > 0.0 {
                    edges.push(u.ln());
                }
            };
            if linear {
                for &u in &quadratic_roots(q[3], q[2], q[1]) {
                    push(u);
                }
            } else {
                for root in &roots_with_tangency(&q, |_| false) {
                    push(root.value);
                }
            }
        }
    }
    edges
}

/// Hit candidates: `(parameter, multiplicity)`, at most four.
type Candidates = InlineList<(f64, u32), 4>;

/// Polynomial roots as hit candidates.
fn root_candidates(roots: &[RealRoot]) -> Candidates {
    let mut out = Candidates::new();
    for root in roots {
        out.push((root.value, root.multiplicity));
    }
    out
}

/// The roots of a quadratic as hit candidates.
fn quadratic_candidates(solution: QuadraticSolution) -> Candidates {
    let mut out = Candidates::new();
    match solution {
        QuadraticSolution::Two(t1, t2) => {
            out.push((t1, 1));
            out.push((t2, 1));
        }
        QuadraticSolution::One(t) => out.push((t, 2)),
        QuadraticSolution::Linear(t) => out.push((t, 1)),
        QuadraticSolution::Empty | QuadraticSolution::Degenerate => {}
    }
    out
}

/// Keep trig/quartic candidates verified on the surface, each with the
/// [`point_tolerance`] of its point.
fn verify_conic_hits<C, S>(
    curve: &C,
    surface: &S,
    candidates: &[(f64, u32)],
    tol: Tolerance,
) -> Vec<ConicSurfaceHit>
where
    C: ParametricCurve,
    S: ParametricSurface,
{
    candidates
        .iter()
        .filter_map(|&(t, multiplicity)| {
            let p = curve.point_at(t);
            if surface.contains(p, point_tolerance(p, tol)) {
                Some(ConicSurfaceHit {
                    parameter: t,
                    point: p,
                    multiplicity,
                })
            } else {
                None
            }
        })
        .collect()
}

/// Five equally spaced parameters around a circle or an ellipse, enough
/// to decide whether the whole curve lies on a quadric, or a circle on a
/// torus (see
/// [`conic_lies_on`]).
pub(super) const CLOSED_CONIC_SAMPLES: [f64; 5] = [
    0.0,
    0.4 * std::f64::consts::PI,
    0.8 * std::f64::consts::PI,
    1.2 * std::f64::consts::PI,
    1.6 * std::f64::consts::PI,
];

/// Whether the whole conic lies on a quadric surface, or a circle on a
/// torus. On a conic, the surface's equation is a polynomial of degree at
/// most 4 (in `t`, `e^t`, or `tan(t/2)` for the parabola, hyperbola, and
/// circle or ellipse; a circle on a torus too, see
/// [`intersect_circle_torus`]), so five distinct `params` on the surface
/// force it to vanish identically. Three would not do for a circle on a cylinder or cone:
/// their section by the circle's plane is a conic, which a circle can
/// cross at three points without lying on it.
#[inline]
fn conic_lies_on<C, S>(curve: &C, surface: &S, params: [f64; 5], tol: Tolerance) -> bool
where
    C: ParametricCurve,
    S: ParametricSurface,
{
    params
        .iter()
        .all(|&t| surface.contains(curve.point_at(t), tol))
}

/// Implicit quadratic `A*x^2 + B*y^2 + C*x*y + D*x + E*y + F = 0` of a
/// conic in its own frame coordinates: the substitution target for
/// coplanar line/circle solves.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ImplicitConic {
    pub(crate) a2: f64,
    pub(crate) b2: f64,
    pub(crate) c2: f64,
    pub(crate) d1: f64,
    pub(crate) e1: f64,
    pub(crate) f0: f64,
}

impl ImplicitConic {
    /// The equation's value at `(x, y)`: zero on the conic, its sign
    /// telling the two sides apart.
    #[inline]
    pub(crate) fn value(&self, x: f64, y: f64) -> f64 {
        self.a2 * x * x + self.b2 * y * y + self.c2 * x * y + self.d1 * x + self.e1 * y + self.f0
    }

    /// `(x/a)^2 + (y/b)^2 = 1`.
    pub(crate) fn ellipse(a: f64, b: f64) -> ImplicitConic {
        ImplicitConic {
            a2: 1.0 / (a * a),
            b2: 1.0 / (b * b),
            c2: 0.0,
            d1: 0.0,
            e1: 0.0,
            f0: -1.0,
        }
    }

    /// `y^2 = 4*f*x`.
    pub(crate) fn parabola(focal: f64) -> ImplicitConic {
        ImplicitConic {
            a2: 0.0,
            b2: 1.0,
            c2: 0.0,
            d1: -4.0 * focal,
            e1: 0.0,
            f0: 0.0,
        }
    }

    /// `(x/a)^2 - (y/b)^2 = 1`.
    pub(crate) fn hyperbola(a: f64, b: f64) -> ImplicitConic {
        ImplicitConic {
            a2: 1.0 / (a * a),
            b2: -1.0 / (b * b),
            c2: 0.0,
            d1: 0.0,
            e1: 0.0,
            f0: -1.0,
        }
    }

    /// Coefficients `(qa, qb, qc)` of `qa*t^2 + qb*t + qc = 0` for the
    /// line `(ox + t*dx, oy + t*dy)` substituted into the implicit
    /// equation.
    pub(crate) fn line_substitute(&self, ox: f64, oy: f64, dx: f64, dy: f64) -> (f64, f64, f64) {
        let qa = self.a2 * dx * dx + self.b2 * dy * dy + self.c2 * dx * dy;
        let qb = 2.0 * self.a2 * ox * dx
            + 2.0 * self.b2 * oy * dy
            + self.c2 * (ox * dy + oy * dx)
            + self.d1 * dx
            + self.e1 * dy;
        let qc = self.a2 * ox * ox
            + self.b2 * oy * oy
            + self.c2 * ox * oy
            + self.d1 * ox
            + self.e1 * oy
            + self.f0;
        (qa, qb, qc)
    }
}

/// Frame placement plus implicit equation of a conic for the coplanar
/// line/circle solves: the section plane, the frame axes and reference
/// point (center or apex) the implicit coordinates are measured in, and
/// the [`ImplicitConic`] itself.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PlacedConic {
    /// The conic's plane.
    pub plane: Plane,
    /// The frame x direction.
    pub x: Direction,
    /// The frame y direction.
    pub y: Direction,
    /// The frame origin (center or apex).
    pub origin: Point,
    /// The implicit equation in frame coordinates.
    pub implicit: ImplicitConic,
    /// How far the conic reaches from its origin: infinite for a parabola
    /// or a hyperbola.
    pub extent: f64,
    /// The conic's least radius of curvature.
    pub least_radius: f64,
}

#[cfg(test)]
mod tests;
