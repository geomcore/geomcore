//! The hits of the numeric curve–curve intersection
//! ([`CurveCurveHits`]), and the intersection of two B-spline curves by
//! subdivision of their Bézier pieces (see [`bspline_curve_curve`]).

use crate::geometry::curves::BSplineCurve;
use crate::geometry::curves::ParametricCurve;
use crate::math::numeric::boxtree::{Aabb, BoxTree, boxes_apart};
use crate::math::numeric::solve_2x2;
use crate::math::parameter_domain::ParameterDomain;
use crate::operations::extrema::CurveCurveExtremum;
use crate::operations::intersect::numeric::bezier_pieces::{
    CurvePieces, POINT_ROUNDING, apart_along, bounding_box, box_size, cross, curve_box,
    curves_meet_at_most_once, dot, euclidean, largest_coordinate, norm, sub, tangent_cone,
};
use crate::operations::intersect::numeric::curve_curve::distinct_contacts;
use crate::operations::intersect::numeric::same_carrier::SameCarrier;
use crate::operations::intersect::numeric::subdivision::{
    Node, OnceExhausted, PairTests, Subdivision, Visit, interval,
};
use crate::operations::intersect::results::completeness::box_union;
use crate::operations::intersect::{Completeness, CurveCurveHit, CurveCurveRegion};
use crate::{Point, Side, Tolerance, Vector};
use std::ops::Deref;

/// The hits of a numeric curve–curve intersection, ordered by parameter
/// on the first curve, and whether they are all of them (see
/// [`search_curve_curve`](crate::search_curve_curve)).
///
/// It reads as the slice of its hits.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct CurveCurveHits {
    hits: Vec<CurveCurveHit>,
    completeness: Completeness<CurveCurveRegion>,
}

impl CurveCurveHits {
    /// `hits`, ordered by first-curve parameter, with their completeness.
    pub(crate) fn new(
        hits: Vec<CurveCurveHit>,
        completeness: Completeness<CurveCurveRegion>,
    ) -> Self {
        CurveCurveHits { hits, completeness }
    }

    /// Hits found from samples.
    pub(crate) fn sampled(hits: Vec<CurveCurveHit>) -> Self {
        Self::new(hits, Completeness::Sampled)
    }

    /// Adds the `sampled` hits of the curves `a` and `b`, keeping one of
    /// each contact among them and the hits already found (see
    /// [`distinct_contacts`]) and the order by first-curve parameter.
    pub(crate) fn add_sampled<A, B>(
        &mut self,
        a: &A,
        b: &B,
        sampled: Vec<CurveCurveHit>,
        tol: Tolerance,
    ) where
        A: ParametricCurve,
        B: ParametricCurve,
    {
        let mut hits = std::mem::take(&mut self.hits);
        hits.extend(sampled);
        self.hits = distinct_contacts(a, b, hits, tol);
    }

    /// The hits, ordered by first-curve parameter, without the
    /// completeness.
    pub fn into_hits(self) -> Vec<CurveCurveHit> {
        self.hits
    }

    /// Whether the hits are all of them, and if not, why and where hits
    /// may be missing.
    pub fn completeness(&self) -> &Completeness<CurveCurveRegion> {
        &self.completeness
    }

    /// Whether the hits are all of them ([`Completeness::Complete`]).
    pub fn is_complete(&self) -> bool {
        self.completeness.is_complete()
    }
}

impl Deref for CurveCurveHits {
    type Target = [CurveCurveHit];

    fn deref(&self) -> &[CurveCurveHit] {
        &self.hits
    }
}

impl IntoIterator for CurveCurveHits {
    type Item = CurveCurveHit;
    type IntoIter = std::vec::IntoIter<CurveCurveHit>;

    fn into_iter(self) -> std::vec::IntoIter<CurveCurveHit> {
        self.hits.into_iter()
    }
}

impl<'a> IntoIterator for &'a CurveCurveHits {
    type Item = &'a CurveCurveHit;
    type IntoIter = std::slice::Iter<'a, CurveCurveHit>;

    fn into_iter(self) -> std::slice::Iter<'a, CurveCurveHit> {
        self.hits.iter()
    }
}

/// Halvings allowed per initial pair of pieces, pooled over all of them,
/// before a search gives up.
pub(crate) const SPLITS_PER_PAIR: usize = 256;
/// Gauss-Newton steps from the centre of a subpiece pair.
const NEWTON_STEPS: usize = 32;

/// The candidate hits of `a` over the range `ra` with `b` over `rb`, as extrema
/// at distances within `tol.confusion`, closest first, complete unless
/// some pair of pieces was left unsettled.
///
/// The curves' knot spans over their ranges are Bézier pieces; the pairs
/// whose control-point boxes come within `tol.confusion` of each other
/// are found through a box hierarchy over the second curve's pieces.
/// Each pair is then tested, and its larger piece halved, until it is
/// settled:
///
/// - dropped once the control points' boxes, or their projections on one
///   of three axes (normal to both chords, and normal to each chord
///   within the plane of both), are `tol.confusion` apart;
/// - once the pieces provably meet at most once (see
///   [`curves_meet_at_most_once`]), solved from the pair's centre by
///   Gauss-Newton steps minimising `|A(s) - B(t)|^2` on the B-splines
///   themselves (3D curves need not meet exactly). A hit within the pair
///   settles it, and so does one within `tol.confusion` of the whole
///   first piece. Any other hit is kept, and the pair is split on: the
///   crossing it found may be another one than the pair holds, and a
///   hit outside the pair does not stand for the pair's own;
/// - when two polynomial pieces meeting at most once have a provably
///   convex squared distance over the pair, settled by the least of it
///   found inside the pair: a hit if within `tol.confusion`, else nothing
///   once the convexity bounds the distance above confusion over the
///   whole pair (see [`CandidateHits::settles_by_convex_distance`]). This
///   settles a range end lying within confusion of the other curve, whose
///   pieces otherwise never separate.
///
/// A tangency or an overlap never separates into such pairs. A pair is
/// left as never separating once both its pieces lie within
/// `tol.confusion` of one line (see [`along_one_line`]), or after
/// [`MAX_DEPTH`](super::subdivision::MAX_DEPTH) halvings; the search goes on with
/// the other pairs. If the budget of halvings runs out first, the pairs
/// still pending are left unsettled too. Either way, the result is
/// incomplete, with the unsettled pairs as its regions.
///
/// The pieces' control points are taken about the first curve's first
/// pole: far from the origin, the halvings then round about the curves'
/// own size, not about how far they sit.
pub(crate) fn bspline_curve_curve(
    a: &BSplineCurve,
    ra: ParameterDomain,
    b: &BSplineCurve,
    rb: ParameterDomain,
    tol: Tolerance,
) -> (Vec<CurveCurveExtremum>, Completeness<CurveCurveRegion>) {
    search_candidates(a, ra, b, rb, tol, SPLITS_PER_PAIR, None)
}

/// [`bspline_curve_curve`] on two curves tracing one curve, `carrier`:
/// a pair of pieces is also settled when whatever it holds lies on the
/// overlap of their ranges (see [`SameCarrier::settles_near_the_overlap`]).
pub(crate) fn bspline_curve_curve_on_one_carrier(
    a: &BSplineCurve,
    ra: ParameterDomain,
    b: &BSplineCurve,
    rb: ParameterDomain,
    tol: Tolerance,
    carrier: &SameCarrier,
) -> (Vec<CurveCurveExtremum>, Completeness<CurveCurveRegion>) {
    search_candidates(a, ra, b, rb, tol, SPLITS_PER_PAIR, Some(carrier))
}

/// [`bspline_curve_curve`] with `splits_per_pair` halvings allowed per
/// initial pair of pieces, on one `carrier` if given (see
/// [`bspline_curve_curve_on_one_carrier`]).
fn search_candidates(
    a: &BSplineCurve,
    ra: ParameterDomain,
    b: &BSplineCurve,
    rb: ParameterDomain,
    tol: Tolerance,
    splits_per_pair: usize,
    carrier: Option<&SameCarrier>,
) -> (Vec<CurveCurveExtremum>, Completeness<CurveCurveRegion>) {
    // The pieces are moved so the first curve starts at the origin: far
    // from it, their halvings then round about the curves' own size.
    let start = a.poles()[0];
    let origin = [start.x, start.y, start.z];
    // A piece of either curve beyond the box of the other's control
    // points meets nothing: a long curve against a short one builds only
    // its pieces near the short one.
    let gap = tol.confusion;
    let (pieces_a, pieces_b) = (
        CurvePieces::near(a, (ra.start(), ra.end()), Some((&curve_box(b), gap))).moved_from(origin),
        CurvePieces::near(b, (rb.start(), rb.end()), Some((&curve_box(a), gap))).moved_from(origin),
    );
    if pieces_a.len() == 0 || pieces_b.len() == 0 {
        // The curves' boxes are apart.
        return (Vec::new(), Completeness::Complete);
    }
    let mut pairs = Subdivision::new(
        [pieces_a.width, pieces_b.width].map(|w| (w, 1, 4)),
        room(pieces_a.len() + pieces_b.len()),
    );
    let mut points = Vec::new();
    let boxes_b: Vec<Aabb> = (0..pieces_b.len())
        .map(|j| {
            euclidean(pieces_b.piece(j), &mut points);
            bounding_box(&points)
        })
        .collect();
    let tree = BoxTree::new(&boxes_b, 1);
    for i in 0..pieces_a.len() {
        euclidean(pieces_a.piece(i), &mut points);
        tree.overlapping(&bounding_box(&points), tol.confusion, |j| {
            pairs.push(
                [pieces_a.piece(i), pieces_b.piece(j)],
                [interval(pieces_a.ranges[i]), interval(pieces_b.ranges[j])],
            );
        });
    }
    let mut candidates = CandidateHits {
        curves: [(a, ra), (b, rb)],
        origin: start,
        tol,
        carrier,
        found: Vec::new(),
    };
    let unsettled = pairs.search(&mut candidates, splits_per_pair);
    let mut found = candidates.found;
    found.sort_by(|p, q| p.distance.total_cmp(&q.distance));
    (found, unsettled.completeness())
}

/// The tests of [`bspline_curve_curve`] on a pair of pieces of its
/// `curves` over their ranges, and the candidate hits `found`. The pieces'
/// control points are taken about `origin`. The curves trace one
/// `carrier`, if given.
struct CandidateHits<'a> {
    curves: [(&'a BSplineCurve, ParameterDomain); 2],
    origin: Point,
    tol: Tolerance,
    carrier: Option<&'a SameCarrier<'a>>,
    found: Vec<CurveCurveExtremum>,
}

impl PairTests for CandidateHits<'_> {
    type Region = CurveCurveRegion;
    const ONCE_EXHAUSTED: OnceExhausted = OnceExhausted::Stop;

    fn visit(&mut self, pairs: &Subdivision, node: &Node) -> Visit {
        let (pa, pb) = (pairs.points(0), pairs.points(1));
        let gap = self.tol.confusion;
        if boxes_apart(&bounding_box(pa), &bounding_box(pb), gap) || separated(pa, pb, gap) {
            return Visit::Settled;
        }
        if let Some(carrier) = self.carrier
            && carrier.settles_near_the_overlap(pa, pb, node.range(0), node.range(1))
        {
            return Visit::Settled;
        }
        if curves_meet_at_most_once(pa, pb) {
            if let Some((hit, settles)) = self.candidate(pa, [node.range(0), node.range(1)]) {
                self.found.push(hit);
                if settles {
                    return Visit::Settled;
                }
            } else if self.settles_by_convex_distance(pairs, node) {
                return Visit::Settled;
            }
        }
        match along_one_line(pa, pb, gap) {
            Some(axis) if apart_along(axis, pa, pb, gap) => Visit::Settled,
            Some(_) => Visit::Unseparated,
            None => split_larger(pairs),
        }
    }

    fn region(&mut self, pairs: &Subdivision, node: &Node) -> CurveCurveRegion {
        let local = region(pairs, node);
        let offset = self.origin - Point::ORIGIN;
        CurveCurveRegion {
            min_corner: local.min_corner + offset,
            max_corner: local.max_corner + offset,
            ..local
        }
    }
}

impl CandidateHits<'_> {
    /// Whether a pair whose pieces meet at most once is settled by the
    /// convexity of the squared distance between them over the pair's
    /// parameters (see [`distance_is_convex`]).
    ///
    /// The points of a convex pair within `tol.confusion` of each other
    /// form one convex set of parameters, so the pair holds one contact or
    /// none, as where a range ends within confusion of a curve crossing
    /// it. The least distance over the pair is sought from its centre by
    /// Gauss-Newton steps kept inside the pair (see
    /// [`closest_pair_inside`]). A pair whose least distance found is
    /// within confusion is settled by that hit, kept with the candidates.
    /// One where the tangent plane of the convex squared distance at the
    /// point found stays above the squared confusion over the whole pair
    /// holds no hit and is settled too.
    fn settles_by_convex_distance(&mut self, pairs: &Subdivision, node: &Node) -> bool {
        if !distance_is_convex(pairs, node) {
            return false;
        }
        let [(a, ra), (b, rb)] = self.curves;
        let ranges = [node.range(0), node.range(1)];
        let [s, t] = closest_pair_inside(a, b, ranges);
        // At a knot the supporting plane must use the derivative inside
        // this piece, even when the following span turns back.
        let side = |x, high| if x == high { Side::Below } else { Side::Above };
        let (point, (q, dq)) = (
            a.first_derivatives_sided(s, side(s, ranges[0].1)),
            b.first_derivatives_sided(t, side(t, ranges[1].1)),
        );
        let difference = point.0 - q;
        let squared = difference.square_magnitude();
        let confusion = self.tol.confusion;
        if squared <= confusion * confusion {
            let (s, t) = (ra.settle(s), rb.settle(t));
            self.found
                .push(CurveCurveExtremum::new(s, a.point_at(s), t, b.point_at(t)));
            return true;
        }
        let gradient = [2.0 * difference.dot(point.1), -2.0 * difference.dot(dq)];
        let [(s0, s1), (t0, t1)] = ranges;
        let lowest = squared
            + (gradient[0] * (s0 - s)).min(gradient[0] * (s1 - s))
            + (gradient[1] * (t0 - t)).min(gradient[1] * (t1 - t));
        lowest > confusion * confusion
    }

    /// The candidate hit of the subpieces over `ranges` of a pair that meets at
    /// most once, the first one with the Euclidean control points `pa`
    /// about `origin`, solved from the pair's centre (see
    /// [`closest_pair`]): the hit, if one lies within `tol.confusion` of
    /// both curves, and whether it settles the pair, lying within it or
    /// within `tol.confusion` of the whole first piece.
    fn candidate(
        &self,
        pa: &[[f64; 3]],
        ranges: [(f64, f64); 2],
    ) -> Option<(CurveCurveExtremum, bool)> {
        let [(a, ra), (b, rb)] = self.curves;
        let [(s0, s1), (t0, t1)] = ranges;
        let x = closest_pair(a, b, [0.5 * (s0 + s1), 0.5 * (t0 + t1)])?;
        let (s, t) = (ra.admit(x[0])?, rb.admit(x[1])?);
        let point = a.point_at(s);
        let hit = CurveCurveExtremum::new(s, point, t, b.point_at(t));
        if hit.distance > self.tol.confusion {
            return None;
        }
        let inside = ra.within_slack_of(x[0], (s0, s1)) && rb.within_slack_of(x[1], (t0, t1));
        let local = point - self.origin;
        let settles = inside
            || pa
                .iter()
                .all(|p| norm(sub(*p, [local.x, local.y, local.z])) <= self.tol.confusion);
        Some((hit, settles))
    }
}

/// Whether the hulls of the curve pieces with the Euclidean control
/// points `a` and `b` are more than `gap` apart along the normal to both
/// chords or the normal to either chord in their plane: the axes that
/// part skew pieces, and pieces side by side in a plane.
fn separated(a: &[[f64; 3]], b: &[[f64; 3]], gap: f64) -> bool {
    let chord = |p: &[[f64; 3]]| sub(p[p.len() - 1], p[0]);
    let (ca, cb) = (chord(a), chord(b));
    let mut normal = cross(ca, cb);
    if normal == [0.0; 3] {
        normal = cross(ca, sub(b[0], a[0]));
    }
    [normal, cross(ca, normal), cross(cb, normal)]
        .into_iter()
        .any(|axis| apart_along(axis, a, b, gap))
}

/// The chord of the longer of the curve pieces with the Euclidean control
/// points `a` and `b`, if the line along it holds every control point of
/// both within `gap`: no halving of the pair can then be told apart
/// across that line, only along it.
pub(crate) fn along_one_line(a: &[[f64; 3]], b: &[[f64; 3]], gap: f64) -> Option<[f64; 3]> {
    let chord = |p: &[[f64; 3]]| sub(p[p.len() - 1], p[0]);
    let (ca, cb) = (chord(a), chord(b));
    let (origin, axis) = if dot(ca, ca) >= dot(cb, cb) {
        (a[0], ca)
    } else {
        (b[0], cb)
    };
    let length = norm(axis);
    if !(length > 0.0 && length.is_finite()) {
        return None;
    }
    let gap = gap * length;
    a.iter()
        .chain(b)
        .all(|p| norm(cross(sub(*p, origin), axis)) <= gap)
        .then_some(axis)
}

/// Gauss-Newton minimisation of `|A(s) - B(t)|^2` from `x`, each step
/// halved until the distance decreases: the closest pair it reaches, or
/// `None` when the tangents are parallel or the steps do not settle.
fn closest_pair(a: &BSplineCurve, b: &BSplineCurve, mut x: [f64; 2]) -> Option<[f64; 2]> {
    let eval = |x: [f64; 2]| {
        let (p, dp) = a.first_derivatives(x[0]);
        let (q, dq) = b.first_derivatives(x[1]);
        (p - q, dp, dq)
    };
    let (mut f, mut da, mut db) = eval(x);
    for _ in 0..NEWTON_STEPS {
        if f.square_magnitude() == 0.0 {
            return Some(x);
        }
        let cross = -da.dot(db);
        let normal = [[da.dot(da), cross], [cross, db.dot(db)]];
        let step = solve_2x2(normal, [-da.dot(f), db.dot(f)], 1e-14)?;
        let mut scale = 1.0;
        loop {
            let trial = [x[0] + scale * step[0], x[1] + scale * step[1]];
            let (ft, dat, dbt) = eval(trial);
            if ft.square_magnitude() < f.square_magnitude() {
                (x, f, da, db) = (trial, ft, dat, dbt);
                break;
            }
            scale *= 0.5;
            if scale < 1e-3 {
                return Some(x);
            }
        }
        let moved = (scale * step[0]).abs() + (scale * step[1]).abs();
        if moved <= 1e-14 * (2.0 + x[0].abs() + x[1].abs()) {
            return Some(x);
        }
    }
    None
}

/// Whether the squared distance `g(s, t) = |A(s) - B(t)|^2` between the
/// polynomial or rational quadratic pieces at `node` is
/// convex over their parameters.
///
/// Half the Hessian of `g` is `J^T J + diag(F . A'', -F . B'')`, with `F =
/// A - B` and `J = [A', -B']`. The least eigenvalue of `J^T J` is at least
/// `|A'|^2 |B'|^2 sin^2(angle) / (|A'|^2 + |B'|^2)`, the angle being the one
/// between the tangents, and the diagonal term is at most `|F|` times the
/// larger second derivative. Over the pieces' own parameters, each from 0
/// to 1, the derivatives of a polynomial piece of degree `n` are positive combinations
/// of `n` times the consecutive differences of its control points, and the
/// second derivatives of `n (n - 1)` times the second differences; `|F|` is
/// at most the greatest distance between control points of the two pieces.
/// When the tangent cones are apart as lines (see
/// [`curves_meet_at_most_once`]), the angle is at least the gap between
/// them, the speed at least the least product of a difference with the
/// cone's axis, and the bound on the eigenvalue then exceeding the bound
/// on the diagonal term proves `g` convex. Convexity does not depend on how
/// the parameters are scaled, so it holds over the curves' parameters too.
fn distance_is_convex(pairs: &Subdivision, node: &Node) -> bool {
    let (a, b) = (pairs.points(0), pairs.points(1));
    let rounding = POINT_ROUNDING
        * largest_coordinate(&bounding_box(a)).max(largest_coordinate(&bounding_box(b)));
    let bounds = |k| motion_bounds(pairs.points(k), pairs.net(k, node), rounding);
    let (Some(a_motion), Some(b_motion)) = (bounds(0), bounds(1)) else {
        return false;
    };
    let (axis_a, axis_b) = (a_motion.axis, b_motion.axis);
    let between = norm(cross(axis_a, axis_b)).atan2(dot(axis_a, axis_b).abs());
    let gap = between - a_motion.half - b_motion.half;
    if gap <= 0.0 {
        return false;
    }
    let farthest = a
        .iter()
        .flat_map(|p| b.iter().map(move |q| norm(sub(*p, *q))))
        .fold(0.0, f64::max)
        + 2.0 * rounding;
    let eigenvalue = (a_motion.least * b_motion.least * gap.sin()).powi(2)
        / (a_motion.greatest.powi(2) + b_motion.greatest.powi(2));
    eigenvalue > farthest * a_motion.bend.max(b_motion.bend)
}

struct MotionBounds {
    axis: [f64; 3],
    half: f64,
    least: f64,
    greatest: f64,
    bend: f64,
}

/// Speed, direction and acceleration over the local unit interval.
/// For a rational quadratic with weights w and edges d, the derivative
/// is a quadratic with poles 2 w0 w1 d0, w0 w2 (d0+d1), 2 w1 w2 d1
/// divided by W². The same cone contains it. With r = max(w)/min(w)
/// the speed bounds widen by r². Differentiating the numerator adds
/// at most 4 r (r-1) max|d| to the scaled polynomial bend, and the
/// denominator adds 2 |W'/W| times the speed, |W'/W| <= 2 (r-1).
fn motion_bounds(points: &[[f64; 3]], net: &[f64], rounding: f64) -> Option<MotionBounds> {
    let (axis, half) = tangent_cone(points)?;
    let degree = (points.len() - 1) as f64;
    let differences = points.windows(2).map(|w| sub(w[1], w[0]));
    let projection = differences
        .clone()
        .map(|d| dot(d, axis))
        .fold(f64::INFINITY, f64::min);
    let error = 2.0 * rounding;
    if projection <= error {
        return None;
    }
    let longest = differences.map(norm).fold(0.0, f64::max) + error;
    let bend = points
        .windows(3)
        .map(|w| norm(sub(sub(w[2], w[1]), sub(w[1], w[0]))))
        .fold(0.0, f64::max)
        + 2.0 * error;
    let weights = net.as_chunks::<4>().0.iter().map(|p| p[3]);
    let low = weights.clone().fold(f64::INFINITY, f64::min);
    let high = weights.fold(0.0, f64::max);
    if low <= 0.0 || (low != high && points.len() != 3) {
        return None;
    }
    let ratio = high / low;
    let scale = ratio * ratio;
    let greatest = degree * longest * scale;
    Some(MotionBounds {
        axis,
        half: half + (error / projection).asin(),
        least: degree * (projection - error) / scale,
        greatest,
        bend: degree * (degree - 1.0) * bend * scale
            + 4.0 * (ratio - 1.0) * (ratio * longest + greatest),
    })
}

/// The parameters in `ranges` where the curves `a` and `b` come nearest,
/// sought by Gauss-Newton steps on `|A(s) - B(t)|^2` from the ranges'
/// centre: each step goes to the least of the linearised distance over
/// the ranges (see [`least_inside`]). A step that does not bring the
/// curves nearer ends the search.
fn closest_pair_inside(a: &BSplineCurve, b: &BSplineCurve, ranges: [(f64, f64); 2]) -> [f64; 2] {
    let squared = |x: [f64; 2]| (a.point_at(x[0]) - b.point_at(x[1])).square_magnitude();
    let mut x = [0, 1].map(|k| 0.5 * (ranges[k].0 + ranges[k].1));
    let mut current = squared(x);
    for _ in 0..NEWTON_STEPS {
        let (p, da) = a.first_derivatives(x[0]);
        let (q, db) = b.first_derivatives(x[1]);
        let trial = least_inside(p - q, [da, -db], x, ranges);
        let next = squared(trial);
        if next >= current || next.is_nan() {
            break;
        }
        (x, current) = (trial, next);
    }
    x
}

/// The point of the rectangle `ranges` where `|f + columns[0] (s - x[0]) +
/// columns[1] (t - x[1])|` is least: the free least if it lies inside,
/// else the least of the leasts along the four edges, each the free least
/// along its edge brought onto the edge. The function is a convex
/// quadratic, so this is its least over the rectangle.
fn least_inside(f: Vector, columns: [Vector; 2], x: [f64; 2], ranges: [(f64, f64); 2]) -> [f64; 2] {
    let residual = |y: [f64; 2]| {
        (f + columns[0] * (y[0] - x[0]) + columns[1] * (y[1] - x[1])).square_magnitude()
    };
    let inside = |y: [f64; 2]| (0..2).all(|k| (ranges[k].0..=ranges[k].1).contains(&y[k]));
    let [c0, c1] = columns;
    let cross = c0.dot(c1);
    let normal = [[c0.dot(c0), cross], [cross, c1.dot(c1)]];
    if let Some(step) = solve_2x2(normal, [-c0.dot(f), -c1.dot(f)], 1e-14) {
        let free = [x[0] + step[0], x[1] + step[1]];
        if inside(free) {
            return free;
        }
    }
    // Along an edge where parameter `k` is held at `held`, the other one's
    // free least, brought onto the edge.
    let along = |k: usize, held: f64| {
        let other = 1 - k;
        let offset = f + columns[k] * (held - x[k]);
        let length = columns[other].dot(columns[other]);
        let free = if length > 0.0 {
            x[other] - offset.dot(columns[other]) / length
        } else {
            x[other]
        };
        let mut y = [0.0; 2];
        y[k] = held;
        y[other] = free.clamp(ranges[other].0, ranges[other].1);
        y
    };
    [
        along(0, ranges[0].0),
        along(0, ranges[0].1),
        along(1, ranges[1].0),
        along(1, ranges[1].1),
    ]
    .into_iter()
    .min_by(|y, z| residual(*y).total_cmp(&residual(*z)))
    .unwrap_or(x)
}

/// Room for the pending pairs of a search from `count` pairs, and some
/// halvings of them.
pub(crate) fn room(count: usize) -> usize {
    4 * count + 16
}

/// The larger of the two curve pieces of the pair being visited, by the
/// size of its control points' box, to be halved.
pub(crate) fn split_larger(pairs: &Subdivision) -> Visit {
    let sizes = [0, 1].map(|k| box_size(&bounding_box(pairs.points(k))));
    Visit::Split {
        piece: usize::from(sizes[1] >= sizes[0]),
        along_rows: true,
    }
}

/// The region of `node`, its control points loaded in `pairs`.
pub(crate) fn region(pairs: &Subdivision, node: &Node) -> CurveCurveRegion {
    let corners = |p: &[[f64; 3]]| {
        let b = bounding_box(p);
        (Point::new(b[0], b[1], b[2]), Point::new(b[3], b[4], b[5]))
    };
    let (min_corner, max_corner) = box_union(corners(pairs.points(0)), corners(pairs.points(1)));
    CurveCurveRegion {
        first_range: node.range(0),
        second_range: node.range(1),
        min_corner,
        max_corner,
    }
}

#[cfg(test)]
mod tests;
