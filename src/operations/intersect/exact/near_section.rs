//! A line or a conic that lies within a few tolerances of a surface over
//! a stretch: where it is within the tolerance, certified by the surfaces
//! at the tolerance on either side (#497, #525, ADR 0061).
//!
//! Along such a curve the substituted equation is nearly flat, its values
//! within a few tolerances of zero over the whole stretch, so its roots no
//! longer say where the curve is within the tolerance: two crossings with
//! the curve leaving the tolerance between them merge into one tangent
//! point, a dip within the tolerance has no root, the rounding of a
//! coefficient moves a root by more than the stretch, and five samples
//! within the tolerance read as the whole curve on the surface where it
//! leaves it in between.
//!
//! The points at the tolerance from the surface lie on surfaces of the
//! same kind (see [`QuadricEquation::offset_sections`]): the parallel
//! planes, the concentric spheres, the coaxial cylinders of radius
//! `r ± δ`, for a cone the double cones of the same axis and half-angle
//! with the apex moved by `δ / sin φ` along the axis, and for a torus the
//! tori of the same centre circle and minor radius `r ± δ`. The curve's
//! roots on those surfaces split it into stretches each wholly within the
//! tolerance or wholly beyond it, which the distance at the stretch's
//! middle tells. A root that rounding moves or adds only splits a stretch
//! where the distance is near the tolerance, and the middles decide.
//!
//! The answer follows the stretches. A curve within the tolerance over all
//! of its range, or all along a closed conic, lies on the surface: one
//! overlap. Each run of stretches within the tolerance that the curve
//! leaves is one contact (ADR 0034): the curve stays within the tolerance
//! from one end of the run to the other. Its point is a crossing of the
//! surface, found where the distance changes sign, or, with none, where
//! the curve comes nearest; it touches, multiplicity 2, unless the run
//! crosses the surface an odd number of times.
//!
//! On a restricted curve the stretches are read over the range only: a
//! run that a range end cuts is a contact on the range, at its parameter
//! there. On a conic a few tolerances across, points a radian apart lie
//! within the tolerance of each other, so the parameter cannot be read
//! back from the point, nor snapped to the seam or to an end of the range
//! by the length of arc between: either would move it to where the conic
//! may be beyond the tolerance (#516).

use super::conic::{CLOSED_CONIC_SAMPLES, Conic, ConicShape, Quadric, section_edges};
use crate::geometry::curves::ParametricCurve;
use crate::math::numeric::{quadratic_roots, roots_with_tangency, solve_trig};
use crate::math::parameter_range::wrap_angle;
use crate::operations::intersect::implicit::{Implicit, QuadricEquation, TorusEquation};
use crate::operations::intersect::{ConicSurfaceHit, ConicSurfaceIntersection};
use crate::{InlineList, Line, Point, Tolerance, Torus, Vector};
use std::f64::consts::TAU;

/// How many tolerances from the surface the curve may stray, at the five
/// samples, for the stretches to decide: beyond it the substituted
/// equation is steep enough for its roots to answer.
pub(crate) const NEAR: f64 = 64.0;

/// Steps of bisection or golden section along a stretch: enough to bring
/// a parameter of a full turn to the rounding of `2π`.
const STEPS: usize = 64;

/// Samples along a run within the tolerance where the distance's sign is
/// read: crossings closer than a sample apart may read as none, within
/// the tolerance as the run is.
const RUN_SAMPLES: usize = 64;

/// Where along a range the five samples of [`near_over_range`] lie, as
/// fractions of it: the ends first, where a curve leaving the surface is
/// farthest from it.
const RANGE_SAMPLES: [f64; 5] = [0.0, 1.0, 0.5, 0.25, 0.75];

/// The most band edges a curve has: two offset surfaces, each met at
/// four points at most.
type Edges = InlineList<f64, 8>;

/// A surface whose points at a signed distance lie on surfaces of the same
/// kind, which a line or a conic meets in closed form.
pub(crate) trait BandSurface {
    /// The signed distance from `p` to the surface: positive outside.
    fn signed_distance(&self, p: Point) -> f64;

    /// The parameters, measured from `origin` along the unit `direction`,
    /// where the line meets the surfaces at `±distance`.
    fn line_edges(&self, origin: Point, direction: Vector, distance: f64, tol: Tolerance) -> Edges;

    /// The parameters where `conic` meets the surfaces at `±distance`.
    fn conic_edges<C: Conic>(&self, conic: &C, distance: f64, tol: Tolerance) -> Edges;
}

impl<Q: Quadric> BandSurface for Q {
    #[inline]
    fn signed_distance(&self, p: Point) -> f64 {
        self.equation().signed_distance(p)
    }

    fn line_edges(
        &self,
        origin: Point,
        direction: Vector,
        distance: f64,
        _tol: Tolerance,
    ) -> Edges {
        let mut edges = Edges::new();
        for &section in &self
            .equation()
            .offset_sections(distance, origin, direction, Vector::ZERO)
        {
            for &t in &quadratic_roots(section.a2, section.d1, section.f0) {
                edges.push(t);
            }
        }
        edges
    }

    fn conic_edges<C: Conic>(&self, conic: &C, distance: f64, _tol: Tolerance) -> Edges {
        let frame = conic.frame();
        let (origin, x, y) = (
            frame.origin(),
            frame.x_direction().vector(),
            frame.y_direction().vector(),
        );
        let mut edges = Edges::new();
        for &section in &self.equation().offset_sections(distance, origin, x, y) {
            for &t in &section_edges(conic, section, Q::LINEAR) {
                edges.push(t);
            }
        }
        edges
    }
}

/// The tori of the same centre circle as `equation`'s and minor radius
/// `r ± distance`: those that exist, a tube thinner than `distance`
/// having no inner one.
fn offset_tori(equation: TorusEquation, distance: f64) -> InlineList<TorusEquation, 2> {
    let mut tori = InlineList::new();
    for minor in [equation.minor + distance, equation.minor - distance] {
        if minor > 0.0 {
            tori.push(TorusEquation { minor, ..equation });
        }
    }
    tori
}

impl BandSurface for Torus {
    /// The distance to the centre circle less the minor radius.
    #[inline]
    fn signed_distance(&self, p: Point) -> f64 {
        let equation = self.equation();
        let q = p - equation.center;
        let height = q.dot(equation.axis);
        let across = (q.dot(q) - height * height).max(0.0).sqrt();
        (across - equation.major).hypot(height) - equation.minor
    }

    fn line_edges(
        &self,
        origin: Point,
        direction: Vector,
        distance: f64,
        _tol: Tolerance,
    ) -> Edges {
        // Formed about the line's point nearest the centre, as the solver's.
        let equation = self.equation();
        let t0 = direction.dot(equation.center - origin);
        let foot = origin + direction * t0;
        let mut edges = Edges::new();
        for torus in &offset_tori(equation, distance) {
            for root in &roots_with_tangency(&torus.along_line(foot, direction), |_| false) {
                edges.push(t0 + root.value);
            }
        }
        edges
    }

    /// A circle's edges; a torus meets no other conic in closed form.
    fn conic_edges<C: Conic>(&self, conic: &C, distance: f64, _tol: Tolerance) -> Edges {
        let mut edges = Edges::new();
        let ConicShape::Ellipse { a, b } = conic.shape() else {
            return edges;
        };
        if a != b {
            return edges;
        }
        let frame = conic.frame();
        for torus in &offset_tori(self.equation(), distance) {
            let [a2, b2, c1, d1, e] = torus.along_circle(
                frame.origin(),
                frame.x_direction().vector(),
                frame.y_direction().vector(),
                a,
            );
            for &(t, _) in &solve_trig(a2, b2, c1, d1, e, |_| false) {
                edges.push(t);
            }
        }
        edges
    }
}

/// A line or a conic, as the band reads it.
pub(crate) trait BandCurve: ParametricCurve {
    /// Whether the curve closes after a turn of `2π`: a circle or an
    /// ellipse.
    fn closed(&self) -> bool;

    /// The parameters where the curve meets the surfaces at `±distance`
    /// from `surface`; a line's formed about its point at `near`.
    fn edges<S: BandSurface>(&self, surface: &S, near: f64, distance: f64, tol: Tolerance)
    -> Edges;
}

impl BandCurve for Line {
    #[inline]
    fn closed(&self) -> bool {
        false
    }

    fn edges<S: BandSurface>(
        &self,
        surface: &S,
        near: f64,
        distance: f64,
        tol: Tolerance,
    ) -> Edges {
        let mut edges = Edges::new();
        let direction = self.direction().vector();
        for &t in &surface.line_edges(self.point_at(near), direction, distance, tol) {
            edges.push(near + t);
        }
        edges
    }
}

impl<C: Conic> BandCurve for C {
    #[inline]
    fn closed(&self) -> bool {
        matches!(self.shape(), ConicShape::Ellipse { .. })
    }

    fn edges<S: BandSurface>(
        &self,
        surface: &S,
        _near: f64,
        distance: f64,
        tol: Tolerance,
    ) -> Edges {
        surface.conic_edges(self, distance, tol)
    }
}

/// The answer over `range` for a curve within [`NEAR`] tolerances of the
/// surface at five samples of it, from its stretches within the
/// tolerance; `None` otherwise, for the substituted equation to answer.
#[inline]
pub(crate) fn near_over_range<C: BandCurve, S: BandSurface>(
    curve: &C,
    surface: &S,
    (low, high): (f64, f64),
    tol: Tolerance,
) -> Option<ConicSurfaceIntersection> {
    let distance = NEAR * tol.confusion;
    RANGE_SAMPLES
        .iter()
        .all(|&f| {
            let t = low + f * (high - low);
            surface.signed_distance(curve.point_at(t)).abs() <= distance
        })
        .then(|| read_stretches(curve, surface, Some((low, high)), tol))
}

/// Whether the closed `curve` is within [`NEAR`] tolerances of the
/// surface at five samples around the turn.
#[inline]
pub(crate) fn closed_reads_near<C: BandCurve, S: BandSurface>(
    curve: &C,
    surface: &S,
    tol: Tolerance,
) -> bool {
    let distance = NEAR * tol.confusion;
    CLOSED_CONIC_SAMPLES
        .iter()
        .all(|&t| surface.signed_distance(curve.point_at(t)).abs() <= distance)
}

/// The curve's contacts with the surface read from its stretches within
/// the tolerance: over `range`, each at its parameter in it, or around a
/// closed curve without one (or with a range of a whole turn or more), at
/// its parameter in `[0, 2π)`. Kept out of line: a curve reaches it only
/// near the surface, or with a contact past a range end.
#[cold]
#[inline(never)]
pub(crate) fn read_stretches<C: BandCurve, S: BandSurface>(
    curve: &C,
    surface: &S,
    range: Option<(f64, f64)>,
    tol: Tolerance,
) -> ConicSurfaceIntersection {
    let band = tol.confusion;
    let at = |t: f64| surface.signed_distance(curve.point_at(t));
    match range {
        Some((low, high)) if !curve.closed() || high - low < TAU => {
            let edges = curve.edges(surface, 0.5 * (low + high), band, tol);
            read_range(curve, &at, &edges, (low, high), band)
        }
        _ => {
            let edges = curve.edges(surface, 0.0, band, tol);
            read_turn(curve, &at, &edges, band)
        }
    }
}

/// The stretches of a curve over `[low, high]`, split at the `edges`
/// inside it.
fn read_range<C: BandCurve>(
    curve: &C,
    at: &impl Fn(f64) -> f64,
    edges: &[f64],
    (low, high): (f64, f64),
    band: f64,
) -> ConicSurfaceIntersection {
    let mut bounds = InlineList::<f64, 10>::new();
    bounds.push(low);
    for &edge in edges {
        // A closed curve's edges into the turn from the range start.
        let edge = if curve.closed() {
            low + (edge - low).rem_euclid(TAU)
        } else {
            edge
        };
        if low < edge && edge < high {
            bounds.push(edge);
        }
    }
    bounds.sort_unstable_by(f64::total_cmp);
    bounds.push(high);
    let count = bounds.len() - 1;
    let mut inside = [false; 9];
    for (i, slot) in inside.iter_mut().enumerate().take(count) {
        *slot = at(0.5 * (bounds[i] + bounds[i + 1])).abs() <= band;
    }
    let inside = &inside[..count];
    if inside.iter().all(|&i| i) {
        return ConicSurfaceIntersection::Coincident;
    }
    let mut hits = Vec::new();
    let mut i = 0;
    while i < count {
        if !inside[i] {
            i += 1;
            continue;
        }
        let start = bounds[i];
        while i < count && inside[i] {
            i += 1;
        }
        let (parameter, multiplicity) = contact(at, start, bounds[i]);
        hits.push(ConicSurfaceHit {
            parameter,
            point: curve.point_at(parameter),
            multiplicity,
        });
    }
    if hits.is_empty() {
        ConicSurfaceIntersection::Empty
    } else {
        ConicSurfaceIntersection::Hits(hits)
    }
}

/// The stretches all around a closed curve, split at the `edges`.
fn read_turn<C: BandCurve>(
    curve: &C,
    at: &impl Fn(f64) -> f64,
    edges: &[f64],
    band: f64,
) -> ConicSurfaceIntersection {
    let mut turn = Edges::new();
    for &t in edges {
        turn.push(t.rem_euclid(TAU));
    }
    turn.sort_unstable_by(f64::total_cmp);
    let edges = turn;
    let within = |t: f64| at(t).abs() <= band;
    if edges.is_empty() {
        return if within(0.0) {
            ConicSurfaceIntersection::Coincident
        } else {
            ConicSurfaceIntersection::Empty
        };
    }
    // The stretches between consecutive edges, around the turn.
    let count = edges.len();
    let stretch = |i: usize| {
        let start = edges[i];
        let end = if i + 1 < count {
            edges[i + 1]
        } else {
            edges[0] + TAU
        };
        (start, end)
    };
    let mut inside = [false; 8];
    for (i, slot) in inside.iter_mut().enumerate().take(count) {
        let (start, end) = stretch(i);
        *slot = within(0.5 * (start + end));
    }
    let inside = &inside[..count];
    // Edges alone, with no stretch beyond the tolerance, are rounding:
    // the curve is within it all along.
    let Some(first_out) = inside.iter().position(|&i| !i) else {
        return ConicSurfaceIntersection::Coincident;
    };
    // Runs of consecutive stretches within the tolerance, from the
    // stretch after one beyond it round to that one, which closes the
    // last run.
    let mut hits = Vec::new();
    let mut run: Option<(f64, f64)> = None;
    for k in 1..=count {
        let i = (first_out + k) % count;
        let (start, end) = stretch(i);
        if inside[i] {
            run = Some(match run {
                Some((low, _)) => (low, unwrapped(low, end)),
                None => (start, end),
            });
        } else if let Some((low, high)) = run.take() {
            let (t, multiplicity) = contact(at, low, high);
            let parameter = wrap_angle(t);
            hits.push(ConicSurfaceHit {
                parameter,
                point: curve.point_at(parameter),
                multiplicity,
            });
        }
    }
    if hits.is_empty() {
        return ConicSurfaceIntersection::Empty;
    }
    hits.sort_unstable_by(|x, y| x.parameter.total_cmp(&y.parameter));
    ConicSurfaceIntersection::Hits(hits)
}

/// `end` moved by whole turns to lie after `start`, for a run of
/// stretches that passes the start of the turn.
fn unwrapped(start: f64, end: f64) -> f64 {
    let mut end = end;
    while end < start {
        end += TAU;
    }
    end
}

/// The one contact of a run, or of its piece in a range, `[low, high]`
/// within the tolerance, and its multiplicity: the crossing of the
/// surface nearest the middle, found where the distance changes sign
/// between [`RUN_SAMPLES`] samples, else the point where the curve comes
/// nearest. It crosses, multiplicity 1, when the distance changes sign an
/// odd number of times along it, and touches, multiplicity 2, otherwise.
fn contact(at: &impl Fn(f64) -> f64, low: f64, high: f64) -> (f64, u32) {
    let middle = 0.5 * (low + high);
    let step = (high - low) / RUN_SAMPLES as f64;
    let (mut crossings, mut chosen) = (0u32, None::<f64>);
    let (mut previous, mut at_previous) = (low, at(low));
    for k in 1..=RUN_SAMPLES {
        let t = if k == RUN_SAMPLES {
            high
        } else {
            low + step * k as f64
        };
        let value = at(t);
        if value.signum() != at_previous.signum() {
            let crossing = sign_change(at, previous, t, at_previous);
            crossings += 1;
            if chosen.is_none_or(|c| (crossing - middle).abs() < (c - middle).abs()) {
                chosen = Some(crossing);
            }
        }
        (previous, at_previous) = (t, value);
    }
    match chosen {
        Some(t) => (t, if crossings % 2 == 1 { 1 } else { 2 }),
        None => (nearest(at, low, high), 2),
    }
}

/// Where the distance changes sign between `low` and `high`, by
/// bisection; `at_low` is its value at `low`.
fn sign_change(at: &impl Fn(f64) -> f64, low: f64, high: f64, at_low: f64) -> f64 {
    let (mut low, mut high) = (low, high);
    for _ in 0..STEPS {
        let mid = 0.5 * (low + high);
        if mid <= low || mid >= high {
            break;
        }
        if at(mid).signum() == at_low.signum() {
            low = mid;
        } else {
            high = mid;
        }
    }
    0.5 * (low + high)
}

/// Where the distance is smallest between `low` and `high`: the smallest
/// of a few samples, refined by golden section between its neighbours.
fn nearest(at: &impl Fn(f64) -> f64, low: f64, high: f64) -> f64 {
    const SAMPLES: usize = 16;
    let step = (high - low) / SAMPLES as f64;
    let sample = |k: usize| low + step * k as f64;
    let best = (0..=SAMPLES)
        .min_by(|&i, &j| at(sample(i)).abs().total_cmp(&at(sample(j)).abs()))
        .unwrap_or(0);
    let (mut left, mut right) = (
        sample(best.saturating_sub(1)),
        sample((best + 1).min(SAMPLES)),
    );
    let ratio = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..STEPS {
        let (first, second) = (
            right - ratio * (right - left),
            left + ratio * (right - left),
        );
        if at(first).abs() <= at(second).abs() {
            right = second;
        } else {
            left = first;
        }
    }
    0.5 * (left + right)
}

#[cfg(test)]
mod tests;
