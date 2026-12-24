//! Numeric surface-surface intersection by marching: seeds from the
//! exact intersections of iso-curves with the other surface, from pairs
//! of Bézier patches, or from a parameter grid, traced along the
//! intersection and fitted.
//!
//! [`marching_intersection`] composes three modules: the seeding policy
//! ([`seeding`]) says where traces start, the tracer ([`tracer`]) runs
//! the step loop from each seed, and both ask the surface pair ([`pair`])
//! for what they need at a point on both surfaces. The coincidence check
//! ([`coincidence`]) runs first, then the boundary curves of either
//! surface lying on the other are kept whole
//! ([`shared_boundary_curves`]).

mod coincidence;
mod level_extrema;
mod pair;
mod seeding;
mod shared_boundary_curves;
mod tracer;

pub(crate) use pair::{REACH, anchor, own_size};

use crate::BSplineConstructionError;
use crate::geometry::curves::fitting::{
    hermite_knots, hermite_spline, interpolate_with_companions, periodic_hermite_spline,
    without_confused,
};
use crate::geometry::curves::{
    BSplineCurve, BSplineCurve2D, Curve, Curve2D, ParametricCurve, ParametricCurve2D,
};
use crate::geometry::surfaces::ParametricSurface;
use crate::math::numeric::boxtree::{Aabb, boxes_apart};
use crate::operations::intersect::numeric::bezier_pieces;
use crate::operations::intersect::results::completeness::{box_union, of_reason, stronger};
use crate::operations::intersect::{
    Completeness, IncompleteReason, IntersectionCurve, SurfaceSurfaceIntersection,
    SurfaceSurfaceRegion,
};
use crate::{BoundingBox, Point, Point2D, Tolerance, Vector, Vector2D};
use pair::SurfacePair;
use seeding::Seed;
use tracer::{Cut, Trace, Tracer, chord_deviation};

/// Marching surface-surface intersection for any two parametric surfaces.
///
/// First, a surface with bounded parameters is checked for lying on the
/// other (see [`lies_on`](coincidence::lies_on)): a 7 by 7 grid of its
/// points, every one within confusion of the other surface with the
/// normals parallel there.
/// Marching follows the curves where surfaces cross, and has none to
/// follow on surfaces lying on each other; seeding there would find the
/// whole of each iso-curve lying on the other surface, slowly. So when
/// each lies on the other, the result is coincident, its completeness
/// [`Completeness::Sampled`]; when one lies on the other, which extends
/// beyond it or is unbounded, the result is
/// [`Completeness::Incomplete`] with one
/// [`IncompleteReason::Unseparated`] region covering the one lying on the
/// other. The check stops at the first sample off the other surface, so
/// crossing surfaces pay one or two projections for it.
///
/// Otherwise, each boundary curve of either surface (the bound of a
/// bounded parameter) lying on the other is one curve, sampled along its
/// own parameter (see
/// [`shared_boundary_curves`](shared_boundary_curves::shared_boundary_curves),
/// ADR 0052): a trace along it would run on a parameter bound of both
/// surfaces, ending wherever a rounding takes a step out. Seeds on it are
/// then found on it and not traced.
///
/// Then, when one surface is elementary and the other elementary or a B-spline,
/// seeds are the points where the iso-curves of an elementary side meet
/// the other surface, found by the routed curve-surface intersection
/// (exact against an elementary surface, the Bézier piece search against
/// a B-spline):
/// - cylinder and cone: 24 rulings (iso-`u` lines) over the period, and
///   24 circles (iso-`v`) across the other surface's bounding box grown by
///   10 %, or the circle at `v = 0` against a surface without one;
/// - sphere: 24 iso-`u` great circles over half the period (each is a
///   whole meridian circle);
/// - torus: 24 iso-`u` circles over the period;
/// - plane: 24 lines each way across the other surface's bounding box,
///   grown by 10 %; against a surface without one (a plane, cylinder or
///   cone), its two iso-lines through its origin.
///
/// Circles are left out against a torus, which they meet only through a
/// sampled search. Both sides seed when both are elementary. A B-spline
/// side adds its own parameter grid (below), and so do both sides when
/// both surfaces are bounded (spheres, tori, B-splines), where a small
/// loop may lie between the iso-curves. A line is
/// intersected whole, so an unbounded direction is searched whole: an
/// intersection far from the parameter origin is found. Seeds landing on
/// the same point (a sphere's pole, a cone's apex) are traced from once.
///
/// A plane, cylinder or cone against a swept surface of a bounded profile
/// is seeded the same way: from 24 iso-curves of the swept surface, the
/// rulings of an extrusion or the circles of a surface of revolution, met
/// in closed form; and, for the curves running along those, from 12 each
/// way of the elementary side, a plane's lines or the rulings and circles
/// of a cylinder or cone, met by the search by pieces, the lines inside
/// `within` only.
///
/// Otherwise (a torus against a torus, any other pair with a swept
/// surface, or a surface defined outside the crate) seeds come from both parameter grids (unbounded
/// directions sampled over a window read from the other surface, see
/// [`seed_window`](seeding::seed_window)): the samples where the distance to
/// the other surface is a local minimum are converged onto the
/// intersection by Newton's method on `S1(u1, v1) = S2(u2, v2)`, so curves
/// running between grid lines are found too.
///
/// Where the grid seeds all lie where the surfaces touch rather than
/// cross (see [`grazes`](SurfacePair::grazes)), the iso-curve seeds are
/// left out: an iso-curve touching a B-spline surface is settled by
/// halving down to the search's smallest pieces, which costs far more
/// than tracing the touch.
///
/// Each seed traces both ways along the `N1 x N2` tangent; every step is
/// corrected by Newton's method on the same system plus the plane through
/// the predicted point normal to the tangent. The step length follows the
/// curvature (a chord deviation of about `1000 * confusion`, but no more
/// than a thousandth of the smaller surface's size, see
/// [`chord_deviation`]), with no fixed cap. A step is halved when the
/// intersection at its midpoint, converged onto both surfaces, strays
/// from the chord by more than twice that deviation, or, where the
/// surfaces cross, when the fitted segment between the step's ends lies
/// there more than a quarter of confusion off either surface, or the
/// fitted segment in either surface's parameters puts the surface's point
/// that far from it (see [`step_error`](Tracer::step_error)), or when it
/// crosses more than one
/// knot in a parameter of a B-spline side, so that it never steps over a
/// whole knot span (within a span the control points bound the features). The segment's error grows as the fourth
/// power of the step, which sizes the next step. A trace ends
/// when it closes a loop, stalls, reaches a parameter bound, or leaves
/// the trace box (see [`trace_box`](SurfacePair::trace_box)), its last
/// point then lying on the bound or the box. The box of a bounded side
/// holds the whole intersection, so leaving it stops a runaway trace
/// only. Where both surfaces are unbounded, the box is the caller's
/// `within`: a branch ends on it, and nothing beyond it was asked for.
/// Without `within` the box is grown from the seeds, and leaving it cuts
/// a branch: the result is then [`Completeness::Incomplete`] with reason
/// [`IncompleteReason::Unbounded`] and a region at each cut. `within`
/// also spans the seeds of the unbounded parameters (see
/// [`seed_window`](seeding::seed_window)) and the patches the later seeds
/// search, where both surfaces are unbounded. Where branches cross,
/// the surfaces touch and a trace stalls, no smooth step turning onto
/// another branch: the branches crossing there are seeded a first step
/// along each way (see [`branch_seeds`](seeding::branch_seeds)), since
/// the grids seed a stretch between two crossings only where the surfaces
/// are closest. Where the surfaces cross, traces fit cubic Hermite curves
/// through the traced points and their exact tangents (see
/// [`hermite_spline`]), so the curve between the points stays within
/// confusion of both surfaces, not only the points. Where they touch, the
/// tangents are found only to within confusion, and traces fit
/// [`BSplineCurve`] interpolants (degree 3, closed loops by repeated end
/// points). Both leave out the points closer than the fit can separate
/// (see [`without_confused`]). Each curve comes with its curves in the
/// parameters of both surfaces, fitted on its knots from the parameters
/// the trace walked (see [`Fitted::new`]).
///
/// A seed where the surfaces touch (their normals parallel, or so nearly
/// that moving one surface by confusion makes them touch; see
/// [`grazes`](SurfacePair::grazes)) is traced along the direction in
/// which they keep touching (see
/// [`contact_direction`](SurfacePair::contact_direction)), each step
/// corrected by damped least squares (see
/// [`meet_touching`](SurfacePair::meet_touching)), and the curve is
/// reported tangent. A touch whose trace stays shorter than a first step
/// is a contact point.
///
/// Where a surface's parameters give it no tangent plane, no step can
/// be taken. At a sphere's pole the geometry still has one (see
/// [`grazes`](SurfacePair::grazes)), so a touch there is a contact point and a crossing is
/// traced through it. At a cone's apex or a spindle torus's points on its
/// axis the surface itself has none: the curves through the point are
/// seeded a first step from it, where the other surface meets the ring
/// of points around it (see [`singular_point_seeds`](seeding::singular_point_seeds)),
/// both for a seed landing there and for those points of either surface
/// lying on the other, seeded whether or not another seed lands there. A
/// seed no trace can leave, where the surfaces cross, that no traced
/// curve passes through makes the result [`Completeness::Incomplete`]
/// with an [`IncompleteReason::Unseparated`] region at the seed (see
/// [`Traced::unexplained_regions`]) rather than being dropped.
///
/// Two B-spline surfaces (see [`ParametricSurface::as_bspline`]) are
/// seeded from pairs of their Bézier patches instead. The pairs whose
/// control points' boxes overlap are halved until the hulls part, or
/// until both pieces are flat and their normals provably never parallel:
/// then no closed loop of the intersection hides within the pair, and a
/// seed converged from its centre, unless a traced curve already crosses
/// it, finds the curves through it. Pairs whose normals may be parallel
/// (a tangency, or a small loop) are halved down to `1e4 * confusion`
/// across. Loops smaller than the grid spacing are found this way; a
/// search that exhausts its budget (overlapping surfaces) traces the grid
/// seeds too.
///
/// Every other pair adds the same patch-pair seeds once its iso-curve or
/// grid seeds are traced, when both surfaces convert to patches: an
/// elementary or swept surface becomes its exact rational B-spline, an
/// unbounded one over the other's box grown by a margin (ADR 0026). That
/// search drops a pair whose normals are never parallel as soon as a
/// curve traced already crosses it: no loop hides inside, and its seed
/// would land on that curve. It halves only around what the traces leave
/// unexplained. A bump of a B-spline finer than its grid, or a small cap
/// a plane cuts off a torus, is found this way. The search is left out
/// where it would find nothing new at a high cost: when both surfaces are
/// bounded and neither is a B-spline (two spheres or tori, which both
/// grids sample at their own scale), and when every iso-curve or grid
/// seed lies where the surfaces only touch (the search would halve along
/// the whole touch).
///
/// The fits are APPROXIMATIONS (each curve's
/// [`deviation`](IntersectionCurve::deviation) reports its own, within
/// confusion where the surfaces cross, except where the parameters of a
/// surface degenerate on the curve, as where it runs through a sphere's
/// pole — assert residuals, not containment; a curve whose deviation
/// exceeds confusion makes the result [`Completeness::Incomplete`] with
/// an [`IncompleteReason::LooseFit`] region over it): exact
/// classification stays with the exact intersection
/// ([`IntersectExact::intersect_exact`](crate::IntersectExact::intersect_exact)). Likewise
/// a coincidence check that sees only whole surfaces (two
/// patches overlapping in part are marched: the seeds where they lie on
/// each other make the result `Incomplete` with an `Unseparated` region
/// around them, but spurious curves may still cross the overlap), and a fixed number of seeding iso-curves or grid samples (a
/// loop that no seeding iso-curve crosses, or that leaves no distance
/// minimum on either grid, is missed where neither the extremum search
/// nor the patch-pair search of the later seeds finds it) —
/// v1 heuristics, documented so
/// callers can judge fit.
pub(crate) fn marching_intersection<A, B>(
    a: &A,
    b: &B,
    within: Option<&BoundingBox>,
    tol: Tolerance,
) -> SurfaceSurfaceIntersection
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let pair = SurfacePair::new(a, b).within(within);
    if let Some(coincident) = coincidence::coincidence(pair, tol) {
        return coincident;
    }
    result_of(pair, traced_intersection(pair, tol, true), tol)
}

/// The result of marching on `pair`, from what was `traced`.
fn result_of<A, B>(
    pair: SurfacePair<A, B>,
    traced: Traced,
    tol: Tolerance,
) -> SurfaceSurfaceIntersection
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let coincident = coincidence::coincident_region(pair, &traced.coincident_seeds, tol);
    let unexplained = traced.unexplained_regions(pair);
    let mut loose_fits = traced.unfitted;
    let curves = traced
        .curves
        .into_iter()
        .map(|fitted| {
            let deviation = fitted.deviation(pair);
            if deviation > tol.confusion {
                loose_fits.push(fitted.region());
            }
            let [first, second] = fitted.uv_curves;
            IntersectionCurve {
                parameter_range: fitted.curve.bounds(),
                curve: Curve::BSpline(fitted.curve),
                first_uv_curve: Some(Curve2D::BSpline(first)),
                second_uv_curve: Some(Curve2D::BSpline(second)),
                tangent: fitted.touching,
                deviation,
            }
        })
        .collect();
    let completeness = completeness_of([
        (
            IncompleteReason::Unseparated,
            coincident.into_iter().chain(unexplained).collect(),
        ),
        (
            IncompleteReason::Unbounded,
            traced.cuts.into_iter().map(cut_region).collect(),
        ),
        (IncompleteReason::LooseFit, loose_fits),
    ]);
    SurfaceSurfaceIntersection::numeric(curves, traced.contact_points, completeness)
}

/// The completeness of a marching result from its regions of each
/// reason. Sampled, unless the march could not separate the curves
/// somewhere ([`Unseparated`](IncompleteReason::Unseparated): where the
/// surfaces lie on each other, or at a seed no trace could leave, see
/// [`Traced::unexplained_regions`]), a branch of unbounded surfaces was
/// cut at the trace box ([`Unbounded`](IncompleteReason::Unbounded)), or
/// a curve was fitted farther off than the confusion or could not be
/// fitted at all ([`LooseFit`](IncompleteReason::LooseFit), #311). With more than one,
/// the reason is the strongest (see [`stronger`]) and every region is
/// kept.
fn completeness_of(
    regions_by_reason: [(IncompleteReason, Vec<SurfaceSurfaceRegion>); 3],
) -> Completeness<SurfaceSurfaceRegion> {
    let reason = regions_by_reason
        .iter()
        .filter(|(_, regions)| !regions.is_empty())
        .map(|&(reason, _)| reason)
        .reduce(stronger);
    let Some(reason) = reason else {
        return Completeness::Sampled;
    };
    let regions = regions_by_reason
        .into_iter()
        .flat_map(|(_, regions)| regions)
        .collect();
    of_reason(regions, reason)
}

/// The region of a branch cut at the trace box (see [`Cut`]): the
/// parameter ranges spanned by the last point inside the box and the
/// exit, and the box around the two points. The branch continues beyond
/// the exit, so a missed hit or further branch lies beyond that range.
fn cut_region(cut: Cut) -> SurfaceSurfaceRegion {
    let ((inside, p), (exit, q)) = (cut.inside, cut.exit);
    let span = |k: usize| (inside[k].min(exit[k]), inside[k].max(exit[k]));
    let (min_corner, max_corner) = box_union((p, p), (q, q));
    SurfaceSurfaceRegion {
        first_u_range: span(0),
        first_v_range: span(1),
        second_u_range: span(2),
        second_v_range: span(3),
        min_corner,
        max_corner,
    }
}

/// The curves traced from every seed of the seeding policy, in order:
/// those of [`seeding::seeds`], then those of [`seeding::later_seeds`]
/// when the policy says so and the first seeds traced more than touches:
/// along a touch the patch-pair search would halve every pair down to its
/// smallest pieces.
///
/// The trace box is grown from the seeds it is traced from (see
/// [`Tracer::new`]), so the seeds of the second round, which may lie
/// beyond the first box, get a box grown to hold them too.
///
/// A seed no trace leaves, at a point where a surface's parameters give it
/// no tangent plane, is seeded around (see
/// [`seeding::singular_point_seeds`]) unless `around_singular_points` is
/// false, which only tests set, to see what the march reports without it.
fn traced_intersection<A, B>(
    pair: SurfacePair<A, B>,
    tol: Tolerance,
    around_singular_points: bool,
) -> Traced
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let mut traced = Traced::new(chord_deviation(pair, tol), around_singular_points);
    traced.keep_shared_boundary_curves(pair, tol);
    let (seeds, later) = seeding::seeds(pair, tol);
    let mut reached: Vec<[f64; 4]> = seeds.iter().map(|seed| seed.parameters()).collect();
    traced.follow_seeds(&Tracer::new(pair, tol, &reached), seeds, tol);
    if later && !traced.only_touches() {
        let seeds = seeding::later_seeds(pair, &|b| traced.crosses(b), tol);
        reached.extend(seeds.iter().map(|seed| seed.parameters()));
        traced.follow_seeds(&Tracer::new(pair, tol, &reached), seeds, tol);
    }
    traced
}

/// [`marching_intersection`] seeded from the parameter grids alone.
#[cfg(test)]
pub(crate) fn grid_marching<A, B>(a: &A, b: &B, tol: Tolerance) -> Vec<BSplineCurve>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let pair = SurfacePair::new(a, b);
    let seeds = seeding::both_grid_seeds(pair, tol);
    let tracer = Tracer::new(pair, tol, &seeds);
    let mut traced = Traced::new(chord_deviation(pair, tol), true);
    for seed in seeds {
        traced.follow(&tracer, seed, tol);
    }
    traced
        .curves
        .into_iter()
        .map(|fitted| fitted.curve)
        .collect()
}

/// [`marching_intersection`] without the seeds around a singular point
/// (see [`seeding::singular_point_seeds`]).
#[cfg(test)]
pub(crate) fn marching_without_singular_seeds<A, B>(
    a: &A,
    b: &B,
    tol: Tolerance,
) -> SurfaceSurfaceIntersection
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let pair = SurfacePair::new(a, b);
    result_of(pair, traced_intersection(pair, tol, false), tol)
}

/// The curves of [`marching_intersection`], fitted.
#[cfg(test)]
pub(crate) fn marched_curves<A, B>(a: &A, b: &B, tol: Tolerance) -> Vec<BSplineCurve>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    marching_intersection(a, b, None, tol)
        .curves()
        .iter()
        .filter_map(|piece| match &piece.curve {
            Curve::BSpline(curve) => Some(curve.clone()),
            _ => None,
        })
        .collect()
}

/// The curves traced so far, fitted (see [`Fitted`]); the points where they touch
/// without a curve to trace; the seeds where they lie on each other (see
/// [`SurfacePair::osculates`]); the seeds no trace could leave, the
/// surfaces crossing there (see [`Trace::Lost`]); the branches cut at the
/// trace box of unbounded surfaces (see [`Cut`]); and the traced
/// polylines: the box around each, the boxes around its runs of `RUN`
/// segments, and its points. Whether a lost seed at a singular point is
/// seeded around (see [`traced_intersection`]), and the chord deviation
/// the traces' steps keep to (see [`chord_deviation`]), which sets how
/// far a point may lie from a traced polyline and still be on its curve.
struct Traced {
    curves: Vec<Fitted>,
    unfitted: Vec<SurfaceSurfaceRegion>,
    contact_points: Vec<Point>,
    coincident_seeds: Vec<[f64; 4]>,
    lost_seeds: Vec<[f64; 4]>,
    cuts: Vec<Cut>,
    traces: Vec<(Aabb, Vec<Aabb>, Vec<Point>)>,
    around_singular_points: bool,
    chord_deviation: f64,
}

impl Traced {
    /// Nothing traced yet, the steps keeping to `chord_deviation`.
    fn new(chord_deviation: f64, around_singular_points: bool) -> Self {
        Traced {
            curves: Vec::new(),
            unfitted: Vec::new(),
            contact_points: Vec::new(),
            coincident_seeds: Vec::new(),
            lost_seeds: Vec::new(),
            cuts: Vec::new(),
            traces: Vec::new(),
            around_singular_points,
            chord_deviation,
        }
    }

    /// Follows each of `seeds` in order (see [`follow`](Self::follow)),
    /// starting it unless a curve traced so far crosses its patches.
    fn follow_seeds<A, B>(&mut self, tracer: &Tracer<A, B>, seeds: Vec<Seed>, tol: Tolerance)
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        for seed in seeds {
            if let Some(start) = seed.start(&tracer.pair(), |b| self.crosses(b), tol) {
                self.follow(tracer, start, tol);
            }
        }
    }

    /// Traces the curve through `seed` unless it was traced already, then
    /// the seeds that trace finds (see [`follow_one`](Self::follow_one)),
    /// until every branch reached is traced.
    fn follow<A, B>(&mut self, tracer: &Tracer<A, B>, seed: [f64; 4], tol: Tolerance)
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        let mut pending = vec![seed];
        while let Some(seed) = pending.pop() {
            pending.extend(self.follow_one(tracer, seed, tol));
        }
    }

    /// Traces the curve through `seed`, first moved onto the crossing (see
    /// [`SurfacePair::polish`]), unless it was traced already, and
    /// returns the seeds on the branches it reached: those crossing where
    /// its trace stalled (see [`seeding::branch_seeds`]), or, where no
    /// trace leaves the seed, those around it when it is a singular point
    /// of a surface (see [`seeding::singular_point_seeds`]). A seed where
    /// the surfaces touch is kept as a contact point when no curve runs
    /// from it; a seed no trace leaves where they cross is kept as lost.
    fn follow_one<A, B>(
        &mut self,
        tracer: &Tracer<A, B>,
        seed: [f64; 4],
        tol: Tolerance,
    ) -> Vec<[f64; 4]>
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        let pair = tracer.pair();
        // Seeds near a traced polyline are on its curve (the trace's chord
        // deviation exceeds confusion, so tight containment cannot decide
        // duplication). Near-tangent distinct curves (closer than this)
        // are out of scope. A seed is polished only once it is not found
        // on a curve as it is, and looked for again from where it lands.
        let traced =
            |p: Point| !tracer.encloses(p) || self.crosses(&[p.x, p.y, p.z, p.x, p.y, p.z]);
        if traced(pair.point(seed)) {
            return Vec::new();
        }
        let seed = pair.polish(seed, tol);
        let p = pair.point(seed);
        if traced(p) {
            return Vec::new();
        }
        let (points, tangents, parameters, stalls, touching, cuts) = match tracer.trace(seed) {
            Trace::Curve {
                points,
                tangents,
                parameters,
                stalls,
                touching,
                cuts,
            } => (points, tangents, parameters, stalls, touching, cuts),
            Trace::Touch => {
                let gap = 8.0 * self.chord_deviation;
                if pair.osculates(seed, tol) {
                    // The surfaces lie on each other here: no point stands
                    // for the contact.
                    self.coincident_seeds.push(seed);
                } else if self.contact_points.iter().all(|q| q.distance(p) > gap) {
                    self.contact_points.push(p);
                }
                return Vec::new();
            }
            Trace::Lost => {
                // A seed lost already, met again from another source, has
                // been seeded around.
                let again = self
                    .lost_seeds
                    .iter()
                    .any(|&x| pair.point(x).distance(p) <= tol.confusion);
                if again {
                    return Vec::new();
                }
                self.lost_seeds.push(seed);
                if !self.around_singular_points {
                    return Vec::new();
                }
                return seeding::singular_point_seeds(pair, seed, tol);
            }
        };
        // Only the box of unbounded surfaces cuts a branch: the box of a
        // bounded side catches runaway steps alone.
        if tracer.reports_cuts() {
            self.cuts.extend(cuts);
        }
        self.keep(pair, points, tangents, parameters, touching, tol);
        stalls
            .into_iter()
            .flat_map(|stall| seeding::branch_seeds(pair, stall, tol))
            .collect()
    }

    /// Keeps the curve through the traced `points`, each with its unit
    /// tangent and its parameters on both surfaces, fitted (see
    /// [`Fitted::new`]), and its polyline, which later seeds are looked
    /// for on (see [`crosses`](Self::crosses)).
    fn keep<A, B>(
        &mut self,
        pair: SurfacePair<A, B>,
        points: Vec<Point>,
        tangents: Vec<Vector>,
        parameters: Vec<[f64; 4]>,
        touching: bool,
        tol: Tolerance,
    ) where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        let along = tangents.into_iter().zip(parameters).collect();
        let (points, along) = without_confused(points, along, tol.confusion);
        match Fitted::new(&pair, &points, &along, touching, tol) {
            Ok(fitted) => self.curves.push(fitted),
            // Far beyond the model, where a coordinate no longer resolves
            // the confusion, the arc length summed along the trace can
            // stop growing over a step and no curve passes through the
            // points: the trace is a loose fit with no curve (#507).
            Err(_) => {
                let on = |side: usize| -> Vec<Point2D> {
                    along
                        .iter()
                        .map(|(_, x)| Point2D::new(x[2 * side], x[2 * side + 1]))
                        .collect()
                };
                self.unfitted
                    .push(region_holding(&points, [&on(0), &on(1)]));
            }
        }
        let coords: Vec<[f64; 3]> = points.iter().map(|p| [p.x, p.y, p.z]).collect();
        let runs = (1..coords.len())
            .step_by(RUN)
            .map(|k| bezier_pieces::bounding_box(&coords[k - 1..(k + RUN).min(coords.len())]))
            .collect();
        self.traces
            .push((bezier_pieces::bounding_box(&coords), runs, points));
    }

    /// Keeps each boundary curve of a surface lying on the other (see
    /// [`shared_boundary_curves::shared_boundary_curves`]) as a curve, unless
    /// a curve kept already runs through its ends and middle: a boundary
    /// curve of the second surface that is also one of the first. Seeds on a
    /// boundary curve are then found on it and not traced.
    fn keep_shared_boundary_curves<A, B>(&mut self, pair: SurfacePair<A, B>, tol: Tolerance)
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        for boundary in shared_boundary_curves::shared_boundary_curves(pair, tol) {
            let last = boundary.points.len() - 1;
            let kept_already = [0, last / 2, last].iter().all(|&k| {
                let p = boundary.points[k];
                self.crosses(&[p.x, p.y, p.z, p.x, p.y, p.z])
            });
            if !kept_already {
                self.keep(
                    pair,
                    boundary.points,
                    boundary.tangents,
                    boundary.parameters,
                    boundary.touching,
                    tol,
                );
            }
        }
    }

    /// The regions where the march could not tell what the curves do: one
    /// at each seed no trace could leave (see [`Trace::Lost`]) that no
    /// traced curve passes through. A curve may leave such a seed, as at a
    /// cone's apex, where the surface has no tangent plane to step along.
    /// Each region is the seed's parameters and point.
    fn unexplained_regions<A, B>(&self, pair: SurfacePair<A, B>) -> Vec<SurfaceSurfaceRegion>
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        self.lost_seeds
            .iter()
            .filter_map(|&x| {
                let p = pair.point(x);
                (!self.crosses(&[p.x, p.y, p.z, p.x, p.y, p.z])).then_some(SurfaceSurfaceRegion {
                    first_u_range: (x[0], x[0]),
                    first_v_range: (x[1], x[1]),
                    second_u_range: (x[2], x[2]),
                    second_v_range: (x[3], x[3]),
                    min_corner: p,
                    max_corner: p,
                })
            })
            .collect()
    }

    /// Whether something was traced and all of it is where the surfaces
    /// only touch: contact points and touching curves.
    fn only_touches(&self) -> bool {
        (!self.curves.is_empty() || !self.contact_points.is_empty())
            && self.curves.iter().all(|fitted| fitted.touching)
    }

    /// Whether a traced polyline passes through the box `b`, grown by the
    /// distance its chords may stray from the curve.
    fn crosses(&self, b: &Aabb) -> bool {
        // Steps keep `chord * turn` within 32 chord deviations, so a chord
        // strays at most a quarter of that from the curve.
        let gap = 8.0 * self.chord_deviation;
        let grown: Aabb = std::array::from_fn(|c| if c < 3 { b[c] - gap } else { b[c] + gap });
        self.traces.iter().any(|(bounds, runs, points)| {
            !boxes_apart(bounds, &grown, 0.0)
                && runs.iter().enumerate().any(|(r, run)| {
                    let first = r * RUN;
                    !boxes_apart(run, &grown, 0.0)
                        && points[first..(first + RUN + 1).min(points.len())]
                            .windows(2)
                            .any(|w| segment_meets_box(w[0], w[1], &grown))
                })
        })
    }
}

/// A traced curve, fitted: in space, and in the parameters of each
/// surface in the same parameter, with whether the surfaces touch along
/// it (see [`SurfacePair::grazes`]).
struct Fitted {
    curve: BSplineCurve,
    uv_curves: [BSplineCurve2D; 2],
    touching: bool,
}

impl Fitted {
    /// The fit of the traced `points`, each with its unit tangent and its
    /// parameters on both surfaces (`along`).
    ///
    /// Where the surfaces cross, the curve in space is the Hermite curve
    /// through the points and tangents (see [`hermite_spline`]), and each
    /// curve in parameters the Hermite curve on the same knots through the
    /// points' parameters, with the parameters' derivatives along it: the
    /// tangent carried back through the surface's partial derivatives (see
    /// [`SurfacePair::parameter_shifts`]). The curve on a surface then
    /// meets the curve in space to the same order between the points.
    /// Where the tangent plane degenerates, at a pole or an apex, the
    /// derivative is the one of the chords to the neighbouring points. A
    /// closed loop's curve in space is periodic (see
    /// [`periodic_hermite_spline`]); its curves in parameters are not, as
    /// one around a periodic direction ends a period away from its start.
    ///
    /// Where the surfaces touch, the tangents followed are directions of
    /// contact, which the curve need not take, and its points are found
    /// only to within confusion: interpolants fit the points and their
    /// parameters instead, on shared knots (see
    /// [`interpolate_with_companions`]).
    fn new<A, B>(
        pair: &SurfacePair<A, B>,
        points: &[Point],
        along: &[(Vector, [f64; 4])],
        touching: bool,
        tol: Tolerance,
    ) -> Result<Fitted, BSplineConstructionError>
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        let uv = |side: usize| -> Vec<Point2D> {
            along
                .iter()
                .map(|(_, x)| Point2D::new(x[2 * side], x[2 * side + 1]))
                .collect()
        };
        let uv_points = [uv(0), uv(1)];
        let (curve, uv_curves) = if touching {
            let degree = 3.min(points.len() - 1);
            interpolate_with_companions(
                points,
                [&uv_points[0], &uv_points[1]],
                degree,
                tol.confusion,
            )?
        } else {
            let tangents: Vec<Vector> = along.iter().map(|&(t, _)| t).collect();
            let knots = hermite_knots(points, &tangents);
            let mut derivatives: [Vec<Option<Vector2D>>; 2] = [Vec::new(), Vec::new()];
            for &(t, x) in along {
                for (side, (shift, _)) in pair.parameter_shifts(x, t, tol).into_iter().enumerate() {
                    derivatives[side].push(shift.map(|[du, dv]| Vector2D::new(du, dv)));
                }
            }
            let curve_on = |side: usize| {
                let derivatives = chord_derivatives(&uv_points[side], &derivatives[side], &knots);
                hermite_spline(&uv_points[side], &derivatives, &knots)
            };
            // A closed loop ends on its first point: periodic, so that a
            // piece of it can run across its start.
            let curve = if points.first() == points.last() {
                periodic_hermite_spline(points, &tangents, &knots)?
            } else {
                hermite_spline(points, &tangents, &knots)?
            };
            (curve, [curve_on(0)?, curve_on(1)?])
        };
        Ok(Fitted {
            curve,
            uv_curves,
            touching,
        })
    }

    /// The largest distance between the curve's point and each surface's
    /// point at its curve in parameters, at the middle of every span: where
    /// the fits stray furthest between the traced points they pass
    /// through, which the trace converged onto both surfaces.
    fn deviation<A, B>(&self, pair: SurfacePair<A, B>) -> f64
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        let [on_first, on_second] = &self.uv_curves;
        let distance_at = |t: f64| {
            let point = self.curve.point_at(t);
            let (first, second) = (on_first.point_at(t), on_second.point_at(t));
            let to_first = pair.first.point_at(first.x, first.y).distance(point);
            let to_second = pair.second.point_at(second.x, second.y).distance(point);
            to_first.max(to_second)
        };
        self.curve
            .knots()
            .windows(2)
            .map(|span| distance_at(0.5 * (span[0] + span[1])))
            .fold(0.0, f64::max)
    }

    /// The region the fit covers: the ranges of its curves in parameters
    /// and its box in space, each holding its control points, which hold
    /// the curve.
    fn region(&self) -> SurfaceSurfaceRegion {
        region_holding(
            self.curve.poles(),
            [self.uv_curves[0].poles(), self.uv_curves[1].poles()],
        )
    }
}

/// The region holding `points` in space and the points `on` each
/// surface's parameters: their ranges and their box.
fn region_holding(points: &[Point], on: [&[Point2D]; 2]) -> SurfaceSurfaceRegion {
    let range = |points: &[Point2D], coordinate: fn(&Point2D) -> f64| {
        points
            .iter()
            .map(coordinate)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
                (low.min(x), high.max(x))
            })
    };
    let (min_corner, max_corner) = points.iter().fold((points[0], points[0]), |corners, &p| {
        box_union(corners, (p, p))
    });
    SurfaceSurfaceRegion {
        first_u_range: range(on[0], |p| p.x),
        first_v_range: range(on[0], |p| p.y),
        second_u_range: range(on[1], |p| p.x),
        second_v_range: range(on[1], |p| p.y),
        min_corner,
        max_corner,
    }
}

/// The `derivatives` of the `values` at the `knots`, each missing one
/// taken from the chords to its neighbours: the chord between them
/// inside, the one chord to its neighbour at an end.
fn chord_derivatives(
    values: &[Point2D],
    derivatives: &[Option<Vector2D>],
    knots: &[f64],
) -> Vec<Vector2D> {
    let last = values.len() - 1;
    derivatives
        .iter()
        .enumerate()
        .map(|(k, derivative)| {
            derivative.unwrap_or_else(|| {
                let (before, after) = (k.saturating_sub(1), (k + 1).min(last));
                (values[after] - values[before]) * (1.0 / (knots[after] - knots[before]))
            })
        })
        .collect()
}

/// Segments of a traced polyline per box in [`Traced`].
const RUN: usize = 16;

/// Whether the segment from `p` to `q` meets the box `b`.
fn segment_meets_box(p: Point, q: Point, b: &Aabb) -> bool {
    let (from, d) = ([p.x, p.y, p.z], [q.x - p.x, q.y - p.y, q.z - p.z]);
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for c in 0..3 {
        if d[c] == 0.0 {
            if from[c] < b[c] || from[c] > b[c + 3] {
                return false;
            }
            continue;
        }
        let (t0, t1) = ((b[c] - from[c]) / d[c], (b[c + 3] - from[c]) / d[c]);
        lo = lo.max(t0.min(t1));
        hi = hi.min(t0.max(t1));
        if lo > hi {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests;
