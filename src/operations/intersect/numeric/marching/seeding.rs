//! Where marching starts its traces: which seed sources run on a pair of
//! surfaces, in what order, and when one is left out (see [`seeds`]).

use super::level_extrema::extremum_seeds;
use super::pair::{SurfacePair, swap, unit_normal};
use crate::geometry::curves::{Curve, ElementaryCurve, ParametricCurve, TrimmedCurve};
use crate::geometry::surfaces::parametric_surface::reference_widths;
use crate::geometry::surfaces::{
    BSplineSurface, ElementarySurface, ExtrusionSurface, ParametricSurface, RevolutionSurface,
    Surface,
};
use crate::math::numeric::boxtree::Aabb;
use crate::math::numeric::brent_minimum;
use crate::operations::intersect::CurveSurfaceIntersection;
use crate::operations::intersect::numeric::pairs_with_bspline::inside;
use crate::operations::intersect::numeric::patch_pairs;
use crate::operations::intersect::numeric::surface_patches::{
    SurfacePatches, aabb, grown, pair_patches,
};
use crate::operations::intersect::routing::{CurveOperand, route_curve_surface};
use crate::{BoundingBox, HasBoundingBox, Point, Tolerance};

/// Where a trace may start.
#[derive(Clone, Copy, Debug)]
pub(super) enum Seed {
    /// Parameters `[a_u, a_v, b_u, b_v]` of a point on both surfaces.
    On([f64; 4]),
    /// The centre of a pair of Bézier patches, converged onto both
    /// surfaces when the trace starts, unless a curve traced earlier
    /// crosses `skip_if_crossed`: the patches' overlap, given when every
    /// curve of their intersection leaves them, so that a curve crossing
    /// it was traced already.
    PatchPair {
        centre: [f64; 4],
        skip_if_crossed: Option<Aabb>,
    },
}

impl Seed {
    /// The parameters the seed starts from: those of a point on both
    /// surfaces, or the centre of its patch pair before it is converged.
    pub(super) fn parameters(self) -> [f64; 4] {
        match self {
            Seed::On(x) => x,
            Seed::PatchPair { centre, .. } => centre,
        }
    }

    /// The parameters to trace from, or `None` when the seed is skipped
    /// (`crossed` answers whether a curve traced so far crosses a box) or
    /// does not converge.
    pub(super) fn start<A, B>(
        self,
        pair: &SurfacePair<A, B>,
        crossed: impl FnOnce(&Aabb) -> bool,
        tol: Tolerance,
    ) -> Option<[f64; 4]>
    where
        A: ParametricSurface,
        B: ParametricSurface,
    {
        match self {
            Seed::On(x) => Some(x),
            Seed::PatchPair {
                centre,
                skip_if_crossed,
            } => {
                if skip_if_crossed.as_ref().is_some_and(crossed) {
                    return None;
                }
                pair.meet(centre, None, tol)
            }
        }
    }
}

/// The seeds of marching on `pair`, in the order they are traced (see
/// [`marching_intersection`](super::marching_intersection)), and whether
/// the seeds of [`later_seeds`] follow once these are traced:
/// - two B-splines: the centres of their patch pairs (see
///   [`patch_pairs`](patch_pairs::patch_pairs)), then both parameter grids
///   when that search exhausts its budget;
/// - each surface elementary or a B-spline, and one elementary, or one
///   unbounded elementary and the other swept: the seeds of
///   [`pair_seeds`], without repeats (see [`distinct_seeds`]);
/// - otherwise both parameter grids.
///
/// In the last two cases [`later_seeds`] follow, so that a loop smaller
/// than the spacing of the iso-curves and grids is found, except when
/// both surfaces are bounded and neither is a B-spline (see
/// [`grid_scale`]): both grids already sample each at its own scale.
/// [`marching_intersection`](super::marching_intersection) also leaves
/// them out when these seeds trace only touches.
pub(super) fn seeds<A, B>(pair: SurfacePair<A, B>, tol: Tolerance) -> (Vec<Seed>, bool)
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    if pair.first.as_bspline().is_some()
        && pair.second.as_bspline().is_some()
        && let Some(patches) = pair_patches(pair.first, pair.second, pair.within, tol)
    {
        let (mut seeds, complete) = patch_pair_seeds(&patches, &|_| false, tol);
        if !complete {
            seeds.extend(both_grid_seeds(pair, tol).into_iter().map(Seed::On));
        }
        return (seeds, false);
    }
    let mut points = match pair_seeds(pair, tol) {
        Some(seeds) => distinct_seeds(pair.first, seeds, tol),
        None => both_grid_seeds(pair, tol),
    };
    for seed in known_singular_seeds(pair, tol) {
        let p = pair.point(seed);
        if points
            .iter()
            .all(|&x| pair.point(x).distance(p) > tol.confusion)
        {
            points.push(seed);
        }
    }
    let later = !(grid_scale(pair.first) && grid_scale(pair.second));
    (points.into_iter().map(Seed::On).collect(), later)
}

/// The seeds searched once the seeds of [`seeds`] are traced:
/// - when one surface is elementary and the other converts to patches,
///   the iso-curves through the extrema of the elementary surface's level
///   along the other (see [`extremum_seeds`]);
/// - otherwise the centres of the patch pairs of the two surfaces when
///   both convert to patches (see [`pair_patches`]): a pair whose normals
///   are never parallel and whose overlap a traced curve crosses
///   (`traced`) is dropped, flat or not (see
///   [`patch_pairs`](patch_pairs::patch_pairs)), so that the search
///   halves only around what the traces left unexplained.
pub(super) fn later_seeds<A, B>(
    pair: SurfacePair<A, B>,
    traced: &dyn Fn(&Aabb) -> bool,
    tol: Tolerance,
) -> Vec<Seed>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    if let Some(points) = extremum_seeds(pair, tol) {
        return points.into_iter().map(Seed::On).collect();
    }
    pair_patches(pair.first, pair.second, pair.within, tol).map_or_else(Vec::new, |patches| {
        patch_pair_seeds(&patches, traced, tol).0
    })
}

/// Whether the parameter grid of `s` samples it at its own scale: `s`
/// is bounded, and not a B-spline, whose knot spans may hold features
/// finer than the grid.
fn grid_scale<S: ParametricSurface>(s: &S) -> bool {
    let ((u0, u1), (v0, v1)) = (s.u_bounds(), s.v_bounds());
    s.as_bspline().is_none() && [u0, u1, v0, v1].iter().all(|x| x.is_finite())
}

/// The centres of the patch pairs of `patches` (see
/// [`patch_pairs`](patch_pairs::patch_pairs)), in the surfaces' own
/// parameters, and whether that search finished within its budget.
fn patch_pair_seeds(
    (first, second): &(SurfacePatches, SurfacePatches),
    traced: &dyn Fn(&Aabb) -> bool,
    tol: Tolerance,
) -> (Vec<Seed>, bool) {
    let pairs = patch_pairs::patch_pairs(first, second, traced, tol);
    let centre = |patches: &SurfacePatches, r: [f64; 4]| {
        patches.parameters((0.5 * (r[0] + r[1]), 0.5 * (r[2] + r[3])))
    };
    let seeds = pairs
        .leaves
        .iter()
        .map(|leaf| {
            let [ra, rb] = leaf.rects;
            let ((a_u, a_v), (b_u, b_v)) = (centre(first, ra), centre(second, rb));
            Seed::PatchPair {
                centre: [a_u, a_v, b_u, b_v],
                skip_if_crossed: leaf.open.then_some(leaf.overlap),
            }
        })
        .collect();
    (seeds, pairs.complete)
}

/// Seeds on both surfaces when each is elementary or a B-spline, and one
/// is elementary, or when one is a plane, cylinder or cone and the other
/// swept from a bounded profile: the union of
/// - the points where the seeding iso-curves of an elementary or swept
///   side meet the other side exactly or through the search by pieces
///   (see [`family_seeds`]);
/// - a B-spline side's own parameter grid (see [`grid_seeds`]), and both
///   grids when both surfaces are bounded (spheres, tori, B-splines).
///
/// `None` otherwise: the caller then seeds from both grids.
fn pair_seeds<A, B>(pair: SurfacePair<A, B>, tol: Tolerance) -> Option<Vec<[f64; 4]>>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let (first, second) = (SeedTarget::of(pair.first)?, SeedTarget::of(pair.second)?);
    if (first.is_swept() && !second.is_unbounded_elementary())
        || (second.is_swept() && !first.is_unbounded_elementary())
    {
        return None;
    }
    let mut seeds = Vec::new();
    let mut seeded = false;
    // A B-spline side always seeds from its grid; so do both sides when
    // both are bounded (a sphere, torus or B-spline), where the families
    // alone may pass between small loops.
    let both_bounded = first.bounding_box().is_some() && second.bounding_box().is_some();
    if both_bounded || matches!(first, SeedTarget::BSpline(_)) {
        seeded = true;
        seeds.extend(grid_seeds(pair, tol));
    }
    if both_bounded || matches!(second, SeedTarget::BSpline(_)) {
        seeded = true;
        seeds.extend(grid_seeds(pair.swapped(), tol).into_iter().map(swap));
    }
    // Where the grids find the surfaces only touching, the iso-curves
    // touch the other surface too, and their search would settle each
    // touch by halving down to its smallest pieces: the families are left
    // out, and the touches traced from the grid seeds.
    if !seeds.is_empty() && seeds.iter().all(|&x| pair.grazes(x, tol)) {
        return Some(seeds);
    }
    if let Some(family) = family_seeds(first, second, pair.within, tol) {
        seeded = true;
        seeds.extend(family.into_iter().filter_map(|x| pair.meet(x, None, tol)));
    }
    if let Some(family) = family_seeds(second, first, pair.within, tol) {
        seeded = true;
        seeds.extend(
            family
                .into_iter()
                .filter_map(|x| pair.meet(swap(x), None, tol)),
        );
    }
    seeded.then_some(seeds)
}

/// `seeds` without those whose point on `a` lies within `tol.confusion`
/// of an earlier one's: the iso-curves through a sphere's pole or a cone's
/// apex, or coinciding lines of a plane, all give the same seed, and a
/// trace failing from it would be retried for each.
fn distinct_seeds<A: ParametricSurface>(
    a: &A,
    seeds: Vec<[f64; 4]>,
    tol: Tolerance,
) -> Vec<[f64; 4]> {
    let mut points: Vec<Point> = Vec::with_capacity(seeds.len());
    let mut kept = Vec::with_capacity(seeds.len());
    for seed in seeds {
        let p = a.point_at(seed[0], seed[1]);
        if points.iter().all(|q| q.distance(p) > tol.confusion) {
            points.push(p);
            kept.push(seed);
        }
    }
    kept
}

/// Seeds on the branches crossing next to where a trace stalled, at
/// parameters `x` (see [`Trace`](super::tracer::Trace)): a first step
/// along each branch (see [`SurfacePair::crossing_branches`]) both ways,
/// converged onto both surfaces in the plane normal to it. A trace stalls
/// at a crossing of branches, the turn onto another branch being no
/// smooth step; seeds farther along a branch may miss the stretch between
/// two crossings, which the grids seed only where the surfaces are
/// closest.
pub(super) fn branch_seeds<A, B>(
    pair: SurfacePair<A, B>,
    x: [f64; 4],
    tol: Tolerance,
) -> Vec<[f64; 4]>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let Some(branches) = pair.crossing_branches(x, tol) else {
        return Vec::new();
    };
    let p = pair.point(x);
    let h = pair.first_step(pair.second_forms(x, tol).as_ref(), tol);
    branches
        .into_iter()
        .flat_map(|d| [d * h, d * -h])
        .filter_map(|step| {
            let direction = step * (1.0 / h);
            pair.meet(pair.predict(x, step, tol), Some((p + step, direction)), tol)
        })
        .collect()
}

/// Seeds on the branches leaving `x`, a point on both surfaces where the
/// parameters of a surface give it no tangent plane (see
/// [`unit_normal`]): a cone's apex, a sphere's pole, a spindle torus's
/// points on its axis. No trace steps from there, so a curve through the
/// point is seeded a first step away from it instead, on each surface
/// singular at `x` (see [`ring_seeds`]).
///
/// Around an apex the branches leaving it are the generators of the cone
/// that lie on the other surface's tangent cone there: against another
/// cone through the same apex, their shared generators; against a smooth
/// surface, the generators in its tangent plane. A generator along which
/// the two only touch is a double direction: it is kept where the other
/// surface comes within confusion of the ring of points a first step
/// from the apex.
pub(super) fn singular_point_seeds<A, B>(
    pair: SurfacePair<A, B>,
    x: [f64; 4],
    tol: Tolerance,
) -> Vec<[f64; 4]>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let mut seeds = ring_seeds(pair, x, tol);
    seeds.extend(
        ring_seeds(pair.swapped(), swap(x), tol)
            .into_iter()
            .map(swap),
    );
    seeds
}

/// Seeds at the singular points of either surface of `pair` that lie
/// within confusion of the other (see [`singular_points`]), so that the
/// branches leaving them are seeded around (see [`singular_point_seeds`])
/// whether or not another seed lands there.
fn known_singular_seeds<A, B>(pair: SurfacePair<A, B>, tol: Tolerance) -> Vec<[f64; 4]>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    fn on_other<S: ParametricSurface, T: ParametricSurface>(
        surface: &S,
        other: &T,
        tol: Tolerance,
    ) -> Vec<[f64; 4]> {
        singular_points(surface)
            .into_iter()
            .filter_map(|point| {
                let hit = other.project_point(point, tol);
                let (u, v) = surface.parameters_of(point, tol);
                (hit.distance <= tol.confusion).then_some([u, v, hit.u, hit.v])
            })
            .collect()
    }
    let mut seeds = on_other(pair.first, pair.second, tol);
    seeds.extend(on_other(pair.second, pair.first, tol).into_iter().map(swap));
    seeds
}

/// The points where an elementary surface has no tangent plane: a cone's
/// apex, and a torus's points on its axis when its minor radius is at
/// least its major radius (a spindle torus, or a horn torus's centre).
fn singular_points<S: ParametricSurface>(surface: &S) -> Vec<Point> {
    match surface.as_elementary() {
        Some(ElementarySurface::Cone(cone)) => vec![cone.apex()],
        Some(ElementarySurface::Torus(torus)) if torus.minor_radius() >= torus.major_radius() => {
            let frame = torus.frame();
            let reach = (torus.minor_radius().powi(2) - torus.major_radius().powi(2)).sqrt();
            let along = frame.z_direction() * reach;
            vec![frame.origin() + along, frame.origin() - along]
        }
        _ => Vec::new(),
    }
}

/// Samples of the distance to the other surface around a ring of
/// [`ring_seeds`].
const RING_SAMPLES: usize = 48;

/// Seeds where the other surface of `pair` meets the rings around `x` on
/// the first surface, when the first surface's partials there give it no
/// tangent plane (see [`unit_normal`]), one of them vanishing: the
/// parameter of the vanishing partial runs over its range, the other is
/// moved by a first step's length either way (see
/// [`SurfacePair::first_step`]), and
/// the ring is the point it then sweeps, a first step from `x`. At each
/// local minimum of the distance to the other surface over
/// [`RING_SAMPLES`] samples, refined by Brent's method, a distance within
/// confusion is a branch crossing the ring, converged onto both surfaces.
/// Nothing where the partials span a plane, both vanish, or a ring would
/// leave the parameter bounds (the half of a sphere beyond its pole).
fn ring_seeds<S, T>(pair: SurfacePair<S, T>, x: [f64; 4], tol: Tolerance) -> Vec<[f64; 4]>
where
    S: ParametricSurface,
    T: ParametricSurface,
{
    let (surface, other) = (pair.first, pair.second);
    let (_, [su, sv]) = surface.first_derivatives(x[0], x[1]);
    if unit_normal(surface, su, sv, tol).is_some() {
        return Vec::new();
    }
    let [u_width, v_width] = reference_widths(surface, tol);
    let vanishing = (
        tol.is_negligible_derivative(su.magnitude(), u_width),
        tol.is_negligible_derivative(sv.magnitude(), v_width),
    );
    // The parameter running around the ring, and the speed along the other.
    let (around, speed) = match vanishing {
        (true, false) => (0, sv.magnitude()),
        (false, true) => (1, su.magnitude()),
        _ => return Vec::new(),
    };
    let across = 1 - around;
    let (period, bounds) = if around == 0 {
        (surface.u_period(), surface.u_bounds())
    } else {
        (surface.v_period(), surface.v_bounds())
    };
    let (low, high, count) = match period {
        Some(period) => (x[around], x[around] + period, RING_SAMPLES),
        None if bounds.0.is_finite() && bounds.1.is_finite() => {
            (bounds.0, bounds.1, RING_SAMPLES + 1)
        }
        None => return Vec::new(),
    };
    let across_bounds = if across == 0 {
        surface.u_bounds()
    } else {
        surface.v_bounds()
    };
    let parameters = |around_value: f64, across_value: f64| {
        if around == 0 {
            (around_value, across_value)
        } else {
            (across_value, around_value)
        }
    };
    let spacing = (high - low) / RING_SAMPLES as f64;
    let step = pair.first_step(None, tol) / speed;
    let mut seeds = Vec::new();
    for side in [1.0, -1.0] {
        let across_value = x[across] + side * step;
        if !(across_bounds.0..=across_bounds.1).contains(&across_value) {
            continue;
        }
        let projection = |r: f64| {
            let (u, v) = parameters(r, across_value);
            other.project_point(surface.point_at(u, v), tol)
        };
        let at = |i: usize| low + spacing * i as f64;
        let distances: Vec<f64> = (0..count).map(|i| projection(at(i)).distance).collect();
        for i in 0..count {
            let neighbour = |offset: isize| {
                let j = i as isize + offset;
                match period {
                    Some(_) => Some(distances[j.rem_euclid(count as isize) as usize]),
                    None => usize::try_from(j)
                        .ok()
                        .and_then(|j| distances.get(j).copied()),
                }
            };
            if [neighbour(-1), neighbour(1)]
                .into_iter()
                .flatten()
                .any(|d| d < distances[i])
            {
                continue;
            }
            let (from, to) = (at(i) - spacing, at(i) + spacing);
            let (from, to) = match period {
                Some(_) => (from, to),
                None => (from.max(low), to.min(high)),
            };
            let nearest = brent_minimum(|r| projection(r).distance, from, to, 1e-12 * spacing);
            let hit = projection(nearest);
            if hit.distance > tol.confusion {
                continue;
            }
            let (u, v) = parameters(nearest, across_value);
            if let Some(y) = pair.meet([u, v, hit.u, hit.v], None, tol) {
                seeds.push(y);
            }
        }
    }
    seeds
}

/// Iso-curves seeding from one side.
const ISO_CURVE_COUNT: usize = 24;

/// Iso-curves each way of an elementary side seeding against a swept
/// surface, each a search by pieces rather than a closed form. They cross
/// the curves running along the swept surface's own [`ISO_CURVE_COUNT`]
/// iso-curves, which cross all the others. On 45,000 random pairs, 12 lost
/// no curve that 24 found, and 8 did.
const SEARCHED_ISO_CURVE_COUNT: usize = 12;

/// Which parameter an iso-curve holds fixed.
#[derive(Clone, Copy)]
enum IsoDirection {
    /// `u` fixed, the curve running along `v`.
    U,
    /// `v` fixed, the curve running along `u`.
    V,
}

/// A surface the routed curve-surface intersection takes: the one an
/// iso-curve of the other side meets.
#[derive(Clone, Copy)]
enum SeedTarget<'a> {
    Elementary(ElementarySurface),
    BSpline(&'a BSplineSurface),
    Extrusion(&'a ExtrusionSurface),
    Revolution(&'a RevolutionSurface),
}

impl<'a> SeedTarget<'a> {
    /// `surface` as a target, or `None` when it is neither elementary, a
    /// B-spline nor a swept surface of a bounded profile.
    fn of<S: ParametricSurface>(surface: &'a S) -> Option<SeedTarget<'a>> {
        surface
            .as_elementary()
            .map(SeedTarget::Elementary)
            .or_else(|| surface.as_bspline().map(SeedTarget::BSpline))
            .or_else(|| {
                let extrusion = surface.as_extrusion()?;
                is_bounded(extrusion.profile()).then_some(SeedTarget::Extrusion(extrusion))
            })
            .or_else(|| {
                let revolution = surface.as_revolution()?;
                is_bounded(revolution.profile()).then_some(SeedTarget::Revolution(revolution))
            })
    }

    /// The iso-curve at `value`, when it is elementary.
    fn iso_curve(self, direction: IsoDirection, value: f64) -> Option<ElementaryCurve> {
        let curve = match (self, direction) {
            (SeedTarget::Elementary(own), IsoDirection::U) => Surface::from(own).u_iso(value),
            (SeedTarget::Elementary(own), IsoDirection::V) => Surface::from(own).v_iso(value),
            (SeedTarget::Extrusion(own), IsoDirection::U) => own.u_iso(value).map(Curve::from),
            (SeedTarget::Revolution(own), IsoDirection::V) => own.v_iso(value).map(Curve::from),
            _ => return None,
        };
        curve.ok()?.as_elementary()
    }

    fn intersect<C>(self, curve: &C, tol: Tolerance) -> CurveSurfaceIntersection
    where
        C: CurveOperand<Basis = ElementaryCurve>,
    {
        match self {
            SeedTarget::Elementary(surface) => route_curve_surface(curve, &surface, tol),
            SeedTarget::BSpline(surface) => route_curve_surface(curve, surface, tol),
            SeedTarget::Extrusion(surface) => route_curve_surface(curve, surface, tol),
            SeedTarget::Revolution(surface) => route_curve_surface(curve, surface, tol),
        }
    }

    /// Whether circles seed against this surface: against every surface
    /// but a torus. A circle meets a torus in closed form too, through a
    /// quartic, but the seeds it gives a march found no curve the other
    /// seeds missed, at 4% more instructions on a sphere and a torus
    /// (ADR 0047). A B-spline is met by the search whatever the
    /// iso-curve, so circles seed against it as lines do.
    fn takes_circle_seeds(self) -> bool {
        match self {
            SeedTarget::Elementary(surface) => !matches!(surface, ElementarySurface::Torus(_)),
            _ => true,
        }
    }

    fn parameters_of(self, point: Point, tol: Tolerance) -> (f64, f64) {
        match self {
            SeedTarget::Elementary(surface) => surface.parameters_of(point, tol),
            SeedTarget::BSpline(surface) => surface.parameters_of(point, tol),
            SeedTarget::Extrusion(surface) => surface.parameters_of(point, tol),
            SeedTarget::Revolution(surface) => surface.parameters_of(point, tol),
        }
    }

    /// Whether this is an extrusion or a surface of revolution.
    fn is_swept(self) -> bool {
        matches!(self, SeedTarget::Extrusion(_) | SeedTarget::Revolution(_))
    }

    /// Whether this is a plane, cylinder or cone.
    fn is_unbounded_elementary(self) -> bool {
        matches!(self, SeedTarget::Elementary(_)) && self.bounding_box().is_none()
    }

    fn bounding_box(self) -> Option<BoundingBox> {
        match self {
            SeedTarget::Elementary(surface) => surface.bounding_box(),
            SeedTarget::BSpline(surface) => surface.bounding_box(),
            SeedTarget::Extrusion(_) => None,
            SeedTarget::Revolution(surface) => surface.bounding_box(),
        }
    }
}

/// Parameters `[own_u, own_v, other_u, other_v]` of the points where the
/// seeding iso-curves of `own` meet `other`: every hit, and a point of
/// every stretch of an iso-curve lying on `other`. `None` when `own` has
/// no seeding iso-curves against `other` (see [`seeding_iso_values`]).
fn family_seeds(
    own: SeedTarget,
    other: SeedTarget,
    within: Option<&BoundingBox>,
    tol: Tolerance,
) -> Option<Vec<[f64; 4]>> {
    let values = seeding_iso_values(own, other, within, tol);
    if values.is_empty() {
        return None;
    }
    let mut seeds = Vec::new();
    for (direction, value) in values {
        let Some(curve) = own.iso_curve(direction, value) else {
            continue;
        };
        // A seed outside the caller's box is not traced, so a line is
        // searched on a swept surface only inside the box.
        let part = match within {
            Some(bounds) if other.is_swept() => inside(curve, &grown(&aabb(bounds), tol)),
            _ => None,
        };
        let result = match part {
            Some((low, high)) => match TrimmedCurve::new(curve, low, high) {
                Ok(part) => other.intersect(&part, tol),
                Err(_) => continue,
            },
            None => other.intersect(&curve, tol),
        };
        let hits = result
            .hits()
            .iter()
            .map(|hit| (hit.curve_parameter, hit.point, hit.surface_parameters));
        let overlaps = result.overlaps().iter().map(|overlap| {
            let parameter = point_of_range(overlap.curve_range);
            let point = curve.point_at(parameter);
            (parameter, point, other.parameters_of(point, tol))
        });
        for (parameter, point, (other_u, other_v)) in hits.chain(overlaps) {
            let (u, v) = own_parameters(own, direction, value, parameter, point, tol);
            seeds.push([u, v, other_u, other_v]);
        }
    }
    Some(seeds)
}

/// The iso-curves `own` seeds from, as `(direction, fixed value)` (see
/// [`marching_intersection`](super::marching_intersection)). Circles are
/// left out against a torus (see [`SeedTarget::takes_circle_seeds`]): a
/// sphere or torus then has none. Where `other` is
/// unbounded, the iso-curves span the caller's box `within` as they span
/// a bounded other surface's own box.
fn seeding_iso_values(
    own: SeedTarget,
    other: SeedTarget,
    within: Option<&BoundingBox>,
    tol: Tolerance,
) -> Vec<(IsoDirection, f64)> {
    let own = match own {
        SeedTarget::Elementary(own) => own,
        SeedTarget::BSpline(_) => return Vec::new(),
        SeedTarget::Extrusion(surface) => {
            return across_profile(surface.profile(), IsoDirection::U);
        }
        SeedTarget::Revolution(surface) => {
            return across_profile(surface.profile(), IsoDirection::V);
        }
    };
    let spanning = other.bounding_box().or(within.copied());
    let count = if other.is_swept() {
        SEARCHED_ISO_CURVE_COUNT
    } else {
        ISO_CURVE_COUNT
    };
    let periodic = |period: f64| (0..count).map(move |i| period * i as f64 / count as f64);
    let tau = std::f64::consts::TAU;
    let takes_circles = other.takes_circle_seeds();
    // The range of `own`'s parameters at the corners of the other surface's
    // box, grown by 10 %: `ISO_CURVE_COUNT` values across it, ends included
    // (one value when the range is flat).
    let across_box = |bounds: BoundingBox| {
        let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for corner in box_corners(bounds) {
            let (u, v) = own.parameters_of(corner, tol);
            (low[0], high[0]) = (low[0].min(u), high[0].max(u));
            (low[1], high[1]) = (low[1].min(v), high[1].max(v));
        }
        move |k: usize| -> Vec<f64> {
            if high[k] - low[k] <= tol.confusion {
                return vec![0.5 * (low[k] + high[k])];
            }
            let margin = 0.05 * (high[k] - low[k]);
            let (lo, hi) = (low[k] - margin, high[k] + margin);
            (0..count)
                .map(|i| lo + (hi - lo) * i as f64 / (count - 1) as f64)
                .collect()
        }
    };
    match own {
        ElementarySurface::Plane(_) => match spanning {
            Some(bounds) => {
                let across = across_box(bounds);
                let lines = across(0).into_iter().map(|u| (IsoDirection::U, u));
                lines
                    .chain(across(1).into_iter().map(|v| (IsoDirection::V, v)))
                    .collect()
            }
            // An unbounded other surface: two crossing lines meet any plane
            // that is not parallel; a cylinder or cone seeds from its own
            // rulings.
            None => vec![(IsoDirection::U, 0.0), (IsoDirection::V, 0.0)],
        },
        ElementarySurface::Cylinder(_) | ElementarySurface::Cone(_) => {
            let rulings = periodic(tau).map(|u| (IsoDirection::U, u));
            // Circles across the other surface's box, or the one at `v = 0`
            // against an unbounded surface (which a ruling may run
            // alongside, as for two cylinders with parallel axes).
            let circles = match (takes_circles, spanning) {
                (false, _) => Vec::new(),
                (true, Some(bounds)) => across_box(bounds)(1),
                (true, None) => vec![0.0],
            };
            rulings
                .chain(circles.into_iter().map(|v| (IsoDirection::V, v)))
                .collect()
        }
        _ if !takes_circles => Vec::new(),
        // A meridian circle is whole: the one at `u + PI` is the same.
        ElementarySurface::Sphere(_) => periodic(0.5 * tau).map(|u| (IsoDirection::U, u)).collect(),
        ElementarySurface::Torus(_) => periodic(tau).map(|u| (IsoDirection::U, u)).collect(),
    }
}

/// Whether both ends of `profile` are finite.
fn is_bounded(profile: &Curve) -> bool {
    let (low, high) = profile.bounds();
    low.is_finite() && high.is_finite()
}

/// The iso-curves of a swept surface through [`ISO_CURVE_COUNT`] points of
/// its `profile`, those held at a parameter of it by `direction`: the
/// rulings of an extrusion, the circles of a surface of revolution.
fn across_profile(profile: &Curve, direction: IsoDirection) -> Vec<(IsoDirection, f64)> {
    let (low, high) = profile.bounds();
    let gaps = match profile.period() {
        Some(_) => ISO_CURVE_COUNT,
        None => ISO_CURVE_COUNT - 1,
    };
    (0..ISO_CURVE_COUNT)
        .map(|i| (direction, low + (high - low) * i as f64 / gaps as f64))
        .collect()
}

/// Parameters on `own` of the point at `parameter` on its iso-curve at
/// `value`: the iso-curve runs along the free direction with the surface's
/// own parametrization, so they are `(value, parameter)` for an iso-`u`
/// curve and `(parameter, value)` for an iso-`v` one. Where that leaves a
/// bounded parameter's range (the half of a sphere's meridian circle that
/// lies on the meridian at `value + PI`), the closed form recovers them.
fn own_parameters(
    own: SeedTarget,
    direction: IsoDirection,
    value: f64,
    parameter: f64,
    point: Point,
    tol: Tolerance,
) -> (f64, f64) {
    let (u, v) = match direction {
        IsoDirection::U => (value, parameter),
        IsoDirection::V => (parameter, value),
    };
    let SeedTarget::Elementary(surface) = own else {
        return (u, v);
    };
    let within = |x: f64, (lo, hi): (f64, f64), period: Option<f64>| {
        period.is_some() || (lo..=hi).contains(&x)
    };
    if within(u, surface.u_bounds(), surface.u_period())
        && within(v, surface.v_bounds(), surface.v_period())
    {
        (u, v)
    } else {
        surface.parameters_of(point, tol)
    }
}

/// A finite parameter in `range`: its middle, or its finite end.
fn point_of_range((first, last): (f64, f64)) -> f64 {
    match (first.is_finite(), last.is_finite()) {
        (true, true) => 0.5 * (first + last),
        (true, false) => first,
        (false, true) => last,
        (false, false) => 0.0,
    }
}

/// The seeds of both parameter grids (see [`grid_seeds`]): the first
/// surface's, then the second's.
pub(super) fn both_grid_seeds<A, B>(pair: SurfacePair<A, B>, tol: Tolerance) -> Vec<[f64; 4]>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let mut seeds = grid_seeds(pair, tol);
    seeds.extend(grid_seeds(pair.swapped(), tol).into_iter().map(swap));
    seeds
}

/// Parameters of intersection points converged from the samples of a
/// grid on the first surface of `pair` where the distance to the second
/// is a local minimum. Unbounded directions sample a window sized from
/// the second surface (see [`seed_window`]).
fn grid_seeds<S, T>(pair: SurfacePair<S, T>, tol: Tolerance) -> Vec<[f64; 4]>
where
    S: ParametricSurface,
    T: ParametricSurface,
{
    const N: usize = 24;
    let (s, other) = (pair.first, pair.second);
    let spanning = pair.seeding_box(other, tol);
    let (u0, u1) = seed_window(s, spanning, 0, tol);
    let (v0, v1) = seed_window(s, spanning, 1, tol);
    let mut samples: Vec<([f64; 4], f64)> = Vec::with_capacity((N + 1) * (N + 1));
    for j in 0..=N {
        for i in 0..=N {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / N as f64,
                v0 + (v1 - v0) * j as f64 / N as f64,
            );
            let q = other.project_point(s.point_at(u, v), tol);
            samples.push(([u, v, q.u, q.v], q.distance));
        }
    }
    let distance = |i: usize, j: usize| samples[j * (N + 1) + i].1;
    let mut seeds = Vec::new();
    for j in 0..=N {
        for i in 0..=N {
            let d = distance(i, j);
            let neighbours = [
                (i > 0).then(|| distance(i - 1, j)),
                (i < N).then(|| distance(i + 1, j)),
                (j > 0).then(|| distance(i, j - 1)),
                (j < N).then(|| distance(i, j + 1)),
            ];
            if neighbours.into_iter().flatten().all(|e| d <= e)
                && let Some(x) = pair.meet(samples[j * (N + 1) + i].0, None, tol)
            {
                seeds.push(x);
            }
        }
    }
    seeds
}

/// The window of parameter `direction` of `s` (0 for `u`, 1 for `v`) that
/// the grid of its seeds samples. A finite bound is the window's own end.
/// An unbounded end is read from `spanning`, the box the seeds span (see
/// [`SurfacePair::seeding_box`]): the parameters of the box's corners
/// projected onto `s`, spanned with a margin of a twentieth of their
/// width, as the iso-curve seeds span the box.
pub(super) fn seed_window<S: ParametricSurface>(
    s: &S,
    spanning: BoundingBox,
    direction: usize,
    tol: Tolerance,
) -> (f64, f64) {
    let (lo, hi) = if direction == 0 {
        s.u_bounds()
    } else {
        s.v_bounds()
    };
    if lo.is_finite() && hi.is_finite() {
        return (lo, hi);
    }
    let parameter = |corner: Point| {
        let projection = s.project_point(corner, tol);
        if direction == 0 {
            projection.u
        } else {
            projection.v
        }
    };
    let values = box_corners(spanning).map(parameter);
    let low = values.iter().copied().fold(f64::INFINITY, f64::min);
    let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let margin = 0.05 * (high - low);
    let (spanned_low, spanned_high) = (low - margin, high + margin);
    (
        if lo.is_finite() { lo } else { spanned_low },
        if hi.is_finite() { hi } else { spanned_high },
    )
}

/// The eight corners of `bounds`.
fn box_corners(bounds: BoundingBox) -> [Point; 8] {
    let (min, max) = (bounds.min_corner(), bounds.max_corner());
    std::array::from_fn(|k| {
        Point::new(
            if k & 1 == 0 { min.x } else { max.x },
            if k & 2 == 0 { min.y } else { max.y },
            if k & 4 == 0 { min.z } else { max.z },
        )
    })
}
