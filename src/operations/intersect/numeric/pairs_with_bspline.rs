//! The hull-pruned searches on pairs holding a B-spline: two B-splines as
//! they are, and an elementary or swept shape against a B-spline once
//! converted to its exact rational B-spline (see [`curve_surface`] and
//! [`curve_curve_candidates`]).
//!
//! A hit lies on the B-spline, so within the box of its control points.
//! An unbounded shape (a line, parabola, hyperbola, plane, cylinder, cone
//! or extrusion) is converted over the parameters of its points inside
//! that box grown by a margin, which hold every hit; a trimmed line,
//! parabola or hyperbola over the part of its range among them. A surface
//! is converted by [`SurfacePatches`]. Inside its pieces, the B-spline of a
//! circle, ellipse or hyperbola does not follow the curve's own parameter,
//! so what the search finds is carried back to it.

use crate::math::parameter_range::{ParameterRange, nearest_turn};
use crate::operations::search_domain::curve_domain;
use std::borrow::Cow;
use std::f64::consts::TAU;

use crate::geometry::curves::{BSplineCurve, ElementaryCurve, ParametricCurve, TrimmedCurve};
use crate::geometry::surfaces::ParametricSurface;
use crate::math::numeric::boxtree::Aabb;
use crate::math::parameter_domain::ParameterDomain;
use crate::operations::extrema::CurveCurveExtremum;
use crate::operations::intersect::numeric::bezier_pieces::curve_box;
use crate::operations::intersect::numeric::curve_curve_hull::bspline_curve_curve;
use crate::operations::intersect::numeric::curve_surface::range_reaching;
use crate::operations::intersect::numeric::curve_surface_hull::{
    CurveSurfaceHits, bspline_curve_surface,
};
use crate::operations::intersect::numeric::surface_patches::{SurfacePatches, grown, reach};
use crate::operations::intersect::results::sort_by_parameter;
use crate::operations::intersect::{Completeness, CurveCurveRegion};
use crate::{Point, Tolerance, Vector};

/// The range of `t` over which `origin + t direction` lies inside `b`,
/// with `lo > hi` when it misses `b`.
fn clip(b: &Aabb, origin: Point, direction: impl Into<Vector>) -> (f64, f64) {
    let direction = direction.into();
    let (o, d) = (
        [origin.x, origin.y, origin.z],
        [direction.x, direction.y, direction.z],
    );
    let missed = (f64::INFINITY, f64::NEG_INFINITY);
    (0..3).fold((f64::NEG_INFINITY, f64::INFINITY), |(lo, hi), c| {
        if d[c] == 0.0 {
            return if (b[c]..=b[c + 3]).contains(&o[c]) {
                (lo, hi)
            } else {
                missed
            };
        }
        let (t0, t1) = ((b[c] - o[c]) / d[c], (b[c + 3] - o[c]) / d[c]);
        (lo.max(t0.min(t1)), hi.min(t0.max(t1)))
    })
}

/// A curve as a B-spline over a parameter range: a B-spline, or trimmed
/// B-spline, as it is, or an elementary curve converted.
pub(crate) struct HullCurve<'a> {
    pub(crate) bspline: Cow<'a, BSplineCurve>,
    pub(crate) range: ParameterDomain,
    /// The elementary curve converted, if any.
    source: Option<ElementaryCurve>,
}

impl HullCurve<'_> {
    /// The curve's own parameter at the B-spline's `t`; an angle is taken
    /// at its representative nearest `t`, not wrapped into the range.
    fn carried(&self, t: f64) -> f64 {
        let point = || self.bspline.point_at(t);
        match self.source {
            None | Some(ElementaryCurve::Line(_) | ElementaryCurve::Parabola(_)) => t,
            Some(ElementaryCurve::Circle(c)) => nearest_turn(c.angle_of(point()), t, TAU),
            Some(ElementaryCurve::Ellipse(e)) => nearest_turn(e.angle_of(point()), t, TAU),
            Some(ElementaryCurve::Hyperbola(h)) => h.angle_of(point()),
        }
    }

    /// The curve's own parameter at the B-spline's `t`, within the range.
    pub(crate) fn parameter(&self, t: f64) -> f64 {
        match self.source {
            None => t,
            Some(_) => self.range.settle(self.carried(t)),
        }
    }

    fn carried_range(&self, (lo, hi): (f64, f64)) -> (f64, f64) {
        (self.carried(lo), self.carried(hi))
    }

    /// `hits` of a search on the B-spline carried to `curve`, the curve it
    /// was made of: the curve parameters and points of the hits, in order
    /// along it, and the curve ranges of the regions.
    fn carry_hits<C: ParametricCurve>(&self, curve: &C, hits: &mut CurveSurfaceHits) {
        for hit in &mut hits.hits {
            let parameter = self.parameter(hit.curve_parameter);
            hit.curve_parameter = parameter;
            hit.point = curve.point_at(parameter);
        }
        sort_by_parameter(&mut hits.hits, |hit| hit.curve_parameter);
        if let Completeness::Incomplete { regions, .. } = &mut hits.completeness {
            for region in regions {
                region.curve_range = self.carried_range(region.curve_range);
            }
        }
    }
}

/// A curve ready for the searches, or a restricted elementary curve
/// whose range holds no point of the box it was restricted to.
pub(crate) enum Hull<'a> {
    Curve(Box<HullCurve<'a>>),
    Apart,
}

/// A range of parameters of the line, parabola or hyperbola `curve`
/// holding those of its points inside the box `b`; `None` for a circle or
/// ellipse. A range whose start is above its end means the curve misses
/// the box.
pub(crate) fn inside(curve: ElementaryCurve, b: &Aabb) -> Option<(f64, f64)> {
    match curve {
        ElementaryCurve::Line(l) => Some(clip(b, l.origin(), l.direction())),
        ElementaryCurve::Parabola(p) => {
            let frame = p.frame();
            let (x0, x1) = reach(b, frame.origin(), frame.x_direction());
            let (y0, y1) = reach(b, frame.origin(), frame.y_direction());
            if x1 < 0.0 {
                return Some((f64::INFINITY, f64::NEG_INFINITY));
            }
            // p(t) = origin + t²/(4 focal) x + t y.
            let scale = 4.0 * p.focal_distance();
            let (near, far) = ((x0.max(0.0) * scale).sqrt(), (x1 * scale).sqrt());
            Some(between_absolute((y0, y1), (near, far)))
        }
        ElementaryCurve::Hyperbola(h) => {
            let frame = h.frame();
            let (x0, x1) = reach(b, frame.origin(), frame.x_direction());
            let (y0, y1) = reach(b, frame.origin(), frame.y_direction());
            let (major, minor) = (h.major_radius(), h.minor_radius());
            if x1 < major {
                return Some((f64::INFINITY, f64::NEG_INFINITY));
            }
            // p(t) = origin + major cosh(t) x + minor sinh(t) y.
            let near = (x0.max(major) / major).acosh();
            let far = (x1 / major).acosh();
            let (y0, y1) = ((y0 / minor).asinh(), (y1 / minor).asinh());
            Some(between_absolute((y0, y1), (near, far)))
        }
        ElementaryCurve::Circle(_) | ElementaryCurve::Ellipse(_) => None,
    }
}

/// The smallest range of `t` with `t` in `range` and `|t|` in `absolute`,
/// or an empty range when the two do not meet.
fn between_absolute(range: (f64, f64), absolute: (f64, f64)) -> (f64, f64) {
    let (lo, hi) = range;
    let (near, far) = absolute;
    let mut result: Option<(f64, f64)> = None;
    for (a, b) in [(lo.max(near), hi.min(far)), (lo.max(-far), hi.min(-near))] {
        if a <= b {
            result = Some(match result {
                Some((r0, r1)) => (r0.min(a), r1.max(b)),
                None => (a, b),
            });
        }
    }
    result.unwrap_or((f64::INFINITY, f64::NEG_INFINITY))
}

/// `curve` as a [`HullCurve`]: a B-spline over its range, or an
/// elementary curve over its range, a line, parabola or hyperbola
/// restricted to the parameters of its points inside `cover` (see
/// [`inside`]). `None` for any other curve, an unbounded one without
/// `cover`, or a range whose B-spline does not fit in `f64`.
fn hull_curve<'a, C: ParametricCurve>(curve: &'a C, cover: Option<&Aabb>) -> Option<Hull<'a>> {
    if let Some(bspline) = curve.as_bspline() {
        return Some(Hull::Curve(Box::new(HullCurve {
            bspline: Cow::Borrowed(bspline),
            range: curve_domain(curve),
            source: None,
        })));
    }
    let source = curve.as_elementary()?;
    let everywhere = (f64::NEG_INFINITY, f64::INFINITY);
    hull_over(
        curve,
        cover.and_then(|b| inside(source, b)).unwrap_or(everywhere),
    )
}

/// The elementary `curve` as a [`Hull`] over the part of its range within
/// `reached`. `None` when that part is unbounded, or its B-spline does not
/// fit in `f64`.
fn hull_over<'a, C: ParametricCurve>(curve: &C, reached: (f64, f64)) -> Option<Hull<'a>> {
    let source = curve.as_elementary()?;
    let (mut lo, mut hi) = curve.bounds();
    (lo, hi) = (lo.max(reached.0), hi.min(reached.1));
    if lo >= hi {
        return Some(Hull::Apart);
    }
    let range = ParameterRange::new((lo, hi), curve.period()).search_domain();
    let bspline = if range.is_periodic() {
        source.to_bspline().ok()?
    } else {
        TrimmedCurve::new(source, lo, hi).ok()?.to_bspline().ok()?
    };
    Some(Hull::Curve(Box::new(HullCurve {
        bspline: Cow::Owned(bspline),
        range,
        source: Some(source),
    })))
}

/// The hits of the hull-pruned search (see [`bspline_curve_surface`]) of
/// `curve` with `surface` when the curve is a B-spline (or a trimmed one)
/// and the surface converts to patches (see [`SurfacePatches::new`]), or
/// the surface is a B-spline and the curve a B-spline or an elementary
/// curve, or the curve is elementary and the surface swept (see
/// [`elementary_curve_swept_surface`]), with their parameters on the
/// shapes themselves; `None` for any other pair, or when a shape's B-spline does not fit in `f64`.
pub(crate) fn curve_surface<C, S>(
    curve: &C,
    surface: &S,
    tol: Tolerance,
) -> Option<CurveSurfaceHits>
where
    C: ParametricCurve,
    S: ParametricSurface,
{
    let domain = curve_domain(curve);
    match (curve.as_bspline(), surface.as_bspline()) {
        (Some(bspline), _) => {
            let cover = || Some(grown(&curve_box(bspline), tol));
            let patches = SurfacePatches::new(surface, cover)?;
            let mut hits = patches
                .patches()
                .map(|patch| bspline_curve_surface(bspline, domain, patch, tol))
                .reduce(|a, b| a.join(b, tol))?;
            patches.carry_hits(&mut hits);
            Some(hits)
        }
        (None, Some(patches)) => {
            let cover = grown(patches.patch_boxes().bounds(), tol);
            let Hull::Curve(hull) = hull_curve(curve, Some(&cover))? else {
                return Some(CurveSurfaceHits::complete(Vec::new()));
            };
            let mut hits = bspline_curve_surface(&hull.bspline, hull.range, patches, tol);
            hull.carry_hits(curve, &mut hits);
            Some(hits)
        }
        (None, None) => elementary_curve_swept_surface(curve, surface, tol),
    }
}

/// Where along its range a curve is tested for lying on a surface: uneven
/// fractions, which the crossings of a symmetric pair do not fall on.
const LYING_SAMPLES: [f64; 5] = [0.43, 0.07, 0.91, 0.26, 0.68];

/// [`curve_surface`] of an elementary curve with a swept surface, both
/// converted: the curve over the part of it that can reach the surface,
/// and the surface over the box of that part. `None` when that part is
/// unbounded (a line along an extrusion's direction inside its prism, or
/// an unbounded profile), and when the curve lies on the surface, as an
/// edge does on its face: halving would never separate them, and costs
/// ten times the samples that find the overlap.
fn elementary_curve_swept_surface<C, S>(
    curve: &C,
    surface: &S,
    tol: Tolerance,
) -> Option<CurveSurfaceHits>
where
    C: ParametricCurve,
    S: ParametricSurface,
{
    if surface.as_extrusion().is_none() && surface.as_revolution().is_none() {
        return None;
    }
    let hull = if is_bounded(curve.bounds()) {
        hull_curve(curve, None)?
    } else {
        let range = range_reaching(curve, surface, tol)?;
        if range.0 <= range.1 && !is_bounded(range) {
            return None;
        }
        hull_over(curve, range)?
    };
    let Hull::Curve(hull) = hull else {
        return Some(CurveSurfaceHits::complete(Vec::new()));
    };
    let (start, end) = (hull.range.start(), hull.range.end());
    let lies_on = LYING_SAMPLES.iter().all(|fraction| {
        let point = curve.point_at(start + (end - start) * fraction);
        surface.project_point(point, tol).distance <= tol.confusion
    });
    if lies_on {
        return None;
    }
    let cover = || Some(grown(&curve_box(&hull.bspline), tol));
    let patches = SurfacePatches::new(surface, cover)?;
    let mut hits = patches
        .patches()
        .map(|patch| bspline_curve_surface(&hull.bspline, hull.range, patch, tol))
        .reduce(|a, b| a.join(b, tol))?;
    patches.carry_hits(&mut hits);
    hull.carry_hits(curve, &mut hits);
    Some(hits)
}

/// Whether both ends of `range` are finite.
fn is_bounded(range: (f64, f64)) -> bool {
    range.0.is_finite() && range.1.is_finite()
}

/// `curve`, paired with the B-spline `other`, as a [`Hull`] restricted
/// to its points inside the box of `other`'s control points, grown, which
/// hold its hits with `other`.
fn restricted<'a, C: ParametricCurve>(
    curve: &'a C,
    other: &BSplineCurve,
    tol: Tolerance,
) -> Option<Hull<'a>> {
    hull_curve(curve, Some(&grown(&curve_box(other), tol)))
}

/// `a` and `b` as [`Hull`]s when one is a B-spline (or a trimmed one) and
/// the other a B-spline or an elementary curve, the elementary one
/// [`restricted`] if `restrict`.
pub(crate) fn hull_pair<'a, A, B>(
    a: &'a A,
    b: &'a B,
    restrict: bool,
    tol: Tolerance,
) -> Option<(Hull<'a>, Hull<'a>)>
where
    A: ParametricCurve,
    B: ParametricCurve,
{
    match (a.as_bspline(), b.as_bspline()) {
        (Some(_), Some(_)) => Some((hull_curve(a, None)?, hull_curve(b, None)?)),
        (Some(sa), None) if restrict => Some((hull_curve(a, None)?, restricted(b, sa, tol)?)),
        (None, Some(sb)) if restrict => Some((restricted(a, sb, tol)?, hull_curve(b, None)?)),
        (Some(_), None) | (None, Some(_)) => Some((hull_curve(a, None)?, hull_curve(b, None)?)),
        (None, None) => None,
    }
}

/// `completeness` with the ranges of its regions carried from the
/// B-splines to the curves `ha` and `hb` were made of.
pub(crate) fn carried(
    completeness: Completeness<CurveCurveRegion>,
    ha: &HullCurve,
    hb: &HullCurve,
) -> Completeness<CurveCurveRegion> {
    match completeness {
        Completeness::Incomplete { reason, regions } => Completeness::Incomplete {
            reason,
            regions: regions
                .into_iter()
                .map(|r| CurveCurveRegion {
                    first_range: ha.carried_range(r.first_range),
                    second_range: hb.carried_range(r.second_range),
                    ..r
                })
                .collect(),
        },
        other => other,
    }
}

/// The candidate hits of `a` and `b` found by the hull-pruned search (see
/// [`bspline_curve_curve`]) when one is a B-spline (or a trimmed one) and
/// the other a B-spline or an elementary curve, as extrema on the curves
/// themselves, closest first, with their completeness; `None` for any
/// other pair, or when the elementary curve's B-spline does not fit in
/// `f64`.
pub(crate) fn curve_curve_candidates<A, B>(
    a: &A,
    b: &B,
    tol: Tolerance,
) -> Option<(Vec<CurveCurveExtremum>, Completeness<CurveCurveRegion>)>
where
    A: ParametricCurve,
    B: ParametricCurve,
{
    let (Hull::Curve(ha), Hull::Curve(hb)) = hull_pair(a, b, true, tol)? else {
        return Some((Vec::new(), Completeness::Complete));
    };
    let (found, completeness) =
        bspline_curve_curve(&ha.bspline, ha.range, &hb.bspline, hb.range, tol);
    let mut found: Vec<CurveCurveExtremum> = found
        .into_iter()
        .map(|e| {
            let (s, t) = (
                ha.parameter(e.first_parameter),
                hb.parameter(e.second_parameter),
            );
            CurveCurveExtremum::new(s, a.point_at(s), t, b.point_at(t))
        })
        .collect();
    found.sort_by(|p, q| p.distance.total_cmp(&q.distance));
    Some((found, carried(completeness, &ha, &hb)))
}

#[cfg(test)]
mod tests;
