//! The bridge from each exact pair's typed result to its family result.
//!
//! Each typed result of [`IntersectExact`](crate::IntersectExact) reads
//! itself straight into its family result through an `into_family`
//! method, applying the curves' parameter ranges on the way (ADR 0018).
//! The closed-form pair table (`closed_form`) calls it for every pair it
//! solves through a typed solver. The method receives the operands: a
//! lone hit of a line on a circle or conic needs them to decide its
//! multiplicity, and a coincidence of two curves needs them to map its
//! overlaps.

use super::closed_form::Ranges;
use super::line_pair::{lie_along, segments_within_tolerance};
use super::near_coincident::{ConicCarrier, near_coincident};
use super::settled_hit::{lies_on_both, point_confusion, settled_hit, shallow_past_range};
use super::{CurveBasis, CurveTier, coincident_overlaps, kept_parameter};
use crate::InlineList;
use crate::base::tier::TierPoint;
use crate::base::tier::operations::PointOperations;
use crate::geometry::curves::{
    Circle, Circle2D, Curve, Hyperbola, Line, Line2D, ParametricCurve, PointExtrema,
};
use crate::geometry::surfaces::ParametricSurface;
use crate::math::parameter_range::in_range;
use crate::operations::intersect::exact::near_section::{BandCurve, BandSurface, read_stretches};
use crate::operations::intersect::results::{
    CurveCurveHitList, CurveCurveOverlapList, CurveSurfaceOverlapList,
};
use crate::operations::intersect::{
    CircleCircle2DIntersection, CircleCircleIntersection, Conic, Conic2DIntersection,
    ConicConicIntersection, ConicSurfaceHit, ConicSurfaceIntersection, CurveCurveIntersection,
    CurveCurveIntersection2D, CurveSurfaceHit, CurveSurfaceIntersection, CurveSurfaceOverlap,
    GenericCurveCurveHit, GenericCurveCurveIntersection, IntersectionCurve,
    LineCircle2DIntersection, LineCircleIntersection, LineConicHit, LineConicIntersection,
    LineLine2DIntersection, LineLineIntersection, LinePlaneIntersection, LineQuadricIntersection,
    LineTorusIntersection, SurfaceSurfaceIntersection, intersect_conic_conic,
};
use crate::operations::intersect::{
    CommonSphereConics, ConeConeIntersection, ConeCylinderIntersection, CrossingCircles,
    CylinderCylinderIntersection, PlaneConeIntersection, PlaneCylinderIntersection,
    PlanePlaneIntersection, PlaneSphereIntersection, SphereConeIntersection,
    SphereCylinderIntersection, SphereSphereIntersection, TorusConeIntersection,
    TorusCylinderIntersection, TorusPlaneIntersection, TorusSphereIntersection,
    TorusTorusIntersection,
};
use crate::{GenericLine, OcticCurve, Point, Point2D, QuarticCurve, Tolerance};

// Surface–surface.

/// The surfaces meet in `curves`, each marked `true` where the surfaces
/// graze along it instead of crossing.
#[inline]
fn surface_curves<C: Into<Curve> + ParametricCurve, const K: usize>(
    curves: [(C, bool); K],
) -> Option<SurfaceSurfaceIntersection> {
    let curves = curves
        .into_iter()
        .map(|(curve, tangent)| IntersectionCurve::in_space(curve, tangent))
        .collect();
    Some(SurfaceSurfaceIntersection::exact(curves, Vec::new(), false))
}

/// The surfaces meet at a single contact point.
#[inline]
fn contact_point(point: Point) -> Option<SurfaceSurfaceIntersection> {
    Some(SurfaceSurfaceIntersection::exact(
        Vec::new(),
        vec![point],
        false,
    ))
}

/// The fitted loops of a quartic and the point where its surfaces touch,
/// if any; `None` when a fit fails.
fn quartic(curve: QuarticCurve, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
    Some(SurfaceSurfaceIntersection::exact(
        curve.fitted(tol)?,
        curve.contact_point().into_iter().collect(),
        false,
    ))
}

/// The loops of a curve of degree eight fitted through exact points, the
/// tube circle two tori share and touch along, and the points where the
/// surfaces touch.
fn octic(curve: &OcticCurve, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
    let mut curves = curve.fitted(tol)?;
    curves.extend(
        curve
            .shared_circle()
            .map(|circle| IntersectionCurve::in_space(circle, true)),
    );
    Some(SurfaceSurfaceIntersection::exact(
        curves,
        curve.contact_points().to_vec(),
        false,
    ))
}

/// The curves of the two plane sections, with the points where the
/// surfaces touch: where the conics cross, and an apex a section reduces
/// to.
#[inline]
fn common_sphere_conics<S: PlaneSection>(
    conics: &CommonSphereConics<S>,
) -> Option<SurfaceSurfaceIntersection> {
    let mut curves = Vec::new();
    let mut points = conics.touching_points().to_vec();
    for section in conics.sections() {
        section.pieces(&mut curves, &mut points);
    }
    Some(SurfaceSurfaceIntersection::exact(curves, points, false))
}

/// A plane's section of a surface, as the curves and points it holds.
trait PlaneSection {
    fn pieces(&self, curves: &mut Vec<IntersectionCurve>, points: &mut Vec<Point>);
}

impl PlaneSection for PlaneCylinderIntersection {
    fn pieces(&self, curves: &mut Vec<IntersectionCurve>, _points: &mut Vec<Point>) {
        match *self {
            PlaneCylinderIntersection::Circle(c) => {
                curves.push(IntersectionCurve::in_space(c, false))
            }
            PlaneCylinderIntersection::Ellipse(e) => {
                curves.push(IntersectionCurve::in_space(e, false))
            }
            PlaneCylinderIntersection::TwoLines(l1, l2) => {
                curves.push(IntersectionCurve::in_space(l1, false));
                curves.push(IntersectionCurve::in_space(l2, false));
            }
            PlaneCylinderIntersection::TangentLine(l) => {
                curves.push(IntersectionCurve::in_space(l, true))
            }
            PlaneCylinderIntersection::Empty => {}
        }
    }
}

impl PlaneSection for PlaneConeIntersection {
    fn pieces(&self, curves: &mut Vec<IntersectionCurve>, points: &mut Vec<Point>) {
        match *self {
            PlaneConeIntersection::Circle(c) => curves.push(IntersectionCurve::in_space(c, false)),
            PlaneConeIntersection::Ellipse(e) => curves.push(IntersectionCurve::in_space(e, false)),
            PlaneConeIntersection::Parabola(p) => {
                curves.push(IntersectionCurve::in_space(p, false))
            }
            // Where the plane, which only holds a conic, touches one of the
            // surfaces says nothing of the two surfaces touching.
            PlaneConeIntersection::Hyperbola(h1, h2)
            | PlaneConeIntersection::HyperbolaTouchingBetween(h1, h2) => {
                curves.push(IntersectionCurve::in_space(h1, false));
                curves.push(IntersectionCurve::in_space(h2, false));
            }
            PlaneConeIntersection::TwoLines(l1, l2) => {
                curves.push(IntersectionCurve::in_space(l1, false));
                curves.push(IntersectionCurve::in_space(l2, false));
            }
            PlaneConeIntersection::TangentLine(l) => {
                curves.push(IntersectionCurve::in_space(l, true))
            }
            PlaneConeIntersection::ApexPoint(p) => points.push(p),
        }
    }
}

/// The two branches of a hyperbola, and the segment between their
/// vertices, along which the surfaces touch.
#[cold]
fn hyperbola_touching_between(
    first: Hyperbola,
    second: Hyperbola,
) -> Option<SurfaceSurfaceIntersection> {
    let [start, end] = [first, second].map(|branch| ParametricCurve::point_at(&branch, 0.0));
    let mut curves = vec![
        IntersectionCurve::in_space(first, false),
        IntersectionCurve::in_space(second, false),
    ];
    if let Ok(line) = Line::from_two_points(start, end) {
        curves.push(IntersectionCurve {
            parameter_range: (0.0, start.distance(end)),
            ..IntersectionCurve::in_space(line, true)
        });
    }
    Some(SurfaceSurfaceIntersection::exact(curves, Vec::new(), false))
}

/// The circles through the two points where a plane or a sphere touches a
/// torus, with those points.
fn crossing_circles(crossing: &CrossingCircles) -> Option<SurfaceSurfaceIntersection> {
    let curves = crossing
        .circles()
        .map(|circle| IntersectionCurve::in_space(circle, false));
    Some(SurfaceSurfaceIntersection::exact(
        curves.into(),
        crossing.touching_points().to_vec(),
        false,
    ))
}

/// The surfaces do not meet.
#[inline]
fn surfaces_miss() -> Option<SurfaceSurfaceIntersection> {
    Some(SurfaceSurfaceIntersection::exact(
        Vec::new(),
        Vec::new(),
        false,
    ))
}

/// The surfaces coincide.
#[inline]
fn surfaces_coincide() -> Option<SurfaceSurfaceIntersection> {
    Some(SurfaceSurfaceIntersection::exact(
        Vec::new(),
        Vec::new(),
        true,
    ))
}

impl PlanePlaneIntersection {
    #[inline]
    pub(super) fn into_family(self, _tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            PlanePlaneIntersection::Line(l) => surface_curves([(l, false)]),
            PlanePlaneIntersection::Parallel => surfaces_miss(),
            PlanePlaneIntersection::Coincident => surfaces_coincide(),
        }
    }
}

impl PlaneSphereIntersection {
    #[inline]
    pub(super) fn into_family(self, _tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            PlaneSphereIntersection::Circle(c) => surface_curves([(c, false)]),
            PlaneSphereIntersection::TangentPoint(p) => contact_point(p),
            PlaneSphereIntersection::Empty => surfaces_miss(),
        }
    }
}

impl SphereSphereIntersection {
    #[inline]
    pub(super) fn into_family(self, _tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            SphereSphereIntersection::Circle(c) => surface_curves([(c, false)]),
            SphereSphereIntersection::TangentPoint(p) => contact_point(p),
            SphereSphereIntersection::Empty => surfaces_miss(),
            SphereSphereIntersection::Coincident => surfaces_coincide(),
        }
    }
}

impl PlaneCylinderIntersection {
    #[inline]
    pub(super) fn into_family(self, _tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            PlaneCylinderIntersection::Circle(c) => surface_curves([(c, false)]),
            PlaneCylinderIntersection::Ellipse(e) => surface_curves([(e, false)]),
            PlaneCylinderIntersection::TwoLines(l1, l2) => {
                surface_curves([(l1, false), (l2, false)])
            }
            PlaneCylinderIntersection::TangentLine(l) => surface_curves([(l, true)]),
            PlaneCylinderIntersection::Empty => surfaces_miss(),
        }
    }
}

impl PlaneConeIntersection {
    #[inline]
    pub(super) fn into_family(self, _tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            PlaneConeIntersection::Circle(c) => surface_curves([(c, false)]),
            PlaneConeIntersection::Ellipse(e) => surface_curves([(e, false)]),
            PlaneConeIntersection::Parabola(p) => surface_curves([(p, false)]),
            PlaneConeIntersection::Hyperbola(h1, h2) => surface_curves([(h1, false), (h2, false)]),
            PlaneConeIntersection::HyperbolaTouchingBetween(h1, h2) => {
                hyperbola_touching_between(h1, h2)
            }
            PlaneConeIntersection::TwoLines(l1, l2) => surface_curves([(l1, false), (l2, false)]),
            PlaneConeIntersection::TangentLine(l) => surface_curves([(l, true)]),
            PlaneConeIntersection::ApexPoint(p) => contact_point(p),
        }
    }
}

impl SphereCylinderIntersection {
    /// The family result; the quartic is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit
    /// that fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            // A single ring is the equator of a tube as wide as the sphere.
            SphereCylinderIntersection::Circle(c) => surface_curves([(c, true)]),
            SphereCylinderIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            SphereCylinderIntersection::Quartic(curve) => quartic(curve, tol),
            SphereCylinderIntersection::TangentPoint(p) => contact_point(p),
            SphereCylinderIntersection::Empty => surfaces_miss(),
        }
    }
}

impl SphereConeIntersection {
    /// The family result; the quartic is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit
    /// that fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            SphereConeIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            SphereConeIntersection::CircleAndApex(c, apex) => {
                Some(SurfaceSurfaceIntersection::exact(
                    vec![IntersectionCurve::in_space(c, false)],
                    vec![apex],
                    false,
                ))
            }
            SphereConeIntersection::TangentCircle(c) => surface_curves([(c, true)]),
            SphereConeIntersection::Quartic(curve) => quartic(curve, tol),
            SphereConeIntersection::TangentPoint(p) => contact_point(p),
            SphereConeIntersection::TwoTangentPoints(p, q) => Some(
                SurfaceSurfaceIntersection::exact(Vec::new(), vec![p, q], false),
            ),
            SphereConeIntersection::Empty => surfaces_miss(),
        }
    }
}

impl CylinderCylinderIntersection {
    /// The family result; the quartic is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit
    /// that fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            CylinderCylinderIntersection::TwoLines(l1, l2) => {
                surface_curves([(l1, false), (l2, false)])
            }
            CylinderCylinderIntersection::TangentLine(l) => surface_curves([(l, true)]),
            CylinderCylinderIntersection::TwoEllipses(e1, e2) => {
                // The cylinders touch where the ellipses cross, at the ends
                // of their shared minor axis.
                let minor_axis = e1.frame().y_direction() * e1.minor_radius();
                let touching = vec![e1.center() + minor_axis, e1.center() - minor_axis];
                let curves = [e1, e2]
                    .into_iter()
                    .map(|ellipse| IntersectionCurve::in_space(ellipse, false))
                    .collect();
                Some(SurfaceSurfaceIntersection::exact(curves, touching, false))
            }
            CylinderCylinderIntersection::Quartic(curve) => quartic(curve, tol),
            CylinderCylinderIntersection::TangentPoint(p) => contact_point(p),
            CylinderCylinderIntersection::Empty => surfaces_miss(),
            CylinderCylinderIntersection::Coincident => surfaces_coincide(),
            CylinderCylinderIntersection::NotAnalytic => None,
        }
    }
}

impl ConeCylinderIntersection {
    /// The family result; the quartic is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit
    /// that fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            ConeCylinderIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            ConeCylinderIntersection::TwoConics(conics) => common_sphere_conics(&conics),
            ConeCylinderIntersection::ApexPoint(p) | ConeCylinderIntersection::TangentPoint(p) => {
                contact_point(p)
            }
            ConeCylinderIntersection::TwoTangentPoints(p, q) => Some(
                SurfaceSurfaceIntersection::exact(Vec::new(), vec![p, q], false),
            ),
            ConeCylinderIntersection::Quartic(curve) => quartic(curve, tol),
            ConeCylinderIntersection::LineAndCubic(line, cubic) => cubic.with_line(line),
            ConeCylinderIntersection::Empty => surfaces_miss(),
            ConeCylinderIntersection::NotAnalytic => None,
        }
    }
}

impl TorusPlaneIntersection {
    /// The family result; the spiric section is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit that
    /// fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            TorusPlaneIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            TorusPlaneIntersection::CrossingCircles(circles) => crossing_circles(&circles),
            TorusPlaneIntersection::TangentCircle(c) => surface_curves([(c, true)]),
            TorusPlaneIntersection::Circle(c) => surface_curves([(c, false)]),
            TorusPlaneIntersection::Quartic(curve) => quartic(curve, tol),
            TorusPlaneIntersection::TangentPoint(p) => contact_point(p),
            TorusPlaneIntersection::Empty => surfaces_miss(),
            TorusPlaneIntersection::NotAnalytic => None,
        }
    }
}

impl TorusSphereIntersection {
    /// The family result; the quartic is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit that
    /// fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            TorusSphereIntersection::Circle(c) => surface_curves([(c, false)]),
            TorusSphereIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            TorusSphereIntersection::CrossingCircles(circles) => crossing_circles(&circles),
            TorusSphereIntersection::TangentCircle(c) => surface_curves([(c, true)]),
            TorusSphereIntersection::Quartic(curve) => quartic(curve, tol),
            TorusSphereIntersection::TangentPoint(p) => contact_point(p),
            TorusSphereIntersection::Empty => surfaces_miss(),
            TorusSphereIntersection::NotAnalytic => None,
        }
    }
}

impl TorusCylinderIntersection {
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            TorusCylinderIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            TorusCylinderIntersection::TangentCircle(c) => surface_curves([(c, true)]),
            TorusCylinderIntersection::Octic(curve) => octic(&curve, tol),
            TorusCylinderIntersection::TangentPoint(p) => contact_point(p),
            TorusCylinderIntersection::Empty => surfaces_miss(),
            TorusCylinderIntersection::NotAnalytic => None,
        }
    }
}

impl TorusConeIntersection {
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            TorusConeIntersection::Rings(rings) => {
                let curves = rings
                    .into_iter()
                    .map(|ring| IntersectionCurve::in_space(ring.circle, ring.tangent))
                    .collect();
                Some(SurfaceSurfaceIntersection::exact(curves, Vec::new(), false))
            }
            TorusConeIntersection::Octic(curve) => octic(&curve, tol),
            TorusConeIntersection::TangentPoint(p) => contact_point(p),
            TorusConeIntersection::Empty => surfaces_miss(),
            TorusConeIntersection::NotAnalytic => None,
        }
    }
}

impl TorusTorusIntersection {
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            TorusTorusIntersection::Circle(c) => surface_curves([(c, false)]),
            TorusTorusIntersection::TwoCircles(c1, c2) => {
                surface_curves([(c1, false), (c2, false)])
            }
            TorusTorusIntersection::TangentCircle(c) => surface_curves([(c, true)]),
            TorusTorusIntersection::Empty => surfaces_miss(),
            TorusTorusIntersection::Coincident => surfaces_coincide(),
            TorusTorusIntersection::Octic(curve) => octic(&curve, tol),
            TorusTorusIntersection::TangentPoint(point) => contact_point(point),
            TorusTorusIntersection::NotAnalytic => None,
        }
    }
}

impl ConeConeIntersection {
    /// The family result; the quartic is fitted within `tol` (see
    /// [`QuarticCurve::fitted`](crate::QuarticCurve)), and a fit
    /// that fails hands the pair to the numeric search.
    #[inline]
    pub(super) fn into_family(self, tol: Tolerance) -> Option<SurfaceSurfaceIntersection> {
        match self {
            ConeConeIntersection::Circle(c) => surface_curves([(c, false)]),
            ConeConeIntersection::TwoCircles(c1, c2) => surface_curves([(c1, false), (c2, false)]),
            ConeConeIntersection::ParallelSection(section) => {
                let (mut curves, mut points) = (Vec::new(), Vec::new());
                section.pieces(&mut curves, &mut points);
                Some(SurfaceSurfaceIntersection::exact(curves, points, false))
            }
            ConeConeIntersection::Generators(shared) => {
                let curves = shared
                    .generators()
                    .map(|generator| IntersectionCurve::in_space(generator.line, generator.tangent))
                    .collect();
                Some(SurfaceSurfaceIntersection::exact(
                    curves,
                    vec![shared.apex()],
                    false,
                ))
            }
            ConeConeIntersection::TwoConics(conics) => common_sphere_conics(&conics),
            ConeConeIntersection::Quartic(curve) => quartic(curve, tol),
            ConeConeIntersection::LineAndCubic(line, cubic) => cubic.with_line(line),
            ConeConeIntersection::Empty => surfaces_miss(),
            ConeConeIntersection::ApexPoint(p) | ConeConeIntersection::TangentPoint(p) => {
                contact_point(p)
            }
            ConeConeIntersection::TwoTangentPoints(p, q) => Some(
                SurfaceSurfaceIntersection::exact(Vec::new(), vec![p, q], false),
            ),
            ConeConeIntersection::Coincident => surfaces_coincide(),
            ConeConeIntersection::NotAnalytic => None,
        }
    }
}

// Curve–surface.

/// A hit at `parameter` and `point` with the given multiplicity.
#[inline]
fn hit(parameter: f64, point: Point, multiplicity: u32) -> ConicSurfaceHit {
    ConicSurfaceHit {
        parameter,
        point,
        multiplicity,
    }
}

/// The curve meets the surface at `hits`: those outside the curve's
/// `range` dropped, the kept ones carrying their representative in it and
/// their parameters on the surface, recovered from the point. A curve
/// without a range keeps them all.
#[inline]
fn curve_surface_hits(
    hits: impl IntoIterator<Item = ConicSurfaceHit>,
    curve: &impl ParametricCurve,
    surface: &(impl ParametricSurface + BandSurface),
    range: Option<(f64, f64)>,
    tol: Tolerance,
    read_range: impl FnOnce((f64, f64)) -> CurveSurfaceIntersection,
) -> CurveSurfaceIntersection {
    let kept = |hit| curve_surface_hit(hit, curve, surface, range, tol);
    let Some(range) = range else {
        // Its own return: the result is built in place, not copied out.
        return CurveSurfaceIntersection::exact(
            hits.into_iter().filter_map(kept),
            CurveSurfaceOverlapList::new(),
        );
    };
    let mut dropped = false;
    let found = CurveSurfaceIntersection::exact(
        hits.into_iter().filter_map(|hit| {
            let kept = kept(hit);
            dropped |= kept.is_none();
            kept
        }),
        CurveSurfaceOverlapList::new(),
    );
    if dropped && touches_at_an_end(&found, curve, surface, range, tol) {
        return read_range(range);
    }
    found
}

/// Whether an end of `range` lies within confusion of the surface with no
/// hit of `found` there: at a small angle the curve stays by the surface
/// well past the confusion along it, so an edge that ends on a face, its
/// vertex rounded, crosses the face beyond its end. The curve touches the
/// surface at that end, and its stretches over the range say where
/// (ADR 0061). Out of line: only a curve that lost a hit to its range is
/// read here.
#[inline(never)]
fn touches_at_an_end(
    found: &CurveSurfaceIntersection,
    curve: &impl ParametricCurve,
    surface: &impl BandSurface,
    range: (f64, f64),
    tol: Tolerance,
) -> bool {
    [range.0, range.1].into_iter().any(|end| {
        surface.signed_distance(curve.point_at(end)).abs() <= tol.confusion
            && found.hits().iter().all(|hit| hit.curve_parameter != end)
    })
}

/// The range when a contact among `hits`, `(parameter, multiplicity)`,
/// lies past its ends. A contact (multiplicity 2 or more) stands for
/// roots merged at a critical point of the substituted equation, not for
/// where the curve comes nearest: the curve may cross or touch the surface
/// inside the range next to it, which the range's stretches then read
/// (#525). Crossings, the common case, are not looked at.
#[inline]
fn contact_past_range(
    hits: impl IntoIterator<Item = (f64, u32)>,
    curve: &impl ParametricCurve,
    range: Option<(f64, f64)>,
    tol: Tolerance,
) -> Option<(f64, f64)> {
    let range = range?;
    hits.into_iter()
        .any(|(parameter, multiplicity)| {
            multiplicity >= 2
                && in_range(
                    parameter,
                    range,
                    curve.period(),
                    |t| curve.derivative(t, 1).magnitude(),
                    tol,
                )
                .is_none()
        })
        .then_some(range)
}

/// One hit of [`curve_surface_hits`]: `None` outside the curve's range.
/// Always inlined: the router's hot path reads it once per hit.
#[inline(always)]
fn curve_surface_hit(
    hit: ConicSurfaceHit,
    curve: &impl ParametricCurve,
    surface: &impl ParametricSurface,
    range: Option<(f64, f64)>,
    tol: Tolerance,
) -> Option<CurveSurfaceHit> {
    let curve_parameter = match range {
        Some(range) => in_range(
            hit.parameter,
            range,
            curve.period(),
            |parameter| curve.derivative(parameter, 1).magnitude(),
            tol,
        )?,
        None => hit.parameter,
    };
    Some(CurveSurfaceHit {
        curve_parameter,
        surface_parameters: surface.parameters_of(hit.point, tol),
        point: hit.point,
        multiplicity: hit.multiplicity,
    })
}

/// The whole curve lies on the surface: a trimmed curve over its `range`,
/// the basis over its bounds (infinite for a line).
#[inline]
fn curve_on_surface(
    curve: &impl ParametricCurve,
    range: Option<(f64, f64)>,
) -> CurveSurfaceIntersection {
    let curve_range = range.unwrap_or(curve.bounds());
    CurveSurfaceIntersection::exact([], vec![CurveSurfaceOverlap { curve_range }])
}

/// The curve's contacts read from its stretches within the tolerance
/// over `range` ([`read_stretches`]): every hit lies in the range, so no
/// contact is past it.
#[cold]
#[inline(never)]
pub(super) fn stretches_family<C: BandCurve, S: BandSurface + ParametricSurface>(
    curve: &C,
    surface: &S,
    range: (f64, f64),
    tol: Tolerance,
) -> CurveSurfaceIntersection {
    read_stretches(curve, surface, Some(range), tol).into_family(
        curve,
        surface,
        Some(range),
        tol,
        |_| curve_misses_surface(),
    )
}

/// The curve misses the surface.
#[inline]
fn curve_misses_surface() -> CurveSurfaceIntersection {
    CurveSurfaceIntersection::exact([], CurveSurfaceOverlapList::new())
}

impl LinePlaneIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        line: &impl ParametricCurve,
        surface: &(impl ParametricSurface + BandSurface),
        range: Option<(f64, f64)>,
        tol: Tolerance,
        read_range: impl FnOnce((f64, f64)) -> CurveSurfaceIntersection,
    ) -> CurveSurfaceIntersection {
        match self {
            LinePlaneIntersection::Point(t, p) => {
                curve_surface_hits([hit(t, p, 1)], line, surface, range, tol, read_range)
            }
            LinePlaneIntersection::Parallel => curve_misses_surface(),
            LinePlaneIntersection::Coincident => curve_on_surface(line, range),
        }
    }
}

impl LineQuadricIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        line: &impl ParametricCurve,
        surface: &(impl ParametricSurface + BandSurface),
        range: Option<(f64, f64)>,
        tol: Tolerance,
        read_range: impl FnOnce((f64, f64)) -> CurveSurfaceIntersection,
    ) -> CurveSurfaceIntersection {
        match self {
            LineQuadricIntersection::TwoPoints((t1, p1), (t2, p2)) => curve_surface_hits(
                [hit(t1, p1, 1), hit(t2, p2, 1)],
                line,
                surface,
                range,
                tol,
                read_range,
            ),
            LineQuadricIntersection::OnePoint(t, p) => {
                curve_surface_hits([hit(t, p, 1)], line, surface, range, tol, read_range)
            }
            LineQuadricIntersection::Tangent(t, p) => {
                match contact_past_range([(t, 2)], line, range, tol) {
                    Some(range) => read_range(range),
                    None => {
                        curve_surface_hits([hit(t, p, 2)], line, surface, range, tol, read_range)
                    }
                }
            }
            LineQuadricIntersection::Empty => curve_misses_surface(),
            LineQuadricIntersection::Coincident => curve_on_surface(line, range),
        }
    }
}

impl LineTorusIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        line: &impl ParametricCurve,
        surface: &(impl ParametricSurface + BandSurface),
        range: Option<(f64, f64)>,
        tol: Tolerance,
        read_range: impl FnOnce((f64, f64)) -> CurveSurfaceIntersection,
    ) -> CurveSurfaceIntersection {
        match self {
            LineTorusIntersection::Hits(hits) => {
                let contacts = hits.iter().map(|h| (h.line_parameter, h.multiplicity));
                match contact_past_range(contacts, line, range, tol) {
                    Some(range) => read_range(range),
                    None => curve_surface_hits(
                        hits.into_iter()
                            .map(|h| hit(h.line_parameter, h.point, h.multiplicity)),
                        line,
                        surface,
                        range,
                        tol,
                        read_range,
                    ),
                }
            }
            LineTorusIntersection::Empty => curve_misses_surface(),
        }
    }
}

impl ConicSurfaceIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        conic: &impl ParametricCurve,
        surface: &(impl ParametricSurface + BandSurface),
        range: Option<(f64, f64)>,
        tol: Tolerance,
        read_range: impl FnOnce((f64, f64)) -> CurveSurfaceIntersection,
    ) -> CurveSurfaceIntersection {
        match self {
            ConicSurfaceIntersection::Hits(hits) => {
                let contacts = hits.iter().map(|h| (h.parameter, h.multiplicity));
                match contact_past_range(contacts, conic, range, tol) {
                    Some(range) => read_range(range),
                    None => curve_surface_hits(hits, conic, surface, range, tol, read_range),
                }
            }
            ConicSurfaceIntersection::Coincident => curve_on_surface(conic, range),
            ConicSurfaceIntersection::Empty => curve_misses_surface(),
        }
    }
}

// Curve–curve, in either tier.

/// A hit as a solver finds it: its parameter on each curve, `None` where
/// the solver found the point without it.
#[derive(Clone, Copy)]
struct SolvedHit<P> {
    first: Option<f64>,
    point: P,
    second: Option<f64>,
    multiplicity: u32,
    /// Whether the solver read a contact here, a tangency or roots it
    /// merged, whatever the multiplicity: a contact past a range end may
    /// still come within confusion inside it (ADR 0058).
    contact: bool,
}

impl<P: TierPoint> SolvedHit<P> {
    /// The same hit, read as a contact.
    #[inline]
    fn as_contact(self) -> Self {
        SolvedHit {
            contact: true,
            ..self
        }
    }
}

impl<P: TierPoint> From<GenericCurveCurveHit<P>> for SolvedHit<P> {
    #[inline]
    fn from(hit: GenericCurveCurveHit<P>) -> Self {
        pair(
            Some(hit.first_parameter),
            hit.point,
            Some(hit.second_parameter),
            hit.multiplicity,
        )
    }
}

/// A hit at `first` on the first curve and `second` on the second, each
/// `None` when the solver did not compute it.
#[inline]
fn pair<P>(first: Option<f64>, point: P, second: Option<f64>, multiplicity: u32) -> SolvedHit<P> {
    SolvedHit {
        first,
        point,
        second,
        multiplicity,
        contact: multiplicity >= 2,
    }
}

/// The curves meet at `hits`: those outside either range dropped, the
/// kept ones carrying their representative in each range (see
/// [`kept_parameter`]), and a parameter the solver did not compute
/// recovered from the point. Neither curve restricted, every hit is kept,
/// with no range test.
// Always inlined: out of line, the result it builds is copied on return.
#[inline(always)]
fn curve_curve_hits<P: CurveTier, A: CurveBasis<P>, B: CurveBasis<P>, H: Into<SolvedHit<P>>>(
    hits: impl IntoIterator<Item = H>,
    first: &A,
    second: &B,
    (first_range, second_range): Ranges,
    tol: Tolerance,
) -> GenericCurveCurveIntersection<P> {
    if first_range.is_none() && second_range.is_none() {
        let mut list = InlineList::new();
        for hit in hits {
            let hit: SolvedHit<P> = hit.into();
            list.push(GenericCurveCurveHit {
                first_parameter: hit
                    .first
                    .unwrap_or_else(|| first.parameter_of_point(hit.point, tol)),
                point: hit.point,
                second_parameter: hit
                    .second
                    .unwrap_or_else(|| second.parameter_of_point(hit.point, tol)),
                multiplicity: hit.multiplicity,
            });
        }
        return GenericCurveCurveIntersection::exact(
            CurveCurveHitList::Inline(list),
            CurveCurveOverlapList::new(),
        );
    }
    // Bit `k` set: the `k`-th kept hit was moved off the solver's point,
    // to where the curves come nearest.
    let moved = std::cell::Cell::new(0u32);
    let count = std::cell::Cell::new(0u32);
    let kept = hits.into_iter().filter_map(|hit| {
        let hit: SolvedHit<P> = hit.into();
        let found = hit
            .first
            .unwrap_or_else(|| first.parameter_of_point(hit.point, tol));
        let first_parameter = kept_parameter(
            Some(found),
            first_range,
            first.cycle_length(),
            || found,
            |parameter| first.speed(parameter),
            tol,
        );
        let found_second = hit
            .second
            .unwrap_or_else(|| second.parameter_of_point(hit.point, tol));
        let second_parameter = kept_parameter(
            Some(found_second),
            second_range,
            second.cycle_length(),
            || found_second,
            |parameter| second.speed(parameter),
            tol,
        );
        // A contact moved onto a range end stands where the curves part
        // from the range: they may come nearer inside it.
        let moved_to_end = |kept: Option<f64>, found: f64, range: Option<(f64, f64)>| {
            matches!((kept, range), (Some(kept), Some((low, high)))
                if kept != found && (kept == low || kept == high))
        };
        let contact_at_end = hit.contact
            && (moved_to_end(first_parameter, found, first_range)
                || moved_to_end(second_parameter, found_second, second_range));
        let read = match (first_parameter, second_parameter) {
            // A crossing at the parameters the solver gave lies on both
            // curves. A contact, whose roots may have merged off the
            // curves, a point given without its parameters, or a
            // parameter moved to a range end is checked; a contact moved
            // to a range end is read where the curves come nearest.
            (Some(s), Some(t))
                if (!hit.contact && hit.first == Some(s) && hit.second == Some(t))
                    || (!contact_at_end
                        && lies_on_both(hit.point, first.point_at(s), second.point_at(t), tol)) =>
            {
                count.set(count.get() + 1);
                return Some(GenericCurveCurveHit {
                    first_parameter: s,
                    point: hit.point,
                    second_parameter: t,
                    multiplicity: hit.multiplicity,
                });
            }
            // A crossing beyond a range is not the curves' to report,
            // unless so shallow that the curves stay within confusion of
            // each other back inside the range.
            (None, _) | (_, None)
                if !hit.contact
                    && !shallow_past_range(
                        (
                            first,
                            found,
                            first_parameter.is_none().then_some(first_range).flatten(),
                        ),
                        (
                            second,
                            found_second,
                            second_parameter.is_none().then_some(second_range).flatten(),
                        ),
                        tol,
                    ) =>
            {
                None
            }
            // A contact past a range end, or a point off a curve: read
            // where the curves come nearest inside the ranges.
            _ => settled_hit(
                found,
                hit.multiplicity,
                (first, first_range.unwrap_or(first.range())),
                (second, second_range.unwrap_or(second.range())),
                tol,
            ),
        };
        if read.is_some() {
            moved.set(moved.get() | 1 << count.get());
            count.set(count.get() + 1);
        }
        read
    });
    let kept: CurveCurveHitList<P> = kept.collect();
    let kept = if moved.get() == 0 {
        kept
    } else {
        without_moved_duplicates(kept, moved.get(), tol)
    };
    GenericCurveCurveIntersection::exact(kept, CurveCurveOverlapList::new())
}

/// `hits` less each moved hit (bit `k` of `moved` for the `k`-th) whose
/// point lies within confusion of a hit kept before it: two contacts past
/// the same range end both settle at that end, and a contact moved to
/// where the curves come nearest may land on a crossing the solver found.
#[cold]
#[inline(never)]
fn without_moved_duplicates<P: CurveTier>(
    hits: CurveCurveHitList<P>,
    moved: u32,
    tol: Tolerance,
) -> CurveCurveHitList<P> {
    let mut kept: CurveCurveHitList<P> = CurveCurveHitList::new();
    // The solver's own hits first, so a moved one gives way to them.
    for pass_moved in [false, true] {
        for (k, hit) in hits.iter().enumerate() {
            if (moved >> k & 1 == 1) != pass_moved {
                continue;
            }
            let confusion = point_confusion(hit.point, tol);
            if !pass_moved
                || kept
                    .iter()
                    .all(|other| PointOperations::distance(other.point, hit.point) > confusion)
            {
                kept.push(*hit);
            }
        }
    }
    kept
}

/// The curves coincide: their overlaps within both ranges, and the points
/// where the ranges only touch. Rare, so it is worked out on the tier's
/// elementary enum and the overlap mapping exists once per tier.
#[cold]
#[inline(never)]
pub(super) fn curves_coincide<P: CurveTier, A: CurveBasis<P>, B: CurveBasis<P>>(
    first: &A,
    second: &B,
    (first_range, second_range): Ranges,
    tol: Tolerance,
) -> GenericCurveCurveIntersection<P> {
    let (first, second) = (first.coincident(), second.coincident());
    let first_range = first_range.unwrap_or(first.range());
    let second_range = second_range.unwrap_or(second.range());
    let shared = coincident_overlaps((&first, first_range), (&second, second_range), tol);
    let hits =
        shared.touches.iter().map(
            |&(first_parameter, second_parameter)| GenericCurveCurveHit {
                first_parameter,
                second_parameter,
                point: first.point_at(first_parameter),
                multiplicity: 1,
            },
        );
    GenericCurveCurveIntersection::exact(hits.collect(), shared.overlaps)
}

/// The curves do not meet.
#[inline]
fn curves_miss<P: CurveTier>() -> GenericCurveCurveIntersection<P> {
    GenericCurveCurveIntersection::exact(CurveCurveHitList::new(), CurveCurveOverlapList::new())
}

/// The multiplicity of a lone line hit: the line-circle and line-conic
/// results report one hit as tangent even where the line pierces the
/// curve's plane or crosses a single branch, so tangency is decided by the
/// directions, parallel across the conic's extent. A near-tangent pair of
/// roots merges at the closest approach, where the directions are
/// parallel.
fn lone_hit_multiplicity(line: &Line, conic: &impl Conic, parameter: f64, tol: Tolerance) -> u32 {
    let a = line.direction();
    let b = conic.derivative(parameter, 1);
    let angular = tol.angular_for_extent(conic.shape().extent());
    if b.is_parallel(a, angular) { 2 } else { 1 }
}

/// Two lines whose carriers cross at `crossing`: the crossing, kept where
/// it lies in both ranges. Segments that lie along each other (see
/// [`lie_along`]), or whose crossing falls outside a range, meet where
/// they stay within confusion of each other instead (ADR 0058).
#[inline(always)]
fn line_pair_hits<P: CurveTier>(
    crossing: SolvedHit<P>,
    first: &GenericLine<P>,
    second: &GenericLine<P>,
    ranges: Ranges,
    tol: Tolerance,
) -> GenericCurveCurveIntersection<P>
where
    GenericLine<P>: CurveBasis<P>,
{
    if ranges == (None, None) {
        return curve_curve_hits([crossing], first, second, ranges, tol);
    }
    // Lines have unit speed, and their solver gives both parameters.
    let inside = |parameter: Option<f64>, range: Option<(f64, f64)>| match (parameter, range) {
        (Some(parameter), Some(range)) => in_range(parameter, range, None, |_| 1.0, tol).is_some(),
        _ => true,
    };
    if !lie_along(first, second, ranges, tol)
        && inside(crossing.first, ranges.0)
        && inside(crossing.second, ranges.1)
    {
        return curve_curve_hits([crossing], first, second, ranges, tol);
    }
    segments_within_tolerance(first, second, ranges, tol)
}

impl LineLineIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        first: &Line,
        second: &Line,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection {
        match self {
            LineLineIntersection::Point(s, p, t) => {
                line_pair_hits(pair(Some(s), p, Some(t), 1), first, second, ranges, tol)
            }
            LineLineIntersection::Skew { .. } if ranges != (None, None) => {
                segments_within_tolerance(first, second, ranges, tol)
            }
            LineLineIntersection::Parallel(_) | LineLineIntersection::Skew { .. } => curves_miss(),
            LineLineIntersection::Coincident => curves_coincide(first, second, ranges, tol),
        }
    }
}

impl LineCircleIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        line: &Line,
        circle: &Circle,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection {
        let slots = match self {
            LineCircleIntersection::Points((t1, p1), (t2, p2)) => [
                Some(pair(Some(t1), p1, None, 1)),
                Some(pair(Some(t2), p2, None, 1)),
            ],
            // The tangency test needs the circle's parameter, so it is kept.
            LineCircleIntersection::Tangent(t, p) => {
                let angle = circle.parameter_in_bounds(circle.parameter_of(p, tol), tol);
                let multiplicity = lone_hit_multiplicity(line, circle, angle, tol);
                [
                    Some(pair(Some(t), p, Some(angle), multiplicity).as_contact()),
                    None,
                ]
            }
            LineCircleIntersection::Empty => [None, None],
        };
        curve_curve_hits(slots.into_iter().flatten(), line, circle, ranges, tol)
    }
}

impl LineConicIntersection {
    #[inline]
    pub(super) fn into_family<C: Conic + CurveBasis<Point>>(
        self,
        line: &Line,
        conic: &C,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection {
        let from = |h: LineConicHit, m: u32| {
            pair(Some(h.line_parameter), h.point, Some(h.conic_parameter), m)
        };
        let slots = match self {
            LineConicIntersection::Points(h1, h2) => [Some(from(h1, 1)), Some(from(h2, 1))],
            LineConicIntersection::Tangent(h) => {
                let multiplicity = lone_hit_multiplicity(line, conic, h.conic_parameter, tol);
                [Some(from(h, multiplicity).as_contact()), None]
            }
            LineConicIntersection::Empty => [None, None],
        };
        curve_curve_hits(slots.into_iter().flatten(), line, conic, ranges, tol)
    }
}

impl CircleCircleIntersection {
    #[inline]
    pub(super) fn into_family(
        self,
        a: &Circle,
        b: &Circle,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection {
        if let Some(near) = near_coincident(a, b, ranges, tol) {
            return near;
        }
        // The solver finds the points only: the angles are left to the caller.
        let at = |p: Point, m: u32| pair(None, p, None, m);
        let slots = match self {
            CircleCircleIntersection::Points(p, q) => [Some(at(p, 1)), Some(at(q, 1))],
            CircleCircleIntersection::Tangent(p) => [Some(at(p, 2)), None],
            CircleCircleIntersection::Empty => [None, None],
            CircleCircleIntersection::Coincident => return curves_coincide(a, b, ranges, tol),
            // Crossing planes: every hit lies on the line the planes share.
            CircleCircleIntersection::NotAnalytic => {
                return intersect_conic_conic(a, b, tol).into_family(a, b, ranges, tol);
            }
        };
        curve_curve_hits(slots.into_iter().flatten(), a, b, ranges, tol)
    }
}

impl ConicConicIntersection {
    #[inline]
    pub(super) fn into_family<A, B>(
        self,
        first: &A,
        second: &B,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection
    where
        A: CurveBasis<Point> + ConicCarrier,
        B: CurveBasis<Point> + ConicCarrier,
    {
        if let Some(near) = near_coincident(first, second, ranges, tol) {
            return near;
        }
        match self {
            ConicConicIntersection::Hits(hits) => {
                curve_curve_hits(hits, first, second, ranges, tol)
            }
            ConicConicIntersection::Coincident => curves_coincide(first, second, ranges, tol),
            ConicConicIntersection::Empty => curves_miss(),
        }
    }
}

// 2D curve–curve.

// The 2D readers are always inlined, for the same reason as
// `curve_curve_hits`: the compiler keeps them out of line otherwise.
impl LineLine2DIntersection {
    #[inline(always)]
    pub(super) fn into_family(
        self,
        first: &Line2D,
        second: &Line2D,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection2D {
        match self {
            LineLine2DIntersection::Point(t, point, s) => {
                line_pair_hits(pair(Some(t), point, Some(s), 1), first, second, ranges, tol)
            }
            LineLine2DIntersection::Parallel => curves_miss(),
            LineLine2DIntersection::Coincident => curves_coincide(first, second, ranges, tol),
        }
    }
}

impl LineCircle2DIntersection {
    #[inline(always)]
    pub(super) fn into_family(
        self,
        line: &Line2D,
        circle: &Circle2D,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection2D {
        let at = |t, point, multiplicity| pair(Some(t), point, None, multiplicity);
        let slots = match self {
            LineCircle2DIntersection::Points((t, p), (u, q)) => {
                [Some(at(t, p, 1)), Some(at(u, q, 1))]
            }
            LineCircle2DIntersection::Tangent(t, p) => [Some(at(t, p, 2)), None],
            LineCircle2DIntersection::Empty => [None, None],
        };
        curve_curve_hits(slots.into_iter().flatten(), line, circle, ranges, tol)
    }
}

impl CircleCircle2DIntersection {
    #[inline(always)]
    pub(super) fn into_family(
        self,
        a: &Circle2D,
        b: &Circle2D,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection2D {
        if let Some(near) = near_coincident(a, b, ranges, tol) {
            return near;
        }
        let at = |point, multiplicity| pair(None, point, None, multiplicity);
        let slots = match self {
            CircleCircle2DIntersection::Points(p, q) => [Some(at(p, 1)), Some(at(q, 1))],
            CircleCircle2DIntersection::Tangent(p) => [Some(at(p, 2)), None],
            CircleCircle2DIntersection::Empty => [None, None],
            CircleCircle2DIntersection::Coincident => return curves_coincide(a, b, ranges, tol),
        };
        curve_curve_hits(slots.into_iter().flatten(), a, b, ranges, tol)
    }
}

impl Conic2DIntersection {
    #[inline(always)]
    pub(super) fn into_family<A, B>(
        self,
        first: &A,
        second: &B,
        ranges: Ranges,
        tol: Tolerance,
    ) -> CurveCurveIntersection2D
    where
        A: CurveBasis<Point2D> + ConicCarrier,
        B: CurveBasis<Point2D> + ConicCarrier,
    {
        if let Some(near) = near_coincident(first, second, ranges, tol) {
            return near;
        }
        match self {
            Conic2DIntersection::Hits(hits) => {
                // The pair was solved in space with no ranges, so a lone
                // hit is a tangent result of a line and a conic, which
                // the directions may have read as a crossing, or a rare
                // lone crossing of an open conic: a contact either way,
                // kept past a range end only where the curves come within
                // confusion inside it (ADR 0058).
                let lone = hits.len() == 1;
                let solved = hits.iter().map(|&hit| {
                    let hit = SolvedHit::from(hit);
                    if lone { hit.as_contact() } else { hit }
                });
                curve_curve_hits(solved, first, second, ranges, tol)
            }
            Conic2DIntersection::Coincident => curves_coincide(first, second, ranges, tol),
            Conic2DIntersection::Empty => curves_miss(),
        }
    }
}
