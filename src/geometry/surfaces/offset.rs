//! Offset surfaces: every point of a basis surface moved by a signed
//! distance along its unit normal, in the basis's parameters (ADR 0059).
//!
//! An elementary surface offsets to an elementary surface (see
//! [`Offset`](crate::Offset)); this type holds the offset of every other
//! surface, which no surface type of the crate represents exactly.

use crate::Continuity;
use crate::geometry::curves::Curve;
use crate::geometry::surfaces::parametric_surface::{
    limit_normal, partials_span_a_plane, reference_widths,
};
use crate::geometry::surfaces::{ParametricSurface, ReversibleSurface, Surface, SurfaceIsoError};
use crate::math::parameter_range::wrap_into_period;
use crate::operations::projection::snap_distance;
use crate::{
    Point, SurfaceProjection, Tolerance, Transform, TransformError, Transformable, Vector,
};
use std::fmt;

/// Error returned when an [`OffsetSurface`] cannot be constructed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OffsetSurfaceConstructionError {
    /// The distance is NaN or infinite.
    NonFinite,
}

impl fmt::Display for OffsetSurfaceConstructionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            OffsetSurfaceConstructionError::NonFinite => {
                f.write_str("the offset distance is NaN or infinite")
            }
        }
    }
}

impl std::error::Error for OffsetSurfaceConstructionError {}

/// The offset of a basis surface at a signed distance: the point at
/// `(u, v)` is the basis point there moved by `distance` along the basis's
/// unit normal, `S(u, v) + d N(u, v)`, `N` the direction of `Su × Sv`. A
/// positive distance goes to the side the normal points to.
///
/// The parameters, bounds and periods are the basis's. The offset is closed
/// where the basis is, unless a corner at the seam parts the borders of
/// the offset. It is what [`offset`](crate::Offset::offset) returns for a B-spline, Bézier,
/// extrusion or revolution surface, whose offset is none of the crate's
/// other surface types; an elementary surface offsets to an elementary
/// surface instead. A file may still store the offset of an elementary
/// surface, so any surface is accepted as the basis. The offset of an
/// offset surface is the basis offset by the sum of the distances: the
/// basis is never itself an offset surface.
///
/// # Folds
///
/// Where the distance reaches a radius of curvature of the basis on the
/// side it moves to (`d κ ≥ 1` for a principal curvature `κ`, signed as
/// [`curvatures`](ParametricSurface::curvatures) gives it), the offset
/// folds: it stops there and turns back, and past that line its normal is
/// reversed. Evaluation goes on through a fold, as the formula does.
/// [`project_point`](ParametricSurface::project_point) gives the closest
/// point of the offset, from the basis's closest point and, where a fold
/// can bring another part of the offset nearer, a search of the offset
/// itself; where that closest point lies past a fold, the projection is
/// undefined rather than a point of the swallowtail no face holds.
///
/// # Singular points
///
/// At a point where the basis has no tangent plane, its normal is the
/// limit along the parameter lines through it: one direction at a pole,
/// the direction of the meridian through `(u, v)` at an apex, so the
/// offset of an apex is a curve, as the parametrization continues it. The
/// derivatives there are read at the nearest parameters inside the domain
/// where the basis has a tangent plane. Evaluation, which takes no
/// tolerance, decides where the basis has one with [`Tolerance::DEFAULT`].
///
/// # Examples
///
/// ```
/// use geomcore::prelude::*;
/// use geomcore::{Circle, ExtrusionSurface, OffsetSurface, Point, Vector};
///
/// // A cylinder of radius 2 swept as the extrusion of a circle, offset by 0.5.
/// let circle = Circle::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
/// let extrusion = ExtrusionSurface::new(circle.into(), Vector::Z).unwrap();
/// let offset = OffsetSurface::new(extrusion, 0.5).unwrap();
/// let point = offset.point_at(0.0, 1.0);
/// assert!(point.distance(Point::new(2.5, 0.0, 1.0)) < 1e-12);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct OffsetSurface {
    basis: Box<Surface>,
    distance: f64,
}

/// The fractions of a parameter's reference width by which the
/// derivatives at a singular point of the basis are read inside the
/// domain, the first where the basis has a tangent plane.
const STEP_FRACTIONS: [f64; 4] = [1e-7, 1e-6, 1e-5, 1e-4];

impl OffsetSurface {
    /// The offset of `basis` at the signed `distance`. An offset surface
    /// as the basis is unwrapped, its distance added to `distance`.
    ///
    /// # Errors
    ///
    /// Returns [`OffsetSurfaceConstructionError::NonFinite`] if `distance`
    /// (or the sum of the distances) is NaN or infinite.
    ///
    /// # Examples
    ///
    /// ```
    /// use geomcore::{BSplineSurface, OffsetSurface, Point, Surface};
    ///
    /// let rows = vec![
    ///     vec![Point::new(0.0, 0.0, 0.0), Point::new(0.0, 1.0, 0.0)],
    ///     vec![Point::new(1.0, 0.0, 0.0), Point::new(1.0, 1.0, 0.0)],
    /// ];
    /// let patch = BSplineSurface::new(
    ///     1, 1, rows, vec![0.0, 1.0], vec![2, 2], vec![0.0, 1.0], vec![2, 2], false, false,
    /// )
    /// .unwrap();
    /// let offset = OffsetSurface::new(patch.clone(), 1.0).unwrap();
    /// let twice = OffsetSurface::new(offset, 0.5).unwrap();
    /// assert_eq!(twice.basis(), &Surface::from(patch));
    /// assert_eq!(twice.distance(), 1.5);
    /// ```
    pub fn new(
        basis: impl Into<Surface>,
        distance: f64,
    ) -> Result<OffsetSurface, OffsetSurfaceConstructionError> {
        Self::from_surface(basis.into(), distance)
    }

    /// The body of [`new`](Self::new), compiled once.
    fn from_surface(
        basis: Surface,
        distance: f64,
    ) -> Result<OffsetSurface, OffsetSurfaceConstructionError> {
        let (basis, distance) = match basis {
            Surface::Offset(inner) => (inner.basis, inner.distance + distance),
            basis => (Box::new(basis), distance),
        };
        if !distance.is_finite() {
            return Err(OffsetSurfaceConstructionError::NonFinite);
        }
        Ok(OffsetSurface { basis, distance })
    }

    /// Returns the basis surface, never itself an offset surface.
    pub fn basis(&self) -> &Surface {
        &self.basis
    }

    /// Returns the signed distance along the basis's normal.
    pub fn distance(&self) -> f64 {
        self.distance
    }

    /// The `u` isoparametric curve at `u`: the offset of the basis's,
    /// which is none of the crate's curve types.
    ///
    /// # Errors
    ///
    /// Returns [`SurfaceIsoError::NonFinite`] for a NaN or infinite `u`,
    /// and [`SurfaceIsoError::NotAnalytic`] otherwise.
    pub fn u_iso(&self, u: f64) -> Result<Curve, SurfaceIsoError> {
        not_analytic_iso(u)
    }

    /// The `v` isoparametric curve at `v`, as [`u_iso`](Self::u_iso).
    ///
    /// # Errors
    ///
    /// As [`OffsetSurface::u_iso`], for `v`.
    pub fn v_iso(&self, v: f64) -> Result<Curve, SurfaceIsoError> {
        not_analytic_iso(v)
    }

    /// Whether the basis's first partials `su` and `sv` span a tangent
    /// plane, decided with [`Tolerance::DEFAULT`] (ADR 0010).
    fn spans_a_plane(&self, su: Vector, sv: Vector) -> bool {
        let tol = Tolerance::DEFAULT;
        partials_span_a_plane(
            su.magnitude(),
            sv.magnitude(),
            su.cross(sv).magnitude(),
            reference_widths(&*self.basis, tol),
            tol,
        )
    }

    /// `(u, v)` when the basis has a tangent plane there, else the nearest
    /// parameters stepped diagonally toward the middle of the domain
    /// where it has one (by [`STEP_FRACTIONS`] of the reference widths),
    /// else `(u, v)`.
    fn regular_parameters(&self, u: f64, v: f64) -> (f64, f64) {
        let widths = reference_widths(&*self.basis, Tolerance::DEFAULT);
        let has_tangent_plane = |u: f64, v: f64| {
            let (_, [su, sv]) = self.basis.first_derivatives(u, v);
            self.spans_a_plane(su, sv)
        };
        if !(u.is_finite() && v.is_finite()) || has_tangent_plane(u, v) {
            return (u, v);
        }
        let inward = |x: f64, (first, last): (f64, f64)| {
            let middle = if first.is_finite() && last.is_finite() {
                0.5 * (first + last)
            } else {
                x
            };
            if x > middle { -1.0 } else { 1.0 }
        };
        let (u_sign, v_sign) = (
            inward(u, self.basis.u_bounds()),
            inward(v, self.basis.v_bounds()),
        );
        for fraction in STEP_FRACTIONS {
            let (stepped_u, stepped_v) = (
                u + u_sign * fraction * widths[0],
                v + v_sign * fraction * widths[1],
            );
            if has_tangent_plane(stepped_u, stepped_v) {
                return (stepped_u, stepped_v);
            }
        }
        (u, v)
    }

    /// The offset point at `(u, v)` from the basis point and first
    /// partials there: moved along the normal where they span a plane,
    /// along the limit of the normal (see [`limit_normal`]) where they do
    /// not; a point with NaN coordinates where the basis has no normal
    /// even nearby.
    fn point_from(&self, point: Point, [su, sv]: [Vector; 2], u: f64, v: f64) -> Point {
        let normal = if self.spans_a_plane(su, sv) {
            let cross = su.cross(sv);
            Some(cross * (1.0 / cross.magnitude()))
        } else {
            limit_normal(&*self.basis, u, v, Tolerance::DEFAULT).map(|normal| normal.vector())
        };
        match normal {
            Some(normal) => point + self.distance * normal,
            None => Point::new(f64::NAN, f64::NAN, f64::NAN),
        }
    }

    /// The point and the basis's partials up to the second order at the
    /// parameters the derivatives are read at: `(u, v)` itself where the
    /// basis has a tangent plane, one evaluation; else those of
    /// [`regular_parameters`](Self::regular_parameters).
    fn basis_jet(&self, u: f64, v: f64) -> (Point, (f64, f64), [Vector; 2], [Vector; 3]) {
        let (point, first, second) = self.basis.second_derivatives(u, v);
        if self.spans_a_plane(first[0], first[1]) {
            return (self.point_from(point, first, u, v), (u, v), first, second);
        }
        let on_offset = self.point_from(point, first, u, v);
        let (u, v) = self.regular_parameters(u, v);
        let (_, first, second) = self.basis.second_derivatives(u, v);
        (on_offset, (u, v), first, second)
    }

    /// The point and the first derivatives at `(u, v)`, from the basis's
    /// derivatives up to the second order.
    fn first_jet(&self, u: f64, v: f64) -> (Point, [Vector; 2]) {
        let (point, _, [su, sv], second) = self.basis_jet(u, v);
        let [nu, nv] = NormalJet::new(su, sv).first(second);
        let d = self.distance;
        (point, [su + d * nu, sv + d * nv])
    }

    /// The point, the first and the second derivatives at `(u, v)`, from
    /// the basis's derivatives up to the third order.
    fn second_jet(&self, u: f64, v: f64) -> (Point, [Vector; 2], [Vector; 3]) {
        let (point, (u, v), [su, sv], [suu, suv, svv]) = self.basis_jet(u, v);
        let basis = &*self.basis;
        let third = [
            basis.derivative(u, v, 3, 0),
            basis.derivative(u, v, 2, 1),
            basis.derivative(u, v, 1, 2),
            basis.derivative(u, v, 0, 3),
        ];
        let normal = NormalJet::new(su, sv);
        let [nu, nv] = normal.first([suu, suv, svv]);
        let [nuu, nuv, nvv] = normal.second([suu, suv, svv], third, [nu, nv]);
        let d = self.distance;
        (
            point,
            [su + d * nu, sv + d * nv],
            [suu + d * nuu, suv + d * nuv, svv + d * nvv],
        )
    }

    /// Whether the offset folds at `(u, v)`: the distance reaches the
    /// radius of curvature of the basis in a principal direction, on the
    /// side it moves to (`d κ ≥ 1`). The curvatures at a singular point
    /// are read where [`regular_parameters`](Self::regular_parameters)
    /// reads the derivatives; a basis with no curvatures there is taken
    /// as folded, since the offset cannot be checked.
    fn folds_at(&self, u: f64, v: f64, tol: Tolerance) -> bool {
        if self.distance == 0.0 {
            return false;
        }
        let (u, v) = self.regular_parameters(u, v);
        match self.basis.curvatures(u, v, tol) {
            Some(curvatures) => {
                let d = self.distance;
                d * curvatures.min_curvature >= 1.0 || d * curvatures.max_curvature >= 1.0
            }
            None => true,
        }
    }
}

/// The iso curve of an offset surface at `t`: refused, as no curve type
/// holds the offset of a curve on a surface.
fn not_analytic_iso(t: f64) -> Result<Curve, SurfaceIsoError> {
    if t.is_finite() {
        Err(SurfaceIsoError::NotAnalytic)
    } else {
        Err(SurfaceIsoError::NonFinite)
    }
}

/// The unit normal `N = W / |W|` of the basis, `W = Su × Sv`, and the
/// derivatives of `N` from those of `W`: with `Lₐ = N · Wₐ`,
/// `Nₐ = (Wₐ − N Lₐ) / |W|`, and
/// `Nₐᵦ = (Wₐᵦ − Nᵦ Lₐ − Nₐ Lᵦ − N (Nᵦ · Wₐ + N · Wₐᵦ)) / |W|`.
struct NormalJet {
    su: Vector,
    sv: Vector,
    length: f64,
    normal: Vector,
}

impl NormalJet {
    fn new(su: Vector, sv: Vector) -> NormalJet {
        let cross = su.cross(sv);
        let length = cross.magnitude();
        NormalJet {
            su,
            sv,
            length,
            normal: cross * (1.0 / length),
        }
    }

    /// `[Wu, Wv]` from the second partials `[Suu, Suv, Svv]`.
    fn cross_first(&self, [suu, suv, svv]: [Vector; 3]) -> [Vector; 2] {
        let (su, sv) = (self.su, self.sv);
        [suu.cross(sv) + su.cross(suv), suv.cross(sv) + su.cross(svv)]
    }

    /// `[Nu, Nv]` from the second partials `[Suu, Suv, Svv]`.
    fn first(&self, second: [Vector; 3]) -> [Vector; 2] {
        self.cross_first(second)
            .map(|w| (w - self.normal * self.normal.dot(w)) * (1.0 / self.length))
    }

    /// `[Nuu, Nuv, Nvv]` from the second partials, the third ones
    /// (`[Suuu, Suuv, Suvv, Svvv]`) and `[Nu, Nv]`.
    fn second(
        &self,
        [suu, suv, svv]: [Vector; 3],
        [suuu, suuv, suvv, svvv]: [Vector; 4],
        [nu, nv]: [Vector; 2],
    ) -> [Vector; 3] {
        let (su, sv) = (self.su, self.sv);
        let [wu, wv] = self.cross_first([suu, suv, svv]);
        let wuu = suuu.cross(sv) + 2.0 * suu.cross(suv) + su.cross(suuv);
        let wuv = suuv.cross(sv) + suu.cross(svv) + su.cross(suvv);
        let wvv = suvv.cross(sv) + 2.0 * suv.cross(svv) + su.cross(svvv);
        let n = self.normal;
        let (lu, lv) = (n.dot(wu), n.dot(wv));
        let inverse = 1.0 / self.length;
        let mixed = |wab: Vector, wa: Vector, la: f64, na: Vector, lb: f64, nb: Vector| {
            (wab - nb * la - na * lb - n * (nb.dot(wa) + n.dot(wab))) * inverse
        };
        [
            mixed(wuu, wu, lu, nu, lu, nu),
            mixed(wuv, wu, lu, nu, lv, nv),
            mixed(wvv, wv, lv, nv, lv, nv),
        ]
    }
}

impl ParametricSurface for OffsetSurface {
    /// The basis point moved by the distance along the basis's normal; a
    /// point with NaN coordinates where the basis has no normal even
    /// nearby.
    #[inline]
    fn point_at(&self, u: f64, v: f64) -> Point {
        let (point, first) = self.basis.first_derivatives(u, v);
        self.point_from(point, first, u, v)
    }

    /// The first derivative takes the basis's second derivatives, the
    /// second its third.
    ///
    /// # Panics
    ///
    /// Panics if `du + dv == 0` or `du + dv > 2`.
    fn derivative(&self, u: f64, v: f64, du: u32, dv: u32) -> Vector {
        match (du, dv) {
            (0, 0) => {
                panic!("derivative: du + dv must be >= 1 (use point_at for the (0, 0) order)")
            }
            (1, 0) | (0, 1) => self.first_jet(u, v).1[dv as usize],
            (2, 0) | (1, 1) | (0, 2) => self.second_jet(u, v).2[dv as usize],
            _ => {
                panic!("derivative: order du={du}, dv={dv} is not supported (du + dv must be <= 2)")
            }
        }
    }

    /// The offset surface evaluates up to `du + dv = 2`.
    fn highest_derivative_order(&self) -> u32 {
        2
    }

    fn first_derivatives(&self, u: f64, v: f64) -> (Point, [Vector; 2]) {
        self.first_jet(u, v)
    }

    fn second_derivatives(&self, u: f64, v: f64) -> (Point, [Vector; 2], [Vector; 3]) {
        self.second_jet(u, v)
    }

    fn u_bounds(&self) -> (f64, f64) {
        self.basis.u_bounds()
    }

    fn v_bounds(&self) -> (f64, f64) {
        self.basis.v_bounds()
    }

    fn u_period(&self) -> Option<f64> {
        self.basis.u_period()
    }

    fn v_period(&self) -> Option<f64> {
        self.basis.v_period()
    }

    fn as_offset(&self) -> Option<&OffsetSurface> {
        Some(self)
    }

    fn is_u_closed(&self, tol: Tolerance) -> bool {
        self.basis.is_u_closed(tol) && (self.u_period().is_some() || self.borders_meet(true, tol))
    }

    fn is_v_closed(&self, tol: Tolerance) -> bool {
        self.basis.is_v_closed(tol) && (self.v_period().is_some() || self.borders_meet(false, tol))
    }

    /// One order below the basis's, as the normal takes a derivative.
    /// Where the basis is only `C⁰` the offset may not even be
    /// continuous, which `Order(0)` cannot say.
    fn continuity_u(&self, u: f64, tol: Tolerance) -> Continuity {
        one_order_less(self.basis.continuity_u(u, tol))
    }

    /// As [`continuity_u`](Self::continuity_u).
    fn continuity_v(&self, v: f64, tol: Tolerance) -> Continuity {
        one_order_less(self.basis.continuity_v(v, tol))
    }

    fn min_continuity_u(&self) -> Continuity {
        one_order_less(self.basis.min_continuity_u())
    }

    fn min_continuity_v(&self) -> Continuity {
        one_order_less(self.basis.min_continuity_v())
    }

    /// The closest point of the offset, its parameters, and its
    /// distance; undefined (every field NaN, as for a query point that is
    /// not finite) where that point lies on a fold.
    ///
    /// The tangent planes of the basis and the offset are parallel at the
    /// same parameters, so the offset of the basis's closest point is the
    /// offset's closest point where the offset does not fold. It is
    /// proven the closest when the query lies beyond the offset, on the
    /// side the distance moves to: no point of the offset is nearer than
    /// the basis's distance less `|d|`, and that one is at it. Otherwise,
    /// a fold elsewhere can bring another part of the offset nearer, and
    /// the offset is searched directly from a grid of its points over the
    /// domain, or around the basis's foot along an unbounded direction.
    fn project_point(&self, point: Point, tol: Tolerance) -> SurfaceProjection {
        let on_basis = self.basis.project_point(point, tol);
        if !(on_basis.u.is_finite() && on_basis.v.is_finite()) {
            return SurfaceProjection::UNDEFINED;
        }
        let ((mut u, mut v), mut foot) = self.refined_foot(point, (on_basis.u, on_basis.v));
        let lower_bound = on_basis.distance - self.distance.abs();
        if foot.distance(point) > lower_bound + tol.confusion {
            ((u, v), foot) = self.searched_foot(point, ((u, v), foot), on_basis.distance, tol);
        }
        if self.folds_at(u, v, tol) {
            return SurfaceProjection::UNDEFINED;
        }
        // The refinement steps across the seam of a periodic direction.
        let in_domain = |t: f64, (first, last): (f64, f64), period: Option<f64>| {
            period.map_or(t, |_| wrap_into_period(t, first, last - first))
        };
        let u = in_domain(u, self.basis.u_bounds(), self.basis.u_period());
        let v = in_domain(v, self.basis.v_bounds(), self.basis.v_period());
        SurfaceProjection {
            u,
            v,
            point: foot,
            distance: snap_distance(foot.distance(point), tol.confusion),
        }
    }
}

/// The most Gauss-Newton steps [`OffsetSurface::refined_foot`] takes.
const REFINEMENT_STEPS: usize = 8;

/// The grid of [`OffsetSurface::searched_foot`]: points per direction.
const SEARCH_SAMPLES: usize = 17;

/// The nearest grid points [`OffsetSurface::searched_foot`] refines.
const SEARCH_SEEDS: usize = 4;

/// The points of a seam where the borders of an offset are compared, away
/// from its ends, where the basis may collapse to a pole.
const SEAM_SAMPLES: usize = 9;

impl OffsetSurface {
    /// Whether the borders at the two ends of `u`, or of `v`, coincide,
    /// where those of the basis do: its normals there are then the same,
    /// or `distance` times their difference is within confusion.
    fn borders_meet(&self, along_u: bool, tol: Tolerance) -> bool {
        let (across, seam) = if along_u {
            (self.u_bounds(), self.v_bounds())
        } else {
            (self.v_bounds(), self.u_bounds())
        };
        // An unbounded seam is a line of an extrusion, whose normal is the
        // same all along it: any stretch tells.
        let seam = match (seam.0.is_finite(), seam.1.is_finite()) {
            (true, true) => seam,
            (true, false) => (seam.0, seam.0 + 1.0),
            (false, true) => (seam.1 - 1.0, seam.1),
            (false, false) => (0.0, 1.0),
        };
        let at = |end: f64, along: f64| {
            if along_u {
                self.point_at(end, along)
            } else {
                self.point_at(along, end)
            }
        };
        (0..SEAM_SAMPLES).all(|index| {
            let fraction = (index as f64 + 0.5) / SEAM_SAMPLES as f64;
            let along = seam.0 + (seam.1 - seam.0) * fraction;
            at(across.0, along).distance(at(across.1, along)) <= tol.confusion
        })
    }

    /// The foot of `point` on the offset from parameters `(u, v)`, refined
    /// by Gauss-Newton steps on the offset itself, each kept only while
    /// it brings the foot nearer. The critical points are the basis's,
    /// but near a fold the offset's tangents shrink by `1 − d κ`, and the
    /// basis's distance is flat along them: a basis foot exact to its own
    /// tolerance can leave the offset point off by more than the
    /// confusion distance.
    fn refined_foot(&self, point: Point, (mut u, mut v): (f64, f64)) -> ((f64, f64), Point) {
        // A periodic direction steps across its seam; a bounded one stops
        // at its bounds.
        let bounds = |bounds: (f64, f64), period: Option<f64>| match period {
            Some(_) => (f64::NEG_INFINITY, f64::INFINITY),
            None => bounds,
        };
        let u_bounds = bounds(self.basis.u_bounds(), self.basis.u_period());
        let v_bounds = bounds(self.basis.v_bounds(), self.basis.v_period());
        let (mut foot, [mut su, mut sv]) = self.first_jet(u, v);
        let mut distance = foot.distance(point);
        for _ in 0..REFINEMENT_STEPS {
            let residual = point - foot;
            let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let determinant = a * c - b * b;
            if determinant.is_nan() || determinant <= 0.0 || distance == 0.0 {
                break;
            }
            let (ru, rv) = (residual.dot(su), residual.dot(sv));
            let stepped_u = (u + (c * ru - b * rv) / determinant).clamp(u_bounds.0, u_bounds.1);
            let stepped_v = (v + (a * rv - b * ru) / determinant).clamp(v_bounds.0, v_bounds.1);
            let (stepped, partials) = self.first_jet(stepped_u, stepped_v);
            let stepped_distance = stepped.distance(point);
            if stepped_distance.is_nan() || stepped_distance >= distance {
                break;
            }
            (u, v, foot, distance) = (stepped_u, stepped_v, stepped, stepped_distance);
            [su, sv] = partials;
        }
        ((u, v), foot)
    }

    /// The nearest of `found` and the feet refined from the
    /// [`SEARCH_SEEDS`] nearest points of a [`SEARCH_SAMPLES`]-square grid
    /// over the domain, a foot replacing `found` only when nearer by more
    /// than `tol.confusion`: a seed far from the foot converges to it no
    /// closer than the rounding of the distance, which is flat there. Along an unbounded direction the grid spans the
    /// parameters within reach of the query around `found`: the basis
    /// distance `reach` plus `2 |d|`, over the basis's speed there.
    fn searched_foot(
        &self,
        point: Point,
        found: ((f64, f64), Point),
        reach: f64,
        tol: Tolerance,
    ) -> ((f64, f64), Point) {
        let ((u, v), _) = found;
        let (_, [su, sv]) = self.basis.first_derivatives(u, v);
        let reach = reach + 2.0 * self.distance.abs();
        let window = |(first, last): (f64, f64), at: f64, speed: f64| {
            if first.is_finite() && last.is_finite() {
                (first, last)
            } else {
                let half = reach / speed.max(f64::MIN_POSITIVE);
                (first.max(at - half), last.min(at + half))
            }
        };
        let (u_window, v_window) = (
            window(self.basis.u_bounds(), u, su.magnitude()),
            window(self.basis.v_bounds(), v, sv.magnitude()),
        );
        if ![u_window.0, u_window.1, v_window.0, v_window.1]
            .iter()
            .all(|x| x.is_finite())
        {
            return found;
        }
        let at = |(first, last): (f64, f64), i: usize| {
            first + (last - first) * i as f64 / (SEARCH_SAMPLES - 1) as f64
        };
        let mut grid: Vec<(f64, (f64, f64))> = (0..SEARCH_SAMPLES)
            .flat_map(|i| (0..SEARCH_SAMPLES).map(move |j| (at(u_window, i), at(v_window, j))))
            .map(|(u, v)| (self.point_at(u, v).distance(point), (u, v)))
            .filter(|(distance, _)| distance.is_finite())
            .collect();
        grid.sort_by(|a, b| a.0.total_cmp(&b.0));
        grid.iter()
            .take(SEARCH_SEEDS)
            .map(|&(_, seed)| self.refined_foot(point, seed))
            .fold(found, |nearest, candidate| {
                if candidate.1.distance(point) < nearest.1.distance(point) - tol.confusion {
                    candidate
                } else {
                    nearest
                }
            })
    }
}

/// `continuity` lowered by one order, `C⁰` staying `C⁰`.
fn one_order_less(continuity: Continuity) -> Continuity {
    match continuity {
        Continuity::Order(order) => Continuity::Order(order.saturating_sub(1)),
        Continuity::Smooth => Continuity::Smooth,
    }
}

impl ReversibleSurface for OffsetSurface {
    /// The offset of the basis reversed in `u` at the opposite distance:
    /// reversing a parameter turns the normal over, so the points stay.
    fn reversed_u(&self) -> OffsetSurface {
        OffsetSurface {
            basis: Box::new(self.basis.reversed_u()),
            distance: -self.distance,
        }
    }

    /// As [`reversed_u`](Self::reversed_u), in `v`.
    fn reversed_v(&self) -> OffsetSurface {
        OffsetSurface {
            basis: Box::new(self.basis.reversed_v()),
            distance: -self.distance,
        }
    }

    fn u_reversed_parameter(&self, u: f64) -> f64 {
        self.basis.u_reversed_parameter(u)
    }

    fn v_reversed_parameter(&self, v: f64) -> f64 {
        self.basis.v_reversed_parameter(v)
    }
}

impl Transformable for OffsetSurface {
    type Transform = Transform;

    /// The offset of the basis's image, the distance scaled by the scale
    /// factor and negated under a mirror, which turns the image's normal
    /// over (see [`Transform::preserves_orientation`]).
    fn transformed(&self, transform: Transform) -> Result<OffsetSurface, TransformError> {
        let basis = self.basis.transformed(transform)?;
        let sign = if transform.preserves_orientation() {
            1.0
        } else {
            -1.0
        };
        OffsetSurface::new(basis, sign * transform.scale_factor() * self.distance)
            .map_err(|_| TransformError::NonFinite)
    }
}

#[cfg(test)]
mod tests;
