//! Surfaces restricted to parameter ranges of a basis surface: the surface
//! of a face, over the rectangle of parameters its boundary spans.
//!
//! A trimmed surface is geometry only: a basis surface and a `u` and a `v`
//! range. It carries no boundary loops, orientation or tolerance; those
//! belong to the topology (faces) of a kernel built on top of geomcore.

use crate::geometry::curves::{Curve, Curve2D, Line2D, TrimmedCurve, TrimmedCurve2D};
use crate::math::parameter_range::{ParameterRange, RangeError};

use crate::Continuity;
use crate::bounding_box::{patch_box, tight_patch_box};
use crate::geometry::curves::RangeOperations;
use crate::geometry::surfaces::{
    BSplineSurface, BezierSurface, Cone, Curve3DToUvError, Cylinder, ElementarySurface,
    ExtrusionSurface, OffsetSurface, ParametricSurface, Plane, RevolutionSurface, Sphere, Surface,
    SurfaceCurvatures, Torus, UvCurveTo3DError, elementary_surface_dispatch, surface_dispatch,
    surface_variants,
};
use crate::math::bspline::curve::min_continuity_within;
use crate::math::numeric::newton_min_1d;
use crate::math::parameter_range::{in_range, whole_turns};
use crate::{
    BoundingBox, Direction, HasBoundingBox, Point, Point2D, PointExtrema, SurfaceProjection,
    Tolerance, Transform, TransformError, Transformable, Vector, Vector2D,
};
use std::cell::OnceCell;
use std::fmt;

/// Error returned when a [`TrimmedSurface`] cannot be constructed from the
/// given ranges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimmedSurfaceConstructionError {
    /// A range end is NaN or infinite.
    NonFinite,
    /// A range's start is not strictly less than its end.
    EmptyRange,
    /// A range leaves the bounds of a non-periodic parameter of the basis.
    OutsideBasis,
    /// A range is longer than the period of a periodic parameter of the
    /// basis.
    ExceedsPeriod,
    /// A range given to [`TrimmedSurface::trimmed`] does not overlap the
    /// trimmed surface's range.
    DisjointRanges,
    /// A range given to [`TrimmedSurface::trimmed`] meets the trimmed
    /// surface's range on a periodic parameter in two pieces, one on each
    /// side of the seam, which no single range holds.
    RangeInTwoPieces,
}

impl fmt::Display for TrimmedSurfaceConstructionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            TrimmedSurfaceConstructionError::NonFinite => "a range end is NaN or infinite",
            TrimmedSurfaceConstructionError::EmptyRange => {
                "a range's start is not less than its end"
            }
            TrimmedSurfaceConstructionError::OutsideBasis => "a range leaves the basis bounds",
            TrimmedSurfaceConstructionError::ExceedsPeriod => {
                "a range is longer than the basis period"
            }
            TrimmedSurfaceConstructionError::DisjointRanges => {
                "a range does not overlap the trimmed surface's range"
            }
            TrimmedSurfaceConstructionError::RangeInTwoPieces => {
                "a range meets the trimmed surface's range in two pieces, across the seam"
            }
        };
        f.write_str(message)
    }
}

impl std::error::Error for TrimmedSurfaceConstructionError {}

/// [`ParameterRange::checked`] with a trimmed surface's error.
fn check_range(
    range: (f64, f64),
    bounds: (f64, f64),
    period: Option<f64>,
) -> Result<ParameterRange, TrimmedSurfaceConstructionError> {
    ParameterRange::checked(range, bounds, period).map_err(|error| match error {
        RangeError::NotANumber | RangeError::Infinite => TrimmedSurfaceConstructionError::NonFinite,
        RangeError::Empty => TrimmedSurfaceConstructionError::EmptyRange,
        RangeError::ExceedsPeriod => TrimmedSurfaceConstructionError::ExceedsPeriod,
        RangeError::OutsideBounds => TrimmedSurfaceConstructionError::OutsideBasis,
    })
}

/// The part of `face_range`, a range of a trimmed surface, that
/// `requested` covers, on a basis parameter with `period`. On a periodic
/// parameter `requested` is read modulo the period: its copies shifted by
/// whole periods are intersected with `face_range`, and a range of a whole
/// period covers all of it.
fn intersected_range(
    face_range: (f64, f64),
    requested: (f64, f64),
    period: Option<f64>,
) -> Result<(f64, f64), TrimmedSurfaceConstructionError> {
    check_range(requested, (f64::NEG_INFINITY, f64::INFINITY), period)?;
    let overlap = |shift: f64| {
        let (first, last) = (
            face_range.0.max(requested.0 + shift),
            face_range.1.min(requested.1 + shift),
        );
        (first < last).then_some((first, last))
    };
    let Some(period) = period else {
        return overlap(0.0).ok_or(TrimmedSurfaceConstructionError::DisjointRanges);
    };
    let requested_range = ParameterRange {
        first: requested.0,
        last: requested.1,
        period: Some(period),
    };
    if requested_range.spans_whole_period() {
        return Ok(face_range);
    }
    // Both ranges span at most a period, so at most two of the copies
    // starting from the last one ending before `face_range` meet it.
    let first_copy = whole_turns(face_range.0, requested.1, period);
    let mut pieces = (0..4).filter_map(|copy| overlap((first_copy + f64::from(copy)) * period));
    match (pieces.next(), pieces.next()) {
        (None, _) => Err(TrimmedSurfaceConstructionError::DisjointRanges),
        (Some(piece), None) => Ok(piece),
        (Some(_), Some(_)) => Err(TrimmedSurfaceConstructionError::RangeInTwoPieces),
    }
}

/// A surface restricted to a `u` range and a `v` range of a basis surface:
/// the surface of a face, as a patch of a cylinder, a piece of a plane, a
/// band of a torus.
///
/// The parametrization is the basis's own, so `point_at(u, v)` is the
/// basis point at `(u, v)`, and the bounds are the two ranges. Both ranges
/// are finite, so a trimmed surface is bounded and has a bounding box. A
/// range on a periodic parameter may cross the seam (`u` from 5 to 7 on a
/// cylinder) and spans at most one period. A trimmed surface is never
/// periodic, even when a range spans a whole period of its basis.
/// Evaluation outside the ranges is not checked and returns the basis
/// point.
///
/// The basis type defaults to [`Surface`], so `TrimmedSurface` alone holds
/// a patch of any surface; a concrete basis such as
/// `TrimmedSurface<Cylinder>` keeps static dispatch.
///
/// Two trimmed surfaces intersect within both rectangles: every curve of
/// [`intersect`](crate::Intersect::intersect) lies inside both and ends
/// where it leaves either, and nothing is unbounded (see
/// [`IntersectionCurve::parameter_range`](crate::IntersectionCurve::parameter_range)).
/// A curve meets a trimmed surface within its rectangle: a hit reports
/// its surface parameters in the ranges, shifted by a period on a range
/// across the seam, and an overlap is cut to its pieces inside them.
/// [`transformed`](Transformable::transformed) maps the ranges with the
/// basis's parametrization, and [`trimmed`](Self::trimmed) intersects
/// them.
///
/// # Examples
///
/// ```
/// use geomcore::prelude::*;
/// use geomcore::{Cylinder, Point, TrimmedSurface, Vector};
/// use std::f64::consts::PI;
///
/// // Half of a cylinder of radius 1, 5 high.
/// let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
/// let half = cylinder.trimmed((0.0, PI), (0.0, 5.0)).unwrap();
/// assert_eq!(half.u_bounds(), (0.0, PI));
/// assert_eq!(half.v_bounds(), (0.0, 5.0));
/// assert!(!half.is_u_periodic());
/// assert!(half.bounding_box().is_some());
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrimmedSurface<S = Surface> {
    basis: S,
    u_range: (f64, f64),
    v_range: (f64, f64),
}

impl<S> TrimmedSurface<S> {
    /// Returns the basis surface.
    pub fn basis(&self) -> &S {
        &self.basis
    }

    /// Consumes the trimmed surface and returns its basis.
    pub fn into_basis(self) -> S {
        self.basis
    }

    /// Returns the `u` range.
    pub fn u_range(&self) -> (f64, f64) {
        self.u_range
    }

    /// Returns the `v` range.
    pub fn v_range(&self) -> (f64, f64) {
        self.v_range
    }
}

impl<S: ParametricSurface> TrimmedSurface<S> {
    /// Restricts `basis` to the parameter ranges `u_range` and `v_range`,
    /// each `(first, last)`.
    ///
    /// The ends must be finite with `first < last`
    /// ([`TrimmedSurfaceConstructionError::NonFinite`],
    /// [`EmptyRange`](TrimmedSurfaceConstructionError::EmptyRange)). On a
    /// non-periodic parameter the range must lie within the basis's bounds
    /// ([`OutsideBasis`](TrimmedSurfaceConstructionError::OutsideBasis)). On
    /// a periodic one any start is accepted, so a range may cross the seam,
    /// but it spans at most one period
    /// ([`ExceedsPeriod`](TrimmedSurfaceConstructionError::ExceedsPeriod)).
    ///
    /// # Examples
    ///
    /// ```
    /// use geomcore::{Plane, Point, TrimmedSurface, TrimmedSurfaceConstructionError, Vector};
    ///
    /// let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    /// let square = TrimmedSurface::new(plane, (0.0, 1.0), (0.0, 1.0)).unwrap();
    /// assert_eq!(square.u_range(), (0.0, 1.0));
    /// assert_eq!(
    ///     TrimmedSurface::new(plane, (1.0, 1.0), (0.0, 1.0)),
    ///     Err(TrimmedSurfaceConstructionError::EmptyRange)
    /// );
    /// ```
    pub fn new(
        basis: S,
        u_range: (f64, f64),
        v_range: (f64, f64),
    ) -> Result<Self, TrimmedSurfaceConstructionError> {
        check_range(u_range, basis.u_bounds(), basis.u_period())?;
        check_range(v_range, basis.v_bounds(), basis.v_period())?;
        Ok(TrimmedSurface {
            basis,
            u_range,
            v_range,
        })
    }

    /// The patch of the basis over the part of each range that `u_range`
    /// and `v_range`, each `(first, last)`, cover: the trimmed surface
    /// trimmed again, over the same basis.
    ///
    /// On a periodic parameter of the basis a range is read modulo the
    /// period, so `(0, π/4)` on a face from 3π/2 to 5π/2 of a cylinder
    /// gives `(2π, 2π + π/4)`, and a range of a whole period keeps the
    /// face's range. A range must have finite ends with `first < last`
    /// ([`NonFinite`](TrimmedSurfaceConstructionError::NonFinite),
    /// [`EmptyRange`](TrimmedSurfaceConstructionError::EmptyRange)), span
    /// at most a period of a periodic parameter
    /// ([`ExceedsPeriod`](TrimmedSurfaceConstructionError::ExceedsPeriod)),
    /// and overlap the face's range
    /// ([`DisjointRanges`](TrimmedSurfaceConstructionError::DisjointRanges))
    /// in one piece, not one on each side of the seam
    /// ([`RangeInTwoPieces`](TrimmedSurfaceConstructionError::RangeInTwoPieces)).
    ///
    /// The method of [`ParametricSurface`], reached as
    /// `ParametricSurface::trimmed(face, ..)`, restricts the face itself
    /// instead, a `TrimmedSurface<TrimmedSurface<S>>` whose ranges must lie
    /// in the face's.
    ///
    /// # Examples
    ///
    /// ```
    /// use geomcore::prelude::*;
    /// use geomcore::{Cylinder, Point, TrimmedSurfaceConstructionError, Vector};
    /// use std::f64::consts::{FRAC_PI_4, PI};
    ///
    /// let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    /// // A half cylinder across the seam, 5 high.
    /// let face = cylinder.trimmed((1.5 * PI, 2.5 * PI), (0.0, 5.0)).unwrap();
    /// let quarter = face.trimmed((0.0, FRAC_PI_4), (-1.0, 2.0)).unwrap();
    /// assert_eq!(quarter.u_range(), (2.0 * PI, 2.0 * PI + FRAC_PI_4));
    /// assert_eq!(quarter.v_range(), (0.0, 2.0));
    /// assert_eq!(
    ///     face.trimmed((0.0, FRAC_PI_4), (6.0, 7.0)),
    ///     Err(TrimmedSurfaceConstructionError::DisjointRanges)
    /// );
    /// ```
    pub fn trimmed(
        self,
        u_range: (f64, f64),
        v_range: (f64, f64),
    ) -> Result<TrimmedSurface<S>, TrimmedSurfaceConstructionError> {
        let u_range = intersected_range(self.u_range, u_range, self.basis.u_period())?;
        let v_range = intersected_range(self.v_range, v_range, self.basis.v_period())?;
        Ok(TrimmedSurface {
            basis: self.basis,
            u_range,
            v_range,
        })
    }

    /// The basis and the ranges, as the router clips an intersection of
    /// the basis to them.
    pub(crate) fn restriction(&self) -> Restriction<'_> {
        Restriction {
            basis: &self.basis,
            u_range: self.u_range,
            v_range: self.v_range,
        }
    }

    /// The closest point to `point` on the boundary: the nearest of those
    /// on its four sides.
    fn closest_on_boundary(&self, point: Point, tol: Tolerance) -> SurfaceProjection {
        self.restriction()
            .sides()
            .into_iter()
            .map(|side| side.closest(&self.basis, point, tol))
            .min_by(|a, b| a.distance.total_cmp(&b.distance))
            .expect("a rectangle has four sides")
    }
}

/// A side of a parameter rectangle: one parameter fixed, the other running
/// over a range.
#[derive(Clone, Copy)]
pub(crate) struct Side {
    pub(crate) fixed: f64,
    pub(crate) running: (f64, f64),
    /// Whether the running parameter is `u`.
    pub(crate) along_u: bool,
}

impl Side {
    fn along_u(fixed: f64, running: (f64, f64)) -> Self {
        Side {
            fixed,
            running,
            along_u: true,
        }
    }

    fn along_v(fixed: f64, running: (f64, f64)) -> Self {
        Side {
            fixed,
            running,
            along_u: false,
        }
    }

    /// The surface parameters at `s` along the side.
    pub(crate) fn at(&self, s: f64) -> (f64, f64) {
        if self.along_u {
            (s, self.fixed)
        } else {
            (self.fixed, s)
        }
    }

    /// The closest point of `basis` to `point` along the side: the
    /// projection onto its exact curve, or a sampled search where the basis
    /// has none (an offset surface, a side collapsed to a point).
    fn closest<S: ParametricSurface>(
        &self,
        basis: &S,
        point: Point,
        tol: Tolerance,
    ) -> SurfaceProjection {
        let s = self
            .curve(basis, tol)
            .map(|curve| curve.project_point(point, tol).parameter)
            .unwrap_or_else(|| self.sampled_closest(basis, point));
        let (u, v) = self.at(s);
        let foot = basis.point_at(u, v);
        SurfaceProjection {
            u,
            v,
            point: foot,
            distance: foot.distance(point),
        }
    }

    /// The line in the surface's parameters holding the side, in the
    /// running parameter.
    pub(crate) fn uv_line(&self) -> Line2D {
        let (origin, direction) = if self.along_u {
            (Point2D::new(0.0, self.fixed), Vector2D::X)
        } else {
            (Point2D::new(self.fixed, 0.0), Vector2D::Y)
        };
        Line2D::new(origin, direction).expect("a unit direction")
    }

    /// The side's exact curve on `basis`, in the running parameter: `None`
    /// where it collapses to a point or has no exact form.
    pub(crate) fn curve<S: ParametricSurface + ?Sized>(
        &self,
        basis: &S,
        tol: Tolerance,
    ) -> Option<TrimmedCurve> {
        let curve = basis.uv_curve_to_3d(&self.uv_line().into(), tol).ok()?;
        TrimmedCurve::new(curve, self.running.0, self.running.1).ok()
    }

    /// The parameter of the closest point to `point` along the side on
    /// `basis`, from the best of 33 samples refined by the bounded Newton
    /// minimisation of half the squared distance.
    fn sampled_closest<S: ParametricSurface>(&self, basis: &S, point: Point) -> f64 {
        const SAMPLES: usize = 32;
        let (low, high) = self.running;
        let seed = (0..=SAMPLES)
            .map(|k| {
                let s = low + (high - low) * k as f64 / SAMPLES as f64;
                let (u, v) = self.at(s);
                (basis.point_at(u, v).distance(point), s)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or(low, |(_, s)| s);
        let half_squared_distance = |s: f64| {
            let (u, v) = self.at(s);
            let (at, first, second) = basis.second_derivatives(u, v);
            let (tangent, curvature) = if self.along_u {
                (first[0], second[0])
            } else {
                (first[1], second[2])
            };
            let offset = at - point;
            (
                0.5 * offset.dot(offset),
                offset.dot(tangent),
                tangent.dot(tangent) + offset.dot(curvature),
            )
        };
        newton_min_1d(half_squared_distance, seed, Some((low, high)), 1e-15, 20)
    }
}

impl<S: ParametricSurface + Into<Surface>> TrimmedSurface<S> {
    /// Moves the basis into a [`Surface`], keeping the ranges, so patches
    /// of different surface types fit in one collection.
    ///
    /// # Examples
    ///
    /// ```
    /// use geomcore::prelude::*;
    /// use geomcore::{Cylinder, Plane, Point, TrimmedSurface, Vector};
    ///
    /// let plane = Plane::new(Point::ORIGIN, Vector::Z).unwrap();
    /// let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 1.0).unwrap();
    /// let patches: Vec<TrimmedSurface> = vec![
    ///     plane.trimmed((0.0, 1.0), (0.0, 1.0)).unwrap().into_surface(),
    ///     cylinder.trimmed((0.0, 1.0), (0.0, 1.0)).unwrap().into_surface(),
    /// ];
    /// assert_eq!(patches.len(), 2);
    /// ```
    pub fn into_surface(self) -> TrimmedSurface<Surface> {
        TrimmedSurface {
            basis: self.basis.into(),
            u_range: self.u_range,
            v_range: self.v_range,
        }
    }
}

/// Whether `range` spans a whole `period`, as a trimmed curve's does.
fn spans_whole_turn(range: (f64, f64), period: Option<f64>, tol: Tolerance) -> bool {
    ParameterRange::new(range, period).spans_whole_period_within(tol)
}

/// Whether `t` is an end of `range`, within `tol.parametric`.
fn is_range_end(t: f64, (first, last): (f64, f64), tol: Tolerance) -> bool {
    [first, last]
        .iter()
        .any(|end| (t - end).abs() <= tol.parametric * (1.0 + end.abs()))
}

impl<S: ParametricSurface> ParametricSurface for TrimmedSurface<S> {
    #[inline]
    fn point_at(&self, u: f64, v: f64) -> Point {
        self.basis.point_at(u, v)
    }

    #[inline]
    fn derivative(&self, u: f64, v: f64, du: u32, dv: u32) -> Vector {
        self.basis.derivative(u, v, du, dv)
    }

    /// A trimmed surface evaluates its basis.
    #[inline]
    fn highest_derivative_order(&self) -> u32 {
        self.basis.highest_derivative_order()
    }

    #[inline]
    fn first_derivatives(&self, u: f64, v: f64) -> (Point, [Vector; 2]) {
        self.basis.first_derivatives(u, v)
    }

    #[inline]
    fn second_derivatives(&self, u: f64, v: f64) -> (Point, [Vector; 2], [Vector; 3]) {
        self.basis.second_derivatives(u, v)
    }

    fn normal(&self, u: f64, v: f64, tol: Tolerance) -> Option<Direction> {
        self.basis.normal(u, v, tol)
    }

    #[inline]
    fn u_bounds(&self) -> (f64, f64) {
        self.u_range
    }

    #[inline]
    fn v_bounds(&self) -> (f64, f64) {
        self.v_range
    }

    #[inline]
    fn u_period(&self) -> Option<f64> {
        None
    }

    #[inline]
    fn v_period(&self) -> Option<f64> {
        None
    }

    /// Whether the `u` range spans a whole period of the basis, or all of
    /// a basis closed in `u` without a period.
    fn is_u_closed(&self, tol: Tolerance) -> bool {
        spans_whole_turn(self.u_range, self.basis.u_period(), tol)
            || (self.u_range == self.basis.u_bounds() && self.basis.is_u_closed(tol))
    }

    /// As [`is_u_closed`](Self::is_u_closed), for `v`.
    fn is_v_closed(&self, tol: Tolerance) -> bool {
        spans_whole_turn(self.v_range, self.basis.v_period(), tol)
            || (self.v_range == self.basis.v_bounds() && self.basis.is_v_closed(tol))
    }

    /// The basis's continuity in `u`, and `Smooth` at the ends of the
    /// range (within `tol.parametric`), where the surface is seen from the
    /// inside only, as at the bounds of a non-periodic B-spline.
    fn continuity_u(&self, u: f64, tol: Tolerance) -> Continuity {
        if is_range_end(u, self.u_range, tol) {
            return Continuity::Smooth;
        }
        self.basis.continuity_u(u, tol)
    }

    fn continuity_v(&self, v: f64, tol: Tolerance) -> Continuity {
        if is_range_end(v, self.v_range, tol) {
            return Continuity::Smooth;
        }
        self.basis.continuity_v(v, tol)
    }

    /// The worst B-spline knot strictly inside the `u` range, so a patch
    /// that avoids a crease of its basis is smooth. A basis other than a
    /// B-spline reports its own minimum.
    fn min_continuity_u(&self) -> Continuity {
        match self.basis.as_bspline() {
            Some(bspline) => min_continuity_within(
                bspline.u_degree(),
                bspline.u_knots(),
                bspline.u_multiplicities(),
                bspline.u_period(),
                self.u_range,
            ),
            None => self.basis.min_continuity_u(),
        }
    }

    fn min_continuity_v(&self) -> Continuity {
        match self.basis.as_bspline() {
            Some(bspline) => min_continuity_within(
                bspline.v_degree(),
                bspline.v_knots(),
                bspline.v_multiplicities(),
                bspline.v_period(),
                self.v_range,
            ),
            None => self.basis.min_continuity_v(),
        }
    }

    fn curvatures(&self, u: f64, v: f64, tol: Tolerance) -> Option<SurfaceCurvatures> {
        self.basis.curvatures(u, v, tol)
    }

    fn points_at(&self, uvs: &[(f64, f64)]) -> Vec<Point> {
        self.basis.points_at(uvs)
    }

    /// The basis's closest point when it lies in the ranges, its
    /// parameters shifted by periods into them; otherwise the closest point
    /// on the boundary. A local minimum of the distance inside the ranges
    /// other than the basis's closest point is not searched.
    fn project_point(&self, point: Point, tol: Tolerance) -> SurfaceProjection {
        use crate::operations::projection::snap_distance;
        if !point.is_finite() {
            return SurfaceProjection::UNDEFINED;
        }
        let on_basis = self.basis.project_point(point, tol);
        if let Some((u, v)) = self
            .restriction()
            .representative((on_basis.u, on_basis.v), tol)
        {
            return SurfaceProjection { u, v, ..on_basis };
        }
        let mut projection = self.closest_on_boundary(point, tol);
        projection.distance = snap_distance(projection.distance, tol.confusion);
        projection
    }

    /// The basis's parameters of `point`, shifted by whole periods into
    /// the ranges when the point lies in them; the basis's own otherwise.
    fn parameters_of(&self, point: Point, tol: Tolerance) -> (f64, f64) {
        let on_basis = self.basis.parameters_of(point, tol);
        self.restriction()
            .representative(on_basis, tol)
            .unwrap_or(on_basis)
    }

    /// The basis's own: the parametrization is the same.
    fn uv_curve_to_3d(
        &self,
        uv_curve: &Curve2D,
        tol: Tolerance,
    ) -> Result<Curve, UvCurveTo3DError> {
        self.basis.uv_curve_to_3d(uv_curve, tol)
    }

    /// The basis's own: the parametrization is the same.
    fn curve_3d_to_uv(&self, curve: &Curve, tol: Tolerance) -> Result<Curve2D, Curve3DToUvError> {
        self.basis.curve_3d_to_uv(curve, tol)
    }

    /// The basis's own: the parametrization is the same.
    fn trimmed_curve_3d_to_uv(
        &self,
        curve: &TrimmedCurve,
        tol: Tolerance,
    ) -> Result<TrimmedCurve2D, Curve3DToUvError> {
        self.basis.trimmed_curve_3d_to_uv(curve, tol)
    }
}

impl<S: ParametricSurface + HasBoundingBox> HasBoundingBox for TrimmedSurface<S> {
    /// The box of the exact rational B-spline patch over the ranges, which
    /// holds the patch (its control points hold it); the box of the basis's
    /// patch enlarged by the distance for an offset; the basis's own box
    /// for a B-spline or Bézier basis, or for any other basis that does not
    /// convert.
    fn bounding_box(&self) -> Option<BoundingBox> {
        patch_box(&self.basis, self.u_range, self.v_range)
    }

    /// The box of the patch alone, each side within `tol.confusion` of
    /// it: in closed form on an elementary basis, from the circle arcs on
    /// which each coordinate's extremes lie; by branch and bound on the
    /// piece of a B-spline or Bézier basis over the ranges; from the
    /// profile's tight box over its range on an extrusion; and on a
    /// revolution surface from the tight boxes of the meridians where the
    /// extremes lie, or by branch and bound when the profile is skew to
    /// the axis. Any other basis's, or a patch that does not convert, is
    /// [`bounding_box`](Self::bounding_box).
    fn tight_bounding_box(&self, tol: Tolerance) -> Option<BoundingBox> {
        tight_patch_box(&self.basis, self.u_range, self.v_range, tol)
            .or_else(|| self.bounding_box())
    }
}

/// Which parameters of a surface are lengths, which its
/// [`Transformable::transformed`] scales by the transform's scale factor:
/// a plane's two, a cylinder's and a cone's `v`, a swept surface's sweep
/// and its profile's parameter where the profile's is a length (a line, a
/// parabola). The others, angles and B-spline parameters, are kept. No
/// surface's `transformed` reverses a parameter: under a mirror an
/// elementary surface's frame turns indirect and a revolution surface's
/// axis is reversed, so the image has the image point at the same
/// parameters.
pub(crate) trait LengthParameters {
    /// Whether `u` is a length, and whether `v` is.
    fn length_parameters(&self) -> (bool, bool);
}

/// Makes each surface a [`LengthParameters`] with the given answer.
macro_rules! length_parameters {
    ($($surface:ty => $answer:expr),+ $(,)?) => {$(
        impl LengthParameters for $surface {
            #[inline]
            fn length_parameters(&self) -> (bool, bool) {
                let read: fn(&$surface) -> (bool, bool) = $answer;
                read(self)
            }
        }
    )+};
}

length_parameters! {
    Plane => |_| (true, true),
    Cylinder => |_| (false, true),
    Cone => |_| (false, true),
    Sphere => |_| (false, false),
    Torus => |_| (false, false),
    ExtrusionSurface => |surface| (surface.profile().parameter_is_length(), true),
    RevolutionSurface => |surface| (false, surface.profile().parameter_is_length()),
    BSplineSurface => |_| (false, false),
    BezierSurface => |_| (false, false),
    OffsetSurface => |surface| surface.basis().length_parameters(),
    Surface => |surface| surface_dispatch!(surface, s => s.length_parameters()),
    ElementarySurface => |surface| elementary_surface_dispatch!(surface, s => s.length_parameters()),
}

/// The image of `patch` under `transform`: the basis's image, and each
/// range scaled by the scale factor where its parameter is a length.
fn transformed_patch<S: Transformable<Transform = Transform> + LengthParameters>(
    patch: &TrimmedSurface<S>,
    transform: Transform,
) -> Result<TrimmedSurface<S>, TransformError> {
    let basis = patch.basis.transformed(transform)?;
    let scale = transform.scale_factor();
    let (u_is_length, v_is_length) = patch.basis.length_parameters();
    let mapped = |(first, last): (f64, f64), is_length: bool| {
        let factor = if is_length { scale } else { 1.0 };
        let range = (first * factor, last * factor);
        if range.0.is_finite() && range.1.is_finite() {
            Ok(range)
        } else {
            Err(TransformError::NonFinite)
        }
    };
    Ok(TrimmedSurface {
        basis,
        u_range: mapped(patch.u_range, u_is_length)?,
        v_range: mapped(patch.v_range, v_is_length)?,
    })
}

/// Makes a trimmed surface over each surface of [`Surface`]'s variant
/// list, and over the two surface enums, [`Transformable`].
macro_rules! transformable_trimmed_surfaces {
    ([] $enum:ty; $($variant:path: $shape:ty),+) => {
        transformable_trimmed_surfaces!($($shape),+, $enum, ElementarySurface);
    };
    ($($shape:ty),+) => {$(
        impl Transformable for TrimmedSurface<$shape> {
            type Transform = Transform;

            /// The basis maps through the transform, and each range with
            /// it: scaled by the transform's scale factor where the
            /// basis's parameter is a length (a cylinder's height), kept
            /// otherwise (an angle, a B-spline parameter). The image holds
            /// the image of every point of the patch.
            fn transformed(&self, transform: Transform) -> Result<Self, TransformError> {
                transformed_patch(self, transform)
            }
        }
    )+};
}

surface_variants!(Surface, transformable_trimmed_surfaces! {});

/// How far the parameter `t` lies past the ends of `range`, a periodic one
/// to the nearer end: zero inside.
fn past_range(t: f64, (first, last): (f64, f64), period: Option<f64>) -> f64 {
    let past = match period {
        Some(period) => {
            let from_first = (t - first).rem_euclid(period);
            (from_first - (last - first)).min(period - from_first)
        }
        None => (first - t).max(t - last),
    };
    past.max(0.0)
}

/// A basis surface and the parameter ranges restricting it, the basis read
/// as a trait object so the clipping of an intersection to the ranges is
/// compiled once.
#[derive(Clone, Copy)]
pub(crate) struct Restriction<'s> {
    /// The basis surface.
    pub(crate) basis: &'s (dyn ParametricSurface + 's),
    /// The `u` range.
    pub(crate) u_range: (f64, f64),
    /// The `v` range.
    pub(crate) v_range: (f64, f64),
}

impl Restriction<'_> {
    /// The four sides of the ranges' rectangle.
    pub(crate) fn sides(&self) -> [Side; 4] {
        let ((u0, u1), (v0, v1)) = (self.u_range, self.v_range);
        [
            Side::along_u(v0, self.u_range),
            Side::along_u(v1, self.u_range),
            Side::along_v(u0, self.v_range),
            Side::along_v(u1, self.v_range),
        ]
    }

    /// The sides of the ranges' rectangle that bound the surface, each with
    /// whether it starts at the rectangle's lower corner or ends at its
    /// upper one: those at the ends of a whole period are its seam.
    pub(crate) fn borders(&self) -> impl Iterator<Item = (Side, bool)> {
        let whole =
            |range: (f64, f64), period: Option<f64>| period.is_some_and(|p| range.1 - range.0 >= p);
        let seams = [
            whole(self.v_range, self.basis.v_period()),
            whole(self.u_range, self.basis.u_period()),
        ];
        self.sides()
            .into_iter()
            .enumerate()
            .filter(move |(index, _)| !seams[index / 2])
            .map(|(index, side)| (side, index % 2 == 0))
    }

    /// The representative of `(u, v)`, a point of the basis, in the
    /// ranges: each parameter as [`in_range`] keeps it, a periodic one
    /// shifted by whole periods and one within `tol.confusion` in space
    /// past an end snapped to it. `None` when the point lies outside.
    pub(crate) fn representative(&self, uv: (f64, f64), tol: Tolerance) -> Option<(f64, f64)> {
        self.representative_or_distance(uv, tol).ok()
    }

    /// The [`representative`](Self::representative) of `(u, v)` in the
    /// ranges, or, for a point outside, how far past them it lies: in space
    /// along the parameter it is farther past, a periodic one measured to
    /// the nearer end.
    pub(crate) fn representative_or_distance(
        &self,
        (u, v): (f64, f64),
        tol: Tolerance,
    ) -> Result<(f64, f64), f64> {
        let speeds = OnceCell::new();
        let speed = |axis: usize| {
            speeds.get_or_init(|| {
                let (_, derivatives) = self.basis.first_derivatives(u, v);
                derivatives.map(|derivative| derivative.magnitude())
            })[axis]
        };
        let (u_period, v_period) = (self.basis.u_period(), self.basis.v_period());
        let inside = in_range(u, self.u_range, u_period, |_end| speed(0), tol).and_then(|u| {
            Some((
                u,
                in_range(v, self.v_range, v_period, |_end| speed(1), tol)?,
            ))
        });
        inside.ok_or_else(|| {
            let past_u = past_range(u, self.u_range, u_period) * speed(0);
            let past_v = past_range(v, self.v_range, v_period) * speed(1);
            past_u.max(past_v)
        })
    }

    /// Whether the basis point at `(u, v)` lies in the ranges, within
    /// `tol.confusion` in space past an end, a periodic parameter compared
    /// modulo its period.
    pub(crate) fn holds(&self, uv: (f64, f64), tol: Tolerance) -> bool {
        self.representative(uv, tol).is_some()
    }

    /// Whether `point`, a point of the basis, lies in the ranges.
    pub(crate) fn holds_point(&self, point: Point, tol: Tolerance) -> bool {
        self.holds(self.basis.parameters_of(point, tol), tol)
    }
}

#[cfg(test)]
mod tests;
