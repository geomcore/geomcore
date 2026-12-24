//! The method sets the curve and surface classes share, written once.
//!
//! A class writes its `#[pymethods]` block through [`shape_methods!`],
//! naming the sets it takes and listing only its own methods:
//!
//! ```ignore
//! shape_methods! {
//!     PyLine: [curve];
//!
//!     /// The unit direction of the line.
//!     fn direction(&self) -> PyVector {
//!         PyVector(self.0.direction())
//!     }
//! }
//! ```
//!
//! Each set is the Python face of a core trait or of an inherent method
//! every shape of a family has, so a class gets a method exactly when its
//! core type has it:
//!
//! | Set | Core | Classes |
//! |---|---|---|
//! | `curve`, `curve_2d` | `ParametricCurve(2D)`, `PointExtrema(2D)`, `ReversibleCurve`, `HasBoundingBox(2D)`, `Intersect`, `Transformable`, the extrema with a curve of the same tier, and in 3D with a surface | every curve |
//! | `bounded_curve`, `bounded_curve_2d` | `BoundedCurve(2D)`, `Discretize(2D)` | the bounded curves |
//! | `sided_evaluation`, `sided_evaluation_2d` | the `*_sided` evaluations | B-spline and Bézier curves |
//! | `parametric_surface` | `ParametricSurface` (with the UV curve mappings), `HasBoundingBox`, the extrema with a point (B-spline and Bézier surfaces only), a curve or a surface | every surface and `TrimmedSurface` |
//! | `surface` | `ReversibleSurface`, `Transformable`, `Intersect` with any curve or surface, isoparametric curves, `trimmed` | every surface; `TrimmedSurface` writes its own `transformed`, `trimmed` and `intersect`, which map or clip its ranges |
//! | `sided_surface_evaluation` | the `*_sided` evaluations | B-spline and Bézier surfaces |
//!
//! PyO3 takes one `#[pymethods]` block per class (without its
//! `multiple-pymethods` feature), so a set cannot be a block of its own:
//! [`shape_methods!`] passes the methods gathered so far to each set in
//! turn, and the last one emits the block. The sets name the types
//! re-exported below, so a class file imports `crate::method_sets::*`.
//!
//! The stubs mirror each set as a stub-only class (`_CurveMethods`,
//! `_SurfaceMethods`, ...) in `geomcore/__init__.pyi`, which the class
//! stubs inherit (ADR 0029). A method added to a set goes into that class
//! too, with the same docstring.

pub(crate) use crate::arguments::{curve_2d_classes, curve_classes};
pub(crate) use crate::arrays;
pub(crate) use crate::bounding_box::{PyBoundingBox, PyBoundingBox2D};
pub(crate) use crate::discretization::{PyDiscretization, PyDiscretization2D};
pub(crate) use crate::errors::python_error;
pub(crate) use crate::results::{
    PyCurveProjection, PyCurveProjection2D, PySurfaceCurvatures, PySurfaceProjection,
};
pub(crate) use crate::values::{
    PyPoint, PyPoint2D, PySide, PyTransform, PyTransform2D, PyVector, PyVector2D, ToleranceArgument,
};
pub(crate) use crate::{ContinuityNumber, check_curve_order, check_surface_order, tolerance};
pub(crate) use geomcore::Curve;
pub(crate) use geomcore::prelude::*;
use geomcore::{
    BSplineSurface, BezierSurface, Cone, Cylinder, ExtrusionSurface, Plane, Point,
    RevolutionSurface, Sphere, SurfaceProjection, Tolerance, Torus, TrimmedSurface,
};
pub(crate) use pyo3::prelude::*;

/// The `#[pymethods]` block of `$class`: its own methods, then the
/// methods of each set named in brackets.
macro_rules! shape_methods {
    ($class:ident: [$($set:ident),* $(,)?]; $($own:tt)*) => {
        $crate::method_sets::shape_methods! { @next $class [$($set)*] { $($own)* } }
    };
    (@next $class:ident [$set:ident $($rest:ident)*] $methods:tt) => {
        $crate::method_sets::$set! { $class [$($rest)*] $methods }
    };
    (@next $class:ident [] { $($methods:tt)* }) => {
        #[pymethods]
        impl $class {
            $($methods)*
        }
    };
}
pub(crate) use shape_methods;

/// The methods of every 3D curve.
macro_rules! curve {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::curve_methods! {
            [PyPoint, PyVector, PyBoundingBox, PyCurveProjection]
            $class $sets {
                $($methods)*

                /// The image of the curve under `transform`, parametrized by
                /// the image of its parametrization: a line's or parabola's
                /// parameter, a length, scales with the transform. Raises
                /// `ConstructionError` when the transform collapses the
                /// curve (a zero scale) or overflows.
                #[pyo3(signature = (transform,))]
                fn transformed(&self, transform: &PyTransform) -> PyResult<Self> {
                    Ok(Self(self.0.transformed(transform.0).map_err(python_error)?))
                }

                /// The extrema of the distance to `other`, a point, a curve or
                /// a surface.
                ///
                /// From a point: the local minima of its distance to the
                /// curve, an end of a bounded curve among them where the
                /// distance grows from it into the curve, as `CurveProjection`
                /// objects ordered by ascending distance.
                ///
                /// From a curve or `TrimmedCurve`: a `CurveCurveExtrema`; from
                /// a surface or `TrimmedSurface`: a `CurveSurfaceExtrema`. Each
                /// holds the local minima of the distance between the two,
                /// closest first, with whether the search proved there is no
                /// other. Parallel lines, concentric circles and other
                /// continuous families of equal minima report the distance
                /// once, with a representative pair; a curve that meets a
                /// surface reports each crossing at distance zero. The result
                /// holds this curve as `first` and `other` as `second`. Other
                /// Python threads run during the search. Raises `TypeError`
                /// for anything else, a 2D curve included.
                #[pyo3(signature = (other, tol = None))]
                fn extrema(
                    slf: &Bound<'_, Self>,
                    other: &Bound<'_, PyAny>,
                    tol: Option<ToleranceArgument>,
                ) -> PyResult<Py<PyAny>> {
                    let py = slf.py();
                    let tol = tolerance(tol);
                    if let Ok(PyPoint(point)) = other.extract::<PyPoint>() {
                        let projections: Vec<PyCurveProjection> = slf
                            .borrow()
                            .0
                            .extrema(point, tol)
                            .into_iter()
                            .map(|projection| PyCurveProjection::new(projection, slf, point))
                            .collect();
                        return Ok(projections.into_pyobject(py)?.into_any().unbind());
                    }
                    $crate::intersect::extrema(slf.as_any(), other, tol, $crate::intersect::EXTREMA_TAKES)
                }

                /// The minimum distance to `other`, a curve or a surface: the
                /// closest of `extrema(other)`, a `CurveCurveExtremum` or
                /// `CurveSurfaceExtremum` with the two points where it is
                /// reached, or `None` when there is no minimum. Whether the
                /// search proved it the global one is the `completeness` of
                /// `extrema(other)`. Raises `TypeError` for anything else.
                #[pyo3(signature = (other, tol = None))]
                fn minimum_distance(
                    slf: &Bound<'_, Self>,
                    other: &Bound<'_, PyAny>,
                    tol: Option<ToleranceArgument>,
                ) -> PyResult<Py<PyAny>> {
                    $crate::method_sets::closest_of($crate::intersect::extrema(
                        slf.as_any(),
                        other,
                        tolerance(tol),
                        $crate::intersect::MINIMUM_DISTANCE_TAKES,
                    )?, slf.py())
                }
            }
        }
    };
}
pub(crate) use curve;

/// The methods of every 2D curve.
macro_rules! curve_2d {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::curve_methods! {
            [PyPoint2D, PyVector2D, PyBoundingBox2D, PyCurveProjection2D]
            $class $sets {
                $($methods)*

                /// The image of the curve under `transform`, parametrized by
                /// the image of its parametrization: a line's or parabola's
                /// parameter, a length, scales with the transform. Raises
                /// `ConstructionError` when the transform collapses the
                /// curve (a zero scale) or overflows.
                #[pyo3(signature = (transform,))]
                fn transformed(&self, transform: &PyTransform2D) -> PyResult<Self> {
                    Ok(Self(self.0.transformed(transform.0).map_err(python_error)?))
                }

                /// The offset of the curve at the signed `distance`: every
                /// point moved along the curve's left normal, the tangent
                /// turned a quarter counterclockwise, so a positive distance
                /// goes to the side a positive curvature turns toward. A line
                /// offsets exactly to a `Line2D` and a circle to a
                /// `Circle2D`; every other curve to one `BSplineCurve2D`
                /// within `max_deviation` of the true offset at the same
                /// parameter, its deviation sampled. A `TrimmedCurve2D`
                /// offsets to a `TrimmedCurve2D` over the same range. Where
                /// the distance passes the radius of curvature, the offset
                /// has cusps and loops, which are kept; the result reports
                /// the cusps' parameters. Raises `CurveOffset2DError` for a
                /// distance that is not finite, a `max_deviation` that is not
                /// positive and finite, a whole parabola or hyperbola (offset
                /// a trimmed piece), a circle whose offset radius would not
                /// be positive, a curve that stops or turns a corner, or a
                /// deviation not reached. `tol` is `Tolerance.default()` when
                /// omitted.
                #[pyo3(signature = (distance, max_deviation, tol = None))]
                fn offset(
                    &self,
                    distance: f64,
                    max_deviation: f64,
                    tol: Option<ToleranceArgument>,
                ) -> PyResult<$crate::approximation::PyCurveOffset2D> {
                    use $crate::approximation::IntoPyCurveOffset2D;
                    let offset = self
                        .0
                        .offset(distance, max_deviation, tolerance(tol))
                        .map_err(python_error)?;
                    Ok(offset.into_py_offset())
                }

                /// The extrema of the distance to `other`, a point or a 2D
                /// curve.
                ///
                /// From a point, a `Point2D` or a sequence of its two
                /// coordinates: the local minima of its distance to the
                /// curve, an end of a bounded curve among them where the
                /// distance grows from it into the curve, as
                /// `CurveProjection2D` objects ordered by ascending distance.
                ///
                /// From a 2D curve or `TrimmedCurve2D`: a `CurveCurveExtrema2D`
                /// of the local minima of the distance between the two curves,
                /// closest first, with whether the search proved there is no
                /// other. Parallel lines, concentric circles and other
                /// continuous families of equal minima report the distance
                /// once, with a representative pair. The result holds this
                /// curve as `first` and `other` as `second`. Other Python
                /// threads run during the search. Raises `TypeError` for
                /// anything else, a 3D curve included.
                #[pyo3(signature = (other, tol = None))]
                fn extrema(
                    slf: &Bound<'_, Self>,
                    other: &Bound<'_, PyAny>,
                    tol: Option<ToleranceArgument>,
                ) -> PyResult<Py<PyAny>> {
                    let py = slf.py();
                    let tol = tolerance(tol);
                    if let Ok(PyPoint2D(point)) = other.extract::<PyPoint2D>() {
                        let projections: Vec<PyCurveProjection2D> = slf
                            .borrow()
                            .0
                            .extrema(point, tol)
                            .into_iter()
                            .map(|projection| PyCurveProjection2D::new(projection, slf, point))
                            .collect();
                        return Ok(projections.into_pyobject(py)?.into_any().unbind());
                    }
                    $crate::intersect::extrema_2d(slf.as_any(), other, tol, $crate::intersect::EXTREMA_2D_TAKES)
                }

                /// The minimum distance to `other`, a 2D curve: the closest of
                /// `extrema(other)`, a `CurveCurveExtremum2D` with the two
                /// points where it is reached, or `None` when there is no
                /// minimum. Whether the search proved it the global one is the
                /// `completeness` of `extrema(other)`. Raises `TypeError` for
                /// anything else.
                #[pyo3(signature = (other, tol = None))]
                fn minimum_distance(
                    slf: &Bound<'_, Self>,
                    other: &Bound<'_, PyAny>,
                    tol: Option<ToleranceArgument>,
                ) -> PyResult<Py<PyAny>> {
                    $crate::method_sets::closest_of($crate::intersect::extrema_2d(
                        slf.as_any(),
                        other,
                        tolerance(tol),
                        $crate::intersect::MINIMUM_DISTANCE_2D_TAKES,
                    )?, slf.py())
                }
            }
        }
    };
}
pub(crate) use curve_2d;

/// The curve methods in either dimension, from its point, vector,
/// bounding box and projection classes.
macro_rules! curve_methods {
    (
        [$point:ident, $vector:ident, $bounding_box:ident, $projection:ident]
        $class:ident $sets:tt { $($methods:tt)* }
    ) => {
        $crate::method_sets::shape_methods! { @next $class $sets {
            $($methods)*

            /// Evaluate the point at parameter `u`.
            ///
            /// Every `u` evaluates. Past the bounds, a line, conic or
            /// periodic curve continues along its own equation, and a
            /// trimmed curve evaluates its basis curve. A non-periodic
            /// B-spline or Bézier curve clamps `u` to the nearer bound, so
            /// the point and every derivative are those at the bound. An
            /// operation that builds from a parameter, such as a B-spline's
            /// `split_at`, raises on one outside the bounds instead.
            fn point_at(
                &self,
                #[pyo3(from_py_with = $crate::arrays::number_or_points_at_array)] u: f64,
            ) -> $point {
                $point(self.0.point_at(u))
            }

            /// Evaluate many parameters at once. Other Python threads run
            /// meanwhile.
            fn points_at(&self, py: Python<'_>, us: Vec<f64>) -> Vec<$point> {
                let points = py.detach(|| self.0.points_at(&us));
                points.into_iter().map($point).collect()
            }

            /// The points at each parameter of the array-like `us`, as a
            /// numpy array with one row of coordinates per parameter.
            fn points_at_array<'py>(
                &self,
                py: Python<'py>,
                us: &Bound<'py, PyAny>,
            ) -> PyResult<Bound<'py, PyAny>> {
                let us = arrays::read_floats(us, "us")?;
                let points = py.detach(|| self.0.points_at(&us));
                arrays::point_array(py, points.into_iter())
            }

            /// Evaluate the derivative of the given order (1 to 1000) at `u`.
            fn derivative(&self, u: f64, order: u32) -> PyResult<$vector> {
                check_curve_order(order)?;
                Ok($vector(self.0.derivative(u, order)))
            }

            /// The point and the first derivative at parameter `u`.
            fn first_derivatives(&self, u: f64) -> ($point, $vector) {
                let (point, first) = self.0.first_derivatives(u);
                ($point(point), $vector(first))
            }

            /// The point and the first two derivatives at parameter `u`.
            fn second_derivatives(&self, u: f64) -> ($point, $vector, $vector) {
                let (point, first, second) = self.0.second_derivatives(u);
                ($point(point), $vector(first), $vector(second))
            }

            /// Unit tangent at parameter `u` (`Tolerance.default()` when
            /// omitted), or `None` where the speed vanishes, as at a cusp.
            /// The speed counts as zero when the distance it would cover
            /// across the parameter range is within `tol.confusion`, so
            /// rescaling the parameter does not change the answer.
            #[pyo3(signature = (u, tol = None))]
            fn tangent(&self, u: f64, tol: Option<ToleranceArgument>) -> Option<$vector> {
                self.0.tangent(u, tolerance(tol)).map(|tangent| $vector(tangent.vector()))
            }

            /// Curvature at parameter `u`: the turn rate of the unit tangent
            /// per unit arc length, zero on a straight run. `None` where the
            /// speed vanishes, by the test of `tangent`.
            #[pyo3(signature = (u, tol = None))]
            fn curvature(&self, u: f64, tol: Option<ToleranceArgument>) -> Option<f64> {
                self.0.curvature(u, tolerance(tol))
            }

            /// Centre of the osculating circle at parameter `u`, or `None`
            /// where the speed vanishes or the curve runs straight (the
            /// centre is then at infinity).
            #[pyo3(signature = (u, tol = None))]
            fn curvature_center(&self, u: f64, tol: Option<ToleranceArgument>) -> Option<$point> {
                self.0.curvature_center(u, tolerance(tol)).map($point)
            }

            /// The (first, last) parameter bounds.
            fn bounds(&self) -> (f64, f64) {
                self.0.bounds()
            }

            /// The period of the parameter, or `None` when the curve is not
            /// periodic.
            fn period(&self) -> Option<f64> {
                self.0.period()
            }

            /// Whether the curve is periodic.
            fn is_periodic(&self) -> bool {
                self.0.is_periodic()
            }

            /// Whether travelling along the curve returns to its start
            /// (`Tolerance.default()` when omitted). A periodic curve is
            /// closed; a clamped B-spline whose ends coincide is closed
            /// without being periodic.
            #[pyo3(signature = (tol = None))]
            fn is_closed(&self, tol: Option<ToleranceArgument>) -> bool {
                self.0.is_closed(tolerance(tol))
            }

            /// Continuity order `n` of `C^n` at parameter `u` as an `int`,
            /// or `math.inf` where no knot constrains the curve. A B-spline
            /// reports `degree - multiplicity` at a knot (within
            /// `tol.parametric`); the ends of a non-periodic curve report
            /// smooth, and a periodic curve's seam counts as a knot. Use
            /// the `*_sided` evaluations of a B-spline to evaluate each
            /// side of a knot reporting a low order.
            #[pyo3(signature = (u, tol = None))]
            fn continuity(&self, u: f64, tol: Option<ToleranceArgument>) -> ContinuityNumber {
                ContinuityNumber(self.0.continuity(u, tolerance(tol)))
            }

            /// The lowest `continuity` anywhere inside the bounds, ends
            /// excluded (`math.inf` when smooth everywhere).
            fn min_continuity(&self) -> ContinuityNumber {
                ContinuityNumber(self.0.min_continuity())
            }

            /// Projects `point` onto the curve: the closest point, as a
            /// projection object.
            ///
            /// A distance within `tol.confusion` (`1e-7` by default) snaps
            /// to `0.0`, so projection agrees with `contains`; pass a
            /// smaller `Tolerance` to read a smaller distance.
            #[pyo3(signature = (point, tol = None))]
            fn project_point(
                slf: &Bound<'_, Self>,
                #[pyo3(from_py_with = $crate::arrays::point_or_project_points_array::<$point>)]
                point: $point,
                tol: Option<ToleranceArgument>,
            ) -> $projection {
                let projection = slf.borrow().0.project_point(point.0, tolerance(tol));
                $projection::new(projection, slf, point.0)
            }

            /// Projects each point in `points` onto the curve, returning a
            /// projection object per point. Other Python threads run
            /// meanwhile.
            #[pyo3(signature = (points, tol = None))]
            fn project_points(
                slf: &Bound<'_, Self>,
                points: $crate::arrays::Points<<$point as $crate::arrays::PointClass>::Point>,
                tol: Option<ToleranceArgument>,
            ) -> Vec<$projection> {
                let points = points.0;
                let tol = tolerance(tol);
                let shape = slf.borrow();
                let curve = &shape.0;
                let projections = slf.py().detach(|| curve.project_points(&points, tol));
                drop(shape);
                projections
                    .into_iter()
                    .zip(points)
                    .map(|(projection, point)| $projection::new(projection, slf, point))
                    .collect()
            }

            /// Projects each row of the array-like `points` onto the curve,
            /// returning numpy arrays `(parameters, points, distances)`:
            /// the parameter, the closest point and its distance per row.
            #[pyo3(signature = (points, tol = None))]
            fn project_points_array<'py>(
                &self,
                py: Python<'py>,
                points: &Bound<'py, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyAny>, Bound<'py, PyAny>)> {
                let points = arrays::read_points(points, "points")?;
                let tol = tolerance(tol);
                let projections = py.detach(|| self.0.project_points(&points, tol));
                let count = projections.len();
                let parameters: Vec<f64> = projections.iter().map(|p| p.parameter).collect();
                let distances: Vec<f64> = projections.iter().map(|p| p.distance).collect();
                Ok((
                    arrays::array(py, &parameters, &[count])?,
                    arrays::point_array(py, projections.iter().map(|p| p.point))?,
                    arrays::array(py, &distances, &[count])?,
                ))
            }

            /// Returns whether `point` lies on the curve within `tol`
            /// (`Tolerance.default()` when omitted).
            #[pyo3(signature = (point, tol = None))]
            fn contains(&self, point: $point, tol: Option<ToleranceArgument>) -> bool {
                self.0.contains(point.0, tolerance(tol))
            }

            /// The parameter of `point`, a point on the curve, within `tol`
            /// (`Tolerance.default()` when omitted). Off the curve, a
            /// B-spline or Bézier curve gives the parameter of the closest
            /// point, and a line or conic that of its closed-form
            /// inversion.
            #[pyo3(signature = (point, tol = None))]
            fn parameter_of(&self, point: $point, tol: Option<ToleranceArgument>) -> f64 {
                self.0.parameter_of(point.0, tolerance(tol))
            }

            /// The same curve traversed the other way:
            /// `reversed().point_at(reversed_parameter(u))` is
            /// `point_at(u)`.
            fn reversed(&self) -> Self {
                Self(self.0.reversed())
            }

            /// Maps `u` onto the `reversed()` curve: the parameter of the
            /// same point there. It is `first + last - u` over bounded
            /// parameters (`2π - u` on a circle or ellipse), `-u` on a
            /// line, parabola or hyperbola, and a trimmed curve maps as
            /// its basis.
            fn reversed_parameter(&self, u: f64) -> f64 {
                self.0.reversed_parameter(u)
            }

            /// The axis-aligned box around the shape (`None` when unbounded).
            /// It touches an elementary shape; for a B-spline it is the box of the
            /// control points, which may be wider than the shape, as
            /// `tight_bounding_box` is not.
            fn bounding_box(&self) -> Option<$bounding_box> {
                self.0.bounding_box().map($bounding_box)
            }

            /// The axis-aligned box around the shape as tightly as
            /// `tol.confusion` (`None` when unbounded): it holds the shape, and each
            /// of its sides is within `tol.confusion` of a point of it. The same as
            /// `bounding_box` on an elementary shape; a B-spline's comes from halving
            /// its Bézier pieces, a revolution surface's from its profile's.
            /// `tol` is `Tolerance.default()` when omitted.
            #[pyo3(signature = (tol = None))]
            fn tight_bounding_box(&self, tol: Option<ToleranceArgument>) -> Option<$bounding_box> {
                self.0.tight_bounding_box(tolerance(tol)).map($bounding_box)
            }

            /// Intersects with any curve or surface, in either order.
            ///
            /// Returns a `CurveCurveIntersection`, `CurveCurveIntersection2D`,
            /// `CurveSurfaceIntersection` or `SurfaceSurfaceIntersection`, by
            /// pair family, holding this object as `first` and `other` as
            /// `second`. A pair with a closed form is solved exactly
            /// (`method` is `EXACT`), any other pair by a numeric search
            /// (`NUMERIC`), whose `completeness` tells whether it proved that
            /// nothing was missed. Raises `TypeError` for a 2D curve against
            /// a 3D curve or a surface, and for an object that is not a
            /// geomcore curve or surface. Other Python threads run meanwhile.
            #[pyo3(signature = (other, tol = None))]
            fn intersect(
                slf: &Bound<'_, Self>,
                other: &Bound<'_, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                $crate::intersect::intersect(slf.as_any(), other, tolerance(tol))
            }
        }}
    };
}
pub(crate) use curve_methods;

/// The methods of a bounded 3D curve: its ends, `discretize` and
/// `point_count`.
macro_rules! bounded_curve {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::bounded_curve_methods! {
            [
                PyPoint,
                PyDiscretization,
                $crate::discretization::discretize_3d,
                $crate::discretization::point_count_3d
            ]
            $class $sets { $($methods)* }
        }
    };
}
pub(crate) use bounded_curve;

/// The methods of a bounded 2D curve: its ends, `discretize` and
/// `point_count`.
macro_rules! bounded_curve_2d {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::bounded_curve_methods! {
            [
                PyPoint2D,
                PyDiscretization2D,
                $crate::discretization::discretize_2d,
                $crate::discretization::point_count_2d
            ]
            $class $sets { $($methods)* }
        }
    };
}
pub(crate) use bounded_curve_2d;

/// The bounded-curve methods in either dimension.
macro_rules! bounded_curve_methods {
    (
        [$point:ident, $discretization:ident, $discretize:path, $point_count:path]
        $class:ident $sets:tt { $($methods:tt)* }
    ) => {
        $crate::method_sets::shape_methods! { @next $class $sets {
            $($methods)*

            /// The point at the first bound: on a circle or an ellipse, the
            /// seam, where the end point is too.
            fn start_point(&self) -> $point {
                $point(self.0.start_point())
            }

            /// The point at the last bound.
            fn end_point(&self) -> $point {
                $point(self.0.end_point())
            }

            /// Discretize the curve into points joined by straight
            /// segments, each segment's chord deviation at most
            /// `max_chord_deviation` and, if given, its angle deviation at
            /// most `max_angle_deviation` (radians).
            #[pyo3(signature = (max_chord_deviation, max_angle_deviation = None))]
            fn discretize(
                &self,
                max_chord_deviation: f64,
                max_angle_deviation: Option<f64>,
            ) -> PyResult<$discretization> {
                $discretize(&self.0, max_chord_deviation, max_angle_deviation)
            }

            /// How many points `discretize` returns for the same arguments,
            /// without computing them.
            #[pyo3(signature = (max_chord_deviation, max_angle_deviation = None))]
            fn point_count(
                &self,
                max_chord_deviation: f64,
                max_angle_deviation: Option<f64>,
            ) -> PyResult<usize> {
                $point_count(&self.0, max_chord_deviation, max_angle_deviation)
            }
        }}
    };
}
pub(crate) use bounded_curve_methods;

/// The one-sided evaluations of a 3D B-spline or Bézier curve.
macro_rules! sided_evaluation {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::sided_evaluation_methods! {
            [PyPoint, PyVector] $class $sets { $($methods)* }
        }
    };
}
pub(crate) use sided_evaluation;

/// The one-sided evaluations of a 2D B-spline or Bézier curve.
macro_rules! sided_evaluation_2d {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::sided_evaluation_methods! {
            [PyPoint2D, PyVector2D] $class $sets { $($methods)* }
        }
    };
}
pub(crate) use sided_evaluation_2d;

/// The one-sided curve evaluations in either dimension.
macro_rules! sided_evaluation_methods {
    ([$point:ident, $vector:ident] $class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::shape_methods! { @next $class $sets {
            $($methods)*

            /// The point and the first derivative at parameter `u`, from
            /// one `side`: `Side.BELOW` takes the span ending at `u`,
            /// `Side.ABOVE` the span starting there. Both sides agree
            /// strictly inside a span, so everywhere on a Bézier curve.
            /// Plain evaluation takes the above side, except at the upper
            /// bound of a non-periodic curve. A periodic curve's seam is a
            /// knot like any other: at either bound, `BELOW` takes the last
            /// span of the period and `ABOVE` the first.
            fn first_derivatives_sided(&self, u: f64, side: PySide) -> ($point, $vector) {
                let (point, first) = self.0.first_derivatives_sided(u, side.into());
                ($point(point), $vector(first))
            }

            /// The point and the first two derivatives at parameter `u`,
            /// from one `side`, as `first_derivatives_sided`.
            fn second_derivatives_sided(&self, u: f64, side: PySide) -> ($point, $vector, $vector) {
                let (point, first, second) = self.0.second_derivatives_sided(u, side.into());
                ($point(point), $vector(first), $vector(second))
            }

            /// The derivative of the given order (>= 1) at parameter `u`,
            /// from one `side`, as `first_derivatives_sided`.
            fn derivative_sided(&self, u: f64, order: u32, side: PySide) -> PyResult<$vector> {
                check_curve_order(order)?;
                Ok($vector(self.0.derivative_sided(u, order, side.into())))
            }
        }}
    };
}
pub(crate) use sided_evaluation_methods;

/// The methods of every surface, a `TrimmedSurface` included: the Python
/// face of `ParametricSurface` (with the UV curve mappings) and
/// `HasBoundingBox`.
macro_rules! parametric_surface {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::shape_methods! { @next $class $sets {
            $($methods)*

            /// Evaluate the point at surface parameters (u, v).
            ///
            /// Every `(u, v)` evaluates. Past the bounds, an elementary
            /// surface continues along its own equation, and a swept surface
            /// along its sweep, with its profile evaluated as that curve is
            /// past its own bounds. A non-periodic direction of
            /// a B-spline or Bézier surface clamps its parameter to the
            /// nearer bound, so the point and every partial are those at the
            /// bound. An operation that builds from a parameter, such as
            /// `u_iso`, raises on one outside the bounds instead.
            fn point_at(
                &self,
                #[pyo3(from_py_with = $crate::arrays::number_or_points_at_array)] u: f64,
                #[pyo3(from_py_with = $crate::arrays::number_or_points_at_array)] v: f64,
            ) -> PyPoint {
                PyPoint(self.0.point_at(u, v))
            }

            /// Evaluate many (u, v) pairs at once. Other Python threads run
            /// meanwhile.
            fn points_at(&self, py: Python<'_>, uvs: $crate::arrays::Pairs) -> Vec<PyPoint> {
                let points = py.detach(|| self.0.points_at(&uvs.0));
                points.into_iter().map(PyPoint).collect()
            }

            /// The points at each `(u, v)` row of the `(N, 2)` array-like
            /// `uvs`, as an `(N, 3)` numpy array.
            fn points_at_array<'py>(
                &self,
                py: Python<'py>,
                uvs: &Bound<'py, PyAny>,
            ) -> PyResult<Bound<'py, PyAny>> {
                let uvs = arrays::read_pairs(uvs, "uvs")?;
                let points = py.detach(|| self.0.points_at(&uvs));
                arrays::point_array(py, points.into_iter())
            }

            /// Evaluate the partial derivative of order (du, dv), with
            /// 1 <= du+dv <= 1000, or <= 2 on a surface with an
            /// `OffsetSurface` in it.
            fn derivative(&self, u: f64, v: f64, du: u32, dv: u32) -> PyResult<PyVector> {
                check_surface_order(&self.0, du, dv)?;
                Ok(PyVector(self.0.derivative(u, v, du, dv)))
            }

            /// The point and the first partial derivatives `(du, dv)` at
            /// `(u, v)`.
            fn first_derivatives(&self, u: f64, v: f64) -> (PyPoint, (PyVector, PyVector)) {
                let (point, [du, dv]) = self.0.first_derivatives(u, v);
                (PyPoint(point), (PyVector(du), PyVector(dv)))
            }

            /// The point, the first partial derivatives `(du, dv)` and the
            /// second partial derivatives `(du du, du dv, dv dv)` at
            /// `(u, v)`.
            fn second_derivatives(
                &self,
                u: f64,
                v: f64,
            ) -> (PyPoint, (PyVector, PyVector), (PyVector, PyVector, PyVector)) {
                let (point, [du, dv], [duu, duv, dvv]) = self.0.second_derivatives(u, v);
                (
                    PyPoint(point),
                    (PyVector(du), PyVector(dv)),
                    (PyVector(duu), PyVector(duv), PyVector(dvv)),
                )
            }

            /// The (first, last) `u` parameter bounds.
            fn u_bounds(&self) -> (f64, f64) {
                self.0.u_bounds()
            }

            /// The (first, last) `v` parameter bounds.
            fn v_bounds(&self) -> (f64, f64) {
                self.0.v_bounds()
            }

            /// The period of the u parameter, or `None` when the surface is
            /// not periodic in u.
            fn u_period(&self) -> Option<f64> {
                self.0.u_period()
            }

            /// The period of the v parameter, or `None` when the surface is
            /// not periodic in v.
            fn v_period(&self) -> Option<f64> {
                self.0.v_period()
            }

            /// Whether the surface is periodic in u.
            fn is_u_periodic(&self) -> bool {
                self.0.is_u_periodic()
            }

            /// Whether the surface is periodic in v.
            fn is_v_periodic(&self) -> bool {
                self.0.is_v_periodic()
            }

            /// Whether travelling in `u` returns to its start: the boundary
            /// curves at the two `u` bounds coincide (`Tolerance.default()`
            /// when omitted). Periodic in `u` implies closed in `u`, not
            /// conversely.
            #[pyo3(signature = (tol = None))]
            fn is_u_closed(&self, tol: Option<ToleranceArgument>) -> bool {
                self.0.is_u_closed(tolerance(tol))
            }

            /// Whether travelling in `v` returns to its start, as
            /// `is_u_closed`.
            #[pyo3(signature = (tol = None))]
            fn is_v_closed(&self, tol: Option<ToleranceArgument>) -> bool {
                self.0.is_v_closed(tolerance(tol))
            }

            /// Continuity order `n` of `C^n` in `u` at parameter `u` as an
            /// `int`, or `math.inf` where smooth. A B-spline reports
            /// `u_degree - multiplicity` at a `u` knot (within
            /// `tol.parametric`); the ends of a non-periodic direction
            /// report smooth, and a periodic direction's seam counts as a
            /// knot. Use `BSplineSurface.first_derivatives_sided` and its siblings to
            /// evaluate each side of a knot reporting a low order.
            #[pyo3(signature = (u, tol = None))]
            fn continuity_u(&self, u: f64, tol: Option<ToleranceArgument>) -> ContinuityNumber {
                ContinuityNumber(self.0.continuity_u(u, tolerance(tol)))
            }

            /// Continuity order in `v` at parameter `v`, as `continuity_u`.
            #[pyo3(signature = (v, tol = None))]
            fn continuity_v(&self, v: f64, tol: Option<ToleranceArgument>) -> ContinuityNumber {
                ContinuityNumber(self.0.continuity_v(v, tolerance(tol)))
            }

            /// The lowest `continuity_u` anywhere inside the `u` range, ends
            /// excluded (`math.inf` when smooth everywhere).
            fn min_continuity_u(&self) -> ContinuityNumber {
                ContinuityNumber(self.0.min_continuity_u())
            }

            /// The lowest `continuity_v` anywhere inside the `v` range, ends
            /// excluded (`math.inf` when smooth everywhere).
            fn min_continuity_v(&self) -> ContinuityNumber {
                ContinuityNumber(self.0.min_continuity_v())
            }

            /// Unit normal at surface parameters `(u, v)`
            /// (`Tolerance.default()` when omitted): the direction of
            /// `du × dv`, the cross product of the `u` and `v` derivatives,
            /// so reversing either direction flips it. Singular points such
            /// as poles give their limiting normal; returns `None` at an
            /// apex, whose meridians each have their own, and where no
            /// normal can be recovered.
            #[pyo3(signature = (u, v, tol = None))]
            fn normal(
                &self,
                #[pyo3(from_py_with = $crate::arrays::number_or_normals_array)] u: f64,
                #[pyo3(from_py_with = $crate::arrays::number_or_normals_array)] v: f64,
                tol: Option<ToleranceArgument>,
            ) -> Option<PyVector> {
                self.0.normal(u, v, tolerance(tol)).map(|normal| PyVector(normal.vector()))
            }

            /// The unit normal at each `(u, v)` row of the `(N, 2)`
            /// array-like `uvs` (`Tolerance.default()` when omitted), as
            /// `normal` gives it, in an `(N, 3)` numpy array: a row of
            /// NaN where `normal` returns `None`. Other Python threads run
            /// meanwhile.
            #[pyo3(signature = (uvs, tol = None))]
            fn normals_array<'py>(
                &self,
                py: Python<'py>,
                uvs: &Bound<'py, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Bound<'py, PyAny>> {
                let uvs = arrays::read_pairs(uvs, "uvs")?;
                let tol = tolerance(tol);
                let undefined = geomcore::Vector::new(f64::NAN, f64::NAN, f64::NAN);
                let normals: Vec<geomcore::Vector> = py.detach(|| {
                    uvs.iter()
                        .map(|&(u, v)| self.0.normal(u, v, tol).map_or(undefined, geomcore::Direction::vector))
                        .collect()
                });
                arrays::point_array(py, normals.into_iter())
            }

            /// Principal curvatures with their directions, and the mean and
            /// Gaussian curvatures, at `(u, v)` (`Tolerance.default()` when
            /// omitted), as a `SurfaceCurvatures`. `None` where the unit
            /// normal degenerates, as at a sphere's pole or a cone's apex,
            /// or a derivative is not finite. Curvatures are measured along
            /// the unit normal: negative bends away from it.
            #[pyo3(signature = (u, v, tol = None))]
            fn curvatures(
                &self,
                #[pyo3(from_py_with = $crate::arrays::number_alone)] u: f64,
                #[pyo3(from_py_with = $crate::arrays::number_alone)] v: f64,
                tol: Option<ToleranceArgument>,
            ) -> Option<PySurfaceCurvatures> {
                self.0
                    .curvatures(u, v, tolerance(tol))
                    .map(PySurfaceCurvatures)
            }

            /// Projects `point` onto the surface: the closest point, as a
            /// `SurfaceProjection`.
            ///
            /// A distance within `tol.confusion` (`1e-7` by default) snaps
            /// to `0.0`, so projection agrees with `contains`; pass a
            /// smaller `Tolerance` to read a smaller distance.
            #[pyo3(signature = (point, tol = None))]
            fn project_point(
                slf: &Bound<'_, Self>,
                #[pyo3(from_py_with = $crate::arrays::point_or_project_points_array::<PyPoint>)]
                point: PyPoint,
                tol: Option<ToleranceArgument>,
            ) -> PySurfaceProjection {
                let tol = tolerance(tol);
                let projection = slf.borrow().0.project_point(point.0, tol);
                PySurfaceProjection::new(projection, slf, point.0, tol)
            }

            /// Projects each point in `points` onto the surface, returning a
            /// `SurfaceProjection` per point. Other Python threads run
            /// meanwhile.
            #[pyo3(signature = (points, tol = None))]
            fn project_points(
                slf: &Bound<'_, Self>,
                points: $crate::arrays::Points<geomcore::Point>,
                tol: Option<ToleranceArgument>,
            ) -> Vec<PySurfaceProjection> {
                let points = points.0;
                let tol = tolerance(tol);
                let shape = slf.borrow();
                let surface = &shape.0;
                let projections = slf.py().detach(|| surface.project_points(&points, tol));
                drop(shape);
                projections
                    .into_iter()
                    .zip(points)
                    .map(|(projection, point)| PySurfaceProjection::new(projection, slf, point, tol))
                    .collect()
            }

            /// Projects each row of the `(N, 3)` array-like `points` onto
            /// the surface, returning numpy arrays `(parameters, points,
            /// distances)`: the `(u, v)` row, the closest point and its
            /// distance per row.
            #[pyo3(signature = (points, tol = None))]
            fn project_points_array<'py>(
                &self,
                py: Python<'py>,
                points: &Bound<'py, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyAny>, Bound<'py, PyAny>)> {
                let points: Vec<geomcore::Point> = arrays::read_points(points, "points")?;
                let tol = tolerance(tol);
                let projections = py.detach(|| self.0.project_points(&points, tol));
                let count = projections.len();
                let parameters: Vec<f64> = projections.iter().flat_map(|p| [p.u, p.v]).collect();
                let distances: Vec<f64> = projections.iter().map(|p| p.distance).collect();
                Ok((
                    arrays::array(py, &parameters, &[count, 2])?,
                    arrays::point_array(py, projections.iter().map(|p| p.point))?,
                    arrays::array(py, &distances, &[count])?,
                ))
            }

            /// Returns whether `point` lies on the surface within `tol`
            /// (`Tolerance.default()` when omitted).
            #[pyo3(signature = (point, tol = None))]
            fn contains(&self, point: PyPoint, tol: Option<ToleranceArgument>) -> bool {
                self.0.contains(point.0, tolerance(tol))
            }

            /// The `(u, v)` parameters of `point`, a point on the surface,
            /// within `tol` (`Tolerance.default()` when omitted). Off the
            /// surface, a B-spline or Bézier surface gives the parameters of
            /// the closest point, and an elementary surface those of its
            /// closed-form inversion.
            #[pyo3(signature = (point, tol = None))]
            fn parameters_of(&self, point: PyPoint, tol: Option<ToleranceArgument>) -> (f64, f64) {
                self.0.parameters_of(point.0, tolerance(tol))
            }

            /// The axis-aligned box around the shape (`None` when unbounded).
            /// It touches an elementary shape; for a B-spline it is the box of the
            /// control points, which may be wider than the shape, as
            /// `tight_bounding_box` is not.
            fn bounding_box(&self) -> Option<PyBoundingBox> {
                self.0.bounding_box().map(PyBoundingBox)
            }

            /// The axis-aligned box around the shape as tightly as
            /// `tol.confusion` (`None` when unbounded): it holds the shape, and each
            /// of its sides is within `tol.confusion` of a point of it. The same as
            /// `bounding_box` on an elementary shape; a B-spline's comes from halving
            /// its Bézier pieces, a revolution surface's from its profile's.
            /// `tol` is `Tolerance.default()` when omitted.
            #[pyo3(signature = (tol = None))]
            fn tight_bounding_box(&self, tol: Option<ToleranceArgument>) -> Option<PyBoundingBox> {
                self.0.tight_bounding_box(tolerance(tol)).map(PyBoundingBox)
            }

            /// The exact 3D curve that `uv_curve`, a curve in this surface's (u, v)
            /// parameter space, traces on the surface, in the same parameter: its
            /// point at `t` is the surface's point at the UV curve's (u, v) at `t`.
            ///
            /// Closed forms: any curve on a plane, as the same kind of curve; any
            /// curve on the extrusion of a line, where the affine image keeps its
            /// kind in the same parameter; a line along u or v on any surface, as
            /// the iso curve run from the line's origin, as is a degree-1 B-spline
            /// or Bezier curve with two poles; and any other line, parabola,
            /// B-spline or Bezier curve on a B-spline or Bezier surface, or on the
            /// extrusion of a B-spline or Bezier profile, composed exactly into a
            /// B-spline. Raises `UvCurveTo3DError` for any other pair, when the
            /// line runs along an iso curve that is a point (a sphere's pole, a
            /// cone's apex), when the surface has no iso curve there, when a
            /// composed curve leaves the surface's domain, or when its degree would
            /// be above 25. `tol` is `Tolerance.default()` when omitted.
            ///
            /// A `TrimmedCurve2D` traces the `TrimmedCurve` over the same range
            /// of its basis's 3D curve. Raises `UvCurveTo3DError` when the piece
            /// leaves the surface's domain, and `TrimmedCurveConstructionError`
            /// when it wraps more than once around a periodic direction.
            #[pyo3(signature = (uv_curve, tol = None))]
            fn uv_curve_to_3d(
                &self,
                py: Python<'_>,
                uv_curve: &Bound<'_, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                $crate::surfaces::uv_curve::trace_uv_curve(py, &self.0, uv_curve, tolerance(tol))
            }

            /// The exact UV curve of `curve`, a 3D curve lying on this surface: the
            /// curve in the surface's (u, v) parameter space, in the same parameter,
            /// whose point at `t` is the (u, v) of the curve's point at `t`.
            ///
            /// Closed forms: any line, circle, ellipse, parabola, hyperbola, B-spline
            /// or Bezier curve on a plane, as the 2D curve of the same kind; a line
            /// along the axis of a cylinder or a generator of a cone, as a line along
            /// v; a circle about the axis of a cylinder or cone, a parallel of a
            /// sphere, or a poloidal or toroidal circle of a torus, as a line along u
            /// or v; and on an extrusion or revolution, a generator line, a parallel
            /// circle, or the profile translated or turned in its own parameter, as a
            /// line along u or v; and on a B-spline or Bezier surface, a curve along
            /// an iso-curve, its parameter affine in the free one, as a line along u
            /// or v, or a straight degree-1 B-spline when it runs at another speed.
            /// A `TrimmedCurve` maps to the `TrimmedCurve2D` of its
            /// basis's image over the same range, checked on the surface over that
            /// range: a line a little off a generator maps when the piece stays
            /// within `tol` of the surface. A sphere's meridian runs through
            /// both poles, where its u jumps, so only a `TrimmedCurve` of it from
            /// pole to pole at most maps, to a line along v. Raises
            /// `Curve3DToUvError` for any other pair, or when the curve does not
            /// lie on the surface within `tol` (`Tolerance.default()` when
            /// omitted).
            #[pyo3(signature = (curve, tol = None))]
            fn curve_3d_to_uv(
                &self,
                py: Python<'_>,
                curve: &Bound<'_, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                let tol = tolerance(tol);
                match $crate::arguments::extract_curve_arg(curve)? {
                    $crate::arguments::CurveArg::Whole(curve) => {
                        let uv_curve = self.0.curve_3d_to_uv(&curve, tol).map_err(python_error)?;
                        curve_2d_classes::to_py(py, uv_curve)
                    }
                    $crate::arguments::CurveArg::Trimmed(curve) => {
                        let uv_curve = self
                            .0
                            .trimmed_curve_3d_to_uv(&curve, tol)
                            .map_err(python_error)?;
                        let uv_curve = $crate::curves::PyTrimmedCurve2D(uv_curve);
                        Ok(Py::new(py, uv_curve)?.into_any())
                    }
                }
            }

            /// The UV curve of `curve` on this surface, within `max_deviation`
            /// at the same parameter, over the curve's bounds: one B-spline
            /// whose image `point_at(u, v)` at every `t` lies within
            /// `max_deviation` of `curve.point_at(t)`, continuous across the
            /// surface's seams.
            ///
            /// The UV curve is one non-rational, non-periodic `BSplineCurve2D`
            /// of degree 5 in the 3D curve's parameter, C2 except at a knot
            /// where the 3D curve is less smooth. Its deviation is the largest
            /// sampled distance between the surface's point at its point at `t`
            /// and `curve.point_at(t)`: each span is checked at nine points
            /// against half `max_deviation`, so it is never proven.
            ///
            /// The counterpart of `curve_3d_to_uv`, which gives the exact UV
            /// curve and refuses the pairs that have none, such as an ellipse
            /// on a cylinder or any curve on a spline surface, and the mirror
            /// of `uv_curve_to_3d_within`. `curve` is any 3D curve or
            /// `TrimmedCurve`; a line must be trimmed. Raises
            /// `Curve3DToUvApproximationError` when `max_deviation` is not a
            /// positive finite number, when the curve is unbounded or a point,
            /// when it is farther from the surface than half `max_deviation`,
            /// when it lingers at a sphere's pole or a cone's apex, or when the
            /// deviation is not reached. A curve that starts or ends at such a
            /// point, or within the confusion distance or an eighth of
            /// `max_deviation` of it, takes the limit of the UV curve from
            /// inside: a meridian keeps its own `u` up to the pole. Along a
            /// direction closed but not periodic, as around a clamped B-spline
            /// pipe, the UV curve is continuous across the seam as on a
            /// periodic surface: a curve across it leaves the domain by a part
            /// of one span. `tol` is `Tolerance.default()` when omitted. Other
            /// Python threads run during the approximation.
            #[pyo3(signature = (curve, max_deviation, tol = None))]
            fn curve_3d_to_uv_within(
                &self,
                py: Python<'_>,
                curve: &Bound<'_, PyAny>,
                max_deviation: f64,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<$crate::approximation::PyCurveApproximation2D> {
                let tol = tolerance(tol);
                let curve = $crate::arguments::extract_curve_arg(curve)?;
                let surface = &self.0;
                let approximation = py.detach(|| match &curve {
                    $crate::arguments::CurveArg::Whole(curve) => {
                        geomcore::curve_3d_to_uv_within(surface, curve, max_deviation, tol)
                    }
                    $crate::arguments::CurveArg::Trimmed(curve) => {
                        geomcore::curve_3d_to_uv_within(surface, curve, max_deviation, tol)
                    }
                });
                Ok($crate::approximation::PyCurveApproximation2D(
                    approximation.map_err(python_error)?,
                ))
            }

            /// The 3D curve that `uv_curve` traces on this surface, within
            /// `max_deviation` at the same parameter, over the UV curve's
            /// bounds: one B-spline whose point at every `t` lies within
            /// `max_deviation` of the surface's point at the UV curve's (u, v)
            /// at `t`.
            ///
            /// The 3D curve is one non-rational, non-periodic `BSplineCurve` in
            /// the UV curve's parameter. It is of degree 9 and C4 on an
            /// elementary surface along a UV curve with no knot, unless degree
            /// 5 takes no more poles, and of degree 5 and C2 wherever the UV
            /// curve is otherwise. Its deviation is a proven bound for a
            /// straight UV curve on a plane, cylinder, cone, sphere or torus;
            /// for every other pair it is sampled, each span checked at nine
            /// points against half `max_deviation`.
            ///
            /// The counterpart of `uv_curve_to_3d`, which gives the exact 3D
            /// curve and refuses the pairs that have none, such as a slanted
            /// line on a cylinder. `uv_curve` is any 2D curve or
            /// `TrimmedCurve2D`; a line must be trimmed. Raises
            /// `UvCurveTo3DApproximationError` when `max_deviation` is not a
            /// positive finite number, when the UV curve is unbounded, when the
            /// 3D curve collapses to a point, when the UV curve leaves the
            /// surface's domain, or when the deviation is not reached. `tol` is
            /// `Tolerance.default()` when omitted. Other Python threads run
            /// during the approximation.
            #[pyo3(signature = (uv_curve, max_deviation, tol = None))]
            fn uv_curve_to_3d_within(
                &self,
                py: Python<'_>,
                uv_curve: &Bound<'_, PyAny>,
                max_deviation: f64,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<$crate::approximation::PyCurveApproximation> {
                let tol = tolerance(tol);
                let surface = &self.0;
                let approximation = if let Ok(trimmed) = uv_curve.cast::<$crate::curves::PyTrimmedCurve2D>() {
                    let uv_curve = trimmed.borrow().0.clone();
                    py.detach(|| geomcore::uv_curve_to_3d_within(surface, &uv_curve, max_deviation, tol))
                } else {
                    let uv_curve = curve_2d_classes::extract(uv_curve)?;
                    py.detach(|| geomcore::uv_curve_to_3d_within(surface, &uv_curve, max_deviation, tol))
                };
                Ok($crate::approximation::PyCurveApproximation(
                    approximation.map_err(python_error)?,
                ))
            }

            /// The extrema of the distance to `other`, a point, a curve or
            /// a surface.
            ///
            /// From a point, on a B-spline or Bézier surface: the local
            /// minima of its distance to the surface, as `SurfaceProjection`
            /// objects ordered by ascending distance. Other surfaces raise
            /// `TypeError` for a point: `project_point` gives the nearest.
            ///
            /// From a curve or `TrimmedCurve`: a `CurveSurfaceExtrema`; from
            /// a surface or `TrimmedSurface`: a `SurfaceSurfaceExtrema`. Each
            /// holds the local minima of the distance between the two,
            /// closest first, with whether the search proved there is no
            /// other. Parallel planes, concentric spheres and other
            /// continuous families of equal minima report the distance once,
            /// with a representative pair; shapes that meet report a meeting
            /// point at distance zero. The result holds this surface as
            /// `first` and `other` as `second`. Other Python threads run
            /// during the search. Raises `TypeError` for anything else, a 2D
            /// curve included.
            #[pyo3(signature = (other, tol = None))]
            fn extrema(
                slf: &Bound<'_, Self>,
                other: &Bound<'_, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                let py = slf.py();
                let tol = tolerance(tol);
                if let Ok(PyPoint(point)) = other.extract::<PyPoint>() {
                    let Some(projections) =
                        $crate::method_sets::SurfacePointExtrema::point_extrema(&slf.borrow().0, point, tol)
                    else {
                        return Err(pyo3::exceptions::PyTypeError::new_err(format!(
                            "extrema from a point is on B-spline and Bézier surfaces, not {}; \
                             project_point gives the nearest point",
                            slf.get_type().name()?
                        )));
                    };
                    let projections: Vec<PySurfaceProjection> = projections
                        .into_iter()
                        .map(|projection| PySurfaceProjection::new(projection, slf, point, tol))
                        .collect();
                    return Ok(projections.into_pyobject(py)?.into_any().unbind());
                }
                $crate::intersect::extrema(slf.as_any(), other, tol, $crate::intersect::EXTREMA_TAKES)
            }

            /// The minimum distance to `other`, a curve or a surface: the
            /// closest of `extrema(other)`, a `CurveSurfaceExtremum` or
            /// `SurfaceSurfaceExtremum` with the two points where it is
            /// reached, or `None` when there is no minimum. Whether the
            /// search proved it the global one is the `completeness` of
            /// `extrema(other)`. Raises `TypeError` for anything else.
            #[pyo3(signature = (other, tol = None))]
            fn minimum_distance(
                slf: &Bound<'_, Self>,
                other: &Bound<'_, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                $crate::method_sets::closest_of(
                    $crate::intersect::extrema(
                        slf.as_any(),
                        other,
                        tolerance(tol),
                        $crate::intersect::MINIMUM_DISTANCE_TAKES,
                    )?,
                    slf.py(),
                )
            }
        }}
    };
}
pub(crate) use parametric_surface;

/// The methods of a whole surface: the isoparametric curves,
/// `ReversibleSurface`, `Transformable`, `trimmed`, and `Intersect` with
/// any curve or surface. A `TrimmedSurface` has no isoparametric curves
/// or reversals, and writes its own transform, `trimmed` and `intersect`,
/// which map or clip its ranges.
macro_rules! surface {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::shape_methods! { @next $class $sets {
            $($methods)*
            /// The `u` isoparametric curve at `u`, parametrized by `v` like
            /// the surface: `u_iso(u).point_at(t)` is `point_at(u, t)`.
            /// Raises `SurfaceIsoError` for a non-finite parameter or one
            /// outside a non-periodic direction (a periodic one wraps).
            fn u_iso(&self, py: Python<'_>, u: f64) -> PyResult<Py<PyAny>> {
                let curve = self.0.u_iso(u).map_err(python_error)?;
                curve_classes::to_py(py, Curve::from(curve))
            }

            /// The `v` isoparametric curve at `v`, parametrized by `u` like
            /// the surface, as `u_iso`.
            fn v_iso(&self, py: Python<'_>, v: f64) -> PyResult<Py<PyAny>> {
                let curve = self.0.v_iso(v).map_err(python_error)?;
                curve_classes::to_py(py, Curve::from(curve))
            }

            /// The offset at the signed `distance` along the unit normal,
            /// the direction of `Su × Sv`, at the same parameters:
            /// `offset(d).point_at(u, v)` is `point_at(u, v) + d *
            /// normal(u, v)`. A plane, cylinder, cone, sphere or torus
            /// offsets exactly to the same class (a radius changes by `±d`,
            /// a cone's apex moves along its axis); every other surface to
            /// an `OffsetSurface`, and the offset of an `OffsetSurface`
            /// adds the distances. Raises `SurfaceOffsetError` for a
            /// non-finite distance, and when a cylinder's, sphere's or
            /// torus's tube radius would end at or below `tol.confusion`.
            #[pyo3(signature = (distance, tol = None))]
            fn offset(
                &self,
                py: Python<'_>,
                distance: f64,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                let offset = self.0.offset(distance, tolerance(tol)).map_err(python_error)?;
                $crate::arguments::surface_classes::to_py(py, geomcore::Surface::from(offset))
            }

            /// The image of the surface under `transform`, parametrized by
            /// the image of its parametrization: a parameter that is a
            /// length scales with the transform. Raises
            /// `ConstructionError` when the transform collapses the surface
            /// (a zero scale) or overflows.
            #[pyo3(signature = (transform,))]
            fn transformed(&self, transform: &PyTransform) -> PyResult<Self> {
                Ok(Self(self.0.transformed(transform.0).map_err(python_error)?))
            }

            /// The same surface with the `u` direction reversed:
            /// `reversed_u().point_at(u_reversed_parameter(u), v)` is
            /// `point_at(u, v)`, and the normal there is flipped.
            fn reversed_u(&self) -> Self {
                Self(self.0.reversed_u())
            }

            /// The same surface with the `v` direction reversed, as
            /// `reversed_u`.
            fn reversed_v(&self) -> Self {
                Self(self.0.reversed_v())
            }

            /// Maps `u` onto the `reversed_u()` surface: the `u` parameter
            /// of the same point there.
            fn u_reversed_parameter(&self, u: f64) -> f64 {
                self.0.u_reversed_parameter(u)
            }

            /// Maps `v` onto the `reversed_v()` surface: the `v` parameter
            /// of the same point there.
            fn v_reversed_parameter(&self, v: f64) -> f64 {
                self.0.v_reversed_parameter(v)
            }

            /// The patch of the surface over the parameter ranges
            /// `u_range` and `v_range`, each `(first, last)`, as a
            /// `TrimmedSurface`. A periodic direction's range may cross the
            /// seam, up to one period. Raises
            /// `TrimmedSurfaceConstructionError` for non-finite ends, an
            /// empty range, a range outside a non-periodic direction's
            /// bounds, or one longer than a period.
            fn trimmed(
                &self,
                u_range: (f64, f64),
                v_range: (f64, f64),
            ) -> PyResult<$crate::surfaces::PyTrimmedSurface> {
                $crate::surfaces::trimmed_surface(self.0.clone(), u_range, v_range)
            }

            /// Intersects with any curve or surface, in either order.
            ///
            /// Returns a `CurveSurfaceIntersection` or
            /// `SurfaceSurfaceIntersection`, by pair family, holding this
            /// object as `first` and `other` as `second`. A pair with a
            /// closed form is solved exactly (`method` is `EXACT`), any
            /// other pair numerically (`NUMERIC`), whose `completeness`
            /// tells whether it proved that nothing was missed. Raises
            /// `TypeError` for a 2D curve, and for an object that is not a
            /// geomcore curve or surface. Other Python threads run
            /// meanwhile.
            #[pyo3(signature = (other, tol = None))]
            fn intersect(
                slf: &Bound<'_, Self>,
                other: &Bound<'_, PyAny>,
                tol: Option<ToleranceArgument>,
            ) -> PyResult<Py<PyAny>> {
                $crate::intersect::intersect(slf.as_any(), other, tolerance(tol))
            }
        }}
    };
}
pub(crate) use surface;

/// The one-sided evaluations of a B-spline or Bézier surface.
macro_rules! sided_surface_evaluation {
    ($class:ident $sets:tt { $($methods:tt)* }) => {
        $crate::method_sets::shape_methods! { @next $class $sets {
            $($methods)*

            /// The point and the first partial derivatives `(du, dv)` at
            /// `(u, v)`, each direction from its own side: `Side.BELOW`
            /// takes the span ending at the parameter, `Side.ABOVE` the span
            /// starting there. Both sides agree strictly inside a span, so
            /// everywhere on a Bézier surface. Plain evaluation takes the
            /// above side, except at the upper bound of a non-periodic
            /// direction. A periodic direction's seam is a knot like any
            /// other: at either bound, `BELOW` takes the last span of the
            /// period and `ABOVE` the first.
            fn first_derivatives_sided(
                &self,
                u: f64,
                v: f64,
                u_side: PySide,
                v_side: PySide,
            ) -> (PyPoint, (PyVector, PyVector)) {
                let (point, [du, dv]) = self.0.first_derivatives_sided(u, v, u_side.into(), v_side.into());
                (PyPoint(point), (PyVector(du), PyVector(dv)))
            }

            /// The point, the first partial derivatives `(du, dv)` and the
            /// second partial derivatives `(du du, du dv, dv dv)` at
            /// `(u, v)`, each direction from its own side, as
            /// `first_derivatives_sided`.
            fn second_derivatives_sided(
                &self,
                u: f64,
                v: f64,
                u_side: PySide,
                v_side: PySide,
            ) -> (PyPoint, (PyVector, PyVector), (PyVector, PyVector, PyVector)) {
                let (point, [du, dv], [duu, duv, dvv]) =
                    self.0.second_derivatives_sided(u, v, u_side.into(), v_side.into());
                (
                    PyPoint(point),
                    (PyVector(du), PyVector(dv)),
                    (PyVector(duu), PyVector(duv), PyVector(dvv)),
                )
            }

            /// The partial derivative of order `(du, dv)`, with
            /// `1 <= du + dv <= 2`, at `(u, v)`, each direction from its own
            /// side, as `first_derivatives_sided`.
            fn derivative_sided(
                &self,
                u: f64,
                v: f64,
                du: u32,
                dv: u32,
                u_side: PySide,
                v_side: PySide,
            ) -> PyResult<PyVector> {
                // The sided path stops at the second order.
                $crate::check_order_up_to(du, dv, 2)?;
                let (u_side, v_side) = (u_side.into(), v_side.into());
                Ok(PyVector(self.0.derivative_sided(u, v, du, dv, u_side, v_side)))
            }
        }}
    };
}
pub(crate) use sided_surface_evaluation;

/// The closest minimum of an extrema result, or `None`.
pub(crate) fn closest_of(extrema: Py<PyAny>, py: Python<'_>) -> PyResult<Py<PyAny>> {
    Ok(extrema.bind(py).call_method0("closest")?.unbind())
}

/// The local minima of the distance from a point to a surface, where the
/// core has them: on B-spline and Bézier surfaces (`None` elsewhere).
pub(crate) trait SurfacePointExtrema {
    fn point_extrema(&self, _point: Point, _tol: Tolerance) -> Option<Vec<SurfaceProjection>> {
        None
    }
}

impl SurfacePointExtrema for BSplineSurface {
    fn point_extrema(&self, point: Point, tol: Tolerance) -> Option<Vec<SurfaceProjection>> {
        Some(self.extrema(point, tol))
    }
}

impl SurfacePointExtrema for BezierSurface {
    fn point_extrema(&self, point: Point, tol: Tolerance) -> Option<Vec<SurfaceProjection>> {
        Some(self.extrema(point, tol))
    }
}

impl SurfacePointExtrema for Plane {}
impl SurfacePointExtrema for Cylinder {}
impl SurfacePointExtrema for Cone {}
impl SurfacePointExtrema for Sphere {}
impl SurfacePointExtrema for Torus {}
impl SurfacePointExtrema for ExtrusionSurface {}
impl SurfacePointExtrema for RevolutionSurface {}
impl SurfacePointExtrema for geomcore::OffsetSurface {}
impl SurfacePointExtrema for TrimmedSurface {}
