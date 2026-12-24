//! The Python class `geomcore.Circle2D`, wrapping `geomcore::Circle2D`.

use crate::curves::*;
use crate::method_sets::*;
use crate::values::PyFrame2D;
use geomcore::Circle2D;

/// A circle in a surface's 2D (u, v) parameter space.
#[pyclass(name = "Circle2D", module = "geomcore", eq)]
#[derive(Clone, PartialEq)]
pub(crate) struct PyCircle2D(pub(crate) Circle2D);

shape_methods! {
    PyCircle2D: [curve_2d, bounded_curve_2d];

    /// The placement frame of the circle.
    fn frame(&self) -> PyFrame2D {
        PyFrame2D(self.0.frame())
    }

    #[new]
    /// Build a 2D circle from its center and radius.
    fn py_new(center: PyPoint2D, radius: f64) -> PyResult<Self> {
        Ok(PyCircle2D(
            Circle2D::new(center.0, radius).map_err(python_error)?,
        ))
    }

    /// Build a 2D circle from its placement frame and radius: centered on
    /// the frame origin, starting along its x direction, and turning
    /// clockwise when the frame is indirect.
    #[staticmethod]
    fn from_frame(frame: PyFrame2D, radius: f64) -> PyResult<Self> {
        Ok(PyCircle2D(
            Circle2D::from_frame(frame.0, radius).map_err(python_error)?,
        ))
    }

    /// Build the circle through three non-collinear points; the curve starts
    /// at the first point and turns through the second to the third:
    /// counterclockwise when they turn left, clockwise otherwise.
    ///
    /// `tol` (`Tolerance.default()` when omitted) decides when the input is degenerate.
    #[staticmethod]
    #[pyo3(signature = (p1, p2, p3, tol = None))]
    fn from_three_points(p1: PyPoint2D, p2: PyPoint2D, p3: PyPoint2D, tol: Option<crate::values::ToleranceArgument>) -> PyResult<Self> {
        Ok(PyCircle2D(
            Circle2D::from_three_points(p1.0, p2.0, p3.0, crate::tolerance(tol)).map_err(python_error)?,
        ))
    }

    /// The least-squares circle of `points`, with its residuals: the
    /// algebraic circle, refined on the distance. It runs through the points
    /// in their order, clockwise when they turn clockwise, from the first
    /// one's direction at parameter 0.
    ///
    /// `points` is a list of points or an `(N, 2)` array-like, and `tol` is
    /// `Tolerance.default()` when omitted. Raises `FitError` below 3 points,
    /// or when every point lies within `tol.confusion` of their centroid or
    /// of their least-squares line.
    #[staticmethod]
    #[pyo3(signature = (points, tol = None))]
    fn fit(
        py: pyo3::Python<'_>,
        points: crate::arrays::Points<geomcore::Point2D>,
        tol: Option<crate::values::ToleranceArgument>,
    ) -> PyResult<crate::fit::PyCircleFit2D> {
        let tol = crate::tolerance(tol);
        Ok(crate::fit::PyCircleFit2D(
            py.detach(|| Circle2D::fit(&points.0, tol)).map_err(python_error)?,
        ))
    }

    /// The circle center.
    fn center(&self) -> PyPoint2D {
        PyPoint2D(self.0.center())
    }

    /// The circle radius.
    fn radius(&self) -> f64 {
        self.0.radius()
    }

    /// The length of the circle, its circumference (`2*PI*radius`).
    fn length(&self) -> f64 {
        self.0.length()
    }

    /// The area the circle encloses: its disk's (`PI*radius^2`).
    fn enclosed_area(&self) -> f64 {
        self.0.enclosed_area()
    }

    /// The eccentricity of a circle, 0: the limit of an ellipse whose
    /// radii meet.
    fn eccentricity(&self) -> f64 {
        self.0.eccentricity()
    }

    /// The two foci of a circle, both its center, as an ellipse with equal
    /// radii gives them.
    fn foci(&self) -> (PyPoint2D, PyPoint2D) {
        let [first, second] = self.0.foci();
        (PyPoint2D(first), PyPoint2D(second))
    }

    /// Whether the circle turns counterclockwise as its parameter grows:
    /// whether its frame is direct.
    fn is_counterclockwise(&self) -> bool {
        self.0.is_counterclockwise()
    }

    /// The circle as an exact rational B-spline of degree 2, periodic over
    /// `[0, 2*pi]`; its parameter agrees with the angle at the knots and
    /// the middle of each quarter turn. In between the same parameter
    /// gives a different point on each curve, so map a point across with
    /// `bspline.parameter_of(point)`.
    fn to_bspline(&self) -> PyBSplineCurve2D {
        PyBSplineCurve2D(self.0.to_bspline())
    }

    fn __reduce__<'py>(slf: &pyo3::Bound<'py, Self>) -> pyo3::PyResult<pyo3::Bound<'py, pyo3::types::PyTuple>> {
        let this = slf.borrow();
        crate::pickling::reduce(slf.as_any(), Some("from_frame"), (this.frame(), this.radius(),))
    }

    fn __repr__(slf: &pyo3::Bound<'_, Self>) -> PyResult<String> {
        let this = slf.borrow();
        crate::pickling::paste_back_repr!(
            slf,
            "center" => crate::values::PyPoint2D(this.0.center()),
            "radius" => this.0.radius(),
        )
    }
}
