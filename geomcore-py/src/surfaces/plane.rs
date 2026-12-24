//! The Python class `geomcore.Plane`, wrapping `geomcore::Plane`.

use crate::method_sets::*;
use crate::surfaces::*;
use crate::values::{PyAxis, PyFrame};
use geomcore::Plane;

/// An infinite plane, parametrized by in-plane coordinates (u, v). Its
/// normal is the `normal` it was built with.
#[pyclass(name = "Plane", module = "geomcore", eq)]
#[derive(Clone, PartialEq)]
pub(crate) struct PyPlane(pub(crate) Plane);

shape_methods! {
    PyPlane: [parametric_surface, surface];

    /// The placement frame of the plane.
    fn frame(&self) -> PyFrame {
        PyFrame(self.0.frame())
    }

    fn __reduce__<'py>(slf: &pyo3::Bound<'py, Self>) -> pyo3::PyResult<pyo3::Bound<'py, pyo3::types::PyTuple>> {
        let this = slf.borrow();
        crate::pickling::reduce(slf.as_any(), Some("from_frame"), (this.frame(),))
    }

    fn __repr__(slf: &pyo3::Bound<'_, Self>) -> PyResult<String> {
        let this = slf.borrow();
        crate::pickling::paste_back_repr!(
            slf,
            "point" => crate::values::PyPoint(this.0.frame().origin()),
            "normal" => crate::values::PyVector(this.0.axis().direction().vector()),
        )
    }

    #[new]
    /// Build a plane from a point and a normal direction.
    fn py_new(point: PyPoint, normal: PyVector) -> PyResult<Self> {
        Ok(PyPlane(
            Plane::new(point.0, normal.0).map_err(python_error)?,
        ))
    }

    /// Build a plane from a placement frame (normal = frame z direction).
    #[staticmethod]
    fn from_frame(frame: PyFrame) -> Self {
        PyPlane(Plane::from_frame(frame.0))
    }

    /// Build a plane through three non-collinear points.
    ///
    /// `tol` (`Tolerance.default()` when omitted) decides when the input is degenerate.
    #[staticmethod]
    #[pyo3(signature = (p1, p2, p3, tol = None))]
    fn from_three_points(p1: PyPoint, p2: PyPoint, p3: PyPoint, tol: Option<crate::values::ToleranceArgument>) -> PyResult<Self> {
        Ok(PyPlane(
            Plane::from_three_points(p1.0, p2.0, p3.0, crate::tolerance(tol)).map_err(python_error)?,
        ))
    }

    /// The least-squares plane of `points`, with its residuals: through
    /// their centroid, across their axis of least spread. Its normal is the
    /// one the points, in their order, turn counterclockwise about, and its
    /// x direction points towards the first point.
    ///
    /// `points` is a list of points or an `(N, 3)` array-like, and `tol` is
    /// `Tolerance.default()` when omitted. Raises `FitError` below 3 points,
    /// or when every point lies within `tol.confusion` of their centroid or
    /// of their least-squares line.
    #[staticmethod]
    #[pyo3(signature = (points, tol = None))]
    fn fit(
        py: pyo3::Python<'_>,
        points: crate::arrays::Points<geomcore::Point>,
        tol: Option<crate::values::ToleranceArgument>,
    ) -> PyResult<crate::fit::PyPlaneFit> {
        let tol = crate::tolerance(tol);
        Ok(crate::fit::PyPlaneFit(
            py.detach(|| Plane::fit(&points.0, tol)).map_err(python_error)?,
        ))
    }

    /// Build a plane from the equation `a*x + b*y + c*z + d = 0`.
    #[staticmethod]
    fn from_coefficients(a: f64, b: f64, c: f64, d: f64) -> PyResult<Self> {
        Ok(PyPlane(
            Plane::from_coefficients(a, b, c, d).map_err(python_error)?,
        ))
    }

    /// The normal axis of the plane: through the frame's origin, along
    /// the unit normal, which reverses with `reversed_u()` or
    /// `reversed_v()`. `normal(u, v)` gives the same direction at
    /// every point.
    fn axis(&self) -> PyAxis {
        PyAxis(self.0.axis())
    }

    /// The signed distance from the plane to `point`: positive on the side
    /// the normal points to, negative on the other.
    fn signed_distance(&self, point: PyPoint) -> f64 {
        self.0.signed_distance(point.0)
    }

    /// The patch `u_range × v_range` as an exact bilinear B-spline
    /// surface (raises `ValueError` for a bad range). It keeps the
    /// parameters: the same `(u, v)` gives the same point on both.
    fn to_bspline_patch(
        &self,
        u_range: (f64, f64),
        v_range: (f64, f64),
    ) -> PyResult<PyBSplineSurface> {
        Ok(PyBSplineSurface(
            self.0
                .to_bspline_patch(u_range, v_range)
                .map_err(python_error)?,
        ))
    }
}
