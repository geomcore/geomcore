//! The Python class `geomcore.OffsetSurface`, wrapping
//! `geomcore::OffsetSurface`.

use crate::arguments::surface_classes;
use crate::method_sets::*;
use geomcore::OffsetSurface;

/// A basis surface moved by a signed distance along its unit normal, at
/// the basis's parameters: `point_at(u, v)` is
/// `basis.point_at(u, v) + distance * basis.normal(u, v)`. What `offset`
/// returns for a B-spline, Bézier, extrusion or revolution surface, whose
/// offset is none of the other classes.
///
/// The bounds, periods and closedness are the basis's; derivatives go up
/// to the second order. Where the distance reaches a radius of curvature
/// of the basis on the side it moves to, the offset folds: evaluation goes
/// on through it, but `project_point` there gives NaN parameters, point
/// and distance rather than a point that is not the closest. The
/// isoparametric curves raise `SurfaceIsoError`: none of the curve
/// classes holds them. Intersections run the numeric search.
#[pyclass(name = "OffsetSurface", module = "geomcore", eq)]
#[derive(Clone, PartialEq)]
pub(crate) struct PyOffsetSurface(pub(crate) OffsetSurface);

shape_methods! {
    PyOffsetSurface: [parametric_surface, surface];

    fn __reduce__<'py>(slf: &pyo3::Bound<'py, Self>) -> pyo3::PyResult<pyo3::Bound<'py, pyo3::types::PyTuple>> {
        let this = slf.borrow();
        let basis = this.basis(slf.py())?;
        crate::pickling::reduce(slf.as_any(), None, (basis, this.distance()))
    }

    fn __repr__(slf: &pyo3::Bound<'_, Self>) -> PyResult<String> {
        let (this, py) = (slf.borrow(), slf.py());
        crate::pickling::paste_back_repr!(
            slf,
            "basis" => this.basis(py)?,
            "distance" => this.distance(),
        )
    }

    #[new]
    /// Build the offset of `basis`, any surface, at the signed
    /// `distance` along its normal. An `OffsetSurface` basis is unwrapped,
    /// the distances added; a `TrimmedSurface` is refused, offset its
    /// basis instead. Raises `ConstructionError` for a non-finite
    /// distance.
    fn py_new(basis: &Bound<'_, PyAny>, distance: f64) -> PyResult<Self> {
        let basis = surface_classes::extract(basis)?;
        Ok(PyOffsetSurface(
            OffsetSurface::new(basis, distance).map_err(python_error)?,
        ))
    }

    /// The basis surface, never itself an `OffsetSurface`.
    fn basis(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        surface_classes::to_py(py, self.0.basis().clone())
    }

    /// The signed distance along the basis's normal.
    fn distance(&self) -> f64 {
        self.0.distance()
    }
}
