//! The Python class `geomcore.BSplineSurface`, wrapping `geomcore::BSplineSurface`.

use crate::arrays::PointGrid;
use crate::enums::PyPointParametrization;
use crate::method_sets::*;
use crate::surfaces::*;
use geomcore::BSplineSurface;

/// A tensor-product B-spline (optionally rational, optionally periodic) surface.
#[pyclass(name = "BSplineSurface", module = "geomcore", eq)]
#[derive(Clone, PartialEq)]
pub(crate) struct PyBSplineSurface(pub(crate) BSplineSurface);

shape_methods! {
    PyBSplineSurface: [parametric_surface, surface, sided_surface_evaluation];

    fn __reduce__<'py>(slf: &pyo3::Bound<'py, Self>) -> pyo3::PyResult<pyo3::Bound<'py, pyo3::types::PyTuple>> {
        let this = slf.borrow();
        let (u_degree, v_degree, poles) = (this.u_degree(), this.v_degree(), this.poles());
        let (u_knots, u_multiplicities) = (this.u_knots(), this.u_multiplicities());
        let (v_knots, v_multiplicities) = (this.v_knots(), this.v_multiplicities());
        let (u_periodic, v_periodic) = (this.is_u_periodic(), this.is_v_periodic());
        match this.weights() {
            Some(weights) => crate::pickling::reduce(
                slf.as_any(),
                Some("new_rational"),
                (
                    u_degree,
                    v_degree,
                    poles,
                    weights,
                    u_knots,
                    u_multiplicities,
                    v_knots,
                    v_multiplicities,
                    u_periodic,
                    v_periodic,
                ),
            ),
            None => crate::pickling::reduce(
                slf.as_any(),
                None,
                (
                    u_degree,
                    v_degree,
                    poles,
                    u_knots,
                    u_multiplicities,
                    v_knots,
                    v_multiplicities,
                    u_periodic,
                    v_periodic,
                ),
            ),
        }
    }

    fn __repr__(slf: &pyo3::Bound<'_, Self>) -> PyResult<String> {
        let this = slf.borrow();
        if this.0.is_rational() {
            return crate::pickling::paste_back_repr!(slf);
        }
        crate::pickling::paste_back_repr!(
            slf,
            "u_degree" => this.0.u_degree(),
            "v_degree" => this.0.v_degree(),
            "poles" => this.poles(),
            "u_knots" => this.u_knots(),
            "u_multiplicities" => this.u_multiplicities(),
            "v_knots" => this.v_knots(),
            "v_multiplicities" => this.v_multiplicities(),
            "u_periodic" => this.is_u_periodic(),
            "v_periodic" => this.is_v_periodic(),
        )
    }

    #[new]
    #[allow(clippy::too_many_arguments)]
    /// Build a non-rational B-spline surface from a rectangular pole grid.
    fn py_new(
        u_degree: usize,
        v_degree: usize,
        poles: PointGrid,
        u_knots: Vec<f64>,
        u_multiplicities: Vec<u32>,
        v_knots: Vec<f64>,
        v_multiplicities: Vec<u32>,
        u_periodic: bool,
        v_periodic: bool,
    ) -> PyResult<Self> {
        let poles = poles.0;
        Ok(PyBSplineSurface(
            BSplineSurface::new(
                u_degree,
                v_degree,
                poles,
                u_knots,
                u_multiplicities,
                v_knots,
                v_multiplicities,
                u_periodic,
                v_periodic,
            )
            .map_err(python_error)?,
        ))
    }

    /// Build a rational B-spline (NURBS) surface with a weight per pole.
    #[staticmethod]
    #[allow(clippy::too_many_arguments)]
    fn new_rational(
        u_degree: usize,
        v_degree: usize,
        poles: PointGrid,
        weights: Vec<Vec<f64>>,
        u_knots: Vec<f64>,
        u_multiplicities: Vec<u32>,
        v_knots: Vec<f64>,
        v_multiplicities: Vec<u32>,
        u_periodic: bool,
        v_periodic: bool,
    ) -> PyResult<Self> {
        let poles = poles.0;
        Ok(PyBSplineSurface(
            BSplineSurface::new_rational(
                u_degree,
                v_degree,
                poles,
                weights,
                u_knots,
                u_multiplicities,
                v_knots,
                v_multiplicities,
                u_periodic,
                v_periodic,
            )
            .map_err(python_error)?,
        ))
    }

    /// Polynomial degree in the u direction.
    fn u_degree(&self) -> usize {
        self.0.u_degree()
    }

    /// Polynomial degree in the v direction.
    fn v_degree(&self) -> usize {
        self.0.v_degree()
    }

    /// Whether the surface carries rational weights.
    fn is_rational(&self) -> bool {
        self.0.is_rational()
    }

    /// The number of poles in the `u` direction (rows of the net).
    fn u_pole_count(&self) -> usize {
        self.0.u_pole_count()
    }

    /// The number of poles in the `v` direction (columns of the net).
    fn v_pole_count(&self) -> usize {
        self.0.v_pole_count()
    }

    /// The control poles as `poles[i_u][i_v]`.
    fn poles(&self) -> Vec<Vec<PyPoint>> {
        let nv = self.0.v_pole_count();
        self.0
            .poles()
            .chunks(nv)
            .map(|row| row.iter().map(|p| PyPoint(*p)).collect())
            .collect()
    }

    /// The per-pole weights laid out as `poles`, or `None` when the
    /// surface is not rational.
    fn weights(&self) -> Option<Vec<Vec<f64>>> {
        let nv = self.0.v_pole_count();
        self.0
            .weights()
            .map(|flat| flat.chunks(nv).map(|row| row.to_vec()).collect::<Vec<_>>())
    }

    /// The distinct knots in the `u` direction.
    fn u_knots(&self) -> Vec<f64> {
        self.0.u_knots().to_vec()
    }

    /// The multiplicity of each `u` knot.
    fn u_multiplicities(&self) -> Vec<u32> {
        self.0.u_multiplicities().to_vec()
    }

    /// The distinct knots in the `v` direction.
    fn v_knots(&self) -> Vec<f64> {
        self.0.v_knots().to_vec()
    }

    /// The multiplicity of each `v` knot.
    fn v_multiplicities(&self) -> Vec<u32> {
        self.0.v_multiplicities().to_vec()
    }

    /// The flat knot vector in the `u` direction: each distinct knot
    /// repeated by its multiplicity.
    fn u_flat_knots(&self) -> Vec<f64> {
        self.0.u_flat_knots().to_vec()
    }

    /// The flat knot vector in the `v` direction: each distinct knot
    /// repeated by its multiplicity.
    fn v_flat_knots(&self) -> Vec<f64> {
        self.0.v_flat_knots().to_vec()
    }

    /// Build a surface from its flat knot vectors, the form textbooks
    /// use: each distinct knot repeated by its multiplicity, so a
    /// non-periodic direction of `n` poles takes `n + degree + 1` knots.
    /// `weights`, a grid laid out as `poles`, make it rational. The flat
    /// knots are as `u_flat_knots()` and `v_flat_knots()` give them.
    #[staticmethod]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (
        u_degree, v_degree, poles, u_flat_knots, v_flat_knots,
        weights = None, u_periodic = false, v_periodic = false,
    ))]
    fn from_flat_knots(
        u_degree: usize,
        v_degree: usize,
        poles: PointGrid,
        u_flat_knots: Vec<f64>,
        v_flat_knots: Vec<f64>,
        weights: Option<Vec<Vec<f64>>>,
        u_periodic: bool,
        v_periodic: bool,
    ) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            BSplineSurface::from_flat_knots(
                u_degree,
                v_degree,
                poles.0,
                u_flat_knots,
                v_flat_knots,
                weights,
                u_periodic,
                v_periodic,
            )
            .map_err(python_error)?,
        ))
    }

    /// Least-squares B-spline fit through the grid `points[i][j]`.
    ///
    /// `points` is rows of `Point` objects or an `(n, m, 3)` array-like.
    ///
    /// `parametrization` is a `PointParametrization` or its string value,
    /// `"centripetal"` (the default) or `"chordal"`.
    #[staticmethod]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(
        signature = (points, u_degree, v_degree, u_pole_count, v_pole_count, parametrization = PyPointParametrization::Centripetal),
        text_signature = "(points, u_degree, v_degree, u_pole_count, v_pole_count, parametrization=\"centripetal\")"
    )]
    fn approximate(
        py: Python<'_>,
        points: PointGrid,
        u_degree: usize,
        v_degree: usize,
        u_pole_count: usize,
        v_pole_count: usize,
        parametrization: PyPointParametrization,
    ) -> PyResult<Self> {
        let param = geomcore::PointParametrization::from(parametrization);
        let points = points.0;
        Ok(PyBSplineSurface(
            py.detach(|| BSplineSurface::approximate(
                &points,
                u_degree,
                v_degree,
                u_pole_count,
                v_pole_count,
                param,
            ))
            .map_err(python_error)?,
        ))
    }

    /// Least-squares B-spline fit through the grid `points[i][j]` with as
    /// few poles as keep every point within `max_deviation` of the
    /// surface.
    ///
    /// Returns the surface with its `deviation`, the largest distance
    /// between a point and the surface at its parameters, proven.
    ///
    /// `points` is rows of `Point` objects or an `(n, m, 3)` array-like.
    ///
    /// `parametrization` is a `PointParametrization` or its string value,
    /// `"centripetal"` (the default) or `"chordal"`.
    #[staticmethod]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(
        signature = (points, u_degree, v_degree, max_deviation, parametrization = PyPointParametrization::Centripetal),
        text_signature = "(points, u_degree, v_degree, max_deviation, parametrization=\"centripetal\")"
    )]
    fn approximate_within(
        py: Python<'_>,
        points: PointGrid,
        u_degree: usize,
        v_degree: usize,
        max_deviation: f64,
        parametrization: PyPointParametrization,
    ) -> PyResult<crate::approximation::PySurfaceApproximation> {
        let param = geomcore::PointParametrization::from(parametrization);
        let points = points.0;
        Ok(crate::approximation::PySurfaceApproximation(
            py.detach(|| BSplineSurface::approximate_within(&points, u_degree, v_degree, max_deviation, param))
                .map_err(python_error)?,
        ))
    }

    /// The surface with the knot `u` inserted `times` times in the `u`
    /// direction (same shape, more poles).
    fn insert_u_knot(&self, u: f64, times: u32) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.insert_u_knot(u, times).map_err(python_error)?,
        ))
    }

    /// The surface with the knot `v` inserted `times` times in the `v`
    /// direction (same shape, more poles).
    fn insert_v_knot(&self, v: f64, times: u32) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.insert_v_knot(v, times).map_err(python_error)?,
        ))
    }

    /// The surface with each of `knots` inserted once in the `u`
    /// direction (same shape, more poles).
    fn refine_u_knots(&self, knots: Vec<f64>) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.refine_u_knots(&knots).map_err(python_error)?,
        ))
    }

    /// The surface with each of `knots` inserted once in the `v`
    /// direction (same shape, more poles).
    fn refine_v_knots(&self, knots: Vec<f64>) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.refine_v_knots(&knots).map_err(python_error)?,
        ))
    }

    /// The surface of `u` degree raised by `amount` (same shape).
    fn elevate_u_degree(&self, amount: usize) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.elevate_u_degree(amount).map_err(python_error)?,
        ))
    }

    /// The surface of `v` degree raised by `amount` (same shape).
    fn elevate_v_degree(&self, amount: usize) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.elevate_v_degree(amount).map_err(python_error)?,
        ))
    }

    /// The surface with the knot `u` removed up to `times` times in the
    /// `u` direction, and how many copies were removed: a removal is kept
    /// only while every point stays within `max_deviation` of this one.
    fn remove_u_knot(&self, u: f64, times: u32, max_deviation: f64) -> PyResult<(Self, u32)> {
        let (surface, removed) = self
            .0
            .remove_u_knot(u, times, max_deviation)
            .map_err(python_error)?;
        Ok((PyBSplineSurface(surface), removed))
    }

    /// The surface with the knot `v` removed up to `times` times in the
    /// `v` direction, and how many copies were removed: a removal is kept
    /// only while every point stays within `max_deviation` of this one.
    fn remove_v_knot(&self, v: f64, times: u32, max_deviation: f64) -> PyResult<(Self, u32)> {
        let (surface, removed) = self
            .0
            .remove_v_knot(v, times, max_deviation)
            .map_err(python_error)?;
        Ok((PyBSplineSurface(surface), removed))
    }

    /// The surface with each of `knots` removed once in the `u`
    /// direction, and how many copies were removed in all.
    fn remove_u_knots(&self, knots: Vec<f64>, max_deviation: f64) -> PyResult<(Self, usize)> {
        let (surface, removed) = self
            .0
            .remove_u_knots(&knots, max_deviation)
            .map_err(python_error)?;
        Ok((PyBSplineSurface(surface), removed))
    }

    /// The surface with each of `knots` removed once in the `v`
    /// direction, and how many copies were removed in all.
    fn remove_v_knots(&self, knots: Vec<f64>, max_deviation: f64) -> PyResult<(Self, usize)> {
        let (surface, removed) = self
            .0
            .remove_v_knots(&knots, max_deviation)
            .map_err(python_error)?;
        Ok((PyBSplineSurface(surface), removed))
    }

    /// The polynomial (or rational) patch of each pair of knot spans as
    /// a `BezierSurface`: `patches[i][j]` covers the `i`-th `u` span and
    /// the `j`-th `v` span, which it keeps as its bounds.
    fn to_bezier_patches(&self) -> Vec<Vec<PyBezierSurface>> {
        self.0
            .to_bezier_patches()
            .into_iter()
            .map(|row| row.into_iter().map(PyBezierSurface).collect())
            .collect()
    }

    /// The surface itself, as the other surfaces give their exact
    /// B-spline with `to_bspline()`.
    fn to_bspline(&self) -> Self {
        Self(self.0.to_bspline())
    }

    /// The piece over `u_range × v_range` as a clamped, non-periodic
    /// B-spline (a range may cross the seam of a periodic direction, up
    /// to one period).
    fn extract(&self, u_range: (f64, f64), v_range: (f64, f64)) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.extract(u_range, v_range).map_err(|error| crate::errors::split_error(error, &format!("u in {}, v in {}", crate::errors::range_text(self.0.u_bounds()), crate::errors::range_text(self.0.v_bounds()))))?,
        ))
    }

    /// The piece over `[start, end]` in `u`, the `v` direction
    /// unchanged.
    fn extract_u(&self, start: f64, end: f64) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.extract_u(start, end).map_err(|error| crate::errors::split_error(error, &format!("u in {}", crate::errors::range_text(self.0.u_bounds()))))?,
        ))
    }

    /// The piece over `[start, end]` in `v`, the `u` direction
    /// unchanged.
    fn extract_v(&self, start: f64, end: f64) -> PyResult<Self> {
        Ok(PyBSplineSurface(
            self.0.extract_v(start, end).map_err(|error| crate::errors::split_error(error, &format!("v in {}", crate::errors::range_text(self.0.v_bounds()))))?,
        ))
    }

    /// The two halves split at `u`, each a clamped, non-periodic B-spline.
    fn split_u_at(&self, u: f64) -> PyResult<(Self, Self)> {
        let (a, b) = self.0.split_u_at(u).map_err(|error| crate::errors::split_error(error, &format!("u in {}", crate::errors::range_text(self.0.u_bounds()))))?;
        Ok((PyBSplineSurface(a), PyBSplineSurface(b)))
    }

    /// The two halves split at `v`, each a clamped, non-periodic B-spline.
    fn split_v_at(&self, v: f64) -> PyResult<(Self, Self)> {
        let (a, b) = self.0.split_v_at(v).map_err(|error| crate::errors::split_error(error, &format!("v in {}", crate::errors::range_text(self.0.v_bounds()))))?;
        Ok((PyBSplineSurface(a), PyBSplineSurface(b)))
    }
}
