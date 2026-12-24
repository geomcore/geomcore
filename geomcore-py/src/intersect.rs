//! The routed `intersect` and `extrema` shared by every curve and surface
//! class, the reading of Python operands they rely on, and the deprecated
//! `geomcore.curve_curve_extrema`.

use crate::arguments::{
    CurveArg, curve_2d_classes, curve_arg_of, extract_curve_arg, surface_classes,
};
use crate::curves::PyTrimmedCurve2D;
use crate::results::{
    PyCurveCurveExtrema, PyCurveCurveExtrema2D, PyCurveCurveIntersection,
    PyCurveCurveIntersection2D, PyCurveSurfaceExtrema, PyCurveSurfaceIntersection,
    PySurfaceSurfaceExtrema, PySurfaceSurfaceIntersection,
};
use crate::surfaces::PyTrimmedSurface;
use geomcore::prelude::*;
use geomcore::{
    Curve2D, CurveCurveExtrema, CurveCurveExtrema2D, CurveCurveIntersection,
    CurveCurveIntersection2D, CurveSurfaceExtrema, CurveSurfaceIntersection, Surface,
    SurfaceSurfaceExtrema, SurfaceSurfaceIntersection, Tolerance, TrimmedCurve2D, TrimmedSurface,
    curve_curve_extrema, curve_surface_extrema, surface_surface_extrema,
};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;

/// A 2D curve passed from Python: a whole curve or a piece of one.
enum CurveArg2D {
    Whole(Curve2D),
    Trimmed(TrimmedCurve2D),
}

/// An `intersect` operand, read from any curve or surface class.
enum Operand {
    Curve(CurveArg),
    Curve2D(CurveArg2D),
    Surface(Surface),
    /// Boxed: a patch is a surface and its ranges, and the operand stays
    /// the size of a whole surface.
    TrimmedSurface(Box<TrimmedSurface>),
}

impl Operand {
    /// The operand as a surface or a patch of one, if it is either.
    fn as_surface(&self) -> Option<SurfaceArg<'_>> {
        match self {
            Operand::Surface(surface) => Some(SurfaceArg::Whole(surface)),
            Operand::TrimmedSurface(patch) => Some(SurfaceArg::Trimmed(patch)),
            _ => None,
        }
    }
}

/// A surface passed from Python: a whole surface or a patch of one.
enum SurfaceArg<'a> {
    Whole(&'a Surface),
    Trimmed(&'a TrimmedSurface),
}

/// What `intersect` takes, leading the `TypeError` for anything else.
const INTERSECT_TAKES: &str = "intersect takes a geomcore curve or surface";

/// What `extrema` takes, leading the `TypeError` for anything else.
pub(crate) const EXTREMA_TAKES: &str = "extrema takes a Point, a 3D curve or a surface";

/// What `minimum_distance` takes, leading the `TypeError` for anything
/// else: the distance to a point is `project_point`'s.
pub(crate) const MINIMUM_DISTANCE_TAKES: &str =
    "minimum_distance takes a 3D curve or a surface (project_point takes a Point)";

/// What `minimum_distance` takes on a 2D curve, leading the `TypeError` for
/// anything else.
pub(crate) const MINIMUM_DISTANCE_2D_TAKES: &str =
    "minimum_distance of a 2D curve takes a 2D curve (project_point takes a Point2D)";

/// What `extrema` takes on a 2D curve, leading the `TypeError` for
/// anything else.
pub(crate) const EXTREMA_2D_TAKES: &str =
    "extrema of a 2D curve takes a Point2D, a sequence of 2 numbers or a 2D curve";

/// The operand `obj` holds, read by type tests that raise nothing on a
/// miss: the surface classes first when `surfaces_first` (the other
/// operand is a surface), the 3D curve classes first otherwise. Anything
/// else raises `TypeError`, `expected` leading its message.
fn operand_of(obj: &Bound<'_, PyAny>, surfaces_first: bool, expected: &str) -> PyResult<Operand> {
    let surface = || {
        if let Ok(trimmed) = obj.downcast::<PyTrimmedSurface>() {
            return Some(Operand::TrimmedSurface(Box::new(
                trimmed.borrow().0.clone(),
            )));
        }
        surface_classes::of(obj).map(Operand::Surface)
    };
    let curve = || curve_arg_of(obj).map(Operand::Curve);
    let found = if surfaces_first {
        surface().or_else(curve)
    } else {
        curve().or_else(surface)
    };
    if let Some(operand) = found {
        return Ok(operand);
    }
    if let Ok(trimmed) = obj.downcast::<PyTrimmedCurve2D>() {
        return Ok(Operand::Curve2D(CurveArg2D::Trimmed(
            trimmed.borrow().0.clone(),
        )));
    }
    if let Some(curve) = curve_2d_classes::of(obj) {
        return Ok(Operand::Curve2D(CurveArg2D::Whole(curve)));
    }
    Err(PyTypeError::new_err(format!(
        "{expected}, not {}",
        obj.get_type().name()?
    )))
}

fn routed_curve_curve_2d(
    a: &CurveArg2D,
    b: &CurveArg2D,
    tol: Tolerance,
) -> CurveCurveIntersection2D {
    match (a, b) {
        (CurveArg2D::Whole(a), CurveArg2D::Whole(b)) => a.intersect(b, tol),
        (CurveArg2D::Whole(a), CurveArg2D::Trimmed(b)) => a.intersect(b, tol),
        (CurveArg2D::Trimmed(a), CurveArg2D::Whole(b)) => a.intersect(b, tol),
        (CurveArg2D::Trimmed(a), CurveArg2D::Trimmed(b)) => a.intersect(b, tol),
    }
}

/// Intersects `first` with `second` through the routed Rust `intersect`
/// and wraps the result with both operands.
///
/// The interpreter lock is released for every pair: the numeric search
/// and marching can run for milliseconds, and the operands are owned Rust
/// values, so other Python threads run meanwhile. Deciding which pairs
/// are quick would copy the core's routing here; releasing the lock costs
/// about 47 ns, an eighth of a closed-form call from Python (ADR 0021).
pub(crate) fn intersect(
    first: &Bound<'_, PyAny>,
    second: &Bound<'_, PyAny>,
    tol: Tolerance,
) -> PyResult<Py<PyAny>> {
    let py = first.py();
    // The receiver is read curves first: most calls are on curves.
    let a = operand_of(first, false, INTERSECT_TAKES)?;
    let b = operand_of(second, a.as_surface().is_some(), INTERSECT_TAKES)?;
    let (first, second) = (first.clone().unbind(), second.clone().unbind());
    if let (Some(a), Some(b)) = (a.as_surface(), b.as_surface()) {
        let object = PySurfaceSurfaceIntersection {
            result: py.detach(|| routed_surface_surface(&a, &b, tol)),
            first,
            second,
        };
        return Ok(object.into_pyobject(py)?.into_any().unbind());
    }
    let object = match (&a, &b) {
        (Operand::Curve(a), Operand::Curve(b)) => PyCurveCurveIntersection {
            result: py.detach(|| routed_curve_curve(a, b, tol)),
            first,
            second,
        }
        .into_pyobject(py)?
        .into_any(),
        (Operand::Curve(curve), Operand::Surface(surface))
        | (Operand::Surface(surface), Operand::Curve(curve)) => PyCurveSurfaceIntersection {
            result: py.detach(|| routed_curve_surface(curve, surface, tol)),
            first,
            second,
        }
        .into_pyobject(py)?
        .into_any(),
        (Operand::Curve(curve), Operand::TrimmedSurface(face))
        | (Operand::TrimmedSurface(face), Operand::Curve(curve)) => PyCurveSurfaceIntersection {
            result: py.detach(|| routed_curve_trimmed_surface(curve, face, tol)),
            first,
            second,
        }
        .into_pyobject(py)?
        .into_any(),
        (Operand::Curve2D(a), Operand::Curve2D(b)) => PyCurveCurveIntersection2D {
            result: py.detach(|| routed_curve_curve_2d(a, b, tol)),
            first,
            second,
        }
        .into_pyobject(py)?
        .into_any(),
        _ => {
            return Err(PyTypeError::new_err(format!(
                "cannot intersect a 2D curve with a 3D curve or a surface ({} and {})",
                first.bind(py).get_type().name()?,
                second.bind(py).get_type().name()?
            )));
        }
    };
    Ok(object.unbind())
}

/// The extrema of the distance between `first` and `second`, each a 3D
/// curve or a surface, whole or trimmed, wrapped with both operands. As
/// for `intersect`, the interpreter lock is released for the search.
/// `takes` leads the `TypeError` for an operand of another kind.
pub(crate) fn extrema(
    first: &Bound<'_, PyAny>,
    second: &Bound<'_, PyAny>,
    tol: Tolerance,
    takes: &str,
) -> PyResult<Py<PyAny>> {
    let py = first.py();
    let a = operand_of(first, false, takes)?;
    let b = operand_of(second, a.as_surface().is_some(), takes)?;
    let (first, second) = (first.clone().unbind(), second.clone().unbind());
    if let (Some(a), Some(b)) = (a.as_surface(), b.as_surface()) {
        let object = PySurfaceSurfaceExtrema {
            result: py.detach(|| routed_surface_surface_extrema(&a, &b, tol)),
            first,
            second,
        };
        return Ok(object.into_pyobject(py)?.into_any().unbind());
    }
    let object = match (&a, &b) {
        (Operand::Curve(a), Operand::Curve(b)) => PyCurveCurveExtrema {
            result: py.detach(|| curve_curve_extrema_3d(a, b, tol)),
            first,
            second,
        }
        .into_pyobject(py)?
        .into_any(),
        (Operand::Curve2D(a), Operand::Curve2D(b)) => PyCurveCurveExtrema2D {
            result: py.detach(|| curve_curve_extrema_2d(a, b, tol)),
            first,
            second,
        }
        .into_pyobject(py)?
        .into_any(),
        (Operand::Curve(curve), other) | (other, Operand::Curve(curve))
            if other.as_surface().is_some() =>
        {
            let surface = other.as_surface().expect("checked by the guard");
            PyCurveSurfaceExtrema {
                result: py.detach(|| routed_curve_surface_extrema(curve, &surface, tol)),
                first,
                second,
            }
            .into_pyobject(py)?
            .into_any()
        }
        _ => {
            return Err(PyTypeError::new_err(format!(
                "{takes}, not a 2D curve ({} and {})",
                first.bind(py).get_type().name()?,
                second.bind(py).get_type().name()?
            )));
        }
    };
    Ok(object.unbind())
}

/// Whether `obj` is a 2D curve or a piece of one.
fn is_curve_2d(obj: &Bound<'_, PyAny>) -> bool {
    obj.downcast::<PyTrimmedCurve2D>().is_ok() || curve_2d_classes::of(obj).is_some()
}

/// The extrema of the 2D curve `first` with `second`, which must be a 2D
/// curve too: a `CurveCurveExtrema2D`, or a `TypeError` naming what a 2D
/// curve's method `takes`.
pub(crate) fn extrema_2d(
    first: &Bound<'_, PyAny>,
    second: &Bound<'_, PyAny>,
    tol: Tolerance,
    takes: &str,
) -> PyResult<Py<PyAny>> {
    let is_2d =
        second.downcast::<PyTrimmedCurve2D>().is_ok() || curve_2d_classes::of(second).is_some();
    if !is_2d {
        let name = second.get_type().name()?;
        let tier = if curve_arg_of(second).is_some() {
            "; a 2D curve has no extrema with a 3D curve"
        } else {
            ""
        };
        return Err(PyTypeError::new_err(format!("{takes}, not {name}{tier}")));
    }
    extrema(first, second, tol, takes)
}

/// The extrema of two 3D curves passed from Python.
fn curve_curve_extrema_3d(a: &CurveArg, b: &CurveArg, tol: Tolerance) -> CurveCurveExtrema {
    match (a, b) {
        (CurveArg::Whole(a), CurveArg::Whole(b)) => curve_curve_extrema(a, b, tol),
        (CurveArg::Whole(a), CurveArg::Trimmed(b)) => curve_curve_extrema(a, b, tol),
        (CurveArg::Trimmed(a), CurveArg::Whole(b)) => curve_curve_extrema(a, b, tol),
        (CurveArg::Trimmed(a), CurveArg::Trimmed(b)) => curve_curve_extrema(a, b, tol),
    }
}

/// The extrema of two 2D curves passed from Python.
fn curve_curve_extrema_2d(a: &CurveArg2D, b: &CurveArg2D, tol: Tolerance) -> CurveCurveExtrema2D {
    match (a, b) {
        (CurveArg2D::Whole(a), CurveArg2D::Whole(b)) => curve_curve_extrema(a, b, tol),
        (CurveArg2D::Whole(a), CurveArg2D::Trimmed(b)) => curve_curve_extrema(a, b, tol),
        (CurveArg2D::Trimmed(a), CurveArg2D::Whole(b)) => curve_curve_extrema(a, b, tol),
        (CurveArg2D::Trimmed(a), CurveArg2D::Trimmed(b)) => curve_curve_extrema(a, b, tol),
    }
}

/// The extrema of a curve and a surface passed from Python.
fn routed_curve_surface_extrema(
    curve: &CurveArg,
    surface: &SurfaceArg<'_>,
    tol: Tolerance,
) -> CurveSurfaceExtrema {
    use SurfaceArg::{Trimmed, Whole};
    match (curve, surface) {
        (CurveArg::Whole(c), Whole(s)) => curve_surface_extrema(c, *s, tol),
        (CurveArg::Whole(c), Trimmed(s)) => curve_surface_extrema(c, *s, tol),
        (CurveArg::Trimmed(c), Whole(s)) => curve_surface_extrema(c, *s, tol),
        (CurveArg::Trimmed(c), Trimmed(s)) => curve_surface_extrema(c, *s, tol),
    }
}

/// The extrema of two surfaces passed from Python.
fn routed_surface_surface_extrema(
    a: &SurfaceArg<'_>,
    b: &SurfaceArg<'_>,
    tol: Tolerance,
) -> SurfaceSurfaceExtrema {
    match (a, b) {
        (SurfaceArg::Whole(a), SurfaceArg::Whole(b)) => surface_surface_extrema(*a, *b, tol),
        (SurfaceArg::Whole(a), SurfaceArg::Trimmed(b)) => surface_surface_extrema(*a, *b, tol),
        (SurfaceArg::Trimmed(a), SurfaceArg::Whole(b)) => surface_surface_extrema(*a, *b, tol),
        (SurfaceArg::Trimmed(a), SurfaceArg::Trimmed(b)) => surface_surface_extrema(*a, *b, tol),
    }
}

/// Deprecated: use `first.extrema(second, tol)`.
#[pyfunction]
#[pyo3(name = "curve_curve_extrema", signature = (first, second, tol = None))]
pub(crate) fn py_curve_curve_extrema<'py>(
    first: &Bound<'py, PyAny>,
    second: &Bound<'py, PyAny>,
    tol: Option<Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    PyErr::warn(
        first.py(),
        &first
            .py()
            .get_type::<pyo3::exceptions::PyDeprecationWarning>(),
        c"geomcore.curve_curve_extrema(first, second) is deprecated: use first.extrema(second)",
        1,
    )?;
    if !(is_curve_2d(first) && is_curve_2d(second)) {
        extract_curve_arg(first)?;
        extract_curve_arg(second)?;
    }
    first.call_method1("extrema", (second, tol))
}

/// The routed intersection of two curves passed from Python.
pub(crate) fn routed_curve_curve(
    a: &CurveArg,
    b: &CurveArg,
    tol: Tolerance,
) -> CurveCurveIntersection {
    match (a, b) {
        (CurveArg::Whole(a), CurveArg::Whole(b)) => a.intersect(b, tol),
        (CurveArg::Whole(a), CurveArg::Trimmed(b)) => a.intersect(b, tol),
        (CurveArg::Trimmed(a), CurveArg::Whole(b)) => a.intersect(b, tol),
        (CurveArg::Trimmed(a), CurveArg::Trimmed(b)) => a.intersect(b, tol),
    }
}

/// The routed intersection of two surfaces passed from Python.
fn routed_surface_surface(
    a: &SurfaceArg<'_>,
    b: &SurfaceArg<'_>,
    tol: Tolerance,
) -> SurfaceSurfaceIntersection {
    match (a, b) {
        (SurfaceArg::Whole(a), SurfaceArg::Whole(b)) => a.intersect(*b, tol),
        (SurfaceArg::Whole(a), SurfaceArg::Trimmed(b)) => a.intersect(*b, tol),
        (SurfaceArg::Trimmed(a), SurfaceArg::Whole(b)) => a.intersect(*b, tol),
        (SurfaceArg::Trimmed(a), SurfaceArg::Trimmed(b)) => a.intersect(*b, tol),
    }
}

/// The routed intersection of a curve and a surface passed from Python.
pub(crate) fn routed_curve_surface(
    curve: &CurveArg,
    surface: &Surface,
    tol: Tolerance,
) -> CurveSurfaceIntersection {
    match curve {
        CurveArg::Whole(curve) => curve.intersect(surface, tol),
        CurveArg::Trimmed(curve) => curve.intersect(surface, tol),
    }
}

/// The routed intersection of a curve and a trimmed surface passed from
/// Python.
fn routed_curve_trimmed_surface(
    curve: &CurveArg,
    face: &TrimmedSurface,
    tol: Tolerance,
) -> CurveSurfaceIntersection {
    match curve {
        CurveArg::Whole(curve) => curve.intersect(face, tol),
        CurveArg::Trimmed(curve) => curve.intersect(face, tol),
    }
}
