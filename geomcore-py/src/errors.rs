//! Python exception hierarchy mirroring the Rust error types.
//!
//! Every exception derives from `GeomcoreError`, which itself derives from
//! `ValueError`, so existing `except ValueError` handlers keep working while
//! callers can catch the precise failure.

use pyo3::PyErr;
use pyo3::create_exception;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

create_exception!(
    geomcore,
    GeomcoreError,
    PyValueError,
    "Base class of every error raised by geomcore. Subclasses `ValueError`."
);
create_exception!(
    geomcore,
    ConstructionError,
    GeomcoreError,
    "A geometric object could not be built from the given arguments (for example a negative radius or a zero-length direction)."
);
create_exception!(
    geomcore,
    FrameConstructionError,
    ConstructionError,
    "A frame could not be built, for example from parallel or zero directions."
);
create_exception!(
    geomcore,
    TrimmedCurveConstructionError,
    ConstructionError,
    "A trimmed curve could not be built, for example from an invalid parameter range."
);
create_exception!(
    geomcore,
    TrimmedSurfaceConstructionError,
    ConstructionError,
    "A trimmed surface could not be built, for example from an invalid parameter range."
);
create_exception!(
    geomcore,
    FitError,
    ConstructionError,
    "A shape could not be fitted to the given points: too few of them, or too degenerate for the shape (collinear for a circle, coplanar for a sphere or a cylinder)."
);
create_exception!(
    geomcore,
    KnotInsertionError,
    GeomcoreError,
    "A knot could not be inserted into a B-spline."
);
create_exception!(
    geomcore,
    KnotRemovalError,
    GeomcoreError,
    "A knot could not be removed from a B-spline."
);
create_exception!(
    geomcore,
    DegreeElevationError,
    GeomcoreError,
    "The degree of a B-spline could not be elevated."
);
create_exception!(
    geomcore,
    BSplineSplitError,
    GeomcoreError,
    "A B-spline could not be split at the given parameter."
);
create_exception!(
    geomcore,
    BSplineConversionError,
    GeomcoreError,
    "A curve or surface patch could not be converted to a B-spline."
);
create_exception!(
    geomcore,
    Curve3DToUvError,
    GeomcoreError,
    "A 3D curve has no exact UV curve, a curve in a surface's parameter space, in the same parameter."
);
create_exception!(
    geomcore,
    Curve3DToUvApproximationError,
    GeomcoreError,
    "A 3D curve has no UV curve, a curve in a surface's parameter space, within the asked deviation."
);
create_exception!(
    geomcore,
    UvCurveTo3DError,
    GeomcoreError,
    "A UV curve, a curve in a surface's parameter space, has no exact 3D curve in the same parameter."
);
create_exception!(
    geomcore,
    UvCurveTo3DApproximationError,
    GeomcoreError,
    "A UV curve, a curve in a surface's parameter space, has no 3D curve within the asked deviation."
);
create_exception!(
    geomcore,
    CurveOffset2DError,
    GeomcoreError,
    "A 2D curve has no offset at the asked distance within the asked deviation."
);
create_exception!(
    geomcore,
    SurfaceOffsetError,
    GeomcoreError,
    "A surface has no offset at the asked distance."
);
create_exception!(
    geomcore,
    SurfaceIsoError,
    GeomcoreError,
    "An iso-parametric curve of a surface could not be extracted."
);
create_exception!(
    geomcore,
    DiscretizationCriteriaError,
    GeomcoreError,
    "Discretization criteria were invalid, for example a non-positive deviation."
);

/// Registers every exception class on the extension module.
pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    m.add("GeomcoreError", py.get_type::<GeomcoreError>())?;
    m.add("ConstructionError", py.get_type::<ConstructionError>())?;
    m.add(
        "FrameConstructionError",
        py.get_type::<FrameConstructionError>(),
    )?;
    m.add(
        "TrimmedCurveConstructionError",
        py.get_type::<TrimmedCurveConstructionError>(),
    )?;
    m.add(
        "TrimmedSurfaceConstructionError",
        py.get_type::<TrimmedSurfaceConstructionError>(),
    )?;
    m.add("FitError", py.get_type::<FitError>())?;
    m.add("KnotInsertionError", py.get_type::<KnotInsertionError>())?;
    m.add("KnotRemovalError", py.get_type::<KnotRemovalError>())?;
    m.add(
        "DegreeElevationError",
        py.get_type::<DegreeElevationError>(),
    )?;
    m.add("BSplineSplitError", py.get_type::<BSplineSplitError>())?;
    m.add(
        "BSplineConversionError",
        py.get_type::<BSplineConversionError>(),
    )?;
    m.add("Curve3DToUvError", py.get_type::<Curve3DToUvError>())?;
    m.add(
        "Curve3DToUvApproximationError",
        py.get_type::<Curve3DToUvApproximationError>(),
    )?;
    m.add("UvCurveTo3DError", py.get_type::<UvCurveTo3DError>())?;
    m.add(
        "UvCurveTo3DApproximationError",
        py.get_type::<UvCurveTo3DApproximationError>(),
    )?;
    m.add("CurveOffset2DError", py.get_type::<CurveOffset2DError>())?;
    m.add("SurfaceOffsetError", py.get_type::<SurfaceOffsetError>())?;
    m.add("SurfaceIsoError", py.get_type::<SurfaceIsoError>())?;
    m.add(
        "DiscretizationCriteriaError",
        py.get_type::<DiscretizationCriteriaError>(),
    )?;
    Ok(())
}

/// A Rust error type with a dedicated Python exception class.
pub(crate) trait IntoPythonError: std::fmt::Display + Sized {
    /// The exception for this error, carrying `message`.
    fn into_python_error_with(self, message: String) -> PyErr;

    fn into_python_error(self) -> PyErr {
        let message = self.to_string();
        self.into_python_error_with(message)
    }
}

/// Converts a Rust error into its Python exception, for `map_err`.
pub(crate) fn python_error<E: IntoPythonError>(error: E) -> PyErr {
    error.into_python_error()
}

/// The exception of `error` with what the call knows appended, such as
/// the bounds a parameter left: `"<error>: <detail>"`.
pub(crate) fn python_error_detailed<E: IntoPythonError>(
    error: E,
    detail: impl std::fmt::Display,
) -> PyErr {
    let message = format!("{error}: {detail}");
    error.into_python_error_with(message)
}

/// A split or extraction error, naming the bounds `bounds` a parameter
/// left when it left them.
pub(crate) fn split_error(error: geomcore::BSplineSplitError, bounds: &str) -> PyErr {
    match error {
        geomcore::BSplineSplitError::OutOfRange => {
            python_error_detailed(error, format_args!("the bounds are {bounds}"))
        }
        _ => python_error(error),
    }
}

/// A fit or construction error; when the degree asks for more points or
/// poles than `count` gives, the message says how many it needs.
pub(crate) fn count_error(
    error: geomcore::BSplineConstructionError,
    degree: usize,
    count: usize,
    what: &str,
) -> PyErr {
    use geomcore::BSplineConstructionError::{DegreeTooHigh, PoleCountMismatch};
    if matches!(error, DegreeTooHigh | PoleCountMismatch) && count <= degree {
        let needed = degree + 1;
        python_error_detailed(
            error,
            format_args!("degree {degree} needs at least {needed} {what}, got {count}"),
        )
    } else {
        python_error(error)
    }
}

/// A parameter range as `[first, last]`, for messages.
pub(crate) fn range_text((first, last): (f64, f64)) -> String {
    format!("[{first:?}, {last:?}]")
}

/// A `ValueError` for an invalid argument that has no Rust error type.
pub(crate) fn invalid_argument(message: impl Into<String>) -> PyErr {
    PyValueError::new_err(message.into())
}

macro_rules! map_error {
    ($exception:ident: $($rust_error:ty),+ $(,)?) => {
        $(
            impl IntoPythonError for $rust_error {
                fn into_python_error_with(self, message: String) -> PyErr {
                    $exception::new_err(message)
                }
            }
        )+
    };
}

map_error!(ConstructionError:
    geomcore::ArcConstructionError,
    geomcore::BSplineConstructionError,
    geomcore::BezierConstructionError,
    geomcore::CircleConstructionError,
    geomcore::EllipseConstructionError,
    geomcore::ExtrusionSurfaceConstructionError,
    geomcore::OffsetSurfaceConstructionError,
    geomcore::HyperbolaConstructionError,
    geomcore::LineConstructionError,
    geomcore::ParabolaConstructionError,
    geomcore::RevolutionSurfaceConstructionError,
    geomcore::ConeConstructionError,
    geomcore::CylinderConstructionError,
    geomcore::PlaneConstructionError,
    geomcore::SphereConstructionError,
    geomcore::TorusConstructionError,
    geomcore::ToleranceConstructionError,
    geomcore::TransformError,
    geomcore::TransformMatrixError,
);
map_error!(FrameConstructionError: geomcore::FrameConstructionError);
map_error!(TrimmedCurveConstructionError: geomcore::TrimmedCurveConstructionError);
map_error!(TrimmedSurfaceConstructionError: geomcore::TrimmedSurfaceConstructionError);
map_error!(FitError: geomcore::FitError);
map_error!(KnotInsertionError: geomcore::KnotInsertionError);
map_error!(KnotRemovalError: geomcore::KnotRemovalError);
map_error!(DegreeElevationError: geomcore::DegreeElevationError);
map_error!(BSplineSplitError: geomcore::BSplineSplitError);
map_error!(BSplineConversionError: geomcore::BSplineConversionError);
map_error!(Curve3DToUvError: geomcore::Curve3DToUvError);
map_error!(Curve3DToUvApproximationError: geomcore::Curve3DToUvApproximationError);
map_error!(UvCurveTo3DError: geomcore::UvCurveTo3DError);
map_error!(UvCurveTo3DApproximationError: geomcore::UvCurveTo3DApproximationError);
map_error!(CurveOffset2DError: geomcore::CurveOffset2DError);
map_error!(SurfaceOffsetError: geomcore::SurfaceOffsetError);
map_error!(SurfaceIsoError: geomcore::SurfaceIsoError);
map_error!(DiscretizationCriteriaError: geomcore::DiscretizationCriteriaError);

/// A pole index past the end is an `IndexError`, as for a list; a weight
/// that is not positive and finite, or a pole that is not finite, cannot
/// build the curve.
impl IntoPythonError for geomcore::PoleEditError {
    fn into_python_error_with(self, message: String) -> PyErr {
        match self {
            geomcore::PoleEditError::IndexOutOfRange => {
                pyo3::exceptions::PyIndexError::new_err(message)
            }
            geomcore::PoleEditError::InvalidWeight | geomcore::PoleEditError::NonFinitePole => {
                ConstructionError::new_err(message)
            }
        }
    }
}
