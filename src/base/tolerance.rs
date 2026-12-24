use std::fmt;

/// Distance and angle tolerances shared by all geometric queries.
///
/// Containment checks, projections, and intersections are meaningless without
/// an agreed notion of "close enough". `Tolerance` carries the three scales
/// the kernel works with:
///
/// - [`Tolerance::confusion`]: distance below which two points coincide.
/// - [`Tolerance::angular`]: angle (radians) below which directions are
///   parallel/orthogonal.
/// - [`Tolerance::parametric`]: distance in parameter space.
///
/// The defaults match the tolerances the construction and parametrization
/// code has always used internally, so existing behavior is unchanged when
/// [`Tolerance::DEFAULT`] is passed.
///
/// # Precision system
///
/// Models are assumed to fit in a cube of side `confusion / angular`
/// ([`Tolerance::MODEL_SIZE`] at the defaults), in one length unit. The
/// cube sits on the model, wherever the model is: no result depends on
/// where the origin lies, nor on the model's size once `confusion` is
/// scaled with it (ADR 0051). Near the origin an `f64` coordinate is exact
/// to about 1e-11, four orders of magnitude below the default
/// `confusion`, so computed points converge well inside it; a coordinate
/// rounds to about 2e-16 times its size, so a model placed far from the
/// origin needs a `confusion` well above that.
///
/// Every geometric decision is a distance decision against `confusion`.
/// Two directions are parallel for a configuration when turning one onto
/// the other moves the geometry by at most `confusion`: an angle below
/// `confusion / extent`, the extent being how far the geometry reaches
/// ([`Tolerance::angular_for_extent`]). Unbounded geometry, such as a
/// line or a plane, matters only inside the cube, across which it
/// reaches; that gives `angular`, by default `confusion / MODEL_SIZE`. The
/// cube bounds the model, not its carriers: without it the only
/// consistent angular tolerance would be zero. `angular` also guards dimensionless numbers,
/// such as a normalized coefficient near zero.
///
/// # Examples
///
/// ```
/// use geomcore::Tolerance;
///
/// let tol = Tolerance::DEFAULT;
/// assert_eq!(tol.confusion, 1e-7);
/// assert_eq!(tol, Tolerance::default());
///
/// let loose = Tolerance {
///     confusion: 1e-3,
///     ..Tolerance::DEFAULT
/// };
/// assert_eq!(loose.angular, tol.angular);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerance {
    /// Distance below which two points are considered coincident.
    pub confusion: f64,
    /// Angular tolerance for parallelism/orthogonality checks (radians).
    pub angular: f64,
    /// Parametric-space tolerance.
    pub parametric: f64,
}

impl Tolerance {
    /// The side of the cube that models are assumed to fit in at the
    /// default tolerances, wherever the model sits: 1e5 model units (100 m
    /// in millimetres).
    pub const MODEL_SIZE: f64 = 1e5;

    /// Default tolerances: `confusion = 1e-7`, `angular = 1e-12` (that is,
    /// `confusion / MODEL_SIZE`), `parametric = 1e-9`.
    pub const DEFAULT: Tolerance = Tolerance {
        confusion: 1e-7,
        angular: 1e-12,
        parametric: 1e-9,
    };

    /// Create tolerances from the three scales explicitly.
    ///
    /// Built field by field, a tolerance is not checked; built here, each
    /// scale must be a positive finite number. A negative, zero or NaN
    /// scale would make every query answer as if nothing were close
    /// enough, and an infinite one as if everything were.
    ///
    /// # Errors
    ///
    /// The [`ToleranceConstructionError`] variant names the first scale,
    /// in argument order, that is not positive and finite.
    ///
    /// # Examples
    ///
    /// ```
    /// use geomcore::{Tolerance, ToleranceConstructionError};
    ///
    /// let tol = Tolerance::new(1e-6, 1e-10, 1e-8).unwrap();
    /// assert_eq!(tol.confusion, 1e-6);
    /// assert_eq!(
    ///     Tolerance::new(-1e-6, 1e-10, 1e-8),
    ///     Err(ToleranceConstructionError::Confusion)
    /// );
    /// ```
    pub const fn new(
        confusion: f64,
        angular: f64,
        parametric: f64,
    ) -> Result<Tolerance, ToleranceConstructionError> {
        const fn is_scale(value: f64) -> bool {
            value > 0.0 && value.is_finite()
        }
        if !is_scale(confusion) {
            Err(ToleranceConstructionError::Confusion)
        } else if !is_scale(angular) {
            Err(ToleranceConstructionError::Angular)
        } else if !is_scale(parametric) {
            Err(ToleranceConstructionError::Parametric)
        } else {
            Ok(Tolerance {
                confusion,
                angular,
                parametric,
            })
        }
    }

    /// The angle (radians) below which two directions are parallel for
    /// geometry reaching `extent` from the pivot of the turn: turning by it
    /// moves that geometry by at most `confusion`. Never below `angular`,
    /// the angle for geometry reaching across the whole model.
    ///
    /// Compare it with the sine of the angle (the magnitude of the cross
    /// product of unit vectors). Geometry smaller than `confusion` is a
    /// point, and every direction is parallel for it.
    ///
    /// # Examples
    ///
    /// ```
    /// use geomcore::Tolerance;
    ///
    /// let tol = Tolerance::DEFAULT;
    /// // A circle of radius 10: normals 1e-9 apart tilt it by 1e-8.
    /// assert_eq!(tol.angular_for_extent(10.0), 1e-8);
    /// // A plane reaches across the model.
    /// assert_eq!(tol.angular_for_extent(f64::INFINITY), tol.angular);
    /// ```
    pub fn angular_for_extent(&self, extent: f64) -> f64 {
        (self.confusion / extent).max(self.angular)
    }

    /// How far geometry reaching `extent` from the pivot of a turn is taken
    /// to reach: across the model at most, so an unbounded shape has a
    /// reach. A turn by the sine `s` moves it by `s` times that, a length
    /// that adds to its offset (ADR 0062).
    pub(crate) fn reach(&self, extent: f64) -> f64 {
        extent.min(self.confusion / self.angular)
    }

    /// The confusion about points whose largest coordinate is `largest`:
    /// no less than 16 roundings of it, below which the coordinates do not
    /// resolve a distance.
    #[inline]
    pub(crate) fn confusion_at(&self, largest: f64) -> f64 {
        self.confusion.max(16.0 * f64::EPSILON * largest)
    }

    /// The parameter width `last - first` of `bounds`, over which a
    /// derivative is measured by [`Self::is_negligible_derivative`]. An
    /// unbounded range is measured across the model instead: the model
    /// size `confusion / angular` that the angular tolerance encodes
    /// (ADR 0006), so the reach of an unbounded direction's derivative is
    /// the largest one any part of the model can use.
    pub(crate) fn reference_width(&self, (first, last): (f64, f64)) -> f64 {
        let width = last - first;
        if width.is_finite() {
            width
        } else {
            self.confusion / self.angular
        }
    }

    /// Whether a derivative of length `length` gives no direction: the
    /// distance `length × reach` it would cover across the parameter
    /// range is within `confusion`. `reach` is the
    /// [`reference_width`](Self::reference_width) raised to the
    /// derivative's order in each direction (`width_u × width_v` for a
    /// mixed second derivative), which makes the test independent of the
    /// parametrization: rescaling a parameter by `k` divides the
    /// derivative by `k` and multiplies the width by `k`. `NaN` counts as
    /// negligible.
    pub(crate) fn is_negligible_derivative(&self, length: f64, reach: f64) -> bool {
        let distance = length * reach;
        distance.is_nan() || distance <= self.confusion
    }
}

/// Error returned by [`Tolerance::new`]: the scale named is not a positive
/// finite number.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ToleranceConstructionError {
    /// The confusion distance is not positive and finite.
    Confusion,
    /// The angular tolerance is not positive and finite.
    Angular,
    /// The parametric tolerance is not positive and finite.
    Parametric,
}

impl fmt::Display for ToleranceConstructionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let scale = match self {
            ToleranceConstructionError::Confusion => "confusion",
            ToleranceConstructionError::Angular => "angular",
            ToleranceConstructionError::Parametric => "parametric",
        };
        write!(f, "the {scale} tolerance is not a positive finite number")
    }
}

impl std::error::Error for ToleranceConstructionError {}

impl Default for Tolerance {
    fn default() -> Tolerance {
        Tolerance::DEFAULT
    }
}

#[cfg(test)]
mod tests;
