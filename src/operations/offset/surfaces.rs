//! The offset of a surface: every point moved by a signed distance along
//! the surface's unit normal, at the same parameters (ADR 0016, ADR 0059).
//! An elementary surface offsets to an elementary surface of its own
//! type; every other surface to an [`OffsetSurface`].

use std::fmt;

use crate::geometry::surfaces::{elementary_surface_dispatch, surface_dispatch};
use crate::math::elementary::surface::handedness;
use crate::{
    BSplineSurface, BezierSurface, Cone, Cylinder, ElementarySurface, ExtrusionSurface, Frame,
    OffsetSurface, ParametricSurface, Plane, RevolutionSurface, Sphere, Surface, Tolerance, Torus,
    Transform, Vector,
};

/// Error returned when a surface has no offset at the asked distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SurfaceOffsetError {
    /// The distance is not a finite number, or moves the surface out of
    /// finite coordinates.
    InvalidDistance,
    /// The offset of a cylinder or a sphere, or of a torus's tube, would
    /// have a radius at or below the confusion tolerance: the distance
    /// reaches the axis or the centre, or passes it.
    NonPositiveRadius {
        /// The radius the offset would have.
        radius: f64,
    },
}

impl fmt::Display for SurfaceOffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SurfaceOffsetError::InvalidDistance => f.write_str(
                "the offset distance is not a finite number, or moves the surface out of finite \
                 coordinates",
            ),
            SurfaceOffsetError::NonPositiveRadius { radius } => write!(
                f,
                "the offset would have the radius {radius}, not above the confusion tolerance"
            ),
        }
    }
}

impl std::error::Error for SurfaceOffsetError {}

/// The offset of a surface at a signed distance: the surface whose point
/// at `(u, v)` is `S(u, v) + d N(u, v)`, `N` the unit normal, the
/// direction of `Su × Sv` (see
/// [`ParametricSurface::normal`]). A positive distance goes to the side
/// the normal points to, so it follows the surface's orientation:
/// reversing a parameter turns the normal over and the same distance
/// moves the other way.
///
/// The offset has the surface's parameters. An elementary surface offsets
/// exactly to one of its own type:
///
/// - a plane moves along its normal;
/// - a cylinder or a sphere changes its radius, and a torus its minor
///   radius, by `±d`, outward when the normal points out of the axis or
///   centre;
/// - a cone keeps its half-angle and its axis, and its apex moves along
///   the axis. The offset is the cone's on the nappe holding the reference
///   circle (where `reference_radius + v sin(half_angle) > 0`); past the
///   apex the normal turns over and the other nappe's offset moves the
///   other way. A reference circle carried across the axis is kept, the
///   cone's frame turned half a turn about the axis and the half-angle
///   negated, so the parameters still match.
///
/// A torus whose tube crosses its axis (minor radius above the major) has
/// the same two sides as a cone: its offset is exact where the parallel
/// circle's radius `major + minor cos v` is positive, the whole of a ring
/// torus.
///
/// Every other surface offsets to an [`OffsetSurface`], and the offset of
/// an offset surface adds the distances. A [`Surface`] offsets to the
/// variant of its type.
///
/// # Errors
///
/// [`SurfaceOffsetError::InvalidDistance`] when `distance` is not finite
/// or moves the surface out of finite coordinates, and
/// [`SurfaceOffsetError::NonPositiveRadius`] when a cylinder's, a
/// sphere's or a torus's minor radius would end at or below
/// `tol.confusion`.
///
/// # Examples
///
/// ```
/// use geomcore::prelude::*;
/// use geomcore::{Cylinder, Point, SurfaceOffsetError, Tolerance, Vector};
///
/// let tol = Tolerance::DEFAULT;
/// let cylinder = Cylinder::new(Point::ORIGIN, Vector::Z, 2.0).unwrap();
/// // The normal points out of the axis: a positive distance grows it.
/// assert_eq!(cylinder.offset(0.5, tol).unwrap().radius(), 2.5);
/// // The same cylinder run the other way round shrinks instead.
/// assert_eq!(cylinder.reversed_u().offset(0.5, tol).unwrap().radius(), 1.5);
/// assert_eq!(
///     cylinder.offset(-2.0, tol),
///     Err(SurfaceOffsetError::NonPositiveRadius { radius: 0.0 })
/// );
/// ```
pub trait Offset: ParametricSurface {
    /// The type of the offset surface: the surface's own type for an
    /// elementary surface, [`OffsetSurface`] for the others, [`Surface`]
    /// for a `Surface`.
    type Offset: ParametricSurface;

    /// The offset of the surface at the signed `distance` along its unit
    /// normal (see [`Offset`]).
    ///
    /// # Errors
    ///
    /// See [`Offset`].
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Self::Offset, SurfaceOffsetError>;
}

/// `distance`, checked to be finite.
fn checked(distance: f64) -> Result<f64, SurfaceOffsetError> {
    if distance.is_finite() {
        Ok(distance)
    } else {
        Err(SurfaceOffsetError::InvalidDistance)
    }
}

/// `radius`, checked to lie above the confusion tolerance.
fn positive(radius: f64, tol: Tolerance) -> Result<f64, SurfaceOffsetError> {
    if !radius.is_finite() {
        Err(SurfaceOffsetError::InvalidDistance)
    } else if radius <= tol.confusion {
        Err(SurfaceOffsetError::NonPositiveRadius { radius })
    } else {
        Ok(radius)
    }
}

/// `frame` moved by `offset`.
fn moved(frame: Frame, offset: Vector) -> Result<Frame, SurfaceOffsetError> {
    frame
        .transformed(Transform::translation(offset))
        .map_err(|_| SurfaceOffsetError::InvalidDistance)
}

impl Offset for Plane {
    type Offset = Plane;

    /// The plane moved by the distance along its normal, the direction of
    /// [`Plane::axis`]. Never fails on a finite distance.
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Plane, SurfaceOffsetError> {
        let _ = tol;
        let distance = checked(distance)?;
        let normal = self.axis().direction().vector();
        Ok(Plane::from_frame(moved(self.frame(), distance * normal)?))
    }
}

impl Offset for Cylinder {
    type Offset = Cylinder;

    /// The cylinder of the same frame whose radius is `r + d`, or `r − d`
    /// when the frame is indirect and the normal points to the axis.
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Cylinder, SurfaceOffsetError> {
        let distance = checked(distance)?;
        let frame = self.frame();
        let radius = positive(self.radius() + handedness(&frame) * distance, tol)?;
        Cylinder::from_frame(frame, radius).map_err(|_| SurfaceOffsetError::InvalidDistance)
    }
}

impl Offset for Sphere {
    type Offset = Sphere;

    /// The sphere of the same frame whose radius is `r + d`, or `r − d`
    /// when the frame is indirect and the normal points to the centre.
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Sphere, SurfaceOffsetError> {
        let distance = checked(distance)?;
        let frame = self.frame();
        let radius = positive(self.radius() + handedness(&frame) * distance, tol)?;
        Sphere::from_frame(frame, radius).map_err(|_| SurfaceOffsetError::InvalidDistance)
    }
}

impl Offset for Torus {
    type Offset = Torus;

    /// The torus of the same frame and major radius whose minor radius is
    /// `r + d`, or `r − d` when the frame is indirect and the normal
    /// points to the tube's centre circle.
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Torus, SurfaceOffsetError> {
        let distance = checked(distance)?;
        let frame = self.frame();
        let minor = positive(self.minor_radius() + handedness(&frame) * distance, tol)?;
        Torus::from_frame(frame, self.major_radius(), minor)
            .map_err(|_| SurfaceOffsetError::InvalidDistance)
    }
}

impl Offset for Cone {
    type Offset = Cone;

    /// The cone of the same half-angle whose origin moves by
    /// `−h d sin(a)` along the axis and whose reference radius becomes
    /// `R + h d cos(a)`, `h` being `1` for a direct frame and `−1` for an
    /// indirect one: the point at `(u, v)` moves by `d` along the normal
    /// `h (cos(a) ρ(u) − sin(a) z)` on the nappe of the reference circle.
    /// A reference radius below zero is kept with the frame turned half a
    /// turn about the axis and the half-angle negated, which leaves every
    /// point at its parameters. Never fails on a finite distance.
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Cone, SurfaceOffsetError> {
        let _ = tol;
        let distance = checked(distance)?;
        let frame = self.frame();
        let along = handedness(&frame) * distance;
        let half_angle = self.half_angle();
        let (sine, cosine) = half_angle.sin_cos();
        let moved = moved(frame, -along * sine * frame.z_direction().vector())?;
        let radius = self.reference_radius() + along * cosine;
        let (frame, half_angle, radius) = if radius < 0.0 {
            (moved.flipped_x().flipped_y(), -half_angle, -radius)
        } else {
            (moved, half_angle, radius)
        };
        Cone::from_frame(frame, half_angle, radius).map_err(|_| SurfaceOffsetError::InvalidDistance)
    }
}

impl Offset for ElementarySurface {
    type Offset = ElementarySurface;

    fn offset(
        &self,
        distance: f64,
        tol: Tolerance,
    ) -> Result<ElementarySurface, SurfaceOffsetError> {
        elementary_surface_dispatch!(self, s => s.offset(distance, tol).map(ElementarySurface::from))
    }
}

/// Makes each surface with no elementary offset offset to an
/// [`OffsetSurface`].
macro_rules! offset_surface {
    ($($surface:ty),+) => {$(
        impl Offset for $surface {
            type Offset = OffsetSurface;

            /// The [`OffsetSurface`] of the surface at the distance.
            fn offset(
                &self,
                distance: f64,
                tol: Tolerance,
            ) -> Result<OffsetSurface, SurfaceOffsetError> {
                let _ = tol;
                OffsetSurface::new(self.clone(), distance)
                    .map_err(|_| SurfaceOffsetError::InvalidDistance)
            }
        }
    )+};
}

offset_surface!(
    BSplineSurface,
    BezierSurface,
    ExtrusionSurface,
    RevolutionSurface,
    OffsetSurface
);

impl Offset for Surface {
    type Offset = Surface;

    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Surface, SurfaceOffsetError> {
        surface_dispatch!(self, s => s.offset(distance, tol).map(Surface::from))
    }
}

#[cfg(test)]
mod tests;
