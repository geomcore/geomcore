//! 3D curve to UV curve: the exact UV curve `c`, a curve in a surface's
//! `(u, v)` parameter space, of a 3D curve `C` lying on the surface `S`, in
//! the same parameter, so that `surface.point_at(c(t))` is
//! `curve.point_at(t)` for every `t`: `S∘c = C`. It is the inverse of
//! `uv_curve_to_3d` (`uv_curve/to_curve.rs`).
//!
//! Only a handful of curve/surface pairs admit a closed-form UV curve that
//! [`Curve2D`] can hold. On the elementary surfaces, a line or a circle
//! projects to a straight line or a circle in `(u, v)`, and every curve in a
//! plane maps to the same kind of curve in the plane's `(u, v)` (an
//! ellipse, parabola or hyperbola to its 2D counterpart, a B-spline or
//! Bézier curve to the spline of its poles' plane coordinates). On the
//! swept surfaces, an iso-curve maps to an iso-line (`swept.rs`), and on
//! B-spline and Bézier surfaces too, its parameter affine in the free one
//! (`freeform.rs`). Every
//! other pair reports [`Curve3DToUvError::NotAnalytic`]. The per-pair math and
//! failure conditions are the classic elementary-surface projections; see
//! [`ParametricSurface::curve_3d_to_uv`] for the user-facing contract.
//!
//! The pairs left without an image, and why (checked for #95):
//!
//! - An ellipse, parabola or hyperbola on a cylinder, cone, sphere or torus:
//!   a plane section of a cylinder is a sinusoid `v(u)`, of a cone a polar
//!   conic `v(u) ~ 1 / (a + b cos(u - c))`, and the other sections are
//!   quartic curves; none is a conic or a B-spline in `(u, v)`. (Circles are
//!   the exception, with the images listed on
//!   [`ParametricSurface::curve_3d_to_uv`].)
//! - A B-spline or Bézier curve on a cylinder, cone, sphere or torus: the UV
//!   curve of a rational curve is not rational in `(u, v)` (it involves
//!   `atan2`).
//! - Any curve on a B-spline or Bézier surface but those along its
//!   iso-curves (`freeform.rs`): it needs a numeric inversion; see
//!   [`curve_3d_to_uv_within`](crate::curve_3d_to_uv_within).
//! - A curve on an extrusion or revolution surface other than its
//!   iso-curves (`swept.rs`): a plane cut of an extrusion across its
//!   direction runs `v` along the profile's height over the plane, and
//!   other curves need a numeric inversion;
//!   [`curve_3d_to_uv_within`](crate::curve_3d_to_uv_within) handles them.

use crate::Direction;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::fmt;

use crate::geometry::curves::{
    BSplineCurve, BSplineCurve2D, BezierCurve, BezierCurve2D, Circle, Circle2D, Curve, Curve2D,
    Ellipse, Ellipse2D, Hyperbola, Hyperbola2D, Line, Line2D, Parabola, Parabola2D,
    ParametricCurve, ParametricCurve2D,
};
use crate::geometry::surfaces::{ElementarySurface, ParametricSurface};
use crate::math::elementary::curve::{in_period, wrap_to_turn};
use crate::math::elementary::surface::{self as elementary, Turn};
use crate::{Frame2D, Point, Point2D, Tolerance, Vector, Vector2D};

/// Error returned when a 3D curve has no exact UV curve, a curve in a
/// surface's parameter space, in the same parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Curve3DToUvError {
    /// No closed-form 2D representation exists for this curve/surface pair.
    NotAnalytic,
    /// The curve does not lie on the surface (within tolerance).
    CurveNotOnSurface,
    /// The curve runs through a pole of a sphere, where its `u` jumps by
    /// half a turn: a whole meridian. A meridian arc from pole to pole has
    /// a UV curve ([`ParametricSurface::trimmed_curve_3d_to_uv`]), and
    /// [`curve_3d_to_uv_within`](crate::curve_3d_to_uv_within) maps the
    /// whole circle within a deviation.
    ThroughPole,
}

impl fmt::Display for Curve3DToUvError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Curve3DToUvError::NotAnalytic => {
                "no closed-form 2D representation exists for this curve/surface pair"
            }
            Curve3DToUvError::CurveNotOnSurface => "the curve does not lie on the surface",
            Curve3DToUvError::ThroughPole => {
                "the curve runs through a pole of the sphere, where its u jumps: \
                 map an arc from pole to pole, or use curve_3d_to_uv_within"
            }
        };
        f.write_str(message)
    }
}

impl std::error::Error for Curve3DToUvError {}

/// Parameters at which the on-surface consistency check is sampled.
const CHECK_PARAMS: [f64; 3] = [0.0, 1.7, 4.1];

// ---- dispatchers ----

/// The exact UV curve of `curve` on `surface`, the body of
/// [`ParametricSurface::curve_3d_to_uv`] for every crate surface: the
/// closed forms live on the elementary surfaces and on the iso-curves of
/// the swept ones, and every other curve is
/// [`Curve3DToUvError::NotAnalytic`].
pub(crate) fn curve_3d_to_uv(
    surface: &impl ParametricSurface,
    curve: &Curve,
    tol: Tolerance,
) -> Result<Curve2D, Curve3DToUvError> {
    checked_curve_3d_to_uv(surface, curve, tol, OnSurfaceCheck::Sampled)
}

/// The exact UV curve of `curve` over `range` of its parameter, the
/// basis of [`ParametricSurface::trimmed_curve_3d_to_uv`]: the closed form
/// of the whole curve, checked on the surface over `range` rather than at
/// fixed parameters. A line it refuses is tried again with the angle the
/// confusion allows over its reach in `range`: a generator tilted by `a`
/// strays `a |t|` from the surface, so a tilt no whole line passes may
/// still keep an edge within the tolerance. A meridian arc of a sphere
/// maps by [`meridian_arc_to_uv`].
pub(crate) fn curve_3d_to_uv_over(
    surface: &(impl ParametricSurface + ?Sized),
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerance,
) -> Result<Curve2D, Curve3DToUvError> {
    let params = range_samples(range);
    let on_surface = |image: &Curve2D, tol: Tolerance| {
        verify_on_surface_at(
            surface,
            image,
            |t| curve.point_at(t),
            &params,
            tol,
            OnSurfaceCheck::Sampled,
        )
    };
    let whole = match surface.curve_3d_to_uv(curve, tol) {
        Err(Curve3DToUvError::ThroughPole) => {
            return meridian_arc_to_uv(surface, curve, range, tol, OnSurfaceCheck::Sampled);
        }
        Ok(image) => match on_surface(&image, tol) {
            Ok(()) => return Ok(image),
            Err(error) => Err(error),
        },
        Err(error) => Err(error),
    };
    if let Some(freeform) = surface.as_bspline() {
        // A piece of a longer curve may run along an iso-curve.
        return whole
            .or_else(|error| freeform::iso_curve(freeform, curve, range, tol).map_err(|_| error));
    }
    let Curve::Line(_) = curve else { return whole };
    let reach = range.0.abs().max(range.1.abs());
    let over_reach = Tolerance {
        angular: tol.angular_for_extent(reach),
        ..tol
    };
    // The check above is the one that counts here: over the range, at `tol`.
    match checked_curve_3d_to_uv(surface, curve, over_reach, OnSurfaceCheck::Skipped) {
        Ok(image) => on_surface(&image, tol).map(|()| image),
        Err(_) => whole,
    }
}

/// Parameters a closed form over `range` is checked at: its ends and three
/// points inside, off any symmetry of the range.
fn range_samples((start, end): (f64, f64)) -> [f64; 5] {
    [0.0, 0.31, 0.5, 0.77, 1.0].map(|f| start + (end - start) * f)
}

/// Whether a closed form checks that the curve lies on the surface.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OnSurfaceCheck {
    /// The curve is sampled through its image (see [`verify_on_surface`]).
    Sampled,
    /// The curve is known to lie on the surface, as the curves an exact
    /// intersection solver builds on it.
    Skipped,
}

/// [`curve_3d_to_uv`], the on-surface check sampled or skipped.
pub(crate) fn checked_curve_3d_to_uv(
    surface: &(impl ParametricSurface + ?Sized),
    curve: &Curve,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let Some(surface) = surface.as_elementary() else {
        return curve_on_non_elementary(surface, curve, tol, check);
    };
    match curve {
        Curve::Line(line) => line_on_surface(line, &surface, tol, check),
        Curve::Circle(circle) => circle_on_surface(circle, &surface, tol, check),
        Curve::Ellipse(ellipse) => ellipse_on_surface(ellipse, &surface, tol, check),
        Curve::Parabola(parabola) => parabola_on_surface(parabola, &surface, tol, check),
        Curve::Hyperbola(hyperbola) => hyperbola_on_surface(hyperbola, &surface, tol, check),
        Curve::BSpline(bspline) => bspline_on_surface(bspline, &surface, tol, check),
        Curve::Bezier(bezier) => bezier_on_surface(bezier, &surface, tol, check),
        // No closed form in the parameters of any surface.
        Curve::QuarticBranch(_) => Err(Curve3DToUvError::NotAnalytic),
    }
}

/// The UV curve of `curve` on a surface that is not elementary: an
/// iso-curve of a B-spline or Bézier surface over the curve's bounds
/// (`freeform.rs`), or of an extrusion or a revolution (`swept.rs`). Out
/// of line, so the elementary dispatch that calls it stays small enough
/// to inline into the intersection routing.
#[inline(never)]
fn curve_on_non_elementary(
    surface: &(impl ParametricSurface + ?Sized),
    curve: &Curve,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    match surface.as_bspline() {
        // Recognized on samples checked against the curve, whatever `check`.
        Some(freeform) => freeform::iso_curve(freeform, curve, curve.bounds(), tol),
        None => swept::curve_on_swept(surface, curve, tol, check),
    }
}

/// Computes the analytic 2D image of `line` on `surface`, or an error.
fn line_on_surface(
    line: &Line,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let uv_curve = match surface {
        ElementarySurface::Plane(plane) => line_on_plane(line, plane.frame()),
        ElementarySurface::Cylinder(cyl) => line_on_cylinder(line, cyl.frame(), tol),
        ElementarySurface::Cone(cone) => line_on_cone(
            line,
            cone.frame(),
            cone.reference_radius(),
            cone.half_angle(),
            tol,
        ),
        // A line has no closed-form 2D image on these surfaces.
        ElementarySurface::Sphere(_) | ElementarySurface::Torus(_) => {
            return Err(Curve3DToUvError::NotAnalytic);
        }
    }?;

    finish_line(surface, uv_curve, |t| line.point_at(t), tol, check)
}

/// Computes the analytic 2D image of `circle` on `surface`, or an error.
fn circle_on_surface(
    circle: &Circle,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    match surface {
        ElementarySurface::Plane(plane) => {
            let circle2d = circle_on_plane(circle, plane.frame(), tol)?;
            verify_on_surface(
                surface,
                &Curve2D::Circle(circle2d),
                |t| circle.point_at(t),
                tol,
                check,
            )?;
            // A circle on a plane maps to a circle; no window normalization.
            Ok(Curve2D::Circle(circle2d))
        }
        ElementarySurface::Cylinder(cyl) => {
            let uv_curve = circle_on_cylinder(circle, cyl.frame(), tol)?;
            finish_line(surface, uv_curve, |t| circle.point_at(t), tol, check)
        }
        ElementarySurface::Cone(cone) => {
            let uv_curve = circle_on_cone(
                circle,
                cone.frame(),
                cone.reference_radius(),
                cone.half_angle(),
                tol,
            )?;
            finish_line(surface, uv_curve, |t| circle.point_at(t), tol, check)
        }
        ElementarySurface::Sphere(sphere) => {
            if is_meridian(circle, sphere.frame(), tol) {
                // Through both poles: no line within the `v` bounds holds it.
                let on_sphere = (circle.radius() - sphere.radius()).abs() <= tol.confusion;
                return Err(if on_sphere || check == OnSurfaceCheck::Skipped {
                    Curve3DToUvError::ThroughPole
                } else {
                    Curve3DToUvError::CurveNotOnSurface
                });
            }
            let uv_curve = circle_on_sphere(circle, sphere.frame(), tol)?;
            finish_line(surface, uv_curve, |t| circle.point_at(t), tol, check)
        }
        ElementarySurface::Torus(torus) => {
            let uv_curve = circle_on_torus(
                circle,
                torus.frame(),
                torus.major_radius(),
                torus.minor_radius(),
                tol,
            )?;
            finish_line(surface, uv_curve, |t| circle.point_at(t), tol, check)
        }
    }
}

/// The frame of `surface` if it is a plane. Every other surface has no
/// closed-form image for an ellipse, parabola, hyperbola or spline (see
/// the module docs), so those pairs report
/// [`Curve3DToUvError::NotAnalytic`].
fn plane_frame(surface: &ElementarySurface) -> Result<crate::Frame, Curve3DToUvError> {
    match surface {
        ElementarySurface::Plane(plane) => Ok(plane.frame()),
        ElementarySurface::Cylinder(_)
        | ElementarySurface::Cone(_)
        | ElementarySurface::Sphere(_)
        | ElementarySurface::Torus(_) => Err(Curve3DToUvError::NotAnalytic),
    }
}

/// Computes the analytic 2D image of `ellipse` on `surface`, or an error.
fn ellipse_on_surface(
    ellipse: &Ellipse,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let plane = plane_frame(surface)?;
    let frame = conic_frame_on_plane(ellipse.frame(), plane, ellipse.major_radius(), tol)?;
    let image = Ellipse2D::from_frame(frame, ellipse.major_radius(), ellipse.minor_radius())
        .expect("ellipse radii are valid by construction");
    let uv_curve = Curve2D::Ellipse(image);
    verify_on_surface(surface, &uv_curve, |t| ellipse.point_at(t), tol, check)?;
    Ok(uv_curve)
}

/// Computes the analytic 2D image of `parabola` on `surface`, or an error.
fn parabola_on_surface(
    parabola: &Parabola,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let plane = plane_frame(surface)?;
    // A parabola is unbounded: it reaches across the model.
    let frame = conic_frame_on_plane(parabola.frame(), plane, f64::INFINITY, tol)?;
    let image = Parabola2D::from_frame(frame, parabola.focal_distance())
        .expect("parabola focal distance is valid by construction");
    let uv_curve = Curve2D::Parabola(image);
    verify_on_surface(surface, &uv_curve, |t| parabola.point_at(t), tol, check)?;
    Ok(uv_curve)
}

/// Computes the analytic 2D image of `hyperbola` on `surface`, or an error.
fn hyperbola_on_surface(
    hyperbola: &Hyperbola,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let plane = plane_frame(surface)?;
    // A hyperbola is unbounded: it reaches across the model.
    let frame = conic_frame_on_plane(hyperbola.frame(), plane, f64::INFINITY, tol)?;
    let image = Hyperbola2D::from_frame(frame, hyperbola.major_radius(), hyperbola.minor_radius())
        .expect("hyperbola radii are valid by construction");
    let uv_curve = Curve2D::Hyperbola(image);
    verify_on_surface(surface, &uv_curve, |t| hyperbola.point_at(t), tol, check)?;
    Ok(uv_curve)
}

/// Computes the analytic 2D image of `curve` on `surface`, or an error.
fn bspline_on_surface(
    curve: &BSplineCurve,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let image = spline_on_plane(curve, plane_frame(surface)?, tol)?;
    let uv_curve = Curve2D::BSpline(image);
    verify_spline(surface, &uv_curve, curve, tol, check)?;
    Ok(uv_curve)
}

/// Computes the analytic 2D image of `curve` on `surface`, or an error.
fn bezier_on_surface(
    curve: &BezierCurve,
    surface: &ElementarySurface,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    let image = spline_on_plane(curve.bspline(), plane_frame(surface)?, tol)?;
    let uv_curve = Curve2D::Bezier(BezierCurve2D::from_span(image));
    verify_spline(surface, &uv_curve, curve, tol, check)?;
    Ok(uv_curve)
}

/// Verifies the UV curve of a spline across the spline's domain rather
/// than at the fixed conic sample parameters, since the image has the
/// curve's own knots.
fn verify_spline(
    surface: &ElementarySurface,
    uv_curve: &Curve2D,
    curve: &impl ParametricCurve,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<(), Curve3DToUvError> {
    let (first, last) = curve.bounds();
    let params: Vec<f64> = [0.0, 0.31, 0.77, 1.0]
        .iter()
        .map(|f| first + (last - first) * f)
        .collect();
    verify_on_surface_at(
        surface,
        uv_curve,
        |t| curve.point_at(t),
        &params,
        tol,
        check,
    )
}

/// Verifies on-surface consistency, then normalizes the UV curve's value at
/// `t = 0` into the surface's canonical parameter window.
fn finish_line(
    surface: &ElementarySurface,
    uv_curve: Line2D,
    curve_point: impl Fn(f64) -> Point,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    verify_on_surface(surface, &Curve2D::Line(uv_curve), curve_point, tol, check)?;
    Ok(Curve2D::Line(normalize_line2d_at_zero(uv_curve, surface)))
}

// ---- on-surface verification ----

/// Checks that `surface(uv_curve(t))` is within `tol.confusion` of
/// `curve(t)` at the sample parameters.
///
/// This is a geomcore addition on top of the raw projection: the projection
/// math assumes the curve already lies on the surface, so an off-surface curve
/// would otherwise silently produce a wrong-but-plausible 2D image. Far from
/// the origin the distance cannot be measured more finely than the
/// coordinates' rounding, so the tolerance is at least a few ulps of them.
fn verify_on_surface(
    surface: &ElementarySurface,
    uv_curve: &Curve2D,
    curve_point: impl Fn(f64) -> Point,
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<(), Curve3DToUvError> {
    verify_on_surface_at(surface, uv_curve, curve_point, &CHECK_PARAMS, tol, check)
}

/// [`verify_on_surface`] at the given sample parameters.
fn verify_on_surface_at(
    surface: &(impl ParametricSurface + ?Sized),
    uv_curve: &Curve2D,
    curve_point: impl Fn(f64) -> Point,
    params: &[f64],
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<(), Curve3DToUvError> {
    if check == OnSurfaceCheck::Skipped {
        return Ok(());
    }
    let mut coordinate: f64 = 0.0;
    for &t in params {
        let p = curve_point(t);
        coordinate = coordinate.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
    }
    let tolerance = tol.confusion.max(16.0 * f64::EPSILON * coordinate);

    for &t in params {
        let uv = uv_curve.point_at(t);
        let on_surface = surface.point_at(uv.x, uv.y);
        if on_surface.distance(curve_point(t)) > tolerance {
            return Err(Curve3DToUvError::CurveNotOnSurface);
        }
    }
    Ok(())
}

// ---- plane ----

/// 2D image of a line lying in a plane: local x/y coordinates of the origin
/// and the projected (renormalized) direction.
fn line_on_plane(line: &Line, frame: crate::Frame) -> Result<Line2D, Curve3DToUvError> {
    let origin = plane_coordinates(frame, line.origin());
    let d = line.direction();
    let dir = Vector2D::new(d.dot(frame.x_direction()), d.dot(frame.y_direction()));
    // A near-zero projected direction means the line points out of the plane,
    // i.e. it is not on the surface.
    let dir = dir
        .normalized()
        .ok_or(Curve3DToUvError::CurveNotOnSurface)?;
    Line2D::new(origin, dir).map_err(|_| Curve3DToUvError::CurveNotOnSurface)
}

/// 2D image of a circle lying in a plane: see [`conic_frame_on_plane`], with
/// the radius preserved. The circle's normal must turn onto the plane's
/// while moving it by at most the confusion tolerance.
fn circle_on_plane(
    circle: &Circle,
    frame: crate::Frame,
    tol: Tolerance,
) -> Result<Circle2D, Curve3DToUvError> {
    let frame2 = conic_frame_on_plane(circle.frame(), frame, circle.radius(), tol)?;
    Ok(Circle2D::from_frame(frame2, circle.radius())
        .expect("circle radius is non-negative by construction"))
}

/// 2D image of the frame of a planar curve (circle, ellipse, parabola or
/// hyperbola) lying in the plane `plane`: the frame's origin and x direction
/// mapped to local plane coordinates, its y direction the perpendicular on
/// the side the curve's own y direction maps to. The 2D curve built on it
/// with the same radii or focal distance has the 3D curve's parametrization.
///
/// The frame's normal must turn onto the plane's moving the curve by at
/// most the confusion tolerance across `extent`, how far the curve reaches
/// from its origin (infinite for an unbounded curve). Either frame may be
/// indirect.
fn conic_frame_on_plane(
    conic: crate::Frame,
    plane: crate::Frame,
    extent: f64,
    tol: Tolerance,
) -> Result<Frame2D, Curve3DToUvError> {
    if !conic
        .axis()
        .is_parallel(plane.axis(), tol.angular_for_extent(extent))
    {
        return Err(Curve3DToUvError::CurveNotOnSurface);
    }
    let origin = plane_coordinates(plane, conic.origin());
    let x_dir = plane_components(plane, conic.x_direction());
    let mapped_y = plane_components(plane, conic.y_direction());
    let y_dir = if mapped_y.dot(x_dir.perpendicular()) > 0.0 {
        x_dir.perpendicular()
    } else {
        -x_dir.perpendicular()
    };
    Frame2D::new(origin, x_dir, y_dir).map_err(|_| Curve3DToUvError::CurveNotOnSurface)
}

/// 2D image of a B-spline or Bézier curve lying in a plane: the same spline
/// over the poles' local plane coordinates (an affine map, so exact), with
/// knots, multiplicities, weights and periodicity unchanged. Every pole must
/// lie on the plane: a curve lies in a plane exactly when its control
/// polygon does.
fn spline_on_plane(
    spline: &BSplineCurve,
    frame: crate::Frame,
    tol: Tolerance,
) -> Result<BSplineCurve2D, Curve3DToUvError> {
    let normal = frame.z_direction();
    let mut coordinate: f64 = 0.0;
    for pole in spline.poles() {
        coordinate = coordinate
            .max(pole.x.abs())
            .max(pole.y.abs())
            .max(pole.z.abs());
    }
    let tolerance = tol.confusion.max(16.0 * f64::EPSILON * coordinate);
    // The distance to the plane through its frame, the frame the poles are
    // mapped by below: no `Plane` is in scope for `Plane::signed_distance`.
    if spline
        .poles()
        .iter()
        .any(|&pole| (pole - frame.origin()).dot(normal).abs() > tolerance)
    {
        return Err(Curve3DToUvError::CurveNotOnSurface);
    }
    Ok(spline.mapped(|pole| plane_coordinates(frame, pole)))
}

/// Local (x, y) coordinates of `p` in the plane `frame`.
fn plane_coordinates(frame: crate::Frame, p: Point) -> Point2D {
    let d = p - frame.origin();
    Point2D::new(d.dot(frame.x_direction()), d.dot(frame.y_direction()))
}

/// Local (x, y) components of the direction `d` in the plane `frame`.
fn plane_components(frame: crate::Frame, d: Direction) -> Vector2D {
    Vector2D::new(d.dot(frame.x_direction()), d.dot(frame.y_direction()))
}

// ---- cylinder ----

/// 2D image of a line on a cylinder: succeeds only when the line is parallel
/// to the cylinder axis (a vertical iso-`u` line in `(u, v)`).
fn line_on_cylinder(
    line: &Line,
    frame: crate::Frame,
    tol: Tolerance,
) -> Result<Line2D, Curve3DToUvError> {
    let axis = frame.z_direction();
    if !line.direction().is_parallel(axis, tol.angular) {
        return Err(Curve3DToUvError::NotAnalytic);
    }
    let (x, y, z) = frame.local_coordinates(line.origin());
    let u = angle_or_zero(y, x);
    let v = z;
    let sign = if line.direction().dot(axis) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    Line2D::new(Point2D::new(u, v), Vector2D::new(0.0, sign))
        .map_err(|_| Curve3DToUvError::NotAnalytic)
}

/// 2D image of a circle on a cylinder: succeeds only when the circle's normal
/// is parallel to the cylinder axis (a horizontal iso-`v` line in `(u, v)`).
fn circle_on_cylinder(
    circle: &Circle,
    frame: crate::Frame,
    tol: Tolerance,
) -> Result<Line2D, Curve3DToUvError> {
    let axis = frame.z_direction();
    let normal = circle.normal();
    if !axis.is_parallel(normal, tol.angular_for_extent(circle.radius())) {
        return Err(Curve3DToUvError::NotAnalytic);
    }
    let u = frame_angle(frame, circle.frame().x_direction());
    let v = (circle.center() - frame.origin()).dot(axis);
    let du = if normal.dot(angular_axis(frame)) > 0.0 {
        1.0
    } else {
        -1.0
    };
    Line2D::new(Point2D::new(u, v), Vector2D::new(du, 0.0))
        .map_err(|_| Curve3DToUvError::NotAnalytic)
}

// ---- cone ----

/// 2D image of a line on a cone: succeeds only when the line is a generator
/// (parallel to the `v`-isoline through its own foot point).
fn line_on_cone(
    line: &Line,
    frame: crate::Frame,
    ref_r: f64,
    half_angle: f64,
    tol: Tolerance,
) -> Result<Line2D, Curve3DToUvError> {
    let apex = cone_apex(frame, ref_r, half_angle);
    let mut foot = line.origin();
    let mut delta_v = 0.0;
    if foot.distance(apex) < tol.confusion {
        // At the apex the v-isoline is degenerate; step from the apex along
        // the line to get a well-defined foot point and remember the unit
        // shift to undo. From the apex itself, a line through a point
        // within confusion of it maps onto the generator along it.
        foot = apex + line.direction();
        delta_v = 1.0;
    }
    let (u, v) = elementary::cone_inversion(&frame, ref_r, half_angle, foot).parameters();
    let sv = elementary::cone_derivative(&frame, ref_r, Turn::of(half_angle), Turn::of(u), v, 0, 1);
    if !line
        .direction()
        .is_parallel(Direction::from_unit_vector(sv), tol.angular)
    {
        return Err(Curve3DToUvError::NotAnalytic);
    }
    let sign = if line.direction().dot(sv) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    Line2D::new(
        Point2D::new(u, v - delta_v * sign),
        Vector2D::new(0.0, sign),
    )
    .map_err(|_| Curve3DToUvError::NotAnalytic)
}

/// 2D image of a circle on a cone: succeeds only when the circle's normal is
/// parallel to the cone axis (a horizontal iso-`v` line in `(u, v)`).
fn circle_on_cone(
    circle: &Circle,
    frame: crate::Frame,
    ref_r: f64,
    half_angle: f64,
    tol: Tolerance,
) -> Result<Line2D, Curve3DToUvError> {
    let axis = frame.z_direction();
    let normal = circle.normal();
    if !axis.is_parallel(normal, tol.angular_for_extent(circle.radius())) {
        return Err(Curve3DToUvError::NotAnalytic);
    }
    let cf = circle.frame();
    let x = frame.x_direction().dot(cf.x_direction());
    let y = frame.y_direction().dot(cf.x_direction());
    let z = (circle.center() - frame.origin()).dot(axis);
    let u = if x.abs() <= tol.angular && y.abs() <= tol.angular {
        0.0
    } else if -ref_r > z * half_angle.tan() {
        // Below the apex the point lies on the opposite nappe, so `u` is
        // measured from the mirrored branch.
        wrap_to_turn((-y).atan2(-x))
    } else {
        wrap_to_turn(y.atan2(x))
    };
    let v = z / half_angle.cos();
    let du = if normal.dot(angular_axis(frame)) > 0.0 {
        1.0
    } else {
        -1.0
    };
    Line2D::new(Point2D::new(u, v), Vector2D::new(du, 0.0))
        .map_err(|_| Curve3DToUvError::NotAnalytic)
}

/// The cone's apex point in world coordinates: the axis point where the
/// section radius shrinks to zero.
fn cone_apex(frame: crate::Frame, ref_r: f64, half_angle: f64) -> Point {
    let v_apex = -ref_r / half_angle.sin();
    frame.origin() + (v_apex * half_angle.cos()) * frame.z_direction()
}

// ---- sphere ----

/// 2D image of a circle on a sphere: succeeds only for a parallel
/// (horizontal circle). A meridian is refused before (see [`is_meridian`]).
fn circle_on_sphere(
    circle: &Circle,
    frame: crate::Frame,
    tol: Tolerance,
) -> Result<Line2D, Curve3DToUvError> {
    let z = frame.z_direction();
    let cf = circle.frame();
    // A tilt of angle `a` moves the circle's points by up to `radius * a`.
    let r = circle.radius();
    let is_iso_v = r * cf.x_direction().dot(z).abs() <= tol.confusion
        && r * cf.y_direction().dot(z).abs() <= tol.confusion;
    if is_iso_v {
        sphere_parallel(circle, frame)
    } else {
        Err(Curve3DToUvError::NotAnalytic)
    }
}

/// Whether `circle` is a great circle through the poles of the sphere of
/// `frame`: centred on it, its plane holding the axis.
fn is_meridian(circle: &Circle, frame: crate::Frame, tol: Tolerance) -> bool {
    // A tilt of angle `a` moves the circle's points by up to `radius * a`.
    circle.radius() * circle.normal().dot(frame.z_direction()).abs() <= tol.confusion
        && circle.center().distance(frame.origin()) <= tol.confusion
}

/// The UV curve of a meridian of `surface`, a sphere, over `range` of its
/// parameter: the line along `v` of the half of the meridian `range` lies
/// on, from pole to pole at most. [`Curve3DToUvError::ThroughPole`] when
/// `range` runs through a pole, or `curve` is no meridian of a sphere.
#[cold]
#[inline(never)]
pub(crate) fn meridian_arc_to_uv(
    surface: &(impl ParametricSurface + ?Sized),
    curve: &Curve,
    (start, end): (f64, f64),
    tol: Tolerance,
    check: OnSurfaceCheck,
) -> Result<Curve2D, Curve3DToUvError> {
    // The curve is checked first: the surface's kind is a copy of it.
    let Curve::Circle(circle) = curve else {
        return Err(Curve3DToUvError::ThroughPole);
    };
    let Some(ElementarySurface::Sphere(sphere)) = surface.as_elementary() else {
        return Err(Curve3DToUvError::ThroughPole);
    };
    let frame = sphere.frame();
    if !is_meridian(circle, frame, tol) {
        return Err(Curve3DToUvError::ThroughPole);
    }
    // On a meridian `v` runs at one radian per radian of the circle's
    // angle, up or down by the turn of the circle.
    let middle = 0.5 * (start + end);
    let at = sphere_parameters(
        frame,
        (circle.point_at(middle) - circle.center()) * (1.0 / circle.radius()),
    );
    let rising = circle.derivative(middle, 1).dot(frame.z_direction()) >= 0.0;
    let slope = if rising { 1.0 } else { -1.0 };
    let reach = 0.5 * (end - start).abs();
    // The arc's ends may sit on the poles, within the angle `confusion`
    // subtends.
    let slack = tol.confusion / sphere.radius();
    if at.y.abs() + reach > FRAC_PI_2 + slack {
        return Err(Curve3DToUvError::ThroughPole);
    }
    let origin = Point2D::new(in_period(at.x, 0.0, TAU), at.y - slope * middle);
    let line = Line2D::new(origin, Vector2D::new(0.0, slope)).expect("a unit direction along v");
    let uv_curve = Curve2D::Line(line);
    verify_on_surface_at(
        surface,
        &uv_curve,
        |t| circle.point_at(t),
        &[start, middle, end],
        tol,
        check,
    )?;
    Ok(uv_curve)
}

/// Parallel (iso-`v`) image: a horizontal line in `(u, v)` at constant
/// latitude, running in `+u` or `-u` by the circle's orientation.
fn sphere_parallel(circle: &Circle, frame: crate::Frame) -> Result<Line2D, Curve3DToUvError> {
    let z = frame.z_direction();
    let cf = circle.frame();
    let u = frame_angle(frame, cf.x_direction());
    // The latitude of the parallel's point at its height and radius (the
    // circle's own radius is the parallel's radius, not the sphere's).
    let height = (circle.center() - frame.origin()).dot(z);
    let across = circle.radius();
    let v = angle_from_height(height, across, (height * height + across * across).sqrt());
    let du = if circle.normal().dot(angular_axis(frame)) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    Line2D::new(Point2D::new(u, v), Vector2D::new(du, 0.0))
        .map_err(|_| Curve3DToUvError::NotAnalytic)
}

/// Local sphere `(u, v)` of a unit direction `dir` seen from the sphere frame.
fn sphere_parameters(frame: crate::Frame, dir: Vector) -> Point2D {
    let x = dir.dot(frame.x_direction());
    let y = dir.dot(frame.y_direction());
    let z = dir.dot(frame.z_direction());
    let u = angle_or_zero(y, x);
    let v = z.clamp(-1.0, 1.0).asin();
    Point2D::new(u, v)
}

/// The angle of the point `(across, height)` on a circle of `radius`
/// about the origin, in `[-π, π]`, as `height.atan2(across)` but at half
/// its cost: `asin` of the smaller of the two over the radius, which is
/// well conditioned. Near `±π/2`, `asin` of the height would move the
/// angle by the square root of the height's rounding, so the angle there
/// is `π/2` less `asin` of the part across.
fn angle_from_height(height: f64, across: f64, radius: f64) -> f64 {
    let sine = height / radius;
    if sine.abs() > FRAC_1_SQRT_2 {
        let cosine = (across / radius).clamp(-1.0, 1.0);
        return (FRAC_PI_2 - cosine.asin()).copysign(height);
    }
    let angle = sine.asin();
    if across >= 0.0 {
        angle
    } else {
        PI.copysign(height) - angle
    }
}

// ---- torus ----

/// 2D image of a circle on a torus: succeeds for a toroidal circle (normal
/// parallel to the torus axis, running around the ring in `u` at fixed `v`)
/// or a poloidal circle (a meridian around the tube, running in `v` at fixed
/// `u`).
fn circle_on_torus(
    circle: &Circle,
    frame: crate::Frame,
    maj: f64,
    min: f64,
    tol: Tolerance,
) -> Result<Line2D, Curve3DToUvError> {
    let z = frame.z_direction();
    let oc = circle.center() - frame.origin();
    let normal = circle.normal();

    let is_toroidal = oc.magnitude() < tol.confusion
        || z.is_parallel(normal, tol.angular_for_extent(circle.radius()));

    if is_toroidal {
        torus_toroidal(circle, frame, maj, min)
    } else {
        torus_poloidal(circle, frame)
    }
}

/// Toroidal image (the circle runs around the ring at fixed poloidal angle
/// `v`): a horizontal line in `(u, v)`. The `v` angle is that of the
/// circle's point in the tube's cross-section, from its radius past the
/// major radius and its height above the equator.
fn torus_toroidal(
    circle: &Circle,
    frame: crate::Frame,
    maj: f64,
    min: f64,
) -> Result<Line2D, Curve3DToUvError> {
    let z = frame.z_direction();
    let cf = circle.frame();
    let mut p1 = torus_eval_u(frame, cf.x_direction());
    let mut p2 = torus_eval_u(frame, cf.y_direction());

    // The point of the tube's circle at height `h` and radius `ρ` from the
    // axis sits at `(ρ - major, h) = minor (cos v, sin v)`.
    let oc = circle.center() - frame.origin();
    let v = wrap_to_turn(angle_from_height(oc.dot(z), circle.radius() - maj, min));
    p1.y = v;
    p2.y = v;

    let mut v2d = p2 - p1;
    if (p1.x - p2.x).abs() > PI {
        v2d = -v2d;
    }
    let dir = v2d.normalized().ok_or(Curve3DToUvError::NotAnalytic)?;
    if p1.x < 0.0 {
        p1.x += TAU;
    }
    Line2D::new(p1, dir).map_err(|_| Curve3DToUvError::NotAnalytic)
}

/// Poloidal image (meridian circle at fixed toroidal angle `u`): a vertical
/// line in `(u, v)`.
fn torus_poloidal(circle: &Circle, frame: crate::Frame) -> Result<Line2D, Curve3DToUvError> {
    let z = frame.z_direction();
    let oc = circle.center() - frame.origin();
    let cf = circle.frame();
    let u = frame_angle(frame, oc);
    let mut v1 = oc.angle_with_reference(cf.x_direction(), oc.cross(z));
    if v1 < 0.0 {
        v1 += TAU;
    }
    let mut dir = Vector2D::Y;
    if oc.cross(z).dot(cf.x_direction().cross(cf.y_direction())) < 0.0 {
        dir = -dir;
    }
    Line2D::new(Point2D::new(u, v1), dir).map_err(|_| Curve3DToUvError::NotAnalytic)
}

/// Toroidal `u` of a unit direction: the angle of its projection into the
/// torus's equatorial plane, with the `v` slot left at zero for the caller.
fn torus_eval_u(frame: crate::Frame, dir: Direction) -> Point2D {
    let x = dir.dot(frame.x_direction());
    let y = dir.dot(frame.y_direction());
    Point2D::new(angle_or_zero(y, x), 0.0)
}

// ---- frame angles ----

/// The direction about which the angle `u` of a surface placed by `frame`
/// turns counterclockwise: `x × y`, the frame's z direction on a direct
/// frame and its negation on an indirect one.
fn angular_axis(frame: crate::Frame) -> Vector {
    frame.x_direction().cross(frame.y_direction())
}

/// The angle of `direction` about the frame's z axis, measured from its x
/// direction towards its y direction and wrapped into `[0, 2π)`, whatever
/// the frame's handedness.
fn frame_angle(frame: crate::Frame, direction: impl Into<Vector>) -> f64 {
    let direction = direction.into();
    angle_or_zero(
        direction.dot(frame.y_direction()),
        direction.dot(frame.x_direction()),
    )
}

// ---- normalization ----

/// Shifts `line`'s value at `t = 0` into `surface`'s canonical parameter
/// window: each periodic direction wrapped by period multiples into
/// `[start, start + period)` from the start of its bounds. On a sphere only
/// a parallel gets here, which never reaches a pole.
fn normalize_line2d_at_zero(line: Line2D, surface: &ElementarySurface) -> Line2D {
    let at_zero = line.point_at(0.0);
    let wrapped = |value: f64, start: f64, period: Option<f64>| {
        period.map_or(value, |period| in_period(value, start, start + period))
    };
    let u = wrapped(at_zero.x, surface.u_bounds().0, surface.u_period());
    let v = wrapped(at_zero.y, surface.v_bounds().0, surface.v_period());
    if (u, v) == (at_zero.x, at_zero.y) {
        return line;
    }
    translate_line(line, u - at_zero.x, v - at_zero.y)
}

/// Translates a 2D line's origin by `(du, dv)`, keeping its direction.
fn translate_line(line: Line2D, du: f64, dv: f64) -> Line2D {
    let o = line.origin();
    Line2D::new(Point2D::new(o.x + du, o.y + dv), line.direction())
        .expect("translation preserves the unit direction")
}

// ---- small helpers ----

/// `atan2(y, x)` wrapped into `[0, 2π)`, returning `0` when both inputs are
/// below the parametric-space tolerance (the angle is then undefined).
fn angle_or_zero(y: f64, x: f64) -> f64 {
    if x.abs() < Tolerance::DEFAULT.parametric && y.abs() < Tolerance::DEFAULT.parametric {
        0.0
    } else {
        wrap_to_turn(y.atan2(x))
    }
}

mod freeform;
mod swept;

#[cfg(test)]
mod tests;
