//! The domain a numeric search runs over on a curve or on a surface
//! direction, read from the shape's bounds and period.

use crate::geometry::curves::ParametricCurve;
use crate::geometry::surfaces::ParametricSurface;
use crate::math::parameter_domain::{ParameterDomain, Way};
use crate::math::parameter_range::ParameterRange;
use crate::{Point, Tolerance, Vector};

/// The domain of `curve`.
pub(crate) fn curve_domain<C: ParametricCurve + ?Sized>(curve: &C) -> ParameterDomain {
    ParameterRange::new(curve.bounds(), curve.period()).search_domain()
}

/// The domain of the `u` direction of `surface`.
pub(crate) fn u_domain<S: ParametricSurface + ?Sized>(surface: &S) -> ParameterDomain {
    ParameterRange::new(surface.u_bounds(), surface.u_period()).search_domain()
}

/// The domain of the `v` direction of `surface`.
pub(crate) fn v_domain<S: ParametricSurface + ?Sized>(surface: &S) -> ParameterDomain {
    ParameterRange::new(surface.v_bounds(), surface.v_period()).search_domain()
}

/// The domain of `curve`, read as one turn where its ends meet, with a
/// period or without.
pub(crate) fn curve_turn<C: ParametricCurve + ?Sized>(
    curve: &C,
    tol: Tolerance,
) -> ParameterDomain {
    let domain = curve_domain(curve);
    if domain.is_finite() && !domain.is_periodic() && curve.is_closed(tol) {
        domain.as_a_turn()
    } else {
        domain
    }
}

/// The way along `curve` from one parameter to another, across its seam
/// where it is closed and that is shorter.
pub(crate) fn curve_way<C: ParametricCurve + ?Sized>(
    curve: &C,
    from: f64,
    to: f64,
    tol: Tolerance,
) -> Way {
    curve_domain(curve).way(from, to, || curve.is_closed(tol))
}

/// The ways along both directions of `surface` from the parameters `from`
/// to `to`, each across the seam where the surface is closed in it and
/// that is shorter.
pub(crate) fn surface_ways<S: ParametricSurface + ?Sized>(
    surface: &S,
    from: [f64; 2],
    to: [f64; 2],
    tol: Tolerance,
) -> [Way; 2] {
    [
        u_domain(surface).way(from[0], to[0], || surface.is_u_closed(tol)),
        v_domain(surface).way(from[1], to[1], || surface.is_v_closed(tol)),
    ]
}

/// Whether the distance from `curve` to `point`, least at `parameter` on
/// one side, does not fall on past the seam: at an end of a closed curve
/// the curve runs on from its other end, so the end is a minimum only
/// where the other end is one too. True away from the ends and on an open
/// curve, whose ends are its borders.
pub(crate) fn curve_minimum_holds_at_seam<C: ParametricCurve + ?Sized>(
    curve: &C,
    parameter: f64,
    point: Point,
    tol: Tolerance,
) -> bool {
    curve_domain(curve)
        .opposite_end(parameter)
        .filter(|_| curve.is_closed(tol))
        .is_none_or(|end| {
            let (on_curve, along) = curve.first_derivatives(end);
            !falls_inward(end < parameter, on_curve - point, along, tol)
        })
}

/// [`curve_minimum_holds_at_seam`] in both directions of `surface`.
pub(crate) fn surface_minimum_holds_at_seams<S: ParametricSurface + ?Sized>(
    surface: &S,
    parameters: [f64; 2],
    point: Point,
    tol: Tolerance,
) -> bool {
    let domains = [u_domain(surface), v_domain(surface)];
    (0..2).all(|i| {
        domains[i]
            .opposite_end(parameters[i])
            .filter(|_| match i {
                0 => surface.is_u_closed(tol),
                _ => surface.is_v_closed(tol),
            })
            .is_none_or(|end| {
                let mut across = parameters;
                across[i] = end;
                let (on_surface, along) = surface.first_derivatives(across[0], across[1]);
                !falls_inward(end < parameters[i], on_surface - point, along[i], tol)
            })
    })
}

/// Whether the length of `residual` falls from an end of a domain into
/// it, its start or its end, by more than `tol.confusion` per unit length
/// times that length: the measure a minimum is stationary to.
fn falls_inward(at_start: bool, residual: Vector, along: Vector, tol: Tolerance) -> bool {
    let rate = residual.dot(along);
    let inward = if at_start { rate } else { -rate };
    inward < -tol.confusion * along.magnitude()
}
