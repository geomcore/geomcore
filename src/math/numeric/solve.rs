//! Small iterative solvers: Newton, Brent, and 2x2 to 4x4 linear
//! systems.
//!
//! All routines are allocation-free and take plain closures and stack
//! arrays. The root finders report `None` (rather than a best effort)
//! when they do not converge — callers seed them densely and keep the
//! best converged candidate; the polishing and minimising routines never
//! fail and return their best iterate.

/// Solve the 2x2 system `a*x = b`, or `None` when near-singular.
pub(crate) fn solve_2x2(a: [[f64; 2]; 2], b: [f64; 2], tol: f64) -> Option<[f64; 2]> {
    let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    let scale = a[0][0].abs() * a[1][1].abs() + a[0][1].abs() * a[1][0].abs();
    if det.abs() <= tol * scale.max(f64::MIN_POSITIVE) {
        return None;
    }
    Some([
        (b[0] * a[1][1] - b[1] * a[0][1]) / det,
        (a[0][0] * b[1] - a[1][0] * b[0]) / det,
    ])
}

/// Newton steps on `f(x) = 0` from `x`, each accepted only while it
/// strictly decreases `|f|`; returns the last accepted `x`.
///
/// Never fails: it polishes a candidate that is already close (a root of
/// a polynomial the equation was reduced to), so the result is never
/// worse than the input.
pub(crate) fn polish_root(
    f: impl Fn(f64) -> f64,
    df: impl Fn(f64) -> f64,
    mut x: f64,
    max_iter: u32,
) -> f64 {
    for _ in 0..max_iter {
        let slope = df(x);
        if slope == 0.0 {
            break;
        }
        let next = x - f(x) / slope;
        let residual = f(next).abs();
        if residual.is_nan() || residual >= f(x).abs() {
            break;
        }
        x = next;
    }
    x
}

/// Solve the 3x3 system `a*x = b` by Gaussian elimination with partial
/// pivoting, or `None` when near-singular.
pub(crate) fn solve_3x3(a: [[f64; 3]; 3], b: [f64; 3], tol: f64) -> Option<[f64; 3]> {
    solve_square(a, b, tol)
}

/// Solve the 4x4 system `a*x = b` by Gaussian elimination with partial
/// pivoting, or `None` when near-singular.
pub(crate) fn solve_4x4(a: [[f64; 4]; 4], b: [f64; 4], tol: f64) -> Option<[f64; 4]> {
    solve_square(a, b, tol)
}

/// Gaussian elimination with partial pivoting; a pivot below `tol` times
/// the sum of `|a|` down its column counts as singular (with `tol = 0`,
/// only a zero pivot).
///
/// The test reads each column against itself, so it does not depend on
/// the units of the unknowns: in a Newton step on `C(t) - S(u, v)`, the
/// column of `t` is a length per curve parameter and those of a plane's
/// `u` and `v` have no unit, and a model scaled by `s` scales the first
/// column alone. Against the sum over the whole matrix, the verdict on a
/// system as conditioned as a crossing at a slope of 1e-8 changed with
/// the model's size (#429).
pub(crate) fn solve_square<const N: usize>(
    mut m: [[f64; N]; N],
    mut b: [f64; N],
    tol: f64,
) -> Option<[f64; N]> {
    let scales: [f64; N] = std::array::from_fn(|col| m.iter().map(|row| row[col].abs()).sum());
    for col in 0..N {
        let mut pivot = col;
        for row in col + 1..N {
            if m[row][col].abs() > m[pivot][col].abs() {
                pivot = row;
            }
        }
        m.swap(col, pivot);
        b.swap(col, pivot);
        if m[col][col].abs() <= tol * scales[col].max(f64::MIN_POSITIVE) {
            return None;
        }
        for row in col + 1..N {
            let factor = m[row][col] / m[col][col];
            let pivot_row = m[col];
            for (k, cell) in m[row].iter_mut().enumerate().skip(col) {
                *cell -= factor * pivot_row[k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = [0.0; N];
    for row in (0..N).rev() {
        let mut acc = b[row];
        for k in row + 1..N {
            acc -= m[row][k] * x[k];
        }
        x[row] = acc / m[row][row];
    }
    Some(x)
}

/// Newton iteration for `f(x) = 0` in 3 unknowns from `x`, with
/// backtracking. Converges once the step, measured in the units of `f`,
/// is at most `tol`: each unknown's step times the length of its column
/// of the Jacobian, so unknowns in different units (a curve's parameter
/// and a plane's coordinates) add up to a length when `f` is one. A pivot
/// below `1e-14` of its column counts as singular, a ratio that does not
/// change with the size of the model.
pub(crate) fn newton_3d(
    mut f: impl FnMut([f64; 3]) -> [f64; 3],
    mut jac: impl FnMut([f64; 3]) -> [[f64; 3]; 3],
    mut x: [f64; 3],
    tol: f64,
    max_iter: u32,
) -> Option<[f64; 3]> {
    let norm = |v: [f64; 3]| v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    let mut best = norm(f(x));
    for _ in 0..max_iter {
        let fx = f(x);
        let jacobian = jac(x);
        let column_lengths: [f64; 3] = std::array::from_fn(|col| {
            norm([jacobian[0][col], jacobian[1][col], jacobian[2][col]]).sqrt()
        });
        let delta = solve_3x3(jacobian, [-fx[0], -fx[1], -fx[2]], 1e-14)?;
        let mut step = delta;
        let mut improved = false;
        for _ in 0..12 {
            let trial = [x[0] + step[0], x[1] + step[1], x[2] + step[2]];
            let value = norm(f(trial));
            if value < best {
                x = trial;
                best = value;
                improved = true;
                break;
            }
            step = step.map(|s| 0.5 * s);
        }
        if !improved {
            return Some(x);
        }
        let moved: f64 = (0..3).map(|k| step[k].abs() * column_lengths[k]).sum();
        if moved <= tol {
            return Some(x);
        }
    }
    None
}

/// Box-bounded damped Newton minimisation of a smooth `f(x)` in 2
/// parameters, from `x0`.
///
/// `eval` returns `(f, gradient, hessian)` at a point; `bounds[i]` is
/// `None` for an unbounded (e.g. periodic) parameter. Each step solves
/// the Newton system on the parameters not pinned at a bound by an
/// outward gradient (so a minimum on an edge or corner of the box is
/// reached exactly instead of stalling against the clamp), shifting an
/// indefinite Hessian to positive definite. The step is projected onto
/// the box and halved until `f` decreases (or, once `f` is flat to
/// rounding, the gradient shrinks, so the minimiser is located to full
/// precision rather than `sqrt(eps)`; or, where `f` rounds coarser than
/// its value, a full convex step halves the gradient); the accepted
/// trial's derivatives
/// are reused, so each point is evaluated once.
///
/// Unlike the root finders above this never fails: it returns its last
/// (best) iterate once the (damped) step drops below `tol * (1 + |x|)`
/// per parameter without decreasing `f`, or `max_iter` runs out.
pub(crate) fn newton_min_2d(
    mut eval: impl FnMut(f64, f64) -> (f64, [f64; 2], [[f64; 2]; 2]),
    x0: [f64; 2],
    bounds: [Option<(f64, f64)>; 2],
    tol: f64,
    max_iter: u32,
) -> [f64; 2] {
    let project = |x: [f64; 2]| {
        let mut y = x;
        for (yi, b) in y.iter_mut().zip(bounds) {
            if let Some((lo, hi)) = b {
                *yi = yi.clamp(lo, hi);
            }
        }
        y
    };
    let mut x = project(x0);
    let (mut f, mut g, mut h) = eval(x[0], x[1]);
    for _ in 0..max_iter {
        let free = [0, 1].map(|i| match bounds[i] {
            Some((lo, hi)) => !((x[i] <= lo && g[i] > 0.0) || (x[i] >= hi && g[i] < 0.0)),
            None => true,
        });
        let (mut d, model) = newton_direction(g, h, free);
        if !(within_reach(x[0], d[0], bounds[0]) && within_reach(x[1], d[1], bounds[1])) {
            let room = [0, 1].map(|i| reach(x[i], bounds[i]));
            d = step_inside(g, model, d, free, room);
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..40 {
            let y = project([x[0] + alpha * d[0], x[1] + alpha * d[1]]);
            // A step below resolution: converged, or no descent left to find.
            if (0..2).all(|i| (y[i] - x[i]).abs() <= tol * (1.0 + x[i].abs())) {
                break;
            }
            let (fy, gy, hy) = eval(y[0], y[1]);
            // Near the minimum `f` is flat to rounding long before `x`
            // converges; there a step that shrinks the (free) gradient is
            // progress too, so Newton converges on the gradient instead.
            let norm = |g: [f64; 2]| {
                (0..2)
                    .filter(|&i| free[i])
                    .map(|i| g[i] * g[i])
                    .sum::<f64>()
            };
            // Where `f` is a difference of large terms (a squared distance
            // far from the origin), its rounding outgrows `flat_band` long
            // before `x` converges. A full Newton step that stays convex
            // and at least halves the gradient converges on it instead.
            let converging = alpha == 1.0
                && positive_definite(h, free)
                && positive_definite(hy, free)
                && norm(gy) <= 0.25 * norm(g);
            if fy < f || (fy <= f + flat_band(f) && norm(gy) < norm(g)) || converging {
                (x, f, g, h) = (y, fy, gy, hy);
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    x
}

/// Bounded damped Newton minimisation of a smooth `f(x)` in 1 parameter,
/// from `x0`: the one-dimensional [`newton_min_2d`]. `eval` returns
/// `(f, f', f'')`; `bounds` is `None` for an unbounded (e.g. periodic)
/// parameter. Returns the last (best) iterate.
pub(crate) fn newton_min_1d(
    mut eval: impl FnMut(f64) -> (f64, f64, f64),
    x0: f64,
    bounds: Option<(f64, f64)>,
    tol: f64,
    max_iter: u32,
) -> f64 {
    let project = |x: f64| match bounds {
        Some((lo, hi)) => x.clamp(lo, hi),
        None => x,
    };
    let mut x = project(x0);
    let (mut f, mut g, mut h) = eval(x);
    for _ in 0..max_iter {
        let pinned = match bounds {
            Some((lo, hi)) => (x <= lo && g > 0.0) || (x >= hi && g < 0.0),
            None => false,
        };
        if pinned {
            break;
        }
        let (down, up) = reach(x, bounds);
        let d = (-g / curvature(h, g)).clamp(down, up);
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..40 {
            let y = project(x + alpha * d);
            if (y - x).abs() <= tol * (1.0 + x.abs()) {
                break;
            }
            let (fy, gy, hy) = eval(y);
            // Where `f` is a difference of large terms (a squared distance
            // far from the origin), its rounding outgrows `flat_band` long
            // before `x` converges. A full Newton step that stays convex
            // and at least halves the gradient converges on it instead.
            let converging = alpha == 1.0 && h > 0.0 && hy > 0.0 && gy.abs() <= 0.5 * g.abs();
            if fy < f || (fy <= f + flat_band(f) && gy.abs() < g.abs()) || converging {
                (x, f, g, h) = (y, fy, gy, hy);
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    x
}

/// Whether a symmetric 2 by 2 matrix is positive definite over the
/// `free` parameters.
fn positive_definite(h: [[f64; 2]; 2], free: [bool; 2]) -> bool {
    match free {
        [true, true] => {
            let b = 0.5 * (h[0][1] + h[1][0]);
            h[0][0] > 0.0 && h[1][1] > 0.0 && h[0][0] * h[1][1] > b * b
        }
        [true, false] => h[0][0] > 0.0,
        [false, true] => h[1][1] > 0.0,
        [false, false] => false,
    }
}

/// Rounding band of an objective value: changes of `f` within it are
/// noise, not information.
fn flat_band(f: f64) -> f64 {
    8.0 * f64::EPSILON * f.abs().max(f64::MIN_POSITIVE)
}

/// How far a step from `x` may go, down and up: to the bounds, and at most
/// half the way between them. A longer one could land on the far end of a
/// closed shape, on the point it left; read as progress for the last digit
/// of `f`, it would leave the search held there. The reach to a bound is
/// past it by a rounding, so that the projection lands on it exactly.
fn reach(x: f64, bounds: Option<(f64, f64)>) -> (f64, f64) {
    let Some((lo, hi)) = bounds else {
        return (f64::NEG_INFINITY, f64::INFINITY);
    };
    let half = 0.5 * (hi - lo);
    let past = 1.0 + 4.0 * f64::EPSILON;
    (((lo - x) * past).max(-half), ((hi - x) * past).min(half))
}

/// Whether the step `d` from `x` stays within its [`reach`].
fn within_reach(x: f64, d: f64, bounds: Option<(f64, f64)>) -> bool {
    bounds.is_none_or(|(lo, hi)| {
        let y = x + d;
        lo <= y && y <= hi && d.abs() <= 0.5 * (hi - lo)
    })
}

/// Descent direction `-(H + mu D)^{-1} g` restricted to the `free`
/// parameters (zero on the others), with `mu` the smallest shift making
/// the reduced Hessian safely positive definite (`0` when it already is).
/// `D` is the magnitude of the Hessian's diagonal, so the shift is
/// measured on the Hessian scaled to a unit diagonal: two parameters in
/// different units (an angle and a length) keep the same step whatever
/// the size of the curves. A zero diagonal entry falls back to `D = I`.
///
/// Given with the entries `[a, b, c]` of the shifted Hessian where both
/// parameters are free.
fn newton_direction(g: [f64; 2], h: [[f64; 2]; 2], free: [bool; 2]) -> ([f64; 2], [f64; 3]) {
    match free {
        [true, true] => {
            let (a, b, c) = (h[0][0], 0.5 * (h[0][1] + h[1][0]), h[1][1]);
            let (scale_a, scale_c) = if a != 0.0 && c != 0.0 {
                (a.abs(), c.abs())
            } else {
                (1.0, 1.0)
            };
            // The Hessian with a unit diagonal: `diag(D)^{-1/2} H diag(D)^{-1/2}`.
            let (sa, sb, sc) = (a / scale_a, b / (scale_a * scale_c).sqrt(), c / scale_c);
            let mean = 0.5 * (sa + sc);
            let radius = (0.25 * (sa - sc) * (sa - sc) + sb * sb).sqrt();
            let (lo, hi) = (mean - radius, mean + radius);
            let floor = 1e-10 * (lo.abs() + hi.abs()) + f64::MIN_POSITIVE;
            let mu = if lo > floor { 0.0 } else { floor - lo };
            let (a, c) = (a + mu * scale_a, c + mu * scale_c);
            let det = a * c - b * b;
            let d = [-(c * g[0] - b * g[1]) / det, -(a * g[1] - b * g[0]) / det];
            (d, [a, b, c])
        }
        [true, false] => ([-g[0] / curvature(h[0][0], g[0]), 0.0], NO_MODEL),
        [false, true] => ([0.0, -g[1] / curvature(h[1][1], g[1])], NO_MODEL),
        [false, false] => ([0.0, 0.0], NO_MODEL),
    }
}

/// The model of a step along at most one parameter, which needs none.
const NO_MODEL: [f64; 3] = [0.0; 3];

/// The step `d` of the model `H`, out of `room`, brought into it: along
/// one free parameter it is cut, along two see [`step_to_a_side`].
#[cold]
fn step_inside(
    g: [f64; 2],
    model: [f64; 3],
    d: [f64; 2],
    free: [bool; 2],
    room: [(f64, f64); 2],
) -> [f64; 2] {
    if free == [true, true] {
        step_to_a_side(g, model, d, room)
    } else {
        [0, 1].map(|i| {
            if free[i] {
                d[i].clamp(room[i].0, room[i].1)
            } else {
                0.0
            }
        })
    }
}

/// The step to the lowest point of the model `g·d + d·H d / 2` on a box
/// that its free minimum `d` lies out of, `H` positive definite with the
/// entries `[a, b, c]`. That point is on a side `d` lies beyond: one
/// parameter goes to its bound, and the other to its best value there.
///
/// Holding the first at its bound and leaving the second at its value in
/// `d` is no descent where the two are coupled, along a valley oblique to
/// the parameters: the line search then cuts the step to almost nothing,
/// and the search crawls along the bound without arriving.
fn step_to_a_side(
    g: [f64; 2],
    [a, b, c]: [f64; 3],
    d: [f64; 2],
    room: [(f64, f64); 2],
) -> [f64; 2] {
    let diagonal = [a, c];
    let model = |d: [f64; 2]| {
        g[0] * d[0] + g[1] * d[1] + 0.5 * (a * d[0] * d[0] + c * d[1] * d[1]) + b * d[0] * d[1]
    };
    let on_side = |i: usize| {
        let (low, high) = room[i];
        let side = if d[i] < low {
            low
        } else if d[i] > high {
            high
        } else {
            return None;
        };
        let j = 1 - i;
        let mut step = [0.0; 2];
        step[i] = side;
        step[j] = (-(g[j] + b * side) / diagonal[j]).clamp(room[j].0, room[j].1);
        Some(step)
    };
    match (on_side(0), on_side(1)) {
        (Some(p), Some(q)) => {
            if model(q) < model(p) {
                q
            } else {
                p
            }
        }
        (Some(step), None) | (None, Some(step)) => step,
        (None, None) => d,
    }
}

/// A positive 1D Newton denominator: the curvature when positive, else a
/// tiny one so the step heads downhill and the line search sizes it.
fn curvature(hh: f64, g: f64) -> f64 {
    if hh > 0.0 {
        hh
    } else {
        hh.abs().max(g.abs()).max(f64::MIN_POSITIVE) * 1e-6
    }
}

/// Brent's minimum of `f` on `[a, b]` (no bracket requirement beyond the
/// interval): parabolic interpolation with golden-section fallback.
///
/// The minimum is placed to within `tol` times the larger of 1 and its
/// size, so a `tol` below the rounding of a double is never met. The ends
/// are approached but not evaluated.
pub(crate) fn brent_minimum(f: impl Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    brent_minimum_until(f, a, b, tol, f64::NEG_INFINITY)
}

/// [`brent_minimum`], ended at the first parameter where `f` is `enough`
/// or less: where a distance is a crossing already, the rest of the search
/// would only polish its rounding.
pub(crate) fn brent_minimum_until(
    f: impl Fn(f64) -> f64,
    a: f64,
    b: f64,
    tol: f64,
    enough: f64,
) -> f64 {
    const GOLD: f64 = 0.381_966_011_250_105_1;
    let (mut lo, mut hi) = (a.min(b), a.max(b));
    let (mut x, mut w, mut v) = (
        lo + GOLD * (hi - lo),
        lo + GOLD * (hi - lo),
        lo + GOLD * (hi - lo),
    );
    let mut fx = f(x);
    let (mut fw, mut fv) = (fx, fx);
    let (mut d, mut e): (f64, f64) = (0.0, 0.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        let tol1 = tol * x.abs().max(1.0) + 1e-300;
        let tol2 = 2.0 * tol1;
        if fx <= enough || (x - mid).abs() <= tol2 - 0.5 * (hi - lo) {
            return x;
        }
        let mut p = 0.0;
        let mut q = 0.0;
        let mut r = 0.0;
        if e.abs() > tol1 {
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            } else {
                q = -q;
            }
            r = e;
            e = d;
        }
        let u = if p.abs() < 0.5 * q.abs() * r.abs() && p > q * (lo - x) && p < q * (hi - x) {
            d = p / q;
            x + d
        } else {
            e = if x >= mid { lo - x } else { hi - x };
            d = GOLD * e;
            x + d
        };
        let fu = f(u.max(lo).min(hi));
        if fu <= fx {
            if u >= x {
                lo = x;
            } else {
                hi = x;
            }
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            if u < x {
                lo = u;
            } else {
                hi = u;
            }
            if fu <= fw || w == x {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    x
}

#[cfg(test)]
mod tests;
