//! Trigonometric polynomials in two angles,
//! `Σ c[j][k] φ_j(u) φ_k(v)` over the basis
//! `φ = (1, cos t, sin t, cos 2t, sin 2t, …)` of `N = 2K + 1` functions,
//! and the common zeros of two of them on the torus of angles.
//!
//! A surface's equation read on a torus's parameters is one: a quadric's
//! is of degree two in each angle. Its zeros where another one vanishes
//! too, the points where its curve turns back or crosses itself, are found
//! by subdivision. On each quarter of the torus of angles,
//! `t = α + 2 atan(s)` with `α` either [`CHART_TURN`] or a half turn
//! more and `s` in `[−1, 1]`,
//! the polynomial times `(1 + s²)^K` for each angle is a polynomial of
//! degree `2K` in `s`. Its Bernstein coefficients bound it on a box, which
//! is dropped where either polynomial keeps one sign. A box where the
//! Jacobian of the two keeps away from singular, bounded the same way
//! from the coefficients of the derivatives, holds at most one common
//! zero, which Newton's method finds. A box shrinking to nothing without
//! either is a cluster, where the zero is not simple.

use crate::math::parameter_range::wrap_angle;
use std::f64::consts::PI;

/// A trigonometric polynomial in `u` and `v`: `c[j][k]` multiplies
/// `φ_j(u) φ_k(v)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TrigonometricPolynomial<const N: usize> {
    pub(crate) c: [[f64; N]; N],
}

/// The basis `φ_j(t)`: `1`, then `cos kt` and `sin kt` for `k = 1, …`.
#[inline]
pub(crate) fn basis<const N: usize>(t: f64) -> [f64; N] {
    let mut out = [0.0; N];
    out[0] = 1.0;
    let (sin, cos) = t.sin_cos();
    let (mut sin_k, mut cos_k) = (0.0, 1.0);
    for k in 1..=N / 2 {
        (sin_k, cos_k) = (sin_k * cos + cos_k * sin, cos_k * cos - sin_k * sin);
        out[2 * k - 1] = cos_k;
        out[2 * k] = sin_k;
    }
    out
}

/// The derivative of the one-angle polynomial with coefficients `c`.
#[inline]
fn derivative_1d<const N: usize>(c: &[f64; N]) -> [f64; N] {
    let mut out = [0.0; N];
    for k in 1..=N / 2 {
        let (cos, sin) = (c[2 * k - 1], c[2 * k]);
        // (a cos kt + b sin kt)' = k b cos kt − k a sin kt.
        out[2 * k - 1] = k as f64 * sin;
        out[2 * k] = -(k as f64) * cos;
    }
    out
}

impl<const N: usize> TrigonometricPolynomial<N> {
    /// The polynomial at `(u, v)`.
    #[inline]
    pub(crate) fn value(&self, u: f64, v: f64) -> f64 {
        self.value_on(&basis::<N>(u), &basis::<N>(v))
    }

    /// The polynomial at the angles whose bases are `at_u` and `at_v`:
    /// several polynomials at one point share them.
    #[inline]
    fn value_on(&self, at_u: &[f64; N], at_v: &[f64; N]) -> f64 {
        let along: [f64; N] = std::array::from_fn(|k| (0..N).map(|j| self.c[j][k] * at_u[j]).sum());
        dot(&along, at_v)
    }

    /// The one-angle polynomial in `v` on the line of `u`.
    #[inline]
    pub(crate) fn along_v(&self, u: f64) -> [f64; N] {
        let at = basis::<N>(u);
        std::array::from_fn(|k| (0..N).map(|j| self.c[j][k] * at[j]).sum())
    }

    /// The one-angle polynomial in `u` on the line of `v`.
    #[inline]
    pub(crate) fn along_u(&self, v: f64) -> [f64; N] {
        let at = basis::<N>(v);
        std::array::from_fn(|j| dot(&self.c[j], &at))
    }

    /// The derivative in `u`.
    pub(crate) fn derivative_u(&self) -> Self {
        let columns: [[f64; N]; N] =
            std::array::from_fn(|k| derivative_1d(&std::array::from_fn(|j| self.c[j][k])));
        TrigonometricPolynomial {
            c: std::array::from_fn(|j| std::array::from_fn(|k| columns[k][j])),
        }
    }

    /// The derivative in `v`.
    pub(crate) fn derivative_v(&self) -> Self {
        TrigonometricPolynomial {
            c: std::array::from_fn(|j| derivative_1d(&self.c[j])),
        }
    }

    /// How far rounding may put a value of the polynomial off, wherever it
    /// is read.
    pub(crate) fn rounding(&self) -> f64 {
        2.0 * f64::EPSILON * self.c.iter().flatten().map(|c| c.abs()).sum::<f64>()
    }
}

#[inline]
fn dot<const N: usize>(a: &[f64; N], b: &[f64; N]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// A common zero `(u, v)` of two polynomials, or the centre of a cluster.
pub(crate) type Angles = [f64; 2];

/// The common zeros of two polynomials: simple ones, each found once, and
/// the clusters where the subdivision could not separate them.
#[derive(Debug, Default)]
pub(crate) struct CommonZeros {
    pub(crate) simple: Vec<Angles>,
    pub(crate) clusters: Vec<Angles>,
}

/// The finest box side, in the chart variable over `[0, 1]`: about
/// `5e-10` in angle.
const SMALLEST_BOX: f64 = 1.0 / (1u64 << 32) as f64;

/// The angle each chart is turned by: no rational multiple of a turn, so
/// that the sides of the boxes, at the chart's middle, ends and
/// `2 atan` of dyadic fractions from it, miss the multiples of a quarter
/// turn where a symmetric pair puts its common zeros. On a side, rounding
/// can keep each polynomial of one sign on one of the boxes it parts, and
/// the zero is lost from both.
const CHART_TURN: f64 = std::f64::consts::FRAC_1_PI;

/// The most boxes visited before giving up: a whole curve of common
/// zeros.
const MOST_BOXES: usize = 200_000;

/// The Newton step, in angle, at which a zero is found: the rounding of
/// the polynomials, not of the angles, then moves it.
const CONVERGED: f64 = 1e-12;

/// How close two zeros are, in angle, to be one, and the least width of
/// one.
const SAME_ZERO: f64 = 1e-9;

/// The widest a zero is taken, in angle (see [`zero_width`]): past it, its
/// place says too little.
const WIDEST_ZERO: f64 = 0.1;

/// The common zeros of `f` and `g` on the torus of angles. With `near`,
/// only where the polynomial `near.0` can be within `near.1` of zero.
/// `None` when the subdivision does not end, a curve of common zeros.
pub(crate) fn common_zeros<const N: usize>(
    f: &TrigonometricPolynomial<N>,
    g: &TrigonometricPolynomial<N>,
    near: Option<(&TrigonometricPolynomial<N>, f64)>,
) -> Option<CommonZeros> {
    let (f_u, f_v, g_u, g_v) = (
        f.derivative_u(),
        f.derivative_v(),
        g.derivative_u(),
        g.derivative_v(),
    );
    let charts = [
        chart_basis::<N>(CHART_TURN),
        chart_basis::<N>(CHART_TURN + PI),
    ];
    let mut zeros = CommonZeros::default();
    let mut boxes = 0;
    // `(1 + s²)^K (1 + t²)^K` is at most `4^K` on a chart.
    let largest_factor = 2f64.powi((N - 1) as i32);
    for (u_chart, u_basis) in charts.iter().enumerate() {
        for (v_chart, v_basis) in charts.iter().enumerate() {
            let origin = [
                CHART_TURN + u_chart as f64 * PI,
                CHART_TURN + v_chart as f64 * PI,
            ];
            let mut stack = vec![Patch {
                f: chart_patch(f, u_basis, v_basis),
                g: chart_patch(g, u_basis, v_basis),
                near: near.map(|(h, _)| chart_patch(h, u_basis, v_basis)),
                corner: [0.0, 0.0],
                sides: [1.0, 1.0],
            }];
            while let Some(patch) = stack.pop() {
                boxes += 1;
                if boxes > MOST_BOXES {
                    return None;
                }
                if one_sign(&patch.f, 0.0) || one_sign(&patch.g, 0.0) {
                    continue;
                }
                if let (Some(h), Some((_, within))) = (&patch.near, near)
                    && one_sign(h, within * largest_factor)
                {
                    continue;
                }
                let slopes = (Slopes::of(&patch.f), Slopes::of(&patch.g));
                if separated(&slopes) {
                    let centre = patch.angles_at([0.5, 0.5], origin);
                    if let Some((zero, width)) = newton(f, g, (&f_u, &f_v, &g_u, &g_v), centre)
                        && patch.holds(zero, origin)
                    {
                        push_distinct(&mut zeros.simple, zero, width);
                        continue;
                    }
                }
                if patch.sides[0].max(patch.sides[1]) <= SMALLEST_BOX {
                    push_distinct(
                        &mut zeros.clusters,
                        patch.angles_at([0.5, 0.5], origin),
                        SAME_ZERO,
                    );
                    continue;
                }
                match patch.steeper_angle(&slopes) {
                    Some(along) => stack.extend(patch.halves(along)),
                    None => stack.extend(patch.quarters()),
                }
            }
        }
    }
    Some(zeros)
}

/// Adds `zero` to `zeros` unless one of them is within `width`.
fn push_distinct(zeros: &mut Vec<Angles>, zero: Angles, width: f64) {
    let zero = [wrap_angle(zero[0]), wrap_angle(zero[1])];
    if !zeros
        .iter()
        .any(|other| angular_distance(*other, zero) <= width)
    {
        zeros.push(zero);
    }
}

/// The larger of the two angles' distances around their circles.
#[inline]
pub(crate) fn angular_distance(a: Angles, b: Angles) -> f64 {
    let around = |x: f64, y: f64| {
        let d = (x - y).rem_euclid(2.0 * PI);
        d.min(2.0 * PI - d)
    };
    around(a[0], b[0]).max(around(a[1], b[1]))
}

/// Newton's method on `f = g = 0` from `start`: the zero and its width (see
/// [`zero_width`]), `None` unless it converges.
fn newton<const N: usize>(
    f: &TrigonometricPolynomial<N>,
    g: &TrigonometricPolynomial<N>,
    (f_u, f_v, g_u, g_v): (
        &TrigonometricPolynomial<N>,
        &TrigonometricPolynomial<N>,
        &TrigonometricPolynomial<N>,
        &TrigonometricPolynomial<N>,
    ),
    start: Angles,
) -> Option<(Angles, f64)> {
    let [mut u, mut v] = start;
    let mut previous = f64::INFINITY;
    for _ in 0..40 {
        let (at_u, at_v) = (basis::<N>(u), basis::<N>(v));
        let (a, b, c, d) = (
            f_u.value_on(&at_u, &at_v),
            f_v.value_on(&at_u, &at_v),
            g_u.value_on(&at_u, &at_v),
            g_v.value_on(&at_u, &at_v),
        );
        let determinant = a * d - b * c;
        if determinant == 0.0 || !determinant.is_finite() {
            return None;
        }
        let (fv, gv) = (f.value_on(&at_u, &at_v), g.value_on(&at_u, &at_v));
        let (du, dv) = (
            (fv * d - gv * b) / determinant,
            (gv * a - fv * c) / determinant,
        );
        (u, v) = (u - du, v - dv);
        let step = du.abs().max(dv.abs());
        // Steps that stop shrinking, within one zero's width, are at the
        // rounding of the polynomials: where they meet at a small angle, or
        // one hardly varies, it moves the zero by more than [`CONVERGED`].
        // Either way, a simple zero parts the signs of both a zero's width
        // away, as one where either only touches zero, a double zero, does
        // not.
        if step <= CONVERGED || (step >= previous && step <= WIDEST_ZERO) {
            let width = zero_width(f, g, [[a, b], [c, d]]);
            return (step <= width && width <= WIDEST_ZERO && parts_signs(f, g, [u, v], width))
                .then_some(([u, v], width));
        }
        if step > 1.0 {
            return None;
        }
        previous = step;
    }
    None
}

/// How far, in angle, the rounding of `f` and `g` may move their common
/// zero, their derivatives there the rows of `jacobian`, twice over so
/// that both are clear of it that far away; at least [`SAME_ZERO`]. A
/// torus a hair off the axis of a cylinder it touches gives a polynomial
/// that varies by that hair along one angle, and its zeros there are read
/// no better than its rounding over the hair.
fn zero_width<const N: usize>(
    f: &TrigonometricPolynomial<N>,
    g: &TrigonometricPolynomial<N>,
    [[a, b], [c, d]]: [[f64; 2]; 2],
) -> f64 {
    let (of_f, of_g) = (f.rounding(), g.rounding());
    let determinant = (a * d - b * c).abs();
    let along_u = (of_f * d.abs() + of_g * b.abs()) / determinant;
    let along_v = (of_g * a.abs() + of_f * c.abs()) / determinant;
    SAME_ZERO.max(2.0 * along_u.max(along_v))
}

/// Whether `f` and `g` each take opposite signs `reach` either way of
/// `at` along `u` or along `v`: a simple zero parts the signs of both,
/// and a double zero, where one only touches zero, does not.
fn parts_signs<const N: usize>(
    f: &TrigonometricPolynomial<N>,
    g: &TrigonometricPolynomial<N>,
    [u, v]: Angles,
    reach: f64,
) -> bool {
    let (at_u, at_v) = (basis::<N>(u), basis::<N>(v));
    let along_u = [basis::<N>(u - reach), basis::<N>(u + reach)];
    let along_v = [basis::<N>(v - reach), basis::<N>(v + reach)];
    let parts = |p: &TrigonometricPolynomial<N>| {
        p.value_on(&along_u[0], &at_v) * p.value_on(&along_u[1], &at_v) < 0.0
            || p.value_on(&at_u, &along_v[0]) * p.value_on(&at_u, &along_v[1]) < 0.0
    };
    parts(f) && parts(g)
}

/// The two polynomials, and the one zeros are kept near, in Bernstein
/// form on a box of a chart: `corner` and `sides` in the chart variables
/// over `[0, 1]`.
struct Patch<const N: usize> {
    f: [[f64; N]; N],
    g: [[f64; N]; N],
    near: Option<[[f64; N]; N]>,
    corner: [f64; 2],
    sides: [f64; 2],
}

/// How many times more both polynomials vary along one angle of a box than
/// along the other for the box to be halved along that one alone.
const MUCH_STEEPER: f64 = 8.0;

impl<const N: usize> Patch<N> {
    /// The angles at the box's point `local`, over `[0, 1]` on it.
    fn angles_at(&self, local: [f64; 2], origin: [f64; 2]) -> Angles {
        std::array::from_fn(|k| {
            let chart = self.corner[k] + self.sides[k] * local[k];
            origin[k] + 2.0 * (2.0 * chart - 1.0).atan()
        })
    }

    /// Whether the box, a little widened, holds `angles`.
    fn holds(&self, angles: Angles, origin: [f64; 2]) -> bool {
        (0..2).all(|k| {
            let from = (angles[k] - origin[k] + PI).rem_euclid(2.0 * PI) - PI;
            let chart = 0.5 * ((0.5 * from).tan() + 1.0);
            let margin = 1e-3 * self.sides[k];
            chart >= self.corner[k] - margin && chart <= self.corner[k] + self.sides[k] + margin
        })
    }

    /// The angle, first (`0`) or second (`1`), along which alone the box is
    /// halved: the one both polynomials vary much more along. Where they
    /// nearly vanish along a whole circle of angles, as for a torus a hair
    /// off the axis of a cylinder it touches, square boxes would have to be
    /// as small as the band around the circle is narrow, all the way round
    /// it; boxes as long as the circle and as thin as the band do as well.
    fn steeper_angle(&self, (f, g): &(Slopes, Slopes)) -> Option<usize> {
        (0..2).find(|&along| {
            let across = 1 - along;
            self.sides[along] > SMALLEST_BOX
                && [f, g]
                    .into_iter()
                    .all(|p| p.steepest(along) > MUCH_STEEPER * p.steepest(across))
        })
    }

    /// The box's two halves along one angle.
    fn halves(&self, along: usize) -> [Patch<N>; 2] {
        let (f, g) = (split(&self.f, along), split(&self.g, along));
        let near = self.near.as_ref().map(|near| split(near, along));
        let mut sides = self.sides;
        sides[along] *= 0.5;
        std::array::from_fn(|k| {
            let mut corner = self.corner;
            corner[along] += k as f64 * sides[along];
            Patch {
                f: f[k],
                g: g[k],
                near: near.map(|halves| halves[k]),
                corner,
                sides,
            }
        })
    }

    /// The box's four quarters.
    fn quarters(&self) -> [Patch<N>; 4] {
        let (f, g) = (quarter(&self.f), quarter(&self.g));
        let near = self.near.as_ref().map(quarter);
        let sides = self.sides.map(|side| 0.5 * side);
        let [x, y] = self.corner;
        std::array::from_fn(|k| Patch {
            f: f[k],
            g: g[k],
            near: near.map(|quarters| quarters[k]),
            corner: [x + (k / 2) as f64 * sides[0], y + (k % 2) as f64 * sides[1]],
            sides,
        })
    }
}

/// Whether every coefficient is above `within`, or every one below
/// `−within`.
#[inline]
fn one_sign<const N: usize>(patch: &[[f64; N]; N], within: f64) -> bool {
    let mut values = patch.iter().flatten();
    values.clone().all(|&c| c > within) || values.all(|&c| c < -within)
}

/// The smallest and largest coefficients of a derivative, in the first
/// (`0`) or second (`1`) chart variable, up to the positive factor of the
/// degree and the side.
fn derivative_bounds<const N: usize>(patch: &[[f64; N]; N], along: usize) -> (f64, f64) {
    (0..N)
        .flat_map(|a| {
            (0..N - 1).map(move |b| {
                if along == 0 {
                    patch[b + 1][a] - patch[b][a]
                } else {
                    patch[a][b + 1] - patch[a][b]
                }
            })
        })
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), d| {
            (low.min(d), high.max(d))
        })
}

/// How a polynomial varies over a box: its [`derivative_bounds`] along
/// each chart variable.
struct Slopes([(f64, f64); 2]);

impl Slopes {
    #[inline]
    fn of<const N: usize>(patch: &[[f64; N]; N]) -> Slopes {
        Slopes([derivative_bounds(patch, 0), derivative_bounds(patch, 1)])
    }

    /// The steepest slope either way along a chart variable.
    #[inline]
    fn steepest(&self, along: usize) -> f64 {
        let (low, high) = self.0[along];
        high.max(-low)
    }
}

/// Whether the Jacobian of `f` and `g` stays away from singular on the
/// box, its determinant bounded away from zero by interval arithmetic on
/// the derivatives' coefficients: then the map is one to one there, and
/// the box holds at most one common zero.
fn separated((Slopes(f), Slopes(g)): &(Slopes, Slopes)) -> bool {
    let product = |(a0, a1): (f64, f64), (b0, b1): (f64, f64)| {
        let corners = [a0 * b0, a0 * b1, a1 * b0, a1 * b1];
        (
            corners.iter().copied().fold(f64::INFINITY, f64::min),
            corners.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    };
    let (p0, p1) = product(f[0], g[1]);
    let (q0, q1) = product(f[1], g[0]);
    let (low, high) = (p0 - q1, p1 - q0);
    low > 0.0 || high < 0.0
}

/// The four quarters of a patch, `[low u low v, low u high v, high u low
/// v, high u high v]`.
fn quarter<const N: usize>(patch: &[[f64; N]; N]) -> [[[f64; N]; N]; 4] {
    let [low, high] = split(patch, 0);
    let ([a, b], [c, d]) = (split(&low, 1), split(&high, 1));
    [a, b, c, d]
}

/// The two halves of a patch along its first (`0`) or second (`1`) chart
/// variable, the lower first.
#[inline]
fn split<const N: usize>(patch: &[[f64; N]; N], along: usize) -> [[[f64; N]; N]; 2] {
    let (mut low, mut high) = ([[0.0; N]; N], [[0.0; N]; N]);
    for k in 0..N {
        if along == 0 {
            let column: [f64; N] = std::array::from_fn(|a| patch[a][k]);
            let (left, right) = halve(&column);
            for a in 0..N {
                low[a][k] = left[a];
                high[a][k] = right[a];
            }
        } else {
            (low[k], high[k]) = halve(&patch[k]);
        }
    }
    [low, high]
}

/// De Casteljau at one half: the Bernstein coefficients of the two
/// halves.
#[inline]
fn halve<const N: usize>(c: &[f64; N]) -> ([f64; N], [f64; N]) {
    let mut work = *c;
    let (mut left, mut right) = ([0.0; N], [0.0; N]);
    for level in 0..N {
        left[level] = work[0];
        right[N - 1 - level] = work[N - 1 - level];
        for k in 0..N - 1 - level {
            work[k] = 0.5 * (work[k] + work[k + 1]);
        }
    }
    (left, right)
}

/// The Bernstein coefficients over `σ` in `[0, 1]` of each basis
/// function at `t = α + 2 atan(2σ − 1)`, times `(1 + s²)^K`: `out[j]`
/// for `φ_j`.
#[inline]
fn chart_basis<const N: usize>(alpha: f64) -> [[f64; N]; N] {
    let degree = N - 1;
    let half = N / 2;
    // Powers of `1 + i s` as complex polynomials in `s`, ascending.
    let mut powers = vec![vec![(1.0, 0.0)]];
    for m in 1..=degree {
        let previous = &powers[m - 1];
        let mut next = vec![(0.0, 0.0); m + 1];
        for (i, &(re, im)) in previous.iter().enumerate() {
            next[i].0 += re;
            next[i].1 += im;
            // times `i s`: `(re + i im) i = −im + i re`.
            next[i + 1].0 -= im;
            next[i + 1].1 += re;
        }
        powers.push(next);
    }
    // `(1 + s²)^m`, ascending.
    let one_plus_square = |m: usize| {
        let mut out = vec![0.0; 2 * m + 1];
        let mut binomial = 1.0;
        for i in 0..=m {
            out[2 * i] = binomial;
            binomial = binomial * (m - i) as f64 / (i + 1) as f64;
        }
        out
    };
    let multiply = |a: &[f64], b: &[f64]| {
        let mut out = vec![0.0; a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] += x * y;
            }
        }
        out
    };
    std::array::from_fn(|j| {
        let k = j.div_ceil(2);
        let power = &powers[2 * k];
        let re: Vec<f64> = power.iter().map(|p| p.0).collect();
        let im: Vec<f64> = power.iter().map(|p| p.1).collect();
        // cos and sin of `k (α + θ)`.
        let (sin_shift, cos_shift) = ((k as f64) * alpha).sin_cos();
        let trig = if j == 0 {
            vec![1.0]
        } else if j % 2 == 1 {
            // cos(kα + kθ) = cos kα cos kθ − sin kα sin kθ.
            re.iter()
                .zip(&im)
                .map(|(c, s)| cos_shift * c - sin_shift * s)
                .collect()
        } else {
            re.iter()
                .zip(&im)
                .map(|(c, s)| sin_shift * c + cos_shift * s)
                .collect()
        };
        let mut power_s = multiply(&trig, &one_plus_square(half - k));
        power_s.resize(N, 0.0);
        bernstein_on_unit(&power_s, degree)
    })
}

/// The Bernstein coefficients over `σ` in `[0, 1]` of the polynomial with
/// power coefficients `a` in `s = 2σ − 1`.
#[inline]
fn bernstein_on_unit<const N: usize>(a: &[f64], degree: usize) -> [f64; N] {
    let binomial = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    // Power coefficients in `σ`.
    let mut q = [0.0; N];
    for (i, &ai) in a.iter().enumerate() {
        for (m, qm) in q.iter_mut().enumerate().take(i + 1) {
            let sign = if (i - m) % 2 == 0 { 1.0 } else { -1.0 };
            *qm += ai * binomial(i, m) * 2f64.powi(m as i32) * sign;
        }
    }
    std::array::from_fn(|k| {
        (0..=k)
            .map(|m| binomial(k, m) / binomial(degree, m) * q[m])
            .sum()
    })
}

/// The Bernstein coefficients of `p` times `(1 + s²)^K (1 + t²)^K` on a
/// chart, from the charts' bases.
fn chart_patch<const N: usize>(
    p: &TrigonometricPolynomial<N>,
    u_basis: &[[f64; N]; N],
    v_basis: &[[f64; N]; N],
) -> [[f64; N]; N] {
    let mut out = [[0.0; N]; N];
    for (row, u_row) in p.c.iter().zip(u_basis) {
        for (&c, v_row) in row.iter().zip(v_basis) {
            if c == 0.0 {
                continue;
            }
            for (out_row, &u) in out.iter_mut().zip(u_row) {
                let scaled = c * u;
                for (o, &v) in out_row.iter_mut().zip(v_row) {
                    *o += scaled * v;
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests;
