//! A torus against a plane or a sphere in any position, along the torus's
//! tube circles.
//!
//! The tube circle at angle `t` around the axis, with `e(t)` the unit
//! vector from the centre `C` towards its centre, is
//! `P(v) = C + (R + r cos v) e(t) + r sin v a`. A plane or a sphere meets
//! it where `α(t) cos v + β(t) sin v = γ(t)`, a sine wave in `v`:
//! - a plane `n·(P − O) = 0`, with `n·e(t) = p cos τ` and `h = n·a`:
//!   `α = r p cos τ`, `β = r h`, `γ = n·(O − C) − R p cos τ`;
//! - a sphere of centre `S` and radius `ρ`, with `w = C − S`,
//!   `w·e(t) = q cos τ` and `k = w·a`, its equation over `2ρ`:
//!   `α = r (R + q cos τ) / ρ`, `β = r k / ρ`,
//!   `γ = (ρ² − |w|² − R² − r² − 2Rq cos τ) / (2ρ)`.
//!
//! `τ` is the angle from the tube circle towards `n` or `w`. Both
//! equations are lengths near the curve: the plane's is a signed distance,
//! and the sphere's, divided by `2ρ`, is one to first order.
//! The circle meets the other surface where `Δ = α² + β² − γ² ≥ 0`, at
//! `(cos v, sin v) = (αγ ∓ β√Δ, βγ ± α√Δ) / (α² + β²)`: two points,
//! merging where `Δ` vanishes and the other surface grazes the circle.
//! `Δ` is a quadratic in `cos τ` whose leading coefficient
//! `(r² − R²) p²` (or `q²`) is negative on a ring torus. So it factors as
//! `|L| (cos τ − c₁)(c₂ − cos τ)`, and the components follow from where
//! each factor vanishes, as for the quadric quartics: two loops around
//! the axis, one or two over arcs of tube circles, one crossing itself
//! where the surfaces touch, or a point where they touch and part. A
//! tube circle that grazes the other surface where the surfaces touch is
//! the one towards `n` or `w`, or across from it (`cos τ = ± 1`): there
//! the torus's normal, in the plane of the tube circle, is the plane's
//! normal or points at the sphere's centre.
//!
//! The curve is a spiric section for a plane, and a quartic for a sphere
//! too: both surfaces are cyclic, so the eight points where they meet at
//! infinity take half the degree of the product.

use super::*;
use crate::Direction;
use crate::operations::intersect::exact::surface_surface::CrossingCircles;
use crate::{Circle, Frame, Plane, Torus, TorusPlaneIntersection, TorusSphereIntersection};

/// A torus's frame and radii, read as its tube circles: the circle at
/// angle `t` centred `major` from `origin` along `ρ(t) = cos t x + sin t y`,
/// of radius `minor`, in the plane of `ρ(t)` and `axis`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Tubes {
    pub(super) origin: Point,
    pub(super) x: Direction,
    pub(super) y: Direction,
    pub(super) axis: Direction,
    pub(super) major: f64,
    pub(super) minor: f64,
}

impl Tubes {
    /// The torus's tube circles, `None` for a horn or spindle torus, the
    /// minor radius within confusion of the major one or past it: its
    /// tube circles cross on the axis, where its normal fails, and the
    /// leading coefficient of `Δ` turns positive.
    pub(super) fn of_ring(torus: &Torus, tol: Tolerance) -> Option<Tubes> {
        (torus.major_radius() - torus.minor_radius() > tol.confusion).then(|| Tubes::new(torus))
    }

    /// The torus's tube circles, a ring torus checked by
    /// [`of_ring`](Self::of_ring).
    pub(super) fn new(torus: &Torus) -> Tubes {
        let frame = torus.frame();
        Tubes {
            origin: frame.origin(),
            x: frame.x_direction(),
            y: frame.y_direction(),
            axis: frame.z_direction(),
            major: torus.major_radius(),
            minor: torus.minor_radius(),
        }
    }

    /// `ρ(t)` from `sin t` and `cos t`.
    #[inline]
    pub(super) fn radial(&self, sin: f64, cos: f64) -> Vector {
        self.x * cos + self.y * sin
    }

    /// `ρ'(t)` from `ρ(t)`: the axis turned a quarter turn in the frame's
    /// own sense, which is against the axis's in an indirect frame.
    #[inline]
    fn around(&self, radial: Vector) -> Vector {
        self.y * radial.dot(self.x) - self.x * radial.dot(self.y)
    }

    /// The angle of `vector`'s part across the axis, and its length.
    #[inline]
    fn angle_of(&self, vector: Vector) -> (f64, f64) {
        let (along_x, along_y) = (vector.dot(self.x), vector.dot(self.y));
        (along_y.atan2(along_x), along_x.hypot(along_y))
    }

    /// The point at `v` on the tube circle at `ρ(t)`.
    #[inline]
    pub(super) fn point_on(&self, radial: Vector, cos_v: f64, sin_v: f64) -> Point {
        self.origin + radial * (self.major + self.minor * cos_v) + self.axis * (self.minor * sin_v)
    }

    /// The torus's point at `uv`.
    #[inline]
    pub(super) fn point(&self, uv: Point2D) -> Point {
        let ((sin_u, cos_u), (sin_v, cos_v)) = (uv.x.sin_cos(), uv.y.sin_cos());
        self.point_on(self.radial(sin_u, cos_u), cos_v, sin_v)
    }

    /// The signed distance from `point` to the torus, and the unit normal
    /// along which it grows.
    #[inline]
    pub(super) fn offset(&self, point: Point) -> (f64, Vector) {
        let w = point - self.origin;
        let height = w.dot(self.axis);
        let across = w - self.axis * height;
        let from_axis = across.magnitude();
        let from_core = from_axis - self.major;
        let distance = from_core.hypot(height);
        (
            distance - self.minor,
            (across * (from_core / from_axis) + self.axis * height) * (1.0 / distance),
        )
    }

    /// The derivatives of `(u, v)` along the unit `tangent` at `v` on the
    /// tube circle at `ρ(t)`: `∂P/∂u = (R + r cos v) ρ'(t)` and
    /// `∂P/∂v = r (cos v a − sin v ρ(t))`, at right angles.
    #[inline]
    pub(super) fn uv_derivative(
        &self,
        tangent: Vector,
        radial: Vector,
        cos_v: f64,
        sin_v: f64,
    ) -> Vector2D {
        let around = self.around(radial);
        Vector2D::new(
            tangent.dot(around) / (self.major + self.minor * cos_v),
            tangent.dot(self.axis * cos_v - radial * sin_v) / self.minor,
        )
    }

    /// The torus's normal curvature along the unit `tangent` at `v` on the
    /// tube circle at `ρ(t)`, the curvature vector's part along the
    /// outward normal of a curve through it: `−1/r` across the tube
    /// circles, `−cos v / (R + r cos v)` along the parallels, which are
    /// the principal directions.
    #[inline]
    fn normal_curvature(&self, tangent: Vector, radial: Vector, cos_v: f64, sin_v: f64) -> f64 {
        let around = self.around(radial).dot(tangent);
        let across = tangent.dot(self.axis * cos_v - radial * sin_v);
        -(across * across / self.minor
            + around * around * cos_v / (self.major + self.minor * cos_v))
    }
}

/// The second derivatives in arc length of the angles `(u, v)` of a
/// surface swept by a circle around an axis, `P = C + (R + r cos v) ρ(u) +
/// r sin v a`, along a curve on it of curvature vector `curvature` and
/// angle derivatives `first`, with `around = ρ'(u)` and `across = cos v a −
/// sin v ρ(u)`. With `W = R + r cos v`, the second derivative of `P` along
/// the curve is `W ρ' u'' + r across v''` plus `−W ρ u'² − 2 r sin v ρ' u'v'
/// − r n v'²`, and its parts along `ρ'` and `across` give `u''` and `v''`.
/// A torus is one such surface, a sphere another (`R = 0`, `v` its
/// latitude).
#[inline]
fn swept_circle_second_derivative(
    curvature: Vector,
    (around, across): (Vector, Vector),
    (major, minor): (f64, f64),
    (cos_v, sin_v): (f64, f64),
    first: Vector2D,
) -> Vector2D {
    let from_axis = major + minor * cos_v;
    Vector2D::new(
        (curvature.dot(around) + 2.0 * minor * sin_v * first.x * first.y) / from_axis,
        (curvature.dot(across) - from_axis * sin_v * first.x * first.x) / minor,
    )
}

/// A plane as the surface the tube circles are read against.
#[derive(Debug, Clone, Copy)]
pub(super) struct OtherPlane {
    origin: Point,
    x: Direction,
    y: Direction,
    normal: Direction,
}

impl OtherPlane {
    pub(super) fn new(plane: &Plane) -> OtherPlane {
        let frame = plane.frame();
        OtherPlane {
            origin: frame.origin(),
            x: frame.x_direction(),
            y: frame.y_direction(),
            normal: frame.z_direction(),
        }
    }
}

impl SecondSurface for OtherPlane {
    #[inline]
    fn normal(&self, _point: Point) -> Vector {
        self.normal.vector()
    }

    #[inline]
    fn uv(&self, point: Point, tangent: Vector) -> (Point2D, Vector2D) {
        let w = point - self.origin;
        (
            Point2D::new(w.dot(self.x), w.dot(self.y)),
            Vector2D::new(tangent.dot(self.x), tangent.dot(self.y)),
        )
    }

    #[inline]
    fn point(&self, uv: Point2D) -> Point {
        self.origin + self.x * uv.x + self.y * uv.y
    }

    #[inline]
    fn offset(&self, point: Point) -> (f64, Vector) {
        ((point - self.origin).dot(self.normal), self.normal.vector())
    }
}

/// `α = α₀ + α₁ cos τ`, `β` and `γ = γ₀ + γ₁ cos τ` on the tube circle
/// at `t`, `τ = t − θ`, `toward` holding `[sin θ, cos θ]`. `at_ends` holds
/// `(α, γ)` at `cos τ = 1` and `− 1`, without the cancellation of `α₀` with
/// `α₁` and `γ₀` with `γ₁` where the other surface nearly holds that tube
/// circle.
#[derive(Debug, Clone, Copy)]
pub(super) struct Coefficients {
    alpha: [f64; 2],
    beta: f64,
    gamma: [f64; 2],
    at_ends: [(f64, f64); 2],
    toward: [f64; 2],
}

/// The `|cos τ|` beyond which [`Coefficients::on`] reads the coefficients
/// from the tube circle at `± 1`.
const NEAR_AN_END: f64 = 1.0 - 1e-6;

impl Coefficients {
    /// `α`, `β` and `γ` at `cos τ`.
    #[inline]
    fn at(&self, cos_tau: f64) -> (f64, f64, f64) {
        (
            self.alpha[0] + self.alpha[1] * cos_tau,
            self.beta,
            self.gamma[0] + self.gamma[1] * cos_tau,
        )
    }

    /// `α`, `β` and `γ` on the tube circle at `t`, from `sin t` and
    /// `cos t`.
    #[inline]
    fn on(&self, sin: f64, cos: f64) -> (f64, f64, f64) {
        let cos_tau = cos * self.toward[1] + sin * self.toward[0];
        if cos_tau.abs() > NEAR_AN_END {
            self.near_an_end(
                cos_tau.signum(),
                sin * self.toward[1] - cos * self.toward[0],
            )
        } else {
            self.at(cos_tau)
        }
    }

    /// `α`, `β` and `γ` near the tube circle at `cos τ = end`, `± 1`, from
    /// `sin τ`: read as their values there less their rate times
    /// `1 − |cos τ|`, which `sin τ` gives to its last digit. In a band of
    /// tube circles too thin for `cos τ` to tell them apart, `α` and `γ`
    /// summed from terms of the torus's size would keep few digits of
    /// their own, and the points would jitter along the curve.
    #[cold]
    fn near_an_end(&self, end: f64, sin_tau: f64) -> (f64, f64, f64) {
        let short = sin_tau * sin_tau / (1.0 + (1.0 - sin_tau * sin_tau).sqrt());
        let (alpha, gamma) = self.at_end(end);
        (
            alpha - self.alpha[1] * end * short,
            self.beta,
            gamma - self.gamma[1] * end * short,
        )
    }

    /// `α` and `γ` on the tube circle at `cos τ = end`, `± 1`.
    #[inline]
    fn at_end(&self, end: f64) -> (f64, f64) {
        self.at_ends[usize::from(end < 0.0)]
    }
}

/// A plane or a sphere, cutting the tube circles.
pub(super) trait CutsTubes: SecondSurface {
    /// Which of the surface's parameters are angles.
    const ANGLES: [bool; 2];

    /// The coefficients of the sine wave in `v` on each tube circle.
    fn coefficients(&self, tubes: &Tubes) -> Coefficients;

    /// The unit normal at `point` and the normal curvature there, the
    /// curvature vector's part along it of any curve on the surface: the
    /// same in every direction on a plane or a sphere.
    fn unit_normal_and_curvature(&self, point: Point) -> (Vector, f64);

    /// The second derivatives in arc length of the surface's parameters
    /// along a curve on it through `point`, of parameter derivatives
    /// `first` and curvature vector `curvature`.
    fn uv_second_derivative(&self, point: Point, first: Vector2D, curvature: Vector) -> Vector2D;
}

impl CutsTubes for OtherPlane {
    const ANGLES: [bool; 2] = [false, false];

    #[inline]
    fn unit_normal_and_curvature(&self, _point: Point) -> (Vector, f64) {
        (self.normal.vector(), 0.0)
    }

    /// The curvature vector across the frame's axes.
    #[inline]
    fn uv_second_derivative(&self, _point: Point, _first: Vector2D, curvature: Vector) -> Vector2D {
        Vector2D::new(curvature.dot(self.x), curvature.dot(self.y))
    }

    fn coefficients(&self, tubes: &Tubes) -> Coefficients {
        let (theta, p) = tubes.angle_of(self.normal.vector());
        let (r, h) = (tubes.minor, self.normal.dot(tubes.axis));
        let (sin, cos) = theta.sin_cos();
        let level = self.normal.dot(self.origin - tubes.origin);
        let reach = tubes.major * p;
        Coefficients {
            alpha: [0.0, r * p],
            beta: r * h,
            gamma: [level, -reach],
            at_ends: [(r * p, level - reach), (-r * p, level + reach)],
            toward: [sin, cos],
        }
    }
}

impl CutsTubes for OtherSphere {
    /// The longitude; the latitude stays within a half turn.
    const ANGLES: [bool; 2] = [true, false];

    /// The outward normal, along which any curve on the sphere curves by
    /// `−1/ρ`.
    #[inline]
    fn unit_normal_and_curvature(&self, point: Point) -> (Vector, f64) {
        let inverse = 1.0 / self.radius;
        ((point - self.center) * inverse, -inverse)
    }

    /// A circle of radius `ρ` swept around the polar axis at no distance
    /// from it. Not finite at a pole, where the curve in the sphere's
    /// parameters is not fitted.
    #[inline]
    fn uv_second_derivative(&self, point: Point, first: Vector2D, curvature: Vector) -> Vector2D {
        let w = point - self.center;
        let (a, b, c) = (w.dot(self.x), w.dot(self.y), w.dot(self.z));
        let from_axis = a.hypot(b);
        let to_unit = 1.0 / from_axis;
        let radial = (self.x * a + self.y * b) * to_unit;
        let around = (self.y * a - self.x * b) * to_unit;
        let inverse = 1.0 / self.radius;
        let (cos_v, sin_v) = (from_axis * inverse, c * inverse);
        swept_circle_second_derivative(
            curvature,
            (around, self.z * cos_v - radial * sin_v),
            (0.0, self.radius),
            (cos_v, sin_v),
            first,
        )
    }

    #[inline(always)]
    fn coefficients(&self, tubes: &Tubes) -> Coefficients {
        let w = tubes.origin - self.center;
        let (theta, q) = tubes.angle_of(w);
        let (major, minor, radius) = (tubes.major, tubes.minor, self.radius);
        let (sin, cos) = theta.sin_cos();
        let scale = minor / radius;
        let half_inverse = 0.5 / radius;
        let height = w.dot(tubes.axis);
        // `γ` is `(ρ² − r² − (R ± q)² − k²) / 2ρ` there: small, each term
        // small, where the sphere nearly holds the tube circle.
        let at_end = |across: f64| {
            let gamma = (radius - minor) * (radius + minor) - across * across - height * height;
            (scale * across, gamma * half_inverse)
        };
        Coefficients {
            alpha: [scale * major, scale * q],
            beta: scale * height,
            gamma: [
                (radius * radius - w.square_magnitude() - major * major - minor * minor)
                    * half_inverse,
                -major * q / radius,
            ],
            at_ends: [at_end(major + q), at_end(major - q)],
            toward: [sin, cos],
        }
    }
}

/// The torus's tube circles read against a plane or a sphere.
#[derive(Debug, Clone, Copy)]
pub(super) struct TubeCircles<S> {
    tubes: Tubes,
    cut: S,
    coefficients: Coefficients,
    roots: Roots,
    /// Whether the curve in the other surface's parameters is fitted: not
    /// on a sphere whose pole the curve passes through. The torus's always
    /// is.
    other_parameters_fit: bool,
}

/// A point of a component on its tube circle: the circle's angle and
/// `ρ(t)`, the point, and the cosine and sine of its `v`.
struct OnCircle {
    angle: f64,
    radial: Vector,
    point: Point,
    cos_v: f64,
    sin_v: f64,
}

/// The point on the tube circle at `angle`, of sine `sin` and cosine
/// `cos`, on the side `root` of where it grazes the other surface:
/// `(cos v, sin v)` along `(αγ − β root, βγ + α root)`, the root `0` where
/// it grazes it.
#[inline]
fn on_circle(
    tubes: &Tubes,
    coefficients: &Coefficients,
    (angle, sin, cos): (f64, f64, f64),
    root: f64,
) -> OnCircle {
    let (alpha, beta, gamma) = coefficients.on(sin, cos);
    let (along_cos, along_sin) = (alpha * gamma - beta * root, beta * gamma + alpha * root);
    let inverse = 1.0 / along_cos.hypot(along_sin);
    let (cos_v, sin_v) = (along_cos * inverse, along_sin * inverse);
    let radial = tubes.radial(sin, cos);
    OnCircle {
        angle,
        radial,
        point: tubes.point_on(radial, cos_v, sin_v),
        cos_v,
        sin_v,
    }
}

/// The curvature vector of the curve where two surfaces nearly touch, from
/// the unit normal of each and its normal curvature along the curve, as
/// [`TubeCircles::second_derivatives`] reads it: `k = κ₁ n₁ + b m`, `m` the
/// part of `n₂` across `n₁` and `b = (κ₂ − c κ₁) / |m|²`. `1 − c²` keeps no
/// digit of a small angle, and `m` keeps them all.
#[cold]
#[inline(never)]
fn curvature_nearly_touching(
    (first_normal, first_curvature): (Vector, f64),
    (second_normal, second_curvature): (Vector, f64),
) -> Vector {
    let side = first_normal.dot(second_normal).signum();
    let across = first_normal.cross(second_normal).cross(first_normal);
    let sine_squared = across.dot(across);
    // `c = ± (1 − s² / (1 + |c|))`, `|c| ≈ 1`.
    let lacking = sine_squared / (1.0 + (1.0 - sine_squared).max(0.0).sqrt());
    let apart = (second_curvature - side * first_curvature) + side * first_curvature * lacking;
    first_normal * first_curvature + across * (apart / sine_squared)
}

impl<S: CutsTubes> TubeCircles<S> {
    pub(super) fn new(
        torus: &Torus,
        cut: S,
        discriminant: Discriminant,
        reference: [f64; 2],
        crossing_generator: f64,
    ) -> Self {
        let tubes = Tubes::new(torus);
        TubeCircles {
            tubes,
            cut,
            coefficients: cut.coefficients(&tubes),
            roots: Roots {
                discriminant,
                reference,
                crossing_generator,
            },
            other_parameters_fit: true,
        }
    }

    #[inline]
    fn at(&self, component: Component, parameter: f64) -> OnCircle {
        let (angle, sin, cos, root) = self.roots.at(component, parameter);
        on_circle(
            &self.tubes,
            &self.coefficients,
            (angle, sin, cos),
            root.unwrap_or(0.0),
        )
    }

    /// The second derivatives of the curve in arc length at `on`, along
    /// the unit `tangent`, of parameter derivatives `first`. The curvature
    /// vector `k` lies across the tangent, in the plane of the unit
    /// normals `n₁`, `n₂`, and its part along each is that surface's
    /// normal curvature `κᵢ`: `k = a n₁ + b n₂` with `a + b c = κ₁` and
    /// `a c + b = κ₂`, `c = n₁·n₂`.
    #[inline]
    fn second_derivatives(
        &self,
        on: &OnCircle,
        tangent: Vector,
        first: [Vector2D; 2],
    ) -> SecondDerivatives {
        let torus_normal = on.radial * on.cos_v + self.tubes.axis * on.sin_v;
        let torus_curvature = self
            .tubes
            .normal_curvature(tangent, on.radial, on.cos_v, on.sin_v);
        let (cut_normal, cut_curvature) = self.cut.unit_normal_and_curvature(on.point);
        let cosine = torus_normal.dot(cut_normal);
        let sine_squared = 1.0 - cosine * cosine;
        let curvature = if sine_squared < SMALLEST_CROSSING_SINE * SMALLEST_CROSSING_SINE {
            curvature_nearly_touching((torus_normal, torus_curvature), (cut_normal, cut_curvature))
        } else {
            let inverse = 1.0 / sine_squared;
            torus_normal * ((torus_curvature - cosine * cut_curvature) * inverse)
                + cut_normal * ((cut_curvature - cosine * torus_curvature) * inverse)
        };
        let around = self.tubes.around(on.radial);
        let across = self.tubes.axis * on.cos_v - on.radial * on.sin_v;
        SecondDerivatives {
            curvature,
            uv: [
                swept_circle_second_derivative(
                    curvature,
                    (around, across),
                    (self.tubes.major, self.tubes.minor),
                    (on.cos_v, on.sin_v),
                    first[0],
                ),
                self.cut.uv_second_derivative(on.point, first[1], curvature),
            ],
        }
    }

    /// The unit tangent of the curve at `on`, along the cross product of
    /// the two surfaces' normals, before orientation.
    #[inline]
    fn crossing(&self, on: &OnCircle) -> Vector {
        let torus_normal = on.radial * on.cos_v + self.tubes.axis * on.sin_v;
        let along = torus_normal.cross(self.cut.normal(on.point));
        along * (1.0 / along.magnitude())
    }
}

impl<S: CutsTubes> CurveFamily for TubeCircles<S> {
    type Component = Component;

    #[inline]
    fn slides_along(&self, component: Component, _point: Point) -> bool {
        component.reading().slides_along
    }

    #[inline]
    fn point(&self, component: Component, parameter: f64) -> Point {
        self.at(component, parameter).point
    }

    #[inline]
    fn point_and_tangent(&self, component: Component, parameter: f64) -> (Point, Vector) {
        let on = self.at(component, parameter);
        // A tube circle's exact velocity is not written out: where the
        // normals' cross product vanishes, a central difference reads it.
        let tangent = match component.reading().tangent {
            TangentReading::Normals(_) => self.crossing(&on),
            TangentReading::Velocity(_) | TangentReading::Stepped => {
                self.stepped_tangent(component, parameter)
            }
        };
        (on.point, tangent)
    }

    /// The sample, with its second derivatives where the tangent is read
    /// from the normals: then they cross at an angle, and the curvature
    /// vector follows from the surfaces' normal curvatures.
    #[inline]
    fn sample(&self, component: Component, parameter: f64, orientation: f64) -> Sample {
        let on = self.at(component, parameter);
        let crosses_at_an_angle = matches!(component.reading().tangent, TangentReading::Normals(_));
        let tangent = if crosses_at_an_angle {
            self.crossing(&on) * orientation
        } else {
            self.stepped_tangent(component, parameter)
        };
        let (other_uv, other_derivative) = self.cut.uv(on.point, tangent);
        let torus_derivative = self
            .tubes
            .uv_derivative(tangent, on.radial, on.cos_v, on.sin_v);
        Sample {
            parameter,
            point: on.point,
            tangent,
            uv: [Point2D::new(on.angle, on.sin_v.atan2(on.cos_v)), other_uv],
            uv_derivatives: [torus_derivative, other_derivative],
            second_derivatives: crosses_at_an_angle.then(|| {
                self.second_derivatives(&on, tangent, [torus_derivative, other_derivative])
            }),
        }
    }

    /// The way the component runs at its start, from its exact points on
    /// either side: the tangent through a crossing follows its parameter.
    fn orientation(&self, component: Component) -> f64 {
        let TangentReading::Normals(_) = component.reading().tangent else {
            return 1.0;
        };
        let along = self.crossing(&self.at(component, 0.0));
        if along.dot(self.stepped_tangent(component, 0.0)) >= 0.0 {
            1.0
        } else {
            -1.0
        }
    }

    #[inline]
    fn offsets(&self, point: Point) -> [(f64, Vector); 2] {
        [self.tubes.offset(point), self.cut.offset(point)]
    }

    #[inline]
    fn surface_point(&self, side: usize, uv: Point2D) -> Point {
        if side == 0 {
            self.tubes.point(uv)
        } else {
            self.cut.point(uv)
        }
    }

    /// Both of the torus's parameters are angles, the other surface's as
    /// it says ([`CutsTubes::ANGLES`]).
    #[inline]
    fn angles(&self, side: usize) -> [bool; 2] {
        if side == 0 { [true, true] } else { S::ANGLES }
    }

    #[inline]
    fn second_parameters_fit(&self) -> bool {
        self.other_parameters_fit
    }

    fn checked(mut self, confusion: f64) -> Self {
        self.other_parameters_fit = self
            .cut
            .parameters_fit(|point| self.tubes.offset(point).0, confusion);
        self
    }
}

/// How a plane or a sphere cuts a ring torus.
// Read once by the call that makes it: boxed, the loops would allocate.
#[allow(clippy::large_enum_variant)]
enum TubeCut {
    /// The loops of the curve, with how far to move the other surface
    /// along its normal (`γ₀` alone changes) so that it touches the torus
    /// exactly where it touches it within confusion: on the tube circle
    /// towards it or across from it.
    Loops(f64, Loops),
    /// Touching the torus on both those tube circles. `Δ` vanishes at
    /// `cos τ = ± 1` and its leading coefficient is negative, so it is
    /// positive between: the curve passes through both points, crossing
    /// itself at each, and splits into two circles (see
    /// [`bitangent_circles`]).
    Bitangent,
}

/// How `other`, of `coefficients`, cuts the tube circles of `torus`;
/// `None` where two roots of `Δ` nearly meet at a point the curve all but
/// passes through, or at a contact.
#[inline(never)]
fn tube_loops(
    (torus, tubes): (&Torus, &Tubes),
    other: &impl ContactSurface,
    coefficients: Coefficients,
    tol: Tolerance,
) -> Option<TubeCut> {
    let Coefficients {
        alpha: [alpha_constant, alpha_cos],
        beta,
        gamma: [gamma_constant, gamma_cos],
        toward: [sin_theta, cos_theta],
        ..
    } = coefficients;
    // How far the tube circle at `cos τ = side` reaches past the other
    // surface: `√(α² + β²) − |γ|`, and the sign of `γ` there.
    let reach = |side: f64| {
        let (alpha, gamma) = coefficients.at_end(side);
        (alpha.hypot(beta) - gamma.abs(), gamma.signum())
    };
    // `Δ = L x² + 2 B x + K`, `x = cos τ`, and its roots, read from the end
    // `x = ± 1` nearer their middle `−B / L` (see `roots_from_end`).
    let leading = alpha_cos * alpha_cos - gamma_cos * gamma_cos;
    let half_linear = alpha_constant * alpha_cos - gamma_constant * gamma_cos;
    let end = if half_linear * leading <= 0.0 {
        1.0
    } else {
        -1.0
    };
    let roots = || roots_from_end(&coefficients, end);
    let gaps = [reach(1.0).0, reach(-1.0).0];
    let touching = if gaps.iter().all(|gap| gap.abs() > tol.confusion) {
        [false, false]
    } else {
        let graze = Graze {
            torus,
            tubes: *tubes,
            coefficients,
            roots: roots().map(|(first, second)| (end + first, end + second)),
        };
        [
            graze.reads_as_touching(other, 1.0, gaps[0], tol),
            graze.reads_as_touching(other, -1.0, gaps[1], tol),
        ]
    };
    let touching_side = match touching {
        [true, true] => return Some(TubeCut::Bitangent),
        [true, false] => Some(1.0),
        [false, true] => Some(-1.0),
        [false, false] => None,
    };
    let mut shift = 0.0;
    let (lower, upper) = match touching_side {
        Some(side) => {
            let (gap, sign) = reach(side);
            shift = sign * gap;
            // `Δ` vanishes at `side`, and again `s` from it, minus twice
            // its half slope there over `L`.
            let (alpha, gamma) = coefficients.at_end(side);
            let from_side = -2.0 * (alpha_cos * alpha - gamma_cos * (gamma + shift)) / leading;
            if from_side.abs() < THINNEST_BAND_TOUCHING {
                return None;
            }
            let other = side + from_side;
            (side.min(other), side.max(other))
        }
        None => {
            let Some((first, second)) = roots() else {
                return Some(TubeCut::Loops(0.0, Loops::Empty));
            };
            if first.abs().max(second.abs()) <= THIN_BAND {
                let loops = thin_band((end, [first, second]), [sin_theta, cos_theta], -leading);
                return Some(TubeCut::Loops(0.0, loops));
            }
            (end + first.min(second), end + first.max(second))
        }
    };
    // `|L| (cos τ − c₁)(c₂ − cos τ)`, the second factor read from `θ + π`.
    let scale = -leading;
    let factors = [
        LinearForm {
            constant: -lower,
            along_cos: cos_theta,
            along_sin: sin_theta,
        },
        LinearForm {
            constant: scale * upper,
            along_cos: -scale * cos_theta,
            along_sin: -scale * sin_theta,
        },
    ];
    let factor_touching = match touching_side {
        Some(side) if side == lower && side != upper => [true, false],
        Some(_) => [false, true],
        None => [false, false],
    };
    let loops = factored_loops(factors, factor_touching, None)?;
    Some(TubeCut::Loops(shift, loops))
}

/// How far from `cos τ = ± 1` the roots of `Δ` may be and be read as the
/// edges of a band of tube circles there, on their angles (see
/// [`thin_band`]).
const THIN_BAND: f64 = 1e-6;

/// How near `cos τ = ± 1`, where the surfaces touch, the other root of `Δ`
/// may be: nearer, the curve through the contact is a band of tube circles
/// `cos τ` cannot tell apart, left to the numeric search.
const THINNEST_BAND_TOUCHING: f64 = 1e-10;

/// The loops of `Δ = L (x − x₀)(x − x₁)`, `scale = −L` positive and
/// `x = cos τ`, with both roots near `end`, `± 1`: `xₖ = end + sₖ`, `roots`
/// holding the `sₖ`. An edge is `φ` from the tube circle there with
/// `|s| = 1 − cos φ = 2 sin²(φ / 2)`, read from `s` itself: `cos φ` keeps
/// few of its digits, or none, and [`factored_loops`] would lose the band.
///
/// Both roots within the turn are a band on either side of that circle, an
/// arc each; one is a band across it, the other root past the end; none,
/// `Δ < 0` all round.
#[cold]
#[inline(never)]
fn thin_band((end, roots): (f64, [f64; 2]), [sin_theta, cos_theta]: [f64; 2], scale: f64) -> Loops {
    // The factors as `tube_loops` orders them: `cos τ − x₀` from `θ`, `x₀`
    // the lower root, and `x₁ − cos τ` from `θ + π`.
    let offsets = [roots[0].min(roots[1]), roots[0].max(roots[1])];
    let reference = sin_theta.atan2(cos_theta);
    let at_end = reference + if end > 0.0 { 0.0 } else { PI };
    let edge =
        |k: usize| (offsets[k] * end < 0.0).then(|| 2.0 * (0.5 * offsets[k].abs()).sqrt().asin());
    // `sin` and `cos` of the angle `from` past the end, from factor `k`'s
    // reference: the end itself, or across from it.
    let from_reference = |k: usize, from: f64| {
        let (sin, cos) = from.sin_cos();
        if (k == 0) == (end > 0.0) {
            [sin, cos]
        } else {
            [-sin, -cos]
        }
    };
    let arc = |(first, from): (usize, f64), (last, to): (usize, f64)| {
        let mut ends = [Ends::Neither; 2];
        if first == last {
            ends[first] = Ends::Both;
        } else {
            ends[first] = Ends::Start;
            ends[last] = Ends::End;
        }
        Component::Between {
            start: at_end + from,
            end: at_end + to,
            ends,
            start_from_reference: from_reference(first, from),
            end_from_reference: from_reference(last, to),
            crosses: false,
        }
    };
    let (components, count) = match [edge(0), edge(1)] {
        [Some(first), Some(second)] => {
            let ((near, inner), (far, outer)) = if first < second {
                ((0, first), (1, second))
            } else {
                ((1, second), (0, first))
            };
            let components = [
                arc((near, inner), (far, outer)),
                arc((far, -outer), (near, -inner)),
            ];
            (components, 2)
        }
        [Some(half), None] => ([arc((0, -half), (0, half)), Component::Apex], 1),
        [None, Some(half)] => ([arc((1, -half), (1, half)), Component::Apex], 1),
        [None, None] => return Loops::Empty,
    };
    Loops::Arcs {
        discriminant: Discriminant::TwoFactors {
            scale,
            cosines: [end + offsets[0], -(end + offsets[1])],
            shift: [0.0, -1.0],
        },
        reference,
        components,
        count,
        contact: None,
    }
}

/// The roots of `Δ = α² + β² − γ²` in `x = cos τ`, `α = α₀ + α₁ x` and
/// `γ = γ₀ + γ₁ x`, each read as `s` in `x = end + s` from `end`, `± 1`:
/// `None` where `Δ` has none.
///
/// In `s`, `Δ = L s² + 2 (α₁ α(end) − γ₁ γ(end)) s + Δ(end)`, with
/// `L = α₁² − γ₁²`. Two roots near an end bound a band of tube circles
/// beside the one there: a sphere just wider than the tube, centred near
/// the centre circle, crosses the torus along a band `φ` wide around the
/// axis, `cos τ` within `φ² / 2` of `± 1`, and its two roots are a
/// fraction of that apart (#452). Read in `x`, the discriminant that
/// separates them is that fraction squared against terms of the size of
/// the torus, below their rounding, and the band is lost. Read in `s`,
/// each coefficient is of the size of the band, `α(end)` and `γ(end)`
/// the circle's own reach and gap, each read there without cancellation
/// (see [`Coefficients::at_end`]).
#[inline]
fn roots_from_end(coefficients: &Coefficients, end: f64) -> Option<(f64, f64)> {
    let (alpha_cos, beta, gamma_cos) = (
        coefficients.alpha[1],
        coefficients.beta,
        coefficients.gamma[1],
    );
    let leading = alpha_cos * alpha_cos - gamma_cos * gamma_cos;
    let (alpha_end, gamma_end) = coefficients.at_end(end);
    let half_linear = alpha_cos * alpha_end - gamma_cos * gamma_end;
    let constant = alpha_end * alpha_end + beta * beta - gamma_end * gamma_end;
    let discriminant = half_linear * half_linear - leading * constant;
    if discriminant < 0.0 {
        return None;
    }
    let q = -(half_linear + discriminant.sqrt().copysign(half_linear));
    // `q` vanishes only with `Δ`'s value and slope at the end: a double
    // root there.
    Some(if q == 0.0 {
        (0.0, 0.0)
    } else {
        (q / leading, constant / q)
    })
}

/// A torus whose tube circle towards or across from another surface comes
/// within confusion of grazing it, with the roots of `Δ` for the surfaces
/// as given.
struct Graze<'a> {
    torus: &'a Torus,
    tubes: Tubes,
    coefficients: Coefficients,
    roots: Option<(f64, f64)>,
}

impl Graze<'_> {
    /// Whether the tube circle at `cos τ = side`, which reaches `gap` past
    /// `other`, is read as grazing it: where the curve stays within
    /// confusion of the point where it would (see `reads_as_touching`).
    /// The curve runs around or through that point where the circle
    /// crosses the other surface, or where the root of `Δ` nearest the
    /// circle is within the turn: the circles beside it cross the surface.
    /// Otherwise the surfaces stand apart there.
    ///
    /// A circle whose distance from `other` varies around it, by
    /// `√(α² + β²)` either way, about as little as `gap` has no such
    /// point: a sphere a hair from holding it touches the torus along the
    /// whole circle or not at all (see [`holding_tube_circles`]).
    #[cold]
    #[inline(never)]
    fn reads_as_touching(
        &self,
        other: &impl ContactSurface,
        side: f64,
        gap: f64,
        tol: Tolerance,
    ) -> bool {
        let (alpha, _) = self.coefficients.at_end(side);
        let varies = alpha.hypot(self.coefficients.beta);
        if gap.abs() > tol.confusion || gap.abs() > 0.5 * varies {
            return false;
        }
        let nearest_root = self.roots.map(|(first, second)| {
            if (first - side).abs() <= (second - side).abs() {
                first
            } else {
                second
            }
        });
        let crossing = gap > 0.0 || nearest_root.is_some_and(|root| root.abs() < 1.0);
        let overlap = if crossing { gap.abs() } else { -gap.abs() };
        let [sin_theta, cos_theta] = self.coefficients.toward;
        let size = self.tubes.major + self.tubes.minor;
        let angle = sin_theta.atan2(cos_theta) + if side > 0.0 { 0.0 } else { PI };
        let (sin, cos) = angle.sin_cos();
        let contact = on_circle(&self.tubes, &self.coefficients, (angle, sin, cos), 0.0).point;
        reads_as_touching(self.torus, other, contact, overlap, size, tol)
    }
}

/// The two circles where the other surface of `coefficients` touches the
/// torus on the tube circles towards it and across from it, at `P₁` and
/// `P₂`. The curve is symmetric about the plane through the axis and
/// those points, so each circle runs once around through both: through
/// `P₁`, `P₂` and one of the two points on the tube circle a quarter turn
/// from them. `None` where those miss the surfaces by more than
/// confusion, the two not touching after all.
fn bitangent_circles(
    tubes: &Tubes,
    coefficients: &Coefficients,
    tol: Tolerance,
) -> Option<CrossingCircles> {
    let [sin_theta, cos_theta] = coefficients.toward;
    let theta = sin_theta.atan2(cos_theta);
    let at = |angle: f64, root: f64| {
        let (sin, cos) = angle.sin_cos();
        on_circle(tubes, coefficients, (angle, sin, cos), root).point
    };
    let (touching, across) = (at(theta, 0.0), at(theta + PI, 0.0));
    let (alpha, beta, gamma) = coefficients.at(0.0);
    let root = (alpha * alpha + beta * beta - gamma * gamma)
        .max(0.0)
        .sqrt();
    let circles = [root, -root].map(|root| {
        Circle::from_three_points(touching, at(theta + FRAC_PI_2, root), across, tol).ok()
    });
    let [Some(first), Some(second)] = circles else {
        return None;
    };
    let on_torus = |circle: &Circle| {
        (0..8).all(|k| {
            let point = circle.point_at((f64::from(k) + 0.5) * TAU / 8.0);
            tubes.offset(point).0.abs() <= tol.confusion
        })
    };
    (on_torus(&first) && on_torus(&second)).then_some(CrossingCircles {
        circles: [first, second],
        touching_points: [touching, across],
    })
}

/// The intersection of a ring torus and a plane in no special position
/// (see [`tube_circles`](self)): the spiric section, the point where the
/// plane touches the torus, or the two circles through the two points
/// where it touches it twice (the Villarceau circles of a plane read
/// within confusion of their own). `None` for a horn or spindle torus,
/// and where a closed form misses by more than confusion: two roots of
/// `Δ` nearly meeting, or the circles through two points of touching off
/// the torus.
pub(in crate::operations::intersect::exact) fn torus_plane(
    torus: &Torus,
    plane: &Plane,
    tol: Tolerance,
) -> Option<TorusPlaneIntersection> {
    let tubes = Tubes::of_ring(torus, tol)?;
    let cut = OtherPlane::new(plane);
    let coefficients = cut.coefficients(&tubes);
    let (shift, loops) = match tube_loops((torus, &tubes), plane, coefficients, tol)? {
        TubeCut::Loops(shift, loops) => (shift, loops),
        TubeCut::Bitangent => {
            let circles = bitangent_circles(&tubes, &coefficients, tol)?;
            return Some(TorusPlaneIntersection::CrossingCircles(circles));
        }
    };
    let plane = if shift == 0.0 {
        *plane
    } else {
        // `γ₀ = n·(O − C)` grows with the origin moved along `n`.
        let frame = plane.frame();
        Plane::from_frame(
            Frame::from_axes(
                frame.origin() + frame.z_direction() * shift,
                frame.x_direction(),
                frame.y_direction(),
                frame.z_direction(),
            )
            .ok()?,
        )
    };
    let coefficients = OtherPlane::new(&plane).coefficients(&tubes);
    let grazing = |angle: f64| {
        let (sin, cos) = angle.sin_cos();
        on_circle(&tubes, &coefficients, (angle, sin, cos), 0.0).point
    };
    loops.into_result(
        |discriminant, reference, components, contact: Option<f64>| {
            Some(TorusPlaneIntersection::Quartic(QuarticCurve::new(
                Surfaces::TorusPlane(*torus, plane),
                discriminant,
                reference,
                true,
                components,
                contact.map(grazing),
                tol,
            )))
        },
        |angle| Some(TorusPlaneIntersection::TangentPoint(grazing(angle))),
        // Touching twice and nowhere else: the plane would be across the
        // axis, read before.
        |_| None,
        Some(TorusPlaneIntersection::Empty),
    )
}

/// The intersection of a ring torus and a sphere whose centre is off its
/// axis (see [`tube_circles`](self)): the two tube circles the sphere
/// holds, where its centre lies in the torus's plane `√(ρ² − r²)` from
/// both; the quartic; the point where the sphere touches the torus; or
/// the two circles through the two points where it touches it twice.
/// `None` as for [`torus_plane`].
pub(in crate::operations::intersect::exact) fn torus_sphere(
    torus: &Torus,
    sphere: &Sphere,
    tol: Tolerance,
) -> Option<TorusSphereIntersection> {
    let tubes = Tubes::of_ring(torus, tol)?;
    if let Some(circles) = holding_tube_circles(torus, &tubes, sphere, tol) {
        return Some(circles);
    }
    let cut = OtherSphere::new(sphere);
    let coefficients = cut.coefficients(&tubes);
    let (shift, loops) = match tube_loops((torus, &tubes), sphere, coefficients, tol)? {
        TubeCut::Loops(shift, loops) => (shift, loops),
        TubeCut::Bitangent => {
            let circles = bitangent_circles(&tubes, &coefficients, tol)?;
            return Some(TorusSphereIntersection::CrossingCircles(circles));
        }
    };
    let sphere = if shift == 0.0 {
        *sphere
    } else {
        // `γ₀ = (ρ² − …) / 2ρ`: `ρ²` grows by `2ρ` times the shift.
        let radius = sphere.radius();
        of_radius(sphere, (radius * radius + 2.0 * radius * shift).sqrt())
    };
    let coefficients = OtherSphere::new(&sphere).coefficients(&tubes);
    let grazing = |angle: f64| {
        let (sin, cos) = angle.sin_cos();
        on_circle(&tubes, &coefficients, (angle, sin, cos), 0.0).point
    };
    loops.into_result(
        |discriminant, reference, components, contact: Option<f64>| {
            Some(TorusSphereIntersection::Quartic(QuarticCurve::new(
                Surfaces::TorusSphere(*torus, sphere),
                discriminant,
                reference,
                true,
                components,
                contact.map(grazing),
                tol,
            )))
        },
        |angle| Some(TorusSphereIntersection::TangentPoint(grazing(angle))),
        |_| None,
        Some(TorusSphereIntersection::Empty),
    )
}

/// The tube circles `sphere` holds: with its centre `S` in the torus's
/// plane, `q` from the axis, the tube circle at `τ` with
/// `cos τ = −R / q` lies at `√(q² − R² + r²)` from `S` all round. A
/// sphere of that radius holds the two at `± τ`, or touches the torus
/// along the one where they merge, its centre on the core circle.
///
/// Within confusion of touching along it, the sphere is read as touching
/// only where the curve stays within confusion of the circle (see
/// `reads_as_touching`). Its centre `δ` out from the core circle and `h`
/// above its plane, its radius `s` wider than the tube, it passes
/// `s + δ cos v + h sin v` through the torus at `v` around the tube
/// circle, where they bend apart by `κ = R / (r (R + r cos v))` across
/// it: the most it passes through anywhere, `s + √(δ² + h²)`, against the
/// least `κ`, at the outer equator, bounds how far the curve strays.
/// Beyond that, the two tube circles it holds are read where its centre
/// is out from the core circle and they stand for the curve within
/// confusion: the surfaces cross along them at the angle whose sine is
/// `√(q² − R²) / ρ`, and the gap over that sine counts (see
/// `parted_conics_read_as_given`). `None` otherwise: the curve is a thin
/// band of tube circles, read from its edges' angles (see [`thin_band`]).
fn holding_tube_circles(
    torus: &Torus,
    tubes: &Tubes,
    sphere: &Sphere,
    tol: Tolerance,
) -> Option<TorusSphereIntersection> {
    let w = tubes.origin - sphere.center();
    let (theta, q) = tubes.angle_of(w);
    let (major, minor) = (tubes.major, tubes.minor);
    let height = w.dot(tubes.axis);
    if height.abs() > tol.confusion || q < major - tol.confusion {
        return None;
    }
    let radius = sphere.radius();
    let reach = (q * q - major * major).max(0.0).sqrt().hypot(minor);
    if (reach - radius).abs() > tol.confusion {
        return None;
    }
    let off_circle = (q - major).hypot(height);
    if (radius - minor).abs() + off_circle <= tol.confusion
        && reads_as_touching_across(
            (torus, sphere),
            major / (minor * (major + minor)),
            sphere.center(),
            radius - minor + off_circle,
            major + minor + radius,
            tol,
        )
    {
        return Some(TorusSphereIntersection::TangentCircle(
            torus.u_iso(theta + PI).ok()?,
        ));
    }
    if q <= major {
        return None;
    }
    let half = (-major / q).acos();
    let (first, second) = (
        torus.u_iso(theta - half).ok()?,
        torus.u_iso(theta + half).ok()?,
    );
    let gap = (reach - radius).abs() + height.abs();
    parted_conics_read_as_given(
        (torus, sphere),
        first.point_at(0.0),
        gap,
        major + minor + radius,
        tol,
    )
    .then_some(TorusSphereIntersection::TwoCircles(first, second))
}
