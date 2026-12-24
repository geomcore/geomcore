//! Where two curves in space come nearest about a pair of starting
//! parameters (ADR 0060).
//!
//! Two curves that do not lie in one plane meet only where each crosses
//! the other's plane, so the closed forms read them there. Curves that
//! pass within confusion of each other without meeting cross the other's
//! plane away from where they pass nearest: by up to confusion over the
//! sine of the angle at which they cross it. Starting at such a crossing,
//! this search follows the distance between the curves down to its least
//! value.

use crate::geometry::curves::ParametricCurve;
use crate::operations::intersect::one_contact::curves_stay_together;
use crate::{InlineList, Point, Tolerance};

/// The most Newton steps of the search.
const STEPS: u32 = 16;

/// The most halvings of a step that does not bring the curves nearer.
const HALVINGS: u32 = 8;

/// How many confusions apart the quadratic model of the distance may
/// predict the curves' nearest approach and the search go on: beyond, with
/// the model promising less than half the distance and the curves more
/// than [`FAR`] confusions apart, they pass far apart there and the search
/// stops. Within it, a start between two approaches forks towards both.
const MODEL_REACH: f64 = 16.0;

/// How many confusions apart the curves must stand for the quadratic
/// model to stop the search: nearer, the distance between curves near
/// tangency is quartic rather than quadratic in the parameters and the
/// model's least value says little.
const FAR: f64 = 1024.0;

/// The rounding of a point's coordinates, as a share of the largest:
/// distances that differ by less are equal.
const POINT_ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The most doublings of the step that leaves a start between two
/// approaches.
const LEAVING_STEPS: u32 = 64;

/// Where two curves come nearest.
#[derive(Debug, Clone, Copy)]
pub(crate) struct NearestApproach {
    /// The parameter on the first curve.
    pub(crate) first_parameter: f64,
    /// The parameter on the second curve.
    pub(crate) second_parameter: f64,
    /// The midpoint of the two curves' points: within half their distance
    /// of each.
    pub(crate) point: Point,
}

/// The search's place: both parameters, both points and their squared
/// distance.
#[derive(Clone, Copy)]
struct Place {
    s: f64,
    t: f64,
    p: Point,
    q: Point,
    squared: f64,
}

impl Place {
    fn at<A, B>(first: &A, s: f64, second: &B, t: f64) -> Place
    where
        A: ParametricCurve + ?Sized,
        B: ParametricCurve + ?Sized,
    {
        let (p, q) = (first.point_at(s), second.point_at(t));
        let offset = p - q;
        Place {
            s,
            t,
            p,
            q,
            squared: offset.dot(offset),
        }
    }
}

/// How a descent ended.
enum Descent {
    /// At the least distance it reached.
    Settled(Place),
    /// At a place between two approaches, where the distance falls both
    /// ways along `(ds, dt)`.
    Between(Place, (f64, f64)),
    /// Where the curves pass far apart.
    Apart,
}

/// Where `first` and `second` come within confusion of each other about
/// the parameters `s` and `t`: at most two places, one each way when the
/// start lies between two approaches, or the one reached and another a
/// hump of the distance away along both curves.
///
/// Newton's method on half the squared distance between the curves'
/// points, in both parameters at once, each step halved until it brings
/// the points nearer. Where that function is not convex, the step drops
/// the curvature terms (Gauss–Newton), and it stops where the curves'
/// tangents are parallel and nothing else bounds it. Near the other curve
/// (within [`MODEL_REACH`] confusions), a start where the distance falls
/// both ways along the direction of negative curvature, between two
/// approaches, forks: each way is followed by doubling steps while the
/// distance falls, then searched again. The search stops as soon as the
/// curves stand more than [`FAR`] confusions apart and the quadratic model
/// puts their nearest approach more than [`MODEL_REACH`] confusions away
/// and less than halfway nearer: a crossing of the plane far from the
/// other curve costs one step.
pub(crate) fn nearest_approaches<A, B>(
    first: &A,
    s: f64,
    second: &B,
    t: f64,
    tol: Tolerance,
) -> InlineList<NearestApproach, 2>
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let mut found: InlineList<NearestApproach, 2> = InlineList::new();
    let start = Place::at(first, s, second, t);
    match descend(first, second, start, true, tol) {
        Descent::Settled(place) => keep(&mut found, place, tol),
        Descent::Between(place, (ds, dt)) => {
            for sign in [-1.0, 1.0] {
                let start = leave(first, second, place, (sign * ds, sign * dt), tol);
                match descend(first, second, start, false, tol) {
                    Descent::Settled(end) | Descent::Between(end, _) => keep(&mut found, end, tol),
                    Descent::Apart => {}
                }
            }
        }
        Descent::Apart => {}
    }
    // Curves near tangency may come within confusion twice, a hump apart:
    // searched along both curves from the one approach found.
    if let [approach] = found[..] {
        let place = Place::at(
            first,
            approach.first_parameter,
            second,
            approach.second_parameter,
        );
        keep_over_humps(&mut found, first, second, place, tol);
    }
    found
}

/// Where `first` and `second` come within confusion of each other a hump
/// of their distance away from the parameters `s` and `t`, where they
/// pass within confusion without crossing: at most one each way along
/// both curves (see [`over_hump`]).
pub(crate) fn approaches_over_humps<A, B>(
    first: &A,
    s: f64,
    second: &B,
    t: f64,
    tol: Tolerance,
) -> InlineList<NearestApproach, 2>
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let mut found = InlineList::new();
    keep_over_humps(
        &mut found,
        first,
        second,
        Place::at(first, s, second, t),
        tol,
    );
    found
}

/// How far the sine of the angle between the planes of two curves, or
/// between a line and a curve's plane, may pass the size below for the
/// curves to be read as [nearly coplanar](nearly_coplanar), squared.
const NEARLY_COPLANAR: f64 = 8.0;

/// Whether curves whose planes meet at an angle of the given sine may come
/// within confusion of each other twice, away from where one crosses the
/// other's plane: `radius` is their least radius of curvature.
///
/// Flattened into one plane the curves meet twice, `h` either side of
/// where they are nearest tangency, and part by `h² / 2R` between, `R`
/// their relative radius of curvature. That is more than confusion, two
/// contacts rather than one, for `h² > 2R` confusions; and tilted by the
/// sine `s` they are still within confusion there for `s h` up to one. So
/// `s² ≤ confusion / 2R`, and `R` is at least half of `radius`.
#[inline]
pub(crate) fn nearly_coplanar(sine_squared: f64, radius: f64, tol: Tolerance) -> bool {
    sine_squared * radius <= NEARLY_COPLANAR * tol.confusion
}

/// `found`, with the approaches of two [nearly coplanar](nearly_coplanar)
/// curves reached from `starts`, the parameters where they meet flattened
/// into one plane: those that are not one contact with an approach already
/// there, while room remains, ordered along the first curve.
#[cold]
#[inline(never)]
pub(crate) fn with_flattened_approaches<A, B>(
    first: &A,
    second: &B,
    mut found: InlineList<NearestApproach, 2>,
    starts: &[(f64, f64)],
    tol: Tolerance,
) -> InlineList<NearestApproach, 2>
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let parameters = |near: &NearestApproach| (near.first_parameter, near.second_parameter);
    for &(s, t) in starts {
        for near in nearest_approaches(first, s, second, t, tol).iter() {
            if found.len() < 2
                && !found.iter().any(|kept| {
                    curves_stay_together(first, second, parameters(kept), parameters(near), tol)
                })
            {
                found.push(*near);
            }
        }
    }
    found.sort_unstable_by(|a, b| a.first_parameter.total_cmp(&b.first_parameter));
    found
}

/// Adds to `found` the approaches a hump away from `place`, each way.
fn keep_over_humps<A, B>(
    found: &mut InlineList<NearestApproach, 2>,
    first: &A,
    second: &B,
    place: Place,
    tol: Tolerance,
) where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    for sign in [-1.0, 1.0] {
        if let Some(over) = over_hump(first, second, place, sign, tol)
            && let Descent::Settled(other) | Descent::Between(other, _) =
                descend(first, second, over, false, tol)
        {
            keep(found, other, tol);
        }
    }
}

/// Adds the approach at `place` to `found` when the curves stand within
/// confusion there, apart from an approach already found: two searches may
/// settle on one flat approach.
fn keep(found: &mut InlineList<NearestApproach, 2>, place: Place, tol: Tolerance) {
    if let Some(approach) = within_confusion(place, tol)
        && found.len() < 2
        && found
            .iter()
            .all(|kept| kept.point.distance(approach.point) > tol.confusion)
    {
        found.push(approach);
    }
}

/// The approach at `place`, when the curves stand within confusion there.
fn within_confusion(place: Place, tol: Tolerance) -> Option<NearestApproach> {
    let point = place.p + (place.q - place.p) * 0.5;
    let largest = point.x.abs().max(point.y.abs()).max(point.z.abs());
    let confusion = tol.confusion.max(POINT_ROUNDING * largest);
    (place.squared.sqrt() <= confusion).then_some(NearestApproach {
        first_parameter: place.s,
        second_parameter: place.t,
        point,
    })
}

/// Newton's descent from `place` (see [`nearest_approaches`]); `fork`
/// says whether a place between two approaches is reported as such.
fn descend<A, B>(first: &A, second: &B, mut place: Place, fork: bool, tol: Tolerance) -> Descent
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let reach = MODEL_REACH * tol.confusion;
    let far = FAR * tol.confusion;
    // A step of the points shorter than this changes nothing resolvable.
    let settled = 1e-6 * tol.confusion;
    for _ in 0..STEPS {
        if place.squared == 0.0 {
            break;
        }
        let (s, t) = (place.s, place.t);
        let offset = place.p - place.q;
        let (first_tangent, second_tangent) = (first.derivative(s, 1), second.derivative(t, 1));
        let gradient = (offset.dot(first_tangent), -offset.dot(second_tangent));
        let coupling = -first_tangent.dot(second_tangent);
        let (first_speed, second_speed) = (
            first_tangent.dot(first_tangent),
            second_tangent.dot(second_tangent),
        );
        let (mut along_first, mut along_second) = (
            first_speed + offset.dot(first.derivative(s, 2)),
            second_speed - offset.dot(second.derivative(t, 2)),
        );
        let mut determinant = along_first * along_second - coupling * coupling;
        if !(along_first > 0.0 && determinant > 0.0) {
            if fork && place.squared <= reach * reach {
                // The direction of the Hessian's least eigenvalue.
                let half = 0.5 * (along_first - along_second);
                let least = 0.5 * (along_first + along_second) - half.hypot(coupling);
                let (u, v) = (coupling, least - along_first);
                let (w, x) = (least - along_second, coupling);
                let direction = if u.hypot(v) >= w.hypot(x) {
                    (u, v)
                } else {
                    (w, x)
                };
                if least < 0.0 && direction.0.is_finite() && direction.1.is_finite() {
                    return Descent::Between(place, direction);
                }
            }
            (along_first, along_second) = (first_speed, second_speed);
            determinant = along_first * along_second - coupling * coupling;
            if determinant.is_nan() || determinant <= 0.0 {
                break;
            }
        }
        let ds = -(along_second * gradient.0 - coupling * gradient.1) / determinant;
        let dt = -(along_first * gradient.1 - coupling * gradient.0) / determinant;
        // The model of the squared distance at the step's end.
        let predicted = place.squared + gradient.0 * ds + gradient.1 * dt;
        if place.squared > far * far
            && predicted > reach * reach
            && predicted > 0.25 * place.squared
        {
            return Descent::Apart;
        }
        let mut fraction = 1.0;
        let mut moved = false;
        for _ in 0..HALVINGS {
            let next = Place::at(first, s + fraction * ds, second, t + fraction * dt);
            if next.squared <= place.squared {
                place = next;
                moved = true;
                break;
            }
            fraction *= 0.5;
        }
        let step = fraction * (ds.abs() * first_speed.sqrt() + dt.abs() * second_speed.sqrt());
        if !moved || step <= settled {
            break;
        }
    }
    Descent::Settled(place)
}

/// The most steps along both curves from an approach, looking for a
/// second one beyond a hump, and the ratio of their lengths: fine enough
/// not to step over a dip as wide as the hump before it.
const HUMP_STEPS: u32 = 48;
const HUMP_GROWTH: f64 = 1.25;

/// A place past a hump of the distance from the approach `place`, moving
/// both curves the same way, `sign` along the first: steps growing from a
/// few confusions' length, the second curve's parameter kept at the foot
/// of the first's point, until the distance falls again. `None` when it
/// grows beyond [`MODEL_REACH`] confusions first: the curves part there.
fn over_hump<A, B>(first: &A, second: &B, place: Place, sign: f64, tol: Tolerance) -> Option<Place>
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let (first_tangent, second_tangent) =
        (first.derivative(place.s, 1), second.derivative(place.t, 1));
    let (first_speed, second_speed) = (first_tangent.magnitude(), second_tangent.magnitude());
    if !(first_speed > 0.0 && second_speed > 0.0) {
        return None;
    }
    // Unit lengths along each curve, the same way in space.
    let ds = sign / first_speed;
    let dt = sign * first_tangent.dot(second_tangent).signum() / second_speed;
    let reach = MODEL_REACH * tol.confusion;
    let mut length = 4.0 * tol.confusion;
    let mut previous = place.squared;
    let mut risen = false;
    for _ in 0..HUMP_STEPS {
        let s = place.s + length * ds;
        let mut t = place.t + length * dt;
        // Two Newton steps towards the foot of the first curve's point.
        let p = first.point_at(s);
        for _ in 0..2 {
            let offset = second.point_at(t) - p;
            let tangent = second.derivative(t, 1);
            let curvature = tangent.dot(tangent) + offset.dot(second.derivative(t, 2));
            if curvature > 0.0 {
                t -= offset.dot(tangent) / curvature;
            }
        }
        let next = Place::at(first, s, second, t);
        if next.squared > reach * reach || !next.squared.is_finite() {
            return None;
        }
        if next.squared > previous {
            risen = true;
        } else if risen {
            return Some(next);
        }
        previous = next.squared;
        length *= HUMP_GROWTH;
    }
    None
}

/// The place where the distance stops falling along `(ds, dt)` from
/// `place`, by steps doubling from about a confusion's length. At a
/// start between two approaches the distance can stay flat or wobble in
/// rounding over the first steps: they are passed until it falls past
/// [`POINT_ROUNDING`] of the coordinates, so each fork leaves the start
/// rather than both searching again from it (#552).
fn leave<A, B>(first: &A, second: &B, place: Place, (ds, dt): (f64, f64), tol: Tolerance) -> Place
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let length = ds.abs() * first.derivative(place.s, 1).magnitude()
        + dt.abs() * second.derivative(place.t, 1).magnitude();
    if length.is_nan() || length <= 0.0 {
        return place;
    }
    let mut fraction = tol.confusion / length;
    let largest = [place.p, place.q]
        .iter()
        .map(|point| point.x.abs().max(point.y.abs()).max(point.z.abs()))
        .fold(0.0, f64::max);
    let left = place.squared.sqrt() - POINT_ROUNDING * largest;
    let mut best = place;
    let mut fell = false;
    for _ in 0..LEAVING_STEPS {
        let next = Place::at(
            first,
            place.s + fraction * ds,
            second,
            place.t + fraction * dt,
        );
        if next.squared.is_finite() && next.squared < best.squared {
            best = next;
            fell |= next.squared.sqrt() < left;
        } else if fell {
            break;
        }
        fraction *= 2.0;
    }
    best
}
