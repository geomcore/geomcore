//! Whether two hits of a pair of shapes are one contact (ADR 0034): the
//! shapes stay within confusion of each other all the way between them.
//! The numeric searches merge their hits by it, and the closed forms of
//! curves tilted just out of one plane tell two approaches from one.

use crate::geometry::curves::ParametricCurve;
use crate::operations::search_domain::curve_way;
use crate::{Point, Tolerance};

/// Whether shapes `gap` apart at each fraction of the way between two hits
/// stay within confusion there: read at the quarter, half and
/// three-quarter points.
///
/// The distance between two hits is not the test, since it has no
/// size-free threshold. At a near-tangent contact the two roots of a
/// near-double root sit about `sqrt(tol.confusion)` apart, yet the shapes
/// stay within confusion over that stretch, so they are one contact.
/// Between two transversal crossings the shapes part by more than
/// confusion once the crossings are far enough apart to be two hits.
pub(crate) fn stay_together(gap: impl Fn(f64) -> f64, tol: Tolerance) -> bool {
    [0.25, 0.5, 0.75]
        .into_iter()
        .all(|fraction| gap(fraction) <= tol.confusion)
}

/// Whether `first` and `second` stay within confusion of each other
/// between two hits, each given by its parameter on either curve, the
/// shorter way round a closed curve.
pub(crate) fn curves_stay_together<A, B>(
    first: &A,
    second: &B,
    (s0, t0): (f64, f64),
    (s1, t1): (f64, f64),
    tol: Tolerance,
) -> bool
where
    A: ParametricCurve + ?Sized,
    B: ParametricCurve + ?Sized,
{
    let (on_first, on_second) = (
        curve_way(first, s0, s1, tol),
        curve_way(second, t0, t1, tol),
    );
    stay_together(
        |fraction| {
            first
                .point_at(on_first.at(fraction))
                .distance(second.point_at(on_second.at(fraction)))
        },
        tol,
    )
}

/// `hits`, ordered along the first curve, without those that are one
/// contact with the hit kept before them (`same`), and on a first curve
/// that is `closed` without a last hit that is one contact with the first,
/// across its seam. Of two hits that are one contact, the one where the
/// shapes come closer (`gap`) is kept, the earlier on a tie.
///
/// Only neighbours are compared. The roots of one contact are neighbours
/// in the first curve's parameter, and two hits far apart can pass the
/// test by accident: the probes between them can land on other crossings,
/// as at `x = 1, 2, 3` between the crossings at `x = 0` and `x = 4` of a
/// curve meeting the other shape at each integer.
#[inline]
pub(crate) fn distinct_contacts<H>(
    hits: Vec<H>,
    closed: impl FnOnce() -> bool,
    point: impl Fn(&H) -> Point,
    stays: impl Fn(&H, &H) -> bool,
    gap: impl Fn(&H) -> f64,
    tol: Tolerance,
) -> Vec<H> {
    let same =
        |kept: &H, hit: &H| point(kept).distance(point(hit)) <= tol.confusion || stays(kept, hit);
    let mut distinct: Vec<H> = Vec::with_capacity(hits.len());
    for hit in hits {
        match distinct.last_mut() {
            Some(kept) if same(kept, &hit) => {
                if gap(&hit) < gap(kept) {
                    *kept = hit;
                }
            }
            _ => distinct.push(hit),
        }
    }
    if let [first, .., last] = distinct.as_slice()
        && closed()
        && same(first, last)
    {
        if gap(last) < gap(first) {
            distinct.remove(0);
        } else {
            distinct.pop();
        }
    }
    distinct
}
