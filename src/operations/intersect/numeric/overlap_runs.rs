//! Overlaps found by the numeric search: the runs along which a curve
//! lies on the other operand, joined from the hits and regions the
//! search left where it could not separate the operands.
//!
//! Where a curve lies on the other operand, the Bézier-hull search never
//! separates its pieces: it stops with an `Unseparated` region and keeps
//! the hits it found along the way. Before the result is built, the hits
//! and regions are taken in order along the (first) curve, and two
//! consecutive ones are joined when the curve stays on the other operand
//! between them: samples of the stretch lie within `tol.confusion` of it,
//! and the curve's tangent there runs along it. A joined run is then
//! extended to where the curve leaves the other operand, located by
//! halving, and reported as an overlap: the hits inside it are dropped,
//! and the regions inside it give way to one region over it. The result
//! stays `Incomplete`, since samples, not a proof, found the overlap.
//!
//! The sampled curve-surface search proves nothing and leaves no region:
//! where the curve lies on the surface, its hits crowd along it, and they
//! are joined the same way. That result stays `Sampled`.

use crate::geometry::curves::ParametricCurve;
use crate::geometry::surfaces::ParametricSurface;
use crate::math::numeric::brent_minimum;
use crate::math::parameter_domain::ParameterDomain;
use crate::math::parameter_range::{shifted_from_start, whole_turns};
use crate::operations::intersect::numeric::curve_curve::{distinct_contacts, grazing_multiplicity};
use crate::operations::intersect::results::completeness::{meet, merged};
use crate::operations::intersect::{
    Completeness, CurveCurveHit, CurveCurveOverlap, CurveCurveRegion, CurveSurfaceHit,
    CurveSurfaceOverlap, CurveSurfaceRegion, IncompleteReason,
};
use crate::operations::search_domain::{curve_domain, curve_turn};
use crate::{BoundingBox, Point, Tolerance, Vector};

/// Intervals each stretch is cut into to check that the curve lies on the
/// other operand along it.
const RUN_SAMPLES: usize = 8;

/// Halvings locating where a run ends; past 60 the interval is below the
/// spacing of doubles.
const END_HALVINGS: usize = 60;

/// Doublings of the step searching for the end of a run along an
/// unbounded curve.
const UNBOUNDED_DOUBLINGS: usize = 64;

/// Newton iterations following a point of the first curve onto the
/// second.
const FOOT_ITERATIONS: usize = 30;

/// Joins the hits and regions of a numeric curve-surface search into the
/// curve's runs lying on the surface (see the module documentation).
/// A complete result has no run and comes back as it is.
pub(crate) fn curve_surface_overlaps<C, S>(
    curve: &C,
    surface: &S,
    hits: Vec<CurveSurfaceHit>,
    completeness: Completeness<CurveSurfaceRegion>,
    tol: Tolerance,
) -> (
    Vec<CurveSurfaceHit>,
    Vec<CurveSurfaceOverlap>,
    Completeness<CurveSurfaceRegion>,
)
where
    C: ParametricCurve,
    S: ParametricSurface,
{
    // A sampled search leaves no region: its hits alone show the runs,
    // and the result stays sampled.
    let (reason, regions) = match completeness {
        Completeness::Complete => return (hits, Vec::new(), completeness),
        Completeness::Sampled => (None, Vec::new()),
        Completeness::Incomplete { reason, regions } => (Some(reason), regions),
    };
    let rebuilt = |reason: Option<IncompleteReason>, regions| match reason {
        Some(reason) => Completeness::Incomplete { reason, regions },
        None => Completeness::Sampled,
    };
    let mut on = |t: f64, spacing: f64| {
        let (p, d) = curve.first_derivatives(t);
        let foot = surface.project_point(p, tol);
        if foot.distance > tol.confusion {
            return false;
        }
        let (_, [su, sv]) = surface.first_derivatives(foot.u, foot.v);
        let normal = su.cross(sv);
        // A degenerate normal (a pole) leaves the distance to decide.
        let across = d.dot(normal).abs() / normal.magnitude().max(f64::MIN_POSITIVE);
        normal.magnitude() <= f64::EPSILON * su.magnitude() * sv.magnitude()
            || across * spacing <= 2.0 * tol.confusion
    };
    let anchors = hits
        .iter()
        .map(|hit| (hit.curve_parameter, hit.curve_parameter))
        .chain(regions.iter().map(|region| region.curve_range))
        .collect();
    let runs = lying_runs(
        anchors,
        curve.bounds(),
        &mut on,
        &across_the_model(curve, tol),
    );
    let runs: Vec<(f64, f64)> = runs
        .into_iter()
        .filter(|&run| {
            longer_than_confusion(curve, run, tol)
                && settled(run, tol, |t| {
                    // The projection's own distance snaps to zero within
                    // confusion: measure to its point.
                    let p = curve.point_at(t);
                    Some(p.distance(surface.project_point(p, tol).point))
                })
        })
        .collect();
    if runs.is_empty() {
        return (hits, Vec::new(), rebuilt(reason, regions));
    }
    let inside = |t: f64| runs.iter().any(|&run| covers(curve, run, t, tol));
    let hits = hits
        .into_iter()
        .filter(|hit| !inside(hit.curve_parameter))
        .collect();
    let overlaps = runs
        .iter()
        .map(|&curve_range| CurveSurfaceOverlap { curve_range })
        .collect();
    let Some(reason) = reason else {
        return (hits, overlaps, Completeness::Sampled);
    };
    let reason = reason_beside_overlaps(
        reason,
        regions.iter().map(|region| region.curve_range),
        &runs,
        curve,
        tol,
    );
    let mut regions = regions;
    for &run in &runs {
        let points = run_points(curve, run);
        let feet: Vec<(f64, f64)> = points
            .iter()
            .map(|&p| {
                let foot = surface.project_point(p, tol);
                (foot.u, foot.v)
            })
            .collect();
        let (min_corner, max_corner) = corners(&points);
        regions.push(CurveSurfaceRegion {
            curve_range: run,
            u_range: span(feet.iter().map(|f| f.0)),
            v_range: span(feet.iter().map(|f| f.1)),
            min_corner,
            max_corner,
        });
    }
    let regions = merged(regions);
    (hits, overlaps, Completeness::Incomplete { reason, regions })
}

/// Joins the hits and regions of a numeric curve-curve search into the
/// runs along which the first curve lies on the second (see the module
/// documentation). A run crossing the second curve's seam is one overlap
/// on each side of it. A run along which the second curve's parameter does
/// not move one way is left as it was found. A result without an
/// incomplete region has no run and comes back as it is.
pub(crate) fn curve_curve_overlaps<A, B>(
    first: &A,
    second: &B,
    hits: Vec<CurveCurveHit>,
    completeness: Completeness<CurveCurveRegion>,
    tol: Tolerance,
) -> (
    Vec<CurveCurveHit>,
    Vec<CurveCurveOverlap>,
    Completeness<CurveCurveRegion>,
)
where
    A: ParametricCurve,
    B: ParametricCurve,
{
    let Completeness::Incomplete { reason, regions } = completeness else {
        return (hits, Vec::new(), completeness);
    };
    let mut follower = Follower {
        first,
        second,
        first_turn: curve_turn(first, tol),
        second_turn: curve_turn(second, tol),
        known: hits
            .iter()
            .map(|hit| (hit.first_parameter, hit.second_parameter))
            .collect(),
        tol,
    };
    for region in &regions {
        let t = region.first_range.0;
        let (low, high) = region.second_range;
        let candidates = [low, 0.5 * (low + high), high];
        if let Some(s) = candidates
            .into_iter()
            .filter_map(|s| follower.newton(t, s))
            .min_by(|x, y| x.1.total_cmp(&y.1))
            .filter(|foot| foot.1 <= tol.confusion)
            .map(|foot| foot.0)
        {
            follower.known.push((t, s));
        }
    }
    let mut hits = hits;
    if reason == IncompleteReason::BudgetExhausted {
        let extra = follower.span_contacts(&hits);
        if !extra.is_empty() {
            hits.extend(extra);
            hits = distinct_contacts(first, second, hits, tol);
        }
    }
    let ends = follower.second_ends();
    follower.known.extend(&ends);
    let anchors = hits
        .iter()
        .map(|hit| hit.first_parameter)
        .chain(ends.iter().map(|end| end.0))
        .map(|t| (t, t))
        .chain(regions.iter().map(|region| region.first_range))
        .collect();
    let runs = lying_runs(
        anchors,
        first.bounds(),
        &mut |t, spacing| follower.lies(t, spacing),
        &across_the_model(first, tol),
    );
    let mut overlaps = Vec::new();
    let mut contact_runs = Vec::new();
    for run in runs {
        if !longer_than_confusion(first, run, tol) {
            continue;
        }
        if settled(run, tol, |t| follower.distance(t)) {
            overlaps.extend(follower.overlaps(run));
        } else if reason == IncompleteReason::Unseparated {
            contact_runs.push(run);
        }
    }
    let contacts: Vec<((f64, f64), CurveCurveHit)> = contact_runs
        .into_iter()
        .filter_map(|run| follower.contact(run).map(|hit| (run, hit)))
        .collect();
    if overlaps.is_empty() && contacts.is_empty() {
        return (hits, overlaps, Completeness::Incomplete { reason, regions });
    }
    let inside = |t: f64| {
        overlaps
            .iter()
            .any(|overlap| covers(first, overlap.first_range, t, tol))
            || contacts.iter().any(|&(run, _)| covers(first, run, t, tol))
    };
    let mut hits: Vec<CurveCurveHit> = hits
        .into_iter()
        .filter(|hit| !inside(hit.first_parameter))
        .collect();
    hits.extend(contacts.iter().map(|&(_, hit)| hit));
    // Two contacts on either side of one tangency are one contact.
    let hits = distinct_contacts(first, second, hits, tol);
    let accounted_by_contact = |region: &CurveCurveRegion| {
        contacts
            .iter()
            .any(|&(run, _)| meet(region.first_range, run))
    };
    let mut regions: Vec<CurveCurveRegion> = regions
        .into_iter()
        .filter(|region| !accounted_by_contact(region))
        .collect();
    let overlap_ranges: Vec<(f64, f64)> =
        overlaps.iter().map(|overlap| overlap.first_range).collect();
    let reason = reason_beside_overlaps(
        reason,
        regions.iter().map(|region| region.first_range),
        &overlap_ranges,
        first,
        tol,
    );
    for overlap in &overlaps {
        let (min_corner, max_corner) = corners(&run_points(first, overlap.first_range));
        regions.push(CurveCurveRegion {
            first_range: overlap.first_range,
            second_range: overlap.second_range,
            min_corner,
            max_corner,
        });
    }
    let regions = merged(regions);
    let completeness = if regions.is_empty() {
        Completeness::Complete
    } else {
        Completeness::Incomplete { reason, regions }
    };
    (hits, overlaps, completeness)
}

/// Follows points of the first curve onto the second: the second curve's
/// parameter nearest each, by Newton iteration from the known pair of
/// parameters closest along the first curve.
struct Follower<'a, A, B> {
    first: &'a A,
    second: &'a B,
    /// The domains of the curves, each read as one turn where its ends
    /// meet.
    first_turn: ParameterDomain,
    second_turn: ParameterDomain,
    /// Pairs of parameters `(t, s)` where the curves meet.
    known: Vec<(f64, f64)>,
    tol: Tolerance,
}

impl<A: ParametricCurve, B: ParametricCurve> Follower<'_, A, B> {
    /// The second curve's parameter of the foot of the first curve's point
    /// at `t`, with its distance, by Newton iteration from `s`; `None`
    /// where the iteration breaks down.
    fn newton(&self, t: f64, s: f64) -> Option<(f64, f64)> {
        let p = self.first.point_at(t);
        let (low, high) = self.second.bounds();
        let periodic = self.second.period().is_some();
        let mut s = s;
        for _ in 0..FOOT_ITERATIONS {
            let (q, d1, d2) = self.second.second_derivatives(s);
            let offset = q - p;
            let slope = d1.dot(d1) + offset.dot(d2);
            if slope <= 0.0 || !slope.is_finite() {
                break;
            }
            let step = offset.dot(d1) / slope;
            let next = if periodic {
                s - step
            } else {
                (s - step).clamp(low, high)
            };
            let settled = (next - s).abs() <= self.tol.parametric;
            s = next;
            if settled {
                break;
            }
        }
        let distance = self.second.point_at(s).distance(p);
        distance.is_finite().then_some((s, distance))
    }

    /// The second curve's parameter of the foot of the first curve's point
    /// at `t`, with its distance, by Newton iteration from the known pair
    /// nearest along the first curve, across its seam where that is
    /// shorter, extrapolated to `t`. Where the second curve closes without a
    /// period, an iteration held at one end is run from the other too.
    fn nearest_foot(&self, t: f64) -> Option<(f64, f64)> {
        // Both parameters lie in the first curve's bounds, so the way round
        // its seam is one turn less: no division for each known pair.
        let turn = if self.first_turn.is_periodic() {
            self.first_turn.width()
        } else {
            f64::INFINITY
        };
        let (mut nearest, mut least) = (None, f64::INFINITY);
        for &pair in &self.known {
            let gap = (t - pair.0).abs();
            let gap = if gap > turn - gap { turn - gap } else { gap };
            if gap < least {
                (nearest, least) = (Some(pair), gap);
            }
        }
        let (near_t, near_s) = nearest?;
        let step = self.first_turn.step(near_t, t);
        let d_first = self.first.derivative(near_t, 1);
        let d_second = self.second.derivative(near_s, 1);
        let ratio = d_first.dot(d_second) / d_second.dot(d_second).max(f64::MIN_POSITIVE);
        let guess = near_s + step * ratio;
        if self.second.period().is_some() || !self.second_turn.is_periodic() {
            return self.newton(t, guess);
        }
        let foot = self.newton(t, self.second_turn.wrap(guess));
        let across = foot
            .and_then(|(s, _)| curve_domain(self.second).opposite_end(s))
            .and_then(|end| self.newton(t, end));
        foot.into_iter()
            .chain(across)
            .min_by(|x, y| x.1.total_cmp(&y.1))
    }

    /// The distance from the first curve's point at `t` to the second
    /// curve, near the known pairs.
    fn distance(&self, t: f64) -> Option<f64> {
        self.nearest_foot(t).map(|foot| foot.1)
    }

    /// The second curve's parameter of the first curve's point at `t`,
    /// if that point lies on the second curve.
    fn foot(&mut self, t: f64) -> Option<f64> {
        let (s, distance) = self.nearest_foot(t)?;
        (distance <= self.tol.confusion).then(|| {
            self.known.push((t, s));
            s
        })
    }

    /// The pairs of parameters where an end of the second curve lies on the
    /// first: an overlap can stop there, between two samples of the first
    /// curve.
    fn second_ends(&self) -> Vec<(f64, f64)> {
        let back = Follower {
            known: self.known.iter().map(|&(t, s)| (s, t)).collect(),
            ..self.swapped()
        };
        let first_domain = curve_domain(self.first);
        self.second_turn
            .finite_ends()
            .filter_map(|s| {
                let (t, distance) = back.nearest_foot(s)?;
                (distance <= self.tol.confusion).then(|| (first_domain.wrap_period(t), s))
            })
            .collect()
    }

    /// The second curve followed onto the first, from no known pair.
    fn swapped(&self) -> Follower<'_, B, A> {
        Follower {
            first: self.second,
            second: self.first,
            first_turn: self.second_turn,
            second_turn: self.first_turn,
            known: Vec::new(),
            tol: self.tol,
        }
    }

    /// Whether the first curve lies on the second at `t`: its point within
    /// confusion of the second curve, and its tangent along the second's
    /// to within confusion over `spacing` of parameter.
    fn lies(&mut self, t: f64, spacing: f64) -> bool {
        let Some(s) = self.foot(t) else {
            return false;
        };
        let d_first = self.first.derivative(t, 1);
        let d_second = self.second.derivative(s, 1);
        let across = d_first.cross(unit(d_second)).magnitude();
        across * spacing <= 2.0 * self.tol.confusion
    }

    /// A grid over the whole curve can miss a shallow crossing on a
    /// short knot span of a moved copy. Follow each span separately and
    /// refine local minima of the distance, including those at knots.
    /// These are additional witnesses only. They settle no region.
    fn span_contacts(&self, hits: &[CurveCurveHit]) -> Vec<CurveCurveHit> {
        let (Some(a), Some(b)) = (self.first.as_bspline(), self.second.as_bspline()) else {
            return Vec::new();
        };
        if a.degree() != b.degree()
            || a.knots().len() != b.knots().len()
            || a.is_periodic()
            || b.is_periodic()
        {
            return Vec::new();
        }
        let (low, high) = self.first.bounds();
        let mut probes = Vec::new();
        for knots in a.knots().windows(2) {
            let start = knots[0].max(low);
            let end = knots[1].min(high);
            if start < end {
                for i in 0..RUN_SAMPLES {
                    let t = start + (end - start) * (i as f64 / RUN_SAMPLES as f64);
                    probes.push((t, self.distance(t).unwrap_or(f64::INFINITY)));
                }
            }
        }
        probes.push((high, self.distance(high).unwrap_or(f64::INFINITY)));
        // A second minimum on one continuous stretch is the same
        // contact. Add a hit only across a sampled gap from known hits.
        let gaps: Vec<_> = probes
            .iter()
            .filter_map(|&(t, d)| (d > self.tol.confusion).then_some(t))
            .collect();
        let run = |t| gaps.partition_point(|&gap| gap < t);
        let mut represented = vec![false; gaps.len() + 1];
        for hit in hits {
            represented[run(hit.first_parameter)] = true;
        }
        let mut result = Vec::new();
        for (i, &(_, distance)) in probes.iter().enumerate() {
            let left = probes[i.saturating_sub(1)];
            let right = probes[(i + 1).min(probes.len() - 1)];
            if distance <= left.1
                && distance <= right.1
                && (distance < left.1 || distance < right.1)
                && let Some(hit) = self.contact((left.0, right.0))
                && !represented[run(hit.first_parameter)]
            {
                represented[run(hit.first_parameter)] = true;
                result.push(hit);
            }
        }
        result
    }

    /// The contact over a stretch `run` where the curves stay within
    /// confusion but do not overlap: one hit at the closest approach,
    /// where the curves are within confusion and the second curve's
    /// parameter of the foot. The multiplicity is 2 where the curves touch
    /// there (see [`grazing_multiplicity`]), else 1: a shallow crossing
    /// within the stretch keeps its hit as a crossing. `None` if the closest approach lies beyond
    /// confusion.
    fn contact(&self, (low, high): (f64, f64)) -> Option<CurveCurveHit> {
        let distance_at = |t: f64| self.distance(t).unwrap_or(f64::INFINITY);
        let samples: Vec<f64> = (0..=RUN_SAMPLES)
            .map(|k| low + (high - low) * k as f64 / RUN_SAMPLES as f64)
            .collect();
        let best = (0..=RUN_SAMPLES)
            .min_by(|&i, &j| distance_at(samples[i]).total_cmp(&distance_at(samples[j])))?;
        let (lo, hi) = (
            samples[best.saturating_sub(1)],
            samples[(best + 1).min(RUN_SAMPLES)],
        );
        let t = brent_minimum(distance_at, lo, hi, 4.0 * f64::EPSILON);
        let (s, distance) = self.nearest_foot(t)?;
        if distance > self.tol.confusion {
            return None;
        }
        Some(CurveCurveHit {
            first_parameter: t,
            point: self.first.point_at(t),
            second_parameter: curve_domain(self.second).wrap_period(s),
            multiplicity: grazing_multiplicity(self.first, t, self.second, s, self.tol),
        })
    }

    /// The overlaps over the first curve's `run`: the second curve's
    /// parameters followed along it, split where they cross its seam into
    /// one overlap per side (ADR 0012). None where they do not move one
    /// way.
    fn overlaps(&self, (low, high): (f64, f64)) -> Vec<CurveCurveOverlap> {
        if !(low.is_finite() && high.is_finite()) {
            // An unbounded overlap lies on an unbounded second curve: its
            // parameters follow the ends' only in the limit.
            return Vec::new();
        }
        // The caller found the curves within confusion over the run, up to
        // it at the ends: rounding must not refuse an end again.
        let samples: [f64; RUN_SAMPLES + 1] = std::array::from_fn(|k| {
            if k == RUN_SAMPLES {
                high
            } else {
                low + (high - low) * k as f64 / RUN_SAMPLES as f64
            }
        });
        let Some(mut feet) = samples
            .iter()
            .map(|&t| self.nearest_foot(t).map(|foot| foot.0))
            .collect::<Option<Vec<f64>>>()
        else {
            return Vec::new();
        };
        let period = self
            .second_turn
            .is_periodic()
            .then(|| self.second_turn.width());
        if let Some(period) = period {
            self.unwind(&samples, &mut feet, period);
        }
        let same_direction = feet[RUN_SAMPLES] > feet[0];
        let monotone = feet
            .windows(2)
            .all(|pair| (pair[1] > pair[0]) == same_direction && pair[1] != pair[0]);
        if !monotone {
            return Vec::new();
        }
        let Some(cuts) = self.seam_crossings(&samples, &feet, period) else {
            return Vec::new();
        };
        let (second_low, second_high) = self.second.bounds();
        cuts.windows(2)
            .map(|pair| {
                let ((start, start_foot), (end, end_foot)) = (pair[0], pair[1]);
                let shift = period.map_or(0.0, |period| {
                    period * whole_turns(0.5 * (start_foot + end_foot), second_low, period)
                });
                CurveCurveOverlap {
                    first_range: (start, end),
                    second_range: (
                        (start_foot.min(end_foot) - shift).max(second_low),
                        (start_foot.max(end_foot) - shift).min(second_high),
                    ),
                    same_direction,
                }
            })
            .collect()
    }

    /// Moves the `feet` of the points at `samples` of the first curve by
    /// whole periods so that they run on from the first of them, the way
    /// the two curves' tangents say: each within a period after the one
    /// before it, or `tol.parametric` short of it.
    fn unwind(&self, samples: &[f64], feet: &mut [f64], period: f64) {
        let middle = samples.len() / 2;
        let along = self
            .first
            .derivative(samples[middle], 1)
            .dot(self.second.derivative(feet[middle], 1));
        let way = along.signum();
        for k in 1..feet.len() {
            let least = way * feet[k - 1] - self.tol.parametric;
            feet[k] = way * shifted_from_start(way * feet[k], least, period);
        }
    }

    /// The ends of the run through `samples`, with the points between them
    /// where it crosses the second curve's seam, as pairs of the first
    /// curve's parameter and the second's, unwound as in `feet`. A crossing
    /// within confusion along the curve of the cut before it or of the
    /// run's end is that cut. `None` if a crossing is not found.
    fn seam_crossings(
        &self,
        samples: &[f64],
        feet: &[f64],
        period: Option<f64>,
    ) -> Option<Vec<(f64, f64)>> {
        let last = samples.len() - 1;
        let (start, end) = ((samples[0], feet[0]), (samples[last], feet[last]));
        let Some(period) = period else {
            return Some(vec![start, end]);
        };
        let seam = self.second.bounds().0;
        let back = self.swapped();
        let mut cuts = vec![start];
        for k in 0..last {
            let (from, to) = (feet[k], feet[k + 1]);
            let crossing = seam + period * whole_turns(from.max(to), seam, period);
            if crossing <= from.min(to) {
                continue;
            }
            let (before, after) = (samples[k], samples[k + 1]);
            let guess = before + (after - before) * ((crossing - from) / (to - from));
            let t = back.newton(seam, guess)?.0.clamp(before, after);
            let apart = self.first.point_at(t).distance(self.second.point_at(seam));
            if apart > self.tol.confusion {
                return None;
            }
            let from_cut = (cuts[cuts.len() - 1].0, t);
            if longer_than_confusion(self.first, from_cut, self.tol)
                && longer_than_confusion(self.first, (t, end.0), self.tol)
            {
                cuts.push((t, crossing));
            }
        }
        cuts.push(end);
        Some(cuts)
    }
}

/// The runs along which the curve lies on the other operand, by `on(t,
/// spacing)`, found from `anchors`: the curve parameters of the hits as
/// `(t, t)` and the curve ranges of the regions. Each region is probed
/// at `RUN_SAMPLES + 1` points, each hit at its own; two consecutive
/// probes on the other operand join when the curve lies on it at
/// `RUN_SAMPLES - 1` points between them. A chain of two probes or more is
/// extended at each end to where the curve leaves the other operand,
/// found between the chain's end and the next probe (or the curve's
/// `bounds`); toward an unbounded end, a run still on the other operand
/// `far(end, t)` from its end runs to that end (see [`run_end`]).
fn lying_runs(
    anchors: Vec<(f64, f64)>,
    bounds: (f64, f64),
    on: &mut impl FnMut(f64, f64) -> bool,
    far: &impl Fn(f64, f64) -> bool,
) -> Vec<(f64, f64)> {
    let mut probes: Vec<f64> = anchors
        .into_iter()
        .flat_map(|(low, high)| {
            let count = if high > low { RUN_SAMPLES + 1 } else { 1 };
            (0..count).map(move |k| low + (high - low) * k as f64 / RUN_SAMPLES as f64)
        })
        .filter(|t| t.is_finite())
        .collect();
    probes.sort_by(f64::total_cmp);
    probes.dedup();
    let count = probes.len();
    let gap = |i: usize, j: usize| (probes[j] - probes[i]).abs();
    let lying: Vec<bool> = (0..count)
        .map(|i| {
            let before = if i > 0 { gap(i - 1, i) } else { f64::INFINITY };
            let after = if i + 1 < count {
                gap(i, i + 1)
            } else {
                f64::INFINITY
            };
            let spacing = before.min(after) / RUN_SAMPLES as f64;
            on(probes[i], if spacing.is_finite() { spacing } else { 0.0 })
        })
        .collect();
    let mut joins = |i: usize| {
        let (low, high) = (probes[i], probes[i + 1]);
        let spacing = (high - low) / RUN_SAMPLES as f64;
        (1..RUN_SAMPLES).all(|k| on(low + spacing * k as f64, spacing))
    };
    let mut chains = Vec::new();
    let mut i = 0;
    while i < count {
        let mut j = i;
        while lying[i] && j + 1 < count && lying[j + 1] && joins(j) {
            j += 1;
        }
        if j > i {
            chains.push((i, j));
        }
        i = j + 1;
    }
    chains
        .into_iter()
        .map(|(i, j)| {
            let (low, high) = (probes[i], probes[j]);
            let below = if i > 0 { probes[i - 1] } else { bounds.0 };
            let above = if j + 1 < count {
                probes[j + 1]
            } else {
                bounds.1
            };
            let length = high - low;
            (
                run_end(low, below, length, on, far),
                run_end(high, above, length, on, far),
            )
        })
        .collect()
}

/// Where the run ending at `end` (on the other operand) stops, moving
/// toward `limit`: the last point on the other operand, found by halving
/// between the last sample on it and the first off it. Toward an
/// infinite limit the step starts at the run's `length` and doubles, and
/// a run still on the other operand `far(end, t)` from `end` reaches the
/// limit: beyond the model, the rounding of far coordinates, not the
/// geometry, would end it.
fn run_end(
    end: f64,
    limit: f64,
    length: f64,
    on: &mut impl FnMut(f64, f64) -> bool,
    far: &impl Fn(f64, f64) -> bool,
) -> f64 {
    if limit == end {
        return end;
    }
    let mut last_on = end;
    let mut first_off = None;
    if limit.is_finite() {
        let spacing = (limit - end) / RUN_SAMPLES as f64;
        for k in 1..=RUN_SAMPLES {
            let t = if k == RUN_SAMPLES {
                limit
            } else {
                end + spacing * k as f64
            };
            if !on(t, spacing.abs()) {
                first_off = Some(t);
                break;
            }
            last_on = t;
        }
    } else {
        let direction = limit.signum();
        let mut step = length;
        for _ in 0..UNBOUNDED_DOUBLINGS {
            let t = last_on + direction * step;
            if !on(t, step) {
                first_off = Some(t);
                break;
            }
            if far(end, t) {
                return limit;
            }
            last_on = t;
            step *= 2.0;
        }
    }
    let Some(mut off) = first_off else {
        return limit;
    };
    for _ in 0..END_HALVINGS {
        let middle = 0.5 * (last_on + off);
        if middle == last_on || middle == off {
            break;
        }
        if on(middle, (off - last_on).abs()) {
            last_on = middle;
        } else {
            off = middle;
        }
    }
    last_on
}

/// Whether the curve stays well within confusion of the other operand
/// inside `run`, by `distance(t)`: within a quarter of `tol.confusion` at
/// the `RUN_SAMPLES - 1` points between its ends.
///
/// This tells an overlap from a tangent contact. Two curves (or a curve
/// and a surface) touching with curvatures differing by `k` part by `k
/// h^2 / 2` at `h` from the contact, so they stay within confusion over a
/// short run, whose ends are where they part by confusion. Three eighths
/// of the run from its middle, they part by `(3/4)^2 = 0.56` of
/// confusion, more than a quarter. Along an overlap, they do not part.
fn settled(run: (f64, f64), tol: Tolerance, mut distance: impl FnMut(f64) -> Option<f64>) -> bool {
    let (low, high) = run;
    if !(low.is_finite() && high.is_finite()) {
        return true;
    }
    (1..RUN_SAMPLES).all(|k| {
        let t = low + (high - low) * k as f64 / RUN_SAMPLES as f64;
        distance(t).is_some_and(|d| d <= 0.25 * tol.confusion)
    })
}

/// The reason of a result whose search left `regions` (ranges of the
/// curve) and whose curve lies on the other operand over `runs`: a budget
/// run out only inside the runs is no reason, since the pieces of an
/// overlap never separate however small they are halved, so the reason is
/// then [`Unseparated`](IncompleteReason::Unseparated) (#330). Any other
/// reason, or a region outside the runs, keeps it.
fn reason_beside_overlaps<C: ParametricCurve>(
    reason: IncompleteReason,
    mut regions: impl Iterator<Item = (f64, f64)>,
    runs: &[(f64, f64)],
    curve: &C,
    tol: Tolerance,
) -> IncompleteReason {
    let inside_a_run = |(low, high): (f64, f64)| {
        runs.iter()
            .any(|&run| covers(curve, run, low, tol) && covers(curve, run, high, tol))
    };
    if reason == IncompleteReason::BudgetExhausted && regions.all(inside_a_run) {
        IncompleteReason::Unseparated
    } else {
        reason
    }
}

/// Whether the curve's point at the second parameter lies a model size
/// (`tol.confusion / tol.angular`, ADR 0006) or more from its point at the
/// first: a run on the other operand that far along is across the model.
fn across_the_model<C: ParametricCurve>(curve: &C, tol: Tolerance) -> impl Fn(f64, f64) -> bool {
    let size = tol.confusion / tol.angular;
    move |from, to| curve.point_at(from).distance(curve.point_at(to)) >= size
}

/// Whether the curve over `run` is longer in space than `tol.confusion`
/// (summed over `RUN_SAMPLES` chords; an unbounded run is).
fn longer_than_confusion<C: ParametricCurve>(curve: &C, run: (f64, f64), tol: Tolerance) -> bool {
    if !(run.0.is_finite() && run.1.is_finite()) {
        return true;
    }
    let points = run_points(curve, run);
    let length: f64 = points
        .windows(2)
        .map(|pair| pair[0].distance(pair[1]))
        .sum();
    length > tol.confusion
}

/// Whether the curve parameter `t` lies within `run`, or within
/// `tol.confusion` in space of its ends, across the seam of a closed curve
/// too.
fn covers<C: ParametricCurve>(curve: &C, (low, high): (f64, f64), t: f64, tol: Tolerance) -> bool {
    let near = |end: f64| {
        let speed = if end.is_finite() {
            curve.derivative(end, 1).magnitude()
        } else {
            0.0
        };
        curve_turn(curve, tol).step(t, end).abs() * speed <= tol.confusion
    };
    (low..=high).contains(&t) || near(low) || near(high)
}

/// `RUN_SAMPLES + 1` points of the curve over a finite `run`; over an
/// unbounded one, the points at its finite ends.
fn run_points<C: ParametricCurve>(curve: &C, (low, high): (f64, f64)) -> Vec<Point> {
    if !(low.is_finite() && high.is_finite()) {
        return [low, high]
            .into_iter()
            .filter(|t| t.is_finite())
            .map(|t| curve.point_at(t))
            .collect();
    }
    (0..=RUN_SAMPLES)
        .map(|k| curve.point_at(low + (high - low) * k as f64 / RUN_SAMPLES as f64))
        .collect()
}

/// The corners of the box around `points`, or of an unbounded box when
/// there are none (an overlap unbounded at both ends).
fn corners(points: &[Point]) -> (Point, Point) {
    match BoundingBox::from_points(points.iter().copied()) {
        Some(bounds) => (bounds.min_corner(), bounds.max_corner()),
        None => (
            Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
            Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        ),
    }
}

/// The least and greatest of `values`.
fn span(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), x| {
        (low.min(x), high.max(x))
    })
}

/// `v` scaled to unit length, or `v` itself when it vanishes.
fn unit(v: Vector) -> Vector {
    let length = v.magnitude();
    if length > 0.0 { v * (1.0 / length) } else { v }
}

#[cfg(test)]
mod tests;
