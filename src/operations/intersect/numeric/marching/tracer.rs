//! The step loop of marching: from a seed on both surfaces, the
//! intersection traced both ways, each step predicted along the
//! intersection, corrected onto both surfaces, and halved until it keeps
//! to the curve (see [`Tracer::trace`]).

use super::pair::{ParameterShifts, SurfacePair, TraceBox, moved};
use crate::Direction;
use crate::geometry::curves::fitting::segment_length;
use crate::geometry::surfaces::{BSplineSurface, ParametricSurface};
use crate::math::parameter_range::whole_turns;
use crate::{Point, Tolerance, Vector};

/// Where a trace left the trace box: the last point inside it, and the
/// point where the trace leaves it, each with its parameters on both
/// surfaces. The branch continues beyond the exit.
#[derive(Clone, Copy, Debug)]
pub(super) struct Cut {
    pub(super) inside: ([f64; 4], Point),
    pub(super) exit: ([f64; 4], Point),
}

/// Chord deviation allowed per traced step, in multiples of
/// `tol.confusion`.
pub(super) const CHORD_DEVIATION: f64 = 1000.0;

/// Largest chord deviation allowed per traced step, as a share of the
/// size of the smaller surface (see [`SurfacePair::smaller_size`]).
const LARGEST_CHORD_SHARE: f64 = 1e-3;

/// The chord deviation allowed per traced step on `pair`:
/// [`CHORD_DEVIATION`] times confusion, but no more than
/// [`LARGEST_CHORD_SHARE`] of the smaller surface's size. At the default
/// tolerance the share binds only on surfaces smaller than a tenth of a
/// unit. At a loose tolerance, or on a model as small against its
/// tolerance, it keeps the steps, the closing of loops and the matching
/// of seeds to traced curves at the scale of the geometry: a thousand
/// times a confusion of `1e-3` is a whole unit, and seeds that far from
/// a traced curve were taken as lying on it, so a second curve a few
/// units away was never traced (#311).
pub(super) fn chord_deviation<A, B>(pair: SurfacePair<A, B>, tol: Tolerance) -> f64
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    (CHORD_DEVIATION * tol.confusion).min(LARGEST_CHORD_SHARE * pair.smaller_size())
}

/// How the surfaces meet where a step is taken.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Contact {
    /// They cross: the intersection runs along `N1 x N2`, and a step is
    /// corrected by Newton's method ([`SurfacePair::meet`]).
    Crossing,
    /// They touch (see [`SurfacePair::grazes`]): the intersection runs
    /// along the direction in which they keep touching
    /// ([`SurfacePair::contact_direction`]), and a step is corrected by
    /// damped least squares ([`SurfacePair::meet_touching`]).
    Touching,
}

/// What a trace from a seed finds.
#[derive(Debug)]
pub(super) enum Trace {
    /// A curve: its points in order (a closed loop ends on its first
    /// point), the unit tangent at each along that order, the parameters
    /// of each on both surfaces (continuous along the curve, so a loop
    /// around a periodic direction ends a period away from where it
    /// started), the parameters where it stalled, finding no acceptable step even shorter than
    /// confusion (next to a point where the surfaces touch, as where
    /// branches cross), whether the surfaces touch along it, and where it
    /// left the trace box (see [`Cut`]).
    Curve {
        points: Vec<Point>,
        tangents: Vec<Vector>,
        parameters: Vec<[f64; 4]>,
        stalls: Vec<[f64; 4]>,
        touching: bool,
        cuts: Vec<Cut>,
    },
    /// The surfaces touch at the seed and no curve runs from it: the
    /// trace stays within a first step of it.
    Touch,
    /// No curve traced, the surfaces crossing at the seed (see
    /// [`Tracer::points_through`]).
    Lost,
}

/// The points traced through a seed, the unit tangent and the parameters
/// at each, the parameters where the trace stalled and where it left the
/// trace box (see [`Trace::Curve`]).
struct Polyline {
    points: Vec<Point>,
    tangents: Vec<Vector>,
    parameters: Vec<[f64; 4]>,
    stalls: Vec<[f64; 4]>,
    cuts: Vec<Cut>,
}

/// Traces the intersection of a pair of surfaces from seeds on both.
pub(super) struct Tracer<'s, A, B> {
    pair: SurfacePair<'s, A, B>,
    tol: Tolerance,
    /// The box where traces end (see [`SurfacePair::trace_box`]).
    limit: TraceBox,
}

impl<'s, A, B> Tracer<'s, A, B>
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    /// A tracer whose box is grown from `seeds` (see
    /// [`SurfacePair::trace_box`]).
    pub(super) fn new(pair: SurfacePair<'s, A, B>, tol: Tolerance, seeds: &[[f64; 4]]) -> Self {
        Tracer {
            pair,
            tol,
            limit: pair.trace_box(seeds, tol),
        }
    }

    pub(super) fn pair(&self) -> SurfacePair<'s, A, B> {
        self.pair
    }

    /// Whether `p` lies in the box where traces end.
    pub(super) fn encloses(&self, p: Point) -> bool {
        self.limit.bounds().encloses(p)
    }

    /// Whether a trace leaving the box cuts a branch (see [`Cut`]): the
    /// box is grown from the seeds, the surfaces being unbounded.
    pub(super) fn reports_cuts(&self) -> bool {
        self.limit.cuts_branches()
    }

    /// The intersection through `seed`, traced both ways.
    ///
    /// A seed where the surfaces touch (see [`SurfacePair::grazes`]) is
    /// traced in the touching mode of [`Contact`]; a touching trace no
    /// longer than a first step is a [`Trace::Touch`]: where the surfaces
    /// touch at a point, it runs only across the patch around it where
    /// they lie within confusion of each other. A short one is a curve
    /// where both its ends are the surfaces' own and they keep touching
    /// along it (see [`SurfacePair::keep_touching`]), as on a narrow strip
    /// of a cylinder touched along its rulings.
    pub(super) fn trace(&self, seed: [f64; 4]) -> Trace {
        let forms = self.pair.second_forms(seed, self.tol);
        let first_step = self.pair.first_step(forms.as_ref(), self.tol);
        let contact = if self.pair.grazes_by(seed, forms.as_ref(), self.tol) {
            Contact::Touching
        } else {
            Contact::Crossing
        };
        let touching = contact == Contact::Touching;
        let length = |points: &[Point]| points.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>();
        let touch_along = |points: &[Point], stalls: &[[f64; 4]]| {
            length(points) >= first_step
                || (stalls.is_empty()
                    && forms
                        .as_ref()
                        .is_some_and(|forms| self.pair.keep_touching(forms, self.tol)))
        };
        match self.points_through(seed, contact, first_step) {
            Some(Polyline {
                points,
                tangents,
                parameters,
                stalls,
                cuts,
            }) if !touching || touch_along(&points, &stalls) => Trace::Curve {
                points,
                tangents,
                parameters,
                stalls,
                touching,
                cuts,
            },
            _ if touching => Trace::Touch,
            _ => Trace::Lost,
        }
    }

    /// The points of the intersection through `seed`, traced both ways
    /// from it, the steps taken in `contact` mode, starting at
    /// `first_step`. Returns them in order (a closed loop ends on its first
    /// point) with the unit tangent at each along that order and the
    /// parameters where the trace stalled, or `None` when no curve was
    /// traced: fewer than four points next to a stall, where the steps say
    /// nothing sure of the curve, or the seed alone. A curve as short that
    /// ends on the surfaces' bounds both ways is whole. Where the surfaces touch,
    /// the direction at each point is the one along which they keep
    /// touching, turned to go on the way the trace goes.
    ///
    /// The mode is held per step: the loop reads it at every step, so a
    /// step may change it without the pair or the caller knowing.
    fn points_through(
        &self,
        seed: [f64; 4],
        contact: Contact,
        first_step: f64,
    ) -> Option<Polyline> {
        let tol = self.tol;
        // Chord deviation allowed per step. The step follows the curvature
        // of the last one (a chord deviation of `chord_deviation`), and a
        // step whose corrected midpoint strays farther from its chord is
        // halved, so a feature as wide as the step is not crossed. On a
        // B-spline side a step crosses at most one knot (see
        // `crosses_one_knot_at_most`), so it never steps over a whole knot
        // span: within a span its control points bound the features.
        let chord_deviation = chord_deviation(self.pair, tol);
        // A trace ends on closing its loop, on a parameter bound, or on the
        // trace box; this count only guards against a runaway trace
        // (a loop whose closure is missed). A curve of length `L` and
        // curvature `k` takes about `L * sqrt(k / (8 * chord_deviation))`
        // steps: a loop of radius 50 about 16 per unit of length.
        const SAFETY_STEP_LIMIT: usize = 100_000;
        // Turn always allowed in one step. Beyond it, a step may turn by at
        // most `CURVATURE_GROWTH` times the previous step's curvature times
        // its chord: on a smooth curve turn/chord tends to the curvature as
        // the step is halved, so the step is eventually accepted, while at
        // a crossing of two branches (where the surfaces touch) the turn
        // onto the other branch stays finite, and the trace ends there.
        const FREE_TURN: f64 = 0.05;
        const CURVATURE_GROWTH: f64 = 4.0;
        let pair = &self.pair;
        let start = pair.point(seed);
        let t0 = self.direction(seed, contact)?;
        // Each traced point with the unit tangent along the way it was
        // traced and its parameters.
        let mut halves: [Vec<(Point, Vector, [f64; 4])>; 2] = [Vec::new(), Vec::new()];
        let mut stalls = Vec::new();
        let mut cuts = Vec::new();
        let mut closed = false;
        for (half, dir) in halves.iter_mut().zip([1.0, -1.0]) {
            if closed {
                break;
            }
            let (mut x, mut p, mut t) = (seed, start, t0 * dir);
            let mut h = first_step;
            // The tangent at `y` oriented along `t`, or `t` itself where the
            // tangent does not exist.
            let oriented = |y: [f64; 4], t: Vector| {
                self.direction(y, contact)
                    .map_or(t, |ty| if ty.dot(t) < 0.0 { -ty } else { ty })
            };
            // Curvature of the last accepted step (none before the first).
            let mut last_curvature = 0.0;
            // The parameters' derivatives along the tangent at the last
            // accepted point, when its step's error measured them.
            let mut shifts_found = None;
            for _ in 0..SAFETY_STEP_LIMIT {
                // The parameters' derivatives along the tangent at `x`,
                // which predict every try of the step and start its
                // segments in parameters (see `step_error`).
                let shifts = shifts_found
                    .take()
                    .unwrap_or_else(|| pair.parameter_shifts(x, t, tol));
                // Predict along the tangent, correct onto both surfaces in
                // the plane normal to it; halve the step until the result
                // stays on this branch with a small chord deviation.
                let mut step = None;
                let mut boundary_point = None;
                while h >= tol.confusion {
                    let target = p + t * h;
                    let guess = moved(x, &shifts, h);
                    if let Some((pin, bound)) = pair.leaving(x, guess) {
                        // The step leaves a parameter domain: end on its
                        // boundary.
                        if let Some(y) = pair.land(guess, pin, bound, tol) {
                            let q = pair.point(y);
                            let tq = oriented(y, t);
                            if (q - p).dot(t) >= 0.0
                                && q.distance(p) <= 2.0 * h
                                && self.crosses_one_knot_at_most(x, y)
                                && self
                                    .step_error((x, p, t, &shifts), (y, q, tq), contact)
                                    .is_some()
                            {
                                boundary_point = Some((q, tq, y));
                                break;
                            }
                        }
                    } else if let Some(y) = self.correct(guess, (target, t), contact)
                        && let Some((ty, sine)) = self.direction_and_sine(y, contact)
                        && let ty = match contact {
                            Contact::Touching if ty.dot(t) < 0.0 => -ty,
                            Contact::Touching => ty,
                            Contact::Crossing => ty * dir,
                        }
                    {
                        let q = pair.point(y);
                        let chord = q.distance(p);
                        let turn = t.cross(ty).magnitude().atan2(t.dot(ty));
                        let smooth =
                            turn <= FREE_TURN.max(CURVATURE_GROWTH * last_curvature * chord);
                        // Where the surfaces already touch within
                        // confusion, the tangent is noise and the
                        // curvature measured from it compounds step after
                        // step: a turn there is onto another branch, and
                        // the trace ends at the crossing to seed its
                        // branches. Even turns below the free one: far from
                        // the origin, rounding opens a crossing into a bend
                        // a few millionths wide, through which small turns
                        // led from one branch onto the other. There the
                        // tangent swings by the change of the normals over
                        // the sine of the angle between the surfaces, so
                        // only a turn larger than that sine is checked,
                        // last, on a step otherwise taken: the check needs
                        // second derivatives.
                        let onto_another_branch =
                            || sine.is_some_and(|sine| sine < turn) && pair.grazes(y, tol);
                        if ty.dot(t) > 0.0
                            && chord <= 2.0 * h
                            && chord * turn <= 32.0 * chord_deviation
                            && smooth
                            && self.crosses_one_knot_at_most(x, y)
                            && let Some((error, end_shifts)) =
                                self.step_error((x, p, t, &shifts), (y, q, ty), contact)
                            && !onto_another_branch()
                        {
                            let curvature = turn / chord.max(f64::MIN_POSITIVE);
                            step = Some((y, q, ty, curvature, error, end_shifts));
                            break;
                        }
                    }
                    h *= 0.5;
                }
                if let Some((q, tq, y)) = boundary_point {
                    if q.distance(p) > tol.confusion {
                        // A last step much shorter than the one before makes
                        // the fitted curve overshoot the boundary: the
                        // boundary point then replaces the last point.
                        let before = half.len().checked_sub(2).map_or(start, |i| half[i].0);
                        if !half.is_empty() && q.distance(p) < 0.25 * p.distance(before) {
                            half.pop();
                        }
                        half.push((q, tq, y));
                    }
                    break;
                }
                let Some((y, q, ty, curvature, error, end_shifts)) = step else {
                    // Within confusion of the surfaces' bounds, the trace
                    // has reached its end.
                    if pair.leaving(x, moved(x, &shifts, tol.confusion)).is_none() {
                        stalls.push(x);
                    }
                    break;
                };
                // Back at the seed: close the loop on it.
                let along = (start - p).dot(q - p) / (q - p).dot(q - p).max(f64::MIN_POSITIVE);
                if half.len() >= 3
                    && (0.0..=1.0).contains(&along)
                    && (p + (q - p) * along).distance(start)
                        <= 4.0 * chord_deviation + 10.0 * tol.confusion
                {
                    if p.distance(start) < 0.1 * h {
                        half.pop();
                    }
                    half.push((start, t0 * dir, pair.nearest_turn(seed, x)));
                    closed = true;
                    break;
                }
                if !self.limit.bounds().encloses(q) {
                    let (exit, z) = self.box_exit((x, p), (y, q));
                    half.push((exit, oriented(z, ty), z));
                    cuts.push(Cut {
                        inside: (x, p),
                        exit: (z, exit),
                    });
                    break;
                }
                half.push((q, ty, y));
                (x, p, t) = (y, q, ty);
                last_curvature = curvature;
                shifts_found = end_shifts;
                // The Hermite error grows as the fourth power of the step:
                // the next step aims at nine tenths of the allowance.
                let hermite_step = 0.9 * h / error.max(f64::MIN_POSITIVE).powf(0.25);
                h = (2.0 * h)
                    .min((8.0 * chord_deviation / curvature.max(f64::MIN_POSITIVE)).sqrt())
                    .min(hermite_step);
            }
        }
        let [forward, backward] = halves;
        let count = forward.len() + backward.len() + 1;
        let (mut points, mut tangents, mut parameters) = (
            Vec::with_capacity(count),
            Vec::with_capacity(count),
            Vec::with_capacity(count),
        );
        let ordered = backward
            .into_iter()
            .rev()
            .map(|(p, t, y)| (p, -t, y))
            .chain([(start, t0, seed)])
            .chain(forward);
        for (p, t, y) in ordered {
            points.push(p);
            tangents.push(t);
            parameters.push(y);
        }
        let fewest = if stalls.is_empty() { 2 } else { 4 };
        (points.len() >= fewest).then_some(Polyline {
            points,
            tangents,
            parameters,
            stalls,
            cuts,
        })
    }

    /// The direction of the intersection at parameters `x`: the unit `N1 x
    /// N2` where the surfaces cross, or where they touch, the direction
    /// along which they keep touching: there the normals are parallel, or
    /// so nearly that their cross product points anywhere in the tangent
    /// plane. `None` where it does not exist.
    fn direction(&self, x: [f64; 4], contact: Contact) -> Option<Vector> {
        self.direction_and_sine(x, contact)
            .map(|(direction, _)| direction)
    }

    /// [`direction`](Self::direction) at `x`, with the sine of the angle
    /// between the surfaces where they cross.
    fn direction_and_sine(&self, x: [f64; 4], contact: Contact) -> Option<(Vector, Option<f64>)> {
        match contact {
            Contact::Crossing => self
                .pair
                .tangent_and_sine(x, self.tol)
                .map(|(tangent, sine)| (tangent, Some(sine))),
            Contact::Touching => self
                .pair
                .contact_direction(x, self.tol)
                .map(|direction| (direction, None)),
        }
    }

    /// A point on both surfaces in the plane through `origin` normal to
    /// `normal`, from parameters `x`.
    fn correct(&self, x: [f64; 4], plane: (Point, Vector), contact: Contact) -> Option<[f64; 4]> {
        match contact {
            Contact::Crossing => self.pair.meet(x, Some(plane), self.tol),
            Contact::Touching => self.pair.meet_touching(x, plane, self.tol),
        }
    }

    /// The error of the step between the traced points `p` (parameters
    /// `x`, unit tangent `tp`, along which the parameters shift by
    /// `start_shifts`, see [`SurfacePair::parameter_shifts`]) and `q`
    /// (parameters `y`, unit tangent `tq`) as a share of its allowance,
    /// with the parameters' shifts along `tq` at `y` when it measured them
    /// (the next step starts with them), or `None` when it is too large.
    /// The step is too large when the intersection cannot be found at its
    /// midpoint, or strays there from the chord by more than
    /// [`MIDPOINT_SLACK`] chord deviations. Where the surfaces cross, the
    /// error is that of the cubic Hermite segments the fit passes between
    /// the points (see
    /// [`hermite_spline`](crate::geometry::curves::fitting::hermite_spline)),
    /// at their middle: the distance of the segment in space to either
    /// surface, along its normal, across [`HERMITE_SLACK`] times
    /// confusion, or, on a step longer than [`PARAMETER_SEGMENTS_FLOOR`]
    /// times confusion, the error of the segments in the parameters of
    /// each surface (see
    /// [`parameter_segments_error`]) when
    /// larger. Where they touch, the points of contact are found only to
    /// within confusion, which the chord bound alone covers: the error is
    /// zero. The midpoint is the midpoint of the parameters corrected onto
    /// both surfaces in the plane through the chord's midpoint, normal to
    /// it.
    fn step_error(
        &self,
        (x, p, tp, start_shifts): ([f64; 4], Point, Vector, &ParameterShifts),
        (y, q, tq): ([f64; 4], Point, Vector),
        contact: Contact,
    ) -> Option<(f64, Option<ParameterShifts>)> {
        let tol = self.tol;
        let chord = q - p;
        let length = chord.magnitude();
        if length <= tol.confusion {
            return Some((0.0, None));
        }
        let along = Direction::from_unit_vector(chord * (1.0 / length));
        let middle = p + chord * 0.5;
        let guess = std::array::from_fn(|k| 0.5 * (x[k] + y[k]));
        let z = self.correct(guess, (middle, along.vector()), contact)?;
        let found = self.pair.point(z);
        let deviation = chord_deviation(self.pair, tol);
        if found.distance(middle) > MIDPOINT_SLACK * deviation {
            return None;
        }
        if contact == Contact::Touching {
            return Some((0.0, None));
        }
        let span = segment_length(p, q, tp, tq);
        let hermite = middle + (tp - tq) * (0.125 * span);
        // Along each normal only, the segment's distance to that surface to
        // first order: near a tangency the found midpoint is known only to
        // confusion over the angle between the surfaces across the curve,
        // which moves it along the surfaces, not off them.
        let off = found - hermite;
        let normals = (
            self.pair.first.normal(z[0], z[1], tol),
            self.pair.second.normal(z[2], z[3], tol),
        );
        let distance = match normals {
            (Some(na), Some(nb)) => off.dot(na).abs().max(off.dot(nb).abs()),
            _ => off.component_perpendicular_to(along).magnitude(),
        };
        let error = distance / (HERMITE_SLACK * tol.confusion);
        if error > 1.0 || length <= PARAMETER_SEGMENTS_FLOOR * tol.confusion {
            return (error <= 1.0).then_some((error, None));
        }
        let end_shifts = self.pair.parameter_shifts(y, tq, tol);
        let in_parameters = parameter_segments_error(
            self.pair,
            (x, start_shifts),
            (y, &end_shifts),
            span,
            hermite,
            [Vector::ZERO; 2],
            tol,
        );
        let error = error.max(in_parameters);
        (error <= 1.0).then_some((error, Some(end_shifts)))
    }

    /// Whether the move from parameters `x` to parameters `y` crosses at
    /// most one knot in each parameter of a B-spline side (knots at either
    /// end count), so that it never both enters and leaves a knot span and
    /// steps over the span. Spans crossed whole that together are no
    /// longer than the confusion distance (see [`crossed_knots_fit`]) are
    /// let through: no step could land inside them.
    fn crosses_one_knot_at_most(&self, x: [f64; 4], y: [f64; 4]) -> bool {
        let on = |surface: Option<&BSplineSurface>, k: usize| {
            surface.is_none_or(|s| {
                let (from, to) = ([x[k], x[k + 1]], [y[k], y[k + 1]]);
                crossed_knots_fit(s, 0, from, to, self.tol)
                    && crossed_knots_fit(s, 1, from, to, self.tol)
            })
        };
        on(self.pair.first.as_bspline(), 0) && on(self.pair.second.as_bspline(), 2)
    }

    /// The point where the traced step from `p` (parameters `x`, inside
    /// the trace box) to `q` (parameters `y`, outside it) leaves the box,
    /// with its parameters: converged onto both surfaces and the first
    /// face the chord crosses, or `q` when that does not converge.
    fn box_exit(&self, (x, p): ([f64; 4], Point), (y, q): ([f64; 4], Point)) -> (Point, [f64; 4]) {
        let (from, to) = ([p.x, p.y, p.z], [q.x, q.y, q.z]);
        let limit = self.limit.bounds();
        let (low, high) = (limit.min_corner(), limit.max_corner());
        let (low, high) = ([low.x, low.y, low.z], [high.x, high.y, high.z]);
        let mut first: Option<(usize, f64, f64)> = None;
        for k in 0..3 {
            let face = if to[k] > high[k] {
                high[k]
            } else if to[k] < low[k] {
                low[k]
            } else {
                continue;
            };
            let fraction = (face - from[k]) / (to[k] - from[k]);
            if first.is_none_or(|(_, _, f)| fraction < f) {
                first = Some((k, face, fraction));
            }
        }
        let Some((axis, face, fraction)) = first else {
            return (q, y);
        };
        let guess = std::array::from_fn(|k| x[k] + (y[k] - x[k]) * fraction);
        let mut normal = [0.0; 3];
        normal[axis] = 1.0;
        let mut origin = [0.0; 3];
        origin[axis] = face;
        let plane = (
            Point::new(origin[0], origin[1], origin[2]),
            Vector::new(normal[0], normal[1], normal[2]),
        );
        self.pair
            .meet(guess, Some(plane), self.tol)
            .map_or((q, y), |z| (self.pair.point(z), z))
    }
}

/// The error of a step's Hermite segments in the parameters of each
/// surface of `pair`, as a share of its allowance: the distance between
/// `hermite`, the middle of the step's Hermite segment in space, and the
/// surface's point at the middle of the segment in its parameters, across
/// [`HERMITE_SLACK`] times confusion grown by [`PARAMETER_ROUNDING`] times
/// the coarser resolution of the two surfaces' parameters (see
/// [`SurfacePair::parameter_shifts`]): the curve in space runs through the
/// first surface's points, so a curve in the second's parameters keeps to
/// it no closer than the first's rounding either. `gaps` is how far each
/// surface stands from the curve all along the step, within confusion: a
/// shorter step does not close it, so it is no part of the error (#600).
/// The segment in
/// parameters runs through the parameters `x` and `y` of the step's ends,
/// with the parameters' derivatives there, `at_start` and `at_end`, over
/// a knot span of `span`, as the fit builds it (see `Fitted::new`).
/// Where the parameters turn fast along a curve straight in space, it
/// strays from the curve far more than the segment in space does (#393).
/// A surface whose tangent plane degenerates at either end is left out:
/// the fit takes its derivative there from the neighbouring points.
pub(super) fn parameter_segments_error<A, B>(
    pair: SurfacePair<A, B>,
    (x, at_start): ([f64; 4], &ParameterShifts),
    (y, at_end): ([f64; 4], &ParameterShifts),
    span: f64,
    hermite: Point,
    gaps: [Vector; 2],
    tol: Tolerance,
) -> f64
where
    A: ParametricSurface,
    B: ParametricSurface,
{
    let resolution = [at_start, at_end]
        .iter()
        .flat_map(|shifts| shifts.iter().map(|&(_, resolution)| resolution))
        .fold(0.0, f64::max);
    let allowance = HERMITE_SLACK * tol.confusion + PARAMETER_ROUNDING * resolution;
    let error_on = |surface: &dyn ParametricSurface, side: usize| {
        let (start, end) = (at_start[side].0?, at_end[side].0?);
        let [u, v]: [f64; 2] = std::array::from_fn(|k| {
            let index = 2 * side + k;
            0.5 * (x[index] + y[index]) + 0.125 * span * (start[k] - end[k])
        });
        Some(surface.point_at(u, v).distance(hermite + gaps[side]) / allowance)
    };
    error_on(pair.first, 0)
        .into_iter()
        .chain(error_on(pair.second, 1))
        .fold(0.0, f64::max)
}

/// Multiple of the chord deviation a step's midpoint may stray from its
/// chord (see [`Tracer::step_error`]).
const MIDPOINT_SLACK: f64 = 2.0;

/// Share of `tol.confusion` a step's midpoint may stray from the cubic
/// Hermite segment of the fitted curve (see [`Tracer::step_error`] and
/// [`hermite_spline`](crate::geometry::curves::fitting::hermite_spline)): the
/// segment's error peaks about its middle, so the curve keeps within
/// confusion of the intersection.
const HERMITE_SLACK: f64 = 0.25;

/// Multiple of the resolution of a surface's parameters (see
/// [`SurfacePair::parameter_shifts`]) by which the allowance of the
/// segments in its parameters grows (see
/// [`parameter_segments_error`]): the rounding of the parameters
/// at the segment's middle, and of the surface's point there.
const PARAMETER_ROUNDING: f64 = 4.0;

/// Multiple of `tol.confusion` a step must exceed for the Hermite segments
/// in parameters to be checked (see [`Tracer::step_error`]). Near a point
/// where a surface's parameters degenerate (a pole), the segment in
/// parameters of a curve passing it at a distance `d` strays by about
/// `step⁴ / d³`, which only steps shorter than confusion would keep within
/// it once `d` nears confusion: the trace would stall there. Shorter steps
/// keep their fit in parameters as it is, and its deviation reports it.
pub(super) const PARAMETER_SEGMENTS_FLOOR: f64 = 16.0;

/// Whether the move from parameters `from` to parameters `to` on `surface`
/// crosses at most one knot in its parameter `direction` (0 for u, 1 for
/// v), or only a run of knots whose spans are tiny in space: the surface
/// points over the crossed knots, along the move (the other parameter
/// interpolated), lie on a path no longer than the confusion distance.
/// Their size is measured in space, not from the move's average speed,
/// because that speed may jump at a knot where the surface is only
/// continuous, and a cluster narrow in parameter can be long in space.
fn crossed_knots_fit(
    surface: &BSplineSurface,
    direction: usize,
    from: [f64; 2],
    to: [f64; 2],
    tol: Tolerance,
) -> bool {
    let (knots, periodic) = if direction == 0 {
        (surface.u_knots(), surface.is_u_periodic())
    } else {
        (surface.v_knots(), surface.is_v_periodic())
    };
    let (start, end) = (from[direction], to[direction]);
    let (low, high) = (start.min(end), start.max(end));
    let first = knots_below(knots, periodic, low, false);
    let last = knots_below(knots, periodic, high, true) - 1;
    if last <= first {
        return true;
    }
    // More than one knot crossed (so `start != end`): rare, and the
    // evaluations stop as soon as the crossed spans are known to be long.
    let other = 1 - direction;
    let point_over_knot = |index: i64| {
        let crossed = knot(knots, periodic, index);
        let fraction = (crossed - start) / (end - start);
        let interpolated = from[other] + fraction * (to[other] - from[other]);
        let (u, v) = if direction == 0 {
            (crossed, interpolated)
        } else {
            (interpolated, crossed)
        };
        surface.point_at(u, v)
    };
    let mut length = 0.0;
    let mut previous = point_over_knot(first);
    for index in first + 1..=last {
        let point = point_over_knot(index);
        length += previous.distance(point);
        if length > tol.confusion {
            return false;
        }
        previous = point;
    }
    true
}

/// The number of knots below `at` (or at it when `inclusive`). A periodic
/// direction repeats its knots every period, its last knot being the next
/// period's first, so the count runs on past the range and below zero.
fn knots_below(knots: &[f64], periodic: bool, at: f64, inclusive: bool) -> i64 {
    let below = |knots: &[f64], at: f64| {
        let count = if inclusive {
            knots.partition_point(|&k| k <= at)
        } else {
            knots.partition_point(|&k| k < at)
        };
        count as i64
    };
    if !periodic {
        return below(knots, at);
    }
    let first = knots[0];
    let period = knots[knots.len() - 1] - first;
    let once = &knots[..knots.len() - 1];
    let turns = whole_turns(at, first, period);
    turns as i64 * once.len() as i64 + below(once, at - turns * period)
}

/// The knot of index `index` in the count of [`knots_below`]; minus or
/// plus infinity before or after a non-periodic range.
fn knot(knots: &[f64], periodic: bool, index: i64) -> f64 {
    if !periodic {
        return match usize::try_from(index) {
            Err(_) => f64::NEG_INFINITY,
            Ok(i) => knots.get(i).copied().unwrap_or(f64::INFINITY),
        };
    }
    let first = knots[0];
    let period = knots[knots.len() - 1] - first;
    let count = knots.len() as i64 - 1;
    knots[index.rem_euclid(count) as usize] + index.div_euclid(count) as f64 * period
}

#[cfg(test)]
mod tests;
