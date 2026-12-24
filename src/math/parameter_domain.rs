//! The parameter domain of a curve or of a surface direction: its bounds
//! or its period, with the wrapping, stepping and slack the numeric
//! searches share.

use crate::math::parameter_range::wrap_into_period;

/// Parameters within this fraction of a domain's width outside it (or
/// outside a subpiece pair) count as inside.
const SLACK: f64 = 1e-10;

/// The parameter domain of a curve or of a surface direction in a numeric
/// search: a full period or an interval. Two rules bring a parameter into
/// it, on purpose: `wrap` snaps at the minimiser's resolution, `admit`
/// accepts within the piece searches' slack.
#[derive(Debug, Clone, Copy)]
pub(crate) enum ParameterDomain {
    /// A full period from `start`: unconstrained, wrapped into
    /// `[start, start + period)` on output.
    Periodic { start: f64, period: f64 },
    /// `[lo, hi]`; either end may be infinite.
    Interval(f64, f64),
}

impl ParameterDomain {
    /// The box constraint of the minimiser (`None`: unconstrained).
    pub(crate) fn bounds(self) -> Option<(f64, f64)> {
        match self {
            ParameterDomain::Interval(lo, hi) if lo.is_finite() || hi.is_finite() => Some((lo, hi)),
            _ => None,
        }
    }

    /// The bounds a Newton minimisation from `start` is held to: those of
    /// an interval, or three quarters of a period on either side of the
    /// start. Where a parameter collapses (a sphere's pole, where the angle
    /// around it does not move the point), the Newton step along it is
    /// unbounded; held to its window, the parameter keeps its precision.
    /// Every point of a periodic shape is within reach, and the
    /// minimiser's longest step, half the window, is less than a period, so
    /// that none lands on the point it left. A result held at the window's
    /// edge is no minimum: the box test reads the domain's own bounds.
    pub(crate) fn search_window(self, start: f64) -> Option<(f64, f64)> {
        match self {
            ParameterDomain::Periodic { period, .. } => {
                Some((start - 0.75 * period, start + 0.75 * period))
            }
            ParameterDomain::Interval(..) => self.bounds(),
        }
    }

    pub(crate) fn is_periodic(self) -> bool {
        matches!(self, ParameterDomain::Periodic { .. })
    }

    /// Whether the domain is the whole real line.
    pub(crate) fn is_unbounded(self) -> bool {
        matches!(self, ParameterDomain::Interval(lo, hi) if lo.is_infinite() && hi.is_infinite())
    }

    /// Whether the domain has finite extent (a period counts).
    pub(crate) fn is_finite(self) -> bool {
        match self {
            ParameterDomain::Periodic { .. } => true,
            ParameterDomain::Interval(lo, hi) => lo.is_finite() && hi.is_finite(),
        }
    }

    /// The finite ends of an interval (none for a period).
    pub(crate) fn finite_ends(self) -> impl Iterator<Item = f64> {
        let ends = match self {
            ParameterDomain::Periodic { .. } => [f64::NAN; 2],
            ParameterDomain::Interval(lo, hi) => [lo, hi],
        };
        ends.into_iter().filter(|u| u.is_finite())
    }

    /// The reference parameter: the start of the domain, else `0` (or
    /// the upper end when that is below `0`).
    pub(crate) fn reference(self) -> f64 {
        match self {
            ParameterDomain::Periodic { start, .. } => start,
            ParameterDomain::Interval(lo, _) if lo.is_finite() => lo,
            ParameterDomain::Interval(_, hi) => hi.min(0.0),
        }
    }

    /// `u` brought into the domain: wrapped into the period, or clamped
    /// and snapped onto an end it is within the minimiser's resolution of
    /// (where a step would be too small to move it).
    pub(crate) fn wrap(self, u: f64) -> f64 {
        let near = |end: f64| end.is_finite() && (u - end).abs() <= 2e-14 * (1.0 + end.abs());
        match self {
            ParameterDomain::Periodic { start, period } => wrap_into_period(u, start, period),
            ParameterDomain::Interval(lo, _) if near(lo) => lo,
            ParameterDomain::Interval(_, hi) if near(hi) => hi,
            ParameterDomain::Interval(lo, hi) => u.clamp(lo, hi),
        }
    }

    /// `u` wrapped into a period, or left as it is in an interval.
    pub(crate) fn wrap_period(self, u: f64) -> f64 {
        if self.is_periodic() { self.wrap(u) } else { u }
    }

    /// The signed step from `u` to `v`, the shorter way round a period.
    pub(crate) fn step(self, u: f64, v: f64) -> f64 {
        match self {
            ParameterDomain::Periodic { period, .. } => {
                let d = (v - u).rem_euclid(period);
                if d > 0.5 * period { d - period } else { d }
            }
            ParameterDomain::Interval(..) => v - u,
        }
    }

    /// The way from `from` to `to`, the shorter way round a period, and
    /// across the ends of an interval where that is shorter and the shape
    /// is `closed`: a circle trimmed to a whole turn, or a clamped spline
    /// whose ends meet, runs on from its end to its start.
    pub(crate) fn way(self, from: f64, to: f64, closed: impl FnOnce() -> bool) -> Way {
        let across = !self.is_periodic()
            && self.is_finite()
            && (to - from).abs() > 0.5 * self.width()
            && closed();
        let domain = if across { self.as_a_turn() } else { self };
        Way {
            from,
            step: domain.step(from, to),
            domain,
        }
    }

    /// The other end of a bounded interval from the end `x`, or `None`
    /// when `x` is at neither end, and in a period, which has none.
    pub(crate) fn opposite_end(self, x: f64) -> Option<f64> {
        match self {
            ParameterDomain::Interval(lo, hi) if self.is_finite() => {
                if x <= lo {
                    Some(hi)
                } else {
                    (x >= hi).then_some(lo)
                }
            }
            _ => None,
        }
    }

    /// The domain read as one turn: for a shape closed without a period,
    /// whose ends are one point.
    pub(crate) fn as_a_turn(self) -> ParameterDomain {
        ParameterDomain::Periodic {
            start: self.start(),
            period: self.width(),
        }
    }

    /// The start of the domain: the start of a period, or the lower end of
    /// an interval.
    pub(crate) fn start(self) -> f64 {
        match self {
            ParameterDomain::Periodic { start, .. } => start,
            ParameterDomain::Interval(lo, _) => lo,
        }
    }

    /// The end of the domain: `start` plus the period, or the upper end of
    /// an interval.
    pub(crate) fn end(self) -> f64 {
        match self {
            ParameterDomain::Periodic { start, period } => start + period,
            ParameterDomain::Interval(_, hi) => hi,
        }
    }

    /// The width of the domain: the period, or the length of the interval.
    pub(crate) fn width(self) -> f64 {
        match self {
            ParameterDomain::Periodic { period, .. } => period,
            ParameterDomain::Interval(lo, hi) => hi - lo,
        }
    }

    /// The slack around the domain: [`SLACK`] of its width.
    pub(crate) fn slack(self) -> f64 {
        SLACK * self.width()
    }

    /// `x` admitted into the domain, or `None` when it lies beyond the slack
    /// of an interval. A period wraps `x` into its extent, reading a value
    /// within the slack of its end as its start. An interval clamps `x` into
    /// its ends.
    pub(crate) fn admit(self, x: f64) -> Option<f64> {
        let slack = self.slack();
        match self {
            ParameterDomain::Periodic { start, period } => {
                let wrapped = wrap_into_period(x, start, period);
                Some(if start + period - wrapped <= slack {
                    start
                } else {
                    wrapped
                })
            }
            ParameterDomain::Interval(lo, hi) if x < lo - slack || x > hi + slack => None,
            ParameterDomain::Interval(lo, hi) => Some(x.clamp(lo, hi)),
        }
    }

    /// `x` brought into the domain: admitted (see [`Self::admit`]) when it
    /// lies within the slack, else clamped into the interval.
    pub(crate) fn settle(self, x: f64) -> f64 {
        self.admit(x)
            .unwrap_or_else(|| x.clamp(self.start(), self.end()))
    }

    /// Whether `x` lies within `(low, high)` widened by the slack on both
    /// sides.
    pub(crate) fn within_slack_of(self, x: f64, (low, high): (f64, f64)) -> bool {
        let slack = self.slack();
        low - slack <= x && x <= high + slack
    }
}

/// The way between two parameters of a curve or of a surface direction
/// (see [`ParameterDomain::way`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Way {
    from: f64,
    step: f64,
    domain: ParameterDomain,
}

impl Way {
    /// The parameter at `fraction` of the way, in the domain.
    #[inline]
    pub(crate) fn at(&self, fraction: f64) -> f64 {
        self.domain.wrap_period(self.from + self.step * fraction)
    }
}

#[cfg(test)]
mod tests;
