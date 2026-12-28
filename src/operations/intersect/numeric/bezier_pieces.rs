//! Bézier pieces of B-splines, and the tests on pairs of them shared by the
//! subdivision intersectors: control-point boxes, separating axes, and a
//! cone test proving that a curve piece meets a surface piece at most once.
//!
//! Every piece lies in the convex hull of its Euclidean control points
//! (weights are positive), so a box or slab around those points holds the
//! piece, and halving a piece by de Casteljau shrinks the hull onto it.

use crate::geometry::curves::BSplineCurve;
use crate::geometry::curves::ParametricCurve;
use crate::math::bspline::surface::{self as bspline_surface, Interval};
use crate::math::numeric::boxtree::{Aabb, boxes_apart};
use crate::math::parameter_range::whole_turns;

/// The Bézier pieces of a B-spline curve over a parameter range: one per
/// knot span the range meets, cut to the range.
pub(crate) struct CurvePieces {
    /// Control points per piece: the degree plus one.
    pub(crate) width: usize,
    /// Homogeneous control points `(x w, y w, z w, w)` (`w = 1` on a
    /// polynomial curve), `width` per piece, flattened.
    pub(crate) points: Vec<f64>,
    /// The parameter interval of each piece.
    pub(crate) ranges: Vec<(f64, f64)>,
}

impl CurvePieces {
    /// The pieces of `curve` over `[lo, hi]`, which lies within its bounds
    /// unless the curve is periodic; a periodic range may cross the seam.
    pub(crate) fn new(curve: &BSplineCurve, range: (f64, f64)) -> Self {
        Self::near(curve, range, None)
    }

    /// The pieces of `curve` over `[lo, hi]`, as [`new`](Self::new), but
    /// only those over a knot span whose control points come within `gap`
    /// of the box `near`, if given: a piece farther off meets nothing in
    /// the box.
    pub(crate) fn near(
        curve: &BSplineCurve,
        (lo, hi): (f64, f64),
        near: Option<(&Aabb, f64)>,
    ) -> Self {
        let width = curve.degree() + 1;
        let knots = curve.knots();
        let period = curve
            .is_periodic()
            .then(|| knots[knots.len() - 1] - knots[0]);
        let mut breaks = vec![lo];
        match period {
            None => breaks.extend(knots.iter().copied().filter(|&k| k > lo && k < hi)),
            Some(period) => {
                let mut copy = whole_turns(lo, knots[0], period);
                while knots[0] + copy * period < hi {
                    let shift = copy * period;
                    breaks.extend(
                        knots[..knots.len() - 1]
                            .iter()
                            .map(|&k| k + shift)
                            .filter(|&k| k > lo && k < hi),
                    );
                    copy += 1.0;
                }
            }
        }
        breaks.push(hi);
        let n = breaks.len() - 1;
        let mut points = Vec::with_capacity(n * width * 4);
        let mut ranges = Vec::with_capacity(n);
        let spans = curve.span_bezier_pieces();
        let mut span = vec![[0.0; 4]; width];
        for w in breaks.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            let (index, (a, b)) = span_around(knots, period, 0.5 * (t0 + t1));
            if let Some((near, gap)) = near
                && boxes_apart(spans.bounding_box(index), near, gap)
            {
                continue;
            }
            span.copy_from_slice(spans.piece(index));
            restrict(&mut span, (t0 - a) / (b - a), (t1 - a) / (b - a));
            points.extend(span.iter().flatten());
            ranges.push((t0, t1));
        }
        CurvePieces {
            width,
            points,
            ranges,
        }
    }

    /// The pieces moved by `-origin`: halving them then rounds about
    /// their own size, not about how far `origin` sits from the origin.
    pub(crate) fn moved_from(mut self, origin: [f64; 3]) -> Self {
        for point in self.points.as_chunks_mut::<4>().0 {
            let weight = point[3];
            for (coordinate, shift) in point.iter_mut().zip(origin) {
                *coordinate -= shift * weight;
            }
        }
        self
    }

    /// The number of pieces.
    pub(crate) fn len(&self) -> usize {
        self.ranges.len()
    }

    /// The homogeneous control points of piece `i`, flattened.
    pub(crate) fn piece(&self, i: usize) -> &[f64] {
        let size = 4 * self.width;
        &self.points[i * size..(i + 1) * size]
    }
}

/// The index of the knot span containing `t` and the span `[a, b]`, the
/// knots repeated every `period` on a periodic curve.
fn span_around(knots: &[f64], period: Option<f64>, t: f64) -> (usize, (f64, f64)) {
    let shift = period.map_or(0.0, |p| whole_turns(t, knots[0], p) * p);
    let j = knots
        .partition_point(|&k| k + shift <= t)
        .clamp(1, knots.len() - 1);
    (j - 1, (knots[j - 1] + shift, knots[j] + shift))
}

/// Cuts the Bézier control points `points`, over `[0, 1]`, to the
/// sub-interval `[f0, f1]` by two de Casteljau subdivisions.
fn restrict(points: &mut [[f64; 4]], f0: f64, f1: f64) {
    let p = points.len() - 1;
    let lerp = |a: [f64; 4], b: [f64; 4], f: f64| std::array::from_fn(|c| a[c] + f * (b[c] - a[c]));
    if f0 > 0.0 {
        // Point `i` ends as the right part's point `i`.
        for r in 1..=p {
            for i in 0..=p - r {
                points[i] = lerp(points[i], points[i + 1], f0);
            }
        }
    }
    let g = if f0 > 0.0 { (f1 - f0) / (1.0 - f0) } else { f1 };
    if g < 1.0 {
        // Point `i` ends as the left part's point `i`.
        for r in 1..=p {
            for i in (r..=p).rev() {
                points[i] = lerp(points[i - 1], points[i], g);
            }
        }
    }
}

/// Storage for pieces of one size, in slots reused once released.
pub(crate) struct Pool {
    size: usize,
    data: Vec<f64>,
    free: Vec<usize>,
    /// A copy of the piece being halved.
    scratch: Vec<f64>,
}

impl Pool {
    /// An empty pool of slots of `size` values.
    pub(crate) fn new(size: usize) -> Self {
        Pool {
            size,
            data: Vec::new(),
            free: Vec::new(),
            scratch: vec![0.0; size],
        }
    }

    /// A free slot, its values unspecified.
    pub(crate) fn take(&mut self) -> usize {
        self.free.pop().unwrap_or_else(|| {
            let slot = self.data.len();
            self.data.resize(slot + self.size, 0.0);
            slot
        })
    }

    /// Makes room for `slots` more slots without reallocating.
    pub(crate) fn reserve(&mut self, slots: usize) {
        self.data.reserve(slots * self.size);
    }

    /// Releases `slot` for reuse.
    pub(crate) fn release(&mut self, slot: usize) {
        self.free.push(slot);
    }

    pub(crate) fn get(&self, slot: usize) -> &[f64] {
        &self.data[slot..slot + self.size]
    }

    pub(crate) fn get_mut(&mut self, slot: usize) -> &mut [f64] {
        &mut self.data[slot..slot + self.size]
    }

    /// Copies the values of slot `from` into slot `to`.
    pub(crate) fn copy(&mut self, from: usize, to: usize) {
        self.data.copy_within(from..from + self.size, to);
    }

    /// Halves the Bernstein net in `slot`, row-major `[rows][cols][h]`,
    /// at the midpoint along the rows if `along_rows` (see
    /// [`bspline_surface::halve_net`]): `slot` receives the lower half and
    /// the returned slot the upper half. A curve is a net of one column.
    pub(crate) fn halve(
        &mut self,
        slot: usize,
        (rows, cols, h): (usize, usize, usize),
        along_rows: bool,
    ) -> usize {
        let other = self.take();
        let size = self.size;
        self.scratch.copy_from_slice(&self.data[slot..slot + size]);
        let (lower, upper) = if slot < other {
            let (a, b) = self.data.split_at_mut(other);
            (&mut a[slot..slot + size], &mut b[..size])
        } else {
            let (a, b) = self.data.split_at_mut(slot);
            (&mut b[..size], &mut a[other..other + size])
        };
        bspline_surface::halve_net(&self.scratch, rows, cols, h, along_rows, lower, upper);
        other
    }
}

/// The Euclidean points of homogeneous `(x w, y w, z w, w)` points.
pub(crate) fn euclidean(homogeneous: &[f64], out: &mut Vec<[f64; 3]>) {
    bspline_surface::net_points(homogeneous, 4, out);
}

/// The box of the control points of `curve`, which holds the curve.
pub(crate) fn curve_box(curve: &BSplineCurve) -> Aabb {
    let empty = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    curve.poles().iter().fold(empty, |mut b, p| {
        for (c, x) in [p.x, p.y, p.z].into_iter().enumerate() {
            b[c] = b[c].min(x);
            b[c + 3] = b[c + 3].max(x);
        }
        b
    })
}

/// The axis-aligned box of `points`.
pub(crate) fn bounding_box(points: &[[f64; 3]]) -> Aabb {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for x in points {
        for c in 0..3 {
            b[c] = b[c].min(x[c]);
            b[c + 3] = b[c + 3].max(x[c]);
        }
    }
    b
}

/// The length of the box's diagonal.
pub(crate) fn box_size(b: &Aabb) -> f64 {
    ((b[3] - b[0]).powi(2) + (b[4] - b[1]).powi(2) + (b[5] - b[2]).powi(2)).sqrt()
}

/// Whether the projections of `a` and `b` onto `axis` are more than `gap`
/// (times the axis length) apart: then so are their convex hulls.
pub(crate) fn apart_along(axis: [f64; 3], a: &[[f64; 3]], b: &[[f64; 3]], gap: f64) -> bool {
    let ((a0, a1), (b0, b1)) = (extent(a, axis), extent(b, axis));
    let gap = gap * dot(axis, axis).sqrt();
    a0 > b1 + gap || b0 > a1 + gap
}

/// The range of the projections of `points` onto `axis`.
pub(crate) fn extent(points: &[[f64; 3]], axis: [f64; 3]) -> (f64, f64) {
    points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            let y = dot(*x, axis);
            (lo.min(y), hi.max(y))
        })
}

/// Whether two curve pieces, with the Euclidean control points `a` and
/// `b`, meet at most once.
///
/// Two common points `A(s1) = B(t1)` and `A(s2) = B(t2)` would give `(s2 - s1)
/// c = (t2 - t1) d` with `c` and `d` integrals of tangents along the
/// pieces, so in their tangent cones: some tangent of one would be
/// parallel to one of the other. The cones (see [`tangent_cone`]) rule
/// that out when the angle between their axes, as lines, exceeds the sum
/// of their half-angles.
pub(crate) fn curves_meet_at_most_once(a: &[[f64; 3]], b: &[[f64; 3]]) -> bool {
    let (Some((axis_a, half_a)), Some((axis_b, half_b))) = (tangent_cone(a), tangent_cone(b))
    else {
        return false;
    };
    let between = norm(cross(axis_a, axis_b)).atan2(dot(axis_a, axis_b).abs());
    half_a + half_b < between
}

/// The cone holding the tangents of the curve piece with the Euclidean
/// control points `points`, positive combinations of their consecutive
/// differences (see [`meets_at_most_once`]): its axis, the chord, and its
/// half-angle, below a right angle; `None` if the chord vanishes or a
/// difference turns away from it.
pub(crate) fn tangent_cone(points: &[[f64; 3]]) -> Option<([f64; 3], f64)> {
    let axis = unit(sub(points[points.len() - 1], points[0]))?;
    // The edge length cancels in the tangent of the angle. Take the
    // inverse tangent only once, for the widest edge.
    let mut widest = 0.0f64;
    for w in points.windows(2) {
        let d = sub(w[1], w[0]);
        if d == [0.0; 3] {
            continue;
        }
        let along = dot(d, axis);
        if along <= 0.0 {
            return None;
        }
        widest = widest.max(norm(cross(d, axis)) / along);
    }
    Some((axis, widest.atan()))
}

/// The sign of `(x - y) . d` over every `x` in the convex hull of
/// `curve`, `y` in that of `other`, and `d` tangent to the curve piece
/// with the Euclidean control points `curve`: `Some(1.0)` or
/// `Some(-1.0)` when the hulls are apart along each consecutive
/// difference of `curve` (tangents are positive combinations of them, see
/// [`meets_at_most_once`]), always in the same order; else `None`, the
/// product possibly vanishing.
///
/// With `x` on the curve and `y` on another shape, the product is the
/// derivative along the curve of half their squared distance.
pub(crate) fn tangent_sign(curve: &[[f64; 3]], other: &[[f64; 3]]) -> Option<f64> {
    let mut sign = None;
    for w in curve.windows(2) {
        let d = sub(w[1], w[0]);
        if d == [0.0; 3] {
            continue;
        }
        let ((a0, a1), (b0, b1)) = (extent(curve, d), extent(other, d));
        let side = if a0 > b1 {
            1.0
        } else if a1 < b0 {
            -1.0
        } else {
            return None;
        };
        if sign.is_some_and(|s| s != side) {
            return None;
        }
        sign = Some(side);
    }
    sign
}

/// The normal of the plane fitted to the corners of a net of Euclidean
/// points, row-major `[rows][cols]`: the cross product of its mean
/// directions along the rows and along the columns.
pub(crate) fn net_normal(points: &[[f64; 3]], rows: usize, cols: usize) -> [f64; 3] {
    let [along_s, along_t] = net_directions(points, rows, cols);
    cross(along_s, along_t)
}

/// The mean directions of a net along its rows (`s`) and its columns
/// (`t`), from its corners.
fn net_directions(points: &[[f64; 3]], rows: usize, cols: usize) -> [[f64; 3]; 2] {
    let corner = |i: usize, j: usize| points[i * cols + j];
    let (c00, c01) = (corner(0, 0), corner(0, cols - 1));
    let (c10, c11) = (corner(rows - 1, 0), corner(rows - 1, cols - 1));
    [
        add(sub(c10, c00), sub(c11, c01)),
        add(sub(c01, c00), sub(c11, c10)),
    ]
}

/// The largest absolute coordinate of the box `b`.
pub(crate) fn largest_coordinate(b: &Aabb) -> f64 {
    b.iter().fold(0.0f64, |largest, x| largest.max(x.abs()))
}

/// The rounding a control point of a piece carries, relative to the
/// largest coordinate of the piece: a few roundings of the coordinates,
/// from the conversion to Bézier pieces and from the halvings.
pub(crate) const POINT_ROUNDING: f64 = 16.0 * f64::EPSILON;

/// Whether a curve piece and a surface piece meet at most once (in
/// space: the surface may reach one point from several parameters where
/// its parametrisation is singular).
///
/// The curve's tangents lie in a cone `K_c` and the surface's partial
/// derivatives in cones `K_s` and `K_t`. Two common points `C(t1) = S(s1, t1')`
/// and `C(t2) = S(s2, t2')` would give `(t2 - t1) c = (s2 - s1) a + (t2' -
/// t1') b` with `c`, `a`, `b` integrals of derivatives along straight
/// parameter paths, so in those cones. That cannot happen when every
/// triple of directions from the three cones is linearly independent.
/// With the cones' axes (unit) and their spreads (bounds on the distance
/// from the axis to any unit direction in them), the determinant of a
/// triple differs from that of the axes by at most the sum of the
/// spreads, which therefore must stay below it.
///
/// The curve piece has the Euclidean control points `curve`; its
/// derivative is a positive combination of their differences `P_j - P_i`,
/// `j > i` (of consecutive ones if it is polynomial), so of consecutive
/// ones either way, the others being sums of them. The surface piece has the Bernstein
/// net `net` (`h` values per point, homogeneous when `h == 4`) and the
/// Euclidean control points `points`, row-major `[rows][cols]`; its
/// derivatives lie in the cones of the differences along its rows and
/// along its columns if it is polynomial, else in the boxes that
/// [`bspline_surface::derivative_bounds`] encloses them in.
///
/// The control points carry the rounding of their coordinates, so each
/// direction read from a difference of them is known only to within
/// [`POINT_ROUNDING`] of `largest`, the largest absolute coordinate of
/// either piece (the corners of their boxes give it), over the
/// difference's length; the spreads and the determinant are widened by that, once
/// the test holds without it (it only makes the test stricter). The
/// widening matters where the test is a tie: a piece ending at a tangent
/// contact has its chord exactly as far from the plane as its spread,
/// and far from the origin rounding broke that tie toward a proof
/// (#429). Widened, the tie is no proof at any placement. It is a ratio
/// of lengths, so it does not change with the model's size.
pub(crate) fn meets_at_most_once(
    curve: &[[f64; 3]],
    net: &[f64],
    points: &[[f64; 3]],
    (rows, cols, h): (usize, usize, usize),
    largest: f64,
) -> bool {
    let p = curve.len() - 1;
    let chord = sub(curve[p], curve[0]);
    let Some(c) = unit(chord) else {
        return false;
    };
    let [along_s, along_t] = net_directions(points, rows, cols);
    let (Some(a), Some(b)) = (unit(along_s), unit(along_t)) else {
        return false;
    };
    let det = dot(c, cross(a, b)).abs();
    // The spread of the directions about `axis`, and the shortest of them.
    let cone = |axis: [f64; 3], directions: &mut dyn Iterator<Item = [f64; 3]>| {
        directions.fold((0.0f64, f64::INFINITY), |(spread, shortest), d| {
            let length = norm(d);
            if length > 0.0 && length.is_finite() {
                let direction = d.map(|x| x / length);
                (spread.max(norm(sub(direction, axis))), shortest.min(length))
            } else {
                (spread, shortest)
            }
        })
    };
    let (c_spread, c_shortest) = cone(c, &mut (0..p).map(|i| sub(curve[i + 1], curve[i])));
    if c_spread >= det {
        return false;
    }
    let ((s_spread, s_shortest), (t_spread, t_shortest)) = if h == 4 {
        let (_, d) = bspline_surface::derivative_bounds(net, points, rows, cols, h, false);
        (
            (box_spread(a, d[0]), norm(along_s)),
            (box_spread(b, d[1]), norm(along_t)),
        )
    } else {
        let at = |i: usize, j: usize| points[i * cols + j];
        (
            cone(
                a,
                &mut (0..rows - 1)
                    .flat_map(|i| (0..cols).map(move |j| sub(at(i + 1, j), at(i, j)))),
            ),
            cone(
                b,
                &mut (0..rows)
                    .flat_map(|i| (0..cols - 1).map(move |j| sub(at(i, j + 1), at(i, j)))),
            ),
        )
    };
    let spreads = c_spread + s_spread + t_spread;
    if spreads >= det {
        return false;
    }
    // Rounding turns a direction read from a difference `d` by up to
    // `rounding / |d|`: each axis, counted in its spread and in the
    // determinant, and the shortest difference of each cone.
    let rounding = POINT_ROUNDING * largest;
    let turns = 1.0 / c_shortest
        + 1.0 / s_shortest
        + 1.0 / t_shortest
        + 2.0 * (1.0 / norm(chord) + 1.0 / norm(along_s) + 1.0 / norm(along_t));
    spreads + rounding * turns < det
}

/// A cone of directions: its axis (unit) and its spread, a bound on the
/// distance from the axis to any unit direction in it.
pub(crate) type Cone = ([f64; 3], f64);

/// The cones of the partial derivatives `[S_s, S_t]` of the surface piece
/// with the Bernstein net `net` and the Euclidean control points
/// `points`, as in [`meets_at_most_once`]; `None` when a direction of
/// the net degenerates, or a difference of control points vanishes (a
/// derivative may then vanish too).
pub(crate) fn derivative_cones(
    net: &[f64],
    points: &[[f64; 3]],
    (rows, cols, h): (usize, usize, usize),
) -> Option<[Cone; 2]> {
    let [along_s, along_t] = net_directions(points, rows, cols);
    let (a, b) = (unit(along_s)?, unit(along_t)?);
    if h == 4 {
        let (_, d) = bspline_surface::derivative_bounds(net, points, rows, cols, h, false);
        return Some([(a, box_spread(a, d[0])), (b, box_spread(b, d[1]))]);
    }
    // The largest distance from `axis` (unit) to the unit differences of
    // the points `(i + di, j + dj)` and `(i, j)`, or `None` when one of
    // them is zero. Plain loops, so that they stay inlined whatever the
    // module layout.
    let spread = |axis: [f64; 3], (di, dj): (usize, usize)| -> Option<f64> {
        let mut spread = 0.0f64;
        for i in 0..rows - di {
            for j in 0..cols - dj {
                let d = sub(points[(i + di) * cols + j + dj], points[i * cols + j]);
                spread = spread.max(norm(sub(unit(d)?, axis)));
            }
        }
        Some(spread)
    };
    Some([(a, spread(a, (1, 0))?), (b, spread(b, (0, 1))?)])
}

/// Whether no tangent plane of one surface piece is parallel to a tangent
/// plane of the other, from the cones of their partial derivatives
/// ([`derivative_cones`]).
///
/// Parallel tangent planes `span(S_s, S_t)` and `span(R_s, R_t)` put
/// `R_s` and `R_t` in the first, so `det(S_s, S_t, R_s) = 0`; the cones
/// rule that out when the determinant of their axes exceeds the sum of
/// their spreads, as in [`meets_at_most_once`]. Then the pieces' normals
/// are never parallel, and their intersection has no closed loop within
/// both (Sederberg and Meyers, "Loop detection in surface patch
/// intersections", 1988: the discs a closed loop bounds on the two
/// surfaces hold points with parallel normals).
pub(crate) fn normals_never_parallel(s: [Cone; 2], r: [Cone; 2]) -> bool {
    let independent =
        |[(a, sa), (b, sb)]: [Cone; 2], (c, sc): Cone| dot(c, cross(a, b)).abs() > sa + sb + sc;
    r.iter().any(|&c| independent(s, c)) || s.iter().any(|&c| independent(r, c))
}

/// Whether a net of Euclidean points, row-major `[rows][cols]`, stretches
/// along its rows (`s`) at least as much as along its columns: the mean
/// length of its polylines in each direction, compared.
pub(crate) fn stretches_along_rows(points: &[[f64; 3]], rows: usize, cols: usize) -> bool {
    let at = |i: usize, j: usize| points[i * cols + j];
    let along_rows: f64 = (0..rows - 1)
        .flat_map(|i| (0..cols).map(move |j| norm(sub(at(i + 1, j), at(i, j)))))
        .sum();
    let along_cols: f64 = (0..rows)
        .flat_map(|i| (0..cols - 1).map(move |j| norm(sub(at(i, j + 1), at(i, j)))))
        .sum();
    along_rows * rows as f64 >= along_cols * cols as f64
}

/// The thickness of `points` along `axis`: the width of their projections
/// on it, over its length (infinite on a zero axis).
pub(crate) fn thickness(points: &[[f64; 3]], axis: [f64; 3]) -> f64 {
    let Some(n) = unit(axis) else {
        return f64::INFINITY;
    };
    let (lo, hi) = points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            let y = dot(*x, n);
            (lo.min(y), hi.max(y))
        });
    hi - lo
}

/// The spread about `axis` (unit) of the directions in the box `b`: the
/// largest distance from `axis` to a unit corner direction, the angle to
/// the axis being quasi-convex, or infinite when the box holds the
/// origin.
fn box_spread(axis: [f64; 3], b: [Interval; 3]) -> f64 {
    if b.iter().all(|x| x.lo <= 0.0 && x.hi >= 0.0) {
        return f64::INFINITY;
    }
    let mut spread = 0.0f64;
    for corner in 0..8 {
        let x = std::array::from_fn(|c| {
            if corner >> c & 1 == 0 {
                b[c].lo
            } else {
                b[c].hi
            }
        });
        match unit(x) {
            Some(d) if dot(d, axis) > 0.0 => spread = spread.max(norm(sub(d, axis))),
            _ => return f64::INFINITY,
        }
    }
    spread
}

pub(crate) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    (n > 0.0 && n.is_finite()).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

#[cfg(test)]
mod tests;
