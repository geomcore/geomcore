# A torus section is fitted with quintic spans along a march

A plane or a sphere cutting a torus in no special position meets it in a quartic read along the tube circles (ADR 0048), fitted as every exact quartic is (ADR 0036): a cubic Hermite spline through exact points and unit tangents, its spans checked at their midpoint and quarter points against the curve, and the curves in both surfaces' parameters fitted on the same knots. A cubic Hermite span strays from the curve as the fourth power of its length, so a loop took hundreds of spans to stay within a quarter of confusion. An oblique plane through an untrimmed torus took about 225 µs, against about 5 µs for a plane normal to the axis or holding it, and the same plane across a torus patch about 310 µs, of which the fit was two thirds and clipping it to the patch the rest (#519). Fillet-heavy models section tori constantly.

## Decision

**Quintic spans where the surfaces cross at an angle.** On a component whose tangent is the cross product of the normals, each sample of a torus against a plane or a sphere also carries the curve's curvature vector and the second derivatives of both surfaces' parameters, all in arc length. The curvature vector lies across the tangent, in the plane of the two unit normals `n₁`, `n₂`, and its part along each is that surface's normal curvature along the tangent: `k = a n₁ + b n₂` with `a + b c = κ₁` and `a c + b = κ₂`, `c = n₁·n₂`. The torus's normal curvature follows from its principal ones, `−1/r` across the tube circles and `−cos v / (R + r cos v)` along the parallels; the plane's is zero and the sphere's `−1/ρ`. The parameters' second derivatives follow from `k` by the chain rule on a surface swept by a circle, which the torus is and the sphere is with no major radius; on the plane they are `k`'s parts along its axes. The spans are then quintic Hermite ones, whose error falls as the sixth power of their length, joined `C²` by triple interior knots, and the fitted curve and its curves in parameters are B-splines of degree 5. The tilted plane of the benchmarks now meets the torus in loops of 36 and 41 spans, and the oblique plane across the patch in a loop of about 100, which runs close to where the plane touches the top of the tube and the curve turns fast. An arc through a crossing, whose tangent is a central difference, keeps cubic spans.

**A march instead of splits.** Every quartic fit, the quadrics' and the octic ones' too, now marches over its component from its start. The error of a span predicts the next step: the step just measured times `0.9 (deviation / error)^(1/q)`, `q` the order of the span's error (4 cubic, 6 quintic), grown at most twice for a kept span and shrunk at most to an eighth for a rejected one. The steps left to the end are evened out, so the last one is not a sliver. A step `2⁻²⁴` of the component's parameter range is kept whatever its error, as a span split 24 times was, and the sample budget of #305 is unchanged. Each span is still checked as ADR 0036 says, at its midpoint and quarter points against the curve and its curves in parameters against it, so the deviation guarantee is the same. Splitting a span that failed into equal pieces kept many spans at a fiftieth to a fifth of the deviation; the march keeps them nearer half of it, and saves up to a fifth of the spans on a quintic fit.

**Clipping skips lines that cannot cut.** When a trimmed side's range spans a whole period of a periodic parameter, its side lines are the seam: every value lies in the range, and the pieces a cut there makes were joined again. A side line farther than confusion from the box of the curve in parameters cannot meet it. Neither is searched.

## Measured

Instructions per call (callgrind, Rust 1.96.1) and wall-clock time, before and after:

| Benchmark | Before | After |
| --- | --- | --- |
| `trimmed/plane_torus/oblique` | 3.46 M, 302 µs | 0.67 M, 67 µs |
| `trimmed/plane_torus/oblique_upper_half` | 3.90 M, 327 µs | 0.98 M, 88 µs |
| `torus_quartic/tilted_plane_routed` | 2.06 M, 222 µs | 0.40 M, 42 µs |
| `torus_quartic/cassini_ovals_routed` | 1.91 M, 201 µs | 0.34 M, 35 µs |
| `torus_quartic/sphere_through_the_tube_routed` | 1.46 M, 145 µs | 0.33 M, 33 µs |

The march alone takes 17 to 40% off the other quartic and octic fits, which keep cubic spans: two cylinders, a sphere or a cone against a quadric, two cones, and a torus against a cylinder, a cone or a second torus. `oblique_upper_half` crosses a patch over half a turn of the tube, whose sides cut the section; on the whole torus patch nothing is cut.

## Considered options

- **Septic spans through the third derivative**: rejected. It needs the derivative of the normal curvatures along the curve, the surfaces' third derivatives, for a further gain the quintic spans already leave small beside the checks.
- **Quintic spans for the quadrics and the other tube-circle families**: deferred. Their curvature follows the same way from the normal curvatures of a cylinder, a cone or a second torus, but none of them was profiled as a bottleneck.
- **Keep the twelve first samples as the march's anchors**: rejected. Each twelfth then took a whole number of steps, 10 to 20% more spans on a smooth loop, and no component needs a sample there: each span is checked against the curve wherever it falls.
- **Build the Bézier pieces of the fitted curves in parameters from the Hermite data**, sparing the knot insertion the clipping's 2D search does: not needed once the seam lines are skipped; it can be reopened for patches that cut a section many times.
- **Fewer check points per span**: rejected. ADR 0036's reason holds: an error antisymmetric about the midpoint vanishes there.

## Consequences

A torus section by a plane or a sphere comes back as B-splines of degree 5, the curve and its curves in parameters, with fewer knots. Every quartic fit puts its knots elsewhere than before, within the same deviation.
