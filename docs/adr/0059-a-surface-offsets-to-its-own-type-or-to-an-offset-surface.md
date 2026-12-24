# A surface offsets to its own type or to an offset surface

ADR 0016 made the offset of a surface an operation, exact for the elementary surfaces, and deferred a stored offset surface type until a caller needed one. The operation was never added, and the caller has come (#538): 18 % of 153 industrial parts read from native files carry faces stored as offsets of B-spline or extrusion surfaces, about 1,540 faces at distances of 0.9 to 2.4 model units, and 86 more are offsets of offsets. STEP has an offset surface entity too. A reader that approximates these faces first loses every closed form downstream. This record implements ADR 0016's operation and supersedes its deferral.

## The operation

```rust
pub trait Offset: ParametricSurface {
    type Offset: ParametricSurface;
    fn offset(&self, distance: f64, tol: Tolerance) -> Result<Self::Offset, SurfaceOffsetError>;
}
```

The offset at the signed distance `d` is the surface whose point at `(u, v)` is `S(u, v) + d N(u, v)`, `N` the unit normal, the direction of `Su × Sv` (ADR 0010), at the same parameters. A positive distance goes to the side the normal points to, so it follows the surface's orientation: reversing a parameter turns the normal over, and the same distance moves the other way. It mirrors `Offset2D` (ADR 0056), and takes a tolerance as every geometric decision does: a radius at or below `tol.confusion` is refused.

The elementary surfaces offset to their own type, as ADR 0016 decided. With `h` the frame's handedness, `1` for a direct frame and `−1` for an indirect one, which is what turns the normal:

- a **plane** moves by `d` along the direction of its axis;
- a **cylinder** or a **sphere** keeps its frame and takes the radius `r + h d`; a **torus** the minor radius `r + h d`. At or below `tol.confusion` it is refused with `NonPositiveRadius { radius }`, as a circle's offset is;
- a **cone** keeps its half-angle `a`; its origin moves by `−h d sin a` along the axis and its reference radius becomes `R + h d cos a`, so its apex moves along the axis by `−h d / sin a`. A reference radius below zero is not refused: the frame turns half a turn about the axis and the half-angle is negated, which leaves every point at its parameters. Refusing it would depend on where the file put the reference circle, which is any section of the cone, not on the geometry (ADR 0051).

A cone is double, and past its apex the normal turns over, so the other nappe's offset moves the other way. The offset is the cone's on the nappe of the reference circle, where `R + v sin a > 0`; that is where a face of a cone lies. A torus whose tube crosses its axis has the same two sides: its offset is exact where the parallel's radius `major + minor cos v` is positive, the whole of a ring torus. An outward offset of a ring torus past its major radius is such a torus, and exact everywhere, since it is read from the ring torus's normal.

Every other surface, B-spline, Bézier, extrusion or revolution, offsets to an `OffsetSurface`. The `Surface` enum offsets to the variant of its type.

## The offset surface

`OffsetSurface { basis: Box<Surface>, distance }`, a variant of `Surface`. Its basis is any surface, as a file may store the offset of a cylinder, but never an offset surface: `OffsetSurface::new` of an offset surface adds the distances, so `offset` of an offset surface does too, and nothing recurses.

- **Evaluation** is the formula. The parameters, bounds, periods and closedness are the basis's, and its continuity one order lower, as the normal takes a derivative. *Amended (#594):* the offset is closed where the basis is and its own borders meet: a basis closed with a corner at its seam has two normals there, and the borders of its offset part, so the distance extrema, which cross the seam of a closed shape, dropped a minimum on one of them.
- **Derivatives**: `Nₐ = (Wₐ − N (N · Wₐ)) / |W|` with `W = Su × Sv`, so the first derivatives take the basis's second, and the second the basis's third. Those were the blocker of ADR 0016: the B-spline, Bézier, extrusion and revolution surfaces evaluated up to order 2. They now evaluate every order, as the elementary surfaces do: a B-spline surface through the general tensor-product derivative with the rational quotient rule (The NURBS Book, A4.4), a swept surface from its profile's derivatives. The offset itself stops at order 2, which is what curvatures, Newton steps and marching ask.
- **Singular points**: at a point where the basis has no tangent plane, the normal is the limit along the parameter lines through it, the rung-2 recovery of ADR 0010 without its check that the meridians agree. At a pole they agree; at an apex each meridian has its own normal, and the offset point at `(u, v)` is the one of the meridian through `(u, v)`, so the parametrization continues the offset: the offset of an apex is a curve. The derivatives there are read at the nearest parameters inside the domain where the basis has a tangent plane, a step of `1e-7` to `1e-4` of the parameter widths. Evaluation takes no tolerance, so it decides this with `Tolerance::DEFAULT`.
- **Box**: the basis's box enlarged by `|d|`. The tight box is the basis's tight box enlarged likewise: it holds the offset, but its sides are only within `|d|` of it, not within `tol.confusion` as the other surfaces' are.
- **Transform and reversal**: the basis's image at the distance scaled by the scale factor, and negated under a mirror, which turns the image's normal over; a reversed basis at the opposite distance.
- **Iso curves** are refused with the new `SurfaceIsoError::NotAnalytic`: the offset of a curve on a surface is no curve type of the crate.
- **No B-spline form**: `to_bspline` gives `NotRepresentable`. The offset of a freeform surface is not rational in general.

## Projection, and the fold policy

Where `1 − d κ` stays positive for both principal curvatures `κ` of the basis (signed as `curvatures` gives them, along `N`), the offset's tangent plane at `(u, v)` is the basis's, moved: `S_o,u = (1 − d κ) Su` along a principal direction. The critical points of the distance from a point to the offset are then those to the basis, at the same parameters. So `project_point` starts from the basis's closest point, closed form on a swept basis, the patch search on a B-spline, and takes the offset's point there, refined by a few Gauss-Newton steps on the offset itself: near a fold `1 − d κ` is small, the basis's distance is flat along that direction, and a basis foot exact to the basis's tolerance can leave the offset's point off by more than the confusion distance.

Where `d κ ≥ 1`, the distance reaches the radius of curvature on the side it moves to, and the offset **folds**: it stops there and turns back, and past the fold its normal is reversed. A fold anywhere can bring that part of the offset nearer to the query than the offset of the basis's closest point, which is then a wrong answer, however near. The projection guards against it in two steps:

- **A certificate.** By the triangle inequality, no point of the offset is nearer to the query than the basis's distance less `|d|`. When the point found is within `tol.confusion` of that bound, as for any query beyond the offset on the side the distance moves to, or on an unfolded offset, it is the closest, and no search runs.
- **A direct search** otherwise: the offset's points on a 17 by 17 grid over the domain (around the basis's foot, within reach of the query, along an unbounded direction), the four nearest refined as above, and the nearest of all kept.

The closest point found is then checked: where the offset folds there, the projection is undefined, `SurfaceProjection` with NaN parameters, point and distance, as for a query point that is not finite. A point of the swallowtail, which no face holds, is not returned as a foot. A basis with no curvatures at that point, where they cannot be checked, counts as folded. Evaluation goes on through a fold, as the formula does: a caller marching or sampling the offset sees the swallowtail the geometry has.

A neck of the basis narrower than `2 |d|` makes the offset meet itself without a fold; the search returns the nearest part, which a face may not hold. Trimming that needs the offset's self-intersection, which no caller has asked for.

The offset is one order less continuous than its basis: a B-spline basis that is only `C¹` at a knot gives an offset with a crease there, and a numeric intersection curve across it fits only to the crease's deviation, which the result reports as a loose fit.

## Intersections and the other operations

No closed form takes an offset surface: its kind in the closed-form pair table is `Unlisted`, and every pair with one goes to the numeric search, which reports its completeness (ADR 0007, ADR 0011). It has no exact Bézier patches either, so it searches from parameter grids rather than patch pairs (ADR 0026). The exact `curve_3d_to_uv` and `uv_curve_to_3d` refuse every pair with `NotAnalytic`, and their within-a-deviation forms work through the evaluation and the projection above. A closed form for the offset of an extrusion (the extrusion of the profile's offset across the direction) or of a revolution (the revolution of the meridian's offset) is left until a pair needs it.

## Considered options

- **Approximate the offset of a freeform surface by a B-spline at construction**: rejected. It is what a reader does today, and it loses the same-parameter relation to the basis, the projection through it and any later closed form.
- **Refuse a cone's offset whose reference circle crosses the axis**: rejected, as above; the representation with the frame turned keeps it exact.
- **Refuse a torus whose tube crosses its axis**: rejected. The offset is exact on its outer part, where a face of such a torus lies, and an outward offset of a ring torus is one.
- **Always search the offset surface directly in `project_point`**: rejected. Where the certificate holds, the basis's projection gives the same point at a fraction of the cost, and it holds for every query on an unfolded offset.
- **Check the fold only at the basis's foot**: rejected. A query on the folded part near a corner has its basis foot on the unfolded part, and the offset point there is not the closest.
- **An `OffsetSurface<S>` generic over its basis**: rejected for the reason ADR 0016 gave for the profile: `Surface` needs one concrete type, and Python one class.

## Consequences

`Surface` gains a variant, and `SurfaceIsoError` a variant (`NotAnalytic`). `highest_derivative_order` is `u32::MAX` on every surface but the offset surface, which reports 2. `BSplineConversionError::NotRepresentable` also answers the conversion of an offset surface. Python has `offset(distance, tol=None)` on every surface class but `TrimmedSurface`, returning the same class for an elementary surface and an `OffsetSurface` otherwise, `OffsetSurface(basis, distance)`, and `SurfaceOffsetError`.
