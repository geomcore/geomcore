# A plane through a cone's apex is judged over the reach of the answer

A plane within confusion of a cone's apex, turned just short of the angle at which it holds a generator, meets the cone at the apex alone, and its nearest generator strays from it by `sin(tilt)` per unit length from the apex. Whether that generator is a tangent line is a distance decision (ADR 0006): it is when the generator stays within confusion of the plane as far from the apex as the answer is read. The angle alone cannot decide it; the reach has to come from somewhere (#526).

The rule: the plane–cone section is tangent along the nearest generator when

```text
|apex offset| + reach × drift <= tol.confusion
```

the apex's distance to the plane plus the generator's drift from it over the reach, and the apex alone otherwise. The two terms add: each can be within confusion while the generator strays by their sum. The nearest generator is built first and its drift is measured on the line returned, so the decision and the answer use the same direction. The reach is:

- **For trimmed surfaces, the patches'.** How far from the apex a point on both patches can lie: the nearer of the cone patch's farthest point along its generators, read from its `v` range (the generators run at unit speed in `v`), and the plane patch's farthest corner. When only one side is trimmed, its reach alone. It costs four plane evaluations, paid only by a plane through the apex short of the tangent angle.
- **For an untrimmed cone with a reference circle, the length of the generator from the apex to that circle.** The cone's placement is the only extent the operands carry.
- **For an untrimmed cone placed at its apex, its reference radius zero, the tolerance's model extent, `confusion / angular`** (1e5 × scale at the default angular tolerance). Neither operand carries an extent, and ADR 0006 has unbounded geometry reach across the model. Six cases of the sweep in #526 are such cones with a plane tilted 4.6e-12 to 2.4e-11 rad from tangency: over 8 × scale from the apex the generator stays within 0.002 confusions of the plane, over the model extent it strays 4.6 to 24, and the untrimmed call answers the apex alone. That is the contract, not a defect: a caller who works in a smaller region says so by trimming, and the same pair trimmed to that region answers the tangent generator.

A trimmed answer can therefore differ from the untrimmed one, a tangent segment where the untrimmed surfaces meet at the apex, or the apex where a patch reaches farther than the cone's reference circle; each is right over the extent it is read on.

Only the plane through the apex short of the tangent angle is judged on the reach. Within `tol.angular` of that angle the plane holds the generator and is tangent along it, as before (#8); beyond it, the plane cuts two generators. A plane farther than confusion from the apex cuts a true conic, an ellipse, a parabola within `tol.angular` of the tangent angle or a hyperbola, and that classification stays angular: the conic is exact at any reach.

## Considered options

- **A wider angular band at the tangent angle**: rejected. A band moves the wrong answer to other tilts and reaches; the drift a tilt causes depends on the reach, which no angle encodes.
- **Judge an apex-placed untrimmed cone over a guessed extent** (a unit, or the cone's size elsewhere in the model): rejected. Nothing in the call says where the caller works, and a guess makes the answer depend on the model's size (ADR 0051).
- **An extent argument on `intersect`**: rejected, as the box parameter was in ADR 0039. A face carries its ranges, and trimming states the region.
- **The box the march is held to** (ADR 0039, the intersection of the patches' boxes grown by 1 %): rejected. An axis-aligned box of a turned patch reaches up to √3 times farther than the patch, and the margin adds more; the ranges give the reach itself at no greater cost.
- **Judge every plane–cone section on the reach**: rejected for the conics off the apex. They are exact sections, not near-degenerate readings, and the reach of an ellipse or hyperbola is its own, not the apex's.

## Consequences

- `Plane::intersect_exact` with a `Cone` is unchanged: it reads the reach from the cone's reference circle, else the model extent.
- Trimmed plane and cone patches tangent along a generator, a drafted or chamfered face meeting a flat one, meet along the generator, clipped to the patches, where they met at the apex alone.

## Amendment: the apex stands for a conic only within confusion (#562)

A plane within confusion of the apex, but not through it, cuts a true conic. It was read as passing through the apex whatever its tilt. Its conic runs `offset / sin(tilt from the nearest generator)` from the apex at its nearest: near a generator's tilt, thousands of confusions, and an ellipse metres long was answered as a point.

The apex, or the two generators through it, now stands for the conic only where that distance is within confusion, or where the offset is within the rounding of the placements. Otherwise the conic is answered as for a plane farther from the apex. The tangent rule above comes first and is unchanged: a generator that stays within confusion of the plane over the reach is the answer. So of the planes this decision reads as the apex alone because the sum exceeds confusion, those off the apex now give their conic; a plane through it still gives the apex. The six untrimmed cases of #526 above pass `1e-13` to `5e-5` from the apex, thousands of roundings or more, and give the ellipses they cut, not the apex.

## Amendment: past tangent, the plane touches between the vertices of its hyperbola (#616)

The tangent rule above judged only a plane short of the tangent angle. One turned as little past it, and beside the apex, cuts a hyperbola with one vertex near the apex and the other `offset / sin(tilt from the nearest generator)` away, and between the two it runs along the generator without crossing the cone: 0.48 confusions off it for 3,500 units, `1.4e-11` rad past tangent. The amendment for #562 answered the hyperbola alone, and the contact was lost.

It is now `HyperbolaTouchingBetween`: the two branches, and the segment between their vertices as a tangent curve. The segment is never farther from the cone than the apex's offset, so the two terms do not add here; what the reach decides is whether the tilt can be told from tangent: `reach × drift <= tol.confusion`. The conic is kept, since the segment stops where the plane cuts into the cone. The reach is the one above, so an untrimmed cone placed at its apex is judged across the model, and gives its contact once trimmed.

- **The tangent line in place of the hyperbola**, as short of the tangent angle: rejected. The far branch is a crossing, and its vertex can lie inside the patches.
- **The segment whatever the tilt**: rejected. Every plane passing within confusion of an apex, at any angle, would carry a tangent curve a few confusions long between its vertices.
