"""Intersection results: the routed `intersect` and the classes it returns."""

import math
import pickle

import pytest

from geomcore import (
    BSplineCurve,
    BSplineSurface,
    Circle,
    Circle2D,
    Completeness,
    CompletenessStatus,
    CurveCurveExtrema,
    CurveCurveHit,
    CurveCurveHit2D,
    CurveCurveIntersection,
    CurveCurveIntersection2D,
    CurveCurveOverlap,
    CurveSurfaceHit,
    CurveSurfaceIntersection,
    CurveSurfaceRegion,
    Cylinder,
    Frame,
    IncompleteReason,
    IntersectionCurve,
    IntersectionMethod,
    Line,
    Line2D,
    Plane,
    Point,
    Point2D,
    Sphere,
    SurfaceSurfaceIntersection,
    TrimmedCurve,
    TrimmedCurve2D,
    Vector,
    Vector2D,
)

TAU = 2.0 * math.pi


def _square():
    """The flat square [0, 2] x [0, 2] in z = 0, as a bilinear B-spline."""
    poles = [
        [Point(0.0, 0.0, 0.0), Point(0.0, 2.0, 0.0)],
        [Point(2.0, 0.0, 0.0), Point(2.0, 2.0, 0.0)],
    ]
    return BSplineSurface(1, 1, poles, [0.0, 1.0], [2, 2], [0.0, 1.0], [2, 2], False, False)


def _touching_parabola():
    """A parabola touching the square at (1, 1, 0), at t = 0.5."""
    poles = [Point(0.5, 1.0, 1.0), Point(1.0, 1.0, -1.0), Point(1.5, 1.0, 1.0)]
    return BSplineCurve(2, poles, [0.0, 1.0], [3, 3], False)


def _segment(start, end):
    return BSplineCurve(1, [start, end], [0.0, 1.0], [2, 2], False)


# ------------------------------------------------------------------ method


def test_closed_form_pair_is_exact_and_complete():
    line = Line(Point(-5.0, 0.0, 0.0), Vector.unit_x())
    result = line.intersect(Sphere(Point.origin(), 2.0))
    assert isinstance(result, CurveSurfaceIntersection)
    assert result.method == IntersectionMethod.EXACT
    assert result.is_complete()
    assert result.completeness.status == CompletenessStatus.COMPLETE
    assert result.completeness.reason is None
    assert result.completeness.regions == []
    assert [hit.point.x for hit in result.hits] == pytest.approx([-2.0, 2.0])


def test_bspline_pair_is_numeric():
    curve = _segment(Point(0.5, 0.5, -1.0), Point(0.5, 0.5, 1.0))
    result = curve.intersect(Plane(Point.origin(), Vector.unit_z()))
    assert result.method == IntersectionMethod.NUMERIC
    (hit,) = result.hits
    assert isinstance(hit, CurveSurfaceHit)
    assert hit.curve_parameter == pytest.approx(0.5)
    assert hit.point.z == pytest.approx(0.0, abs=1e-9)
    assert hit.multiplicity == 1


def test_bspline_surfaces_march_and_are_sampled():
    square = _square()
    plane = Plane(Point(1.0, 0.0, 0.0), Vector.unit_x())
    result = square.intersect(plane)
    assert isinstance(result, SurfaceSurfaceIntersection)
    assert result.method == IntersectionMethod.NUMERIC
    assert result.completeness.status == CompletenessStatus.SAMPLED
    assert not result.is_complete()
    assert len(result.curves) == 1
    piece = result.curves[0]
    assert isinstance(piece, IntersectionCurve)
    assert piece.tangent is False
    assert piece.curve.point_at(sum(piece.curve.bounds()) / 2).x == pytest.approx(1.0)


# ------------------------------------------------------------ completeness


def test_tangent_curve_surface_contact_is_incomplete_with_a_region():
    result = _touching_parabola().intersect(_square())
    completeness = result.completeness
    assert isinstance(completeness, Completeness)
    assert completeness.status == CompletenessStatus.INCOMPLETE
    assert not completeness.is_complete()
    assert completeness.reason == IncompleteReason.UNSEPARATED
    (region,) = completeness.regions
    assert isinstance(region, CurveSurfaceRegion)
    t0, t1 = region.curve_range
    assert t0 <= 0.5 <= t1 and t1 - t0 < 1e-2
    assert len(region.u_range) == 2 and len(region.v_range) == 2
    assert region.min_corner.x <= 1.0 <= region.max_corner.x


def test_tangent_curve_curve_contact_is_one_complete_hit():
    # A tangent contact within tolerance is one hit of multiplicity 2 at
    # the closest approach, and the result is complete (ADR 0034).
    parabola = BSplineCurve(
        2,
        [Point(0.0, 1.0, 0.0), Point(2.0, -1.0, 0.0), Point(4.0, 1.0, 0.0)],
        [0.0, 1.0],
        [3, 3],
        False,
    )
    segment = _segment(Point.origin(), Point(4.0, 0.0, 0.0))
    result = parabola.intersect(segment)
    assert isinstance(result, CurveCurveIntersection)
    assert result.completeness.status == CompletenessStatus.COMPLETE
    (hit,) = result.hits
    assert hit.multiplicity == 2
    assert abs(hit.point.x - 2.0) < 1e-3 and abs(hit.point.y) < 1e-7


# -------------------------------------------------------------- operands


def test_results_hold_the_operands_passed():
    a = Circle(Point.origin(), Vector.unit_z(), 1.0)
    b = Plane(Point.origin(), Vector.unit_x())
    result = a.intersect(b)
    assert result.first is a
    assert result.second is b
    surfaces = Sphere(Point.origin(), 2.0).intersect(b)
    assert surfaces.second is b


def test_swapped_curve_surface_order_gives_the_same_hits():
    line = Line(Point(-5.0, 0.0, 0.0), Vector.unit_x())
    sphere = Sphere(Point.origin(), 2.0)
    forward, backward = line.intersect(sphere), sphere.intersect(line)
    assert backward.first is sphere and backward.second is line
    assert backward.hits == forward.hits
    assert backward.hits[0].curve_parameter == pytest.approx(3.0)
    # `curve` and `surface` name the operands by role, in either order.
    assert forward.curve is line and forward.surface is sphere
    assert backward.curve is line and backward.surface is sphere


def test_swapped_curve_curve_order_swaps_the_parameters():
    line = Line(Point(-5.0, 0.0, 0.0), Vector.unit_x())
    circle = Circle(Point.origin(), Vector.unit_z(), 2.0)
    forward, backward = line.intersect(circle), circle.intersect(line)
    assert len(forward.hits) == len(backward.hits) == 2
    for hit in forward.hits:
        assert isinstance(hit, CurveCurveHit)
        match = [h for h in backward.hits if h.point.distance(hit.point) < 1e-9]
        assert len(match) == 1
        assert match[0].first_parameter == pytest.approx(hit.second_parameter)
        assert match[0].second_parameter == pytest.approx(hit.first_parameter)


# ------------------------------------------------------------- trimmed


def test_trimmed_arc_across_the_seam_keeps_both_hits():
    circle = Circle(Point.origin(), Vector.unit_z(), 1.0)
    arc = TrimmedCurve(circle, 1.5 * math.pi, 2.5 * math.pi)
    result = arc.intersect(Plane(Point(0.5, 0.0, 0.0), Vector.unit_x()))
    assert result.first is arc
    assert len(result.hits) == 2
    for hit in result.hits:
        assert hit.point.x == pytest.approx(0.5)
    parameters = [hit.curve_parameter for hit in result.hits]
    for t in parameters:
        assert 1.5 * math.pi <= t <= 2.5 * math.pi
    # Half the circle is outside the arc: a plane there misses it.
    miss = arc.intersect(Plane(Point(-0.5, 0.0, 0.0), Vector.unit_x()))
    assert miss.is_empty()


def test_trimmed_2d_curves_intersect():
    circle = Circle2D(Point2D(0.0, 0.0), 1.0)
    upper = TrimmedCurve2D(circle, 0.0, math.pi)
    result = upper.intersect(Line2D(Point2D(-2.0, 0.5), Vector2D(1.0, 0.0)))
    assert isinstance(result, CurveCurveIntersection2D)
    assert result.method == IntersectionMethod.EXACT
    assert len(result.hits) == 2
    for hit in result.hits:
        assert isinstance(hit, CurveCurveHit2D)
        assert isinstance(hit.point, Point2D)
        assert hit.point.y == pytest.approx(0.5)


# ------------------------------------------------------------- overlaps


def test_curve_lying_on_a_surface_is_an_overlap():
    sphere = Sphere(Point.origin(), 2.0)
    equator = Circle(Point.origin(), Vector.unit_z(), 2.0)
    result = equator.intersect(sphere)
    assert result.hits == []
    assert [overlap.curve_range for overlap in result.overlaps] == [pytest.approx((0.0, TAU))]
    assert not result.is_empty()


def test_coincident_curves_are_an_overlap():
    circle = Circle(Point.origin(), Vector.unit_z(), 1.0)
    result = circle.intersect(Circle(Point.origin(), Vector.unit_z(), 1.0))
    (overlap,) = result.overlaps
    assert isinstance(overlap, CurveCurveOverlap)
    assert overlap.first_range == pytest.approx((0.0, TAU))
    assert overlap.second_range == pytest.approx((0.0, TAU))
    assert overlap.same_direction is True
    assert result.hits == []


def test_coincident_surfaces():
    plane = Plane(Point.origin(), Vector.unit_z())
    result = plane.intersect(Plane(Point.origin(), Vector.unit_z()))
    assert result.is_coincident()
    assert not result.is_empty()
    assert result.curves == []


# ------------------------------------------------------------- is_empty


def test_missing_pairs_are_empty_and_complete():
    sphere = Sphere(Point.origin(), 1.0)
    far = Plane(Point(0.0, 0.0, 5.0), Vector.unit_z())
    for result in (sphere.intersect(far), Line(Point(0.0, 0.0, 5.0), Vector.unit_x()).intersect(sphere)):
        assert result.is_empty()
        assert result.is_complete()


def test_tangent_plane_gives_a_contact_point():
    sphere = Sphere(Point.origin(), 2.0)
    result = Plane(Point(0.0, 0.0, 2.0), Vector.unit_z()).intersect(sphere)
    assert result.curves == []
    (point,) = result.contact_points
    assert point.distance(Point(0.0, 0.0, 2.0)) < 1e-9
    assert not result.is_empty()


def test_surface_surface_curves_are_geomcore_curves():
    result = Plane(Point.origin(), Vector.unit_z()).intersect(Sphere(Point.origin(), 2.0))
    assert result.method == IntersectionMethod.EXACT
    (piece,) = result.curves
    assert isinstance(piece.curve, Circle)
    assert piece.curve.radius() == pytest.approx(2.0)


# ---------------------------------------------------------------- types


def test_every_curve_and_surface_class_accepts_every_other():
    operands = [
        Line(Point(0.0, 0.0, -3.0), Vector.unit_z()),
        Circle(Point.origin(), Vector.unit_z(), 1.0),
        _segment(Point(-2.0, 0.1, 0.1), Point(2.0, 0.1, 0.1)),
        TrimmedCurve.segment(Point(0.0, -2.0, 0.0), Point(0.0, 2.0, 0.0)),
        Plane(Point.origin(), Vector.unit_x()),
        Cylinder(Point.origin(), Vector.unit_y(), 0.5),
        _square(),
    ]
    for a in operands:
        for b in operands:
            result = a.intersect(b)
            assert result.first is a and result.second is b


def test_mixed_dimensions_and_foreign_objects_raise_type_error():
    line2 = Line2D(Point2D(0.0, 0.0), Vector2D(1.0, 0.0))
    line3 = Line(Point.origin(), Vector.unit_x())
    with pytest.raises(TypeError):
        line2.intersect(line3)
    with pytest.raises(TypeError):
        line3.intersect(line2)
    with pytest.raises(TypeError):
        line3.intersect("a string")


def test_removed_apis_are_gone():
    import geomcore

    for name in ("intersect_marching", "intersect_curve_surface", "intersect_curve_curve"):
        assert not hasattr(geomcore, name)
    assert not hasattr(Sphere, "intersect_sphere")
    assert not hasattr(Line, "intersect_plane")


# --------------------------------------------------------------- extrema


def test_curve_curve_extrema_is_an_object():
    arch = BSplineCurve(
        2,
        [Point(0.0, 0.0, 0.0), Point(1.0, 2.0, 0.0), Point(2.0, 0.0, 0.0)],
        [0.0, 1.0],
        [3, 3],
        False,
    )
    rail = _segment(Point(1.0, 0.0, 1.0), Point(1.0, 2.0, 1.0))
    extrema = arch.extrema(rail)
    assert isinstance(extrema, CurveCurveExtrema)
    assert extrema.first is arch and extrema.second is rail
    assert extrema.is_complete()
    assert extrema.completeness.status == CompletenessStatus.COMPLETE
    (minimum,) = extrema.minima
    assert minimum.distance == pytest.approx(1.0)
    assert minimum.first_parameter == pytest.approx(0.5)
    assert 0.0 <= minimum.second_parameter <= 1.0
    assert arch.extrema(other=rail) == extrema


def test_an_extremum_gives_its_two_points_and_the_closest_comes_first():
    # #192: callers evaluated both curves again to draw the closest approach.
    arch = BSplineCurve(
        2,
        [Point(0.0, 0.0, 0.0), Point(1.0, 2.0, 0.0), Point(2.0, 0.0, 0.0)],
        [0.0, 1.0],
        [3, 3],
        False,
    )
    rail = _segment(Point(1.0, 0.0, 1.0), Point(1.0, 2.0, 1.0))
    closest = arch.extrema(rail).closest()
    assert closest.first_point.distance(Point(1.0, 1.0, 0.0)) < 1e-9
    assert closest.second_point.distance(Point(1.0, 1.0, 1.0)) < 1e-9
    assert closest.first_point == arch.point_at(closest.first_parameter)
    assert closest.second_point == rail.point_at(closest.second_parameter)
    assert closest.distance == closest.first_point.distance(closest.second_point)
    assert "first_point=Point(" in repr(closest)
    left = TrimmedCurve(Circle(Point.origin(), Vector.unit_z(), 1.0), 0.2, 2.0)
    right = TrimmedCurve(Circle(Point(3.0, 0.0, 0.0), Vector.unit_z(), 1.0), 2.0, 4.0)
    extrema = left.extrema(right)
    assert extrema.closest() == extrema.minima[0]
    assert [m.distance for m in extrema.minima] == sorted(m.distance for m in extrema.minima)


# ------------------------------------------------------- repr and equality


def test_repr_names_the_class_and_its_fields():
    line = Line(Point(-5.0, 0.0, 0.0), Vector.unit_x())
    result = line.intersect(Sphere(Point.origin(), 2.0))
    text = repr(result)
    assert text.startswith("CurveSurfaceIntersection(")
    assert "IntersectionMethod.EXACT" in text
    assert "CompletenessStatus.COMPLETE" in text
    hit = result.hits[0]
    assert repr(hit).startswith("CurveSurfaceHit(curve_parameter=")
    assert repr(hit.point) in repr(hit)
    assert "multiplicity=1" in repr(hit)
    assert repr(result.completeness) == "Completeness(status=CompletenessStatus.COMPLETE)"

    overlap = Circle(Point.origin(), Vector.unit_z(), 1.0).intersect(
        Circle(Point.origin(), Vector.unit_z(), 1.0)
    ).overlaps[0]
    assert repr(overlap).startswith("CurveCurveOverlap(first_range=(")
    assert "same_direction=True" in repr(overlap)

    region = _touching_parabola().intersect(_square()).completeness.regions[0]
    assert repr(region).startswith("CurveSurfaceRegion(curve_range=(")


def test_results_compare_by_value():
    line = Line(Point(-5.0, 0.0, 0.0), Vector.unit_x())
    sphere = Sphere(Point.origin(), 2.0)
    assert line.intersect(sphere) == line.intersect(sphere)
    assert line.intersect(sphere).hits[0] == line.intersect(sphere).hits[0]
    assert line.intersect(sphere) != line.intersect(Sphere(Point.origin(), 3.0))
    frame = Frame.world()
    assert line.intersect(sphere) != frame


# ------------------------------------------------------- swapped, numeric


def test_swapped_numeric_curve_curve_order_swaps_both_parameters():
    spline = BSplineCurve(
        2,
        [Point(0.0, -1.0, 0.0), Point(1.0, 2.0, 0.0), Point(2.0, -1.0, 0.0)],
        [0.0, 1.0],
        [3, 3],
        False,
    )
    line = Line(Point(-1.0, 0.0, 0.0), Vector.unit_x())
    forward, backward = spline.intersect(line), line.intersect(spline)
    assert forward.method == backward.method == IntersectionMethod.NUMERIC
    assert len(forward.hits) == len(backward.hits) == 2
    for hit in forward.hits:
        match = [h for h in backward.hits if h.point.distance(hit.point) < 1e-9]
        assert len(match) == 1
        assert match[0].first_parameter == pytest.approx(hit.second_parameter)
        assert match[0].second_parameter == pytest.approx(hit.first_parameter)


# ------------------------------------------------------------------- 2D


def test_swapped_2d_order_gives_the_same_points():
    circle = Circle2D(Point2D(0.0, 0.0), 1.0)
    line = Line2D(Point2D(-2.0, 0.5), Vector2D(1.0, 0.0))
    forward, backward = circle.intersect(line), line.intersect(circle)
    assert backward.first is line and backward.second is circle
    assert len(forward.hits) == len(backward.hits) == 2
    for hit in forward.hits:
        assert any(h.point.distance(hit.point) < 1e-9 for h in backward.hits)


def test_coincident_2d_circles_are_an_overlap():
    circle = Circle2D(Point2D(1.0, 2.0), 1.0)
    result = circle.intersect(Circle2D(Point2D(1.0, 2.0), 1.0))
    (overlap,) = result.overlaps
    assert overlap.first_range == pytest.approx((0.0, TAU))
    assert overlap.same_direction is True
    assert result.hits == []


def test_collinear_opposite_2d_lines_overlap_in_opposite_directions():
    line = Line2D(Point2D(0.0, 0.0), Vector2D(1.0, 0.0))
    opposite = Line2D(Point2D(3.0, 0.0), Vector2D(-1.0, 0.0))
    (overlap,) = line.intersect(opposite).overlaps
    assert overlap.first_range == (-math.inf, math.inf)
    assert overlap.same_direction is False


# ---------------------------------------------------- python conventions


def test_enums_are_hashable_and_named():
    assert IntersectionMethod.EXACT.name == "EXACT"
    assert CompletenessStatus.SAMPLED.name == "SAMPLED"
    assert IncompleteReason.UNSEPARATED.name == "UNSEPARATED"
    assert IncompleteReason.UNBOUNDED.name == "UNBOUNDED"
    counts = {IntersectionMethod.EXACT: 1, IntersectionMethod.NUMERIC: 2}
    assert counts[IntersectionMethod.NUMERIC] == 2
    assert len({CompletenessStatus.COMPLETE, CompletenessStatus.COMPLETE}) == 1
    assert hash(IncompleteReason.BUDGET_EXHAUSTED) == hash(IncompleteReason.BUDGET_EXHAUSTED)


def test_empty_results_are_falsy():
    sphere = Sphere(Point.origin(), 1.0)
    assert Line(Point.origin(), Vector.unit_x()).intersect(sphere)
    assert not Line(Point(0.0, 0.0, 5.0), Vector.unit_x()).intersect(sphere)
    assert sphere.intersect(Plane(Point.origin(), Vector.unit_z()))
    assert not sphere.intersect(Plane(Point(0.0, 0.0, 5.0), Vector.unit_z()))
    circle = Circle(Point.origin(), Vector.unit_z(), 1.0)
    assert circle.intersect(Line(Point.origin(), Vector.unit_x()))
    assert not circle.intersect(Line(Point(0.0, 0.0, 5.0), Vector.unit_x()))
    circle_2d = Circle2D(Point2D(0.0, 0.0), 1.0)
    assert circle_2d.intersect(Line2D(Point2D(0.0, 0.0), Vector2D(1.0, 0.0)))
    assert not circle_2d.intersect(Line2D(Point2D(0.0, 5.0), Vector2D(1.0, 0.0)))


def test_extrema_length_is_the_number_of_minima():
    a = _segment(Point.origin(), Point(1.0, 0.0, 0.0))
    b = _segment(Point(0.0, 1.0, 0.0), Point(1.0, 2.0, 0.0))
    extrema = a.extrema(b)
    assert len(extrema) == len(extrema.minima) >= 1
    assert extrema


def test_results_are_sequences_of_their_primary_items():
    # #191: callers wrote `result.hits` and `[h.point for h in result.hits]`.
    sphere = Sphere(Point.origin(), 2.0)
    line = Line(Point(-5.0, 0.0, 0.0), Vector.unit_x())
    hits = line.intersect(sphere)
    assert len(hits) == 2
    assert list(hits) == hits.hits
    assert hits[0] == hits.hits[0] and hits[-1] == hits.hits[1]
    assert hits[:1] == hits.hits[:1]
    assert hits.points == [h.point for h in hits.hits]
    assert hits.points[0].distance(Point(-2.0, 0.0, 0.0)) < 1e-9
    with pytest.raises(IndexError):
        hits[2]
    circles = Circle(Point.origin(), Vector.unit_z(), 1.0).intersect(
        Line(Point(0.0, 0.0, 0.0), Vector.unit_x())
    )
    assert [h.point for h in circles] == circles.points
    planar = Circle2D(Point2D(0.0, 0.0), 1.0).intersect(Line2D(Point2D(0.0, 0.0), Vector2D(1.0, 0.0)))
    assert len(planar) == 2 and list(planar) == planar.hits
    assert planar.points == [h.point for h in planar.hits]
    section = sphere.intersect(Plane(Point.origin(), Vector.unit_z()))
    assert len(section) == 1 and list(section) == section.curves
    assert section[0] == section.curves[0]


def test_a_result_with_only_an_overlap_or_a_contact_is_true_and_empty_to_iterate():
    sphere = Sphere(Point.origin(), 2.0)
    equator = Circle(Point.origin(), Vector.unit_z(), 2.0).intersect(sphere)
    assert equator and len(equator) == 0 and equator.points == []
    touching = Plane(Point(0.0, 0.0, 2.0), Vector.unit_z()).intersect(sphere)
    assert touching and len(touching) == 0


def test_extrema_and_discretizations_are_sequences():
    a = _segment(Point.origin(), Point(1.0, 0.0, 0.0))
    b = _segment(Point(0.0, 1.0, 0.0), Point(1.0, 2.0, 0.0))
    extrema = a.extrema(b)
    assert list(extrema) == extrema.minima
    assert extrema[0] == extrema.minima[0]
    discretization = a.discretize(0.1)
    assert len(discretization) == len(discretization.points)
    assert list(discretization) == discretization.points
    assert discretization[-1] == Point(1.0, 0.0, 0.0)
    planar = Circle2D(Point2D(0.0, 0.0), 1.0)
    pieces = TrimmedCurve2D(planar, 0.0, 1.0).discretize(0.01)
    assert list(pieces) == pieces.points and pieces[1:3] == pieces.points[1:3]
    for points in (discretization, pieces):
        count = len(points)
        assert [points[i] for i in range(-count, count)] == points.points * 2
        for outside in (count, -count - 1):
            with pytest.raises(IndexError):
                points[outside]
        with pytest.raises(TypeError):
            points["0"]


def test_curves_and_surfaces_have_deterministic_reprs():
    circle = Circle(Point(1.0, 0.0, 0.0), Vector.unit_z(), 2.5)
    assert repr(circle) == (
        "Circle(center=Point(1.0, 0.0, 0.0), normal=Vector(0.0, 0.0, 1.0), radius=2.5)"
    )
    assert repr(Sphere(Point.origin(), 3.0)) == "Sphere(center=Point(0.0, 0.0, 0.0), radius=3.0)"
    assert repr(Plane(Point.origin(), Vector.unit_z())) == (
        "Plane(point=Point(0.0, 0.0, 0.0), normal=Vector(0.0, 0.0, 1.0))"
    )
    result = Plane(Point.origin(), Vector.unit_z()).intersect(Sphere(Point.origin(), 3.0))
    assert (
        "Circle(center=Point(0.0, 0.0, 0.0), normal=Vector(0.0, 0.0, 1.0), radius=3.0)"
        in repr(result)
    )
    assert " at 0x" not in repr(result)


# ------------------------------------------------- numeric overlaps, threads


def test_numeric_curve_lying_on_a_surface_is_an_overlap():
    # A straight B-spline lying on the square: one overlap, no string of
    # hits, and the result stays incomplete over it.
    segment = _segment(Point(0.5, 0.5, 0.0), Point(1.5, 1.0, 0.0))
    result = segment.intersect(_square())
    assert result.method == IntersectionMethod.NUMERIC
    assert result.hits == []
    assert [overlap.curve_range for overlap in result.overlaps] == [(0.0, 1.0)]
    assert result.completeness.status == CompletenessStatus.INCOMPLETE
    assert result.completeness.reason == IncompleteReason.UNSEPARATED


def test_a_marched_curve_fitted_farther_off_than_asked_is_reported():
    # A sphere touching a cylinder's B-spline patch inside along a circle:
    # the touching circle interpolates points found only to within the
    # confusion and strays by about 3e-5 (#311). The reason crosses the
    # binding and survives a pickle.
    cylinder = Cylinder(Point(0, 0, 0), Vector(0, 0, 1), 1.0)
    patch = cylinder.to_bspline_patch((0.0, 2.0 * math.pi), (0.0, 2.0))
    sphere = Sphere(Point(0, 0, 1), 1.0)
    result = sphere.intersect(patch)
    assert any(curve.deviation > 1e-7 for curve in result.curves)
    assert result.completeness.status is CompletenessStatus.INCOMPLETE
    assert result.completeness.reason is IncompleteReason.LOOSE_FIT
    assert result.completeness.regions
    restored = pickle.loads(pickle.dumps(result.completeness))
    assert restored.reason is IncompleteReason.LOOSE_FIT
    assert restored == result.completeness


def test_numeric_collinear_curves_are_an_overlap():
    first = _segment(Point(2.0, 0.0, 0.0), Point(4.0, 0.0, 0.0))
    line = Line(Point.origin(), Vector.unit_x())
    for result, (first_range, second_range) in [
        (first.intersect(line), ((0.0, 1.0), (2.0, 4.0))),
        (line.intersect(first), ((2.0, 4.0), (0.0, 1.0))),
    ]:
        assert result.hits == []
        (overlap,) = result.overlaps
        assert overlap.first_range == pytest.approx(first_range, abs=1e-6)
        assert overlap.second_range == pytest.approx(second_range, abs=1e-6)
        assert overlap.same_direction


def test_intersections_run_from_several_threads():
    from concurrent.futures import ThreadPoolExecutor

    square = _square()
    curves = [_touching_parabola(), _segment(Point(0.0, 1.0, -1.0), Point(2.0, 1.0, 1.0))]
    expected = [curve.intersect(square) for curve in curves]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda k: curves[k % 2].intersect(square), range(16)))
    assert results == [expected[k % 2] for k in range(16)]
