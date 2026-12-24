"""Projection objects: `project_point`, `project_points` and `extrema`."""

import math
import pickle

import pytest

from geomcore import (
    BSplineCurve,
    BSplineSurface,
    Circle,
    Circle2D,
    CurveProjection,
    CurveProjection2D,
    Cylinder,
    Line2D,
    Plane,
    Point,
    Point2D,
    Sphere,
    SurfaceProjection,
    Tolerance,
    TrimmedCurve,
    TrimmedCurve2D,
    Vector,
    Vector2D,
)


def _assert_points_close(a, b):
    assert a.x == pytest.approx(b.x)
    assert a.y == pytest.approx(b.y)
    if hasattr(a, "z"):
        assert a.z == pytest.approx(b.z)


def test_curve_projection():
    circle = Circle(Point.origin(), Vector.unit_z(), 2.0)
    query = Point(3.0, 0.0, 1.0)
    projection = circle.project_point(query)
    assert isinstance(projection, CurveProjection)
    _assert_points_close(projection.point, circle.point_at(projection.parameter))
    assert projection.distance == pytest.approx(2.0**0.5)
    assert projection.target is circle
    assert projection.query_point == query


def test_curve_projection_2d():
    line = Line2D(Point2D.origin(), Vector2D(1.0, 0.0))
    query = Point2D(2.0, 1.0)
    projection = line.project_point(query)
    assert isinstance(projection, CurveProjection2D)
    assert projection.parameter == pytest.approx(2.0)
    _assert_points_close(projection.point, line.point_at(projection.parameter))
    assert projection.distance == pytest.approx(1.0)
    assert projection.target is line
    assert projection.query_point == query


def test_circle_projection_2d():
    circle = Circle2D(Point2D.origin(), 2.0)
    query = Point2D(0.0, 3.0)
    projection = circle.project_point(query)
    assert isinstance(projection, CurveProjection2D)
    assert projection.parameter == pytest.approx(math.pi / 2)
    _assert_points_close(projection.point, Point2D(0.0, 2.0))
    assert projection.distance == pytest.approx(1.0)
    assert projection.target is circle
    assert projection.query_point == query


def test_project_points_on_2d_curves():
    queries = [Point2D(3.0, 0.0), Point2D(0.0, -1.0)]
    line = Line2D(Point2D.origin(), Vector2D(1.0, 0.0))
    circle = Circle2D(Point2D.origin(), 2.0)
    arc = TrimmedCurve2D(circle, 0.0, math.pi / 2)
    for curve in [line, circle, arc]:
        projections = curve.project_points(queries)
        assert [type(p) for p in projections] == [CurveProjection2D] * 2
        for projection, query in zip(projections, queries):
            assert projection == curve.project_point(query)
            assert projection.target is curve
            assert projection.query_point == query
            _assert_points_close(projection.point, curve.point_at(projection.parameter))
    # The arc ends at angle 0: the point below the circle projects there.
    assert arc.project_point(Point2D(0.0, -1.0)).parameter == 0.0


def test_extrema_on_2d_curves():
    circle = Circle2D(Point2D.origin(), 2.0)
    extrema = circle.extrema(Point2D(1.0, 0.0))
    assert [type(e) for e in extrema] == [CurveProjection2D] * len(extrema)
    assert extrema[0].distance == pytest.approx(1.0)
    assert all(e.target is circle for e in extrema)


def test_surface_projection():
    sphere = Sphere(Point.origin(), 2.0)
    query = Point(0.0, 0.0, 5.0)
    projection = sphere.project_point(query)
    assert isinstance(projection, SurfaceProjection)
    _assert_points_close(projection.point, sphere.point_at(projection.u, projection.v))
    assert projection.distance == pytest.approx(3.0)
    assert projection.target is sphere
    assert projection.query_point == query


def test_bspline_curve_projection():
    curve = BSplineCurve(
        1, [Point(0.0, 0.0, 0.0), Point(2.0, 0.0, 0.0)], [0.0, 1.0], [2, 2], False
    )
    projection = curve.project_point(Point(1.0, 1.0, 0.0))
    _assert_points_close(projection.point, curve.point_at(projection.parameter))
    assert projection.target is curve
    extrema = curve.extrema(Point(1.0, 1.0, 0.0))
    assert all(isinstance(e, CurveProjection) for e in extrema)
    assert all(e.target is curve for e in extrema)


def test_bspline_surface_projection():
    surface = BSplineSurface(
        1,
        1,
        [
            [Point(0.0, 0.0, 0.0), Point(0.0, 2.0, 0.0)],
            [Point(2.0, 0.0, 0.0), Point(2.0, 2.0, 0.0)],
        ],
        [0.0, 1.0],
        [2, 2],
        [0.0, 1.0],
        [2, 2],
        False,
        False,
    )
    projection = surface.project_point(Point(1.0, 1.0, 1.0))
    _assert_points_close(projection.point, surface.point_at(projection.u, projection.v))
    assert projection.target is surface
    extrema = surface.extrema(Point(1.0, 1.0, 1.0))
    assert all(isinstance(e, SurfaceProjection) and e.target is surface for e in extrema)


def test_trimmed_curve_extrema_hold_the_trimmed_curve():
    circle = Circle(Point.origin(), Vector.unit_z(), 1.0)
    arc = TrimmedCurve(circle, 0.0, 1.0)
    extrema = arc.extrema(Point(3.0, 0.0, 0.0))
    assert extrema
    assert all(e.target is arc for e in extrema)


def test_project_points_returns_a_list_of_projection_objects():
    plane = Plane(Point.origin(), Vector.unit_z())
    queries = [Point(1.0, 2.0, 3.0), Point(0.0, 0.0, 2.0)]
    projections = plane.project_points(queries)
    assert isinstance(projections, list)
    assert [type(p) for p in projections] == [SurfaceProjection] * 2
    for projection, query in zip(projections, queries):
        assert projection.target is plane
        assert projection.query_point == query
        assert projection == plane.project_point(query)

    circle = Circle(Point.origin(), Vector.unit_z(), 2.0)
    assert [type(p) for p in circle.project_points(queries)] == [CurveProjection] * 2


def test_equality_and_repr():
    circle = Circle(Point.origin(), Vector.unit_z(), 2.0)
    query = Point(3.0, 0.0, 0.0)
    projection = circle.project_point(query)
    assert projection == circle.project_point(query)
    assert projection != circle.project_point(Point(0.0, 4.0, 0.0))
    assert repr(projection) == (
        "CurveProjection(target=Circle, query_point=Point(3.0, 0.0, 0.0), "
        "parameter=0.0, point=Point(2.0, 0.0, 0.0), distance=1.0)"
    )
    assert repr(projection) == repr(circle.project_point(query))


def test_a_distance_within_confusion_snaps_to_zero():
    cylinder = Cylinder(Point(0, 0, 0), Vector(0, 0, 1), 1.0)
    assert cylinder.project_point(Point(1 + 1e-8, 0, 0)).distance == 0.0
    assert cylinder.project_point(Point(1 + 2e-7, 0, 0)).distance > 1e-7
    fine = Tolerance(confusion=1e-12)
    assert cylinder.project_point(Point(1 + 1e-8, 0, 0), fine).distance > 0.0


def test_extrema_from_a_curve_is_the_curve_pair_operation():
    import geomcore
    from geomcore import CurveCurveExtrema, Point2D

    line = Line2D(Point2D(0, 0), Vector2D(1, 0))
    segment = TrimmedCurve.segment(Point(-1.0, 3.0, 0.0), Point(1.0, 3.0, 0.0))
    circle = Circle(Point.origin(), Vector.unit_z(), 2.0)
    extrema = circle.extrema(segment)
    assert isinstance(extrema, CurveCurveExtrema)
    assert extrema.first is circle and extrema.second is segment
    assert extrema.minima[0].distance == pytest.approx(1.0)
    with pytest.warns(DeprecationWarning, match="first.extrema"):
        old = geomcore.curve_curve_extrema(circle, segment)  # type: ignore[deprecated]
    assert old.minima == extrema.minima
    with pytest.raises(TypeError, match="a Point, a 3D curve or a surface, not a 2D curve"):
        circle.extrema(line)  # type: ignore[call-overload]
    assert [type(e) for e in circle.extrema(Point(3, 0, 0))] == [CurveProjection]


def test_signed_distance_tells_the_side_of_the_surface():
    # #254: metrology needs to know whether material is in excess or missing.
    sphere = Sphere(Point.origin(), 2.0)
    assert sphere.project_point(Point(3.0, 0.0, 0.0)).signed_distance == 1.0
    assert sphere.project_point(Point(1.0, 0.0, 0.0)).signed_distance == -1.0
    assert sphere.project_point(Point(0.0, 0.0, 2.0)).signed_distance == 0.0
    # The sign follows the surface's orientation.
    assert sphere.reversed_u().project_point(Point(3.0, 0.0, 0.0)).signed_distance == -1.0
    plane = Plane(Point.origin(), Vector.unit_z())
    (below,) = plane.project_points([Point(0.5, 0.5, -3.0)])
    assert below.signed_distance == -3.0
    # Beside a trimmed surface, in its tangent plane, there is no side.
    square = plane.trimmed((0.0, 1.0), (0.0, 1.0))
    assert square.project_point(Point(2.0, 0.5, 0.0)).signed_distance is None
    assert square.project_point(Point(0.5, 0.5, 4.0)).signed_distance == 4.0
    cylinder = Cylinder(Point.origin(), Vector.unit_z(), 1.0)
    bspline = cylinder.to_bspline_patch((0.0, math.pi), (0.0, 1.0))
    assert bspline.project_point(Point(0.0, 0.5, 0.5)).signed_distance == pytest.approx(-0.5)


def test_signed_distance_reads_the_side_with_the_projection_tolerance():
    fine = Tolerance(confusion=1e-10)
    plane = Plane(Point.origin(), Vector.unit_z())
    above = Point(0.5, 0.5, 1e-8)
    projection = plane.project_point(above, fine)
    assert projection.signed_distance == projection.distance == 1e-8
    assert plane.project_points([above], fine) == [projection]
    assert pickle.loads(pickle.dumps(projection)).signed_distance == 1e-8
