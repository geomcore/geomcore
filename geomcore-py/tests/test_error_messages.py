"""Error messages name the cause and the next step (#335): one test per
message the UX study found naming the wrong cause or stopping short."""

import re

import numpy
import pytest

from geomcore import (
    BSplineCurve,
    BSplineSurface,
    Circle,
    Circle2D,
    Cone,
    Ellipse,
    Line,
    Plane,
    Point,
    Point2D,
    PointParametrization,
    Sphere,
    Transform,
    TrimmedCurve,
    Vector,
)

ORIGIN = Point.origin()
Z = Vector.unit_z()
FOUR_POINTS = [Point(0, 0, 0), Point(1, 1, 0), Point(2, 0, 0), Point(3, 1, 0)]


def raises(exception, text):
    return pytest.raises(exception, match=re.escape(text))


def test_an_x_direction_along_the_normal_is_named():
    with raises(ValueError, "x direction is parallel to the normal"):
        Ellipse(ORIGIN, Z, Z, 3.0, 2.0)


def test_two_dimensional_extrema_say_what_they_take():
    circle = Circle2D(Point2D.origin(), 1.0)
    with raises(
        TypeError,
        "extrema of a 2D curve takes a Point2D, a sequence of 2 numbers or a 2D curve, "
        "not Line; a 2D curve has no extrema with a 3D curve",
    ):
        circle.extrema(Line(ORIGIN, Z))  # type: ignore[call-overload]
    with raises(
        TypeError,
        "minimum_distance of a 2D curve takes a 2D curve (project_point takes a Point2D), not str",
    ):
        circle.minimum_distance("circle")  # type: ignore[arg-type]


def test_a_cone_half_angle_gives_its_unit_and_range():
    message = "half-angle must be in radians, with 0 < |half-angle| < pi/2"
    with raises(ValueError, message):
        Cone(ORIGIN, Z, 45.0, 1.0)
    with raises(ValueError, message):
        Cone.from_apex(ORIGIN, Z, 30.0)


def test_an_empty_trimmed_range_uses_the_parameter_names():
    with raises(ValueError, "the start parameter is not less than the end parameter"):
        TrimmedCurve(Circle(ORIGIN, Z, 1.0), 2.0, 1.0)


def test_a_split_outside_the_bounds_gives_the_bounds():
    spline = BSplineCurve.interpolate(FOUR_POINTS, 3)
    with raises(ValueError, "a parameter is outside the bounds: the bounds are [0.0, 1.0]"):
        spline.split_at(5.0)
    with raises(ValueError, "the bounds are [0.0, 1.0]"):
        spline.extract(0.5, 5.0)


def test_interpolation_counts_the_points_a_degree_needs():
    with raises(ValueError, "degree 3 needs at least 4 points, got 2"):
        BSplineCurve.interpolate([Point(0, 0, 0), Point(1, 0, 0)], 3)


def test_an_unknown_parametrization_lists_the_valid_ones():
    with raises(
        ValueError,
        "'uniform' is not a valid PointParametrization; "
        "use a member or one of 'chordal', 'centripetal'",
    ):
        BSplineCurve.interpolate(FOUR_POINTS, 3, "uniform")
    assert PointParametrization("chordal") is PointParametrization.CHORDAL


def test_a_clamped_uniform_spline_counts_the_poles_a_degree_needs():
    with raises(ValueError, "degree 3 needs at least 4 poles, got 3"):
        BSplineCurve.clamped_uniform(3, FOUR_POINTS[:3])


def test_normalized_warns_that_it_may_give_none():
    assert Vector.zero().normalized() is None
    assert "check the result" in (Vector.normalized.__doc__ or "")
    with pytest.raises(TypeError):
        Line(ORIGIN, Vector.zero().normalized())


def test_a_curve_off_the_surface_names_its_largest_distance():
    # The segment climbs from the plane to 0.995 above it; the refusal
    # names that, not the first sample past half the deviation.
    segment = TrimmedCurve(Line(ORIGIN, Vector(1.0, 0.0, 0.1)), 0.0, 10.0)
    with pytest.raises(ValueError, match=r"the curve is 0\.995\d* from the surface"):
        Plane(ORIGIN, Z).curve_3d_to_uv_within(segment, 0.2)


def test_a_grid_shape_names_two_free_axes():
    with raises(ValueError, "points must have shape (N, M, 3), not (4, 4)"):
        BSplineSurface.approximate(numpy.zeros((4, 4)), 3, 3, 4, 4)


def test_a_scalar_method_given_many_names_its_array_twin():
    # #323: numpy's own "only 0-dimensional arrays can be converted" message
    # named neither the cause nor the method that takes many at once.
    sphere = Sphere(ORIGIN, 2.0)
    with raises(TypeError, "takes one number, not an array of shape (3,): `normals_array`"):
        sphere.normal(numpy.zeros(3), 0.0)
    with raises(TypeError, "takes one number, not a list of 2: `points_at_array`"):
        Circle(ORIGIN, Z, 1.0).point_at([0.0, 1.0])
    with raises(TypeError, "takes one point, not a list of 2: `project_points_array`"):
        sphere.project_point([ORIGIN, ORIGIN])
    with raises(TypeError, "takes one point, not an array of shape (5, 3): `apply_points`"):
        Transform.identity().apply_point(numpy.zeros((5, 3)))


def test_a_scalar_method_with_no_array_twin_says_to_call_it_for_each():
    with raises(TypeError, "takes one number, not a list of 2: call it once for each"):
        Sphere(ORIGIN, 2.0).curvatures([0.0, 1.0], 0.0)


def test_a_wrong_scalar_keeps_its_own_message():
    with raises(TypeError, "must be real number, not str"):
        Sphere(ORIGIN, 2.0).normal("a", 0.0)
