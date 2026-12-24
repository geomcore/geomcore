"""Defects a review of the bindings found: pieces that lost their bounds when
pickled, orders that ran out of memory, and empty or misnamed arguments."""

import copy
import pickle

import numpy
import pytest

from geomcore import (
    Axis,
    BezierCurve,
    BezierCurve2D,
    BezierSurface,
    BSplineCurve,
    BSplineSurface,
    Circle,
    Circle2D,
    Cylinder,
    ExtrusionSurface,
    Plane,
    Point,
    Point2D,
    TrimmedCurve,
    Vector,
)

ORIGIN = Point.origin()
Z = Vector.unit_z()


def pieces():
    curve = BezierCurve(2, [Point(0, 0, 0), Point(1, 2, 0), Point(2, 0, 1)])
    rational = BezierCurve.new_rational(2, curve.poles(), [1.0, 2.0, 1.0])
    curve_2d = BezierCurve2D(2, [Point2D(0, 0), Point2D(1, 2), Point2D(2, 0)])
    surface = BezierSurface(1, 1, [[Point(0, 0, 0), Point(0, 1, 0)], [Point(1, 0, 0), Point(1, 1, 1)]])
    return [
        curve.split_at(0.25)[1],
        rational.split_at(0.25)[1],
        curve_2d.split_at(0.25)[1],
        surface.split_u_at(0.25)[1],
        surface.split_v_at(0.25)[0],
    ]


@pytest.mark.parametrize("piece", pieces())
def test_a_bezier_piece_keeps_its_bounds_through_a_copy(piece):
    # #602: the bounds came back as [0, 1], so every point moved.
    for copied in (pickle.loads(pickle.dumps(piece)), copy.copy(piece), copy.deepcopy(piece)):
        assert copied == piece
    assert "from_bspline" in repr(piece)
    if isinstance(piece, BezierCurve):
        trimmed = TrimmedCurve(piece, 0.5, 0.75)
        assert pickle.loads(pickle.dumps(trimmed)) == trimmed


def test_an_order_too_high_raises_and_a_vanished_one_is_zero():
    # #603: either ended the interpreter, out of memory.
    grid = [[Point(i, j, i * j) for j in range(3)] for i in range(3)]
    plain = BSplineSurface(2, 2, grid, [0.0, 1.0], [3, 3], [0.0, 1.0], [3, 3], False, False)
    assert plain.derivative(0.3, 0.3, 500, 500) == Vector(0, 0, 0)
    with pytest.raises(ValueError, match="<= 1000"):
        plain.derivative(0.3, 0.3, 0, 2**31)
    weights = numpy.array([[1.0, 2.0, 1.0]] * 3)
    rational = BezierSurface.new_rational(2, 2, grid, weights)
    rational.derivative(0.3, 0.3, 30, 30)
    with pytest.raises(ValueError, match="<= 1000"):
        rational.derivative(0.3, 0.3, 30000, 30000)
    with pytest.raises(ValueError, match="<= 1000"):
        Circle(ORIGIN, Z, 1.0).to_bspline().derivative(1.0, 2**32 - 1)


def test_constructions_that_panicked():
    # #601, #604: `except Exception` misses a panic.
    ExtrusionSurface(Circle(ORIGIN, Z, 2.0), Vector(0.955336, 0.29552, 1e-6))
    with pytest.raises(ValueError):
        Axis(ORIGIN, Vector(0, 0, 1e200))
    with pytest.raises(ValueError):
        Plane.from_coefficients(1e155, 0, 0, 1)


def test_no_parameters_give_no_points():
    cylinder = Cylinder(ORIGIN, Z, 1.0)
    for empty in ([], numpy.empty((0, 2))):
        assert cylinder.points_at_array(empty).shape == (0, 3)
        assert cylinder.normals_array(empty).shape == (0, 3)


def test_minimum_distance_names_itself_and_the_way_to_a_point():
    cylinder = Cylinder(ORIGIN, Z, 1.0)
    for shape, point in (
        (cylinder, ORIGIN),
        (Circle(ORIGIN, Z, 1.0), ORIGIN),
        (Circle2D(Point2D(0, 0), 1.0), Point2D(0, 0)),
    ):
        with pytest.raises(TypeError, match="^minimum_distance .*project_point"):
            shape.minimum_distance(point)


def test_fits_let_other_threads_run():
    # #605: the interpreter lock was held for the whole fit.
    import threading
    import time

    angles = numpy.linspace(0.0, 40.0, 50_000)
    points = numpy.column_stack([numpy.cos(angles), numpy.sin(angles), 0.01 * angles])
    points += numpy.random.default_rng(605).normal(scale=1e-3, size=points.shape)
    longest, done = 0.0, threading.Event()

    def beat():
        nonlocal longest
        last = time.perf_counter()
        while not done.is_set():
            time.sleep(0.0005)
            now = time.perf_counter()
            longest, last = max(longest, now - last), now

    thread = threading.Thread(target=beat)
    thread.start()
    start = time.perf_counter()
    BSplineCurve.approximate_within(points, 3, 1e-3)
    taken = time.perf_counter() - start
    done.set()
    thread.join()
    assert longest < 0.5 * taken
