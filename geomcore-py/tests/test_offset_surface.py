"""Surface offsets: exact for the elementary surfaces, an `OffsetSurface`
for every other one."""

import math
import pickle

import pytest

from geomcore import (
    BSplineCurve,
    Cone,
    ConstructionError,
    Cylinder,
    ExtrusionSurface,
    Frame,
    OffsetSurface,
    Plane,
    Point,
    Sphere,
    SurfaceIsoError,
    SurfaceOffsetError,
    Torus,
    Transform,
    Vector,
)

_O, _X, _Z = Point.origin(), Vector.unit_x(), Vector.unit_z()


def _moved(surface, distance, u, v):
    normal = surface.normal(u, v)
    return surface.point_at(u, v) + normal * distance


def _extrusion():
    profile = BSplineCurve.interpolate(
        [Point(0.0, 0.0, 0.0), Point(1.0, 0.6, 0.0), Point(2.0, 0.2, 0.0), Point(3.0, 0.9, 0.0)],
        3,
    )
    return ExtrusionSurface(profile, Vector(0.0, 0.2, 1.0))


@pytest.mark.parametrize(
    "surface",
    [
        Plane(_O, Vector(0.0, 0.3, 1.0)),
        Cylinder(_O, _Z, 2.0),
        Cone(_O, _Z, 0.4, 1.5),
        Sphere(Point(0.5, 0.0, 0.0), 2.0),
        Torus(_O, _Z, 5.0, 1.5),
    ],
)
@pytest.mark.parametrize("distance", [0.5, -0.75])
def test_an_elementary_surface_offsets_to_its_own_class(surface, distance):
    for oriented in (surface, surface.reversed_u()):
        offset = oriented.offset(distance)
        assert type(offset) is type(surface)
        for u, v in [(0.3, 0.4), (2.0, 0.9), (4.0, 0.1)]:
            expected = _moved(oriented, distance, u, v)
            assert offset.point_at(u, v).distance(expected) <= 1e-12


def test_a_radius_reaching_zero_is_refused():
    with pytest.raises(SurfaceOffsetError):
        Cylinder(_O, _Z, 2.0).offset(-2.0)
    with pytest.raises(SurfaceOffsetError):
        Sphere(_O, 1.0).offset(math.nan)
    assert Cylinder(_O, _Z, 2.0).reversed_u().offset(1.5).radius() == pytest.approx(0.5)


def test_a_cone_offset_past_its_reference_circle_keeps_its_points():
    cone = Cone(_O, _Z, 0.4, 1.0)
    offset = cone.offset(-2.0)
    assert offset.reference_radius() >= 0.0
    for u, v in [(0.5, 1.0), (3.0, 2.5)]:
        assert offset.point_at(u, v).distance(_moved(cone, -2.0, u, v)) <= 1e-12


def test_any_other_surface_offsets_to_an_offset_surface():
    basis = _extrusion()
    offset = basis.offset(0.25)
    assert isinstance(offset, OffsetSurface)
    assert offset.distance() == 0.25
    assert offset.basis() == basis
    assert offset.u_bounds() == basis.u_bounds()
    for u, v in [(0.1, 0.0), (0.5, 1.2), (0.9, -2.0)]:
        assert offset.point_at(u, v).distance(_moved(basis, 0.25, u, v)) <= 1e-12
    again = offset.offset(-0.75)
    assert again.distance() == pytest.approx(-0.5)
    assert again.basis() == basis


def test_an_offset_surface_projects_through_its_basis():
    offset = OffsetSurface(_extrusion(), 0.2)
    point = offset.point_at(0.4, 0.7)
    projection = offset.project_point(point)
    assert projection.distance <= 1e-9
    assert projection.u == pytest.approx(0.4, abs=1e-9)
    assert projection.v == pytest.approx(0.7, abs=1e-9)


def test_a_projection_past_a_fold_is_nan():
    folded = OffsetSurface(Sphere(_O, 1.0).to_bspline(), -1.5)
    projection = folded.project_point(Point(3.0, 0.2, 0.1))
    assert math.isnan(projection.distance)


def test_offset_surface_construction_derivatives_and_iso_curves():
    with pytest.raises(ConstructionError):
        OffsetSurface(_extrusion(), math.inf)
    offset = OffsetSurface(_extrusion(), 0.3)
    point, (su, sv), _ = offset.second_derivatives(0.5, 0.5)
    assert point.distance(offset.point_at(0.5, 0.5)) == 0.0
    step = 1e-6
    difference = (offset.point_at(0.5 + step, 0.5) - offset.point_at(0.5 - step, 0.5)) * (
        0.5 / step
    )
    assert (difference - su).magnitude() <= 1e-6 * max(1.0, su.magnitude())
    with pytest.raises(SurfaceIsoError):
        offset.u_iso(0.5)


def test_offset_surface_transforms_pickles_and_reprs():
    offset = OffsetSurface(_extrusion(), 0.3)
    restored = pickle.loads(pickle.dumps(offset))
    assert restored == offset
    assert "OffsetSurface(" in repr(offset)
    mirrored = offset.transformed(Transform.mirror_plane(Frame.from_z(_O, _X)))
    assert mirrored.distance() == pytest.approx(-0.3)
    scaled = offset.transformed(Transform.scaling(_O, 2.0))
    assert scaled.distance() == pytest.approx(0.6)


def test_offset_surface_intersects_numerically():
    offset = OffsetSurface(_extrusion(), 0.3)
    result = offset.intersect(Plane(Point(0.0, 0.0, 0.5), _Z))
    assert len(result.curves) >= 1
