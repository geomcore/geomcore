//! Two bounded faces always have a closest pair, and the distance search
//! reports one as close as any it started from. Each pair of faces here
//! meets; the search used to stop short of the contact and report a minimum
//! elsewhere, or none.

use geomcore::{
    Cylinder, ParametricSurface, Plane, Point, Sphere, Tolerance, TrimmedSurface, Vector,
    surface_surface_extrema,
};

const TOL: Tolerance = Tolerance::DEFAULT;

fn assert_meet<A: ParametricSurface, B: ParametricSurface>(first: &A, second: &B) {
    for closest in [
        surface_surface_extrema(first, second, TOL)
            .closest()
            .copied(),
        surface_surface_extrema(second, first, TOL)
            .closest()
            .copied(),
    ] {
        let closest = closest.expect("two bounded faces have a closest pair");
        assert!(closest.distance <= TOL.confusion, "{closest:?}");
    }
}

fn sphere(center: [f64; 3], radius: f64, longitude: (f64, f64)) -> TrimmedSurface<Sphere> {
    let [x, y, z] = center;
    let sphere = Sphere::new(Point::new(x, y, z), radius).unwrap();
    TrimmedSurface::new(sphere, longitude, (-0.5, 1.2)).unwrap()
}

fn cylinder(
    center: [f64; 3],
    axis: [f64; 3],
    radius: f64,
    angle: (f64, f64),
) -> TrimmedSurface<Cylinder> {
    let ([x, y, z], [i, j, k]) = (center, axis);
    let cylinder = Cylinder::new(Point::new(x, y, z), Vector::new(i, j, k), radius).unwrap();
    TrimmedSurface::new(cylinder, angle, (0.0, 4.0)).unwrap()
}

fn plane(point: [f64; 3], normal: [f64; 3]) -> TrimmedSurface<Plane> {
    let ([x, y, z], [i, j, k]) = (point, normal);
    let plane = Plane::new(Point::new(x, y, z), Vector::new(i, j, k)).unwrap();
    TrimmedSurface::new(plane, (-3.0, 2.0), (-1.0, 3.0)).unwrap()
}

#[test]
fn test_a_sphere_patch_meets_a_cylinder_patch_next_to_its_border() {
    assert_meet(
        &sphere(
            [3.8150964, -3.585201, -0.0368423],
            3.1259421,
            (0.2256915, 3.5830973),
        ),
        &cylinder(
            [-1.267226, -1.6926415, 5.0899671],
            [
                0.14514259684317396,
                -0.38372079165413997,
                -0.9119714801647801,
            ],
            3.7882585,
            (0.3459467, 3.9485875),
        ),
    );
    assert_meet(
        &sphere(
            [-5.8617022, -1.2072975, -0.5572187],
            3.9595365,
            (0.1128769, 3.4505627),
        ),
        &cylinder(
            [-6.6896439, 3.6752125, -1.5460919],
            [
                -0.40597240122071027,
                -0.2734212008221447,
                -0.8720248026220739,
            ],
            2.950024,
            (0.205456, 3.3455125),
        ),
    );
}

#[test]
fn test_a_sphere_patch_meets_a_plane_patch_next_to_its_border() {
    assert_meet(
        &sphere(
            [7.8763576, 2.1703572, 6.9343575],
            1.5890587,
            (0.0639034, 2.4785255),
        ),
        &plane(
            [4.9741621, 2.2217099, 6.7185906],
            [-0.074044700511864, -0.35025230242126093, 0.9337241064547461],
        ),
    );
    assert_meet(
        &plane(
            [0.6168114, -1.3438513, 4.1930642],
            [
                0.5479543861452145,
                -0.8303323790054113,
                -0.10145999743462862,
            ],
        ),
        &sphere(
            [0.1437863, -1.6664365, -0.4968905],
            2.9030103,
            (0.14662, 3.0917906),
        ),
    );
}

#[test]
fn test_two_cylinder_patches_meet_next_to_a_border() {
    assert_meet(
        &cylinder(
            [-0.7753149, 5.6517108, -1.6613246],
            [
                -0.1329942041483094,
                -0.8809321274777314,
                -0.45417081416633953,
            ],
            2.1013092,
            (0.4598364, 4.557889),
        ),
        &cylinder(
            [3.0876623, 3.143322, -3.5469389],
            [-0.7630524938041741, 0.6385602948150245, 0.09995819918836042],
            3.337904,
            (0.7475764, 4.7573377),
        ),
    );
}
