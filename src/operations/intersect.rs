//! Intersections of curves and surfaces, by method (ADR 0011): the routed
//! [`Intersect`] in `routing`, the typed exact [`IntersectExact`] and its
//! solvers in `exact`, the numeric searches in `numeric`, and the results
//! in `results`. The user-facing overview is in the crate documentation.

mod exact;
pub(crate) mod implicit;
pub(crate) mod numeric;
pub(crate) mod one_contact;
mod results;
pub(crate) mod routing;
pub use exact::IntersectExact;
pub(crate) use exact::conic::{
    Conic, ConicShape, ImplicitConic, PlacedConic, intersect_circle_torus,
    intersect_circle_torus_in, intersect_conic_conic, intersect_conic_quadric,
    intersect_conic_quadric_in,
};
pub use exact::conic_2d::Conic2DIntersection;
pub use exact::curve_curve::{
    CircleCircle2DIntersection, CircleCircleIntersection, ConicConicIntersection,
    LineCircle2DIntersection, LineCircleIntersection, LineConicHit, LineConicIntersection,
    LineLine2DIntersection, LineLineIntersection,
};
pub use exact::curve_surface::{
    CircleSurfaceIntersection, ConicSurfaceHit, ConicSurfaceIntersection, LinePlaneIntersection,
    LineQuadricIntersection, LineTorusHit, LineTorusIntersection,
};
pub use exact::quartic::{OcticCurve, QuarticBranch, QuarticCurve};
pub use exact::surface_surface::{
    CommonSphereConics, ConeConeIntersection, ConeCylinderIntersection, CrossingCircles,
    CylinderCylinderIntersection, LatitudeRing, PlaneConeIntersection, PlaneCylinderIntersection,
    PlanePlaneIntersection, PlaneSphereIntersection, SharedGenerator, SharedGenerators,
    SphereConeIntersection, SphereCylinderIntersection, SphereSphereIntersection,
    TorusConeIntersection, TorusCylinderIntersection, TorusPlaneIntersection,
    TorusSphereIntersection, TorusTorusIntersection,
};
pub use numeric::curve_curve::intersect_curve_curve;
pub use numeric::curve_surface::intersect_curve_surface;
pub use results::CurveCurveRegion;
pub use results::CurveSurfaceRegion;
pub use results::completeness::{Completeness, IncompleteReason};
pub(crate) use results::curve_surface_multiplicity;
pub use results::{
    CurveCurveHit, CurveCurveHit2D, CurveCurveIntersection, CurveCurveIntersection2D,
    CurveCurveOverlap, CurveSurfaceHit, CurveSurfaceIntersection, CurveSurfaceOverlap,
    GenericCurveCurveHit, GenericCurveCurveIntersection, IntersectionCurve, IntersectionMethod,
    SurfaceSurfaceIntersection, SurfaceSurfaceRegion,
};
pub use routing::Intersect;
