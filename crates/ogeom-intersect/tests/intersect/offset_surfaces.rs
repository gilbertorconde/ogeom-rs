//! Offset surfaces in the intersector: an offset of an analytic surface
//! meets another surface in the closed form that surface would, and a
//! curve drawn on an offset of a free-form surface is crossed where it
//! crosses, or refused by name where it carries no second derivative.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineSurface, Curve, CurveOnSurface, CylinderSurface, LineCurve, OffsetSurface,
    PlanarCurve, PlaneSurface, Surface as _, SurfaceGeometry,
};
use ogeom_intersect::{
    CurveCurveOptions, IntersectOptions, SurfaceIntersection, intersect_curves, intersect_surfaces,
};
use ogeom_math::{
    Axis, ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2, Vector,
    Weighted,
};

const T: Tolerances = Tolerances::millimetres();

fn offset(basis: SurfaceGeometry, d: f64) -> SurfaceGeometry {
    SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, d).unwrap()))
}

#[test]
fn an_offset_drum_meets_a_plane_through_its_axis_in_exact_rulings() {
    // The offset by 1 of the drum of radius 5 is the drum of radius 6: the
    // plane through its axis at angle 0.75 meets it in the two rulings at
    // angles 0.75 and 0.75 plus a half turn, exactly, each with its
    // chart's own straight image.
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (-50.0, 50.0))
            .unwrap()
            .into();
    let surface = offset(drum, 1.0);
    let turn: f64 = 0.75;
    let normal = Direction::new(Vector::new(-turn.sin(), turn.cos(), 0.0), T).unwrap();
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::through(Point::ORIGIN, normal)).into();
    for (a, b, on_offset_first) in [(&surface, &plane, true), (&plane, &surface, false)] {
        let SurfaceIntersection::Along(sections) =
            intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap()
        else {
            panic!("the drum and the plane meet along its rulings")
        };
        assert_eq!(sections.len(), 2);
        for section in &sections {
            assert!(section.exact, "a closed form");
            assert!(section.tolerance == 0.0);
            let on = if on_offset_first {
                &section.on_a
            } else {
                &section.on_b
            };
            let on = on
                .as_ref()
                .expect("the ruling's image on the offset's chart");
            let (lo, hi) = ogeom_geom::Curve3d::domain(&section.curve);
            for t in [lo, f64::midpoint(lo, hi), hi] {
                let p = ogeom_geom::Curve3d::point_at(&section.curve, t, T).unwrap();
                assert!((p.x.hypot(p.y) - 6.0).abs() < 1e-12, "{p:?}");
                let at = ogeom_geom::Curve2d::point_at(on, t, T).unwrap();
                let lifted = surface.point_at(at.x, at.y, T).unwrap();
                assert!(lifted.distance(p) < 1e-12);
            }
        }
    }
}

/// A quarter of a drum of `radius` about the world `z` axis from height 0
/// to 3, as a rational patch: the quadratic arc in `u`, a line in `v`.
fn quarter_drum(radius: f64) -> SurfaceGeometry {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [(1.0, 0.0, 1.0), (1.0, 1.0, half), (0.0, 1.0, 1.0)];
    let mut poles = Vec::new();
    for (x, y, w) in arc {
        for z in [0.0, 3.0] {
            poles.push(Weighted::new(Point::new(x * radius, y * radius, z), w, T).unwrap());
        }
    }
    let grid = ControlGrid::new(poles, 3, 2).unwrap();
    let u = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    BSplineSurface::rational(u, v, grid).unwrap().into()
}

/// The chart's row at height `v` across `surface`, drawn on it.
fn row_on(surface: &SurfaceGeometry, v: f64) -> Curve {
    let knots = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    let row: PlanarCurve = BSpline2d::new(knots, vec![Point2::new(0.0, v), Point2::new(1.0, v)], T)
        .unwrap()
        .into();
    Curve::OnSurface(Box::new(CurveOnSurface::new(row, surface.clone())))
}

/// The ruling of the drum of radius 6 at angle 0.6, from height -1 to 4.
fn ruling() -> Curve {
    let (sin, cos) = 0.6f64.sin_cos();
    LineCurve::over(
        Axis::new(Point::new(6.0 * cos, 6.0 * sin, 0.0), Direction::Z),
        -1.0,
        4.0,
    )
    .unwrap()
    .into()
}

#[test]
fn a_curve_on_an_offset_patch_is_crossed_where_it_crosses() {
    // The offset by 1 of a rational quarter drum of radius 5 is the quarter
    // drum of radius 6: its chart row at height 0.5 is the arc at z = 1.5,
    // which the ruling at angle 0.6 crosses at (6 cos 0.6, 6 sin 0.6, 1.5).
    let row = row_on(&offset(quarter_drum(5.0), 1.0), 0.5);
    for (a, b) in [(&ruling(), &row), (&row, &ruling())] {
        let found = intersect_curves(a, b, CurveCurveOptions::default(), T).unwrap();
        assert_eq!(found.crossings.len(), 1, "{found:?}");
        let (sin, cos) = 0.6f64.sin_cos();
        let want = Point::new(6.0 * cos, 6.0 * sin, 1.5);
        assert!(found.crossings[0].point.distance(want) < 1e-7);
    }
}

#[test]
fn a_curve_on_an_offset_of_an_offset_patch_is_refused_by_name() {
    // Its crossing is the same, by the same closed form, but no second
    // derivative carries the polish to it.
    let row = row_on(&offset(offset(quarter_drum(4.0), 1.0), 1.0), 0.5);
    for (a, b) in [(&ruling(), &row), (&row, &ruling())] {
        match intersect_curves(a, b, CurveCurveOptions::default(), T) {
            Err(OgeomError::NotDone(why)) => {
                assert!(why.to_string().contains("second derivative"), "{why}");
            }
            other => panic!("{other:?}"),
        }
    }
}
