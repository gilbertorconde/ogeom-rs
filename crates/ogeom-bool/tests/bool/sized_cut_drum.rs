//! A ceiling that binds nowhere leaves a drum's angular grid as it was.
#![allow(clippy::unwrap_used, reason = "test fixtures")]

use ogeom_core::Tolerances;
use ogeom_geom::{Surface as _, SurfaceKind};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_mesh::{Deflection, triangulate_face};
use ogeom_topo::{Filter, Model, Shape, ShapeType, Triangulation};
use std::collections::BTreeMap;

const T: Tolerances = Tolerances::millimetres();

/// The side faces of a cylinder of radius 1 and height 10 on the world
/// frame, with the part above a plane through its middle, tilted
/// `degrees` off the base, cut away.
fn cut_sides(m: &mut Model, degrees: f64) -> Vec<Shape> {
    let drum = ogeom_algo::make_cylinder(m, Frame::WORLD, 1.0, 10.0, T)
        .unwrap()
        .shape;
    let tilt = degrees.to_radians();
    let normal = Vector::new(0.0, tilt.sin(), tilt.cos());
    let x = Vector::new(1.0, 0.0, 0.0);
    let y = normal.cross(x);
    let origin = Point::new(0.0, 0.0, 5.0) - x * 10.0 - y * 10.0;
    let frame = Frame::new(
        origin,
        Direction::new(normal, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    let tool = ogeom_algo::make_box(m, frame, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let cut = ogeom_bool::cut(m, &drum, &tool, T).unwrap().shape;
    ogeom_topo::explore(m, &cut, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .filter(|f| {
            let surface = m.node(f).unwrap().data().as_face().unwrap().surface;
            m.geometry().surface(surface).unwrap().kind() == SurfaceKind::Cylinder
        })
        .collect()
}

/// How far each triangle side turns about the axis, and whether it lies
/// on the face's boundary (one triangle) or touches it. On a cylinder of
/// the world frame the normals at `u0` and `u1` are `|u1 - u0|` apart,
/// whatever `v`.
fn turns(mesh: &Triangulation) -> Vec<(f64, bool, bool)> {
    let mut uses: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            *uses.entry((i.min(j), i.max(j))).or_default() += 1;
        }
    }
    let mut rim = vec![false; mesh.positions.len()];
    for (&(i, j), &n) in &uses {
        if n == 1 {
            rim[i as usize] = true;
            rim[j as usize] = true;
        }
    }
    let mut sides = Vec::new();
    for (t, c) in mesh.triangles.iter().zip(&mesh.corner_parameters) {
        for k in 0..3 {
            let (i, j) = (t[k], t[(k + 1) % 3]);
            let turn = (c[k].0 - c[(k + 1) % 3].0).abs();
            let on = uses[&(i.min(j), i.max(j))] == 1;
            sides.push((turn, on, rim[i as usize] || rim[j as usize]));
        }
    }
    sides
}

/// A ceiling of a million on a drum of height 10 blocks nothing: the
/// side comes out as it does without one, columns and verdict alike.
/// Its edges are drawn by their own curves before the face is, so a
/// side may turn as far as the widest boundary chord does; a side clear
/// of the boundary turns no further than the angle asked for. Without
/// its columns the side once spanned the drum, three radians, and still
/// reported the angle met.
#[test]
fn a_ceiling_that_binds_nowhere_keeps_a_cut_drums_columns() {
    let angular = 0.1;
    for degrees in [45.0, 75.0, 85.0] {
        let mut m = Model::new();
        let sides = cut_sides(&mut m, degrees);
        assert!(!sides.is_empty(), "{degrees} degrees");
        for side in &sides {
            let plain = Deflection {
                chord: 10.0,
                angular,
                ..Deflection::default()
            };
            let ceiling = Deflection {
                max_edge: Some(1e6),
                ..plain
            };
            let a = triangulate_face(&m, side, plain, T).unwrap();
            let b = triangulate_face(&m, side, ceiling, T).unwrap();
            assert_eq!(a.positions, b.positions, "{degrees} degrees");
            assert_eq!(a.triangles, b.triangles, "{degrees} degrees");
            assert_eq!(a.deflection_met, b.deflection_met, "{degrees} degrees");
            let sides = turns(&b);
            let rim = sides
                .iter()
                .filter(|s| s.1)
                .map(|s| s.0)
                .fold(angular, f64::max);
            for &(turn, _, touches) in &sides {
                let bound = if touches { rim } else { angular };
                assert!(
                    !b.deflection_met || turn <= bound,
                    "{degrees} degrees: a side turns {turn} past {bound}, reported met"
                );
            }
        }
    }
}
