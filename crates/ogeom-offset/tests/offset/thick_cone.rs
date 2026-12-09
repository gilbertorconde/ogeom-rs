//! Sheets on a cone thickened: each side wall over a curved free edge is
//! the exact sweep of a curve on the cone along the cone's normal, and the
//! solids hold the volumes their charts give in closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{
    SheetMethod, SheetPlacement, SurfaceSheet, check, copied, make_cone, make_edge_between,
    make_face, make_vertex, make_wire,
};
use ogeom_core::Tolerances;
use ogeom_geom::{
    CircleCurve, ConeSurface, Curve, Curve2d as _, LineCurve, PlanarCurve, Surface as _,
    SurfaceGeometry, Transformable as _,
};
use ogeom_heal::{Projection, SplitOptions, split_face_with};
use ogeom_math::{Circle, Cone, Direction, Frame, Point, Point2, Transform};
use ogeom_mesh::Deflection;
use ogeom_offset::make_thick_sheet;
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape, ShapeType, explore_unique};
use std::f64::consts::{PI, TAU};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, solid: &Shape) -> f64 {
    let deflection = Deflection {
        chord: 1e-4,
        ..Deflection::default()
    };
    ogeom_algo::volume_properties(model, solid, deflection, T)
        .unwrap()
        .mass
}

fn assert_valid(model: &Model, shape: &Shape) {
    let diagnosis = check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
}

fn surface_of(model: &Model, face: &Shape) -> SurfaceGeometry {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        panic!("not a face");
    };
    model.geometry().surface(data.surface).unwrap().clone()
}

/// The cone from radius 25 at `z = 0` to 15 at `z = 40`, and its wall.
fn cone(model: &mut Model) -> (Shape, Shape, ConeSurface) {
    let solid = make_cone(model, Frame::WORLD, 25.0, 15.0, 40.0, T)
        .unwrap()
        .shape;
    let (face, surface) = explore_unique(model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find_map(|f| match surface_of(model, &f) {
            SurfaceGeometry::Cone(c) => Some((f, c)),
            _ => None,
        })
        .unwrap();
    (solid, face, surface)
}

/// The piece of the cone's wall inside a 16-gon of radius 2.5 round
/// `(cx, cy)` on a sheet laid along its parallels from `(0, -20, 20)`, its
/// `x` round the wall and its `y` up it, every other corner pulled in to
/// 0.6 of the radius; copied off the solid.
fn wrapped_piece(model: &mut Model, (cx, cy): (f64, f64)) -> (Shape, ConeSurface) {
    let (solid, face, surface) = cone(model);
    let sheet = SurfaceSheet::new(
        model,
        &face,
        &SheetPlacement {
            at: Point::new(0.0, -20.0, 20.0),
            x_direction: Direction::X,
            method: SheetMethod::Parallels,
        },
        30.0,
        T,
    )
    .unwrap();
    let corners: Vec<Point2> = (0..16)
        .map(|i| {
            let a = TAU * f64::from(i) / 16.0;
            let r = if i % 2 == 1 { 1.5 } else { 2.5 };
            Point2::new(cx + r * a.cos(), cy + r * a.sin())
        })
        .collect();
    let mut edges = Vec::new();
    for (i, &from) in corners.iter().enumerate() {
        let to = corners[(i + 1) % corners.len()];
        let side = PlanarCurve::Line(ogeom_geom::Line2d::segment(from, to, T).unwrap());
        edges.extend(
            sheet
                .chart_edges(model, &side, (0.0, from.distance(to)), 1e-4)
                .unwrap(),
        );
    }
    let ring = model.add_compound(&edges).unwrap();
    let split = split_face_with(
        model,
        &solid,
        &face,
        &[ring],
        Projection::OnFace,
        SplitOptions { skip_misses: true },
        T,
    )
    .unwrap();
    let piece = split
        .pieces
        .iter()
        .find(|p| p.inside_of.contains(&0))
        .unwrap();
    (copied(model, &piece.piece).unwrap().shape, surface)
}

/// The side walls of a thickened sheet that are B-spline patches.
fn spline_walls(model: &Model, solid: &Shape) -> Vec<ogeom_geom::BSplineSurface> {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .iter()
        .filter_map(|f| match surface_of(model, f) {
            SurfaceGeometry::BSpline(b) => Some(b),
            _ => None,
        })
        .collect()
}

/// Each wall is the sweep of a curve on the cone along the cone's
/// normal: the wall's row at the sheet (`-lo` across, the sheet lying
/// `lo` along the normal from the wall's first row) lies on the cone, and
/// at every one of many points the wall's point `s` across stands
/// `s + lo` from it along the unit normal of the cone at its foot. How
/// near that curve runs to the sheet's edge is the edge's tolerance,
/// which `check` holds it to.
fn assert_normal_sweeps(walls: &[ogeom_geom::BSplineSurface], surface: &ConeSurface, lo: f64) {
    assert_normal_sweeps_along(walls, surface, lo, 1.0);
}

/// [`assert_normal_sweeps`] along `sense` times the chart's normal.
fn assert_normal_sweeps_along(
    walls: &[ogeom_geom::BSplineSurface],
    surface: &ConeSurface,
    lo: f64,
    sense: f64,
) {
    assert!(!walls.is_empty());
    let cone = surface.cone();
    for wall in walls {
        let ((u0, u1), (_, height)) = wall.domain();
        // Two rows, linear across, each pair of weights equal: the ruling
        // at each parameter is a straight segment run at an even pace.
        assert_eq!(wall.v_knots().degree(), 1);
        assert_eq!(wall.grid().v_count(), 2);
        for i in 0..wall.grid().u_count() {
            let (a, b) = (
                wall.grid().get(i, 0).unwrap(),
                wall.grid().get(i, 1).unwrap(),
            );
            assert!(a.weight == b.weight, "a pair of weights differs");
        }
        for k in 0..=400 {
            let t = u0 + (u1 - u0) * f64::from(k) / 400.0;
            let low = wall.point_at(t, -lo, T).unwrap();
            let (u, v) = ogeom_math::elementary::cone_parameters(&cone, low, T).unwrap();
            let foot = surface.point_at(u, v, T).unwrap();
            assert!(
                foot.distance(low) < 1e-9,
                "the row is {} off the cone",
                foot.distance(low)
            );
            let normal = surface.normal_at(u, v, T).unwrap().vector() * sense;
            for j in 0..=4 {
                let s = height * f64::from(j) / 4.0;
                let want = low + normal * (s + lo);
                let got = wall.point_at(t, s, T).unwrap();
                assert!(
                    got.distance(want) < 1e-9,
                    "{} off the normal sweep at ({t}, {s})",
                    got.distance(want)
                );
            }
        }
    }
}

/// `(integral of r(v) du dv, integral of du dv)` over the face's chart
/// region, by Green's theorem along its pcurves: `-(closed integral of
/// G(v) du)` with `G' = r`, and `-(closed integral of v du)`, signed by
/// the walk.
fn chart_moments(model: &Model, face: &Shape, surface: &ConeSurface) -> (f64, f64) {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        panic!("not a face");
    };
    let id = data.surface;
    let (r0, slope) = (
        surface.cone().reference_radius(),
        surface.cone().half_angle().tan(),
    );
    let (mut weighted, mut plain) = (0.0, 0.0);
    for wire in model.node(face).unwrap().children() {
        for edge in model.node(wire).unwrap().children() {
            let sense = wire.orientation().compose(edge.orientation());
            let data = model.node(edge).unwrap().data().as_edge().unwrap();
            let (pcurve, range) = match data.pcurve_on(id).unwrap() {
                EdgeRepr::PCurve { curve, range, .. } => (*curve, *range),
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                } => (
                    if sense == Orientation::Reversed {
                        *reversed
                    } else {
                        *forward
                    },
                    *range,
                ),
                _ => panic!("not a pcurve"),
            };
            let pcurve = model.geometry().pcurve(pcurve).unwrap();
            let n = 4000;
            let step = (range.1 - range.0) / f64::from(n);
            let (mut e_weighted, mut e_plain) = (0.0, 0.0);
            // Simpson's rule on u'(t) G(v(t)) and u'(t) v(t).
            for k in 0..=n {
                let t = range.0 + step * f64::from(k);
                let w = if k == 0 || k == n {
                    1.0
                } else if k % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                let (at, d) = (pcurve.point_at(t, T).unwrap(), pcurve.d1_at(t, T).unwrap());
                let g = r0 * at.y + 0.5 * slope * at.y * at.y;
                e_weighted -= w * d.x * g;
                e_plain -= w * d.x * at.y;
            }
            let sign = if sense == Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
            weighted += sign * e_weighted * step / 3.0;
            plain += sign * e_plain * step / 3.0;
        }
    }
    (weighted, plain)
}

/// The volume between heights `lo` and `hi` along the cone's outward
/// normal over a region of its chart: the point at `(u, v)` moved `g`
/// stands at radius `r(v) + g cos(a)`, and the volume element is that
/// radius times `du dv dg / cos(a)`.
fn swept_volume((weighted, plain): (f64, f64), surface: &ConeSurface, (lo, hi): (f64, f64)) -> f64 {
    let sign = weighted.signum();
    let cos = surface.cone().half_angle().cos();
    (hi - lo) / cos * weighted.abs() + 0.5 * (hi * hi - lo * lo) * sign * plain
}

#[test]
fn a_wrapped_piece_of_a_cone_thickens_with_walls_on_the_exact_normal_sweep() {
    for thickness in [1.0, -1.0] {
        let mut model = Model::new();
        let (piece, surface) = wrapped_piece(&mut model, (4.0, 0.0));
        let moments = chart_moments(&model, &piece, &surface);
        let slab = make_thick_sheet(&mut model, &piece, thickness, false, T)
            .unwrap()
            .shape;
        assert_valid(&model, &slab);
        let walls = spline_walls(&model, &slab);
        // One wall per side of the 16-gon, each over a curved edge.
        assert_eq!(walls.len(), 16);
        assert!(
            walls
                .iter()
                .all(|w| w.grid().points().iter().any(|p| p.weight != 1.0))
        );
        let (lo, hi) = if thickness > 0.0 {
            (0.0, thickness)
        } else {
            (thickness, 0.0)
        };
        assert_normal_sweeps(&walls, &surface, lo);
        let want = swept_volume(moments, &surface, (lo, hi));
        let got = volume(&model, &slab);
        assert!(
            (got - want).abs() < want * 1e-6,
            "thickness {thickness}: {got} against {want}"
        );
    }
}

#[test]
fn a_cone_s_whole_wall_thickens_to_its_revolved_rectangle() {
    // The wall's free edges are its two rims, whose walls are swept along
    // the cone's normal: the solid is the rectangle of the wall's slant
    // and the thickness, revolved about the axis (Pappus).
    for thickness in [1.0, -1.0, 2.5] {
        let mut model = Model::new();
        let (_, face, surface) = cone(&mut model);
        let tube = make_thick_sheet(&mut model, &face, thickness, false, T)
            .unwrap()
            .shape;
        assert_valid(&model, &tube);
        let walls = spline_walls(&model, &tube);
        assert_eq!(walls.len(), 2);
        assert_normal_sweeps(&walls, &surface, thickness.min(0.0));
        let cos = surface.cone().half_angle().cos();
        let slant = (40.0_f64 * 40.0 + 10.0 * 10.0).sqrt();
        let centroid = 20.0 + 0.5 * thickness * cos;
        let want = TAU * centroid * slant * thickness.abs();
        let got = volume(&model, &tube);
        assert!(
            (got - want).abs() < want * 1e-6,
            "thickness {thickness}: {got} against {want}"
        );
        assert!(want > PI);
    }
}

#[test]
fn a_patch_of_a_left_handed_cone_thickens_along_its_chart_s_normal() {
    // A cone charted in a left-handed frame runs its angle the other way
    // round and turns its chart's normal, `du x dv`, in toward the axis.
    // The patch between two parallels and two rulings is thickened along
    // that normal: the walls over the parallels are swept along it, and
    // the solid is the sector of the rectangle the slant and the thickness
    // make, inside the cone.
    let mut model = Model::new();
    let frame = Transform::plane_mirror(Point::ORIGIN, Direction::X)
        .apply_frame(&Frame::WORLD, T)
        .unwrap();
    assert_eq!(frame.handedness(), ogeom_math::Handedness::Left);
    let half = (-0.25_f64).atan();
    let surface = ConeSurface::new(Cone::new(frame, 25.0, half, T).unwrap(), (0.0, 40.0)).unwrap();
    let (u0, u1, v0, v1) = (0.3, 1.5, 10.0, 30.0);
    let at = |u: f64, v: f64| surface.point_at(u, v, T).unwrap();
    let corners = [at(u0, v0), at(u1, v0), at(u1, v1), at(u0, v1)];
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|p| make_vertex(&mut model, *p).shape)
        .collect();
    // The parallel at height `v`, its angle running as the chart's does.
    let parallel = |model: &mut Model, v: f64, a: &Shape, b: &Shape| {
        let centre = Frame::new(Point::new(0.0, 0.0, v), -Direction::Z, -Direction::X, T).unwrap();
        let radius = surface.cone().radius_at(v);
        let circle: Curve = CircleCurve::new(Circle::new(centre, radius, T).unwrap()).into();
        make_edge_between(model, circle, (u0, u1), a, b, T)
            .unwrap()
            .shape
    };
    let ruling = |model: &mut Model, a: &Shape, b: &Shape, p: Point, q: Point| {
        let line: Curve = LineCurve::segment(p, q, T).unwrap().into();
        make_edge_between(model, line, (0.0, p.distance(q)), a, b, T)
            .unwrap()
            .shape
    };
    let bottom = parallel(&mut model, v0, &vertices[0], &vertices[1]);
    let top = parallel(&mut model, v1, &vertices[3], &vertices[2]);
    let right = ruling(
        &mut model,
        &vertices[1],
        &vertices[2],
        corners[1],
        corners[2],
    );
    let left = ruling(
        &mut model,
        &vertices[0],
        &vertices[3],
        corners[0],
        corners[3],
    );
    let wire = make_wire(
        &mut model,
        &[bottom, right, top.reversed(), left.reversed()],
        T,
    )
    .unwrap()
    .shape;
    let face = make_face(&mut model, SurfaceGeometry::Cone(surface), &[wire], T)
        .unwrap()
        .shape;
    let slab = make_thick_sheet(&mut model, &face, 1.0, false, T)
        .unwrap()
        .shape;
    assert_valid(&model, &slab);
    let walls = spline_walls(&model, &slab);
    assert_eq!(walls.len(), 2);
    assert_normal_sweeps(&walls, &surface, 0.0);
    // Along the outward normal the slab stands between -1 and 0.
    let weighted = (u1 - u0) * (25.0 * (v1 - v0) + 0.5 * half.tan() * (v1 * v1 - v0 * v0));
    let want = swept_volume((weighted, (u1 - u0) * (v1 - v0)), &surface, (-1.0, 0.0));
    let got = volume(&model, &slab);
    assert!((got - want).abs() < want * 1e-6, "{got} against {want}");
}

#[test]
fn a_mirrored_piece_of_a_cone_thickens_to_the_mirror_image() {
    // Mirrored, the cone's frame turns left-handed and its chart's normal
    // turns with it; the piece still faces out of the cone, and its slab is
    // the mirror image of the slab of the piece as it was.
    let mut model = Model::new();
    let (piece, surface) = wrapped_piece(&mut model, (4.0, 0.0));
    let slab = make_thick_sheet(&mut model, &piece, 1.0, false, T)
        .unwrap()
        .shape;
    let want = volume(&model, &slab);
    let mirror = Transform::plane_mirror(Point::ORIGIN, Direction::X);
    let mirrored = ogeom_algo::transformed(&mut model, &piece, mirror)
        .unwrap()
        .shape;
    let slab = make_thick_sheet(&mut model, &mirrored, 1.0, false, T)
        .unwrap()
        .shape;
    assert_valid(&model, &slab);
    let got = volume(&model, &slab);
    assert!((got - want).abs() < want * 1e-9, "{got} against {want}");
    let SurfaceGeometry::Cone(image) = SurfaceGeometry::Cone(surface)
        .transformed(&mirror, T)
        .unwrap()
    else {
        panic!("a mirrored cone is a cone");
    };
    assert_eq!(
        image.cone().frame().handedness(),
        ogeom_math::Handedness::Left
    );
    // The slab stands outside the mirrored cone: its walls run out along
    // the outward normal, which the left-handed chart's normal is against.
    assert_normal_sweeps_along(&spline_walls(&model, &slab), &image, 0.0, -1.0);
}
