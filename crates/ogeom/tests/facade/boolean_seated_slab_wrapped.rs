//! Slabs thickened from pieces of a drum's or a cone's wall, the pieces cut
//! along curves wrapped onto it, and fused back on to the solid or sunk
//! into it and cut away, are fused or cut by taking out the faces they
//! cover, without the general fuse, to the solid and history the general
//! fuse gives.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    Reshape, SheetMethod, SheetPlacement, SurfaceSheet, copied, make_cone, make_cylinder,
    make_face, make_face_with_pcurves, make_polygon, make_revolution,
};
use ogeom::core::Tolerance;
use ogeom::geom::{ConeSurface, Line2d, PlanarCurve, PlaneSurface, SurfaceGeometry};
use ogeom::heal::{Projection, SplitOptions, split_face_with};
use ogeom::math::{Axis, Direction, Frame, Plane, Point, Point2, Vector};
use ogeom::offset::make_thick_sheet;
use ogeom::topo::{Model, NodeData, Orientation, Shape, ShapeType, explore_unique};

use super::boolean_seated_slab::{T, Union, assert_same, seated_and_general};

/// A closed polygon of 16 corners of radius `r` round `(cx, cy)` on the
/// sheet, every other corner pulled in to 0.6 of the radius, or a hexagon
/// where `hexagon` is set.
fn blob(cx: f64, cy: f64, r: f64, hexagon: bool) -> Vec<Point2> {
    let n = if hexagon { 6 } else { 16 };
    (0..n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
            let rr = if !hexagon && i % 2 == 1 { r * 0.6 } else { r };
            Point2::new(cx + rr * a.cos(), cy + rr * a.sin())
        })
        .collect()
}

/// The wall slabs stand on: a drum of radius 20, with a bore of radius
/// `bore` through it where one is given, its seam turned by `seam` radians
/// about its axis from `x`, or a cone from radius 25 to 15.
#[derive(Clone, Copy)]
enum Wall {
    Drum { bore: Option<f64>, seam: f64 },
    Cone,
}

/// A solid 40 tall about `z` whose wall `wall` says, the wall split along
/// `outlines` laid on a sheet along the wall's parallels from
/// `(0, -20, 20)`, its `x` round the wall and its `y` up it; and the
/// pieces inside the outlines thickened by `thickness`, as [`slabs_on`]
/// makes them. The solid and the slabs.
fn wrapped_slabs(
    model: &mut Model,
    wall: Wall,
    outlines: &[(Vec<Point2>, Option<Vec<Point2>>)],
    thickness: f64,
) -> (Shape, Shape) {
    let mut solid = match wall {
        Wall::Drum { seam, .. } => {
            let x = Direction::new(Vector::new(seam.cos(), seam.sin(), 0.0), T).unwrap();
            let frame = Frame::new(Point::ORIGIN, Direction::Z, x, T).unwrap();
            make_cylinder(model, frame, 20.0, 40.0, T).unwrap().shape
        }
        Wall::Cone => {
            make_cone(model, Frame::WORLD, 25.0, 15.0, 40.0, T)
                .unwrap()
                .shape
        }
    };
    if let Wall::Drum {
        bore: Some(bore), ..
    } = wall
    {
        let at = Frame::new(Point::new(0.0, 0.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let hole = make_cylinder(model, at, bore, 42.0, T).unwrap().shape;
        solid = ogeom::boolean::cut(model, &solid, &hole, T).unwrap().shape;
    }
    let face = explore_unique(model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let Some(NodeData::Face(d)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            match model.geometry().surface(d.surface) {
                Some(SurfaceGeometry::Cylinder(c)) => c.cylinder().radius() == 20.0,
                Some(SurfaceGeometry::Cone(_)) => true,
                _ => false,
            }
        })
        .unwrap();
    let at = (Point::new(0.0, -20.0, 20.0), Direction::X);
    slabs_on(model, &solid, &face, at, outlines, thickness)
}

/// A 16-gon of radius 2.5 round each of `centres`, the first holding a
/// hexagon of radius 0.8.
fn blobs(centres: &[(f64, f64)]) -> Vec<(Vec<Point2>, Option<Vec<Point2>>)> {
    centres
        .iter()
        .enumerate()
        .map(|(k, &(cx, cy))| {
            (
                blob(cx, cy, 2.5, false),
                (k == 0).then(|| blob(cx, cy, 0.8, true)),
            )
        })
        .collect()
}

/// `face` of `solid` split along each of `outlines` (a polygon and the
/// polygon of a hole in it) laid on a sheet along the face's parallels
/// from `at`, its `x` along `x` and its `y` across the parallels; and the
/// pieces inside the polygons (outside their holes) thickened by
/// `thickness` from their copies, out of the solid where it is above zero
/// and into it below. The split solid and the slabs.
fn slabs_on(
    model: &mut Model,
    solid: &Shape,
    face: &Shape,
    (at, x): (Point, Direction),
    outlines: &[(Vec<Point2>, Option<Vec<Point2>>)],
    thickness: f64,
) -> (Shape, Shape) {
    let sheet = SurfaceSheet::new(
        model,
        face,
        &SheetPlacement {
            at,
            x_direction: x,
            method: SheetMethod::Parallels,
        },
        30.0,
        T,
    )
    .unwrap();
    let ring = |model: &mut Model, corners: &[Point2]| {
        let mut edges = Vec::new();
        for (i, &from) in corners.iter().enumerate() {
            let to = corners[(i + 1) % corners.len()];
            let side = PlanarCurve::Line(Line2d::segment(from, to, T).unwrap());
            edges.extend(
                sheet
                    .chart_edges(model, &side, (0.0, from.distance(to)), 1e-4)
                    .unwrap(),
            );
        }
        model.add_compound(&edges).unwrap()
    };
    let (mut wires, mut groups) = (Vec::new(), Vec::new());
    for (outline, hole) in outlines {
        let outer = wires.len();
        wires.push(ring(model, outline));
        let hole = hole.as_ref().map(|hole| {
            wires.push(ring(model, hole));
            wires.len() - 1
        });
        groups.push((outer, hole));
    }
    let split = split_face_with(
        model,
        solid,
        face,
        &wires,
        Projection::OnFace,
        SplitOptions { skip_misses: true },
        T,
    )
    .unwrap();
    let mut slabs = Vec::new();
    for piece in &split.pieces {
        let covered = groups.iter().any(|(o, h)| {
            piece.inside_of.contains(o) && !h.is_some_and(|h| piece.inside_of.contains(&h))
        });
        if covered {
            // Faced the way the face is in the solid.
            let mut sheet = copied(model, &piece.piece).unwrap().shape;
            if face.orientation() == Orientation::Reversed {
                sheet = sheet.reversed();
            }
            slabs.push(
                make_thick_sheet(model, &sheet, thickness, false, T)
                    .unwrap()
                    .shape,
            );
        }
    }
    let tool = model.add_compound(&slabs).unwrap();
    (split.built.shape, tool)
}

/// [`seated_and_general`] on the slabs [`wrapped_slabs`] makes, a union
/// where `thickness` is above zero and a cut below.
fn both_ways(
    wall: Wall,
    centres: &[(f64, f64)],
    thickness: f64,
) -> (Union, Union, ogeom_bool::work::Work) {
    let mut model = Model::new();
    let (a, b) = wrapped_slabs(&mut model, wall, &blobs(centres), thickness);
    seated_and_general(model, &a, &b, thickness > 0.0)
}

/// Two slabs on a drum's wall, one holding a hole down to the drum, fuse
/// standing on it and cut sunk into it without the general fuse gathering
/// a face, to the volume, validity and history the general boolean gives;
/// and so do two slabs sunk into a tube's wall either side of the sheet's
/// middle, whose boxes the bore's takes in, so only its radius keeps it
/// clear of them.
#[test]
fn slabs_on_pieces_of_a_drum_s_wall_fuse_and_cut_as_the_general_boolean_does() {
    let drum = Wall::Drum {
        bore: None,
        seam: 0.0,
    };
    let pair = [(-4.0, 0.0), (4.0, 0.0)];
    let (seated, general, work) = both_ways(drum, &pair, 1.0);
    assert_eq!((work.seated_fills, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
    let (seated, general, work) = both_ways(drum, &pair, -1.0);
    assert_eq!((work.seated_cuts, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
    let tube = Wall::Drum {
        bore: Some(18.0),
        seam: 0.0,
    };
    let (seated, general, work) = both_ways(tube, &[(-14.0, 0.0), (14.0, 0.0)], -1.0);
    assert_eq!((work.seated_cuts, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
}

/// Two slabs on a cone's wall, one holding a hole down to the cone, fuse
/// standing on it and cut sunk into it without the general fuse gathering
/// a face, to the volume, validity and history the general boolean gives.
#[test]
fn slabs_on_pieces_of_a_cone_s_wall_fuse_and_cut_as_the_general_boolean_does() {
    let pair = [(-4.0, 0.0), (4.0, 0.0)];
    let (seated, general, work) = both_ways(Wall::Cone, &pair, 1.0);
    assert_eq!((work.seated_fills, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
    let (seated, general, work) = both_ways(Wall::Cone, &pair, -1.0);
    assert_eq!((work.seated_cuts, work.faces_gathered), (1, 0));
    assert_same(&seated, &general);
}

/// Two bars 16 long and 0.8 wide on a cone's wall, rising 1 along their
/// length and 0.1 apart across it, fuse standing on it and cut sunk into
/// it without the general fuse gathering a face, to the volume, validity
/// and history the general boolean gives: each bar's walls stand within
/// the box of the other's long wall, and each bar's outline within the
/// box of the other bar.
#[test]
fn bars_beside_each_other_on_a_cone_s_wall_fuse_and_cut_as_the_general_boolean_does() {
    let bar = |low: f64| {
        let corners = [
            (-8.0, low),
            (8.0, low + 1.0),
            (8.0, low + 1.8),
            (-8.0, low + 0.8),
        ];
        (corners.map(|(x, y)| Point2::new(x, y)).to_vec(), None)
    };
    let bars = [bar(-0.85), bar(0.05)];
    for thickness in [1.0, -1.0] {
        let mut model = Model::new();
        let (a, b) = wrapped_slabs(&mut model, Wall::Cone, &bars, thickness);
        let (seated, general, work) = seated_and_general(model, &a, &b, thickness > 0.0);
        assert_eq!(
            (work.seated_fills + work.seated_cuts, work.faces_gathered),
            (1, 0),
            "{thickness}"
        );
        assert_same(&seated, &general);
    }
}

/// Two squares of half diagonal 0.7 on a cone's wall, standing on their
/// corners tip to tip 0.0245 apart along a parallel 10 round from the
/// sheet's middle, where their boxes overlap, their outlines on the solid stated at
/// 1e-2, fuse by the general boolean: the slabs stand farther apart than
/// the clearance a face on the wall asks of its edges, but not by that
/// tolerance more, so each outline as stated may reach the other slab.
#[test]
fn slabs_beside_an_outline_stated_wide_on_a_cone_s_wall_take_the_general_boolean() {
    let (half, gap) = (0.7, 0.0245);
    let square = |cx: f64| {
        let corners = [(cx - half, 0.0), (cx, -half), (cx + half, 0.0), (cx, half)];
        (corners.map(|(x, y)| Point2::new(x, y)).to_vec(), None)
    };
    let squares = [
        square(10.0 - half - gap / 2.0),
        square(10.0 + half + gap / 2.0),
    ];
    let mut model = Model::new();
    let (solid, tool) = wrapped_slabs(&mut model, Wall::Cone, &squares, 1.0);
    let wide = Tolerance::new(1e-2).unwrap();
    for face in explore_unique(&model, &solid, ShapeType::Face).unwrap() {
        let Some(NodeData::Face(d)) = model.node(&face).map(|n| n.data()) else {
            continue;
        };
        let on_cone = matches!(
            model.geometry().surface(d.surface),
            Some(SurfaceGeometry::Cone(_))
        );
        if on_cone && model.children_of(&face).unwrap().len() == 1 {
            for edge in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
                model.widen(&edge, wide).unwrap();
            }
        }
    }
    let (seated, general, work) = seated_and_general(model, &solid, &tool, true);
    assert_eq!(work.seated_fills, 0);
    assert_same(&seated, &general);
}

/// A slab whose piece reaches within 1e-7 of the drum's or the cone's rim,
/// and a slab sunk past a tube's bore, are left to the general boolean.
#[test]
fn slabs_at_a_rim_or_past_a_bore_take_the_general_boolean() {
    let (_, _, work) = both_ways(
        Wall::Drum {
            bore: None,
            seam: 0.0,
        },
        &[(0.0, 17.5 - 1e-7)],
        1.0,
    );
    assert_eq!(work.seated_fills, 0);
    let (_, _, work) = both_ways(
        Wall::Drum {
            bore: Some(19.2),
            seam: 0.0,
        },
        &[(0.0, 0.0)],
        -1.0,
    );
    assert_eq!(work.seated_cuts, 0);
    // Up the cone's wall the sheet runs along its slant, half of it
    // `sqrt(40^2 + 10^2) / 2` from the sheet's middle to the rim.
    let rim = 1700.0f64.sqrt() / 2.0;
    for thickness in [1.0, -1.0] {
        let (_, _, work) = both_ways(Wall::Cone, &[(0.0, rim - 2.5 - 1e-7)], thickness);
        assert_eq!(work.seated_fills + work.seated_cuts, 0, "{thickness}");
    }
}

/// Fourteen slabs on a drum of radius 20, and on a cone from radius 25 to
/// 15, in two rows of seven, fuse and cut without the general fuse, to the
/// solid and history it gives.
#[test]
#[ignore = "heavy: runs the general fuse and cut on fourteen slabs twice, about 12 s"]
fn fourteen_slabs_on_a_drum_s_or_a_cone_s_wall_fuse_and_cut_as_the_general_boolean_does() {
    let centres: Vec<(f64, f64)> = (0..7)
        .flat_map(|i| [-3.0, 3.0].map(|y| (6.0f64.mul_add(f64::from(i), -18.0), y)))
        .collect();
    let drum = Wall::Drum {
        bore: None,
        seam: 0.0,
    };
    for wall in [drum, Wall::Cone] {
        let (seated, general, work) = both_ways(wall, &centres, 1.0);
        assert_eq!((work.seated_fills, work.faces_gathered), (1, 0));
        assert_same(&seated, &general);
        let (seated, general, work) = both_ways(wall, &centres, -1.0);
        assert_eq!((work.seated_cuts, work.faces_gathered), (1, 0));
        assert_same(&seated, &general);
    }
}

/// Two slabs on a drum's wall whose boxes overlap at a corner no edge of
/// either reaches, the pieces standing 1.6 apart on a diagonal, and the
/// drum's seam turned to pass 0.5 from the first piece's tip, fuse standing
/// on it and cut sunk into it without the general fuse gathering a face,
/// to the volume, validity and history the general boolean gives.
#[test]
fn slabs_beside_each_other_and_the_seam_on_a_drum_fuse_and_cut_as_the_general_boolean_does() {
    // The sheet's `x` runs round the wall with the angle from -90 degrees,
    // so the seam stands at the sheet's `x = -3`, 0.5 past the first
    // piece's tip at `x = -2.5`.
    let seam = -core::f64::consts::FRAC_PI_2 - 3.0 / 20.0;
    let drum = Wall::Drum { bore: None, seam };
    let pair = [(0.0, 0.0), (4.7, 4.7)];
    let mut model = Model::new();
    let (a, b) = wrapped_slabs(&mut model, drum, &blobs(&pair), 1.0);
    let lumps = explore_unique(&model, &b, ShapeType::Solid).unwrap();
    let boxes: Vec<_> = lumps
        .iter()
        .map(|l| ogeom::algo::shape_bounds(&model, l, T).unwrap())
        .collect();
    assert!(boxes[0].intersects(&boxes[1]));
    let seam_near = explore_unique(&model, &a, ShapeType::Edge)
        .unwrap()
        .iter()
        .filter(|e| {
            model
                .node(e)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .representations
                .iter()
                .any(|r| matches!(r, ogeom::topo::EdgeRepr::Seam { .. }))
        })
        .map(|e| {
            ogeom::algo::shape_bounds(&model, e, T)
                .unwrap()
                .distance_to_box(&boxes[0])
        })
        .fold(f64::INFINITY, f64::min);
    assert!(seam_near < 1.0, "{seam_near}");
    for thickness in [1.0, -1.0] {
        let (seated, general, work) = both_ways(drum, &pair, thickness);
        assert_eq!(
            (work.seated_fills + work.seated_cuts, work.faces_gathered),
            (1, 0),
            "{thickness}"
        );
        assert_same(&seated, &general);
    }
}

/// Three quarters of a ring about `z`, from `x` round toward `y`, whose bore narrows to a waist of radius 1 between two
/// faces on the nappes of one cone, apex at the origin and half angle 75
/// degrees, the upper from radius 1 to 10 and the lower from 15 to 1, the
/// lower face built on the upper face's surface past its apex; with a top
/// at radius 10 to 40 and an outer cone down to radius 15. The ring and its
/// upper and lower faces.
fn waisted_ring(model: &mut Model) -> (Shape, Shape, Shape) {
    let t = 75.0_f64.to_radians().tan().recip();
    let profile = [
        (1.0, t),
        (10.0, 10.0 * t),
        (40.0, 10.0 * t),
        (15.0, -15.0 * t),
        (1.0, -t),
    ]
    .map(|(r, z)| Point::new(r, 0.0, z));
    let wire = make_polygon(model, &profile, true, T).unwrap().shape;
    let frame = Frame::new(Point::ORIGIN, Direction::Y, Direction::X, T).unwrap();
    let plane = PlaneSurface::new(Plane::new(frame)).into();
    let face = make_face(model, plane, &[wire], T).unwrap().shape;
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    let ring = make_revolution(model, &face, axis, 1.5 * core::f64::consts::PI, T)
        .unwrap()
        .shape;
    let cone_of = |model: &Model, face: &Shape| {
        let Some(NodeData::Face(d)) = model.node(face).map(|n| n.data()) else {
            return None;
        };
        match model.geometry().surface(d.surface) {
            Some(SurfaceGeometry::Cone(c)) => Some(c.cone()),
            _ => None,
        }
    };
    let faces = explore_unique(model, &ring, ShapeType::Face).unwrap();
    let pick = |model: &Model, test: &dyn Fn(f64, f64) -> bool| {
        faces
            .iter()
            .find(|f| cone_of(model, f).is_some_and(|c| test(c.reference_radius(), c.half_angle())))
            .unwrap()
            .clone()
    };
    let upper = pick(model, &|r0, _| r0 == 1.0);
    let lower = pick(model, &|_, half| half < 0.0);
    let cone = cone_of(model, &upper).unwrap();
    let surface = SurfaceGeometry::Cone(ConeSurface::new(cone, (-20.0, 20.0)).unwrap());
    let forward = if lower.orientation() == Orientation::Reversed {
        lower.reversed()
    } else {
        lower.clone()
    };
    let mut wires = Vec::new();
    for wire in model.children_of(&forward).unwrap() {
        wires.push(model.children_of(&wire).unwrap());
    }
    let rebuilt = make_face_with_pcurves(model, surface, &wires, T)
        .unwrap()
        .shape;
    let mut reshape = Reshape::new();
    reshape.replace(&lower, rebuilt.clone());
    let ring = reshape.apply(model, &ring).unwrap().shape;
    let lower = explore_unique(model, &ring, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| f.is_same(&rebuilt))
        .unwrap();
    let upper = explore_unique(model, &ring, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| f.is_same(&upper))
        .unwrap();
    (ring, upper, lower)
}

/// A slab sunk 4 into the upper face of [`waisted_ring`], 6 from the axis
/// half way round, reaches through its lower face, which lies on the same surface past its apex where the
/// height over the upper face is not zero; the cut takes the general
/// boolean, to the solid it gives.
#[test]
fn a_slab_sunk_through_a_face_on_the_cone_s_other_nappe_takes_the_general_boolean() {
    let mut model = Model::new();
    let (ring, upper, _) = waisted_ring(&mut model);
    let at = Point::new(-6.0, 0.0, 6.0 / 75.0_f64.to_radians().tan());
    let (solid, tool) = slabs_on(
        &mut model,
        &ring,
        &upper,
        (at, Direction::Y),
        &blobs(&[(0.0, 0.0)]),
        -4.0,
    );
    let (seated, general, work) = seated_and_general(model, &solid, &tool, false);
    assert_same(&seated, &general);
    assert_eq!(work.seated_cuts, 0);
}
