//! The rolling-ball fillet, where the ball's envelope is a cylinder.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::swept;
use swept::{adaptive, clipped_section};

use ogeom_core::Tolerances;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Filter, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

/// The top edge of the box along y at x = 2, z = 2.
fn top_edge(model: &ogeom_topo::Model, block: &ogeom_topo::Shape) -> ogeom_topo::Shape {
    explore(model, block, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    let p = |v: &ogeom_topo::Shape| {
                        model
                            .node(v)
                            .and_then(|n| n.data().as_vertex().map(|d| d.point))
                            .unwrap()
                    };
                    let (pa, pb) = (p(&a), p(&b));
                    (pa.x - 2.0).abs() < 1e-9
                        && (pa.z - 2.0).abs() < 1e-9
                        && (pb.x - 2.0).abs() < 1e-9
                        && (pb.z - 2.0).abs() < 1e-9
                })
        })
        .expect("the box has that edge")
}

#[test]
fn a_filleted_box_edge_gains_a_tangent_cylinder() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let edge = top_edge(&model, &block.shape);

    let radius = 0.5;
    let result = ogeom_fillet::BlendRequest::new()
        .round([edge.clone()], radius)
        .build(&mut model, &block.shape, T)
        .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // The removed sliver is the corner square minus the quarter disc, run
    // along the edge. The mesh volume converges to it with the chord.
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let props = ogeom_algo::volume_properties(&model, &result.shape, fine, T).unwrap();
    let exact = 8.0 - (radius * radius - core::f64::consts::PI * radius * radius / 4.0) * 2.0;
    assert!(
        (props.mass - exact).abs() < 1e-3,
        "fillet volume {} against {exact}",
        props.mass
    );

    // Seven faces: six of the box (two now trimmed back to the tangency
    // lines) plus the blend cylinder.
    let faces = explore(&model, &result.shape, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 7);

    // The history knows the rounded edge is gone.
    assert!(result.history.is_deleted(&edge));

    // The blend passes through the arc midpoint: the ball's centre line runs
    // at (1.5, y, 1.5), and the surface lies half a radius further out along
    // the diagonal.
    let mid = Point::new(
        1.5 + radius / core::f64::consts::SQRT_2,
        1.0,
        1.5 + radius / core::f64::consts::SQRT_2,
    );
    let on_blend = faces.iter().any(|f| {
        ogeom_algo::classify_on_face(&model, f, mid, fine, T)
            .map(|c| c == ogeom_algo::Containment::In)
            .unwrap_or(false)
    });
    assert!(on_blend, "the blend face passes through the arc midpoint");

    // Tangency is the point of a fillet: where the blend meets the top face
    // there is no crease. The two surfaces share their normal along the
    // tangency line at (1.5, y, 2.0): the cylinder's radial direction there
    // is +z, the plane's normal exactly +z.
    let tangent = Point::new(1.5, 1.0, 2.0);
    let touching = faces
        .iter()
        .filter(|f| {
            ogeom_algo::classify_on_face(&model, f, tangent, fine, T)
                .map(|c| c != ogeom_algo::Containment::Out)
                .unwrap_or(false)
        })
        .count();
    assert!(
        touching >= 2,
        "the tangency line lies on both the top face and the blend, found {touching}"
    );
}

#[test]
fn a_cylinder_rim_gains_a_toroidal_blend() {
    let mut model = ogeom_topo::Model::new();
    let (radius, height, blend) = (1.0, 2.0, 0.3);
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, radius, height, T).unwrap();

    // The top rim: the circular edge at z = height.
    let edge = explore(&model, &drum.shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, _)| {
                    model
                        .node(&a)
                        .and_then(|n| n.data().as_vertex().map(|d| d.point))
                        .is_some_and(|p| (p.z - height).abs() < 1e-9 && p.x.hypot(p.y) > 0.5)
                })
        })
        .expect("the cylinder has its top rim");

    let result = ogeom_fillet::BlendRequest::new()
        .round([edge.clone()], blend)
        .build(&mut model, &drum.shape, T)
        .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // Pappus over the meridian cusp: the removed ring is the corner square
    // minus the quarter disc, each weighted by its distance from the axis.
    let pi = core::f64::consts::PI;
    let removed = 2.0
        * pi
        * (radius * blend * blend
            - blend * blend * blend / 2.0
            - (radius - blend) * pi * blend * blend / 4.0
            - blend * blend * blend / 3.0);
    let exact = pi * radius * radius * height - removed;
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let props = ogeom_algo::volume_properties(&model, &result.shape, fine, T).unwrap();
    assert!(
        (props.mass - exact).abs() < 2e-3,
        "rim fillet volume {} against {exact}",
        props.mass
    );

    // Four faces: the wall and both caps trimmed back, plus the torus.
    let faces = explore(&model, &result.shape, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 4);

    assert!(result.history.is_deleted(&edge));

    // The blend passes through the meridian midpoint of the quarter tube.
    let mid = Point::new(
        (radius - blend) + blend / core::f64::consts::SQRT_2,
        0.0,
        (height - blend) + blend / core::f64::consts::SQRT_2,
    );
    let on_blend = faces.iter().any(|f| {
        ogeom_algo::classify_on_face(&model, f, mid, fine, T)
            .map(|c| c != ogeom_algo::Containment::Out)
            .unwrap_or(false)
    });
    assert!(
        on_blend,
        "the blend face passes through the tube's meridian midpoint"
    );
}

/// The circular edge of `solid` through `(rho, 0, z)`.
fn rim_through(
    model: &ogeom_topo::Model,
    solid: &ogeom_topo::Shape,
    rho: f64,
    z: f64,
) -> ogeom_topo::Shape {
    ogeom_topo::explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, _)| {
                    model
                        .node(&a)
                        .and_then(|n| n.data().as_vertex().map(|d| d.point))
                        .is_some_and(|p| {
                            (p.z - z).abs() < 1e-7 && (p.x.hypot(p.y) - rho).abs() < 1e-7
                        })
                })
        })
        .expect("the solid has that rim")
}

/// What a ball of radius `r` rounds off a corner revolved about the `z`
/// axis, by Pappus: in the meridian the corner stands at `c = (rho, z)`,
/// its faces leaving it along the unit `a` and `b`. The ball's centre lies
/// on the bisector `r / sin(theta / 2)` from the corner and touches each
/// face `r / tan(theta / 2)` along it; the region is the kite of the
/// corner, the contacts and the centre less the ball's sector, each
/// weighted by its centroid's distance from the axis.
fn pappus_rounded(c: (f64, f64), a: (f64, f64), b: (f64, f64), r: f64) -> f64 {
    let theta = a.0.mul_add(b.0, a.1 * b.1).acos();
    let along = r / (theta / 2.0).tan();
    let bisector = {
        let s = (a.0 + b.0, a.1 + b.1);
        let m = s.0.hypot(s.1);
        (s.0 / m, s.1 / m)
    };
    let off = r / (theta / 2.0).sin();
    let centre = (bisector.0.mul_add(off, c.0), bisector.1.mul_add(off, c.1));
    let touch_a = (a.0.mul_add(along, c.0), a.1.mul_add(along, c.1));
    let touch_b = (b.0.mul_add(along, c.0), b.1.mul_add(along, c.1));
    // Each triangle's area times its centroid's distance from the axis.
    let moment = |p: (f64, f64), q: (f64, f64), s: (f64, f64)| {
        let area = (q.0 - p.0)
            .mul_add(s.1 - p.1, -(s.0 - p.0) * (q.1 - p.1))
            .abs()
            / 2.0;
        area * (p.0 + q.0 + s.0) / 3.0
    };
    let kite = moment(c, touch_a, centre) + moment(c, centre, touch_b);
    let phi = core::f64::consts::PI - theta;
    let sector = phi * r * r / 2.0;
    let sector_rho = centre.0 - bisector.0 * (4.0 * r * (phi / 2.0).sin() / (3.0 * phi));
    2.0 * core::f64::consts::PI * sector.mul_add(-sector_rho, kite)
}

/// Rims where a flat top or floor meets a drafted wall, a cone, rounded
/// whole, drafted either way: a frustum's top and foot, a tapered bore's
/// rim through a block, and a frustum standing on a block at its foot
/// (concave, filled). The ball's centre runs on a circle about the axis,
/// so the round is a torus, and the volume taken or added is the corner's
/// region in the meridian swept round by Pappus, to the measure's own
/// precision. Fitted as a spline band, each round stood up to 5e-5 off.
#[test]
fn a_cone_rim_rounds_to_its_torus() {
    let r = 0.4;
    let h = 2.0;
    let unit = |v: (f64, f64)| {
        let m = v.0.hypot(v.1);
        (v.0 / m, v.1 / m)
    };
    let at =
        |p: Point| Frame::new(p, ogeom_math::Direction::Z, ogeom_math::Direction::X, T).unwrap();
    let measured = |model: &ogeom_topo::Model, shape: &ogeom_topo::Shape| {
        ogeom_algo::volume_properties(
            model,
            shape,
            ogeom_mesh::Deflection {
                chord: 1e-4,
                ..ogeom_mesh::Deflection::default()
            },
            T,
        )
        .unwrap()
        .mass
    };
    let one = |model: &ogeom_topo::Model, shape: &ogeom_topo::Shape| {
        ogeom_topo::explore_unique(model, shape, ShapeType::Solid).unwrap()[0].clone()
    };
    for (foot, top) in [(3.0_f64, 2.6_f64), (2.6, 3.0), (3.0, 2.0), (2.0, 3.0)] {
        let down = unit((foot - top, -h));
        let up = unit((top - foot, h));
        let mut cases = Vec::new();
        // A frustum's top and foot.
        for (c, a, b) in [
            ((top, h), (-1.0, 0.0), down),
            ((foot, 0.0), (-1.0, 0.0), up),
        ] {
            let mut model = ogeom_topo::Model::new();
            let solid = ogeom_algo::make_cone(&mut model, Frame::WORLD, foot, top, h, T)
                .unwrap()
                .shape;
            cases.push((model, solid, c, a, b, true));
        }
        // A tapered bore through a block, its top rim.
        {
            let mut model = ogeom_topo::Model::new();
            let block = ogeom_algo::make_box(
                &mut model,
                at(Point::new(-5.0, -5.0, 0.0)),
                (10.0, 10.0, h),
                T,
            )
            .unwrap()
            .shape;
            let k = (top - foot) / h;
            let hole = ogeom_algo::make_cone(
                &mut model,
                at(Point::new(0.0, 0.0, -1.0)),
                foot - k,
                top + k,
                h + 2.0,
                T,
            )
            .unwrap()
            .shape;
            let cut = ogeom_bool::cut(&mut model, &block, &hole, T).unwrap().shape;
            let solid = one(&model, &cut);
            cases.push((model, solid, (top, h), (1.0, 0.0), down, true));
        }
        // A frustum standing on a block, its foot.
        {
            let mut model = ogeom_topo::Model::new();
            let block = ogeom_algo::make_box(
                &mut model,
                at(Point::new(-5.0, -5.0, -1.0)),
                (10.0, 10.0, 1.0),
                T,
            )
            .unwrap()
            .shape;
            let boss = ogeom_algo::make_cone(&mut model, Frame::WORLD, foot, top, h, T)
                .unwrap()
                .shape;
            let fused = ogeom_bool::fuse(&mut model, &block, &boss, T)
                .unwrap()
                .shape;
            let fused = one(&model, &fused);
            let unified = ogeom_heal::unify_same_domain(&mut model, &fused, T)
                .unwrap()
                .0
                .shape;
            let solid = one(&model, &unified);
            cases.push((model, solid, (foot, 0.0), (1.0, 0.0), up, false));
        }
        for (mut model, solid, c, a, b, cuts) in cases {
            let before = measured(&model, &solid);
            let edge = rim_through(&model, &solid, c.0, c.1);
            let rounded = ogeom_fillet::BlendRequest::new()
                .round([edge.clone()], r)
                .build(&mut model, &solid, T)
                .unwrap();
            let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            let after = measured(&model, &rounded.shape);
            let changed = if cuts { before - after } else { after - before };
            let want = pappus_rounded(c, a, b, r);
            assert!(
                (changed - want).abs() < 1e-9,
                "foot {foot}, top {top}, rim at {c:?}: {changed} against {want}"
            );
            let tori = ogeom_topo::explore_unique(&model, &rounded.shape, ShapeType::Face)
                .unwrap()
                .iter()
                .filter(|f| {
                    model
                        .node(f)
                        .and_then(|n| n.data().as_face())
                        .and_then(|d| model.geometry().surface(d.surface))
                        .is_some_and(|s| matches!(s, ogeom_geom::SurfaceGeometry::Torus(_)))
                })
                .count();
            assert_eq!(
                tori, 1,
                "foot {foot}, top {top}, rim at {c:?}: the round is a torus"
            );
        }
    }
}

/// A drum standing at a slant, either rim rounded. The tube's ring on the
/// wall lies on the torus chart's outer equator, the seam of its tube
/// angle, where rounding reads it at either end of the chart; the blend is
/// the quarter of the tube between the wall and the cap whichever end it
/// read, so the volume is the drum's less one Pappus ring.
#[test]
fn a_slanted_drum_s_rims_round_the_quarter_tube() {
    use ogeom_math::{Direction, Vector};
    let pi = core::f64::consts::PI;
    let (radius, height, blend) = (1.0, 3.0, 0.2);
    let frame = Frame::new(
        Point::ORIGIN,
        Direction::new(Vector::new(0.0, 0.6, 0.8), T).unwrap(),
        Direction::new(Vector::new(0.0, 0.8, -0.6), T).unwrap(),
        T,
    )
    .unwrap();
    let k = (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
    let removed = 2.0 * pi * (radius - k * blend) * (1.0 - pi / 4.0) * blend * blend;
    let want = pi * radius * radius * height - removed;
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    for rim in 0..2 {
        let mut model = ogeom_topo::Model::new();
        let drum = ogeom_algo::make_cylinder(&mut model, frame, radius, height, T)
            .unwrap()
            .shape;
        let rims: Vec<_> = ogeom_topo::explore_unique(&model, &drum, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                ogeom_algo::edge_vertices(&model, e)
                    .unwrap()
                    .is_some_and(|(a, b)| a.is_same(&b))
            })
            .collect();
        assert_eq!(rims.len(), 2);
        let result = ogeom_fillet::BlendRequest::new()
            .round([rims[rim].clone()], blend)
            .build(&mut model, &drum, T)
            .unwrap();
        let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let got = ogeom_algo::volume_properties(&model, &result.shape, fine, T)
            .unwrap()
            .mass;
        assert!((got - want).abs() < 1e-6, "rim {rim}: {got} against {want}");
    }
}

#[test]
fn a_rim_fillet_that_swallows_the_axis_is_refused() {
    let mut model = ogeom_topo::Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T).unwrap();
    let edge = explore(&model, &drum.shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, _)| {
                    model
                        .node(&a)
                        .and_then(|n| n.data().as_vertex().map(|d| d.point))
                        .is_some_and(|p| (p.z - 2.0).abs() < 1e-9 && p.x.hypot(p.y) > 0.5)
                })
        })
        .expect("the cylinder has its top rim");
    assert!(
        ogeom_fillet::BlendRequest::new()
            .round([edge.clone()], 1.0)
            .build(&mut model, &drum.shape, T)
            .is_err()
    );
}

#[test]
fn a_variable_radius_fillet_widens_along_its_edge() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let edge = top_edge(&model, &block.shape);

    let (r0, r1) = (0.3, 0.6);
    let result = ogeom_fillet::BlendRequest::new()
        .edge(
            edge.clone(),
            ogeom_fillet::BlendSection::RoundLaw(ogeom_fillet::RadiusLaw::Linear {
                start: r0,
                end: r1,
            }),
        )
        .build(&mut model, &block.shape, T)
        .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // The removed sliver integrates the section area along the edge: for the
    // linear law, L (1 - pi/4) times the integral of r(u) squared.
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let integral = (r1 * r1 * r1 - r0 * r0 * r0) / (3.0 * (r1 - r0));
    let exact = 8.0 - 2.0 * (1.0 - core::f64::consts::PI / 4.0) * integral;
    let props = ogeom_algo::volume_properties(&model, &result.shape, fine, T).unwrap();
    assert!(
        (props.mass - exact).abs() < 2e-3,
        "variable fillet volume {} against {exact}",
        props.mass
    );

    assert_eq!(
        explore(&model, &result.shape, Filter::OfType(ShapeType::Face))
            .unwrap()
            .len(),
        7
    );
    assert!(result.history.is_deleted(&edge));

    // The blend passes through the mid-section's arc midpoint, where the
    // radius is the mean of the two ends.
    let r = f64::midpoint(r0, r1);
    let mid = Point::new(
        (2.0 - r) + r / core::f64::consts::SQRT_2,
        1.0,
        (2.0 - r) + r / core::f64::consts::SQRT_2,
    );
    let faces = explore(&model, &result.shape, Filter::OfType(ShapeType::Face)).unwrap();
    let on_blend = faces.iter().any(|f| {
        ogeom_algo::classify_on_face(&model, f, mid, fine, T)
            .map(|c| c != ogeom_algo::Containment::Out)
            .unwrap_or(false)
    });
    assert!(
        on_blend,
        "the blend passes through the mean-radius midpoint"
    );
}

#[test]
fn a_concave_edge_gains_an_additive_fillet() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let seat = Frame::new(
        Point::new(1.0, -0.5, 1.0),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let notch = ogeom_algo::make_box(&mut model, seat, (2.0, 3.0, 2.0), T).unwrap();
    let cut = ogeom_bool::cut(&mut model, &block.shape, &notch.shape, T).unwrap();

    // The re-entrant edge of the L: along y at x = 1, z = 1.
    let edge = explore(&model, &cut.shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    let p = |v: &ogeom_topo::Shape| {
                        model
                            .node(v)
                            .and_then(|n| n.data().as_vertex().map(|d| d.point))
                            .unwrap()
                    };
                    let (pa, pb) = (p(&a), p(&b));
                    (pa.x - 1.0).abs() < 1e-9
                        && (pa.z - 1.0).abs() < 1e-9
                        && (pb.x - 1.0).abs() < 1e-9
                        && (pb.z - 1.0).abs() < 1e-9
                })
        })
        .expect("the L has its re-entrant edge");

    let radius = 0.25;
    let result = ogeom_fillet::BlendRequest::new()
        .round([edge.clone()], radius)
        .build(&mut model, &cut.shape, T)
        .unwrap();
    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // The L keeps its volume plus the added sliver along the re-entrant
    // edge: the corner square minus the quarter disc, run along its length.
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let added = radius * radius * (1.0 - core::f64::consts::PI / 4.0) * 2.0;
    let exact = 6.0 + added;
    let props = ogeom_algo::volume_properties(&model, &result.shape, fine, T).unwrap();
    assert!(
        (props.mass - exact).abs() < 1e-3,
        "concave fillet volume {} against {exact}",
        props.mass
    );
    assert!(result.history.is_deleted(&edge));
}

/// Two blends on one body: a chamfer and then a fillet on far-apart edges.
/// The second blend's tools march against the first blend's faces, find no
/// crossing, and that is the answer, apart, rather than a refusal.
#[test]
fn a_second_blend_lands_beside_the_first() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let bevel_edge = edge_with_midpoint(&model, &block, Point::new(20.0, 30.0, 12.0));
    let bevelled = ogeom_fillet::BlendRequest::new()
        .chamfer([bevel_edge.clone()], 1.5)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let round_edge = edge_with_midpoint(&model, &bevelled, Point::new(20.0, 0.0, 12.0));
    let blended = ogeom_fillet::BlendRequest::new()
        .round([round_edge.clone()], 2.0)
        .build(&mut model, &bevelled, T)
        .unwrap()
        .shape;

    let diagnosis = ogeom_algo::check(&model, &blended, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // The volume lost is the chamfer wedge plus the fillet's corner ring:
    // (1.5^2 / 2) * 40 and (4 - pi) * 40 for r = 2.
    let fine = ogeom_mesh::Deflection {
        chord: 1e-2,
        ..ogeom_mesh::Deflection::default()
    };
    let props = ogeom_algo::volume_properties(&model, &blended, fine, T).unwrap();
    let expected =
        40.0 * 30.0 * 12.0 - 1.5 * 1.5 / 2.0 * 40.0 - (4.0 - core::f64::consts::PI) * 40.0;
    assert!(
        (props.mass - expected).abs() < expected * 1e-3,
        "volume {} vs expected {expected}",
        props.mass
    );
}

/// The edge whose placed curve midpoint lies nearest `at`.
fn edge_with_midpoint(
    model: &ogeom_topo::Model,
    solid: &ogeom_topo::Shape,
    at: Point,
) -> ogeom_topo::Shape {
    use ogeom_geom::Curve3d as _;
    let mut best: Option<(f64, ogeom_topo::Shape)> = None;
    for edge in ogeom_topo::explore_unique(model, solid, ShapeType::Edge).unwrap() {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            continue;
        };
        let p = edge.transform(model.datums()).unwrap().apply(
            geometry
                .point_at(f64::midpoint(range.0, range.1), T)
                .unwrap(),
        );
        let d = p.distance(at);
        if best.as_ref().is_none_or(|(held, _)| d < *held) {
            best = Some((d, edge));
        }
    }
    best.unwrap().1
}

/// A ball too big for the faces it would sit on is refused, however big:
/// its band would run past the far side of a face.
#[test]
fn a_fillet_the_faces_cannot_hold_is_refused() {
    for radius in [2.5, 1e6] {
        let mut model = ogeom_topo::Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
        let edge = top_edge(&model, &block.shape);
        assert!(
            ogeom_fillet::BlendRequest::new()
                .round([edge.clone()], radius)
                .build(&mut model, &block.shape, T)
                .is_err(),
            "radius {radius}"
        );
    }
}

/// Two edges of a narrow face whose balls would overlap across it are
/// refused together, where each alone fits.
#[test]
fn blends_overlapping_across_a_shared_face_are_refused() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 0.5), T).unwrap();
    let along_y_at = |model: &ogeom_topo::Model, z: f64| {
        explore(model, &block.shape, Filter::OfType(ShapeType::Edge))
            .unwrap()
            .into_iter()
            .find(|e| {
                ogeom_algo::edge_vertices(model, e)
                    .unwrap()
                    .is_some_and(|(a, b)| {
                        let p = |v: &ogeom_topo::Shape| {
                            model
                                .node(v)
                                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                                .unwrap()
                        };
                        let (pa, pb) = (p(&a), p(&b));
                        (pa.x - 2.0).abs() < 1e-9
                            && (pb.x - 2.0).abs() < 1e-9
                            && (pa.z - z).abs() < 1e-9
                            && (pb.z - z).abs() < 1e-9
                    })
            })
            .expect("the box has that edge")
    };
    let (low, high) = (along_y_at(&model, 0.0), along_y_at(&model, 0.5));
    let fits = ogeom_fillet::BlendRequest::new()
        .round([low.clone(), high.clone()], 0.2)
        .build(&mut model, &block.shape, T);
    assert!(fits.is_ok());
    let overlaps = ogeom_fillet::BlendRequest::new()
        .round([low.clone(), high.clone()], 0.3)
        .build(&mut model, &block.shape, T);
    assert!(overlaps.is_err());
}

/// A prism standing on its profile in the plane x = 0, extruded `depth`
/// back along -x, with the profile's points given as (y, z): its face on
/// x = 0 is a wall, and the profile's first side, along y on z = 0, is a
/// floor meeting that wall.
fn profile_prism(
    model: &mut ogeom_topo::Model,
    profile: &[(f64, f64)],
    depth: f64,
) -> ogeom_topo::Shape {
    use ogeom_math::{Direction, Plane, Vector};
    let points: Vec<Point> = profile
        .iter()
        .map(|&(y, z)| Point::new(0.0, y, z))
        .collect();
    let wire = ogeom_algo::make_polygon(model, &points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(model, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(model, &face, Vector::new(-depth, 0.0, 0.0), T)
        .unwrap()
        .shape
}

/// The volume a fillet of `radius` on the edge of a profile prism through
/// `middle` took from it, rounded as a request of one edge.
fn removed_by_round(
    profile: &[(f64, f64)],
    middle: Point,
    radius: f64,
) -> [(&'static str, f64); 1] {
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let round = || {
        let mut model = ogeom_topo::Model::new();
        let prism = profile_prism(&mut model, profile, 2.0);
        let before = ogeom_algo::volume_properties(&model, &prism, fine, T)
            .unwrap()
            .mass;
        let edge = edge_with_midpoint(&model, &prism, middle);
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([edge], radius)
            .build(&mut model, &prism, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom_algo::check(&model, &rounded, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        before
            - ogeom_algo::volume_properties(&model, &rounded, fine, T)
                .unwrap()
                .mass
    };
    [("a request of one edge", round())]
}

/// A round on a floor edge whose floor gives way to a ramp at the edge's
/// end, the wall carrying on above it: the round's cylinder runs on past
/// the end along the wall until the ramp has cut its whole section away,
/// and stops on the ramp with no cap. Past the end, the section above a
/// ramp of slope k standing h over the floor is the corner outside the
/// quarter circle above h, and summed along the ramp it is
/// r^3 (5/6 - pi/4) / k, on top of the section (1 - pi/4) r^2 along the
/// edge.
#[test]
fn a_round_runs_out_along_its_wall_onto_a_ramp() {
    let (length, height, radius) = (3.0, 2.0, 1.0);
    for slope in [3.0_f64.sqrt(), 1.0, 1.0 / 3.0_f64.sqrt()] {
        let profile = [
            (0.0, 0.0),
            (length, 0.0),
            (length + height / slope, height),
            (0.0, height),
        ];
        let want = (1.0 - core::f64::consts::FRAC_PI_4) * radius * radius * length
            + radius.powi(3) * (5.0 / 6.0 - core::f64::consts::FRAC_PI_4) / slope;
        for (by, removed) in removed_by_round(&profile, Point::new(0.0, length / 2.0, 0.0), radius)
        {
            assert!(
                (removed - want).abs() < 1e-4,
                "slope {slope}: the round by {by} took {removed} against {want}"
            );
        }
    }
}

/// Where the floor steps down or up at the edge's end and the material
/// carries on past it, no ball on the edge reaches that material: the
/// round stops square at the end, taking its section along the edge and
/// nothing else, though its section leaves the material at the far end
/// of the step.
#[test]
fn a_round_stops_square_at_a_step_past_its_end() {
    let (length, height, radius) = (3.0, 2.0, 1.0);
    let down = [
        (0.0, 0.0),
        (length, 0.0),
        (length, -0.5),
        (length + 2.0, -0.5),
        (length + 2.0, height),
        (0.0, height),
    ];
    let up = [
        (0.0, 0.0),
        (length, 0.0),
        (length, 0.5),
        (length + 2.0, 0.5),
        (length + 2.0, height),
        (0.0, height),
    ];
    for (name, profile) in [("down", &down), ("up", &up)] {
        let want = (1.0 - core::f64::consts::FRAC_PI_4) * radius * radius * length;
        for (by, removed) in removed_by_round(profile, Point::new(0.0, length / 2.0, 0.0), radius) {
            assert!(
                (removed - want).abs() < 1e-4,
                "step {name}: the round by {by} took {removed} against {want}"
            );
        }
    }
}

/// A round on a rib's top edge where the rib runs up under a slanted roof,
/// the roof turned over the rib's corner: the band stops on the roof,
/// cut off by its plane, and takes nothing from what the roof bounds. At
/// a point of the section a distance b in from the rib's top, the roof
/// stands h - k b over the floor, k its slope, so the band takes the
/// section (1 - pi/4) r^2 times h less k times the section's centroid's
/// distance from the top, r (10 - 3 pi) / (3 (4 - pi)).
#[test]
fn a_round_running_up_under_a_roof_stops_on_it() {
    let (height, radius) = (2.0, 0.5);
    let section = (1.0 - core::f64::consts::FRAC_PI_4) * radius * radius;
    let centroid =
        radius * (10.0 - 3.0 * core::f64::consts::PI) / (3.0 * (4.0 - core::f64::consts::PI));
    for slope in [0.5, 1.0, 2.0] {
        let profile = [
            (-3.0, 0.0),
            (0.0, 0.0),
            (0.0, height),
            (2.0, 2.0f64.mul_add(slope, height)),
            (2.0, 2.0f64.mul_add(slope, height + 1.0)),
            (-3.0, 2.0f64.mul_add(slope, height + 1.0)),
        ];
        let want = section * slope.mul_add(-centroid, height);
        for (by, removed) in removed_by_round(&profile, Point::new(0.0, 0.0, height / 2.0), radius)
        {
            assert!(
                (removed - want).abs() < 1e-4,
                "slope {slope}: the round by {by} took {removed} against {want}"
            );
        }
    }
}

/// A round on the floor edge of a prism whose wall is a triangle, its apex
/// low over the edge: the wall narrows to a tip at both ends of the edge,
/// and the ball's contact runs off it there, out of the solid. The band
/// is cut off on the faces the edge runs into at its ends, as a band
/// running up under a roof is. Where the wall stands h <= r over the edge,
/// the band's section is the part of the corner outside the quarter
/// circle below h, of area r h - (F(r) - F(r - h)) with
/// F(u) = (u sqrt(r^2 - u^2) + r^2 asin(u / r)) / 2. Over a tip rising at
/// slope k that integrates to r^3 / (6 k), and over the rest of the edge
/// the section is the whole (1 - pi/4) r^2. The ball fits at some stations
/// and runs off at others.
#[test]
fn a_round_on_a_narrowing_wall_is_cut_off_where_the_wall_ends() {
    let (length, apex, height) = (10.0, 1.0, 1.0);
    let rises = [height / apex, height / (length - apex)];
    for radius in [0.3, 0.5, 0.7] {
        let profile = [(0.0, 0.0), (length, 0.0), (apex, height)];
        let want = (1.0 - core::f64::consts::FRAC_PI_4)
            * radius
            * radius
            * (length - rises.iter().map(|k| radius / k).sum::<f64>())
            + rises
                .iter()
                .map(|k| radius.powi(3) / (6.0 * k))
                .sum::<f64>();
        for (by, removed) in removed_by_round(&profile, Point::new(0.0, length / 2.0, 0.0), radius)
        {
            assert!(
                (removed - want).abs() < 1e-6,
                "radius {radius}: the round by {by} took {removed} against {want}"
            );
        }
    }
}

/// The narrowing wall's floor edge asked together with the prism's apex
/// edge, which shares no face and no vertex with it: no band is checked
/// against the other, so the floor band runs off the wall's tips as it
/// does alone. The apex edge is straight between planes meeting at an
/// interior angle `a`, square to the prism's ends, and its band takes the
/// section `r^2 (cot(a / 2) - (pi - a) / 2)` along the prism's depth, on
/// top of the floor band's. Each band is a cylinder of the radius whose
/// axis stands the radius off both of its edge's faces. Before, a request
/// of more than one edge refused any station whose contact ran off.
#[test]
fn a_round_running_off_a_narrowing_wall_is_taken_beside_an_edge_apart() {
    use core::f64::consts::{FRAC_PI_4, PI};
    use ogeom_math::Vector;
    let (length, apex, height, depth) = (10.0_f64, 1.0_f64, 1.0_f64, 2.0_f64);
    let rises = [height / apex, height / (length - apex)];
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    // The apex's interior angle, between its walls toward the two feet.
    let to_feet = [
        Vector::new(0.0, -apex, -height),
        Vector::new(0.0, length - apex, -height),
    ];
    let interior =
        (to_feet[0].dot(to_feet[1]) / (to_feet[0].magnitude() * to_feet[1].magnitude())).acos();
    // Each face's plane through the solid: a point on it and its normal.
    let planes = |which: &str| -> [(Point, Vector); 2] {
        let wall = |foot: Vector| {
            let n = Vector::X.cross(foot);
            (Point::new(0.0, apex, height), n * (1.0 / n.magnitude()))
        };
        match which {
            "floor" => [(Point::ORIGIN, Vector::Z), (Point::ORIGIN, Vector::X)],
            _ => [wall(to_feet[0]), wall(to_feet[1])],
        }
    };
    for radius in [0.3, 0.5] {
        let mut model = ogeom_topo::Model::new();
        let profile = [(0.0, 0.0), (length, 0.0), (apex, height)];
        let prism = profile_prism(&mut model, &profile, depth);
        let before = ogeom_algo::volume_properties(&model, &prism, fine, T)
            .unwrap()
            .mass;
        let floor = edge_with_midpoint(&model, &prism, Point::new(0.0, length / 2.0, 0.0));
        let top = edge_with_midpoint(&model, &prism, Point::new(-depth / 2.0, apex, height));
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([floor.clone(), top.clone()], radius)
            .build(&mut model, &prism, T)
            .unwrap();
        let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let removed = before
            - ogeom_algo::volume_properties(&model, &rounded.shape, fine, T)
                .unwrap()
                .mass;
        let want = (1.0 - FRAC_PI_4)
            * radius
            * radius
            * (length - rises.iter().map(|k| radius / k).sum::<f64>())
            + rises
                .iter()
                .map(|k| radius.powi(3) / (6.0 * k))
                .sum::<f64>()
            + radius * radius * ((1.0 / (interior / 2.0).tan()) - (PI - interior) / 2.0) * depth;
        assert!(
            (removed - want).abs() < 1e-6,
            "radius {radius}: the two rounds took {removed} against {want}"
        );
        for (which, edge, along) in [("floor", &floor, Vector::Y), ("apex", &top, Vector::X)] {
            let mut cylinders = 0;
            for face in rounded.history.generated(edge) {
                let data = model.node(face).unwrap().data().as_face().unwrap();
                let ogeom_geom::SurfaceGeometry::Cylinder(c) =
                    model.geometry().surface(data.surface).unwrap()
                else {
                    continue;
                };
                let placed = face.transform(model.datums()).unwrap();
                let axis = c.cylinder().axis();
                let origin = placed.apply(axis.location);
                let direction = placed.apply_vector(axis.direction.vector());
                assert!(
                    (c.cylinder().radius() - radius).abs() < 1e-9
                        && direction.cross(along).magnitude() < 1e-9,
                    "{which}: a band of radius {} along {direction:?}",
                    c.cylinder().radius()
                );
                for (on, normal) in planes(which) {
                    let off = (origin - on).dot(normal).abs();
                    assert!(
                        (off - radius).abs() < 1e-9,
                        "{which}: the ball's centre stands {off} off a face, not {radius}"
                    );
                }
                cylinders += 1;
            }
            assert!(cylinders > 0, "{which}: no band was generated");
        }
    }
}

/// The narrowing wall's floor edge asked together with the floor edge at
/// the prism's other end, which shares the floor with it: each band is
/// checked against the other. The wall stands under the radius over the
/// last quarter of the edge, so the contact runs off the wall there, out
/// of the solid, and the band is cut off by the sloped face across the
/// wall's side. On the wall the band reaches that side, and on the sloped
/// face it reaches down to where the ball's arc meets it, under a setback
/// from the edge: the other end's band stands the depth away, and both
/// are taken, each as it is alone, `(1 - pi/4) r^2 (L - r/k1 - r/k2) +
/// r^3/(6 k1) + r^3/(6 k2)` for tips rising at slopes `k1`, `k2`. Before,
/// a band sharing a face with another refused any station whose contact
/// ran off.
#[test]
fn a_round_running_off_a_narrowing_wall_is_checked_against_a_band_on_its_floor() {
    use core::f64::consts::FRAC_PI_4;
    use ogeom_math::Vector;
    let (length, apex, height, depth) = (10.0_f64, 1.0_f64, 1.0_f64, 2.0_f64);
    let rises = [height / apex, height / (length - apex)];
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    for radius in [0.3, 0.5] {
        // The wall's height over the edge's station three quarters along.
        assert!(height * (length - 0.75 * length) / (length - apex) < radius);
        let mut model = ogeom_topo::Model::new();
        let profile = [(0.0, 0.0), (length, 0.0), (apex, height)];
        let prism = profile_prism(&mut model, &profile, depth);
        let before = ogeom_algo::volume_properties(&model, &prism, fine, T)
            .unwrap()
            .mass;
        let near = edge_with_midpoint(&model, &prism, Point::new(0.0, length / 2.0, 0.0));
        let far = edge_with_midpoint(&model, &prism, Point::new(-depth, length / 2.0, 0.0));
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([near.clone(), far.clone()], radius)
            .build(&mut model, &prism, T)
            .unwrap_or_else(|e| panic!("radius {radius}: {e}"));
        let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let removed = before
            - ogeom_algo::volume_properties(&model, &rounded.shape, fine, T)
                .unwrap()
                .mass;
        let band = (1.0 - FRAC_PI_4)
            * radius
            * radius
            * (length - rises.iter().map(|k| radius / k).sum::<f64>())
            + rises
                .iter()
                .map(|k| radius.powi(3) / (6.0 * k))
                .sum::<f64>();
        assert!(
            (removed - 2.0 * band).abs() < 1e-6,
            "radius {radius}: the two rounds took {removed} against {}",
            2.0 * band
        );
        for (which, edge, wall) in [("near", &near, 0.0), ("far", &far, -depth)] {
            let mut cylinders = 0;
            for face in rounded.history.generated(edge) {
                let data = model.node(face).unwrap().data().as_face().unwrap();
                let ogeom_geom::SurfaceGeometry::Cylinder(c) =
                    model.geometry().surface(data.surface).unwrap()
                else {
                    continue;
                };
                let placed = face.transform(model.datums()).unwrap();
                let axis = c.cylinder().axis();
                let origin = placed.apply(axis.location);
                let direction = placed.apply_vector(axis.direction.vector());
                // A radius over the floor and a radius inside the wall.
                let inward = if wall == 0.0 { -radius } else { radius };
                assert!(
                    (c.cylinder().radius() - radius).abs() < 1e-9
                        && direction.cross(Vector::Y).magnitude() < 1e-9
                        && (origin.z - radius).abs() < 1e-9
                        && (origin.x - (wall + inward)).abs() < 1e-9,
                    "{which}: a band of radius {} about {origin:?} along {direction:?}",
                    c.cylinder().radius()
                );
                cylinders += 1;
            }
            assert!(cylinders > 0, "{which}: no band was generated");
        }
    }
}

/// A box's size, corner and z and x axes.
type BoxSpec = ((f64, f64, f64), [f64; 3], [f64; 3], [f64; 3]);

/// Two boxes fused on oblique axes, as the blend stress scenario builds
/// them.
fn fused_boxes(model: &mut ogeom_topo::Model, boxes: [BoxSpec; 2]) -> ogeom_topo::Shape {
    use ogeom_math::{Direction, Vector};
    let [a, b] = boxes.map(|(size, at, z, x)| {
        let z = Direction::new(Vector::new(z[0], z[1], z[2]), T).unwrap();
        let x = Direction::new(Vector::new(x[0], x[1], x[2]), T).unwrap();
        let frame = Frame::new(Point::new(at[0], at[1], at[2]), z, x, T).unwrap();
        ogeom_algo::make_box(model, frame, size, T).unwrap().shape
    });
    ogeom_bool::fuse(model, &a, &b, T).unwrap().shape
}

/// The edges of `solid` between each pair of ends.
fn edges_between(
    model: &ogeom_topo::Model,
    solid: &ogeom_topo::Shape,
    ends: &[([f64; 3], [f64; 3])],
) -> Vec<ogeom_topo::Shape> {
    ends.iter()
        .map(|(a, b)| {
            let mid = Point::new(
                f64::midpoint(a[0], b[0]),
                f64::midpoint(a[1], b[1]),
                f64::midpoint(a[2], b[2]),
            );
            edge_with_midpoint(model, solid, mid)
        })
        .collect()
}

/// Bound the added volume near two concave rounds' common vertex using
/// only the original planes and the circles tangent to each plane pair.
/// The material is `H0 union (H1 intersect H2)`, with `H0` the shared face.
/// Rounding the two concave edges intersects the two pairwise closings.
/// Each closing adds the triangle between its contacts less the circle.
fn check_concave_pair_volume(
    model: &mut ogeom_topo::Model,
    original: &ogeom_topo::Shape,
    rounded: &ogeom_topo::Shape,
    edges: &[ogeom_topo::Shape],
    radius: f64,
) {
    use ogeom_math::Vector;
    use ogeom_topo::ShapeType;
    let faces: Vec<_> = edges
        .iter()
        .map(|e| ogeom_topo::ancestors_of(model, original, e, ShapeType::Face).unwrap())
        .collect();
    let shared = faces[0]
        .iter()
        .find(|f| faces[1].iter().any(|g| f.is_same(g)))
        .unwrap();
    let other: Vec<_> = faces
        .iter()
        .map(|fs| fs.iter().find(|f| !f.is_same(shared)).unwrap())
        .collect();
    let normal = |f: &ogeom_topo::Shape| ogeom_algo::face_normal(model, f, T).unwrap().1;
    let ns = normal(shared);
    let no = [normal(other[0]), normal(other[1])];
    let (a, b) = ogeom_algo::edge_vertices(model, &edges[0])
        .unwrap()
        .unwrap();
    let (c, d) = ogeom_algo::edge_vertices(model, &edges[1])
        .unwrap()
        .unwrap();
    let v = [&a, &b]
        .into_iter()
        .find(|v| v.is_same(&c) || v.is_same(&d))
        .unwrap();
    let at = v
        .transform(model.datums())
        .unwrap()
        .apply(model.node(v).unwrap().data().as_vertex().unwrap().point);
    let half = radius * 0.75;
    let frame = Frame::new(
        at - Vector::new(half, half, half),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let cell = ogeom_algo::make_box(model, frame, (2.0 * half, 2.0 * half, 2.0 * half), T)
        .unwrap()
        .shape;
    let mut volumes = Vec::new();
    for part in [original, rounded] {
        let inside = ogeom_bool::common(model, part, &cell, T).unwrap().shape;
        volumes.push(
            ogeom_algo::volume_properties(model, &inside, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass,
        );
    }
    // A comparison's two booleans mean certainly true and possibly true
    // throughout one voxel. Plane distance and distance to an axis are
    // 1-Lipschitz, so the voxel's half diagonal bounds every comparison.
    const N: u32 = 96;
    let step = 2.0 * half / f64::from(N);
    let delta = 3.0_f64.sqrt() * step / 2.0;
    let below = |d: f64| (d <= -delta, d <= delta);
    let and = |a: (bool, bool), b: (bool, bool)| (a.0 && b.0, a.1 && b.1);
    let or = |a: (bool, bool), b: (bool, bool)| (a.0 || b.0, a.1 || b.1);
    let not = |a: (bool, bool)| (!a.1, !a.0);
    let pairs = no.map(|n| {
        let centre = (ns + n) * (radius / (1.0 + ns.dot(n)));
        let bisector = centre / centre.magnitude();
        let axis = ns.cross(n);
        (
            n,
            centre,
            bisector,
            axis / axis.magnitude(),
            (centre - ns * radius).dot(bisector),
        )
    });
    let mut lower = [0_u32; 2];
    let mut upper = [0_u32; 2];
    for i in 0..N {
        for j in 0..N {
            for k in 0..N {
                let coordinate = |n| (f64::from(n) + 0.5) * step - half;
                let p = Vector::new(coordinate(i), coordinate(j), coordinate(k));
                let shared = below(p.dot(ns));
                let original = or(shared, and(below(p.dot(no[0])), below(p.dot(no[1]))));
                let closing = pairs.map(|(n, centre, bisector, axis, chord)| {
                    let q = p - axis * p.dot(axis);
                    let other = below(p.dot(n));
                    let triangle =
                        and(and(not(shared), not(other)), below(q.dot(bisector) - chord));
                    or(
                        or(shared, other),
                        and(triangle, not(below((q - centre).magnitude() - radius))),
                    )
                });
                for (index, bounds) in [original, and(and(closing[0], closing[1]), not(original))]
                    .into_iter()
                    .enumerate()
                {
                    lower[index] += u32::from(bounds.0);
                    upper[index] += u32::from(bounds.1);
                }
            }
        }
    }
    volumes[1] -= volumes[0];
    let voxel = step.powi(3);
    // Surface fits are held to the confusion distance. The cell's surface
    // area times that distance also covers the volume integral's roundoff.
    let slack = 24.0 * half * half * T.confusion();
    for i in 0..2 {
        let (lo, hi) = (f64::from(lower[i]) * voxel, f64::from(upper[i]) * voxel);
        assert!(
            (lo - slack..=hi + slack).contains(&volumes[i]),
            "cell {i}: {} outside [{lo}, {hi}]",
            volumes[i]
        );
    }
    assert!(
        lower[1] > 0,
        "the independent bounds must distinguish the fill from the original corner: {volumes:?}, {lower:?}, {upper:?}"
    );
}

/// Seams of two boxes fused at a slant, each asked with edges that share a
/// face or a corner with it, at radii whose ball runs off a narrow face
/// beside the seam over part of it, out of the solid: the face holds the
/// band up to its side, and past it the fill stands in the open. Where the
/// stretch the face holds and the side it is cut off at stand clear of
/// the other bands, the request rounds each edge as it rounds alone, and
/// where two edges meet at a corner, joins their bands there as it does at
/// a radius whose ball sits on every face: the volume it moves past the
/// sum of the edges' alone is the joint's, a figure similar at every
/// radius, so the same multiple of the radius cubed as at the small
/// radius (none where no two edges meet). Each edge's band is a cylinder
/// of the radius. Before, a band sharing a face or a corner with another
/// refused any station whose contact ran off. The third case's convex and
/// concave edges meet beside a concave edge left sharp, and it is refused
/// by name in either order.
#[test]
fn seams_whose_ball_runs_off_a_narrow_face_round_beside_other_edges() {
    type Case = ([BoxSpec; 2], f64, [([f64; 3], [f64; 3]); 3]);
    let cases: [Case; 3] = [
        (
            [
                (
                    (5.144767924468569, 3.6843403462125237, 5.478265583058404),
                    [
                        0.040725408140183994,
                        1.1759028267555878,
                        0.08755970996097018,
                    ],
                    [0.9838328245029522, 0.013585387533624958, 0.1785732641693722],
                    [
                        0.013366983769765866,
                        -0.9999077143644614,
                        0.0024262109013002825,
                    ],
                ),
                (
                    (2.7872430819209715, 5.593131485308893, 4.093961348667973),
                    [1.3838629232036737, -1.7681147967133555, -1.2376460015375836],
                    [
                        -0.10842466369396848,
                        -0.6938979548625345,
                        -0.7118635547212977,
                    ],
                    [0.0, -0.7160851137158388, 0.6980129725976262],
                ),
            ],
            0.17622609627015812,
            [
                (
                    [5.430422910097845, 1.250327187713556, 1.0658314771144384],
                    [
                        0.040725408140183994,
                        1.1759028267555878,
                        0.08755970996097018,
                    ],
                ),
                (
                    [1.3838629232036737, -3.3777329621511902, 0.3313495534380895],
                    [1.3395608932435068, -3.9514047856821333, 0.3233083924783367],
                ),
                (
                    [5.499192939443429, -3.8939659485774047, 1.078313769137444],
                    [6.157178343978747, -3.8939659485774047, -2.546795745642477],
                ),
            ],
        ),
        (
            [
                (
                    (4.56059405414047, 2.608008240519031, 3.616373802249933),
                    [-0.5905037726230247, 1.5269467266690486, 1.7342392936550177],
                    [-0.5754939441906246, 0.5790706314689187, -0.5774806697804751],
                    [0.0, -0.7061340232808163, -0.7080782027186316],
                ),
                (
                    (5.705406207536826, 2.8848003020225637, 3.647146141198268),
                    [
                        -0.31555980386827276,
                        0.22249462605571058,
                        -1.8477015290393783,
                    ],
                    [
                        0.09332918369567265,
                        -0.9142611888766942,
                        0.39422854029670795,
                    ],
                    [
                        -0.9956353064605029,
                        -0.08570131039831906,
                        0.03695432214655793,
                    ],
                ),
            ],
            0.1044192171700272,
            [
                (
                    [-4.804549889030571, -0.42444107729020486, -2.28530156903601],
                    [-4.64397785179561, -0.1500826582692517, -1.6870465644251569],
                ),
                (
                    [-4.583612141643999, -0.5519692138019097, -2.6333584733136597],
                    [-4.804549889030571, -0.42444107729020486, -2.28530156903601],
                ),
                (
                    [
                        -0.31555980386827276,
                        0.22249462605571058,
                        -1.8477015290393783,
                    ],
                    [
                        -0.31555980386827276,
                        -0.9197615843601998,
                        -4.4967246569708355,
                    ],
                ),
            ],
        ),
        (
            [
                (
                    (2.684090021065487, 2.633390532608403, 5.163412767583785),
                    [1.5092001940993658, -1.8865089410113338, -0.6590223727948175],
                    [
                        -0.9647644349774764,
                        -0.21552229564378922,
                        -0.15092953681444177,
                    ],
                    [0.15456190864841482, 0.0, -0.9879831053185876],
                ),
                (
                    (4.362859758220718, 4.57196667756723, 5.082472773745155),
                    [
                        -0.6143747615111983,
                        -1.1794547319438689,
                        -0.1797275912337768,
                    ],
                    [
                        -0.4427529526334064,
                        -0.5237146899300703,
                        -0.7277999357555968,
                    ],
                    [-0.8966436432242191, 0.2586046608998749, 0.35937975238799996],
                ),
            ],
            0.3107962123658068,
            [
                (
                    [1.9240582707394114, -1.8865089410113338, -3.3108579667617306],
                    [-2.655482818673303, -2.909549563988206, -4.027289864942038],
                ),
                (
                    [
                        -0.6143747615111983,
                        -1.1794547319438689,
                        -0.1797275912337768,
                    ],
                    [-0.6143747615111985, 2.531581507877077, -2.8501375461883995],
                ),
                (
                    [-2.8646545887657653, -3.5893226000241056, -4.060013084445304],
                    [-2.655482818673303, -2.909549563988206, -4.027289864942038],
                ),
            ],
        ),
    ];
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    // A radius whose ball sits on every face beside each edge.
    const SMALL: f64 = 0.05;
    for (k, (boxes, radius, ends)) in cases.into_iter().enumerate() {
        let mut model = ogeom_topo::Model::new();
        let part = fused_boxes(&mut model, boxes);
        let edges = edges_between(&model, &part, &ends);
        let volume = |model: &ogeom_topo::Model, shape: &ogeom_topo::Shape| {
            ogeom_algo::volume_properties(model, shape, fine, T)
                .unwrap()
                .mass
        };
        let before = volume(&model, &part);
        if k == 2 {
            // Two of its edges, a convex one and a concave one, meet at a
            // vertex whose third edge, left sharp, is concave: one patch
            // closes the corner between the two strips' ends (ADR 0001,
            // amendment "a signed corner beside a concave edge left sharp"),
            // valid and the same solid in either order.
            let mut got: Vec<u64> = Vec::new();
            for order in [edges.clone(), edges.iter().rev().cloned().collect()] {
                let mut own = model.clone();
                let rounded = ogeom_fillet::BlendRequest::new()
                    .round(order.iter().cloned(), SMALL)
                    .build(&mut own, &part, T)
                    .unwrap_or_else(|e| panic!("case {k}: {e}"));
                let diagnosis = ogeom_algo::check(&own, &rounded.shape, T).unwrap();
                assert!(diagnosis.is_valid(), "case {k}: {:?}", diagnosis.problems);
                got.push(volume(&own, &rounded.shape).to_bits());
            }
            assert_eq!(got[0], got[1], "case {k}: the two orders differ");
            continue;
        }
        // What the request moves past what its edges move alone, over the
        // cube of the radius, and the request's result.
        let past_alone = |r: f64| {
            let mut alone = 0.0;
            for (index, edge) in edges.iter().enumerate() {
                let mut own = model.clone();
                let rounded = ogeom_fillet::BlendRequest::new()
                    .round(std::slice::from_ref(edge).iter().cloned(), r)
                    .build(&mut own, &part, T)
                    .unwrap_or_else(|e| panic!("case {k}, radius {r}, alone: {e}"));
                let moved = volume(&own, &rounded.shape) - before;
                if (k == 0 && index != 1) || (k == 1 && index == 2) {
                    // A convex box edge's spandrel has the exact section
                    // r^2 (tan(turn/2) - turn/2) along the whole edge.
                    let faces =
                        ogeom_topo::ancestors_of(&model, &part, edge, ogeom_topo::ShapeType::Face)
                            .unwrap();
                    let normals: Vec<_> = faces
                        .iter()
                        .map(|f| ogeom_algo::face_normal(&model, f, T).unwrap().1)
                        .collect();
                    let turn = normals[0].dot(normals[1]).clamp(-1.0, 1.0).acos();
                    let (a, b) = ogeom_algo::edge_vertices(&model, edge).unwrap().unwrap();
                    let at = |v: &ogeom_topo::Shape| {
                        v.transform(model.datums())
                            .unwrap()
                            .apply(model.node(v).unwrap().data().as_vertex().unwrap().point)
                    };
                    let exact = r * r * ((turn / 2.0).tan() - turn / 2.0) * at(&a).distance(at(&b));
                    // Analytic strips and planes integrate within 1e-9 mm^3.
                    assert!(
                        (moved + exact).abs() < 1e-9,
                        "case {k}, edge {index}: removed {} against {exact}",
                        -moved
                    );
                }
                alone += moved;
            }
            let mut own = model.clone();
            let rounded = ogeom_fillet::BlendRequest::new()
                .round(edges.iter().cloned(), r)
                .build(&mut own, &part, T)
                .unwrap_or_else(|e| panic!("case {k}, radius {r}: {e}"));
            let diagnosis = ogeom_algo::check(&own, &rounded.shape, T).unwrap();
            assert!(
                diagnosis.is_valid(),
                "case {k}, radius {r}: {:?}",
                diagnosis.problems
            );
            let moved = volume(&own, &rounded.shape) - before;
            ((moved - alone) / r.powi(3), own, rounded)
        };
        let (small, _, _) = past_alone(SMALL);
        let (past, mut model, rounded) = past_alone(radius);
        if k == 1 {
            check_concave_pair_volume(&mut model, &part, &rounded.shape, &edges[..2], radius);
        } else {
            // Disjoint strips have no joint volume, at either radius.
            assert!(
                small.abs() < 1e-8 && past.abs() < 1e-8,
                "disjoint strips added a joint: {small}, {past}"
            );
        }
        assert!(
            (past - small).abs() < 1e-8,
            "case {k}: the request moved {past} r^3 past its edges alone, against {small} r^3 \
             where no ball runs off"
        );
        for (i, edge) in edges.iter().enumerate() {
            let mut bands = 0;
            for face in rounded.history.generated(edge) {
                let data = model.node(face).unwrap().data().as_face().unwrap();
                if let ogeom_geom::SurfaceGeometry::Cylinder(c) =
                    model.geometry().surface(data.surface).unwrap()
                {
                    assert!(
                        (c.cylinder().radius() - radius).abs() < 1e-9,
                        "case {k}, edge {i}: a band of radius {}",
                        c.cylinder().radius()
                    );
                    bands += 1;
                }
            }
            assert!(bands > 0, "case {k}, edge {i}: no band was generated");
        }
    }
}

/// A seam whose ball runs off a narrow face beside it, out of the solid,
/// asked with a seam of the other box that the face's side, past it,
/// runs into: the side where the band is cut off stands inside the other
/// band's strip on the face across, so the two would overlap there, and
/// the request is refused by name.
#[test]
fn a_seam_cut_off_at_a_side_inside_another_band_is_refused() {
    let mut model = ogeom_topo::Model::new();
    let part = fused_boxes(
        &mut model,
        [
            (
                (5.9160404347163045, 3.254850629456677, 5.970802965092705),
                [-0.3604819560823245, 0.943635206190399, -1.021863589795331],
                [-0.633212603031764, 0.772399405315172, 0.049406052569562674],
                [
                    -0.7739779062490982,
                    -0.6319211880221245,
                    -0.04042044986104332,
                ],
            ),
            (
                (2.284745648454085, 2.3437638219543424, 5.466460593451971),
                [0.7472006383165022, -1.52709554271196, 1.4027941278063039],
                [
                    -0.5471569166011463,
                    -0.3452972440454482,
                    -0.7624887683567179,
                ],
                [-0.8370300523968817, 0.22571683635702738, 0.4984301366986638],
            ),
        ],
    );
    let edges = edges_between(
        &model,
        &part,
        &[
            (
                [-1.1652001315225684, 0.08783504202937209, 2.0437900986036905],
                [-0.3604819560823245, 0.8052608620087015, 1.1414393983625462],
            ),
            (
                [-0.4678372350229485, 0.9355975097565485, 1.15945316946393],
                [-0.3604819560823245, 0.8203823875504161, 0.9050340041158873],
            ),
            (
                [-4.156211854557421, -0.7639026294606461, -2.5933997429770064],
                [-2.2438110847183506, -1.2796081891101871, -3.732185828857653],
            ),
        ],
    );
    let Err(ogeom_core::OgeomError::Construction(why)) = ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 0.23879960857102378)
        .build(&mut model, &part, T)
    else {
        panic!("a band cut off inside another band's strip was rounded");
    };
    assert!(
        why.to_string()
            .contains("two blends of the chain overlap across a face they share"),
        "{why}"
    );
}

/// Every edge of a 20 x 20 x 2 plate rounded: at radii 1.5 and 1.9 the
/// two bands on each 2 mm side need more than its width, so no rounding
/// exists and the request is refused, whether the plate is a box or a
/// prism of a square. The prism's top face is its bottom face placed up
/// the sweep, sharing the bottom's edges and vertices under a placement;
/// a side's top and bottom edges are then one edge in two places, and
/// were taken for corner mates meeting at a shared vertex and never
/// checked against each other. At radius 0.9 both plates round, to the
/// same volume.
#[test]
fn every_edge_of_a_thin_plate_overlaps_alike_built_as_box_or_prism() {
    use ogeom_math::{Direction, Vector};
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let volume = |model: &ogeom_topo::Model, solid: &ogeom_topo::Shape| {
        ogeom_algo::volume_properties(model, solid, fine, T)
            .unwrap()
            .mass
    };
    let plate = |model: &mut ogeom_topo::Model, prism: bool| {
        if prism {
            polygon_prism(
                model,
                &[
                    Point::new(0.0, 0.0, 0.0),
                    Point::new(20.0, 0.0, 0.0),
                    Point::new(20.0, 20.0, 0.0),
                    Point::new(0.0, 20.0, 0.0),
                ],
                Direction::Z,
                Vector::new(0.0, 0.0, 2.0),
            )
        } else {
            ogeom_algo::make_box(model, Frame::WORLD, (20.0, 20.0, 2.0), T)
                .unwrap()
                .shape
        }
    };
    let mut rounded = Vec::new();
    for prism in [false, true] {
        for radius in [1.5, 1.9] {
            let mut model = ogeom_topo::Model::new();
            let part = plate(&mut model, prism);
            let edges = ogeom_topo::explore_unique(&model, &part, ShapeType::Edge).unwrap();
            assert_eq!(edges.len(), 12);
            let Err(ogeom_core::OgeomError::Construction(why)) = ogeom_fillet::BlendRequest::new()
                .round(edges.iter().cloned(), radius)
                .build(&mut model, &part, T)
            else {
                panic!("a plate built as a prism {prism} rounded at {radius} past its width");
            };
            assert!(
                why.to_string()
                    .contains("two blends of the chain overlap across a face they share"),
                "{why}"
            );
        }
        let mut model = ogeom_topo::Model::new();
        let part = plate(&mut model, prism);
        let edges = ogeom_topo::explore_unique(&model, &part, ShapeType::Edge).unwrap();
        let done = ogeom_fillet::BlendRequest::new()
            .round(edges.iter().cloned(), 0.9)
            .build(&mut model, &part, T)
            .unwrap();
        rounded.push(volume(&model, &done.shape));
    }
    assert!(
        (rounded[0] - rounded[1]).abs() < 1e-6 * rounded[0],
        "{rounded:?}"
    );
}

/// A prism of the planar polygon `points`, square to `normal`, swept
/// along `sweep`.
fn polygon_prism(
    model: &mut ogeom_topo::Model,
    points: &[Point],
    normal: ogeom_math::Direction,
    sweep: ogeom_math::Vector,
) -> ogeom_topo::Shape {
    use ogeom_math::Plane;
    let wire = ogeom_algo::make_polygon(model, points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(points[0], normal),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(model, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(model, &face, sweep, T)
        .unwrap()
        .shape
}

/// The volume the step's foot round adds in
/// [`two_seams_resting_on_a_step_s_edge_from_either_side_round_as_alone`]:
/// the floor `z = 0`, the step's wall `y = 0` from `x = 1` to `x = 9`, its
/// top edge falling from `(1, 0, 1.7)` to `(9, 0, 0.5)`, rounded at 1. Where
/// the wall stands a radius or more tall the ball touches it, its centre
/// at `(x, 1, 1)` and its section the corner less the quarter circle;
/// past `x = 17/3`, where the wall is a radius tall, it rests on the top
/// edge (ADR 0001, section 13, question 8), its centre a radius over the
/// floor and a radius from the edge's line, at `y = sqrt(D)` with
/// `D = 1 - |q|^2 + (q . e)^2` for `q` from the edge's start and `e` its
/// direction. Each section is swept in the plane square to the centre's
/// path, clipped to the step's ends `x = 1` and `x = 9`.
fn step_band() -> f64 {
    use ogeom_math::Vector;
    let r = 1.0;
    let caps = [(-Vector::X, -1.0), (Vector::X, 9.0)];
    let start = Point::new(1.0, 0.0, 1.7);
    let e = Vector::new(8.0, 0.0, -1.2) / 8.0f64.hypot(1.2);
    let switch = 1.0 + 0.7 / 0.15;
    // Touching the wall: the quarter circle's corner, x from the step's
    // start (a cap square to the seam) to the switch.
    let wall = |x: f64| {
        let c = Point::new(x, r, r);
        clipped_section(
            &caps,
            (c, Vector::X, Vector::ZERO),
            [
                Point::new(x, 0.0, 0.0),
                c - Vector::Z * r,
                c - Vector::Y * r,
            ],
            r,
        )
        .1
    };
    // Resting on the edge: the centre, its first and second derivatives
    // in `x`, in closed form.
    let edge = |x: f64| {
        let u = x - 1.0;
        let k = u * e.x - 0.7 * e.z;
        let d = 1.0 - u * u - 0.49 + k * k;
        let (dd, ddd) = (-2.0 * u + 2.0 * k * e.x, -2.0 + 2.0 * e.x * e.x);
        let y = d.sqrt();
        let y1 = dd / (2.0 * y);
        let y2 = ddd / (2.0 * y) - dd * dd / (4.0 * y * y * y);
        let c = Point::new(x, y, r);
        let foot = start + e * (c - start).dot(e);
        clipped_section(
            &caps,
            (c, Vector::new(1.0, y1, 0.0), Vector::new(0.0, y2, 0.0)),
            [Point::new(x + y * y1, 0.0, 0.0), c - Vector::Z * r, foot],
            r,
        )
    };
    let mut last = 9.0;
    while edge(last).0 > 0.0 {
        last += 1e-3;
    }
    adaptive(&wall, 1.0, switch) + adaptive(&|x| edge(x).1, switch, last)
}

/// A step on a floor, its top sloping down along x, and a block standing
/// on the step, its face slanting toward the step's edge: two concave
/// seams sharing no face and no vertex, the step's foot on the floor and
/// the block's foot on the step. Each stands under the radius over part
/// of its length, the step's wall in height and the step's top beside the
/// block in width, so each ball rests on the step's front top edge there
/// (ADR 0001, section 13, question 8), one from in front, one from above.
/// The step's foot adds its exact swept fill ([`step_band`]), and the two
/// asked together add what each adds alone less what their fills share,
/// with the block close to the step's edge and set back from it.
#[test]
fn two_seams_resting_on_a_step_s_edge_from_either_side_round_as_alone() {
    use ogeom_math::{Direction, Vector};
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let radius = 1.0;
    // The step's height at its ends, and the step's top's width beside
    // the block at the block's ends.
    let step = (1.7, 0.5);
    let volume = |model: &ogeom_topo::Model, solid: &ogeom_topo::Shape| {
        ogeom_algo::volume_properties(model, solid, fine, T)
            .unwrap()
            .mass
    };
    let want = step_band();
    for beside in [(1.7, 0.5), (3.0, 2.5)] {
        let mut model = ogeom_topo::Model::new();
        let floor = polygon_prism(
            &mut model,
            &[
                Point::new(0.0, -6.0, -1.0),
                Point::new(10.0, -6.0, -1.0),
                Point::new(10.0, 6.0, -1.0),
                Point::new(0.0, 6.0, -1.0),
            ],
            Direction::Z,
            Vector::new(0.0, 0.0, 1.0),
        );
        let raised = polygon_prism(
            &mut model,
            &[
                Point::new(1.0, 0.0, -0.5),
                Point::new(9.0, 0.0, -0.5),
                Point::new(9.0, 0.0, step.1),
                Point::new(1.0, 0.0, step.0),
            ],
            Direction::Y,
            Vector::new(0.0, -5.0, 0.0),
        );
        let block = polygon_prism(
            &mut model,
            &[
                Point::new(2.0, -beside.0, 0.0),
                Point::new(2.0, -4.0, 0.0),
                Point::new(8.0, -4.0, 0.0),
                Point::new(8.0, -beside.1, 0.0),
            ],
            Direction::Z,
            Vector::new(0.0, 0.0, 3.0),
        );
        let part = ogeom_bool::fuse(&mut model, &floor, &raised, T)
            .unwrap()
            .shape;
        let part = ogeom_bool::fuse(&mut model, &part, &block, T)
            .unwrap()
            .shape;
        let before = volume(&model, &part);
        let foot = edge_with_midpoint(&model, &part, Point::new(5.0, 0.0, 0.0));
        let top = f64::midpoint(step.0, step.1);
        let width = f64::midpoint(beside.0, beside.1);
        let seat = edge_with_midpoint(&model, &part, Point::new(5.0, -width, top));
        let mut fills = Vec::new();
        let mut added = Vec::new();
        for edge in [&foot, &seat] {
            let alone = ogeom_fillet::BlendRequest::new()
                .round([edge.clone()], radius)
                .build(&mut model, &part, T)
                .unwrap();
            let diagnosis = ogeom_algo::check(&model, &alone.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            added.push(volume(&model, &alone.shape) - before);
            fills.push(
                ogeom_bool::cut(&mut model, &alone.shape, &part, T)
                    .unwrap()
                    .shape,
            );
        }
        // The band is fitted within 1e-8 of its balls, under a unit of
        // area: the fill to a part in a million.
        assert!(
            (added[0] - want).abs() <= want * 1e-6,
            "the step's band added {} against {want}",
            added[0]
        );
        let common = ogeom_bool::common(&mut model, &fills[0], &fills[1], T)
            .unwrap()
            .shape;
        let shared = volume(&model, &common);
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([foot.clone(), seat.clone()], radius)
            .build(&mut model, &part, T)
            .unwrap();
        let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let both = volume(&model, &rounded.shape) - before;
        // The same bands either way, to the volume's own reading.
        assert!(
            (both - (added[0] + added[1] - shared)).abs() < 1e-8,
            "the two bands added {both} against {added:?} alone, sharing {shared}"
        );
    }
}

/// A round wider than a strip beside its edge takes the strip off whole:
/// the corner of a prism, cut by a narrow bevel, rounded on either of the
/// bevel's edges at a radius whose ball no longer touches the bevel. No
/// ball touches the edge's own two faces, and the ball touching the faces
/// either side of the bevel holds the bevel in the corner it takes off. The
/// prism is then its unbevelled profile with the corner rounded: the
/// profile's area less `r^2 (cot(a/2) - (pi - a)/2)` at a corner of
/// interior angle `a`, whatever the bevel, run along the depth.
///
/// Two profiles: a square bevelled across its corner (a chamfer), and an
/// oblique apex cut off by a narrow top. Each bevel edge rounded alone.
#[test]
fn a_round_wider_than_a_bevel_beside_it_takes_the_bevel_off_whole() {
    use core::f64::consts::PI;
    use ogeom_math::Vector;
    let depth = 2.0;
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    // (profile, its area unbevelled, the corner, the two walls from it,
    // the bevel's two ends, radii)
    let c = 0.1;
    let t = 0.05;
    type Case = (
        Vec<(f64, f64)>,
        f64,
        (f64, f64),
        [(f64, f64); 2],
        [(f64, f64); 2],
        [f64; 2],
    );
    let cases: [Case; 2] = [
        (
            vec![
                (0.0, 0.0),
                (2.0, 0.0),
                (2.0, 2.0 - c),
                (2.0 - c, 2.0),
                (0.0, 2.0),
            ],
            4.0,
            (2.0, 2.0),
            [(0.0, 2.0), (2.0, 0.0)],
            [(2.0 - c, 2.0), (2.0, 2.0 - c)],
            [0.5, 1.0],
        ),
        (
            vec![
                (0.0, 0.0),
                (4.0, 0.0),
                (1.0 + 1.5 * t, 2.0 - t),
                (1.0 - 0.5 * t, 2.0 - t),
            ],
            4.0,
            (1.0, 2.0),
            [(0.0, 0.0), (4.0, 0.0)],
            [(1.0 - 0.5 * t, 2.0 - t), (1.0 + 1.5 * t, 2.0 - t)],
            [0.5, 0.8],
        ),
    ];
    for (profile, area, corner, walls, bevel, radii) in &cases {
        let apex = Point::new(0.0, corner.0, corner.1);
        let to_feet = walls.map(|(y, z)| Point::new(0.0, y, z) - apex);
        let interior =
            (to_feet[0].dot(to_feet[1]) / (to_feet[0].magnitude() * to_feet[1].magnitude())).acos();
        // Each wall's plane: through the apex, square to the profile plane.
        let planes = to_feet.map(|foot| {
            let n = Vector::X.cross(foot);
            (apex, n * (1.0 / n.magnitude()))
        });
        let bevel_normal = {
            let (a, b) = (bevel[0], bevel[1]);
            let n = Vector::X.cross(Vector::new(0.0, b.0 - a.0, b.1 - a.1));
            n * (1.0 / n.magnitude())
        };
        for &radius in radii {
            let want = (area
                - radius * radius * (1.0 / (interior / 2.0).tan() - (PI - interior) / 2.0))
                * depth;
            for &(y, z) in bevel {
                let mut model = ogeom_topo::Model::new();
                let prism = profile_prism(&mut model, profile, depth);
                let edge = edge_with_midpoint(&model, &prism, Point::new(-depth / 2.0, y, z));
                let rounded = ogeom_fillet::BlendRequest::new()
                    .round([edge.clone()], radius)
                    .build(&mut model, &prism, T)
                    .unwrap_or_else(|e| panic!("radius {radius} at ({y}, {z}): {e}"));
                let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
                assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
                let got = ogeom_algo::volume_properties(&model, &rounded.shape, fine, T)
                    .unwrap()
                    .mass;
                assert!(
                    (got - want).abs() < 1e-6,
                    "radius {radius} at ({y}, {z}): {got} against {want}"
                );
                // The bevel is gone: no face of the result lies on its
                // plane.
                for face in
                    explore(&model, &rounded.shape, Filter::OfType(ShapeType::Face)).unwrap()
                {
                    let data = model.node(&face).unwrap().data().as_face().unwrap();
                    if let ogeom_geom::SurfaceGeometry::Plane(plane) =
                        model.geometry().surface(data.surface).unwrap()
                    {
                        let n = plane.plane().normal().vector();
                        let off = (plane.plane().frame().origin() - Point::new(0.0, y, z))
                            .dot(bevel_normal);
                        assert!(
                            n.cross(bevel_normal).magnitude() > 1e-6 || off.abs() > 1e-6,
                            "radius {radius} at ({y}, {z}): a face stands on the bevel"
                        );
                    }
                }
                // The round: a cylinder of the radius along the edge,
                // its axis the radius off both walls.
                let mut cylinders = 0;
                for face in rounded.history.generated(&edge) {
                    let data = model.node(face).unwrap().data().as_face().unwrap();
                    let ogeom_geom::SurfaceGeometry::Cylinder(cyl) =
                        model.geometry().surface(data.surface).unwrap()
                    else {
                        continue;
                    };
                    let placed = face.transform(model.datums()).unwrap();
                    let axis = cyl.cylinder().axis();
                    let origin = placed.apply(axis.location);
                    let direction = placed.apply_vector(axis.direction.vector());
                    assert!(
                        (cyl.cylinder().radius() - radius).abs() < 1e-9
                            && direction.cross(Vector::X).magnitude() < 1e-9,
                        "a band of radius {} along {direction:?}",
                        cyl.cylinder().radius()
                    );
                    for (on, normal) in planes {
                        let off = (origin - on).dot(normal).abs();
                        assert!(
                            (off - radius).abs() < 1e-9,
                            "the ball's centre stands {off} off a wall, not {radius}"
                        );
                    }
                    cylinders += 1;
                }
                assert!(cylinders > 0, "radius {radius} at ({y}, {z}): no band");
            }
        }
    }
}

/// A disc of radius `big` at the top about the origin, two high, its drum
/// drafted by `k` over the height so its foot stands out (a cone; a
/// cylinder at zero), up to its chord `y = c` at the top, that wall drafted
/// by `d` over the height so its foot stands out (overhanging for a
/// negative `d`): the block, and its chord's top crease.
fn d_shaped_block(
    model: &mut ogeom_topo::Model,
    (big, k): (f64, f64),
    c: f64,
    d: f64,
) -> (ogeom_topo::Shape, ogeom_topo::Shape) {
    use ogeom_math::{Direction, Vector};
    let disc = if k == 0.0 {
        ogeom_algo::make_cylinder(model, Frame::WORLD, big, 2.0, T)
    } else {
        ogeom_algo::make_cone(model, Frame::WORLD, 2.0_f64.mul_add(k, big), big, 2.0, T)
    }
    .unwrap()
    .shape;
    // The box past the chord's wall, forty a side.
    let normal = Vector::new(0.0, 1.0, d) * (1.0 / d.hypot(1.0));
    let across = normal.cross(Vector::X);
    let frame = Frame::new(
        Point::new(0.0, c, 2.0) - Vector::X * 20.0 - across * 20.0,
        Direction::new(normal, T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let past = ogeom_algo::make_box(model, frame, (40.0, 40.0, 40.0), T)
        .unwrap()
        .shape;
    let cut = ogeom_bool::cut(model, &disc, &past, T).unwrap().shape;
    let solid = explore(model, &cut, Filter::OfType(ShapeType::Solid)).unwrap()[0].clone();
    let edge = edge_with_midpoint(model, &solid, Point::new(0.0, c, 2.0));
    (solid, edge)
}

/// A round on the chord's top crease of a D-shaped block, a disc up to a
/// chord, the chord's wall square, drafted, or overhanging, the drum's wall
/// upright or drafted either way (a cone): at each end the drum cuts the
/// crease's corner away obliquely, and the band runs on along the chord's
/// line until its whole section has left the drum, the cut trimming it
/// there. A point of the section a distance `w` across from the drum's
/// axis, at a height where the drum's radius is `R`, then takes the drum's
/// chord through it, `2 sqrt(R^2 - w^2)`, summed over the section a column
/// at a time. Capped square at the vertices instead, the band left what of
/// its section the drum still holds past them standing, and on a drafted
/// chord wall, whose ball touches it outside the drum there, the cut
/// refused. Beside a cone the band was capped so; with the cone and the
/// chord wall drafted alike, their seam a parabola, the contact on the wall
/// crossing the cone on that seam read as off the cone, and the band was
/// capped again.
#[test]
fn a_round_on_a_chord_runs_out_across_the_drum_at_both_ends() {
    let (big, c, radius) = (2.5_f64, 0.5, 0.5);
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    // The drum's chord through a section point, integrated over heights
    // `z0` to `z1` at an offset `w` from the axis: the drum's radius is
    // `R(z) = big + k (2 - z)`, and `f` is an antiderivative of
    // `sqrt(R^2 - w^2)` in `R`.
    let chords = |k: f64, w: f64, (z0, z1): (f64, f64)| -> f64 {
        if z1 <= z0 {
            return 0.0;
        }
        if k == 0.0 {
            return 2.0 * big.mul_add(big, -w * w).sqrt() * (z1 - z0);
        }
        let f = |r: f64| {
            let s = r.mul_add(r, -w * w).max(0.0).sqrt();
            r.mul_add(s, -w * w * (r + s).ln()) / 2.0
        };
        let at = |z: f64| k.mul_add(2.0 - z, big);
        2.0 * (f(at(z0)) - f(at(z1))) / k
    };
    for (k, d) in [
        (0.0_f64, 0.1_f64),
        (0.0, 0.0),
        (0.0, -0.1),
        (0.1, 0.1),
        (0.1, 0.0),
        (0.1, -0.1),
        (-0.1, 0.1),
        (-0.1, 0.0),
        (-0.1, -0.1),
    ] {
        // The section in the plane square to the chord, as (y, z): the
        // corner the top and the wall make, outside the ball.
        let top = (0.0, 1.0);
        let wall = (1.0 / d.hypot(1.0), d / d.hypot(1.0));
        let setback = radius / (1.0 + top.0 * wall.0 + top.1 * wall.1);
        let ball = (
            c - (top.0 + wall.0) * setback,
            2.0 - (top.1 + wall.1) * setback,
        );
        let corner = [
            (c, 2.0),
            (ball.0 + top.0 * radius, ball.1 + top.1 * radius),
            ball,
            (ball.0 + wall.0 * radius, ball.1 + wall.1 * radius),
        ];
        // Each column of the section across the chord: the corner's
        // quadrilateral there, less the ball.
        let (y0, y1) = corner
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(p.0), b.max(p.0)));
        let n = 20_000;
        let dy = (y1 - y0) / f64::from(n);
        let mut want = 0.0;
        for i in 0..n {
            let y = (f64::from(i) + 0.5).mul_add(dy, y0);
            let (mut lo, mut hi) = (f64::MAX, f64::MIN);
            for j in 0..4 {
                let (a, b) = (corner[j], corner[(j + 1) % 4]);
                if (a.0 - y) * (b.0 - y) <= 0.0 && (b.0 - a.0).abs() > f64::EPSILON {
                    let z = (b.1 - a.1).mul_add((y - a.0) / (b.0 - a.0), a.1);
                    (lo, hi) = (lo.min(z), hi.max(z));
                }
            }
            let reach = radius.mul_add(radius, -(y - ball.0).powi(2));
            want += if reach > 0.0 {
                let h = reach.sqrt();
                chords(k, y, (lo, hi.min(ball.1 - h))) + chords(k, y, (lo.max(ball.1 + h), hi))
            } else {
                chords(k, y, (lo, hi))
            };
        }
        want *= dy;
        let mut model = ogeom_topo::Model::new();
        let (solid, edge) = d_shaped_block(&mut model, (big, k), c, d);
        let before = ogeom_algo::volume_properties(&model, &solid, fine, T)
            .unwrap()
            .mass;
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([edge.clone()], radius)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom_algo::check(&model, &rounded, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let removed = before
            - ogeom_algo::volume_properties(&model, &rounded, fine, T)
                .unwrap()
                .mass;
        assert!(
            (removed - want).abs() < 1e-6,
            "drum draft {k}, chord draft {d}: {removed} against {want}"
        );
    }
}

/// A floor edge whose wall carries a boss along part of it, the boss's
/// underside 0.2 over the floor: there the wall reaches no higher than
/// that, and the round of radius 0.5 touches the wall's plane 0.3 inside
/// the material, under the boss. The round keeps its surface and the boss
/// is trimmed by it, as the mainstream systems build it (ADR 0001,
/// amendment "M5c, non-local rounds keep their surfaces": a convex round's
/// radius maintained and the adjacent geometry trimmed): the spandrel runs
/// on under the boss. Valid, the block
/// and the boss less the spandrel `(1 - pi/4) r^2` along the block's 10.
#[test]
fn a_round_whose_ball_would_touch_the_wall_inside_a_boss_keeps_its_surface() {
    use ogeom_math::Direction;
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(-4.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (4.0, 10.0, 4.0),
        T,
    )
    .unwrap()
    .shape;
    let boss = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(0.0, 6.0, 0.2), Direction::Z, Direction::X, T).unwrap(),
        (2.0, 3.0, 2.8),
        T,
    )
    .unwrap()
    .shape;
    let part = ogeom_bool::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let edge = edge_with_midpoint(&model, &part, Point::new(0.0, 5.0, 0.0));
    let built = ogeom_fillet::BlendRequest::new()
        .round([edge.clone()], 0.5)
        .build(&mut model, &part, T)
        .unwrap();
    let found = ogeom_algo::check(&model, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!built.history.generated(&edge).is_empty(), "the strip");
    let want = 160.0 + 2.0 * 3.0 * 2.8 - (1.0 - core::f64::consts::FRAC_PI_4) * 0.25 * 10.0;
    let got =
        ogeom_algo::volume_properties(&model, &built.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// A 10 mm cube with all twelve edges rounded at radius 1 is the 8 mm cube
/// swept by the ball: twelve quarter cylinders, eight sphere octants and the
/// six trimmed faces. Each blend's sections meet its neighbours' arc edges
/// tangentially, so every one of those meetings is a line touching a circle.
#[test]
fn a_cube_rounded_on_every_edge_is_the_cube_swept_by_the_ball() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let edges = ogeom_topo::explore_unique(&model, &block, ShapeType::Edge).unwrap();
    let result = ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 1.0)
        .build(&mut model, &block, T)
        .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let faces = ogeom_topo::explore_unique(&model, &result.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 6 + 12 + 8);

    let (side, r, pi) = (8.0, 1.0, core::f64::consts::PI);
    let exact = side * side * side
        + 6.0 * side * side * r
        + 3.0 * pi * side * r * r
        + 4.0 / 3.0 * pi * r * r * r;
    let props =
        ogeom_algo::volume_properties(&model, &result.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap();
    assert!(
        (props.mass - exact).abs() < 1e-6,
        "rounded cube volume {} against {exact}",
        props.mass
    );
}

/// A 10 mm cube with its vertical edges rounded at radius 2, then its top
/// loop at radius 1: the second round's cross-section swept along the
/// rounded square, straight along the four sides and turned about each
/// corner's axis (Pappus). Each corner's toroidal blend rests against the
/// side faces' planes at one point.
#[test]
fn the_top_loop_of_a_block_with_rounded_verticals_rounds_on_the_turns() {
    let mut model = ogeom_topo::Model::new();
    let (side, wall, top) = (10.0, 2.0, 1.0);
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (side, side, side), T)
        .unwrap()
        .shape;
    let ends = |model: &ogeom_topo::Model, e: &ogeom_topo::Shape| {
        let (a, b) = ogeom_algo::edge_vertices(model, e).unwrap().unwrap();
        let p = |v: &ogeom_topo::Shape| model.node(v).unwrap().data().as_vertex().unwrap().point;
        (p(&a), p(&b))
    };
    let verticals: Vec<_> = ogeom_topo::explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ends(&model, e);
            (a.z - b.z).abs() > side / 2.0
        })
        .collect();
    assert_eq!(verticals.len(), 4);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(verticals.iter().cloned(), wall)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let loop_edges: Vec<_> = ogeom_topo::explore_unique(&model, &rounded, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ends(&model, e);
            (a.z - side).abs() < 1e-9 && (b.z - side).abs() < 1e-9
        })
        .collect();
    assert_eq!(loop_edges.len(), 8, "four sides and four quarter turns");
    let result = ogeom_fillet::BlendRequest::new()
        .round(loop_edges.iter().cloned(), top)
        .build(&mut model, &rounded, T)
        .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let faces = ogeom_topo::explore_unique(&model, &result.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 6 + 4 + 8);

    let pi = core::f64::consts::PI;
    let section = (1.0 - pi / 4.0) * top * top;
    let centroid = (10.0 - 3.0 * pi) / (12.0 - 3.0 * pi) * top;
    let block = side * side * side - 4.0 * (4.0 - pi) * wall * wall / 4.0 * side;
    let straight = 4.0 * (side - 2.0 * wall) * section;
    let turns = 2.0 * pi * (wall - centroid) * section;
    let exact = block - straight - turns;
    let props =
        ogeom_algo::volume_properties(&model, &result.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap();
    assert!(
        (props.mass - exact).abs() < 1e-6,
        "volume {} against {exact}",
        props.mass
    );
}

/// The bevelled square of `a_round_wider_than_a_bevel_beside_it_takes_the_bevel_off_whole`,
/// its prism built long and cut to the slab between two parallel planes
/// slanted 20 degrees about `z`, `x = k y - 7` and `x = k y - 3`: the
/// bevel's ends are not square to it. Rounded on either bevel edge at a
/// radius whose ball no longer touches the bevel, the corner the ball takes
/// off is cut back to the slanted ends, and every line along the edge
/// between them is 4 long: the prism keeps its unbevelled profile less the
/// rounded corner, `r^2 (cot(a/2) - (pi - a)/2)` at the right angle, times
/// 4.
#[test]
fn a_round_wider_than_a_bevel_takes_it_off_between_slanted_ends() {
    use core::f64::consts::PI;
    use ogeom_math::{Direction, Frame, Vector};
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let c = 0.1;
    let profile = [
        (0.0, 0.0),
        (2.0, 0.0),
        (2.0, 2.0 - c),
        (2.0 - c, 2.0),
        (0.0, 2.0),
    ];
    let k = 20.0_f64.to_radians().tan();
    let along = Direction::new(Vector::new(k, 1.0, 0.0), T).unwrap();
    // The box's own y, `z` across `along`, points to lesser `x`.
    let across = Vector::new(1.0, -k, 0.0) * (1.0 / k.hypot(1.0));
    for radius in [0.5, 1.0] {
        let want = (4.0 - radius * radius * (1.0 - (PI - PI / 2.0) / 2.0)) * 4.0;
        for (y, z) in [(2.0 - c, 2.0), (2.0, 2.0 - c)] {
            let mut model = ogeom_topo::Model::new();
            let mut prism = profile_prism(&mut model, &profile, 10.0);
            // The half-spaces past each slanted end: `x < k y - 7` and
            // `x > k y - 3`, boxes turned about z.
            for (through, side) in [(-7.0, -1.0), (-3.0, 1.0)] {
                let origin = Point::new(through, 0.0, -50.0)
                    + along.vector() * -100.0
                    + across * if side < 0.0 { 0.0 } else { 100.0 };
                let frame = Frame::new(origin, Direction::Z, along, T).unwrap();
                let cutter = ogeom_algo::make_box(&mut model, frame, (200.0, 100.0, 100.0), T)
                    .unwrap()
                    .shape;
                prism = ogeom_bool::cut(&mut model, &prism, &cutter, T)
                    .unwrap()
                    .shape;
            }
            let before = ogeom_algo::volume_properties(&model, &prism, fine, T)
                .unwrap()
                .mass;
            assert!(
                (before - (4.0 - c * c / 2.0) * 4.0).abs() < 1e-9,
                "the slab holds {before}"
            );
            let edge = edge_with_midpoint(&model, &prism, Point::new(k * y - 5.0, y, z));
            let rounded = ogeom_fillet::BlendRequest::new()
                .round([edge.clone()], radius)
                .build(&mut model, &prism, T)
                .unwrap_or_else(|e| panic!("radius {radius} at ({y}, {z}): {e}"));
            let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            let got = ogeom_algo::volume_properties(&model, &rounded.shape, fine, T)
                .unwrap()
                .mass;
            eprintln!("radius {radius} at ({y}, {z}): {got} against {want}");
            assert!(
                (got - want).abs() < 1e-6,
                "radius {radius} at ({y}, {z}): {got} against {want}"
            );
        }
    }
}

/// A drum of radius 5 cut flat at x = 3: its top rim is an arc ending on
/// the flat obliquely at (3, ±4, 10). Rounded alone, the ball rolls on
/// past each end through the corner it still finds in the solid while its
/// contact on the top stands on the top, so the round takes the ball's
/// corner region (the meridian square beyond the ball's arc, at every
/// angle) where it lies in the solid, x <= 3: no sliver of sharp crease
/// stays between a cap and the flat. That region integrated in closed
/// form across the meridian (rho = c + r sin t, its height over the arc
/// r (1 - cos t)) and by Simpson and midpoint over t and the angle.
#[test]
fn a_rim_arc_ending_obliquely_on_a_flat_rounds_on_past_its_ends() {
    let mut model = ogeom_topo::Model::new();
    let frame = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point::new(x, y, z),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap()
    };
    let drum = ogeom_algo::make_cylinder(&mut model, frame(0.0, 0.0, 0.0), 5.0, 10.0, T)
        .unwrap()
        .shape;
    let away = ogeom_algo::make_box(&mut model, frame(3.0, -10.0, -1.0), (10.0, 20.0, 12.0), T)
        .unwrap()
        .shape;
    let flat = ogeom_bool::cut(&mut model, &drum, &away, T).unwrap().shape;
    let rim = ogeom_topo::explore_unique(&model, &flat, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, e, T)
                .unwrap()
                .unwrap();
            (0..=64).any(|i| {
                ogeom_geom::Curve3d::point_at(&c, a + (b - a) * f64::from(i) / 64.0, T)
                    .unwrap()
                    .distance(Point::new(-5.0, 0.0, 10.0))
                    < 1e-6
            })
        })
        .unwrap();
    let volume = |model: &ogeom_topo::Model, shape: &ogeom_topo::Shape| {
        ogeom_algo::volume_properties(
            model,
            shape,
            ogeom_mesh::Deflection::with_chord(1e-3).unwrap(),
            T,
        )
        .unwrap()
        .mass
    };
    let given = volume(&model, &flat);
    for r in [0.5, 1.0, 1.5] {
        let c = 5.0 - r;
        let turns = 40_000_u32;
        let step = core::f64::consts::TAU / f64::from(turns);
        let mut exact = 0.0;
        for k in 0..turns {
            let cos = ((f64::from(k) + 0.5) * step).cos();
            let rho_max = if cos > 0.0 { (3.0 / cos).min(5.0) } else { 5.0 };
            if rho_max <= c {
                continue;
            }
            let t_max = ((rho_max - c) / r).min(1.0).asin();
            let n = 2000_u32;
            let dt = t_max / f64::from(n);
            let f = |t: f64| (c + r * t.sin()) * r * (1.0 - t.cos()) * r * t.cos();
            let mut sum = f(0.0) + f(t_max);
            for i in 1..n {
                sum += f(dt * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
            }
            exact += sum * dt / 3.0 * step;
        }
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([rim.clone()], r)
            .build(&mut model, &flat, T)
            .unwrap();
        let diagnosis = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let removed = given - volume(&model, &rounded.shape);
        assert!(
            (removed - exact).abs() < exact * 1e-4,
            "at radius {r} the round takes {removed}, the ball's corner {exact}"
        );
    }
}

/// A round down the ridge of a box's two leaning top faces, `x + z = 10`
/// and `y + z = 10`, from the top face to the corner where its two faces
/// meet the walls `x = 10` and `y = 10`, the walls' edge left sharp: the
/// strip carried on past that corner is cut by both walls' planes, and
/// takes the vertical edge's top with it. The removed volume is the
/// strip's section (the corner between the faces outside the ball's arc)
/// swept along the ridge and clipped to the box's planes at every station,
/// the top's at one end and the walls' at the other.
#[test]
fn a_round_into_a_corner_of_two_walls_left_sharp_is_cut_by_both() {
    use ogeom_math::{Direction, Vector};
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let caps = [
        (Vector::X, 10.0),
        (Vector::Y, 10.0),
        (Vector::Z, 10.0),
        (-Vector::X, 10.0),
        (-Vector::Y, 10.0),
        (-Vector::Z, 10.0),
    ];
    for radius in [0.5, 1.0, 2.0] {
        let mut model = ogeom_topo::Model::new();
        let base = ogeom_algo::make_box(
            &mut model,
            Frame::new(
                Point::new(-10.0, -10.0, -10.0),
                Direction::Z,
                Direction::X,
                T,
            )
            .unwrap(),
            (20.0, 20.0, 20.0),
            T,
        )
        .unwrap()
        .shape;
        let mut solid = base;
        for (nx, ny) in [(1.0, 0.0), (0.0, 1.0)] {
            let normal = Vector::new(nx, ny, 1.0);
            let across = Vector::new(-ny, nx, 0.0);
            let side = normal.cross(across) / normal.cross(across).magnitude();
            let corner = Point::new(0.0, 0.0, 10.0) - across * 40.0 - side * 40.0;
            let frame = Frame::new(
                corner,
                Direction::new(normal, T).unwrap(),
                Direction::new(across, T).unwrap(),
                T,
            )
            .unwrap();
            let away = ogeom_algo::make_box(&mut model, frame, (80.0, 80.0, 40.0), T)
                .unwrap()
                .shape;
            solid = ogeom_bool::cut(&mut model, &solid, &away, T).unwrap().shape;
        }
        let before = ogeom_algo::volume_properties(&model, &solid, fine, T)
            .unwrap()
            .mass;
        let ridge = edge_with_midpoint(&model, &solid, Point::new(5.0, 5.0, 5.0));
        let rounded = ogeom_fillet::BlendRequest::new()
            .round([ridge.clone()], radius)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom_algo::check(&model, &rounded, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
        let removed = before
            - ogeom_algo::volume_properties(&model, &rounded, fine, T)
                .unwrap()
                .mass;
        // The faces' outward normals turn a sixth of a turn apart, so the
        // ball's centre stands r / sin(60°) in from the ridge, along the
        // two normals' bisector.
        let (na, nb) = (
            Vector::new(1.0, 0.0, 1.0) / 2.0f64.sqrt(),
            Vector::new(0.0, 1.0, 1.0) / 2.0f64.sqrt(),
        );
        let e = Vector::new(1.0, 1.0, -1.0) / 3.0f64.sqrt();
        let inward = -(na + nb) / (na + nb).magnitude();
        let offset = inward * (radius / (core::f64::consts::PI / 3.0).sin());
        let start = Point::new(0.0, 0.0, 10.0);
        let section = |s: f64| {
            let x = start + e * s;
            let c = x + offset;
            clipped_section(
                &caps,
                (c, e, Vector::ZERO),
                [x, c + na * radius, c + nb * radius],
                radius,
            )
            .1
        };
        let want = adaptive(&section, -10.0, 30.0);
        assert!(
            (removed - want).abs() < 1e-5 * want,
            "radius {radius}: the round took {removed} against {want}"
        );
    }
}
