//! A tapered prism's history against the taper's definition: each profile
//! edge generates one wall of the solid itself, found by its surface, on
//! the plane through that edge leaning out by the taper, and the caps
//! carry the sweep's bottom and top roles on the profile's plane and the
//! far one.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::sweep::roles::{SWEEP_BOTTOM, SWEEP_SIDE, SWEEP_TOP};
use ogeom_algo::{face_normal, make_face, make_polygon, make_prism_tapered};
use ogeom_core::Tolerances;
use ogeom_geom::{PlaneSurface, SurfaceGeometry};
use ogeom_math::{Frame, Plane, Point, Vector};
use ogeom_topo::{Filter, Model, Shape, ShapeType, SurfaceId, explore, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The surface a face stands on, as the model stores it.
fn surface_of(model: &Model, face: &Shape) -> SurfaceId {
    model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
        .expect("a face holds its surface")
}

#[test]
fn a_tapered_prism_traces_each_wall_to_its_edge_and_its_caps_to_the_profile() {
    let (width, depth, height) = (20.0, 10.0, 10.0);
    let taper = 5.0_f64.to_radians();
    let mut model = Model::new();
    let corners = [(0.0, 0.0), (width, 0.0), (width, depth), (0.0, depth)]
        .map(|(x, y)| Point::new(x, y, 0.0));
    let wire = make_polygon(&mut model, &corners, true, T).unwrap().shape;
    let surface: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let profile = make_face(&mut model, surface, &[wire], T).unwrap().shape;
    let built = make_prism_tapered(
        &mut model,
        &profile,
        Vector::new(0.0, 0.0, height),
        taper,
        T,
    )
    .unwrap();
    let solid = built.shape.clone();
    let faces = explore_unique(&model, &solid, ShapeType::Face).unwrap();
    let face_on = |id: SurfaceId| -> Shape {
        let found: Vec<&Shape> = faces
            .iter()
            .filter(|f| surface_of(&model, f) == id)
            .collect();
        assert_eq!(
            found.len(),
            1,
            "one face of the solid stands on the surface"
        );
        found[0].clone()
    };
    let centre = Point::new(width / 2.0, depth / 2.0, 0.0);
    let up = Vector::new(0.0, 0.0, 1.0);
    let mut walls = Vec::new();
    for edge in explore(&model, &profile, Filter::OfType(ShapeType::Edge)).unwrap() {
        let made: Vec<&Shape> = built
            .history
            .generated(&edge)
            .iter()
            .filter(|s| model.kind_of(s).unwrap() == ShapeType::Face)
            .collect();
        assert_eq!(made.len(), 1, "an edge generates one wall");
        let wall = face_on(surface_of(&model, made[0]));
        assert_eq!(
            wall.node(),
            made[0].node(),
            "the history names the solid's own wall"
        );
        assert_eq!(
            model.provenance_of(&wall).and_then(|p| p.role()),
            Some(SWEEP_SIDE)
        );
        // The wall's plane holds the edge and the far edge, moved out by
        // height tan(taper): its normal is the edge's outward square less
        // up by tan(taper), facing off the material.
        let (a, b) = ogeom_algo::edge_vertices(&model, &edge)
            .unwrap()
            .map(|(a, b)| {
                let at = |v: &Shape| model.node(v).unwrap().data().as_vertex().unwrap().point;
                (at(&a), at(&b))
            })
            .unwrap();
        let along = (b - a) / a.distance(b);
        let mut out = along.cross(up);
        if out.dot(a - centre) < 0.0 {
            out = -out;
        }
        let want = out - up * taper.tan();
        let want = want / want.magnitude();
        let (on, normal) = face_normal(&model, &wall, T).unwrap();
        assert!(
            (normal / normal.magnitude() - want).magnitude() < 1e-12,
            "the wall over {a:?}..{b:?} faces {normal:?}, not {want:?}"
        );
        assert!(
            (on - a).dot(want).abs() < 1e-9,
            "the wall's plane holds its edge"
        );
        walls.push(wall.node());
    }
    walls.sort_unstable();
    walls.dedup();
    assert_eq!(walls.len(), 4, "four distinct walls");
    // The caps: one face of each role, the bottom on the profile's plane
    // facing down, the top at the far end facing up, the top recorded as
    // made by the profile.
    for (role, z, sense) in [(SWEEP_BOTTOM, 0.0, -1.0), (SWEEP_TOP, height, 1.0)] {
        let caps: Vec<&Shape> = faces
            .iter()
            .filter(|f| model.provenance_of(f).and_then(|p| p.role()) == Some(role))
            .collect();
        assert_eq!(caps.len(), 1, "one cap of role {role:?}");
        let (on, normal) = face_normal(&model, caps[0], T).unwrap();
        assert!(
            (on.z - z).abs() < 1e-12 && normal.z * sense > 0.0,
            "{role:?}: {on:?} {normal:?}"
        );
    }
    let top = built
        .history
        .generated(&profile)
        .iter()
        .filter(|s| model.kind_of(s).unwrap() == ShapeType::Face)
        .map(|s| {
            let cap = face_on(surface_of(&model, s));
            assert_eq!(
                cap.node(),
                s.node(),
                "the history names the solid's own cap"
            );
            cap
        })
        .collect::<Vec<_>>();
    assert_eq!(top.len(), 1, "the profile makes the top cap");
    assert_eq!(
        model.provenance_of(&top[0]).and_then(|p| p.role()),
        Some(SWEEP_TOP)
    );
}
