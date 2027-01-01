//! A pad pushed down into the drafted cone whose top face made it. The
//! cone leans in, so the pad's cylinder and the cone's wall share the top
//! rim, crossing there at the lean's angle, and part by the lean times the
//! depth at the pad's floor: the pad stands out of the cone by a ring that
//! thin. The cylinder's axis runs down the way the pad was pushed and the
//! cone's up. Each case runs in the world, turned thirty degrees about the
//! upright, in a frame whose upright is the diagonal, and moved by
//! (1000, -2000, 500), with either operand first, each operation in a
//! model of its own. Every result must be valid and the closed-form solid:
//! its volume, its faces, its vertices on the rims where they are, stating
//! no more than the features they lie on (by the confusion distance more
//! at most, on the pad's rims), and its face at the pad's floor the ring or
//! the disc of the exact area.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::PI;

use ogeom::algo::{
    check, face_normal, make_cone, make_prism, surface_properties, volume_properties,
};
use ogeom::core::{Tolerance, Tolerances};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The four frames each case runs in.
fn frames() -> [(&'static str, Frame); 4] {
    let n = |x: f64, y: f64, z: f64| Direction::from_coords(x, y, z, T).unwrap();
    let at = Point::new(0.0, 0.0, 0.0);
    [
        ("world", Frame::WORLD),
        (
            "turned",
            Frame::new(at, Direction::Z, n(3.0_f64.sqrt(), 1.0, 0.0), T).unwrap(),
        ),
        (
            "diagonal",
            Frame::new(at, n(1.0, 1.0, 1.0), n(1.0, -1.0, 0.0), T).unwrap(),
        ),
        (
            "moved",
            Frame::new(Point::new(1e3, -2e3, 5e2), Direction::Z, Direction::X, T).unwrap(),
        ),
    ]
}

/// A cone of height ten whose radius is 5 at the top and narrows by `lean`
/// for each unit down, its top face widened to `lid`, and the pad that face
/// makes pushed `depth` down into it.
struct Case {
    lean: f64,
    depth: f64,
    lid: f64,
}

impl Case {
    /// The cone's radius at height `z`.
    fn radius(&self, z: f64) -> f64 {
        5.0 - self.lean * (10.0 - z)
    }

    fn floor(&self) -> f64 {
        10.0 - self.depth
    }

    /// The cone and the pad, in `frame`.
    fn make(&self, model: &mut Model, frame: &Frame) -> (Shape, Shape) {
        let cone = make_cone(model, *frame, self.radius(0.0), 5.0, 10.0, T)
            .unwrap()
            .shape;
        let up: Vector = frame.z().into();
        let tops: Vec<Shape> = explore_unique(model, &cone, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                let (at, n) = face_normal(model, f, T).unwrap();
                (frame.to_local(at).z - 10.0).abs() < 1e-9 && n.dot(up) / n.magnitude() > 0.999
            })
            .collect();
        let [top] = tops.as_slice() else {
            panic!("one top face, not {}", tops.len());
        };
        model
            .widen(top, Tolerance::new_in(self.lid, T).unwrap())
            .unwrap();
        let down = frame.vector_to_world(Vector::new(0.0, 0.0, -self.depth));
        let pad = make_prism(model, top, down, T).unwrap().shape;
        (cone, pad)
    }

    /// The volumes of the cone, the pad and their common part.
    fn volumes(&self) -> (f64, f64, f64) {
        let frustum = |a: f64, b: f64, h: f64| PI * h / 3.0 * (a * a + a * b + b * b);
        (
            frustum(self.radius(0.0), 5.0, 10.0),
            PI * 25.0 * self.depth,
            frustum(self.radius(self.floor()), 5.0, self.depth),
        )
    }

    /// The rims a result of `name` has a vertex on, as `(radius, height)`,
    /// each with the most its vertex may state: the pad's edges state the
    /// lid's, the cone's below the lid the confusion distance's, and a
    /// vertex on the pad's rims may state the confusion distance more than
    /// the lid, as the boolean leaves one there for any lean.
    fn rims(&self, name: &str, swap: bool) -> Vec<(f64, f64, f64)> {
        let floor = self.floor();
        let base = (self.radius(0.0), 0.0, T.confusion());
        let inner = (self.radius(floor), floor, T.confusion());
        let outer = (5.0, floor, self.lid + T.confusion());
        let top = (5.0, 10.0, self.lid + T.confusion());
        match name {
            "fuse" => vec![base, inner, outer, top],
            "common" => vec![inner, top],
            _ if swap => vec![inner, outer, top],
            _ => vec![base, inner],
        }
    }

    /// The faces, edges and vertices a result of `name` has: two vertices
    /// and two half circles on each rim, a seam down each wall it keeps, a
    /// face for each wall, each cap and the ring.
    fn counts(&self, name: &str, swap: bool) -> (usize, usize, usize) {
        match name {
            "fuse" => (5, 10, 8),
            "common" => (3, 5, 4),
            _ if swap => (3, 8, 6),
            _ => (3, 5, 4),
        }
    }

    /// What fails, case by case.
    fn failures(&self) -> Vec<String> {
        let (cone, pad, common) = self.volumes();
        let mut failed = Vec::new();
        for (frame_name, frame) in frames() {
            for swap in [false, true] {
                for name in ["fuse", "common", "cut"] {
                    let mut model = Model::new();
                    let (a, b) = self.make(&mut model, &frame);
                    let (a, b) = if swap { (b, a) } else { (a, b) };
                    let made = match name {
                        "fuse" => ogeom::boolean::fuse(&mut model, &a, &b, T),
                        "common" => ogeom::boolean::common(&mut model, &a, &b, T),
                        _ => ogeom::boolean::cut(&mut model, &a, &b, T),
                    };
                    let want = match name {
                        "fuse" => cone + pad - common,
                        "common" => common,
                        _ if swap => pad - common,
                        _ => cone - common,
                    };
                    let looked = made.map_err(|e| e.to_string()).and_then(|built| {
                        self.look(&model, &built.shape, &frame, name, swap, want)
                    });
                    if let Err(e) = looked {
                        failed.push(format!("{frame_name}, swapped {swap}: {name}: {e}"));
                    }
                }
            }
        }
        failed
    }

    fn look(
        &self,
        model: &Model,
        shape: &Shape,
        frame: &Frame,
        name: &str,
        swap: bool,
        want: f64,
    ) -> Result<(), String> {
        let diagnosis = check(model, shape, T).unwrap();
        if !diagnosis.is_valid() {
            return Err(diagnosis.to_string());
        }
        let fine = Deflection::with_chord(1e-3).unwrap();
        let volume = volume_properties(model, shape, fine, T).unwrap().mass;
        if (volume - want).abs() > 1e-9 * want.max(1.0) {
            return Err(format!(
                "a volume of {volume:.12e}, where {want:.12e} is exact"
            ));
        }
        let count = |kind| explore_unique(model, shape, kind).unwrap();
        let (faces, edges, vertices) = (
            count(ShapeType::Face),
            count(ShapeType::Edge),
            count(ShapeType::Vertex),
        );
        let got = (faces.len(), edges.len(), vertices.len());
        if got != self.counts(name, swap) {
            return Err(format!(
                "(faces, edges, vertices) {got:?}, where {:?}",
                self.counts(name, swap)
            ));
        }
        let rims = self.rims(name, swap);
        let mut met = vec![false; rims.len()];
        for v in &vertices {
            let data = model.node(v).unwrap().data().as_vertex().unwrap();
            let local = frame.to_local(data.point);
            let (r, z) = (local.x.hypot(local.y), local.z);
            let stated = model.tolerance_of(v).unwrap().map_or(0.0, |t| t.get());
            let Some(k) = rims
                .iter()
                .position(|&(rr, zz, _)| (r - rr).abs() < 1e-9 && (z - zz).abs() < 1e-9)
            else {
                return Err(format!(
                    "a vertex at radius {r:.9}, height {z:.9}, on no rim"
                ));
            };
            if stated > rims[k].2 * (1.0 + 1e-9) {
                return Err(format!(
                    "the vertex at radius {r:.9}, height {z:.9} states {stated:e}, where at most \
                     {:e} is allowed",
                    rims[k].2
                ));
            }
            met[k] = true;
        }
        if met.contains(&false) {
            return Err(format!("rims {rims:?} met {met:?}"));
        }
        // The caps at the pad's floor: the ring the pad stands out of the
        // cone by, for the fuse and the pad less the cone, the disc of the
        // cone's section for the rest.
        let floor = self.floor();
        let inner = self.radius(floor);
        let caps: Vec<f64> = faces
            .iter()
            .filter(|f| {
                let (at, n) = face_normal(model, f, T).unwrap();
                let up: Vector = frame.z().into();
                (frame.to_local(at).z - floor).abs() < 1e-9
                    && (n.dot(up) / n.magnitude()).abs() > 0.999
            })
            .map(|f| {
                surface_properties(model, f, Deflection::default(), T)
                    .unwrap()
                    .mass
            })
            .collect();
        let cap = match name {
            "fuse" => PI * (25.0 - inner * inner),
            "cut" if swap => PI * (25.0 - inner * inner),
            _ => PI * inner * inner,
        };
        let [area] = caps.as_slice() else {
            return Err(format!(
                "floor faces of areas {caps:?}, where one of {cap:.12e} is"
            ));
        };
        if (area - cap).abs() > 1e-9 * cap.max(1e-3) {
            return Err(format!(
                "a floor of area {area:.12e}, where {cap:.12e} is exact"
            ));
        }
        Ok(())
    }
}

/// The pad stands out of the cone by 4e-5 at its floor, exactly twice what
/// its edges state: the cone's section with the floor lies that far inside
/// the floor's rim, at the distance within which a point of the floor is
/// taken as on the rim, and the floor must still be split into the ring
/// and the disc.
#[test]
fn a_pad_into_a_drafted_cone_with_a_loose_lid_in_every_frame() {
    let case = Case {
        lean: 4e-5 / 3.0,
        depth: 3.0,
        lid: 2e-5,
    };
    let failed = case.failures();
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A cone leaning in by 1e-6 for each unit of height, ten microns over its
/// ten, the pad three deep: the ring is 3e-6 wide, narrower than a half
/// circle's chords bow when drawn a thousand to it, and every edge states
/// the confusion distance.
#[test]
fn a_pad_into_a_cone_leaning_1e_6_keeps_a_ring_three_microns_wide() {
    let case = Case {
        lean: 1e-6,
        depth: 3.0,
        lid: 1e-7,
    };
    let failed = case.failures();
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pad of the first case half a unit deep, its lid left as made: a
/// ring 6.7e-6 wide.
#[test]
fn a_shallow_pad_into_a_drafted_cone_keeps_its_thin_ring() {
    let case = Case {
        lean: 4e-5 / 3.0,
        depth: 0.5,
        lid: 1e-7,
    };
    let failed = case.failures();
    assert!(failed.is_empty(), "{failed:#?}");
}
