//! Whether one solid lies within the other, asked of solids whose edges
//! and vertices state far more than the confusion distance: a solid with
//! a vertex standing out of the other past what both state is not read as
//! within it, and the other's boundary is not prepared at a band wider
//! than the solid it bounds.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::algo::{
    check, make_box, make_compound, make_cylinder, make_sphere, to_nurbs, transformed,
    volume_properties,
};
use ogeom::boolean::cut;
use ogeom::core::{Tolerance, Tolerances};
use ogeom::math::{Direction, Frame, Point, Transform};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn n(x: f64, y: f64, z: f64) -> Direction {
    Direction::from_coords(x, y, z, T).unwrap()
}

/// A frame and the scale a case's lengths are taken at.
struct Placement {
    frame: Frame,
    scale: f64,
}

impl Placement {
    fn point(&self, (x, y, z): (f64, f64, f64)) -> Point {
        let s = self.scale;
        self.frame.to_world(Point::new(x * s, y * s, z * s))
    }

    fn at(&self, o: (f64, f64, f64)) -> Frame {
        Frame::new(self.point(o), self.frame.z(), self.frame.x(), T).unwrap()
    }

    fn ball(&self, model: &mut Model, o: (f64, f64, f64), r: f64) -> Shape {
        make_sphere(model, self.at(o), r * self.scale, T)
            .unwrap()
            .shape
    }
}

/// Widen every edge and vertex of `shape` to `loose`.
fn loosen_edges(model: &mut Model, shape: &Shape, loose: f64) {
    for kind in [ShapeType::Edge, ShapeType::Vertex] {
        for sub in explore_unique(model, shape, kind).unwrap() {
            model
                .widen(&sub, Tolerance::new_in(loose, T).unwrap())
                .unwrap();
        }
    }
}

/// The volume of a ball's cap `d` deep, the ball of radius `r`.
fn cap(r: f64, d: f64) -> f64 {
    PI * d * d * (3.0 * r - d) / 3.0
}

fn volume(model: &Model, shape: &Shape) -> f64 {
    volume_properties(model, shape, Deflection::with_chord(1e-4).unwrap(), T)
        .unwrap()
        .mass
}

#[test]
fn balls_a_hair_into_a_loose_block_less_the_block_are_the_balls() {
    // Three balls of radius 3e-3 in a row, one compound, each dipping 1e-7
    // into the top of a block 0.1 on a side, or of a drum of that height
    // and diameter, whose edges and vertices state 1e-4 or 1e-3. Read
    // within that, the balls' lower poles lie on the block, and so do the
    // pieces the fuse keeps; their upper poles stand 6e-3 clear of it,
    // farther than anything states, so the balls are not within it. The
    // balls less the block are the balls less three caps.
    let place = Placement {
        frame: Frame::new(
            Point::new(0.1, 0.2, 0.3),
            n(-1.0, 1.0, 2.0),
            n(1.0, 1.0, 0.0),
            T,
        )
        .unwrap(),
        scale: 0.1,
    };
    let (r, d) = (0.03, 1e-6);
    let s = place.scale;
    let want = 3.0 * (4.0 / 3.0 * PI * (r * s).powi(3) - cap(r * s, d * s));
    let mut failed = Vec::new();
    for drum in [false, true] {
        for loose in [1e-4, 1e-3] {
            let mut model = Model::new();
            let target = if drum {
                make_cylinder(&mut model, place.at((0.5, 0.5, 0.0)), 0.5 * s, s, T)
                    .unwrap()
                    .shape
            } else {
                make_box(&mut model, place.at((0.0, 0.0, 0.0)), (s, s, s), T)
                    .unwrap()
                    .shape
            };
            loosen_edges(&mut model, &target, loose);
            let balls: Vec<Shape> = [0.3, 0.5, 0.7]
                .iter()
                .map(|&x| place.ball(&mut model, (x, 0.5, 1.0 + r - d), r))
                .collect();
            let balls = make_compound(&mut model, &balls).unwrap().shape;
            let what = match cut(&mut model, &balls, &target, T) {
                Err(e) => format!("refused: {e}"),
                Ok(built) => {
                    let got = volume(&model, &built.shape);
                    let diagnosis = check(&model, &built.shape, T).unwrap();
                    if diagnosis.is_valid() && (got - want).abs() <= 1e-6 * want {
                        continue;
                    }
                    format!("a volume of {got:.12e}, valid {}", diagnosis.is_valid())
                }
            };
            failed.push(format!(
                "drum {drum}, loose {loose:e}: {what}, where {want:.12e}"
            ));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn a_band_wider_than_a_solid_prepares_no_boundary_of_it() {
    // A ball of radius 15 less a spline ball of radius 0.9 dipping 3e-3
    // into its top, the small ball's edges and vertices stating 1e-2, both
    // mirrored. Ten thousand times that is a band of 100 about either
    // boundary, wider than either ball: a vertex let through by the other's
    // box is not asked of the other's boundary, as none is prepared at that
    // band. The cut is the large ball less the cap.
    let place = Placement {
        frame: Frame::new(
            Point::new(-3.0, 7.0, 11.0),
            n(0.3, -0.2, 1.0),
            n(1.0, 0.0, 0.3),
            T,
        )
        .unwrap(),
        scale: 30.0,
    };
    let (r, d) = (0.03, 1e-4);
    let s = place.scale;
    let want = 4.0 / 3.0 * PI * (0.5 * s).powi(3) - cap(r * s, d * s);
    let mut model = Model::new();
    let large = place.ball(&mut model, (0.5, 0.5, 0.5), 0.5);
    let small = place.ball(&mut model, (0.5, 0.5, 1.0 + r - d), r);
    let small = to_nurbs(&mut model, &small, T).unwrap().shape;
    loosen_edges(&mut model, &small, 1e-2);
    let to = place.frame.to_world(Point::new(1.0, 0.3, 0.2)) - place.frame.origin();
    let mirror =
        Transform::plane_mirror(place.point((0.5, 0.5, 0.5)), Direction::new(to, T).unwrap());
    let large = transformed(&mut model, &large, mirror).unwrap().shape;
    let small = transformed(&mut model, &small, mirror).unwrap().shape;
    let (built, work) = ogeom_bool::work::counted(|| cut(&mut model, &large, &small, T));
    let built = built.unwrap();
    assert!(check(&model, &built.shape, T).unwrap().is_valid());
    let got = volume(&model, &built.shape);
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "{got:.12e} where {want:.12e}"
    );
    assert_eq!(work.nesting_boundaries, 0, "{work:?}");
}
