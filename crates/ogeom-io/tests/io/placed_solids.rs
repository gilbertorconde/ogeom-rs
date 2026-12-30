//! Solids and assembly instances placed by a turn, a mirror, a scale and a
//! mirror that scales, nested placements among them, written and read back
//! through IGES (as manifold solids and as trimmed surfaces), STEP and the
//! native format. Each read-back solid is valid and holds the volume and
//! centre worked in closed form for the solid placed: the unplaced solid's,
//! the volume times the cube of the scale and the centre carried by the
//! placement.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{PI, TAU};
use ogeom_core::Tolerances;
use ogeom_doc::Document;
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, EllipseCurve, LineCurve, PlaneSurface};
use ogeom_math::{
    Axis, Circle, Direction, Ellipse, Frame, KnotVector, Plane, Point, Transform, Vector, Weighted,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// A solid, its volume and its centre, worked in closed form.
type Exact = (Shape, f64, Point);

fn seat() -> Frame {
    Frame::new(Point::new(1.0, 2.0, 0.5), Direction::Z, Direction::X, T).unwrap()
}

/// `p · q` for polynomials in the power basis.
fn times(p: &[f64], q: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; p.len() + q.len() - 1];
    for (i, a) in p.iter().enumerate() {
        for (j, b) in q.iter().enumerate() {
            out[i + j] += a * b;
        }
    }
    out
}

/// `∫₀¹ p(t) dt`.
fn integral(p: &[f64]) -> f64 {
    p.iter().zip(1_u32..).map(|(a, n)| a / f64::from(n)).sum()
}

/// The region in the plane z = 0 between the x axis and the cubic Bézier
/// arc over (3, 0), (2, 1), (1, 1.5), (0, 0), and its moments `∫∫ w dA`
/// for the weights 1, x, y and xy. The arc's power form is
/// x = 3 - 3t, y = 3t - 1.5t² - 1.5t³, and Green's theorem over the arc
/// (the axis adds nothing, y being zero on it) gives each moment as
/// `∫ (w integrated in y) 3 dt`.
fn spline_region(m: &mut Model) -> (Shape, [f64; 4]) {
    let pts = [
        Point::new(3.0, 0.0, 0.0),
        Point::new(2.0, 1.0, 0.0),
        Point::new(1.0, 1.5, 0.0),
        Point::new(0.0, 0.0, 0.0),
    ];
    let knots = KnotVector::clamped_uniform(3, 4).unwrap();
    let weighted = pts
        .iter()
        .map(|q| Weighted::new(*q, 1.0, T).unwrap())
        .collect();
    let arc = Curve::BSpline(BSplineCurve::rational(knots, weighted).unwrap());
    let a = ogeom_algo::make_vertex(m, pts[0]).shape;
    let b = ogeom_algo::make_vertex(m, pts[3]).shape;
    let arc = ogeom_algo::make_edge_between(m, arc, (0.0, 1.0), &a, &b, T)
        .unwrap()
        .shape;
    let chord = LineCurve::segment(pts[3], pts[0], T).unwrap().into();
    let chord = ogeom_algo::make_edge_between(m, chord, (0.0, 3.0), &b, &a, T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(m, &[arc, chord], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
    let x = [3.0, -3.0];
    let y = [0.0, 3.0, -1.5, -1.5];
    let y2 = times(&y, &y);
    let moments = [
        3.0 * integral(&y),
        3.0 * integral(&times(&x, &y)),
        3.0 * integral(&y2) / 2.0,
        3.0 * integral(&times(&x, &y2)) / 2.0,
    ];
    (face, moments)
}

fn a_box(m: &mut Model) -> Exact {
    let shape = ogeom_algo::make_box(m, seat(), (2.0, 3.0, 4.0), T)
        .unwrap()
        .shape;
    (shape, 24.0, Point::new(2.0, 3.5, 2.5))
}

fn a_cylinder(m: &mut Model) -> Exact {
    let shape = ogeom_algo::make_cylinder(m, seat(), 1.5, 3.0, T)
        .unwrap()
        .shape;
    (shape, PI * 2.25 * 3.0, Point::new(1.0, 2.0, 2.0))
}

/// A frustum of radii 1.5 and 0.5 and height 3: the centre stands
/// h (R² + 2Rr + 3r²) / (4 (R² + Rr + r²)) above the base.
fn a_cone(m: &mut Model) -> Exact {
    let shape = ogeom_algo::make_cone(m, seat(), 1.5, 0.5, 3.0, T)
        .unwrap()
        .shape;
    let rise = 3.0 * (2.25 + 1.5 + 0.75) / (4.0 * (2.25 + 0.75 + 0.25));
    (
        shape,
        PI * (2.25 + 0.75 + 0.25),
        Point::new(1.0, 2.0, 0.5 + rise),
    )
}

fn a_sphere(m: &mut Model) -> Exact {
    let shape = ogeom_algo::make_sphere(m, seat(), 1.5, T).unwrap().shape;
    (shape, 4.0 / 3.0 * PI * 1.5_f64.powi(3), seat().origin())
}

fn a_torus(m: &mut Model) -> Exact {
    let shape = ogeom_algo::make_torus(m, seat(), 3.0, 1.0, T)
        .unwrap()
        .shape;
    (shape, 2.0 * PI * PI * 3.0, seat().origin())
}

/// An elliptic cylinder of semi-axes 2 and 1 and height 2.
fn an_elliptic_prism(m: &mut Model) -> Exact {
    let ellipse = EllipseCurve::new(Ellipse::new(seat(), 2.0, 1.0, T).unwrap()).into();
    let edge = ogeom_algo::make_edge(m, ellipse, (0.0, TAU), T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(m, &[edge], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(seat())).into();
    let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
    let shape = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    (shape, PI * 2.0 * 2.0, Point::new(1.0, 2.0, 1.5))
}

/// A 3 by 2 block, 2 high, with a bore of radius 0.5 through its middle.
fn a_bored_block(m: &mut Model) -> Exact {
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(3.0, 0.0, 0.0),
        Point::new(3.0, 2.0, 0.0),
        Point::new(0.0, 2.0, 0.0),
    ];
    let outer = ogeom_algo::make_polygon(m, &corners, true, T)
        .unwrap()
        .shape;
    let about = Frame::new(Point::new(1.5, 1.0, 0.0), Direction::Z, Direction::X, T).unwrap();
    let circle = CircleCurve::new(Circle::new(about, 0.5, T).unwrap()).into();
    let rim = ogeom_algo::make_edge(m, circle, (0.0, TAU), T)
        .unwrap()
        .shape;
    let bore = ogeom_algo::make_wire(m, &[rim], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = ogeom_algo::make_face(m, plane, &[outer, bore.reversed()], T)
        .unwrap()
        .shape;
    let shape = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    (shape, (6.0 - PI * 0.25) * 2.0, Point::new(1.5, 1.0, 1.0))
}

/// The spline region swept 2 along z.
fn a_spline_prism(m: &mut Model) -> Exact {
    let (face, [area, mx, my, _]) = spline_region(m);
    let shape = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    (shape, 2.0 * area, Point::new(mx / area, my / area, 1.0))
}

/// The spline region turned a whole turn about the line y = -1 along x:
/// by Pappus each moment is 2π times the region's moment weighted by the
/// distance y + 1 from the axis.
fn a_spline_revolution(m: &mut Model) -> Exact {
    let (face, [area, mx, my, mxy]) = spline_region(m);
    let axis = Axis::new(Point::new(0.0, -1.0, 0.0), Direction::X);
    let shape = ogeom_algo::make_revolution(m, &face, axis, TAU, T)
        .unwrap()
        .shape;
    let turned = my + area;
    (
        shape,
        TAU * turned,
        Point::new((mxy + mx) / turned, -1.0, 0.0),
    )
}

/// A cone of radius 1.5 run up 3 to its apex: a third of its drum, the
/// centre a quarter of the way up.
fn a_pointed_cone(m: &mut Model) -> Exact {
    let shape = ogeom_algo::make_cone(m, seat(), 1.5, 0.0, 3.0, T)
        .unwrap()
        .shape;
    (shape, PI * 2.25, Point::new(1.0, 2.0, 0.5 + 0.75))
}

/// The spline region turned a whole turn about the x axis, which its
/// straight side lies on: a dome whose profile meets the axis at both
/// ends, so its wall's chart has a pole at each. By Pappus the volume is
/// 2π times the moment `∫∫ y dA`, and the centre stands on the axis at
/// `∫∫ xy dA / ∫∫ y dA`.
fn a_spline_dome(m: &mut Model) -> Exact {
    let (face, [_, _, my, mxy]) = spline_region(m);
    let axis = Axis::new(Point::ORIGIN, Direction::X);
    let shape = ogeom_algo::make_revolution(m, &face, axis, TAU, T)
        .unwrap()
        .shape;
    (shape, TAU * my, Point::new(mxy / my, 0.0, 0.0))
}

/// `solid` with every surface and curve in its exact B-spline form.
fn as_splines(m: &mut Model, solid: Solid) -> Exact {
    let (shape, volume, centre) = solid(m);
    let shape = ogeom_algo::to_nurbs(m, &shape, T).unwrap().shape;
    (shape, volume, centre)
}

type Solid = fn(&mut Model) -> Exact;

const SOLIDS: [(&str, Solid); 15] = [
    ("pointed cone", a_pointed_cone),
    ("spline dome", a_spline_dome),
    ("box as splines", |m| as_splines(m, a_box)),
    ("cylinder as splines", |m| as_splines(m, a_cylinder)),
    ("sphere as splines", |m| as_splines(m, a_sphere)),
    ("torus as splines", |m| as_splines(m, a_torus)),
    ("box", a_box),
    ("cylinder", a_cylinder),
    ("cone", a_cone),
    ("sphere", a_sphere),
    ("torus", a_torus),
    ("elliptic prism", an_elliptic_prism),
    ("bored block", a_bored_block),
    ("spline prism", a_spline_prism),
    ("spline revolution", a_spline_revolution),
];

/// The placements, each as its levels innermost first, and the scale of
/// the whole.
fn placings() -> Vec<(&'static str, Vec<Transform>, f64)> {
    let mirror = Transform::plane_mirror(
        Point::new(0.3, 0.0, 0.0),
        Direction::new(Vector::new(1.0, 0.2, 0.1), T).unwrap(),
    );
    let scale = Transform::scaling(Point::new(0.2, -0.1, 0.4), 1.3, T).unwrap();
    let axis = Axis::new(
        Point::new(1.0, 2.0, 3.0),
        Direction::new(Vector::new(1.0, 2.0, -0.5), T).unwrap(),
    );
    let turn = Transform::rotation(axis, 1.1);
    vec![
        ("turned", vec![turn], 1.0),
        ("mirrored", vec![mirror], 1.0),
        ("scaled", vec![scale], 1.3),
        ("mirrored and scaled", vec![turn * scale * mirror], 1.3),
        ("scaled inside, mirrored outside", vec![scale, mirror], 1.3),
    ]
}

fn near(a: Point, b: Point) -> bool {
    (a - b).magnitude() <= 1e-9 * (1.0 + b.to_vector().magnitude())
}

/// Checks a read-back solid against the closed form placed.
fn holds(case: &str, model: &Model, shape: &Shape, volume: f64, centre: Point) {
    let report = ogeom_algo::check(model, shape, T).unwrap();
    assert!(report.is_valid(), "{case}: {report}");
    let mass = ogeom_algo::volume_properties(model, shape, Deflection::default(), T).unwrap();
    assert!(
        (mass.mass - volume).abs() <= 1e-9 * volume,
        "{case}: volume {} against {volume}",
        mass.mass
    );
    assert!(
        near(mass.centre, centre),
        "{case}: centre {:?} against {centre:?}",
        mass.centre
    );
}

/// Every solid under every placing: the document holding it placed, and
/// the volume and centre it must read back with.
fn each_placed(
    solids: &[(&str, Solid)],
    mut read: impl FnMut(&str, &Document, &Shape, f64, Point),
) {
    for (name, solid) in solids {
        for (placing, levels, scale) in placings() {
            let mut model = Model::new();
            let (shape, volume, centre) = solid(&mut model);
            let whole = levels
                .iter()
                .fold(Transform::IDENTITY, |t, level| *level * t);
            let placed = levels
                .iter()
                .fold(shape, |s, level| model.placed(&s, *level));
            let mut document = Document::over(model);
            document.add_part("part", placed.clone());
            read(
                &format!("{name} {placing}"),
                &document,
                &placed,
                volume * scale.powi(3),
                whole.apply(centre),
            );
        }
    }
}

/// A manifold solid's edges go out on their curves placed and over their
/// ranges carried to the placed curve's parameter, which a scale
/// rescales, so the solid reads back whole however it is placed.
#[test]
fn a_placed_solid_reads_back_from_iges_where_and_as_large_as_it_is_placed() {
    each_placed(&SOLIDS, |case, document, _, volume, centre| {
        let text = ogeom_io::write_iges(document, T).unwrap();
        let import = ogeom_io::read_iges(&text, T).unwrap();
        assert_eq!(
            import.solids.len(),
            1,
            "{case}: {:?}",
            import.report.warnings
        );
        holds(
            case,
            import.document.model(),
            &import.solids[0],
            volume,
            centre,
        );
    });
}

/// A trimmed surface has no sense of its own: a mirror turns the side a
/// face faces against its placed chart and its boundary's walk, and both
/// go out turned back.
#[test]
fn a_placed_solid_written_as_trimmed_surfaces_reads_back_facing_out() {
    let options = ogeom_io::IgesOptions::default().with_solids_as_faces(true);
    each_placed(&SOLIDS, |case, document, _, volume, centre| {
        let written = ogeom_io::write_iges_with(document, options, T).unwrap();
        let import = ogeom_io::read_iges(&written.text, T).unwrap();
        assert_eq!(
            import.solids.len(),
            1,
            "{case}: {:?}",
            import.report.warnings
        );
        holds(
            case,
            import.document.model(),
            &import.solids[0],
            volume,
            centre,
        );
    });
}

#[test]
fn a_placed_solid_reads_back_from_step_and_the_native_format_as_placed() {
    each_placed(&SOLIDS, |case, document, placed, volume, centre| {
        let text = ogeom_io::write_step(document, T).unwrap();
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(
            import.solids.len(),
            1,
            "{case}: {:?}",
            import.report.warnings
        );
        holds(
            &format!("STEP {case}"),
            import.document.model(),
            &import.solids[0],
            volume,
            centre,
        );

        // The placed shape whole, its location chain written as it stands.
        let text = ogeom_io::native::write(
            document.model(),
            core::slice::from_ref(placed),
            Default::default(),
        )
        .unwrap();
        let (model, roots) = ogeom_io::native::read(&text).unwrap();
        holds(&format!("native {case}"), &model, &roots[0], volume, centre);
    });
}

/// An instance placed by a scale or a mirror goes out as a transformation
/// operator, which states both, and reads back placed as it was: STEP,
/// and the native document as a check on the same document.
#[test]
fn an_assembly_s_scaled_and_mirrored_instances_read_back_as_placed() {
    let mut document = Document::new();
    let (part_shape, volume, centre) = a_cylinder(document.model_mut());
    let part = document.add_part("part", part_shape);
    let top = document.add_assembly("top");
    let mut wanted = vec![(Transform::IDENTITY, 1.0)];
    document
        .add_instance(top, part, Transform::IDENTITY, Some("at rest".to_owned()))
        .unwrap();
    for (placing, levels, scale) in placings() {
        if let [inner, outer] = levels.as_slice() {
            let sub = document.add_assembly(placing);
            document.add_instance(sub, part, *inner, None).unwrap();
            document
                .add_instance(top, sub, *outer, Some(placing.to_owned()))
                .unwrap();
            wanted.push((*outer * *inner, scale));
        } else {
            document
                .add_instance(top, part, levels[0], Some(placing.to_owned()))
                .unwrap();
            wanted.push((levels[0], scale));
        }
    }
    let step = ogeom_io::read_step(&ogeom_io::write_step(&document, T).unwrap(), T)
        .unwrap()
        .document;
    let native = ogeom_io::native::read_document(
        &ogeom_io::native::write_document(&document, Default::default()).unwrap(),
    )
    .unwrap();
    let probes = [
        Point::ORIGIN,
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 0.0, 1.0),
    ];
    for (format, read) in [("STEP", &step), ("native", &native)] {
        let mut found = Vec::new();
        for root in read.roots() {
            for occurrence in read.occurrences_of(root).unwrap() {
                let at = occurrence.shape.transform(read.model().datums()).unwrap();
                found.push((at, occurrence.shape.clone()));
            }
        }
        assert_eq!(found.len(), wanted.len(), "{format}");
        for (at, scale) in &wanted {
            let Some((_, shape)) = found
                .iter()
                .find(|(got, _)| probes.iter().all(|p| near(got.apply(*p), at.apply(*p))))
            else {
                panic!("{format}: no occurrence placed by {at:?}");
            };
            holds(
                format,
                read.model(),
                shape,
                volume * scale.powi(3),
                at.apply(centre),
            );
        }
    }
}
