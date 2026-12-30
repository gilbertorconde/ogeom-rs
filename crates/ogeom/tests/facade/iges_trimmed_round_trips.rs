//! Solids on spheres and on surfaces that hold a pole, through IGES as
//! manifold solids and as trimmed surfaces, unplaced, turned, mirrored and
//! scaled: each reads back valid with the volume, area and centre worked
//! in closed form, the volume times the cube of the scale, the area times
//! its square and the centre carried by the placement.
//!
//! The balls are cut by boxes whose faces stand square to the sphere's
//! chart axis (caps, zones and half balls holding a pole) and through it
//! (half balls, lunes and an octant holding both poles, a zone whose rims
//! cross every meridian twice), and bored along and across that axis; a
//! box holds one as its cavity.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{PI, TAU};
use ogeom::core::Tolerances;
use ogeom::doc::Document;
use ogeom::math::{Axis, Direction, Frame, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The ball's radius.
const R: f64 = 1.5;
/// Past the ball on every side.
const B: f64 = 2.0;
type Solid = fn(&mut Model) -> Exact;

/// A solid with its volume, area and centre in closed form.
struct Exact {
    shape: Shape,
    volume: f64,
    area: f64,
    centre: Point,
    /// Whether the reader fits the trims' pcurves by projection, as it
    /// does for curves on spline patches, rather than stating them in
    /// closed form.
    fitted: bool,
}

fn ball(m: &mut Model) -> Shape {
    ogeom::algo::make_sphere(m, Frame::WORLD, R, T)
        .unwrap()
        .shape
}

/// The ball cut down to the box between `lo` and `hi`.
fn ball_in(m: &mut Model, lo: [f64; 3], hi: [f64; 3]) -> Shape {
    let s = ball(m);
    let corner = Frame::new(
        Point::new(lo[0], lo[1], lo[2]),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let size = (hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    let b = ogeom::algo::make_box(m, corner, size, T).unwrap().shape;
    ogeom::boolean::common(m, &s, &b, T).unwrap().shape
}

/// Unit vector `axis` scaled by `by`, as a point.
fn along(axis: usize, by: f64) -> Point {
    let mut c = [0.0; 3];
    c[axis] = by;
    Point::new(c[0], c[1], c[2])
}

/// The box beyond `at` along `axis` (or short of it, `below`), clipped to
/// `B` across.
fn beyond(axis: usize, at: f64, below: bool) -> ([f64; 3], [f64; 3]) {
    let (mut lo, mut hi) = ([-B; 3], [B; 3]);
    if below {
        hi[axis] = at;
    } else {
        lo[axis] = at;
    }
    (lo, hi)
}

/// The ball, its halves, caps and zones along the chart axis `z` and
/// across it, lunes and an octant, and the ball bored both ways.
fn solids() -> Vec<(&'static str, Solid)> {
    fn whole(m: &mut Model) -> Exact {
        let shape = ball(m);
        Exact {
            shape,
            volume: 4.0 / 3.0 * PI * R.powi(3),
            area: 4.0 * PI * R * R,
            centre: Point::ORIGIN,
            fitted: false,
        }
    }
    /// The half beyond the plane through the centre square to `axis`.
    fn half(m: &mut Model, axis: usize, below: bool) -> Exact {
        let (lo, hi) = beyond(axis, 0.0, below);
        let shape = ball_in(m, lo, hi);
        let side = if below { -1.0 } else { 1.0 };
        Exact {
            shape,
            volume: 2.0 / 3.0 * PI * R.powi(3),
            area: 3.0 * PI * R * R,
            centre: along(axis, side * 3.0 * R / 8.0),
            fitted: false,
        }
    }
    /// The cap beyond `h` along `axis`: of height `a = R - h`, volume
    /// `πa²(3R - a)/3`, its centre `3(2R - a)²/(4(3R - a))` out.
    fn cap(m: &mut Model, axis: usize) -> Exact {
        let h = 0.5;
        let a = R - h;
        let (lo, hi) = beyond(axis, h, false);
        let shape = ball_in(m, lo, hi);
        Exact {
            shape,
            volume: PI * a * a * (3.0 * R - a) / 3.0,
            area: TAU * R * a + PI * (R * R - h * h),
            centre: along(axis, 3.0 * (2.0 * R - a).powi(2) / (4.0 * (3.0 * R - a))),
            fitted: false,
        }
    }
    /// The zone between `z1` and `z2` along `axis`: the slices' integrals
    /// `π∫(R² - z²)dz` and `π∫z(R² - z²)dz`.
    fn zone(m: &mut Model, axis: usize) -> Exact {
        let (z1, z2): (f64, f64) = (-0.5, 0.7);
        let (mut lo, mut hi) = ([-B; 3], [B; 3]);
        lo[axis] = z1;
        hi[axis] = z2;
        let shape = ball_in(m, lo, hi);
        let v = |z: f64| PI * (R * R * z - z.powi(3) / 3.0);
        let moment = |z: f64| PI * (R * R * z * z / 2.0 - z.powi(4) / 4.0);
        let volume = v(z2) - v(z1);
        Exact {
            shape,
            volume,
            area: TAU * R * (z2 - z1) + PI * (2.0 * R * R - z1 * z1 - z2 * z2),
            centre: along(axis, (moment(z2) - moment(z1)) / volume),
            fitted: false,
        }
    }
    /// The quarter beyond the planes through the centre square to `a` and
    /// `b`: a lune of a quarter turn, its centre `3R/8` out along each.
    fn quarter(m: &mut Model, a: usize, b: usize) -> Exact {
        let (mut lo, hi) = ([-B; 3], [B; 3]);
        lo[a] = 0.0;
        lo[b] = 0.0;
        let shape = ball_in(m, lo, hi);
        let mut c = [0.0; 3];
        c[a] = 3.0 * R / 8.0;
        c[b] = 3.0 * R / 8.0;
        Exact {
            shape,
            volume: PI * R.powi(3) / 3.0,
            area: 2.0 * PI * R * R,
            centre: Point::new(c[0], c[1], c[2]),
            fitted: false,
        }
    }
    fn octant(m: &mut Model) -> Exact {
        let shape = ball_in(m, [0.0; 3], [B; 3]);
        Exact {
            shape,
            volume: PI * R.powi(3) / 6.0,
            area: 1.25 * PI * R * R,
            centre: Point::new(3.0 * R / 8.0, 3.0 * R / 8.0, 3.0 * R / 8.0),
            fitted: false,
        }
    }
    /// The ball less a bore of radius `a` along `axis`: a ring of height
    /// `h = 2√(R² - a²)` and volume `πh³/6`.
    fn bored(m: &mut Model, axis: Direction) -> Exact {
        let a = 0.5;
        let s = ball(m);
        let x = if axis == Direction::Z {
            Direction::X
        } else {
            Direction::Z
        };
        let foot = Point::ORIGIN - axis.vector() * B;
        let seat = Frame::new(foot, axis, x, T).unwrap();
        let bore = ogeom::algo::make_cylinder(m, seat, a, 2.0 * B, T)
            .unwrap()
            .shape;
        let shape = ogeom::boolean::cut(m, &s, &bore, T).unwrap().shape;
        let h = 2.0 * (R * R - a * a).sqrt();
        Exact {
            shape,
            volume: PI * h.powi(3) / 6.0,
            area: TAU * R * h + TAU * a * h,
            centre: Point::ORIGIN,
            fitted: false,
        }
    }
    /// The half above the centre of a ball standing off the origin.
    fn half_off_the_origin(m: &mut Model) -> Exact {
        let centre = Point::new(1.0, 2.0, 0.5);
        let seat = Frame::new(centre, Direction::Z, Direction::X, T).unwrap();
        let s = ogeom::algo::make_sphere(m, seat, R, T).unwrap().shape;
        let corner = Frame::new(Point::new(-1.0, 0.0, 0.5), Direction::Z, Direction::X, T).unwrap();
        let b = ogeom::algo::make_box(m, corner, (4.0, 4.0, 2.0), T)
            .unwrap()
            .shape;
        let shape = ogeom::boolean::common(m, &s, &b, T).unwrap().shape;
        Exact {
            shape,
            volume: 2.0 / 3.0 * PI * R.powi(3),
            area: 3.0 * PI * R * R,
            centre: Point::new(1.0, 2.0, 0.5 + 3.0 * R / 8.0),
            fitted: false,
        }
    }
    /// A box with the ball's cavity in it.
    fn cavity(m: &mut Model) -> Exact {
        let corner = Frame::new(Point::new(-B, -B, -B), Direction::Z, Direction::X, T).unwrap();
        let block = ogeom::algo::make_box(m, corner, (2.0 * B, 2.0 * B, 2.0 * B), T)
            .unwrap()
            .shape;
        let s = ball(m);
        let shape = ogeom::boolean::cut(m, &block, &s, T).unwrap().shape;
        Exact {
            shape,
            volume: (2.0 * B).powi(3) - 4.0 / 3.0 * PI * R.powi(3),
            area: 6.0 * (2.0 * B).powi(2) + 4.0 * PI * R * R,
            centre: Point::ORIGIN,
            fitted: false,
        }
    }
    /// `solid` with every surface and curve in its exact B-spline form:
    /// a ball's patch holds its poles as sides drawn to a point.
    fn as_splines(m: &mut Model, solid: Solid) -> Exact {
        let exact = solid(m);
        let shape = ogeom::algo::to_nurbs(m, &exact.shape, T).unwrap().shape;
        Exact {
            shape,
            fitted: true,
            ..exact
        }
    }
    vec![
        ("ball", whole),
        ("half off the origin", half_off_the_origin),
        ("ball as splines", |m| as_splines(m, whole)),
        ("half across x as splines", |m| {
            as_splines(m, |m| half(m, 0, false))
        }),
        ("lune as splines", |m| as_splines(m, |m| quarter(m, 0, 1))),
        ("bored across the axis as splines", |m| {
            as_splines(m, |m| bored(m, Direction::X))
        }),
        ("half above", |m| half(m, 2, false)),
        ("half below", |m| half(m, 2, true)),
        ("half across x", |m| half(m, 0, false)),
        ("half across y", |m| half(m, 1, true)),
        ("cap on the pole", |m| cap(m, 2)),
        ("cap off the poles", |m| cap(m, 0)),
        ("zone round the axis", |m| zone(m, 2)),
        ("zone through the poles", |m| zone(m, 0)),
        ("lune", |m| quarter(m, 0, 1)),
        ("quarter holding a pole", |m| quarter(m, 0, 2)),
        ("octant", octant),
        ("bored along the axis", |m| bored(m, Direction::Z)),
        ("bored across the axis", |m| bored(m, Direction::X)),
        ("cavity in a box", cavity),
    ]
}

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
    let across = Transform::plane_mirror(Point::ORIGIN, Direction::Y);
    vec![
        ("unplaced", vec![], 1.0),
        ("turned", vec![turn], 1.0),
        ("mirrored", vec![mirror], 1.0),
        ("mirrored twice", vec![across, mirror], 1.0),
        ("scaled", vec![scale], 1.3),
        (
            "turned, scaled and mirrored",
            vec![turn * scale * mirror],
            1.3,
        ),
    ]
}

/// What is wrong with `shape` against the closed form, if anything.
///
/// Area is integrated round each face's pcurves, which stand within their
/// edges' stated tolerances of the edges, so it is held to the strip each
/// edge's tolerance sweeps along its length, counted on both faces each
/// edge bounds. Volume and centre are held to rounding where the pcurves
/// are exact. Where they are fitted, each face's trim
/// may stand off its edge by the edge's tolerance, and the strip it moves
/// by subtends from the origin at most a third of its area times the
/// farthest the solid's bound reaches, `rho`: the volume is held to that,
/// and the first moment to `rho` times as much. A solid whose faces all
/// lie on planes may be measured off its mesh, which is then exact.
fn fault(model: &Model, shape: &Shape, exact: &Exact, k: f64, whole: Transform) -> Option<String> {
    let report = ogeom::algo::check(model, shape, T).unwrap();
    if !report.is_valid() {
        return Some(format!("invalid: {report}"));
    }
    let (volume, area, centre) = (
        exact.volume * k.powi(3),
        exact.area * k * k,
        whole.apply(exact.centre),
    );
    // Each edge's tolerance times its length, counted on both faces it
    // bounds.
    let strip = 2.0
        * ogeom::topo::explore_unique(model, shape, ogeom::topo::ShapeType::Edge)
            .unwrap()
            .iter()
            .map(|e| {
                let tolerance = model
                    .node(e)
                    .unwrap()
                    .data()
                    .as_edge()
                    .unwrap()
                    .tolerance
                    .get();
                let length =
                    ogeom::algo::linear_properties(model, e, Deflection::default(), T).unwrap();
                tolerance * length.mass
            })
            .sum::<f64>();
    let mass = ogeom::algo::volume_properties(model, shape, Deflection::default(), T).unwrap();
    let skin = ogeom::algo::surface_properties(model, shape, Deflection::default(), T).unwrap();
    let off = |got: f64, want: f64, slack: f64| (got - want).abs() > slack;
    let reach = centre.to_vector().magnitude();
    let rho = ogeom::algo::shape_bounds(model, shape, T)
        .unwrap()
        .corners()
        .iter()
        .map(|c| c.to_vector().magnitude())
        .fold(0.0, f64::max);
    let (volume_slack, moment_slack) = if exact.fitted {
        (rho / 3.0 * strip, rho * rho / 3.0 * strip)
    } else {
        (0.0, 0.0)
    };
    let centre_slack = (moment_slack + reach * volume_slack) / (volume - volume_slack);
    let near = (mass.centre - centre).magnitude() <= 1e-9 * (1.0 + reach) + centre_slack;
    let area_slack = 1e-9 * area + strip;
    let planar = ogeom::topo::explore_unique(model, shape, ogeom::topo::ShapeType::Face)
        .unwrap()
        .iter()
        .all(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::Plane(_))
            )
        });
    let faulty = (mass.deflection != 0.0 && !planar)
        || (skin.deflection != 0.0 && !planar)
        || off(mass.mass, volume, 1e-9 * volume + volume_slack)
        || off(skin.mass, area, area_slack)
        || !near;
    faulty.then(|| {
        format!(
            "volume {} against {volume}, area {} against {area}, centre {:?} against \
             {centre:?}, measured to {} and {}",
            mass.mass, skin.mass, mass.centre, mass.deflection, skin.deflection
        )
    })
}

/// Every solid under every placing, written both ways and read back.
#[test]
fn balls_cut_bored_and_placed_read_back_from_iges_as_written() {
    let mut faults = Vec::new();
    for (name, build) in solids() {
        for (placing, levels, k) in placings() {
            for faces in [false, true] {
                let case = format!(
                    "{name}, {placing}, {}",
                    if faces { "faces" } else { "solid" }
                );
                let mut model = Model::new();
                let exact = build(&mut model);
                let whole = levels
                    .iter()
                    .fold(Transform::IDENTITY, |t, level| *level * t);
                let placed = levels
                    .iter()
                    .fold(exact.shape.clone(), |s, level| model.placed(&s, *level));
                let mut document = Document::over(model);
                document.add_part("part", placed);
                let options = ogeom::io::IgesOptions::default().with_solids_as_faces(faces);
                let text = ogeom::io::write_iges_with(&document, options, T)
                    .unwrap()
                    .text;
                let import = match ogeom::io::read_iges(&text, T) {
                    Ok(import) => import,
                    Err(e) => {
                        faults.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                if import.solids.len() != 1 {
                    faults.push(format!(
                        "{case}: {} solids, {:?}",
                        import.solids.len(),
                        import.report.warnings
                    ));
                    continue;
                }
                let found = fault(import.document.model(), &import.solids[0], &exact, k, whole);
                if let Some(found) = found {
                    faults.push(format!("{case}: {found}, {:?}", import.report.warnings));
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A box with its corner at `lo`, `size` along each axis.
fn block(m: &mut Model, lo: [f64; 3], size: f64) -> Shape {
    let corner = Frame::new(
        Point::new(lo[0], lo[1], lo[2]),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    ogeom::algo::make_box(m, corner, (size, size, size), T)
        .unwrap()
        .shape
}

/// A cube of side `size` centred at `at`, in closed form.
fn cube(m: &mut Model, at: [f64; 3], size: f64) -> Exact {
    let h = size / 2.0;
    Exact {
        shape: block(m, [at[0] - h, at[1] - h, at[2] - h], size),
        volume: size.powi(3),
        area: 6.0 * size * size,
        centre: Point::new(at[0], at[1], at[2]),
        fitted: true,
    }
}

/// A ball of radius `r` about the origin, in closed form.
fn sphere(m: &mut Model, r: f64) -> Exact {
    Exact {
        shape: ogeom::algo::make_sphere(m, Frame::WORLD, r, T)
            .unwrap()
            .shape,
        volume: 4.0 / 3.0 * PI * r.powi(3),
        area: 4.0 * PI * r * r,
        centre: Point::ORIGIN,
        fitted: true,
    }
}

/// A cube of side `size` about the origin with a ball's cavity of radius
/// `r` at its middle, in closed form.
fn hollow(m: &mut Model, size: f64, r: f64) -> Exact {
    let outer = cube(m, [0.0; 3], size);
    let inner = sphere(m, r);
    Exact {
        shape: ogeom::boolean::cut(m, &outer.shape, &inner.shape, T)
            .unwrap()
            .shape,
        volume: outer.volume - inner.volume,
        area: outer.area + inner.area,
        centre: Point::ORIGIN,
        fitted: true,
    }
}

type Bodies = fn(&mut Model) -> Vec<Exact>;

/// Separate bodies, some inside or across others, some with cavities.
fn bodies() -> Vec<(&'static str, Bodies)> {
    vec![
        ("a box inside a box", |m| {
            vec![cube(m, [0.0; 3], 4.0), cube(m, [0.0; 3], 1.0)]
        }),
        ("a drum across a box", |m| {
            let corner =
                Frame::new(Point::new(-1.0, -1.0, -2.0), Direction::Z, Direction::X, T).unwrap();
            let tall = ogeom::algo::make_box(m, corner, (2.0, 2.0, 4.0), T)
                .unwrap()
                .shape;
            // Its seam stands at 45 degrees, inside the box, and so do its
            // two vertices; its wall crosses the box's sides.
            let seam = Direction::new(Vector::new(1.0, 1.0, 0.0), T).unwrap();
            let seat = Frame::new(Point::new(0.0, 0.0, -1.5), Direction::Z, seam, T).unwrap();
            let (r, h) = (1.3, 3.0);
            vec![
                Exact {
                    shape: tall,
                    volume: 16.0,
                    area: 40.0,
                    centre: Point::ORIGIN,
                    fitted: true,
                },
                Exact {
                    shape: ogeom::algo::make_cylinder(m, seat, r, h, T).unwrap().shape,
                    volume: PI * r * r * h,
                    area: TAU * r * h + TAU * r * r,
                    centre: Point::ORIGIN,
                    fitted: true,
                },
            ]
        }),
        ("a ball across a box", |m| {
            let corner =
                Frame::new(Point::new(-1.0, -1.0, -2.0), Direction::Z, Direction::X, T).unwrap();
            let tall = ogeom::algo::make_box(m, corner, (2.0, 2.0, 4.0), T)
                .unwrap()
                .shape;
            // Its poles lie inside the box, its equator outside.
            vec![
                Exact {
                    shape: tall,
                    volume: 16.0,
                    area: 40.0,
                    centre: Point::ORIGIN,
                    fitted: true,
                },
                sphere(m, 1.3),
            ]
        }),
        ("a cavity beside two boxes that cross", |m| {
            vec![
                hollow(m, 4.0, 1.5),
                cube(m, [11.0, 1.0, 1.0], 2.0),
                cube(m, [12.0, 2.0, 2.0], 2.0),
            ]
        }),
        ("a hollow box in another's cavity", |m| {
            vec![hollow(m, 6.0, 2.5), hollow(m, 2.0, 0.5)]
        }),
    ]
}

/// Bodies written as trimmed surfaces, each as a part and all as one
/// compound, unplaced, turned and mirrored, read back as one solid each:
/// a shell inside another is a cavity of it only where its faces face
/// into what it encloses, and shells that cross are told apart from the
/// rest.
#[test]
fn separate_bodies_read_back_from_iges_trimmed_surfaces_one_solid_each() {
    let mut faults = Vec::new();
    for (name, build) in bodies() {
        for (placing, levels, k) in placings().into_iter().take(3) {
            for compound in [false, true] {
                let case = format!(
                    "{name}, {placing}, {}",
                    if compound { "one compound" } else { "parts" }
                );
                let mut model = Model::new();
                let exact = build(&mut model);
                let whole = levels
                    .iter()
                    .fold(Transform::IDENTITY, |t, level| *level * t);
                let placed: Vec<Shape> = exact
                    .iter()
                    .map(|e| {
                        levels
                            .iter()
                            .fold(e.shape.clone(), |s, level| model.placed(&s, *level))
                    })
                    .collect();
                let together = compound.then(|| {
                    ogeom::algo::make_compound(&mut model, &placed)
                        .unwrap()
                        .shape
                });
                let mut document = Document::over(model);
                match together {
                    Some(all) => {
                        document.add_part("bodies", all);
                    }
                    None => {
                        for (i, body) in placed.into_iter().enumerate() {
                            document.add_part(format!("body {i}"), body);
                        }
                    }
                }
                let options = ogeom::io::IgesOptions::default().with_solids_as_faces(true);
                let text = ogeom::io::write_iges_with(&document, options, T)
                    .unwrap()
                    .text;
                let import = match ogeom::io::read_iges(&text, T) {
                    Ok(import) => import,
                    Err(e) => {
                        faults.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                let model = import.document.model();
                if import.solids.len() != exact.len() {
                    let volumes: Vec<f64> = import
                        .solids
                        .iter()
                        .map(|s| {
                            ogeom::algo::volume_properties(model, s, Deflection::default(), T)
                                .unwrap()
                                .mass
                        })
                        .collect();
                    faults.push(format!(
                        "{case}: {} solids of volumes {volumes:?}, {:?}",
                        import.solids.len(),
                        import.report.warnings
                    ));
                    continue;
                }
                // Each body is the one read-back solid that matches it.
                let mut unmatched: Vec<&Shape> = import.solids.iter().collect();
                for body in &exact {
                    let found = unmatched
                        .iter()
                        .position(|s| fault(model, s, body, k, whole).is_none());
                    match found {
                        Some(i) => {
                            unmatched.remove(i);
                        }
                        None => faults.push(format!(
                            "{case}: no solid reads back with volume {}, {:?}",
                            body.volume, import.report.warnings
                        )),
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A prism on a regular polygon of 2000 sides, written as trimmed surfaces:
/// each cap's boundary is 2000 segments, every one found where the one
/// before it ends, and it reads back with the polygon's area and volume.
#[test]
fn a_prism_on_a_polygon_of_many_sides_reads_back_from_iges_trimmed_surfaces() {
    let n = 2000_u32;
    let step = TAU / f64::from(n);
    let corners: Vec<Point> = (0..n)
        .map(|i| {
            let a = step * f64::from(i);
            Point::new(a.cos(), a.sin(), 0.0)
        })
        .collect();
    let mut model = Model::new();
    let ring = ogeom::algo::make_polygon(&mut model, &corners, true, T)
        .unwrap()
        .shape;
    let plane = ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(Frame::WORLD));
    let cap = ogeom::algo::make_face(&mut model, plane.into(), &[ring], T)
        .unwrap()
        .shape;
    let prism = ogeom::algo::make_prism(&mut model, &cap, Vector::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    let polygon = f64::from(n) / 2.0 * step.sin();
    let exact = Exact {
        shape: prism.clone(),
        volume: polygon,
        area: 2.0 * polygon + f64::from(n) * 2.0 * (step / 2.0).sin(),
        centre: Point::new(0.0, 0.0, 0.5),
        fitted: false,
    };
    let mut document = Document::over(model);
    document.add_part("prism", prism);
    let options = ogeom::io::IgesOptions::default().with_solids_as_faces(true);
    let text = ogeom::io::write_iges_with(&document, options, T)
        .unwrap()
        .text;
    let import = ogeom::io::read_iges(&text, T).unwrap();
    assert_eq!(import.solids.len(), 1, "{:?}", import.report.warnings);
    let found = fault(
        import.document.model(),
        &import.solids[0],
        &exact,
        1.0,
        Transform::IDENTITY,
    );
    assert!(found.is_none(), "{found:?}");
}

/// A body's volume, area and centre in closed form.
#[derive(Clone, Copy)]
struct Measure {
    volume: f64,
    area: f64,
    centre: Point,
}

/// A frame at `at` with the world's axes.
fn seat(at: [f64; 3]) -> Frame {
    Frame::new(
        Point::new(at[0], at[1], at[2]),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap()
}

/// A box with its corner at `lo` and `size` along each axis.
fn boxed(m: &mut Model, lo: [f64; 3], size: f64) -> (Shape, Measure) {
    let h = size / 2.0;
    (
        block(m, lo, size),
        Measure {
            volume: size.powi(3),
            area: 6.0 * size * size,
            centre: Point::new(lo[0] + h, lo[1] + h, lo[2] + h),
        },
    )
}

/// A ball of radius `r` about `at`.
fn balled(m: &mut Model, at: [f64; 3], r: f64) -> (Shape, Measure) {
    (
        ogeom::algo::make_sphere(m, seat(at), r, T).unwrap().shape,
        Measure {
            volume: 4.0 / 3.0 * PI * r.powi(3),
            area: 4.0 * PI * r * r,
            centre: Point::new(at[0], at[1], at[2]),
        },
    )
}

/// A drum of radius `r` and height `h` standing up `z` from `at`.
fn drummed(m: &mut Model, at: [f64; 3], r: f64, h: f64) -> (Shape, Measure) {
    (
        ogeom::algo::make_cylinder(m, seat(at), r, h, T)
            .unwrap()
            .shape,
        Measure {
            volume: PI * r * r * h,
            area: TAU * r * h + TAU * r * r,
            centre: Point::new(at[0], at[1], at[2] + h / 2.0),
        },
    )
}

/// A cone of radius `r0` at `at` narrowing to `r1` at height `h` up `z`,
/// pointed where `r1` is nought.
fn coned(m: &mut Model, at: [f64; 3], r0: f64, r1: f64, h: f64) -> (Shape, Measure) {
    let sum = r0 * r0 + r0 * r1 + r1 * r1;
    let slant = h.hypot(r0 - r1);
    let up = h * (r0 * r0 + 2.0 * r0 * r1 + 3.0 * r1 * r1) / (4.0 * sum);
    (
        ogeom::algo::make_cone(m, seat(at), r0, r1, h, T)
            .unwrap()
            .shape,
        Measure {
            volume: PI * h / 3.0 * sum,
            area: PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1),
            centre: Point::new(at[0], at[1], at[2] + up),
        },
    )
}

/// A torus of core radius `a` and tube radius `b` about `z` through `at`.
fn tored(m: &mut Model, at: [f64; 3], a: f64, b: f64) -> (Shape, Measure) {
    (
        ogeom::algo::make_torus(m, seat(at), a, b, T).unwrap().shape,
        Measure {
            volume: 2.0 * PI * PI * a * b * b,
            area: 4.0 * PI * PI * a * b,
            centre: Point::new(at[0], at[1], at[2]),
        },
    )
}

/// `outer` with `inner`, lying inside it, cut out: a solid with a cavity,
/// in B-spline form where `splines`.
fn hollowed(
    m: &mut Model,
    outer: (Shape, Measure),
    inner: (Shape, Measure),
    splines: bool,
) -> Exact {
    let (o, i) = (outer.1, inner.1);
    let mut shape = ogeom::boolean::cut(m, &outer.0, &inner.0, T).unwrap().shape;
    if splines {
        shape = ogeom::algo::to_nurbs(m, &shape, T).unwrap().shape;
    }
    let volume = o.volume - i.volume;
    let moment = o.centre.to_vector() * o.volume - i.centre.to_vector() * i.volume;
    Exact {
        shape,
        volume,
        area: o.area + i.area,
        centre: Point::from_vector(moment * (1.0 / volume)),
        fitted: true,
    }
}

/// Solids each with one cavity, its walls on planes, cylinders, cones,
/// spheres, tori and B-spline patches, some near their outer walls.
fn cavities() -> Vec<(&'static str, Solid)> {
    vec![
        ("box with a truncated cone", |m| {
            let (o, i) = (
                boxed(m, [-3.0; 3], 6.0),
                coned(m, [0.0, 0.0, -1.0], 1.5, 0.5, 2.0),
            );
            hollowed(m, o, i, false)
        }),
        ("box with a pointed cone", |m| {
            let (o, i) = (
                boxed(m, [-3.0; 3], 6.0),
                coned(m, [0.0, 0.0, -1.0], 1.5, 0.0, 2.0),
            );
            hollowed(m, o, i, false)
        }),
        ("ball with a cone", |m| {
            let (o, i) = (
                balled(m, [0.0; 3], 3.0),
                coned(m, [0.0, 0.0, -1.0], 2.0, 1.0, 2.0),
            );
            hollowed(m, o, i, false)
        }),
        ("ball with a ball off its centre", |m| {
            let (o, i) = (balled(m, [0.0; 3], 3.0), balled(m, [1.0, 0.5, 0.0], 1.5));
            hollowed(m, o, i, false)
        }),
        ("ball with a torus", |m| {
            let (o, i) = (balled(m, [0.0; 3], 3.0), tored(m, [0.0; 3], 1.8, 0.6));
            hollowed(m, o, i, false)
        }),
        ("drum with a torus near its wall", |m| {
            let (o, i) = (
                drummed(m, [0.0, 0.0, -3.0], 3.0, 6.0),
                tored(m, [0.0; 3], 2.0, 0.6),
            );
            hollowed(m, o, i, false)
        }),
        ("drum with a drum near its wall", |m| {
            let (o, i) = (
                drummed(m, [0.0, 0.0, -3.0], 3.0, 6.0),
                drummed(m, [2.0, 0.0, -1.0], 0.8, 2.0),
            );
            hollowed(m, o, i, false)
        }),
        ("box with a ball, as B-splines", |m| {
            let (o, i) = (boxed(m, [-3.0; 3], 6.0), balled(m, [0.0; 3], 1.5));
            hollowed(m, o, i, true)
        }),
        ("ball with a ball, as B-splines", |m| {
            let (o, i) = (balled(m, [0.0; 3], 3.0), balled(m, [0.5, 0.0, 0.0], 1.5));
            hollowed(m, o, i, true)
        }),
        ("ball 3 hollowed to 2.99", |m| {
            let (o, i) = (balled(m, [0.0; 3], 3.0), balled(m, [0.0; 3], 2.99));
            hollowed(m, o, i, false)
        }),
        ("box 6 hollowed to 5.998", |m| {
            let (o, i) = (boxed(m, [-3.0; 3], 6.0), boxed(m, [-2.999; 3], 5.998));
            hollowed(m, o, i, false)
        }),
    ]
}

/// Each solid with a cavity, written as trimmed surfaces unplaced, turned
/// and mirrored, reads back as one solid with its cavity: which of two
/// shells holds the other is shown by bounds that move with the shells.
#[test]
fn cavities_of_every_kind_read_back_from_iges_trimmed_surfaces_under_every_placing() {
    let mut faults = Vec::new();
    for (name, build) in cavities() {
        for (placing, levels, k) in placings().into_iter().take(3) {
            let case = format!("{name}, {placing}");
            let mut model = Model::new();
            let exact = build(&mut model);
            let whole = levels
                .iter()
                .fold(Transform::IDENTITY, |t, level| *level * t);
            let placed = levels
                .iter()
                .fold(exact.shape.clone(), |s, level| model.placed(&s, *level));
            let mut document = Document::over(model);
            document.add_part("part", placed);
            let options = ogeom::io::IgesOptions::default().with_solids_as_faces(true);
            let text = ogeom::io::write_iges_with(&document, options, T)
                .unwrap()
                .text;
            let import = ogeom::io::read_iges(&text, T).unwrap();
            if import.solids.len() != 1 {
                faults.push(format!(
                    "{case}: {} solids, {:?}",
                    import.solids.len(),
                    import.report.warnings
                ));
                continue;
            }
            if let Some(found) = fault(import.document.model(), &import.solids[0], &exact, k, whole)
            {
                faults.push(format!("{case}: {found}, {:?}", import.report.warnings));
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A prism on a regular `n`-gon of radius 10 and height 10 about the
/// origin, hollowed to a prism of radius 9.9 and height 9.8 given facing
/// into its cavity, written as trimmed surfaces unplaced, turned and
/// mirrored: each reads back as one solid with the two polygons' volume.
#[test]
fn hollow_prisms_on_many_sided_polygons_read_back_from_iges_trimmed_surfaces() {
    fn prism(m: &mut Model, n: usize, r: f64, h: f64) -> Shape {
        let step = TAU / f64::from(u32::try_from(n).unwrap());
        let ring = |z: f64| -> Vec<Point> {
            (0..n)
                .map(|k| {
                    let (sin, cos) = (step * f64::from(u32::try_from(k).unwrap())).sin_cos();
                    Point::new(r * cos, r * sin, z)
                })
                .collect()
        };
        let mut points = ring(-h / 2.0);
        points.extend(ring(h / 2.0));
        let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
        faces.extend((0..n).map(|k| vec![k, (k + 1) % n, n + (k + 1) % n, n + k]));
        ogeom::algo::make_polyhedron(m, &points, &faces, T)
            .unwrap()
            .shape
    }
    let polygon = |n: f64, r: f64| n / 2.0 * r * r * (TAU / n).sin();
    let rim = |n: f64, r: f64| n * 2.0 * r * (PI / n).sin();
    let mut faults = Vec::new();
    for n in [64_usize, 256, 1024] {
        let sides = f64::from(u32::try_from(n).unwrap());
        for (placing, levels, k) in placings().into_iter().take(3) {
            let mut model = Model::new();
            let outer = prism(&mut model, n, 10.0, 10.0);
            let inner = prism(&mut model, n, 9.9, 9.8).reversed();
            let whole = levels
                .iter()
                .fold(Transform::IDENTITY, |t, level| *level * t);
            let both: Vec<Shape> = [outer, inner]
                .iter()
                .map(|s| {
                    levels
                        .iter()
                        .fold(s.clone(), |s, level| model.placed(&s, *level))
                })
                .collect();
            let all = ogeom::algo::make_compound(&mut model, &both).unwrap().shape;
            let exact = Exact {
                shape: all.clone(),
                volume: polygon(sides, 10.0) * 10.0 - polygon(sides, 9.9) * 9.8,
                area: 2.0 * polygon(sides, 10.0)
                    + rim(sides, 10.0) * 10.0
                    + 2.0 * polygon(sides, 9.9)
                    + rim(sides, 9.9) * 9.8,
                centre: Point::ORIGIN,
                fitted: false,
            };
            let mut document = Document::over(model);
            document.add_part("part", all);
            let options = ogeom::io::IgesOptions::default().with_solids_as_faces(true);
            let text = ogeom::io::write_iges_with(&document, options, T)
                .unwrap()
                .text;
            let import = ogeom::io::read_iges(&text, T).unwrap();
            let case = format!("{n}-gon, {placing}");
            if import.solids.len() != 1 {
                faults.push(format!(
                    "{case}: {} solids, {:?}",
                    import.solids.len(),
                    import.report.warnings
                ));
                continue;
            }
            if let Some(found) = fault(import.document.model(), &import.solids[0], &exact, k, whole)
            {
                faults.push(format!("{case}: {found}"));
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A ball's cavity touching its box's wall at a point, written as
/// trimmed surfaces: the cavity's shell cannot be shown clear of the box's,
/// so the two read back as solids of their own, the box and the ball, and
/// the reader says why.
#[test]
fn a_cavity_touching_its_wall_reads_back_as_its_own_solid_and_says_so() {
    let mut model = Model::new();
    let (outer, inner) = (
        boxed(&mut model, [-2.0; 3], 4.0),
        balled(&mut model, [1.0, 0.0, 0.0], 1.0),
    );
    let solid = ogeom::boolean::cut(&mut model, &outer.0, &inner.0, T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("part", solid);
    let options = ogeom::io::IgesOptions::default().with_solids_as_faces(true);
    let text = ogeom::io::write_iges_with(&document, options, T)
        .unwrap()
        .text;
    let import = ogeom::io::read_iges(&text, T).unwrap();
    let model = import.document.model();
    let mut volumes: Vec<f64> = import
        .solids
        .iter()
        .map(|s| {
            ogeom::algo::volume_properties(model, s, Deflection::default(), T)
                .unwrap()
                .mass
        })
        .collect();
    volumes.sort_by(f64::total_cmp);
    assert_eq!(volumes.len(), 2, "{volumes:?}");
    assert!((volumes[0] - 4.0 / 3.0 * PI).abs() < 1e-6, "{volumes:?}");
    assert!((volumes[1] - 64.0).abs() < 1e-9, "{volumes:?}");
    let named = import.report.warnings.iter().any(|w| {
        w.contains("a closed shell facing in could not be shown to be a cavity of any other")
    });
    assert!(named, "{:?}", import.report.warnings);
}

/// Boxes 9.3e13 from the origin either way, written as trimmed surfaces,
/// read back as one solid each where they were written: the reader's
/// search for a segment walking back over another keys points by cells
/// whose numbers saturate there rather than overflow.
#[test]
fn boxes_far_from_the_origin_read_back_from_iges_trimmed_surfaces() {
    for at in [9.3e13_f64, -9.3e13] {
        let size = at.abs() * 1e-6;
        let mut model = Model::new();
        let lo = [at; 3];
        let shape = block(&mut model, lo, size);
        let mut document = Document::over(model);
        document.add_part("part", shape);
        let options = ogeom::io::IgesOptions::default().with_solids_as_faces(true);
        let text = ogeom::io::write_iges_with(&document, options, T)
            .unwrap()
            .text;
        let import = ogeom::io::read_iges(&text, T).unwrap();
        assert_eq!(
            import.solids.len(),
            1,
            "{at:e}: {:?}",
            import.report.warnings
        );
        // Its corners, read off its vertices: measuring it would mesh it.
        let model = import.document.model();
        let mut corners: Vec<[bool; 3]> = Vec::new();
        for vertex in
            ogeom::topo::explore_unique(model, &import.solids[0], ogeom::topo::ShapeType::Vertex)
                .unwrap()
        {
            let p = model
                .node(&vertex)
                .unwrap()
                .data()
                .as_vertex()
                .unwrap()
                .point;
            let mut corner = [false; 3];
            for (k, got) in [p.x, p.y, p.z].into_iter().enumerate() {
                let high = (got - (at + size)).abs() <= 1e-9 * at.abs();
                assert!(
                    high || (got - at).abs() <= 1e-9 * at.abs(),
                    "{at:e}: a vertex at {p:?}"
                );
                corner[k] = high;
            }
            corners.push(corner);
        }
        corners.sort_unstable();
        corners.dedup();
        assert_eq!(corners.len(), 8, "{at:e}: {corners:?}");
    }
}
