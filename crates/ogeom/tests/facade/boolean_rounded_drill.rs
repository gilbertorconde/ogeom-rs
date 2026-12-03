//! Holes drilled beside the corner of a box rounded on every edge. A hole
//! crosses a fillet's tangent line on a flat face, where the section on
//! the flat and the section on the fillet meet tangentially, and near the
//! corner it crosses fillets and the corner ball together. Oblique tools
//! through a slanted box rounded on every edge take its volume, Steiner's,
//! in two shares.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    Built, check, make_box, make_cone, make_cylinder, surface_properties, volume_properties,
};
use ogeom::core::{OgeomResult, Tolerances};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    volume_properties(model, shape, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass
}

/// Cut and common with each hole are valid and share the box's volume.
#[test]
fn holes_beside_a_rounded_corner_cut_and_fill_valid() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let edges = explore_unique(&model, &block, ShapeType::Edge).unwrap();
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let whole = steiner((20.0, 20.0, 10.0), 2.0);
    for (x, y, r) in [
        (4.3, 2.3, 1.4),
        (1.1, 4.45, 1.0),
        (0.65, 4.5, 0.75),
        (1.1, 0.6, 1.4),
        (1.35, 1.9, 1.4),
        (4.6, 3.0, 1.3),
    ] {
        let at = Frame::new(Point::new(x, y, -5.0), Direction::Z, Direction::X, T).unwrap();
        let drill = make_cylinder(&mut model, at, r, 20.0, T).unwrap().shape;
        let mut shares = 0.0;
        for (name, made) in [
            ("cut", ogeom::boolean::cut(&mut model, &rounded, &drill, T)),
            (
                "common",
                ogeom::boolean::common(&mut model, &rounded, &drill, T),
            ),
        ] {
            let made = made.unwrap_or_else(|e| panic!("{name} at ({x}, {y}): {e}"));
            let diagnosis = check(&model, &made.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{name} at ({x}, {y}): {diagnosis}");
            shares += volume(&model, &made.shape);
        }
        assert!(
            (shares - whole).abs() < whole * 1e-4,
            "at ({x}, {y}): {shares} against {whole}"
        );
    }
}

/// A box of sides `dims` on `frame` rounded at `r` on all twelve edges.
fn rounded_box(model: &mut Model, frame: Frame, dims: (f64, f64, f64), r: f64) -> Shape {
    let block = make_box(model, frame, dims, T).unwrap().shape;
    let edges = explore_unique(model, &block, ShapeType::Edge).unwrap();
    ogeom::fillet::BlendRequest::new()
        .round(edges.iter().cloned(), r)
        .build(model, &block, T)
        .unwrap()
        .shape
}

/// Steiner's volume of a box of sides `dims` rounded at `r`: the box
/// shrunk by `r`, its faces swept out by `r`, quarter drums along its
/// edges and eighth balls at its corners.
fn steiner(dims: (f64, f64, f64), r: f64) -> f64 {
    use core::f64::consts::PI;
    let (a, b, c) = (dims.0 - 2.0 * r, dims.1 - 2.0 * r, dims.2 - 2.0 * r);
    a * b * c
        + 2.0 * r * (a * b + b * c + a * c)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r
}

fn frame(at: (f64, f64, f64), z: (f64, f64, f64), x: (f64, f64, f64)) -> Frame {
    let dir = |v: (f64, f64, f64)| Direction::new(Vector::new(v.0, v.1, v.2), T).unwrap();
    Frame::new(Point::new(at.0, at.1, at.2), dir(z), dir(x), T).unwrap()
}

/// Cut and common of `rounded` with `tool` are valid and add up to `whole`.
/// Their volumes integrate on the exact surfaces and land within 1e-9 of
/// it; a piece kept on the wrong side moves the sum by far more than 1e-8.
fn shares_add_up(model: &mut Model, rounded: &Shape, tool: &Shape, whole: f64) {
    let mut shares = 0.0;
    for (name, made) in [
        ("cut", ogeom::boolean::cut(model, rounded, tool, T)),
        ("common", ogeom::boolean::common(model, rounded, tool, T)),
    ] {
        let made = made.unwrap_or_else(|e| panic!("{name}: {e}"));
        let diagnosis = check(model, &made.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{name}: {diagnosis}");
        shares += volume(model, &made.shape);
    }
    assert!(
        (shares - whole).abs() < whole * 1e-8,
        "{shares} against Steiner's {whole}, off {:.3e}",
        shares - whole
    );
}

/// A cone whose sections with a flat face and the band beside it reach
/// their tangent seam about 1e-4 apart: the sections meet there, and the
/// cut's wires close.
#[test]
fn a_cone_across_a_band_seam_of_a_rounded_box_cuts_and_fills() {
    let mut model = Model::new();
    let dims = (
        2.076_536_253_795_200_3,
        3.666_203_699_331_365,
        5.245_926_180_077_518,
    );
    let r = 0.622_537_196_054_406_9;
    let box_at = frame(
        (
            0.962_314_625_792_049_8,
            0.446_895_910_791_789_6,
            -1.887_915_774_776_346_2,
        ),
        (
            0.816_217_070_618_454_5,
            0.003_544_934_433_293_659_2,
            0.577_734_478_000_831,
        ),
        (
            -0.577_745_353_621_324_3,
            0.005_008_151_048_799_099,
            0.816_201_705_947_766_1,
        ),
    );
    let rounded = rounded_box(&mut model, box_at, dims, r);
    let cone_at = frame(
        (2.0, -0.194_198_616_922_097_06, -1.0),
        (
            -0.682_823_087_852_392_9,
            0.716_101_356_864_785_5,
            -0.144_746_251_737_779_47,
        ),
        (0.0, -0.198_124_102_422_413_02, -0.980_176_943_229_799_3),
    );
    let cone = make_cone(&mut model, cone_at, 1.25, 0.362_179_447_369_744_4, 4.5, T)
        .unwrap()
        .shape;
    shares_add_up(&mut model, &rounded, &cone, steiner(dims, r));
}

/// A drum of radius 3 through a corner ball and its three bands: the
/// pieces kept round the corner close into a shell.
#[test]
fn a_drum_through_a_rounded_corner_cuts_and_fills() {
    let mut model = Model::new();
    let dims = (
        4.331_777_386_478_203,
        5.495_657_236_386_767_5,
        4.455_939_974_181_635,
    );
    let r = 1.391_219_955_259_229_3;
    let box_at = frame(
        (
            0.116_477_004_812_492_49,
            -2.785_948_483_551_330_4,
            0.633_106_713_016_488_7,
        ),
        (
            -0.585_918_674_241_867_6,
            -0.519_831_238_160_654,
            -0.621_670_966_834_281_5,
        ),
        (0.0, -0.767_144_730_889_939_4, 0.641_474_053_931_881_7),
    );
    let rounded = rounded_box(&mut model, box_at, dims, r);
    let drum_at = frame(
        (1.0, -1.0, 0.096_822_504_618_094_38),
        (
            0.467_693_076_303_335_56,
            -0.786_658_129_279_117_3,
            0.403_028_750_856_563_5,
        ),
        (
            -0.883_890_935_793_507_5,
            -0.416_244_296_193_946_7,
            0.213_254_541_588_411_87,
        ),
    );
    let drum = make_cylinder(&mut model, drum_at, 3.0, 4.579_880_319_455_027, T)
        .unwrap()
        .shape;
    shares_add_up(&mut model, &rounded, &drum, steiner(dims, r));
}

/// Cut, common and the drill less the part of `rounded` with `drill` are
/// valid; cut and common add up to `whole`, and the drill less the part and
/// the common to the drill's `drilled` volume, each to 1e-9 of it.
fn three_ways_add_up(
    model: &mut Model,
    rounded: &Shape,
    drill: &Shape,
    whole: f64,
    drilled: f64,
    what: &str,
) {
    let mut shares = Vec::new();
    for (name, made) in [
        ("cut", ogeom::boolean::cut(model, rounded, drill, T)),
        ("common", ogeom::boolean::common(model, rounded, drill, T)),
        (
            "drill less the part",
            ogeom::boolean::cut(model, drill, rounded, T),
        ),
    ] {
        let made = made.unwrap_or_else(|e| panic!("{what}, {name}: {e}"));
        let diagnosis = check(model, &made.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{what}, {name}: {diagnosis}");
        shares.push(volume(model, &made.shape));
    }
    let (cut, common, rest) = (shares[0], shares[1], shares[2]);
    assert!(
        (cut + common - whole).abs() < whole * 1e-9,
        "{what}: cut {cut} + common {common} against Steiner's {whole}"
    );
    assert!(
        (rest + common - drilled).abs() < drilled * 1e-9,
        "{what}: drill less the part {rest} + common {common} against the drill's {drilled}"
    );
}

/// A drill whose axis lies in a flat face of a box rounded at 2 on every
/// edge, its radius standing it on that face's tangent line with a round,
/// and its seam on that line. The drill crosses the face and the round at
/// right angles along the line, so neither section splits anything there:
/// the drill's piece inside the box is bounded by its own seam. At the line's
/// ends the edges where the round meets the corner balls run onto the drill
/// as contacts, tangent to the seam where they end on it, and the seam splits
/// at those ends.
#[test]
fn a_drill_with_its_seam_on_a_rounds_tangent_line_cuts_fills_and_is_cut() {
    use core::f64::consts::PI;
    let dims = (20.0, 14.0, 10.0);
    let mut model = Model::new();
    let rounded = rounded_box(&mut model, Frame::WORLD, dims, 2.0);
    let whole = steiner(dims, 2.0);
    // Along y in the face x = 0, the lowest line on the bottom round's
    // tangent line z = 2; along x in the faces y = 0 and y = 14, the same;
    // along y in the bottom face, the line toward -x on the side round's
    // tangent line x = 2.
    let cases = [
        (
            (0.0, -3.0, 2.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, -1.0),
            1.124_596_711_687_329_2,
            20.0,
        ),
        (
            (-5.0, 0.0, 2.0),
            (1.0, 0.0, 0.0),
            (0.0, 0.0, -1.0),
            1.38,
            30.0,
        ),
        (
            (-5.0, 0.0, 2.0),
            (1.0, 0.0, 0.0),
            (0.0, 0.0, -1.0),
            1.18,
            30.0,
        ),
        (
            (-5.0, 14.0, 2.0),
            (1.0, 0.0, 0.0),
            (0.0, 0.0, -1.0),
            1.38,
            30.0,
        ),
        (
            (2.0, -3.0, 0.0),
            (0.0, 1.0, 0.0),
            (-1.0, 0.0, 0.0),
            3.860_952_736_605_640_6,
            20.0,
        ),
    ];
    for (line, axis, seam, r, length) in cases {
        let at = (
            line.0 - seam.0 * r,
            line.1 - seam.1 * r,
            line.2 - seam.2 * r,
        );
        let drill = make_cylinder(&mut model, frame(at, axis, seam), r, length, T)
            .unwrap()
            .shape;
        let what = format!("radius {r} along {axis:?}, seam toward {seam:?}");
        three_ways_add_up(
            &mut model,
            &rounded,
            &drill,
            whole,
            PI * r * r * length,
            &what,
        );
    }
}

/// The area of a box of sides `dims` rounded at `r`: the shrunk box's
/// faces, quarter drums along its edges and eighth balls at its corners.
fn steiner_area(dims: (f64, f64, f64), r: f64) -> f64 {
    use core::f64::consts::PI;
    let (a, b, c) = (dims.0 - 2.0 * r, dims.1 - 2.0 * r, dims.2 - 2.0 * r);
    2.0 * (a * b + b * c + a * c) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r
}

/// A drill a few thousandths off level whose wall passes through the vertex
/// where a 20 by 14 by 10 box rounded at 2 has its bottom face, two rounds
/// and a corner ball meet, all four tangent there. It dips 2.6e-5 into the
/// ball and the round beside it. The section on the ball crosses the ball's
/// edge with that round at the vertex and again 1.2e-4 short of the drill's
/// seam, and the stretch between stands 3e-5 inside the ball's trim in its
/// chart, nearer than the trim's chords bow: it is read on the exact
/// pcurves, and the ball's piece closes. The dent holds about 4e-9, so
/// the cut keeps Steiner's volume and area to well within 1e-9 of them,
/// and the drill less the part keeps the drill's.
#[test]
fn a_drill_through_a_rounded_corner_s_tangent_vertex_cuts() {
    use core::f64::consts::PI;
    let dims = (20.0, 14.0, 10.0);
    let mut model = Model::new();
    let rounded = rounded_box(&mut model, Frame::WORLD, dims, 2.0);
    let (r, length) = (2.374_962_561_588_095, 41.251_553_528_623_18);
    let at = frame(
        (
            -2.613_085_651_134_533,
            2.122_335_763_364_345_6,
            -2.479_687_117_390_954,
        ),
        (
            0.999_969_512_574_439_3,
            -0.005_931_207_574_011,
            0.005_078_848_132_434_906,
        ),
        (-0.005_078_937_469_758_27, 0.0, 0.999_987_102_113_911_4),
    );
    let drill = make_cylinder(&mut model, at, r, length, T).unwrap().shape;
    three_ways_add_up(
        &mut model,
        &rounded,
        &drill,
        steiner(dims, 2.0),
        PI * r * r * length,
        "through the tangent vertex",
    );
    let area = |model: &mut Model, made: OgeomResult<Built>| {
        let made = made.unwrap();
        surface_properties(model, &made.shape, Deflection::with_chord(1e-3).unwrap(), T)
            .unwrap()
            .mass
    };
    let cut = ogeom::boolean::cut(&mut model, &rounded, &drill, T);
    let cut = area(&mut model, cut);
    let whole = steiner_area(dims, 2.0);
    assert!(
        (cut - whole).abs() < whole * 1e-9,
        "the cut's area {cut} against Steiner's {whole}"
    );
    let rest = ogeom::boolean::cut(&mut model, &drill, &rounded, T);
    let rest = area(&mut model, rest);
    let wall = 2.0 * PI * r * (r + length);
    assert!(
        (rest - wall).abs() < wall * 1e-9,
        "the drill less the part's area {rest} against the drill's {wall}"
    );
}

/// The nodes and weights of the `n`-point Gauss-Legendre rule on [-1, 1].
#[allow(clippy::cast_precision_loss, reason = "node counts")]
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    use core::f64::consts::PI;
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..64 {
                let (mut below, mut at) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    let next = ((2.0 * k - 1.0) * x * at - (k - 1.0) * below) / k;
                    below = at;
                    at = next;
                }
                slope = n as f64 * (x * at - below) / (x * x - 1.0);
                let step = at / slope;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

/// The integral of `f` between consecutive `cuts`, each stretch taken as
/// `a + (b - a)(1 - cos s) / 2` over `s` in [0, pi] by a 48-point
/// Gauss-Legendre rule. The substitution takes out a square root at
/// either end of a stretch, where a chord of the box vanishes; `f` is
/// smooth inside each stretch.
fn integrate(f: &dyn Fn(f64) -> f64, cuts: &[f64]) -> f64 {
    use core::f64::consts::PI;
    let rule = gauss_legendre(48);
    cuts.windows(2)
        .map(|w| {
            let (a, b) = (w[0], w[1]);
            rule.iter()
                .map(|(x, weight)| {
                    let s = PI * 0.5 * (x + 1.0);
                    let t = (b - a).mul_add((1.0 - s.cos()) * 0.5, a);
                    f(t) * (b - a) * 0.5 * s.sin() * weight * PI * 0.5
                })
                .sum::<f64>()
        })
        .sum()
}

/// What a drill of radius `rho` along x, centred at (`cy`, `cz`) across
/// x and through the whole length of a box from x = 0 to 20, y = 0 to 14
/// and z = 0 to 10, rounded at 2 on every edge, takes from it, for a disc
/// within 2 of the corner y = z = 0 across x: the volume, and the area of
/// the box's surface inside the drill and of the drill's wall inside the
/// box.
///
/// Across x the box is the rounded rectangle {dy^2 + dz^2 <= 4} near that
/// corner, dy and dz how far y and z stand below 2. The line along x at
/// (y, z) in it runs inside the box from 2 - h to 18 + h, with
/// h = sqrt(4 - dy^2 - dz^2): the volume is the integral of 16 + 2h over
/// the disc within the rectangle. The box's surface is the two graphs
/// x = 2 - h and x = 18 + h over the rectangle, each of area element 2 / h,
/// and the rectangle's outline swept from x = 2 to 18. The wall is the
/// integral of 16 + 2h round the circle within the rectangle. Along a row
/// of fixed z the integrals of h and 2 / h are closed forms in y, and the
/// rest is integrated between the places where the circle crosses y = 2,
/// z = 2, z = 0 or the outline.
fn along_x_through_corner(cy: f64, cz: f64, rho: f64) -> (f64, f64, f64) {
    use core::f64::consts::PI;
    let reach = |z: f64| {
        let dz = (2.0 - z).max(0.0);
        (4.0 - dz * dz).max(0.0).sqrt()
    };
    let h = |y: f64, z: f64| {
        let (dy, dz) = ((2.0 - y).max(0.0), (2.0 - z).max(0.0));
        (4.0 - dy * dy - dz * dz).max(0.0).sqrt()
    };
    // Along a row, sqrt(a^2 - u^2) and 2 / sqrt(a^2 - u^2) from u = 0.
    let area_under = |u: f64, a: f64| {
        let u = u.min(a);
        0.5 * u.mul_add((a * a - u * u).max(0.0).sqrt(), a * a * (u / a).asin())
    };
    let across = |u: f64, a: f64| 2.0 * (u / a).min(1.0).asin();
    // The row at z within both the disc and the rectangle: [y0, y1].
    let row = |z: f64| -> Option<(f64, f64, f64)> {
        let w2 = rho.mul_add(rho, -(z - cz) * (z - cz));
        if z < 0.0 || w2 <= 0.0 {
            return None;
        }
        let a = reach(z);
        let (y0, y1) = ((cy - w2.sqrt()).max(2.0 - a), cy + w2.sqrt());
        (y1 > y0).then_some((y0, y1, a))
    };
    // The circle's crossings with the corner's arc, centred (2, 2).
    let (dy, dz) = (cy - 2.0, cz - 2.0);
    let apart = dy.hypot(dz);
    let mut arc = Vec::new();
    let cosine = (4.0 + apart * apart - rho * rho) / (4.0 * apart);
    if cosine.abs() < 1.0 {
        let (towards, spread) = (dz.atan2(dy), cosine.acos());
        for psi in [towards - spread, towards + spread] {
            arc.push((
                2.0f64.mul_add(psi.cos(), 2.0),
                2.0f64.mul_add(psi.sin(), 2.0),
            ));
        }
    }
    // The circle's crossings with y = 2, y = 0, z = 2 and z = 0.
    let mut crossings: Vec<(f64, f64)> = arc.clone();
    for line in [0.0, 2.0] {
        let off = rho.mul_add(rho, -(line - cy) * (line - cy));
        if off > 0.0 {
            crossings.extend([(line, cz - off.sqrt()), (line, cz + off.sqrt())]);
        }
        let off = rho.mul_add(rho, -(line - cz) * (line - cz));
        if off > 0.0 {
            crossings.extend([(cy - off.sqrt(), line), (cy + off.sqrt(), line)]);
        }
    }
    let mut zs: Vec<f64> = crossings.iter().map(|c| c.1).collect();
    zs.extend([cz - rho, cz + rho, 0.0, 2.0]);
    zs.retain(|z| (cz - rho..=cz + rho).contains(z));
    zs.sort_by(f64::total_cmp);
    zs.dedup_by(|x, y| (*x - *y).abs() < 1e-15);
    let volume = integrate(
        &|z| {
            row(z).map_or(0.0, |(y0, y1, a)| {
                let low = y1.min(2.0);
                let flat = (y1 - y0.max(2.0)).max(0.0);
                let curved = if low > y0 {
                    area_under(2.0 - y0, a) - area_under(2.0 - low, a)
                } else {
                    0.0
                };
                2.0f64.mul_add(curved + a * flat, 16.0 * (y1 - y0))
            })
        },
        &zs,
    );
    let graphs = 2.0
        * integrate(
            &|z| {
                row(z).map_or(0.0, |(y0, y1, a)| {
                    let low = y1.min(2.0);
                    let flat = (y1 - y0.max(2.0)).max(0.0);
                    let curved = if low > y0 {
                        across(2.0 - y0, a) - across(2.0 - low, a)
                    } else {
                        0.0
                    };
                    curved + 2.0 / a * flat
                })
            },
            &zs,
        );
    // The outline within the disc: the side y = 0 above z = 2, the floor
    // z = 0 beyond y = 2, and the arc between.
    let mut outline = 0.0;
    let off = rho.mul_add(rho, -cy * cy);
    if off > 0.0 {
        outline += ((cz + off.sqrt()).min(8.0) - (cz - off.sqrt()).max(2.0)).max(0.0);
    }
    let off = rho.mul_add(rho, -cz * cz);
    if off > 0.0 {
        outline += ((cy + off.sqrt()).min(12.0) - (cy - off.sqrt()).max(2.0)).max(0.0);
    }
    if arc.len() == 2 {
        let angle = |p: (f64, f64)| (p.1 - 2.0).atan2(p.0 - 2.0).rem_euclid(2.0 * PI);
        let (lo, hi) = (angle(arc[0]), angle(arc[1]));
        let (lo, hi) = (lo.min(hi), lo.max(hi));
        outline += 2.0 * (hi.min(1.5 * PI) - lo.max(PI)).max(0.0);
    }
    let surface = graphs + 16.0 * outline;
    // Round the circle, starting at its top.
    let angle = |p: (f64, f64)| {
        let a = (p.1 - cz).atan2(p.0 - cy);
        PI * 0.5 + (a - PI * 0.5).rem_euclid(2.0 * PI)
    };
    let mut cuts: Vec<f64> = crossings.iter().map(|&p| angle(p)).collect();
    cuts.extend([PI * 0.5, PI * 2.5]);
    cuts.sort_by(f64::total_cmp);
    let inside = |y: f64, z: f64| {
        let (dy, dz) = ((2.0 - y).max(0.0), (2.0 - z).max(0.0));
        dy.mul_add(dy, dz * dz) <= 4.0
    };
    let wall = integrate(
        &|a: f64| {
            let (y, z) = (rho.mul_add(a.cos(), cy), rho.mul_add(a.sin(), cz));
            if inside(y, z) {
                rho * 2.0f64.mul_add(h(y, z), 16.0)
            } else {
                0.0
            }
        },
        &cuts,
    );
    (volume, surface, wall)
}

/// Drills along x through a 20 by 14 by 10 box rounded at 2 on every edge,
/// each wall through the vertex (20, 2, 2) where the face x = 20 meets the
/// side round, the bottom round and the corner ball, all four tangent there,
/// and mirrored through (0, 2, 2). The circle crosses the face's edge with
/// the side round, the line y = 2, at z = 2 and again `chord` higher,
/// leaving it at about a hundredth of a radian, and bulges into the face
/// between by about a tenth of a micron.
///
/// The side round's section, fitted to a few nanometres, runs along that edge
/// from the vertex and parts from it several tenths of a micron further up
/// the edge than the face's exact section crosses it. It leaves the edge
/// where the edge pierces the drill, and both faces split the edge there.
/// Where the bulge stays within the fitted section's hug width but no
/// chart welds the sliver (radius 3), the face keeps its own section beside
/// the edge rather than taking the round's width as its own.
///
/// Each cut's volume and area are held to [`along_x_through_corner`]'s to
/// 1e-9.
#[test]
fn drills_leaving_a_rounded_corner_s_tangent_edge_at_a_shallow_angle_cut() {
    use core::f64::consts::PI;
    let dims = (20.0, 14.0, 10.0);
    let mut model = Model::new();
    let rounded = rounded_box(&mut model, Frame::WORLD, dims, 2.0);
    let length = 30.0;
    for (rho, chord) in [(1.2_f64, 0.033_f64), (1.6, 0.036), (3.0, 0.042)] {
        let (cy, cz) = (
            2.0 - rho.mul_add(rho, -chord * chord / 4.0).sqrt(),
            2.0 + chord / 2.0,
        );
        let at = frame((-5.0, cy, cz), (1.0, 0.0, 0.0), (0.0, -1.0, 0.0));
        let drill = make_cylinder(&mut model, at, rho, length, T).unwrap().shape;
        let what = format!("radius {rho}, chord {chord}");
        three_ways_add_up(
            &mut model,
            &rounded,
            &drill,
            steiner(dims, 2.0),
            PI * rho * rho * length,
            &what,
        );
        let (taken, surface, wall) = along_x_through_corner(cy, cz, rho);
        let volume_expected = steiner(dims, 2.0) - taken;
        let area_expected = steiner_area(dims, 2.0) - surface + wall;
        let cut = ogeom::boolean::cut(&mut model, &rounded, &drill, T).unwrap();
        let cut_volume = volume(&model, &cut.shape);
        assert!(
            (cut_volume - volume_expected).abs() < volume_expected * 1e-9,
            "{what}: the cut's volume {cut_volume} against {volume_expected}"
        );
        let cut_area =
            surface_properties(&model, &cut.shape, Deflection::with_chord(1e-3).unwrap(), T)
                .unwrap()
                .mass;
        assert!(
            (cut_area - area_expected).abs() < area_expected * 1e-9,
            "{what}: the cut's area {cut_area} against {area_expected}"
        );
    }
}

/// An oblique drill through the same box whose wall passes through the
/// vertex (20, 2, 2) transversally, its section on the face x = 20 leaving
/// the edge with the side round at 0.011 rad and crossing it again 0.042
/// higher, and its section on the corner ball crossing the ball's arc with
/// the bottom round as shallowly. The side round's section leaves the edge
/// where the edge pierces the drill, and the cut, common and drill less the
/// part close and add up.
#[test]
fn an_oblique_drill_leaving_a_rounded_corner_s_tangent_edge_at_a_shallow_angle_cuts() {
    use core::f64::consts::PI;
    let dims = (20.0, 14.0, 10.0);
    let mut model = Model::new();
    let rounded = rounded_box(&mut model, Frame::WORLD, dims, 2.0);
    let (r, length) = (3.528_551_379_142_196_5, 25.295_629_368_609_45);
    let at = frame(
        (
            10.179_946_374_544_619,
            10.716_369_030_748_442,
            1.903_310_617_177_687,
        ),
        (
            0.541_963_305_757_639_3,
            -0.840_350_449_349_789_1,
            0.009_321_882_313_088_368,
        ),
        (
            -0.840_402_150_885_069_8,
            -0.541_929_964_178_320_5,
            0.006_011_548_339_047_445,
        ),
    );
    let drill = make_cylinder(&mut model, at, r, length, T).unwrap().shape;
    three_ways_add_up(
        &mut model,
        &rounded,
        &drill,
        steiner(dims, 2.0),
        PI * r * r * length,
        "oblique through the tangent vertex",
    );
}
