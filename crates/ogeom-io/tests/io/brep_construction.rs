//! Records the `.brep` reader takes as the format's specification spells
//! them, each written by hand into an otherwise plain file: most often a
//! ten by ten square face whose first edge carries the record under test,
//! or the record alone in its table.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::Refusal as _;
use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::Point;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The square, with its first edge's chart curve, curve and parameter range
/// (lowest, highest) given.
fn square(chart: &str, curve: &str, range: (&str, &str)) -> String {
    let (lo, hi) = range;
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 4
{chart}
1 10 0 0 1
1 10 10 -1 0
1 0 10 0 -1
Curves 4
{curve}
1 10 0 0 0 1 0
1 10 10 0 -1 0 0
1 0 10 0 0 -1 0
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
1 0 0 0 0 0 1 1 0 0 0 1 0
Triangulations 0

TShapes 10
Ve
1e-07
0 0 0
0 0

0101101
*
Ve
1e-07
10 0 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 1 0 {lo} {hi}
2 1 1 0 {lo} {hi}
0

0101000
+10 0 -9 0 *
Ve
1e-07
10 10 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 2 0 0 10
2 2 1 0 0 10
0

0101000
+9 0 -7 0 *
Ve
1e-07
0 10 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 3 0 0 10
2 3 1 0 0 10
0

0101000
+7 0 -5 0 *
Ed
 1e-07 1 1 0
1 4 0 0 10
2 4 1 0 0 10
0

0101000
+5 0 -10 0 *
Wi

0101100
+8 0 +6 0 +4 0 +3 0 *
Fa
0 1e-07 1 0

0111000
+2 0 *

+1 0
"
    )
}

/// The face read, checked to be the square: one face, four edges, an area
/// of a hundred.
fn read_square(text: &str) -> (Model, Shape) {
    let (model, face) = ogeom_io::brep::read(text, T).unwrap();
    assert_eq!(model.kind_of(&face).unwrap(), ShapeType::Face);
    let edges = explore_unique(&model, &face, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 4);
    let area = ogeom_algo::surface_properties(&model, &face, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    assert!((area - 100.0).abs() < 1e-9, "a ten by ten square: {area}");
    (model, face)
}

#[test]
fn bezier_curves_read_as_the_splines_they_are() {
    // A rational quadratic chart curve with equal weights and a linear one
    // in space, both running (0, 0) to (10, 0) over [0, 1]: record 6 in both
    // tables, the weights following each pole.
    let text = square("6 1 2 0 0 2 5 0 2 10 0 2", "6 0 1 0 0 0 10 0 0", ("0", "1"));
    let (model, face) = read_square(&text);
    let mut found = false;
    for edge in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
        let Some((curve, (a, b))) = ogeom_algo::placed_edge_curve(&model, &edge, T).unwrap() else {
            continue;
        };
        let mid = curve.point_at(0.5 * (a + b), T).unwrap();
        if mid.is_equal(Point::new(5.0, 0.0, 0.0), T) {
            assert!((a, b) == (0.0, 1.0), "the Bezier edge runs [{a}, {b}]");
            found = true;
        }
    }
    assert!(found, "the Bezier edge is in the square");

    // A chart curve's weights weigh its poles as a curve's do: the middle
    // pole three times as heavy as the ends draws the middle of the arc
    // from (5, 2.5), where equal weights leave it, up to (5, 3.75).
    let (model, _) = ogeom_io::brep::read(&lone_chart("6 1 2 0 0 1 5 5 3 10 0 1"), T).unwrap();
    let (_, chart) = model.geometry().pcurves().next().unwrap();
    let mid = ogeom_geom::Curve2d::point_at(chart, 0.5, T).unwrap();
    assert!(
        (mid.x - 5.0).abs() < 1e-12 && (mid.y - 3.75).abs() < 1e-12,
        "{mid:?}"
    );

    // The degree is bounded as the format bounds it, so a hostile count
    // cannot size the knot vector.
    for bezier in ["6 0 26 0 0 10 0", "6 0 0 0 0"] {
        let text = square(bezier, "1 0 0 0 1 0 0", ("0", "10"));
        let refused = ogeom_io::brep::read(&text, T).unwrap_err().construction();
        assert!(refused.contains("the format allows 1 to 25"), "{refused}");
    }
}

#[test]
fn a_trim_wider_than_the_open_window_reads() {
    // A line has no window of its own; the trim around it is the file's
    // word on how far it runs, here twenty times past the window a bare
    // line is read over, in both tables.
    let text = square(
        "8 -20000000 20000000\n1 0 0 1 0",
        "8 -20000000 20000000\n1 0 0 0 1 0 0",
        ("0", "10"),
    );
    read_square(&text);

    // The widening stops at the window an unbounded surface is read over,
    // a thousand times further: a trim past it is refused.
    for trim in ["8 -2000000000 10", "8 0 1e12"] {
        let text = square("1 10 0 0 1", &format!("{trim}\n1 0 0 0 1 0 0"), ("0", "10"));
        let refused = ogeom_io::brep::read(&text, T).unwrap_err().domain();
        assert!(refused.contains("trim range"), "{trim}: {refused}");
    }

    // So does every other open curve, and an offset of one, in either
    // table: each is built to reach as far as its trim.
    let reach = "8 -1 2000000";
    for curve in [
        "4 0 0 0 0 0 1 1 0 0 0 1 0 2",
        "5 0 0 0 0 0 1 1 0 0 0 1 0 2 1",
        "9 0.5 0 0 1\n1 0 0 0 1 0 0",
    ] {
        let (model, _) = ogeom_io::brep::read(&lone_curve(&format!("{reach}\n{curve}")), T)
            .unwrap_or_else(|e| panic!("{curve}: {e}"));
        let (_, read) = model.geometry().curves().next().unwrap();
        assert_eq!(read.domain(), (-1.0, 2e6), "{curve}");
    }
    for chart in ["5 0 0 1 0 0 1 2 1", "9 0.5\n1 0 0 1 0"] {
        let (model, _) = ogeom_io::brep::read(&lone_chart(&format!("{reach}\n{chart}")), T)
            .unwrap_or_else(|e| panic!("{chart}: {e}"));
        let (_, read) = model.geometry().pcurves().next().unwrap();
        assert_eq!(ogeom_geom::Curve2d::domain(read), (-1.0, 2e6), "{chart}");
    }

    // A curve that has a domain of its own still holds the trim to it: a
    // spline over [0, 1] trimmed to [-1, 2] is refused.
    let text = square(
        "8 -1 2\n7 0 0 1 2 2 0 0 10 0 0 2 1 2",
        "1 0 0 0 1 0 0",
        ("0", "10"),
    );
    let refused = ogeom_io::brep::read(&text, T).unwrap_err().domain();
    assert!(refused.contains("trim range"), "{refused}");

    // The writing kernel's infinity over a curve read open there is no
    // bound but the curve's own end, in either table: the kernel writes so
    // the lines bounding a face on a surface trimmed one way. Written back,
    // it is the kernel's infinity again, and a bound the file states is
    // the bound written.
    for (chart, curve, written_chart, written_curve) in [
        (
            "8 -2e+100 2e+100\n1 0 0 1 0",
            "8 -2e+100 2e+100\n1 0 0 0 1 0 0",
            "\n8 -2e100 2e100\n1 0 0 1 0\n",
            "\n8 -2e100 2e100\n1 0 0 0 1 0 0\n",
        ),
        (
            "8 -5 2e+100\n1 0 0 1 0",
            "8 -2e+100 50\n1 0 0 0 1 0 0",
            "\n8 -5 2e100\n1 0 0 1 0\n",
            "\n8 -2e100 50\n1 0 0 0 1 0 0\n",
        ),
        // A trim to where a bare line is read to is a trim.
        (
            "8 -1000000 1000000\n1 0 0 1 0",
            "8 -1000000 1000000\n1 0 0 0 1 0 0",
            "\n8 -1000000 1000000\n1 0 0 1 0\n",
            "\n8 -1000000 1000000\n1 0 0 0 1 0 0\n",
        ),
        // So is a spline's whole domain, where its knots stop on the window
        // an unbounded surface is read over: the line `y = 0` as a spline
        // over that window, in either table.
        (
            "8 -1000000000 1000000000\n\
             7 0 0 1 2 2 -1000000000 0 1000000000 0 -1000000000 2 1000000000 2",
            "8 -1000000000 1000000000\n\
             7 0 0 1 2 2 -1000000000 0 0 1000000000 0 0 -1000000000 2 1000000000 2",
            "\n8 -1000000000 1000000000\n7 0 0 ",
            "\n8 -1000000000 1000000000\n7 0 0 ",
        ),
    ] {
        let (model, face) = read_square(&square(chart, curve, ("0", "10")));
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        let (charts, curves) = written.split_once("\nCurves ").unwrap();
        assert!(charts.contains(written_chart), "{chart}: {written}");
        assert!(curves.contains(written_curve), "{curve}: {written}");
        read_square(&written);
    }
    // So over every other open curve, and an offset of one, in either
    // table, read out to the window an unbounded surface is read over.
    let open = "8 -2e+100 2e+100";
    for curve in [
        "4 0 0 0 0 0 1 1 0 0 0 1 0 2",
        "5 0 0 0 0 0 1 1 0 0 0 1 0 2 1",
        "9 0.5 0 0 1\n1 0 0 0 1 0 0",
    ] {
        let (model, _) = ogeom_io::brep::read(&lone_curve(&format!("{open}\n{curve}")), T)
            .unwrap_or_else(|e| panic!("{curve}: {e}"));
        let (_, read) = model.geometry().curves().next().unwrap();
        assert_eq!(read.domain(), (-1e9, 1e9), "{curve}");
    }
    for chart in ["5 0 0 1 0 0 1 2 1", "9 0.5\n1 0 0 1 0"] {
        let (model, _) = ogeom_io::brep::read(&lone_chart(&format!("{open}\n{chart}")), T)
            .unwrap_or_else(|e| panic!("{chart}: {e}"));
        let (_, read) = model.geometry().pcurves().next().unwrap();
        assert_eq!(ogeom_geom::Curve2d::domain(read), (-1e9, 1e9), "{chart}");
    }
    // Only the format's infinity itself says an end is open: any number
    // past it is a bound, and refused.
    for trim in ["8 0 3e+100", "8 0 1e300", "8 -inf inf"] {
        let text = square("1 0 0 1 0", &format!("{trim}\n1 0 0 0 1 0 0"), ("0", "10"));
        let refused = ogeom_io::brep::read(&text, T).unwrap_err().domain();
        assert!(refused.contains("trim range"), "{trim}: {refused}");
    }
    // A chart spline over the window an unbounded surface is read over is
    // bounded there, as one in space is.
    for file in [
        lone_chart(&format!(
            "{open}\n7 0 0 1 2 2 -1000000000 0 1000000000 0 -1000000000 2 1000000000 2"
        )),
        lone_curve(&format!(
            "{open}\n7 0 0 1 2 2 -1000000000 0 0 1000000000 0 0 -1000000000 2 1000000000 2"
        )),
    ] {
        let refused = ogeom_io::brep::read(&file, T).unwrap_err().domain();
        assert!(refused.contains("trim range"), "{refused}");
    }
    // Over a curve with a domain of its own, it is a bound, and refused.
    let text = square(
        "1 0 0 1 0",
        "8 0 2e+100\n7 0 0 1 2 2 0 0 0 10 0 0 0 2 1 2",
        ("0", "10"),
    );
    let refused = ogeom_io::brep::read(&text, T).unwrap_err().domain();
    assert!(refused.contains("trim range"), "{refused}");
}

#[test]
fn a_surface_trimmed_one_way_reads_its_other_way_open() {
    // The writing kernel spells a direction left untrimmed with its own
    // infinity: the plane here is trimmed in v only.
    let plane = "Surfaces 1
1 0 0 0 0 0 1 1 0 0 0 1 0";
    let square_on =
        |surface: &str| square("1 0 0 1 0", "1 0 0 0 1 0 0", ("0", "10")).replace(plane, surface);
    let (model, face) = read_square(&square_on(
        "Surfaces 1
10 -2e+100 2e+100 -5 15
1 0 0 0 0 0 1 1 0 0 0 1 0",
    ));
    // Written back, the open direction is the kernel's infinity again, not
    // the window it was read over.
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n10 -2e100 2e100 -5 15\n"), "{written}");

    // Over a carrier with a domain of its own, the kernel's infinity is a
    // bound, and refused.
    let refused = ogeom_io::brep::read(
        &square_on(
            "Surfaces 1
10 -2e+100 2e+100 0 1
9 0 0 0 0 1 1 2 2 2 2 0 0 0 0 10 0 10 0 0 10 10 0 0 2 1 2 0 2 1 2",
        ),
        T,
    )
    .unwrap_err()
    .domain();
    assert!(refused.contains("u range"), "{refused}");

    // A finite bound past the window a plane is read over is a trim, and
    // still refused.
    let refused = ogeom_io::brep::read(
        &square_on(
            "Surfaces 1
10 -2e+100 2e+100 -5 2e9
1 0 0 0 0 0 1 1 0 0 0 1 0",
        ),
        T,
    )
    .unwrap_err()
    .domain();
    assert!(refused.contains("v range"), "{refused}");

    // Over a sweep, whose open direction is the window its curve was read
    // over, the same: a line along `x` swept along `y`, trimmed in v only,
    // and written back so.
    let (model, face) = read_square(&square_on(
        "Surfaces 1
10 -2e+100 2e+100 -5 15
6 0 1 0
1 0 0 0 1 0 0",
    ));
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n10 -2e100 2e100 -5 15\n"), "{written}");

    // The kernel's infinity reads as the carrier's end only on its own
    // side: a lower bound at `+2e100` is a bound, and refused.
    let refused = ogeom_io::brep::read(
        &square_on(
            "Surfaces 1
10 2e+100 2e+100 -5 15
1 0 0 0 0 0 1 1 0 0 0 1 0",
        ),
        T,
    )
    .unwrap_err()
    .construction();
    assert!(refused.contains("u range"), "{refused}");

    // A carrier is open by its kind, not by where its domain happens to
    // stop: a spline patch whose knots end on the window an open curve is
    // read over, or on a plane's, is bounded there. Trimmed to its whole
    // domain it is written back with those bounds, and an infinite trim
    // over it is refused.
    for end in ["1000000", "1000000000"] {
        let patch = format!(
            "9 0 0 0 0 1 1 2 2 2 2 0 0 0 0 {end} 0 {end} 0 0 {end} {end} 0 0 2 {end} 2 0 2 {end} 2"
        );
        let (model, face) = read_square(&square_on(&format!(
            "Surfaces 1
10 0 {end} 0 {end}
{patch}"
        )));
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        assert!(
            written.contains(&format!("\n10 0 {end} 0 {end}\n")),
            "{written}"
        );
        let refused = ogeom_io::brep::read(
            &square_on(&format!(
                "Surfaces 1
10 0 2e+100 0 2e+100
{patch}"
            )),
            T,
        )
        .unwrap_err()
        .domain();
        assert!(refused.contains("u range"), "{end}: {refused}");
    }
    // The same of a curve: a spline over the open window is bounded.
    let refused = ogeom_io::brep::read(
        &lone_curve("8 0 2e+100\n7 0 0 1 2 2 -1000000 0 0 1000000 0 0 -1000000 2 1000000 2"),
        T,
    )
    .unwrap_err()
    .domain();
    assert!(refused.contains("trim range"), "{refused}");
    // A sweep is open where its curve is, a line trimmed at the kernel's
    // infinity as a bare one: the face reads, and both records are written
    // back at that infinity.
    for (trim, window) in [
        ("8 -2e+100 2e+100", "10 -2e+100 2e+100 -5 15"),
        ("8 -4 2e+100", "10 -4 2e+100 -5 15"),
    ] {
        let (model, face) = read_square(&square_on(&format!(
            "Surfaces 1
{window}
6 0 1 0
{trim}
1 0 0 0 1 0 0"
        )));
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        let (trim, window) = (trim.replace("e+", "e"), window.replace("e+", "e"));
        assert!(written.contains(&format!("\n{window}\n")), "{written}");
        assert!(written.contains(&format!("\n{trim}\n")), "{written}");
        read_square(&written);
    }
    // On the side its curve ends, the sweep does too.
    let refused = ogeom_io::brep::read(
        &square_on(
            "Surfaces 1
10 -2e+100 2e+100 -5 15
6 0 1 0
8 -4 2e+100
1 0 0 0 1 0 0",
        ),
        T,
    )
    .unwrap_err()
    .domain();
    assert!(refused.contains("u range"), "{refused}");

    // Each kind of carrier is open the way it runs on: a plane both ways,
    // a cylinder and a cone along the axis, a sweep along its direction
    // and its curve, and an offset or an open trim of one as it is. Each
    // is read out to the window its carrier is read over: an unbounded
    // surface's, or along a sweep's curve the one a bare curve is read to.
    let plane = "1 0 0 0 0 0 1 1 0 0 0 1 0";
    let line = "1 5 0 0 0 0 1";
    let (far, near) = ((-1e9, 1e9), (-1e6, 1e6));
    for (surface, open_u, open_v, reach) in [
        (format!("10 0 5 -2e+100 2e+100\n{plane}"), false, true, far),
        (format!("10 -2e+100 2e+100 0 5\n{plane}"), true, false, far),
        (
            "10 0 1 -2e+100 2e+100\n2 0 0 0 0 0 1 1 0 0 0 1 0 5".to_string(),
            false,
            true,
            far,
        ),
        (
            "10 0 1 -2e+100 2e+100\n3 0 0 0 0 0 1 1 0 0 0 1 0 5 0.5".to_string(),
            false,
            true,
            far,
        ),
        (
            format!("10 0 5 -2e+100 2e+100\n6 0 1 0\n{line}"),
            false,
            true,
            far,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n6 0 1 0\n{line}"),
            true,
            false,
            near,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n11 2\n6 0 1 0\n{line}"),
            true,
            false,
            near,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n6 0 1 0\n9 1 0 0 1\n{line}"),
            true,
            false,
            near,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n6 0 1 0\n9 1 0 0 1\n8 -2e+100 2e+100\n{line}"),
            true,
            false,
            far,
        ),
        (
            format!("10 0 1 -2e+100 2e+100\n7 0 0 0 0 0 1\n{line}"),
            false,
            true,
            near,
        ),
        (
            format!("10 0 1 -2e+100 2e+100\n7 0 0 0 0 0 1\n9 1 0 0 1\n{line}"),
            false,
            true,
            near,
        ),
        (
            format!("10 0 1 -2e+100 2e+100\n7 0 0 0 0 0 1\n8 -2e+100 2e+100\n{line}"),
            false,
            true,
            far,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n6 0 1 0\n9 1 0 0 1\n9 1 0 0 1\n{line}"),
            true,
            false,
            near,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n10 -2e+100 2e+100 0 5\n11 2\n6 0 1 0\n{line}"),
            true,
            false,
            near,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n11 2\n10 -2e+100 2e+100 0 5\n6 0 1 0\n{line}"),
            true,
            false,
            near,
        ),
        (
            format!("10 -2e+100 2e+100 0 5\n11 2\n{plane}"),
            true,
            false,
            far,
        ),
        (
            format!("10 -2e+100 2e+100 0 3\n10 -2e+100 2e+100 -5 15\n{plane}"),
            true,
            false,
            far,
        ),
    ] {
        let (model, _) = ogeom_io::brep::read(&lone_surface(&surface), T)
            .unwrap_or_else(|e| panic!("{surface}: {e}"));
        let trimmed = model
            .geometry()
            .surfaces()
            .map(|(_, s)| s)
            .find(|s| matches!(s, ogeom_geom::SurfaceGeometry::Trimmed(_)))
            .unwrap();
        let (u, v) = ogeom_geom::Surface::domain(trimmed);
        assert_eq!(u == reach, open_u, "{surface}: {u:?}");
        assert_eq!(v == reach, open_v, "{surface}: {v:?}");
    }
    // A sweep of a spline ends where the spline does, and a trim within an
    // open carrier is a bound to the trim around it.
    for (surface, range) in [
        (
            "10 -2e+100 2e+100 0 3\n6 0 0 1\n7 0 0 1 2 2 0 0 0 10 0 0 0 2 1 2".to_string(),
            "u range",
        ),
        // Even where the spline's knots stop on the window a bare curve
        // is read to.
        (
            "10 -2e+100 2e+100 0 3\n6 0 0 1\n\
             7 0 0 1 2 2 -1000000 0 0 1000000 0 0 -1000000 2 1000000 2"
                .to_string(),
            "u range",
        ),
        (
            format!("10 -2e+100 2e+100 0 3\n10 0 5 -5 15\n{plane}"),
            "u range",
        ),
    ] {
        let refused = ogeom_io::brep::read(&lone_surface(&surface), T)
            .unwrap_err()
            .domain();
        assert!(refused.contains(range), "{surface}: {refused}");
    }

    // And of a sweep: a line trimmed where a bare one would end is a curve
    // with an end, so the surface revolving it has one.
    let refused = ogeom_io::brep::read(
        &lone_surface(
            "10 0 1 0 2e+100
7 0 0 0 0 0 1
8 0 1000000
1 5 0 0 0 0 1",
        ),
        T,
    )
    .unwrap_err()
    .domain();
    assert!(refused.contains("v range"), "{refused}");
}

#[test]
fn a_bound_stated_where_an_open_carrier_is_read_to_stays_a_bound() {
    // An end left open is held at the window its carrier is read over, and
    // written back as the kernel's infinity. A bound a file states on that
    // very number is a bound all the same: it is written back as stated,
    // and reads back so.
    let kept = |text: &str, lines: &[&str]| {
        let (model, face) = read_square(text);
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        for line in lines {
            assert!(
                written.contains(&format!("\n{line}\n")),
                "{line}: {written}"
            );
        }
        let (model, face) = read_square(&written);
        let again = ogeom_io::brep::write(&model, &face, T).unwrap();
        assert_eq!(again, written);
    };
    let (far, near) = ("-1000000000 1000000000", "-1000000 1000000");
    // A line trimmed where one beneath an infinite trim is read to, in
    // either table, alone or around a trim that states no bound.
    kept(
        &square(
            &format!("8 {far}\n1 0 0 1 0"),
            &format!("8 {far}\n1 0 0 0 1 0 0"),
            ("0", "10"),
        ),
        &[
            &format!("8 {far}\n1 0 0 1 0"),
            &format!("8 {far}\n1 0 0 0 1 0 0"),
        ],
    );
    kept(
        &square(
            &format!("8 {far}\n8 -2e+100 2e+100\n1 0 0 1 0"),
            "8 -7 1000000000\n8 -2e+100 2e+100\n1 0 0 0 1 0 0",
            ("0", "10"),
        ),
        &[
            &format!("8 {far}\n8 -2e100 2e100\n1 0 0 1 0"),
            "8 -7 1000000000\n8 -2e100 2e100\n1 0 0 0 1 0 0",
        ],
    );
    // A surface trimmed where its carrier is read to: a plane, a trim of
    // one that states no bound, and a sweep, along its direction and along
    // its curve, a bare line or one trimmed at the kernel's infinity.
    let plane = "1 0 0 0 0 0 1 1 0 0 0 1 0";
    let on = |surface: &str| {
        square("1 0 0 1 0", "1 0 0 0 1 0 0", ("0", "10")).replace(
            &format!("Surfaces 1\n{plane}"),
            &format!("Surfaces 1\n{surface}"),
        )
    };
    let swept = "6 0 1 0\n1 0 0 0 1 0 0";
    let swept_open = "6 0 1 0\n8 -2e100 2e100\n1 0 0 0 1 0 0";
    for surface in [
        format!("10 {far} {far}\n{plane}"),
        format!("10 -1000000000 15 -5 1000000000\n{plane}"),
        format!("10 {far} -5 15\n10 -2e100 2e100 -2e100 2e100\n{plane}"),
        format!("10 {near} {far}\n{swept}"),
        format!("10 -4 1000000 -1000000000 15\n{swept}"),
        format!("10 {far} -5 15\n{swept_open}"),
    ] {
        kept(&on(&surface), &[&surface]);
    }
    // The bound one float past it is past the carrier, as it was.
    let refused = ogeom_io::brep::read(&on(&format!("10 -5 1000000000.0000001 -5 15\n{plane}")), T)
        .unwrap_err()
        .domain();
    assert!(refused.contains("u range"), "{refused}");
    // An infinite trim over a trim that states a bound there is past it,
    // as over one stating any other bound.
    let refused = ogeom_io::brep::read(
        &on(&format!(
            "10 -5 2e+100 -5 15\n10 -5 1000000000 -2e+100 2e+100\n{plane}"
        )),
        T,
    )
    .unwrap_err()
    .domain();
    assert!(refused.contains("u range"), "{refused}");

    // The same of every other open carrier, under an offset as bare: which
    // ends of a trimmed record are its basis's own, the lower then the
    // upper, `u`'s then `v`'s for a surface.
    let ends = |own: (f64, f64), basis: (f64, f64)| [own.0 == basis.0, own.1 == basis.1];
    let surface_ends = |surface: &str| {
        let (model, _) = ogeom_io::brep::read(&lone_surface(surface), T)
            .unwrap_or_else(|e| panic!("{surface}: {e}"));
        let (_, read) = model.geometry().surfaces().next().unwrap();
        let ogeom_geom::SurfaceGeometry::Trimmed(trimmed) = read else {
            panic!("{surface}: {read:?}");
        };
        let ((u, v), (basis_u, basis_v)) = (
            ogeom_geom::Surface::domain(read),
            ogeom_geom::Surface::domain(trimmed.basis()),
        );
        [ends(u, basis_u), ends(v, basis_v)]
    };
    let (shut, open) = ([false, false], [true, true]);
    let line = "1 0 0 0 1 0 0";
    let open_trim = "10 -2e+100 2e+100 -2e+100 2e+100";
    for (surface, along_v, expected) in [
        // A cylinder along its axis.
        (
            format!("10 0 1 {far}\n2 0 0 0 0 0 1 1 0 0 0 1 0 5"),
            true,
            shut,
        ),
        // A cone, whose bounds are stated along its ruling: at a half
        // angle of an eighth of a turn, this one is the window's end.
        (
            "10 0 1 -2e+100 1414213562.373095\n3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.7853981633974483"
                .to_string(),
            true,
            [true, false],
        ),
        // A revolution along its curve.
        (format!("10 0 1 {near}\n7 0 0 0 0 1 0\n{line}"), true, shut),
        // An offset of a plane, and of a trim of one stating no bound.
        (format!("10 {far} -5 15\n11 0.5\n{plane}"), false, shut),
        (
            format!("10 -5 15 -1000000000 2e+100\n11 0.5\n{open_trim}\n{plane}"),
            true,
            [false, true],
        ),
        // A sweep of a bare line, beneath a trim stating no bound.
        (
            format!("10 {near} -5 15\n{open_trim}\n6 0 1 0\n{line}"),
            false,
            shut,
        ),
        (
            format!("10 -2e+100 2e+100 -5 15\n{open_trim}\n6 0 1 0\n{line}"),
            false,
            open,
        ),
    ] {
        let [u, v] = surface_ends(&surface);
        assert_eq!(if along_v { v } else { u }, expected, "{surface}");
    }
    // A curve and a chart curve around an offset of an open trim.
    let (model, _) = ogeom_io::brep::read(
        &lone_curve(&format!("8 {far}\n9 0.5 0 0 1\n8 -2e+100 2e+100\n{line}")),
        T,
    )
    .unwrap();
    let (_, read) = model.geometry().curves().next().unwrap();
    let ogeom_geom::Curve::Trimmed(trimmed) = read else {
        panic!("{read:?}");
    };
    assert_eq!(read.domain(), (-1e9, 1e9));
    assert_eq!(ends(read.domain(), trimmed.basis().domain()), shut);
    let (model, _) = ogeom_io::brep::read(
        &lone_chart(&format!("8 {far}\n9 0.5\n8 -2e+100 2e+100\n1 0 0 1 0")),
        T,
    )
    .unwrap();
    let (_, read) = model.geometry().pcurves().next().unwrap();
    let ogeom_geom::PlanarCurve::Trimmed(trimmed) = read else {
        panic!("{read:?}");
    };
    let domain = ogeom_geom::Curve2d::domain(read);
    assert_eq!(domain, (-1e9, 1e9));
    assert_eq!(
        ends(domain, ogeom_geom::Curve2d::domain(trimmed.basis())),
        shut
    );
}

/// A quarter of a cone's band, `u` over `[0, pi/2]` and `v` over `[0, 2]`
/// along the generator, on the surface record `surface`.
fn cone_band(surface: &str) -> String {
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 4
1 0 0 1 0
1 1.5707963267948966 0 0 1
1 0 2 1 0
1 0 0 0 1
Curves 4
2 0 0 0 0 0 1 1 0 0 0 1 0 10
1 0 10 0 0 0.70710678118654757 0.70710678118654757
2 0 0 1.4142135623730951 0 0 1 1 0 0 0 1 0 11.414213562373096
1 10 0 0 0.70710678118654757 0 0.70710678118654757
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
{surface}
Triangulations 0

TShapes 10
Ve
1e-07
10 0 0
0 0

0101101
*
Ve
1e-07
0 10 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 1 0 0 1.5707963267948966
2 1 1 0 0 1.5707963267948966
0

0101000
+10 0 -9 0 *
Ve
1e-07
0 11.414213562373096 1.4142135623730951
0 0

0101101
*
Ed
 1e-07 1 1 0
1 2 0 0 2
2 2 1 0 0 2
0

0101000
+9 0 -7 0 *
Ve
1e-07
11.414213562373096 0 1.4142135623730951
0 0

0101101
*
Ed
 1e-07 1 1 0
1 3 0 0 1.5707963267948966
2 3 1 0 0 1.5707963267948966
0

0101000
+5 0 -7 0 *
Ed
 1e-07 1 1 0
1 4 0 0 2
2 4 1 0 0 2
0

0101000
+10 0 -5 0 *
Wi

0101100
+8 0 +6 0 -4 0 -3 0 *
Fa
0 1e-07 1 0

0111000
+2 0 *

+1 0
"
    )
}

#[test]
fn a_trimmed_cone_reads_its_window_along_the_generator() {
    // The format measures a cone's `v` along its generator, and so does a
    // trim around one: a band trimmed to [-1, 3] of that `v`, or trimmed in
    // `u` alone, is the same band as on the bare cone.
    let cone = "3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.78539816339744828";
    // (pi / 2) times the mean radius 10 + sin(pi / 4), times the width 2.
    let expected = core::f64::consts::FRAC_PI_2 * (20.0 + 2.0_f64.sqrt());
    for surface in [
        cone.to_string(),
        format!("10 0 6.2831853071795862 -1 3\n{cone}"),
        format!("10 0 6.2831853071795862 -2e+100 2e+100\n{cone}"),
    ] {
        let (model, face) = ogeom_io::brep::read(&cone_band(&surface), T).unwrap();
        let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
        assert!(diagnosis.is_valid(), "{surface}: {:?}", diagnosis.problems);
        // Trimmed to [-1, 3] along the generator, the face's own surface
        // keeps that window, in the kernel's height: times cos(pi / 4).
        if surface.contains(" -1 3") {
            let ogeom_topo::NodeData::Face(data) = model.node(&face).unwrap().data() else {
                panic!("the band is a face");
            };
            let placed = model.geometry().surface(data.surface).unwrap();
            let (_, v) = ogeom_geom::Surface::domain(placed);
            let c = core::f64::consts::FRAC_1_SQRT_2;
            assert!(
                (v.0 + c).abs() < 1e-12 && (v.1 - 3.0 * c).abs() < 1e-12,
                "{v:?}"
            );
        }
        let area = ogeom_algo::surface_properties(
            &model,
            &face,
            ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
            T,
        )
        .unwrap()
        .mass;
        // The bare cone's area is integrated in closed form (3e-10 off,
        // measured); a trimmed one's is read off its mesh at the chord of
        // 1e-4 asked (1.25e-4 off, measured).
        let bound = if surface == cone { 1e-9 } else { 2e-4 };
        assert!(
            (area - expected).abs() < bound,
            "{surface}: {area} against {expected}"
        );

        // Written and read back, it is the same band: the writer carries
        // the window and the charts back along the generator.
        let face_window = |model: &Model, face: &Shape| {
            let ogeom_topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
                panic!("the band is a face");
            };
            ogeom_geom::Surface::domain(model.geometry().surface(data.surface).unwrap())
        };
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        let (again, back) = ogeom_io::brep::read(&written, T).unwrap();
        let diagnosis = ogeom_algo::check(&again, &back, T).unwrap();
        assert!(diagnosis.is_valid(), "{surface}: {:?}", diagnosis.problems);
        let (before, after) = (face_window(&model, &face), face_window(&again, &back));
        assert!(
            (after.1.0 - before.1.0).abs() < 1e-12 && (after.1.1 - before.1.1).abs() < 1e-12,
            "{surface}: {before:?} against {after:?}"
        );
    }
}

#[test]
fn a_cone_s_charts_trimmed_at_infinity_keep_the_edge_s_stretch_of_them() {
    // A chart line on a cone is stretched along the ruling, which makes it
    // the segment between its window's ends: read as far out as a trim
    // wider than a bare line's window states, it would lose the band's own
    // two units to rounding, so it is held to the window a bare line is
    // read over.
    let cone = "3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.78539816339744828";
    let band = cone_band(cone);
    let mut open = band.clone();
    for chart in [
        "1 0 0 1 0",
        "1 1.5707963267948966 0 0 1",
        "1 0 2 1 0",
        "1 0 0 0 1",
    ] {
        open = open.replacen(
            &format!("\n{chart}\n"),
            &format!("\n8 -2e+100 2e+100\n{chart}\n"),
            1,
        );
    }
    assert_eq!(open.matches("8 -2e+100 2e+100").count(), 4);
    let (model, face) = ogeom_io::brep::read(&open, T).unwrap();
    let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // Written, each chart is the segment over that window, and reads back
    // the same band.
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    let charts = &written[written.find("Curve2ds").unwrap()..written.find("Curves").unwrap()];
    assert_eq!(
        charts.matches("\n8 -1000000 1000000\n").count(),
        4,
        "{charts}"
    );
    assert!(!charts.contains("1000000000"), "{charts}");
    let (again, back) = ogeom_io::brep::read(&written, T).unwrap();
    let diagnosis = ogeom_algo::check(&again, &back, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    // The window follows the edge: a ruling parameterized from two million
    // back, its edge running over [2000000, 2000002], keeps its chart there.
    let far = open
        .replacen(
            "1 1.5707963267948966 0 0 1",
            "1 1.5707963267948966 -2000000 0 1",
            1,
        )
        .replacen(
            "1 0 10 0 0 0.70710678118654757 0.70710678118654757",
            "8 -2e+100 2e+100\n\
             1 0 -1414203.5623730951 -1414213.5623730951 0 0.70710678118654757 0.70710678118654757",
            1,
        )
        .replacen(
            "1 2 0 0 2\n2 2 1 0 0 2",
            "1 2 0 2000000 2000002\n2 2 1 0 2000000 2000002",
            1,
        );
    assert_ne!(far, open);
    // And from two million on, its edge running over [-2000002, -2000000].
    let back = open
        .replacen(
            "1 1.5707963267948966 0 0 1",
            "1 1.5707963267948966 2000002 0 1",
            1,
        )
        .replacen(
            "1 0 10 0 0 0.70710678118654757 0.70710678118654757",
            "8 -2e+100 2e+100\n\
             1 0 1414224.9765866576 1414214.9765866576 0 0.70710678118654757 0.70710678118654757",
            1,
        )
        .replacen(
            "1 2 0 0 2\n2 2 1 0 0 2",
            "1 2 0 -2000002 -2000000\n2 2 1 0 -2000002 -2000000",
            1,
        );
    assert_ne!(back, open);
    for text in [far, back] {
        let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
        let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    }

    // The charts a band writes, its fourth edge's chart the ruling `chart`
    // and running `range`; its second's the same when `shared` gives it a
    // range.
    let charts = |chart: &str, range: &str, shared: Option<&str>| {
        let mut text = band
            .replacen("\n1 0 0 0 1\n", &format!("\n{chart}\n1 0 0 0 1\n"), 1)
            .replacen(
                "1 4 0 0 2\n2 4 1 0 0 2",
                &format!("1 4 0 {range}\n2 4 1 0 {range}"),
                1,
            );
        if let Some(range) = shared {
            text = text.replacen(
                "1 2 0 0 2\n2 2 1 0 0 2",
                &format!("1 2 0 {range}\n2 4 1 0 {range}"),
                1,
            );
        }
        assert_ne!(text, band);
        let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        written[written.find("Curve2ds").unwrap()..written.find("Curves").unwrap()].to_string()
    };
    // The ruling's chart as the segment it is written as, over `lo` to
    // `hi`, beneath the trim `trim`.
    let segment = |trim: &str, lo: &str, hi: &str| {
        format!("\n8 {trim}\n7 0 0  1 2 2 0 {lo} 0 {hi}\n {lo} 2 {hi} 2\n")
    };
    let window = segment("-1000000 1000000", "-1000000", "1000000");
    // A ruling's chart trimmed where a bare line is read to, its edge
    // running on past it either way, is the segment between the bounds
    // stated.
    for range in ["0 1000000000", "-1000000000 0"] {
        let written = charts("8 -1000000 1000000", range, None);
        assert!(written.contains(&window), "{range}: {written}");
    }
    // One trimmed narrower than a bare line is read over keeps the line as
    // far as a bare one runs.
    let written = charts("8 -5 7", "0 2", None);
    let narrow = segment("-5 7", "-1000000", "1000000");
    assert!(written.contains(&narrow), "{written}");
    // One trimmed clear of its edge is left as stated: the edge is off its
    // chart, which is the file's own.
    let written = charts("8 2000000 3000000", "0 2", None);
    assert!(written.contains("\n8 2000000 3000000\n"), "{written}");
    // A chart two edges share is held for each over its own range: the one
    // running five million along it, then the one within a bare line's
    // window.
    let written = charts("8 -2e+100 2e+100", "0 2", Some("0 5000000"));
    let long = segment("-1000000 5000000", "-1000000", "5000000");
    assert!(written.contains(&long), "{written}");
    assert!(written.contains(&window), "{written}");
    // And where one edge runs the whole of what the line is read over, so
    // that nothing of it is held, the other's is held still, whichever
    // comes first.
    let whole = "-1000000000 1000000000";
    for (range, shared) in [("0 2", whole), (whole, "0 2")] {
        let written = charts("8 -2e+100 2e+100", range, Some(shared));
        assert!(
            written.contains("\n8 -1000000000 1000000000\n"),
            "{range}: {written}"
        );
        assert!(written.contains(&window), "{range}: {written}");
    }
}

#[test]
fn a_cone_s_chart_is_held_over_an_edge_s_range_however_narrow() {
    // A chart line on a cone is held to the window its edge runs, widened
    // to the one a bare line is read over. Beneath a trim from two million
    // on, an edge running the first two floats of it, less than the
    // parametric confusion, leaves that much of the trim within the
    // window: the chart is held over it all the same, as it is read on a
    // plane, where nothing is held.
    let cone = "3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.78539816339744828";
    let plane = "1 0 0 0 0 0 1 1 0 0 0 1 0";
    let (start, end) = (2_000_000.0_f64, 2_000_000.0_f64.next_up().next_up());
    assert!(end - start < T.parametric());
    let narrow = |surface: &str| {
        let band = cone_band(surface);
        let text = band
            .replacen("\n1 0 0 0 1\n", "\n8 2000000 3000000\n1 0 0 0 1\n", 1)
            .replacen(
                "1 4 0 0 2\n2 4 1 0 0 2",
                &format!("1 4 0 {start:?} {end:?}\n2 4 1 0 {start:?} {end:?}"),
                1,
            );
        assert_ne!(text, band);
        text
    };
    ogeom_io::brep::read(&narrow(plane), T).unwrap();
    let (model, face) = ogeom_io::brep::read(&narrow(cone), T).unwrap();
    // The chart held runs the edge's range up the ruling `u = 0`, at the
    // height its length along the ruling stands at: times cos(pi / 4).
    let mut held = 0;
    for edge in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        for representation in &data.representations {
            let ogeom_topo::EdgeRepr::PCurve { curve, range, .. } = representation else {
                continue;
            };
            if *range != (start, end) {
                continue;
            }
            let chart = model.geometry().pcurve(*curve).unwrap();
            for t in [range.0, range.1] {
                let uv = ogeom_geom::Curve2d::point_at(chart, t, T).unwrap();
                let height = t * core::f64::consts::FRAC_1_SQRT_2;
                // (A height of 1.4 million read off a segment's two ends
                // in doubles: a few ulps of it, 2.3e-10 each.)
                assert!(uv.x == 0.0 && (uv.y - height).abs() < 1e-9, "{uv:?}");
            }
            held += 1;
        }
    }
    assert_eq!(held, 1);
}

#[test]
fn a_chart_trimmed_at_infinity_on_a_left_handed_cylinder_stays_open() {
    // A left-handed seat turns the chart over and stretches nothing: a
    // chart line trimmed at the format's infinity is carried as it is, and
    // written back open.
    let text = cone_band("2 0 0 0 0 0 1 1 0 0 0 -1 0 10").replacen(
        "\n1 0 0 0 1\n",
        "\n8 -2e+100 2e+100\n1 0 0 0 1\n",
        1,
    );
    assert!(text.contains("2e+100"));
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    let charts = &written[written.find("Curve2ds").unwrap()..written.find("Curves").unwrap()];
    assert!(charts.contains("\n8 -2e100 2e100\n1 "), "{charts}");
}

#[test]
fn a_trim_at_a_kernel_built_surface_s_own_window_is_written_as_stated() {
    // A plane built over a window of its own, a million each way, and
    // trimmed to the whole of it, is no plane read from a file left open:
    // its trim is written as the bounds it states. So is an extrusion's
    // along its direction, a million being where a bare curve is read to
    // and no surface.
    let (mut model, face) = read_square(&square("1 0 0 1 0", "1 0 0 0 1 0 0", ("0", "10")));
    let (id, plane) = model.geometry().surfaces().next().unwrap();
    let ogeom_geom::SurfaceGeometry::Plane(plane) = plane.clone() else {
        panic!("the square lies on a plane");
    };
    let window = (-1e6, 1e6);
    let plane = ogeom_geom::PlaneSurface::over(plane.plane(), window, window).unwrap();
    let trimmed = ogeom_geom::TrimmedSurface::new(plane.into(), window, window, T).unwrap();
    *model.geometry_mut().surface_mut(id).unwrap() =
        ogeom_geom::SurfaceGeometry::Trimmed(Box::new(trimmed));
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(
        written.contains("\n10 -1000000 1000000 -1000000 1000000\n"),
        "{written}"
    );
    read_square(&written);

    let x = ogeom_math::Axis::new(Point::ORIGIN, ogeom_math::Direction::X);
    let line = ogeom_geom::LineCurve::over(x, 0.0, 10.0).unwrap();
    let wall =
        ogeom_geom::ExtrusionSurface::over(line.into(), ogeom_math::Direction::Y, window).unwrap();
    let trimmed = ogeom_geom::TrimmedSurface::new(wall.into(), (0.0, 10.0), window, T).unwrap();
    *model.geometry_mut().surface_mut(id).unwrap() =
        ogeom_geom::SurfaceGeometry::Trimmed(Box::new(trimmed));
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(
        written.contains("\n10 0 10 -1000000 1000000\n"),
        "{written}"
    );

    // A revolution's along the line it turns, built a million each way,
    // is where that line reads back to: left open.
    let z = ogeom_math::Axis::new(Point::new(5.0, 0.0, 0.0), ogeom_math::Direction::Z);
    let line = ogeom_geom::LineCurve::over(z, -1e6, 1e6).unwrap();
    let about = ogeom_math::Axis::new(Point::ORIGIN, ogeom_math::Direction::Z);
    let turned =
        ogeom_geom::RevolutionSurface::new(line.into(), about, core::f64::consts::TAU).unwrap();
    let trimmed = ogeom_geom::TrimmedSurface::new(turned.into(), (0.0, 1.0), window, T).unwrap();
    *model.geometry_mut().surface_mut(id).unwrap() =
        ogeom_geom::SurfaceGeometry::Trimmed(Box::new(trimmed));
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n10 0 1 -2e100 2e100\n"), "{written}");

    // And along its curve, a line built a billion each way: written bare,
    // the line reads back over a million, so the trim keeps the bounds it
    // states, which that line no longer reaches, and the file is refused.
    let line = ogeom_geom::LineCurve::over(x, -1e9, 1e9).unwrap();
    let wall =
        ogeom_geom::ExtrusionSurface::over(line.into(), ogeom_math::Direction::Y, window).unwrap();
    let trimmed =
        ogeom_geom::TrimmedSurface::new(wall.into(), (-1e9, 1e9), (0.0, 10.0), T).unwrap();
    *model.geometry_mut().surface_mut(id).unwrap() =
        ogeom_geom::SurfaceGeometry::Trimmed(Box::new(trimmed));
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(
        written.contains("\n10 -1000000000 1000000000 0 10\n"),
        "{written}"
    );
    let refused = ogeom_io::brep::read(&written, T).unwrap_err().domain();
    assert!(refused.contains("u range"), "{refused}");
}

/// The ring of a circle of radius ten as a periodic rational quadratic:
/// four quarter arcs, each opening on a pole on the circle, `w` the weight
/// of the corner poles between them. Each pole is `x y` and its weight;
/// `z` is put after `x y` when given.
fn circle_ring(z: Option<&str>) -> String {
    let w = "0.70710678118654757";
    [
        ("10", "0", "1"),
        ("10", "10", w),
        ("0", "10", "1"),
        ("-10", "10", w),
        ("-10", "0", "1"),
        ("-10", "-10", w),
        ("0", "-10", "1"),
        ("10", "-10", w),
    ]
    .iter()
    .map(|(x, y, weight)| match z {
        Some(z) => format!("{x} {y} {z} {weight}"),
        None => format!("{x} {y} {weight}"),
    })
    .collect::<Vec<_>>()
    .join(" ")
}

/// A disc bounded by one closed edge, its curve and its chart the same
/// periodic circle: eight poles over knots 0 to 4, each knot doubled, the
/// multiplicities but the last's summing to the poles. The edge runs
/// `range`.
fn periodic_disc(range: &str) -> String {
    let knots = "0 2 1 2 2 2 3 2 4 2";
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 1
7 1 1 2 8 5 {chart} {knots}
Curves 1
7 1 1 2 8 5 {curve} {knots}
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
1 0 0 0 0 0 1 1 0 0 0 1 0
Triangulations 0

TShapes 4
Ve
1e-07
10 0 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 1 0 {range}
2 1 1 0 {range}
0

0101000
+4 0 -4 0 *
Wi

0101100
+3 0 *
Fa
0 1e-07 1 0

0111000
+2 0 *

+1 0
",
        chart = circle_ring(None),
        curve = circle_ring(Some("0")),
    )
}

#[test]
fn a_periodic_spline_reads_as_the_period_it_states() {
    let text = periodic_disc("0 4");
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let area = ogeom_algo::surface_properties(
        &model,
        &face,
        ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
        T,
    )
    .unwrap()
    .mass;
    let disc = core::f64::consts::PI * 100.0;
    // (A boundary within the chord of 1e-4 asked cuts off the disc at most
    // two thirds of that chord error times its circumference, 4.19e-3.)
    assert!((area - disc).abs() < 5e-3, "a disc of radius ten: {area}");

    // Every point of the curve read is on the circle, the period's ends
    // and its middle on the poles the record puts there.
    let (_, curve) = model.geometry().curves().next().unwrap();
    for i in 0..=40 {
        let u = 0.1 * f64::from(i);
        let p = curve.point_at(u, T).unwrap();
        assert!((p.x.hypot(p.y) - 10.0).abs() < 1e-9, "u = {u}: {p:?}");
    }
    assert!(
        curve
            .point_at(0.0, T)
            .unwrap()
            .is_equal(Point::new(10.0, 0.0, 0.0), T)
    );
    assert!(
        curve
            .point_at(2.0, T)
            .unwrap()
            .is_equal(Point::new(-10.0, 0.0, 0.0), T)
    );
    assert!(
        curve
            .point_at(4.0, T)
            .unwrap()
            .is_equal(Point::new(10.0, 0.0, 0.0), T)
    );
}

#[test]
fn a_trimmed_cone_under_a_trim_or_an_offset_survives_a_write_and_a_read() {
    // The window of the trim around the cone, wherever it sits.
    fn cone_window(surface: &ogeom_geom::SurfaceGeometry) -> (f64, f64) {
        match surface {
            ogeom_geom::SurfaceGeometry::Trimmed(t) => match t.basis() {
                ogeom_geom::SurfaceGeometry::Cone(_) => ogeom_geom::Surface::domain(&**t).1,
                basis => cone_window(basis),
            },
            ogeom_geom::SurfaceGeometry::Offset(o) => cone_window(o.basis()),
            other => panic!("no trimmed cone in {other:?}"),
        }
    }
    let face_cone_window = |model: &Model, face: &Shape| {
        let ogeom_topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
            panic!("the band is a face");
        };
        cone_window(model.geometry().surface(data.surface).unwrap())
    };
    // Read along the generator, at any depth, and written back the same
    // way: the window is the same after a write and a read.
    let cone = "3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.78539816339744828";
    let c = core::f64::consts::FRAC_1_SQRT_2;
    for surface in [
        format!("11 0.5\n10 0 6.2831853071795862 -1 3\n{cone}"),
        format!("10 0 6.2831853071795862 -1 2\n10 0 6.2831853071795862 -1 3\n{cone}"),
    ] {
        let (model, face) = ogeom_io::brep::read(&cone_band(&surface), T).unwrap();
        // The band's curves lie on the cone, so only a band on a trim of
        // it, not on an offset of it, bounds a valid face.
        if !surface.starts_with("11") {
            let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
            assert!(diagnosis.is_valid(), "{surface}: {:?}", diagnosis.problems);
        }
        let v = face_cone_window(&model, &face);
        assert!(
            (v.0 + c).abs() < 1e-12 && (v.1 - 3.0 * c).abs() < 1e-12,
            "{surface}: {v:?}"
        );
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        let (again, back) = ogeom_io::brep::read(&written, T).unwrap();
        let after = face_cone_window(&again, &back);
        assert!(
            (after.0 - v.0).abs() < 1e-12 && (after.1 - v.1).abs() < 1e-12,
            "{surface}: {v:?} against {after:?}"
        );
    }
}

#[test]
fn a_band_on_an_offset_cone_reads_along_the_generator() {
    // An offset keeps its cone's `v`, along the generator in the format:
    // the band's charts and any trim's window are carried as the cone's,
    // bare, trimmed inside or outside the offset.
    let cone = "3 0 0 0 0 0 1 1 0 0 0 1 0 10\n0.52359877559829882";
    let all = "0 6.2831853071795862";
    // The offset of a cone of half angle pi / 6 by 1.5 is a cone of radius
    // 10 + 1.5 cos(pi / 6) + v / 2 at `v` along its generator: over two
    // radians of `u` and [-1, 3] of `v`, an area of
    // 2 (4 (10 + 1.5 cos(pi / 6)) + 2).
    let expected = 2.0 * (4.0 * (10.0 + 1.5 * 3.0_f64.sqrt() / 2.0) + 2.0);
    for surface in [
        format!("11 1.5\n{cone}"),
        format!("11 1.5\n10 {all} -2 4\n{cone}"),
        format!("10 {all} -2 4\n11 1.5\n10 {all} -2 4\n{cone}"),
    ] {
        let (model, face) = ogeom_io::brep::read(&offset_cone_band(&surface), T).unwrap();
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        let (again, back) = ogeom_io::brep::read(&written, T).unwrap();
        for (model, face) in [(&model, &face), (&again, &back)] {
            let diagnosis = ogeom_algo::check(model, face, T).unwrap();
            assert!(diagnosis.is_valid(), "{surface}: {:?}", diagnosis.problems);
            let area = ogeom_algo::surface_properties(
                model,
                face,
                ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
                T,
            )
            .unwrap()
            .mass;
            // Read off the mesh at the chord of 1e-4 asked: 3.6e-4 off on
            // each, measured.
            assert!(
                (area - expected).abs() < 5e-4,
                "{surface}: {area} against {expected}"
            );
        }
    }
}

#[test]
fn a_cone_trimmed_in_u_alone_survives_a_write_and_a_read_at_any_half_angle() {
    // Its `v` is the cone's own open end; written along the generator and
    // read back along the axis, it must land on that end, not a rounding
    // past it, at half angles where the two scalings do not cancel.
    for angle in [0.4, 0.7436, 1.1, 1.3468] {
        let surface =
            format!("10 0 6.2831853071795862 -2e+100 2e+100\n3 0 0 0 0 0 1 1 0 0 0 1 0 10 {angle}");
        let window = |model: &Model, face: &Shape| {
            let ogeom_topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
                panic!("the band is a face");
            };
            ogeom_geom::Surface::domain(model.geometry().surface(data.surface).unwrap()).1
        };
        let (model, face) = ogeom_io::brep::read(&cone_band(&surface), T).unwrap();
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        let (again, back) =
            ogeom_io::brep::read(&written, T).unwrap_or_else(|e| panic!("half angle {angle}: {e}"));
        assert_eq!(
            window(&again, &back),
            window(&model, &face),
            "half angle {angle}"
        );
    }
}

/// A band of two radians on the offset by 1.5 of a cone of radius 10 and
/// half angle pi / 6, over [-1, 3] of its `v` along the generator, on
/// `surface`: its curves lie on the offset.
fn offset_cone_band(surface: &str) -> String {
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 4
1 0 0 0 1
1 0 -1 1 0
1 2 0 0 1
1 0 3 1 0
Curves 4
1 11.299038105676658 0 -0.74999999999999989 0.49999999999999994 0 0.86602540378443871
2 0 0 -1.6160254037844386 0 0 1 1 0 0 0 1 0 10.799038105676658
1 -4.7020589637029575 10.27418627509711 -0.74999999999999989 -0.20807341827357118 0.4546487134128408 0.86602540378443871
2 0 0 1.848076211353316 0 0 1 1 0 0 0 1 0 12.799038105676658
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
{surface}
Triangulations 0

TShapes 10
Ve
1e-07
10.7990381056767 0 -1.61602540378444
0 0

0101101
*
Ve
1e-07
12.7990381056767 0 1.84807621135332
0 0

0101101
*
Ed
 1e-07 1 1 0
1  1 0 -1 3
2  1 1 0 -1 3
0

0101000
+10 0 -9 0 *
Ve
1e-07
-4.49398554542939 9.81953756168427 -1.61602540378444
0 0

0101101
*
Ed
 1e-07 1 1 0
1  2 0 0 2
2  2 1 0 0 2
0

0101000
+10 0 -7 0 *
Ve
1e-07
-5.32627921852367 11.6381324153356 1.84807621135332
0 0

0101101
*
Ed
 1e-07 1 1 0
1  3 0 -1 3
2  3 1 0 -1 3
0

0101000
+7 0 -5 0 *
Ed
 1e-07 1 1 0
1  4 0 0 2
2  4 1 0 0 2
0

0101000
+9 0 -5 0 *
Wi

0101100
-8 0 +6 0 +4 0 -3 0 *
Fa
0  1e-07 1 0

1101000
+2 0 *

+1 0
"
    )
}

/// A file holding `surface`, a record of its surface table, and nothing
/// it bounds.
fn lone_surface(surface: &str) -> String {
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 0
Curves 0
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
{surface}
Triangulations 0

TShapes 1
Ve
1e-07
0 0 0
0 0

0101101
*

+1 0
"
    )
}

#[test]
fn a_spline_surface_flagged_periodic_is_refused_by_name() {
    // The writer writes every spline as non-periodic: a face crossing a
    // periodic surface's seam, its charts past the period, would be written
    // over a surface that stops there. The surface is refused whole.
    let knots = "0 2 1 2 2 2 3 2 4 2";
    // The unit circle's ring, its corner poles at `(±1, ±1)`.
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, w),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
    ];
    // A cylinder of radius ten and height three, periodic round its `u`,
    // then round its `v`; the poles run `v` fastest.
    let mut round_u = Vec::new();
    for &(x, y, weight) in &ring {
        for z in [0.0, 3.0] {
            round_u.push(format!("{} {} {z} {weight}", 10.0 * x, 10.0 * y));
        }
    }
    let mut round_v = Vec::new();
    for z in [0.0, 3.0] {
        for &(x, y, weight) in &ring {
            round_v.push(format!("{} {} {z} {weight}", 10.0 * x, 10.0 * y));
        }
    }
    // A torus of radii ten and two, periodic both ways.
    let mut both = Vec::new();
    for &(x, y, a) in &ring {
        for &(r, z, b) in &ring {
            let rho = 10.0 + 2.0 * r;
            both.push(format!("{} {} {} {}", x * rho, y * rho, 2.0 * z, a * b));
        }
    }
    let records = [
        format!(
            "9 1 1 1 0 2 1 8 2 5 2 {} {knots} 0 2 1 2",
            round_u.join(" ")
        ),
        format!(
            "9 1 1 0 1 1 2 2 8 2 5 {} 0 2 1 2 {knots}",
            round_v.join(" ")
        ),
        format!("9 1 1 1 1 2 2 8 8 5 5 {} {knots} {knots}", both.join(" ")),
    ];
    for record in &records {
        // Under a trim and an offset too: the record itself is refused.
        for surface in [
            record.clone(),
            format!("10 0 1 0 1\n{record}"),
            format!("11 1\n{record}"),
        ] {
            let refused = ogeom_io::brep::read(&lone_surface(&surface), T)
                .unwrap_err()
                .construction();
            assert!(
                refused.contains("a spline surface flagged periodic is not read"),
                "{surface}: {refused}"
            );
        }
    }
}

#[test]
fn a_sweep_of_a_periodic_curve_is_refused_by_name() {
    // The ring of a circle of radius ten in the plane `z = 0`, periodic,
    // as a curve record: a sweep of it, an extrusion or a revolution, has a
    // seam a face may cross, past the clamped curve the writer writes.
    let periodic = format!("7 1 1 2 8 5 {} 0 2 1 2 2 2 3 2 4 2", circle_ring(Some("0")));
    let clamped = "7 0 0 1 2 2 0 0 0 10 0 0 0 2 1 2";
    for basis in [periodic.clone(), format!("8 0 2\n{periodic}")] {
        for sweep in [
            format!("6 0 0 1\n{basis}"),
            format!("7 0 0 0 1 0 0\n{basis}"),
            format!("11 1\n6 0 0 1\n{basis}"),
        ] {
            let refused = ogeom_io::brep::read(&lone_surface(&sweep), T)
                .unwrap_err()
                .construction();
            assert!(
                refused.contains("a sweep of a curve built on a periodic spline record"),
                "{sweep}: {refused}"
            );
        }
    }
    // A sweep of a spline that is not periodic reads.
    for sweep in [
        format!("6 0 0 1\n{clamped}"),
        format!("7 0 0 0 0 1 0\n{clamped}"),
    ] {
        ogeom_io::brep::read(&lone_surface(&sweep), T).unwrap();
    }
}

#[test]
fn a_uniform_periodic_spline_reads_as_its_ring() {
    // Simple knots: the basis reaches a full degree past each end, so the
    // ring's first poles come round again after its last. The kernel's own
    // periodic spline through the same ring is the same curve, its domain
    // opening at the degree's knot rather than at zero.
    let ring = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(4.0, 1.0, 0.0),
        Point::new(5.0, 5.0, 1.0),
        Point::new(1.0, 6.0, 2.0),
        Point::new(-2.0, 3.0, 1.0),
    ];
    let poles: Vec<String> = ring
        .iter()
        .map(|p| format!("{} {} {}", p.x, p.y, p.z))
        .collect();
    let text = format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 0
Curves 1
7 0 1 3 5 6 {} 0 1 1 1 2 1 3 1 4 1 5 1
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 0
Triangulations 0

TShapes 1
Ve
1e-07
0 0 0
0 0

0101101
*

+1 0
",
        poles.join(" ")
    );
    let (model, _) = ogeom_io::brep::read(&text, T).unwrap();
    let (_, curve) = model.geometry().curves().next().unwrap();
    let own = ogeom_geom::BSplineCurve::periodic(&ring, 3, T).unwrap();
    for i in 0..=50 {
        let u = 0.1 * f64::from(i);
        let (read, expected) = (
            curve.point_at(u, T).unwrap(),
            own.point_at(u + 3.0, T).unwrap(),
        );
        assert!(
            read.distance(expected) < 1e-12,
            "u = {u}: {read:?} against {expected:?}"
        );
    }
}

#[test]
fn a_periodic_spline_closing_an_ulp_off_its_first_knot_plus_the_period_reads() {
    // The period's end as written is an ulp below its first knot plus the
    // period, `-2.020064984315106 + 1.8054366254974612`: the knot closing
    // the period is the record's own, not a sum.
    let record = "7 0 1 1 2 3 1 0 0 0 1 0 \
                  -2.020064984315106 1 -0.31462835881764484 1 -0.21462835881764483 1";
    let (model, _) = ogeom_io::brep::read(&lone_curve(record), T).unwrap();
    let (_, curve) = model.geometry().curves().next().unwrap();
    assert_eq!(curve.domain(), (-2.020064984315106, -0.21462835881764483));
    let p = curve.point_at(-0.21462835881764483, T).unwrap();
    assert!(
        p.is_equal(curve.point_at(-2.020064984315106, T).unwrap(), T),
        "{p:?}"
    );
    // A knot an ulp short of the period's end, a period back, is laid off
    // from the period's start and so stays behind it, where that knot less
    // the period's rounded length would pass it.
    let record = "7 0 1 1 2 3 1 0 0 0 1 0 -1.8 1 0.49999999999999994 1 0.5 1";
    let (model, _) = ogeom_io::brep::read(&lone_curve(record), T).unwrap();
    let (_, curve) = model.geometry().curves().next().unwrap();
    assert_eq!(curve.domain(), (-1.8, 0.5));
    // A knot written again is the knot before it once more: the first
    // knot at one and one is the first knot at two.
    let poles = "0 0 0 4 1 0 3 5 2";
    let read = |knots: &str, count: usize| {
        let record = format!("7 0 1 2 3 {count} {poles} {knots}");
        let (model, _) = ogeom_io::brep::read(&lone_curve(&record), T).unwrap();
        let (_, curve) = model.geometry().curves().next().unwrap();
        [0.0, 0.3, 1.0, 1.6, 2.0].map(|u| curve.point_at(u, T).unwrap())
    };
    assert_eq!(read("0 1 0 1 1 1 2 2", 4), read("0 2 1 1 2 2", 3));
}

#[test]
fn a_periodic_spline_in_space_holds_its_period() {
    // The circle's ring as a curve in space: clamped over its period, as
    // the writer writes every spline, so a trim across the seam is refused
    // by its basis's domain.
    let circle = format!("7 1 1 2 8 5 {} 0 2 1 2 2 2 3 2 4 2", circle_ring(Some("0")));
    let (model, _) = ogeom_io::brep::read(&lone_curve(&circle), T).unwrap();
    let (_, curve) = model.geometry().curves().next().unwrap();
    assert!(!curve.is_periodic());
    assert_eq!(curve.domain(), (0.0, 4.0));
    let trimmed = format!("8 3 5\n{circle}");
    let refused = ogeom_io::brep::read(&lone_curve(&trimmed), T)
        .unwrap_err()
        .domain();
    assert!(refused.contains("leaves the basis domain"), "{refused}");
}

#[test]
fn an_edge_crossing_a_periodic_spline_s_seam_is_refused_by_name() {
    // The disc above with its edge running [1, 5]: its curve is held to
    // its period, so the edge is refused where it is read rather than
    // read as one no algorithm can follow.
    let refused = ogeom_io::brep::read(&periodic_disc("1 5"), T)
        .unwrap_err()
        .construction();
    assert!(
        refused.contains("on curve 1,") && refused.contains("seam"),
        "{refused}"
    );
    // Across the seam at the period's start too.
    let refused = ogeom_io::brep::read(&periodic_disc("-1 3"), T)
        .unwrap_err()
        .construction();
    assert!(refused.contains("seam"), "{refused}");
    // A range that is no number lies on no period.
    for range in ["NaN 3", "1 NaN"] {
        let refused = ogeom_io::brep::read(&periodic_disc(range), T)
            .unwrap_err()
            .construction();
        assert!(refused.contains("seam"), "{range}: {refused}");
    }
    // An edge a rounding past the period's end, or before its start, still
    // lies on it.
    let past = T.parametric() / 2.0;
    ogeom_io::brep::read(&periodic_disc(&format!("0 {}", 4.0 + past)), T).unwrap();
    ogeom_io::brep::read(&periodic_disc(&format!("{} 4", -past)), T).unwrap();
    // Its curve a circle, its chart curve still the periodic spline: the
    // chart curve is named.
    let text = periodic_disc("1 5").replace(
        &format!("7 1 1 2 8 5 {} 0 2 1 2 2 2 3 2 4 2", circle_ring(Some("0"))),
        "2 0 0 0 0 0 1 1 0 0 0 1 0 10",
    );
    let refused = ogeom_io::brep::read(&text, T).unwrap_err().construction();
    assert!(
        refused.contains("on chart curve 1,") && refused.contains("seam"),
        "{refused}"
    );
    // A trim or an offset of a periodic spline is held to its period as
    // the spline is, in either table; a circle for the curve where the
    // chart curve is the one asked.
    let curve = format!("7 1 1 2 8 5 {} 0 2 1 2 2 2 3 2 4 2", circle_ring(Some("0")));
    let chart = format!("7 1 1 2 8 5 {} 0 2 1 2 2 2 3 2 4 2", circle_ring(None));
    let circle = "2 0 0 0 0 0 1 1 0 0 0 1 0 10";
    for (text, named) in [
        (
            periodic_disc("1 5").replace(&curve, &format!("9 1 0 0 1\n{curve}")),
            "on curve 1,",
        ),
        (
            periodic_disc("1 5")
                .replace(&curve, circle)
                .replace(&chart, &format!("8 0 4\n{chart}")),
            "on chart curve 1,",
        ),
        (
            periodic_disc("1 5")
                .replace(&curve, circle)
                .replace(&chart, &format!("9 1\n{chart}")),
            "on chart curve 1,",
        ),
    ] {
        let refused = ogeom_io::brep::read(&text, T).unwrap_err().construction();
        assert!(
            refused.contains(named) && refused.contains("seam"),
            "{named}: {refused}"
        );
    }
    // A seam's second chart curve is held to its period as its first: a
    // line first, the periodic spline second.
    let seam = text
        .replace("Curve2ds 1\n", "Curve2ds 2\n1 0 0 1 0\n")
        .replace("2 1 1 0 1 5", "3 1 2 C0 1 0 1 5");
    let refused = ogeom_io::brep::read(&seam, T).unwrap_err().construction();
    assert!(
        refused.contains("on chart curve 2,") && refused.contains("seam"),
        "{refused}"
    );
}

#[test]
fn a_periodic_spline_survives_a_write_and_a_read() {
    // The writer writes every spline as non-periodic: what the reader built from a
    // periodic record writes, reads back and checks as the same disc.
    let (model, face) = ogeom_io::brep::read(&periodic_disc("0 4"), T).unwrap();
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    let (again, face) = ogeom_io::brep::read(&written, T).unwrap();
    let diagnosis = ogeom_algo::check(&again, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let (_, curve) = again.geometry().curves().next().unwrap();
    assert_eq!(curve.domain(), (0.0, 4.0));
    for i in 0..=40 {
        let u = 0.1 * f64::from(i);
        let p = curve.point_at(u, T).unwrap();
        assert!((p.x.hypot(p.y) - 10.0).abs() < 1e-9, "u = {u}: {p:?}");
    }
}

#[test]
fn a_spline_of_a_degree_past_the_format_s_reads() {
    // The format's specification stops at degree 25; a spline of a higher
    // one reads all the same, clamped up to degree 64 and, past it, where
    // no knot repeats more than 65 times.
    let curve = |degree: usize, poles: usize, knots: &str| {
        let points: Vec<String> = (0..poles).map(|i| format!("{i} {} 0", i % 3)).collect();
        let record = format!(
            "7 0 0 {degree} {poles} {}",
            knots.replace("{}", &points.join(" "))
        );
        let (model, _) = ogeom_io::brep::read(&lone_curve(&record), T).unwrap();
        let (_, curve) = model.geometry().curves().next().unwrap();
        curve.clone()
    };
    for degree in [30, 64] {
        let order = degree + 1;
        let clamped = curve(degree, order, &format!("2 {{}} 0 {order} 1 {order}"));
        assert_eq!(clamped.domain(), (0.0, 1.0));
        let p = clamped.point_at(1.0, T).unwrap();
        #[expect(clippy::cast_precision_loss, reason = "a degree of two digits")]
        let last = Point::new(degree as f64, (degree % 3) as f64, 0.0);
        assert!(p.is_equal(last, T), "{p:?}");
    }
    // Degree 65 over 67 poles: 133 knots, the ends 65 times each and three
    // within, the domain from the 66th knot to the 68th.
    let floating = curve(65, 67, "5 {} 0 65 1 1 2 1 3 1 4 65");
    assert_eq!(floating.domain(), (1.0, 3.0));
    let refused = ogeom_io::brep::read(
        &lone_curve(&format!(
            "7 0 0 65 66 2 {} 0 66 1 66",
            ["0 0 0"; 66].join(" ")
        )),
        T,
    )
    .unwrap_err()
    .construction();
    assert!(refused.contains("multiplicity 66"), "{refused}");
}

#[test]
fn records_nested_past_a_bound_are_refused_by_name() {
    // Each level of trims and offsets is read on the stack: a file nesting
    // them thousands deep is refused rather than overflow it, curves, chart
    // curves and surfaces alike. A few levels read.
    let curve = |depth: usize| format!("{}1 0 0 0 1 0 0", "8 0 1\n".repeat(depth));
    let chart = |depth: usize| format!("{}1 0 0 1 0", "8 0 1\n".repeat(depth));
    let offset = |depth: usize| format!("{}1 0 0 0 1 0 0", "9 1 0 0 1\n".repeat(depth));
    let offset_chart = |depth: usize| format!("{}1 0 0 1 0", "9 1\n".repeat(depth));
    ogeom_io::brep::read(&lone_curve(&offset(32)), T).unwrap();
    ogeom_io::brep::read(&lone_chart(&offset_chart(32)), T).unwrap();
    let surface = |depth: usize| format!("{}1 0 0 0 0 0 1 1 0 0 0 1 0", "11 1\n".repeat(depth));
    ogeom_io::brep::read(&lone_curve(&curve(32)), T).unwrap();
    ogeom_io::brep::read(&lone_chart(&chart(32)), T).unwrap();
    ogeom_io::brep::read(&lone_surface(&surface(32)), T).unwrap();
    for text in [
        lone_curve(&curve(33)),
        lone_chart(&chart(33)),
        lone_curve(&offset(33)),
        lone_chart(&offset_chart(33)),
        lone_surface(&surface(33)),
        lone_curve(&curve(5000)),
        lone_surface(&surface(5000)),
    ] {
        let refused = ogeom_io::brep::read(&text, T).unwrap_err().construction();
        assert!(refused.contains("nested more than 32 deep"), "{refused}");
    }
    // What is counted is what a record sits under, not the records read:
    // forty trims side by side, each one level deep, read.
    let side_by_side =
        lone_curve(&vec![curve(1); 40].join("\n")).replace("Curves 1\n", "Curves 40\n");
    let (model, _) = ogeom_io::brep::read(&side_by_side, T).unwrap();
    assert_eq!(model.geometry().curves().count(), 40);
}

/// A file holding `curve`, a record of its curve table, and nothing it
/// bounds.
fn lone_curve(curve: &str) -> String {
    lone_records("", curve)
}

/// A file holding `chart`, a record of its chart curve table, and nothing
/// it bounds.
fn lone_chart(chart: &str) -> String {
    lone_records(chart, "")
}

/// A file whose chart curve and curve tables hold `chart` and `curve`, an
/// empty one none, and nothing they bound.
fn lone_records(chart: &str, curve: &str) -> String {
    let count = |record: &str| usize::from(!record.is_empty());
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds {}
{chart}
Curves {}
{curve}
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 0
Triangulations 0

TShapes 1
Ve
1e-07
0 0 0
0 0

0101101
*

+1 0
",
        count(chart),
        count(curve),
    )
}

/// A point of the curve the record states, its poles weighted, by de
/// Casteljau over homogeneous points.
fn casteljau(poles: &[(Point, f64)], t: f64) -> Point {
    let mut h: Vec<[f64; 4]> = poles
        .iter()
        .map(|&(p, w)| [p.x * w, p.y * w, p.z * w, w])
        .collect();
    for r in 1..h.len() {
        for i in 0..h.len() - r {
            for c in 0..4 {
                h[i][c] = (1.0 - t) * h[i][c] + t * h[i + 1][c];
            }
        }
    }
    let [x, y, z, w] = h[0];
    Point::new(x / w, y / w, z / w)
}

/// A point of the periodic spline a record states, by de Boor over its
/// knots repeated a period on and back without end and its weighted poles
/// taken round the ring: the record's own definition, with no unrolling or
/// clamping. `base` is one period's knots, the closing one left out, and
/// `first` the first knot's multiplicity: the ring's first pole is the one
/// whose basis opens `degree + 1 - first` knots before the period, as the
/// format numbers them (the circle above puts its first pole at zero).
///
/// The parameter is `u` past the period's start `lo`, or past its end `hi`
/// where `from_end`, and every knot is taken as how far it stands from
/// there, a sum of two lengths of one sign read off the record: beside a
/// period far wider than a step between two knots, a knot laid as a number
/// a period on would round onto its neighbour.
fn periodic_de_boor(
    ring: &[(Point, f64)],
    (base, first): (&[f64], usize),
    (lo, hi): (f64, f64),
    degree: usize,
    (from_end, u): (bool, f64),
) -> Point {
    let n = i32::try_from(base.len()).unwrap();
    let reach = i32::try_from(degree + 1 - first).unwrap();
    let wrap = |i: i32| usize::try_from(i.rem_euclid(n)).unwrap();
    let knot = |i: i32| {
        let i = if from_end { i - n } else { i };
        let (own, turns) = (base[wrap(i)], f64::from(i.div_euclid(n)));
        if turns >= 0.0 {
            (own - lo) + turns * (hi - lo)
        } else {
            -((hi - own) - (turns + 1.0) * (hi - lo))
        }
    };
    let pole = |i: i32| ring[wrap(i + reach)];
    // The span holding `u`: the last knot at or before it.
    let mut s = 0_i32;
    while knot(s) > u {
        s -= 1;
    }
    while knot(s + 1) <= u {
        s += 1;
    }
    let p = i32::try_from(degree).unwrap();
    let mut d: Vec<[f64; 4]> = (0..=p)
        .map(|j| {
            let (q, w) = pole(j + s - p);
            [q.x * w, q.y * w, q.z * w, w]
        })
        .collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let (a, b) = (knot(j + s - p), knot(j + 1 + s - r));
            let alpha = (u - a) / (b - a);
            let j = usize::try_from(j).unwrap();
            for c in 0..4 {
                d[j][c] = (1.0 - alpha) * d[j - 1][c] + alpha * d[j][c];
            }
        }
    }
    let [x, y, z, w] = d[degree];
    Point::new(x / w, y / w, z / w)
}

/// `u` in the period `[lo, hi]` as [`periodic_de_boor`] takes it: past the
/// end it is nearer.
fn nearer_end(lo: f64, hi: f64, u: f64) -> (bool, f64) {
    if u - lo <= hi - u {
        (false, u - lo)
    } else {
        (true, u - hi)
    }
}

/// The square of [`square`] under a placement of the uniform scale `k`,
/// which places its first edge's curve, or the surface of its face.
fn scaled_square(curve: &str, k: &str, surface: bool) -> String {
    let text = square("1 0 0 1 0", curve, ("0", "10")).replace(
        "Locations 0\n",
        &format!("Locations 1\n1\n{k} 0 0 0\n0 {k} 0 0\n0 0 {k} 0\n"),
    );
    let placed = if surface {
        // The face names its surface at the placement, and each edge its
        // chart there.
        let mut on = text.replace("\nFa\n0 1e-07 1 0\n", "\nFa\n0 1e-07 1 1\n");
        for chart in 1..=4 {
            on = on.replace(
                &format!("\n2 {chart} 1 0 0 10\n"),
                &format!("\n2 {chart} 1 1 0 10\n"),
            );
        }
        on
    } else {
        text.replacen("\n1 1 0 0 10\n", "\n1 1 1 0 10\n", 1)
    };
    assert_ne!(placed, text);
    placed
}

/// The square in a shell that places its face at the uniform scale `k`,
/// the face's wire placing its edges back at one over `k`: the surface
/// alone is carried to another scale, the charts stated for it there.
fn shell_scaled_square(k: &str) -> String {
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V3, (c) Open Cascade
Locations 2
1
{k} 0 0 0
0 {k} 0 0
0 0 {k} 0
2  1 -1 0
Curve2ds 4
7 0 0 1 2 2 0 0 5 0  0 2 10 2
7 0 0 1 2 2 5 0 5 5  0 2 10 2
7 0 0 1 2 2 5 5 0 5  0 2 10 2
7 0 0 1 2 2 0 5 0 0  0 2 10 2
Curves 4
1 0 0 0 1 0 0
1 10 0 0 0 1 0
1 10 10 0 -1 0 0
1 0 10 0 0 -1 0
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
1 0 0 0 0 0 1 1 0 0 0 1 0
Triangulations 0

TShapes 11
Ve
1e-07
0 0 0
0 0

0101101
*
Ve
1e-07
10 0 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 1 0 0 10
2 1 1 1 0 10
0

0101000
+11 0 -10 0 *
Ve
1e-07
10 10 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 2 0 0 10
2 2 1 1 0 10
0

0101000
+10 0 -8 0 *
Ve
1e-07
0 10 0
0 0

0101101
*
Ed
 1e-07 1 1 0
1 3 0 0 10
2 3 1 1 0 10
0

0101000
+8 0 -6 0 *
Ed
 1e-07 1 1 0
1 4 0 0 10
2 4 1 1 0 10
0

0101000
+6 0 -11 0 *
Wi

0101100
+9 2 +7 2 +5 2 +4 2 *
Fa
0 1e-07 1 0

0111000
+3 0 *

Sh

0101000
+2 1 *

+1 0
"
    )
}

/// Where each edge's curve is at the upper end of its range.
fn edge_ends(model: &Model, face: &Shape) -> Vec<Point> {
    explore_unique(model, face, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(|edge| {
            let data = model.node(edge).unwrap().data().as_edge().unwrap();
            let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                panic!("an edge of the square has a curve");
            };
            let curve = model.geometry().curve(*curve).unwrap();
            curve.point_at(range.1, T).unwrap()
        })
        .collect()
}

#[test]
fn a_placement_scaling_a_length_parameter_is_refused_by_name() {
    // An edge states its range in its curve's parameter. Along a line, a
    // parabola or anything built on one that parameter is a length, and a
    // placement that scales carries it to other numbers: the range [0, 10]
    // on a line placed at twice its size ends at 20 on the curve placed,
    // not at 10. Such a placement is refused, whatever the trim or the
    // offset the curve sits under.
    let line = "1 0 0 0 1 0 0";
    for curve in [
        line.to_string(),
        format!("8 -2e+100 2e+100\n{line}"),
        format!("8 0 10\n{line}"),
        format!("9 1 0 0 1\n{line}"),
        "4 0 0 0 0 0 1 1 0 0 0 1 0 2".to_string(),
    ] {
        for k in ["2", "0.5", "-3"] {
            let refused = ogeom_io::brep::read(&scaled_square(&curve, k, false), T)
                .unwrap_err()
                .construction();
            assert!(
                refused.contains("placement 1 scales curve 1"),
                "{curve} at {k}: {refused}"
            );
        }
    }
    // And a surface's chart: a plane's runs along two lengths, a
    // cylinder's along one, under a trim or an offset as bare.
    let plane = "1 0 0 0 0 0 1 1 0 0 0 1 0";
    for surface in [
        plane.to_string(),
        "2 0 0 0 0 0 1 1 0 0 0 1 0 5".to_string(),
        format!("10 -50 50 -50 50\n{plane}"),
        format!("11 1\n{plane}"),
    ] {
        for k in ["2", "0.5", "-3"] {
            let text = scaled_square(line, k, true).replace(
                &format!("Surfaces 1\n{plane}\n"),
                &format!("Surfaces 1\n{surface}\n"),
            );
            let refused = ogeom_io::brep::read(&text, T).unwrap_err().construction();
            assert!(
                refused.contains("placement 1 scales surface 1"),
                "{surface} at {k}: {refused}"
            );
        }
    }
    // A face whose edges state no chart on the surface placed takes each
    // from the plane as placed, here about a point off the scaling's
    // centre: lifted, it ends where its edge does.
    let lifts = |model: &Model, shape: &Shape| {
        let faces = explore_unique(model, shape, ShapeType::Face).unwrap();
        let face = model.node(&faces[0]).unwrap().data().as_face().unwrap();
        let mut charts = 0;
        for edge in explore_unique(model, shape, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                panic!("an edge of the square has a curve");
            };
            let end = model.geometry().curve(*curve).unwrap();
            let end = end.point_at(range.1, T).unwrap();
            for representation in &data.representations {
                if let ogeom_topo::EdgeRepr::PCurve {
                    curve: chart,
                    range,
                    surface: on,
                    location,
                } = representation
                    && *on == face.surface
                {
                    let at = location.composed(model.datums()).unwrap();
                    let chart = model.geometry().pcurve(*chart).unwrap();
                    let uv = ogeom_geom::Curve2d::point_at(chart, range.1, T).unwrap();
                    let on = model.geometry().surface(*on).unwrap();
                    let lifted = ogeom_geom::Surface::point_at(on, uv.x, uv.y, T).unwrap();
                    // (The square's ten, at a scale of 3 at most, read in
                    // doubles: a few ulps of 30.)
                    assert!(
                        lifted.distance(at.apply(end)) < 1e-12,
                        "{lifted:?} against {end:?} placed"
                    );
                    charts += 1;
                }
            }
        }
        charts
    };
    let off_centre = "Surfaces 1\n1 3 -2 0 0 0 1 1 0 0 0 1 0\n";
    for k in ["2", "0.5", "-3"] {
        let bare = scaled_square(line, k, true)
            .replace(" 1 1 0 10\n", " 1 0 0 10\n")
            .replace("Surfaces 1\n1 0 0 0 0 0 1 1 0 0 0 1 0\n", off_centre);
        let (model, face) = ogeom_io::brep::read(&bare, T).unwrap();
        assert_eq!(lifts(&model, &face), 4, "{k}");
    }
    // A shell placing the face at a scale, its edges kept at theirs,
    // carries the surface alone from under its charts: refused the same.
    for k in ["2", "0.5"] {
        let refused = ogeom_io::brep::read(&shell_scaled_square(k), T)
            .unwrap_err()
            .construction();
        assert!(
            refused.contains("a placement scales a face's surface"),
            "{k}: {refused}"
        );
    }
    ogeom_io::brep::read(&shell_scaled_square("-1"), T).unwrap();
    // On a cylinder it is the height alone that is a length; and with no
    // chart stated on it, the face has none to carry and reads.
    let on_cylinder = shell_scaled_square("2").replace(
        "Surfaces 1\n1 0 0 0 0 0 1 1 0 0 0 1 0\n",
        "Surfaces 1\n2 0 0 0 0 0 1 1 0 0 0 1 0 5\n",
    );
    assert_ne!(on_cylinder, shell_scaled_square("2"));
    let refused = ogeom_io::brep::read(&on_cylinder, T)
        .unwrap_err()
        .construction();
    assert!(
        refused.contains("a placement scales a face's surface"),
        "{refused}"
    );
    let mut chartless = on_cylinder;
    for chart in 1..=4 {
        chartless = chartless.replace(&format!("2 {chart} 1 1 0 10\n"), "");
    }
    ogeom_io::brep::read(&chartless, T).unwrap();

    // A rotation is written rounded, its rows a few ulps off orthonormal
    // and its scale as far from one: that is no scaling. A sixth of a
    // turn about z, at fifteen digits, places the line and the plane, and
    // the edge ends at the image of where its range ends.
    let turned = "Locations 1\n1\n0.866025403784439 -0.5 0 0\n\
                  0.5 0.866025403784439 0 0\n0 0 1 0\n";
    let at = |text: String| text.replace("Locations 1\n1\n2 0 0 0\n0 2 0 0\n0 0 2 0\n", turned);
    let (model, face) = ogeom_io::brep::read(&at(scaled_square(line, "2", false)), T).unwrap();
    let image = Point::new(8.660_254_037_844_39, 5.0, 0.0);
    // (A point ten along the line, turned in doubles: a few ulps of ten.)
    assert!(
        edge_ends(&model, &face)
            .iter()
            .any(|p| p.distance(image) < 1e-12),
        "{:?}",
        edge_ends(&model, &face)
    );
    ogeom_io::brep::read(&at(scaled_square(line, "2", true)), T).unwrap();
    // And it keeps a length: a line left open under the rotation is
    // written open, and reads back.
    let open = "8 -2e+100 2e+100\n1 0 0 0 1 0 0";
    let (model, face) = ogeom_io::brep::read(&at(scaled_square(open, "2", false)), T).unwrap();
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n8 -2e100 2e100\n"), "{written}");
    ogeom_io::brep::read(&written, T).unwrap();
    // The same under a mirror turned as far.
    let mirrored = "Locations 1\n1\n0.866025403784439 0.5 0 0\n\
                    0.5 -0.866025403784439 0 0\n0 0 1 0\n";
    let text = at(scaled_square(open, "2", false)).replace(turned, mirrored);
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n8 -2e100 2e100\n"), "{written}");
    ogeom_io::brep::read(&written, T).unwrap();
    // Rows written at twelve digits leave the scale a few parts in ten
    // to the thirteenth from one: still no scale, and the line is written
    // open again.
    let twelve = turned.replace("0.866025403784439", "0.866025403784");
    let text = at(scaled_square(open, "2", false)).replace(turned, &twelve);
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n8 -2e100 2e100\n"), "{written}");
    ogeom_io::brep::read(&written, T).unwrap();
    // Rows written at nine digits leave the scale a part in ten to the
    // tenth from one, past what a rounding of thirteen digits leaves: the
    // placement is the scaling it states, and the line under it refused.
    let coarse = turned.replace("0.866025403784439", "0.866025404");
    let refused = ogeom_io::brep::read(
        &at(scaled_square(line, "2", false)).replace(turned, &coarse),
        T,
    )
    .unwrap_err()
    .construction();
    assert!(refused.contains("placement 1 scales curve 1"), "{refused}");
    // So is one under a scale further off still.
    let refused = ogeom_io::brep::read(&scaled_square(line, "1.00000004", false), T)
        .unwrap_err()
        .construction();
    assert!(refused.contains("placement 1 scales curve 1"), "{refused}");
    // A scale that is not a rounding is kept: a sphere placed a fiftieth
    // of a billionth larger reads that much larger.
    let k = "1.00000000002";
    let ball = scaled_square(line, k, true).replace(
        "Surfaces 1\n1 0 0 0 0 0 1 1 0 0 0 1 0\n",
        "Surfaces 1\n4 0 0 0 0 0 1 1 0 0 0 1 0 10\n",
    );
    let (model, _) = ogeom_io::brep::read(&ball, T).unwrap();
    assert!(
        model.geometry().surfaces().any(|(_, s)| matches!(
            s,
            ogeom_geom::SurfaceGeometry::Sphere(s) if s.sphere().radius() > 10.0
        )),
        "a sphere of a radius past 10"
    );

    // A sphere's chart runs along two angles, which a scaling leaves
    // alone: it reads, at twice its radius.
    let ball = scaled_square(line, "2", true).replace(
        "Surfaces 1\n1 0 0 0 0 0 1 1 0 0 0 1 0\n",
        "Surfaces 1\n4 0 0 0 0 0 1 1 0 0 0 1 0 10\n",
    );
    let (model, _) = ogeom_io::brep::read(&ball, T).unwrap();
    assert!(
        model.geometry().surfaces().any(|(_, s)| matches!(
            s,
            ogeom_geom::SurfaceGeometry::Sphere(s) if (s.sphere().radius() - 20.0).abs() < 1e-12
        )),
        "a sphere of radius 20"
    );

    // A mirror keeps every length: the line reads, and its edge ends at
    // the image of where the file's range ends.
    let (model, face) = ogeom_io::brep::read(&scaled_square(line, "-1", false), T).unwrap();
    let image = Point::new(-10.0, 0.0, 0.0);
    assert!(
        edge_ends(&model, &face)
            .iter()
            .any(|p| p.distance(image) < 1e-12),
        "{:?}",
        edge_ends(&model, &face)
    );
    // A circle's parameter is an angle, which a scaling leaves alone: at
    // twice its size, the same range ends at the image of the same point.
    let circle = "2 0 0 0 0 0 1 1 0 0 0 1 0 10";
    let text = scaled_square(circle, "2", false).replace("\n1 1 1 0 10\n", "\n1 1 1 0 1\n");
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    let image = Point::new(20.0 * 1.0_f64.cos(), 20.0 * 1.0_f64.sin(), 0.0);
    assert!(
        edge_ends(&model, &face)
            .iter()
            .any(|p| p.distance(image) < 1e-12),
        "{:?}",
        edge_ends(&model, &face)
    );
}

#[test]
fn a_placement_scales_past_one_boundary_and_under_it_not_at_all() {
    // A placement's scale is judged once, against one boundary, a part in
    // ten to the twelfth from one. Past it the placement scales, and a
    // parameter that is a length is refused under it by name; within it
    // the placement is read at no scale at all, and a length it carries
    // keeps every digit.
    let line = "1 0 0 0 1 0 0";
    let open = "8 -2e+100 2e+100\n1 0 0 0 1 0 0";
    let plane = "1 0 0 0 0 0 1 1 0 0 0 1 0";
    let open_plane = format!("10 -2e+100 2e+100 -2e+100 2e+100\n{plane}");
    let on = |text: String, surface: &str| {
        let on = text.replace(
            &format!("Surfaces 1\n{plane}\n"),
            &format!("Surfaces 1\n{surface}\n"),
        );
        assert_ne!(on, text);
        on
    };
    let chartless = |text: String| {
        let bare = text.replace(" 1 1 0 10\n", " 1 0 0 10\n");
        assert_ne!(bare, text);
        bare
    };
    let refusal = |text: &str| ogeom_io::brep::read(text, T).unwrap_err().construction();
    // The placement table of `scaled_square` at a scale of 2, replaced by
    // the `count` records of `table`, the placed curve or surface naming
    // record `number` of them.
    let placed_by = |text: String, table: &str, count: usize, number: usize| {
        let by = text
            .replace(
                "Locations 1\n1\n2 0 0 0\n0 2 0 0\n0 0 2 0\n",
                &format!("Locations {count}\n{table}"),
            )
            .replacen("\n1 1 1 0 10\n", &format!("\n1 1 {number} 0 10\n"), 1);
        assert_ne!(by, text);
        by
    };
    let uniform = |k: &str| format!("1\n{k} 0 0 0\n0 {k} 0 0\n0 0 {k} 0\n");

    // A sixth of a turn about z with rows written at nine digits has a
    // scale a part in ten to the tenth from one. It scales: a line under
    // it, bare or left open, is refused, and so is a plane with a chart
    // stated on it, or with a window left open.
    let coarse = "1\n0.866025404 -0.5 0 0\n0.5 0.866025404 0 0\n0 0 1 0\n";
    for curve in [line, open] {
        let refused = refusal(&placed_by(scaled_square(curve, "2", false), coarse, 1, 1));
        assert!(
            refused.contains("placement 1 scales curve 1"),
            "{curve}: {refused}"
        );
    }
    let turned = |text: String| {
        let by = text.replace("\n2 0 0 0\n0 2 0 0\n0 0 2 0\n", &coarse[1..]);
        assert_ne!(by, text);
        by
    };
    let refused = refusal(&turned(scaled_square(line, "2", true)));
    assert!(
        refused.contains("placement 1 scales surface 1, whose chart"),
        "{refused}"
    );
    for text in [
        on(turned(scaled_square(line, "2", true)), &open_plane),
        on(
            chartless(turned(scaled_square(line, "2", true))),
            &open_plane,
        ),
    ] {
        let refused = refusal(&text);
        assert!(
            refused.contains("placement 1 scales surface 1, which a trim leaves open"),
            "{refused}"
        );
    }
    // A circle's parameter is an angle: under the same rows it reads, at
    // the scale they state, the cube root of their determinant.
    let circle = "2 0 0 0 0 0 1 1 0 0 0 1 0 10";
    let text = placed_by(scaled_square(circle, "2", false), coarse, 1, 1)
        .replace("\n1 1 1 0 10\n", "\n1 1 1 0 1\n");
    let (model, _) = ogeom_io::brep::read(&text, T).unwrap();
    let k = 0.866_025_404_f64.mul_add(0.866_025_404, 0.25).cbrt();
    assert!(k - 1.0 > 1e-10, "{k}");
    // (A radius of ten times a scale, in doubles: a few ulps of ten,
    // 1.8e-15 each.)
    assert!(
        model.geometry().curves().any(|(_, c)| matches!(
            c,
            ogeom_geom::Curve::Circle(c) if (c.circle().radius() - 10.0 * k).abs() < 1e-14
        )),
        "a circle of radius {}",
        10.0 * k
    );

    // A scale half a part in a billion from one moves the far end of a
    // line a million long by half a thousandth: refused, as any scaling.
    for k in ["1.0000000005", "0.9999999995", "1.000000000002"] {
        let text = scaled_square(line, k, false).replace("\n1 1 1 0 10\n", "\n1 1 1 0 1000000\n");
        let refused = refusal(&text);
        assert!(
            refused.contains("placement 1 scales curve 1"),
            "{k}: {refused}"
        );
    }
    // Half a part in ten to the twelfth is within a rounding: the line is
    // read at no scale, its edge ending on the very point its range does,
    // and left open it is written open.
    let near = "1.0000000000005";
    let (model, face) = ogeom_io::brep::read(&scaled_square(line, near, false), T).unwrap();
    assert!(
        edge_ends(&model, &face).contains(&Point::new(10.0, 0.0, 0.0)),
        "{:?}",
        edge_ends(&model, &face)
    );
    let (model, face) = ogeom_io::brep::read(&scaled_square(open, near, false), T).unwrap();
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n8 -2e100 2e100\n"), "{written}");
    ogeom_io::brep::read(&written, T).unwrap();

    // A composed placement multiplies its factors' scales out as the file
    // writes them, and the product is what is judged. Ten million times a
    // scale nine parts in ten to the thirteenth from one, each within a
    // rounding, is nine parts in a million from one: a scaling.
    let table = format!("{}2 1 10000000 0\n", uniform("1.0000000000009"));
    let refused = refusal(&placed_by(scaled_square(line, "2", false), &table, 2, 2));
    assert!(refused.contains("placement 2 scales curve 1"), "{refused}");
    // Alone, the factor is no scaling.
    ogeom_io::brep::read(&placed_by(scaled_square(line, "2", false), &table, 2, 1), T).unwrap();
    // Two scalings whose product is one, or a rounding from one, compose
    // to no scale at all: a line left open under them is written open,
    // and reads back. The third here turns a twelfth of a turn too, its
    // rows a third of that rotation's at fifteen digits.
    let third = "1\n0.288675134594813 -0.166666666666667 0 0\n\
                 0.166666666666667 0.288675134594813 0 0\n0 0 0.333333333333333 0\n";
    for (table, image) in [
        (
            format!("{}{}2 1 1 2 1 0\n", uniform("2"), uniform("0.5")),
            Point::new(10.0, 0.0, 0.0),
        ),
        (
            format!(
                "{}{}2 1 1 2 1 0\n",
                uniform("3"),
                uniform("0.333333333333333")
            ),
            Point::new(10.0, 0.0, 0.0),
        ),
        (
            format!("{}{third}2 1 1 2 1 0\n", uniform("3")),
            Point::new(8.660_254_037_844_39, 5.0, 0.0),
        ),
        // The first here moves 3 along x as well, which the third
        // carries to 1.
        (
            format!(
                "1\n3 0 0 3\n0 3 0 0\n0 0 3 0\n{}2 1 1 2 1 0\n",
                uniform("0.333333333333333")
            ),
            Point::new(11.0, 0.0, 0.0),
        ),
    ] {
        let text = placed_by(scaled_square(open, "2", false), &table, 3, 3);
        let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
        // (Ten along the line, turned by rows written at fifteen digits:
        // half a unit of the fifteenth digit of ten, 5e-14.)
        assert!(
            edge_ends(&model, &face)
                .iter()
                .any(|p| p.distance(image) < 1e-13),
            "{table}: {:?}",
            edge_ends(&model, &face)
        );
        let written = ogeom_io::brep::write(&model, &face, T).unwrap();
        assert!(written.contains("\n8 -2e100 2e100\n"), "{table}: {written}");
        ogeom_io::brep::read(&written, T).unwrap();
    }
    // Three factors whose scales multiply out past the boundary, where the
    // last two alone multiply out within it: the product is what is
    // judged, on either side of one.
    let quarter_at_twice = "1\n0 -2 0 0\n2 0 0 0\n0 0 2 0\n";
    for (first, last) in [
        ("1.0000000000009", "0.5000000000002"),
        ("0.9999999999991", "0.4999999999998"),
    ] {
        let table = format!(
            "{}{quarter_at_twice}{}2 1 1 2 1 3 1 0\n",
            uniform(first),
            uniform(last)
        );
        for curve in [line, open] {
            let refused = refusal(&placed_by(scaled_square(curve, "2", false), &table, 4, 4));
            assert!(
                refused.contains("placement 4 scales curve 1"),
                "{first}, {curve}: {refused}"
            );
        }
    }
    // A product carries what its inner factor moves through its outer
    // one, and a power is its factor over and over: a circle of radius 10
    // moved 5 along x and then placed at twice its size, and one placed
    // four times over at twice its size and 1 along x, are read where a
    // point a radian along them lands.
    let circle = "2 0 0 0 0 0 1 1 0 0 0 1 0 10";
    let (c, s) = (1.0_f64.cos(), 1.0_f64.sin());
    for (table, count, image) in [
        (
            format!(
                "{}1\n1 0 0 5\n0 1 0 0\n0 0 1 0\n2 2 1 1 1 0\n",
                uniform("2")
            ),
            3,
            Point::new(20.0 * c + 10.0, 20.0 * s, 0.0),
        ),
        (
            "1\n2 0 0 1\n0 2 0 0\n0 0 2 0\n2 1 4 0\n".to_string(),
            2,
            Point::new(160.0 * c + 15.0, 160.0 * s, 0.0),
        ),
    ] {
        let text = placed_by(scaled_square(circle, "2", false), &table, count, count).replacen(
            &format!("\n1 1 {count} 0 10\n"),
            &format!("\n1 1 {count} 0 1\n"),
            1,
        );
        let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
        // (A point 160 from the origin, in doubles: a few ulps of it.)
        assert!(
            edge_ends(&model, &face)
                .iter()
                .any(|p| p.distance(image) < 1e-12),
            "{table}: {:?}",
            edge_ends(&model, &face)
        );
    }

    // A scaling leaves an angle or a spline's parameter alone, however
    // the curve or the surface is otherwise carried: each reads.
    for curve in [
        "3 0 0 0 0 0 1 1 0 0 0 1 0 10 5",
        "5 0 0 0 0 0 1 1 0 0 0 1 0 10 5",
        "7 0 0 1 2 2 0 0 0 10 0 0 0 2 10 2",
    ] {
        ogeom_io::brep::read(&scaled_square(curve, "2", false), T)
            .unwrap_or_else(|e| panic!("{curve}: {e}"));
    }
    ogeom_io::brep::read(
        &on(
            scaled_square(line, "2", true),
            "5 0 0 0 0 0 1 1 0 0 0 1 0 10 2",
        ),
        T,
    )
    .unwrap();

    // A window a trim leaves open is the carrier's own end, and a scaling
    // carries it to a number that is no end: a plane trimmed open and
    // placed at a scale is refused, a chart stated on it or none.
    for k in ["0.5", "2"] {
        let refused = refusal(&on(chartless(scaled_square(line, k, true)), &open_plane));
        assert!(
            refused.contains("placement 1 scales surface 1, which a trim leaves open"),
            "{k}: {refused}"
        );
    }
    // A window a trim states is a length, and scaled with the plane: with
    // no chart stated on it, the plane trimmed to fifty each way reads at
    // half its size trimmed to twenty-five, written and read back alike.
    let window = |model: &Model, face: &Shape| {
        let ogeom_topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
            panic!("the square is a face");
        };
        ogeom_geom::Surface::domain(model.geometry().surface(data.surface).unwrap())
    };
    let text = on(
        chartless(scaled_square(line, "0.5", true)),
        &format!("10 -50 50 -50 50\n{plane}"),
    );
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    assert_eq!(window(&model, &face), ((-25.0, 25.0), (-25.0, 25.0)));
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    assert!(written.contains("\n10 -25 25 -25 25\n"), "{written}");
    let (again, back) = ogeom_io::brep::read(&written, T).unwrap();
    assert_eq!(window(&again, &back), ((-25.0, 25.0), (-25.0, 25.0)));

    // An edge's range is stated on its curve wherever the edge is placed.
    // A wire that places a line at a scale, or a face its wire, leaves
    // the range naming another stretch of the line placed: with no chart
    // stated for it there, none is taken from the plane, and the edge is
    // refused; with one stated, it is refused as stated apart from its
    // surface.
    let bare = square("1 0 0 1 0", line, ("0", "10")).replace("Locations 0\n", "Locations 1\n");
    let twice = bare.replace("\nCurve2ds", &format!("\n{}Curve2ds", uniform("2")));
    assert_ne!(twice, bare);
    let in_wire = twice.replace("+8 0 +6 0 +4 0 +3 0 *", "+8 1 +6 0 +4 0 +3 0 *");
    let in_face = twice.replace("\n+2 0 *\n", "\n+2 1 *\n");
    for text in [&in_wire, &in_face] {
        assert_ne!(*text, twice);
        let refused = refusal(text);
        assert!(
            refused.contains("an edge's placement in its face scales its curve"),
            "{refused}"
        );
    }
    // (The chart is named where the surface is seen from the edge: back
    // through the wire's scaling.)
    let seen = in_face
        .replace("Locations 1\n", "Locations 2\n")
        .replace("\nCurve2ds", "\n2 1 -1 0\nCurve2ds");
    let mut stated = seen.clone();
    for chart in 1..=4 {
        stated = stated.replace(
            &format!("\n2 {chart} 1 0 0 10\n"),
            &format!("\n2 {chart} 1 2 0 10\n"),
        );
    }
    assert_ne!(stated, seen);
    let refused = refusal(&stated);
    assert!(
        refused.contains("a placement scales a face's surface"),
        "{refused}"
    );
    // The whole face placed at a scale keeps its edges and its surface
    // together, each range on its own curve: it reads, twenty by twenty.
    let whole = twice.replace("\n+1 0\n", "\n+1 1\n");
    assert_ne!(whole, twice);
    let (model, face) = ogeom_io::brep::read(&whole, T).unwrap();
    let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let area = ogeom_algo::surface_properties(&model, &face, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    // (A polygon's area, summed in doubles: as the square's of
    // `read_square`.)
    assert!((area - 400.0).abs() < 1e-9, "twenty by twenty: {area}");
}

/// A quarter band of a cone of half angle pi / 4, between the heights 0 and
/// the square root of 2, on the cone trimmed to the heights -0.5 and 2: the
/// file this crate wrote for it at 0.27.0, the trim's window and the band's
/// charts stated along the cone's axis.
const AXIAL_CONE_BAND: &str = "\
DBRep_DrawableShape

CASCADE Topology V1, (c) Matra-Datavision
Locations 0
Curve2ds 4
7 0 0  1 2 2 -1000000 0 1000000 0
 -1000000 2 1000000 2
7 0 0  1 2 2 1.5707963267948966 -707106.7811865476 1.5707963267948966 707106.7811865476
 -1000000 2 1000000 2
7 0 0  1 2 2 -1000000 1.4142135623730951 1000000 1.4142135623730951
 -1000000 2 1000000 2
7 0 0  1 2 2 0 -707106.7811865476 0 707106.7811865476
 -1000000 2 1000000 2
Curves 4
2 0 0 0 0 0 1 1 0 0 0 1 0 10
1 0 10 0 0 0.7071067811865476 0.7071067811865476
2 0 0 1.4142135623730951 0 0 1 1 0 0 0 1 0 11.414213562373096
1 10 0 0 0.7071067811865476 0 0.7071067811865476
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
10 0 6.283185307179586 -0.5 2
3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.7853981633974483
Triangulations 0

TShapes 10
Ve
1e-7
10 0 0
0 0

0001000
*
Ve
1e-7
0 10 0
0 0

0001000
*
Ed
 1e-7 1 1 0
1 1 0 0 1.5707963267948966
2 1 1 0 0 1.5707963267948966
0

0001000
+10 0 -9 0 *
Ve
1e-7
0 11.414213562373096 1.4142135623730951
0 0

0001000
*
Ed
 1e-7 1 1 0
1 2 0 0 2
2 2 1 0 0 2
0

0001000
+9 0 -7 0 *
Ve
1e-7
11.414213562373096 0 1.4142135623730951
0 0

0001000
*
Ed
 1e-7 1 1 0
1 3 0 0 1.5707963267948966
2 3 1 0 0 1.5707963267948966
0

0001000
+5 0 -7 0 *
Ed
 1e-7 1 1 0
1 4 0 0 2
2 4 1 0 0 2
0

0001000
+10 0 -5 0 *
Wi


0001000
+8 0 +6 0 -4 0 -3 0 *
Fa
0 1e-7 1 0

0001000
+2 0 *

+1 0
";

#[test]
fn a_placement_is_raised_to_a_power_by_squaring_up_to_a_bound() {
    // A composed placement raises a factor to a whole power, either way,
    // taken by repeated squaring: a line moved 2^-31 along x, 2^31 - 1
    // times over, ends one short of that step further. (Translations by
    // powers of two: the sums are exact.) A placement named again beside
    // itself is one factor at the sum of its powers: raised to 2^53 and
    // straight back, it moves the line by what is left, to the digit.
    let table = |step: &str, factors: &str| {
        scaled_square("1 0 0 0 1 0 0", "2", false)
            .replace(
                "Locations 1\n1\n2 0 0 0\n0 2 0 0\n0 0 2 0\n",
                &format!("Locations 2\n1\n1 0 0 {step}\n0 1 0 0\n0 0 1 0\n2 1 {factors} 0\n"),
            )
            .replacen("\n1 1 1 0 10\n", "\n1 1 2 0 10\n", 1)
    };
    let step = 0.5_f64.powi(31);
    for (by, power, moved) in [
        ("4.656612873077393e-10", "2147483647", 1.0 - step),
        ("4.656612873077393e-10", "-2147483647", step - 1.0),
        ("0.5", "-6", -3.0),
        ("3", "1 1 9007199254740992 1 -9007199254740992", 3.0),
        ("3", "4611686018427387904 1 -4611686018427387904 1 1", 3.0),
        ("3", "5 1 -5", 0.0),
    ] {
        let (model, face) = ogeom_io::brep::read(&table(by, power), T).unwrap();
        let image = Point::new(10.0 + moved, 0.0, 0.0);
        assert!(
            edge_ends(&model, &face).contains(&image),
            "{power}: {:?}",
            edge_ends(&model, &face)
        );
    }
    // The format bounds a power by nothing but the integer it is written
    // as. Past what one entry of a chain of datums holds the placement is
    // refused by name, down to the lowest whole number there is and up to
    // the highest, alone or as the sum of two.
    for power in [
        "2147483648",
        "-2147483648",
        "1099511627776",
        "9223372036854775807",
        "-9223372036854775808",
        "2147483647 1 1",
        "9223372036854775807 1 9223372036854775807",
    ] {
        let refused = ogeom_io::brep::read(&table("1", power), T)
            .unwrap_err()
            .construction();
        assert!(
            refused.contains("raises placement 1 to the power"),
            "{power}: {refused}"
        );
    }
}

#[test]
fn a_composed_placement_keeps_its_factors_while_a_chain_holds_them() {
    // A placement composed of others is kept as the chain of their
    // datums, so nothing is added to the model for it, while the chain is
    // no longer than 64; past that it is one datum more, at the product.
    // Two translations, along x by 1 and by 2, named in turn: 32 times
    // round is a chain of 64, one more factor one of 65. Named beside
    // itself, a placement is one entry at the sum of the powers, a sum of
    // nought being no entry at all and leaving its neighbours beside one
    // another.
    let table = |factors: &str| {
        scaled_square("1 0 0 0 1 0 0", "2", false)
            .replace(
                "Locations 1\n1\n2 0 0 0\n0 2 0 0\n0 0 2 0\n",
                &format!(
                    "Locations 3\n1\n1 0 0 1\n0 1 0 0\n0 0 1 0\n\
                     1\n1 0 0 2\n0 1 0 0\n0 0 1 0\n2 {factors}0\n"
                ),
            )
            .replacen("\n1 1 1 0 10\n", "\n1 1 3 0 10\n", 1)
    };
    let turns = |n: usize| "1 1 2 1 ".repeat(n);
    for (factors, moved, datums) in [
        ("1 1 2 1 ".to_string(), 3.0, 2),
        (turns(32), 96.0, 2),
        (format!("{}1 1 ", turns(32)), 97.0, 3),
        (turns(33), 99.0, 3),
        ("1 40 1 -39 2 7 2 -6 ".to_string(), 3.0, 2),
        ("1 1 1 -1 2 1 2 -1 ".to_string(), 0.0, 2),
        ("1 1000 2 1 1 -1000 ".to_string(), 2.0, 2),
        (
            "1 9007199254740993 2 1 2 -1 1 -9007199254740992 ".to_string(),
            1.0,
            2,
        ),
        (
            "1 9007199254740993 2 0 1 -9007199254740992 ".to_string(),
            1.0,
            2,
        ),
    ] {
        let (model, face) = ogeom_io::brep::read(&table(&factors), T).unwrap();
        assert!(
            edge_ends(&model, &face).contains(&Point::new(10.0 + moved, 0.0, 0.0)),
            "{factors}: {:?}",
            edge_ends(&model, &face)
        );
        assert_eq!(model.datums().len(), datums, "{factors}");
    }
}

#[test]
fn a_turn_too_small_to_place_alone_still_turns_raised_to_a_power() {
    // A turn of 5e-13 is read as no placement at all; two thousand million
    // of them are a turn of a milliradian, which carries the end of the
    // edge from (10, 0, 0) to ten times its cosine and sine.
    let (turn, power) = (5e-13_f64, 2_000_000_000_i32);
    let text = scaled_square("1 0 0 0 1 0 0", "2", false)
        .replace(
            "Locations 1\n1\n2 0 0 0\n0 2 0 0\n0 0 2 0\n",
            &format!("Locations 2\n1\n1 -{turn:e} 0 0\n{turn:e} 1 0 0\n0 0 1 0\n2 1 {power} 0\n"),
        )
        .replacen("\n1 1 1 0 10\n", "\n1 1 2 0 10\n", 1);
    let (model, face) = ogeom_io::brep::read(&text, T).unwrap();
    let (sin, cos) = (turn * f64::from(power)).sin_cos();
    let end = Point::new(10.0 * cos, 10.0 * sin, 0.0);
    let ends = edge_ends(&model, &face);
    assert!(
        ends.iter().any(|p| p.distance(end) <= 1e-9),
        "{end:?} in {ends:?}"
    );
    assert_eq!(model.datums().len(), 1);
}

#[test]
fn a_placement_sheared_by_the_shapes_it_is_nested_in_is_refused() {
    // A placement's rows may be written a part in a thousand million off
    // orthonormal. A shape placed by it twice over, by the face above its
    // wire and by the wire above its edges, is placed by rows twice as far
    // off, past what a placement may be: the product is judged where it is
    // taken, outside the table as within it.
    let nested = |levels: &str| {
        let text = shell_scaled_square("2");
        let mut placed = text
            .replace(
                "Locations 2\n1\n2 0 0 0\n0 2 0 0\n0 0 2 0\n2  1 -1 0\n",
                "Locations 1\n1\n1 6e-10 0 0\n0 1 0 0\n0 0 1 0\n",
            )
            .replace("+2 1 *", "+2 0 *")
            .replace("+3 0 *", levels)
            .replace("+9 2 +7 2 +5 2 +4 2 *", "+9 1 +7 1 +5 1 +4 1 *")
            .replace("\n0 1e-07 1 1\n", "\n0 1e-07 1 0\n");
        for chart in 1..=4 {
            placed = placed.replace(
                &format!("\n2 {chart} 1 1 0 10\n"),
                &format!("\n2 {chart} 1 0 0 10\n"),
            );
        }
        assert_ne!(placed, text);
        placed
    };
    ogeom_io::brep::read(&nested("+3 0 *"), T).unwrap();
    let refused = ogeom_io::brep::read(&nested("+3 1 *"), T)
        .unwrap_err()
        .construction();
    assert!(refused.contains("must be orthonormal"), "{refused}");
}

#[test]
fn a_placement_scaling_a_length_far_from_its_origin_is_refused_by_name() {
    // A scaling carries a stretch of a line to other parameters even where
    // it keeps its length to the digit: [1e8, 1e8 + 1] at a scale five
    // parts in a thousand million from one is carried half a unit along,
    // its width unchanged in doubles. The parameter is rescaled all the
    // same, and the placement refused as any that scales a length.
    let far = "8 100000000 100000001\n1 0 0 0 1 0 0";
    let text = scaled_square(far, "1.000000005", false).replacen(
        "\n1 1 1 0 10\n",
        "\n1 1 1 100000000 100000001\n",
        1,
    );
    let refused = ogeom_io::brep::read(&text, T).unwrap_err().construction();
    assert!(refused.contains("placement 1 scales curve 1"), "{refused}");
}

#[test]
fn a_trimmed_cone_stated_along_its_axis_reads_as_written_when_asked() {
    use ogeom_geom::Surface as _;
    use ogeom_io::brep::{ConeTrims, read_with_cone_trims};
    let band = |model: &Model, face: &Shape| {
        let ogeom_topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
            panic!("the band is a face");
        };
        let surface = model.geometry().surface(data.surface).unwrap().clone();
        let area = ogeom_algo::surface_properties(
            model,
            face,
            ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
            T,
        )
        .unwrap()
        .mass;
        (surface, area)
    };
    // (pi / 2) times the mean radius 10 + sin(pi / 4), times the width 2.
    let expected = core::f64::consts::FRAC_PI_2 * (20.0 + 2.0_f64.sqrt());

    let (model, face, _) = read_with_cone_trims(AXIAL_CONE_BAND, T, ConeTrims::Axis).unwrap();
    let diagnosis = ogeom_algo::check(&model, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // The window is the one written, and its upper edge where the cone is
    // at the height 2: a radius of 12, the half angle being pi / 4.
    let (surface, area) = band(&model, &face);
    let (_, v) = surface.domain();
    assert_eq!(v, (-0.5, 2.0));
    let top = surface.point_at(0.0, v.1, T).unwrap();
    assert!(top.distance(Point::new(12.0, 0.0, 2.0)) < 1e-12, "{top:?}");
    // The area is read off the mesh at the chord of 1e-4 asked (1.25e-4
    // off, measured): it holds the band, and the window and the edges
    // tell the two ways of reading it apart.
    assert!((area - expected).abs() < 2e-4, "{area} against {expected}");
    // Each edge's chart lies on its curve, end to end.
    let mut charts = 0;
    for edge in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("an edge of the band has a curve");
        };
        let curve = model.geometry().curve(*curve).unwrap();
        for representation in &data.representations {
            let ogeom_topo::EdgeRepr::PCurve {
                curve: chart,
                range: over,
                surface: on,
                ..
            } = representation
            else {
                continue;
            };
            let chart = model.geometry().pcurve(*chart).unwrap();
            let on = model.geometry().surface(*on).unwrap();
            for (t, s) in [(range.0, over.0), (range.1, over.1)] {
                let uv = ogeom_geom::Curve2d::point_at(chart, s, T).unwrap();
                let lifted = ogeom_geom::Surface::point_at(on, uv.x, uv.y, T).unwrap();
                let at = curve.point_at(t, T).unwrap();
                assert!(lifted.distance(at) < 1e-9, "{lifted:?} against {at:?}");
            }
            charts += 1;
        }
    }
    assert_eq!(charts, 4);

    // A bare cone's chart runs along its ruling in every file: the band
    // on the cone itself reads the same, asked or not.
    let bare = cone_band("3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.78539816339744828");
    let (on_cone, band_on_cone, _) = read_with_cone_trims(&bare, T, ConeTrims::Axis).unwrap();
    let diagnosis = ogeom_algo::check(&on_cone, &band_on_cone, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let (_, bare_area) = band(&on_cone, &band_on_cone);
    assert!((bare_area - expected).abs() < 1e-9, "{bare_area}");

    // Written, it is stated along the ruling as the format has it, and
    // reads back the same band with nothing asked.
    let written = ogeom_io::brep::write(&model, &face, T).unwrap();
    let (again, back) = ogeom_io::brep::read(&written, T).unwrap();
    let diagnosis = ogeom_algo::check(&again, &back, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let (surface, area) = band(&again, &back);
    let (_, back_v) = surface.domain();
    assert!(
        (back_v.0 - v.0).abs() < 1e-12 && (back_v.1 - v.1).abs() < 1e-12,
        "{back_v:?}"
    );
    assert!((area - expected).abs() < 2e-4, "{area} against {expected}");

    // An offset cone's charts are stated the same way. Along the axis
    // they read as stated, the band's upper edge at the height the square
    // root of 2; along the ruling, at that length, the height 1.
    let offset = AXIAL_CONE_BAND.replace("10 0 6.283185307179586 -0.5 2\n", "11 0.5\n");
    assert_ne!(offset, AXIAL_CONE_BAND);
    let top = |trims: ConeTrims| {
        let (model, face, _) = read_with_cone_trims(&offset, T, trims).unwrap();
        let mut top = f64::NEG_INFINITY;
        for edge in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            for representation in &data.representations {
                if let ogeom_topo::EdgeRepr::PCurve { curve, range, .. } = representation {
                    let chart = model.geometry().pcurve(*curve).unwrap();
                    for t in [range.0, range.1] {
                        top = top.max(ogeom_geom::Curve2d::point_at(chart, t, T).unwrap().y);
                    }
                }
            }
        }
        top
    };
    // (A chart line read over a million each way is evaluated to 1e-10.)
    let (axial, ruled) = (top(ConeTrims::Axis), top(ConeTrims::Ruling));
    assert!((axial - 2.0_f64.sqrt()).abs() < 1e-9, "{axial}");
    assert!((ruled - 1.0).abs() < 1e-9, "{ruled}");

    // Read as the format states a cone's trim, the same file is another
    // surface: its window shorter by the cosine of the half angle.
    let (model, face) = ogeom_io::brep::read(AXIAL_CONE_BAND, T).unwrap();
    let (surface, _) = band(&model, &face);
    let (_, v) = surface.domain();
    let c = core::f64::consts::FRAC_1_SQRT_2;
    assert!(
        (v.0 + 0.5 * c).abs() < 1e-12 && (v.1 - 2.0 * c).abs() < 1e-12,
        "{v:?}"
    );
}

#[test]
fn a_cone_trimmed_at_the_window_it_is_read_over_survives_a_write_and_a_read() {
    use ogeom_io::brep::{ConeTrims, read_with_cone_trims};
    // A cone is read over a window of a billion each way along its axis,
    // and a trim may state a bound on that very number: a bound it stays,
    // written along the ruling and read back along the axis, at half
    // angles where the two roundings do not cancel. The first is 26
    // degrees.
    let window = |model: &Model, face: &Shape| {
        let ogeom_topo::NodeData::Face(data) = model.node(face).unwrap().data() else {
            panic!("the band is a face");
        };
        ogeom_geom::Surface::domain(model.geometry().surface(data.surface).unwrap()).1
    };
    // Written and read back, each bound is the one written to two
    // roundings by the cosine and at most a float's step: two parts in
    // two to the fifty-second of it, and never past the window.
    let reads_back = |model: &Model, face: &Shape, what: &str| {
        let before = window(model, face);
        let written = ogeom_io::brep::write(model, face, T).unwrap();
        assert!(!written.contains("2e100"), "{what}: {written}");
        let (again, back) =
            ogeom_io::brep::read(&written, T).unwrap_or_else(|e| panic!("{what}: {e}"));
        let after = window(&again, &back);
        for (was, is) in [(before.0, after.0), (before.1, after.1)] {
            assert!(
                (is - was).abs() <= 2.0 * f64::EPSILON * was.abs() && is.abs() <= 1e9,
                "{what}: {before:?} against {after:?}"
            );
        }
        // And a bound still: written again, it is no end left open.
        let rewritten = ogeom_io::brep::write(&again, &back, T).unwrap();
        assert!(!rewritten.contains("2e100"), "{what}: {rewritten}");
    };
    let all = "0 6.2831853071795862";
    for angle in [0.453_785_605_518_525_7, 0.4, 0.7436, 1.1, 1.3468] {
        let cone = format!("3 0 0 0 0 0 1 1 0 0 0 1 0 10 {angle:?}");
        // Stated along the axis, as an earlier writer states it, a bound
        // at a billion is read as the bound it is.
        for (lo, hi) in [(-1e9, 1e9), (-5.0, 1e9), (-1e9, 5.0)] {
            let text = cone_band(&format!("10 {all} {lo:?} {hi:?}\n{cone}"));
            let (model, face, _) = read_with_cone_trims(&text, T, ConeTrims::Axis).unwrap();
            assert_eq!(window(&model, &face), (lo, hi), "half angle {angle}");
            reads_back(&model, &face, &format!("half angle {angle}, [{lo}, {hi}]"));
        }
        // And a cone held clear of a bound at a billion each way, as one
        // is read beneath such a bound, is written with both.
        let (mut model, face) = ogeom_io::brep::read(&cone_band(&cone), T).unwrap();
        let (id, surface) = model.geometry().surfaces().next().unwrap();
        let ogeom_geom::SurfaceGeometry::Cone(bare) = surface.clone() else {
            panic!("the band lies on a cone");
        };
        let clear = ((-1e9_f64).next_down(), 1e9_f64.next_up());
        let carrier = ogeom_geom::ConeSurface::new(bare.cone(), clear).unwrap();
        let trimmed = ogeom_geom::TrimmedSurface::new(
            carrier.into(),
            (0.0, core::f64::consts::TAU),
            (-1e9, 1e9),
            T,
        )
        .unwrap();
        *model.geometry_mut().surface_mut(id).unwrap() =
            ogeom_geom::SurfaceGeometry::Trimmed(Box::new(trimmed));
        reads_back(&model, &face, &format!("half angle {angle}, held clear"));
    }
}

#[test]
fn a_periodic_spline_whose_steps_are_lost_beside_its_period_reads() {
    // Unrolled, a periodic spline's knots run a period on past its last
    // and a period back before its first. Where a step between two knots
    // is lost beside the period, a knot laid as a number a period on would
    // round onto the period's end: with the knots 0, 1e-8, 1 and 1e9, the
    // knot 1e9 + 1e-8 is 1e9. Each end is clamped from how far the knots
    // stand from it instead, and the spline read is the one the record
    // states, at either end, at any degree and multiplicity.
    let ring = [
        (Point::new(0.0, 0.0, 0.0), 1.0),
        (Point::new(4.0, 1.0, 0.0), 1.0),
        (Point::new(3.0, 5.0, 2.0), 1.0),
        (Point::new(-1.0, 4.0, 3.0), 1.0),
        (Point::new(-2.0, 1.0, -1.0), 1.0),
    ];
    for (degree, distinct) in [
        (2, vec![(0.0, 1), (1e-8, 1), (1.0, 1), (1e9, 1)]),
        (2, vec![(-1e9, 1), (-1.0, 1), (-1e-8, 1), (0.0, 1)]),
        (1, vec![(0.0, 1), (1e-8, 1), (1e9, 1)]),
        (1, vec![(-1e9, 1), (-1e-8, 1), (0.0, 1)]),
        (3, vec![(0.0, 1), (1e-8, 1), (2e-8, 1), (3e-8, 1), (1e9, 1)]),
        (
            3,
            vec![(-1e9, 1), (-3e-8, 1), (-2e-8, 1), (-1e-8, 1), (0.0, 1)],
        ),
        (3, vec![(0.0, 2), (1e-8, 2), (1e9, 2)]),
        (3, vec![(-1e9, 2), (-1e-8, 2), (0.0, 2)]),
        // Past two to the fifty-third every other whole number is lost:
        // laid as numbers a period on, one of these knots would round onto
        // the end and one a step further on.
        (
            3,
            vec![
                (0.0, 1),
                (1.0, 1),
                (2.0, 1),
                (3.0, 1),
                (9_007_199_254_740_992.0, 1),
            ],
        ),
        (
            3,
            vec![
                (-9_007_199_254_740_992.0, 1),
                (-3.0, 1),
                (-2.0, 1),
                (-1.0, 1),
                (0.0, 1),
            ],
        ),
    ] {
        let (lo, hi) = (distinct[0].0, distinct[distinct.len() - 1].0);
        let base: Vec<f64> = distinct[..distinct.len() - 1]
            .iter()
            .flat_map(|&(k, m)| std::iter::repeat_n(k, m))
            .collect();
        let ring = &ring[..base.len()];
        let poles: Vec<String> = ring
            .iter()
            .map(|(p, _)| format!("{:e} {:e} {:e}", p.x, p.y, p.z))
            .collect();
        let knots: Vec<String> = distinct.iter().map(|(k, m)| format!("{k:e} {m}")).collect();
        let record = format!(
            "7 0 1 {degree} {} {} {} {}",
            ring.len(),
            distinct.len(),
            poles.join(" "),
            knots.join(" ")
        );
        let (model, _) = ogeom_io::brep::read(&lone_curve(&record), T)
            .unwrap_or_else(|e| panic!("{record}: {e}"));
        let (_, curve) = model.geometry().curves().next().unwrap();
        assert_eq!(curve.domain(), (lo, hi), "{record}");
        // At every knot, and between each two that follow one another;
        // the period's end is its start.
        let mut us = vec![lo, hi];
        for pair in distinct.windows(2) {
            let (a, b) = (pair[0].0, pair[1].0);
            us.extend([a, a + 0.25 * (b - a), a + 0.5 * (b - a), a + 0.75 * (b - a)]);
        }
        for u in us {
            let read = curve.point_at(u, T).unwrap();
            let stated = periodic_de_boor(
                ring,
                (&base, distinct[0].1),
                (lo, hi),
                degree,
                nearer_end(lo, hi, u),
            );
            assert!(
                read.distance(stated) < 1e-9,
                "{record} at {u}: {read:?} against {stated:?}"
            );
        }
    }
}

#[test]
fn a_periodic_spline_closes_at_its_seam_however_its_knots_are_spaced() {
    // A periodic spline's period ends where it starts, whatever its knots:
    // a step between two of them far narrower than the period, at either
    // end, or knots so far out that every other whole number is lost. The
    // clamped spline read ends on its first point, and is the record's
    // spline at every knot and between each two.
    let ring = [
        (Point::new(0.0, 0.0, 0.0), 1.0),
        (Point::new(4.0, 1.0, 0.0), 1.0),
        (Point::new(3.0, 5.0, 2.0), 1.0),
        (Point::new(-1.0, 4.0, 3.0), 1.0),
        (Point::new(-2.0, 1.0, -1.0), 1.0),
    ];
    let far = 9_007_199_254_740_992.0_f64;
    for (degree, knots) in [
        (2, vec![0.0, 5e-8, 1e9_f64.next_down(), 1e9]),
        (2, vec![0.0, 5e-8, 999_999_999.999, 1e9]),
        (2, vec![-1e9, (-1e9_f64).next_up(), -5e-8, 0.0]),
        (2, vec![far - 3.0, far - 2.0, far - 1.0, far]),
        (2, vec![-far, 1.0 - far, 2.0 - far, 3.0 - far]),
        (3, vec![far - 5.0, far - 3.0, far - 2.0, far]),
        (3, vec![0.0, 5e-8, 1e-7, 1e9_f64.next_down(), 1e9]),
        (4, vec![0.0, 1e-8, 2e-8, 3e-8, 4e-8, 1e9]),
    ] {
        let (lo, hi) = (knots[0], knots[knots.len() - 1]);
        let base = &knots[..knots.len() - 1];
        let ring = &ring[..base.len()];
        let poles: Vec<String> = ring
            .iter()
            .map(|(p, _)| format!("{:e} {:e} {:e}", p.x, p.y, p.z))
            .collect();
        let stated: Vec<String> = knots.iter().map(|k| format!("{k:e} 1")).collect();
        let record = format!(
            "7 0 1 {degree} {} {} {} {}",
            ring.len(),
            knots.len(),
            poles.join(" "),
            stated.join(" ")
        );
        let (model, _) = ogeom_io::brep::read(&lone_curve(&record), T)
            .unwrap_or_else(|e| panic!("{record}: {e}"));
        let (_, curve) = model.geometry().curves().next().unwrap();
        assert_eq!(curve.domain(), (lo, hi), "{record}");
        let (start, end) = (
            curve.point_at(lo, T).unwrap(),
            curve.point_at(hi, T).unwrap(),
        );
        assert!(
            start.distance(end) < 1e-12,
            "{record}: the seam gapes by {}",
            start.distance(end)
        );
        // (A blend of a few poles of size five, in doubles.)
        let mut us = vec![lo, hi];
        for pair in knots.windows(2) {
            us.extend([pair[0], f64::midpoint(pair[0], pair[1])]);
        }
        for u in us {
            let read = curve.point_at(u, T).unwrap();
            let stated = periodic_de_boor(ring, (base, 1), (lo, hi), degree, nearer_end(lo, hi, u));
            assert!(
                read.distance(stated) < 1e-9,
                "{record} at {u}: {read:?} against {stated:?}"
            );
        }
    }
}

#[test]
fn what_the_writer_nests_the_reader_reads() {
    // The reader counts the trims and offsets a record sits under, a
    // sweep's curve from its surface's count on, and refuses past 32. The
    // writer keeps the same count: a model nested deeper is refused there,
    // by the same name, rather than written to a file that does not read.
    use ogeom_geom::{Curve, PlanarCurve, SurfaceGeometry};
    let (mut model, face) = read_square(&square("1 0 0 1 0", "1 0 0 0 1 0 0", ("0", "10")));
    let (id, _) = model.geometry().surfaces().next().unwrap();
    let x = ogeom_math::Axis::new(Point::ORIGIN, ogeom_math::Direction::X);
    let z = ogeom_math::Direction::Z;
    // A sweep of a line under `curves` trims or offsets, itself under
    // `surfaces` trims or offsets.
    let nested = |curves: usize, surfaces: usize, offsets: bool, turned: bool| {
        let mut curve: Curve = ogeom_geom::LineCurve::over(x, 0.0, 10.0).unwrap().into();
        for _ in 0..curves {
            curve = if offsets {
                Curve::Offset(Box::new(
                    ogeom_geom::OffsetCurve::new(curve, 0.01, z).unwrap(),
                ))
            } else {
                Curve::Trimmed(Box::new(
                    ogeom_geom::TrimmedCurve::new(curve, 0.0, 10.0, T).unwrap(),
                ))
            };
        }
        let mut surface: SurfaceGeometry = if turned {
            let about = ogeom_math::Axis::new(Point::new(0.0, -5.0, 0.0), ogeom_math::Direction::X);
            ogeom_geom::RevolutionSurface::new(curve, about, 1.0)
                .unwrap()
                .into()
        } else {
            ogeom_geom::ExtrusionSurface::over(curve, ogeom_math::Direction::Y, (-1e6, 1e6))
                .unwrap()
                .into()
        };
        for _ in 0..surfaces {
            let (u, v) = ogeom_geom::Surface::domain(&surface);
            surface = if offsets {
                SurfaceGeometry::Offset(Box::new(
                    ogeom_geom::OffsetSurface::new(surface, 0.01).unwrap(),
                ))
            } else {
                SurfaceGeometry::Trimmed(Box::new(
                    ogeom_geom::TrimmedSurface::new(surface, u, v, T).unwrap(),
                ))
            };
        }
        surface
    };
    let held = |model: &Model, reads: bool, what: &str| match ogeom_io::brep::write(model, &face, T)
    {
        Ok(written) => {
            assert!(reads, "{what}");
            ogeom_io::brep::read(&written, T).unwrap_or_else(|e| panic!("{what}: {e}"));
        }
        Err(refused) => {
            assert!(!reads, "{what}: {refused}");
            assert!(
                refused.to_string().contains("nested more than 32 deep"),
                "{what}: {refused}"
            );
        }
    };
    for offsets in [false, true] {
        for turned in [false, true] {
            for (curves, surfaces, reads) in [
                (32, 0, true),
                (0, 32, true),
                (16, 16, true),
                (33, 0, false),
                (0, 33, false),
                (16, 17, false),
                (17, 16, false),
            ] {
                *model.geometry_mut().surface_mut(id).unwrap() =
                    nested(curves, surfaces, offsets, turned);
                let what = format!("{curves} and {surfaces} deep, {offsets}, {turned}");
                held(&model, reads, &what);
            }
        }
    }
    // An edge's own curve, read 32 deep, is written 32 deep and reads.
    let deep = format!("{}1 0 0 0 1 0 0", "8 0 10\n".repeat(32));
    let (read, square_face) = read_square(&square("1 0 0 1 0", &deep, ("0", "10")));
    let written = ogeom_io::brep::write(&read, &square_face, T).unwrap();
    assert_eq!(written.matches("\n8 0 10").count(), 32, "{written}");
    read_square(&written);

    // And a chart curve's own.
    *model.geometry_mut().surface_mut(id).unwrap() = nested(0, 0, false, false);
    let (chart_id, chart) = model.geometry().pcurves().next().unwrap();
    let chart = chart.clone();
    for offsets in [false, true] {
        for (depth, reads) in [(32, true), (33, false)] {
            let mut nested = chart.clone();
            for _ in 0..depth {
                nested = if offsets {
                    PlanarCurve::Offset(Box::new(ogeom_geom::Offset2d::new(nested, 0.01).unwrap()))
                } else {
                    PlanarCurve::Trimmed(Box::new(
                        ogeom_geom::Trimmed2d::new(nested, 0.0, 10.0, T).unwrap(),
                    ))
                };
            }
            *model.geometry_mut().pcurve_mut(chart_id).unwrap() = nested;
            held(&model, reads, &format!("a chart {depth} deep, {offsets}"));
        }
    }
}

mod drawn {
    use super::*;
    use ogeom_geom::{Curve, PlanarCurve};
    use proptest::prelude::*;

    fn point() -> impl Strategy<Value = Point> {
        (-10.0..10.0, -10.0..10.0, -10.0..10.0).prop_map(|(x, y, z)| Point::new(x, y, z))
    }

    proptest! {
        #![proptest_config(ProptestConfig {
            cases: 512,
            ..ProptestConfig::default()
        })]

        /// A Bezier record of any degree the format allows, rational or
        /// not, reads as the curve its poles define at every parameter.
        #[test]
        fn a_bezier_record_reads_as_its_poles_define_it(
            poles in proptest::collection::vec((point(), 0.5..2.0), 2..9),
            rational in any::<bool>(),
            ts in proptest::collection::vec(0.0..=1.0, 8),
        ) {
            let poles: Vec<(Point, f64)> = poles
                .into_iter()
                .map(|(p, w)| (p, if rational { w } else { 1.0 }))
                .collect();
            let written: Vec<String> = poles
                .iter()
                .map(|(p, w)| {
                    if rational {
                        format!("{:e} {:e} {:e} {:e}", p.x, p.y, p.z, w)
                    } else {
                        format!("{:e} {:e} {:e}", p.x, p.y, p.z)
                    }
                })
                .collect();
            let record = format!(
                "6 {} {} {}",
                u8::from(rational),
                poles.len() - 1,
                written.join(" ")
            );
            let (model, _) = ogeom_io::brep::read(&lone_curve(&record), T).unwrap();
            let (_, curve) = model.geometry().curves().next().unwrap();
            prop_assert_eq!(curve.domain(), (0.0, 1.0));
            for t in ts.into_iter().chain([0.0, 1.0]) {
                let (read, expected) = (curve.point_at(t, T).unwrap(), casteljau(&poles, t));
                // (Poles within 18 of the origin, blended in doubles either
                // way: a few hundred ulps of that at the most.)
                prop_assert!(read.distance(expected) < 1e-12, "t = {t}: {read:?} against {expected:?}");
            }
        }

        /// A periodic spline record of any degree, knot spacing and
        /// multiplicities, rational or not, in space or in a chart, reads
        /// over the period it states as the curve its knots and its ring of
        /// poles define.
        #[test]
        fn a_periodic_spline_record_reads_as_its_ring_defines_it(
            degree in 1usize..=9,
            knots in proptest::collection::vec((0.1..2.0, 1usize..=4), 1..7),
            start in -5.0..5.0,
            ring in proptest::collection::vec((point(), 0.5..2.0), 24),
            rational in any::<bool>(),
            chart in any::<bool>(),
            us in proptest::collection::vec(0.0..=1.0, 12),
        ) {
            // One period's knots, the closing one left out, each at a
            // multiplicity up to the degree; the closing knot at the
            // first's.
            let mut distinct = Vec::new();
            let mut at = start;
            for &(gap, m) in &knots {
                distinct.push((at, m.min(degree)));
                at += gap;
            }
            let (lo, hi, period) = (start, at, at - start);
            let base: Vec<f64> = distinct
                .iter()
                .flat_map(|&(v, m)| std::iter::repeat_n(v, m))
                .collect();
            // Six knots at most, each at most the degree's multiplicity,
            // so the drawn ring always holds as many poles as they call for.
            let ring: Vec<(Point, f64)> = ring[..base.len()]
                .iter()
                .map(|&(p, w)| {
                    let p = if chart { Point::new(p.x, p.y, 0.0) } else { p };
                    (p, if rational { w } else { 1.0 })
                })
                .collect();
            distinct.push((hi, distinct[0].1));
            let written_poles: Vec<String> = ring
                .iter()
                .map(|(p, w)| {
                    let at = if chart {
                        format!("{:e} {:e}", p.x, p.y)
                    } else {
                        format!("{:e} {:e} {:e}", p.x, p.y, p.z)
                    };
                    if rational { format!("{at} {w:e}") } else { at }
                })
                .collect();
            let written_knots: Vec<String> = distinct
                .iter()
                .map(|(v, m)| format!("{v:e} {m}"))
                .collect();
            let record = format!(
                "7 {} 1 {degree} {} {} {} {}",
                u8::from(rational),
                ring.len(),
                distinct.len(),
                written_poles.join(" "),
                written_knots.join(" ")
            );
            let file = if chart { lone_chart(&record) } else { lone_curve(&record) };
            let (model, _) = ogeom_io::brep::read(&file, T).map_err(|e| TestCaseError::fail(format!("{record}: {e:?}")))?;
            let at = |u: f64| -> Point {
                if chart {
                    let (_, curve) = model.geometry().pcurves().next().unwrap();
                    let q = ogeom_geom::Curve2d::point_at(curve, u, T).unwrap();
                    Point::new(q.x, q.y, 0.0)
                } else {
                    let (_, curve) = model.geometry().curves().next().unwrap();
                    curve.point_at(u, T).unwrap()
                }
            };
            let (a, b) = if chart {
                ogeom_geom::Curve2d::domain(model.geometry().pcurves().next().unwrap().1)
            } else {
                model.geometry().curves().next().unwrap().1.domain()
            };
            prop_assert!((a - lo).abs() < 1e-12 && (b - hi).abs() < 1e-12, "{:?}", (a, b));
            // Clamped: each end knot at the order, on the period's end.
            let knots = if chart {
                let Some((_, PlanarCurve::BSpline(b))) = model.geometry().pcurves().next() else {
                    panic!("a chart spline");
                };
                b.knots().knots().to_vec()
            } else {
                let Some((_, Curve::BSpline(b))) = model.geometry().curves().next() else {
                    panic!("a spline");
                };
                b.knots().knots().to_vec()
            };
            let order = degree + 1;
            prop_assert!(knots[..order].iter().all(|&k| k == a), "{knots:?}");
            prop_assert!(knots[knots.len() - order..].iter().all(|&k| k == b), "{knots:?}");
            for s in us.into_iter().chain([0.0, 1.0]) {
                let u = lo + s * period;
                let read = at(u);
                let expected = periodic_de_boor(
                    &ring,
                    (&base, distinct[0].1),
                    (lo, lo + period),
                    degree,
                    (false, u - lo),
                );
                // (Knot insertion at a degree up to nine, over steps up to
                // twenty to one, costs some hundreds of ulps of a pole
                // within 18 of the origin.)
                prop_assert!(read.distance(expected) < 1e-10, "u = {u}: {read:?} against {expected:?}");
            }
        }
    }
}
