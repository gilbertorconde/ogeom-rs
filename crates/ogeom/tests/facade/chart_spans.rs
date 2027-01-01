//! Faces on surfaces of hundreds of knot spans, trimmed by curves that
//! cross every span: a band wound round a coil, a circle of many turns
//! drawn one quarter turn per span, as a spline patch along either
//! parameter and as the circle swept along a line; and a band on a cone
//! revolved from a line drawn in many spans. Each measures its closed form
//! at deflection zero, and the samples its integral takes grow as its
//! spans do, not as their square. And a drum whose side is a ring of
//! spline arcs swept along a tilted line, read back from STEP and `.brep`.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

use ogeom_algo::{MassProperties, chart_samples_counted, surface_properties, volume_properties};
use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineCurve, BSplineSurface, Curve, Curve2d as _, CurveOnSurface, ExtrusionSurface,
    PlanarCurve, PlaneSurface, Reversible as _, RevolutionSurface, Surface as _, SurfaceGeometry,
    Trig2d,
};
use ogeom_math::{
    Axis, ControlGrid, Direction, Frame, KnotVector, Plane, Point, Point2, Transform, Transform2,
    Vector, Vector2, Weighted,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{
    EdgeData, EdgeRepr, Location, Model, Shape, ShapeType, VertexData, explore_unique,
};

const T: Tolerances = Tolerances::millimetres();

/// The chart line from `a` to `b` over `[0, 1]`.
fn line(a: (f64, f64), b: (f64, f64)) -> PlanarCurve {
    BSpline2d::new(
        KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
        vec![Point2::new(a.0, a.1), Point2::new(b.0, b.1)],
        T,
    )
    .unwrap()
    .into()
}

/// The face of `surface` inside the chart polygon `corners`, each side an
/// edge whose curve is the side on the surface.
fn face(m: &mut Model, surface: &SurfaceGeometry, corners: &[(f64, f64)]) -> Shape {
    let id = m.geometry_mut().add_surface(surface.clone());
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|&(u, v)| m.add_vertex(VertexData::new(surface.point_at(u, v, T).unwrap())))
        .collect();
    let mut edges = Vec::new();
    for k in 0..corners.len() {
        let chart = line(corners[k], corners[(k + 1) % corners.len()]);
        let range = chart.domain();
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
            chart.clone(),
            surface.clone(),
        )));
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(1e-7).unwrap();
        let curve = m.geometry_mut().add_curve(curve);
        let pcurve = m.geometry_mut().add_pcurve(chart);
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range,
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range,
        });
        let ends = [
            vertices[k].clone(),
            vertices[(k + 1) % corners.len()].clone(),
        ];
        edges.push(m.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(m, &edges, T).unwrap().shape;
    ogeom_algo::make_face_on(m, id, &[wire], T).unwrap().shape
}

/// The face's area at deflection zero and the samples its integral took.
fn measured(m: &Model, face: &Shape) -> (MassProperties, usize) {
    let (got, samples) =
        chart_samples_counted(|| surface_properties(m, face, Deflection::default(), T));
    (got.unwrap(), samples)
}

/// Checks `got` is exact, of `want` to a share `within`.
fn holds(case: &str, got: &MassProperties, want: f64, within: f64) {
    assert!(
        got.deflection == 0.0 && (got.mass - want).abs() <= within * want,
        "{case}: {} against {want}, at a deflection of {}",
        got.mass,
        got.deflection
    );
}

/// A circle of radius `r` round the `z` axis, wound `spans / 4` times: a
/// rational quadratic of one quarter turn per unit of its parameter, each
/// quarter between double knots.
fn coil(r: f64, spans: usize) -> BSplineCurve {
    let mut knots = vec![0.0; 3];
    for k in 1..spans {
        let k = f64::from(u32::try_from(k).unwrap());
        knots.extend([k, k]);
    }
    let end = f64::from(u32::try_from(spans).unwrap());
    knots.extend([end; 3]);
    let mut poles = Vec::with_capacity(2 * spans + 1);
    for k in 0..spans {
        let a = FRAC_PI_2 * f64::from(u32::try_from(k).unwrap());
        let (s, c) = a.sin_cos();
        poles.push(Weighted::new(Point::new(r * c, r * s, 0.0), 1.0, T).unwrap());
        poles.push(
            Weighted::new(Point::new(r * (c - s), r * (s + c), 0.0), FRAC_1_SQRT_2, T).unwrap(),
        );
    }
    let a = FRAC_PI_2 * f64::from(u32::try_from(spans).unwrap());
    let (s, c) = a.sin_cos();
    poles.push(Weighted::new(Point::new(r * c, r * s, 0.0), 1.0, T).unwrap());
    BSplineCurve::rational(KnotVector::new(knots, 2).unwrap(), poles).unwrap()
}

/// The coil swept up the `z` axis to `height`, as a spline patch: along
/// `u` the coil and along `v` the sweep, its parameter over `[0, 1]`, or
/// the other way round where `across`.
fn coil_patch(coil: &BSplineCurve, height: f64, across: bool) -> SurfaceGeometry {
    let poles = coil.control_points();
    let mut net = Vec::with_capacity(2 * poles.len());
    for pole in poles {
        for z in [0.0, height] {
            net.push(Weighted {
                scaled: pole.scaled + Vector::new(0.0, 0.0, z * pole.weight),
                weight: pole.weight,
            });
        }
    }
    let grid = ControlGrid::new(net, poles.len(), 2).unwrap();
    let sweep = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    let patch = if across {
        BSplineSurface::rational(sweep, coil.knots().clone(), grid.transposed())
    } else {
        BSplineSurface::rational(coil.knots().clone(), sweep, grid)
    };
    SurfaceGeometry::BSpline(patch.unwrap())
}

/// The band on a coil of radius 5 and `spans` quarter turns from a
/// quarter turn's half in to as far from the end, a unit tall and rising
/// a unit each quarter turn, with its chart corners (along `u` the coil,
/// along `v` the height) and its area: the height times the arc.
fn coil_band(spans: usize) -> ([(f64, f64); 4], f64) {
    let end = f64::from(u32::try_from(spans).unwrap()) - 0.5;
    let corners = [(0.5, 0.0), (end, end - 0.5), (end, end + 0.5), (0.5, 1.0)];
    // A quarter turn's parameter runs symmetrically about its middle, so
    // half a unit in is an eighth of a turn.
    let arc = 5.0 * FRAC_PI_2 * (end - 0.5);
    (corners, arc)
}

/// `corners` with their coordinates exchanged, walked the other way so the
/// band stays on the same side of its walk.
fn exchanged(corners: [(f64, f64); 4]) -> Vec<(f64, f64)> {
    corners.iter().rev().map(|&(u, v)| (v, u)).collect()
}

/// A band wound round a coil of 200 and 400 spans on a spline patch, its
/// trims crossing every span, along either parameter of the patch: the
/// arc times its height, and twice the spans cost at most two and a half
/// times the samples.
#[test]
fn a_band_round_a_coil_on_a_spline_patch_measures_exactly_at_a_cost_linear_in_its_spans() {
    for across in [false, true] {
        let mut samples = Vec::new();
        for spans in [200, 400] {
            let (corners, area) = coil_band(spans);
            let height = f64::from(u32::try_from(spans).unwrap()) + 1.0;
            let surface = coil_patch(&coil(5.0, spans), height, across);
            let corners = corners.map(|(u, z)| (u, z / height));
            let corners = if across {
                exchanged(corners)
            } else {
                corners.to_vec()
            };
            let mut m = Model::new();
            let f = face(&mut m, &surface, &corners);
            let (got, taken) = measured(&m, &f);
            holds(
                &format!("{spans} spans, across {across}"),
                &got,
                area,
                1e-12,
            );
            samples.push(taken);
        }
        assert!(
            2 * samples[1] <= 5 * samples[0],
            "across {across}: samples {samples:?}"
        );
    }
}

/// A turn of 0.7 about `(1, 1, 0.3)`: no coordinate axis stays put.
fn tilt() -> Transform {
    Transform::rotation(
        Axis::new(
            Point::ORIGIN,
            Direction::from_coords(1.0, 1.0, 0.3, T).unwrap(),
        ),
        0.7,
    )
}

/// `curve` with its poles carried by `by`.
fn placed(curve: &BSplineCurve, by: &Transform) -> BSplineCurve {
    let poles = curve
        .control_points()
        .iter()
        .map(|c| Weighted::new(by.apply(c.point()), c.weight, T).unwrap())
        .collect();
    BSplineCurve::rational(curve.knots().clone(), poles).unwrap()
}

/// The same band on the coil turned off every coordinate axis and swept
/// along its turned axis, over the window `(-1e9, 1e9)` the file readers
/// give a sweep, as it stands and a thousand along the sweep: the same
/// area and the same linear cost.
#[test]
fn a_band_round_a_swept_coil_measures_exactly_at_a_cost_linear_in_its_spans() {
    let turn = tilt();
    let along = Direction::new(turn.apply_vector(Vector::new(0.0, 0.0, 1.0)), T).unwrap();
    for lift in [0.0, 1e3] {
        let mut samples = Vec::new();
        for spans in [200, 400] {
            let (corners, area) = coil_band(spans);
            let coil = placed(&coil(5.0, spans), &turn);
            let surface: SurfaceGeometry =
                ExtrusionSurface::over(Curve::BSpline(coil), along, (-1e9, 1e9))
                    .unwrap()
                    .into();
            let corners = corners.map(|(u, v)| (u, v + lift));
            let mut m = Model::new();
            let f = face(&mut m, &surface, &corners);
            let (got, taken) = measured(&m, &f);
            holds(&format!("{spans} spans, lifted {lift}"), &got, area, 1e-12);
            samples.push(taken);
        }
        assert!(
            2 * samples[1] <= 5 * samples[0],
            "lifted {lift}: samples {samples:?}"
        );
    }
}

/// The band on the turned coil of 14, 15 and 40 quarter turns standing a
/// million along its sweep, over the readers' window: its area still, to
/// the rounding of its own size. The sweep's parameter carries the
/// million; the coil's poles stay where they are.
#[test]
fn a_band_round_a_swept_coil_a_million_along_its_sweep_measures_exactly() {
    let turn = tilt();
    let along = Direction::new(turn.apply_vector(Vector::new(0.0, 0.0, 1.0)), T).unwrap();
    for spans in [14, 15, 40] {
        let (corners, area) = coil_band(spans);
        let coil = placed(&coil(5.0, spans), &turn);
        let surface: SurfaceGeometry =
            ExtrusionSurface::over(Curve::BSpline(coil), along, (-1e9, 1e9))
                .unwrap()
                .into();
        let corners = corners.map(|(u, v)| (u, v + 1e6));
        let mut m = Model::new();
        let f = face(&mut m, &surface, &corners);
        let got = surface_properties(&m, &f, Deflection::default(), T).unwrap();
        holds(&format!("{spans} spans"), &got, area, 1e-12);
    }
}

/// The face of `surface` bounded by `sides`, each a pcurve over its range
/// whose edge is the pcurve on the surface.
fn face_of(m: &mut Model, surface: &SurfaceGeometry, sides: &[(PlanarCurve, (f64, f64))]) -> Shape {
    let id = m.geometry_mut().add_surface(surface.clone());
    let vertices: Vec<Shape> = sides
        .iter()
        .map(|(chart, range)| {
            let at = chart.derivatives_at(range.0, 0, T).unwrap()[0];
            m.add_vertex(VertexData::new(surface.point_at(at.x, at.y, T).unwrap()))
        })
        .collect();
    let mut edges = Vec::new();
    for (k, (chart, range)) in sides.iter().enumerate() {
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
            chart.clone(),
            surface.clone(),
        )));
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(1e-7).unwrap();
        let curve = m.geometry_mut().add_curve(curve);
        let pcurve = m.geometry_mut().add_pcurve(chart.clone());
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range: *range,
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range: *range,
        });
        let ends = [vertices[k].clone(), vertices[(k + 1) % sides.len()].clone()];
        edges.push(m.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(m, &edges, T).unwrap().shape;
    ogeom_algo::make_face_on(m, id, &[wire], T).unwrap().shape
}

/// The chart line from `p` to `q` over `[0, 1]` written as a reversed trig
/// curve of no amplitude, over a raw domain `k` long that the line's own
/// range does not read the same way round: read at `[0, 1]` unreversed,
/// its raw parts stand up to `k - 1` times the rise further along `y`.
fn reversed_line(p: (f64, f64), q: (f64, f64), k: f64) -> (PlanarCurve, (f64, f64)) {
    let (p, q) = (Point2::new(p.0, p.1), Point2::new(q.0, q.1));
    let rise = q - p;
    let (d0, d1) = if rise.y > 0.0 {
        (0.0, k)
    } else {
        (1.0 - k, 1.0)
    };
    // Reversed, the curve reads `raw(d0 + d1 - u)`, so `raw(t)` is
    // `p + rise (d0 + d1 - t)`.
    let raw = Trig2d::new(
        p + rise * (d0 + d1),
        -rise,
        Vector2::ZERO,
        Vector2::ZERO,
        (d0, d1),
    )
    .unwrap();
    (PlanarCurve::Trig(raw).reversed(), (0.0, 1.0))
}

/// A parallelogram on a ring of 20 arcs swept along `z`, its sides chart
/// lines written as reversed trig curves (see [`reversed_line`]), over a
/// window of 20 and the readers': one arc times its height, `2 pi r / 20`.
#[test]
fn a_parallelogram_of_reversed_trig_sides_on_a_swept_ring_measures_exactly() {
    let r = 2.0;
    let want = core::f64::consts::TAU * r / 20.0;
    let corners = [(3.0, 0.0), (4.0, 0.5), (4.0, 1.5), (3.0, 1.0)];
    for window in [(-10.0, 10.0), (-1e9, 1e9)] {
        let surface: SurfaceGeometry =
            ExtrusionSurface::over(Curve::BSpline(ring(r, 20)), Direction::Z, window)
                .unwrap()
                .into();
        let sides: Vec<_> = (0..4)
            .map(|k| reversed_line(corners[k], corners[(k + 1) % 4], 20.0))
            .collect();
        let mut m = Model::new();
        let f = face_of(&mut m, &surface, &sides);
        for (case, f) in [("as built", f.clone()), ("reversed", f.reversed())] {
            let got = surface_properties(&m, &f, Deflection::default(), T).unwrap();
            holds(&format!("window {window:?}, {case}"), &got, want, 1e-12);
        }
    }
}

/// Faces spanning eight arcs of a ring of 20 turned 0.7 about (1, 1, 0.3)
/// and swept along its turned axis over the readers' window: the chart's
/// own rectangle, 3 high at 3e5 and a million up the sweep and 2e4 high a
/// million up, and a slanted band 20, 2000 and 2e4 high. Each area is the
/// eight arcs times the height, to the rounding of the face's own size.
#[test]
fn a_rectangle_far_along_a_swept_ring_and_a_band_far_taller_than_it_measure_exactly() {
    let r = 2.0;
    let arcs = 8.0 * core::f64::consts::TAU * r / 20.0;
    let turn = tilt();
    let along = Direction::new(turn.apply_vector(Vector::new(0.0, 0.0, 1.0)), T).unwrap();
    let ring = placed(&ring(r, 20), &turn);
    let surface: SurfaceGeometry = ExtrusionSurface::over(Curve::BSpline(ring), along, (-1e9, 1e9))
        .unwrap()
        .into();
    let upright = |v: f64, h: f64| [(3.0, v), (11.0, v), (11.0, v + h), (3.0, v + h)];
    let slanted = |h: f64| [(3.0, 0.0), (11.0, 0.5), (11.0, h + 0.5), (3.0, h)];
    for (case, corners, height) in [
        ("3 high, 3e5 along", upright(3e5, 3.0), 3.0),
        ("3 high, 1e6 along", upright(1e6, 3.0), 3.0),
        ("2e4 high, 1e6 along", upright(1e6, 2e4), 2e4),
        ("slanted, 20 high", slanted(20.0), 20.0),
        ("slanted, 2000 high", slanted(2e3), 2e3),
        ("slanted, 2e4 high", slanted(2e4), 2e4),
    ] {
        let mut m = Model::new();
        let f = face(&mut m, &surface, &corners);
        let got = surface_properties(&m, &f, Deflection::default(), T).unwrap();
        holds(case, &got, arcs * height, 1e-13);
    }
}

/// The curve of the extrusion of `coil` along `along` over the chart line
/// from `(a, va)` to `(b, vb)`, `a < b` whole quarter turns, with `u` its
/// parameter: on each quarter turn the coil's rational quadratic, raised
/// to a cubic, plus `along` times the rise, a line in `u` times the same
/// weights, so a rational cubic between triple knots.
fn rising(
    coil: &BSplineCurve,
    along: Vector,
    (a, va): (u32, f64),
    (b, vb): (u32, f64),
) -> BSplineCurve {
    let rise = |u: u32| va + (vb - va) * f64::from(u - a) / f64::from(b - a);
    let poles = coil.control_points();
    let mut knots = vec![f64::from(a); 4];
    let mut net = Vec::new();
    for k in a..b {
        let i = 2 * usize::try_from(k).unwrap();
        let h = [poles[i], poles[i + 1], poles[i + 2]];
        let (l0, l1) = (rise(k), rise(k + 1));
        let raised = [
            (h[0].scaled.to_vector(), h[0].weight),
            (
                (h[0].scaled.to_vector() + h[1].scaled.to_vector() * 2.0) / 3.0,
                (h[0].weight + 2.0 * h[1].weight) / 3.0,
            ),
            (
                (h[1].scaled.to_vector() * 2.0 + h[2].scaled.to_vector()) / 3.0,
                (2.0 * h[1].weight + h[2].weight) / 3.0,
            ),
            (h[2].scaled.to_vector(), h[2].weight),
        ];
        let lifted = [
            l0 * h[0].weight,
            (2.0 * l0 * h[1].weight + l1 * h[0].weight) / 3.0,
            (l0 * h[2].weight + 2.0 * l1 * h[1].weight) / 3.0,
            l1 * h[2].weight,
        ];
        let from = usize::from(k != a);
        for j in from..4 {
            net.push(Weighted {
                scaled: Point::from_vector(raised[j].0 + along * lifted[j]),
                weight: raised[j].1,
            });
        }
        knots.extend([f64::from(k + 1); 3]);
    }
    knots.push(f64::from(b));
    BSplineCurve::rational(KnotVector::new(knots, 3).unwrap(), net).unwrap()
}

/// An edge of a face on `surface` (stored as `id`), the extrusion of
/// `coil` along `along`, over the chart line from `from` to `to`, between
/// `ends`: a ruling where `u` stays put, else the rising curve above.
#[allow(clippy::too_many_arguments, reason = "test helper")]
fn exact_edge(
    m: &mut Model,
    id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    coil: &BSplineCurve,
    along: Vector,
    (from, to): ((u32, f64), (u32, f64)),
    ends: [Shape; 2],
) -> Shape {
    let at = |(u, v): (u32, f64)| surface.point_at(f64::from(u), v, T).unwrap();
    let (curve, range) = if from.0 == to.0 {
        let line = BSplineCurve::new(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            vec![at(from), at(to)],
            T,
        )
        .unwrap();
        (line, (0.0, 1.0))
    } else {
        let range = (f64::from(from.0), f64::from(to.0));
        (rising(coil, along, from, to), range)
    };
    let chart: PlanarCurve = BSpline2d::new(
        KnotVector::new(vec![range.0, range.0, range.1, range.1], 1).unwrap(),
        vec![
            Point2::new(f64::from(from.0), from.1),
            Point2::new(f64::from(to.0), to.1),
        ],
        T,
    )
    .unwrap()
    .into();
    let mut data = EdgeData::new();
    data.tolerance = Tolerance::new(1e-7).unwrap();
    let curve = m.geometry_mut().add_curve(Curve::BSpline(curve));
    let pcurve = m.geometry_mut().add_pcurve(chart);
    data.representations.push(EdgeRepr::Curve3d {
        curve,
        location: Location::identity(),
        range,
    });
    data.representations.push(EdgeRepr::PCurve {
        curve: pcurve,
        surface: id,
        location: Location::identity(),
        range,
    });
    m.add_edge(data, &ends).unwrap()
}

/// A band round a coil of 15, 40 and 300 quarter turns, turned off every
/// coordinate axis and swept along its turned axis over the stretch it
/// takes, from the first quarter turn's end to the last's start, a unit
/// tall and rising a unit each quarter turn, its edges exact: written to
/// STEP and to `.brep` and read back, the readers widen the sweep's
/// window, and the band still measures its arc times its height at
/// deflection zero.
#[test]
fn a_band_round_a_swept_coil_read_back_from_step_and_brep_measures_exactly() {
    let turn = tilt();
    let along = turn.apply_vector(Vector::new(0.0, 0.0, 1.0));
    for spans in [15_u32, 40, 300] {
        let last = spans - 1;
        let arc = 5.0 * FRAC_PI_2 * f64::from(last - 1);
        let rise = f64::from(last - 1);
        let coil = placed(&coil(5.0, usize::try_from(spans).unwrap()), &turn);
        let surface: SurfaceGeometry = ExtrusionSurface::over(
            Curve::BSpline(coil.clone()),
            Direction::new(along, T).unwrap(),
            (0.0, rise + 1.0),
        )
        .unwrap()
        .into();
        let mut model = Model::new();
        let id = model.geometry_mut().add_surface(surface.clone());
        let corners = [(1, 0.0), (last, rise), (last, rise + 1.0), (1, 1.0)];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|&(u, v)| {
                model.add_vertex(VertexData::new(
                    surface.point_at(f64::from(u), v, T).unwrap(),
                ))
            })
            .collect();
        let mut edges = Vec::new();
        // Each edge runs up its parameter; the top and the near ruling are
        // walked against it.
        for (a, b, against) in [(0, 1, false), (1, 2, false), (3, 2, true), (0, 3, true)] {
            let ends = [vertices[a].clone(), vertices[b].clone()];
            let side = (corners[a], corners[b]);
            let edge = exact_edge(&mut model, id, &surface, &coil, along, side, ends);
            edges.push(if against { edge.reversed() } else { edge });
        }
        let wire = ogeom_algo::make_wire(&mut model, &edges, T).unwrap().shape;
        let band = ogeom_algo::make_face_on(&mut model, id, &[wire], T)
            .unwrap()
            .shape;
        let at_home = surface_properties(&model, &band, Deflection::default(), T).unwrap();
        holds(&format!("{spans} spans as built"), &at_home, arc, 1e-12);

        let mut document = ogeom::doc::Document::over(model.clone());
        document.add_part("band", band.clone());
        let step = ogeom::io::write_step(&document, T).unwrap();
        let step = ogeom::io::read_step(&step, T).unwrap();
        let brep =
            ogeom::io::brep::read(&ogeom::io::brep::write(&model, &band, T).unwrap(), T).unwrap();
        for (format, read, faces) in [
            (
                "STEP",
                step.document.model(),
                step.faces.into_iter().map(|(_, f)| f).collect(),
            ),
            (
                ".brep",
                &brep.0,
                explore_unique(&brep.0, &brep.1, ShapeType::Face).unwrap(),
            ),
        ] {
            assert_eq!(faces.len(), 1, "{spans} spans through {format}");
            let id = read
                .node(&faces[0])
                .unwrap()
                .data()
                .as_face()
                .unwrap()
                .surface;
            let window = read.geometry().surface(id).unwrap().domain().1;
            assert!(
                window.1 - window.0 >= 1e5,
                "{spans} spans through {format}: {window:?}"
            );
            let got = surface_properties(read, &faces[0], Deflection::default(), T).unwrap();
            holds(&format!("{spans} spans through {format}"), &got, arc, 1e-12);
        }
    }
}

/// A closed circle of radius `r` in `n` equal arcs, each a rational
/// quadratic between double knots, so `n + 1` knot lines.
fn ring(r: f64, n: u32) -> BSplineCurve {
    let arc = core::f64::consts::TAU / f64::from(n);
    let weight = (arc / 2.0).cos();
    let mut knots = vec![0.0; 3];
    for k in 1..n {
        knots.extend([f64::from(k), f64::from(k)]);
    }
    knots.extend([f64::from(n); 3]);
    let mut poles = Vec::new();
    for k in 0..n {
        let (s, c) = (arc * f64::from(k)).sin_cos();
        poles.push(Weighted::new(Point::new(r * c, r * s, 0.0), 1.0, T).unwrap());
        let (s, c) = (arc * (f64::from(k) + 0.5)).sin_cos();
        let out = r / weight;
        poles.push(Weighted::new(Point::new(out * c, out * s, 0.0), weight, T).unwrap());
    }
    poles.push(Weighted::new(Point::new(r, 0.0, 0.0), 1.0, T).unwrap());
    BSplineCurve::rational(KnotVector::new(knots, 2).unwrap(), poles).unwrap()
}

/// A drum of radius and height `(r, h)` whose rim is a ring of `n` arcs,
/// placed by `place`, its side the rim swept along its axis.
fn drum(model: &mut Model, (r, h): (f64, f64), n: u32, place: &Transform) -> Shape {
    let rim = placed(&ring(r, n), place);
    let rim = ogeom_algo::make_edge(model, Curve::BSpline(rim), (0.0, f64::from(n)), T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(model, &[rim], T).unwrap().shape;
    let frame = Frame::new(
        place.apply(Point::ORIGIN),
        Direction::new(place.apply_vector(Vector::new(0.0, 0.0, 1.0)), T).unwrap(),
        Direction::new(place.apply_vector(Vector::new(1.0, 0.0, 0.0)), T).unwrap(),
        T,
    )
    .unwrap();
    let disc = ogeom_algo::make_face(
        model,
        PlaneSurface::new(Plane::new(frame)).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let axis = place.apply_vector(Vector::new(0.0, 0.0, h));
    ogeom_algo::make_prism(model, &disc, axis, T).unwrap().shape
}

/// A drum of radius 2 and height 3 turned off every coordinate axis and
/// standing a million along its axis, its rim a ring of 14, 15 and 40
/// arcs, its side swept from that ring moved back to the origin over the
/// readers' window, its pcurves a million up the sweep: volume `pi r^2 h`
/// and area `2 pi r (r + h)` at deflection zero, to twice `eps` times the
/// lift over the height. The caps a million out are placed only to `eps`
/// times a million, so the drum's height is stated to no better.
#[test]
fn a_swept_spline_drum_a_million_along_its_sweep_measures_its_closed_form() {
    let (r, h, lift) = (2.0, 3.0, 1e6);
    let within = 2.0 * f64::EPSILON * lift / h;
    let volume = core::f64::consts::PI * r * r * h;
    let area = core::f64::consts::TAU * r * (r + h);
    let turn = tilt();
    let axis = turn.apply_vector(Vector::new(0.0, 0.0, 1.0));
    for n in [14, 15, 40] {
        let mut model = Model::new();
        let solid = drum(
            &mut model,
            (r, h),
            n,
            &(Transform::translation(axis * lift) * turn),
        );
        let side = explore_unique(&model, &solid, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let id = model.node(f).unwrap().data().as_face().unwrap().surface;
                matches!(
                    model.geometry().surface(id),
                    Some(SurfaceGeometry::Extrusion(_))
                )
            })
            .unwrap();
        let id = model.node(&side).unwrap().data().as_face().unwrap().surface;
        let Some(SurfaceGeometry::Extrusion(sweep)) = model.geometry().surface(id).cloned() else {
            unreachable!()
        };
        let back = ExtrusionSurface::over(
            Curve::BSpline(placed(&ring(r, n), &turn)),
            sweep.direction(),
            (-1e9, 1e9),
        )
        .unwrap();
        *model.geometry_mut().surface_mut(id).unwrap() = back.into();
        let up = Transform2::translation(Vector2::new(0.0, lift));
        let mut pcurves = Vec::new();
        for edge in explore_unique(&model, &side, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            match data.pcurve_for(id, edge.location()) {
                Some(EdgeRepr::PCurve { curve, .. }) => pcurves.push(*curve),
                Some(EdgeRepr::Seam {
                    forward, reversed, ..
                }) => pcurves.extend([*forward, *reversed]),
                _ => unreachable!(),
            }
        }
        pcurves.sort_unstable();
        pcurves.dedup();
        for pcurve in pcurves {
            let lifted = model
                .geometry()
                .pcurve(pcurve)
                .unwrap()
                .transformed(&up, T)
                .unwrap();
            *model.geometry_mut().pcurve_mut(pcurve).unwrap() = lifted;
        }
        let got = volume_properties(&model, &solid, Deflection::default(), T).unwrap();
        holds(&format!("{n} arcs, volume"), &got, volume, within);
        let got = surface_properties(&model, &solid, Deflection::default(), T).unwrap();
        holds(&format!("{n} arcs, area"), &got, area, within);
    }
}

/// A drum of radius 2 and height 3, its rim a ring of `n` arcs, turned off
/// every coordinate axis and moved off the origin, swept along its turned
/// axis: written to STEP and to `.brep` and read back, its side is a swept
/// spline over the readers' window, and it measures its closed forms at
/// deflection zero, `pi r^2 h` and `2 pi r (r + h)`, with fewer knot lines
/// than are ever read transposed (9), as many as first are (16), and
/// hundreds (151 and 301); twice the hundreds take at most two and a half
/// times the samples.
#[test]
fn a_swept_spline_drum_read_back_from_step_and_brep_measures_its_closed_form() {
    let (r, h) = (2.0, 3.0);
    let volume = core::f64::consts::PI * r * r * h;
    let area = core::f64::consts::TAU * r * (r + h);
    let place = Transform::translation(Vector::new(40.0, -25.0, 12.0)) * tilt();
    let mut samples = [Vec::new(), Vec::new()];
    for n in [8, 15, 150, 300] {
        let mut model = Model::new();
        let drum = drum(&mut model, (r, h), n, &place);

        let mut document = ogeom::doc::Document::over(model.clone());
        document.add_part("drum", drum.clone());
        let step = ogeom::io::read_step(&ogeom::io::write_step(&document, T).unwrap(), T).unwrap();
        let brep =
            ogeom::io::brep::read(&ogeom::io::brep::write(&model, &drum, T).unwrap(), T).unwrap();
        for (k, (format, read, solid)) in [
            ("STEP", step.document.model(), &step.solids[0]),
            (".brep", &brep.0, &brep.1),
        ]
        .into_iter()
        .enumerate()
        {
            let sides = explore_unique(read, solid, ShapeType::Face)
                .unwrap()
                .into_iter()
                .filter(|f| {
                    let id = read.node(f).unwrap().data().as_face().unwrap().surface;
                    matches!(
                        read.geometry().surface(id),
                        Some(SurfaceGeometry::Extrusion(side)) if side.domain().1.1 >= 1e5
                    )
                })
                .count();
            assert_eq!(sides, 1, "{n} arcs through {format}");
            let case = format!("{n} arcs through {format}");
            let ((by_volume, by_area), taken) = chart_samples_counted(|| {
                (
                    volume_properties(read, solid, Deflection::default(), T),
                    surface_properties(read, solid, Deflection::default(), T),
                )
            });
            holds(
                &format!("{case}, volume"),
                &by_volume.unwrap(),
                volume,
                1e-12,
            );
            holds(&format!("{case}, area"), &by_area.unwrap(), area, 1e-12);
            if n >= 150 {
                samples[k].push(taken);
            }
        }
    }
    for (format, samples) in ["STEP", ".brep"].iter().zip(&samples) {
        assert!(
            2 * samples[1] <= 5 * samples[0],
            "{format}: samples {samples:?}"
        );
    }
}

/// A band on a cone revolved from a line drawn in 200 and 400 spans, its
/// sides running up across nearly every span: `v` from `m (u - u0)` to `L`
/// above it over `u` from `u0` to `u0 + w`, on a radius `r0 + a v` with the
/// line's speed `k`, has area `k (r0 L w + a L^2 w / 2 + a L m w^2 / 2)`.
#[test]
fn a_band_on_a_cone_of_many_spans_measures_exactly_at_a_cost_linear_in_its_spans() {
    let (r0, a, c) = (2.0, 0.005, 0.01);
    let (u0, w, height) = (0.25, 3.0, 4.0);
    let mut samples = Vec::new();
    for spans in [200_u32, 400] {
        let n = f64::from(spans);
        let knots: Vec<f64> = core::iter::once(0.0)
            .chain((0..=spans).map(f64::from))
            .chain(core::iter::once(n))
            .collect();
        let poles = (0..=spans)
            .map(|k| Point::new(r0 + a * f64::from(k), 0.0, c * f64::from(k)))
            .collect();
        let profile = BSplineCurve::new(KnotVector::new(knots, 1).unwrap(), poles, T).unwrap();
        let surface: SurfaceGeometry =
            RevolutionSurface::new(Curve::BSpline(profile), Axis::Z, 4.0)
                .unwrap()
                .into();
        let m_rise = (0.9 * n - height) / w;
        let corners = [
            (u0, 0.0),
            (u0 + w, m_rise * w),
            (u0 + w, m_rise * w + height),
            (u0, height),
        ];
        let k = a.hypot(c);
        let area = k
            * (r0 * height * w + a * height * height * w / 2.0 + a * height * m_rise * w * w / 2.0);
        let mut model = Model::new();
        let f = face(&mut model, &surface, &corners);
        let (got, taken) = measured(&model, &f);
        holds(&format!("{spans} spans"), &got, area, 1e-12);
        samples.push(taken);
    }
    assert!(2 * samples[1] <= 5 * samples[0], "samples {samples:?}");
}
