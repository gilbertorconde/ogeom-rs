use super::super::parse::Value;
use super::*;

const T: Tolerances = Tolerances::millimetres();

fn entity(kind: i64, form: i64, params: Vec<Value>) -> Entity {
    Entity {
        kind,
        form,
        transform: 0,
        colour: 0,
        level: 0,
        status: 0,
        label: String::new(),
        params,
    }
}

fn file(entities: Vec<(i64, Entity)>) -> File {
    let mut global = vec![Value::Default; 16];
    global[13] = Value::Int(2);
    File {
        global,
        entities: entities.into_iter().collect(),
    }
}

fn reader(file: &File) -> Reader<'_> {
    Reader::new(file, Model::new(), 1.0, &NO_LIBRARY, T)
}

/// A transform placed by itself, and a composite curve made of itself:
/// both are refused, not followed until the stack runs out.
#[test]
fn entities_that_refer_in_a_circle_are_refused() {
    let mut turned = entity(124, 0, vec![Value::Real(1.0); 12]);
    turned.transform = 1;
    let mut line = entity(110, 0, vec![Value::Real(0.0); 6]);
    line.transform = 1;
    let f = file(vec![(1, turned), (3, line)]);
    let mut r = reader(&f);
    assert!(r.curve(3).is_err());

    let composite = entity(102, 0, vec![Value::Int(1), Value::Int(1)]);
    let f = file(vec![(1, composite)]);
    let mut r = reader(&f);
    assert!(r.curve(1).is_err());
}

fn reals(values: &[f64]) -> Vec<Value> {
    values.iter().map(|v| Value::Real(*v)).collect()
}

fn line(from: [f64; 3], to: [f64; 3]) -> Entity {
    entity(
        110,
        0,
        reals(&[from[0], from[1], from[2], to[0], to[1], to[2]]),
    )
}

/// A real that is not a finite number names no coordinate: a spline or a
/// line giving one is refused, naming the entity and the parameter.
#[test]
fn an_entity_giving_a_real_that_is_not_finite_is_refused_by_name() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let spline = entity(
            126,
            0,
            reals(&[
                1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, bad,
                1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0,
            ]),
        );
        for (what, e, at) in [
            ("spline", spline, 16),
            ("line", line([0.0, 0.0, 0.0], [bad, 1.0, 0.0]), 4),
        ] {
            let f = file(vec![(3, e)]);
            let err = reader(&f).curve(3).unwrap_err().to_string();
            assert!(
                err.contains("D3")
                    && err.contains(&format!("parameter {at} "))
                    && err.contains("not a finite number"),
                "{what} with {bad}: {err}"
            );
        }
    }
}

/// A conic arc whose squares differ in sign is a hyperbola, and one
/// missing a square is a parabola; each reads as its own curve, the arc
/// running from the file's start to its terminate point whichever way
/// round the file lists them.
#[test]
fn hyperbola_and_parabola_conic_arcs_read_as_their_curves() {
    let (cosh1, sinh1) = (1.0_f64.cosh(), 1.0_f64.sinh());
    // x²/4 − y²/9 = 1, the arc from the vertex to parameter one.
    let hyperbola = |forward: bool| {
        let (s, e) = if forward {
            ([2.0, 0.0], [2.0 * cosh1, 3.0 * sinh1])
        } else {
            ([2.0 * cosh1, 3.0 * sinh1], [2.0, 0.0])
        };
        entity(
            104,
            2,
            reals(&[
                0.25,
                0.0,
                -1.0 / 9.0,
                0.0,
                0.0,
                -1.0,
                0.0,
                s[0],
                s[1],
                e[0],
                e[1],
            ]),
        )
    };
    // x² − 4 y = 0 opening along y, and y² − 4 x = 0 opening along x.
    let parabola_y = entity(
        104,
        3,
        reals(&[1.0, 0.0, 0.0, 0.0, -4.0, 0.0, 0.0, 0.0, 0.0, 4.0, 4.0]),
    );
    let parabola_x = entity(
        104,
        3,
        reals(&[0.0, 0.0, 1.0, -4.0, 0.0, 0.0, 0.0, 4.0, 4.0, 0.0, 0.0]),
    );
    let deck = file(vec![
        (1, hyperbola(true)),
        (3, hyperbola(false)),
        (5, parabola_y),
        (7, parabola_x),
    ]);
    let mut reader = reader(&deck);
    for de in [1, 3] {
        let (curve, (t0, t1)) = reader.curve(de).unwrap();
        assert!(matches!(curve, Curve::Hyperbola(_)), "D{de} is a hyperbola");
        assert!(t1 > t0, "the arc runs forward: {t0} .. {t1}");
        let entity = deck.entity(de).unwrap();
        let start = Point::new(entity.at(7).real(), entity.at(8).real(), 0.0);
        let end = Point::new(entity.at(9).real(), entity.at(10).real(), 0.0);
        assert!(curve.point_at(t0, T).unwrap().distance(start) < 1e-9);
        assert!(curve.point_at(t1, T).unwrap().distance(end) < 1e-9);
        let mid = curve.point_at(f64::midpoint(t0, t1), T).unwrap();
        assert!((mid.x * mid.x / 4.0 - mid.y * mid.y / 9.0 - 1.0).abs() < 1e-9);
    }
    for (de, along_y) in [(5, true), (7, false)] {
        let (curve, (t0, t1)) = reader.curve(de).unwrap();
        assert!(matches!(curve, Curve::Parabola(_)), "D{de} is a parabola");
        assert!(t1 > t0);
        let (start, end) = if along_y {
            (Point::ORIGIN, Point::new(4.0, 4.0, 0.0))
        } else {
            (Point::new(4.0, 4.0, 0.0), Point::ORIGIN)
        };
        assert!(curve.point_at(t0, T).unwrap().distance(start) < 1e-9);
        assert!(curve.point_at(t1, T).unwrap().distance(end) < 1e-9);
        let mid = curve.point_at(f64::midpoint(t0, t1), T).unwrap();
        let residual = if along_y {
            mid.x * mid.x - 4.0 * mid.y
        } else {
            mid.y * mid.y - 4.0 * mid.x
        };
        assert!(residual.abs() < 1e-9, "on the parabola: {mid:?}");
    }
}

/// A ruled surface between two lines is the bilinear patch between
/// them, the second line walked backward where the direction flag says.
#[test]
fn a_ruled_surface_reads_as_the_patch_between_its_curves() {
    let deck = file(vec![
        (1, line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])),
        (3, line([0.0, 5.0, 2.0], [10.0, 5.0, 2.0])),
        (
            5,
            entity(
                118,
                1,
                vec![Value::Int(1), Value::Int(3), Value::Int(0), Value::Int(0)],
            ),
        ),
        (
            7,
            entity(
                118,
                1,
                vec![Value::Int(1), Value::Int(3), Value::Int(1), Value::Int(0)],
            ),
        ),
    ]);
    let mut reader = reader(&deck);
    let straight = reader.surface(5).unwrap();
    let turned = reader.surface(7).unwrap();
    use ogeom_geom::Surface as _;
    let middle = straight.point_at(0.5, 0.5, T).unwrap();
    assert!(
        middle.distance(Point::new(5.0, 2.5, 1.0)) < 1e-9,
        "{middle:?}"
    );
    let far = straight.point_at(0.0, 1.0, T).unwrap();
    assert!(far.distance(Point::new(0.0, 5.0, 2.0)) < 1e-9, "{far:?}");
    let far = turned.point_at(0.0, 1.0, T).unwrap();
    assert!(far.distance(Point::new(10.0, 5.0, 2.0)) < 1e-9, "{far:?}");
}

/// A cubic B-spline curve (126) on `[0, 1]` whose range `(V0, V1)` is
/// `range`, its control points `y` off the x axis.
fn overrun_spline(y: f64, range: (f64, f64)) -> Entity {
    let mut params = vec![
        Value::Int(3),
        Value::Int(3),
        Value::Int(1),
        Value::Int(0),
        Value::Int(1),
        Value::Int(0),
    ];
    params.extend(reals(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]));
    params.extend(reals(&[1.0; 4]));
    for i in 0..4 {
        let x = 10.0 * f64::from(i) / 3.0;
        params.extend(reals(&[x, y + if i % 2 == 0 { 0.5 } else { -0.5 }, 0.0]));
    }
    params.extend(reals(&[range.0, range.1, 0.0, 0.0, 1.0]));
    entity(126, 0, params)
}

/// A spline's range that runs past its knots by what a writer's rounding
/// leaves is read at the knots' end, counted for the reader's warning, and
/// a ruled surface over it reads; the end speed is about 10.4, so an
/// overrun of 1e-6 moves the end by about 1e-5, inside the 1e-4 (a tenth
/// of a micron in millimetres) the reader allows. An overrun that would
/// move the end by more is refused by name, not read as the whole curve.
#[test]
fn a_spline_range_past_its_knots_by_rounding_reads_and_past_that_is_refused() {
    for over in [0.0, 5e-10, 2e-9, 1e-8, 1e-7, 1e-6] {
        let deck = file(vec![
            (1, overrun_spline(0.0, (0.0, 1.0 + over))),
            (3, overrun_spline(5.0, (-over, 1.0))),
            (
                5,
                entity(
                    118,
                    1,
                    vec![Value::Int(1), Value::Int(3), Value::Int(0), Value::Int(0)],
                ),
            ),
        ]);
        let mut reader = reader(&deck);
        for de in [1, 3] {
            let (_, range) = reader.curve(de).unwrap();
            assert_eq!(range, (0.0, 1.0), "over {over:e}");
        }
        assert!(reader.surface(5).is_ok(), "over {over:e}");
        // The surface reads both curves again; each is counted once.
        let held = if over > 0.0 { 2 } else { 0 };
        assert_eq!(reader.range_holds.0, held, "over {over:e}");
        assert!(reader.range_holds.1 <= 1e-4, "over {over:e}");
    }
    for range in [(0.0, 1.001), (-0.001, 1.0)] {
        let deck = file(vec![(1, overrun_spline(0.0, range))]);
        let err = reader(&deck).curve(1).unwrap_err().to_string();
        assert!(err.contains("runs past its knots"), "{err}");
    }
}

/// An offset surface displaces its base along the file's direction,
/// and an offset curve along the file's reference crossed with the
/// tangent, whichever way round this vocabulary spells either.
#[test]
fn offset_entities_displace_the_way_the_file_says() {
    let deck = file(vec![
        (1, entity(108, 0, reals(&[0.0, 0.0, 1.0, 0.0]))),
        (
            3,
            entity(
                140,
                0,
                vec![
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(1.0),
                    Value::Real(3.0),
                    Value::Int(1),
                ],
            ),
        ),
        (
            5,
            entity(
                140,
                0,
                vec![
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(-1.0),
                    Value::Real(3.0),
                    Value::Int(1),
                ],
            ),
        ),
        (7, line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])),
        (
            9,
            entity(
                130,
                0,
                vec![
                    Value::Int(7),
                    Value::Int(1),
                    Value::Int(0),
                    Value::Int(3),
                    Value::Int(0),
                    Value::Real(2.0),
                    Value::Real(0.0),
                    Value::Real(2.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(1.0),
                    Value::Real(0.0),
                    Value::Real(10.0),
                ],
            ),
        ),
    ]);
    let mut reader = reader(&deck);
    use ogeom_geom::Surface as _;
    let up = reader.surface(3).unwrap();
    assert!((up.point_at(1.0, 2.0, T).unwrap().z - 3.0).abs() < 1e-9);
    let down = reader.surface(5).unwrap();
    assert!((down.point_at(1.0, 2.0, T).unwrap().z + 3.0).abs() < 1e-9);
    let (offset, (t0, t1)) = reader.curve(9).unwrap();
    assert!(matches!(offset, Curve::Offset(_)));
    assert!((t0, t1) == (0.0, 10.0));
    let at = offset.point_at(5.0, T).unwrap();
    assert!(at.distance(Point::new(5.0, 2.0, 0.0)) < 1e-9, "{at:?}");
}

/// A conic whose axes turn reads as the ellipse it is: `x'²/16 + y'²/4
/// = 1` turned thirty degrees, written with its cross term.
#[test]
fn a_rotated_conic_reads_as_its_turned_curve() {
    let theta = 30.0_f64.to_radians();
    let (sin, cos) = theta.sin_cos();
    let (a2, b2) = (16.0, 4.0);
    let coefficients = [
        cos * cos / a2 + sin * sin / b2,
        2.0 * sin * cos * (1.0 / a2 - 1.0 / b2),
        sin * sin / a2 + cos * cos / b2,
        0.0,
        0.0,
        -1.0,
    ];
    let start = [4.0 * cos, 4.0 * sin];
    let end = [-2.0 * sin, 2.0 * cos];
    let mut values = coefficients.to_vec();
    values.extend([0.0, start[0], start[1], end[0], end[1]]);
    let deck = file(vec![(1, entity(104, 1, reals(&values)))]);
    let mut reader = reader(&deck);
    let (curve, (t0, t1)) = reader.curve(1).unwrap();
    assert!(matches!(curve, Curve::Ellipse(_)), "a turned ellipse");
    assert!(
        curve
            .point_at(t0, T)
            .unwrap()
            .distance(Point::new(start[0], start[1], 0.0))
            < 1e-9
    );
    assert!(
        curve
            .point_at(t1, T)
            .unwrap()
            .distance(Point::new(end[0], end[1], 0.0))
            < 1e-9
    );
    for k in 0..=8 {
        let p = curve
            .point_at(t0 + (t1 - t0) * f64::from(k) / 8.0, T)
            .unwrap();
        let [a, b, c, _, _, f] = coefficients;
        let residual = a * p.x * p.x + b * p.x * p.y + c * p.y * p.y + f;
        assert!(residual.abs() < 1e-9, "on the conic: {p:?}");
    }
}

/// An offset growing linearly with arc length (type 2) from one at the
/// base line's start to three at its end: the displaced curve rises
/// along the reference crossed with the tangent.
#[test]
fn a_linearly_varying_offset_curve_reads_as_its_fitted_displacement() {
    let deck = file(vec![
        (1, line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0])),
        (
            3,
            entity(
                130,
                0,
                vec![
                    Value::Int(1),
                    Value::Int(2),
                    Value::Int(0),
                    Value::Int(0),
                    Value::Int(0),
                    Value::Real(1.0),
                    Value::Real(0.0),
                    Value::Real(3.0),
                    Value::Real(10.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(1.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                ],
            ),
        ),
    ]);
    let mut reader = reader(&deck);
    let (curve, (t0, t1)) = reader.curve(3).unwrap();
    for k in 0..=10 {
        let t = t0 + (t1 - t0) * f64::from(k) / 10.0;
        let p = curve.point_at(t, T).unwrap();
        let want = Point::new(p.x, 1.0 + 2.0 * p.x / 10.0, 0.0);
        assert!(p.distance(want) < 1e-5, "{p:?} against {want:?}");
    }
    assert!(
        curve
            .point_at(t0, T)
            .unwrap()
            .distance(Point::new(0.0, 1.0, 0.0))
            < 1e-5
    );
    assert!(
        curve
            .point_at(t1, T)
            .unwrap()
            .distance(Point::new(10.0, 3.0, 0.0))
            < 1e-5
    );
}

/// An offset varying with arc length along a base of more spans than
/// any fixed sampling follows reads as the displaced curve everywhere
/// along it, not only at the samples.
#[test]
fn a_varying_offset_of_a_many_span_base_holds_between_the_samples() {
    use ogeom_geom::Curve3d as _;
    const SPANS: usize = 400;
    let n = SPANS + 3;
    let mut base = vec![
        Value::Int(i64::try_from(n - 1).unwrap()),
        Value::Int(3),
        Value::Int(1),
        Value::Int(0),
        Value::Int(1),
        Value::Int(0),
    ];
    let mut knots = vec![0.0; 4];
    #[allow(clippy::cast_precision_loss)]
    knots.extend((1..SPANS).map(|i| i as f64 / SPANS as f64));
    knots.extend([1.0; 4]);
    base.extend(reals(&knots));
    base.extend(reals(&vec![1.0; n]));
    for i in 0..n {
        #[allow(clippy::cast_precision_loss)]
        let x = 10.0 * i as f64 / (n - 1) as f64;
        base.extend(reals(&[
            x,
            if i.is_multiple_of(2) { 5e-4 } else { -5e-4 },
            0.0,
        ]));
    }
    base.extend(reals(&[0.0, 1.0, 0.0, 0.0, 1.0]));
    let deck = file(vec![(1, entity(126, 0, base)), (3, entity(130, 0, vec![]))]);
    let mut reader = reader(&deck);
    let (basis, range) = reader.curve(1).unwrap();
    let length = ogeom_algo::curve_length(&basis, range, T).unwrap();
    let offset = entity(
        130,
        0,
        vec![
            Value::Int(1),
            Value::Int(2),
            Value::Int(0),
            Value::Int(0),
            Value::Int(0),
            Value::Real(0.05),
            Value::Real(0.0),
            Value::Real(0.1),
            Value::Real(length),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(1.0),
            Value::Real(0.0),
            Value::Real(0.0),
        ],
    );
    let deck = file(vec![(1, deck.entities[&1].clone()), (3, offset)]);
    let mut reader = super::tests::reader(&deck);
    let (curve, (t0, t1)) = reader.curve(3).unwrap();
    let mut worst = 0.0_f64;
    let mut along = 0.0;
    let mut last = t0;
    for k in 0..=4000 {
        let t = t0 + (t1 - t0) * f64::from(k) / 4000.0;
        along += ogeom_algo::curve_length(&basis, (last, t), T).unwrap();
        last = t;
        let d = 0.05 + 0.05 * along / length;
        let side = Vector::Z.cross(basis.d1_at(t, T).unwrap());
        let want = basis.point_at(t, T).unwrap() + side * (d / side.magnitude());
        worst = worst.max(curve.point_at(t, T).unwrap().distance(want));
    }
    assert!(
        worst < 1e-4,
        "the offset strays {worst} between its samples: {:?}",
        reader.report.warnings
    );
}

/// The parametric spline surface `(s, t, s·t)`: one patch over
/// `[0, 2] × [0, 3]`, and the same surface as two patches split at
/// `s = 1` (the second re-expanded about its own break point). Both
/// read as the exact bicubic B-spline through the same points.
#[test]
fn a_parametric_spline_surface_reads_as_its_exact_bspline() {
    let patch = |x: &[(usize, f64)], y: &[(usize, f64)], z: &[(usize, f64)]| -> Vec<f64> {
        let mut out = vec![0.0; 48];
        for (axis, terms) in [x, y, z].iter().enumerate() {
            for &(k, v) in *terms {
                out[16 * axis + k] = v;
            }
        }
        out
    };
    let header = |m: i64, n: i64, tu: &[f64], tv: &[f64]| -> Vec<Value> {
        let mut out = vec![Value::Int(3), Value::Int(0), Value::Int(m), Value::Int(n)];
        out.extend(reals(tu));
        out.extend(reals(tv));
        out
    };
    // x = s, y = t, z = s·t: index 1 is s, 4 is t, 5 is s·t.
    let whole = {
        let mut v = header(1, 1, &[0.0, 2.0], &[0.0, 3.0]);
        v.extend(reals(&patch(&[(1, 1.0)], &[(4, 1.0)], &[(5, 1.0)])));
        v.extend(reals(&[0.0; 48]));
        v.extend(reals(&[0.0; 96]));
        v
    };
    // Split at s = 1: the second patch about s = 1 is x = 1 + s',
    // z = t + s'·t.
    let split = {
        let mut v = header(2, 1, &[0.0, 1.0, 2.0], &[0.0, 3.0]);
        v.extend(reals(&patch(&[(1, 1.0)], &[(4, 1.0)], &[(5, 1.0)])));
        v.extend(reals(&[0.0; 48]));
        v.extend(reals(&patch(
            &[(0, 1.0), (1, 1.0)],
            &[(4, 1.0)],
            &[(4, 1.0), (5, 1.0)],
        )));
        v.extend(reals(&[0.0; 48]));
        v.extend(reals(&[0.0; 96]));
        v
    };
    let deck = file(vec![(1, entity(114, 0, whole)), (3, entity(114, 0, split))]);
    let mut reader = reader(&deck);
    for de in [1, 3] {
        let surface = reader.surface(de).unwrap();
        for (u, v) in [(0.0, 0.0), (0.5, 1.0), (1.0, 2.5), (1.5, 0.7), (2.0, 3.0)] {
            let p = ogeom_geom::Surface::point_at(&surface, u, v, T).unwrap();
            let want = Point::new(u, v, u * v);
            assert!(p.distance(want) < 1e-12, "D{de} at ({u}, {v}): {p:?}");
        }
    }
}

/// A curve-on-surface is creation, surface, parameter-space curve,
/// model-space curve: the model curve is read where the file gives it,
/// and a trim given only in the surface's parameters is lifted through
/// a B-spline surface.
#[test]
fn a_parameter_space_trim_lifts_through_its_bspline_surface() {
    // The bilinear patch (10u, 10v, 0) over the unit square.
    let surface = entity(
        128,
        0,
        vec![
            Value::Int(1),
            Value::Int(1),
            Value::Int(1),
            Value::Int(1),
            Value::Int(0),
            Value::Int(0),
            Value::Int(1),
            Value::Int(0),
            Value::Int(0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(1.0),
            Value::Real(1.0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(1.0),
            Value::Real(1.0),
            Value::Real(1.0),
            Value::Real(1.0),
            Value::Real(1.0),
            Value::Real(1.0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(10.0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(10.0),
            Value::Real(0.0),
            Value::Real(10.0),
            Value::Real(10.0),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(1.0),
            Value::Real(0.0),
            Value::Real(1.0),
        ],
    );
    let on_surface = |model_curve: i64| {
        entity(
            142,
            0,
            vec![
                Value::Int(0),
                Value::Int(1),
                Value::Int(3),
                Value::Int(model_curve),
                Value::Int(0),
            ],
        )
    };
    let deck = file(vec![
        (1, surface),
        (3, line([0.2, 0.2, 0.0], [0.8, 0.8, 0.0])),
        (5, on_surface(0)),
        (7, line([2.0, 2.0, 0.0], [8.0, 8.0, 0.0])),
        (9, on_surface(7)),
    ]);
    let mut reader = reader(&deck);
    for de in [5, 9] {
        let segments = reader.boundary_segments(de).unwrap();
        let [(curve, (t0, t1))] = segments.as_slice() else {
            panic!("one segment");
        };
        assert!(
            curve
                .point_at(*t0, T)
                .unwrap()
                .distance(Point::new(2.0, 2.0, 0.0))
                < 1e-6
        );
        assert!(
            curve
                .point_at(*t1, T)
                .unwrap()
                .distance(Point::new(8.0, 8.0, 0.0))
                < 1e-6
        );
        let mid = curve.point_at(f64::midpoint(*t0, *t1), T).unwrap();
        assert!(
            (mid.x - mid.y).abs() < 1e-6 && mid.z.abs() < 1e-9,
            "D{de} {mid:?}"
        );
    }
}

/// A trim given only in a patch's parameters as a polyline of more
/// corners than any fixed sampling holds lifts with every corner where
/// the file put it.
#[test]
fn a_many_cornered_parameter_space_trim_keeps_its_corners() {
    // The bilinear patch (10u, 10v, 0) over the unit square.
    let mut patch = vec![
        Value::Int(1),
        Value::Int(1),
        Value::Int(1),
        Value::Int(1),
        Value::Int(0),
        Value::Int(0),
        Value::Int(1),
        Value::Int(0),
        Value::Int(0),
    ];
    patch.extend(reals(&[0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]));
    patch.extend(reals(&[1.0; 4]));
    patch.extend(reals(&[
        0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 10.0, 10.0, 0.0,
    ]));
    patch.extend(reals(&[0.0, 1.0, 0.0, 1.0]));
    // A zigzag of 301 corners in the patch's parameters.
    const CORNERS: usize = 301;
    let corner = |i: usize| -> [f64; 2] {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / (CORNERS - 1) as f64;
        [0.1 + 0.8 * f, if i.is_multiple_of(2) { 0.49 } else { 0.51 }]
    };
    let mut zigzag = vec![
        Value::Int(i64::try_from(CORNERS - 1).unwrap()),
        Value::Int(1),
        Value::Int(1),
        Value::Int(0),
        Value::Int(1),
        Value::Int(0),
    ];
    let mut knots = vec![0.0];
    #[allow(clippy::cast_precision_loss)]
    knots.extend((0..CORNERS).map(|i| i as f64 / (CORNERS - 1) as f64));
    knots.push(1.0);
    zigzag.extend(reals(&knots));
    zigzag.extend(reals(&[1.0; CORNERS]));
    for i in 0..CORNERS {
        let [u, v] = corner(i);
        zigzag.extend(reals(&[u, v, 0.0]));
    }
    zigzag.extend(reals(&[0.0, 1.0, 0.0, 0.0, 1.0]));
    let deck = file(vec![
        (1, entity(128, 0, patch)),
        (3, entity(126, 0, zigzag)),
        (
            5,
            entity(
                142,
                0,
                vec![
                    Value::Int(0),
                    Value::Int(1),
                    Value::Int(3),
                    Value::Int(0),
                    Value::Int(0),
                ],
            ),
        ),
    ]);
    let mut reader = reader(&deck);
    let segments = reader.boundary_segments(5).unwrap();
    let [(curve, (t0, t1))] = segments.as_slice() else {
        panic!("one segment");
    };
    // Each corner, lifted, against the nearest point of the read trim.
    let fine: Vec<Point> = (0..=60_000)
        .map(|k| {
            let t = t0 + (t1 - t0) * f64::from(k) / 60_000.0;
            curve.point_at(t, T).unwrap()
        })
        .collect();
    let mut worst = 0.0_f64;
    for i in (0..CORNERS).step_by(7) {
        let [u, v] = corner(i);
        let want = Point::new(10.0 * u, 10.0 * v, 0.0);
        let near = fine
            .iter()
            .map(|p| p.distance(want))
            .fold(f64::INFINITY, f64::min);
        worst = worst.max(near);
    }
    assert!(
        worst < 1e-6,
        "a corner lost by {worst}: {:?}",
        reader.report.warnings
    );
}

/// A trim given in an analytic surface's own parameters lifts through
/// the format's parameterization: a cylinder's angle in degrees and
/// height, a sphere's two angles, a torus's pair turned; each angle
/// measured from the surface's reference direction.
#[test]
fn a_parameter_space_trim_lifts_through_an_analytic_surface() {
    let point = |p: [f64; 3]| entity(116, 0, reals(&p));
    let direction = |d: [f64; 3]| entity(123, 0, reals(&d));
    let on_surface = |surface: i64| {
        entity(
            142,
            0,
            vec![
                Value::Int(0),
                Value::Int(surface),
                Value::Int(3),
                Value::Int(0),
                Value::Int(0),
            ],
        )
    };
    // Location, axis +z, reference +y (so angle zero points along +y).
    type Case = (Entity, [f64; 2], [f64; 2], Point, Point);
    let cases: Vec<Case> = vec![
        (
            // Cylinder radius 2: angle 0 -> 90 degrees, height 0 -> 5.
            entity(
                192,
                1,
                vec![
                    Value::Int(11),
                    Value::Int(13),
                    Value::Real(2.0),
                    Value::Int(15),
                ],
            ),
            [0.0, 0.0],
            [90.0, 5.0],
            Point::new(0.0, 2.0, 0.0),
            Point::new(-2.0, 0.0, 5.0),
        ),
        (
            // Sphere radius 3: from (0, 0) to (90 degrees, 90 degrees), the pole.
            entity(
                196,
                1,
                vec![
                    Value::Int(11),
                    Value::Real(3.0),
                    Value::Int(13),
                    Value::Int(15),
                ],
            ),
            [0.0, 0.0],
            [90.0, 45.0],
            Point::new(0.0, 3.0, 0.0),
            Point::new(
                -3.0 * core::f64::consts::FRAC_1_SQRT_2,
                0.0,
                3.0 * core::f64::consts::FRAC_1_SQRT_2,
            ),
        ),
        (
            // Torus 5 by 1: IGES (u round the tube, v round the axis
            // measured back from a full turn). (0, 360) is the outer
            // equator at angle zero; (90, 270) a quarter round each.
            entity(
                198,
                1,
                vec![
                    Value::Int(11),
                    Value::Int(13),
                    Value::Real(5.0),
                    Value::Real(1.0),
                    Value::Int(15),
                ],
            ),
            [0.0, 360.0],
            [90.0, 270.0],
            Point::new(0.0, 6.0, 0.0),
            Point::new(-5.0, 0.0, 1.0),
        ),
    ];
    for (surface, from, to, at_from, at_to) in cases {
        let deck = file(vec![
            (1, surface),
            (3, line([from[0], from[1], 0.0], [to[0], to[1], 0.0])),
            (5, on_surface(1)),
            (11, point([0.0, 0.0, 0.0])),
            (13, direction([0.0, 0.0, 1.0])),
            (15, direction([0.0, 1.0, 0.0])),
        ]);
        let mut reader = reader(&deck);
        let segments = reader.boundary_segments(5).unwrap();
        let [(curve, (t0, t1))] = segments.as_slice() else {
            panic!("one segment");
        };
        let (a, b) = (
            curve.point_at(*t0, T).unwrap(),
            curve.point_at(*t1, T).unwrap(),
        );
        assert!(a.distance(at_from) < 1e-6, "{a:?} against {at_from:?}");
        assert!(b.distance(at_to) < 1e-6, "{b:?} against {at_to:?}");
    }
}

/// Copious data drawn as a path is the polyline through its points,
/// pairs at a common height or triples, a repeated point adding no
/// segment and form 63 closing on its first point; a set of points
/// (forms 1 to 3) is no curve, and is refused by name.
#[test]
fn copious_data_paths_read_as_their_polylines() {
    let path = |flag: i64, count: i64, values: &[f64]| -> Vec<Value> {
        let mut out = vec![Value::Int(flag), Value::Int(count)];
        out.extend(reals(values));
        out
    };
    let pairs = [2.0, 0.0, 0.0, 3.0, 0.0, 3.0, 4.0];
    let cases = [
        (11, path(1, 3, &pairs), 7.0, 3),
        (63, path(1, 3, &pairs), 12.0, 4),
        (
            12,
            path(2, 3, &[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5.0]),
            5.0,
            2,
        ),
    ];
    for (form, params, length, points) in cases {
        let deck = file(vec![(1, entity(106, form, params))]);
        let mut r = reader(&deck);
        let (curve, range) = r.curve(1).unwrap();
        let Curve::BSpline(polyline) = &curve else {
            panic!("form {form}: a polyline");
        };
        assert_eq!(polyline.control_points().len(), points, "form {form}");
        let walked = ogeom_algo::curve_length(&curve, range, T).unwrap();
        assert!((walked - length).abs() < 1e-12, "form {form}: {walked}");
    }
    let deck = file(vec![(1, entity(106, 2, path(2, 1, &[0.0, 0.0, 0.0])))]);
    let err = reader(&deck).curve(1).unwrap_err();
    assert!(err.to_string().contains("a set of points"), "{err}");
}

/// A trim on a surface of revolution of an axis-aligned ellipse is in
/// the ellipse's own angle `t` of `(cx + a cos t, cy + b sin t)` and the
/// angle turned, whichever of `a` and `b` is the longer and wherever
/// the arc starts; a hyperbola's parameter is not carried, and its trim
/// is refused by name.
#[test]
fn a_parameter_space_trim_lifts_through_a_revolved_ellipse() {
    let big = 10.0;
    // `sign` one for the ellipse `(x / rx)² + ((y - R) / ry)² = 1`, minus
    // one for the hyperbola `(x / rx)² - ((y - R) / ry)² = 1`.
    let lifted = |rx: f64, ry: f64, t_s: f64, t_e: f64, sign: f64| {
        let at = |t: f64| {
            if sign > 0.0 {
                (rx * t.cos(), big + ry * t.sin())
            } else {
                (rx * t.cosh(), big + ry * t.sinh())
            }
        };
        let (s, e) = (at(t_s), at(t_e));
        let ellipse = entity(
            104,
            if sign > 0.0 { 1 } else { 2 },
            reals(&[
                1.0 / (rx * rx),
                0.0,
                sign / (ry * ry),
                0.0,
                -2.0 * big * sign / (ry * ry),
                big * big * sign / (ry * ry) - 1.0,
                0.0,
                s.0,
                s.1,
                e.0,
                e.1,
            ]),
        );
        let revolved = entity(
            120,
            0,
            vec![
                Value::Int(9),
                Value::Int(7),
                Value::Real(0.0),
                Value::Real(core::f64::consts::FRAC_PI_2),
            ],
        );
        let on_surface = entity(
            142,
            0,
            vec![
                Value::Int(0),
                Value::Int(1),
                Value::Int(3),
                Value::Int(0),
                Value::Int(0),
            ],
        );
        let (from, to) = ([t_s + 0.2, 0.1], [t_e - 0.3, 1.2]);
        let deck = file(vec![
            (1, revolved),
            (3, line([from[0], from[1], 0.0], [to[0], to[1], 0.0])),
            (5, on_surface),
            (7, ellipse),
            (9, line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])),
        ]);
        let mut reader = reader(&deck);
        let segments = reader.boundary_segments(5)?;
        let [(curve, (t0, t1))] = segments.as_slice() else {
            panic!("one segment");
        };
        let ends = (curve.point_at(*t0, T)?, curve.point_at(*t1, T)?);
        // (x, y) turned about x through phi.
        let expect = |t: f64, phi: f64| {
            let (x, y) = at(t);
            Point::new(x, y * phi.cos(), y * phi.sin())
        };
        Ok::<_, ogeom_core::OgeomError>((ends, (expect(from[0], from[1]), expect(to[0], to[1]))))
    };
    for (rx, ry, t_s, t_e) in [(3.0, 2.0, 0.5, 2.0), (2.0, 3.0, 4.0, 5.5)] {
        let ((a, b), (want_a, want_b)) = lifted(rx, ry, t_s, t_e, 1.0).unwrap();
        assert!(
            a.distance(want_a) < 1e-9,
            "{rx} x {ry}: {a:?} against {want_a:?}"
        );
        assert!(
            b.distance(want_b) < 1e-9,
            "{rx} x {ry}: {b:?} against {want_b:?}"
        );
    }
}

/// A tabulated cylinder's trim is in fractions of its directrix and
/// generator; a surface of revolution's in its generatrix's own
/// parameter (a line's over [0, 1]) and the angle turned.
#[test]
fn a_parameter_space_trim_lifts_through_a_swept_surface() {
    let on_surface = |surface: i64| {
        entity(
            142,
            0,
            vec![
                Value::Int(0),
                Value::Int(surface),
                Value::Int(3),
                Value::Int(0),
                Value::Int(0),
            ],
        )
    };
    // 122: the directrix (0,0,0)-(10,0,0), generator to (0,0,4): the
    // parameters (0.5, 0) and (0.5, 1) are (5,0,0) and (5,0,4).
    let tabulated = entity(
        122,
        0,
        vec![
            Value::Int(7),
            Value::Real(0.0),
            Value::Real(0.0),
            Value::Real(4.0),
        ],
    );
    // 120: the axis along z through the origin, the generatrix the
    // line (2,0,0)-(2,0,6) turned from 0 to a quarter turn: (0, 0) is
    // (2,0,0) and (1, pi/2) is (0,2,6).
    let revolved = entity(
        120,
        0,
        vec![
            Value::Int(9),
            Value::Int(7),
            Value::Real(0.0),
            Value::Real(core::f64::consts::FRAC_PI_2),
        ],
    );
    let cases = [
        (
            tabulated,
            line([0.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
            [0.5, 0.0],
            [0.5, 1.0],
            Point::new(5.0, 0.0, 0.0),
            Point::new(5.0, 0.0, 4.0),
        ),
        (
            revolved,
            line([2.0, 0.0, 0.0], [2.0, 0.0, 6.0]),
            [0.0, 0.0],
            [1.0, core::f64::consts::FRAC_PI_2],
            Point::new(2.0, 0.0, 0.0),
            Point::new(0.0, 2.0, 6.0),
        ),
    ];
    for (surface, curve, from, to, at_from, at_to) in cases {
        let deck = file(vec![
            (1, surface),
            (3, line([from[0], from[1], 0.0], [to[0], to[1], 0.0])),
            (5, on_surface(1)),
            (7, curve),
            (9, line([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])),
        ]);
        let mut reader = reader(&deck);
        let segments = reader.boundary_segments(5).unwrap();
        let [(lifted, (t0, t1))] = segments.as_slice() else {
            panic!("one segment");
        };
        let (a, b) = (
            lifted.point_at(*t0, T).unwrap(),
            lifted.point_at(*t1, T).unwrap(),
        );
        assert!(a.distance(at_from) < 1e-6, "{a:?} against {at_from:?}");
        assert!(b.distance(at_to) < 1e-6, "{b:?} against {at_to:?}");
    }
}

/// A linear dimension in model space draws its leaders and witness
/// lines, is named by its note's text, and states the value that text
/// reads; a note a drawing owns stays on the sheet.
#[test]
fn a_model_space_dimension_reads_as_its_callout_and_value() {
    let note = |text: &str| {
        let mut e = entity(
            212,
            0,
            vec![
                Value::Int(1),
                Value::Int(5),
                Value::Real(10.0),
                Value::Real(3.0),
                Value::Int(1),
                Value::Real(0.0),
                Value::Real(0.0),
                Value::Int(0),
                Value::Int(0),
                Value::Real(10.0),
                Value::Real(12.0),
                Value::Real(0.0),
                Value::Text(text.to_owned()),
            ],
        );
        e.status = 10_000;
        e
    };
    let leader = |head: [f64; 2], tail: [f64; 2]| {
        let mut e = entity(
            214,
            1,
            reals(&[1.0, 1.0, 0.5, 0.0, head[0], head[1], tail[0], tail[1]]),
        );
        e.status = 10_000;
        e
    };
    let witness = |a: [f64; 2], b: [f64; 2]| {
        let mut e = entity(106, 40, reals(&[1.0, 2.0, 0.0, a[0], a[1], b[0], b[1]]));
        e.status = 10_000;
        e
    };
    let dimension = entity(
        216,
        0,
        vec![
            Value::Int(3),
            Value::Int(5),
            Value::Int(7),
            Value::Int(9),
            Value::Int(11),
        ],
    );
    let mut sheet_note = note("on the sheet");
    sheet_note.status = 0;
    let drawing = entity(404, 0, vec![Value::Int(0), Value::Int(1), Value::Int(13)]);
    let deck = file(vec![
        (1, dimension),
        (3, note("2X 25.40")),
        (5, leader([0.0, 11.0], [8.0, 11.0])),
        (7, leader([25.4, 11.0], [17.0, 11.0])),
        (9, witness([0.0, 0.0], [0.0, 12.0])),
        (11, witness([25.4, 0.0], [25.4, 12.0])),
        (13, sheet_note),
        (15, drawing),
    ]);
    let mut reader = reader(&deck);
    let (callouts, dimensions) = reader.annotations();
    assert!(callouts.is_empty(), "the sheet's note stays on the sheet");
    let [(callout, dimension)] = dimensions.as_slice() else {
        panic!("one dimension, found {}", dimensions.len());
    };
    assert_eq!(callout.name, "2X 25.40");
    assert_eq!(
        callout.polylines.len(),
        4,
        "two leaders and two witness lines"
    );
    assert!(
        (dimension.values[0] - 25.4).abs() < 1e-12,
        "{:?}",
        dimension.values
    );
    assert!(dimension.location);
    assert!(!reader.visited.contains_key(&13));
}

/// A dimension's matrix carries the leaders it owns physically on after
/// their own (IGES 5.3, section 3.2.3, table 4): lifted 5 along z, its
/// physical leader draws at z = 5, and the leader it owns only
/// logically (02) where it stands, at z = 0.
#[test]
fn a_dimension_s_matrix_carries_its_leaders() {
    let leader = |status: i64, head: [f64; 2], tail: [f64; 2]| {
        let mut e = entity(
            214,
            1,
            reals(&[1.0, 1.0, 0.5, 0.0, head[0], head[1], tail[0], tail[1]]),
        );
        e.status = status;
        e
    };
    let mut dimension = entity(
        216,
        0,
        vec![
            Value::Int(0),
            Value::Int(3),
            Value::Int(5),
            Value::Int(0),
            Value::Int(0),
        ],
    );
    dimension.transform = 7;
    let mut lift = entity(
        124,
        0,
        reals(&[1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 5.0]),
    );
    lift.status = 10_000;
    let deck = file(vec![
        (1, dimension),
        (3, leader(10_000, [0.0, 11.0], [8.0, 11.0])),
        (5, leader(20_000, [25.4, 11.0], [17.0, 11.0])),
        (7, lift),
    ]);
    let mut reader = reader(&deck);
    let (callouts, dimensions) = reader.annotations();
    assert!(dimensions.is_empty() && callouts.len() == 1);
    let at = |x: f64, y: f64, z: f64| Point::new(x, y, z);
    assert_eq!(
        callouts[0].polylines,
        vec![
            vec![at(0.0, 11.0, 5.0), at(8.0, 11.0, 5.0)],
            vec![at(25.4, 11.0, 0.0), at(17.0, 11.0, 0.0)],
        ]
    );
}

/// Two instances of one subfigure: a ten-square trimmed plane placed at
/// x = 100, and at y = 50 twice the size. Each is the definition's face
/// under its own placement, and the definition is built once.
#[test]
fn subfigure_instances_place_their_definition() {
    let dependent = |mut e: Entity| {
        e.status = 10_000;
        e
    };
    let square = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let mut entities = vec![(1, dependent(entity(108, 0, reals(&[0.0, 0.0, 1.0, 0.0]))))];
    let mut sides = Vec::new();
    for i in 0..4 {
        let (a, b) = (square[i], square[(i + 1) % 4]);
        let de = 3 + 2 * i64::try_from(i).unwrap();
        entities.push((de, dependent(line([a[0], a[1], 0.0], [b[0], b[1], 0.0]))));
        sides.push(Value::Int(de));
    }
    let mut composite = vec![Value::Int(4)];
    composite.extend(sides);
    entities.push((11, dependent(entity(102, 0, composite))));
    entities.push((
        13,
        dependent(entity(
            144,
            0,
            vec![Value::Int(1), Value::Int(1), Value::Int(0), Value::Int(11)],
        )),
    ));
    entities.push((
        15,
        entity(
            308,
            0,
            vec![
                Value::Int(0),
                Value::Text("tile".to_owned()),
                Value::Int(1),
                Value::Int(13),
            ],
        ),
    ));
    entities.push((
        17,
        entity(
            408,
            0,
            vec![
                Value::Int(15),
                Value::Real(100.0),
                Value::Real(0.0),
                Value::Real(0.0),
                Value::Real(1.0),
            ],
        ),
    ));
    entities.push((
        19,
        entity(
            408,
            0,
            vec![
                Value::Int(15),
                Value::Real(0.0),
                Value::Real(50.0),
                Value::Real(0.0),
                Value::Real(2.0),
            ],
        ),
    ));
    let deck = file(entities);
    let mut reader = reader(&deck);
    let Placed { solids, sheets, .. } = reader.subfigure_instances(T).unwrap();
    assert!(solids.is_empty());
    assert_eq!(sheets.len(), 2);
    let deflection = ogeom_mesh::Deflection::default();
    let mut measured: Vec<(f64, Point)> = sheets
        .iter()
        .map(|sheet| {
            let props =
                ogeom_algo::surface_properties(&reader.model, sheet, deflection, T).unwrap();
            (props.mass, props.centre)
        })
        .collect();
    measured.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert!((measured[0].0 - 100.0).abs() < 1e-9, "{measured:?}");
    assert!(measured[0].1.distance(Point::new(105.0, 5.0, 0.0)) < 1e-9);
    assert!((measured[1].0 - 400.0).abs() < 1e-9, "{measured:?}");
    assert!(measured[1].1.distance(Point::new(10.0, 60.0, 0.0)) < 1e-9);
    // One definition, one face node under two placements.
    let face_of = |shape: &Shape| {
        ogeom_topo::explore(
            &reader.model,
            shape,
            ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
        )
        .unwrap()
        .remove(0)
    };
    assert_eq!(face_of(&sheets[0]).node(), face_of(&sheets[1]).node());
}

/// Levels and groups are layers: each face on its level's layer, and a
/// group's members on the group's own.
#[test]
fn levels_and_groups_read_as_layers() {
    let square = |z: f64, base: i64| -> Vec<(i64, Entity)> {
        let dependent = |mut e: Entity| {
            e.status = 10_000;
            e
        };
        let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let mut out = vec![(base, dependent(entity(108, 0, reals(&[0.0, 0.0, 1.0, z]))))];
        let mut sides = vec![Value::Int(4)];
        for i in 0..4 {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let de = base + 2 + 2 * i64::try_from(i).unwrap();
            out.push((de, dependent(line([a[0], a[1], z], [b[0], b[1], z]))));
            sides.push(Value::Int(de));
        }
        out.push((base + 10, dependent(entity(102, 0, sides))));
        out
    };
    let mut entities = square(0.0, 1);
    entities.extend(square(5.0, 21));
    let mut low = entity(
        144,
        0,
        vec![Value::Int(1), Value::Int(1), Value::Int(0), Value::Int(11)],
    );
    low.level = 3;
    let mut high = entity(
        144,
        0,
        vec![Value::Int(21), Value::Int(1), Value::Int(0), Value::Int(31)],
    );
    high.level = 7;
    entities.push((41, low));
    entities.push((43, high));
    let mut group = entity(402, 7, vec![Value::Int(1), Value::Int(43)]);
    group.label = "LID".to_owned();
    entities.push((45, group));
    let deck = file(entities);
    let mut reader = reader(&deck);
    let low_face = reader.face(41).unwrap();
    let high_face = reader.face(43).unwrap();
    let built = vec![(41, low_face.clone()), (43, high_face.clone())];
    let mut document = ogeom_doc::Document::over(std::mem::take(&mut reader.model));
    let mut report = IgesReport::default();
    layers(&deck, &mut document, &built, &mut report);
    let names_of = |shape: &Shape| -> Vec<String> {
        let mut names: Vec<String> = document
            .layers_of(shape)
            .iter()
            .map(|id| document.layer(*id).unwrap().name.clone())
            .collect();
        names.sort();
        names
    };
    assert_eq!(names_of(&low_face), vec!["level 3".to_owned()]);
    assert_eq!(
        names_of(&high_face),
        vec!["LID".to_owned(), "level 7".to_owned()]
    );
}

/// Constructive solids against their closed forms: a block drilled by a
/// cylinder through a boolean tree, a wedge, a cone frustum, an
/// ellipsoid, a half-turn of revolution, an extruded square, and an
/// assembly placing one block twice.
#[test]
fn constructive_solids_read_as_their_volumes() {
    let pi = core::f64::consts::PI;
    let square = |base: i64, corners: [[f64; 3]; 4]| -> Vec<(i64, Entity)> {
        let mut out = Vec::new();
        let mut sides = vec![Value::Int(4)];
        for i in 0..4 {
            let de = base + 2 * i64::try_from(i).unwrap();
            out.push((de, line(corners[i], corners[(i + 1) % 4])));
            sides.push(Value::Int(de));
        }
        out.push((base + 8, entity(102, 0, sides)));
        out
    };
    let mut entities = vec![
        // Block 20³ at the origin.
        (
            1,
            entity(
                150,
                0,
                reals(&[
                    20.0, 20.0, 20.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
                ]),
            ),
        ),
        // Cylinder r 5, h 40, up the block's middle from below.
        (
            3,
            entity(
                154,
                0,
                reals(&[40.0, 5.0, 10.0, 10.0, -10.0, 0.0, 0.0, 1.0]),
            ),
        ),
        (
            5,
            entity(
                180,
                0,
                vec![Value::Int(3), Value::Int(-1), Value::Int(-3), Value::Int(3)],
            ),
        ),
        // Wedge 10 × 5 × 4, narrowing to 6 along x at y = 5.
        (
            7,
            entity(
                152,
                0,
                reals(&[
                    10.0, 5.0, 4.0, 6.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0,
                ]),
            ),
        ),
        // Frustum h 10 from r 5 to r 2.
        (
            9,
            entity(
                156,
                0,
                reals(&[10.0, 5.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]),
            ),
        ),
        // Ellipsoid 3 × 2 × 1.
        (
            11,
            entity(
                168,
                0,
                reals(&[3.0, 2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]),
            ),
        ),
        // Half a turn of the rectangle x 2..4, z 0..3 about z.
        (
            13,
            entity(
                162,
                0,
                vec![
                    Value::Int(29),
                    Value::Real(0.5),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(1.0),
                ],
            ),
        ),
        // The square 0..2 in xy extruded 5 up z.
        (
            15,
            entity(
                164,
                0,
                vec![
                    Value::Int(49),
                    Value::Real(5.0),
                    Value::Real(0.0),
                    Value::Real(0.0),
                    Value::Real(1.0),
                ],
            ),
        ),
        // The block twice: as it stands, and moved 100 along x.
        (
            17,
            entity(
                124,
                0,
                reals(&[1.0, 0.0, 0.0, 100.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0]),
            ),
        ),
        (
            19,
            entity(
                184,
                0,
                vec![
                    Value::Int(2),
                    Value::Int(1),
                    Value::Int(1),
                    Value::Int(0),
                    Value::Int(17),
                ],
            ),
        ),
    ];
    entities.extend(square(
        21,
        [
            [2.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 0.0, 3.0],
            [2.0, 0.0, 3.0],
        ],
    ));
    entities.extend(square(
        41,
        [
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [0.0, 2.0, 0.0],
        ],
    ));
    let deck = file(entities);
    let mut reader = reader(&deck);
    let volume = |reader: &Reader<'_>, shape: &Shape| {
        ogeom_algo::volume_properties(
            &reader.model,
            shape,
            ogeom_mesh::Deflection::with_chord(1e-3).unwrap(),
            T,
        )
        .unwrap()
        .mass
    };
    for (de, want, within) in [
        (5, 8000.0 - pi * 25.0 * 20.0, 1e-6),
        (7, (10.0 + 6.0) / 2.0 * 5.0 * 4.0, 1e-9),
        (9, pi * 10.0 / 3.0 * (25.0 + 10.0 + 4.0), 1e-6),
        // Exact on its equation (below); the mesh measuring the volume
        // falls short by the chord over the area, a part in a thousand.
        (11, 4.0 / 3.0 * pi * 6.0, 2e-3),
        (13, 0.5 * pi * (16.0 - 4.0) * 3.0, 1e-6),
        (15, 20.0, 1e-9),
    ] {
        // The boolean tree needs the booleans; without them it is
        // refused, naming the feature, and the primitives still build.
        if de == 5 && !cfg!(feature = "iges-csg") {
            let refused = reader.csg_solids(de, None).unwrap_err().to_string();
            assert!(refused.contains("iges-csg"), "{refused}");
            continue;
        }
        let solids = reader.csg_solids(de, None).unwrap();
        let [solid] = solids.as_slice() else {
            panic!("D{de} is one solid");
        };
        let got = volume(&reader, solid);
        assert!(
            (got - want).abs() <= within * want.max(1.0),
            "D{de}: {got} against {want}"
        );
    }
    // The ellipsoid's surface on its own equation, at points spread
    // over every face.
    let ellipsoid = reader.csg_solids(11, None).unwrap().remove(0);
    for face in ogeom_topo::explore(
        &reader.model,
        &ellipsoid,
        ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
    )
    .unwrap()
    {
        let data = reader
            .model
            .node(&face)
            .unwrap()
            .data()
            .as_face()
            .unwrap()
            .clone();
        let surface = reader
            .model
            .geometry()
            .surface(data.surface)
            .unwrap()
            .clone();
        let ((u0, u1), (v0, v1)) = ogeom_geom::Surface::domain(&surface);
        for i in 0..=6 {
            for j in 0..=6 {
                let (u, v) = (
                    u0 + (u1 - u0) * f64::from(i) / 6.0,
                    v0 + (v1 - v0) * f64::from(j) / 6.0,
                );
                let p = ogeom_geom::Surface::point_at(&surface, u, v, T).unwrap();
                let residual = p.x * p.x / 9.0 + p.y * p.y / 4.0 + p.z * p.z - 1.0;
                assert!(residual.abs() < 1e-9, "off the ellipsoid: {p:?}");
            }
        }
    }
    let placed = reader.csg_solids(19, None).unwrap();
    assert_eq!(placed.len(), 2);
    let centres: Vec<Point> = placed
        .iter()
        .map(|s| {
            ogeom_algo::volume_properties(&reader.model, s, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .centre
        })
        .collect();
    assert!(
        centres
            .iter()
            .any(|c| c.distance(Point::new(10.0, 10.0, 10.0)) < 1e-9)
    );
    assert!(
        centres
            .iter()
            .any(|c| c.distance(Point::new(110.0, 10.0, 10.0)) < 1e-9)
    );
}
