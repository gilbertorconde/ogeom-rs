//! A re-entrant edge with a convex round at either end. One contact runs
//! off a finite face, across the plane capping the other convex round.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{
    self as a,
    Containment::{In, Out},
};
use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Overflow};
use ogeom_geom::{Curve2d, Curve3d, Surface};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{EdgeRepr, Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const R: f64 = 0.2097104663609563;

fn body(m: &mut Model, shift: Vector, reverse: bool) -> (Shape, [Shape; 3]) {
    let mut block = |o: Point, z, x, size| {
        let frame = Frame::new(
            o + shift,
            Direction::new(z, T).unwrap(),
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        a::make_box(m, frame, size, T).unwrap().shape
    };
    let a = block(
        Point::new(1.9711366376400945, 1.688976016857477, -1.965278411247911),
        Vector::new(
            -0.37581310011803404,
            0.7521088007359983,
            -0.5413842125839384,
        ),
        Vector::new(0., -0.5842094020234341, -0.8116029661031443),
        (2.447918839719465, 3.2670668705967256, 4.744287015336894),
    );
    let b = block(
        Point::new(-1.2577143140986524, 0.6316597461961679, 1.1784839606354511),
        Vector::new(
            0.543761395372303,
            -0.047821202511985045,
            -0.8378762900888614,
        ),
        Vector::new(
            -0.839239861364298,
            -0.030984376461845535,
            -0.5428779084771314,
        ),
        (4.8414207875282536, 5.791985980538067, 5.128244085213318),
    );
    let (a, b) = if reverse { (b, a) } else { (a, b) };
    let solid = ogeom_bool::fuse(m, &a, &b, T).unwrap().shape;
    let all = explore_unique(m, &solid, ShapeType::Edge).unwrap();
    let vertices = [
        Point::new(0.18817142655660124, 3.82709883275547, -6.520498692414364),
        Point::new(-2.5040127816163102, 2.940997749136551, -5.88266393106686),
        Point::new(0.15658654403298555, 0.33568458355251163, -4.007303058671775),
        Point::new(-2.5322864650447414, 0.23641254297531233, -5.746650559344275),
    ];
    let edges = [0, 1, 2].map(|i| {
        let p = vertices[i] + (vertices[i + 1] - vertices[i]) * 0.5 + shift;
        all.iter()
            .find(|e| {
                let (c, (lo, hi)) = a::placed_edge_curve(m, e, T).unwrap().unwrap();
                c.point_at(f64::midpoint(lo, hi), T).unwrap().distance(p) < T.confusion()
            })
            .unwrap()
            .clone()
    });
    (solid, edges)
}

#[test]
fn only_explicit_trim_carries_the_signed_end_over_the_wall() {
    check_trim(false);
}

#[test]
fn the_signed_trim_keeps_its_material_when_placed_and_reordered() {
    check_trim(true);
}

fn check_trim(reverse: bool) {
    let mut m = Model::new();
    let shift = if reverse {
        Vector::new(-7., 21., 12.)
    } else {
        Vector::ZERO
    };
    let (base, mut edges) = body(&mut m, shift, reverse);
    if reverse {
        edges.rotate_left(1);
    }
    let request = || {
        let repeated = reverse.then(|| edges[0].reversed());
        BlendRequest::new().round(edges.iter().cloned().chain(repeated), R)
    };
    let mut trim = Overflow::none();
    trim.trim_through = true;
    if !reverse {
        let mut held = trim;
        held.hold_edge = true;
        let mut end_held = trim;
        end_held.hold_edge_at_end = true;
        for policy in [Overflow::default(), held, end_held] {
            let err = request()
                .overflow(policy)
                .build(&mut m, &base, T)
                .unwrap_err();
            assert!(err.to_string().contains("contact runs off a face"), "{err}");
        }
    }
    let built = request().overflow(trim).build(&mut m, &base, T).unwrap();
    let out = &built.shape;
    assert!(a::check(&m, out, T).unwrap().is_valid());
    let mesh = ogeom_mesh::triangulate(
        &m,
        out,
        ogeom_mesh::Deflection::with_chord(0.0001).unwrap(),
        T,
    )
    .unwrap();
    assert!(mesh.is_closed());
    // Divergence integral independent of the sewn solid: from the union
    // (157.2180534590422) subtract the two r²(1-π/4) spandrels, add
    // r²(tan(θ/2)-θ/2) along the crease, shortening each length by
    // 1/3 the sum of its contact stations. The two signed end fluxes
    // about their vertices (96-point Gauss rule on Kato ribbons) are
    // -0.000111631738516 and -0.000158639956587. Allow 1e-7 mm³ for
    // the fitted sectors, well below the change from a different law.
    let props = a::volume_properties(&m, out, Default::default(), T).unwrap();
    assert_eq!(props.deflection, 0.);
    assert!(
        (props.mass - 157.16726978817786).abs() < 1e-7,
        "{}",
        props.mass
    );
    // Columns through the 0.00002256 mm cylindrical fill and the
    // 0.00056584 mm Kato roof at the underside centroid (invert the
    // exact ribbons in S,U). The remaining witnesses lie between the
    // ribbon blend and a two-chart graph with identical end conics. Test both
    // signs at both ends, including the corner away from the wall.
    for (state, x, y, z) in [
        (Out, -2.546318317255, 2.872597593045, -5.90620184562),
        (In, -2.546306051246, 2.872596514309, -5.906220746186),
        (Out, -2.546293785237, 2.872595435572, -5.906239646752),
        (
            Out,
            -2.5431440635425893,
            2.8849188704844493,
            -5.9045208562154246,
        ),
        (
            In,
            -2.5423652356751005,
            2.8851752126081567,
            -5.904705376830873,
        ),
        (
            Out,
            -2.541586407807612,
            2.885431554731864,
            -5.904889897446321,
        ),
        (
            In,
            -2.42850419497355,
            2.9021561289482287,
            -5.857919947541754,
        ),
        (
            Out,
            -2.4985058015656856,
            2.9044136210043527,
            -5.880013247464118,
        ),
        (
            In,
            -2.4001940520488585,
            3.004896738369351,
            -5.846265731122373,
        ),
        (
            Out,
            -2.3526752743358808,
            2.959910668179186,
            -5.8420236141470765,
        ),
        (
            In,
            0.12306932101815894,
            0.3552334322144272,
            -4.033147195905029,
        ),
        (
            Out,
            0.1589072224346898,
            0.3653718956850236,
            -4.031576316650798,
        ),
        (
            In,
            -0.02369934795337389,
            0.34585102056365136,
            -4.051832630980707,
        ),
        (
            Out,
            -0.09312005508499546,
            0.39842480591213325,
            -4.124180104045553,
        ),
    ] {
        let p = Point::new(x, y, z) + shift;
        assert_eq!(
            a::classify_in_solid_exact(&m, out, p, T).unwrap(),
            state,
            "{p:?}"
        );
    }
    let faces = explore_unique(&m, out, ShapeType::Face).unwrap();
    let mut named = Vec::new();
    let mut exposed = false;
    for kind in [ShapeType::Vertex, ShapeType::Edge, ShapeType::Face] {
        for old in explore_unique(&m, &base, kind).unwrap() {
            let images = built.history.generated(&old);
            for (i, image) in images.iter().enumerate() {
                assert!(!images[..i].iter().any(|g| g.is_same(image)));
            }
            if kind == ShapeType::Vertex
                && images
                    .iter()
                    .any(|s| m.kind_of(s).unwrap() == ShapeType::Face)
            {
                let outward = ogeom_topo::ancestors_of(&m, &base, &old, ShapeType::Face)
                    .unwrap()
                    .iter()
                    .fold(Vector::ZERO, |sum, f| {
                        sum + a::face_normal(&m, f, T).unwrap().1
                    });
                for f in images
                    .iter()
                    .filter(|s| m.kind_of(s).unwrap() == ShapeType::Face)
                {
                    let id = m.node(f).unwrap().data().as_face().unwrap().surface;
                    let surface = m.geometry().surface(id).unwrap();
                    // The wall and carrier are the second block's x and z
                    // maxima. Check each bicubic support reaching the wall:
                    // a negative layer thinner than confusion can escape
                    // all the material probes. Allow only rounding of the
                    // translated coordinates and the two dot products.
                    let o = Point::new(-1.2577143140986524, 0.6316597461961679, 1.1784839606354511)
                        + shift;
                    let w = Vector::new(
                        -0.839239861364298,
                        -0.030984376461845535,
                        -0.5428779084771314,
                    );
                    let h = Vector::new(
                        0.543761395372303,
                        -0.047821202511985045,
                        -0.8378762900888614,
                    );
                    let ogeom_geom::SurfaceGeometry::BSpline(s) = surface else {
                        panic!("missing Kato sector")
                    };
                    let grid = s.grid();
                    for i in 3..grid.u_count() {
                        for j in 3..grid.v_count() {
                            let mut high = f64::NEG_INFINITY;
                            let mut low = f64::INFINITY;
                            let mut past = false;
                            for a in i - 3..=i {
                                for b in j - 3..=j {
                                    let p = grid.get(a, b).unwrap().point() - o;
                                    past |= w.dot(p) >= 4.8414207875282536;
                                    let g = h.dot(p) - 5.128244085213318;
                                    high = high.max(g);
                                    low = low.min(g);
                                }
                            }
                            if past {
                                exposed = true;
                                assert!(
                                    low >= -1e-13 && high > 1e-13,
                                    "span heights {low}..{high}"
                                );
                            }
                        }
                    }
                    // Tangency on the boundary does not detect a fold
                    // within the first knot interval of a point fan.
                    for d in [1e-2, 1e-3, 1e-4, 1e-5] {
                        for u in [d, 1. - d] {
                            for v in [d / 4., d, 4. * d] {
                                let (a, b) = surface.d1_at(u, v, T).unwrap();
                                assert!(a.cross(b).dot(outward) > 0., "fold at {u},{v}");
                            }
                        }
                    }
                }
            }
            named.extend_from_slice(built.history.trace(&old));
            named.extend_from_slice(built.history.generated(&old));
        }
    }
    assert!(exposed, "no sector reaches the wall");
    assert!(faces.iter().all(|f| named.iter().any(|s| s.is_same(f))));
    for e in &edges {
        assert!(built.history.is_deleted(e));
        assert!(
            built
                .history
                .generated(e)
                .iter()
                .any(|s| faces.iter().any(|f| f.is_same(s)))
        );
    }
    for f in &faces {
        let id = m.node(f).unwrap().data().as_face().unwrap().surface;
        let surface = m.geometry().surface(id).unwrap();
        for e in explore_unique(&m, f, ShapeType::Edge).unwrap() {
            let data = m.node(&e).unwrap().data().as_edge().unwrap();
            let Some((space, (lo, hi))) = a::placed_edge_curve(&m, &e, T).unwrap() else {
                assert!(data.degenerate);
                continue;
            };
            let Some(EdgeRepr::PCurve { curve, .. }) = data.pcurve_on(id) else {
                panic!("missing trim")
            };
            let pc = m.geometry().pcurve(*curve).unwrap();
            if matches!(space, ogeom_geom::Curve::BSpline(_)) {
                assert!(data.same_parameter());
            }
            for i in 1..16 {
                let t = lo + (hi - lo) * f64::from(i) / 16.;
                let uv = pc.point_at(t, T).unwrap();
                assert!(
                    surface
                        .point_at(uv.x, uv.y, T)
                        .unwrap()
                        .distance(space.point_at(t, T).unwrap())
                        <= data.tolerance.get()
                );
            }
        }
    }
}
