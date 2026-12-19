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
    for reverse in [false, true] {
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
        let request = || BlendRequest::new().round(edges.iter().cloned(), R);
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
        // about their vertices (33-point Gauss rule) are -0.00009118699824
        // and -0.000171703808845. Allow accumulated plane/trim roundoff.
        let props = a::volume_properties(&m, out, Default::default(), T).unwrap();
        assert_eq!(props.deflection, 0.);
        assert!(
            (props.mass - 157.1672771690659).abs() < 1e-9,
            "{}",
            props.mass
        );
        // A column at the underside centroid, below, within and above the
        // 0.00048990-high fill, then points 0.0001 either side of each
        // signed chart at (0.3,0.4), from the independent rational nets.
        for (state, x, y, z) in [
            (
                Out,
                -2.5430917995856976,
                2.8849360725572866,
                -5.904533238640212,
            ),
            (
                In,
                -2.5424174996319926,
                2.8851580105353225,
                -5.904692994406085,
            ),
            (
                Out,
                -2.541743199678288,
                2.8853799485133584,
                -5.904852750171958,
            ),
            (
                In,
                -2.4172340230231204,
                2.946007903907983,
                -5.859662152736625,
            ),
            (
                Out,
                -2.4171956453316326,
                2.946026412430985,
                -5.859857561506573,
            ),
            (
                In,
                -2.4585793386010675,
                2.9055474336690286,
                -5.864061504862846,
            ),
            (
                Out,
                -2.4585111468108796,
                2.9055310874399525,
                -5.864248808574892,
            ),
            (
                In,
                0.01811095326093941,
                0.3732827197540962,
                -4.073547132005139,
            ),
            (
                Out,
                0.018145962155952832,
                0.3731403925968637,
                -4.073683210503015,
            ),
            (
                In,
                0.09342128138948046,
                0.3875475611573437,
                -4.057957307143667,
            ),
            (
                Out,
                0.09345220217560261,
                0.38743227618634635,
                -4.058117785430197,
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
        for kind in [ShapeType::Vertex, ShapeType::Edge, ShapeType::Face] {
            for old in explore_unique(&m, &base, kind).unwrap() {
                named.extend_from_slice(built.history.trace(&old));
                named.extend_from_slice(built.history.generated(&old));
            }
        }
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
}
