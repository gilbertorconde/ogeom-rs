// Solids whose side face lies on a trimmed or an offset cone, as a
// boundary representation built by the kernel and then written: each is a
// frustum from `make_cone` whose side surface is swapped for a wrapper of
// the same cone, so the face's edges and charts stay on it.

use ogeom_core::Tolerances;
use ogeom_geom::{ConeSurface, OffsetSurface, Surface as _, SurfaceGeometry, TrimmedSurface};
use ogeom_math::{Axis, Cone, Direction, Frame, Point, Transform, Vector};
use ogeom_topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const TOL: Tolerances = Tolerances::millimetres();

/// The ways the side surface is wrapped.
#[derive(Clone, Copy, Debug)]
pub enum Wrap {
    /// A trim of the cone, its window past the face by one each way.
    Trimmed,
    /// A trim of a trim, the inner window wider still.
    Nested,
    /// An offset of another cone that lands on the side.
    Offset,
    /// A trim of such an offset.
    TrimmedOffset,
    /// An offset of a trim of such a cone.
    OffsetTrimmed,
    /// The cone itself, as built.
    Bare,
}

/// How the solid is placed.
#[derive(Clone, Copy, Debug)]
pub enum Place {
    None,
    Rotated,
    Mirrored,
    Scaled,
}

/// The offset distance of the offset wraps.
pub const OFFSET: f64 = 0.5;
/// The scale of [`Place::Scaled`].
pub const SCALE: f64 = 2.0;

/// The frustum's volume, placed as `place` places it.
pub fn volume(base: f64, top: f64, height: f64, place: Place) -> f64 {
    let v = core::f64::consts::PI * height * (base * base + base * top + top * top) / 3.0;
    match place {
        Place::Scaled => v * SCALE.powi(3),
        _ => v,
    }
}

/// The placement of `place`.
pub fn transform(place: Place) -> Option<Transform> {
    match place {
        Place::None => None,
        Place::Rotated => {
            let axis = Axis::new(
                Point::new(1.0, 2.0, 3.0),
                Direction::new(Vector::new(1.0, 1.0, 0.5), TOL).unwrap(),
            );
            Some(Transform::rotation(axis, 0.7))
        }
        Place::Mirrored => Some(Transform::plane_mirror(
            Point::new(3.0, 0.0, 0.0),
            Direction::new(Vector::new(1.0, 0.0, 0.0), TOL).unwrap(),
        )),
        Place::Scaled => Some(Transform::scaling(Point::new(1.0, 0.0, 0.0), SCALE, TOL).unwrap()),
    }
}

/// A frustum from radius `base` to `top` over `height` along `z`, its side
/// face on a cone wrapped as `wrap`, placed as `place`.
pub fn frustum(base: f64, top: f64, height: f64, wrap: Wrap, place: Place) -> (Model, Shape) {
    let mut model = Model::new();
    let shape = frustum_in(&mut model, base, top, height, wrap, place);
    (model, shape)
}

/// Two frusta side by side in one compound, the second moved along `x`
/// by 40: the first wrapped as `first`, the second as `second`.
pub fn pair(first: (f64, f64, f64, Wrap), second: (f64, f64, f64, Wrap)) -> (Model, Shape) {
    let mut model = Model::new();
    let a = frustum_in(&mut model, first.0, first.1, first.2, first.3, Place::None);
    let b = frustum_in(
        &mut model,
        second.0,
        second.1,
        second.2,
        second.3,
        Place::None,
    );
    let b = model.placed(&b, Transform::translation(Vector::new(40.0, 0.0, 0.0)));
    let both = model.add_compound(&[a, b]).unwrap();
    (model, both)
}

/// [`frustum`], built in `model`.
pub fn frustum_in(
    model: &mut Model,
    base: f64,
    top: f64,
    height: f64,
    wrap: Wrap,
    place: Place,
) -> Shape {
    let solid = ogeom_algo::make_cone(model, Frame::WORLD, base, top, height, TOL)
        .unwrap()
        .shape;
    let mut side = None;
    for face in explore_unique(model, &solid, ShapeType::Face).unwrap() {
        let NodeData::Face(data) = model.node(&face).unwrap().data() else {
            continue;
        };
        if let SurfaceGeometry::Cone(cone) = model.geometry().surface(data.surface).unwrap() {
            side = Some((face.clone(), data.surface, *cone));
        }
    }
    let (face, id, bare) = side.expect("a frustum has a side on a cone");
    let (lo, hi) = chart_heights(model, &face, id);
    // Past the face by `by` each way, short of the apex.
    let apex = bare.apex_height();
    let past = |by: f64| {
        let (mut a, mut b) = (lo - by, hi + by);
        if apex <= lo {
            a = a.max(apex);
        }
        if apex >= hi {
            b = b.min(apex);
        }
        (a, b)
    };
    let (window, wider) = (past(1.0), past(2.0));
    let bare = ConeSurface::new(bare.cone(), past(3.0)).unwrap();
    let u = (0.0, core::f64::consts::TAU);
    let trim = |s: SurfaceGeometry, v: (f64, f64)| -> SurfaceGeometry {
        SurfaceGeometry::Trimmed(Box::new(TrimmedSurface::new(s, u, v, TOL).unwrap()))
    };
    let offset = |s: SurfaceGeometry| -> SurfaceGeometry {
        SurfaceGeometry::Offset(Box::new(OffsetSurface::new(s, OFFSET).unwrap()))
    };
    let wrapped = match wrap {
        Wrap::Trimmed => trim(bare.into(), window),
        Wrap::Nested => trim(trim(bare.into(), wider), window),
        Wrap::Offset => offset(beneath(&bare).into()),
        Wrap::TrimmedOffset => trim(offset(beneath(&bare).into()), window),
        Wrap::OffsetTrimmed => offset(trim(beneath(&bare).into(), window)),
        Wrap::Bare => bare.into(),
    };
    // The wrapped surface is the bare one at every parameter of the face.
    for (u, v) in [(0.3, lo), (2.0, hi), (4.0, 0.5 * (lo + hi))] {
        let (a, b) = (
            bare.point_at(u, v, TOL).unwrap(),
            wrapped.point_at(u, v, TOL).unwrap(),
        );
        assert!(a.distance(b) < 1e-12, "{wrap:?}: {a:?} against {b:?}");
    }
    *model.geometry_mut().surface_mut(id).unwrap() = wrapped;
    match transform(place) {
        Some(t) => model.placed(&solid, t),
        None => solid,
    }
}

/// The cone an offset by [`OFFSET`] lands on `side`'s at every parameter:
/// its frame moved back along the axis by the offset's rise, its radius
/// less the offset's reach.
fn beneath(side: &ConeSurface) -> ConeSurface {
    let cone = side.cone();
    let (sin, cos) = cone.half_angle().sin_cos();
    let frame = cone.frame();
    let origin = frame.origin() + frame.z().vector() * (OFFSET * sin);
    let frame = Frame::new(origin, frame.z(), frame.x(), TOL).unwrap();
    let under = Cone::new(
        frame,
        cone.reference_radius() - OFFSET * cos,
        cone.half_angle(),
        TOL,
    )
    .unwrap();
    let (_, v) = side.domain();
    ConeSurface::new(under, v).unwrap()
}

/// The lowest and highest `v` the face's charts reach.
fn chart_heights(model: &Model, face: &Shape, on: ogeom_topo::SurfaceId) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for edge in explore_unique(model, face, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        for representation in &data.representations {
            let (curves, range, surface) = match representation {
                ogeom_topo::EdgeRepr::PCurve {
                    curve,
                    range,
                    surface,
                    ..
                } => (vec![*curve], *range, *surface),
                ogeom_topo::EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    surface,
                    ..
                } => (vec![*forward, *reversed], *range, *surface),
                _ => continue,
            };
            if surface != on {
                continue;
            }
            for curve in curves {
                let chart = model.geometry().pcurve(curve).unwrap();
                for t in [range.0, range.1] {
                    let v = ogeom_geom::Curve2d::point_at(chart, t, TOL).unwrap().y;
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
        }
    }
    (lo, hi)
}

/// The frustum from 10 to 12 over 4 with a slab cut off its top by a
/// plane turned 0.35 about `x`, its cone faces then wrapped as `wrap`: the
/// cut leaves an ellipse on the side, charted by a spline.
#[cfg(feature = "iges-csg")]
pub fn cut_frustum(wrap: Wrap) -> (Model, Shape) {
    let mut model = Model::new();
    let solid = ogeom_algo::make_cone(&mut model, Frame::WORLD, 10.0, 12.0, 4.0, TOL)
        .unwrap()
        .shape;
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (40.0, 40.0, 10.0), TOL)
        .unwrap()
        .shape;
    let block = model.placed(
        &block,
        Transform::translation(Vector::new(-20.0, -20.0, 3.0)),
    );
    let x = Direction::new(Vector::new(1.0, 0.0, 0.0), TOL).unwrap();
    let block = model.placed(
        &block,
        Transform::rotation(Axis::new(Point::new(0.0, 0.0, 0.0), x), 0.35),
    );
    let cut = ogeom_bool::cut(&mut model, &solid, &block, TOL)
        .unwrap()
        .shape;
    let cones: Vec<_> = model
        .geometry()
        .surfaces()
        .filter_map(|(id, s)| match s {
            SurfaceGeometry::Cone(c) => Some((id, *c)),
            _ => None,
        })
        .collect();
    let u = (0.0, core::f64::consts::TAU);
    for (id, bare) in cones {
        let carrier: SurfaceGeometry = ConeSurface::new(bare.cone(), (-3.0, 7.0)).unwrap().into();
        let trim = |s: SurfaceGeometry, v: (f64, f64)| -> SurfaceGeometry {
            SurfaceGeometry::Trimmed(Box::new(TrimmedSurface::new(s, u, v, TOL).unwrap()))
        };
        let wrapped = match wrap {
            Wrap::Trimmed => trim(carrier, (-1.0, 5.0)),
            Wrap::Nested => trim(trim(carrier, (-2.0, 6.0)), (-1.0, 5.0)),
            _ => panic!("the cut frustum is trimmed or nested"),
        };
        *model.geometry_mut().surface_mut(id).unwrap() = wrapped;
    }
    (model, cut)
}
