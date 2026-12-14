//! A prism that stops on faces: each line of the sweep ends where it first
//! meets one of the limits, at a different length for each.

use ogeom_algo::sweep::roles::{SWEEP_BOTTOM, SWEEP_TOP};
use ogeom_algo::{Built, Containment, CurveHit, Hit, curve_hit};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve, LineCurve, SurfaceGeometry};
use ogeom_math::{Aabb, Axis, Direction, Plane, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, Location, Model, NodeData, Shape, ShapeType, explore, explore_unique};

/// Extrude `profile` (a planar face) along `direction`, each line of the
/// sweep ending where it first meets one of `limits`, moved `offset` along
/// `direction` first: the prism "up to face" when a limit is a face, and
/// "up to next" when it is a part, whose faces then all count.
///
/// The rules it keeps:
///
/// - A limit is met as trimmed: each line stops on the first limit face it
///   crosses inside that face's trim, as [`curve_hit`] finds it. A face
///   with no boundary (a natural face, [`make_natural_face`](ogeom_algo::make_natural_face),
///   of a cylinder, a plane, an offset surface) is its whole surface: each
///   line stops where it first meets that surface, and nothing past the
///   meeting survives, the part of the prism beyond a surface that bends
///   back over the profile included. The profile stands on one side of
///   such a surface. A line that meets no limit is refused by name.
/// - Only what lies ahead of the profile counts: a limit, or the part of
///   one, behind the profile's plane stops nothing, so a limit wholly
///   behind leaves its lines with nothing to meet. The direction is the
///   caller's and is never turned round.
/// - Lines stop at different lengths: two limits over different parts of
///   the profile give a stepped end, each part ending on the nearer limit
///   above it, with a wall where the step is.
/// - A limit that bends back over itself, a cylinder's side across the
///   travel, stops each line where it first meets it: nothing beyond that
///   meeting survives, the far side included.
/// - A face the direction runs along (a plane holding the direction, a
///   cylinder about it) stops no line: its lines graze it and cross
///   nothing. A curved limit whose silhouette, where it turns edge-on to
///   the direction, falls over the profile is refused: the lines there
///   only touch it, and whether a touch stops a line is not decided by
///   guessing.
/// - A negative `offset` stops each line short of its limit by that much
///   along the direction, a positive one carries it past.
///
/// The profile may be a shell or compound of planar faces in one plane, as
/// [`sweep_each_face`](ogeom_algo::sweep_each_face) takes them: each face
/// is extruded up to the limits on its own, faces apart into a compound of
/// solids, and an edge two faces share sweeps one wall between their
/// solids, glued into a compsolid.
///
/// History: each profile edge generates its pieces of wall, the profile
/// survives as the near end, and each far-end face is derived from the
/// limit face it lies on. The near end carries
/// [`SWEEP_BOTTOM`](ogeom_algo::sweep::roles::SWEEP_BOTTOM) derived from
/// the profile, each far-end face
/// [`SWEEP_TOP`](ogeom_algo::sweep::roles::SWEEP_TOP) derived from its
/// limit face, which also generates it in the history.
///
/// Built as a prism long enough to pass every limit, less the region each
/// limit face casts ahead of itself along the direction: the face cut to
/// the column of the profile's lines ahead of its plane, and swept on past
/// the prism's end. The result is then measured line by
/// line against the limits before it is returned: a prism whose length
/// along any measured line differs from where [`curve_hit`] finds that
/// line's limit is refused rather than returned.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// the profile is not a planar face, the direction lies in its plane, the
/// offset is not finite, the limits hold no face, every limit lies behind
/// the profile, some line meets no limit, a curved limit face turns
/// edge-on to the direction over the profile, or the profile stands on
/// both sides of a limit's whole surface;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if the built
/// prism does not end where its lines meet the limits; as the prism and
/// the booleans otherwise.
pub fn make_prism_until(
    model: &mut Model,
    profile: &Shape,
    direction: Direction,
    limits: &[Shape],
    offset: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    prism_until(model, profile, direction, 0.0, limits, offset, tol)
}

/// [`make_prism_until`] with every wall leaning by `taper`, as
/// [`make_prism_tapered`](ogeom_algo::make_prism_tapered) leans them: a
/// tapered pad up to faces.
///
/// Each wall is the tapered prism's own, drawing in (a negative taper) or
/// out at the taper's angle from the profile, and the solid ends on the
/// limits by the same rules and with the same history and roles as
/// [`make_prism_until`]. The region a trimmed limit face casts past itself
/// is the face cut to the tapered prism's reach and carried on along the
/// direction, so a step between two limits stands along the direction, not
/// direction, not
/// along the taper. The direction is square to the profile, as the
/// tapered prism's travel is. A zero taper is [`make_prism_until`]. A
/// profile of several faces is taken as there, except that faces sharing
/// an edge are refused, as the tapered prism refuses them.
///
/// # Errors
///
/// As [`make_prism_until`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// the direction is not square to the profile, the taper is not below a
/// right angle, or the tapered prism refuses the profile (an edge neither
/// straight nor a full circle, a loop the taper collapses before the
/// limits).
pub fn make_prism_until_tapered(
    model: &mut Model,
    profile: &Shape,
    direction: Direction,
    taper: f64,
    limits: &[Shape],
    offset: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !taper.is_finite() {
        ogeom_bail!(Construction, "a taper of {taper} is not an angle");
    }
    prism_until(model, profile, direction, taper, limits, offset, tol)
}

/// The prism up to faces, its walls leaning by `taper` (zero for upright).
fn prism_until(
    model: &mut Model,
    profile: &Shape,
    direction: Direction,
    taper: f64,
    limits: &[Shape],
    offset: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let tapered = taper.abs() > tol.angular();
    if matches!(
        model.kind_of(profile)?,
        ShapeType::Shell | ShapeType::Compound
    ) {
        if tapered {
            let mut seen: Vec<Shape> = Vec::new();
            for face in explore(model, profile, Filter::OfType(ShapeType::Face))? {
                let edges = explore(model, &face, Filter::OfType(ShapeType::Edge))?;
                if edges.iter().any(|e| seen.iter().any(|s| s.is_same(e))) {
                    ogeom_bail!(
                        Construction,
                        "two faces of the profile share an edge, and a taper leans its \
                         wall away from each face into the other; taper faces that share \
                         no edge"
                    );
                }
                seen.extend(edges);
            }
        }
        return ogeom_algo::sweep_each_face(model, profile, None, tol, |model, face| {
            prism_until(model, face, direction, taper, limits, offset, tol)
        });
    }
    if model.kind_of(profile)? != ShapeType::Face {
        ogeom_bail!(
            Construction,
            "a prism up to faces extrudes a planar face, or a shell or compound of them"
        );
    }
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a prism up to faces extrudes a planar face");
    };
    // The profile is read in its own chart: points inside it are asked of
    // it, as the prism asks.
    ogeom_algo::trimmed_or_fitted_where_bare(model, profile, tol)?;
    if !offset.is_finite() {
        ogeom_bail!(Construction, "an offset of {offset} is not a distance");
    }
    let d = direction.vector();
    let rise = d.dot(plane.normal().vector());
    if rise.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the direction lies in the profile's plane; a prism leaves its plane"
        );
    }
    if tapered && rise.abs() < 1.0 - tol.angular() {
        ogeom_bail!(
            Construction,
            "a tapered prism up to faces travels square to its profile"
        );
    }
    let ahead = Ahead {
        origin: plane.origin(),
        normal: plane.normal().vector(),
        rise,
    };

    // The limits' faces, moved by the offset: each kept beside the face
    // the caller named, which the far end is derived from.
    let shift =
        (offset != 0.0).then(|| Location::of(model.add_datum(Transform::translation(d * offset))));
    let mut faces: Vec<(Shape, Shape)> = Vec::new();
    for limit in limits {
        for face in explore(model, limit, Filter::OfType(ShapeType::Face))? {
            let moved = shift
                .as_ref()
                .map_or_else(|| face.clone(), |by| face.moved(by));
            faces.push((face, moved));
        }
    }
    if faces.is_empty() {
        ogeom_bail!(Construction, "the limits hold no face to stop on");
    }

    // A face with no boundary stands for its whole surface.
    let mut surfaces: Vec<bool> = Vec::with_capacity(faces.len());
    for (_, moved) in &faces {
        surfaces.push(model.children_of(moved)?.is_empty());
    }

    // A prism reaching past every limit: past a trimmed face's box, and
    // past where the profile's lines first meet a whole surface.
    let profile_box = ogeom_algo::shape_bounds(model, profile, tol)?;
    let mut far = f64::NEG_INFINITY;
    for ((_, moved), surface) in faces.iter().zip(&surfaces) {
        far = far.max(if *surface {
            first_meeting(model, profile, moved, direction, &profile_box, tol)?
        } else {
            ahead.span(&ogeom_algo::shape_bounds(model, moved, tol)?).1
        });
    }
    if far <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "every limit lies behind the profile; a prism up to faces runs \
             along its direction only"
        );
    }
    let mut reach = far + 0.25 * (far + profile_box.diagonal()) + 1.0;
    let (prism, column) = if tapered {
        // A taper drawing in collapses the profile at some height: the
        // prism reaches as far short of that as it must.
        let mut tries = 0;
        loop {
            match ogeom_algo::make_prism_tapered(model, profile, d * reach, taper, tol) {
                Ok(prism) => {
                    let column =
                        upright_cover(model, &plane, &prism.shape, d * (2.0 * reach), tol)?;
                    break (prism, column);
                }
                Err(_) if tries < 6 && reach > far * 1.01 => {
                    reach = (far * 1.01).max(reach * 0.75);
                    tries += 1;
                }
                Err(e) => return Err(e),
            }
        }
    } else {
        let prism = ogeom_algo::make_prism(model, profile, d * reach, tol)?;
        let column = ogeom_algo::make_prism(model, profile, d * (2.0 * reach), tol)?.shape;
        (prism, column)
    };
    let mut history = prism.history;
    let mut solid = prism.shape;
    let lines = tapered.then(|| solid.clone());

    // Less the region each limit face casts ahead of itself, each face
    // first cut to the column of lines the prism sweeps: what of it lies
    // outside that column, or behind the profile, stops none of them.
    for ((_, moved), surface) in faces.iter().zip(&surfaces) {
        if *surface {
            continue;
        }
        for cast in casting(model, moved, &column, &ahead, direction, tol)? {
            let shadow = ogeom_algo::make_prism(model, &cast, d * (2.0 * reach), tol)?.shape;
            let cut = ogeom_bool::cut(model, &solid, &shadow, tol)?;
            history = history.then(&cut.history);
            solid = cut.shape;
            if explore(model, &solid, Filter::OfType(ShapeType::Face))?.is_empty() {
                ogeom_bail!(
                    Construction,
                    "the limits meet the profile itself; nothing is left to extrude"
                );
            }
        }
    }

    // Less what lies past each whole surface: the prism kept on the
    // profile's side of it, and of what that leaves, only the pieces that
    // stand on the profile.
    if surfaces.iter().any(|s| *s) {
        let inside = profile_point(model, profile, tol)?;
        for ((_, moved), surface) in faces.iter().zip(&surfaces) {
            if !*surface {
                continue;
            }
            one_side(model, profile, moved, inside, tol)?;
            let half = ogeom_algo::make_half_space(model, moved, inside, tol)?.shape;
            let common = ogeom_bool::common(model, &solid, &half, tol)?;
            history = history.then(&common.history);
            solid = common.shape;
        }
        let pieces = explore(model, &solid, Filter::OfType(ShapeType::Solid))?;
        let mut kept = Vec::new();
        let mut dropped = ogeom_algo::History::new();
        for piece in pieces {
            let mut on_profile = false;
            for vertex in explore_unique(model, &piece, ShapeType::Vertex)? {
                on_profile |=
                    ahead.along(point_of(model, &vertex)?).abs() <= tol.confusion() * 10.0;
            }
            if on_profile {
                kept.push(piece);
            } else {
                for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
                    for part in explore_unique(model, &piece, kind)? {
                        dropped.delete(&part);
                    }
                }
            }
        }
        solid = match kept.as_slice() {
            [] => ogeom_bail!(
                Construction,
                "the limits meet the profile itself; nothing is left to extrude"
            ),
            [one] => one.clone(),
            _ => ogeom_algo::make_compound(model, &kept)?.shape,
        };
        history = history.then(&dropped);
    }

    // A line that met nothing still reaches the long prism's end.
    let end = reach - (tol.confusion() * 100.0).max(reach * 1e-9);
    for vertex in explore_unique(model, &solid, ShapeType::Vertex)? {
        let at = point_of(model, &vertex)?;
        if ahead.along(at) >= end {
            ogeom_bail!(
                Construction,
                "the line through {:?} meets no limit; a prism up to faces stops \
                 every line on one",
                at - d * ahead.along(at)
            );
        }
    }

    measured(
        model,
        profile,
        &plane,
        &solid,
        &faces,
        direction,
        reach,
        lines.as_ref(),
        tol,
    )?;
    rolled(model, profile, &ahead, &solid, &faces, &mut history, tol)?;
    history.generate(profile, solid.clone());
    Ok(Built::new(solid, history))
}

/// How far along the direction a point lies ahead of the profile's plane.
struct Ahead {
    origin: Point,
    normal: Vector,
    rise: f64,
}

impl Ahead {
    /// The travel along the direction from the profile's plane to `p`.
    fn along(&self, p: Point) -> f64 {
        (p - self.origin).dot(self.normal) / self.rise
    }

    /// The least and greatest travel over a box's corners.
    fn span(&self, bounds: &Aabb) -> (f64, f64) {
        bounds
            .corners()
            .into_iter()
            .map(|c| self.along(c))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
                (lo.min(t), hi.max(t))
            })
    }
}

/// The farthest travel along `direction` at which a line from the profile
/// (from each of its vertices and a point inside it) first meets `face`'s
/// whole surface, searched to ten thousand times the profile's size: none
/// where no line does.
fn first_meeting(
    model: &Model,
    profile: &Shape,
    face: &Shape,
    direction: Direction,
    profile_box: &Aabb,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let mut starts: Vec<Point> = Vec::new();
    for vertex in explore_unique(model, profile, ShapeType::Vertex)? {
        starts.push(point_of(model, &vertex)?);
    }
    starts.push(profile_point(model, profile, tol)?);
    // Far enough to cross any surface the profile's lines can reach in
    // a model of the profile's scale.
    let size = profile_box.diagonal().max(1.0);
    let length = size * 1e4;
    let mut far = f64::NEG_INFINITY;
    for at in starts {
        let line: Curve = LineCurve::over(
            Axis {
                location: at,
                direction,
            },
            0.0,
            length,
        )?
        .into();
        if let Some(hit) = curve_hit(model, face, &line, (0.0, length), Hit::First, tol)? {
            far = far.max(hit.parameter);
        }
    }
    Ok(far)
}

/// A point inside the profile: the first of a lattice over its box, in its
/// plane, that it holds, from the middle out.
fn profile_point(model: &Model, profile: &Shape, tol: Tolerances) -> OgeomResult<Point> {
    const N: u32 = 7;
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a prism up to faces extrudes a planar face");
    };
    let frame = plane.frame();
    let bounds = ogeom_algo::shape_bounds(model, profile, tol)?;
    let (lo, hi) = in_frame(&frame, &bounds);
    let deflection = Deflection::with_chord((bounds.diagonal() * 1e-4).max(tol.confusion()))?;
    // Off the lattice a profile is usually drawn on.
    let mut steps: Vec<f64> = (0..N)
        .map(|i| (f64::from(i) + 0.5 + 0.137) / f64::from(N))
        .collect();
    steps.sort_by(|a, b| (a - 0.5).abs().total_cmp(&(b - 0.5).abs()));
    for &i in &steps {
        for &j in &steps {
            let local = Point::new(lo.0 + (hi.0 - lo.0) * i, lo.1 + (hi.1 - lo.1) * j, 0.0);
            let p = frame.to_world(local);
            if ogeom_algo::classify_on_face(model, profile, p, deflection, tol)? == Containment::In
            {
                return Ok(p);
            }
        }
    }
    ogeom_bail!(Construction, "the profile encloses no area")
}

/// A box's least and greatest coordinates in `frame`'s xy plane.
fn in_frame(frame: &ogeom_math::Frame, bounds: &Aabb) -> ((f64, f64), (f64, f64)) {
    let (mut lo, mut hi) = (
        (f64::INFINITY, f64::INFINITY),
        (f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for c in bounds.corners() {
        let p = frame.to_local(c);
        lo = (lo.0.min(p.x), lo.1.min(p.y));
        hi = (hi.0.max(p.x), hi.1.max(p.y));
    }
    (lo, hi)
}

/// The upright prism along `travel` of the rectangle in `plane` covering
/// `shape`'s box seen along the plane's normal: a column a tapered
/// prism's lines stay within.
fn upright_cover(
    model: &mut Model,
    plane: &Plane,
    shape: &Shape,
    travel: Vector,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let frame = plane.frame();
    let bounds = ogeom_algo::shape_bounds(model, shape, tol)?;
    let (lo, hi) = in_frame(&frame, &bounds);
    let margin = bounds.diagonal() * 0.01 + tol.confusion() * 100.0;
    let corners = [
        (lo.0 - margin, lo.1 - margin),
        (hi.0 + margin, lo.1 - margin),
        (hi.0 + margin, hi.1 + margin),
        (lo.0 - margin, hi.1 + margin),
    ]
    .map(|(x, y)| frame.to_world(Point::new(x, y, 0.0)));
    let wire = ogeom_algo::make_polygon(model, &corners, true, tol)?.shape;
    let surface: SurfaceGeometry = ogeom_geom::PlaneSurface::new(*plane).into();
    let face = ogeom_algo::make_face(model, surface, &[wire], tol)?.shape;
    Ok(ogeom_algo::make_prism(model, &face, travel, tol)?.shape)
}

/// Refuse a whole surface the profile stands on both sides of: which part
/// of the prism lies before it would depend on the line.
fn one_side(
    model: &Model,
    profile: &Shape,
    face: &Shape,
    inside: Point,
    tol: Tolerances,
) -> OgeomResult<()> {
    // A vertex on the far side is one the straight way to it from the
    // inside point crosses the surface on.
    for vertex in explore_unique(model, profile, ShapeType::Vertex)? {
        let at = point_of(model, &vertex)?;
        let length = at.distance(inside);
        if length <= tol.confusion() {
            continue;
        }
        let Ok(direction) = Direction::new(at - inside, tol) else {
            continue;
        };
        let way: Curve = LineCurve::over(
            Axis {
                location: inside,
                direction,
            },
            0.0,
            length,
        )?
        .into();
        let hit = curve_hit(model, face, &way, (0.0, length), Hit::First, tol)?;
        if hit.is_some_and(|h| h.parameter < length - tol.confusion()) {
            ogeom_bail!(
                Construction,
                "the profile stands on both sides of a limit's whole surface; \
                 which part of the prism lies before it is not decided"
            );
        }
    }
    Ok(())
}

/// A vertex's point, placed.
fn point_of(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
        ogeom_bail!(Construction, "a vertex node holds no vertex data");
    };
    Ok(vertex.transform(model.datums())?.apply(data.point))
}

/// A face's surface, placed.
pub(crate) fn placed_surface(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    use ogeom_geom::Transformable as _;
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        ogeom_bail!(Construction, "a face node holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "a face refers to a surface not in this model");
    };
    surface.transformed(&face.transform(model.datums())?, tol)
}

/// What of `face` casts a region onto the prism's lines, as faces each
/// of which sweeps along `direction` into a solid: nothing for a face the
/// direction runs along, which stops no line, nor for one wholly behind
/// the profile; a plane wholly ahead as it is; any other face cut to
/// `column`, the profile's lines from its plane on past every limit.
///
/// A piece that still turns edge-on to the direction inside the column
/// (a cylinder whose silhouette falls over the profile) is refused: its
/// sweep would fold over itself.
fn casting(
    model: &mut Model,
    face: &Shape,
    column: &Shape,
    ahead: &Ahead,
    direction: Direction,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let d = direction.vector();
    let (lo, hi) = ahead.span(&ogeom_algo::shape_bounds(model, face, tol)?);
    if hi <= tol.confusion() {
        return Ok(Vec::new());
    }
    let planar = match placed_surface(model, face, tol)? {
        SurfaceGeometry::Plane(p) => {
            if p.plane().normal().vector().dot(d).abs() <= tol.angular() {
                return Ok(Vec::new());
            }
            true
        }
        SurfaceGeometry::Cylinder(c) => {
            let axis = c.cylinder().axis().direction.vector();
            if axis.cross(d).magnitude() <= tol.angular() {
                return Ok(Vec::new());
            }
            false
        }
        _ => false,
    };
    if planar && lo >= tol.confusion() {
        return Ok(vec![face.clone()]);
    }
    let kept = ogeom_bool::common(model, face, column, tol)?.shape;
    let pieces = explore(model, &kept, Filter::OfType(ShapeType::Face))?;
    if !planar {
        for piece in &pieces {
            let (lo, hi) = normal_spread(model, piece, d, tol)?;
            if lo <= 0.0 && hi >= 0.0 {
                ogeom_bail!(
                    Construction,
                    "a limit face turns edge-on to the direction over the profile; \
                     its silhouette there leaves lines that graze it, and a prism \
                     up to faces is not built across one"
                );
            }
        }
    }
    Ok(pieces)
}

/// The least and greatest of the unit normal's component along `d` over a
/// face's mesh.
fn normal_spread(
    model: &Model,
    face: &Shape,
    d: Vector,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let size = ogeom_algo::shape_bounds(model, face, tol)?.diagonal();
    let mesh = ogeom_mesh::triangulate(
        model,
        face,
        Deflection::with_chord((size * 1e-3).max(tol.confusion()))?,
        tol,
    )?;
    let mut spread = (f64::INFINITY, f64::NEG_INFINITY);
    for n in &mesh.normals {
        let m = n.magnitude();
        if m > 0.0 {
            let c = n.dot(d) / m;
            spread = (spread.0.min(c), spread.1.max(c));
        }
    }
    Ok(spread)
}

/// Refuse a prism whose length along a lattice of the profile's lines is
/// not where [`curve_hit`] finds each line's limit. Under a taper, a line
/// is measured only where it meets its limit inside the tapered prism
/// `column`: a wall drawing in leaves the lines near it before they reach
/// a limit.
#[allow(clippy::too_many_arguments)]
fn measured(
    model: &Model,
    profile: &Shape,
    plane: &Plane,
    solid: &Shape,
    faces: &[(Shape, Shape)],
    direction: Direction,
    reach: f64,
    column: Option<&Shape>,
    tol: Tolerances,
) -> OgeomResult<()> {
    const N: u32 = 9;
    let frame = plane.frame();
    let bounds = ogeom_algo::shape_bounds(model, profile, tol)?;
    let local: Vec<Point> = bounds
        .corners()
        .iter()
        .map(|c| frame.to_local(*c))
        .collect();
    let (mut ulo, mut uhi, mut vlo, mut vhi) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for p in &local {
        (ulo, uhi, vlo, vhi) = (ulo.min(p.x), uhi.max(p.x), vlo.min(p.y), vhi.max(p.y));
    }
    let deflection = Deflection::with_chord((bounds.diagonal() * 1e-4).max(tol.confusion()))?;
    let bound = (tol.confusion() * 100.0).max(reach * 1e-9);
    let start = (tol.confusion() * 10.0).max(reach * 1e-9);
    // Off the lattice a profile is usually drawn on, so lines rarely fall
    // on the edge of a step.
    let shift = 0.137_f64;
    for i in 0..N {
        for j in 0..N {
            let u = ulo + (uhi - ulo) * (f64::from(i) + 0.5 + shift) / f64::from(N);
            let v = vlo + (vhi - vlo) * (f64::from(j) + 0.5 - shift) / f64::from(N);
            let p = frame.to_world(Point::new(u, v, 0.0));
            if ogeom_algo::classify_on_face(model, profile, p, deflection, tol)? != Containment::In
            {
                continue;
            }
            let line: Curve = LineCurve::over(
                Axis {
                    location: p,
                    direction,
                },
                0.0,
                reach,
            )?
            .into();
            let mut met: Option<CurveHit> = None;
            for (_, moved) in faces {
                if let Some(hit) = curve_hit(model, moved, &line, (start, reach), Hit::First, tol)?
                    && met
                        .as_ref()
                        .is_none_or(|held| hit.parameter < held.parameter)
                {
                    met = Some(hit);
                }
            }
            let Some(met) = met else {
                ogeom_bail!(
                    Construction,
                    "the line through {p:?} meets no limit; a prism up to faces \
                     stops every line on one"
                );
            };
            if let Some(column) = column
                && ogeom_algo::classify_in_solid(model, column, met.point, deflection, tol)?
                    != Containment::In
            {
                continue;
            }
            let ends = curve_hit(model, solid, &line, (start, reach), Hit::First, tol)?;
            match ends {
                Some(end) if (end.parameter - met.parameter).abs() <= bound => {}
                _ => ogeom_bail!(
                    NotDone,
                    "the prism along the line through {p:?} ends at {:?}, where the \
                     line meets its limit at {}; a prism up to faces is not built here",
                    ends.map(|e| e.parameter),
                    met.parameter
                ),
            }
        }
    }
    Ok(())
}

/// Give the near end and the far-end faces their roles and history.
fn rolled(
    model: &mut Model,
    profile: &Shape,
    ahead: &Ahead,
    solid: &Shape,
    faces: &[(Shape, Shape)],
    history: &mut ogeom_algo::History,
    tol: Tolerances,
) -> OgeomResult<()> {
    let size = ogeom_algo::shape_bounds(model, solid, tol)?.diagonal();
    let deflection = Deflection::with_chord((size * 1e-4).max(tol.confusion()))?;
    for face in explore_unique(model, solid, ShapeType::Face)? {
        let vertices = explore_unique(model, &face, ShapeType::Vertex)?;
        let mut near = !vertices.is_empty();
        for vertex in &vertices {
            near &= ahead.along(point_of(model, vertex)?).abs() <= tol.confusion() * 10.0;
        }
        if near {
            model.set_derived(&face, std::slice::from_ref(profile), SWEEP_BOTTOM)?;
            continue;
        }
        let Some(inner) = inner_point(model, &face, tol)? else {
            continue;
        };
        for (named, moved) in faces {
            if ogeom_algo::classify_on_face(model, moved, inner, deflection, tol)?
                != Containment::Out
            {
                model.set_derived(&face, std::slice::from_ref(named), SWEEP_TOP)?;
                history.generate(named, face.clone());
                break;
            }
        }
    }
    Ok(())
}

/// A point of a face away from its boundary: the middle of its first mesh
/// triangle, taken onto its surface.
fn inner_point(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<Point>> {
    let size = ogeom_algo::shape_bounds(model, face, tol)?.diagonal();
    let mesh = ogeom_mesh::triangulate(
        model,
        face,
        Deflection::with_chord((size * 1e-2).max(tol.confusion()))?,
        tol,
    )?;
    let Some(t) = mesh.triangles.first() else {
        return Ok(None);
    };
    let [a, b, c] = t.map(|k| mesh.positions[k as usize]);
    let middle = Point::from_vector((a.to_vector() + b.to_vector() + c.to_vector()) / 3.0);
    let surface = placed_surface(model, face, tol)?;
    Ok(Some(
        ogeom_algo::project_on_surface(&surface, middle, 16, tol)?.point,
    ))
}
