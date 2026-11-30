//! The elbow vertex, where the ball rolls through on a torus.

use super::*;

/// One of an elbow's two bands carried round the corner: its edge, its
/// station along that edge where it ends (square, at its corner on its
/// other face), and its foot on the cap there.
#[derive(Debug, Clone, Copy)]
pub(super) struct ElbowBand {
    pub(super) edge: Id,
    pub(super) station: f64,
    pub(super) foot: Point,
}

/// A vertex of three planes the ball rolls through ([`RoundVertex::Elbow`]):
/// the round of the lone sense (`through`), the face across from it
/// (`cap`), the two bands of the other sense, which run on round the lone
/// band's end, and the torus they sweep doing so: its centre on the lone
/// band's axis where that band's ball touches the cap, its axis the cap's
/// normal, its circle of centres twice the radius out, its tube the ball.
#[derive(Debug, Clone)]
pub(super) struct Elbow {
    pub(super) through: Id,
    pub(super) cap: usize,
    pub(super) bands: [ElbowBand; 2],
    centre: Point,
    axis: Vector,
    radius: f64,
    /// The bands' sense: convex, their balls inside the material.
    pub(super) convex: bool,
}

impl Elbow {
    pub(super) fn band(&self, edge: Id) -> Option<&ElbowBand> {
        self.bands.iter().find(|b| b.edge == edge)
    }

    /// The torus the ball sweeps round the lone band's end.
    pub(super) fn surface(&self, tol: Tolerances) -> OgeomResult<SurfaceGeometry> {
        let x = self.bands[0].foot - self.foot_centre();
        let frame = ogeom_math::Frame::new(
            self.centre,
            ogeom_math::Direction::new(self.axis, tol)?,
            ogeom_math::Direction::new(x, tol)?,
            tol,
        )?;
        Ok(ogeom_geom::TorusSurface::new(ogeom_math::Torus::new(
            frame,
            2.0 * self.radius,
            self.radius,
            tol,
        )?)
        .into())
    }

    /// Where the torus's axis meets the cap: the centre of its contact
    /// circle there.
    fn foot_centre(&self) -> Point {
        let rise = if self.convex { -1.0 } else { 1.0 };
        self.centre - self.axis * (rise * self.radius)
    }

    /// The torus's contact on the cap, from the first band's foot to the
    /// second's, the shorter way round.
    pub(super) fn cap_arc(&self, tol: Tolerances) -> OgeomResult<(Curve, (f64, f64))> {
        let o = self.foot_centre();
        let (x, w) = (self.bands[0].foot - o, self.bands[1].foot - o);
        let normal = x.cross(w);
        let frame = ogeom_math::Frame::new(
            o,
            ogeom_math::Direction::new(normal, tol)?,
            ogeom_math::Direction::new(x, tol)?,
            tol,
        )?;
        let y = normal.cross(x);
        let angle = w.dot(y).atan2(w.dot(x) * normal.magnitude());
        let circle =
            ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, 2.0 * self.radius, tol)?);
        Ok((circle.into(), (0.0, angle)))
    }
}

/// The [`Elbow`] at `v`, whose three edges `here` are all rounded and of
/// mixed sense, the faces `round` it. Refused by name where the ball's
/// sweep is no torus: radii differing, or the lone round's edge not square
/// to the face across it.
///
/// # Errors
///
/// As above, and where the bands do not meet the sweep where it runs (a
/// construction fault, refused rather than built).
#[allow(
    clippy::too_many_arguments,
    reason = "the phases' products a vertex is read from"
)]
pub(super) fn elbow_at(
    planar: &Planar,
    sections: &FastMap<Id, (PlanarSection, f64)>,
    here: &[&Seat],
    round: &[usize],
    corners: &FastMap<(usize, Id), Point>,
    v: Id,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Elbow> {
    let p = planar.points[&v];
    let named = |why: &str| {
        ogeom_core::ogeom_err!(
            Construction,
            "a rolling corner does not close the vertex at ({:.6}, {:.6}, {:.6}): {why}",
            p.x,
            p.y,
            p.z
        )
    };
    let radius = sections[&here[0].edge].1;
    if here
        .iter()
        .any(|s| (sections[&s.edge].1 - radius).abs() > tol.confusion())
    {
        return Err(named(
            "its rounds' radii differ, and no one ball rolls round them all",
        ));
    }
    let convex = here.iter().filter(|s| s.convex).count();
    let Some(through) = here.iter().copied().find(|s| s.convex == (convex == 1)) else {
        return Err(named("its rounds are all of one sense"));
    };
    let Some(cap) = round.iter().copied().find(|f| !through.faces.contains(f)) else {
        return Err(named("its faces do not close round it"));
    };
    let axis = planar.faces[cap].normal;
    if axis.cross(through.along).magnitude() > tol.angular() {
        return Err(named(if through.convex {
            "the convex round's edge does not stand square to the face across it, \
             and the concave balls' sweep round its end is no torus"
        } else {
            "the concave round's edge does not stand square to the face across it, \
             and the convex balls' sweep round its end is no torus"
        }));
    }
    // The lone band's ball where it reaches the cap: off its corner on its
    // first face by the radius, to the side its ball stands.
    let out = if through.convex { -1.0 } else { 1.0 };
    let side = through.faces[0];
    let centre = corners[&(side, v)] + planar.faces[side].normal * (out * radius);
    let mut bands = Vec::with_capacity(2);
    for seat in here.iter().filter(|s| s.edge != through.edge) {
        let (section, _) = &sections[&seat.edge];
        let Some(k) = seat.faces.iter().position(|f| *f == cap) else {
            return Err(named("a band carried round does not lie on the cap"));
        };
        let station = (corners[&(seat.faces[1 - k], v)] - section.crease(0.0)).dot(seat.along);
        bands.push(ElbowBand {
            edge: seat.edge,
            station,
            foot: section.contact(k, station),
        });
    }
    bands.sort_unstable_by_key(|b| b.edge);
    let [first, second] = bands[..] else {
        return Err(named("it is not a vertex of three edges"));
    };
    let elbow = Elbow {
        through: through.edge,
        cap,
        bands: [first, second],
        centre,
        axis,
        radius,
        convex: !through.convex,
    };
    // Each band's foot on the sweep's contact circle, and the ball's centre
    // as far off the lone band's other face.
    let o = elbow.foot_centre();
    let other = through.faces[1];
    let off = corners[&(other, v)] + planar.faces[other].normal * (out * radius);
    if off.distance(centre) > reach
        || ((o - p).dot(axis)).abs() > reach
        || elbow
            .bands
            .iter()
            .any(|b| (b.foot.distance(o) - 2.0 * radius).abs() > reach)
    {
        return Err(named(
            "its bands do not meet the ball's sweep round the corner",
        ));
    }
    Ok(elbow)
}

/// The edges `walked`, each its way, put in turn end to end from the first
/// into one ring; `None` where they do not chain so.
pub(super) fn chained(edges: &[SheetEdge], walked: &[(usize, bool)]) -> Option<Vec<(usize, bool)>> {
    let ends = |(e, w): (usize, bool)| {
        let (a, b) = edges[e].ends;
        if w { (a, b) } else { (b, a) }
    };
    let mut left: Vec<(usize, bool)> = walked.to_vec();
    let mut ring = vec![left.remove(0)];
    while !left.is_empty() {
        let tip = ends(*ring.last()?).1;
        let k = left.iter().position(|m| ends(*m).0 == tip)?;
        ring.push(left.remove(k));
    }
    (ends(*ring.last()?).1 == ends(ring[0]).0).then_some(ring)
}
