//! Screw threads cut into a cylindrical or conical face.
//!
//! A thread is a groove, the space between two teeth, swept along a helix
//! and cut from the solid. The groove's section lies in a plane through the
//! axis: a trapezoid whose flanks lean by their flank angles from the plane
//! square to the axis, with a flat at its floor (the root), rounded into
//! the flanks by tangent arcs where asked, and a flat land left on the face
//! between neighbouring turns (the crest). Along the
//! axis the cut is held to the thread's length by a turned clip shape,
//! which also carries the run-out, the stretch over which the groove's
//! depth falls to nothing.
//!
//! Which side the material is on is read from the face: a face whose
//! material lies inside it (a shaft) takes an external thread, cut in
//! towards the axis; one whose material lies outside it (a bore) takes an
//! internal thread, cut out away from it.
//!
//! On a cone (a tapered pipe thread) the section is the same, its floor
//! and land running parallel to the cone and its depth and widths read
//! square to the axis, as the pipe-thread standards state them; the groove
//! runs a conical helix that keeps it on the cone turn after turn.

use core::f64::consts::TAU;

use ogeom_algo::{
    Built, Containment, History, classify_in_solid_exact, extent_along, face_normal,
    make_edge_between, make_face, make_polygon, make_revolution, make_vertex, make_wire,
};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Vector, Weighted};
use ogeom_topo::{Model, SameKey, Shape, ShapeType, explore_unique};

use crate::sweep::make_helical_sweep;

/// The form of a thread: its section, its hand and starts, and where it
/// runs on the face.
///
/// The section is read in a plane through the axis. `crest` is the flat
/// land left on the face between neighbouring grooves and `root` the flat
/// at the groove's floor, `depth` below the face; the flanks join them,
/// the one on the side of the thread's start leaning `flank_angle` from the
/// plane square to the axis and the other `far_flank_angle` (the same lean
/// when `None`). They close one pitch:
/// `crest + root + depth (tan(flank_angle) + tan(far_flank_angle)) = pitch`.
/// A `root_radius` rounds the floor into each flank with a tangent arc; the
/// widths stay those of the sharp section.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThreadForm {
    /// The distance along the axis between neighbouring turns.
    pub pitch: f64,
    /// How far the groove's floor stands below the face, radially.
    pub depth: f64,
    /// The lean from the plane square to the axis, in radians, of the
    /// flank on the side of the thread's start: for a symmetric form, half
    /// the included thread angle.
    pub flank_angle: f64,
    /// The lean of the flank on the side of the thread's far end; `None`
    /// for the same lean as `flank_angle`. A buttress form leans one flank
    /// a few degrees and the other far more.
    pub far_flank_angle: Option<f64>,
    /// The width along the axis of the land left on the face between two
    /// grooves.
    pub crest: f64,
    /// The width along the axis of the groove's floor, before any rounding.
    pub root: f64,
    /// The radius of the arcs that round the groove's floor into its
    /// flanks, each tangent to the floor and to its flank; zero leaves the
    /// corners sharp. Where the two arcs take the whole floor they are one
    /// arc, tangent to both flanks, its lowest point `depth` below the face.
    /// On a cone the arc is drawn as the rest of the section is, its
    /// heights square to the axis, so the shear along the cone turns it
    /// into an elliptical arc, still tangent to the floor and the flanks.
    pub root_radius: f64,
    /// A left-hand thread: its grooves wind anticlockwise as they advance,
    /// seen looking along the advance; a right-hand thread's wind
    /// clockwise.
    pub left_handed: bool,
    /// How many grooves run side by side, each a pitch from the next; the
    /// lead, the advance per turn, is `starts * pitch`.
    pub starts: u32,
    /// How far along the axis the thread runs; `None` for the face's
    /// whole length.
    pub length: Option<f64>,
    /// Start at the face's end the axis points to rather than the one it
    /// points from.
    pub from_far_end: bool,
    /// The length at the thread's end over which the groove's depth falls
    /// linearly to nothing; zero ends the groove square.
    pub run_out: f64,
    /// Turn a 45 degree lead-in, as deep as the thread, off the end the
    /// thread starts from.
    pub chamfer: bool,
}

impl ThreadForm {
    /// The ISO metric basic form for an external thread of `pitch`: a 60
    /// degree thread angle, a depth of `5/8 H` (with `H = pitch * sqrt(3)/2`
    /// the height of the fundamental triangle), a crest of `pitch / 8` and
    /// a root of `pitch / 4`. Right-hand, one start, the face's whole
    /// length, no run-out and no chamfer.
    #[must_use]
    pub fn metric(pitch: f64) -> Self {
        let h = pitch * 3.0_f64.sqrt() / 2.0;
        Self {
            pitch,
            depth: h * 5.0 / 8.0,
            flank_angle: core::f64::consts::FRAC_PI_6,
            far_flank_angle: None,
            crest: pitch / 8.0,
            root: pitch / 4.0,
            root_radius: 0.0,
            left_handed: false,
            starts: 1,
            length: None,
            from_far_end: false,
            run_out: 0.0,
            chamfer: false,
        }
    }

    /// The ISO metric basic form for an internal thread of `pitch`, cut
    /// into a bore of the basic minor diameter: as [`ThreadForm::metric`],
    /// with the crest of `pitch / 4` on the bore and the root of
    /// `pitch / 8` at the major diameter.
    #[must_use]
    pub fn metric_internal(pitch: f64) -> Self {
        Self {
            crest: pitch / 4.0,
            root: pitch / 8.0,
            ..Self::metric(pitch)
        }
    }

    /// This form cut `depth` deep, its pitch, flank angles and root kept and
    /// its crest what is left of the pitch: the form for a bore drilled to
    /// a given size, or a thread truncated at its crest.
    #[must_use]
    pub fn with_depth(self, depth: f64) -> Self {
        Self {
            depth,
            crest: self.pitch - self.root - depth * self.spread(),
            ..self
        }
    }

    /// The lean of the flank on the side of the thread's far end.
    fn far_flank(&self) -> f64 {
        self.far_flank_angle.unwrap_or(self.flank_angle)
    }

    /// How much wider the groove grows per unit of height: the two flanks'
    /// tangents.
    fn spread(&self) -> f64 {
        self.flank_angle.tan() + self.far_flank().tan()
    }

    /// How far along the floor each root arc reaches from its corner, the
    /// near flank's and the far one's: `r tan(pi/4 - a/2)` for a flank
    /// leaning `a`, the arc turning through the right angle less `a`.
    fn root_reach(&self) -> (f64, f64) {
        let reach = |a: f64| self.root_radius * a.cos() / (1.0 + a.sin());
        (reach(self.flank_angle), reach(self.far_flank()))
    }

    fn validate(&self, tol: Tolerances) -> OgeomResult<()> {
        let eps = tol.confusion();
        let finite = [
            self.pitch,
            self.depth,
            self.flank_angle,
            self.far_flank(),
            self.crest,
            self.root,
            self.root_radius,
            self.run_out,
        ]
        .iter()
        .all(|v| v.is_finite());
        if !finite {
            ogeom_bail!(
                Construction,
                "a thread form holds a value that is not finite"
            );
        }
        if self.pitch <= eps || self.depth <= eps {
            ogeom_bail!(
                Construction,
                "a thread needs a positive pitch and depth; got {} and {}",
                self.pitch,
                self.depth
            );
        }
        for angle in [self.flank_angle, self.far_flank()] {
            if !(0.0..core::f64::consts::FRAC_PI_2).contains(&angle) {
                ogeom_bail!(
                    Construction,
                    "a flank leans from 0 up to a right angle; {angle} does not"
                );
            }
        }
        if self.crest <= eps || self.root < 0.0 {
            ogeom_bail!(
                Construction,
                "a thread leaves a land on the face between its grooves and a \
                 floor of no negative width; got a crest of {} and a root of {}",
                self.crest,
                self.root
            );
        }
        let closed = self.crest + self.root + self.depth * self.spread();
        if (closed - self.pitch).abs() > eps {
            ogeom_bail!(
                Construction,
                "a thread's crest, root and flanks span {closed} along the axis, \
                 not its pitch {}",
                self.pitch
            );
        }
        if self.root_radius < 0.0 {
            ogeom_bail!(
                Construction,
                "a root radius of {} is not a length",
                self.root_radius
            );
        }
        if self.root_radius > 0.0 {
            let (near, far) = self.root_reach();
            if near + far > self.root + eps {
                ogeom_bail!(
                    Construction,
                    "root arcs of radius {} reach {} along the floor, wider than its {}",
                    self.root_radius,
                    near + far,
                    self.root
                );
            }
            // Each arc meets its flank `reach cos(a)` above the floor, which
            // must stay below the face.
            let up = (near * self.flank_angle.cos()).max(far * self.far_flank().cos());
            if up >= self.depth - eps {
                ogeom_bail!(
                    Construction,
                    "root arcs of radius {} rise past the face of a groove {} deep",
                    self.root_radius,
                    self.depth
                );
            }
        }
        if self.starts == 0 {
            ogeom_bail!(Construction, "a thread has at least one start");
        }
        if let Some(length) = self.length
            && !(length.is_finite() && length > eps)
        {
            ogeom_bail!(Construction, "a thread of length {length} cuts nothing");
        }
        if self.run_out < 0.0 {
            ogeom_bail!(
                Construction,
                "a run-out of {} is not a length",
                self.run_out
            );
        }
        Ok(())
    }
}

/// The axis of a cylindrical or conical face, placed, and its radius as
/// a function of the distance along that axis from its location: the
/// radius there and the radius's growth per unit along the axis (naught on
/// a cylinder).
fn support_of(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<(Axis, f64, f64)> {
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Construction, "a thread is cut on a face");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let mut at = surface;
    let (frame, radius, slope) = loop {
        match at {
            SurfaceGeometry::Cylinder(c) => {
                let c = c.cylinder();
                break (c.frame(), c.radius(), 0.0);
            }
            SurfaceGeometry::Cone(c) => {
                let c = c.cone();
                break (c.frame(), c.reference_radius(), c.half_angle().tan());
            }
            SurfaceGeometry::Trimmed(t) => at = t.basis(),
            _ => ogeom_bail!(
                Construction,
                "a thread is cut on a cylindrical or conical face"
            ),
        }
    };
    let placement = face.transform(model.datums())?;
    let axis = Axis {
        location: placement.apply(frame.origin()),
        direction: placement.apply_direction(frame.z(), tol)?,
    };
    Ok((axis, radius * placement.scale_factor().abs(), slope))
}

/// Points in the plane through the axis that holds the thread's section,
/// named by `(t, s)`: `t` above the face (towards the air) and `s` along
/// the axis from where the thread starts.
#[derive(Clone, Copy)]
struct Section {
    start: Point,
    along: Vector,
    out: Vector,
    /// The face's radius at `start`.
    radius: f64,
    /// How fast the face's radius grows along `along`: naught on a
    /// cylinder, the taper on a cone.
    slope: f64,
    /// `1` where the air is outside the face (a shaft), `-1` inside it.
    air: f64,
}

impl Section {
    fn point(&self, t: f64, s: f64) -> Point {
        self.start + self.along * s + self.out * (self.radius + self.slope * s + self.air * t)
    }

    /// The planar face bounded by the polygon through `corners`.
    fn face(
        &self,
        model: &mut Model,
        corners: &[(f64, f64)],
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        let points: Vec<Point> = corners.iter().map(|&(t, s)| self.point(t, s)).collect();
        let wire = make_polygon(model, &points, true, tol)?.shape;
        self.bounded(model, wire, tol)
    }

    /// The planar face bounded by the closed run of `pieces`, each from
    /// where the one before it ends (the last's end being the first's
    /// start): segments, and arcs about a centre turning through less than
    /// a half turn.
    ///
    /// The pieces are drawn in `(t, s)`, which a cone's taper shears: there
    /// an arc is the shear's image of the circle, an elliptical arc, built
    /// exactly as the rational quadratic whose control points are the
    /// sheared images of the circle's own. A shear keeps where curves touch,
    /// so the arc stays tangent to whatever the circle was tangent to.
    fn rounded_face(
        &self,
        model: &mut Model,
        pieces: &[Piece],
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        let named: Vec<(f64, f64)> = pieces
            .iter()
            .map(|p| match *p {
                Piece::Line(at) | Piece::Arc { to: at, .. } => at,
            })
            .collect();
        let ends: Vec<Point> = named.iter().map(|&(t, s)| self.point(t, s)).collect();
        let vertices: Vec<Shape> = ends.iter().map(|&p| make_vertex(model, p).shape).collect();
        let normal = self.out.cross(self.along);
        let mut edges = Vec::with_capacity(pieces.len());
        for (i, piece) in pieces.iter().enumerate() {
            let k = (i + pieces.len() - 1) % pieces.len();
            let (from, to) = (ends[k], ends[i]);
            let (curve, range): (Curve, (f64, f64)) = match *piece {
                Piece::Line(_) => (
                    LineCurve::segment(from, to, tol)?.into(),
                    (0.0, from.distance(to)),
                ),
                Piece::Arc { centre, .. } if self.slope != 0.0 => (
                    self.sheared_arc(centre, named[k], named[i], tol)?,
                    (0.0, 1.0),
                ),
                Piece::Arc { centre: (t, s), .. } => {
                    let c = self.point(t, s);
                    let (a, b) = (from - c, to - c);
                    let x = Direction::new(a, tol)?;
                    let z = if a.cross(b).dot(normal) >= 0.0 {
                        Direction::new(normal, tol)?
                    } else {
                        Direction::new(-normal, tol)?
                    };
                    let y = z.vector().cross(x.vector());
                    let turn = b.dot(y).atan2(b.dot(x.vector()));
                    let circle = Circle::new(Frame::new(c, z, x, tol)?, a.magnitude(), tol)?;
                    (CircleCurve::new(circle).into(), (0.0, turn))
                }
            };
            let edge = make_edge_between(model, curve, range, &vertices[k], &vertices[i], tol)?;
            edges.push(edge.shape);
        }
        let wire = make_wire(model, &edges, tol)?.shape;
        self.bounded(model, wire, tol)
    }

    /// The arc about `centre` from `from` to `to`, all in `(t, s)` and
    /// turning through less than a half turn, as the shear carries it: the
    /// rational quadratic through the arc's ends whose middle control point
    /// is where the tangents at its ends meet, weighted by the cosine of
    /// half the turn, each control point carried by the shear.
    fn sheared_arc(
        &self,
        centre: (f64, f64),
        from: (f64, f64),
        to: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Curve> {
        let (a, b) = (
            (from.0 - centre.0, from.1 - centre.1),
            (to.0 - centre.0, to.1 - centre.1),
        );
        let r = a.0.hypot(a.1);
        let half = (a.0.mul_add(b.1, -a.1 * b.0))
            .abs()
            .atan2(a.0.mul_add(b.0, a.1 * b.1))
            / 2.0;
        let (mt, ms) = (a.0 + b.0, a.1 + b.1);
        let reach = r / half.cos() / mt.hypot(ms);
        let corner = (centre.0 + mt * reach, centre.1 + ms * reach);
        let control = vec![
            Weighted::new(self.point(from.0, from.1), 1.0, tol)?,
            Weighted::new(self.point(corner.0, corner.1), half.cos(), tol)?,
            Weighted::new(self.point(to.0, to.1), 1.0, tol)?,
        ];
        let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)?;
        Ok(BSplineCurve::rational(knots, control)?.into())
    }

    /// The face `wire` bounds in the section's plane.
    fn bounded(&self, model: &mut Model, wire: Shape, tol: Tolerances) -> OgeomResult<Shape> {
        let normal = Direction::new(self.out.cross(self.along), tol)?;
        let x = Direction::new(self.along, tol)?;
        let plane = Plane::new(Frame::new(self.start, normal, x, tol)?);
        Ok(make_face(model, PlaneSurface::new(plane).into(), &[wire], tol)?.shape)
    }
}

/// One piece of a section's boundary, named by where it ends, in the
/// section's `(t, s)`.
#[derive(Clone, Copy)]
enum Piece {
    /// A segment.
    Line((f64, f64)),
    /// An arc about `centre`, turning through less than a half turn.
    Arc { centre: (f64, f64), to: (f64, f64) },
}

/// The groove's section for the start at `s`: its floor from `s` to
/// `s + root` at `depth` below the face, its flanks up to `e` above it,
/// and the floor rounded into the flanks where the form asks.
fn groove_section(form: &ThreadForm, s: f64, e: f64, tol: Tolerances) -> Vec<Piece> {
    let depth = form.depth;
    let (a, b) = (form.flank_angle, form.far_flank());
    let top_near = (e, s - (depth + e) * a.tan());
    let top_far = (e, s + form.root + (depth + e) * b.tan());
    if form.root_radius <= 0.0 {
        let mut pieces = vec![Piece::Line(top_near), Piece::Line(top_far)];
        pieces.push(Piece::Line((-depth, s + form.root)));
        if form.root > tol.confusion() {
            pieces.push(Piece::Line((-depth, s)));
        }
        return pieces;
    }
    let r = form.root_radius;
    let (near, far) = form.root_reach();
    // Each arc's centre stands `r` above the floor over where it touches
    // the floor, and it meets its flank `reach` up the flank from the
    // corner.
    let near_centre = (r - depth, s + near);
    let far_centre = (r - depth, s + form.root - far);
    let on_near_flank = (near.mul_add(a.cos(), -depth), s - near * a.sin());
    let on_far_flank = (far.mul_add(b.cos(), -depth), s + form.root + far * b.sin());
    let mut pieces = vec![
        Piece::Line(top_near),
        Piece::Line(top_far),
        Piece::Line(on_far_flank),
    ];
    if form.root - near - far > tol.confusion() {
        pieces.push(Piece::Arc {
            centre: far_centre,
            to: (-depth, far_centre.1),
        });
        pieces.push(Piece::Line((-depth, near_centre.1)));
        pieces.push(Piece::Arc {
            centre: near_centre,
            to: on_near_flank,
        });
    } else {
        // The two arcs take the whole floor: one arc about their shared
        // centre, which stands where both reach meet.
        let centre = (r - depth, f64::midpoint(near_centre.1, far_centre.1));
        pieces.push(Piece::Arc {
            centre,
            to: on_near_flank,
        });
    }
    pieces
}

/// Cut a thread of `form` on `face`, a cylindrical or conical face of
/// `solid`.
///
/// The side is read from the face's orientation: material inside the face
/// (a shaft) takes an external thread, cut in towards the axis, and
/// material outside it (a bore) an internal one, cut out away from it.
/// The thread starts at one end of the face, where the face meets its
/// least extent along its own axis (its greatest with `from_far_end`),
/// and runs `form.length` from there, the run-out included. Along the
/// thread the groove is the form's section exactly: its floor `depth`
/// from the face, its flanks at the flank angle. Where the thread ends
/// inside the face the groove ends square across the axis, or over the
/// run-out on a cone that takes its depth linearly to nothing at the
/// thread's end.
///
/// On a conical face the thread is tapered: the groove's floor runs
/// parallel to the cone, `depth` below it measured square to the axis,
/// along a conical helix whose radius grows by the cone's taper times the
/// lead each turn. The run-out and the chamfer are read from the cone as
/// from a cylinder, square to the axis.
///
/// Where the solid stops at the face's end, the groove runs out of the
/// material there. Where it carries on past the end (a shoulder), the
/// groove ends in the end's plane, the run-out's cone too.
///
/// The groove's walls are fitted through their exact screw images within
/// a hundred times `tol.confusion()`; its ends, on the clip, are exact.
///
/// The result is the solid less the grooves (and the chamfer), with the
/// history of the cuts, in which the face generates the threaded solid.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// form does not close one pitch ([`ThreadForm`]) or holds a value out of
/// range; if `face` is not a cylindrical or conical face of `solid`; if the
/// thread is longer than the face, the run-out not shorter than the thread,
/// or an external groove reaches the axis where the face is narrowest; if
/// a chamfer is asked at an end the solid carries on past; and as the
/// sweep and the booleans report.
#[allow(clippy::too_many_lines)]
pub fn make_thread(
    model: &mut Model,
    solid: &Shape,
    face: &Shape,
    form: &ThreadForm,
    tol: Tolerances,
) -> OgeomResult<Built> {
    form.validate(tol)?;
    if model.kind_of(face)? != ShapeType::Face {
        ogeom_bail!(Construction, "a thread is cut on a face");
    }
    let key = SameKey(face.clone());
    if !explore_unique(model, solid, ShapeType::Face)?
        .into_iter()
        .any(|f| SameKey(f) == key)
    {
        ogeom_bail!(
            Construction,
            "the face to thread is not a face of the solid"
        );
    }
    let (axis, axis_radius, axis_slope) = support_of(model, face, tol)?;
    let (low, high) = extent_along(model, face, axis, tol)?;
    let span = high - low;
    let length = form.length.unwrap_or(span);
    if length > span + tol.confusion() {
        ogeom_bail!(
            Construction,
            "a thread of length {length} is longer than its face, {span} along the axis"
        );
    }
    if form.run_out > length - tol.confusion() && form.run_out > 0.0 {
        ogeom_bail!(
            Construction,
            "a run-out of {} does not fit a thread of length {length}",
            form.run_out
        );
    }

    // Which side the material is on: the face's normal points to the air.
    let (on, normal) = face_normal(model, face, tol)?;
    let d = axis.direction.vector();
    let radial = {
        let r = on - axis.location;
        r - d * r.dot(d)
    };
    let air = if normal.dot(radial) > 0.0 { 1.0 } else { -1.0 };
    let depth = form.depth;

    let (along, s0) = if form.from_far_end {
        (-d, high)
    } else {
        (d, low)
    };
    let slope = if form.from_far_end {
        -axis_slope
    } else {
        axis_slope
    };
    let radius = axis_slope.mul_add(s0, axis_radius);
    // The face is narrowest at one end of the thread: a shaft's groove
    // must stop short of the axis there.
    let narrowest = radius.min(slope.mul_add(length, radius));
    if air > 0.0 && depth >= narrowest - tol.confusion() {
        ogeom_bail!(
            Construction,
            "a groove {depth} deep reaches the axis of a shaft {narrowest} in radius"
        );
    }
    let section = Section {
        start: axis.location + d * s0,
        along,
        out: radial / radial.magnitude(),
        radius,
        slope,
        air,
    };
    let pitch = form.pitch;
    let lead = pitch * f64::from(form.starts);
    let spread = form.spread();
    // The groove's section reaches `e` past the face into the air, so that
    // none of the tool's edges lies on the face; it stays narrower than a
    // pitch there, so one turn clears the next.
    let mut e = depth;
    if spread > 0.0 {
        e = e.min(form.crest / (2.0 * spread));
    }
    if air < 0.0 {
        e = e.min(narrowest / 4.0);
    }
    // A probe a short way past each end, halfway down the groove: whether
    // the solid stops at that end.
    let margin = (pitch / 4.0).min(depth);
    let free_at = |model: &Model, near: f64, far: f64| -> OgeomResult<bool> {
        for s in [near, far] {
            let probe = section.point(-depth / 2.0, s);
            if classify_in_solid_exact(model, solid, probe, tol)? != Containment::Out {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let start_free = free_at(model, -margin / 2.0, -margin)?;
    let end_free =
        length >= span - tol.confusion() && free_at(model, length + margin / 2.0, length + margin)?;

    let mut steps: Vec<History> = Vec::new();
    let mut current = solid.clone();

    if form.chamfer {
        if !start_free {
            ogeom_bail!(
                Construction,
                "a thread's chamfer is turned off an end where the solid stops; \
                 the solid carries on past this one"
            );
        }
        // A 45 degree cone from the groove's floor at the end out to the
        // face a depth along, and on past both a little into the air.
        let g = margin;
        let corners = [(-depth - g, -g), (g, -g), (g, depth + g)];
        let profile = section.face(model, &corners, tol)?;
        let tool = make_revolution(model, &profile, axis, TAU, tol)?.shape;
        let cut = ogeom_bool::cut(model, &current, &tool, tol)?;
        current = cut.shape;
        steps.push(cut.history);
    }

    // The clip: the stretch of the axis the thread runs over, between
    // radii clear of the groove's floor and its top, with the run-out's
    // cone at the far end.
    let g = (0.1 * depth).min(e);
    let s_start = if start_free { -margin } else { 0.0 };
    let (t_lo, t_hi) = (-depth - g, e + g);
    let mut clip_corners = vec![(t_lo, s_start), (t_hi, s_start)];
    if form.run_out > 0.0 {
        // The cone through the floor where the run-out starts and the face
        // where the thread ends, carried a little past the face; where the
        // solid carries on past the face's end, it stops in the end's plane
        // rather than cut past it.
        let slope = form.run_out / depth;
        let blocked = length >= span - tol.confusion() && !end_free;
        let t_top = if blocked { 0.0 } else { e / 2.0 };
        let s_top = length + t_top * slope;
        clip_corners.push((t_hi, s_top));
        clip_corners.push((t_top, s_top));
        let s_low = length + t_lo * slope;
        if s_low > s_start + tol.confusion() {
            clip_corners.push((t_lo, s_low));
        } else {
            clip_corners[0] = ((s_start - length) / slope, s_start);
        }
    } else {
        let s_top = if end_free { length + margin } else { length };
        clip_corners.push((t_hi, s_top));
        clip_corners.push((t_lo, s_top));
    }
    let clip_profile = section.face(model, &clip_corners, tol)?;
    let clip = make_revolution(model, &clip_profile, axis, TAU, tol)?.shape;

    // The groove's section, a trapezoid (a triangle with no root) from the
    // floor up past the face, swept a lead beyond the clip each way.
    let s_lo = s_start - lead - pitch;
    let s_hi = length + margin + lead + pitch;
    let turns = (s_hi - s_lo) / lead;
    for k in 0..form.starts {
        let s = s_lo + pitch * f64::from(k);
        let pieces = groove_section(form, s - form.root / 2.0, e, tol);
        let profile = section.rounded_face(model, &pieces, tol)?;
        let screw = Axis {
            location: section.start,
            direction: Direction::new(along, tol)?,
        };
        let groove = make_helical_sweep(
            model,
            &profile,
            screw,
            lead,
            turns,
            form.left_handed,
            slope * lead,
            tol,
        )?
        .shape;
        let held = ogeom_bool::common(model, &groove, &clip, tol)?.shape;
        let mut cut = ogeom_bool::cut(model, &current, &held, tol)?;
        cut.history.generate(face, cut.shape.clone());
        current = cut.shape;
        steps.push(cut.history);
    }
    Ok(Built::new(current, History::chain(&steps)))
}
