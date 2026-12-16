//! Screw threads cut into a cylindrical or conical face.
//!
//! A thread is a groove, the space between two teeth, swept along a helix
//! and cut from the solid. The groove's section lies in a plane through the
//! axis: a trapezoid whose flanks lean by their flank angles from the plane
//! square to the axis, with a flat at its floor (the root), rounded into
//! the flanks by tangent arcs where asked, and a flat land left on the face
//! between neighbouring turns (the crest), its corners rounded into the
//! flanks the same way where asked. Along the
//! axis the cut is held to the thread's length by a turned clip shape,
//! which also carries the run-out, the stretch over which the groove's
//! depth falls to nothing.
//!
//! A rounded crest is not cut in one go: the arcs would meet the face
//! tangent along whole helices, which a cut cannot settle. The groove is
//! cut sharp, the teeth are turned down below where the crest arcs start,
//! and each tooth's top, its land, crest arcs and the flanks down to that
//! depth, is swept on its own and fused back, so the tangent contacts lie
//! inside one sweep. The teeth put back would fill anything else crossing
//! the threaded stretch, so a rounded crest is refused unless the solid
//! there is just the band between the face and the turned-down depth.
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
    Built, Containment, History, check, classify_in_solid_exact, extent_along, face_normal,
    make_edge_between, make_face, make_polygon, make_revolution, make_vertex, make_wire,
};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail, ogeom_err};
use ogeom_geom::{
    BSplineCurve, CircleCurve, Curve, LineCurve, PlaneSurface, Surface as _, SurfaceGeometry,
};
use ogeom_math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Vector, Weighted};
use ogeom_topo::{Model, SameKey, Shape, ShapeType, explore_unique};

use crate::sweep::{SharedStrips, helical_fit_target, make_helical_sweep_sharing};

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
/// A `root_radius` rounds the floor into each flank with a tangent arc, and
/// a `crest_radius` the land into each flank; the widths stay those of the
/// sharp section.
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
    /// corners sharp. Where the two arcs leave no more of the floor than
    /// the thread's walls are fitted to (a hundred times the confusion),
    /// they are one arc, tangent to the floor and both flanks, its radius
    /// differing from this by no more than the floor left over the arcs'
    /// two reaches per unit radius.
    /// On a cone the arc is drawn as the rest of the section is, its
    /// heights square to the axis, so the shear along the cone turns it
    /// into an elliptical arc, still tangent to the floor and the flanks.
    pub root_radius: f64,
    /// The radius of the arcs that round the land on the face into the
    /// flanks, each tangent to the face and to its flank; zero leaves the
    /// corners sharp. Where the two arcs leave no more of the land than the
    /// walls are fitted to, they are one arc, tangent to the face and both
    /// flanks, as the root's. The straight flank left between the crest's
    /// arcs and the root's must be at least sixty-four times that fit, a
    /// margin measured on the boolean rather than derived. On a cone
    /// the arc is an elliptical arc, as the root's.
    pub crest_radius: f64,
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
            crest_radius: 0.0,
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
        self.reach(self.root_radius)
    }

    /// How far along the land each crest arc reaches from its corner, as
    /// [`ThreadForm::root_reach`]: the land meets each flank at the same
    /// angle the floor does.
    fn crest_reach(&self) -> (f64, f64) {
        self.reach(self.crest_radius)
    }

    fn reach(&self, radius: f64) -> (f64, f64) {
        let reach = |a: f64| radius * a.cos() / (1.0 + a.sin());
        (reach(self.flank_angle), reach(self.far_flank()))
    }

    /// How far below the face the crest's arcs end on the flanks, and how
    /// far above the floor the root's do, each the farther of the two
    /// flanks', as drawn: between them the flanks are straight.
    fn straight_flank(&self, tol: Tolerances) -> (f64, f64) {
        let (a, b) = (self.flank_angle.cos(), self.far_flank().cos());
        let along = |arcs: Arcs| (arcs.near * a).max(arcs.far * b);
        let crest = along(self.drawn_arcs(self.crest_radius, self.crest, tol));
        let root = if self.root_radius > 0.0 {
            along(self.drawn_arcs(self.root_radius, self.root, tol))
        } else {
            0.0
        };
        (crest, root)
    }

    /// The arcs of `radius` rounding a flat `width` wide (the land or the
    /// floor) into its two flanks, as drawn. Where they leave no more of
    /// the flat than the thread's walls are fitted to, a strip that narrow
    /// could not be told from its neighbours, and they are one arc: the
    /// circle tangent to the flat and both flanks, whose radius is the
    /// width over the two reaches per unit radius. Each reach grows with
    /// the radius, so the drawn radius differs from the one asked by no
    /// more than the flat left over that sum, under the fit too.
    fn drawn_arcs(&self, radius: f64, width: f64, tol: Tolerances) -> Arcs {
        let (near, far) = self.reach(radius);
        if width - near - far > helical_fit_target(tol) {
            return Arcs {
                radius,
                near,
                far,
                one: false,
            };
        }
        let (per_near, per_far) = self.reach(1.0);
        let radius = width / (per_near + per_far);
        Arcs {
            radius,
            near: radius * per_near,
            far: radius * per_far,
            one: true,
        }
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
            self.crest_radius,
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
        if self.crest_radius < 0.0 {
            ogeom_bail!(
                Construction,
                "a crest radius of {} is not a length",
                self.crest_radius
            );
        }
        if self.crest_radius > 0.0 {
            // A groove's far crest arc and the next one's near arc share
            // the land between them, and may take all of it, as one arc.
            let (near, far) = self.crest_reach();
            if near + far > self.crest + eps {
                ogeom_bail!(
                    Construction,
                    "crest arcs of radius {} reach {} along the land, past its {}",
                    self.crest_radius,
                    near + far,
                    self.crest
                );
            }
            // Down each flank the crest arc must end above the root's.
            let (root_near, root_far) = self.root_reach();
            let down = |crest: f64, root: f64, a: f64| (crest + root) * a.cos();
            if down(near, root_near, self.flank_angle).max(down(far, root_far, self.far_flank()))
                >= self.depth - eps
            {
                ogeom_bail!(
                    Construction,
                    "crest arcs of radius {} and root arcs of radius {} meet on \
                     the flanks of a groove {} deep",
                    self.crest_radius,
                    self.root_radius,
                    self.depth
                );
            }
            // The teeth are turned down halfway along the straight flank
            // left between the arcs, and put back reaching three quarters
            // of the way: the put-back teeth's floor stands a quarter of
            // the flank from the band's floor and from the root's arcs, and
            // the grooves' flanks are split there, the last quarter a strip
            // of its own along the whole helix. The clip cuts each such
            // strip across at the thread's ends. Sixty-four fits, sixteen
            // in each quarter, is a measured margin, not a derived bound:
            // on a metric form strips four and eight fits wide left pieces
            // the boolean did not close, and sixteen built. A step that
            // fails above it is refused by name ([`crest_named`]). The
            // floor and the band's floor, each fitted on its own and up to
            // a fit from where it is drawn, stay well apart.
            let (drop, rise) = self.straight_flank(tol);
            let left = self.depth - drop - rise;
            let least = 64.0 * helical_fit_target(tol);
            if left < least {
                ogeom_bail!(
                    Construction,
                    "crest arcs of radius {} and root arcs of radius {} leave {} of \
                     straight flank on a groove {} deep, under the {} a rounded crest \
                     is turned down and put back across",
                    self.crest_radius,
                    self.root_radius,
                    left,
                    self.depth,
                    least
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

/// Where the groove whose floor starts at `s` has its flanks split, as
/// `(t, s)` in the section: on the far flank, then the near one, the point
/// `floor` below the face and the point where the crest's arc meets the
/// flank. The teeth put back over a rounded crest run along the flanks
/// between the two, and both sweeps take those walls on one surface (see
/// [`SharedStrips`]).
fn flank_splits(form: &ThreadForm, s: f64, floor: f64, tol: Tolerances) -> [[(f64, f64); 2]; 2] {
    let depth = form.depth;
    let (a, b) = (form.flank_angle, form.far_flank());
    let Arcs { near, far, .. } = form.drawn_arcs(form.crest_radius, form.crest, tol);
    let corner_far = s + form.root + depth * b.tan();
    let corner_near = s - depth * a.tan();
    [
        [
            (-floor, s + form.root + (depth - floor) * b.tan()),
            (-far * b.cos(), corner_far - far * b.sin()),
        ],
        [
            (-floor, s - (depth - floor) * a.tan()),
            (-near * a.cos(), corner_near + near * a.sin()),
        ],
    ]
}

/// [`groove_section`], its flanks split at `splits` ([`flank_splits`])
/// where given.
fn split_groove_section(
    form: &ThreadForm,
    s: f64,
    e: f64,
    splits: Option<[[(f64, f64); 2]; 2]>,
    tol: Tolerances,
) -> Vec<Piece> {
    let mut pieces = groove_section(form, s, e, tol);
    if let Some([far, near]) = splits {
        // Down the far flank after its top, and up the near one at the
        // section's end.
        pieces.splice(2..2, [Piece::Line(far[1]), Piece::Line(far[0])]);
        pieces.extend([Piece::Line(near[0]), Piece::Line(near[1])]);
    }
    pieces
}

/// The groove's section for the start at `s`: its floor from `s` to
/// `s + root` at `depth` below the face, its flanks up to `e` above it,
/// and the floor rounded into the flanks where the form asks; the land is
/// left sharp, a rounded crest being put back after the cut.
fn groove_section(form: &ThreadForm, s: f64, e: f64, tol: Tolerances) -> Vec<Piece> {
    let depth = form.depth;
    let (a, b) = (form.flank_angle, form.far_flank());
    // From the near flank up past the face to `e` above it and across to
    // the far flank.
    let mut pieces = vec![
        Piece::Line((e, s - (depth + e) * a.tan())),
        Piece::Line((e, s + form.root + (depth + e) * b.tan())),
    ];
    if form.root_radius <= 0.0 {
        pieces.push(Piece::Line((-depth, s + form.root)));
        if form.root > tol.confusion() {
            pieces.push(Piece::Line((-depth, s)));
        }
        return pieces;
    }
    let Arcs {
        radius: r,
        near,
        far,
        one,
    } = form.drawn_arcs(form.root_radius, form.root, tol);
    // Each arc's centre stands `r` above the floor over where it touches
    // the floor, and it meets its flank `reach` up the flank from the
    // corner.
    let near_centre = (r - depth, s + near);
    let far_centre = (r - depth, s + form.root - far);
    let on_near_flank = (near.mul_add(a.cos(), -depth), s - near * a.sin());
    let on_far_flank = (far.mul_add(b.cos(), -depth), s + form.root + far * b.sin());
    pieces.push(Piece::Line(on_far_flank));
    if !one {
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
        // One arc: both centres are the same point.
        pieces.push(Piece::Arc {
            centre: near_centre,
            to: on_near_flank,
        });
    }
    pieces
}

/// A pair of arcs rounding a flat into its flanks, as drawn: their radius,
/// how far each reaches along the flat from its corner (the near flank's
/// and the far one's), and whether they take the whole flat as one arc.
#[derive(Clone, Copy, Debug)]
struct Arcs {
    radius: f64,
    near: f64,
    far: f64,
    one: bool,
}

/// How the solid goes on past an end of the thread.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Past {
    /// The solid stops at the end: the groove runs out into the air.
    Free,
    /// The solid carries on past the end, by the given length along the
    /// thread, within the face's own surface run on (a chamfer, a tip
    /// tapering in): the groove runs on through it and out.
    RunsOn(f64),
    /// The thread ends inside the face, or the solid carries on past the
    /// end beyond the face's surface (a shoulder): the groove ends in the
    /// end's plane.
    Stops,
}

/// How `solid` goes on past the thread's end at `s` along it, `outward`
/// the sign of the way out, the solid reaching `reach` past it.
///
/// Free where the solid holds neither of two points halfway down the
/// groove just past the end. Otherwise the groove may run on only where
/// nothing of the solid stands over the face's surface run on, anywhere
/// round the axis, as far as the solid reaches: the band from that
/// surface up to `top`, the clip's own reach, turned a whole turn from
/// just past the end to past the solid's end, holds nothing of the solid
/// standing more than ten tolerances over that surface, and no more of it
/// than a skin a tolerance thick over its floor: the height catches a lug
/// far along a long tip, whose volume is small beside the band's, and the
/// volume a low smooth bump, whose top stands between the readings of its
/// height. The band starts ten
/// tolerances past the end, so that a chamfer or countersink leaving the
/// face's end, which meets the surface run on only there, touches nothing
/// of it. A band that holds any (a shoulder, a collar, a lug, a flat's
/// shoulder) or only touches the solid over a face (a common with no
/// volume) stops the groove at the end. So does a face of the solid on
/// or just under the face's own surface past the end (`continued`): the
/// face bounds the thread there, though nothing stands over it.
#[allow(clippy::too_many_arguments, reason = "one end's reading")]
fn past(
    model: &mut Model,
    solid: &Shape,
    (section, axis): (&Section, Axis),
    (s, outward): (f64, f64),
    reach: f64,
    margin: f64,
    (depth, top): (f64, f64),
    continued: bool,
    tol: Tolerances,
) -> OgeomResult<Past> {
    let out = |model: &Model, beyond: f64| -> OgeomResult<bool> {
        let probe = section.point(-depth / 2.0, s + outward * beyond);
        Ok(classify_in_solid_exact(model, solid, probe, tol)? == Containment::Out)
    };
    if out(model, margin / 2.0)? && out(model, margin)? {
        return Ok(Past::Free);
    }
    if continued || reach <= tol.confusion() {
        return Ok(Past::Stops);
    }
    let near = s + outward * 10.0 * tol.confusion();
    let far = s + outward * (reach + margin);
    let corners = [(0.0, near), (top, near), (top, far), (0.0, far)];
    let profile = section.face(model, &corners, tol)?;
    let ring = make_revolution(model, &profile, axis, TAU, tol)?.shape;
    let over = ogeom_bool::common(model, &ring, solid, tol)?.shape;
    if explore_unique(model, &over, ShapeType::Face)?.is_empty() {
        return Ok(Past::RunsOn(reach));
    }
    if explore_unique(model, &over, ShapeType::Solid)?.is_empty() {
        return Ok(Past::Stops);
    }
    // How far what the band holds stands over the face's surface run on,
    // read at its mesh's vertices and on each face's surface at its
    // triangles' middles, and how much of it there is: a lug far along a
    // long tip is small beside the band but stands high, and a low smooth
    // bump stands between the readings but holds volume.
    let d = axis.direction.vector();
    let over_surface = |p: Point| {
        let r = p - axis.location;
        let radial = (r - d * r.dot(d)).magnitude();
        let at = (p - section.start).dot(section.along);
        section.air * (radial - section.slope.mul_add(at, section.radius))
    };
    let mut height = f64::NEG_INFINITY;
    for face in explore_unique(model, &over, ShapeType::Face)? {
        let mesh =
            ogeom_mesh::triangulate_face(model, &face, ogeom_mesh::Deflection::default(), tol)?;
        for &p in &mesh.positions {
            height = height.max(over_surface(p));
        }
        let surface = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|f| model.geometry().surface(f.surface))
            .cloned();
        let placement = face.transform(model.datums())?;
        if let Some(surface) = surface {
            for n in 0..mesh.triangles.len() {
                let Some(c) = mesh.triangle_parameters(n) else {
                    continue;
                };
                let (u, v) = (
                    (c[0].0 + c[1].0 + c[2].0) / 3.0,
                    (c[0].1 + c[1].1 + c[2].1) / 3.0,
                );
                if let Ok(p) = surface.point_at(u, v, tol) {
                    height = height.max(over_surface(placement.apply(p)));
                }
            }
        }
    }
    let deflection = ogeom_mesh::Deflection::default();
    let held = ogeom_algo::volume_properties(model, &over, deflection, tol)?.mass;
    let radius = section.slope.mul_add(s, section.radius).abs();
    let skin = TAU * radius * (far - near).abs() * tol.confusion();
    Ok(if height <= 10.0 * tol.confusion() && held.abs() <= skin {
        Past::RunsOn(reach)
    } else {
        Past::Stops
    })
}

/// Which ends of `face` the solid carries on past on or just under the
/// face's own surface, `(low, high)` along `axis` (its support, as
/// [`support_of`] reads it): another face of the solid, on a cylinder or
/// cone about the same axis (within `within` of it, and a microradian)
/// and lying wholly past that end, every point of whose mesh stands no
/// more than `within` from that surface run on on the material's side, or
/// anywhere on the air's (`air` as [`Section`]'s). Such a face is the face's own surface carried on, a
/// shank stepped up from it, or one stepped down too little for the
/// groove to run on into it whole.
fn continued_ends(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    (axis, radius, slope): (Axis, f64, f64),
    (low, high): (f64, f64),
    (air, within): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(bool, bool)> {
    let d = axis.direction.vector();
    let radius_at = |x: f64| slope.mul_add(x, radius);
    let mut ends = (false, false);
    for other in explore_unique(model, solid, ShapeType::Face)? {
        if SameKey(other.clone()) == SameKey(face.clone()) {
            continue;
        }
        let Ok((n, _, _)) = support_of(model, &other, tol) else {
            continue;
        };
        // About the same axis to within what the face may stand under the
        // surface: a split face's support may sit a hair off.
        let dn = n.direction.vector();
        let offset = n.location - axis.location;
        let off_axis = (offset - d * offset.dot(d)).magnitude();
        if d.cross(dn).magnitude() > 1e-6 || off_axis > within {
            continue;
        }
        let (lo, hi) = extent_along(model, &other, axis, tol)?;
        if hi > low + tol.confusion() && lo < high - tol.confusion() {
            continue;
        }
        // Where the face stands, read at its own mesh's vertices rather
        // than from its support's equation, so a support a hair off the
        // axis reads as where it is.
        let mesh =
            ogeom_mesh::triangulate_face(model, &other, ogeom_mesh::Deflection::default(), tol)?;
        let standing = mesh.positions.iter().all(|&p| {
            let r = p - axis.location;
            let x = r.dot(d);
            let radial = (r - d * x).magnitude();
            air * (radial - radius_at(x)) >= -within - tol.confusion()
        });
        if !standing {
            continue;
        }
        if hi <= low + tol.confusion() {
            ends.0 = true;
        }
        if lo >= high - tol.confusion() {
            ends.1 = true;
        }
    }
    Ok(ends)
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
/// material there. Where it carries on past the end within the face's
/// surface run on (a chamfer, a tip tapering in), the groove runs on
/// through it and out of the solid's end, as a die cuts it. Where it
/// carries on past the end beyond that surface (a shoulder), the groove
/// ends in the end's plane, the run-out's cone too.
///
/// The groove's walls are fitted through their exact screw images within
/// a hundred times `tol.confusion()`; its ends, on the clip, are exact.
/// With a rounded crest the land left between the grooves is such a fitted
/// wall too, the tooth's top swept with the rest of it, not the face's own
/// cylinder or cone.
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
/// a chamfer is asked at an end the solid carries on past; if a rounded
/// crest is asked where the solid is not plain over the threaded stretch
/// (a hole or another feature across it); and as the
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
    // How the solid goes on past each end of the face the thread reaches.
    let margin = (pitch / 4.0).min(depth);
    let (solid_low, solid_high) = extent_along(model, solid, axis, tol)?;
    // How far the solid reaches past the thread's start and past the end
    // at `length`, along the thread.
    let (past_start, past_end) = if form.from_far_end {
        (solid_high - high, high - length - solid_low)
    } else {
        (low - solid_low, solid_high - (low + length))
    };
    // How far into the air the clip reaches over the face's surface.
    let g = (0.1 * depth).min(e);
    let top = e + g;
    let (past_low, past_high) = continued_ends(
        model,
        solid,
        face,
        (axis, axis_radius, axis_slope),
        (low, high),
        (air, e / 8.0),
        tol,
    )?;
    let (continued_start, continued_end) = if form.from_far_end {
        (past_high, past_low)
    } else {
        (past_low, past_high)
    };
    let start = past(
        model,
        solid,
        (&section, axis),
        (0.0, -1.0),
        past_start,
        margin,
        (depth, top),
        continued_start,
        tol,
    )?;
    let end = if length >= span - tol.confusion() {
        past(
            model,
            solid,
            (&section, axis),
            (length, 1.0),
            past_end,
            margin,
            (depth, top),
            continued_end,
            tol,
        )?
    } else {
        Past::Stops
    };
    let start_free = start == Past::Free;

    let mut steps: Vec<History> = Vec::new();
    let mut current = solid.clone();

    if form.chamfer && !start_free {
        ogeom_bail!(
            Construction,
            "a thread's chamfer is turned off an end where the solid stops; \
             the solid carries on past this one"
        );
    }
    // A 45 degree cone from the groove's floor at the end out to the face
    // a depth along, and on past both a little into the air. A rounded
    // crest's teeth are put back over the face's whole stretch, so there
    // the cone is turned last; a cut commutes with the thread's.
    let chamfer_tool = |model: &mut Model| -> OgeomResult<Shape> {
        let g = margin;
        let corners = [(-depth - g, -g), (g, -g), (g, depth + g)];
        let profile = section.face(model, &corners, tol)?;
        Ok(make_revolution(model, &profile, axis, TAU, tol)?.shape)
    };
    let chamfer_first = form.chamfer && form.crest_radius <= 0.0;
    if chamfer_first {
        let tool = chamfer_tool(model)?;
        let cut = ogeom_bool::cut(model, &current, &tool, tol)?;
        current = cut.shape;
        steps.push(cut.history);
    }

    // The clip: the stretch of the axis the thread runs over, between
    // radii clear of the groove's floor and its top, with the run-out's
    // cone at the far end.
    let s_start = match start {
        Past::Free => -margin,
        Past::RunsOn(reach) => -(reach + margin),
        Past::Stops => 0.0,
    };
    let (t_lo, t_hi) = (-depth - g, e + g);
    let mut clip_corners = vec![(t_lo, s_start), (t_hi, s_start)];
    if form.run_out > 0.0 {
        // The cone through the floor where the run-out starts and the face
        // where the thread ends, carried a little past the face; where the
        // solid carries on past the face's end, it stops in the end's plane
        // rather than cut past it.
        let slope = form.run_out / depth;
        let blocked = end == Past::Stops && length >= span - tol.confusion();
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
        let s_top = match end {
            Past::Free => length + margin,
            Past::RunsOn(reach) => length + reach + margin,
            Past::Stops => length,
        };
        clip_corners.push((t_hi, s_top));
        clip_corners.push((t_lo, s_top));
    }
    let clip_profile = section.face(model, &clip_corners, tol)?;
    let clip = make_revolution(model, &clip_profile, axis, TAU, tol)?.shape;

    // A rounded crest's tools, made and checked before anything is cut.
    let crest = if form.crest_radius > 0.0 {
        // The crest's arcs touch the face along a helix, which the cut
        // cannot meet: the teeth are turned down to `under` below the
        // face, between the crest arcs and the root's, and their tops,
        // land and arcs swept whole, are put back.
        let (crest_drop, root_rise) = form.straight_flank(tol);
        let under = f64::midpoint(crest_drop, depth - root_rise);
        // The teeth are turned down and put back over the face's own
        // stretch: past the solid's end the groove cuts air, and a tooth
        // swept there would stand out in it. Where the groove runs on
        // through what the solid carries on with under the face's surface
        // (a chamfered tip), they are turned down and put back there too,
        // the teeth held to the solid, as a die leaves them.
        // The swept ridge's floor matches a drum only to within the sweep's
        // fit, wider than the tolerance it is drawn to: laid on the skin's
        // floor, the two would cross back and forth. The ridge reaches down
        // to `floor` instead, halfway on to the root's arcs, so its floor
        // lies inside the teeth's material. Its flanks below `under` then
        // lie along the groove's. The groove's section splits each flank at
        // `floor` and where the crest's arc meets it, and the ridge's flank
        // is that very piece: both sweeps build its wall on one surface,
        // its rails that surface's own borders ([`SharedStrips`]), so the
        // fuse meets the two flanks on one chart rather than on two fits.
        // Two stretches of the ridge's near flank have no groove wall a turn
        // back to take and are fitted on their own, both outside the clip:
        // past the grooves' last whole quarter, at least three quarters of
        // a lead past the clip's far end, and the first eighth turn, whose
        // quarters are set off from the grooves' by an eighth, at least
        // seven eighths of a lead before the clip's start. The fused
        // result is checked all the same ([`fused_cleanly`]).
        let floor = f64::midpoint(under, depth - root_rise);
        let blocked = end == Past::Stops && length >= span - tol.confusion();
        let band_to = |low: f64| {
            let mut corners = vec![(-low, 0.0), (t_hi, 0.0)];
            if form.run_out > 0.0 {
                let slope = form.run_out / depth;
                let t_top = if blocked { 0.0 } else { e / 2.0 };
                let s_top = length + t_top * slope;
                corners.push((t_hi, s_top));
                corners.push((t_top, s_top));
                corners.push((-low, length - low * slope));
            } else {
                corners.push((t_hi, length));
                corners.push((-low, length));
            }
            corners
        };
        let skin = band_to(under);
        let mut held_corners = skin.clone();
        held_corners[0].0 = t_lo;
        if let Some(last) = held_corners.last_mut() {
            *last = if form.run_out > 0.0 {
                let slope = form.run_out / depth;
                (t_lo, length + t_lo * slope)
            } else {
                (t_lo, length)
            };
        }
        // The put-back teeth's floor is fitted, and may stand as far again
        // under `floor` as the walls' fit.
        let reach_profile = section.face(model, &band_to(floor + helical_fit_target(tol)), tol)?;
        let reach = make_revolution(model, &reach_profile, axis, TAU, tol)?.shape;
        let skin_profile = section.face(model, &skin, tol)?;
        let skin = make_revolution(model, &skin_profile, axis, TAU, tol)?.shape;
        let held_profile = section.face(model, &held_corners, tol)?;
        let ridge_clip = make_revolution(model, &held_profile, axis, TAU, tol)?.shape;
        // The stretches the groove runs on over past the face's ends, each
        // `(from, to)` along the thread: at the start, and at the end where
        // no run-out takes the groove out of the face before it.
        let mut run_ons = Vec::new();
        if let Past::RunsOn(reach) = start {
            run_ons.push((-(reach + margin), 0.0));
        }
        if let Past::RunsOn(reach) = end
            && form.run_out <= 0.0
        {
            run_ons.push((length, length + reach + margin));
        }
        let mut run_on_skins = Vec::with_capacity(run_ons.len());
        let mut run_on_clips = Vec::with_capacity(run_ons.len());
        for &(from, to) in &run_ons {
            let band = |model: &mut Model, low: f64| -> OgeomResult<Shape> {
                let corners = [(low, from), (t_hi, from), (t_hi, to), (low, to)];
                let profile = section.face(model, &corners, tol)?;
                Ok(make_revolution(model, &profile, axis, TAU, tol)?.shape)
            };
            run_on_skins.push(band(model, -under)?);
            let clip = band(model, t_lo)?;
            run_on_clips.push(ogeom_bool::common(model, &clip, solid, tol)?.shape);
        }
        // The planes square to the axis the skin ends in: where the thread
        // starts, and where it ends unless a free run-out's cone ends it
        // there, the plane then running through the skin above the face.
        let mut ends = vec![section.start];
        if form.run_out <= 0.0 || blocked {
            ends.push(section.point(0.0, length));
        }
        let support = (axis, axis_radius, axis_slope);
        // The skin's stretch of the axis, the run-out's cone included.
        let band = [
            section.start,
            section.start + along * (length + form.run_out.max(0.0)),
        ];
        if let Some(other) = feature_over(
            model,
            solid,
            (face, support, band),
            &reach,
            (along, &ends),
            tol,
        )? {
            ogeom_bail!(
                Construction,
                "a rounded crest is put back on a plain stretch of the face: a {other} of the \
                 solid lies within {floor} of the face over the thread (a hole or another \
                 feature crosses the threaded stretch)"
            );
        }
        // A run-out ending on the face's own end with no shoulder there fades
        // the land out on the face's rim, where the land, the run-out's cone
        // and the end's plane meet in one circle: the teeth are not put back
        // across it.
        if form.run_out > 0.0 && length >= span - tol.confusion() && !blocked {
            ogeom_bail!(
                Construction,
                "a rounded crest's run-out ends at the face's end where the solid does not \
                 stop against a shoulder there: the land fades out on the face's rim, which \
                 is not built; end the thread short of the face's end, or drop the run-out"
            );
        }
        Some((floor, skin, ridge_clip, run_on_skins, run_on_clips))
    } else {
        None
    };

    // The groove's section, a trapezoid (a triangle with no root) from the
    // floor up past the face, swept a lead beyond the clip each way.
    let s_lo = s_start - lead - pitch;
    let run_on = match end {
        Past::RunsOn(reach) => reach,
        Past::Free | Past::Stops => 0.0,
    };
    let s_hi = length + run_on + margin + lead + pitch;
    let turns = (s_hi - s_lo) / lead;
    let sharp = ThreadForm {
        crest_radius: 0.0,
        ..*form
    };
    // Where a rounded crest's teeth are put back, each groove's flanks
    // between `floor` and the crest's arcs are walls the teeth share: the
    // grooves' sweeps fit them and the teeth's take them on the same
    // surfaces.
    let floor = crest.as_ref().map(|c| c.0);
    let named = match floor {
        Some(floor) => (0..form.starts)
            .flat_map(|k| {
                let at = s_lo + pitch * f64::from(k) - form.root / 2.0;
                flank_splits(form, at, floor, tol)
                    .map(|[low, high]| [section.point(low.0, low.1), section.point(high.0, high.1)])
            })
            .collect(),
        None => Vec::new(),
    };
    let mut shared = SharedStrips::new(named);
    let screw_of = (lead, turns, form.left_handed, slope * lead);
    for k in 0..form.starts {
        let s = s_lo + pitch * f64::from(k);
        let at = s - form.root / 2.0;
        let splits = floor.map(|floor| flank_splits(form, at, floor, tol));
        let pieces = split_groove_section(&sharp, at, e, splits, tol);
        let profile = section.rounded_face(model, &pieces, tol)?;
        let screw = Axis {
            location: section.start,
            direction: Direction::new(along, tol)?,
        };
        let groove =
            make_helical_sweep_sharing(model, &profile, screw, screw_of, &mut shared, tol)?.shape;
        let held = ogeom_bool::common(model, &groove, &clip, tol);
        let cut = held.and_then(|held| {
            if crest.is_some() && !one_clean_solid(model, &held.shape, tol)? {
                ogeom_bail!(NotDone, "the clipped groove is not one clean solid");
            }
            ogeom_bool::cut(model, &current, &held.shape, tol)
        });
        let mut cut = if crest.is_some() {
            crest_named(form, cut, "grooves did not cut", tol)?
        } else {
            cut?
        };
        cut.history.generate(face, cut.shape.clone());
        current = cut.shape;
        steps.push(cut.history);
    }
    if let Some((floor, skin, mut ridge_clip, run_on_skins, run_on_clips)) = crest {
        for skin in std::iter::once(&skin).chain(&run_on_skins) {
            let turned = ogeom_bool::cut(model, &current, skin, tol)?;
            current = turned.shape;
            steps.push(turned.history);
        }
        for clip in &run_on_clips {
            ridge_clip = ogeom_bool::fuse(model, &ridge_clip, clip, tol)?.shape;
        }
        for k in 0..form.starts {
            let s = s_lo + pitch * f64::from(k) - form.root / 2.0;
            let pieces = ridge_section(form, s, floor, tol);
            let profile = section.rounded_face(model, &pieces, tol)?;
            let screw = Axis {
                location: section.start,
                direction: Direction::new(along, tol)?,
            };
            let ridge =
                make_helical_sweep_sharing(model, &profile, screw, screw_of, &mut shared, tol)?
                    .shape;
            let held = ogeom_bool::common(model, &ridge, &ridge_clip, tol);
            let held = crest_named(form, held, "teeth did not fuse", tol)?.shape;
            let fused = ogeom_bool::fuse(model, &current, &held, tol);
            let mut fused = crest_named(form, fused, "teeth did not fuse", tol)?;
            fused.history.generate(face, fused.shape.clone());
            current = fused.shape;
            steps.push(fused.history);
        }
        fused_cleanly(model, &current, tol)?;
    }
    if form.chamfer && !chamfer_first {
        let tool = chamfer_tool(model)?;
        let cut = ogeom_bool::cut(model, &current, &tool, tol)?;
        current = cut.shape;
        steps.push(cut.history);
    }
    Ok(Built::new(current, History::chain(&steps)))
}

/// Refuses by name a rounded crest's result that is not one closed, valid
/// solid: a guard on the fuse that puts the teeth back, whose flanks meet
/// the grooves' on shared surfaces.
fn fused_cleanly(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<()> {
    if !one_clean_solid(model, solid, tol)? {
        ogeom_bail!(
            Construction,
            "the rounded crest's teeth did not fuse cleanly; see #1834"
        );
    }
    Ok(())
}

/// Whether `solid` is one closed, valid solid of one shell.
fn one_clean_solid(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    Ok(explore_unique(model, solid, ShapeType::Solid)?.len() == 1
        && explore_unique(model, solid, ShapeType::Shell)?.len() == 1
        && check(model, solid, tol)?.is_valid())
}

/// A rounded crest's boolean step, a failure the boolean could not
/// resolve refused by name: the step cuts across the strips the grooves'
/// flanks are split into, the narrowest a quarter of the straight flank,
/// and the straight flank's least length is measured, not derived.
/// Other errors pass as they are.
fn crest_named<T>(
    form: &ThreadForm,
    step: OgeomResult<T>,
    what: &str,
    tol: Tolerances,
) -> OgeomResult<T> {
    step.map_err(|e| {
        if !e.is_tolerance_sensitive() {
            return e;
        }
        let (drop, rise) = form.straight_flank(tol);
        ogeom_err!(
            Construction,
            "the rounded crest's {what} cleanly across {} of straight flank ({e}); see #1834",
            form.depth - drop - rise
        )
    })
}

/// What of `solid`, other than `face`, bounds its material within
/// `skin`, the turned-down band over the threaded stretch: the kind of
/// the first face of their common that comes neither from the face nor
/// from one of the skin's, lies neither on the face's own drum or cone
/// over the band (`support`, as [`support_of`] reads it, between the axis
/// points `band`) nor in one of the planes square to `along` through
/// `ends` (an end of the solid lying in the skin's own end). A face on the
/// drum is taken whichever way it faces: inside the stretch the threaded
/// face already covers the drum all round, so one facing the other way
/// would need material joined to the shaft across the band, which brings
/// a face of its own.
/// `None` where there is none: the solid there is just the band between
/// the face and the skin's floor, since nothing else bounds it. A hole, a
/// flat, a void or material standing above the face each bound it with a
/// face of their own.
fn feature_over(
    model: &mut Model,
    solid: &Shape,
    (face, support, band): (&Shape, (Axis, f64, f64), [Point; 2]),
    skin: &Shape,
    (along, ends): (Vector, &[Point]),
    tol: Tolerances,
) -> OgeomResult<Option<String>> {
    let common = ogeom_bool::common(model, solid, skin, tol)?;
    let mut own: Vec<SameKey> = common
        .history
        .trace(face)
        .iter()
        .map(|f| SameKey(f.clone()))
        .collect();
    for f in explore_unique(model, skin, ShapeType::Face)? {
        own.extend(common.history.trace(&f).iter().map(|f| SameKey(f.clone())));
    }
    for f in explore_unique(model, &common.shape, ShapeType::Face)? {
        if own.contains(&SameKey(f.clone())) {
            continue;
        }
        // Another face on the face's own drum or cone (the face split into
        // pieces) bounds the band as the face does, to within the larger of
        // the two faces' tolerances.
        let stated = |f: &Shape| {
            model
                .tolerance_of(f)
                .ok()
                .flatten()
                .map_or(0.0, |t| t.get())
        };
        let within = tol.confusion().max(stated(face)).max(stated(&f));
        if let Ok(other) = support_of(model, &f, tol)
            && same_support(support, other, band, within)
        {
            continue;
        }
        let id = model
            .node(&f)
            .and_then(|n| n.data().as_face())
            .map(|d| d.surface);
        let Some(mut at) = id.and_then(|id| model.geometry().surface(id)) else {
            return Ok(Some("face on no surface".into()));
        };
        while let SurfaceGeometry::Trimmed(t) = at {
            at = t.basis();
        }
        if let SurfaceGeometry::Plane(plane) = at {
            let placement = f.transform(model.datums())?;
            let frame = plane.plane().frame();
            let normal = placement.apply_direction(frame.z(), tol)?.vector();
            let origin = placement.apply(frame.origin());
            let square = normal.cross(along).magnitude() <= tol.angular();
            if square
                && ends
                    .iter()
                    .any(|e| (origin - *e).dot(along).abs() <= tol.confusion())
            {
                continue;
            }
        }
        return Ok(Some(match at {
            SurfaceGeometry::Plane(_) => "plane face".into(),
            SurfaceGeometry::Cylinder(_) => "cylindrical face".into(),
            SurfaceGeometry::Cone(_) => "conical face".into(),
            _ => "face".into(),
        }));
    }
    Ok(None)
}

/// Whether two supports read by [`support_of`] are one drum or cone over
/// the band between the points `band` of the first's axis: at each, the
/// point lies on the second's axis and the two radii there agree, within
/// `within`. Both gaps are convex along the first axis (a point's distance
/// from a line, and the size of a difference of two radii linear along
/// it), so holding at the band's ends they hold all along it.
fn same_support(a: (Axis, f64, f64), b: (Axis, f64, f64), band: [Point; 2], within: f64) -> bool {
    let (d, e) = (a.0.direction.vector(), b.0.direction.vector());
    band.iter().all(|&p| {
        let x = (p - a.0.location).dot(d);
        let w = p - b.0.location;
        let t = w.dot(e);
        let off = (w - e * t).magnitude();
        let (ra, rb) = (a.2.mul_add(x, a.1), b.2.mul_add(t, b.1));
        off <= within && (ra - rb).abs() <= within
    })
}

/// The tooth after the groove whose floor starts at `s`, above `under`
/// below the face: up the groove's far flank, along its crest arc onto the
/// land, across the land, down the next groove's near crest arc and flank,
/// and back along `under`. Arcs leaving no more of the land than the walls
/// are fitted to are one arc ([`ThreadForm::drawn_arcs`]).
fn ridge_section(form: &ThreadForm, s: f64, under: f64, tol: Tolerances) -> Vec<Piece> {
    let (a, b) = (form.flank_angle, form.far_flank());
    let Arcs {
        radius: r,
        near,
        far,
        one,
    } = form.drawn_arcs(form.crest_radius, form.crest, tol);
    let next = s + form.pitch;
    // Along the far flank of the groove at `s` and the near flank of the
    // one at `next`, from `under` to the crest's arcs: the very pieces the
    // grooves' sections split their flanks into.
    let [far_flank, _] = flank_splits(form, s, under, tol);
    let [_, near_flank] = flank_splits(form, next, under, tol);
    let corner_far = s + form.root + form.depth * b.tan();
    let corner_near = next - form.depth * a.tan();
    let (land_far, land_near) = (corner_far + far, corner_near - near);
    let mut pieces = vec![Piece::Line(far_flank[0]), Piece::Line(far_flank[1])];
    if !one {
        pieces.push(Piece::Arc {
            centre: (-r, land_far),
            to: (0.0, land_far),
        });
        pieces.push(Piece::Line((0.0, land_near)));
        pieces.push(Piece::Arc {
            centre: (-r, land_near),
            to: near_flank[1],
        });
    } else {
        // One arc: its two reaches meet on the face.
        pieces.push(Piece::Arc {
            centre: (-r, land_far),
            to: near_flank[1],
        });
    }
    pieces.push(Piece::Line(near_flank[0]));
    pieces
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The spline surfaces of `solid`'s faces.
    fn splines(model: &Model, solid: &Shape) -> OgeomResult<Vec<ogeom_geom::BSplineSurface>> {
        let mut found = Vec::new();
        for face in explore_unique(model, solid, ShapeType::Face)? {
            let id = model
                .node(&face)
                .and_then(|n| n.data().as_face())
                .map(|d| d.surface);
            if let Some(SurfaceGeometry::BSpline(spline)) =
                id.and_then(|id| model.geometry().surface(id))
            {
                found.push(spline.clone());
            }
        }
        Ok(found)
    }

    /// A slanted edge split in three along its line sweeps as one wall
    /// cut in three: each segment's three walls on it are cut out of one
    /// fit. An edge whole is no run.
    #[test]
    fn an_edge_split_along_its_line_sweeps_as_one_wall_cut_in_three() -> OgeomResult<()> {
        let tol = Tolerances::millimetres();
        let axis = Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        };
        let plane = Plane::new(Frame::new(Point::ORIGIN, Direction::Y, Direction::X, tol)?);
        let swept = |corners: &[(f64, f64)]| -> OgeomResult<usize> {
            let points: Vec<Point> = corners
                .iter()
                .map(|&(x, z)| Point::new(x, 0.0, z))
                .collect();
            let mut model = Model::new();
            let wire = make_polygon(&mut model, &points, true, tol)?.shape;
            let face = make_face(&mut model, PlaneSurface::new(plane).into(), &[wire], tol)?.shape;
            let mut shared = SharedStrips::new(Vec::new());
            let screw = (2.0, 1.0, false, 0.0);
            let (solid, cut) = crate::sweep::counting_run_walls(|| {
                make_helical_sweep_sharing(&mut model, &face, axis, screw, &mut shared, tol)
            });
            assert!(check(&model, &solid?.shape, tol)?.is_valid());
            Ok(cut)
        };
        // The slanted edge from (4, 0.1) to (4.2, 0.9), at a quarter and
        // three quarters of the way along.
        let split = [
            (3.0, 0.0),
            (4.0, 0.1),
            (4.05, 0.3),
            (4.15, 0.7),
            (4.2, 0.9),
            (3.0, 1.0),
        ];
        let whole = [(3.0, 0.0), (4.0, 0.1), (4.2, 0.9), (3.0, 1.0)];
        // One turn in quarters.
        // One turn sweeps in five segments (an eighth, three quarters, an
        // eighth), three walls on the split edge in each.
        assert_eq!(swept(&split)?, 3 * 5);
        assert_eq!(swept(&whole)?, 0);
        Ok(())
    }

    /// Sweeps two profiles in one plane through the axis, the first by a
    /// right-hand screw of lead 2 over three turns and the second by
    /// `screw`, sharing the first's slanted edge where `named`, and counts
    /// the second's spline walls that are the first's, to the bit.
    fn walls_shared(
        second: [(f64, f64); 4],
        screw: (f64, f64, bool, f64),
        named: bool,
    ) -> OgeomResult<usize> {
        let tol = Tolerances::millimetres();
        let axis = Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        };
        let plane = Plane::new(Frame::new(Point::ORIGIN, Direction::Y, Direction::X, tol)?);
        let profile = |model: &mut Model, corners: &[(f64, f64)]| -> OgeomResult<Shape> {
            let points: Vec<Point> = corners
                .iter()
                .map(|&(x, z)| Point::new(x, 0.0, z))
                .collect();
            let wire = make_polygon(model, &points, true, tol)?.shape;
            Ok(make_face(model, PlaneSurface::new(plane).into(), &[wire], tol)?.shape)
        };
        let first = [(3.0, 0.0), (4.0, 0.1), (4.2, 0.9), (3.0, 1.0)];
        let edge = [Point::new(4.0, 0.0, 0.1), Point::new(4.2, 0.0, 0.9)];
        let mut model = Model::new();
        let mut shared = SharedStrips::new(if named { vec![edge] } else { Vec::new() });
        let a = profile(&mut model, &first)?;
        let b = profile(&mut model, &second)?;
        let a = make_helical_sweep_sharing(
            &mut model,
            &a,
            axis,
            (2.0, 3.0, false, 0.0),
            &mut shared,
            tol,
        )?
        .shape;
        let b = make_helical_sweep_sharing(&mut model, &b, axis, screw, &mut shared, tol)?.shape;
        for solid in [&a, &b] {
            assert!(check(&model, solid, tol)?.is_valid());
        }
        let ours = splines(&model, &a)?;
        let theirs = splines(&model, &b)?;
        Ok(theirs.iter().filter(|s| ours.contains(s)).count())
    }

    /// The second profile holding the first's slanted edge a turn on: swept
    /// sharing that edge by the same screw, its wall along it lies on the
    /// first's very surfaces wherever the first swept the same stretch of
    /// the turn; swept apart, on none of them.
    #[test]
    fn a_shared_edge_a_turn_on_sweeps_onto_the_same_surfaces() -> OgeomResult<()> {
        let second = [(4.0, 2.1), (5.0, 2.0), (5.0, 3.0), (4.2, 2.9)];
        let screw = (2.0, 3.0, false, 0.0);
        // Three turns in quarters set off by an eighth: the second's whole
        // quarters a turn short of the first's end, seven of them.
        assert_eq!(walls_shared(second, screw, true)?, 7);
        assert_eq!(walls_shared(second, screw, false)?, 0);
        Ok(())
    }

    /// No wall is shared with an edge a half turn on, with one twice the
    /// confusion off the named edge's turn, or a turn on under another
    /// screw: a left-hand one, whose whole turn lands the edge's ends where
    /// the right-hand one's does.
    #[test]
    fn an_edge_off_by_a_half_turn_a_little_or_another_screw_shares_no_wall() -> OgeomResult<()> {
        let screw = (2.0, 3.0, false, 0.0);
        let half_turn = [(4.0, 1.1), (5.0, 1.0), (5.0, 2.0), (4.2, 1.9)];
        assert_eq!(walls_shared(half_turn, screw, true)?, 0);
        let off = 2.0 * Tolerances::millimetres().confusion();
        let nudged = [(4.0 + off, 2.1), (5.0, 2.0), (5.0, 3.0), (4.2, 2.9)];
        assert_eq!(walls_shared(nudged, screw, true)?, 0);
        let second = [(4.0, 2.1), (5.0, 2.0), (5.0, 3.0), (4.2, 2.9)];
        assert_eq!(walls_shared(second, (2.0, 3.0, true, 0.0), true)?, 0);
        Ok(())
    }

    #[test]
    fn a_rounded_crest_result_in_two_pieces_is_refused_by_name() -> OgeomResult<()> {
        let tol = Tolerances::millimetres();
        let mut model = Model::new();
        let mut boxes = Vec::new();
        for x in [0.0, 3.0] {
            let frame = Frame::new(Point::new(x, 0.0, 0.0), Direction::Z, Direction::X, tol)?;
            boxes.push(ogeom_algo::make_box(&mut model, frame, (1.0, 1.0, 1.0), tol)?.shape);
        }
        fused_cleanly(&model, &boxes[0], tol)?;
        let both = ogeom_bool::fuse(&mut model, &boxes[0], &boxes[1], tol)?.shape;
        let refused = fused_cleanly(&model, &both, tol)
            .err()
            .map(|e| e.to_string());
        assert!(
            refused
                .as_deref()
                .is_some_and(|e| e.contains("did not fuse cleanly")),
            "{refused:?}"
        );
        Ok(())
    }

    fn z_support(radius: f64, tilt: f64) -> (Axis, f64, f64) {
        let direction = Direction::new(Vector::new(tilt, 0.0, 1.0), Tolerances::millimetres())
            .unwrap_or(Direction::Z);
        (
            Axis {
                location: Point::ORIGIN,
                direction,
            },
            radius,
            0.0,
        )
    }

    /// Two halves of one drum read a few microns apart in radius, as an
    /// import gives them, are one drum within their stated tolerance, and
    /// not within the confusion distance.
    #[test]
    fn halves_a_few_microns_apart_are_one_drum_within_their_tolerance() {
        let band = [Point::ORIGIN, Point::new(0.0, 0.0, 200.0)];
        let (a, b) = (z_support(50.0, 0.0), z_support(50.000_005, 0.0));
        assert!(same_support(a, b, band, 1e-5));
        assert!(!same_support(a, b, band, 1e-7));
    }

    /// An axis tilted by a confusion distance per unit stays within it near
    /// the frame but drifts far from it across a long band: read at the
    /// band's ends, the two are not one drum.
    #[test]
    fn an_axis_drifting_across_the_band_is_not_the_same_drum() {
        let (a, b) = (z_support(4.0, 0.0), z_support(4.0, 1e-7));
        let near = [Point::ORIGIN, Point::new(0.0, 0.0, 1.0)];
        let far = [Point::ORIGIN, Point::new(0.0, 0.0, 200.0)];
        assert!(same_support(a, b, near, 1e-7));
        assert!(!same_support(a, b, far, 1e-7));
    }
}
