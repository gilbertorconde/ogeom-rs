//! Transport a whole section by one affine map per spine parameter. The
//! section stays rational and exact; only the three columns of the moving
//! map need a distance bound. All strips use the same map, including holes.

use super::evolving::Ramp;
use super::*;
use ogeom_geom::{BSplineCurve, Curve2d as _, PlanarCurve, Surface as _};
use ogeom_math::Cylinder;
use ogeom_topo::Orientation;
use std::f64::consts::TAU;

mod bounds;
mod wall;

/// A sweep and a uniform bound on the distance from the requested sweep.
#[derive(Debug)]
pub struct CertifiedPipe {
    /// The solid (or sheet for an open wire) with the usual sweep history.
    pub built: Built,
    /// Model units, not an angle or a squared distance. An exact
    /// construction reports only the profile's own gaps and its distance
    /// from the spine's start plane. For an axially symmetric section a
    /// spin can change the point correspondence without changing the
    /// swept set.
    pub error: f64,
}

/// Carry a profile square to the start of one regular spine edge. The
/// section keeps its initial coordinates in `law`'s frame, then turns by
/// `twist` radians about the tangent, by share of arc length. The sign of
/// a support normal cancels between the initial and the moving frame.
///
/// Supports polygonal and full-circle rings, rotation-minimizing,
/// fixed-binormal and plane/cylinder normal frames, and linear or
/// piecewise monotone cubic twists. Lines and circular arcs
/// keep their exact prismatic or revolved form where the motion permits.
/// Otherwise the fit and the separation of sections are checked on whole
/// spans, including the spans between twist knots.
///
/// # Errors
///
/// Refuses unsupported profiles, laws, supports and spines, rings that
/// touch or cross and holes outside the outer ring or inside each other,
/// a profile farther off the spine's start plane than `tolerance` or
/// with gaps whose closing moves it that far, departure from the support, a singular frame, possible
/// self-intersection, or a distance bound exceeding `tolerance`. Use this
/// entry point when a certificate is required rather than a sampled fit,
/// even for laws with other builders.
pub fn make_pipe_shell_certified(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    twist: &SpineLaw,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<CertifiedPipe> {
    let twist = Ramp::of(twist, 0.0, "twist")?;
    let mut pipe = sweep(model, profile, spine, law, &twist, tolerance, tol)?;
    pipe.built = traced_pipe(
        model, pipe.built, profile, profile, spine, None, tolerance, tol,
    )?;
    Ok(pipe)
}

fn single_edge(model: &Model, spine: &Shape) -> OgeomResult<Option<Shape>> {
    Ok(match model.kind_of(spine)? {
        ShapeType::Edge => Some(spine.clone()),
        ShapeType::Wire => match model.ordered_children_of(spine)?.as_slice() {
            [one] => Some(one.clone()),
            _ => None,
        },
        _ => None,
    })
}

#[derive(Clone, Copy)]
enum Guide {
    Transport,
    Binormal(Vector),
    Radial(Cylinder),
}

struct Path {
    curve: Curve,
    start: f64,
    end: f64,
    guide: Guide,
    tol: Tolerances,
}

impl Path {
    fn sign(&self) -> f64 {
        (self.end - self.start).signum()
    }

    fn at(&self, t: f64) -> OgeomResult<Point> {
        self.curve.point_at(t, self.tol)
    }
}

pub(super) fn sweep(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    twist: &Ramp,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<CertifiedPipe> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        ogeom_bail!(
            Construction,
            "a sweep needs a finite positive distance tolerance"
        );
    }
    let Some(edge) = single_edge(model, spine)? else {
        ogeom_bail!(
            Construction,
            "a certified sweep needs one regular spine edge"
        );
    };
    let (curve, range) = profile_curve(model, &edge, tol)?;
    let (curve, (lo, hi), mirrored) = untrimmed(curve, range, tol)?;
    if !lo.is_finite() || !hi.is_finite() || hi <= lo {
        ogeom_bail!(
            Construction,
            "a sweep needs a finite, nonempty spine interval"
        );
    }
    let (start, end) = if (edge.orientation() == Orientation::Reversed) != mirrored {
        (hi, lo)
    } else {
        (lo, hi)
    };
    let guide = match law {
        PipeLaw::RotationMinimizing => Guide::Transport,
        PipeLaw::Binormal(b) => Guide::Binormal(b.vector()),
        PipeLaw::SurfaceNormal(s) => support(s, &curve, (lo, hi), tol)?,
        PipeLaw::FaceNormal(face) => {
            let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
                ogeom_bail!(Construction, "a face-normal frame needs a support face");
            };
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "missing support surface");
            };
            let placement =
                face.transform(model.datums())? * data.location.composed(model.datums())?;
            let placed = surface.transformed(&placement, tol)?;
            let guide = support(&placed, &curve, (lo, hi), tol)?;
            if !data.natural_restriction || !model.children_of(face)?.is_empty() {
                check_trim(model, face, &placed, &curve, (lo, hi), tol)?;
            }
            guide
        }
        _ => ogeom_bail!(
            Construction,
            "this frame law has no whole-span sweep certificate"
        ),
    };
    let path = Path {
        curve,
        start,
        end,
        guide,
        tol,
    };
    let at = path.at(start)?;
    let t = Direction::new(path.curve.d1_at(start, tol)? * path.sign(), tol)?.vector();
    let section = wall::Section::read(model, profile, at, t, tol)?;
    // Both branches carry the section from where it stands, so its distance
    // from the start plane is part of the error either way.
    if section.projection > tolerance {
        ogeom_bail!(
            Construction,
            "the profile stands {} off the spine's start plane, beyond the tolerance",
            section.projection
        );
    }
    // The walls carry the section with its gaps snapped shut, which moves
    // it by at most the largest pole shift. Projecting the controls onto
    // the start plane then moves it by at most the largest control
    // displacement. Both bounds rest on positive weights.
    if section.snap >= tolerance {
        ogeom_bail!(
            Construction,
            "closing the profile's gaps moves it {}, beyond the tolerance",
            section.snap
        );
    }
    // The exact builders keep the profile's own gaps: a rail swept from a
    // vertex stands off its walls by the vertex's distance from their
    // curves, and pieces sewn across a gap by its width.
    let kept = section.projection + section.snap + section.loose;
    let stationary = twist.is_level(0.0) || section.axial;
    let exact = match &path.curve {
        Curve::Line(_) => {
            if let Guide::Binormal(b) = guide
                && b.cross(t).magnitude() <= tol.angular()
            {
                ogeom_bail!(Construction, "spine tangent parallel to the binormal");
            }
            stationary
        }
        Curve::Circle(c) => {
            let axis = c.circle().frame().z().vector();
            if section.radius >= c.circle().radius() - tol.confusion() || hi - lo > TAU {
                ogeom_bail!(
                    Construction,
                    "possible self-intersection at the sweep axis or on a second turn"
                );
            }
            let parallel =
                !matches!(guide, Guide::Binormal(b) if b.cross(axis).magnitude() > tol.angular());
            stationary
                && (parallel
                    || (section.axial
                        && matches!(guide, Guide::Binormal(b) if b.dot(axis).abs() > tol.angular())))
        }
        _ => false,
    };
    if exact && kept <= tolerance {
        // A circular section hides spin, but the requested law must still
        // have a defined angle everywhere.
        twist.twist_bounds()?;
        // The prism/revolution builders already share their end edges and
        // retain the analytic walls. Where they decline, fit the motion.
        let placed = placed_path(model, spine, tol)?;
        // A profile tilted within confusion is no prism's cap; fit it.
        let built = if model.kind_of(profile)? == ShapeType::Wire
            && !ogeom_algo::is_wire_closed(model, profile, tol)?
        {
            if open_lines::open_wire_square(model, profile, &placed, tol)? {
                Some(open_lines::open_wire_legs(
                    model,
                    profile,
                    &placed,
                    PipeCorners::Mitre,
                    tolerance,
                    tol,
                )?)
            } else {
                None
            }
        } else {
            exact_legs(model, profile, &placed, false, tolerance, tol, None)?
        };
        if let Some(mut built) = built {
            if placed != *spine {
                built.history.generate(spine, built.shape.clone());
            }
            return Ok(CertifiedPipe { built, error: kept });
        }
    }
    let target = tolerance - section.snap - section.projection;
    if target <= 0.0 {
        ogeom_bail!(
            Construction,
            "the profile's distance from the spine's start plane uses up the tolerance"
        );
    }
    let mut fit = bounds::fit(&path, twist, section.radius, target)?;
    fit.error += section.snap + section.projection;
    let shape = section.build(model, &fit, tol)?;
    let mut history = History::new();
    history.generate(profile, shape.clone());
    history.generate(spine, shape.clone());
    Ok(CertifiedPipe {
        built: Built::new(shape, history),
        error: fit.error,
    })
}

/// The intersection of the inward half-planes of a simple closed polygon
/// lies inside it, even for a nonconvex boundary. A cylinder band needs
/// both full rims on the cylinder at its domain's ends, walked end to end
/// in opposite senses, and one seam along it, traversed twice. A hole
/// invalidates either proof.
fn check_trim(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<()> {
    let wires = model.children_of(face)?;
    let [wire] = wires.as_slice() else {
        ogeom_bail!(
            Construction,
            "a trimmed support face needs exactly one boundary wire"
        );
    };
    if !ogeom_algo::is_wire_closed(model, wire, tol)? {
        ogeom_bail!(
            Construction,
            "a trimmed support face needs a closed boundary"
        );
    }
    let edges = model.ordered_children_of(wire)?;
    let eps = tol.confusion();
    match surface {
        SurfaceGeometry::Plane(p) => {
            let origin = p.plane().origin();
            let normal = p.plane().frame().z().vector();
            let mut points = Vec::with_capacity(edges.len() + 1);
            for edge in &edges {
                let (line, (a, b)) = profile_curve(model, edge, tol)?;
                if !matches!(trim_basis(&line), Curve::Line(_)) {
                    ogeom_bail!(
                        Construction,
                        "a trimmed planar support needs a polygon boundary"
                    );
                }
                let (mut a, mut b) = (line.point_at(a, tol)?, line.point_at(b, tol)?);
                if edge.orientation() == Orientation::Reversed {
                    std::mem::swap(&mut a, &mut b);
                }
                if [a, b].iter().any(|&q| (q - origin).dot(normal).abs() > eps) {
                    ogeom_bail!(Construction, "the support face's boundary leaves its plane");
                }
                match points.last() {
                    None => points.push(a),
                    Some(&last) if last.distance(a) > eps => {
                        ogeom_bail!(Construction, "the support face's boundary is disconnected");
                    }
                    Some(_) => {}
                }
                points.push(b);
            }
            let last = points.len() - 1;
            if points.len() < 4 || points[0].distance(points[last]) > eps {
                ogeom_bail!(
                    Construction,
                    "a trimmed support face needs a closed boundary"
                );
            }
            // Close the polygon exactly and flatten it onto the plane: a gap
            // or lift within confusion, times a lever arm of the face's
            // distance from the origin, could otherwise outweigh a small
            // face's area or its sides' separation.
            let given = points.clone();
            points[last] = points[0];
            for q in &mut points {
                *q = *q - normal * (*q - origin).dot(normal);
            }
            if !wall::simple(&points, normal, true, tol) {
                ogeom_bail!(
                    Construction,
                    "a trimmed planar support needs a simple polygon boundary"
                );
            }
            let (x, y) = (
                p.plane().frame().x().vector(),
                p.plane().frame().y().vector(),
            );
            let form = curve.to_bspline_over(range, tol)?;
            let poles: Vec<Point> = form.control_points().iter().map(|w| w.point()).collect();
            // Coordinates of the points as given, from a pole of the spine:
            // a difference rounds relative to itself, so only the figure's
            // extent about that pole, not its distance from the origin,
            // limits the precision below.
            let anchor = poles[0];
            let flat = |q: Point| Point2::new((q - anchor).dot(x), (q - anchor).dot(y));
            let mut ring: Vec<Point2> = given[..last].iter().map(|&q| flat(q)).collect();
            // Twice the area, in square model units, about a vertex.
            let area: f64 = ring
                .windows(2)
                .map(|w| (w[0] - ring[0]).cross(w[1] - ring[0]))
                .sum();
            if area.abs() <= eps * eps {
                ogeom_bail!(Construction, "a trimmed planar support face has no area");
            }
            if area < 0.0 {
                ring.reverse();
            }
            let hull: Vec<Point2> = poles.iter().map(|&q| flat(q)).collect();
            let extent = given
                .iter()
                .chain(&poles)
                .map(|&q| q.distance(anchor))
                .fold(0.0, f64::max);
            if near_polygon(&ring, &hull, eps, extent)? {
                return Ok(());
            }
            ogeom_bail!(
                Construction,
                "cannot certify that the spine stays inside this trimmed planar support: \
                 its control hull must lie within confusion of one convex part of the face"
            );
        }
        SurfaceGeometry::Cylinder(s) => {
            let cylinder = s.cylinder();
            let frame = cylinder.frame();
            let z = frame.z().vector();
            let (lo, hi) = s.domain().1;
            let height = |p: Point| (p - frame.origin()).dot(z);
            let off_axis = |p: Point| (p - frame.origin()).cross(z).magnitude();
            // The sense each rim runs about the axis, and each edge's ends
            // in the order the wire walks it.
            let mut rims = [0.0_f64; 2];
            let mut seams = Vec::with_capacity(2);
            let mut ends = Vec::with_capacity(edges.len());
            for e in &edges {
                let (curve, (a, b)) = profile_curve(model, e, tol)?;
                let reversed = e.orientation() == Orientation::Reversed;
                let (from, to) = if reversed { (b, a) } else { (a, b) };
                let first = curve.point_at(from, tol)?;
                ends.push((first, curve.point_at(to, tol)?));
                match trim_basis(&curve) {
                    Curve::Circle(c) => {
                        let circle = c.circle();
                        let h = height(circle.centre());
                        if (b - a - TAU).abs() > tol.angular()
                            || (circle.radius() - cylinder.radius()).abs() > eps
                            || off_axis(circle.centre()) > eps
                            || circle.frame().z().vector().cross(z).magnitude() > tol.angular()
                        {
                            ogeom_bail!(
                                Construction,
                                "a cylindrical support's rim must be a whole circle of the cylinder"
                            );
                        }
                        let heading = curve.d1_at(from, tol)? * if reversed { -1.0 } else { 1.0 };
                        let sense = (first - circle.centre()).cross(heading).dot(z).signum();
                        if (h - lo).abs() <= eps {
                            rims[0] = sense;
                        } else if (h - hi).abs() <= eps {
                            rims[1] = sense;
                        }
                    }
                    Curve::Line(_) => {
                        let (p, q) = (curve.point_at(a, tol)?, curve.point_at(b, tol)?);
                        let (hp, hq) = (height(p), height(q));
                        // Endpoints over one point of the circle: the
                        // segment runs up the cylinder at that azimuth.
                        if (off_axis(p) - cylinder.radius()).abs() > eps
                            || (q - p).cross(z).magnitude() > eps
                            || (hp.min(hq) - lo).abs() > eps
                            || (hp.max(hq) - hi).abs() > eps
                        {
                            ogeom_bail!(
                                Construction,
                                "a cylindrical support's seam must run up the cylinder from rim to rim"
                            );
                        }
                        seams.push(e);
                    }
                    _ => break,
                }
            }
            // Walked end to end, the band runs round one rim and back round
            // the other, so the rims turn opposite ways about the axis.
            let connected =
                (0..ends.len()).all(|i| ends[i].1.distance(ends[(i + 1) % ends.len()].0) <= eps);
            if let [a, b] = seams.as_slice()
                && edges.len() == 4
                && connected
                && rims[0] * rims[1] < 0.0
                && a.is_same(b)
                && a.orientation() != b.orientation()
            {
                return Ok(());
            }
        }
        _ => {}
    }
    ogeom_bail!(
        Construction,
        "cannot certify that the spine stays inside this trimmed support face"
    )
}

/// Whether every point lies within `eps` of a simple counterclockwise
/// polygon P, through a convex region S inside it.
///
/// G is the convex hull of the points, each moved by twice `eps` either
/// way along both axes; its vertices are some of those points, so a point
/// to the left of every directed side of G winds round it and lies in it.
/// The lines L are G's sides and the cut sides; S is the part of G at
/// least `m + r` inside every line of L. Every side of P misses S:
/// - a cut side lies on a line of L, with S strictly inside it;
/// - a side across G has G strictly to one side of its line;
/// - a skipped side has both ends less than `m + r` inside some line of
///   L, so the whole side does too, and S stands past it.
///
/// S is convex, so it lies wholly inside P or wholly outside, and one
/// point of S tested inside P puts all of it in P. A curve whose control
/// points each lie within `eps` of S holds its hull there too, since that
/// neighbourhood is convex.
///
/// The order of the sides only decides which are skipped: first those
/// every point clears to within `eps`, then the rest. A side that the
/// lines so far stand past is skipped, so a spine along one edge into a
/// reflex corner, cut by that edge, never meets the other edge's line.
/// Padding each half-plane instead would let a point past a sharp corner
/// by about `eps` over the sine of its angle.
///
/// A point passes with a witness at least `m + r` inside every line of L,
/// as tested with a further `r` for roundoff, and nearer the point than
/// `eps` less that roundoff. The clipped polygon merely proposes
/// witnesses: its nearest point to the given one, pushed square off each
/// cut it does not clear. Where S is too thin or sharp for that, the
/// witness drifts away and the point is refused.
fn near_polygon(ring: &[Point2], points: &[Point2], eps: f64, extent: f64) -> OgeomResult<bool> {
    // Every coordinate is a difference from one pole, rounded once and
    // projected on unit axes: a few ulps of `extent` plus G's reach. Each
    // signed distance then rounds a handful of times on such coordinates,
    // so it errs by at most `r`.
    let r = 64.0 * f64::EPSILON * (extent + 4.0 * eps);
    // A side's end tested `m` inside a line of L may lie exactly on it:
    // `m` must exceed the roundoff of that test.
    let m = 2.0 * r;
    let side = |(a, b): (Point2, Point2), q: Point2| (b - a).cross(q - a) / (b - a).magnitude();
    let pad = 2.0 * eps;
    let mut grown: Vec<Point2> = points
        .iter()
        .flat_map(|w| {
            [(-pad, -pad), (pad, -pad), (pad, pad), (-pad, pad)]
                .map(|(dx, dy)| Point2::new(w.x + dx, w.y + dy))
        })
        .collect();
    let g = convex_hull(&mut grown);
    let lines = |poly: &[Point2]| -> Vec<(Point2, Point2)> {
        (0..poly.len())
            .map(|k| (poly[k], poly[(k + 1) % poly.len()]))
            .collect()
    };
    let hull_sides = lines(&g);
    // Each point should stand `2 eps` inside G, so that its witness within
    // `eps` of it clears G's sides; a hull that leaves out a moved point
    // is refused.
    if g.len() < 3
        || hull_sides
            .iter()
            .any(|&l| grown.iter().any(|&q| side(l, q) < -r))
    {
        return Ok(false);
    }
    let (harmless, rest): (Vec<_>, Vec<_>) = lines(ring)
        .into_iter()
        .partition(|&e| points.iter().all(|&w| side(e, w) >= -eps));
    let mut cuts: Vec<(Point2, Point2)> = Vec::new();
    for e in harmless.into_iter().chain(rest) {
        let across =
            grown.iter().all(|&q| side(e, q) > r) || grown.iter().all(|&q| side(e, q) < -r);
        let beyond = hull_sides
            .iter()
            .chain(&cuts)
            .any(|&l| side(l, e.0) < m && side(l, e.1) < m);
        if !beyond && !across {
            cuts.push(e);
        }
    }
    let need = m + 2.0 * r;
    let clearance = |q: Point2| {
        hull_sides
            .iter()
            .chain(&cuts)
            .map(|&e| side(e, q))
            .fold(f64::INFINITY, f64::min)
    };
    // S clipped out of G as a floating polygon, to propose witnesses.
    let mut clip = g.clone();
    for &(a, b) in &cuts {
        let inward = |q: Point2| (b - a).cross(q - a);
        let mut cut = Vec::with_capacity(clip.len() + 1);
        for (k, &p) in clip.iter().enumerate() {
            let q = clip[(k + 1) % clip.len()];
            let (sp, sq) = (inward(p), inward(q));
            if sp >= 0.0 {
                cut.push(p);
            }
            if (sp >= 0.0) != (sq >= 0.0) {
                cut.push(p + (q - p) * (sp / (sp - sq)));
            }
        }
        clip = cut;
    }
    if clip.len() < 3 {
        return Ok(false);
    }
    let nearest = |w: Point2| {
        let k = clip.len();
        let outside = (0..k).any(|i| (clip[(i + 1) % k] - clip[i]).cross(w - clip[i]) < 0.0);
        if !outside {
            return w;
        }
        let mut best = (f64::INFINITY, w);
        for i in 0..k {
            let (a, b) = (clip[i], clip[(i + 1) % k]);
            let ab = b - a;
            let s = if ab.dot(ab) > 0.0 {
                ((w - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let foot = a + ab * s;
            if (foot - w).magnitude() < best.0 {
                best = ((foot - w).magnitude(), foot);
            }
        }
        best.1
    };
    let mut inner = None;
    for &w in points {
        if clearance(w) > need {
            inner.get_or_insert(w);
            continue;
        }
        if 8.0 * r >= eps {
            ogeom_bail!(
                Construction,
                "the support face spans too far for a spine within confusion of its \
                 boundary to be certified at this precision"
            );
        }
        // Push the clip's nearest point off each cut it does not clear by
        // a further roundoff, along that cut's inward normal, a few rounds
        // for a corner; then test the witness itself.
        let mut witness = nearest(w);
        for _ in 0..4 {
            for &(a, b) in &cuts {
                let short = need + r - side((a, b), witness);
                if short > 0.0 {
                    let d = b - a;
                    witness += ogeom_math::Vector2::new(-d.y, d.x) * (short / d.magnitude());
                }
            }
        }
        if clearance(witness) <= need || (witness - w).magnitude() > eps - 2.0 * r {
            return Ok(false);
        }
        inner.get_or_insert(witness);
    }
    let Some(inner) = inner else {
        return Ok(false);
    };
    Ok(inside_ring(ring, inner, r))
}

/// The convex hull, counterclockwise and without collinear points:
/// monotone chains over the points sorted along x.
fn convex_hull(points: &mut [Point2]) -> Vec<Point2> {
    points.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    let turn = |o: Point2, a: Point2, b: Point2| (a - o).cross(b - o);
    let mut hull: Vec<Point2> = Vec::with_capacity(points.len() + 1);
    for pass in 0..2 {
        let start = hull.len();
        let order: Vec<Point2> = if pass == 0 {
            points.to_vec()
        } else {
            points.iter().rev().copied().collect()
        };
        for q in order {
            while hull.len() >= start + 2
                && turn(hull[hull.len() - 2], hull[hull.len() - 1], q) <= 0.0
            {
                hull.pop();
            }
            hull.push(q);
        }
        hull.pop();
    }
    hull
}

/// Even-odd parity of a ray to +x from a point farther than `r` from every
/// side, where roundoff cannot flip a crossing.
fn inside_ring(ring: &[Point2], q: Point2, r: f64) -> bool {
    let n = ring.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        let ab = b - a;
        let s = ((q - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
        if (a + ab * s - q).magnitude() <= r {
            return false;
        }
        if (a.y > q.y) != (b.y > q.y) && q.x < a.x + (q.y - a.y) * (b.x - a.x) / (b.y - a.y) {
            inside = !inside;
        }
    }
    inside
}

fn support(
    surface: &SurfaceGeometry,
    curve: &Curve,
    (lo, hi): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Guide> {
    // Only coincidence to modelling precision counts, never the (possibly
    // much larger) requested fitting distance. Hulls include the entire arc.
    let eps = tol.confusion();
    let inside = |x: f64, (a, b): (f64, f64)| x >= a - eps && x <= b + eps;
    let a = curve.point_at(lo, tol)?;
    let b = curve.point_at(hi, tol)?;
    match surface {
        SurfaceGeometry::Plane(p) => {
            let f = p.plane().frame();
            let (u, v) = p.domain();
            let contains = |pt: Point| {
                let d = pt - f.origin();
                d.dot(f.z().vector()).abs() <= eps
                    && inside(d.dot(f.x().vector()), u)
                    && inside(d.dot(f.y().vector()), v)
            };
            if curve
                .to_bspline_over((lo, hi), tol)?
                .control_points()
                .iter()
                .all(|w| contains(w.point()))
            {
                // A quarter turn from this binormal to the plane normal
                // cancels out of the relative motion.
                return Ok(Guide::Binormal(f.z().vector()));
            }
        }
        SurfaceGeometry::Cylinder(s) => {
            let cylinder = s.cylinder();
            let frame = cylinder.frame();
            let z = frame.z().vector();
            let height = |p: Point| (p - frame.origin()).dot(z);
            let window = s.domain().1;
            // A coaxial helix has affine height and constant radius. Include
            // the full possible axis drift in both inequalities.
            let coaxial = |f: Frame, r: f64, rise: f64| {
                let tilt = f.z().vector().cross(z).magnitude();
                let drift = tilt * (r + rise);
                let off = (f.origin() - frame.origin()).cross(z).magnitude();
                off + (r - cylinder.radius()).abs() + drift <= eps
                    && tilt <= tol.angular()
                    && inside(height(a).min(height(b)) - 2.0 * r * tilt, window)
                    && inside(height(a).max(height(b)) + 2.0 * r * tilt, window)
            };
            let on = match curve {
                Curve::Helix(h) if h.taper() == 0.0 => {
                    let (l, r) = h.domain();
                    coaxial(
                        *h.frame(),
                        h.radius(),
                        h.pitch().abs() * l.abs().max(r.abs()) / TAU,
                    )
                }
                Curve::Circle(c) => coaxial(c.circle().frame(), c.circle().radius(), 0.0),
                Curve::Line(_) => {
                    let along = b - a;
                    along.cross(z).magnitude() <= tol.angular() * along.magnitude()
                        && cylinder.distance_to(a) + along.cross(z).magnitude() <= eps
                        && inside(height(a), window)
                        && inside(height(b), window)
                }
                Curve::OnSurface(c) if c.surface() == surface => match c.pcurve() {
                    PlanarCurve::Line(_) => inside(height(a), window) && inside(height(b), window),
                    PlanarCurve::BSpline(p) => p
                        .control_points()
                        .iter()
                        .all(|w| inside(w.point().y, window)),
                    _ => false,
                },
                _ => false,
            };
            if on {
                // Use the spine's own coincident cylinder so the radial
                // derivative bound divides by its actual radius.
                return Ok(match curve {
                    Curve::Helix(h) => Guide::Radial(Cylinder::new(*h.frame(), h.radius(), tol)?),
                    Curve::Circle(c) => {
                        Guide::Radial(Cylinder::new(c.circle().frame(), c.circle().radius(), tol)?)
                    }
                    Curve::Line(_) => Guide::Transport,
                    _ => Guide::Radial(cylinder),
                });
            }
        }
        _ => ogeom_bail!(
            Construction,
            "a certified support surface must be a plane or cylinder"
        ),
    }
    ogeom_bail!(
        Construction,
        "the spine leaves the support surface or its domain"
    )
}
