//! Canonical recognition: deciding that a set of points *is* a plane, a
//! cylinder, a cone, a sphere or a torus, not that it resembles one.
//!
//! The input is samples with normals; the output is the canonical surface
//! and the worst deviation actually measured, or nothing. A fit is easy;
//! the decision is the product, and a wrong yes gives a solid that measures
//! nearly right with the wrong surface under every later operation. So
//! every candidate is verified against all the samples at the caller's
//! stated tolerance, and the reported deviation is the certificate.
//!
//! The first estimates are closed forms. A plane is the point covariance's
//! smallest direction, and a sphere linear least squares through the
//! `|c|² − r²` substitution. A cylinder, a cone and a torus are surfaces of
//! revolution, every normal line of which meets the axis: the axis is the
//! line that best meets them all, found linearly in Plücker coordinates and
//! reweighted against the few samples off the surface, and the kind's
//! profile (a line, a slanted line) is then fitted in the plane through
//! it. A torus's tube radius is read from how fast its normals turn, and its
//! spine as the circle the samples land on when shifted back along their
//! normals by that radius. Normals estimated from a mesh's facets are only
//! good to a fraction of the facet angle, so each estimate is refined by
//! least squares on the samples' own distances to the surface, which is
//! what the verification measures.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_math::{Axis, Cone, Cylinder, Direction, Frame, Plane, Point, Sphere, Torus, Vector};

/// A canonical surface a set of samples was recognized as.
#[derive(Debug, Clone, PartialEq)]
pub enum Canonical {
    /// A plane.
    Plane(Plane),
    /// A cylinder.
    Cylinder(Cylinder),
    /// A cone.
    Cone(Cone),
    /// A sphere.
    Sphere(Sphere),
    /// A torus.
    Torus(Torus),
    /// A surface fitted to a region none of the others fits: a profile
    /// swept round an axis or along a direction (a surface of revolution or
    /// an extrusion), or a B-spline patch.
    Swept(Box<SweptShape>),
}

/// A fitted surface, with the tolerances its distances are measured at.
#[derive(Debug, Clone, PartialEq)]
pub struct SweptShape {
    /// The surface: a [`ogeom_geom::SurfaceGeometry::Revolution`], an
    /// [`ogeom_geom::SurfaceGeometry::Extrusion`] or a
    /// [`ogeom_geom::SurfaceGeometry::BSpline`].
    pub surface: ogeom_geom::SurfaceGeometry,
    /// The tolerances a point's foot on it is found to.
    pub tol: Tolerances,
    /// The profile sampled evenly in its parameter, where a foot is first
    /// sought.
    profile: Vec<(f64, Point)>,
    /// A patch sampled on an even grid of its parameters, where a foot is
    /// first sought.
    grid: Vec<((f64, f64), Point)>,
    /// The grid's samples in square blocks: each block's centre, the
    /// radius of the ball about it holding its samples, and their indices.
    /// A block whose ball is farther from a point than the samples already
    /// found is passed over whole.
    blocks: Vec<(Point, f64, Vec<usize>)>,
}

/// How many samples a swept shape's profile is held at.
const PROFILE_SAMPLES: usize = 256;

/// How many samples a patch's grid holds along each direction, at the
/// middles of as many equal cells.
const GRID_SAMPLES: usize = 40;

/// How many of a patch's nearest grid samples a foot is sought from.
const GRID_SEEDS: usize = 3;

/// How many samples a block of a patch's grid spans along each direction.
const GRID_BLOCK: usize = 5;

impl SweptShape {
    /// A swept shape on `surface`: a sweep's profile sampled, or a patch
    /// sampled on a grid.
    #[must_use]
    pub fn new(surface: ogeom_geom::SurfaceGeometry, tol: Tolerances) -> Self {
        use ogeom_geom::{Curve3d as _, Surface as _, SurfaceGeometry as S};
        let curve = match &surface {
            S::Revolution(r) => Some(r.curve().clone()),
            S::Extrusion(e) => Some(e.curve().clone()),
            _ => None,
        };
        let profile = curve
            .map(|c| {
                let (lo, hi) = c.domain();
                (0..=PROFILE_SAMPLES)
                    .filter_map(|k| {
                        #[allow(clippy::cast_precision_loss, reason = "a sample index")]
                        let t = lo + (hi - lo) * (k as f64) / (PROFILE_SAMPLES as f64);
                        c.point_at(t, tol).ok().map(|p| (t, p))
                    })
                    .collect()
            })
            .unwrap_or_default();
        let grid = if matches!(surface, S::BSpline(_)) {
            let ((u0, u1), (v0, v1)) = surface.domain();
            #[allow(clippy::cast_precision_loss, reason = "a sample index")]
            let at = |k: usize, lo: f64, hi: f64| {
                lo + (hi - lo) * (k as f64 + 0.5) / (GRID_SAMPLES as f64)
            };
            (0..GRID_SAMPLES)
                .flat_map(|i| (0..GRID_SAMPLES).map(move |j| (i, j)))
                .filter_map(|(i, j)| {
                    let (u, v) = (at(i, u0, u1), at(j, v0, v1));
                    surface.point_at(u, v, tol).ok().map(|p| ((u, v), p))
                })
                .collect()
        } else {
            Vec::new()
        };
        let mut blocks = Vec::new();
        if grid.len() == GRID_SAMPLES * GRID_SAMPLES {
            for bi in (0..GRID_SAMPLES).step_by(GRID_BLOCK) {
                for bj in (0..GRID_SAMPLES).step_by(GRID_BLOCK) {
                    let members: Vec<usize> = (bi..bi + GRID_BLOCK)
                        .flat_map(|i| (bj..bj + GRID_BLOCK).map(move |j| i * GRID_SAMPLES + j))
                        .collect();
                    let mut sum = Vector::ZERO;
                    for &k in &members {
                        sum += grid[k].1.to_vector();
                    }
                    #[allow(clippy::cast_precision_loss, reason = "a block's sample count")]
                    let centre = Point::from_vector(sum / members.len() as f64);
                    let radius = members
                        .iter()
                        .map(|&k| grid[k].1.distance(centre))
                        .fold(0.0, f64::max);
                    blocks.push((centre, radius, members));
                }
            }
        }
        Self {
            surface,
            tol,
            profile,
            grid,
            blocks,
        }
    }

    /// The parameter and distance of `p`'s foot on the profile `curve`:
    /// the nearest sample, sought coarsely and then among its neighbours,
    /// then Newton's method on the squared distance held between the
    /// sample's own neighbours.
    fn on_profile(&self, curve: &ogeom_geom::Curve, p: Point) -> Option<(f64, f64)> {
        use ogeom_geom::Curve3d as _;
        // Every sixteenth sample, then the ones round the nearest of those.
        let near = |range: core::ops::Range<usize>, step: usize| {
            range.step_by(step).min_by(|&a, &b| {
                self.profile[a]
                    .1
                    .distance(p)
                    .total_cmp(&self.profile[b].1.distance(p))
            })
        };
        let coarse = near(0..self.profile.len(), 16)?;
        let i = near(
            coarse.saturating_sub(16)..(coarse + 17).min(self.profile.len()),
            1,
        )?;
        let lo = self.profile[i.saturating_sub(1)].0;
        let hi = self.profile[(i + 1).min(self.profile.len() - 1)].0;
        let mut t = self.profile[i].0;
        for _ in 0..12 {
            let d = curve.derivatives_at(t, 2, self.tol).ok()?;
            let (c, c1, c2) = (Point::from_vector(d[0]), d[1], d[2]);
            let w = c - p;
            let slope = w.dot(c1);
            let curvature = c1.dot(c1) + w.dot(c2);
            if curvature <= 0.0 {
                break;
            }
            let next = (t - slope / curvature).clamp(lo, hi);
            let moved = (next - t).abs();
            t = next;
            if moved <= self.tol.parametric() * (hi - lo).abs().max(1.0) * 1e-3 {
                break;
            }
        }
        Some((t, curve.point_at(t, self.tol).ok()?.distance(p)))
    }

    /// The foot of `p` on the surface: its parameters, the point there and
    /// the distance to it.
    #[must_use]
    pub fn foot(&self, p: Point) -> Option<ogeom_algo::measure::SurfaceProjection> {
        use ogeom_geom::{Curve3d as _, Surface as _, SurfaceGeometry as S};
        match &self.surface {
            // The nearest point of a revolution lies in the point's own
            // half-plane through the axis: the point turned back into the
            // profile's, then its foot on the profile.
            S::Revolution(r) => {
                let axis = r.axis();
                let a = axis.direction.vector();
                let radial = |q: Point| {
                    let w = q - axis.location;
                    w - a * w.dot(a)
                };
                let (lo, _) = r.curve().domain();
                let reference = radial(r.curve().point_at(lo, self.tol).ok()?);
                let own = radial(p);
                let mut u = reference.cross(own).dot(a).atan2(reference.dot(own));
                if u < 0.0 {
                    u += core::f64::consts::TAU;
                }
                let back = ogeom_math::Transform::rotation(axis, -u).apply(p);
                let (v, distance) = self.on_profile(r.curve(), back)?;
                let point = self.surface.point_at(u, v, self.tol).ok()?;
                Some(ogeom_algo::measure::SurfaceProjection {
                    parameters: (u, v),
                    point,
                    distance,
                })
            }
            // An extrusion's nearest point is on the point's shadow's foot,
            // as far along the direction as the point.
            S::Extrusion(e) => {
                let d = e.direction().vector();
                let (lo, _) = e.curve().domain();
                let base = e.curve().point_at(lo, self.tol).ok()?;
                let v = (p - base).dot(d);
                let shadow = p - d * v;
                let (u, _) = self.on_profile(e.curve(), shadow)?;
                let point = e.curve().point_at(u, self.tol).ok()? + d * v;
                Some(ogeom_algo::measure::SurfaceProjection {
                    parameters: (u, v),
                    point,
                    distance: point.distance(p),
                })
            }
            // A patch's nearest point is sought from the nearest of its
            // grid's samples.
            // A patch's nearest point is sought from the few nearest of its
            // grid's samples, each refined and the nearest foot kept: a
            // patch that turns back on itself can bring a sample of another
            // stretch of it nearer than those of the stretch under the point.
            S::BSpline(_) if !self.grid.is_empty() => {
                let mut nearest = [(f64::INFINITY, (0.0, 0.0)); GRID_SEEDS];
                let mut near_blocks: Vec<(f64, usize)> = self
                    .blocks
                    .iter()
                    .enumerate()
                    .map(|(b, (centre, radius, _))| {
                        ((p.distance(*centre) - radius).max(0.0).powi(2), b)
                    })
                    .collect();
                near_blocks.sort_by(|a, b| a.0.total_cmp(&b.0));
                for (bound, b) in near_blocks {
                    if bound > nearest[GRID_SEEDS - 1].0 {
                        break;
                    }
                    for &k in &self.blocks[b].2 {
                        let (at, q) = self.grid[k];
                        let d = q.square_distance(p);
                        if d < nearest[GRID_SEEDS - 1].0 {
                            nearest[GRID_SEEDS - 1] = (d, at);
                            nearest.sort_by(|a, b| a.0.total_cmp(&b.0));
                        }
                    }
                }
                nearest
                    .iter()
                    .filter(|(d, _)| d.is_finite())
                    .filter_map(|(_, start)| {
                        ogeom_algo::measure::project_on_surface_from(
                            &self.surface,
                            p,
                            *start,
                            self.tol,
                        )
                        .ok()
                    })
                    .min_by(|a, b| a.distance.total_cmp(&b.distance))
            }
            other => ogeom_algo::measure::project_on_surface(other, p, 24, self.tol).ok(),
        }
    }
}

impl Canonical {
    /// Whether distances to the surface are resolved to `distance`: a
    /// sphere fitted to a nearly flat patch can have its centre so far off
    /// that the distance to it, taken from points near the patch, rounds
    /// by more than the distance, and every point of the patch and well
    /// beyond it then measures as on it.
    pub(crate) fn resolves(&self, distance: f64) -> bool {
        let far = |frame: ogeom_math::Frame| frame.origin().to_vector().magnitude();
        let reach = match self {
            Self::Plane(_) | Self::Swept(_) => return true,
            Self::Cylinder(c) => far(c.frame()) + c.radius(),
            Self::Cone(c) => far(c.frame()) + c.reference_radius(),
            Self::Sphere(s) => s.centre().to_vector().magnitude() + s.radius(),
            Self::Torus(t) => far(t.frame()) + t.major_radius() + t.minor_radius(),
        };
        reach * 16.0 * f64::EPSILON <= distance
    }

    /// The distance from `p` to the surface.
    #[must_use]
    pub fn distance_to(&self, p: Point) -> f64 {
        match self {
            Self::Plane(plane) => plane.signed_distance_to(p).abs(),
            Self::Cylinder(c) => c.distance_to(p),
            Self::Cone(c) => c.distance_to(p),
            Self::Sphere(s) => (p.distance(s.centre()) - s.radius()).abs(),
            Self::Torus(t) => t.distance_to(p),
            Self::Swept(s) => s.foot(p).map_or(f64::INFINITY, |f| f.distance),
        }
    }

    /// The distance from `p` to the surface, positive on the side its
    /// radius grows toward (outside a cylinder, sphere or torus, off the
    /// axis of a cone) and along a plane's normal. Near the surface it
    /// grows as the distance does, which is what a solve onto the surface
    /// asks of it; a cone's is taken to its nearer nappe.
    #[must_use]
    pub fn signed_distance_to(&self, p: Point) -> f64 {
        let radial = |frame: ogeom_math::Frame| {
            let w = p - frame.origin();
            let h = w.dot(frame.z().vector());
            ((w - frame.z().vector() * h).magnitude(), h)
        };
        match self {
            Self::Plane(plane) => plane.signed_distance_to(p),
            Self::Cylinder(c) => radial(c.frame()).0 - c.radius(),
            Self::Cone(c) => {
                let (r, h) = radial(c.frame());
                let (sin, cos) = c.half_angle().sin_cos();
                // In the half-plane through the axis the nappe is the line
                // through (reference radius, 0) at the half angle.
                (r - c.reference_radius()).mul_add(cos, -(h * sin))
            }
            Self::Sphere(s) => p.distance(s.centre()) - s.radius(),
            Self::Torus(t) => {
                let (r, h) = radial(t.frame());
                (r - t.major_radius()).hypot(h) - t.minor_radius()
            }
            Self::Swept(s) => {
                use ogeom_geom::Surface as _;
                let Some(foot) = s.foot(p) else {
                    return f64::INFINITY;
                };
                let (u, v) = foot.parameters;
                match s.surface.normal_at(u, v, s.tol) {
                    Ok(n) if (p - foot.point).dot(n.vector()) < 0.0 => -foot.distance,
                    _ => foot.distance,
                }
            }
        }
    }
}

/// A recognition with its certificate.
#[derive(Debug, Clone, PartialEq)]
pub struct Recognized {
    /// What the samples are.
    pub surface: Canonical,
    /// The worst distance from any sample to it: measured, not promised.
    pub deviation: f64,
}

/// Recognize a canonical surface from samples with unit normals.
///
/// A plane is tried first; otherwise every curved kind is fitted, and the
/// closest whose *measured* worst deviation meets `tolerance` is taken, a
/// simpler kind winning a tie. `None` says the samples are free-form at
/// that tolerance, which is an answer, not a failure. Each kind has its own
/// sample floor, below which the fit is underdetermined and verification
/// would rubber-stamp whatever the algebra produced.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// fewer than three samples arrive, the normals do not match the points,
/// or the tolerance is not a positive distance.
pub fn recognize_points(
    points: &[Point],
    normals: &[Vector],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Recognized>> {
    if points.len() < 3 || points.len() != normals.len() {
        ogeom_bail!(
            Construction,
            "recognition needs at least three samples with matching normals"
        );
    }
    if !tolerance.is_finite() || tolerance <= 0.0 {
        ogeom_bail!(Construction, "a tolerance of {tolerance} is not a distance");
    }
    if let Some(plane) = fit_plane(points, tol) {
        let deviation = worst_deviation(&plane, points);
        if deviation <= tolerance {
            return Ok(Some(Recognized {
                surface: plane,
                deviation,
            }));
        }
    }
    Ok(recognize_curved(points, normals, &[], tolerance, tol))
}

/// Whether the samples lie within `tolerance` of one plane.
#[doc(hidden)]
pub fn is_flat(points: &[Point], tolerance: f64, tol: Tolerances) -> bool {
    fit_plane(points, tol).is_some_and(|plane| worst_deviation(&plane, points) <= tolerance)
}

/// As [`recognize_points`], among the curved kinds only.
///
/// `chords` are straight segments between samples (a mesh's edges),
/// which break ties among fits: samples on two equal coaxial circles lie
/// as exactly on a sphere as on a cylinder, but the cylinder's rulings run
/// between them and the mesh draws those as edges on the surface, midpoint
/// and all, where no chord of a sphere lies on it.
#[doc(hidden)]
pub fn recognize_curved(
    points: &[Point],
    normals: &[Vector],
    chords: &[(Point, Point)],
    tolerance: f64,
    tol: Tolerances,
) -> Option<Recognized> {
    choose(
        &curved_fits(points, normals, tolerance, tol),
        chords,
        tolerance,
    )
}

/// The fewest samples a torus is fitted to: its seven parameters and half
/// as many again, the most any kind asks.
#[doc(hidden)]
pub const TORUS_SAMPLES: usize = 11;

/// Every curved kind fitted and refined, with its worst deviation over all
/// the samples. Fitted on an even subsample of a large set and verified on
/// all of it: the fit's cost grows with every point, the certificate's
/// only by a distance each.
fn curved_fits(
    points: &[Point],
    normals: &[Vector],
    hopeless: f64,
    tol: Tolerances,
) -> Vec<Recognized> {
    const FIT_SAMPLES: usize = 1500;
    let stride = points.len().div_ceil(FIT_SAMPLES).max(1);
    let (sub_points, sub_normals): (Vec<Point>, Vec<Vector>) = points
        .iter()
        .zip(normals)
        .step_by(stride)
        .map(|(p, n)| (*p, *n))
        .unzip();
    let n = points.len();
    type Fit = fn(&[Point], &[Vector], Tolerances) -> Option<Canonical>;
    // Each kind is fitted only to more samples than it has parameters, by
    // half as many again: a torus's seven fit eight points on a sphere and
    // a cylinder's end together exactly, and says nothing by it.
    let attempts: [(usize, Fit); 4] = [
        (6, |p, _, tol| fit_sphere(p, tol)),
        (8, fit_cylinder),
        (9, fit_cone),
        (TORUS_SAMPLES, fit_torus),
    ];
    let mut fits = Vec::with_capacity(4);
    for (floor, fit) in attempts {
        if n < floor {
            continue;
        }
        let Some(seed) = fit(&sub_points, &sub_normals, tol) else {
            continue;
        };
        let refined = refine(seed.clone(), &sub_points, hopeless, tol).unwrap_or(seed);
        let deviation = worst_deviation(&refined, points);
        fits.push(Recognized {
            surface: refined,
            deviation,
        });
    }
    // A torus far larger than the samples' span is a cylinder there: about
    // its axis where its tube's radius dwarfs the span, along its tube
    // where its major radius does. The cylinder fit can miss such a strip
    // (a few rows of samples tell its axis poorly), and the torus would
    // stand in for it. Where the torus fits, the cylinder it points to is
    // fitted too, and kept where it ties the torus.
    let degenerate: Vec<Recognized> = fits
        .iter()
        .filter_map(|f| {
            let Canonical::Torus(t) = &f.surface else {
                return None;
            };
            if f.deviation > hopeless {
                return None;
            }
            let seed = cylinder_in_torus(t, &sub_points, tol)?;
            let refined = refine(seed.clone(), &sub_points, hopeless, tol).unwrap_or(seed);
            let deviation = worst_deviation(&refined, points);
            (deviation <= tie(f.deviation, hopeless)).then_some(Recognized {
                surface: refined,
                deviation,
            })
        })
        .collect();
    for found in degenerate {
        match fits
            .iter_mut()
            .find(|f| matches!(f.surface, Canonical::Cylinder(_)))
        {
            Some(cylinder) if cylinder.deviation <= found.deviation => {}
            Some(cylinder) => *cylinder = found,
            None => fits.push(found),
        }
    }
    // Samples on a band's two rims fit a whole family of spheres and tori,
    // each as closely as the cone the band's rungs draw: the round fits say
    // nothing the mesh does, and give way to the ruled one.
    if let Some(band) = two_row_band(&fits, points, hopeless, tol) {
        fits.retain(|f| !matches!(f.surface, Canonical::Sphere(_) | Canonical::Torus(_)));
        fits.push(band);
    }
    fits
}

/// How far a fit may miss the samples and still tie the best one, missing
/// them by `best`: twice that, or a thousandth of the tolerance.
fn tie(best: f64, tolerance: f64) -> f64 {
    (2.0 * best).max(tolerance * 1e-3)
}

/// The cylinder a torus far larger than the samples' span stands in for,
/// where one of its radii is ten times the span or more: about its axis
/// through the samples' mean distance from it where the tube's radius is,
/// along the tube's spine at the samples' mean angle where the major
/// radius is.
fn cylinder_in_torus(torus: &Torus, points: &[Point], tol: Tolerances) -> Option<Canonical> {
    let first = *points.first()?;
    let span = points
        .iter()
        .map(|p| p.distance(first))
        .fold(0.0_f64, f64::max);
    if span <= tol.confusion() {
        return None;
    }
    let frame = torus.frame();
    let (o, z) = (frame.origin(), frame.z().vector());
    #[allow(
        clippy::cast_precision_loss,
        reason = "sample counts are far below 2^52"
    )]
    let count = points.len() as f64;
    if torus.minor_radius() >= span * 10.0 {
        let radius = points
            .iter()
            .map(|p| {
                let r = *p - o;
                (r - z * r.dot(z)).magnitude()
            })
            .sum::<f64>()
            / count;
        return Some(Canonical::Cylinder(Cylinder::new(frame, radius, tol).ok()?));
    }
    if torus.major_radius() >= span * 10.0 {
        let (x, y) = (frame.x().vector(), frame.y().vector());
        let (s, c) = points.iter().fold((0.0, 0.0), |(s, c), p| {
            let r = *p - o;
            let a = r.dot(y).atan2(r.dot(x));
            (s + a.sin(), c + a.cos())
        });
        let angle = s.atan2(c);
        let radial = x * angle.cos() + y * angle.sin();
        let spine = o + radial * torus.major_radius();
        let along = Direction::new(z.cross(radial), tol).ok()?;
        return Some(Canonical::Cylinder(
            Cylinder::new(Frame::about(spine, along), torus.minor_radius(), tol).ok()?,
        ));
    }
    None
}

/// The fit to take among those within the tolerance: the closest (a
/// small patch of a torus may sit within the tolerance of a sphere too,
/// and the sphere would not extrapolate) unless a simpler kind ties it,
/// within twice the best or at the noise floor of a thousandth of the
/// tolerance, since a torus can mimic a cylinder as closely as it likes.
///
/// Before either, the fit that lays the most of the chords' midpoints on
/// itself: a mesh's edges along a surface's rulings are on the surface.
/// The chords favour a ruled fit over a round one the samples cannot tell
/// it from, and never the other way: a sphere or a torus the samples tell
/// from a closer fit takes no part. A sphere of a radius far beyond the
/// samples' span, through a strip of chord facets across a narrow round,
/// lays the facets' cross chords on itself as their plane does, and misses
/// the samples by orders more than the round's own cylinder.
fn choose(fits: &[Recognized], chords: &[(Point, Point)], tolerance: f64) -> Option<Recognized> {
    let tie = |best: f64| tie(best, tolerance);
    let within: Vec<&Recognized> = fits
        .iter()
        .filter(|f| f.deviation <= tolerance && f.surface.resolves(tolerance))
        .collect();
    let closest = within
        .iter()
        .map(|f| f.deviation)
        .fold(f64::INFINITY, f64::min);
    let within: Vec<&Recognized> = within
        .into_iter()
        .filter(|f| {
            !matches!(f.surface, Canonical::Sphere(_) | Canonical::Torus(_))
                || f.deviation <= tie(closest)
        })
        .collect();
    let on = |f: &Recognized| {
        chords
            .iter()
            .filter(|(a, b)| {
                let mid = Point::from_vector((a.to_vector() + b.to_vector()) * 0.5);
                f.surface.distance_to(mid) <= tolerance
            })
            .count()
    };
    let most = within.iter().map(|f| on(f)).max()?;
    let within: Vec<&Recognized> = within.into_iter().filter(|f| on(f) == most).collect();
    let best = within
        .iter()
        .map(|f| f.deviation)
        .fold(f64::INFINITY, f64::min);
    // Among fits the samples cannot tell apart, the ruled kinds first: two
    // rows of samples fix a cylinder or a cone, and lie on a whole family
    // of spheres and tori besides. A round patch the samples do fix leaves
    // no ruled fit that close.
    let rank = |f: &Recognized| match f.surface {
        Canonical::Cylinder(_) => 0,
        Canonical::Cone(_) => 1,
        Canonical::Sphere(_) => 2,
        _ => 3,
    };
    let mut ranked = within;
    ranked.sort_by_key(|f| rank(f));
    ranked
        .into_iter()
        .find(|f| f.deviation <= tie(best))
        .cloned()
}

/// A curved surface through samples of which a few are not on it: fitted,
/// the tenth that miss the closest fit farthest dropped (a few corners
/// far off the surface pull a fit a long way, so a median cut would not
/// isolate them), and fitted again, until what is left fits within the
/// tolerance or too little is left. Returns the surface and which samples
/// it keeps, or, when nothing fits, how close the closest fit came.
#[doc(hidden)]
pub fn recognize_trimmed(
    points: &[Point],
    normals: &[Vector],
    chords: &[(Point, Point)],
    tolerance: f64,
    tol: Tolerances,
) -> Result<(Recognized, Vec<bool>), f64> {
    let mut keep = vec![true; points.len()];
    let mut closest = f64::INFINITY;
    for _ in 0..3 {
        let (kept_points, kept_normals): (Vec<Point>, Vec<Vector>) = points
            .iter()
            .zip(normals)
            .zip(&keep)
            .filter(|(_, k)| **k)
            .map(|((p, n), _)| (*p, *n))
            .unzip();
        if kept_points.len() < 8 {
            break;
        }
        let fits = curved_fits(&kept_points, &kept_normals, tolerance, tol);
        if let Some(found) = choose(&fits, chords, tolerance) {
            return Ok((found, keep));
        }
        let Some(candidate) = fits
            .iter()
            .min_by(|a, b| a.deviation.total_cmp(&b.deviation))
        else {
            break;
        };
        closest = closest.min(candidate.deviation);
        let mut misses: Vec<f64> = kept_points
            .iter()
            .map(|p| candidate.surface.distance_to(*p))
            .collect();
        misses.sort_by(f64::total_cmp);
        // Trimming drops a few samples off a surface the rest are on; when
        // the typical sample misses too, the rest are on no surface.
        if misses[misses.len() / 2] > tolerance * 10.0 {
            break;
        }
        let bound = misses[misses.len() * 9 / 10].max(tolerance);
        let before = keep.iter().filter(|k| **k).count();
        for (k, p) in keep.iter_mut().zip(points) {
            *k = *k && candidate.surface.distance_to(*p) <= bound;
        }
        if keep.iter().filter(|k| **k).count() == before {
            break;
        }
    }
    Err(closest)
}

/// The ruled surface of a band whose samples lie on two rows: a sphere's
/// or a torus's profile is a circle, fixed only by three rows, and two rows
/// (the rims of a band one triangle high) lie on a whole family of both.
/// The torus fit passes through both rims, and its tube angle sorts the
/// samples onto them; each rim's circle then gives the axis, square to
/// its plane through its centre, and the cone or cylinder about that axis
/// through the samples is the band. A few stray samples beyond the rows (a
/// corner of the next facet taken in) are left for trimming to drop.
/// `None` where no torus fits or the samples stand on more than two rows.
fn two_row_band(
    fits: &[Recognized],
    points: &[Point],
    hopeless: f64,
    tol: Tolerances,
) -> Option<Recognized> {
    let round = fits.iter().any(|f| {
        matches!(f.surface, Canonical::Sphere(_) | Canonical::Torus(_)) && f.deviation <= hopeless
    });
    if !round {
        return None;
    }
    let rows = match fits.iter().find_map(|f| match f.surface {
        Canonical::Torus(t) if f.deviation <= hopeless => Some(t),
        _ => None,
    }) {
        Some(torus) => rows_by_tube(&torus, points, hopeless)?,
        None => rows_by_planes(points, hopeless)?,
    };
    let stray = points.len() - rows[0].len() - rows[1].len();
    if stray >= 3_usize.max(points.len() / 10) {
        return None;
    }
    let rim = |row: &[usize]| -> Option<(Point, Direction)> {
        if row.len() < 3 {
            return None;
        }
        let at: Vec<Point> = row.iter().map(|&i| points[i]).collect();
        let (centre, normal, _, _) = circle_through(&at, tol)?;
        Some((centre, normal))
    };
    let (centre, a) = rim(&rows[0])?;
    let (_, b) = rim(&rows[1])?;
    let b = if a.vector().dot(b.vector()) < 0.0 {
        -b
    } else {
        b
    };
    let axis = Direction::new(a.vector() + b.vector(), tol).ok()?;
    let on_rows: Vec<Point> = rows[..2].iter().flatten().map(|&i| points[i]).collect();
    let seed = ruled_about(&on_rows, centre, axis, hopeless, tol)?;
    let band = refine(seed.clone(), &on_rows, hopeless, tol).unwrap_or(seed);
    let deviation = worst_deviation(&band, points);
    Some(Recognized {
        surface: band,
        deviation,
    })
}

/// The samples' two largest rows by a torus's tube angle, the largest
/// first.
fn rows_by_tube(torus: &Torus, points: &[Point], hopeless: f64) -> Option<[Vec<usize>; 2]> {
    let frame = torus.frame();
    let (z, x, y) = (frame.z().vector(), frame.x().vector(), frame.y().vector());
    let mut angles: Vec<(f64, usize)> = points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let d = *p - frame.origin();
            let radial = d.dot(x).hypot(d.dot(y)) - torus.major_radius();
            (d.dot(z).atan2(radial), i)
        })
        .collect();
    angles.sort_by(|a, b| a.0.total_cmp(&b.0));
    let gap = hopeless * 10.0 / torus.minor_radius();
    let mut rows: Vec<Vec<usize>> = vec![vec![angles.first()?.1]];
    for w in angles.windows(2) {
        if w[1].0 - w[0].0 > gap {
            rows.push(vec![w[1].1]);
        } else if let Some(last) = rows.last_mut() {
            last.push(w[1].1);
        }
    }
    rows.sort_by_key(|r| core::cmp::Reverse(r.len()));
    if rows.len() < 2 {
        return None;
    }
    let second = rows.swap_remove(1);
    let first = rows.swap_remove(0);
    Some([first, second])
}

/// The samples' two largest rows as the two parallel planes holding the
/// most of them: a sphere through a band's rims has no axis of its own to
/// sort by, but each rim is a circle, and a circle lies in a plane. Planes
/// through triples of samples: every triple of a small sample, and of a
/// larger one a fixed spread of triples, a quarter of which fall on one
/// rim and give its plane.
fn rows_by_planes(points: &[Point], hopeless: f64) -> Option<[Vec<usize>; 2]> {
    const EVERY: usize = 24;
    const TRIES: usize = 400;
    let n = points.len();
    if n < 6 {
        return None;
    }
    let triples: Vec<(usize, usize, usize)> = if n <= EVERY {
        (0..n)
            .flat_map(|i| (i + 1..n).flat_map(move |j| (j + 1..n).map(move |k| (i, j, k))))
            .collect()
    } else {
        // A fixed sequence, so the same samples always give the same rows.
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_possible_truncation)]
            let at = (state >> 33) as usize % n;
            at
        };
        (0..TRIES).map(|_| (next(), next(), next())).collect()
    };
    let within = |normal: Vector, at: Point, skip: &[usize]| -> Vec<usize> {
        (0..n)
            .filter(|i| !skip.contains(i) && (points[*i] - at).dot(normal).abs() <= hopeless)
            .collect()
    };
    let mut best: Option<(Vec<usize>, Vector)> = None;
    for (i, j, k) in triples {
        let normal = (points[j] - points[i]).cross(points[k] - points[i]);
        let m = normal.magnitude();
        if m <= f64::MIN_POSITIVE {
            continue;
        }
        let normal = normal / m;
        let row = within(normal, points[i], &[]);
        if best.as_ref().is_none_or(|(held, _)| row.len() > held.len()) {
            best = Some((row, normal));
        }
    }
    let (first, normal) = best?;
    // The other rim: the plane parallel to the first through the most of
    // the rest.
    let second = (0..n)
        .filter(|i| !first.contains(i))
        .map(|i| within(normal, points[i], &first))
        .max_by_key(Vec::len)?;
    (first.len() >= 3 && second.len() >= 3).then_some([first, second])
}

/// The worst distance from any sample to the candidate.
#[doc(hidden)]
pub fn worst_deviation(candidate: &Canonical, points: &[Point]) -> f64 {
    points
        .iter()
        .map(|p| candidate.distance_to(*p))
        .fold(0.0, f64::max)
}

pub(crate) fn centroid(points: &[Point]) -> Vector {
    let mut sum = Vector::ZERO;
    for p in points {
        sum += p.to_vector();
    }
    #[allow(
        clippy::cast_precision_loss,
        reason = "sample counts are far below 2^52"
    )]
    let n = points.len() as f64;
    sum / n
}

/// The eigenvector of a 3×3 symmetric matrix for its smallest eigenvalue.
pub(crate) fn smallest_direction(m: nalgebra::Matrix3<f64>) -> Vector {
    let eigen = nalgebra::SymmetricEigen::new(m);
    let mut best = 0;
    for i in 1..3 {
        if eigen.eigenvalues[i] < eigen.eigenvalues[best] {
            best = i;
        }
    }
    let v = eigen.eigenvectors.column(best);
    Vector::new(v[0], v[1], v[2])
}

pub(crate) fn covariance(vectors: impl Iterator<Item = Vector>) -> nalgebra::Matrix3<f64> {
    let mut m = nalgebra::Matrix3::zeros();
    for v in vectors {
        let n = nalgebra::Vector3::new(v.x, v.y, v.z);
        m += n * n.transpose();
    }
    m
}

fn fit_plane(points: &[Point], tol: Tolerances) -> Option<Canonical> {
    let c = centroid(points);
    let m = covariance(points.iter().map(|p| p.to_vector() - c));
    let normal = Direction::new(smallest_direction(m), tol).ok()?;
    Some(Canonical::Plane(Plane::new(Frame::about(
        Point::from_vector(c),
        normal,
    ))))
}

#[doc(hidden)]
pub fn fit_sphere(points: &[Point], tol: Tolerances) -> Option<Canonical> {
    // |p|² − 2p·c + Q = 0 with Q = |c|² − r²: linear in (c, Q). Taken
    // about a point of the samples: the fit is the same about any point,
    // and about a far one the squares are huge and cancel to rounding.
    let reference = *points.first()?;
    let mut a = nalgebra::Matrix4::zeros();
    let mut b = nalgebra::Vector4::zeros();
    for p in points {
        let p = *p - reference;
        let row = nalgebra::Vector4::new(-2.0 * p.x, -2.0 * p.y, -2.0 * p.z, 1.0);
        let rhs = -p.dot(p);
        a += row * row.transpose();
        b += row * rhs;
    }
    let solved = a.lu().solve(&b)?;
    let offset = Vector::new(solved[0], solved[1], solved[2]);
    let centre = reference + offset;
    let r2 = offset.dot(offset) - solved[3];
    if r2 <= tol.confusion() {
        return None;
    }
    Some(Canonical::Sphere(
        Sphere::centred(centre, r2.sqrt(), tol).ok()?,
    ))
}

/// The axis of a surface of revolution, from its normals: every normal
/// line of such a surface lies in a plane through the axis, so meets it.
/// In Plücker coordinates a line `(d, m)` meets the normal line `(n, p×n)`
/// exactly when `d·(p×n) + m·n = 0`, which is linear; the axis is the
/// least-squares null vector of those conditions, put back on the Klein
/// quadric. A sphere's normals all meet at one point and determine no
/// axis, which the fits after this one catch.
#[doc(hidden)]
pub fn revolution_axis(
    points: &[Point],
    normals: &[Vector],
    tol: Tolerances,
) -> Option<(Point, Direction)> {
    // Reweighted: a few samples off the surface (a flat face's corner met
    // along a tangent line) have normal lines far from the axis, and in
    // plain least squares those few decide it. Each round weighs a line by
    // how far it passes from the last round's axis, relative to the
    // typical miss.
    let mut weights = vec![1.0; points.len()];
    let mut axis = None;
    for _ in 0..8 {
        let found = weighted_axis(points, normals, &weights, tol)?;
        let (through, direction) = found;
        axis = Some(found);
        let a = direction.vector();
        let misses: Vec<f64> = points
            .iter()
            .zip(normals)
            .map(|(p, n)| {
                let w = *p - through;
                let across = a.cross(*n);
                let m = across.magnitude();
                if m > 1e-9 {
                    w.dot(across).abs() / m
                } else {
                    w.cross(a).magnitude()
                }
            })
            .collect();
        let mut sorted = misses.clone();
        sorted.sort_by(f64::total_cmp);
        let typical = sorted[sorted.len() / 2].max(tol.confusion());
        for (w, miss) in weights.iter_mut().zip(&misses) {
            let r = miss / (2.0 * typical);
            *w = 1.0 / r.mul_add(r, 1.0);
        }
    }
    axis
}

fn weighted_axis(
    points: &[Point],
    normals: &[Vector],
    weights: &[f64],
    tol: Tolerances,
) -> Option<(Point, Direction)> {
    // Minimized with the direction held to unit length, not the whole
    // six-vector: a cylinder's normals are all perpendicular to its axis,
    // and the direction-free "line at infinity" meets every one of them.
    // For a fixed direction the best moment is linear in it, so the
    // moment is eliminated and the direction is the Schur complement's
    // smallest eigenvector.
    // Moments about a point of the samples: the fit is the same about any
    // point, and about a far one every moment is huge and the elimination
    // cancels them to rounding.
    let reference = *points.first()?;
    let mut dd = nalgebra::Matrix3::<f64>::zeros();
    let mut dm = nalgebra::Matrix3::<f64>::zeros();
    let mut mm = nalgebra::Matrix3::<f64>::zeros();
    for ((p, n), w) in points.iter().zip(normals).zip(weights) {
        let moment = (*p - reference).cross(*n);
        let a = nalgebra::Vector3::new(moment.x, moment.y, moment.z);
        let b = nalgebra::Vector3::new(n.x, n.y, n.z);
        dd += a * a.transpose() * *w;
        dm += a * b.transpose() * *w;
        mm += b * b.transpose() * *w;
    }
    let scale = mm.norm().max(f64::MIN_POSITIVE);
    let pinv = mm.pseudo_inverse(scale * 1e-9).ok()?;
    let schur = dd - dm * pinv * dm.transpose();
    let schur = (schur + schur.transpose()) * 0.5;
    let d = smallest_direction(schur);
    let dv = nalgebra::Vector3::new(d.x, d.y, d.z);
    let mv = -(pinv * dm.transpose() * dv);
    let moment = Vector::new(mv[0], mv[1], mv[2]);
    let length = d.magnitude();
    if length <= f64::MIN_POSITIVE {
        return None;
    }
    let d = d / length;
    let moment = (moment - d * d.dot(moment)) / length;
    let through = reference + d.cross(moment);
    Some((through, Direction::new(d, tol).ok()?))
}

/// Each point's height along the axis and distance from it: the profile
/// the surface of revolution sweeps.
fn profile(points: &[Point], through: Point, axis: Direction) -> Vec<(f64, f64)> {
    let a = axis.vector();
    points
        .iter()
        .map(|p| {
            let w = *p - through;
            let h = w.dot(a);
            ((w - a * h).magnitude(), h)
        })
        .collect()
}

/// The axis point at the samples' mean height, so the frame sits among
/// them rather than wherever the axis estimate happened to pass.
fn centred_on(points: &[Point], through: Point, axis: Direction) -> Point {
    let c = Point::from_vector(centroid(points));
    through + axis.vector() * (c - through).dot(axis.vector())
}

#[doc(hidden)]
pub fn fit_cylinder(points: &[Point], normals: &[Vector], tol: Tolerances) -> Option<Canonical> {
    let (through, axis) = revolution_axis(points, normals, tol)?;
    let rows = profile(points, through, axis);
    #[allow(
        clippy::cast_precision_loss,
        reason = "sample counts are far below 2^52"
    )]
    let radius = rows.iter().map(|(rho, _)| rho).sum::<f64>() / rows.len() as f64;
    Some(Canonical::Cylinder(
        Cylinder::new(
            Frame::about(centred_on(points, through, axis), axis),
            radius,
            tol,
        )
        .ok()?,
    ))
}

#[doc(hidden)]
pub fn fit_cone(points: &[Point], normals: &[Vector], tol: Tolerances) -> Option<Canonical> {
    let (through, axis) = revolution_axis(points, normals, tol)?;
    match ruled_about(points, through, axis, 0.0, tol)? {
        cone @ Canonical::Cone(_) => Some(cone),
        _ => None,
    }
}

/// The ruled surface of revolution about a known axis through the samples:
/// radius against height fitted as a line, a cone where it leans and a
/// cylinder where it does not, or where its lean changes the radius by no
/// more than `flat` over the samples' own height.
#[doc(hidden)]
pub fn ruled_about(
    points: &[Point],
    through: Point,
    axis: Direction,
    flat: f64,
    tol: Tolerances,
) -> Option<Canonical> {
    let origin = centred_on(points, through, axis);
    // Radius against height is a line: ρ = k·h + ρ₀.
    let (mut sh, mut shh, mut sr, mut shr, mut count) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (rho, h) in profile(points, origin, axis) {
        sh += h;
        shh += h * h;
        sr += rho;
        shr += h * rho;
        count += 1.0;
    }
    let det = f64::mul_add(count, shh, -(sh * sh));
    if det.abs() <= f64::MIN_POSITIVE {
        return None;
    }
    let k = f64::mul_add(count, shr, -(sh * sr)) / det;
    let rho0 = f64::mul_add(shh, sr, -(sh * shr)) / det;
    let heights: Vec<f64> = profile(points, origin, axis)
        .into_iter()
        .map(|(_, h)| h)
        .collect();
    let span = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        - heights.iter().copied().fold(f64::INFINITY, f64::min);
    if k.abs() <= tol.angular() || k.abs() * span <= flat {
        // No taper is a cylinder.
        let radius = sr / count;
        return Some(Canonical::Cylinder(
            Cylinder::new(Frame::about(origin, axis), radius, tol).ok()?,
        ));
    }
    // A negative taper is the same cone seen from its other end.
    let (axis, k) = if k < 0.0 { (-axis, -k) } else { (axis, k) };
    Some(Canonical::Cone(
        Cone::new(
            Frame::about(origin, axis),
            rho0.max(tol.confusion()),
            k.atan(),
            tol,
        )
        .ok()?,
    ))
}

/// A circle through points in space: its plane from their covariance, its
/// centre and radius from an algebraic fit in that plane, and the rms of
/// how far the points miss it.
pub(crate) fn circle_through(
    points: &[Point],
    tol: Tolerances,
) -> Option<(Point, Direction, f64, f64)> {
    let c = centroid(points);
    let normal = Direction::new(
        smallest_direction(covariance(points.iter().map(|p| p.to_vector() - c))),
        tol,
    )
    .ok()?;
    let a = normal.vector();
    let e1 = normal.any_perpendicular().vector();
    let e2 = a.cross(e1);
    let mut m = nalgebra::Matrix3::zeros();
    let mut b = nalgebra::Vector3::zeros();
    for p in points {
        let d = p.to_vector() - c;
        let (x, y) = (d.dot(e1), d.dot(e2));
        let row = nalgebra::Vector3::new(-2.0 * x, -2.0 * y, 1.0);
        let rhs = -x.mul_add(x, y * y);
        m += row * row.transpose();
        b += row * rhs;
    }
    let solved = m.lu().solve(&b)?;
    let r2 = solved[0].mul_add(solved[0], solved[1] * solved[1]) - solved[2];
    if r2 <= 0.0 {
        return None;
    }
    let radius = r2.sqrt();
    let centre = Point::from_vector(c + e1 * solved[0] + e2 * solved[1]);
    let mut miss = 0.0;
    for p in points {
        let d = *p - centre;
        let off = d.dot(a);
        let within = (d - a * off).magnitude() - radius;
        miss += off.mul_add(off, within * within);
    }
    #[allow(
        clippy::cast_precision_loss,
        reason = "sample counts are far below 2^52"
    )]
    let rms = (miss / points.len() as f64).sqrt();
    Some((centre, normal, radius, rms))
}

/// The circle the points trace in the half-plane through the axis (their
/// distance from it against their height along it from `base`): its
/// centre's distance and height, and its radius. A torus about the axis
/// is that circle swept round it.
#[doc(hidden)]
pub fn profile_circle(pts: &[Point], base: Point, axis: Axis) -> Option<(f64, f64, f64)> {
    let d = axis.direction.vector();
    let mut m = nalgebra::Matrix3::<f64>::zeros();
    let mut b = nalgebra::Vector3::<f64>::zeros();
    for p in pts {
        let w = *p - base;
        let h = w.dot(d);
        let rho = (w - d * h).magnitude();
        let row = nalgebra::Vector3::new(2.0 * rho, 2.0 * h, 1.0);
        m += row * row.transpose();
        b += row * rho.mul_add(rho, h * h);
    }
    let x = m.lu().solve(&b)?;
    let r2 = x[2] + x[0].mul_add(x[0], x[1] * x[1]);
    (r2 > 0.0).then(|| (x[0], x[1], r2.sqrt()))
}

#[doc(hidden)]
pub fn fit_torus(points: &[Point], normals: &[Vector], tol: Tolerances) -> Option<Canonical> {
    // Every normal line of a torus passes through its spine circle, a tube
    // radius from the surface: at the right radius the points shifted back
    // along their normals lie on one circle, whose plane gives the axis.
    // Searched log-spaced over both signs, since the normals may face
    // either way and the tube may be many times the patch's size.
    // The tube is the tighter of the torus's two curvatures, so its radius
    // is read from how fast the normals turn between samples: the largest
    // turn per unit distance, taken robustly as a high quantile over pairs.
    // The search then runs finely within a factor of two of it: the
    // spine's fit sharpens to a narrow valley at the true radius, which a
    // coarse sweep over every scale steps across.
    let stride = points.len().div_ceil(160).max(1);
    let picked: Vec<usize> = (0..points.len()).step_by(stride).collect();
    let mut turns: Vec<f64> = Vec::with_capacity(picked.len() * picked.len() / 2);
    for (a, &i) in picked.iter().enumerate() {
        for &j in &picked[a + 1..] {
            let gap = points[i].distance(points[j]);
            if gap > 0.0 {
                turns.push((normals[i] - normals[j]).magnitude() / gap);
            }
        }
    }
    if turns.is_empty() {
        return None;
    }
    turns.sort_by(f64::total_cmp);
    let sharpest = turns[turns.len() * 9 / 10];
    if sharpest <= 0.0 {
        return None;
    }
    let estimate = 1.0 / sharpest;
    let miss = |r: f64| -> Option<(Point, Direction, f64, f64)> {
        let shifted: Vec<Point> = points
            .iter()
            .zip(normals)
            .map(|(p, n)| *p - *n * r)
            .collect();
        circle_through(&shifted, tol)
    };
    // Only a spine wider than the tube makes a torus: shifted far enough,
    // the points crowd onto a small circle near the axis, which fits well
    // and describes nothing.
    let score = |r: f64| {
        miss(r)
            .filter(|m| m.2 > r.abs())
            .map_or(f64::INFINITY, |m| m.3)
    };
    let steps = 60_i32;
    let ratio = 4.0_f64.powf(1.0 / f64::from(steps));
    let mut best: Option<(f64, f64)> = None;
    for sign in [-1.0, 1.0] {
        for k in 0..=steps {
            let r = sign * estimate * 0.5 * ratio.powi(k);
            let rms = score(r);
            if rms.is_finite() && best.is_none_or(|(held, _)| rms < held) {
                best = Some((rms, r));
            }
        }
    }
    let (_, tube) = best?;
    let (mut lo, mut hi) = (tube / ratio, tube * ratio);
    if lo > hi {
        core::mem::swap(&mut lo, &mut hi);
    }
    for _ in 0..40 {
        let m1 = lo + (hi - lo) * 0.382;
        let m2 = lo + (hi - lo) * 0.618;
        if score(m1) < score(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let tube = f64::midpoint(lo, hi);
    let (centre, axis, major, _) = miss(tube)?;
    let minor = tube.abs();
    if minor <= tol.confusion() || minor >= major {
        return None;
    }
    Some(Canonical::Torus(
        Torus::new(Frame::about(centre, axis), major, minor, tol).ok()?,
    ))
}

/// A surface's defining numbers, as the refinement moves them: a point, a
/// direction (not kept unit while it moves), and the kind's radii.
fn parameters(surface: &Canonical) -> Option<Vec<f64>> {
    let flat = |o: Point, d: Direction, rest: &[f64]| {
        let v = d.vector();
        let mut out = vec![o.x, o.y, o.z, v.x, v.y, v.z];
        out.extend_from_slice(rest);
        out
    };
    Some(match surface {
        Canonical::Plane(_) | Canonical::Swept(_) => return None,
        Canonical::Cylinder(c) => flat(c.frame().origin(), c.frame().z(), &[c.radius()]),
        Canonical::Cone(c) => flat(
            c.frame().origin(),
            c.frame().z(),
            &[c.reference_radius(), c.half_angle()],
        ),
        Canonical::Sphere(s) => {
            let o = s.centre();
            vec![o.x, o.y, o.z, s.radius()]
        }
        Canonical::Torus(t) => flat(
            t.frame().origin(),
            t.frame().z(),
            &[t.major_radius(), t.minor_radius()],
        ),
    })
}

/// A point's signed distance to the surface `x` describes, of the kind
/// `like` is.
#[doc(hidden)]
pub fn residual(like: &Canonical, x: &[f64], p: Point) -> f64 {
    Gauge::of(like, x).residual(p)
}

/// The surface `x` describes, of the kind `like` is, read once for
/// measuring many points against it: its axis made unit, its cone's
/// slope taken.
enum Gauge {
    Sphere {
        o: Point,
        radius: f64,
    },
    Cylinder {
        o: Point,
        a: Vector,
        radius: f64,
    },
    Cone {
        o: Point,
        a: Vector,
        r0: f64,
        tan: f64,
        cos: f64,
    },
    Torus {
        o: Point,
        a: Vector,
        major: f64,
        minor: f64,
    },
    Nothing,
}

impl Gauge {
    fn of(like: &Canonical, x: &[f64]) -> Self {
        let o = Point::new(x[0], x[1], x[2]);
        if let Canonical::Sphere(_) = like {
            return Self::Sphere { o, radius: x[3] };
        }
        let d = Vector::new(x[3], x[4], x[5]);
        let m = d.magnitude();
        let a = if m > 0.0 { d / m } else { Vector::Z };
        match like {
            Canonical::Cylinder(_) => Self::Cylinder { o, a, radius: x[6] },
            Canonical::Cone(_) => Self::Cone {
                o,
                a,
                r0: x[6],
                tan: x[7].tan(),
                cos: x[7].cos(),
            },
            Canonical::Torus(_) => Self::Torus {
                o,
                a,
                major: x[6],
                minor: x[7],
            },
            Canonical::Plane(_) | Canonical::Sphere(_) | Canonical::Swept(_) => Self::Nothing,
        }
    }

    /// Height and radius in the surface's frame. Neither depends on the
    /// radii or cone angle, so their differences share these coordinates.
    fn section(&self, p: Point) -> (f64, f64) {
        match *self {
            Self::Sphere { o, .. } => (0.0, p.distance(o)),
            Self::Cylinder { o, a, .. } | Self::Cone { o, a, .. } | Self::Torus { o, a, .. } => {
                let w = p - o;
                let h = w.dot(a);
                (h, (w - a * h).magnitude())
            }
            Self::Nothing => (0.0, 0.0),
        }
    }

    fn residual(&self, p: Point) -> f64 {
        self.at(self.section(p))
    }

    fn at(&self, (h, rho): (f64, f64)) -> f64 {
        match *self {
            Self::Sphere { radius, .. } | Self::Cylinder { radius, .. } => rho - radius,
            Self::Cone { r0, tan, cos, .. } => (rho - h.mul_add(tan, r0)) * cos,
            Self::Torus { major, minor, .. } => (rho - major).hypot(h) - minor,
            Self::Nothing => 0.0,
        }
    }
}

#[doc(hidden)]
pub fn rebuild(like: &Canonical, x: &[f64], tol: Tolerances) -> Option<Canonical> {
    let o = Point::new(x[0], x[1], x[2]);
    if let Canonical::Sphere(_) = like {
        return Some(Canonical::Sphere(Sphere::centred(o, x[3], tol).ok()?));
    }
    let axis = Direction::new(Vector::new(x[3], x[4], x[5]), tol).ok()?;
    let frame = Frame::about(o, axis);
    Some(match like {
        Canonical::Cylinder(_) => Canonical::Cylinder(Cylinder::new(frame, x[6], tol).ok()?),
        Canonical::Cone(_) => {
            if x[7] <= 0.0 || x[7] >= core::f64::consts::FRAC_PI_2 {
                return None;
            }
            Canonical::Cone(Cone::new(frame, x[6].max(tol.confusion()), x[7], tol).ok()?)
        }
        Canonical::Torus(_) => {
            if x[7] <= 0.0 || x[7] >= x[6] {
                return None;
            }
            Canonical::Torus(Torus::new(frame, x[6], x[7], tol).ok()?)
        }
        Canonical::Plane(_) | Canonical::Sphere(_) | Canonical::Swept(_) => return None,
    })
}

/// The same surface with its axis direction unit and its origin the axis
/// point nearest the samples' centroid: the two freedoms the residual does
/// not see, pinned so the solve cannot wander along them.
fn regauged(like: &Canonical, mut x: Vec<f64>, points: &[Point]) -> Vec<f64> {
    if let Canonical::Sphere(_) = like {
        return x;
    }
    let d = Vector::new(x[3], x[4], x[5]);
    let m = d.magnitude();
    if m == 0.0 {
        return x;
    }
    let a = d / m;
    x[3..6].copy_from_slice(&[a.x, a.y, a.z]);
    // A torus's centre is a point, not a place along a line.
    if let Canonical::Torus(_) = like {
        return x;
    }
    let o = Point::new(x[0], x[1], x[2]);
    let c = Point::from_vector(centroid(points));
    let shift = (c - o).dot(a);
    let moved = o + a * shift;
    if let Canonical::Cone(_) = like {
        // The reference radius is the radius at the origin.
        x[6] = shift.mul_add(x[7].tan(), x[6]);
    }
    x[..3].copy_from_slice(&[moved.x, moved.y, moved.z]);
    x
}

/// Least squares on the points' distances to the surface, from the
/// estimate: Gauss-Newton steps through the Jacobian's singular value
/// decomposition, the directions the samples barely determine truncated
/// rather than amplified, and each step halved until it lowers the cost.
/// The Jacobian is by central differences: a handful of numbers, and a
/// residual cheap enough that exactness in it buys nothing.
#[doc(hidden)]
pub fn refine(
    seed: Canonical,
    points: &[Point],
    hopeless: f64,
    tol: Tolerances,
) -> Option<Canonical> {
    let mut x = parameters(&seed)?;
    let n = x.len();
    let mut trial = vec![0.0; n];
    let frame = if matches!(seed, Canonical::Sphere(_)) {
        3
    } else {
        6
    };
    let mut sections = vec![(0.0, 0.0); points.len()];
    let mut rhs = nalgebra::DVector::zeros(points.len());
    // Only an accepted trial starts another iteration, so it leaves the
    // next solve's coordinates and right hand side in these buffers.
    let cost = |x: &[f64], sections: &mut [(f64, f64)], rhs: &mut [f64]| -> f64 {
        let gauge = Gauge::of(&seed, x);
        points
            .iter()
            .zip(sections)
            .zip(rhs)
            .map(|((&p, section), b)| {
                *section = gauge.section(p);
                let r = gauge.at(*section);
                *b = -r;
                r.powi(2)
            })
            .sum()
    };
    let scale = points
        .iter()
        .map(|p| p.distance(points[0]))
        .fold(tol.confusion(), f64::max);
    let mut current = cost(&x, &mut sections, rhs.as_mut_slice());
    #[allow(
        clippy::cast_precision_loss,
        reason = "sample counts are far below 2^52"
    )]
    let count = points.len() as f64;
    let mut slowed = false;
    // A torus on a small patch is ill-conditioned (its tube and its sweep
    // trade off against each other) and closes in slowly before it closes
    // in fast: it gets the steps, and is never given up for slowing.
    let patient = matches!(seed, Canonical::Torus(_));
    let (steps_allowed, least_gain) = if patient { (60, 1e-10) } else { (30, 1e-4) };
    for iteration in 0..steps_allowed {
        // Converging onto samples that are this surface, a step divides
        // the cost many times over; onto samples that are some other
        // surface, the steps stall at a floor. A fit that has stopped
        // halving its cost while still missing by more than the tolerance
        // will not get there.
        if !patient && iteration >= 3 && slowed && (current / count).sqrt() > hopeless {
            break;
        }
        let mut jacobian = nalgebra::DMatrix::<f64>::zeros(points.len(), n);
        for (k, mut column) in jacobian.column_iter_mut().enumerate() {
            let value = x[k];
            let step = 1e-7 * value.abs().max(scale);
            x[k] = value + step;
            let up = Gauge::of(&seed, &x);
            x[k] = value - step;
            let down = Gauge::of(&seed, &x);
            x[k] = value;
            if k < frame {
                for (entry, &p) in column.iter_mut().zip(points) {
                    *entry = (up.residual(p) - down.residual(p)) / (2.0 * step);
                }
            } else {
                for (entry, &s) in column.iter_mut().zip(&sections) {
                    *entry = (up.at(s) - down.at(s)) / (2.0 * step);
                }
            }
        }
        let svd = jacobian.svd(true, true);
        let largest = svd.singular_values.max();
        let Ok(step) = svd.solve(&rhs, largest * 1e-8) else {
            break;
        };
        let mut scale_step = 1.0;
        let mut accepted = false;
        for _ in 0..12 {
            for ((v, &a), &b) in trial.iter_mut().zip(&x).zip(step.iter()) {
                *v = b.mul_add(scale_step, a);
            }
            trial = regauged(&seed, trial, points);
            let c = cost(&trial, &mut sections, rhs.as_mut_slice());
            if c.is_finite() && c < current {
                let gain = current - c;
                slowed = c > current * 0.5;
                core::mem::swap(&mut x, &mut trial);
                current = c;
                // Converged once a step gains less than a ten-thousandth:
                // exact samples fall by orders of magnitude a step until
                // they reach the rounding floor, and samples on no such
                // surface creep toward a miss the tolerance will refuse.
                accepted = gain > current * least_gain;
                break;
            }
            scale_step *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    rebuild(&seed, &x, tol)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]
    use super::*;

    const T: Tolerances = Tolerances::millimetres();

    /// A sphere centred so far off that a point's distance to it rounds by
    /// more than the tolerance: a point five off it measures as on it or
    /// many times farther. It is no fit. A sphere of the part's own size
    /// is.
    #[test]
    fn a_sphere_too_far_off_to_measure_is_no_fit() {
        let far = Sphere::centred(Point::new(1e17, 0.0, 0.0), 1e17, T).unwrap();
        let off = Point::new(-5.0, 0.0, 0.0);
        assert!((Canonical::Sphere(far).distance_to(off) - 5.0).abs() > 1.0);
        let fit = |sphere: Sphere| {
            choose(
                &[Recognized {
                    surface: Canonical::Sphere(sphere),
                    deviation: 0.0,
                }],
                &[],
                1e-3,
            )
        };
        assert!(fit(far).is_none());
        assert!(fit(Sphere::centred(Point::new(10.0, 0.0, 0.0), 10.0, T).unwrap()).is_some());
    }

    /// Points on a cylinder with normals tipped a few degrees off true, as
    /// a mesh's averaged facet normals are: the refinement recovers the
    /// cylinder from the points to well within a micron.
    #[test]
    fn a_cylinder_is_recognized_from_rough_normals() {
        let axis = Direction::new(Vector::new(0.2, -0.1, 1.0), T).unwrap();
        let frame = Frame::about(Point::new(3.0, -2.0, 1.0), axis);
        let (mut points, mut normals) = (Vec::new(), Vec::new());
        for i in 0..24 {
            for j in 0..5 {
                let u = f64::from(i) * 0.2;
                let h = f64::from(j) * 2.0;
                let radial = frame.x().vector() * u.cos() + frame.y().vector() * u.sin();
                points.push(frame.origin() + radial * 7.5 + axis.vector() * h);
                let tipped = radial + axis.vector() * 0.05 * f64::from(j % 2);
                normals.push(tipped / tipped.magnitude());
            }
        }
        let found = recognize_points(&points, &normals, 1e-6, T)
            .unwrap()
            .unwrap();
        let Canonical::Cylinder(c) = found.surface else {
            panic!("a cylinder: {found:?}");
        };
        assert!((c.radius() - 7.5).abs() < 1e-7, "{c:?}");
    }

    /// A small patch of a thick torus (a few millimetres of a tube ten
    /// millimetres in radius, its normals tipped off true) is recognized
    /// as that torus, exactly: the tube radius lies far outside the patch's
    /// own size, and the fit has to find it anyway.
    #[test]
    fn a_small_patch_of_a_thick_torus_is_that_torus() {
        let torus = Torus::new(Frame::WORLD, 40.0, 10.0, T).unwrap();
        let (mut points, mut normals) = (Vec::new(), Vec::new());
        for i in 0..6 {
            for j in 0..5 {
                let (u, v) = (0.3 + f64::from(i) * 0.0126, 1.0 + f64::from(j) * 0.0314);
                let at = ogeom_math::elementary::torus_at(&torus, u, v);
                points.push(at.point);
                let n = at.du.cross(at.dv);
                normals.push(n / n.magnitude() + Vector::new(0.003, 0.0, 0.0));
            }
        }
        let found = recognize_points(&points, &normals, 1e-9, T)
            .unwrap()
            .unwrap();
        let Canonical::Torus(t) = found.surface else {
            panic!("a torus: {found:?}");
        };
        assert!((t.minor_radius() - 10.0).abs() < 1e-6, "{t:?}");
        assert!((t.major_radius() - 40.0).abs() < 1e-6, "{t:?}");
    }

    /// Three rings on r = 5 + z/4. Both the frame and the profile must
    /// move, so heights from the seed cannot serve the subsequent steps.
    #[test]
    fn a_tilted_cone_recovers_the_axis_and_slope_of_its_rings() {
        let mut points = Vec::new();
        for z in [-4.0, 0.0, 4.0] {
            for i in 0..8 {
                let a = f64::from(i) * core::f64::consts::FRAC_PI_4;
                let r = 5.0 + z / 4.0;
                points.push(Point::new(r * a.cos(), r * a.sin(), z));
            }
        }
        let axis = Direction::new(Vector::new(0.1, 0.0, 1.0), T).unwrap();
        let frame = Frame::about(Point::new(0.3, 0.0, 1.0), axis);
        let seed = Canonical::Cone(Cone::new(frame, 4.6, 0.3, T).unwrap());
        let Canonical::Cone(cone) = refine(seed, &points, T.confusion(), T).unwrap() else {
            panic!("expected a cone");
        };
        // The axis and radii at both end rings must agree to model resolution.
        for z in [-4.0, 4.0] {
            let axis = cone.frame().z().vector();
            let to_centre = Point::new(0.0, 0.0, z) - cone.frame().origin();
            let h = to_centre.dot(axis);
            assert!((to_centre - axis * h).magnitude() <= T.confusion());
            assert!((cone.radius_at(h) - (5.0 + z / 4.0)).abs() <= T.confusion());
        }
    }

    /// A strip of a narrow round meshed coarsely: two rulings of a radius
    /// 0.432 cylinder twelve long, cut into cells, and one corner on a
    /// third ruling sixty along, where a fan of long facets meets them.
    /// A sphere of a radius in the tens of thousands passes within a
    /// thousandth of every sample and lays the cells' cross chords on
    /// itself; the samples lie on the cylinder to rounding, which is what
    /// is recognized.
    #[test]
    fn a_coarse_strip_of_a_narrow_round_is_its_cylinder() {
        let r = 0.432;
        let at = |degrees: f64, x: f64| {
            let a = degrees.to_radians();
            (
                Point::new(x, r * a.cos(), r * a.sin()),
                Vector::new(0.0, a.cos(), a.sin()),
            )
        };
        let (mut points, mut normals) = (Vec::new(), Vec::new());
        let mut chords = Vec::new();
        for i in 0..13 {
            let x = 45.0 + f64::from(i) * 0.98;
            for degrees in [135.9, 157.9] {
                let (p, n) = at(degrees, x);
                points.push(p);
                normals.push(n);
            }
            let (a, b) = (at(135.9, x).0, at(157.9, x).0);
            let apex = at(179.9, 116.0).0;
            chords.extend([(a, b), (b, apex)]);
            if i > 0 {
                let back = x - 0.98;
                chords.extend([
                    (at(135.9, back).0, a),
                    (at(157.9, back).0, b),
                    (at(157.9, back).0, a),
                ]);
            }
        }
        let (apex, n) = at(179.9, 116.0);
        points.push(apex);
        normals.push(n);
        let (found, _) = recognize_trimmed(&points, &normals, &chords, 1e-3, T).unwrap();
        let Canonical::Cylinder(c) = found.surface else {
            panic!("the round's cylinder: {found:?}");
        };
        assert!((c.radius() - r).abs() < 1e-9, "{c:?}");
    }

    #[test]
    fn a_free_form_patch_refuses_every_canonical() {
        let (mut points, mut normals) = (Vec::new(), Vec::new());
        for i in 0..=9 {
            for j in 0..=9 {
                let (x, y) = (f64::from(i) - 4.5, f64::from(j) - 4.5);
                points.push(Point::new(x, y, x * y));
                let n = Vector::new(-y, -x, 1.0);
                normals.push(n / n.magnitude());
            }
        }
        assert!(
            recognize_points(&points, &normals, 1e-3, T)
                .unwrap()
                .is_none()
        );
    }
}
