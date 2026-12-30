//! Tangential contact: two surfaces that touch along a curve without
//! crossing it.
//!
//! Where two surfaces cross, the curve they share runs along the cross
//! product of their normals, and the crossing walker in [`crate::march`]
//! follows that. Where they touch, the normals are parallel all along the
//! curve, the cross product vanishes, and the crossing walker stalls in
//! fragments. The contact is still a curve, with a description of its own:
//! the locus where the two surfaces meet with parallel normals. This module
//! follows that locus.
//!
//! # Prediction
//!
//! At a contact the two surfaces share a tangent plane, and along the
//! contact their normal curvatures agree: both are the normal curvature of
//! the one curve they share. The contact therefore runs along the null
//! direction of the difference of the two second fundamental forms, taken
//! in the common tangent plane. Where that difference has no distinguished
//! null direction (both its eigenvalues of one size), the surfaces touch at
//! an isolated point or osculate in every direction, and there is no curve
//! to predict along.
//!
//! # Correction
//!
//! A Newton step on four conditions in the four parameters: the second
//! surface's point lies on the first surface's normal line through its own
//! point (two conditions), the two normals agree across the contact (one
//! condition; their disagreement along the contact is the null direction's
//! and carries no information), and the point lies one step ahead along the
//! prediction. The gap along the normal is not a condition: at a contact it
//! touches zero without crossing it, so it has no root a Newton step could
//! find. It is measured instead, and a corrected point whose gap exceeds the
//! acceptance is where the surfaces part, so the trace stops there.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Surface as _, SurfaceGeometry};
use ogeom_math::{Point, Vector, solve};

use crate::march::{
    BRANCH_POINT_SINE, Contact, Marching, Stopped, Traced, clamp, distance_to_segment, reversed,
    span,
};

/// How far apart the two points of a corrected contact may sit, in units of
/// the confusion distance.
const ACCEPT: f64 = 100.0;

/// The ratio of the two eigenvalues of the second forms' difference below
/// which the smaller one names the contact's direction.
const DISTINCT: f64 = 0.25;

/// A surface's point, derivatives and unit normal at one parameter.
#[derive(Debug, Clone, Copy)]
struct Jet {
    p: Point,
    du: Vector,
    dv: Vector,
    duu: Vector,
    duv: Vector,
    dvv: Vector,
    n: Vector,
    /// The length of `du x dv`.
    area: f64,
}

fn jet(surface: &SurfaceGeometry, at: (f64, f64), tol: Tolerances) -> Option<Jet> {
    let p = surface.point_at(at.0, at.1, tol).ok()?;
    // The point stays its own evaluation: a polynomial patch divides it by
    // the weights' sum there and not in the jet, a last bit apart.
    let ogeom_geom::SurfaceJet {
        du,
        dv,
        d2u: duu,
        duv,
        d2v: dvv,
        ..
    } = surface.jet_at(at.0, at.1, tol).ok()?;
    let cross = du.cross(dv);
    let area = cross.magnitude();
    if area.is_nan() || ogeom_geom::tangents_collapse(du, dv, tol) {
        return None;
    }
    Some(Jet {
        p,
        du,
        dv,
        duu,
        duv,
        dvv,
        n: cross * (1.0 / area),
        area,
    })
}

impl Jet {
    /// The parameter step whose image is the tangent vector `e`.
    fn lift(&self, e: Vector) -> Option<(f64, f64)> {
        let (g11, g12, g22) = (
            self.du.dot(self.du),
            self.du.dot(self.dv),
            self.dv.dot(self.dv),
        );
        let det = g11.mul_add(g22, -(g12 * g12));
        if det <= f64::MIN_POSITIVE {
            return None;
        }
        let (r1, r2) = (e.dot(self.du), e.dot(self.dv));
        Some((
            r1.mul_add(g22, -(r2 * g12)) / det,
            g11.mul_add(r2, -(g12 * r1)) / det,
        ))
    }

    /// The second fundamental form against the normal `n`, in the
    /// orthonormal tangent basis `e1`, `e2`: `[II(e1,e1), II(e1,e2),
    /// II(e2,e2)]`.
    fn second_form(&self, n: Vector, e1: Vector, e2: Vector) -> Option<[f64; 3]> {
        let (a1, b1) = self.lift(e1)?;
        let (a2, b2) = self.lift(e2)?;
        let (l, m, nn) = (n.dot(self.duu), n.dot(self.duv), n.dot(self.dvv));
        let form =
            |a: f64, b: f64, c: f64, d: f64| a * c * l + a.mul_add(d, b * c) * m + b * d * nn;
        Some([
            form(a1, b1, a1, b1),
            form(a1, b1, a2, b2),
            form(a2, b2, a2, b2),
        ])
    }

    /// The derivatives of the unit normal along `u` and `v`.
    fn normal_rates(&self) -> (Vector, Vector) {
        let rate = |dn: Vector| (dn - self.n * self.n.dot(dn)) * (1.0 / self.area);
        (
            rate(self.duu.cross(self.dv) + self.du.cross(self.duv)),
            rate(self.duv.cross(self.dv) + self.du.cross(self.dvv)),
        )
    }
}

/// The second surface's normal turned to agree with the first's.
fn aligned(ja: &Jet, jb: &Jet) -> (Vector, f64) {
    let sign = if ja.n.dot(jb.n) < 0.0 { -1.0 } else { 1.0 };
    (jb.n * sign, sign)
}

/// The direction the contact runs at a point where the surfaces touch, and
/// the first surface's normal curvature along it.
///
/// The null direction of the difference of the two second fundamental
/// forms, signed to continue `previous`. Where the difference has no
/// distinguished null direction, `previous` carried into the tangent plane
/// stands in if there is one, and `None` otherwise.
fn contact_direction(ja: &Jet, jb: &Jet, previous: Option<Vector>) -> Option<(Vector, f64)> {
    let n = ja.n;
    let (nb, _) = aligned(ja, jb);
    let flat_u = ja.du - n * n.dot(ja.du);
    let e1 = flat_u * (1.0 / flat_u.magnitude());
    if !e1.x.is_finite() {
        return None;
    }
    let e2 = n.cross(e1);
    let fa = ja.second_form(n, e1, e2)?;
    let fb = jb.second_form(nb, e1, e2)?;
    let (p, q, r) = (fa[0] - fb[0], fa[1] - fb[1], fa[2] - fb[2]);
    let half_sum = f64::midpoint(p, r);
    let radius = ((p - r) * 0.5).hypot(q);
    let (low, high) = (half_sum - radius, half_sum + radius);
    let (small, large) = if low.abs() <= high.abs() {
        (low, high)
    } else {
        (high, low)
    };
    let carried = previous.and_then(|d| {
        let flat = d - n * n.dot(d);
        let m = flat.magnitude();
        (m > f64::MIN_POSITIVE).then(|| flat * (1.0 / m))
    });
    let direction = if large.abs() > f64::MIN_POSITIVE && small.abs() <= DISTINCT * large.abs() {
        // The eigenvector of `small`, from whichever row of the shifted
        // matrix is the better conditioned.
        let first = (q, small - p);
        let second = (small - r, q);
        let (x, y) = if first.0.hypot(first.1) >= second.0.hypot(second.1) {
            first
        } else {
            second
        };
        let m = x.hypot(y);
        if m <= f64::MIN_POSITIVE {
            return None;
        }
        let t = e1 * (x / m) + e2 * (y / m);
        match carried {
            Some(d) if d.dot(t) < 0.0 => -t,
            _ => t,
        }
    } else {
        carried?
    };
    let (x, y) = (direction.dot(e1), direction.dot(e2));
    let bend = (fa[0] * x).mul_add(x, (2.0 * fa[1] * x).mul_add(y, fa[2] * y * y));
    Some((direction, bend))
}

/// The two eigenvalues of the difference of the second fundamental forms
/// at a contact, the second surface's normal turned to agree with the
/// first's, in the common tangent plane: the smaller in size first, with a
/// unit tangent along its eigenvector, then the larger with one along its.
fn form_difference(ja: &Jet, jb: &Jet) -> Option<[(f64, Vector); 2]> {
    let n = ja.n;
    let (nb, _) = aligned(ja, jb);
    let flat_u = ja.du - n * n.dot(ja.du);
    let e1 = flat_u * (1.0 / flat_u.magnitude());
    if !e1.x.is_finite() {
        return None;
    }
    let e2 = n.cross(e1);
    let fa = ja.second_form(n, e1, e2)?;
    let fb = jb.second_form(nb, e1, e2)?;
    let (p, q, r) = (fa[0] - fb[0], fa[1] - fb[1], fa[2] - fb[2]);
    let half_sum = f64::midpoint(p, r);
    let radius = ((p - r) * 0.5).hypot(q);
    let (low, high) = (half_sum - radius, half_sum + radius);
    let (small, large) = if low.abs() <= high.abs() {
        (low, high)
    } else {
        (high, low)
    };
    let along = |value: f64| -> Option<Vector> {
        let first = (q, value - p);
        let second = (value - r, q);
        let (x, y) = if first.0.hypot(first.1) >= second.0.hypot(second.1) {
            first
        } else {
            second
        };
        let m = x.hypot(y);
        (m > f64::MIN_POSITIVE).then(|| e1 * (x / m) + e2 * (y / m))
    };
    let weak = along(small)?;
    Some([(small, weak), (large, n.cross(weak))])
}

/// Bounds on a surface near a point: its largest principal curvature, and
/// how fast its shape operator, read as a symmetric map of space that is
/// null along the normal, changes per unit length moved along it, both
/// over the part within `within` of `near`. `None` for a surface with no
/// closed form for them, or where the part reaches an axis or a torus's
/// inner rim.
///
/// The shape operator is `Σ kᵢ eᵢ eᵢᵀ` over the principal curvatures and
/// directions. Moving along a unit direction `α t₁ + β t₂` it changes by
/// `α A + β B`, its rates along two orthogonal directions, which is at most
/// `√(‖A‖² + ‖B‖²)` in norm.
/// - A cylinder or a sphere of radius `R`: along a circle the direction
///   round it turns as `ċ = −n/R` and the operator changes by
///   `−(n cᵀ + c nᵀ)/R²`, of norm `1/R²`; along a cylinder's axis by
///   nothing.
/// - A cone of half angle `α` at a distance `ρ` from its axis bends
///   `k = cos α/ρ` round it: along a generator the frame holds and `k`
///   changes at `cos α sin α/ρ²`; round the axis `k` holds and the
///   operator changes by `k/ρ`. Together `cos α √(1 + sin² α)/ρ²`.
/// - A torus of radii `R > r` at tube angle `φ`, `ρ = R + r cos φ` from
///   its axis, bends `1/r` along the meridian `m` and `k = cos φ/ρ` along
///   the parallel `c`. Along the meridian the operator changes by
///   `k′ c cᵀ − (n mᵀ + m nᵀ)/r²` with `|k′| = R |sin φ|/(r ρ²)`, of norm
///   at most `max(1/r², R/(r ρ²))`; along the parallel by
///   `(sin φ/ρ)(k − 1/r)(m cᵀ + c mᵀ) − k²(n cᵀ + c nᵀ)`, of norm at most
///   `√(((1/r + 1/ρ)/ρ)² + 1/ρ⁴)`.
fn shape_bounds(surface: &SurfaceGeometry, near: Point, within: f64) -> Option<(f64, f64)> {
    let from_axis = |frame: ogeom_math::Frame| {
        let d = near - frame.origin();
        let z = frame.z().vector();
        (d - z * d.dot(z)).magnitude()
    };
    match surface {
        SurfaceGeometry::Plane(_) => Some((0.0, 0.0)),
        SurfaceGeometry::Sphere(s) => {
            let k = 1.0 / s.sphere().radius();
            Some((k, k * k))
        }
        SurfaceGeometry::Cylinder(c) => {
            let k = 1.0 / c.cylinder().radius();
            Some((k, k * k))
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let rho = from_axis(cone.frame()) - within;
            let (sine, cosine) = cone.half_angle().sin_cos();
            (rho > 0.0).then(|| {
                let k = cosine.abs() / rho;
                (
                    k,
                    cosine.abs() * sine.mul_add(sine, 1.0).sqrt() / (rho * rho),
                )
            })
        }
        SurfaceGeometry::Torus(t) => {
            let torus = t.torus();
            let (big, small) = (torus.major_radius(), torus.minor_radius());
            let rho = (from_axis(torus.frame()) - within).max(big - small);
            (big > small && rho > 0.0).then(|| {
                let k = (1.0 / small).max(1.0 / rho);
                let meridian = (1.0 / (small * small)).max(big / (small * rho * rho));
                let parallel = ((1.0 / small + 1.0 / rho) / rho).hypot(1.0 / (rho * rho));
                (k, meridian.hypot(parallel))
            })
        }
        SurfaceGeometry::Trimmed(t) => shape_bounds(t.basis(), near, within),
        _ => None,
    }
}

/// An isolated touch of two surfaces: see [`isolated_touch`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct Touch {
    /// The touch, on both surfaces.
    pub at: Contact,
    /// How far from it every point within the confusion distance of both
    /// surfaces lies.
    pub reach: f64,
    /// Whether the contact walk names a direction to start along at the
    /// touch itself.
    pub walks: bool,
}

/// Whether [`contact_direction`] names no direction from the eigenvalues
/// of the second forms' difference, with no direction carried in.
fn names_none(small: f64, large: f64) -> bool {
    !(large.abs() > f64::MIN_POSITIVE && small.abs() <= DISTINCT * large.abs())
}

/// An isolated touch beside a contact where the two surfaces meet nearly
/// tangent, around which no section crosses.
///
/// The touch is where the separation is stationary, found from the
/// contact, with the surfaces within the confusion distance `ε` there and
/// their normals at a sine `σ` with `σ² ≤ 2κε`: past that they cross there
/// measurably, as [`crosses_measurably`](crate::march::crosses_measurably)
/// tells a crossing from a touch, and the stationary point is a point of
/// the section, not a touch. Let `D` be the difference of the two second fundamental forms there,
/// definite with eigenvalues `s` and `l`, `|s| ≤ |l|`, and `κ = |s|`. A
/// point of a surface of curvature at most `K` within `ρ` of the touch is
/// `ℓ = (2/K) asin(Kρ/2)` from it along the surface at most. Over a ball of
/// radius `ρ` each surface's shape operator moves by at most its rate (see
/// [`shape_bounds`]) times `ℓ`. The form is read in the first surface's
/// tangent plane, where its own operator lives and the second's is null
/// along its normal, so the plane turning by at most `Kₐ ℓ` moves the
/// form's eigenvalues by at most `2 ‖D‖ Kₐ ℓ` more: the form read anywhere
/// in the ball has eigenvalues within `e(ρ) = (Lₐ + L_b) ℓ + 2 ‖D‖ Kₐ ℓ` of
/// `s` and `l` (Weyl), with `K ℓ ≤ 1/2`.
///
/// With `e ≤ κ/2` over the ball the surfaces part there by at least
/// `κ|x|²/8 − σ|x| − ε` at `x` from the touch, so every point within `ε` of
/// both lies where that is at most `2ε`, within `(4√2 + √56) √(ε/κ)` of it
/// (`σ ≤ √(2κε)`): the reach. With that bound held out past
/// the reach by the farthest the march joins branch ends across
/// ([`joining_reach`](crate::march::joining_reach)), no other branch comes
/// near anything traced inside the reach; with the normals within
/// [`TANGENTIAL_SINE`](crate::march::TANGENTIAL_SINE) of each other over
/// it, `(Kₐ + K_b) ℓ`, whatever is traced there is read as tangential, and
/// its only use is
/// to start the contact walk. Within the reach the form's eigenvalues are
/// those at the touch to within `e`, so whether the walk names a direction
/// to start along is read at the touch: the same everywhere in the reach
/// but where the ratio of the eigenvalues lies within `e` of the walk's
/// bound, and there it turns on where in the reach it is read.
///
/// `None` where any of this fails: no stationary approach within `ε`, a
/// form indefinite or singular, a surface with no closed-form bounds, or a
/// bound not met.
pub(crate) fn isolated_touch(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    seed: Contact,
    options: Marching,
    tol: Tolerances,
) -> Option<Touch> {
    let eps = tol.confusion();
    let (ja, jb) = (jet(a, seed.on_a, tol)?, jet(b, seed.on_b, tol)?);
    if ja.n.cross(jb.n).magnitude() > BRANCH_POINT_SINE {
        return None;
    }
    let (ua, va, ub, vb) = crate::extrema::stationary_surface_surface(
        a,
        b,
        seed.on_a,
        seed.on_b,
        crate::march::STATIONARY_STEPS,
        tol,
    )?;
    let (ta, tb) = (jet(a, (ua, va), tol)?, jet(b, (ub, vb), tol)?);
    if ta.p.distance(tb.p) > eps {
        return None;
    }
    let [(small, _), (large, _)] = form_difference(&ta, &tb)?;
    let kappa = small.abs();
    if small * large <= 0.0 || kappa <= f64::MIN_POSITIVE {
        return None;
    }
    let sine = ta.n.cross(tb.n).magnitude();
    if sine * sine > 2.0 * kappa * eps {
        return None;
    }
    let reach = (4.0 * core::f64::consts::SQRT_2 + 56.0_f64.sqrt()) * (eps / kappa).sqrt();
    let ball = reach + crate::march::joining_reach(options, tol);
    let (ka, la) = shape_bounds(a, ta.p, ball)?;
    let (kb, lb) = shape_bounds(b, tb.p, ball)?;
    let k = ka.max(kb);
    let along = |rho: f64| -> Option<f64> {
        let length = if k > 0.0 {
            2.0 / k * (k * rho * 0.5).min(1.0).asin()
        } else {
            rho
        };
        (k * length <= 0.5).then_some(length)
    };
    let far = (la + lb).mul_add(along(ball)?, 2.0 * large.abs() * ka * along(ball)?);
    let tangential = (ka + kb) * along(reach)? <= crate::march::TANGENTIAL_SINE;
    if far > kappa / 2.0 || !tangential || ta.p.distance(seed.point) > reach {
        return None;
    }
    Some(Touch {
        at: Contact {
            point: ta.p.midpoint(tb.p),
            on_a: (ua, va),
            on_b: (ub, vb),
        },
        reach,
        walks: !names_none(small, large),
    })
}

/// The fourth condition of a correction: a step along the prediction, or a
/// parameter held on a bound.
#[derive(Debug, Clone, Copy)]
enum Pin {
    Step {
        anchor: Point,
        along: Vector,
        reach: f64,
    },
    Bound {
        index: usize,
        value: f64,
    },
}

/// A corrected contact: the raw parameters the solve reached (which may lie
/// past a bound), the contact itself, and its measured gap and normal sine.
#[derive(Debug, Clone, Copy)]
struct Corrected {
    raw: [f64; 4],
    contact: Contact,
    gap: f64,
    sine: f64,
}

/// Bring a guess onto the contact locus. `across` is the tangent direction
/// across the contact, along which the normals are made to agree.
fn correct(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    start: [f64; 4],
    across: Vector,
    pin: Pin,
    tol: Tolerances,
) -> Option<Corrected> {
    let system = |x: &[f64; 4]| {
        let (ua, va) = clamp(a, x[0], x[1]);
        let (ub, vb) = clamp(b, x[2], x[3]);
        let (Some(ja), Some(jb)) = (jet(a, (ua, va), tol), jet(b, (ub, vb), tol)) else {
            return ([f64::INFINITY; 4], [[0.0; 4]; 4]);
        };
        let d = ja.p - jb.p;
        let (lu, lv) = (ja.du.magnitude(), ja.dv.magnitude());
        let (nb, sign) = aligned(&ja, &jb);
        let (na_u, na_v) = ja.normal_rates();
        let (nb_u, nb_v) = jb.normal_rates();
        let (last, last_row) = match pin {
            Pin::Step {
                anchor,
                along,
                reach,
            } => (
                (ja.p - anchor).dot(along) - reach,
                [ja.du.dot(along), ja.dv.dot(along), 0.0, 0.0],
            ),
            Pin::Bound { index, value } => {
                let mut row = [0.0; 4];
                row[index] = 1.0;
                (x[index] - value, row)
            }
        };
        let residual = [
            d.dot(ja.du) / lu,
            d.dot(ja.dv) / lv,
            (nb - ja.n).dot(across),
            last,
        ];
        let jacobian = [
            [
                (ja.du.dot(ja.du) + d.dot(ja.duu)) / lu,
                (ja.dv.dot(ja.du) + d.dot(ja.duv)) / lu,
                -jb.du.dot(ja.du) / lu,
                -jb.dv.dot(ja.du) / lu,
            ],
            [
                (ja.du.dot(ja.dv) + d.dot(ja.duv)) / lv,
                (ja.dv.dot(ja.dv) + d.dot(ja.dvv)) / lv,
                -jb.du.dot(ja.dv) / lv,
                -jb.dv.dot(ja.dv) / lv,
            ],
            [
                -na_u.dot(across),
                -na_v.dot(across),
                nb_u.dot(across) * sign,
                nb_v.dot(across) * sign,
            ],
            last_row,
        ];
        (residual, jacobian)
    };
    let criteria = solve::Criteria {
        residual: tol.confusion() * 1e-3,
        step: tol.parametric() * 1e-3,
        max_iterations: 40,
    };
    let (raw, ..) = solve::newton_system_fixed(system, start, criteria).ok()?;
    let on_a = clamp(a, raw[0], raw[1]);
    let on_b = clamp(b, raw[2], raw[3]);
    let ja = jet(a, on_a, tol)?;
    let jb = jet(b, on_b, tol)?;
    Some(Corrected {
        raw,
        contact: Contact {
            on_a,
            on_b,
            point: ja.p,
        },
        gap: ja.p.distance(jb.p),
        sine: ja.n.cross(jb.n).magnitude(),
    })
}

/// The first non-periodic parameter a solve carried past its bound, as the
/// index and the bound, with how far along the move from `from` the bound
/// lies. `None` while every parameter is inside.
fn crossed_bound(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    from: [f64; 4],
    to: [f64; 4],
    tol: Tolerances,
) -> Option<(usize, f64)> {
    let mut first: Option<(f64, usize, f64)> = None;
    for (surface, offset) in [(a, 0_usize), (b, 2)] {
        let ((ua, ub), (va, vb)) = surface.domain();
        for (k, (lo, hi), periodic) in [
            (offset, (ua, ub), surface.is_periodic_u()),
            (offset + 1, (va, vb), surface.is_periodic_v()),
        ] {
            if periodic || !(hi - lo).is_finite() {
                continue;
            }
            let slack = tol.parametric();
            let bound = if to[k] < lo - slack {
                lo
            } else if to[k] > hi + slack {
                hi
            } else {
                continue;
            };
            let moved = to[k] - from[k];
            let fraction = if moved.abs() > f64::MIN_POSITIVE {
                ((bound - from[k]) / moved).clamp(0.0, 1.0)
            } else {
                0.0
            };
            if first.is_none_or(|(f, ..)| fraction < f) {
                first = Some((fraction, k, bound));
            }
        }
    }
    first.map(|(_, k, bound)| (k, bound))
}

/// The four parameters a move of `by` in space from `state` predicts, each
/// surface's lifted to first order; `state` itself where either surface
/// cannot lift it.
fn predicted(ja: &Jet, jb: &Jet, state: [f64; 4], by: Vector) -> [f64; 4] {
    match (ja.lift(by), jb.lift(by)) {
        (Some((da, ea)), Some((db, eb))) => {
            [state[0] + da, state[1] + ea, state[2] + db, state[3] + eb]
        }
        _ => state,
    }
}

/// A walk one way along the contact.
struct Walked {
    points: Vec<Point>,
    on_a: Vec<(f64, f64)>,
    on_b: Vec<(f64, f64)>,
    stopped: Stopped,
}

/// The settings one trace walks with.
struct Walk<'s> {
    a: &'s SurfaceGeometry,
    b: &'s SurfaceGeometry,
    options: Marching,
    accept: f64,
    longest: f64,
    shortest: f64,
    tol: Tolerances,
}

impl Walk<'_> {
    /// Whether a corrected point is a contact.
    fn holds(&self, c: &Corrected) -> bool {
        c.gap <= self.accept && c.sine <= BRANCH_POINT_SINE
    }

    /// The step a curve bending at `curvature` affords within the chord.
    fn step_for(&self, curvature: f64) -> f64 {
        let curvature = curvature
            .abs()
            .max(1.0 / self.longest.max(f64::MIN_POSITIVE));
        (8.0 * self.options.chord / curvature)
            .sqrt()
            .clamp(self.shortest, self.longest)
    }

    /// Whether the walk at `at`, heading `along` with a step of `step`,
    /// closes on its start `from`: the step onto it is solved on the contact
    /// conditions and held to the chord like any other.
    ///
    /// Coming back near the start is not enough. Across the seam of a
    /// closed but non-periodic patch the contact can break, and a walk
    /// arriving at the seam from one side finds its start a step away on
    /// the other: a loop joined across that gap claims a closed contact
    /// that is not there. So the start must lie within the step the walk is
    /// taking, the contact solved on the plane through it must land on it,
    /// and the contact solved halfway must keep to the chord between them.
    fn closes(
        &self,
        at: Contact,
        (ja, jb): (&Jet, &Jet),
        along: Vector,
        step: f64,
        from: Point,
    ) -> bool {
        let reach = (from - at.point).dot(along);
        if reach <= 0.0 || reach > step {
            return false;
        }
        let state = [at.on_a.0, at.on_a.1, at.on_b.0, at.on_b.1];
        let across = ja.n.cross(along);
        let land = |reach: f64| {
            let pin = Pin::Step {
                anchor: at.point,
                along,
                reach,
            };
            let guess = predicted(ja, jb, state, along * reach);
            correct(self.a, self.b, guess, across, pin, self.tol)
                .filter(|c| self.holds(c))
                .map(|c| c.contact.point)
        };
        let near = self.options.chord.max(self.tol.confusion());
        land(reach).is_some_and(|landed| landed.distance(from) <= near)
            && land(reach * 0.5)
                .is_some_and(|middle| distance_to_segment(middle, at.point, from) <= near)
    }

    fn one_way(&self, from: Contact, sense: f64) -> OgeomResult<Walked> {
        let (a, b, tol) = (self.a, self.b, self.tol);
        let mut out = Walked {
            points: vec![from.point],
            on_a: vec![from.on_a],
            on_b: vec![from.on_b],
            stopped: Stopped::RanOut,
        };
        let mut at = from;
        let mut previous: Option<(Vector, f64)> = None;
        let mut travelled = 0.0;
        while out.points.len() < self.options.max_points {
            ogeom_core::progress::checkpoint()?;
            let (Some(ja), Some(jb)) = (jet(a, at.on_a, tol), jet(b, at.on_b, tol)) else {
                out.stopped = Stopped::Stalled;
                break;
            };
            let Some((mut along, bend)) = contact_direction(&ja, &jb, previous.map(|(d, _)| d))
            else {
                out.stopped = Stopped::Stalled;
                break;
            };
            if previous.is_none() {
                along *= sense;
            }
            // The step: the chord's allowance for the sharper of the
            // surface's own bend along the contact and the contact's
            // turning over the last step, grown at most twofold a step.
            let mut step = match previous {
                Some((d, last)) => {
                    let turning = d.cross(along).magnitude().atan2(d.dot(along)) / last;
                    self.step_for(bend.abs().max(turning)).min(last * 2.0)
                }
                None => self.step_for(bend),
            };
            let across = ja.n.cross(along);
            let state = [at.on_a.0, at.on_a.1, at.on_b.0, at.on_b.1];
            let next = loop {
                let guess = predicted(&ja, &jb, state, along * step);
                let pin = Pin::Step {
                    anchor: at.point,
                    along,
                    reach: step,
                };
                if let Some(c) = correct(a, b, guess, across, pin, tol) {
                    if let Some((index, value)) = crossed_bound(a, b, state, c.raw, tol) {
                        // The contact runs off a surface's edge within this
                        // step: it ends on the edge, where the corrector
                        // lands it with the parameter held on the bound.
                        // A landing that fails is taken as a step too
                        // long, and the step is halved.
                        let pin = Pin::Bound { index, value };
                        if let Some(edge) = correct(a, b, state, across, pin, tol)
                            && self.holds(&edge)
                            && (edge.contact.point - at.point).dot(along) > -tol.confusion()
                            && edge.contact.point.distance(at.point) <= step * 2.0
                        {
                            break Err(Some(edge.contact));
                        }
                        // A contact running along the edge itself (a band
                        // whose rail is its own border, touching the face it
                        // was built against) nicks the bound at nearly every
                        // step. Held on the bound the step's point is still a
                        // contact a full step on, so it is taken; halving
                        // would only nick it again, step after step, down to
                        // the shortest.
                        if self.holds(&c) && (c.contact.point - at.point).dot(along) > step * 0.5 {
                            break Ok(c.contact);
                        }
                    } else if self.holds(&c) && c.contact.point.distance(at.point) > step * 0.5 {
                        break Ok(c.contact);
                    }
                }
                step *= 0.5;
                if step < self.shortest {
                    break Err(None);
                }
            };
            let next = match next {
                Ok(next) => next,
                Err(Some(edge)) => {
                    let taken = edge.point.distance(at.point);
                    if taken <= tol.confusion() {
                        let last = out.points.len() - 1;
                        out.points[last] = edge.point;
                        out.on_a[last] = edge.on_a;
                        out.on_b[last] = edge.on_b;
                    } else {
                        out.points.push(edge.point);
                        out.on_a.push(edge.on_a);
                        out.on_b.push(edge.on_b);
                    }
                    out.stopped = Stopped::LeftTheDomain;
                    break;
                }
                Err(None) => {
                    out.stopped = Stopped::Stalled;
                    break;
                }
            };
            let taken = next.point.distance(at.point);
            // Back where it began: a loop, if the step onto the start is one
            // the walk can take. Only asked once the walk has gone far
            // enough to have left, or every contact would close at once.
            if out.points.len() > 3
                && travelled > taken * 2.0
                && at.point.distance(from.point) <= step * 2.0
                && self.closes(at, (&ja, &jb), along, step, from.point)
            {
                out.points.push(from.point);
                out.on_a.push(from.on_a);
                out.on_b.push(from.on_b);
                out.stopped = Stopped::Closed;
                break;
            }
            travelled += taken;
            previous = Some((next.point - at.point, taken));
            out.points.push(next.point);
            out.on_a.push(next.on_a);
            out.on_b.push(next.on_b);
            at = next;
        }
        Ok(out)
    }
}

/// Trace the tangential contact of two surfaces through a seed.
///
/// The seed need only be near the contact: it is first corrected onto it.
/// The trace walks both ways from there (see the module documentation for
/// the predictor and the corrector) and stops where the contact closes,
/// runs off either surface's domain, or ends: where the surfaces part by
/// more than a hundred confusion distances, where their normals part by
/// more than a branch point's sine, or where the contact has no direction
/// to follow (an isolated touch, a degenerate chart). Every point it
/// returns was measured against both conditions.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// settings are unusable, the surfaces cross at the seed rather than touch,
/// or the seed corrects to no contact: the surfaces come near there without
/// touching, or touch at an isolated point;
/// [`OgeomError::Cancelled`](ogeom_core::OgeomError::Cancelled) if the active
/// progress watch was cancelled while it ran.
pub fn trace_tangential(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    from: Contact,
    options: Marching,
    tol: Tolerances,
) -> OgeomResult<Traced> {
    ogeom_core::progress::finished(traced_tangentially(a, b, from, options, tol))
}

/// [`trace_tangential`], before the watch is asked whether it was
/// cancelled.
fn traced_tangentially(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    from: Contact,
    options: Marching,
    tol: Tolerances,
) -> OgeomResult<Traced> {
    options.validate()?;
    let (Some(ja), Some(jb)) = (jet(a, from.on_a, tol), jet(b, from.on_b, tol)) else {
        ogeom_bail!(
            Construction,
            "the seed cannot be evaluated on both surfaces"
        );
    };
    let sine = ja.n.cross(jb.n).magnitude();
    if sine > BRANCH_POINT_SINE {
        ogeom_bail!(
            Construction,
            "the surfaces cross here at sine {sine}; tangential tracing wants a contact"
        );
    }
    let longest = span(a).max(span(b)) / 16.0;
    let walk = Walk {
        a,
        b,
        options,
        accept: tol.confusion() * ACCEPT,
        longest,
        shortest: (longest * 1e-6).max(tol.confusion() * 10.0),
        tol,
    };
    let Some((along, _)) = contact_direction(&ja, &jb, None) else {
        ogeom_bail!(
            Construction,
            "the surfaces touch at an isolated point here, or osculate in every \
             direction: the contact has no direction to follow"
        );
    };
    let start = [from.on_a.0, from.on_a.1, from.on_b.0, from.on_b.1];
    let pin = Pin::Step {
        anchor: from.point,
        along,
        reach: 0.0,
    };
    let seed = match correct(a, b, start, ja.n.cross(along), pin, tol) {
        Some(c) if walk.holds(&c) => c.contact,
        Some(c) => ogeom_bail!(
            Construction,
            "the surfaces come within {} of each other here, at normal sine {}, \
             without touching",
            c.gap,
            c.sine
        ),
        None => ogeom_bail!(Construction, "the seed does not correct onto a contact"),
    };

    let ahead = walk.one_way(seed, 1.0)?;
    if ahead.stopped == Stopped::Closed {
        return Ok(Traced {
            points: ahead.points,
            on_a: ahead.on_a,
            on_b: ahead.on_b,
            stopped: Stopped::Closed,
        });
    }
    let behind = walk.one_way(seed, -1.0)?;
    // A backward half that closed is the whole loop as well, turned to run
    // the way the forward half set off.
    if behind.stopped == Stopped::Closed {
        return Ok(reversed(Traced {
            points: behind.points,
            on_a: behind.on_a,
            on_b: behind.on_b,
            stopped: Stopped::Closed,
        }));
    }
    let mut points = behind.points;
    let mut on_a = behind.on_a;
    let mut on_b = behind.on_b;
    points.reverse();
    on_a.reverse();
    on_b.reverse();
    points.pop();
    on_a.pop();
    on_b.pop();
    points.extend(ahead.points);
    on_a.extend(ahead.on_a);
    on_b.extend(ahead.on_b);
    let mut stopped = if ahead.stopped == Stopped::RanOut || behind.stopped == Stopped::RanOut {
        Stopped::RanOut
    } else if ahead.stopped == Stopped::Stalled || behind.stopped == Stopped::Stalled {
        Stopped::Stalled
    } else {
        Stopped::LeftTheDomain
    };
    // A loop cut at the seam of a patch that closes on itself without
    // being periodic: both walks end on the seam, each landed on it, and
    // where the contact meets itself across the seam they land on one
    // point. Ends further apart than the chord are a contact that breaks
    // at the seam, and joining them would claim a loop that is not there.
    if stopped == Stopped::LeftTheDomain && points.len() > 3 {
        let gap = points[0].distance(points[points.len() - 1]);
        if gap <= options.chord.max(tol.confusion() * 10.0) {
            if gap <= tol.confusion() {
                points.pop();
                on_a.pop();
                on_b.pop();
            }
            points.push(points[0]);
            on_a.push(on_a[0]);
            on_b.push(on_b[0]);
            stopped = Stopped::Closed;
        }
    }
    Ok(Traced {
        points,
        on_a,
        on_b,
        stopped,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use ogeom_geom::{CylinderSurface, PlaneSurface, SphereSurface, TorusSurface};
    use ogeom_math::{Cylinder, Direction, Frame, Plane, Sphere, Torus};

    const T: Tolerances = Tolerances::millimetres();

    fn ball(radius: f64) -> SurfaceGeometry {
        SphereSurface::new(Sphere::centred(Point::ORIGIN, radius, T).unwrap()).into()
    }

    /// The parameters of a point on a surface, by a coarse search refined
    /// by projection.
    fn locate(surface: &SurfaceGeometry, p: Point) -> (f64, f64) {
        let ((ua, ub), (va, vb)) = surface.domain();
        let mut best = ((ua, va), f64::INFINITY);
        for i in 0..=32 {
            for j in 0..=32 {
                let u = ua + (ub - ua) * f64::from(i) / 32.0;
                let v = va + (vb - va) * f64::from(j) / 32.0;
                let d = surface.point_at(u, v, T).unwrap().distance(p);
                if d < best.1 {
                    best = ((u, v), d);
                }
            }
        }
        crate::march::nearest_on(surface, best.0, p, T).unwrap().0
    }

    fn seed(a: &SurfaceGeometry, b: &SurfaceGeometry, p: Point) -> Contact {
        Contact {
            on_a: locate(a, p),
            on_b: locate(b, p),
            point: p,
        }
    }

    #[test]
    fn a_ball_on_a_plane_touches_at_a_point_and_is_refused() {
        // The second forms differ by the same amount in every direction:
        // no direction is the contact's, because the contact is a point.
        let floor: SurfaceGeometry = PlaneSurface::over(
            Plane::through(
                Point::new(0.6, 0.0, 0.8),
                Direction::new(Vector::new(0.6, 0.0, 0.8), T).unwrap(),
            ),
            (-4.0, 4.0),
            (-4.0, 4.0),
        )
        .unwrap()
        .into();
        let ball = ball(1.0);
        let at = Point::new(0.6, 0.0, 0.8);
        let err = trace_tangential(
            &floor,
            &ball,
            seed(&floor, &ball, at),
            Marching::default(),
            T,
        )
        .unwrap_err();
        assert!(err.to_string().contains("isolated point"), "{err}");
    }

    /// A drum of radius `drum` about the z axis, 10 tall, and a torus of
    /// radii 2 and 1 about a parallel axis 9 off it at height 6, whose
    /// outer equator meets the drum at one point.
    fn torus_touching(drum: f64) -> (SurfaceGeometry, SurfaceGeometry, Point) {
        let wall: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, drum, T).unwrap(), (0.0, 10.0))
                .unwrap()
                .into();
        let at = Frame::new(Point::new(9.0, 0.0, 6.0), Direction::Z, Direction::X, T).unwrap();
        let band: SurfaceGeometry = TorusSurface::new(Torus::new(at, 2.0, 1.0, T).unwrap()).into();
        (wall, band, Point::new(drum, 0.0, 6.0))
    }

    #[test]
    fn a_touch_whose_second_forms_differ_definitely_is_isolated_and_decided_there() {
        // Inside a drum of 12 the torus bends a quarter more than the
        // drum round it and 1 more down it: the forms differ by 1/4 and 1,
        // a ratio at the walk's own bound, and the walk is read once at
        // the touch. Outside a drum of 6 they differ by 1/2 and 1, and no
        // walk starts. Points within the confusion distance of both lie
        // within 13.2 √(ε/κ) of the touch. Marched at the default chord, a
        // branch end may be carried 2400 chords onto a touch, further than
        // the bounds hold the forms definite, and no touch is isolated.
        let fine = Marching {
            chord: 1e-5,
            ..Marching::default()
        };
        for (drum, kappa) in [(12.0, 0.25), (6.0, 0.5)] {
            let (wall, band, at) = torus_touching(drum);
            let from = seed(&wall, &band, at);
            assert!(isolated_touch(&wall, &band, from, Marching::default(), T).is_none());
            let touch = isolated_touch(&wall, &band, from, fine, T).unwrap();
            assert!(touch.at.point.distance(at) < 1e-6, "{:?}", touch.at.point);
            let reach = (4.0 * core::f64::consts::SQRT_2 + 56.0_f64.sqrt())
                * (T.confusion() / kappa).sqrt();
            assert!(
                (touch.reach - reach).abs() < 1e-6 * reach,
                "{}",
                touch.reach
            );
            let walked = trace_tangential(&wall, &band, touch.at, fine, T);
            assert_eq!(touch.walks, walked.is_ok(), "drum {drum}: {walked:?}");
            if drum < 10.0 {
                assert!(!touch.walks);
            }
            for p in walked.map(|w| w.points).unwrap_or_default() {
                for s in [&wall, &band] {
                    let off = ogeom_geom::project_on_surface(s, p, 16, T)
                        .unwrap()
                        .distance;
                    assert!(off <= T.confusion() * ACCEPT, "{off}");
                }
            }
        }
        // A ball on a plane, touching it off the ball's poles: the forms
        // differ alike in every direction.
        let at = Point::new(0.6, 0.0, 0.8);
        let floor: SurfaceGeometry = PlaneSurface::over(
            Plane::through(at, Direction::new(Vector::new(0.6, 0.0, 0.8), T).unwrap()),
            (-4.0, 4.0),
            (-4.0, 4.0),
        )
        .unwrap()
        .into();
        let ball = ball(1.0);
        let touch = isolated_touch(&floor, &ball, seed(&floor, &ball, at), fine, T).unwrap();
        assert!(!touch.walks);
    }

    #[test]
    fn a_plane_cutting_a_ball_shallowly_is_a_crossing_not_a_touch() {
        // A plane 1e-3 into a ball of 3 cuts a circle of radius 0.077: the
        // separation is least, nought, all along it, and the forms there
        // differ definitely, but the surfaces cross at a sine of 0.026 and
        // the circle is a section to trace.
        let ball: SurfaceGeometry =
            SphereSurface::new(Sphere::centred(Point::ORIGIN, 3.0, T).unwrap()).into();
        let lid: SurfaceGeometry = PlaneSurface::over(
            Plane::through(Point::new(0.0, 0.0, 2.999), Direction::Z),
            (-4.0, 4.0),
            (-4.0, 4.0),
        )
        .unwrap()
        .into();
        let rim = (3.0_f64 * 3.0 - 2.999 * 2.999).sqrt();
        let at = Point::new(rim * 0.6, rim * 0.8, 2.999);
        let fine = Marching {
            chord: 1e-5,
            ..Marching::default()
        };
        assert!(isolated_touch(&ball, &lid, seed(&ball, &lid, at), fine, T).is_none());
    }

    #[test]
    fn a_drum_lying_on_a_plane_touches_along_a_line_not_at_a_point() {
        // The forms differ by the drum's 1 round it and nothing along it:
        // singular, so no point of the line is an isolated touch.
        let floor: SurfaceGeometry = PlaneSurface::over(
            Plane::through(Point::ORIGIN, Direction::Z),
            (-8.0, 8.0),
            (-8.0, 8.0),
        )
        .unwrap()
        .into();
        let along = Frame::new(Point::new(0.0, 0.0, 1.0), Direction::X, Direction::Y, T).unwrap();
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(along, 1.0, T).unwrap(), (-3.0, 3.0))
                .unwrap()
                .into();
        let at = Point::new(0.5, 0.0, 0.0);
        assert!(
            isolated_touch(
                &floor,
                &drum,
                seed(&floor, &drum, at),
                Marching {
                    chord: 1e-5,
                    ..Marching::default()
                },
                T
            )
            .is_none()
        );
        // The section is still the line the drum rests on.
        use ogeom_geom::Curve3d as _;
        let crate::SurfaceIntersection::Along(curves) =
            crate::intersect_surfaces(&floor, &drum, crate::IntersectOptions::default(), T)
                .unwrap()
        else {
            panic!("a drum resting on a plane meets it along no curve");
        };
        assert_eq!(curves.len(), 1);
        let (t0, t1) = curves[0].curve.domain();
        for k in 0..=8 {
            let p = curves[0]
                .curve
                .point_at(t0 + (t1 - t0) * f64::from(k) / 8.0, T)
                .unwrap();
            assert!(
                p.y.abs() <= T.confusion() && p.z.abs() <= T.confusion(),
                "{p:?}"
            );
        }
    }

    #[test]
    fn a_ball_short_of_its_drum_is_refused_with_the_gap() {
        // A unit ball in a drum a thousandth wider: the closest approach is
        // the equator, a curve, but the surfaces never meet along it.
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 1.001, T).unwrap(), (-2.0, 2.0))
                .unwrap()
                .into();
        let ball = ball(1.0);
        let at = Point::new(1.0005, 0.0, 0.0);
        let err = trace_tangential(&drum, &ball, seed(&drum, &ball, at), Marching::default(), T)
            .unwrap_err();
        assert!(err.to_string().contains("without touching"), "{err}");
    }

    /// A strip resting on the unit drum along a curve that goes once round
    /// and climbs `rise` as it goes: `γ(u) + v (e_θ(u) + z)`, where `γ` is
    /// the exact rational circle lifted to a height growing from zero to
    /// `rise`, and `e_θ` the drum's own direction round. Its rulings lie in
    /// the drum's tangent plane along `γ` and outside the drum off it, so
    /// the two touch along `γ` and nowhere cross. The strip's chart is
    /// closed but not periodic in `u`: where `rise` is zero its two ends
    /// meet, and otherwise the contact breaks at its seam by `rise`.
    fn ramp(rise: f64) -> SurfaceGeometry {
        use ogeom_geom::BSplineSurface;
        use ogeom_math::{ControlGrid, KnotVector, Weighted};
        let corners = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let mut grid = Vec::new();
        for (i, (x, y)) in corners.into_iter().enumerate() {
            let weight = if i % 2 == 0 {
                1.0
            } else {
                core::f64::consts::FRAC_1_SQRT_2
            };
            #[allow(clippy::cast_precision_loss)]
            let on = Point::new(x, y, rise * i as f64 / 8.0);
            let rule = Vector::new(-y, x, 1.0);
            for v in [-0.5, 0.5] {
                grid.push(Weighted::new(on + rule * v, weight, T).unwrap());
            }
        }
        BSplineSurface::rational(
            KnotVector::new(
                vec![
                    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
                ],
                2,
            )
            .unwrap(),
            KnotVector::new(vec![-0.5, -0.5, 0.5, 0.5], 1).unwrap(),
            ControlGrid::new(grid, 9, 2).unwrap(),
        )
        .unwrap()
        .into()
    }

    /// How far `p` stands from the strip's line of contact, `v = 0`, at its
    /// own angle round the drum, the seam's point counted on both sides.
    /// The angle round grows with `u`, so the contact's point at an angle
    /// is found by bisection.
    fn off_contact(strip: &SurfaceGeometry, p: Point) -> f64 {
        let tau = core::f64::consts::TAU;
        let on = |u: f64| strip.point_at(u, 0.0, T).unwrap();
        let angle = p.y.atan2(p.x).rem_euclid(tau);
        [angle, angle + tau]
            .into_iter()
            .filter(|a| *a <= tau)
            .map(|a| {
                let (mut lo, mut hi) = (0.0, 1.0);
                for _ in 0..60 {
                    let u = f64::midpoint(lo, hi);
                    let q = on(u);
                    if q.y.atan2(q.x).rem_euclid(tau) < a {
                        lo = u;
                    } else {
                        hi = u;
                    }
                }
                p.distance(on(f64::midpoint(lo, hi)))
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// A contact closes only through a step it solved. A strip resting on a
    /// drum along a contact that climbs 0.004 round the drum and breaks by
    /// that at the strip's seam is traced open, from a seed on the seam,
    /// beside it on either side, or away from it: closed, its last chord
    /// would jump the break and miss the contact by half of it. Every chord
    /// of what comes back keeps to the contact, and it runs the whole way
    /// round, seam to seam. Where the contact does meet itself across the
    /// seam, it still closes.
    #[test]
    fn a_contact_closes_only_through_a_step_it_solved() {
        let chord = 1e-4;
        let options = Marching {
            chord,
            ..Marching::default()
        };
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 1.0, T).unwrap(), (-2.0, 2.0))
                .unwrap()
                .into();
        let starts = [0.0, 1e-4, 0.3, 0.9999, 1.0];
        for (rise, closed) in [(0.004, false), (0.0, true)] {
            let strip = ramp(rise);
            for u in starts {
                let p = strip.point_at(u, 0.0, T).unwrap();
                let from = Contact {
                    on_a: locate(&drum, p),
                    on_b: (u, 0.0),
                    point: p,
                };
                let traced = trace_tangential(&drum, &strip, from, options, T).unwrap();
                if closed {
                    assert_eq!(
                        traced.stopped,
                        Stopped::Closed,
                        "from {u}: a contact met across the seam is a loop"
                    );
                } else {
                    assert_eq!(
                        traced.stopped,
                        Stopped::LeftTheDomain,
                        "from {u}: a contact broken at the seam is not a loop"
                    );
                    let (first, last) = (traced.on_b[0].0, traced.on_b[traced.on_b.len() - 1].0);
                    assert!(
                        first.min(last) <= 1e-9 && first.max(last) >= 1.0 - 1e-9,
                        "from {u}: the whole way round, seam to seam: {first} to {last}"
                    );
                }
                for pair in traced.points.windows(2) {
                    let miss = off_contact(&strip, pair[0] + (pair[1] - pair[0]) * 0.5);
                    assert!(
                        miss <= chord,
                        "rise {rise}, from {u}: the chord {:?} to {:?} misses the contact by \
                         {miss:e}",
                        pair[0],
                        pair[1]
                    );
                }
            }
        }
    }

    #[test]
    fn a_ball_in_its_drum_is_traced_on_the_contact_conditions() {
        // Every point the trace returns meets the conditions it was
        // corrected onto: on both surfaces, normals agreeing.
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 1.0, T).unwrap(), (-2.0, 2.0))
                .unwrap()
                .into();
        let ball = ball(1.0);
        let at = Point::new(0.6, 0.8, 0.0);
        let traced =
            trace_tangential(&drum, &ball, seed(&drum, &ball, at), Marching::default(), T).unwrap();
        assert_eq!(traced.stopped, Stopped::Closed);
        for (i, p) in traced.points.iter().enumerate() {
            let (ja, jb) = (
                jet(&drum, traced.on_a[i], T).unwrap(),
                jet(&ball, traced.on_b[i], T).unwrap(),
            );
            assert!(ja.p.distance(*p) <= 1e-12 && jb.p.distance(*p) <= 1e-9);
            assert!(ja.n.cross(jb.n).magnitude() <= 1e-9);
            assert!(p.z.abs() <= 1e-9 && (p.x.hypot(p.y) - 1.0).abs() <= 1e-9);
        }
    }
}
