//! Majorants for derivatives, not finite differences of frame samples.
//! An entry k bounds |f^(k)| / k! on a complete span, so Leibniz's rule
//! is just convolution. Orders through five give the fourth derivative of
//! the spin rate, needed only for rotation-minimizing transport.

use super::*;

type Jet = [f64; 6];

fn product(a: &Jet, b: &Jet, k: usize) -> f64 {
    (0..=k).map(|i| a[i] * b[k - i]).sum()
}

fn derivative(a: &Jet) -> Jet {
    [a[1], 2.0 * a[2], 3.0 * a[3], 4.0 * a[4], 5.0 * a[5], 0.0]
}

/// v = q n, |n| = 1. q' = n.v'. Resolve the kth coefficient of v
/// perpendicular to n, and use n.n = 1 for the parallel component.
fn normalized(v: Jet, lower: f64) -> (Jet, Jet) {
    let mut q = [0.0; 6];
    let mut n = [0.0; 6];
    q[0] = v[0];
    n[0] = 1.0;
    for k in 1..6 {
        q[k] = product(&n, &derivative(&v), k - 1) / ORDER[k];
        let mut lateral = v[k];
        let mut along = 0.0;
        for i in 1..k {
            lateral += q[i] * n[k - i];
            along += n[i] * n[k - i];
        }
        n[k] = (lateral / lower).hypot(along / 2.0);
    }
    (q, n)
}

const ORDER: Jet = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
const FACT: Jet = [1.0, 1.0, 2.0, 6.0, 24.0, 120.0];

struct Span {
    from: f64,
    to: f64,
    velocity: Jet,
    /// Where the span, on a periodic spline's last piece, meets the seam,
    /// with that piece's own point and first two derivatives there: the
    /// walk's station at the seam is the first piece's, and the span's
    /// bounds hold for its own piece only.
    seam: Option<(f64, [Vector; 3])>,
}

/// Derivative control polygons of each polynomial piece, taken from the
/// curve's own Bézier decomposition: the poles of an unclamped or periodic
/// knot vector are no piece's Bézier poles. A periodic curve repeats its
/// pieces a period on. Each bound holds over its whole piece, so over any
/// part of it the walk covers. With a cylindrical chart, bound the planar
/// rotation by differentiating exp(i u)' = i u' exp(i u).
fn spline_spans(
    s: &BSplineCurve,
    periodic: bool,
    cylinder: Option<f64>,
    path: &Path,
) -> OgeomResult<Vec<Span>> {
    if s.is_rational() {
        ogeom_bail!(
            Construction,
            "a rational spine has no polynomial sweep bound"
        );
    }
    let (given_from, given_end) = (path.start.min(path.end), path.start.max(path.end));
    let degree = s.knots().degree();
    let (a, b) = s.knots().domain();
    let period = b - a;
    // Evaluation takes a parameter this near the domain's end as on it,
    // so the walk clamps there and its ends keep their given values.
    let slack = path
        .tol
        .parametric()
        .max(a.abs().max(b.abs()) * 4.0 * f64::EPSILON);
    let (from, end) = if periodic {
        if given_end - given_from > period + slack {
            ogeom_bail!(
                Construction,
                "a certified sweep along a periodic spine covers at most one period"
            );
        }
        (given_from, given_end.min(given_from + period))
    } else {
        if given_from < a - slack || given_end > b + slack {
            ogeom_bail!(Construction, "the spine runs past its spline's domain");
        }
        (given_from.max(a), given_end.min(b))
    };
    let pieces = ogeom_math::bspline::to_bezier_segments(s.knots(), s.control_points(), path.tol)?;
    let first = if periodic {
        ((from - a) / period).floor()
    } else {
        0.0
    };
    let mut spans = Vec::new();
    let mut lo = from;
    // One period covers the walk from its first piece, a second its rest.
    'walk: for turn in [first, first + 1.0] {
        let shift = turn * period;
        for (index, piece) in pieces.iter().enumerate() {
            let ((x, y), poles) = piece;
            let hi = (y + shift).min(end);
            if hi <= lo {
                continue;
            }
            if lo > from && s.knots().multiplicity_of(*x) + 2 > degree {
                ogeom_bail!(Construction, "a certified spline spine needs C2 joins");
            }
            let seam = (periodic && index == pieces.len() - 1 && hi == y + shift)
                .then(|| end_jet(poles, y - x));
            spans.push(Span {
                from: lo,
                to: hi,
                velocity: piece_bounds(poles, y - x, degree, cylinder)?,
                seam: seam.map(|jet| (hi, jet)),
            });
            lo = hi;
            if lo >= end {
                break 'walk;
            }
        }
    }
    if lo < end {
        ogeom_bail!(Construction, "cannot isolate a polynomial spine span");
    }
    if let Some(span) = spans.first_mut() {
        span.from = given_from;
    }
    if let Some(span) = spans.last_mut() {
        span.to = given_end;
    }
    if path.sign() < 0.0 {
        spans.reverse();
        for s in &mut spans {
            std::mem::swap(&mut s.from, &mut s.to);
        }
    }
    Ok(spans)
}

/// A polynomial Bézier piece's point and first two derivatives at its
/// end, from its last three poles.
fn end_jet(poles: &[ogeom_math::Weighted<Point>], width: f64) -> [Vector; 3] {
    let n = poles.len() - 1;
    let at = |i: usize| poles[n - i.min(n)].point().to_vector();
    #[allow(clippy::cast_precision_loss)]
    let degree = n as f64;
    let d1 = (at(0) - at(1)) * (degree / width);
    let d2 = if n >= 2 {
        (at(0) - at(1) * 2.0 + at(2)) * (degree * (degree - 1.0) / (width * width))
    } else {
        Vector::ZERO
    };
    [at(0), d1, d2]
}

/// The velocity jet of one Bézier piece of parameter length `width`.
fn piece_bounds(
    poles: &[ogeom_math::Weighted<Point>],
    width: f64,
    degree: usize,
    cylinder: Option<f64>,
) -> OgeomResult<Jet> {
    let mut poly: Vec<_> = poles.iter().map(|w| w.point().to_vector()).collect();
    let mut velocity = [0.0_f64; 6];
    let mut height = [0.0_f64; 6];
    for k in 0..degree.min(6) {
        let scale = f64::from(
            u32::try_from(degree - k)
                .map_err(|_| ogeom_core::ogeom_err!(Construction, "spine degree too high"))?,
        ) / width;
        for i in 0..degree - k {
            poly[i] = (poly[i + 1] - poly[i]) * scale;
            let d = poly[i] / FACT[k];
            if cylinder.is_some() {
                velocity[k] = velocity[k].max(d.x.abs());
                height[k] = height[k].max(d.y.abs());
            } else {
                velocity[k] = velocity[k].max(d.magnitude());
            }
        }
    }
    if let Some(r) = cylinder {
        let u = velocity;
        let mut radial = [0.0; 6];
        radial[0] = r;
        for k in 0..6 {
            let planar = product(&u, &radial, k);
            velocity[k] = planar.hypot(height[k]);
            if k < 5 {
                radial[k + 1] = planar / ORDER[k + 1];
            }
        }
    }
    Ok(velocity)
}

fn spans(path: &Path) -> OgeomResult<Vec<Span>> {
    let speed = path.curve.d1_at(path.start, path.tol)?.magnitude();
    let (radius, rate) = match &path.curve {
        Curve::Line(_) => (0.0, 0.0),
        Curve::Circle(c) => (c.circle().radius(), 1.0),
        Curve::Helix(h) if h.taper() == 0.0 => (h.radius(), 1.0),
        Curve::BSpline(s) => return spline_spans(s, s.is_periodic(), None, path),
        Curve::OnSurface(c) => {
            let SurfaceGeometry::Cylinder(cyl) = c.surface() else {
                ogeom_bail!(
                    Construction,
                    "no sweep derivative bound for this surface curve"
                );
            };
            let r = cyl.cylinder().radius();
            match c.pcurve() {
                PlanarCurve::Line(line) => (r, line.d1_at(path.start, path.tol)?.x.abs()),
                PlanarCurve::BSpline(s) => {
                    let control = s
                        .control_points()
                        .iter()
                        .map(|w| {
                            let p = w.point();
                            ogeom_math::Weighted::new(Point::new(p.x, p.y, 0.0), w.weight, path.tol)
                        })
                        .collect::<OgeomResult<_>>()?;
                    return spline_spans(
                        &BSplineCurve::rational(s.knots().clone(), control)?,
                        false,
                        Some(r),
                        path,
                    );
                }
                _ => ogeom_bail!(
                    Construction,
                    "no sweep derivative bound for this chart curve"
                ),
            }
        }
        _ => ogeom_bail!(Construction, "no certified derivative bound for this spine"),
    };
    let mut velocity = [speed; 6];
    let mut next = radius * rate;
    for k in 1..6 {
        next *= rate;
        velocity[k] = next / FACT[k];
    }
    Ok(vec![Span {
        from: path.start,
        to: path.end,
        velocity,
        seam: None,
    }])
}

#[derive(Clone, Copy)]
pub(super) struct Pose {
    pub p: Point,
    pub x: Vector,
    pub y: Vector,
}

impl Pose {
    pub fn apply(self, (x, y): (f64, f64)) -> Point {
        self.p + self.x * x + self.y * y
    }
}

pub(super) struct Fit {
    pub poses: Vec<Pose>,
    pub breaks: Vec<f64>,
    pub error: f64,
}

#[derive(Clone, Copy)]
struct Station {
    pose: Pose,
    t: Vector,
    dt: Vector,
    speed: f64,
    spin: f64,
}

impl Station {
    fn turn(self, angle: f64) -> Pose {
        let (s, c) = angle.sin_cos();
        let x = self.pose.x * c + self.pose.y * s;
        Pose {
            p: self.pose.p,
            x,
            y: self.t.cross(x),
        }
    }

    fn handle(self, pose: Pose, h: f64, spin: f64) -> Pose {
        let w = (self.t.cross(self.dt) + self.t * spin) * h;
        Pose {
            p: pose.p + self.t * (self.speed * h),
            x: pose.x + w.cross(pose.x),
            y: pose.y + w.cross(pose.y),
        }
    }
}

fn station(path: &Path, u: f64, guide: Guide) -> OgeomResult<Station> {
    let d = path.curve.derivatives_at(u, 2, path.tol)?;
    station_of(path, [path.at(u)?.to_vector(), d[1], d[2]], guide)
}

/// The station of a spine point and its first two derivatives.
fn station_of(path: &Path, d: [Vector; 3], guide: Guide) -> OgeomResult<Station> {
    let p = Point::from_vector(d[0]);
    let speed = d[1].magnitude();
    if speed <= path.tol.confusion() {
        ogeom_bail!(Construction, "degenerate spine tangent in sweep frame");
    }
    let t = d[1] * (path.sign() / speed);
    let dt = (d[2] - t * t.dot(d[2])) / speed;
    let (v, dv) = match guide {
        Guide::Binormal(b) => (b.cross(t), b.cross(dt)),
        Guide::Radial(c) => {
            let f = c.frame();
            let z = f.z().vector();
            let r = p - f.origin();
            (r - z * r.dot(z), (t - z * t.dot(z)) * speed)
        }
        Guide::Transport => unreachable!("transport uses a local binormal chart"),
    };
    let m = v.magnitude();
    if m <= path.tol.angular() {
        ogeom_bail!(Construction, "spine tangent parallel to the binormal");
    }
    let y = t.cross(v / m);
    let y = y / y.magnitude();
    let x = y.cross(t);
    Ok(Station {
        pose: Pose { p, x, y },
        t,
        dt,
        speed,
        spin: dv.dot(y) / m,
    })
}

struct Step {
    a: Station,
    b: Station,
    h: f64,
    end: f64,
    velocity: Jet,
    speed: Jet,
    tangent: Jet,
    spin: Jet,
    length: f64,
    roll: f64,
    jump: Option<Jump>,
}

/// How far a step's station at a periodic spine's seam, the first piece's,
/// stands from the one its own piece ends at: each a norm of the difference
/// of the two stations' parts, or the greater of their sizes.
struct Jump {
    /// The point's.
    point: f64,
    /// The section frame's, both axes together.
    frame: f64,
    /// The unit tangent's.
    tangent: f64,
    /// The velocity's.
    velocity: f64,
    /// The speed's.
    speed: f64,
    /// The tangent's turn, T cross T'.
    turn: f64,
    /// The spin's.
    spin: f64,
    /// The larger turn, spin and speed.
    sizes: (f64, f64, f64),
}

impl Jump {
    fn between(x: &Station, y: &Station) -> Self {
        let turn = |s: &Station| s.t.cross(s.dt);
        Self {
            point: x.pose.p.distance(y.pose.p),
            frame: (x.pose.x - y.pose.x)
                .magnitude()
                .hypot((x.pose.y - y.pose.y).magnitude()),
            tangent: (x.t - y.t).magnitude(),
            velocity: (x.t * x.speed - y.t * y.speed).magnitude(),
            speed: (x.speed - y.speed).abs(),
            turn: (turn(x) - turn(y)).magnitude(),
            spin: (x.spin - y.spin).abs(),
            sizes: (
                turn(x).magnitude().max(turn(y).magnitude()),
                x.spin.abs().max(y.spin.abs()),
                x.speed.max(y.speed),
            ),
        }
    }
}

/// A lower bound on each divisor over the interval comes from its midpoint
/// value minus a derivative bound times the half width. Subdivide on doubt.
fn step(path: &Path, span: &Span, u: f64, v: f64) -> OgeomResult<Option<Step>> {
    let h = (v - u).abs();
    let mid = f64::midpoint(u, v);
    let mid_jet = path.curve.derivatives_at(mid, 2, path.tol)?;
    let d = mid_jet[1];
    let mut velocity = span.velocity;
    // Across a tight bend the largest acceleration on the polynomial
    // span need not coincide with the slowest point. Localize it using
    // h/2 times the jerk bound (the quadratic coefficient is jerk/2).
    velocity[1] = velocity[1].min(mid_jet[2].magnitude() + h * velocity[2]);
    let lower = d.magnitude() - velocity[1] * h / 2.0;
    if lower <= path.tol.confusion() {
        return Ok(None);
    }
    velocity[0] = velocity[0].min(d.magnitude() + velocity[1] * h / 2.0);
    let (speed, tangent) = normalized(velocity, lower);
    let guide = match path.guide {
        Guide::Transport => Guide::Binormal(frames::default_start_normal(d / d.magnitude())),
        g => g,
    };
    let normal = match guide {
        Guide::Binormal(b) => {
            let least = b.cross(d).magnitude() - velocity[1] * h / 2.0;
            if least <= path.tol.angular() * velocity[0] {
                return Ok(None);
            }
            normalized(velocity, least).1
        }
        Guide::Radial(c) => {
            let mut n = [1.0; 6];
            for k in 1..6 {
                n[k] = velocity[k - 1] / (ORDER[k] * c.radius());
            }
            n
        }
        Guide::Transport => unreachable!(),
    };
    let binormal = std::array::from_fn(|k| product(&tangent, &normal, k));
    let spin = std::array::from_fn(|k| product(&derivative(&normal), &binormal, k));
    let a = station(path, u, guide)?;
    let b = station(path, v, guide)?;
    let m = station(path, mid, guide)?;
    let length = h * (a.speed + 4.0 * m.speed + b.speed) / 6.0;
    let roll = h * (a.spin + 4.0 * m.spin + b.spin) / 6.0;
    let jump = match span.seam {
        Some((at, jet)) if at == u || at == v => {
            let own = station_of(path, jet, guide)?;
            Some(Jump::between(&own, if at == v { &b } else { &a }))
        }
        _ => None,
    };
    Ok(Some(Step {
        a,
        b,
        h,
        end: v,
        velocity,
        speed,
        tangent,
        spin,
        length,
        roll,
        jump,
    }))
}

/// Each section lies in a plane. To exclude a second visit to any plane
/// in a step, show that *every* trajectory advances along its normal from
/// that step onward, up to the target step. Beyond the first failed test,
/// require disjoint enclosing balls instead. Test the fit as well as the law.
struct Reach {
    centre: Point,
    radius: f64,
    t: Vector,
    tilt: f64,
    advance: f64,
    transverse: f64,
}

impl Reach {
    fn new(step: &Step, cubic: &[Pose; 4], r: f64, spin: f64, error: f64) -> Self {
        let t = step.a.t;
        let h = step.h;
        let k = step.tangent[1];
        // A rotating offset loses at most r |T'| along T. Spin acts
        // across T. Project both components onto the step's initial axes
        // using |T(u) - T(0)| <= h k.
        let mut transverse = (step.speed[0] + r * k) * h * k + r * spin;
        let mut advance = step.a.speed - h * step.velocity[1] - r * (k + spin * k * h);
        let mut tilt = h * k;
        for pair in cubic.windows(2) {
            let dc = (pair[1].p - pair[0].p) * (3.0 / h);
            let dx = (pair[1].x - pair[0].x) * (3.0 / h);
            let dy = (pair[1].y - pair[0].y) * (3.0 / h);
            advance = advance.min(dc.dot(t) - r * dx.dot(t).hypot(dy.dot(t)));
            transverse = transverse.max(
                dc.cross(t).magnitude()
                    + r * dx.cross(t).magnitude().hypot(dy.cross(t).magnitude()),
            );
        }
        // X cross Y is a convex combination of all control-pair crosses.
        // A ball of radius < 1 about T excludes zero; normalization can
        // at most double the distance to T.
        for x in cubic {
            for y in cubic {
                tilt = tilt.max(2.0 * (x.x.cross(y.y) - t).magnitude());
            }
        }
        Self {
            centre: step.a.pose.p,
            radius: r + error + h * step.speed[0],
            t,
            tilt,
            advance,
            transverse,
        }
    }
}

fn separated(steps: &[Reach], eps: f64) -> bool {
    for (i, first) in steps.iter().enumerate() {
        let mut advancing = true;
        for next in &steps[i..] {
            // For unit normals at distance d the cosine is 1-d²/2
            // and the sine at most d. Only the transverse speed costs
            // a first-order loss in the direction of the earlier normal.
            let d = first.tilt + (first.t - next.t).magnitude();
            let cosine = 1.0 - d * d / 2.0;
            advancing &= cosine > 0.0 && next.advance * cosine > next.transverse * d;
            if !advancing && first.centre.distance(next.centre) <= first.radius + next.radius + eps
            {
                return false;
            }
        }
    }
    true
}

/// The rate vector of a transported section is T cross T' plus the
/// prescribed spin about T. Compose the cubic twist with arc length, then
/// bound each derivative of a rotating unit offset by E' = omega cross E.
fn rates(s: &Step, transport: bool, length: f64, [d1, d2, d3]: [f64; 3]) -> (Jet, Jet) {
    let q = s.speed.map(|v| v / length);
    let mut spin = if transport { [0.0; 6] } else { s.spin };
    spin[0] = spin[0].min(s.a.spin.abs() + s.h * spin[1]);
    spin[0] += d1 * q[0];
    spin[1] += d1 * q[1] + d2 * q[0].powi(2);
    spin[2] += d1 * q[2] + 1.5 * d2 * q[0] * q[1] + 0.5 * d3 * q[0].powi(3);
    spin[3] +=
        d1 * q[3] + d2 * (4.0 * q[0] * q[2] / 3.0 + 0.5 * q[1].powi(2)) + d3 * q[0].powi(2) * q[1];
    let omega = std::array::from_fn(|k| {
        product(&s.tangent, &derivative(&s.tangent), k) + product(&s.tangent, &spin, k)
    });
    let mut e = [1.0; 6];
    for k in 1..=4 {
        e[k] = product(&omega, &e, k - 1) / ORDER[k];
    }
    (spin, e)
}

fn interpolate(
    path: &Path,
    steps: &[Step],
    twist: &Ramp,
    (slopes, knots): ([f64; 3], &[f64]),
    r: f64,
    target: f64,
) -> OgeomResult<Attempt> {
    let transport = matches!(path.guide, Guide::Transport);
    let mut length = 0.0;
    let mut length_err = 0.0;
    let mut roll_err = 0.0;
    for s in steps {
        length += s.length;
        // One Simpson panel: h^5 max |f''''| / 2880, jet stores f''''/24.
        let factor = s.h.powi(5) / 120.0;
        length_err += factor * s.speed[4];
        if transport {
            roll_err += factor * s.spin[4];
        }
        // A station at a periodic spine's seam is the next piece's: the
        // panel reads its speed and spin there instead of its own piece's.
        if let Some(j) = &s.jump {
            length_err += s.h * j.speed / 6.0;
            if transport {
                roll_err += s.h * j.spin / 6.0;
            }
        }
    }
    let least = length - length_err;
    if least <= path.tol.confusion() {
        return Ok(Attempt::Distance);
    }
    // Both prefix and total length can err by length_err. Rotation matrices
    // move a unit vector by at most the absolute angular error.
    let share_err = 2.0 * length_err / least;
    let angle_err = roll_err + slopes[0] * share_err;
    let mut poses = Vec::with_capacity(3 * steps.len() + 1);
    let mut breaks = vec![0.0];
    let mut reach = Vec::with_capacity(steps.len());
    let mut run = 0.0;
    let mut error = 0.0_f64;
    let mut carried = steps[0].a.pose.x;
    // How far a transported frame may stand turned past a seam it crossed.
    let mut drift = 0.0_f64;
    for s in steps {
        let (u, v) = (run / length, (run + s.length) / length);
        let h = s.h;
        let (spin, e) = rates(s, transport, least, slopes);
        let seam = match &s.jump {
            Some(j) => seam_jump(j, transport, slopes[0] / least, h, r, target)?,
            None => (0.0, 0.0),
        };
        // Cubic Hermite remainder <= h^4 max |P''''| / 384, by scalar
        // projection on the error direction. Across a possible C1 twist
        // knot use the chord bound M2 h^2/8 plus the two Hermite handles
        // (each endpoint slope differs from the secant by <= M2 h/2).
        let interpolation = if knots
            .iter()
            .any(|&k| k > u - share_err && k < v + share_err)
        {
            (s.velocity[1] + 2.0 * r * e[2]) * h * h / 4.0
        } else {
            (s.velocity[3] * 6.0 + r * e[4] * 24.0) * h.powi(4) / 384.0
        };
        // The endpoint derivative also uses the approximate share and
        // total length. A handle runs h/3 along that derivative.
        let rate_err =
            s.speed[0] / least * (slopes[1] * share_err + slopes[0] * length_err / length);
        let bound = interpolation
            + r * (angle_err + drift + h / 3.0 * (e[1] * angle_err + rate_err))
            + seam.0;
        drift += seam.1;
        if !bound.is_finite() || bound > target {
            return Ok(Attempt::Distance);
        }
        error = error.max(bound);
        // In a local guide chart the RMF angle has derivative -N'.B.
        // Rebase at each join: no assumption of a single regular chart.
        let phase = if transport {
            carried.dot(s.a.pose.y).atan2(carried.dot(s.a.pose.x)) - s.roll
        } else {
            0.0
        };
        carried = s.b.turn(phase).x;
        let a = poses.last().copied().unwrap_or(s.a.pose);
        let b = s.b.turn(phase + twist.at(v));
        let rate = |at: Station, share: f64| {
            (if transport { 0.0 } else { at.spin }) + twist.slope_at(share) * at.speed / length
        };
        let cubic = [
            a,
            s.a.handle(a, h / 3.0, rate(s.a, u)),
            s.b.handle(b, -h / 3.0, rate(s.b, v)),
            b,
        ];
        reach.push(Reach::new(s, &cubic, r, spin[0], bound));
        if poses.is_empty() {
            poses.push(a);
        }
        poses.extend_from_slice(&cubic[1..]);
        breaks.push((s.end - path.start) / (path.end - path.start));
        run += s.length;
    }
    // Separation is only proved, never disproved: a coarse step may fail
    // where a finer one succeeds, so refine before refusing.
    Ok(if separated(&reach, path.tol.confusion()) {
        Attempt::Fit(Fit {
            poses,
            breaks,
            error,
        })
    } else {
        Attempt::Overlap
    })
}

/// How far a step's fit may move for its station at a periodic spine's
/// seam being the next piece's, and how far the frames after it may stand
/// turned for it, for a section of radius `r` and a twist rate of at most
/// `twist` per unit of speed.
///
/// The step's cubic is a convex combination of its four poses, and the
/// station enters two of them: its own pose, moved by the point's and the
/// frame's jumps, and its handle, a third of the step along the velocity
/// and turned by the frame's rotation rate, `T cross T'` plus the spin and
/// the twist about `T`, which moves by its parts' jumps. A transported
/// frame takes its turn from the station, which moves it by up to the
/// frame's jump and twice the tangent's, and carries that on. Refused by
/// name where the jump in position alone reaches `target`, which no finer
/// step can mend.
fn seam_jump(
    j: &Jump,
    transport: bool,
    twist: f64,
    h: f64,
    r: f64,
    target: f64,
) -> OgeomResult<(f64, f64)> {
    let (turn, spin, speed) = j.sizes;
    let frame = j.frame + if transport { 2.0 * j.tangent } else { 0.0 };
    let still = j.point + r * frame;
    if still.is_nan() || still >= target {
        ogeom_bail!(
            Construction,
            "a periodic spine tears at its seam: its pieces there move the section by \
             {still:.3e}, past the tolerance's {target:.3e}"
        );
    }
    let (rate, rate_jump) = if transport {
        (twist * speed, twist * j.speed)
    } else {
        (spin + twist * speed, j.spin + twist * j.speed)
    };
    let omega = turn + rate;
    let omega_jump = j.turn + j.tangent * rate + rate_jump;
    let handle = h / 3.0 * (j.velocity + r * (2.0 * omega_jump + omega * frame));
    Ok((still + handle, if transport { frame } else { 0.0 }))
}

enum Attempt {
    Fit(Fit),
    Distance,
    Overlap,
}

pub(super) fn fit(path: &Path, twist: &Ramp, radius: f64, target: f64) -> OgeomResult<Fit> {
    let spans = spans(path)?;
    let bounds = twist.twist_bounds()?;
    // Bound the size of the tensor net and the pairwise separation proof.
    const MAX_STEPS: usize = 4096;
    if target.is_nan() || target <= 0.0 {
        ogeom_bail!(Construction, "a sweep fit needs a positive distance target");
    }
    let mut n = 1_u32;
    let mut singular = false;
    let mut overlap = false;
    while spans.len() * n as usize <= MAX_STEPS {
        let mut steps = Vec::with_capacity(spans.len() * n as usize);
        singular = false;
        overlap = false;
        'spans: for span in &spans {
            let mut u = span.from;
            for i in 1..=n {
                let v = if i == n {
                    span.to
                } else {
                    span.from + (span.to - span.from) * f64::from(i) / f64::from(n)
                };
                if u == v {
                    ogeom_bail!(NotDone, "sweep subdivision exhausted parameter precision");
                }
                let Some(s) = step(path, span, u, v)? else {
                    singular = true;
                    break 'spans;
                };
                steps.push(s);
                u = v;
            }
        }
        if !singular {
            match interpolate(path, &steps, twist, bounds, radius, target)? {
                Attempt::Fit(fit) => return Ok(fit),
                Attempt::Overlap => overlap = true,
                Attempt::Distance => {}
            }
        }
        n *= 2;
    }
    if overlap {
        ogeom_bail!(
            Construction,
            "possible self-intersection of sweep: cannot separate section planes"
        );
    }
    if singular {
        ogeom_bail!(
            Construction,
            "degenerate sweep frame: stationary spine or tangent parallel to binormal"
        );
    }
    ogeom_bail!(
        NotDone,
        "cannot certify sweep distance {target} in {MAX_STEPS} spans"
    )
}
