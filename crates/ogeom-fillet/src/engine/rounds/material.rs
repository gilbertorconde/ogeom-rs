//! The material round an edge or a vertex once rounded, as half-spaces of its faces.

use super::*;

/// Face `fi`'s plane as a half-space, at `origin`, moved out by `rise`.
fn face_below(planar: &Planar, fi: usize, origin: Point, rise: f64) -> HalfSpaces {
    let normal = planar.faces[fi].normal;
    HalfSpaces::Below {
        normal,
        at: origin + normal * rise,
    }
}

/// A concave round's fill: the wedge between its two faces as far out as
/// its contact on each stands past the other's plane.
fn fill(planar: &Planar, seat: &Seat, section: &PlanarSection) -> HalfSpaces {
    let origin = planar.points[&seat.ends.0];
    let rise = |k: usize| {
        let other = section.contact(1 - k, 0.0) - section.crease(0.0);
        planar.faces[seat.faces[k]].normal.dot(other)
    };
    HalfSpaces::Every(vec![
        face_below(planar, seat.faces[0], origin, rise(0)),
        face_below(planar, seat.faces[1], origin, rise(1)),
    ])
}

/// The material along `seat`'s edge once rounded: inside both faces at a
/// convex edge; inside either, or the round's fill, at a concave one.
pub(super) fn edge_material(
    planar: &Planar,
    seat: &Seat,
    sections: &FastMap<Id, (PlanarSection, f64)>,
) -> HalfSpaces {
    let origin = planar.points[&seat.ends.0];
    let sides = vec![
        face_below(planar, seat.faces[0], origin, 0.0),
        face_below(planar, seat.faces[1], origin, 0.0),
    ];
    match sections.get(&seat.edge) {
        Some((section, _)) if !seat.convex => {
            let mut any = sides;
            any.push(fill(planar, seat, section));
            HalfSpaces::Any(any)
        }
        _ if seat.convex => HalfSpaces::Every(sides),
        _ => HalfSpaces::Any(sides),
    }
}

/// The material round a vertex of three faces once rounded, by its edges'
/// convexity: every face's side at a convex corner; with one concave edge,
/// the opposite face's side and either of the edge's (or its fill); with
/// two, the opposite face's side, or both of the convex edge's, or either
/// fill; with three, any face's side or fill.
pub(super) fn corner_material(
    planar: &Planar,
    sections: &FastMap<Id, (PlanarSection, f64)>,
    here: &[&Seat],
    round: &[usize],
    v: Id,
) -> HalfSpaces {
    let origin = planar.points[&v];
    let side = |fi: usize| face_below(planar, fi, origin, 0.0);
    let concave: Vec<&&Seat> = here.iter().filter(|s| !s.convex).collect();
    let fills: Vec<HalfSpaces> = concave
        .iter()
        .filter_map(|s| {
            sections
                .get(&s.edge)
                .map(|(section, _)| fill(planar, s, section))
        })
        .collect();
    // The face round `v` the edge `seat` does not bound.
    let opposite = |seat: &Seat| round.iter().copied().find(|f| !seat.faces.contains(f));
    if round.len() > 3 && !concave.is_empty() {
        // Four faces or more of mixed convexity: the solid's own material
        // there, or a fill.
        let mut any = vec![local_cone(planar, here, round, v).map_or_else(
            || HalfSpaces::Every(round.iter().map(|f| side(*f)).collect()),
            |cone| cone.half_spaces(&side),
        )];
        any.extend(fills);
        return HalfSpaces::Any(any);
    }
    match (concave.len(), here.iter().find(|s| s.convex)) {
        (0, _) => HalfSpaces::Every(round.iter().map(|f| side(*f)).collect()),
        (1, _) => {
            let seat = concave[0];
            let mut any = vec![side(seat.faces[0]), side(seat.faces[1])];
            any.extend(fills);
            let far = opposite(seat).map_or(HalfSpaces::Any(Vec::new()), side);
            HalfSpaces::Every(vec![far, HalfSpaces::Any(any)])
        }
        (2, Some(convex)) => {
            let mut any = vec![HalfSpaces::Every(vec![
                side(convex.faces[0]),
                side(convex.faces[1]),
            ])];
            if let Some(far) = opposite(convex) {
                any.push(side(far));
            }
            any.extend(fills);
            HalfSpaces::Any(any)
        }
        _ => {
            let mut any: Vec<HalfSpaces> = round.iter().map(|f| side(*f)).collect();
            any.extend(fills);
            HalfSpaces::Any(any)
        }
    }
}

/// The solid's material near a vertex as a formula of its faces' sides.
#[derive(Debug, Clone)]
pub(super) enum Cone {
    Face(usize),
    Every(Vec<Cone>),
    Any(Vec<Cone>),
}

impl Cone {
    pub(super) fn holds(&self, planar: &Planar, v: Id, p: Point) -> bool {
        match self {
            Self::Face(f) => (p - planar.points[&v]).dot(planar.faces[*f].normal) <= 0.0,
            Self::Every(all) => all.iter().all(|c| c.holds(planar, v, p)),
            Self::Any(any) => any.iter().any(|c| c.holds(planar, v, p)),
        }
    }

    fn half_spaces(&self, side: &dyn Fn(usize) -> HalfSpaces) -> HalfSpaces {
        match self {
            Self::Face(f) => side(*f),
            Self::Every(all) => {
                HalfSpaces::Every(all.iter().map(|c| c.half_spaces(side)).collect())
            }
            Self::Any(any) => HalfSpaces::Any(any.iter().map(|c| c.half_spaces(side)).collect()),
        }
    }
}

/// The directions the local solid at a vertex is read along: a Fibonacci
/// spiral's points over the sphere.
const CONE_SAMPLES: u32 = 256;

/// The solid's material at `v`, whose faces `round` (in turn round it) meet
/// along the edges `here`, as a formula of their sides (ADR 0001, §13,
/// question 7): around the cycle, faces joined by concave edges unite and
/// the runs intersect, or faces joined by convex edges intersect and the
/// runs unite, whichever agrees with the solid along every direction read
/// (each classified by a ray's crossings with the faces' sectors at `v`).
/// `None` where neither does, or the faces' edges cannot be read.
pub(super) fn local_cone(planar: &Planar, here: &[&Seat], round: &[usize], v: Id) -> Option<Cone> {
    let n = round.len();
    let origin = planar.points[&v];
    // The edge between each face and the next, its convexity and its
    // direction from `v`.
    let mut joins = Vec::with_capacity(n);
    for k in 0..n {
        let (a, b) = (round[k], round[(k + 1) % n]);
        let seat = here
            .iter()
            .find(|s| s.faces.contains(&a) && s.faces.contains(&b))?;
        let far = if seat.ends.0 == v {
            seat.ends.1
        } else {
            seat.ends.0
        };
        let d = planar.points[&far] - origin;
        joins.push((seat.convex, d / d.magnitude()));
    }
    // Whether face `k`'s corner at `v` turns past a half turn (a notch's
    // inside corner): its ring's turn there against the way the ring winds
    // about the face's normal, the material on the ring's left on the outer
    // ring and on its right on a hole's.
    let reflex: Vec<bool> = round
        .iter()
        .map(|&fi| {
            let face = &planar.faces[fi];
            face.loops().enumerate().any(|(i, ring)| {
                let Some(k) = ring.iter().position(|c| *c == v) else {
                    return false;
                };
                let m = ring.len();
                let at = |j: usize| planar.points[&ring[j % m]];
                let mut area = Vector::ZERO;
                for j in 1..m.saturating_sub(1) {
                    area += (at(j) - at(0)).cross(at(j + 1) - at(0));
                }
                let left = (area.dot(face.normal) > 0.0) == (i == 0);
                let turn = (at(k) - at(k + m - 1))
                    .cross(at(k + 1) - at(k))
                    .dot(face.normal);
                if left { turn < 0.0 } else { turn > 0.0 }
            })
        })
        .collect();
    // Face `k`'s sector: between the edges it shares with the last face and
    // the next, the wide way round where its corner is reflex.
    let inside = |p: Point| -> bool {
        let rays = [
            Vector::new(0.371, 0.557, 0.743),
            Vector::new(-0.612, 0.288, 0.737),
            Vector::new(0.205, -0.859, 0.469),
        ];
        let mut votes = 0;
        for w in rays {
            let mut crossings = 0;
            for k in 0..n {
                let normal = planar.faces[round[k]].normal;
                let den = normal.dot(w);
                if den.abs() < 1e-12 {
                    continue;
                }
                let t = normal.dot(origin - p) / den;
                if t <= 0.0 {
                    continue;
                }
                let x = p + w * t - origin;
                let (e0, e1) = (joins[(k + n - 1) % n].1, joins[k].1);
                // `x = a e0 + b e1` in the face's plane.
                let (g00, g01, g11) = (e0.dot(e0), e0.dot(e1), e1.dot(e1));
                let (r0, r1) = (x.dot(e0), x.dot(e1));
                let det = g00 * g11 - g01 * g01;
                let within = if det.abs() < 1e-12 {
                    // A face running straight on through `v`: near it, the
                    // half-plane on the face's side of its edges' line.
                    let face = &planar.faces[round[k]];
                    let mut middle = Vector::ZERO;
                    for c in &face.corners {
                        middle += planar.points[c] - origin;
                    }
                    let into = normal.cross(e0);
                    let into = if into.dot(middle) < 0.0 { -into } else { into };
                    x.dot(into) >= 0.0
                } else {
                    let a = (r0 * g11 - r1 * g01) / det;
                    let b = (r1 * g00 - r0 * g01) / det;
                    (a >= 0.0 && b >= 0.0) != reflex[k]
                };
                if within {
                    crossings += 1;
                }
            }
            votes += crossings % 2;
        }
        votes >= 2
    };
    // The runs of faces joined by edges of convexity `joined`, in turn round
    // the cycle from just after an edge of the other.
    let runs = |joined: bool| -> Vec<Vec<usize>> {
        let Some(cut) = joins.iter().position(|(c, _)| *c != joined) else {
            return vec![round.to_vec()];
        };
        let mut out: Vec<Vec<usize>> = Vec::new();
        let mut run = Vec::new();
        for step in 1..=n {
            let k = (cut + step) % n;
            run.push(round[k]);
            if joins[k].0 != joined {
                out.push(core::mem::take(&mut run));
            }
        }
        out
    };
    let faces = |run: &[usize]| run.iter().map(|f| Cone::Face(*f)).collect::<Vec<_>>();
    let candidates = [
        Cone::Every(runs(false).iter().map(|r| Cone::Any(faces(r))).collect()),
        Cone::Any(runs(true).iter().map(|r| Cone::Every(faces(r))).collect()),
    ];
    let scale = joins.iter().map(|(_, d)| d.magnitude()).fold(0.0, f64::max) * 1e-3;
    let golden = core::f64::consts::PI * (3.0 - 5.0f64.sqrt());
    candidates.into_iter().find(|cone| {
        (0..CONE_SAMPLES).all(|i| {
            let z = 1.0 - 2.0 * (f64::from(i) + 0.5) / f64::from(CONE_SAMPLES);
            let rho = (1.0 - z * z).sqrt();
            let t = golden * f64::from(i);
            let p = origin + Vector::new(rho * t.cos(), rho * t.sin(), z) * scale;
            cone.holds(planar, v, p) == inside(p)
        })
    })
}
