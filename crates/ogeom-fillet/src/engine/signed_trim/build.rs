//! Cylindrical strips between exact skew conics, joined by the usual
//! signed transfinite corners. A wall splits a line, not its ribbon.
use super::*;
use crate::round::section::{PlanarSection, RoundSpec};
use crate::round::transfinite::{self, HoleSide, SidePiece, Wall};
use ogeom_geom::{Curve3d as _, LineCurve, PlaneSurface};

pub(super) struct Builder<'a> {
    pub m: &'a mut Model,
    pub p: &'a Planar,
    pub tol: Tolerances,
    pub history: &'a mut History,
}

pub(super) fn knots(d: usize) -> OgeomResult<KnotVector> {
    let mut values = vec![0.; 2 * (d + 1)];
    values[d + 1..].fill(1.);
    KnotVector::new(values, d)
}

impl End {
    fn section(
        self,
        p: &Planar,
        other: usize,
        convex: bool,
        end: Point,
        tol: Tolerances,
    ) -> OgeomResult<PlanarSection> {
        let seat = crate::support::Seat {
            start: Point::ORIGIN,
            end: Point::from_vector(end - self.v),
            along: (end - self.v).normalized(tol)?,
            normals: [self.s, p.faces[other].normal],
            faces: [self.shared, other].map(|i| p.faces[i].shape.clone()),
            convex,
        };
        PlanarSection::new(&seat, &RoundSpec::Circular(self.r), tol)
    }
}

pub(super) struct Corner {
    pub x: Shape,
    pub z: Shape,
    pub feet: [Shape; 2],
    pub cap: Shape,
    pub rails: [Shape; 2],
    pub bottom: [Shape; 2],
    pub band: Shape,
    pub charts: Vec<Shape>,
    arc: Shape,
}

fn range(m: &Model, e: &Shape) -> OgeomResult<(f64, f64)> {
    let Some(data) = m.node(e).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Construction, "missing signed corner edge")
    };
    match data.curve3d() {
        Some(EdgeRepr::Curve3d { range, .. }) => Ok(*range),
        None if data.degenerate => Ok((0., 1.)),
        _ => ogeom_bail!(Construction, "a signed corner edge has no curve"),
    }
}

fn controls<'a>(m: &'a Model, e: &Shape) -> OgeomResult<&'a [Weighted<Point>]> {
    if let Some(EdgeRepr::Curve3d { curve, .. }) = m
        .node(e)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.curve3d())
        && let Some(Curve::BSpline(c)) = m.geometry().curve(*curve)
    {
        return Ok(c.control_points());
    }
    ogeom_bail!(Construction, "a signed corner has no end conic")
}

impl Builder<'_> {
    pub(super) fn edge(
        &mut self,
        c: BSplineCurve,
        range: (f64, f64),
        v: &Shape,
        w: &Shape,
    ) -> OgeomResult<Shape> {
        Ok(a::make_edge_between(self.m, c.into(), range, v, w, self.tol)?.shape)
    }
    pub(super) fn point(&self, v: &Shape) -> OgeomResult<Point> {
        crate::setback::point_of(self.m, v)
    }
    pub(super) fn line(&mut self, v: &Shape, w: &Shape) -> OgeomResult<Shape> {
        let c = BSplineCurve::new(knots(1)?, vec![self.point(v)?, self.point(w)?], self.tol)?;
        self.edge(c, (0., 1.), v, w)
    }
    fn split(
        &mut self,
        c: BSplineCurve,
        v: &Shape,
        t: f64,
        d: &Shape,
        w: &Shape,
    ) -> OgeomResult<[Shape; 2]> {
        if !(t > self.tol.parametric() && t < 1. - self.tol.parametric()) {
            ogeom_bail!(
                Construction,
                "a signed round splits too close to a rail end"
            );
        }
        Ok([
            self.edge(c.clone(), (0., t), v, d)?,
            self.edge(c, (t, 1.), d, w)?,
        ])
    }
    fn uv(&mut self, id: SurfaceId, e: &Shape, a: (f64, f64), b: (f64, f64)) -> OgeomResult<()> {
        let pc = BSpline2d::new(
            knots(1)?,
            vec![Point2::new(a.0, a.1), Point2::new(b.0, b.1)],
            self.tol,
        )?;
        let span = range(self.m, e)?;
        a::attach_pcurve(self.m, e, pc.into(), id, Location::identity(), span)?;
        Ok(())
    }
    fn face(
        &mut self,
        s: BSplineSurface,
        ring: &[Shape],
        outward: Vector,
    ) -> OgeomResult<(Shape, SurfaceId)> {
        let (dx, dy) = s.d1_at(0.5, 0.5, self.tol)?;
        let sign = dx.cross(dy).dot(outward);
        if sign.abs() <= self.tol.confusion().powi(2) {
            ogeom_bail!(
                Construction,
                "the signed round has no stable outward normal"
            );
        }
        let id = self.m.geometry_mut().add_surface(s.into());
        let wire = a::make_wire(self.m, ring, self.tol)?.shape;
        let f = a::make_face_on(self.m, id, &[wire], self.tol)?.shape;
        Ok((if sign > 0. { f } else { f.reversed() }, id))
    }
    // Like-weight end conics have the same radial parameter. Their
    // difference is a generator; on the crease reverse the far arc.
    fn strip(
        &mut self,
        arcs: [&Shape; 2],
        left: &Shape,
        right: &[Shape],
        flip: bool,
        along: Vector,
        outward: Vector,
    ) -> OgeomResult<Shape> {
        let [a, b] = arcs;
        let ca = controls(self.m, a)?;
        let cb = controls(self.m, b)?;
        if ca.len() != 3 || cb.len() != 3 {
            ogeom_bail!(
                Construction,
                "a signed strip needs two quadratic end conics"
            );
        }
        let mut grid = Vec::with_capacity(6);
        for (i, &p) in ca.iter().enumerate() {
            let q = cb[if flip { 2 - i } else { i }];
            let generator = q.point() - p.point();
            if generator.dot(along) <= self.tol.confusion()
                || generator.cross(along).magnitude() > self.tol.confusion()
            {
                ogeom_bail!(
                    Construction,
                    "the signed round has a reversed or skew generator"
                );
            }
            // The same circle read from opposite ends. Use one weight
            // after allowing roundoff in the two normalized chords.
            if (p.weight - q.weight).abs() > 32. * f64::EPSILON {
                ogeom_bail!(
                    Construction,
                    "the signed round has inconsistent section weights"
                );
            }
            grid.extend([p, Weighted::new(q.point(), p.weight, self.tol)?]);
        }
        let s = BSplineSurface::rational(knots(2)?, knots(1)?, ControlGrid::new(grid, 3, 2)?)?;
        let ring: Vec<_> = std::iter::once(a.clone())
            .chain(right.iter().cloned())
            .chain([if flip { b.clone() } else { b.reversed() }, left.reversed()])
            .collect();
        let (face, id) = self.face(s, &ring, outward)?;
        self.uv(id, a, (0., 0.), (1., 0.))?;
        self.uv(id, left, (0., 0.), (0., 1.))?;
        for e in right {
            self.uv(id, e, (1., 0.), (1., 1.))?;
        }
        if flip {
            self.uv(id, b, (1., 1.), (0., 1.))?;
        } else {
            self.uv(id, b, (0., 1.), (1., 1.))?;
        }
        Ok(face)
    }
    fn arc(
        &mut self,
        e: End,
        section: &PlanarSection,
        x: &Shape,
        q: &Shape,
        forward: bool,
    ) -> OgeomResult<HoleSide> {
        let along = section.seat().along;
        let stations = [along.dot(e.x() - e.v), along.dot(self.point(q)? - e.v)];
        let (curve, range) = section.skew_end([0, 1], stations, self.tol)?;
        let Curve::BSpline(conic) = &curve else {
            ogeom_bail!(Construction, "missing skew conic")
        };
        let poles = conic
            .control_points()
            .iter()
            .map(|p| Weighted::new(e.v + p.point().to_vector(), p.weight, self.tol))
            .collect::<OgeomResult<Vec<_>>>()?;
        let edge = self.edge(
            BSplineCurve::rational(conic.knots().clone(), poles)?,
            range,
            x,
            q,
        )?;
        Ok(HoleSide {
            edge,
            curve,
            range,
            forward,
            support: section.surface((0., section.length()), self.tol)?,
            pieces: Vec::new(),
        })
    }

    fn straight(
        &self,
        end: Vector,
        face: usize,
        edges: &[Shape],
        forward: bool,
    ) -> OgeomResult<HoleSide> {
        let Some(plane) = self.p.faces[face].plane else {
            ogeom_bail!(Construction, "the signed side has no plane")
        };
        let support = SurfaceGeometry::Plane(PlaneSurface::new(plane));
        let line = LineCurve::segment(Point::ORIGIN, Point::from_vector(end), self.tol)?;
        let mut pieces = Vec::with_capacity(edges.len());
        for e in edges {
            let (a, b) = range(self.m, e)?;
            pieces.push(SidePiece {
                edge: e.clone(),
                range: (a, b),
                forward,
                along: if forward { (a, b) } else { (1. - b, 1. - a) },
                support: support.clone(),
            });
        }
        if !forward {
            pieces.reverse();
        }
        Ok(HoleSide {
            edge: pieces[0].edge.clone(),
            range: line.domain(),
            curve: line.into(),
            forward,
            support,
            pieces,
        })
    }
    fn corner(
        &mut self,
        e: End,
        other: End,
        split: Option<(&Shape, Wall)>,
    ) -> OgeomResult<(Corner, Option<Shape>)> {
        let old_v = &self.p.shapes[&e.start];
        let v = a::make_vertex(self.m, e.v).shape;
        self.history.modify(old_v, v.clone());
        let tip = self.p.points[&e.tip];
        let x = a::make_vertex(self.m, e.x()).shape;
        let y = a::make_vertex(self.m, e.y()).shape;
        let z = a::make_vertex(self.m, e.z()).shape;
        let convex = e.section(self.p, e.outer, true, tip, self.tol)?;
        let concave = e.section(self.p, e.carrier, false, other.v, self.tol)?;
        let (dx, dy, dz) = (e.x() - e.v, e.y() - e.v, e.z() - e.v);
        let forward = (dx.cross(dy) + dz.cross(dx)).dot(e.s + e.h + e.u) > 0.;
        let cut = self.arc(e, &convex, &x, &y, forward)?;
        let fill = self.arc(e, &concave, &x, &z, !forward)?;
        let minus_arc = cut.edge.clone();
        let arc = fill.edge.clone();
        let vy = self.line(&v, &y)?;
        let vz = if let Some((d, _)) = split {
            let l = e.s.dot(self.point(d)? - e.v) / e.width();
            let base = BSplineCurve::new(knots(1)?, vec![e.v, e.z()], self.tol)?;
            Vec::from(self.split(base, &v, l, d, &z)?)
        } else {
            vec![self.line(&v, &z)?]
        };
        let mut sides = [
            cut,
            self.straight(dy, e.outer, std::slice::from_ref(&vy), !forward)?,
            self.straight(dz, e.carrier, &vz, forward)?,
            fill,
        ];
        if !forward {
            sides.reverse();
        }
        let patch =
            transfinite::signed_patch(self.m, &sides, e.v, split.map(|(_, wall)| wall), self.tol)?;
        let charts = super::super::rounds::signed_faces(
            patch,
            false,
            crate::marched::band_fit_target(self.tol),
        )?;
        for f in &charts {
            self.history.generate(old_v, f.clone());
            for kind in [ShapeType::Edge, ShapeType::Vertex] {
                for s in explore_unique(self.m, f, kind)? {
                    if !s.is_same(&v)
                        && !split.is_some_and(|(d, _)| d.is_same(&s))
                        && !self.history.generated(old_v).iter().any(|g| g.is_same(&s))
                    {
                        self.history.generate(old_v, s);
                    }
                }
            }
        }
        let feet = [
            a::make_vertex(self.m, tip - e.u * e.r).shape,
            a::make_vertex(self.m, tip - e.s * e.r).shape,
        ];
        let poles = controls(self.m, &minus_arc)?
            .iter()
            .map(|p| {
                let q = p.point();
                Weighted::new(q + e.axis * e.axis.dot(tip - q), p.weight, self.tol)
            })
            .collect::<OgeomResult<Vec<_>>>()?;
        let cap = self.edge(
            BSplineCurve::rational(knots(2)?, poles)?,
            (0., 1.),
            &feet[0],
            &feet[1],
        )?;
        let rails = [self.line(&x, &feet[0])?, self.line(&y, &feet[1])?];
        let band = self.strip(
            [&minus_arc, &cap],
            &rails[0],
            &rails[1..],
            false,
            e.axis,
            e.s + e.u,
        )?;
        let old = &self.p.shapes[&e.tip];
        self.history.delete(old);
        for q in [&feet[0], &feet[1], &cap] {
            self.history.generate(old, q.clone());
        }
        let input = &self.p.shapes[&e.edge];
        self.history.delete(input);
        for q in [&band, &rails[0], &rails[1]] {
            self.history.generate(input, q.clone());
        }
        self.shorten(e.sharp, &y)?;
        self.shorten(e.feet[1], &feet[1])?;
        if split.is_some() {
            self.shorten(e.feet[0], &feet[0])?;
        }
        Ok((
            Corner {
                x,
                z,
                feet,
                cap,
                rails,
                bottom: [vy, vz[0].clone()],
                band,
                charts,
                arc,
            },
            vz.get(1).cloned(),
        ))
    }

    /// P5 on the finished faces against the same finite cells whose
    /// interiors were cleared on the original solid. Each is stricter
    /// than the unbounded material half-spaces of its guiding edge.
    fn region(planes: [(Point, Vector); 6]) -> a::HalfSpaces {
        a::HalfSpaces::Every(
            planes
                .into_iter()
                .map(|(at, normal)| a::HalfSpaces::Below { at, normal })
                .collect(),
        )
    }
    fn within(&self, region: &a::HalfSpaces, faces: &[Shape], fit: f64) -> OgeomResult<bool> {
        for face in faces {
            if a::certify_face_within(self.m, face, region, fit, self.tol)?.is_err() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn surface(&self, face: &Shape) -> OgeomResult<&BSplineSurface> {
        let Some(SurfaceGeometry::BSpline(s)) = self
            .m
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|f| self.m.geometry().surface(f.surface))
        else {
            ogeom_bail!(Construction, "a signed round has no fitted surface")
        };
        Ok(s)
    }

    pub(super) fn assemble(&mut self, plan: &Plan) -> OgeomResult<Option<(Vec<Shape>, Shape)>> {
        let Plan {
            near,
            far,
            spine,
            d,
            k,
        } = *plan;
        let d = a::make_vertex(self.m, d).shape;
        let k = a::make_vertex(self.m, k).shape;
        let (left, dz) = self.corner(near, far, Some((&d, plan.wall())))?;
        let (right, _) = self.corner(far, near, None)?;
        // Separate the complete end nets along the crease, with K on
        // the near side. Neither corner can reach its square end cap.
        let mut last = near.inward(plan.k);
        for (end, corner) in [(near, &left), (far, &right)] {
            let tip = self.p.points[&end.tip];
            for face in &corner.charts {
                for pole in self.surface(face)?.grid().points() {
                    let p = pole.point();
                    if end.axis.dot(tip - p) <= self.tol.confusion() {
                        return Ok(None);
                    }
                    if end.start == near.start {
                        last = last.max(near.inward(p));
                    } else if near.inward(p) <= last + self.tol.confusion() {
                        return Ok(None);
                    }
                }
            }
        }
        let Some(dz) = dz else {
            ogeom_bail!(Construction, "missing signed corner split")
        };
        let rail = self.line(&left.x, &right.z)?;
        let (z, x) = (near.z(), far.x());
        let t = z.distance(self.point(&k)?) / z.distance(x);
        let other = self.split(
            BSplineCurve::new(knots(1)?, vec![z, x], self.tol)?,
            &left.z,
            t,
            &k,
            &right.x,
        )?;
        let band = self.strip(
            [&left.arc, &right.arc],
            &rail,
            &other,
            true,
            (far.v - near.v).normalized(self.tol)?,
            near.s + near.h,
        )?;
        if !plan.wall().above(self.surface(&band)?, self.tol) {
            return Ok(None);
        }
        let input = &self.p.shapes[&spine];
        self.history.delete(input);
        for q in [&band, &rail, &other[0], &other[1]] {
            self.history.generate(input, q.clone());
        }
        let wall = &self.p.shapes[&far.feet[0].edge];
        let dk = self.line(&d, &k)?;
        let pk = self.line(&right.feet[0], &k)?;
        self.history.modify(wall, pk);
        self.history.modify(wall, dk.clone());
        self.shorten(far.feet[0], &d)?;
        self.history.generate(wall, d);
        self.history.generate(wall, k);
        let underside = self.underside(near.carrier, [dk.clone(), dz, other[0].clone()])?;
        self.history.generate(input, underside.clone());
        self.history
            .generate(&self.p.faces[near.carrier].shape, underside.clone());
        let mut faces = vec![underside.clone()];
        for (i, f) in self.p.faces.iter().enumerate() {
            let extra = if i == near.shared {
                vec![&left.rails[0], &rail, &right.bottom[0], &right.bottom[1]]
            } else if i == near.carrier {
                vec![&right.rails[0], &other[1], &left.bottom[0], &left.bottom[1]]
            } else if i == near.outer {
                vec![&left.rails[1]]
            } else if i == far.outer {
                vec![&right.rails[1]]
            } else if i == near.cap {
                vec![&left.cap]
            } else if i == far.cap {
                vec![&right.cap]
            } else {
                faces.push(f.shape.clone());
                continue;
            };
            self.rebuild(i, extra, (i == near.carrier).then_some(&dk), &mut faces)?;
        }
        let fill = Self::region(near.fill_planes(far));
        for (end, corner) in [(near, &left), (far, &right)] {
            let cut = Self::region(end.cut_planes(self.p.points[&end.tip]));
            if !self.within(
                &cut,
                std::slice::from_ref(&corner.band),
                self.tol.confusion(),
            )? {
                return Ok(None);
            }
            let region = a::HalfSpaces::Any(vec![cut, fill.clone()]);
            if !self.within(
                &region,
                &corner.charts,
                crate::marched::band_fit_target(self.tol),
            )? {
                return Ok(None);
            }
        }
        if !self.within(&fill, std::slice::from_ref(&band), self.tol.confusion())? {
            return Ok(None);
        }
        faces.extend(left.charts);
        faces.extend(right.charts);
        faces.extend([left.band, right.band, band]);
        self.verify_edges(&faces)?;
        Ok(Some((faces, underside)))
    }
}
