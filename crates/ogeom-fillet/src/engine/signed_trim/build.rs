//! Exact signed charts and cylindrical strips. All their sides are
//! isoparametric, including the two sides split at the wall.
use super::*;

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
    /// In z=x/(1-x), D=1+2wz+z², the skew end conic has coordinates
    /// (sign*P*z²,P,C+a*z)/D, swapping u and g on the positive side.
    /// Multiply by (1+z) for degree elevation. In the transverse direction
    /// scale P by f=j²(3-2j), C+a*z by f+x*(j-f)/2. Thus |s| increases
    /// strictly in x and the free distance in j. At x=0 both charts have
    /// the same cubic seam; a>C/2 makes their transverse derivatives point
    /// into opposite half planes there. The side x=1 is one point.
    fn chart(self, plus: bool, tol: Tolerances) -> OgeomResult<BSplineSurface> {
        let b = self.u.dot(self.h);
        let c = self.s.dot(self.h);
        let h = self.width();
        let r = self.r;
        let (sign, p, q, apex, w) = if plus {
            (
                1.,
                h,
                r,
                (r + b * h / (1. + c)) / 2.,
                ((1. + c) / 2.).sqrt(),
            )
        } else {
            (
                -1.,
                r,
                h,
                r * (1. + b) / 2.,
                std::f64::consts::FRAC_1_SQRT_2,
            )
        };
        let a = 2. * w * apex;
        if a <= q / 2. + tol.confusion() {
            ogeom_bail!(
                Construction,
                "the signed corner folds at its common tangent"
            );
        }
        let mut grid = Vec::with_capacity(16);
        for (i, weight) in [1., 1. + 2. * w, 1. + 2. * w, 1.].into_iter().enumerate() {
            let s = if i >= 2 { sign * p / weight } else { 0. };
            for j in 0..4 {
                let f = if j >= 2 { 1. } else { 0. };
                let mix = (f + f64::from(j) / 3.) / 2.;
                let fixed = if i <= 1 { p * f / weight } else { 0. };
                let free = [q * f, a * f + q * mix, a * mix, 0.][i] / weight;
                let at = if plus {
                    self.world(s, free, fixed)
                } else {
                    self.world(s, fixed, free)
                };
                grid.push(Weighted::new(at, weight / [1., 3., 3., 1.][i], tol)?);
            }
        }
        BSplineSurface::rational(knots(3)?, knots(3)?, ControlGrid::new(grid, 4, 4)?)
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
    pub charts: [Shape; 2],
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
        outward: Vector,
    ) -> OgeomResult<Shape> {
        let [a, b] = arcs;
        let ca = controls(self.m, a)?;
        let cb = controls(self.m, b)?;
        let mut grid = Vec::with_capacity(8);
        for (i, &p) in ca.iter().enumerate() {
            let q = cb[if flip { 3 - i } else { i }];
            if p.weight != q.weight {
                ogeom_bail!(
                    Construction,
                    "the signed round has inconsistent section weights"
                );
            }
            grid.extend([p, q]);
        }
        let s = BSplineSurface::rational(knots(3)?, knots(1)?, ControlGrid::new(grid, 4, 2)?)?;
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
    fn patch(
        &mut self,
        s: BSplineSurface,
        base: &[Shape],
        arc: &Shape,
        seam: &Shape,
        pole: &Shape,
        n: Vector,
    ) -> OgeomResult<Shape> {
        let mut data = EdgeData::new_in(self.tol);
        data.degenerate = true;
        let collapsed = self.m.add_edge(data, &[pole.clone(), pole.clone()])?;
        let ring: Vec<_> = base
            .iter()
            .cloned()
            .chain([collapsed.clone(), arc.reversed(), seam.reversed()])
            .collect();
        let (face, id) = self.face(s, &ring, n)?;
        for edge in base {
            self.uv(id, edge, (0., 0.), (1., 0.))?;
        }
        self.uv(id, &collapsed, (1., 0.), (1., 1.))?;
        self.uv(id, arc, (0., 1.), (1., 1.))?;
        self.uv(id, seam, (0., 0.), (0., 1.))?;
        Ok(face)
    }
    fn corner(
        &mut self,
        e: End,
        minus: BSplineSurface,
        plus: BSplineSurface,
        split: Option<&Shape>,
    ) -> OgeomResult<(Corner, Option<Shape>)> {
        let v = &self.p.shapes[&e.start];
        let tip = self.p.points[&e.tip];
        let x = a::make_vertex(self.m, e.x()).shape;
        let y = a::make_vertex(self.m, e.y()).shape;
        let z = a::make_vertex(self.m, e.z()).shape;
        let seam = self.edge(minus.iso_u_curve(0., self.tol)?, (0., 1.), v, &x)?;
        let minus_arc = self.edge(minus.iso_v_curve(1., self.tol)?, (0., 1.), &x, &y)?;
        let arc = self.edge(plus.iso_v_curve(1., self.tol)?, (0., 1.), &x, &z)?;
        let vy = self.edge(minus.iso_v_curve(0., self.tol)?, (0., 1.), v, &y)?;
        let base = plus.iso_v_curve(0., self.tol)?;
        let vz = if let Some(d) = split {
            // Invert s/h=z²/(1+2wz+z²), not the chord fraction.
            let l = e.s.dot(self.point(d)? - e.v) / e.width();
            let w = ((1. + e.s.dot(e.h)) / 2.).sqrt();
            let t = (l * w + (l * l * w * w + l * (1. - l)).sqrt()) / (1. - l);
            Vec::from(self.split(base, v, t / (1. + t), d, &z)?)
        } else {
            vec![self.edge(base, (0., 1.), v, &z)?]
        };
        let n = e.s + e.h + e.u;
        let charts = [
            self.patch(minus, std::slice::from_ref(&vy), &minus_arc, &seam, &y, n)?,
            self.patch(plus, &vz, &arc, &seam, &z, n)?,
        ];
        for f in &charts {
            self.history.generate(v, f.clone());
            for edge in explore_unique(self.m, f, ShapeType::Edge)? {
                self.history.generate(v, edge);
            }
        }
        for q in [&x, &y, &z] {
            self.history.generate(v, q.clone());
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
            BSplineCurve::rational(knots(3)?, poles)?,
            (0., 1.),
            &feet[0],
            &feet[1],
        )?;
        let rails = [self.line(&x, &feet[0])?, self.line(&y, &feet[1])?];
        let band = self.strip([&minus_arc, &cap], &rails[0], &rails[1..], false, e.s + e.u)?;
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
    fn within(&self, planes: [(Point, Vector); 6], faces: &[&Shape]) -> OgeomResult<bool> {
        let region = a::HalfSpaces::Every(
            planes
                .into_iter()
                .map(|(at, normal)| a::HalfSpaces::Below { at, normal })
                .collect(),
        );
        for face in faces {
            if a::certify_face_within(self.m, face, &region, self.tol.confusion(), self.tol)?
                .is_err()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    pub(super) fn assemble(&mut self, plan: &Plan) -> OgeomResult<Option<(Vec<Shape>, Shape)>> {
        let Plan {
            near,
            far,
            spine,
            d,
            k,
        } = *plan;
        let [minus, plus, other_minus, other_plus] = [
            near.chart(false, self.tol)?,
            near.chart(true, self.tol)?,
            far.chart(false, self.tol)?,
            far.chart(true, self.tol)?,
        ];
        // Each convex conic must lie strictly before its square cap,
        // otherwise a generator could shrink to zero or turn back.
        for (end, chart) in [(near, &minus), (far, &other_minus)] {
            let tip = self.p.points[&end.tip];
            if chart
                .grid()
                .points()
                .iter()
                .any(|q| end.axis.dot(tip - q.point()) <= self.tol.confusion())
            {
                return Ok(None);
            }
        }
        // The positive chart has 0 <= g <= the circular roof (f <= 1).
        // At fixed s, u increases strictly from zero to the conic, then
        // along the strip. Keep the opposite end beyond both the whole
        // chart and K. Thus every interior column over DZK has positive
        // height, even where the contact on the finite face is lost.
        let mut last = near.inward(k);
        for q in plus.grid().points() {
            last = last.max(near.inward(q.point()));
        }
        if other_plus
            .grid()
            .points()
            .iter()
            .any(|q| near.inward(q.point()) <= last + self.tol.confusion())
        {
            return Ok(None);
        }
        let d = a::make_vertex(self.m, d).shape;
        let k = a::make_vertex(self.m, k).shape;
        let (left, dz) = self.corner(near, minus, plus, Some(&d))?;
        let (right, _) = self.corner(far, other_minus, other_plus, None)?;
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
            near.s + near.h,
        )?;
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
        for (end, corner) in [(near, &left), (far, &right)] {
            if !self.within(
                end.cut_planes(self.p.points[&end.tip]),
                &[&corner.band, &corner.charts[0]],
            )? {
                return Ok(None);
            }
        }
        if !self.within(
            near.fill_planes(far),
            &[&band, &left.charts[1], &right.charts[1]],
        )? {
            return Ok(None);
        }
        faces.extend(left.charts);
        faces.extend(right.charts);
        faces.extend([left.band, right.band, band]);
        self.verify_edges(&faces)?;
        Ok(Some((faces, underside)))
    }
}
