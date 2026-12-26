//! A chart curve carried through an affine map of its plane, at
//! parameters moved by an affine map of their own.

use ogeom_core::{OgeomResult, Tolerances, ogeom_err};
use ogeom_math::{
    Axis2, Circle2, Direction2, Ellipse2, Frame2, Hyperbola2, KnotVector, Matrix2, Point2, Vector2,
    Weighted,
};

use super::{
    BSpline2d, Circle2d, Ellipse2d, Hyperbola2d, Line2d, Offset2d, PlanarCurve, Trig2d, Trimmed2d,
};

/// How far from a similarity a linear map may stand, relative to its
/// scale, and still be read as one: rounding in the map's own entries.
const SIMILAR: f64 = 64.0 * f64::EPSILON;

/// An affine map of the plane, `p -> linear·p + offset`.
#[derive(Clone, Copy)]
struct Affine2 {
    linear: Matrix2,
    offset: Vector2,
}

impl Affine2 {
    fn apply(&self, p: Point2) -> Point2 {
        Point2::from_vector(self.linear * p.to_vector() + self.offset)
    }

    fn apply_vector(&self, v: Vector2) -> Vector2 {
        self.linear * v
    }

    /// The scale `k` and whether the map turns the plane over, where the
    /// linear part is `k` times a rotation or a reflection; `None` where
    /// it stretches one way more than another.
    fn similarity(&self) -> Option<(f64, bool)> {
        let x = self.apply_vector(Vector2::new(1.0, 0.0));
        let y = self.apply_vector(Vector2::new(0.0, 1.0));
        let (kx, ky) = (x.magnitude(), y.magnitude());
        let k = kx.max(ky);
        if !(k.is_finite() && k > 0.0) {
            return None;
        }
        let similar = (kx - ky).abs() <= SIMILAR * k && x.dot(y).abs() <= SIMILAR * k * k;
        similar.then(|| (k, self.linear.determinant() < 0.0))
    }
}

impl PlanarCurve {
    /// The curve `q` with `q(scale·t + shift) = linear·self(t) + offset`
    /// for every `t` of `range`, where `scale` is positive: this curve
    /// carried by the affine map `p -> linear·p + offset` and
    /// reparameterised by `t -> scale·t + shift`, exactly and in this
    /// curve's own form wherever that form states the image.
    ///
    /// A line stays a line where the image runs at unit speed in the new
    /// parameter, and is the degree-one spline between its ends where it
    /// does not; a spline moves its control points and its knots; a trim
    /// carries its basis and its range; a circle, an ellipse or a
    /// hyperbola stays one under a similarity, and a circle or an ellipse
    /// is the trigonometric curve of its image under any other map; a
    /// trigonometric curve moves its coefficients; an offset carries its
    /// basis and scales its distance under a similarity.
    ///
    /// `None` where no curve here states the image at those parameters: a
    /// circle, an ellipse, a hyperbola or a trigonometric curve whose
    /// parameter moves, a hyperbola under a map that is not a similarity,
    /// an offset under one, a curve whose parameter would run backwards.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// if the map collapses the plane, or the image is otherwise
    /// degenerate.
    pub fn affine_image(
        &self,
        (linear, offset): (Matrix2, Vector2),
        (scale, shift): (f64, f64),
        range: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Option<Self>> {
        let det = linear.determinant();
        if !(det.is_finite() && det != 0.0) {
            return Err(ogeom_err!(Construction, "the map collapses the plane"));
        }
        self.carried_by(&Affine2 { linear, offset }, (scale, shift), range, tol)
    }

    fn carried_by(
        &self,
        map: &Affine2,
        (scale, shift): (f64, f64),
        range: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Option<Self>> {
        if !(scale.is_finite() && scale > 0.0 && shift.is_finite()) {
            return Ok(None);
        }
        let moved = scale != 1.0 || shift != 0.0;
        let on = |t: f64| scale.mul_add(t, shift);
        Ok(match self {
            Self::Line(c) => {
                let (d0, d1) = c.domain;
                let w = map.apply_vector(c.axis.direction.vector()) / scale;
                let speed = w.magnitude();
                // The image at `t'` is `map(loc) + ((t' - shift) / scale)
                // · map(dir)`, a line through `start` along `w`.
                let start = map.apply(c.axis.location) - w * shift;
                if (speed - 1.0).abs() <= SIMILAR {
                    let axis = Axis2::new(start, Direction2::new(w, tol)?);
                    Some(Line2d::over(axis, on(d0), on(d1))?.into())
                } else {
                    let ends = [start + w * on(d0), start + w * on(d1)];
                    let knots = KnotVector::new(vec![on(d0), on(d0), on(d1), on(d1)], 1)?;
                    Some(BSpline2d::new(knots, ends.to_vec(), tol)?.into())
                }
            }
            Self::BSpline(c) => {
                let knots = if moved {
                    let (a, b) = c.knots.domain();
                    c.knots.reparameterized(on(a), on(b))?
                } else {
                    c.knots.clone()
                };
                let control = c
                    .control
                    .iter()
                    .map(|w| Weighted::new(map.apply(w.point()), w.weight, tol))
                    .collect::<OgeomResult<Vec<_>>>()?;
                Some(Self::BSpline(BSpline2d {
                    knots,
                    control,
                    rational: c.rational,
                }))
            }
            // The basis runs at the trim's own parameter, or at its
            // mirror within the range, which the same affine map carries
            // to the mirror within the carried range.
            Self::Trimmed(c) => {
                let Some(basis) = c.basis.carried_by(map, (scale, shift), c.domain, tol)? else {
                    return Ok(None);
                };
                Some(Self::Trimmed(Box::new(Trimmed2d {
                    basis,
                    domain: (on(c.domain.0), on(c.domain.1)),
                    reversed: c.reversed,
                })))
            }
            // A similarity carries the left normal to `k` times the image's
            // left normal, turned over with the plane; a positive scale of
            // the parameter keeps the tangent's sense.
            Self::Offset(c) => {
                let Some((k, turns)) = map.similarity() else {
                    return Ok(None);
                };
                let Some(basis) = c.basis.carried_by(map, (scale, shift), range, tol)? else {
                    return Ok(None);
                };
                let distance = c.distance * k * if turns { -1.0 } else { 1.0 };
                Some(Self::Offset(Box::new(Offset2d::new(basis, distance)?)))
            }
            _ if moved => None,
            Self::Circle(c) => {
                let f = c.circle.frame();
                let r = c.circle.radius();
                match map.similarity() {
                    Some((k, _)) => {
                        let frame = image_frame(map, f, k, tol)?;
                        Some(Self::Circle(Circle2d {
                            circle: Circle2::new(frame, r * k, tol)?,
                            reversed: c.reversed,
                        }))
                    }
                    None => Some(trig_image(map, f, (r, r), c.reversed, range)?),
                }
            }
            Self::Ellipse(c) => {
                let f = c.ellipse.frame();
                let (a, b) = (c.ellipse.major_radius(), c.ellipse.minor_radius());
                match map.similarity() {
                    Some((k, _)) => {
                        let frame = image_frame(map, f, k, tol)?;
                        Some(Self::Ellipse(Ellipse2d {
                            ellipse: Ellipse2::new(frame, a * k, b * k, tol)?,
                            reversed: c.reversed,
                        }))
                    }
                    None => Some(trig_image(map, f, (a, b), c.reversed, range)?),
                }
            }
            Self::Hyperbola(c) => match map.similarity() {
                Some((k, _)) => {
                    let f = c.hyperbola.frame();
                    let (a, b) = (c.hyperbola.major_radius(), c.hyperbola.minor_radius());
                    Some(Self::Hyperbola(Hyperbola2d {
                        hyperbola: Hyperbola2::new(
                            image_frame(map, f, k, tol)?,
                            a * k,
                            b * k,
                            tol,
                        )?,
                        ..*c
                    }))
                }
                None => None,
            },
            Self::Trig(c) => Some(Self::Trig(Trig2d {
                c: map.apply(c.c),
                d: map.apply_vector(c.d),
                a: map.apply_vector(c.a),
                b: map.apply_vector(c.b),
                ..*c
            })),
        })
    }
}

/// The frame `map` carries `f` to, its axes scaled back to unit length by
/// the similarity's `k`; its handedness turns over where the map does.
fn image_frame(map: &Affine2, f: Frame2, k: f64, tol: Tolerances) -> OgeomResult<Frame2> {
    Frame2::from_axes(
        map.apply(f.origin()),
        Direction2::new(map.apply_vector(f.x().vector()) / k, tol)?,
        Direction2::new(map.apply_vector(f.y().vector()) / k, tol)?,
        tol,
    )
}

/// The conic `centre + a·cos θ·x + b·sin θ·y` of frame `f`, at `θ = t`
/// (or `-t` where `reversed`), carried by `map`: the trigonometric curve
/// with the carried centre and the carried axes times their radii, over
/// `range`.
fn trig_image(
    map: &Affine2,
    f: Frame2,
    (a, b): (f64, f64),
    reversed: bool,
    range: (f64, f64),
) -> OgeomResult<PlanarCurve> {
    let sine = if reversed { -b } else { b };
    Ok(PlanarCurve::Trig(Trig2d::new(
        map.apply(f.origin()),
        Vector2::ZERO,
        map.apply_vector(f.x().vector() * a),
        map.apply_vector(f.y().vector() * sine),
        range,
    )?))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::traits::{Curve2d as _, CurveKind, Reversible as _};
    use ogeom_math::Circle2;

    const T: Tolerances = Tolerances::millimetres();

    fn frame() -> Frame2 {
        Frame2::new(Point2::new(2.0, -1.0), Direction2::from_angle(0.4))
    }

    fn spline() -> PlanarCurve {
        let control = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 2.0),
            Point2::new(3.0, 1.0),
            Point2::new(5.0, 0.0),
            Point2::new(6.0, -1.0),
        ];
        let knots = KnotVector::clamped_uniform(3, control.len()).unwrap();
        BSpline2d::new(knots, control, T).unwrap().into()
    }

    /// Each form, forward and reversed.
    fn curves() -> Vec<PlanarCurve> {
        let circle: PlanarCurve = Circle2d::new(Circle2::new(frame(), 2.0, T).unwrap()).into();
        let forward = vec![
            Line2d::segment(Point2::new(1.0, 1.0), Point2::new(4.0, 5.0), T)
                .unwrap()
                .into(),
            circle.clone(),
            Ellipse2d::new(Ellipse2::new(frame(), 5.0, 3.0, T).unwrap()).into(),
            Hyperbola2d::over(Hyperbola2::new(frame(), 2.0, 0.7, T).unwrap(), -1.1, 0.6)
                .unwrap()
                .into(),
            PlanarCurve::Trig(
                Trig2d::new(
                    Point2::new(1.0, 2.0),
                    Vector2::new(0.3, -0.1),
                    Vector2::new(2.0, 0.5),
                    Vector2::new(-0.4, 1.5),
                    (-1.0, 2.0),
                )
                .unwrap(),
            ),
            spline(),
            Trimmed2d::new(spline(), 0.2, 0.8, T).unwrap().into(),
            PlanarCurve::Offset(Box::new(Offset2d::new(circle, 0.5).unwrap())),
        ];
        let reversed: Vec<_> = forward.iter().map(|c| c.reversed()).collect();
        forward.into_iter().chain(reversed).collect()
    }

    /// A turn and a mirror, each with a scale and a move, and a map that
    /// stretches one way more than the other and shears.
    fn maps() -> [((Matrix2, Vector2), bool); 3] {
        let (c, s) = (0.7_f64.cos(), 0.7_f64.sin());
        [
            (
                (
                    Matrix2::new([[3.0 * c, -3.0 * s], [3.0 * s, 3.0 * c]]),
                    Vector2::new(0.5, -2.0),
                ),
                true,
            ),
            (
                (
                    Matrix2::new([[0.5 * c, 0.5 * s], [0.5 * s, -0.5 * c]]),
                    Vector2::new(-1.0, 4.0),
                ),
                true,
            ),
            (
                (
                    Matrix2::new([[-1.0, 0.4], [0.0, 3.0]]),
                    Vector2::new(core::f64::consts::TAU, 0.25),
                ),
                false,
            ),
        ]
    }

    /// The scale of a map from [`maps`], `1` for the one that is no
    /// similarity.
    fn map_scale((linear, _): (Matrix2, Vector2)) -> f64 {
        (linear.determinant().abs().sqrt() * 8.0).round() / 8.0
    }

    /// At every parameter the carried curve names the image of the point
    /// the curve named, at the moved parameter, and keeps its form where
    /// that form states the image: an affine map of a conic or an offset
    /// that is not a similarity, or a reparameterised conic or
    /// trigonometric curve, is answered `None` or in another form only
    /// where the doc says so.
    #[test]
    fn the_affine_image_names_the_image_of_each_point() {
        for curve in curves() {
            let (d0, d1) = curve.domain();
            for (map, similar) in maps() {
                for (scale, shift) in [(1.0, 0.0), (3.0, -0.5), (0.5, 2.0)] {
                    let moved = (scale, shift) != (1.0, 0.0);
                    let got = curve
                        .affine_image(map, (scale, shift), (d0, d1), T)
                        .unwrap();
                    let kind = curve.kind();
                    let refused = match kind {
                        CurveKind::Circle | CurveKind::Ellipse | CurveKind::Trig => moved,
                        CurveKind::Hyperbola => moved || !similar,
                        // The offset's basis here is a circle.
                        CurveKind::Offset => moved || !similar,
                        _ => false,
                    };
                    let Some(image) = got else {
                        assert!(refused, "{kind:?} under {map:?} at {scale}, {shift}");
                        continue;
                    };
                    assert!(!refused, "{kind:?} under {map:?} at {scale}, {shift}");
                    let form = match kind {
                        CurveKind::Line if !(similar && map_scale(map) == scale) => {
                            CurveKind::BSpline
                        }
                        CurveKind::Circle | CurveKind::Ellipse if !similar => CurveKind::Trig,
                        k => k,
                    };
                    assert_eq!(image.kind(), form, "{kind:?} under {map:?}");
                    let (e0, e1) = image.domain();
                    let on = |t: f64| scale.mul_add(t, shift);
                    assert!((e0 - on(d0)).abs() < 1e-12 && (e1 - on(d1)).abs() < 1e-12);
                    for i in 0..=8 {
                        let t = d0 + (d1 - d0) * f64::from(i) / 8.0;
                        let p = curve.point_at(t, T).unwrap();
                        let want = Point2::from_vector(map.0 * p.to_vector() + map.1);
                        let at = image.point_at(on(t), T).unwrap();
                        assert!(
                            at.distance(want) <= 1e-12 * want.to_vector().magnitude().max(1.0),
                            "{kind:?} under {map:?} at {t}: {at:?} against {want:?}"
                        );
                    }
                }
            }
        }
    }

    /// A parameter that would run backwards, or a map that collapses the
    /// plane, has no image here.
    #[test]
    fn a_backward_parameter_or_a_collapsed_plane_has_no_image() {
        let line = spline();
        let identity = (Matrix2::new([[1.0, 0.0], [0.0, 1.0]]), Vector2::ZERO);
        let range = line.domain();
        assert!(
            line.affine_image(identity, (-1.0, 0.0), range, T)
                .unwrap()
                .is_none()
        );
        let flat = (Matrix2::new([[0.0, 0.0], [0.0, 0.0]]), Vector2::ZERO);
        let circle: PlanarCurve = Circle2d::new(Circle2::new(frame(), 2.0, T).unwrap()).into();
        assert!(
            circle
                .affine_image(flat, (1.0, 0.0), circle.domain(), T)
                .is_err()
        );
    }
}
