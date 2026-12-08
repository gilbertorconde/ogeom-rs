//! End conditions on the smooth loft: the skin leaving its first section,
//! or arriving at its last, along a chosen direction.
//!
//! The skin is interpolated column by column across the sections (the
//! sections made compatible, so each column of control points runs through
//! one point of each section). An end condition adds the column's first
//! derivative at that end to its interpolation (Piegl and Tiller, *The
//! NURBS Book*, section 9.2.2): every column takes the same derivative, so
//! the surface's derivative across the sections is that vector at every
//! point of the end section, its weight standing still there.

use ogeom_algo::{Built, History};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_math::{KnotVector, Point, Vector, Weighted};
use ogeom_topo::{Model, Shape};

use super::{
    Section, combined, inverted, make_loft_surface, matched_sections, section_chord, sheet,
    surface_of, unit_params,
};

/// How a smooth loft meets one of its end sections.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum LoftEnd {
    /// No condition: the skin's interpolation chooses its own slope.
    #[default]
    Free,
    /// Square to the section's plane, pointing on into the loft at the
    /// first section and on out of it at the last, with this magnitude: one
    /// is a derivative as long as the loft's length through its sections.
    Normal(f64),
    /// Along this vector, its length the magnitude as for
    /// [`LoftEnd::Normal`]: the way the skin leaves the first section, or
    /// arrives at the last.
    Direction(Vector),
}

/// The conditions at a smooth loft's two ends.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct LoftEnds {
    /// How the skin leaves its first section.
    pub start: LoftEnd,
    /// How the skin arrives at its last section.
    pub end: LoftEnd,
}

impl LoftEnds {
    /// `start` at the first section and `end` at the last.
    #[must_use]
    pub const fn new(start: LoftEnd, end: LoftEnd) -> Self {
        Self { start, end }
    }
}

/// [`make_loft_surface`] through open-ended `sections`, smooth and
/// unguided, meeting its end sections as `ends` asks.
///
/// The skin still passes through every section exactly. At an end with a
/// condition, the skin's derivative across the sections (its `v`, running
/// over `[0, 1]` from the first section to the last) is the condition's
/// vector at every point of the section: the unit direction times the
/// magnitude times the loft's length, the sum of the mean distances
/// between neighbouring sections' control points. With both ends free this
/// is [`make_loft_surface`].
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) as
/// [`make_loft_surface`]; if a magnitude is not finite and positive; if a
/// [`LoftEnd::Normal`] section is not planar; if a condition's direction
/// lies in its section's plane.
/// [`OgeomError::Numeric`](ogeom_core::OgeomError::Numeric) if the
/// interpolation is singular.
pub fn make_loft_surface_with_ends(
    model: &mut Model,
    sections: &[Shape],
    ends: LoftEnds,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if ends.start == LoftEnd::Free && ends.end == LoftEnd::Free {
        return make_loft_surface(model, sections, false, &[], false, tol);
    }
    if sections.len() < 2 {
        ogeom_bail!(
            Construction,
            "a loft surface needs at least 2 sections, given {}",
            sections.len()
        );
    }
    let read = matched_sections(model, sections, false, tol)?;
    let n = read.len();
    let mut chords = Vec::with_capacity(n - 1);
    for k in 0..n - 1 {
        chords.push(section_chord(&read[k], &read[k + 1], k, tol)?);
    }
    let length: f64 = chords.iter().sum();
    let start = end_vector(ends.start, &read[0], &read[1], length, true, tol)?;
    let end = end_vector(ends.end, &read[n - 1], &read[n - 2], length, false, tol)?;
    let params = unit_params(&chords);
    let count = read[0].edges.len();
    let mut surfaces = Vec::with_capacity(count);
    for e in 0..count {
        let rows: Vec<Vec<Weighted<Point>>> = read
            .iter()
            .map(|s| s.edges[e].curve.control_points().to_vec())
            .collect();
        let (v_knots, net) = interpolated_with_ends(&rows, &params, start, end, tol)?;
        surfaces.push(vec![surface_of(
            read[0].edges[e].curve.knots(),
            v_knots,
            &net,
            tol,
        )?]);
    }
    let shape = sheet(model, &read, &surfaces, &[(0, n - 1)], false, false, tol)?;
    let mut history = History::new();
    for section in sections {
        history.generate(section, shape.clone());
    }
    Ok(Built { shape, history })
}

/// The derivative across the sections that `condition` sets at `section`,
/// `neighbour` the section next to it; `None` for a free end.
fn end_vector(
    condition: LoftEnd,
    section: &Section,
    neighbour: &Section,
    length: f64,
    first: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    let which = if first { "first" } else { "last" };
    let (direction, magnitude) = match condition {
        LoftEnd::Free => return Ok(None),
        LoftEnd::Normal(magnitude) => {
            let Some(normal) = plane_normal(section, tol) else {
                ogeom_bail!(
                    Construction,
                    "a loft square to its {which} section needs that section planar"
                );
            };
            // The way the loft runs at this end: from the first section on
            // to its neighbour, from the last section's neighbour on to it.
            let forward = if first {
                centroid(neighbour) - centroid(section)
            } else {
                centroid(section) - centroid(neighbour)
            };
            (
                if normal.dot(forward) < 0.0 {
                    -normal
                } else {
                    normal
                },
                magnitude,
            )
        }
        LoftEnd::Direction(v) => {
            let magnitude = v.magnitude();
            if !magnitude.is_finite() || magnitude <= tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the {which} section's loft direction has no length"
                );
            }
            let unit = v / magnitude;
            if let Some(normal) = plane_normal(section, tol)
                && unit.dot(normal).abs() <= tol.angular()
            {
                ogeom_bail!(
                    Construction,
                    "the {which} section's loft direction lies in the section's plane; the skin \
                     would not leave it"
                );
            }
            (unit, magnitude)
        }
    };
    if !magnitude.is_finite() || magnitude <= 0.0 {
        ogeom_bail!(
            Construction,
            "the {which} section's loft condition has magnitude {magnitude}; it must be finite \
             and positive"
        );
    }
    Ok(Some(direction * (magnitude * length)))
}

/// The unit normal of the plane a section's control points lie in, or
/// `None` where they span no plane or leave it by more than the confusion.
fn plane_normal(section: &Section, tol: Tolerances) -> Option<Vector> {
    let points: Vec<Point> = section
        .edges
        .iter()
        .flat_map(|e| e.curve.control_points().iter().map(|w| w.point()))
        .collect();
    let c = centroid(section);
    // Newell's normal of the polygon through the control points, which
    // run round the section in order.
    let mut sum = Vector::new(0.0, 0.0, 0.0);
    for (i, p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        sum += (*p - c).cross(q - c);
    }
    let size = sum.magnitude();
    if size <= tol.confusion() * tol.confusion() {
        return None;
    }
    let normal = sum / size;
    points
        .iter()
        .all(|p| (*p - c).dot(normal).abs() <= tol.confusion())
        .then_some(normal)
}

/// The mean of a section's control points.
fn centroid(section: &Section) -> Point {
    let mut sum = Vector::new(0.0, 0.0, 0.0);
    let mut count = 0.0;
    for e in &section.edges {
        for w in e.curve.control_points() {
            sum += w.point() - Point::ORIGIN;
            count += 1.0;
        }
    }
    Point::ORIGIN + sum / count
}

/// The rows interpolated across at `params` as [`super::interpolated`]
/// does, with the first derivative across set to `start` at the first row
/// and `end` at the last where given: cubic from four conditions up, over
/// knots averaged from the parameters with each end's repeated once for
/// its derivative. Each derivative row is homogeneous, the vector scaled
/// by its column's weight at that end and the weight's own derivative
/// naught, so the rational skin's derivative there is the vector itself.
fn interpolated_with_ends(
    rows: &[Vec<Weighted<Point>>],
    params: &[f64],
    start: Option<Vector>,
    end: Option<Vector>,
    tol: Tolerances,
) -> OgeomResult<(KnotVector, Vec<Vec<Weighted<Point>>>)> {
    let n = rows.len();
    let count = n + usize::from(start.is_some()) + usize::from(end.is_some());
    let degree = (count - 1).min(3);
    let mut repeated = Vec::with_capacity(count);
    repeated.push(params[0]);
    if start.is_some() {
        repeated.push(params[0]);
    }
    repeated.extend_from_slice(&params[1..n - 1]);
    if end.is_some() {
        repeated.push(params[n - 1]);
    }
    repeated.push(params[n - 1]);
    let mut values = Vec::with_capacity(count + degree + 1);
    values.extend(core::iter::repeat_n(params[0], degree + 1));
    #[allow(clippy::cast_precision_loss)]
    for j in 1..count - degree {
        values.push(repeated[j..j + degree].iter().sum::<f64>() / degree as f64);
    }
    values.extend(core::iter::repeat_n(params[n - 1], degree + 1));
    let knots = KnotVector::new(values.clone(), degree)?;

    #[allow(clippy::cast_precision_loss)]
    let p = degree as f64;
    let mut matrix: Vec<Vec<f64>> = Vec::with_capacity(count);
    let mut right: Vec<Vec<Weighted<Point>>> = Vec::with_capacity(count);
    let derivative_row = |d: Vector, at: &[Weighted<Point>]| -> Vec<Weighted<Point>> {
        at.iter()
            .map(|w| Weighted {
                scaled: Point::new(d.x * w.weight, d.y * w.weight, d.z * w.weight),
                weight: 0.0,
            })
            .collect()
    };
    for (k, v) in params.iter().enumerate() {
        let mut line = vec![0.0; count];
        let span = knots.span(*v, tol)?;
        for (b, j) in knots.basis(span, *v).iter().zip(span - degree..=span) {
            line[j] = *b;
        }
        matrix.push(line);
        right.push(rows[k].clone());
    }
    if let Some(d) = start {
        // A clamped spline leaves its first control point along
        // p / u[p + 1] times the first leg of its polygon.
        let mut line = vec![0.0; count];
        let f = p / (values[degree + 1] - values[0]);
        line[0] = -f;
        line[1] = f;
        matrix.push(line);
        right.push(derivative_row(d, &rows[0]));
    }
    if let Some(d) = end {
        let mut line = vec![0.0; count];
        let f = p / (values[count + degree] - values[count - 1]);
        line[count - 2] = -f;
        line[count - 1] = f;
        matrix.push(line);
        right.push(derivative_row(d, &rows[n - 1]));
    }
    let inverse = inverted(matrix)?;
    Ok((knots, combined(&inverse, &right)))
}
