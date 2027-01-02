//! Boolean operations.
//!
//! Fuse, common, cut, section and split are one algorithm (general fuse)
//! plus a selection predicate: every face of each solid is split by the
//! other solid's faces, the pieces are classified against the other solid,
//! and a filter keeps the pieces the operation wants.
//!
//! # One pipeline, any analytic face
//!
//! The pipeline runs on solids whose faces are any surface the intersectors
//! answer for (planes, cylinders, spheres, cones, tori), with the planar
//! case as nothing more than the case where every curve is a line. Sections
//! come from [`intersect_surfaces`](ogeom_intersect::intersect_surfaces), exact
//! with same-parameter pcurves where the projection has a closed form and
//! *marched and fitted to a stated tolerance* where it does not. Paves (the
//! points where sections meet boundary edges and each other) come from the
//! exact curve/curve intersection. Every face is then split in its own
//! parameter space by an arrangement of *strands*: polyline scaffolding, each
//! naming the exact sub-curve it stands for, so the combinatorics run on
//! polylines and the rebuilt result is exact curves, pcurves attached both
//! sides, sewn back into shared topology.
//!
//! Pieces are classified against the other solid by the exact ray classifier
//! and the filters select: fuse keeps what is outside, common what is inside,
//! cut flips the tool's contribution. Same-domain contact (a piece lying
//! *on* the other boundary) is resolved by whether the two solids' outward
//! normals agree there, where the contact's edges can be imaged in the
//! shared chart, and refused by name where they cannot. A tangential touch
//! splits nothing and is carried as the contact curve it is.
//!
//! An edge of one operand lying in a face of the other is an on-on contact:
//! it splits that face as a section would, and the pieces either side are
//! classified on their own. A face's outline for those tests holds every
//! side of its chart, a side that closes to one point (a pole) included.
//!
//! # Sheets
//!
//! A sheet (a face, a shell or a compound of those) runs the same pipeline
//! with one side left out: its faces are split by the other argument's, and
//! the other argument's faces only cut. [`common`] and [`cut`] classify the
//! sheet's pieces against a solid or a half space and keep those inside or
//! outside it. [`split_sheet`] keeps every piece, unclassified. The kept
//! pieces are sewn into shells with no closure asked of them.

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

mod along_edges;
mod arrange;
mod aside;
mod ball_chart;
mod bins;
mod box_tree;
mod clear;
mod defeature;
mod fill;
mod fine;
mod fuse_all;
mod gather;
mod general_fuse;
mod half_space;
mod lost;
mod pieces;
mod rebuild;
mod seam_join;
mod seated;
mod section_face;
mod sections;
mod self_union;
mod sub_shapes;
#[cfg(feature = "test-hooks")]
#[doc(hidden)]
pub mod work;

pub use along_edges::note_meeting_along_edge;

pub use defeature::{remove_blends, remove_faces};
pub use fill::sharing_sections;
pub use fuse_all::fuse_all;
pub use ogeom_algo::POLE_TOUCHING;
// The pole re-chart moved to `ogeom_algo`; re-exported here for one release.
pub use ogeom_algo::{POLE_MARGIN, Recharted, rechart_clear_of_poles};
pub use section_face::section_face;
pub use self_union::self_union;

use ogeom_algo::{
    Built, Containment, History, is_shell_closed, make_edge_between, make_face_on, make_vertex,
    make_wire, sew_around, shape_bounds,
};
use ogeom_core::diag::{self, Channel};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve2d as _;
use ogeom_geom::Curve3d as _;
use ogeom_geom::Surface as _;
use ogeom_geom::{Curve, PlanarCurve, SurfaceGeometry, Transformable};
use ogeom_math::{Point, Point2, Vector, Weighted};
use ogeom_topo::{
    EdgeRepr, Filter, Location, Model, NodeData, Shape, ShapeType, explore, explore_unique,
};

use arrange::{Strand, Traversal, assemble as arrange_pieces, inside_many, inside_rings};

use fill::*;
use fine::*;
use gather::*;
use general_fuse::*;
use pieces::*;
use rebuild::*;
use sections::*;

/// Parameter-space chord for the polyline scaffolding: a span of the
/// pcurve's own parameter (an angle, a knot unit), which sets a curved
/// strand's first count and is no length in the model. On a plane the
/// count is then raised to [`strand_sag`], which is.
const SCAFFOLD_CHORD: f64 = 1e-3;

/// How far a curved strand's chords may stand off its curve on a plane, and
/// a face outline's chords off its pcurves on any surface. A piece is
/// classified by a point inside its polyline outline, and a piece thinner
/// than its outline's chords bow (the cap annulus between two drums a
/// thousandth apart in radius) has that point outside the true piece. A
/// section's piece is kept on a face by its middle read against the face's
/// outline, and a piece standing nearer the rim than the rim's chords bow
/// (an arc between two crossings of a bowed seam) reads on the wrong side.
///
/// On a plane the chart is the model's lengths and this is millimetres,
/// read in the model's unit by [`strand_sag`]. On any other surface it is a
/// chart value (angles, knot units) and stands as it is.
const STRAND_SAG: f64 = 1e-4;

/// [`STRAND_SAG`] in `surface`'s chart.
fn strand_sag(surface: &SurfaceGeometry, tol: Tolerances) -> f64 {
    if matches!(surface, SurfaceGeometry::Plane(_)) {
        STRAND_SAG / tol.unit()
    } else {
        STRAND_SAG
    }
}

/// Samples enough that a curve's chords stand within `within` of it in the
/// chart (a [`strand_sag`]): from `count`, raised as the measured sag at the chords'
/// middles asks, up to 512. With the count, the sag measured at it, or
/// infinity where the count was raised past the last measure.
fn sag_count(
    at: &dyn Fn(f64) -> OgeomResult<Point2>,
    lo: f64,
    hi: f64,
    mut count: usize,
    within: f64,
) -> OgeomResult<(usize, f64)> {
    const MOST: usize = 512;
    let mut measured = f64::INFINITY;
    for _ in 0..3 {
        if count >= MOST {
            break;
        }
        let mut sag = 0.0_f64;
        #[allow(clippy::cast_precision_loss)]
        let step = (hi - lo) / count as f64;
        let mut previous = at(lo)?;
        for i in 1..=count {
            #[allow(clippy::cast_precision_loss)]
            let t = (i as f64).mul_add(step, lo);
            let here = at(t)?;
            let middle = at(t - step / 2.0)?;
            sag = sag.max(middle.distance(Point2::midpoint(previous, here)));
            previous = here;
        }
        if sag <= within {
            measured = sag;
            break;
        }
        // Sag falls as the square of the step.
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss
        )]
        let raised = ((count as f64) * (sag / within).sqrt()).ceil() as usize;
        count = raised.clamp(count + 1, MOST);
    }
    Ok((count, measured))
}

/// [`sag_count`] for a circle, whose chords' sag is known: `r(1 - cos(θ/2))`
/// over a step of `θ`. `None` for any other curve.
fn circle_sag_count(
    pcurve: &PlanarCurve,
    lo: f64,
    hi: f64,
    count: usize,
    within: f64,
) -> Option<usize> {
    const MOST: usize = 512;
    let PlanarCurve::Circle(circle) = pcurve else {
        return None;
    };
    let radius = circle.circle().radius();
    if radius <= within {
        return Some(count);
    }
    let step = 2.0 * (1.0 - within / radius).acos();
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let needed = ((hi - lo).abs() / step).ceil().min(MOST as f64) as usize;
    Some(count.max(needed))
}

/// How far the chords of a circle sampled in `count` equal steps over
/// `lo..hi` stand off it: `r(1 - cos(θ/2))` over a step of `θ`. `None` for
/// any other curve.
fn circle_sag(pcurve: &PlanarCurve, lo: f64, hi: f64, count: usize) -> Option<f64> {
    let PlanarCurve::Circle(circle) = pcurve else {
        return None;
    };
    #[allow(clippy::cast_precision_loss)]
    let step = (hi - lo).abs() / count.max(1) as f64;
    Some(circle.circle().radius() * (1.0 - (step / 2.0).cos()))
}

/// Parameter-space node snap for the arrangement. On a plane the chart is
/// the model's lengths and this is millimetres, read in the model's unit by
/// [`param_snap`]. On any other surface it is a chart value.
const PARAM_SNAP: f64 = 1e-6;

/// [`PARAM_SNAP`] in `surface`'s chart.
fn param_snap(surface: &SurfaceGeometry, tol: Tolerances) -> f64 {
    if matches!(surface, SurfaceGeometry::Plane(_)) {
        PARAM_SNAP / tol.unit()
    } else {
        PARAM_SNAP
    }
}

/// What two confusions span at least in `surface`'s chart, held to no more
/// than [`param_snap`]: two confusions over the most the chart stretches a
/// length. Two nodes nearer than that in the chart stand within two
/// confusions in space, so welding them joins nothing further apart. Two
/// that stand within two confusions in space may lie further apart in the
/// chart than this, where it stretches a length less; the strand ends' own
/// reaches weld those. On a plane the chart is lengths. A
/// cylinder's, a sphere's and a torus's charts stretch no chart length by
/// more than their radii (the greatest of the radius and one on a
/// cylinder, the major and minor radii together on a torus): each metric
/// is diagonal, each factor at most that. A B-spline patch's by no more
/// than [`spline_stretch`]. Any other surface keeps [`param_snap`].
fn stated_snap(surface: &SurfaceGeometry, tol: Tolerances) -> f64 {
    let two = tol.confusion() * 2.0;
    let stretch = match surface {
        SurfaceGeometry::Plane(_) => return two,
        SurfaceGeometry::Cylinder(s) => s.cylinder().radius().abs().max(1.0),
        SurfaceGeometry::Sphere(s) => s.sphere().radius().abs(),
        SurfaceGeometry::Torus(s) => {
            let t = s.torus();
            t.major_radius().abs() + t.minor_radius().abs()
        }
        SurfaceGeometry::BSpline(s) => match spline_stretch(s) {
            Some(stretch) => stretch,
            None => return param_snap(surface, tol),
        },
        _ => return param_snap(surface, tol),
    };
    if stretch > 0.0 && stretch.is_finite() {
        (two / stretch).min(param_snap(surface, tol))
    } else {
        param_snap(surface, tol)
    }
}

/// The most a polynomial B-spline patch stretches a chart length, or one
/// whose control points all carry one weight: `sqrt(Bu^2 + Bv^2)`, each
/// `B` the largest control point of the derivative's net along that
/// direction, `p (P[i+1] - P[i]) / (t[i+p+1] - t[i+1])`, which the
/// derivative blends with factors summing to one. `None` for a rational
/// patch with weights apart.
fn spline_stretch(spline: &ogeom_geom::BSplineSurface) -> Option<f64> {
    let net = spline.grid().points();
    let weight = net.first()?.weight;
    if net.iter().any(|w| w.weight != weight) || weight <= 0.0 {
        return None;
    }
    let (rows, cols) = (spline.grid().u_count(), spline.grid().v_count());
    // Every point carries one weight, so distances between scaled points
    // are that weight times those between the points.
    let at = |i: usize, j: usize| net[i * cols + j].scaled;
    let along = |knots: &[f64], degree: usize, count: usize, step: &dyn Fn(usize) -> f64| {
        #[allow(clippy::cast_precision_loss, reason = "a degree")]
        let p = degree as f64;
        (0..count.saturating_sub(1))
            .filter_map(|i| {
                let span = knots.get(i + degree + 1)? - knots.get(i + 1)?;
                (span > 0.0).then(|| p * step(i) / weight / span)
            })
            .fold(0.0_f64, f64::max)
    };
    let u = along(
        spline.u_knots().knots(),
        spline.u_knots().degree(),
        rows,
        &|i| {
            (0..cols)
                .map(|j| at(i + 1, j).distance(at(i, j)))
                .fold(0.0, f64::max)
        },
    );
    let v = along(
        spline.v_knots().knots(),
        spline.v_knots().degree(),
        cols,
        &|j| {
            (0..rows)
                .map(|i| at(i, j + 1).distance(at(i, j)))
                .fold(0.0, f64::max)
        },
    );
    Some(u.hypot(v))
}

/// The widest chart gap a seam column's end may stand from the face's
/// other edges and still meet them within their radii in space.
const SEAM_HAIR: f64 = 1e-3;

/// Solids from an unordered soup of faces: sew, demand closure, nest
/// shells into solids and voids: the pipeline's own final stages offered
/// as a builder.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// shell fails to close; an open soup encloses no volume, and saying so
/// beats guessing.
pub fn make_volume(model: &mut Model, faces: &[Shape], tol: Tolerances) -> OgeomResult<Built> {
    let sewn = ogeom_algo::sew(model, faces, tol)?;
    for shell in &sewn.shells {
        if !ogeom_algo::is_shell_closed(model, shell)? {
            ogeom_bail!(
                Construction,
                "the faces do not close into shells; an open soup encloses no volume"
            );
        }
    }
    let mut solids = Vec::new();
    for (outer, voids) in nest_shells(model, &sewn.shells, tol)? {
        let mut group = vec![sewn.shells[outer].clone()];
        // A void bounds its solid from inside: material lies outside it,
        // so the sewn outward orientation reverses.
        group.extend(voids.iter().map(|&j| sewn.shells[j].reversed()));
        solids.push(model.add_solid(&group)?);
    }
    let mut history = History::new();
    let result = if solids.len() == 1 {
        solids.remove(0)
    } else {
        model.add_compound(&solids)?
    };
    for face in faces {
        history.modify(face, result.clone());
    }
    Ok(Built::new(result, history))
}

/// The three cells two solids cut space into, each one boolean's answer:
/// what is only in `a`, what is only in `b`, and what is in both. Arbitrary
/// set expressions compose by fusing a selection of these.
#[derive(Debug)]
pub struct Cells {
    /// `a` with `b` removed.
    pub a_not_b: Built,
    /// `b` with `a` removed.
    pub b_not_a: Built,
    /// The overlap.
    pub common: Built,
}

/// Split two solids into their three cells.
///
/// # Errors
///
/// As the operations themselves.
pub fn cells(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Cells> {
    let (a, b) = (
        &resolved_half_space(model, a, b, tol)?,
        &resolved_half_space(model, b, a, tol)?,
    );
    let (a, b, bake) = &baked_pair(model, a, b, tol)?;
    // One arrangement answers all three: each cell is a different choice
    // of the same classified pieces, the choices `cut` and `common` make,
    // and the cut the other way round with the arguments' roles swapped.
    let fused = general_fuse_classified(model, a, b, None, None, tol)?;
    let keep = |choose: &dyn Fn(&FacePiece) -> Option<bool>| -> Vec<(usize, bool)> {
        fused
            .pieces
            .iter()
            .enumerate()
            .filter_map(|(i, p)| choose(p).map(|flip| (i, flip)))
            .collect()
    };
    let cut_from = |first: bool| {
        move |p: &FacePiece| match (p.from_a == first, p.state) {
            (true, PieceState::Out | PieceState::OnOpposed) => Some(false),
            (false, PieceState::In) => Some(true),
            _ => None,
        }
    };
    let a_only = keep(&cut_from(true));
    let b_only = keep(&cut_from(false));
    let both = keep(&|p: &FacePiece| {
        (p.state == PieceState::In || (p.state == PieceState::OnAligned && !p.covered))
            .then_some(false)
    });
    let mut cell = |kept: &[(usize, bool)], outside| -> OgeomResult<Built> {
        let built = assemble_result(model, &fused, kept, outside, a, b, tol)?;
        Ok(after_bake(bake, built))
    };
    Ok(Cells {
        a_not_b: cell(&a_only, [true, false])?,
        b_not_a: cell(&b_only, [false, true])?,
        common: cell(&both, [false, false])?,
    })
}

/// A tolerance whose confusion *is* the stated fuzz: every gap, pave and
/// weld decision inherits it coherently, which is what a fuzzy boolean
/// means.
fn fuzzed(fuzz: f64, tol: Tolerances) -> OgeomResult<Tolerances> {
    if !fuzz.is_finite() || fuzz <= 0.0 {
        ogeom_bail!(Construction, "a fuzz of {fuzz} is not a distance");
    }
    if fuzz <= tol.confusion() {
        return Ok(tol);
    }
    tol.read_at(ogeom_core::tolerance::CONFUSION / fuzz)
}

/// [`fuse`] with geometry within `fuzz` of touching counted as touching.
///
/// The fuzz loosens every decision the boolean makes, its welds and probes
/// included, and those reach well past the fuzz itself: at a fuzz near a
/// hundredth of the operands' size they can swallow a face. A result is
/// kept only where its volume agrees, within the fuzz over the operands'
/// area, with what the exact operation finds, or with what any union of
/// the two can hold where the exact one is refused; otherwise the fuzz is
/// taken a tenth smaller, down to the exact operation itself.
///
/// # Errors
///
/// As [`fuse`], plus a non-positive fuzz.
pub fn fuse_fuzzy(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    fuzz: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    at_a_fuzz(model, a, b, fuzz, tol, fuse, |va, vb| (va.max(vb), va + vb))
}

/// [`cut`] at a stated fuzz.
///
/// # Errors
///
/// As [`fuse_fuzzy`].
pub fn cut_fuzzy(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    fuzz: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    at_a_fuzz(model, a, b, fuzz, tol, cut, |va, vb| {
        ((va - vb).max(0.0), va)
    })
}

/// [`common`] at a stated fuzz.
///
/// # Errors
///
/// As [`fuse_fuzzy`].
pub fn common_fuzzy(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    fuzz: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    at_a_fuzz(model, a, b, fuzz, tol, common, |va, vb| (0.0, va.min(vb)))
}

/// One boolean at a fuzz, as [`fuse_fuzzy`] says: the largest fuzz up to
/// `fuzz`, a tenth smaller at a time, whose result holds the volume the
/// exact `operation` finds, or lies within `span` of the operands'
/// volumes where the exact one is refused.
fn at_a_fuzz(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    fuzz: f64,
    tol: Tolerances,
    operation: fn(&mut Model, &Shape, &Shape, Tolerances) -> OgeomResult<Built>,
    span: fn(f64, f64) -> (f64, f64),
) -> OgeomResult<Built> {
    let loosened = fuzzed(fuzz, tol)?;
    if loosened.confusion() <= tol.confusion() {
        return operation(model, a, b, tol);
    }
    let measure = |model: &Model, shape: &Shape| -> Option<(f64, f64)> {
        let found =
            ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), tol)
                .ok()?;
        Some((found.mass, found.deflection))
    };
    // Where the operands cannot be measured there is nothing to hold a
    // result to, and the fuzz is taken as asked.
    let (Some((va, da)), Some((vb, db))) = (measure(model, a), measure(model, b)) else {
        return operation(model, a, b, loosened);
    };
    let area = box_area(model, a, tol) + box_area(model, b, tol);
    let exact = operation(model, a, b, tol);
    let held = match &exact {
        Ok(built) => measure(model, &built.shape).map(|(v, _)| (v, v)),
        Err(_) => Some(span(va, vb)),
    };
    let Some((low, high)) = held else {
        return exact;
    };
    let mut first_error = None;
    let mut f = fuzz;
    while f > tol.confusion() {
        let at = fuzzed(f, tol)?;
        match operation(model, a, b, at) {
            Ok(built) => {
                // A meshed measure stands off by its chord over the area.
                let slack = (f + da.max(db)) * area + (va + vb) * 1e-9;
                if let Some((v, dv)) = measure(model, &built.shape)
                    && v >= low - slack - dv * area
                    && v <= high + slack + dv * area
                {
                    return Ok(built);
                }
            }
            Err(e) => {
                first_error.get_or_insert(e);
            }
        }
        f /= 10.0;
    }
    match (exact, first_error) {
        (Ok(built), _) => Ok(built),
        (Err(_), Some(e)) => Err(e),
        (Err(e), None) => Err(e),
    }
}

/// The area of a shape's bounding box: what the fuzz moves its faces over,
/// at most, for a shape that is not a sponge.
fn box_area(model: &Model, shape: &Shape, tol: Tolerances) -> f64 {
    let Ok(bound) = ogeom_algo::tight_bounds(model, shape, tol) else {
        return 0.0;
    };
    let (Some(lo), Some(hi)) = (bound.low(), bound.high()) else {
        return 0.0;
    };
    let (x, y, z) = (hi.x - lo.x, hi.y - lo.y, hi.z - lo.z);
    2.0 * (x * y + y * z + z * x)
}

/// A shape repeated `count` times along a direction at a period and fused
/// into one: the periodic pattern as a composition of what exists.
///
/// # Errors
///
/// As [`fuse`], plus an unusable count or period.
pub fn make_periodic(
    model: &mut Model,
    shape: &Shape,
    step: ogeom_math::Vector,
    count: usize,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if count == 0 {
        ogeom_bail!(Construction, "a pattern of zero copies is nothing");
    }
    if step.magnitude() <= tol.confusion() {
        ogeom_bail!(Construction, "a zero period stacks every copy on the first");
    }
    // Each face and edge of the input traces to its own image in the
    // pattern and generates its copies' images, through every fuse.
    let mut parts: Vec<Shape> = Vec::new();
    for kind in [ShapeType::Face, ShapeType::Edge] {
        parts.extend(ogeom_topo::explore_unique(model, shape, kind)?);
    }
    let mut history = History::new();
    // The pattern so far as disjoint solids: a copy is fused into each piece
    // it joins, and stands as a piece of its own where a gap parts it from
    // the rest.
    let mut pieces: Vec<Shape> = vec![shape.clone()];
    for i in 1..count {
        #[allow(clippy::cast_precision_loss, reason = "pattern counts are small")]
        let offset = step * i as f64;
        let moved =
            ogeom_algo::transformed(model, shape, ogeom_math::Transform::translation(offset))?
                .shape;
        // A placement moves every part with the whole: the copy's parts are
        // the input's, placed as the copy is.
        let placement = moved.location().then(&shape.location().inverted());
        let mut images: Vec<(usize, Vec<Shape>)> = parts
            .iter()
            .enumerate()
            .map(|(k, part)| (k, vec![part.moved(&placement)]))
            .collect();
        let mut current = moved;
        let mut apart: Vec<Shape> = Vec::new();
        for piece in pieces {
            let joined = fuse(model, &piece, &current, tol)?;
            if model.kind_of(&joined.shape)? != ShapeType::Solid {
                apart.push(piece);
                continue;
            }
            history = history.then(&joined.history);
            for (_, traced) in &mut images {
                *traced = traced
                    .iter()
                    .flat_map(|image| joined.history.trace(image).to_vec())
                    .collect();
            }
            current = joined.shape;
        }
        for (k, traced) in images {
            for image in traced {
                history.generate(&parts[k], image);
            }
        }
        apart.push(current);
        pieces = apart;
    }
    let result = if let [one] = pieces.as_slice() {
        one.clone()
    } else {
        ogeom_algo::build::make_compound(model, &pieces)?.shape
    };
    history.generate(shape, result.clone());
    Ok(Built::new(result, history))
}

// --- the operations ----------------------------------------------------------

/// A shape whose placements carry scale, rebuilt with the scale baked
/// into its geometry before the pipeline runs.
///
/// A scale changes a surface's parameterization out from under its
/// pcurves (the refusal the gather makes), so the bake is the whole-shape
/// conversion:
/// surfaces restated in world space, edges moved exactly, pcurves
/// re-derived against the new parameterizations. Unscaled shapes pass
/// through untouched.
fn baked_if_scaled(model: &mut Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    for face in ogeom_topo::explore(model, shape, Filter::OfType(ShapeType::Face))? {
        if face.location().is_identity() {
            continue;
        }
        let placement = face.transform(model.datums())?;
        // A scale changes lengths the melt compares. A reflection flips
        // every chart's natural normal against its face's flag. Either way
        // the operand is restated in world coordinates first, where both
        // effects are already folded in.
        if (placement.scale_factor().abs() - 1.0).abs() > 1e-9 || !placement.preserves_handedness()
        {
            return ogeom_algo::baked_shape(model, shape, tol);
        }
    }
    Ok(Built::new(shape.clone(), History::identity()))
}

fn baked_pair(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Shape, Shape, History)> {
    let a = baked_if_scaled(model, a, tol)?;
    let b = baked_if_scaled(model, b, tol)?;
    let history = if a.history.is_empty() {
        b.history
    } else if b.history.is_empty() {
        a.history
    } else {
        a.history.joined(b.history)
    };
    Ok((a.shape, b.shape, history))
}

/// The caller names the placed inputs, not their world-space twins.
fn after_bake(bake: &History, mut built: Built) -> Built {
    if !bake.is_empty() {
        built.history = bake.then(&built.history);
    }
    built
}

/// Whether a shape is a half space: one shell of one face, open by
/// construction or closed inside out.
fn is_half_space(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    Ok(half_space::half_space_face(model, shape, tol)?.is_some())
}

/// A half space resolved into the solid the operation can act on.
///
/// A planar boundary becomes a box filling the material side, sized past
/// the other argument's whole reach. The box's plane-side face is
/// *coplanar with the boundary itself*, so the cut the caller sees is the
/// exact plane. Its far faces stand outside everything the other shape
/// reaches and never appear in the result. A curved boundary is resolved
/// by [`half_space::resolved`]. A shape that is not a half space passes
/// through untouched.
fn resolved_half_space(
    model: &mut Model,
    shape: &Shape,
    other: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(face) = half_space::half_space_face(model, shape, tol)? else {
        return Ok(shape.clone());
    };
    let planar = model
        .node(&face)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)));
    if !planar {
        return half_space::resolved(model, &face, other, tol);
    }
    // The boundary's outward normal points away from the material.
    let (at, outward) = ogeom_algo::face_normal(model, &face, tol)?;
    let bound = ogeom_algo::shape_bounds(model, other, tol)?;
    let Some(centre) = bound.centre() else {
        ogeom_bail!(
            Construction,
            "the other argument has no bound to fill against"
        );
    };
    let reach = bound.diagonal().max(tol.confusion() * 1e3) * 2.0;
    let into = ogeom_math::Direction::new(-outward, tol)?;
    let foot = centre - outward * outward.dot(centre - at);
    let seed = if into.vector().x.abs() < 0.9 {
        ogeom_math::Vector::new(1.0, 0.0, 0.0)
    } else {
        ogeom_math::Vector::new(0.0, 1.0, 0.0)
    };
    let frame_x = ogeom_math::Direction::from_cross(into.vector(), seed, tol)?;
    let oriented = ogeom_math::Frame::new(foot, into, frame_x, tol)?;
    let corner =
        foot - oriented.x().vector() * (reach / 2.0) - oriented.y().vector() * (reach / 2.0);
    let placed = ogeom_math::Frame::new(corner, into, frame_x, tol)?;
    // Deep enough to pass the other shape's far side however far the
    // plane stands from it: a stand-in whose far face fell inside the
    // shape would cut it there, where the half space cuts nothing.
    let depth = reach + (centre - at).dot(into.vector()).max(0.0);
    Ok(ogeom_algo::make_box(model, placed, (reach, reach, depth), tol)?.shape)
}

/// The plane bounding a half space, where `shape` is one and its boundary
/// is planar.
fn half_space_plane(
    model: &Model,
    shape: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Plane>> {
    let Some(face) = half_space::half_space_face(model, shape, tol)? else {
        return Ok(None);
    };
    let Some(surface) = model
        .node(&face)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .cloned()
    else {
        return Ok(None);
    };
    use ogeom_geom::Transformable as _;
    match surface.transformed(&face.transform(model.datums())?, tol)? {
        SurfaceGeometry::Plane(p) => Ok(Some(p.plane())),
        _ => Ok(None),
    }
}

/// The union of two solids.
///
/// # Errors
///
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) for configurations the
/// boolean refuses: tangential or same-domain contact, scaled placements;
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for arguments
/// that are not closed solids.
pub fn fuse(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    if is_sheet(model, a)? || is_sheet(model, b)? {
        ogeom_bail!(
            Construction,
            "a union takes solids; common and cut trim a sheet, and split_sheet \
             splits one"
        );
    }
    let built = noting_held(model, |model| {
        ball_chart::with_poles_clear(model, a, b, tol, |model, a, b| {
            settled(model, tol, [a, b], |model, tol| fuse_once(model, a, b, tol))
        })
    })?;
    sub_shapes::with_sub_shapes(model, [a, b], built, tol)
}

/// What `run` makes, with the nodes it passed through from the shapes it
/// was given noted as held by those shapes as well
/// ([`Model::note_held`]): an operation editing the result in place
/// copies them first ([`Model::unshare`]).
fn noting_held(
    model: &mut Model,
    run: impl FnOnce(&mut Model) -> OgeomResult<Built>,
) -> OgeomResult<Built> {
    let since = model.node_count();
    let built = run(model)?;
    model.note_held(&built.shape, since)?;
    Ok(built)
}

fn fuse_once(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    if is_half_space(model, a, tol)? || is_half_space(model, b, tol)? {
        ogeom_bail!(
            Construction,
            "the union with a half space is unbounded; a half space serves cut, \
             common and section"
        );
    }
    let (a, b, bake) = &baked_pair(model, a, b, tol)?;
    // Outward pieces bound the union. A same-domain pair with aligned
    // material keeps one copy, and one with opposed material is interior to
    // the union and vanishes.
    let built = fused_and_assembled(model, a, b, [true, true], tol, |p| {
        (p.state == PieceState::Out || (p.state == PieceState::OnAligned && !p.covered))
            .then_some(false)
    });
    // A union of two solids is never empty.
    let built = match built {
        Ok(built) if holds_nothing(model, &built.shape)? => {
            Err(ogeom_core::ogeom_err!(NotDone, "the union came out empty"))
        }
        other => other,
    };
    // The union of a solid and one lying within it is the outer one,
    // whatever contact their boundaries make.
    Ok(after_bake(bake, or_nested(model, built, a, b, true, tol)?))
}

/// Whether `piece` is read in or out at a probe beside a face of the other
/// solid that no section found cutting it, at `tol`.
///
/// Two surfaces crossing within the confusion of a touch are read as
/// touching: the crossing bounds no piece, and a piece read in or out at a
/// probe that near the other solid's face may lie on both sides of it.
/// Near is within twice the confusion of the face's surface, the reach of
/// the touch and as much again for where the touch is placed on it, or
/// twice what the two faces state together where that is more (a face
/// stands off its surface by what it states, so a crossing that shallow
/// may be read as a touch), and within as much of the box the model keeps
/// for the face, which holds every point of it to within the confusion,
/// allowed for: the surface's closed-form distance is no more than the
/// face's, and a probe that far off the box is that far off every point of
/// the face. A probe beside the surface but past the face's rim, over open
/// space, is not beside the face. A face whose box cannot be read counts as
/// near. Where a section of the two faces was found and cut the piece, they
/// were read as crossing, not touching, and the section bounds the pieces
/// of both: a strip as thin as the confusion beside a face it was cut off
/// along is read as it is. A piece that is its whole face was cut by
/// nothing, so a section found there bounds none of it: it is read beside
/// the face as though none were found (a ball's one piece, read at a probe
/// at its pole over a box face the pole dips into by what the face
/// states).
fn read_beside(
    model: &Model,
    fused: &pieces::GeneralFused,
    piece: &pieces::FacePiece,
    tol: Tolerances,
) -> bool {
    let (own, other) = if piece.from_a {
        (&fused.a, &fused.b)
    } else {
        (&fused.b, &fused.a)
    };
    let stated_own = own.faces.get(piece.face).map_or(0.0, |f| f.tolerance);
    let crossed = |k: usize| {
        fused.sections.iter().any(|s| {
            if piece.from_a {
                (s.face_a, s.face_b) == (piece.face, k)
            } else {
                (s.face_a, s.face_b) == (k, piece.face)
            }
        })
    };
    matches!(piece.state, PieceState::In | PieceState::Out)
        && other.faces.iter().enumerate().any(|(k, face)| {
            let reach = 2.0 * tol.confusion().max(stated_own + face.tolerance);
            pieces::clear_of(&face.surface, piece.probe).is_some_and(|d| d <= reach)
                && ogeom_algo::face_bounds(model, &face.face).map_or(true, |kept| {
                    kept.distance_to(piece.probe) <= reach + tol.confusion()
                })
                && (piece.whole || !crossed(k))
        })
}

/// The surface `face` stands on, placed as the face is, where it can be
/// read.
fn placed_surface(model: &Model, face: &Shape, tol: Tolerances) -> Option<SurfaceGeometry> {
    let data = model.node(face)?.data().as_face()?;
    let stored = model.geometry().surface(data.surface)?;
    let placement = face.transform(model.datums()).ok()?;
    stored.transformed(&placement, tol).ok()
}

/// Which of two solids lies within the other, where that is shown:
/// `Some(true)` for `b` within `a`, `Some(false)` for `a` within `b`.
///
/// Asked only once the general boolean has refused: boundaries that run
/// along each other within their tolerances (a pad sketched on a converted
/// part's own outline, its sides chords of the part's walls) defeat the
/// rebuild, and a solid within the other is what they usually are. It is
/// shown by the general fuse's own pieces: each is bounded by every
/// crossing of the two boundaries, so it lies on one side of the other
/// solid's boundary throughout, and the pieces read at the tolerance as
/// given, or where that refuses, at the loosest the solids state (not in
/// the run taking features for one only within what they state, which
/// that reading would take for one within the loosest anywhere). The
/// inner solid's pieces all lie in or on the outer one with their
/// material on the same side, and none of the outer's lies inside the
/// inner. Where neither reading is made, nothing is shown.
fn nested(model: &Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Option<bool>> {
    let mut loosest = tol.confusion();
    for shape in [a, b] {
        for kind in [ShapeType::Edge, ShapeType::Vertex] {
            for sub in explore_unique(model, shape, kind)? {
                let stated = match model.node(&sub).map(|n| n.data()) {
                    Some(NodeData::Edge(d)) => d.tolerance.get(),
                    Some(NodeData::Vertex(d)) => d.tolerance.get(),
                    _ => continue,
                };
                loosest = loosest.max(stated);
            }
        }
    }
    // A solid lies within the other only where each of its vertices does,
    // to within what the vertex states. The readings below classify
    // against a boundary within a band of ten thousand of their
    // confusions, at most the loosest the solids state: where a vertex of
    // each stands farther than that and its own tolerance out of the
    // other, no reading shows either within the other, and no fuse is run;
    // where one of them does, the fuse's reading of that one within the
    // other is not taken.
    // Out of the other's box, which holds all of it, is out of it; a vertex
    // within the box is asked of the other's boundary where that is one
    // solid, prepared at that band, which reads a point within the band of
    // it as on it.
    let reach = loosest.max(tol.confusion()) * 1e4 + tol.confusion();
    let may_lie_within = |inner: &Shape, outer: &Shape| -> OgeomResult<bool> {
        let bounds = ogeom_algo::shape_bounds(model, outer, tol)?;
        let mut within_box = Vec::new();
        for vertex in explore_unique(model, inner, ShapeType::Vertex)? {
            let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
                continue;
            };
            let at = vertex.transform(model.datums())?.apply(data.point);
            if bounds.distance_to(at) > data.tolerance.get() + reach {
                return Ok(false);
            }
            within_box.push(at);
        }
        // A band as wide as the box reads every point the box let through
        // as on the boundary: the boundary is not prepared to say so.
        if reach >= bounds.diagonal() {
            return Ok(true);
        }
        let solids = explore_unique(model, outer, ShapeType::Solid)?;
        let [outer] = solids.as_slice() else {
            return Ok(true);
        };
        #[cfg(feature = "test-hooks")]
        work::add(|w| w.nesting_boundaries += 1);
        let boundary = match ogeom_algo::SolidBoundary::of(model, outer, reach + loosest, tol) {
            Ok(boundary) => boundary,
            Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
            Err(_) => return Ok(true),
        };
        for at in within_box {
            if let Ok(ogeom_algo::Containment::Out) = boundary.holds(model, at, tol) {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let a_may = may_lie_within(a, b)?;
    let b_may = may_lie_within(b, a)?;
    if !a_may && !b_may {
        return Ok(None);
    }
    let mut fused = general_fuse_classified(model, a, b, None, None, tol);
    if let Err(ogeom_core::OgeomError::Cancelled) = fused {
        return Err(ogeom_core::OgeomError::Cancelled);
    }
    let mut read_at = tol;
    if fused.is_err() && loosest > tol.confusion() && !pieces::stated() {
        read_at = fuzzed(loosest, tol)?;
        fused = general_fuse_classified(model, a, b, None, None, read_at);
    }
    let fused = match fused {
        Ok(fused) => fused,
        Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
        Err(_) => return Ok(None),
    };
    // Read at a confusion wider than the boolean was given (the loosest
    // the solids state, or a retry's), two surfaces crossing within that
    // of a touch are read as touching (a ball's pole a micron into a box
    // is a crossing round a cap, read as the touch at the pole). Such a
    // reading shows nothing where a piece is read at a probe that near a
    // face of the other solid (see `read_beside`).
    if (read_at.confusion() > tol.confusion() || pieces::wider(read_at))
        && fused
            .pieces
            .iter()
            .any(|p| read_beside(model, &fused, p, read_at))
    {
        return Ok(None);
    }
    let within = |inner_from_a: bool| {
        fused.pieces.iter().all(|p| {
            if p.from_a == inner_from_a {
                matches!(p.state, PieceState::In | PieceState::OnAligned)
            } else {
                matches!(p.state, PieceState::Out | PieceState::OnAligned)
            }
        })
    };
    // A vertex standing out of the other past what it states shows the
    // reading wrong, whatever the pieces read.
    let shown = if b_may && within(false) && !stands_out(model, b, a, tol)? {
        Some(true)
    } else if a_may && within(true) && !stands_out(model, a, b, tol)? {
        Some(false)
    } else {
        None
    };
    Ok(shown)
}

/// Which of two solids lies within the other as their boundaries' samples
/// read: every sample of the inner one's boundary in or on the outer and
/// one strictly inside it, none of the outer's strictly inside the inner. `Some(true)` for `b` within
/// `a`, `Some(false)` for `a` within `b`. A reading, not a proof: the union
/// and the intersection fall back on it where [`nested`] shows nothing.
fn sampled_nested(
    model: &Model,
    a: &Shape,
    b: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<bool>> {
    sampled_relation(model, a, b, Relation::Nested, tol)
}

/// Whether two solids share no volume: no sample of either's boundary
/// strictly inside the other. Boxes apart settle it without sampling.
fn apart(model: &Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    let (box_a, box_b) = (
        ogeom_algo::shape_bounds(model, a, tol)?,
        ogeom_algo::shape_bounds(model, b, tol)?,
    );
    if !box_a.expanded(tol.confusion()).intersects(&box_b) {
        return Ok(true);
    }
    Ok(sampled_relation(model, a, b, Relation::Apart, tol)? == Some(true))
}

/// What [`sampled_relation`] reads of two boundaries.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Relation {
    /// Which solid lies within the other, as [`sampled_nested`] reads.
    Nested,
    /// Whether neither boundary enters the other solid: `Some(true)` when
    /// none does.
    Apart,
    /// Whether the first solid's boundary stands nowhere outside the
    /// second: `Some(true)` when no sample of it reads out.
    Covered,
}

/// Two solids' boundaries sampled and read against each other.
fn sampled_relation(
    model: &Model,
    a: &Shape,
    b: &Shape,
    relation: Relation,
    tol: Tolerances,
) -> OgeomResult<Option<bool>> {
    // The boundary's samples, each on its face's exact surface: the face
    // mesh's vertices, and its triangles' middles taken in the chart and
    // lifted, since a middle taken in space stands off a curved face by the
    // mesh's own sag. A triangle along a trim bending into the face reaches
    // past it by its chord's sag, and so may its middle: a middle is kept
    // only where it reads inside the trim drawn at `fine`.
    let samples = |shape: &Shape, fine: f64| -> OgeomResult<Vec<Point>> {
        let mut out = Vec::new();
        for face in explore_unique(model, shape, ShapeType::Face)? {
            let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
                continue;
            };
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "surface is not in this model");
            };
            let placement = face.transform(model.datums())?;
            let mesh =
                ogeom_mesh::triangulate_face(model, &face, ogeom_mesh::Deflection::default(), tol)?;
            out.extend(mesh.positions.iter().copied());
            if !mesh.has_parameters() {
                continue;
            }
            let trim = ogeom_algo::classify::FaceTrim::of(
                model,
                &face,
                ogeom_mesh::Deflection {
                    chord: fine,
                    ..ogeom_mesh::Deflection::default()
                },
                tol,
            )?;
            for [p, q, r] in (0..mesh.triangles.len()).filter_map(|i| mesh.triangle_parameters(i)) {
                let (u, v) = ((p.0 + q.0 + r.0) / 3.0, (p.1 + q.1 + r.1) / 3.0);
                if trim.holds(model, (u, v), 0.0, tol)? == Containment::In {
                    out.push(placement.apply(surface.point_at(u, v, tol)?));
                }
            }
        }
        Ok(out)
    };
    // Every sample on the right side: `allowed` names the containments that
    // fit. An ambiguous sample says nothing. A boundary most of whose
    // samples say nothing is not settled.
    let all_read = |points: &[Point],
                    boundary: &ogeom_algo::SolidBoundary,
                    allowed: &dyn Fn(Containment) -> bool|
     -> OgeomResult<bool> {
        let mut unread = 0_usize;
        for p in points {
            ogeom_core::progress::checkpoint()?;
            match boundary.holds(model, *p, tol) {
                Ok(says) if allowed(says) => {}
                Ok(_) => return Ok(false),
                Err(ogeom_core::OgeomError::NotDone(_)) => unread += 1,
                Err(e) => return Err(e),
            }
        }
        Ok(unread * 10 <= points.len())
    };
    // Read at the looseness the solids state: a converted part's walls are
    // fits standing off its mesh's points, and a solid drawn on those
    // points lies on the walls only to that.
    let mut loosest = tol.confusion();
    for shape in [a, b] {
        for kind in [ShapeType::Edge, ShapeType::Vertex] {
            for sub in explore_unique(model, shape, kind)? {
                let stated = match model.node(&sub).map(|n| n.data()) {
                    Some(NodeData::Edge(d)) => d.tolerance.get(),
                    Some(NodeData::Vertex(d)) => d.tolerance.get(),
                    _ => continue,
                };
                loosest = loosest.max(stated);
            }
        }
    }
    // The rings are polylined at the band the caller's tolerance sets, or
    // at the solids' own looseness where that is coarser. Taken from the
    // loosened tolerance instead, a few microns of slop would polyline the
    // rings at tens of millimetres, and every ray would land within that of
    // some trim and read nothing.
    let band = (tol.confusion() * 1e4).max(loosest);
    let tol = if loosest > tol.confusion() {
        fuzzed(loosest, tol)?
    } else {
        tol
    };
    let (of_a, of_b) = (
        ogeom_algo::SolidBoundary::of(model, a, band, tol)?,
        ogeom_algo::SolidBoundary::of(model, b, band, tol)?,
    );
    let (on_a, on_b) = (samples(a, band)?, samples(b, band)?);
    if relation == Relation::Apart {
        let clear = all_read(&on_a, &of_b, &|c| c != Containment::In)?
            && all_read(&on_b, &of_a, &|c| c != Containment::In)?;
        return Ok(Some(clear));
    }
    if relation == Relation::Covered {
        return Ok(Some(all_read(&on_a, &of_b, &|c| c != Containment::Out)?));
    }
    // A boundary every sample of which reads on the other shows no side
    // of it: a box standing a hair inside another's void reads on its
    // walls throughout, as one standing a hair inside the other would. So
    // the inner one must also stand strictly inside the outer somewhere.
    let within = |inner: &[Point],
                  outer_boundary: &ogeom_algo::SolidBoundary,
                  outer: &[Point],
                  inner_boundary: &ogeom_algo::SolidBoundary|
     -> OgeomResult<bool> {
        let inside = std::cell::Cell::new(false);
        let in_or_on = |c: Containment| {
            inside.set(inside.get() || c == Containment::In);
            c != Containment::Out
        };
        Ok(all_read(inner, outer_boundary, &in_or_on)?
            && inside.get()
            && all_read(outer, inner_boundary, &|c| c != Containment::In)?)
    };
    if within(&on_b, &of_a, &on_a, &of_b)? && !pokes_out(model, b, a, &of_a, tol)? {
        return Ok(Some(true));
    }
    if within(&on_a, &of_b, &on_b, &of_a)? && !pokes_out(model, a, b, &of_b, tol)? {
        return Ok(Some(false));
    }
    Ok(None)
}

/// Whether `inner`'s boundary pokes out through `outer`'s between the
/// samples [`nested`] reads.
///
/// A drum a few microns wider than the box it stands in bulges out of each
/// wall along a strip a fraction of a millimetre wide, and samples a mesh's
/// chord apart step over it. So each inner face climbs its own chart from
/// the samples standing nearest each outer face, toward that face's outside,
/// and the furthest point reached is asked of the outer boundary: out there,
/// and on the inner face, the inner solid is not within the outer.
fn pokes_out(
    model: &Model,
    inner: &Shape,
    outer: &Shape,
    outer_boundary: &ogeom_algo::SolidBoundary,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    use ogeom_geom::Transformable as _;
    // A start this close to a wall, inside it, may sit beside a bulge the
    // samples straddle: a chord's sag, a few times over.
    let deflection = ogeom_mesh::Deflection::default();
    let reach = deflection.chord * 4.0;
    // The starts climbed per inner face and wall: the nearest few, which
    // stand beside the bulges if there are any.
    const STARTS: usize = 6;
    let placed = |face: &Shape| -> OgeomResult<SurfaceGeometry> {
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "surface is not in this model");
        };
        surface.transformed(&face.transform(model.datums())?, tol)
    };
    // Each outer face: its surface placed, which way its outside lies, and
    // the box a near start stands in.
    let mut walls = Vec::new();
    for face in explore_unique(model, outer, ShapeType::Face)? {
        let outward = if face.orientation() == ogeom_topo::Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let bound = ogeom_algo::shape_bounds(model, &face, tol)?.expanded(reach);
        walls.push((placed(&face)?, outward, bound));
    }
    // How far a point stands outside a wall's surface, along its normal.
    let outside = |p: Point, wall: &(SurfaceGeometry, f64, ogeom_math::Aabb)| -> Option<f64> {
        let found = ogeom_algo::project_on_surface(&wall.0, p, 8, tol).ok()?;
        let (u, v) = found.parameters;
        let n = wall.0.normal_at(u, v, tol).ok()?;
        Some((p - found.point).dot(n.vector()) * wall.1)
    };
    for face in explore_unique(model, inner, ShapeType::Face)? {
        ogeom_core::progress::checkpoint()?;
        let surface = placed(&face)?;
        let mesh = ogeom_mesh::triangulate_face(model, &face, deflection, tol)?;
        if !mesh.has_parameters() {
            continue;
        }
        let corners: Vec<[(f64, f64); 3]> = (0..mesh.triangles.len())
            .filter_map(|i| mesh.triangle_parameters(i))
            .collect();
        let Some(&[first, ..]) = corners.first() else {
            continue;
        };
        let (mut lo, mut hi) = (first, first);
        for &(u, v) in corners.iter().flatten() {
            lo = (lo.0.min(u), lo.1.min(v));
            hi = (hi.0.max(u), hi.1.max(v));
        }
        let span = (hi.0 - lo.0).max(hi.1 - lo.1);
        if span <= 0.0 {
            continue;
        }
        let lift = |at: (f64, f64)| surface.point_at(at.0, at.1, tol);
        let mut starts: Vec<(f64, f64)> = mesh.vertex_parameters().into_iter().flatten().collect();
        for &[p, q, r] in &corners {
            starts.push(((p.0 + q.0 + r.0) / 3.0, (p.1 + q.1 + r.1) / 3.0));
        }
        for wall in &walls {
            let mut near: Vec<((f64, f64), f64)> = Vec::new();
            for &at in &starts {
                let p = lift(at)?;
                if !wall.2.contains(p) {
                    continue;
                }
                if let Some(d) = outside(p, wall)
                    && d >= -reach
                {
                    near.push((at, d));
                }
            }
            near.sort_by(|x, y| y.1.total_cmp(&x.1));
            near.truncate(STARTS);
            for (start, d) in near {
                // A pattern search in the chart, held to the face's own
                // parameter box: a step each way along u and v, halved
                // where none climbs.
                let (mut at, mut best, mut step) = (start, d, span * 0.05);
                let mut rounds = 0;
                while step > span * 1e-7 && rounds < 400 {
                    rounds += 1;
                    let mut climbed = false;
                    for (du, dv) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
                        let next = ((at.0 + du).clamp(lo.0, hi.0), (at.1 + dv).clamp(lo.1, hi.1));
                        if let Ok(q) = lift(next)
                            && let Some(g) = outside(q, wall)
                            && g > best
                        {
                            (at, best) = (next, g);
                            climbed = true;
                        }
                    }
                    if !climbed {
                        step *= 0.5;
                    }
                }
                if best <= tol.confusion() {
                    continue;
                }
                let q = lift(at)?;
                if ogeom_algo::classify_on_face(model, &face, q, deflection, tol)?
                    != Containment::Out
                    && outer_boundary
                        .holds(model, q, tol)
                        .is_ok_and(|c| c == Containment::Out)
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// A boolean's result, or where the general boolean refused and one solid
/// lies within the other (as [`nested`] shows it or, where that shows
/// nothing, [`sampled_nested`] reads it), the answer that nesting gives: the outer one for
/// a union (`outer` true), the inner one for an intersection. The solid
/// returned is that argument itself, the other's faces deleted.
fn or_nested(
    model: &mut Model,
    built: OgeomResult<Built>,
    a: &Shape,
    b: &Shape,
    outer: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let refusal = match built {
        Ok(built) => return Ok(built),
        Err(e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_))) => {
            return Err(e);
        }
        Err(e) if welded_shut(&e) => return Err(e),
        Err(e) => e,
    };
    // The run taking two features for one only within what they state
    // reads the nesting from pieces at the confusion as given alone (see
    // `nested`), not from samples.
    let shown = match nested(model, a, b, tol)? {
        Some(b_in_a) => Some(b_in_a),
        None if pieces::stated() => None,
        None => match sampled_nested(model, a, b, tol)? {
            Some(true) if stands_out(model, b, a, tol)? => None,
            Some(false) if stands_out(model, a, b, tol)? => None,
            shown => shown,
        },
    };
    let Some(b_in_a) = shown else {
        return Err(refusal);
    };
    // For the union the container stands. For the intersection, what it
    // contains.
    let (kept, gone) = if b_in_a == outer { (a, b) } else { (b, a) };
    let mut history = ogeom_algo::History::new();
    for face in explore_unique(model, gone, ShapeType::Face)? {
        history.delete(&face);
    }
    Ok(Built::new(kept.clone(), history))
}

/// Whether a vertex of `inner` lies out of every solid of `outer` by more
/// than it states and a confusion, and by more than the loosest tolerance
/// each solid's faces state, summed: a layer no thicker than that may go,
/// and one thicker shows `inner` not within `outer`. Out is read exactly:
/// against the true surfaces, within that of a face read as on it, and
/// within the ring chord of a trim too. A boundary that cannot be prepared,
/// or a point no ray settles, shows nothing.
///
/// The prepared boundary reads a point on a face only within the face's
/// own tolerance and its box, grown by the chord: a vertex it reads out is
/// read again against each face of `outer` whose box, grown by that much,
/// holds it, within what the vertex is read at, and is not out where one
/// of those faces reads it in or on. A face that cannot read it leaves it
/// out.
fn stands_out(model: &Model, inner: &Shape, outer: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    let mut summed = 0.0;
    for shape in [inner, outer] {
        let mut loosest = tol.confusion();
        for face in explore_unique(model, shape, ShapeType::Face)? {
            if let Some(NodeData::Face(d)) = model.node(&face).map(|n| n.data()) {
                loosest = loosest.max(d.tolerance.get());
            }
        }
        summed += loosest;
    }
    let mut boundaries = Vec::new();
    for solid in explore_unique(model, outer, ShapeType::Solid)? {
        match ogeom_algo::SolidBoundary::of(model, &solid, tol.confusion() * 1e4, tol) {
            Ok(boundary) => boundaries.push(boundary),
            Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
            Err(_) => return Ok(false),
        }
    }
    if boundaries.is_empty() {
        return Ok(false);
    }
    let chord = tol.confusion() * 1e4;
    let deflection = ogeom_mesh::Deflection {
        chord,
        angular: 0.05,
        ..ogeom_mesh::Deflection::default()
    };
    // Each face of `outer` with its box, read the first time a vertex reads
    // out. A box found on a mesh may fall short by the mesh's chord.
    let mut faces: Option<Vec<(Shape, ogeom_math::Aabb)>> = None;
    let mut near_a_face = |at: Point, read: Tolerances| -> OgeomResult<bool> {
        if faces.is_none() {
            let mut boxed = Vec::new();
            for face in explore_unique(model, outer, ShapeType::Face)? {
                let bound = match model.face_bounds(&face) {
                    Some(kept) => kept,
                    None => ogeom_algo::shape_bounds(model, &face, tol)?,
                };
                boxed.push((
                    face,
                    bound.expanded(ogeom_mesh::Deflection::default().chord),
                ));
            }
            faces = Some(boxed);
        }
        for (face, bound) in faces.iter().flatten() {
            if !bound.expanded(read.confusion() + chord).contains(at) {
                continue;
            }
            // A face that cannot read the point leaves it standing out.
            match ogeom_algo::classify_on_face(model, face, at, deflection, read) {
                Ok(ogeom_algo::Containment::In | ogeom_algo::Containment::On) => return Ok(true),
                Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
                _ => {}
            }
        }
        Ok(false)
    };
    for vertex in explore_unique(model, inner, ShapeType::Vertex)? {
        let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
            continue;
        };
        let at = vertex.transform(model.datums())?.apply(data.point);
        let read = fuzzed((data.tolerance.get() + tol.confusion()).max(summed), tol)?;
        let mut out = true;
        for boundary in &boundaries {
            match boundary.holds(model, at, read) {
                Ok(ogeom_algo::Containment::Out) => {}
                Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
                _ => {
                    out = false;
                    break;
                }
            }
        }
        if out && !near_a_face(at, read)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The intersection of two solids.
///
/// Either argument may instead be a sheet (a face, a shell or a compound of
/// those) when the other is a solid or a half space: the result is then the
/// part of the sheet inside the other. Each face of the sheet is split where
/// the other's boundary crosses it, and the pieces inside are sewn along the
/// edges they share into one shell, or a compound of shells where they fall
/// apart, or an empty compound where none is inside. Each piece lies on its
/// face's surface, and the history records each against the face it came
/// from and every face nothing is kept of as deleted.
///
/// # Errors
///
/// As [`fuse`].
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for two
/// sheets, which share no volume.
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where a piece of
/// a sheet lies on the other's boundary, which keeps it on neither side.
pub fn common(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    match (is_sheet(model, a)?, is_sheet(model, b)?) {
        (true, true) => ogeom_bail!(
            Construction,
            "two sheets share no volume to keep; split_sheet splits one by the other"
        ),
        (true, false) => trimmed_sheet(model, a, b, true, tol),
        (false, true) => trimmed_sheet(model, b, a, true, tol),
        (false, false) => {
            let built = noting_held(model, |model| {
                ball_chart::with_poles_clear(model, a, b, tol, |model, a, b| {
                    settled(model, tol, [a, b], |model, tol| {
                        common_once(model, a, b, tol)
                    })
                })
            })?;
            sub_shapes::with_sub_shapes(model, [a, b], built, tol)
        }
    }
}

fn common_once(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    let (a, b) = (
        &resolved_half_space(model, a, b, tol)?,
        &resolved_half_space(model, b, a, tol)?,
    );
    let (a, b, bake) = &baked_pair(model, a, b, tol)?;
    // Inward pieces bound the intersection. An aligned same-domain pair
    // bounds it too, once. An opposed pair encloses no volume between them.
    let built = fused_and_assembled(model, a, b, [false, false], tol, |p| {
        (p.state == PieceState::In || (p.state == PieceState::OnAligned && !p.covered))
            .then_some(false)
    });
    // Nothing in common is an answer only where the two share no volume.
    let built = match built {
        Ok(built) if holds_nothing(model, &built.shape)? && !apart(model, a, b, tol)? => {
            Err(ogeom_core::ogeom_err!(
                NotDone,
                "the intersection came out empty though the solids overlap"
            ))
        }
        other => other,
    };
    // The intersection of a solid and one lying within it is the inner one.
    Ok(after_bake(bake, or_nested(model, built, a, b, false, tol)?))
}

/// The refusal of a run whose rebuild left nothing of the pieces it kept.
const WELDED_SHUT: &str = "the rebuild welded shut every piece the operation kept: a layer thinner than \
     the weld and thicker than the tolerances its faces state";

/// The refusal of a run at a wider confusion that keeps a piece read in
/// or out within that of the other solid's surface.
const MARGINAL_READ: &str = "a run at a wider confusion read a piece in or out at a probe \
     within that of the other solid's surface, where a crossing it read as a touch may cut it";

/// The refusal of a run welding past what features state whose rebuild
/// left nothing of the pieces it kept of a face.
const WELDED_FACE: &str = "the rebuild welded shut every piece the operation kept of a face: a \
     layer thinner than the weld and thicker than the tolerances its faces state";

thread_local! {
    /// Whether a run of [`fused_and_assembled`] on this thread kept a
    /// piece, since the last began: a piece of the first solid out of the
    /// second, or of the second within the first, which no first solid
    /// lying within the second has.
    static KEPT_ANY: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Whether any run on this thread kept a piece since [`take_kept`] last
    /// read it.
    static KEPT_SINCE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a run of [`fused_and_assembled`] on this thread kept a piece
/// since this was last asked, and from now none has.
pub(crate) fn take_kept() -> bool {
    KEPT_SINCE.replace(false)
}

/// Marks a piece kept on this thread, where `kept`, for [`take_kept`].
pub(crate) fn mark_kept(kept: bool) {
    KEPT_SINCE.set(KEPT_SINCE.get() || kept);
}

/// Whether `e` is [`WELDED_SHUT`]: the operands are not nested, whatever
/// their samples read, since a kept piece stands clear of the other solid.
fn welded_shut(e: &ogeom_core::OgeomError) -> bool {
    matches!(e, ogeom_core::OgeomError::NotDone(ogeom_core::Cause::Static(m)) if *m == WELDED_SHUT)
}

/// Two solids fused generally and the pieces `keep` takes assembled, each
/// with whether it is turned over; `keep_aside` says, per solid, whether
/// its faces outside the other are kept.
///
/// The faces each solid has clear of the other are set aside first and
/// come through untouched. Where that cannot be assembled (an edge the
/// faces set aside share would have to move), every face is taken.
fn fused_and_assembled(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    keep_aside: [bool; 2],
    tol: Tolerances,
    keep: impl Fn(&FacePiece) -> Option<bool>,
) -> OgeomResult<Built> {
    KEPT_ANY.set(false);
    let run = |model: &mut Model, aside: Option<&[aside::Aside; 2]>, apart: Option<&KeptApart>| {
        // What the run whose result is returned reads, not an earlier one.
        pieces::MAY_BE_FLAT.set(true);
        pieces::CLEAR_FACES.take();
        let fused = general_fuse_classified(model, a, b, aside, apart, tol)?;
        if pieces::stated() {
            if let Some(so_far) = pieces::FEATURES_STATE.get() {
                let mut most = fused
                    .sections
                    .iter()
                    .map(|s| s.tolerance)
                    .fold(so_far, f64::max);
                let gathered = fused.a.faces.iter().chain(&fused.b.faces).map(|f| &f.face);
                for loosest in pieces::loosest_under(model, gathered)? {
                    most = most.max(loosest);
                }
                pieces::FEATURES_STATE.set(Some(most));
            }
            pieces::GATHERED.with_borrow_mut(|gathered| {
                gathered.extend(
                    fused
                        .a
                        .faces
                        .iter()
                        .chain(&fused.b.faces)
                        .map(|f| f.face.clone()),
                );
            });
        }
        let kept: Vec<(usize, bool)> = fused
            .pieces
            .iter()
            .enumerate()
            .filter_map(|(i, p)| keep(p).map(|flip| (i, flip)))
            .collect();
        KEPT_ANY.set(KEPT_ANY.get() || !kept.is_empty());
        KEPT_SINCE.set(KEPT_SINCE.get() || !kept.is_empty());
        // A run at a wider confusion reads two surfaces crossing within
        // that as touching (see `read_beside`): keeping whole a piece read
        // beside the other solid's face keeps what the crossing would have
        // cut away (a ball's pole a micron into a box, kept as the whole
        // ball for their intersection).
        if pieces::wider(tol)
            && kept
                .iter()
                .any(|&(i, _)| read_beside(model, &fused, &fused.pieces[i], tol))
        {
            return Err(ogeom_core::OgeomError::NotDone(ogeom_core::Cause::Static(
                MARGINAL_READ,
            )));
        }
        let built = assemble_result(model, &fused, &kept, keep_aside, a, b, tol)?;
        // A piece is kept where it reads clear of the other solid by more
        // than either states at its probe. Every one of them gone from the
        // result is not an answer, in any run: corners welded within what
        // they state may still bound a layer thicker than that between
        // them, as a wedge's thick end is. Where the layer lies within the
        // sum of what its faces state, the run at that sum gives the empty
        // result (see `pieces::at_summed`).
        if !kept.is_empty() && holds_nothing(model, &built.shape)? {
            return Err(ogeom_core::OgeomError::NotDone(ogeom_core::Cause::Static(
                WELDED_SHUT,
            )));
        }
        // A run welding past what features state (the fixed welds, a wider
        // confusion) that welds a face's every kept piece shut closes a
        // layer thicker than what its faces state: not an answer, unless
        // what the face bounds is stated away (see `lost`). A run welding
        // only within what features state drops a piece whole only where
        // its corners lie within that. A run at a wider confusion answers
        // as well for the faces the runs at the confusion as given kept a
        // piece of: it may read a layer they kept as one surface and keep
        // no piece of its face at all.
        if pieces::at_given(tol) && !kept.is_empty() {
            lost::note_kept_faces(&fused, &kept, tol)?;
        }
        let lost = !pieces::stated()
            && (!kept.is_empty()
                && lost::lost_a_kept_face(model, &fused, &kept, &built, pieces::summed(tol), tol)?
                || pieces::wider(tol)
                    && lost::lost_a_face_kept_as_given(
                        model,
                        &fused,
                        &built,
                        pieces::summed(tol),
                        tol,
                    )?);
        if lost {
            pieces::FACE_WELDED.set(true);
            return Err(ogeom_core::OgeomError::NotDone(ogeom_core::Cause::Static(
                WELDED_FACE,
            )));
        }
        // In a run that welds only within what features state, a kept piece
        // whose probe stands farther than the sum of what the two sides
        // state from every other face of either solid has no other face
        // within that of its probe (see `pieces::MAY_BE_FLAT` for what that
        // shows and what it does not). A face is that far where its
        // surface's closed-form distance is, which is no more than the
        // face's, or the box the model keeps for it, which holds every point
        // of it to within the confusion, stands farther by a confusion more.
        // The faces set aside count as the gathered ones do.
        if pieces::stated() {
            let reach = pieces::summed(tol);
            let far = |bounds: &ogeom_math::Aabb, p: Point| {
                bounds.distance_to(p) > reach + tol.confusion()
            };
            let off = |surface: &SurfaceGeometry, p: Point| {
                pieces::clear_of(surface, p).is_some_and(|d| d > reach)
            };
            // Each face set aside with its box and, read the first time a
            // probe comes within it, its surface.
            let set_aside: Vec<_> = aside
                .iter()
                .flat_map(|aside| aside.iter())
                .flat_map(|aside| aside.faces.iter())
                .map(|(face, _)| {
                    (
                        face,
                        ogeom_algo::face_bounds(model, face).ok(),
                        std::cell::OnceCell::new(),
                    )
                })
                .collect();
            let beyond_aside = |(face, bounds, surface): &(
                &Shape,
                Option<ogeom_math::Aabb>,
                std::cell::OnceCell<Option<SurfaceGeometry>>,
            ),
                                p: Point| {
                bounds.as_ref().is_some_and(|b| far(b, p))
                    || surface
                        .get_or_init(|| placed_surface(model, face, tol))
                        .as_ref()
                        .is_some_and(|surface| off(surface, p))
            };
            let clear_at = |i: usize| {
                let piece = &fused.pieces[i];
                let (own, other) = if piece.from_a {
                    (&fused.a, &fused.b)
                } else {
                    (&fused.b, &fused.a)
                };
                let clear = |face: &GFace| {
                    off(&face.surface, piece.probe)
                        || ogeom_algo::face_bounds(model, &face.face)
                            .is_ok_and(|b| far(&b, piece.probe))
                };
                other.faces.iter().all(clear)
                    && own
                        .faces
                        .iter()
                        .enumerate()
                        .all(|(fi, face)| fi == piece.face || clear(face))
                    && set_aside.iter().all(|face| beyond_aside(face, piece.probe))
            };
            // Each face of the solids, by whether every piece of it kept is
            // clear: a solid every face of which is an image of such a face
            // is read as a run whose every piece is clear.
            let mut faces: ogeom_core::FastMap<(bool, usize), bool> =
                ogeom_core::FastMap::default();
            for &(i, _) in &kept {
                let piece = &fused.pieces[i];
                let clear = faces.entry((piece.from_a, piece.face)).or_insert(true);
                *clear = *clear && clear_at(i);
            }
            if faces.values().all(|&clear| clear) {
                pieces::MAY_BE_FLAT.set(false);
            } else {
                pieces::CLEAR_FACES.set(
                    faces
                        .iter()
                        .filter(|&(_, &clear)| clear)
                        .map(|(&(from_a, face), _)| {
                            if from_a {
                                fused.a.faces[face].face.clone()
                            } else {
                                fused.b.faces[face].face.clone()
                            }
                        })
                        .collect(),
                );
            }
        }
        Ok(built)
    };
    // A crossing the fill kept apart from a corner is checked in the
    // result: where the rebuild folded it into the corner's vertex anyway,
    // left an edge shorter than its vertices' tolerance there, or refused
    // to build at all, the run goes again with the crossing snapped onto
    // the corner, as it was before. The second run starts from what the
    // first widened put back.
    let attempt = |model: &mut Model, aside: Option<&[aside::Aside; 2]>| {
        let mark = model.note_widened();
        let kept_apart = KeptApart::default();
        let first = run(model, aside, Some(&kept_apart));
        let kept_apart = kept_apart
            .into_inner()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        #[cfg(feature = "test-hooks")]
        let first = match first {
            Ok(_) if !kept_apart.is_empty() && work::is_apart_refused() => Err(
                ogeom_core::ogeom_err!(NotDone, "the run keeping crossings apart was refused"),
            ),
            other => other,
        };
        // A check that cannot be made is taken as a fold: the snap is the
        // result that was trusted before. A cancelled check is cancelled.
        let folded = match &first {
            _ if kept_apart.is_empty() => false,
            Ok(built) => match folded_apart(model, &built.shape, &kept_apart, tol) {
                Ok(folded) => folded,
                Err(ogeom_core::OgeomError::Cancelled) => {
                    model.keep_widened(mark);
                    return Err(ogeom_core::OgeomError::Cancelled);
                }
                Err(_) => true,
            },
            Err(ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_)) => false,
            Err(_) => true,
        };
        if !folded {
            model.keep_widened(mark);
            return first;
        }
        model.undo_widened(mark);
        #[cfg(feature = "test-hooks")]
        work::add(|w| w.apart_reruns += 1);
        run(model, aside, None)
    };
    if let Ok(Some(aside)) = aside::set_aside(model, a, b, tol) {
        // The faces set aside keep the solids' own edges and vertices, and
        // what the attempt widens of those is put back where it fails: the
        // solids are given back as they came, and taking every face starts
        // from them.
        let mark = model.note_widened();
        match attempt(model, Some(&aside)) {
            Ok(built) => {
                model.keep_widened(mark);
                return Ok(built);
            }
            Err(e) => {
                model.undo_widened(mark);
                if matches!(e, ogeom_core::OgeomError::Cancelled) {
                    return Err(e);
                }
            }
        }
    }
    attempt(model, None)
}

/// Whether the rebuild folded a crossing the fill kept apart into the
/// corner it was kept from: the crossing's vertex in the result is the
/// corner's, or an edge at the crossing's vertex runs back to it without
/// closing, or between two vertices no farther apart than either's
/// tolerance. The crossing's vertex and the corner's are each the result's
/// vertex holding the point within its tolerance, if any: a point the
/// result dropped matches none. Two vertices whose tolerances overlap with
/// no edge between them are left to the shell's own check.
fn folded_apart(
    model: &Model,
    shape: &Shape,
    kept_apart: &[(Point, Point)],
    tol: Tolerances,
) -> OgeomResult<bool> {
    #[cfg(feature = "test-hooks")]
    if work::is_snapped() {
        return Ok(true);
    }
    let vertices: Vec<(Shape, Point, f64)> = explore_unique(model, shape, ShapeType::Vertex)?
        .into_iter()
        .filter_map(|v| {
            let node = model.node(&v)?;
            let point = node.data().as_vertex()?.point;
            let own = node.data().tolerance().map_or(0.0, |t| t.get());
            Some((v, point, own.max(tol.confusion())))
        })
        .collect();
    // Every vertex whose tolerance holds `p`: a small vertex nearer the
    // point does not hide a wide one that holds it too.
    let holding = |p: Point| -> Vec<_> {
        vertices
            .iter()
            .filter(|(_, at, reach)| at.distance(p) <= *reach)
            .map(|(v, ..)| v.node())
            .collect()
    };
    let mut crossing_vertices = Vec::new();
    for (crossing, corner) in kept_apart {
        let own = holding(*crossing);
        if holding(*corner).iter().any(|v| own.contains(v)) {
            return Ok(true);
        }
        crossing_vertices.extend(own);
    }
    let reach_of = |v: &Shape| {
        vertices
            .iter()
            .find(|(w, ..)| w.node() == v.node())
            .map_or(tol.confusion(), |(.., reach)| *reach)
    };
    for edge in explore_unique(model, shape, ShapeType::Edge)? {
        let Some((v0, v1)) = ogeom_algo::edge_vertices(model, &edge)? else {
            continue;
        };
        if !crossing_vertices.contains(&v0.node()) && !crossing_vertices.contains(&v1.node()) {
            continue;
        }
        let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &edge, tol)? else {
            continue;
        };
        let span = curve.point_at(lo, tol)?.distance(curve.point_at(hi, tol)?);
        let reach = reach_of(&v0).max(reach_of(&v1));
        // An edge on one vertex is fine where it closes (a full circle);
        // between two, its ends must stand clear of both tolerances.
        let folded = if v0.node() == v1.node() {
            span > reach
        } else {
            span <= reach
        };
        if folded {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a boolean's result has no face: an empty compound, or one of
/// empty shells.
pub(crate) fn holds_nothing(model: &Model, shape: &Shape) -> OgeomResult<bool> {
    // Down from the shape until the first face, which settles it.
    let mut stack = vec![shape.clone()];
    while let Some(at) = stack.pop() {
        let Some(node) = model.node(&at) else {
            ogeom_bail!(Dangling, "shape refers to a node not in this model");
        };
        match node.kind() {
            ShapeType::Face => return Ok(false),
            ShapeType::Compound | ShapeType::CompSolid | ShapeType::Solid | ShapeType::Shell => {
                stack.extend(node.children().iter().cloned());
            }
            _ => {}
        }
    }
    Ok(true)
}

/// The first solid with the second removed.
///
/// The pieces of `b` that close the cut into `a`'s material bound the removed
/// volume from `b`'s side, so they join the result with their material side
/// flipped.
///
/// `a` may instead be a sheet (a face, a shell or a compound of those) when
/// `b` is a solid or a half space: the result is then the part of the sheet
/// outside `b`, made as [`common`] makes the part inside.
///
/// # Errors
///
/// As [`common`].
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// `b` is a sheet, which bounds no volume to remove.
pub fn cut(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    if is_sheet(model, b)? {
        ogeom_bail!(
            Construction,
            "a sheet bounds no volume to cut away; split_sheet splits by a sheet"
        );
    }
    if is_sheet(model, a)? {
        return trimmed_sheet(model, a, b, false, tol);
    }
    let built = noting_held(model, |model| {
        ball_chart::with_poles_clear(model, a, b, tol, |model, a, b| {
            settled(model, tol, [a, b], |model, tol| cut_once(model, a, b, tol))
        })
    })?;
    sub_shapes::with_sub_shapes(model, [a, b], built, tol)
}

/// [`cut`], where `b` is a blend's wedge, or a compound of wedges standing
/// apart, that sits flush on `a`: each wedge bounded by planar seats lying
/// on faces of `a` and one strip of a cylinder, the blend; or each a rim's
/// wedge, an annulus of a plane and a band of a cylinder about one axis
/// lying on faces of `a`, and the quarter of a torus's tube between them;
/// or a piece of a rim's wedge between two planar ends through its axis,
/// at most half a turn, each seat and end lying on a face of `a`.
/// Where every seat lies within the face it is on, facing its way, and no
/// other face of `a` reaches into the wedge, the faces the seats lie on are
/// trimmed along the wedge's own edges and the blends close what is left:
/// the general fuse is not run, and the result and its history are those
/// it gives. A straight band's wedge whose end runs, at a block's corner,
/// into a blend of `a` of its radius rounding the face it rounds is trimmed
/// so as its part inside `a`, cut back at the mitre where the two blends
/// cross. Where `b` mixes rims' wedges with other lumps, each rim's box
/// standing further from every other lump's than the boolean welds, the
/// rims are trimmed out so and the other lumps cut from what is left, to
/// the solid and history the general fuse gives cutting all of `b`.
/// Where `b` is a slab, or a compound of slabs standing apart, sunk from
/// a planar or cylindrical face of `a`: its top the exact copy of that
/// face, its walls its top's edges swept along the face's normal into `a`,
/// and no other face of `a` coming near it, the face and the top are taken
/// out and the slab's other faces turned to close the cut, to the solid and
/// history the general fuse gives.
/// Otherwise, and where `a` or `b` is anything else, this is [`cut`].
///
/// # Errors
///
/// As [`cut`].
pub fn cut_seated(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    if is_sheet(model, a)? || is_sheet(model, b)? {
        return cut(model, a, b, tol);
    }
    let built = noting_held(model, |model| {
        ball_chart::with_poles_clear(model, a, b, tol, |model, a, b| {
            match seated::seated_cut(model, a, b, false, tol) {
                Ok(Some(built)) => return Ok(built),
                Err(
                    e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_)),
                ) => {
                    return Err(e);
                }
                Ok(None) | Err(_) => {}
            }
            let rest = |model: &mut Model, a: &Shape, b: &Shape| {
                settled(model, tol, [a, b], |model, tol| cut_once(model, a, b, tol))
            };
            match seated::rings_first(model, a, b, false, tol, rest) {
                Ok(Some(built)) => return Ok(built),
                Err(
                    e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_)),
                ) => {
                    return Err(e);
                }
                Ok(None) | Err(_) => {}
            }
            settled(model, tol, [a, b], |model, tol| cut_once(model, a, b, tol))
        })
    })?;
    sub_shapes::with_sub_shapes(model, [a, b], built, tol)
}

/// [`fuse`], where `b` is a concave rim's blend wedge, or a compound of
/// such wedges standing apart, that sits flush on `a`: each an annulus of a
/// plane and a band of a cylinder about one axis lying on faces of `a`,
/// facing against them, and the quarter of a torus's tube between them; or
/// a concave straight band's wedge or a piece of a rim's, as [`cut_seated`]
/// reads them, its seats lying on faces of `a` facing against them.
/// Where every seat lies within the face it is on and no other face of `a`
/// reaches into the region the wedge lies in, the faces the seats lie on are
/// trimmed along the wedge's own edges and the blends close what is left:
/// the general fuse is not run, and the result and its history are those
/// it gives. Where `b` mixes such wedges with other lumps, each rim's box
/// standing further from every other lump's than the boolean welds, the
/// rims are filled so and the other lumps fused on to what is left, to the
/// solid and history the general fuse gives fusing all of `b`. Where `b`
/// is a slab, or a compound of slabs standing apart, standing on a planar
/// or cylindrical face of `a`: its bottom the exact copy of that face
/// faced the other way, its walls its bottom's edges swept along the
/// face's normal out of `a`, and no other face of `a` coming near it, the
/// face and the bottom are taken out and the walls joined to the faces
/// beside it, to the solid and history the general fuse gives. Otherwise,
/// and where `a` or `b` is anything else, this is [`fuse`].
///
/// # Errors
///
/// As [`fuse`].
pub fn fuse_seated(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    if is_sheet(model, a)? || is_sheet(model, b)? {
        return fuse(model, a, b, tol);
    }
    let built = noting_held(model, |model| {
        ball_chart::with_poles_clear(model, a, b, tol, |model, a, b| {
            match seated::seated_cut(model, a, b, true, tol) {
                Ok(Some(built)) => return Ok(built),
                Err(
                    e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_)),
                ) => {
                    return Err(e);
                }
                Ok(None) | Err(_) => {}
            }
            let rest = |model: &mut Model, a: &Shape, b: &Shape| {
                settled(model, tol, [a, b], |model, tol| fuse_once(model, a, b, tol))
            };
            match seated::rings_first(model, a, b, true, tol, rest) {
                Ok(Some(built)) => return Ok(built),
                Err(
                    e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_)),
                ) => {
                    return Err(e);
                }
                Ok(None) | Err(_) => {}
            }
            settled(model, tol, [a, b], |model, tol| fuse_once(model, a, b, tol))
        })
    })?;
    sub_shapes::with_sub_shapes(model, [a, b], built, tol)
}

/// What of a sheet lies inside `tool` (`inside` true) or outside it, as a
/// sheet: [`common`] and [`cut`] with a sheet.
fn trimmed_sheet(
    model: &mut Model,
    sheet: &Shape,
    tool: &Shape,
    inside: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !is_sheet(model, sheet)? {
        ogeom_bail!(
            Construction,
            "the sheet to trim is a face, a shell or a compound of those"
        );
    }
    trim_sheet_edges(model, sheet, tol)?;
    let built = noting_held(model, |model| {
        settled(model, tol, [sheet, tool], |model, tol| {
            let tool = &resolved_half_space(model, tool, sheet, tol)?;
            let (sheet, tool, bake) = &baked_pair(model, sheet, tool, tol)?;
            let fused = general_fuse_as(model, sheet, tool, Operands::SheetBySolid, None, tol)?;
            let mut kept = Vec::new();
            for (index, piece) in fused.pieces.iter().enumerate() {
                match piece.state {
                    PieceState::In if inside => kept.push(index),
                    PieceState::Out if !inside => kept.push(index),
                    PieceState::In | PieceState::Out => {}
                    PieceState::OnAligned | PieceState::OnOpposed => ogeom_bail!(
                        NotDone,
                        "a piece of the sheet lies on the tool's boundary, which \
                     keeps it on neither side"
                    ),
                    PieceState::Unread => ogeom_bail!(
                        Construction,
                        "a piece of the sheet was not classified against the tool"
                    ),
                }
            }
            Ok(after_bake(
                bake,
                assemble_sheet(model, &fused, &kept, sheet, tol)?,
            ))
        })
    })?;
    sub_shapes::with_sub_shapes(model, [sheet, tool], built, tol)
}

/// A sheet split where another sheet crosses it: the pieces, with history.
///
/// `sheet` and `by` are each a face, a shell or a compound of those. Each
/// face of `sheet` is split along the curves where `by`'s faces cross it,
/// and along `by`'s edges where they lie in it. Only `sheet` is split: two
/// sheets are split by each other in two calls, each sheet by the other.
/// The pieces are sewn along the edges they share into one shell, or a
/// compound of shells where they fall apart. Each piece lies on its face's
/// surface, and the history records each against the face it came from;
/// a face nothing crosses is its own copy. A piece reaching across the seam
/// of a face on a surface of revolution is one face, on that surface turned
/// about its axis so the chart's join falls outside the piece.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// either argument is not a sheet; a solid or a half space trims a sheet
/// through [`common`] and [`cut`].
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where the two
/// sheets overlap on one surface, and as [`fuse`] for configurations the
/// splitting refuses.
pub fn split_sheet(
    model: &mut Model,
    sheet: &Shape,
    by: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    for shape in [sheet, by] {
        if !is_sheet(model, shape)? {
            ogeom_bail!(
                Construction,
                "split_sheet splits a sheet by a sheet, each a face, a shell or \
                 a compound of those; common and cut trim a sheet by a solid"
            );
        }
        trim_sheet_edges(model, shape, tol)?;
    }
    let built = noting_held(model, |model| {
        settled(model, tol, [sheet, by], |model, tol| {
            let (sheet, by, bake) = &baked_pair(model, sheet, by, tol)?;
            let fused = general_fuse_as(model, sheet, by, Operands::SheetBySheet, None, tol)?;
            let kept: Vec<usize> = (0..fused.pieces.len()).collect();
            Ok(after_bake(
                bake,
                assemble_sheet(model, &fused, &kept, sheet, tol)?,
            ))
        })
    })?;
    sub_shapes::with_sub_shapes(model, [sheet, by], built, tol)
}

fn cut_once(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    let (a, b) = (
        &resolved_half_space(model, a, b, tol)?,
        &resolved_half_space(model, b, a, tol)?,
    );
    let (a, b, bake) = &baked_pair(model, a, b, tol)?;
    // The first argument's outward pieces stay. The tool's inward pieces
    // close the cut with their material side flipped. On the shared
    // surface: an opposed pair means the tool's material is entirely on the
    // other side, so the first argument's face survives untouched; an
    // aligned pair means the tool's material backs the same wall, which the
    // cut removes.
    let built = fused_and_assembled(model, a, b, [true, false], tol, |p| {
        match (p.from_a, p.state) {
            (true, PieceState::Out | PieceState::OnOpposed) => Some(false),
            (false, PieceState::In) => Some(true),
            _ => None,
        }
    });
    let refusal = match built {
        // Nothing left is an answer only where no part of the solid's
        // boundary stands outside the tool.
        Ok(built)
            if !holds_nothing(model, &built.shape)?
                || sampled_relation(model, a, b, Relation::Covered, tol)? == Some(true) =>
        {
            return Ok(after_bake(bake, built));
        }
        Ok(_) => ogeom_core::ogeom_err!(
            NotDone,
            "the cut left nothing of a solid that does not lie within the tool"
        ),
        Err(e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_))) => {
            return Err(e);
        }
        Err(e) if welded_shut(&e) || KEPT_ANY.get() => return Err(e),
        Err(e) => e,
    };
    // A solid lying within the tool, whatever contact their boundaries
    // make (the same solid twice among them), is cut away entirely.
    if nested(model, b, a, tol)? != Some(true) {
        return Err(refusal);
    }
    let empty = model.add_compound(&[])?;
    let mut history = ogeom_algo::History::new();
    for face in explore_unique(model, a, ShapeType::Face)? {
        history.delete(&face);
    }
    history.modify(a, empty.clone());
    Ok(after_bake(bake, Built::new(empty, history)))
}

/// Refused where `section`'s image on `face`, a sphere face, leaves the
/// chart at a pole: past the pole row by more than the section's
/// tolerance, or through one of the face's poles between its ends. An
/// image past the pole row stands for the point half a turn round on the
/// near side, and a curve through a pole leaves it half a turn round the
/// chart from where it came, which no one image can follow; the
/// arrangement would read either where the section is not. Each is read
/// at its worst among evenly spaced samples, refined by golden section
/// between their neighbours.
fn past_a_pole(
    section: &SectionRec,
    pcurve: &PlanarCurve,
    face: &GFace,
    tol: Tolerances,
) -> OgeomResult<()> {
    const SAMPLES: usize = 256;
    let SurfaceGeometry::Sphere(sphere) = &face.surface else {
        return Ok(());
    };
    let radius = sphere.sphere().radius();
    let reach = section.tolerance.max(tol.confusion());
    let range = section.curve.domain();
    let worst = |measure: &dyn Fn(f64) -> OgeomResult<f64>| -> OgeomResult<f64> {
        #[allow(clippy::cast_precision_loss)]
        let step = |k: usize| range.0 + (range.1 - range.0) * k as f64 / SAMPLES as f64;
        let mut top = (f64::NEG_INFINITY, 0);
        for k in 0..=SAMPLES {
            let m = measure(step(k))?;
            if m > top.0 {
                top = (m, k);
            }
        }
        let (mut lo, mut hi) = (
            step(top.1.saturating_sub(1)),
            step((top.1 + 1).min(SAMPLES)),
        );
        let golden = (5.0_f64.sqrt() - 1.0) / 2.0;
        for _ in 0..100 {
            let (a, b) = (hi - golden * (hi - lo), lo + golden * (hi - lo));
            if measure(a)? > measure(b)? {
                hi = b;
            } else {
                lo = a;
            }
        }
        Ok(measure(f64::midpoint(lo, hi))?.max(top.0))
    };
    let past =
        worst(&|t| Ok((pcurve.point_at(t, tol)?.y.abs() - core::f64::consts::FRAC_PI_2) * radius))?;
    if past > reach {
        ogeom_bail!(
            NotDone,
            "a section's image on a sphere runs {past} past the chart's pole, beyond \
             its tolerance of {reach}; a section through a sphere chart's pole is not \
             resolved; see docs/CAPABILITIES.md, bool.booleans"
        );
    }
    let (start, end) = (
        section.curve.point_at(range.0, tol)?,
        section.curve.point_at(range.1, tol)?,
    );
    for pole in &face.poles {
        if start.distance(pole.point) <= reach || end.distance(pole.point) <= reach {
            continue;
        }
        let near = -worst(&|t| Ok(-section.curve.point_at(t, tol)?.distance(pole.point)))?;
        if near <= reach {
            ogeom_bail!(
                NotDone,
                "a section passes within {near} of a sphere chart's pole between its \
                 ends, inside its tolerance of {reach}; a section through a sphere \
                 chart's pole is not resolved; see docs/CAPABILITIES.md, bool.booleans"
            );
        }
    }
    Ok(())
}

/// The edges where the two solids' boundaries cross.
///
/// Either argument may instead be a face, a shell or a compound of faces
/// with no solid behind it, when the other is a half space bounded by a
/// plane: the section is then [`section_face`](fn@section_face)'s, the curves where its
/// faces cross the plane.
///
/// # Errors
///
/// As [`fuse`].
pub fn section(model: &mut Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<Built> {
    // A face, shell or compound with no solid behind it, against a half
    // space bounded by a plane: the curves where its faces cross the plane.
    for (sheet, other) in [(a, b), (b, a)] {
        if model.kind_of(sheet)? != ShapeType::Solid
            && let Some(plane) = half_space_plane(model, other, tol)?
        {
            return section_face(model, sheet, &plane, tol);
        }
    }
    let (a, b) = (
        &resolved_half_space(model, a, b, tol)?,
        &resolved_half_space(model, b, a, tol)?,
    );
    let (a, b, bake) = &baked_pair(model, a, b, tol)?;
    let fused = general_fuse(model, a, b, None, None, tol)?;
    // Every section sub-edge that survived into some piece's ring, built
    // once per distinct sub-range.
    let mut wanted: Vec<(usize, (f64, f64))> = Vec::new();
    for piece in &fused.pieces {
        for ring in &piece.rings {
            for traversal in ring {
                if let Tag::Section { section, range } = &traversal.tag {
                    let near = |a: (f64, f64), b: (f64, f64)| {
                        (a.0 - b.0).abs() <= tol.parametric()
                            && (a.1 - b.1).abs() <= tol.parametric()
                    };
                    if !wanted.iter().any(|(s, r)| s == section && near(*r, *range)) {
                        wanted.push((*section, *range));
                    }
                }
            }
        }
    }
    let mut history = History::new();
    let mut edges = Vec::new();
    // Consecutive pieces of the section meet end to end, and there they
    // share one vertex: the section is a wire's worth of edges, not a
    // scatter of segments each with vertices of its own.
    let mut vertices: Vec<(Point, Shape)> = Vec::new();
    for (si, range) in wanted {
        let s = &fused.sections[si];
        let domain = s.curve.domain();
        let (f0, f1) = folded_range(range, domain, s.closed);
        let from = s.curve.point_at(at_param(f0, domain, s.closed), tol)?;
        let to = s.curve.point_at(at_param(f1, domain, s.closed), tol)?;
        let v0 = section_face::vertex(model, &mut vertices, from, tol)?;
        let v1 = section_face::vertex(model, &mut vertices, to, tol)?;
        edges.push(make_edge_between(model, s.curve.clone(), (f0, f1), &v0, &v1, tol)?.shape);
    }
    // Contacts are not crossings, so no piece's ring carries them and the
    // loop above cannot see them, but a section through a tangency has a
    // curve in it, and this is where it comes from.
    for contact in &fused.tangents {
        for (lo, hi) in contact_intervals(&fused, contact, tol)? {
            let from = contact.curve.point_at(lo, tol)?;
            let to = contact.curve.point_at(hi, tol)?;
            let v0 = section_face::vertex(model, &mut vertices, from, tol)?;
            let v1 = section_face::vertex(model, &mut vertices, to, tol)?;
            edges.push(
                make_edge_between(model, contact.curve.clone(), (lo, hi), &v0, &v1, tol)?.shape,
            );
        }
    }
    let result = model.add_compound(&edges)?;
    history.modify(a, result.clone());
    history.modify(b, result.clone());
    Ok(after_bake(bake, Built::new(result, history)))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
