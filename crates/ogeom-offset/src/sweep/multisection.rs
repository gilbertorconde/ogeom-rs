//! The multisection pipe: several sections down one spine.

use super::*;

/// Sweep several planar sections down one spine, the section changing
/// shape along the path: a multisection pipe.
///
/// Each section stands where the spine crosses its plane, and is read in
/// the spine's moving frame there (rotation-minimizing, or Frenet where
/// `frenet` asks). Between two sections the section is blended in that
/// frame by the length run along the spine, matched point to point from
/// each section's own start, so the result follows the spine rather than
/// the chord between the sections. The sections are closed wires or
/// faces; the ends are capped. Faces may have holes, as many in every
/// section: each hole, the `k`th of every section in turn, is swept the
/// same way as a solid of its own and cut from the outer loop's. The first
/// or last section may be a vertex where the spine starts or ends, where
/// no section has a hole: the pipe closes to that point, uncapped there.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// there are fewer than two sections, a section is not planar, the
/// sections have holes and differ in their count or one is a point, the
/// spine does not cross a section's plane, or the sections stand out of
/// order along the spine;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if the skin
/// cannot reach `tolerance`.
pub fn make_pipe_sections(
    model: &mut Model,
    sections: &[Shape],
    spine: &Shape,
    frenet: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    const AROUND: usize = 64;
    if sections.len() < 2 {
        ogeom_bail!(
            Construction,
            "a multisection pipe needs at least two sections"
        );
    }
    // The spine is swept where it stands.
    let placed = placed_path(model, spine, tol)?;
    if placed != *spine {
        let mut built = make_pipe_sections(model, sections, &placed, frenet, tolerance, tol)?;
        built.history.generate(spine, built.shape.clone());
        return Ok(built);
    }
    if let Some(loops) = holed_sections(model, sections)? {
        // Each loop through the sections swept on its own, every hole's
        // solid cut from the outer one.
        let mut shape: Option<Shape> = None;
        for rings in &loops {
            let swept = make_pipe_sections(model, rings, spine, frenet, tolerance, tol)?.shape;
            shape = Some(match shape {
                None => swept,
                Some(outer) => ogeom_bool::cut(model, &outer, &swept, tol)?.shape,
            });
        }
        let Some(shape) = shape else {
            ogeom_bail!(Construction, "a multisection pipe's sections have no loop");
        };
        let mut history = History::new();
        history.generate(spine, shape.clone());
        for section in sections {
            history.generate(section, shape.clone());
        }
        return Ok(Built::new(shape, history));
    }
    let law = if frenet {
        PipeLaw::Frenet
    } else {
        PipeLaw::RotationMinimizing
    };
    let stations = frames::path_stations(model, spine, tol)?;
    let stations = evenly(model, spine, stations, 24, false, tol)?;
    let normals = law_normals(model, spine, &stations, &law, tolerance, tol)?;
    // Length run along the spine at each station.
    let mut run = vec![0.0_f64];
    for pair in stations.windows(2) {
        let held = run[run.len() - 1];
        run.push(held + pair[0].at.distance(pair[1].at));
    }
    // Each section: where along the spine it stands, and its samples in
    // the frame there.
    // Each section where it stands along the spine, read by arc length in
    // its own frame, and its samples there for the next to match.
    let mut placed: Vec<(f64, Section, Vec<Point>)> = Vec::with_capacity(sections.len());
    // A point section: where it stands, and whether at the spine's end.
    let mut apex: Option<(Point, bool)> = None;
    // The last section's ring read, for the straight pipe to a point.
    let mut last_ring: Option<Shape> = None;
    for (index, section) in sections.iter().enumerate() {
        if model.kind_of(section)? == ShapeType::Vertex {
            let Some(data) = model.node(section).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let point = section.transform(model.datums())?.apply(data.point);
            let reach = tolerance.max(tol.confusion() * 1e3);
            let (Some(head), Some(tail)) = (stations.first(), stations.last()) else {
                ogeom_bail!(Construction, "the spine has no stations");
            };
            let at_end = if index + 1 == sections.len() && point.distance(tail.at) <= reach {
                true
            } else if index == 0 && point.distance(head.at) <= reach {
                false
            } else {
                ogeom_bail!(
                    Construction,
                    "a point section stands first or last, where the spine \
                     starts or ends"
                );
            };
            apex = Some((point, at_end));
            // Every sample at the frame's origin: the section shrinks onto
            // the spine there.
            let along = if at_end { run[run.len() - 1] } else { 0.0 };
            placed.push((
                along,
                Section::Point(Point::ORIGIN),
                vec![Point::ORIGIN; AROUND],
            ));
            continue;
        }
        let ring = match model.kind_of(section)? {
            ShapeType::Face => {
                let rings = model.ordered_children_of(section)?;
                rings[0].clone()
            }
            ShapeType::Wire => section.clone(),
            _ => ogeom_bail!(
                Construction,
                "a section is a planar face or wire, or a point at an end"
            ),
        };
        let Some(plane) = ogeom_algo::find_plane(model, &ring, tol)? else {
            ogeom_bail!(Construction, "a section is not planar");
        };
        last_ring = Some(ring.clone());
        let side = |p: Point| (p - plane.origin()).dot(plane.normal().vector());
        let mut found: Option<(f64, usize, f64)> = None;
        for i in 0..stations.len() {
            let here = side(stations[i].at);
            let crossing = if here.abs() <= tol.confusion() {
                Some((run[i], i, 0.0))
            } else if let Some(next) = stations.get(i + 1) {
                let there = side(next.at);
                (here.signum() != there.signum() && there.abs() > tol.confusion()).then(|| {
                    let f = here / (here - there);
                    (run[i] + (run[i + 1] - run[i]) * f, i, f)
                })
            } else {
                None
            };
            if crossing.is_some() {
                found = crossing;
                break;
            }
        }
        let Some((along, i, f)) = found else {
            ogeom_bail!(Construction, "the spine does not cross a section's plane");
        };
        // The frame there, between the two stations it falls between.
        let j = (i + 1).min(stations.len() - 1);
        let at = stations[i].at + (stations[j].at - stations[i].at) * f;
        let tangent = stations[i].tangent * (1.0 - f) + stations[j].tangent * f;
        let normal = normals[i] * (1.0 - f) + normals[j] * f;
        let normal = normal - tangent * normal.dot(tangent) / tangent.dot(tangent);
        let frame = Frame::new(
            at,
            Direction::new(tangent, tol)?,
            Direction::new(normal, tol)?,
            tol,
        )?;
        let into = Transform::to_frame(&frame);
        let dense: Vec<Point> = dense_wire(model, &ring, tol)?
            .iter()
            .map(|p| into.apply(*p))
            .collect();
        let around = match placed.last() {
            Some((_, _, previous)) => matched_loop(&dense, AROUND, previous),
            None => ArcLoop::new(dense),
        };
        let samples = fractions(AROUND)[..AROUND]
            .iter()
            .map(|f| around.at(*f))
            .collect();
        placed.push((along, Section::Loop(around), samples));
    }
    for pair in placed.windows(2) {
        if pair[1].0 <= pair[0].0 + tol.confusion() {
            ogeom_bail!(
                Construction,
                "the sections stand out of order along the spine"
            );
        }
    }
    // One section closing to a point down a straight spine: every sample
    // runs straight to the point, which is the exact pyramid or cone over
    // the section.
    if let (Some((point, _)), Some(ring), 2) = (apex, &last_ring, sections.len())
        && straight_legs(model, spine, tol)?.is_some_and(|legs| legs.len() == 1)
    {
        let tip = model.add_vertex(VertexData::new_in(point, tol));
        let mut built = loft_plain(model, ring, &tip, tol)?;
        built.history.generate(spine, built.shape.clone());
        for section in sections {
            built.history.generate(section, built.shape.clone());
        }
        return Ok(built);
    }
    // A ring at every station from the first section's to the last's, the
    // two sections either side blended by the length between them.
    let (first, last) = (placed[0].0, placed[placed.len() - 1].0);
    let mut rings: Vec<Shape> = Vec::new();
    let mut ring_at = |model: &mut Model, along: f64, frame: &Frame| -> OgeomResult<()> {
        let k = placed
            .windows(2)
            .position(|w| along <= w[1].0 + tol.confusion())
            .unwrap_or(placed.len() - 2);
        let (a, b) = (&placed[k], &placed[k + 1]);
        let f = ((along - a.0) / (b.0 - a.0)).clamp(0.0, 1.0);
        let out = Transform::from_frame(frame);
        // The blend round at a fraction of each section's length, held to
        // its share of the tolerance between the samples as well as at
        // them.
        let target = tolerance * 0.1;
        let fitted = ogeom_geom::fit::fit_curve_sampled(
            |g| {
                let (p, q) = (a.1.at(g), b.1.at(g));
                Ok(out.apply(p + (q - p) * f))
            },
            &fractions(AROUND),
            true,
            3,
            target,
            tol,
        )?;
        if !fitted.met {
            ogeom_bail!(
                NotDone,
                "a blended section reached {} against a target of {target}",
                fitted.error
            );
        }
        let curve: ogeom_geom::Curve = fitted.curve.into();
        let range = curve.domain();
        let edge = ogeom_algo::make_edge(model, curve, range, tol)?.shape;
        rings.push(ogeom_algo::make_wire(model, &[edge], tol)?.shape);
        Ok(())
    };
    let frame_at = |i: usize| station_frame(&stations[i], normals[i], tol);
    // The first section's own station, the stations strictly between, and
    // the last section's.
    let at_along = |along: f64| -> OgeomResult<Frame> {
        let i = run
            .windows(2)
            .position(|w| along <= w[1] + tol.confusion())
            .unwrap_or(run.len() - 2);
        let f = ((along - run[i]) / (run[i + 1] - run[i]).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
        let at = stations[i].at + (stations[i + 1].at - stations[i].at) * f;
        let tangent = stations[i].tangent * (1.0 - f) + stations[i + 1].tangent * f;
        let normal = normals[i] * (1.0 - f) + normals[i + 1] * f;
        let normal = normal - tangent * normal.dot(tangent) / tangent.dot(tangent);
        Frame::new(
            at,
            Direction::new(tangent, tol)?,
            Direction::new(normal, tol)?,
            tol,
        )
    };
    // The end a point section stands at has no ring: the skin closes on the
    // point itself, which the loft takes last.
    if apex.is_none_or(|(_, at_end)| at_end) {
        ring_at(model, first, &at_along(first)?)?;
    }
    for (i, &along) in run.iter().enumerate() {
        if along > first + tol.confusion() && along < last - tol.confusion() {
            ring_at(model, along, &frame_at(i)?)?;
        }
    }
    if apex.is_none_or(|(_, at_end)| !at_end) {
        ring_at(model, last, &at_along(last)?)?;
    }
    if let Some((point, at_end)) = apex {
        if !at_end {
            rings.reverse();
        }
        rings.push(model.add_vertex(VertexData::new_in(point, tol)));
    }
    let mut built = loft_skinned_along(model, &rings, None, false, tolerance, tol)?;
    state_new_gaps(model, &rings, &built.shape, tol)?;
    built.history.generate(spine, built.shape.clone());
    for section in sections {
        built.history.generate(section, built.shape.clone());
    }
    Ok(built)
}

/// A multisection pipe's sections read loop by loop where any has a hole:
/// the outer loops first, then each hole's loops, the `k`th hole of every
/// section together. `None` where no section has a hole.
fn holed_sections(model: &Model, sections: &[Shape]) -> OgeomResult<Option<Vec<Vec<Shape>>>> {
    let mut read: Vec<Vec<Shape>> = Vec::with_capacity(sections.len());
    for section in sections {
        read.push(match model.kind_of(section)? {
            ShapeType::Face => model.ordered_children_of(section)?,
            _ => vec![section.clone()],
        });
    }
    if read.iter().all(|rings| rings.len() == 1) {
        return Ok(None);
    }
    for section in sections {
        if model.kind_of(section)? == ShapeType::Vertex {
            ogeom_bail!(
                Construction,
                "a multisection pipe with holes runs between faces; a point section \
                 closes no hole"
            );
        }
    }
    let count = read[0].len();
    if let Some(k) = read.iter().position(|rings| rings.len() != count) {
        ogeom_bail!(
            Construction,
            "every section of a multisection pipe has as many holes; section {k} has {} \
             and section 0 has {}",
            read[k].len() - 1,
            count - 1
        );
    }
    Ok(Some(
        (0..count)
            .map(|j| read.iter().map(|rings| rings[j].clone()).collect())
            .collect(),
    ))
}

/// Stations added so every edge of the spine holds at least `count`
/// stations evenly along its parameter, besides the ones it has.
fn evenly(
    model: &Model,
    spine: &Shape,
    stations: Vec<SpineStation>,
    count: u32,
    keep: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<SpineStation>> {
    evenly_by(model, spine, stations, &|_| count, keep, tol)
}

/// [`evenly`], with each edge's own count: `count(e)` for edge `e`.
pub(super) fn evenly_by(
    model: &Model,
    spine: &Shape,
    stations: Vec<SpineStation>,
    count: &dyn Fn(usize) -> u32,
    keep: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<SpineStation>> {
    let edges: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        ShapeType::Wire => model.ordered_children_of(spine)?,
        _ => return Ok(stations),
    };
    let mut out: Vec<SpineStation> = Vec::with_capacity(stations.len() + edges.len() * 32);
    for (e, edge) in edges.iter().enumerate() {
        let on: Vec<SpineStation> = stations.iter().copied().filter(|s| s.edge == e).collect();
        let (Some(first), Some(last)) = (on.first().copied(), on.last().copied()) else {
            continue;
        };
        let (curve, _) = spine_curve_of(model, edge)?;
        let sense = if curve.d1_at(first.t, tol)?.dot(first.tangent) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let mut ts: Vec<f64> = if keep {
            on.iter().map(|s| s.t).collect()
        } else {
            vec![first.t, last.t]
        };
        let count = count(e);
        for k in 1..count {
            ts.push(first.t + (last.t - first.t) * f64::from(k) / f64::from(count));
        }
        ts.sort_by(|a, b| {
            if first.t <= last.t {
                a.total_cmp(b)
            } else {
                b.total_cmp(a)
            }
        });
        ts.dedup_by(|a, b| (*a - *b).abs() <= tol.parametric());
        for t in ts {
            let d = curve.d1_at(t, tol)?;
            out.push(SpineStation {
                at: curve.point_at(t, tol)?,
                tangent: d * sense / d.magnitude(),
                edge: e,
                t,
            });
        }
    }
    Ok(out)
}
