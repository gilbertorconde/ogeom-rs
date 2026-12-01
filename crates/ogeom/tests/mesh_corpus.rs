//! The STEP corpus meshed and converted back: meshes whose answer is known,
//! the part they were drawn from. Each part is meshed at a thousandth of its
//! diagonal and rebuilt with the default options.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

#[path = "support/walks.rs"]
mod walks;

use ogeom::algo::{
    Canonical, FallbackReason, FitConstraints, MeshRegion, MeshRegions, MeshSolidOptions,
    MeshSolidReport, SurfaceKind, check, linear_properties, shape_bounds, solid_from_mesh,
    surface_properties, volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{Curve, Curve2d as _, Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom::mesh::Deflection;
use ogeom::topo::{EdgeRepr, Model, Shape, ShapeType, explore_unique};
use walks::edges_walked_one_way;

const T: Tolerances = Tolerances::millimetres();

/// How many of a shape's faces are on a surface other than a plane.
fn curved(model: &Model, shape: &Shape) -> usize {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            !matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Plane(_))
            )
        })
        .count()
}

/// How many edges of a shape's faces, each meshed on its own with the
/// edges drawn alike for every face, are used other than twice: where a
/// face's boundary leaves a gap its neighbours do not fill, with no weld to
/// close it. A triangle with two corners at one point (at an apex, where
/// the chart's row lifts to the apex) covers nothing and is not counted.
fn unmatched_face_edges(model: &Model, shape: &Shape) -> usize {
    let deflection = Deflection::default();
    let chords = ogeom::mesh::edge_chords_for(model, shape, deflection, T).unwrap();
    let key = |p: &ogeom::math::Point| (p.x.to_bits(), p.y.to_bits(), p.z.to_bits());
    let mut uses: ogeom::core::FastMap<_, usize> = ogeom::core::FastMap::default();
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let mesh =
            ogeom::mesh::triangulate_face_with(model, &face, deflection, &chords, T).unwrap();
        for t in &mesh.triangles {
            let [p, q, r] = t.map(|i| key(&mesh.positions[i as usize]));
            if p == q || q == r || r == p {
                continue;
            }
            for k in 0..3 {
                let (a, b) = (
                    key(&mesh.positions[t[k] as usize]),
                    key(&mesh.positions[t[(k + 1) % 3] as usize]),
                );
                *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
    }
    uses.values().filter(|&&n| n != 2).count()
}

/// The distance from `p` to the nearest point of `curve` over `range`: a
/// scan, then a golden-section search about the nearest sample.
fn nearest_on(curve: &Curve, range: (f64, f64), p: ogeom::math::Point) -> f64 {
    let at = |t: f64| curve.point_at(t, T).unwrap().distance(p);
    let step = (range.1 - range.0) / 400.0;
    let mut best = (range.0, at(range.0));
    for k in 1..=400 {
        let t = range.0 + step * f64::from(k);
        if at(t) < best.1 {
            best = (t, at(t));
        }
    }
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    let (mut a, mut b) = ((best.0 - step.abs()).max(lo), (best.0 + step.abs()).min(hi));
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    for _ in 0..100 {
        let (c, d) = (b - (b - a) * ratio, a + (b - a) * ratio);
        if at(c) < at(d) {
            b = d;
        } else {
            a = c;
        }
    }
    best.1.min(at(f64::midpoint(a, b)))
}

/// The edges whose pcurves, lifted through their surfaces, leave their
/// curve by more than the edge's tolerance anywhere along it: how far, and
/// the tolerance. Each pcurve is sampled along its range, and each lifted
/// point measured against the curve's point at the same fraction of its
/// range or, where that is farther than the tolerance, the nearest point
/// of the curve.
fn pcurves_off_their_curves(model: &Model, shape: &Shape) -> Vec<(f64, f64)> {
    let mut off = Vec::new();
    for edge in explore_unique(model, shape, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let curve = model.geometry().curve(*curve).unwrap();
        let tolerance = data.tolerance.get();
        for repr in &data.representations {
            let (pcurves, pcurve_range, surface) = match repr {
                EdgeRepr::PCurve {
                    curve,
                    range,
                    surface,
                    ..
                } => (vec![*curve], *range, *surface),
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    surface,
                    ..
                } => (vec![*forward, *reversed], *range, *surface),
                _ => continue,
            };
            let surface = model.geometry().surface(surface).unwrap();
            for id in pcurves {
                let pcurve = model.geometry().pcurve(id).unwrap();
                let mut widest: f64 = 0.0;
                for k in 0..=64 {
                    let f = f64::from(k) / 64.0;
                    let uv = pcurve
                        .point_at(pcurve_range.0 + (pcurve_range.1 - pcurve_range.0) * f, T)
                        .unwrap();
                    let Ok(lifted) = surface.point_at(uv.x, uv.y, T) else {
                        continue;
                    };
                    let mut gap = curve
                        .point_at(range.0 + (range.1 - range.0) * f, T)
                        .unwrap()
                        .distance(lifted);
                    if gap > tolerance {
                        gap = gap.min(nearest_on(curve, *range, lifted));
                    }
                    widest = widest.max(gap);
                }
                if widest > tolerance {
                    off.push((widest, tolerance));
                }
            }
        }
    }
    off
}

/// The corpus part `name` meshed and converted back comes out a valid solid
/// of its volume, tessellating closed where `closed` says it does, its faces
/// meshed one by one meeting edge to edge where `meet` says they do, every
/// pcurve within its edge's tolerance of the edge's curve, and with curved
/// faces where the part has them. Returns what the conversion reported.
fn comes_back(name: &str, closed: bool, meet: bool) -> MeshSolidReport {
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).expect("the corpus file is committed");
    let import = ogeom::io::read_step(&text, T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let mesh = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    assert!(mesh.is_closed(), "{name}: the source mesh is open");
    let mut back = Model::new();
    let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
    assert!(out.closed, "{name}: {:?}", out.report);
    let diagnosis = check(&back, &out.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{name}: {diagnosis}");
    assert_eq!(edges_walked_one_way(&back, &out.shape), 0, "{name}");
    let off = pcurves_off_their_curves(&back, &out.shape);
    assert!(
        off.is_empty(),
        "{name}: pcurves leave their curves, (gap, tolerance): {off:?}"
    );
    let fine = Deflection::with_chord(diagonal * 1e-5).unwrap();
    let (want, got) = (
        volume_properties(model, part, fine, T).unwrap().mass,
        volume_properties(&back, &out.shape, fine, T).unwrap().mass,
    );
    assert!(
        (got - want).abs() <= want * 3e-3,
        "{name}: {want} drawn, {got} came back"
    );
    if closed {
        let drawn = ogeom::mesh::triangulate(&back, &out.shape, Deflection::default(), T).unwrap();
        assert!(
            drawn.is_closed(),
            "{name}: the converted part tessellates open"
        );
    }
    if meet {
        assert_eq!(
            unmatched_face_edges(&back, &out.shape),
            0,
            "{name}: its faces meshed one by one do not meet"
        );
    }
    if curved(model, part) > 0 {
        assert!(
            curved(&back, &out.shape) > 0,
            "{name}: nothing curved came back"
        );
    }
    out.report
}

#[test]
fn nist_ctc_01() {
    comes_back("nist_ctc_01_asme1_rd.stp", true, true);
}

/// Its rounds of radius 9.5 to 12.7 are strips a few rows wide, whose
/// axis the cylinder fit can miss; a torus thousands in radius fits them
/// as closely, and they come back on the cylinder it stands in for.
#[test]
fn nist_ctc_03() {
    let name = "nist_ctc_03_asme1_rc.stp";
    comes_back(name, true, true);
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let mesh = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    let mut back = Model::new();
    let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
    let huge: Vec<f64> = explore_unique(&back, &out.shape, ShapeType::Face)
        .unwrap()
        .iter()
        .filter_map(|face| {
            let data = back.node(face).unwrap().data().as_face().unwrap();
            match back.geometry().surface(data.surface) {
                Some(SurfaceGeometry::Torus(t)) if t.torus().major_radius() > diagonal => {
                    Some(t.torus().major_radius())
                }
                _ => None,
            }
        })
        .collect();
    assert!(huge.is_empty(), "tori standing in for cylinders: {huge:?}");
}

/// Its blends come back as tori fitted side by side, meeting at so slight
/// an angle that where the two surfaces cross lies millimetres from the
/// mesh's boundary between them. The edge there is threaded along the
/// boundary through points resting on both, and keeps within twenty
/// coplanar distances of each; threaded through the boundary's vertices
/// alone it stands off them by its long spans' sag. A torus and a cylinder
/// fitted to pieces of one spline blend can meet all but tangentially with
/// no point carried onto both, and the line between them may stand looser,
/// to its chord's sag; only edges between two tori are held here. Facets
/// round its large bore are chords whose planes meet the bore past their
/// far corners; they come back as fans, and the bore curved. A facet with
/// two sides on curved faces, turned in, comes back as a wedge ruled
/// between its two seams, and both curved faces stay curved. One with both
/// curved sides on one torus is split at the corner they share. Two facets
/// of a blend between two single facets are no round tangent to them, and
/// stay facets. Its tori are bounded by fitted edges stating 2e-2 to 5e-2,
/// whose pcurves stand off them within that.
#[test]
#[ignore = "heavy"]
fn nist_ctc_02() {
    let name = "nist_ctc_02_asme1_rc.stp";
    let report = comes_back(name, true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let mesh = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    let mut back = Model::new();
    let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
    let is_torus = |face: &Shape| {
        let data = back.node(face).unwrap().data().as_face().unwrap();
        matches!(
            back.geometry().surface(data.surface),
            Some(SurfaceGeometry::Torus(_))
        )
    };
    let mut owners: ogeom::core::FastMap<_, Vec<bool>> = ogeom::core::FastMap::default();
    for face in explore_unique(&back, &out.shape, ShapeType::Face).unwrap() {
        for edge in explore_unique(&back, &face, ShapeType::Edge).unwrap() {
            owners.entry(edge.node()).or_default().push(is_torus(&face));
        }
    }
    let worst = explore_unique(&back, &out.shape, ShapeType::Edge)
        .unwrap()
        .iter()
        .filter(|e| owners[&e.node()] == [true, true])
        .map(|e| {
            back.node(e)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .tolerance
                .get()
        })
        .fold(0.0_f64, f64::max);
    assert!(
        worst <= out.coplanar_distance * 20.0,
        "an edge between two tori stands {worst} off them"
    );
}

/// Read as one listing of its triangles (a twelfth-thirtieth rotation,
/// not in the order of their positions), `nist_ctc_02` grows a cylinder
/// on a strip of two triangles between a torus and a facet whose other two
/// sides lie on a second torus. The cylinder meets the facet's plane along
/// a curve bowing 2.5 mm past the mesh edge they share, through the second
/// torus, and the solid folded through itself there. A face passing
/// through another is faceted or gathered again, and the solid checks
/// valid and holds the part's volume.
#[test]
#[ignore = "heavy"]
fn a_seam_bowing_through_a_face_past_its_facet_is_not_built() {
    let name = "nist_ctc_02_asme1_rc.stp";
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let mut mesh = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    let len = mesh.triangles.len();
    mesh.triangles.rotate_left(12 * len / 30);
    let regions = MeshRegions::find_as_listed(&mesh, &MeshSolidOptions::default(), T).unwrap();
    let mut back = Model::new();
    let out = regions.build(&mut back).unwrap();
    let diagnosis = check(&back, &out.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let fine = Deflection::with_chord(diagonal * 1e-5).unwrap();
    let (want, got) = (
        volume_properties(model, part, fine, T).unwrap().mass,
        volume_properties(&back, &out.shape, fine, T).unwrap().mass,
    );
    assert!(
        (got - want).abs() <= want * 3e-3,
        "{want} drawn, {got} came back"
    );
}

/// A fitted face here ran past a facet it should have ended on, and the
/// solid came back with the facet facing into material. A round along a
/// plane's edge turns round a rounded corner on a torus meshed a few facets
/// round, whose pieces lie on spheres as exactly as on the torus; each is
/// put on the torus the round turns on, and nothing is faceted.
#[test]
#[ignore = "heavy"]
fn nist_ctc_04() {
    let report = comes_back("nist_ctc_04_asme1_rd.stp", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
}

/// A round of radius 6.35 runs out tangentially into a plane, and the mesh
/// draws the line they meet on with three vertices: too few for a cubic,
/// and the edge there is the parabola through them.
#[test]
#[ignore = "heavy"]
fn nist_ctc_05() {
    let report = comes_back("nist_ctc_05_asme1_rd.stp", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
}

/// Its whole mesh closes, welded; its faces meshed one by one still leave
/// six edges unmatched. Its rounds meet their neighbours all but
/// tangentially, and the edges there are threaded through points carried
/// onto both surfaces between the mesh's vertices; through the vertices
/// alone no curve keeps to both.
#[test]
#[ignore = "heavy"]
fn nist_ftc_06() {
    let report = comes_back("nist_ftc_06_asme1_rd.stp", true, false);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
    assert!(report.faces <= 200, "{} faces came back", report.faces);
}

/// As `nist_ctc_04`, on tori. Its long rounds of radius 0.43 are meshed a
/// few rows across, with fans of long facets from single corners; each
/// strip of them comes back on its round's cylinder, where a sphere tens
/// of thousands in radius through the strip would lay the facets' cross
/// chords on itself and fall back to facets. The corners of its drafted
/// walls are cones meshed a few facets round, too few vertices to fit
/// alone; the walls tangent to them fix them, and the tori at their foot
/// seam to them. Its drill points are cones closing at their apex.
#[test]
#[ignore = "heavy"]
fn nist_ftc_07() {
    let report = comes_back("nist_ftc_07_asme1_rd.stp", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
}

/// Its fillet tori are meshed a few facets round, and a piece of one can
/// lie on a sphere as exactly as on the torus. Where the rest of the torus
/// is a larger region beside it, the piece joins that region; where the
/// torus is all such pieces, each is put on the torus between the plane
/// and the cylinder it blends, and they are one region.
#[test]
fn nist_ftc_08() {
    let report = comes_back("nist_ftc_08_asme1_rc.stp", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
}

/// Each face's surface kind and sizes (radii, a cone's half angle), area
/// and centroid.
fn faces_of(
    model: &Model,
    shape: &Shape,
) -> Vec<(&'static str, Vec<f64>, f64, ogeom::math::Point)> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .iter()
        .map(|face| {
            let data = model.node(face).unwrap().data().as_face().unwrap();
            let (kind, sizes) = match model.geometry().surface(data.surface).unwrap() {
                SurfaceGeometry::Plane(_) => ("plane", vec![]),
                SurfaceGeometry::Cylinder(c) => ("cylinder", vec![c.cylinder().radius()]),
                SurfaceGeometry::Cone(c) => (
                    "cone",
                    vec![c.cone().reference_radius(), c.cone().half_angle()],
                ),
                SurfaceGeometry::Sphere(s) => ("sphere", vec![s.sphere().radius()]),
                SurfaceGeometry::Torus(t) => (
                    "torus",
                    vec![t.torus().major_radius(), t.torus().minor_radius()],
                ),
                _ => ("other", vec![]),
            };
            let area = surface_properties(model, face, Deflection::default(), T).unwrap();
            (kind, sizes, area.mass, area.centre)
        })
        .collect()
}

/// Its fillet tori and corner patches are a few facets round and fit only
/// from samples that keep off their neighbours, so what is found there must
/// not turn on which triangle is sampled first. Listed from another
/// triangle on, shuffled, or each triangle from another corner, it comes
/// back on the same faces: each on the same kind of surface, of the same
/// sizes, with the same area in the same place.
#[test]
fn nist_ftc_08_whatever_order_its_triangles_are_listed_in() {
    let name = "nist_ftc_08_asme1_rc.stp";
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).expect("the corpus file is committed");
    let import = ogeom::io::read_step(&text, T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let drawn = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    let convert = |mesh: &ogeom::topo::Triangulation| {
        let mut back = Model::new();
        let out = solid_from_mesh(&mut back, mesh, &MeshSolidOptions::default(), T).unwrap();
        assert_eq!(out.report.curved_faceted, 0, "{:?}", out.report.fallbacks);
        faces_of(&back, &out.shape)
    };
    let first = convert(&drawn);
    let len = drawn.triangles.len();
    let mut listings = Vec::new();
    for start in [len / 3, 2 * len / 3] {
        let mut mesh = drawn.clone();
        mesh.triangles.rotate_left(start);
        listings.push(mesh);
    }
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut shuffled = drawn.clone();
    for i in (1..shuffled.triangles.len()).rev() {
        let j = usize::try_from(next() % (i as u64 + 1)).unwrap();
        shuffled.triangles.swap(i, j);
    }
    listings.push(shuffled);
    let mut turned = drawn.clone();
    for t in &mut turned.triangles {
        t.rotate_left(usize::try_from(next() % 3).unwrap());
    }
    listings.push(turned);
    let length = diagonal * 1e-9;
    for (k, mesh) in listings.iter().enumerate() {
        let mut faces = convert(mesh);
        assert_eq!(faces.len(), first.len(), "listing {k}");
        for (kind, sizes, area, centre) in &first {
            let at = faces.iter().position(|(other, others, a, c)| {
                other == kind
                    && sizes
                        .iter()
                        .zip(others)
                        .all(|(x, y)| (x - y).abs() <= length)
                    && (a - area).abs() <= length * diagonal
                    && c.distance(*centre) <= length
            });
            assert!(
                at.is_some(),
                "listing {k}: no {kind} {sizes:?} of area {area} at {centre:?}"
            );
            faces.swap_remove(at.unwrap());
        }
    }
}

#[test]
fn nist_ftc_09() {
    comes_back("nist_ftc_09_asme1_rd.stp", true, true);
}

/// Its seams end a little off the corners they meet at, each on its own
/// side, within the corners' tolerance; drawn from the corners themselves,
/// the faces round each one meet at one point and the mesh closes. Facets
/// beside a cylinder meet it all but tangentially, and built flat they
/// turn into the material; built as fans onto the cylinder, it stays
/// curved. Its drill points close at their apex inside rims whose circles
/// start off the cone's own seam, and the cone is turned about its axis to
/// meet them.
#[test]
#[ignore = "heavy"]
fn nist_ftc_10() {
    let report = comes_back("nist_ftc_10_asme1_rb.stp", true, true);
    assert!(report.faces <= 430, "{} faces came back", report.faces);
    assert!(report.curved_faceted <= 1, "{:?}", report.fallbacks);
    assert!(
        !report
            .fallbacks
            .iter()
            .any(|f| f.reason == FallbackReason::Overlaps),
        "a curved face was faceted for a facet turned in beside it: {:?}",
        report.fallbacks
    );
}

/// A corpus part meshed at a thousandth of its diagonal.
fn meshed(name: &str) -> ogeom::topo::Triangulation {
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let chord = Deflection::with_chord(diagonal * 1e-3).unwrap();
    ogeom::mesh::triangulate(model, part, chord, T).unwrap()
}

/// nist_ftc_07 with one cylinder's fit made to press against the default
/// distance: the vertices inside its region, every triangle round them on
/// it, pushed off it and back by turns, by 0.8 of the distance. The
/// distance widens for that fit; the faces elsewhere come back as they do
/// from the mesh untouched, rather than every region found again at the
/// wider distance, where fits spread over neighbouring facets and the part
/// came back on 360 faces for 583.
#[test]
#[ignore = "heavy"]
fn a_fit_pressing_in_one_place_widens_the_distance_there_alone() {
    let mesh = meshed("nist_ftc_07_asme1_rd.stp");
    let options = MeshSolidOptions::default();
    let regions = MeshRegions::find(&mesh, &options, T).unwrap();
    let (points, triangles) = (regions.points().to_vec(), regions.triangles().to_vec());
    let of: Vec<_> = (0..triangles.len())
        .map(|t| regions.region_of(t).unwrap())
        .collect();
    let mut on: Vec<Vec<usize>> = vec![Vec::new(); points.len()];
    for (t, corners) in triangles.iter().enumerate() {
        for &v in corners {
            on[v as usize].push(t);
        }
    }
    // The cylinder with the most such vertices.
    let (inside, cylinder) = regions
        .regions()
        .into_iter()
        .filter_map(|r| match r.surface {
            Some(Canonical::Cylinder(c)) => {
                let inside: Vec<usize> = (0..points.len())
                    .filter(|&v| !on[v].is_empty() && on[v].iter().all(|&t| of[t] == r.id))
                    .collect();
                Some((inside, c))
            }
            _ => None,
        })
        .max_by_key(|(inside, _)| inside.len())
        .unwrap();
    assert!(inside.len() >= 10, "{} vertices inside", inside.len());
    let (origin, axis) = (cylinder.frame().origin(), cylinder.frame().z().vector());
    let default = default_distance(&mesh);
    let push = 0.8 * default;
    let mut pushed = points.clone();
    for (k, &v) in inside.iter().enumerate() {
        let d = points[v] - origin;
        let radial = d - axis * d.dot(axis);
        let side = if k % 2 == 0 { push } else { -push };
        pushed[v] = points[v] + radial * (side / radial.magnitude());
    }
    let convert = |positions: Vec<ogeom::math::Point>| {
        let mut mesh = ogeom::topo::Triangulation::new();
        mesh.positions = positions;
        mesh.triangles.clone_from(&triangles);
        let mut back = Model::new();
        let out = solid_from_mesh(&mut back, &mesh, &options, T).unwrap();
        assert!(out.closed, "{:?}", out.report);
        let diagnosis = check(&back, &out.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{diagnosis}");
        assert_eq!(out.report.curved_faceted, 0, "{:?}", out.report.fallbacks);
        (faces_of(&back, &out.shape), out.coplanar_distance)
    };
    let (untouched, _) = convert(points);
    let (faces, distance) = convert(pushed);
    assert!(distance > default, "the distance did not widen");
    let kept = untouched
        .iter()
        .filter(|(kind, sizes, area, centre)| {
            faces.iter().any(|(k, s, a, c)| {
                k == kind
                    && s.len() == sizes.len()
                    && s.iter()
                        .zip(sizes)
                        .all(|(x, y)| (x - y).abs() <= 1e-9 * y.abs().max(1.0))
                    && (a - area).abs() <= 1e-9 * area.max(1.0)
                    && c.distance(*centre) <= 1e-6
            })
        })
        .count();
    // Four in five: the faces of the pushed cylinder's smooth patch are
    // found again at the wider distance, and the rest are the default's.
    assert!(
        5 * kept >= 4 * untouched.len(),
        "{kept} of {} faces came back as from the untouched mesh",
        untouched.len()
    );
}

/// The coplanar distance the converter starts from on `mesh`, before any
/// fit widens it: the one it finds with recognition off.
fn default_distance(mesh: &ogeom::topo::Triangulation) -> f64 {
    let options = MeshSolidOptions {
        recognize: false,
        ..MeshSolidOptions::default()
    };
    MeshRegions::find(mesh, &options, T).unwrap().distance()
}

/// The face of `model`'s `shape` on a surface of `kind` and sizes `sizes`
/// nearest `near`: its surface's axis and sizes, its area, and the length
/// of its edges.
fn round_near(
    model: &Model,
    shape: &Shape,
    kind: &str,
    sizes: &[f64],
    near: ogeom::math::Point,
) -> (ogeom::math::Axis, Vec<f64>, f64, f64) {
    let face = explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter_map(|face| {
            let data = model.node(&face).unwrap().data().as_face().unwrap();
            let (axis, found) = match (kind, model.geometry().surface(data.surface).unwrap()) {
                ("cylinder", SurfaceGeometry::Cylinder(c)) => {
                    (c.cylinder().axis(), vec![c.cylinder().radius()])
                }
                ("torus", SurfaceGeometry::Torus(t)) => (
                    t.torus().axis(),
                    vec![t.torus().major_radius(), t.torus().minor_radius()],
                ),
                _ => return None,
            };
            if found.len() != sizes.len()
                || found.iter().zip(sizes).any(|(a, b)| (a - b).abs() >= 0.05)
            {
                return None;
            }
            let area = surface_properties(model, &face, Deflection::default(), T).unwrap();
            Some((face, axis, found, area.mass, area.centre))
        })
        .min_by(|a, b| a.4.distance(near).total_cmp(&b.4.distance(near)))
        .unwrap();
    let (face, axis, found, area, _) = face;
    let fine = Deflection::with_chord(1e-3).unwrap();
    let perimeter = linear_properties(model, &face, fine, T).unwrap().mass;
    (axis, found, area, perimeter)
}

/// The round of `nist_ftc_10` and the one of `nist_ctc_05` that press
/// against the default distance: the distance widens for them, and each
/// comes back on the part's own surface, covering no more of it than the
/// part's face does, give or take a chord along the face's edges.
#[test]
#[ignore = "heavy"]
fn pressing_rounds_take_their_rims() {
    for (name, kind, sizes, near) in [
        (
            "nist_ftc_10_asme1_rb.stp",
            "cylinder",
            vec![8.0],
            (15.83, 29.69, -4.10),
        ),
        (
            "nist_ctc_05_asme1_rd.stp",
            "torus",
            vec![158.75, 6.35],
            (153.64, 0.0, 56.9),
        ),
    ] {
        let near = ogeom::math::Point::new(near.0, near.1, near.2);
        let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
        let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
        let model = import.document.model();
        let part = &import.solids[0];
        let (axis, exact, area, perimeter) = round_near(model, part, kind, &sizes, near);
        let chord = shape_bounds(model, part, T).unwrap().diagonal() * 1e-3;
        let mesh = ogeom::mesh::triangulate(model, part, Deflection::with_chord(chord).unwrap(), T)
            .unwrap();
        let mut back = Model::new();
        let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
        assert_eq!(
            out.report.curved_faceted, 0,
            "{name}: {:?}",
            out.report.fallbacks
        );
        assert!(
            out.coplanar_distance > default_distance(&mesh),
            "{name}: the distance did not widen"
        );
        let (round_axis, round, round_area, _) = round_near(&back, &out.shape, kind, &sizes, near);
        for (got, want) in round.iter().zip(&exact) {
            assert!(
                (got - want).abs() <= 1e-4,
                "{name}: the round came back of sizes {round:?}, the part's {exact:?}"
            );
        }
        assert!(
            round_axis.is_collinear(axis, T),
            "{name}: the round came back about {round_axis:?}, the part's {axis:?}"
        );
        assert!(
            round_area <= area + chord * perimeter,
            "{name}: the round came back on {round_area}, the part's face {area} with {perimeter} of edges"
        );
    }
}

/// The radius-8 round of `nist_ftc_10` runs along a blend whose edge the
/// source draws a few times farther off the round's cylinder than the
/// default distance, and the corners on that edge cut a strip of the round
/// lying on the cylinder off the rest. The distance widens to join it, and
/// the round comes back whole: its area is the source face's within a
/// chord's width along its boundary, and its centre is the source face's
/// within the shift such a band can make across the face's height.
#[test]
#[ignore = "heavy"]
fn a_round_cut_off_along_its_blend_comes_back_whole() {
    let name = "nist_ftc_10_asme1_rb.stp";
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let near = ogeom::math::Point::new(15.83, 29.69, 0.0);
    let faces = explore_unique(model, part, ShapeType::Face).unwrap();
    let source = faces_of(model, part);
    let (face, (_, _, area, centre)) = faces
        .iter()
        .zip(&source)
        .filter(|(_, (k, s, _, _))| *k == "cylinder" && (s[0] - 8.0).abs() < 0.05)
        .min_by(|a, b| a.1.3.distance(near).total_cmp(&b.1.3.distance(near)))
        .unwrap();
    let perimeter: f64 = explore_unique(model, face, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(|edge| {
            let data = model.node(edge).unwrap().data().as_edge().unwrap();
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                panic!("an edge of the round has no curve");
            };
            let curve = model.geometry().curve(*curve).unwrap();
            ogeom::algo::curve_length(curve, *range, T).unwrap()
        })
        .sum();
    let bounds = shape_bounds(model, face, T).unwrap();
    let height = bounds.size().z;
    let chord = shape_bounds(model, part, T).unwrap().diagonal() * 1e-3;
    let band = chord * perimeter;
    let mesh = meshed(name);
    let mut back = Model::new();
    let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
    assert!(out.closed, "{:?}", out.report);
    assert!(check(&back, &out.shape, T).unwrap().is_valid());
    let round = faces_of(&back, &out.shape)
        .into_iter()
        .filter(|(k, s, _, _)| *k == "cylinder" && (s[0] - 8.0).abs() < 0.05)
        .min_by(|a, b| a.3.distance(*centre).total_cmp(&b.3.distance(*centre)))
        .unwrap();
    assert!(
        (round.2 - area).abs() <= band,
        "the round came back on {} mm², the source's is {area} mm², the band {band} mm²",
        round.2
    );
    let shift = band / area * height / 2.0;
    assert!(
        round.3.distance(*centre) <= shift,
        "the round came back centred at {:?}, the source's at {centre:?}, {shift} allowed",
        round.3
    );
}

#[test]
fn nist_ftc_11() {
    comes_back("nist_ftc_11_asme1_rb.stp", true, true);
}

/// Its head's flat top meets the head's sphere across an edge smoother
/// than a crease; the flat top is no smooth region of its own, and the
/// sphere stays a sphere rather than a sweep through both.
#[test]
#[ignore = "heavy"]
fn a_socket_head_screw() {
    let report = comes_back("m5x16_bhcs_loops.step", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
    assert!(report.faces <= 20, "{} faces came back", report.faces);
}

/// The disc capping its chamfered end has every corner on the chamfer's
/// cone, and its facets near the rim sag no more than a chord of the cone
/// would; the cone takes none of them, and comes back curved. The drill
/// point under its hex socket meets six flat faces along arcs of one
/// circle, and closes at its apex as a point met by one rim does. It comes
/// back on the source's twenty faces.
#[test]
fn a_button_head_screw() {
    let report = comes_back("m5x16_bhcs.step", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
    assert!(report.faces <= 20, "{} faces came back", report.faces);
}

/// A turned part some of whose curved faces meet their neighbours all but
/// tangentially along lines the mesh draws with three vertices; each such
/// edge is the parabola through them, and the part comes back valid with
/// nothing faceted.
#[test]
#[ignore = "heavy"]
fn sliver_on_a_diagonal_of_the_grid() {
    let report = comes_back("sliver_on_a_diagonal_of_the_grid.step", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
}

/// A turned part whose rounds meet single facets, chords of a spline
/// face left faceted, across their curvature: the span they share stands
/// off the round by more than a chord may, and each such facet comes back
/// as a fan onto the round, which stays curved. A quarter round shorter
/// than the sag of a facet's plane across it would fold over its far rim
/// along that plane; the facet is a fan there too.
#[test]
#[ignore = "heavy"]
fn grid_point_on_a_diagonal_boundary() {
    let report = comes_back("grid_point_on_a_diagonal_boundary.step", true, true);
    assert_eq!(report.curved_faceted, 0, "{:?}", report.fallbacks);
}

/// The widest edge between a curved face and a planar face of `edges`
/// edges or fewer (three for a single facet, four for two in one plane) of a part
/// converted from its mesh at a thousandth of its diagonal, and the reach
/// of that conversion: twenty coplanar distances, as far as a snapped curve
/// may stand off its faces.
fn widest_facet_seam(name: &str, edges: usize) -> (f64, f64) {
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let mesh = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    let mut back = Model::new();
    let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
    // Each edge's faces, by place: whether each is planar, and its edges.
    let faces = explore_unique(&back, &out.shape, ShapeType::Face).unwrap();
    let mut owners: ogeom::core::FastMap<_, Vec<usize>> = ogeom::core::FastMap::default();
    let mut shapes: Vec<(bool, Vec<Shape>)> = Vec::new();
    for (at, face) in faces.iter().enumerate() {
        let data = back.node(face).unwrap().data().as_face().unwrap();
        let planar = matches!(
            back.geometry().surface(data.surface),
            Some(SurfaceGeometry::Plane(_))
        );
        let edges = explore_unique(&back, face, ShapeType::Edge).unwrap();
        for edge in &edges {
            owners.entry(edge.node()).or_default().push(at);
        }
        shapes.push((planar, edges));
    }
    let widest = explore_unique(&back, &out.shape, ShapeType::Edge)
        .unwrap()
        .iter()
        .filter(|e| {
            let faces = &owners[&e.node()];
            faces
                .iter()
                .any(|&at| shapes[at].0 && shapes[at].1.len() <= edges)
                && faces.iter().any(|&at| !shapes[at].0)
        })
        .map(|e| {
            back.node(e)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .tolerance
                .get()
        })
        .fold(0.0_f64, f64::max);
    (widest, out.coplanar_distance * 20.0)
}

/// A single facet left beside a curved face fitted to a piece of a spline
/// (a cylinder or torus standing for a blend or a turned profile) is no
/// chord of that surface: the facet's plane meets it millimetres off the
/// mesh edge they share, and the line threaded along that edge stands off
/// the curved face by the edge's sag, up to 0.05 to 0.1 on these parts
/// against reaches of 0.004 to 0.02. Each such facet comes back as a fan
/// onto the curved face, its seam lifted onto that face, and so does a
/// facet sharing its plane with one other, taken out of it: every edge
/// between a curved face and a plane of one or two facets holds within the
/// reach, and so does a facet whose seam the plan took within the reach
/// and the build placed past it, and a facet with a curved face across
/// every side, split at its middle into three. On the sliver part, a plane
/// of two facets beside a torus keeps its seams at 0.019 against a reach of
/// 0.004 and is held to its single facets alone.
#[test]
#[ignore = "heavy"]
fn facets_beside_spline_pieces_meet_them_within_the_reach() {
    for (name, edges) in [
        ("nist_ctc_02_asme1_rc.stp", 4),
        ("nist_ctc_04_asme1_rd.stp", 4),
        ("nist_ftc_07_asme1_rd.stp", 4),
        ("nist_ftc_10_asme1_rb.stp", 4),
        ("grid_point_on_a_diagonal_boundary.step", 4),
        ("sliver_on_a_diagonal_of_the_grid.step", 3),
    ] {
        let (widest, reach) = widest_facet_seam(name, edges);
        assert!(
            widest <= reach,
            "{name}: an edge between a curved face and a facet stands {widest} off, \
             past the reach {reach}"
        );
    }
}

/// A degenerate spline sliver's mesh converted: facets beside its curved
/// regions are built as fans whose ruled surface has no normal along the
/// seam. Each such fan's build fails, and the curved face its seam lies on
/// is faceted (named with why); the conversion comes back. The mesh is the
/// sliver part's drawn at a thousandth of its diagonal, kept as a file so
/// the converter sees the same triangles whatever the mesher draws. The
/// distance is given, the one the default widens to here: widened, the
/// regions the default distance found are put back before any is faceted.
#[test]
#[ignore = "heavy"]
fn a_face_that_cannot_be_built_is_faceted() {
    let path = format!(
        "{}/../../tests/corpus/spline_face_fit_runs_away.obj",
        env!("CARGO_MANIFEST_DIR")
    );
    let mesh = ogeom::io::mesh_formats::read_obj(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut back = Model::new();
    let options = MeshSolidOptions {
        coplanar_distance: Some(4.35e-6),
        ..MeshSolidOptions::default()
    };
    let out = solid_from_mesh(&mut back, &mesh, &options, T).unwrap();
    assert!(
        out.report
            .fallbacks
            .iter()
            .any(|f| f.reason == FallbackReason::BuildFailed),
        "{:?}",
        out.report.fallbacks
    );
    assert_eq!(out.report.curved_faceted, out.report.fallbacks.len());
    assert!(
        ogeom::mesh::triangulate(&back, &out.shape, Deflection::default(), T).is_ok(),
        "the converted shape does not mesh"
    );
}

/// A surface moved off its region: translated by `by` across it (along a
/// plane's normal, along a curved surface's frame `x`), or with `scale`
/// its radius grown by that factor (a plane's normal turned over).
fn displaced(surface: &Canonical, by: f64, scale: Option<f64>) -> Option<Canonical> {
    use ogeom::math::{Cone, Cylinder, Frame, Sphere, Torus, Transform};
    let shift = |frame: Frame| match surface {
        Canonical::Plane(_) => Transform::translation(frame.z().vector() * by),
        _ => Transform::translation(frame.x().vector() * by),
    };
    Some(match (surface, scale) {
        (Canonical::Plane(p), None) => Canonical::Plane(p.transformed(&shift(p.frame()), T).ok()?),
        (Canonical::Cylinder(c), None) => {
            Canonical::Cylinder(c.transformed(&shift(c.frame()), T).ok()?)
        }
        (Canonical::Cone(c), None) => Canonical::Cone(c.transformed(&shift(c.frame()), T).ok()?),
        (Canonical::Sphere(s), None) => {
            Canonical::Sphere(s.transformed(&shift(s.frame()), T).ok()?)
        }
        (Canonical::Torus(t), None) => Canonical::Torus(t.transformed(&shift(t.frame()), T).ok()?),
        (Canonical::Plane(p), Some(_)) => Canonical::Plane(p.reversed()),
        (Canonical::Cylinder(c), Some(k)) => {
            Canonical::Cylinder(Cylinder::new(c.frame(), c.radius() * k, T).ok()?)
        }
        (Canonical::Cone(c), Some(k)) => {
            Canonical::Cone(Cone::new(c.frame(), c.reference_radius() * k, c.half_angle(), T).ok()?)
        }
        (Canonical::Sphere(s), Some(k)) => {
            Canonical::Sphere(Sphere::new(s.frame(), s.radius() * k, T).ok()?)
        }
        (Canonical::Torus(t), Some(k)) => {
            Canonical::Torus(Torus::new(t.frame(), t.major_radius(), t.minor_radius() * k, T).ok()?)
        }
        _ => return None,
    })
}

/// The corpus part `name`'s own regions, one at a time put on a surface
/// moved off them (see [`displaced`]): each build still comes back a
/// valid, closed solid, and a region moved past what its seams can take up
/// is faceted, named in the report (a plane's triangles gathered again). Up to
/// `each` regions of each kind are moved, the largest first. Returns how
/// many builds were made.
fn displaced_regions_fall_back(name: &str, each: usize) -> usize {
    let path = format!("{}/../../tests/corpus/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).expect("the corpus file is committed");
    let import = ogeom::io::read_step(&text, T).unwrap();
    let model = import.document.model();
    let part = &import.solids[0];
    let diagonal = shape_bounds(model, part, T).unwrap().diagonal();
    let mesh = ogeom::mesh::triangulate(
        model,
        part,
        Deflection::with_chord(diagonal * 1e-3).unwrap(),
        T,
    )
    .unwrap();
    let regions = MeshRegions::find(&mesh, &MeshSolidOptions::default(), T).unwrap();
    let distance = regions.distance();
    let mut by_kind: std::collections::BTreeMap<u8, Vec<MeshRegion>> =
        std::collections::BTreeMap::new();
    for region in regions.regions() {
        let kind = match &region.surface {
            Some(Canonical::Plane(_)) => 0,
            Some(Canonical::Cylinder(_)) => 1,
            Some(Canonical::Cone(_)) => 2,
            Some(Canonical::Sphere(_)) => 3,
            Some(Canonical::Torus(_)) => 4,
            _ => continue,
        };
        by_kind.entry(kind).or_default().push(region);
    }
    let mut builds = 0;
    for (kind, mut list) in by_kind {
        list.sort_by_key(|a| std::cmp::Reverse(a.triangles.len()));
        for region in list.into_iter().take(each) {
            let surface = region.surface.clone().unwrap();
            let (mut lo, mut hi) = (
                ogeom::math::Point::new(f64::MAX, f64::MAX, f64::MAX),
                ogeom::math::Point::new(f64::MIN, f64::MIN, f64::MIN),
            );
            for &t in &region.triangles {
                for v in regions.triangles()[t] {
                    let p = regions.points()[v as usize];
                    lo = ogeom::math::Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                    hi = ogeom::math::Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
                }
            }
            // Far off, past what any seam's tolerance takes up, or a few
            // distances off, which the build may take up or fall back on.
            let far = (distance * 50.0).max(lo.distance(hi) * 0.02);
            let near = distance * 4.0;
            let mut moves = vec![(far, None, true), (near, None, false)];
            if kind == 0 {
                moves.push((0.0, Some(-1.0), true));
            } else {
                moves.extend([(0.0, Some(1.1), true), (0.0, Some(0.5), true)]);
            }
            for (by, scale, beyond) in moves {
                let Some(moved) = displaced(&surface, by, scale) else {
                    continue;
                };
                let mut edited = regions.clone();
                edited.put_surface_unverified(region.id, moved).unwrap();
                let what = format!(
                    "{name}: region {} of kind {kind} moved {by:e}, scaled {scale:?}",
                    region.id.index()
                );
                let mut back = Model::new();
                let out = match edited.build(&mut back) {
                    Ok(out) => out,
                    Err(e) => panic!("{what}: the build failed: {e}"),
                };
                builds += 1;
                assert!(out.closed, "{what}: {:?}", out.report);
                let diagnosis = check(&back, &out.shape, T).unwrap();
                assert!(diagnosis.is_valid(), "{what}: {diagnosis}");
                if beyond {
                    assert!(
                        out.report.fallbacks.iter().any(|f| f.region == region.id),
                        "{what}: not faceted: {:?}",
                        out.report.fallbacks
                    );
                }
            }
        }
    }
    builds
}

#[test]
fn a_displaced_region_falls_back_to_facets() {
    assert!(displaced_regions_fall_back("nist_ftc_11_asme1_rb.stp", 1) > 0);
}

#[test]
#[ignore = "heavy"]
fn displaced_regions_fall_back_to_facets_across_parts() {
    for name in [
        "nist_ctc_01_asme1_rd.stp",
        "nist_ftc_06_asme1_rd.stp",
        "nist_ftc_08_asme1_rc.stp",
        "nist_ftc_09_asme1_rd.stp",
        "m5x16_bhcs.step",
    ] {
        assert!(displaced_regions_fall_back(name, 4) > 0, "{name}");
    }
}

/// nist_ftc_07 drawn in strips and listed from its 1994th triangle, kept as
/// a file.
fn ftc_07_in_strips() -> ogeom::topo::Triangulation {
    let path = format!(
        "{}/../../tests/corpus/nist_ftc_07_drawn_in_strips.obj",
        env!("CARGO_MANIFEST_DIR")
    );
    ogeom::io::mesh_formats::read_obj(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// The six strips of a narrow band of nist_ftc_07 drawn in strips, a flat
/// face 2.2 mm by 33 mm between two small cones, by where their vertices
/// lie.
fn band_in_strips(regions: &MeshRegions) -> Vec<usize> {
    let points = regions.points();
    let band = regions
        .triangles()
        .iter()
        .enumerate()
        .filter(|(_, t)| {
            t.iter().all(|&v| {
                let p = points[v as usize];
                (-145.9..=-118.7).contains(&p.x)
                    && (10.47..=12.71).contains(&p.y)
                    && (74.3..=101.5).contains(&p.z)
            })
        })
        .map(|(t, _)| t)
        .collect::<Vec<_>>();
    assert_eq!(band.len(), 6);
    band
}

/// nist_ftc_07 drawn in strips, its narrow band put on the ball of radius
/// ninety its eight corners all lie on (two rows of four, each row a
/// trapezoid, and every such trapezoid lies on a circle). Built, the band
/// closes over the wrong part of the ball, 223 square millimetres for the
/// 85 its facets cover, and the body's volume is off. That face gives up
/// its recognition, its area showing it the one astray, and the rest of the
/// part keeps theirs: not all 170 curved regions faceted for one.
#[test]
#[ignore = "heavy"]
fn a_face_closed_the_wrong_way_gives_up_alone() {
    let mesh = ftc_07_in_strips();
    let mut regions = MeshRegions::find(&mesh, &MeshSolidOptions::default(), T).unwrap();
    let band = band_in_strips(&regions);
    // Recognition reads the band as a flat face between two cones, each
    // with strips beyond it: cut off at the band and joined, the band is
    // one region again.
    let mut ids: Vec<_> = band
        .iter()
        .map(|&t| regions.region_of(t).unwrap())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    for id in ids {
        let triangles = regions.region(id).unwrap().triangles;
        let corners = |t: usize| regions.triangles()[t];
        let beyond: Vec<usize> = triangles
            .iter()
            .copied()
            .filter(|t| !band.contains(t))
            .collect();
        let mut cut: Vec<[u32; 2]> = Vec::new();
        for &t in triangles.iter().filter(|t| band.contains(t)) {
            let c = corners(t);
            for (a, b) in [(c[0], c[1]), (c[1], c[2]), (c[2], c[0])] {
                if beyond
                    .iter()
                    .any(|&u| corners(u).contains(&a) && corners(u).contains(&b))
                {
                    cut.push([a, b]);
                }
            }
        }
        if cut.is_empty() {
            continue;
        }
        let ends = |v: u32| cut.iter().filter(|e| e.contains(&v)).count();
        let mut path = vec![
            cut.iter()
                .flatten()
                .copied()
                .find(|&v| ends(v) == 1)
                .unwrap(),
        ];
        while let Some(e) = cut.iter().position(|e| e.contains(path.last().unwrap())) {
            let e = cut.remove(e);
            path.push(if e[0] == *path.last().unwrap() {
                e[1]
            } else {
                e[0]
            });
        }
        regions.split(id, &path).unwrap();
    }
    let mut merged = regions.region_of(band[0]).unwrap();
    loop {
        let others: Vec<_> = band
            .iter()
            .map(|&t| regions.region_of(t).unwrap())
            .filter(|&id| id != merged)
            .collect();
        if others.is_empty() {
            break;
        }
        merged = others
            .iter()
            .find_map(|&id| regions.merge(merged, id).ok())
            .expect("the band's pieces meet");
    }
    regions
        .fit(merged, SurfaceKind::Sphere, &FitConstraints::default())
        .unwrap();
    let mut back = Model::new();
    let out = regions.build(&mut back).unwrap();
    assert!(out.closed, "{:?}", out.report);
    let diagnosis = check(&back, &out.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert!(out.report.curved_faceted <= 3, "{:?}", out.report.fallbacks);
    assert!(
        out.report
            .fallbacks
            .iter()
            .any(|f| f.region == merged && f.reason == FallbackReason::VolumeOff),
        "{:?}",
        out.report.fallbacks
    );
    assert!(
        curved(&back, &out.shape) >= 160,
        "{} curved faces",
        curved(&back, &out.shape)
    );
}

/// The same band, left to recognition: its middle strip spans many times
/// the turn of the ball its end strips do, so the ball is a flat face the
/// fit runs through, as a drum's would be, and nothing is faceted.
#[test]
#[ignore = "heavy"]
fn a_narrow_band_drawn_in_strips_is_not_read_as_a_ball() {
    let mesh = ftc_07_in_strips();
    let regions = MeshRegions::find(&mesh, &MeshSolidOptions::default(), T).unwrap();
    for t in band_in_strips(&regions) {
        let region = regions.region(regions.region_of(t).unwrap()).unwrap();
        assert!(
            !matches!(region.surface, Some(Canonical::Sphere(_))),
            "{region:?}"
        );
    }
    let mut back = Model::new();
    let out = solid_from_mesh(&mut back, &mesh, &MeshSolidOptions::default(), T).unwrap();
    assert!(out.closed, "{:?}", out.report);
    let diagnosis = check(&back, &out.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(out.report.curved_faceted, 0, "{:?}", out.report.fallbacks);
}
