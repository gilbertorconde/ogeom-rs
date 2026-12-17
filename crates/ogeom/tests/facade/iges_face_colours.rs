//! IGES face colours: a face's colour written on its face (510) or
//! trimmed surface (144), and read from the face, trimmed surface or
//! untrimmed surface entity, or from the surface it lies on, as exporters
//! write them. Each solid read keeps the volume its closed form gives.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::Tolerances;
use ogeom::doc::{Colour, Document};
use ogeom::math::{Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Filter, Model, Shape, ShapeType, explore};

use super::iges_surface_decks::{deck, item};

const T: Tolerances = Tolerances::millimetres();

/// The specification's palette colours 2 to 4.
const RED: Colour = Colour::rgb(1.0, 0.0, 0.0);
const GREEN: Colour = Colour::rgb(0.0, 1.0, 0.0);
const BLUE: Colour = Colour::rgb(0.0, 0.0, 1.0);

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn same(a: Option<Colour>, b: Option<Colour>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => [a.r - b.r, a.g - b.g, a.b - b.b]
            .iter()
            .all(|d| d.abs() <= 1e-4),
        (None, None) => true,
        _ => false,
    }
}

/// Each face of the solid with the point its boundary centres on.
fn faces_at(model: &Model, solid: &Shape) -> Vec<(Shape, Point)> {
    explore(model, solid, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .map(|f| {
            let (at, _) = ogeom::algo::face_normal(model, &f, T).unwrap();
            (f, at)
        })
        .collect()
}

/// The colour each face of the import's only part shows.
fn shown(import: &ogeom::io::IgesImport) -> Vec<(Point, Option<Colour>)> {
    let document = &import.document;
    let (part, _) = document.products().next().unwrap();
    faces_at(document.model(), &import.solids[0])
        .into_iter()
        .map(|(f, at)| (at, document.resolved_colour(part, &f)))
        .collect()
}

/// A box with a colour of its own, its top red and its two ends green,
/// written as a manifold solid and as trimmed faces: read back, each face
/// shows the colour it went out with, and the box keeps its volume.
#[test]
fn face_colours_round_trip_as_a_solid_and_as_faces() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let teal = Colour::rgb(0.2, 0.4, 0.6);
    let faces = faces_at(&model, &solid);
    let mut document = Document::over(model);
    document.add_part("box", solid.clone());
    document.set_colour(&solid, teal);
    let want = |at: Point| {
        if (at.z - 8.0).abs() < 1e-9 {
            RED
        } else if at.x.abs() < 1e-9 || (at.x - 20.0).abs() < 1e-9 {
            GREEN
        } else {
            teal
        }
    };
    for (face, at) in &faces {
        if want(*at) != teal {
            document.set_colour(face, want(*at));
        }
    }
    for as_faces in [false, true] {
        let options = ogeom::io::IgesOptions::default().with_solids_as_faces(as_faces);
        let deck = ogeom::io::write_iges_with(&document, options, T)
            .unwrap()
            .text;
        if !as_faces {
            assert_eq!(
                super::iges_roundtrip::entities_of(&deck, 314),
                3,
                "one per colour"
            );
            // Only the faces whose colour is not the body's carry one.
            assert_eq!(coloured_entries(&deck, 510), 3);
        }
        let import = ogeom::io::read_iges(&deck, T).unwrap();
        assert_eq!(import.solids.len(), 1);
        let v = volume(import.document.model(), &import.solids[0]);
        assert!((v - 1920.0).abs() < 1e-6, "{v}");
        let read = shown(&import);
        assert_eq!(read.len(), 6);
        for (at, colour) in read {
            assert!(same(colour, Some(want(at))), "{at:?}: {colour:?}");
        }
    }
}

/// The bilinear B-spline patch (128) through four corners.
fn patch(corners: [[f64; 3]; 4]) -> String {
    let points: Vec<String> = corners
        .iter()
        .flat_map(|p| p.iter().map(|c| format!("{c:?}")))
        .collect();
    format!(
        "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,{},0.,1.,0.,1.",
        points.join(",")
    )
}

/// The six faces of the cube `[0, a]³` by the corners of their bilinear
/// patches, the two horizontal ones first.
fn cube_faces(a: f64) -> [[[f64; 3]; 4]; 6] {
    [
        [[0., 0., 0.], [a, 0., 0.], [0., a, 0.], [a, a, 0.]],
        [[0., 0., a], [a, 0., a], [0., a, a], [a, a, a]],
        [[0., 0., 0.], [a, 0., 0.], [0., 0., a], [a, 0., a]],
        [[0., a, 0.], [a, a, 0.], [0., a, a], [a, a, a]],
        [[0., 0., 0.], [0., a, 0.], [0., 0., a], [0., a, a]],
        [[a, 0., 0.], [a, a, 0.], [a, 0., a], [a, a, a]],
    ]
}

/// The entities of one face as a surface exporter writes it: a trimmed
/// surface (144) over its patch, bounded by a curve on the surface (142)
/// whose model-space curve is a composite (102) of the four lines (110)
/// round the patch's corners. The items start at directory entry `de`;
/// `on_trim` and `on_surface` are the colour fields of the 144 and of the
/// patch.
fn trimmed_face(
    corners: [[f64; 3]; 4],
    de: usize,
    on_trim: i64,
    on_surface: i64,
) -> Vec<super::iges_surface_decks::Item> {
    let [p00, p10, p01, p11] = corners;
    let ring = [p00, p10, p11, p01, p00];
    let mut items: Vec<_> = ring
        .windows(2)
        .map(|w| {
            let [a, b] = [w[0], w[1]];
            let params = format!(
                "{:?},{:?},{:?},{:?},{:?},{:?}",
                a[0], a[1], a[2], b[0], b[1], b[2]
            );
            item(110, 0, true, &params)
        })
        .collect();
    let line = |k: usize| de + 2 * k;
    items.push(item(
        102,
        0,
        true,
        &format!("4,{},{},{},{}", line(0), line(1), line(2), line(3)),
    ));
    items.push(item(128, 0, true, &patch(corners)).coloured(on_surface));
    items.push(item(
        142,
        0,
        true,
        &format!("0,{},0,{},2", line(5), line(4)),
    ));
    items.push(item(144, 0, false, &format!("{},1,0,{}", line(5), line(6))).coloured(on_trim));
    items
}

/// The entities of one face as a bounded surface (143) over its patch,
/// its boundary entity (141) a composite (102) of the four lines (110)
/// round the patch's corners; eight items from directory entry `de`, as
/// [`trimmed_face`] writes. `on_bounded` and `on_surface` are the colour
/// fields of the 143 and of the patch.
fn bounded_face(
    corners: [[f64; 3]; 4],
    de: usize,
    on_bounded: i64,
    on_surface: i64,
) -> Vec<super::iges_surface_decks::Item> {
    let mut items = trimmed_face(corners, de, 0, on_surface);
    items.truncate(6);
    let at = |k: usize| de + 2 * k;
    items.push(item(
        141,
        0,
        true,
        &format!("0,1,{},1,{},1,0", at(5), at(4)),
    ));
    items.push(item(143, 0, false, &format!("0,{},1,{}", at(5), at(6))).coloured(on_bounded));
    items
}

/// A surface deck as exporters write one: a cube of five trimmed surfaces
/// and a bounded one. The two horizontal faces and the bounded face at
/// `x = a` are coloured only through their patches, pointing at a colour
/// definition (314); the other three through the trimmed surfaces, in the
/// palette's blue, one of them over a green patch, which its own colour
/// outranks. The faces sew into the cube, each showing its colour; a deck
/// whose faces are all one palette red gives the cube that colour as a
/// whole.
#[test]
fn a_surface_deck_reads_each_face_colour() {
    let a = 10.0;
    let amber = Colour::rgb(1.0, 0.5, 0.0);
    // Eight items a face; the 314 follows the six faces.
    let colour_de = 2 * 48 + 1;
    let mut items = Vec::new();
    for (k, corners) in cube_faces(a).into_iter().enumerate() {
        let de = 2 * items.len() + 1;
        let amber_de = -(colour_de as i64);
        items.extend(match k {
            0 | 1 => trimmed_face(corners, de, 0, amber_de),
            2 => trimmed_face(corners, de, 4, 3),
            5 => bounded_face(corners, de, 0, amber_de),
            _ => trimmed_face(corners, de, 4, 0),
        });
    }
    items.push(item(314, 0, false, "100.,50.,0.,5HAMBER"));
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert_eq!(
        import.solids.len(),
        1,
        "{} sheets, {:?}",
        import.sheets.len(),
        import.report.warnings
    );
    assert!(
        import.report.skipped.is_empty(),
        "{:?}",
        import.report.skipped
    );
    let v = volume(import.document.model(), &import.solids[0]);
    assert!((v - a * a * a).abs() < 1e-6, "{v}");
    assert_eq!(import.document.colour_of(&import.solids[0]), None);
    for (at, colour) in shown(&import) {
        let horizontal = at.z.abs() < 1e-9 || (at.z - a).abs() < 1e-9;
        let want = if horizontal || (at.x - a).abs() < 1e-9 {
            amber
        } else {
            BLUE
        };
        assert!(same(colour, Some(want)), "{at:?}: {colour:?}");
    }

    let mut red = Vec::new();
    for corners in cube_faces(a) {
        let de = 2 * red.len() + 1;
        red.extend(trimmed_face(corners, de, 2, 0));
    }
    let import = ogeom::io::read_iges(&deck(&red), T).unwrap();
    assert_eq!(import.solids.len(), 1);
    let document = &import.document;
    assert!(same(document.colour_of(&import.solids[0]), Some(RED)));
    for (face, _) in faces_at(document.model(), &import.solids[0]) {
        assert_eq!(
            document.colour_of(&face),
            None,
            "the body's colour, not each face's"
        );
    }
}

/// Set the colour field of every directory entry of type `kind`, the `k`th
/// of them to `colour(k)`.
fn recolour(deck: &str, kind: i64, colour: impl Fn(usize) -> i64) -> String {
    let lines: Vec<&str> = deck.lines().collect();
    let mut out = Vec::with_capacity(lines.len());
    let mut k = 0;
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        let directory = line.as_bytes().get(72) == Some(&b'D');
        if directory && line[..8].trim().parse::<i64>().ok() == Some(kind) {
            let second = lines[i + 1];
            out.push(line.to_owned());
            out.push(format!(
                "{}{:>8}{}",
                &second[..16],
                colour(k),
                &second[24..]
            ));
            k += 1;
            i += 2;
        } else {
            out.push(line.to_owned());
            i += 1;
        }
    }
    out.join("\n") + "\n"
}

/// How many directory entries of type `kind` give a colour.
fn coloured_entries(deck: &str, kind: i64) -> usize {
    let lines: Vec<&str> = deck
        .lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .collect();
    lines
        .chunks(2)
        .filter(|pair| pair[0][..8].trim().parse::<i64>().ok() == Some(kind))
        .filter(|pair| !matches!(pair[1][16..24].trim(), "" | "0"))
        .count()
}

/// A manifold solid as exporters colour one: by each face (510), three
/// palette colours in turn, or only by the surfaces the faces lie on.
/// The faces read their own colours, or their surfaces'; a solid whose
/// faces all show one colour shows it as a whole.
#[test]
fn a_manifold_solid_reads_its_faces_or_their_surfaces_colours() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = ogeom::io::write_iges(&document, T).unwrap();

    let by_face = recolour(&plain, 510, |k| 2 + (k % 3) as i64);
    let import = ogeom::io::read_iges(&by_face, T).unwrap();
    let v = volume(import.document.model(), &import.solids[0]);
    assert!((v - 1920.0).abs() < 1e-6, "{v}");
    assert_eq!(import.document.colour_of(&import.solids[0]), None);
    let read = shown(&import);
    for want in [RED, GREEN, BLUE] {
        let n = read.iter().filter(|(_, c)| same(*c, Some(want))).count();
        assert_eq!(n, 2, "{want:?} in {read:?}");
    }

    let surfaces: Vec<i64> = plain
        .lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .step_by(2)
        .filter_map(|l| l[..8].trim().parse().ok())
        .filter(|k| matches!(k, 108 | 128 | 190))
        .collect();
    assert!(!surfaces.is_empty());
    let mut by_surface = plain.clone();
    for kind in [108, 128, 190] {
        by_surface = recolour(&by_surface, kind, |_| 4);
    }
    let import = ogeom::io::read_iges(&by_surface, T).unwrap();
    assert!(same(
        import.document.colour_of(&import.solids[0]),
        Some(BLUE)
    ));
}

/// A red solid over white surfaces, as a deck whose surfaces kept an old
/// colour: every face shows red, the solid's colour outranking its faces'
/// surfaces'.
#[test]
fn a_solid_colour_outranks_its_surfaces() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = ogeom::io::write_iges(&document, T).unwrap();
    let mut stale = recolour(&plain, 186, |_| 2);
    for kind in [108, 128, 190] {
        stale = recolour(&stale, kind, |_| 8);
    }
    let import = ogeom::io::read_iges(&stale, T).unwrap();
    assert!(same(
        import.document.colour_of(&import.solids[0]),
        Some(RED)
    ));
    for (at, colour) in shown(&import) {
        assert!(same(colour, Some(RED)), "{at:?}: {colour:?}");
    }
}

/// The colour a face shows: its own, else its body's.
fn face_or_body(document: &Document, body: &Shape, face: &Shape) -> Option<Colour> {
    document
        .colour_of(face)
        .or_else(|| document.colour_of(body))
}

/// An open sheet of three trimmed faces round a cube's corner, red, green
/// and uncoloured, and an untrimmed patch standing alone in yellow: the
/// sheet keeps no colour and each face its own, and the patch's sheet
/// shows yellow as a whole. Each sheet has the area its faces give.
#[test]
fn open_sheets_read_their_face_colours() {
    let a = 10.0;
    let corner = cube_faces(a);
    let mut items = Vec::new();
    for (corners, colour) in [(corner[0], 2), (corner[2], 3), (corner[4], 0)] {
        let de = 2 * items.len() + 1;
        items.extend(trimmed_face(corners, de, colour, 0));
    }
    let far = [
        [50., 0., 0.],
        [50. + a, 0., 0.],
        [50., a, 0.],
        [50. + a, a, 0.],
    ];
    items.push(item(128, 0, false, &patch(far)).coloured(5));
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert!(import.solids.is_empty());
    assert_eq!(import.sheets.len(), 2, "{:?}", import.report.warnings);
    let document = &import.document;
    let model = document.model();
    let yellow = Colour::rgb(1.0, 1.0, 0.0);
    for sheet in &import.sheets {
        let faces = faces_at(model, sheet);
        let area = ogeom::algo::surface_properties(model, sheet, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!(
            (area - f64::from(u32::try_from(faces.len()).unwrap()) * a * a).abs() < 1e-6,
            "{area}"
        );
        if faces.len() == 1 {
            assert!(same(document.colour_of(sheet), Some(yellow)));
            assert_eq!(document.colour_of(&faces[0].0), None);
            continue;
        }
        assert_eq!(faces.len(), 3);
        assert_eq!(document.colour_of(sheet), None);
        for (face, at) in &faces {
            let want = if at.z.abs() < 1e-9 {
                Some(RED)
            } else if at.y.abs() < 1e-9 {
                Some(GREEN)
            } else {
                None
            };
            assert!(same(face_or_body(document, sheet, face), want), "{at:?}");
        }
    }
}

/// Colour fields that name no colour, as damaged or careless exporters
/// write them: a definition with no components, one with text for a
/// component, one with a component that is not a number and one past 100,
/// a palette number past 8, and a pointer at a line. Each patch reads
/// uncoloured, and one warning names the entity at fault.
#[test]
fn colours_that_name_no_colour_are_ignored_by_name() {
    let a = 10.0;
    let colours = [-13, -15, 9, -17, -19, -21];
    let mut items: Vec<_> = colours
        .iter()
        .enumerate()
        .map(|(k, &c)| {
            let x = 20.0 * f64::from(u32::try_from(k).unwrap());
            let corners = [[x, 0., 0.], [x + a, 0., 0.], [x, a, 0.], [x + a, a, 0.]];
            item(128, 0, false, &patch(corners)).coloured(c)
        })
        .collect();
    items.push(item(314, 0, false, ""));
    items.push(item(314, 0, false, "5HAMBER,1.,2."));
    items.push(item(110, 0, false, "0.,0.,50.,1.,0.,50."));
    items.push(item(314, 0, false, "NaN,0.,0."));
    items.push(item(314, 0, false, "150.,0.,0."));
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert_eq!(import.sheets.len(), 6);
    let document = &import.document;
    for sheet in &import.sheets {
        assert_eq!(document.colour_of(sheet), None);
        for (face, _) in faces_at(document.model(), sheet) {
            assert_eq!(document.colour_of(&face), None);
        }
    }
    let warnings = &import.report.warnings;
    for de in [13, 15, 5, 7, 19, 21] {
        let named = format!("D{de}: ");
        let n = warnings.iter().filter(|w| w.starts_with(&named)).count();
        assert_eq!(n, 1, "{named} in {warnings:?}");
    }
}
