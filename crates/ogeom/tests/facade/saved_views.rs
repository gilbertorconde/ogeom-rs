//! Saved views and notes. An annotated part organises
//! its PMI presentation into named views. The views survive the native
//! document format and STEP, and notes survive the document.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::{OgeomError, Tolerances};
use ogeom::math::{Direction, Frame, Point};
use ogeom::topo::Model;

const T: Tolerances = Tolerances::millimetres();

fn annotated_document() -> ogeom::doc::Document {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 10.0, 5.0), T)
        .unwrap()
        .shape;
    let mut document = ogeom::doc::Document::over(model);
    let part = document.add_part("block", block);

    // Two drawn callouts, no semantics behind them: a note-shaped drawing
    // and a frame-shaped one.
    for (name, y) in [("width", 0.0), ("height", 4.0)] {
        document.pmi_mut().callouts.push(ogeom::doc::Callout {
            name: name.into(),
            plane: Some(Frame::WORLD),
            polylines: vec![vec![Point::new(0.0, y, 6.0), Point::new(20.0, y, 6.0)]],
            annotates: None,
            items: Vec::new(),
            text: None,
        });
    }
    let front = Frame::new(Point::new(10.0, -30.0, 2.5), Direction::Y, Direction::X, T).unwrap();
    let top = Frame::new(Point::new(10.0, 5.0, 40.0), Direction::Z, Direction::X, T).unwrap();
    document.add_view(ogeom::doc::View {
        name: "front".into(),
        frame: front,
        clipping: None,
        callouts: vec![0],
    });
    document.add_view(ogeom::doc::View {
        name: "top".into(),
        frame: top,
        clipping: None,
        callouts: vec![0, 1],
    });
    document.add_note(ogeom::doc::Note {
        author: "gil".into(),
        text: "check the width against the fixture".into(),
        product: Some(part),
    });
    document
}

/// The native document format carries views, notes and the callouts the
/// views index: written, read, and equal field for field.
#[test]
fn views_and_notes_survive_the_native_document() {
    let document = annotated_document();
    let text =
        ogeom::io::native::write_document(&document, ogeom::io::native::WriteOptions::default())
            .unwrap();
    let back = ogeom::io::native::read_document(&text).unwrap();

    assert_eq!(back.pmi().callouts.len(), 2);
    assert_eq!(back.views().len(), 2);
    assert_eq!(back.views()[0].name, "front");
    assert_eq!(back.views()[0].callouts, vec![0]);
    assert_eq!(back.views()[1].callouts, vec![0, 1]);
    assert!(
        back.views()[1]
            .frame
            .origin()
            .distance(Point::new(10.0, 5.0, 40.0))
            < 1e-9
    );
    assert_eq!(back.notes().len(), 1);
    assert_eq!(back.notes()[0].author, "gil");
    assert!(back.notes()[0].product.is_some());
}

/// STEP carries the views as the named draughting models they are there:
/// name, camera placement, and which callouts each presents.
#[test]
fn views_survive_step() {
    let document = annotated_document();
    let text = ogeom::io::write_step(&document, T).unwrap();
    assert!(
        text.contains("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }")
    );
    assert!(text.contains("'ap242_managed_model_based_3d_engineering_mim_lf',2014,"));
    assert_eq!(text.matches("=VIEW_VOLUME(.PARALLEL.,").count(), 2);
    let import = ogeom::io::read_step(&text, T).unwrap();
    let back = &import.document;

    assert_eq!(back.pmi().callouts.len(), 2, "{:?}", import.report.warnings);
    assert_eq!(back.views().len(), 2);
    let top = back
        .views()
        .iter()
        .find(|v| v.name == "top")
        .expect("the top view survives by name");
    assert!(top.frame.origin().distance(Point::new(10.0, 5.0, 40.0)) < 1e-9);
    assert_eq!(top.callouts.len(), 2);
    let front = back.views().iter().find(|v| v.name == "front").unwrap();
    assert_eq!(front.callouts.len(), 1);
    assert_eq!(back.pmi().callouts[front.callouts[0]].name, "width");
    // Both fitted windows cover the full 20 mm width, including the
    // unannotated side of the block. The views have no authored clips.
    for i in 0..2 {
        let volume = back.view_volume(i).unwrap();
        assert!(volume.width >= 20.0 && volume.height > 0.0);
        assert!(!volume.clip_front && !volume.clip_back && !volume.clip_sides);
    }
}

#[test]
fn camera_without_annotations_keeps_its_window_and_section() {
    use ogeom::doc::{Document, View, ViewVolume};
    let mut document = Document::new();
    let block = ogeom::algo::make_box(document.model_mut(), Frame::WORLD, (8.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    document.add_part("block", block);
    let plain = ogeom::io::write_step(&document, T).unwrap();
    assert!(plain.contains("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'))"));
    let volume = ViewVolume {
        central: true,
        projection_point: Point::new(0.0, 0.0, 12.0),
        window: Frame::WORLD.with_origin(Point::new(-6.0, -4.0, 2.0)),
        width: 12.0,
        height: 8.0,
        front: 5.0,
        back: -3.0,
        clip_front: true,
        clip_back: true,
        clip_sides: true,
    };
    let view = View {
        name: "detail".into(),
        frame: Frame::WORLD,
        clipping: Some(ogeom::math::Plane::new(Frame::WORLD)),
        callouts: Vec::new(),
    };
    document.add_view_with_volume(view.clone(), volume);
    let text = ogeom::io::write_step(&document, T).unwrap();
    assert!(text.contains("=CAMERA_MODEL_D3_MULTI_CLIPPING('detail',"));
    assert!(text.contains(",2.0,5.0,.T.,-3.0,.T.,.T.,#"));
    let back = ogeom::io::read_step(&text, T).unwrap().document;
    // Axis-aligned directions and small integers are exact in both formats.
    assert_eq!(back.views(), &[view]);
    assert_eq!(back.view_volume(0), Some(&volume));
    let native = ogeom::io::native::write_document(&back, Default::default()).unwrap();
    let stored = ogeom::io::native::read_document(&native).unwrap();
    assert_eq!(stored.view_volume(0), Some(&volume));

    let mut invalid = volume;
    invalid.width = 0.0;
    let mut detail = back.views()[0].clone();
    detail.name = "empty".into();
    document.add_view_with_volume(detail, invalid);
    let error = ogeom::io::write_step(&document, T).unwrap_err();
    assert!(matches!(error, OgeomError::Construction(_)), "{error:?}");
    assert!(
        error
            .to_string()
            .contains("view 'empty' has a window without a positive width")
    );
}

/// A change to a valid volume, given a left-handed and a tilted window.
type Spoil = fn(&mut ogeom::doc::ViewVolume, Frame, Frame);

fn stated_volume() -> ogeom::doc::ViewVolume {
    ogeom::doc::ViewVolume {
        central: true,
        projection_point: Point::new(0.0, 0.0, 12.0),
        window: Frame::WORLD.with_origin(Point::new(-6.0, -4.0, 2.0)),
        width: 12.375,
        height: 8.0,
        front: 5.0,
        back: -3.0,
        clip_front: true,
        clip_back: true,
        clip_sides: true,
    }
}

fn block_with_view(volume: Option<ogeom::doc::ViewVolume>) -> ogeom::doc::Document {
    let mut document = ogeom::doc::Document::new();
    let block = ogeom::algo::make_box(document.model_mut(), Frame::WORLD, (8.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    document.add_part("block", block);
    let view = ogeom::doc::View {
        name: "detail".into(),
        frame: Frame::WORLD,
        clipping: None,
        callouts: Vec::new(),
    };
    match volume {
        Some(volume) => document.add_view_with_volume(view, volume),
        None => document.add_view(view),
    };
    document
}

/// A stated volume raises the native document's version, so a reader
/// that predates it refuses the file by its number; a document without
/// one keeps the version its model needs, and the text reads as before.
/// A file claiming an older version that still states a volume is
/// refused by name.
#[test]
fn a_view_volume_raises_the_native_version() {
    let options = ogeom::io::native::WriteOptions::default;
    let plain = ogeom::io::native::write_document(&block_with_view(None), options()).unwrap();
    let header = plain.lines().next().unwrap();
    assert!(header == "ogeom 2" || header == "ogeom 3", "{header}");
    assert!(!plain.contains(" volume "));
    assert_eq!(
        ogeom::io::native::read_document(&plain)
            .unwrap()
            .views()
            .len(),
        1
    );

    let stated = block_with_view(Some(stated_volume()));
    let text = ogeom::io::native::write_document(&stated, options()).unwrap();
    assert_eq!(text.lines().next(), Some("ogeom 5"));
    // Only the header and the view's record differ.
    let rest = |t: &str| -> Vec<String> {
        t.lines()
            .skip(1)
            .filter(|l| !l.starts_with("doc-view"))
            .map(str::to_owned)
            .collect()
    };
    assert_eq!(rest(&text), rest(&plain));
    let back = ogeom::io::native::read_document(&text).unwrap();
    assert_eq!(back.view_volume(0), Some(&stated_volume()));

    // The same record under an older header is refused by its version.
    let older = text.replacen("ogeom 5\n", "ogeom 4\n", 1);
    let error = ogeom::io::native::read_document(&older).unwrap_err();
    assert!(matches!(error, OgeomError::Construction(_)), "{error:?}");
    assert!(
        error
            .to_string()
            .contains("view 'detail' states a volume, which a version 4 document cannot hold"),
        "{error}"
    );
}

/// Every reader and writer of a volume refuses one no format can state:
/// a non-finite value, an extent that is not positive (NaN included), a
/// window not facing +Z or left-handed; and STEP refuses a left-handed
/// section plane. A STEP read skips such a view with a warning instead.
#[test]
fn a_volume_no_format_can_state_is_refused_everywhere() {
    let left = Frame::from_axes(
        Point::new(-6.0, -4.0, 2.0),
        Direction::X,
        -Direction::Y,
        Direction::Z,
        T,
    )
    .unwrap();
    let tilted = Frame::new(Point::new(-6.0, -4.0, 2.0), Direction::X, Direction::Y, T).unwrap();
    let cases: [(&str, Spoil); 7] = [
        ("non-finite", |v, _, _| v.front = f64::INFINITY),
        ("non-finite", |v, _, _| {
            v.projection_point = Point::new(f64::NAN, 0.0, 0.0)
        }),
        ("non-finite", |v, _, _| v.width = f64::NAN),
        ("positive width", |v, _, _| v.width = 0.0),
        ("positive width", |v, _, _| v.height = -1.0),
        ("right-handed frame facing +Z", |v, left, _| v.window = left),
        ("right-handed frame facing +Z", |v, _, tilted| {
            v.window = tilted
        }),
    ];
    for (needle, spoil) in cases {
        let mut volume = stated_volume();
        spoil(&mut volume, left, tilted);
        let document = block_with_view(Some(volume));
        let step = ogeom::io::write_step(&document, T).unwrap_err();
        let native = ogeom::io::native::write_document(&document, Default::default()).unwrap_err();
        for error in [step, native] {
            assert!(matches!(error, OgeomError::Construction(_)), "{error:?}");
            assert!(error.to_string().contains(needle), "{needle}: {error}");
        }
    }

    // A native file edited to a negative width is refused on reading.
    let good = ogeom::io::native::write_document(
        &block_with_view(Some(stated_volume())),
        Default::default(),
    )
    .unwrap();
    assert_eq!(good.matches(" 12.375 ").count(), 1);
    let error =
        ogeom::io::native::read_document(&good.replace(" 12.375 ", " -12.375 ")).unwrap_err();
    assert!(matches!(error, OgeomError::Construction(_)), "{error:?}");
    assert!(error.to_string().contains("positive width"), "{error}");

    let mut document = block_with_view(Some(stated_volume()));
    let mut sectioned = document.views()[0].clone();
    sectioned.name = "section".into();
    sectioned.clipping = Some(ogeom::math::Plane::new(left));
    document.add_view_with_volume(sectioned, stated_volume());
    let error = ogeom::io::write_step(&document, T).unwrap_err();
    assert!(matches!(error, OgeomError::Construction(_)), "{error:?}");
    assert!(
        error
            .to_string()
            .contains("section plane of view 'section' has a left-handed frame"),
        "{error}"
    );
}

/// A camera with only a frame is fitted around the placed bodies and the
/// construction geometry, placed through the assembly: a construction
/// point 150 along Y in a part placed that far, beside an 8 by 6 block,
/// gives a 300 wide window. With everything on the camera's axis the
/// window takes its scale from the distance along it; with everything at
/// the camera's origin there is nothing to fit, and that is refused.
#[test]
fn a_frame_only_view_is_fitted_around_construction_too() {
    use ogeom::doc::ConstructionGeometry;
    let mut document = block_with_view(None);
    let empty = |document: &mut ogeom::doc::Document| {
        ogeom::algo::make_compound(document.model_mut(), &[])
            .unwrap()
            .shape
    };
    let shape = empty(&mut document);
    let pin = document.add_part("pin", shape);
    document
        .add_construction(pin, "tip", ConstructionGeometry::Point(Point::ORIGIN))
        .unwrap();
    let rig = document.add_assembly("rig");
    let along = ogeom::math::Transform::translation(ogeom::math::Vector::new(0.0, 150.0, 0.0));
    document.add_instance(rig, pin, along, None).unwrap();
    let text = ogeom::io::write_step(&document, T).unwrap();
    let back = ogeom::io::read_step(&text, T).unwrap().document;
    let fitted = back.view_volume(0).unwrap();
    assert_eq!((fitted.width, fitted.height), (300.0, 300.0));
    assert_eq!(fitted.window.origin(), Point::new(-150.0, -150.0, 0.0));

    for (z, width) in [(7.0, Some(14.0)), (0.0, None)] {
        let mut document = ogeom::doc::Document::new();
        let shape = empty(&mut document);
        let pin = document.add_part("pin", shape);
        document
            .add_construction(
                pin,
                "tip",
                ConstructionGeometry::Point(Point::new(0.0, 0.0, z)),
            )
            .unwrap();
        document.add_view(ogeom::doc::View {
            name: "axial".into(),
            frame: Frame::WORLD,
            clipping: None,
            callouts: Vec::new(),
        });
        match width {
            Some(width) => {
                let text = ogeom::io::write_step(&document, T).unwrap();
                let back = ogeom::io::read_step(&text, T).unwrap().document;
                assert_eq!(back.view_volume(0).unwrap().width, width);
            }
            None => {
                let error = ogeom::io::write_step(&document, T).unwrap_err();
                assert!(matches!(error, OgeomError::Construction(_)), "{error:?}");
                assert!(
                    error.to_string().contains("view 'axial' has no volume"),
                    "{error}"
                );
            }
        }
    }
}
