//! Data exchange.
//!
//! The native format is what the test suite round-trips through. STEP is the
//! exchange format with external value, and reading it is mostly not parsing:
//! the Part 21 syntax is the small part, and the rest is the semantic mapping
//! onto this kernel's topology, unit and assembly-transform handling, and
//! surviving the spec-violating output real exporters write.
//!
//! # Two formats, two things
//!
//! [`native`] carries a whole document (topology, geometry, placements,
//! tolerances, provenance) and reads back as the same model, handles and all.
//! [`stl`] carries a triangle soup and loses everything else, which is the
//! format's nature rather than a shortcoming of the writer.
//!
//! The crate root re-exports STL's [`read`] and [`write()`] for the common case;
//! the native pair are reached as [`native::read`] and
//! [`native::write()`], because "write this shape" means something different for
//! each and a name that did not say which would be the wrong kind of convenience.

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

pub(crate) mod bodies;
pub mod brep;
pub mod cloud;
pub mod dxf;
pub mod iges;
pub(crate) mod image;
pub(crate) mod inflate;
pub(crate) mod inversion;
pub mod json;
pub mod mesh_formats;
mod mesh_read;
pub mod native;
mod obj;
pub(crate) mod pcurves;
mod ply;
pub mod step;
pub mod stl;
pub mod threemf;
mod threemf_document;
pub(crate) mod view_volume;
pub mod vrml;
pub(crate) mod windows;
pub(crate) mod xml;

pub use cloud::{PointCloud, Scalar, XyzColumn, read_pts, read_xyz, write_xyz};
pub use iges::{
    IgesExport, IgesImport, IgesOptions, IgesReport, read_iges, read_iges_file, write_iges,
    write_iges_reported, write_iges_with,
};
pub use mesh_formats::{
    ExportMesh, ImportedMesh, MeshColours, ObjImport, PlyImport, read_glb, read_gltf, read_obj,
    read_obj_file, read_obj_with_materials, read_ply, read_ply_bytes, write_glb, write_obj,
    write_ply, write_ply_binary,
};
pub use step::{StepImport, StepReport, UntrimmedFace, WarningSummary, read_step, write_step};
pub use stl::{Encoding, StlMesh, read, read_with_quantum, write};
pub use threemf::{
    ObjectRole, ObjectType, ThreeMfImport, ThreeMfLimits, ThreeMfObject, ThreeMfTexture,
    ThreeMfVolume, TileStyle, read_3mf, read_3mf_within, write_3mf, write_3mf_with_metadata,
};
pub use threemf_document::{
    ThreeMfDocumentExport, write_3mf_document, write_3mf_document_reported,
};
#[cfg(feature = "threemf-document")]
pub use threemf_document::{ThreeMfDocumentImport, read_3mf_document, read_3mf_document_within};
pub use vrml::read_vrml;
