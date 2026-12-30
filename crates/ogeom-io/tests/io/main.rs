//! The integration tests of `ogeom-io`, in one test program so the
//! crate links once.

mod brep_cone_trims;
mod brep_construction;
mod dxf;
mod export_windows;
mod hostile_input;
mod iges_construction;
mod iges_free_colours;
mod iges_names;
mod iges_trimmed_decks;
mod native_periodic;
mod occurrence_colour;
mod placed_solids;
mod sheet_export;
mod step_annotation_units;
mod step_colour;
mod step_construction;
mod step_face_ids;
mod step_left_out;
mod step_measures;
mod step_operators;
mod step_pmi_reader;
mod step_pmi_writer;
mod step_units;
mod step_views;
mod threemf_document;
mod threemf_items;
mod tiny_parts;

/// The message of a refused read, the refusal being of the kind named.
trait Refusal {
    /// A refusal to build what the file states.
    fn construction(self) -> String;
    /// A refusal of a parameter outside what carries it.
    fn domain(self) -> String;
    /// A refusal of counts that do not agree.
    fn dimension(self) -> String;
}

impl Refusal for ogeom_core::OgeomError {
    fn construction(self) -> String {
        assert!(matches!(self, Self::Construction(_)), "{self:?}");
        self.to_string()
    }

    fn domain(self) -> String {
        assert!(matches!(self, Self::Domain(_)), "{self:?}");
        self.to_string()
    }

    fn dimension(self) -> String {
        assert!(matches!(self, Self::Dimension(_)), "{self:?}");
        self.to_string()
    }
}
