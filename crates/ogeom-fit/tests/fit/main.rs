//! The integration tests of `ogeom-fit`, in one test program so the
//! crate links once.

#[path = "../support/cpu_time.rs"]
#[allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
mod cpu_time;
mod fit_grow;
mod fit_grow_smooth;
mod fit_segments_2d;
mod orient;
mod primitive_fits;
mod register;
mod rest;
mod zone_fits;
