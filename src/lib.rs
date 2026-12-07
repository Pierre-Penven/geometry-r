//! # geometry_r
//!
//! High-performance geodesy and spherical geometry on a round Earth.
//!
//! Every operation works across the antimeridian (±180°) and at the poles:
//! nothing assumes a flat lon/lat plane.
//!
//! ```
//! use geometry_r::prelude::*;
//!
//! let station = Geodetic::from_degrees(48.85, 2.35, 35.0)?;
//! let sat = geo_satellite_position(13.0_f64.to_radians());
//! let look = look_angles(&station, sat);
//! assert!(look.elevation_rad > 0.0);
//! # Ok::<(), GeoError>(())
//! ```
//!
//! ## Where to start
//!
//! | Task | Start with |
//! |---|---|
//! | Convert coordinates, local ENU frames | [`coords::Geodetic`], [`coords::LocalFrame`] |
//! | Distances, bearings, paths | [`geodesic`] (great circle, Vincenty, cross-track) |
//! | Ground station → satellite | [`look`] (look angles, horizon masks, GSO arc, polarization skew) |
//! | Satellite → ground | [`satellite::SatelliteFrame`], [`satellite::ScanAngles`] |
//! | Beam and coverage footprints | [`footprint::Beam`], [`footprint::beam_footprint`], [`footprint::coverage_contour`] |
//! | Polygon area, containment, booleans | [`polygon::Polygon`], [`polygon::MultiPolygon`] |
//! | GeoJSON in and out | [`geojson::parse_str`], [`geojson::to_geometry`] |
//! | Link budget geometry | [`link`] (path loss, delay, Doppler, PFD) |
//! | Sun outage and eclipse | [`sun`] |
//! | Many points at once | [`batch`] (`*_batch`, allocation-free `*_into`, `par::*`) |
//!
//! ## Conventions
//!
//! * **Units:** radians and metres everywhere. Degrees appear only in
//!   constructors (`from_degrees`), [`polygon::LonLat`] and GeoJSON. Field
//!   and function names carry their unit (`lat_rad`, `range_m`, `_db`).
//! * **Angles:** longitude in `(-π, π]`, latitude in `[-π/2, π/2]`, azimuth
//!   clockwise from north in `[0, 2π)`.
//! * **Positions:** ECEF in metres ([`coords::Ecef`] is an alias of
//!   [`math::Vec3`]). Spherical-geometry functions take unit vectors
//!   ([`coords::Geodetic::to_unit_vector`], [`polygon::lonlat_to_unit`]).
//! * **Earth model:** coordinate conversions accept any [`ellipsoid::Ellipsoid`];
//!   look angles, satellite frames and footprints use [`ellipsoid::WGS84`].
//!   Polygons are spherical (geodetic latitude treated as spherical, as in
//!   GeoJSON and S2); areas in m² use the authalic radius.
//! * **Polygons:** edges are great-circle minor arcs. Each ring bounds the
//!   region on its left seen from outside the sphere: exterior rings are
//!   counter-clockwise, holes clockwise.
//!
//! ## Errors, panics and threads
//!
//! * Fallible functions return [`error::Result`] with a [`error::GeoError`]
//!   variant that says what was wrong. Non-finite or out-of-range input is
//!   rejected, never turned into a panic.
//! * The library panics only if one of its own invariants breaks (a bug);
//!   the panic message names the invariant.
//! * There is no I/O, no global state and no interior mutability: every
//!   public type is `Send + Sync`, and every function is safe to call from
//!   any thread or async runtime.
//!
//! ## Feature flags
//!
//! | Feature | Default | Effect |
//! |---|---|---|
//! | `parallel` | off | `batch::par`: rayon versions of the batch functions |

pub mod batch;
pub mod coords;
pub mod ellipsoid;
pub mod error;
pub mod footprint;
pub mod geodesic;
pub mod geojson;
pub mod link;
pub mod look;
pub mod math;
pub mod polygon;
pub mod satellite;
pub mod sun;

// Compile and run the README examples as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

// Compile and run the technical design's code examples as doctests.
#[cfg(doctest)]
#[doc = include_str!("../docs/technical-design.md")]
struct TechnicalDesignDoctests;

/// Commonly used items, for `use geometry_r::prelude::*`.
pub mod prelude {
    pub use crate::coords::{Ecef, Geodetic, LocalFrame, LookAngles};
    pub use crate::ellipsoid::{Ellipsoid, WGS84};
    pub use crate::error::{GeoError, Result};
    pub use crate::footprint::{Beam, BeamShape, beam_footprint, coverage_contour};
    pub use crate::geodesic::{great_circle_distance, initial_bearing, vincenty_inverse};
    pub use crate::look::{is_visible, look_angles};
    pub use crate::math::{Mat3, Vec3};
    pub use crate::polygon::{Cap, LonLat, MultiPolygon, Orientation, Polygon};
    pub use crate::satellite::{SatelliteFrame, ScanAngles, geo_satellite_position};
}
