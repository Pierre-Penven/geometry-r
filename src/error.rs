//! Crate-wide error type.

use thiserror::Error;

/// Errors returned by fallible operations of this crate.
///
/// The enum is `#[non_exhaustive]`: new variants may be added in minor
/// releases, so a `match` on it needs a wildcard arm.
#[derive(Debug, Error, Clone, PartialEq)]
#[non_exhaustive]
pub enum GeoError {
    /// A latitude outside `[-90, 90]` degrees, or a non-finite coordinate
    /// (also used for GeoJSON positions).
    #[error("invalid coordinate: {0}")]
    InvalidCoordinate(String),

    /// An argument outside its documented domain.
    #[error("invalid argument: {0}")]
    InvalidArgument(String),

    /// A polygon ring has fewer than three distinct vertices, or the rings
    /// do not form a valid polygon (e.g. a hole outside the exterior ring).
    #[error("degenerate polygon: {0}")]
    DegeneratePolygon(String),

    /// An iterative algorithm did not converge (e.g. Vincenty for nearly
    /// antipodal points).
    #[error("algorithm did not converge: {0}")]
    NoConvergence(&'static str),

    /// A ray (line of sight, beam edge, boresight) does not intersect the
    /// Earth.
    #[error("ray does not intersect the earth")]
    NoIntersection,

    /// The GeoJSON input is malformed or uses an unsupported geometry type.
    #[error("geojson: {0}")]
    GeoJson(String),
}

/// Convenience alias for `Result<T, GeoError>`.
pub type Result<T> = std::result::Result<T, GeoError>;
