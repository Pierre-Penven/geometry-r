# 0006. WGS-84 as the working ellipsoid for satellite geometry

Date: 2026-12-07
Status: Accepted

## Context

GEO-COORD-01 asks for WGS-84 and custom ellipsoids. Passing an `&Ellipsoid`
to every function would make each signature longer, while almost every user
works on WGS-84 (GPS, GeoJSON and satellite ephemerides all use it). Before
this record, some functions took an ellipsoid and others silently used
WGS-84, with no written rule saying which.

## Options considered

1. An `&Ellipsoid` parameter on every function that touches the Earth's
   shape.
2. WGS-84 everywhere, with no custom ellipsoids.
3. Custom ellipsoids in the low-level primitives, WGS-84 in the
   satellite-geometry conveniences built on top of them.

## Decision

Option 3.
- **Take an `&Ellipsoid`:** `geodetic_to_ecef`, `ecef_to_geodetic`,
  `LocalFrame::with_ellipsoid`, `Ellipsoid::ray_intersection`,
  `Ellipsoid::segment_blocked`, `SatelliteFrame::ground_intersection`,
  `vincenty_inverse`, `vincenty_direct`, `geodesic_distance`, and the batch
  conversions.
- **Use WGS-84:** `Geodetic::to_ecef` / `from_ecef`, `LocalFrame::new`,
  `look_angles`, `line_of_sight`, `SatelliteFrame::scan_to_ground`,
  `nadir_direction` (geodetic nadir), `sub_satellite_point`,
  `beam_footprint` and `coverage_contour`.
- Each WGS-84 function says so in its documentation, and the crate-level
  conventions state the rule.
- When a user needs one of these on another body, add a `*_with_ellipsoid`
  variant next to it rather than changing the existing signature.

## Consequences

- Short signatures for the common case.
- Users on another ellipsoid can still build every result from the
  primitives (for example `LocalFrame::with_ellipsoid` plus
  `LocalFrame::look_angles`).
- Spherical polygons are unaffected: they use unit vectors, and areas in m²
  use the authalic radius ([ADR 0001](0001-unit-vector-spherical-model.md)).
