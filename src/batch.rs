//! Batch APIs: one call for many points, reusing precomputed frames.
//!
//! * `*_batch` functions (and [`points_in_beam`]) return a new `Vec`.
//! * `*_into` functions write into a caller-provided buffer of the same
//!   length and never allocate, so a buffer can be reused across epochs.
//! * With the `parallel` feature, `par` holds rayon versions of the
//!   `*_batch` functions.
//!
//! ```
//! use geometry_r::batch::look_angles_into;
//! use geometry_r::prelude::*;
//!
//! let frame = LocalFrame::new(&Geodetic::from_degrees(45.0, 0.0, 0.0)?);
//! let sats: Vec<Ecef> = (0..4).map(|i| geo_satellite_position(f64::from(i) * 0.1)).collect();
//! let mut out = vec![LookAngles { azimuth_rad: 0.0, elevation_rad: 0.0, range_m: 0.0 }; sats.len()];
//! look_angles_into(&frame, &sats, &mut out)?; // reuse `out` for the next epoch
//! assert!(out.iter().all(|l| l.elevation_rad > 0.0));
//! # Ok::<(), GeoError>(())
//! ```

use crate::coords::{Ecef, Geodetic, LocalFrame, LookAngles, ecef_to_geodetic, geodetic_to_ecef};
use crate::ellipsoid::Ellipsoid;
use crate::error::{GeoError, Result};
use crate::footprint::{Beam, BeamShape};
use crate::math::Vec3;
use crate::polygon::MultiPolygon;
use crate::satellite::{SatelliteFrame, ScanAngles};

/// Writes `f(input[i])` into `out[i]` after checking that the lengths match.
fn map_into<T: Copy, U>(input: &[T], out: &mut [U], f: impl Fn(T) -> U) -> Result<()> {
    if input.len() != out.len() {
        return Err(GeoError::InvalidArgument(format!(
            "output length {} != input length {}",
            out.len(),
            input.len()
        )));
    }
    for (o, &x) in out.iter_mut().zip(input) {
        *o = f(x);
    }
    Ok(())
}

/// Geodetic → ECEF for many points.
#[must_use]
pub fn geodetic_to_ecef_batch(ell: &Ellipsoid, points: &[Geodetic]) -> Vec<Ecef> {
    points.iter().map(|g| geodetic_to_ecef(ell, g)).collect()
}

/// Geodetic → ECEF for many points, into a buffer.
///
/// # Errors
/// [`GeoError::InvalidArgument`] when the buffer length differs.
pub fn geodetic_to_ecef_into(ell: &Ellipsoid, points: &[Geodetic], out: &mut [Ecef]) -> Result<()> {
    map_into(points, out, |g| geodetic_to_ecef(ell, &g))
}

/// ECEF → geodetic for many points.
#[must_use]
pub fn ecef_to_geodetic_batch(ell: &Ellipsoid, points: &[Ecef]) -> Vec<Geodetic> {
    points.iter().map(|&p| ecef_to_geodetic(ell, p)).collect()
}

/// ECEF → geodetic for many points, into a buffer.
///
/// # Errors
/// [`GeoError::InvalidArgument`] when the buffer length differs.
pub fn ecef_to_geodetic_into(ell: &Ellipsoid, points: &[Ecef], out: &mut [Geodetic]) -> Result<()> {
    map_into(points, out, |p| ecef_to_geodetic(ell, p))
}

/// Look angles from one station to many targets.
#[must_use]
pub fn look_angles_batch(frame: &LocalFrame, targets: &[Ecef]) -> Vec<LookAngles> {
    targets.iter().map(|&t| frame.look_angles(t)).collect()
}

/// Look angles from one station to many targets, into a buffer.
///
/// # Errors
/// [`GeoError::InvalidArgument`] when the buffer length differs.
pub fn look_angles_into(frame: &LocalFrame, targets: &[Ecef], out: &mut [LookAngles]) -> Result<()> {
    map_into(targets, out, |t| frame.look_angles(t))
}

/// Scan angles of many targets from one platform (`None` for a target at
/// the platform position).
#[must_use]
pub fn scan_angles_batch(frame: &SatelliteFrame, targets: &[Ecef]) -> Vec<Option<ScanAngles>> {
    targets.iter().map(|&t| frame.scan_angles(t).ok()).collect()
}

/// Scan angles of many targets from one platform, into a buffer (`None`
/// for a target at the platform position).
///
/// # Errors
/// [`GeoError::InvalidArgument`] when the buffer length differs.
pub fn scan_angles_into(frame: &SatelliteFrame, targets: &[Ecef], out: &mut [Option<ScanAngles>]) -> Result<()> {
    map_into(targets, out, |t| frame.scan_angles(t).ok())
}

/// Analytic point-in-beam test for many targets.
///
/// # Errors
/// [`GeoError::InvalidArgument`] for an invalid beam.
pub fn points_in_beam(
    frame: &SatelliteFrame,
    boresight_body: Vec3,
    shape: &BeamShape,
    targets: &[Ecef],
) -> Result<Vec<bool>> {
    let beam = Beam::new(boresight_body, shape)?;
    Ok(targets.iter().map(|&t| beam.contains(frame, t)).collect())
}

/// Analytic point-in-beam test for many targets, into a buffer.
///
/// # Errors
/// [`GeoError::InvalidArgument`] when the buffer length differs.
pub fn points_in_beam_into(frame: &SatelliteFrame, beam: &Beam, targets: &[Ecef], out: &mut [bool]) -> Result<()> {
    map_into(targets, out, |t| beam.contains(frame, t))
}

/// Point-in-multipolygon for many unit vectors.
#[must_use]
pub fn contains_batch(mp: &MultiPolygon, points: &[Vec3]) -> Vec<bool> {
    points.iter().map(|&p| mp.contains(p)).collect()
}

/// Point-in-multipolygon for many unit vectors, into a buffer.
///
/// # Errors
/// [`GeoError::InvalidArgument`] when the buffer length differs.
pub fn contains_into(mp: &MultiPolygon, points: &[Vec3], out: &mut [bool]) -> Result<()> {
    map_into(points, out, |p| mp.contains(p))
}

/// Parallel versions (feature `parallel`).
#[cfg(feature = "parallel")]
pub mod par {
    use super::*;
    use rayon::prelude::*;

    /// Parallel [`super::look_angles_batch`].
    #[must_use]
    pub fn look_angles_batch(frame: &LocalFrame, targets: &[Ecef]) -> Vec<LookAngles> {
        targets.par_iter().map(|&t| frame.look_angles(t)).collect()
    }

    /// Parallel [`super::geodetic_to_ecef_batch`].
    #[must_use]
    pub fn geodetic_to_ecef_batch(ell: &Ellipsoid, points: &[Geodetic]) -> Vec<Ecef> {
        points.par_iter().map(|g| geodetic_to_ecef(ell, g)).collect()
    }

    /// Parallel [`super::ecef_to_geodetic_batch`].
    #[must_use]
    pub fn ecef_to_geodetic_batch(ell: &Ellipsoid, points: &[Ecef]) -> Vec<Geodetic> {
        points.par_iter().map(|&p| ecef_to_geodetic(ell, p)).collect()
    }

    /// Parallel [`super::contains_batch`].
    #[must_use]
    pub fn contains_batch(mp: &MultiPolygon, points: &[Vec3]) -> Vec<bool> {
        points.par_iter().map(|&p| mp.contains(p)).collect()
    }

    /// Parallel [`super::points_in_beam`].
    ///
    /// # Errors
    /// [`GeoError::InvalidArgument`] for an invalid beam.
    pub fn points_in_beam(
        frame: &SatelliteFrame,
        boresight_body: Vec3,
        shape: &BeamShape,
        targets: &[Ecef],
    ) -> Result<Vec<bool>> {
        let beam = Beam::new(boresight_body, shape)?;
        Ok(targets.par_iter().map(|&t| beam.contains(frame, t)).collect())
    }

    /// Parallel [`super::scan_angles_batch`].
    #[must_use]
    pub fn scan_angles_batch(frame: &SatelliteFrame, targets: &[Ecef]) -> Vec<Option<ScanAngles>> {
        targets.par_iter().map(|&t| frame.scan_angles(t).ok()).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ellipsoid::WGS84;
    use crate::polygon::{Polygon, lonlat_to_unit};
    use crate::satellite::{NadirReference, geo_satellite_position};

    fn pts() -> Vec<Geodetic> {
        (0..50)
            .map(|i| Geodetic::from_degrees(-60.0 + 2.4 * f64::from(i), -170.0 + 7.0 * f64::from(i), 0.0).unwrap())
            .collect()
    }

    #[test]
    fn batch_conversions_round_trip() {
        let g = pts();
        let e = geodetic_to_ecef_batch(&WGS84, &g);
        let back = ecef_to_geodetic_batch(&WGS84, &e);
        for (a, b) in g.iter().zip(&back) {
            assert!((a.lat_rad - b.lat_rad).abs() < 1e-12);
        }
    }

    #[test]
    fn look_angles_into_fills_buffer_and_rejects_wrong_length() {
        let f = LocalFrame::new(&Geodetic::from_degrees(45.0, 0.0, 0.0).unwrap());
        let t = vec![geo_satellite_position(0.0); 3];
        let v = look_angles_batch(&f, &t);
        let mut buf = vec![v[0]; 3];
        look_angles_into(&f, &t, &mut buf).unwrap();
        assert_eq!(buf, v);
        let mut short = vec![v[0]; 2];
        assert!(matches!(
            look_angles_into(&f, &t, &mut short),
            Err(GeoError::InvalidArgument(_))
        ));
    }

    #[test]
    fn satellite_batches_handle_target_at_platform() {
        let f = SatelliteFrame::geo_nadir(geo_satellite_position(0.0), NadirReference::Geocentric).unwrap();
        let targets = geodetic_to_ecef_batch(&WGS84, &pts());
        let mut with_self = targets.clone();
        with_self.push(f.position);
        let s = scan_angles_batch(&f, &with_self);
        assert!(s[0].is_some());
        assert!(s.last().unwrap().is_none());
        let shape = BeamShape::Circular { half_angle_rad: 0.15 };
        let inb = points_in_beam(&f, Vec3::Z, &shape, &targets).unwrap();
        assert_eq!(inb.len(), targets.len());
        let bad = BeamShape::Circular { half_angle_rad: 0.0 };
        assert!(matches!(
            points_in_beam(&f, Vec3::Z, &bad, &targets),
            Err(GeoError::InvalidArgument(_))
        ));
    }

    #[test]
    fn contains_batch_matches_single_point_tests() {
        let mp: MultiPolygon = Polygon::circle(Vec3::Z, 0.5, 64).unwrap().into();
        let r = contains_batch(&mp, &[lonlat_to_unit([0.0, 89.0]), lonlat_to_unit([0.0, 0.0])]);
        assert_eq!(r, vec![true, false]);
    }

    #[test]
    fn into_variants_match_allocating_variants() {
        let g = pts();
        let e = geodetic_to_ecef_batch(&WGS84, &g);
        let mut ecef = vec![Vec3::ZERO; g.len()];
        geodetic_to_ecef_into(&WGS84, &g, &mut ecef).unwrap();
        assert_eq!(ecef, e);
        let mut geo = g.clone();
        ecef_to_geodetic_into(&WGS84, &e, &mut geo).unwrap();
        assert_eq!(geo, ecef_to_geodetic_batch(&WGS84, &e));
        let f = SatelliteFrame::geo_nadir(geo_satellite_position(0.0), NadirReference::Geocentric).unwrap();
        let mut scans = vec![None; e.len()];
        scan_angles_into(&f, &e, &mut scans).unwrap();
        assert_eq!(scans, scan_angles_batch(&f, &e));
        let shape = BeamShape::Circular { half_angle_rad: 0.15 };
        let beam = Beam::new(Vec3::Z, &shape).unwrap();
        let mut inside = vec![false; e.len()];
        points_in_beam_into(&f, &beam, &e, &mut inside).unwrap();
        assert_eq!(inside, points_in_beam(&f, Vec3::Z, &shape, &e).unwrap());
        assert!(inside.iter().any(|&b| b) && inside.iter().any(|&b| !b));
        let mp: MultiPolygon = Polygon::circle(Vec3::Z, 0.5, 64).unwrap().into();
        let u: Vec<Vec3> = g.iter().map(Geodetic::to_unit_vector).collect();
        let mut member = vec![false; u.len()];
        contains_into(&mp, &u, &mut member).unwrap();
        assert_eq!(member, contains_batch(&mp, &u));
    }

    #[test]
    fn into_variants_reject_buffer_of_wrong_length() {
        let g = pts();
        let e = geodetic_to_ecef_batch(&WGS84, &g);
        let f = SatelliteFrame::geo_nadir(geo_satellite_position(0.0), NadirReference::Geocentric).unwrap();
        let beam = Beam::new(Vec3::Z, &BeamShape::Circular { half_angle_rad: 0.1 }).unwrap();
        let mp: MultiPolygon = Polygon::circle(Vec3::Z, 0.5, 64).unwrap().into();
        let invalid = |r: Result<()>| matches!(r, Err(GeoError::InvalidArgument(_)));
        assert!(invalid(geodetic_to_ecef_into(&WGS84, &g, &mut [])));
        assert!(invalid(ecef_to_geodetic_into(&WGS84, &e, &mut g.clone()[1..])));
        assert!(invalid(scan_angles_into(&f, &e, &mut [None])));
        assert!(invalid(points_in_beam_into(&f, &beam, &e, &mut [false; 3])));
        assert!(invalid(contains_into(&mp, &[Vec3::Z], &mut [])));
    }

    #[test]
    fn into_variants_accept_empty_input() {
        let f = LocalFrame::new(&Geodetic::from_degrees(0.0, 0.0, 0.0).unwrap());
        assert!(look_angles_into(&f, &[], &mut []).is_ok());
    }

    #[cfg(feature = "parallel")]
    #[test]
    fn parallel_matches_serial() {
        let g = pts();
        let e = geodetic_to_ecef_batch(&WGS84, &g);
        assert_eq!(par::geodetic_to_ecef_batch(&WGS84, &g), e);
        assert_eq!(
            par::ecef_to_geodetic_batch(&WGS84, &e),
            ecef_to_geodetic_batch(&WGS84, &e)
        );
        let f = LocalFrame::new(&g[0]);
        assert_eq!(par::look_angles_batch(&f, &e), look_angles_batch(&f, &e));
        let mp: MultiPolygon = Polygon::circle(Vec3::Z, 0.5, 64).unwrap().into();
        let u: Vec<Vec3> = g.iter().map(Geodetic::to_unit_vector).collect();
        assert_eq!(par::contains_batch(&mp, &u), contains_batch(&mp, &u));
        let sf = SatelliteFrame::geo_nadir(geo_satellite_position(0.0), NadirReference::Geocentric).unwrap();
        assert_eq!(par::scan_angles_batch(&sf, &e), scan_angles_batch(&sf, &e));
        let bad = BeamShape::Circular { half_angle_rad: -1.0 };
        assert!(matches!(
            par::points_in_beam(&sf, Vec3::Z, &bad, &e),
            Err(GeoError::InvalidArgument(_))
        ));
        let shape = BeamShape::Circular { half_angle_rad: 0.1 };
        assert_eq!(
            par::points_in_beam(&sf, Vec3::Z, &shape, &e).unwrap(),
            points_in_beam(&sf, Vec3::Z, &shape, &e).unwrap()
        );
    }
}
