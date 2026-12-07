//! Property-style checks on deterministic random inputs: invariance under
//! rotation (no flat-plane assumption anywhere), boolean identities and
//! membership, and round trips (geodetic ↔ ECEF, scan ↔ ground, GeoJSON).

mod common;

use common::{Rng, check_area_identities, check_membership, rotate_multi};
use geometry_r::coords::{Geodetic, ecef_to_geodetic, geodetic_to_ecef};
use geometry_r::ellipsoid::WGS84;
use geometry_r::geodesic::{distance_to_segment, unit_vector_to_geodetic};
use geometry_r::geojson::{self, EdgeInterpretation, ReadOptions, WriteOptions};
use geometry_r::math::{Vec3, wrap_pi};
use geometry_r::polygon::{MultiPolygon, Orientation, Polygon};
use geometry_r::satellite::{NadirReference, SatelliteFrame, geo_satellite_position};

/// A pair of overlapping random star polygons anywhere on the sphere.
/// `large` pairs (radii 60°–85°, centres far apart) usually span more than
/// one gnomonic chart and go through the cube-face path.
fn overlapping_pair(rng: &mut Rng, large: bool) -> (MultiPolygon, MultiPolygon) {
    let (min_radius, max_radius, min_sep) = if large { (60f64, 85f64, 0.5) } else { (2.0, 40.0, 0.0) };
    let ra = rng.range(min_radius, max_radius).to_radians();
    let rb = rng.range(min_radius, max_radius).to_radians();
    let ca = rng.unit_vector();
    let separation = rng.range(min_sep, 0.8) * (ra + rb);
    let cb = rng.unit_vector_at(ca, separation);
    let a = rng.star_polygon(ca, ra, 24);
    let b = rng.star_polygon(cb, rb, 24);
    (a.into(), b.into())
}

/// True when two exterior vertices are more than 170° apart: no 85° cap can
/// hold both operands, so the boolean must take the cube-face path.
fn needs_cube_faces(a: &MultiPolygon, b: &MultiPolygon) -> bool {
    let vertices: Vec<Vec3> = [a, b]
        .iter()
        .flat_map(|m| m.polygons.iter().flat_map(|p| p.exterior().iter().copied()))
        .collect();
    vertices
        .iter()
        .any(|v| vertices.iter().any(|w| v.angle_to(*w) > 170f64.to_radians()))
}

/// Area tolerance: planar snapping in the overlay is relative to the extent.
fn area_tol(a: &MultiPolygon, b: &MultiPolygon) -> f64 {
    1e-6 * (a.area_sr() + b.area_sr()) + 1e-10
}

#[test]
fn boolean_areas_are_invariant_under_rotation() {
    let mut rng = Rng::new(42);
    for case in 0..24 {
        let (a, b) = overlapping_pair(&mut rng, case % 3 == 0);
        let axis = rng.unit_vector();
        let angle = rng.range(0.1, 3.0);
        let (ra, rb) = (rotate_multi(&a, axis, angle), rotate_multi(&b, axis, angle));
        let tol = area_tol(&a, &b);
        for (name, before, after) in [
            ("intersection", a.intersection(&b), ra.intersection(&rb)),
            ("union", a.union(&b), ra.union(&rb)),
            ("difference", a.difference(&b), ra.difference(&rb)),
        ] {
            assert!(
                (before.area_sr() - after.area_sr()).abs() <= tol,
                "case {case}: {name} area {} before rotation, {} after",
                before.area_sr(),
                after.area_sr()
            );
        }
    }
}

#[test]
fn boolean_area_identities_hold_for_random_pairs() {
    let mut rng = Rng::new(7);
    let mut cube_cases = 0;
    for case in 0..30 {
        let (a, b) = overlapping_pair(&mut rng, case % 3 == 0);
        check_area_identities(&a, &b, area_tol(&a, &b));
        cube_cases += usize::from(needs_cube_faces(&a, &b));
    }
    assert!(cube_cases >= 5, "cube-face path exercised {cube_cases} times");
}

#[test]
fn boolean_membership_agrees_with_operands_for_random_pairs() {
    let mut rng = Rng::new(2024);
    for case in 0..12 {
        let (a, b) = overlapping_pair(&mut rng, case % 3 == 0);
        check_membership(&a, &b, 100 + case);
    }
}

#[test]
fn boolean_results_are_valid_polygon_input() {
    let mut rng = Rng::new(99);
    for case in 0..12 {
        let (a, b) = overlapping_pair(&mut rng, case % 3 == 0);
        for result in [a.intersection(&b), a.union(&b), a.difference(&b), a.xor(&b)] {
            for p in &result.polygons {
                let rebuilt = Polygon::from_unit_rings(p.rings().to_vec(), Orientation::AsGiven);
                assert!(rebuilt.is_ok(), "case {case}: {rebuilt:?}");
            }
        }
    }
}

#[test]
fn geodetic_ecef_round_trip_meets_accuracy_target() {
    // GEO-COORD-03: ≤ 1 mm and ≤ 1e-11 rad from −400 m to beyond GEO.
    let mut rng = Rng::new(3);
    let altitude_bands = [
        (-400.0, 0.0),
        (0.0, 10e3),
        (10e3, 2_000e3),
        (2_000e3, 40_000e3),
        (40_000e3, 400_000e3),
    ];
    for i in 0..5_000 {
        let (lo, hi) = altitude_bands[i % altitude_bands.len()];
        let g = Geodetic::from_degrees(rng.range(-90.0, 90.0), rng.range(-180.0, 180.0), rng.range(lo, hi)).unwrap();
        let back = ecef_to_geodetic(&WGS84, geodetic_to_ecef(&WGS84, &g));
        assert!((back.alt_m - g.alt_m).abs() <= 1e-3, "{g:?} → {back:?}");
        assert!((back.lat_rad - g.lat_rad).abs() <= 1e-11, "{g:?} → {back:?}");
        assert!(wrap_pi(back.lon_rad - g.lon_rad).abs() <= 1e-11, "{g:?} → {back:?}");
    }
}

/// Random target on the ground within `max_angle_rad` (central angle) of
/// the sub-satellite point.
fn ground_target_near(rng: &mut Rng, sat: Vec3, max_angle_rad: f64) -> Vec3 {
    let u = rng.unit_vector_near(sat.normalize(), max_angle_rad);
    let g = unit_vector_to_geodetic(u);
    Geodetic::from_radians(g.lat_rad, g.lon_rad, 0.0).unwrap().to_ecef()
}

fn assert_scan_round_trip(frame: &SatelliteFrame, target: Vec3) {
    let scan = frame.scan_angles(target).unwrap();
    let ground = frame.scan_to_ground(&scan).unwrap().to_ecef();
    assert!(
        ground.distance(target) < 1e-3,
        "target {target:?} came back as {ground:?}"
    );
}

#[test]
fn scan_angles_round_trip_through_the_ground_from_geo() {
    let mut rng = Rng::new(11);
    for _ in 0..40 {
        let sat = geo_satellite_position(rng.range(-3.2, 3.2));
        let frame = SatelliteFrame::geo_nadir(sat, NadirReference::Geocentric)
            .unwrap()
            .with_attitude(rng.range(-0.01, 0.01), rng.range(-0.01, 0.01), rng.range(-0.5, 0.5));
        for _ in 0..10 {
            // 70° central angle keeps every target well above the limb.
            assert_scan_round_trip(&frame, ground_target_near(&mut rng, sat, 70f64.to_radians()));
        }
    }
}

#[test]
fn scan_angles_round_trip_through_the_ground_from_leo() {
    let mut rng = Rng::new(12);
    for _ in 0..40 {
        let up = rng.unit_vector();
        let g = unit_vector_to_geodetic(up);
        let sat = Geodetic::from_radians(g.lat_rad, g.lon_rad, 550e3).unwrap().to_ecef();
        let velocity = up
            .any_orthogonal()
            .rotate_about(up, rng.range(0.0, std::f64::consts::TAU))
            * 7_600.0;
        let frame = SatelliteFrame::lvlh(sat, velocity, NadirReference::Geodetic).unwrap();
        for _ in 0..10 {
            assert_scan_round_trip(&frame, ground_target_near(&mut rng, sat, 15f64.to_radians()));
        }
    }
}

/// Angular distance (radians) from `p` to the nearest edge of `poly`.
fn distance_to_boundary(poly: &Polygon, p: Vec3) -> f64 {
    let gp = unit_vector_to_geodetic(p);
    poly.rings()
        .iter()
        .flat_map(|r| (0..r.len()).map(move |i| (r[i], r[(i + 1) % r.len()])))
        .map(|(a, b)| {
            let (ga, gb) = (unit_vector_to_geodetic(a), unit_vector_to_geodetic(b));
            distance_to_segment(&ga, &gb, &gp, 1.0).unwrap()
        })
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn geojson_round_trip_preserves_area_and_membership() {
    // GEO-JSON-05, on polygons anywhere, including across ±180° and over
    // the poles.
    let mut rng = Rng::new(5);
    let read = ReadOptions {
        edges: EdgeInterpretation::GreatCircle,
        dissolve: true,
    };
    for case in 0..24 {
        let center = if case % 4 == 0 {
            rng.unit_vector_near(Vec3::Z * if case % 8 == 0 { 1.0 } else { -1.0 }, 0.3)
        } else {
            rng.unit_vector()
        };
        let radius = rng.range(1f64.to_radians(), 60f64.to_radians());
        let poly = rng.star_polygon(center, radius, 20);
        let mp = MultiPolygon::from(poly.clone());
        let back = geojson::parse_value(&geojson::to_geometry(&mp, &WriteOptions::default()), &read).unwrap();
        assert!(
            (back.area_sr() - mp.area_sr()).abs() <= 1e-6 * mp.area_sr(),
            "case {case}: area {} became {}",
            mp.area_sr(),
            back.area_sr()
        );
        // Probe around the polygon, where membership changes.
        for _ in 0..200 {
            let probe = rng.unit_vector_near(center, 1.5 * radius);
            if back.contains(probe) != mp.contains(probe) {
                let d = distance_to_boundary(&poly, probe);
                assert!(
                    d < 1e-6,
                    "case {case}: membership differs {d} rad from the boundary at {probe:?}"
                );
            }
        }
    }
}
