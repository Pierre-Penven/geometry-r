//! Robustness guarantees of the public API: bad input gives a typed error,
//! never a panic, a hang or an unbounded allocation; every public type can
//! cross threads.

use geometry_r::coords::{Ecef, Geodetic, LocalFrame, LookAngles};
use geometry_r::ellipsoid::Ellipsoid;
use geometry_r::error::GeoError;
use geometry_r::footprint::{Beam, BeamShape, coverage_contour};
use geometry_r::geodesic::{GeodesicInverse, vincenty_direct};
use geometry_r::geojson::{self, EdgeInterpretation, ReadOptions, WriteOptions};
use geometry_r::look::{GsoSeparation, HorizonMask};
use geometry_r::math::{Mat3, Vec3};
use geometry_r::polygon::antimeridian::LonLatBox;
use geometry_r::polygon::{BooleanOp, Cap, MultiPolygon, Orientation, Polygon};
use geometry_r::satellite::{NadirReference, SatelliteFrame, ScanAngles};
use geometry_r::sun::{EclipseState, sun_outage_windows};

const NON_FINITE: [f64; 3] = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

fn is_invalid_argument<T: std::fmt::Debug>(r: Result<T, GeoError>) -> bool {
    matches!(r, Err(GeoError::InvalidArgument(_)))
}

fn is_invalid_coordinate<T: std::fmt::Debug>(r: Result<T, GeoError>) -> bool {
    matches!(r, Err(GeoError::InvalidCoordinate(_)))
}

#[test]
fn public_types_are_send_and_sync() {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<Vec3>();
    assert_send_sync::<Mat3>();
    assert_send_sync::<Ellipsoid>();
    assert_send_sync::<Geodetic>();
    assert_send_sync::<LocalFrame>();
    assert_send_sync::<LookAngles>();
    assert_send_sync::<GeoError>();
    assert_send_sync::<GeodesicInverse>();
    assert_send_sync::<HorizonMask>();
    assert_send_sync::<GsoSeparation>();
    assert_send_sync::<SatelliteFrame>();
    assert_send_sync::<ScanAngles>();
    assert_send_sync::<NadirReference>();
    assert_send_sync::<Beam>();
    assert_send_sync::<BeamShape>();
    assert_send_sync::<Cap>();
    assert_send_sync::<Polygon>();
    assert_send_sync::<MultiPolygon>();
    assert_send_sync::<Orientation>();
    assert_send_sync::<BooleanOp>();
    assert_send_sync::<LonLatBox>();
    assert_send_sync::<EclipseState>();
    assert_send_sync::<ReadOptions>();
    assert_send_sync::<WriteOptions>();
    assert_send_sync::<EdgeInterpretation>();
}

#[test]
fn coordinate_constructors_reject_non_finite_values() {
    for x in NON_FINITE {
        assert!(is_invalid_coordinate(Geodetic::from_degrees(x, 0.0, 0.0)));
        assert!(is_invalid_coordinate(Geodetic::from_degrees(0.0, x, 0.0)));
        assert!(is_invalid_coordinate(Geodetic::from_radians(0.0, 0.0, x)));
    }
}

#[test]
fn polygon_constructors_reject_non_finite_values() {
    for x in NON_FINITE {
        let ring = vec![[0.0, 0.0], [1.0, 0.0], [x, 1.0]];
        assert!(is_invalid_coordinate(Polygon::from_lonlat(&[ring])));
        let unit_ring = vec![Vec3::X, Vec3::Y, Vec3::new(x, 0.0, 1.0)];
        assert!(is_invalid_coordinate(Polygon::from_unit_rings(
            vec![unit_ring],
            Orientation::AsGiven
        )));
        assert!(is_invalid_argument(Polygon::circle(Vec3::new(x, 0.0, 1.0), 0.1, 8)));
        assert!(is_invalid_argument(Polygon::circle(Vec3::Z, x, 8)));
        assert!(is_invalid_argument(Cap::new(Vec3::new(0.0, x, 1.0), 0.1)));
        assert!(is_invalid_argument(Cap::new(Vec3::Z, x)));
    }
}

#[test]
fn satellite_geometry_rejects_non_finite_values() {
    for x in NON_FINITE {
        let bad = Vec3::new(x, 0.0, 0.0);
        assert!(is_invalid_argument(SatelliteFrame::from_axes(bad, Vec3::X, Vec3::Z)));
        assert!(is_invalid_argument(SatelliteFrame::lvlh(
            bad,
            Vec3::Y,
            NadirReference::Geocentric
        )));
        assert!(is_invalid_argument(SatelliteFrame::geo_nadir(
            bad,
            NadirReference::Geodetic
        )));
        assert!(is_invalid_argument(coverage_contour(bad, 0.1, 16)));
        assert!(is_invalid_argument(coverage_contour(Vec3::X * 4e7, x, 16)));
        assert!(is_invalid_argument(Beam::new(
            bad,
            &BeamShape::Circular { half_angle_rad: 0.1 }
        )));
        assert!(is_invalid_argument(Beam::new(
            Vec3::Z,
            &BeamShape::Circular { half_angle_rad: x }
        )));
        assert!(is_invalid_argument(ScanAngles::from_uv(x, 0.0)));
        assert!(is_invalid_argument(ScanAngles::from_tilts(0.0, x)));
    }
}

#[test]
fn measurement_helpers_reject_non_finite_values() {
    let start = Geodetic::from_degrees(10.0, 20.0, 0.0).unwrap();
    let station: Ecef = start.to_ecef();
    for x in NON_FINITE {
        assert!(is_invalid_argument(HorizonMask::new(&[(x, 0.0)])));
        assert!(is_invalid_argument(HorizonMask::new(&[(0.0, x)])));
        assert!(is_invalid_argument(vincenty_direct(
            &geometry_r::ellipsoid::WGS84,
            &start,
            x,
            1.0
        )));
        let sat = Vec3::X * 4.2e7;
        assert!(is_invalid_argument(sun_outage_windows(
            station,
            |_| sat,
            0.0,
            x,
            60.0,
            0.01
        )));
        assert!(is_invalid_argument(sun_outage_windows(
            station,
            |_| sat,
            x,
            0.0,
            60.0,
            0.01
        )));
        assert!(is_invalid_argument(sun_outage_windows(
            station,
            |_| sat,
            0.0,
            600.0,
            x,
            0.01
        )));
    }
}

#[test]
fn polygon_densify_rejects_unbounded_vertex_counts() {
    let p = Polygon::circle(Vec3::Z, 0.1, 8).unwrap();
    for step in [f64::NAN, 0.0, -1.0, 1e-300, f64::MIN_POSITIVE] {
        assert!(is_invalid_argument(p.densify(step)), "{step}");
    }
    // The GeoJSON writer raises tiny steps to the minimum instead of failing.
    let json = geojson::to_geometry(
        &MultiPolygon::from(Polygon::circle(Vec3::Z, 1e-7, 4).unwrap()),
        &WriteOptions {
            densify_deg: Some(f64::MIN_POSITIVE),
        },
    );
    assert_eq!(json["type"], "Polygon");
}

const VALID_DOCUMENTS: [&str; 3] = [
    r#"{"type":"Polygon","coordinates":[[[170,-10],[-170,-10],[-170,10],[170,10],[170,-10]],[[175,-1],[175,1],[-175,1],[-175,-1],[175,-1]]]}"#,
    r#"{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"a":1},"geometry":{"type":"MultiPolygon","coordinates":[[[[0,80],[120,80],[-120,80],[0,80]]]]}}]}"#,
    r#"{"type":"GeometryCollection","geometries":[{"type":"Polygon","coordinates":[[[-180,80],[180,80],[180,90],[-180,90],[-180,80]]]}]}"#,
];

/// Parses `doc` with both edge interpretations and writes back whatever
/// parses. Results are ignored on purpose: the property is "no panic".
fn parse_both_ways(doc: &str) {
    let great_circle = ReadOptions {
        edges: EdgeInterpretation::GreatCircle,
        dissolve: true,
    };
    for opts in [ReadOptions::default(), great_circle] {
        if let Ok(mp) = geojson::parse_str(doc, &opts) {
            let _ = geojson::to_string(&mp, &WriteOptions::default());
        }
    }
}

#[test]
fn geojson_parser_accepts_the_valid_documents() {
    for doc in VALID_DOCUMENTS {
        assert!(geojson::parse_str(doc, &ReadOptions::default()).is_ok(), "{doc}");
    }
}

#[test]
fn geojson_parser_survives_every_truncation() {
    for doc in VALID_DOCUMENTS {
        for end in 0..doc.len() {
            parse_both_ways(&doc[..end]);
        }
    }
}

#[test]
fn geojson_parser_survives_extreme_numbers() {
    let extremes = [
        "1e308",
        "-1e308",
        "1e-320",
        "-0",
        "360",
        "-540",
        "90",
        "-90",
        "90.0000001",
        "1e300",
    ];
    for doc in VALID_DOCUMENTS {
        // Replace each number in turn with each extreme value.
        let numbers: Vec<(usize, usize)> = number_spans(doc);
        for &(start, end) in &numbers {
            for value in extremes {
                let mutated = format!("{}{}{}", &doc[..start], value, &doc[end..]);
                parse_both_ways(&mutated);
            }
        }
    }
}

#[test]
fn geojson_parser_rejects_absurd_latitude_without_allocating() {
    let doc = r#"{"type":"Polygon","coordinates":[[[0,0],[1,1e300],[1,0],[0,0]]]}"#;
    assert!(is_invalid_coordinate(geojson::parse_str(doc, &ReadOptions::default())));
}

#[test]
fn geojson_parser_rejects_deep_nesting_without_overflowing_the_stack() {
    let depth = 10_000;
    let doc = format!(
        "{}{}",
        r#"{"type":"GeometryCollection","geometries":["#.repeat(depth),
        "]}".repeat(depth)
    );
    assert!(matches!(
        geojson::parse_str(&doc, &ReadOptions::default()),
        Err(GeoError::GeoJson(_))
    ));
}

/// Byte ranges of the JSON numbers in `doc`.
fn number_spans(doc: &str) -> Vec<(usize, usize)> {
    let bytes = doc.as_bytes();
    let mut spans = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let starts_number =
            bytes[i].is_ascii_digit() || (bytes[i] == b'-' && bytes.get(i + 1).is_some_and(u8::is_ascii_digit));
        if starts_number && !bytes[i.saturating_sub(1)].is_ascii_alphanumeric() {
            let start = i;
            i += 1;
            while i < bytes.len() && (bytes[i].is_ascii_digit() || matches!(bytes[i], b'.' | b'e' | b'E' | b'-' | b'+'))
            {
                i += 1;
            }
            spans.push((start, i));
        } else {
            i += 1;
        }
    }
    spans
}
