//! Helpers shared by the integration tests: a deterministic pseudo-random
//! generator (no external RNG dependency) and random geometry built on it.

// Each test crate uses a different subset of the helpers.
#![allow(dead_code)]

use geometry_r::math::Vec3;
use geometry_r::polygon::{MultiPolygon, Orientation, Polygon};
use std::f64::consts::{PI, TAU};

/// Xorshift64 generator: deterministic for a given seed.
pub struct Rng(u64);

impl Rng {
    /// A generator seeded with `seed` (zero is replaced by a fixed constant).
    pub fn new(seed: u64) -> Self {
        Self(if seed == 0 { 0x9E37_79B9_7F4A_7C15 } else { seed })
    }

    /// Uniform in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Uniform in `[lo, hi)`.
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }

    /// Uniformly distributed unit vector on the sphere.
    pub fn unit_vector(&mut self) -> Vec3 {
        let z = self.range(-1.0, 1.0);
        let t = self.range(0.0, TAU);
        let r = (1.0 - z * z).sqrt();
        Vec3::new(r * t.cos(), r * t.sin(), z)
    }

    /// Unit vector within `max_angle_rad` of `center` (not uniform in area).
    pub fn unit_vector_near(&mut self, center: Vec3, max_angle_rad: f64) -> Vec3 {
        let angle = self.range(0.0, max_angle_rad);
        self.unit_vector_at(center, angle)
    }

    /// Unit vector exactly `angle_rad` from `center`, in a random direction.
    pub fn unit_vector_at(&mut self, center: Vec3, angle_rad: f64) -> Vec3 {
        let axis = center.cross(self.unit_vector()).normalize();
        center.rotate_about(axis, angle_rad)
    }

    /// A random star-shaped polygon around `center`: `n` vertices at random
    /// radii in `[0.5, 1] × radius_rad`, counter-clockwise.
    pub fn star_polygon(&mut self, center: Vec3, radius_rad: f64, n: usize) -> Polygon {
        let start = center.rotate_about(center.any_orthogonal(), 1.0);
        let ring = (0..n)
            .map(|i| {
                let around = start.rotate_about(center, TAU * i as f64 / n as f64);
                let axis = center.cross(around).normalize();
                center.rotate_about(axis, radius_rad * self.range(0.5, 1.0))
            })
            .collect();
        Polygon::from_unit_rings(vec![ring], Orientation::AsGiven).expect("star polygon is valid")
    }
}

/// `n` deterministic random unit vectors.
pub fn sample_points(n: usize, seed: u64) -> Vec<Vec3> {
    let mut rng = Rng::new(seed);
    (0..n).map(|_| rng.unit_vector()).collect()
}

/// A rotation about a random axis by a random angle, applied to every
/// vertex. Rotations preserve orientation, so the result is built `AsGiven`.
pub fn rotate_polygon(p: &Polygon, axis: Vec3, angle: f64) -> Polygon {
    let rings = p
        .rings()
        .iter()
        .map(|r| r.iter().map(|v| v.rotate_about(axis, angle)).collect())
        .collect();
    Polygon::from_unit_rings(rings, Orientation::AsGiven).expect("rotated polygon is valid")
}

/// Rotates every member of a multipolygon.
pub fn rotate_multi(mp: &MultiPolygon, axis: Vec3, angle: f64) -> MultiPolygon {
    MultiPolygon::new(mp.polygons.iter().map(|p| rotate_polygon(p, axis, angle)).collect())
}

/// Membership of every boolean result must agree with the operands on
/// random points (points within ~1e-9 rad of an edge are vanishingly rare).
pub fn check_membership(a: &MultiPolygon, b: &MultiPolygon, seed: u64) {
    let i = a.intersection(b);
    let u = a.union(b);
    let d = a.difference(b);
    let x = a.xor(b);
    for p in sample_points(400, seed) {
        let (ia, ib) = (a.contains(p), b.contains(p));
        assert_eq!(i.contains(p), ia && ib, "intersection at {p:?}");
        assert_eq!(u.contains(p), ia || ib, "union at {p:?}");
        assert_eq!(d.contains(p), ia && !ib, "difference at {p:?}");
        assert_eq!(x.contains(p), ia != ib, "xor at {p:?}");
    }
}

/// Area identities of the four boolean operations.
pub fn check_area_identities(a: &MultiPolygon, b: &MultiPolygon, tol: f64) {
    let i = a.intersection(b).area_sr();
    let u = a.union(b).area_sr();
    let d = a.difference(b).area_sr();
    let x = a.xor(b).area_sr();
    let (aa, bb) = (a.area_sr(), b.area_sr());
    assert!(
        (u - (aa + bb - i)).abs() <= tol,
        "|A∪B| = {u}, |A|+|B|-|A∩B| = {}",
        aa + bb - i
    );
    assert!((d - (aa - i)).abs() <= tol, "|A−B| = {d}, |A|-|A∩B| = {}", aa - i);
    assert!((x - (u - i)).abs() <= tol, "|A⊕B| = {x}, |A∪B|-|A∩B| = {}", u - i);
    assert!(
        i >= -tol && i <= aa.min(bb) + tol,
        "|A∩B| = {i} outside [0, min(|A|, |B|)]"
    );
    assert!(u <= 4.0 * PI + tol);
}
