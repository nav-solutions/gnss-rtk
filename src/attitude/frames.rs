//! Local frames: ECEF to geodetic (WGS84), ECEF to North East Down.
use nalgebra::{Matrix3, Vector3};

/// WGS84 semi major axis (m)
const WGS84_A_M: f64 = 6_378_137.0;

/// WGS84 flattening
const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// Geodetic latitude and longitude (rad) of an ECEF position (m).
/// Iterative solution, sub millimeter after 5 iterations.
pub(crate) fn latitude_longitude_rad(ecef_m: &Vector3<f64>) -> (f64, f64) {
    let e2 = WGS84_F * (2.0 - WGS84_F);
    let p = (ecef_m[0].powi(2) + ecef_m[1].powi(2)).sqrt();
    let lon = ecef_m[1].atan2(ecef_m[0]);

    let mut lat = ecef_m[2].atan2(p * (1.0 - e2));

    for _ in 0..5 {
        let n = WGS84_A_M / (1.0 - e2 * lat.sin().powi(2)).sqrt();
        let h = p / lat.cos() - n;
        lat = ecef_m[2].atan2(p * (1.0 - e2 * n / (n + h)));
    }

    (lat, lon)
}

/// Rotation matrix from ECEF to the local North East Down frame:
/// `v_ned = R * v_ecef`.
pub(crate) fn ecef_to_ned(lat_rad: f64, lon_rad: f64) -> Matrix3<f64> {
    let (sl, cl) = lat_rad.sin_cos();
    let (so, co) = lon_rad.sin_cos();

    Matrix3::new(
        -sl * co,
        -sl * so,
        cl,
        -so,
        co,
        0.0,
        -cl * co,
        -cl * so,
        -sl,
    )
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn ned_axes() {
        // equator, Greenwich meridian: North = +Z, East = +Y, Down = -X
        let r = ecef_to_ned(0.0, 0.0);
        assert!((r * Vector3::new(0.0, 0.0, 1.0) - Vector3::new(1.0, 0.0, 0.0)).norm() < 1E-12);
        assert!((r * Vector3::new(0.0, 1.0, 0.0) - Vector3::new(0.0, 1.0, 0.0)).norm() < 1E-12);
        assert!((r * Vector3::new(1.0, 0.0, 0.0) - Vector3::new(0.0, 0.0, -1.0)).norm() < 1E-12);

        // orthonormal, direct
        let r = ecef_to_ned(0.9, 0.2);
        assert!((r * r.transpose() - Matrix3::identity()).norm() < 1E-12);
        assert!((r.determinant() - 1.0).abs() < 1E-12);
    }

    #[test]
    fn geodetic_latitude() {
        // ESBC00DNK
        let (lat, lon) =
            latitude_longitude_rad(&Vector3::new(3582105.291, 532589.731, 5232754.805));
        assert!((lat.to_degrees() - 55.4926).abs() < 1E-3);
        assert!((lon.to_degrees() - 8.4568).abs() < 1E-2);
    }
}
