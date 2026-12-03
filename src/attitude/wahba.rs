//! Attitude from baseline vectors (Wahba's problem).
//!
//! Each antenna `j` has a known position `b_j` in the body frame (lever arm with
//! respect to the master antenna) and a measured baseline `r_j` in the navigation
//! frame (NED), with covariance `Σ_j`:
//!
//! ```text
//! r_j = R(φ, θ, ψ) b_j + n_j,      n_j ~ N(0, Σ_j)
//! ```
//!
//! The attitude minimizes `Σ_j (r_j - R b_j)ᵀ Σ_j⁻¹ (r_j - R b_j)`:
//! 1. initial solution: SVD of the attitude profile matrix `B = Σ w_j r_j b_jᵀ`
//!    (Markley 1988), exact for isotropic weights (`R = U diag(1, 1, det U det V) Vᵀ`);
//! 2. Gauss-Newton refinement with the full baseline covariances, on the Euler angles
//!    (roll φ, pitch θ, yaw ψ: `R = Rz(ψ) Ry(θ) Rx(φ)`, body FRD to NED);
//! 3. covariance of the angles: `(Hᵀ W H)⁻¹`, `H = ∂(R b_j)/∂(φ, θ, ψ)`.
//!
//! A single baseline only observes two angles (yaw and pitch): the rotation around
//! the baseline is invisible. Roll is then held at zero and not reported.
use nalgebra::{DMatrix, DVector, Matrix3, Rotation3, SVD, Vector3};

/// Baseline observation: body lever arm, measured NED vector, NED covariance
#[derive(Debug, Clone, Copy)]
pub(crate) struct BaselineObservation {
    pub body_m: Vector3<f64>,
    pub ned_m: Vector3<f64>,
    pub covariance_m2: Matrix3<f64>,
}

/// Attitude estimate
#[derive(Debug, Clone, Copy)]
pub(crate) struct WahbaSolution {
    /// (roll, pitch, yaw) rad
    pub euler_rad: Vector3<f64>,
    /// covariance of (roll, pitch, yaw), rad². Roll row / column are NaN when
    /// roll is not observable (single baseline).
    pub covariance_rad2: Matrix3<f64>,
    /// roll is observable (at least two non collinear baselines)
    pub full: bool,
    /// weighted sum of squared residuals
    pub chi2: f64,
}

/// Minimal sine of the angle between two baselines to consider them non collinear
const MIN_NON_COLLINEARITY: f64 = 0.1;

fn rotation(euler: &Vector3<f64>) -> Matrix3<f64> {
    *Rotation3::from_euler_angles(euler[0], euler[1], euler[2]).matrix()
}

/// True when the body vectors span (at least) a plane
pub(crate) fn spans_plane(bodies: &[Vector3<f64>]) -> bool {
    bodies.iter().enumerate().any(|(i, a)| {
        bodies.iter().skip(i + 1).any(|b| {
            let (na, nb) = (a.norm(), b.norm());
            na > 0.0 && nb > 0.0 && a.cross(b).norm() / (na * nb) > MIN_NON_COLLINEARITY
        })
    })
}

/// SVD solution of Wahba's problem (isotropic weights)
fn svd_rotation(obs: &[BaselineObservation]) -> Option<Matrix3<f64>> {
    let mut b = Matrix3::<f64>::zeros();

    for o in obs.iter() {
        let w = 1.0 / o.covariance_m2.trace().max(1E-12);
        b += w * o.ned_m * o.body_m.transpose();
    }

    let svd = SVD::new(b, true, true);
    let (u, v_t) = (svd.u?, svd.v_t?);
    let d = (u.determinant() * v_t.determinant()).signum();

    Some(u * Matrix3::from_diagonal(&Vector3::new(1.0, 1.0, d)) * v_t)
}

/// Yaw and pitch of a single baseline (roll = 0)
fn single_baseline_euler(o: &BaselineObservation) -> Vector3<f64> {
    let (b, r) = (o.body_m, o.ned_m);

    let yaw_ned = r[1].atan2(r[0]);
    let yaw_body = b[1].atan2(b[0]);
    let pitch_ned = (-r[2]).atan2((r[0].powi(2) + r[1].powi(2)).sqrt());
    let pitch_body = (-b[2]).atan2((b[0].powi(2) + b[1].powi(2)).sqrt());

    Vector3::new(0.0, pitch_ned - pitch_body, yaw_ned - yaw_body)
}

/// Solves the attitude. Returns None without any usable baseline.
pub(crate) fn solve(obs: &[BaselineObservation]) -> Option<WahbaSolution> {
    if obs.is_empty() {
        return None;
    }

    let bodies = obs.iter().map(|o| o.body_m).collect::<Vec<_>>();
    let full = spans_plane(&bodies);

    let mut euler = if full {
        let r = svd_rotation(obs)?;
        let (roll, pitch, yaw) = Rotation3::from_matrix_unchecked(r).euler_angles();
        Vector3::new(roll, pitch, yaw)
    } else {
        single_baseline_euler(&obs[0])
    };

    // estimated angles: (roll, pitch, yaw) or (pitch, yaw)
    let params = if full { vec![0, 1, 2] } else { vec![1, 2] };
    let n = params.len();
    let m = 3 * obs.len();

    let mut w = DMatrix::<f64>::zeros(m, m);
    for (j, o) in obs.iter().enumerate() {
        let w_j = o.covariance_m2.try_inverse()?;
        w.view_mut((3 * j, 3 * j), (3, 3)).copy_from(&w_j);
    }

    let mut normal = DMatrix::<f64>::zeros(n, n);
    let mut chi2 = 0.0;

    for _ in 0..10 {
        let mut h = DMatrix::<f64>::zeros(m, n);
        let mut z = DVector::<f64>::zeros(m);

        let r0 = rotation(&euler);

        for (j, o) in obs.iter().enumerate() {
            let predicted = r0 * o.body_m;
            z.rows_mut(3 * j, 3).copy_from(&(o.ned_m - predicted));

            // central differences: H = ∂(R b)/∂angle
            for (col, &p) in params.iter().enumerate() {
                let step = 1.0E-7;
                let mut plus = euler;
                let mut minus = euler;
                plus[p] += step;
                minus[p] -= step;

                let d = (rotation(&plus) * o.body_m - rotation(&minus) * o.body_m) / (2.0 * step);
                h.view_mut((3 * j, col), (3, 1)).copy_from(&d);
            }
        }

        normal = h.transpose() * &w * &h;
        let rhs = h.transpose() * &w * &z;

        let dx = normal.clone().try_inverse()? * rhs;

        for (col, &p) in params.iter().enumerate() {
            euler[p] += dx[col];
        }

        chi2 = (z.transpose() * &w * &z)[(0, 0)];

        if dx.norm() < 1.0E-12 {
            break;
        }
    }

    let p = normal.try_inverse()?;
    let mut covariance = Matrix3::from_element(f64::NAN);

    for (i, &pi) in params.iter().enumerate() {
        for (j, &pj) in params.iter().enumerate() {
            covariance[(pi, pj)] = p[(i, j)];
        }
    }

    // wrap angles
    let (roll, pitch, yaw) =
        Rotation3::from_euler_angles(euler[0], euler[1], euler[2]).euler_angles();

    Some(WahbaSolution {
        euler_rad: Vector3::new(roll, pitch, yaw),
        covariance_rad2: covariance,
        full,
        chi2,
    })
}

#[cfg(test)]
mod test {
    use super::*;

    fn observe(
        euler_deg: (f64, f64, f64),
        bodies: &[Vector3<f64>],
        sigma_m: f64,
    ) -> Vec<BaselineObservation> {
        let r = rotation(&Vector3::new(
            euler_deg.0.to_radians(),
            euler_deg.1.to_radians(),
            euler_deg.2.to_radians(),
        ));

        bodies
            .iter()
            .map(|b| BaselineObservation {
                body_m: *b,
                ned_m: r * b,
                covariance_m2: Matrix3::identity() * sigma_m.powi(2),
            })
            .collect()
    }

    fn square() -> Vec<Vector3<f64>> {
        vec![
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(1.0, 1.0, 0.0),
        ]
    }

    #[test]
    fn euler_convention() {
        // yaw 90°: the body forward axis points East
        let r = rotation(&Vector3::new(0.0, 0.0, 90.0_f64.to_radians()));
        assert!((r * Vector3::x() - Vector3::y()).norm() < 1E-12);

        // pitch 30° (nose up): the forward axis goes up (negative Down)
        let r = rotation(&Vector3::new(0.0, 30.0_f64.to_radians(), 0.0));
        assert!((r * Vector3::x())[2] < -0.49);

        // roll 30° (right wing down): the right axis goes down
        let r = rotation(&Vector3::new(30.0_f64.to_radians(), 0.0, 0.0));
        assert!((r * Vector3::y())[2] > 0.49);
    }

    #[test]
    fn noise_free_attitudes() {
        for euler in [
            (0.0, 0.0, 0.0),
            (10.0, -5.0, 45.0),
            (-30.0, 20.0, -170.0),
            (5.0, 60.0, 179.0),
            (-80.0, -10.0, 90.0),
        ] {
            let sol = solve(&observe(euler, &square(), 0.002)).unwrap();
            assert!(sol.full);

            let deg = sol.euler_rad.map(f64::to_degrees);
            for (estimated, expected) in [(deg[0], euler.0), (deg[1], euler.1), (deg[2], euler.2)] {
                let mut err = estimated - expected;
                err = (err + 180.0).rem_euclid(360.0) - 180.0;
                assert!(err.abs() < 1E-6, "{euler:?}: {deg:?}");
            }

            assert!(sol.chi2 < 1E-12);
        }
    }

    #[test]
    fn single_baseline_yaw_and_pitch() {
        let bodies = vec![Vector3::new(1.5, 0.0, 0.0)];
        let sol = solve(&observe((0.0, 12.0, -60.0), &bodies, 0.002)).unwrap();

        assert!(!sol.full);
        assert!(sol.covariance_rad2[(0, 0)].is_nan(), "roll not observable");
        assert!((sol.euler_rad[1].to_degrees() - 12.0).abs() < 1E-6);
        assert!((sol.euler_rad[2].to_degrees() + 60.0).abs() < 1E-6);
    }

    #[test]
    fn collinear_antennas() {
        let bodies = vec![Vector3::new(1.0, 0.0, 0.0), Vector3::new(2.0, 0.0, 0.0)];
        assert!(!spans_plane(&bodies));
        assert!(spans_plane(&square()));
    }

    #[test]
    fn covariance_scales_with_baseline_length() {
        // σ_angle ≈ σ_baseline / L
        let sigma = |scale: f64| {
            let bodies = square().iter().map(|b| b * scale).collect::<Vec<_>>();
            let sol = solve(&observe((3.0, 2.0, 30.0), &bodies, 0.003)).unwrap();
            sol.covariance_rad2[(2, 2)].sqrt()
        };

        let (short, long) = (sigma(0.5), sigma(2.0));
        assert!((short / long - 4.0).abs() < 1E-3, "{short} {long}");

        // 1 m square, 3 mm per axis: ~0.1° on the yaw
        assert!(sigma(1.0).to_degrees() < 0.2);
    }

    #[test]
    fn weights_follow_covariances() {
        // one very noisy (float) baseline among two accurate ones: ignored
        let mut obs = observe((0.0, 0.0, 20.0), &square(), 0.002);
        obs[2].ned_m += Vector3::new(0.5, -0.5, 0.2);
        obs[2].covariance_m2 = Matrix3::identity() * 1.0E2;

        let sol = solve(&obs).unwrap();
        assert!((sol.euler_rad[2].to_degrees() - 20.0).abs() < 0.05);
    }
}
