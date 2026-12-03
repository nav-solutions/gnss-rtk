//! Angular rates: the "gyroscope" output of the [super::AttitudeSolver].
//!
//! The Euler angles are tracked by one Kalman filter per angle, with a constant
//! angular rate model driven by a white angular acceleration:
//!
//! ```text
//! state  x = [angle, rate]
//! F = | 1  Δt |      Q = σ_a² | Δt⁴/4  Δt³/2 |
//!     | 0  1  |               | Δt³/2  Δt²   |
//! ```
//!
//! measured by the Wahba angles and their variances. This is the optimal
//! version of the finite difference `(angle_k - angle_k-1) / Δt`, which amplifies
//! the noise (`σ_rate = √2 σ_angle / Δt`, ~0.6°/s for a 1 m array at 1 Hz).
//! `σ_a` sets the bandwidth: small for slow bodies (smooth, delayed), large for
//! agile bodies (reactive, noisy).
//!
//! The body angular rates (what a gyroscope measures, FRD axes) follow from the
//! Euler angle rates:
//!
//! ```text
//! p = φ̇ - ψ̇ sin θ
//! q = θ̇ cos φ + ψ̇ sin φ cos θ
//! r = -θ̇ sin φ + ψ̇ cos φ cos θ
//! ```
use nalgebra::{Matrix2, Vector2, Vector3};

/// Wraps an angle difference into ]-π, π]
fn wrap(angle: f64) -> f64 {
    let two_pi = 2.0 * std::f64::consts::PI;
    let a = angle.rem_euclid(two_pi);
    if a > std::f64::consts::PI {
        a - two_pi
    } else {
        a
    }
}

/// One angle: [angle, rate] filter (rad, rad/s)
#[derive(Debug, Clone, Copy)]
pub(crate) struct AngleFilter {
    x: Vector2<f64>,
    p: Matrix2<f64>,
    initialized: bool,
    /// at least two measurements: the rate is estimated
    rate_known: bool,
}

impl Default for AngleFilter {
    fn default() -> Self {
        Self {
            x: Vector2::zeros(),
            p: Matrix2::zeros(),
            initialized: false,
            rate_known: false,
        }
    }
}

impl AngleFilter {
    /// Processes a measured angle (rad) of variance `var` (rad²), `dt_s` after
    /// the previous one. Returns (angle, rate, angle var, rate var) once the
    /// rate is observable (second measurement).
    pub fn update(
        &mut self,
        angle: f64,
        var: f64,
        dt_s: f64,
        accel_sigma: f64,
    ) -> Option<(f64, f64, f64, f64)> {
        if !self.initialized || dt_s <= 0.0 {
            self.x = Vector2::new(angle, 0.0);
            // the rate is unknown: large prior (100°/s)
            self.p = Matrix2::new(var, 0.0, 0.0, 100.0_f64.to_radians().powi(2));
            self.initialized = true;
            self.rate_known = false;
            return None;
        }

        // prediction
        let f = Matrix2::new(1.0, dt_s, 0.0, 1.0);
        let q = accel_sigma.powi(2)
            * Matrix2::new(
                dt_s.powi(4) / 4.0,
                dt_s.powi(3) / 2.0,
                dt_s.powi(3) / 2.0,
                dt_s.powi(2),
            );

        self.x = f * self.x;
        self.p = f * self.p * f.transpose() + q;

        // update (angles wrap around)
        let innovation = wrap(angle - self.x[0]);
        let s = self.p[(0, 0)] + var;
        let k = Vector2::new(self.p[(0, 0)], self.p[(1, 0)]) / s;

        self.x += k * innovation;
        self.x[0] = wrap(self.x[0]);

        let i_kh = Matrix2::new(1.0 - k[0], 0.0, -k[1], 1.0);
        self.p = i_kh * self.p * i_kh.transpose() + k * k.transpose() * var;

        self.rate_known = true;
        Some((self.x[0], self.x[1], self.p[(0, 0)], self.p[(1, 1)]))
    }

    pub fn reset(&mut self) {
        *self = Self::default();
    }
}

/// Body angular rates (p, q, r), FRD, from the Euler angles and their rates (rad, rad/s)
pub(crate) fn body_rates(euler: &Vector3<f64>, euler_rates: &Vector3<f64>) -> Vector3<f64> {
    let (sr, cr) = euler[0].sin_cos();
    let (sp, cp) = euler[1].sin_cos();
    let (droll, dpitch, dyaw) = (euler_rates[0], euler_rates[1], euler_rates[2]);

    Vector3::new(
        droll - dyaw * sp,
        dpitch * cr + dyaw * sr * cp,
        -dpitch * sr + dyaw * cr * cp,
    )
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn constant_rate_is_tracked() {
        let mut filter = AngleFilter::default();
        let rate = 3.0_f64.to_radians();
        let mut last = None;

        // crosses ±180° (yaw)
        for k in 0..200 {
            let angle = wrap(170.0_f64.to_radians() + rate * k as f64);
            last = filter.update(angle, 1.0E-6, 1.0, 0.1_f64.to_radians());
            if k == 0 {
                assert!(last.is_none(), "rate unknown after the first measurement");
            }
        }

        let (_, estimated, _, var) = last.unwrap();
        assert!((estimated - rate).abs() < 1.0E-6);
        assert!(
            var.sqrt() < 0.1_f64.to_radians(),
            "{}°/s",
            var.sqrt().to_degrees()
        );
    }

    #[test]
    fn body_rates_kinematics() {
        // level: body rates = Euler rates
        let w = body_rates(&Vector3::zeros(), &Vector3::new(0.1, 0.2, 0.3));
        assert!((w - Vector3::new(0.1, 0.2, 0.3)).norm() < 1E-12);

        // pure yaw rate, rolled 90°: seen on the body pitch axis
        let w = body_rates(
            &Vector3::new(90.0_f64.to_radians(), 0.0, 0.0),
            &Vector3::new(0.0, 0.0, 0.3),
        );
        assert!((w - Vector3::new(0.0, 0.3, 0.0)).norm() < 1E-12);

        // pure yaw rate, pitched 90° (nose up): seen on the (negative) roll axis
        let w = body_rates(
            &Vector3::new(0.0, 90.0_f64.to_radians(), 0.0),
            &Vector3::new(0.0, 0.0, 0.3),
        );
        assert!((w - Vector3::new(-0.3, 0.0, 0.0)).norm() < 1E-12);
    }

    #[test]
    fn noise_reduction_versus_finite_differences() {
        // slow body (0.1°/s²), white angle noise: the filtered rate is much better
        // than the finite difference (√2 σ / Δt)
        let sigma = 0.4_f64.to_radians();
        let mut filter = AngleFilter::default();
        let mut state = 12345_u64;
        let mut gauss = || {
            // Box-Muller, deterministic LCG
            let mut uniform = || {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            let (u1, u2) = (uniform(), uniform());
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        };

        let mut sum2 = 0.0;
        let mut n = 0;
        for k in 0..600 {
            if let Some((_, rate, _, _)) =
                filter.update(sigma * gauss(), sigma.powi(2), 1.0, 0.1_f64.to_radians())
                && k > 60
            {
                sum2 += rate * rate;
                n += 1;
            }
        }

        let rms = (sum2 / n as f64).sqrt();
        println!("filtered rate RMS {:.3}°/s", rms.to_degrees());
        assert!(
            rms < 0.3 * std::f64::consts::SQRT_2 * sigma,
            "{}°/s",
            rms.to_degrees()
        );
    }
}
