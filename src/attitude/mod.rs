//! Multi antenna GNSS attitude determination (roll, pitch, yaw).
//!
//! The [AttitudeSolver] estimates the orientation of a rigid body that carries
//! several GNSS antennas: one master antenna and one or more slave antennas, whose
//! positions with respect to the master are known in the body frame (lever arms).
//! It delivers the three angles an IMU would provide, without drift, at the GNSS
//! measurement rate.
//!
//! # Principle
//!
//! 1. Baselines (moving baseline RTK, see `baseline`): for every slave antenna, the
//!    vector `r_j` from the master antenna is estimated from the carrier phase double
//!    differences. On a short baseline, every satellite and atmospheric error cancels
//!    out, and once the integer ambiguities are resolved, `r_j` is known at the
//!    millimeter level. The absolute position of the master (from [crate::prelude::Solver],
//!    SPP is enough) is only used for the lines of sight and the local frame.
//! 2. Attitude (Wahba's problem, see `wahba`): the rotation `R` (body to North East Down)
//!    that best maps the lever arms `b_j` onto the measured baselines `r_j = R b_j`,
//!    weighted by the baseline covariances.
//!
//! # Conventions
//!
//! - Body frame: Forward Right Down (FRD), origin at the master antenna phase center.
//! - Navigation frame: local North East Down (NED) at the master antenna.
//! - Angles: roll φ, pitch θ, yaw ψ (heading, from North, clockwise), with
//!   `R = Rz(ψ) Ry(θ) Rx(φ)` (aerospace sequence). Singular at θ = ±90°.
//!
//! # Observability and accuracy
//!
//! - One slave antenna (two antennas): yaw and pitch only (no roll).
//! - Two non collinear slave antennas or more: the three angles; more antennas
//!   bring redundancy.
//! - `σ_angle ≈ σ_baseline / L`: yaw uses the horizontal accuracy, pitch and roll
//!   the vertical one (2 to 3 times worse). With fixed ambiguities (~3 mm / 6 mm)
//!   and L = 1 m: ~0.2° yaw, ~0.35° pitch and roll. Separate the antennas as much
//!   as possible.
//!
//! # Angular rates (gyroscope)
//!
//! From the second consecutive solution on, the angular rates are estimated
//! (see `rates`): Euler angle rates and body rates (p, q, r), what a gyroscope
//! measures, with their uncertainty. Together with the attitude, this is the
//! rotation part of an IMU, without drift but at the GNSS rate and with a
//! bandwidth set by [AttitudeConfig::angular_acceleration_sigma_deg_s2].
//!
//! # Receivers
//!
//! A single multi antenna receiver (common oscillator) is the ideal case. Separate
//! receivers are supported: their clock difference is estimated from the code and
//! its effect on the satellite ranges is compensated. Their measurements must be
//! synchronized (same time tags): the receiver motion during the clock difference
//! is not compensated.
//!
//! # Limitations (future work)
//!
//! - Ambiguities are resolved per baseline (LAMBDA + baseline length constraint).
//!   A joint multi baseline search in the attitude domain (constrained LAMBDA) would
//!   resolve them faster.
//! - Antenna phase center offsets and variations, and multipath, are not modeled:
//!   they are the dominant errors at the millimeter level.
mod baseline;
mod frames;
pub(crate) mod rates;
mod wahba;

use std::collections::HashMap;

use nalgebra::{Matrix3, Rotation3, UnitQuaternion, Vector3};

use crate::{
    constants::SPEED_OF_LIGHT_M_S,
    prelude::{Candidate, Carrier, Duration, Epoch, Frame, OrbitSource, SV},
};

use baseline::{BaselineFilter, BaselineTuning, SingleDifference};
use rates::AngleFilter;
use wahba::BaselineObservation;

use log::debug;

/// Earth rotation rate (rad/s)
const EARTH_ANGULAR_VEL_RAD_S: f64 = 7.292_115_146_7E-5;

/// Clock difference above which the satellite motion is compensated (s)
const CLOCK_DIFFERENCE_COMPENSATION_S: f64 = 1.0E-7;

/// [AttitudeSolver] errors
#[derive(Debug, Clone, PartialEq)]
pub enum AttitudeError {
    /// At least one slave antenna (lever arm) is required
    NoLeverArm,
    /// A lever arm is (almost) null: antennas must be separated
    NullLeverArm(usize),
    /// The number of slave observation sets does not match the lever arms
    AntennaCount { expected: usize, provided: usize },
    /// No baseline could be estimated at this epoch
    NoBaseline,
    /// Attitude estimation failure (degenerate geometry)
    Attitude,
}

impl std::fmt::Display for AttitudeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoLeverArm => write!(f, "at least one slave antenna is required"),
            Self::NullLeverArm(j) => write!(f, "lever arm #{j} is null"),
            Self::AntennaCount { expected, provided } => write!(
                f,
                "{provided} slave observation sets provided, {expected} expected"
            ),
            Self::NoBaseline => write!(f, "no baseline solution"),
            Self::Attitude => write!(f, "attitude estimation failure"),
        }
    }
}

impl std::error::Error for AttitudeError {}

/// [AttitudeSolver] configuration
#[derive(Debug, Clone, PartialEq)]
pub struct AttitudeConfig {
    /// Slave antennas phase centers with respect to the master antenna phase
    /// center, in the body frame (Forward, Right, Down), in meters.
    pub lever_arms_m: Vec<Vector3<f64>>,

    /// Carriers used (first match per satellite), on both antennas.
    /// Double differences are formed per constellation.
    pub carriers: Vec<Carrier>,

    /// Zenith code standard deviation, per antenna (m)
    pub code_sigma_m: f64,

    /// Zenith phase standard deviation, per antenna (m)
    pub phase_sigma_m: f64,

    /// Elevation mask (deg)
    pub elevation_mask_deg: f64,

    /// Minimal number of common satellites per baseline
    pub min_satellites: usize,

    /// Ratio test threshold of the integer ambiguity validation
    pub ratio_threshold: f64,

    /// Tolerance on the fixed baseline length, with respect to the lever arm (m)
    pub length_tolerance_m: f64,

    /// Number of integer candidates explored (LAMBDA)
    pub lambda_candidates: usize,

    /// Fixed ambiguities are held after this number of identical consecutive fixes
    pub hold_epochs: usize,

    /// Phase inconsistency (cycle slip) detection threshold (sigmas)
    pub outlier_sigmas: f64,

    /// Angular rates: angular acceleration process noise (deg/s², 1σ).
    /// Small: smooth but delayed rates (slow bodies). Large: reactive but noisy
    /// rates (agile bodies).
    pub angular_acceleration_sigma_deg_s2: f64,

    /// Angular rates are reset after a gap longer than this (s)
    pub max_rate_gap_s: f64,
}

impl AttitudeConfig {
    /// Configuration for given lever arms (body frame FRD, m), geodetic grade
    /// receivers, L1 / E1 / B1.
    pub fn new(lever_arms_m: Vec<Vector3<f64>>) -> Self {
        Self {
            lever_arms_m,
            carriers: vec![Carrier::L1, Carrier::B1],
            code_sigma_m: 0.3,
            phase_sigma_m: 0.003,
            elevation_mask_deg: 10.0,
            min_satellites: 5,
            ratio_threshold: 3.0,
            length_tolerance_m: 0.02,
            lambda_candidates: 64,
            hold_epochs: 3,
            outlier_sigmas: 5.0,
            angular_acceleration_sigma_deg_s2: 10.0,
            max_rate_gap_s: 5.0,
        }
    }

    /// Copies and returns with given noise levels (zenith, m)
    pub fn with_noise(mut self, code_sigma_m: f64, phase_sigma_m: f64) -> Self {
        self.code_sigma_m = code_sigma_m;
        self.phase_sigma_m = phase_sigma_m;
        self
    }

    /// Copies and returns with given carriers
    pub fn with_carriers(mut self, carriers: &[Carrier]) -> Self {
        self.carriers = carriers.to_vec();
        self
    }

    fn tuning(&self, length_m: f64) -> BaselineTuning {
        BaselineTuning {
            prior_sigma_m: (2.0 * length_m).max(10.0),
            ratio_threshold: self.ratio_threshold,
            length_tolerance_m: self.length_tolerance_m,
            lambda_candidates: self.lambda_candidates,
            hold_epochs: self.hold_epochs,
            outlier_sigmas: self.outlier_sigmas,
            min_satellites: self.min_satellites,
        }
    }
}

/// Baseline (master to slave antenna) solution
#[derive(Debug, Clone, PartialEq)]
pub struct BaselineSolution {
    /// Slave antenna index (in [AttitudeConfig::lever_arms_m])
    pub antenna: usize,
    /// Baseline in the local North East Down frame (m)
    pub ned_m: Vector3<f64>,
    /// Baseline covariance, North East Down (m²)
    pub covariance_ned_m2: Matrix3<f64>,
    /// Integer ambiguities resolved and validated
    pub fixed: bool,
    /// Ambiguity validation ratio
    pub ratio: Option<f64>,
    /// Number of common satellites
    pub num_sv: usize,
}

impl BaselineSolution {
    /// Baseline length (m)
    pub fn length_m(&self) -> f64 {
        self.ned_m.norm()
    }
}

/// Attitude solution
#[derive(Debug, Clone, PartialEq)]
pub struct AttitudeSolution {
    /// Epoch
    pub epoch: Epoch,
    /// Roll (deg), None when not observable (single baseline)
    pub roll_deg: Option<f64>,
    /// Pitch (deg)
    pub pitch_deg: f64,
    /// Yaw / heading (deg), from North, clockwise, in [0, 360[
    pub yaw_deg: f64,
    /// Body (FRD) to navigation (NED) rotation (roll = 0 when not observable)
    pub quaternion: UnitQuaternion<f64>,
    /// Covariance of (roll, pitch, yaw), deg². Roll terms are NaN when not observable.
    pub covariance_deg2: Matrix3<f64>,
    /// Baselines that contributed
    pub baselines: Vec<BaselineSolution>,
    /// Angular rates, from the second consecutive solution
    pub rates: Option<AngularRates>,
}

/// Angular rates (the gyroscope part of an IMU)
#[derive(Debug, Clone, PartialEq)]
pub struct AngularRates {
    /// Roll rate (deg/s), None when roll is not observable
    pub roll_rate_deg_s: Option<f64>,
    /// Pitch rate (deg/s)
    pub pitch_rate_deg_s: f64,
    /// Yaw rate, rate of turn (deg/s)
    pub yaw_rate_deg_s: f64,
    /// Standard deviations of (roll, pitch, yaw) rates (deg/s)
    pub sigma_deg_s: (Option<f64>, f64, f64),
    /// Body angular rates (p, q, r) around the Forward, Right, Down axes (deg/s):
    /// what a gyroscope measures. None when roll is not observable.
    pub body_rates_deg_s: Option<Vector3<f64>>,
}

impl AttitudeSolution {
    /// True when all the baselines have fixed ambiguities
    pub fn is_fixed(&self) -> bool {
        !self.baselines.is_empty() && self.baselines.iter().all(|b| b.fixed)
    }

    /// Standard deviations of (roll, pitch, yaw) in degrees
    pub fn sigma_deg(&self) -> (Option<f64>, f64, f64) {
        let roll = self.covariance_deg2[(0, 0)];
        (
            if roll.is_finite() {
                Some(roll.sqrt())
            } else {
                None
            },
            self.covariance_deg2[(1, 1)].sqrt(),
            self.covariance_deg2[(2, 2)].sqrt(),
        )
    }
}

/// Satellite geometry seen from the master antenna
#[derive(Debug, Clone, Copy)]
struct Geometry {
    los: Vector3<f64>,
    elevation_deg: f64,
    /// range rate of a static receiver (m/s), when computed
    range_rate_m_s: Option<f64>,
}

/// Multi antenna attitude solver (see the module documentation).
pub struct AttitudeSolver<O: OrbitSource> {
    cfg: AttitudeConfig,
    frame: Frame,
    orbits: O,
    baselines: Vec<BaselineFilter>,
    /// (roll, pitch, yaw) rate filters
    angle_filters: [AngleFilter; 3],
    last_epoch: Option<Epoch>,
}

impl<O: OrbitSource> AttitudeSolver<O> {
    /// Creates a new [AttitudeSolver].
    /// - frame: ECEF [Frame] of the [OrbitSource]
    /// - cfg: [AttitudeConfig] (lever arms)
    /// - orbits: [OrbitSource] (satellite positions; broadcast accuracy is enough)
    pub fn new(frame: Frame, cfg: AttitudeConfig, orbits: O) -> Result<Self, AttitudeError> {
        if cfg.lever_arms_m.is_empty() {
            return Err(AttitudeError::NoLeverArm);
        }

        if let Some(j) = cfg.lever_arms_m.iter().position(|b| b.norm() < 0.05) {
            return Err(AttitudeError::NullLeverArm(j));
        }

        let baselines = cfg
            .lever_arms_m
            .iter()
            .map(|b| BaselineFilter::new(b.norm()))
            .collect();

        Ok(Self {
            cfg,
            frame,
            orbits,
            baselines,
            angle_filters: Default::default(),
            last_epoch: None,
        })
    }

    /// Resets the ambiguity resolution of every baseline
    pub fn reset(&mut self) {
        self.baselines.iter_mut().for_each(|b| b.reset());
        self.angle_filters.iter_mut().for_each(|f| f.reset());
        self.last_epoch = None;
    }

    /// Angular rates update
    fn rates(
        &mut self,
        epoch: Epoch,
        euler: &Vector3<f64>,
        covariance_rad2: &Matrix3<f64>,
        full: bool,
    ) -> Option<AngularRates> {
        let dt_s = self
            .last_epoch
            .map(|last| (epoch - last).to_seconds())
            .filter(|dt| *dt > 0.0 && *dt <= self.cfg.max_rate_gap_s)
            .unwrap_or(0.0);

        self.last_epoch = Some(epoch);

        if dt_s == 0.0 {
            self.angle_filters.iter_mut().for_each(|f| f.reset());
        }

        if !full {
            self.angle_filters[0].reset();
        }

        let accel = self.cfg.angular_acceleration_sigma_deg_s2.to_radians();

        let mut out = [None; 3];
        for axis in 0..3 {
            if axis == 0 && !full {
                continue;
            }
            out[axis] = self.angle_filters[axis].update(
                euler[axis],
                covariance_rad2[(axis, axis)],
                dt_s,
                accel,
            );
        }

        let (_, pitch_rate, _, pitch_var) = out[1]?;
        let (_, yaw_rate, _, yaw_var) = out[2]?;

        let body_rates_deg_s = out[0].map(|(_, roll_rate, _, _)| {
            rates::body_rates(euler, &Vector3::new(roll_rate, pitch_rate, yaw_rate))
                .map(f64::to_degrees)
        });

        Some(AngularRates {
            roll_rate_deg_s: out[0].map(|r| r.1.to_degrees()),
            pitch_rate_deg_s: pitch_rate.to_degrees(),
            yaw_rate_deg_s: yaw_rate.to_degrees(),
            sigma_deg_s: (
                out[0].map(|r| r.3.sqrt().to_degrees()),
                pitch_var.sqrt().to_degrees(),
                yaw_var.sqrt().to_degrees(),
            ),
            body_rates_deg_s,
        })
    }

    /// Selected (code, phase, wavelength) of a candidate
    fn signal(&self, cd: &Candidate) -> Option<(f64, f64, f64)> {
        self.cfg.carriers.iter().find_map(|carrier| {
            cd.observations
                .iter()
                .find(|obs| obs.carrier == *carrier)
                .and_then(|obs| match (obs.pseudo_range_m, obs.phase_range_m) {
                    (Some(code), Some(phase)) => Some((code, phase, carrier.wavelength())),
                    _ => None,
                })
        })
    }

    /// Satellite position (ECEF m) at emission, rotated to the reception frame
    fn satellite_position(&self, t: Epoch, sv: SV, master: &Vector3<f64>) -> Option<Vector3<f64>> {
        let mut tau = 0.075;
        let mut position = Vector3::zeros();

        for _ in 0..2 {
            let orbit = self
                .orbits
                .state_at(t - Duration::from_seconds(tau), sv, self.frame)?;
            let pv = orbit.to_cartesian_pos_vel() * 1.0E3;
            let (s, c) = (EARTH_ANGULAR_VEL_RAD_S * tau).sin_cos();
            position = Vector3::new(c * pv[0] + s * pv[1], -s * pv[0] + c * pv[1], pv[2]);
            tau = (position - master).norm() / SPEED_OF_LIGHT_M_S;
        }

        Some(position)
    }

    /// Range rate (static receiver) by finite differences on the orbit (m/s)
    fn range_rate(&self, t: Epoch, sv: SV, master: &Vector3<f64>) -> Option<f64> {
        let now = self.satellite_position(t, sv, master)?;
        let before = self.satellite_position(t - Duration::from_seconds(1.0), sv, master)?;
        Some((now - master).norm() - (before - master).norm())
    }

    /// Resolves the attitude at `epoch`.
    /// - master_ecef_m: master antenna position (ECEF m), meter accuracy is enough
    /// - master: master antenna observations
    /// - slaves: observations of every slave antenna, in [AttitudeConfig::lever_arms_m] order
    pub fn resolve(
        &mut self,
        epoch: Epoch,
        master_ecef_m: Vector3<f64>,
        master: &[Candidate],
        slaves: &[Vec<Candidate>],
    ) -> Result<AttitudeSolution, AttitudeError> {
        if slaves.len() != self.cfg.lever_arms_m.len() {
            return Err(AttitudeError::AntennaCount {
                expected: self.cfg.lever_arms_m.len(),
                provided: slaves.len(),
            });
        }

        let (lat, lon) = frames::latitude_longitude_rad(&master_ecef_m);
        let ecef_to_ned = frames::ecef_to_ned(lat, lon);

        // master signals and geometry
        let mut geometry = HashMap::<SV, Geometry>::new();
        let mut master_signals = HashMap::<SV, (f64, f64, f64)>::new();

        for cd in master.iter() {
            let Some(signal) = self.signal(cd) else {
                continue;
            };

            let Some(sat) = self.satellite_position(epoch, cd.sv, &master_ecef_m) else {
                continue;
            };

            let los = (sat - master_ecef_m).normalize();
            let elevation_deg = (-(ecef_to_ned * los)[2]).asin().to_degrees();

            if elevation_deg < self.cfg.elevation_mask_deg {
                continue;
            }

            geometry.insert(
                cd.sv,
                Geometry {
                    los,
                    elevation_deg,
                    range_rate_m_s: None,
                },
            );
            master_signals.insert(cd.sv, signal);
        }

        let mut solutions = Vec::with_capacity(slaves.len());
        let mut observations = Vec::with_capacity(slaves.len());

        for (j, slave) in slaves.iter().enumerate() {
            let mut sd = Vec::with_capacity(slave.len());

            for cd in slave.iter() {
                let (Some(geo), Some(m), Some(s)) = (
                    geometry.get(&cd.sv),
                    master_signals.get(&cd.sv),
                    self.signal(cd),
                ) else {
                    continue;
                };

                if (m.2 - s.2).abs() > 1.0E-6 {
                    continue; // not the same carrier
                }

                let scale = 1.0 / geo.elevation_deg.to_radians().sin().max(0.1);

                sd.push(SingleDifference {
                    sv: cd.sv,
                    los: geo.los,
                    elevation_deg: geo.elevation_deg,
                    wavelength_m: s.2,
                    code_m: s.0 - m.0,
                    phase_m: s.1 - m.1,
                    code_sigma_m: std::f64::consts::SQRT_2 * self.cfg.code_sigma_m * scale,
                    phase_sigma_m: std::f64::consts::SQRT_2 * self.cfg.phase_sigma_m * scale,
                });
            }

            if sd.is_empty() {
                continue;
            }

            // receiver clock difference (s): the slave measured the ranges at another
            // instant, the satellites moved meanwhile
            let mut codes = sd.iter().map(|s| s.code_m).collect::<Vec<_>>();
            codes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let dt_s = codes[codes.len() / 2] / SPEED_OF_LIGHT_M_S;

            if dt_s.abs() > CLOCK_DIFFERENCE_COMPENSATION_S {
                for s in sd.iter_mut() {
                    let geo = geometry.get_mut(&s.sv).unwrap();

                    if geo.range_rate_m_s.is_none() {
                        geo.range_rate_m_s = self.range_rate(epoch, s.sv, &master_ecef_m);
                    }

                    if let Some(rate) = geo.range_rate_m_s {
                        s.code_m += rate * dt_s;
                        s.phase_m += rate * dt_s;
                    }
                }
            }

            let tuning = self.cfg.tuning(self.cfg.lever_arms_m[j].norm());

            let Some(estimate) = self.baselines[j].update(&sd, &tuning) else {
                debug!("{epoch} - attitude: no baseline #{j}");
                continue;
            };

            let ned_m = ecef_to_ned * estimate.ecef_m;
            let covariance_ned_m2 = ecef_to_ned * estimate.covariance_m2 * ecef_to_ned.transpose();

            observations.push(BaselineObservation {
                body_m: self.cfg.lever_arms_m[j],
                ned_m,
                covariance_m2: covariance_ned_m2,
            });

            solutions.push(BaselineSolution {
                antenna: j,
                ned_m,
                covariance_ned_m2,
                fixed: estimate.fixed,
                ratio: estimate.ratio,
                num_sv: estimate.num_sv,
            });
        }

        if observations.is_empty() {
            return Err(AttitudeError::NoBaseline);
        }

        let attitude = wahba::solve(&observations).ok_or(AttitudeError::Attitude)?;

        debug!(
            "{epoch} - attitude: {} baselines, chi2={:.2}",
            observations.len(),
            attitude.chi2
        );

        let euler = attitude.euler_rad;
        let rates = self.rates(epoch, &euler, &attitude.covariance_rad2, attitude.full);
        let deg2 = (180.0 / std::f64::consts::PI).powi(2);

        Ok(AttitudeSolution {
            epoch,
            roll_deg: if attitude.full {
                Some(euler[0].to_degrees())
            } else {
                None
            },
            pitch_deg: euler[1].to_degrees(),
            yaw_deg: euler[2].to_degrees().rem_euclid(360.0),
            quaternion: UnitQuaternion::from_rotation_matrix(&Rotation3::from_euler_angles(
                euler[0], euler[1], euler[2],
            )),
            covariance_deg2: attitude.covariance_rad2 * deg2,
            baselines: solutions,
            rates,
        })
    }
}
