//! Multi antenna attitude determination ([AttitudeSolver]).
//!
//! A rigid body carries a master antenna (the simulator rover) and slave
//! antennas (lever arms, body frame FRD). The simulator generates the
//! observations of every antenna and the attitude truth.
use crate::{
    prelude::{AttitudeConfig, AttitudeSolution, AttitudeSolver, SV, Vector3},
    tests::sim::{
        AttitudeProfile, ClockModel, CycleSlip, Scenario, SimConstellation, Simulator, Station,
    },
};

use super::frame;

/// Master antenna position error (m): an SPP solution is enough
const MASTER_POSITION_ERROR_M: (f64, f64, f64) = (3.0, -2.0, 5.0);

/// (sample, solution, truth (roll, pitch, yaw) deg)
type AttitudeEpoch = (usize, Option<AttitudeSolution>, (f64, f64, f64));

/// Attitude run over a whole scenario
struct AttitudeRun {
    name: String,
    epochs: Vec<AttitudeEpoch>,
    interval_s: f64,
}

/// Angle difference in ]-180, 180]
fn angle_error(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(360.0);
    if d > 180.0 { d - 360.0 } else { d }
}

/// Square array: 3 slave antennas, `side_m` meters apart
fn square(side_m: f64) -> Vec<Vector3<f64>> {
    vec![
        Vector3::new(side_m, 0.0, 0.0),
        Vector3::new(0.0, side_m, 0.0),
        Vector3::new(side_m, side_m, 0.0),
    ]
}

/// Geodetic receivers, GPS + Galileo, 1 Hz, 10'
fn scenario(name: &str, lever_arms: &[Vector3<f64>], attitude: AttitudeProfile) -> Scenario {
    Scenario::realistic_static(name)
        .with_duration(600.0, 1.0)
        .with_constellations(&[SimConstellation::GPS, SimConstellation::Galileo])
        .with_antenna_array(lever_arms, attitude)
}

fn run_attitude(sim: &Simulator, cfg: AttitudeConfig) -> AttitudeRun {
    let scenario = sim.scenario();
    let num_antennas = cfg.lever_arms_m.len();

    let mut solver = AttitudeSolver::new(frame(), cfg, sim.orbit_source()).unwrap();
    let mut epochs = Vec::with_capacity(scenario.num_epochs());

    for k in 0..scenario.num_epochs() {
        let t = scenario.epoch(k);
        let t_s = k as f64 * scenario.interval_s;

        let (de, dn, du) = MASTER_POSITION_ERROR_M;
        let master_m = scenario.rover.position_m(t_s) + Vector3::new(de, dn, du);

        let master = sim.observe(Station::Rover, k);
        let slaves = (0..num_antennas)
            .map(|j| sim.observe(Station::Antenna(j), k))
            .collect::<Vec<_>>();

        let solution = solver.resolve(t, master_m, &master, &slaves).ok();
        epochs.push((k, solution, sim.attitude_truth_deg(k)));
    }

    AttitudeRun {
        name: scenario.name.clone(),
        epochs,
        interval_s: scenario.interval_s,
    }
}

#[derive(Debug, Default)]
struct AttitudeStats {
    /// time to first fix (all baselines), s
    ttff_s: Option<f64>,
    /// fraction of the epochs after the first fix with all baselines fixed
    fixed_ratio: f64,
    /// max abs error after the first fix (roll, pitch, yaw), deg
    max_error_deg: (f64, f64, f64),
    /// RMS error after the first fix (roll, pitch, yaw), deg
    rms_error_deg: (f64, f64, f64),
    /// mean reported sigma after the first fix (roll, pitch, yaw), deg
    mean_sigma_deg: (f64, f64, f64),
    /// fraction of the errors within 3 sigmas (all axes)
    within_3_sigma: f64,
    /// number of epochs with a solution
    solutions: usize,
}

impl AttitudeRun {
    fn stats(&self) -> AttitudeStats {
        let first_fix = self
            .epochs
            .iter()
            .position(|(_, sol, _)| sol.as_ref().is_some_and(|s| s.is_fixed()));

        let mut stats = AttitudeStats {
            solutions: self.epochs.iter().filter(|e| e.1.is_some()).count(),
            ..Default::default()
        };

        let Some(first) = first_fix else {
            return stats;
        };

        stats.ttff_s = Some(first as f64 * self.interval_s);

        let (mut n, mut fixed, mut within, mut checks) = (0usize, 0usize, 0usize, 0usize);
        let mut sum2 = [0.0; 3];
        let mut sum_sigma = [0.0; 3];
        let mut max = [0.0f64; 3];

        for (_, sol, truth) in self.epochs.iter().skip(first) {
            let Some(sol) = sol else {
                continue;
            };

            n += 1;
            if sol.is_fixed() {
                fixed += 1;
            }

            let (s_roll, s_pitch, s_yaw) = sol.sigma_deg();

            let errors = [
                sol.roll_deg.map(|r| angle_error(r, truth.0)),
                Some(angle_error(sol.pitch_deg, truth.1)),
                Some(angle_error(sol.yaw_deg, truth.2)),
            ];
            let sigmas = [s_roll, Some(s_pitch), Some(s_yaw)];

            for axis in 0..3 {
                if let (Some(e), Some(s)) = (errors[axis], sigmas[axis]) {
                    max[axis] = max[axis].max(e.abs());
                    sum2[axis] += e * e;
                    sum_sigma[axis] += s;
                    checks += 1;
                    if e.abs() <= 3.0 * s {
                        within += 1;
                    }
                }
            }
        }

        let nf = n.max(1) as f64;
        stats.fixed_ratio = fixed as f64 / nf;
        stats.max_error_deg = (max[0], max[1], max[2]);
        stats.rms_error_deg = (
            (sum2[0] / nf).sqrt(),
            (sum2[1] / nf).sqrt(),
            (sum2[2] / nf).sqrt(),
        );
        stats.mean_sigma_deg = (sum_sigma[0] / nf, sum_sigma[1] / nf, sum_sigma[2] / nf);
        stats.within_3_sigma = within as f64 / checks.max(1) as f64;
        stats
    }

    fn summary(&self) -> AttitudeStats {
        let stats = self.stats();
        println!("{}: {stats:?}", self.name);
        stats
    }
}

fn assert_fixed_and_accurate(
    stats: &AttitudeStats,
    max_ttff_s: f64,
    max_error_deg: (f64, f64, f64),
) {
    assert!(
        stats.ttff_s.is_some_and(|t| t <= max_ttff_s),
        "time to first fix {:?} s",
        stats.ttff_s
    );
    assert!(stats.fixed_ratio > 0.98, "fixed {:.3}", stats.fixed_ratio);

    let (r, p, y) = stats.max_error_deg;
    assert!(r <= max_error_deg.0, "max roll error {r:.3}°");
    assert!(p <= max_error_deg.1, "max pitch error {p:.3}°");
    assert!(y <= max_error_deg.2, "max yaw error {y:.3}°");

    // the reported covariance is realistic
    assert!(
        stats.within_3_sigma > 0.98,
        "3σ consistency {:.3}",
        stats.within_3_sigma
    );
}

/// Noise free: exact attitude from the first fixed epochs.
#[test]
fn attitude_ideal() {
    let sim = Simulator::new(
        Scenario::ideal_static("attitude_ideal")
            .with_duration(120.0, 1.0)
            .with_constellations(&[SimConstellation::GPS, SimConstellation::Galileo])
            .with_antenna_array(
                &square(1.0),
                AttitudeProfile::Fixed {
                    roll_deg: 4.0,
                    pitch_deg: -3.0,
                    yaw_deg: 123.0,
                },
            ),
        frame(),
    );

    let run = run_attitude(
        &sim,
        AttitudeConfig::new(square(1.0)).with_noise(0.01, 0.0005),
    );
    let stats = run.summary();

    assert_eq!(stats.solutions, sim.scenario().num_epochs());
    assert!(stats.ttff_s.is_some_and(|t| t <= 5.0));
    let (r, p, y) = stats.max_error_deg;
    assert!(
        r < 0.05 && p < 0.05 && y < 0.05,
        "{:?}",
        stats.max_error_deg
    );
}

/// Geodetic receivers (3 mm phase noise at zenith), static platform, 1 m square
/// array: ~0.15° (yaw) and ~0.45° (roll, pitch) RMS.
#[test]
fn attitude_static_square_1m() {
    let attitude = AttitudeProfile::Fixed {
        roll_deg: -2.0,
        pitch_deg: 1.5,
        yaw_deg: 37.0,
    };

    let sim = Simulator::new(
        scenario("attitude_static_1m", &square(1.0), attitude),
        frame(),
    );
    let run = run_attitude(&sim, AttitudeConfig::new(square(1.0)));
    let stats = run.summary();

    assert_fixed_and_accurate(&stats, 60.0, (2.0, 2.0, 0.8));
}

/// Ship like motion: rate of turn 3°/s, roll ±15°, pitch ±5°, 8 s period.
#[test]
fn attitude_moving_platform() {
    let attitude = AttitudeProfile::Oscillating {
        yaw_deg: 270.0,
        yaw_rate_deg_s: 3.0,
        roll_amplitude_deg: 15.0,
        pitch_amplitude_deg: 5.0,
        period_s: 8.0,
    };

    let sim = Simulator::new(scenario("attitude_moving", &square(1.0), attitude), frame());
    let run = run_attitude(&sim, AttitudeConfig::new(square(1.0)));
    let stats = run.summary();

    assert_fixed_and_accurate(&stats, 60.0, (2.0, 2.0, 0.8));
}

/// Two antennas: heading and pitch only, roll is not observable.
#[test]
fn attitude_two_antennas_heading_pitch() {
    let lever_arms = vec![Vector3::new(1.5, 0.0, 0.0)];
    let attitude = AttitudeProfile::Fixed {
        roll_deg: 0.0,
        pitch_deg: 2.0,
        yaw_deg: 300.0,
    };

    let sim = Simulator::new(
        scenario("attitude_two_antennas", &lever_arms, attitude),
        frame(),
    );
    let run = run_attitude(&sim, AttitudeConfig::new(lever_arms));
    let stats = run.summary();

    assert!(
        run.epochs
            .iter()
            .filter_map(|e| e.1.as_ref())
            .all(|s| s.roll_deg.is_none() && s.sigma_deg().0.is_none())
    );

    assert_fixed_and_accurate(&stats, 60.0, (0.0, 2.0, 0.8));
}

/// σ_angle ≈ σ_baseline / L: a 4 times larger array is ~4 times more accurate.
#[test]
fn attitude_accuracy_scales_with_array_size() {
    let attitude = AttitudeProfile::Fixed {
        roll_deg: 1.0,
        pitch_deg: -1.0,
        yaw_deg: 75.0,
    };

    let stats = |side_m: f64| {
        let name = format!("attitude_square_{side_m}m");
        let sim = Simulator::new(scenario(&name, &square(side_m), attitude), frame());
        run_attitude(&sim, AttitudeConfig::new(square(side_m))).summary()
    };

    let (small, large) = (stats(0.5), stats(2.0));

    for (s, l) in [
        (small.rms_error_deg.2, large.rms_error_deg.2),
        (small.mean_sigma_deg.2, large.mean_sigma_deg.2),
        (small.mean_sigma_deg.0, large.mean_sigma_deg.0),
    ] {
        assert!(s > 2.5 * l, "0.5 m: {s:.3}°, 2 m: {l:.3}°");
    }
}

/// One receiver per antenna: independent clocks (100 µs offsets, drift).
#[test]
fn attitude_independent_receivers() {
    let attitude = AttitudeProfile::Oscillating {
        yaw_deg: 10.0,
        yaw_rate_deg_s: -1.0,
        roll_amplitude_deg: 5.0,
        pitch_amplitude_deg: 3.0,
        period_s: 12.0,
    };

    let sim = Simulator::new(
        scenario("attitude_independent_receivers", &square(1.0), attitude)
            .with_independent_antenna_clocks(ClockModel {
                offset_s: 1.0E-4,
                drift_s_s: 1.0E-8,
                random_walk_s_sqrt_s: 1.0E-9,
            }),
        frame(),
    );

    let run = run_attitude(&sim, AttitudeConfig::new(square(1.0)));
    let stats = run.summary();

    assert_fixed_and_accurate(&stats, 60.0, (2.0, 2.0, 0.8));
}

/// Cycle slips on the master antenna (all baselines affected) after the fix:
/// detected, re-fixed, no wrong attitude.
#[test]
fn attitude_cycle_slips() {
    let attitude = AttitudeProfile::Fixed {
        roll_deg: 0.0,
        pitch_deg: 0.0,
        yaw_deg: 200.0,
    };

    let clean = scenario("attitude_cycle_slips", &square(1.0), attitude);
    let sim = Simulator::new(clean.clone(), frame());

    // satellites in view at the slip epoch
    let k = 300;
    let svs: Vec<SV> = sim
        .observe(Station::Rover, k)
        .iter()
        .map(|cd| cd.sv)
        .collect();

    let mut slipped = clean;
    for (i, sv) in svs.iter().take(3).enumerate() {
        slipped = slipped.with_cycle_slip(CycleSlip {
            sv: *sv,
            at_s: 300.0 + 60.0 * i as f64,
            cycles_1: [1, -7, 120][i],
            cycles_2: 0,
        });
    }

    let run = run_attitude(
        &Simulator::new(slipped, frame()),
        AttitudeConfig::new(square(1.0)),
    );
    let stats = run.summary();

    assert!(stats.ttff_s.is_some_and(|t| t <= 60.0));
    assert!(stats.fixed_ratio > 0.9, "fixed {:.3}", stats.fixed_ratio);

    let (r, p, y) = stats.max_error_deg;
    assert!(r < 2.0 && p < 2.0 && y < 0.8, "{:?}", stats.max_error_deg);

    // fixed again at the end
    assert!(run.epochs.last().unwrap().1.as_ref().unwrap().is_fixed());
}

/// Invalid configurations and inputs
#[test]
fn attitude_solver_errors() {
    use crate::prelude::AttitudeError;

    let sim = Simulator::new(
        scenario(
            "attitude_errors",
            &square(1.0),
            AttitudeProfile::Fixed {
                roll_deg: 0.0,
                pitch_deg: 0.0,
                yaw_deg: 0.0,
            },
        ),
        frame(),
    );

    assert_eq!(
        AttitudeSolver::new(frame(), AttitudeConfig::new(vec![]), sim.orbit_source()).err(),
        Some(AttitudeError::NoLeverArm)
    );

    assert_eq!(
        AttitudeSolver::new(
            frame(),
            AttitudeConfig::new(vec![Vector3::new(1.0, 0.0, 0.0), Vector3::zeros()]),
            sim.orbit_source()
        )
        .err(),
        Some(AttitudeError::NullLeverArm(1))
    );

    let mut solver = AttitudeSolver::new(
        frame(),
        AttitudeConfig::new(square(1.0)),
        sim.orbit_source(),
    )
    .unwrap();

    let t = sim.scenario().epoch(0);
    let master_m = sim.scenario().rover.position_m(0.0);
    let master = sim.observe(Station::Rover, 0);

    assert_eq!(
        solver
            .resolve(t, master_m, &master, std::slice::from_ref(&master))
            .err(),
        Some(AttitudeError::AntennaCount {
            expected: 3,
            provided: 1
        })
    );

    // no slave observation
    assert_eq!(
        solver
            .resolve(t, master_m, &master, &[vec![], vec![], vec![]])
            .err(),
        Some(AttitudeError::NoBaseline)
    );
}

/// Low cost receivers (1.5 m code, 1 cm phase at zenith), 2 m array:
/// slower ambiguity resolution, lower accuracy.
#[test]
fn attitude_low_cost_receivers() {
    use crate::tests::sim::NoiseModel;

    let attitude = AttitudeProfile::Oscillating {
        yaw_deg: 45.0,
        yaw_rate_deg_s: 0.5,
        roll_amplitude_deg: 3.0,
        pitch_amplitude_deg: 2.0,
        period_s: 20.0,
    };

    let sim = Simulator::new(
        scenario("attitude_low_cost", &square(2.0), attitude).with_noise(NoiseModel::low_cost()),
        frame(),
    );

    let run = run_attitude(&sim, AttitudeConfig::new(square(2.0)).with_noise(1.5, 0.01));
    let stats = run.summary();

    assert_fixed_and_accurate(&stats, 120.0, (3.0, 3.0, 1.2));
}

/// Angular rates errors: (RMS roll, pitch, yaw rates; RMS body rates p, q, r;
/// finite differences RMS (roll, pitch, yaw); 3σ consistency), deg/s
#[derive(Debug, Default)]
struct RateStats {
    rms_euler_deg_s: (f64, f64, f64),
    rms_body_deg_s: (f64, f64, f64),
    rms_finite_differences_deg_s: (f64, f64, f64),
    within_3_sigma: f64,
    mean_yaw_rate_deg_s: f64,
}

fn rate_stats(sim: &Simulator, run: &AttitudeRun, from_s: f64) -> RateStats {
    use crate::attitude::rates::body_rates;

    let (mut n, mut nfd, mut checks, mut within) = (0usize, 0usize, 0usize, 0usize);
    let mut euler2 = [0.0; 3];
    let mut body2 = [0.0; 3];
    let mut fd2 = [0.0; 3];
    let mut yaw_sum = 0.0;

    let mut previous: Option<(f64, [f64; 3])> = None;

    for (k, sol, truth_angles) in run.epochs.iter() {
        let t_s = *k as f64 * run.interval_s;

        let Some(sol) = sol else {
            previous = None;
            continue;
        };

        let truth_rates = sim.attitude_rate_truth_deg_s(*k);
        let angles = [sol.roll_deg.unwrap_or(0.0), sol.pitch_deg, sol.yaw_deg];

        // finite differences of the attitude (reference)
        if let Some((t_prev, prev)) = previous
            && t_s >= from_s
        {
            let dt = t_s - t_prev;
            let truth = [truth_rates.0, truth_rates.1, truth_rates.2];
            for axis in 0..3 {
                let fd = angle_error(angles[axis], prev[axis]) / dt;
                fd2[axis] += (fd - truth[axis]).powi(2);
            }
            nfd += 1;
        }
        previous = Some((t_s, angles));

        let Some(rates) = sol.rates.as_ref() else {
            continue;
        };

        if t_s < from_s {
            continue;
        }

        n += 1;
        yaw_sum += rates.yaw_rate_deg_s;

        let estimated = [
            rates.roll_rate_deg_s,
            Some(rates.pitch_rate_deg_s),
            Some(rates.yaw_rate_deg_s),
        ];
        let sigmas = [
            rates.sigma_deg_s.0,
            Some(rates.sigma_deg_s.1),
            Some(rates.sigma_deg_s.2),
        ];
        let truth = [truth_rates.0, truth_rates.1, truth_rates.2];

        for axis in 0..3 {
            if let (Some(e), Some(s)) = (estimated[axis], sigmas[axis]) {
                let err = e - truth[axis];
                euler2[axis] += err * err;
                checks += 1;
                if err.abs() <= 3.0 * s {
                    within += 1;
                }
            }
        }

        if let Some(body) = rates.body_rates_deg_s {
            let euler = Vector3::new(
                truth_angles.0.to_radians(),
                truth_angles.1.to_radians(),
                truth_angles.2.to_radians(),
            );
            let euler_rates = Vector3::new(
                truth_rates.0.to_radians(),
                truth_rates.1.to_radians(),
                truth_rates.2.to_radians(),
            );
            let expected = body_rates(&euler, &euler_rates).map(f64::to_degrees);
            for axis in 0..3 {
                body2[axis] += (body[axis] - expected[axis]).powi(2);
            }
        }
    }

    let nf = n.max(1) as f64;
    let nfd = nfd.max(1) as f64;
    let rms = |a: [f64; 3], n: f64| ((a[0] / n).sqrt(), (a[1] / n).sqrt(), (a[2] / n).sqrt());

    let stats = RateStats {
        rms_euler_deg_s: rms(euler2, nf),
        rms_body_deg_s: rms(body2, nf),
        rms_finite_differences_deg_s: rms(fd2, nfd),
        within_3_sigma: within as f64 / checks.max(1) as f64,
        mean_yaw_rate_deg_s: yaw_sum / nf,
    };

    println!("{} rates: {stats:?}", run.name);
    stats
}

/// Rate of turn of a ship (3°/s, level), 1 m array, 1 Hz: a smooth motion, low
/// process noise: ~0.08°/s (finite differences: 0.2 to 0.6°/s).
#[test]
fn attitude_rates_constant_turn() {
    let attitude = AttitudeProfile::Oscillating {
        yaw_deg: 0.0,
        yaw_rate_deg_s: 3.0,
        roll_amplitude_deg: 0.0,
        pitch_amplitude_deg: 0.0,
        period_s: 10.0,
    };

    let sim = Simulator::new(
        scenario("attitude_rates_turn", &square(1.0), attitude),
        frame(),
    );

    let mut cfg = AttitudeConfig::new(square(1.0));
    cfg.angular_acceleration_sigma_deg_s2 = 0.1;

    let run = run_attitude(&sim, cfg);
    let stats = rate_stats(&sim, &run, 60.0);

    assert!((stats.mean_yaw_rate_deg_s - 3.0).abs() < 0.02);
    assert!(
        stats.rms_euler_deg_s.2 < 0.1,
        "yaw rate {:?}",
        stats.rms_euler_deg_s
    );
    assert!(stats.rms_euler_deg_s.0 < 0.2 && stats.rms_euler_deg_s.1 < 0.2);
    assert!(
        stats.within_3_sigma > 0.98,
        "3σ {:.3}",
        stats.within_3_sigma
    );
}

/// Ship motion (roll ±15°, 8 s period, up to 12°/s) at 10 Hz, 2 m array: body
/// rates (gyroscope) within ~1°/s.
#[test]
fn attitude_rates_ship_motion() {
    let attitude = AttitudeProfile::Oscillating {
        yaw_deg: 270.0,
        yaw_rate_deg_s: 3.0,
        roll_amplitude_deg: 15.0,
        pitch_amplitude_deg: 5.0,
        period_s: 8.0,
    };

    let sim = Simulator::new(
        scenario("attitude_rates_ship", &square(2.0), attitude).with_duration(120.0, 0.1),
        frame(),
    );

    let run = run_attitude(&sim, AttitudeConfig::new(square(2.0)));
    let stats = rate_stats(&sim, &run, 10.0);

    let (r, p, y) = stats.rms_body_deg_s;
    let (fr, fp, fy) = stats.rms_finite_differences_deg_s;

    // better than finite differences of the attitude (2 to 4 times)
    assert!(r < 0.6 * fr && p < 0.6 * fp && y < 0.6 * fy, "{stats:?}");

    // ~10 % of the roll rate amplitude (12°/s): agile motion, 10°/s² process noise
    assert!(r < 2.0 && p < 1.5 && y < 1.0, "{stats:?}");
    assert!(
        stats.within_3_sigma > 0.97,
        "3σ {:.3}",
        stats.within_3_sigma
    );
}
