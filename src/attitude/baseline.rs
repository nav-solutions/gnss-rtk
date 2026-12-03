//! Short baseline estimation between two antennas (moving baseline RTK).
//!
//! Measurements: single differences (SD) between the slave and the master antenna,
//! for every satellite `s` tracked by both, on one carrier of wavelength `λ_s`:
//!
//! ```text
//! SD_P(s) = -e_s · b + c.δt                 + ε_P
//! SD_Φ(s) = -e_s · b + c.δt + λ_s . N_s     + ε_Φ
//! ```
//!
//! - `b`: baseline (slave - master, ECEF), `e_s`: master to satellite line of sight,
//! - `δt`: receiver clock difference (0 for a single multi antenna receiver),
//! - `N_s`: SD ambiguity (cycles): integer + receiver phase bias difference.
//!
//! On a short baseline, ionosphere, troposphere, satellite orbit and clock errors
//! cancel out. The clock difference cancels in the double differences (DD) with a
//! reference satellite `r` of the same constellation: `DD = D . SD`.
//!
//! Filter state: `[b, N_1 ... N_n]` (SD ambiguities, cycles). The baseline is
//! re-estimated at every epoch (any dynamics, the body may rotate), the ambiguities
//! are constant over continuous tracking. The DD ambiguities `a = D N` are
//! integers: they are resolved by LAMBDA. Among the best integer candidates,
//! the first one whose baseline length matches the known antenna separation is
//! retained (rigid body constraint), and validated by a ratio test with respect to
//! the next consistent candidate. Fixed ambiguities are held once confirmed over
//! consecutive epochs.
use nalgebra::{DMatrix, DVector, Matrix3, Vector3};

use crate::{navigation::ppp_ar::lambda::LambdaAR, prelude::SV};

use log::{debug, info};

/// Single difference measurement (slave - master) for one satellite
#[derive(Debug, Clone, Copy)]
pub(crate) struct SingleDifference {
    pub sv: SV,
    /// unit line of sight, master to satellite (ECEF)
    pub los: Vector3<f64>,
    pub elevation_deg: f64,
    pub wavelength_m: f64,
    pub code_m: f64,
    pub phase_m: f64,
    pub code_sigma_m: f64,
    pub phase_sigma_m: f64,
}

/// Baseline filter tuning
#[derive(Debug, Clone, Copy)]
pub(crate) struct BaselineTuning {
    pub prior_sigma_m: f64,
    pub ratio_threshold: f64,
    pub length_tolerance_m: f64,
    pub lambda_candidates: usize,
    pub hold_epochs: usize,
    pub outlier_sigmas: f64,
    pub min_satellites: usize,
}

/// Baseline estimate of one epoch
#[derive(Debug, Clone, Copy)]
pub(crate) struct BaselineEstimate {
    pub ecef_m: Vector3<f64>,
    pub covariance_m2: Matrix3<f64>,
    pub fixed: bool,
    pub ratio: Option<f64>,
    pub num_sv: usize,
}

/// Holding: DD ambiguity constraint standard deviation (cycles)
const HOLD_SIGMA_CYCLES: f64 = 1.0E-3;

/// Minimal phase outlier size, in cycles
const MIN_OUTLIER_CYCLES: f64 = 0.25;

/// Integer solution: (DD ambiguities, fixed baseline, covariance, ratio)
type FixedSolution = (DVector<f64>, Vector3<f64>, Matrix3<f64>, f64);

#[derive(Debug, Clone)]
pub(crate) struct BaselineFilter {
    /// known baseline length (m)
    length_m: f64,
    /// baseline estimate (ECEF m)
    b: Vector3<f64>,
    /// tracked satellites
    svs: Vec<SV>,
    /// SD ambiguities (cycles)
    n: DVector<f64>,
    /// state covariance [b, N]
    p: DMatrix<f64>,
    /// last validated fix, consecutive count
    last_fix: Option<(Vec<SV>, DVector<f64>)>,
    consecutive_fixes: usize,
}

/// DD design: (reference index, satellite index) pairs, one reference per constellation
fn double_differences(sd: &[SingleDifference]) -> Vec<(usize, usize)> {
    let mut pairs = Vec::new();
    let mut constellations = sd.iter().map(|s| s.sv.constellation).collect::<Vec<_>>();
    constellations.sort();
    constellations.dedup();

    for constellation in constellations {
        let members = sd
            .iter()
            .enumerate()
            .filter(|(_, s)| s.sv.constellation == constellation)
            .map(|(i, _)| i)
            .collect::<Vec<_>>();

        let Some(&reference) = members.iter().max_by(|a, b| {
            sd[**a]
                .elevation_deg
                .partial_cmp(&sd[**b].elevation_deg)
                .unwrap_or(std::cmp::Ordering::Equal)
        }) else {
            continue;
        };

        for &i in members.iter().filter(|i| **i != reference) {
            pairs.push((reference, i));
        }
    }

    pairs
}

/// Joseph form update, correlated measurements
fn kalman_update(
    x: &mut DVector<f64>,
    p: &mut DMatrix<f64>,
    h: &DMatrix<f64>,
    z: &DVector<f64>,
    r: &DMatrix<f64>,
) -> Option<()> {
    let s = h * &*p * h.transpose() + r;
    let k = &*p * h.transpose() * s.try_inverse()?;
    *x += &k * (z - h * &*x);

    let i_kh = DMatrix::<f64>::identity(x.nrows(), x.nrows()) - &k * h;
    *p = &i_kh * &*p * i_kh.transpose() + &k * r * k.transpose();
    *p = (&*p + p.transpose()) * 0.5;
    Some(())
}

impl BaselineFilter {
    pub fn new(length_m: f64) -> Self {
        Self {
            length_m,
            b: Vector3::zeros(),
            svs: Vec::new(),
            n: DVector::zeros(0),
            p: DMatrix::zeros(3, 3),
            last_fix: None,
            consecutive_fixes: 0,
        }
    }

    pub fn reset(&mut self) {
        *self = Self::new(self.length_m);
    }

    /// Initial SD ambiguity (cycles) and its variance: phase - code
    fn initial_ambiguity(sd: &SingleDifference) -> (f64, f64) {
        let n = (sd.phase_m - sd.code_m) / sd.wavelength_m;
        let var = (sd.code_sigma_m / sd.wavelength_m).powi(2) + 1.0;
        (n, var)
    }

    /// Satellites bookkeeping: lost satellites are removed, new ones initialized
    fn track(&mut self, sd: &[SingleDifference]) {
        let new = 3 + sd.len();

        let mut n = DVector::<f64>::zeros(sd.len());
        let mut p = DMatrix::<f64>::zeros(new, new);
        p.view_mut((0, 0), (3, 3))
            .copy_from(&self.p.view((0, 0), (3, 3)));

        let previous = sd
            .iter()
            .map(|s| self.svs.iter().position(|sv| *sv == s.sv).map(|i| 3 + i))
            .collect::<Vec<_>>();

        for (i, s) in sd.iter().enumerate() {
            match previous[i] {
                Some(k) => {
                    n[i] = self.n[k - 3];
                    for (j, other) in previous.iter().enumerate() {
                        if let Some(l) = other {
                            p[(3 + i, 3 + j)] = self.p[(k, *l)];
                        }
                    }
                    for c in 0..3 {
                        p[(3 + i, c)] = self.p[(k, c)];
                        p[(c, 3 + i)] = self.p[(c, k)];
                    }
                },
                None => {
                    let (n0, var) = Self::initial_ambiguity(s);
                    debug!("({}) - baseline: new ambiguity {n0:.3}", s.sv);
                    n[i] = n0;
                    p[(3 + i, 3 + i)] = var;
                },
            }
        }

        self.svs = sd.iter().map(|s| s.sv).collect();
        self.n = n;
        self.p = p;
    }

    /// Restarts one SD ambiguity (cycle slip, outlier)
    fn restart(sd: &SingleDifference, index: usize, x: &mut DVector<f64>, p: &mut DMatrix<f64>) {
        let (n0, var) = Self::initial_ambiguity(sd);
        let k = 3 + index;
        x[k] = n0;
        for j in 0..p.nrows() {
            p[(k, j)] = 0.0;
            p[(j, k)] = 0.0;
        }
        p[(k, k)] = var;
    }

    /// DD linear system: (H, z, R) for code then phase, number of phase rows
    fn system(
        sd: &[SingleDifference],
        pairs: &[(usize, usize)],
    ) -> (DMatrix<f64>, DVector<f64>, DMatrix<f64>, DMatrix<f64>) {
        let (m, ns) = (pairs.len(), sd.len());
        let nx = 3 + ns;

        // D: DD from SD
        let mut d = DMatrix::<f64>::zeros(m, ns);
        for (row, (r, s)) in pairs.iter().enumerate() {
            d[(row, *s)] = 1.0;
            d[(row, *r)] = -1.0;
        }

        // SD design and observations
        let mut h_code = DMatrix::<f64>::zeros(ns, nx);
        let mut h_phase = DMatrix::<f64>::zeros(ns, nx);
        let mut y_code = DVector::<f64>::zeros(ns);
        let mut y_phase = DVector::<f64>::zeros(ns);
        let mut r_code = DMatrix::<f64>::zeros(ns, ns);
        let mut r_phase = DMatrix::<f64>::zeros(ns, ns);

        for (i, s) in sd.iter().enumerate() {
            for c in 0..3 {
                h_code[(i, c)] = -s.los[c];
                h_phase[(i, c)] = -s.los[c];
            }
            h_phase[(i, 3 + i)] = s.wavelength_m;
            y_code[i] = s.code_m;
            y_phase[i] = s.phase_m;
            r_code[(i, i)] = s.code_sigma_m.powi(2);
            r_phase[(i, i)] = s.phase_sigma_m.powi(2);
        }

        let mut h = DMatrix::<f64>::zeros(2 * m, nx);
        let mut z = DVector::<f64>::zeros(2 * m);
        let mut r = DMatrix::<f64>::zeros(2 * m, 2 * m);

        h.view_mut((0, 0), (m, nx)).copy_from(&(&d * h_code));
        h.view_mut((m, 0), (m, nx)).copy_from(&(&d * h_phase));
        z.rows_mut(0, m).copy_from(&(&d * y_code));
        z.rows_mut(m, m).copy_from(&(&d * y_phase));
        r.view_mut((0, 0), (m, m))
            .copy_from(&(&d * r_code * d.transpose()));
        r.view_mut((m, m), (m, m))
            .copy_from(&(&d * r_phase * d.transpose()));

        (h, z, r, d)
    }

    /// Largest normalized phase post fit residual: (row, normalized, cycles)
    fn worst_phase_residual(
        x: &DVector<f64>,
        h: &DMatrix<f64>,
        z: &DVector<f64>,
        r: &DMatrix<f64>,
        m: usize,
        sd: &[SingleDifference],
        pairs: &[(usize, usize)],
    ) -> (f64, f64) {
        let residuals = z - h * x;

        (0..m)
            .map(|row| {
                let v = residuals[m + row];
                let lambda = sd[pairs[row].1].wavelength_m;
                (v.abs() / r[(m + row, m + row)].sqrt(), v.abs() / lambda)
            })
            .fold(
                (0.0, 0.0),
                |acc, item| if item.0 > acc.0 { item } else { acc },
            )
    }

    /// Processes one epoch
    pub fn update(
        &mut self,
        sd: &[SingleDifference],
        tuning: &BaselineTuning,
    ) -> Option<BaselineEstimate> {
        if sd.len() < tuning.min_satellites {
            debug!("baseline: {} satellites only", sd.len());
            return None;
        }

        let pairs = double_differences(sd);
        let m = pairs.len();

        if m < 3 {
            return None;
        }

        self.track(sd);

        // kinematic baseline: new prior at every epoch
        let prior_var = tuning.prior_sigma_m.powi(2);
        for i in 0..3 {
            for j in 0..self.p.ncols() {
                self.p[(i, j)] = 0.0;
                self.p[(j, i)] = 0.0;
            }
            self.p[(i, i)] = prior_var;
        }

        let (h, z, r, d) = Self::system(sd, &pairs);

        let mut x0 = DVector::<f64>::zeros(3 + sd.len());
        x0.rows_mut(0, 3).copy_from(&self.b);
        x0.rows_mut(3, sd.len()).copy_from(&self.n);
        let mut p0 = self.p.clone();

        // fault detection and exclusion (cycle slips): restart the ambiguity
        // that best explains the largest inconsistency
        let mut x;
        let mut p;
        let mut iteration = 0;

        loop {
            x = x0.clone();
            p = p0.clone();
            kalman_update(&mut x, &mut p, &h, &z, &r)?;

            let (worst, cycles) = Self::worst_phase_residual(&x, &h, &z, &r, m, sd, &pairs);

            if worst < tuning.outlier_sigmas || cycles < MIN_OUTLIER_CYCLES || iteration >= 3 {
                break;
            }

            let mut best: Option<(usize, f64)> = None;

            for candidate in 0..sd.len() {
                let mut xc = x0.clone();
                let mut pc = p0.clone();
                Self::restart(&sd[candidate], candidate, &mut xc, &mut pc);

                if kalman_update(&mut xc, &mut pc, &h, &z, &r).is_none() {
                    continue;
                }

                let (w, _) = Self::worst_phase_residual(&xc, &h, &z, &r, m, sd, &pairs);
                if best.is_none_or(|(_, b)| w < b) {
                    best = Some((candidate, w));
                }
            }

            let (index, _) = best?;
            info!(
                "({}) - baseline: phase inconsistency, ambiguity restarted",
                sd[index].sv
            );
            Self::restart(&sd[index], index, &mut x0, &mut p0);

            self.last_fix = None;
            self.consecutive_fixes = 0;
            iteration += 1;
        }

        // float solution
        self.b = Vector3::new(x[0], x[1], x[2]);
        self.n = x.rows(3, sd.len()).into_owned();
        self.p = p;

        let mut estimate = BaselineEstimate {
            ecef_m: self.b,
            covariance_m2: self.p.fixed_view::<3, 3>(0, 0).into_owned(),
            fixed: false,
            ratio: None,
            num_sv: sd.len(),
        };

        // integer ambiguity resolution
        if let Some((a_fixed, b_fixed, p_fixed, ratio)) = self.resolve(&d, tuning) {
            estimate.ratio = Some(ratio);

            if ratio >= tuning.ratio_threshold {
                estimate.ecef_m = b_fixed;
                estimate.covariance_m2 = p_fixed;
                estimate.fixed = true;

                let same = self
                    .last_fix
                    .as_ref()
                    .is_some_and(|(svs, a)| *svs == self.svs && *a == a_fixed);

                self.consecutive_fixes = if same { self.consecutive_fixes + 1 } else { 1 };
                self.last_fix = Some((self.svs.clone(), a_fixed.clone()));

                if self.consecutive_fixes >= tuning.hold_epochs {
                    self.hold(&d, &a_fixed);
                }
            } else {
                self.consecutive_fixes = 0;
            }
        }

        Some(estimate)
    }

    /// Integer resolution: (DD ambiguities, fixed baseline, covariance, ratio)
    fn resolve(&self, d: &DMatrix<f64>, tuning: &BaselineTuning) -> Option<FixedSolution> {
        let ns = self.svs.len();
        let m = d.nrows();

        let p_nn = self.p.view((3, 3), (ns, ns));
        let p_bn = self.p.view((0, 3), (3, ns));

        let a_float = d * &self.n;
        let q = d * p_nn * d.transpose();
        let q = (&q + q.transpose()) * 0.5;
        let p_ba = p_bn * d.transpose();

        let q_inv = q.clone().try_inverse()?;
        let gain = &p_ba * &q_inv;

        let p_b_fixed = self.p.fixed_view::<3, 3>(0, 0) - &gain * p_ba.transpose();
        let p_b_fixed = Matrix3::from_iterator(p_b_fixed.iter().copied());

        let x = DMatrix::from_column_slice(m, 1, a_float.as_slice());
        let (candidates, norms) = LambdaAR::run(m, tuning.lambda_candidates.max(2), &x, &q).ok()?;

        // rigid body: the fixed baseline must have the known length
        let mut consistent = Vec::with_capacity(2);

        for k in 0..candidates.ncols() {
            let a = candidates.column(k).into_owned();
            let correction = &gain * (&a_float - &a);
            let b = self.b - Vector3::new(correction[0], correction[1], correction[2]);

            let length = b.norm();
            let direction = b / length.max(1.0E-9);
            let length_sigma = (direction.transpose() * p_b_fixed * direction)[(0, 0)]
                .max(0.0)
                .sqrt();

            let tolerance = tuning.length_tolerance_m.max(4.0 * length_sigma);

            if (length - self.length_m).abs() <= tolerance {
                consistent.push((a, b, norms[k]));
                if consistent.len() == 2 {
                    break;
                }
            }
        }

        let (a, b, s1) = consistent.first().cloned()?;

        // ratio: next consistent candidate, or (lower bound) the last candidate
        let s2 = consistent
            .get(1)
            .map(|(_, _, s)| *s)
            .unwrap_or(norms[norms.nrows() - 1]);

        let ratio = if s1 <= 0.0 { f64::INFINITY } else { s2 / s1 };

        debug!(
            "baseline: fixed candidate |b|={:.4} m ratio={ratio:.2}",
            b.norm()
        );

        Some((a, b, p_b_fixed, ratio))
    }

    /// Holds the fixed DD ambiguities (strong pseudo measurements)
    fn hold(&mut self, d: &DMatrix<f64>, a_fixed: &DVector<f64>) {
        let (m, ns) = (d.nrows(), self.svs.len());

        let mut h = DMatrix::<f64>::zeros(m, 3 + ns);
        h.view_mut((0, 3), (m, ns)).copy_from(d);

        let r = DMatrix::<f64>::identity(m, m) * HOLD_SIGMA_CYCLES.powi(2);

        let mut x = DVector::<f64>::zeros(3 + ns);
        x.rows_mut(0, 3).copy_from(&self.b);
        x.rows_mut(3, ns).copy_from(&self.n);

        if kalman_update(&mut x, &mut self.p, &h, a_fixed, &r).is_some() {
            self.b = Vector3::new(x[0], x[1], x[2]);
            self.n = x.rows(3, ns).into_owned();
        }
    }
}
