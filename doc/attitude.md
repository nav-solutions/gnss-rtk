Attitude determination (multi antenna)
======================================

`AttitudeSolver` estimates the roll, pitch and yaw of a rigid body carrying several
GNSS antennas: the three angles an IMU provides, without drift, at the GNSS rate.

Geometry
--------

- Master antenna: origin of the body frame (Forward, Right, Down).
- Slave antenna `j`: lever arm `b_j` (body frame, measured once).
- Baseline `r_j`: vector master to slave in the local North East Down frame.
- Rigid body: `r_j = R b_j`, `R = Rz(ψ) Ry(θ) Rx(φ)` (body to NED).

One baseline gives yaw and pitch (the rotation around the baseline is invisible),
two non collinear baselines give the three angles, more bring redundancy.

Baselines: moving baseline RTK
------------------------------

Single differences between slave and master, for satellite `s` (wavelength `λ_s`,
line of sight `e_s`):

```text
SD_P(s) = -e_s . r + c.δt              + ε_P
SD_Φ(s) = -e_s . r + c.δt + λ_s . N_s  + ε_Φ
```

On a baseline of a few meters, the satellite orbit and clock errors, the ionosphere
and the troposphere cancel out. Double differences with a reference satellite per
constellation remove the receiver clock difference `δt`:

```text
DD_Φ(s, ref) = -(e_s - e_ref) . r + λ (N_s - N_ref) + ε
```

Filter state: `[r, N_1 ... N_n]` (single difference ambiguities, cycles).

1. The baseline is re-estimated at every epoch (any dynamics), the ambiguities are
   constant during continuous tracking (initialized with `(SD_Φ - SD_P) / λ`).
2. Kalman update with the code and phase double differences and their correlations
   (`D Σ Dᵀ`).
3. Cycle slips: a phase residual larger than 5σ restarts the ambiguity that best
   explains it (exclusion test on every satellite).
4. Integer resolution: the double difference ambiguities `a = D N` and their
   covariance `D P_NN Dᵀ` go through LAMBDA. The fixed baseline of a candidate is
   `r(a) = r̂ - P_ra P_aa⁻¹ (â - a)`. Rigid body constraint: the first candidate whose
   baseline length matches `|b_j|` (within 2 cm or 4σ) is retained, the ratio test is
   computed with the next consistent candidate (threshold 3).
5. Hold: after 3 identical consecutive fixes, the integers are applied as strong
   pseudo measurements.

Separate receivers: the clock difference `δt` (from the code) delays the slave
measurements; the satellite motion `ρ̇_s δt` is compensated. The receiver motion is
not: the receivers must be synchronized.

Attitude: Wahba's problem
-------------------------

```text
min  Σ_j (r_j - R b_j)ᵀ Σ_j⁻¹ (r_j - R b_j)
```

1. SVD of `B = Σ w_j r_j b_jᵀ = U S Vᵀ`: `R = U diag(1, 1, det U det V) Vᵀ` (Markley).
2. Gauss-Newton on (φ, θ, ψ) with the full baseline covariances.
3. Covariance `(Hᵀ W H)⁻¹`, `H = ∂(R b_j) / ∂(φ, θ, ψ)`.

Accuracy
--------

`σ_angle ≈ σ_baseline / L`. Yaw uses the horizontal baseline accuracy, roll and pitch
the vertical one (2 to 3 times worse). Simulation (geodetic receivers, GPS + Galileo,
1 Hz, single epoch baselines):

| Array        | Yaw RMS | Roll / pitch RMS | Time to fix |
|--------------|---------|------------------|-------------|
| 0.5 m square | 0.32°   | 0.83°            | 1st epoch   |
| 1 m square   | 0.15°   | 0.42°            | 1st epoch   |
| 2 m square   | 0.08°   | 0.21°            | 1st epoch   |
| 2 m, low cost receivers | 0.25° | 0.70°   | 11 s        |

Separate the antennas as much as the structure allows.

Next steps
----------

- Validation on real data (multi antenna recordings).
- Joint resolution of all the baselines in the attitude domain (constrained LAMBDA):
  faster and more robust fixing with low cost receivers.
- Attitude filter (angular rates), fusion with an IMU.
- Antenna phase center offsets / variations, multipath (dominant errors in practice).
