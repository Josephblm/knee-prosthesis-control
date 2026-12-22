# Knee prosthesis control

Simulation of a bionic knee prosthesis controller, going from classical optimal control (LQR) to data-driven predictive control (DeePC). Each version adds one layer of realism on top of the previous one.

Joseph Belamich, Mechanical Engineering at EPFL, exchange student at HKUST (2026-2027).

## Contents

| Folder | What it holds |
|---|---|
| `matlab/` | `knee_prosthesis.m`: linear knee model with LQR, a PID baseline, sensor noise, a Kalman filter and a variable-stiffness variant |
| `python/` | `knee_deepc.py`: nonlinear knee model with LQR, MPC and DeePC compared on the same task |
| `figures/` | Output plots of both scripts |

## Python: LQR vs MPC vs DeePC

The knee is a rotational mass-spring-damper with gravity and a torque limit:

$$I\ddot\theta = -m g l \sin\theta - b\dot\theta - k\theta + u,\qquad |u|\le u_{max}$$

| Parameter | Value |
|---|---|
| Shank mass m | 4.0 kg |
| Distance to centre of mass l | 0.25 m |
| Inertia I = m l² | 0.25 kg·m² |
| Damping b | 0.8 N·m·s/rad |
| Stiffness k | 15.0 N·m/rad |
| Torque limit u_max | ±8 N·m |

The reference is a 15° sinusoid at 1 Hz.

| Controller | RMS error | Max error | Needs a model |
|---|---|---|---|
| LQR (linearised) | 3.83° | 7.71° | yes |
| MPC (linear model) | 0.52° | 2.54° | yes |
| DeePC | 2.13° | 7.75° | no, data only |

DeePC cuts the RMS error by 44% compared with LQR without using any physical model. MPC is still better, since it is given the model.

![LQR vs MPC vs DeePC](figures/python/deepc_vs_mpc_vs_lqr.png)

### How DeePC is used here

DeePC (Coulson, Lygeros and Dörfler, 2019) replaces the model with a Hankel matrix built from recorded input-output data. At each step it looks for a combination of recorded trajectories that matches the recent past, then optimises the next inputs on that basis.

The knee is nonlinear, so only the 600 Hankel columns closest to the current state (out of 5943) are used at each step. This keeps the behaviour locally linear. The cost is

$$\min_g\; Q\lVert H_{yf}g-r\rVert^2 + R\lVert H_{uf}g\rVert^2 + \lambda_g\lVert g\rVert^2 + \lambda_y\lVert [H_{up};H_{yp}]g-[u_{ini};y_{ini}]\rVert^2$$

and it is solved as a linear system, with no QP solver.

Data is collected in open loop. A feed-forward torque keeps the knee near the reference without saturating, and a 20-frequency multi-sine (0.5 to 20 Hz, ±1.5 N·m) is added so the data is rich enough for the Hankel matrix to be well conditioned (Willems et al., 2005).

| Parameter | Value |
|---|---|
| Dataset size | 6000 samples |
| Past window | 8 steps |
| Prediction horizon | 50 steps (250 ms) |
| Tracking weight Q | 150000 |
| Control weight R | 0.01 |
| λ_g | 9 |
| λ_y | 60 |
| Neighbourhood size | 600 columns |

The weights were tuned by coordinate descent followed by a full sweep.

Run it with:

```
pip install -r requirements.txt
python python/knee_deepc.py
```

It takes about 10 seconds and rewrites the figure in `figures/python/`.

## MATLAB: LQR, PID, noise and Kalman filter

This script uses a simpler linear model (I = 0.5 kg·m², b = 2.0 N·m·s/rad, k = 10 N·m/rad) and a 60° flexion during one gait cycle. It is a separate model from the Python one, so the numbers of the two scripts cannot be compared directly.

| Figure | Content |
|---|---|
| `01_open_loop.png` | Knee without a controller |
| `02_lqr_tracking.png` | Angle, velocity and motor torque with LQR |
| `03_with_vs_without_lqr.png` | Same reference with and without control |
| `04_gait_cycles.png` | Four consecutive gait cycles |
| `05_sensor_noise.png` | LQR with noisy sensors |
| `06_variable_stiffness.png` | Stiffness changing over the gait phase |
| `07_lqr_vs_pid.png` | LQR against a PID baseline |
| `08_animation_frame.png` | One frame of the leg animation |
| `09_kalman_filter.png` | State estimation with a Kalman filter |

The PID baseline in `07_lqr_vs_pid.png` lags the reference by a large margin, so it is a weak baseline and not a fair measure of how much better LQR is.

![LQR tracking](figures/matlab/02_lqr_tracking.png)

## References

- Coulson, J., Lygeros, J., Dörfler, F. (2019). Data-Enabled Predictive Control: In the Shallows of the DeePC. [arXiv:1811.05890](https://arxiv.org/abs/1811.05890)
- Willems, J. C., Rapisarda, P., Markovsky, I., De Moor, B. (2005). A note on persistency of excitation. Systems & Control Letters, 54(4), 325-329.
- Hogan, N. (1985). Impedance control: an approach to manipulation. ASME Journal of Dynamic Systems, Measurement, and Control.
