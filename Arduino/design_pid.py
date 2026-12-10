"""
MP5 Pendulum Rig - Discrete 2-DOF PI-D Controller Design & Verification
=======================================================================
Designs and verifies a brand-new discrete-time 2-DOF PI-D controller from
scratch for the verified Chapter 4.4 state-space model of the MP5 rig.

Key Design Rationale:
  1. The plant is already Type 1 (contains 1/s from lead-screw position) and
     has a lightly damped pendulum resonance at w_n = 5.585 rad/s (zeta = 0.130).
  2. Pure P/PD (Ki = 0) gives excellent nominal margins and zero overshoot,
     but stalls inside the +/-0.83 V Coulomb friction deadband with ~1.7-1.8 deg
     steady-state error (violating the <= +/-1 deg requirement).
  3. Naive 1-DOF PI (b = 1) on a Type-1 plant creates a slow pole-zero dipole
     (settling time > 20 s) or excessive overshoot.
  4. A 2-DOF PI-D with proportional setpoint weighting b = 0.70 (and Kd = 0,
     leaving a filtered derivative-on-measurement slot Tf = 0.10 s with Kd >= 0)
     eliminates the slow dipole, achieves GM = 8.57 dB (>= 8 dB), PM = 71.5 deg
     (>= 55 deg), tr = 4.16 s (<= 5 s), ts = 6.67 s (<= 10 s), OS = 0.23 deg
     (1.41%, <= 1 deg), peak |u| = 5.46 V (<< 24 V), zero steady-state error
     under +/-0.83 V Coulomb friction & 0.5 rad/s^2 torque disturbance, minimal
     noise sensitivity, and strong robustness to unmodeled inertial coupling
     (y_b = 0.10 m and 0.15 m).

Zero external dependencies (pure Python 3 standard library).
"""

import argparse
import cmath
import math
import os
import random

# =============================================================================
# 1. Verified Plant Model (Chapter 4.4)
# =============================================================================
# State: [x, x_dot, theta, theta_dot]^T  (deviations from x0=0.0799 m, theta0=0)
# Input: u [V], Output: y = theta [rad]
A_NOM = [
    [0.0,     1.0,      0.0,      0.0],
    [0.0,   -12.3244,   0.0,      0.0],
    [0.0,     0.0,      0.0,      1.0],
    [96.5960, 0.0,    -31.1962,  -1.4528],
]
B_NOM = [0.0, 0.0851, 0.0, 0.0]
C_NOM = [0.0, 0.0, 1.0, 0.0]

# Physical parameters (Chapter 4.4) for inertial-coupling robustness check
M_B = 5.540              # kg, sliding block mass
G_ACC = 9.81             # m/s^2
I_0 = 0.56263            # kg*m^2, rotational inertia at equilibrium
M_EFF = 1868.9371        # kg, effective translational mass
B_TOT = M_EFF * 12.3244  # N*s/m
F_U = M_EFF * 0.0851     # N/V
K_THETA = I_0 * 31.1962  # N*m/rad
B_THETA = I_0 * 1.4528   # N*m*s/rad

X_0_MM = 79.9            # mm, equilibrium block position
RAIL_MIN_DEV_MM = -158.0 # mm (-78 mm - 80 mm)
RAIL_MAX_DEV_MM = +118.0 # mm (+198 mm - 80 mm)

TS = 0.01                # s (100 Hz sampling)
U_MAX = 24.0             # V (supply / actuator saturation)
ADC_LSB_DEG = 340.0 / 1024.0  # 0.3320 deg/LSB (Bourns 6537/6538 on 10-bit ADC)
NOISE_STD_DEG = 0.12     # deg, sensor noise std
SIGMA_THETA_DEG = 70.63 * 1.69e-3  # 0.119365 deg, Ch. 5.3 measured pot noise std (eq:noise_std)
COULOMB_V = 0.83         # V, running Coulomb friction / deadband
DIST_ACCEL = 0.50        # rad/s^2, step/pulse torque disturbance in theta_ddot

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi

# =============================================================================
# 2. Selected Discrete 2-DOF PI-D Controller Parameters
# =============================================================================
CTRL = {
    "Kp": 27.0,          # V/rad  (= 0.471239 V/deg)
    "Ki": 4.0,           # V/(rad*s) (= 0.069813 V/(deg*s))
    "Kd": 0.0,           # V*s/rad (>= 0; 0 avoids resonant peak & ADC noise amplification)
    "Tf": 0.10,          # s, first-order derivative filter time constant (if Kd > 0)
    "b":  0.70,          # proportional setpoint weight (2-DOF)
    "Ts": TS,            # 0.01 s
    "u_max": U_MAX,      # 24.0 V (conditional clamping anti-windup)
}


# =============================================================================
# 3. Pure-Python Linear Algebra & Discrete Control Primitives
# =============================================================================
def mat_mul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def mat_add(A, B, scale_b=1.0):
    return [[A[i][j] + scale_b * B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_eye(n):
    return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]


def mat_scale(A, s):
    return [[A[i][j] * s for j in range(len(A[0]))] for i in range(len(A))]


def mat_inf_norm(A):
    return max(sum(abs(x) for x in row) for row in A)


def mat_expm(M):
    """Matrix exponential via scaling and squaring with 18th-order Taylor series."""
    n = len(M)
    norm = mat_inf_norm(M)
    s = max(0, int(math.ceil(math.log2(max(norm, 1e-12)))) + 2)
    A = mat_scale(M, 1.0 / (2 ** s))
    res = mat_eye(n)
    term = mat_eye(n)
    for k in range(1, 19):
        term = mat_scale(mat_mul(term, A), 1.0 / k)
        res = mat_add(res, term)
    for _ in range(s):
        res = mat_mul(res, res)
    return res


def c2d_zoh(A, B, Ts):
    """Exact Zero-Order Hold discretization of continuous (A, B) at Ts."""
    n = len(A)
    aug = [[0.0] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        for j in range(n):
            aug[i][j] = A[i][j] * Ts
        aug[i][n] = B[i] * Ts
    E = mat_expm(aug)
    Phi = [row[:n] for row in E[:n]]
    Gamma = [E[i][n] for i in range(n)]
    return Phi, Gamma


def solve_complex(A, b):
    n = len(b)
    M = [[complex(A[i][j]) for j in range(n)] + [complex(b[i])] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        for r in range(col + 1, n):
            factor = M[r][col] / diag
            for c in range(col, n + 1):
                M[r][c] -= factor * M[col][c]
    x = [0j] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n] - sum(M[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / M[r][r]
    return x


def charpoly(A):
    """Characteristic polynomial [1, c1, ..., cn] via Faddeev-LeVerrier."""
    n = len(A)
    coeffs = [1.0]
    B = mat_eye(n)
    for k in range(1, n + 1):
        AB = mat_mul(A, B)
        tr = sum(AB[i][i] for i in range(n))
        ck = -tr / k
        coeffs.append(ck)
        if k < n:
            B = mat_add(AB, mat_eye(n), ck)
    return coeffs


def poly_eval_deriv(coeffs, z):
    p = complex(coeffs[0])
    dp = 0j
    for c in coeffs[1:]:
        dp = dp * z + p
        p = p * z + c
    return p, dp


def poly_roots(coeffs, max_iter=600, tol=1e-13):
    """Find all complex roots of monic polynomial via Aberth-Ehrlich method."""
    n = len(coeffs) - 1
    if n == 0:
        return []
    R = 1.0 + max(abs(c) for c in coeffs[1:])
    roots = [
        (0.5 * R) * cmath.exp(1j * (2.0 * math.pi * k / n + 0.12345))
        for k in range(n)
    ]
    for _ in range(max_iter):
        max_step = 0.0
        for i in range(n):
            p, dp = poly_eval_deriv(coeffs, roots[i])
            if abs(p) < tol:
                continue
            newton = p / dp if abs(dp) > 1e-30 else p
            denom = 1.0 - newton * sum(
                1.0 / (roots[i] - roots[j]) for j in range(n) if j != i
            )
            step = newton / denom if abs(denom) > 1e-30 else newton
            roots[i] -= step
            max_step = max(max_step, abs(step))
        if max_step < tol:
            break
    return sorted(roots, key=lambda z: (-abs(z), -z.real, -z.imag))


def eigenvalues(A):
    return poly_roots(charpoly(A))


def build_coupled_plant(y_b):
    """
    Exact linearized plant (A, B) including the unmodeled inertial coupling
    -m_b*y_b*x_ddot in theta EOM and -m_b*y_b*theta_ddot in x EOM.
    Introduces imaginary-axis transmission zeros at s = +/- j*sqrt(g/y_b).
    """
    m12 = -M_B * y_b
    det = M_EFF * I_0 - m12 * m12
    inv00, inv01 = I_0 / det, -m12 / det
    inv10, inv11 = -m12 / det, M_EFF / det
    mg = M_B * G_ACC
    A = [
        [0.0, 1.0, 0.0, 0.0],
        [inv01 * mg, -inv00 * B_TOT, -inv01 * K_THETA, -inv01 * B_THETA],
        [0.0, 0.0, 0.0, 1.0],
        [inv11 * mg, -inv10 * B_TOT, -inv11 * K_THETA, -inv11 * B_THETA],
    ]
    B = [0.0, inv00 * F_U, 0.0, inv10 * F_U]
    return A, B


# =============================================================================
# 4. Exact Discrete Closed-Loop Poles & Frequency-Domain Margins
# =============================================================================
def closed_loop_matrix(Phi, Gamma, C, Kp, Ki, Kd, Tf, Ts=TS):
    """
    Exact discrete closed-loop state matrix (linear regime, r = 0).
    Note: setpoint weight b only enters the reference path, not stability/poles.
    """
    use_i = (Ki > 0.0)
    use_d = (Kd > 0.0)
    alpha_d = Tf / (Tf + Ts) if (use_d and Tf > 0) else 0.0
    beta_d = Kd / (Tf + Ts) if use_d else 0.0

    # Minimal realization: [x(4), I_k (if Ki>0), D_{k-1} & y_{k-1} (if Kd>0)]
    n = 4 + (1 if use_i else 0) + (2 if use_d else 0)
    Acl = [[0.0] * n for _ in range(n)]

    idx_I = 4 if use_i else None
    idx_Dm1 = (5 if use_i else 4) if use_d else None
    idx_ym1 = (6 if use_i else 5) if use_d else None

    Ku = [0.0] * n
    for j in range(4):
        Ku[j] = -(Kp + beta_d) * C[j]
    if use_i:
        Ku[idx_I] = 1.0
    if use_d:
        Ku[idx_Dm1] = alpha_d
        Ku[idx_ym1] = beta_d

    for i in range(4):
        for j in range(4):
            Acl[i][j] = Phi[i][j] + Gamma[i] * Ku[j]
        for j in range(4, n):
            Acl[i][j] = Gamma[i] * Ku[j]

    if use_i:
        for j in range(4):
            Acl[idx_I][j] = -Ki * Ts * C[j]
        Acl[idx_I][idx_I] = 1.0

    if use_d:
        for j in range(4):
            Acl[idx_Dm1][j] = -beta_d * C[j]
        Acl[idx_Dm1][idx_Dm1] = alpha_d
        Acl[idx_Dm1][idx_ym1] = beta_d
        for j in range(4):
            Acl[idx_ym1][j] = C[j]

    return Acl


def plant_freq_resp(Phi, Gamma, C, w, Ts=TS):
    z = cmath.exp(1j * w * Ts)
    n = len(Phi)
    M = [[(z if i == j else 0j) - Phi[i][j] for j in range(n)] for i in range(n)]
    x = solve_complex(M, Gamma)
    return sum(C[i] * x[i] for i in range(n))


def loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, w, Ts=TS):
    z = cmath.exp(1j * w * Ts)
    G = plant_freq_resp(Phi, Gamma, C, w, Ts)
    C_fb = complex(Kp)
    if Ki > 0.0:
        C_fb += (Ki * Ts) / (z - 1.0)
    if Kd > 0.0:
        alpha_d = Tf / (Tf + Ts) if Tf > 0 else 0.0
        beta_d = Kd / (Tf + Ts)
        C_fb += beta_d * (z - 1.0) / (z - alpha_d)
    return C_fb * G


def closed_loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, b, w, Ts=TS):
    z = cmath.exp(1j * w * Ts)
    G = plant_freq_resp(Phi, Gamma, C, w, Ts)
    C_ff = complex(b * Kp) + ((Ki * Ts) / (z - 1.0) if Ki > 0.0 else 0j)
    C_fb = complex(Kp) + ((Ki * Ts) / (z - 1.0) if Ki > 0.0 else 0j)
    if Kd > 0.0:
        alpha_d = Tf / (Tf + Ts) if Tf > 0 else 0.0
        beta_d = Kd / (Tf + Ts)
        C_fb += beta_d * (z - 1.0) / (z - alpha_d)
    return (C_ff * G) / (1.0 + C_fb * G)


def compute_margins_and_bw(Phi, Gamma, C, Kp, Ki, Kd, Tf, b=1.0, Ts=TS):
    N = 1500
    w_min, w_max = 0.005, math.pi / Ts * 0.95
    ws = [w_min * (w_max / w_min) ** (i / (N - 1)) for i in range(N)]

    mags = [abs(loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, w, Ts)) for w in ws]

    # Gain crossover -> PM
    pm_min = 999.0
    w_gc_best = None
    for i in range(N - 1):
        if (mags[i] - 1.0) * (mags[i + 1] - 1.0) <= 0.0 and mags[i] != mags[i + 1]:
            lo, hi = ws[i], ws[i + 1]
            for _ in range(32):
                mid = 0.5 * (lo + hi)
                Lm = abs(loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, mid, Ts))
                if (mags[i] - 1.0) * (Lm - 1.0) <= 0.0:
                    hi = mid
                else:
                    lo = mid
            w_c = 0.5 * (lo + hi)
            L_c = loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, w_c, Ts)
            pm = 180.0 + math.degrees(cmath.phase(L_c))
            if pm > 180.0:
                pm -= 360.0
            if pm < pm_min:
                pm_min = pm
                w_gc_best = w_c

    # Phase crossover -> GM
    gm_min_db = 999.0
    w_pc_best = None
    prev_L = loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, ws[0], Ts)
    for i in range(1, N):
        cur_L = loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, ws[i], Ts)
        if prev_L.imag * cur_L.imag <= 0.0 and (prev_L.real < 0.0 and cur_L.real < 0.0):
            lo, hi = ws[i - 1], ws[i]
            im_lo = prev_L.imag
            for _ in range(32):
                mid = 0.5 * (lo + hi)
                Lm = loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, mid, Ts)
                if im_lo * Lm.imag <= 0.0:
                    hi = mid
                else:
                    lo = mid
                    im_lo = Lm.imag
            w_p = 0.5 * (lo + hi)
            L_p = loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, w_p, Ts)
            gm_db = -20.0 * math.log10(max(abs(L_p), 1e-12))
            if gm_db < gm_min_db:
                gm_min_db = gm_db
                w_pc_best = w_p
        prev_L = cur_L

    # Closed-loop -3 dB bandwidth
    T0 = abs(closed_loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, b, 1e-4, Ts))
    target = T0 / math.sqrt(2.0)
    w_bw = None
    prev_t = abs(closed_loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, b, ws[0], Ts))
    for i in range(1, N):
        cur_t = abs(closed_loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, b, ws[i], Ts))
        if prev_t >= target >= cur_t:
            lo, hi = ws[i - 1], ws[i]
            for _ in range(32):
                mid = 0.5 * (lo + hi)
                tm = abs(closed_loop_freq_resp(Phi, Gamma, C, Kp, Ki, Kd, Tf, b, mid, Ts))
                if tm >= target:
                    lo = mid
                else:
                    hi = mid
            w_bw = 0.5 * (lo + hi)
            break
        prev_t = cur_t

    return gm_min_db, pm_min, w_gc_best, w_pc_best, w_bw


# =============================================================================
# 5. Nonlinear Discrete-Time Simulator (RK4 Plant + Exact Arduino PI-D Loop)
# =============================================================================
def simulate(
    A, B, Kp, Ki, Kd, Tf, b=1.0,
    r_deg=16.0,
    t_end=20.0,
    Ts=TS,
    u_max=U_MAX,
    coulomb_v=0.0,
    dist_time=None,
    dist_val=0.0,
    dist_duration=None,
    adc_lsb_deg=0.0,
    noise_std_deg=0.0,
    meas_lpf_tf=0.0,
    t_step=0.0,
    seed=42,
):
    rng = random.Random(seed)
    n_steps = int(round(t_end / Ts))
    substeps = 5  # dt = 2 ms RK4 integration
    dt = Ts / substeps

    alpha_d = Tf / (Tf + Ts) if (Kd > 0.0 and Tf > 0.0) else 0.0
    beta_d = Kd / (Tf + Ts) if Kd > 0.0 else 0.0
    alpha_m = meas_lpf_tf / (meas_lpf_tf + Ts) if meas_lpf_tf > 0.0 else 0.0

    r_rad_final = r_deg * DEG2RAD
    x = [0.0, 0.0, 0.0, 0.0]
    I_state = 0.0
    D_prev = 0.0
    y_prev = 0.0
    y_filt = 0.0

    t_log, y_log, x_log, u_log = [], [], [], []

    def plant_deriv(st, u_cmd, d_theta):
        if coulomb_v > 0.0:
            v_block = st[1]
            if abs(v_block) > 1e-4:
                u_eff = u_cmd - math.copysign(coulomb_v, v_block)
            elif abs(u_cmd) <= coulomb_v:
                u_eff = 0.0
            else:
                u_eff = u_cmd - math.copysign(coulomb_v, u_cmd)
        else:
            u_eff = u_cmd
        dx = [sum(A[i][j] * st[j] for j in range(4)) + B[i] * u_eff for i in range(4)]
        dx[3] += d_theta
        return dx

    for k in range(n_steps + 1):
        t = k * Ts
        r_rad = r_rad_final if t >= t_step - 1e-12 else 0.0
        y_true_deg = x[2] * RAD2DEG

        # Sensor quantization + noise
        y_meas_deg = y_true_deg
        if noise_std_deg > 0.0:
            y_meas_deg += rng.gauss(0.0, noise_std_deg)
        if adc_lsb_deg > 0.0:
            y_meas_deg = round(y_meas_deg / adc_lsb_deg) * adc_lsb_deg
        y_meas_raw = y_meas_deg * DEG2RAD

        if meas_lpf_tf > 0.0:
            y_filt = alpha_m * y_filt + (1.0 - alpha_m) * y_meas_raw
            y_meas = y_filt
        else:
            y_meas = y_meas_raw

        # 1:1 Arduino C++ Discrete 2-DOF PI-D Difference Equations
        e = r_rad - y_meas
        P = Kp * (b * r_rad - y_meas)
        D = alpha_d * D_prev - beta_d * (y_meas - y_prev)
        v = P + I_state + D
        u = max(-u_max, min(u_max, v))

        # Conditional clamping anti-windup
        if Ki > 0.0:
            sat_hi = (v > u_max) and (e > 0.0)
            sat_lo = (v < -u_max) and (e < 0.0)
            if not (sat_hi or sat_lo):
                I_state = max(-u_max, min(u_max, I_state + Ki * Ts * e))

        D_prev = D
        y_prev = y_meas

        t_log.append(t)
        y_log.append(y_true_deg)
        x_log.append(x[0] * 1000.0)  # mm deviation from x0
        u_log.append(u)

        if dist_time is not None and t >= dist_time - 1e-12 and (
            dist_duration is None or t < dist_time + dist_duration - 1e-12
        ):
            d_theta = dist_val
        else:
            d_theta = 0.0
        for _ in range(substeps):
            k1 = plant_deriv(x, u, d_theta)
            k2 = plant_deriv([x[i] + 0.5 * dt * k1[i] for i in range(4)], u, d_theta)
            k3 = plant_deriv([x[i] + 0.5 * dt * k2[i] for i in range(4)], u, d_theta)
            k4 = plant_deriv([x[i] + dt * k3[i] for i in range(4)], u, d_theta)
            x = [x[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(4)]

    return t_log, y_log, x_log, u_log


def step_metrics(t_log, y_log, x_log, u_log, r_deg):
    sgn = 1.0 if r_deg >= 0 else -1.0
    r_abs = abs(r_deg)
    y_sgn = [sgn * y for y in y_log]

    t10 = next((t for t, y in zip(t_log, y_sgn) if y >= 0.10 * r_abs), None)
    t90 = next((t for t, y in zip(t_log, y_sgn) if y >= 0.90 * r_abs), None)
    tr = (t90 - t10) if (t10 is not None and t90 is not None) else float("nan")

    os_deg = max(0.0, max(y_sgn) - r_abs)
    os_pct = 100.0 * os_deg / r_abs if r_abs > 0 else 0.0

    band = 0.02 * r_abs
    ts = t_log[-1]
    for i in range(len(t_log) - 1, -1, -1):
        if abs(y_sgn[i] - r_abs) > band:
            ts = t_log[min(i + 1, len(t_log) - 1)]
            break
    else:
        ts = 0.0

    n_tail = min(len(y_log), int(round(2.0 / TS)))
    ess = r_deg - sum(y_log[-n_tail:]) / n_tail
    u_peak = max(abs(u) for u in u_log)
    u_tail = u_log[-n_tail:]
    u_mean = sum(u_tail) / len(u_tail)
    u_std = math.sqrt(sum((v - u_mean) ** 2 for v in u_tail) / len(u_tail))
    return {
        "tr": tr, "ts": ts, "os_deg": os_deg, "os_pct": os_pct,
        "ess_deg": ess, "u_peak": u_peak, "u_ss_std": u_std,
        "x_min_mm": min(x_log), "x_max_mm": max(x_log),
    }


def ch53_metrics(t_log, y_log, u_log, r_deg, t_dist, dist_dur=2.0, Ts=TS):
    """Exact Chapter 5.3 evaluation metrics (sections/5 Controller design.tex:256-261)."""
    idx_dist = next((i for i, t in enumerate(t_log) if t >= t_dist - 1e-12), 0)
    t_rem = t_dist + dist_dur
    idx_rem = next((i for i, t in enumerate(t_log) if t >= t_rem - 1e-12), len(t_log) - 1)

    errs = [r_deg - y for y in y_log]
    errs_post = errs[idx_dist:]
    u_post = u_log[idx_dist:]

    u_max = max(abs(u) for u in u_log)
    u_max_post = max(abs(u) for u in u_post)
    rmse_deg = math.sqrt(sum(e * e for e in errs_post) / len(errs_post))
    sat_pct = 100.0 * sum(1 for u in u_log if abs(u) >= U_MAX - 1e-9) / len(u_log)
    sat_pct_post = 100.0 * sum(1 for u in u_post if abs(u) >= U_MAX - 1e-9) / len(u_post)
    u_rms_post = math.sqrt(sum(u * u for u in u_post) / len(u_post))
    u_rms_full = math.sqrt(sum(u * u for u in u_log) / len(u_log))
    peak_err_post = max(abs(e) for e in errs_post)

    # Recovery time: from disturbance removal until |e| enters and stays <= 1 deg
    last_out = None
    for i in range(len(t_log) - 1, idx_rem - 1, -1):
        if abs(errs[i]) > 1.0:
            last_out = i
            break
    if last_out is None:
        t_rec = 0.0
    else:
        idx_in = min(last_out + 1, len(t_log) - 1)
        t_rec = max(0.0, t_log[idx_in] - t_rem)

    # Steady-state error: mean signed tracking error over final 5 seconds
    t_last5 = t_log[-1] - 5.0 - 1e-12
    errs_last5 = [e for t, e in zip(t_log, errs) if t >= t_last5]
    ess_last5 = sum(errs_last5) / len(errs_last5)

    return {
        "u_max": u_max,
        "u_max_post": u_max_post,
        "rmse_deg": rmse_deg,
        "sat_pct": sat_pct,
        "sat_pct_post": sat_pct_post,
        "u_rms_post": u_rms_post,
        "u_rms_full": u_rms_full,
        "t_rec": t_rec,
        "ess_last5": ess_last5,
        "peak_err_post": peak_err_post,
    }


def cont_closed_loop_poles(Kp, Ki, Kd):
    """Exact continuous-time closed-loop poles of D_cl(s) = 0 (eq:PID_cl_polynomial)."""
    a3 = -(A_NOM[1][1] + A_NOM[3][3])
    a2 = A_NOM[1][1] * A_NOM[3][3] - A_NOM[3][2]
    a1 = A_NOM[1][1] * A_NOM[3][2]  # (-12.3244)*(-31.1962) = +384.4744
    k_gain = A_NOM[3][0] * B_NOM[1]
    coeffs = [1.0, a3, a2, a1 + k_gain * Kd, k_gain * Kp, k_gain * Ki]
    return poly_roots(coeffs), (a3, a2, a1, k_gain)


def generate_figures(out_dir):
    """Generate 300-DPI PNG figures matching Chapter 5 filenames."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n[FIGURES] matplotlib not found in this Python environment; skipping PNG generation.")
        print("          Run with ANSYS Python 3.12 (with MPLCONFIGDIR set) to generate PNGs.")
        return

    os.makedirs(out_dir, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })

    Kp, Ki, Kd, Tf, b = CTRL["Kp"], CTRL["Ki"], CTRL["Kd"], CTRL["Tf"], CTRL["b"]
    Phi, Gamma = c2d_zoh(A_NOM, B_NOM, TS)

    # -------------------------------------------------------------------------
    # Fig 1 & 2: Root Locus (Feedback loop L(s) = K * (s + z_I)/s * G(s))
    # -------------------------------------------------------------------------
    z_I = Ki / Kp
    cl_poles, (a3, a2, a1, k_gain) = cont_closed_loop_poles(Kp, Ki, Kd)
    ol_poles = [0j, 0j, -12.3244 + 0j, -0.7264 + 5.5379j, -0.7264 - 5.5379j]

    K_vals = [1e-4 * (1.07 ** j) for j in range(210)]  # 1e-4 to ~146
    branches = [[p] for p in ol_poles]
    for K in K_vals:
        roots = poly_roots([1.0, a3, a2, a1, k_gain * K, k_gain * K * z_I])
        avail = list(roots)
        for idx in range(5):
            prev = branches[idx][-1]
            best_j = min(range(len(avail)), key=lambda j: abs(avail[j] - prev))
            branches[idx].append(avail.pop(best_j))

    for fname, xlim, ylim, zoomed in [
        ("Root_Locus.png", (-14.0, 1.5), (-8.5, 8.5), False),
        ("Root_Locus_Settling_time.png", (-2.0, 0.5), (-6.5, 6.5), True),
    ]:
        fig, ax = plt.subplots(figsize=(6.4, 4.6))
        for idx in range(5):
            xs = [p.real for p in branches[idx]]
            ys = [p.imag for p in branches[idx]]
            ax.plot(xs, ys, lw=1.6, label="Root locus" if idx == 0 else None)

        ax.axhline(0, color="k", lw=0.7)
        ax.axvline(0, color="k", lw=0.7)

        # Ch. 2 design boundaries: 10s settling (Re(s) <= -0.4) & OS <= 6.25% (zeta >= 0.66)
        ax.axvline(-0.4, color="tab:red", ls="--", lw=1.1, label=r"$t_s \leq 10\,$s ($\mathrm{Re}(s) \leq -0.4$)")
        theta_zeta = math.acos(0.66)
        r_ray = 16.0
        ax.plot([0, -r_ray * math.cos(theta_zeta)], [0, r_ray * math.sin(theta_zeta)],
                color="tab:orange", ls=":", lw=1.1, label=r"$\zeta \geq 0.66$ ($\mathrm{OS} \leq 6.25\%$)")
        ax.plot([0, -r_ray * math.cos(theta_zeta)], [0, -r_ray * math.sin(theta_zeta)],
                color="tab:orange", ls=":", lw=1.1)

        ax.scatter([p.real for p in ol_poles], [p.imag for p in ol_poles],
                   marker="x", s=65, color="k", zorder=5, label="Open-loop poles")
        ax.scatter([-z_I], [0.0], marker="o", s=65, facecolors="none", edgecolors="tab:green",
                   lw=1.8, zorder=5, label=rf"PI zero ($-z_I = -{z_I:.3f}$)")
        ax.scatter([p.real for p in cl_poles], [p.imag for p in cl_poles],
                   marker="*", s=110, color="tab:red", zorder=6, label=rf"Selected ($K_p={Kp:.0f}, K_i={Ki:.0f}$)")

        if zoomed:
            for p in cl_poles:
                if abs(p.real) < 2.0:
                    ax.annotate(f"{p.real:+.3f}{p.imag:+.2f}j" if abs(p.imag) > 1e-3 else f"{p.real:+.3f}",
                                (p.real, p.imag), textcoords="offset points", xytext=(6, 6), fontsize=8)

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xlabel("Real Axis (s$^{-1}$)")
        ax.set_ylabel("Imaginary Axis (s$^{-1}$)")
        ax.set_title("Feedback Root Locus of $L(s) = (K_p + K_i/s)G(s)$" + (" (Dominant Region)" if zoomed else ""))
        ax.legend(loc="lower left", framealpha=0.92)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, fname))
        plt.close(fig)

    # -------------------------------------------------------------------------
    # Fig 3: Discrete Bode Margins (Nominal vs Coupled y_b = 0.15 m)
    # -------------------------------------------------------------------------
    ws = [0.05 * (15.0 / 0.05) ** (i / 499) for i in range(500)]
    L_nom = [loop_freq_resp(Phi, Gamma, C_NOM, Kp, Ki, Kd, Tf, w, TS) for w in ws]
    Ac15, Bc15 = build_coupled_plant(0.15)
    Phic15, Gamc15 = c2d_zoh(Ac15, Bc15, TS)
    L_c15 = [loop_freq_resp(Phic15, Gamc15, C_NOM, Kp, Ki, Kd, Tf, w, TS) for w in ws]

    def unwrap_deg(zs):
        ph = [math.degrees(cmath.phase(z)) for z in zs]
        for i in range(1, len(ph)):
            while ph[i] - ph[i - 1] > 180.0:
                ph[i] -= 360.0
            while ph[i] - ph[i - 1] < -180.0:
                ph[i] += 360.0
        # Start near -180 deg at low freq (Type-2 loop)
        while ph[0] > -90.0:
            ph = [p - 360.0 for p in ph]
        return ph

    mag_nom = [20.0 * math.log10(max(abs(z), 1e-12)) for z in L_nom]
    mag_c15 = [20.0 * math.log10(max(abs(z), 1e-12)) for z in L_c15]
    ph_nom = unwrap_deg(L_nom)
    ph_c15 = unwrap_deg(L_c15)
    gm, pm, wgc, wpc, _ = compute_margins_and_bw(Phi, Gamma, C_NOM, Kp, Ki, Kd, Tf, b)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.6, 5.0), sharex=True)
    ax1.semilogx(ws, mag_nom, lw=1.8, label=rf"Nominal plant (GM = {gm:.2f} dB @ {wpc:.2f} rad/s)")
    ax1.semilogx(ws, mag_c15, "--", lw=1.5, label=r"Coupled $y_b=0.15\,$m (zeros $\pm j8.09$ rad/s)")
    ax1.axhline(0, color="k", lw=0.7)
    ax1.axvline(wgc, color="tab:green", ls=":", lw=1.0)
    ax1.axvline(wpc, color="tab:red", ls=":", lw=1.0)
    ax1.set_ylabel("Magnitude (dB)")
    ax1.set_title("Discrete Open-Loop Bode Plot $L(e^{j\\omega T_s})$ ($T_s = 0.01\\,$s)")
    ax1.legend(loc="lower left")

    ax2.semilogx(ws, ph_nom, lw=1.8, label=rf"Nominal (PM = {pm:.1f}° @ {wgc:.2f} rad/s)")
    ax2.semilogx(ws, ph_c15, "--", lw=1.5, label=r"Coupled $y_b=0.15\,$m")
    ax2.axhline(-180, color="k", lw=0.7)
    ax2.axvline(wgc, color="tab:green", ls=":", lw=1.0)
    ax2.axvline(wpc, color="tab:red", ls=":", lw=1.0)
    ax2.set_ylabel("Phase (deg)")
    ax2.set_xlabel("Frequency (rad/s)")
    ax2.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "PID_Bode_margins.png"))
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Fig 4 & 5: Initial 1-DOF PI vs Tuned 2-DOF PI-D Nominal 16 deg Step
    # -------------------------------------------------------------------------
    def plot_step(fname, title, kp_v, ki_v, kd_v, b_v, t_end_plot=25.0):
        t, y, x, u = simulate(A_NOM, B_NOM, kp_v, ki_v, kd_v, Tf, b=b_v, r_deg=16.0, t_end=t_end_plot)
        m = step_metrics(t, y, x, u, 16.0)
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.8, 4.8), sharex=True)
        ax1.plot(t, y, lw=1.8, label=r"Pendulum angle $\theta(t)$")
        ax1.axhline(16.0, color="k", ls="--", lw=1.0, label=r"Reference $16^\circ$")
        ax1.axhspan(16.0 * 0.98, 16.0 * 1.02, color="tab:green", alpha=0.12, label=r"$\pm 2\%$ band")
        ax1.set_ylabel("Angle (deg)")
        ax1.set_title(title)
        info = (f"$t_r = {m['tr']:.2f}\\,$s, $t_s = {m['ts']:.2f}\\,$s\n"
                f"OS $= {m['os_deg']:.2f}^\\circ$ ({m['os_pct']:.2f}%)\n"
                f"$|u|_{{\\max}} = {m['u_peak']:.2f}\\,$V, $x_{{\\max}} = {m['x_max_mm']:.1f}\\,$mm")
        ax1.text(0.97, 0.15, info, transform=ax1.transAxes, ha="right", va="bottom",
                 fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.7", alpha=0.92))
        ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.58))

        ax2.plot(t, u, color="tab:orange", lw=1.5, label="Control voltage $u(t)$")
        ax2.axhline(0, color="k", lw=0.6)
        ax2.set_ylabel("Voltage (V)")
        ax2.set_xlabel("Time (s)")
        ax2.legend(loc="upper right")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, fname))
        plt.close(fig)

    plot_step("INI_PID_resp.png",
              r"16° Step Response: Initial 1-DOF PI ($K_p=26,\ K_i=1.0,\ K_d=0,\ b=1.0$)",
              26.0, 1.0, 0.0, 1.0, t_end_plot=45.0)
    plot_step("TUN_PID_resp.png",
              r"16° Step Response: Tuned 2-DOF PI-D ($K_p=27,\ K_i=4.0,\ K_d=0,\ b=0.70$)",
              Kp, Ki, Kd, b, t_end_plot=25.0)

    # -------------------------------------------------------------------------
    # Fig 6-9: Ch. 5.3 Combined Noise + Disturbance (Unfiltered vs Angle LPF)
    # -------------------------------------------------------------------------
    def plot_ch53(step_fname, err_fname, meas_tf, label_suffix):
        t, y, x, u = simulate(
            A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=30.0,
            dist_time=15.0, dist_val=DIST_ACCEL, dist_duration=2.0,
            noise_std_deg=SIGMA_THETA_DEG, meas_lpf_tf=meas_tf, seed=42,
        )
        m53 = ch53_metrics(t, y, u, 16.0, t_dist=15.0, dist_dur=2.0)
        err = [16.0 - val for val in y]

        # Full step + disturbance response
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.8, 4.8), sharex=True)
        ax1.plot(t, y, lw=1.5, label=r"$\theta(t)$")
        ax1.axhline(16.0, color="k", ls="--", lw=0.9, label=r"Reference $16^\circ$")
        ax1.axvspan(15.0, 17.0, color="tab:red", alpha=0.14, label=r"Disturbance ($0.5\,$rad/s$^2$)")
        ax1.set_ylabel("Angle (deg)")
        ax1.set_title(f"Combined Noise & Disturbance Response: 2-DOF PI-D ({label_suffix})")
        ax1.legend(loc="lower right")

        ax2.plot(t, u, color="tab:orange", lw=1.2, label="Control voltage $u(t)$")
        ax2.axvspan(15.0, 17.0, color="tab:red", alpha=0.14)
        ax2.set_ylabel("Voltage (V)")
        ax2.set_xlabel("Time (s)")
        info = (f"$|u|_{{\\max}} = {m53['u_max']:.2f}\\,$V, $u_{{\\mathrm{{RMS,post}}}} = {m53['u_rms_post']:.3f}\\,$V\n"
                f"RMSE $= {m53['rmse_deg']:.3f}^\\circ$, $t_{{\\mathrm{{rec}}}} = {m53['t_rec']:.2f}\\,$s")
        ax2.text(0.98, 0.92, info, transform=ax2.transAxes, ha="right", va="top",
                 fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.7", alpha=0.92))
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, step_fname))
        plt.close(fig)

        # Zoomed error & control around disturbance [13, 25] s
        mask = [13.0 <= ti <= 25.0 for ti in t]
        tz = [ti for ti, mk in zip(t, mask) if mk]
        ez = [ei for ei, mk in zip(err, mask) if mk]
        uz = [ui for ui, mk in zip(u, mask) if mk]

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.8, 4.8), sharex=True)
        ax1.plot(tz, ez, lw=1.6, label=r"Tracking error $e(t) = r - \theta(t)$")
        ax1.axhspan(-1.0, 1.0, color="tab:green", alpha=0.12, label=r"$\pm 1^\circ$ tolerance")
        ax1.axvspan(15.0, 17.0, color="tab:red", alpha=0.14, label="Disturbance pulse")
        ax1.axhline(0, color="k", lw=0.7)
        ax1.set_ylabel("Error (deg)")
        ax1.set_title(f"Disturbance Zoom (13–25 s): 2-DOF PI-D ({label_suffix})")
        ax1.legend(loc="upper right")

        ax2.plot(tz, uz, color="tab:orange", lw=1.3)
        ax2.axvspan(15.0, 17.0, color="tab:red", alpha=0.14)
        ax2.axhline(0, color="k", lw=0.7)
        ax2.set_ylabel("Voltage (V)")
        ax2.set_xlabel("Time (s)")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, err_fname))
        plt.close(fig)

    plot_ch53("PID_dis_noise_step.png", "PID_dis_noise_error.png", 0.0, "Native $K_d=0$, Unfiltered")
    plot_ch53("PID_dis_noise_filt.png", "PID_dis_error_filt.png", Tf, r"With $T_f=0.1\,$s Angle LPF")
    print(f"\n[FIGURES] Saved 9 PNG figures (300 DPI) to: {out_dir}")


def main():
    parser = argparse.ArgumentParser(description="MP5 2-DOF PI-D design, verification, and Chapter 5 output.")
    parser.add_argument("--no-plots", action="store_true", help="Skip generating PNG figures.")
    parser.add_argument(
        "--out-dir",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures"),
        help="Directory for generated PNG figures.",
    )
    args = parser.parse_args()

    Phi, Gamma = c2d_zoh(A_NOM, B_NOM, TS)
    print("=" * 78)
    print("MP5 PENDULUM RIG - DISCRETE 2-DOF PI-D DESIGN & VERIFICATION")
    print("=" * 78)

    # -------------------------------------------------------------------------
    # 1. Architecture Comparison: Pure PD vs 1-DOF PI-D vs 2-DOF PI-D
    # -------------------------------------------------------------------------
    print("\n[1] ARCHITECTURE COMPARISON (Nominal +16 deg & 0.83 V Coulomb Friction)")
    comps = [
        ("Pure P/PD (Ki=0)",       26.0, 0.0, 0.0, 0.10, 1.00),
        ("1-DOF PI-D (b=1.0)",     26.0, 1.0, 0.0, 0.10, 1.00),
        ("Selected 2-DOF PI-D",    CTRL["Kp"], CTRL["Ki"], CTRL["Kd"], CTRL["Tf"], CTRL["b"]),
    ]
    for label, Kp, Ki, Kd, Tf, b in comps:
        gm, pm, wgc, wpc, wbw = compute_margins_and_bw(Phi, Gamma, C_NOM, Kp, Ki, Kd, Tf, b)
        t, y, x, u = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=20.0)
        mn = step_metrics(t, y, x, u, 16.0)
        tf_, yf, xf, uf = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=20.0, coulomb_v=COULOMB_V)
        mf = step_metrics(tf_, yf, xf, uf, 16.0)
        print(f"  {label:22s}: GM={gm:5.2f} dB, PM={pm:5.1f} deg | "
              f"Nom: tr={mn['tr']:.2f}s, ts={mn['ts']:.2f}s, OS={mn['os_deg']:.3f} deg ({mn['os_pct']:.2f}%) | "
              f"Fric(0.83V): ess={mf['ess_deg']:+.3f} deg")

    # -------------------------------------------------------------------------
    # 2. Selected Controller Gains, Poles & Frequency-Domain Margins
    # -------------------------------------------------------------------------
    Kp, Ki, Kd, Tf, b = CTRL["Kp"], CTRL["Ki"], CTRL["Kd"], CTRL["Tf"], CTRL["b"]
    Acl = closed_loop_matrix(Phi, Gamma, C_NOM, Kp, Ki, Kd, Tf)
    poles = eigenvalues(Acl)
    max_z = max(abs(p) for p in poles)
    gm, pm, wgc, wpc, wbw = compute_margins_and_bw(Phi, Gamma, C_NOM, Kp, Ki, Kd, Tf, b)

    print("\n[2] SELECTED CONTROLLER GAINS & LINEAR STABILITY")
    print(f"  Kp = {Kp:.4f} V/rad  ({Kp*DEG2RAD:.6f} V/deg)")
    print(f"  Ki = {Ki:.4f} V/(rad*s)  ({Ki*DEG2RAD:.6f} V/(deg*s))")
    print(f"  Kd = {Kd:.4f} V*s/rad  (Tf = {Tf:.3f} s; alpha_d = {Tf/(Tf+TS):.6f}, beta_d = {Kd/(Tf+TS):.6f})")
    print(f"  b  = {b:.4f} (proportional setpoint weight)")
    print(f"  Ts = {TS:.4f} s (100 Hz), u_max = +/-{U_MAX:.1f} V (conditional clamping anti-windup)")
    print(f"  GM = {gm:.2f} dB (at w_pc = {wpc:.3f} rad/s)  [req >= 8 dB]")
    print(f"  PM = {pm:.2f} deg (at w_gc = {wgc:.3f} rad/s) [req >= 55 deg]")
    print(f"  Closed-loop -3 dB bandwidth w_bw = {wbw:.3f} rad/s ({wbw/(2*math.pi):.3f} Hz)")
    print(f"  Closed-loop z-plane poles (max|z| = {max_z:.6f}):")
    for p in poles:
        s_eq = cmath.log(p) / TS
        wn = abs(s_eq)
        zeta = -s_eq.real / wn if wn > 1e-9 else 1.0
        print(f"    z = {p.real:+.6f} {p.imag:+.6f}j  (|z|={abs(p):.6f})  <->  "
              f"s = {s_eq.real:+.4f} {s_eq.imag:+.4f}j  (wn={wn:.3f} rad/s, zeta={zeta:.3f})")

    # -------------------------------------------------------------------------
    # 3. Nonlinear Discrete-Time Verification Suite
    # -------------------------------------------------------------------------
    print("\n[3] NONLINEAR DISCRETE-TIME VERIFICATION SUITE")
    scenarios = [
        ("Nominal +16 deg step",       dict(r_deg=+16.0, t_end=20.0)),
        ("Nominal -16 deg step",       dict(r_deg=-16.0, t_end=20.0)),
        ("ADC(0.332 deg)+Noise(0.12)", dict(r_deg=+16.0, t_end=20.0, adc_lsb_deg=ADC_LSB_DEG, noise_std_deg=NOISE_STD_DEG)),
        ("Coulomb Friction (+/-0.83V)",dict(r_deg=+16.0, t_end=25.0, coulomb_v=COULOMB_V)),
        ("Friction+ADC+Noise",         dict(r_deg=+16.0, t_end=25.0, coulomb_v=COULOMB_V, adc_lsb_deg=ADC_LSB_DEG, noise_std_deg=NOISE_STD_DEG)),
    ]
    for name, kw in scenarios:
        t, y, x, u = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, **kw)
        m = step_metrics(t, y, x, u, kw["r_deg"])
        rail_ok = (m["x_min_mm"] >= RAIL_MIN_DEV_MM) and (m["x_max_mm"] <= RAIL_MAX_DEV_MM)
        print(f"  {name:28s}: tr={m['tr']:.2f}s, ts={m['ts']:.2f}s, OS={m['os_deg']:.3f} deg ({m['os_pct']:.2f}%), "
              f"ess={m['ess_deg']:+.4f} deg, |u|max={m['u_peak']:.2f}V, u_std={m['u_ss_std']:.2f}V, "
              f"x=[{m['x_min_mm']:+.1f}, {m['x_max_mm']:+.1f}] mm ({'OK' if rail_ok else 'RAIL VIOLATION!'})")

    # Torque disturbance rejection (linear frictionless & with 0.83 V friction)
    print("\n[4] STEP TORQUE DISTURBANCE REJECTION (+0.5 rad/s^2 at t = 15 s)")
    for label, fric, t_end in [
        ("Disturbance (no friction)", 0.0, 35.0),
        ("Disturbance + 0.83V fric",  COULOMB_V, 60.0),
    ]:
        t, y, x, u = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0,
                              t_end=t_end, coulomb_v=fric, dist_time=15.0, dist_val=DIST_ACCEL)
        idx15 = int(round(15.0 / TS))
        y_post = y[idx15:]
        peak_err = max(abs(val - 16.0) for val in y_post)
        final_err = 16.0 - sum(y[-200:]) / 200.0
        print(f"  {label:28s}: peak |e| = {peak_err:.3f} deg, final ess (t={t_end:.0f}s) = {final_err:+.4f} deg, "
              f"x=[{min(x):+.1f}, {max(x):+.1f}] mm")

    # -------------------------------------------------------------------------
    # 4. Unmodeled Inertial-Coupling Robustness Check (y_b = 0.10 m, 0.15 m)
    # -------------------------------------------------------------------------
    print("\n[5] ROBUSTNESS TO UNMODELED INERTIAL COUPLING (-m_b * y_b * x_ddot)")
    for y_b in [0.10, 0.15]:
        wz = math.sqrt(G_ACC / y_b)
        Ac, Bc = build_coupled_plant(y_b)
        Phic, Gamc = c2d_zoh(Ac, Bc, TS)
        poles_c = eigenvalues(closed_loop_matrix(Phic, Gamc, C_NOM, Kp, Ki, Kd, Tf))
        max_zc = max(abs(p) for p in poles_c)
        gmc, pmc, wgcc, wpcc, _ = compute_margins_and_bw(Phic, Gamc, C_NOM, Kp, Ki, Kd, Tf, b)
        t, y, x, u = simulate(Ac, Bc, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=20.0)
        mc = step_metrics(t, y, x, u, 16.0)
        print(f"  y_b = {y_b:.2f} m (zeros +/-j{wz:.2f} rad/s): max|z|={max_zc:.6f} ({'STABLE' if max_zc < 1 else 'UNSTABLE'}), "
              f"GM={gmc:.2f} dB, PM={pmc:.1f} deg | tr={mc['tr']:.2f}s, ts={mc['ts']:.2f}s, "
              f"OS={mc['os_deg']:.3f} deg, x=[{mc['x_min_mm']:+.1f}, {mc['x_max_mm']:+.1f}] mm")

    # -------------------------------------------------------------------------
    # 5. Exact Chapter 5.1 Report Numbers
    # -------------------------------------------------------------------------
    print("\n[6] CHAPTER 5.1 REPORT NUMBERS (sections/5.1 PID Controller.tex)")
    c_poles, (a3, a2, a1, k_gain) = cont_closed_loop_poles(Kp, Ki, Kd)
    print(f"  D_cl(s) coeffs: s^5 + {a3:.4f}*s^4 + {a2:.4f}*s^3 + {a1:.4f}*s^2 + {k_gain*Kp:.4f}*s + {k_gain*Ki:.4f}")
    print(f"  Feedback zero: -Ki/Kp = {-Ki/Kp:.4f} rad/s | Reference zero: -Ki/(b*Kp) = {-Ki/(b*Kp):.4f} rad/s")
    print("  Continuous closed-loop poles:")
    for p in c_poles:
        print(f"    s = {p.real:+.4f} {p.imag:+.4f}j")

    print("  Discretization sensitivity (16 deg step, 2-DOF PI-D):")
    ts_res = []
    for ts_test in [0.010, 0.005, 0.002]:
        t_s, y_s, x_s, u_s = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=25.0, Ts=ts_test)
        m_s = step_metrics(t_s, y_s, x_s, u_s, 16.0)
        ts_res.append((ts_test, m_s))
        print(f"    Ts={ts_test*1000:4.1f} ms: tr={m_s['tr']:.4f}s, ts={m_s['ts']:.4f}s, OS={m_s['os_pct']:.3f}%, |u|max={m_s['u_peak']:.3f}V")
    ref_m = ts_res[0][1]
    print(f"    Max |delta tr| vs 10 ms: {max(abs(m['tr'] - ref_m['tr']) for _, m in ts_res[1:]):.4f} s, "
          f"max |delta ts|: {max(abs(m['ts'] - ref_m['ts']) for _, m in ts_res[1:]):.4f} s")

    print("  Initial 1-DOF PI vs Tuned 2-DOF PI-D (16 deg step, Ts = 0.01 s):")
    for tag, kp_v, ki_v, kd_v, b_v, t_sim in [
        ("Initial 1-DOF PI (Kp=26, Ki=1, Kd=0, b=1.0)", 26.0, 1.0, 0.0, 1.0, 60.0),
        ("Tuned 2-DOF PI-D (Kp=27, Ki=4, Kd=0, b=0.70)", Kp, Ki, Kd, b, 40.0),
    ]:
        t_sim_arr, y_sim_arr, x_sim_arr, u_sim_arr = simulate(
            A_NOM, B_NOM, kp_v, ki_v, kd_v, Tf, b=b_v, r_deg=16.0, t_end=t_sim
        )
        m_full = step_metrics(t_sim_arr, y_sim_arr, x_sim_arr, u_sim_arr, 16.0)
        idx25 = int(round(25.0 / TS))
        ess25 = 16.0 - sum(y_sim_arr[idx25 - 200:idx25 + 1]) / 201.0
        print(f"    {tag}: tr={m_full['tr']:.2f}s, ts={m_full['ts']:.2f}s, OS={m_full['os_pct']:.2f}% ({m_full['os_deg']:.3f} deg), "
              f"ess@25s={ess25:+.4f} deg, ess@{t_sim:.0f}s={m_full['ess_deg']:+.4f} deg, |u|max={m_full['u_peak']:.2f}V, x_max={m_full['x_max_mm']:.1f}mm")

    # -------------------------------------------------------------------------
    # 6. Exact Chapter 5.3 Noise & Disturbance Numbers (eq:noise_std, 2s pulse)
    # -------------------------------------------------------------------------
    print("\n[7] CHAPTER 5.3 NOISE & DISTURBANCE EVALUATION (t_end=30s, pulse 0.5 rad/s^2 @ 15..17s, sigma=0.1194 deg)")
    for cfg_name, meas_tf in [
        ("Native 2-DOF PI-D (Kd=0, Unfiltered / Deriv-Filtered identical)", 0.0),
        ("2-DOF PI-D + Optional Angle LPF (Tf=0.10 s)", Tf),
    ]:
        print(f"  -- {cfg_name} --")
        # Noise-only
        tn, yn, _, un = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=30.0,
                                 noise_std_deg=SIGMA_THETA_DEG, meas_lpf_tf=meas_tf, seed=42)
        mn = ch53_metrics(tn, yn, un, 16.0, t_dist=15.0, dist_dur=2.0)
        print(f"    Noise-only  : RMSE_post={mn['rmse_deg']:.3f} deg, u_RMS_post={mn['u_rms_post']:.3f} V, sat={mn['sat_pct']:.2f}%")
        # Disturbance-only
        td, yd, _, ud = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=30.0,
                                 dist_time=15.0, dist_val=DIST_ACCEL, dist_duration=2.0, meas_lpf_tf=meas_tf)
        md = ch53_metrics(td, yd, ud, 16.0, t_dist=15.0, dist_dur=2.0)
        print(f"    Dist-only   : peak|e|={md['peak_err_post']:.3f} deg, RMSE_post={md['rmse_deg']:.3f} deg, "
              f"t_rec={md['t_rec']:.2f} s, u_max_post={md['u_max_post']:.2f} V, ess={md['ess_last5']:+.4f} deg")
        # Combined
        tc, yc, _, uc = simulate(A_NOM, B_NOM, Kp, Ki, Kd, Tf, b=b, r_deg=16.0, t_end=30.0,
                                 dist_time=15.0, dist_val=DIST_ACCEL, dist_duration=2.0,
                                 noise_std_deg=SIGMA_THETA_DEG, meas_lpf_tf=meas_tf, seed=42)
        mc = ch53_metrics(tc, yc, uc, 16.0, t_dist=15.0, dist_dur=2.0)
        print(f"    Combined    : u_max={mc['u_max']:.2f} V (post={mc['u_max_post']:.2f} V), RMSE_post={mc['rmse_deg']:.3f} deg, "
              f"sat={mc['sat_pct']:.2f}%, u_RMS_post={mc['u_rms_post']:.3f} V (full={mc['u_rms_full']:.3f} V), "
              f"t_rec={mc['t_rec']:.2f} s, ess={mc['ess_last5']:+.4f} deg")

    if not args.no_plots:
        generate_figures(args.out_dir)


if __name__ == "__main__":
    main()
