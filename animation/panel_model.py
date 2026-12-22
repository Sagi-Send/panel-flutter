"""The clamped panel model of create_ClampedPlateModel.m, written in Python.

Same equations and same test conditions as analysis_DLRPanel.m. w is positive into
the flow, and everything is in SI units.
"""
from math import comb

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import fsolve, least_squares

# panel and flow from Daub, Willems & Guelhan, J. Sound Vib. 531 (2022), 116714
A, B, H = 0.300, 0.200, 0.307e-3            # length, width, thickness [m]
E, NU, RHO = 200e9, 0.3, 7900.0
ALPHA, C_S = 16e-6, 500.0                   # thermal expansion, specific heat
SENSOR = 0.155                              # middle sensor, from the leading edge [m]

# flow in run 25
MACH = 5.33
P0, T0 = 0.983 * 1250e3, 390.0
R_GAS, CP = 287.0, 1005.0
T_INF = T0 / (1 + 0.2 * MACH**2)
P_INF = P0 / (1 + 0.2 * MACH**2)**3.5
U_INF = MACH * np.sqrt(1.4 * R_GAS * T_INF)
RHO_INF = P_INF / (R_GAS * T_INF)
Q_INF = 0.7 * P_INF * MACH**2               # dynamic pressure
BETA = np.sqrt(MACH**2 - 1)

# mode shapes: m half waves along the flow, n across it (only the symmetric ones)
MODES_W = [(m, n) for m in range(1, 13) for n in (1, 3, 5)]
MODES_UV = [(m, n) for m in range(1, 25) for n in range(1, 9)]
N_NATURAL = 18                              # natural modes kept in the time marching
N_GRID = 200

DAMPING = 0.001                             # structural damping ratio (assumption)
NOISE_RMS = 40.0                            # random pressure in the tunnel [Pa] (assumption)


# ---- test inputs -----------------------------------------------------------

def heating(t):
    """Panel temperature minus frame temperature [K], with the panel as one lump."""
    stanton, recovery, t_start = 6.5e-4, 0.89, 295.0
    t_recovery = T_INF * (1 + recovery * 0.2 * MACH**2)
    time_const = RHO * C_S * H / (stanton * RHO_INF * U_INF * CP)
    return (t_recovery - t_start) * (1 - np.exp(-np.clip(t, 0, None) / time_const))


def pressure_difference(t):
    """Cavity pressure minus flow pressure [Pa]. The cavity is read off figure 22f."""
    t_read = [0, 1, 2, 3, 4, 5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25]
    p_kpa = [1.53, 1.555, 1.60, 1.64, 1.68, 1.72, 1.80, 1.89, 1.97, 2.02, 2.10, 2.15, 2.22, 2.29]
    return np.interp(t, t_read, 1e3 * np.array(p_kpa)) - 1555


# ---- plate -----------------------------------------------------------------

def sine(m, s, length, order=0):
    """sin(m pi s/L), or its derivative of the given order."""
    k = m * np.pi / length
    return k**order * np.sin(k * s + order * np.pi / 2)


def clamped(m, s, length, order=0):
    """sin(pi s/L) sin(m pi s/L): deflection and slope vanish on both edges."""
    return sum(comb(order, j) * sine(1, s, length, j) * sine(m, s, length, order - j)
               for j in range(order + 1))


def shapes_at(x, y):
    """Clamped shapes on a grid, [mode, y, x]. y runs from 0 to B here."""
    return np.array([np.outer(clamped(n, y, B), clamped(m, x, A)) for m, n in MODES_W])


def trapezoid_weights(n, length):
    w = np.full(n, length / (n - 1))
    w[[0, -1]] /= 2
    return w


def build_plate():
    """Matrices of the plate in the clamped shapes, before the natural modes."""
    x, y = np.linspace(0, A, N_GRID), np.linspace(0, B, N_GRID)
    weights = np.outer(trapezoid_weights(N_GRID, B), trapezoid_weights(N_GRID, A)).ravel()

    def w(dx, dy):
        return np.array([np.outer(clamped(n, y, B, dy), clamped(m, x, A, dx)).ravel()
                         for m, n in MODES_W])

    def integral(f, g):
        return (f * weights) @ g.T

    psi = w(0, 0)
    bending = E * H**3 / (12 * (1 - NU**2))
    stiffness = bending * integral(psi, w(4, 0) + 2 * w(2, 2) + w(0, 4))
    curvature_x, curvature_y = integral(psi, w(2, 0)), integral(psi, w(0, 2))
    symmetric = lambda M: (M + M.T) / 2
    return dict(
        mass=RHO * H * integral(psi, psi),
        stiffness=symmetric(stiffness),
        curvature_x=symmetric(curvature_x), curvature_y=symmetric(curvature_y),
        heat=E * H * ALPHA / (1 - NU) * (curvature_x + curvature_y),   # per 1 K
        slope=integral(psi, w(1, 0)), velocity=integral(psi, psi),     # piston theory
        load=psi @ weights, w_x=w(1, 0), w_y=w(0, 1), x=x, y=y, weights=weights)


def natural_modes(plate, tension):
    """Frequencies [Hz] and shapes for a given edge tension (sigma_x, sigma_y) [Pa]."""
    K = plate['stiffness'] - H * (tension[0] * plate['curvature_x']
                                  + tension[1] * plate['curvature_y'])
    omega_sq, V = eigh(K, plate['mass'])
    return np.sqrt(omega_sq[:N_NATURAL]) / (2 * np.pi), V[:, :N_NATURAL]


def cubic_stiffness(plate, V):
    """Stretching of the plate, with u = v = 0 on all edges. [n, i, j, k]"""
    x, y, weights = plate['x'], plate['y'], plate['weights']
    w_x, w_y = V.T @ plate['w_x'], V.T @ plate['w_y']

    def in_plane(dx, dy):
        return np.array([np.outer(sine(n, y, B, dy), sine(m, x, A, dx)).ravel()
                         for m, n in MODES_UV])

    C = E * H / (1 - NU**2)
    shear = (1 - NU) / 2
    s_x, s_y = in_plane(1, 0), in_plane(0, 1)
    integral = lambda f, g: (f * weights) @ g.T
    A_uv = C * np.block([
        [integral(s_x, s_x) + shear * integral(s_y, s_y), NU * integral(s_x, s_y) + shear * integral(s_y, s_x)],
        [NU * integral(s_y, s_x) + shear * integral(s_x, s_y), integral(s_y, s_y) + shear * integral(s_x, s_x)]])

    # stretching from the slopes of w, for each pair of modes
    e_xx = np.einsum('ip,kp->ikp', w_x, w_x) / 2
    e_yy = np.einsum('ip,kp->ikp', w_y, w_y) / 2
    g_xy = np.einsum('ip,kp->ikp', w_x, w_y)
    g_xy = (g_xy + g_xy.transpose(1, 0, 2)) / 2
    N_xx, N_yy, N_xy = C * (e_xx + NU * e_yy), C * (e_yy + NU * e_xx), C * shear * g_xy

    project = lambda f, N: np.einsum('sp,ikp->sik', f * weights, N, optimize=True)
    load_uv = np.concatenate([project(s_x, N_xx) + project(s_y, N_xy),
                              project(s_y, N_yy) + project(s_x, N_xy)])
    uv = np.linalg.solve(A_uv, load_uv.reshape(len(A_uv), -1)).reshape(load_uv.shape)

    cubic = 2 * np.einsum('sni,sjk->nijk', load_uv, uv, optimize=True)
    for strain, force in ((e_xx, N_xx), (e_yy, N_yy), (g_xy, N_xy)):
        cubic -= 2 * np.einsum('nip,jkp->nijk', strain * weights, force, optimize=True)
    return cubic


# ---- plate in the flow -----------------------------------------------------

def eigenvalues(K, C):
    """Eigenvalues with positive frequency, lowest frequency first."""
    n = len(K)
    first_order = np.block([[np.zeros((n, n)), np.eye(n)], [-K, -C]])
    s = np.linalg.eigvals(first_order)
    s = s[s.imag > 1]
    return s[s.imag.argsort()]


def flow_matrices(model, t):
    """Stiffness and damping in the flow at test time t."""
    omega = 2 * np.pi * model['f']
    K = np.diag(omega**2) + heating(t) * model['heat'] + 2 * Q_INF / BETA * model['slope']
    C = np.diag(2 * DAMPING * omega) + 2 * Q_INF / (BETA * U_INF) * model['velocity']
    return K, C


def to_natural(plate, tension):
    f, V = natural_modes(plate, tension)
    model = {name: V.T @ plate[name] @ V for name in ('heat', 'slope', 'velocity')}
    return dict(model, f=f, V=V, load=V.T @ plate['load'])


def fit_edge_tension(plate, peaks=(295.0, 403.0), t=1.0):
    """Edge tension that puts modes 1 and 3 on the two peaks measured before flutter.

    The peaks are from the spectrum of run 25 one second into the run, figure 21f.
    """
    def miss(tension_mpa):
        model = to_natural(plate, 1e6 * tension_mpa)
        f = eigenvalues(*flow_matrices(model, t)).imag / (2 * np.pi)
        return [f[0] - peaks[0], f[2] - peaks[1]]
    return 1e6 * least_squares(miss, [25.0, 80.0]).x


def build_model():
    plate = build_plate()
    tension = fit_edge_tension(plate)
    model = to_natural(plate, tension)
    model['tension'] = tension
    model['cubic'] = cubic_stiffness(plate, model['V'])
    model['sensor'] = model['V'].T @ shapes_at(np.array([SENSOR]), np.array([B / 2]))[:, 0, 0]
    return model


def modes_in_flow(model, t):
    """Eigenvalues of small vibrations about the static shape of the panel at time t."""
    K, C = flow_matrices(model, t)
    load = pressure_difference(t) * model['load']
    cubic = lambda q: np.einsum('nijk,i,j,k->n', model['cubic'], q, q, q, optimize=True)
    q0 = fsolve(lambda q: K @ q - cubic(q) - load, np.linalg.solve(K, load) / 2)
    step = 1e-6
    cubic_slope = np.array([(cubic(q0 + dq) - cubic(q0 - dq)) / (2 * step)
                            for dq in step * np.eye(len(q0))]).T
    return eigenvalues(K - cubic_slope, C)


def march(model, t_end=25.0, seed=1, dt=5e-5):
    """March through the run. Returns the modal coordinates every 0.2 ms."""
    n = len(model['f'])
    per_ms, per_noise = round(1e-3 / dt), round(2e-4 / dt)
    n_steps = round(t_end / dt)
    noise = NOISE_RMS * np.random.default_rng(seed).normal(size=n_steps // per_noise + 1)
    cubic = model['cubic'].reshape(n * n, n * n)

    def acceleration(q, v):
        stretching = cubic @ np.outer(q, q).ravel()
        return load + stretching.reshape(n, n) @ q - K @ q - C @ v

    q, v = np.zeros(n), np.zeros(n)          # flat and at rest
    out = np.empty((n_steps // per_noise, n))
    for i in range(n_steps):
        # inputs change every millisecond, the random pressure every 0.2 ms
        if i % per_ms == 0:
            t = i * dt
            K, C = flow_matrices(model, t)
            dp = pressure_difference(t)
        if i % per_noise == 0:
            load = (dp + noise[i // per_noise]) * model['load']

        a1 = acceleration(q, v)
        v2 = v + dt / 2 * a1
        a2 = acceleration(q + dt / 2 * v, v2)
        v3 = v + dt / 2 * a2
        a3 = acceleration(q + dt / 2 * v2, v3)
        v4 = v + dt * a3
        a4 = acceleration(q + dt * v3, v4)
        q = q + dt / 6 * (v + 2 * v2 + 2 * v3 + v4)
        v = v + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        if (i + 1) % per_noise == 0:
            out[(i + 1) // per_noise - 1] = q
        if (i + 1) % round(5 / dt) == 0:
            print(f'  {round((i + 1) * dt)} s of {t_end:.0f} s')
    return out
