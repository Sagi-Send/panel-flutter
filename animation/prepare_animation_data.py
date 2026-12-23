"""Prepare visualization data from the simulation exported by MATLAB.

    python prepare_animation_data.py

Requires animation/matlab_results.mat from analysis_DLRPanel.m.
Writes animation_data.npz without integrating or rebuilding the model.
"""
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import butter, hilbert, sosfiltfilt, welch

from scipy.io import loadmat

HERE = Path(__file__).parent
FPS = 30
N_MOVING, N_HOLD = 465, 75      # 15.5 s of moving graphs, then 2.5 s with full graphs
T_LAST = 17.95                  # test time where the graphs stop [s]
CYCLES_PER_SECOND = 1.6         # speed of the slow motion, in flutter cycles per video second


def envelope(w, t_measured, dt):
    """Lowest and highest deflection in the same time slices as the measured curve."""
    half = (t_measured[1] - t_measured[0]) / 2
    slices = [w[int(max(0, (t - half) / dt)):int((t + half) / dt) + 1] for t in t_measured]
    smooth = lambda v: np.array([np.median(v[max(0, i - 2):i + 3]) for i in range(len(v))])
    return smooth(np.array([s.min() for s in slices])), smooth(np.array([s.max() for s in slices]))


def flutter_frequency(w, t, dt, onset):
    """Strongest frequency in the second around each time [Hz], smoothed."""
    f_max = []
    for t_mid in t:
        i = int(t_mid / dt)
        part = w[max(i - round(.5 / dt), int(onset / dt)):i + round(.5 / dt)]
        f, power = welch(part, 1 / dt, nperseg=1000, noverlap=750, nfft=8192)
        f_max.append(f[power.argmax()])
    return gaussian_filter1d(median_filter(np.array(f_max), 7, mode='nearest'), 5, mode='nearest')


def mode_shares(q, t, dt, onset):
    """Share of modes 1, 2, 3 and all higher ones in the mean-square deflection.

    The natural modes are orthogonal and all have the same modal mass, so the
    mean-square deflection of the plate is the sum of their squares.
    """
    shares = []
    for t_mid in t:
        part = q[max(int((t_mid - .5) / dt), int(onset / dt)):int((t_mid + .5) / dt)]
        energy = (part**2).mean(0)
        energy /= energy.sum()
        shares.append([*energy[:3], 1 - energy[:3].sum()])
    return np.array(shares)


def test_time_of_frames():
    """Test time shown in each frame: quick before flutter, slower once it starts."""
    speed = 1 + 1.3 * (1 - np.tanh((np.arange(N_MOVING - 1) / FPS - 1.0) / .2))
    t = np.r_[0, np.cumsum(speed)]
    return np.r_[T_LAST * t / t[-1], np.full(N_HOLD, T_LAST)]


def slow_motion(q, w, sensor, t_frame, low, high, dt):
    """Modal coordinates in each frame, in slow motion.

    Real time would be about 200 swings a second. The slow motion is made of short
    stretches of the run itself, each taken near the test time shown. Among all
    stretches it picks those that swing over the whole range between the model
    lines and that join smoothly, with the least total cost over the video.
    """
    n_frames, stretch, blend = len(t_frame), 19, 8
    band = butter(2, [90 * 2 * dt, 900 * 2 * dt], 'band', output='sos')
    phase = np.unwrap(np.angle(hilbert(sosfiltfilt(band, w))))
    f_flutter = np.median(np.diff(phase[int(10 / dt):int(24 / dt)])) / (2 * np.pi * dt)
    step = CYCLES_PER_SECOND / FPS / f_flutter / dt          # points of the run per frame
    velocity = np.gradient(q, axis=0) / (2 * np.pi * f_flutter * dt)

    def at(series, i):
        """The series between two saved points."""
        k = np.floor(i).astype(int)
        u = np.asarray(i - k)[..., None]
        return series[k] * (1 - u) + series[k + 1] * u

    n_stretch = int(np.ceil(n_frames / stretch))
    frames = np.arange(stretch)
    width = np.maximum(high - low, 1e-9)
    starts, cost, at_start, at_end = [], [], [], []
    for s in range(n_stretch):
        shown = np.minimum(s * stretch + frames, n_frames - 1)
        t_mid = t_frame[shown].mean()
        reach = .12 if t_mid < 4.5 else .7                   # how far from the time shown [s]
        first = max(int((t_mid - reach) / dt), 0)
        last = min(int((t_mid + reach) / dt), int(17.99 / dt) - int(stretch * step) - 2)
        k = np.arange(first, last)

        # 0 is the lower model line and 1 the upper one. Going past a line costs more
        w_k = at(w[:, None], k[:, None] + frames * step)[..., 0]
        height = (w_k - low[shown]) / width[shown]
        miss = np.c_[height.max(1) - 1, -height.min(1)]
        starts.append(k.astype(float))
        cost.append(15 * (miss**2 * np.where(miss > 0, 8, 1)).sum(1))

        # state at both ends, to compare neighbours: position, velocity and the sensor
        size = np.sqrt(2 * (q[k]**2).mean(0).sum() + 1e-9)
        for ends, i in ((at_start, k.astype(float)), (at_end, k + stretch * step)):
            position = at(q, i)
            ends.append(np.c_[position / size, at(velocity, i) / size,
                              8 / width[shown].mean() * position @ sensor])

    # shortest path through the stretches
    total, came_from = cost[0].copy(), []
    for s in range(1, n_stretch):
        jump = ((at_end[s - 1]**2).sum(1)[:, None] + (at_start[s]**2).sum(1)[None]
                - 2 * at_end[s - 1] @ at_start[s].T)
        through = total[:, None] + jump
        came_from.append(through.argmin(0))
        total = through.min(0) + cost[s]
    best = [total.argmin()]
    for back in came_from[::-1]:
        best.append(back[best[-1]])
    chosen = [starts[s][i] for s, i in enumerate(best[::-1])]

    # play them one after the other and blend out the small step at each join
    motion, gap = [], np.zeros(q.shape[1])
    for n in range(n_frames):
        s, j = divmod(n, stretch)
        if s and j == 0:
            gap = at(q, chosen[s - 1] + stretch * step) - at(q, chosen[s])
        fade = .5 * (1 + np.cos(np.pi * min(j / blend, 1))) if s else 0
        motion.append(at(q, chosen[s] + j * step) + gap * fade)
    return np.array(motion)


def prepare_animation_data(results):
    """Prepare plot histories and scene geometry from the MATLAB export."""
    q = results['q_sim']
    t_sim = results['t_sim']
    dt = float(t_sim[1] - t_sim[0])
    if not np.allclose(t_sim, np.arange(len(t_sim)) * dt):
        raise ValueError("Expected an evenly sampled MATLAB simulation starting at t=0.")
    t_measured = np.loadtxt(HERE / '../dlr_panel_deflection.csv', delimiter=',', skiprows=1)[:, 0]
    sensor = results['psi_sensor'] * 1e3
    w = q @ sensor
    low, high = envelope(w, t_measured, dt)
    t_frame = test_time_of_frames()
    to_frames = lambda v: np.interp(t_frame, t_measured, v)
    width = np.maximum(high - low, .15)
    motion = slow_motion(q, w, sensor, t_frame, to_frames(low),
                         to_frames(low) + to_frames(width), dt)
    h_mm = results['h'] * 1e3
    onset = float(results['model_onset'])
    t_after = np.round(np.arange(max(3.4, np.ceil(onset*10)/10), 18.01, .1), 2)
    to_k = 2 * np.pi * results['a'] / results['velocity']
    shape = results['psi_grid']
    nx, ny = len(results['x_grid']), len(results['y_grid'])
    # MATLAB flattened a meshgrid in column-major order.
    grid_modes = shape.reshape((shape.shape[0], ny, nx), order='F')
    return dict(
        t_frame=t_frame, motion=motion, grid_modes=grid_modes, sensor_modes=results['psi_sensor'],
        a=results['a'], b=results['b'], h=results['h'], mach=results['mach'],
        velocity=results['velocity'], sensor_x=results['sensor_x'], sensor_y=results['sensor_y'],
        x=results['x_grid'], y=results['y_grid'] + results['b']/2,
        t_temperature=results['t_temperature'], temperature_rise=results['temperature_rise'],
        t_envelope=t_measured, low=low/h_mm, high=high/h_mm,
        t_modes=results['t_linear'], k_modes=results['k_linear'],
        model_onset=onset, t_after=t_after,
        k_flutter=flutter_frequency(w, t_after, dt, onset)*to_k,
        shares=mode_shares(q, t_after, dt, onset))


if __name__ == '__main__':
    source = HERE / 'matlab_results.mat'
    if not source.exists():
        raise SystemExit('Run analysis_DLRPanel.m in MATLAB first to export simulation results.')
    print('Preparing animation from MATLAB results')
    results = loadmat(source, squeeze_me=True)
    np.savez_compressed(HERE / 'animation_data.npz', **prepare_animation_data(results))
