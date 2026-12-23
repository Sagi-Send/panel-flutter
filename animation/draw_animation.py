"""Draws the animation from animation_data.npz, in the style of a MATLAB figure.

    python draw_animation.py               writes panel_flutter.mp4, needs ffmpeg
    python draw_animation.py --frame 300   writes one frame as a picture
"""
import argparse
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter

import panel_model as pm

HERE = Path(__file__).parent
FPS = 30
T_ONSET = 3.3
H_MM = pm.H * 1e3

BLUE, ORANGE, YELLOW, PURPLE = (0, .45, .74), (.85, .33, .10), (.93, .69, .13), (.494, .184, .556)
GRAY, DARK = '.70', '.25'
PARULA = LinearSegmentedColormap.from_list('parula', [
    [0.2422, 0.1504, 0.6603], [0.2647, 0.2030, 0.7843], [0.2783, 0.2716, 0.8983],
    [0.2802, 0.3478, 0.9671], [0.2586, 0.4270, 0.9977], [0.1861, 0.5037, 0.9797],
    [0.1540, 0.5902, 0.9218], [0.1085, 0.6669, 0.8734], [0.0232, 0.7178, 0.7827],
    [0.1420, 0.7538, 0.6695], [0.2178, 0.7843, 0.5437], [0.3920, 0.8022, 0.3949],
    [0.6050, 0.7910, 0.2447], [0.7906, 0.7575, 0.1696], [0.9395, 0.7287, 0.2017],
    [0.9971, 0.7802, 0.2229], [0.9628, 0.8705, 0.1696], [0.9595, 0.9287, 0.1289],
    [0.9769, 0.9839, 0.0805]], 256)

plt.rcdefaults()
plt.rcParams.update({
    'font.family': 'cmr10', 'mathtext.fontset': 'cm', 'axes.formatter.use_mathtext': True,
    'axes.unicode_minus': False, 'font.size': 21, 'axes.labelsize': 25, 'axes.titlesize': 23,
    'axes.linewidth': 1.1, 'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.major.size': 7, 'ytick.major.size': 7})


def load_data():
    d = dict(np.load(HERE / 'animation_data.npz'))
    read = lambda path: np.loadtxt(HERE / path, delimiter=',', skiprows=1).T
    t, low, high = read('../dlr_panel_deflection.csv')
    d['measured'] = t, low / H_MM, high / H_MM
    t, f = read('dlr_panel_frequency.csv')
    d['measured_k'] = t, f * 2 * np.pi * pm.A / pm.U_INF

    # the plate on a grid, in plate thicknesses
    d['x'], d['y'] = np.linspace(0, pm.A, 49), np.linspace(0, pm.B, 31)
    to_grid = np.einsum('nr,nyx->ryx', d['V'], pm.shapes_at(d['x'], d['y']))
    sensor = d['V'].T @ pm.shapes_at(np.array([pm.SENSOR]), np.array([pm.B / 2]))[:, 0, 0]
    d['w'] = np.einsum('tr,ryx->tyx', d['motion'], to_grid) / pm.H
    d['w_sensor'] = d['motion'] @ sensor / pm.H
    return d


def draw_panel(fig, d, n):
    ax = fig.add_axes([-.03, .675, 1.06, .255], projection='3d', computed_zorder=False)
    X, Y = np.meshgrid(d['x'] / pm.A, d['y'] / pm.B)
    w, limit = d['w'][n], 2.9 / H_MM
    ax.plot_surface(X, Y, w, facecolors=PARULA(Normalize(-limit, limit)(w)), rstride=1, cstride=1,
                    edgecolor=(0, 0, 0, .45), linewidth=.35, shade=False, antialiased=True,
                    clip_on=False)
    ax.plot([pm.SENSOR / pm.A], [.5], [d['w_sensor'][n]], 'o', ms=15, mfc='k', mec='w', mew=1.5,
            zorder=20)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(-3.6 / H_MM, 3.6 / H_MM)
    ax.view_init(30, -64)
    ax.set_box_aspect((2.2, 2.2 * pm.B / pm.A, .62), zoom=1.16)
    ax.set_xticks([0, .5, 1], ['0', '', '1'])
    ax.set_yticks([0, 1])
    ax.set_zticks([-5, 0, 5], ['$-5$', '0', '5'])
    ax.tick_params(labelsize=19, pad=3)
    ax.tick_params(axis='z', labelsize=14, pad=2)
    ax.set_xlabel(r'$x/a$', labelpad=9, size=26)
    ax.set_ylabel(r'$y/b$', labelpad=6, size=26)
    ax.set_zlabel(r'$w/h$', labelpad=9, size=23)
    ax.patch.set_visible(False)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor('w')
        axis.pane.set_edgecolor('.7')
        axis._axinfo['grid'].update(color=(.85, .85, .85), linewidth=.8)


def draw_temperature(fig, t):
    """Panel temperature rise from the same heating model used in time marching."""
    ax = fig.add_axes([.12, .584, .84, .083])
    times = np.linspace(0, t, 180)
    ax.plot(times, pm.heating(times), color=ORANGE, lw=3.5)
    if t >= T_ONSET:
        ax.axvline(T_ONSET, color=DARK, ls='--', lw=2.2)
    ax.set_xlim(0, 18)
    ax.set_ylim(0, 34)
    ax.set_yticks([0, 15, 30])
    ax.set_xticks(range(0, 19, 3), [''] * 7)
    ax.tick_params(axis='y', pad=10)
    ax.set_ylabel(r'$\Delta T$ (K)', size=22)
    ax.yaxis.set_label_coords(-.088, .5)


def draw_modes(fig, d, t):
    """Reduced frequency: the modes until flutter starts, then the flutter itself."""
    ax = fig.add_axes([.12, .295, .84, .244])
    t_m, k_m = d['measured_k']
    # the measured spectrum shows no clear peak between 1.2 and 3 s
    for part in ((t_m < 1.2), (t_m > 3)):
        i = part & (t_m <= t)
        if i.sum() > 1:
            ax.fill_between(t_m[i], k_m[i] - .022, k_m[i] + .022, color=GRAY, lw=0)
    i = d['t_modes'] <= t
    for mode, color in ((2, YELLOW), (1, ORANGE), (0, BLUE)):
        ax.plot(d['t_modes'][i], d['k_modes'][i, mode], color=color, lw=3.5)
    i = d['t_after'] <= t
    ax.plot(d['t_after'][i], d['k_flutter'][i], color=BLUE, lw=3.5)
    if t >= T_ONSET:
        ax.axvline(T_ONSET, color=DARK, ls='--', lw=2.2)
        ax.text(T_ONSET, 1.035, 'Flutter onset', transform=ax.get_xaxis_transform(),
                ha='center', va='bottom', color=DARK, size=22)
    ax.set_xlim(0, 18)
    ax.set_ylim(.28, 1.52)
    ax.set_yticks([.4, .7, 1], ['0.4', '0.7', '1'])
    ax.set_xticks(range(0, 19, 3), [''] * 7)
    ax.set_ylabel(r'Reduced frequency $k$', size=22)
    ax.yaxis.set_label_coords(-.088, .5)
    ax.legend(handles=[Patch(color=GRAY, label='DLR test'),
                       Line2D([], [], color=BLUE, lw=4, label='Model')],
              loc='lower right', bbox_to_anchor=(1, 1.02), frameon=False, fontsize=22,
              ncol=2, handlelength=1.3, columnspacing=1.1, borderaxespad=0,
              borderpad=0, handletextpad=.5)
    draw_shares(ax.inset_axes([6.55, .905, 11, .50], transform=ax.transData, zorder=9), d, t)


def draw_shares(ax, d, t):
    i = d['t_after'] <= t
    modes = [(BLUE, '1'), (ORANGE, '2'), (YELLOW, '3'), (PURPLE, '4+')]
    for mode, (color, label) in enumerate(modes):
        ax.plot(d['t_after'][i], d['shares'][i, mode], color=color, lw=3, label=label,
                zorder=5-mode)
    ax.set_xlim(3, 18)
    ax.set_ylim(0, .8)
    ax.set_yticks([0, .4, .8])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_xticks(range(3, 19, 3))
    ax.tick_params(labelsize=17, length=5, pad=5)
    ax.set_xlabel('Time (s)', size=18, labelpad=1)
    ax.set_ylabel('Modal share', size=18, labelpad=4)
    ax.legend(loc='upper right', frameon=False, ncol=4, fontsize=18, handlelength=1,
              columnspacing=.9, handletextpad=.35, borderaxespad=.15)


def draw_deflection(fig, d, n, t):
    ax = fig.add_axes([.12, .098, .84, .174])
    t_m, low, high = d['measured']
    i = t_m <= t
    ax.fill_between(t_m[i], low[i], high[i], color=GRAY, lw=0)
    i = d['t_envelope'] <= t
    ax.plot(d['t_envelope'][i], d['low'][i], color=BLUE, lw=4)
    ax.plot(d['t_envelope'][i], d['high'][i], color=BLUE, lw=4)
    ax.plot(t, d['w_sensor'][n], 'o', ms=15, mfc='k', mec='w', mew=1.5, zorder=6, clip_on=False)
    if t >= T_ONSET:
        ax.axvline(T_ONSET, color=DARK, ls='--', lw=2.2)
    ax.set_xlim(0, 18)
    ax.set_ylim(-12, 12)
    ax.set_yticks([-10, 0, 10])
    ax.tick_params(axis='y', pad=10)
    ax.set_xticks(range(0, 19, 3))
    ax.tick_params(axis='x', pad=9)
    ax.set_xlabel('Time (s)', size=23, labelpad=2)
    ax.set_ylabel(r'Deflection $w/h$', size=22)
    ax.yaxis.set_label_coords(-.088, .5)


def draw_frame(fig, d, n):
    fig.clf()
    t = d['t_frame'][n]
    fig.text(.5, .963, f'Panel flutter at Mach {pm.MACH}', ha='center', va='center', size=39)
    fig.text(.5, .925, 'Slow-motion simulation', ha='center', va='center', size=23, color=DARK)
    draw_panel(fig, d, n)
    draw_temperature(fig, t)
    draw_modes(fig, d, t)
    draw_deflection(fig, d, n, t)
    fig.text(.5, .014, r'Data adapted from Daub, Willems & G$\ddot{\mathrm{u}}$lhan '
             '(2022), J. Sound Vib. 531, CC BY 4.0', ha='center', size=17, color=DARK)


def write_video(fig, d, path):
    n_frames = len(d['t_frame'])
    ffmpeg = subprocess.Popen(
        ['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba',
         '-s', '1080x1350', '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-crf', '16',
         '-pix_fmt', 'yuv420p', str(path)], stdin=subprocess.PIPE)
    for n in range(n_frames):
        draw_frame(fig, d, n)
        fig.canvas.draw()
        ffmpeg.stdin.write(bytes(fig.canvas.buffer_rgba()))
        if (n + 1) % 60 == 0:
            print(f'{n + 1} of {n_frames} frames')
    ffmpeg.stdin.close()
    if ffmpeg.wait() != 0:
        raise SystemExit('ffmpeg could not write the video')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Draw the panel flutter animation')
    parser.add_argument('--frame', type=int, help='draw only this frame, 0 to 539')
    args = parser.parse_args()

    data = load_data()
    figure = plt.figure(figsize=(10.8, 13.5), dpi=100, facecolor='w')
    if args.frame is not None:
        draw_frame(figure, data, args.frame)
        figure.savefig(HERE / f'frame_{args.frame}.png')
    else:
        write_video(figure, data, HERE / 'panel_flutter.mp4')
