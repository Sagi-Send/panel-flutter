# Panel flutter: model and wind tunnel test

A reduced-order model of a thin steel panel going into flutter at Mach 5.33, compared with
a wind tunnel test at DLR.

The panel is a clamped von Karman plate and the flow is first-order piston theory. The
model includes the heating of the panel, the pressure behind it, and the tension left from
welding it to its frame.

<p align="center">
  <img src="docs/panel-flutter.gif" width="540" alt="Slow-motion panel flutter at Mach 5.33 with modeled temperature rise, frequency and deflection compared against the DLR wind tunnel test">
  <br>
  <a href="https://raw.githubusercontent.com/Sagi-Send/panel-flutter/main/docs/panel-flutter.mp4">Full-resolution video (MP4, 18 s)</a>
</p>

## Run it

    analysis_DLRPanel

This marches through the 25 s of the test, prints the table below, plots the
model against the measurement, and exports the MATLAB results to
`animation/matlab_results.mat`. The linearized modal analysis uses `fsolve`
(Optimization Toolbox).

| File | |
| --- | --- |
| `analysis_DLRPanel.m` | test conditions, time marching and comparison |
| `create_ClampedPlateModel.m` | panel properties and structural matrices |
| `rhs_func_aero.m` | equations of motion |
| `dlr_panel_deflection.csv` | measured deflection |
| `export_animation_results.m` | exports MATLAB histories and mode shapes |
| `animation/` | Python post-processing and visualization of the MATLAB results |

## Result

The linearized MATLAB model first becomes unstable at 3.12 s; flutter is
observed at 3.3 s in the test (marked in the animation). Typical peak to peak deflection
at the middle sensor, in panel thicknesses:

| Time [s] | Test | Model |
| --- | --- | --- |
| 4-5 | 10.1 | 10.9 |
| 6-7 | 13.9 | 12.1 |
| 8-9 | 16.4 | 12.6 |
| 10-11 | 17.9 | 13.6 |
| 12-13 | 18.4 | 13.8 |
| 14-15 | 18.4 | 14.6 |
| 16-17 | 16.8 | 15.1 |
| 18-19 | 16.1 | 16.1 |
| 20-21 | 13.7 | 16.3 |
| 22-23 | 13.1 | 16.8 |

## Animation

The committed animation data and video come from a run of `analysis_DLRPanel.m`.
MATLAB is the only simulation implementation. To regenerate the video, first run
the MATLAB analysis, then, with NumPy, SciPy, Matplotlib and FFmpeg installed:

    cd animation
    python prepare_animation_data.py
    python draw_animation.py

The first Python command reads `matlab_results.mat` and prepares the display
data (including slow-motion frames and modal shares). The second writes
`panel_flutter.mp4`. To render the committed results without rerunning MATLAB,
run only the second command.

## Data

D. Daub, S. Willems and A. Gülhan, *Journal of Sound and Vibration* 531 (2022), 116714,
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

`dlr_panel_deflection.csv` was read off figure 21c. It holds the lowest and highest
deflection in each 0.12 s, good to about 0.05 mm. The frequencies in `animation/` were read
off figure 22a in the same way. The panel properties and test conditions are from the same
paper.
