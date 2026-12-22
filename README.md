# Panel flutter: model and wind tunnel test

A reduced-order model of a thin steel panel going into flutter at Mach 5.33, compared with
a wind tunnel test at DLR.

The panel is a clamped von Karman plate and the flow is first-order piston theory. The
model includes the heating of the panel, the pressure behind it, and the tension left from
welding it to its frame.

## Run it

    analysis_DLRPanel

This marches through the 25 s of the test, prints the table below and plots the model
against the measurement. It needs MATLAB R2022a or newer. So far it has only been run in GNU
Octave, not in MATLAB.

| File | |
| --- | --- |
| `analysis_DLRPanel.m` | test conditions, time marching and comparison |
| `create_ClampedPlateModel.m` | panel properties and structural matrices |
| `rhs_func_aero.m` | equations of motion |
| `dlr_panel_deflection.csv` | measured deflection |
| `animation/` | Python code for the animation |

## Result

Flutter starts at 3.4 s in the model and 3.3 s in the test. Typical peak to peak deflection
at the middle sensor, in panel thicknesses:

| Time [s] | Test | Model |
| --- | --- | --- |
| 4-5 | 10.1 | 8.1 |
| 6-7 | 13.9 | 12.8 |
| 8-9 | 16.4 | 11.9 |
| 10-11 | 17.9 | 13.2 |
| 12-13 | 18.4 | 14.0 |
| 14-15 | 18.4 | 14.6 |
| 16-17 | 16.8 | 14.9 |
| 18-19 | 16.1 | 15.6 |
| 20-21 | 13.7 | 15.9 |
| 22-23 | 13.1 | 16.6 |

The motion is irregular, so these numbers change a little from one computer to another.
The tension is set from the vibration measured before flutter. Nothing is fitted to the
flutter itself.

## Animation

    cd animation
    python draw_animation.py

This writes `panel_flutter.mp4`. It needs Python with numpy, scipy and matplotlib, and ffmpeg.
The curves come from a Python version of the model (`panel_model.py`), so they differ
slightly from the MATLAB run. `run_model.py` runs that model again.

## Data

D. Daub, S. Willems and A. Gülhan, *Journal of Sound and Vibration* 531 (2022), 116714,
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

`dlr_panel_deflection.csv` was read off figure 21c. It holds the lowest and highest
deflection in each 0.12 s, good to about 0.05 mm. The frequencies in `animation/` were read
off figure 22a in the same way. The panel properties and test conditions are from the same
paper.
