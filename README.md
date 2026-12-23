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

This marches through the 25 s of the test, prints the table below and plots the model
against the measurement.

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

## Animation

    cd animation
    python draw_animation.py

This writes `panel_flutter.mp4`.

## Data

D. Daub, S. Willems and A. Gülhan, *Journal of Sound and Vibration* 531 (2022), 116714,
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

`dlr_panel_deflection.csv` was read off figure 21c. It holds the lowest and highest
deflection in each 0.12 s, good to about 0.05 mm. The frequencies in `animation/` were read
off figure 22a in the same way. The panel properties and test conditions are from the same
paper.
