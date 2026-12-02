# FM Communication Link with Pre-emphasis / De-emphasis

Software Defined Communication System, Project B
Author: Shreyes Barthwal (HD.SC.U4AID25014), AIDS. Supervisor: Dr. Ajit Debnath.

A simulation of an FM link where a pre-emphasis filter sits just before the transmitter's
modulator and a de-emphasis filter sits just after the receiver's demodulator. It compares
the link with and without these stages (spectrum, bandwidth, output SNR vs CNR, deviation,
time constant) and checks the results against FM theory.

## Contents
| Folder | What it is |
|---|---|
| `web/index.html` | Interactive page: block diagram + manual simulation. Double-click to open in any browser. No install, works offline. |
| `python/fm_preemphasis_sim.py` | Full simulation. Prints tables and saves 5 figures. |
| `matlab/fm_preemphasis_sim.m` | Same simulation in MATLAB (no toolboxes, R2016b or later). |
| `figures/` | Plots produced by the Python script. |
| `report/` | Project report (Word). |

## Run the web page
Open `web/index.html`. Use the **Manual simulation** tab: change tone frequencies, deviation,
time constant and CNR to see plain FM (grey) against pre-/de-emphasis (orange).

## Run the Python simulation
Needs Python 3.8+.
```
cd python
pip install -r requirements.txt
python fm_preemphasis_sim.py
```
Figures `fig1_...png` to `fig5_...png` are saved in the folder you run it from.
Edit the parameters at the top of the script (`df`, `tau`, `W`, `tones`) to experiment.

## Run the MATLAB simulation
Open `matlab/fm_preemphasis_sim.m` in MATLAB and press Run. Parameters are in the structure `p`
near the top. Note: random numbers differ from Python, so values are close but not identical.

## Method (short)
Message -> pre-emphasis `1 + j2*pi*f*tau` -> rescale to unit peak (so deviation and bandwidth
are unchanged) -> FM modulator -> AWGN -> discriminator -> de-emphasis `1/(1 + j2*pi*f*tau)`
-> 15 kHz low-pass. Defaults: fs = 480 kHz, W = 15 kHz, deviation = 75 kHz, tau = 75 us.

## Expected results (Python defaults)
Output SNR improves by about 3.5 dB overall and by about 8 dB on the 14 kHz tone, with no
bandwidth increase. The benefit only appears above the FM threshold (CNR above about 24 dB).
Ideal improvement for a flat-spectrum message is 13.2 dB (an upper bound).
