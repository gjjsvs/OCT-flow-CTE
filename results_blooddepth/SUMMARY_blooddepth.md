# Blood over the full simulated depth (0-0.6 mm): global inversion with the real-phase-function EHF (Claude, 25 Nov 2026)

Error v_est - v_true in % of v_max (5 mm/s) at given depths. Fit: invert_global.py, every 5th MC plane, all lags.
"zfit" = only planes down to that depth are fitted. zstop = MC with the medium continuing below 0.6 mm (no bottom-boundary loss).

| data (MC, exact kinematics) | fitted to | 50 um | 100 | 150 | 200 | 300 | 400 | 500 | 580 |
|---|---|---|---|---|---|---|---|---|---|
| GK alpha 1 | 150 um | -2.1 | -2.3 | -2.6 | | | | | |
| GK alpha 1 | 300 um | -2.1 | -2.3 | -2.5 | -2.7 | -3.8 | | | |
| GK alpha 1 | 450 um | -2.5 | -2.6 | -2.9 | -3.1 | -4.2 | -6.7 | | |
| GK alpha 1 | 600 um | -2.5 | -2.6 | -2.9 | -3.1 | -4.2 | -6.7 | -10.8 | -14.3 |
| GK alpha 1, zstop | 300 um | -2.1 | -2.3 | -2.5 | -2.6 | -3.1 | | | |
| GK alpha 1, zstop | 600 um | -2.4 | -2.6 | -2.8 | -2.9 | -3.4 | -5.2 | -8.7 | -12.1 |
| GK alpha 0.49 | 600 um | -3.4 | -3.4 | -3.7 | -3.7 | -3.7 | -4.6 | -7.0 | -9.6 |

(mus z = 35/mm x z: 300 um = 10.5, 600 um = 21.)

- A uniform -2 to -3% bias down to 0.3 mm: the forward model is a few % fast in blood (rate ratio real-b EHF / MC 0.94-1.04).
- Below 0.3 mm the error grows steadily, to -12 to -14% at 0.58 mm. About 2 points of that is the MC bottom boundary
  (photons dropped below 0.6 mm; compare the zstop rows), the rest is exact kinematics (angle saturation), which the paraxial EHF lacks.
- Including the deep planes barely changes the shallow profile in blood (0.4 points at 50 um), unlike PS at mus = 10.
- Deeper than 0.6 mm there are no blood data yet: run_mc_stageC_deep.bat computes blood to the far wall (2 mm) and inverts it.
