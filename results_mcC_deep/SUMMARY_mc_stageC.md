# Stage C (3D, exact kinematics): phase-function shape at fixed µs and g

Spheres: 4 µm PS, n_PS = 1.5744 (Ma et al. 2003), n_m = 1.3260, size spread 0.02: Mie g = 0.9249, g2 = 0.8520, γ = 1.97, size parameter 12.72.
Blood: Gegenbauer kernel α = 0.49 matched to <cos> = 0.96. Absorption in the MC runs: µa = 0/mm.
EHF = paraxial EHF 3D with plane velocity v(Z). Rates at the 1/e crossing; medians per regime band.
Photons deeper than zstop are dropped (biases the planes just above zstop).

## whole blood (µs = 35/mm, g = 0.96)

- XG: Gauss-Born(rho0=1.112 um), g = 0.9600, γ = (1-g2)/(1-g) = 2.88
- XH: HG(g=0.96), g = 0.9600, γ = (1-g2)/(1-g) = 1.96
- XM: GK(alpha=0.49, gGK=0.9617; g=0.9600), g = 0.9600, γ = (1-g2)/(1-g) = 1.95
- P run: 1000000 photons, 51 s, events/photon 70.0, top 0.000, bottom 1.000
- XG run: 1000000 photons, 126 s, events/photon 167.3, top 0.594, bottom 0.401
- XH run: 1000000 photons, 91 s, events/photon 159.9, top 0.596, bottom 0.399
- XM run: 1000000 photons, 96 s, events/photon 159.6, top 0.596, bottom 0.399

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| gap | 0.3-2.5 | 1.002 | 1.024 | 0.411 | 0.403 | 0.406 | 1.088 |
| EHF small-angle | 2.5-5 | 1.002 | 0.964 | 0.468 | 0.462 | 0.447 | 1.694 |
| transport | 5-70 | 1.001 | 0.624 | 0.903 | 0.901 | 0.500 | 2.786 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 3.50 | 953 | 955 | 922 | 436 | 431 | 0.452 | 0.719 | 0.701 |
| 200 | 7.00 | 2746 | 2750 | 2602 | 1104 | 1091 | 0.397 | 0.778 | 0.747 |
| 500 | 17.50 | 9783 | 9811 | 7371 | 4974 | 4926 | 0.504 | 0.812 | 0.797 |
| 1000 | 35.00 | 16104 | 16099 | 8673 | 7798 | 7761 | 0.482 | 0.814 | 0.812 |
| 1500 | 52.50 | 12285 | 12290 | 9195 | 8666 | 8660 | 0.705 | 0.814 | 0.814 |
| 1900 | 66.50 | 29621 | 29648 | 12138 | 12445 | 12451 | 0.420 | 0.806 | 0.802 |
| 2000 | 70.00 | 38516 | 38564 | 13264 | 13834 | 13852 | 0.360 | 0.754 | 0.758 |
