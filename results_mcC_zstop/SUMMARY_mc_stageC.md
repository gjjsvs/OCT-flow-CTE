# Stage C (3D, exact kinematics): phase-function shape at fixed µs and g

Spheres: 4 µm PS, n_PS = 1.5744 (Ma et al. 2003), n_m = 1.3260, size spread 0.02: Mie g = 0.9249, g2 = 0.8520, γ = 1.97, size parameter 12.72.
Blood: Gegenbauer kernel α = 1 matched to <cos> = 0.96. Absorption in the MC runs: µa = 0/mm.
EHF = paraxial EHF 3D with plane velocity v(Z). Rates at the 1/e crossing; medians per regime band.
Photons deeper than zstop are dropped (biases the planes just above zstop).

## whole blood (µs = 35/mm, g = 0.96)

- XG: Gauss-Born(rho0=1.112 um), g = 0.9600, γ = (1-g2)/(1-g) = 2.88
- XH: HG(g=0.96), g = 0.9600, γ = (1-g2)/(1-g) = 1.96
- XM: GK(alpha=1, gGK=0.8743; g=0.9600), g = 0.9600, γ = (1-g2)/(1-g) = 2.35
- P run: 1000000 photons, 8 s, events/photon 52.5, top 0.000, bottom 1.000
- XG run: 1000000 photons, 59 s, events/photon 123.0, top 0.515, bottom 0.484
- XH run: 1000000 photons, 57 s, events/photon 115.9, top 0.518, bottom 0.481
- XM run: 1000000 photons, 56 s, events/photon 119.5, top 0.517, bottom 0.481

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| gap | 0.3-2.5 | 1.001 | 1.016 | 0.418 | 0.675 | 0.680 | 1.087 |
| EHF small-angle | 2.5-5 | 1.001 | 0.965 | 0.471 | 0.691 | 0.668 | 1.390 |
| transport | 5-21 | 1.003 | 0.845 | 0.548 | 0.799 | 0.654 | 1.789 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 1.05 | 152 | 152 | 158 | 54 | 95 | 0.628 | 0.615 | 0.620 |
| 60 | 2.10 | 468 | 468 | 464 | 205 | 321 | 0.687 | 0.664 | 0.662 |
| 150 | 5.25 | 1735 | 1738 | 1667 | 738 | 1116 | 0.643 | 0.752 | 0.734 |
| 300 | 10.50 | 5056 | 5064 | 4569 | 2157 | 3368 | 0.666 | 0.799 | 0.784 |
| 450 | 15.75 | 8658 | 8687 | 6803 | 4283 | 5765 | 0.666 | 0.810 | 0.803 |
| 570 | 19.95 | 11271 | 11315 | 7838 | 5739 | 7034 | 0.624 | 0.813 | 0.809 |
| 600 | 21.00 | 11869 | 11916 | 7999 | 6028 | 7247 | 0.611 | 0.813 | 0.809 |
