# Stage C (3D, exact kinematics): phase-function shape at fixed µs and g

Spheres: 4 µm PS, n_PS = 1.5744 (Ma et al. 2003), n_m = 1.3260, size spread 0.02: Mie g = 0.9249, g2 = 0.8520, γ = 1.97, size parameter 12.72.
Blood: Gegenbauer kernel α = 0.49 matched to <cos> = 0.96. Absorption in the MC runs: µa = 0/mm.
EHF = paraxial EHF 3D with plane velocity v(Z). Rates at the 1/e crossing; medians per regime band.
Photons deeper than zstop are dropped (biases the planes just above zstop).

## whole blood (µs = 35/mm, g = 0.96)

- XG: Gauss-Born(rho0=1.112 um), g = 0.9600, γ = (1-g2)/(1-g) = 2.88
- XH: HG(g=0.96), g = 0.9600, γ = (1-g2)/(1-g) = 1.96
- XM: GK(alpha=0.49, gGK=0.9617; g=0.9600), g = 0.9600, γ = (1-g2)/(1-g) = 1.95
- P run: 1000000 photons, 6 s, events/photon 21.0, top 0.000, bottom 1.000
- XG run: 1000000 photons, 25 s, events/photon 42.3, top 0.249, bottom 0.751
- XH run: 1000000 photons, 23 s, events/photon 37.6, top 0.261, bottom 0.739
- XM run: 1000000 photons, 25 s, events/photon 37.5, top 0.261, bottom 0.739

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| gap | 0.3-2.5 | 1.000 | 1.018 | 0.415 | 0.408 | 0.412 | 1.089 |
| EHF small-angle | 2.5-5 | 0.999 | 0.967 | 0.470 | 0.463 | 0.447 | 1.695 |
| transport | 5-21 | 0.998 | 0.831 | 0.540 | 0.532 | 0.442 | 2.360 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 1.05 | 152 | 152 | 159 | 53 | 52 | 0.344 | 0.542 | 0.564 |
| 60 | 2.10 | 468 | 468 | 465 | 204 | 200 | 0.428 | 0.611 | 0.610 |
| 150 | 5.25 | 1735 | 1731 | 1667 | 736 | 725 | 0.418 | 0.731 | 0.688 |
| 300 | 10.50 | 5056 | 5044 | 4494 | 2126 | 2085 | 0.412 | 0.793 | 0.747 |
| 450 | 15.75 | 8658 | 8648 | 6660 | 4040 | 3990 | 0.461 | 0.804 | 0.769 |
| 570 | 19.95 | 11271 | 11262 | 7622 | 5271 | 5214 | 0.463 | 0.788 | 0.759 |
| 600 | 21.00 | 11869 | 11858 | 7649 | 5457 | 5406 | 0.456 | 0.752 | 0.731 |
