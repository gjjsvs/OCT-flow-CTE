# Stage C (3D, exact kinematics): phase-function shape at fixed µs and g

Spheres: 4 µm PS, n_PS = 1.5744 (Ma et al. 2003), n_m = 1.3260, size spread 0.02: Mie g = 0.9249, g2 = 0.8520, γ = 1.97, size parameter 12.72.
Blood: Gegenbauer kernel α = 1 matched to <cos> = 0.96. Absorption in the MC runs: µa = 0/mm.
EHF = paraxial EHF 3D with plane velocity v(Z). Rates at the 1/e crossing; medians per regime band.
Photons deeper than zstop are dropped (biases the planes just above zstop).

## 4 µm PS spheres (µs = 1/mm, g = 0.925)

- XG: Gauss-Born(rho0=0.812 um), g = 0.9249, γ = (1-g2)/(1-g) = 2.77
- XH: HG(g=0.9249), g = 0.9249, γ = (1-g2)/(1-g) = 1.92
- XM: Mie(4 um, n=1.5744/1.3260, cv=0.02), g = 0.9249, γ = (1-g2)/(1-g) = 1.97
- P run: 1000000 photons, 9 s, events/photon 2.0, top 0.000, bottom 1.000
- XG run: 1000000 photons, 9 s, events/photon 2.3, top 0.007, bottom 0.986
- XH run: 1000000 photons, 9 s, events/photon 2.3, top 0.034, bottom 0.954
- XM run: 1000000 photons, 9 s, events/photon 2.3, top 0.033, bottom 0.958

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| single | 0-0.09 | - | - | - | - | - | 1.006 |
| weak | 0.09-0.3 | 1.000 | 1.001 | 1.052 | 1.049 | 1.051 | 1.074 |
| gap | 0.3-2 | 1.001 | 0.999 | 1.110 | 1.086 | 1.085 | 1.293 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.10 | nan | nan | nan | nan | nan | nan | 0.171 | 0.271 |
| 200 | 0.20 | 67 | 67 | 67 | 69 | 69 | 1.040 | 0.219 | 0.298 |
| 500 | 0.50 | 140 | 140 | 140 | 156 | 152 | 1.088 | 0.322 | 0.355 |
| 1000 | 1.00 | 172 | 172 | 172 | 187 | 182 | 1.059 | 0.439 | 0.417 |
| 1500 | 1.50 | 144 | 144 | 144 | 167 | 164 | 1.139 | 0.514 | 0.456 |
| 1900 | 1.90 | nan | nan | nan | 69 | 53 | nan | 0.548 | 0.472 |
| 2000 | 2.00 | nan | nan | nan | nan | nan | nan | 0.548 | 0.466 |

## 4 µm PS spheres (µs = 5/mm, g = 0.925)

- XG: Gauss-Born(rho0=0.812 um), g = 0.9249, γ = (1-g2)/(1-g) = 2.77
- XH: HG(g=0.9249), g = 0.9249, γ = (1-g2)/(1-g) = 1.92
- XM: Mie(4 um, n=1.5744/1.3260, cv=0.02), g = 0.9249, γ = (1-g2)/(1-g) = 1.97
- P run: 1000000 photons, 8 s, events/photon 10.0, top 0.000, bottom 1.000
- XG run: 1000000 photons, 15 s, events/photon 18.9, top 0.207, bottom 0.766
- XH run: 1000000 photons, 15 s, events/photon 16.9, top 0.224, bottom 0.754
- XM run: 1000000 photons, 15 s, events/photon 16.9, top 0.222, bottom 0.757

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| weak | 0.09-0.3 | - | - | - | - | - | 1.017 |
| gap | 0.3-2.5 | 0.998 | 1.002 | 1.119 | 1.215 | 1.209 | 1.616 |
| EHF small-angle | 2.5-2.66 | 1.000 | 1.007 | 1.040 | 1.131 | 1.138 | 2.205 |
| transport | 2.66398-10 | 1.000 | 0.975 | 0.496 | 0.602 | 0.602 | 2.208 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.50 | 59 | 58 | 59 | 61 | 63 | 1.076 | 0.520 | 0.530 |
| 200 | 1.00 | 184 | 184 | 187 | 215 | 237 | 1.292 | 0.588 | 0.578 |
| 500 | 2.50 | 535 | 535 | 538 | 565 | 612 | 1.144 | 0.707 | 0.662 |
| 1000 | 5.00 | 4585 | 4571 | 4515 | 1486 | 1998 | 0.436 | 0.776 | 0.731 |
| 1500 | 7.50 | 5155 | 5158 | 5081 | 2632 | 3153 | 0.612 | 0.793 | 0.757 |
| 1900 | 9.50 | 14351 | 14354 | 11535 | 8090 | 9016 | 0.628 | 0.781 | 0.750 |
| 2000 | 10.00 | 18687 | 18685 | 13844 | 10180 | 11249 | 0.602 | 0.749 | 0.724 |

## 4 µm PS spheres (µs = 10/mm, g = 0.925)

- XG: Gauss-Born(rho0=0.812 um), g = 0.9249, γ = (1-g2)/(1-g) = 2.77
- XH: HG(g=0.9249), g = 0.9249, γ = (1-g2)/(1-g) = 1.92
- XM: Mie(4 um, n=1.5744/1.3260, cv=0.02), g = 0.9249, γ = (1-g2)/(1-g) = 1.97
- P run: 1000000 photons, 8 s, events/photon 20.0, top 0.000, bottom 1.000
- XG run: 1000000 photons, 26 s, events/photon 44.3, top 0.412, bottom 0.574
- XH run: 1000000 photons, 24 s, events/photon 40.9, top 0.416, bottom 0.572
- XM run: 1000000 photons, 24 s, events/photon 41.4, top 0.415, bottom 0.573

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| weak | 0.09-0.3 | - | - | - | - | - | 1.028 |
| gap | 0.3-2.5 | 0.999 | 0.978 | 0.660 | 0.762 | 0.750 | 1.425 |
| EHF small-angle | 2.5-2.66 | 1.001 | 0.990 | 0.643 | 0.733 | 0.726 | 2.029 |
| transport | 2.66398-20 | 1.000 | 0.839 | 0.662 | 0.756 | 0.574 | 2.205 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 1.00 | 316 | 316 | 319 | 177 | 216 | 0.682 | 0.641 | 0.631 |
| 200 | 2.00 | 725 | 726 | 704 | 487 | 552 | 0.762 | 0.709 | 0.681 |
| 500 | 5.00 | 4834 | 4823 | 4672 | 1790 | 2259 | 0.467 | 0.787 | 0.757 |
| 1000 | 10.00 | 10215 | 10208 | 7949 | 4963 | 5750 | 0.563 | 0.811 | 0.797 |
| 1500 | 15.00 | 8340 | 8343 | 7805 | 5832 | 6291 | 0.754 | 0.812 | 0.806 |
| 1900 | 19.00 | 21163 | 21142 | 12572 | 11494 | 11836 | 0.559 | 0.798 | 0.791 |
| 2000 | 20.00 | 27526 | 27489 | 14302 | 13547 | 13860 | 0.504 | 0.756 | 0.755 |

## whole blood (µs = 35/mm, g = 0.96)

- XG: Gauss-Born(rho0=1.112 um), g = 0.9600, γ = (1-g2)/(1-g) = 2.88
- XH: HG(g=0.96), g = 0.9600, γ = (1-g2)/(1-g) = 1.96
- XM: GK(alpha=1, gGK=0.8743; g=0.9600), g = 0.9600, γ = (1-g2)/(1-g) = 2.35
- P run: 1000000 photons, 6 s, events/photon 21.0, top 0.000, bottom 1.000
- XG run: 1000000 photons, 25 s, events/photon 42.3, top 0.249, bottom 0.751
- XH run: 1000000 photons, 24 s, events/photon 37.6, top 0.261, bottom 0.739
- XM run: 1000000 photons, 23 s, events/photon 39.7, top 0.254, bottom 0.746

| band | µs z | rate P/EHF | rate XG/P | rate XH/XG | rate XM/XG | rate XM/EHF | power XM/EHF |
|---|---|---|---|---|---|---|---|
| gap | 0.3-2.5 | 1.000 | 1.018 | 0.415 | 0.672 | 0.678 | 1.089 |
| EHF small-angle | 2.5-5 | 0.999 | 0.967 | 0.470 | 0.691 | 0.668 | 1.390 |
| transport | 5-21 | 0.998 | 0.831 | 0.540 | 0.792 | 0.640 | 1.657 |

| z (µm) | µs z | EHF | P | XG | XH | XM | XM/EHF | rms sin θ XG | rms sin θ XM |
|---|---|---|---|---|---|---|---|---|---|
| 30 | 1.05 | 152 | 152 | 159 | 53 | 95 | 0.626 | 0.542 | 0.557 |
| 60 | 2.10 | 468 | 468 | 465 | 204 | 320 | 0.686 | 0.611 | 0.610 |
| 150 | 5.25 | 1735 | 1731 | 1667 | 736 | 1115 | 0.643 | 0.731 | 0.705 |
| 300 | 10.50 | 5056 | 5044 | 4494 | 2126 | 3314 | 0.655 | 0.793 | 0.769 |
| 450 | 15.75 | 8658 | 8648 | 6660 | 4040 | 5528 | 0.639 | 0.804 | 0.790 |
| 570 | 19.95 | 11271 | 11262 | 7622 | 5271 | 6721 | 0.596 | 0.788 | 0.778 |
| 600 | 21.00 | 11869 | 11858 | 7649 | 5457 | 6809 | 0.574 | 0.752 | 0.746 |
