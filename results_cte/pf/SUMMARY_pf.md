# Correlation transfer at other phase functions and scattering coefficients (8-9 Dec 2026)

Code: `cte_kernel.py --pf gk:<alpha>|mie:<d> --mus <1/mm>` with the sets `pshallow` (900 um slab, gates 100-850 um) and
`pdeep` (2 mm slab, matched and static backdrop, gates 800-2300 um) on the two-profile basis `prof` (Poiseuille and skewexp
in the 2 mm channel, 5 mm/s; K[i, i] / G0 is the second moment of profile i); `compare_cte_pf.py` (stages `project`, `alpha`,
`ps`), `plot_cte_pf.py` (pf.png), `plot_kgrid_jitter.py` (kgrid_jitter.png). MC: `run_mc_gated.py --ps-d 5 --media ps5 ps10`
(results_mcG12_d5; 10^7 walk pairs, cap 15 deg, 2 mm channel, Poiseuille, 5 mm/s, no backdrop; 1059 s and 1702 s).
Tables: alpha_fine.md (alpha 1.7 against 0.49, refined wavenumber grids, with the grid convergence), ps.md (PS against the MC).
alpha.md, alpha_kx.md and ps_std.md are earlier stages (standard grid; kept, superseded).

## 1. The wavenumber grid of the lateral weight was too coarse for weak backscatter

The gate signal is the lateral transform Gh(k; l) of the light returning at path length l, integrated over the transverse
wavenumber k with the beam's weight (w = 31.5 um; `cte_beam.lateral_weight`, cubic spline in k). At a fixed path length the
light returns mostly in a ring about half a path length from the axis (a stiff path that turns round), so Gh oscillates in k
with a period of about 2 pi / (0.48 l), and the signal on the axis is what remains of lobes that cancel. The standard grid
(`run_cte_beam.kgrid`, three wavenumbers per octave) puts 3.8 / n points in the n-th period at every depth, which resolves
the first lobe only. The error moves with depth as the lobes slide over the grid (period in depth: the grid ratio 1.26).
It shows as a gate-to-gate jitter; kgrid_jitter.png.

Refinement: `--kadd name:klo:khi:dk` (uniform) or `name:klo:khi:g<n>` (geometric), files `_kx<name>`, merged by
`--stage gates --kuse <names>` (default: standard grid only, so earlier results reproduce). Thin slab: A, B = uniform steps
giving spacing 0.002 and 0.001 /um between 0.006 and 0.031 /um (43 and 52 wavenumbers against 30). Deep: M, Q = 6 and 12
per octave between 0.001 and 0.032 /um (42 and 72 against 27).

Largest error of the standard grid against the finest, and of the middle grid against the finest (% of <Omega^2>, Poiseuille;
the signal has the same size with the opposite sign):

| | thin slab, gates 100-850 um | | deep, gates 800-2300 um | |
|---|---|---|---|---|
| | standard | A (against A + B) | standard | M (against M + Q) |
| GK alpha 0.49 | 0.28 (skewexp 0.57) | 0.07 | 0.37 (skewexp 0.64) | 0.04 |
| GK alpha 1.7 | 3.97 (skewexp 2.16; sliding bins 5.6) | 1.14 | 4.76 | 0.12 |

- With the finest grids the two sets agree at the gates they share (800, 850 um): +0.17 %, +0.14 % at alpha 1.7
  (standard grid: +4.9 %, -2.6 %).
- Consequence for the blood kernels already validated (alpha 0.49; results_cte/wide, results_cte/invert, the whole-curve
  solves): a grid error of up to 0.4 % for Poiseuille and 0.6 % for skewexp, oscillating with depth, below 0.1 % at the gates
  shallower than 500 um. It is inside the agreement with the gated MC quoted there (0.2-0.6 % mean abs); it does not explain the 1-2 %
  deviations below the wall at 2.5-3.1 mm (the error falls with depth: 0.2 % at 2.1-2.3 mm). The full-basis kernels
  (`wshallow`, `wide`) have not been recomputed on the finer grid; for a phase function with weaker backscatter than
  GK 0.49 they must be.
- The PS media have no negative lobes at the shallow gates (backscatter 4 pi p(180 deg) = 0.041 against 0.0106 and 0.0013):
  leaving out every other wavenumber changes the signal by 1-2 % there, against 5 % (alpha 0.49) and 100 % (alpha 1.7).

## 2. Blood: GK alpha 1.7 against alpha 0.49 (plan a')

Same g = 0.96 and mu_s = 35 /mm. alpha 0.49: g2 = 0.9220, 4 pi p(180 deg) = 0.0106; alpha 1.7: g2 = 0.8951,
4 pi p(180 deg) = 0.0013 (ratio 0.128). Refined grids (A + B, M + Q); N = 48 to 850 um, N = 32 below; the Legendre series of
alpha 1.7 is short (delta-M fraction 1.7e-9 at N = 48, 3e-6 at N = 32), so the ordinates are not the limit there.
Ratio alpha 1.7 / alpha 0.49 per gate (pf.png, alpha_fine.md):

| gate (um) | <Omega^2>, Poiseuille | <Omega^2>, skewexp | signal G(Z, 0) | velocity scale (sqrt, Poiseuille) |
|---|---|---|---|---|
| 100 | 2.16 | 2.23 | 0.120 | 1.47 |
| 200 | 2.54 | 2.76 | 0.089 | 1.60 |
| 300 | 2.33 | 2.71 | 0.097 | 1.53 |
| 500 | 1.65 | 2.18 | 0.166 | 1.28 |
| 700 | 1.33 | 1.90 | 0.271 | 1.15 |
| 850 | 1.22 | 1.75 | 0.365 | 1.11 |
| 1000 | 1.16 | 1.61 | 0.465 | 1.08 |
| 1500 | 1.11 | 1.27 | 0.739 | 1.06 |
| 2000 | 1.07 | 1.12 | 0.882 | 1.03 |
| 2300 (blood at rest below 2 mm) | 1.01 | 1.07 | 0.925 | 1.01 |

- The diffusive scaling <Omega^2> ~ 1 / (1 - g2), ratio 0.744 at every gate, is not what the gates show: the ratio is above
  1 at every gate to 2.3 mm. With 8 times less backscatter the light detected at a shallow gate holds far fewer paths
  that turn round in one event near the gate and relatively more that wander, and these carry the Doppler variance.
- The signal ratio starts near the backscatter ratio (0.12 at 100 um, 0.09 at 200 um) and rises to 0.9 at the wall: the
  attenuation with depth is much weaker at alpha 1.7 (the signal falls 290 times from 100 um to 2.3 mm against 2250 times).
- The ratio depends on the profile (skewexp 1.75 against Poiseuille 1.22 at 850 um), so a wrong alpha is not one scale
  factor on the velocity: it changes the shape of the fitted profile. A fit with alpha 0.49 of data that obey alpha 1.7
  would be high by 47-60 % in velocity at 100-300 um and by 3-8 % from 1 to 2 mm (Poiseuille; the square root of the ratio).
- Not done: an MC at alpha 1.7 (the transfer model is validated against the gated MC at alpha 0.49 and for the PS
  media only), other mu_s or g, the measured phase function of blood itself. Which alpha holds for flowing blood is open
  (memory note blood-phase-function-alpha-open); the PS phantom does not depend on it.

## 3. PS spheres of 5 um at 10 and 5 /mm against the gated MC

Mie phase function of 5 um PS at 1310 nm in n = 1.326 (g = 0.889, 4 pi p(180 deg) = 0.041; Legendre series ends near
l = 40, so N = 32 holds it). Transfer model: thin slab to 800 um, 2 mm slab from 850 um, N = 32, standard wavenumber grid,
beam weight w = 31.5 um; MC moments in bins of +-25 um smoothed in depth as the model (the PS media have gates every 10 um).

| mu_s | <Omega^2> model / MC - 1, 100-1950 um | mean abs | signal model / MC (normalised at 500 um) | MC s.e. per gate |
|---|---|---|---|---|
| 10 /mm | -0.4 to +1.0 % (largest at 300 um) | 0.35 % | 0.992-1.025 | 0.07-0.44 % |
| 5 /mm | -1.1 % (100 um) to +1.8 % (450-550 um) | 0.95 % | 1.000-1.031 | 0.08-0.32 % |

- Ordinates, thin slab at 5 /mm: N = 48 against N = 32 changes <Omega^2> by -0.0 to -0.3 % and the signal by up to
  +0.25 %: not the cause of the +1 to +1.8 % at 300-800 um.
- Open at 5 /mm: the model is 1-2 % high between 300 and 1300 um and 1.1 % low at 100 um. (a) The transfer model has no
  beam-transit term (decorrelation by translation through the beam, about 2 v^2 / w0^2): it is 1 % of the MC's moment at
  100 um for this medium (0.4 % for blood, 0.5 % at 10 /mm) and would account for the low first gate, not for the high
  values. (b) The MC's cap angle of 15 deg and the single lateral weight w for all depths have not been varied for these
  media. (c) The wavenumber grid of the deep set (refinement M running at the time of writing; the bump of +1.4-1.7 % at
  1050-1150 um may be of that kind).
- At these scattering levels (mean free path 100-200 um) the plain EHF is the cheaper model for the shallow gates; that
  comparison has not been made here.

## 4. Use

- Other media: `cte_kernel.py --stage solve --set pshallow|pdeep --N .. --pf .. --mus .. --part i/n`, then `--stage gates`
  with the same `--pf --mus`; add `--kadd` runs and `--kuse` for weak backscatter. Check the grid by comparing two levels.
- Raw solves `k_p*` are not in git (copy in `D:\users\Gijs\Flow\cte_kernel_solves`); the per-gate files are.

## Update 10 Dec 2026: PS deep gates on the refined wavenumber grid (`ps_kxM.md`, `pf_ps_kxM.npz`)

`cte_kernel.py --set pdeep --pf mie:5 --mus 5|10 --kadd M:0.001:0.032:g2` (42 wavenumbers against 27), then
`compare_cte_pf.py --stage ps --NS 32 --NS2 48 --kxd M --tag _kxM`. Standard against refined grid, gates 800-2300 um:
<Omega^2> of Poiseuille within 0.42 % (one gate 0.67 %, 2300 um at 5 /mm), skewexp within 1.0 %, signal within 0.5 %.
Against the gated MC with the refined deep gates: 10 /mm mean abs 0.30 % (was 0.35), largest +0.97 % at 300 um;
5 /mm mean abs 0.92 % (was 0.95), largest +1.81 % at 550 um. So the wavenumber grid is not the cause of the 1-2 %
excess at 5 /mm around 450-550 um (those gates are from the thin slab, whose grid was not refined here), and the
numbers quoted above stand. `ps.md` and `pf_ps.npz` (standard grid) are unchanged.

## Update 10 Dec 2026: gated MC at alpha 1.7 (`amc.md`, `pf_amc.npz`; MC in results_mcG12_a17)

The statement in section 2 that there is no MC at alpha 1.7 is superseded: one gated MC run (Poiseuille, 10^7 walk
pairs) now exists. `compare_cte_pf.py --stage amc --kxs std A AB --kxd std M MQ`: <Omega^2> of the transfer model
against the MC at 100-1950 um: standard grid mean abs 1.51 % (largest -4.40 %), grids A / M 0.44 % (-1.65 % at
1150 um), AB / MQ 0.46 % (-1.54 %); mean -0.3 %. The jitter of the standard grid is confirmed as a model artefact.
Signal ratio model / MC drifts by 13 % from 100 um to 1.95 mm (3 % for the PS media), not examined. Details and
caveats in results_mcG12_a17/SUMMARY_a17.md.
