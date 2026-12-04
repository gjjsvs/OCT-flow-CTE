# Model C's response to the backdrop from one set of chains (Claude, 4 Dec 2026)

Asked by Gijs after results_modelC/case_static6/SUMMARY_static6_legdiff.md. There, independent static and matched
runs carried 3-7 % chain noise per band. That was too much to tell whether leg diffusion with end delay removes model
C's over-response to the backdrop at 2-3 mm.

## Method

`WidePaths.run(zbelow=)` / `run_model_c.py --tag-below Z` (off by default) splits off Hbelow, the part of the wide
histogram from scores whose path has been deeper than Z. That includes the first vertex, any later vertex and, with
`leg_diff`, any sub-step of a leg. A path that stays above 2 mm has the same weight in the static medium as in the
medium cut at 2 mm (matched backdrop), and the matched model kills a chain at any sub-step below zmed. So
G1_matched + H - Hbelow is the matched model from the same chains as the static G1_static + H. The share of the power
from paths below the wall, 1 - G_matched / G_static, then has no noise from two independent runs. The errors come from
8 groups of batches of the one run (Hg, Hgb in the wide file).

Checks:
- **CPU** (`test_model_c_tag.py`, logs/test_model_c_tag.log):
  - Off: bit for bit equal to the committed code.
  - On: H, Hb, Hs and the stored paths unchanged.
  - Per score, against the running maximum of the stored vertex depths: straight legs, equal for all 24528 tagged
    scores; leg diffusion, a vertex tag always implies the run's tag, plus 37 scores tagged by legs dipping between
    vertices.
  - Limits zbelow >= zmed and zbelow < 0.
- **GPU, straight legs, seed 8, 2^22 chains, 3 mm medium** (`run_tag_below.bat` (1), 131 s): these are the chains of
  static library seed 8.
  - H equals the library run's H to 8e-16 of its maximum, with an identical mean order. The GPU histograms add with
    atomic operations, so the last bits vary between runs.
  - The wide share equals the library's kernel reweighting to mu_2 = 0: 0.007 / 0.041 / 0.097 / 0.106 against
    0.007 / 0.041 / 0.097 / 0.105 at 2-2.25 / 2.25-2.5 / 2.5-2.75 / 2.75-3 mm.
  - The tag and the reweighting are two independent code paths for the same quantity.

Run: leg diffusion + end delay, seed 3 (independent of the seed-2 runs), static medium to 6 mm, gates to 6 mm, 2^24
chains (`run_tag_below.bat` (2); 1184 s of GPU, about 5 % over an untagged run; n = 1 term reused).

Tables: `tag_below.py` -> tag_below.md.

## Results

Share of the power G(Z_g, 0) from paths below 2 mm, in %. In brackets the standard error: model, 8 batch groups;
straight libraries, spread of the five seeds; MC, 8 photon groups of each of its two runs.

| | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| MC | 0.4 (0.6) | 1.5 (0.4) | 4.6 (0.5) | 9.6 (0.7) | 3.2 (0.3) | 20.8 (0.4) | 39.4 (0.4) | 55.7 (0.3) |
| straight, libraries 8-12 reweighted (5 x 2^22) | 0.6 (0.1) | 3.9 (0.4) | 9.3 (0.3) | 14.2 (1.2) | 5.7 (0.2) | | | |
| straight, seed 8 tagged (2^22) | 0.7 (0.1) | 4.1 (0.5) | 9.7 (1.8) | 10.6 (1.2) | 5.5 (0.5) | | | |
| leg diff + end delay, seed 3 tagged (2^24) | 0.1 (0.0) | 2.4 (0.7) | 7.0 (0.7) | 13.8 (3.4) | 4.6 (0.9) | 23.6 (1.0) | 42.6 (1.8) | 58.6 (3.0) |

Model share / MC share: straight 1.43 / 2.65 / 2.02 / 1.48, 1.77 for 2-3 mm; leg diffusion
0.17 / 1.59 / 1.52 / 1.45, 1.42 for 2-3 mm, then 1.14 / 1.08 / 1.05 at 3-4 / 4-5 / 5-6 mm.

1/e rate response, static / matched:

| | 2.0-2.25 | 2.25-2.5 | 2.5-2.75 | 2.75-3.0 | 2-3 | 3-4 | 4-5 | 5-6 mm |
|---|---|---|---|---|---|---|---|---|
| MC | 1.000 | 1.006 | 1.013 | 1.027 | 1.011 (0.001) | 1.067 (0.003) | 1.099 (0.005) | 1.116 (0.005) |
| straight, seed 8 tagged | 1.003 | 1.011 | 1.029 | 1.047 | 1.022 (0.003) | | | |
| leg diff + end delay, seed 3 tagged | 1.000 | 1.007 | 1.023 | 1.014 | 1.011 (0.001) | 1.090 (0.010) | 1.121 (0.016) | 1.137 (0.018) |

## Findings

1. **Power share, 2-3 mm.** Leg diffusion with end delay reduces the over-response but does not remove it.
   - For 2-3 mm as one band, the share is 1.42 times the MC's against 1.77 times with straight legs (4.6 ± 0.9 % and
     5.7 ± 0.2 % against 3.2 ± 0.3 %).
   - At 2.25-2.75 mm, leg diffusion removes about half of the excess: 2.4 / 7.0 % against straight 3.9 / 9.3 % and
     MC 1.5 / 4.6 %. At 2.5-2.75 mm the leg-diffusion share is 3 errors below the straight one and 3 above the MC.
2. **Rate response, 2-3 mm.** With leg diffusion the band response equals the MC's: 1.011 ± 0.001 for both. Straight
   legs give 1.022 ± 0.003, twice the MC's excess. Per quarter band it scatters around the MC's (1.023 against 1.013 at
   2.5-2.75 mm, 1.014 against 1.027 at 2.75-3 mm).
3. **3 to 6 mm.**
   - The power share is 5-14 % above the MC's (23.6 / 42.6 / 58.6 % against 20.8 / 39.4 / 55.7 %; 2.6 / 1.7 / 1.0
     errors). The independent-run estimate, 21 / 40 / 54 %, was within its own noise of both.
   - The rate response's excess over 1 is 1.2-1.35 times the MC's (1.090 / 1.121 / 1.137 against 1.067 / 1.099 /
     1.116; 1.1-2.2 errors per band).
4. **The rate error itself is larger than these backdrop effects.** The seed-3 static run, as a second estimate:
   - Rate C / MC at 2-3 mm: 1.073 static and 1.073 for the matched estimate from the same chains. The seed-2 runs gave
     1.068 static and 1.045 / 1.072 matched (2-2.5 / 2.5-3 mm).
   - At 3-6 mm the static rate is 4-11 % high (seeds 2 and 3), and the power 11-21 % above the MC.
   - So model C's rate is about 7 % high at 2-3 mm with either backdrop, with or without leg diffusion.

## Consequences for the kernel fits of mu_2

The kernel libraries have straight legs. With them, the response to the backdrop at 2-3 mm is 1.8 times too strong
in the power share and 2 times in the rate response. Rebuilding them with leg diffusion and end delay would:
- remove the rate part of that error at 2-3 mm;
- remove about half of the power part.

It would need new libraries with the options on. It would also need `kernel_mus` reweighting along the curved legs:
the libraries store vertices, not sub-steps, so a leg that dips below 2 mm between two vertices above is not seen
(37 of 19502 tagged scores in the CPU test at 1 mm). This changes the model's physics, so it is Gijs's decision,
pending the CTE thread.
