# Split-step GPU sweep — summary (16 Oct 2026)

Runs: mus = 1, 2.5, 5, 10 /mm, g = 0.98, monochromatic (2000 realisations) and spectral nk=96 (300 realisations,
mus 2.5/5/10), shared vs independent in/out screens. Total GPU time ~1 h 50 min (RTX A4500).

1. Reproducibility: mus = 2.5 reproduces the earlier sandbox run (which had a factor-2 screen-variance bug).
2. Shower curtain: the shared/independent rate ratio collapses onto one curve versus mus*z for mus >= 2.5:
   > 2 for mus z < 0.5, ~1.3-1.5 for mus z ~ 0.5-1, -> 1 for mus z >~ 2-3. mus = 1 stays ~1.3-1.4 (mus z <= 2).
3. Axial blur: spectral and monochromatic rates agree within noise (few %) wherever the run is valid ->
   axial blur has little effect on decorrelation rate here, because the rate varies slowly over the blur range.
4. Closed form (quadratic, independent paths) does not reproduce the depth dependence: too slow shallow, too fast
   at intermediate depth. Note: the plotted closed form is only the multiply-scattered term (no ballistic mixture).
5. Validity: accumulated angle <theta^2> = 2 mus (1-g) z. Above ~0.2 (mus z > 5 for g = 0.98) paraxial propagation
   breaks down and angles approach the grid Nyquist angle (~1 rad at dx = 0.5 um). mus = 10 beyond ~1.05 mm shows a
   non-monotonic |G(tau)| (dip near 80 us, revival) and a spurious jump in 1/tau_c at ~1.63 mm. Disregard mus z > 5.
