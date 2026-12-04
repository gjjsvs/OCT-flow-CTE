# Negative score weights in model C: a numerical floor of the beam overlap X (Claude, 4 Dec 2026)

Asked by Gijs: how can the beam overlap be negative? The CPU check of `--tag-below` (test_model_c_tag.py) found about
3 % of model-C scores with W < 0. I had described that as "the beam overlap X can be negative". That was wrong as a
statement about the model: X is non-negative, and the negative values are numerical.

## Why X cannot be negative

X(z1, zn, d) = Int d^2rho I(rho, z1) I(rho + d, zn) is the overlap of the dressed incident beam at the first vertex
with the dressed detection beam at the last vertex, shifted by the chain's lateral displacement d (model_b.Dressed,
model_c_path.WidePaths._X). Both intensities are non-negative, so X >= 0.

The dressed intensity in kappa space, I(kappa, z) = exp(-kappa^2 w(z)^2 / 8) exp(-mu_s Int_0^z [1 - b_f(kappa (z - z') / k)] dz'),
is the Fourier transform of the free Gaussian beam convolved with the lateral spread of the forward kicks. Both are
positive distributions, so I(kappa, z) is positive definite. The z' trapezoid keeps that property: it is a product of
positive-definite factors.

## What breaks it numerically

The code evaluates X = Sum_k w_k I(kappa_k, z1) I(kappa_k, zn) J0(kappa_k d) on a 900-point sinh grid in kappa (kmax 0.4/um).
Two discretisations break positivity. Both act only where the true overlap is essentially zero.

1. **b_f(rho) is linearly interpolated on a 0.05 um grid** when the table I(kappa, z) is built. The kinks in kappa
   produce images in real space at rho ~ 20 (z - z'). The dressed beam at z <= 300 um gets a sign-indefinite floor of
   about 3e-7 of its peak at rho >= 0.5 mm (xneg_floor.py). With a 0.005 um grid the floor is 3e-9. The z' step is a
   smaller part: dz 1 um instead of 5 lowers it about 4 times.
2. **The kappa quadrature undersamples J0(kappa d) at d >~ 3 mm.** On the sinh grid, Delta kappa / kappa = 1.2 %. Beams
   near the surface extend to kappa ~ 0.1-0.2/um, so a step spans several radians of J0. The resulting errors are
   1e-5 to 6e-4 of X(d = 0) where a brute-force uniform grid gives about 2e-10 (xneg_deep.py). A sinh grid with 7200
   points also gives about 1e-10 (xneg_alias.py).

## Which scores, and how much they matter

The test case: 2^15 straight-leg chains, blood, theta_c 20 deg, 3 mm medium, 304417 scores (xneg_diag.py).

The negative scores come from chains that start and end near the surface but return far from the axis:

| | z1 | zn | min(z1, zn) | d |
|---|---|---|---|---|
| negative scores | 111 um | 197 um | 81 um | 953 um |
| positive scores | 395 um | 1053 um | 355 um | 722 um |

These are medians. At the deepest gates (Z_g 2.5-3 mm), the worst negatives have d = 3-4.5 mm. Their X / X(d = 0) has
median -8.5e-8. The errors are sign-indefinite, so spurious positive scores of the same kind exist as well and cannot
be told apart by sign.

| Z_g band (mm) | 0-0.5 | 0.5-1 | 1-1.5 | 1.5-2 | 2-2.5 | 2.5-3 |
|---|---|---|---|---|---|---|
| negative weight / band total, production table | 7e-7 | 1.2e-5 | 2.5e-5 | 1.7e-4 | 4.7e-4 | 3.6e-3 |
| the same with b_f on 0.005 um | 2e-9 | 1.2e-7 | 3.5e-7 | 1.4e-4 | 4.2e-4 | 3.5e-3 |
| the same with b_f on 0.005 um and nk 7200 | | | | 3.0e-7 | 5.7e-7 | 4.8e-7 |
| band total, change from the fine table | +0.03 % | +0.11 % | +0.12 % | +0.12 % | +0.01 % | -0.09 % |
| chain-sum variance, fine / production | 1.0003 | 1.0011 | 1.0013 | 1.0014 | 1.0021 | 1.0016 |

The band totals and variances at 1.5-3 mm are from the table with both fixes. Above 1.5 mm they are from b_f on
0.005 um alone, which is sufficient there.

The scores whose weight changes by more than 10 % carry at most 3e-5 of the chain-sum variance in any band. At
2.5-3 mm, the negative part of 3.6e-3 nets to -0.09 % of the band total. The spurious positives largely cancel it.

**Conclusion.** The floor changes the band totals by at most 0.14 % and the chain noise by at most 0.2 %. No earlier
result or conclusion depends on it.

Side effects:
- **Libraries.** `prune_paths` keeps only W > 0, so the stored libraries drop the spurious negatives but keep the
  spurious positives. This is part of the 5e-4 pruning error in the library logs.
- **kernel_mus.** For scores with both ends above 2 mm, the layered tables do not depend on mu_2, so X'/X = 1 exactly
  under mu_2 changes. Under mu_1 changes, the ratio of two floor values is noise, but on negligible weight.

## Fix, if wanted (not applied)

- **b_f on a 0.005 um grid:** `kernel_cut(nr=40001)`. It costs about 50 s once at set-up and nothing per chain. It
  removes the floor at Z_g < 1.5 mm.
- **A kappa grid of about 7200 points:** this removes the aliasing for d up to about 4.5 mm. Gates to 6 mm reach larger
  d and need to be checked. It multiplies the cost of the X evaluation on the GPU by 8. Its share of the run time has
  not been measured.

Either change alters model-C results at the 0.1 % level, so it would have to be an option, off by default, like
leg_diff. The fix is worth considering only if new libraries are built.

## Files

The scripts ran from the scratchpad with the same code. Only unused lines were removed from xneg_deep.py and
xneg_impact.py since. The logs are their outputs.
- **xneg_diag.py:** statistics of the negative scores, a finer kappa grid, and the real-space dressed intensity.
- **xneg_floor.py:** the real-space floor for the b_f grid and the z' step.
- **xneg_impact.py:** all scores with b_f on 0.005 um.
- **xneg_deep.py:** the deep negatives against a brute-force quadrature.
- **xneg_alias.py:** Z_g >= 1.5 mm with b_f on 0.005 um and nk 7200.

xneg_deep.py and xneg_alias.py cache the scores in xneg_scores.npz here. The file is not committed.
