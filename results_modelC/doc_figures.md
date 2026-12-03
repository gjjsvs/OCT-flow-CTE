# Figures in the models document (Claude Doc https://claude.ai/artifact/Rgr2Va5uYGpNmweAXkieuD)

Added 1 Dec 2026 at Gijs's request; replace them as runs finish (upload the new PNG to the doc's artifact as an asset,
create a blob from the returned id, replace the image block, update the caption and its date).

| figure | section | source PNG | asset id | doc blob |
|---|---|---|---|---|
| 9.1 model C vs MC, theta_c scan, gates to 6 mm | 9 | results_modelC/deep6_blood/fwd_deep6_thc.png | ec1d368b2108798f31376fee3327af1c | blob/863fa865-d387 |
| 9.2 accuracy vs number of chains | 9 | results_modelC/deep6_blood/fwd_chain_conv.png | 4173ff53b7cdb438f5a5f3505d53c276 | blob/1fedd5cb-c881 |
| 10.1 plain EHF vs model C, gates to 2 mm | 10 | results_modelC/fits/invert_c_baseline.png | 8dbd1ae016e3e6f1c6742502712d1fea | blob/841ed8ea-864c |
| 10.2 blood, gates to 2 / 3 / 6 mm, exact-model tests | 10 | results_modelC/fits/invert_c_deep6_blood.png | 2a3afea059a7b8dca39fb656fe6648e3 | blob/ce891455-91a8 |
| 10.3 matched / static / skew, EHF start and generic start (replaced 1 Dec 20:00; was invert_c_static_retry.png, asset 8a4e454a..., blob/cdc6f0f0-1e85) | 10 | results_modelC/fits/invert_c_generic_cases.png | aab4e6c53500416904cc43ba9cab4d9c | blob/14f3d4ba-f0ef |
| 10.4 skewed profile and 1 mm tube | 10 | results_modelC/fits/invert_c_cases_deep.png | 0b8954223817e8a5805a6e91c0ffe68c | blob/31fc8537-27fe |
| 10.5 chain-noise remedies, exact-model test and MC data (replaced 2 Dec 10:30 with the 2^22 smoothed fits added; was asset f5950385..., blob/5520843a-6aa7) | 10 | results_modelC/fits/noise_remedies.png | 29dde25263afbd595d4300896711704b | blob/8058ae68-fddc |
| 10.6 model-C fits of the 12 mm MC run, gates to 6 mm (unsmoothed, smoothed) and 3 mm smoothed (2 Dec 14:00, asked by Gijs) | 10 | results_modelC/fits/invert_c_mc6.png | 5a2d16fdfa0e7b3a6a272482d0420bd2 | blob/e60e63c1-389e |
| 10.7 seed ensemble of the smoothed model-C fits, exact-model test and MC data (3 Dec 13:45) | 10 | results_modelC/fits/seed_ensemble.png | 2e560fb50220c57d373f677eeaa4ca4e | blob/3e6ebf78-aedc |
| 12.1 Doppler-variance kernel of model C: closure error, kernel fits, Fisher rate changes (2 Dec 14:30) | 12 | results_kernel/kernel_test.png | f757c4da7a9a981403504ac96100647d | blob/8f8e0515-3278 |
| 12.2 Parametric profiles with the kernel model, K = 1..4, exact-model and MC data (2 Dec 18:00) | 12 | results_kernel/param/kernel_param.png | e927fa082da0ddf2764e2ff55989f0e1 | blob/f6fe7a12-b181 |
| 12.3 Parametric profiles: kappa iterated at the estimate; profiles outside the family and wrong walls (2 Dec 21:30) | 12 | results_kernel/param/kernel_param2.png | 21e06c87c91bf08cd912d72bfff55b20 | blob/648627f7-7d57 |
| 12.4 Parametric profiles with a static backdrop: errors, profiles, chi2 and rate ratio per gate (3 Dec 14:30, asked by Gijs) | 12 | results_kernel/param/kernel_param_static.png | 6e1fa480782f7ec0377500b8f470958a | blob/11e44b48-5b09 |

To be replaced or added when the queued runs finish (9.2 replaced 1 Dec 14:05; the preliminary asset 12f88bb4... is no longer used): 10.3 with the static
6 mm fit (run_static6.bat); (seed ensemble: added as 10.7 on 3 Dec); leg diffusion (fwd_legdiff.png) if adopted.
