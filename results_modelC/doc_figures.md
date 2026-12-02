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
| 10.5 chain-noise remedies, exact-model test and MC data (2 Dec 05:50; 2^22 as run, 2^22 model-noise weights, 2^24 smoothed) | 10 | results_modelC/fits/noise_remedies.png | f5950385ac1cc0667b6af53ae2ca8b77 | blob/5520843a-6aa7 |

To be replaced or added when the queued runs finish (9.2 replaced 1 Dec 14:05; the preliminary asset 12f88bb4... is no longer used): 10.3 with the static
6 mm fit (run_static6.bat); 10.5 with the 2^22 smoothed fits (_n26w200) and, if run, the 2^24 unsmoothed ones (_n26L24p) (2^22 as
run, 2^24 library, 2^22 smoothed, 2^22 with model-noise weights); leg diffusion (fwd_legdiff.png) if adopted.
