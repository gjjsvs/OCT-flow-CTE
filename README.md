# Split-step OCT decorrelation simulation (GPU)

## Setup (Windows, CUDA)
    nvidia-smi                      # check CUDA version (top right)
    pip install numpy matplotlib cupy-cuda12x     # use cupy-cuda11x for CUDA 11
    python -c "import cupy; print(cupy.cuda.runtime.getDeviceProperties(0)['name'])"

The script falls back to NumPy (CPU) if CuPy is missing; the last line prints `GPU = True/False`.

## 1. Benchmark first (a few minutes)
    python splitstep_gpu.py --mus 5 --pair corr --nk 1  --nreal 64 --batch 64 --out bench
    python splitstep_gpu.py --mus 5 --pair corr --nk 96 --nreal 4  --batch 4  --out bench
Note the seconds per realisation and GPU memory (nvidia-smi); raise --batch if memory allows.

## 2. Scattering-regime sweep (monochromatic, ideal gate)
    run_sweep.bat
or
    python splitstep_gpu.py --mus 1 2.5 5 10 --pair corr indep --nk 1 --nreal 400 --batch 64 --out results

## 3. Axial blur (spectral synthesis, 96 wavenumbers, 10 um coherence length)
    python splitstep_gpu.py --mus 5 --pair corr indep --nk 96 --nreal 200 --batch 4 --out results

## 4. Analysis
    python analyse.py results
Produces rates_vs_depth.png, ratio_vs_musz.png, blur_effect.png in results/ and prints median rates per depth band.

## Model notes
- 2D geometry (1D transverse), flow along x, parabolic profile, vmax 5 mm/s, 2 mm channel, 10 um layers.
- Gaussian phase screens: variance mus*dz per layer, correlation exp(-s^2/rho0^2), rho0 = 2/(k sqrt(2(1-g))).
  Phase scales with k in spectral mode, so rho0 ~ 1/k automatically.
- Confocal signal via reciprocity: A = sum_x U_in U_R eta; corr: U_R = U_in; indep: independent return screens.
- Spectral mode: A-scan synthesised with Gaussian source spectrum (|A(z)|^2 FWHM = --lc); each gate sums
  layers from --blur_back um above to 3 lc below; unambiguous depth window must exceed this (checked).
- Bug fix vs the first sandbox run: screen variance was half the intended value there
  (effective mus 2.5/mm instead of 5/mm). The mus = 2.5 run in this sweep corresponds to that earlier run.
