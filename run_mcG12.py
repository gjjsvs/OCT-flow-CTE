"""12-mm gated MC (gates to 6 mm, transparent index-matched backdrop) and fits, for HPZ4Calculator.
  1. GPU: run_mc_gated.py --check, blood, ps5, ps10, --zgmax 6000, junction cap (see CAP), 1e7 walk pairs each
  2. overview plot of the MC to 6 mm (plot_mc_gated.py)
  3. CPU, parallel single-process fits on Z_g <= 2 mm: plain EHF (blood to 0.6/1/2 mm, ps5 to 2 mm, ps10 to 1.3/2 mm)
  4. CPU, parallel: EHF + backscatter lobe (iterate_lobe.py) for ps5 (to 2 mm) and ps10 (to 1.3 mm)
  5. plot_mcG12_fits.py: comparison with the fits on the 2-mm-limited gated MC
Logs in results_mcG12/logs. Usage: python run_mcG12.py [--jobs 6] [--skip-mc] [--nphot 10000000]"""
import os, sys, subprocess, time, argparse
p = argparse.ArgumentParser(); p.add_argument('--jobs', type=int, default=6); p.add_argument('--skip-mc', action='store_true')
p.add_argument('--nphot', type=int, default=10000000); a = p.parse_args()
PY = sys.executable; OUT = 'results_mcG12'; FIT = OUT + '/fits'; CAP = '15'
os.makedirs(OUT + '/logs', exist_ok=True); os.makedirs(FIT, exist_ok=True)
t0 = time.time()


def say(s):
    print(f'{time.time() - t0:7.0f} s  {s}', flush=True)


def parallel(runs):
    todo = list(runs); running = []
    while todo or running:
        while todo and len(running) < a.jobs:
            name, cmd = todo.pop(0)
            f = open(f'{OUT}/logs/{name}.log', 'w')
            running.append((name, subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT), f)); say('started ' + name)
        time.sleep(5)
        for r in list(running):
            if r[1].poll() is not None:
                r[2].close(); running.remove(r); say(f'finished {r[0]} (exit {r[1].returncode})')


if not a.skip_mc:
    say('MC (GPU)')
    subprocess.check_call([PY, 'run_mc_gated.py', '--check', '--media', 'blood', 'ps5', 'ps10', '--zgmax', '6000',
                           '--cap-deg', CAP, '--nphot', str(a.nphot), '--batch', '16384', '--out', OUT])
    subprocess.call([PY, 'plot_mc_gated.py', '--dir', OUT, '--out', 'mcG12_overview', '--media',
                     f'ps5_zg6000_cap{CAP}', f'ps10_zg6000_cap{CAP}', f'blood_zg6000_cap{CAP}'])
G = [PY, 'invert_global.py', '--procs', '1', '--maxit', '15', '--out', FIT]
B = f'blood_zg6000_cap{CAP}:GX:real:{OUT}:0.49'; P5 = f'ps5_zg6000_cap{CAP}:GX:real:{OUT}'; P10 = f'ps10_zg6000_cap{CAP}:GX:real:{OUT}'
parallel([('fit_blood_z600', G + ['--cases', B, '--stride', '4', '--zfit', '600']),
          ('fit_blood_z1000', G + ['--cases', B, '--stride', '8', '--zfit', '1000']),
          ('fit_blood_z2000', G + ['--cases', B, '--stride', '8', '--zfit', '2000']),
          ('fit_ps5_z2000', G + ['--cases', P5, '--stride', '2', '--zfit', '2000']),
          ('fit_ps10_z1300', G + ['--cases', P10, '--stride', '2', '--zfit', '1300']),
          ('fit_ps10_z2000', G + ['--cases', P10, '--stride', '2', '--zfit', '2000'])])
parallel([('lobe_ps5', [PY, 'iterate_lobe.py', 'ps5', f'{FIT}/invg_{P5.replace(":", "_")}_z2000.npz', '1', '2000', '2', '1',
                        OUT, f'ps5_zg6000_cap{CAP}', FIT]),
          ('lobe_ps10', [PY, 'iterate_lobe.py', 'ps10', f'{FIT}/invg_{P10.replace(":", "_")}_z1300.npz', '1', '1300', '2', '1',
                         OUT, f'ps10_zg6000_cap{CAP}', FIT])])
subprocess.call([PY, 'plot_mcG12_fits.py'])
say('done')
