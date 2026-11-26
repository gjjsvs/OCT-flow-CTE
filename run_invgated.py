"""Plain-EHF inversions of the coherence-gated MC data (results_mcG), run as parallel serial processes
(Windows has no fork, so each invert_global run is single-process; this runner starts several at once).
Writes results_invgated/ and results_peelreal/, logs in results_invgated/logs, then runs plot_invgated.py.
Usage: python run_invgated.py [--jobs 6]"""
import os, sys, subprocess, time, argparse
p = argparse.ArgumentParser(); p.add_argument('--jobs', type=int, default=6); a = p.parse_args()
PY = sys.executable
G = [PY, 'invert_global.py', '--procs', '1', '--maxit', '15', '--out', 'results_invgated']
RUNS = [
    ('ps5',          G + ['--cases', 'ps5:GX:real:results_mcG', '--stride', '2']),
    ('ps5_pconst',   G + ['--cases', 'ps5_pconst:GX:real:results_mcG', '--stride', '2']),
    ('ps10',         G + ['--cases', 'ps10:GX:real:results_mcG', '--stride', '2']),
    ('ps10_z1300',   G + ['--cases', 'ps10:GX:real:results_mcG', '--stride', '2', '--zfit', '1300']),
    ('blood_z600',   G + ['--cases', 'blood:GX:real:results_mcG:0.49', '--stride', '4', '--zfit', '600']),
    ('blood_z1000',  G + ['--cases', 'blood:GX:real:results_mcG:0.49', '--stride', '8', '--zfit', '1000']),
    ('blood_full',   G + ['--cases', 'blood:GX:real:results_mcG:0.49', '--stride', '8']),
]
os.makedirs('results_invgated/logs', exist_ok=True)
todo = list(RUNS); running = []; t0 = time.time()
while todo or running:
    while todo and len(running) < a.jobs:
        name, cmd = todo.pop(0)
        f = open(f'results_invgated/logs/{name}.log', 'w')
        running.append((name, subprocess.Popen(cmd, stdout=f, stderr=subprocess.STDOUT), f))
        print(f'{time.time() - t0:6.0f} s  started {name}', flush=True)
    time.sleep(5)
    for r in list(running):
        if r[1].poll() is not None:
            r[2].close(); running.remove(r)
            print(f'{time.time() - t0:6.0f} s  finished {r[0]} (exit {r[1].returncode})', flush=True)
subprocess.call([PY, 'plot_invgated.py'])
