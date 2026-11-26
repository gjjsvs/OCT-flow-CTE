"""Environment check for the OCT simulation folder (writes env_report.txt next to this script)."""
import sys, platform, subprocess, importlib, os, time
L = [f'python {sys.version}', f'executable {sys.executable}', f'platform {platform.platform()}']
for m in ('numpy', 'scipy', 'matplotlib', 'cupy'):
    try:
        mod = importlib.import_module(m); L.append(f'{m} {getattr(mod, "__version__", "?")}')
    except Exception as e:
        L.append(f'{m} MISSING ({type(e).__name__}: {e})')
try:
    import cupy as cp
    d = cp.cuda.runtime.getDeviceProperties(0)
    L.append(f'GPU {d["name"].decode()} , {d["totalGlobalMem"] / 2**30:.1f} GB, CUDA runtime {cp.cuda.runtime.runtimeGetVersion()}')
    a = cp.random.random((4096, 4096)); cp.cuda.Device().synchronize(); t = time.time()
    for _ in range(10): b = a @ a
    cp.cuda.Device().synchronize(); L.append(f'GPU matmul 4096^2 x10: {time.time() - t:.2f} s')
except Exception as e:
    L.append(f'CuPy GPU test failed: {type(e).__name__}: {e}')
try:
    L.append(subprocess.run(['nvidia-smi', '--query-gpu=name,driver_version,memory.total', '--format=csv'],
                            capture_output=True, text=True, timeout=30).stdout.strip())
except Exception as e:
    L.append(f'nvidia-smi failed: {e}')
L.append('cpu count ' + str(os.cpu_count()))
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'env_report.txt')
open(out, 'w').write('\n'.join(L) + '\n'); print('\n'.join(L)); print('wrote', out)
