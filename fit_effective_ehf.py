"""Stage C follow-up: fit an effective paraxial EHF 3D (mus_eff, g_eff; plane velocity v(Z)) to the exact-kinematics
Monte Carlo with the realistic phase function (XM) in results_mcC. Prints best parameters and residuals per medium.
Usage: python fit_effective_ehf.py   (CPU or GPU not needed; about a minute)"""
import numpy as np, math, time
from ehf_core import EHF, rate
D='results_mcC/'
def load(n,key):
    z=np.load(D+f'mcC_{key}_{n}.npz'); G=np.abs(z['G']); return z['Z'], rate(G/G[:,:1],z['taus']), np.real(z['P0']), z['taus']
media={'ps1':(1.0,0.9249,10.0,200),'ps5':(5.0,0.9249,10.0,200),'ps10':(10.0,0.9249,10.0,200),'blood':(35.0,0.96,5.0,120)}
vf=lambda z: 5e3*(1-(2*np.asarray(z)/2000-1)**2)
for n,(mus,g,dz,nz) in media.items():
    Z,rX,PX,taus=load(n,'XM'); planes=np.round(Z/dz).astype(int)-1
    sel=np.arange(0,len(Z),3); mz=mus*Z/1000; ok=sel[(mz[sel]>=0.3)&np.isfinite(rX[sel])]
    vz=vf((np.arange(nz)+0.5)*dz)
    best=None; t=time.time()
    for fm in [0.3,0.45,0.6,0.75,0.9,1.0]:
        for ge in np.linspace(max(g-0.02,0.85),0.995,10):
            E=EHF(mus*fm,ge,dz,nz,geom='3d')
            C=np.array([E.curve(planes[i],vz,taus,('full',),vplane=float(vf(Z[i])))[0] for i in ok])
            r=rate(C/C[:,:1],taus); e=np.log(rX[ok]/r); ep=np.log(PX[ok]/C[:,0])
            s=float(np.sqrt(np.nanmean(e**2)))
            if best is None or s<best[0]: best=(s,fm,ge,float(np.nanmax(np.abs(e))),float(np.nanmean(ep)),float(np.nanstd(ep)))
    assert best is not None
    print(f'{n}: best mus_eff/mus={best[1]:.2f} g_eff={best[2]:.4f}  rate rms log err={best[0]:.3f} max={best[3]:.3f}; power log offset {best[4]:.2f} sd {best[5]:.2f}  ({time.time()-t:.0f}s)',flush=True)
