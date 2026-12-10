import sys, pathlib, subprocess, numpy as np, csv
from scipy.interpolate import PchipInterpolator
sys.path.insert(0,'/mnt/data/catar_port')
import catar_parameters as cp
root=pathlib.Path('/mnt/data/dhfs_catar')
a=np.loadtxt('/mnt/data/radial_work/pb_neutral/potden.dat')
# Both electronic terms, excluding finite-nucleus contribution handled by CATAR.
x=a[:,0]*82**(1/3)/.88534138
phi=1-(a[:,3]+a[:,4])/82
interp=PchipInterpolator(x,phi)
# fixed-width original Fortran format: x below 100; asymptotic tail already reached.
grid=np.r_[0,np.geomspace(1e-5,90,199)]
assert grid[-1]<x[-1] and abs(interp(grid[-1])-1/82)<1e-5
vals=interp(grid)
def cards(v): return '\n'.join(''.join(f'{t:10.7f}' for t in v[i:i+7]) for i in range(0,len(v),7))
def run(energy,model):
 d=cp.deck(82,207,'K',88005,energy,['E1','E2','M1','M2','M4','E5'])
 if model=='DHFS':
  lines=d.splitlines(); lines[0]=' '+''.join(f'{x:3d}' for x in [1,0,0,0,1,0]); lines[1]='1  82 200YXR DHFS KS NEUTRAL'; d='\n'.join(lines[:2]+[cards(vals),cards(grid)]+lines[2:])+'\n'
 p=subprocess.run(['/mnt/data/catar_port/catar'],input=d,text=True,capture_output=True,timeout=25)
 if p.returncode: raise RuntimeError(p.stderr[-2000:])
 (root/f'{model}_{energy}.out').write_text(p.stdout)
 if energy==1063.656: (root/f'{model}_pb207.in').write_text(d)
 return cp.parameters(*next(iter(cp.parse(p.stdout).items())))
if __name__=='__main__':
 for e in [1063.656,94.2,240,480,1100,1600]:
  for m in ['Gaspar','DHFS']:
   try:
    r=run(e,m); print(e,m,[(x['a'],x['b'],round(x['value'],6)) for x in r['parameters'] if x['rank']==2],flush=True)
   except Exception as ex: print(e,m,repr(ex),flush=True)
