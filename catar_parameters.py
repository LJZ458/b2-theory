#!/usr/bin/env python3
"""CATAR static (zero nuclear penetration) directional particle parameters.
Requires gfortran and sympy. The angular formula is ICCPP, generalized to
all even ranks allowed by the multipoles, using exact Wigner symbols.
Default atomic model is CATAR's built-in Gaspar screening, not Hager's SCF.
Mixed parameter is in CATAR's E-L / M-L' phase convention. No automatic
conversion to another mixing-ratio convention is performed.
"""
import argparse, math, subprocess, re, json
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from sympy import Rational
from sympy.physics.wigner import wigner_3j,wigner_6j
ROOT=Path(__file__).resolve().parent
SHELLS=['K','L1','L2','L3','M1','M2','M3','M4','M5','N1','N2','N3','N4','N5','N6','N7','O1','O2','O3','O4','O5','O6','O7','O8','P1','P2','P3','P4','P5','P6','Q1','Q2','Q3','R1','R2']
KAPPAS=[-1,-1,1,-2,-1,1,-2,2,-3,-1,1,-2,2,-3,3,-4,-1,1,-2,2,-3,3,-4,4,-1,1,-2,2,-3,3,-1,1,-2,-1,1]
@lru_cache(None)
def geom(ka,kb,L,Lp,rank,ki):
    j=Rational(2*abs(ka)-1,2); jp=Rational(2*abs(kb)-1,2); ji=Rational(2*abs(ki)-1,2)
    gg=wigner_3j(L,Lp,rank,1,-1,0)
    if gg==0: return None
    return -(-1)**abs(ki)*math.sqrt(4*abs(ka)*abs(kb))*float(wigner_3j(j,jp,rank,Rational(1,2),Rational(-1,2),0)*wigner_6j(j,jp,rank,Lp,L,ji)/gg)
def bparam(a,b,L,Lp,k,ki):
    if not abs(L-Lp)<=k<=L+Lp or wigner_3j(L,Lp,k,1,-1,0)==0: return None
    norm=math.sqrt(sum(abs(x)**2 for x in a.values())*sum(abs(x)**2 for x in b.values()))
    if norm<=0: raise ValueError('Zero amplitude norm')
    return sum(geom(ka,kb,L,Lp,k,ki)*(x*y.conjugate()).real for ka,x in a.items() for kb,y in b.items())/norm
def parse(text):
    groups=defaultdict(lambda:defaultdict(dict))
    for line in text.splitlines():
        if not line.startswith('QSTATIC '): continue
        _,z,ns,eg,i,l,k,r,im=line.split()
        groups[(int(z),int(ns),float(eg))][('E' if int(i)==1 else 'M',int(l))][int(k)]=complex(float(r),float(im))
    if not groups: raise RuntimeError('CATAR returned no static amplitudes')
    return groups
def parameters(key,amps):
    z,ns,eg=key; ki=KAPPAS[ns-1]; rows=[]
    for a in sorted(amps):
        for b in sorted(amps):
            if a!=b and not(a[0]=='E' and b[0]=='M' and abs(a[1]-b[1])==1): continue
            for k in range(2,a[1]+b[1]+1,2):
                v=bparam(amps[a],amps[b],a[1],b[1],k,ki)
                if v is not None: rows.append({'a':f'{a[0]}{a[1]}','b':f'{b[0]}{b[1]}','rank':k,'value':v})
    return {'Z':z,'shell':SHELLS[ns-1],'energy_in_electron_mass_units':eg,'icc':{f'{a[0]}{a[1]}':sum(abs(v)**2 for v in x.values()) for a,x in amps.items()},'parameters':rows}
def deck(z,mass,shell,binding,energy,multipoles):
    if not 2<=z<=126 or not z<=mass<=320: raise ValueError('Invalid Z or mass')
    if shell not in SHELLS[:9]: raise ValueError('Wrapper supports K, L and M subshells; higher shells not validated')
    if not 0<binding<energy*1000: raise ValueError('Binding energy in eV must be positive and below transition energy')
    if not all(re.fullmatch('[EM][1-6]',m) for m in multipoles): raise ValueError('CATAR radial solver supports E1–E6 and M1–M6')
    switches=[int(f'{t}{l}' in multipoles) for t in 'EM' for l in range(1,7)]
    return '\n'.join([' '+''.join(f'{x:3d}' for x in [1,0,0,0,1,1]),f'{1:1d}{z:4d}{0:4d}YXR GASPAR SCREENING',''.join(' '*15+f'{x:5d}' for x in [z,mass,1]),' '*7+f'{shell:2s}'+' '*5+f'{round(binding):6d}',' '+''.join(f'{x:3d}' for x in switches),' '+f'{1:3d}{energy:9.3f}','   0',''])
def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--z',type=int,default=82); p.add_argument('--mass',type=int,default=207); p.add_argument('--shell',default='K'); p.add_argument('--binding',type=float,default=88005,help='binding energy eV'); p.add_argument('--energy',type=float,default=1063.656,help='transition energy keV'); p.add_argument('--multipoles',nargs='+',default=['M4','E5']); p.add_argument('--from-output',type=Path); p.add_argument('--save-output',type=Path); p.add_argument('--exe',type=Path,default=ROOT/'catar'); args=p.parse_args()
    if args.from_output: text=args.from_output.read_text()
    else:
        run=subprocess.run([str(args.exe.resolve())],input=deck(args.z,args.mass,args.shell,args.binding,args.energy,args.multipoles),capture_output=True,text=True,timeout=30)
        if args.save_output: args.save_output.write_text(run.stdout)
        if run.returncode: raise RuntimeError(run.stderr)
        text=run.stdout
    print(json.dumps([parameters(key,amps) for key,amps in parse(text).items()],indent=2,allow_nan=False))
if __name__=='__main__': main()
