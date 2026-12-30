"""Six record devices: factors, gains, closure and five-bandgap table (article Tables II-III; Supplementary S-II, Tables VII and XIV).
Usage: python record_devices.py   (needs numpy, scipy, pvlib)"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from pvlib.spectrum import get_reference_spectra
q,h,c,k,T=1.602176634e-19,6.62607015e-34,2.99792458e8,1.380649e-23,300.0
Vt=k*T/q
s=get_reference_spectra(standard='ASTM G173-03')['global']
wl=s.index.values.astype(float); P=s.values.astype(float)
print('Pin W/m2',round(float(np.trapezoid(P,wl)),2))
def jsc(eg):
    lg=1239.841984/eg
    x=np.append(wl[wl<lg],lg); y=np.interp(x,wl,P)*x*1e-9/(h*c)
    return q*np.trapezoid(y,x)*0.1
def j0(eg):
    f=lambda E:(E*q)**2/np.expm1(E/Vt)
    I=quad(f,eg,eg+1.5,epsabs=0,epsrel=1e-10,limit=200)[0]*q
    return q*2*np.pi/(h**3*c**2)*I*0.1
green=lambda V,n=1.0:(V/(n*Vt)-np.log(V/(n*Vt)+.72))/(V/(n*Vt)+1)
cells={'GaAs':(1.42,29.1,1.1272,29.78,86.7),'c-Si':(1.10,28.3,.7472,43.36,87.3),'Perovskite':(1.55,26.9,1.203,26.67,83.7),
 'CIGS':(1.09,23.35,.734,39.58,80.4),'CdTe':(1.42,21.0,.8759,30.25,79.4),'Organic':(1.45,19.4,.9341,26.31,79.1)}
def run(eg,pce,V,J,FF,ff0=green,n=1.0):
    J_=jsc(eg); V_=Vt*np.log(J_/j0(eg)+1); f0=ff0(V,n); f0s=ff0(V_,n)
    FJ=J/J_; FVt=V/V_*f0/f0s; FR=FF/100/f0; es=J_*V_*f0s
    g={'V':max(0,1/FVt-1)*100,'J':max(0,1/FJ-1)*100,'R':max(0,1/FR-1)*100}
    return dict(Jsq=J_,Vsq=V_,es=es,frac=pce/es*100,FJ=FJ*100,Vr=V/V_*100,F0=f0/f0s*100,FR=FR*100,g=g,dom=max(g,key=g.get),closure=FJ*FVt*FR*100-pce/es*100)
for name,v in cells.items():
    r=run(*v); eg=v[0]
    print(f"{name}: Eg {eg} eV  F_SC {r['FJ']:.1f}  V ratio {r['Vr']:.1f}  FF0 ratio {r['F0']:.2f}  FF/FF0 {r['FR']:.1f}  gains V {r['g']['V']:.1f} J {r['g']['J']:.1f} FF {r['g']['R']:.1f}  closure {r['closure']:.3f}")
    for n_ in (1.05,):
        a=run(*v,n=n_); print(f"    n_id={n_}: FF/FF0 {a['FR']:.1f}  residual-FF gain {a['g']['R']:.1f}  V gain {a['g']['V']:.1f}")
    row=[]
    for d in (-.04,-.02,0,.02,.04):
        J_=jsc(eg+d); V_=Vt*np.log(J_/j0(eg+d)+1); f0=green(v[2])
        g={'V':max(0,V_/v[2]*green(V_)/f0-1)*100,'J':max(0,J_/v[3]-1)*100,'FF':max(0,f0/(v[4]/100)-1)*100}
        k=max(g,key=g.get); row.append(f"{k} {g[k]:.1f}")
    print('    bandgap -40..+40 meV:', ' | '.join(row))
