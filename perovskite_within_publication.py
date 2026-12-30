"""Within-publication test of the voltage-dominated share (Supplementary S-V.E).
Usage: python perovskite_within_publication.py <Perovskite_database_csv>   (needs numpy, pandas, pvlib)"""
import sys,numpy as np,pandas as pd
from pvlib.spectrum import get_reference_spectra
q,h,c,k=1.602176634e-19,6.62607015e-34,2.99792458e8,1.380649e-23; Vt=k*300/q
s=get_reference_spectra(standard='ASTM G173-03')['global']; wl=s.index.values.astype(float); S=s.values.astype(float)
phi=S*wl*1e-9/(h*c); cum=np.concatenate([[0],np.cumsum((phi[1:]+phi[:-1])/2*np.diff(wl))])
def j0(e):
    E=np.linspace(e,e+1,4000); f=(E*q)**2/np.expm1(E/Vt); return q*2*np.pi/(h**3*c**2)*np.trapezoid(f,E*q)*.1
green=lambda V:(V/Vt-np.log(V/Vt+.72))/(V/Vt+1)
d=pd.read_csv(sys.argv[1],low_memory=False)
n_=lambda x:pd.to_numeric(d[x],errors='coerce')
V,J,FF,P,E=[n_(x) for x in ['JV_default_Voc','JV_default_Jsc','JV_default_FF','JV_default_PCE','Perovskite_band_gap']]
g=d['Perovskite_band_gap_graded'].astype(str).str.lower().isin(['true','1','1.0'])
m=(V>.3)&(V<2)&(J>1)&(J<40)&(FF>.1)&(FF<.95)&(P>0)&E.between(1,2.5)&~g&((P-V*J*FF).abs()<=1)
d=d[m].reset_index(drop=True); V,J,FF,P,E=[x[m].values for x in (V,J,FF,P,E)]
u,inv=np.unique(E,return_inverse=True)
Js=(q*np.interp(1239.841984/u,wl,cum)*.1); Vs=np.array([Vt*np.log(a/j0(e)+1) for a,e in zip(Js,u)]); Js,Vs=Js[inv],Vs[inv]
F=[V/Vs*green(V)/green(Vs), FF/green(V), J/Js]   # voltage, residual FF, current
dom=np.vstack([np.maximum(0,1/x-1) for x in F]).argmax(0); eta=Js*Vs*green(Vs)*F[0]*F[1]*F[2]
n=len(d); n=len(d); print('N',n)
col=lambda x:d[x].astype(str)
# same publication = same lab and set-up
print('--- dentro la stessa pubblicazione')
pub=col('Ref_DOI_number'); v=(dom==0).astype(float)
for mn in (20,40):
    diff=[];G=0
    for key,i in pd.Series(np.arange(n)).groupby(pub.values):
        i=i.values
        if len(i)<mn or key in('nan','Unknown'): continue
        o=i[np.argsort(-eta[i],kind='stable')]; h_=len(o)//2
        diff.append(v[o[:h_]].mean()-v[o[-h_:]].mean())
    diff=np.array(diff)*100; rng=np.random.default_rng(1)
    bs=[rng.choice(diff,len(diff)).mean() for _ in range(5000)]
    print(f'publications with >={mn} cells: {len(diff)}; mean (better half - worse half) {diff.mean():.1f} points, 95% CI {np.quantile(bs,.025):.1f}..{np.quantile(bs,.975):.1f}; positive {(diff>0).mean()*100:.0f}% zero {(diff==0).mean()*100:.0f}% negative {(diff<0).mean()*100:.0f}%')
    if True:
        groups=[i.values for key,i in pd.Series(np.arange(n)).groupby(pub.values) if len(i)>=mn and key not in('nan','Unknown')]
        null=[]
        for it in range(500):
            new=[x.copy() for x in F]
            for x,src in zip(new,F):
                for i in groups: x[i]=src[rng.permutation(i)]
            vv=(np.vstack([np.maximum(0,1/x-1) for x in new]).argmax(0)==0).astype(float); ee=Js*Vs*green(Vs)*new[0]*new[1]*new[2]
            r=[]
            for i in groups:
                o=i[np.argsort(-ee[i],kind='stable')]; h_=len(o)//2; r.append(vv[o[:h_]].mean()-vv[o[-h_:]].mean())
            null.append(100*np.mean(r))
        print(f'   method only (permutation within publication): median {np.median(null):.1f}, 95% {np.quantile(null,.025):.1f}..{np.quantile(null,.975):.1f}')
