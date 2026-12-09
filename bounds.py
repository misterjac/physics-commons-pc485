"""Nonnegative spectral majorants on a continuous attempt-time/barrier box."""
import numpy as np
from scipy.optimize import linprog
from silver import read,KB,X


def logk(u):
    return np.log(2)-np.logaddexp(u,-u)


def certificate(lo,hi):
    t,p,*_=read()
    target=int(np.argmin(abs(t-400)))
    beta=1/(KB*t)
    a0,a1=np.log(1e-14),np.log(1e-11)
    def ratios(energy,attempt):
        u=X-attempt[:,None]-energy[:,None]*beta[None,:]
        l=logk(u)
        return l-l[:,target,None]
    es,ats=np.meshgrid(np.linspace(lo,hi,81),np.linspace(a0,a1,31))
    arr=ratios(es.ravel(),ats.ravel())
    sol=linprog(p/p[target],A_ub=-np.exp(np.clip(arr,-50,np.log(1e5))),
                b_ub=-np.ones(len(arr)),method='highs')
    assert sol.success
    select=np.flatnonzero(sol.x>1e-10)
    coeff=sol.x[select]
    # Lipschitz certificate for each cell from its center, independently in both coordinates.
    ne,na=1000,220
    de=(hi-lo)/ne
    da=(a1-a0)/na
    penalty=da+(beta[select]+beta[target])*de/2
    low=np.inf
    centers=lo+(np.arange(ne)+.5)*de
    for a in a0+(np.arange(na)+.5)*da:
        arr=ratios(centers,np.full_like(centers,a))[:,select]
        low=min(low,np.min(np.exp(arr-penalty)@coeff))
    scale=(1+1e-8)/low
    weights=scale*coeff
    bound=(p[select]@weights)/p[target]
    print(f'E in [{lo:.2f},{hi:.2f}] eV: nominal upper fraction {bound:.6f}; with 10% relative power envelope {bound*1.1/.9:.6f}')
    print('  coefficients (zero-based noise mark and weight):',
          ' '.join(f'{j},{v:.10g}' for j,v in zip(select,weights)))
    return t,select,weights


if __name__=='__main__':
    certificate(0.,.50)
    certificate(1.20,1.80)
