"""Construct finite positive ensembles and rigorous two-sample energy-band bounds."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import linprog
KB=8.617333262145e-5
X=-np.log(2*np.pi*20)


def read():
    with Path(__file__).with_name('silver.csv').open() as f:
        rows=list(csv.DictReader(f))
    def arrays(kind):
        a=[r for r in rows if r['kind']==kind]
        return [np.array([float(r[k]) for r in a]) for k in ('x_px','y_px','halfheight_px')]
    x,y,_=arrays('noise')
    t=100+(x-316)*500/273
    # Relative spectral powers; arbitrary common normalization at pixel y=222.
    power=10**((222-y)/85.5)
    x,y,dy=arrays('alpha')
    ta=100+(x-316)*500/273
    alpha=1+(444-y)/255.
    return t,power,ta,alpha,dy/255.


def mat(t,e,a):
    u=X-a-e[None,:]/(KB*t[:,None])
    return 1/np.cosh(u),1-np.tanh(u)


def solve(a,output=False,band=1.):
    t,p,ta,alpha,err=read()
    e=np.arange(max(.015,(X-a-3)*KB*t.min()),min(1.85,(X-a+3)*KB*t.max()),.002)
    k,_=mat(t,e,a)
    h,sl=mat(ta,e,a)
    if band>1:
        # Band-averaged log slope is a ratio of endpoint powers. Its bounds stay linear.
        half=np.log(band)/2
        u=X-a-e[None,:]/(KB*ta[:,None])
        high=1/np.cosh(u-half)
        low=1/np.cosh(u+half)
        slope_rows=[low-high*band**((alpha+err-1)[:,None]),
                    high*band**((alpha-err-1)[:,None])-low]
    else:
        slope_rows=[h*(sl-(alpha+err)[:,None]),h*((alpha-err)[:,None]-sl)]
    # Minimize the maximum fractional power residual subject to the five slope bars.
    # A homogeneous inequality on the slope is linear after multiplying by positive power.
    rows=np.vstack([k/p[:,None],-k/p[:,None],*slope_rows])
    col=np.r_[-np.ones(2*len(p)),np.zeros(2*len(alpha))]
    rhs=np.r_[np.ones(len(p)),-np.ones(len(p)),np.zeros(2*len(alpha))]
    fit=linprog(np.r_[np.zeros(len(e)),1.],A_ub=np.c_[rows,col],b_ub=rhs,method='highs')
    assert fit.success
    w=fit.x[:-1]
    measured=k@w
    preds=(h*sl)@w/(h@w)
    if band>1:
        preds=1+np.log((low@w)/(high@w))/np.log(band)
    assert np.max(np.abs(measured/p-1)) <= fit.fun+1e-7
    assert np.all(abs(preds-alpha)<=err+2e-6)
    i=np.argmin(abs(t-400))
    noise_fraction=k[i]*w/measured[i]
    if output:
        print(f'tau0={np.exp(a):.0e}s max_relative_power_error={fit.fun:.5f} active={np.count_nonzero(w>1e-9)}')
        print('  local 20 Hz slope proxies',' '.join(f'{v:.4f}' for v in preds))
        print(f'  noise-weighted E at {t[i]:.2f}K: mean={e@noise_fraction:.4f} eV; fraction below .85 eV={sum(noise_fraction[e<.85]):.4f}')
    return e,w,fit.fun


if __name__=='__main__':
    for tau in (1e-14,1e-13,1e-12,1e-11):
        solve(np.log(tau),True)
    for band in (2.,10.):
        print(f'finite-frequency slope across factor {band:.0f}')
        for tau in (1e-14,1e-11):
            _,_,err=solve(np.log(tau),band=band)
            print(f'  tau0={tau:.0e}s max_relative_power_error={err:.5f}')
