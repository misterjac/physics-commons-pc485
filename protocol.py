"""Finite-direction indistinguishability and a temperature-step covariance contrast."""
import math
from fractions import Fraction as F
from collections import Counter

B=(F(1),F(5,4),F(3,2))
H=(F(2),F(7,4),F(7,4))
KB=8.617333262145e-5
T0=300.
BASE_E=.52
BASE_A=math.log(1e-11)


def ghosts():
    families=[[],[]]
    for mask in range(8):
        on=[j for j in range(3) if mask&(1<<j)]
        da=-sum(B[j]*H[j] for j in on)
        de=sum(H[j] for j in on)
        families[len(on)%2].append((da,de))
    return families


def projection(fam,b):
    return Counter(a+b*e for a,e in fam)


def rates(family,b):
    return [math.exp(-(BASE_A+float(a))-(BASE_E/(KB*T0)+float(e))*float(b)) for a,e in family]


def corr(family,s,t):
    left=rates(family,B[0])
    right=rates(family,B[-1])
    return sum(math.exp(-r*s-v*t) for r,v in zip(left,right))/len(family)


def check():
    f,g=ghosts()
    assert set(f).isdisjoint(g)
    for b in B:
        assert projection(f,b)==projection(g,b)
    assert projection(f,F(7,6))!=projection(g,F(7,6))
    # Fixed logarithmic lag grids, dimensionless in units of baseline lifetimes.
    s0=1/rates([(0,0)],B[0])[0]
    t0=1/rates([(0,0)],B[-1])[0]
    best=(0.,)
    for i in range(-48,49):
        for j in range(-48,49):
            s,t=s0*2**(i/8),t0*2**(j/8)
            u,v=corr(f,s,t),corr(g,s,t)
            if abs(u-v)>best[0]:
                best=(abs(u-v),s,t,u,v)
    diff,s,t,u,v=best
    print('Four equally weighted species per mechanism. Exact matching rates at T=300,240,200 K.')
    print(f'Step 300 to 200 K: s={s:.6g}s t={t:.6g}s; covariances/variance={u:.8f},{v:.8f}; gap={diff:.8f}.')
    assert all(abs(corr(f,lag,0)-corr(g,lag,0))<1e-13 for lag in (s0,2*s0))
    assert diff>0.0001


if __name__=='__main__':
    check()
