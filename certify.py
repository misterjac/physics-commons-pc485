"""Audit fixed positive spectral majorants with temperature and power uncertainty."""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
COLD={0:'1.057',2:'.0000035',3:'.0000084',4:'.000013',5:'.0000144',6:'.000097',7:'.000091',9:'.00543'}
HOT={22:'.001411'}
TARGET=16


def certify(weights,low,high,tau):
    with localcontext() as ctx:
        ctx.prec=42
        rows=[r for r in csv.DictReader(Path(__file__).with_name('silver.csv').open()) if r['kind']=='noise']
        ts=[100+(D(r['x_px'])-316)*500/273 for r in rows]
        ys=[D(r['y_px']) for r in rows]
        kb=D('0.00008617333262145')
        # x coordinates include an allowed independent temperature shift of two kelvin.
        bmin=[1/(kb*(t+2)) for t in ts]
        bmax=[1/(kb*(t-2)) for t in ts]
        # All probe temperatures are strictly on the same side of target on their error intervals.
        assert all((ts[i]+2<ts[TARGET]-2 if tau==D('1e-11') else ts[i]-2>ts[TARGET]+2) for i in weights)
        pi=D('3.141592653589793238462643383279502884197')
        ylo=(2*pi*20*tau)**2
        yhi=(2*(pi+D('1e-39'))*20*tau)**2
        n=2500
        low,high=D(low),D(high)
        step=(high-low)/n
        weakest=D('Infinity')
        for q in range(n):
            l=low+q*step
            h=l+step
            total=D(0)
            for i,wi in weights.items():
                diff=bmin[i]-bmax[TARGET]
                exp_lo=(diff*(l if diff>=0 else h)).exp()
                ratio=exp_lo*(1+ylo*(2*bmin[TARGET]*l).exp())/(1+yhi*(2*bmax[i]*h).exp())
                total+=D(wi)*ratio
            weakest=min(weakest,total)
        # Tighten only via a conservative, rounded-up uniform rescaling.
        scale=(D(1000)/weakest).to_integral_value(rounding='ROUND_CEILING')/1000+D('.001')
        assert scale*weakest>D('1.0001')
        limit=scale*sum(D(w)*D(10)**((ys[TARGET]-ys[i])/D('85.5')) for i,w in weights.items())
        if tau==D('1e-14'):
            # Both log(omega*tau) + beta*E are positive on the outward ray.
            assert (40*pi*tau).ln()+min(bmin[i] for i in weights)*high>0
        print(f'E={low} to {high}, scale={scale}, certified_lower_margin={scale*weakest:.6f}, nominal={limit:.7f}, with_power_tolerance={limit*11/9:.7f}')
        return float(limit*11/9)


if __name__=='__main__':
    a=certify(COLD,'0','.50',D('1e-11'))
    b=certify(HOT,'1.20','1.80',D('1e-14'))
    print(f'fraction of measured 20 Hz power at target in (.5,1.2) eV >= {1-a-b:.6f}')
