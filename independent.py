"""Independent Markov-generator and matrix-pencil reconstructions of the step protocol."""
import numpy as np
from scipy.linalg import expm,eigvals
from protocol import ghosts,rates,B,corr
f,g=ghosts()
s,t=.00646953,150.897
v=np.array([-1.,1.])
def matrix_corr(fam, calibration=1.):
    acc=0.
    for r,h in zip(rates(fam,B[0]),rates(fam,B[-1])):
        J=np.array([[-1,1],[1,-1]])/2
        acc+=v@expm(s*r*J)@expm(t*h*J)@(calibration*v)/2
    return acc/len(fam)
for fam in (f,g):
    for calibration in (1., -2., .375):
        calibrated=matrix_corr(fam,calibration)/calibration
        assert abs(calibrated-corr(fam,s,t))<1e-12
print('Two-state continuous-time transition matrices reproduce both calibrated step covariances within 1e-12 for factors 1, -2 and 0.375.')
# Discrete moments of a constructed joint measure, including shared single-temperature rates.
left=np.array([.22,.56,.83]); right=np.array([.31,.68,.91])
joint=np.array([[.09,0,.18],[0,.25,.07],[.15,.26,0]])
v1=np.vander(left,6,increasing=True).T
v2=np.vander(right,6,increasing=True).T
mom=v1@joint@v2.T
def roots(seq):
    ix=np.add.outer(np.arange(3),np.arange(3))
    return np.sort(eigvals(seq[ix+1],seq[ix]).real)
q,h=roots(mom[:,0]),roots(mom[0,:])
V=np.vander(q,increasing=True).T
W=np.vander(h,increasing=True).T
rec=np.linalg.solve(W,np.linalg.solve(V,mom[:3,:3]).T).T
assert np.max(abs(rec-joint))<1e-11
print('Recovered shared-rate joint weights by two Hankel pencils and a rectangular Vandermonde inversion.')
