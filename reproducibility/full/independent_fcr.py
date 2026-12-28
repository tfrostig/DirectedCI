"""Independent quadrature of FCR for four signals of size plus or minus three."""
import numpy as np
from scipy.special import ndtr, ndtri, roots_legendre
from scipy.optimize import brentq

c = ndtri(.975)
mass = ndtr(3-c) + ndtr(-c-3)
u = 3 + ndtri(ndtr(c-3) + .95*mass)
w = 1.3*(u-c)
l = brentq(lambda a: ndtr(a+w-3)-ndtr(a-3)-.95*mass,c,3)
z = -ndtri(.05*ndtr(-c))
span = 2*c + 1.3*(2*z-2*c)
d = brentq(lambda a: ndtr(-a)+ndtr(a-span)-.1*ndtr(-c),c,z)

def rule(mu,n):
    """Split the residual distribution at every selection and coverage boundary."""
    edges = [-z,d-span,-c,c,d,z] if mu==0 else np.sign(mu)*np.array([-c,c,l,u,l+w])
    points = np.unique(np.r_[-10, np.sort(edges)-mu,10])
    nodes,weights = roots_legendre(n)
    half = np.diff(points)[:,None]/2
    x = (points[:-1,None] + half*(1+nodes)).ravel()
    y = x+mu
    selected = abs(y)>c
    if mu:
        t = np.sign(mu)*y
        std = (t<c)|(t>u)
        mp = (t<l)|(t>l+w)
        dp = std
    else:
        std = mp = abs(y)>z
        dp = (y<d-span)|(y>d)
    fail = np.column_stack([std,mp,dp]) & selected[:,None]
    return x,(half*weights).ravel(),selected,fail

def density(x):
    return np.exp(-x*x/2)/np.sqrt(2*np.pi)

def evaluate(mu,rho,n,signals):
    """Propagate probability and expected misses by method, null status and count."""
    grid = {m:rule(m,n) for m in (mu,0)}
    p = len(signals)
    sigma = np.sqrt(1-rho*rho)
    for i, signal in enumerate(signals):
        x,weights,selected,fail = grid[mu if signal else 0]
        if i==0:
            t = np.zeros((len(x),p+1,7))
            t[:,0,0] = density(x)*weights
        else:
            kernel = density((x[:,None]-rho*prev)/sigma)*weights[:,None]/sigma
            t = np.einsum("ij,jkm->ikm",kernel,t)
            assert np.all(np.isfinite(t))
        t[selected,1:,:] = t[selected,:-1,:]
        t[selected,0,:] = 0
        start = 1 if signal else 4
        t[:,:,start:start+3] += t[:,:,:1]*fail[:,None,:]
        prev = x
    sums = t.sum(axis=0)
    r = np.arange(p+1)
    assert abs(sums[:,0].sum()-1)<1.e-10
    part = sums[1:,1:].reshape(p,2,3)
    mfcr = part.sum(axis=(0,1))/(r@sums[:,0])
    assert np.max(abs(mfcr-.05))<1.e-10
    fcr = (part/r[1:,None,None]).sum(axis=0)
    return fcr,sums[0,0]

if __name__=="__main__":
    print('bounds',c,u,l,l+w,z,d-span,d)
    for rho in (.7,-.7,0):
        for mu in (3,-3):
            design = [True]*4+[False]*16
            a,p0 = evaluate(mu,rho,24,design)
            b,_ = evaluate(mu,rho,36,design)
            print(rho,mu,'total',a.sum(axis=0)*100,'signals',a[0]*100,'nulls',a[1]*100,'p0',p0,'grid diff',abs(a-b).max())
    print('spaced',evaluate(3,.7,32,[True,False,False,False,False]*4)[0].sum(axis=0)*100)
