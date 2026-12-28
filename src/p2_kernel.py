"""Vectorized P2 neutron Debye bands and analytic derivatives before the r transform."""
import numpy as np
import layerlab as L

def _bands(model, cell, rmax, pattern):
    q, weights = model.q, model.pairs
    n = sum(w for _, _, w in model.expanded)
    site = {'Mn':'T', 'Mg':'T', 'O':'O', 'Na':'N'}
    frac = {e: sum(w for _,el,w in model.expanded if el==e)/n for e in site}
    baseline = model.baseline(q)
    bands = {}
    for (x,y), spline in model.splines.items():
        key = ''.join(sorted((site[x],site[y])))
        pair_fraction = frac[x]*frac[y]*(1 if x==y else 2)
        bands[key] = bands.get(key,0.) + weights[x,y]*(spline(q)+pair_fraction*baseline)
    a = cell['a']
    tm = np.sqrt(a*a/3 + (cell['c']*cell['z'])**2)
    local = 24/n*np.array([L.MN*weights['Mn','O'][0], L.MG*weights['Mg','O'][0]])
    bands['OT'] -= local.sum()*np.sin(q*tm)/tm
    nn = a/np.sqrt(3)
    k = 12/n*cell['na_2b']*cell['na_2d']*weights['Na','Na'][0]
    bands['NN'] -= k*np.sin(q*nn)/nn
    if pattern!='random':
        h,d,count,taper = L._shells(a,rmax)
        contrast = weights['Mg','Mg'][0]+weights['Mn','Mn'][0]-2*weights['Mg','Mn'][0]
        correction = 2/n*L._covariance(h,pattern)*contrast*count*taper/d
        bands['TT'] += correction@np.sin(d[:,None]*q)
    return np.array([bands[k] for k in ('OO','OT','TT','NO','NT','NN')]),local


class _Kernel:
    def __init__(self, model, cell, rmax, pattern, extended):
        if pattern not in L.PATTERNS:
            raise ValueError('请选择 P2 面内排列。')
        self.q = model.q
        self.q2 = self.q**2
        self.extended = extended
        self.bands, self.local = _bands(model,cell,rmax,pattern)
        self.names = list(L.LABELS)
        self.lo,self.hi = np.array(L.LOWER),np.array(L.UPPER)
        self.seeds = [np.array(s) for s in L.SEEDS]
        self.ids=[0,1,1,2,2,2]
        if extended:
            # Four O sites, six same-plane O neighbours at a, both orientations counted.
            self.a = cell['a']
            n = sum(w for _, _, w in model.expanded)
            self.oo = 24/n*model.pairs['O','O'][0]
            self.names += ['delta_oo','sig_oo_plane']
            self.lo = np.r_[self.lo,-.08,.05]
            self.hi = np.r_[self.hi,.08,.30]
            self.seeds = [np.r_[s,0.,s[0]] for s in self.seeds]

    def evaluate(self,x):
        x=np.asarray(x)
        q,q2 = self.q,self.q2
        bands = self.bands
        sig = x[self.ids]
        blur = np.exp(-.5*sig[:,None]**2*q2)
        parts = bands*blur
        jac = np.zeros((len(x),len(q)))
        for j,p in zip(self.ids,parts):
            jac[j] -= x[j]*q2*p
        r=x[3:5,None]
        line=np.sin(q*r)/r
        amp=self.local[:,None]*np.exp(-.5*x[5]**2*q2)
        peaks=(amp*line).sum(axis=0)
        jac[3:5]=amp*(q*np.cos(q*r)-line)/r
        jac[5]=-x[5]*q2*peaks
        fq=parts.sum(axis=0)+peaks
        if self.extended:
            d=self.a+x[7]
            old=self.oo*blur[0]*np.sin(q*self.a)/self.a
            amp=self.oo*np.exp(-.5*x[8]**2*q2)
            new=amp*np.sin(q*d)/d
            fq+=new-old
            jac[0]+=x[0]*q2*old
            jac[7]=(amp*q*np.cos(q*d)-new)/d
            jac[8]=-x[8]*q2*new
        return fq,jac.T


def build(model,cell,rmax,pattern,extended):
    return _Kernel(model,cell,rmax,pattern,extended)
