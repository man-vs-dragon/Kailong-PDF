"""Shared-index contractions inside bounded variable-projection refinement.

The ATG budget applies to D_Q, never to the experimental rank or the statistical
significance of a parameter. The trust-region cost always uses unmasked data.
"""
from functools import lru_cache
import numpy as np
from scipy.optimize import least_squares
from v3_atg import atg

@lru_cache(maxsize=256)
def budget(d,capacity,q_bits):
    """Largest binary-mask omission satisfying an ATG cut lower bound target."""
    if not .5<=capacity<=1 or not 1<=q_bits<=64:raise ValueError('切分秩保底比例应为 50–100%，同余位数应为 1–64。')
    lo,hi=0,d
    while hi-lo>1:
        mid=(lo+hi)//2
        if atg(d,(mid/d)**.5,0,q_bits)['rank_lower']>=capacity*d:lo=mid
        else:hi=mid
    return lo

def project(f,y,w,fixed,J=None):
    """Weighted nonnegative amplitude, differentiated including its dependence on f."""
    den=float(f@(w*f))
    sc=float(fixed) if fixed is not None else max(0.,float(f@(w*y))/max(den,1.e-24))
    if J is None:return sc
    if fixed is not None or not sc or den<=1.e-24:return sc*J
    ds=(w*(y-2*sc*f))@J/den
    return sc*J+np.outer(f,ds)

class Tangent:
    """A shared Q gate for all fitted columns. No deleted experimental rows."""
    def __init__(self,H,y,w,forward,scales,fixed=None,capacity=.8,q_bits=8):
        self.H=H;self.y=y;self.w=w;self.forward=forward
        self.factor=np.sqrt(w)/max(np.linalg.norm(y),1.e-15)
        self.scales=scales;self.fixed=fixed
        self.capacity=capacity;self.q_bits=q_bits
        self.d=H.shape[1]
        self.trace=[];self.last=None;self.calls=0
        self.kernel_norm=np.sqrt(np.einsum('ij,ij->j',H,H))
    def value(self,x):
        if self.last is None or not np.array_equal(x,self.last):
            fq,self.df,self.env,self.dlog=self.forward(x)
            self.f=self.env*(self.H@fq)
            self.sc=project(self.f,self.y,self.w,self.fixed)
            self.last=x.copy();self.calls+=1
        return self.factor*(self.sc*self.f-self.y)
    def jac(self,x,exact=False):
        err=self.value(x)
        step=len(self.trace)
        # Increase guaranteed cut rank over successive accepted nonlinear steps.
        cap=1. if exact or step>=8 else 1.-(1.-self.capacity)*(.73**step)
        maxdrop=budget(self.d,cap,self.q_bits)
        omit=0
        if maxdrop:
            # Upper bound on the sum of removed rank-one contribution norms.
            a=self.df*self.scales
            power=self.kernel_norm*np.linalg.norm(a,axis=1)
            order=np.argsort(power,kind='stable')
            cum=np.cumsum(power[order[:maxdrop]])
            omit=int(np.searchsorted(cum,.015*(.65**step)*power.sum(),side='right'))
        if omit:
            keep=np.ones(self.d,dtype=bool);keep[order[:omit]]=False
            # Each derivative shares D_Q. Contract only columns with surviving index.
            jac=self.H[:,keep]@self.df[keep]
        else:jac=self.H@self.df
        jac=self.env[:,None]*jac+self.f[:,None]*self.dlog
        J=self.factor[:,None]*project(self.f,self.y,self.w,self.fixed,jac)
        bound=atg(self.d,(omit/self.d)**.5,0,self.q_bits)
        if bound['rank_lower']+1.e-8<cap*self.d:raise ArithmeticError('切分秩预算核验失败')
        self.trace.append(dict(step=step,capacity=cap,rank=self.d-omit,rank_lower=bound['rank_lower'],
            epsilon=bound['epsilon'],q_count=self.d,q_bits=self.q_bits,weighted_norm=float(np.linalg.norm(err)),
            full=not omit,polish=exact))
        return J

def solve(H,y,w,forward,x0,lo,hi,scales,fixed=None,capacity=.8,q_bits=8,limit=150,penalty=None):
    """A compressed tangent proposes steps. Full Q residual decides acceptance.
    Always converge with the full analytical tangent, also after early termination.
    """
    a=Tangent(H,y,w,forward,np.asarray(scales),fixed,capacity,q_bits)
    def residual(x):
        r=a.value(x)
        return r if penalty is None else np.r_[r,penalty@x]
    def jac(x,exact):
        J=a.jac(x,exact)
        return J if penalty is None else np.vstack((J,penalty))
    def run(start,exact,n):
        return least_squares(residual,start,jac=lambda x:jac(x,exact),bounds=(lo,hi),
            max_nfev=n,x_scale=scales,ftol=2.e-10,gtol=1.e-10,xtol=1.e-10)
    x=x0
    if capacity<1:
        warm=run(x,False,9)
        x=warm.x
    res=run(x,True,limit)
    res.atg_trace=a.trace
    res.full_evaluations=a.calls
    return res

def summarize(trace):
    if not trace:return {}
    return dict(steps=len(trace),compressed=sum(not row['full'] for row in trace),
        rank_min=min(t['rank'] for t in trace),q_count=trace[0]['q_count'],
        omitted_fraction=1.-sum(t['rank'] for t in trace)/sum(t['q_count'] for t in trace),
        full_final=trace[-1]['full'])
