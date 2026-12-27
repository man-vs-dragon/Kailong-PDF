"""A conditional registry mixture between distinct transition-metal oxide slabs.

At each boundary a fraction p is randomized among three in-plane translations.
The component retaining registry n layers away is (1-p)**n. The sodium sublattice
and intralayer covariance are left unchanged. p is not a measured fault fraction.
"""
import numpy as np

def correction(model,cell,rmax):
    a,c=cell['a'],cell['c']
    n=sum(w for _,_,w in model.expanded)
    sites=[(pos,e,w) for pos,e,w in model.expanded if e!='Na']
    r0=rmax/.94+7.;rc=r0+12.
    in_plane=int(np.ceil(2*rc/(np.sqrt(3)*a)))+2
    vertical=int(np.ceil(rc/c))+1
    ext=np.array([in_plane,in_plane,vertical])
    cells=np.indices(2*ext+1).reshape(3,-1).T-ext
    # Each physical height belongs to the nearest T plane. Work in fractional units.
    depth=2*vertical+2
    bands=np.zeros((2,depth,len(model.q)))
    for i,(p,e,w) in enumerate(sites):
        for j in range(i,len(sites)):
            t,g,u=sites[j]
            amp=model.pairs[tuple(sorted((e,g)))][0]*w*u/n*(1 if i==j else 2)
            channel=0 if e==g=='O' else 1
            sep=abs(2*cells[:,2]+int(round(2*p[2]))-int(round(2*t[2])))
            for off,coefficient in ((0,-2/3),(1,1/3),(-1,1/3)):
                x,y,h=(cells+p-t+[off/3,-off/3,0]).T
                r2=a*a*(x*x+y*y-x*y)+(h*c)**2
                use=(sep>0)&(r2<rc*rc)
                for layer in np.unique(sep[use]):
                    radii=np.sqrt(r2[use&(sep==layer)])
                    d,count=np.unique(np.round(radii,9),return_counts=True)
                    taper=np.cos(.5*np.pi*np.clip((d-r0)/12,0,1))**2
                    bands[channel,layer-1]+=(amp*coefficient*count*taper/d)@np.sin(np.outer(d,model.q))
    return bands

class Registry:
    def __init__(self,kernel,coeff):
        self.kernel=kernel;self.coeff=coeff
        self.names=kernel.names+['registry_mix']
        self.lo=np.r_[kernel.lo,0.];self.hi=np.r_[kernel.hi,1.]
        self.seeds=[np.r_[s,.05] for s in kernel.seeds]
        self.layers=np.arange(1,coeff.shape[1]+1)

    def evaluate(self,x):
        f,J=self.kernel.evaluate(x[:-1])
        p=x[-1];q2=self.kernel.q**2
        slope=np.zeros_like(f)
        weights=1-(1-p)**self.layers
        grad=self.layers*(1-p)**(self.layers-1)
        for i,B in enumerate(self.coeff):
            blur=np.exp(-.5*x[i]**2*q2)
            part=blur*(weights@B)
            f+=part;J[:,i]-=q2*x[i]*part
            slope+=blur*(grad@B)
        return f,np.column_stack([J,slope])
