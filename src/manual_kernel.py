"""Differentiable periodic PDF for symmetry-related atoms and phase mixtures.

Distances use the fractional metric. Each asymmetric site is the origin of
a full neighbour sum weighted by its orbit multiplicity. The homogeneous
reference is partitioned by site pair before applying the same width as the
pair sum. All profiles on a given scan share Q, the window and Qdamp.
"""
import math
import numpy as np
from scipy.fft import dst, next_fast_len
from scipy.interpolate import CubicSpline
from userfit import EL
from qwindows import weights


def metric(cell,derivative):
    lengths=cell[:3]
    radians=np.deg2rad(cell[3:])
    G=np.diag(lengths**2)
    dG=np.zeros((3,3,derivative.shape[1]))
    for i,a in enumerate(lengths):
        dG[i,i]=2*a*derivative[i]
    for k,(i,j) in enumerate(((1,2),(0,2),(0,1))):
        a,b=lengths[i],lengths[j]
        c=np.cos(radians[k])
        G[i,j]=G[j,i]=a*b*c
        dG[i,j]=dG[j,i]=(b*derivative[i]+a*derivative[j])*c-a*b*np.sin(radians[k])*np.deg2rad(derivative[k+3])
    if np.linalg.det(G)<=1.e-10 or not np.all(np.isfinite(G)):
        raise ValueError('无效的晶胞体积，请检查晶轴、晶角和变化范围。')
    return G,dG


class Grid:
    def __init__(self,r,s):
        self.r=r
        rmax=s['rmax']
        start=rmax/.94+7.
        self.rc=start+12.
        self.dr=.004
        self.nbin=int(np.ceil(self.rc/self.dr))+4
        radial=np.arange(self.nbin)*self.dr
        self.taper=np.cos(.5*np.pi*np.clip((radial-start)/12.,0,1))**2
        self.size=next_fast_len(int(np.ceil(np.pi*self.rc/(.26*self.dr))))
        lo,hi=s['qmin'],s['qmax']
        last=int(np.ceil(hi*1.06*self.size*self.dr/np.pi))+6
        self.freq=np.arange(last)*np.pi/(self.size*self.dr)
        n=max(300,int(np.ceil((hi-lo)*(rmax+1.06*self.rc)*4/np.pi)))
        self.q=np.linspace(lo,hi,n+1)
        self.H=self.kernel(r,s)
        self.homo=self.transform((4*np.pi*radial*self.dr)[None,:])[0]

    def kernel(self,r,s):
        q=self.q
        scale=weights(q,s.get('window','rectangle'),q[-1])*(2/np.pi)*(q[1]-q[0])
        scale[[0,-1]]*=.5
        return np.sin(np.outer(r,q))*scale

    def transform(self,array):
        series=dst((array*self.taper)[:,1:],type=1,n=self.size-1,axis=1)
        table=np.empty((len(array),len(self.freq)))
        table[:,0]=0.
        table[:,1:]=.5*series[:,:len(self.freq)-1]
        return CubicSpline(self.freq,table,axis=1)(self.q)

    def deposit(self,d,dd):
        # Cubic cardinal interpolation. Differentiate both bin weights and 1/d.
        x=d/self.dr
        ix=x.astype(np.intp)
        u=x-ix
        w=(-(u*(u-1)*(u-2))/6, (u+1)*(u-1)*(u-2)/2,
           -(u+1)*u*(u-2)/2, (u+1)*u*(u-1)/6)
        dw=((-3*u*u+6*u-2)/6,(3*u*u-4*u-1)/2,(-3*u*u+2*u+2)/2,(3*u*u-1)/6)
        out=np.zeros((len(dd)+1,self.nbin))
        for shift,(weight,slope) in enumerate(zip(w,dw),-1):
            base=weight/d
            ds=(slope/self.dr-base)/d
            bins=ix+shift
            out[0]+=np.bincount(bins,base,minlength=self.nbin)
            for j,dv in enumerate(dd):
                out[j+1]+=np.bincount(bins,ds*dv,minlength=self.nbin)
        return self.transform(out)


class Phase:
    def __init__(self,pid,parameters,grid,probe):
        self.grid=grid
        self.pid=pid
        self.crystal=crystal=parameters.crystals[pid]
        self.ids={k.removeprefix(pid+'.'):i for k,i in parameters.index.items() if k.startswith(pid+'.')}
        self.cell=np.array([self.ids[k] for k in ('a','b','c','alpha','beta','gamma')])
        self.labels=list(crystal.sites)
        self.pos=np.array([[self.ids[label+'.'+axis] for axis in 'xyz'] for label in self.labels])
        self.occ=[self.ids[label+'.occ'] for label in self.labels]
        self.uiso=[self.ids[label+'.uiso'] for label in self.labels]
        self.j=parameters.matrix
        self.orbits=[crystal.sites[label]['ops'] for label in self.labels]
        self.mult=np.array(list(map(len,self.orbits)))
        self.last=None
        q=grid.q
        self.ff=[]
        for label in self.labels:
            e=crystal.sites[label]['element']
            f=crystal.ffs[e]
            if probe=='neutron':amp=np.full_like(q,f)
            elif probe=='electron':amp=np.exp(-np.outer((q/(4*np.pi))**2,f['fb']))@f['fa']
            else:amp=EL.ScatFac(f,(q/(4*np.pi))**2)
            self.ff.append(amp)
        self.ff=np.array(self.ff)
        self.pairs=[(i,j) for i in range(len(self.labels)) for j in range(i,len(self.labels))]
        self.geom=np.r_[self.cell,self.pos.ravel()]

    def vectors(self,v):
        """Yield periodic pair vectors and directional derivatives in the direct cell."""
        G,dG=metric(v[self.cell],self.j[self.cell])
        V=np.sqrt(np.linalg.det(G))
        inv=np.linalg.inv(G)
        dlogV=.5*np.einsum('ij,ijk->k',inv,dG)
        extent=np.ceil(self.grid.rc*np.sqrt(np.diag(inv))+.5).astype(int)
        candidates=math.prod(int(2*x+1) for x in extent)
        if candidates>2000000 or candidates*sum(self.mult[j] for _,j in self.pairs)>1.6e8:
            raise ValueError('晶胞展开规模过大。请缩小 r 上限或改用常规小晶胞。')
        tr=np.indices(2*extent+1).reshape(3,-1).T-extent
        xyz=v[self.pos]
        dxyz=self.j[self.pos]
        cell_cols=np.any(dG!=0,axis=(0,1))
        for i,j in self.pairs:
            # One asymmetric origin, all equivalent targets, including periodic images.
            M,t=map(np.array,zip(*self.orbits[j]))
            offsets=xyz[i]-(M@xyz[j]+t)
            doff=dxyz[i]-M@dxyz[j]
            cols=np.flatnonzero(cell_cols|np.any(doff!=0,axis=(0,1)))
            f=(offsets[:,None,:]+.5)%1.-.5+tr
            squared=np.sum((f@G)*f,axis=2)
            row,idx=np.where((squared>1.e-12)&(squared<self.grid.rc**2))
            u=f[row,idx]
            d=np.sqrt(squared[row,idx])
            if d.size and np.min(d)<.2:
                raise ValueError(f'{self.pid} 中 {self.labels[i]} 与 {self.labels[j]} 间距小于 0.2 Å，请检查坐标范围。')
            dd=[]
            for col in cols:
                diff=np.einsum('ij,ij->i',u@dG[:,:,col],u)*.5
                if np.any(doff[:,:,col]):
                    diff+=np.einsum('ij,ij->i',u@G,doff[row,:,col])
                dd.append(diff/d)
            yield i,j,V,dlogV,G,dG,u,doff,row,d,cols,dd

    def distances(self,v):
        geo=v[self.geom]
        if self.last is not None and np.array_equal(self.last,geo):
            return self.shells
        shells=[]
        for i,j,V,dlogV,G,dG,u,doff,row,d,cols,dd in self.vectors(v):
            table=self.grid.deposit(d,dd)
            mult=self.mult[i]*(1 if i==j else 2)
            density=self.mult[j]*self.grid.homo/V
            shell=(table[0]-density)*mult
            dshell=np.zeros((self.j.shape[1],len(shell)))
            dshell[cols]=table[1:]
            dshell+=dlogV[:,None]*density
            shells.append((shell,dshell*mult))
        self.last=geo.copy()
        self.shells=shells
        return shells

    def evaluate(self,v):
        occ=v[self.occ]
        do=self.j[self.occ]
        counts=self.mult*occ
        n=counts.sum()
        amp=counts@self.ff
        if n<=0 or np.min(abs(amp))<1.e-5*n:
            raise ValueError(f'{self.pid} 平均散射振幅接近零，请复核占位率与探针。')
        coeff=n/amp**2
        dn=self.mult@do
        damp=(self.mult[:,None]*do).T@self.ff
        dcoeff=coeff*(dn[:,None]/n-2*damp/amp)
        F=np.zeros_like(amp)
        J=np.zeros_like(dcoeff)
        si=self.ids['sigma']
        sigma=v[si]
        q2=-.5*self.grid.q**2
        for (i,j),(shell,dshell) in zip(self.pairs,self.distances(v)):
            a,b=self.uiso[i],self.uiso[j]
            var=v[a]+v[b]+sigma**2
            dvar=self.j[a]+self.j[b]+2*sigma*self.j[si]
            blur=self.ff[i]*self.ff[j]*np.exp(q2*var)
            pair=occ[i]*occ[j]
            dp=occ[i]*do[j]+occ[j]*do[i]
            signal=blur*shell
            F+=signal*pair
            J+=pair*blur*dshell+signal*(dp[:,None]+pair*dvar[:,None]*q2)
        scale=self.ids['scale']
        return v[scale]*coeff*F,(v[scale]*(coeff*J+F*dcoeff)+self.j[scale,:,None]*(coeff*F)).T


class Model:
    def __init__(self,params,r,settings,probe):
        self.params=params
        self.grid=Grid(r,settings)
        self.phases=[Phase(k,params,self.grid,probe) for k in params.crystals]
        self.r=r
        self.last=None

    def forward(self,x):
        if self.last is None or not np.array_equal(self.last,x):
            p=self.params
            v=p.offset+p.matrix@x
            i=p.index['qdamp']
            pairs=[phase.evaluate(v) for phase in self.phases]
            self.fqs=[z[0] for z in pairs]
            self.env=np.exp(-.5*(self.r*v[i])**2)
            self.logdev=-self.r[:,None]**2*v[i]*p.matrix[i]
            self.cache=(np.sum(self.fqs,axis=0),np.sum([z[1] for z in pairs],axis=0))
            self.last=x.copy()
        return *self.cache,self.env,self.logdev

    def curves(self,x):
        self.forward(x)
        return np.array([self.env*(self.grid.H@f) for f in self.fqs])

    def jacobian(self,x):
        """Unmasked derivative of the total physical curve, in independent units."""
        f,df,env,log=self.forward(x)
        H=self.grid.H
        return env[:,None]*(H@df+(H@f)[:,None]*log)
