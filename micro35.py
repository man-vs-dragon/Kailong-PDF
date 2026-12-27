"""Directional finite-size envelopes, correlated motion and strain in G(r).

Pair variance is parameterized in Å². Analytic sensitivities are accumulated
on an auxiliary radial grid, with a Gaussian anti-alias filter removed in Q.
All instrument windows, the H transform and the Qdamp envelope are shared
with the ordinary manual model. Only the powder-averaged size/registry
envelope modifies the reference number density.
"""
from copy import copy
import numpy as np
from scipy.sparse import csc_matrix
from manual_kernel import Grid, Model as Simple, Phase as Periodic, metric


def envelope(d,z,ab,c,fault,rate):
    """Ellipsoid autocorrelation and interlayer registry survival.

    Returns the value and five partials w.r.t. d, |z|, Dab, Dc and fault
    and the partial w.r.t. rate (repeats per Å).
    """
    ia=1/ab**2 if ab else 0.
    ic=1/c**2 if c else 0.
    h=np.maximum(d*d-z*z,0.)
    rho=np.sqrt(h*ia+z*z*ic)
    t=np.minimum(rho,1.)
    shape=(1.-t)**2*(1.+.5*t)
    survival=np.exp(np.log1p(-fault)*z*rate)
    val=shape*survival
    der=np.divide(1.5*(t*t-1.)*survival,rho,out=np.zeros_like(val),where=rho>1.e-13)
    return (val,der*d*ia,der*z*(ic-ia)+val*rate*np.log1p(-fault),
            -der*h*(1/ab**3 if ab else 0.),-der*z*z*(1/c**3 if c else 0.),
            -val*z*rate/(1.-fault),val*z*np.log1p(-fault))


class Radial:
    """Sample the broadened Sine kernel with a controlled off-grid error."""
    def __init__(self,grid):
        h=self.h=min(.04,.88/grid.q[-1])
        self.pad=(1.5*h)**2
        self.rc=grid.rc
        self.rho=np.arange(h,self.rc+h/2,h)
        self.start=grid.rc-12.
        self.n=int(np.ceil((grid.rc+1.)/h))
        self.matrix=None
        nodes,w=np.polynomial.legendre.leggauss(16)
        self.cos=(nodes+1)*.5
        self.w=w*.5

    def taper(self,d):
        theta=np.clip((d-self.start)/12.,0.,1.)*np.pi
        return .5+.5*np.cos(theta),-np.pi/24.*np.sin(theta)

    def transform(self,grid,d,var,weight,dd,dvar,dweight):
        # At 1.5 bins of Gaussian padding the first alias is below 1e-13.
        h=self.h
        size=len(d)
        sig=np.sqrt(var+self.pad)
        if not size:return np.zeros((1+dd.shape[1],len(grid.q)))
        n=int(np.ceil(max(d+8*sig)/h))+2
        if n>20000:raise ValueError('距离或展宽过大，请缩小计算范围。')
        if self.matrix is None or n>self.n:
            self.n=max(n+16,int((self.rc+6.)/h))
            q=grid.q
            self.matrix=np.sin(np.outer(np.arange(self.n)*h,q))*np.exp(.5*self.pad*q*q)
        start=np.floor((d-8*sig)/h).astype(int)
        count=np.ceil((d+8*sig)/h).astype(int)-start+1
        ind=np.r_[0,np.cumsum(count)]
        if ind[-1]>12000000:raise ValueError('原子对展开太大，请缩小 r 上限。')
        row=np.repeat(np.arange(size),count)
        k=np.arange(len(row))+(start-ind[:-1])[row]
        z=(k*h-d[row])/sig[row]
        f=(h/np.sqrt(2*np.pi))*np.exp(-.5*z*z)/sig[row]*np.sign(k)
        shape=self.n,size
        bins=abs(k).astype(np.int32)
        def op(values):
            return csc_matrix((values,bins,ind),shape=shape)
        A=op(f)
        y=A@weight
        J=A@dweight
        J+=op(f*z/sig[row])@(weight[:,None]*dd)
        J+=op(f*(z*z-1)*.5/(var[row]+self.pad))@(weight[:,None]*dvar)
        return np.vstack((y,J.T))@self.matrix


class Phase(Periodic):
    def __init__(self,pid,p,grid,probe,radial,micro,axis,recipe,direction):
        super().__init__(pid,p,grid,probe)
        self.radial=radial
        self.micro=micro
        self.axis=axis
        self.neutron=probe=='neutron'
        self.direction=direction
        self.ref_xyz=np.array([p.start[k] for k in p.names])[self.pos]
        self.ref_G=metric(np.array([p.start[k] for k in p.names])[self.cell],self.j[self.cell])[0]
        self.rules={}
        for i,r in enumerate(recipe.get('pairs',[]),1):
            if r['phase']==pid:
                key=tuple(sorted((self.labels.index(r['a']),self.labels.index(r['b']))))
                self.rules.setdefault(key,[]).append((i,r))
        self.orders={}
        for i,r in enumerate(recipe.get('order',[]),1):
            if r['phase']==pid:
                for a,b in self.pairs:
                    if self.labels[a] in r['sites'] and self.labels[b] in r['sites']:
                        self.orders.setdefault((a,b),[]).append((i,r))
        # All origin mates matter if the chosen axis breaks the crystal symmetry.
        directional=any(micro[k] or axis[k].any() for k in ('size_ab','size_c','strain_ab','strain_c','fault'))
        self.orientations=[]
        for ops in self.orbits:
            weights={}
            for M,t in ops:
                normal=np.linalg.solve(M,direction) if directional else direction
                if normal[np.argmax(abs(normal))]<0:normal=-normal
                key=tuple(np.round(normal,12))
                weights[key]=weights.get(key,0.)+1/len(ops)
            self.orientations.append([(np.array(k),w) for k,w in weights.items()])

    def membership(self,i,j,u,row,v):
        """Classify original lattice images once per evaluation in a fixed reference cell."""
        ids=np.zeros(len(u),int)
        sro=np.zeros(len(u),int)
        if (i,j) in self.rules or (i,j) in self.orders:
            diff=self.ref_xyz-v[self.pos]
            rotations=np.array([m for m,t in self.orbits[j]])
            initial=u+diff[i]-(rotations@diff[j])[row]
            r=np.round(np.sqrt(np.sum((initial@self.ref_G)*initial,axis=1)),7)
            for idx,rule in self.rules.get((i,j),()):
                ids[(r>=rule['lo'])&(r<rule['hi'])]=-idx if rule.get('exclude') else idx
            for idx,rule in self.orders.get((i,j),()):
                sro[(r>=rule['lo'])&(r<rule['hi'])]=idx
        return ids,sro

    def geometry(self,v):
        geo=v[self.geom]
        if self.last is not None and np.array_equal(geo,self.last):return self.shells
        shells=[]
        dim=self.j.shape[1]
        for i,j,V,logV,G,dG,u,doff,row,d,cols,dd in self.vectors(v):
            ids,sro=self.membership(i,j,u,row,v)
            chunks=[]
            for normal,w in self.orientations[i]:
                axis=G@normal
                length=np.sqrt(normal@axis)
                sign=u@axis/length
                z=abs(sign)
                key=np.rec.fromarrays([np.rint(d*1e9),np.rint(z*1e9),ids,sro])
                _,idx,rev,mult=np.unique(key,return_index=True,return_inverse=True,return_counts=True)
                ddist=np.zeros((len(idx),dim))
                dproj=np.zeros_like(ddist)
                for col,delta in zip(cols,dd):
                    da=dG[:,:,col]@normal
                    part=(u@da+doff[row,:,col]@axis-sign*(normal@da)/length*.5)/length
                    ddist[:,col]=np.bincount(rev,weights=delta)/mult
                    dproj[:,col]=np.bincount(rev,weights=part*np.sign(sign))/mult
                chunks.append((d[idx],z[idx],ddist,dproj,mult*w,ids[idx],sro[idx]))
            shells.append(chunks[0] if len(chunks)==1 else tuple(np.concatenate(group) for group in zip(*chunks)))
        self.last=geo.copy()
        self.shells=(shells,V,logV)
        return self.shells

    def reference(self,args,drate):
        # Apply the angular mean of the same shape to the homogeneous density.
        a,c,f,rate=args
        dim=self.j.shape[1]
        if not (a or c or f or self.axis['fault'].any()):
            return self.grid.homo,np.zeros((dim,len(self.grid.q)))
        r=self.radial.rho[:,None]
        z=r*self.radial.cos
        w=4*np.pi*r[:,0]*self.radial.h*self.radial.taper(r[:,0])[0]
        tmp=envelope(r,z,*args)
        tab=np.stack([t@self.radial.w for t in (tmp[0],*tmp[3:])])*w
        if not hasattr(self,'ref_matrix'):
            self.ref_matrix=np.sin(np.outer(self.radial.rho,self.grid.q))
        out=tab@self.ref_matrix
        jac=np.stack([self.axis[k] for k in ('size_ab','size_c','fault')]+[drate])
        return out[0],jac.T@out[1:]

    def evaluate(self,v):
        m=self.micro
        ax=self.axis
        cell_c=v[self.cell[2]]
        rate=m['layer_step']/cell_c
        drate=-rate/cell_c*self.j[self.cell[2]]
        args=(m['size_ab'],m['size_c'],m['fault'],rate)
        density,d_density=self.reference(args,drate)
        shells,V,logV=self.geometry(v)
        occ=v[self.occ]
        do=self.j[self.occ]
        cnts=self.mult*occ
        n=cnts.sum()
        amp=cnts@self.ff
        if n<=0 or np.min(abs(amp))<1e-5*n:raise ValueError('平均散射振幅接近零，检查组成。')
        coeff=n/amp**2
        dcoeff=coeff*((self.mult@do)[:,None]/n-2*((self.mult[:,None]*do).T@self.ff)/amp)
        si=self.ids['sigma']
        q2=-.5*self.grid.q**2
        F=np.zeros_like(amp)
        J=np.zeros_like(dcoeff)
        a,b=m['delta1'],m['delta2']
        e,h,k=m['strain_ab'],m['strain_c'],m['qbroad']
        terms=[]
        for (i,j),(d,z,dd,dz,mult,ids,sro) in zip(self.pairs,shells):
            local=[]
            # Both the legacy conditional shell and the user-selected pairs use
            # the same radial perturbation at constant direction.
            if m['p2_local']:
                first,second=[self.crystal.sites[self.labels[l]]['element'] for l in (i,j)]
                if first==second=='Na' and i!=j:
                    mult=np.where((d<2.1)&(z<.1),0.,mult)
                if {first,second} in ({'Mn','O'},{'Mg','O'}):
                    key='mn_o' if 'Mn' in (first,second) else 'mg_o'
                    chosen=(d<2.6)&(z<.25*cell_c)
                    if not np.isclose(mult[chosen].sum()*self.mult[i],12):
                        raise ValueError('P2 第一壳配位数发生变化，请检查 O z 和晶胞边界。')
                    local.append((chosen,key,'mo_sigma'))
            if (i,j) in self.rules:
                mult=np.where(ids<0,0.,mult)
                for index in np.unique(ids[ids>0]):
                    local.append((ids==index,f'pair{index}.center',f'pair{index}.width'))
            if local:
                d,z,dd,dz=d.copy(),z.copy(),dd.copy(),dz.copy()
            for sel,key,_ in local:
                unit=z[sel]/d[sel]
                du=(dz[sel]-unit[:,None]*dd[sel])/d[sel,None]
                d[sel]=m[key]
                dd[sel]=ax[key]
                z[sel]=unit*m[key]
                dz[sel]=unit[:,None]*ax[key]+m[key]*du
            s,t=self.uiso[i],self.uiso[j]
            var=v[s]+v[t]+v[si]**2
            dv=self.j[s]+self.j[t]+2*v[si]*self.j[si]
            pair=occ[i]*occ[j]
            dp=occ[i]*do[j]+occ[j]*do[i]
            factor=self.mult[i]*(1 if i==j else 2)
            wave=self.ff[i]*self.ff[j]*factor
            base=wave*np.exp(q2*var)*self.mult[j]/V
            F-=base*pair*density
            J-=base*((dp-pair*logV)[:,None]*density+pair*(d_density+dv[:,None]*(density*q2)))
            # Correlation terms are regularized exponentially to keep variance positive.
            corr=np.exp(-a/d-b/d**2)
            variance=var*corr+(k*k+e*e)*d*d+(h*h-e*e)*z*z
            dvar=(corr[:,None]*dv+((var*corr*(a+2*b/d)/d**2+2*(k*k+e*e)*d)[:,None]*dd)
                  +(2*(h*h-e*e)*z)[:,None]*dz
                  -(var*corr/d)[:,None]*ax['delta1']-(var*corr/d**2)[:,None]*ax['delta2']
                  +(2*e*(d*d-z*z))[:,None]*ax['strain_ab']+(2*h*z*z)[:,None]*ax['strain_c']
                  +(2*k*d*d)[:,None]*ax['qbroad'])
            for sel,_,width in local:
                variance[sel]=m[width]**2+(k*k+e*e)*d[sel]**2+(h*h-e*e)*z[sel]**2
                dvar[sel]=(2*m[width]*ax[width]+2*(k*k+e*e)*d[sel,None]*dd[sel]
                          +2*(h*h-e*e)*z[sel,None]*dz[sel]+(2*k*d[sel]**2)[:,None]*ax['qbroad']
                          +(2*e*(d[sel]**2-z[sel]**2))[:,None]*ax['strain_ab']
                          +(2*h*z[sel]**2)[:,None]*ax['strain_c'])
            env,ed,ez,ea,ec,ef,er=envelope(d,z,*args)
            denv=(ed[:,None]*dd+ez[:,None]*dz+ea[:,None]*ax['size_ab']+ec[:,None]*ax['size_c']
                  +ef[:,None]*ax['fault']+er[:,None]*drate)
            taper,dt=self.radial.taper(d)
            w=mult*taper/d
            dw=(mult*(dt-taper/d)/d)[:,None]*dd
            weight=pair*w*env
            derivative=pair*(w[:,None]*denv+env[:,None]*dw)+(env*w)[:,None]*dp
            # Fixed-composition short-range order preserves row/column marginals.
            for index,rule in self.orders.get((i,j),()):
                sel=sro==index
                key=f'order{index}.alpha'
                delta=(occ[i] if i==j else 0.)-pair
                weight[sel]+=delta*m[key]*w[sel]*env[sel]
                derivative[sel]+=delta*(m[key]*(w[sel,None]*denv[sel]+env[sel,None]*dw[sel])
                                        +(w[sel]*env[sel])[:,None]*ax[key])
            if self.neutron:
                terms.append((d,variance,weight*wave[0],dd,dvar,derivative*wave[0]))
            else:
                res=self.radial.transform(self.grid,d,variance,weight,dd,dvar,derivative)
                F+=wave*res[0]
                J+=wave*res[1:]
        if self.neutron:
            res=self.radial.transform(self.grid,*(np.concatenate(b) for b in zip(*terms)))
            F+=res[0]
            J+=res[1:]
        scale=self.ids['scale']
        return v[scale]*coeff*F,(v[scale]*(coeff*J+F*dcoeff)+self.j[scale,:,None]*(coeff*F)).T


class Model(Simple):
    def __init__(self,p,r,settings,probe,config,recipe=None):
        import pairs40
        recipe=recipe or {'micro':config}
        self.aliases=pairs40.parameter_table(recipe)[1]
        direction=pairs40.direction(recipe)
        self.fields=[k for k,s in config.items() if s['free']]
        dim=len(p.free)+len(self.fields)
        self.micro={k:s['value'] for k,s in config.items()}
        axis={k:np.zeros(dim) for k in config}
        for i,k in enumerate(self.fields,len(p.free)):axis[k][i]=1.
        for name,owner in self.aliases.items():axis[name]=axis[owner]
        self.axis=axis
        self.params=copy(p)
        self.params.matrix=np.pad(p.matrix,((0,0),(0,len(self.fields))))
        self.r=r
        self.grid=Grid(r,settings)
        self.radial=Radial(self.grid)
        self.phases=[Phase(k,self.params,self.grid,probe,self.radial,self.micro,axis,recipe,direction) for k in p.crystals]
        self.last=None

    def forward(self,x):
        for key,value in zip(self.fields,x[len(self.params.free):]):
            self.micro[key]=value
        for name,owner in self.aliases.items():self.micro[name]=self.micro[owner]
        return super().forward(x)
