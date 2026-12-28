"""Reproducible synthetic controls. All coordinates and noise are illustrative."""
from pathlib import Path
import numpy as np

CIF="""data_synthetic_Ni
_cell_length_a 3.510
_cell_length_b 3.510
_cell_length_c 3.510
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Ni1 Ni 0 0 0 1
"""

def make_example(outdir):
    dest=Path(outdir);dest.mkdir(parents=True,exist_ok=True)
    cif=dest/'synthetic_Ni.cif'
    gr=dest/'synthetic_Ni.gr'
    cif.write_text(CIF,encoding='utf-8')
    a=3.51*1.012
    r=np.arange(75,801)*.02
    q=np.linspace(.75,20,4001)
    r0=16/.94+7
    cutoff=r0+12
    idx=np.indices((51,51,51)).reshape(3,-1)-25
    # The FCC Bravais lattice is the even sublattice of half-cell translations.
    squares=np.sum(idx*idx,axis=0)
    d,n=np.unique(squares[(squares%2==0)&(squares>0)],return_counts=True)
    d=a*np.sqrt(d)/2
    def taper(D):
        return np.cos(np.pi/2*np.clip((D/1.012-r0)/12,0,1))**2
    summed=np.sin(np.outer(q,d))@(n*taper(d)/d)
    rd=np.arange(0,cutoff*1.012+.001,.002)
    # Use a separate numerical quadrature for the homogeneous reference density.
    baseline=np.concatenate([np.sin(np.outer(piece,rd))@(rd*taper(rd)*.002*4*np.pi*4/a**3)
                             for piece in np.array_split(q,35)])
    fq=(summed-baseline)*np.exp(-.5*(.085*q)**2)
    np.savetxt(dest/'synthetic_Ni.fq',np.c_[q,1.25*fq],fmt='%.12g',
               header='Synthetic Ni X-ray. Unwindowed. Qdamp=0. No noise.\nQ F(Q)')
    g=1.25*np.exp(-.5*(.032*r)**2)*2/np.pi*np.trapezoid(np.sin(np.outer(r,q))*fq,q,axis=1)
    rng=np.random.default_rng(810)
    noise=rng.normal(size=len(r))*.012*np.std(g)
    noise[[24,175,302,600]]+=[3.,-2.,2.,-2.]
    np.savetxt(gr,np.c_[r,g+noise],fmt='%.12g',header='Synthetic FCC Ni. Qmin=0.75 Qmax=20.0. a=3.55212 sigma=0.085 Qdamp=0.032 scale=1.25\nr G(r)')
    return cif,gr

P2_CIF="""data_synthetic_P2
_symmetry_space_group_name_H-M 'P 63/m m c'
_cell_length_a 2.92
_cell_length_b 2.92
_cell_length_c 11.34
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Mn1 Mn 0 0 0 .75
Mg1 Mg 0 0 0 .25
O1 O 1/3 2/3 .093 1
Na1 Na 0 0 .25 .30
Na2 Na 1/3 2/3 .75 .37
"""

def make_p2(outdir):
    """Synthetic in-family control, not an independent model validation."""
    import layerlab
    dest=Path(outdir);dest.mkdir(parents=True,exist_ok=True)
    cif,gr=dest/'synthetic_P2.cif',dest/'synthetic_P2.gr'
    cif.write_text(P2_CIF,encoding='utf-8')
    r=np.linspace(1.5,15.,676)
    model,cell=layerlab._powder(P2_CIF,1.,21.,r[-1])
    profile=dict(layerlab._profiles(model,cell,r,r[-1],'lorch'))['sqrt3']
    y=.2*profile([.161,.133,.23,1.91,2.06,.078,.044])
    noise=np.random.default_rng(2026).normal(size=len(r))*.01*np.std(y)
    np.savetxt(gr,np.c_[r,y+noise],fmt='%.12g',header='Synthetic P2 neutron. Qmin=1 Qmax=21 window=lorch Mn-O=1.91 Mg-O=2.06\nr G(r)')
    return cif,gr

FE_CIF=CIF.replace('synthetic_Ni','synthetic_Fe').replace('3.510','2.855').replace(
    'F m -3 m','I m -3 m').replace('Ni1 Ni','Fe1 Fe')

def ni_bragg():
    """Corrected d profile from tabulated cubic multiplicities, Gaussian peaks."""
    from userfit import EL,_factor
    d=np.linspace(.84,2.24,2801)
    counts=5.+3.*d
    ff=_factor('Ni','xray')
    for norm,mult in [(3,8),(4,6),(8,12),(11,24),(12,8),(16,6)]:
        center=3.55212/np.sqrt(norm)
        amp=float(EL.ScatFac(ff,np.array([.25/center**2]))[0])
        width=.0021*center
        counts+=.0007*mult*amp**2*np.exp(-.5*((d-center)/width)**2)/(np.sqrt(2*np.pi)*width)
    sd=.28+.10*np.sqrt(counts)
    return np.c_[d,counts+sd*np.random.default_rng(235).normal(size=len(d)),sd]


def make_mix(outdir):
    """Two distinct pure cubic phases, generated using the ordinary F9 kernel."""
    import userfit as U
    dest=Path(outdir);dest.mkdir(parents=True,exist_ok=True)
    r=np.arange(75,801)*.02
    y=np.zeros_like(r)
    for name,text,start,a,width,scale in [('Ni',CIF,3.510,3.55212,.075,.72),
                                          ('Fe',FE_CIF,2.855,2.875,.095,.38)]:
        path=dest/f'synthetic_{name}.cif'
        path.write_text(text,encoding='utf-8')
        model=U.Powder(path,.75,20.,16.)
        y+=scale*model.profile(r,model.kernel(r),[a/start,width,.026])
    noise=np.random.default_rng(2027).normal(size=len(r))*.006*np.std(y)
    np.savetxt(dest/'synthetic_mix.gr',np.c_[r,y+noise],fmt='%.12g',
               header='Synthetic Ni + Fe X-ray. Qmin=0.75 Qmax=20.0 window=rectangle\nr G(r)')

def control(gap):
    # Independent direct Debye construction, at much finer Q steps than the fit uses.
    r = np.arange(1.5,12,.01)
    q = np.linspace(1.5,25,1701)
    shell = sum(np.sin(q*d)/d for d in (1.9-gap/2,1.9+gap/2))*.5
    shell *= np.exp(-.5*(q*.05)**2)
    mg = np.sin(q*2.075)/2.075*np.exp(-.5*(q*.085)**2)
    h = np.sin(np.outer(r,q))*np.cos(np.pi*q/50)
    h[:,[0,-1]] *= .5
    y = -(h@shell) + .36*(h@mg)
    y /= abs(y).max()
    return dict(r=r,obs=y,calc=y+np.random.default_rng(0).normal(size=len(r))*.014,
                probe='neutron',qmin=q[0],qmax=q[-1],window='cosine',has_mg=True)
