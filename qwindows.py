"""Reciprocal-data provenance and matched experimental / calculated Q windows."""
import io
import numpy as np

LABELS={'rectangle':'矩形窗','cosine':'余弦窗','lorch':'Lorch 窗 (sinc)'}

def weights(q,window,qhi):
    q=np.asarray(q,float)
    if not np.isfinite(qhi) or qhi<=0:raise ValueError('窗函数需要正的 Q 上限。')
    if not np.isfinite(q).all() or np.any(q<0):raise ValueError('窗函数的 Q 坐标须为有限非负值。')
    if window=='rectangle':return (q<=qhi).astype(float)
    if window=='cosine':return np.where(q<qhi,np.cos((np.pi/2)*(q/qhi)),0.)
    if window=='lorch':return np.where(q<qhi,np.sinc(q/qhi),0.)
    raise ValueError('未知的 Q 窗函数。')

def source(tab,kind):
    """Keep the unwindowed reciprocal signal, including the original Q range."""
    import scatterio as io
    if kind not in ('sq','fq'):raise ValueError('重算需要未加窗 S(Q) 或 F(Q)。')
    tab=io.reciprocal_pairs(tab,kind)
    return dict(kind=kind,xy=tab.tolist())

def bank_source(info,x,y,cal,fraction=.1):
    return dict(kind='gppd',info=info,xy=np.column_stack([x,y]).tolist(),
                calibration=list(cal),fraction=fraction)

def reciprocal(src,lo,hi,*,rmax=None):
    """Prepare unwindowed F and retain the actual terminal Q for the model."""
    tab=np.asarray(src['xy'],float)
    if src['kind']=='gppd':
        import gppd
        return gppd.relative(*tab.T,src['info']['axis'],*src['calibration'],lo,hi,src['fraction'],rmax=rmax)
    import scatterio
    return scatterio.fq_interval(tab,src['kind'],lo,hi,rmax)

def transform(src,settings):
    import scatterio
    lo,hi=settings['qmin'],settings['qmax']
    fq=reciprocal(src,lo,hi,rmax=settings['rmax'])
    q,y=fq.T
    weighted=y*weights(q,settings.get('window','rectangle'),hi)
    xy,bounds=scatterio.fourier(np.c_[q,weighted],'fq',lo,hi,settings['rmin'],settings['rmax'])
    xy[:,0]=np.round(xy[:,0],12)
    return xy,bounds,np.c_[q,y,weighted]

def text(xy):
    fp=io.StringIO()
    np.savetxt(fp,xy,fmt='%.16g')
    return fp.getvalue()

def observation(g,folder=None):
    """Leave supplied G(r) unchanged. Recalculate once from source when it exists."""
    if not g.get('spectrum'):return g['gr']
    xy,_,fq=transform(g['spectrum'],g['settings'])
    if folder is not None:
        np.savetxt(folder/'window.csv',fq,header='Q,F_unwindowed,F_windowed',delimiter=',',comments='',fmt='%.15g')
    return text(xy)

def plot_key(g):
    s=g['settings']
    return (id(g),s['rmin'],s['rmax'],s['qmin'],s['qmax'],s.get('window','rectangle'))

def scope(g):
    if g.get('spectrum',{}).get('kind')=='gppd' or g.get('relative') or g.get('source_info',{}).get('dataset')=='relative':return '相对 G*'
    return 'G(r)'
