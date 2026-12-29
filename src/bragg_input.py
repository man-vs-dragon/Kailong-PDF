"""Import the measured Bragg series, retaining channel centres and errors."""
import hashlib
from pathlib import Path
import numpy as np

import gppd
import scatterio


def _source(name,x,y,sd,axis,calibration,profile,**meta):
    if axis not in ('q','d','tof'):
        raise ValueError('衍射横坐标需为 d、Q 或 TOF。')
    if axis=='tof':
        if calibration is None or len(calibration)!=3:
            raise ValueError('TOF 转 d 需要 DIFC、DIFA 和 ZERO。')
        a,b,z=gppd._constants(*calibration)
        q=scatterio.to_q(x,'tof',difc=a,difa=b,zero=z)
        meta['calibration']=[a,b,z]
    else:
        q=scatterio.to_q(x,axis)
    if np.any(q<=0):
        raise ValueError('Bragg 数据的 d 与 Q 必须为正。')
    d=2*np.pi/q if axis!='d' else np.asarray(x,float)
    arr=np.column_stack([d,y] if sd is None else [d,y,sd])
    if np.all(np.diff(d)<0):arr=arr[::-1]
    result=dict(name=name,profile=profile or ('tof' if axis=='tof' else 'd'),
                axis=axis,data=arr.tolist(),**meta)
    arrays(result)
    return result


def from_group(g):
    if g.get('bragg'):
        from copy import deepcopy
        return deepcopy(g['bragg'])
    s=g.get('spectrum',{})
    if s.get('kind')!='gppd':return None
    info=s['info']
    x,y=np.asarray(s['xy'],float).T
    return _source(info.get('name','GPPD Bank 2'),x,y,s.get('sd'),info['axis'],
                   s.get('calibration'),'tof',run=info.get('run'),bank=info.get('bank'),
                   sha256=info.get('sha256'),origin='shared')


def read(path,axis='d',calibration=None,profile=None):
    path=Path(path)
    meta=dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),origin='file')
    if gppd.identify(path):
        info,x,y,sd=gppd.read(path)
        axis=info['axis']
        profile=profile or 'tof'
        meta.update(run=info['run'],bank=info['bank'],route=info['route'])
    else:
        if path.name.lower().startswith('gppd_'):
            raise ValueError('请核对 GPPD 文件名、测次与文件头。')
        try:
            raw=path.read_text(encoding='utf-8-sig')
            lines=[line.partition('#')[0].replace(',',' ').strip() for line in raw.splitlines()]
            arr=np.loadtxt([s for s in lines if s],ndmin=2)
        except (UnicodeError,ValueError) as exc:
            raise ValueError('请导入 UTF-8 的横坐标、强度及可选标准差两列或三列文本。表头行以 # 开头。') from exc
        if arr.shape[1] not in (2,3):
            raise ValueError('Bragg 数据需要两列或三列。')
        x,y=arr[:,:2].T
        sd=arr[:,2] if arr.shape[1]==3 else None
    return _source(path.name,x,y,sd,axis,calibration,profile,**meta)


def arrays(source):
    if not isinstance(source,dict) or source.get('profile') not in ('d','tof') or not source.get('name'):
        raise ValueError('未能识别 Bragg 数据名称或强度类型。')
    table=np.asarray(source.get('data'),float)
    if table.ndim!=2 or table.shape[1] not in (2,3) or len(table)<25 or not np.isfinite(table).all():
        raise ValueError('需要至少 25 行有限 Bragg 数值。')
    d,y=table[:,:2].T
    if d[0]<=0 or np.any(np.diff(d)<=0):
        raise ValueError('Bragg 的 d 须为正且严格递增，检查横坐标单位和重复点。')
    sd=table[:,2] if table.shape[1]==3 else None
    if sd is not None and np.any(sd<=0):
        raise ValueError('标准差须大于零。若没有可信误差，请提供等权双列数据。')
    return d,y,sd


def limits(source):
    if source is None:return .8,3.98
    d,_,_=arrays(source)
    lo=max(.8,float(d[0]))
    hi=min(3.98,float(d[-1]))
    if np.count_nonzero((d>=lo)&(d<=hi))<25:return float(d[0]),float(d[-1])
    return lo,hi
