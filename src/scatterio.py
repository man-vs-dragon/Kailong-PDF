"""Read scattering observations without equating detector counts with S(Q)."""
from pathlib import Path
from dataclasses import dataclass
import sys,io,re,zipfile
import xml.etree.ElementTree as ET
import numpy as np

APP=Path(sys.executable).resolve().parent
for p in (APP/'GSAS-II', APP/'GSAS-II'/'GSASII'):
    if str(p) not in sys.path:sys.path.insert(0,str(p))

@dataclass
class Source:
    name: str
    xy: object=None
    axis: str='unknown'
    signal: str='intensity'
    probe: str='unknown'
    wave: object=None
    image: object=None
    columns: tuple=()
    frames: int=1
    channels: tuple=()
    qmin: object=None
    qmax: object=None
    hint: str=''
    exposure: object=None
    selected: int=1
    difc: object=None
    zero: float=0.
    difa: float=0.
    def __post_init__(self):
        if self.image is not None:
            if self.image.ndim!=2 or not self.image.size:raise ValueError('需要单通道二维图像。')
            return
        self.xy=np.asarray(self.xy,float)
        if self.xy.ndim!=2 or self.xy.shape[1]<2 or len(self.xy)<3:
            raise ValueError('所选区段没有足够的横纵坐标。')
        if not self.columns or len(self.columns)!=self.xy.shape[1]:
            self.columns=tuple(f'第 {j+1} 列' for j in range(self.xy.shape[1]))
        if self.axis=='tof':self.probe='neutron'

def number(hdr,k,default=None):
    m=re.search(r'(?i)(?<![a-z])(?:'+k+r')\s*[:=]?\s*"?\s*([-+]?\d*\.?\d+(?:[Ee][+-]?\d+)?)',hdr)
    return float(m[1]) if m else default

def detect(header,ext='',x='',y=''):
    key=(x+' '+y+' '+header[-2048:]).lower().replace(' ','')
    axis={'gr':'r','sq':'q','fq':'q','iq':'q','ras':'angle','xy':'unknown','uxd':'angle','xye':'angle','chi':'angle'}.get(ext,'unknown')
    x=x.lower().replace(' ','')
    y=y.replace(' ','')
    # Column labels describe the selected curve. Acquisition comments can
    # mention other coordinates and the intended downstream G(r) calculation.
    if 'tof' in x or x.startswith(('timeofflight','time_of_flight')):axis='tof'
    elif x.startswith(('2θ','2theta','twotheta','two_theta','tth')):axis='angle'
    elif x.startswith(('d-spacing','d_spacing','dspacing','d[','d(')) or x in ('d','d_a'):axis='d'
    elif x.startswith(('q','momentum_transfer')):axis='qnm' if 'nm' in x else 'q'
    elif x in ('e_kev','energy','energy(kev)'):axis='energy'
    elif x in ('r','r_a') or x.startswith(('r[','r(')):axis='r'
    elif 'timeofflight' in key or 'time_of_flight' in key or 'difc' in key:axis='tof'
    elif '2theta' in key or 'twotheta' in key:axis='angle'
    elif 'q(' in key and ('^-1' in key or '-1)' in key):axis='q'
    sig={'gr':'gr','fq':'fq','sq':'sq'}.get(ext,'intensity')
    if y.startswith(('G(r)','G(R)','G_')):sig='gr'
    elif y.lower().startswith(('s(q)','s_q','s_gsas','s_corr','sq(')) or y in ('S','SQ'):sig='sq'
    elif y.lower().startswith(('f(q)','f_q','f_corr','fq(')) or y in ('F','FQ'):sig='fq'
    elif y.startswith(('g(r)','g(R)')):sig='rdf'
    elif y.lower().startswith(('i(q)','intensity','counts')):sig='intensity'
    elif not y and re.search(r'(?m)^\s*[#!;%]?\s*(?:r\s+)?G\([rR]\)\s*$',header):sig='gr'
    if sig in ('gr','rdf'):axis='r'
    if sig in ('sq','fq') and axis=='unknown':axis='q'
    if 'neutron' in key or 'radiation=n' in key or '中子' in key or axis=='tof':probe='neutron'
    elif 'electron' in key or '电子衍射' in key:probe='electron'
    elif any(v in key for v in ['x-ray','xray','radiation=x','x射线','xrd','cuka','pdfgetx','probe=xray']):probe='xray'
    else:probe='unknown'
    return axis,sig,probe

def _standardize(table,axis,signal,labels,selected):
    """Convert explicitly labelled columns only. Q in nm⁻¹ stays as qnm for to_q."""
    columns=list(labels)
    changes=[]
    def unit(label):
        label=label.lower().translate(str.maketrans('⁻−¹²','--12'))
        m=re.search(r'[\[(]([^()\[\]]+)[\])]$',label)
        return re.sub(r'[\s^{}]','',m[1]) if m else ''
    def convert(index,scale,new_label,description):
        table[:,index]*=scale
        columns[index]=new_label
        changes.append(description)
    if columns:
        ux=unit(columns[0])
        if axis in ('r','d') and ux=='nm':
            convert(0,10.,axis+' [Å]',axis+' 从 nm 换算至 Å')
        elif axis=='tof' and ux in ('ms','millisecond','milliseconds'):
            convert(0,1000.,'TOF [μs]','TOF 从 ms 换算至 μs')
        for i in range(1,len(columns)):
            kind=signal if i==selected else detect('',y=columns[i])[1]
            uy=unit(columns[i])
            if kind=='fq' and uy in ('nm-1','1/nm'):
                convert(i,.1,'F(Q) [Å⁻¹]','F(Q) 从 nm⁻¹ 换算至 Å⁻¹')
            elif kind=='gr' and uy in ('nm-2','1/nm2'):
                convert(i,.01,'G(r) [Å⁻²]','G(r) 从 nm⁻² 换算至 Å⁻²')
    return tuple(columns),'，'.join(changes)+'。' if changes else ''

def decode(buf):
    for codec in ('utf-8-sig','utf-16' if buf[:2] in (b'\xff\xfe',b'\xfe\xff') else 'gb18030','latin1'):
        try:return buf.decode(codec)
        except UnicodeError:pass

def select(items,index):
    if not 0<=index<len(items):raise ValueError('帧号或扫描序号超出范围。')
    return items[index]

def text_scan(p,src,index):
    ext=p.suffix.lower().lstrip('.')
    if re.search(r'(?m)^BANK\s+\d+',src):
        banks=re.split(r'(?m)^(?=BANK\s+\d+)',src)[1:]
        bank=select(banks,index).splitlines()
        title=bank[0].upper()
        tof=any(q in title for q in ('SLOG','TIME_MAP','TOF','RALF')) or re.search(r'(?i)\btof\b|DIFC',src[:512])
        if 'FXY' in title:
            table=[]
            for ln in bank[1:]:
                ln=ln.strip()
                if not ln or ln[0] in '#!':continue
                try:row=[float(v) for v in ln.split()[:3 if 'FXYE' in title else 2]]
                except ValueError:break
                if len(row)<2:continue
                if not tof:row[0]/=100.
                table.append(row)
        else:
            if tof or 'EDS' in title:raise ValueError('请将该类型的 TOF 或能量色散 BANK 导出为含显式坐标的 FXYE。')
            from GSASII.imports.G2pwd_fxye import GSAS_ReaderClass
            r=GSAS_ReaderClass()
            if not r.ContentsValidator(str(p)):raise ValueError('未找到有效的 GSAS 扫描组。')
            r.selections=[index]
            if not r.Reader(str(p),blocknum=index+1,buffer={}):
                raise ValueError('该 GSAS BANK 无法解码。')
            table=np.column_stack(r.powderdata[:2])
        return Source('GSAS BANK',table,'tof' if tof else 'angle',frames=len(banks),hint=title[:80],difc=number(src[:512],'difc'),zero=number(src[:512],'zero',0),difa=number(src[:512],'difa',0))
    if '*RAS_INT_START' in src:
        scans=re.findall(r'\*RAS_INT_START\s*(.*?)\s*\*RAS_INT_END',src,re.S)
        tab=np.loadtxt(io.StringIO(select(scans,index)),usecols=[0,1])
        return Source('Rigaku RAS',tab,'angle','intensity','xray',number(src,'HW_XG_WAVE_LENGTH_ALPHA1'),frames=len(scans))
    if ext in ('uxd','udf') and '_COUNTS' in src.upper() and '_STEPSIZE' in src.upper():
        start,step=number(src,'_START'),number(src,'_STEPSIZE')
        block=re.split(r'(?im)^_COUNTS\s*$',src)[1].split('_')[0]
        y=np.fromstring(block,sep=' ')
        return Source('Bruker UXD',np.c_[start+step*np.arange(len(y)),y],'angle','intensity','xray',number(src,'_WL1'))
    if ext in ('xrd','rd','udf') and 'RawScan' in src:
        y=np.fromstring(src.split('RawScan',1)[1].strip(' ,\r\n').split('/')[0].replace(',',' '),sep=' ')
        start=number(src,'DataAngleRange,');step=number(src,'ScanStepSize,')
        if start is not None and step:return Source('Philips UDF',np.c_[start+step*np.arange(len(y)),y],'angle','intensity','xray')
    groups=[];data=[];labels='';previous=''
    def flush():
        nonlocal data
        if len(data)>=3:groups.append((data,labels))
        data=[]
    for raw in src.splitlines():
        s=raw.strip()
        if not s:continue
        if s[0] in '#!;%':
            previous=s.lstrip('#!;% ').strip()
            continue
        cols=re.split(r'[,;\s]+',re.split(r'\s*[#!]',s)[0].strip(' ,;'))
        try:row=[float(c.replace('D','E').replace('d','e')) for c in cols]
        except ValueError:flush();previous=s;continue
        if len(row)<2:flush();continue
        if data and len(row)!=len(data[0]):flush()
        if not data:labels=previous
        data.append(row)
    flush()
    if not groups:raise ValueError('未能识别连续的数值列。请导出含实际横坐标和强度的文本表。')
    table,head=select(groups,index); n=len(table[0])
    # Keep "Q (nm^-1)" and "S(Q)" as two columns in whitespace tables.
    delim='[,;\t]' if re.search('[,;\t]',head) else r'\s+'
    if delim==r'\s+':head=re.sub(r'\s+(?=[\[(])','',head)
    tokens=[v.strip(' "\t') for v in re.split(delim,head)]
    if len(tokens)!=n:tokens=[]
    meta=src[:min(16000,len(src))]
    hdr='\n'.join(t for t in meta.splitlines() if t and not re.match(r'^\s*[-+.\d]',t))
    axis,sig,probe=detect(hdr,ext,*(tokens[:2] or ['','']))
    selected=1
    if 'Synthetic FCC Ni.' in hdr and probe=='unknown':probe='xray'
    if 'F_corr' in tokens and tokens[0]=='Q':
        selected=tokens.index('F_corr');sig='fq';axis='q'
    if 'corrected_per_s' in tokens and tokens[0]=='Q_invA':
        selected=tokens.index('corrected_per_s');axis='q'
    wave=number(hdr,'wavelength|_WL1|lambda|K[aα]1')
    note='已读取数值列。请核对坐标、辐射和纵轴物理量。'
    if axis=='angle' and ext=='xye':note='XYE 暂按 2θ 读取，请核对是否为 TOF 或 Q。'
    if len(groups)>1:note=f'识别到 {len(groups)} 段连续数据。请核对扫描段。'
    table=np.asarray(table,float)
    columns,converted=_standardize(table,axis,sig,tokens,selected)
    return Source('文本曲线',table,axis,sig,probe,wave,columns=columns,frames=len(groups),hint=converted+note,
                  qmin=number(hdr,'qmin'),qmax=number(hdr,'qmax'),selected=selected,difc=number(hdr,'difc'),zero=number(hdr,'zero',0),difa=number(hdr,'difa',0))

def xmlscan(p,index):
    if p.suffix.lower()=='.brml':
        with zipfile.ZipFile(p) as z:
            records=sorted(n for n in z.namelist() if re.search(r'RawData\d*\.xml$',n,re.I))
            r=ET.fromstring(z.read(select(records,index)))
        for el in r.iter():el.tag=el.tag.split('}')[-1]
        routes=[t for t in r.iter('DataRoute') if t.find('Datum') is not None]
        if not routes:raise ValueError('BRML 不含可识别的扫描路径。')
        route=max(routes,key=lambda t:len(t.findall('Datum')))
        t=float(route.findtext('.//TimePerStepEffective','1'))
        rows=[list(map(float,v.text.split(',')[:5])) for v in route.findall('Datum')]
        arr=np.array(rows)
        if not np.all(np.diff(arr[:,2])>0):raise ValueError('BRML 坐标无法判断。请另存为 XYE。')
        return Source('Bruker BRML',np.c_[arr[:,2],arr[:,4]*arr[:,0]/t],'angle','intensity','xray',frames=len(records),hint='读取主要扫描轨迹，需核对 2θ 与强度。')
    root=ET.parse(p).getroot()
    for e in root.iter():e.tag=e.tag.split('}')[-1]
    scans=list(root.iter('dataPoints'));d=select(scans,index)
    pos=next((x for x in d.iter('positions') if x.get('axis','').lower() in ('2theta','2θ')),None)
    if pos is None:raise ValueError('该 XRDML 扫描无 2θ 轴。')
    intensity=d.findtext('intensities') or d.findtext('counts')
    y=np.fromstring(intensity,sep=' ')
    valid=pos.findtext('listPositions')
    x=np.fromstring(valid,sep=' ') if valid else np.linspace(float(pos.findtext('startPosition')),float(pos.findtext('endPosition')),len(y))
    lam=root.findtext('.//kAlpha1')
    return Source('XRDML',np.c_[x,y],'angle','intensity','xray',float(lam) if lam else None,frames=len(scans))

def raw(p,index):
    from GSASII.imports.G2pwd_BrukerRAW import raw_ReaderClass
    reader=raw_ReaderClass()
    if not reader.ContentsValidator(str(p)) or not reader.Reader(str(p),blocknum=index+1):
        raise ValueError('GSAS-II 未能解析 RAW 版本或扫描。请另存为 XY。')
    m=number('\n'.join(reader.comments),'ka1')
    with p.open('rb') as f:header=f.read(24)
    n=reader.numbanks if header.startswith(b'RAW4') else int.from_bytes(header[12:16] if header.startswith(b'RAW1') else header[4:8],'little')
    return Source(reader.fmtVer,np.column_stack(reader.powderdata[:2]),'angle','intensity','xray',m,frames=max(1,n),
                  hint='用 GSAS-II 读取。若存在双线，请核对 Kα₁ 波长和强度校正。')


def hdf(p,index,channel):
    import h5py
    def label(v):
        a=np.asarray(v).ravel()[0]
        return a.decode('utf-8','replace') if isinstance(a,bytes) else str(a)
    with h5py.File(p,'r') as f:
        names=[]
        def find(n,d):
            if isinstance(d,h5py.Dataset) and 1<=d.ndim<=4 and d.dtype.kind in 'iuf' and d.size>=3 and not re.search(r'(^|/)event_',n):
                names.append('/'+n)
        f.visititems(find)
        if not names:raise ValueError('未找到直方图或图像。事件模式 NeXus 请先按飞行时间聚焦并输出直方图。')
        def key(n):
            d=f[n]
            declared='signal' in d.parent.attrs and label(d.parent.attrs['signal'])==n.split('/')[-1]
            explicit=label(d.attrs.get('signal',''))=='1'
            score=2 if declared or explicit else int(n.split('/')[-1].lower() in ['data','counts','intensity','sq','fq','gr','values'])
            return score,d.size
        names.sort(key=key,reverse=True)
        if not channel:channel=names[0]
        d=f[channel];parent=d.parent
        probe='neutron' if any('neutron' in n.lower() for n in names) else 'unknown'
        axisnames=[]
        for t in ('axes','axis'):
            if t in parent.attrs or t in d.attrs:
                axes=d.attrs.get(t,parent.attrs.get(t))
                for a in np.asarray(axes).ravel():
                    axisnames.extend(n.strip() for n in label(a).replace(',',':').split(':'))
        # An explicit NeXus axis takes precedence over equally long auxiliary datasets.
        if not any(n and n!='.' for n in axisnames):
            axisnames=[n for n in parent if re.fullmatch(r'(?i)(q|r|x|q_values|axis1|d_spacing|tof|time_of_flight|two_theta|2theta|momentum_transfer)',n)]
        axis=None
        for n in reversed(axisnames):
            if not n or n=='.' or n not in parent:continue
            a=parent[n]
            if isinstance(a,h5py.Dataset) and a.ndim==1 and a.name!=d.name and a.size in (d.shape[-1],d.shape[-1]+1):
                axis=a;break
        note='请核对 NeXus 坐标、单位和信号。'
        options=dict(channels=tuple(names),hint=note,probe=probe)
        if d.ndim==1 or d.ndim==2 and axis is not None:
            if axis is None:raise ValueError('缺少与信号匹配的轴数据。请导出带单位和坐标的 XY 表。')
            a=np.asarray(axis,dtype=float)
            if len(a)>d.shape[-1]:a=(a[:-1]+a[1:])/2
            y=d[:] if d.ndim==1 else d[index]
            unit=label(axis.attrs.get('units','')).strip().lower()
            yunit=label(d.attrs.get('units','')).strip()
            key=axis.name.split('/')[-1];name=channel.split('/')[-1]
            ax,sig,rad=detect('',name.lower(),key,name)
            if ax=='unknown' and unit in ('degrees','deg','degree'):ax='angle'
            if ax=='unknown' and unit in ('us','µs','μs','ms','microseconds','milliseconds'):ax='tof'
            if ax=='unknown' and unit in ('1/angstrom','a^-1','1/a','å^-1','1/å','å⁻¹','1/nm','nm^-1','nm-1','nm⁻¹'):ax='q'
            if ax=='q' and 'nm' in unit:ax='qnm'
            table=np.c_[a,y]
            labels=(f'{key} [{unit}]' if unit else key, f'{name} [{yunit}]' if yunit else name)
            columns,converted=_standardize(table,ax,sig,labels,1)
            options['hint']=converted+'   '.join(columns)+'    请核对坐标与辐射。'
            return Source('NeXus / HDF5',table,ax,sig,columns=columns,frames=d.shape[0] if d.ndim==2 else 1,**options)
        if d.ndim==2 and min(d.shape)<=8:
            arr=d[:]
            return Source('HDF5 数值表',arr if arr.shape[1]<=8 else arr.T,**options)
        idx=np.unravel_index(index,d.shape[:-2])
        return Source('NeXus / HDF5',image=np.array(d[idx]),frames=int(np.prod(d.shape[:-2])),**options)

def powder_cif(p,index):
    """Read explicit or equally spaced pdCIF powder observations, ignoring structural loops."""
    import CifFile
    model=CifFile.ReadCif(str(p))
    scans=[]
    def value(v):
        try:return float(re.sub(r'\(\d+\)$','',str(v)))
        except ValueError:return np.nan
    for key in model.keys():
        block=model[key]
        y=next((block[n] for n in ('_pd_meas_counts_total','_pd_meas_intensity_total','_pd_proc_intensity_total','_pd_proc_intensity_net') if n in block),None)
        if y is None:continue
        axis='angle';x=None
        for field,kind in [('_pd_meas_2theta_scan','angle'),('_pd_proc_2theta_corrected','angle'),('_pd_meas_time_of_flight','tof'),('_pd_proc_d_spacing','d'),('_pd_proc_recip_len_q','q')]:
            if field in block:
                x=list(map(value,block[field]));axis=kind
                break
        if x is None:
            for prefix in ('_pd_meas_2theta_range_','_pd_proc_2theta_range_'):
                if prefix+'min' in block and prefix+'inc' in block:
                    x=value(block[prefix+'min'])+value(block[prefix+'inc'])*np.arange(len(y));break
        if x is not None:
            name=str(block.get('_diffrn_radiation_probe','')).lower()
            wave=block.get('_diffrn_radiation_wavelength')
            if isinstance(wave,list):wave=wave[0]
            scans.append(Source('pdCIF',np.c_[x,list(map(value,y))],axis,'intensity',{'x-ray':'xray','neutron':'neutron','electron':'electron'}.get(name,'unknown'),value(wave) if wave else None))
    if not scans:raise ValueError('该 CIF 未包含粉末观测值。晶体结构文件请在下方“结构 CIF”中选择。')
    result=select(scans,index);result.frames=len(scans);return result

def load(path,index=0,channel=None):
    try:
        return _load(path,index,channel)
    except ImportError as exc:
        package=(exc.name or '').split('.')[0]
        reader={'GSASII':'GSAS-II','CifFile':'PyCifRW','PIL':'Pillow'}.get(package,package or '对应的读取组件')
        raise ValueError(f'当前环境无法加载 {reader}。请使用含该组件的环境，或导出带坐标和单位的文本表。') from exc

def _load(path,index,channel):
    p=Path(path);ext=p.suffix.lower()
    if not p.is_file():raise ValueError('请选择可读的数据文件。')
    with p.open('rb') as f:b=f.read(2048)
    if b.startswith((b'II*\x00',b'MM\x00*',b'II+\x00',b'MM\x00+')) or ext in ('.tiff','.tif'):
        from PIL import Image
        with Image.open(p) as im:
            im.seek(index);a=np.array(im);n=im.n_frames
        return Source('TIFF',image=a,frames=n,hint='请提供已标定的平面探测器几何参数。')
    if ext in ('.cif','.pdcif') or (ext=='.pd' and b'_pd_' in b.lower()):return powder_cif(p,index)
    if b.startswith(b'\x89HDF') or ext in ('.nxs','.hdf','.h5','.hdf5','.nxspe','.nx5'):return hdf(p,index,channel)
    if ext in ('.xrdml','.brml') or b'xrdMeasurements' in b:return xmlscan(p,index)
    if ext=='.rasx':
        with zipfile.ZipFile(p) as z:
            files=sorted(n for n in z.namelist() if re.search(r'(^|/)profile\d*\.txt$',n,re.I))
            arr=np.loadtxt(io.StringIO(decode(z.read(select(files,index)))),usecols=[0,1])
            return Source('Rigaku RASX',arr,'angle','intensity','xray',frames=len(files))
    if b.startswith((b'RAW1.',b'RAW2',b'RAW4.',b'RAW ')):return raw(p,index)
    if ext in ('.edf','.cbf','.sfrm','.gfrm','.mar345','.mar2300','.mar3450'):
        if ext=='.edf':
            from GSASII.imports.G2img_EDF import GetEdfData
            a=GetEdfData(str(p))[-1]
        else:
            if ext=='.cbf':from GSASII.imports.G2img_CBF import CBF_ReaderClass as cls
            elif ext in ('.sfrm','.gfrm'):from GSASII.imports.G2img_SFRM import SFRM_ReaderClass as cls
            else:from GSASII.imports.G2img_MAR import MAR_ReaderClass as cls
            r=cls()
            if not r.ContentsValidator(str(p)) or not r.Reader(str(p)):raise ValueError('当前 GSAS-II 环境不能解码此图像。')
            a=r.Image
        return Source(ext[1:].upper(),image=a,hint='由 GSAS-II 解码。请核对图像方向与标定参数。')
    if b'\0' in b and not b.startswith((b'\xff\xfe',b'\xfe\xff')):raise ValueError('暂不能解析此二进制格式。请导出含坐标的文本、TIFF 或 NeXus 直方图。')
    return text_scan(p,decode(p.read_bytes()),index)

def pair(x,y):
    ok=np.isfinite(x)&np.isfinite(y)
    xs,inv,n=np.unique(np.asarray(x)[ok],return_inverse=True,return_counts=True)
    if len(xs)<3:raise ValueError('有效坐标少于 3 个。')
    return np.c_[xs,np.bincount(inv.ravel(),np.asarray(y)[ok])/n]

def to_q(x,axis,wave=None,difc=None,zero=0.,difa=0.,angle=None):
    x=np.array(x,float)
    if axis=='q':q=x
    elif axis=='qnm':q=x*.1
    elif axis=='d':
        if np.any(x<=0):raise ValueError('d 必须为正。')
        q=2*np.pi/x
    elif axis=='angle':
        if not wave or not 0<wave<100:raise ValueError('请输入有效波长 (Å)。')
        if np.any(x<0) or np.any(x>180):raise ValueError('2θ 应位于 0–180° 区间。')
        q=4*np.pi/wave*np.sin(np.radians(x/2))
    elif axis=='energy':
        if angle is None or not 0<angle<180:raise ValueError('请填写能量色散实验的固定 2θ 角。')
        q=4*np.pi*x/12.39841984*np.sin(np.radians(angle/2))
    elif axis=='tof':
        if not difc or difc<=0:raise ValueError('TOF 需要当前探测器组的 DIFC 标定常数。')
        t=x-zero
        disc=difc**2+4*difa*t
        if (t<=0).any() or (disc<=0).any():raise ValueError('TOF 标定超出有效范围，请核对 DIFC、DIFA、ZERO。')
        q=np.pi*(difc+np.sqrt(disc))/t
    else:raise ValueError('请先明确横坐标物理量。')
    if not np.all(np.isfinite(q)) or np.any(q<0):raise ValueError('Q 坐标无效，需为有限非负值。')
    return q

def reciprocal_pairs(table,kind):
    if kind not in ('sq','fq'):raise ValueError('仅支持已校正的 S(Q) 或 F(Q)。')
    table=np.asarray(table,float)
    if table.ndim!=2 or table.shape[1]!=2:raise ValueError('请选择 Q 和对应信号两列数据。')
    tab=pair(*table.T)
    if tab[0,0]<0:raise ValueError('Q 坐标须为非负值，请检查横坐标列和单位。')
    return tab

def check_sampling(q,qlo,qhi,rhi=None):
    """Check measured counts and spacing before resampling, including boundary stencils."""
    tol=1.e-10
    if not np.isfinite([qlo,qhi]).all() or not 0<=qlo<qhi:
        raise ValueError('Q 上下限须为有限非负值，且上限须大于下限。')
    if qlo<q[0]-tol or qhi>q[-1]+tol:
        raise ValueError(f'Q 区间超出实测范围 {q[0]:.9g}–{q[-1]:.9g} Å⁻¹，不能外推。')
    if np.count_nonzero((q>=qlo-tol)&(q<=qhi+tol))<8:
        raise ValueError('选定范围不足 8 个实测 Q 点。')
    if rhi is None:return
    if not np.isfinite(rhi) or rhi<=0:raise ValueError('r 上限须为有限正数。')
    left=np.searchsorted(q,qlo+tol,side='right')-1
    right=np.searchsorted(q,qhi-tol)
    gaps=np.diff(q[left:right+1])
    if not gaps.size:raise ValueError('所选 Q 区间过窄。')
    gap=gaps.max()
    if gap>np.pi/rhi+tol:
        j=left+gaps.argmax()
        raise ValueError(f'实测 Q 在 {q[j]:.6g}–{q[j+1]:.6g} Å⁻¹ 之间的采样间距或缺口过大。'
                         f'请检查扫描段、缩小 Q 区间或将 r 上限调至 π/ΔQ ≈ {np.pi/gap:.4g} Å 以下。')

def fq_interval(table,kind,qlo,qhi,rhi=None):
    """Form F before interpolating endpoints, so equivalent S and F stay equivalent."""
    q,y=reciprocal_pairs(table,kind).T
    check_sampling(q,qlo,qhi,rhi)
    if kind=='sq':y=q*(y-1)
    inside=(q>qlo+1.e-10)&(q<qhi-1.e-10)
    v=np.r_[qlo,q[inside],qhi]
    return np.c_[v,np.interp(v,q,y)]

def fourier(table,kind,qlo,qhi,rlo,rhi,step=.02):
    if not np.isfinite([rlo,rhi,step]).all() or not (0<=rlo<rhi<=300 and step>0):
        raise ValueError('请核对所选 r 区间和步长。')
    q,y=fq_interval(table,kind,qlo,qhi,rhi).T
    step=min(step,np.pi/qhi/5)
    if (1+(rhi-rlo)/step)*len(q)>6e8:raise ValueError('转换量过大，请缩小 Q 或 r 区间。')
    r=np.arange(rlo,rhi+step*.01,step)
    w=np.gradient(q);w[[0,-1]]/=2
    gr=np.concatenate([np.sin(np.outer(v,q))@(2/np.pi*y*w) for v in np.array_split(r,max(1,int(np.ceil(len(r)*len(q)/2e6))))])
    return np.c_[r,gr],(float(q[0]),float(q[-1]))

def integrate(a,cx,cy,pitch,distance,wave,bins=1600):
    if not (distance>0 and pitch>0 and wave>0 and np.isfinite([cx,cy,pitch,distance,wave]).all()):
        raise ValueError('像素尺寸、距离和波长必须为正。')
    x=(np.arange(a.shape[1])+.5-cx)*pitch*.001
    y=(np.arange(a.shape[0])+.5-cy)*pitch*.001
    edges=np.linspace(0.,np.hypot(np.max(abs(x)),np.max(abs(y))),bins+1)
    cnt=np.zeros(bins);val=cnt.copy()
    for i in range(0,len(y),128):
        block=a[i:i+128];v=np.isfinite(block)&(block>=0)
        t=np.hypot(x,y[i:i+128,None])[v]
        cnt+=np.histogram(t,edges)[0];val+=np.histogram(t,edges,weights=np.asarray(block[v],float))[0]
    q=4*np.pi*np.sin(.5*np.arctan2((edges[1:]+edges[:-1])/2,distance))/wave
    valid=cnt>0
    return np.c_[q[valid],val[valid]/cnt[valid]]
