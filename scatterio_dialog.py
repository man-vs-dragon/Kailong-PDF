"""Native, preview-first reader for scattering data and calibrated total scattering."""
from tempfile import TemporaryDirectory
from widgets import *
import scatterio as io
import gppd,qwindows,re,hashlib
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg

AXES={'unknown':'请选择横坐标','angle':'2θ (°)','q':'Q (Å⁻¹)','qnm':'Q (nm⁻¹)','r':'r (Å)','d':'d (Å)','tof':'TOF (μs)','energy':'能量 (keV)'}
SIG={'intensity':'强度 / 计数','sq':'S(Q)','fq':'F(Q)','gr':'G(r)','rdf':'g(r) 仅查看'}
PROBES={'unknown':'待确认','xray':'X 射线 / 同步辐射','neutron':'中子','electron':'电子衍射'}
PARAM={'wave':'波长 (Å)','angle':'固定 2θ (°)','difc':'DIFC (μs/Å)','difa':'DIFA (μs/Å²)','zero':'ZERO (μs)',
       'cx':'中心 x (px)','cy':'中心 y (px)','pitch':'像素 (μm)','distance':'距离 (mm)',
       'qmin':'Q 下限 (Å⁻¹)','qmax':'Q 上限 (Å⁻¹)','rmin':'r 下限 (Å)','rmax':'r 上限 (Å)'}
FILTER=('常见散射数据|*.gr;*.fq;*.sq;*.iq;*.xy;*.xye;*.csv;*.txt;*.dat;*.chi;*.raw;*.brml;*.xrdml;*.ras;*.rasx;*.uxd;*.udf;*.pdcif;*.cif;*.gsa;*.gss;*.fxye;*.nxs;*.nx5;*.h5;*.hdf5;*.tif;*.tiff;*.000?;*.edf;*.cbf;*.sfrm;*.mar*|所有文件|*.*')

FILTER=FILTER.replace('*.gsa;', '*.gsa;*.histogramIgor;')
def open_data(owner,files=(),model=None):
    if isinstance(files,(str,Path)):files=[files]
    with ScatterDialog(owner,files) as dlg:
        if model is not None:dlg.set_ase(model)
        if dlg.ShowModal()==wx.ID_OK:owner.add(dlg.group)

class DropFiles(wx.FileDropTarget):
    def __init__(self,dlg):super().__init__();self.dlg=dlg
    def OnDropFiles(self,x,y,files):
        wx.CallAfter(self.dlg.open_files,files)
        return True

class ScatterDialog(wx.Dialog):
    def __init__(self,w,files=()):
        super().__init__(w,title='kailong    多源数据导入',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER)
        self.SetBackgroundColour(WHITE);self.SetFont(font())
        self.source=None;self.path=None;self.result=None;self.busy=True;self.fields={};self.controls={}
        self.bank=None;self.spectrum=None;self.relative=False
        stack=bx();self.SetSizer(stack)
        banner=panel(self,NAVY);r=bx(True);banner.SetSizer(r)
        mid(r,text(banner,'多源数据导入',13,True,WHITE),15)
        self.filename=text(banner,'请选择散射数据，或拖入数据文件和结构 CIF。',9,False,'#E4F5F7',wx.ST_ELLIPSIZE_MIDDLE)
        self.filename.SetMinSize((70,-1));mid(r,self.filename,8,1)
        mid(r,Btn(banner,'选择文件',self.browse,'open','header',h=36),12)
        banner.SetMinSize((-1,dip(self,56)));put(stack,banner)
        body=bx(True);stack.Add(body,1,wx.EXPAND)
        side=self.side=wx.ScrolledWindow(self,style=wx.BORDER_NONE|wx.VSCROLL)
        side.SetBackgroundColour(NAV_BG);side.SetScrollRate(0,12)
        side.SetMinSize((dip(self,330),1));body.Add(side,0,wx.EXPAND)
        inner=bx();side.SetSizer(inner);self.form=bx();inner.Add(self.form,0,wx.EXPAND|wx.ALL,dip(self,13))
        self.header('坐标与信号')
        self.choice('channel','数据路径',[])
        self.frame=wx.SpinCtrl(side,min=1,max=1,initial=1,size=dip(side,(95,28)),style=wx.SP_ARROW_KEYS|wx.TE_PROCESS_ENTER)
        self.frame.Bind(wx.EVT_SPINCTRL,self.frame_change)
        self.frame.Bind(wx.EVT_TEXT_ENTER,self.frame_change)
        self.field('frame','帧 / 扫描段',self.frame)
        self.choice('probe','辐射类型',PROBES)
        self.choice('xcol','横坐标列',[])
        self.choice('ycol','纵坐标列',[])
        self.choice('axis','横坐标',AXES)
        self.choice('signal','纵轴信号',SIG)
        self.choice('bankmode','GPPD 处理',['查看 I(Q)','相对 G*（同批对照）'])
        self.prm=Btn(side,'读取 Bank 2 标定 PRM',self.pick_prm,'open','edge',h=29,sz=9)
        self.form.Add(self.prm,0,wx.EXPAND|wx.BOTTOM,dip(self,5))
        for k in ('wave','angle','difc','difa','zero','cx','cy','pitch','distance'):
            self.number(k)
        self.confirm=cb(side,'已确认所选列为校正后的总散射信号',False,self.invalidate)
        self.form.Add(self.confirm,0,wx.EXPAND|wx.TOP,dip(self,9))
        self.section=self.header('转换与拟合范围')
        self.choice('window','Q 窗函数',qwindows.LABELS)
        self.choice('norm','高 Q 归一',['末端 10%','末端 20%'])
        for k in ('qmin','qmax','rmin','rmax'):self.number(k)
        self.cif_label=self.header('结构 CIF')
        self.cif=wx.FilePickerCtrl(side,wildcard='结构文件|*.cif',style=wx.FLP_USE_TEXTCTRL|wx.FLP_OPEN|wx.FLP_FILE_MUST_EXIST)
        self.cif.SetMinSize((dip(self,196),-1))
        if self.cif.GetPickerCtrl():self.cif.GetPickerCtrl().SetLabel('浏览…')
        put(self.form,self.cif);self.ase=None
        self.ase_name=text(side,'',9,True,ACC,wx.ST_ELLIPSIZE_END)
        self.ase_name.SetMinSize((1,-1));put(self.form,self.ase_name)
        row=bx(True);put(self.form,row)
        self.ase_btn=Btn(side,'ASE 建模',self.build_ase,'cube','edge',h=29,sz=9)
        self.file_btn=Btn(side,'改用文件',lambda:self.set_ase(None),'open','link',h=29,sz=9)
        mid(row,self.ase_btn);mid(row,self.file_btn,5);pad(self.form,self,10)
        divider=panel(self,LINE);divider.SetMinSize((1,-1));body.Add(divider,0,wx.EXPAND)
        center=panel(self);v=bx();center.SetSizer(v);body.Add(center,1,wx.EXPAND)
        self.title=text(center,'导入预览',12,True,INK,wx.ST_ELLIPSIZE_END)
        self.title.SetMinSize((90,-1))
        self.subtitle=text(center,'',9,False,DIM,wx.ST_ELLIPSIZE_END);self.subtitle.SetMinSize((90,-1))
        v.Add(self.title,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.TOP,dip(self,16))
        v.Add(self.subtitle,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,16));pad(v,self,6)
        self.fig=Figure(figsize=(5,3),dpi=96);self.canvas=FigureCanvasWxAgg(center,-1,self.fig)
        self.canvas.SetMinSize((1,1));put(v,self.canvas,proportion=1)
        self.note=wx.TextCtrl(center,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE)
        self.note.SetFont(font(10));self.note.SetBackgroundColour('#EFF7F6')
        self.note.SetMinSize((1,dip(self,75)));v.Add(self.note,0,wx.EXPAND|wx.ALL,dip(self,13))
        put(stack,line(self))
        footer=bx(True);pad(footer,self,9)
        self.undo=Btn(self,'原始数据',self.original,'undo','link','返回原图或原始曲线')
        self.convert=Btn(self,'转换预览',self.transform,'wave','edge','检查坐标并预览转换结果',h=35)
        self.export=Btn(self,'导出曲线',self.save,'export','edge','导出当前显示的曲线',h=35)
        self.join=Btn(self,'加入工程',self.accept,'add','main','使用 G(r) 和单相结构加入工程',h=35)
        for b in (self.undo,self.convert,self.export):mid(footer,b,4)
        footer.AddStretchSpacer()
        mid(footer,wx.Button(self,wx.ID_CANCEL,'取消'),6);mid(footer,self.join,5);pad(footer,self,10)
        stack.Add(footer,0,wx.EXPAND|wx.TOP|wx.BOTTOM,dip(self,10))
        area=wx.Display(0).GetClientArea()
        self.SetSize(min(area.width-15,dip(self,970)),min(area.height-15,dip(self,694)))
        self.SetMinSize((min(area.width-15,dip(self,752)),min(area.height-15,dip(self,465))))
        self.SetDropTarget(DropFiles(self));self.CentreOnParent();self.busy=False
        self.refresh();self.empty()
        if files:self.open_files(files)

    def set_ase(self,model):
        self.ase=model
        name=model['formula'] if model else ''
        self.ase_name.SetLabel(name);self.ase_name.SetToolTip(name);self.refresh()
    def build_ase(self):
        from ase_dialog import ModelDialog
        seed=self.ase if self.ase and 'mode' in self.ase['spec'] else None
        with ModelDialog(self,importing=True,initial=seed) as dlg:
            if dlg.ShowModal()==wx.ID_OK:self.set_ase(dlg.record)
    def header(self,label):
        t=text(self.side,label,11,True)
        self.form.Add(t,0,wx.BOTTOM|wx.TOP,dip(self,7))
        return t
    def field(self,key,label,w):
        row=bx(True);self.controls[key]=w;self.fields[key]=row
        w.SetFont(font(9));w.SetName(label)
        cap=text(self.side,label,9,False,DIM);cap.SetMinSize((dip(self,96),-1))
        mid(row,cap);mid(row,w,0,1)
        self.form.Add(row,0,wx.EXPAND|wx.BOTTOM,dip(self,6))
    def choice(self,k,label,values):
        values=list(values.values()) if isinstance(values,dict) else values
        c=wx.Choice(self.side,choices=values,size=dip(self,(145,28)))
        if values:c.SetSelection(0)
        c.Bind(wx.EVT_CHOICE,lambda e:self.change(k))
        self.field(k,label,c)
    def number(self,k):
        c=wx.TextCtrl(self.side,size=dip(self.side,(122,27)))
        def changed(event):
            if self.bank and k in ('difc','difa','zero'):
                self.bank.pop('prm',None)
            self.invalidate()
        c.Bind(wx.EVT_TEXT,changed);self.field(k,PARAM[k],c)
    def idx(self,k):return self.controls[k].Selection
    def val(self,k):
        try:v=float(self.controls[k].Value)
        except ValueError:v=np.nan
        if not np.isfinite(v):
            self.controls[k].SetFocus();raise ValueError('请填写'+PARAM[k]+'。')
        return v
    @property
    def axis(self):return tuple(AXES)[self.idx('axis')]
    @property
    def signal(self):return tuple(SIG)[self.idx('signal')]
    @property
    def probe(self):return tuple(PROBES)[self.idx('probe')]
    def status(self,msg,error=False):
        self.note.SetForegroundColour(WARM if error else INK);self.note.ChangeValue(msg)
    def empty(self):
        self.fig.clear();a=self.fig.add_subplot(111);a.axis('off')
        for i,lab in enumerate(['G(r)    S(Q)    F(Q)','XRD    XRDML    RAW    GSAS BANK','TIFF    NeXus    HDF5    MARCCD']):
            a.text(.5,.68-i*.2,lab,fontsize=11,color=ACC if not i else DIM,ha='center',va='center')
        self.canvas.draw_idle()
        self.status('先选择文件，再核对横坐标与信号类型。原始计数可转换坐标和导出。加入单相精修工程时需要已约化的 G(r) 及对应 CIF。')
    def refresh(self):
        src=self.source;have=src is not None
        im=have and src.image is not None
        axis=self.axis
        fields={'probe'} if have else set()
        if have and src.frames>1:fields.add('frame')
        if have and src.channels:fields.add('channel')
        if im:
            fields.update(('wave','cx','cy','pitch','distance'))
            gr=False
        elif self.bank:
            fields={'bankmode'}
            if axis=='tof':fields.update(('difc','difa','zero'))
            gr=self.idx('bankmode')==1
            if gr:fields.add('norm')
        else:
            if have:
                fields.update(['axis','signal'])
                if len(src.columns)>2:fields.update(['xcol','ycol'])
                if axis=='angle':fields.add('wave')
                if axis=='energy':fields.add('angle')
                if axis=='tof':fields.update(['difc','difa','zero'])
            gr=have and self.signal in ('sq','fq','gr')
        self.confirm.Show(bool(have and not im and gr and (src.signal!=self.signal or self.idx('xcol')!=0 or self.idx('ycol')!=src.selected)))
        self.prm.Show(bool(self.bank and axis=='tof'))
        if gr:fields.update(('window','qmin','qmax','rmin','rmax'))
        for k,row in self.fields.items():row.ShowItems(k in fields)
        model=self.ase is not None
        self.section.Show(gr);self.cif_label.Show(gr or model);self.cif.Show(gr and not model)
        self.ase_btn.Show(gr or model);self.ase_name.Show(model);self.file_btn.Show(model)
        self.side.Layout();self.side.FitInside();self.Layout()
        self.undo.Enable(have);self.convert.Enable(have)
        self.join.Enable(bool(gr));self.export.Enable(self.result is not None)
    def invalidate(self):
        if self.busy:return
        self.result=None;self.export.Enable(False)
        self.status('参数已修改。请点击“转换预览”更新图谱。')
    def browse(self):
        with wx.FileDialog(self,'选择散射数据',wildcard=FILTER,style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as dlg:
            if dlg.ShowModal()==wx.ID_OK:self.read(dlg.GetPath())
    def open_files(self,paths):
        data=[]
        if len(paths)==1 and str(paths[0]).lower().endswith('.cif'):
            with Path(paths[0]).open('rb') as file:
                if b'_pd_' in file.read(65536).lower():return self.read(paths[0])
        for p in paths:
            if str(p).lower().endswith('.cif'):self.set_ase(None);self.cif.SetPath(str(p))
            else:data.append(Path(p))
        if len(data)>1:return self.status('每次导入一组扫描，可同时拖入一个对应 CIF。',True)
        if data:self.read(data[0])
    def frame_change(self,e):
        if not self.busy:
            self.read(self.path,self.frame.Value-1,self.controls['channel'].GetStringSelection() or None)
    def pick_prm(self):
        with wx.FileDialog(self,'选择 GPPD 仪器参数',wildcard='GSAS 参数|*.prm;*.iparm|所有文件|*.*',style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal()==wx.ID_OK:self.apply_prm(Path(d.GetPath()))
    def apply_prm(self,path):
        try:
            constants=gppd.calibration(path)
            for key,val in zip(('difc','difa','zero'),constants):self.controls[key].ChangeValue(str(val))
            self.bank.pop('prm',None)
            self.invalidate();self.bank_limits()
            self.bank['prm']=Path(path).name
            self.status('已读取 Bank 2 标定。核对 Q 范围后点击“转换预览”。')
        except Exception as exc:self.status(str(exc),True)
    def bank_limits(self,only_missing=False):
        x=self.source.xy[:,0]
        cfg={k:self.val(k) for k in ('difc','difa','zero')} if self.axis=='tof' else {}
        q=io.to_q(x,self.axis,**cfg)
        for k,v in [('qmin',q.min()),('qmax',q.max())]:
            if not only_missing or not self.controls[k].Value.strip():
                self.controls[k].ChangeValue(str(float(v)))
    @property
    def window(self):return list(qwindows.LABELS)[self.idx('window')]
    def read(self,path,index=0,channel=None):
        self.busy=True;self.bank=None;self.spectrum=None;self.relative=False
        try:
            with wx.BusyCursor():
                if gppd.identify(path):
                    self.bank,x,y,sd=gppd.read(path)
                    self.bank['sha256']=hashlib.sha256(Path(path).read_bytes()).hexdigest()
                    run=self.bank['run'];axis=self.bank['axis']
                    s=io.Source(f'GPPD Bank 2    RUN{run}',np.c_[x,y,sd],axis=axis,probe='neutron',
                         columns=(axis,'Intensity','Error'),hint=self.bank['label'],difa=None,zero=None)
                else:s=io.load(path,index,channel)
            self.source=s;self.path=Path(path)
            self.filename.SetLabel(self.path.name);self.filename.SetToolTip(str(self.path))
            self.frame.SetRange(1,s.frames);self.frame.SetValue(index+1)
            ctrl=self.controls
            for key in ('bankmode','window','norm'):ctrl[key].SetSelection(0)
            if s.signal=='gr':
                with Path(path).open('rb') as f:head=f.read(2048).decode('utf-8',errors='ignore')
                mark=re.search(r'\bwindow=(rectangle|cosine|lorch)\b',head)
                self.relative=bool(re.search(r'\brelative=1\b',head))
                if mark:ctrl['window'].SetSelection(list(qwindows.LABELS).index(mark[1]))
            ctrl['channel'].SetItems(list(s.channels))
            if s.channels:ctrl['channel'].SetStringSelection(channel or s.channels[0])
            for k,i in [('xcol',0),('ycol',s.selected)]:
                ctrl[k].SetItems(list(s.columns))
                if s.columns:ctrl[k].SetSelection(i)
            for key,opts,val in [('probe',PROBES,s.probe),('signal',SIG,s.signal),('axis',AXES,s.axis)]:
                ctrl[key].SetSelection(list(opts).index(val))
            self.confirm.SetValue(False)
            for k in PARAM:
                value=getattr(s,k,None)
                if k=='rmin':value=1.5
                if k=='rmax':value=16
                ctrl[k].ChangeValue('' if value is None else str(value))
            if self.bank:
                ctrl['rmax'].ChangeValue('15')
                if s.axis=='d' or s.difc is not None:
                    self.bank_limits()
            self.side.Scroll(0,0)
            self.original()
            # Keep a readable curve available for column correction on range errors.
            try:self.auto_limits()
            except ValueError as error:self.status(str(error),True)
        except Exception as ex:
            self.source=None;self.path=None;self.result=None;self.bank=None
            self.title.SetLabel('读取失败');self.subtitle.SetLabel('');self.filename.SetLabel(str(Path(path).name))
            self.refresh();self.empty();self.status(str(ex) or '无法读取所选数据。',True)
        finally:self.busy=False

    def auto_limits(self):
        if self.source.xy is None or self.signal not in ('sq','fq'):return
        if self.axis not in ('q','qnm','d'):return
        x,y=self.input_pair().T
        q=io.to_q(io.pair(x,y)[:,0],self.axis)
        for k,v in [('qmin',q.min()),('qmax',q.max())]:
            self.controls[k].ChangeValue(f'{v:.12g}')
    def change(self,k):
        if self.busy:return
        if k=='channel':return self.read(self.path,0,self.controls[k].GetStringSelection())
        self.invalidate()
        if k in ('ycol','signal','axis','xcol'):self.confirm.SetValue(False)
        if k=='xcol' and self.source.columns:
            axis=io.detect('',x=self.source.columns[self.idx(k)])[0]
            if axis!='unknown':self.controls['axis'].SetSelection(list(AXES).index(axis))
        if k=='ycol' and self.source.columns:
            a,b,c=io.detect('','',self.source.columns[self.idx('xcol')],self.source.columns[self.idx('ycol')])
            self.controls['signal'].SetSelection(list(SIG).index(b))
        if k=='signal' and self.signal in ('gr','rdf'):
            self.controls['axis'].SetSelection(list(AXES).index('r'))
        if k=='signal' and self.signal in ('sq','fq') and self.axis in ('unknown','r'):
            self.controls['axis'].SetSelection(list(AXES).index('q'))
        try:
            self.original()
            if k in ('axis','xcol','ycol','signal'):self.auto_limits()
        except Exception as exc:self.status(str(exc),True)
    def input_pair(self):
        a,b=self.idx('xcol'),self.idx('ycol')
        if a==b:raise ValueError('横坐标和信号不能使用相同的列。')
        return self.source.xy[:,[a,b]]
    def draw(self,data=None,label='',kind='',image=None,limits=None):
        self.fig.clear();ax=self.fig.add_subplot(111)
        self.fig.subplots_adjust(left=.17,bottom=.195,top=.95,right=.95)
        if image is not None:
            z=np.asarray(image[::max(1,image.shape[0]//600),::max(1,image.shape[1]//600)],float)
            scaled=np.log1p(z.clip(min=0));lo,hi=np.nanpercentile(scaled,[1,99.8])
            ax.imshow(scaled,origin='upper',vmin=lo,vmax=max(hi,lo+.01),cmap='cividis',
                      extent=[0,image.shape[1],image.shape[0],0])
            ax.set_xlabel('x (px)');ax.set_ylabel('y (px)');self.result=None
        else:
            data=np.asarray(data,float)
            ax.plot(data[:,0],data[:,1],color=ACC,lw=1.1);ax.grid(axis='y',color=LINE,lw=.55)
            ax.set_xlabel({'angle':'2θ (°)','q':'Q (Å$^{-1}$)','qnm':'Q (nm$^{-1}$)','r':'r (Å)','d':'d (Å)','tof':'TOF (μs)','energy':'Energy (keV)'}.get(label,'x'))
            ax.set_ylabel(SIG.get(kind,kind) if kind!='intensity' else 'Intensity (a.u.)')
            if kind=='gr' and (self.bank or self.relative):ax.set_ylabel('G*(r) (relative)')
            self.result=(data,label,kind,limits)
        ax.tick_params(labelsize=8);self.canvas.draw_idle();self.export.Enable(self.result is not None)
    def original(self):
        s=self.source
        self.result=None;self.refresh()
        if not s:return
        self.title.SetLabel(s.name+'   /   原始数据')
        info=s.hint;self.subtitle.SetToolTip(info)
        if s.image is not None:
            self.subtitle.SetLabel(f'{s.image.shape[1]} × {s.image.shape[0]} px    {info}')
            self.draw(image=s.image)
            note='输入平面探测器中心坐标、像素尺寸、距离和波长后，可积分预览 I(Q)。原点在左上角，未校正倾斜、偏振和背景。'
        else:
            m=self.input_pair();self.draw(m,self.axis,self.signal)
            self.subtitle.SetLabel(f'{len(m)} 点    {np.nanmin(m[:,0]):.6g} – {np.nanmax(m[:,0]):.6g}    {info}')
            if self.signal=='intensity':note='强度数据尚未归一化为 S(Q)。可转换坐标并导出 I(Q)。请勿直接将原始计数指定为 S(Q)。'
            elif self.signal=='rdf':note='归一化 g(r) 与约化 G(r) 不同。请先按实际原子数密度转换。'
            else:note='核对辐射类型、信号列和 Q 范围。点击“转换预览”查看 G(r)。如需精修，请选择结构 CIF。'
            if self.axis=='qnm':
                note+=' Q 范围按 Å⁻¹ 填写。'
                if self.signal=='fq':note+=' 请确认当前 F(Q) 数值单位为 Å⁻¹。'
        if self.bank:
            note='同一测次的 GSA、DAT、Igor 不应叠加。'
            if self.axis=='tof':note+=('已填标定，请核对。' if self.bank.get('prm') else '请载入 PRM 或填写 TOF 标定。')
            note+='选择“相对 G*”可作同批比较，缺少完整校正时不能求绝对配位数。'
        elif self.signal=='gr' and s.image is None:
            note='请指定输入 G(r) 已使用的 Q 范围和窗函数。软件仅匹配理论模型，保留观测值。'
        self.status(note);self.Layout()
    def convert_data(self):
        s=self.source;self.spectrum=None
        if self.bank and self.idx('bankmode'):
            cal=[self.val(k) for k in ('difc','difa','zero')] if self.axis=='tof' else [None]*3
            self.bank_limits(only_missing=True)
            self.spectrum=qwindows.bank_source(self.bank,*self.input_pair().T,cal,(.1,.2)[self.idx('norm')])
            if (self.idx('xcol'),self.idx('ycol'))==(0,1):
                self.spectrum['sd']=s.xy[:,2].tolist()
        elif s.image is not None:
            return io.integrate(s.image,*[self.val(k) for k in ('cx','cy','pitch','distance','wave')]),'q','intensity',None
        else:
            kind=self.signal
            if self.confirm.IsShown() and not self.confirm.Value:raise ValueError('请先确认所选列确为已校正的对应总散射信号。')
            x,y=io.pair(*self.input_pair().T).T
            if kind=='rdf':raise ValueError('g(r) 仅支持预览和导出。')
            if kind=='gr':
                if self.axis!='r':raise ValueError('G(r) 横坐标需为 r (Å)。')
                qlo,qhi,rlo,rhi=[self.val(k) for k in ('qmin','qmax','rmin','rmax')]
                if not (0<=qlo<qhi and 0<=rlo<rhi):raise ValueError('上限必须大于下限。')
                both=np.c_[x,y];take=(x>=rlo)&(x<=rhi)
                if take.sum()<3:raise ValueError('所选区间内缺少有效点。')
                return both,'r','gr',(qlo,qhi)
            keys={'angle':['wave'],'tof':['difc','difa','zero'],'energy':['angle']}.get(self.axis,[])
            q=io.to_q(x,self.axis,**{k:self.val(k) for k in keys})
            tab=io.pair(q,y)
            if kind=='intensity':return tab,'q','intensity',None
        if self.spectrum is None:self.spectrum=qwindows.source(tab,kind)
        conf={k:self.val(k) for k in ('qmin','qmax','rmin','rmax')}
        conf['window']=self.window
        gr,limits,_=qwindows.transform(self.spectrum,conf)
        return gr,'r','gr',limits
    def transform(self):
        try:
            with wx.BusyCursor():data,x,y,limits=self.convert_data()
            self.draw(data,x,y,limits=limits)
            self.title.SetLabel('约化 G(r)' if limits else '积分强度 I(Q)' if self.source.image is not None else '强度 I(Q)')
            self.subtitle.SetLabel(f'{len(data)} 点    {data[0,0]:.6g} – {data[-1,0]:.6g} '+('Å' if limits else 'Å⁻¹'))
            if limits:
                qlo,qhi=limits
                note=f'{qwindows.LABELS[self.window]}，Q 范围 {qlo:.6g}–{qhi:.6g} Å⁻¹。π/Qmax 约 {np.pi/qhi:.3g} Å，仅为特征尺度。'
                if self.bank:
                    self.title.SetLabel('GPPD  相对 G*(r)   /   RUN'+str(self.bank['run']))
                    note+=' 高 Q 末端归一，仅供同批比较，不能定量配位数或空位。'
                elif self.relative:
                    self.title.SetLabel('相对 G*(r)')
                    note+=' 已保留相对标度。'
                elif self.spectrum is None:note+=' 输入 G(r) 已保留原值。'
                if qhi<10:note+=' 当前 Q 上限偏低，不能仅凭插值或峰形判断分峰。'
            else:note='已获得 I(Q)，可导出曲线。完成散射校正与归一化后再导入 S(Q) 或 F(Q)。'
            self.status(note);self.Layout();return True
        except Exception as ex:
            self.result=None;self.export.Enable(False)
            self.status(str(ex),True);return False
    def save(self):
        if self.result is None:return
        data,axis,kind,limits=self.result
        label={'gr':'G(r)','sq':'S(Q)','fq':'F(Q)','rdf':'g(r)'}.get(kind,'I')
        x={'angle':'2theta','q':'Q','qnm':'Q[nm-1]','tof':'tof','r':'r','energy':'E_keV','d':'d'}.get(axis,'x')
        with wx.FileDialog(self,'导出曲线',defaultFile=self.path.stem+'_'+kind+'.csv',wildcard='CSV|*.csv',style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as f:
            if f.ShowModal()!=wx.ID_OK:return
            try:
                header=f'# probe={self.probe}'
                if limits is not None:header+=f'  qmin={limits[0]:.16g}  qmax={limits[1]:.16g}  window={self.window}'
                if (self.bank or self.relative) and limits:header+='  relative=1'
                if self.bank and limits:header+=f"  run={self.bank['run']}"
                np.savetxt(f.GetPath(),data,header=header+f'\n{x},{label}',comments='',delimiter=',',fmt='%.13g',encoding='utf-8-sig')
                self.status('已导出 '+f.GetPath())
            except Exception as e:self.status(str(e),True)
    def accept(self):
        if self.probe=='unknown':return self.status('请指定辐射类型，以便匹配散射因子。',True)
        cif=Path(self.cif.GetPath())
        if self.ase is None and not cif.is_file():return self.status('请选择对应的单相 CIF 文件，或使用 ASE 建模。',True)
        if not self.transform():return
        try:
            import userfit
            data,x,y,lim=self.result
            if y!='gr' or not lim:raise ValueError('需要 G(r) 或可转换为 G(r) 的数据。')
            settings=P.single_settings(*lim,self.val('rmin'),self.val('rmax'));settings['window']=self.window
            P.validate(settings,'single')
            with TemporaryDirectory() as folder:
                path=Path(folder)/(self.path.stem+'.gr')
                np.savetxt(path,data,fmt='%.13g')
                userfit._read_gr(path,settings['rmin'],settings['rmax'])
                if self.ase is not None:
                    cif=Path(folder)/'ASE_model.cif'
                    cif.write_text(self.ase['cif'],encoding='utf-8')
                else:
                    import cif40
                    text=cif40.read(cif,parent=self)
                    if text is None:return
                    cif=Path(folder)/cif.name
                    cif.write_text(text,encoding='utf-8')
                userfit._crystal(cif,probe=self.probe)
                self.group=P.single(path,cif,settings,probe=self.probe)
                if self.relative:self.group['relative']=True
                if self.spectrum is not None:self.group['spectrum']=self.spectrum
                if self.bank:
                    self.group['title']=f"RUN{self.bank['run']} · {self.bank['route']} · 相对 G*"
                if self.ase is not None:
                    self.group.update(ase_spec=self.ase['spec'],ase_version=self.ase['version'])
                self.group['source_info']=dict(name=self.path.name,format=self.source.name,frame=self.frame.Value,
                    dataset=self.controls['channel'].GetStringSelection(),axis=self.axis,signal=self.signal,
                    parameters={k:c.Value for k,c in self.controls.items() if k in PARAM and c.IsShown()})
            self.EndModal(wx.ID_OK)
        except Exception as e:self.status(str(e),True)
