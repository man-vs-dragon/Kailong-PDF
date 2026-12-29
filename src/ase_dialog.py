"""ASE model builder for the native desktop and scatter-data importer."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import math
import os
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from mpl_toolkits.mplot3d import proj3d
from widgets import *
from structure_view import UnitCell, AtomLayer, CORNERS, EDGES
import ase_bridge

DEFAULTS=dict(a=2.92,c=11.34,z=.093,na=.30,mg=.25,mn=.75)

def template(g):
    if not g:return {}
    spec=g.get('ase_spec',{})
    if spec.get('mode')=='p2':return spec
    # Only prefill the compatible 194 average structure. Keep other CIFs intact.
    try:
        m=UnitCell(g['cif'])
        if m.group.replace(' ','').lower()!='p63/mmc' or len(m.rows)!=12:return {}
        def occ(element,x,y,z):
            return next(o for _,e,*f,o in m.rows if e==element and np.allclose(f,[x,y,z]))
        mg,mn=occ('Mg',0,0,0),occ('Mn',0,0,0)
        na=occ('Na',0,0,.25)
        if not math.isclose(na+occ('Na',1/3,2/3,.75),.67,abs_tol=1.e-8):return {}
        z=next(z for _,e,x,y,z,o in m.rows if e=='O' and o==1 and 0<z<.25 and np.allclose([x,y],[1/3,2/3]))
        if mg>.25 or mn<.75 or mg+mn>1:return {}
        return dict(a=m.cell[0],c=m.cell[2],z=z,na=na,mg=mg,mn=mn)
    except (StopIteration,ValueError):return {}

def generate(spec,exe,embedded):
    data=ase_bridge.build(dict(spec,cif=embedded) if embedded else spec,exe)
    return data,UnitCell(data['cif'])

class ModelDialog(wx.Dialog):
    def __init__(self,parent,group=None,importing=False,initial=None):
        super().__init__(parent,title='kailong    ASE 晶体建模',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER)
        self.SetBackgroundColour(WHITE);self.SetFont(font())
        self.original=group if group and group['kind']=='single' else None
        self.record=None;self.action=None;self.job=None;self.rev=0
        self.exe=ase_bridge.detect();self.pool=ThreadPoolExecutor(max_workers=1)
        self.timer=wx.Timer(self);self.Bind(wx.EVT_TIMER,self.poll,self.timer)
        self.Bind(wx.EVT_WINDOW_DESTROY,self.finish)
        seed=initial['spec'] if initial and initial['spec']['mode']=='p2' else template(self.original)
        self.embedded=initial['cif'] if initial else (self.original or {}).get('cif')
        box=bx();self.SetSizer(box)
        bar=panel(self,NAVY);row=bx(True);bar.SetSizer(row)
        mid(row,text(bar,'ASE 晶体建模',14,True,WHITE),16)
        self.runtime=text(bar,'',9,False,'#D8EFF0',wx.ST_ELLIPSIZE_MIDDLE)
        self.runtime.SetMinSize((1,-1));mid(row,self.runtime,8,1)
        mid(row,Btn(bar,'设置环境',self.pick_python,'open','header','选择已安装 ASE 的 Python 解释器'),14)
        bar.SetMinSize((-1,dip(self,54)));put(box,bar)
        core=bx(True);put(box,core,proportion=1)
        side=self.side=wx.ScrolledWindow(self,style=wx.BORDER_NONE|wx.VSCROLL)
        side.SetBackgroundColour(NAV_BG);side.SetScrollRate(0,10)
        side.SetMinSize((dip(self,365),1));put(core,side)
        wrap=bx();side.SetSizer(wrap);s=bx();wrap.Add(s,0,wx.EXPAND|wx.ALL,dip(self,15))
        def heading(s,label):
            put(s,text(side,label,10,True,ACC));pad(s,self,6)
        def choice(s,options,sel=0):
            c=wx.Choice(side,choices=options);c.SetSelection(sel)
            c.Bind(wx.EVT_CHOICE,self.changed);put(s,c);return c
        heading(s,'结构来源')
        options=['P2 层状氧化物    ·    P6₃/mmc','从结构文件读取    ·    CIF / POSCAR 等']
        if self.embedded:options.append('当前结构    ·    使用工程内的 CIF')
        self.mode=choice(s,options,2 if self.embedded and not seed else 0)
        self.file=wx.FilePickerCtrl(side,wildcard='结构文件|*.cif;*.vasp;*.poscar;*.xyz;*.traj;POSCAR;CONTCAR|所有文件|*.*',
                                   style=wx.FLP_OPEN|wx.FLP_USE_TEXTCTRL|wx.FLP_FILE_MUST_EXIST)
        self.file.GetPickerCtrl().SetLabel('浏览…')
        self.file.Bind(wx.EVT_FILEPICKER_CHANGED,self.changed)
        self.file.GetTextCtrl().Bind(wx.EVT_TEXT,self.changed)
        pad(s,self,8);put(s,self.file)
        self.fields={};p=self.p2=bx();put(s,p)
        def pair(key1,label1,key2,label2):
            row=bx(True)
            for key,label in [(key1,label1),(key2,label2)]:
                col=bx()
                put(col,text(side,label,9,False,DIM));pad(col,self,3)
                ctrl=wx.TextCtrl(side,value=str(seed.get(key,DEFAULTS[key])))
                ctrl.SetName(label);ctrl.SetMinSize((1,dip(self,27)))
                ctrl.Bind(wx.EVT_TEXT,self.changed)
                self.fields[key]=ctrl;put(col,ctrl);put(row,col,proportion=1)
                if key==key1:pad(row,self,12)
            put(p,row);pad(p,self,7)
        pair('a','a = b  (Å)','c','c  (Å)')
        pair('z','O  4f  ·  z','na','Na  2b  ·  占位')
        pad(p,self,4);heading(p,'过渡金属层占位   ·   2a')
        self.rule=choice(p,['自定义 Mg 和 Mn','满占位    ·    Mn = 1 − Mg','限定 Mn⁴⁺    ·    由 Mn 计算 Mg'])
        pad(p,self,7);pair('mg','Mg','mn','Mn')
        put(p,text(side,'0 ≤ Mg ≤ 0.25     Mn ≥ 0.75     Mg + Mn ≤ 1',9,False,DIM))
        self.auto=text(side,'',9,True,ACC,wx.ST_ELLIPSIZE_END);self.auto.SetMinSize((1,-1))
        pad(p,self,4);put(p,self.auto)
        pad(s,self,11);put(s,line(side));pad(s,self,10)
        heading(s,'导出晶胞倍数   ·   a × b × c')
        row=bx(True);self.copies=[]
        for i,n in enumerate(seed.get('repeat',[1,1,1])):
            if i:mid(row,text(side,'×',10,False,DIM),6)
            ctrl=wx.SpinCtrl(side,min=1,max=4096,initial=n);ctrl.SetMinSize((1,dip(self,27)))
            ctrl.SetName('abc'[i]+' 方向倍数');ctrl.Bind(wx.EVT_TEXT,self.changed)
            self.copies.append(ctrl);mid(row,ctrl,weight=1)
        put(s,row);pad(s,self,12)
        self.build=Btn(side,'生成预览',self.start,'cube','main',h=36);put(s,self.build)
        body=panel(self);put(core,body,proportion=1);v=bx();body.SetSizer(v)
        top=bx(True);self.title=text(body,'结构预览',13,True,INK,wx.ST_ELLIPSIZE_END)
        self.title.SetMinSize((1,-1));mid(top,self.title,0,1)
        mid(top,Btn(body,'斜视',lambda:self.orient(False),kind='edge',h=28,sz=9),3)
        mid(top,Btn(body,'沿 c 轴',lambda:self.orient(True),kind='edge',h=28,sz=9),2)
        v.Add(top,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.TOP,dip(self,16))
        self.detail=text(body,'',9,False,DIM,wx.ST_ELLIPSIZE_END);self.detail.SetMinSize((1,-1))
        v.Add(self.detail,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,16))
        self.fig=Figure(figsize=(4,4),dpi=96)
        self.canvas=FigureCanvasWxAgg(body,-1,self.fig);self.canvas.SetMinSize((1,1))
        put(v,self.canvas,proportion=1)
        self.note=wx.TextCtrl(body,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE)
        self.note.SetMinSize((1,dip(self,56)));self.note.SetBackgroundColour('#EDF7F6');self.note.SetFont(font(9))
        v.Add(self.note,0,wx.EXPAND|wx.BOTTOM|wx.LEFT|wx.RIGHT,dip(self,14))
        put(box,line(self));foot=bx(True);self.actions=[]
        def action(label,fn,ic,main=False):
            b=Btn(self,label,fn,ic,'main' if main else 'edge',h=35);mid(foot,b,4);self.actions.append(b)
        action('导出 CIF',self.save,'export');foot.AddStretchSpacer()
        mid(foot,wx.Button(self,wx.ID_CANCEL,'取消'),6)
        if importing:action('使用此结构',lambda:self.accept('select'),'check',True)
        else:
            action('导入新谱',lambda:self.accept('import'),'import',not self.original)
            if self.original:action('用当前谱新建',lambda:self.accept('copy'),'add',True)
        box.Add(foot,0,wx.EXPAND|wx.ALL,dip(self,10))
        area=wx.Display(0).GetClientArea()
        self.SetSize(min(area.width-16,dip(self,950)),min(area.height-14,dip(self,708)))
        self.SetMinSize((min(area.width-16,dip(self,765)),min(area.height-14,dip(self,495))))
        self.CentreOnParent();self.changed();self.start()

    def finish(self,event):
        if event.GetEventObject()==self:
            self.timer.Stop();self.pool.shutdown(wait=False,cancel_futures=True)
        event.Skip()

    def status(self,msg,error=False):
        self.note.SetForegroundColour(WARM if error else INK);self.note.ChangeValue(msg)

    def pick_python(self):
        wildcard='Python|python.exe;python3.exe|程序|*.exe' if os.name=='nt' else 'Python|python*;*|全部文件|*'
        with wx.FileDialog(self,'选择安装了 ASE 的 Python',wildcard=wildcard,
                           style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal()==wx.ID_OK:
                self.exe=d.GetPath();self.changed()
                if not self.job:self.start()

    def read_spec(self):
        rep=[c.Value for c in self.copies]
        if self.mode.Selection==2:return dict(mode='file',repeat=rep)
        if self.mode.Selection==1:
            path=self.file.GetPath()
            if not Path(path).is_file():raise ValueError('请选择含周期性晶胞的结构文件。')
            return dict(mode='file',path=path,repeat=rep)
        rule=self.rule.Selection
        try:
            values={k:float(Fraction(f.Value.strip())) for k,f in self.fields.items() if f.Enabled}
        except (ZeroDivisionError,ValueError,OverflowError):
            raise ValueError('请填写有效的数字或分数。') from None
        if rule==1:
            values['mn']=1-values['mg'];self.fields['mn'].ChangeValue(f"{values['mn']:.12g}")
        if rule==2:
            values['mg']=1.665-2*values['mn'];self.fields['mg'].ChangeValue(f"{values['mg']:.12g}")
        if min(values['a'],values['c'])<=0 or not 0<values['z']<.25:raise ValueError('a、c 应为正数，氧的 z 应在 0 和 0.25 之间。')
        na,mg,mn=values['na'],values['mg'],values['mn']
        if not 0<=na<=.67:raise ValueError('Na 的 2b 占位应在 0 至 0.67 之间。')
        if rule==2 and not .75<=mn<=.8325:raise ValueError('限定 Mn⁴⁺ 时，Mn 应在 0.75 至 0.8325 之间。')
        if not 0<=mg<=.25 or not .75<=mn<=1 or mg+mn>1:raise ValueError('占位超界，请检查 Mg、Mn 和两者之和。')
        self.auto.SetLabel(f'Na  2d  =  {.67-na:.5g}        2a 空位  =  {max(0.,1-(mg+mn)):.3%}')
        return dict(mode='p2',repeat=rep,**values)

    def changed(self,event=None):
        if event:event.Skip()
        self.rev+=1;self.record=None
        for b in self.actions:b.Disable()
        self.runtime.SetLabel(self.exe or '请选择已安装 ASE 的 Python 环境')
        self.runtime.SetToolTip(self.exe or '支持通过 KAILONG_ASE 指定解释器')
        self.p2.ShowItems(self.mode.Selection==0);self.file.Show(self.mode.Selection==1)
        self.fields['mg'].Enable(self.rule.Selection!=2);self.fields['mn'].Enable(self.rule.Selection!=1)
        self.auto.SetLabel('');self.title.SetLabel('待生成预览');self.detail.SetLabel('')
        if self.fig.axes:self.fig.clear();self.canvas.draw_idle()
        try:
            self.read_spec();self.status('参数已修改，点击“生成预览”查看当前结构。')
        except ValueError as e:self.status(str(e),True)
        self.side.Layout();self.side.FitInside();self.Layout()

    def start(self):
        if self.job:return
        try:
            if not self.exe:raise ValueError('请在右上角“设置环境”中选择已安装 ASE 的 python.exe。')
            spec=self.read_spec()
        except ValueError as e:return self.status(str(e),True)
        self.build.Disable();self.status('正在调用 ASE 构建晶胞…')
        self.submitted=self.rev
        self.job=self.pool.submit(generate,spec,self.exe,self.embedded if self.mode.Selection==2 else None)
        self.timer.Start(60)

    def poll(self,event):
        if not self.job or not self.job.done():return
        self.timer.Stop();job=self.job;self.job=None;self.build.Enable()
        if self.submitted!=self.rev:return
        try:
            data,cell=job.result()
            self.draw(data,cell)
            self.record=data
            self.runtime.SetLabel('ASE '+data['version']+'    ·    '+self.exe)
            os.environ['KAILONG_ASE']=self.exe
            for b in self.actions:b.Enable()
        except Exception as e:self.status(str(e),True)

    def draw(self,data,cell):
        self.fig.clear()
        self.title.SetLabel(data['formula']);self.title.SetToolTip(data['formula']+'  ·  '+data['formula_basis'])
        a,b,c=data['cell'][:3]
        self.detail.SetLabel(f"{data['formula_basis']}    /    {data['sites']} 个位点    /    a, b, c = {a:.4f}, {b:.4f}, {c:.4f} Å")
        ax=self.ax=self.fig.add_axes([.01,.002,.98,.90],projection='3d',proj_type='ortho')
        ax.set_axis_off()
        rep=2 if data['spec']['mode']=='p2' and data['spec']['repeat']==[1,1,1] else 1
        self.corners=(CORNERS*np.array([rep,rep,1]))@cell.A.T
        for i in range(rep):
            for j in range(rep):
                vertex=(CORNERS+[i,j,0])@cell.A.T
                for l,r in EDGES:ax.plot(*vertex[[l,r]].T,color='#93AAB9',lw=.85)
        atoms=AtomLayer(cell,lambda:None);atoms.points,atoms.ids=cell.cartesian(True,rep);ax.add_artist(atoms)
        legend=[Line2D([],[],ls='none',marker='o',color=color,markersize=8,label=el) for el,color in cell.colors.items()]
        self.fig.legend(handles=legend,loc='upper center',prop={'family':'Arial','size':10},frameon=False,ncol=min(6,len(legend)))
        msg='拖动旋转。'+('预览平铺 2 × 2 × 1，导出单胞。' if rep==2 else '显示导出晶胞及边界等效原子。')
        if 'Vacancy' in cell.colors:msg+='灰色扇区表示未占据部分。'
        if self.original:msg+='\n用当前谱新建将保留原谱和 Q、r 范围，重置精修参数。'
        self.status(' '.join(data['warnings']+[msg]));self.Layout();self.orient(False)

    def orient(self,top):
        if not self.fig.axes:return
        ax=self.ax;center=self.corners.mean(axis=0);span=np.ptp(self.corners,axis=0)+1.2
        for f,v,t in zip((ax.set_xlim,ax.set_ylim,ax.set_zlim),center,span):f(v-t/2,v+t/2)
        if top:
            x,y,z=self.corners[1]-self.corners[0]
            ax.view_init(np.degrees(np.arctan2(z,np.hypot(x,y))),np.degrees(np.arctan2(y,x)) if np.hypot(x,y)>1.e-6 else -90)
        else:ax.view_init(14,-107)
        ax.set_box_aspect(span)
        x,y,_=proj3d.proj_transform(*self.corners.T,ax.get_proj())
        ax.set_box_aspect(span,zoom=min(1.36,.144/max(np.ptp(x),np.ptp(y))))
        self.canvas.draw_idle()

    def save(self):
        if self.record is None:return
        with wx.FileDialog(self,'导出 ASE 结构',defaultFile='ASE_'+self.record['formula'][:60]+'.cif',
                           wildcard='CIF|*.cif',style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as d:
            if d.ShowModal()!=wx.ID_OK:return
            try:
                path=Path(d.GetPath());path.write_text(self.record['cif'],encoding='utf-8')
                self.status('已导出完整占位与分数坐标。  '+str(path))
            except OSError as e:self.status(str(e),True)

    def accept(self,action):
        if self.record is None:return
        if action=='copy':
            try:self.group=P.ase_group(self.original,self.record)
            except Exception as e:return self.status(str(e),True)
        self.action=action;self.EndModal(wx.ID_OK)
