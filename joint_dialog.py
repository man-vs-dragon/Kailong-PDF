"""Desktop configuration for a linked Bragg and PDF refinement."""
from copy import deepcopy
import json
from pathlib import Path

import wx

import bragg_input
import gppd
import joint35
import pairs40
import project as P
import qwindows
from manual_dialog import ManualDialog, intervals, number, say, short
from widgets import (ACC, BLUE, DIM, INK, NAV_BG, NAVY, PALE, SOFT, WARM, WHITE,
                     Btn, bx, dip, font, line, mid, pad, panel, put, text, vrule)


# The numerical values, initial choices and limits come from the shared model.
# The labels distinguish instrument corrections from specimen parameters.
GROUPS = ('全部参数','PDF 峰形','尺寸与应变','层间配准','衍射峰形','P2 局部配位')
P2_GROUP = GROUPS.index('P2 局部配位')
P2_FIELDS = ('mn_o','mg_o','mo_sigma')
P2_SCOPE = '限单相 P2 中子结构，化学组成固定为 Na0.67Mg0.25Mn0.75O2。'
MICRO = {
    'qbroad': (1,'Qbroad','PDF 分辨率展宽。先用标准样校准，不能直接作为样品微应变。'),
    'delta1': (1,'相关运动 δ₁','一阶短程相关修正。与 δ₂ 二选一，另一项须固定为 0。'),
    'delta2': (1,'相关运动 δ₂','二阶短程相关修正。与 δ₁ 二选一，另一项须固定为 0。'),
    'size_ab': (2,'横向相干直径','垂直于指定晶向的有效相干直径。固定为 0 表示无限大。释放时初值和下限均须为正。'),
    'size_c': (2,'轴向相干直径','沿指定晶向的有效相干直径。固定为 0 表示无限大。释放时初值和下限均须为正。'),
    'strain_ab': (2,'横向微应变','垂直于指定晶向的均方根微应变，按比例输入。0.001 表示 0.1%。'),
    'strain_c': (2,'轴向微应变','沿指定晶向的均方根微应变。需与仪器 Qbroad 和衍射分辨率区分。'),
    'fault': (3,'层间失配概率','每层失去配准的概率，仅用于 PDF。模型量不能直接解释为实测层错率。'),
    'layer_step': (3,'每晶胞层数','按晶体堆垛填入每个晶胞的层数。由结构指定，保持固定。'),
    'bragg_res': (4,'相对分辨宽度','Bragg 仪器展宽的相对标准差。建议先用标准样限制，再分析样品展宽。'),
    'bragg_eta': (4,'洛伦兹比例','Bragg 峰形中洛伦兹分量的比例。只在衍射数据参与拟合时释放。'),
    'mn_o': (P2_GROUP,'Mn–O 中心','第一配位壳中 Mn–O 峰的有效中心。请结合峰宽和参数相关性判断可辨识性。'),
    'mg_o': (P2_GROUP,'Mg–O 中心','第一配位壳中 Mg–O 峰的有效中心。不能由拟合中心间距直接判定已分峰。'),
    'mo_sigma': (P2_GROUP,'第一壳共用 σ','Mn–O 和 Mg–O 共用的有效宽度 σ，单位 Å。与全局峰形、仪器展宽区分。'),
}
AXES = {'d':'d (Å)','q':'Q (Å⁻¹)','tof':'TOF (μs)'}
BRAGG_FILES = '衍射数据|*.txt;*.csv;*.dat;*.xy;*.xye;*.gsa;*.histogramIgor|所有文件|*.*'
JSON_FILES = '联合精修设置 (*.json)|*.json'


def field(w,name,width,tip='',hint=''):
    control=wx.TextCtrl(w,size=dip(w,(width,27)),name=name)
    control.SetFont(font(10,False,'Arial'))
    if hint:
        control.SetHint(hint)
    control.SetToolTip(tip or name)
    return control


def parse(control,convert=number):
    try:
        return convert(control.Value.strip())
    except (ValueError,OverflowError) as exc:
        control.SetFocus()
        control.SelectAll()
        help_text='请输入整数。' if convert is int else str(exc)
        raise ValueError(f'{control.Name}    {help_text}') from exc


def show_intervals(pairs):
    return ', '.join(f'{a}-{b}' for a,b in pairs)


def note_box(w,height,color=NAV_BG):
    out=wx.TextCtrl(w,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE|wx.TE_CHARWRAP)
    out.SetMinSize((dip(w,80),dip(w,height)))
    out.SetFont(font(9))
    out.SetBackgroundColour(color)
    out.SetForegroundColour(DIM)
    return out


class SourceDialog(wx.Dialog):
    """Inspect the source and choose units and Bank 2 calibration before replacing a scan."""
    def __init__(self,parent,path,calibration):
        super().__init__(parent,title='读取 Bragg 衍射谱',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER)
        self.path=Path(path)
        self.calibration=calibration
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        layout=bx()
        self.SetSizer(layout)
        body=bx()
        layout.Add(body,1,wx.EXPAND|wx.ALL,dip(self,16))
        title=short(self,INK,12,True)
        say(title,self.path.name)
        put(body,title)
        pad(body,self,6)
        source=gppd.identify(self.path)
        label=(f'GPPD   ·   90° Bank 2   ·   RUN{source["run"]}   ·   {source["label"]}'
               if source else '文本列顺序为横坐标、强度、可选标准差。请核实首列的物理量和单位。')
        put(body,text(self,label,9,False,DIM))
        pad(body,self,8)
        sample=note_box(self,98)
        sample.SetFont(font(9,False,'Consolas'))
        with self.path.open('rb') as fp:
            lines=fp.read(1800).decode('utf-8-sig',errors='replace').splitlines()
        sample.ChangeValue('\n'.join(lines[:8]))
        sample.ShowPosition(0)
        put(body,sample,proportion=1)
        pad(body,self,13)
        row=bx(True)
        mid(row,text(self,'横坐标',9,True))
        self.axis=wx.Choice(self,choices=list(AXES.values()),name='衍射横坐标')
        self.axis.SetSelection(list(AXES).index(source['axis']) if source else 0)
        self.axis.Enable(not source)
        mid(row,self.axis,10)
        self.axis.Bind(wx.EVT_CHOICE,self.axis_changed)
        mid(row,text(self,'强度模型',9,True),2)
        self.profile=wx.Choice(self,choices=['自动','d 已校正','TOF 固定角'],name='强度模型')
        self.profile.SetSelection(0)
        self.profile.SetToolTip('自动时 GPPD 和 TOF 数据采用固定角模型，其他数据按已经校正的 d 强度处理。')
        self.profile.Bind(wx.EVT_CHOICE,self.axis_changed)
        mid(row,self.profile,6)
        row.AddStretchSpacer()
        self.prm=Btn(self,'选择标定文件',self.pick,'open','edge','使用匹配的 GPPD Bank 2 PRM 文件',sz=9)
        mid(row,self.prm)
        put(body,row)
        pad(body,self,10)
        self.info=note_box(self,62)
        put(body,self.info)
        pad(body,self,12)
        row=bx(True)
        row.AddStretchSpacer()
        mid(row,wx.Button(self,wx.ID_CANCEL,'取消'),6)
        mid(row,Btn(self,'载入衍射谱',self.accept,'check','main'))
        put(body,row)
        self.SetMinSize(dip(self,(544,397)))
        self.SetSize(dip(self,(605,431)))
        self.CentreOnParent()
        self.is_gppd=bool(source)
        self.axis_changed()

    def axis_changed(self,event=None):
        axis=list(AXES)[self.axis.Selection]
        use_tof=axis=='tof'
        self.prm.Enable(use_tof)
        self.info.SetForegroundColour(DIM)
        if axis=='d':
            msg='首列为晶面间距 d，单位 Å。请核对强度是否已校正。'
        elif axis=='q':
            msg='Q 轴按 d = 2π / Q 转换。请勿将 2θ 角度表当作 Q。'
        elif self.calibration is None:
            msg='TOF 转换需要匹配的标定。请先选取相应的 Bank 2 仪器参数文件。'
        else:
            c,a,z=self.calibration
            msg=f'使用当前标定    DIFC {c:g}    DIFA {a:g}    ZERO {z:g}'
        tof=self.profile.Selection==2 or (self.profile.Selection==0 and (self.is_gppd or use_tof))
        prompt='按固定角中子 TOF 强度处理。' if tof else '按已校正至 m |F|² 的强度处理。'
        self.info.ChangeValue(msg+'\n'+prompt+'请核对样品和测次。')

    def error(self,exc):
        self.info.SetForegroundColour(WARM)
        self.info.ChangeValue(str(exc))

    def pick(self):
        with wx.FileDialog(self,'选择 Bank 2 仪器参数',wildcard='GSAS 参数|*.prm;*.iparm|所有文件|*.*',
                           style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as dlg:
            if dlg.ShowModal()!=wx.ID_OK:
                return
            try:
                self.calibration=gppd.calibration(Path(dlg.GetPath()))
                self.axis_changed()
            except (ValueError,OSError) as exc:
                self.error(exc)

    def accept(self):
        try:
            axis=list(AXES)[self.axis.Selection]
            self.result=bragg_input.read(self.path,axis=axis,profile=(None,'d','tof')[self.profile.Selection],
                                         calibration=self.calibration if axis=='tof' else None)
        except (ValueError,OSError) as exc:
            self.error(exc)
            return
        self.EndModal(wx.ID_OK)


class StructureDialog(ManualDialog):
    """Reuse the normal site editor while retaining joint-model solver controls."""
    def __init__(self,parent,cfg):
        model=dict(parent.g,settings=dict(parent.g['settings'],manual=deepcopy(cfg)),runs=[],selected=-1)
        super().__init__(parent,model)
        self.SetTitle('联合精修    晶体结构与约束')
        self.adopt_button.Hide()
        self.Layout()

    def buttons(self,root):
        row=bx(True)
        self.status=short(self)
        mid(row,self.status,5,1)
        mid(row,wx.Button(self,wx.ID_CANCEL,'取消'),4)
        mid(row,Btn(self,'应用到联合模型',lambda:self.finish('apply'),'check','main',h=35),3)
        root.Add(row,0,wx.EXPAND|wx.ALL,dip(self,10))

    def hotkey(self,event):
        if event.KeyCode in (wx.WXK_F5,wx.WXK_F9):
            self.message('请先应用结构设置，再返回联合精修窗口运行。')
        else:
            super().hotkey(event)


class JointDialog(wx.Dialog):
    """Edit a detached recipe. Only a successful apply or run returns settings."""
    def __init__(self,parent,g,cfg):
        super().__init__(parent,title='Kailong PDF    Bragg + PDF 联合精修',
                         style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER|wx.MAXIMIZE_BOX)
        self.g=g
        self.cfg=deepcopy(cfg)
        self.result=None
        self.action='apply'
        self.SetBackgroundColour(WHITE)
        self.SetFont(font())
        if parent:
            self.SetIcon(parent.GetIcon())
        root=bx()
        self.SetSizer(root)
        top=panel(self,NAVY)
        bar=bx(True)
        top.SetSizer(bar)
        mid(bar,text(top,'Bragg + PDF 联合精修',14,True,WHITE),15)
        mid(bar,vrule(top,'#547583'),4)
        label=short(top,'#DDEFF1',10)
        say(label,g['title']+'    /    '+P.PROBES[g.get('probe','xray')])
        mid(bar,label,11,1)
        mid(bar,Btn(top,'导入 JSON',self.load_file,'import','header','载入联合精修完整设置，不替换当前 PDF 谱'),3)
        mid(bar,Btn(top,'导出 JSON',self.save_file,'export','header','包含模型、参数和当前衍射数据'),6)
        top.SetMinSize((-1,dip(self,52)))
        put(root,top)
        middle=bx(True)
        root.Add(middle,1,wx.EXPAND)
        self.sources(middle)
        middle.Add(vrule(self,height=1),0,wx.EXPAND)
        self.parameters(middle)
        put(root,line(self))
        self.buttons(root)
        area=wx.Display(0).GetClientArea()
        self.SetMinSize((min(dip(self,950),area.width-18),min(dip(self,595),area.height-18)))
        self.SetSize(min(dip(self,1220),area.width-24),min(dip(self,817),area.height-24))
        self.CentreOnParent()
        self.Layout()
        self.reload()
        self.Bind(wx.EVT_CHAR_HOOK,self.hotkey)

    def sources(self,middle):
        w=wx.ScrolledWindow(self,style=wx.VSCROLL|wx.BORDER_NONE)
        w.SetBackgroundColour(NAV_BG)
        w.SetScrollRate(0,dip(w,14))
        w.SetMinSize((dip(w,327),dip(w,110)))
        middle.Add(w,0,wx.EXPAND)
        wrapper=bx()
        w.SetSizer(wrapper)
        body=bx()
        wrapper.Add(body,0,wx.EXPAND|wx.ALL,dip(w,13))
        s=self.g['settings']
        title=bx(True)
        mid(title,text(w,'PDF 数据',11,True))
        title.AddStretchSpacer()
        mid(title,text(w,qwindows.scope(self.g),9,True,ACC))
        put(body,title)
        name=short(w,INK)
        say(name,self.g.get('gr_name') or self.g['title'])
        pad(body,w,7)
        put(body,name)
        pad(body,w,4)
        put(body,text(w,f"Q   {s['qmin']:g}–{s['qmax']:g} Å⁻¹      r   {s['rmin']:g}–{s['rmax']:g} Å",9,False,DIM))
        pad(body,w,4)
        put(body,text(w,qwindows.LABELS[s.get('window','rectangle')]+'    ·    主窗口设置数据范围',9,False,DIM))
        pad(body,w,8)
        self.skip_r=field(w,'PDF 留出 r',115,'留出区间不参与拟合，多个区间用逗号分隔。','可选，如 4.4-5.5')
        r=bx(True)
        mid(r,text(w,'留出 r (Å)',9,True))
        pad(r,w,9)
        mid(r,self.skip_r,0,1)
        put(body,r)
        pad(body,w,13)
        put(body,line(w))
        pad(body,w,11)
        r=bx(True)
        mid(r,text(w,'Bragg 衍射谱',11,True))
        r.AddStretchSpacer()
        mid(r,Btn(w,'读取文件',self.pick_scan,'open','edge',h=30,sz=9))
        put(body,r)
        self.filename=short(w,INK,9,True)
        self.scan_info=short(w,DIM)
        pad(body,w,6)
        put(body,self.filename)
        pad(body,w,4)
        put(body,self.scan_info)
        pad(body,w,7)
        r=bx(True)
        self.project_scan=Btn(w,'采用工程谱',self.from_group,'data','link','载入本组已有的配套衍射谱',h=28,sz=9)
        self.project_scan.Enable(bool(self.g.get('bragg')) or self.g.get('spectrum',{}).get('kind')=='gppd')
        mid(r,self.project_scan)
        r.AddStretchSpacer()
        self.clear_scan=Btn(w,'移除衍射谱',lambda:self.set_source(None),kind='link',
                            hint='只从当前联合模型移除，不修改工程原始输入',h=28,sz=9)
        mid(r,self.clear_scan)
        put(body,r)
        pad(body,w,9)
        self.dmin=field(w,'d 下限',84)
        self.dmax=field(w,'d 上限',84)
        self.background=wx.Choice(w,choices=[str(n) for n in range(11)],size=dip(w,(73,27)))
        self.background.SetToolTip('衍射背景阶数为 0–10。高阶背景可能吸收衍射特征。')
        row=bx(True)
        for lab,ctrl in [('d 下限 (Å)',self.dmin),('d 上限 (Å)',self.dmax),('背景阶数',self.background)]:
            sub=bx()
            put(sub,text(w,lab,9,True))
            pad(sub,w,4)
            put(sub,ctrl)
            row.Add(sub,1,wx.EXPAND)
            if ctrl!=self.background:
                pad(row,w,8)
        put(body,row)
        pad(body,w,10)
        self.skip_d=field(w,'Bragg 留出 d',120,'在 d 空间中排除的区间，留空时使用全段。','可选，如 1.9-2.0')
        r=bx(True)
        mid(r,text(w,'留出 d (Å)',9,True))
        pad(r,w,9)
        mid(r,self.skip_d,0,1)
        put(body,r)
        pad(body,w,14)
        put(body,line(w))
        pad(body,w,11)
        put(body,text(w,'联合权重',11,True))
        pad(body,w,9)
        r=bx(True)
        mid(r,text(w,'Bragg 权重',9,True))
        pad(r,w,10)
        self.weight=field(w,'Bragg 权重',65,'输入从 0 到小于 1 的比例，PDF 权重为其补数。')
        mid(r,self.weight,0,1)
        pad(r,w,7)
        self.pdf_only=Btn(w,'仅 PDF',lambda:self.weight.SetValue('0'),kind='edge',sz=9,h=27)
        self.equal=Btn(w,'等权',lambda:self.weight.SetValue('0.5'),kind='edge',sz=9,h=27)
        mid(r,self.pdf_only,2)
        mid(r,self.equal,2)
        put(body,r)
        pad(body,w,9)
        self.balance=short(w,ACC,10,True)
        put(body,self.balance)
        pad(body,w,5)
        self.compact_note=text(w,'',9,False,DIM)
        self.compact_note.SetMinSize((dip(w,75),dip(w,43)))
        put(body,self.compact_note)
        self.weight.Bind(wx.EVT_TEXT,self.update_weight)

    def parameters(self,middle):
        w=panel(self)
        middle.Add(w,1,wx.EXPAND)
        col=bx()
        w.SetSizer(col)
        r=bx(True)
        summary=bx()
        self.phases=short(w,INK,11,True)
        self.freedom=short(w,DIM,9)
        put(summary,self.phases)
        pad(summary,w,5)
        put(summary,self.freedom)
        r.Add(summary,1,wx.ALIGN_CENTER_VERTICAL)
        self.pair_button=Btn(w,'局域原子对',self.edit_pairs,'ring','edge',
                             '按晶相、位点和距离选择配位壳，设置中心、峰宽或排除互斥近邻    Ctrl+L',h=34)
        mid(r,self.pair_button,3)
        self.order_button=Btn(w,'短程有序',self.edit_order,'compare','edge',
                              '按固定占位的混占子晶格设置第一近邻短程有序参数 α',h=34)
        mid(r,self.order_button,3)
        mid(r,Btn(w,'结构与约束',self.edit_structure,'cube','edge',
                  '编辑各相晶胞、原子坐标、占位率、Uiso、配对宽度及参数关联',h=34),1)
        col.Add(r,0,wx.EXPAND|wx.ALL,dip(w,13))
        put(col,line(w))
        r=bx(True)
        mid(r,text(w,'峰形与微结构',11,True))
        r.AddStretchSpacer()
        self.p2_local=wx.CheckBox(w,label='启用 P2 局部配位',name='P2 局部配位')
        self.p2_local.SetFont(font(9,True))
        self.p2_local.SetForegroundColour(ACC)
        self.p2_local.Bind(wx.EVT_CHECKBOX,self.toggle_local)
        mid(r,self.p2_local,7)
        self.filter=wx.Choice(w,choices=list(GROUPS),size=dip(w,(134,29)),name='参数组')
        self.filter.SetSelection(0)
        self.filter.Bind(wx.EVT_CHOICE,self.select_group)
        mid(r,self.filter,5)
        mid(r,Btn(w,'固定本组',self.fix_group,kind='edge',sz=9,h=28,
                  hint='取消当前显示组的精修勾选，保留数值及上下界'),1)
        col.Add(r,0,wx.EXPAND|wx.ALL,dip(w,10))

        self.table=t=wx.ScrolledWindow(w,style=wx.VSCROLL|wx.BORDER_NONE)
        t.SetBackgroundColour(WHITE)
        t.SetScrollRate(0,dip(t,12))
        t.SetMinSize((dip(t,185),dip(t,96)))
        self.table_box=bx()
        t.SetSizer(self.table_box)
        put(col,t,proportion=1)
        self.direction=panel(t,NAV_BG)
        direction=bx(True)
        self.direction.SetSizer(direction)
        self.direction.SetMinSize((-1,dip(w,41)))
        mid(direction,text(self.direction,'尺寸与应变晶向',9,True),9)
        self.axis=[]
        explanation='轴向沿 u·a + v·b + w·c，横向垂直于该方向。各相采用同一组直接晶格系数。'
        for label in 'uvw':
            mid(direction,text(self.direction,label,9,True,DIM),4)
            ctl=field(self.direction,'晶向 '+label,43,explanation)
            ctl.Bind(wx.EVT_SET_FOCUS,self.explain_axis)
            mid(direction,ctl)
            self.axis.append(ctl)
        mid(direction,Btn(self.direction,'[001]',self.reset_axis,kind='edge',
                          hint='恢复沿 c 轴的默认方向',sz=9,h=26),8)
        info=short(self.direction,DIM)
        say(info,'轴向沿指定晶向，横向与其垂直')
        info.SetToolTip(explanation)
        mid(direction,info,4,1)
        put(self.table_box,self.direction)
        self.rows={}
        head=panel(t,SOFT)
        linebox=bx(True)
        head.SetSizer(linebox)
        for label in ('精修','参数','单位','初值 / 固定值','下限','上限','作用范围'):
            self.cell(linebox,text(head,label,9,True,INK,wx.ALIGN_CENTER),len(linebox.GetChildren()))
        head.SetMinSize((-1,dip(t,32)))
        put(self.table_box,head)
        for i,(key,(group,label,help_text)) in enumerate(MICRO.items()):
            row=panel(t,NAV_BG if i%2 else WHITE)
            r=bx(True)
            row.SetSizer(r)
            row.SetMinSize((-1,dip(t,34)))
            free=wx.CheckBox(row,name='精修 '+label)
            free.SetToolTip('勾选此项参与精修，取消勾选后固定当前数值。')
            free.Bind(wx.EVT_CHECKBOX,lambda e,key=key:self.toggle(key))
            self.cell(r,free,0)
            title=text(row,label,9,True,INK,wx.ALIGN_CENTER)
            title.SetToolTip(key+'\n'+help_text)
            self.cell(r,title,1)
            unit=text(row,self.cfg['micro'][key]['unit'] or '—',9,False,DIM,wx.ALIGN_CENTER)
            self.cell(r,unit,2)
            fields={}
            for j,name in enumerate(['value','min','max']):
                ctl=field(row,label+' '+['初值','下限','上限'][j],59,help_text)
                ctl.SetFont(font(10,False,'Arial'))
                ctl.Bind(wx.EVT_SET_FOCUS,lambda e,key=key:self.describe(e,key))
                fields[name]=ctl
                self.cell(r,ctl,3+j)
            scope={2:'共享',4:'Bragg'}.get(group,'PDF')
            badge=text(row,scope,9,True,{2:INK,4:BLUE}.get(group,ACC),wx.ALIGN_CENTER)
            badge.SetToolTip(help_text)
            self.cell(r,badge,6)
            self.rows[key]=(row,free,fields,title)
            put(self.table_box,row)

        self.local_help=panel(t,NAV_BG)
        guide=bx()
        self.local_help.SetSizer(guide)
        pad(guide,t,6)
        put(guide,text(self.local_help,'局部配位模型    /    仅作用于 PDF',10,True,ACC),7)
        put(guide,text(self.local_help,P2_SCOPE,9,True),6)
        put(guide,text(self.local_help,'同层最近邻 Na–Na 互斥。Mn–O 与 Mg–O 使用独立的有效中心，共用第一壳峰宽。',9,False,INK),6)
        put(guide,text(self.local_help,'Bragg 仍采用平均结构。两个拟合中心的间距不能单独证明实验已分辨双峰。',9,False,DIM),6)
        pad(guide,t,6)
        put(self.table_box,self.local_help,7)

        put(col,line(w))
        self.tip=short(w,ACC,9,True)
        col.Add(self.tip,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.TOP,dip(w,11))
        self.explain=short(w,DIM)
        col.Add(self.explain,0,wx.EXPAND|wx.ALL,dip(w,11))
        put(col,line(w))
        solve=panel(w,NAV_BG)
        r=bx(True)
        solve.SetSizer(r)
        self.loss=wx.Choice(solve,choices=['普通最小二乘','稳健 soft-L1'],size=dip(w,(121,27)),name='损失')
        self.calls=field(solve,'计算上限',49,'最多调用目标函数的次数，范围 5–500。')
        self.elastic=field(solve,'弹性模量',68,'选填。按 E × ε 估算等效应力量级，0 关闭。该值不参与精修。')
        for title,ctl in [('损失',self.loss),('计算上限',self.calls),('弹性模量 (GPa)',self.elastic)]:
            pad(r,w,8)
            mid(r,text(solve,title,9,True,DIM),4)
            mid(r,ctl)
        label=short(solve,DIM,9)
        say(label,'0 关闭，仅估算应力量级')
        mid(r,label,8,1)
        pad(r,w,10)
        solve.SetMinSize((-1,dip(solve,47)))
        self.elastic.Bind(wx.EVT_SET_FOCUS,self.explain_stress)
        put(col,solve)

    @staticmethod
    def cell(row,widget,index):
        # Headers and editable rows use identical width rules at each DPI.
        box=bx()
        if index==0:
            box.Add(widget,0,wx.ALIGN_CENTER_HORIZONTAL)
            box.SetMinSize((dip(widget,44),-1))
        else:
            box.Add(widget,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(widget,4))
        row.Add(box,[0,15,7,14,11,11,9][index],wx.ALIGN_CENTER_VERTICAL)

    def buttons(self,root):
        footer=bx(True)
        mid(footer,Btn(self,'检查设置',self.check,'check','edge',sz=9),2)
        self.info=note_box(self,45,WHITE)
        mid(footer,self.info,10,1)
        mid(footer,wx.Button(self,wx.ID_CANCEL,'取消',size=dip(self,(65,32))),4)
        mid(footer,Btn(self,'仅应用',lambda:self.finish('apply'),kind='edge',h=35),3)
        mid(footer,Btn(self,'预览  F5',lambda:self.finish('preview'),'calc','edge',h=35),3)
        mid(footer,Btn(self,'精修  F9',lambda:self.finish('refine'),'play','main',h=35),4)
        root.Add(footer,0,wx.EXPAND|wx.ALL,dip(self,8))

    def message(self,value,warn=False):
        self.info.SetForegroundColour(WARM if warn else DIM)
        self.info.ChangeValue(value)
        self.info.ShowPosition(0)
        self.info.SetToolTip(value)

    def hotkey(self,event):
        if event.KeyCode in (wx.WXK_F5,wx.WXK_F9):
            self.finish('preview' if event.KeyCode==wx.WXK_F5 else 'refine')
        elif event.ControlDown() and event.KeyCode==ord('L'):
            self.edit_pairs()
        else:
            event.Skip()

    def explain_axis(self,event=None):
        if event:
            event.Skip()
        say(self.tip,'尺寸与微应变    /    直接晶格方向 [u v w]   ·   各相共用')
        say(self.explain,'轴向沿 u·a + v·b + w·c，横向在其垂面内。默认沿 c 轴。层间失配或 P2 局部配位仅适用 [001]。')

    def reset_axis(self):
        for ctl,value in zip(self.axis,'001'):
            ctl.ChangeValue(value)
        self.explain_axis()

    def reload(self):
        cfg=self.cfg
        self.paused_bragg={}
        self.paused_local={}
        self.p2_local.SetValue(bool(cfg['micro']['p2_local']['value']))
        for ctl,value in zip(self.axis,cfg.get('axis',[0,0,1])):
            ctl.ChangeValue(str(value))
        self.elastic.ChangeValue(str(cfg.get('elastic_gpa',0.)))
        for key,(_,free,fields,_) in self.rows.items():
            p=cfg['micro'][key]
            free.SetValue(p['free'])
            for name,ctl in fields.items():
                ctl.ChangeValue(str(p[name]))
        self.filter.SetSelection(0)
        self.select_group()
        self.structure_summary()
        self.scan_summary()
        self.message('先核对数据、权重与结构。勾选参与精修，取消勾选固定当前数值。')

    def scan_summary(self):
        scan=self.cfg['bragg']
        if scan:
            name=scan['name']
            kind='TOF' if scan['profile']=='tof' else 'd 已校正'
            run=scan.get('run')
            extra=f'    RUN{run}' if run else ''
            info=f"{len(scan['data']):,} 点    ·    {kind}{extra}"
        else:
            name='尚未载入衍射数据'
            info='可先拟合 PDF，或读取同样品衍射谱。'
        say(self.filename,name)
        say(self.scan_info,info)
        self.dmin.ChangeValue(str(self.cfg['dmin']))
        self.dmax.ChangeValue(str(self.cfg['dmax']))
        self.skip_d.ChangeValue(show_intervals(self.cfg.get('exclude_d',[])))
        self.background.SetSelection(self.cfg['background'])
        self.weight.ChangeValue(str(self.cfg['weight']))
        for field in (self.dmin,self.dmax,self.skip_d,self.background,self.weight,
                      self.pdf_only,self.equal,self.clear_scan):
            field.Enable(scan is not None)
        self.update_weight()

    def update_weight(self,event=None):
        try:
            weight=number(self.weight.Value)
            if not 0<=weight<1:
                raise ValueError()
            say(self.balance,f'PDF   {1-weight:.4%}      Bragg   {weight:.4%}'.replace('.0000%','%'))
            if weight==0:
                msg=('仅拟合 PDF。衍射峰形已固定，保留衍射谱用于计算对照。'
                     if self.cfg['bragg'] else '添加配套衍射谱后可设置联合权重。')
            else:
                msg='两端共享晶体结构。请核实同一样品、状态和探针。'
        except ValueError:
            weight=0.
            say(self.balance,'权重需满足 0 ≤ w < 1')
            msg='输入 Bragg 权重比例，例如 0.5 表示等权。'
        self.compact_note.SetLabel(msg)
        self.compact_note.Wrap(dip(self,276))
        for key,(_,free,fields,_) in self.rows.items():
            if key.startswith('bragg_'):
                # Preserve the choices while editing a fractional weight (0 → 0.4).
                if weight==0:
                    self.paused_bragg.setdefault(key,free.Value)
                    free.SetValue(False)
                elif key in self.paused_bragg:
                    free.SetValue(self.paused_bragg.pop(key))
            active=key not in P2_FIELDS or self.p2_local.Value
            free.Enable(active and key!='layer_step' and (not key.startswith('bragg_') or weight>0))
            for col,ctl in fields.items():
                ctl.Enable(active and (not key.startswith('bragg_') or self.cfg['bragg'] is not None)
                           and (key!='layer_step' or col=='value'))
            self.style(key)
        self.update_count()

    def style(self,key):
        _,free,fields,title=self.rows[key]
        chosen=free.IsEnabled() and free.Value
        title.SetForegroundColour(ACC if chosen else INK)
        title.Refresh()
        fields['value'].SetBackgroundColour(PALE if chosen else WHITE)
        fields['value'].Refresh()

    def update_count(self):
        model=self.cfg['manual']
        free=sum(p['free'] for p in model['params'].values())
        ties=sum(bool(p['tie']) for p in model['params'].values())
        micro=sum(cb.IsEnabled() and cb.Value for _,cb,_,_ in self.rows.values())
        rules=len(self.cfg.get('pairs',[]))
        order=len(self.cfg.get('order',[]))
        table,_=pairs40.parameter_table(self.cfg)
        local=sum(p['free'] for p in table.values())
        count=f'原子对 {rules} 条' if rules else ''
        if order:
            count+=f'    有序 {order} 条'
        self.pair_button.active(bool(rules))
        self.order_button.active(bool(order))
        say(self.freedom,f'共精修 {free+micro+local} 项    ·    '+(count.strip()+'    ·    ' if count else '')+
            f'结构关联 {ties} 项    ·    下表 {micro} 项')

    def select_group(self,event=None):
        group=self.filter.Selection
        self.table_box.Show(self.direction,group in (0,2))
        first=None
        for key,(row,_,_,_) in self.rows.items():
            shown=MICRO[key][0]==group or (not group and (key not in P2_FIELDS or self.p2_local.Value))
            self.table_box.Show(row,shown)
            if shown and not first:
                first=key
        self.table_box.Show(self.local_help,group==P2_GROUP)
        self.table.Layout()
        self.table.FitInside()
        self.table.Scroll(0,0)
        self.describe(None,first)

    def local_available(self):
        pairs=bool(self.cfg.get('pairs'))
        eligible=not pairs and self.g.get('probe')=='neutron' and len(self.cfg['manual']['phases'])==1
        self.p2_local.SetToolTip('请先在“局域原子对”中移除全部规则，再启用 P2 局部配位。' if pairs else
                                 P2_SCOPE+'只作用于 PDF，勾选后可单独调整第一壳参数。')
        # Keep it possible to turn the model off after adding another phase.
        self.p2_local.Enable(eligible or self.p2_local.Value)

    def toggle_local(self,event=None):
        active=self.p2_local.Value
        self.cfg['micro']['p2_local']['value']=int(active)
        restored=[]
        for key in P2_FIELDS:
            _,free,fields,_=self.rows[key]
            if not active:
                self.paused_local[key]=free.Value
                # Do not strand a partially typed value in a disabled control.
                try:
                    lo,x,hi=(number(fields[col].Value) for col in ('min','value','max'))
                    if not 0<lo<=x<=hi or lo==hi:
                        raise ValueError()
                except ValueError:
                    for col,field in fields.items():
                        field.ChangeValue(str(self.cfg['micro'][key][col]))
                    restored.append(MICRO[key][1])
            free.SetValue(active and self.paused_local.get(key,True))
        self.local_available()
        self.update_weight()
        self.filter.SetSelection(P2_GROUP)
        self.select_group()
        if restored:
            self.message('已停用 P2 局部配位。'+'、'.join(restored)+' 输入无效，已还原为本次载入值。',True)
        else:
            self.message(P2_SCOPE+'可分别勾选三个参数，或取消勾选以固定当前值。'
                         if active else '已关闭 P2 局部配位，三个局部参数均已固定并停用。')

    def describe(self,event,key):
        if event:
            event.Skip()
        group,label,description=MICRO[key]
        say(self.tip,GROUPS[group]+'    /    '+label+'    ·    '+key)
        say(self.explain,description)

    def explain_stress(self,event):
        event.Skip()
        say(self.tip,'弹性模量    /    可选输入')
        say(self.explain,'仅按 E × ε 换算等效应力量级 (MPa)，不参与拟合。填 0 关闭，不能据此判定残余应力方向。')

    def toggle(self,key):
        _,free,fields,_=self.rows[key]
        if key.startswith('size_') and free.Value:
            try:
                value,low,high=(number(fields[col].Value) for col in ('value','min','max'))
            except ValueError:
                self.message('请检查相干直径和边界，释放时初值和下限均须为正。',True)
            else:
                if value==low==0 and high>=300:
                    value=300.
                    fields['value'].ChangeValue('300')
                if low==0 and value>0:
                    low=min(20.,value/2)
                    fields['min'].ChangeValue(f'{low:g}')
                    self.message(f'{MICRO[key][1]} 初值 {value:g} Å、下限 {low:g} Å。请按样品核实建议值。')
        self.describe(None,key)
        self.style(key)
        self.update_count()

    def fix_group(self):
        for key,(row,free,_,_) in self.rows.items():
            if row.IsShown():
                free.SetValue(False)
                self.paused_bragg.pop(key,None)
                self.style(key)
        self.update_count()
        self.message('已固定当前显示的参数，保留初值与上下界。')

    def structure_summary(self):
        model=self.cfg['manual']
        self.local_available()
        self.calls.ChangeValue(str(model['max_nfev']))
        self.loss.SetSelection(int(model['loss']=='soft_l1'))
        self.skip_r.ChangeValue(show_intervals(model.get('exclude',[])))
        names='   /   '.join(p['id']+'  '+p['name'] for p in model['phases'])
        say(self.phases,f"晶体结构    ·    {len(model['phases'])} 相      {names}")
        self.update_count()

    def structure(self):
        model=deepcopy(self.cfg['manual'])
        model.update(loss=('linear','soft_l1')[self.loss.Selection],
                     max_nfev=parse(self.calls,int),exclude=parse(self.skip_r,intervals))
        return model

    def edit_structure(self):
        try:
            draft=self.structure()
            with StructureDialog(self,draft) as dlg:
                if dlg.ShowModal()==wx.ID_OK:
                    self.cfg['manual']=dlg.result
                    self.structure_summary()
                    if self.cfg.get('order'):
                        import manual
                        try:
                            pairs40.check_order(self.g,self.cfg,manual.Parameters(dlg.result,self.g['probe']))
                        except ValueError as exc:
                            self.message('结构已更新，请在“短程有序”中核对混占子晶格。'+str(exc),True)
                            return
                    if self.cfg.get('pairs'):
                        try:
                            pairs40.validate(self.g,self.cfg)
                        except ValueError as exc:
                            self.message('结构已更新，请在“局域原子对”重新选择配位壳。'+str(exc),True)
                            return
                        self.message('结构已更新，请核对局域原子对与新结构的距离和配位数。')
                    else:
                        self.message('已更新共享结构和精修约束。请在本窗口预览或精修。')
        except ValueError as exc:
            self.message(str(exc),True)

    def edit_order(self):
        from pairs40_dialog import OrderDialog
        try:
            options=pairs40.order_options(self.g,self.cfg)
            if not options and not self.cfg.get('order'):
                self.message('没有可用的混占子晶格。请在“结构与约束”中核对共用位点，各占位须为正、固定且总和为 1。',True)
                return
            with OrderDialog(self,self.g,self.cfg,options) as dlg:
                if dlg.ShowModal()!=wx.ID_OK:
                    return
                self.cfg['order']=dlg.result
            self.update_count()
            n=len(self.cfg['order'])
            self.message(f'已启用 {n} 条短程有序规则，仅作用于 PDF 配对权重。' if n else '已停用短程有序，恢复随机混占权重。')
        except ValueError as exc:
            self.message(str(exc),True)

    def edit_pairs(self):
        if self.p2_local.Value:
            self.filter.SetSelection(P2_GROUP)
            self.select_group()
            self.message('两种局部模型不能同时使用。请先取消勾选“启用 P2 局部配位”，再编辑局域原子对。',True)
            return
        from pairs40_dialog import PairsDialog
        draft=deepcopy(self.cfg)
        draft['micro']['p2_local']['value']=0
        for key in P2_FIELDS:
            draft['micro'][key]['free']=False
        try:
            # The proposed local width uses the current motion corrections.
            for key in ('delta1','delta2'):
                delta=parse(self.rows[key][2]['value'])
                if delta<0:
                    raise ValueError(MICRO[key][1]+' 不能为负。')
                draft['micro'][key]['value']=delta
            with PairsDialog(self,self.g,draft) as dlg:
                if dlg.ShowModal()!=wx.ID_OK:
                    return
                self.cfg['pairs']=dlg.result
            self.local_available()
            self.update_count()
            n=len(self.cfg['pairs'])
            self.message(f'已设置 {n} 条局域原子对规则，仅作用于 PDF。请按 F5 预览。' if n else
                         '已移除局域原子对规则，PDF 采用平均结构配对。')
        except ValueError as exc:
            self.message(str(exc),True)

    def set_source(self,source):
        self.cfg['background']=self.background.Selection
        if source is None:
            self.cfg.update(bragg=None,weight=0.,exclude_d=[])
            self.message('已移除本次设置中的衍射谱，原始数据与历史保持不变。')
        else:
            low,high=bragg_input.limits(source)
            if self.cfg['bragg'] is None:
                self.paused_bragg.clear()
                for key in ('bragg_res','bragg_eta'):
                    self.rows[key][1].SetValue(True)
            weight=parse(self.weight) if self.cfg['bragg'] else .5
            self.cfg.update(bragg=deepcopy(source),dmin=low,dmax=high,exclude_d=[],weight=weight)
            self.message('已载入衍射谱，并按新数据重置 d 范围和留出区间。请核对权重。')
        self.scan_summary()

    def from_group(self):
        try:
            source=bragg_input.from_group(self.g)
            if source is None:
                raise ValueError('当前数据组没有可用的配套衍射数据。')
            self.set_source(source)
        except (ValueError,OSError) as exc:
            self.message(str(exc),True)

    def pick_scan(self):
        with wx.FileDialog(self,'选择配套 Bragg 衍射谱',wildcard=BRAGG_FILES,
                           style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as file:
            if file.ShowModal()!=wx.ID_OK:
                return
            path=file.GetPath()
        try:
            cal=self.g.get('spectrum',{}).get('calibration')
            with SourceDialog(self,path,cal) as dlg:
                if dlg.ShowModal()==wx.ID_OK:
                    self.set_source(dlg.result)
        except (ValueError,OSError) as exc:
            self.message(str(exc),True)

    def checked(self):
        draft=deepcopy(self.cfg)
        draft['manual']=self.structure()
        try:
            direction=[parse(ctl) for ctl in self.axis]
            if not any(direction):
                self.axis[0].SetFocus()
                raise ValueError('晶向不能为零向量，请输入 [u v w] 或恢复 [001]。')
        except ValueError:
            self.filter.SetSelection(2)
            self.select_group()
            self.explain_axis()
            raise
        if 'axis' in draft or direction!=[0,0,1]:
            draft['axis']=direction
        draft['micro']['p2_local'].update(value=int(self.p2_local.Value),free=False)
        draft.update(weight=parse(self.weight),dmin=parse(self.dmin),dmax=parse(self.dmax),
                     exclude_d=parse(self.skip_d,intervals),background=self.background.Selection,
                     elastic_gpa=parse(self.elastic) if self.elastic.Value.strip() else 0.)
        for key,(_,free,fields,_) in self.rows.items():
            entry=draft['micro'][key]
            entry['free']=free.IsEnabled() and free.Value
            for col,ctl in fields.items():
                try:
                    entry[col]=parse(ctl)
                except ValueError:
                    self.filter.SetSelection(MICRO[key][0])
                    self.select_group()
                    ctl.SetFocus()
                    raise
        try:
            audit=joint35.validate(self.g,draft)
        except ValueError as exc:
            key=str(exc).split(' ',1)[0]
            if '晶向' in str(exc) or '[0 0 1]' in str(exc):
                self.filter.SetSelection(2)
                self.select_group()
                self.axis[0].SetFocus()
            if key in self.rows:
                self.filter.SetSelection(MICRO[key][0])
                self.select_group()
                self.rows[key][2]['value'].SetFocus()
                raise ValueError(f'{MICRO[key][1]}    {exc}') from exc
            raise
        return draft,audit

    def check(self):
        try:
            _,audit=self.checked()
            desc=f"检查通过    精修 {len(audit['free'])} 项    ·    PDF {audit['n_pdf']} 点    ·    Bragg {audit['n_bragg']} 点"
            self.message(desc+'\n'+' '.join(audit['notes']))
        except ValueError as exc:
            self.message(str(exc),True)

    def load_config(self,cfg):
        draft=deepcopy(cfg)
        joint35.validate(self.g,draft)
        self.cfg=draft
        self.reload()
        self.message('已导入联合设置和晶体结构，当前 PDF 原始数据保持不变。')

    def load_file(self):
        with wx.FileDialog(self,'导入联合精修设置',wildcard=JSON_FILES,
                           style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal()!=wx.ID_OK:
                return
            try:
                self.load_config(P.read_json(d.GetPath()))
            except (ValueError,TypeError,KeyError,OSError) as exc:
                self.message('导入失败。'+str(exc),True)

    def save_file(self):
        try:
            data,_=self.checked()
            with wx.FileDialog(self,'导出联合精修设置',defaultFile='joint_config.json',wildcard=JSON_FILES,
                               style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as d:
                if d.ShowModal()==wx.ID_OK:
                    Path(d.GetPath()).write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+'\n',
                                               encoding='utf-8')
                    self.message('已导出联合模型、参数和配套衍射数据。')
        except (ValueError,OSError) as exc:
            self.message(str(exc),True)

    def finish(self,action):
        try:
            self.result,_=self.checked()
        except ValueError as exc:
            self.message(str(exc),True)
            return
        self.action=action
        self.EndModal(wx.ID_OK)
