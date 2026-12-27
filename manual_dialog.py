"""Interactive staged parameter editing. All edits stay local until the user applies."""
from copy import deepcopy
from fractions import Fraction
import json
import math
from pathlib import Path
import re

import wx
import wx.grid as grid

from widgets import (ACC, BLUE, DIM, INK, LINE, NAV_BG, NAVY, PALE, WARM, WHITE,
                     Btn, bx, dip, font, line, mid, pad, panel, put, text, vrule)
import manual
import project as P


GROUPS = [
    ('晶胞与峰形', 'cube'), ('分数坐标', 'focus'), ('占位率', 'ring'),
    ('位移参数 Uiso', 'wave'), ('参与精修', 'check'), ('关联与对称性', 'compare'), ('全部参数', 'table')
]
HEADERS = ['精修', '参数 / 位点', '单位', '初值 / 固定值', '下限', '上限', '上次结果', '状态 / 约束']
EDIT = {3:'value', 4:'min', 5:'max'}


def number(raw):
    try:
        value = float(Fraction(raw.strip()))
        if math.isfinite(value):
            return value
    except (TypeError, ValueError, OverflowError, ZeroDivisionError):
        pass
    raise ValueError('请输入有限数值，例如 0.035 或 1/3。')


def intervals(raw):
    if not raw.strip():
        return []
    spans = []
    endpoint = r'(\d*\.?\d+(?:[eE][+-]?\d+)?)'
    for part in re.split('[,，;；]',raw):
        match = re.fullmatch(endpoint+r'\s*[-−–—~至]\s*'+endpoint,part.strip())
        if not match:
            raise ValueError('留出区间写为 4.4-5.5, 9.2-11.8，不留出时留空。')
        a,b = map(number,match.groups())
        if not 0 <= a < b:
            raise ValueError('每个留出区间应满足 0 ≤ 下限 < 上限。')
        spans.append([a,b])
    return spans


def expr(tie):
    k, b, x = tie['factor'], tie['offset'], tie['source']
    if k == -1 and b != 0:
        return f'{b:.8g} − {x}'
    left = x if k == 1 else f'{k:.8g} × {x}'
    return left if b == 0 else f'{left} {("+" if b>0 else "−")} {abs(b):.8g}'


def editable(spec):
    return not spec['lock'] and not spec['tie']


def short(w, color=DIM, size=9, bold=False):
    label=text(w,'',size,bold,color,wx.ST_ELLIPSIZE_END)
    label.SetMinSize((dip(w,45),-1))
    return label


def say(w, value):
    w.SetLabel(value)
    w.SetToolTip(value)


class TieDialog(wx.Dialog):
    """An affine relation with a fixed driver, or a driver shared with other phases."""
    def __init__(self,parent,key):
        super().__init__(parent,title='参数关联',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER)
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        self.key=key
        self.params=parent.cfg['params']
        item=self.params[key]
        tie=item['tie']
        drivers=[k for k,s in self.params.items() if k!=key and s['unit']==item['unit']
                 and (not s['lock'] or s['tie'])]
        # Prioritize equivalent physical quantities, especially occupancies.
        suffix=key.split('.')[-1]
        drivers.sort(key=lambda k: k.split('.')[-1]!=suffix)
        box=bx()
        root=bx()
        root.Add(box,1,wx.EXPAND|wx.ALL,dip(self,16))
        self.SetSizer(root)
        put(box,text(self,'设置关联   ·   '+key,13,True))
        pad(box,self,8)
        put(box,text(self,'目标值 = 系数 × 来源参数 + 常数。目标随来源更新，不再单独精修。',9,False,DIM))
        pad(box,self,14)
        row=bx(True)
        self.source=wx.Choice(self,choices=drivers,size=dip(self,(180,30)))
        self.source.SetName('来源参数')
        if drivers:
            self.source.SetSelection(0)
        if tie:
            self.source.SetStringSelection(tie['source'])
        self.factor=wx.TextCtrl(self,value=repr(tie['factor'] if tie else 1.),size=dip(self,(86,30)))
        self.offset=wx.TextCtrl(self,value=repr(tie['offset'] if tie else 0.),size=dip(self,(86,30)))
        for w,lab in ((self.source,'来源参数'),(self.factor,'系数'),(self.offset,'常数')):
            w.SetName(lab)
            col=bx()
            put(col,text(self,lab,9,True,DIM))
            pad(col,self,4)
            put(col,w)
            row.Add(col,2 if w==self.source else 1,wx.EXPAND)
            if w!=self.offset:
                pad(row,self,12)
        put(box,row)
        pad(box,self,9)
        row=bx(True)
        mid(row,Btn(self,'同值',lambda:self.preset(1,0),kind='edge',sz=9))
        if suffix=='occ':
            mid(row,Btn(self,'占位和为 1',lambda:self.preset(-1,1),kind='edge',sz=9),6)
        row.AddStretchSpacer()
        if tie:
            mid(row,Btn(self,'解除关联',self.unlink,'undo','link',sz=9))
        put(box,row)
        pad(box,self,8)
        self.equation=short(self,ACC,10,True)
        put(box,self.equation)
        pad(box,self,8)
        self.note=wx.TextCtrl(self,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE|wx.TE_CHARWRAP)
        self.note.SetMinSize((-1,dip(self,52)))
        self.note.SetBackgroundColour(NAV_BG)
        self.note.SetForegroundColour(DIM)
        put(box,self.note,proportion=1)
        row=bx(True)
        row.AddStretchSpacer()
        mid(row,wx.Button(self,wx.ID_CANCEL,'取消'),7)
        self.save=Btn(self,'确定关联',self.confirm,'check','main')
        mid(row,self.save)
        pad(box,self,12)
        put(box,row)
        self.source.Bind(wx.EVT_CHOICE,self.update)
        self.factor.Bind(wx.EVT_TEXT,self.update)
        self.offset.Bind(wx.EVT_TEXT,self.update)
        self.SetMinSize(dip(self,(498,398)))
        self.SetSize(dip(self,(550,411)))
        self.CentreOnParent()
        self.update()

    def preset(self,k,b):
        self.factor.ChangeValue(str(k))
        self.offset.ChangeValue(str(b))
        self.update()

    def update(self,event=None):
        self.save.Disable()
        src=self.source.GetStringSelection()
        self.note.SetForegroundColour(WARM)
        try:
            if not src:
                raise ValueError('当前没有同单位的可用来源参数。')
            self.relation=dict(source=src, factor=number(self.factor.Value), offset=number(self.offset.Value))
            x=self.params[src]['value']
            y=self.relation['factor']*x+self.relation['offset']
            say(self.equation,f'{self.key} = '+expr(self.relation))
            self.note.SetForegroundColour(DIM)
            self.note.SetValue(f'当前来源值 {x:.10g}，目标值 {y:.10g}。\n请确认关系有物理依据。应用时检查范围及循环引用。')
            self.save.Enable()
        except ValueError as exc:
            say(self.equation, self.key)
            self.note.SetValue(str(exc))

    def unlink(self):
        self.relation=None
        self.confirm()

    def confirm(self):
        try:
            self.Parent.set_tie(self.key,self.relation)
        except ValueError as exc:
            self.note.SetForegroundColour(WARM)
            self.note.SetValue(str(exc))
            return
        self.EndModal(wx.ID_OK)


class ManualDialog(wx.Dialog):
    def __init__(self,parent,g):
        super().__init__(parent,title='Kailong PDF    人工精修',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER|wx.MAXIMIZE_BOX)
        self.g=g
        self.probe=g.get('probe','xray')
        self.result=None
        self.action='apply'
        current=P.current(g)
        self.trace=current['data']['series'][0] if current else {}
        self.previous=current['settings'].get('manual') if current else None
        self.cfg=deepcopy(g['settings'].get('manual') or manual.make(g))
        self.history=[]
        self.group=0
        self.keys=[]
        self.guard=False
        self.bad={}
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        if parent:
            self.SetIcon(parent.GetIcon())
        root=bx()
        self.SetSizer(root)
        top=panel(self,NAVY)
        header=bx(True)
        top.SetSizer(header)
        mid(header,text(top,'人工精修',14,True,WHITE),14)
        mid(header,vrule(top,'#547583'),4)
        label=short(top,'#DBE9F1',10)
        say(label,g['title']+'   /   '+P.PROBES[self.probe])
        mid(header,label,10,1)
        mid(header,Btn(top,'导入 JSON',self.load_file,'import','header','导入结构和参数设置，不改动当前实验数据'),3)
        mid(header,Btn(top,'导出 JSON',self.save_file,'export','header','导出当前手动模型，供其他人或程序使用'),6)
        top.SetMinSize((-1,dip(self,51)))
        put(root,top)
        layout=bx(True)
        root.Add(layout,1,wx.EXPAND)
        self.navigation(layout)
        layout.Add(vrule(self,height=1),0,wx.EXPAND)
        self.parameters(layout)
        put(root,line(self))
        self.options(root)
        self.buttons(root)
        area=wx.Display(0).GetClientArea()
        self.SetMinSize((min(dip(self,926),area.width-16),min(dip(self,598),area.height-16)))
        self.SetSize(min(dip(self,1240),area.width-24),min(dip(self,804),area.height-24))
        self.CentreOnParent()
        self.Layout()
        self.reload()
        self.Bind(wx.EVT_CHAR_HOOK,self.hotkey)
        self.grid.Bind(wx.EVT_SIZE,self.resize)

    def navigation(self,layout):
        nav=panel(self,NAV_BG)
        col=bx()
        nav.SetSizer(col)
        nav.SetMinSize((dip(nav,192),-1))
        layout.Add(nav,0,wx.EXPAND)
        col.Add(text(nav,'晶相',10,True),0,wx.LEFT|wx.TOP,dip(nav,11))
        self.phases=wx.ListBox(nav,size=dip(nav,(160,78)),style=wx.LB_SINGLE|wx.BORDER_SIMPLE|wx.LB_HSCROLL)
        self.phases.SetName('选择晶相')
        self.phases.Bind(wx.EVT_LISTBOX,self.switch_phase)
        col.Add(self.phases,1,wx.ALL|wx.EXPAND,dip(nav,9))
        row=bx(True)
        self.add_button=Btn(nav,'添加 CIF',self.add_file,'add','edge',h=30,sz=9)
        self.remove_button=Btn(nav,'移除',self.remove,kind='edge',h=30,sz=9)
        row.Add(self.add_button,3)
        pad(row,nav,6)
        row.Add(self.remove_button,2)
        col.Add(row,0,wx.LEFT|wx.RIGHT|wx.EXPAND,dip(nav,9))
        pad(col,nav,10)
        put(col,line(nav))
        col.Add(text(nav,'参数分组',10,True),0,wx.LEFT|wx.TOP,dip(nav,11))
        pad(col,nav,5)
        self.tabs=[]
        for i,(name,ico) in enumerate(GROUPS):
            btn=Btn(nav,name,lambda i=i:self.select(i),ico,'nav',h=31,sz=10)
            self.tabs.append(btn)
            col.Add(btn,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(nav,8))
        pad(col,nav,8)

    def parameters(self,layout):
        w=panel(self)
        col=bx()
        w.SetSizer(col)
        layout.Add(w,1,wx.EXPAND)
        top=bx(True)
        self.caption=short(w,INK,12,True)
        mid(top,self.caption,0,1)
        self.search=wx.SearchCtrl(w,size=dip(w,(172,28)),style=wx.TE_PROCESS_ENTER)
        self.search.SetDescriptiveText('筛选位点或参数')
        self.search.ShowCancelButton(True)
        self.search.Bind(wx.EVT_TEXT,lambda e:self.refresh_rows())
        self.search.Bind(wx.EVT_SEARCHCTRL_CANCEL_BTN,lambda e:self.search.SetValue(''))
        mid(top,self.search,4)
        mid(top,Btn(w,'勾选可调项',lambda:self.batch(True),'check','edge','释放当前筛选结果中的所有可调参数',h=30,sz=9),2)
        mid(top,Btn(w,'固定可调项',lambda:self.batch(False),kind='edge',hint='固定当前筛选结果中的所有可调参数',h=30,sz=9),2)
        col.Add(top,0,wx.ALL|wx.EXPAND,dip(w,10))
        self.grid=t=grid.Grid(w,style=wx.BORDER_NONE|wx.WANTS_CHARS)
        t.CreateGrid(0,len(HEADERS))
        t.SetRowLabelSize(0)
        t.SetColLabelSize(dip(t,34))
        t.SetDefaultRowSize(dip(t,33),True)
        t.SetColMinimalAcceptableWidth(dip(t,30))
        t.SetLabelBackgroundColour('#EDF3F6')
        t.SetLabelTextColour(INK)
        t.SetLabelFont(font(9,True))
        t.SetDefaultCellFont(font(10))
        t.SetDefaultCellTextColour(INK)
        t.SetDefaultCellAlignment(wx.ALIGN_CENTER,wx.ALIGN_CENTER)
        t.SetGridLineColour(LINE)
        t.SetCellHighlightColour(ACC)
        t.SetSelectionBackground(PALE)
        t.SetSelectionForeground(INK)
        t.EnableDragRowSize(False)
        for c,title in enumerate(HEADERS):
            t.SetColLabelValue(c,title)
        t.Bind(grid.EVT_GRID_CELL_LEFT_CLICK,self.click)
        t.Bind(grid.EVT_GRID_CELL_LEFT_DCLICK,self.double)
        t.Bind(grid.EVT_GRID_CELL_CHANGED,self.change)
        t.Bind(grid.EVT_GRID_SELECT_CELL,self.cursor)
        t.Bind(wx.EVT_KEY_DOWN,self.keys_down)
        col.Add(t,1,wx.EXPAND)
        put(col,line(w))
        ctx=bx(True)
        self.which=short(w,ACC,10,True)
        mid(ctx,self.which,1,1)
        self.link=Btn(w,'设置关联',self.connect,'compare','edge','同值、互补占位或线性关联',h=31,sz=9)
        mid(ctx,self.link,2)
        self.undo_button=Btn(w,'撤销',self.undo,'undo','edge','撤销上一步参数或相的修改',h=31,sz=9)
        mid(ctx,self.undo_button,2)
        self.adopt_button=Btn(w,'采用上次结果',self.adopt,'copy','edge','将上次同模型人工精修的结果填入全部初值',h=31,sz=9)
        mid(ctx,self.adopt_button,2)
        col.Add(ctx,0,wx.EXPAND|wx.ALL,dip(w,9))
        self.description=short(w)
        col.Add(self.description,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.BOTTOM,dip(w,10))

    def options(self,root):
        w=panel(self,NAV_BG)
        row=bx(True)
        w.SetSizer(row)
        self.loss=wx.Choice(w,choices=['普通最小二乘','稳健 soft-L1'],size=dip(w,(132,28)))
        self.calls=wx.TextCtrl(w,size=dip(w,(54,26)))
        self.budget=wx.TextCtrl(w,size=dip(w,(52,26)))
        self.exclude=wx.TextCtrl(w,size=dip(w,(137,26)))
        self.exclude.SetHint('例 4.4-5.5, 9.2-11.8')
        for label,field,tip in [
            ('损失',self.loss,'稳健损失可降低少量异常残差的影响。'),
            ('计算上限',self.calls,'5 到 500 次目标函数计算。'),
            ('ATG 保底 (%)',self.budget,'取值 50–100，设为 100 使用完整导数。'),
            ('留出 r (Å)',self.exclude,'拟合时排除指定区间。多个区间使用逗号分隔，留空表示使用全段。')]:
            pad(row,w,10)
            mid(row,text(w,label,9,True,DIM),5)
            field.SetName(label)
            field.SetToolTip(tip)
            mid(row,field,0,int(field==self.exclude))
        pad(row,w,12)
        w.SetMinSize((-1,dip(w,49)))
        put(root,w)
        put(root,line(self))

    def buttons(self,root):
        row=bx(True)
        mid(row,Btn(self,'切回常规',self.basic,'back','link','使用原单相 CIF 和常规参数，保留原有计算记录',h=34,sz=9),3)
        self.status=short(self)
        mid(row,self.status,6,1)
        mid(row,wx.Button(self,wx.ID_CANCEL,'取消',size=dip(self,(60,32))),4)
        mid(row,Btn(self,'仅应用',lambda:self.finish('apply'),kind='edge',h=35),3)
        mid(row,Btn(self,'预览  F5',lambda:self.finish('preview'),'calc','edge',h=35),3)
        mid(row,Btn(self,'精修  F9',lambda:self.finish('refine'),'play','main',h=35),4)
        root.Add(row,0,wx.EXPAND|wx.ALL,dip(self,10))

    @property
    def pid(self):
        return self.cfg['phases'][max(0,self.phases.Selection)]['id']

    @property
    def key(self):
        r=self.grid.GetGridCursorRow()
        return self.keys[r] if 0<=r<len(self.keys) else None

    def message(self,value,problem=False):
        self.status.SetForegroundColour(WARM if problem else DIM)
        say(self.status,value)

    def resize(self,event=None):
        if event:
            event.Skip()
        w=self.grid.GetClientSize().width
        widths=(44,94,43,99,68,68,86,108) if w<dip(self,795) else (52,136,56,112,88,88,99,128)
        sizes=[dip(self,x) for x in widths]
        spare=w-sum(sizes)-dip(self,21)
        if spare>0:
            sizes[-1]+=spare//2
            sizes[1]+=spare//4
            sizes[3]+=spare-spare//4-spare//2
        for c,size in enumerate(sizes):
            if self.grid.GetColSize(c)!=size:
                self.grid.SetColSize(c,size)

    def reload(self,pid=None):
        cfg=self.cfg
        self.loss.SetSelection(int(cfg['loss']=='soft_l1'))
        self.calls.ChangeValue(str(cfg['max_nfev']))
        self.budget.ChangeValue(str(cfg['capacity']))
        self.exclude.ChangeValue(', '.join(f'{a}-{b}' for a,b in cfg.get('exclude',[])))
        self.phases.SetItems([p['id']+'   '+p['name'] for p in cfg['phases']])
        self.phases.SetSelection(next((i for i,p in enumerate(cfg['phases']) if p['id']==pid),0))
        self.old_values={}
        if self.previous and self.previous['phases']==cfg['phases']:
            self.old_values=self.trace.get('manual',{}).get('values',{})
        self.adopt_button.Enable(bool(self.old_values))
        self.switch_phase()

    def switch_phase(self,event=None):
        self.remove_button.Enable(self.pid!='p1')
        self.phases.SetToolTip(self.phases.GetStringSelection())
        self.select(self.group)

    def select(self,idx):
        self.flush()
        self.group=idx
        for i,b in enumerate(self.tabs):
            b.active(i==idx)
        self.search.ChangeValue('')
        self.refresh_rows()

    def matches(self,k,s):
        parts=k.split('.')
        if len(parts)>1 and parts[0]!=self.pid:
            return False
        token=self.search.Value.strip().casefold()
        if token and token not in (k+' '+s['label']+' '+s['unit']).casefold():
            return False
        return (len(parts)<3, parts[-1] in ('x','y','z'), parts[-1]=='occ', parts[-1]=='uiso',
                s['free'], not editable(s), True)[self.group]

    def flush(self):
        if self.grid.IsCellEditControlEnabled():
            self.grid.DisableCellEditControl()

    def refresh_rows(self,focus=None):
        self.flush()
        t=self.grid
        anchor=focus or self.key
        self.guard=True
        t.BeginBatch()
        try:
            self.keys=[k for k,s in self.cfg['params'].items() if self.matches(k,s)]
            n=len(self.keys)
            diff=n-t.GetNumberRows()
            if diff>0:
                t.AppendRows(diff)
            elif diff<0:
                t.DeleteRows(n,-diff)
            self.resize()
            for row in range(n):
                self.paint_row(row)
            say(self.caption,f'{self.pid}   /   {GROUPS[self.group][0]}    ·    {n} 项')
            if n:
                t.SetGridCursor(self.keys.index(anchor) if anchor in self.keys else 0,1)
        finally:
            self.guard=False
            t.EndBatch()
        self.selection(self.key)
        self.count()

    def count(self):
        self.undo_button.Enable(bool(self.history))
        if self.bad:
            key,col=next(iter(self.bad))
            self.message(f'{key} 的{HEADERS[col]}无效，请输入有限数值。',True)
        elif not self.keys:
            self.message('当前没有匹配的参数。请切换分组或清除筛选。')
        else:
            n=len(self.cfg['phases'])
            specs=list(self.cfg['params'].values())
            self.message(f'全模型   {n} 相   ·   精修 {sum(p["free"] for p in specs)} 项   ·   关联 {sum(bool(p["tie"]) for p in specs)} 项')

    def paint_row(self,r):
        t=self.grid
        k=self.keys[r]
        s=self.cfg['params'][k]
        tie=s['tie']
        locked=not editable(s)
        old=self.old_values.get(k)
        state=expr(tie) if tie else (s['lock'] or ('精修' if s['free'] else '固定'))
        name=s['label']+(' · 全局' if k=='qdamp' else '')
        values=['1' if s['free'] else '',name,s['unit'] or '—',
                *[f'{s[f]:.12g}' for f in EDIT.values()], '—' if old is None else f'{old:.10g}',state]
        t.SetCellRenderer(r,0,grid.GridCellBoolRenderer() if not locked else grid.GridCellStringRenderer())
        if locked:
            values[0]='—'
        for c,value in enumerate(values):
            read=c not in EDIT or bool(s['lock'] and not tie) or (c==3 and locked)
            bg=WHITE if not read or r%2==0 else NAV_BG
            fg=INK
            if c==0 and s['free'] or c==3 and s['free']:
                bg=PALE
            if c in (0,1,7):
                fg=BLUE if tie else DIM if locked else ACC if s['free'] else INK
            if c in (2,6) or c in EDIT and read:
                fg=DIM if c!=6 or old is None else ACC
            if (k,c) in self.bad:
                bg='#FCE2D6'
                value=self.bad[k,c]
            elif c in EDIT and (s['min']>=s['max'] or not s['min']-1e-10<=s['value']<=s['max']+1e-10):
                bg='#FFF0E1'
            t.SetCellValue(r,c,value)
            t.SetReadOnly(r,c,read)
            t.SetCellBackgroundColour(r,c,bg)
            t.SetCellTextColour(r,c,fg)
            t.SetCellFont(r,c,font(9,False,'Arial') if 2<=c<=6 else font(9,c==1))
        t.SetRowSize(r,dip(t,33))

    def selection(self,k):
        if not k:
            self.link.Disable()
            say(self.which,'未选择参数')
            say(self.description,'切换晶相、参数分组或筛选条件。')
            return
        s=self.cfg['params'][k]
        lock,tie=s['lock'],s['tie']
        title=k+(' = '+expr(tie) if tie else '')
        if lock:
            tip=lock+'限制此项。'+('请调整来源参数，关联双方的上下界共同生效。' if tie else '当前结构下该参数不可独立释放。')
        elif tie:
            tip='由来源参数联动。点“编辑关联”可修改关系或解除关联，解除后默认固定。'
        else:
            tip={'sigma':'每相统一的附加展宽。与 Uiso 同时释放可能导致参数高度相关。',
                 'scale':'此相对总曲线的强度尺度。不能直接作为质量或体积分数。',
                 'qdamp':'各相共享的实空间振幅阻尼。可使用仪器标样约束。',
                 'occ':'占位率范围为 0–1。同一晶位的总占位不可超过 1，可设置互补关联。',
                 'uiso':'各向同性原子位移参数，单位 Å²，取非负值。与统一展宽须留意相关性。'
                 }.get(k.split('.')[-1],'单击第一列勾选精修，取消勾选后固定。双击数值编辑，支持小数和分数。')
        say(self.which,title)
        say(self.description,tip)
        self.link.SetLabel('编辑关联' if tie and not lock else '设置关联')
        self.link.Enable(not lock)
        self.link.Refresh()

    def cursor(self,event):
        if not self.guard and 0<=event.GetRow()<len(self.keys):
            self.selection(self.keys[event.GetRow()])
        event.Skip()

    def remember(self):
        form=(self.loss.Selection,self.calls.Value,self.budget.Value,self.exclude.Value)
        self.history.append((deepcopy(self.cfg),self.pid,self.group,dict(self.bad),form))
        self.history=self.history[-24:]
        self.undo_button.Enable()

    def undo(self):
        self.flush()
        if not self.history:
            return
        self.cfg,pid,self.group,self.bad,form=self.history.pop()
        self.reload(pid)
        self.loss.SetSelection(form[0])
        for field,value in zip((self.calls,self.budget,self.exclude),form[1:]):
            field.ChangeValue(value)

    def click(self,event):
        if event.GetCol()!=0:
            event.Skip()
            return
        self.flush()
        r=event.GetRow()
        self.grid.SetGridCursor(r,0)
        self.toggle(r)

    def double(self,event):
        if event.GetCol()==7:
            self.grid.SetGridCursor(event.GetRow(),7)
            if self.link.IsEnabled():
                wx.CallAfter(self.connect)
        elif event.GetCol()!=0:
            event.Skip()

    def keys_down(self,event):
        if self.key and self.grid.GetGridCursorCol()==0 and event.KeyCode==wx.WXK_SPACE:
            self.toggle(self.grid.GetGridCursorRow())
        else:
            event.Skip()

    def hotkey(self,event):
        if event.KeyCode in (wx.WXK_F5,wx.WXK_F9):
            self.finish('preview' if event.KeyCode==wx.WXK_F5 else 'refine')
        elif event.ControlDown() and event.KeyCode==ord('Z') and not isinstance(wx.Window.FindFocus(),wx.TextCtrl):
            self.undo()
        else:
            event.Skip()

    def toggle(self,r):
        p=self.cfg['params'][self.keys[r]]
        if editable(p):
            self.remember()
            p['free']=not p['free']
            if self.group==4:
                self.refresh_rows()
            else:
                self.paint_row(r)
                self.count()
        else:
            self.message('此参数受约束，请查看表格下方说明。',True)

    def batch(self,free):
        self.flush()
        affected=[self.cfg['params'][k] for k in self.keys if editable(self.cfg['params'][k])]
        if any(s['free']!=free for s in affected):
            self.remember()
            for s in affected:
                s['free']=free
            self.refresh_rows()

    def change(self,event):
        if self.guard or event.GetCol() not in EDIT:
            return
        r,c=event.GetRow(),event.GetCol()
        k=self.keys[r]
        self.remember()
        raw=self.grid.GetCellValue(r,c)
        try:
            self.cfg['params'][k][EDIT[c]]=number(raw)
            self.bad.pop((k,c),None)
            self.sync()
        except ValueError:
            self.bad[k,c]=raw
        self.paint_row(r)
        for i,key in enumerate(self.keys):
            if self.cfg['params'][key]['tie']:
                self.paint_row(i)
        self.count()

    def sync(self):
        # Every committed relation was checked for cycles by the solver.
        params=self.cfg['params']
        def evaluate(k):
            p=params[k]
            t=p['tie']
            if t:
                p['value']=evaluate(t['source'])*t['factor']+t['offset']
            return p['value']
        for k,p in params.items():
            if p['tie']:
                evaluate(k)

    def collect(self):
        self.flush()
        if self.bad:
            key,col=next(iter(self.bad))
            raise ValueError(f'请校正 {key} 的{HEADERS[col]}。')
        raw=self.calls.Value.strip()
        if not re.fullmatch('[0-9]{1,3}',raw):
            raise ValueError('计算上限应为 5 到 500 的整数。')
        self.cfg.update(loss=['linear','soft_l1'][self.loss.Selection],max_nfev=int(raw),
                        capacity=number(self.budget.Value),exclude=intervals(self.exclude.Value))

    def checked(self):
        self.collect()
        values=manual.validate(self.cfg,self.probe)
        for k,v in values.items():
            self.cfg['params'][k]['value']=v
        return deepcopy(self.cfg)

    def set_tie(self,key,tie):
        self.collect()
        if self.cfg['params'][key]['lock']:
            raise ValueError('空间群与特殊位点约束不可解除。')
        draft=deepcopy(self.cfg)
        draft['params'][key].update(tie=tie,free=False)
        values=manual.validate(draft,self.probe)
        self.remember()
        self.cfg=draft
        for k,value in values.items():
            self.cfg['params'][k]['value']=value
        self.refresh_rows(key)

    def connect(self):
        self.flush()
        if self.key and not self.cfg['params'][self.key]['lock']:
            with TieDialog(self,self.key) as dialog:
                dialog.ShowModal()

    def adopt(self):
        try:
            self.collect()
            updated=manual.adopt(self.cfg,self.trace)
            self.remember()
            self.cfg=updated
            self.sync()
            self.refresh_rows()
        except ValueError as exc:
            self.message(str(exc),True)

    def append_phase(self,cif,name):
        self.collect()
        draft=deepcopy(self.cfg)
        pid=manual.add_phase(draft,cif,name,self.probe)
        self.remember()
        self.cfg=draft
        self.group=0
        self.reload(pid)

    def add_file(self):
        with wx.FileDialog(self,'添加晶相',wildcard='晶体结构 (*.cif)|*.cif',style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal()!=wx.ID_OK:
                return
            path=Path(d.GetPath())
        try:
            import cif40
            source=cif40.read(path,parent=self)
            if source is not None:self.append_phase(source,path.name)
        except (ValueError,OSError) as exc:
            self.message(str(exc),True)

    def remove(self):
        try:
            self.collect()
            draft=deepcopy(self.cfg)
            manual.remove_phase(draft,self.pid)
            self.remember()
            self.cfg=draft
            self.group=0
            self.reload()
        except ValueError as exc:
            self.message(str(exc),True)

    def import_cfg(self,cfg):
        draft=deepcopy(cfg)
        values=manual.validate(draft,self.probe)
        for k,v in values.items():
            draft['params'][k]['value']=v
        self.flush()
        self.remember()
        self.cfg=draft
        self.bad={}
        self.group=0
        self.reload()

    def load_file(self):
        with wx.FileDialog(self,'导入人工精修模型',wildcard='模型参数 (*.json)|*.json',style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal()!=wx.ID_OK:
                return
            try:
                raw=P.read_json(d.GetPath())
                raw=raw.get('config',raw) if isinstance(raw,dict) else raw
                self.import_cfg(raw)
                self.message('已替换手动模型，保留原始单相 CIF。切回常规后可使用原始结构。')
            except (ValueError,OSError,TypeError,KeyError) as exc:
                self.message('导入失败。'+str(exc),True)

    def save_file(self):
        try:
            data=json.dumps(self.checked(),ensure_ascii=False,indent=2,allow_nan=False)
            with wx.FileDialog(self,'导出人工精修模型',defaultFile='manual_config.json',wildcard='模型参数 (*.json)|*.json',
                               style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as d:
                if d.ShowModal()==wx.ID_OK:
                    Path(d.GetPath()).write_text(data+'\n',encoding='utf-8')
                    self.message('已导出各相 CIF、参数、约束及求解设置。')
        except (ValueError,OSError) as exc:
            self.message(str(exc),True)

    def basic(self):
        choice=wx.MessageBox('切回常规后将使用原始单相 CIF。已保存的历史记录会保留，当前手动设置将移除。是否切换？',
                             '切回常规',wx.YES_NO|wx.NO_DEFAULT|wx.ICON_QUESTION,self)
        if choice==wx.YES:
            self.result=None
            self.action='apply'
            self.EndModal(wx.ID_OK)

    def finish(self,action):
        try:
            self.result=self.checked()
        except ValueError as exc:
            message=str(exc)
            failing=next((k for k in self.cfg['params'] if k in message.split()),None)
            if failing:
                pid=failing.split('.')[0]
                for i,p in enumerate(self.cfg['phases']):
                    if p['id']==pid:
                        self.phases.SetSelection(i)
                        self.remove_button.Enable(pid!='p1')
                        break
                if failing not in self.keys:
                    self.select(6)
                row=self.keys.index(failing)
                self.grid.SetGridCursor(row,3)
                self.grid.MakeCellVisible(row,3)
            self.message(str(exc),True)
            return
        self.action=action
        self.EndModal(wx.ID_OK)
