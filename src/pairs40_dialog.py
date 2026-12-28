"""Build site-specific local PDF models from the starting crystal geometry."""
from copy import deepcopy
from collections import defaultdict
import math
import re

import wx
from matplotlib.figure import Figure
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from matplotlib.ticker import MaxNLocator

from curves import observing
import manual
from manual_dialog import number, say, short
import pairs40
import qwindows
from widgets import (ACC, BLUE, DIM, INK, LINE, NAV_BG, NAVY, PALE, WARM, WHITE,
                     Btn, bx, cb, dip, font, line, mid, pad, panel, put, text, vrule)


FIELDS={'center':'中心 r₀','width':'标准差 σ'}
VALUES={'value':'初值 / 固定值','min':'下限','max':'上限'}
GROUP_HELP='选已有组沿用该组的值、上下限及精修状态。也可输入新组名，限 1–32 个英文字母、数字、下划线或短横线。清空解除关联。'
COORD_HELP='A 和 B 是非对称单元位点。重数为每晶胞无向配对数。配位为以 A 或 B 为中心，按邻位占位率加权的期望近邻数，未计互斥或有序。'


def site_key(item):
    return item['phase'],*sorted((item['a'],item['b']))


def shell_key(row):
    return row['phase'],row['a'],row['b'],row['d']


def label(item):
    return f"{item['phase']}   {item['a']}–{item['b']}"


def positions(rows):
    return '、'.join(f"{r['d']:.5f}" for r in rows)


def textbox(w,name,width=60,hint='',enter=None):
    ctrl=wx.TextCtrl(w,size=dip(w,(width,27)),name=name,style=wx.TE_PROCESS_ENTER if enter else 0)
    ctrl.SetFont(font(10,False,'Arial'))
    ctrl.SetToolTip(hint or name)
    if enter:
        ctrl.Bind(wx.EVT_TEXT_ENTER,lambda e:enter())
    return ctrl


def read(ctrl):
    if hasattr(ctrl,'original') and ctrl.Value==ctrl.original[0]:
        return ctrl.original[1]
    try:
        return number(ctrl.Value)
    except ValueError as exc:
        raise ValueError(ctrl.Name+'    '+str(exc)) from exc


def display(ctrl,value):
    # Keep binary precision when a compact display value is left untouched.
    shown=f'{value:.10g}' if value is not None else ''
    ctrl.original=(shown,value)
    ctrl.ChangeValue(shown)


class Table(wx.ListCtrl):
    """Virtual rows keep large low-symmetry catalogs responsive."""
    def __init__(self,w,name,columns,single=False):
        style=wx.LC_REPORT|wx.LC_VIRTUAL|wx.LC_HRULES|wx.BORDER_SIMPLE
        super().__init__(w,style=style|(wx.LC_SINGLE_SEL if single else 0),name=name)
        self.SetFont(font(9))
        self.SetMinSize(dip(w,(150,78)))
        self.columns=columns
        self.rows=[]
        for i,(title,width) in enumerate(columns):
            self.InsertColumn(i,title,width=dip(w,width))
        self.Bind(wx.EVT_SIZE,self.fit_columns)

    def fit_columns(self,event):
        event.Skip()
        total=sum(width for _,width in self.columns)
        scale=max(dip(self,total),self.ClientSize.width-dip(self,18))/total
        for i,(_,width) in enumerate(self.columns):
            self.SetColumnWidth(i,int(width*scale))

    def OnGetItemText(self,i,j):
        return self.rows[i][j] if 0<=i<len(self.rows) else ''

    def replace(self,rows,selected=()):
        self.Freeze()
        try:
            self.SetItemState(-1,0,wx.LIST_STATE_SELECTED)
            self.rows=rows
            self.SetItemCount(len(rows))
            for i in selected:
                self.Select(i)
            if selected:
                self.EnsureVisible(selected[0])
            self.Refresh()
        finally:
            self.Thaw()

    def selection(self):
        i=self.GetFirstSelected()
        while i>=0:
            yield i
            i=self.GetNextSelected(i)


class PairsDialog(wx.Dialog):
    """Edit a detached list. Apply the entire model only after solver validation."""
    def __init__(self,parent,g,cfg):
        super().__init__(parent,title='Kailong PDF    局域原子对',
                         style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER|wx.MAXIMIZE_BOX)
        self.g=g
        self.cfg=cfg
        self.rules=deepcopy(cfg.get('pairs',[]))
        self.view_rules=self.rules
        self.result=None
        self.current=-1
        self.busy=True
        self.sort_col=2
        self.reverse=False
        self.all_rows=[]
        self.visible=[]
        self.pick_pending=False
        self.cache=None
        self.by_site=defaultdict(list)
        self.phase_rows=[]
        self.bounds=(.5,5.)
        self.resolution=math.pi/g['settings']['qmax']
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        if parent:
            self.SetIcon(parent.GetIcon())
        root=bx()
        self.SetSizer(root)
        banner=panel(self,NAVY)
        bar=bx(True)
        banner.SetSizer(bar)
        mid(bar,text(banner,'局域原子对',14,True,WHITE),16)
        mid(bar,vrule(banner,'#547583'),2)
        name=short(banner,'#DDEFF1',10)
        say(name,g['title'])
        mid(bar,name,13,1)
        mid(bar,text(banner,'仅改变 PDF 配对    ·    Bragg 保留平均结构',9,True,WHITE),14)
        banner.SetMinSize((-1,dip(self,50)))
        put(root,banner)
        body=bx(True)
        put(root,body,proportion=1)
        self.catalog_panel(body)
        body.Add(vrule(self,height=1),0,wx.EXPAND)
        self.model_panel(body)
        put(root,line(self))
        foot=bx(True)
        mid(foot,Btn(self,'检查配对',self.check,'check','edge',sz=9),3)
        self.info=wx.TextCtrl(self,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE|wx.TE_CHARWRAP)
        self.info.SetFont(font(9))
        self.info.SetMinSize(dip(self,(65,42)))
        self.info.SetBackgroundColour(WHITE)
        mid(foot,self.info,11,1)
        mid(foot,wx.Button(self,wx.ID_CANCEL,'取消',size=dip(self,(66,33))),5)
        mid(foot,Btn(self,'应用到联合模型',self.finish,'check','main',h=35),3)
        root.Add(foot,0,wx.EXPAND|wx.ALL,dip(self,9))
        area=wx.Display(0).GetClientArea()
        self.SetMinSize((min(dip(self,1030),area.width-18),min(dip(self,646),area.height-18)))
        self.SetSize(min(dip(self,1240),area.width-24),min(dip(self,824),area.height-24))
        self.CentreOnParent()
        self.Layout()
        self.busy=False
        self.scan()
        self.show_model(0 if self.rules else -1)

    def catalog_panel(self,body):
        w=panel(self)
        body.Add(w,1,wx.EXPAND)
        wrapper=bx()
        w.SetSizer(wrapper)
        col=bx()
        wrapper.Add(col,1,wx.EXPAND|wx.ALL,dip(w,14))
        row=bx(True)
        mid(row,text(w,'结构中的配位壳',11,True))
        self.count=short(w,ACC,9,True)
        mid(row,self.count,8,1)
        self.first=cb(w,'每对最近壳',False,self.filter_rows)
        self.first.SetToolTip('保留所选范围内各相每对独立位点的最近配位壳。')
        mid(row,self.first,4)
        self.available=cb(w,'仅未加入',False,self.filter_rows)
        mid(row,self.available)
        put(col,row)
        pad(col,w,10)
        row=bx(True)
        self.phases=[p['id'] for p in self.cfg['manual']['phases']]
        self.phase=wx.Choice(w,choices=['全部晶相']+[p['id']+'   '+p['name'] for p in self.cfg['manual']['phases']],
                             size=dip(w,(100,27)),name='晶相')
        self.phase.SetSelection(0)
        self.phase.Bind(wx.EVT_CHOICE,self.change_phase)
        mid(row,self.phase,0,1)
        mid(row,text(w,'距离 (Å)',9,True),8)
        self.low=textbox(w,'搜索下限',57,enter=self.scan)
        self.high=textbox(w,'搜索上限',57,enter=self.scan)
        self.low.ChangeValue('0.5')
        self.high.ChangeValue('5')
        mid(row,self.low)
        mid(row,text(w,'–',10,False,DIM),4)
        mid(row,self.high)
        pad(row,w,8)
        mid(row,Btn(w,'搜索',self.scan,'zoom','edge','输入新的距离范围后按回车或点此搜索',h=28,sz=9))
        put(col,row)
        pad(col,w,8)
        row=bx(True)
        self.filters=[]
        for i,name in enumerate(('元素 A','元素 B','位点 A','位点 B')):
            ctrl=wx.Choice(w,size=dip(w,(75,27)),name=name)
            ctrl.SetToolTip('按两端元素与位点筛选，自动匹配 A–B 或 B–A。')
            ctrl.Bind(wx.EVT_CHOICE,self.filter_rows)
            self.filters.append(ctrl)
            mid(row,ctrl,0,1)
            pad(row,w,6)
        mid(row,Btn(w,'重置',self.reset,kind='link',h=27,sz=9))
        put(col,row)
        pad(col,w,10)
        self.candidates=Table(w,'候选配位壳',[('相',38),('位点 A–B',104),('距离 Å ↑',81),('重数',54),('配位 A / B',90),('分配',68)])
        self.candidates.SetToolTip(COORD_HELP+'\n单击表头排序。按住 Ctrl 或 Shift 多选，双击单行直接加入。')
        self.candidates.Bind(wx.EVT_LIST_COL_CLICK,self.sort)
        self.candidates.Bind(wx.EVT_LIST_ITEM_SELECTED,self.queue_pick)
        self.candidates.Bind(wx.EVT_LIST_ITEM_DESELECTED,self.queue_pick)
        self.candidates.Bind(wx.EVT_LIST_ITEM_ACTIVATED,lambda e:self.add())
        put(col,self.candidates,proportion=3)
        pad(col,w,9)
        row=bx(True)
        self.geometry=short(w,INK,9,True)
        mid(row,self.geometry,0,1)
        self.add_button=Btn(w,'加入所选壳',self.add,'add','main','多选时每壳独立加入，默认不共享参数。',h=32,sz=9)
        mid(row,self.add_button,2)
        put(col,row)
        self.near=short(w,DIM)
        pad(col,w,5)
        put(col,self.near)
        pad(col,w,12)
        put(col,line(w))
        pad(col,w,10)
        row=bx(True)
        mid(row,text(w,'输入 '+qwindows.scope(self.g),10,True,BLUE))
        mid(row,text(w,'原始距离',9,True,WARM),12)
        mid(row,text(w,'模型中心',9,True,ACC))
        row.AddStretchSpacer()
        mid(row,text(w,f'π / Qmax ≈ {self.resolution:.3f} Å',9,False,DIM))
        put(col,row)
        self.figure=Figure(figsize=(5,1.8),dpi=96)
        self.canvas=FigureCanvasWxAgg(w,-1,self.figure)
        self.canvas.SetMinSize(dip(w,(90,94)))
        self.canvas.SetToolTip('灰色刻度对应筛选后的配位壳。单击图中任一距离可定位最近的候选壳。\n输入曲线为全部原子对的叠加，标记只表示距离。')
        self.canvas.mpl_connect('button_press_event',self.pick_plot)
        self.axes=self.figure.add_subplot()
        self.figure.subplots_adjust(left=.12,right=.963,bottom=.235,top=.92)
        put(col,self.canvas,proportion=2)
        pad(col,w,3)
        put(col,text(w,'r (Å)     ·     点击曲线定位最近壳，灰色短线标出候选距离',9,False,DIM,wx.ALIGN_CENTER))
        try:
            self.data=observing(self.g)
        except ValueError:
            self.data=None

    def model_panel(self,body):
        w=panel(self,NAV_BG)
        body.Add(w,1,wx.EXPAND)
        wrapper=bx()
        w.SetSizer(wrapper)
        col=bx()
        wrapper.Add(col,1,wx.EXPAND|wx.ALL,dip(w,14))
        row=bx(True)
        mid(row,text(w,'局域模型',11,True))
        self.total=short(w,ACC,9,True)
        mid(row,self.total,9,1)
        self.remove=Btn(w,'移除本条',self.delete,kind='edge',h=28,sz=9)
        mid(row,self.remove)
        put(col,row)
        pad(col,w,8)
        self.model=Table(w,'已选规则',[('#',33),('相与位点',117),('原始 d',84),('中心 r₀',77),('标准差 σ',76),('共享组',72)],True)
        self.model.SetToolTip('距离和标准差单位均为 Å，后缀 * 表示精修。选中行可编辑，按 Delete 移除。')
        self.model.Bind(wx.EVT_LIST_ITEM_SELECTED,self.choose)
        self.model.Bind(wx.EVT_KEY_DOWN,self.model_key)
        put(col,self.model,proportion=1)
        pad(col,w,7)
        put(col,text(w,'* 参与精修    ·    每条规则仅匹配指定晶相与位点，按初始结构锁定配对',9,False,DIM))
        pad(col,w,13)
        put(col,line(w))
        pad(col,w,9)
        row=bx(True)
        self.title=short(w,INK,10,True)
        mid(row,self.title,0,1)
        self.restore=Btn(w,'还原本行',self.restore_current,'undo','link','放弃本行尚未切换或应用的修改',h=27,sz=9)
        mid(row,self.restore,5)
        self.exclude=cb(w,'排除此壳',False,self.exclusion)
        self.exclude.SetToolTip('用于互斥位点。排除本条匹配的局域 PDF 配对，停止精修并解除参数关联。')
        mid(row,self.exclude)
        put(col,row)
        pad(col,w,8)
        row=bx(True)
        mid(row,text(w,'选壳区间 (Å)',9,True))
        mid(row,text(w,'[',11,True,DIM),6)
        self.lo=textbox(w,'选壳下限',78,'包含下限。仅用于确定初始结构中哪些距离归入此条。')
        self.hi=textbox(w,'选壳上限',78,'不含上限。修改后请查看下方匹配结果。')
        for ctrl in (self.lo,self.hi):
            ctrl.Bind(wx.EVT_TEXT,self.preview)
        mid(row,self.lo,0,1)
        mid(row,text(w,',',11,True,DIM),5)
        mid(row,self.hi,0,1)
        mid(row,text(w,')',11,True,DIM),6)
        mid(row,text(w,'含下限，不含上限',9,False,DIM))
        put(col,row)
        pad(col,w,7)
        self.matched=short(w,ACC,9,True)
        put(col,self.matched)
        pad(col,w,12)
        grid=wx.FlexGridSizer(cols=6,hgap=dip(w,7),vgap=dip(w,8))
        for j,t in enumerate(('精修','参数 (Å)',*VALUES.values(),'共享组')):
            grid.Add(text(w,t,9,True,DIM,wx.ALIGN_CENTER),0,wx.EXPAND)
            if j>=2:
                grid.AddGrowableCol(j,4 if j in (2,5) else 3)
        self.fields={}
        for key,title in FIELDS.items():
            free=wx.CheckBox(w,name='精修 '+title)
            free.SetToolTip('勾选参与精修，取消勾选固定在当前值。')
            free.Bind(wx.EVT_CHECKBOX,self.preview)
            grid.Add(free,0,wx.ALIGN_CENTER)
            grid.Add(text(w,title,9,True),0,wx.ALIGN_CENTER_VERTICAL)
            fields=self.fields[key]={'free':free}
            for k,t in VALUES.items():
                ctl=fields[k]=textbox(w,title+' '+t,52)
                ctl.Bind(wx.EVT_TEXT,self.preview)
                grid.Add(ctl,0,wx.EXPAND)
            link=fields['link']=wx.ComboBox(w,size=dip(w,(78,27)),name=title+' 共享组',style=wx.CB_DROPDOWN)
            link.SetToolTip(GROUP_HELP)
            link.Bind(wx.EVT_COMBOBOX,lambda e,key=key:self.join_group(key))
            link.Bind(wx.EVT_KILL_FOCUS,lambda e,key=key:self.join_group(key,e))
            link.Bind(wx.EVT_TEXT,self.preview)
            grid.Add(link,0,wx.EXPAND)
        put(col,grid)
        pad(col,w,11)
        self.link_note=short(w,ACC,9,True)
        put(col,self.link_note)
        pad(col,w,10)
        put(col,line(w))
        pad(col,w,10)
        for tip in ('同一参数用相同组名可联动。加入已有组会沿用组内设置，清空即解除。',
                    '中心为目标距离。σ 取代该壳的基础峰宽，仪器展宽和微应变另计。',
                    '配位数按邻位占位率加权。距离接近的壳可能在有限 Q 范围内重叠。'):
            note=short(w,DIM)
            say(note,tip)
            put(col,note)
            pad(col,w,4)

    def message(self,value,warn=False):
        self.warning=warn
        self.info.SetForegroundColour(WARM if warn else DIM)
        self.info.ChangeValue(value)
        self.info.ShowPosition(0)
        self.info.SetToolTip(value)

    def ensure_catalog(self,limit):
        limit=min(50.,limit)
        if self.cache is not None and limit<=self.cache:
            return
        with wx.BusyCursor():
            rows=pairs40.catalog(self.g,self.cfg,.2,limit)
        self.by_site.clear()
        for row in rows:
            self.by_site[site_key(row)].append(row)
        self.cache=limit
        self.all_rows=rows

    def scan(self):
        try:
            low,high=read(self.low),read(self.high)
            if not .2<=low<high<=50:
                raise ValueError('搜索距离应满足 0.2 ≤ 下限 < 上限 ≤ 50 Å。')
            self.ensure_catalog(max([high+min(.5,self.resolution)]+[rule['hi'] for rule in self.rules]))
        except ValueError as exc:
            self.message(str(exc),True)
            return
        self.bounds=(low,high)
        self.change_phase()
        self.message('单击表头排序。双击加入一壳，或按住 Ctrl / Shift 多选后加入。每个壳默认独立。')

    def reset(self):
        self.low.ChangeValue('0.5')
        self.high.ChangeValue('5')
        self.phase.SetSelection(0)
        self.first.SetValue(False)
        self.available.SetValue(False)
        for ctl in self.filters:
            if ctl.Count:
                ctl.SetSelection(0)
        self.scan()

    def change_phase(self,event=None):
        phase=self.phases[self.phase.Selection-1] if self.phase.Selection>0 else None
        self.phase_rows=[row for row in self.all_rows if (not phase or row['phase']==phase)
                         and self.bounds[0]<=row['d']<=self.bounds[1]]
        elements=sorted({r[k] for r in self.phase_rows for k in ('ea','eb')})
        sites=sorted({r[k] for r in self.phase_rows for k in ('a','b')})
        for ctl,values in zip(self.filters,(elements,elements,sites,sites)):
            old=ctl.StringSelection
            ctl.SetItems([ctl.Name]+values)
            ctl.SetSelection(values.index(old)+1 if old in values else 0)
        self.filter_rows()

    def sort(self,event):
        col=event.GetColumn()
        self.reverse=col==self.sort_col and not self.reverse
        self.sort_col=col
        for i,(title,_) in enumerate(self.candidates.columns):
            head=self.candidates.GetColumn(i)
            arrow=(' ↓' if self.reverse else ' ↑') if i==col else ''
            head.SetText(title.rstrip(' ↑')+arrow)
            self.candidates.SetColumn(i,head)
        self.filter_rows(keep=True)

    def matching(self,rule):
        return [r for r in self.by_site.get(site_key(rule),()) if rule['lo']<=r['d']<rule['hi']]

    def owners(self,rules):
        return {shell_key(row):i for i,rule in enumerate(rules) for row in self.matching(rule)}

    def filter_rows(self,event=None,keep=False):
        if self.busy:
            return
        old={shell_key(self.visible[i]) for i in self.candidates.selection()} if keep else set()
        ea,eb,a,b=[ctl.StringSelection if ctl.Selection>0 else '' for ctl in self.filters]
        def accepts(row,left,right):
            return ((not ea or row['e'+left]==ea) and (not eb or row['e'+right]==eb)
                    and (not a or row[left]==a) and (not b or row[right]==b))
        self.assigned=self.owners(self.view_rules)
        rows=[]
        seen=set()
        for row in self.phase_rows:
            if not (accepts(row,'a','b') or accepts(row,'b','a')):
                continue
            if self.first.Value:
                key=site_key(row)
                if key in seen:
                    continue
                seen.add(key)
            if self.available.Value and shell_key(row) in self.assigned:
                continue
            rows.append(row)
        def key(r):
            return (r['phase'],(r['a'],r['b']),r['d'],r['mult'],(r['coord_a'],r['coord_b']),
                    self.assigned.get(shell_key(r),-1))[self.sort_col]
        rows.sort(key=key,reverse=self.reverse)
        self.visible=rows
        selected=[i for i,r in enumerate(rows) if shell_key(r) in old]
        if not selected and rows:
            selected=[0]
        data=[]
        for r in rows:
            i=self.assigned.get(shell_key(r))
            status='—' if i is None else ('排除 ' if self.view_rules[i].get('exclude') else '#')+str(i+1)
            data.append((r['phase'],r['a']+'–'+r['b'],f"{r['d']:.5f}",str(r['mult']),
                         f"{r['coord_a']:.3g} / {r['coord_b']:.3g}",status))
        self.busy=True
        self.candidates.replace(data,selected)
        self.busy=False
        say(self.count,f'{len(rows):,} 壳')
        self.pick()

    def queue_pick(self,event):
        if not self.busy and not self.pick_pending:
            self.pick_pending=True
            # A rule change can refresh the selection before the list event drains.
            wx.CallAfter(lambda:self.pick() if self and self.pick_pending else None)

    def pick(self):
        self.pick_pending=False
        if self.busy:
            return
        selected=[self.visible[i] for i in self.candidates.selection()]
        new=[r for r in selected if shell_key(r) not in self.assigned]
        self.add_button.Enable(bool(new))
        if len(selected)==1:
            r=selected[0]
            say(self.geometry,f"{label(r)}     {r['d']:.6f} Å     重数 {r['mult']}     配位 {r['coord_a']:.4g} / {r['coord_b']:.4g}")
            self.geometry.SetToolTip(self.geometry.Label+'\n'+COORD_HELP)
            nearby=[s for s in self.all_rows if abs(r['d']-s['d'])<self.resolution and shell_key(s)!=shell_key(r)]
            nearby.sort(key=lambda s:abs(s['d']-r['d']))
            i=self.assigned.get(shell_key(r))
            note=f'已归入第 {i+1} 条。' if i is not None else ''
            if nearby:
                note+=f"π / Qmax 内另有 {len(nearby)} 壳，最近为 {label(nearby[0])}   {nearby[0]['d']:.5f} Å"
            else:
                note+=f"建议区间  [{r['lo']:.5f}, {r['hi']:.5f}) Å    ·    Ctrl / Shift 多选"
            self.near.SetForegroundColour(WARM if nearby else DIM)
            say(self.near,note)
            if nearby:
                self.near.SetToolTip(note+'\n'+'\n'.join(f"{label(s)}   {s['d']:.6f} Å" for s in nearby[:15]))
        else:
            say(self.geometry,f'已选 {len(selected)} 壳    ·    可加入 {len(new)} 壳' if self.visible else '没有匹配的配位壳')
            self.near.SetForegroundColour(DIM)
            say(self.near,'按住 Ctrl 或 Shift 多选。已分配的壳会跳过。' if self.visible else '请调整晶相、位点或距离范围，或点击“重置”。')
        self.draw(selected,self.view_rules)

    def pick_plot(self,event):
        if event.inaxes!=self.axes or event.button!=1 or not self.visible or event.xdata is None:
            return
        lo,hi=self.axes.get_xlim()
        indices=[j for j,r in enumerate(self.visible) if lo<=r['d']<=hi]
        if not indices:
            self.message('当前图中没有候选壳，请调整左侧距离范围或筛选条件。')
            return
        i=min(indices,key=lambda j:abs(self.visible[j]['d']-event.xdata))
        self.busy=True
        self.candidates.SetItemState(-1,0,wx.LIST_STATE_SELECTED)
        self.candidates.Select(i)
        self.candidates.EnsureVisible(i)
        self.busy=False
        self.pick()

    def draw(self,selected,rules,focus=False):
        ax=self.axes
        ax.clear()
        lo,hi=self.bounds
        centers=[s['center']['value'] for s in rules if not s.get('exclude')]
        if focus and selected:
            ds=[r['d'] for r in selected]
            if not rules[self.current].get('exclude'):
                ds.append(rules[self.current]['center']['value'])
            if min(ds)<lo or max(ds)>hi:
                lo,hi=max(.2,min(ds)-.65),max(ds)+.65
        has_data=False
        if self.data is not None:
            r=self.data['r']
            mask=(r>=lo)&(r<=hi)
            has_data=mask.any()
        if has_data:
            ax.axhline(0,color=LINE,lw=.8)
            ax.plot(r[mask],self.data['obs'][mask],color=BLUE,lw=1.45)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        else:
            ax.text(.5,.5,'此区间没有输入 PDF 数据',ha='center',color=DIM,transform=ax.transAxes,
                    fontfamily='Microsoft YaHei UI')
            ax.set_yticks([])
        for ds,color,height,width,style in (([r['d'] for r in self.visible],DIM,.08,.8,'solid'),
                                             ([r['d'] for r in selected],WARM,1.,1.5,'solid'),
                                             (centers,ACC,.87,1.5,'dashed')):
            if ds:
                ax.vlines(ds,0,height,transform=ax.get_xaxis_transform(),colors=color,lw=width,linestyles=style)
        ax.set_xlim(lo,hi)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.spines[['top','right']].set_visible(False)
        ax.spines[['left','bottom']].set_color('#A2B4BC')
        ax.tick_params(axis='both',labelsize=8.5,colors=DIM,length=3)
        self.canvas.draw_idle()

    def model_key(self,event):
        if event.GetKeyCode()==wx.WXK_DELETE:
            self.delete()
        else:
            event.Skip()

    def choose(self,event):
        index=event.GetIndex()
        if self.busy or index==self.current or not 0<=index<len(self.rules):
            return
        if self.flush():
            self.show_model(index)
        else:
            self.busy=True
            self.model.Select(self.current)
            self.busy=False

    def add(self):
        if not self.flush():
            return
        assigned=self.owners(self.rules)
        selected=[self.visible[i] for i in self.candidates.selection()]
        new=[pairs40.rule(r) for r in selected if shell_key(r) not in assigned]
        if not new:
            self.message('所选壳已经加入。请在右侧修改已有规则，或选择未分配的壳。',True)
            return
        index=len(self.rules)
        self.rules.extend(new)
        self.show_model(index)
        self.message(f'已加入 {len(new)} 条独立规则。切换到其他行会保留当前设置。请核对中心、标准差和精修范围。')

    def delete(self):
        if self.current>=0:
            del self.rules[self.current]
            self.show_model(min(self.current,len(self.rules)-1))
            self.message('已移除本条。点击“取消”可放弃本次窗口中的所有更改。')

    def model_rows(self,rules):
        rows=[]
        for i,rule in enumerate(rules):
            shells=self.matching(rule)
            d=positions(shells) if len(shells)==1 else f'{len(shells)} 壳' if shells else '无匹配'
            def val(key):
                p=rule[key]
                return f"{p['value']:.5g}"+('*' if p['free'] else '')
            links=' / '.join(prefix+p['link'] for prefix,p in (('r·',rule['center']),('σ·',rule['width'])) if p['link'])
            items=('排除','—','—') if rule.get('exclude') else (val('center'),val('width'),links or '—')
            rows.append((str(i+1),label(rule),d,*items))
        return rows

    def show_model(self,index):
        self.current=index
        self.view_rules=self.rules
        self.filter_rows(keep=True)
        self.busy=True
        self.model.replace(self.model_rows(self.rules),[index] if index>=0 else [])
        for ctl in (self.lo,self.hi,self.remove,self.restore,self.exclude):
            ctl.Enable(index>=0)
        self.busy=False
        self.restore_current()

    def set_values(self,key,p):
        fields=self.fields[key]
        fields['free'].SetValue(p['free'] if p else False)
        for name in VALUES:
            display(fields[name],p[name] if p else None)

    def restore_current(self):
        self.busy=True
        rule=self.rules[self.current] if self.current>=0 else None
        say(self.title,f'第 {self.current+1} 条    ·    '+label(rule) if rule else '请先在左侧双击配位壳或多选加入')
        display(self.lo,rule['lo'] if rule else None)
        display(self.hi,rule['hi'] if rule else None)
        self.exclude.SetValue(bool(rule and rule.get('exclude')))
        self.linked={}
        self.paused={}
        for key,fields in self.fields.items():
            self.set_values(key,rule[key] if rule else None)
            link=fields['link']
            groups=sorted({r[key]['link'] for r in self.rules if r[key]['link']})
            link.SetItems(['']+groups)
            self.linked[key]=rule[key]['link'] if rule else ''
            link.ChangeValue(self.linked[key])
        self.busy=False
        self.exclusion()

    def exclusion(self):
        enabled=self.current>=0 and not self.exclude.Value
        for key,fields in self.fields.items():
            if self.exclude.Value:
                self.paused[key]=(fields['free'].Value,fields['link'].Value)
                fields['free'].SetValue(False)
                fields['link'].ChangeValue('')
            elif key in self.paused:
                free,link=self.paused.pop(key)
                fields['free'].SetValue(free)
                fields['link'].ChangeValue(link)
            for ctl in fields.values():
                ctl.Enable(enabled)
        self.preview()

    def source(self,key,name):
        if name:
            return next((i for i,r in enumerate(self.rules) if i!=self.current and r[key]['link']==name),None)

    def join_group(self,key,event=None):
        if event is not None:
            event.Skip()
        if self.busy or self.current<0 or self.IsBeingDeleted() or self.exclude.Value:
            return
        name=self.fields[key]['link'].Value.strip()
        if name==self.linked[key]:
            return
        i=self.source(key,name)
        if i is not None:
            self.set_values(key,self.rules[i][key])
        self.linked[key]=name
        self.preview()

    def draft(self):
        rows=deepcopy(self.rules)
        if self.current<0:
            return rows,''
        item=rows[self.current]
        item.update(lo=read(self.lo),hi=read(self.hi))
        if not .2<=item['lo']<item['hi']<=50.00001:
            raise ValueError('选壳区间应在 0.2–50 Å 内，且下限小于上限。')
        if self.exclude.Value or 'exclude' in item:
            item['exclude']=self.exclude.Value
        notes=[]
        for key,fields in self.fields.items():
            spec=item[key]
            if self.exclude.Value:
                spec.update(link='',free=False)
                continue
            name=fields['link'].Value.strip()
            if not re.fullmatch('[a-zA-Z0-9_-]{0,32}',name):
                raise ValueError('组名限 1–32 个英文字母、数字、下划线或短横线。')
            i=self.source(key,name)
            if i is not None and name!=self.linked[key]:
                spec.update(rows[i][key])
                notes.append(f'{FIELDS[key]} 将沿用第 {i+1} 条')
                continue
            spec.update({col:read(fields[col]) for col in VALUES})
            spec.update(link=name,free=fields['free'].Value)
            if not 0<spec['min']<spec['max'] or not spec['min']<=spec['value']<=spec['max']:
                raise ValueError(FIELDS[key]+' 需满足 0 < 下限 ≤ 当前值 ≤ 上限，且上下限不同。')
            if name:
                peers=[r for j,r in enumerate(rows) if j!=self.current and r[key]['link']==name]
                for peer in peers:
                    peer[key].update(spec)
                notes.append(f'{FIELDS[key]} 组 {name}    {len(peers)+1} 条')
        return rows,'    /    '.join(notes)

    def binding(self,rows,strict=False):
        rule=rows[self.current]
        if self.cache is None or self.cache<min(50.,rule['hi']):
            if not strict:
                return [],'区间超过当前目录，点击“检查配对”重新搜索。',True
            self.ensure_catalog(rule['hi'])
        shells=self.matching(rule)
        assigned=self.owners(rows[:self.current]+rows[self.current+1:])
        if not shells:
            raise ValueError('起始结构未匹配此区间，请修改距离或移除本条。')
        for shell in shells:
            if shell_key(shell) in assigned:
                i=assigned[shell_key(shell)]
                n=i+1+(i>=self.current)
                raise ValueError(f"与第 {n} 条重复选中 {shell['d']:.6f} Å 壳，请调整区间。")
        if len(shells)==1:
            r=shells[0]
            return shells,f"原始距离 {r['d']:.7g} Å    ·    重数 {r['mult']}    ·    配位 A / B   {r['coord_a']:.4g} / {r['coord_b']:.4g}",False
        action='全部排除' if rule.get('exclude') else '共用同一绝对中心和 σ'
        return shells,f'{len(shells)} 壳将{action}    ·    {positions(shells)} Å',True

    def preview(self,event=None):
        if self.busy:
            return
        for fields in self.fields.values():
            free=fields['free'].Value and fields['free'].IsEnabled()
            fields['value'].SetBackgroundColour(PALE if free else WHITE)
            fields['value'].Refresh()
        try:
            rows,groups=self.draft()
            table,_=pairs40.parameter_table(dict(pairs=rows))
            nfree=sum(s['free'] for s in table.values())
            say(self.total,f'{len(rows)} 条规则    ·    {nfree} 个独立精修参数')
            if self.current<0:
                say(self.matched,'搜索区间只筛选候选壳，不改变主窗口的拟合范围。')
                say(self.link_note,'中心和宽度可分别精修或固定，留空组名可独立设置。')
                return
            self.model.rows=self.model_rows(rows)
            self.model.Refresh()
            if self.exclude.Value:
                groups='排除选中配对，自动固定两个参数并解除关联。'
            say(self.link_note,groups or '当前参数独立。选择已有组，或输入新组名。')
            self.link_note.SetToolTip(self.link_note.Label+'\n'+GROUP_HELP)
            shells,detail,warn=self.binding(rows)
            changed=any(self.view_rules[self.current].get(k)!=rows[self.current].get(k) for k in ('lo','hi','exclude'))
            self.view_rules=rows
            if changed:
                self.filter_rows(keep=True)
            self.draw(shells,rows,focus=True)
            if self.warning:
                self.message('选择其他行会保留当前设置。点击“检查配对”可核对全部规则。')
        except ValueError as exc:
            detail,warn=str(exc),True
        self.matched.SetForegroundColour(WARM if warn else ACC)
        say(self.matched,detail)

    def flush(self):
        try:
            rows,_=self.draft()
            if self.current>=0:
                self.binding(rows,strict=True)
        except ValueError as exc:
            self.message(str(exc),True)
            return False
        self.rules=rows
        return True

    def check(self):
        if not self.flush():
            return False
        try:
            cfg=dict(self.cfg,pairs=self.rules)
            matched=pairs40.validate(self.g,cfg)
            if cfg.get('order'):
                pairs40.check_order(self.g,cfg,manual.Parameters(cfg['manual'],self.g['probe']))
        except ValueError as exc:
            self.message(str(exc),True)
            return False
        self.show_model(self.current)
        n=sum(map(len,matched))
        self.message(f'检查通过    {len(matched)} 条规则匹配 {n} 个壳。请在联合精修窗口预览完整 PDF。')
        return True

    def finish(self):
        if self.check():
            self.result=deepcopy(self.rules)
            self.EndModal(wx.ID_OK)


class OrderRow(wx.Panel):
    """A mixed sublattice, or a persisted shell whose interval must be kept."""
    def __init__(self,parent,rule,option,active):
        super().__init__(parent)
        self.SetBackgroundColour(NAV_BG)
        self.rule=rule
        self.option=option
        wrap=bx()
        self.SetSizer(wrap)
        col=bx()
        wrap.Add(col,0,wx.EXPAND|wx.ALL,dip(self,11))
        top=bx(True)
        self.enabled=cb(self,'启用',active,self.update)
        mid(top,self.enabled)
        title=short(self,INK,10,True)
        sites=' / '.join(rule['sites'])
        shell=f"[{rule['lo']:.7g}, {rule['hi']:.7g}) Å"
        if option:
            ref=option['rule']
            sites='    '.join(f'{k}  {x:.3%}'.replace('.000%','%') for k,x in zip(ref['sites'],option['fractions']))
            first=all(rule[k]==ref[k] for k in ('lo','hi'))
            shell=(f"第一近邻 {option['d']:.5g} Å    " if first else '已有自定义区间    ')+shell
        say(title,rule['phase']+'    ·    '+sites)
        mid(top,title,10,1)
        mid(top,text(self,shell,9,True,DIM))
        put(col,top)
        pad(col,self,10)
        row=bx(True)
        self.free=cb(self,'精修 α',rule['alpha']['free'],self.update)
        mid(row,self.free)
        self.fields={}
        for key,name in VALUES.items():
            mid(row,text(self,name,9,True,DIM),7)
            ctrl=self.fields[key]=textbox(self,'α '+name,65)
            display(ctrl,rule['alpha'][key])
            ctrl.Bind(wx.EVT_TEXT,self.update)
            mid(row,ctrl,0,1)
        pad(row,self,8)
        self.reset=Btn(self,'物理边界',self.restore,kind='edge',sz=9,h=28,hint='按当前固定占位率恢复允许的最大范围，保留 α 数值')
        mid(row,self.reset)
        put(col,row)
        pad(col,self,8)
        self.note=short(self,ACC)
        put(col,self.note)
        self.update()

    def restore(self):
        for key in ('min','max'):
            display(self.fields[key],self.option['rule']['alpha'][key])
        self.update()

    def checked(self):
        if not self.option:
            raise ValueError('此子晶格已不满足混占条件。请取消勾选“启用”或返回修改晶体结构。')
        alpha={k:read(ctl) for k,ctl in self.fields.items()}
        amin=self.option['rule']['alpha']['min']
        if not amin-1e-10<=alpha['min']<alpha['max']<=1 or not alpha['min']<=alpha['value']<=alpha['max']:
            raise ValueError(f'α 及其上下限应在 [{amin:.8g}, 1] 之内。下限须小于上限，初值应在两者之间。')
        return dict(self.rule,alpha=dict(alpha,free=self.free.Value))

    def update(self,event=None):
        owner=wx.GetTopLevelParent(self)
        if hasattr(owner,'info'):
            owner.reset_message()
        on=self.enabled.Value
        for ctrl in (self.free,self.reset,*self.fields.values()):
            ctrl.Enable(on and self.option is not None)
        self.fields['value'].SetBackgroundColour(PALE if on and self.free.Value else WHITE)
        self.fields['value'].Refresh()
        self.note.SetForegroundColour(ACC if on else DIM)
        try:
            if self.option is None:
                msg='此子晶格已不满足混占条件。取消勾选后应用，可移除这条旧规则。'
                self.note.SetForegroundColour(WARM)
            else:
                ref=self.option['rule']
                a,b=ref['sites'][:2]
                x=self.option['fractions'][1]
                alpha=self.checked()['alpha']['value'] if on else 0.
                msg=(f"物理范围  [{ref['alpha']['min']:.6g}, 1]     ·     以 {a} 为中心，邻位为 {b} 的概率 "
                     f"{x*(1-alpha):.2%}    ·    随机混占 {x:.2%}")
        except ValueError as exc:
            msg=str(exc)
            self.note.SetForegroundColour(WARM)
        say(self.note,msg)


class OrderDialog(wx.Dialog):
    def __init__(self,parent,g,cfg,options):
        super().__init__(parent,title='Kailong PDF    短程有序',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER)
        self.g=g
        self.cfg=cfg
        self.result=None
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        root=bx()
        self.SetSizer(root)
        header=panel(self,NAVY)
        bar=bx(True)
        header.SetSizer(bar)
        mid(bar,text(header,'混占子晶格的短程有序',13,True,WHITE),14)
        bar.AddStretchSpacer()
        mid(bar,text(header,'PDF 配对权重    ·    组成固定',9,True,WHITE),12)
        header.SetMinSize((-1,dip(self,47)))
        put(root,header)
        put(root,text(self,'α = 0 表示随机混占，负值偏好异类近邻，正值偏好同类近邻。取消“精修 α”可固定当前值。',9,False,DIM),13)
        scroll=wx.ScrolledWindow(self,style=wx.VSCROLL|wx.BORDER_NONE)
        scroll.SetBackgroundColour(WHITE)
        scroll.SetScrollRate(0,dip(self,12))
        col=bx()
        scroll.SetSizer(col)
        put(root,scroll,proportion=1)
        def key(rule):
            return rule['phase'],tuple(sorted(rule['sites']))
        existing=cfg.get('order',[])
        available={key(opt['rule']):opt for opt in options}
        used={key(r) for r in existing}
        choices=[(r,available.get(key(r)),True) for r in existing]
        choices.extend((opt['rule'],opt,False) for k,opt in available.items() if k not in used)
        self.rows=[]
        for rule,option,active in choices:
            row=OrderRow(scroll,rule,option,active)
            self.rows.append(row)
            col.Add(row,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,12))
            pad(col,self,9)
        put(root,line(self))
        foot=bx(True)
        self.info=short(self,DIM)
        self.reset_message()
        mid(foot,self.info,5,1)
        mid(foot,wx.Button(self,wx.ID_CANCEL,'取消',size=dip(self,(65,32))),5)
        mid(foot,Btn(self,'应用到联合模型',self.finish,'check','main',h=34),4)
        root.Add(foot,0,wx.EXPAND|wx.ALL,dip(self,10))
        area=wx.Display(0).GetClientArea()
        self.SetMinSize(dip(self,(666,300)))
        self.SetSize(min(dip(self,775),area.width-24),min(dip(self,192+122*min(4,len(choices))),area.height-24))
        self.CentreOnParent()
        self.Layout()
        scroll.FitInside()

    def reset_message(self):
        self.info.SetForegroundColour(DIM)
        say(self.info,'新增规则仅作用于第一近邻。已有的自定义选壳区间保持不变。')

    def finish(self):
        try:
            rows=[r.checked() for r in self.rows if r.enabled.Value]
            pairs40.check_order(self.g,dict(self.cfg,order=rows),manual.Parameters(self.cfg['manual'],self.g['probe']))
        except ValueError as exc:
            self.info.SetForegroundColour(WARM)
            say(self.info,str(exc))
            return
        self.result=deepcopy(rows)
        self.EndModal(wx.ID_OK)
