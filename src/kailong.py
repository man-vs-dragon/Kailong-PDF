"""kailong native PDF workbench. Run with the Python shipped with GSAS-II."""
from pathlib import Path
import os,sys,tempfile,subprocess,traceback,time,ctypes
from copy import deepcopy
import project as P
CACHE=P.cache_dir()
os.environ.setdefault('MPLCONFIGDIR',str(CACHE))
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
if sys.stdout is None:sys.stdout=open(os.devnull,'w',encoding='utf8')
if sys.stderr is None:sys.stderr=open(CACHE/'last-error.log','w',encoding='utf8',buffering=1)
if sys.platform=='win32':
    try:ctypes.windll.user32.SetProcessDpiAwarenessContext(ctypes.c_void_p(-4))
    except Exception:pass
from widgets import *
from inspector import Inspector,trace_info
import qwindows
UI_VERSION=P.VERSION
from curves import Curves,write_csv
PROJECT='kailong 工程 (*.klproj)|*.klproj'
class Drop(wx.FileDropTarget):
    def __init__(self,frame):super().__init__();self.frame=frame
    def OnDropFiles(self,x,y,files):
        if self.frame.task:return False
        if len(files)==1 and files[0].lower().endswith('.klproj'):wx.CallAfter(self.frame.open,Path(files[0]))
        else:wx.CallAfter(self.frame.import_data,files)
        return True
class Main(wx.Frame):
    def __init__(self,path=None):
        super().__init__(None,title='kailong',style=wx.DEFAULT_FRAME_STYLE)
        self.SetFont(font());self.SetBackgroundColour(WHITE)
        ico=P.ROOT/'kailong.ico'
        if ico.is_file():self.SetIcon(wx.Icon(str(ico),wx.BITMAP_TYPE_ICO))
        area=wx.Display(0).GetClientArea()
        self.SetSize(min(self.FromDIP(1490),area.width-16),min(self.FromDIP(925),area.height-16))
        self.SetMinSize((min(dip(self,990),area.width-16),min(dip(self,610),area.height-16)))
        self.Centre();self.task=None;self.timer=wx.Timer(self);self.Bind(wx.EVT_TIMER,self.poll,self.timer)
        self.rebuilding=True;self.saved_path=None;self.dirty=False;self.view='fit';self.data=P.new()
        self.g=None;self.started=None;self.last_progress='';self.logs=[];self.windows=[]
        self.focus_state=None;self.results_open=True
        self.nav_width=dip(self,226);self.dock_width=dip(self,346);self.results_height=dip(self,165)
        self.make_menu()
        self.base=panel(self);stack=bx();self.base.SetSizer(stack)
        self.top=panel(self.base);stack.Add(self.top,0,wx.EXPAND);self.make_top()
        put(stack,line(self.base))
        self.outer=wx.SplitterWindow(self.base,style=wx.SP_LIVE_UPDATE|wx.SP_3DSASH|wx.SP_NOBORDER)
        self.outer.SetBackgroundColour(LINE);stack.Add(self.outer,1,wx.EXPAND)
        self.sidebar=panel(self.outer,NAV_BG)
        self.inner=wx.SplitterWindow(self.outer,style=wx.SP_LIVE_UPDATE|wx.SP_3DSASH|wx.SP_NOBORDER)
        self.inner.SetBackgroundColour(LINE)
        self.center=panel(self.inner)
        self.dock=panel(self.inner);self.make_dock()
        self.make_nav();self.make_center()
        self.outer.SetMinimumPaneSize(dip(self,171));self.outer.SetSashGravity(0)
        self.inner.SetMinimumPaneSize(dip(self,319));self.inner.SetSashGravity(1)
        self.outer.SplitVertically(self.sidebar,self.inner,self.nav_width)
        self.inner.SplitVertically(self.center,self.dock,-self.dock_width)
        for sp in (self.inner,self.outer,self.lower):
            sp.Bind(wx.EVT_SPLITTER_DCLICK,lambda e:e.Veto())
        self.sb=self.CreateStatusBar(2);self.sb.SetStatusWidths([-1,dip(self,219)])
        self.sb.SetFont(font(9));self.SetDropTarget(Drop(self))
        self.Bind(wx.EVT_CLOSE,self.closing)
        self.base.Layout()
        doc=P.new()
        if path is None:
            doc=P.new('Kailong · 合成数据体验')
            doc['groups'].append(P.example())
        self.setdoc(doc,None)
        if path:self.open(Path(path))
        wx.CallAfter(self.layout_reset)
    def layout_reset(self):
        self.focus_state=None;self.focus_btn.active(False);self.focus_btn.SetLabel('专注图谱')
        compact=self.ClientSize.width<=dip(self,1180)
        self.nav_width=dip(self,194 if compact else 226)
        self.dock_width=dip(self,324 if compact else 346)
        self.results_height=dip(self,165 if self.ClientSize.height>dip(self,775) else 132)
        self.set_nav(True);self.set_settings(bool(self.g))
        self.outer.SetSashPosition(self.nav_width)
        if self.inner.IsSplit():self.inner.SetSashPosition(-self.dock_width)
        self.results_open=True;self.layout_results();self.base.Layout()
    def set_nav(self,shown):
        if shown and not self.outer.IsSplit():
            self.sidebar.Show();self.outer.SplitVertically(self.sidebar,self.inner,self.nav_width)
        elif not shown and self.outer.IsSplit():
            self.nav_width=self.sidebar.Size.width;self.outer.Unsplit(self.sidebar)
        self.nav_btn.active(shown)
    def set_settings(self,shown):
        shown=shown and bool(self.g)
        if shown and not self.inner.IsSplit():
            self.dock.Show();self.inner.SplitVertically(self.center,self.dock,-self.dock_width)
        elif not shown and self.inner.IsSplit():
            self.dock_width=self.inner.ClientSize.width-self.inner.GetSashPosition()
            self.inner.Unsplit(self.dock)
        self.dock_btn.active(shown)
    def toggle_nav(self):
        self.end_focus();self.set_nav(not self.outer.IsSplit())
    def toggle_settings(self):
        self.end_focus();self.set_settings(not self.inner.IsSplit())
    def end_focus(self):
        if self.focus_state is not None:self.focus_plot()
    def focus_plot(self):
        if not self.g:return
        if self.focus_state is None:
            self.focus_state=(self.outer.IsSplit(),self.inner.IsSplit(),self.results_open)
            self.set_settings(False);self.set_nav(False);self.results_open=False
        else:
            nav,settings,self.results_open=self.focus_state;self.focus_state=None
            self.set_nav(nav);self.set_settings(settings)
        active=self.focus_state is not None
        self.focus_btn.active(active)
        self.focus_btn.SetLabel('退出专注' if active else '专注图谱')
        self.focus_btn.Refresh();self.layout_results()
    def layout_results(self):
        visible=self.results_open
        if visible:
            if not self.lower.IsSplit():
                self.bottom.Show();self.lower.SplitHorizontally(self.chart,self.bottom,-self.results_height)
            self.lower.SetSashPosition(-self.results_height)
        elif self.lower.IsSplit():
            if self.bottom.Size.height>dip(self,90):self.results_height=self.lower.ClientSize.height-self.lower.GetSashPosition()
            self.lower.Unsplit(self.bottom)
        self.results_btn.Show(not visible and bool(self.g))
        self.center.Layout()
    def remember_results(self,e):
        if self.lower.IsSplit() and self.results_open:
            h=self.lower.ClientSize.height-e.GetSashPosition()
            if h>=dip(self,106):self.results_height=h
        e.Skip()
    def toggle_results(self):
        opening=not self.lower.IsSplit();self.end_focus()
        if not self.g:return
        self.results_open=opening;self.layout_results()
    def make_menu(self):
        self.mb=wx.MenuBar();self.menu_lock=[];self.need_data=[]
        def group(label,actions):
            menu=wx.Menu()
            for act in actions:
                if not act:menu.AppendSeparator();continue
                title,fn=act
                obj=menu.Append(wx.ID_ANY,title)
                if label.startswith(('精修','导出','分析')) or title.startswith(('查看晶体','重命名数据','移除当前','还原图谱','图谱 /','显示或隐藏右','显示或隐藏结果','专注图谱')):
                    self.need_data.append(obj)
                self.Bind(wx.EVT_MENU,lambda e,run=fn:run(),obj)
                if label not in ['帮助(&H)','视图(&V)']:self.menu_lock.append(obj)
            self.mb.Append(menu,label)
        group('工程(&F)',[('新建工程\tCtrl+N',self.new),('打开工程…\tCtrl+O',self.open),None,
            ('保存工程\tCtrl+S',self.save),('工程另存为…\tCtrl+Shift+S',lambda:self.save(True)),('重命名工程',self.rename_project),None,('退出\tAlt+F4',self.Close)])
        group('数据(&D)',[('多源数据导入…\tCtrl+I',self.import_data),('通用 ASE 建模与三维缺陷…\tCtrl+Shift+M',self.model_general),
            ('ASE 建模模板…\tCtrl+M',self.model_ase),None,('添加非晶 Ar 模拟谱',self.add_box),
            ('添加 Ni 模拟谱',self.add_example),('添加 P2 中子模拟谱',self.add_p2),
            ('添加 Ni + Fe 双相模拟谱',self.add_mix),('添加 Ni 联合模拟谱',self.add_joint),None,
            ('查看晶体结构…\tCtrl+K',self.inspect_structure),('重命名数据集…',self.rename),('移除当前数据集…',self.remove)])
        group('分析(&A)',[('高级分析…\tF4',self.open_lab),('多谱联合精修…',lambda:self.open_lab('joint3')),
            ('Mn–O 盲测…',lambda:self.open_lab('split3')),('信息与 Q 区间…',lambda:self.open_lab('info3')),
            ('算术张量几何 ATG…\tShift+F4',lambda:self.open_lab('atg')),None,
            ('P2 中子面内排列…',lambda:self.open_lab('layer')),('第一壳分峰检验…',lambda:self.open_lab('shell')),('贝叶斯采样…',lambda:self.open_lab('bayes')),('超胞精修…',lambda:self.open_lab('fisher'))])
        group('精修(&R)',[('人工精修 · 位点与多相…\tCtrl+R',self.edit_model),None,
            ('局部原子对与配位壳…\tCtrl+L',self.edit_pairs),
            ('Bragg + PDF 联合精修…\tCtrl+J',self.edit_joint),
            ('查看联合结果与历史…\tCtrl+Shift+J',self.joint_results),
            ('从当前 PDF 模型新建联合设置…',lambda:self.edit_joint(fresh=True)),None,
            ('非晶与超胞 · 原子盒精修…\tCtrl+B',self.edit_box),
            ('原子盒结果与历史…\tCtrl+Shift+B',self.box_results),None,
            ('预览初值曲线\tF5',lambda:self.run(True)),('开始精修\tF9',self.run),None,
            ('ATG 精修 · P2 中子…\tShift+F9',lambda:self.open_lab('p2core')),
            ('ASE 微调 CIF · P2…\tCtrl+F9',lambda:self.open_lab('asefit')),None,
            ('采用当前结果作为初值',lambda:self.g and self.inspector.adopt()),('恢复常规精修设置',lambda:self.g and self.inspector.reset()),
            ('恢复上一次计算\tCtrl+Z',self.previous)])
        group('视图(&V)',[('还原图谱范围\tCtrl+0',lambda:self.chart.reset()),('图谱 / 数据表\tCtrl+T',lambda:self.g and self.chart.toggle_table()),
            ('显示或隐藏项目树\tF6',self.toggle_nav),('显示或隐藏右侧面板\tF7',self.toggle_settings),('专注图谱\tF8',self.focus_plot),('显示或隐藏结果区',self.toggle_results),('恢复默认布局',self.layout_reset)])
        group('导出(&E)',[('当前曲线 CSV…\tCtrl+E',lambda:self.export('csv')),('当前图谱 PNG / SVG…',lambda:self.export('image')),('完整计算结果…',lambda:self.export('all'))])
        group('帮助(&H)',[('快速入门\tF1',self.help),('用户操作手册 PDF\tCtrl+F1',self.manual),('方法与验证 PDF',lambda:self.manual('Kailong-PDF.pdf')),('关于 Kailong',self.about)])
        self.SetMenuBar(self.mb)
    def make_top(self):
        w=self.top;w.SetBackgroundColour(NAVY);s=bx(True);w.SetSizer(s);pad(s,self,15)
        ico=P.ROOT/'kailong.ico'
        if ico.is_file():
            img=wx.Icon(str(ico),wx.BITMAP_TYPE_ICO,dip(self,32),dip(self,32))
            logo=wx.Bitmap();logo.CopyFromIcon(img);mid(s,wx.StaticBitmap(w,bitmap=logo))
            pad(s,self,7)
        brand=text(w,'kailong',17,True,WHITE)
        brand.SetFont(font(17,True,'Segoe UI' if sys.platform=='win32' else ''));mid(s,brand)
        def sep():mid(s,vrule(w,'#3C5C6A',22),12)
        def action(lab,fn,ic,hint,wide=0):
            b=Btn(w,lab,fn,ic,'header',hint,width=wide,h=33,sz=10)
            mid(s,b,1);return b
        sep()
        self.busy_btn=[action(lab,fn,ic,hint) for lab,fn,ic,hint in [
            ('新建',self.new,'file','新建空白工程  Ctrl+N'),('打开',self.open,'open','打开 .klproj 工程  Ctrl+O'),
            ('保存',self.save,'save','保存数据、参数和所有计算记录  Ctrl+S')]]
        sep()
        self.busy_btn.append(action('多源导入',self.import_data,'import','读取 X 射线、中子或电子散射数据  Ctrl+I'))
        self.busy_btn.append(action('ASE 建模',self.model_ase,'cube','构建 P2 模型、读取结构或扩胞  Ctrl+M'))
        self.model_btn=action('人工精修',self.edit_model,'tune','晶胞、原子位点、参数关联和多相模型  Ctrl+R')
        self.busy_btn.append(self.model_btn)
        self.lab_btn=action('高级分析',self.open_lab,'plot','第一壳检验、结构精修、误差分析及超胞模拟   F4')
        self.export_btn=action('导出',self.export_popup,'export','导出当前图谱、数据表或整套计算结果')
        s.AddStretchSpacer()
        self.nav_btn=action('',self.toggle_nav,'leftpane','显示或隐藏左侧工程区  F6')
        self.dock_btn=action('',self.toggle_settings,'rightpane','显示或隐藏右侧面板  F7')
        self.focus_btn=action('专注图谱',self.focus_plot,'focus','收起其他区域，再次点击恢复之前的布局  F8')
        sep();action('帮助',self.help,'help','快速入门和快捷键  F1')
        pad(s,self,9);w.SetMinSize((-1,dip(self,55)))
    def make_nav(self):
        w=self.sidebar;s=bx();w.SetSizer(s)
        r=bx(True);mid(r,text(w,'工程数据',11,True),14);r.AddStretchSpacer()
        self.addbtn=Btn(w,'',self.dataset_popup,'add','edge','导入散射数据或添加 Ni 模拟谱',h=27)
        mid(r,self.addbtn,11);s.Add(r,0,wx.EXPAND|wx.TOP|wx.BOTTOM,dip(self,11))
        self.tree=t=wx.TreeCtrl(w,style=wx.TR_DEFAULT_STYLE|wx.TR_HIDE_ROOT|wx.TR_NO_LINES|wx.TR_FULL_ROW_HIGHLIGHT|wx.TR_HAS_BUTTONS|wx.BORDER_NONE)
        t.SetBackgroundColour(w.BackgroundColour);t.SetForegroundColour(INK);t.SetFont(font(10));t.SetIndent(dip(self,14));t.SetSpacing(dip(self,6))
        n=dip(self,17);ht=dip(self,24);images=wx.ImageList(n,ht);self.iconmap={}
        for nm,cl in [('data',ACC),('open',DIM),('wave',BLUE),('check',ACC),('plot',ACC)]:
            im=icon(nm,n,cl).ConvertToImage().Size((n,ht),(0,(ht-n)//2))
            self.iconmap[nm]=images.Add(wx.Bitmap(im))
        t.AssignImageList(images);t.SetMinSize((-1,dip(self,72)))
        t.Bind(wx.EVT_TREE_SEL_CHANGED,self.choose);t.Bind(wx.EVT_TREE_ITEM_ACTIVATED,self.activate)
        t.Bind(wx.EVT_TREE_ITEM_RIGHT_CLICK,self.tree_menu)
        s.Add(t,1,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.BOTTOM,dip(self,6))
        self.analysis_nav=p=panel(w,NAV_BG);col=bx();p.SetSizer(col)
        put(col,line(p))
        col.Add(text(p,'结构精修',11,True),0,wx.LEFT|wx.TOP|wx.BOTTOM,dip(self,10))
        col.Add(Btn(p,'局部原子对',self.edit_pairs,'tune','main','选择不同晶相、位点和配位壳  Ctrl+L',h=34),0,
                wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,10));pad(col,self,4)
        joint=bx(True)
        joint.Add(Btn(p,'Bragg + PDF',self.edit_joint,'','edge','联合精修与微结构参数  Ctrl+J',h=32),1)
        pad(joint,self,4)
        self.joint_btn=Btn(p,'结果',self.joint_results,'','edge','联合结果与历史  Ctrl+Shift+J',width=68,h=32)
        joint.Add(self.joint_btn)
        col.Add(joint,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,10));pad(col,self,3)
        box=bx(True)
        box.Add(Btn(p,'非晶与超胞',self.edit_box,'','edge','原子盒精修  Ctrl+B',h=32),1)
        pad(box,self,4)
        self.box_btn=Btn(p,'结果',self.box_results,'','edge','原子盒结果与历史  Ctrl+Shift+B',width=68,h=32)
        box.Add(self.box_btn)
        col.Add(box,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,10));pad(col,self,4)
        for label,fn,iconname,hint in [('ASE 与三维缺陷',self.model_general,'cube','超胞、取代、缺陷与三维结构  Ctrl+Shift+M'),
                                        ('高级分析',self.open_lab,'wave','贝叶斯、参数辨识度与多谱联合  F4')]:
            col.Add(Btn(p,label,fn,iconname,'nav',hint,h=30),0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,9))
        pad(col,self,9);put(s,p)
        self.crystal_nav=p=panel(w,NAV_BG);col=bx();p.SetSizer(col)
        put(col,line(p));r=bx(True)
        mid(r,text(p,'晶体结构',11,True),13);r.AddStretchSpacer()
        self.structure_sample=text(p,'',9,True,ACC);mid(r,self.structure_sample,13)
        col.Add(r,0,wx.EXPAND|wx.TOP|wx.BOTTOM,dip(self,11))
        r=bx(True)
        self.structure_btn=Btn(p,'三维结构',self.inspect_structure,'cube','edge','旋转晶胞并查看原子坐标  Ctrl+K',h=33)
        r.Add(self.structure_btn,1)
        col.Add(r,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.BOTTOM,dip(self,12));put(s,p)
    def dataset_popup(self):
        self.popup([('多源数据导入…',self.import_data),('ASE 晶体建模…',self.model_ase),('添加 Ni 模拟谱',self.add_example),('添加 P2 中子模拟谱',self.add_p2),('添加 Ni + Fe 双相模拟谱',self.add_mix),('添加 Ni 联合模拟谱',self.add_joint)])
    def make_dock(self):
        w=self.dock;s=bx();w.SetSizer(s)
        self.inspector=Inspector(w,self)
        put(s,self.inspector,proportion=1)
        put(s,line(w))
        self.foot=p=panel(w,'#F5F9FA');box=bx();p.SetSizer(box)
        v=bx();box.Add(v,0,wx.EXPAND|wx.ALL,dip(self,12))
        self.scope=text(p,'',9,False,DIM,wx.ST_ELLIPSIZE_END)
        self.scope.SetMinSize((dip(self,90),-1));put(v,self.scope);pad(v,self,9)
        r=bx(True)
        self.quick=Btn(p,'预览  F5',lambda:self.run(True),'calc','edge','仅计算当前初值对应的曲线，不迭代精修',width=110,h=37)
        self.start=Btn(p,'开始精修  F9',self.run,'play','main','根据右侧勾选的参数精修，保留历史记录',h=37)
        self.gauge=wx.Gauge(p,size=dip(self,(115,9)))
        self.cancel_btn=Btn(p,'停止计算',self.cancel,'stop','stop','取消后保留计算前的结果',h=37)
        mid(r,self.quick);mid(r,self.gauge,0,1);pad(r,self,9)
        mid(r,self.start,0,1);mid(r,self.cancel_btn)
        self.gauge.Hide();self.cancel_btn.Hide()
        put(v,r);put(s,p)
    def make_center(self):
        w=self.center;s=bx();w.SetSizer(s)
        head=bx(True)
        namebox=bx()
        self.heading=text(w,'',14,True,style=wx.ST_ELLIPSIZE_END);self.tag=text(w,'',9,False,DIM,wx.ST_ELLIPSIZE_END)
        for obj in (self.heading,self.tag):
            obj.SetMinSize((dip(self,50),-1));put(namebox,obj)
        head.Add(namebox,1,wx.ALIGN_CENTER_VERTICAL)
        self.badge=panel(w,PALE);r=bx(True);self.badge.SetSizer(r)
        self.state=text(self.badge,'',9,True,ACC)
        r.Add(self.state,0,wx.ALL,dip(self,5));mid(head,self.badge,6)
        self.rw=text(w,'',14,True,ACC);mid(head,self.rw,4)
        self.results_btn=Btn(w,'结果',self.toggle_results,'expand','edge','展开结果、历史记录和运行日志',h=29,sz=9)
        mid(head,self.results_btn,2);self.results_btn.Hide()
        s.Add(head,0,wx.EXPAND|wx.ALL,dip(self,13));self.headrow=head;self.headline=line(w);put(s,self.headline)
        self.lower=wx.SplitterWindow(w,style=wx.SP_LIVE_UPDATE|wx.SP_3DSASH|wx.SP_NOBORDER)
        self.lower.SetBackgroundColour(LINE);self.chart=Curves(self.lower,self)
        self.bottom=panel(self.lower);bt=bx();self.bottom.SetSizer(bt)
        r=bx(True);pad(r,self,8);self.tabs=[None]*4
        for i,lab,ic in [(0,'结果概览','plot'),(3,'参数明细','table'),(1,'计算历史','history'),(2,'运行日志','tune')]:
            btn=Btn(self.bottom,lab,lambda i=i:self.show_bottom(i),ic,'tab',h=30,sz=9)
            mid(r,btn,1);self.tabs[i]=btn
        r.AddStretchSpacer()
        self.back=Btn(self.bottom,'恢复记录',self.restore,'undo','link',h=27,sz=9)
        mid(r,self.back,2)
        self.collapse_btn=Btn(self.bottom,'',self.toggle_results,'collapse','plain','收起结果区，放大图谱',h=27,sz=9)
        mid(r,self.collapse_btn,5)
        self.bottom.Bind(wx.EVT_SIZE,self.fit_tabs)
        bt.Add(r,0,wx.EXPAND|wx.TOP|wx.BOTTOM,dip(self,4))
        self.info=wx.ListCtrl(self.bottom,style=wx.LC_REPORT|wx.LC_SINGLE_SEL|wx.BORDER_NONE)
        self.info.SetFont(font(9));self.info.SetTextColour(INK)
        self.info.Bind(wx.EVT_KEY_DOWN,self.result_key)
        self.info.Bind(wx.EVT_LIST_ITEM_RIGHT_CLICK,lambda e:self.popup([('复制所选行  Ctrl+C',self.copy_result),('复制整张表',lambda:self.copy_result(True))]))
        self.info.Bind(wx.EVT_SIZE,lambda e:(self.size_cols(),e.Skip()));self.info.Bind(wx.EVT_LIST_ITEM_ACTIVATED,self.item)
        self.info.Bind(wx.EVT_LIST_ITEM_SELECTED,lambda e:self.back.Enable(self.bottom_tab==1 and not self.task))
        self.info.Bind(wx.EVT_LIST_ITEM_DESELECTED,lambda e:self.back.Enable(False))
        self.logbox=wx.TextCtrl(self.bottom,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE)
        self.logbox.SetBackgroundColour('#F6F9FB');self.logbox.SetFont(font(9));self.logbox.SetForegroundColour(INK)
        bt.Add(self.info,1,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,8));bt.Add(self.logbox,1,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,10))
        self.bottom_tab=0
        self.lower.Bind(wx.EVT_SPLITTER_SASH_POS_CHANGED,self.remember_results)
        self.lower.SetMinimumPaneSize(dip(self,107));self.lower.SetSashGravity(1.)
        self.lower.SplitHorizontally(self.chart,self.bottom,-dip(self,155))
        s.Add(self.lower,1,wx.EXPAND)
        self.blank=p=panel(w,'#F6F9FB');bs=bx();p.SetSizer(bs)
        bs.AddStretchSpacer(3)
        for label,size,col in [('开始新的 PDF 分析',18,INK),('拖入散射数据，检查探针、坐标与信号类型。',11,DIM)]:
            bs.Add(text(p,label,size,True if size>12 else False,col),0,wx.ALIGN_CENTER|wx.BOTTOM,dip(self,14))
        for label,ic,fn in [('多源数据导入','import',self.import_data),('载入 Ni 单相模拟谱','cube',self.add_example),('快速入门','open',self.help)]:
            bs.Add(Btn(p,label,fn,ic,'main' if ic=='import' else 'edge',width=224,h=38),0,wx.ALIGN_CENTER|wx.TOP,dip(self,9))
        pad(bs,p,23)
        bs.Add(text(p,'支持 X 射线、中子和电子散射。仅有计数时需先完成强度校正。',9,False,DIM),0,wx.ALIGN_CENTER)
        bs.AddStretchSpacer(4);s.Add(p,1,wx.EXPAND);p.Hide()
    def fit_tabs(self,e=None):
        narrow=self.bottom.ClientSize.width<dip(self,551)
        for b,label,short in zip(self.tabs,['结果概览','计算历史','运行日志','参数明细'],['概览','历史','日志','参数']):
            b.SetLabel(short if narrow else label)
            b.SetMinSize(dip(self,(67 if narrow else 94,30)));b.Refresh()
        self.back.SetLabel('恢复' if narrow else '恢复记录')
        self.back.SetMinSize(dip(self,(58 if narrow else 87,27)));self.back.Refresh()
        self.bottom.Layout()
        if e:e.Skip()
    def coords(self,msg):
        if not self.task:self.sb.SetStatusText(msg or (self.chart.note if self.g else '可拖放工程文件或一对 G(r) 和 CIF 文件'),0)
    def update_title(self):
        label=self.saved_path.stem if self.saved_path else self.data['title']
        self.SetTitle(('•  ' if self.dirty else '')+label+'   —   kailong   |   PDF 精修')
        status='更改尚未保存' if self.dirty else '已保存' if self.saved_path else '新工程'
        self.sb.SetStatusText(status+'     kailong '+UI_VERSION,1)
    def edited(self,error=''):
        self.dirty=True;self.update_title();self.refresh_label()
        if self.view=='sq' and not error:
            try:self.chart.redraw()
            except ValueError as exc:
                self.goto_view('fit');self.coords(str(exc));return
        if not error and self.g and not P.current(self.g) and self.chart.raw:
            q=self.g['settings']
            if self.chart.key!=qwindows.plot_key(self.g):
                self.chart.render()
                if self.chart.key!=qwindows.plot_key(self.g):
                    self.tag.SetLabel('当前区间的有效数据不足，显示上一有效区间的曲线')
                    self.tag.SetForegroundColour(WARM)
        self.coords(error or '设置已更新。按 F5 预览初值曲线，F9 执行精修。')
    def refresh_label(self):
        g=self.g;tr=trace_info(g) if g else {};step=P.current(g)
        pending=P.modified(g);problem=self.inspector.problem
        eligible=bool(g) and not self.task and not problem
        self.quick.Enable(eligible);self.start.Enable(eligible)
        self.model_btn.Enable(eligible)
        self.export_btn.Enable(bool(g) and not self.task)
        for item in self.need_data:
            item.Enable(bool(g) and not (self.task and item in self.menu_lock))
        for b in [self.focus_btn,self.dock_btn]:b.Enable(bool(g))
        self.scope.SetForegroundColour(WARM if problem or pending else DIM)
        if not g:
            self.center.Layout();return
        self.structure_sample.SetLabel(P.PROBES[g.get('probe','xray')])
        count=len(g.get('joint_runs',[]))
        self.joint_btn.Enable(bool(count))
        self.joint_btn.SetLabel('结果 '+str(count) if count else '结果')
        self.joint_btn.Refresh()
        count=len(g.get('box_runs',[]))
        self.box_btn.Enable(bool(count))
        self.box_btn.SetLabel('结果 '+str(count) if count else '结果')
        self.box_btn.Refresh()
        self.crystal_nav.Layout()
        title=tr.get('name',g['title'])
        self.heading.SetLabel(title);self.heading.SetToolTip(title)
        badge='';colour=ACC;warn=False
        if self.view=='sq':
            st='F(Q)    /    '+qwindows.LABELS[g['settings'].get('window','rectangle')]+'    /    数据表可导出加窗前后数值'
        else:
            q=step['settings'] if step else g['settings']
            st=step['mode'] if step else '输入谱'
            st+=f"    Q  {q.get('qmin',.75):g}–{q['qmax']:g} Å⁻¹     r  {q.get('rmin',4):g}–{q.get('rmax',20):g} Å"
            if g['kind']=='single':st+='    '+qwindows.LABELS[q.get('window','rectangle')]+'    '+qwindows.scope(g)
            if not step:badge='待计算'
            elif step['mode']=='仅计算':badge='初值预览'
            elif step['mode']=='固定计算':badge='已固定'
            elif tr.get('manual',{}).get('converged') is False or any('迭代上限' in note for note in tr.get('notes',[])):badge='未收敛';colour=WARM
            elif tr.get('manual',{}).get('bounds'):badge='参数触界';colour=WARM
            elif 'manual' in tr and tr['manual']['rank']<len(tr['manual']['free']):badge='参数秩亏';colour=WARM
            elif tr.get('params',{}).get('触边参数','无')!='无':badge='参数触界';colour=WARM
            elif tr:badge='精修完成'
        if self.task:badge='计算中'
        else:
            if problem:badge='请检查输入';warn=True
            elif pending:badge='待重算';warn=True
            if warn and step and self.view=='fit':st='显示上次结果    /    '+st
        if warn:colour=WARM
        self.tag.SetForegroundColour(WARM if warn else DIM)
        self.tag.SetLabel(st);self.tag.SetToolTip(st)
        self.badge.Show(bool(badge));self.badge.SetBackgroundColour('#FFF0DD' if colour==WARM else PALE)
        self.state.SetLabel(badge);self.state.SetForegroundColour(colour);self.badge.Layout();self.badge.Refresh()
        self.rw.SetForegroundColour(WARM if tr and tr['rw']>30 else ACC)
        self.rw.SetLabel(f"Rw  {tr['rw']:.2f}%" if self.view=='fit' and tr else '')
        self.rw.SetToolTip('全部拟合点的相对残差')
        scope=(f"人工精修 · {len(g['settings']['manual']['phases'])} 相" if 'manual' in g['settings'] else '当前单相数据集')
        msg='计算范围    '+scope
        if problem:msg='请先修正标出的参数'
        elif self.task:msg='正在计算    '+scope
        elif pending:msg='设置已修改    ·    '+scope
        elif not step:msg='检查数据区间后，预览或开始精修'
        self.scope.SetLabel(msg);self.scope.SetToolTip(msg)
        self.foot.Layout();self.center.Layout()
    def setdoc(self,doc,path):
        self.end_focus()
        self.data=doc;self.saved_path=path;self.dirty=False
        self.logs=[];self.view='fit';self.bottom_tab=0
        self.change_group(doc['active']);self.update_title();self.layout_reset()
    def change_group(self,i):
        self.data['active']=i;self.g=self.data['groups'][i] if self.data['groups'] else None
        if not self.g:self.focus_state=None
        self.refresh_tree();self.display()
    def refresh_tree(self):
        self.rebuilding=True;t=self.tree;t.Freeze()
        try:
            t.DeleteAllItems();root=t.AddRoot('工程');self.nodes={}
            def node(parent,label,ic,key,big=False):
                n=t.AppendItem(parent,label,self.iconmap[ic],data=key)
                if big:t.SetItemBold(n,True)
                self.nodes[key]=n;return n
            for i,g in enumerate(self.data['groups']):
                top=node(root,g['title'],'data',(i,'group',0),True)
                node(top,'观测与计算','wave',(i,'fit',0))
                if i==self.data['active']:t.Expand(top)
            if not self.g:node(root,'双击导入数据…','plot',(-1,'new',0))
            self.select_node()
        finally:t.Thaw();self.rebuilding=False
    def select_node(self):
        if not self.g:return
        key=(self.data['active'],'fit',self.g['trace'])
        old=self.rebuilding;self.rebuilding=True
        try:
            if key in self.nodes:
                self.tree.SelectItem(self.nodes[key]);self.tree.EnsureVisible(self.nodes[key])
        finally:self.rebuilding=old
    def sections(self):
        g=self.g
        self.analysis_nav.Show(bool(g));self.crystal_nav.Show(bool(g))
        self.structure_btn.Show(bool(g))
        self.crystal_nav.Layout();self.sidebar.Layout()
        self.dock.Layout()
        self.headrow.ShowItems(bool(g));self.headline.Show(bool(g))
        self.lower.Show(bool(g));self.blank.Show(not g)
        self.layout_results()
    def display(self):
        g=self.g;self.center.Freeze()
        try:
            if not g:self.set_settings(False)
            elif not self.inspector.g and not self.focus_state:self.set_settings(True)
            self.inspector.load(g);self.sections()
            if g:self.chart.select(g,self.view)
            else:self.chart.g=None;self.chart.cols={}
            self.refresh_label();self.show_bottom(self.bottom_tab);self.coords('')
        finally:self.center.Thaw()
    def allowed(self):
        if self.task:return False
        if self.inspector.problem:
            self.end_focus();self.set_settings(True)
            self.inspector.focus_problem();self.coords(self.inspector.problem);return False
        return True
    def goto_view(self,view):
        if not self.g or self.view==view:return
        if view not in ('fit','sq'):return
        if view=='sq' and not self.g.get('spectrum'):return
        if view=='sq' and self.inspector.problem:return self.warn(self.inspector.problem)
        if view=='sq':
            from curves import reciprocal_columns
            try:reciprocal_columns(self.g)
            except ValueError as exc:return self.warn(str(exc))
        self.view=view;self.select_node()
        self.chart.select(self.g,view);self.refresh_label()
    def choose(self,e):
        # On Windows a multi-group tree can issue selection changes during teardown.
        if not self.tree or self.tree.IsBeingDeleted() or self.rebuilding or self.task or not e.Item.IsOk():return
        key=self.tree.GetItemData(e.Item)
        if not key:return
        i,kind,j=key
        if not self.allowed():wx.CallAfter(self.select_node);return
        if kind=='new':return
        if i!=self.data['active']:self.bottom_tab=0;self.logs=[]
        self.data['active']=i;self.g=self.data['groups'][i]
        if kind in ('branch','fit'):self.g['trace']=j
        self.view='fit';self.display()
    def activate(self,e):
        k=self.tree.GetItemData(e.Item)
        if k and k[1]=='new':self.import_data()
        elif k and k[1] in ('branch','group'):self.tree.Toggle(e.Item)
    def tree_menu(self,e):
        item=e.Item
        if not item.IsOk() or self.task:return
        key=self.tree.GetItemData(item)
        if not key or key[1]=='new' or not self.allowed():return
        self.tree.SelectItem(item)
        self.popup([('查看晶体结构…',self.inspect_structure),('重命名数据集…',self.rename),('移除当前数据集…',self.remove)])
    def popup(self,items):
        m=wx.Menu()
        for label,fn in items:
            a=m.Append(wx.ID_ANY,label);m.Bind(wx.EVT_MENU,lambda e,fn=fn:fn(),a)
        self.PopupMenu(m);m.Destroy()
    def edit_model(self):
        if not self.g or not self.allowed():return
        from manual_dialog import ManualDialog
        try:
            with ManualDialog(self,self.g) as dialog:
                if dialog.ShowModal()!=wx.ID_OK:return
                cfg,action=dialog.result,dialog.action
            self.apply_model(cfg,action)
        except Exception as exc:self.warn('无法应用精修模型。\n'+str(exc))
    def apply_model(self,cfg,action='apply'):
        if not self.g or self.task:return
        settings=self.g['settings']
        if cfg is None:settings.pop('manual',None)
        else:settings['manual']=deepcopy(cfg)
        self.end_focus();self.view='fit';self.bottom_tab=0
        self.display();self.edited();self.set_settings(True)
        if action in ('preview','refine'):self.run(action=='preview')
    def edit_pairs(self):
        self.edit_joint(pairs=True)
    def edit_joint(self,cfg=None,fresh=False,pairs=False):
        if not self.g or not self.allowed():return
        from joint_dialog import JointDialog
        import joint35
        try:
            recipe=cfg if cfg is not None else joint35.make(self.g,fresh)
            with JointDialog(self,self.g,recipe) as dialog:
                if pairs:wx.CallAfter(dialog.edit_pairs)
                if dialog.ShowModal()!=wx.ID_OK:return
                recipe,action=dialog.result,dialog.action
            self.apply_joint(recipe,action)
        except Exception as exc:self.warn('无法应用联合设置。\n'+str(exc))
    def apply_joint(self,cfg,action):
        if not self.g or self.task:return
        self.g['joint_config']=deepcopy(cfg)
        self.dirty=True;self.update_title()
        if action=='apply':
            self.coords('联合设置已保存到当前数据集。Ctrl+J 可继续调整或计算。')
            return
        self.end_focus()
        job=P.request(self.g,action=='preview')
        job['joint_config']=cfg
        self.start_job(job)
    def joint_results(self):
        if not self.g or self.task:return
        if not self.g.get('joint_runs'):
            self.coords('此数据集暂无联合结果。请用 Ctrl+J 运行一次预览或精修。')
            return
        from joint_view import JointView
        with JointView(self,self.g) as dialog:
            if dialog.ShowModal()!=wx.ID_OK:return
            recipe=dialog.recipe
        self.edit_joint(recipe)
    def edit_box(self,cfg=None):
        if not self.g or not self.allowed():return
        from box40_dialog import BoxDialog
        try:
            with BoxDialog(self,self.g,cfg) as dialog:
                if dialog.ShowModal()!=wx.ID_OK:return
                cfg=dialog.result
            self.run_box(cfg)
        except Exception as exc:self.warn('原子盒设置有误。\n'+str(exc))
    def run_box(self,cfg):
        if not self.g or self.task:return
        self.end_focus()
        job=P.request(self.g,False)
        job['box_config']=cfg
        self.start_job(job)
    def box_results(self):
        if not self.g or self.task:return
        if not self.g.get('box_runs'):
            self.coords('此数据集暂无原子盒结果。按 Ctrl+B 启动精修。')
            return
        from box40_dialog import BoxResults
        with BoxResults(self,self.g) as dialog:
            if dialog.ShowModal()==wx.ID_OK:wx.CallAfter(self.edit_box,dialog.recipe)
    def inspect_structure(self,phase=None):
        if not self.g:return
        g=self.g;step=P.current(g)
        try:
            cfg=g['settings'].get('manual')
            if cfg:
                from manual import Parameters
                pid=phase or 'p1'
                if not phase and len(cfg['phases'])>1:
                    with wx.SingleChoiceDialog(self,'选择要查看的晶相','晶体结构',
                            [z['id'].upper()+'   '+z['name'] for z in cfg['phases']]) as chooser:
                        if chooser.ShowModal()!=wx.ID_OK:return
                        pid=cfg['phases'][chooser.Selection]['id']
                fitted=step and not P.modified(g)
                if fitted:cif=P.get_artifact(step,f'refined_{pid}.cif')
                else:
                    p=Parameters(cfg,g['probe'])
                    cif=p.crystals[pid].render(pid,p.start)
                name=g['title']+'   '+pid.upper()+('  计算结果' if fitted else '  模型初值')
            else:
                fitted=step and 'manual' not in step['settings']
                cif=P.get_artifact(step,'refined_P1.cif') if fitted else g['cif']
                name=g['title']+('   '+step['mode']+'晶胞' if fitted else '   输入结构')
            from structure_view import show_structure
            view=show_structure(self,cif,name)
            self.windows=[x for x in self.windows if x]+[view]
        except Exception as ex:self.warn('结构读取失败。\n'+str(ex))
    def show_bottom(self,tab):
        self.bottom_tab=tab
        for i,btn in enumerate(self.tabs):btn.active(i==tab)
        self.back.Show(tab==1);self.back.Enable(False);self.info.Show(tab!=2);self.logbox.Show(tab==2)
        self.bottom.Layout()
        if not self.g:return
        step=P.current(self.g);tr=trace_info(self.g)
        if tab==2:
            note=(tr.get('notes',[])+(step['data'].get('notes',[]) if step else []))
            self.logbox.ChangeValue('\n'.join(self.logs[-5:]+note) or '尚未计算。检查右侧的 Q、r 范围后按 F9 开始精修。')
            return
        if tab==3:
            cols=['参数','当前谱结果','估计方式'];weights=[2.25,1.25,2.4]
            vals=[]
            if not tr:vals=[['尚未计算','—','按 F5 预览或按 F9 精修']]
            if tr:
                keys={'晶格比例':'s','σ (Å)':'sigma','Qdamp (Å⁻¹)':'qdamp','尺度':'scale'}
                for name,value in tr['params'].items():
                    k=keys.get(name)
                    how='固定' if k in tr['fixed'] else '解析求解' if k=='scale' else '初值' if k and tr['preview'] else '精修' if k else '结构及拟合信息'
                    if 'manual' in tr:
                        entry=step['settings']['manual']['params'][name]
                        tie=entry['tie']
                        if tie:how=f"{tie['factor']:g} × {tie['source']} {tie['offset']:+g}"
                        elif entry['free']:how='初值' if tr['preview'] else '精修'
                        else:how=entry['lock'] or '固定'
                        if name in tr['manual']['bounds']:how+=' · 触界'
                        if entry['unit']:name+=' ('+entry['unit']+')'
                    vals.append([name,f'{value:.8g}' if isinstance(value,float) else str(value),how])
        elif tab==0:
            if 'manual' in tr:
                m=tr['manual']
                cols=['晶相','自由项','导数秩','训练 Rw','留出 Rw','触边项']
                test='—' if m['rw_holdout'] is None else f"{m['rw_holdout']:.3f}%"
                vals=[[str(len(m['phases'])),str(len(m['free'])),str(m['rank']),f"{m['rw_train']:.3f}%",test,str(len(m['bounds']))]]
                weights=[1,1,1,1.3,1.3,1]
            elif step:
                params=tr['params'];v=tr['values']
                cols=['晶格 a (Å)','配对 σ (Å)','Qdamp','强度尺度','降权点','触边参数']
                vals=[[f"{params['a (Å)']:.6g}",f"{v['sigma']:.5g}",f"{v['qdamp']:.5g}",f"{v['scale']:.5g}",str(params['强降权点数']),params['触边参数']]]
                weights=[1.3,1.35,1.1,1.1,1,1.3]
            else:
                cols=['实验数据','结构文件','状态'];vals=[[self.g['gr_name'],self.g['cif_name'],'待计算']];weights=[2,2,1]
        else:
            cols=['记录','计算时间','类型','Q 上限','当前谱 Rw','状态'];weights=[.64,2.1,1.1,.9,1.15,.78];vals=[]
            if self.g['kind']=='single':
                cols.insert(4,'Q 窗');weights.insert(4,1.25)
            for i,r in reversed(list(enumerate(self.g['runs']))):
                ss=r['data']['series'];j=self.g['trace']
                vals.append([str(i+1),r['when'],r['mode'],str(r['settings']['qmax']),f"{ss[j]['rw']:.2f}%" if j<len(ss) else '—','当前' if i==self.g['selected'] else ''])
                if self.g['kind']=='single':vals[-1].insert(4,qwindows.LABELS[r['settings'].get('window','rectangle')])
        w=self.info;w.Freeze();w.ClearAll()
        self.widths=weights;self.headings=cols
        self.info.SetToolTip(['Ctrl+C 复制结果','双击一条记录恢复当时的设置和曲线。Ctrl+C 复制记录。','','Ctrl+C 复制参数及其估计方式'][tab])
        for j,n in enumerate(cols):w.InsertColumn(j,n)
        for i,row in enumerate(vals):
            w.InsertItem(i,row[0])
            for j,v in enumerate(row[1:],1):w.SetItem(i,j,v)
            if (tab==1 and row[-1]) or (tab==0 and row[0].startswith(tr.get('sample','?'))):
                w.SetItemBackgroundColour(i,PALE);w.SetItemTextColour(i,ACC)
        self.size_cols();w.Thaw()
    def result_key(self,e):
        if e.ControlDown() and e.KeyCode==ord('C'):self.copy_result()
        else:e.Skip()
    def result_text(self,all_rows=False):
        w=self.info;selected=w.GetFirstSelected()
        ids=range(w.ItemCount) if all_rows or selected<0 else [selected]
        return '\r\n'.join(['\t'.join(self.headings)]+[
            '\t'.join(w.GetItemText(i,j) for j in range(w.ColumnCount)) for i in ids])
    def copy_result(self,all_rows=False):
        if not wx.TheClipboard.Open():self.coords('剪贴板正被占用，请稍后重试。');return
        try:ok=wx.TheClipboard.SetData(wx.TextDataObject(self.result_text(all_rows)))
        finally:wx.TheClipboard.Close()
        self.coords('已复制表头和数值，可粘贴到表格中。' if ok else '复制失败，请重试。')
    def size_cols(self):
        if self.bottom_tab==2 or not hasattr(self,'widths'):return
        w=self.info;total=w.ClientSize.width-dip(w,5)
        if total<=0 or w.ColumnCount!=len(self.widths) or getattr(self,'sizing',False):return
        self.sizing=True
        try:
            titles=list(self.headings)
            if total<dip(w,553):
                labels={'长曝光 Rw':'长 Rw','短曝光 Rw':'短 Rw','当前谱 Rw':'Rw','计算时间':'时间','当前谱结果':'结果','强度尺度':'尺度'}
                titles=[labels.get(t,t) for t in titles]
            widths=[]
            for j,title in enumerate(titles):
                col=w.GetColumn(j)
                if col.Text!=title:col.SetText(title);w.SetColumn(j,col)
                samples=[title]+[w.GetItemText(i,j) for i in range(min(25,w.ItemCount))]
                widths.append(min(dip(w,220),max(w.GetTextExtent(v)[0] for v in samples)+dip(w,15)))
            left=max(0,total-sum(widths))
            for j,v in enumerate(self.widths):
                n=widths[j]+int(left*v/sum(self.widths))
                if n!=w.GetColumnWidth(j):w.SetColumnWidth(j,n)
        finally:self.sizing=False
    def item(self,e):
        if self.task or not self.g:return
        if self.bottom_tab==1:self.restore()
    def previous(self):
        if self.g and P.modified(self.g):self.restore_idx(self.g['selected'])
        elif self.g and self.g['selected']>0:self.restore_idx(self.g['selected']-1)
        else:self.coords('暂无更早的计算记录')
    def restore(self):
        i=self.info.GetFirstSelected()
        if i<0:self.coords('请先选择一条计算记录，双击即可恢复。');return
        self.restore_idx(len(self.g['runs'])-i-1)
    def restore_idx(self,i):
        if not self.allowed():return
        if P.modified(self.g) and not self.ask('恢复后将替换当前尚未计算的设置，继续恢复吗？'):return
        P.select(self.g,i);self.view='fit';self.dirty=True;self.update_title()
        self.change_group(self.data['active'])

    def warn(self,msg):wx.MessageBox(str(msg),'kailong',wx.OK|wx.ICON_WARNING,self)
    def ask(self,msg):return wx.MessageBox(msg,'kailong',wx.YES_NO|wx.NO_DEFAULT|wx.ICON_QUESTION,self)==wx.YES
    def maybe_save(self):
        if not self.dirty:return True
        with wx.MessageDialog(self,'是否保存当前工程的更改？','kailong',wx.YES_NO|wx.CANCEL|wx.ICON_QUESTION) as dlg:
            dlg.SetYesNoCancelLabels('保存','不保存','取消')
            ans=dlg.ShowModal()
        return ans==wx.ID_NO or (ans==wx.ID_YES and self.save())
    def new(self):
        if not self.task and self.maybe_save():self.setdoc(P.new(),None)
    def open(self,path=None):
        if self.task:return
        if path is None:
            with wx.FileDialog(self,'打开工程',wildcard=PROJECT,style=wx.FD_OPEN|wx.FD_FILE_MUST_EXIST) as d:
                if d.ShowModal()!=wx.ID_OK:return
                path=Path(d.GetPath())
        try:doc=P.load(path)
        except Exception as err:self.warn('工程无法打开，请选择 .klproj 文件。\n'+str(err));return
        if self.maybe_save():self.setdoc(doc,None if doc.pop('_legacy',False) else path)
    def save(self,saveas=False):
        if not self.allowed():return False
        path=self.saved_path
        if not path or saveas:
            filename=(path.stem if path else self.data['title'])+'.klproj'
            with wx.FileDialog(self,'保存工程',defaultFile=filename,wildcard=PROJECT,style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as d:
                if d.ShowModal()!=wx.ID_OK:return False
                path=Path(d.GetPath())
                if path.suffix.lower()!='.klproj':path=Path(str(path)+'.klproj')
        try:P.save(self.data,path)
        except Exception as err:self.warn('工程保存失败。\n'+str(err));return False
        self.saved_path=path;self.dirty=False;self.update_title();self.coords('已保存至 '+str(path));return True
    def rename_project(self):
        label=wx.GetTextFromUser('工程名称','重命名工程',self.data['title'],self).strip()
        if label:
            self.data['title']=label;self.dirty=True;self.update_title();self.refresh_label()
    def rename(self):
        if not self.g:return
        v=wx.GetTextFromUser('数据集名称','重命名数据集',self.g['title'],self).strip()
        if v:
            self.g['title']=v
            if self.g['kind']=='single':
                for step in self.g['runs']:step['data']['series'][0]['name']=v
            self.dirty=True;self.update_title();self.refresh_tree();self.refresh_label()
    def remove(self):
        if not self.g or not self.ask('将从当前工程移除“'+self.g['title']+'”及其计算记录。原始文件不受影响。继续吗？'):return
        self.end_focus();self.data['groups'].pop(self.data['active']);self.dirty=True;self.view='fit';self.bottom_tab=0;self.update_title();self.change_group(0)
    def add_example(self):
        if self.allowed():self.add(P.example())
    def add_p2(self):
        if self.allowed():self.add(P.p2_example())
    def add_mix(self):
        if self.allowed():self.add(P.mix_example())
    def add_box(self):
        if not self.allowed():return
        import box40
        self.add(box40.example())
        self.coords('非晶 Ar 合成谱已载入。请用 Ctrl+B 进行原子盒精修。')
    def add_joint(self):
        if self.allowed():
            self.add(P.joint_example())
            self.coords('已载入配对模拟谱。用 Ctrl+J 检查共享晶胞与两个域的残差。')
    def add(self,g):
        self.end_focus()
        existing=[t['title'] for t in self.data['groups']]
        name=g['title'];number=2
        while g['title'] in existing:
            g['title']=name+' ('+str(number)+')';number+=1
        self.data['groups'].append(g)
        if len(self.data['groups'])==1 and self.data['title']=='未命名工程':self.data['title']=g['title']
        self.view='fit';self.dirty=True;self.bottom_tab=0;self.logs=[];self.update_title()
        self.change_group(len(self.data['groups'])-1)
    def model_general(self):
        if not self.allowed():return
        from ase40_dialog import ASEDialog
        try:
            with ASEDialog(self,self.g) as dialog:
                if dialog.ShowModal()!=wx.ID_OK:return
                record=dialog.result
            if self.g and self.g['kind']=='single':
                group=P.ase_group(self.g,record)
                self.add(group)
                self.coords('新结构已与原谱配对。大超胞请按 Ctrl+B 精修，原数据组已保留。')
            else:
                from scatterio_dialog import open_data
                open_data(self,model=record)
        except Exception as exc:self.warn('结构未能导入。\n'+str(exc))
    def model_ase(self):
        if not self.allowed():return
        from ase_dialog import ModelDialog
        with ModelDialog(self,self.g) as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            if dlg.action=='copy':return self.add(dlg.group)
            record=dlg.record
        from scatterio_dialog import open_data
        open_data(self,model=record)
    def import_data(self,files=()):
        if not self.allowed():return
        from scatterio_dialog import open_data
        open_data(self,files)
    def open_lab(self,key=None):
        if not self.g or not self.allowed():return
        if P.modified(self.g):return self.warn('设置已修改。按 F9 重新精修，或在计算历史中恢复记录后再分析。')
        neutron=self.g.get('probe')=='neutron' and self.g['kind']=='single'
        if not P.current(self.g) and key not in ('shell','hermite','wave'):
            return self.warn('请先按 F9 完成结构精修，再选择分析工具。')
        if key is None and 'manual' in self.g['settings']:key='atg' if trace_info(self.g).get('atg_solver') else 'wave'
        if key is None and f"{self.g['selected']}_0_asefit" in self.g.get('studies',{}):key='asefit'
        if key is None and f"{self.g['selected']}_0_p2core" in self.g.get('studies',{}):key='p2core'
        if key is None:
            key='joint3' if f"{self.g['selected']}_0_joint3" in self.g.get('studies',{}) else (
                'p2core' if neutron and all(e in self.g['cif'] for e in ('Mg','Mn','Na')) else 'bayes')
        if key in ('layer','p2core','asefit') and not neutron:return self.warn('请先打开 P2 相的单组中子谱。')
        from lab_view import Lab
        with Lab(self,key) as dialog:
            dialog.ShowModal()
            candidate=getattr(dialog,'candidate_group',None)
        if candidate:self.add(candidate)
    def manual(self,filename='Kailong-Manual-zh-CN.pdf'):
        path=P.ROOT/'docs'/filename
        try:
            if hasattr(os,'startfile'):os.startfile(str(path))
            elif path.is_file():subprocess.Popen(['open' if sys.platform=='darwin' else 'xdg-open',str(path)])
            else:raise OSError('missing')
        except OSError:
            import webbrowser
            html=path.with_name('guide.html' if filename=='Kailong-PDF.pdf' else 'manual.html')
            if not html.is_file() or not webbrowser.open(html.as_uri()):
                wx.MessageBox('请在 docs 文件夹中打开 '+filename,'打开手册',wx.OK|wx.ICON_INFORMATION,self)
    def export_popup(self):
        actions=[('当前数据表  ·  CSV',lambda:self.export('csv')),('当前图谱  ·  PNG / SVG',lambda:self.export('image'))]
        if P.current(self.g):actions.append(('本次计算的全部文件…',lambda:self.export('all')))
        self.popup(actions)
    def export(self,what):
        if not self.g:return self.warn('请先添加数据。')
        if what=='all' and not P.current(self.g):return self.warn('请先计算曲线或完成一次精修。')
        if P.modified(self.g) and (what=='all' or self.view=='fit') and not self.ask('设置已更改。将导出当前所显示的上一次结果，是否继续？'):return
        try:
            if what=='all':
                with wx.DirDialog(self,'选择结果保存位置（自动新建子文件夹）') as d:
                    if d.ShowModal()!=wx.ID_OK:return
                    folder=Path(d.GetPath())/('kailong_'+P.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
                P.unpack(P.current(self.g),folder);path=folder
            else:
                kind=what=='image'
                with wx.FileDialog(self,'导出图谱' if kind else '导出当前数据',defaultFile='kailong_'+self.view,
                    wildcard='PNG 图片|*.png|SVG 矢量图|*.svg' if kind else 'CSV 数据表|*.csv',style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as fd:
                    if fd.ShowModal()!=wx.ID_OK:return
                    path=Path(fd.GetPath());ext=['.png','.svg'][fd.GetFilterIndex()] if kind else '.csv'
                    if path.suffix.lower()!=ext:path=Path(str(path)+ext)
                if kind:self.chart.save(path)
                else:path.write_text(write_csv(self.chart.cols),encoding='utf-8-sig',newline='')
            self.coords('已导出至 '+str(path))
        except Exception as ex:self.warn('导出失败。\n'+str(ex))
    def busy(self,busy):
        for w in self.busy_btn+[self.addbtn,self.tree,self.inspector,self.analysis_nav]:w.Enable(not busy)
        self.back.Enable(not busy and self.bottom_tab==1 and self.info.GetFirstSelected()>=0)
        for i in self.menu_lock:i.Enable(not busy)
        self.quick.Show(not busy);self.start.Show(not busy);self.cancel_btn.Show(busy);self.gauge.Show(busy)
        self.foot.Layout();self.refresh_label()
    def run(self,preview=False):
        if not self.allowed() or not self.g:return
        self.end_focus()
        if self.view!='fit':self.goto_view('fit')
        self.set_settings(True)
        self.start_job(P.request(self.g,preview))
    def start_job(self,job):
        self.job=tempfile.TemporaryDirectory(prefix='kailong_')
        self.temp=Path(self.job.name)
        try:
            (self.temp/'job.json').write_bytes(P.encode(job))
            exe=Path(sys.executable)
            with (self.temp/'log.txt').open('wb') as fp:
                self.task=subprocess.Popen([str(exe),'-B','-X','utf8',str(Path(P.__file__).resolve()),str(self.temp)],
                    cwd=P.ROOT,env=P.subprocess_env(),stdout=fp,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        except Exception as ex:
            self.job.cleanup();self.task=None;self.warn('计算进程启动失败。\n'+str(ex));return
        self.busy(True);self.started=time.time();self.gauge.SetValue(0);self.last_progress=''
        self.sb.SetStatusText('正在启动计算…');self.timer.Start(120)
    def poll(self,event=None):
        if self.task is None:return
        try:
            pct,msg=P.read_json(self.temp/'progress')
            if msg!=self.last_progress:
                self.gauge.SetValue(pct);self.last_progress=msg
                self.scope.SetLabel(f'{pct}%    {msg}');self.scope.SetToolTip(msg);self.sb.SetStatusText(msg+'    '+str(pct)+'%',0)
        except (OSError,ValueError):pass
        if self.task.poll() is None:return
        self.timer.Stop();self.task=None;self.busy(False)
        try:
            report=self.temp/'error.txt'
            if report.exists():raise ValueError(report.read_text(encoding='utf-8'))
            if not (self.temp/'done.json').exists():raise ValueError('子进程异常终止。请查看“运行日志”。')
            step=P.read_json(self.temp/'done.json')
            if step.pop('box',False):
                self.g.setdefault('box_runs',[]).append(step)
                self.logs.append(f"{step['when']}    {self.g['title']}    原子盒计算完成    {time.time()-self.started:.1f} 秒")
                self.dirty=True;self.update_title();self.refresh_label()
                self.coords('Ctrl+Shift+B 查看原子盒结果与历史。')
                wx.CallAfter(self.box_results)
                return
            if step.pop('joint',False):
                import joint35
                self.g.setdefault('joint_runs',[]).append(step)
                self.g['joint_config']=joint35.adopt(step['settings'],step['data'])
                self.logs.append(f"{step['when']}    {self.g['title']}    联合计算完成    {time.time()-self.started:.1f} 秒")
                self.dirty=True;self.update_title();self.refresh_label()
                self.coords('Ctrl+Shift+J 查看联合结果。主图保留常规 PDF 历史。')
                wx.CallAfter(self.joint_results)
                return
            P.append(self.g,step)
            self.logs.append(f"{step['when']}    {self.g['title']}    {step['mode']}完成    {time.time()-self.started:.1f} 秒")
            self.view='fit';self.bottom_tab=0;self.dirty=True;self.update_title();self.change_group(self.data['active'])
            problems=[n for tr in step['data']['series'] for n in tr['notes'] if any(k in n for k in ['边界','触边','较大','未满足','未收敛','迭代上限'])]
            self.coords('计算已完成，部分参数或残差需复核。详见运行日志。' if problems else self.logs[-1]+'    可用 Ctrl+S 保存工程。')
            if problems:self.logs.extend(list(dict.fromkeys(problems))[:3])
        except Exception as err:
            details=(self.temp/'log.txt').read_text(encoding='utf-8',errors='replace')[-1500:]
            self.logs.append('计算未完成   '+str(err)+'\n'+details)
            self.results_open=True;self.layout_results();self.show_bottom(2);self.coords('计算失败，保留上次结果。');self.warn(str(err)[:420])
        finally:self.job.cleanup()
    def cancel(self):
        if not self.task:return
        self.timer.Stop()
        if self.task.poll() is None:self.task.terminate()
        self.task.wait();self.task=None;self.job.cleanup()
        self.busy(False);self.coords('已取消计算，保留上次结果和当前参数设置。')
    def help(self):
        from guide import Guide
        if not getattr(self,'guide',None):self.guide=Guide(self)
        i=1 if self.g and P.current(self.g) else 0
        self.guide.show_topic(i)
        self.guide.Show();self.guide.Raise();self.guide.buttons[i].SetFocus()
    def about(self):
        wx.MessageBox('Kailong PDF  '+UI_VERSION+'\n多源散射数据与原子对分布函数精修\n\n使用 GSAS-II 的晶体学与散射因子模块，采用独立的数值求解器。随附的 Ni 与 P2 曲线由模拟生成。\n\nCtrl+R 编辑晶胞、原子坐标、占位、Uiso 与多相约束。F4 打开高级分析。','关于 Kailong',wx.OK|wx.ICON_INFORMATION,self)
    def closing(self,e):
        if e.CanVeto():
            if self.task and not self.ask('计算尚未完成。是否停止计算并关闭？'):e.Veto();return
            self.cancel()
            if not self.maybe_save():e.Veto();return
        else:self.cancel()
        self.Destroy()
def main(args=None):
    args=list(sys.argv[1:] if args is None else args)
    app=wx.App(False)
    app.SetAppName('kailong')
    def handler(t,v,tb):
        msg=''.join(traceback.format_exception(t,v,tb))
        with (CACHE/'last-error.log').open('a',encoding='utf-8') as f:f.write(msg)
        if wx.GetApp():wx.MessageBox('操作未完成。\n'+str(v)[:360]+'\n详细信息已写入 '+str(CACHE/'last-error.log')+'。','kailong',wx.OK|wx.ICON_ERROR)
    sys.excepthook=handler
    window=Main(Path(args[0]) if args and args[0].lower().endswith('.klproj') else None)
    app.SetTopWindow(window);window.Show()
    if args and not args[0].lower().endswith('.klproj'):wx.CallAfter(window.import_data,args)
    app.MainLoop()
def console_main(args=None):
    return main(args)
if __name__=='__main__':console_main()
