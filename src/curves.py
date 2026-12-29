"""G(r) and reciprocal-space data views, table export and inspection."""
import csv,io,sys
import numpy as np
import qwindows
from widgets import *
import matplotlib
matplotlib.use('WXAgg')
from matplotlib.figure import Figure
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from matplotlib.ticker import MaxNLocator
from matplotlib.widgets import SpanSelector
from matplotlib.lines import Line2D
_MPL_FONT={'font.family':'Arial','mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold'} if sys.platform=='win32' else {'font.family':'sans-serif','font.sans-serif':['DejaVu Sans','Arial',*CJK_FONTS],'mathtext.fontset':'dejavusans'}
matplotlib.rcParams.update({**_MPL_FONT,'font.size':10,'axes.spines.right':False,'axes.spines.top':False,
    'axes.edgecolor':'#98AAB6','axes.linewidth':.75,'axes.labelcolor':INK,'xtick.color':DIM,'ytick.color':DIM,
    'axes.unicode_minus':False,'legend.frameon':False,'lines.linewidth':1.6,'svg.fonttype':'none'})

ICONS.update({
    'layers':'<path d="m2 7 10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5"/>',
    'move':'<path d="M12 2v20M2 12h20M8 6l4-4 4 4M8 18l4 4 4-4M6 8l-4 4 4 4m12-8 4 4-4 4"/>'
})
HEADINGS={'r':'r (Å)','obs':'观测 G(r)','calc':'计算 G(r)','diff':'观测 − 计算','Q':'Q (Å⁻¹)','F(Q)':'F(Q)','W(Q) F(Q)':'加窗 F(Q)'}
def arr(v):return np.asarray(v,dtype=float)
def observing(g):
    import userfit,tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'data.gr';path.write_text(qwindows.observation(g),encoding='utf-8')
        r,v=userfit._read_gr(path,g['settings']['rmin'],g['settings']['rmax'])
        return dict(name=g['title'],r=r,obs=v)
def trace_table(curve):
    columns={k:arr(curve[k]) for k in ['r','obs','calc','diff'] if k in curve}
    phases=curve.get('manual',{}).get('phases',[])
    if len(phases)>1:
        columns.update({phase['id']:arr(phase['curve']) for phase in phases})
    return columns
def selected(g):
    step=P.current(g)
    return step['data']['series'][g['trace']] if step else None
def write_csv(cols,delimiter=','):
    f=io.StringIO()
    wr=csv.writer(f,delimiter=delimiter,lineterminator='\n')
    wr.writerow(cols.keys())
    for record in zip(*cols.values()):wr.writerow([f'{n:.12g}' for n in record])
    return f.getvalue()
def reciprocal_columns(group):
    settings=group['settings']
    hi=settings['qmax']
    q,f=qwindows.reciprocal(group['spectrum'],settings['qmin'],hi).T
    w=qwindows.weights(q,settings.get('window','rectangle'),hi)
    return {'Q':q,'F(Q)':f,'W(Q) F(Q)':w*f}

class Curves(wx.Panel):
    def __init__(self,w,owner):
        super().__init__(w);self.owner=owner;self.g=None;self.view='fit';self.cols={}
        self.SetBackgroundColour(WHITE)
        self.SetMinSize(dip(self,(315,216)))
        layout=bx()
        self.bar=panel(self,'#F6F9FB');r=bx(True);self.bar.SetSizer(r)
        self.moving=False;self.layer_checks=();self.note=''
        def tool(label,fn,ic,hint):
            return Btn(self.bar,label,fn,ic,'tab',hint,h=29,sz=9)
        self.fit=tool('G(r)',self.show_graph,'wave','实空间 G(r) 曲线')
        self.sq=tool('F(Q)',lambda:self.change('sq'),'plot','检查当前 Q 范围与窗函数对信号的影响')
        self.table=tool('数据表',self.toggle_table,'table','切换图谱与数据表    Ctrl+T')
        self.b1=cb(self.bar,'差值',True,self.redraw)
        self.b1.SetToolTip('在下方显示观测值与计算值之差')
        self.layers=tool('图层',self.layer_menu,'layers','显示或隐藏残差曲线')
        self.zoom=tool('框选',lambda:self.pointer(False),'zoom','左键拖动放大区间，滚轮以指针为中心缩放')
        self.move=tool('平移',lambda:self.pointer(True),'move','放大后，左键拖动图谱。右键拖动随时可平移')
        self.home=tool('还原',self.reset,'home','还原整个坐标范围    双击图谱或按 Ctrl+0')
        self.img=tool('导图',lambda:owner.export('image'),'image','导出当前图谱为 PNG 或 SVG')
        self.copy=tool('复制',self.copy_grid,'copy','复制所选行，未选行时复制全表    Ctrl+C')
        self.csv=tool('导出 CSV',lambda:owner.export('csv'),'export','导出当前数据表的全部数值    Ctrl+E')
        self.dividers=[vrule(self.bar,'#CFDBE2',17) for _ in range(2)]
        self.views=(self.fit,self.sq,self.table)
        self.tools=(self.zoom,self.move,self.home,self.img)
        self.checks=(self.b1,)
        self.actions=(self.copy,self.csv)
        self.titles={btn:btn.GetLabel() for btn in self.views+self.tools+self.actions+(self.layers,)}
        pad(r,self,6)
        for z in self.views:mid(r,z,1)
        r.AddStretchSpacer()
        for z in self.checks:mid(r,z,4)
        mid(r,self.layers,1)
        mid(r,self.dividers[0],5)
        for z in self.tools[:-1]:mid(r,z,1)
        mid(r,self.dividers[1],5)
        for z in (self.img,)+self.actions:mid(r,z,1)
        pad(r,self,6)
        layout.Add(self.bar,0,wx.EXPAND)
        self.bar.SetMinSize((1,dip(self,39)));self.bar.Bind(wx.EVT_SIZE,self.resize_bar)
        put(layout,line(self))
        self.fig=Figure(figsize=(6,3.5),dpi=96)
        self.canvas=FigureCanvasWxAgg(self,-1,self.fig)
        self.canvas.SetMinSize((10,10))
        self.grid=wx.ListCtrl(self,style=wx.LC_REPORT|wx.LC_HRULES|wx.BORDER_NONE)
        self.grid.SetFont(font(9));self.grid.Bind(wx.EVT_SIZE,self.size_grid)
        self.grid.Bind(wx.EVT_KEY_DOWN,self.grid_key)
        layout.Add(self.canvas,1,wx.EXPAND);layout.Add(self.grid,1,wx.EXPAND);self.grid.Hide()
        self.SetSizer(layout);self.axes=[];self.spans=[];self.pan=None
        for event,handler in [('motion_notify_event',self.hover),('scroll_event',self.wheel),
                              ('button_press_event',self.press),('button_release_event',self.release),
                              ('figure_leave_event',self.leave),('resize_event',self.layout_axes)]:
            self.canvas.mpl_connect(event,handler)
        self.raw=None;self.key=None
    def resize_bar(self,e):
        e.Skip()
        if self.g:self.layout_tools()
    def layout_tools(self):
        """Reserve one row, shortening tool labels and grouping layers at small widths."""
        table=self.grid.Shown
        self.sq.Show(bool(self.g.get('spectrum')))
        self.fit.active(not table and self.view!='sq')
        self.sq.active(not table and self.view=='sq')
        self.table.active(table)
        self.zoom.active(not self.moving);self.move.active(self.moving)
        for z in self.tools:z.Show(not table)
        for z in self.actions:z.Show(table)
        self.dividers[0].Show(not table and bool(self.layer_checks))
        self.dividers[1].Show(not table)
        def size_button(btn,label):
            if label!=btn.Label:btn.SetLabel(label)
            w=btn.GetTextExtent(label)[0]+dip(self,39 if label else 31)
            if btn.MinSize.width!=w:btn.SetMinSize((w,dip(self,29)))
        def fits():return self.bar.Sizer.CalcMin().width<=self.bar.ClientSize.width
        for btn,label in self.titles.items():size_button(btn,label)
        def checks(inline):
            for z in self.checks:z.Show(inline and z in self.layer_checks and not table)
            self.layers.Show(not inline and bool(self.layer_checks) and not table)
        checks(True)
        if not fits():
            for btn in self.tools:size_button(btn,'')
        if not fits():checks(False)
        if not fits() and self.layers.Shown:
            size_button(self.table,'表格')
        if not fits():
            for btn in self.actions+(self.layers,):size_button(btn,'')
        if not fits():size_button(self.table,'')
        if not fits():
            for btn in (self.fit,self.sq):size_button(btn,'')
        if not fits():
            self.dividers[0].Hide();self.dividers[1].Hide()
        if not fits():
            for btn in self.titles:
                if btn.Shown and not btn.Label:btn.SetMinSize(dip(self,(24,29)))
        self.bar.Layout();self.bar.Refresh()
    def layer_menu(self):
        menu=wx.Menu()
        try:
            for box in self.layer_checks:
                m=menu.AppendCheckItem(wx.ID_ANY,box.Label,box.GetToolTipText())
                m.Check(box.Value)
                def switch(e,box=box):
                    box.SetValue(e.IsChecked());self.redraw()
                menu.Bind(wx.EVT_MENU,switch,m)
            self.layers.PopupMenu(menu,0,self.layers.Size.height)
        finally:menu.Destroy()
    def pointer(self,move):
        self.moving=move;self.pan=None
        for span in self.spans:span.set_active(not move)
        self.zoom.active(not move);self.move.active(move)
        self.canvas.SetCursor(wx.Cursor(wx.CURSOR_SIZEWE if move else wx.CURSOR_CROSS))
        self.owner.coords('平移模式    放大后按住左键拖动，双击图谱还原。' if move else '框选模式    左键拖动放大指定区间，右键拖动平移。')
    def show_graph(self):
        self.change('fit' if self.view=='sq' else self.view)
    def leave(self,e):
        self.pan=None;self.owner.coords('')
    def change(self,view):
        if view==self.view:
            if self.grid.Shown:self.toggle_table()
        else:self.owner.goto_view(view)
    def select(self,g,view):
        self.g=g;self.view=view
        self.grid.Hide();self.canvas.Show();self.render()
    def toggle_table(self):
        visible=not self.grid.Shown
        self.grid.Show(visible);self.canvas.Show(not visible)
        self.layout_tools();self.Layout()
        if visible:
            self.populate();self.grid.SetFocus()
            self.owner.coords('选择行后按 Ctrl+C 复制，未选择时复制全表。按 Ctrl+T 返回图谱。')
        else:self.canvas.draw_idle();self.owner.coords('')
    def grid_key(self,e):
        if e.ControlDown() and e.KeyCode==ord('C'):self.copy_grid()
        else:e.Skip()
    def copy_grid(self):
        idx=[];i=self.grid.GetFirstSelected()
        while i!=-1:idx.append(i);i=self.grid.GetNextSelected(i)
        sel={k:v[idx] for k,v in self.cols.items()} if idx else self.cols
        if not wx.TheClipboard.Open():self.owner.coords('剪贴板正被占用，请重试。');return
        try:ok=wx.TheClipboard.SetData(wx.TextDataObject(write_csv(sel,'\t')))
        finally:wx.TheClipboard.Close()
        self.owner.coords((f'已复制所选 {len(idx)} 行' if idx else f'已复制全部 {self.grid.ItemCount} 行') if ok else '复制失败，请重试。')
    def size_grid(self,e=None):
        if e:e.Skip()
        if self.grid.Shown and self.grid.ColumnCount:
            width=max(dip(self,117),int((self.grid.ClientSize.width-dip(self,8))/self.grid.ColumnCount))
            for i in range(self.grid.ColumnCount):
                if self.grid.GetColumnWidth(i)!=width:self.grid.SetColumnWidth(i,width)
    def populate(self):
        w=self.grid;w.Freeze()
        try:
            w.ClearAll()
            for i,name in enumerate(self.cols):
                w.InsertColumn(i,HEADINGS.get(name,name))
            for i,row in enumerate(zip(*self.cols.values())):
                w.InsertItem(i,f'{row[0]:.8g}')
                if i%2:w.SetItemBackgroundColour(i,'#F4F8FA')
                for j,v in enumerate(row[1:],1):w.SetItem(i,j,f'{v:.8g}')
            self.size_grid()
        finally:w.Thaw()
    def redraw(self):
        prev=self.axes[0].get_xlim() if self.axes else None
        self.render()
        if prev:self.window(*prev)
    def render(self):
        if not self.g:return
        g=self.g;mode=self.view;step=P.current(g);idx=g['trace'];self.note=''
        if step:tr=selected(g)
        else:
            key=qwindows.plot_key(g)
            if self.key!=key:
                try:self.raw=observing(g);self.key=key
                except ValueError:
                    if not self.raw or self.key[0]!=id(g):raise
            tr=self.raw
        regular=mode=='fit';showdiff=regular and self.b1.Value and 'diff' in tr
        self.layer_checks=self.checks if regular and 'diff' in tr else ()
        self.layout_tools();self.Layout()
        for z in self.spans:z.disconnect_events()
        self.spans.clear();self.fig.clear();self.pan=None
        if showdiff:
            a,b=self.fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[3.3,1],'hspace':.14})
            self.axes=[a,b]
        else:a=self.fig.add_subplot(111);self.axes=[a]
        for ax in self.axes:
            ax.grid(True,axis='y',linewidth=.55,color='#E3EAEE')
            ax.set_axisbelow(True);ax.tick_params(length=3,pad=4,labelsize=9)
        xlabel='r (Å)';self.cols={};self.unit='Å'
        if regular:
            self.cols=trace_table(tr);c=self.cols;x=c['r'];y=c['obs']
            if 'calc' in c:
                a.plot(x,y,marker='o',markevery=max(1,len(x)//250),ms=3.7,mfc='white',mec='#2B455C',mew=.85,ls='none',label='Observed')
                a.plot(x,c['calc'],lw=1.85,color='#00897C',label='Calculated')
                if 'manual' in tr:
                    for phase in tr['manual']['phases']:
                        if phase['id'] in c:
                            a.plot(x,c[phase['id']],lw=1.,ls='--',label=phase['id'].upper(),alpha=.85)
                    for low,high in step['settings']['manual'].get('exclude',[]):
                        for ax in self.axes:
                            ax.axvspan(max(low,x[0]),min(high,x[-1]),color='#DCA437',alpha=.13)
                if showdiff:
                    b.axhline(0,color='#A3B4BC',lw=.75)
                    b.plot(x,c['diff'],color='#C95935',lw=1.25)
                    b.set_ylabel('Obs − Calc',fontsize=9);b.yaxis.set_major_locator(MaxNLocator(nbins=3))
            else:a.plot(x,y,color=BLUE,lw=1.4,label='Observed')
            a.set_ylabel('G*(r) (relative)' if qwindows.scope(g)=='相对 G*' else 'G(r) (a.u.)')
            self.note='左键按所选工具框选或平移，滚轮缩放，右键拖动平移，双击还原。'
        elif mode=='sq':
            self.cols=reciprocal_columns(g)
            x=self.cols['Q']
            unit='F*(Q)' if qwindows.scope(g)=='相对 G*' else 'F(Q)'
            a.plot(x,self.cols['F(Q)'],color=BLUE,lw=1.25,label=unit)
            if g['settings'].get('window','rectangle')!='rectangle':
                a.plot(x,self.cols['W(Q) F(Q)'],color=ACC,lw=1.5,label='Windowed '+unit)
            a.set_ylabel(unit);xlabel='Q (Å$^{-1}$)';self.unit='Å⁻¹'
            self.note='当前 Q 范围内的 F(Q) 与加窗结果。表格可导出两列及对应的 Q。'
        self.axes[-1].set_xlabel(xlabel,labelpad=6)
        handles,labels=a.get_legend_handles_labels()
        if showdiff:
            handles.append(Line2D([0],[0],color='#C95935'));labels.append('Difference')
        self.legend_data=(handles,labels)
        self.layout_axes()
        a.margins(x=.018,y=.13)
        self.limits=a.get_xlim()
        for ax in self.axes:
            self.spans.append(SpanSelector(ax,self.window,'horizontal',useblit=True,button=1,
                    props={'facecolor':'#008578','alpha':.17},minspan=(self.limits[1]-self.limits[0])*.001))
        self.pointer(self.moving)
        if self.grid.Shown:self.populate()
        self.canvas.draw_idle();self.owner.coords('')
    def layout_axes(self,e=None):
        """Allocate room for tick labels and wrapped legends when the panel is resized."""
        if self.g is None or not self.axes or not hasattr(self,'legend_data'):return
        ww,hh=self.canvas.ToDIP(self.canvas.GetClientSize())
        w,h=max(ww,290),max(hh,145)
        handles,labels=self.legend_data
        n=len(labels)
        columns=min(n,5 if w>=730 else 4 if w>=590 else 3 if w>=420 else 2)
        if n==2 and w<355:columns=1
        rows=(n+columns-1)//columns
        compact=h<255
        margin_top=(13 if compact else 18)*rows+(12 if compact else 18+min(12,h//60))
        self.fig.subplots_adjust(top=1-min(.34,margin_top/h),bottom=min(.31,(45 if compact else 53)/h),
                                 left=max(.058,80/w),right=1-min(.055,22/w))
        a=self.axes[0]
        a.xaxis.set_major_locator(MaxNLocator(nbins=max(3,min(11,(w-95)//63))))
        a.yaxis.set_major_locator(MaxNLocator(nbins=max(2,min(6,h//72))))
        if len(self.axes)==2:
            b=self.axes[1]
            relative=qwindows.scope(self.g)=='相对 G*'
            a.set_ylabel(('G*(r)' if h<200 else 'G*(r) (relative)') if relative else ('G(r)' if h<200 else 'G(r) (a.u.)'))
            b.set_ylabel('O − C' if h<225 else 'Obs − Calc',fontsize=9)
            b.yaxis.set_major_locator(MaxNLocator(nbins=2 if h<350 else 3,prune='both' if h<225 else None,symmetric=h<225))
        a.legend(handles,labels,ncol=columns,fontsize=8.8 if n<5 and not compact else 8.,columnspacing=1.1,
                 labelspacing=.23,loc='lower left',bbox_to_anchor=(0,1.025),borderaxespad=0,handlelength=1.9)
    def window(self,lo,hi):
        if not self.axes or hi<=lo:return
        a,b=self.limits;w=hi-lo
        if w>=b-a:lo,hi=a,b
        else:lo=max(a,min(lo,b-w));hi=lo+w
        if hi-lo<(b-a)/1000:return
        self.axes[0].set_xlim(lo,hi);self.canvas.draw_idle()
    def reset(self):
        if self.axes:self.window(*self.limits)
    def wheel(self,e):
        if e.inaxes and e.xdata is not None:
            l,h=e.inaxes.get_xlim();x=e.xdata;f=.78 if e.step>0 else 1/.78
            self.window(x+(l-x)*f,x+(h-x)*f)
    def press(self,e):
        if e.dblclick:self.reset()
        elif (e.button==3 or self.moving and e.button==1) and e.inaxes:self.pan=(e.x,e.inaxes.get_xlim(),e.inaxes.bbox.width)
    def release(self,e):self.pan=None
    def hover(self,e):
        if self.pan:
            x,(l,h),width=self.pan;dx=(x-e.x)*(h-l)/width;self.window(l+dx,h+dx)
        if e.xdata is None or not self.cols:return
        cols=list(self.cols.items());vals=cols[0][1];i=np.argmin(abs(vals-e.xdata))
        parts=[f'{cols[0][0]}   {vals[i]:.5g} {self.unit}']
        for key,v in cols[1:4]:
            lab=HEADINGS.get(key,key)
            parts.append(f'{lab}   {v[i]:.6g}')
        self.owner.coords('       '.join(parts))
    def save(self,path):
        label=self.owner.heading.GetLabel()
        if self.view=='fit' and selected(self.g):label+=f"     Rw = {selected(self.g)['rw']:.2f}%"
        cap=self.fig.text(.50,1.04,label,ha='center',va='bottom',fontfamily=CJK_FONTS,color=INK,fontsize=12)
        try:self.fig.savefig(path,dpi=360,bbox_inches='tight',facecolor='white')
        finally:cap.remove();self.canvas.draw_idle()
