"""Interactive analysis workbench for the active refinement record."""
import tempfile,subprocess,sys,os
import numpy as np
from widgets import *
from matplotlib.figure import Figure
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from matplotlib.widgets import SpanSelector
import lab, qwindows

GROUPS=[('局部结构', [('shell','wave'),('layer','cube')]),
        ('误差与分辨率',[('bayes','history'),('gp','plot'),('hermite','tune'),('wave','ring')]),
        ('超胞与候选结构',[('fisher','cube'),('rmc','data'),('diffusion','zoom')])]

class Lab(wx.Dialog):
    def __init__(self,owner,key='shell'):
        super().__init__(owner,title=f'kailong {P.VERSION}    高级分析',style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER|wx.MAXIMIZE_BOX)
        self.owner=owner;self.g=owner.g
        self.SetFont(font());self.SetBackgroundColour(WHITE);self.SetIcon(owner.GetIcon())
        self.job=None;self.span=None;self.pack=None;self.timer=wx.Timer(self)
        self.Bind(wx.EVT_TIMER,self.poll,self.timer);self.Bind(wx.EVT_CLOSE,self.close)
        self.SetEscapeId(wx.ID_NONE)
        area=wx.Display(0).GetClientArea()
        self.SetMinSize((min(dip(self,964),area.width-12),min(dip(self,605),area.height-12)))
        self.SetSize(min(dip(self,1310),area.width-16),min(dip(self,808),area.height-16))
        self.CentreOnParent()
        v=bx();self.SetSizer(v);header=panel(self,NAVY);row=bx(True);header.SetSizer(row)
        mid(row,text(header,'高级分析',14,True,WHITE),17);mid(row,vrule(header,'#547583'),4)
        self.tag=text(header,'',10,False,'#D7E7EE',wx.ST_ELLIPSIZE_END);self.tag.SetMinSize((dip(self,60),-1))
        mid(row,self.tag,12,1);mid(row,Btn(header,'返回精修',self.Close,'back','header'),10)
        header.SetMinSize((-1,dip(self,52)));put(v,header)
        layout=bx(True);v.Add(layout,1,wx.EXPAND)
        nav=panel(self,NAV_BG);nav.SetMinSize((dip(self,183),-1));self.nav=nav
        ns=bx();nav.SetSizer(ns);layout.Add(nav,0,wx.EXPAND)
        self.methods={}
        groups=[('结构辨识',[('p2core','calc'),('asefit','cube'),('joint3','compare'),('split3','wave'),
            ('info3','tune'),('atg','cube')])]+GROUPS
        for i,(name,items) in enumerate(groups):
            if i:put(ns,line(nav))
            ns.Add(text(nav,name,10,True,DIM),0,wx.LEFT|wx.TOP|wx.BOTTOM,dip(self,6))
            for mode,ic in items:
                if mode in ('layer','p2core','asefit') and self.g.get('probe')!='neutron':continue
                label=lab.METHODS[mode][0]
                b=Btn(nav,label,lambda mode=mode:self.select(mode),ic,'nav',lab.METHODS[mode][3],h=26)
                self.methods[mode]=b
                ns.Add(b,0,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(nav,9))
        ns.AddStretchSpacer()
        layout.Add(vrule(self,height=1),0,wx.EXPAND)
        middle=panel(self);stack=bx();middle.SetSizer(stack);layout.Add(middle,1,wx.EXPAND)
        header=bx(True)
        self.name=text(middle,'',13,True,INK,wx.ST_ELLIPSIZE_END);self.name.SetMinSize((dip(self,75),-1))
        mid(header,self.name,0,1)
        self.reset_btn=Btn(middle,'还原',self.reset,'home','plain','双击还原横坐标',h=30,sz=9)
        mid(header,self.reset_btn);self.save_btn=Btn(middle,'保存图',self.save_figure,'image','edge',h=30,sz=9)
        mid(header,self.save_btn,3)
        stack.Add(header,0,wx.ALL|wx.EXPAND,dip(middle,13));put(stack,line(middle))
        self.fig=Figure(figsize=(5,3),dpi=96)
        self.canvas=FigureCanvasWxAgg(middle,-1,self.fig);self.canvas.SetMinSize((10,10))
        self.canvas.mpl_connect('button_press_event',lambda e:self.reset() if e.dblclick else None)
        self.canvas.mpl_connect('motion_notify_event',self.point)
        put(stack,self.canvas,proportion=1)
        self.point_text=text(middle,'',9,False,DIM,wx.ST_ELLIPSIZE_END);self.point_text.SetMinSize((dip(self,60),-1))
        stack.Add(self.point_text,0,wx.EXPAND|wx.ALL,dip(middle,12))
        put(stack,line(middle))
        bar=bx(True)
        mid(bar,text(middle,'结果图',9,True,DIM),4)
        self.pages=wx.Choice(middle,size=dip(middle,(139,30)));self.pages.Bind(wx.EVT_CHOICE,lambda e:self.draw())
        mid(bar,self.pages,5,1)
        self.export_btn=Btn(middle,'导出全部',self.export,'export','edge',h=34,sz=9)
        mid(bar,self.export_btn,4)
        stack.Add(bar,0,wx.EXPAND|wx.ALL,dip(middle,11))
        layout.Add(vrule(self,height=1),0,wx.EXPAND)
        right=panel(self);a=bx();right.SetSizer(a);layout.Add(right,0,wx.EXPAND)
        right.SetMinSize((dip(self,312),-1))
        # Keep the action visible even when the result summary scrolls.
        self.right=right;self.settings=panel(right);self.form=bx();self.settings.SetSizer(self.form)
        a.Add(self.settings,0,wx.EXPAND|wx.ALL,dip(self,14))
        put(a,line(right))
        a.Add(text(right,'结果判读',11,True),0,wx.TOP|wx.LEFT,dip(self,12))
        self.summary=wx.TextCtrl(right,style=wx.TE_MULTILINE|wx.TE_READONLY|wx.BORDER_NONE|wx.TE_CHARWRAP)
        self.summary.SetFont(font(10));self.summary.SetForegroundColour(INK);self.summary.SetBackgroundColour(WHITE)
        self.summary.SetMinSize((dip(self,55),dip(self,60)))
        a.Add(self.summary,1,wx.ALL|wx.EXPAND,dip(self,13))
        put(a,line(right))
        foot=panel(right,NAV_BG);f=bx();foot.SetSizer(f)
        self.note=text(foot,'',9,False,DIM,wx.ST_ELLIPSIZE_END);self.note.SetMinSize((dip(self,70),-1))
        f.Add(self.note,0,wx.EXPAND|wx.ALL,dip(self,10))
        self.meter=wx.Gauge(foot,size=dip(self,(40,6)));self.meter.Hide()
        f.Add(self.meter,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.BOTTOM,dip(self,10))
        self.start=Btn(foot,'运行分析',self.run,'play','main',h=37)
        self.stop=Btn(foot,'停止计算',self.cancel,'stop','stop',h=37);self.stop.Hide()
        for b in (self.start,self.stop):f.Add(b,0,wx.EXPAND|wx.LEFT|wx.RIGHT|wx.BOTTOM,dip(self,10))
        put(a,foot);self.foot=foot
        self.Layout();self.select(key)
    def message(self,msg,warn=False):
        self.note.SetLabel(msg);self.note.SetToolTip(msg)
        self.note.SetForegroundColour(WARM if warn else DIM);self.foot.Layout()
    def field(self,key,label,val,choices=None):
        w=self.settings;r=bx(True);mid(r,text(w,label,9),1);r.AddStretchSpacer()
        if choices:
            b=wx.Choice(w,choices=choices,size=dip(w,(106,26)));b.SetStringSelection(str(val));event=wx.EVT_CHOICE
        else:
            b=wx.TextCtrl(w,value=str(val),size=dip(w,(106,26)));event=wx.EVT_TEXT
        b.SetName(label);mid(r,b,1);self.controls[key]=b
        b.Bind(event,self.modified)
        self.form.Add(r,0,wx.EXPAND|wx.TOP,dip(w,6))
    def modified(self,e):
        self.message('设置已修改，图中保留原结果。' if self.pack else '设置已修改，可运行分析。',True)
        e.Skip()
    def select(self,key):
        if self.job:return
        self.method=key;self.pack=None
        for m,b in self.methods.items():b.active(m==key)
        g=self.g;step=P.current(g);self.pages.Clear()
        job=None;error=''
        self.inputs=None
        if key=='joint3':
            self.inputs=lab.v3.available(self.owner.data['groups'])
            self.checked=self.inputs[:]
            prev=g.get('studies',{}).get(f"{g['selected']}_0_joint3")
            if prev:
                hashes=prev['data']['meta']['member_hashes']
                subset=[i for i in self.inputs if lab.v3.signature(self.owner.data['groups'][i]) in hashes]
                if len(subset)==len(hashes):self.checked=subset
        try:job=lab.request(g,lab.options(key),self.owner.data['groups'],self.checked if self.inputs is not None else None)
        except ValueError as exc:error=str(exc)
        desc=job['title'] if job else g['title']
        self.tag.SetLabel(desc+'      '+P.PROBES[g.get('probe','xray')])
        self.record=f"{g['selected']}_{job['idx'] if job else 0}_{key}"
        old=g.get('studies',{}).get(self.record) if job else None
        if key=='joint3' and old and old['data']['meta']['source_hash']!=job['source_hash']:old=None
        status='工程记录'
        cfg=old['data']['meta']['options'] if old else lab.options(key)
        label,n,field,hint=lab.METHODS[key]
        w=self.settings;self.form.Clear(True);self.controls={}
        put(self.form,text(w,'分析设置',11,True));pad(self.form,w,6)
        t=text(w,'',9,False,DIM)
        lines=[];buf=''
        for c in hint:
            if t.GetTextExtent(buf+c)[0]>dip(self,269):lines.append(buf);buf=''
            buf+=c
        t.SetLabel('\n'.join(lines+[buf]));put(self.form,t)
        if key=='layer':self.layer_panel()
        if key in ('p2core','asefit'):
            self.patterns={'sqrt3':'√3 × √3','2x2':'2 × 2','random':'随机'}
            self.field('pattern','面内排列',self.patterns[cfg['pattern']],list(self.patterns.values()))
        if key=='asefit':
            for name,title in [('a_pct','a = b 半宽 (%)'),('c_pct','c 半宽 (%)'),('z_span','氧 z 半宽'),('restraint','回拉权重 (%)')]:
                self.field(name,title,cfg[name])
            row=bx(True)
            self.save_cif=Btn(w,'导出 CIF',self.export_cif,'export','edge','导出全区间的 P6₃/mmc 候选结构',h=31,sz=9)
            self.create_group=Btn(w,'新建对照组',self.add_candidate,'data','edge','以全区间候选 CIF 和原谱新建数据组，按 F9 独立复核',h=31,sz=9)
            mid(row,self.save_cif,2,1);mid(row,self.create_group,2,1)
            self.form.Add(row,0,wx.EXPAND|wx.TOP,dip(w,8))
        if key=='p2core':
            self.field('capacity','切分秩保底 (%)',cfg['capacity'])
            self.field('congruence','同余位数 q',cfg['congruence'])
        if key in lab.LIMITS:self.field('iterations',field,cfg['iterations'])
        if key in ('shell','bayes','rmc','diffusion','split3'):self.field('seed','随机种子',cfg['seed'])
        if key=='joint3':
            self.field('mode','关联模式','同系列' if cfg['mode']=='series' else '同样品多探针',['同系列','同样品多探针'])
            self.choose=Btn(w,f'选择数据组   ·   已选 {len(self.checked)} 组',self.pick_groups,'data','edge',h=32,sz=9)
            self.form.Add(self.choose,0,wx.EXPAND|wx.TOP,dip(w,7))
        if key=='atg':
            for k,label in [('retain','目标保留率 (%)'),('epsilon','索引误差上限 ε'),('bits','分母位数 b'),('congruence','同余位数 q')]:
                self.field(k,label,cfg[k])
        if key=='info3' and 'Mn' in self.g['cif']:
            for k,label in [('center','Mn–O 中心 (Å)'),('gap','假定间距 (Å)'),('width','组分 σ (Å)')]:self.field(k,label,cfg[k])
        if key=='hermite':self.field('sigma','假定 σQ (Å⁻¹)',cfg['sigma'])
        if key=='gp':self.field('noise',field,cfg['noise'])
        self.start.Enable(not error or (key=='joint3' and len(self.inputs)>=2));self.right.Layout();w.Layout()
        if old:self.present(old,status)
        else:
            self.name.SetLabel(label)
            message='设置参数后点击“运行分析”。\n\n当前方法将单独保存结果，不会改动主窗口的精修参数。'
            if key=='layer':
                src='已保存倒空间谱，将分别重算矩形、余弦和 Lorch 三种窗。' if g.get('spectrum') else '只有 G(r)，按输入谱所用窗分析。比较多个窗需要未加窗的倒空间谱。'
                message=src+'\n\n点击“运行分析”后，可切换窗函数和结果图。全段使用全部数据，约 5 Å 和中程两列只评价未参与拟合的点。'
            if key=='p2core':
                message='使用当前 F9 的谱、CIF 和区间。P2 专用模型独立设置自由参数，不继承单相的固定项。\n\n先检查全段残差，再切换到三张留出图。切分秩保底设为 100% 可关闭索引缩减。'
            if key=='asefit':
                message='以输入 CIF 为中心。回拉权重越大，越倾向保留原值，设 0 可取消回拉。请比较全段及三处留出误差。\n\n导出 CIF 和新建对照组使用全区间候选。ASE 不进行能量弛豫。'
            self.summary.ChangeValue(error or message)
            self.message(error or '尚未计算',bool(error))
            self.fig.clear();self.ax=None
            self.fig.text(.5,.55,'等待计算' if not error else '请先检查输入',ha='center',color=DIM,fontfamily='Microsoft YaHei',fontsize=13)
            self.canvas.draw_idle();self.point_text.SetLabel('')
            self.actions(False)
        self.Layout()
    def pick_groups(self):
        groups=self.owner.data['groups']
        labels=[f"{i+1}     {groups[i]['title']}    /    "+P.PROBES[groups[i].get('probe','xray')] for i in self.inputs]
        with wx.MultiChoiceDialog(self,'选择已精修的数据组，包含当前组。','联合精修',labels) as box:
            box.SetSelections([j for j,i in enumerate(self.inputs) if i in self.checked])
            if box.ShowModal()!=wx.ID_OK:return
            indices=[self.inputs[j] for j in box.GetSelections()]
            if len(indices)<2 or not any(groups[i] is self.g for i in indices):
                self.message('至少选择两组，须包含当前组。',True);return
            self.checked=indices
            self.choose.SetLabel(f'选择数据组   ·   已选 {len(indices)} 组');self.choose.Refresh()
            self.message('已调整参与组，请重新计算。',True)
    def actions(self,on):
        if self.method=='asefit':
            self.save_cif.Enable(on);self.create_group.Enable(on)
        for b in (self.pages,self.reset_btn,self.save_btn,self.export_btn):b.Enable(on)
        self.start.SetLabel('重新计算' if on else '运行分析');self.start.Refresh()
    def present(self,rec,status):
        self.pack=rec;self.views=[rec['data']]+rec['data'].get('pages',[])
        self.message(status+'    '+rec['data']['meta']['when'])
        if self.method=='layer':
            self.all_views=self.views
            keys=rec['data']['windows']
            self.layer_window.SetItems([qwindows.LABELS[k] for k in keys])
            self.layer_window.SetSelection(0);self.layer_window.Enable(len(keys)>1)
            self.show_window()
        else:self.show_pages()
    def layer_panel(self):
        w=self.settings;r=bx(True)
        mid(r,text(w,'查看窗函数',9,True));r.AddStretchSpacer()
        self.layer_window=wx.Choice(w,choices=[qwindows.LABELS[self.g['settings'].get('window','rectangle')]],size=dip(w,(142,28)))
        self.layer_window.SetSelection(0);self.layer_window.Enable(False)
        self.layer_window.Bind(wx.EVT_CHOICE,lambda e:self.show_window())
        mid(r,self.layer_window);self.form.Add(r,0,wx.EXPAND|wx.TOP,dip(w,9))
        grid=wx.FlexGridSizer(0,4,dip(w,5),dip(w,6));self.cells={}
        for i,label in enumerate(('Rw (%)','全段','约 5 Å','中程')):
            grid.AddGrowableCol(i)
            grid.Add(text(w,label,9,True,DIM),0,wx.ALIGN_LEFT if not i else wx.ALIGN_RIGHT)
        for row,label in enumerate(('随机','√3 × √3','2 × 2')):
            grid.Add(text(w,label,9),0,wx.ALIGN_CENTER_VERTICAL)
            for col in range(3):
                value=text(w,'—',9,True);self.cells[row,col]=value
                grid.Add(value,0,wx.ALIGN_RIGHT|wx.ALIGN_CENTER_VERTICAL)
        self.form.Add(grid,0,wx.EXPAND|wx.TOP,dip(w,12))
        self.form.Add(text(w,'绿色标出每列最低值，跨窗不排名。',9,False,DIM),0,wx.TOP,dip(w,8))
    def show_window(self):
        data=self.pack['data'];key=data['windows'][self.layer_window.Selection]
        self.views=[p for p in self.all_views if p['window']==key]
        for col,sub in enumerate(('full','omit5','predict_far')):
            rows={z['pattern']:z for z in data['layer_rows'] if z['window']==key and z['subset']==sub}
            best=min(z['Rw_eval'] for z in rows.values()) if all(z['converged'] for z in rows.values()) else None
            for row,pattern in enumerate(('random','sqrt3','2x2')):
                z=rows[pattern];v=self.cells[row,col]
                v.SetLabel(f"{z['Rw_eval']:.2f}" if z['converged'] else '未收敛')
                v.SetForegroundColour(WARM if not z['converged'] else ACC if z['Rw_eval']==best else INK)
                v.SetToolTip(f"训练 {z['n_train']} 点，评价 {z['n_eval']} 点，触边参数 {z['bound']}")
        self.settings.Layout()
        self.show_pages(max(0,self.pages.Selection))
    def show_pages(self,index=0):
        self.pages.SetItems([f'{i+1}   '+p['title'] for i,p in enumerate(self.views)])
        self.pages.SetSelection(index);self.actions(True)
        self.draw()
    def draw(self):
        if self.span:self.span.disconnect_events()
        self.fig.clear();p=self.views[self.pages.Selection];self.name.SetLabel(p['title']);self.name.SetToolTip(p['title'])
        note=p['summary']
        if self.method=='shell' and self.g.get('probe')=='neutron' and all(e in self.g['cif'] for e in ('Mg','Mn')):
            note='中子谱中 Mn–O 与 Mg–O 的贡献异号。同号分峰检验不能据此判定 Mn–O 分裂。\n\n'+note
        self.summary.ChangeValue(note);self.summary.SetInsertionPoint(0);self.summary.ShowPosition(0)
        ax=self.ax=self.fig.add_subplot(111)
        self.fig.subplots_adjust(left=.16,bottom=.15,right=.955,top=.86)
        if 'posterior_interval' in p:
            lo,mid,hi=p['posterior_interval']
            ax.axvspan(lo,hi,color='#D8F0EA',label='95% interval')
            ax.bar(p['x'],p['curves']['Draws'],width=.94*(p['x'][1]-p['x'][0]),color=ACC)
            ax.axvline(mid,color='#C5582C',lw=2,label='Median')
            ax.ticklabel_format(axis='x',useOffset=False)
            ax.set_ylabel(p['ylabel'])
            ax.legend(ncol=2,loc='lower left',bbox_to_anchor=(0,1))
        elif 'map' in p:
            Z=np.array(p['map']['z']);v=max(abs(Z.min()),abs(Z.max()),1e-9)
            im=ax.pcolormesh(p['x'],p['map']['widths'],Z,cmap='RdBu_r',shading='auto',vmin=-v,vmax=v)
            ax.set_yscale('log');ax.set_ylabel('Scale (Å)')
            from matplotlib.ticker import ScalarFormatter
            ax.set_yticks(np.array(p['map']['widths'])[::6]);ax.yaxis.set_major_formatter(ScalarFormatter());ax.minorticks_off()
            self.fig.colorbar(im,ax=ax,shrink=.94,pad=.04)
        else:
            lines=p['curves'];obs='Observed' in lines
            if p.get('region'):ax.axvspan(*p['region'],color='#E0EFFB',zorder=-2)
            if 'Lower 95%' in lines:ax.fill_between(p['x'],lines['Lower 95%'],lines['Upper 95%'],color='#D4EAE5',label='95% band')
            for i,(k,y) in enumerate(lines.items()):
                if '95%' in k:continue
                color=('#244663' if obs else ACC,ACC if obs else '#366DB0','#CD5A30','#805CA3','#B69721')[i%5]
                if k=='Observed':
                    ax.plot(p['x'],y,'o',mfc='white',mec=color,ms=3.4,mew=.8,markevery=max(1,len(y)//205),label=k)
                else:
                    ax.plot(p['x'],y,color=color,ls='--' if i==2 else '-',lw=1 if self.method=='bayes' else 1.8,
                            marker='o' if len(y)<18 else None,ms=4,label=k)
            ax.set_ylabel(p['ylabel']);ax.grid(True,axis='y',color=LINE,lw=.6)
            ax.legend(ncol=2 if len(lines)>3 or len(p['x'])<20 else len(lines),loc='lower left',
                      bbox_to_anchor=(0,1.013),fontsize=8.4,borderaxespad=0,columnspacing=.9,handlelength=1.6)
        if p['xlabel']=='Model index':ax.set_xticks([1,2,3],['Single','Split','Continuous'])
        if p['xlabel']=='Direction':ax.set_xticks(p['x'])
        if p['xlabel']=='Jacobian evaluation':
            from matplotlib.ticker import MaxNLocator
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel(p['xlabel']);ax.tick_params(labelsize=9);self.bounds=ax.get_xlim()
        self.span=SpanSelector(ax,self.zoom,'horizontal',useblit=True,button=1,props=dict(facecolor=ACC,alpha=.15))
        self.canvas.draw_idle()
        self.point_text.SetLabel('拖动框选区间，双击还原。下方可切换结果图。')
        self.Layout()
    def point(self,e):
        if self.pack and e.inaxes==self.ax and e.xdata is not None:
            p=self.views[self.pages.Selection]
            i=np.argmin(abs(np.array(p['x'])-e.xdata))
            if 'map' in p:
                j=np.argmin(abs(np.array(p['map']['widths'])-e.ydata))
                msg='尺度 %.4g Å   系数 %.5g'%(p['map']['widths'][j],p['map']['z'][j][i])
            else:msg='     '.join(f'{k}   {v[i]:.5g}' for k,v in list(p['curves'].items())[:4])
            self.point_text.SetLabel(f"{p['x'][i]:.5g}      "+msg)
    def zoom(self,a,b):
        if b>a:self.ax.set_xlim(a,b);self.canvas.draw_idle()
    def reset(self):
        if self.pack:self.zoom(*self.bounds)
    def export_cif(self):
        with wx.FileDialog(self,'保存全区间候选结构',defaultFile='ASE_P2.cif',wildcard='CIF (*.cif)|*.cif',
                           style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            try:Path(dlg.GetPath()).write_text(self.pack['data']['metrics']['model']['compact'],encoding='utf8')
            except OSError as exc:return self.message(str(exc),True)
            self.message('已导出全区间候选结构。')
    def add_candidate(self):
        rec=self.pack['data']['metrics']['model']
        try:g=P.ase_group(self.g,dict(rec,cif=rec['compact']))
        except Exception as exc:return self.message(str(exc),True)
        g.update(title=self.g['title']+' · ASE 候选',cif_name='ASE_P2.cif')
        self.candidate_group=g
        if self.IsModal():self.EndModal(wx.ID_OK)
    def export(self):
        if not self.pack:return
        with wx.DirDialog(self,'选择保存位置，将新建独立子目录') as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            path=Path(dlg.GetPath())/('kailong_'+self.method+'_'+P.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
            try:self.export_to(path)
            except Exception as e:self.message(str(e),True);return
            self.message('已保存至 '+str(path))
    def export_to(self,path):
        P.unpack(dict(self.pack,settings=self.pack['data']['meta']),path)
    def save_figure(self):
        stem=self.method
        if stem=='layer':stem+='_'+self.views[self.pages.Selection]['window']
        with wx.FileDialog(self,'保存当前视图',defaultFile=f'{stem}_{self.pages.Selection+1:02}.png',
                           wildcard='PNG|*.png',style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            path=Path(dlg.GetPath())
            if path.suffix.lower()!='.png':path=Path(str(path)+'.png')
            title=self.fig.text(.5,1.015,self.name.Label,fontfamily='Microsoft YaHei',color=INK,ha='center',fontsize=11)
            try:
                self.fig.savefig(path,dpi=360,bbox_inches='tight')
                self.message('已保存 '+str(path))
            except Exception as exc:self.message(str(exc),True)
            finally:title.remove()
    def busy(self,value):
        self.nav.Enable(not value);self.settings.Enable(not value)
        self.meter.Show(value);self.start.Show(not value);self.stop.Show(value)
        self.foot.Layout();self.right.Layout()
    def run(self):
        if self.job:return
        try:
            values={}
            for k,c in self.controls.items():
                if k=='pattern':values[k]=list(self.patterns)[c.Selection];continue
                if k=='mode':values[k]=('series','paired')[c.Selection];continue
                try:values[k]=int(c.Value) if k in ('iterations','seed','bits','congruence') else float(c.Value)
                except ValueError:raise ValueError(f'请检查“{c.Name}”输入。')
            req=lab.request(self.g,lab.options(self.method,**values),self.owner.data['groups'],
                            self.checked if self.method=='joint3' else None)
        except Exception as exc:self.message(str(exc),True);return
        self.tmp=tempfile.TemporaryDirectory(prefix='kailong2_');self.work=Path(self.tmp.name)
        try:
            (self.work/'input.json').write_bytes(P.encode(req))
            with (self.work/'log.txt').open('wb') as fp:
                self.job=subprocess.Popen([sys.executable,'-B','-X','utf8',str(Path(lab.__file__).resolve()),str(self.work)],
                    cwd=P.ROOT,env=P.subprocess_env(),stdout=fp,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        except Exception as exc:
            self.tmp.cleanup();self.message(str(exc),True);return
        self.busy(True);self.message('正在计算，保留上次结果供查看。');self.meter.SetValue(0);self.timer.Start(150)
    def poll(self,e):
        if not self.job:return
        try:
            p,msg=P.read_json(self.work/'progress')
            self.meter.SetValue(int(p));self.message(f'{p}%    '+msg)
        except (OSError,ValueError):pass
        if self.job.poll() is None:return
        self.timer.Stop();self.job=None;self.busy(False)
        try:
            if (self.work/'error.txt').exists():raise ValueError((self.work/'error.txt').read_text(encoding='utf8'))
            out=self.work/'out'
            if not (out/'result.json').exists():raise ValueError((self.work/'log.txt').read_text(encoding='utf8',errors='replace')[-400:] or '计算进程未正常结束')
            record=dict(data=P.read_json(out/'result.json'),files=P.pack(out))
            self.present(record,'本次计算')
            if self.method=='joint3':
                for i in self.checked:
                    z=self.owner.data['groups'][i]
                    z.setdefault('studies',{})[f"{z['selected']}_0_joint3"]=record
            else:self.g.setdefault('studies',{})[self.record]=record
            self.owner.dirty=True;self.owner.update_title()
        except Exception as exc:
            self.message('计算失败，已保留先前结果。',True)
            wx.MessageBox(str(exc),'请检查输入',wx.ICON_WARNING|wx.OK,self)
        finally:self.tmp.cleanup()
    def cancel(self):
        if not self.job:return
        self.timer.Stop()
        if self.job.poll() is None:self.job.terminate()
        self.job.wait();self.job=None;self.tmp.cleanup();self.busy(False)
        self.message('计算已停止，保留先前结果。')
    def close(self,e):
        if self.job and e.CanVeto() and wx.MessageBox('停止计算并返回精修页？','kailong',wx.YES_NO|wx.NO_DEFAULT,self)!=wx.YES:
            e.Veto();return
        self.cancel()
        if self.IsModal():self.EndModal(wx.ID_OK)
        else:self.Destroy()
