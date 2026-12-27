"""Paired history viewer. Keep standard PDF runs and joint fits separate."""
from pathlib import Path
import numpy as np
import wx
from matplotlib.figure import Figure
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from matplotlib.ticker import MaxNLocator
import project as P
import joint35
import pairs40
from widgets import (text,bx,panel,put,mid,pad,font,dip,Btn,cb,INK,WHITE,ACC,BLUE,
                     NAVY,NAV_BG,PALE,DIM,WARM)


def percent(v):
    return '—' if v is None else f'{v:.2f}%'


class JointView(wx.Dialog):
    def __init__(self,parent,g):
        super().__init__(parent,title='Kailong PDF    联合结果与历史    /    '+g['title'],
                         style=wx.DEFAULT_DIALOG_STYLE|wx.RESIZE_BORDER|wx.MAXIMIZE_BOX)
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        self.SetIcon(parent.GetIcon())
        self.rows=g['joint_runs'][::-1]
        self.recipe=None
        root=bx()
        self.SetSizer(root)
        banner=panel(self,NAVY)
        row=bx(True)
        banner.SetSizer(row)
        mid(row,text(banner,'联合精修结果',14,True,WHITE),16)
        labels=[]
        for i,step in enumerate(self.rows):
            s=step['data']['summary']
            tag=step.get('label') or ('预览' if s['preview'] else '精修')
            labels.append(f"#{len(self.rows)-i}     {tag}     /     {step['when']}     /     PDF  {percent(s['pdf_rw'])}      Bragg  {percent(s['bragg_rwp'])}")
        self.history=wx.Choice(banner,choices=labels,size=(dip(self,320),-1))
        self.history.SetSelection(0)
        self.history.Bind(wx.EVT_CHOICE,self.refresh)
        mid(row,self.history,12,1)
        banner.SetMinSize((-1,dip(self,54)))
        put(root,banner)
        cards=bx(True)
        self.metrics=[]
        for title,colour in [('PDF   Rw',ACC),('Bragg   Rwp',BLUE),('联合训练误差',INK),('计算状态',INK)]:
            p=panel(self,PALE if colour==ACC else NAV_BG)
            content=bx()
            p.SetSizer(content)
            value=text(p,'',14,True,colour)
            desc=text(p,'',9,False,DIM,wx.ST_ELLIPSIZE_END)
            content.Add(text(p,title,9,True,DIM),0,wx.LEFT|wx.TOP,dip(self,10))
            content.Add(value,0,wx.LEFT|wx.TOP,dip(self,7))
            content.Add(desc,0,wx.EXPAND|wx.ALL,dip(self,9))
            self.metrics.append((value,desc))
            put(cards,p,3,1)
        root.Add(cards,0,wx.EXPAND|wx.ALL,dip(self,5))
        pages=self.pages=wx.Notebook(self)
        graph=panel(pages)
        pages.AddPage(graph,'双域图谱')
        plot=bx()
        graph.SetSizer(plot)
        bar=bx(True)
        self.diff=cb(graph,'差值平移',True,self.draw)
        self.ticks=cb(graph,'反射标记',True,self.draw)
        self.bg=cb(graph,'背景',False,self.draw)
        self.mean=cb(graph,'对照平均结构',False,self.draw)
        for item in (self.diff,self.ticks,self.bg,self.mean):mid(bar,item,7)
        bar.AddStretchSpacer()
        mid(bar,text(graph,'滚轮缩放   ·   双击还原   ·   浅橙色为留出区',9,False,DIM),10)
        plot.Add(bar,0,wx.EXPAND|wx.ALL,dip(self,5))
        self.fig=Figure(figsize=(8,4),dpi=96)
        self.canvas=FigureCanvasWxAgg(graph,-1,self.fig)
        self.canvas.SetMinSize((50,50))
        self.canvas.mpl_connect('scroll_event',self.zoom)
        self.canvas.mpl_connect('button_press_event',lambda e:self.draw() if e.dblclick else None)
        put(plot,self.canvas,0,1)
        details=panel(pages)
        pages.AddPage(details,'参数与诊断')
        info=bx()
        details.SetSizer(info)
        self.notes=wx.TextCtrl(details,style=wx.TE_READONLY|wx.TE_MULTILINE|wx.BORDER_NONE,
                               size=(-1,dip(self,115)))
        self.notes.SetBackgroundColour(NAV_BG)
        self.notes.SetForegroundColour(INK)
        self.notes.SetFont(font(10))
        put(info,self.notes,6)
        self.table=wx.ListCtrl(details,style=wx.LC_REPORT|wx.BORDER_NONE|wx.LC_HRULES)
        self.table.SetFont(font(9))
        for i,(k,w) in enumerate(zip(('参数','含义','单位','初值','结果','下限','上限','状态'),(140,163,62,108,120,99,99,82))):
            self.table.InsertColumn(i,k,width=dip(self,w))
        put(info,self.table,4,1)
        self.local=[]
        if any(r['data']['summary'].get('local_pairs') or r['data']['summary'].get('order') for r in self.rows):
            page=panel(pages)
            pages.AddPage(page,'局部配位')
            content=bx()
            page.SetSizer(content)
            for title,keys,widths,ratio in [
                ('选中壳层   ·   起始几何和局部拟合值，距离以 Å 计',
                 ('编号','相','位点 A – B','起始距离','中心','基础 σ','多重性','A 周围 B','B 周围 A','状态'),
                 (50,45,155,96,95,95,75,85,85,145),3),
                ('平均结构键角   ·   由最终晶胞与坐标推算，局部径向修正不改变方向',
                 ('相','壳层编号','位点 – 顶点 – 位点','夹角 (°)','多重性'),(60,120,300,130,88),3),
                ('同一子晶格的短程有序   ·   α = 0 为随机混合',
                 ('相','位点组','壳层区间 (Å)','α','状态'),(60,220,210,135,110),2)]:
                put(content,text(page,title,10,True,INK),6)
                tab=wx.ListCtrl(page,style=wx.LC_REPORT|wx.BORDER_NONE|wx.LC_HRULES,size=(-1,40))
                tab.SetFont(font(9))
                for i,(key,width) in enumerate(zip(keys,widths)):tab.InsertColumn(i,key,width=dip(self,width))
                put(content,tab,4,ratio)
                self.local.append(tab)
        root.Add(pages,1,wx.EXPAND|wx.LEFT|wx.RIGHT,dip(self,10))
        footer=bx(True)
        mid(footer,Btn(self,'导出整套结果',self.export,'export','edge'),4)
        mid(footer,Btn(self,'保存图谱',self.save,'plot','edge'),4)
        self.notice=text(self,'',9,True,WARM,wx.ST_ELLIPSIZE_END)
        mid(footer,self.notice,10,1)
        mid(footer,Btn(self,'关闭',self.Close,kind='edge'),4)
        mid(footer,Btn(self,'采用此轮续修',self.resume,'tune','main'),4)
        root.Add(footer,0,wx.EXPAND|wx.ALL,dip(self,10))
        area=wx.Display(self).GetClientArea()
        self.SetMinSize((min(dip(self,805),area.width),min(dip(self,564),area.height)))
        self.SetSize((min(dip(self,1110),area.width-14),min(dip(self,820),area.height-14)))
        self.CentreOnParent()
        self.refresh()

    def refresh(self,event=None):
        self.step=self.rows[self.history.Selection]
        data=self.step['data']
        s=data['summary']
        cfg=self.step['settings']
        def card(i,val,desc):
            label,detail=self.metrics[i]
            label.SetLabel(val)
            detail.SetLabel(desc)
            detail.SetToolTip(desc)
            label.Parent.Layout()
        for i,k in enumerate(('pdf','bragg')):
            card(i,percent(s['pdf_rw' if not i else 'bragg_rwp']),
                 '训练 '+percent(s[k+'_train'])+'    留出 '+percent(s[k+'_holdout']))
        card(2,percent(s['joint_score']),f"Bragg 权重  {100*s['weight']:.1f}%    /    {s['loss']}")
        status='已预览' if s['preview'] else '已收敛' if s['converged'] else '未收敛'
        card(3,status,f"导数秩  {s['rank']} / {len(s['free'])}     触界  {len(s['bounds'])} 项")
        self.ticks.Enable(bool(data['bragg']))
        self.mean.Enable('average' in data['pdf'])
        self.bg.Enable(bool(data['bragg']))
        self.notice.SetLabel('请查看参数与诊断' if s['bounds'] or s['rank']<len(s['free']) or s['converged'] is False else s['scope'])
        messages=[s['scope']+'    /    '+str(s['ranges']['window'])+
                  f"    /    训练点数  PDF {s['n_pdf']}   Bragg {s['n_bragg']}    /    计算 {s['evaluations']} 次"]
        if s['condition'] is not None:messages.append(f"归一化导数条件数  {s['condition']:.4g}")
        if s['stress_scale_mpa']:
            q=s['stress_scale_mpa']
            messages.append(f"假定 E = {cfg['elastic_gpa']:g} GPa    等效应力量级    ab {q['ab']:.4g} MPa    c {q['c']:.4g} MPa")
        for a,b,c in s['correlations']:messages.append(f'导数余弦  {a}   /   {b}    {c:.5f}')
        self.notes.ChangeValue('\n'.join(messages+s['notes']))
        self.notes.ShowPosition(0)
        if self.local:self.show_local(s)
        tab=self.table
        tab.DeleteAllItems()
        specs={**pairs40.parameter_table(cfg)[0],**cfg['manual']['params'],**cfg['micro']}
        for k,f in sorted(specs.items(),key=lambda pair:pair[0] not in s['free']):
            status='触界' if k in s['bounds'] else '释放' if k in s['free'] else '关联' if f.get('tie') else '固定'
            i=tab.InsertItem(tab.ItemCount,k)
            fields=(f['label'],f['unit'],f"{f['value']:.7g}",f"{s['values'][k]:.8g}",f"{f['min']:.6g}",f"{f['max']:.6g}",status)
            for j,v in enumerate(fields,1):tab.SetItem(i,j,str(v))
            tab.SetItemTextColour(i,WARM if status=='触界' else ACC if status=='释放' else DIM)
        self.Layout()
        self.draw()

    def show_local(self,s):
        for tab in self.local:tab.DeleteAllItems()
        def insert(index,fields,bound=False):
            tab=self.local[index]
            i=tab.InsertItem(tab.ItemCount,str(fields[0]))
            for j,v in enumerate(fields[1:],1):tab.SetItem(i,j,str(v))
            if bound:tab.SetItemTextColour(i,WARM)
        def value(x):return '—' if x is None else f'{x:.5f}'
        for r in s.get('local_pairs',[]):
            keys=['pair'+str(r['rule'])+'.'+k for k in ('center','width')]
            hit=[label for label,k in zip(('中心','宽度'),keys) if k in s['bounds']]
            links=' / '.join(x for x in (r['center_link'],r['width_link']) if x)
            state='排除' if r['excluded'] else '、'.join(hit)+'触界' if hit else links or '独立'
            insert(0,(r['rule'],r['phase'],r['a']+' – '+r['b'],value(r['d']),value(r['center']),
                      value(r['width']),r['mult'],f"{r['coord_a']:.4g}",f"{r['coord_b']:.4g}",state),bool(hit))
        for r in s.get('angles',[]):
            insert(1,(r['phase'],f"{r['rule_a']} / {r['rule_b']}",' – '.join(r[k] for k in ('outer_a','vertex','outer_b')),
                      f"{r['degrees']:.4f}",r['multiplicity']))
        for i,r in enumerate(s.get('order',[]),1):
            key=f'order{i}.alpha'
            hit=key in s['bounds']
            insert(2,(r['phase'],r['sites'],f"[{r['lo']:.4f}, {r['hi']:.4f})",value(r['alpha']),
                      '触界' if hit else '释放' if key in s['free'] else '固定'),hit)
        for i,tab in enumerate(self.local):
            if not tab.ItemCount:insert(i,('—','本轮无记录'))

    def draw(self):
        data=self.step['data']
        self.fig.clear()
        count=2 if data['bragg'] else 1
        self.fig.subplots_adjust(left=.088,right=.976,top=.95,bottom=.12,hspace=.46)
        for i,key in enumerate(('pdf','bragg')[:count]):
            v=data[key]
            ax=self.fig.add_subplot(count,1,i+1)
            x=np.asarray(v['d' if i else 'r'])
            y=np.asarray(v['obs'])
            calc=np.asarray(v['calc'])
            delta=y-calc
            lo=min(y.min(),calc.min())
            span=max(1.e-10,max(y.max(),calc.max())-lo)
            ax.plot(x,y,'o',color=BLUE,markersize=2.6,alpha=.6,mfc='none',mew=.65,label='Obs.')
            ax.plot(x,calc,color='#DA6439',lw=1.3,label='Calc.')
            if not i and self.mean.Value and 'average' in v:
                ax.plot(x,v['average'],ls='--',color='#74619B',lw=1.2,label='Average (fixed)')
            if i and self.bg.Value:ax.plot(x,v['bkg'],color='#7960A3',lw=1.,label='Background')
            if i and self.ticks.Value:
                for j,phase in enumerate(v['phases']):
                    xx=[r['d'] for r in v['reflections'] if r['phase']==phase]
                    lo-=span*.078
                    ax.plot(xx,np.full(len(xx),lo),'|',ms=5,color=('#576585',ACC,WARM)[j%3],label=phase)
            y0=lo-.11*span-delta.max() if self.diff.Value else 0.
            ax.axhline(y0,color='#9FB0BB',lw=.6)
            ax.plot(x,y0+delta,color=ACC,lw=.95,label='Obs. - Calc.')
            cuts=np.flatnonzero(np.diff(np.r_[False,~np.asarray(v['train'],bool),False]))
            edges=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]]
            for a,b in cuts.reshape(-1,2):ax.axvspan(edges[a],edges[b],facecolor='#FEE5C1',alpha=.65,zorder=-1)
            ax.set_xlim(x[0],x[-1])
            ax.set_ylim(top=max(y.max(),calc.max(),y0+delta.max())+.24*span)
            ax.yaxis.set_major_locator(MaxNLocator(5))
            ax.set_ylabel('Intensity (a.u.)' if i else ('G* (a.u.)' if '*' in data['summary']['scope'] else 'G(r)'))
            ax.set_xlabel('d (Å)' if i else 'r (Å)',labelpad=1)
            ax.legend(ncols=7,loc='upper right',fontsize=8,frameon=False,handlelength=1.8,columnspacing=1.1)
        self.canvas.draw()

    def zoom(self,event):
        if event.inaxes is None or event.xdata is None:return
        ax=event.inaxes
        pos=event.xdata
        a,b=ax.lines[0].get_xdata()[[0,-1]]
        x,y=pos+(np.asarray(ax.get_xlim())-pos)*(.75 if event.step>0 else 1.33333333)
        if y-x>(b-a)*1.e-5:
            ax.set_xlim(max(x,a),min(y,b))
            self.canvas.draw_idle()

    def export(self):
        with wx.DirDialog(self,'选择保存位置，自动创建独立子目录') as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            folder=Path(dlg.GetPath())/('joint_'+P.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
        try:
            P.unpack(self.step,folder)
            self.notice.SetLabel('结果已导出')
            self.notice.SetToolTip(str(folder))
        except Exception as exc:wx.MessageBox(str(exc),'导出失败',parent=self)

    def save(self):
        with wx.FileDialog(self,'保存当前视图',defaultFile='Bragg_PDF',
                           wildcard='PNG (*.png)|*.png|SVG (*.svg)|*.svg',style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            path=Path(dlg.GetPath()).with_suffix(('.png','.svg')[dlg.GetFilterIndex()])
        try:self.fig.savefig(path,dpi=300,bbox_inches='tight')
        except Exception as exc:wx.MessageBox(str(exc),'保存失败',parent=self)

    def resume(self):
        self.recipe=joint35.adopt(self.step['settings'],self.step['data'])
        self.EndModal(wx.ID_OK)
