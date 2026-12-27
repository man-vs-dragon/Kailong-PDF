"""Parameter inspector. Edits update the draft only, never the last result."""
from widgets import *
import math
import qwindows
from copy import deepcopy
# label, lower, upper, fallback, tip
SINGLE={
 's':('晶格比例',.94,1.06,1,'保持晶角和轴比，三个晶轴等比缩放'),
 'sigma':('配对 σ',.015,.38,.11,'统一高斯配对宽度 (Å)'),
 'qdamp':('Qdamp',0,.18,.025,'实空间振幅阻尼 (Å⁻¹)'),
 'scale':('强度尺度',0,math.inf,1,'自由时按非负最小二乘解析估计')}
def num(v):
    return f'{v:.7g}' if v is not None else '—'
def trace_info(g):
    step=P.current(g)
    if not step:return {}
    return step['data']['series'][g['trace']]

FIXED_BG='#FFF4DF'
INVALID_BG='#FFE4DA'

class Inspector(wx.ScrolledWindow):
    """Only a fully validated draft is written back to the active sample."""
    def __init__(self,w,owner):
        super().__init__(w,style=wx.VSCROLL|wx.BORDER_NONE)
        self.SetBackgroundColour(WHITE)
        self.SetScrollRate(0,12)
        self.owner=owner
        self.body=bx()
        self.SetSizer(self.body)
        self.loading=True
        self.g=None
        self.problem=''
        self.problem_field=None
        self.problem_message=None

    def header(self,title,scope):
        row=bx(True)
        mid(row,text(self,title,11,True))
        row.AddStretchSpacer()
        mid(row,text(self,scope,9,True,ACC))
        self.s.Add(row,0,wx.EXPAND)

    def load(self,g):
        self.loading=True
        self.Freeze()
        try:
            self.Scroll(0,0)
            self.body.Clear(True)
            self.s=bx()
            self.body.Add(self.s,0,wx.EXPAND|wx.ALL,dip(self,13))
            self.g=g
            self.problem=''
            self.problem_field=None
            self.problem_message=None
            self.entries={}
            self.wins={}
            self.errors={}
            if not g:
                self.header('精修设置','')
                pad(self.s,self,8)
                put(self.s,text(self,'选择数据集后可设置精修参数。',9,False,DIM))
                return

            tr=trace_info(g)
            self.schema=SINGLE
            self.ranges(g['settings'])
            pad(self.s,self,13)
            put(self.s,line(self))
            pad(self.s,self,12)
            if 'manual' in g['settings']:
                self.manual_panel(g['settings']['manual'],tr)
            else:
                ordinary=tr if 'manual' not in tr else {}
                self.parameters(g['settings']['controls'],ordinary)
                self.actions(bool(ordinary))
                pad(self.s,self,9)
                put(self.s,Btn(self,'人工精修 · 位点与多相',self.owner.edit_model,'tune','edge',
                               '编辑晶轴、原子坐标、Uiso、占位率与约束关系  Ctrl+R',h=34))
            self.inputs(g)
            self.update_counts()
        finally:
            self.Layout()
            self.FitInside()
            self.Thaw()
            self.loading=False

    def manual_panel(self,cfg,tr):
        params=cfg['params']
        phases=cfg['phases']
        self.header('人工精修',f"{len(phases)} 相")
        pad(self.s,self,6)
        n=sum(p['free'] for p in params.values())
        m=sum(bool(p['tie']) for p in params.values())
        put(self.s,text(self,f'释放 {n}   ·   关联 {m}   ·   固定 {len(params)-n-m}',10,False,DIM))
        pad(self.s,self,9)
        put(self.s,Btn(self,'编辑参数与约束     Ctrl+R',self.owner.edit_model,'tune','main',h=37))
        pad(self.s,self,7)
        row=bx(True)
        adopt=Btn(self,'采用结果',self.adopt,'copy','edge','将当前计算结果作为下一轮初值',h=32)
        ready=tr.get('manual') and P.current(self.g)['settings']['manual']['phases']==phases
        adopt.Enable(bool(ready))
        row.Add(adopt,1)
        pad(row,self,6)
        row.Add(Btn(self,'切回常规',self.reset,'undo','edge','保留历史，恢复常规单相模型',h=32),1)
        put(self.s,row)
        pad(self.s,self,13)
        self.header('晶相与结构','点击查看晶胞')
        for phase in phases:
            pid=phase['id']
            pad(self.s,self,6)
            label=phase['name']
            if len(label)>19:label=label[:16]+'…'
            put(self.s,Btn(self,pid.upper()+'  '+label,lambda pid=pid:self.owner.inspect_structure(pid),
                           'cube','edge',phase['name'],h=32))
            keys=[pid+'.'+k for k in ('a','b','c','scale')]
            vals=tr['manual']['values'] if ready and not P.modified(self.g) else {k:params[k]['value'] for k in keys}
            desc='  '.join(f"{k.split('.')[-1]} {vals[k]:.5g}" for k in keys[:3])
            put(self.s,text(self,desc,9,False,DIM))
        pad(self.s,self,11)
        choice='等权' if cfg['loss']=='linear' else '稳健'
        put(self.s,text(self,f"{choice}    ·    ATG 保底 {cfg['capacity']:g}%    ·    上限 {cfg['max_nfev']} 次",9,False,DIM))
        if cfg.get('exclude'):
            ranges='、'.join(f'{x:g}–{y:g}' for x,y in cfg['exclude'])
            put(self.s,text(self,'留出 '+ranges+' Å',9,False,ACC,wx.ST_ELLIPSIZE_END))

    def ranges(self,conf):
        self.header('数据区间',P.PROBES[self.g.get('probe','xray')]+(' · 人工' if 'manual' in conf else '单相'))
        fields=(
                [
                    ('qmin','Q 下限 (Å⁻¹)',None),('qmax','Q 上限 (Å⁻¹)',None),
                    ('rmin','r 下限 (Å)',None),('rmax','r 上限 (Å)',None)])
        pad(self.s,self,9)
        grid=wx.FlexGridSizer(0,2,dip(self,7),dip(self,11))
        for i in range(2):
            grid.AddGrowableCol(i,1)
        for key,label,values in fields:
            col=bx()
            put(col,text(self,label,9,False,DIM))
            pad(col,self,3)
            size=dip(self,(84,28))
            if values:
                ctrl=wx.Choice(self,choices=[str(v) for v in values],size=size)
                ctrl.SetStringSelection(str(conf[key]))
                ctrl.Bind(wx.EVT_CHOICE,self.edit)
            else:
                ctrl=wx.TextCtrl(self,value=str(conf[key]) if key.startswith('q') else num(conf[key]),size=size)
                ctrl.SetToolTip('输入生成 G(r) 时使用的 Q 范围。' if key[0]=='q'
                                else '设定实空间拟合距离范围，需包含至少 25 个数据点。')
                ctrl.Bind(wx.EVT_TEXT,self.edit)
            ctrl.SetName(label)
            self.wins[key]=ctrl
            put(col,ctrl)
            grid.Add(col,0,wx.EXPAND)
        self.s.Add(grid,0,wx.EXPAND)
        self.range_error=self.error_label(self.s)
        pad(self.s,self,7)
        src=bool(self.g.get('spectrum'))
        row=bx(True);mid(row,text(self,'Q 窗函数' if src else '输入谱所用窗',9,True))
        self.window=wx.Choice(self,choices=list(qwindows.LABELS.values()),size=dip(self,(139,28)))
        self.window.SetSelection(list(qwindows.LABELS).index(conf.get('window','rectangle')))
        self.window.Bind(wx.EVT_CHOICE,self.edit)
        row.AddStretchSpacer();mid(row,self.window);put(self.s,row);pad(self.s,self,5)
        put(self.s,text(self,'切换后同步重算实验谱和模型。' if src else '已有 G(r) 只匹配模型，不重复加窗。',9,False,DIM))
        if self.g.get('probe')=='neutron':
            pad(self.s,self,7)
            put(self.s,Btn(self,'P2 面内排列与预测检验',lambda:self.owner.open_lab('layer'),'cube','edge',h=31))

    def parameters(self,controls,tr):
        scope='坐标与占位固定'
        self.header('结构与峰形',scope)
        pad(self.s,self,5)
        put(self.s,text(self,'勾选参与精修，取消勾选固定数值。',9,False,DIM))
        pad(self.s,self,6)
        row=bx(True)
        self.count=text(self,'',9,True,ACC)
        mid(row,self.count)
        row.AddStretchSpacer()
        for label,free in [('全部精修',True),('全部固定',False)]:
            btn=Btn(self,label,lambda v=free:self.switch(v),kind='link',h=26,sz=9,
                    hint='作用于当前数据集全部参数。')
            mid(row,btn)
        self.s.Add(row,0,wx.EXPAND)

        names=['精修','参数','初值 / 固定值','当前结果']
        captions=[text(self,h,9,True,DIM,wx.ALIGN_RIGHT if i==3 else wx.ALIGN_LEFT)
                  for i,h in enumerate(names)]
        self.col_widths=(dip(self,28),dip(self,56),None,dip(self,76))
        pad(self.s,self,4)
        self.parameter_row(self.s,captions)
        stage=controls
        for key in self.schema:
            self.field(self.s,key,stage,tr)

    def parameter_row(self,sizer,items):
        row=bx(True)
        for idx,(obj,width) in enumerate(zip(items,self.col_widths)):
            if idx:
                pad(row,self,6)
            if width:
                if isinstance(obj,wx.CheckBox):
                    # Center the native checkbox without enlarging its hit box.
                    cell=bx()
                    cell.SetMinSize((width,-1))
                    cell.Add(obj,0,wx.ALIGN_CENTER_HORIZONTAL)
                    row.Add(cell,0,wx.ALIGN_CENTER_VERTICAL)
                else:
                    obj.SetMinSize((width,-1))
                    mid(row,obj)
            else:
                mid(row,obj,weight=1)
        sizer.Add(row,0,wx.EXPAND)

    def error_label(self,sizer):
        err=text(self,'',9,False,WARM)
        err.Hide()
        sizer.Add(err,0,wx.TOP|wx.EXPAND,dip(self,3))
        return err

    def field(self,sizer,key,stage,tr):
        label,mn,mx,default,desc=self.schema[key]
        free=wx.CheckBox(self,label='')
        free.SetValue(key not in stage['fixed'])
        free.SetName('精修 '+label)
        free.SetToolTip('勾选参与精修。取消勾选时，空白初值将采用当前结果或默认值。')
        free.Bind(wx.EVT_CHECKBOX,lambda e:self.toggle(key))
        v=stage['values'].get(key)
        ent=wx.TextCtrl(self,value='' if v is None else repr(v),size=dip(self,(68,26)),style=wx.TE_RIGHT)
        ent.SetFont(font(9,False,'Arial'))
        ent.SetHint('自动')
        ent.SetName(label)
        ent.Bind(wx.EVT_TEXT,self.edit)
        cap=text(self,label,9)
        bounds=f'{mn:g} 至 {mx:g}' if math.isfinite(mx) else f'不小于 {mn:g}'
        tip=desc+f'\n范围 {bounds}，默认 {default:g}'
        cap.SetToolTip(tip)
        ent.SetToolTip(tip)
        cur=tr.get('values',{}).get(key)
        shown='—' if cur is None else f'{cur:.6f}'
        val=text(self,shown,10,False,ACC,wx.ALIGN_RIGHT)
        val.SetFont(font(10,False,'Arial'))
        if val.GetTextExtent(shown)[0]>self.col_widths[-1]:
            val.SetLabel(f'{cur:.3g}')
        val.SetToolTip(tip if cur is None else str(cur)+'\n'+desc)
        self.entries[key]=(free,ent,cur)
        pad(sizer,self,5)
        self.parameter_row(sizer,[free,cap,ent,val])
        self.errors[key]=self.error_label(sizer)
        self.style_field(key)

    def actions(self,has_result):
        pad(self.s,self,11)
        row=bx(True)
        adopt=Btn(self,'采用结果',self.adopt,'copy','edge',
                  '用当前谱的结果填入所有可编辑初值和固定值，保留勾选状态。',sz=9)
        adopt.Enable(has_result)
        row.Add(adopt,1)
        pad(row,self,8)
        row.Add(Btn(self,'恢复默认',self.reset,'undo','edge',
                    '恢复当前样品的自动初值与勾选状态。保留数据区间与其他样品的设置。',sz=9),1)
        self.s.Add(row,0,wx.EXPAND)
        pad(self.s,self,7)
        tip='留空自动取初值。勾选强度尺度时自动匹配。'
        put(self.s,text(self,tip,9,False,DIM))

    def inputs(self,g):
        pad(self.s,self,12)
        put(self.s,line(self))
        pad(self.s,self,10)
        self.header('原始输入' if 'manual' in g['settings'] else '输入文件','')
        for prefix,key in [('G(r)','gr_name'),('CIF','cif_name')]:
            pad(self.s,self,5)
            name=text(self,prefix+'   '+g[key],9,False,DIM,wx.ST_ELLIPSIZE_MIDDLE)
            name.SetMinSize((dip(self,85),-1))
            name.SetToolTip(g[key])
            put(self.s,name)

    def update_counts(self):
        if not self.entries:return
        total=len(self.entries)
        n=sum(flag.Value for flag,_,_ in self.entries.values())
        self.count.SetLabel(f'精修 {n}   ·   固定 {total-n}')
    def style_field(self,k):
        flag,ent,c=self.entries[k]
        fixed=not flag.Value
        if fixed and not ent.Value.strip():
            ent.ChangeValue(num(c if c is not None else self.schema[k][3]))
        editable=not (k=='scale' and not fixed)
        ent.Enable(editable)
        if not editable:
            ent.ChangeValue('')
        ent.SetBackgroundColour(FIXED_BG if fixed else WHITE)
        ent.Refresh()

    def toggle(self,k):
        self.style_field(k)
        self.edit()

    def switch(self,free):
        for k,(flag,ent,c) in self.entries.items():
            flag.SetValue(free)
            self.style_field(k)
        self.edit()

    def reset(self):
        if self.g and 'manual' in self.g['settings']:
            if self.owner.ask('切回原始单相模型？保留计算历史，移除当前手动设置。'):
                self.owner.apply_model(None)
            return
        for k,(flag,ent,c) in self.entries.items():
            flag.SetValue(True)
            ent.ChangeValue('')
            self.style_field(k)
        self.edit()

    def adopt(self):
        if self.g and 'manual' in self.g['settings']:
            import manual
            try:
                cfg=self.g['settings']['manual']
                if not P.current(self.g) or P.current(self.g)['settings'].get('manual',{}).get('phases')!=cfg['phases']:
                    raise ValueError('请先按 F9 计算当前手动模型。')
                new=manual.adopt(cfg,trace_info(self.g))
                manual.validate(new,self.g['probe'])
                self.owner.apply_model(new)
            except ValueError as e:self.owner.warn(e)
            return
        for flag,ent,c in self.entries.values():
            if c is not None and ent.Enabled:
                ent.ChangeValue(num(c))
        self.edit()

    def reveal(self,field,message):
        # Native focus scrolling only reveals the editor, not the message below it.
        field.SetFocus()
        y=self.GetViewStart()[1]
        unit=self.GetScrollPixelsPerUnit()[1]
        top=field.GetPosition().y
        spill=message.GetRect().GetBottom()+6-self.ClientSize.height
        if top<0:
            self.Scroll(0,max(0,y+top//unit))
        elif spill>0:
            self.Scroll(0,y+math.ceil(spill/unit))

    def focus_problem(self):
        if self.problem_field:
            self.reveal(self.problem_field,self.problem_message)

    def check_ranges(self,settings):
        bad=[]
        msg=''
        for key,w in self.wins.items():
            try:
                v=float(w.GetStringSelection() if isinstance(w,wx.Choice) else w.Value)
                if not math.isfinite(v):
                    raise ValueError
                settings[key]=int(v) if key=='order' else v
            except ValueError:
                bad.append(key)
                msg='请填写有效的区间数值。'
        if not bad:
            try:
                P.validate(settings,self.g['kind'])
            except ValueError as exc:
                if not 0<=settings['qmin']<settings['qmax']<=40:
                    msg='Q 范围须满足 0 ≤ 下限 < 上限 ≤ 40 Å⁻¹。'
                    bad=['qmin','qmax']
                else:
                    msg='r 范围须满足 0 < 下限 < 上限 ≤ 80 Å。'
                    bad=['rmin','rmax']
        for key,w in self.wins.items():
            if isinstance(w,wx.TextCtrl):
                w.SetBackgroundColour(INVALID_BG if key in bad else WHITE)
                w.Refresh()
        self.range_error.SetLabel(msg)
        self.range_error.Show(bool(msg))
        if bad:
            self.problem=msg
            self.problem_field=self.wins[bad[0]]
            self.problem_message=self.range_error

    def edit(self,e=None):
        if self.loading or not self.g:
            return
        settings=deepcopy(self.g['settings'])
        spec={'values':{},'fixed':[]}
        self.problem=''
        self.problem_field=None
        self.problem_message=None
        self.check_ranges(settings)
        for k,(flag,ent,c) in self.entries.items():
            lab,mn,mx,default,desc=self.schema[k]
            msg=''
            if ent.Value.strip() or not flag.Value:
                try:
                    v=float(ent.Value)
                except ValueError:
                    v=math.nan
                if not (math.isfinite(v) and mn<=v<=mx):
                    msg=(f'{lab} 应在 {mn:g} 至 {mx:g} 之间。' if math.isfinite(mx)
                         else f'{lab} 应为不小于 {mn:g} 的有限数值。')
                    if not self.problem:
                        self.problem=msg
                        self.problem_field=ent
                        self.problem_message=self.errors[k]
                else:
                    spec['values'][k]=v
                    if not flag.Value:
                        spec['fixed'].append(k)
            ent.SetBackgroundColour(INVALID_BG if msg else WHITE if flag.Value else FIXED_BG)
            ent.Refresh()
            self.errors[k].SetLabel(msg)
            self.errors[k].Show(bool(msg))
        if not self.problem:
            if 'manual' not in settings:settings['controls']=spec
            if self.window.Selection or 'window' in settings:
                settings['window']=tuple(qwindows.LABELS)[self.window.Selection]
            self.g['settings']=settings
        self.update_counts()
        self.Layout()
        self.FitInside()
        if self.problem_field and self.problem_field.HasFocus():
            self.focus_problem()
        self.owner.edited(self.problem)
