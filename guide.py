"""Modeless task guide; stays available while the user operates the project."""
from widgets import *

TOPICS=[
    ('开始','import',[
        ('先用合成 Ni 验证流程','首次启动会显示一条合成 X 射线 G(r)。按 F9 后，在下方核对晶格常数能否从 3.510 Å 接近 3.552 Å。这项测试检查程序能否找回已知参数。'),
        ('导入自己的谱','Ctrl+N 新建空白工程，Ctrl+I 导入已约化的 G(r)、S(Q) 或 F(Q) 与 CIF，核对探针、列和单位。原始强度只能预览或转换坐标，定量分析需先校正。'),
        ('核对 Q 范围','有倒空间数据时，切换图上方的 F(Q)，检查加窗前后差异。只有 G(r) 时，按原有处理条件选择相同窗和 Q 范围。')]),
    ('精修','tune',[
        ('人工精修','按 Ctrl+R 选择晶相和位点，修改数值、边界和关联。先固定多数参数，逐组释放。数据菜单可添加 Ni + Fe 双相练习。'),
        ('预览与拟合','F5 计算初值，F9 执行单相精修。先核对晶胞及主峰位置，再检查残差、收敛与触界。历史栏可恢复某次计算。'),
        ('查看结构','Ctrl+K 选择晶相并检查原子坐标。常规模式仅等比缩放晶格，人工模式遵循空间群与所设约束。'),
        ('P2 中子专项','匹配指定化学组成和晶体模型后，Shift+F9 比较原子对模型与留出预测。Ctrl+F9 使用 ASE 生成候选结构，回读后再拟合。')]),
    ('联合','wave',[
        ('准备同一样品','数据菜单可添加 Ni 联合模拟谱。按 Ctrl+J 指定衍射数据、权重和两个域各自的拟合范围。'),
        ('先检查峰位','共享晶胞和原子位点，分别处理 PDF 尺度与 Bragg 背景。先预览再逐项释放微结构参数。'),
        ('比较两域误差','按 Ctrl+Shift+J 查看历史、双图和留出结果。主窗口仍保留原 PDF 历史。如需沿用最新主模型，请从精修菜单新建联合设置。')]),
    ('局部','cube',[
        ('选壳与联动','按 Ctrl+L 选择晶相、两端位点和距离壳。先固定基础 σ，仅释放中心。相近或重叠的壳可共享中心或宽度。'),
        ('查看局部配位','Ctrl+Shift+J 进入结果，选择局部配位。起始几何、局部中心与平均结构键角分别列出。短程有序 α 仅用于组成固定且满占的混合子晶格。'),
        ('缺陷与大胞','Ctrl+Shift+M 建立 ASE 超胞、替位与空位。Ctrl+B 可以直接用周期 CIF 或 XYZ，也可按密度随机装箱。设 0 步先检查模型，再启动搜索。Ctrl+Shift+B 查看历史和三维近邻。')]),
    ('分析','compare',[
        ('检查参数','完成精修后按 F4，选择贝叶斯采样或参数辨识度。检查链间一致性与参数相关，可信区间依赖所选模型。'),
        ('检验第一壳','Mn–O 专项检验需适用的含锰结构，比较单峰、双峰与连续分布。只有通过模拟回收和空白检验才支持条件分裂。'),
        ('多谱分析','导入多组可比数据，逐组完成精修后选择多谱联合精修。处理窗不能当作独立重复实验。')]),
    ('导出','export',[
        ('保存工程','Ctrl+S 保存 .klproj，其中包含输入、模型、设置和历史。分享前检查是否包含未公开的数据。'),
        ('复核结果','Ctrl+E 导出当前曲线，导出菜单可另存图谱或完整计算结果。报告时注明探针、窗函数、模型与评价范围。')])]

class Guide(wx.Frame):
    def __init__(self,parent):
        super().__init__(parent,title='kailong   |   使用指南',style=wx.DEFAULT_FRAME_STYLE|wx.FRAME_FLOAT_ON_PARENT)
        self.SetIcon(parent.GetIcon());self.SetFont(font());self.SetBackgroundColour(WHITE)
        self.SetMinSize(dip(self,(575,355)))
        self.SetSize(dip(self,(652,495)))
        stack=bx();self.SetSizer(stack);bar=panel(self,NAV_BG)
        row=bx(True);bar.SetSizer(row);self.buttons=[];pad(row,self,8)
        for i,(title,ic,_) in enumerate(TOPICS):
            b=Btn(bar,title,lambda i=i:self.show_topic(i),ic,'tab',sz=9,h=32)
            row.Add(b,1,wx.TOP|wx.BOTTOM,dip(self,9));self.buttons.append(b)
        pad(row,self,8);put(stack,bar);put(stack,line(self))
        self.page=wx.ScrolledWindow(self,style=wx.VSCROLL|wx.BORDER_NONE)
        self.page.SetBackgroundColour(WHITE);self.page.SetScrollRate(0,12)
        self.layout=bx();self.page.SetSizer(self.layout);put(stack,self.page,proportion=1)
        self.Layout();self.CentreOnParent()
        self.page.Bind(wx.EVT_SIZE,self.resize_text)
        self.copy=[]
    def show_topic(self,i):
        self.page.Freeze()
        try:
            for j,b in enumerate(self.buttons):b.active(j==i)
            self.page.Scroll(0,0);self.layout.Clear(True);self.copy=[]
            col=bx();self.layout.Add(col,1,wx.EXPAND|wx.ALL,dip(self,19))
            for title,body in TOPICS[i][2]:
                put(col,text(self.page,title,11,True,ACC));pad(col,self,5)
                t=text(self.page,'',10,False,INK);self.copy.append((t,body));put(col,t)
                pad(col,self,17)
            self.resize_text()
        finally:self.page.Thaw()
    def resize_text(self,e=None):
        if e:e.Skip()
        width=max(dip(self,210),self.page.GetSize().width-dip(self,62))
        for t,msg in self.copy:
            lines=[];buf=''
            for char in msg:
                if t.GetTextExtent(buf+char)[0]>width and char not in '。，、”）':
                    lines.append(buf);buf=''
                buf+=char
            t.SetLabel('\n'.join(lines+[buf]))
        self.page.Layout();self.page.FitInside()
