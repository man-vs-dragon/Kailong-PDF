"""Non-modal crystal view for kailong. Fractional coordinates always use the CIF basis."""
from functools import lru_cache
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import math

import wx
import numpy as np
from matplotlib.artist import Artist
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import proj3d

import project as P
import userfit

INK = '#153449'
TEAL = '#007B77'
MUTED = '#536D7F'
COLORS = {'Li':'#269D72', 'Mn':'#8564C8', 'O':'#E75847', 'Ni':'#14848A',
          'Na':'#4B6CC3', 'Fe':'#A75439', 'Co':'#3164A4', 'C':'#556978',
          'Vacancy':'#C7D5DF'}
EXTRA = ('#C88816','#4496D6','#AA6190','#827B3C','#428496','#AD6C43')
CORNERS = np.array(list(product((0,1),repeat=3)),float)
EDGES = [(i,i ^ bit) for i in range(8) for bit in (1,2,4) if not i & bit]


class UnitCell:
    """Group coincident atoms without erasing partial occupancy or vacancies."""
    def __init__(self,cif_text):
        if not isinstance(cif_text,str) or '_atom_site_fract_x' not in cif_text.lower():
            raise ValueError('请载入包含分数坐标的单相 CIF 文本。')
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/'structure.cif'
            path.write_text(cif_text.lstrip('\ufeff'),encoding='utf-8')
            try:
                self.cell,self.A,_,self.group,atoms,_=userfit._crystal(path)
            except Exception as exc:
                raise ValueError(f'无法解析晶体结构，请检查 CIF 晶胞、对称操作及原子表。\n{exc}') from exc
        self.corners=CORNERS@self.A.T
        self.positions=[]
        self.species=[]
        self.rows=[]
        for point,element,occ in atoms:
            point=np.where(np.minimum(point,1.-point)<1.e-8,0.,point)
            idx=next((i for i,x in enumerate(self.positions)
                      if np.max(abs((x-point+.5)%1.-.5))<2.e-5),None)
            if idx is None:
                idx=len(self.positions)
                self.positions.append(point)
                self.species.append([])
            self.species[idx].append((element,occ))
        self.colors={}
        for idx,parts in enumerate(self.species):
            for e,o in parts:
                self.colors.setdefault(e,COLORS.get(e,EXTRA[len(self.colors)%len(EXTRA)]))
                self.rows.append((idx,e,*self.positions[idx],o))
            unused=1.-sum(occ for _,occ in parts)
            if unused>1.e-5:
                parts.append(('Vacancy',unused))
                self.colors['Vacancy']=COLORS['Vacancy']
        self.glyphs=[tuple((self.colors[e],o) for e,o in parts) for parts in self.species]
        self.colors=dict(sorted(self.colors.items(),key=lambda pair:pair[0]=='Vacancy'))

    def cartesian(self,boundary,repeat=1):
        # Images at x=1, y=1, z=1 are optional; count the original site only once.
        points=[]; ids=[]
        for idx,f in enumerate(self.positions):
            edges=[np.arange(n+int(boundary and v==0.))+v for n,v in zip((repeat,repeat,1),f)]
            for p in product(*edges):
                points.append(p); ids.append(idx)
        return np.array(points)@self.A.T, np.array(ids)


@lru_cache(maxsize=64)
def _sphere(parts,diameter,selected):
    """Rasterized spheres with angular fractions for each component on a shared site."""
    n=diameter
    v=(2*np.arange(n)+1)/n-1
    x,y=np.meshgrid(v,v)
    r=np.hypot(x,y)
    z=np.sqrt(np.clip(1-x*x-y*y,0,1))
    light=np.maximum(0.,-.38*x+.54*y+.75*z)
    alpha=np.clip((1.-r)*n/2+.5,0.,1.)
    angle=(np.arctan2(x,y)/(2*np.pi))%1.
    index=np.searchsorted(np.cumsum([o for _,o in parts]),angle)
    color=np.array([to_rgb(c) for c,_ in parts])[np.minimum(index,len(parts)-1)]
    rgb=color*(.57+.51*light[:,:,None])+.28*light[:,:,None]**13
    if selected:
        rgb[r>.89]=to_rgb('#F7AB21')
    return np.uint8(np.clip(np.dstack([rgb,alpha]),0,1)*255)


class AtomLayer(Artist):
    """Project the 3D sites for each camera position and draw back to front."""
    def __init__(self,model,update_triad):
        super().__init__()
        self.model=model
        self.update_triad=update_triad
        self.selected=None
        self.points,self.ids=model.cartesian(True)
        self.hit=[]
        self.set_zorder(5)

    def draw(self,renderer):
        if not self.get_visible():return
        self.update_triad()
        ax=self.axes
        M=ax.get_proj()
        # The orthographic camera and box aspect preserve Cartesian distances.
        x,y,z=proj3d.proj_transform(*self.points.T,M)
        xy=ax.transData.transform(np.column_stack([x,y]))
        ref=np.vstack((np.zeros(3),np.eye(3)))
        u,v,_=proj3d.proj_transform(*ref.T,M)
        basis=ax.transData.transform(np.column_stack([u,v]))
        unit=np.linalg.norm(basis[1:]-basis[0])/np.sqrt(2)
        size=max(7,min(650,round(.84*unit)))
        gc=renderer.new_gc()
        gc.set_clip_rectangle(ax.bbox)
        self.hit=[]
        for i in np.argsort(z)[::-1]:
            cx,cy=xy[i]
            site=self.ids[i]
            img=_sphere(self.model.glyphs[site],size,site==self.selected)
            renderer.draw_image(gc,round(cx-size/2),round(cy-size/2),img)
            self.hit.append((cx,cy,size/2,site))
        gc.restore()
        self.stale=False


class StructureFrame(wx.Frame):
    def __init__(self,parent,model,label):
        super().__init__(parent,title=f'kailong   晶体结构   {label}')
        self.model=model
        self.label=label
        self._press=None
        self._zoom=1.
        self.SetBackgroundColour('#FFFFFF')
        self.SetFont(wx.Font(10,wx.FONTFAMILY_SWISS,wx.FONTSTYLE_NORMAL,wx.FONTWEIGHT_NORMAL,
                             faceName='Microsoft YaHei UI'))
        ico=P.ROOT/'kailong.ico'
        if ico.exists():self.SetIcon(wx.Icon(str(ico),wx.BITMAP_TYPE_ICO))
        dip=self.FromDIP
        rect=wx.GetClientDisplayRect()
        self.SetMinSize((min(rect.width,dip(830)),min(rect.height,dip(515))))
        self.SetSize((min(rect.width,dip(1100)),min(rect.height,dip(740))))
        panel=wx.Panel(self)
        panel.SetFont(self.GetFont())
        panel.SetBackgroundColour('white')
        panel.SetForegroundColour(INK)
        box=wx.BoxSizer(wx.VERTICAL)
        panel.SetSizer(box)
        def text(s,size=10,bold=False,color=INK):
            item=wx.StaticText(panel,label=s,style=wx.ST_ELLIPSIZE_END|wx.ST_NO_AUTORESIZE)
            font=wx.Font(self.GetFont())
            font.SetPointSize(size)
            if bold:font.SetWeight(wx.FONTWEIGHT_BOLD)
            item.SetFont(font);item.SetForegroundColour(color)
            item.SetMinSize((1,dip(size*2+6)))
            return item
        bar=wx.BoxSizer(wx.HORIZONTAL)
        def action(name,callback,width=64):
            btn=wx.Button(panel,label=name,size=dip((width,32)))
            btn.SetForegroundColour(TEAL)
            btn.Bind(wx.EVT_BUTTON,callback)
            bar.Add(btn,0,wx.LEFT|wx.ALIGN_CENTER_VERTICAL,dip(5))
        title=text(label,14,True)
        title.SetToolTip(label)
        bar.Add(title,1,wx.ALIGN_CENTER_VERTICAL)
        for i,name in enumerate(['沿 a 轴','沿 b 轴','沿 c 轴']):
            action(name,lambda evt,k=i:self.orient(k),71)
        action('复位',lambda evt:self.orient())
        action('导出图片…',self._save_dialog,104)
        box.Add(bar,0,wx.EXPAND|wx.ALL,dip(15))
        box.Add(wx.StaticLine(panel),0,wx.EXPAND)
        main=wx.BoxSizer(wx.HORIZONTAL)
        self.fig=Figure(figsize=(5,5),facecolor='white')
        self.canvas=FigureCanvasWxAgg(panel,wx.ID_ANY,self.fig)
        self.canvas.SetMinSize(dip((205,200)))
        main.Add(self.canvas,1,wx.EXPAND)
        main.Add(wx.StaticLine(panel,style=wx.LI_VERTICAL),0,wx.EXPAND)
        side=wx.BoxSizer(wx.VERTICAL)
        a,b,c,al,be,ga=model.cell
        for label_,size,strong in [
            (f'空间群   {model.group}',12,True),
            (f'a  {a:.5f} Å      b  {b:.5f} Å      c  {c:.5f} Å',10,False),
            (f'α  {al:.3f}°       β  {be:.3f}°       γ  {ga:.3f}°',10,False),
            (f'分数坐标与占位     {len(model.positions)} 个位点',11,True)]:
            side.Add(text(label_,size,strong),0,wx.EXPAND|wx.BOTTOM,dip(3))
        self.table=wx.ListCtrl(panel,style=wx.LC_REPORT|wx.LC_SINGLE_SEL)
        self.table.SetMinSize(dip((418,115)))
        self.table.SetFont(self.GetFont())
        self.table.SetForegroundColour(INK)
        for k,(field,width) in enumerate(zip(['位点','元素','x','y','z','占位率'],[48,50,76,76,76,70])):
            self.table.InsertColumn(k,field,wx.LIST_FORMAT_LEFT if k<2 else wx.LIST_FORMAT_RIGHT,dip(width))
        for i,(idx,e,x,y,z,occ) in enumerate(model.rows):
            self.table.InsertItem(i,str(idx+1))
            for j,val in enumerate([e,f'{x:.5f}',f'{y:.5f}',f'{z:.5f}',f'{occ:.4f}'],1):
                self.table.SetItem(i,j,val)
            if idx%2:self.table.SetItemBackgroundColour(i,'#F1F7F8')
        self.table.Bind(wx.EVT_LIST_ITEM_SELECTED,self._select)
        side.Add(self.table,1,wx.EXPAND|wx.BOTTOM,dip(8))
        side.Add(text('分色表示同位混占，灰色表示空位。球径仅作示意。',9,False,MUTED),0,wx.EXPAND)
        controls=wx.BoxSizer(wx.HORIZONTAL)
        self.show_edges=wx.CheckBox(panel,label='显示边界等效原子')
        self.show_edges.SetValue(True)
        self.show_edges.Bind(wx.EVT_CHECKBOX,self._boundary)
        controls.Add(self.show_edges,0)
        self.tile=wx.CheckBox(panel,label='2 × 2 × 1 扩胞')
        self.tile.SetValue(c>2.5*max(a,b) and len(model.positions)<80)
        self.tile.Bind(wx.EVT_CHECKBOX,self._cell_view)
        controls.Add(self.tile,0,wx.LEFT,dip(24))
        side.Add(controls,0,wx.TOP,dip(3))
        main.Add(side,0,wx.EXPAND|wx.ALL,dip(14))
        box.Add(main,1,wx.EXPAND)
        box.Add(wx.StaticLine(panel),0,wx.EXPAND)
        self.status=text('左键拖动旋转，滚轮缩放。单击模型或坐标表中的原子以定位。',10,False,MUTED)
        box.Add(self.status,0,wx.TOP|wx.LEFT|wx.RIGHT|wx.EXPAND,dip(10))
        self.ax=self.fig.add_axes([.01,.01,.98,.91],projection='3d',proj_type='ortho')
        self.ax.set_axis_off()
        self.ax.mouse_init(rotate_btn=1,pan_btn=2,zoom_btn=[])
        self.edges=[]
        # This inset projects the *direct* lattice basis, not the Cartesian axes.
        self.triad=[]
        for name,color in zip('abc',('#AF532D',TEAL,'#475AA4')):
            line=Line2D([],[],transform=self.ax.transAxes,lw=1.6,color=color,zorder=7)
            self.ax.add_artist(line)
            label=self.ax.text2D(0,0,name,color=color,fontfamily='Arial',fontweight='bold',
                                 fontsize=11,zorder=8,va='center',ha='center',transform=self.ax.transAxes)
            self.triad.append((line,label))
        self.atoms=AtomLayer(model,self._update_triad)
        self.ax.add_artist(self.atoms)
        keys=[Line2D([],[],ls='none',marker='o',color=c,markersize=9,label=e)
              for e,c in model.colors.items()]
        self.fig.legend(handles=keys,ncols=min(len(keys),5),loc='upper center',
                        prop={'family':'Arial','size':11},frameon=False,handletextpad=.1,
                        columnspacing=.9,labelcolor=INK)
        self.canvas.mpl_connect('scroll_event',self._scroll)
        self.canvas.mpl_connect('button_press_event',self._mouse_down)
        self.canvas.mpl_connect('button_release_event',self._mouse_up)
        self._cell_view()
        self.Layout()
        if parent:self.CentreOnParent()
        else:self.CentreOnScreen()

    def _cell_view(self,event=None):
        self.repeat=2 if self.tile.GetValue() else 1
        self.corners=(CORNERS*np.array([self.repeat,self.repeat,1]))@self.model.A.T
        self._span=np.ptp(self.corners,axis=0)+1.2
        for edge in self.edges:edge.remove()
        self.edges=[]
        seen=set()
        for x,y in product(range(self.repeat),repeat=2):
            vertices=CORNERS+[x,y,0.]
            for i,j in EDGES:
                key=tuple(vertices[i])+tuple(vertices[j])
                if key in seen:continue
                seen.add(key)
                coords=vertices[[i,j]]@self.model.A.T
                axis=i==0 and x==y==0
                self.edges.extend(self.ax.plot(*coords.T,color=TEAL if axis else '#92A8B7',
                                               lw=1.4 if axis else .95))
        self._boundary(None)
        self.orient()

    def _update_triad(self):
        u,v,_=proj3d.proj_transform(*np.vstack([np.zeros(3),self.model.A.T/self.model.cell[:3,None]]).T,
                                     self.ax.get_proj())
        vectors=np.column_stack((u[1:]-u[0],v[1:]-v[0]))
        origin=np.array([.107,.108])
        size=max(np.linalg.norm(vectors,axis=1))
        for (line,label),d in zip(self.triad,vectors):
            d=d/size
            r=np.linalg.norm(d)
            line.set_data(*np.vstack([origin,origin+d*.066]).T)
            label.set_position(origin+(d*(.066+.023/r) if r>.1 else (-.022,-.019)))

    def orient(self,index=None):
        if index is None:
            elevation,azimuth=17.,-45.
        else:
            dx,dy,dz=self.model.A[:,index]
            elevation=math.degrees(math.atan2(dz,math.hypot(dx,dy)))
            azimuth=math.degrees(math.atan2(dy,dx)) if math.hypot(dx,dy)>1.e-8 else -90.
        self.ax.view_init(elevation,azimuth,roll=0)
        self.ax.set_box_aspect(self._span)
        center=self.corners.mean(axis=0)
        for setter,c,d in zip((self.ax.set_xlim,self.ax.set_ylim,self.ax.set_zlim),center,self._span):
            setter(c-d/2,c+d/2)
        x,y,_=proj3d.proj_transform(*self.corners.T,self.ax.get_proj())
        self._zoom=.136/max(np.ptp(x),np.ptp(y))
        self.ax.set_box_aspect(self._span,zoom=self._zoom)
        self.canvas.draw_idle()

    def _scroll(self,event):
        self._zoom=float(np.clip(self._zoom*1.16**event.step,.23,10.))
        self.ax.set_box_aspect(self._span,zoom=self._zoom)
        self.canvas.draw_idle()

    def _select(self,event):
        self.atoms.selected=idx=self.model.rows[event.GetIndex()][0]
        parts=self.model.species[idx]
        desc='   '.join(f'{e if e!="Vacancy" else "空位"} {o:.2%}' for e,o in parts)
        self.status.SetLabel(f'位点 {idx+1}     {desc}       同一位点的周期等效原子同步标记')
        self.canvas.draw_idle()

    def _boundary(self,event):
        self.atoms.points,self.atoms.ids=self.model.cartesian(self.show_edges.GetValue(),self.repeat)
        self.canvas.draw_idle()

    def _mouse_down(self,event):
        self._press=(event.x,event.y) if event.button==1 else None

    def _mouse_up(self,event):
        if self._press is None or math.dist(self._press,(event.x,event.y))>4:return
        self._press=None
        for x,y,r,idx in reversed(self.atoms.hit):
            if math.hypot(event.x-x,event.y-y)<=r:
                row=next(i for i,entry in enumerate(self.model.rows) if entry[0]==idx)
                self.table.Select(row)
                self.table.EnsureVisible(row)
                break
        else:
            j=self.table.GetFirstSelected()
            if j>=0:self.table.Select(j,False)
            self.atoms.selected=None
            self.status.SetLabel('单击原子查看占位，单击空白处取消选择。')
            self.canvas.draw_idle()

    def export_image(self,path):
        # Keep the original viewing direction; the display selection is a UI aid only.
        selected=self.atoms.selected
        try:
            self.atoms.selected=None
            self.fig.savefig(path,format='png',dpi=600,facecolor='white')
        finally:
            self.atoms.selected=selected
            self.canvas.draw()

    def _save_dialog(self,event):
        with wx.FileDialog(self,'导出 600 dpi 晶胞图片',defaultFile='kailong_cell.png',
                           wildcard='PNG 图片 (*.png)|*.png',style=wx.FD_SAVE|wx.FD_OVERWRITE_PROMPT) as dlg:
            if dlg.ShowModal()!=wx.ID_OK:return
            path=Path(dlg.GetPath())
            if path.suffix.lower()!='.png':path=path.with_suffix('.png')
            try:
                self.export_image(path)
                self.status.SetLabel(f'已导出 600 dpi 图片    {path}')
            except OSError as exc:
                wx.MessageBox(f'无法保存图片。\n{exc}','kailong',wx.OK|wx.ICON_ERROR,self)


def show_structure(parent,cif_text,label):
    """Parse project-embedded CIF text and show a non-modal, resizable structure view."""
    window=StructureFrame(parent,UnitCell(cif_text),str(label))
    window.Show()
    return window
