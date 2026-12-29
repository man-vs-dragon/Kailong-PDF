"""Shared controls for the kailong desktop workbench."""
import sys
import wx, wx.svg
from pathlib import Path
import project as P
from functools import lru_cache
INK='#173447';DIM='#50697A';SOFT='#EFF4F7';LINE='#DCE5EB';ACC='#007972';WHITE='#FFFFFF';PALE='#E2F4EF';BLUE='#2766AB';WARM='#AC511F'
NAVY='#153746'
NAV_BG='#F4F8FA'
ICONS={
'leftpane':'<rect x="3" y="4" width="18" height="16" rx="2"/><path d="M9 4v16M5 8h2M5 11h2"/>',
'rightpane':'<rect x="3" y="4" width="18" height="16" rx="2"/><path d="M15 4v16M17 8h2M17 11h2"/>',
'focus':'<path d="M3 9V4h6m6 0h6v5M3 15v5h6m6 0h6v-5M6 13h3l2-5 3 8 2-3h2"/>',
'collapse':'<path d="M5 9l7 7 7-7"/>',
'expand':'<path d="M5 15l7-7 7 7"/>',
'back':'<path d="M20 12H4m7-7-7 7 7 7"/>',
'book':'<path d="M12 6C9 4 5 4 2 5v14c3-1 7-1 10 1 3-2 7-2 10-1V5c-3-1-7-1-10 1zm0 0v14"/>',
'more':'<path d="M5 12h.2M12 12h.2M19 12h.2" stroke-width="3.2"/>',
'file':'<path d="M5 3h9l5 5v13H5z M14 3v6h5 M8 15h8M12 11v8"/>',
'open':'<path d="M3 18V5h7l2 3h8v3 M3 19l3-8h16l-3 8z"/>',
'save':'<path d="M4 3h13l4 4v14H4z M8 3v6h8V3 M8 21v-8h9v8"/>',
'add':'<path d="M12 4v16M4 12h16"/>',
'import':'<path d="M12 15V3M7 8l5-5 5 5M4 15v5h16v-5"/>',
'export':'<path d="M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5"/>',
'play':'<path d="M6 4l14 8-14 8z" fill="currentColor"/>',
'stop':'<rect x="5" y="5" width="14" height="14" rx="2" fill="currentColor"/>',
'calc':'<rect x="5" y="2" width="14" height="20" rx="2"/><path d="M8 6h8m-8 5h1m3 0h1m3 0h.1M8 15h1m3 0h1m3 0v4M8 19h5"/>',
'home':'<path d="M3 10l9-7 9 7M5 9v11h5v-6h4v6h5V9"/>',
'undo':'<path d="M4 11a8 8 0 1 1 2 7M4 4v7h7"/>',
'plot':'<path d="M3 4v16h18M5 15l3-5 3 3 4-9 4 11"/>',
'wave':'<path d="M2 13h4l3-9 5 16 3-10 2 3h3"/>',
'table':'<rect x="3" y="4" width="18" height="16" rx="1"/><path d="M3 9h18M3 14h18M9 9v11M15 9v11"/>',
'cube':'<path d="M3 7l9-5 9 5v10l-9 5-9-5zM3 7l9 5 9-5m-9 5v10"/>',
'data':'<ellipse cx="12" cy="5" rx="8" ry="3"/><path d="M4 5v14a8 3 0 0 0 16 0V5M4 12a8 3 0 0 0 16 0"/>',
'ring':'<circle cx="12" cy="12" r="9"/><circle cx="12" cy="12" r="5"/><path d="M12 12l8-8"/>',
'check':'<path d="M4 12l5 5 11-11"/>',
'help':'<circle cx="12" cy="12" r="9"/><path d="M9 9a3 3 0 1 1 4 3l-1 1v1m0 3h.01"/>',
'tune':'<path d="M3 6h9m4 0h5M3 12h4m4 0h10M3 18h12m4 0h2"/><circle cx="14" cy="6" r="2"/><circle cx="9" cy="12" r="2"/><circle cx="17" cy="18" r="2"/>',
'zoom':'<circle cx="10" cy="10" r="7"/><path d="M15 15l6 6M10 7v6M7 10h6"/>',
'copy':'<rect x="8" y="8" width="12" height="13" rx="2"/><path d="M15 5V3H3v12h2"/>',
'compare':'<path d="M4 7h16l-4-4M20 17H4l4 4"/>',
'history':'<path d="M4 11a8 8 0 1 1 2 7M4 4v7h7M12 8v5l3 2"/>',
'image':'<rect x="3" y="4" width="18" height="16" rx="2"/><circle cx="9" cy="9" r="2"/><path d="M4 18l6-5 3 2 4-4 4 4"/>',
'panel':'<rect x="3" y="4" width="18" height="16" rx="1"/><path d="M9 4v16M15 4v16"/>'
}
@lru_cache(None)
def icon(name,n,color=ACC):
    svg=f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24" width="24" height="24" fill="none" stroke="{color}" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">{ICONS[name]}</svg>'
    obj=wx.svg.SVGimage.CreateFromBytes(svg.replace('currentColor',color).encode())
    return obj.ConvertToScaledBitmap(wx.Size(n,n))
UI_FONT='Microsoft YaHei UI' if sys.platform=='win32' else ''
CJK_FONTS=['Microsoft YaHei','Microsoft YaHei UI'] if sys.platform=='win32' else ['Noto Sans CJK SC','WenQuanYi Micro Hei','PingFang SC','DejaVu Sans']
def dip(w,x):return w.FromDIP(x)
def font(size=10,strong=False,face=UI_FONT):
    info=wx.FontInfo(size).Bold(strong)
    if face:info.FaceName(face)
    return wx.Font(info)
def text(w,label,size=10,strong=False,colour=INK,style=0):
    v=wx.StaticText(w,label=label,style=style)
    v.SetFont(font(size,strong));v.SetForegroundColour(colour);return v
def bx(h=False):return wx.BoxSizer(wx.HORIZONTAL if h else wx.VERTICAL)
def panel(parent,color=WHITE):
    p=wx.Panel(parent);p.SetBackgroundColour(color);return p
def pad(s,w,n):s.AddSpacer(dip(w,n))
def put(s,w,amount=0,proportion=0,flags=wx.EXPAND):
    s.Add(w,proportion,flags|wx.ALL,dip(w,amount) if amount else 0)
def mid(s,w,side=0,weight=0):
    s.Add(w,weight,wx.ALIGN_CENTER_VERTICAL|wx.LEFT|wx.RIGHT,dip(w,side))
def line(w):
    p=panel(w,LINE);p.SetMinSize((-1,dip(w,1)));return p
def vrule(w,colour=LINE,height=21):
    p=panel(w,colour);p.SetMinSize(dip(w,(1,height)));return p
def cb(w,name,on,fn):
    c=wx.CheckBox(w,label=name);c.SetForegroundColour(INK);c.SetValue(on)
    c.SetFont(font(9));c.Bind(wx.EVT_CHECKBOX,lambda e:fn());return c
class Btn(wx.Control):
    def __init__(self,w,label,fn,ico='',kind='plain',hint='',width=0,h=32,sz=10):
        super().__init__(w,style=wx.BORDER_NONE|wx.WANTS_CHARS)
        self.ico=ico;self.kind=kind;self.fn=fn;self.over=False;self.hit=False;self.on=False
        self.SetLabel(label);self.SetName(label or hint);self.SetFont(font(sz,kind in ('main','tab')))
        self.SetBackgroundStyle(wx.BG_STYLE_PAINT)
        self.SetCursor(wx.Cursor(wx.CURSOR_HAND))
        if hint:self.SetToolTip(hint)
        base=dip(self,17) if ico else 0
        self.SetMinSize((dip(self,width) if width else self.GetTextExtent(label)[0]+base+dip(self,22 if label and ico else 16),dip(self,h)))
        self.Bind(wx.EVT_ENTER_WINDOW,lambda e:self.hover(True))
        self.Bind(wx.EVT_LEAVE_WINDOW,lambda e:self.hover(False))
        self.Bind(wx.EVT_PAINT,self.paint)
        self.Bind(wx.EVT_LEFT_DOWN,self.down);self.Bind(wx.EVT_LEFT_UP,self.up)
        self.Bind(wx.EVT_MOUSE_CAPTURE_LOST,self.lost)
        self.Bind(wx.EVT_SET_FOCUS,self.focus);self.Bind(wx.EVT_KILL_FOCUS,self.focus)
        self.Bind(wx.EVT_KEY_DOWN,self.key)
    def lost(self,e):self.hit=False;self.hover(False)
    def active(self,v):self.on=v;self.Refresh()
    def focus(self,e):self.Refresh();e.Skip()
    def hover(self,v):self.over=v;self.Refresh()
    def key(self,e):
        if e.KeyCode in (wx.WXK_RETURN,wx.WXK_SPACE):self.fn()
        elif e.KeyCode==wx.WXK_TAB:self.Navigate(not e.ShiftDown())
        else:e.Skip()
    def down(self,e):
        if not self.HasCapture():self.CaptureMouse()
        self.hit=True;self.SetFocus();self.Refresh()
    def up(self,e):
        ok=self.hit and self.GetClientRect().Contains(e.GetPosition())
        self.hit=False
        if self.HasCapture():self.ReleaseMouse()
        self.Refresh()
        if ok and self.IsEnabled():self.fn()
    def paint(self,event):
        dc=wx.AutoBufferedPaintDC(self);dc.SetBackground(wx.Brush(self.Parent.GetBackgroundColour()));dc.Clear()
        enabled=self.IsEnabled();hot=self.over and enabled
        main=self.kind in ('main','stop')
        bg=('#A44328' if self.kind=='stop' else '#005F59' if hot else ACC) if main else (PALE if self.on else '#EAF1F6' if hot else self.Parent.GetBackgroundColour())
        fg=WHITE if main else ACC if self.on or self.kind=='link' else INK
        if self.kind=='header':
            bg='#306272' if self.on or hot else NAVY
            fg=WHITE if enabled else '#8AABB7'
        elif self.kind=='nav':
            bg='#D8EEE9' if self.on else '#E7EFF4' if hot else self.Parent.GetBackgroundColour()
            fg='#006C65' if self.on else INK
        if not enabled and self.kind!='header':bg='#F3F6F8';fg='#98A8B2'
        if self.hit and hot:bg='#065F58' if main else '#305A69' if self.kind=='header' else '#D4EAE7'
        gc=wx.GraphicsContext.Create(dc);ww,hh=self.ClientSize
        gc.SetBrush(wx.Brush(bg));gc.SetPen(wx.Pen('#459F9A' if self.HasFocus() and not main else LINE if self.kind=='edge' else bg,1))
        gc.DrawRoundedRectangle(.5,.5,ww-1,hh-1,dip(self,5))
        dc.SetFont(self.GetFont());dc.SetTextForeground(fg)
        txt=self.GetLabel();tw,th=dc.GetTextExtent(txt)
        n=dip(self,17) if self.ico else 0
        gap=dip(self,6) if self.ico and txt else 0
        x=dip(self,12) if self.kind=='nav' else max(0,(ww-tw-n-gap)//2)
        if self.on and self.kind=='nav':
            gc.SetBrush(wx.Brush(ACC));gc.SetPen(wx.TRANSPARENT_PEN)
            gc.DrawRoundedRectangle(0,dip(self,5),dip(self,3),hh-dip(self,10),dip(self,1))
        if self.ico:
            dc.DrawBitmap(icon(self.ico,n,fg),x,(hh-n)//2,True);x+=n+gap
        dc.DrawText(txt,x,(hh-th)//2)
