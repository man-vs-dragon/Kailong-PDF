"""wx editor for ASE supercells, disorder and three-dimensional defects."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import json
import os
from pathlib import Path
import re

import numpy as np
import wx
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import proj3d

import ase40
import cif40
from structure_view import COLORS, CORNERS, EDGES, EXTRA
from widgets import (ACC, DIM, INK, NAVY, SOFT, WARM, WHITE, Btn, bx, dip, font, line,
                     mid, pad, panel, put, text)

KINDS = {
    'vacancy': ('移除原子 · 空位', 'ids'),
    'substitute': ('替代原子', 'ids', 'symbol'),
    'displace': ('移动原子', 'ids', 'shift'),
    'interstitial': ('添加间隙原子', 'symbol', 'frac'),
    'plane': ('晶面一侧平移', 'normal', 'at', 'shift'),
    'random_vacancy': ('随机空位', 'element', 'count'),
    'random_substitute': ('随机替代', 'element', 'count', 'symbol'),
    'random_displace': ('随机位移', 'element', 'count', 'sigma'),
    'realize': ('部分占位抽样',),
}
FIELDS = {
    'ids': ('行号', '点选模型或输入 1, 3, 8'),
    'symbol': ('新元素', '元素符号，如 Fe'),
    'element': ('原元素', '仅从满占行选取'),
    'frac': ('分数坐标', 'x y z，如 1/2 0 1/3'),
    'shift': ('位移 / Å', 'Δx Δy Δz，如 0.1 0 0'),
    'normal': ('晶面指数', 'h k l，如 0 0 1'),
    'at': ('切分位置', '0 < t < 1，如 0.5'),
    'count': ('数量', '原子行数'),
    'sigma': ('标准差 / Å', '各轴独立，如 0.05'),
}


def _numbers(value):
    return [part for part in re.split(r'[,，\s]+', value.strip()) if part]


def _summary(op):
    return KINDS[op['kind']][0] + '   ' + '   '.join(
        ' '.join(map(str, value)) if isinstance(value, list) else str(value)
        for key, value in op.items() if key != 'kind')


class SiteTable(wx.ListCtrl):
    def __init__(self, parent):
        super().__init__(parent, style=wx.LC_REPORT | wx.LC_SINGLE_SEL | wx.LC_VIRTUAL)
        self.rows = []
        self.SetMinSize(dip(self, (1, 120)))
        for i, (name, w) in enumerate(zip(('行号', '标签', '元素', 'x', 'y', 'z', '占位'),
                                          (60, 110, 55, 80, 80, 80, 62))):
            self.InsertColumn(i, name, width=dip(self, w))
        self.SetFont(font(9))

    def OnGetItemText(self, item, col):
        row = self.rows[item]
        return str(row[col]) if col < 3 else f'{row[col]:.6g}'

    def show_rows(self, rows):
        self.SetItemCount(0)
        self.rows = rows
        self.SetItemCount(len(rows))
        self.Refresh()


class ASEDialog(wx.Dialog):
    def __init__(self, parent, g=None):
        super().__init__(parent, title='Kailong    ASE 超胞与三维缺陷',
                         style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        self.original = g if g and g.get('cif') else None
        self.exe = ase40.detect()
        self.source, self.ops = {}, []
        self.result = self.job = self.press = self.highlight = None
        self.pool = ThreadPoolExecutor(max_workers=1)
        self.timer = wx.Timer(self)
        self.Bind(wx.EVT_TIMER, self.poll, self.timer)
        self.Bind(wx.EVT_WINDOW_DESTROY, self.destroyed)

        box = bx()
        self.SetSizer(box)
        bar = panel(self, NAVY)
        row = bx(True)
        bar.SetSizer(row)
        mid(row, text(bar, 'ASE 超胞与三维缺陷', 14, True, WHITE), 16)
        self.runtime = text(bar, self.exe or '请选择 ASE 解释器', 9, colour='#C2E1E1',
                            style=wx.ST_ELLIPSIZE_MIDDLE)
        self.runtime.SetMinSize((1, -1))
        mid(row, self.runtime, 8, 1)
        self.python = Btn(bar, '设置环境', self.choose_python, 'tune', 'header')
        mid(row, self.python, 10)
        bar.SetMinSize((-1, dip(self, 54)))
        put(box, bar)
        core = bx(True)
        put(box, core, proportion=1)
        side = self.side = wx.ScrolledWindow(self, style=wx.VSCROLL)
        side.SetScrollRate(0, dip(side, 12))
        side.SetBackgroundColour(SOFT)
        side.SetMinSize(dip(side, (338, 1)))
        put(core, side)
        outer, controls = bx(), bx()
        side.SetSizer(outer)
        outer.Add(controls, 1, wx.EXPAND | wx.ALL, dip(side, 14))
        row = bx(True)
        put(controls, row)
        mid(row, text(side, '结构来源', 11, True))
        row.AddStretchSpacer()
        if self.original:
            mid(row, Btn(side, '当前组', self.current, kind='edge', h=29, sz=9), 4)
        mid(row, Btn(side, '打开文件', self.open, 'open', 'edge', h=29, sz=9))
        self.filename = text(side, 'CIF、XYZ、POSCAR 或建模方案', 9, colour=DIM,
                             style=wx.ST_ELLIPSIZE_MIDDLE)
        self.filename.SetMinSize((1, -1))
        pad(controls, side, 5)
        put(controls, self.filename)
        self.boxrow = bx(True)
        mid(self.boxrow, text(side, '盒长 / Å', 9), 2)
        self.box = wx.TextCtrl(side)
        self.box.SetHint('普通 XYZ 必填，如 20 20 20')
        self.box.Bind(wx.EVT_TEXT, self.changed)
        mid(self.boxrow, self.box, 2, 1)
        put(controls, self.boxrow)
        self.boxrow.ShowItems(False)
        pad(controls, side, 10)
        row = bx(True)
        put(controls, row)
        self.copies = []
        for axis in 'abc':
            ctrl = wx.SpinCtrl(side, min=1, max=200000, initial=1, size=dip(side, (76, -1)))
            ctrl.Bind(wx.EVT_TEXT, self.changed)
            mid(row, text(side, axis, 10, True), 5)
            mid(row, ctrl, 1, 1)
            self.copies.append(ctrl)
        row = bx(True)
        pad(controls, side, 9)
        put(controls, row)
        mid(row, text(side, '随机种子', 9))
        self.seed = wx.SpinCtrl(side, min=0, max=2147483647, initial=0, size=dip(side, (112, -1)))
        self.seed.Bind(wx.EVT_TEXT, self.changed)
        mid(row, self.seed, 5, 1)
        self.preview = Btn(side, '生成预览', self.start, 'cube', 'main', h=32, sz=9)
        mid(row, self.preview)
        pad(controls, side, 14)
        put(controls, line(side))
        pad(controls, side, 10)
        put(controls, text(side, '缺陷操作', 11, True))
        pad(controls, side, 6)
        self.kind = wx.Choice(side, choices=[v[0] for v in KINDS.values()])
        self.kind.SetSelection(0)
        self.kind.Bind(wx.EVT_CHOICE, self.fields_changed)
        put(controls, self.kind)
        self.inputs, self.input_rows = {}, {}
        for key, (caption, hint) in FIELDS.items():
            row = bx(True)
            self.input_rows[key] = row
            label = text(side, caption, 9, colour=DIM)
            label.SetMinSize(dip(side, (82, -1)))
            mid(row, label)
            ctrl = self.inputs[key] = wx.TextCtrl(side)
            ctrl.SetHint(hint)
            ctrl.SetFont(font(9))
            mid(row, ctrl, weight=1)
            controls.Add(row, 0, wx.EXPAND | wx.TOP, dip(side, 5))
        self.tip = text(side, '', 9, colour=DIM)
        self.tip.SetMinSize(dip(side, (1, 37)))
        controls.Add(self.tip, 0, wx.EXPAND | wx.TOP, dip(side, 6))
        self.apply = Btn(side, '应用并预览', self.add, 'add', 'main')
        put(controls, self.apply)
        row = bx(True)
        pad(controls, side, 11)
        put(controls, row)
        mid(row, text(side, '操作记录', 10, True))
        row.AddStretchSpacer()
        self.undo = Btn(side, '撤销', self.revert, 'undo', 'edge', h=28, sz=9)
        mid(row, self.undo, 4)
        self.clear = Btn(side, '清空', lambda: self.revert(True), kind='edge', h=28, sz=9)
        mid(row, self.clear)
        self.history = wx.ListBox(side, style=wx.LB_HSCROLL)
        self.history.SetFont(font(9))
        self.history.SetMinSize(dip(side, (1, 83)))
        pad(controls, side, 5)
        put(controls, self.history, proportion=1)

        body = panel(self)
        put(core, body, proportion=1)
        content, outer = bx(), bx()
        body.SetSizer(outer)
        outer.Add(content, 1, wx.ALL | wx.EXPAND, dip(body, 14))
        row = bx(True)
        put(content, row)
        self.title = text(body, '三维预览', 13, True, style=wx.ST_ELLIPSIZE_END)
        self.title.SetMinSize((1, -1))
        mid(row, self.title, weight=1)
        for label, top in (('斜视', False), ('沿 c 轴', True)):
            mid(row, Btn(body, label, lambda t=top: self.orient(t), kind='edge', h=28, sz=9), 3)
        self.info = text(body, '打开结构文件或已保存的建模方案', 9, colour=DIM,
                         style=wx.ST_ELLIPSIZE_END)
        self.info.SetMinSize((1, -1))
        put(content, self.info)
        self.fig = Figure(figsize=(5, 4), dpi=96)
        self.canvas = FigureCanvasWxAgg(body, -1, self.fig)
        self.canvas.SetMinSize(dip(body, (1, 105)))
        self.canvas.mpl_connect('button_press_event', self.pressed)
        self.canvas.mpl_connect('button_release_event', self.released)
        put(content, self.canvas, proportion=3)
        self.table = SiteTable(body)
        self.table.Bind(wx.EVT_LIST_ITEM_SELECTED, self.select)
        put(content, self.table, proportion=1)
        put(box, line(self))
        foot = bx(True)
        self.note = wx.TextCtrl(self, style=wx.TE_MULTILINE | wx.TE_READONLY | wx.BORDER_NONE)
        self.note.SetMinSize(dip(self, (1, 42)))
        self.note.SetFont(font(9))
        mid(foot, self.note, 4, 1)
        self.exports = []
        for label, recipe in (('保存方案', True), ('导出 CIF', False)):
            btn = Btn(self, label, lambda r=recipe: self.save(r), 'save' if recipe else 'export',
                      'edge', sz=9)
            self.exports.append(btn)
            mid(foot, btn, 3)
        mid(foot, wx.Button(self, wx.ID_CANCEL, '取消'), 5)
        self.accept = Btn(self, '使用此结构', self.confirm, 'check', 'main')
        mid(foot, self.accept, 3)
        box.Add(foot, 0, wx.EXPAND | wx.ALL, dip(self, 10))
        area = wx.GetClientDisplayRect()
        self.SetMinSize((min(area.width-18, dip(self, 820)), min(area.height-18, dip(self, 544))))
        self.SetSize((min(area.width-20, dip(self, 1060)), min(area.height-20, dip(self, 762))))
        self.CentreOnParent()
        self.fields_changed()
        self.enable()
        if self.original:
            self.current()
        else:
            self.status('普通 XYZ 需提供周期盒长。CIF 保留各元素占位。')

    def destroyed(self, event):
        if event.GetEventObject() == self:
            self.timer.Stop()
            self.pool.shutdown(wait=False, cancel_futures=True)
        event.Skip()

    def status(self, message, error=False):
        self.note.SetForegroundColour(WARM if error else INK)
        self.note.ChangeValue(message)
        self.note.SetToolTip(message)

    def enable(self):
        ready = self.result is not None and not self.job
        self.side.Enable(not self.job)
        self.python.Enable(not self.job)
        self.preview.Enable(bool(self.source))
        self.apply.Enable(ready)
        self.clear.Enable(bool(self.ops))
        self.undo.Enable(bool(self.ops))
        for ctrl in [*self.copies, self.box]:
            ctrl.Enable(not self.ops)
        for btn in [*self.exports, self.accept]:
            btn.Enable(ready)

    def choose_python(self):
        wildcard = 'Python|*.exe' if os.name == 'nt' else 'Python|python*;*|全部文件|*'
        with wx.FileDialog(self, '选择安装了 ASE 的 Python', wildcard=wildcard,
                           style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal() == wx.ID_OK:
                self.exe = d.GetPath()
                self.runtime.SetLabel(self.exe)
                if self.source:
                    self.start()

    def open(self):
        wildcard = ('结构与方案|*.cif;*.mmcif;*.xyz;*.extxyz;*.vasp;*.poscar;POSCAR;CONTCAR;*.json'
                    '|全部文件|*.*')
        with wx.FileDialog(self, '打开结构或建模方案', wildcard=wildcard,
                           style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST) as d:
            if d.ShowModal() != wx.ID_OK:
                return
            try:
                self.load_file(Path(d.GetPath()))
            except Exception as exc:
                self.status(str(exc), True)

    def current(self):
        self.load(dict(cif=self.original['cif'], source_name=self.original.get('cif_name', 'current.cif')))

    def load_file(self, path):
        suffix = path.suffix.lower()
        if suffix in ('.cif', '.mmcif', '.mcif'):
            cif = cif40.read(path, parent=self)
            if cif is not None:
                self.load(dict(cif=cif, source_name=path.name))
        elif suffix == '.json':
            self.load(json.loads(path.read_text(encoding='utf-8-sig')))
        else:
            self.load(dict(path=str(path)))

    def load(self, spec):
        src = dict(spec)
        rep = src.pop('repeat', [1, 1, 1])
        seed = src.pop('seed', 0)
        ops = src.pop('operations', [])
        box = src.pop('box', [])
        if ('cif' in src) == ('path' in src) or len(rep) != 3:
            raise ValueError('请打开有效的 ASE 建模方案。')
        for ctrl, value in zip(self.copies, rep):
            ctrl.SetValue(value)
        self.seed.SetValue(seed)
        self.source, self.ops = src, ops
        name = src.get('source_name', Path(src.get('path', '')).name)
        self.filename.SetLabel(name)
        self.filename.SetToolTip(src.get('path', name))
        self.box.ChangeValue(' '.join(map(str, box)))
        self.boxrow.ShowItems(Path(name).suffix.lower() in ('.xyz', '.extxyz'))
        self.fields_changed()
        self.changed()
        self.start()

    def changed(self, event=None):
        if event:
            event.Skip()
        if self.job:
            return
        self.result = self.highlight = None
        self.table.show_rows([])
        self.fig.clear()
        self.canvas.draw_idle()
        self.title.SetLabel('待生成预览')
        self.info.SetLabel('请确认扩胞倍数和随机种子')
        self.inputs['ids'].ChangeValue('')
        self.history.Set([_summary(op) for op in self.ops])
        self.status('参数已修改，点击“生成预览”更新模型。')
        self.enable()

    def fields_changed(self, event=None):
        self.key = list(KINDS)[self.kind.Selection]
        for key, row in self.input_rows.items():
            row.ShowItems(key in KINDS[self.key][1:])
        if self.key == 'plane':
            hint = '平移超胞内 (hx + ky + lz) mod 1 ≥ t 的原子。'
        elif self.key == 'realize':
            hint = '按占位独立抽样，每个位点至多保留一个原子。实际组成可能改变。'
        elif self.key.startswith('random_'):
            hint = '在指定元素的满占行中无放回抽样，随机种子固定时可复现。'
        elif self.key == 'interstitial':
            hint = '使用扩胞后的分数坐标，新增一个满占原子。'
        else:
            hint = '点选模型或表格可填入行号。混占位点按元素分行。'
        self.tip.SetLabel(hint)
        self.tip.Wrap(dip(self, 286))
        self.side.Layout()
        self.side.FitInside()

    def operation(self):
        op = dict(kind=self.key)
        for key in KINDS[self.key][1:]:
            value = self.inputs[key].Value.strip()
            if not value:
                raise ValueError('请填写' + FIELDS[key][0] + '。')
            if key == 'ids':
                value = list(map(int, _numbers(value)))
            elif key in ('shift', 'frac', 'normal'):
                value = _numbers(value)
            elif key == 'count':
                value = int(value)
            elif key in ('sigma', 'at'):
                value = float(Fraction(value))
            else:
                value = value.title()
            op[key] = value
        return op

    def add(self):
        try:
            self.start(self.ops + [self.operation()])
        except (ValueError, ZeroDivisionError) as exc:
            self.status(str(exc), True)

    def revert(self, all_ops=False):
        self.start([] if all_ops else self.ops[:-1])

    def start(self, ops=None):
        if self.job or not self.source:
            return
        spec = dict(self.source, repeat=[c.Value for c in self.copies], seed=self.seed.Value,
                    operations=self.ops if ops is None else ops)
        if self.box.IsShown() and self.box.Value.strip():
            spec['box'] = _numbers(self.box.Value)
        self.job = self.pool.submit(ase40.build, spec, self.exe)
        self.enable()
        self.status('正在构建三维模型…')
        self.timer.Start(65)

    def poll(self, event):
        if not self.job or not self.job.done():
            return
        self.timer.Stop()
        job, self.job = self.job, None
        try:
            data = job.result()
            self.result = data
            self.source['source_sha256'] = data['spec']['source_sha256']
            self.ops = data['spec']['operations']
            self.history.Set([_summary(op) for op in self.ops])
            if self.ops:
                self.history.SetSelection(len(self.ops)-1)
            self.inputs['ids'].ChangeValue('')
            self.draw(data)
            self.runtime.SetLabel('ASE ' + data['version'] + '     ' + Path(self.exe).name)
            self.runtime.SetToolTip(self.exe)
            os.environ['KAILONG_ASE'] = self.exe
        except Exception as exc:
            self.status(str(exc) + (' 本次操作未应用，已保留上次预览。' if self.result else ''), True)
        self.enable()


    def draw(self, data):
        import userfit as U
        self.fig.clear()
        self.highlight = None
        self.table.show_rows(data['rows'])
        a, b, c = data['cell'][:3]
        self.title.SetLabel(data['formula'])
        self.title.SetToolTip(data['formula'])
        self.info.SetLabel(f"P1    ·    {data['sites']:,} 个位点    ·    "
                           f"a, b, c = {a:.4f}, {b:.4f}, {c:.4f} Å")
        cell = U.LAT.cell2AB(data['cell'])[0].T
        self.corners = CORNERS @ cell
        self.points = np.asarray([row[3:6] for row in data['rows']]) @ cell
        self.ax = ax = self.fig.add_axes([.005, .002, .99, .91], projection='3d', proj_type='ortho')
        ax.set_axis_off()
        for p, q in EDGES:
            ax.plot(*self.corners[[p, q]].T, lw=.95, color='#99B1BE')
        colors = {e: COLORS.get(e, EXTRA[i % len(EXTRA)]) for i, e in enumerate(data['counts'])}
        legend = [Line2D([], [], ls='none', marker='o', markersize=8, color=v, label=k)
                  for k, v in colors.items()]
        notes = data['warnings'][:]
        if len(self.points) < 1400:
            from structure_view import AtomLayer
            layer = self.layer = AtomLayer(_Glyphs(data, self.points, colors), lambda: None)
            ax.add_artist(layer)
            self.shown = layer.ids
        else:
            self.layer = None
            n = len(self.points)
            self.shown = np.arange(n)
            if n > 25000:
                self.shown = np.sort(np.random.default_rng(0).choice(n, 25000, replace=False))
                notes.append('三维图抽取 25,000 行，表格和导出保留全部行。')
            palette = [colors[data['rows'][i][2]] for i in self.shown]
            ax.scatter(*self.points[self.shown].T, c=palette, s=max(3, 24000/n), linewidths=0)
        if data['removed']:
            ax.scatter(*(np.array(data['removed']) @ cell).T, s=55, c='#CA4F16', marker='x', lw=2)
            legend.append(Line2D([], [], ls='none', marker='x', color='#CA4F16', label='移除位置'))
        self.fig.legend(handles=legend, ncol=min(len(legend), 8), loc='upper center', frameon=False,
                        prop={'family': ['Arial', 'Microsoft YaHei'], 'size': 10})
        self.orient()
        if not notes:
            notes.append('拖动旋转，点击原子可选中相应行。位移单位为 Å。')
        self.status(' '.join(notes))
        self.Layout()

    def orient(self, top=False):
        if not self.fig.axes:
            return
        ax = self.ax
        center, span = self.corners.mean(axis=0), np.ptp(self.corners, axis=0) + .7
        for bound, x, length in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), center, span):
            bound(x - length/2, x + length/2)
        if top:
            x, y, z = self.corners[1]
            ax.view_init(np.degrees(np.arctan2(z, np.hypot(x, y))),
                         np.degrees(np.arctan2(y, x)) if np.hypot(x, y) > 1.e-6 else -90)
        else:
            ax.view_init(20, -65)
        ax.set_box_aspect(span)
        x, y, _ = proj3d.proj_transform(*self.corners.T, ax.get_proj())
        ax.set_box_aspect(span, zoom=min(1.4, .155 / max(np.ptp(x), np.ptp(y))))
        self.canvas.draw_idle()

    def pressed(self, event):
        if event.button == 1 and self.result:
            self.press = np.array([event.x, event.y])

    def released(self, event):
        point = self.press
        self.press = None
        if point is None or not self.result or np.linalg.norm(point - [event.x, event.y]) > 4:
            return
        if self.layer:
            hit = next((i for x, y, size, i in reversed(self.layer.hit)
                        if np.hypot(x-point[0], y-point[1]) <= size/2), None)
        else:
            x, y, z = proj3d.proj_transform(*self.points[self.shown].T, self.ax.get_proj())
            dist = np.linalg.norm(self.ax.transData.transform(np.column_stack((x, y))) - point, axis=1)
            near = np.flatnonzero(dist < 6)
            hit = self.shown[near[z[near].argmin()]] if len(near) else None
        if hit is not None:
            self.table.Select(int(hit))
            self.table.EnsureVisible(int(hit))

    def select(self, event):
        if not self.result or event.Index >= len(self.table.rows):
            return
        index = event.Index
        row = self.table.rows[index]
        self.inputs['ids'].ChangeValue(str(row[0]))
        if self.layer:
            self.layer.selected = self.layer.model.primary[index]
        else:
            if self.highlight:
                self.highlight.remove()
            self.highlight = self.ax.scatter(*self.points[index], c='#FC9C13', s=58, edgecolors=INK)
        self.canvas.draw_idle()
        self.status(f'行 {row[0]}   ·   {row[2]}   ·   分数坐标  '
                    f'{row[3]:.5g}  {row[4]:.5g}  {row[5]:.5g}   ·   占位 {row[6]:.6g}')

    def save(self, recipe):
        if not self.result:
            return
        ext = '.json' if recipe else '.cif'
        name = Path(self.result['name']).with_suffix(ext).name
        with wx.FileDialog(self, '保存建模方案' if recipe else '导出 P1 结构', defaultFile=name,
                           wildcard='JSON|*.json' if recipe else 'CIF|*.cif',
                           style=wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT) as d:
            if d.ShowModal() != wx.ID_OK:
                return
            try:
                content = (json.dumps(self.result['spec'], ensure_ascii=False, indent=2)
                           if recipe else self.result['cif'])
                Path(d.GetPath()).write_text(content, encoding='utf-8')
                self.status('已保存  ' + d.GetPath())
            except OSError as exc:
                self.status(str(exc), True)

    def confirm(self):
        if self.result is not None and not self.job:
            self.EndModal(wx.ID_OK)


class _Glyphs:
    """Use the desktop's occupancy glyphs directly from the expanded ASE rows."""
    def __init__(self, data, points, colors):
        self.points = points
        common = {num: group[0] for group in data['mixed'] for num in group}
        locations = {}
        self.glyphs, self.primary = {}, []
        for i, row in enumerate(data['rows']):
            k = locations.setdefault(common.get(row[0], row[0]), i)
            self.primary.append(k)
            self.glyphs.setdefault(k, []).append((colors[row[2]], row[6]))
        for k, parts in self.glyphs.items():
            remaining = 1 - sum(w for _, w in parts)
            if remaining > 1.e-5:
                parts.append((COLORS['Vacancy'], remaining))
            self.glyphs[k] = tuple(parts)

    def cartesian(self, boundary):
        ids = np.fromiter(self.glyphs, dtype=int)
        return self.points[ids], ids
