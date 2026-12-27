"""Native desktop settings, histories and real-space inspection for box40."""
from copy import deepcopy
import csv
import io
from itertools import combinations_with_replacement, product
from pathlib import Path
import re

import numpy as np
from scipy.spatial import cKDTree
import wx
from matplotlib.figure import Figure
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg
from mpl_toolkits.mplot3d.art3d import Line3DCollection

import box40
import project as P
import qwindows
from widgets import (ACC, BLUE, DIM, INK, NAV_BG, NAVY, PALE, WHITE, WARM,
                     Btn, bx, cb, dip, font, line, mid, pad, panel, put, text)


def _size(d, minimum, preferred):
    area = wx.Display(d).GetClientArea()
    d.SetMinSize(tuple(min(dip(d, n), limit-12) for n, limit in zip(minimum, area.Size)))
    d.SetSize(tuple(min(dip(d, n), limit-12) for n, limit in zip(preferred, area.Size)))
    d.CentreOnParent()


def _input(p, name, value='', width=72, hint=''):
    w = wx.TextCtrl(p, value=str(value), name=name, size=dip(p, (width, 28)))
    w.SetFont(font(10))
    if hint:
        w.SetHint(hint)
    return w


def _tokens(s):
    return [t for t in re.split(r'[\s,，×]+', s.strip()) if t]


def _limits(lines):
    result = {}
    for row in lines.splitlines():
        if not row.strip():
            continue
        parts = _tokens(row.replace('=', ' '))
        if len(parts) != 2:
            raise ValueError('每行填写一个元素对和下限，如 Si-O 1.45。')
        key, value = parts
        if key in result:
            raise ValueError('请删除重复的元素对 ' + key)
        result[key] = float(value)
    return result


def _pair_text(rules):
    return '\n'.join(f'{k}  {v:g}' for k, v in rules.items())


class BoxDialog(wx.Dialog):
    """The experiment remains intact. Model substitutions live in the recipe."""
    def __init__(self, parent, g, cfg=None):
        super().__init__(parent, title='Kailong PDF    大胞精修    /    '+g['title'],
                         style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER | wx.MAXIMIZE_BOX)
        self.g = g
        self.result = None
        self.fields = {}
        history = g.get('box_runs', [])
        cfg = deepcopy(cfg if cfg is not None else (history[-1]['settings'] if history else box40.make(g)))
        self.model = cfg['model']
        self.SetBackgroundColour(WHITE)
        self.SetFont(font())
        root = bx()
        self.SetSizer(root)
        banner = panel(self, NAVY)
        row = bx(True)
        banner.SetSizer(row)
        mid(row, text(banner, '大胞精修', 14, True, WHITE), 17)
        mid(row, text(banner, '非晶、玻璃、液体及晶体超胞', 10, False, '#B8DDDE'), 4, 1)
        label = P.PROBES[g['probe']]+'    /    '+qwindows.scope(g)
        mid(row, text(banner, label, 10, True, WHITE), 17)
        banner.SetMinSize((-1, dip(self, 52)))
        put(root, banner)
        view = wx.ScrolledWindow(self, style=wx.VSCROLL | wx.TAB_TRAVERSAL)
        view.SetBackgroundColour(WHITE)
        view.SetScrollRate(0, dip(self, 12))
        body = bx()
        view.SetSizer(body)
        put(root, view, 0, 1)
        sources = bx(True)
        self.name = text(view, '', 10, True, INK, wx.ST_ELLIPSIZE_MIDDLE)
        self.name.SetMinSize((dip(self, 130), -1))
        mid(sources, self.name, 5, 1)
        mid(sources, Btn(view, '本组 CIF', self.original, 'undo', 'edge', sz=9), 3)
        if history:
            mid(sources, Btn(view, '上次最佳结构', self.previous, 'history', 'edge', sz=9), 3)
        mid(sources, Btn(view, '随机初模', self.random, 'cube', 'edge', sz=9), 3)
        mid(sources, Btn(view, '选择 CIF / XYZ', self.pick, 'open', 'edge', sz=9), 3)
        body.Add(sources, 0, wx.ALL | wx.EXPAND, dip(self, 10))
        put(body, line(view))
        columns = bx(True)
        body.Add(columns, 0, wx.ALL | wx.EXPAND, dip(self, 4))
        left, right = bx(), bx()
        columns.Add(left, 1, wx.ALL | wx.EXPAND, dip(self, 11))
        columns.Add(right, 1, wx.ALL | wx.EXPAND, dip(self, 11))

        def section(s, title):
            put(s, text(view, title, 11, True, ACC))
            pad(s, view, 8)
            grid = wx.FlexGridSizer(0, 2, dip(view, 7), dip(view, 10))
            grid.AddGrowableCol(1, 1)
            put(s, grid)
            return grid

        def field(grid, name, *keys, hint='', tip=''):
            title = text(view, name, 9, False, INK)
            grid.Add(title, 0, wx.ALIGN_CENTER_VERTICAL)
            controls = bx(True)
            for key in keys:
                if key == 'window':
                    w = wx.Choice(view, choices=list(qwindows.LABELS.values()), name='Q 窗')
                    w.SetSelection(list(qwindows.LABELS).index(cfg['window']))
                else:
                    v = cfg[key]
                    if isinstance(v, list):
                        v = ' '.join(str(x) for x in v)
                    elif isinstance(v, float):
                        v = f'{v:.12g}'
                    w = _input(view, name, v, hint=hint)
                if tip:
                    title.SetToolTip(tip)
                    w.SetToolTip(tip)
                self.fields[key] = w
                if controls.GetItemCount():
                    mid(controls, text(view, '至', 9, False, DIM), 6)
                mid(controls, w, 0, 1)
            grid.Add(controls, 1, wx.EXPAND)

        grid = section(left, '观测谱与仪器参数')
        field(grid, 'Q 范围  (Å⁻¹)', 'qmin', 'qmax')
        field(grid, 'Q 窗函数', 'window')
        field(grid, 'r 范围  (Å)', 'rmin', 'rmax')
        field(grid, '留出区间  (Å)', 'holdout', hint='可选，填两个端点')
        field(grid, '配对宽度 σ  (Å)', 'sigma', tip='所有元素对共用的固定高斯标准差。')
        field(grid, 'Qdamp  (Å⁻¹)', 'qdamp', tip='固定的实空间振幅衰减系数。')
        pad(left, view, 9)
        note = ('按原始倒空间谱重算观测曲线与 Q 窗。' if g.get('spectrum') else
                '已有 G(r) 保持原样。Q 范围和窗须与原变换匹配。')
        put(left, text(view, note, 9, False, DIM))
        pad(left, view, 20)
        grid = section(left, '周期边界')
        field(grid, '晶格等比缩放', 'lattice_scale', tip='在自动扩胞前固定缩放所有晶胞矢量，只作用一次。')
        field(grid, '最少扩胞倍数', 'repeat', tip='依次填写 a b c 的倍数。满足周期半盒条件所需的倍数更大时自动增加。')
        field(grid, '径向外延  (Å)', 'padding', tip='r 上限至截断半径的余弦渐消区宽度。')
        field(grid, '普通 XYZ 晶胞', 'cell', hint='a b c  或  a b c α β γ')
        pad(left, view, 10)
        put(left, text(view, '普通 XYZ 需填写晶胞。扩展 XYZ 优先使用 Lattice。', 9, False, DIM))
        grid = section(right, '随机试移')
        field(grid, '试移总次数', 'steps', tip='设为 0 仅计算初始模型及非负尺度。')
        field(grid, '随机种子', 'seed')
        field(grid, '初始步长  (Å)', 'step', tip='在球内均匀采样位移，半径逐步降至初始值的四分之一。')
        field(grid, '总位移上限  (Å)', 'limit', tip='相对起点的未折回位移上限，0 表示不限制。')
        field(grid, '初温  (Rw 百分点)', 'temperature', tip='控制接受较差试移的概率，0 表示仅接受下降步。')
        field(grid, '固定元素', 'frozen', hint='可选，如 Si O')
        pad(right, view, 9)
        put(right, text(view, '零步仅计算初模。总位移上限为 0 时允许自由扩散。', 9, False, DIM))
        pad(right, view, 20)
        grid = section(right, '原子间最短距离')
        field(grid, '默认下限  (Å)', 'dmin')
        pad(right, view, 7)
        add = bx(True)
        self.pair = wx.ComboBox(view, size=dip(view, (100, 28)), name='元素对')
        self.pair.SetHint('元素对')
        self.lower = _input(view, '距离下限', hint='下限 Å')
        mid(add, self.pair, 0, 1)
        mid(add, self.lower, 7, 1)
        mid(add, Btn(view, '写入下限', self.set_pair, 'add', 'edge', h=28, sz=9))
        put(right, add)
        pad(right, view, 6)
        self.rules = wx.TextCtrl(view, value=_pair_text(cfg['pair_min']), name='元素对距离下限',
                                 style=wx.TE_MULTILINE, size=(-1, dip(view, 67)))
        self.rules.SetHint('每行一对，如 Si-O 1.45')
        put(right, self.rules)
        pad(right, view, 5)
        put(right, text(view, '单独设置的元素对优先。删除整行可恢复默认值。', 9, False, DIM))
        self.info = wx.TextCtrl(self, style=wx.TE_MULTILINE | wx.TE_READONLY | wx.BORDER_NONE,
                                size=(-1, dip(self, 48)))
        self.info.SetBackgroundColour(NAV_BG)
        self.info.SetFont(font(9))
        root.Add(self.info, 0, wx.EXPAND | wx.LEFT | wx.RIGHT, dip(self, 15))
        foot = bx(True)
        mid(foot, Btn(self, '检查模型', self.check, 'check', 'edge'), 4)
        foot.AddStretchSpacer()
        mid(foot, wx.Button(self, wx.ID_CANCEL, '取消'), 6)
        mid(foot, Btn(self, '开始计算', self.finish, 'play', 'main'), 4)
        root.Add(foot, 0, wx.ALL | wx.EXPAND, dip(self, 9))
        self.show_name()
        _size(self, (774, 508), (935, 722))
        if len((self.model or {'text': g['cif']})['text']) < 60000:
            self.check()
        else:
            self.message('模型已载入。可点击“检查模型”查看自动扩胞倍数、原子数与密度。')

    def message(self, value, error=False):
        self.info.SetForegroundColour(WARM if error else INK)
        self.info.ChangeValue(value)
        self.info.ShowPosition(0)

    def show_name(self):
        label = (self.model.get('name', self.model['kind'].upper()) if self.model else
                 self.g.get('cif_name', '当前工程 CIF'))
        self.name.SetLabel('初始模型    ' + label)
        self.name.SetToolTip(label)
        plain = bool(self.model and self.model['kind'] == 'xyz' and
                     not re.search(r'\blattice\s*=', self.model['text'], re.I))
        self.fields['cell'].Enable(plain)
        self.Layout()

    def original(self):
        self.model = None
        self.rules.ChangeValue(_pair_text(self.g.get('box_pair_min', {})))
        self.fields['frozen'].ChangeValue('')
        self.show_name()
        self.check()

    def random(self):
        with wx.Dialog(self, title='按组成和密度生成周期初模') as d:
            d.SetFont(font())
            d.SetBackgroundColour(WHITE)
            root = bx()
            d.SetSizer(root)
            form = bx()
            root.Add(form, 0, wx.ALL | wx.EXPAND, dip(self, 16))
            put(form, text(d, '元素与原子数', 10, True, INK))
            pad(form, d, 6)
            recipe = (self.model or {}).get('generator', {})
            labels = '  '.join(f'{e} {n}' for e, n in recipe.get('counts', {}).items())
            counts = _input(d, '元素与原子数', labels, 380, '例如 Si 72 O 144')
            put(form, counts)
            pad(form, d, 10)
            density = _input(d, '密度', recipe.get('density', ''), 90, '密度')
            row = bx(True)
            mid(row, density, 0, 1)
            units = wx.Choice(d, choices=['质量密度  (g/cm³)', '数密度  (原子/Å³)'])
            units.SetSelection(int(recipe.get('unit') == 'number'))
            mid(row, units, 4)
            put(form, row)
            pad(form, d, 10)
            put(form, text(d, '沿用主窗口的随机种子和全部距离下限。\n仅按硬球排斥装箱，不保证化学配位或液态平衡。', 9, False, DIM))
            pad(form, d, 10)
            put(form, d.CreateButtonSizer(wx.OK | wx.CANCEL))
            d.SetSizerAndFit(root)
            d.CentreOnParent()
            if d.ShowModal() != wx.ID_OK:
                return
            try:
                values = _tokens(counts.Value)
                if not values or len(values) % 2 or len(set(values[::2])) != len(values)//2:
                    raise ValueError('请交替填写各元素和数量，每种元素只填一次。')
                composition = dict(zip(values[::2], map(int, values[1::2])))
                with wx.BusyCursor():
                    self.model = box40.random_model(composition, float(density.Value), unit=('mass', 'number')[units.Selection],
                        seed=int(self.fields['seed'].Value), dmin=float(self.fields['dmin'].Value),
                        pair_min=_limits(self.rules.Value))
                self.fields['repeat'].ChangeValue('1 1 1')
                self.fields['lattice_scale'].ChangeValue('1')
                self.show_name()
                self.check()
            except (ValueError, TypeError, OverflowError) as exc:
                self.message(str(exc), True)

    def previous(self):
        self.model = box40.resume(self.g['box_runs'][-1])['model']
        self.fields['lattice_scale'].ChangeValue('1')
        self.fields['repeat'].ChangeValue('1 1 1')
        self.show_name()
        self.check()

    def pick(self):
        with wx.FileDialog(self, '选择单帧周期模型', wildcard='周期原子模型|*.cif;*.xyz;*.extxyz|所有文件|*.*',
                           style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST) as dlg:
            if dlg.ShowModal() != wx.ID_OK:
                return
            path = Path(dlg.GetPath())
        try:
            if path.suffix.lower() in ('.xyz', '.extxyz'):
                kind, body = 'xyz', path.read_text(encoding='utf-8-sig')
            else:
                import cif40
                kind, body = 'cif', cif40.read(path, parent=self)
            if body is None:
                return
            self.model = dict(kind=kind, text=body, name=path.name)
            self.rules.Clear()
            self.fields['frozen'].Clear()
            self.fields['cell'].Clear()
            self.show_name()
            self.check()
        except Exception as exc:
            self.message(str(exc), True)

    def set_pair(self):
        try:
            key = self.pair.Value.strip()
            if not re.fullmatch(r'[A-Z][a-z]?-[A-Z][a-z]?', key):
                raise ValueError('请选择或填写元素对，如 Si-O。')
            value = float(self.lower.Value)
            if not .2 <= value <= 20:
                raise ValueError('距离下限应在 0.2 至 20 Å 之间。')
            rules = _limits(self.rules.Value)
            rules.pop('-'.join(key.split('-')[::-1]), None)
            rules[key] = value
            self.rules.ChangeValue(_pair_text(rules))
            self.message(f'{key} 最短距离已设为 {value:g} Å。')
        except ValueError as exc:
            self.message(str(exc), True)

    def checked(self):
        cfg = box40.make(self.g)
        for key, field in self.fields.items():
            try:
                if key == 'window':
                    cfg[key] = list(qwindows.LABELS)[field.Selection]
                elif key in ('steps', 'seed'):
                    cfg[key] = int(field.Value)
                elif key in ('repeat', 'cell', 'holdout', 'frozen'):
                    convert = {'repeat': int, 'frozen': str}.get(key, float)
                    cfg[key] = list(map(convert, _tokens(field.Value))) if field.IsEnabled() else []
                else:
                    cfg[key] = float(field.Value)
            except ValueError:
                field.SetFocus()
                field.SelectAll()
                raise ValueError(f'请检查“{field.Name}”的数值。') from None
        cfg.update(pair_min=_limits(self.rules.Value), model=deepcopy(self.model))
        box40.validate(self.g, cfg)
        return cfg

    def check(self):
        try:
            info = box40.inspect(self.g, self.checked())
            names = sorted(info['counts'])
            self.pair.SetItems(['-'.join(p) for p in combinations_with_replacement(names, 2)])
            self.pair.SetSelection(0)
            counts = '    '.join(f'{e} × {n:,}' for e, n in info['counts'].items())
            repeat = ' × '.join(map(str, info['repeat']))
            lengths = ' × '.join(f'{a:.4g}' for a in info['cell'][:3])
            self.message(f"扩胞  {repeat}      共 {info['n_atoms']:,} 个原子      {counts}\n"
                         f"晶胞边长  {lengths} Å      数密度  {info['density']:.6g} Å⁻³      试移时固定晶胞和组成")
        except Exception as exc:
            self.message(str(exc), True)

    def finish(self):
        try:
            self.result = self.checked()
        except (ValueError, TypeError, OverflowError) as exc:
            self.message(str(exc), True)
            return
        self.EndModal(wx.ID_OK)



def _pct(v):
    return '—' if v is None else f'{v:.2f}%'


def _axes(ax):
    ax.tick_params(colors=DIM, labelsize=9, length=3)
    ax.spines[['top', 'right']].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#86A0AA')
    ax.grid(axis='y', color='#EAF0F2', linewidth=.65)
    ax.set_axisbelow(True)


def _nearby(frac, basis, elements, pair, centre, cutoff):
    """Periodic contacts for inspection; a selected centre shows its actual images."""
    a, b = pair
    source = np.flatnonzero(elements == a)
    target = np.flatnonzero(elements == b)
    total = len(source)
    if centre is not None:
        if not 0 <= centre < len(elements) or elements[centre] != a:
            raise ValueError(f'请填写元素 {a} 的原子编号，如 {source[0]+1}。')
        source = np.array([centre])
    elif len(source) > 3000:
        source = source[np.linspace(0, len(source)-1, 3000).astype(int)]
    inv = np.linalg.inv(basis)
    height = 1 / np.linalg.norm(inv, axis=0)
    if not 0 < cutoff <= min(height) / 2:
        raise ValueError(f'邻域半径须大于 0 且不超过最小面间高度的一半 {min(height)/2:.4g} Å。')
    tree = cKDTree((frac[target] * height) % height, boxsize=height)
    radius = cutoff * np.linalg.norm(inv * height, 2)
    coords, labels, links, numbers = [], [], [], []
    for i in source:
        near = target[tree.query_ball_point(frac[i] * height, radius)]
        near = near[near != i]
        df = frac[near] - frac[i]
        df -= np.rint(df)
        vec = df @ basis
        d = np.linalg.norm(vec, axis=1)
        keep = np.flatnonzero(d <= cutoff)
        numbers.append(len(keep))
        origin = frac[i] @ basis
        coords.append(origin)
        labels.append(i)
        if centre is not None:
            keep = keep[np.argsort(d[keep])]
        for j in keep:
            if len(links) >= 6000:
                break
            if a == b and total == len(source) and i > near[j]:
                continue
            endpoint = origin + vec[j]
            links.append((origin, endpoint))
            if a != b or centre is not None or len(source) != total or np.any(abs(df[j]-frac[near[j]]+frac[i]) > .5):
                coords.append(endpoint)
                labels.append(near[j])
    caption = (f'{a}{centre+1} 近邻 {b} × {numbers[0]}' if centre is not None else
               f'{a} 中心 {len(source):,} / {total:,}    平均近邻 {b}  {np.mean(numbers):.3f}')
    if len(links) >= 6000:
        caption += '    最多绘制 6,000 条连线'
    return np.array(coords), np.array(labels), links, caption


class BoxResults(wx.Dialog):
    """Results are read from archived curves and coordinates, never the active editor."""
    def __init__(self, parent, g):
        super().__init__(parent, title='Kailong PDF    大胞精修结果    /    ' + g['title'],
                         style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER | wx.MAXIMIZE_BOX)
        self.SetFont(font())
        self.SetBackgroundColour(WHITE)
        self.rows = g['box_runs'][::-1]
        self.recipe = None
        self.atoms = None
        root = bx()
        self.SetSizer(root)
        banner = panel(self, NAVY)
        row = bx(True)
        banner.SetSizer(row)
        mid(row, text(banner, '大胞精修结果', 14, True, WHITE), 16)
        labels = []
        for i, item in enumerate(self.rows):
            s = item['data']['summary']
            labels.append(f"第 {len(self.rows)-i} 轮      {item['when']}      {s['n_atoms']:,} 个原子"
                          f"      Rw   {_pct(s['initial_rw'])}  →  {_pct(s['pdf_rw'])}")
        self.history = wx.Choice(banner, choices=labels, name='大胞精修历史')
        self.history.SetSelection(0)
        self.history.Bind(wx.EVT_CHOICE, self.refresh)
        mid(row, self.history, 14, 1)
        banner.SetMinSize((-1, dip(self, 53)))
        put(root, banner)
        metrics = bx(True)
        self.labels = []
        for i in range(4):
            p = panel(self, PALE if i == 0 else NAV_BG)
            col = bx()
            p.SetSizer(col)
            val = text(p, '', 13, True, ACC if i == 0 else INK, wx.ST_ELLIPSIZE_END)
            tag = text(p, '', 9, False, DIM, wx.ST_ELLIPSIZE_END)
            col.Add(val, 0, wx.TOP | wx.LEFT | wx.EXPAND, dip(self, 10))
            col.Add(tag, 0, wx.ALL | wx.EXPAND, dip(self, 10))
            self.labels.append((val, tag))
            put(metrics, p, 3, 1)
        root.Add(metrics, 0, wx.ALL | wx.EXPAND, dip(self, 5))
        self.pages = wx.Notebook(self)
        self.figures, self.views = [], []
        for title in ('G(r) 与残差', '三维位移与近邻', '搜索轨迹', '距离与诊断'):
            view = panel(self.pages)
            self.pages.AddPage(view, title)
            content = bx()
            view.SetSizer(content)
            self.views.append(view)
            if len(self.views) == 2:
                self._spatial_controls(view, content)
            if len(self.views) <= 3:
                fig = Figure(figsize=(8, 4), dpi=96)
                canvas = FigureCanvasWxAgg(view, -1, fig)
                canvas.SetMinSize((50, 50))
                self.figures.append((fig, canvas))
                put(content, canvas, 0, 1)
        self.figures[0][1].mpl_connect('scroll_event', self.zoom)
        self.figures[0][1].mpl_connect('button_press_event', lambda e: self.draw_pdf() if e.dblclick else None)
        self.notes = wx.TextCtrl(view, style=wx.TE_READONLY | wx.TE_MULTILINE | wx.BORDER_NONE)
        self.notes.SetFont(font(10))
        self.notes.SetBackgroundColour(NAV_BG)
        self.notes.SetForegroundColour(INK)
        put(content, self.notes, 7, 1)
        self.table = wx.ListCtrl(view, style=wx.LC_REPORT | wx.BORDER_NONE | wx.LC_HRULES)
        for i, label in enumerate(('元素对', '硬下限  (Å)', '初始最近  (Å)', '最终最近  (Å)')):
            self.table.InsertColumn(i, label, width=dip(self, 170))
        put(content, self.table, 6, 1)
        self.pages.Bind(wx.EVT_NOTEBOOK_PAGE_CHANGED, self.change_page)
        root.Add(self.pages, 1, wx.EXPAND | wx.LEFT | wx.RIGHT, dip(self, 11))
        foot = bx(True)
        mid(foot, Btn(self, '导出整套结果', self.export, 'export', 'edge'), 4)
        self.save_button = Btn(self, '保存当前图', self.save, 'plot', 'edge')
        mid(foot, self.save_button, 3)
        self.notice = text(self, '', 9, False, DIM, wx.ST_ELLIPSIZE_END)
        mid(foot, self.notice, 8, 1)
        mid(foot, Btn(self, '关闭', self.Close, kind='edge', width=64), 4)
        mid(foot, Btn(self, '采用此轮续修', self.resume, 'tune', 'main'), 4)
        root.Add(foot, 0, wx.ALL | wx.EXPAND, dip(self, 9))
        _size(self, (810, 525), (1100, 780))
        self.refresh()

    def _spatial_controls(self, view, content):
        bar = bx(True)
        self.pair = wx.Choice(view, choices=['全部原子'], name='中心与近邻', size=dip(view, (112, 28)))
        self.pair.Bind(wx.EVT_CHOICE, self.change_pair)
        mid(bar, self.pair, 4)
        mid(bar, text(view, '半径 Å', 9), 4)
        self.cutoff = _input(view, '邻域半径', 3., 60)
        mid(bar, self.cutoff)
        mid(bar, text(view, '中心编号', 9), 5)
        self.centre = _input(view, '中心原子编号', width=70, hint='全部')
        mid(bar, self.centre)
        self.vectors = cb(view, '显示位移线', False, self.draw_spatial)
        mid(bar, self.vectors, 8)
        mid(bar, Btn(view, '更新', self.draw_spatial, 'check', 'edge', h=27, sz=9), 4)
        bar.AddStretchSpacer()
        mid(bar, text(view, '拖动旋转，右键缩放', 9, False, DIM), 5)
        content.Add(bar, 0, wx.ALL | wx.EXPAND, dip(self, 5))

    def refresh(self, event=None):
        self.step = self.rows[self.history.Selection]
        self.atoms = None
        s = self.step['data']['summary']
        cfg = self.step['settings']
        labels = [(_pct(s['pdf_rw']), '全区间 Rw    初始 ' + _pct(s['initial_rw'])),
                  (f"{s['accepted']:,} / {s['steps']:,}", f"接受 / 试移    最佳第 {s['best_step']:,} 步"),
                  (f"{s['rms_move']:.4f} Å", f"均方根位移    最大 {s['max_move']:.4f} Å"),
                  (_pct(s['pdf_holdout']), '留出 Rw    初始 ' + _pct(s['initial_holdout']))]
        if not s['n_holdout']:
            labels[-1] = (f"{s['n_atoms']:,} 个原子", f"发生位移 {s['n_moved']:,}    可动 {s['n_mobile']:,}")
        for (v, t), (value, tag) in zip(self.labels, labels):
            v.SetLabel(value)
            t.SetLabel(tag)
            t.SetToolTip(tag)
            v.Parent.Layout()
        counts = '   '.join(f'{e} × {n:,}' for e, n in s['counts'].items())
        repeat = ' × '.join(map(str, s['repeat']))
        info = [f"{counts}       扩胞 {repeat}       数密度 {s['density']:.6g} Å⁻³       截断半径 {s['rc']:.4g} Å",
                f"{P.PROBES[s['probe']]}    {s['scope']}    Q {cfg['qmin']:g}–{cfg['qmax']:g} Å⁻¹    "
                f"{qwindows.LABELS[cfg['window']]}    r {cfg['rmin']:g}–{cfg['rmax']:g} Å    尺度 {s['scale']:.6g}",
                f"拟合 Rw {_pct(s['initial_train'])} → {_pct(s['pdf_train'])}    拟合 {s['n_fit']} 点    留出 {s['n_holdout']} 点"
                f"    位移超限 {s['rejected_limit']:,} 次    距离过短 {s['rejected_distance']:,} 次",
                f"种子 {s['seed']}    完整复算与增量更新的相对差 {s['rebuild_error']:.3g}    下表空缺表示截断半径内无该元素对。"]
        self.notes.ChangeValue('\n'.join(info + s['notes']))
        self.notes.ShowPosition(0)
        self.table.DeleteAllItems()
        for pair, limit, d0, d1 in s['pairs']:
            i = self.table.InsertItem(self.table.ItemCount, pair)
            for j, v in enumerate((limit, d0, d1), 1):
                self.table.SetItem(i, j, '—' if v is None else f'{v:.5f}')
        elements = sorted(s['counts'])
        self.pair.SetItems(['全部原子'] + [f'{a} → {b}' for a, b in product(elements, repeat=2)])
        self.pair.SetSelection(0)
        self.centre.ChangeValue('')
        self.Layout()
        self.draw()

    def change_page(self, event):
        event.Skip()
        if hasattr(self, 'step'):
            self.draw()

    def draw(self):
        page = self.pages.Selection
        self.save_button.Enable(page < 3)
        self.notice.SetForegroundColour(DIM)
        self.notice.SetLabel('')
        if page == 0:
            self.draw_pdf()
        elif page == 1:
            self.change_pair()
        elif page == 2:
            self.draw_trace()
        else:
            self.notice.SetLabel('模型坐标与位移为当前约束下的候选解。')
        self.Layout()

    def draw_pdf(self):
        fig, canvas = self.figures[0]
        fig.clear()
        obs, diff = fig.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [3, 1]})
        fig.subplots_adjust(left=.094, right=.975, top=.9, bottom=.13, hspace=.13)
        r, y, start, final, residual, _ = np.array(self.step['data']['pdf']).T
        self.full = r[0], r[-1]
        self.axes = obs, diff
        for ax in self.axes:
            _axes(ax)
            ax.set_xlim(*self.full)
            if self.step['settings']['holdout']:
                ax.axvspan(*self.step['settings']['holdout'], color='#FBE2B6', alpha=.55,
                           label='Holdout', zorder=0)
        obs.plot(r, start, color='#BF713B', lw=1.1, ls='--', label='Initial')
        obs.plot(r, y, 'o', ms=3., mfc='white', mec=INK, mew=.75, label='Observed')
        obs.plot(r, final, color=ACC, lw=1.6, label='Refined')
        obs.legend(frameon=False, ncols=4, loc='lower left', bbox_to_anchor=(0, 1), fontsize=9)
        obs.set_ylabel('G(r)' if self.step['data']['summary']['scope'] == 'G(r)' else 'G*(r)')
        diff.axhline(0, color=DIM, lw=.75)
        diff.plot(r, residual, color=BLUE, lw=1.2)
        diff.set_ylabel('Obs. − calc.')
        diff.set_xlabel('r (Å)')
        canvas.draw()
        self.notice.SetLabel('滚轮缩放，双击复位。残差为观测值减计算值。')

    def zoom(self, event):
        if event.inaxes is None or event.xdata is None:
            return
        lo, hi = self.full
        x, y = event.xdata + (np.asarray(event.inaxes.get_xlim()) - event.xdata) * (.8 if event.step > 0 else 1.25)
        if y-x > 1.e-5 * (hi-lo):
            event.inaxes.set_xlim(max(lo, x), min(hi, y))
            self.figures[0][1].draw_idle()

    def draw_trace(self):
        fig, canvas = self.figures[2]
        fig.clear()
        top, bottom = fig.subplots(2, 1, sharex=True, gridspec_kw={'height_ratios': [2, 1]})
        fig.subplots_adjust(left=.1, right=.97, top=.9, bottom=.13, hspace=.13)
        step, current, best, accepted, _ = np.array(self.step['data']['trace']).T
        for ax in (top, bottom):
            _axes(ax)
        top.plot(step, current, color='#A65D35', lw=1.4, label='Current')
        top.plot(step, best, color=ACC, lw=1.5, label='Best')
        top.legend(frameon=False, ncols=2, loc='lower left', bbox_to_anchor=(0, 1), fontsize=9)
        top.set_ylabel('Fit Rw (%)')
        bottom.plot(step, 100*accepted/np.maximum(1, step), color=BLUE)
        bottom.set_ylabel('Accepted (%)')
        bottom.set_xlabel('Trial number')
        canvas.draw()
        self.notice.SetLabel('上图为搜索所用拟合点的 Rw，下图为累计接受率。')

    def change_pair(self, event=None):
        detail = self.pair.Selection > 0
        self.centre.Enable(detail)
        self.cutoff.Enable(detail)
        if event is not None:
            self.centre.ChangeValue('')
        self.draw_spatial()

    def draw_spatial(self):
        if self.atoms is None:
            lines = csv.reader(io.StringIO(P.get_artifact(self.step, 'displacements.csv')))
            next(lines)
            rows = list(lines)
            self.atoms = np.array([v[1] for v in rows]), np.array([v[2:] for v in rows], float)
        elements, values = self.atoms
        basis = np.asarray(self.step['data']['summary']['basis'])
        frac, delta, norm = values[:, :3], values[:, 3:6], values[:, 6]
        centre = None
        links = []
        if self.pair.Selection:
            try:
                pair = self.pair.StringSelection.split(' → ')
                centre = int(self.centre.Value)-1 if self.centre.Value.strip() else None
                xyz, ids, links, msg = _nearby(frac, basis, elements, pair, centre, float(self.cutoff.Value))
            except (TypeError, ValueError) as exc:
                self.notice.SetLabel(str(exc))
                self.notice.SetForegroundColour(WARM)
                return
        else:
            ids = np.arange(len(elements))
            if len(ids) > 8000:
                ids = ids[np.linspace(0, len(ids)-1, 8000).astype(int)]
            xyz = frac[ids] @ basis
            msg = f'按位移长度着色    显示 {len(ids):,} / {len(elements):,} 个原子'
        fig, canvas = self.figures[1]
        fig.clear()
        ax = fig.add_axes((.015, .028, .83, .94), projection='3d')
        ax.set_proj_type('ortho')
        ax.view_init(elev=20, azim=-59)
        ax.set_axis_off()
        if centre is None:
            vertices = np.array(list(product((0., 1.), repeat=3)))
            edges = [np.array([a, b]) @ basis for a in vertices for b in vertices
                     if sum(a < b) == 1 and not np.any(a > b)]
            ax.add_collection3d(Line3DCollection(edges, colors='#7894A1', linewidths=.8))
        if links:
            ax.add_collection3d(Line3DCollection(links, colors='#648791', linewidths=1.2, alpha=.68))
        if self.vectors.Value:
            segments = np.stack((xyz-delta[ids], xyz), axis=1)
            ax.add_collection3d(Line3DCollection(segments, colors=WARM, linewidths=1.6))
        points = ax.scatter(*xyz.T, c=norm[ids], cmap='viridis', vmin=0., vmax=max(.001, norm.max()),
                            s=float(np.clip(750/np.sqrt(len(ids)), 5, 200)), edgecolors='white',
                            linewidths=.32, depthshade=False)
        if centre is not None and len(ids) <= 60:
            for pos, j in zip(xyz, ids):
                ax.text(*pos, f'  {elements[j]}{j+1}', color=INK, fontsize=9)
        bounds = xyz if centre is not None else np.vstack([xyz, vertices @ basis])
        span = np.maximum(np.ptp(bounds, axis=0), .5)
        midpt = .5*(bounds.max(axis=0)+bounds.min(axis=0))
        for setter, v, width in zip((ax.set_xlim, ax.set_ylim, ax.set_zlim), midpt, span):
            setter(v-width*.53, v+width*.53)
        ax.set_box_aspect(span, zoom=1.15)
        bar = fig.colorbar(points, cax=fig.add_axes((.82, .2, .019, .6)))
        bar.set_label('Displacement (Å)', color=INK, fontsize=10)
        bar.ax.tick_params(colors=DIM, labelsize=9)
        self.spatial_axes = ax
        canvas.draw()
        self.notice.SetForegroundColour(DIM)
        self.notice.SetLabel(msg)
        self.notice.SetToolTip(msg)

    def resume(self):
        self.recipe = box40.resume(self.step)
        self.EndModal(wx.ID_OK)

    def export(self):
        with wx.DirDialog(self, '选择保存位置，将自动创建结果子目录') as dlg:
            if dlg.ShowModal() != wx.ID_OK:
                return
            target = Path(dlg.GetPath()) / ('box_' + P.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
        try:
            P.unpack(self.step, target)
            self.notice.SetLabel('已导出至 ' + str(target))
            self.notice.SetToolTip(str(target))
        except Exception as exc:
            wx.MessageBox(str(exc), '导出失败', parent=self)

    def save(self):
        with wx.FileDialog(self, '保存当前视图', defaultFile=('box_pdf', 'box_3d', 'box_trace')[self.pages.Selection],
                           wildcard='PNG (*.png)|*.png|SVG (*.svg)|*.svg',
                           style=wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT) as dlg:
            if dlg.ShowModal() != wx.ID_OK:
                return
            target = Path(dlg.GetPath()).with_suffix(('.png', '.svg')[dlg.GetFilterIndex()])
        try:
            self.figures[self.pages.Selection][0].savefig(target, dpi=300, bbox_inches='tight')
        except Exception as exc:
            wx.MessageBox(str(exc), '保存失败', parent=self)
