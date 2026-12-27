"""CSNS GPPD 90° Bank 2 histograms and explicitly requested relative F*(Q)."""
from io import BytesIO
from pathlib import Path
import re

import numpy as np
import scatterio


_NAME = re.compile(
    r'GPPD_BANK2_RUN(\d+)_BIN\d+(?:\.\d+)?_V(\.gsa|\.dat|_d\.dat|\.histogramIgor)',
    re.I | re.ASCII)
_TITLE = re.compile(
    r'GPPD Diffraction Histogram for 90-degree bank, RUN(\d+)(?:, Rexp is \d+(?:\.\d+)?(?:e[+-]?\d+)?)?',
    re.I | re.ASCII)
_BANK = re.compile(
    r'bank 2 ([1-9]\d*) \1 ralf \d+ \d+ \d+ \d+(?:\.\d+)? fxye', re.ASCII)
_ROUTES = {
    '.gsa': ('GSA', 'tof', 'GSA 通道中点'),
    '.dat': ('TOF_DAT', 'tof', 'TOF DAT'),
    '_d.dat': ('D_DAT', 'd', 'd DAT'),
    '.histogramigor': ('IGOR', 'tof', 'Igor TOF'),
}


def _header(path):
    match = _NAME.fullmatch(path.name)
    if not match:
        return None
    run = int(match[1])
    route, axis, label = _ROUTES[match[2].lower()]
    # Igor's three-line header contains neither the instrument nor the run.
    with path.open('rb') as stream:
        lines = [stream.readline(512).decode('utf-8-sig').rstrip()
                 for _ in range(3 if route == 'IGOR' else 2)]
    fields = [' '.join(line.lower().split()) for line in lines]
    if route == 'IGOR':
        if fields != ['igor', 'waves/o tof yint yerr', 'begin']:
            return None
    else:
        title = _TITLE.fullmatch(fields[0])
        if not title or int(title[1]) != run:
            return None
        if route == 'GSA':
            if not _BANK.fullmatch(fields[1]):
                return None
        elif fields[1] != f'{axis} int err':
            return None
    return dict(run=run, route=route, axis=axis, label=label), lines


def identify(path):
    """Match only the known filename and header combination, without loading data."""
    try:
        match = _header(Path(path))
    except (OSError, ValueError):
        return None
    return match[0] if match else None


def read(path):
    """Return metadata, channel centres (µs or Å), intensity and its uncertainty."""
    path = Path(path)
    match = _header(path)
    if not match:
        raise ValueError('未识别为 GPPD 90° Bank 2 直方图，请核对原文件名、测次和列名。')
    info, lines = match
    route = info['route']
    with path.open('rb') as stream:
        for _ in lines:
            stream.readline()
        if route == 'IGOR':
            body, _, footer = stream.read().rstrip().rpartition(b'\n')
            if footer.strip().upper() != b'END':
                raise ValueError('Igor 直方图缺少 END 结束标记。')
            stream = BytesIO(body)
        try:
            table = np.loadtxt(stream, comments=None, ndmin=2)
        except ValueError as exc:
            raise ValueError('GPPD 数据需为坐标、强度和误差三列数值。') from exc
    if table.shape[1] != 3 or len(table) < 2 or not np.isfinite(table).all():
        raise ValueError('GPPD 数据需为至少两行、三列有限数值。')
    x, y, esd = table.T
    width = np.diff(x)
    if x[0] <= 0 or np.any(width <= 0) or np.any(esd < 0):
        raise ValueError('GPPD 坐标须为严格递增的正数，标准差不能为负。')
    if route == 'GSA':
        if len(x) != int(lines[1].split()[2]) or len(x) < 3:
            raise ValueError('GSA 通道边界不足或行数与 BANK 记录不符。')
        # The final boundary closes the last interval, with no width of its own.
        x, y, esd = x[:-1] + width / 2, y[:-1] / width, esd[:-1] / width
    info.update(bank=2, header='\n'.join(lines), raw_rows=len(table), rows=len(x),
                bin_width_corrected=route == 'GSA')
    return info, x, y, esd


def _constants(difc, difa, zero):
    try:
        values = float(difc), float(difa), float(zero)
    except (TypeError, ValueError) as exc:
        raise ValueError('请提供 Bank 2 的 DIFC、DIFA 和 ZERO。') from exc
    if not np.isfinite(values).all() or values[0] <= 0:
        raise ValueError('Bank 2 标定常数须为有限值，且 DIFC 须为正。')
    return values


def calibration(path):
    """Read INS 2 ICONS in DIFC, DIFA, ZERO order, including packed GSAS records."""
    records = []
    for line in Path(path).read_text(encoding='latin1').splitlines():
        match = re.match(r'^INS\s+2\s*(ICONS|BNKPAR|INAME)(.*)$', line, re.I)
        if not match:
            continue
        key, fields = match[1].upper(), match[2].split()
        if key == 'ICONS':
            records.append(fields[:3])
        elif key == 'INAME' and (not fields or fields[0].upper() != 'GPPD'):
            raise ValueError('PRM 的 Bank 2 仪器名与 GPPD 不符。')
        elif key == 'BNKPAR' and (len(fields) < 2 or float(fields[1]) != 90):
            raise ValueError('PRM 的 Bank 2 与 90° 探测器组不符。')
    if len(records) != 1 or len(records[0]) != 3:
        raise ValueError('PRM 中应有唯一且完整的 INS 2 ICONS 标定记录。')
    return _constants(*records[0])


def relative(x, y, axis, difc, difa, zero, qmin, qmax, fraction=.1, *, rmax=None):
    """Unwindowed relative F* using the mean over [(1-fraction) Qmax, Qmax]."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if (x.ndim != 1 or x.shape != y.shape or len(x) < 2 or
            not np.isfinite(x).all() or not np.isfinite(y).all() or
            x[0] <= 0 or np.any(np.diff(x) <= 0)):
        raise ValueError('请提供等长的有限坐标和强度，坐标须为严格递增的正数。')
    if axis == 'tof':
        difc, difa, zero = _constants(difc, difa, zero)
    elif axis != 'd':
        raise ValueError('GPPD 仅支持 TOF (µs) 或 d (Å)。')
    q = scatterio.to_q(x, axis, difc=difc, difa=difa, zero=zero)[::-1]
    if not np.all(np.diff(q) > 0) or not q[0] <= qmin < qmax <= q[-1]:
        raise ValueError(f'请在实测 Q 范围 {q[0]}–{q[-1]} Å⁻¹ 内选取上下限，不能外推。')
    if rmax is not None:
        scatterio.check_sampling(q,qmin,qmax,rmax)
    if not 0 < fraction < 1 or qmin > (1 - fraction) * qmax:
        raise ValueError('归一比例须介于 0 和 1 之间，所选 Q 范围须覆盖高 Q 归一区间。')
    grid = np.linspace(qmin, qmax, int(np.ceil((qmax - qmin) / .00628)) + 1)
    intensity = np.interp(grid, q, y[::-1])
    norm = intensity[grid >= (1 - fraction) * qmax].mean()
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError('高 Q 端平均强度须为有限正数，无法进行相对归一。')
    return np.column_stack((grid, grid * (intensity / norm - 1)))
