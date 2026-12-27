"""Select one CIF structure, normalizing equivalent tags without expanding the ASU."""
from hashlib import sha256
from io import StringIO
from pathlib import Path
import re

import numpy as np
from scipy.spatial import cKDTree

CELL = tuple('_cell_' + key for key in
             ('length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'))
FRAC = tuple('_atom_site_fract_' + key for key in 'xyz')
CART = tuple('_atom_site_cartn_' + key for key in 'xyz')
SYMBOL = '_atom_site_type_symbol'
LABEL = '_atom_site_label'
HM = '_space_group_name_h-m_alt'
OPS = '_space_group_symop_operation_xyz'
NUMBER = '_space_group_it_number'
MISSING = (None, '', '?', '.')
ALIASES = {
    '_space_group_name_h-m': HM, '_space_group_name_h-m_full': HM,
    '_symmetry_space_group_name_h-m': HM, '_symmetry_space_group_name_h-m_alt': HM,
    '_symmetry_space_group_name_hall': '_space_group_name_hall',
    '_symmetry_equiv_pos_as_xyz': OPS, '_space_group_symop_operation_xyz_': OPS,
    '_symmetry_int_tables_number': NUMBER, '_space_group_int_tables_number': NUMBER,
    '_atom_site_site_symmetry_multiplicity': '_atom_site_symmetry_multiplicity',
    '_atom_site_multiplicity': '_atom_site_symmetry_multiplicity',
    '_atom_site_label_atom_id': LABEL, '_atom_site_auth_atom_id': LABEL,
    '_atom_site_u_iso': '_atom_site_u_iso_or_equiv',
    '_atom_site_b_iso': '_atom_site_b_iso_or_equiv',
}
ELEMENTS = set(('H D T He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe '
                'Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb '
                'Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir '
                'Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No '
                'Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split())


def decode(path):
    data = Path(path).read_bytes()
    for enc in ('utf-8-sig', 'gb18030', 'latin-1'):
        try:
            return data.decode(enc).replace('\r\n', '\n').replace('\r', '\n')
        except UnicodeDecodeError:
            continue


def _tag(key):
    k = key.lower().replace('.', '_').replace('_transf_', '_tran_')
    k = re.sub(r'\[([123])\]', r'_\1', k)
    k = re.sub(r'_([123])_([123])$', r'_\1\2', k)
    return ALIASES.get(k, k)


def _column(block, tag, values, reference):
    if block.FindLoop(reference) < 0:
        block[tag] = values[0]
    else:
        block[tag] = values
        block.AddLoopName(reference, tag)


def _symmetry(b):
    import userfit as U
    op_tag = OPS if OPS in b else '_symmetry_equiv_pos_as_xyz'
    name_tag = HM if HM in b else '_symmetry_space_group_name_h-m'
    if b.get(op_tag) not in MISSING:
        ops = [s.replace('−', '-').replace(' ', '').lower() for s in U._list(b[op_tag])]
        matrices = [U._ops(op) for op in ops]
        if not any(np.array_equal(r, np.eye(3)) and np.allclose(t, np.rint(t))
                   for r, t in matrices):
            raise ValueError('CIF 对称操作缺少恒等变换 x,y,z。')
        if ops != U._list(b[op_tag]):
            _column(b, op_tag, ops, op_tag)
            return True
        return False
    name = b.get(name_tag)
    if name in MISSING:
        hall = b.get('_space_group_name_hall')
        if hall not in MISSING:
            name = next((v[1] for v in U.SP.spgHall.values()
                         if ' '.join(hall.split()) == ' '.join(v[0].split())), None)
            if not name:
                raise ValueError('无法识别 Hall 设置，请提供完整的对称操作。')
        elif b.get(NUMBER) not in MISSING:
            number = U._num(b[NUMBER])
            if not number.is_integer() or not 1 <= number <= 230:
                raise ValueError('空间群编号应为 1–230 的整数。')
            name = U.SP.spgbyNum[int(number)]
            setting = b.get('_space_group_it_coordinate_system_code')
            if setting not in MISSING:
                if setting.upper() in ('H', 'R') and name.startswith('R'):
                    name += ' ' + setting.upper()
                else:
                    raise ValueError('仅空间群编号不足以确认该坐标设置，请补充对称操作。')
        else:
            raise ValueError('CIF 缺少空间群或对称操作，请明确给出设置或完整 P1 晶胞。')
    name = re.sub(r'(?<=\d)_(?=\d)', '', name.replace('−', '-')).strip()
    standard = U.SP.StandardizeSpcName(name) or name
    if U.SP.SpcGroup(standard)[0]:
        raise ValueError('无法识别空间群 ' + name + '，请提供完整对称操作。')
    if b.get(name_tag) != name:
        b[name_tag if name_tag in b else HM] = name
        return True
    return False


def _cartesian(b, cell):
    """CIF fractional transform, inverse Cartesian transform, or standard a/ab basis."""
    import userfit as U
    for key in ('fract', 'cartn'):
        prefix = '_atom_sites_' + key + '_tran_'
        if not any(k.startswith(prefix) for k in b.keys()):
            continue
        try:
            m = np.array([[U._num(b[f'{prefix}matrix_{i}{j}']) for j in (1, 2, 3)]
                          for i in (1, 2, 3)])
            t = np.array([U._num(b.get(f'{prefix}vector_{i}', 0)) for i in (1, 2, 3)])
            if not np.isfinite(m).all() or not np.isfinite(t).all() or np.linalg.matrix_rank(m) != 3:
                raise ValueError
        except (ValueError, KeyError) as exc:
            raise ValueError('CIF 的笛卡尔坐标变换不完整或无效。') from exc
        if key == 'cartn':
            m = np.linalg.inv(m)
            t = -m @ t
        break
    else:
        m = U.LAT.cell2AB(cell)[1]
        t = np.zeros(3)
    xyz = np.array([[U._num(x) for x in U._list(b[k])] for k in CART])
    for key, values in zip(FRAC, m @ xyz + t[:, None]):
        _column(b, key, [f'{x:.15g}' for x in values], CART[0])


def _prepare(b):
    import userfit as U
    changed = False
    for key in (OPS, HM, '_symmetry_equiv_pos_as_xyz', '_symmetry_space_group_name_h-m'):
        if key in b and b[key] in MISSING:
            del b[key]
            changed = True
    # Keep conventional coreCIF aliases as-is when existing readers support them.
    for key in b.keys():
        if key in ('_symmetry_space_group_name_h-m', '_symmetry_equiv_pos_as_xyz'):
            continue
        canonical = _tag(key)
        if (key != canonical and canonical not in b and
                canonical.startswith(('_cell_', '_space_group_', '_atom_site_', '_atom_sites_'))):
            b.ChangeTagName(key, canonical)
            changed = True
    cell = [U._num(b[k]) for k in CELL]
    from crystal_edit import _check_cell
    _check_cell(cell)
    changed = _symmetry(b) or changed
    if all(k in b for k in CART) and all(
            k not in b or all(v in MISSING for v in U._list(b[k])) for k in FRAC):
        _cartesian(b, cell)
        changed = True
    elif not all(k in b for k in FRAC):
        if any(k in b for k in FRAC):
            raise ValueError('分数坐标列不完整。')
        raise ValueError('笛卡尔坐标列不完整。')
    n = len(U._list(b[FRAC[0]]))
    for k in FRAC + (SYMBOL, LABEL, '_atom_site_occupancy', '_atom_site_symmetry_multiplicity'):
        if k in b and len(U._list(b[k])) != n:
            raise ValueError('CIF 原子表列长不一致。')
    for k in FRAC:
        if not all(np.isfinite(U._num(x)) for x in U._list(b[k])):
            raise ValueError('CIF 原子坐标无效。')
    if '_atom_site_occupancy' in b:
        occ = U._list(b['_atom_site_occupancy'])
        if any(v in MISSING for v in occ):
            raise ValueError('CIF 含未知占位率，先明确占位再导入。')
        if not all(0 <= U._num(v) <= 1 for v in occ):
            raise ValueError('CIF 占位率超出 [0,1]。')
    labels = U._list(b.get(LABEL, [None]*n))
    symbols = U._list(b.get(SYMBOL, [None]*n))
    values = []
    for i, (label, symbol) in enumerate(zip(labels, symbols), 1):
        if symbol in MISSING:
            match = re.match(r'([a-zA-Z]{1,2})(?![a-zA-Z])', (label or '').strip())
            symbol = match[1].title() if match else ''
        symbol = {'2H': 'D', '3H': 'T', '[2H]': 'D', '[3H]': 'T'}.get(symbol, symbol)
        match = re.fullmatch(r'([a-zA-Z]{1,2})(?:[+-]?\d*(?:\.\d+)?[+-]?)', symbol.strip())
        if not match or match[1].title() not in ELEMENTS:
            raise ValueError(f'第 {i} 行 {label or ""} 不能确定元素，请填写明确的 _atom_site_type_symbol。')
        values.append(symbol)
    if values != symbols:
        _column(b, SYMBOL, values, FRAC[0])
        changed = True
    return changed


def _select(text, parent=None, block=None, as_block=False):
    import userfit as U
    text = text.lstrip('\ufeff')
    try:
        src = U.CifFile.ReadCif(StringIO(text))
    except Exception as exc:
        raise ValueError(f'CIF 语法错误，请检查数据块和 loop_ 列。{exc}') from exc
    entries, errors = {}, {}
    for key in src.block_input_order:
        b = src[key]
        tags = {_tag(k) for k in b.keys()}
        if not tags.intersection(FRAC + CART):
            continue
        name = src.child_table[key].block_id
        try:
            changed = _prepare(b)
            # Public discovery must not count zero-occupancy or overlapping blocks.
            # Direct consumers already expand the selected single block themselves.
            if not as_block or len(src.block_input_order) > 1:
                U._expand_block(b, None)
            entries[name] = b, changed
        except (KeyError, ValueError, TypeError, ZeroDivisionError) as exc:
            errors[name] = str(exc)
    if block is _NAMES:
        return list(entries)
    if block is not None:
        wanted = str(block).casefold()
        name = next((n for n in (*entries, *errors) if n.casefold() == wanted), None)
        if name is None:
            raise ValueError(f'未找到结构块 {block}。可选结构块为 ' + '、'.join(entries))
        if name in errors:
            raise ValueError(f'结构块 {name} 无法读取。' + errors[name])
    elif len(entries) == 1:
        name = next(iter(entries))
    elif not entries:
        raise ValueError('\n'.join(f'{n}  {err}' for n, err in errors.items()) or
                         '未找到含完整分数坐标或笛卡尔坐标的晶体结构块。')
    elif parent is None:
        raise ValueError('CIF 包含多个结构，请指定 block。可选结构块为 ' + '、'.join(entries))
    else:
        import wx
        with wx.SingleChoiceDialog(parent, '请选择本次使用的晶体结构', 'CIF 结构块',
                                   list(entries)) as d:
            if d.ShowModal() != wx.ID_OK:
                return None
            name = d.GetStringSelection()
    b, changed = entries[name]
    if as_block:
        return b
    if not changed and len(entries) == 1 and not errors:
        return text
    # Preserve unrelated bibliographic blocks and fields, exclude other structures.
    digest = sha256(text.encode('utf-8')).hexdigest()
    parts = [f'# Kailong CIF block {name}  source text SHA256 {digest}']
    for key in src.block_input_order:
        label = src.child_table[key].block_id
        if label == name or label not in entries and label not in errors:
            parts.append(f'data_{label}\n{src[key]}')
    return '\n'.join(parts) + '\n'


_NAMES = object()


def blocks(path):
    """Valid structural block IDs in their original spelling and file order."""
    return _select(decode(path), block=_NAMES)


def read(path, parent=None, block=None):
    """Get a single usable CIF. Only an explicit GUI cancellation returns None."""
    return _select(decode(path), parent, block)


def normalize(text, block=None):
    return _select(text, block=block)


def parse(text, block=None):
    return _select(text, block=block, as_block=True)


def check_occupancies(sites, tol=2.e-5):
    """Check co-located occupants periodically, including opposite cell faces."""
    xyz = np.asarray([p for p, _, _ in sites]) % 1
    xyz[xyz >= 1] = 0
    pairs = cKDTree(xyz, boxsize=1.).query_pairs(tol, p=np.inf, output_type='ndarray')
    if len(pairs):
        occ = np.array([w for _, _, w in sites])
        total = occ.copy()
        for i, j in (pairs.T, pairs.T[::-1]):
            np.add.at(total, i, occ[j])
        if max(total) > 1.0001:
            raise ValueError('CIF 同位原子总占位超过 1，检查对称操作和重复原子。')
