"""Call ASE from kailong without importing ASE or its NumPy into GSAS-II."""
import json
import os
from pathlib import Path
import subprocess


def detect():
    """Find a configured interpreter without starting a process on UI startup."""
    override = os.environ.get('KAILONG_ASE', '').strip().strip('"')
    if override:
        return override if Path(override).is_file() else ''
    import sys
    from importlib.util import find_spec
    if find_spec('ase') is not None:
        return sys.executable
    return ''


def p2_batch(cif, changes, python=None):
    """Rebuild a validated P2 model for each absolute (a, c, z), in input order."""
    if not isinstance(cif, str) or not cif.strip():
        raise ValueError('请提供 P2 晶胞的源 CIF 文本。')
    if not isinstance(changes, list) or not 1 <= len(changes) <= 128:
        raise ValueError('一次批量微调需要 1–128 个候选晶胞。')
    if any(not isinstance(p, dict) or set(p) != {'a', 'c', 'z'} for p in changes):
        raise ValueError('各候选需且仅需给出 a、c、z 的绝对值。')
    batch = _request(dict(mode='p2_batch', cif=cif, changes=changes), python)
    for item in batch['models']:
        item['warnings'].extend(batch['warnings'])
    return batch['models']


def build(spec, python=None):
    """Return CIF text, occupied site count, composition and build metadata.

    File mode accepts a path or embedded CIF text in spec['cif']. An embedded
    model is identified as current.cif in the returned metadata.
    """
    return _request(spec, python)


def _request(spec, python):
    exe = str(python or detect()).strip().strip('"')
    if not exe or not Path(exe).is_file():
        raise ValueError('找不到 ASE 解释器，请选择安装了 ASE 的 python.exe 或设置 KAILONG_ASE。')
    worker = Path(__file__).resolve().with_name('ase_worker.py')
    if not worker.is_file():
        raise ValueError('程序目录缺少 ase_worker.py。')
    env = os.environ.copy()
    for key in ('PYTHONHOME', 'PYTHONPATH', 'VIRTUAL_ENV'):
        env.pop(key, None)
    env['PATH'] = str(Path(exe).resolve().parent) + os.pathsep + env.get('PATH', '')
    try:
        proc = subprocess.run(
            [exe, '-I', '-B', '-X', 'utf8', str(worker)],
            input=json.dumps(spec, ensure_ascii=False, allow_nan=False, default=os.fspath),
            capture_output=True, encoding='utf-8', errors='replace', env=env,
            creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0), timeout=90,
        )
    except subprocess.TimeoutExpired as exc:
        raise ValueError('ASE 建模超时，请检查结构文件和扩胞倍数。') from exc
    except OSError as exc:
        raise ValueError(f'无法启动 ASE 解释器，{exc}') from exc
    except (TypeError, ValueError) as exc:
        raise ValueError('建模参数需要有效的有限数值和文件路径。') from exc
    if proc.returncode:
        detail = proc.stderr.strip().splitlines()[-1:] or [f'退出码 {proc.returncode}']
        raise ValueError(f'ASE 建模失败，{detail[0]}')
    try:
        result = json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        raise ValueError('无法读取 ASE 结果，请检查所选解释器。') from exc
    if 'error' in result:
        raise ValueError(result['error'])
    return result
