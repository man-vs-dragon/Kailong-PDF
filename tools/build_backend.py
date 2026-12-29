"""PEP 517 backend wrapping setuptools to bundle runtime assets in wheels and sdists."""
import base64, csv, hashlib, io, tarfile, tempfile, zipfile
from pathlib import Path
from setuptools.build_meta import (  # noqa: F401
    build_editable, build_sdist as _build_sdist, build_wheel as _build_wheel,
    get_requires_for_build_editable, get_requires_for_build_sdist, get_requires_for_build_wheel,
    prepare_metadata_for_build_editable, prepare_metadata_for_build_wheel,
)

ROOT = Path(__file__).resolve().parents[1]
RUNTIME_ASSETS = (
    'kailong.ico',
    'example/synthetic_Fe.cif', 'example/synthetic_Ni.cif', 'example/synthetic_Ni.fq',
    'example/synthetic_Ni.gr', 'example/synthetic_P2.cif', 'example/synthetic_P2.gr',
    'example/synthetic_mix.gr',
    'docs/manual.schema.json', 'docs/joint.schema.json',
    'docs/manual.html', 'docs/guide.html',
    'docs/Kailong-Manual-zh-CN.pdf', 'docs/Kailong-PDF.pdf',
    'docs/ase40-defects.png', 'docs/atg.png', 'docs/bayes.png', 'docs/box-3d.png',
    'docs/box-settings.png', 'docs/desktop.png', 'docs/fq.png', 'docs/import.png',
    'docs/joint-default.png', 'docs/joint-p2-local.png', 'docs/joint-results.png',
    'docs/local-results.png', 'docs/manual-editor.png', 'docs/manual-mix.png',
    'docs/manual-occupancy.png', 'docs/p2.png', 'docs/pairs-linked.png',
    'docs/pairs-order.png', 'docs/pairs-start.png', 'docs/structure.png',
)
SDIST_EXTRA = ('tools/build_backend.py', 'LICENSE', 'README.md', 'README.en.md', *RUNTIME_ASSETS)


def _sha256_b64(blob: bytes) -> str:
    return 'sha256=' + base64.urlsafe_b64encode(hashlib.sha256(blob).digest()).rstrip(b'=').decode('ascii')


def build_wheel(wheel_directory, config_settings=None, metadata_directory=None):
    wheel_name = _build_wheel(wheel_directory, config_settings, metadata_directory)
    wheel_path = Path(wheel_directory) / wheel_name
    with tempfile.NamedTemporaryFile(dir=wheel_path.parent, suffix='.whl', delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        with zipfile.ZipFile(wheel_path, 'r') as zin:
            record_name = next(n for n in zin.namelist() if n.endswith('.dist-info/RECORD'))
            existing = set(zin.namelist())
            rows = [r for r in csv.reader(io.StringIO(zin.read(record_name).decode('utf-8'))) if r and r[0] != record_name]
            with zipfile.ZipFile(tmp_path, 'w', compression=zipfile.ZIP_DEFLATED) as zout:
                for info in zin.infolist():
                    if info.filename != record_name:
                        zout.writestr(info, zin.read(info.filename))
                for rel in RUNTIME_ASSETS:
                    arcname = f'_kailong_assets/{rel}'
                    if arcname in existing:
                        continue
                    blob = (ROOT / rel).read_bytes()
                    zout.writestr(arcname, blob)
                    rows.append([arcname, _sha256_b64(blob), str(len(blob))])
                rows.append([record_name, '', ''])
                buf = io.StringIO()
                csv.writer(buf, lineterminator='\n').writerows(rows)
                zout.writestr(record_name, buf.getvalue().encode('utf-8'))
        tmp_path.replace(wheel_path)
    finally:
        tmp_path.unlink(missing_ok=True)
    return wheel_name


def build_sdist(sdist_directory, config_settings=None):
    sdist_name = _build_sdist(sdist_directory, config_settings)
    sdist_path = Path(sdist_directory) / sdist_name
    with tempfile.NamedTemporaryFile(dir=sdist_path.parent, suffix='.tar.gz', delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        with tarfile.open(sdist_path, 'r:gz') as tin:
            members = tin.getmembers()
            prefix = members[0].name.split('/', 1)[0] if members else sdist_name.removesuffix('.tar.gz')
            existing = {m.name for m in members}
            with tarfile.open(tmp_path, 'w:gz') as tout:
                for m in members:
                    tout.addfile(m, tin.extractfile(m) if m.isfile() else None)
                for rel in SDIST_EXTRA:
                    src, arcname = ROOT / rel, f'{prefix}/{rel}'
                    if arcname not in existing and src.is_file():
                        tout.add(src, arcname=arcname, recursive=False)
        tmp_path.replace(sdist_path)
    finally:
        tmp_path.unlink(missing_ok=True)
    return sdist_name
