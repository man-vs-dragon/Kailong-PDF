"""Packaging metadata, cross-platform discovery, CLI entry points, and PEP 517 build."""
import base64
from contextlib import redirect_stdout
import csv
import hashlib
from importlib.util import find_spec
import io
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory
import tomllib
import unittest
import zipfile

import _src  # noqa: F401
import kailong_cli
import project as P

ROOT = Path(__file__).resolve().parents[1]


class PackagingTests(unittest.TestCase):
    def test_pyproject_layout(self):
        cfg = tomllib.loads((ROOT / 'pyproject.toml').read_text(encoding='utf-8'))
        self.assertEqual(cfg['build-system']['build-backend'], 'build_backend')
        deps = {re.split(r'[<>=!~;\s]', d, 1)[0] for d in cfg['project']['dependencies']}
        self.assertTrue({'numpy', 'scipy', 'PyCifRW'} <= deps)
        self.assertEqual(cfg['project']['scripts']['kailong'], 'kailong_cli:console_main')
        self.assertEqual(cfg['project']['scripts']['kailong-verify'], 'verify_demo:main')
        self.assertEqual(cfg['project']['gui-scripts']['kailong-gui'], 'kailong:console_main')
        self.assertEqual(cfg['tool']['setuptools']['package-dir'], {'': 'src'})
        expected = sorted(p.stem for p in (ROOT / 'src').glob('*.py'))
        self.assertEqual(sorted(cfg['tool']['setuptools']['py-modules']), expected)

    def test_root_cache_and_gsas_discovery(self):
        self.assertTrue((P.ROOT / 'example' / 'synthetic_Ni.cif').is_file())
        self.assertTrue(P.cache_dir().is_dir())
        with TemporaryDirectory() as td:
            gsas = Path(td) / 'GSAS-II'
            (gsas / 'GSASII').mkdir(parents=True)
            (gsas / 'GSASII' / 'GSASIIElem.py').write_text('# stub\n', encoding='utf-8')
            old_env, old_path = os.environ.get('KAILONG_GSAS'), list(sys.path)
            try:
                os.environ['KAILONG_GSAS'] = td
                P.add_gsas_paths()
                self.assertIn(str(gsas.resolve()), sys.path)
            finally:
                if old_env is None:
                    os.environ.pop('KAILONG_GSAS', None)
                else:
                    os.environ['KAILONG_GSAS'] = old_env
                sys.path[:] = old_path

    def test_cli_schema_commands(self):
        for cmd in ('manual', 'joint'):
            buf = io.StringIO()
            with redirect_stdout(buf):
                code = kailong_cli.main([cmd, 'schema'])
            self.assertEqual(code, 0)
            payload = json.loads(buf.getvalue())
            self.assertTrue(payload['ok'])
            self.assertIn('$schema', payload['schema'])

    @unittest.skipUnless(find_spec('setuptools') and find_spec('wheel'),
                         'setuptools and wheel are required to build distributions')
    def test_wheel_and_sdist_bundle_assets(self):
        sys.path.insert(0, str(ROOT / 'tools'))
        import build_backend
        pre_existing = {p for p in (ROOT / 'build', *ROOT.glob('*.egg-info'), *(ROOT / 'src').glob('*.egg-info')) if p.exists()}
        try:
            with TemporaryDirectory() as td:
                whl = Path(td) / build_backend.build_wheel(td)
                with zipfile.ZipFile(whl) as zf:
                    names = set(zf.namelist())
                    self.assertIn('project.py', names)
                    self.assertIn('kailong_cli.py', names)
                    self.assertIn('_kailong_assets/kailong.ico', names)
                    self.assertIn('_kailong_assets/example/synthetic_Ni.cif', names)
                    self.assertIn('_kailong_assets/docs/manual.schema.json', names)
                    ep = zf.read(next(n for n in names if n.endswith('.dist-info/entry_points.txt'))).decode('utf-8')
                    self.assertIn('kailong = kailong_cli:console_main', ep)
                    self.assertIn('kailong-gui = kailong:console_main', ep)
                    rec_name = next(n for n in names if n.endswith('.dist-info/RECORD'))
                    rec = {row[0]: (row[1], row[2]) for row in csv.reader(io.StringIO(zf.read(rec_name).decode('utf-8'))) if row}
                    html_refs = set()
                    for page in ('manual.html', 'guide.html'):
                        text = (ROOT / 'docs' / page).read_text(encoding='utf-8')
                        for target in re.findall(r'(?:src|href)=["\']([^"\']+)["\']', text):
                            if '://' not in target and not target.startswith('#'):
                                html_refs.add(f'docs/{target.split("#", 1)[0]}')
                    self.assertGreaterEqual(len(html_refs), 20)
                    for rel in ('kailong.ico', 'example/synthetic_Ni.cif', 'docs/manual.schema.json', *sorted(html_refs)):
                        arc = f'_kailong_assets/{rel}'
                        self.assertIn(arc, names)
                        blob = zf.read(arc)
                        digest = 'sha256=' + base64.urlsafe_b64encode(hashlib.sha256(blob).digest()).rstrip(b'=').decode('ascii')
                        self.assertEqual(rec[arc], (digest, str(len(blob))))

                sdist = Path(td) / build_backend.build_sdist(td)
                with tarfile.open(sdist, 'r:gz') as tf:
                    members = {m.name.split('/', 1)[1] for m in tf.getmembers() if '/' in m.name}
                    for rel in ('tools/build_backend.py', 'src/project.py', 'kailong.ico',
                                'example/synthetic_Ni.cif', 'docs/manual.schema.json', *sorted(html_refs)):
                        self.assertIn(rel, members)
        finally:
            if str(ROOT / 'tools') in sys.path:
                sys.path.remove(str(ROOT / 'tools'))
            for p in (ROOT / 'build', *ROOT.glob('*.egg-info'), *(ROOT / 'src').glob('*.egg-info')):
                if p.exists() and p not in pre_existing:
                    shutil.rmtree(p, ignore_errors=True)
