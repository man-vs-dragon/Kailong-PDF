"""Run on the checked-out or extracted distribution without a Git dependency."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import re
import tomllib
import unittest
import zipfile

from tools.build_release import ROOT, bundle, review
import _src  # noqa: F401
from project import VERSION


class ReleaseFiles(unittest.TestCase):
    def test_release_metadata_and_internal_links(self):
        manifest=tomllib.loads((ROOT/'pyproject.toml').read_text(encoding='utf-8'))['tool']['kailong']['release']
        names=set(manifest['required'])|{'pyproject.toml','src/project.py'}
        for pattern in ('*.py','*.md','requirements*.txt','src/*.py','docs/*.md','tests/*.py','tests/ui/*.py','tools/*.py','docs/*.png','.github/workflows/*.yml'):
            names.update(p.relative_to(ROOT).as_posix() for p in ROOT.glob(pattern))
        files={n:(ROOT/n).read_bytes() for n in names}
        self.assertEqual(review(files),'Kailong-PDF-'+VERSION)
        for name in ('Demo','Benchmark'):
            data=json.loads(files['notebooks/'+name+'.ipynb'])
            self.assertEqual(data['nbformat'],4)
            self.assertTrue(any(c['cell_type']=='code' for c in data['cells']))
        for key in ('docs/Kailong-PDF.pdf','docs/Kailong-Manual-zh-CN.pdf'):
            self.assertTrue(files[key].startswith(b'%PDF-'))
        with self.assertRaisesRegex(ValueError,'Broken local link'):
            review({**files,'missing-link.md':b'[manual](missing.md)'})

    def test_quickstart_section_links(self):
        guide = ROOT / 'docs' / 'quickstart.zh-CN.md'
        content = guide.read_text(encoding='utf-8')
        headings = set(re.findall(r'^## (.+)$', content, re.MULTILINE))
        for origin in (ROOT/'README.md', ROOT/'README.en.md', guide):
            text = origin.read_text(encoding='utf-8')
            for name, anchor in re.findall(r'\]\(([^#)\n]*)#([^)\n]+)\)', text):
                if '://' in name:
                    continue
                target = origin.parent / name if name else origin
                if target == guide:
                    self.assertIn(anchor, headings, f'{origin.name} links to a missing guide section')

    def test_archive_command_and_hidden_folder(self):
        with TemporaryDirectory() as td:
            path=Path(td)/'package.zip'
            entries={'.github/workflows/test.yml':b'name: Test\n','kailong.cmd':b'@echo off\nexit /b 0\r\n'}
            digest=bundle(path,'Kailong',entries)
            self.assertEqual(digest.split()[0],hashlib.sha256(path.read_bytes()).hexdigest())
            with zipfile.ZipFile(path) as archive:
                self.assertIn('Kailong/.github/workflows/test.yml',archive.namelist())
                self.assertEqual(archive.read('Kailong/kailong.cmd'),b'@echo off\r\nexit /b 0\r\n')
