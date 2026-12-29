"""Offscreen Windows integration test using the real ASE worker and wx controls."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic
import traceback
from types import SimpleNamespace
from unittest.mock import patch

import wx

from ui_smoke import capture
from ase40_dialog import ASEDialog, KINDS
import project


def check(folder=None):
    app = wx.App(False)
    frame = wx.Frame(None)
    frame.SetPosition((-4700, 30))
    errors = []

    def settle(dialog):
        deadline = monotonic() + 40
        while True:
            loop = wx.GUIEventLoop()
            wx.CallLater(100, loop.Exit)
            loop.Run()
            if errors or monotonic() > deadline:
                raise AssertionError(errors or 'ASE worker timeout')
            if not dialog.job:
                break

    def snap(dialog, name):
        settle(dialog)
        if folder:
            capture(dialog, folder / name)

    def fail(*args):
        errors.append(''.join(traceback.format_exception(*args)))

    g = project.example()
    initial = deepcopy(g)
    with TemporaryDirectory() as tmp, patch.object(sys, 'excepthook', fail):
        root = Path(tmp)
        try:
            with ASEDialog(frame, g) as d:
                d.SetPosition((-4700, 30))
                d.Show()
                settle(d)
                assert d.result and d.table.ItemCount == 4, d.note.Value
                for spin in d.copies:
                    spin.SetValue(2)
                d.changed()
                assert d.result is None and not d.accept.Enabled
                d.start()
                settle(d)
                snap(d, 'ase40-supercell.png')
                assert d.result['counts'] == {'Ni': 32.0}, d.note.Value
                x, y, _, num = d.layer.hit[-1]
                evt = SimpleNamespace(x=x, y=y, button=1)
                d.pressed(evt)
                d.released(evt)
                settle(d)
                assert d.inputs['ids'].Value == str(num + 1)
                d.kind.SetSelection(list(KINDS).index('substitute'))
                d.fields_changed()
                d.inputs['symbol'].ChangeValue('Co')
                d.add()
                settle(d)
                assert d.result['counts'] == {'Ni': 31.0, 'Co': 1.0}, d.note.Value
                d.kind.SetSelection(0)
                d.fields_changed()
                d.inputs['ids'].ChangeValue(str(2 if num == 0 else 1))
                d.add()
                settle(d)
                assert d.table.ItemCount == 31 and len(d.result['removed']) == 1
                snap(d, 'ase40-defects.png')
                with patch.object(wx, 'FileDialog') as dialog:
                    file = dialog.return_value.__enter__.return_value
                    file.ShowModal.return_value = wx.ID_OK
                    for recipe in (False, True):
                        out = root / ('模型.json' if recipe else '模型.cif')
                        file.GetPath.return_value = str(out)
                        d.save(recipe)
                        if recipe:
                            assert json.loads(out.read_text(encoding='utf-8')) == d.result['spec']
                        else:
                            assert out.read_text(encoding='utf-8') == d.result['cif']
                d.revert()
                settle(d)
                assert d.table.ItemCount == 32 and d.result['counts']['Co'] == 1
                d.load_file(root / '模型.json')
                settle(d)
                assert d.table.ItemCount == 31, d.note.Value
                with patch.object(d, 'EndModal') as done:
                    d.confirm()
                    done.assert_called_once_with(wx.ID_OK)
                assert project.ase_group(g, d.result)['ase_spec'] == d.result['spec']
                assert g == initial
            with ASEDialog(frame, None) as d:
                d.SetPosition((-4700, 30))
                d.Show()
                settle(d)
                assert not d.accept.Enabled
                xyz = root / '非晶.xyz'
                xyz.write_text('2\namorphous\nD 2 0 3\nO 1 2 3\n', encoding='utf-8')
                d.load_file(xyz)
                settle(d)
                assert d.result is None and '盒长' in d.note.Value
                d.box.SetValue('10 10 10')
                d.start()
                settle(d)
                assert d.result['counts'] == {'D': 1.0, 'O': 1.0}, d.note.Value
                snap(d, 'ase40-xyz.png')
                source = root / '结构.cif'
                source.write_text(g['cif'] + '\n' + project.p2_example()['cif'], encoding='utf-8')
                with patch.object(wx, 'SingleChoiceDialog') as chooser:
                    sel = chooser.return_value.__enter__.return_value
                    sel.ShowModal.return_value = wx.ID_CANCEL
                    d.load_file(source)
                    assert d.result['counts']['D'] == 1.
                    sel.ShowModal.return_value = wx.ID_OK
                    sel.GetStringSelection.return_value = 'synthetic_P2'
                    d.load_file(source)
                settle(d)
                assert d.result['counts']['Mg'] == .5, d.note.Value
                snap(d, 'ase40-occupancy.png')
        finally:
            frame.Destroy()
    print('ASE 4.0 desktop checks passed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--screenshots', type=Path)
    args = parser.parse_args()
    from ase_bridge import detect
    if not detect():
        print('ASE desktop checks skipped. Set KAILONG_ASE to enable them.')
        sys.exit(0)
    if args.screenshots:
        args.screenshots.mkdir(parents=True, exist_ok=True)
    check(args.screenshots)
