"""Off-screen desktop regression with the synthetic disordered box."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import traceback
from unittest.mock import patch

import wx

from ui_smoke import capture
import box40
from box40_dialog import BoxDialog, BoxResults
import project as P


def check(folder=None):
    errors = []

    def settle():
        loop = wx.GUIEventLoop()
        wx.CallLater(180, loop.Exit)
        loop.Run()
        if errors:
            raise AssertionError(errors)

    def show(d):
        d.SetPosition((-4200, 25))
        d.Show()
        settle()

    def snap(d, name):
        settle()
        if folder:
            capture(d, folder/name)

    def fail(*args):
        errors.append(''.join(traceback.format_exception(*args)))

    g = box40.example()
    with TemporaryDirectory() as tmp, patch.object(sys, 'excepthook', fail):
        app = wx.App(False)
        frame = wx.Frame(None)
        frame.SetPosition((-4200, 25))
        frame.Show()
        try:
            with BoxDialog(frame, g) as d, patch.object(d, 'EndModal') as done:
                show(d)
                assert '216' in d.info.Value, d.info.Value
                assert d.checked() == box40.make(g)
                snap(d, 'box-settings.png')
                d.lower.ChangeValue('1.95')
                d.set_pair()
                assert d.checked()['pair_min'] == {'Ar-Ar': 1.95}
                def fill_random(child):
                    child.FindWindowByName('元素与原子数', child).ChangeValue('Ar 216')
                    child.FindWindowByName('密度', child).ChangeValue('1.79')
                    return wx.ID_OK
                with patch.object(wx.Dialog, 'ShowModal', fill_random):
                    d.random()
                    assert d.model and d.model['generator']['counts'] == {'Ar': 216}, d.info.Value
                d.original()
                d.fields['holdout'].ChangeValue('5 4')
                d.finish()
                assert not done.called and '留出区间' in d.info.Value
                d.fields['holdout'].ChangeValue('')
                d.finish()
                done.assert_called_once_with(wx.ID_OK)
                cfg = d.result
                d.SetSize(d.GetMinSize())
                snap(d, 'box-compact.png')
            root = Path(tmp)/'结果'
            result = box40.run(g, cfg, root)
            assert result['summary']['pdf_rw'] < 6.
            step = dict(data=result, settings=cfg, files=P.pack(root), when=P.stamp())
            g['box_runs'] = [step]
            doc = P.new()
            doc['groups'].append(g)
            path = Path(tmp)/'大胞示例.klproj'
            P.save(doc, path)
            loaded = P.load(path)['groups'][0]
            with BoxDialog(frame, loaded) as d:
                d.previous()
                assert '216' in d.info.Value, d.info.Value
                assert d.checked()['model']['text'] == P.get_artifact(step, 'refined_P1.cif')
            with BoxResults(frame, loaded) as d:
                show(d)
                assert d.step == step
                snap(d, 'box-results.png')
                d.pages.SetSelection(1)
                snap(d, 'box-3d.png')
                d.pair.SetSelection(1)
                d.centre.ChangeValue('16')
                d.cutoff.ChangeValue('4.2')
                d.change_pair()
                assert 'Ar16' in d.notice.Label, d.notice.Label
                snap(d, 'box-neighbours.png')
                d.pages.SetSelection(2)
                snap(d, 'box-trace.png')
                d.pages.SetSelection(3)
                snap(d, 'box-diagnostics.png')
                assert d.table.ItemCount == 1
                with patch.object(wx, 'DirDialog') as dialog:
                    box = dialog.return_value.__enter__.return_value
                    box.ShowModal.return_value = wx.ID_OK
                    box.GetPath.return_value = tmp
                    d.export()
                    assert len(list(Path(tmp).glob('box_*/refined_P1.cif'))) == 1
                with patch.object(d, 'EndModal') as done:
                    d.resume()
                    done.assert_called_once_with(wx.ID_OK)
                    recipe = d.recipe
            with BoxDialog(frame, loaded, recipe) as d:
                assert d.checked() == box40.resume(step)
                assert d.checked()['model']['text'] == P.get_artifact(step, 'refined_P1.cif')
                assert d.checked()['repeat'] == [1, 1, 1]
            settle()
            print('OK  Box settings, model transfer, project reload, G(r), 3D, neighbours, trace and export.')
        finally:
            frame.Destroy()
            app.Yield()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screenshots', type=Path)
    dest = parser.parse_args().screenshots
    if dest:
        dest.mkdir(parents=True, exist_ok=True)
    check(dest)
