"""Exercise the local pair editor and the nested native dialog on Windows."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import traceback
from types import SimpleNamespace
from unittest.mock import patch

import wx

from ui_smoke import capture
import joint35
from joint_dialog import JointDialog
import pairs40
from pairs40_dialog import OrderDialog, PairsDialog
import project as P


def check(folder=None):
    app=wx.GetApp() or wx.App(False)
    frame=wx.Frame(None)
    frame.SetPosition((-4900,30))
    errors=[]

    def settle(d,name=None):
        loop=wx.GUIEventLoop()
        wx.CallLater(180,loop.Exit)
        loop.Run()
        if errors:
            raise AssertionError(errors)
        if folder and name:
            capture(d,folder/(name+'.png'))

    def show(d,name=None):
        d.SetPosition((-4500,30))
        d.Show()
        settle(d,name)

    def fail(*info):
        errors.append(''.join(traceback.format_exception(*info)))

    def phases():
        g=P.mix_example()
        cfg=joint35.make(g)
        with PairsDialog(frame,g,cfg) as d:
            show(d)
            assert {r['phase'] for r in d.visible}=={'p1','p2'}
            d.phase.SetSelection(2)
            d.change_phase()
            assert set(r['ea'] for r in d.visible)=={'Fe'}
            d.first.SetValue(True)
            d.filter_rows()
            assert len(d.visible)==1 and d.visible[0]['coord_a']==8
            d.first.SetValue(False)
            d.high.SetValue('6')
            d.scan()
            assert any(r['d']>5 for r in d.visible)
            event=wx.ListEvent(wx.EVT_LIST_COL_CLICK.typeId,d.candidates.Id)
            event.SetColumn(2)
            d.candidates.ProcessWindowEvent(event)
            assert d.visible[0]['d']>d.visible[-1]['d']
            d.pick_plot(SimpleNamespace(inaxes=d.axes,button=1,xdata=2.86))
            i=d.candidates.GetFirstSelected()
            assert abs(d.visible[i]['d']-2.855)<.01
            d.add()
            assert d.rules[0]['phase']=='p2'
            d.available.SetValue(True)
            d.filter_rows()
            assert not any(2.8<r['d']<2.9 for r in d.visible)
            d.low.SetValue('6')
            d.scan()
            assert '搜索距离' in d.info.Value
            d.reset()
            d.check()
            assert '检查通过' in d.info.Value
            settle(d,'pairs-phases')
        assert not cfg['pairs']

    def bounds():
        g=P.joint_example()
        cfg=joint35.make(g)
        with PairsDialog(frame,g,cfg) as d:
            show(d)
            d.candidates.Select(1)
            d.add()
            assert len(d.rules)==2 and d.current==0
            d.add()
            assert len(d.rules)==2
            hi=d.rules[1]['hi']
            d.hi.SetValue(str(hi))
            assert '重复' in d.matched.Label and not d.check()
            d.model.Select(1)
            assert d.current==0
            settle(d,'pairs-conflict')
            d.restore_current()
            d.model.Select(1)
            assert d.current==1
            d.delete()
            d.hi.SetValue(str(hi))
            assert d.check() and '2 壳' in d.matched.Label
            d.hi.SetValue(str(d.rules[0]['center']['value']))
            assert not d.check() and '未匹配' in d.info.Value
            d.restore_current()
            d.fields['center']['min'].SetValue('100')
            with patch.object(d,'EndModal') as done:
                d.finish()
                assert not done.called and '下限' in d.info.Value
            d.delete()
            assert not d.rules and not d.remove.IsEnabled() and d.check()

    def neutron(d):
        show(d,'pairs-start')
        for ctrl,value in zip(d.filters,('O','Mn','O1','Mn1')):
            assert ctrl.SetStringSelection(value)
        d.first.SetValue(True)
        d.filter_rows()
        assert len(d.visible)==1 and d.visible[0]['coord_a']==6
        assert '另有' in d.near.Label
        d.reset()
        for i in (1,2):
            d.candidates.Select(i)
        d.add()
        assert len(d.rules)==3 and d.rules[0]['a']=='Na1'
        d.exclude.SetValue(True)
        d.exclusion()
        assert not d.fields['width']['free'].Value and not d.fields['width']['value'].IsEnabled()
        d.model.Select(1)
        assert d.rules[0]['exclude']
        assert all(not d.rules[0][k]['free'] and not d.rules[0][k]['link'] for k in ('center','width'))
        d.fields['center']['value'].SetValue('2.05')
        d.fields['width']['value'].SetValue('0.077')
        d.fields['width']['link'].SetValue('O_1')
        d.model.Select(2)
        assert d.current==2 and d.rules[1]['center']['value']==2.05
        link=d.fields['width']['link']
        link.SetValue('错误组名')
        assert not d.check() and '组名' in d.info.Value
        assert link.SetStringSelection('O_1')
        d.join_group('width')
        assert float(d.fields['width']['value'].Value)==.077
        d.fields['width']['value'].SetValue('.071')
        d.fields['width']['min'].SetValue('.025')
        d.fields['width']['max'].SetValue('.17')
        d.fields['center']['value'].SetValue('1.926')
        d.fields['center']['free'].SetValue(False)
        assert d.check(),d.info.Value
        assert d.rules[1]['width']==d.rules[2]['width']==dict(value=.071,min=.025,max=.17,free=True,link='O_1')
        assert d.rules[2]['center']['value']==1.926 and not d.rules[2]['center']['free']
        d.fields['width']['link'].SetValue('')
        d.fields['width']['free'].SetValue(False)
        assert d.check() and d.rules[1]['width']['free']
        d.fields['width']['link'].SetValue('O_1')
        assert d.check() and d.rules[1]['width']==d.rules[2]['width']
        settle(d,'pairs-linked')
        d.SetSize(d.GetMinSize())
        settle(d,'pairs-compact')
        with patch.object(d,'EndModal') as done:
            d.finish()
            done.assert_called_once_with(wx.ID_OK)
        return wx.ID_OK

    def roundtrip(tmp):
        g=P.p2_example()
        cfg=joint35.make(g)
        initial=deepcopy((g,cfg))
        with JointDialog(frame,g,cfg) as d:
            show(d)
            with patch.object(PairsDialog,'ShowModal',new=neutron):
                d.edit_pairs()
            assert not d.p2_local.IsEnabled() and d.pair_button.on
            with patch.object(OrderDialog,'ShowModal',new=order):
                d.edit_order()
            assert d.order_button.on
            saved,audit=d.checked()
            assert len(saved['pairs'])==3 and len(audit['shells'])==3
            assert saved['order'][0]['alpha']==dict(value=-.1,free=True,min=-.2,max=.5)
            assert 'order1.alpha' in audit['free']
            assert {k for k in audit['free'] if k.startswith('pair')}=={'pair2.center','pair2.width'}
            path=tmp/'局域配位.json'
            with patch.object(wx,'FileDialog') as file:
                picker=file.return_value.__enter__.return_value
                picker.ShowModal.return_value=wx.ID_OK
                picker.GetPath.return_value=str(path)
                d.save_file()
                assert P.read_json(path)==saved
                d.load_config(cfg)
                assert d.p2_local.IsEnabled() and not d.order_button.on
                d.load_file()
                assert d.checked()[0]==saved and d.order_button.on
            with PairsDialog(d,g,saved) as child:
                show(child)
                child.model.Select(2)
                assert child.check() and child.rules==saved['pairs']
                assert child.fields['width']['link'].Value=='O_1'
            with patch.object(PairsDialog,'ShowModal',return_value=wx.ID_CANCEL):
                d.edit_pairs()
            assert d.checked()[0]==saved
            settle(d,'joint-pairs')
            custom=deepcopy(saved)
            custom['order'][0].update(lo=2.89,hi=3.0)
            path.write_text(json.dumps(custom,ensure_ascii=False),encoding='utf-8')
            d.load_config(P.read_json(path))
            assert d.checked()[0]==custom
            with OrderDialog(d,g,d.cfg,pairs40.order_options(g,d.cfg)) as child:
                show(child)
                with patch.object(child,'EndModal') as done:
                    child.finish()
                    assert child.result==custom['order']
                    row=child.rows[0]
                    row.enabled.SetValue(False)
                    row.update()
                    child.finish()
                    assert done.call_count==2 and not child.result
        assert initial==(g,cfg)

    def order(d):
        show(d)
        assert len(d.rows)==1
        r=d.rows[0]
        assert not r.enabled.Value and not r.fields['value'].IsEnabled()
        r.enabled.SetValue(True)
        r.update()
        assert r.checked()['alpha']['min']==-1/3
        with patch.object(d,'EndModal') as done:
            r.fields['min'].SetValue('-.5')
            d.finish()
            assert not done.called and '上下限' in d.info.Label
            r.restore()
            r.fields['value'].SetValue('-.1')
            assert '27.50%' in r.note.Label
            r.free.SetValue(False)
            assert not r.checked()['alpha']['free']
            r.free.SetValue(True)
            r.fields['min'].SetValue('-.2')
            r.fields['max'].SetValue('.5')
            r.update()
            d.finish()
            done.assert_called_once_with(wx.ID_OK)
            settle(d,'pairs-order')
        return wx.ID_OK

    def modal():
        g=P.example()
        cfg=joint35.make(g)
        with JointDialog(frame,g,cfg) as d:
            d.SetPosition((-4800,20))
            d.edit_order()
            assert '没有可用的混占子晶格' in d.info.Value
            d.rows['delta1'][2]['value'].SetValue('.25')

            def apply_pair():
                child=next(c for c in d.GetChildren() if isinstance(c,PairsDialog))
                try:
                    assert child.IsModal()
                    child.add()
                    assert child.rules[0]['width']['value']<pairs40.catalog(g,cfg)[0]['sigma']
                    child.finish()
                finally:
                    if child.result is None:
                        child.EndModal(wx.ID_CANCEL)

            def launch():
                wx.CallAfter(apply_pair)
                d.edit_pairs()
                d.finish('preview')
                if d.result is None:
                    d.EndModal(wx.ID_CANCEL)

            wx.CallAfter(launch)
            assert d.ShowModal()==wx.ID_OK,(d.info.Value,errors)
            assert d.action=='preview' and len(d.result['pairs'])==1
            settle(d)

    with patch.object(sys,'excepthook',fail), TemporaryDirectory() as tmp:
        try:
            phases()
            bounds()
            roundtrip(Path(tmp))
            modal()
            print('OK: pair catalog, plot, shell conflicts, exclusions, links, bounds, short-range order, JSON and nested dialogs.')
        finally:
            frame.Destroy()
            app.Yield()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screenshots',type=Path)
    dest=parser.parse_args().screenshots
    if dest:
        dest.mkdir(parents=True,exist_ok=True)
    check(dest)
