"""Offscreen Windows exercise for parameter editing. Use the GSAS-II interpreter."""
import argparse
from copy import deepcopy
from pathlib import Path
import sys
import traceback
from unittest.mock import patch

import wx

from ui_smoke import capture
from manual_dialog import ManualDialog, TieDialog, intervals
import project as P


def check(folder=None):
    errors=[]
    def settle():
        loop=wx.GUIEventLoop()
        wx.CallLater(125,loop.Exit)
        loop.Run()
        if errors:
            raise AssertionError(errors)
    def snap(window,name):
        settle()
        if folder:
            capture(window,folder/name)
    def edit(d,key,col,value):
        t=d.grid
        row=d.keys.index(key)
        t.SetGridCursor(row,col)
        t.SetFocus()
        t.EnableCellEditControl()
        settle()
        ctrl=wx.Window.FindFocus()
        assert isinstance(ctrl,wx.TextCtrl),ctrl
        ctrl.SetValue(value)
        d.flush()
        settle()
    def show(w):
        w.SetPosition((-4700,40))
        w.Show()
        settle()
    def fail(*info):
        errors.append(''.join(traceback.format_exception(*info)))

    app=wx.App(False)
    frame=wx.Frame(None)
    frame.SetPosition((-4800,40))
    group=P.p2_example()
    original=deepcopy(group)
    with patch.object(sys,'excepthook',fail), patch.object(wx,'MessageBox',return_value=wx.YES):
        try:
            with ManualDialog(frame,group) as d:
                show(d)
                assert d.pid=='p1' and len(d.keys)==9
                assert d.grid.IsReadOnly(d.keys.index('p1.b'),3)
                snap(d,'manual-editor.png')
                edit(d,'p1.a',3,'2.922')
                assert d.checked()['params']['p1.b']['value']==2.922
                edit(d,'p1.a',4,'2.90')
                edit(d,'p1.a',5,'2.95')
                d.toggle(d.keys.index('p1.c'))
                assert not d.cfg['params']['p1.c']['free']
                d.select(1)
                d.search.SetValue('O1')
                settle()
                assert d.keys==['p1.O1.x','p1.O1.y','p1.O1.z']
                d.batch(True)
                assert [k for k in d.keys if d.cfg['params'][k]['free']]==['p1.O1.z']
                edit(d,'p1.O1.z',3,'1/10')
                assert d.checked()['params']['p1.O1.z']['value']==.1
                d.select(2)
                d.toggle(d.keys.index('p1.Mn1.occ'))
                edit(d,'p1.Mn1.occ',3,'0.78')
                tgt='p1.Mg1.occ'
                assert abs(d.cfg['params'][tgt]['value']-.22)<1e-9
                d.grid.SetGridCursor(d.keys.index(tgt),7)
                snap(d,'manual-occupancy.png')
                with TieDialog(d,tgt) as pair:
                    show(pair)
                    pair.preset(-1,1)
                    assert pair.source.GetStringSelection()=='p1.Mn1.occ'
                    snap(pair,'manual-ties.png')
                    with patch.object(pair,'EndModal') as close:
                        pair.confirm()
                        close.assert_called_once_with(wx.ID_OK)
                d.select(3)
                d.batch(True)
                edit(d,'p1.O1.uiso',3,'-0.02')
                with patch.object(d,'EndModal') as end:
                    d.finish('preview')
                    assert not end.called and 'p1.O1.uiso' in d.status.Label
                edit(d,'p1.O1.uiso',3,'bad')
                assert ('p1.O1.uiso',3) in d.bad
                edit(d,'p1.O1.uiso',3,'0.012')
                d.batch(False)
                assert not d.bad
                d.budget.ChangeValue('100')
                d.calls.ChangeValue('88')
                d.loss.SetSelection(1)
                d.exclude.ChangeValue('4.4-5.5, 9.2–11.8')
                d.batch(True)
                d.undo()
                cfg=d.checked()
                assert cfg['exclude']==[[4.4,5.5],[9.2,11.8]]
                assert cfg['loss']=='soft_l1' and cfg['capacity']==100. and cfg['max_nfev']==88
                d.append_phase(P.example()['cif'],'Ni 对照')
                assert d.pid=='p2'
                d.set_tie('p2.sigma',dict(source='p1.sigma',factor=1.,offset=0.))
                try:
                    d.set_tie('p1.sigma',dict(source='p2.sigma',factor=1.,offset=0.))
                except ValueError as exc:
                    assert '循环' in str(exc)
                else:
                    raise AssertionError('Expected a cyclic constraint error')
                d.remove()
                assert len(d.cfg['phases'])==1
                d.undo()
                assert len(d.cfg['phases'])==2
                d.import_cfg(cfg)
                with patch.object(d,'EndModal') as end:
                    for action in ('apply','preview','refine'):
                        d.finish(action)
                        assert d.action==action and d.result==cfg
                    assert end.call_count==3
                    d.basic()
                    assert d.result is None and d.action=='apply'
            assert group==original
            assert intervals('')==[]
            assert intervals('1e-3-2.2;6—7')==[[.001,2.2],[6.,7.]]
            group['settings']['manual']=cfg
            values={k:p['value'] for k,p in cfg['params'].items()}
            values['p1.a']=values['p1.b']=2.93
            P.append(group,dict(settings=deepcopy(group['settings']),
                                data=dict(series=[dict(manual=dict(values=values))])))
            with ManualDialog(frame,group) as d:
                show(d)
                assert d.adopt_button.IsEnabled()
                d.adopt()
                assert d.checked()['params']['p1.a']['value']==2.93
                assert group['settings']['manual']['params']['p1.a']['value']==2.922
                d.SetSize(d.GetMinSize())
                settle()
                snap(d,'manual-compact.png')
            settle()
            print('OK: editor, bounds, locking, filters, ties, phases, undo, validation, actions and previous results.')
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
