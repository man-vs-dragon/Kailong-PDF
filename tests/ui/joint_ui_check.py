"""Exercise the joint refinement editor offscreen with GSAS-II Python on Windows."""
import argparse
from copy import deepcopy
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import traceback
from unittest.mock import patch

import numpy as np
import wx

from ui_smoke import capture
from joint_dialog import JointDialog, P2_FIELDS, P2_GROUP, SourceDialog, StructureDialog
import joint35
import project as P
import qwindows


def check(folder=None):
    errors=[]

    def settle():
        loop=wx.GUIEventLoop()
        wx.CallLater(125,loop.Exit)
        loop.Run()
        if errors:
            raise AssertionError(errors)

    def show(d):
        d.SetPosition((-4700,40))
        d.Show()
        settle()

    def snap(d,name):
        settle()
        if folder:
            capture(d,folder/name)

    def fail(*info):
        errors.append(''.join(traceback.format_exception(*info)))

    def edit_structure(child):
        show(child)
        assert not child.adopt_button.IsShown()
        assert child.exclude.Value=='4.4-5.5'
        child.budget.SetValue('95')
        child.select(0)
        snap(child,'joint-structure.png')
        with patch.object(child,'EndModal') as done:
            child.finish('apply')
            done.assert_called_once_with(wx.ID_OK)
        return wx.ID_OK

    def check_sources(d,tmp):
        path=tmp/'合成衍射谱.dat'
        data=np.array(d.cfg['bragg']['data'],float)
        np.savetxt(path,data,fmt='%.10g')
        with SourceDialog(d,path,None) as src, patch.object(src,'EndModal') as done:
            show(src)
            snap(src,'joint-source.png')
            src.axis.SetSelection(2)
            src.axis_changed()
            assert src.prm.IsEnabled()
            src.accept()
            assert not done.called and 'DIFC' in src.info.Value
            src.axis.SetSelection(0)
            src.axis_changed()
            src.accept()
            done.assert_called_once_with(wx.ID_OK)
            np.testing.assert_allclose(data,src.result['data'])
            assert src.result['profile']=='d'
        q=data.copy()
        q[:,0]=2*np.pi/data[:,0]
        np.savetxt(path,q[::-1])
        with SourceDialog(d,path,None) as src, patch.object(src,'EndModal') as done:
            src.axis.SetSelection(1)
            src.profile.SetSelection(2)
            src.axis_changed()
            assert not src.prm.IsEnabled()
            src.accept()
            done.assert_called_once_with(wx.ID_OK)
            assert src.result['profile']=='tof'
            np.testing.assert_allclose(src.result['data'],data)

    def check_neutron(tmp):
        group=P.p2_example()
        base=joint35.make(group)
        with JointDialog(frame,group,base) as d:
            show(d)
            assert not d.weight.IsEnabled() and not d.project_scan.IsEnabled()
            assert d.checked()[0]==base
            d.filter.SetSelection(P2_GROUP)
            d.select_group()
            assert d.p2_local.IsEnabled() and not d.p2_local.Value
            for key in P2_FIELDS:
                row,free,fields,_=d.rows[key]
                assert row.IsShown() and not free.IsEnabled() and not free.Value
                assert not any(c.IsEnabled() for c in fields.values())
            d.p2_local.SetValue(True)
            d.toggle_local()
            d.edit_pairs()
            assert '不能同时使用' in d.info.Value
            active,report=d.checked()
            assert active['micro']['p2_local']['value']==1 and not active['micro']['p2_local']['free']
            assert set(P2_FIELDS)<=set(report['free'])
            d.rows['mg_o'][1].SetValue(False)
            d.rows['mn_o'][2]['value'].SetValue('1.925')
            d.rows['mo_sigma'][2]['min'].SetValue('')
            d.p2_local.SetValue(False)
            d.toggle_local()
            paused,report=d.checked()
            assert not paused['micro']['p2_local']['value'] and not set(P2_FIELDS).intersection(report['free'])
            assert '已还原' in d.info.Value and paused['micro']['mo_sigma']==base['micro']['mo_sigma']
            assert all(not d.rows[k][1].IsEnabled() and not d.rows[k][1].Value for k in P2_FIELDS)
            d.p2_local.SetValue(True)
            d.toggle_local()
            active,report=d.checked()
            assert active['micro']['mn_o']['value']==1.925 and 'mg_o' not in report['free']
            d.load_config(active)
            assert d.p2_local.Value and d.checked()[0]==active
            d.cfg['manual']['params']['p1.Mn1.occ']['free']=True
            with patch.object(d,'EndModal') as done:
                d.finish('apply')
                assert not done.called and '固定组成' in d.info.Value
        q=np.linspace(.9,22.,900)[::-1]
        tof=3000.*2*np.pi/q+12.
        intensity=180.+10.*np.cos(q)
        info=dict(name='合成 GPPD',axis='tof',bank=2,run=11)
        group['spectrum']=qwindows.bank_source(info,tof,intensity,[3000.,0.,12.])
        path=tmp/'GPPD_BANK2_RUN12_BIN1_V.dat'
        np.savetxt(path,np.c_[tof,intensity,np.ones_like(tof)],
                   header='GPPD Diffraction Histogram for 90-degree bank, RUN12\ntof int err',comments='')
        prm=tmp/'标定.prm'
        prm.write_text('INS  2 ICONS  3000.0  0 12.0\n',encoding='ascii')
        with JointDialog(frame,group,joint35.make(group)) as d:
            show(d)
            assert d.project_scan.IsEnabled() and d.checked()[0]['bragg']['run']==11
            with SourceDialog(d,path,None) as src, patch.object(src,'EndModal') as done:
                assert not src.axis.IsEnabled() and src.axis.Selection==2
                with patch.object(wx,'FileDialog') as picker:
                    ui=picker.return_value.__enter__.return_value
                    ui.ShowModal.return_value=wx.ID_OK
                    ui.GetPath.return_value=str(prm)
                    src.pick()
                src.accept()
                done.assert_called_once_with(wx.ID_OK)
                np.testing.assert_allclose(np.array(src.result['data'])[:,0],2*np.pi/q)
                d.set_source(src.result)
            with patch.object(d,'EndModal') as done:
                d.finish('apply')
                assert not done.called and '测次' in d.info.Value
            d.from_group()
            assert d.checked()[0]['bragg']['run']==11
            d.p2_local.SetValue(True)
            d.toggle_local()
            snap(d,'joint-p2-local.png')
            d.check()
            assert '检查通过' in d.info.Value,d.info.Value

    def roundtrip(d,tmp):
        path=tmp/'联合设置.json'
        cfg,_=d.checked()
        with patch.object(wx,'FileDialog') as picker:
            ui=picker.return_value.__enter__.return_value
            ui.ShowModal.return_value=wx.ID_OK
            ui.GetPath.return_value=str(path)
            d.save_file()
            assert P.read_json(path)==cfg
            d.set_source(None)
            assert not d.weight.IsEnabled() and not d.rows['bragg_res'][2]['value'].IsEnabled()
            assert d.checked()[1]['n_bragg']==0
            d.from_group()
            assert d.weight.IsEnabled() and d.checked()[0]['weight']==.5
            d.load_file()
            assert d.checked()[0]==cfg
            path.write_text('{"schema": 99}',encoding='utf-8')
            d.load_file()
            assert '导入失败' in d.info.Value and d.checked()[0]==cfg

    app=wx.GetApp() or wx.App(False)
    frame=wx.Frame(None)
    frame.SetPosition((-4800,40))
    group=P.joint_example()
    cfg=joint35.make(group,fresh=True)
    original=deepcopy((group,cfg))
    with patch.object(sys,'excepthook',fail), TemporaryDirectory() as tmp:
        try:
            with JointDialog(frame,group,cfg) as d:
                show(d)
                initial,audit=d.checked()
                assert initial==cfg and audit['n_pdf']>25 and audit['n_bragg']>25
                assert not d.p2_local.IsEnabled() and not d.p2_local.Value
                assert not d.rows['layer_step'][1].IsEnabled()
                assert d.rows['layer_step'][2]['value'].IsEnabled()
                snap(d,'joint-default.png')
                check_sources(d,Path(tmp))
                d.weight.SetValue('0')
                for key in ('bragg_res','bragg_eta'):
                    assert not d.rows[key][1].IsEnabled() and not d.rows[key][1].Value
                preview,counts=d.checked()
                assert not preview['micro']['bragg_res']['free'] and counts['n_bragg']>0
                d.weight.SetValue('1/3')
                assert d.rows['bragg_res'][1].Value and d.checked()[0]['weight']==1/3
                d.weight.SetValue('0.5')
                d.skip_r.SetValue('4.4-5.5')
                d.skip_d.SetValue('1.9-2')
                d.loss.SetSelection(1)
                d.calls.SetValue('80')
                d.background.SetSelection(3)
                with patch.object(StructureDialog,'ShowModal',new=edit_structure):
                    d.edit_structure()
                model=d.structure()
                assert model['capacity']==95 and model['exclude']==[[4.4,5.5]]
                assert model['loss']=='soft_l1' and model['max_nfev']==80
                d.filter.SetSelection(2)
                d.select_group()
                assert not d.rows['qbroad'][0].IsShown() and d.rows['strain_ab'][0].IsShown()
                assert d.direction.IsShown()
                d.axis[2].SetValue('0')
                d.check()
                assert '零向量' in d.info.Value
                for ctl,value in zip(d.axis,['1','-1/2','0']):
                    ctl.SetValue(value)
                assert d.checked()[0]['axis']==[1,-.5,0]
                d.rows['fault'][2]['value'].SetValue('0.1')
                d.check()
                assert '层间失配' in d.info.Value and d.filter.Selection==2
                d.rows['fault'][2]['value'].SetValue('0')
                for key in ('size_ab','strain_c'):
                    d.rows[key][1].SetValue(True)
                    d.toggle(key)
                assert float(d.rows['size_ab'][2]['min'].Value)>0
                d.rows['strain_c'][2]['value'].SetValue('0.001')
                d.rows['strain_c'][2]['max'].SetValue('0.01')
                d.filter.SetSelection(0)
                d.select_group()
                d.rows['strain_c'][2]['value'].SetFocus()
                d.check()
                assert '检查通过' in d.info.Value,d.info.Value
                snap(d,'joint-editor.png')
                edited,report=d.checked()
                assert report['n_pdf']<audit['n_pdf'] and report['n_bragg']<audit['n_bragg']
                assert set(report['free'])>={'size_ab','strain_c','bragg_eta'}
                assert edited['exclude_d']==[[1.9,2.]] and edited['background']==3
                assert edited['micro']['strain_c']['max']==.01
                d.filter.SetSelection(2)
                d.select_group()
                d.fix_group()
                fixed,report=d.checked()
                assert 'strain_c' not in report['free'] and 'bragg_eta' in report['free']
                assert fixed['micro']['strain_c']['value']==.001
                d.load_config(edited)
                assert d.checked()[0]['axis']==[1,-.5,0]
                d.reset_axis()
                assert d.checked()[0]['axis']==[0,0,1]
                d.rows['delta1'][1].SetValue(True)
                d.rows['delta2'][1].SetValue(True)
                with patch.object(d,'EndModal') as done:
                    d.finish('refine')
                    assert not done.called and 'δ₁' in d.info.Value
                    d.rows['delta1'][1].SetValue(False)
                    d.rows['delta2'][1].SetValue(False)
                    d.rows['strain_c'][2]['min'].SetValue('0.002')
                    d.finish('apply')
                    assert not done.called and d.filter.Selection==2
                    d.rows['strain_c'][2]['min'].SetValue('0')
                    d.elastic.SetValue('125')
                    roundtrip(d,Path(tmp))
                    d.SetSize(d.GetMinSize())
                    d.check()
                    snap(d,'joint-compact.png')
                    for action in ('apply','preview','refine'):
                        d.finish(action)
                        assert d.action==action and d.result['elastic_gpa']==125
                    assert done.call_count==3
                    d.result['micro']['strain_c']['value']=.002
                    assert d.checked()[0]['micro']['strain_c']['value']==.001
            settle()
            assert (group,cfg)==original
            check_neutron(Path(tmp))
            print('OK: joint editor, sources, weights, structure, axis, P2 and local pair exclusion, holdouts, bounds, JSON and run actions.')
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
