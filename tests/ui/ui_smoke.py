"""Windows desktop integration check with synthetic data; run using GSAS-II Python."""
import argparse
from pathlib import Path
import sys
import time
import traceback
import tempfile
from unittest.mock import patch

import numpy as np
import wx

if str(Path(__file__).resolve().parents[2] / 'src') not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))
import kailong
from lab_view import Lab
import project as P
import qwindows


def capture(window, filename):
    import ctypes
    bitmap = wx.Bitmap(*window.Size)
    mem = wx.MemoryDC(bitmap)
    ok = ctypes.windll.user32.PrintWindow(ctypes.c_void_p(window.GetHandle()),
                                         ctypes.c_void_p(mem.GetHandle()), 2)
    mem.SelectObject(wx.NullBitmap)
    if not ok or not bitmap.SaveFile(str(filename), wx.BITMAP_TYPE_PNG):
        raise RuntimeError('Window capture failed')


def smoke(folder):
    errors = []
    old_hook,old_box=sys.excepthook,wx.MessageBox
    sys.excepthook = lambda *info: errors.append(''.join(traceback.format_exception(*info)))
    wx.MessageBox = lambda msg,*a,**kw: errors.append(str(msg)) or wx.OK
    app = wx.App(False)
    frame = kailong.Main()
    frame.SetPosition((-4900, 20))
    frame.SetSize((1390, 870))
    frame.Show()

    def wait_task(busy=lambda:False):
        loop = wx.GUIEventLoop()
        deadline = time.monotonic()+80

        def tick():
            if busy() and not errors and time.monotonic()<deadline:
                wx.CallLater(80,tick)
            else:
                loop.Exit()

        wx.CallLater(300,tick)
        loop.Run()
        if errors or busy():
            raise AssertionError(errors or ['Worker timeout'])

    def snap(window,name):
        wait_task()
        if folder:
            capture(window,folder/name)

    try:
        wait_task()
        frame.run()
        wait_task(lambda:frame.task is not None)
        trace=P.current(frame.g)['data']['series'][0]
        assert trace['rw'] < 2.6
        snap(frame,'desktop.png')
        for name, index in [('bayes',1),('atg',0)]:
            with Lab(frame,name) as lab:
                lab.SetPosition((-4500,30))
                lab.Show()
                wait_task()
                lab.run()
                wait_task(lambda:lab.job is not None)
                assert lab.pack, lab.note.Label
                with tempfile.TemporaryDirectory() as tmp:
                    folder_out=Path(tmp)/name
                    lab.export_to(folder_out)
                    assert (folder_out/('posterior.csv' if name=='bayes' else 'metrics.json')).exists()
                lab.pages.SetSelection(index)
                lab.draw()
                if name=='bayes':
                    assert 'posterior_interval' in lab.views[index]
                else:
                    assert 'fit_audit' in lab.pack['data']['metrics']
                snap(lab,name+'.png')
        frame.help()
        frame.guide.SetPosition((-3800,40))
        for i in range(len(frame.guide.buttons)):
            frame.guide.show_topic(i)
        frame.guide.Destroy()
        with patch.object(kailong.os,'startfile') as open_document:
            frame.manual()
            assert Path(open_document.call_args.args[0]).name=='Kailong-Manual-zh-CN.pdf'
        from scatterio_dialog import ScatterDialog
        with ScatterDialog(frame,[P.ROOT/'example'/'synthetic_Ni.fq']) as dlg:
            dlg.SetPosition((-4500,30))
            dlg.Show()
            assert dlg.signal=='fq' and dlg.axis=='q',(dlg.signal,dlg.axis)
            snap(dlg,'import.png')
        frame.setdoc(P.new(),None)
        frame.add_p2()
        frame.run()
        wait_task(lambda:frame.task is not None)
        with Lab(frame,'p2core') as lab:
            lab.SetPosition((-4500,30))
            lab.Show()
            wait_task()
            lab.run()
            wait_task(lambda:lab.job is not None)
            assert lab.pack,lab.note.Label
            row=lab.pack['data']['metrics']['results']['full']['local_atg']
            assert abs(row['parameters']['R1']-1.91)<.003 and abs(row['parameters']['R2']-2.06)<.003
            snap(lab,'p2.png')
        from structure_view import StructureFrame,UnitCell
        view=StructureFrame(frame,UnitCell(frame.g['cif']),frame.g['title'])
        view.SetPosition((-4900,20))
        view.Show()
        snap(view,'structure.png')
        view.Destroy()
        import joint35
        from joint_view import JointView
        frame.setdoc(P.new(),None)
        frame.add_joint()
        cfg=joint35.make(frame.g)
        with patch.object(frame,'joint_results') as show:
            frame.apply_joint(cfg,'refine')
            wait_task(lambda:frame.task is not None)
            show.assert_called_once()
        s=frame.g['joint_runs'][-1]['data']['summary']
        assert s['pdf_rw']<3 and s['bragg_rwp']<4 and frame.joint_btn.IsEnabled()
        assert not frame.g['runs']
        snap(frame,'joint-nav.png')
        with JointView(frame,frame.g) as view:
            view.SetPosition((-4900,20))
            view.Show()
            snap(view,'joint-results.png')
            view.pages.SetSelection(1)
            assert view.table.ItemCount==len(s['values'])
            snap(view,'joint-details.png')
            with patch.object(view,'EndModal') as finish:
                view.resume()
                finish.assert_called_once_with(wx.ID_OK)
                assert view.recipe['manual']['params']['p1.a']['value']==s['values']['p1.a']
            view.Hide()
        import pairs40,box40
        cfg=joint35.make(frame.g)
        cfg['pairs']=[pairs40.rule(pairs40.catalog(frame.g,cfg)[0])]
        with patch.object(frame,'joint_results') as show:
            frame.apply_joint(cfg,'refine')
            wait_task(lambda:frame.task is not None)
            show.assert_called_once()
        with JointView(frame,frame.g) as view:
            view.SetPosition((-4900,20))
            view.Show()
            view.pages.SetSelection(2)
            assert view.local[0].ItemCount==1 and view.local[1].ItemCount>1
            snap(view,'local-results.png')
            view.history.Selection=1
            view.refresh()
            assert view.local[0].GetItemText(0)=='—'
            view.Hide()
        frame.setdoc(P.new(),None)
        frame.add_box()
        with patch.object(frame,'box_results') as show:
            frame.run_box(box40.make(frame.g))
            wait_task(lambda:frame.task is not None)
            show.assert_called_once()
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/'原子盒.klproj'
            P.save(frame.data,path)
            assert P.load(path)['groups'][0]['box_runs'][0]['data']['summary']['pdf_rw']<6
        frame.setdoc(P.new(),None)
        frame.add_mix()
        wait_task()
        assert frame.g['settings']['manual']['phases'][1]['id']=='p2'
        frame.run(True)
        wait_task(lambda:frame.task is not None)
        assert P.current(frame.g)['mode']=='仅计算'
        from manual_dialog import ManualDialog
        def edit(dialog):
            dialog.result=dialog.checked()
            dialog.action='refine'
            return wx.ID_OK
        with patch.object(ManualDialog,'ShowModal',new=edit):
            frame.edit_model()
        wait_task(lambda:frame.task is not None)
        best=P.current(frame.g)['data']['series'][0]
        assert best['manual']['converged'] and best['rw']<.8
        assert set(['p1','p2']).issubset(frame.chart.cols)
        np.testing.assert_allclose(frame.chart.cols['p1']+frame.chart.cols['p2'],best['calc'])
        snap(frame,'manual-mix.png')
        frame.show_bottom(3)
        assert frame.info.ItemCount==len(best['manual']['values'])
        frame.inspector.adopt()
        wait_task()
        assert P.modified(frame.g)
        frame.apply_model(None)
        assert 'manual' not in frame.g['settings']
        with patch.object(frame,'ask',return_value=True):
            frame.restore_idx(1)
        wait_task()
        assert not P.modified(frame.g) and len(frame.g['settings']['manual']['phases'])==2
        frame.setdoc(P.new(),None)
        g=P.example()
        g['spectrum']=qwindows.source(np.loadtxt(P.ROOT/'example'/'synthetic_Ni.fq'),'fq')
        g['title']='Ni · F(Q) 合成示例'
        g['settings']['window']='lorch'
        g['gr']=qwindows.observation(g)
        frame.add(g)
        frame.goto_view('sq')
        assert 'W(Q) F(Q)' in frame.chart.cols
        snap(frame,'fq.png')
        with tempfile.TemporaryDirectory() as work, patch.object(wx,'FileDialog') as dlg:
            csv=Path(work)/'window.csv'
            ui=dlg.return_value.__enter__.return_value
            ui.GetPath.return_value=str(csv)
            ui.ShowModal.return_value=wx.ID_OK
            frame.export('csv')
            data=np.loadtxt(csv,delimiter=',',skiprows=1)
            np.testing.assert_allclose(data[:,2], frame.chart.cols['W(Q) F(Q)'],atol=1.e-9)
        frame.chart.toggle_table()
        frame.goto_view('fit')
        wait_task()
        print('OK: local and joint workers, box refinement, history and plots, Ni, P2, manual Ni + Fe, phase sum, posterior, ATG, import, structure, F(Q), table and help.')
    finally:
        sys.excepthook,wx.MessageBox=old_hook,old_box
        frame.cancel()
        frame.Destroy()
        app.Yield()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screenshots', type=Path)
    dest=parser.parse_args().screenshots
    if dest:
        dest.mkdir(exist_ok=True,parents=True)
    smoke(dest)
