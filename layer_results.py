"""Build same-window P2 model comparisons and held-out predictions for the desktop."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import qwindows
import layerlab

NAMES = dict(random='随机', sqrt3='√3 × √3', **{'2x2':'2 × 2'})
SUBSETS = ('full', 'omit5', 'predict_far')


def views(window, result, r, y, relative):
    label = qwindows.LABELS[window]
    rows, curves = result['rows'], result['curves']
    caption = 'G*(r) (relative)' if relative else 'G(r)'
    notes = result['notes']
    common = ('相对 G*，仅作同批对照。\n' if relative else '') + '只比较同一窗、同一列的 Rw，越低越好。'
    if np.max(np.diff(r)) > np.pi / rows[0]['Qmax']:
        common += '\n存在超过 π/Qmax 的采样间隔，请检查缺测区间。'
    def page(title, summary, lines, mask=slice(None), region=None):
        return dict(title=title+'  ·  '+label, summary=summary.strip(), xlabel='r (Å)',
                    ylabel=caption, window=window, x=r[mask].tolist(), region=region,
                    curves={k:np.asarray(v)[mask].tolist() for k,v in lines.items()})

    for subset, title, desc, mask, region in [
        ('full', '全段拟合', '每种排列独立拟合 8 个参数。另两列使用留出区间检验预测能力。',
         slice(None), None),
        ('omit5', '约 5 Å 留出预测', '训练时剔除 4.40–5.50 Å。蓝色区域 4.55–5.35 Å 仅用于评价。',
         (r>=4.1)&(r<=5.85), [4.55,5.35]),
        ('predict_far', '中程预测', '仅以 r < 8.00 Å 训练。蓝色区域 r ≥ 8.50 Å 仅用于评价。',
         r>=7.6, [8.5,float(r[-1])])]:
        group = sorted((v for v in rows if v['subset']==subset),key=lambda v:v['Rw_eval'])
        first, second = group[:2]
        gap = second['Rw_eval']-first['Rw_eval']
        if not all(v['converged'] for v in group):
            ranking = '有模型未收敛，请检查参数后再比较。'
        elif gap < .01:
            ranking = '最低两项 Rw 相差不足 0.01 个百分点。'
        else:
            ranking = (f"{NAMES[first['pattern']]} 的 Rw 最低，为 {first['Rw_eval']:.2f}%，"
                       f"比{NAMES[second['pattern']]}低 {gap:.2f} 个百分点。")
        hits = [v for v in group if v['bound']!='-']
        if hits:
            affected = '三种排列' if len(hits)==3 else '、'.join(NAMES[v['pattern']] for v in hits)
            if all(v['bound']=='damp' for v in hits):
                desc += f'\n{affected}的阻尼触边，不能据此确定衰减尺度。'
            else:
                desc += f'\n{affected}有参数触边，详见参数表的 bound 列。'
        lines = {'Observed':y}
        for pat in ('sqrt3','random','2x2'):
            lines['Random' if pat=='random' else NAMES[pat]] = curves[pat+'_'+subset]
        yield page(title, '\n\n'.join((ranking,desc,common.strip(),notes[3])), lines,mask,region)

    for row in rows:
        if row['subset']!='full':continue
        key = row['pattern']
        calc = curves[key+'_full']
        detail = (f"全段 Rw = {row['Rw_eval']:.2f}%\nMn–O 有效中心 {row['R1']:.4f} Å\n"
                  f"Mg–O 有效中心 {row['R2']:.4f} Å\n共同局域宽度 {row['local_width']:.4f} Å\n"
                  f"触边参数 {row['bound']}\n差值为观测减计算，未平移。")
        yield page(NAMES[key]+' 排列与残差','\n\n'.join((detail,notes[1],notes[0],common.strip())),
                   {'Observed':y,'Calculated':calc,'Difference':y-calc})


def build(d, folder, progress):
    windows = [d.get('window','rectangle')]
    if d.get('spectrum'):
        windows.extend(k for k in qwindows.LABELS if k!=windows[0])
    pages, rows = [], []
    for index, window in enumerate(windows):
        if index:
            xy,_,_ = qwindows.transform(d['spectrum'],dict(d['settings'],window=window))
            r,y = xy.T
            if len(r)!=len(d['r']) or not np.allclose(r,d['r'],rtol=0,atol=1e-8):
                raise ValueError('重新变换的 r 网格与精修记录不一致，请重新精修。')
        else:
            r,y = d['r'],d['y']
        def report(percent,msg):
            if progress:progress(int((index*100+percent)/len(windows)),qwindows.LABELS[window]+'    '+msg)
        with TemporaryDirectory(dir=folder) as tmp:
            result = layerlab.run(r,y,d['cif'],d['qmin'],d['qmax'],window,tmp,report)
            for f in Path(tmp).glob('*.csv'):
                f.replace(Path(folder)/(window+'_'+f.name))
        rows.extend(result['rows'])
        pages.extend(views(window,result,r,y,qwindows.scope(d)=='相对 G*'))
    # Show consistency within each subset. Multiple windows are sensitivity checks.
    if len(windows)>1:
        for col,subset in enumerate(SUBSETS):
            winners = []
            for key in windows:
                candidates=[z for z in rows if z['window']==key and z['subset']==subset]
                if not all(z['converged'] for z in candidates):break
                best,runner,*_=sorted(candidates,key=lambda z:z['Rw_eval'])
                if runner['Rw_eval']-best['Rw_eval'] < .01:break
                winners.append(best['pattern'])
            if len(winners)!=len(windows):continue
            text = ('三种窗下最低值对应的排列一致。' if len(set(winners))==1 else
                    '最低值对应的排列随窗函数改变，判断对处理条件敏感。')
            for p in pages[col::6]:p['summary']=p['summary'].replace('\n\n','\n'+text+'\n\n',1)
    return dict(pages[0],pages=pages[1:],windows=windows,layer_rows=rows)
