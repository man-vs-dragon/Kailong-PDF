"""Isolated analysis jobs. One directory per run, one portable JSON result per job."""
from pathlib import Path
import os,sys,traceback,hashlib
import project as P
import v3
METHODS={
    'asefit':('ASE 微调 CIF',0,'','P2 中子精修。调整六方晶格与氧 4f 坐标，0 表示固定。保持占位不变，回读 CIF 核对结果。'),
    'p2core':('ATG 精修 · P2',0,'','P2 中子谱。比较基础、面内和层间模型，分别使用全量与 ATG 导数，另做三组留出预测。'),
    'split3':('Mn–O 盲测',300,'每档盲测次数','比较单峰、等权双峰与连续分布。按探针处理 Mg–O 重叠，按同步置信界限检查回收和误报。'),
    'joint3':('多谱联合精修',0,'','同系列共享晶格。同一样品的多探针共享键长修正。请确认勾选的谱使用一致的结构模型。'),
    'info3':('信息与 Q 区间',0,'','评估参数间的相关性。含 Mn–O 时，计算假定分裂的敏感 Q 区间。'),
    'atg':('算术张量几何',0,'','对共享 Q 索引计算 ATG 秩界，检验目标保留率。目标过低时自动调至对角方案下限。'),
    'layer':('P2 面内排列',0,'','Na₀.₆₇Mg₀.₂₅Mn₀.₇₅O₂ 中子谱。比较同窗下三种 Mg/Mn 排列，全段拟合与两次留出预测分别计算。'),
    'shell':('第一壳分峰检验',500,'每档注入次数','比较单峰与双峰，检验背景敏感性、单峰误判和分裂回收。'),
    'bayes':('贝叶斯采样',2000,'每链保留步数','估计结构参数的条件分布，核查采样链是否一致。'),
    'gp':('高斯过程',0,'相对噪声','分析固定结构的带限残差，检查偏差随距离的分布。'),
    'hermite':('分辨率校正',80,'最高阶数','输入假设的高斯仪器宽度。比较校正和重卷积结果，不外推高 Q。'),
    'wave':('多尺度小波',0,'','查看不同距离尺度下观测信号的变化和边缘效应。'),
    'fisher':('超胞精修',15,'迭代上限','自动微分与矩阵自由 Fisher 更新。探索满足位移约束的超胞。'),
    'rmc':('逆蒙特卡洛',500,'尝试步数','提出原子位移，用带先验的接受概率筛选候选。'),
    'diffusion':('条件扩散',60,'每条路径步数','使用高斯先验和 PDF 似然梯度进行反向扩散，比较多条候选路径。')}
ATOMIC=('fisher','rmc','diffusion')
LIMITS={'shell':(20,2000),'bayes':(100,12000),'hermite':(12,260),'fisher':(3,100),'rmc':(3,5000),'diffusion':(3,300)}
LIMITS['split3']=(20,2000)
def options(method,**kwargs):
    o=dict(method=method,seed=2026,iterations=METHODS[method][1],sigma=.01,noise=.6)
    if method=='joint3':o.update(mode='series')
    if method=='info3':o.update(gap=.08,width=.08,center=1.94)
    if method=='atg':o.update(epsilon=.20,retain=97.,bits=5,congruence=24)
    if method=='p2core':o.update(pattern='sqrt3',capacity=80.,congruence=8)
    if method=='asefit':o.update(pattern='sqrt3',a_pct=.2,c_pct=.2,z_span=.0015,restraint=6.)
    o.update(kwargs)
    if method=='asefit':
        import ase_micro
        ase_micro.validate(o)
    if method=='p2core' and not (o['pattern'] in ('sqrt3','2x2','random') and 50<=o['capacity']<=100 and
                             isinstance(o['congruence'],int) and 1<=o['congruence']<=64):
        raise ValueError('请选择面内排列，切分秩保底比例 50–100%，同余位数 1–64。')
    if method=='info3' and not (0<o['gap']<=.5 and .01<=o['width']<=.3 and 1.5<=o['center']<=2.5):
        raise ValueError('间距 (0, 0.5]、σ 0.01–0.3、中心 1.5–2.5 Å。')
    if method=='atg' and not (0<=o['epsilon']<1 and 0<o['retain']<=100 and
            isinstance(o['bits'],int) and 0<=o['bits']<=16 and isinstance(o['congruence'],int) and 1<=o['congruence']<=64):
        raise ValueError('误差范围 [0, 1)，保留率 (0, 100]%，分母位数 0–16，同余位数 1–64。')
    if method=='joint3' and o['mode'] not in ('series','paired'):raise ValueError('请选择联合模式。')
    if method in LIMITS:
        a,b=LIMITS[method]
        if not a<=o['iterations']<=b:raise ValueError(f'{METHODS[method][2]}应为 {a} 至 {b} 之间的整数。')
    if not 0<=o['seed']<=4294967295:raise ValueError('随机种子应在 0 到 4294967295 之间。')
    if not .001<=o['noise']<=10:raise ValueError('相对噪声应在 0.001 至 10 之间。')
    if not .0<=o['sigma']<=.3:raise ValueError('σQ 应在 0 到 0.3 Å⁻¹ 之间。')
    return o

def request(g,opts,groups=None,indices=None):
    step=P.current(g);m=opts['method']
    if P.modified(g):raise ValueError('参数已更改。请先按 F9 精修，或恢复需要分析的历史记录。')
    if g['kind']!='single':raise ValueError('请选择单相数据组。')
    cfg=g['settings'].get('manual')
    if cfg:
        if not step or step['mode']=='仅计算':raise ValueError('请按 F9 完成人工精修，再运行该分析。')
        if m=='joint3':
            raise ValueError('多谱联合使用常规模型。请切回各组常规 F9 记录再联合。')
        if len(cfg['phases'])>1 and m not in ('bayes','atg','info3','gp','hermite','wave'):
            raise ValueError('该专项要求单一晶相。可先选择手动单相记录，或改用参数诊断、ATG 与残差工具。')
    if m in ('layer','p2core','asefit'):
        if g.get('probe')!='neutron':raise ValueError('请先选择 P2 相的单组中子谱。')
        if g['settings']['rmin']>1.5 or g['settings']['rmax']<15:
            raise ValueError('P2 面内排列需要 r 至少覆盖 1.50–15.00 Å。请调整区间后按 F9。')
    if m=='shell' and g['settings']['qmax']<3:raise ValueError('Q 上限过低，不能检验第一配位壳。')
    if m in (*ATOMIC,'gp','bayes') and (not step or step['mode']=='仅计算'):
        raise ValueError('请先在主窗口按 F9 完成精修，再运行该分析。')
    import qwindows
    trace=step['data']['series'][0] if step else {}
    d=dict(options=opts,idx=0,probe=g.get('probe','xray'),trace=trace,
           title=trace.get('name',g['title']),settings=g['settings'],reference=step['when'] if step else '未精修',
           gr=g['gr'],cif=g['cif'],relative=qwindows.scope(g)=='相对 G*')
    if g.get('spectrum'):d['spectrum']=g['spectrum']
    if cfg:d['cif']=P.get_artifact(step,'refined_p1.cif')
    elif m in ATOMIC:d['cif']=P.get_artifact(step,'refined_P1.cif')
    d['source_hash']=hashlib.sha256(P.encode([d.get('spectrum',d['gr']),g['cif']])).hexdigest()
    if m in v3.METHODS:v3.attach(d,g,groups or [g],indices)
    return d

def compute(job,folder,progress):
    import numpy as np
    folder=Path(folder);folder.mkdir(exist_ok=True,parents=True)
    s=options(**job['options']);m=s['method']
    d=dict(job,**job['settings']);d.setdefault('qmin',.75);d.setdefault('rmax',20)
    tr=job['trace'];a,b=d['qmin'],d['qmax'];n=s['iterations'];seed=s['seed']
    import qwindows
    window=d.get('window','rectangle')
    if m=='shell' or not tr:
        import userfit as U
        limits=dict(job['settings'])
        if m=='shell':
            limits.update(rmin=min(1.34,limits['rmin']),rmax=max(2.71,limits['rmax']))
        path=folder/'input.gr'
        path.write_text(qwindows.observation(dict(job,settings=limits)),encoding='utf8')
        r,y=U._read_gr(path,0.,80.) if m=='shell' else U._read_gr(path,d['rmin'],d['rmax'])
    else:r,y=np.asarray(tr['r']),np.asarray(tr['obs'])
    d.update(r=r,y=y)
    if m in v3.METHODS:
        ans=v3.run(job,folder,progress)
    elif m=='shell':
        import shelllab
        ans=shelllab.run(r,y,a,b,seed,n,folder,progress,window=window)
    elif m=='layer':
        import layer_results
        ans=layer_results.build(d,folder,progress)
    elif m in ATOMIC:
        import atomlab
        ans=atomlab.run(r,y,d['cif'],a,b,d['probe'],m,seed,n,folder,progress,window=window)
    else:
        import inference as I
        ans=dict(bayes=I.bayes,gp=I.gp,hermite=I.hermite,wave=I.wave)[m](d,s,folder,progress)
    import inference as I
    for j,p in enumerate([ans]+ans.get('pages',[])):
        v=[p['x'],*p['curves'].values()]
        if len(set(map(len,v)))!=1:raise ValueError('输出曲线长度不一致')
        I.csvout(folder/f'curve_{j+1:02}.csv',[p['xlabel'],*p['curves']],zip(*v))
    desc={k:job[k] for k in ('source_hash','idx','title','probe','options','settings','reference')}
    desc['scope']=qwindows.scope(job)
    if m=='joint3':
        desc['member_hashes']=job['member_hashes']
        desc['members']=[{k:z[k] for k in ('title','settings','probe','relative')} for z in job['members']]
    if m=='layer':
        desc['windows']=ans['windows']
        if job.get('spectrum'):desc['source']={k:v for k,v in job['spectrum'].items() if k!='xy'}
    desc['when']=P.stamp();desc['version']=P.VERSION
    ans['meta']=desc
    (folder/'settings.json').write_bytes(P.encode(desc))
    (folder/'result.json').write_bytes(P.encode(ans))
    return ans
def worker(root):
    def update(p,msg):
        tmp=root/'next';tmp.write_bytes(P.encode([int(p),msg]))
        try:os.replace(tmp,root/'progress')
        except OSError:pass
    try:
        compute(P.read_json(root/'input.json'),root/'out',update)
        return 0
    except Exception as e:
        traceback.print_exc()
        (root/'error.txt').write_text(str(e) or type(e).__name__,encoding='utf8')
        return 1
if __name__=='__main__':sys.exit(worker(Path(sys.argv[1])))
