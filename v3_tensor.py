"""Matched-window residual tensor. Axes: sample, processing window, distance."""
import hashlib
import project as P

def history(g):
    conf=lambda s:{k:v for k,v in s.items() if k!='window'}
    base=conf(g['settings'])
    out={}
    if g.get('spectrum'):
        for step in [*g['runs'],P.current(g)]:
            s=step['settings']
            if step['mode']=='仅计算' or conf(s)!=base:continue
            t=step['data']['series'][0]
            out[s.get('window','rectangle')]={k:t[k] for k in ('r','obs','calc')}
    return out

def digest(g):
    return hashlib.sha256(P.encode(history(g))).hexdigest()

def analyze(batch):
    import numpy as np
    from v3_info import page
    windows=sorted(set.intersection(*(set(h) for h in batch)))
    if len(windows)<2:return None
    r=np.asarray(batch[0][windows[0]]['r'])
    values=[]
    for h in batch:
        row=[]
        for w in windows:
            t=h[w];x=np.asarray(t['r'])
            if x.shape!=r.shape or not np.allclose(x,r,atol=1.e-7,rtol=0):return None
            row.append(np.subtract(t['obs'],t['calc'])/max(np.sqrt(np.mean(np.square(t['obs']))),1.e-15))
        values.append(row)
    R=np.asarray(values)
    D=R-R.mean(0,keepdims=True)
    total=float(np.sum(D**2))
    if total<1.e-20:return None
    # Truncated HOSVD with one vector per mode. Projection sign cancels analytically.
    vectors=[];spectrum=[]
    for i,n in enumerate(R.shape):
        A=np.moveaxis(D,i,0).reshape(n,-1)
        u,s,v=np.linalg.svd(A,full_matrices=False)
        vectors.append(u[:,0]);spectrum.append((s*s/total).tolist())
    outer=np.einsum('s,w,r->swr',*vectors)
    approx=outer*np.sum(outer*D)
    energy=np.mean(np.square(D),axis=(0,1))
    idx=int(np.argmax(energy))
    fraction=float(np.sum(approx**2)/total)
    concord=np.mean(np.abs(np.mean(np.sign(D),axis=1)),axis=0)
    stability=float(concord[idx])
    stats=dict(shape=list(R.shape),windows=windows,mode_energy=spectrum,retained=fraction,
               peak_A=float(r[idx]),direction_agreement=stability)
    msg=(f"{len(batch)} 个样品 × {len(windows)} 种处理窗 × {len(r)} 个 r 点。按窗扣除各样品平均残差后，"
        f"第一组张量分量保留 {fraction:.1%} 的差异能量。差异最大处在 {r[idx]:.2f} Å，"
        f"该处跨窗方向一致指数 {stability:.2f}（0–1）。\n\n取自同条件的独立 F9 记录。多种窗仅检验处理稳定性，不计作重复测量。"
        "峰位仅供排查失配，不直接归属原子对。")
    return stats,page('样品 × 窗 × 距离 · 残差张量',r,'r (Å)','Normalized RMS',msg,
        **{'Total variation':np.sqrt(energy),'Rank (1,1,1)':np.sqrt(np.mean(approx**2,axis=(0,1))),
           'Remainder':np.sqrt(np.mean((D-approx)**2,axis=(0,1)))})
