"""Run the public controls under the same Python environment as the desktop."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import sys
import tempfile

for key in ('MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
import scipy

import examples_synthetic
import lab
import project
from v3_split import analyze


def quiet(*_):
    pass


def check(out):
    # Generate Ni from an independent direct quadrature, not the fitting kernel.
    with tempfile.TemporaryDirectory() as work:
        cif, signal = examples_synthetic.make_example(work)
        packaged = project.example()
        np.testing.assert_allclose(np.loadtxt(signal), np.loadtxt(project.ROOT/'example'/signal.name),
                                   rtol=1e-8, atol=1e-9)
        if cif.read_text(encoding='utf8').strip() != packaged['cif'].strip():
            raise ValueError('The bundled and regenerated structures differ.')
    step = project.calculate(project.request(packaged, False), out/'ni', quiet)
    project.append(packaged, step)
    tr = step['data']['series'][0]
    estimate = tr['params']['a (Å)']
    if abs(estimate - 3.55212) > .0003 or tr['rw'] > 2.6:
        raise ValueError('The FCC Ni control failed.')
    report = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  version=project.VERSION, input='synthetic',
                  ni=dict(a_target_A=3.55212, a_estimate_A=estimate, rw_percent=tr['rw'],
                          sigma_A=tr['values']['sigma'], qdamp=tr['values']['qdamp']))
    import joint35
    paired = project.joint_example()
    joint = joint35.run(paired,joint35.make(paired),out/'joint',quiet)['summary']
    if (not joint['converged'] or abs(joint['values']['p1.a']-3.55212)>.0001 or
            joint['pdf_rw']>3. or joint['bragg_rwp']>4. or not joint['atg']['full_final']):
        raise ValueError('The paired Ni control failed.')
    report['joint_ni']=dict(a_target_A=3.55212,a_estimate_A=joint['values']['p1.a'],
                            pdf_rw_percent=joint['pdf_rw'],bragg_rwp_percent=joint['bragg_rwp'],
                            weight=joint['weight'],rank=joint['rank'],bounds=joint['bounds'])
    import pairs40,box40
    cfg=joint35.make(paired)
    cfg['pairs']=[pairs40.rule(pairs40.catalog(paired,cfg)[0])]
    result=joint35.run(paired,cfg,out/'local',quiet)['summary']
    shell=result['local_pairs'][0]
    if (not result['converged'] or abs(shell['center']-3.55212/np.sqrt(2))>.003
            or shell['coord_a']!=12 or not result['angles']):
        raise ValueError('Ni local-shell control failed.')
    report['local_ni']=dict(center_A=shell['center'],sigma_A=shell['width'],coordination=shell['coord_a'])
    ar=box40.example()
    box=box40.run(ar,box40.make(ar),out/'box')['summary']
    if box['pdf_rw']>=6. or box['n_atoms']!=216:
        raise ValueError('Periodic Ar benchmark failed.')
    report['box_ar']={k:box[k] for k in ('n_atoms','steps','seed','accepted','initial_rw','pdf_rw')}
    for method in ['atg','bayes']:
        data = lab.compute(lab.request(packaged,lab.options(method)),out/method,quiet)
        if method=='atg':
            report['fit_audit']=data['metrics']['fit_audit']
            if not report['fit_audit']['all_finished_full']:
                raise ValueError('At least one solve did not finish with a full Jacobian.')
        else:
            report['sampling_diagnostics']=data['sampling_diagnostics']
            with (out/method/'posterior.csv').open(encoding='utf-8-sig') as f:
                report['posterior']=list(csv.DictReader(f))
            for row in report['posterior']:
                tail = min(float(row['ess_q05']), float(row['ess_q95']))
                mcse = float(row['posterior_sd']) / np.sqrt(float(row['ess_mean']))
                np.testing.assert_allclose([float(row['ess_tail']), float(row['mcse_mean'])],
                                           [tail, mcse], rtol=1e-12, equal_nan=False)
    report['controls']=[]
    for gap in [0., .22]:
        result = analyze(examples_synthetic.control(gap), 150, 2026, quiet)
        m = result['metrics']
        if m['detected'] != (gap > 0):
            raise ValueError('First-shell control failed.')
        report['controls'].append(dict(injected_A=gap, detected=m['detected'],
            candidate_A=m['split_gap'], weights=m['weights'], threshold_A=m['threshold'],
            trials=m['n'],simultaneous=m['simultaneous']))
        (out/f'control_{gap:.2f}.json').write_bytes(project.encode(result))
    txt=json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2)
    (out/'summary.json').write_text(txt+'\n',encoding='utf-8')
    print(txt)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,help='New folder to retain the fitted curves and diagnostics.')
    opts=parser.parse_args(argv)
    if opts.out is not None:
        if opts.out.exists():
            parser.error('Output already exists. Choose a new folder.')
        opts.out.mkdir(parents=True)
        check(opts.out)
    else:
        with tempfile.TemporaryDirectory() as folder:
            check(Path(folder))
    return 0


if __name__=='__main__':
    sys.exit(main())
