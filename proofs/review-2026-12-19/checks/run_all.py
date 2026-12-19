"""Run all four checks, compare every coefficient and print a small JSON summary."""
import json
import math
import platform
import subprocess
import sys
from pathlib import Path
from argparse import ArgumentParser

HERE = Path(__file__).resolve().parent

def require(test, label):
    if not test:
        raise ValueError(label)

def run(output=None):
    records = {}
    names = ['certificate', 'alias_check', 'symbolic', 'full_field_check']
    for name in names:
        raw = subprocess.check_output([sys.executable, str(HERE/(name+'.py'))], cwd=HERE)
        data = json.loads(raw)
        require(data['status'] == 'PASS', name)
        records[name] = data
        if output is not None:
            (output/(name.removesuffix('_check')+'.json')).write_bytes(raw)
    a = records['certificate']
    p = a['coefficients_ascending_t']
    require(len(p) == 4 and all(len(v)==7 and min(v)>0 for v in p), '28 positive coefficients')
    require(p == records['alias_check']['coefficients_ascending_t'], 'different exact expansions')
    ref = json.loads((HERE/'records'/'certificate.json').read_text(encoding='utf8'))
    require(p == ref['coefficients_ascending_t'], 'archived integers disagree')
    require(len(records['symbolic']['identities']) == 12, 'symbolic coverage')
    test = records['full_field_check']
    require(len(test['cases'])==34 and test['grids']==[63,64,127,128], 'numerical coverage')
    peak = {k:max(row[k] for row in test['grid_errors'].values())
            for k in ['full','schur','pair_min','cross']}
    require(all(math.isfinite(v) and v < 2e-6 for v in peak.values()), 'numerical residual')
    # The finite tests deliberately include both sides of three neutral points.
    rows = test['cases']
    for i in range(3):
        v = [rows[16+i+3*j]['fd_min'] for j in range(3)]
        sign = -1 if i==1 else 1
        require(sign*v[0]<-2e-6 and sign*v[2]>2e-6 and abs(v[1])<2e-6, 'neutral boundary '+str(i))
    return dict(status='PASS', python=platform.python_version(), system=platform.system(),
        symbolic_identities=12, matched_positive_integers=28, numerical_cases=136,
        max_abs_error=peak, display_only=a['scalar_enclosures_for_display'],
        negative_controls=a['mutations_detected']+[records['alias_check']['control'],
            records['symbolic']['control']]+list(test['negative_control_discrepancies']))

if __name__ == '__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='fresh directory for the four detailed JSON files')
    out=parser.parse_args().output
    if out is not None:
        out.mkdir(parents=True,exist_ok=False)
    summary=json.dumps(run(out), indent=2, allow_nan=False)
    if out is not None:
        (out/'summary.json').write_text(summary+'\n',encoding='utf8')
    print(summary)
