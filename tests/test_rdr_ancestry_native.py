"""The ancestry option preserves shared SNIPar file and sample handling."""
import csv
import json

import numpy as np

from snipar.scripts.rdr import main
from test_rdr_pooled_stream import design_at


def test_native_ancestry_inputs_and_filters(tmp_path):
    design = design_at(tmp_path)
    with (tmp_path/'ped').open() as f:
        pedigree = list(csv.DictReader(f, delimiter='\t'))
    with (tmp_path/'ph').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    # Each FID includes several nuclear families.
    (tmp_path/'family').write_text('FID IID FATHER_ID MOTHER_ID\n'+''.join(
        '{block_id} {child_id} {father_id} {mother_id}\n'.format(**r) for r in pedigree))
    (tmp_path/'traits').write_text('IID height\n'+''.join('{id} {y}\n'.format(**r) for r in rows))
    (tmp_path/'covar').write_text('FID IID age\n'+''.join('x {id} {age}\n'.format(**r) for r in rows[::-1]))
    exclude = {r['child_id'] for r in pedigree if r['family_id'].endswith('f1')}
    kids = {r['id'] for r in rows}-exclude
    (tmp_path/'keep').write_text('\n'.join(sorted(kids))+'\n')
    typed = set((tmp_path/'gen').read_text().splitlines()[1:])
    parents = typed & {r[k] for r in pedigree for k in ('father_id','mother_id')}
    rng = np.random.default_rng(780)
    with (tmp_path/'ancestry').open('w') as f:
        print('IID A B C',file=f)
        for who in sorted(kids | parents):
            print(who, *rng.dirichlet([2,3,1]),file=f)
    prefix = tmp_path/'fit'
    args = ['joint12', '--design', str(design.out), '--phenofile', str(tmp_path/'traits'),
            '--pheno', 'height', '--covar', str(tmp_path/'covar'), '--keep', str(tmp_path/'keep'),
            '--out', str(prefix)]
    main(args)
    original = (tmp_path/'fit.estimates.tsv').read_bytes()
    main([*args, '--ancestry-proportions', str(tmp_path/'ancestry'),
          '--ancestry-pedigree', str(tmp_path/'family'), '--ancestry-baseline', 'B'])
    assert original == (tmp_path/'fit.estimates.tsv').read_bytes()
    qc = json.loads((tmp_path/'fit.qc.json').read_text())
    assert qc['covariates'] == ['age'] and qc['trait'] == 'height'
    assert qc['ancestry']['n'] == len(kids)
    assert qc['ancestry']['axes'] == ['A','C']
    assert qc['ancestry']['children']['trio'] == 36
    assert qc['ancestry']['children']['unused_for_slope'] == 0
