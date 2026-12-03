"""Physically mask each parent in turn before comparing source phase and standalone duoHMM.

Run on the completed Workbench shard directory::

    python aou/check_masked_phase.py --run RUN --max-trios 32 --scratch SCRATCH \\
        --bcftools /path/to/bcftools --duohmm /path/to/duohmm --out audit.json

The VCF passed to the two analysis stages contains only disjoint offspring and
one retained parent per offspring. The unmasked source enters scoring after the
standalone pedigree phasing operation. Complete unmasked genotypes establish
an eligible locus and the child's retained-parent allele for that scored locus.
Always start from the pre-family-phase scaffold. Use --synthetic-fixture to
identify results from the benchmark fixture with imposed phase switches.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from pedigree_phase import run as run_duohmm
from workbench_inputs import chrom_inputs, genetic_map


def samples(bcf, vcf):
    names = subprocess.check_output([bcf, 'query', '-l', vcf], text=True).splitlines()
    if len(names) != len(set(names)) or not names or '0' in names:
        raise ValueError('Expected nonempty, unique, nonzero VCF sample IDs')
    return names


def get_arrays(bcf, vcf, chrom, expected):
    names = samples(bcf, vcf)
    if set(names) != expected:
        raise ValueError('VCF samples differ from the selected validation roster')
    cmd = [bcf, 'query', '-f', r'%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n', vcf]
    keys, arrays = [], []
    previous = 0
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        for row in proc.stdout:
            c, pos, ref, alt, encoded = row.rstrip(b'\n').split(b'\t')
            coordinate = int(pos)
            if c.decode() != chrom or coordinate <= previous or len(ref) != 1 or len(alt) != 1:
                raise ValueError('Expected unique increasing biallelic SNPs on the requested chromosome')
            previous = coordinate
            data = np.frombuffer(encoded, np.uint8).reshape(len(names), 3)
            if (data[:, 1] != 124).any() or not np.isin(data[:, ::2], (48, 49)).all():
                raise ValueError('Expected complete phased biallelic genotypes')
            keys.append((coordinate, ref, alt))
            arrays.append(data[:, ::2] - 48)
        if proc.wait():
            raise RuntimeError('bcftools could not read the evaluation genotypes')
    if len(keys) < 2:
        raise ValueError('Fewer than two evaluation markers on the requested scaffold')
    return keys, np.stack(arrays), {s: k for k, s in enumerate(names)}


def select_trios(pedigree, available, limit):
    selected, used, children = [], set(), set()
    with pedigree.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            ids = tuple(row[key] for key in ('child_id', 'mother_id', 'father_id'))
            if ids[0] in children:
                raise ValueError('Duplicate child row in the supplied pedigree')
            children.add(ids[0])
            if len(selected) == limit or '0' in ids or not set(ids) <= available:
                continue
            if len(set(ids)) != 3:
                raise ValueError('Child and both biological parents must be distinct')
            if not set(ids) & used:
                selected.append(ids)
                used.update(ids)
    if not selected:
        raise ValueError('No disjoint fully observed nuclear trios')
    return selected


def make_mask(folder, trios, maternal):
    kid, retained, hidden = zip(*[(kid,mom if maternal else dad,dad if maternal else mom) for kid,mom,dad in trios])
    present=set(kid)|set(retained)
    if set(hidden)&present or len(present)!=2*len(trios):
        raise ValueError('Hidden and observed samples overlap')
    (folder/'keep.txt').write_text(''.join(x+'\n' for x in sorted(present)))
    with (folder/'ped.tsv').open('w') as f:
        f.write('family_id\tchild_id\tmother_id\tfather_id\tblock_id\n')
        for i,(c,p) in enumerate(zip(kid,retained)):
            print(i+1,c,p if maternal else '0','0' if maternal else p,i+1,sep='\t',file=f)
    filtered=(folder/'ped.tsv').read_text().splitlines()[1:]
    if any(set(line.split('\t')[1:4])&set(hidden) for line in filtered):
        raise ValueError('A hidden parent appears in the retained pedigree')
    return kid,retained,hidden,present


def infer_intervals(args, vcf, directory, chrom, corrected):
    prefix=directory/('corrected' if corrected else 'input')
    empty=directory/'empty_ibd.tsv';empty.touch()
    opts=dict(bcftools=args.bcftools,vcf=vcf,map=args.fixture/'inputs'/f'{chrom}.map',chrom=chrom,
              bin_cm=.1,max_gap_cm=.5,max_anchor_cm=.5,min_anchors=2,posterior=.99,
              out=str(prefix),pedigree=directory/'ped.tsv',ibd=empty,callable_mask=None,hbd=None,
              family_phased=corrected)
    chrom_inputs(argparse.Namespace(**opts))
    result={}
    with prefix.with_suffix('.origins.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            result.setdefault((r['child_id'],r['parent_id']),[]).append((float(r['start_cm']),float(r['end_cm']),int(r['hap'])))
    return result


def compare(original, phased, locations, intervals, ids, role):
    keys,g,refmap=original; phase_keys,h,index=phased
    if keys!=phase_keys:
        raise ValueError('Chromosome, marker position, REF, ALT or marker order changed across the audit')
    kids,retained,hidden=ids
    masks=[];supported=[];correct=[]
    totals=dict(informative=0,raw_role_copy_correct=0,anchor_oriented_correct=0,anchor_oriented_loci=0,orientation_ties=0,
                adjacent_comparisons=0,copy_changes=0,supported=0,supported_correct=0)
    for c,p,o in zip(kids,retained,hidden):
        child=h[:,index[c]]; parent=h[:,index[p]];other=g[:,refmap[o]]
        if not np.array_equal(child.sum(1),g[:,refmap[c]].sum(1)) or not np.array_equal(parent.sum(1),g[:,refmap[p]].sum(1)):
            raise ValueError('Phasing changed an evaluated genotype')
        test=(parent[:,0]!=parent[:,1])&(child[:,0]!=child[:,1])&(other[:,0]==other[:,1])
        anchor=(parent[:,0]==parent[:,1])&(child[:,0]!=child[:,1]); assert not np.any(test&anchor)
        # The withheld homozygote transmitted its homozygous allele, so the other
        # allele of the heterozygous child came from the retained parent.
        truth=(child[test,0]==other[test,0]).astype(int)
        anchor_copy=(child[anchor,0]!=parent[anchor,0]).astype(int)
        global_copy=None
        if len(anchor_copy):
            ones=np.count_nonzero(anchor_copy)
            if 2*ones==len(anchor_copy):
                totals['orientation_ties']+=1
                global_copy=int(anchor_copy[0])
            else:
                global_copy=int(2*ones>len(anchor_copy))
        state=np.full(len(locations),-1,dtype=np.int8)
        for lo,hi,copy in intervals.get((c,p),[]):
            # Half-open interval except for the last marker when interval ends at map end.
            use=(locations>=lo-1e-8)&((locations<hi-1e-8)|((hi>=locations[-1]-1e-8)&(locations<=hi+1e-8)))
            state[use]=copy
        predictions=state[test]; supported.append(predictions>=0);correct.append(predictions==truth);masks.append(test)
        n=len(truth);totals['informative']+=n;totals['raw_role_copy_correct']+=int(np.sum(truth==role))
        if global_copy is not None:
            totals['anchor_oriented_correct']+=int(np.sum(truth==global_copy))
            totals['anchor_oriented_loci']+=n
        totals['adjacent_comparisons']+=max(0,n-1)
        totals['copy_changes']+=int(np.sum(truth[1:]!=truth[:-1]));totals['supported']+=int(np.sum(predictions>=0))
        totals['supported_correct']+=int(np.sum(predictions==truth))
    return totals,np.concatenate(masks),np.concatenate(supported),np.concatenate(correct)


def run(a):
    if a.out.exists():
        raise FileExistsError(f'Request a new result path: {a.out}')
    a.scratch.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=a.scratch,prefix='masked-phase-') as temporary:
        return analyze(a,Path(temporary))


def analyze(a, scratch):
    ref=lambda chrom:a.fixture/'shards'/chrom/f'{chrom}.vcf.gz'
    trios=select_trios(a.fixture/'families.tsv',set(samples(a.bcftools,ref(a.chromosomes[0]))),a.max_trios)
    evaluated={person for trio in trios for person in trio}
    selected_ids=scratch/'trio_ids.txt'
    selected_ids.write_text(''.join(s+'\n' for s in sorted(evaluated)))
    all_results={};per_chrom=[]
    for chrom in a.chromosomes:
        # Subset the evaluation VCF before loading genotypes. The independent masked
        # fit below only receives the retained parent/child pairs, even in scratch.
        evaluation=scratch/f'{chrom}.evaluation.vcf.gz'
        subprocess.run([a.bcftools,'view','-S',selected_ids,'-Oz','-o',evaluation,ref(chrom)],check=True)
        original=get_arrays(a.bcftools,evaluation,chrom,evaluated)
        bp,cm=genetic_map(a.fixture/'inputs'/f'{chrom}.map',chrom)
        locations=np.interp([k[0] for k in original[0]],bp,cm)
        for side in ('maternal','paternal'):
            m=side=='maternal';directory=scratch/f'{chrom}-{side}';directory.mkdir()
            kids,kept,hidden,expected=make_mask(directory,trios,m)
            before=directory/'masked.vcf.gz';after=directory/'rephased.vcf.gz'
            subprocess.run([a.bcftools,'view','-S',directory/'keep.txt','-Oz','-o',before,evaluation],check=True)
            if set(samples(a.bcftools,before))!=expected:
                raise ValueError('Phasing input includes an unexpected sample or lacks a selected duo')
            qc=directory/'phase.json'
            run_duohmm(argparse.Namespace(bcftools=a.bcftools,duohmm=a.duohmm,vcf=before,pedigree=directory/'ped.tsv',
                               out=after,map=a.fixture/'inputs'/f'{chrom}.map',chrom=chrom,qc=qc,log=directory/'phase.log'))
            meta=json.loads(qc.read_text())
            if meta['typed_edges']!=len(trios) or meta['changed_dosages']!=0 or meta['markers']!=len(original[0]):
                raise ValueError('Unexpected family edges, changed genotypes or markers after pedigree phasing')
            record={}; checks=[]
            for mode,vcf in [('input',before),('duohmm',after)]:
                intervals=infer_intervals(a,vcf,directory,chrom,mode=='duohmm')
                metrics,mask,called,correct=compare(original,get_arrays(a.bcftools,vcf,chrom,expected),locations,intervals,(kids,kept,hidden),int(m))
                record[mode]=metrics;checks.append((mask,called,correct))
            np.testing.assert_array_equal(checks[0][0],checks[1][0]);common=checks[0][1]&checks[1][1]
            for i,mode in enumerate(('input','duohmm')):
                record[mode].update(common_supported=int(np.sum(common)),common_supported_correct=int(np.sum(common&checks[i][2])))
                agg=all_results.setdefault(side,{}).setdefault(mode,{})
                for k,x in record[mode].items():agg[k]=agg.get(k,0)+x
            per_chrom.append(dict(chromosome=chrom,retained_role=side,typed_people=len(expected),hidden_parents=len(hidden),
                                  markers=meta['markers'],dosage_changes=meta['changed_dosages'],**record))
    for modes in all_results.values():
        for r in modes.values():
            for label, numerator, denominator in (
                ('raw_paternal_first_role_accuracy','raw_role_copy_correct','informative'),
                ('anchor_oriented_copy_accuracy','anchor_oriented_correct','anchor_oriented_loci'),
                ('switch_error_rate','copy_changes','adjacent_comparisons'),
                ('interval_coverage','supported','informative'),
                ('interval_accuracy','supported_correct','supported'),
                ('common_supported_accuracy','common_supported_correct','common_supported'),
            ):
                r[label] = r[numerator]/r[denominator] if r[denominator] else None
    result=dict(disjoint_trios=len(trios),maximum_trios=a.max_trios,synthetic_fixture=a.synthetic_fixture,chromosomes=a.chromosomes,roles=['maternal','paternal'],executable_sha256=meta['executable_sha256'],
                physical_mask='One child and retained parent per disjoint complete trio; opposite parents absent from VCF and masked pedigree before duoHMM',
                truth='Retained parent heterozygous, hidden parent homozygous, child heterozygous. Compare against the allele opposite the hidden-parent allele.',
                orientation='For chromosome-wide anchor-oriented accuracy, choose majority retained-parent copy on retained-homozygote/child-heterozygote anchors disjoint from test loci, breaking exact ties with the first available anchor. Input copy order is arbitrary. duoHMM declares paternal-first.',
                interval_call='Actual production binned HMM on retained-parent anchors, 0.1 cM bins, maximum anchor distance 0.5 cM, minimum 2 anchors, 0.99 posterior; corrected mode also enforces paternal-first compatibility.',
                unit='child x genotype-informative marker; adjacent-locus switch counts taken within child/chromosome',
                dataset=('Synthetic pedigree with imposed chromosome-wide copy swaps and occasional midchromosome phase switch; released phase was generated without duoHMM.' if a.synthetic_fixture else 'Observed-data audit of the pre-family-phase genotype scaffold and supplied family relationships.'),
                totals=all_results,chromosome_results=per_chrom)
    with a.out.open('x') as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run','--fixture',dest='fixture',type=Path,required=True,help='Completed Workbench outputs containing the raw pre-family-phase shard VCFs')
    p.add_argument('--synthetic-fixture',action='store_true',help='Label results as a test of the included synthetic switch model')
    p.add_argument('--max-trios',type=int,default=32,help='Maximum number of disjoint trios selected in supplied pedigree order (default 32)')
    for name in ('scratch','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--bcftools',default='bcftools');p.add_argument('--duohmm',default='duohmm')
    p.add_argument('--chromosomes',nargs='+',default=[f'chr{k}' for k in range(1,23)])
    a=p.parse_args()
    if a.max_trios<1:
        p.error('--max-trios must be positive')
    autosomes={name for k in range(1,23) for name in (str(k),f'chr{k}')}
    if len(a.chromosomes)!=len(set(a.chromosomes)) or any(ch not in autosomes for ch in a.chromosomes):
        p.error('Choose distinct autosomal contigs matching the VCF and map')
    run(a)
