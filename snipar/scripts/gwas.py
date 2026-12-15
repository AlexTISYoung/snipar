#!/usr/bin/env python
"""Infers direct effects, non-transmitted coefficients (NTCs), and population effects of genome-wide SNPs on a phenotype.

Minimally: the script requires observed genotypes on phenotyped individuals along with a phenotype file.
Without imputed parental genotypes, provide a pedigree or a KING kinship file with ages and sexes.
Without --imp, phased BGEN and VCF use trios, siblings and parent–offspring transmissions by default.
One-parent sibships use the joint parent-specific regression. Unphased inputs use the trio and sibling estimator.
With phased data, --hybrid uses imputed genotypes only in sibships of three or more genotyped children.

**Usage**

    ``gwas.py phenotype.txt --bed chr_@ --imp chr_@ --chr_range 1 --cpus 1 --out chr_@_young``

Args:
@parser@

Results:
    ``OUT.sumstats.gz``, ``OUT.sumstats.hdf5``
        Per-chromosome SNP summary statistics in text and HDF5 formats. Use ``--no_hdf5_out`` to write only the text file.
        
"""
import argparse
from snipar.numrange import parseNumRange, NumRangeAction
from snipar.docgen import get_parser_doc
from snipar.genotype_cli import (add_analysis_pedigree_options, add_vcf_options, family_vcf_samples,
                                 genotype_inputs, load_analysis_pedigree)
######### Command line arguments #########
parser = argparse.ArgumentParser(add_help=True)
parser.add_argument('phenofile',type=str,help='Location of the phenotype file')
parser.add_argument('--bgen', type=str, help='Prefix of phased or unphased .bgen genotypes. Use @ to substitute chromosome numbers.')
parser.add_argument('--bed', type=str,help='Address of the unphased genotypes in .bed format. If there is a @ in the address, @ is replaced by the chromosome numbers in the range of chr_range for each chromosome (chr_range is an optional parameters for this script).')
parser.add_argument('--imp', type=str, help='Address of hdf5 files with imputed parental genotypes (without .hdf5 suffix). If there is a @ in the address, @ is replaced by the chromosome numbers in the range of chr_range (chr_range is an optional parameters for this script).', default = None)
add_analysis_pedigree_options(parser)
parser.add_argument('--covar',type=str,help='Path to file with covariates: plain text file with columns FID, IID, covar1, covar2, ..', default=None)
parser.add_argument('--chr_range', type=parseNumRange, nargs='*', action=NumRangeAction, help='Chromosomes to analyse. Should be a series of ranges with x-y format (e.g. 1-22) or integers.', default=None)
parser.add_argument('--out', type=str, help="The summary statistics will output to this path, one file for each chromosome. If the path contains '@', the '@' will be replaced with the chromosome number. Otherwise, the summary statistics will be output to the given path with file names chr_1.sumstats.gz, chr_2.sumstats.gz, etc. for the text sumstats, and chr_1.sumstats.hdf5, etc. for the HDF5 sumstats",default='./')
parser.add_argument('--grm', type=str, help='Path to GRM file giving pairwise relatednsss information. Designed to work with KING IBD segment inference output (.seg file).', default=None)
parser.add_argument('--grmgz', type=str, help='Path to GRM in GCTA grm.gz format (without .grm.gz suffix). Assumes .grm.id file with same root path also available.', default=None)
parser.add_argument('--sparse_thresh', type=float, help='Threshold of GRM sparsity — elements below this value are set to zero', default=0.05)
parser.add_argument('--impute_unrel', action='store_true', default=False, help='Whether to include unrelated individuals and impute their parental genotypes linearly or not. See Unified estimator in Guan et al.')
observed_models = parser.add_mutually_exclusive_group()
observed_models.add_argument('--robust', action='store_true', help='Estimate direct effects from family contrasts. '
                    'This is the default for consistently phased observed genotypes without --imp. With --imp, '
                    'select the imputation-based robust estimator.')
observed_models.add_argument('--trios-sibs', action='store_true', help='Use the observed trio and sibling '
                    'estimator even on phased input. This is the default for unphased input without --imp.')
parser.add_argument('--hybrid', action='store_true',
                    help='Fit a robust phased GWAS using observed family contrasts for up to two genotyped '
                         'full siblings and imputed parental genotypes for larger sibships. Supply the full '
                         'pedigree (or KING and age/sex) and --imp from family.py --impute --min-sibship-size 3.')
parser.add_argument('--parent-origin-map', '--map', metavar='FILE',
                    help='Genetic map with pposition (bp) and gposition (cM) columns for duoHMM in '
                         'phased GWAS when transmissions are inferred. Use @ for chromosome numbers.')
sib_transmission_options = parser.add_mutually_exclusive_group()
sib_transmission_options.add_argument('--no-sibling-transmissions', action='store_true',
                    help='Use only the sibling contrast in one-parent sibships in phased observed-only GWAS. '
                         'Isolated parent–offspring duos use transmissions in both modes.')
sib_transmission_options.add_argument('--sibling-transmission-model', choices=('joint', 'overlap'),
                    help='Phased observed-only model for one-parent sibships. The default (joint) fits '
                         'transmission from the typed parent and within-sibship differences on the other '
                         'parental side with a common direct effect. The overlap model combines separate '
                         'whole-genotype sibling and typed-parent transmission estimates using their covariance.')
parser.add_argument('--sib_diff', action='store_true', default=False, help='Use the sibling difference method')
parser.add_argument('--parsum',action='store_true',help='Regress onto proband and sum of (imputed/observed) maternal and paternal genotypes. Default uses separate paternal and maternal genotypes when available.',default = False)
parser.add_argument('--fit_sib',action='store_true',help='Fit indirect effect from sibling ',default=False)
parser.add_argument('--pheno', '--phen', dest='phen',type=str,help='Name of the phenotype to be analysed — case sensitive. Default uses first phenotype in file.', default=None)
parser.add_argument('--phen_index',type=int,help='If the phenotype file contains multiple phenotypes, which phenotype should be analysed (default 1, first)', default=1)
parser.add_argument('--missing_char',type=str,help='Missing value string in phenotype file (default NA)', default='NA')
parser.add_argument('--min_maf',type=float,help='Ignore SNPs with minor allele frequency below min_maf (default 0.01)', default=0.01)
parser.add_argument('--max_missing',type=float,help='Ignore SNPs with greater percent missing calls than max_missing (default 5)', default=5)
parser.add_argument('--vc_out', type=str, help='Path to a text file for the variance components.')
parser.add_argument('--vc_list', type=float, nargs='+', default=None, help='Pass in variance components as a list of floats.')
parser.add_argument('--no_sib_var', action='store_true', default=False, help='Do not fit sibling variance component. Not recommended for family-GWAS.')
parser.add_argument('--keep', default=None, type=str, help='Filename of IDs to be kept for analysis (No header).')
parser.add_argument('--cpus', type=int, help='Number of cpus to distribute batches across', default=1)
parser.add_argument('--threads',type=int,help='Number of threads to use per CPU.',default=1)
parser.add_argument('--batch_size', type=int, default=None,
                    help='Maximum SNPs per batch. The default selects a batch size from available memory.')
parser.add_argument('--no_hdf5_out',action='store_true',help='Suppress HDF5 output of summary statistics',default=False)
add_vcf_options(parser, bgen_quality=True)
__doc__ = __doc__.replace("@parser@", get_parser_doc(parser))

def _read_analysis_phenotype(args):
    import numpy as np
    from snipar.read.phenotype import read_phenotype

    y = read_phenotype(args.phenofile, column=args.phen, column_index=args.phen_index, na_values=args.missing_char)
    if args.keep is not None:
        keep = np.loadtxt(args.keep, dtype=str, usecols=0, ndmin=1)
        y.filter_ids(y.ids[np.isin(y.ids, keep)])
    return y


def _reject_transmission_options(args, *, allow_map=False):
    if getattr(args, 'no_sibling_transmissions', False) or getattr(args, 'sibling_transmission_model', None):
        raise ValueError('Sibling transmission options require the phased observed-only estimator and no --imp')
    if getattr(args, 'parent_origin_map', None) and not allow_map:
        raise ValueError('--parent-origin-map requires phased observed BGEN or VCF for robust GWAS')


def _hybrid_files(args):
    """Resolve every observed chromosome, including ones with an empty selective parental file."""
    from pathlib import Path
    import numpy as np
    from snipar.utilities import open_bgen, parse_obsfiles

    files, chroms = parse_obsfiles(args.bgen, 'bgen', chromosomes=args.chr_range)
    if chroms[0] == 0 and any('@' in str(value) for value in (args.imp, args.out, args.parent_origin_map)):
        if args.chr_range is not None and len(args.chr_range) == 1:
            chroms[0] = args.chr_range[0]
        else:
            with open_bgen(files[0]) as data:
                labels = np.unique(data.chromosomes)
            label = str(labels[0]).lower().removeprefix('chr') if len(labels) == 1 else ''
            if not label.isdigit():
                raise ValueError('Specify one --chr_range for a single BGEN with missing or ambiguous chromosome labels')
            chroms[0] = int(label)
    parents = [None] * len(files)
    if args.imp is not None:
        if len(files) > 1 and '@' not in args.imp:
            raise ValueError('Supply one --imp file per observed chromosome using @ in the prefix')
        parents = [args.imp.replace('@', str(chrom)) + '.hdf5' for chrom in chroms]
        for path in parents:
            if not Path(path).is_file():
                raise ValueError(f'Missing --imp file {path}. Run family.py --impute --min-sibship-size 3 '
                                 'on each observed chromosome.')
    return files, parents, chroms


def main(args):
    """Calling this function with args is equivalent to running this script from commandline with the same arguments.
    Args:
        args: list
            list of all the desired options and arguments. The possible values are all the values you can pass this script from commandline.
    """
    from snipar.resources import available_cpus, worker_environment
    from snipar.pedigree import get_sibpairs_from_ped

    if args.cpus < 1 or args.threads < 1:
        raise ValueError('--cpus and --threads must be positive integers')
    if args.batch_size is not None and args.batch_size < 1:
        raise ValueError('--batch_size must be a positive integer')
    threads = min(args.threads, available_cpus())
    cpus = min(args.cpus, max(1, available_cpus() // threads))
    trios_sibs = getattr(args, 'trios_sibs', False)
    hybrid = getattr(args, 'hybrid', False)
    other_design = args.sib_diff or args.impute_unrel or args.fit_sib or args.parsum
    if hybrid and (args.bed is not None or trios_sibs or other_design):
        raise ValueError('--hybrid requires phased BGEN or VCF and cannot be combined with another GWAS design')
    if trios_sibs and (args.imp is not None or args.robust or other_design):
        raise ValueError('--trios-sibs requires observed genotypes and cannot be combined with another design')
    auto_observed = args.imp is None and args.bed is None and not (hybrid or args.robust or trios_sibs or other_design)
    require_phased = hybrid or (args.robust and args.imp is None)
    if not (auto_observed or require_phased):
        _reject_transmission_options(args, allow_map=args.robust and args.bed is None)
    ped, excluded = load_analysis_pedigree(args)
    if ped is not None and getattr(args, 'vcf', None) is not None:
        # Keep isolated duos during VCF sample selection while phase is still unknown.
        _, ped = get_sibpairs_from_ped(ped, return_pairs=False, retain_incomplete=require_phased or auto_observed)
    y = _read_analysis_phenotype(args)
    if excluded:
        y.filter_ids([iid for iid in y.ids if iid not in excluded])

    def vcf_samples(resolved, available):
        return family_vcf_samples(resolved, available, ids=y.ids, pedigree=ped,
                                  sib=hybrid or args.fit_sib or args.sib_diff or args.robust or args.imp is None)

    vcf_output = 'phased' if require_phased else 'auto' if auto_observed or args.robust else 'bed'
    with genotype_inputs(args, output=vcf_output,
                         vcf_samples=vcf_samples) as resolved, worker_environment(threads):
        _main(resolved, cpus, threads, ped, y, auto_observed=auto_observed)


def _main(args, cpus, threads, ped, y, *, auto_observed=False):
    import os
    import time
    import numpy as np
    from numba import set_num_threads
    from numba import config as numba_config
    import snipar.read as read
    import snipar.slmm as slmm
    from snipar.gwas import _fit_model, process_chromosome
    from snipar.resources import limit_native_threads
    from snipar.preprocess import remove_sibs
    from snipar.utilities import parse_obsfiles, parse_filelist, make_id_dict
    # Check if mutually incompatible design arguments supplied
    if int(args.robust) + int(args.sib_diff) + int(args.impute_unrel) > 1:
        raise argparse.ArgumentTypeError('Only supply one of --robust, --sib_diff and --impute_unrel.')
    if (args.robust or args.sib_diff or args.impute_unrel) and args.fit_sib:
        raise argparse.ArgumentTypeError('Cannot fit sib IGE with --robust, --sib_diff or --impute_unrel.')
    if (args.sib_diff or args.robust) and args.parsum:
        raise argparse.ArgumentTypeError('--parsum is ignored with --sib_diff and --robust estimator.')
    # Check if GRM provided
    if args.grm is None and args.grmgz is None:
        print('No GRM provided.')
        args.no_grm_var = True
    else:
        args.no_grm_var = False
        if args.grm:
            if os.path.exists(args.grm):
                print('Using pairwise relationships from: '+args.grm+' for GRM variance component')
            else:
                raise argparse.ArgumentTypeError('GRM not found.')
        elif args.grmgz:
            if os.path.exists(args.grmgz+'.grm.gz'):
                print('Using: '+args.grmgz+' for GRM variance component')
            else:
                raise argparse.ArgumentTypeError('GRM file not found.')
    # Check if fitting sibling variance component
    if args.no_sib_var:
        if args.no_grm_var:
            raise argparse.ArgumentTypeError('Need to fit at least one of sibling and GRM variance components.')
        else:
            print('Fitting GRM and residual variance components. Note this may result in statistically inefficient direct genetic effect estimates. It is advised to fit the sibling variance component.')
    elif args.no_grm_var:
        print('Fitting sibling and residual variance components')
    else:
        print('Fitting sibling, GRM, and residual variance components')
    set_num_threads(min(threads, numba_config.NUMBA_NUM_THREADS))
    print(f'GWAS worker limit: {cpus} with up to {threads} native threads each')
    # Print where output written to
    if args.out == './':
        print(f'Output will be written to chr_@')
    elif '@' in args.out:
        print(f'Output will be written to {args.out}')
    else:
        print(f'Output will be written to {args.out}_chr_@')
    # Check arguments
    if args.bed is None and args.bgen is None:
        raise(ValueError('Must provide one of --bedfiles and --bgenfiles'))
    if args.bed is not None and args.bgen is not None:
        raise(ValueError('Both bed files and bgen files provided. Please provide only one'))
    # Find observed and imputed files
    hybrid = getattr(args, 'hybrid', False)
    observed_robust = hybrid or (args.robust and args.imp is None)
    if hybrid:
        bgenfiles, pargts_list, chroms = _hybrid_files(args)
        bedfiles = [None] * len(chroms)
    elif args.imp is None:
        print("No imputation provided.")
        if observed_robust and args.bgen is None:
            raise ValueError('Observed-only --robust requires phased BGEN or VCF. For unphased input, '
                             'supply --imp or omit --robust for the default trio and sibling analysis.')
        if args.bed is not None:
            bedfiles, chroms = parse_obsfiles(args.bed, 'bed', chromosomes=args.chr_range)
            bgenfiles = [None for x in range(chroms.shape[0])]
        elif args.bgen is not None:
            bgenfiles, chroms = parse_obsfiles(args.bgen, 'bgen', chromosomes=args.chr_range)
            bedfiles = [None for x in range(chroms.shape[0])]
        pargts_list = [None for x in range(chroms.shape[0])]
    else:
        if args.bed is not None:
            bedfiles, pargts_list, chroms = parse_filelist(args.bed, args.imp, 'bed', chromosomes=args.chr_range)
            bgenfiles = [None for x in range(chroms.shape[0])]
        elif args.bgen is not None:
            bgenfiles, pargts_list, chroms = parse_filelist(args.bgen, args.imp, 'bgen', chromosomes=args.chr_range)
            bedfiles = [None for x in range(chroms.shape[0])]
    if chroms.shape[0]==0:
        raise(ValueError('No input genotype files found'))
    if (auto_observed or observed_robust) and args.bgen is not None:
        # VCF preparation has already checked phase on the retained genotypes.
        phased = True
        if getattr(args, 'vcf', None) is None:
            from snipar.read.bgen import all_variants_phased
            from snipar.utilities import open_bgen

            for path in bgenfiles:
                with open_bgen(path) as reader:
                    if not all_variants_phased(reader):
                        phased = False
                        break
        if observed_robust and not phased:
            mode = '--hybrid' if hybrid else 'Observed-only --robust'
            raise ValueError(f'{mode} requires phased BGEN or VCF on every chromosome.')
        observed_robust = phased
    if ped is not None and (getattr(args, 'vcf', None) is None or (auto_observed and not observed_robust)):
        # VCF sample selection has already grouped its pedigree. Only regroup
        # that input if automatic staging selected dosages and the legacy cohort.
        from snipar.pedigree import get_sibpairs_from_ped
        _, ped = get_sibpairs_from_ped(ped, return_pairs=False, retain_incomplete=observed_robust)
    if auto_observed and not observed_robust:
        _reject_transmission_options(args)
    robust = args.robust or observed_robust
    trios_sibs = args.imp is None and not (args.sib_diff or args.fit_sib or robust)
    def pedigree_for(index):
        # Read at most one chromosome's pedigree at a time.
        if args.imp is None or hybrid:
            return ped, None
        return read.build_ped_from_par_gts(pargts_list[index])
    if hybrid:
        print('== Hybrid robust DGE: phased family contrasts below three genotyped full siblings, '
              'imputed parental contrasts in larger sibships.')
    elif observed_robust:
        print('== Observed-only robust DGE from trios, siblings and parent–offspring duos.')
    elif args.robust:
        print('== The robust estimator will be used.')
    elif args.sib_diff:
        print('== The sib-difference estimator will be used.')
    elif args.impute_unrel:
        print('== The unified estimator will be used.')
    elif trios_sibs:
        print('== Meta-analyzing trios and siblings using genetic differences between siblings.')
    else:
        print('== The Young estimator will be used.')

    observed_files = bedfiles if args.bed is not None else bgenfiles
    ids = read._exclude_duplicate_twins(y.ids, args.grm)
    for index, observed in enumerate(observed_files):
        chromosome_ped, imp_fams = pedigree_for(index)
        if observed_robust:
            ids, fam_labels = read.get_ids_with_observed_robust(observed, chromosome_ped, ids)
        elif args.sib_diff:
            ids, fam_labels = read.get_ids_with_sibs(observed, chromosome_ped, ids)
        elif trios_sibs and not args.impute_unrel:
            ids, fam_labels, _ = read.get_ids_with_trios_sibs(observed, chromosome_ped, ids)
        else:
            if trios_sibs:
                ids = remove_sibs(chromosome_ped, observed, ids)
            ids, fam_labels = read.get_ids_with_par(observed, chromosome_ped, imp_fams, ids,
                                                     sib=args.fit_sib, include_unrel=args.impute_unrel)
    del chromosome_ped, imp_fams
    trios_sibs = trios_sibs and not args.impute_unrel
    print(f'Using {len(ids)} individuals eligible on all chromosomes.')
    if observed_robust and len(ids) == 0:
        mode = '--hybrid' if hybrid else 'Observed-only --robust'
        raise ValueError(f'{mode} found no phenotyped offspring with a genotyped full sibling or parent on all chromosomes.')
    # Read GRM if provided 
    if args.grm is not None:
        id_dict = make_id_dict(ids)
        grm_data, grm_row_ind, grm_col_ind = slmm.build_ibdrel_arr(
            args.grm, id_dict=id_dict, keep=ids, thres=args.sparse_thresh)
    elif args.grmgz is not None:
        ids, fam_labels = slmm.match_grm_ids(
            ids, fam_labels, grm_path=args.grmgz, grm_source='gcta')
        id_dict = make_id_dict(ids)
        grm_data, grm_row_ind, grm_col_ind = slmm.build_grm_arr(
            args.grmgz, id_dict=id_dict, thres=args.sparse_thresh)
    y.filter_ids(ids)
    covariates = None
    if args.covar is not None:
        print('Reading covariates')
        covariates = read.phenotype.read_covariates(args.covar, pheno_ids=y.ids, missing_char=args.missing_char)
        covariates.filter_ids(y.ids)
        if observed_robust:
            # Use the same scaled columns in the null and SNP models. Each
            # design additionally selects its independent nuisance directions.
            covariates.gts.data[:] = slmm.center_scale_robust_covariates(covariates.gts.data)

    family_only = args.no_grm_var and not args.no_sib_var
    varcomp_lst = () if args.no_grm_var else ((grm_data, grm_row_ind, grm_col_ind),)
    if not family_only and not args.no_sib_var:
        varcomp_lst += (slmm.build_sib_arr(fam_labels),)
    family_labels = fam_labels if family_only else None
    if args.vc_list is not None:
        sigmas = tuple(args.vc_list)
        if len(sigmas) != len(varcomp_lst) + 1 + family_only:
            raise ValueError(f'Supplied varcomps length {len(sigmas)} does not match the number of variance components.')
        if not all(np.isfinite(value) and value >= 0 for value in sigmas):
            raise ValueError('Variance components must be finite and nonnegative.')
        print('Variance components supplied.')
    else:
        # Fit the null on the same ordered cohort used for SNP regressions.
        model = slmm.LinearMixedModel(y.gts.data.reshape(-1), varcomp_arr_lst=varcomp_lst,
                                     covar_X=None if covariates is None else covariates.gts.data,
                                     add_intercept=covariates is not None, drop_collinear_covariates=True,
                                     family_labels=fam_labels if family_only else None)
        print('Optimizing variance components...')
        start = time.perf_counter()
        with limit_native_threads(threads):
            model.scipy_optimize()
        print(f'Time used for variance component estimation: {time.perf_counter() - start:.2f}s')
        sigmas = model.varcomps
        del model
    if args.vc_out:
        np.savetxt(args.vc_out, np.asarray(sigmas))
        print(f'Variance components saved to {args.vc_out}.')
    varcomps = sigmas
    vcomp_index=0
    if not args.no_grm_var:
        print(f'GRM variance component: {varcomps[vcomp_index]:.3f}')
        print(f'Variance explained by GRM: {varcomps[vcomp_index] / np.sum(varcomps) * 100:.1f}%')
        vcomp_index+=1
    if not args.no_sib_var:
        print(f'Sibling variance component: {varcomps[vcomp_index]:.3f}')
        print(f'Variance explained by sibling component: {varcomps[vcomp_index] / np.sum(varcomps) * 100:.1f}%')
    print(f'Total variance: {np.sum(varcomps):.3f}')
    # Print implied sibling correlation
    if args.no_grm_var:
        print(f'Implied sibling correlation: {varcomps[0] / np.sum(varcomps):.3f}')
    elif not args.no_sib_var:
        print(f'Implied sibling correlation: {(0.5*varcomps[0] + varcomps[1]) / np.sum(varcomps):.3f}')
    else:
        print(f'Implied sibling correlation: {0.5*varcomps[0] / np.sum(varcomps):.3f}')
    # Every chromosome uses the same phenotype, covariance and fixed effects.
    # Share one reusable model for in-process SNP regressions.
    inference_model = None
    if cpus == 1 or (family_only and args.bed is not None and not robust and not trios_sibs):
        inference_model = _fit_model(y.gts.data.reshape(-1), varcomp_lst, sigmas,
                                     None if covariates is None else covariates.gts.data,
                                     family_labels, False)
    ######### Process chromosomes ###########
    start = time.time()
    for i in range(chroms.shape[0]):
        if args.bed is not None:
            print('Observed genotypes file: '+bedfiles[i])
        if args.bgen is not None:
            print('Observed genotypes file: '+bgenfiles[i])
        if args.imp is not None:
            print('Imputed genotypes file: '+pargts_list[i])
        if chroms.shape[0]>1:
            print('Estimating SNP effects for chromosome '+str(chroms[i]))
        else:
            print('Estimating SNP effects')
        chromosome_ped, imp_fams = pedigree_for(i)
        process_chromosome(chroms[i], y, varcomp_lst,
                           chromosome_ped, imp_fams, sigmas, args.out, covariates,
                           bedfile=bedfiles[i], bgenfile=bgenfiles[i],
                           par_gts_f=pargts_list[i], fit_sib=args.fit_sib, sib_diff=args.sib_diff, parsum=args.parsum, standard_gwas=False,
                           impute_unrel=args.impute_unrel, robust=robust, trios_sibs=trios_sibs,
                           max_missing=args.max_missing, min_maf=args.min_maf,  
                           no_hdf5_out=args.no_hdf5_out, no_txt_out=False, cpus=cpus, add_jitter=False,
                           batch_size=args.batch_size, threads=threads, family_labels=family_labels,
                           inference_model=inference_model, mapfile=getattr(args, 'parent_origin_map', None),
                           sibling_transmissions=not getattr(args, 'no_sibling_transmissions', False),
                           sibling_transmission_model=getattr(args, 'sibling_transmission_model', None) or 'joint',
                           hybrid=hybrid,
                           chromosome_fallback=(args.chr_range[0] if args.chr_range is not None
                                                and len(args.chr_range) == 1 else None))
        del chromosome_ped, imp_fams
    print(f'Time used: {time.time() - start:.2f}s')

if __name__ == "__main__":
    args = parser.parse_args()
    main(args)
