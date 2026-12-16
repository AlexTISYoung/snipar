#!/usr/bin/env python
"""Infers direct effects, non-transmitted coefficients (NTCs), and population effects of a PGS on a phenotype.

Compute scores from observed genotypes, observed or imputed parental genotypes,
and a SNP weights file. Alternatively, analyse a precomputed PGS file with a
phenotype file. With observed genotypes alone, the default fits the robust
family designs for phased or unphased input. With imputed genotypes, the
default fits one- and two-generation models on the same sample and reports
the direct/population coefficient ratio with its standard error.

**Usage**

    ``pgs.py direct --pgs direct.pgs.txt --phenofile phenotype.txt``

    ``pgs.py study --robust --weights loadings.txt --beta_col PC1 PC2 --pedigree ped.txt --vcf phased.vcf.gz``

    ``pgs.py study --robust --weights ref.eigenvec.allele --plink-freq ref.afreq --beta_col PC1 PC2 --pedigree ped.txt --vcf phased.vcf.gz``

    With several weight columns or repeated ``--weights``, each score gets its own
    prefix, for example ``study.PC1`` and ``study.PC2``. The scores share genotype
    reads and parent-of-origin inference. A supplied phenotype is fitted separately
    for each score. Use ``pgs.py --transmission --help`` for local ancestry.

Args:
@parser@

Results:
    ``OUT.pgs.txt``
        When computing scores, the table records each individual's PGS and their parents' scores.
        It also includes sibling scores with ``--fit_sib`` and grandparental scores with ``--grandpar``.
        Robust scores include the sibship mean and, with phase, transmitted paternal and maternal haplotype scores.
        For GRDR the shared columns use the same markers across a family. Include A1_FREQ
        in the weights for reference centering and loading-based coverage. Supply one file
        per projected PC to snipar-rdr joint12 --pc-scores.

    ``OUT.effects.txt``
        With a phenotype file, the columns ``statistic``, ``est``, and ``SE`` report the requested
        models' coefficients, including ``1.proband`` and ``2.proband``. When both models are fitted,
        ``direct_population_ratio`` gives their paired direct/population ratio and its delta-method SE.
        Assortative-mating-adjusted estimates, when requested, use ``am_adj.<parameter>`` rows.
        Robust analysis reports ``robust.direct``, the individual design coefficients,
        and paternal and maternal NTCs from genotyped trios.

    ``OUT.N.vcov.txt``, ``OUT.1_2.cross_vcov.txt``
        Each fitted generation model ``N`` has a coefficient sampling covariance matrix. A paired
        fit also writes the cross-model covariance, with one-generation terms in rows and
        two-generation terms in columns.

    ``OUT.robust.designs.txt``, ``OUT.robust.vcov.txt``
        Robust analysis reports the sample, fit status and meta-analysis weight for each family design,
        and the cross-design covariance of the direct-effect estimates.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import snipar.pgs as pgs
import snipar.read as read
from snipar.docgen import get_parser_doc
from snipar.map import GeneticMap, add_map_argument
from snipar.utilities import parse_filelist, parse_obsfiles
from snipar.numrange import parseNumRange, NumRangeAction
from numba import set_num_threads
from numba import config as numba_config
from snipar.resources import available_cpus
from snipar.genotype_cli import (add_analysis_pedigree_options, add_vcf_options, family_vcf_samples,
                                 genotype_inputs, load_analysis_pedigree, read_id_list)


class _WeightFiles(argparse.Action):
    """Keep the single-file parser contract and collect repeated --weights options."""

    def __call__(self, parser, namespace, values, option_string=None):
        paths = getattr(namespace, self.dest, None)
        if paths is None:
            paths = values
        elif isinstance(paths, str):
            paths = [paths, values]
        else:
            paths.append(values)
        setattr(namespace, self.dest, paths)


######### Command line arguments #########
parser = argparse.ArgumentParser(
    epilog="Use pgs.py --transmission --help to score local ancestry, "
           "or use --robust with PC allele weights for snipar-rdr joint12 --pc-scores.")
parser.add_argument('out',type=str,help='Prefix for computed PGS file and/or regression results files')
parser.add_argument('--bgen',
                    type=str, help='Prefix of phased or unphased .bgen genotypes. Use @ to substitute chromosome numbers.')
parser.add_argument('--bed',
                    type=str,help='Address of the unphased genotypes in .bed format. If there is a @ in the address, @ is replaced by the chromosome numbers in the range of chr_range for each chromosome (chr_range is an optional parameters for this script).')
parser.add_argument('--imp', type=str, help='Address of hdf5 files with imputed parental genotypes (without .hdf5 suffix). If there is a @ in the address, @ is replaced by the chromosome numbers in the range of chr_range (chr_range is an optional parameters for this script).', default = None)
parser.add_argument('--chr_range',
                    type=parseNumRange,
                    nargs='*',
                    action=NumRangeAction,
                    help='Chromosomes for score computation. Supply ranges in x-y format or individual chromosome numbers.', default=None)
add_analysis_pedigree_options(parser)
parser.add_argument('--keep', type=Path, help='Keep proband IIDs listed one per line, without a header, '
                                             'for scoring and regression. Required relatives can contribute genotypes.')
score_input = parser.add_mutually_exclusive_group(required=True)
score_input.add_argument('--weights', type=str, action=_WeightFiles, metavar='FILE',
                         help='Allele weights. Repeat for robust scores in separate files. '
                              'Each filename supplies the score name.')
parser.add_argument('--plink-freq', type=Path, metavar='FILE',
                    help='PLINK 2 .afreq from the PCA reference. Read --weights as PLINK 2 --pca allele-wts '
                         'and convert both allele rows per SNP to robust dosage weights. Select PCs '
                         'with --beta_col PC1 PC2 ...')
parser.add_argument('--SNP',type=str,help='Name of column in weights file with SNP IDs',default='SNP')
parser.add_argument('--beta_col', type=str, nargs='+', metavar='COLUMN', default='b',
                    help='Allele weight column. Provide several names to compute robust scores '
                         'from one table with shared genotype reads and parental origin inference.')
parser.add_argument('--A1',type=str,help='Name of column with allele beta/weights are given with respect to',default='A1')
parser.add_argument('--A2',type=str,help='Name of column with alternative allele',default='A2')
parser.add_argument('--sep',type=str,help='Column separator in weights file (default: whitespace).',default=None)
parser.add_argument('--phenofile',type=str,help='Location of the phenotype file',default = None)
score_input.add_argument('--pgs', type=str, help='Location of the pre-computed PGS file', default=None)
parser.add_argument('--covar',type=str,help='Path to file with covariates: plain text file with columns FID, IID, covar1, covar2, ..', default=None)
parser.add_argument('--robust', action='store_true',
                    help='Use the robust family designs. Enabled by default with observed genotypes and no --imp.')
origin_input = parser.add_mutually_exclusive_group()
origin_input.add_argument('--parent-origin', metavar='FILE',
                          help='Use paternal-first, maternal-second offspring haplotypes from family.py. '
                               'Supply the .bgen, .vcf or .vcf.gz file alongside observed genotypes. Use @ for chromosomes.')
add_map_argument(origin_input)
parser.add_argument('--fit_sib', action='store_true', default=False, help='Fit indirect effects from siblings')
parser.add_argument('--parsum',action='store_true',default = False, help='Use the sum of maternal and paternal PGS in the regression (useful when imputed from sibling data alone)')
parser.add_argument('--grandpar',action='store_true',default=False,help='Calculate imputed/observed grandparental PGS for individuals with both parents genotyped')
parser.add_argument('--gparsum',action='store_true',default = False, help='Use the sum of maternal grandparents and the sum of paternal grandparents in the regression (useful when no grandparents genotyped)')
parser.add_argument('--gen_models',
                    type=parseNumRange,
                    nargs='*',
                    action=NumRangeAction,
                    help='Explicitly fit generation models, for example 1-3. Model 3 includes parental and grandparental scores. '
                         'The default with --imp is models 1 and 2.')
parser.add_argument('--h2f',type=str,help='Provide heritability estimate in form h2f,h2f_SE (e.g. 0.5,0.01) from MZ-DZ comparison, RDR, or sibling realized relatedness. If provided when also fitting 2 generation model, will adjust results for assortative mating assuming equilibrium.',default=None)
parser.add_argument('--rk',type=str,help='Provide estimate of the correlation between parents PGIs in the form rk,rk_SE (e.g 0.1,0.01). If provided with h2f, will use for adjusting estimates for assortative mating.',default=None)
parser.add_argument('--bpg',action='store_true', default=False, help='Restrict sample to those with both parents genotyped')    
parser.add_argument('--pheno', '--phen', dest='phen',type=str,help='Name of the phenotype to be analysed — case sensitive. Default uses first phenotype in file.', default=None)
parser.add_argument('--phen_index',type=int,help='If the phenotype file contains multiple phenotypes, which phenotype should be analysed (default 1, first)',
                    default=1)
parser.add_argument('--grm', type=str, help='Path to GRM file giving pairwise relatednsss information. Designed to work with KING IBD segment inference output (.seg file).', default=None)
parser.add_argument('--sparse_thresh', type=float,
                help='Threshold of GRM/IBD sparsity', default=0.05)
parser.add_argument('--scale_phen',action='store_true',help='Scale the phenotype to have variance 1',default=False)
parser.add_argument('--scale_pgs',action='store_true',help='Scale the PGS to have variance 1 among the phenotyped individuals',default=False)
parser.add_argument('--compute_controls', action='store_true', default=False,
                    help='Compute PGS for control families (default False)')
parser.add_argument('--missing_char',type=str,help='Missing value string in phenotype file (default NA)',default='NA')
parser.add_argument('--no_am_adj',action='store_true',help='Do not adjust imputed parental PGSs for assortative mating',default=False)
parser.add_argument('--force_am_adj',action='store_true',help='Currently has no effect; the assortative mating score adjustment still requires an estimated correlation divided by its SE greater than 1.5.',default=False)
parser.add_argument('--threads',type=int,help='Number of threads to use',default=1)
parser.add_argument('--batch_size',type=int,help='Maximum SNPs per batch (default 10000). Reduced automatically when available memory is lower.',default=10000)
add_vcf_options(parser, bgen_quality=True)
__doc__ = __doc__.replace("@parser@", get_parser_doc(parser))


def _weight_label(filename):
    """Derive a score's output name from its weights filename."""
    name = Path(filename).name.removesuffix('.gz')
    for suffix in ('.weights.txt', '.weights.tsv', '.weights', '.txt', '.tsv'):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def _read_score_weights(args, *, robust=False):
    """Return a single score for generation models, or robust scores keyed by output prefix."""
    paths = args.weights if isinstance(args.weights, list) else [args.weights]
    columns = [args.beta_col] if isinstance(args.beta_col, str) else args.beta_col
    if len(paths) > 1 and len(columns) > 1:
        raise ValueError('Use one --weights file with several --beta_col names or repeat --weights with one column')
    if len(paths) > 1 or len(columns) > 1:
        if not robust:
            raise ValueError('Multiple scores require robust scoring with --weights')
        labels = [_weight_label(path) for path in paths] if len(paths) > 1 else columns
        if any(not re.fullmatch(r'[\w-][\w.-]*', label) for label in labels):
            raise ValueError('Use score names with letters, digits, underscores, dots or hyphens and no leading dot')
        if len({label.casefold() for label in labels}) != len(labels):
            raise ValueError('Multiple scores require distinct weight filenames or column names')
        prefixes = [f'{args.out}.{label}' for label in labels]
    else:
        prefixes = [args.out]

    if getattr(args, 'plink_freq', None) is not None:
        if not robust or len(paths) != 1:
            raise ValueError('--plink-freq requires robust scoring with one --weights file')
        if (args.SNP, args.A1, args.A2) != ('SNP', 'A1', 'A2'):
            raise ValueError('--plink-freq uses PLINK 2 columns ID, REF, ALT and A1. Omit --SNP, --A1 and --A2.')
        if isinstance(args.beta_col, str):
            raise ValueError('Select PLINK PCA loadings with --beta_col PC1 PC2 ...')
        panel = pgs.read_plink_pca_weights(paths[0], args.plink_freq, columns, sep=args.sep)
    else:
        panel = []
        for path in paths:
            panel.extend(pgs.read_weight_columns(path, columns, SNP=args.SNP, A1=args.A1, A2=args.A2,
                                                 sep=args.sep, read_frequency=robust))
    for prefix, weights in zip(prefixes, panel):
        weights.remove_zeros()
        if not len(weights.weights):
            raise ValueError(f'No nonzero SNP weights for {prefix}')
    return dict(zip(prefixes, panel)) if robust else panel[0]


def _explicit_generation_model(args):
    return (args.gen_models is not None or args.fit_sib or args.parsum or args.grandpar
            or args.gparsum or args.compute_controls or args.h2f is not None or args.rk is not None)


def main(args):
    explicit_robust = getattr(args, 'robust', False)
    generation_model = _explicit_generation_model(args)
    robust = explicit_robust or (args.weights is not None and args.imp is None and not generation_model)
    if getattr(args, 'plink_freq', None) is not None and args.weights is None:
        raise ValueError('--plink-freq requires --weights with PLINK 2 allele loadings')
    if args.weights is None and isinstance(args.beta_col, list) and len(args.beta_col) > 1:
        raise ValueError('Multiple weight columns require --weights')
    supplied_origin = getattr(args, 'parent_origin', None) or getattr(args, 'map', None)
    if supplied_origin and (not robust or args.weights is None):
        raise ValueError('Parent-of-origin options require robust scoring with --weights')
    if robust:
        if generation_model:
            raise ValueError('--robust defines its own models and cannot be combined with --gen_models, --fit_sib, '
                             '--parsum, --grandpar, --gparsum, --compute_controls, --h2f, or --rk')
    ped, _ = load_analysis_pedigree(args)
    ids = None
    if getattr(args, 'keep', None) is not None:
        ids = sorted(read_id_list(args.keep))
        if not ids:
            raise ValueError('--keep file contains no proband IDs')
    weights = None
    if getattr(args, 'vcf', None) is not None:
        if args.weights is None:
            raise ValueError('--vcf requires --weights when computing a PGS')
        weights = _read_score_weights(args, robust=robust)

    expand_ids = pgs.grandparent_score_ids if ids is not None and args.grandpar else None

    def vcf_samples(args, available_ids):
        return family_vcf_samples(args, available_ids, ids=ids, pedigree=ped, sib=args.fit_sib or robust,
                                  compute_controls=args.compute_controls, expand_ids=expand_ids)

    # Unweighted variants can supply phase evidence for the robust duo HMM.
    variants = None if weights is None or robust else weights.snp_dict
    with genotype_inputs(args, output='auto' if robust else 'bed', variant_ids=variants,
                         vcf_samples=vcf_samples) as resolved:
        return _main(resolved, weights, ped, ids=ids, robust=robust)


def _compute_robust(args, weights, pedigree, ids, threads):
    from snipar.pgs_family_scores import add_robust_scores, all_bgen_phased, compute_robust_panel

    if (args.bed is None) == (args.bgen is None):
        raise ValueError('Provide one observed genotype input to compute robust PGS')
    if args.batch_size is not None and args.batch_size < 1:
        raise ValueError('PGS batch size must be positive')
    kind = 'bed' if args.bed is not None else 'bgen'
    genotypes = getattr(args, kind).removesuffix('.' + kind)
    weights = _read_score_weights(args, robust=True) if weights is None else weights
    if args.imp is None:
        files, chromosomes = parse_obsfiles(genotypes, kind, chromosomes=args.chr_range)
        imputed = [None] * len(files)
    else:
        files, imputed, chromosomes = parse_filelist(genotypes, args.imp, kind, chromosomes=args.chr_range)

    parent_origin = getattr(args, 'parent_origin', None)
    # Explicit --robust with --imp retains the four-design workflow. With
    # observed input alone, use transmission designs only with phase or labels.
    phased = args.imp is not None or parent_origin is not None or (kind == 'bgen' and all_bgen_phased(files))
    genetic_map = GeneticMap(getattr(args, 'map', None))
    panel = list(weights.values())
    totals = [None] * len(panel)
    seen = [np.zeros(len(axis.weights), dtype=bool) for axis in panel]
    for path, imputed_path, chromosome in zip(files, imputed, chromosomes):
        current_pedigree = pedigree if pedigree is not None else read.build_ped_from_par_gts(imputed_path)[0]
        scores = compute_robust_panel(
            panel, current_pedigree, **{kind + 'file': path}, ids=ids,
            parent_origin=parent_origin,
            parent_origin_map=genetic_map,
            chromosome=chromosome, batch_size=args.batch_size, num_threads=threads, phased=phased, seen=seen,
        )
        for axis, score in enumerate(scores):
            if score is not None:
                previous = totals[axis]
                totals[axis] = score if previous is None else add_robust_scores(previous, score)
    missing = [prefix for prefix, score in zip(weights, totals) if score is None]
    if missing:
        raise ValueError('No weighted SNPs with matching alleles in the genotype inputs for ' + ', '.join(missing))
    return dict(zip(weights, totals)), phased


def _main(args, weights, ped, *, ids=None, robust=False):
    """"Calling this function with args is equivalent to running this script from commandline with the same arguments.
    Args:
        args: list
            list of all the desired options and arguments. The possible values are all the values you can pass this script from commandline.
    """
    # Set number of threads
    if args.threads is not None:
        num_threads = min(args.threads, numba_config.NUMBA_NUM_THREADS, available_cpus())
    else:
        num_threads = min(numba_config.NUMBA_NUM_THREADS, available_cpus())
    set_num_threads(num_threads)
    print('Number of threads: '+str(num_threads))
    if args.compute_controls and (args.imp is None or args.phenofile is not None):
        raise ValueError('Use --compute_controls with imputed genotypes and analyse the resulting PGS files separately')
    phased = False
    if robust and args.weights is not None:
        scores, phased = _compute_robust(args, weights, ped, ids, num_threads)
        for prefix, pg in scores.items():
            # GRDR fields always retain the supplied weight scale.
            pg.write(prefix + '.pgs.txt', scale=args.scale_pgs, return_array=False, missing='NA',
                     extra_fields=pg.shared.fields(pg.par_status, phased))
        if args.phenofile is None:
            return None
        results = {prefix: _fit(args, pg, ids, robust, phased, prefix) for prefix, pg in scores.items()}
        return results[args.out] if len(results) == 1 else results
    elif args.weights is not None:
        if args.bed is None and args.bgen is None:
            raise ValueError('Weights provided but no observed genotypes provided')
        if args.bed is not None and args.bgen is not None:
            raise ValueError('Provide only one of --bedfiles and --bgenfiles')
        p = _read_score_weights(args) if weights is None else weights

        ###### Compute PGS ########
        # Find observed and imputed files
        if args.imp is None:
            print('Warning: no imputed parental genotypes provided. Will compute PGS only for individuals with both parents genotyped.')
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
        print('Computing PGS')
        pg = None
        for bedfile, bgenfile, imputed in zip(bedfiles, bgenfiles, pargts_list):
            print('Observed genotypes file:', bedfile if bedfile is not None else bgenfile)
            if imputed is not None:
                print('Imputed genotypes file:', imputed)
            score_ids = ids
            if ids is not None and args.grandpar:
                score_pedigree = ped if ped is not None else read.build_ped_from_par_gts(imputed)[0]
                score_ids = pgs.grandparent_score_ids(score_pedigree, ids)
            scores = pgs.compute(p, bedfile=bedfile, bgenfile=bgenfile, par_gts_f=imputed, ped=ped,
                                 sib=args.fit_sib, compute_controls=args.compute_controls,
                                 batch_size=args.batch_size, num_threads=num_threads, ids=score_ids)
            if scores is not None:
                if pg is None:
                    pg = scores
                elif args.compute_controls:
                    pg = [total.add(part) for total, part in zip(pg, scores)]
                else:
                    pg = pg.add(scores)
        if pg is None:
            raise ValueError('No weighted SNPs with matching alleles in the genotype inputs')
        print('PGS computed')
        ####### Assortative mating adjustment #######
        if not args.no_am_adj:
            if args.compute_controls:
                r_am, r_am_se = pg[0].am_adj()
            else:
                r_am, r_am_se = pg.am_adj()
        else:
            r_am = 0
        ####### Compute grandparental PGSs #######
        if args.grandpar:
            primary = pg[0] if args.compute_controls else pg
            primary.compute_grandpar(r_am)
            if ids is not None:
                for scores in pg if args.compute_controls else (pg,):
                    scores.filter_ids(scores.ids[np.isin(scores.ids, ids)])
        ####### Write PGS to file ########
        if args.compute_controls:
            pg[0].write(args.out + '.pgs.txt', scale=args.scale_pgs, return_array=False)
            pg[1].write(args.out + '.pgs.control_paternal.txt', scale=args.scale_pgs, return_array=False)
            pg[2].write(args.out + '.pgs.control_maternal.txt', scale=args.scale_pgs, return_array=False)
            pg[3].write(args.out + '.pgs.control_sibling.txt', scale=args.scale_pgs, return_array=False)
        else:
            pg.write(args.out + '.pgs.txt', scale=args.scale_pgs, return_array=False)
    elif args.pgs is not None:
        if args.phenofile is None:
            raise ValueError('Pre-computed PGS provided but no phenotype provided')
        print('Reading PGS from '+args.pgs)
        pg = pgs.read_pgs(args.pgs)
        from snipar.pgs_family_scores import DIPLOID_SCORE_COLUMNS, HAPLOTYPE_SCORE_COLUMNS

        family_scores = pg.par_status is not None and set(DIPLOID_SCORE_COLUMNS).issubset(pg.sid_dict)
        robust = robust or (family_scores and not _explicit_generation_model(args))
        if robust:
            if not family_scores:
                raise ValueError('Robust PGS requires parental IDs and the proband, sibship, paternal and maternal scores')
            haplotypes = set(HAPLOTYPE_SCORE_COLUMNS).intersection(pg.sid_dict)
            if len(haplotypes) == 1:
                raise ValueError('Provide both transmitted-haplotype score columns or omit both for unphased PGS')
            phased = bool(haplotypes)
        if ids is not None:
            pg.filter_ids(pg.ids[np.isin(pg.ids, ids)])
    else:
        raise ValueError('Weights or PGS must be provided')
    return _fit(args, pg, ids, robust, phased, args.out)


def _fit(args, pg, ids, robust, phased, outprefix):
    if args.phenofile is not None:
        if not robust and not args.parsum and 'parental' in pg.sid and 'paternal' not in pg.sid:
            print('Using the parental sum because separate paternal and maternal scores are unavailable')
            args.parsum = True
        print('Fitting PGS for '+str(args.phenofile))
        # Read phenotype
        y = read.phenotype.read_phenotype(args.phenofile, column=args.phen, column_index=args.phen_index, na_values=args.missing_char)
        print('Number of non-missing phenotype observations: ' + str(y.shape[0]))
        if ids is not None:
            y.filter_ids(y.ids[np.isin(y.ids, pg.ids)])
        if args.covar is not None:
            print('Reading covariates')
            covariates = read.phenotype.read_covariates(args.covar, pheno_ids=y.ids, missing_char=args.missing_char)
            # Match to pheno ids
            covariates.filter_ids(y.ids)
        else:
            covariates = None
        # Restrict sample to both parents genotyped
        if args.bpg:
            print('Restricting to individuals with both parents genotyped')
            pg.filter_bpg()
        # Remove individuals without phenotype observations from PGS
        # and match IDs
        pg.filter_ids(y.ids)
        y.filter_ids(pg.ids)
        if covariates is not None:
            covariates.filter_ids(pg.ids)
        print('Sample size of individuals with complete phenotype and PGS observations: '+str(y.shape[0]))
        # Scale
        if args.scale_phen:
            y.scale()
        if args.scale_pgs:
            pg.scale()
        if robust:
            from snipar.pgs_robust import fit_robust_pgs

            return fit_robust_pgs(y, pg, ibdrel_path=args.grm, covariates=covariates,
                                  sparse_thresh=args.sparse_thresh, outprefix=outprefix, phased=phased)
        ## Estimate models, then write one table for this complete invocation.
        model_estimates = {}
        ratio = None
        adjusted = None
        gen_models = ('1', '2') if args.gen_models is None else args.gen_models
        paired_models = '1' in gen_models and '2' in gen_models
        if paired_models:
            print('Estimating paired 1- and 2-generation models and direct/population ratio')
            population_fit, direct_fit, ratio = pgs.fit_pgs_model_pair(
                y, pg, ibdrel_path=args.grm, covariates=covariates,
                fit_sib=args.fit_sib, parsum=args.parsum, gparsum=args.gparsum,
                outprefix=outprefix, sparse_thresh=args.sparse_thresh, write_effects=False)
            alpha_1 = population_fit['alpha'], population_fit['cols']
            alpha_2 = direct_fit['alpha'], direct_fit['cols']
            model_estimates.update({1: alpha_1, 2: alpha_2})
        elif '1' in gen_models:
            print('Estimating population effect (1 generation model)')
            alpha_1 = pgs.fit_pgs_model(y, pg, 1, ibdrel_path=args.grm, covariates=covariates, fit_sib=args.fit_sib, parsum=args.parsum, gparsum=args.gparsum, outprefix=outprefix, sparse_thresh=args.sparse_thresh, write_effects=False)
            model_estimates[1] = alpha_1
        if '2' in gen_models:
            if not paired_models:
                print('Estimating direct effect and parental NTCs (2 generation model)')
                alpha_2 = pgs.fit_pgs_model(y, pg, 2, ibdrel_path=args.grm, covariates=covariates, fit_sib=args.fit_sib, parsum=args.parsum, gparsum=args.gparsum, outprefix=outprefix, sparse_thresh=args.sparse_thresh, write_effects=False)
                model_estimates[2] = alpha_2
            if args.h2f is not None:
                print('Adjusting two-generation model results and heritability estimate for assortative mating')
                h2f, h2f_se = pgs.h2f_parse(args.h2f)
                if args.rk is None:
                    adj_estimates, adj_ses = pgs.am_adj_2gen(alpha_2[0], alpha_2[1], h2f, h2f_se, pg=pg, y_std=np.std(y.gts[:,0]), pg_std=np.std(pg.gts[:,np.where(pg.sid=='proband')[0][0]]))
                else:
                    rk, rk_se = pgs.h2f_parse(args.rk)
                    adj_estimates, adj_ses = pgs.am_adj_2gen(alpha_2[0], alpha_2[1], h2f, h2f_se, rk=rk, rk_se=rk_se, y_std=np.std(y.gts[:,0]), pg_std=np.std(pg.gts[:,np.where(pg.sid=='proband')[0][0]]))
                adjusted = adj_estimates, adj_ses
        if '3' in gen_models:
            print('Estimating direct effect and parental IGEs and grandparental coefficients (3 generation model)')
            alpha_3 = pgs.fit_pgs_model(y, pg, 3, ibdrel_path=args.grm, covariates=covariates, fit_sib=args.fit_sib, parsum=args.parsum, gparsum=args.gparsum, outprefix=outprefix, sparse_thresh=args.sparse_thresh, write_effects=False)
            model_estimates[3] = alpha_3
        if model_estimates:
            pgs.write_pgs_effects(outprefix, model_estimates, ratio=ratio, adjusted=adjusted)
    return None


def cli(argv=None):
    """Reserve only the leading option so any existing output prefix still works."""
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "--transmission":
        from snipar.wfadmix.cli import transmission
        return transmission(argv[1:])
    return main(parser.parse_args(argv))


if __name__ == "__main__":
    cli()
