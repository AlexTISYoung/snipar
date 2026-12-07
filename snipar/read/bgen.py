import snipar.preprocess as preprocess
import numpy as np
from snipar.robust_transmissions import read_transmissions
from snipar.gtarray import gtarray
from snipar.utilities import *

from snipar.read.variants import bgen_variant_ids, match_variants


def _match_variants(gts_f, par_gts_f, snp_ids=None, start=0, end=None):
    sid, aliases = bgen_variant_ids(gts_f)
    alleles = np.array([x.split(',') for x in gts_f.allele_ids])
    return match_variants(sid, np.asarray(gts_f.chromosomes), np.asarray(gts_f.positions),
                          alleles, par_gts_f, snp_ids, start, end, aliases)


def match_observed_and_imputed_snps(gts_f, par_gts_f, snp_ids=None, start=0, end=None):
    matched = _match_variants(gts_f, par_gts_f, snp_ids, start, end)
    return matched.with_imputed_mask(par_gts_f['bim_values'].shape[0])


def get_snps(gts_f, snp_ids=None, match=False):
    """
    Used in get_gts_matrix_given_ped to match observed and imputed SNPs and return SNP information on shared SNPs.
    Removes SNPs that have duplicated SNP ids.
    in_obs_sid contains the SNPs in the imputed genotypes that are present in the observed SNPs
    obs_sid_index contains the index in the observed SNPs of the common SNPs
    """
    # Match SNPs from imputed and observed and restrict to those in list
    obs_sid, _ = bgen_variant_ids(gts_f)
    if snp_ids is None:
        snp_ids = obs_sid
    # Get bim info
    alleles = np.array([x.split(',') for x in gts_f.allele_ids])
    pos = np.array(gts_f.positions)
    chromosome = np.array(gts_f.chromosomes)
    # Remove duplicate ids
    if not match: # this will change the ordering of snps, which affects the robust estimator
        unique_snps, snp_indices, snp_counts = np.unique(snp_ids, return_index=True, return_counts=True)
        snp_ids = snp_ids[snp_indices[snp_counts == 1]]
    ## Read and match SNP ids
    obs_sid_dict = make_id_dict(obs_sid)
    in_obs_sid = np.array([x in obs_sid_dict for x in snp_ids])
    if np.sum(in_obs_sid) == 0:
        raise ValueError('No SNPs found in bgen file')
    obs_sid_index = np.array([obs_sid_dict[x] for x in snp_ids[in_obs_sid]])
    sid = obs_sid[obs_sid_index]
    alleles = alleles[obs_sid_index, :]
    chromosome = chromosome[obs_sid_index]
    pos = pos[obs_sid_index]
    return chromosome, sid, pos, alleles, obs_sid_index

def get_gts_matrix_given_ped(ped, imp_fams, bgenfile, par_gts_f=None ,snp_ids=None, ids=None, sib=False, sib_diff=False, parsum=False, start=0, end=None, include_unrel=False, robust=False, trios_sibs=False, match_snp_ids=False, verbose=False, print_sample_info = False, matched_variants=None):
    """
    Used in get_gts_matrix: see get_gts_matrix for documentation
    """
    ### Genotype file ###
    gts_f = open_bgen(bgenfile, verbose=verbose)
    # get ids of genotypes and make dict
    gts_ids = gts_f.samples
    if ids is None:
        ids = gts_ids
    # Get families with imputed parental genotypes
    # if par_gts_f is not None:
    #     imp_fams = convert_str_array(np.array(par_gts_f['families']))
    # else:
    #     imp_fams = None
    if sib_diff:
        # Find ids with sibs
        ids, observed_indices = preprocess.get_indices_given_ped_sibs(ped, gts_ids, ids=ids, verbose=False)
    elif trios_sibs:
        ids, observed_indices, trios_indices, sibs_indices = preprocess.get_indices_given_ped_trios_sibs(ped, gts_ids, ids=ids, verbose=False)
    else:
        # Find ids with observed/imputed parents and indices of those in observed/imputed data
        ids, observed_indices, imp_indices, parcount = preprocess.get_indices_given_ped(ped, gts_ids, imp_fams=imp_fams, ids=ids, 
                                                                                    sib=sib or sib_diff, include_unrel=include_unrel, verbose=print_sample_info) 
        if np.sum(parcount>0)==0 and not parsum:
            if verbose:
                print('No individuals with genotyped parents found. Using sum of imputed maternal and paternal genotypes to prevent collinearity.')
            parsum = True
        elif 100 > np.sum(parcount>0) > 0 and not parsum:
            if verbose:
                print('Warning: low number of individuals with observed parental genotypes. Consider using the --parsum argument to prevent issues due to collinearity.')
    ### Match observed and imputed SNPs ###
    if par_gts_f is not None and not sib_diff:
        if verbose:
            print('Matching observed and imputed SNPs')
        if matched_variants is None:
            matched_variants = _match_variants(gts_f, par_gts_f, snp_ids, start, end)
        chromosome, sid, pos, alleles, allele_flip, imp_columns, obs_sid_index = matched_variants
        # Read imputed parental genotypes
        if verbose:
            print('Reading imputed parental genotypes')
        if imp_indices.size * par_gts_f['imputed_par_gts'].shape[1] < imp_columns.size * imp_fams.size:
            imp_gts = np.array(par_gts_f['imputed_par_gts'][imp_indices, :])
            imp_gts = imp_gts[:,imp_columns]
            if robust:
                num_obs_par_al = np.array(par_gts_f['num_observed_parental_alleles'][imp_indices, :])
                num_obs_par_al = num_obs_par_al[:,imp_columns]
        else:
            imp_gts = np.array(par_gts_f['imputed_par_gts'][:,imp_columns])
            imp_gts = imp_gts[imp_indices,:]
            if robust:
                num_obs_par_al = np.array(par_gts_f['num_observed_parental_alleles'][:,imp_columns])
                num_obs_par_al = num_obs_par_al[imp_indices,:]
        imp_fams = imp_fams[imp_indices]
        # Check for allele flip
        nflip = np.sum(allele_flip)
        if nflip>0:
            if verbose:
                print('Flipping alleles of '+str(nflip)+' SNPs to match observed genotypes')
            imp_gts[:,allele_flip] = 2-imp_gts[:,allele_flip]
    else:
        chromosome, sid, pos, alleles, obs_sid_index = get_snps(gts_f, snp_ids=snp_ids, match=match_snp_ids)
        imp_gts = None
    # Read observed genotypes
    if verbose:
        print('Reading observed genotypes')
    # gts = np.sum(gts_f.read((observed_indices,obs_sid_index), np.float32)[:,:,np.array([0,2])],axis=2)
    probabilities = gts_f.read((None, obs_sid_index), np.float32)[:, :, [0, 2]]
    if robust:
        # Match the hard phased allele calls used by the imputation writer.
        probabilities = np.where(probabilities > 0.99, 1.,
                                 np.where(probabilities < 0.01, 0., np.nan))
    gts = np.sum(probabilities, axis=2)
    del probabilities
    gts_ids_reduced = gts_ids[observed_indices]
    gts_id_dict = make_id_dict(gts_ids_reduced)
    # Find indices in reduced data
    if sib_diff:
        gt_indices, fam_labels = preprocess.find_gts(ids, ped, gts_id_dict)
        par_status = None
    elif trios_sibs:
        # par_status, gt_indices = preprocess.find_trio_gts(ids, ped, gts_id_dict)
        par_status, gt_indices, fam_labels = preprocess.find_par_gts(ids, ped, gts_id_dict)
    else:
        par_status, gt_indices, fam_labels = preprocess.find_par_gts(ids, ped, gts_id_dict, imp_fams=imp_fams)
    if verbose:
        print('Constructing family based genotype matrix')
    ### Make genotype design matrix
    if sib:
        if parsum:
            G = np.zeros((ids.shape[0], 3, gts.shape[1]), dtype=np.float32)
            G[:, np.array([0, 2]), :] = preprocess.make_gts_matrix(gts[observed_indices], par_status, gt_indices, imp_gts=imp_gts, parsum=parsum)
        else:
            G = np.zeros((ids.shape[0],4,gts.shape[1]), dtype=np.float32)
            G[:,np.array([0,2,3]),:] = preprocess.make_gts_matrix(gts[observed_indices], par_status, gt_indices, imp_gts=imp_gts, parsum=parsum)
        # need to use original gts and gts_ids, since some of the sibs might not have phenotypes
        # gts_all = np.sum(gts_f.read((None,obs_sid_index), np.float32)[:,:,np.array([0,2])],axis=2)
        G[:,1,:] = preprocess.get_fam_means(ids, ped, gts, gts_ids, remove_proband=True).gts
    elif sib_diff:
        G = np.full((ids.shape[0], 2, gts.shape[1]), fill_value=-1, dtype=np.float32)
        G[:,0,:] = gts[observed_indices][gt_indices,:]
        # need to use original gts and gts_ids, since some of the sibs might not have phenotypes
        # gts_all = np.sum(gts_f.read((None,obs_sid_index), np.float32)[:,:,np.array([0,2])],axis=2)
        G[:,1,:] = preprocess.get_fam_means(ids, ped, gts, gts_ids, remove_proband=False).gts
    elif trios_sibs:
        # gts_all = np.sum(gts_f.read((None,obs_sid_index), np.float32)[:,:,np.array([0,2])],axis=2)
        # if parsum:
        #     G = np.zeros((ids.shape[0], 2, gts.shape[1]), dtype=np.float32)
        #     if sibs_indices.shape[0] > 0:
        #         G[sibs_indices,1,:] = preprocess.get_fam_means(ids[sibs_indices], ped, gts[observed_indices], gts_ids, remove_proband=False).gts
        # else:
        trios_indices = np.arange(0, trios_indices.shape[0]) # trios are in the upper rows of observed_indices based on construction 
        sibs_indices = trios_indices.shape[0] + np.arange(0, sibs_indices.shape[0])
        G = np.zeros((ids.shape[0],3,gts.shape[1]), dtype=np.float32)
        G[:, :, :] = preprocess.make_gts_matrix(gts[observed_indices], par_status, gt_indices, imp_gts=None, parsum=False)
        if sibs_indices.shape[0] > 0:
            G[sibs_indices,0,:] = gts[observed_indices][sibs_indices,:]
            G[sibs_indices,1,:] = preprocess.get_fam_means(ids[sibs_indices], ped, gts, gts_ids, remove_proband=False).gts
            # if not parsum:
            G[sibs_indices,2,:] = G[sibs_indices,1,:]
    else:
        # G = preprocess.make_gts_matrix(gts, par_status, gt_indices, imp_gts=imp_gts, parsum=parsum)
        G = preprocess.make_gts_matrix(gts[observed_indices], par_status, gt_indices, imp_gts=imp_gts, parsum=parsum)
    del gts
    if imp_gts is not None:
        del imp_gts
    if robust:
        num_obs_par_al = preprocess.make_num_obs_par_al_matrix(num_obs_par_al, par_status, gt_indices, G.shape[0])
        parents = {row[1]: row[2:4] for row in ped}
        parent_ids = [parents[iid][side] if status.sum() == 1 else None
                      for iid, status, side in zip(ids, par_status, np.argmin(par_status, axis=1))]
        calls = read_transmissions(par_gts_f, ids, parent_ids, imp_columns, allele_flip)
        return gtarray(G, ids, sid, alleles=alleles, pos=pos, chrom=chromosome,
                       fams=fam_labels, par_status=par_status, num_obs_par_al=num_obs_par_al,
                       robust_transmissions=calls)
    if trios_sibs:
        G = gtarray(G, ids, sid, alleles=alleles, pos=pos, chrom=chromosome, fams=fam_labels, par_status=par_status)
        G.complete_trios_inds = trios_indices
        G.sibs_inds = sibs_indices
        return G
    return gtarray(G, ids, sid, alleles=alleles, pos=pos, chrom=chromosome, fams=fam_labels, par_status=par_status, ped=ped)

def read_sibs_from_bgen(bgenfile,sibpairs):
    bgen = open_bgen(bgenfile, verbose=True)
    # IIDs
    ids = bgen.samples
    id_dict = make_id_dict(ids)
    # SNP IDs
    snp_ids = np.array(bgen.ids)
    if np.unique(snp_ids).shape[0] == 1:
        snp_ids = np.array(bgen.rsids)
    # Find sibpairs in bed
    in_bgen = np.vstack((np.array([x in id_dict for x in sibpairs[:,0]]),
                        np.array([x in id_dict for x in sibpairs[:, 1]]))).T
    both_in_bgen = np.sum(in_bgen,axis=1)==2
    # Remove pairs without both in bedfile
    if np.sum(both_in_bgen)<sibpairs.shape[0]:
        print(str(sibpairs.shape[0]-np.sum(both_in_bgen))+' sibpairs do not both have genotypes')
        sibpairs = sibpairs[both_in_bgen,:]
    # Find indices of sibpairs
    sibindices = np.sort(np.array([id_dict[x] for x in sibpairs.flatten()]))
    gts = np.zeros((sibindices.shape[0],snp_ids.shape[0]),dtype=np.float32)
    gts[:] = np.sum(bgen.read((sibindices,np.arange(0,snp_ids.shape[0])), np.float32)[:,:,np.array([0,2])],axis=2)
    return gtarray(garray = gts, ids = ids[sibindices], sid = snp_ids, pos = np.array(bgen.positions))

def read_PO_pairs_from_bgen(ped,bgenfile):
    # Read bed
    bgen = open_bgen(bgenfile, verbose=False)
    ids = bgen.samples
    id_dict = make_id_dict(ids)
    # SNP IDs
    snp_ids = np.array(bgen.ids)
    if np.unique(snp_ids).shape[0] == 1:
        snp_ids = np.array(bgen.rsids)
    ## Find parent-offspring pairs
    # genotyped individuals
    genotyped = np.array([x in id_dict for x in ped[:, 1]])
    ped = ped[genotyped, :]
    # with genotyped father
    father_genotyped = np.array([x in id_dict for x in ped[:, 2]])
    # with genotyped mother
    mother_genotyped = np.array([x in id_dict for x in ped[:, 3]])
    # either
    opg = np.logical_or(father_genotyped, mother_genotyped)
    opg_ped = ped[opg, :]
    # number of pairs
    npair = np.sum(father_genotyped) + np.sum(mother_genotyped)
    if npair == 0:
        raise(ValueError('No parent-offspring pairs in  '+str(bgenfile)+' for genotype error probability estimation'))
    print(str(npair)+' parent-offspring pairs found in '+bgenfile)
    if npair*snp_ids.shape[0] < 10**5:
        print('Warning: limited information for estimation of genotyping error probability.')
    ## Read genotypes
    all_ids = np.unique(np.hstack((opg_ped[:, 1],
                                   ped[father_genotyped, 2],
                                   ped[mother_genotyped, 3])))
    all_ids_indices = np.sort(np.array([id_dict[x] for x in all_ids]))
    gts = np.zeros((all_ids_indices.shape[0],snp_ids.shape[0]),dtype=np.float32)
    gts[:] = np.sum(bgen.read((all_ids_indices,np.arange(0,snp_ids.shape[0])), np.float32)[:,:,np.array([0,2])],axis=2)
    #print('Read genotypes from '+str(bgenfile))
    return gtarray(gts,ids = ids[all_ids_indices], sid=snp_ids), opg_ped, npair