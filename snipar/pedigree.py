from itertools import combinations

import numpy as np
import pandas as pd
import logging
from snipar.utilities import make_id_dict

def get_sibpairs_from_ped(ped, *, return_pairs=True, retain_incomplete=False):
    """Normalize family IDs by their observed parent pair, optionally enumerating siblings."""
    ped = np.asarray(ped, dtype=str)
    if retain_incomplete:
        # An unnamed parent cannot establish that two offspring are full siblings.
        # Keep these records for observed parent–offspring and founder genotypes.
        ped = ped[~np.char.startswith(ped[:, 0], '_')]
        incomplete = np.isin(ped[:, 2:4], ('0', 'NA', 'N/A', '.', '')).any(axis=1)
    else:
        valid = (ped[:, 2] != '0') & (ped[:, 3] != '0') & ~np.char.startswith(ped[:, 0], '_')
        ped = ped[valid]
    if not len(ped):
        return None, ped
    # Stable ties retain pedigree order within each sorted parent pair.
    order = np.lexsort((ped[:, 3], ped[:, 2]))
    pairs_of_parents = ped[order, 2:4]
    new_family = np.empty(len(ped), dtype=bool)
    new_family[0] = True
    new_family[1:] = np.any(pairs_of_parents[1:] != pairs_of_parents[:-1], axis=1)
    if retain_incomplete:
        new_family[incomplete[order]] = True
    labels = np.cumsum(new_family) - 1
    width = len(str(labels[-1]))
    if width > ped.dtype.itemsize // 4:
        ped = ped.astype(f'U{width}')
    ped[order, 0] = labels.astype(f'U{width}')
    if not return_pairs:
        return None, ped
    starts = np.flatnonzero(new_family)
    stops = np.append(starts[1:], len(ped))
    pairs = []
    for start, stop in zip(starts, stops):
        if stop - start > 1:
            pairs.extend(combinations(ped[order[start:stop], 1], 2))
    return (np.asarray(pairs, dtype=ped.dtype) if pairs else None), ped

def large_sibship_mask(pedigree, observed_ids, min_sibship_size=3):
    """Select genotyped full siblings in large, incompletely genotyped nuclear families.

    Both parental IDs must be known to establish full sibship. A child's FID
    and phenotype availability do not identify its parents or change its size.
    """
    if min_sibship_size < 2:
        raise ValueError('Minimum genotyped sibship size must be at least two')
    ped = np.asarray(pedigree, dtype=str)
    selected = np.zeros(len(ped), dtype=bool)
    samples = pd.Index(list(observed_ids) if isinstance(observed_ids, (set, frozenset)) else observed_ids)
    child = ~np.char.startswith(ped[:, 0], '_') & pd.Index(ped[:, 1]).isin(samples)
    known = ~np.isin(ped[:, 2:4], ('0', 'NA', 'N/A', '.', '')).any(axis=1)
    typed = pd.Index(ped[:, 2]).isin(samples) & pd.Index(ped[:, 3]).isin(samples)
    rows = np.flatnonzero(child & known & ~typed)
    if len(rows):
        candidates = pd.DataFrame(ped[rows, 1:4], columns=['child', 'father', 'mother'])
        if candidates.child.duplicated().any():
            raise ValueError('Pedigree individual IDs must be unique for selective imputation')
        sizes = candidates.groupby(['father', 'mother'], sort=False).child.transform('size')
        selected[rows] = sizes.to_numpy() >= min_sibship_size
    return selected


class Person:
    """Just a simple data structure representing individuals

    Args:
        id : str
            IID of the individual.
        fid : str
            FID of the individual.
        pid : str
            IID of the father of that individual.
        mid : str
            IID of the mother of that individual.
    """
    def __init__(self, id, fid=None, pid=None, mid=None):
        self.id = id
        self.fid = fid
        self.pid = pid
        self.mid = mid


def create_pedigree(king_address, agesex_address, same_parents_in_ped=True):
    """Creates pedigree table from agesex file and kinship file in KING format.
    
    Args:
        king_address : str
            Tab-delimited KING table with ID1, ID2 and InfType columns. FS identifies
            full siblings, PO identifies a parent and child, and Dup/MZ flags a duplicate
            or identical twin pair whose ID1 is excluded.

        agesex_address : str
            Whitespace-delimited table with IID, sex (M/F) and age in years. In a PO
            pair, the older individual must be at least 12 years older to be assigned
            as the father or mother.
    
    Returns:
        pd.DataFrame:
            A pedigree table with 'FID', 'IID', 'FATHER_ID', 'MOTHER_ID'. Each row represents an individual.
    """

    pedigree, _ = infer_king_pedigree(king_address, agesex_address, same_parents_in_ped)
    return pedigree


def read_king(path):
    """Read the relationship fields used for both sibling and pedigree inference."""
    from snipar.tables import read_relationships

    return read_relationships(path, ["ID1", "ID2", "InfType"])


def write_king(path, relationships):
    """Write the KING columns available in a simulation."""
    from snipar.tables import write_columns

    header = relationships[0]
    if not {"ID1", "ID2", "InfType"}.issubset(header):
        raise ValueError("Missing KING relationship columns")
    write_columns(path, header, relationships[1:], delimiter="\t")


def infer_king_pedigree(king_address, agesex_address, same_parents_in_ped=True):
    """Return the reconstructed pedigree and the IDs excluded as duplicates or MZ twins."""
    kinship = read_king(king_address)
    logging.info("loaded kinship file")
    # Filter MZ
    mz_rows = kinship.loc[kinship['InfType'] == 'Dup/MZ', 'ID1']
    excluded = set(mz_rows)
    if excluded:
        print(f'Found {len(mz_rows)} duplicates/MZ twin pairs. Removing one from each pair')
        kinship = kinship.loc[~(kinship.ID1.isin(excluded) | kinship.ID2.isin(excluded))]
    agesex = pd.read_csv(agesex_address, sep=r"\s+", usecols=["IID", "sex", "age"],
                         dtype={"IID": str}, keep_default_na=False)
    agesex["age"] = pd.to_numeric(agesex["age"], errors="coerce")
    logging.info("loaded agesex file")
    agesex = agesex.set_index("IID")
    logging.info("creating age and sex dictionaries")
    kinship = pd.merge(kinship, agesex.rename(columns={"sex":"sex1", "age":"age1"}), left_on="ID1", right_index=True)
    kinship = pd.merge(kinship, agesex.rename(columns={"sex":"sex2", "age":"age2"}), left_on="ID2", right_index=True)
    logging.info("dictionaries created")
    people = {}
    fid_counter = 0
    merged_fids = {}
    logging.info("creating pedigree objects")
    for row in kinship.itertuples(index=False):
        id1, id2, relation = row.ID1, row.ID2, row.InfType
        p1 = people.get(id1)
        if p1 is None:
            p1 = Person(id1)
            people[id1] = p1
        
        p2 = people.get(id2)
        if p2 is None:
            p2 = Person(id2)
            people[id2] = p2

        if relation == "PO":
            if row.age1 >= row.age2 + 12:
                if row.sex1 == "F":
                    p2.mid = p1.id
                if row.sex1 == "M":
                    p2.pid = p1.id

            if row.age2 >= row.age1 + 12:
                if row.sex2 == "F":
                    p1.mid = p2.id
                if row.sex2 == "M":
                    p1.pid = p2.id
        if relation == "FS":
            if p1.fid is None and p2.fid is None:
                p1.fid = str(fid_counter)
                p2.fid = str(fid_counter)
                fid_counter += 1
            
            if p1.fid is None and p2.fid is not None:
                p1.fid = p2.fid

            if p1.fid is not None and p2.fid is None:
                p2.fid = p1.fid

            a, b = p1.fid, p2.fid
            while a in merged_fids:
                a = merged_fids[a]
            while b in merged_fids:
                b = merged_fids[b]
            if a != b:
                a, b = sorted((a, b), key=int)
                merged_fids[b] = a

    data = []
    for p in people.values():
        if p.fid is None:
            p.fid = str(fid_counter)
            fid_counter += 1

        while p.fid in merged_fids:
            p.fid = merged_fids[p.fid]

        if p.mid is None:
            #default mother id
            p.mid = p.fid + "___M"

        if p.pid is None:
            #default father ir
            p.pid = p.fid + "___P"
        
        
        data.append((p.fid, p.id, p.pid, p.mid))

    data = pd.DataFrame(data, columns = ['FID' , 'IID', 'FATHER_ID' , 'MOTHER_ID']).astype(str)
    
    # Check if parents are the same in ped for each sibship
    if same_parents_in_ped:
        parent_pairs = data[["FID", "FATHER_ID", "MOTHER_ID"]].drop_duplicates()
        inconsistent_fams = parent_pairs.loc[parent_pairs.FID.duplicated(), "FID"].unique()
        if len(inconsistent_fams):
            rows = data.FID.isin(inconsistent_fams)
            data.loc[rows, "FATHER_ID"] = data.loc[rows, "FID"] + "___P"
            data.loc[rows, "MOTHER_ID"] = data.loc[rows, "FID"] + "___M"
            print(f"Warning: found {len(inconsistent_fams)} sibships with different parents "
                  "when creating pedigree. Removing the parents from pedigree.")
    
    return data, excluded

def find_individuals_with_sibs(ids, ped, gts_ids, return_ids_only = False):
    """
    Used in get_gts_matrix and get_fam_means to find the individuals in ids that have genotyped siblings.
    """
    ped_dict = make_id_dict(ped, 1)
    gts_fams = np.full(len(gts_ids), "", dtype=ped.dtype)
    families = {}
    for i, iid in enumerate(gts_ids):
        if iid in ped_dict:
            fam, _, father, mother = ped[ped_dict[iid], :4]
            gts_fams[i] = fam
            families.setdefault(fam, []).append((father, mother))
    sibships = {fam for fam, parents in families.items()
                if len(parents) > 1 and all(p == parents[0] for p in parents[1:])}

    indices = np.array([i for i, iid in enumerate(ids)
                        if iid in ped_dict and ped[ped_dict[iid], 0] in sibships], dtype=int)
    selected = ids[indices]
    if return_ids_only:
        return selected
    ids_fams = np.asarray([ped[ped_dict[iid], 0] for iid in selected], dtype=ped.dtype)
    return selected, ids_fams, gts_fams

def get_sibpairs_from_king(kinfile):
    kinship = read_king(kinfile)
    return kinship.loc[kinship["InfType"] == "FS", ["ID1", "ID2"]].to_numpy(dtype=str)
