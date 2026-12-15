"""Choose missing-parent families by genotyped sibship size on each chromosome."""
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import h5py
import numpy as np
import pandas as pd

from snipar.imputation.preprocess_data import PreparedPedigree, prepare_imputation_pedigree
from snipar.imputation.storage import IMPUTATION_PEDIGREE
from snipar.pedigree import get_sibpairs_from_ped, large_sibship_mask
from snipar.tables import PEDIGREE_COLUMNS as COLUMNS


class SibshipSelection(NamedTuple):
    pairs: np.ndarray
    pedigree: np.ndarray
    prepared: PreparedPedigree


def select_sibships(pedigree, samples, minimum):
    selected = pedigree[large_sibship_mask(pedigree, samples, minimum)]
    frame = pd.DataFrame(selected, columns=COLUMNS)
    # Standard pedigrees retain their supplied FIDs. Multigenerational FIDs
    # can span parental couples, and full siblings can carry different FIDs.
    couples = frame[['FID', 'FATHER_ID', 'MOTHER_ID']].drop_duplicates()
    if couples.FID.duplicated().any() or couples.duplicated(['FATHER_ID', 'MOTHER_ID']).any():
        _, selected = get_sibpairs_from_ped(selected, return_pairs=False)
        frame = pd.DataFrame(selected, columns=COLUMNS)
    prepared = prepare_imputation_pedigree(frame, samples)
    pairs = [(first.decode(), second.decode()) for children in prepared.sibships.IID
             for first, second in combinations(children, 2)]
    return SibshipSelection(np.asarray(pairs, dtype=str).reshape(-1, 2), selected, prepared)


def ibd_relationships(selections):
    """Give each chromosome its actual pairs and pedigree, tracking common pairs jointly."""
    distinct = {id(v): v for v in selections.values()}
    if len(distinct) == 1:
        selection, = distinct.values()
        return (selection.pairs, selection.pedigree), None
    indices, rows = {}, {}
    for key, selection in distinct.items():
        # Pair order can change with per-file FIDs. Sort the names for matching only.
        rows[key] = np.asarray([indices.setdefault(tuple(sorted(pair)), len(indices))
                                for pair in selection.pairs], dtype=np.intp)
    union = np.asarray(list(indices), dtype=str).reshape(-1, 2)
    return (union, None), {chrom: (rows[id(s)], s.pedigree) for chrom, s in selections.items()}


def empty_imputation(prefix, minimum):
    """A pair-only chromosome needs a provenance marker but no genotype matrix."""
    target = Path(str(prefix) + '.hdf5')
    with TemporaryDirectory(prefix='.snipar-impute-', dir=target.parent) as temp:
        path = Path(temp) / 'empty.hdf5'
        with h5py.File(path, 'w') as file:
            file.attrs['min_sibship_size'] = minimum
            file['families'] = np.empty(0, dtype='S1')
            file['pedigree'] = np.asarray([IMPUTATION_PEDIGREE], dtype='S')
        path.replace(target)
    print(f'No missing-parent sibships with at least {minimum} genotyped children. Wrote {target}.')
