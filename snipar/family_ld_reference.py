"""Observed family reference construction for family_ld.py."""
from contextlib import ExitStack
from pathlib import Path
import tempfile
import os

from snipar.read.bed import open_bed
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components

from snipar.family_ld import VARIANT, chromosome_label, reference_digest, score_contrasts
from snipar.genotype_cli import family_vcf_samples, genotype_inputs, load_analysis_pedigree
from snipar.map import GeneticMap
from snipar.read import bgen
from snipar.read.bed import _read_iids
from snipar.read.family import observed_family_rows
from snipar.read.variants import bgen_variant_ids
from snipar.utilities import open_bgen, parse_obsfiles


def family_halves(ped, seed, grm=None, grmgz=None, threshold=0.05, eligible=None):
    """Connect pedigree IIDs, (possibly untyped) parents, FIDs and optional sparse-GRM edges."""
    missing = {"0", "NA", "N/A", ".", ""}
    ids = sorted(set(ped[:, 1]) | (set(ped[:, 2:4].ravel()) - missing))
    index = {x: i for i, x in enumerate(ids)}
    rows, cols = [], []
    fid_first = {}
    for fid, iid, father, mother in ped:
        child = index[iid]
        for p in (father, mother):
            if p not in missing:
                rows.append(child)
                cols.append(index[p])
        if fid not in missing:
            rows.append(child)
            cols.append(fid_first.setdefault(fid, child))
    if grm or grmgz:
        from snipar.slmm import build_ibdrel_arr, build_grm_arr

        if grm:
            _, r, c = build_ibdrel_arr(grm, index, ids, threshold)
        else:
            _, r, c = build_grm_arr(grmgz, index, threshold)
        rows.extend(r)
        cols.extend(c)
    graph = coo_matrix((np.ones(len(rows), dtype=bool), (rows, cols)), shape=(len(ids), len(ids)))
    n_groups, group = connected_components(graph.tocsr(), directed=False)
    selected = ids if eligible is None else eligible
    counts = np.bincount([group[index[iid]] for iid in selected], minlength=n_groups)
    if np.count_nonzero(counts) < 2:
        raise ValueError(
            "Reference pedigrees/GRM form fewer than two informative independent components"
        )
    # Balance informative probands between halves. A random permutation breaks ties.
    order = np.random.default_rng(seed).permutation(n_groups)
    order = order[np.argsort(-counts[order], kind="stable")]
    selected_half = np.zeros(n_groups, dtype=bool)
    total = [0, 0]
    for component in order:
        side = int(total[1] < total[0])
        selected_half[component] = bool(side)
        total[side] += int(counts[component])
    halves = selected_half[group]
    return {iid: bool(halves[i]) for iid, i in index.items()}


def contrast_plan(ped, ids, keep, phased):
    """One row per proband: exact trio deviation, centered sibling, or phased duo."""
    cohort, child, parents, member, member_group, group = observed_family_rows(ped, ids, keep, phased)
    if not len(cohort):
        raise ValueError("No usable observed family genotypes")
    trio = (parents >= 0).all(axis=1)
    sibling = ~trio & (group >= 0)
    duo = np.flatnonzero(~(trio | sibling))
    dparent = parents[duo].max(axis=1)
    tri = np.flatnonzero(trio)
    selected = np.flatnonzero(~np.isin(np.arange(len(child)), duo))
    rows = list(selected)
    columns = list(child[selected])
    weights = [1.0] * len(selected)
    rows.extend(np.repeat(tri, 2))
    columns.extend(parents[tri].ravel())
    weights.extend([-0.5] * (2 * len(tri)))
    correction = np.ones(len(child))
    members = {}
    for g, i in zip(member_group, member):
        members.setdefault(g, []).append(i)
    for i in np.flatnonzero(sibling):
        siblings = members[group[i]]
        count = len(siblings)
        rows.extend([i] * count)
        columns.extend(siblings)
        weights.extend([-1.0 / count] * count)
        correction[i] = count / (count - 1)
    rows.extend(duo)
    columns.extend(dparent)
    weights.extend([-0.5] * len(duo))
    correction[duo] = 2.0
    used = np.unique(np.r_[columns, child])
    operator = csr_matrix(
        (weights, (rows, np.searchsorted(used, columns))), shape=(len(child), len(used))
    )
    return (
        cohort[:, 1],
        child,
        duo,
        dparent,
        used,
        operator,
        correction,
        dict(trio=int(trio.sum()), sibling=int(sibling.sum()), phased_duo=len(duo)),
    )


def _source(stack, name, bed_input, threads):
    if bed_input:
        f = stack.enter_context(open_bed(name, count_A1=True, num_threads=threads))
        ids = _read_iids(name, f)

        def read(rows, cols):
            return f.read((rows, cols), dtype=np.float32, order="F")

        variants = (f.chromosome, f.sid, f.bp_position, f.allele_1, f.allele_2)
        phased = False
    else:
        f = stack.enter_context(open_bgen(name))
        ids = np.asarray(f.samples, dtype=str)
        phased = bgen.all_variants_phased(f)

        def read(rows, cols):
            return bgen._first_allele_dosage(f, rows, cols, num_threads=threads, order="F")

        allele = [s.split(",") for s in f.allele_ids]
        if any(len(a) != 2 for a in allele):
            raise ValueError("Use biallelic variants for family LD")
        a1, a2 = zip(*allele)
        variants = (f.chromosomes, bgen_variant_ids(f)[0], f.positions, a1, a2)
    return f, ids, pd.DataFrame(dict(zip(VARIANT, variants))), phased, read


class _Columns:
    def __init__(self, matrix, indices):
        self.matrix, self.indices = matrix, indices
        self.shape = (matrix.shape[0], len(indices))

    def __getitem__(self, key):
        rows, s = key
        return self.matrix[rows, self.indices[s]]


def prepare_reference(args):
    ped, excluded = load_analysis_pedigree(args)
    genetic_map = GeneticMap(args.map)
    keep = set(ped[:, 1]) - excluded
    if args.keep:
        keep &= set(Path(args.keep).read_text().split())
    if args.reference_mode == "pooled" and (args.grm or args.grmgz):
        print("Pooled reference uses all families together; GRM edges only affect the split reference.")
    halves = None
    scales = None
    if args.scale_file:
        scales = pd.read_csv(args.scale_file, sep=r"\s+", dtype={"CHR": str, "SNP": str})
        if not {"CHR", "SNP", "A1", "A2", "SCALE"}.issubset(scales):
            raise ValueError("Scale file needs CHR SNP A1 A2 SCALE columns")
        scales["CHR"] = scales.CHR.map(chromosome_label)
        if scales.duplicated(["CHR", "SNP"]).any() or not np.all(
            np.isfinite(scales.SCALE) & (scales.SCALE > 0)
        ):
            raise ValueError("Scale file needs unique CHR/SNP and positive finite SCALE")

    def vcf_samples(resolved, available):
        return family_vcf_samples(resolved, available, ids=keep, pedigree=ped, sib=True)

    outputs = []
    with genotype_inputs(
        args, output="auto", vcf_samples=vcf_samples, split_chromosomes=True
    ) as resolved:
        if (resolved.bed is None) == (resolved.bgen is None):
            raise ValueError("Supply exactly one observed genotype input")
        kind = "bed" if resolved.bed else "bgen"
        prefix = getattr(resolved, kind).removesuffix("." + kind)
        paths, chroms = parse_obsfiles(prefix, kind, chromosomes=args.chr_range)
        if len(paths) > 1 and "@" not in str(args.out):
            raise ValueError("Use a unique --out path with @ for each autosome")
        for path, file_chrom in zip(paths, chroms):
            with ExitStack() as stack:
                f, ids, table, phased, read = _source(stack, path, kind == "bed", args.threads)
                if file_chrom or args.chr_range and len(args.chr_range) == 1:
                    fallback = str(file_chrom or args.chr_range[0])
                    table.loc[table.chrom.astype(str).isin(["", "0"]), "chrom"] = fallback
                table.chrom = table.chrom.astype(str).str.replace(r"^chr", "", regex=True)
                plan = contrast_plan(ped, ids, list(keep), phased)
                allowed = set(map(str, args.chr_range or range(1, 23)))
                if len(set(table.chrom) & allowed) > 1 and "@" not in str(args.out):
                    raise ValueError("Use a unique --out path with @ for each autosome")
                if args.reference_mode == "split" and halves is None:
                    halves = family_halves(
                        ped, args.split_seed, args.grm, args.grmgz, args.sparse_thresh, plan[0]
                    )
                for raw_c, group in table.groupby("chrom", sort=False):
                    if raw_c not in allowed:
                        continue
                    c = chromosome_label(raw_c)
                    dest = Path(str(args.out).replace("@", c))
                    if dest in outputs:
                        raise ValueError("Use a unique --out path with @ for each autosome")
                    outputs.append(dest)
                    _score_chromosome(args, f, read, plan, halves, group, c, dest, scales, genetic_map)
    if not outputs:
        raise ValueError("No requested autosomal genotype records")
    return outputs


def _score_chromosome(args, f, read, plan, halves, group, c, dest, external, genetic_map):
    iids, child, duo, parent, used, operator, correction, counts = plan
    half = None if halves is None else np.array([halves[x] for x in iids])
    if half is not None and (half.all() or not half.any()):
        raise ValueError("No reference family rows in one half; inspect pedigree components")
    transmitted = None
    group = group[~group.snp.duplicated(keep=False) & ~group.snp.isin(["", "."])].copy()
    if not len(group):
        raise ValueError(f"No unique SNP IDs on chromosome {c}")
    with ExitStack() as local:
        if len(duo):
            from snipar.imputation.duo_transmit import prepare_duo_transmissions

            transmitted = local.enter_context(
                prepare_duo_transmissions(
                    f,
                    child[duo],
                    parent,
                    group.index.to_numpy(),
                    mapfile=genetic_map,
                    threads=args.threads,
                    chromosome_fallback=c,
                )
            )
        source_scales = None
        if external is not None:
            sub = external[external.CHR == c].set_index("SNP")
            # Restrict to the manifest and verify coordinates and either allele orientation.
            group = group[group.snp.isin(sub.index)].copy()
            if len(group) != len(sub) or not len(group):
                raise ValueError(
                    f"Genotypes do not cover the complete external background on chromosome {c}"
                )
            sub = sub.loc[group.snp]
            match = ((group.a1.to_numpy() == sub.A1) & (group.a2.to_numpy() == sub.A2)) | (
                (group.a1.to_numpy() == sub.A2) & (group.a2.to_numpy() == sub.A1)
            )
            if not match.all() or ("POS" in sub and not np.array_equal(sub.POS, group.pos)):
                raise ValueError("External scale alleles/positions do not match genotypes")
            source_scales = sub.SCALE.to_numpy(dtype=float)
        # All cohorts use the same physical ordering and lexicographically coded allele.
        order = np.lexsort((group.snp.to_numpy(dtype=str), group.pos.to_numpy(dtype=np.int64)))
        group = group.iloc[order].copy()
        if source_scales is not None:
            source_scales = source_scales[order]
        raw = group.index.to_numpy()
        flip = group.a1.to_numpy(dtype=str) > group.a2.to_numpy(dtype=str)
        group.loc[flip, ["a1", "a2"]] = group.loc[flip, ["a2", "a1"]].to_numpy()
        tmp = local.enter_context(tempfile.TemporaryDirectory(dir=args.tmpdir))
        d = np.lib.format.open_memmap(
            Path(tmp) / "contrasts.npy",
            mode="w+",
            dtype="float32",
            shape=(len(iids), len(raw)),
            fortran_order=True,
        )
        scales, segvar, maf, callrate = (np.empty(len(raw)) for _ in range(4))
        local_child = np.searchsorted(used, child)
        for start in range(0, len(raw), args.column_block):
            s = slice(start, min(len(raw), start + args.column_block))
            idx = raw[s]
            g = read(used, idx)
            obs = g[local_child]
            count = np.isfinite(obs).sum(axis=0)
            mean = np.divide(
                np.nansum(obs, axis=0, dtype=float),
                count,
                out=np.full(len(idx), np.nan),
                where=count > 0,
            )
            residual = obs - mean
            scales[s] = np.sqrt(
                np.divide(
                    np.nansum(residual**2, axis=0),
                    count,
                    out=np.full(len(idx), np.nan),
                    where=count > 0,
                )
            )
            maf[s] = np.minimum(mean / 2, 1 - mean / 2)
            delta = operator @ g
            if len(duo):
                # The native duo HMM calls transmitted alleles on hard-called haplotypes.
                delta[duo] = transmitted.read(idx) - 0.5 * np.rint(g[np.searchsorted(used, parent)])
            called = np.isfinite(delta)
            callrate[s] = called.mean(axis=0)
            delta = np.where(called, delta, 0.0)
            # Missing deviations are imputed to their Mendelian expectation of zero.
            segvar[s] = np.divide(
                correction @ (delta**2),
                called.sum(axis=0),
                out=np.full(len(idx), np.nan),
                where=called.any(axis=0),
            )
            d[:, s] = np.where(flip[s], -delta, delta)
        if source_scales is not None:
            scales = source_scales
        passed = (
            np.isfinite(scales)
            & (scales > 0)
            & np.isfinite(segvar)
            & (maf >= args.min_maf)
            & (callrate >= 1 - args.max_missing)
        )
        if external is not None and not passed.all():
            raise ValueError(
                "Some shared-background markers failed QC; harmonize the common causal panel"
            )
        if not passed.any():
            raise ValueError(f"No variants pass reference QC on chromosome {c}")
        group = group.iloc[np.flatnonzero(passed)].copy()
        group["chrom"] = c
        scales, segvar = scales[passed], segvar[passed]
        scores, pa, pb, split_ld = score_contrasts(
            _Columns(d, np.flatnonzero(passed)),
            half,
            scales,
            probes=args.probes,
            seed=args.seed,
            chromosome=int(c),
            column_block=args.column_block,
            probe_block=args.probe_block,
            exact=args.exact,
            save_projections=args.save_projections,
            return_probe_halves=True,
        )
        data = {k: group[k].to_numpy(dtype=np.int64 if k == "pos" else str) for k in VARIANT}
        data.update(
            scale=scales,
            segvar=segvar,
            ld=scores,
            ld_even=split_ld[:, 0],
            ld_odd=split_ld[:, 1],
            seed=args.seed,
            probes=args.probes,
            digest_version=1,
            reference_digest=reference_digest(group, scales),
            n_causal=len(scores),
            n_rows=len(iids),
            n_half_a=len(iids) if half is None else int((~half).sum()),
            n_half_b=len(iids) if half is None else int(half.sum()),
            reference_mode=args.reference_mode,
            **counts,
        )
        if pa is not None:
            data.update(project_a=pa, project_b=pb)
        write_reference(dest, data)
        print(f"{dest}: {len(scores)} variants; reference probands {counts}")


def write_reference(dest, data):
    """Commit one chromosome only after the compressed inputs are complete."""
    dest.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as out:
        try:
            np.savez(out, **data)
            out.flush()
            os.replace(out.name, dest)
        finally:
            Path(out.name).unlink(missing_ok=True)


def read_reference(paths, *, probe_iv=False):
    """Load the family LD reference with the same per-chromosome schema used by score."""
    refs, seen, modes = [], set(), set()
    for file in paths:
        with np.load(file, allow_pickle=False) as d:
            columns = [*VARIANT, "ld", "segvar", "scale"]
            if probe_iv:
                columns.extend(("ld_even", "ld_odd"))
            ref = pd.DataFrame({k: d[k] for k in columns})
            modes.add(str(d["reference_mode"]))
        chrom = ref.chrom.unique()
        if len(chrom) != 1 or chrom[0] in seen:
            raise ValueError("Supply each chromosome cache exactly once")
        seen.add(chrom[0])
        refs.append(ref)
    if len(modes) != 1:
        raise ValueError("The supplied reference caches use different reference modes")
    ref = pd.concat(refs, ignore_index=True)
    return ref, modes
