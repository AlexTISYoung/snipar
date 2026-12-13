"""Read SNIPar's version 1 joint sibling posteriors in original input phase."""
from collections import Counter
from pathlib import Path

import numpy as np


def _sites(h, chrom, positions, variants, alleles):
    if (h.attrs.get("format_version") != 1 or
            str(h.attrs.get("chromosome")).removeprefix("chr") != str(chrom).removeprefix("chr")):
        raise ValueError("Wrong SNIPar posterior version or chromosome")
    bp = h["positions"][:]
    if bp.ndim != 1 or len(set(bp)) != len(bp):
        raise ValueError("SNIPar requires unique marker positions for WFAdmix")
    _, i, j = np.intersect1d(positions, bp, return_indices=True)
    if not len(i):
        raise ValueError("No overlapping SNIPar and VCF markers")
    genotypes = np.array([variants[k] for k in i], dtype=object)
    for n in np.flatnonzero(genotypes[:, 0] == "."):
        genotypes[n, 0] = f"{chrom}:{positions[i[n]]}:{genotypes[n,1]}:{genotypes[n,2]}"
    if (not np.array_equal(h["variant_ids"][:].astype(str)[j], genotypes[:, 0])
            or not np.array_equal(h[alleles][:].astype(str)[j], genotypes[:, 1:])):
        raise ValueError("SNIPar marker ID or allele order differs from VCF")
    return i, j


def _check_evidence(sidecar, pairs, pair, source, parent, child):
    """The native origin sidecar stores two bits per allele, counting REF."""
    if pair not in pairs:
        raise ValueError(f"Missing directed duo {pair} in SNIPar origin sidecar")
    alleles = 1 - np.column_stack((parent, child)).astype(np.uint8)
    packed = alleles @ np.array([1, 4, 16, 64], dtype=np.uint8)
    if not np.array_equal(sidecar["phase_evidence"][pairs[pair], :][source], packed):
        raise ValueError(f"SNIPar phased genotypes differ from the VCF for {pair}")


def joint_origin(path, chrom, pos, rows, ids, baseline, anchor, gt, index, cutoff, variants):
    """Replace baseline probabilities at validated, singly represented child-sites.

    Inputs use markers x children and GT counts ALT in original VCF order.
    Parental copy posteriors check high-confidence joint origin assignments.
    """
    import h5py

    suffix = ".ibd.posterior.hdf5"
    path = str(path).replace("@", str(chrom).removeprefix("chr"))
    if not path.endswith(suffix):
        raise ValueError("Supply a chromosome-specific .ibd.posterior.hdf5 file")
    evidence = Path(path[:-len(suffix)] + ".ibd.origin.hdf5")
    result, qc = baseline.copy(), Counter()
    with h5py.File(path) as h, h5py.File(evidence) as side:
        if "hbd/typed/phase" not in h or h["hbd/typed"].attrs.get("version") != 1:
            raise ValueError("Require a phased --hbd --family-posteriors fit")
        group = h["hbd/typed"]
        people = group["ids"][:].astype(str)
        phase = group["phase"]
        if (not group.attrs.get("phased") or people.shape != (len(people), 6)
                or phase.shape != (len(people), len(h["positions"]), 4, 3)):
            raise ValueError("Invalid phased SNIPar family posterior layout")
        target, source = _sites(h, chrom, pos, variants, "hbd/alleles")
        t2, s2 = _sites(side, chrom, pos, variants, "alleles")
        lookup = dict(zip(t2, s2))
        if any(i not in lookup for i in target):
            raise ValueError("Joint fit lacks matching origin phase evidence")
        side_source = np.array([lookup[i] for i in target])
        pairs = {tuple(pair): j for j, pair in enumerate(side["pairs"][:].astype(str))}
        if len(pairs) != len(side["pairs"]):
            raise ValueError("Duplicate SNIPar directed duo")
        selected = {rows[i]["child"]: j for j, i in enumerate(ids)}
        multiplicity = Counter(people[:, :4].ravel())
        if len(people) and not selected.keys() & multiplicity.keys():
            raise ValueError("No SNIPar typed child IDs match the selected sample")
        for fit, members in enumerate(people):
            parents = members[4:].tolist()
            siblings = [c for c in members[:4] if c]
            if len(set(siblings)) != len(siblings) or len(siblings) < 2:
                raise ValueError("Invalid SNIPar sibling IDs")
            families = {rows[ids[selected[c]]]["family"] for c in siblings if c in selected}
            if len(families) > 1:
                raise ValueError("SNIPar siblings span distinct nuclear families")
            if families and any(c in index and c not in selected for c in siblings):
                raise ValueError("SNIPar sibling has no matching typed-child pedigree row")
            for slot, child in enumerate(members[:4]):
                if child not in selected:
                    continue
                j = selected[child]
                row = rows[ids[j]]
                if sorted(parents) != sorted((row["parent1"], row["parent2"])):
                    raise ValueError(f"SNIPar observed parent IDs disagree for {child}")
                for k in "12":
                    if row["parent"+k] and row["role"+k] in ("father", "mother"):
                        if row["parent"+k] != parents[int(row["role"+k] == "mother")]:
                            raise ValueError(f"SNIPar parental roles disagree for {child}")
                if multiplicity[child] > 1:
                    # Pairwise likelihoods share observations. Avoid averaging or
                    # multiplying dependent marginals and retain baseline calls.
                    qc["joint_repeated_rows_skipped"] += 1
                    continue
                probs = phase[fit, :, slot, :][source].astype(float)
                present = [0] + [1+i for i, p in enumerate(parents) if p]
                if not ((probs[:, present] >= 0) & (probs[:, present] <= 1)).all():
                    raise ValueError("Invalid joint posterior for an observed parent")
                paternal = probs[:, 0]
                q = paternal if parents[0] == row["parent1"] else 1-paternal
                confident = np.maximum(q, 1-q) >= cutoff
                bad = confident & (anchor[target, j] * (q - .5) < 0.)
                qc["joint_anchor_conflicts"] += int(bad.sum())
                x = gt[target, index[child]]
                for role, p in enumerate(parents):
                    if not p:
                        continue
                    g = gt[target, index[p]]
                    _check_evidence(side, pairs, (p, child), side_source, g, x)
                    copy = probs[:, role+1]
                    test = confident & (np.maximum(copy, 1-copy) >= cutoff)
                    sent = np.where(copy > .5, g[:, 0], g[:, 1])
                    received = np.where((paternal > .5) ^ bool(role), x[:, 0], x[:, 1])
                    mismatch = test & (sent != received)
                    qc["joint_copy_checks"] += int(test.sum())
                    qc["joint_copy_conflicts"] += int(mismatch.sum())
                    bad |= mismatch
                result[target, j] = np.where(bad, .5, q)
                qc["joint_child_sites"] += len(q)
                qc["joint_resolved"] += int((confident & ~bad).sum())
    qc["joint_fallback_sites"] = int(result.size - qc["joint_child_sites"])
    return result, qc
