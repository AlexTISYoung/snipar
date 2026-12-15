"""SNIPAR association summary statistics and LD-score file formats.

Keep the text and HDF5 writers beside their readers. All reported effects
refer to A1. HDF5 stores the fitted columns, while the text representation
can include linear combinations and their sampling correlations.
"""
from functools import partial
import gzip
import math
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.special import log_ndtr


VARIANT = ["chrom", "snp", "pos", "a1", "a2"]


def chromosome_label(label):
    label = str(label).removeprefix("chr")
    if not label.isdigit() or not 1 <= int(label) <= 22:
        raise ValueError(f"Expected human autosome 1-22, found {label!r}")
    return str(int(label))


ALIASES = {
    "A1": ["A1"],
    "A2": ["A2"],
    "direct_N": ["direct_N"],
    "SNP": ["SNP", "snp", "rsid", "RSID", "ID"],
    "CHR": ["CHR", "chromosome", "CHROM", "chrom", "chr"],
    "pos": ["pos", "BP", "bp", "position", "POSITION"],
    "freq": ["freq", "f", "FRQ", "EAF", "eaf", "MAF"],
    "direct_Beta": ["direct_Beta", "theta_direct"],
    "direct_SE": ["direct_SE", "se_direct"],
    "avg_NTC_Beta": ["avg_NTC_Beta", "avg_parental_Beta", "theta_avgNTC", "theta_avg_NTC"],
    "avg_NTC_SE": ["avg_NTC_SE", "avg_parental_SE", "se_avgNTC", "se_avg_NTC"],
    "paternal_Beta": ["paternal_Beta", "paternal_NTC_Beta", "theta_paternal"],
    "paternal_SE": ["paternal_SE", "paternal_NTC_SE", "se_paternal"],
    "maternal_Beta": ["maternal_Beta", "maternal_NTC_Beta", "theta_maternal"],
    "maternal_SE": ["maternal_SE", "maternal_NTC_SE", "se_maternal"],
    "population_Beta": ["population_Beta", "theta_population"],
    "population_SE": ["population_SE", "se_population"],
    "sib_Beta": ["sib_Beta", "sibling_Beta", "theta_sib"],
}

PAIRS = [
    ("direct", "avg_NTC"),
    ("direct", "population"),
    ("direct", "paternal"),
    ("direct", "maternal"),
    ("paternal", "maternal"),
]
for _left, _right in PAIRS:
    _right_aliases = ["avg_NTC", "avg_parental", "avgNTC"] if _right == "avg_NTC" else [_right]
    for _kind in ("r", "cov"):
        _canonical = "{}_{}_{}".format(_kind, _left, _right)
        _prefixes = ["r", "rg"] if _kind == "r" else ["cov", "sampling_cov"]
        ALIASES[_canonical] = [
            "{}_{}_{}".format(prefix, a, b)
            for prefix in _prefixes
            for right in _right_aliases
            for a, b in ((_left, right), (right, _left))
        ]

MODE_EFFECTS = {
    "parental": ["direct", "paternal", "maternal"],
    "average": ["direct", "avg_NTC"],
    "direct-population": ["direct", "population"],
}


def write_output(
    chrom,
    snp_ids,
    pos,
    alleles,
    outfile,
    parsum,
    sib,
    sib_diff,
    alpha,
    alpha_ses,
    alpha_cov,
    sigmas,
    freqs,
    robust=False,
    standard_gwas=False,
    trios_sibs=False,
    trios_only=False,
):
    """
    Write fitted SNP effects and other parameters to output HDF5 file.
    """
    from snipar.markers import variant_rows
    from snipar.utilities import encode_str_array

    print("Writing output to " + outfile)
    outcols = ["population" if standard_gwas else "direct"]
    if not (robust or sib_diff or standard_gwas or (trios_sibs and not trios_only)):
        if sib:
            outcols.append("sib")
        outcols.extend(["avg_NTC"] if parsum else ["paternal", "maternal"])
    with h5py.File(outfile, "w") as output:
        output["bim"] = variant_rows(chrom, snp_ids, pos, alleles)
        output["estimate_cols"] = encode_str_array(outcols)
        for name, data in (
            ("estimate", alpha),
            ("estimate_ses", alpha_ses),
            ("estimate_covariance", alpha_cov),
        ):
            output.create_dataset(
                name, data=data, dtype="f", shuffle=True, compression="gzip", compression_opts=1
            )
        for i, sigma in enumerate(sigmas):
            output[f"sigma_{i}"] = sigma
        output["freqs"] = freqs


def outarray_effect(est, ses, freqs, vy):
    with np.errstate(invalid="ignore", divide="ignore"):
        N_effective = vy / (2 * freqs * (1 - freqs) * np.square(ses))
        Z = est / ses
        # P(chi-square(1) >= z²) equals twice the normal lower tail at -|z|.
        P = -(math.log(2) + log_ndtr(-np.abs(Z).astype(float))) / math.log(10)
    return np.column_stack(
        (np.round(N_effective), np.round(est, 6), np.round(ses, 6), np.round(Z, 6), np.round(P, 6))
    )


def write_txt_output(
    chrom,
    snp_ids,
    pos,
    alleles,
    outfile,
    parsum,
    sib,
    sib_diff,
    alpha,
    alpha_cov,
    sigmas,
    freqs,
    robust=False,
    standard_gwas=False,
    trios_sibs=False,
    trios_only=False,
):
    effects = ["population" if standard_gwas else "direct"]
    corr_pairs = []
    transform = np.eye(1)
    if not (robust or sib_diff or standard_gwas or (trios_sibs and not trios_only)):
        if sib:
            effects.append("sib")
        if not parsum:
            effects.extend(["paternal", "maternal"])
        effects.extend(["avg_NTC", "population"])
        transform = np.eye(len(effects), alpha.shape[1])
        avg_ntc = effects.index("avg_NTC")
        if not parsum:
            transform[avg_ntc, -2:] = 0.5
        transform[-1] = transform[avg_ntc]
        transform[-1, 0] = 1
        if sib:
            transform[-1, 1] = 0.5
        corr_pairs = [(0, avg_ntc), (0, avg_ntc + 1)]
        if sib:
            corr_pairs.append((0, 1))
        if not parsum:
            pat, mat = effects.index("paternal"), effects.index("maternal")
            corr_pairs.extend([(0, pat), (0, mat), (pat, mat)])
    header = ["chromosome", "SNP", "pos", "A1", "A2", "freq"]
    header.extend(f"{effect}_{field}" for effect in effects for field in ("N", "Beta", "SE", "Z", "log10_P"))
    header.extend(f"r_{effects[i]}_{effects[j]}" for i, j in corr_pairs)
    vy = sum(sigmas)
    print("Writing text output to " + outfile)
    open_output = partial(gzip.open, compresslevel=1) if outfile.endswith(".gz") else open
    with open_output(outfile, "wt") as output:
        output.write(" ".join(header) + "\n")
        for start in range(0, len(snp_ids), 8192):
            rows = slice(start, start + 8192)
            data = [chrom[rows], snp_ids[rows], pos[rows], alleles[rows], np.round(freqs[rows], 3)]
            if corr_pairs:
                betas = alpha[rows] @ transform.T
                covariance = transform @ alpha_cov[rows] @ transform.T
            else:
                betas, covariance = alpha[rows], alpha_cov[rows]
            with np.errstate(invalid="ignore", divide="ignore"):
                se = np.sqrt(np.diagonal(covariance, axis1=1, axis2=2))
                data.extend(
                    outarray_effect(betas[:, i], se[:, i], freqs[rows], vy) for i in range(len(effects))
                )
                data.extend(np.round(covariance[:, i, j] / (se[:, i] * se[:, j]), 6) for i, j in corr_pairs)
            # Zip each NumPy column directly so %s still formats the original scalar dtype.
            columns = [column for block in data for column in np.asarray(block).reshape(len(betas), -1).T]
            row_format = " ".join(["%s"] * len(columns)) + "\n"
            output.writelines(map(row_format.__mod__, zip(*columns)))


def read_columns(path, columns, *, dtype=None, delimiter=None, **options):
    """Read a subset of a summary, LD or weight file without losing string IDs."""
    if delimiter is None:
        _, delimiter = _table_header(path)
    return pd.read_csv(
        path, sep=delimiter, usecols=columns, dtype=dtype, compression="infer", low_memory=False, **options
    )


def resolve_columns(columns):
    lookup = {str(name).lower(): str(name) for name in columns}
    resolved = {}
    for canonical, aliases in ALIASES.items():
        for alias in aliases:
            if alias.lower() in lookup:
                resolved[canonical] = lookup[alias.lower()]
                break
    return resolved


def missing_mode_columns(columns, mode):
    effects = MODE_EFFECTS[mode]
    missing = [
        effect + suffix for effect in effects for suffix in ("_Beta", "_SE") if effect + suffix not in columns
    ]
    for i, left in enumerate(effects):
        for right in effects[i + 1 :]:
            pair = left + "_" + right
            if "r_" + pair not in columns and "cov_" + pair not in columns:
                missing.append("r_{} (or cov_{})".format(pair, pair))
    return missing


def choose_mode(resolved_headers, requested):
    has_sibling = any("sib_Beta" in header for header in resolved_headers)
    if requested == "parental" and has_sibling:
        raise ValueError("SNIPar sibling models include the sibling term in average NTC; use --mode average.")
    modes = [requested] if requested != "auto" else ["parental", "average", "direct-population"]
    if requested == "auto" and has_sibling:
        modes.remove("parental")
    reasons = []
    for mode in modes:
        missing = sorted(
            set(column for header in resolved_headers for column in missing_mode_columns(header, mode))
        )
        if not missing:
            return mode
        reasons.append("{}: {}".format(mode, ", ".join(missing)))
    raise ValueError("No complete effect vector and sampling covariance available. " + "; ".join(reasons))


def _table_header(path):
    # Tabs are meaningful field boundaries in TSVs, including missing cells.
    # General whitespace parsing would collapse those cells and shift the row.
    header = pd.read_csv(path, sep="\t", nrows=0, compression="infer")
    if len(header.columns) > 1:
        return header, "\t"
    return pd.read_csv(path, sep=r"\s+", nrows=0, compression="infer"), r"\s+"


def read_sumstats(files, mode="auto", block_column=None, enforce_chromosome=False, duplicate_snps="error"):
    tables = [_table_header(path) for path, _ in files]
    headers = [header for header, _ in tables]
    resolved_headers = [resolve_columns(header.columns) for header in headers]
    selected_mode = choose_mode(resolved_headers, mode)
    frames = []
    chromosome_unavailable = False
    for (path, inferred_chromosome), (header, delimiter), resolved in zip(files, tables, resolved_headers):
        required = ["SNP", "pos", "freq"]
        missing = [name for name in required if name not in resolved]
        if missing:
            raise ValueError("{} missing required metadata: {}".format(path, ", ".join(missing)))
        if block_column and block_column not in header.columns:
            raise ValueError("{} missing block column {}".format(path, block_column))
        effects = MODE_EFFECTS[selected_mode]
        used = required + ["CHR"] + [effect + suffix for effect in effects for suffix in ("_Beta", "_SE")]
        for i, left in enumerate(effects):
            for right in effects[i + 1 :]:
                pair = left + "_" + right
                used.append("cov_" + pair if "cov_" + pair in resolved else "r_" + pair)
        resolved = {name: resolved[name] for name in used if name in resolved}
        usecols = list(dict.fromkeys(resolved.values()))
        if block_column and block_column not in usecols:
            usecols.append(block_column)
        string_columns = {resolved[name]: str for name in ("SNP", "CHR") if name in resolved}
        if block_column:
            string_columns[block_column] = str
        frame = read_columns(path, usecols, delimiter=delimiter, dtype=string_columns)
        blocks = frame[block_column].copy() if block_column else None
        frame = frame.rename(columns={source: canonical for canonical, source in resolved.items()})
        # Normalize covariance sources separately in each file: one chromosome may
        # supply correlations while another supplies covariances explicitly.
        for i, left in enumerate(effects):
            for right in effects[i + 1 :]:
                pair = left + "_" + right
                if "cov_" + pair not in frame:
                    frame["cov_" + pair] = (
                        _numeric(frame["r_" + pair])
                        * _numeric(frame[left + "_SE"])
                        * _numeric(frame[right + "_SE"])
                    )
        if "CHR" not in frame:
            if inferred_chromosome is None:
                # Older single-file inputs omit CHR. Preserve their supplied
                # genomic row order instead of interleaving positions across chromosomes.
                chromosome_unavailable = True
                frame["CHR"] = "1"
            else:
                frame["CHR"] = str(inferred_chromosome)
        elif enforce_chromosome and inferred_chromosome is not None:
            actual_chromosomes = _chromosome_numbers(frame["CHR"])
            if np.any(np.isfinite(actual_chromosomes) & (actual_chromosomes != inferred_chromosome)):
                raise ValueError(
                    "{} contains CHR values inconsistent with chromosome {} in its @ pattern.".format(
                        path, inferred_chromosome
                    )
                )
        if blocks is not None:
            frame["_block"] = blocks
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    rows_read = len(data)
    duplicated = data["SNP"].notna() & data["SNP"].duplicated(keep=False)
    if duplicated.any() and duplicate_snps == "error":
        examples = ", ".join(data.loc[duplicated, "SNP"].astype(str).unique()[:5])
        raise ValueError("Summary statistics must have unique SNP IDs; duplicates include " + examples)
    if duplicate_snps == "drop":
        excluded_ids = data.loc[duplicated, "SNP"].astype(str).unique().tolist()
        data = data.loc[~duplicated].copy()
        data.attrs["duplicate_id_qc"] = dict(
            rows_read=rows_read, excluded_rows=int(duplicated.sum()), excluded_ids=excluded_ids
        )
    elif duplicate_snps != "error":
        raise ValueError("duplicate_snps must be error or drop")
    data.attrs["chromosome_unavailable"] = chromosome_unavailable
    return data, selected_mode


def _numeric(values):
    return pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)


def _chromosome_numbers(values):
    labels = values.astype("string").str.replace(r"(?i)^chr", "", regex=True).str.upper()
    labels = labels.replace({"X": "23", "Y": "24", "XY": "25", "M": "26", "MT": "26"})
    return pd.to_numeric(labels, errors="coerce").to_numpy(dtype=float, na_value=np.nan)


def write_ldscores(path, chrom, snps, positions, scores):
    """Write the same LD-score file from IBD inference or a BED reference."""
    from itertools import repeat

    chromosomes = repeat(chrom, len(snps)) if np.isscalar(chrom) else chrom
    with gzip.open(path, "wt", compresslevel=3) as output:
        output.write("CHR\tSNP\tBP\tL2\n")
        for c, sid, bp, score in zip(chromosomes, snps, positions, scores, strict=True):
            value = score if np.isfinite(score) else "NA"
            output.write(f"{c}\t{sid}\t{bp}\t{value}\n")


def read_ldscores(files, include_chromosome=False, *, allow_positional=False):
    frames = []
    for path, requested_chromosome in files:
        header, delimiter = _table_header(path)
        lookup = {str(name).lower(): str(name) for name in header.columns}
        snp = next((lookup[name] for name in ("snp", "rsid", "id") if name in lookup), None)
        score = next(
            (lookup[name] for name in ("l2", "ldscore", "ld_score", "ldscores") if name in lookup), None
        )
        chrom = next((lookup[name] for name in ("chr", "chromosome", "chrom") if name in lookup), None)
        if allow_positional and (snp is None or score is None) and len(header.columns) >= 4:
            snp, score = header.columns[1], header.columns[3]
        if snp is None or score is None:
            raise ValueError("LD-score file {} requires SNP and L2 columns.".format(path))
        columns = {snp: "SNP", score: "L2"}
        if chrom is not None:
            columns[chrom] = "CHR"
        frame = read_columns(path, list(columns), delimiter=delimiter, dtype={snp: str}).rename(
            columns=columns
        )
        if chrom is not None:
            chromosome = _chromosome_numbers(frame["CHR"])
            if requested_chromosome is not None and np.any(
                np.isfinite(chromosome) & (chromosome != requested_chromosome)
            ):
                raise ValueError("{} contains CHR values inconsistent with its @ chromosome.".format(path))
            frame["CHR"] = chromosome
        else:
            frame["CHR"] = requested_chromosome if requested_chromosome is not None else np.nan
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    data = data.loc[data["SNP"].notna()].copy()
    if data["SNP"].duplicated().any():
        raise ValueError("LD-score files must have unique SNP IDs.")
    data["L2"] = _numeric(data["L2"])
    data = data.set_index("SNP")
    return data if include_chromosome else data["L2"]


def read_direct(files):
    """Read snipar DGE estimates in original phenotype/allele units."""
    if isinstance(files, (str, Path)):
        files = [files]
    result = []
    for file in files:
        if h5py.is_hdf5(str(file)):
            with h5py.File(file, "r") as fh:
                cols = list(fh["estimate_cols"].asstr()[:].ravel())
                if "direct" not in cols:
                    raise ValueError(f"No direct effect in {file}")
                j = cols.index("direct")
                data = pd.DataFrame(fh["bim"].asstr()[:, :5], columns=VARIANT)
                data["beta"] = fh["estimate"][:, j]
                data["se"] = fh["estimate_ses"][:, j]
        else:
            header, sep = _table_header(file)
            names = resolve_columns(header.columns)
            keys = ["CHR", "SNP", "pos", "A1", "A2", "direct_Beta", "direct_SE"]
            missing = [key for key in keys if key not in names]
            if missing:
                raise ValueError(f"{file} missing required columns {', '.join(missing)}")
            fields = {names[key]: label for key, label in zip(keys, [*VARIANT, "beta", "se"])}
            data = read_columns(
                file,
                list(fields),
                delimiter=sep,
                keep_default_na=False,
                dtype={names[k]: str for k in ("SNP", "A1", "A2")},
            ).rename(columns=fields)
        data["chrom"] = data.chrom.map(chromosome_label)
        data["pos"] = pd.to_numeric(data.pos, errors="raise").astype(np.int64)
        for field in ("beta", "se"):
            data[field] = pd.to_numeric(data[field], errors="coerce")
        result.append(data)
    if not result:
        raise ValueError("No summary files")
    data = pd.concat(result, ignore_index=True)
    if data.duplicated(["chrom", "snp"]).any():
        raise ValueError("Duplicate chromosome/SNP identifiers in summary files")
    return data


def variance_from_summaries(paths):
    """Use snipar's own model phenotype scale; text effective N and effects are rounded."""
    variances = []
    for path in paths:
        if h5py.is_hdf5(path):
            with h5py.File(path, "r") as f:
                sigmas = [float(f[key][()]) for key in f if key.startswith("sigma_")]
            if not sigmas:
                return None
            variances.append(sum(sigmas))
        else:
            header, sep = _table_header(path)
            names = resolve_columns(header.columns)
            required = ("freq", "direct_SE", "direct_N")
            if not set(required).issubset(names):
                return None
            fields = {names[k]: k for k in required}
            d = read_columns(path, list(fields), delimiter=sep).rename(columns=fields)
            a = 2 * d.freq * (1 - d.freq) * d.direct_SE**2 * d.direct_N
            ok = np.isfinite(a) & (a > 0)
            if not ok.any():
                return None
            variances.append(float(a[ok].median()))
    med = float(np.median(variances))
    if not np.isfinite(med) or med <= 0 or any(abs(v / med - 1) > 0.02 for v in variances):
        return None
    return med


def read_text_header(path, delimiter=None, *, comments=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if comments:
                line = line.partition(comments)[0]
            if line.strip():
                return line.strip().split(delimiter)
    return []
