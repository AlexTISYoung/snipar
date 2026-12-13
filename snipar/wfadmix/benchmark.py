"""Numerical checks against supplied MCPS supplementary summaries."""
import hashlib
from pathlib import Path

from scipy.stats import chi2, ncx2


def power(n=29796, rho=.41, variance=.000385, beta=.5, alpha=.05, r=-.51):
    """Supplementary Note 2 pair approximation and one additional correlated regressor."""
    se = ((1-rho)/(n*variance))**.5
    ncp = (beta/se)**2
    critical = chi2.isf(alpha, 1)
    return dict(n_pairs=n, rho=rho, variance=variance, beta=beta, alpha=alpha,
                se=se, power=float(ncx2.sf(critical, 1, ncp)),
                iam_afr_correlation=r, adjusted_se=se/(1-r*r)**.5,
                adjusted_power=float(ncx2.sf(critical, 1, ncp*(1-r*r))))


def benchmark(path):
    from openpyxl import load_workbook
    path = Path(path)
    wb = load_workbook(path, data_only=True, read_only=True)
    try:
        tables = {}
        for sheet, col in [("ST3", 1), ("ST4", 2)]:
            rows = list(wb[sheet].values)
            if rows[1][col] != "IAM" or rows[2][col:col+2] != ("Estimate", "SE"):
                raise ValueError("Unexpected MCPS workbook layout")
            entries = []
            for i, row in enumerate(rows[3:], 4):
                if not row[0] or row[0] not in ("Height", "Educational attainment (4-level)",
                                              "Educational attainment (14-level z-score)", "EA (4-level)", "EA (14-level z-score)"):
                    continue
                if sheet == "ST4" and row[1] != "within-family effect":
                    continue
                beta, se = row[col:col+2]
                entries.append(dict(trait=row[0], row=i, beta=beta, se=se,
                                    per_10pp=beta/10, se_per_10pp=se/10))
            if not entries:
                raise ValueError("Missing benchmark rows")
            tables[sheet] = entries
    finally:
        wb.close()
    return dict(doi="10.1038/s41586-026-11039-9",
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                contrast="IAM replacing EUR conditional on AFR and EAS",
                ST3_population=tables["ST3"], ST4_within=tables["ST4"], height_pair_check=power())
