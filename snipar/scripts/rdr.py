"""Estimate additive variance using observed Mendelian segregation in siblings, duos and trios."""
import argparse
import sys

from snipar import rdr, rdr_inputs


def main(argv=None):
    argv=list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["sibling-hbd"]:
        from snipar.rdr_sibling_hbd import main as sibling_hbd
        return sibling_hbd(argv[1:])
    if argv[:1] == ["balance"]:
        from snipar.rdr_balance import main as balance
        return balance(argv[1:])
    if argv[:1] == ["axc"]:
        from snipar.rdr_axc import main as axc
        return axc(argv[1:])
    if argv[:1] == ["ibd-meta"]:
        from snipar.rdr_ibd_meta import main as meta_ibd
        return meta_ibd(argv[1:])
    if argv[:1] == ["sharing-test"]:
        from snipar.rdr_power.sharing import main as sharing_test
        return sharing_test(argv[1:])
    if argv[:1] == ["report"]:
        from snipar.rdr_report import main as report
        return report(argv[1:])
    if argv[:1] == ["standardize"]:
        from snipar.rdr_scale import main as standardize
        return standardize(argv[1:])
    if argv[:1] == ["screen"]:
        from snipar.rdr_screen import main as screen
        return screen(argv[1:])
    if argv[:1] == ["plan"]:
        from snipar.rdr_plan import main as plan
        return plan(argv[1:])
    if argv[:1] in (["snp-grm"], ["snp-rhe"]):
        from snipar.rdr_snp_matrices import main as build_snp_grm
        return build_snp_grm(argv[1:], randomized=argv[0] == "snp-rhe")
    if argv[:1] == ["snp-rg-report"]:
        from snipar.rdr_rg_report import main as report_correlations
        return report_correlations(argv[1:])
    if argv[:1] == ["snp-rg-meta"]:
        from snipar.rdr_rg_meta import main as meta_correlations
        return meta_correlations(argv[1:])
    if argv[:1] == ["snp-rg"]:
        from snipar.rdr_rg_cli import main as fit_correlations
        return fit_correlations(argv[1:])
    if argv[:1] == ["snp-fit"]:
        from snipar.rdr_snp_fit import main as fit_snp_components
        return fit_snp_components(argv[1:])
    if argv[:1] in (["reml"],["reml-grm"],["reml-prepare"]):
        from snipar import rdr_reml
        return {"reml":rdr_reml.main,"reml-grm":rdr_reml.grm_main,"reml-prepare":rdr_reml.prepare_main}[argv[0]](argv[1:])
    if argv[:1] in (["joint"], ["joint12"]):
        from snipar.rdr_power.cli import main as likelihood_joint
        return likelihood_joint(argv[1:], joint12=argv[0]=="joint12")
    if argv[:1]==["mask-parents"]:
        from snipar.rdr_mask import main as mask_parents
        return mask_parents(argv[1:])
    p=argparse.ArgumentParser(prog="snipar-rdr",description=__doc__)
    commands=p.add_subparsers(dest="command",required=True)
    commands.add_parser("sibling-hbd",help="integrate native sibling IBD and HBD posteriors on the analysis mask")
    compact=commands.add_parser("pack",help="make a separate lossless design for faster repeated fits")
    compact.add_argument("--design", required=True)
    compact.add_argument("--out", required=True)
    d=commands.add_parser("design",help="build a phenotype-independent disk-backed cache of observed IBD moments")
    for k in ("pedigree","genotyped","segments","mask","out"):
        d.add_argument("--"+k,required=True)
    d.add_argument("--pack-pairs", action=argparse.BooleanOptionalAction,
                   help="Use lossless numerical blocks. Automatic for large designs. "
                        "Use --no-pack-pairs for row-wise SQLite storage.")
    d.add_argument("--hbd",help="observed within-person IBD tracts, complete on the same callable mask; enables self-adjusted sibling sum and difference")
    d.add_argument("--sibling-states",help="Full-sib IBD state intervals in cM with --hbd, or output from sibling-hbd. Supply --hbd for other people.")
    d.add_argument("--copy-reference", action="store_true",
                   help="research option for ≥3 siblings. Count distinct observed copies once on untyped sides. Requires --sibling-states")
    d.add_argument("--origins",help="child-parent-copy intervals for the one-typed-parent contribution")
    d.add_argument("--origin-policy",choices=("partial","fallback","strict"),default="partial")
    d.add_argument("--origin-labels",help="biological paternal copy relative to IBD haplotypes (child_id,chrom,start_cm,end_cm,paternal_hap); also supplies typed parent calls")
    from snipar.rdr_power.policy import DUO_THRESHOLD
    d.add_argument("--origin-resolved", action=argparse.BooleanOptionalAction, default=None,
                   help=f"Cache parental-origin sharing for joint12. Automatic when at least {100*DUO_THRESHOLD:g}%% of "
                        "eligible children have one usable typed parent after origin filtering. "
                        "Use --no-origin-resolved to save disk space.")
    d.add_argument("--tmpdir",help="disk for sorting normalized haplotype segments")
    h=commands.add_parser("add-hbd",help="attach measured autozygosity and recompute sibling and complete-trio self-relatedness")
    for k in ("design","hbd","segments","mask","out"):
        h.add_argument("--"+k,required=True)
    h.add_argument("--tmpdir")
    f=commands.add_parser("fit",help="[legacy diagnostic] fit the 7-score sibling and across-family segregation estimator (use joint12 for primary GRDR)")
    f.add_argument("--phenotypes", "--phenofile", required=True)
    for k in ("design","out"):
        f.add_argument("--"+k,required=True)
    f.add_argument("--pheno", "--phen", "--trait", dest="trait", default="y")
    rdr_inputs.add_sample_options(f)
    f.add_argument("--covariates",nargs="*",default=[])
    which=f.add_mutually_exclusive_group()
    which.add_argument("--cross-only",dest="include_within",action="store_false",help="report only the six across-family scores")
    which.add_argument("--include-within",dest="include_within",action="store_true",help=argparse.SUPPRESS)
    f.set_defaults(include_within=True)
    f.add_argument("--strict-siblings",action="store_true",help="restrict sibling fits to locally coherent dyads as a measurement check")
    f.add_argument("--trio-grms",help="external NPZ with complete-trio IDs and measured R,B,C matrices; optional for a version 0.3 cache")
    f.add_argument("--weights",help="prespecified raw score coefficients in TSV columns component and coefficient")
    f.add_argument("--ibd2",action="store_true",help="adjust the sibling moments for IBD2")
    f.add_argument("--denominator",choices=("qr","q2"),default="qr",
                   help="qr uses the IV first stage; q2 requires calibrated, complete segregation coverage")
    f.add_argument("--min-first-stage-f",type=float,default=10.,
                   help="omit weak signed derivatives from GMM; squared block-based signal-to-noise threshold")
    commands.add_parser("balance",help="check signed IBD against parental sharing in a completed design, without phenotypes")
    commands.add_parser("axc",help="test whether the IBD slope varies with a measured or imputed family exposure")
    commands.add_parser("sharing-test",help="compare within-sibship and between-family IBD estimates from a saved joint12 fit")
    commands.add_parser("ibd-meta",help="pool common, within-sibship and between-family IBD estimates across studies")
    commands.add_parser("report",help="check matching cohort outputs and prepare a local summary for review")
    commands.add_parser("standardize",help="adjust screened traits for ancestry-dependent means and variances in held-out pedigrees")
    commands.add_parser("screen",help="screen all available phenotypes and intersections for observed family information")
    commands.add_parser("plan",help="count measured families and estimate SNP kernel storage before fitting")
    commands.add_parser("snp-rhe", help="randomized marker analysis from genotypes or saved SNP matrices")
    commands.add_parser("snp-grm", help="build genotype and observed transmission matrices from typed SNPs")
    commands.add_parser("snp-rg-report", help="prepare a local pair inventory or signed estimates for review")
    commands.add_parser("snp-rg-meta", help="pool signed covariance estimates from independent cohorts before forming ratios")
    commands.add_parser("snp-rg", help="estimate segregation covariance and correlation for all or selected trait pairs")
    commands.add_parser("snp-fit", help="estimate direct variance from SNPs, optionally jointly with segment IBD")
    commands.add_parser("joint12",help="[primary IBD GRDR] select by family composition, using squared sums and contrast REML for siblings alone")
    commands.add_parser("joint",help="[legacy diagnostic] combine original sibling/RDR likelihood scores with mixed-family segregation")
    commands.add_parser("reml",help="fit one observed family restricted likelihood with variance-component SEs")
    commands.add_parser("reml-grm",help="construct observed diploid IBD and autozygosity for family REML")
    commands.add_parser("reml-prepare",help="cache a joint REML design on a common phenotype mask")
    commands.add_parser("mask-parents",help="audit segregation scores in parent-masked trios")
    a=rdr_inputs.resolve_columns(p.parse_args(argv))
    if a.command=="pack":
        from snipar.rdr_blocks import pack
        meta = pack(a.design, a.out)
        print(f"Packed {meta['cross_pairs']:,} child pairs in a new design.")
    elif a.command=="design":
        s=rdr.build_design(a)
        print(f"Cached {s['people']} genotyped children and {s['cross_pairs']} informative cross-family child pairs.")
        policy = s["origin_cache_policy"]
        if policy["enabled"] and policy["request"] == "auto":
            print(f"Included parental-origin scores for a design with {policy['fraction']:.1%} "
                  "effective duos. The final estimator depends on the measured sample.")
    elif a.command=="add-hbd":
        info=rdr.rdr_hbd.add_hbd(a)
        print(f"Prepared self-adjusted additive predictor in {info['sib_pairs']} full-sibling dyads.")
    else:
        fits,_,qc=rdr.fit_files(a)
        for v in fits:
            se="unavailable" if v["se"] is None else f"{v['se']:.5g}"
            print(f"{v['estimator']}   h2 {v['h2']:.6g}   SE {se}")
        primary=qc.get("primary",qc["cross_primary"])
        if primary:
            print(f"Primary estimator: {primary}.")
        if qc["cross_primary"] is None:
            print("Cross-family slope is unidentified on this observed design.",file=sys.stderr)
        elif qc["cross_primary"]=="cross_pooled":
            print("Cross-family weights defaulted to prespecified pooling: "+qc["adaptive_status"]["cross"],file=sys.stderr)


if __name__=="__main__":
    main()
