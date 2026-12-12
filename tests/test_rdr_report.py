"""Only the intended cohort fields enter the local collaboration report."""
import json

import pytest

from snipar.scripts.rdr import main


def setup_case(tmp_path):
    groups = dict(
        S=dict(families=3, measured=6, measured_sibships=3, pairs=3, contrasts=3),
        D=dict(families=2, measured=2, measured_sibships=0, pairs=0, contrasts=0),
        T=dict(families=1, measured=2, measured_sibships=1, pairs=1, contrasts=1),
    )
    p = dict(
        origin_support_checked=False,
        traits={"local_education_field": dict(measured=10, measured_pairs=4, groups=groups)},
    )
    (tmp_path / "plan.json").write_text(json.dumps(p))
    q = dict(
        trait="local_education_field",
        covariates=["local_column"],
        people=10,
        measured_by_typed_parents={str(i): {"offspring": j} for i, j in enumerate((6, 2, 2))},
        sibling_pairs=4,
        reference_variance=2.0,
        interval_method="working",
        other="local_label",
    )
    (tmp_path / "h.qc.json").write_text(json.dumps(q))
    (tmp_path / "h.estimates.tsv").write_text(
        "method\th2\tadditive_variance\tworking_se\tinterval_method\tinterval_se\n"
        "joint12\t-0.06\t-0.12\t0.2\tworking\t0.2\n"
        "existing\t0.18\t0.36\t0.3\tworking\t0.3\n"
    )
    labels = ["common_snp", "residual_ibd", "total"]
    mat = [[0.04, -0.02, 0.02], [-0.02, 0.09, 0.07], [0.02, 0.07, 0.09]]
    rows = [
        dict(parameter=k, h2=z, fitted_se=e, trace_mcse=0.0)
        for k, z, e in zip(labels, [0.3, -0.4, -0.1], [0.2, 0.3, 0.3])
    ]
    weighted = [
        dict(parameter=k, weighted_h2=z, fitted_se=e, trace_mcse=0.0)
        for k, z, e in zip(labels, [0.2, -0.3, -0.1], [0.2, 0.3, 0.3])
    ]
    joint = dict(
        parameters=labels,
        covariance=mat,
        rows=rows,
        fit="phenotype",
        reweighting=dict(parameters=labels, covariance=mat, rows=weighted),
    )
    fit = dict(
        replicate="full",
        n=10,
        sibling_pairs=4,
        vp=2.0,
        native_ibd_grdr=dict(label="joint12-native", h2=-0.06, se=0.2),
        fitted_component_se=joint,
    )
    qc = dict(trait=q["trait"], covariates=q["covariates"], fits=[fit], complete_n=10, between_only=False)
    (tmp_path / "k.qc.json").write_text(json.dumps(qc))
    for filename, values, cname in [
        ("fitted_components", rows, "fitted"),
        ("fitted_weights", weighted, "weighted"),
    ]:
        path = tmp_path / f"k.{filename}.tsv"
        path.write_text(
            "\t".join(values[0].keys())
            + "\n"
            + "".join("\t".join(map(str, r.values())) + "\n" for r in values)
        )
        path = tmp_path / f"k.{cname}_covariance.tsv"
        path.write_text(
            "parameter\t"
            + "\t".join(labels)
            + "\n"
            + "".join(k + "\t" + "\t".join(map(str, r)) + "\n" for k, r in zip(labels, mat))
        )
    return [
        "report",
        "--plan",
        str(tmp_path / "plan.json"),
        "--analysis",
        "ea-v1",
        "--cohort",
        "SIM",
        "--trait",
        q["trait"],
        "--out",
        str(tmp_path / "private" / "out.json"),
    ]


def test_inventory(tmp_path):
    cmd = setup_case(tmp_path) + ["--scope", "inventory"]
    main(cmd)
    result = tmp_path / "private" / "out.json"
    x = json.loads(result.read_text())
    assert x["inventory"]["measured"] == 10 and "ibd" not in x
    assert "local_" not in result.read_text()
    with pytest.raises(SystemExit):
        main(cmd)
    assert x == json.loads(result.read_text())


@pytest.mark.parametrize("fitted", [True, False])
def test_report_with_markers(tmp_path, fitted):
    cmd = setup_case(tmp_path) + [
        "--scope",
        "genome",
        "--ibd",
        str(tmp_path / "h"),
        "--markers",
        str(tmp_path / "k"),
    ]
    main(cmd + (["--marker-weights", "fitted"] if fitted else []))
    data = (tmp_path / "private" / "out.json").read_text()
    assert "local_" not in data
    x = json.loads(data)
    assert x["ibd"]["precision_ratio"] == pytest.approx(2.25)
    assert x["markers"]["estimates"]["common_snp"]["h2"] == (0.2 if fitted else 0.3)
    assert x["markers"]["estimates"]["total"]["h2"] == -0.1
    assert x["markers"]["sampling_covariance"][0][1] == -0.02


@pytest.mark.parametrize(
    "error", ["anchor", "variance", "coverage", "matrix", "estimator", "counts", "scope", "code"]
)
def test_mismatch_is_rejected(tmp_path, error):
    cmd = setup_case(tmp_path) + [
        "--scope",
        "pilot",
        "--ibd",
        str(tmp_path / "h"),
        "--markers",
        str(tmp_path / "k"),
    ]
    path = tmp_path / "k.qc.json"
    obj = json.loads(path.read_text())
    fit = obj["fits"][0]
    if error == "anchor":
        fit["native_ibd_grdr"]["h2"] = 0.1
    elif error == "variance":
        fit["vp"] = 1.0
    elif error == "counts":
        fit["n"] = 8
    elif error == "matrix":
        fit["fitted_component_se"]["covariance"][1][0] = 0.03
    elif error == "coverage":
        obj["covariates"] = []
    elif error == "estimator":
        fit["native_ibd_grdr"]["label"] = "joint12"
    elif error == "scope":
        cmd[cmd.index("pilot")] = "inventory"
    elif error == "code":
        cmd[cmd.index("SIM")] = "=Copy()"
    path.write_text(json.dumps(obj))
    with pytest.raises(SystemExit):
        main(cmd)
    assert not (tmp_path / "private" / "out.json").exists()

def test_joint_report_requires_same_contrast_solver(tmp_path):
    cmd = setup_case(tmp_path) + [
        "--scope", "pilot", "--ibd", str(tmp_path / "h"), "--markers", str(tmp_path / "k")
    ]
    path = tmp_path / "h.qc.json"
    obj = json.loads(path.read_text())
    obj["working_component_diagnostics"] = {
        "pair_evaluation": {"contrast_solver": {"used": "controlled_lanczos"}}
    }
    path.write_text(json.dumps(obj))
    with pytest.raises(SystemExit):
        main(cmd)
    assert not (tmp_path / "private" / "out.json").exists()
