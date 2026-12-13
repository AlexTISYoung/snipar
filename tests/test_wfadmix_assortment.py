import csv

import numpy as np
import pytest

from snipar.wfadmix.simulate import paired_founders, run


def test_spouse_matching_changes_both_correlations():
    rs = {}
    for mode in ("random", "ancestry", "phenotype", "both"):
        q, u, trait = paired_founders(np.random.default_rng(821), 10000, "match_" + mode)
        assert q.shape == u.shape == trait.shape == (10000, 2)
        rs[mode] = np.array([np.corrcoef(x.T)[0, 1] for x in (q, trait)])
    assert np.max(abs(rs["random"])) < .05
    assert rs["both"][1] > rs["ancestry"][1] + .35
    assert rs["both"][0] > rs["phenotype"][0] + .35
    assert np.min(rs["both"]) > .55
    with pytest.raises(ValueError):
        paired_founders(np.random.default_rng(1), 1, "unknown")


def test_null_and_recruitment_outputs(tmp_path):
    run(tmp_path, families=110, reps=3, scenarios=["match_both", "match_null", "match_enrolled"])
    with (tmp_path/"diagnostics.tsv").open() as f:
        ds = {r["scenario"]: r for r in csv.DictReader(f, delimiter="\t")}
    assert float(ds["match_both"]["enrollment"]) == 1
    assert float(ds["match_enrolled"]["enrollment"]) < .8
    assert float(ds["match_null"]["source_contrast"]) == 0
    with (tmp_path/"summary.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["scenario"] == "match_null":
                assert float(r["direct_target"]) == 0
