"""The phase evidence is encoded in REF-count space, unlike VCF GT."""
import numpy as np
import pytest

from snipar.wfadmix.joint import joint_origin

h5py = pytest.importorskip("h5py")


def example(tmp_path):
    # Two children with only mother typed. Child x has A|G, y has G|A.
    # The first site has no joint fit, so baseline should survive there.
    base = tmp_path / "f1.ibd.posterior.hdf5"
    side = tmp_path / "f1.ibd.origin.hdf5"
    for path in (base, side):
        with h5py.File(path, "w") as h:
            h.attrs.update(format_version=1, chromosome="1")
            h["positions"] = [200]
            h["variant_ids"] = [b"s2"]
            if path == base:
                g = h.create_group("hbd/typed")
                g.attrs.update(version=1, phased=True)
                h["hbd/alleles"] = [[b"A", b"G"]]
                g["ids"] = [[b"x", b"y", b"", b"", b"", b"m"]]
                probs = np.full((1, 1, 4, 3), np.nan)
                probs[0, 0, :2, 0] = [.01, .99]
                probs[0, 0, :2, 2] = [.99, .99]
                g["phase"] = probs
            else:
                h["alleles"] = [[b"A", b"G"]]
                h["pairs"] = [[b"m", b"y"], [b"m", b"x"]]
                h["phase_evidence"] = np.array([[65], [17]], dtype=np.uint8)
    gt = np.tile([[0, 1], [1, 0], [0, 1]], (2, 1, 1))
    rows = [dict(family="F", child=k, parent1="m", parent2="", role1="mother", role2="") for k in "xy"]
    return (tmp_path / "f@.ibd.posterior.hdf5", "chr1", np.array([100, 200]), rows, [0,1],
            np.full((2,2), .55), np.zeros((2,2)), gt, dict(x=0,y=1,m=2), .9,
            [("s1","A","G"), ("s2","A","G")])


def test_joint_maternal_posterior_and_fallback(tmp_path):
    prob, counts = joint_origin(*example(tmp_path))
    np.testing.assert_allclose(prob, [[.55,.55],[.99,.01]])
    assert counts["joint_fallback_sites"] == 2
    assert counts["joint_resolved"] == counts["joint_copy_checks"] == 2


@pytest.mark.parametrize("field", ["parent", "role", "phase", "alleles", "variant", "sample"])
def test_joint_rejects_unaligned_files(tmp_path, field):
    args = example(tmp_path)
    if field == "parent":
        args[3][0]["parent1"] = "other"
    elif field == "role":
        args[3][0]["role1"] = "father"
    elif field == "phase":
        args[7][1, 0] = [1,0]
    elif field == "alleles":
        args[-1][1] = ("s2","G","A")
    elif field == "variant":
        args[-1][1] = ("s3","A","G")
    elif field == "sample":
        with h5py.File(tmp_path / "f1.ibd.posterior.hdf5", "r+") as h:
            h["hbd/typed/ids"][0,:2] = [b"a",b"b"]
    with pytest.raises(ValueError):
        joint_origin(*args)


def test_joint_conflicting_parent_copy_is_masked(tmp_path):
    args = example(tmp_path)
    with h5py.File(tmp_path / "f1.ibd.posterior.hdf5", "r+") as h:
        h["hbd/typed/phase"][0,0,0,2] = .01
    prob, counts = joint_origin(*args)
    assert counts["joint_copy_conflicts"] == 1
    assert prob[1,0] == .5
