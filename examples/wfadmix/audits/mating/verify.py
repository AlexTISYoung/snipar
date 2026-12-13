"""Numerical checks on synthetic haplotypes and the aggregate experiment."""
import argparse
import csv
from pathlib import Path
import numpy as np
from numba import njit
from mating import C, M, L, _moments, _offspring, _run, block, solve


@njit
def seeded_offspring(a, g, left, right):
    np.random.seed(828)
    return _offspring(a,g,left,right)


def numerical_checks():
    rng = np.random.default_rng(315)
    a = rng.integers(0, 2, (40, 2, L), dtype=np.uint8)
    g = rng.normal(size=a.shape)
    x = a.mean((1, 2))
    moments = _moments(a,g,x)
    da = a[:,0].astype(float)-a[:,1]
    dg = g[:,0]-g[:,1]
    j = np.arange(L)
    kernel = np.exp(-2*np.abs(np.subtract.outer(j,j))/M)
    kernel *= np.equal.outer(j//M,j//M)
    weighted = da@kernel
    np.testing.assert_allclose(moments[2], (da*dg).sum()/(da**2).sum())
    np.testing.assert_allclose(moments[3], (weighted*dg).sum()/(weighted*da).sum())
    np.testing.assert_allclose(moments[4], (weighted*da).sum()/(16*len(x)*L**2))
    # Perfectly co-located contributions with a known slope. This checks
    # recombination, units and both estimators without Monte Carlo noise.
    a[:,0,:],a[:,1,:] = 0,1
    g = 3.25*(a.astype(float)-.5)
    x = a.mean((1,2))
    source = _moments(a,g,x)
    np.testing.assert_allclose(source[:4], [3.25]*4)
    np.testing.assert_allclose(source[-1], 3.25**2)
    child_a, child_g = seeded_offspring(a,g,np.arange(20), np.arange(20,40))
    np.testing.assert_array_equal(child_g,3.25*(child_a-.5))
    z, y = child_a.mean((1,2)),child_g.mean((1,2))
    fit = solve([block((z-.5)[:,None],y,np.arange(40)//2,np.full((40,2),.5))])
    np.testing.assert_allclose(fit["beta"], [3.25])
    np.testing.assert_allclose(np.diff(y.reshape(-1,2),axis=1),3.25*np.diff(z.reshape(-1,2),axis=1))
    # A single homolog carrying known local effects gives a repeated-meiosis
    # check of map units independent of the analytical covariance routine.
    a = np.empty((2,2,L), np.uint8)
    a[:,0,:],a[:,1,:] = 1,0
    g = np.zeros_like(a,dtype=float)
    g[:,0,:M//4] = 2.
    expected = _moments(a,g,a.mean((1,2)))
    a,g = np.tile(a,(8000,1,1)),np.tile(g,(8000,1,1))
    child_a, child_g = seeded_offspring(a,g,np.arange(8000), np.arange(8000,16000))
    x = child_a.mean(-1).ravel() / 2
    y = child_g.mean(-1).ravel() / 2
    errors = (x-x.mean())*((y-y.mean())-expected[3]*(x-x.mean()))
    assert abs(errors.mean()) <= 6*errors.std()/np.sqrt(len(x))
    np.testing.assert_allclose(x.var(),expected[4],rtol=.04)
    # First cohort is genetically ancestry-invariant within sibships. The
    # kernel also checks this invariant on every population it creates.
    for _ in range(2):
        founders,series,observed = _run(600,3,340,1.,0.,.9,.8)
        assert np.isclose(founders[0],series[0,5])
        assert np.isclose(series[0,1],series[0,2])
    again = _run(600,3,340,1.,0.,.9,.8)
    for got,want in zip(again,(founders,series,observed)):
        np.testing.assert_array_equal(got,want)
    print("PASS dense kernel, perfect linkage and scale, repeated meioses and F1 eligibility")


def aggregate_checks(directory):
    for suite in ("primary", "extended", "replication"):
        def read(suffix):
            with (directory/f"{suite}_{suffix}.tsv").open() as f:
                return list(csv.DictReader(f,delimiter="\t"))
        founders, series, validation = map(read, ("founders","trajectory","validation"))
        keys = {(r["architecture"],r["mode"]) for r in founders}
        assert len(keys)==len(founders)==len(validation)
        assert max(int(r["cohort"]) for r in series)<=20
        assert len(keys)=={"primary":6,"extended":24,"replication":2}[suite]
        f2 = {(r["architecture"],r["mode"]): r for r in series if r["cohort"]=="2"}
        assert keys==set(f2)
        for r in founders:
            row = f2[(r["architecture"],r["mode"])]
            assert r["mixed_proportion"]==row["informative_fraction"]
            assert row["tag_admixed"]==row["local_gap"]
        for q in ("mixed_minus_prediction", "target_minus_mixed", "local_minus_mixed",
                  "trio_minus_target", "sib_minus_target", "chromosome_mse_residual"):
            z = max(abs(float(r[q])/float(r[q+"_mcse"])) for r in validation)
            print(f"{suite} {q} max |difference| / MCSE = {z:.2f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent,
                        help="Folder containing all three aggregate suites")
    opts = parser.parse_args()
    numerical_checks()
    aggregate_checks(opts.out)
