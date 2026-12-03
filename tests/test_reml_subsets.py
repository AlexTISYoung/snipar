"""Independent likelihood and standard-error checks when one REML data block vanishes."""
import unittest

import numpy as np
from scipy import linalg

from snipar.rdr_reml_subsets import fit_subset


def fixture(nc, nm, covariates, seed):
    rng = np.random.default_rng(seed)
    n = nc + nm
    g = rng.normal(size=(n,125))/np.sqrt(125)
    mid = np.zeros_like(g)
    mid[nc:] = rng.normal(size=(nm,125))/np.sqrt(125)
    a, b, c = g@g.T, mid@mid.T, g@mid.T + mid@g.T
    lam, rotation = linalg.eigh(a[:nc,:nc])
    u = linalg.block_diag(rotation.T,np.eye(nm))
    a, b, c = (u@k@u.T for k in (a,b,c))
    h = linalg.block_diag(np.zeros((nc,nc)),np.eye(nm))
    x = rng.normal(size=(n,covariates))
    y = rng.multivariate_normal(np.zeros(n),.8*a+.3*b+.17*c+.5*np.eye(n)+.1*h)
    design = dict(lam=lam, Rm=a[nc:,nc:], DR=a[:nc,nc:], Bm=b[nc:,nc:],
                  Cm=c[nc:,nc:], DC=c[:nc,nc:], Hm=h[nc:,nc:], Xc=x[:nc], Xm=x[nc:])
    kernels = {"a":a, "b":b, "c":c, "e":np.eye(n), "h":h}
    return design, y, x, kernels


class SubsetRemlTest(unittest.TestCase):
    def check_fit(self, nc, nm, covariates, seed, names, household=True):
        design,y,x,kernels = fixture(nc,nm,covariates,seed)
        fit = fit_subset(design,y[:nc],y[nc:],household=household)
        self.assertTrue(fit["converged"],fit)
        self.assertEqual(fit["names"],names)
        theta = fit["theta"]
        q = linalg.null_space(x.T) if x.shape[1] else np.eye(len(x))
        z = q.T@y
        k = [q.T@kernels[j]@q for j in names]

        def evaluate(t):
            v = sum(tj*kj for tj,kj in zip(t,k))
            fac = linalg.cho_factor(v,lower=True)
            precision = linalg.cho_solve(fac,np.eye(len(z)))
            rz = precision@z
            gradient = .5*np.array([np.vdot(precision,ki)-rz@ki@rz for ki in k])
            nll = .5*(np.linalg.slogdet(v)[1]+z@rz-len(z))
            return nll, gradient

        np.testing.assert_allclose(fit["nll"],evaluate(theta)[0],atol=1e-7)
        sep = 1e-5
        derivatives = [(evaluate(theta+sep*dirn)[1]-evaluate(theta-sep*dirn)[1])/(2*sep)
                       for dirn in np.eye(len(names))]
        approx = linalg.inv(np.stack(derivatives))
        np.testing.assert_allclose(fit["covariance"],approx,rtol=2e-5,atol=2e-6)
        self.assertAlmostEqual(fit["se_a"],np.sqrt(approx[0,0]),places=5)
        return fit

    def test_only_contrasts(self):
        self.check_fit(50,0,0,614429,["a","e"])

    def test_only_contrasts_with_covariates(self):
        self.check_fit(65,0,2,45,["a","e"])

    def test_only_means_original_rdr_and_aliased_household(self):
        fit = self.check_fit(0,70,1,291,["a","b","c","e"])
        self.assertIn("h",fit["dropped"])

    def test_one_contrast_and_trio_means(self):
        self.check_fit(1,75,1,128,["a","b","c","e"],household=False)

    def test_no_segregation_information(self):
        design=dict(lam=np.ones(5),Xc=np.ones((5,1)),Xm=np.empty((0,1)))
        with self.assertRaisesRegex(ValueError,"indistinguishable"):
            fit_subset(design,np.arange(5),[],False)


if __name__ == "__main__":
    unittest.main()
