"""Independent identities and failure tests, rather than copies of the solver."""
import unittest
import numpy as np
from scipy.linalg import expm
from heat.solver import Grid, solve, polynomial, l2
from heat.benchmark import select


class HeatChecks(unittest.TestCase):
    def test_one_interior_node(self):
        g=Grid(2,1)
        self.assertAlmostEqual(solve(g,'FTCS',[1],.01,1)[0],.92)
        self.assertAlmostEqual(solve(g,'CN',[1],.01,1)[0],.96/1.04)
        self.assertAlmostEqual(solve(g,'BTCS',[1],.01,1)[0],1/1.08)
        self.assertAlmostEqual(solve(g,'BTCS',[1],.01,1,
                                     source=lambda t: np.array([100*t]))[0],1.01/1.08)

    def test_hand_matrix_2d(self):
        g=Grid(3,2)
        expected=9*np.array([[-4,1,1,0],[1,-4,0,1],[1,0,-4,1],[0,1,1,-4]])
        np.testing.assert_allclose(g.matrix().toarray(),expected)
        np.testing.assert_allclose(g.laplacian(np.arange(4.)),expected@np.arange(4.))

    def test_eigenmodes_and_amplification(self):
        for dim in (1,2):
            g=Grid(12,dim)
            p=(3,)*dim
            v=g.mode(p); lam=g.eigenvalue(p); dt=.0001
            np.testing.assert_allclose(g.laplacian(v),lam*v,atol=1e-12)
            for method,factor in [('FTCS',1+dt*lam),('BTCS',1/(1-dt*lam)),
                                  ('CN',(1+dt*lam/2)/(1-dt*lam/2))]:
                np.testing.assert_allclose(solve(g,method,v,3*dt,3),factor**3*v,atol=1e-13)

    def test_manufactured_forcing_independent_stencil(self):
        for dim in (1,2):
            g=Grid(12,dim)
            phi,source=polynomial(g)
            np.testing.assert_allclose(g.matrix()@phi+source(0),-phi,atol=2e-13)

    def test_small_system_reference(self):
        g=Grid(5,2)
        u=np.random.default_rng(7).uniform(size=g.dof)
        exact=expm(.01*g.matrix().toarray())@u
        errors=[l2(g,solve(g,'CN',u,.01,n)-exact) for n in (20,40)]
        self.assertTrue(3.8<errors[0]/errors[1]<4.2)

    def test_direct_solves_agree_with_dense_equations(self):
        g = Grid(5, 2)
        dt = .011
        u = np.arange(g.dof, dtype=float) / g.dof
        A = g.matrix().toarray()
        I = np.eye(g.dof)
        for method, weight in (('BTCS', 1), ('CN', .5)):
            left = I - weight*dt*A
            rhs = (I+(1-weight)*dt*A)@u
            result = solve(g, method, u, dt, 1)
            np.testing.assert_allclose(result, np.linalg.solve(left, rhs), atol=1e-13)
            residual = np.linalg.norm(left@result-rhs, np.inf)
            scale = np.linalg.norm(left,np.inf)*np.linalg.norm(result,np.inf)+np.linalg.norm(rhs,np.inf)
            self.assertLess(residual/scale, 1e-13)

    def test_boundary_and_maximum_principle(self):
        g=Grid(16,2)
        initial=np.random.default_rng(3).uniform(size=g.dof)
        u,hist=solve(g,'FTCS',initial,.01,20,record=True)
        self.assertGreaterEqual(hist.min(),-1e-14)
        self.assertLessEqual(hist.max(),initial.max()+1e-14)
        self.assertTrue(np.all(g.padded(u)[[0,-1],:]==0))

    def test_instability_is_detectable(self):
        g=Grid(16,2); dt=1.02*g.spectral_dt_limit()
        v=g.mode((15,15))
        with self.assertRaises(ValueError): solve(g,'FTCS',v,dt,1)
        u=solve(g,'FTCS',v,20*dt,20,allow_unstable=True)
        self.assertGreater(l2(g,u),2*l2(g,v))

    def test_cn_can_be_negative_but_contracts_energy(self):
        g=Grid(16,2); v=np.zeros(g.shape); v[7,7]=1
        u=solve(g,'CN',v,10*g.h*g.h,1)
        self.assertLess(u.min(),0)
        self.assertLess(l2(g,u),l2(g,v.ravel()))

    def test_timing_selection_respects_stability_error_and_spike(self):
        base = dict(dimension=1, method='FTCS', N=16, steps=16,
                    stable=True, l2=5e-4, spike_pass=True)
        rows = [
            dict(base, stable=False, median_seconds=.001),
            dict(base, l2=.003, median_seconds=.002),
            dict(base, spike_pass=False, median_seconds=.003),
            dict(base, steps=18, median_seconds=.004),
            dict(base, steps=17, median_seconds=.004),
        ]
        choices = [row for row in select(rows)
                   if row['dimension']==1 and row['method']=='FTCS']
        normal, spike, tight, tight_spike = choices
        self.assertEqual(normal['median_seconds'], .003)
        self.assertEqual(spike['steps'], 17)
        self.assertFalse(tight['found'])
        self.assertFalse(tight_spike['found'])


if __name__=='__main__': unittest.main()
