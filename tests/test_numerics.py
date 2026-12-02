"""Independent identities and failure tests, rather than copies of the solver."""
import unittest
import numpy as np
from scipy.linalg import expm
from heat.solver import Grid, solve, polynomial, l2


class HeatChecks(unittest.TestCase):
    def test_one_interior_node(self):
        g=Grid(2,1)
        self.assertAlmostEqual(solve(g,'FTCS',[1],.01,1)[0],.92)
        self.assertAlmostEqual(solve(g,'CN',[1],.01,1)[0],.96/1.04)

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
            for method,factor in [('FTCS',1+dt*lam),('CN',(1+dt*lam/2)/(1-dt*lam/2))]:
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


if __name__=='__main__': unittest.main()
