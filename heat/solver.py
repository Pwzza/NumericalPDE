"""FTCS and Crank--Nicolson on a uniform unit interval or unit square.

N means subintervals per coordinate, not interior nodes. Boundary values are
homogeneous Dirichlet and eliminated from the linear system. All quantities
are nondimensional. Sparse LU is factored once per fixed time step.
"""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import splu


@dataclass
class Grid:
    n: int
    dim: int = 2
    kappa: float = 1.0

    def __post_init__(self):
        if self.n < 2 or self.dim not in (1, 2) or self.kappa <= 0:
            raise ValueError('Require N >= 2, dimension 1 or 2, and kappa > 0.')
        self.h = 1.0 / self.n
        self.m = self.n - 1
        self.shape = (self.m,) * self.dim
        self.dof = self.m ** self.dim
        x = np.arange(1, self.n) * self.h
        self.coords = (x,) if self.dim == 1 else np.meshgrid(x, x, indexing='ij')

    def matrix(self):
        d = diags([np.ones(self.m-1), -2*np.ones(self.m), np.ones(self.m-1)], [-1,0,1], format='csc')
        if self.dim == 2:
            ident = eye(self.m, format='csc')
            d = kron(d, ident, format='csc') + kron(ident, d, format='csc')
        return self.kappa / self.h**2 * d

    def laplacian(self, u):
        """Matrix-free stencil, including zero boundary neighbours."""
        a = np.asarray(u).reshape(self.shape)
        out = -2*self.dim*a.copy()
        if self.dim == 1:
            out[1:] += a[:-1]
            out[:-1] += a[1:]
        else:
            out[1:,:] += a[:-1,:]
            out[:-1,:] += a[1:,:]
            out[:,1:] += a[:,:-1]
            out[:,:-1] += a[:,1:]
        return self.kappa / self.h**2 * out.ravel()

    def eigenvalue(self, modes):
        return -4*self.kappa/self.h**2 * sum(np.sin(p*np.pi/(2*self.n))**2 for p in modes)

    def spectral_dt_limit(self):
        return 2 / abs(self.eigenvalue((self.n-1,)*self.dim))

    def mode(self, modes):
        v = np.ones(self.shape)
        for x,p in zip(self.coords,modes):
            v *= np.sin(p*np.pi*x)
        return v.ravel()

    def padded(self, u):
        return np.pad(np.asarray(u).reshape(self.shape), 1)


def l2(grid, u):
    """Discrete, grid-weighted L2 norm; this is not a continuous L2 integral."""
    return float(np.sqrt(grid.h**grid.dim * np.dot(u, u)))


def smooth(grid, t=0., multimode=False):
    modes = (1,)*grid.dim
    u = np.exp(-grid.kappa*np.pi**2*sum(p*p for p in modes)*t)*grid.mode(modes)
    if multimode:
        modes = (3,) if grid.dim == 1 else (3,2)
        u += .25*np.exp(-grid.kappa*np.pi**2*sum(p*p for p in modes)*t)*grid.mode(modes)
    return u


def polynomial(grid):
    """u*=exp(-t) phi, with analytic f=u_t-kappa*Delta u.

    Central second differences differentiate each quadratic coordinate exactly.
    This removes spatial truncation error from the temporal refinement test.
    """
    p = [x*(1-x) for x in grid.coords]
    phi = p[0] if grid.dim == 1 else p[0]*p[1]
    lap = -2*np.ones_like(phi) if grid.dim == 1 else -2*(p[0]+p[1])
    forcing = (-phi-grid.kappa*lap).ravel()
    return phi.ravel(), lambda t: np.exp(-t)*forcing


def solve(grid, method, initial, final_time, steps, source=None, record=False, allow_unstable=False):
    if method not in ('FTCS','CN') or steps < 1 or final_time <= 0:
        raise ValueError('Invalid method, time or step count.')
    dt = final_time / steps  # uniform full steps; no shortened final step
    if method == 'FTCS' and dt > grid.spectral_dt_limit()*(1+1e-12) and not allow_unstable:
        raise ValueError('FTCS exceeds the finite-grid spectral stability limit.')
    u = np.array(initial,dtype=float,copy=True).ravel()
    if u.size != grid.dof:
        raise ValueError('Initial array does not match interior grid.')
    if method == 'CN':
        a = grid.matrix()
        left = eye(grid.dof,format='csc') - .5*dt*a
        right = eye(grid.dof,format='csc') + .5*dt*a
        factor = splu(left,permc_spec='COLAMD')
    snapshots = [u.copy()] if record else None
    for step in range(steps):
        t = step*dt
        if method == 'FTCS':
            u += dt*grid.laplacian(u)
            if source is not None:
                u += dt*source(t)
        else:
            rhs = right @ u
            if source is not None:
                rhs += .5*dt*(source(t)+source(t+dt))
            u = factor.solve(rhs)
        if record:
            snapshots.append(u.copy())
    return (u, np.asarray(snapshots)) if record else u
