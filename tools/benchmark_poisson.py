"""Reproducible microbenchmark for the 2.8.8 -> 2.8.9-dev Poisson change."""
from pathlib import Path
import sys
import time

import numpy as np
from threadpoolctl import threadpool_limits

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'src'))
from mixture_kinetics import MixtureSlab


def one(n, times=100):
    rng=np.random.default_rng(3)
    obj=MixtureSlab.__new__(MixtureSlab)
    obj.cells=n;obj.dz=.012/n
    obj.cfg={'electric_field': {'mode':'poisson','left_potential_V':2.,'right_potential_V':-1.}}
    obj.bound={'kind':'vacuum'}
    obj.charges=np.array([1.])
    obj.P=rng.random((n,1,1,1))*1e10
    obj.F=rng.random((n,2,3))*1e9
    def dense():
        z=obj.dz*.01
        rho=(obj.n@obj.charges-obj.F.sum(axis=(1,2)))*1.602176634e-19*1e6
        A=2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1)
        A[0,0]+=1;A[-1,-1]+=1
        b=rho*z*z/8.8541878128e-12
        b[0]+=4.;b[-1]-=2.
        u=np.linalg.solve(A,b)
        faces=np.r_[-2*(u[0]-2.)/z,-np.diff(u)/z,-2*(-1.-u[-1])/z]
        return .5*(faces[:-1]+faces[1:])/100
    with threadpool_limits(limits=1):
        a=dense();b=obj.field_E()
        assert np.allclose(a,b,rtol=1e-9,atol=1e-9)
        t=time.perf_counter()
        for _ in range(max(3,times//10)):dense()
        full=(time.perf_counter()-t)/max(3,times//10)
        t=time.perf_counter()
        for _ in range(times):obj.field_E()
        band=(time.perf_counter()-t)/times
    print(f'{n:5d} cells: dense={full*1e3:8.3f} ms, banded={band*1e3:8.3f} ms, speedup={full/band:.1f}x')


if __name__=='__main__':
    for n in (16,64,256):one(n)
