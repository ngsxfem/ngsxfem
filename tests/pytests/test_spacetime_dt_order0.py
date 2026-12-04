"""
Regression test: time derivatives of space-time functions with a time FE of order 0.

ScalarTimeFE(0) is constant in time, hence dtref(u) and its second derivative must vanish.
Before the fix in SpaceTimeFE<D>::CalcDtShape / CalcDDtShape the shortcut for order 0 in
GenericCalcShape returned the spatial shape (time factor 1) also for time derivatives,
so that Integrate(dtref(1) * dxtref) gave 1 instead of 0.
"""
import pytest
from ngsolve import *
from xfem import *
from netgen.geom2d import unit_square


@pytest.mark.parametrize("k_t", [0, 1, 2])
def test_dtref_of_constant_vanishes(k_t):
    mesh = Mesh(unit_square.GenerateMesh(maxh=0.5))
    st = ScalarTimeFE(k_t) * L2(mesh, order=1)
    gf = GridFunction(st)
    gf.vec[:] = 1.0
    assert abs(Integrate(gf * dxtref(mesh, time_order=4), mesh) - 1.0) < 1e-12
    assert abs(Integrate(dtref(gf) * dxtref(mesh, time_order=4), mesh)) < 1e-12


def test_dtref_matrix_order0_is_zero():
    mesh = Mesh(unit_square.GenerateMesh(maxh=0.5))
    st = ScalarTimeFE(0) * L2(mesh, order=2)
    u, v = st.TnT()
    a = BilinearForm(st)
    a += dtref(u) * v * dxtref(mesh, time_order=2)
    a.Assemble()
    rows, cols, vals = a.mat.COO()
    assert max([abs(x) for x in vals] + [0.0]) < 1e-14
