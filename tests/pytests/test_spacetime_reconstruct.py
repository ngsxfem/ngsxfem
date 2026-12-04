"""
ReconstructGFInTime: continuous reconstruction in time of a function that is discontinuous in
time (discontinuous Galerkin method in time), u_rec = u - [u] R with the jump [u] at the begin of
the time slab and the Radau polynomial R.
"""
import pytest
from ngsolve import *
from ngsolve.meshes import MakeStructured2DMesh
from xfem import *

ngsglobals.msg_level = 1


def radau(k):
    """Radau polynomial of degree k + 1 on (0,1): R(0) = 1, R(1) = 0, orthogonal to P_{k-1}"""
    s = 2 * tref - 1
    legendre = [CF(1), s]
    for n in range(1, k + 1):
        legendre.append(((2 * n + 1) * s * legendre[n] - n * legendre[n - 1]) / (n + 1))
    return (-1)**(k + 1) / 2 * (legendre[k + 1] - legendre[k])


def norm2(cf, mesh):
    return Integrate(InnerProduct(cf, cf) * dxtref(mesh, time_order=10), mesh)


@pytest.mark.parametrize("k", [0, 1, 2, 3])
def test_reconstruction(k):
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    V = H1(mesh, order=2)
    gfu = GridFunction(ScalarTimeFE(k) * V)
    gfu_rec = GridFunction(ScalarTimeFE(k + 1) * V)
    u_initial = GridFunction(V)
    gfu.Set((1 + tref**k) * x + (1 - tref)**k * y**2)
    u_initial.Set(x * y)
    ReconstructGFInTime(gfu, u_initial, gfu_rec)

    jump = fix_tref(gfu, 0) - u_initial
    assert norm2(gfu_rec - (gfu - jump * radau(k)), mesh) < 1e-20
    # continuous in time: the initial values at the begin, the function itself at the end
    assert Integrate((CreateTimeRestrictedGF(gfu_rec, 0) - u_initial)**2 * dx, mesh) < 1e-20
    assert Integrate((CreateTimeRestrictedGF(gfu_rec, 1) - CreateTimeRestrictedGF(gfu, 1))**2 * dx, mesh) < 1e-20
    # the time derivative of the reconstruction contains the jump: for all v of degree k in time
    #   int dt(u_rec) v = int dt(u) v + [u] v(0)
    jump_begin = CreateTimeRestrictedGF(gfu, 0) - u_initial
    for j in range(k + 1):
        v = tref**j * (1 + x)
        v_begin = (1 + x) if j == 0 else 0
        lhs = Integrate(dtref(gfu_rec) * v * dxtref(mesh, time_order=10), mesh)
        rhs = Integrate(dtref(gfu) * v * dxtref(mesh, time_order=10), mesh)
        rhs += Integrate(jump_begin * v_begin * dx, mesh)
        assert lhs == pytest.approx(rhs, abs=1e-12)
    # no jump: the function itself
    RestrictGFInTime(spacetime_gf=gfu, reference_time=0, space_gf=u_initial)
    ReconstructGFInTime(gfu, u_initial, gfu_rec)
    assert norm2(gfu_rec - gfu, mesh) < 1e-20


def test_reconstruction_on_product_space():
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    V, Q, N = VectorH1(mesh, order=2), H1(mesh, order=1), NumberSpace(mesh)
    X = V * Q * N
    gf = GridFunction(ScalarTimeFE(1) * X)
    gf_initial = GridFunction(X)
    funcs = [CF((tref * x**2, y)), (1 + tref) * x, CF(3 - tref)]
    initial = [CF((y, x)), x + y, CF(2)]
    for component, func in zip(gf.components + gf_initial.components, funcs + initial):
        component.Set(func)
    # the time finite elements of the components may differ
    gf_rec = GridFunction((ScalarTimeFE(2) * V) * (ScalarTimeFE(3) * Q) * (ScalarTimeFE(2) * N))
    ReconstructGFInTime(gf, gf_initial, gf_rec)
    for component, func, init in zip(gf_rec.components, funcs, initial):
        assert norm2(component - (func - (fix_tref(func, 0) - init) * radau(1)), mesh) < 1e-20


def test_spaces_that_do_not_match():
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    V, Q = H1(mesh, order=2), H1(mesh, order=1)
    gfu = GridFunction(ScalarTimeFE(1) * V)
    gfu_rec = GridFunction(ScalarTimeFE(2) * V)
    with pytest.raises(Exception, match="order of gf_rec is 1"):
        ReconstructGFInTime(gfu, GridFunction(V), gfu)
    with pytest.raises(Exception, match="do not match"):
        ReconstructGFInTime(gfu, GridFunction(Q), gfu_rec)
    with pytest.raises(Exception, match="do not match"):
        ReconstructGFInTime(gfu, GridFunction(V), GridFunction(ScalarTimeFE(2) * Q))
    with pytest.raises(Exception, match="not a space-time space"):
        ReconstructGFInTime(GridFunction(V), GridFunction(V), gfu_rec)
    with pytest.raises(Exception, match="initial values does not match"):
        ReconstructGFInTime(GridFunction(ScalarTimeFE(1) * (V * Q)), GridFunction(V * Q * Q),
                            GridFunction(ScalarTimeFE(2) * (V * Q)))
