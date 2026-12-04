"""
ExtrapolateGFInTime: a space-time GridFunction is a polynomial in time on its time interval.
Another space-time GridFunction becomes this polynomial on another time interval.
"""
import pytest
from ngsolve import *
from ngsolve.meshes import MakeStructured2DMesh
from xfem import *

ngsglobals.msg_level = 1


def error2(gf, cf, mesh):
    return Integrate(InnerProduct(gf - cf, gf - cf) * dxtref(mesh, time_order=6), mesh)


def test_extrapolation_to_the_next_time_interval():
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)

    def u_exact(t):
        return (1 + t**2) * x + t * y**2

    fes = ScalarTimeFE(2) * H1(mesh, order=2)
    gfu, gfu_next = GridFunction(fes), GridFunction(fes)
    gfu.Set(u_exact(tref))
    # default: from the reference time interval (0,1) to (1,2)
    ExtrapolateGFInTime(gfu, gfu_next)
    assert error2(gfu_next, u_exact(1 + tref), mesh) < 1e-20
    assert error2(gfu, u_exact(tref), mesh) < 1e-20
    # the extension is continuous in time
    gfu_top, gfu_next_bottom = CreateTimeRestrictedGF(gfu, 1), CreateTimeRestrictedGF(gfu_next, 0)
    assert Integrate((gfu_top - gfu_next_bottom)**2 * dx, mesh) < 1e-20

    # the same GridFunction for both
    ExtrapolateGFInTime(gfu, gfu)
    assert error2(gfu, u_exact(1 + tref), mesh) < 1e-20


@pytest.mark.parametrize("interval_from, interval_to", [((0.5, 0.75), (0.75, 1.25)),
                                                        ((2, 3), (0, 1.5)),
                                                        ((0, 1), (1, 0)),
                                                        ((1, 2), (1, 2))])
def test_arbitrary_time_intervals(interval_from, interval_to):
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    (a, b), (c, d) = interval_from, interval_to

    def u_exact(time):
        return CF(((1 + time**3) * x, time * y - time**2))

    fes = ScalarTimeFE(3) * H1(mesh, order=1, dim=2)
    gfu, gfu_to = GridFunction(fes), GridFunction(fes)
    gfu.Set(u_exact(a + tref * (b - a)))
    ExtrapolateGFInTime(gfu, gfu_to, interval_from, interval_to)
    assert error2(gfu_to, u_exact(c + tref * (d - c)), mesh) < 1e-18
    ExtrapolateGFInTime(gfu, gfu_to, interval_from=interval_from, interval_to=interval_to)
    assert error2(gfu_to, u_exact(c + tref * (d - c)), mesh) < 1e-18


def test_time_finite_elements_differ():
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    V = H1(mesh, order=1)

    def u_exact(t):
        return (1 + t**2) * x + t * y

    gfu = GridFunction(ScalarTimeFE(2) * V)
    gfu.Set(u_exact(tref))
    # a time finite element that contains the polynomial
    for tfe in [ScalarTimeFE(4), GCC3FE()]:
        gfu_next = GridFunction(tfe * V)
        ExtrapolateGFInTime(gfu, gfu_next)
        assert error2(gfu_next, u_exact(1 + tref), mesh) < 1e-20
    # ... and as the one that is extrapolated
    gfu3 = GridFunction(GCC3FE() * V)
    ExtrapolateGFInTime(gfu, gfu3, interval_to=(0, 1))
    assert error2(gfu3, u_exact(tref), mesh) < 1e-20
    ExtrapolateGFInTime(gfu3, gfu_next, interval_to=(-1, 0))
    assert error2(gfu_next, u_exact(tref - 1), mesh) < 1e-20

    # otherwise: L2 projection in time. (1 + t)^2 = 7/3 + 3 (t - 1/2) + ... on (0,1)
    gfu_next = GridFunction(ScalarTimeFE(1) * V)
    ExtrapolateGFInTime(gfu, gfu_next)
    projection = (1 + 7 / 3 + 3 * (tref - 0.5)) * x + (1 + tref) * y
    assert error2(gfu_next, projection, mesh) < 1e-20
    gfu_next = GridFunction(ScalarTimeFE(0) * V)
    ExtrapolateGFInTime(gfu, gfu_next)
    assert error2(gfu_next, (1 + 7 / 3) * x + 1.5 * y, mesh) < 1e-20


def test_product_space_and_hdiv():
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    V, Q, N = HDiv(mesh, order=2), L2(mesh, order=1), NumberSpace(mesh)
    X = VectorH1(mesh, order=2, dirichlet="left")
    tfe = ScalarTimeFE(2)
    fes = tfe * (V * Q * X * N)
    gf, gf_next = GridFunction(fes), GridFunction(fes)

    def exact(t):
        return [CF((t**2 * y**2 + x, (1 - t) * x * y)), (1 + t**2) * x,
                CF((t * x**2, t**2 * y)), CF(3 - t**2)]

    for component, func in zip(gf.components, exact(tref)):
        component.Set(func)
    ExtrapolateGFInTime(gf, gf_next)
    for component, func in zip(gf_next.components, exact(1 + tref)):
        assert error2(component, func, mesh) < 1e-20
    assert Integrate((div(gf_next.components[0]) - 1 + tref * x)**2 * dxtref(mesh, time_order=4), mesh) < 1e-20

    # the time finite elements of the components may differ
    gf_next = GridFunction((ScalarTimeFE(3) * V) * (tfe * Q) * (ScalarTimeFE(4) * X) * (tfe * N))
    ExtrapolateGFInTime(gf, gf_next, interval_to=(-1, 0))
    for component, func in zip(gf_next.components, exact(tref - 1)):
        assert error2(component, func, mesh) < 1e-20


def test_spaces_that_do_not_match():
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    V, Q = H1(mesh, order=2), H1(mesh, order=1)
    tfe = ScalarTimeFE(1)
    gfu = GridFunction(tfe * V)
    with pytest.raises(Exception, match="do not match"):
        ExtrapolateGFInTime(gfu, GridFunction(tfe * Q))
    with pytest.raises(Exception, match="do not match"):
        ExtrapolateGFInTime(gfu, GridFunction(tfe * (V * Q)))
    with pytest.raises(Exception, match="do not match"):
        ExtrapolateGFInTime(GridFunction(tfe * (V * Q)), GridFunction(tfe * (V * Q * Q)))
    with pytest.raises(Exception, match="not a space-time space"):
        ExtrapolateGFInTime(gfu, GridFunction(V))
    with pytest.raises(Exception, match="not a space-time space"):
        ExtrapolateGFInTime(GridFunction(V), gfu)
    with pytest.raises(Exception, match="time interval of gf_from is empty"):
        ExtrapolateGFInTime(gfu, gfu, interval_from=(1, 1))
