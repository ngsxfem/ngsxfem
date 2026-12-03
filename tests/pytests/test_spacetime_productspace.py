"""
Space-time finite element spaces of product spaces: tfe * (V * Q) is the product
space (tfe * V) * (tfe * Q).
"""
import pytest
from ngsolve import *
from ngsolve.meshes import MakeStructured2DMesh
from xfem import *

ngsglobals.msg_level = 1


def taylor_hood(dirichlet="left|bottom|top", **kwargs):
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    return mesh, VectorH1(mesh, order=2, dirichlet=dirichlet, **kwargs), H1(mesh, order=1, **kwargs)


def test_product_space_is_treated_componentwise():
    mesh, V, Q = taylor_hood()
    tfe = ScalarTimeFE(1)
    ref = (tfe * V) * (tfe * Q)
    for fes in [tfe * (V * Q), SpaceTimeFESpace(V * Q, tfe)]:
        assert isinstance(fes, ProductSpace)
        assert [comp.spaceFES for comp in fes.components] == [V, Q]
        assert fes.ndof == ref.ndof == 2 * (V.ndof + Q.ndof)
    # tfe * fes takes the Dirichlet boundaries of the spatial spaces
    assert list((tfe * (V * Q)).FreeDofs()) == list(ref.FreeDofs())
    assert sum(ref.FreeDofs()) < ref.ndof

    # the time finite elements of the components may differ
    fes = (ScalarTimeFE(2) * V) * (tfe * Q)
    assert [comp.k_t() for comp in fes.components] == [2, 1]

    # nested product spaces stay nested
    N = L2(mesh, order=0)
    fes = tfe * ProductSpace(V * Q, N)
    assert fes.ndof == 2 * (V.ndof + Q.ndof + N.ndof)
    assert [comp.spaceFES for comp in fes.components[0].components] == [V, Q]
    assert fes.components[1].spaceFES == N


def test_time_fe_as_right_factor():
    mesh, V, Q = taylor_hood()
    tfe = ScalarTimeFE(1)
    assert isinstance(V * tfe, type(tfe * V)) and (V * tfe).spaceFES == V
    ref = tfe * (V * Q)
    for fes in [(V * Q) * tfe, (V * tfe) * (Q * tfe)]:
        assert isinstance(fes, ProductSpace)
        assert [comp.spaceFES for comp in fes.components] == [V, Q]
        assert list(fes.FreeDofs()) == list(ref.FreeDofs())
    # products of spaces are not affected
    assert list((V * Q).components) == [V, Q]
    with pytest.raises(TypeError):
        V * 2


def test_dgjumps_of_product_space():
    mesh, V, Q = taylor_hood()
    tfe = ScalarTimeFE(1)

    def nze(fes):
        (u, p), (v, q) = fes.TnT()
        a = BilinearForm(fes)
        a += (u * v + p * q) * dxtref(mesh, time_order=2)
        return a.Assemble().mat.nze

    mesh, Vdg, Qdg = taylor_hood(dgjumps=True)
    assert nze(tfe * (Vdg * Qdg)) == nze(SpaceTimeFESpace(V * Q, tfe, dgjumps=True)) > nze(tfe * (V * Q))


def test_time_restriction_of_product_space_gridfunction():
    mesh, V, Q = taylor_hood()
    gfup = GridFunction(ScalarTimeFE(2) * (V * Q))
    gfu, gfp = gfup.components
    u_exact = CF((tref**2 * y**2, (1 - tref) * x))
    p_exact = (1 + tref**2) * x
    gfu.Set(u_exact)
    gfp.Set(p_exact)

    dxt = dxtref(mesh, time_order=4)
    assert Integrate((gfu - u_exact)**2 * dxt, mesh) < 1e-20
    assert Integrate((dtref(gfu) - CF((2 * tref * y**2, -x)))**2 * dxt, mesh) < 1e-20
    assert Integrate((dtref(gfp) - 2 * tref * x)**2 * dxt, mesh) < 1e-20

    gfup_t = CreateTimeRestrictedGF(gfup, 1)
    assert isinstance(gfup_t.space, ProductSpace)
    assert list(gfup_t.space.components) == [V, Q]
    for time in [1, 0, 0.3]:
        if time != 1:
            RestrictGFInTime(spacetime_gf=gfup, reference_time=time, space_gf=gfup_t)
        u_t, p_t = gfup_t.components
        assert Integrate((u_t - fix_tref(u_exact, time))**2 * dx, mesh) < 1e-20
        assert Integrate((p_t - fix_tref(p_exact, time))**2 * dx, mesh) < 1e-20
        assert Integrate((u_t - fix_tref(gfu, time))**2 * dx, mesh) < 1e-20

    with pytest.raises(Exception, match="not a space-time space"):
        CreateTimeRestrictedGF(GridFunction(V * Q), 1)
    with pytest.raises(Exception, match="not a space-time space"):
        RestrictGFInTime(spacetime_gf=gfup_t, reference_time=1, space_gf=gfup_t)


@pytest.mark.parametrize("product", ["tfe * (V * Q)", "(tfe * V) * (tfe * Q)"])
def test_stokes_time_slab(product):
    """One time slab of a DG-in-time Stokes discretization (Taylor-Hood in space) with a
    solution in the discrete space: Poiseuille flow with a flow rate that is linear in time."""
    mesh, V, Q = taylor_hood()
    tfe = ScalarTimeFE(1)
    st_fes = eval(product)
    delta_t = 0.5
    u_exact = CF(((1 + tref) * y * (1 - y), 0))
    p_exact = -2 * (1 + tref) * (x - 1)
    coeff_f = CF((1 / delta_t * y * (1 - y), 0))

    (u, p), (v, q) = st_fes.TnT()
    dxt = delta_t * dxtref(mesh, time_order=2)
    dxold = dmesh(mesh, tref=0)

    a = BilinearForm(st_fes)
    a += (1 / delta_t * dtref(u) * v + InnerProduct(grad(u), grad(v)) - div(v) * p - div(u) * q) * dxt
    a += u * v * dxold
    a.Assemble()
    f = LinearForm(st_fes)
    f += coeff_f * v * dxt + fix_tref(u_exact, 0) * v * dxold
    f.Assemble()

    gfup = GridFunction(st_fes)
    gfu, gfp = gfup.components
    gfu.Set(u_exact, definedon=mesh.Boundaries("left|bottom|top"))
    f.vec.data -= a.mat * gfup.vec
    gfup.vec.data += a.mat.Inverse(st_fes.FreeDofs()) * f.vec

    assert Integrate((gfu - u_exact)**2 * dxt, mesh) < 1e-20
    assert Integrate((gfp - p_exact)**2 * dxt, mesh) < 1e-20
