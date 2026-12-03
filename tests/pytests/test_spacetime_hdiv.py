"""
Space-time finite element spaces of H(div)-conforming spaces: tfe * HDiv(mesh). The shape
functions are mapped with the Piola transformation u = 1/J F uhat.
"""
import random
import pytest
from ngsolve import *
from ngsolve.meshes import MakeStructured2DMesh, MakeStructured3DMesh
from xfem import *

ngsglobals.msg_level = 1


def norm2(cf, dx, mesh):
    return Integrate(InnerProduct(cf, cf) * dx, mesh)


@pytest.mark.parametrize("dim", [2, 3])
def test_evaluation_of_polynomial(dim):
    if dim == 2:
        mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
        u_exact = CF((tref**2 * y**2 + x, (1 - tref) * x * y))
        dt_u = CF((2 * tref * y**2, -x * y))
        div_u = 1 + (1 - tref) * x
        grad_u = CF((1, 2 * tref**2 * y,
                     (1 - tref) * y, (1 - tref) * x), dims=(2, 2))
    else:
        mesh = MakeStructured3DMesh(hexes=False, nx=2, ny=2, nz=2)
        u_exact = CF((tref**2 * y**2 + x, (1 - tref) * x * y, tref * z * x))
        dt_u = CF((2 * tref * y**2, -x * y, z * x))
        div_u = 1 + x
        grad_u = CF((1, 2 * tref**2 * y, 0,
                     (1 - tref) * y, (1 - tref) * x, 0,
                     tref * z, 0, tref * x), dims=(3, 3))
    V = HDiv(mesh, order=2, dirichlet="left|bottom")
    fes = ScalarTimeFE(2) * V
    assert fes.ndof == 3 * V.ndof and fes.spaceFES == V
    assert sum(fes.FreeDofs()) == 3 * sum(V.FreeDofs()) < fes.ndof

    gfu = GridFunction(fes)
    gfu.Set(u_exact)
    dxt = dxtref(mesh, time_order=4)
    assert norm2(gfu - u_exact, dxt, mesh) < 1e-20
    assert norm2(div(gfu) - div_u, dxt, mesh) < 1e-20
    assert norm2(Grad(gfu) - grad_u, dxt, mesh) < 1e-16
    assert norm2(dtref(gfu) - dt_u, dxt, mesh) < 1e-20
    # normal trace on the boundary
    n = specialcf.normal(dim)
    assert norm2((gfu - u_exact) * n, dxtref(mesh, time_order=4, vb=BND), mesh) < 1e-20

    for time in [0, 1, 0.3]:
        u_t = fix_tref(u_exact, time)
        assert norm2(fix_tref(gfu, time) - u_t, dxt, mesh) < 1e-20
        assert norm2(gfu - u_t, dmesh(mesh, tref=time), mesh) < 1e-20
        gfu_t = CreateTimeRestrictedGF(gfu, time)
        assert gfu_t.space == V
        assert norm2(gfu_t - u_t, dx, mesh) < 1e-20

    # trial and test functions
    u, v = fes.TnT()
    dxold = dmesh(mesh, tref=0)
    a = BilinearForm(fes)
    a += (dtref(u) * v + div(u) * div(v) + InnerProduct(Grad(u), Grad(v))) * dxt
    a += fix_tref(u, 0) * v * dxold
    a.Assemble()
    f = LinearForm(fes)
    f += (dt_u * v + div_u * div(v) + InnerProduct(grad_u, Grad(v))) * dxt
    f += fix_tref(u_exact, 0) * v * dxold
    f.Assemble()
    assert Norm(f.vec - a.mat * gfu.vec) < 1e-9

    if dim == 2:
        # on a moving domain {x < 0.5 + 0.2 t}
        lset = GridFunction(ScalarTimeFE(1) * H1(mesh, order=1))
        lset.Set(x - 0.5 - 0.2 * tref)
        gfu.Set(CF((tref * x, y)))
        assert Integrate(gfu[0] * dCut(lset, NEG, time_order=4), mesh) == pytest.approx(0.121 / 1.2)


def test_time_derivative_on_moving_mesh():
    """With a mesh that moves in time (space-time mesh deformation), dtref is the derivative
    along the trajectories of the mesh points - including the time derivative of the Piola
    transformation. The time derivative in a fixed point follows as for scalar functions."""
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    deform = GridFunction(ScalarTimeFE(1) * H1(mesh, order=1, dim=2))

    # a shear x = xhat + t a yhat (J = 1): u = (y, t x) is in the space
    deform.Set(tref * CF((0.3 * y, 0)))
    fes = ScalarTimeFE(3) * HDiv(mesh, order=1)
    gfu = GridFunction(fes)
    u, v = fes.TnT()
    mesh.SetDeformation(deform)
    dxt = dxtref(mesh, time_order=8)
    u_exact = CF((y, tref * x))
    mass = BilinearForm(u * v * dxt).Assemble()
    f = LinearForm(u_exact * v * dxt).Assemble()
    gfu.vec.data = mass.mat.Inverse(inverse="sparsecholesky") * f.vec
    error = norm2(gfu - u_exact, dxt, mesh)
    error_dt = norm2(dtref(gfu) - Grad(gfu) * dtref(deform) - CF((0, x)), dxt, mesh)
    mesh.UnsetDeformation()
    assert error < 1e-20
    assert error_dt < 1e-16

    # a linear map x = (I + t A) xhat with J(t) != 1 and a random function:
    # compare with finite differences of the integrals over the reference domain
    A = [[0.2, 0.1], [-0.1, 0.3]]
    deform.Set(tref * CF((A[0][0] * x + A[0][1] * y, A[1][0] * x + A[1][1] * y)))
    gfu = GridFunction(ScalarTimeFE(2) * HDiv(mesh, order=2))
    random.seed(1)
    gfu.vec.FV().NumPy()[:] = [random.uniform(-1, 1) for i in range(gfu.space.ndof)]

    def reference_integral(cf, time):
        J = (1 + time * A[0][0]) * (1 + time * A[1][1]) - time**2 * A[0][1] * A[1][0]
        return Integrate(cf * dmesh(mesh, tref=time), mesh) / J

    mesh.SetDeformation(deform)
    time, delta = 0.4, 1e-3
    dt_moving = [reference_integral(dtref(gfu)[i], time) for i in range(2)]
    for i in range(2):
        finite_difference = (8 * (reference_integral(gfu[i], time + delta)
                                  - reference_integral(gfu[i], time - delta))
                             - (reference_integral(gfu[i], time + 2 * delta)
                                - reference_integral(gfu[i], time - 2 * delta))) / (12 * delta)
        assert dt_moving[i] == pytest.approx(finite_difference, abs=1e-10)
    mesh.UnsetDeformation()
    # ... which differs from the derivative on the mesh at rest
    dt_at_rest = [Integrate(dtref(gfu)[i] * dmesh(mesh, tref=time), mesh) for i in range(2)]
    assert all(abs(dt_moving[i] - dt_at_rest[i]) > 0.01 for i in range(2))


def test_hdivdg_stokes_time_slab():
    """One time slab of a DG-in-time Stokes discretization with an H(div)-conforming DG method
    in space (normal continuity in the space, tangential continuity by interior penalties)
    with a solution in the discrete space: Poiseuille flow with a flow rate that is linear in
    time. The discrete velocity is pointwise divergence-free."""
    mesh = MakeStructured2DMesh(quads=False, nx=3, ny=3)
    dirichlet = "left|bottom|top"
    V = HDiv(mesh, order=2, dirichlet=dirichlet, dgjumps=True)
    Q = L2(mesh, order=1)
    st_fes = ScalarTimeFE(1) * (V * Q)
    delta_t = 0.5
    penalty = 20
    u_exact = CF(((1 + tref) * y * (1 - y), 0))
    p_exact = -2 * (1 + tref) * (x - 1)
    coeff_f = CF((1 / delta_t * y * (1 - y), 0))

    (u, p), (v, q) = st_fes.TnT()
    n = specialcf.normal(2)
    h = specialcf.mesh_size
    dxt = delta_t * dxtref(mesh, time_order=2)
    dst = delta_t * dxtref(mesh, time_order=2, skeleton=True)
    dst_wall = delta_t * dxtref(mesh, time_order=2, skeleton=True, vb=BND,
                                definedon=mesh.Boundaries(dirichlet))
    dxold = dmesh(mesh, tref=0)

    def tang(w):
        return w - (w * n) * n

    a = BilinearForm(st_fes)
    a += (1 / delta_t * dtref(u) * v + InnerProduct(Grad(u), Grad(v)) - div(v) * p - div(u) * q) * dxt
    a += (-0.5 * (Grad(u) + Grad(u.Other())) * n * tang(v - v.Other())
          - 0.5 * (Grad(v) + Grad(v.Other())) * n * tang(u - u.Other())
          + penalty / h * tang(u - u.Other()) * tang(v - v.Other())) * dst
    a += (-Grad(u) * n * tang(v) - Grad(v) * n * tang(u) + penalty / h * tang(u) * tang(v)) * dst_wall
    a += u * v * dxold
    a.Assemble()
    f = LinearForm(st_fes)
    f += coeff_f * v * dxt + fix_tref(u_exact, 0) * v * dxold
    f.Assemble()

    gfup = GridFunction(st_fes)
    gfu, gfp = gfup.components
    gfu.Set(u_exact, definedon=mesh.Boundaries(dirichlet))
    f.vec.data -= a.mat * gfup.vec
    gfup.vec.data += a.mat.Inverse(st_fes.FreeDofs()) * f.vec

    assert norm2(gfu - u_exact, dxt, mesh) < 1e-20
    assert norm2(gfp - p_exact, dxt, mesh) < 1e-20
    assert norm2(div(gfu), dxt, mesh) < 1e-24
