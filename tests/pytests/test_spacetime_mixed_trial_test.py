"""
Bilinear forms with different space-time trial and test spaces:
BilinearForm(trialspace=X, testspace=Y) gives the block of the matrix on the product space X * Y.
"""
import pytest
import numpy as np
import scipy.sparse as sp
from ngsolve import *
from ngsolve.meshes import MakeStructured2DMesh
from xfem import *

ngsglobals.msg_level = 1


def csr(mat):
    val, col, row = mat.CSR()
    return sp.csr_matrix((np.array(val), np.array(col), np.array(row)), shape=(mat.height, mat.width))


def geometry(kt):
    mesh = MakeStructured2DMesh(quads=False, nx=4, ny=4)
    tref = ReferenceTimeVariable()
    lset = GridFunction(ScalarTimeFE(1) * H1(mesh, order=1))
    SpaceTimeInterpolateToP1(y - 0.55 - 0.1 * cos(3 * x) * (1 + 0.3 * tref), tref, lset)
    ci = CutInfo(mesh, time_order=0)
    ci.Update(lset, time_order=0)
    measures = {
        "cutvol": dCut(lset, NEG, time_order=2 * kt, definedonelements=ci.GetElementsOfType(HASNEG)),
        "cutif": dCut(lset, IF, time_order=2 * kt, definedonelements=ci.GetElementsOfType(IF)),
        "dxtref": dxtref(mesh, time_order=2 * kt),
        "dmesh": dmesh(mesh, tref=1),
    }
    return mesh, measures


def mixed_and_block(X, Y, form, measure):
    """matrix of BilinearForm(trialspace=X, testspace=Y) and the same block on X * Y"""
    u, q = X.TrialFunction(), Y.TestFunction()
    a = BilinearForm(trialspace=X, testspace=Y, check_unused=False)
    a += form(u, q) * measure
    a.Assemble()
    assert (a.mat.height, a.mat.width) == (Y.ndof, X.ndof)

    Z = X * Y
    (u2, p2), (v2, q2) = Z.TnT()
    b = BilinearForm(Z, check_unused=False)
    b += form(u2, q2) * measure
    b.Assemble()
    return csr(a.mat), csr(b.mat)[X.ndof:, :X.ndof]


@pytest.mark.parametrize("measure", ["cutvol", "cutif", "dxtref", "dmesh"])
@pytest.mark.parametrize("simd", [True, False])
def test_taylor_hood_divergence_block(measure, simd):
    kt = 2
    mesh, measures = geometry(kt)
    tfe = ScalarTimeFE(kt)
    X = tfe * VectorH1(mesh, order=2, dirichlet="bottom")
    Y = tfe * H1(mesh, order=1)
    simd_before = ngsxfemglobals.simd_eval
    ngsxfemglobals.simd_eval = simd
    try:
        mixed, block = mixed_and_block(X, Y, lambda u, q: -div(u) * q + dt(u)[1] * q, measures[measure])
    finally:
        ngsxfemglobals.simd_eval = simd_before
    assert abs(block).max() > 1e-4
    assert abs(mixed - block).max() < 1e-13 * abs(block).max()


@pytest.mark.parametrize("measure", ["cutvol", "cutif", "dxtref", "dmesh"])
def test_scalar_spaces_of_different_order(measure):
    kt = 2
    mesh, measures = geometry(kt)
    tfe = ScalarTimeFE(kt)
    X = tfe * H1(mesh, order=2)
    Y = tfe * H1(mesh, order=1)
    mixed, block = mixed_and_block(X, Y, lambda u, q: u * q + grad(u)[0] * q, measures[measure])
    assert abs(block).max() > 1e-4
    assert abs(mixed - block).max() < 1e-13 * abs(block).max()


@pytest.mark.parametrize("measure", ["cutvol", "cutif", "dxtref", "dmesh"])
def test_petrov_galerkin_in_time(measure):
    kt = 2
    mesh, measures = geometry(kt)
    X = ScalarTimeFE(kt) * H1(mesh, order=1)
    Y = ScalarTimeFE(kt - 1) * H1(mesh, order=1)
    mixed, block = mixed_and_block(X, Y, lambda u, q: dt(u) * q + grad(u) * grad(q), measures[measure])
    assert abs(block).max() > 1e-4
    assert abs(mixed - block).max() < 1e-13 * abs(block).max()
