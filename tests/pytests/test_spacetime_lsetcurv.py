import pytest
from netgen.geom2d import SplineGeometry
from ngsolve import *
from xfem import *
from math import pi
from xfem.lset_spacetime import *

@pytest.mark.parametrize("imax", [5])
@pytest.mark.parametrize("order", [2,3,4])
def test_spacetime_lsetcurving_maxdist(imax, order):

    ngsglobals.msg_level = 1

    maxdist_at_reflevels = []
    # polynomial order in time
    k_t = order
    # polynomial order in space
    k_s = k_t

    for i in range(imax):
        square = SplineGeometry()
        square.AddRectangle([-0.6,-0.6],[0.6,0.6])
        ngmesh = square.GenerateMesh(maxh=0.5**(i+1), quad_dominated=False)
        mesh = Mesh (ngmesh)

        tstart = 0
        tend = 0.5
        delta_t = (tend - tstart)/(2**(i))

        told = Parameter(tstart)
        t = told + delta_t*tref

        lset_adap_st = LevelSetMeshAdaptation_Spacetime(mesh, order_space = k_s, order_time = k_t, threshold=0.5, discontinuous_qn=True)

        r0 = 0.5                                 

        rho =  CoefficientFunction((1/(pi))*sin(2*pi*t))
        r = sqrt(x**2+(y-rho)**2)
        levelset= CoefficientFunction(r -r0)

        maxdists = []
        while tend - told.Get() > delta_t/2:
            dfm = lset_adap_st.CalcDeformation(levelset)
            mesh.deformation = dfm
            maxdist = lset_adap_st.CalcMaxDistance(levelset)    
            mesh.deformation = None
            maxdists.append(maxdist)
            told.Set(told.Get() + delta_t)

        print("i: ", i, "\tdist max: ", max(maxdists))
        maxdist_at_reflevels.append(max(maxdists))

    eocs = [log(maxdist_at_reflevels[i-1]/maxdist_at_reflevels[i])/log(2) for i in range(1,len(maxdist_at_reflevels))]
    print("eocs: ", eocs)
    avg_eoc = sum(eocs[-2:])/len(eocs[-2:])
    print("avg: ", avg_eoc)

    assert avg_eoc > order + 0.75

if __name__ == "__main__":
    test_spacetime_lsetcurving_maxdist(5, 2)


def test_project_on_update_with_repeated_deformation_of_a_time_slab():
    """CalcDeformation(..., new_slab=False) computes the deformation of the same time slab again.
    The GridFunctions of ProjectOnUpdate are projected from the end of the previous time slab."""
    geo = SplineGeometry()
    geo.AddRectangle([-1, -1], [1, 1])
    mesh = Mesh(geo.GenerateMesh(maxh=0.25))
    delta_t = 0.25
    told = Parameter(0)
    t = told + delta_t * tref
    shift = Parameter(0)
    levelset = sqrt((x - 0.4 * t - shift)**2 + y**2) - 0.5
    u_initial = sin(3 * x) * cos(2 * y)

    def setup():
        lsetadap = LevelSetMeshAdaptation_Spacetime(mesh, order_space=3, order_time=2, threshold=0.5,
                                                    discontinuous_qn=True)
        gfu = GridFunction(H1(mesh, order=3))
        gfu.Set(u_initial)
        lsetadap.ProjectOnUpdate(gfu)
        return lsetadap, gfu

    def difference(vec_a, vec_b):
        return max(abs(vec_a.FV().NumPy() - vec_b.FV().NumPy()))

    # first time slab: an iteration that changes the level set function (here: by a shift)
    lsetadap, gfu = setup()
    for i, shift_i in enumerate([0, 0.03, 0.01, 0.01]):
        last = gfu.vec.CreateVector()
        last.data = gfu.vec
        shift.Set(shift_i)
        lsetadap.CalcDeformation(levelset, new_slab=(i == 0))
    # the same level set function again: nothing changes
    assert difference(gfu.vec, last) < 1e-12
    # ... and the result is that of one call with the final level set function
    lsetadap_ref, gfu_ref = setup()
    lsetadap_ref.CalcDeformation(levelset)
    assert difference(lsetadap.deform.vec, lsetadap_ref.deform.vec) < 1e-12
    assert difference(gfu.vec, gfu_ref.vec) < 1e-12

    # second time slab: gfu becomes the solution at the end of the first one
    told.Set(delta_t)
    for la, gf in [(lsetadap, gfu), (lsetadap_ref, gfu_ref)]:
        gf.Set(u_initial + x)
    lsetadap.CalcDeformation(levelset)
    shift.Set(0.02)
    lsetadap.CalcDeformation(levelset, new_slab=False)
    lsetadap_ref.CalcDeformation(levelset)
    assert difference(gfu.vec, gfu_ref.vec) < 1e-12

    # without new_slab=False (default: a new time slab) the function is projected once more
    last.data = gfu.vec
    lsetadap.CalcDeformation(levelset)
    assert difference(gfu.vec, last) > 1e-4

