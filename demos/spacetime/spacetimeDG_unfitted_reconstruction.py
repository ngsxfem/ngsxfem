"""
In this example we solve a scalar *unfitted* PDE problem on a moving
domain with a discontinuous-in-time space-time method (the setting of
`spacetimeDG_unfitted.py`) and postprocess the solution to a function
that is continuous in time: the *reconstruction*.

Reconstruction:
---------------
On the time slab I_n = (t_{n-1}, t_n] the DG solution u is a polynomial
of degree k_t in time that takes the value of the previous time slab
at t_{n-1} only weakly: [u] = u(t_{n-1}^+) - u(t_{n-1}^-) is not zero.
The reconstruction is
    u_rec = u - [u] R,
with the Radau polynomial R of degree k_t + 1 in time: R(t_{n-1}) = 1,
R(t_n) = 0 and R is orthogonal to the polynomials of degree k_t - 1.
u_rec is a polynomial of degree k_t + 1 on every time slab and it is
continuous in time. For k_t = 0 (the implicit Euler method) it is the
linear interpolation in time of the values at the times t_n.

Unfitted aspect:
----------------
[u] is needed in the whole time slab, i.e. on the domain at all times
in I_n, whereas the solution of the previous time slab is defined on
the elements that the domain touched in I_{n-1}. Therefore, the active
elements of every time slab include a strip of elements around the
domain that is as wide as the domain moves in one time step. The ghost
penalties extend the solution to these elements.

Domain and PDE problem:
-----------------------
As in `spacetimeDG_unfitted.py`:
  u_t + wx·u_x + wy·u_y - (u_xx + u_yy) = f in  Omega(t)
on a circle that is traveling up and down, with a manufactured solution.

Output:
-------
The errors of the DG solution and of the reconstruction in the
space-time L2 norm, for the function and for its time derivative.
Expected orders in time: k_t + 1 and k_t for the DG solution, k_t + 2
and k_t + 1 for the reconstruction if k_t > 0. For k_t = 0 the error of
the reconstruction has the order 1 as that of the DG solution, but the
time derivative converges with order 1 (DG solution: none).
"""

# ------------------------------ LOAD LIBRARIES -------------------------------
from math import pi
import sys
from ngsolve import *
from netgen.geom2d import SplineGeometry
from xfem import *
from xfem.lset_spacetime import *
from xfem.utils import AddNeighborhood, AdjacencyMatrix
ngsglobals.msg_level = 1

# -------------------------------- PARAMETERS ---------------------------------
# DISCRETIZATION PARAMETERS:

# Polynomial order in time (0: implicit Euler)
k_t = 1
# Polynomial order in space
k_s = 3
# Number of time steps and of mesh refinements
n_steps = 16
space_refs = 2
if len(sys.argv) > 1 and sys.argv[1] == "testmode":
    n_steps, space_refs = 4, 1

# Polynomial order in time for level set approximation
lset_order_time = k_t + 1
# Integration order in time
time_order = 2 * k_t + 2
# Time stepping parameters
tstart = 0
tend = 0.5
delta_t = (tend - tstart) / n_steps
maxh = 0.5
# Ghost-penalty parameter
gamma = 0.05
# Map from reference time to physical time
told = Parameter(tstart)
t = told + delta_t * tref

# PROBLEM SETUP:

# Outer domain:
rect = SplineGeometry()
rect.AddRectangle([-0.6, -1], [0.6, 1])

# Level set geometry
# Radius of disk (the geometry)
R = 0.5
# Position shift of the geometry in time
rho = (1 / (pi)) * sin(2 * pi * t)
# Convection velocity:
w = CoefficientFunction((0, rho.Diff(t)))
max_velocity = 2
# Level set
r = sqrt(x**2 + (y - rho)**2)
levelset = r - R

# Diffusion coefficient
alpha = 1
# Solution
u_exact = cos(pi * r / R) * sin(pi * t)
dt_u_exact = u_exact.Diff(t).Compile()
# R.h.s.
coeff_f = (u_exact.Diff(t)
           - alpha * (u_exact.Diff(x).Diff(x) + u_exact.Diff(y).Diff(y))
           + w[0] * u_exact.Diff(x) + w[1] * u_exact.Diff(y)).Compile()

# ----------------------------------- MAIN ------------------------------------
ngmesh = rect.GenerateMesh(maxh=maxh, quad_dominated=False)
for j in range(space_refs):
    ngmesh.Refine()
mesh = Mesh(ngmesh)

# Spatial FESpace for solution
fes1 = H1(mesh, order=k_s, dgjumps=True)
# (Tensor product) space-time finite element space
st_fes = ScalarTimeFE(k_t) * fes1
# ... and the space of the reconstruction: one order more in time
st_fes_rec = ScalarTimeFE(k_t + 1) * fes1

# Space time version of Levelset Mesh Adapation object. Also offers integrator
# helper functions that involve the correct mesh deformation
lsetadap = LevelSetMeshAdaptation_Spacetime(mesh, order_space=k_s,
                                            order_time=lset_order_time,
                                            threshold=0.5,
                                            discontinuous_qn=True)

gfu = GridFunction(st_fes)
gfu_rec = GridFunction(st_fes_rec)
u_last = CreateTimeRestrictedGF(gfu, 1)

scene = DrawDC(lsetadap.levelsetp1[TOP], u_last, None, mesh, "u_last",
               deformation=lsetadap.deformation[TOP])

u, v = st_fes.TnT()
h = specialcf.mesh_size

ci = CutInfo(mesh, time_order=0)
hasneg = ci.GetElementsOfType(HASNEG)
# Active elements: where the domain is in the time slab and a strip around
active = BitArray(mesh.ne)
ba_facets = BitArray(mesh.nfacet)
# The strip: so many layers of elements that the domain stays in the active
# elements in the next time slab (the smallest elements have about half of
# the size of the largest ones).
layers = int(max_velocity * delta_t / (0.5 * maxh / 2**space_refs)) + 2
neighbors = AdjacencyMatrix(mesh, "vertex")

dQ = delta_t * dCut(lsetadap.levelsetp1[INTERVAL], NEG, time_order=time_order,
                    deformation=lsetadap.deformation[INTERVAL],
                    definedonelements=hasneg)
dOmold = dCut(lsetadap.levelsetp1[BOTTOM], NEG,
              deformation=lsetadap.deformation[BOTTOM],
              definedonelements=hasneg, tref=0)
dOmnew = dCut(lsetadap.levelsetp1[TOP], NEG,
              deformation=lsetadap.deformation[TOP],
              definedonelements=hasneg, tref=1)
dw = delta_t * dFacetPatch(definedonelements=ba_facets, time_order=time_order,
                           deformation=lsetadap.deformation[INTERVAL])
# for the errors of the reconstruction
dQ_error = delta_t * dCut(lsetadap.levelsetp1[INTERVAL], NEG,
                          time_order=time_order + 2,
                          deformation=lsetadap.deformation[INTERVAL],
                          definedonelements=hasneg)


def dt(u):
    """Time derivative in a fixed point of space (the mesh moves in time)"""
    return 1.0 / delta_t * (dtref(u) - dtref(lsetadap.deform) * grad(u))


a = RestrictedBilinearForm(st_fes, "a", check_unused=False,
                           element_restriction=active,
                           facet_restriction=ba_facets)
a += v * dt(u) * dQ
a += (alpha * InnerProduct(grad(u), grad(v))) * dQ
a += (v * InnerProduct(w, grad(u))) * dQ
a += u * v * dOmold
a += h**(-2) * (1 + delta_t / h) * gamma * \
    (u - u.Other()) * (v - v.Other()) * dw

f = LinearForm(st_fes)
f += coeff_f * v * dQ
f += u_last * v * dOmold

# Set initial values
u_last.Set(fix_tref(u_exact, 0))
# Project u_last at the beginning of each time step
lsetadap.ProjectOnUpdate(u_last)

errors = {"u": 0, "u_rec": 0, "dt(u)": 0, "dt(u_rec)": 0}
while tend - told.Get() > delta_t / 2:
    lsetadap.CalcDeformation(levelset)

    # Update markers in (space-time) mesh
    ci.Update(lsetadap.levelsetp1[INTERVAL], time_order=0)
    if told.Get() > tstart and sum(hasneg & ~active) > 0:
        print("warning: the domain has left the strip of active elements")
    active[:] = AddNeighborhood(hasneg, neighbors, layers)

    # re-compute the facets for stabilization: all facets of the active
    # elements that are not inside of the domain during the time slab
    ba_facets[:] = GetFacetsWithNeighborTypes(
        mesh, a=active, b=active & ~ci.GetElementsOfType(NEG))
    active_dofs = GetDofsOfElements(st_fes, active)

    a.Assemble(reallocate=True)
    f.Assemble()

    # Solve linear system
    inv = a.mat.Inverse(active_dofs, inverse="")
    gfu.vec.data = inv * f.vec.data

    # Reconstruction that is continuous in time: u_rec = u - [u] R with the
    # jump [u] = u(tref=0) - u_last
    ReconstructGFInTime(gfu, u_last, gfu_rec)

    for name, func in [("u", gfu), ("u_rec", gfu_rec)]:
        errors[name] += Integrate((func - u_exact)**2 * dQ_error, mesh)
        errors["dt(" + name + ")"] += Integrate((dt(func) - dt_u_exact)**2
                                                * dQ_error, mesh)

    # Evaluate upper trace of solution for
    #  * for error evaluation
    #  * upwind-coupling to next time slab
    RestrictGFInTime(spacetime_gf=gfu, reference_time=1.0, space_gf=u_last)

    # Compute error at final time
    l2error = sqrt(Integrate((u_exact - u_last)**2 * dOmnew, mesh))

    # Update time variable (ParameterCL)
    told.Set(told.Get() + delta_t)
    print("\rt = {0:12.9f}, L2 error = {1:12.9e}".format(told.Get(), l2error))

    try:
        __builtin__
        __IPYTHON__
        scene.Redraw()
    except NameError:
        scene.Redraw(blocking=True)

print("space-time L2 errors:")
for name, error in errors.items():
    print("  {0:10} {1:12.9e}".format(name, sqrt(error)))
