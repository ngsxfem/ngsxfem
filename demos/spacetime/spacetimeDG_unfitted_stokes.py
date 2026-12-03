"""
In this example we solve the time-dependent Stokes problem on a moving
*unfitted* domain with a discontinuous-in-time space-time formulation and
Taylor-Hood elements in space. It demonstrates space-time finite element
spaces for product spaces: velocity and pressure are the components of
one space-time space.

Domain:
-------
The background domain is [-0.6,0.6]x[-1,1]x[0,0.5] (2D+time interval)
while the physical domain is a circle that is traveling up and down
over time.

PDE problem:
------------
  u_t - nu*Laplace(u) + grad(p) = f in  Omega(t) (where lset is neg.)
                         div(u) = 0 in  Omega(t)
           (nu*grad(u) - p*I)·n = g on dOmega(t) (where lset is zero.)
The r.h.s. terms f and g are chosen according to a manufactured solution.

Discretisation:
---------------
* Background space-time Taylor-Hood space restricted to the active domain:
  with the time finite element tfe and the spatial spaces V and Q,
      tfe * (V * Q)   is the product space   (tfe * V) * (tfe * Q).
  Different time finite elements for velocity and pressure are possible
  with the second form.

* Ghost penalty stabilization for velocity and pressure to deal with bad
  cuts

Implementational aspects:
-------------------------
* Geometry approximation in space-time with a level set function of higher
  order in space and time and the quadrature of the Algoim library (no
  mesh deformation), cf. `fictdom_algoim.py`

* A (sparse) direct solver is applied to solve the arising linear systems.

References:
-----------
The scalar counterpart of this example (with an isoparametric geometry
approximation) is `spacetimeDG_unfitted.py`. All concepts of unfitted
space-time methods that are used here are explained in the jupyter-tutorial
`spacetime.ipynb`.
"""

# ------------------------------ LOAD LIBRARIES -------------------------------
from ngsolve import *
from netgen.geom2d import SplineGeometry
from xfem import *
from math import pi
ngsglobals.msg_level = 1

# -------------------------------- PARAMETERS ---------------------------------
# DISCRETIZATION PARAMETERS:

# Parameter for refinement study:
i = 2
n_steps = 2**i
space_refs = i

# Polynomial order in time
k_t = 2
# Polynomial order in space (velocity; the pressure has order k_s - 1)
k_s = 2
# Integration order in time
time_order = 2 * k_t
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
# Level set
r = sqrt(x**2 + (y - rho)**2)
levelset = r - R
# Outer normal of the disk
n = CoefficientFunction((x, y - rho)) / r

# Viscosity
nu = 1
# Solution
u_exact = cos(pi * t) * CoefficientFunction((sin(pi * x) * cos(pi * y),
                                             -cos(pi * x) * sin(pi * y)))
p_exact = sin(pi * t) * cos(pi * x) * sin(pi * y)
grad_u_exact = CoefficientFunction((u_exact.Diff(x), u_exact.Diff(y)),
                                   dims=(2, 2)).trans
# R.h.s.
coeff_f = (u_exact.Diff(t)
           - nu * (u_exact.Diff(x).Diff(x) + u_exact.Diff(y).Diff(y))
           + CoefficientFunction((p_exact.Diff(x), p_exact.Diff(y)))).Compile()
coeff_g = (nu * grad_u_exact * n - p_exact * n).Compile()

# ----------------------------------- MAIN ------------------------------------
ngmesh = rect.GenerateMesh(maxh=maxh, quad_dominated=False)
for j in range(space_refs):
    ngmesh.Refine()
mesh = Mesh(ngmesh)

# Spatial FESpaces for velocity and pressure (Taylor-Hood)
V = VectorH1(mesh, order=k_s, dgjumps=True)
Q = H1(mesh, order=k_s - 1, dgjumps=True)
# Time finite element (nodal!)
tfe = ScalarTimeFE(k_t)
# Space-time finite element space: the product space (tfe * V) * (tfe * Q)
st_fes = tfe * (V * Q)

# Space-time level set function of higher order (no mesh deformation)
lset = GridFunction(tfe * H1(mesh, order=k_s))

gfup = GridFunction(st_fes)
# Velocity and pressure at the end of the time slab (in V * Q)
gfup_last = CreateTimeRestrictedGF(gfup, 1)
u_last, p_last = gfup_last.components

scene = DrawDC(fix_tref(lset, 1), u_last, CoefficientFunction((0, 0)), mesh,
               "u_last")

(u, p), (v, q) = st_fes.TnT()
h = specialcf.mesh_size

ba_facets = BitArray(mesh.nfacet)
ci = CutInfo(mesh, time_order=0)
hasneg = ci.GetElementsOfType(HASNEG)

dQ = delta_t * dCut(lset, NEG, time_order=time_order,
                    definedonelements=hasneg)
dGamma = delta_t * dCut(lset, IF, time_order=time_order,
                        definedonelements=ci.GetElementsOfType(IF))
dOmold = dCut(lset, NEG, definedonelements=hasneg, tref=0)
dOmnew = dCut(lset, NEG, definedonelements=hasneg, tref=1)
dw = delta_t * dFacetPatch(definedonelements=ba_facets, time_order=time_order)


def dt(u):
    return 1.0 / delta_t * dtref(u)


a = RestrictedBilinearForm(st_fes, "a", check_unused=False,
                           element_restriction=hasneg,
                           facet_restriction=ba_facets)
a += (dt(u) * v + nu * InnerProduct(grad(u), grad(v))) * dQ
a += (-div(v) * p - div(u) * q) * dQ
a += u * v * dOmold
a += gamma * nu * h**(-2) * (1 + delta_t / h) * \
    (u - u.Other()) * (v - v.Other()) * dw
a += -gamma / nu * (p - p.Other()) * (q - q.Other()) * dw

f = LinearForm(st_fes)
f += coeff_f * v * dQ
f += coeff_g * v * dGamma
f += u_last * v * dOmold

# Set initial values
u_last.Set(fix_tref(u_exact, 0))

while tend - told.Get() > delta_t / 2:
    lset.Set(levelset)

    # Update markers in (space-time) mesh
    ci.Update(lset, time_order=0)

    # re-compute the facets for stabilization:
    ba_facets[:] = GetFacetsWithNeighborTypes(mesh, a=hasneg,
                                              b=ci.GetElementsOfType(IF))
    active_dofs = GetDofsOfElements(st_fes, hasneg)

    a.Assemble(reallocate=True)
    f.Assemble()

    # Solve linear system
    inv = a.mat.Inverse(active_dofs, inverse="")
    gfup.vec.data = inv * f.vec.data

    # Evaluate upper trace of solution for
    #  * for error evaluation
    #  * upwind-coupling to next time slab
    RestrictGFInTime(spacetime_gf=gfup, reference_time=1.0, space_gf=gfup_last)

    # Compute errors at final time
    l2error_u = sqrt(Integrate((u_exact - u_last)**2 * dOmnew, mesh))
    l2error_p = sqrt(Integrate((p_exact - p_last)**2 * dOmnew, mesh))

    # Update time variable (ParameterCL)
    told.Set(told.Get() + delta_t)
    print("\rt = {0:12.9f}, L2 error (u) = {1:12.9e}, L2 error (p) = {2:12.9e}"
          .format(told.Get(), l2error_u, l2error_p))

    try:
        __builtin__
        __IPYTHON__
        scene.Redraw()
    except NameError:
        scene.Redraw(blocking=True)
