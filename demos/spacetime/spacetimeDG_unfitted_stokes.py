"""
In this example we solve the time-dependent Stokes problem in a box around
an obstacle (a disk) that moves back and forth, with an *unfitted*
discontinuous-in-time space-time formulation and Taylor-Hood elements in
space. It demonstrates space-time finite element spaces for product spaces:
velocity, pressure and a Lagrange multiplier are the components of one
space-time space.

Domain:
-------
The background domain is the box [-1,1]x[-0.5,0.5] (2D+time interval [0,1]).
The fluid domain is the box without a disk of radius R that oscillates
horizontally with the velocity w(t).

PDE problem:
------------
  u_t - nu*Laplace(u) + grad(p) = 0 in  Omega(t) (where lset is neg.)
                         div(u) = 0 in  Omega(t)
                              u = w on the obstacle (where lset is zero.)
                              u = 0 on the boundary of the box
with u = 0 at t = 0. The pressure is determined up to a constant at every
time; its mean value in Omega(t) is set to zero.

Discretisation:
---------------
* Background space-time Taylor-Hood space restricted to the active domain:
  with the time finite element tfe and the spatial spaces V, Q and N,
      tfe * (V * Q * N)   is the product space
      (tfe * V) * (tfe * Q) * (tfe * N).
  Different time finite elements for the components are possible with the
  second form.

* The functions in tfe * N (N: NumberSpace) depend on time only. They are
  the Lagrange multipliers for the mean value of the pressure at every time.

* Nitsche formulation for the boundary condition on the obstacle

* Ghost penalty stabilization for velocity and pressure to deal with bad
  cuts

Implementational aspects (as in `spacetimeDG_unfitted.py`):
--------------------------------------------------------
* Geometry approximation in space-time using isoparametric unfitted FEM

* Projection operator that maps solutions from one deformed mesh to another

* A (sparse) direct solver is applied to solve the arising linear systems.

References:
-----------
The scalar counterpart of this example is `spacetimeDG_unfitted.py`. All
concepts of unfitted space-time methods that are used here are explained
in the jupyter-tutorial `spacetime_unfitted.ipynb`, this example in
`spacetime_stokes.ipynb`.
"""

# ------------------------------ LOAD LIBRARIES -------------------------------
from ngsolve import *
from netgen.geom2d import SplineGeometry
from xfem import *
from math import pi
from xfem.lset_spacetime import *
ngsglobals.msg_level = 1

# -------------------------------- PARAMETERS ---------------------------------
# DISCRETIZATION PARAMETERS:

# Mesh size
maxh = 0.1
# Polynomial order in time
k_t = 2
# Polynomial order in space (velocity; the pressure has order k_s - 1)
k_s = 2
# Polynomial order in time for level set approximation
lset_order_time = k_t
# Integration order in time
time_order = 2 * k_t
# Time stepping parameters
tstart = 0
tend = 1
delta_t = 1 / 32
# Nitsche parameter
lambda_nitsche = 40 * k_s**2
# Ghost-penalty parameter
gamma = 0.05
# Map from reference time to physical time
told = Parameter(tstart)
t = told + delta_t * tref

# PROBLEM SETUP:

# Outer domain:
rect = SplineGeometry()
rect.AddRectangle([-1, -0.5], [1, 0.5])

# Level set geometry
# Radius of the obstacle
R = 0.2
# Position and velocity of the centre of the obstacle in time
x_obstacle = -0.5 * cos(2 * pi * t)
w = CoefficientFunction((pi * sin(2 * pi * t), 0))
# Level set (negative in the fluid)
r = sqrt((x - x_obstacle)**2 + y**2)
levelset = R - r
# Outer normal of the fluid domain on the obstacle
n = CoefficientFunction((x_obstacle - x, -y)) / r

# Viscosity
nu = 0.1

# ----------------------------------- MAIN ------------------------------------
mesh = Mesh(rect.GenerateMesh(maxh=maxh, quad_dominated=False))

# Spatial FESpaces for velocity and pressure (Taylor-Hood) ...
V = VectorH1(mesh, order=k_s, dirichlet=".*", dgjumps=True)
Q = H1(mesh, order=k_s - 1, dgjumps=True)
# ... and for the Lagrange multiplier (one number)
N = NumberSpace(mesh)
# Time finite element (nodal!)
tfe = ScalarTimeFE(k_t)
# Space-time finite element space:
# the product space (tfe * V) * (tfe * Q) * (tfe * N)
st_fes = tfe * (V * Q * N)

# Space time version of Levelset Mesh Adapation object. Also offers integrator
# helper functions that involve the correct mesh deformation
lsetadap = LevelSetMeshAdaptation_Spacetime(mesh, order_space=k_s,
                                            order_time=lset_order_time,
                                            threshold=0.5,
                                            discontinuous_qn=True)

gfup = GridFunction(st_fes)
# Velocity and pressure at the end of the time slab (in V * Q * N)
gfup_last = CreateTimeRestrictedGF(gfup, 1)
u_last, p_last = gfup_last.components[0:2]

scene = DrawDC(lsetadap.levelsetp1[TOP], u_last, fix_tref(w, 1), mesh,
               "u_last", deformation=lsetadap.deformation[TOP])

(u, p, lam), (v, q, mu) = st_fes.TnT()
h = specialcf.mesh_size

ba_facets = BitArray(mesh.nfacet)
ci = CutInfo(mesh, time_order=0)
hasneg = ci.GetElementsOfType(HASNEG)
cut = ci.GetElementsOfType(IF)

dQ = delta_t * dCut(lsetadap.levelsetp1[INTERVAL], NEG, time_order=time_order,
                    deformation=lsetadap.deformation[INTERVAL],
                    definedonelements=hasneg)
dGamma = delta_t * dCut(lsetadap.levelsetp1[INTERVAL], IF,
                        time_order=time_order,
                        deformation=lsetadap.deformation[INTERVAL],
                        definedonelements=cut)
dOmold = dCut(lsetadap.levelsetp1[BOTTOM], NEG,
              deformation=lsetadap.deformation[BOTTOM],
              definedonelements=hasneg, tref=0)
dGammanew = dCut(lsetadap.levelsetp1[TOP], IF,
                 deformation=lsetadap.deformation[TOP],
                 definedonelements=cut, tref=1)
dw = delta_t * dFacetPatch(definedonelements=ba_facets, time_order=time_order,
                           deformation=lsetadap.deformation[INTERVAL])


def dt(u):
    return 1.0 / delta_t * dtref(u)


a = RestrictedBilinearForm(st_fes, "a", check_unused=False,
                           element_restriction=hasneg,
                           facet_restriction=ba_facets)
# Stokes problem (time derivative along the trajectories of the mesh points)
a += (dt(u) - grad(u) * dt(lsetadap.deform)) * v * dQ
a += (nu * InnerProduct(grad(u), grad(v)) - div(v) * p - div(u) * q) * dQ
a += u * v * dOmold
# mean value of the pressure
a += (lam * q + mu * p) * dQ
# Nitsche terms on the obstacle
a += (-nu * (grad(u) * n) * v - nu * (grad(v) * n) * u
      + nu * lambda_nitsche / h * u * v + p * v * n + q * u * n) * dGamma
# ghost penalties
a += gamma * nu * h**(-2) * (1 + delta_t / h) * \
    (u - u.Other()) * (v - v.Other()) * dw
a += -gamma / nu * (p - p.Other()) * (q - q.Other()) * dw

f = LinearForm(st_fes)
f += (-nu * (grad(v) * n) * w + nu * lambda_nitsche / h * w * v
      + q * w * n) * dGamma
f += u_last * v * dOmold

# The fluid is at rest at t = 0
u_last.vec[:] = 0
# Project u_last at the beginning of each time step
lsetadap.ProjectOnUpdate(u_last)

while tend - told.Get() > delta_t / 2:
    lsetadap.CalcDeformation(levelset)

    # Update markers in (space-time) mesh
    ci.Update(lsetadap.levelsetp1[INTERVAL], time_order=0)

    # re-compute the facets for stabilization:
    ba_facets[:] = GetFacetsWithNeighborTypes(mesh, a=hasneg, b=cut)
    active_dofs = GetDofsOfElements(st_fes, hasneg) & st_fes.FreeDofs()

    a.Assemble(reallocate=True)
    f.Assemble()

    # Solve linear system
    inv = a.mat.Inverse(active_dofs, inverse="")
    gfup.vec.data = inv * f.vec.data

    # Evaluate upper trace of solution for
    #  * for output
    #  * upwind-coupling to next time slab
    RestrictGFInTime(spacetime_gf=gfup, reference_time=1.0, space_gf=gfup_last)

    # Force of the fluid on the obstacle in the direction of the motion
    force = -Integrate((nu * grad(u_last) * n - p_last * n)[0] * dGammanew,
                       mesh)

    # Update time variable (ParameterCL)
    told.Set(told.Get() + delta_t)
    print("\rt = {0:12.9f}, velocity of the obstacle = {1:12.9f}, "
          "force on the obstacle = {2:12.9f}"
          .format(told.Get(), pi * sin(2 * pi * told.Get()), force))

    try:
        __builtin__
        __IPYTHON__
        scene.Redraw()
    except NameError:
        scene.Redraw(blocking=True)
