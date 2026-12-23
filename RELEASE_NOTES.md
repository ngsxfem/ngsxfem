# Release Notes

## 2.2.2609 (unreleased)

Requires NGSolve 6.2.2608.post508.dev0 or newer (Python bindings based on nanobind) and
Python 3.12 or newer.

### New features

- **Space-time spaces of product spaces.** `tfe * (V * Q)` (also `SpaceTimeFESpace(V * Q,
  tfe)`) is the product space `(tfe * V) * (tfe * Q)`; before, it gave a space that could
  not be used. `CreateTimeRestrictedGF` and `RestrictGFInTime` accept GridFunctions on
  such product spaces (before: segmentation fault).
- The time finite element of a space-time space can also be the right factor: `V * tfe`,
  `(V * Q) * tfe`, `(V * tfe) * (Q * tfe)`.
- **`tfe * NumberSpace(mesh)`**: space-time space of functions that depend on time only,
  e.g. as Lagrange multiplier that fixes the mean value of the pressure at every time
  (`tfe * (V * Q * N)`); before: segmentation fault in the assembly. Spatial spaces that
  `SpaceTimeFESpace` does not support now raise an exception instead.
- **`tfe * HDiv(mesh)`**: space-time spaces of H(div)-conforming spaces, also as
  components of product spaces, e.g. for H(div)-conforming DG discretizations of the
  (Navier-)Stokes equations in space-time. The functions are mapped with the Piola
  transformation; `div`, `grad`/`Grad`, `dtref`, `fix_tref`, `CreateTimeRestrictedGF`
  and `RestrictGFInTime` are available. On a mesh that moves in time (space-time mesh
  deformation) `dtref` is the derivative along the trajectories of the mesh points, as
  for scalar functions; it includes the time derivative of the Piola transformation.
- **`ExtrapolateGFInTime(gf_from, gf_to, interval_from=(0, 1), interval_to=(1, 2))`**:
  extrapolation in time from one space-time GridFunction to another one, e.g. as initial
  guess or for the linearization on the next time slab. `gf_from` is a polynomial in time
  on `interval_from`; `gf_to` becomes this polynomial on `interval_to` (default: the next
  time interval of the same length). The two intervals are arbitrary, so time steps of
  different size or a change of the time finite element (`interval_to=(0, 1)`) are
  covered; product spaces are treated component by component, and `gf_to` can be
  `gf_from`. If the time finite element of `gf_to` does not contain the polynomial,
  `gf_to` is its L2 projection in time.
- **`ReconstructGFInTime(gf, gf_initial, gf_rec)`**: continuous reconstruction in time of
  the solution of a discontinuous Galerkin method in time. With the jump `[u]` of the
  solution `u` (order `k` in time) w.r.t. the initial values of the time slab,
  `u_rec = u - [u] R` with the Radau polynomial `R` of degree `k + 1` (`R(0) = 1`,
  `R(1) = 0`, orthogonal to the polynomials of degree `k - 1`) has the order `k + 1` in
  time and is continuous over the time slabs. For `k = 0` it is the linear interpolation
  in time of the solutions of the implicit Euler method. New demo
  `demos/spacetime/spacetimeDG_unfitted_reconstruction.py`: on a moving domain the
  reconstruction needs a strip of active elements around the domain; its error is one
  order better than that of the DG solution for `k > 0`, for `k = 0` its time derivative
  converges with first order.
- New demo `demos/spacetime/spacetimeDG_unfitted_stokes.py`: time-dependent Stokes
  problem in a box around a moving obstacle with an unfitted space-time Taylor-Hood
  discretization (DG in time, Nitsche, mean value of the pressure with `tfe * N`).
- **`DrawDC` draws only one part of the domain** if `fneg` or `fpos` is `None`, e.g.
  `DrawDC(lsetp1, u, None, mesh, "u", deformation=deformation)` for an unfitted problem
  on the domain where the level set function is negative. In the webgui the function is
  cut off at the interface (for every pixel, in the fragment shader) and the mesh lines of
  the elements without a drawn part are hidden; `Redraw` follows a level set function
  that changes. In the Netgen GUI the function is zero in the other part (as with
  `fpos=0` before). The demos of unfitted problems on one domain use it.
- **`DrawElements(elements, mesh, name)`** draws the elements of a BitArray, e.g. the
  active elements `ci.GetElementsOfType(HASNEG)`, in one color, and
  `DrawElements(elements, mesh, name, function=u)` a function on these elements only.
  In the webgui the other elements are not drawn (with the same technique as `DrawDC`);
  their mesh lines are drawn for the elements in one color (or with `whole_mesh=True`).
  In the Netgen GUI the function is zero on the other elements, as with
  `Draw(BitArrayCF(elements) * u, ...)` before. The demos use it.

### Bug fixes

- **`dtref` of space-time functions of order 0 in time** (`ScalarTimeFE(0) * V`) is zero.
  Before, it was the function itself, so that a DG method of order 0 in time (the
  implicit Euler method) with the term `dtref(u) * v` did not converge.
- **`LevelSetMeshAdaptation_Spacetime.CalcDeformation(..., new_slab=False)`** for repeated
  calls on the same time slab, e.g. in an iteration for the level set function. The
  GridFunctions registered with `ProjectOnUpdate` are then projected from their state
  and the deformation at the end of the previous time slab. Before (and still with the
  default `new_slab=True`, which starts a new time slab), every call projected them once
  more, the second one from the deformation at the end of the time slab itself.
  `ProjectGFs` now always projects from the state at the begin of the time slab, so
  that it can be called repeatedly.
- The color map of `DrawDC` in the webgui (autoscale) is that of the drawn function.
  Before, the values of the level set function were taken into account as well.
- **`xfem.cutmg` with current NGSolve master.** NGSolve now checks the vector sizes when
  operators are applied from Python. The multigrid (`MultiGridCL`) applied the matrices,
  smoothers and the coarse grid inverse of the coarser levels to vectors of the finest
  level; it now works on the leading part of the vectors that belongs to the level.
- Demos and tests no longer pass `dirichlet=[]` to spaces (rejected by NGSolve master
  since 2026-11-27; it has the same meaning as no `dirichlet` argument), and they name
  the Dirichlet boundaries (`dirichlet=".*"`) instead of numbering them (`[1,2,3,4]`).
  The jupyter tutorials do the same.

## 2.2.2608

Requires NGSolve 6.2.2608.

### Breaking changes

- **Level sets that are not piecewise linear GridFunctions** (higher order GridFunctions,
  general CoefficientFunctions) are no longer silently interpolated piecewise linearly
  on cut elements: by default (`ngsxfemglobals.cut_quadrature = "auto"`) the
  Algoim-based quadrature w.r.t. the level set function itself is used (more accurate,
  different results). With `cut_quadrature = "standard"` such level sets raise an
  exception, unless `subdivlvl > 0` (subdivision approach) is used. For the previous
  behaviour, interpolate the level set function with `InterpolateToP1`.
  With `subdivlvl > 0` such level sets used the subdivision approach (piecewise linear
  interpolation on a subdivided element). With `"auto"` they now use Algoim on a
  subdivided element (more accurate, but more expensive for many subdivision levels); the
  subdivision approach is still available with `cut_quadrature = "standard"`.
  See `doc/cut-quadrature.md` for an overview of which quadrature is used when.

### New features

- **Algoim-based cut quadrature.** The quadrature of the [Algoim](https://algoim.github.io/)
  library (R. I. Saye, bundled in `external_dependencies/algoim`) is used on cut
  elements for level set functions that are not piecewise linear GridFunctions. It works
  directly with higher order level set functions (no piecewise linear approximation, no
  mesh deformation), on segments, triangles, quadrilaterals, tetrahedra and hexahedra.
  Selection:
  ```python
  ngsxfemglobals.cut_quadrature = "auto"   # default; or "standard" / "algoim"
  dx = dCut(lset_ho, NEG, cut_quadrature="algoim")   # per integral
  ci = CutInfo(mesh, lset_ho, cut_quadrature="algoim")
  ```
  `"auto"` (default) uses the standard rules for piecewise linear level set GridFunctions
  (unchanged, also in the isoparametric approach) and Algoim for all other level sets; the
  use of Algoim is reported once per run in the terminal (with link and reference to cite),
  mentioning an automatic choice. Algoim is used for element,
  boundary (`vb=BND`, including interfaces on the boundary), facet (`skeleton=True`) and
  element boundary (`element_boundary=True`) integrals and for multiple level sets
  (`DomainTypeArray`, also on quadrilaterals and hexahedra, `MultiLevelsetCutInfo`).
  Algoim also supports prisms, which the standard rules do not support; on prisms (and for
  multiple level sets on quadrilaterals, hexahedra and prisms) `"auto"` uses Algoim also for
  piecewise linear level sets. See `demos/fictdom_algoim.py` and `CUT_QUADRATURE`.

- **Algoim-based space-time quadrature** (1D+t, 2D+t, 3D+t) for space-time level sets of
  higher order in space (`GridFunction` on `ScalarTimeFE(k_t) * H1(mesh, order=k_s)`) and
  for `CoefficientFunction`s of the reference time `tref`, e.g.
  ```python
  lset = GridFunction(ScalarTimeFE(2) * H1(mesh, order=2))
  lset.Set(levelset)   # levelset depends on t = told + delta_t * tref
  dQ = delta_t * dCut(lset, NEG, time_order=4)
  dOmnew = dCut(lset, NEG, tref=1)
  ```
  No space-time mesh deformation (`LevelSetMeshAdaptation_Spacetime`) is needed. Supported
  are element integrals, skeleton facet integrals (including interfaces on faces in 3D+t,
  which the standard space-time rules do not support), integrals at a fixed reference time
  (`tref`) and `CutInfo(..., time_order=...)`. The quadrature works in space-time (time
  preferably as the outermost integration variable); on tetrahedra, time slicing at the
  sign changes of the level set in the vertices is combined with the spatial rules at fixed
  times. Space-time level sets that are piecewise linear in space keep the standard rules
  with `cut_quadrature="auto"`. Multiple level sets (`DomainTypeArray`) are supported in
  space-time and at fixed reference times as well (which the standard rules do not support;
  3D+t by time slicing), also by `MultiLevelsetCutInfo(mesh, lsets, time_order=...)`. The Algoim-based space-time rules are considerably more
  expensive than the standard (isoparametric) ones (in the space-time demos: about 10-20x
  in 2D+t, 15x in 3D+t).

- `Integrate` on level set domains and `CutInfo` increase their local heap automatically
  on overflow.

- In 3D, level set polynomials of degree 4 and higher (e.g. general `CoefficientFunction`s
  with the default `ngsxfemglobals.algoim_lset_order = 4`) can exceed what the Algoim-based
  quadrature can treat on meshes that are coarse compared to the curvature of the interface.
  This is reported as an exception that names the remedies (lower degree, finer mesh,
  `subdivlvl > 0`).

### Bug fixes

- Space-time level set GridFunctions of higher order in space were treated as piecewise
  linear by the standard space-time rules (`SpaceTimeFESpace` does not report the order of
  its spatial space), which gave wrong integrals without notice. They now use the
  Algoim-based rules (`cut_quadrature="auto"`) or raise an exception (`"standard"`).
  The same holds for level sets in `Discontinuous(H1(mesh, order=k))`, k >= 2.

- `XFESpace` with a higher order level set in 3D: local heap overflow in the update of its
  `CutInfo` (fixed heap size).

- Element boundary cut integrals (`element_boundary=True`) of NEG/POS parts on 3D
  elements were scaled wrongly; interfaces on boundary faces in 3D (`dCut(lset, IF,
  vb=BND)`) gave NaN.

- `CompoundProlongation` (used by `xfem.cutmg`, tutorial `cutmg.ipynb`): segmentation fault
  in `Update` with NGSolve 6.2.2601 and newer.

- Ghost penalty (`dFacetPatch`) with a coefficient evaluated in the neighbour element
  (`.Other()`): the scalar evaluation (`ngsxfemglobals.simd_eval = False`, or the
  automatic fallback if a coefficient has no SIMD evaluation, e.g. a GridFunction on
  another mesh) raised "other mir not set"; the fallback used undefined integration points.

- MPI: `GetDofsOfElements`, `GetDofsOfFacets` and `Restrict` mark a dof on a subdomain
  interface on all ranks if it is marked on one of them. Before, CutFEM with MPI could
  give wrong results or crash (seen in 3D). Facet terms across subdomain interfaces (ghost
  penalty) still need support from NGSolve.

## 2.1.2608

Requires NGSolve 6.2.2608.

### Breaking changes

- **Installed header location changed.** Headers are no longer installed flat
  into the NGSolve include directory but into the Python package, keeping the
  source layout: `<site-packages>/xfem/include/{cutint,xfem,spacetime,lsetcurving,utils}/`.
  Code that includes ngsxfem headers needs to be adapted, e.g.
  `#include <xfem/aggregates.hpp>`, `#include <cutint/lsetintdomain.hpp>`.
  The recommended way is to use the new CMake package (see below).
- `NoDeformation(mesh, ...)`: `mesh` is now a required argument.

### New features

- **Reusable C++ core library.** The C++ part is split into a shared library
  `xfem_core` and the Python extension module `xfem`, which links against it.
  Other projects (e.g. further NGSolve add-ons) can link against ngsxfem:
  ```cmake
  execute_process(COMMAND ${Python3_EXECUTABLE} -m xfem.config
                  OUTPUT_VARIABLE xfem_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
  find_package(xfem CONFIG REQUIRED)
  target_link_libraries(my_target PRIVATE xfem::core)
  ```
  `xfem.config` also provides `get_include_dir()` and `get_library_dir()`.
  See `INSTALLATION.md`.
- **Windows**: the C++ core exports its symbols as a DLL (`NGSXFEM_API`); Windows
  wheels are now built and tested like the Linux/macOS ones (also for CPython 3.10).

### Bug fixes

- `LevelSetMeshAdaptation` with `boundary_tangential`: elements that touch
  several selected boundaries (corners) are excluded from the `qn` projection.
  This avoids an over-correction there.
- Space-time VTK output: the output file is now closed after writing.
- `RestrictedDiffOp`: the flux on elements without dofs was zeroed with the
  wrong matrix shape.
- Integration of SIMD coefficient functions (`Integrate` and the cut
  integrals): corrected matrix shape (worked before only because of the identical
  memory layout).
- Compatibility fixes for current NGSolve (`FV<double>`, `constexpr if`).

### Build, packaging and CI

- ngsolve is now pinned exactly (`ngsolve==6.2.2607`) for building and at runtime;
  the custom dependency provider `_ngsolve_deps_provider.py` was removed.
- `ngsolve_addon.cmake` updated to the current NGSolve add-on template
  (`add_ngsolve_addon_library`, relative RPATHs, exported CMake targets);
  the C++ standard remains C++20.
- PyPI workflow reworked: wheels are tested with `pytest` in CI, builds can be
  triggered manually (`ngsolve_version`, `dry_run`), and new NGSolve releases
  are picked up automatically via `ngsolve-release-watcher`.
- Test extras: `pip install xfem[test]` now also installs `scipy` and `psutil`.

### Documentation

- Literature page rebuilt from a single data file (`doc/literature.yaml`), with
  about 30 new entries, updated journal references and links to
  reproduction code.
- Compiled PDFs (`literature.pdf`, `feature-details.pdf`) are published next
  to the Sphinx pages and linked directly from the README.
