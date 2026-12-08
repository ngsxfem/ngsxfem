"""
(ngs)xfem
=========

A module for unfitted finite element discretizations in NGSolve

Submodules:
xfem.cutmg ... MultiGrid for CutFEM
xfem.lsetcurving ... isoparametric unfitted FEM
xfem.lset_spacetime ... isoparametric unfitted space-time FEM
xfem.mlset ... multiple level sets
xfem.utils ... some example level set geometries
"""

import os
import sys

if sys.platform.startswith("win"):
    _dll_directory = os.add_dll_directory(os.path.dirname(__file__))
del os, sys

from ngsolve import (L2, VOL, BitArray, CoefficientFunction, FESpace,
                     GridFunction, H1, IfPos, LinearForm, Parameter, dx)
from ngsolve.comp import Integrate as ngsolve_Integrate
from ngsolve.comp import ProxyFunction
from ngsolve.comp import SymbolicBFI as ngsolve_SymbolicBFI
from ngsolve.comp import SymbolicLFI as ngsolve_SymbolicLFI
from xfem.xfem import *
#from xfem.ngs_check import check_if_ngsolve_newer_than, __ngsolve_required__

from ._version import __version__

#check_if_ngsolve_newer_than(__ngsolve_required__)

def HAS(domain_type):
    """
For a given domain_type return the combined domain type that 
includes all elements that have a part in the domain type.
    """
    if domain_type == NEG:
        return HASNEG
    elif domain_type == POS:
        return HASPOS
    elif domain_type == IF:
        return IF
    else:
        raise Exception("invalid domain type")

def extend(func):
    """
Evaluates the XFiniteElement-function independent of the level set domains.

Note:
This will lead to the same behavior as the function that the XFiniteElement-function is based
on.
    """
    if func.derivname == "extend":
        return func.Deriv()
    add = func.Operator("extend")
    if add:
        return add
    raise Exception("cannot form extend")

def pos(func):
    """
Evaluates an XFiniteElement-function assuming a positive level set domain.

Note:
This can lead to non-zero values also in domains where the level set function is non-positive.
    """
    if func.derivname == "pos":
        return func.Deriv()
    add = func.Operator("pos")
    if add:
        return add
    raise Exception("cannot form pos")

def neg(func):
    """
Evaluates an XFiniteElement-function assuming a negative level set domain.

Note:
This can lead to non-zero values also in domains where the level set function is non-negative.
    """
    if func.derivname == "neg":
        return func.Deriv()
    add = func.Operator("neg")
    if add:
        return add
    raise Exception("cannot form neg")

def extend_grad(func):
    """
Evaluates the gradient of an XFiniteElement-function independent of the level set domains.

Note:
This will lead to the same behavior as the function that the XFiniteElement-function is based on.
    """
    if func.derivname == "extendgrad":
        return func.Deriv()
    add = func.Operator("extendgrad")
    if add:
        return add
    raise Exception("cannot form extend_grad")

def pos_grad(func):
    """
Evaluates the gradient of an XFiniteElement-function assuming a positive level set domain.

Note:
This can lead to non-zero values also in domains where the level set function is non-positive.
    """
    if func.derivname == "posgrad":
        return func.Deriv()
    add = func.Operator("posgrad")
    if add:
        return add
    raise Exception("cannot form pos_grad")

def neg_grad(func):
    """
Evaluates the gradient of an XFiniteElement-function assuming a negative level set domain.

Note:
This can lead to non-zero values also in domains where the level set function is non-negative.
    """
    if func.derivname == "neggrad":
        return func.Deriv()
    add = func.Operator("neggrad")
    if add:
        return add
    raise Exception("cannot form neg_grad")

def dtref(func):
    """
Evaluates the time derivative (w.r.t. the reference time interval) of a Space-Time function.
    """
    add = func.Operator("dt")
    if add:
        return add
    raise Exception("cannot form dt")

def ddtref(func):
    """
Evaluates the 2nd time derivative (w.r.t. the reference time interval) of a Space-Time function.
    """
    add = func.Operator("ddt")
    if add:
        return add
    raise Exception("cannot form ddt")

def dt(func):
    """
Deprecated: use "dtref" instead
    """
    print("WARNING: dt is deprecated. Use \"dtref\" instead. \n         Note that the operator acts w.r.t. the reference time intervals.")
    return dtref(func)



def SymbolicBFIWrapper(levelset_domain=None, *args, **kwargs):
    """
Wrapper around SymbolicBFI to allow for integrators on level set domains (see also
SymbolicCutBFI). The dictionary contains the level set function (CoefficientFunction or
GridFunction) and the domain-type (NEG/POS/IF). If the dictionary is not provided, the standard
SymbolicBFI function from NGSolve will be called.

Parameters

levelset_domain : dictionary
  entries:

  * "levelset":

    single level set : ngsolve.CoefficientFunction
      CoefficientFunction that describes the geometry. A GridFunction of an FESpace with scalar
      continuous piecewise (multi-) linear basis functions is treated with the standard rules,
      other level set functions with the Algoim-based quadrature (see "cut_quadrature").

    multiple level sets : tuple(ngsolve.GridFunction)
      Tuple of GridFunctions that describe the geometry.

  * "domain_type" :

    single level set : {NEG,POS,IF} (ENUM)
      Integration on the domain where either:

      * the level set function is negative (NEG)
      * the level set function is positive (POS)
      * the level set function is zero     (IF )

    multiple level sets : {tuple({ENUM}), list(tuple(ENUM)), DomainTypeArray}
      Integration on the domains specified

  * "subdivlvl" : int
    On simplex meshes a subtriangulation is created on which the level set function lset is
    interpolated piecewise linearly. Based on this approximation, the integration rule is
    constructed. Note: this argument only works on simplices.
    With the Algoim-based quadrature (see "cut_quadrature"), subdivlvl is the number of
    uniform subdivisions of a cut element before Algoim is applied (all element types).
  * "order" : int
    (default: entry does not exist or value -1)
    overwrites "order"-arguments in the integration
  * "quad_dir_policy" : {FIRST, OPTIMAL, FALLBACK} (ENUM)
    Integration direction policy for iterated integrals approach

    * first direction is used unless not applicable (FIRST)
    * best direction (in terms of transformation constant) is used (OPTIMAL)
    * subdivision into simplices is always used (FALLBACK)
  * "cut_quadrature" : {"standard", "algoim", "auto"} (or CUT_QUADRATURE)
    Quadrature method on cut elements (default: ngsxfemglobals.cut_quadrature)

Other Parameters :

  form : ngsolve.CoefficientFunction
    form to integrate

  VOL_or_BND : {VOL,BND}
    integrator is defined in the volume or boundary

  element_boundary : boolean
    Integration of the boundary of an element
    (not active for level set domains)

  skeleton : boolean
    Integration over element-interface

  definedon : Region
    Domain description on where the integrator is defined

  definedonelements: BitArray
    BitArray that allows integration only on elements or facets (if skeleton=True) that are marked
    True.

  deformation : GridFunction
    Specify a specific mesh deformation for a bilinear form

  order : int
    Modifies the order of the quadrature rule used. This is overruled by "order"-entry of the 
    levelset_domain dictionary, if the dictionary entry exists.

  time_order : int
    order in time that is used in the space-time integration. time_order=-1 means that no space-time
    rule will be applied. This is only relevant for space-time discretizations.
"""
    if levelset_domain is not None and type(levelset_domain)==dict:
        # shallow copy is sufficient to modify "order" and "time_order" locally
        levelset_domain_local = levelset_domain.copy()
        if "order" in kwargs:
            if not "order" in levelset_domain_local:
                levelset_domain_local["order"] = kwargs["order"]
            del kwargs["order"]
        if "time_order" in kwargs:
            if not "time_order" in levelset_domain_local or levelset_domain_local["time_order"] == -1:
                levelset_domain_local["time_order"] = kwargs["time_order"]
            del kwargs["time_order"]

        # print("SymbolicBFI-Wrapper: SymbolicCutBFI called")
        return SymbolicCutBFI(levelset_domain=levelset_domain_local,*args, **kwargs)
    else:
        # print("SymbolicBFI-Wrapper: original SymbolicBFI called")
        if (levelset_domain is None):
            return ngsolve_SymbolicBFI(*args,**kwargs)
        else:
            return ngsolve_SymbolicBFI(levelset_domain,*args,**kwargs)

def SymbolicLFIWrapper(levelset_domain=None, *args, **kwargs):
    """
Wrapper around SymbolicLFI to allow for integrators on level set domains (see also
SymbolicCutLFI). The dictionary contains the level set function (CoefficientFunction or
GridFunction) and the domain-type (NEG/POS/IF). If the dictionary is not provided, the standard
SymbolicLFI function from NGSolve will be called.

Parameters

levelset_domain : dictionary
  entries:

  * "levelset":

    single level set : ngsolve.CoefficientFunction
      CoefficientFunction that describes the geometry. A GridFunction of an FESpace with scalar
      continuous piecewise (multi-) linear basis functions is treated with the standard rules,
      other level set functions with the Algoim-based quadrature (see "cut_quadrature").

    multiple level sets : tuple(ngsolve.GridFunction)
      Tuple of GridFunctions that describe the geometry.

  * "domain_type" :

    single level set : {NEG,POS,IF} (ENUM)
      Integration on the domain where either:

      * the level set function is negative (NEG)
      * the level set function is positive (POS)
      * the level set function is zero     (IF )

    multiple level sets : {tuple({ENUM}), list(tuple(ENUM)), DomainTypeArray}
      Integration on the domains specified

  * "subdivlvl" : int
    On simplex meshes a subtriangulation is created on which the level set function lset is
    interpolated piecewise linearly. Based on this approximation, the integration rule is
    constructed. Note: this argument only works on simplices.
    With the Algoim-based quadrature (see "cut_quadrature"), subdivlvl is the number of
    uniform subdivisions of a cut element before Algoim is applied (all element types).
  * "order" : int
    (default: entry does not exist or value -1)
    overwrites "order"-arguments in the integration
  * "quad_dir_policy" : {FIRST, OPTIMAL, FALLBACK} (ENUM)
    Integration direction policy for iterated integrals approach

    * first direction is used unless not applicable (FIRST)
    * best direction (in terms of transformation constant) is used (OPTIMAL)
    * subdivision into simplices is always used (FALLBACK)
  * "cut_quadrature" : {"standard", "algoim", "auto"} (or CUT_QUADRATURE)
    Quadrature method on cut elements (default: ngsxfemglobals.cut_quadrature)

Other Parameters :

  form : ngsolve.CoefficientFunction
    form to integrate

  VOL_or_BND : {VOL,BND}
    integrator is defined in the volume or boundary

  element_boundary : boolean
    Integration of the boundary of an element
    (not active for level set domains)

  skeleton : boolean
    Integration over element-interface

  definedon : Region
    Domain description on where the integrator is defined

  definedonelements: BitArray
    BitArray that allows integration only on elements or facets (if skeleton=True) that are marked
    True.

  deformation : GridFunction
      Specify a specific mesh deformation for a linear form

  order : int
    Modifies the order of the quadrature rule used. This is overruled by "order"-entry of the 
    levelset_domain dictionary, if the dictionary entry exists.

  time_order : int
    order in time that is used in the space-time integration. time_order=-1 means that no space-time
    rule will be applied. This is only relevant for space-time discretizations. Note that
    time_order can only be active if the key "time_order" of the levelset_domain is not set (or -1)
"""
    if levelset_domain is not None and type(levelset_domain)==dict:
        # shallow copy is sufficient to modify "order" and "time_order" locally
        levelset_domain_local = levelset_domain.copy()      
        if "order" in kwargs:
            if not "order" in levelset_domain_local:
                levelset_domain_local["order"] = kwargs["order"]
            del kwargs["order"]
        if "time_order" in kwargs:
            if not "time_order" in levelset_domain_local or levelset_domain_local["time_order"] == -1:
                levelset_domain_local["time_order"] = kwargs["time_order"]
            del kwargs["time_order"]
        
        return SymbolicCutLFI(levelset_domain=levelset_domain_local,*args, **kwargs)
    else:
        if (levelset_domain is None):
            return ngsolve_SymbolicLFI(*args,**kwargs)
        else:
            return ngsolve_SymbolicLFI(levelset_domain,*args,**kwargs)

def Integrate_X_special_args(levelset_domain={}, cf=None, mesh=None, VOL_or_BND=VOL, order=5, time_order=-1, 
    region_wise=False, element_wise = False, heapsize=1000000, 
    deformation=None, ip_container=None):
    """
Integrate_X_special_args should not be called directly.
See documentation of Integrate.
    """
    levelset_domain_local = levelset_domain.copy() 
    if not "order" in levelset_domain_local or levelset_domain_local["order"] == -1:
        levelset_domain_local["order"] = order
    if not "time_order" in levelset_domain_local or levelset_domain_local["time_order"] == -1:
        levelset_domain_local["time_order"] = time_order
    # cut integration rules can have many integration points (e.g. the Algoim-based
    # rules in 3D, see cut_quadrature); on a local heap overflow the computation is
    # repeated with a larger heap
    n_ip = len(ip_container) if ip_container is not None else 0
    while True:
        try:
            return IntegrateX(levelset_domain = levelset_domain_local,
                              mesh=mesh, cf=cf,
                              deformation=deformation,
                              ip_container=ip_container,
                              element_wise=element_wise,
                              heapsize=heapsize
                              )
        except Exception as e:
            if "Local Heap overflow" not in str(e) or heapsize >= 10**9:
                raise
            heapsize *= 10
            if ip_container is not None:
                del ip_container[n_ip:]


##### THIS IS ANOTHER WRAPPER (original IntegrateX-interface is pretty ugly...) TODO
def Integrate(levelset_domain=None, *args, **kwargs):
    """
Integrate-wrapper. If a dictionary 'levelset_domain' is provided integration will be done on the
level set part of the mesh. The dictionary contains the level set function (CoefficientFunction or
GridFunction) and the domain-type (NEG/POS/IF). If the dictionary is not provided, the standard
Integrate function from NGSolve will be called.

Parameters

levelset_domain : dictionary
  entries:

  * "levelset":

    single level set : ngsolve.CoefficientFunction
      CoefficientFunction that describes the geometry. A GridFunction of an FESpace with scalar
      continuous piecewise (multi-) linear basis functions is treated with the standard rules,
      other level set functions with the Algoim-based quadrature (see "cut_quadrature").

    multiple level sets : tuple(ngsolve.GridFunction)
      Tuple of GridFunctions that describe the geometry.

  * "domain_type" :

    single level set : {NEG,POS,IF} (ENUM)
      Integration on the domain where either:

      * the level set function is negative (NEG)
      * the level set function is positive (POS)
      * the level set function is zero     (IF )

    multiple level sets : {tuple({ENUM}), list(tuple(ENUM)), DomainTypeArray}
      Integration on the domains specified

  * "subdivlvl" : int
    On simplex meshes a subtriangulation is created on which the level set function lset is
    interpolated piecewise linearly. Based on this approximation, the integration rule is
    constructed. Note: this argument only works on simplices.
    With the Algoim-based quadrature (see "cut_quadrature"), subdivlvl is the number of
    uniform subdivisions of a cut element before Algoim is applied (all element types).
  * "order" : int
    (default: entry does not exist or value -1)
    overwrites "order"-arguments in the integration (affects only spatial integration)
  * "time_order" : int 
    defines integration order in time (for space-time integrals only)
  * "quad_dir_policy" : {FIRST, OPTIMAL, FALLBACK} (ENUM)
    Integration direction policy for iterated integrals approach

    * first direction is used unless not applicable (FIRST)
    * best direction (in terms of transformation constant) is used (OPTIMAL)
    * subdivision into simplices is always used (FALLBACK)
  * "cut_quadrature" : {"standard", "algoim", "auto"} (or CUT_QUADRATURE)
    Quadrature method on cut elements (default: ngsxfemglobals.cut_quadrature)

mesh :
  Mesh to integrate on (on some part)

cf : ngsolve.CoefficientFunction
  the integrand

order : int (default = 5)
  integration order. Can be overruled by "order"-entry of the levelset_domain dictionary.

time_order : int (default = -1)
  integration order in time (for space-time integration), default: -1 (no space-time integrals)

region_wise : bool
  (only active for non-levelset version)

element_wise : bool
  integration result is return per element

deformation : gridfunction (or None)
  deformation of the mesh (only active if levelset_domain is not None)

ip_container : list (or None)
  a list to store integration points (for debugging or visualization purposes only!)

heapsize : int
  heapsize for local computations (increased automatically if necessary for
  integrals on level set domains).
    """
    if levelset_domain is not None and type(levelset_domain)==dict:
        # print("Integrate-Wrapper: IntegrateX called")
        return Integrate_X_special_args(levelset_domain, *args, **kwargs)
    else:
        # print("Integrate-Wrapper: original Integrate called")
        if (levelset_domain is None):
            return ngsolve_Integrate(*args,**kwargs)
        else:
            newargs = [levelset_domain]
            for q in args:
                newargs.append(q)
            return ngsolve_Integrate(*newargs,**kwargs)

def IndicatorCF(mesh, ba, facets = False):
    """
Returns a CoefficientFunction that evaluates a BitArray. On elements/facets with an index i where
the BitArray evaluates to true the CoefficientFunction will evaluate as 1, otherwise as 0. Similar
functionality (only on elements) can be obtained with BitArrayCF.
    """
    if facets:
        ret = GridFunction(FESpace("facet",mesh,order=0))
        ret.vec[:] = 0
        ret.vec[ba] = 1
        return ret
    else:
        return BitArrayCF(BitArray(ba))

def CutRatioGF(cutinfo):
    """
Ratio between negative and full part of an element. Vector taken from CutInfo and put into a
piecewise constant GridFunction.
    """
    ret = GridFunction(L2(cutinfo.Mesh(),order=0))
    ret.vec.data = cutinfo.GetCutRatios(VOL)
    return ret

def kappa(mesh,lset_approx, subdivlvl=0):
    """
Tuple of ratios between negative/positive and full
part of an element (deprecated).
    """
    print("kappa-function is deprecated - use CutRatioGF instead")
    kappa1 = GridFunction(L2(mesh,order=0))
    lset_neg = { "levelset" : lset_approx, "domain_type" : NEG, "subdivlvl" : subdivlvl}
    kappa_f = LinearForm(kappa1.space)
    kappa_f += SymbolicLFI(levelset_domain = lset_neg, form = kappa1.space.TestFunction() )
    kappa_f.Assemble();
    kappa1.space.SolveM(CoefficientFunction(1.0),kappa_f.vec)
    kappa1.vec.data = kappa_f.vec
    kappa2 = 1.0 - kappa1
    return (kappa1,kappa2)

def IsCut(mesh,lset_approx, subdivlvl=0):
    """
GridFunction that is 1 on cut elements, 0 otherwise (deprecated). Use CutInfo-functionality (perhaps
combined with BitArrayCF).
    """
    print("IsCut-function is deprecated - use CutInfo-functionality instead")
    def cut(kappa):
        if (kappa > 1e-16 and kappa < 1.0-1e-16):
            return 1.0
        else:
            return 0.0
    kappa1, dummycf = kappa(mesh,lset_approx,subdivlvl)
    for i in range(len(kappa1.vec)):
        kappa1.vec[i] = cut(kappa1.vec[i])
    # from numpy import vectorize
    # cut = vectorize(cut)
    # kappa1.vec.FV().NumPy()[:] = cut(kappa1.vec.FV().NumPy())
    return kappa1

all_domain_types = [ DOMAIN_TYPE.NEG,
                     DOMAIN_TYPE.POS,
                     DOMAIN_TYPE.IF ]            

all_combined_domain_types = [ COMBINED_DOMAIN_TYPE.NO,
                              COMBINED_DOMAIN_TYPE.CDOM_NEG,
                              COMBINED_DOMAIN_TYPE.CDOM_POS,
                              COMBINED_DOMAIN_TYPE.UNCUT,
                              COMBINED_DOMAIN_TYPE.CDOM_IF,
                              COMBINED_DOMAIN_TYPE.HASNEG,
                              COMBINED_DOMAIN_TYPE.HASPOS,
                              COMBINED_DOMAIN_TYPE.ANY ]            

def SpaceTimeWeakSet(gfu_e, cf, space_fes):
    """
Ondocumented feature
    """
    gfu_e_repl = GridFunction(space_fes)
    gfu_e_repl.Set( cf )
    gfu_e.vec[:].data = gfu_e_repl.vec

ngsolveSet = GridFunction.Set
def SpaceTimeSet(self, cf, *args, **kwargs):
    """
Overrides the NGSolve version of Set in case of a space-time FESpace.
In this case the usual Set() is used on each nodal dof in time.
    """
    if (isinstance(self.space,CSpaceTimeFESpace)):
      cf = CoefficientFunction(cf)
      gfs = GridFunction(self.space.spaceFES)
      ndof_node = len(gfs.vec)
      j = 0
      for i,ti in enumerate(self.space.TimeFE_nodes()):
        if self.space.IsTimeNodeActive(i):
          ngsolveSet(gfs,fix_tref(cf,ti), *args, **kwargs)
          self.vec[j*ndof_node : (j+1)*ndof_node].data = gfs.vec[:]
          j += 1
    else:
      ngsolveSet(self,cf, *args, **kwargs)

ngsolveMul = FESpace.__mul__
def SpaceTimeMul(self, other):
    """
Overrides the NGSolve version of FESpace.__mul__ (which only accepts FESpaces)
so that `fes * tfe` with a time finite element is the space-time space `tfe * fes`.
    """
    if isinstance(other, ScalarTimeFE):
      return other * self
    return ngsolveMul(self, other)

def fix_tref(obj,time,*args,**kwargs):
    """
Takes a (possibly space-time) CoefficientFunction and fixes the temporal
variable to `time` and return this as a new CoefficientFunction.
Note that all operations are done on the unit interval it is the 
reference time that is fixed. 
    """

    if not isinstance(time, Parameter):
      if isinstance(obj,GridFunction) or isinstance(obj,ProxyFunction):
        if time == 0:
          return obj.Operator("fix_tref_bottom")
        elif time == 1: 
          return obj.Operator("fix_tref_top")
        elif isinstance(obj,GridFunction):
          return fix_tref_gf(obj,time,*args,**kwargs)
      elif isinstance(obj,ProxyFunction):
        return fix_tref_proxy(obj,time,*args,**kwargs)

    if isinstance(obj,CoefficientFunction):
      return fix_tref_coef(obj,time,*args,**kwargs)
    else:
      raise Exception("obj is not a CoefficientFunction")

def fix_t_coef(obj,time,*args,**kwargs):
  print("WARNING: fix_t_coef is deprecated. Use \"fix_tref_coef\" instead. \n         Note that operators act w.r.t. the reference time intervals.")
  return fix_tref_coef(obj,time,*args,**kwargs)
def fix_t_gf(obj,time,*args,**kwargs):
  print("WARNING: fix_t_gf is deprecated. Use \"fix_tref_gf\" instead. \n         Note that operators act w.r.t. the reference time intervals.")
  return fix_tref_gf(obj,time,*args,**kwargs)
def fix_t_proxy(obj,time,*args,**kwargs):
  print("WARNING: fix_t_proxy is deprecated. Use \"fix_tref_proxy\" instead. \n         Note that operators act w.r.t. the reference time intervals.")
  return fix_tref_proxy(obj,time,*args,**kwargs)


def fix_t(obj,time,*args,**kwargs):
  """
  Deprecated: use "fix_tref" instead
  """
  print("WARNING: fix_t is deprecated. Use \"fix_tref\" instead. \n         Note that operators act w.r.t. the reference time intervals.")
  return fix_tref(obj,time,*args,**kwargs)

import ngsolve
from ngsolve.internal import *


class DummyScene:
  def __init__(self):
    pass
  def Redraw(self,blocking=False):
    ngsolve.Redraw(blocking=blocking)
dummy_scene = DummyScene()


def DrawDiscontinuous_std(StdDraw,levelset, fneg, fpos, *args, **kwargs):
    def StdDrawWithDummyScene(cf,*args,**kwargs):
        StdDraw(cf,*args,**kwargs)
        return dummy_scene

    kwargs.pop("active_elements", None)
    # parts of the domain cannot be hidden here: zero instead
    if fneg is None:
        fneg = 0 * CoefficientFunction(fpos)
    if fpos is None:
        fpos = 0 * CoefficientFunction(fneg)

    if "deformation" in kwargs and StdDraw.__module__ == "ngsolve.solve":
        args2 = list(args[:])
        args2[1] = "deformation_"+args[1]
        StdDraw(kwargs["deformation"],*tuple(args2),**kwargs)
        visoptions.deformation=1
    if not "sd" in kwargs:
        kwargs["sd"] = 5
        
    return StdDrawWithDummyScene(IfPos(levelset,fpos,fneg),*args,**kwargs)


class DrawDCData:
    """
What DrawDC draws in the webgui: fneg where the level set function is negative and fpos
where it is positive. With fneg = None or fpos = None this part of the domain is not drawn.
With levelset = None (DrawElements) fneg is drawn on the active_elements only.

The function values and the level set function are the three components of `values`. The
choice between them is made in the fragment shader (`eval_function`), i.e. for every pixel.
    """

    # The webgui puts eval_function into a "#define" of the fragment shader. What follows the
    # first line is shader source code: no pixel where value.z (level set function) is positive.
    hide_shader = ("xfemHide(value)\n"
                   "precision highp float;\n"
                   "vec3 xfemHide(vec3 value) { if (value.z > 0.0) discard; return vec3(value.xy, 0.0); }")

    def __init__(self, mesh, levelset, fneg, fpos, active_elements=None, hide_mesh_lines=True):
        self.mesh = mesh.mesh if isinstance(mesh, ngsolve.Region) else mesh
        if fneg is not None and fpos is not None:
            levelset = CoefficientFunction(levelset)
            self.lset_hide = None
            self.values = CoefficientFunction((levelset, fpos, fneg))
            self.eval_function = "value.x>0.0?value.y:value.z"
            self.eval = 0
            self.drawn = IfPos(levelset, fpos, fneg)
            return

        f = CoefficientFunction(fpos if fneg is None else fneg)
        self.mark_active_elements = active_elements is None
        self.active_elements = BitArray(self.mesh.ne) if active_elements is None else active_elements
        # positive on the elements without a drawn part
        if self.mesh.dim == 2:
            hidden_element = 0.5 - BitArrayCF(self.active_elements)
        else:
            # function for volume and surface elements: 1 on the active elements (and on
            # the elements that have only vertices of active elements)
            self.active_vertices = GridFunction(H1(self.mesh, order=1))
            hidden_element = 1 - 1e-8 - self.active_vertices
        # positive where nothing is drawn
        if levelset is None:
            self.lset_hide = hidden_element
        else:
            levelset = CoefficientFunction(levelset)
            self.lset_hide = -levelset if fneg is None else levelset
        # The mesh lines are not drawn where the first component is not a number: on the
        # elements without a drawn part
        if hide_mesh_lines:
            f_or_nan = IfPos(hidden_element, CoefficientFunction(tuple(f.dim * [float("nan")])), f)
        else:
            f_or_nan = f
        if f.dim == 1:
            self.values = CoefficientFunction((f_or_nan, 0, self.lset_hide))
            self.eval = 0
        else:
            # the norm of the vector
            self.values = CoefficientFunction((f_or_nan, self.lset_hide))
            self.eval = 3
        self.eval_function = self.hide_shader
        self.drawn = IfPos(self.lset_hide, float("nan"), ngsolve.Norm(f) if f.dim > 1 else f)

    def Lattice(self, order):
        """The points (i/order, j/order, k/order) of the reference elements"""
        lattice = [i / order for i in range(order + 1)]
        inside = {ngsolve.ET.TRIG: lambda x, y, z: x + y < 1 + 1e-9,
                  ngsolve.ET.QUAD: lambda x, y, z: True,
                  ngsolve.ET.TET: lambda x, y, z: x + y + z < 1 + 1e-9,
                  ngsolve.ET.PRISM: lambda x, y, z: x + y < 1 + 1e-9,
                  ngsolve.ET.PYRAMID: lambda x, y, z: max(x, y) + z < 1 + 1e-9,
                  ngsolve.ET.HEX: lambda x, y, z: True}
        rules = {}
        for et in inside:
            points = [(x, y, z) for x in lattice for y in lattice
                      for z in (lattice if et not in (ngsolve.ET.TRIG, ngsolve.ET.QUAD) else [0])
                      if inside[et](x, y, z)]
            rules[et] = ngsolve.IntegrationRule(points=points, weights=len(points) * [1])
        return rules

    def Update(self, order):
        """
        Marks the elements with a drawn part (unless active_elements are given): those with
        a point of the lattice where the level set function has the sign of the drawn part
        """
        if self.lset_hide is None:
            return
        if self.mark_active_elements:
            drawn_points = ngsolve_Integrate(IfPos(self.lset_hide, 0, 1) * ngsolve.dx(intrules=self.Lattice(order)),
                                             self.mesh, element_wise=True)
            self.active_elements[:] = BitArray((drawn_points.NumPy() > 0).tolist())
        if self.mesh.dim == 3:
            fes = self.active_vertices.space
            ones = self.active_vertices.vec.CreateVector()
            ones[:] = 1
            self.active_vertices.vec.data = ngsolve.Projector(GetDofsOfElements(fes, self.active_elements), True) * ones

    def MinMax(self, order):
        """Minimum and maximum of the drawn function at the points of the lattice"""
        values = self.drawn(self.mesh.MapToAllElements(self.Lattice(order), VOL)).flatten()
        values = values[values == values]
        return (min(values), max(values)) if len(values) else None


def DrawDCWebguiData(data, args, kwargs):
    """Render data of DrawDCData (see netgen.webgui.register_draw_type), also for every Redraw"""
    import ngsolve.webgui  # registers the function for a CoefficientFunction
    from netgen.webgui import _registered_draw_types
    order = max(kwargs["order"], 1)
    data.Update(order)
    render_data = _registered_draw_types[CoefficientFunction](data.values, args, kwargs)
    # not the minimum and maximum of all components of data.values
    minmax = data.MinMax(order)
    if minmax is not None:
        render_data["funcmin"], render_data["funcmax"] = minmax
    return render_data


def DrawDiscontinuous_webgui(WebGuiDraw,levelset, fneg, fpos, *args, **kwargs):
    if fneg is None and fpos is None:
        raise Exception("fneg and fpos are None: nothing to draw")
    # three components: level set function and two scalar functions or one with two components
    dims = [CoefficientFunction(f).dim for f in (fneg, fpos) if f is not None]
    if sum(dims) > 2:
        print("webgui discontinuous vis only for scalar functions (or functions with two components "
              "if one of fneg and fpos is None) a.t.m., switching to IfPos variant")
        return DrawDiscontinuous_std(WebGuiDraw,levelset, fneg, fpos, *args, **kwargs)

    from netgen.webgui import register_draw_type
    register_draw_type(DrawDCData)(DrawDCWebguiData)
    data = DrawDCData(args[0], levelset, fneg, fpos, kwargs.pop("active_elements", None))
    # The webgui defaults to eval="norm" for functions with three components
    settings = dict(kwargs.pop("settings", {}))
    settings.setdefault("eval", data.eval)
    return WebGuiDraw(data, eval_function=data.eval_function, settings=settings, *args, **kwargs)


def _DrawElementsFunction(elements, function, kwargs):
    """The function that DrawElements draws (1 if function is None) and the hidden part (positive)"""
    if function is None:
        function = CoefficientFunction(1)
        # one color for the elements
        kwargs.setdefault("min", 0)
        kwargs.setdefault("max", 1)
        kwargs.setdefault("autoscale", False)
    return CoefficientFunction(function), 0.5 - BitArrayCF(elements)


def DrawElements_std(StdDraw, elements, *args, function=None, whole_mesh=None, **kwargs):
    function, hidden = _DrawElementsFunction(elements, function, kwargs)
    # the other elements cannot be hidden here: zero instead
    return DrawDiscontinuous_std(StdDraw, hidden, function, None, *args, **kwargs)


def DrawElements_webgui(WebGuiDraw, elements, *args, function=None, whole_mesh=None, **kwargs):
    if whole_mesh is None:
        whole_mesh = function is None
    function, hidden = _DrawElementsFunction(elements, function, kwargs)
    if function.dim > 2:
        print("DrawElements in the webgui only for scalar functions (or functions with two "
              "components) a.t.m., the other elements are drawn with zero")
        return DrawElements_std(WebGuiDraw, elements, *args, function=function, **kwargs)

    from netgen.webgui import register_draw_type
    register_draw_type(DrawDCData)(DrawDCWebguiData)
    data = DrawDCData(args[0], None, function, None, elements, hide_mesh_lines=not whole_mesh)
    # The webgui defaults to eval="norm" for functions with three components
    settings = dict(kwargs.pop("settings", {}))
    settings.setdefault("eval", data.eval)
    return WebGuiDraw(data, eval_function=data.eval_function, settings=settings, *args, **kwargs)


def MakeElementsDraw(Draw):
    """
Generates a Draw-like function that draws (a function on) a subset of the elements, e.g.
the active elements of an unfitted discretization. If Draw is from the webgui, the other
elements are not drawn, otherwise the function is zero there.
    """
    if (Draw.__module__ == "ngsolve.webgui" or Draw.__module__ == "netgen.webgui"):
        ret = partial(DrawElements_webgui, Draw)
    else:
        ret = partial(DrawElements_std, Draw)
    ret.__doc__ = """
    Draws the elements of a BitArray, e.g. the active elements of an unfitted
    discretization, or a function on these elements only. Calls """ + Draw.__module__ + """.Draw.

    Parameters
    ----------
    elements : BitArray
        the elements to draw (one bit per volume element), e.g.
        ci.GetElementsOfType(HASNEG) of a CutInfo ci
    function : CoefficientFunction (optional)
        the function to draw on these elements. Default: one color for the elements
    whole_mesh : bool (optional)
        draw the mesh lines of all elements (default: True if function is None,
        otherwise only the mesh lines of the drawn elements)

        In the webgui the other elements are not drawn (only their mesh lines with
        whole_mesh), in the Netgen GUI the function is zero there.

    deformation : deformation (optional)
        (vectorial) CoefficientFunction that describes the deformation of the background mesh
    *remainder* : *
        all remainder arguments are passed to """ + Draw.__module__ + """.Draw

    Examples:
    >>> DrawElements(ci.GetElementsOfType(HASNEG), mesh, "active elements")
    >>> DrawElements(ci.GetElementsOfType(HASNEG), mesh, "u", function=u)
    """
    return ret

from functools import partial
def MakeDiscontinuousDraw(Draw):
    """
Generates a Draw-like visualization function. If Draw is from the webgui, a special evaluator is used to draw a pixel-sharp discontinuity otherwise an IfPos-CoefficientFunction is used.     
    """
    if (Draw.__module__ == "ngsolve.webgui" or Draw.__module__ == "netgen.webgui"):
        ret = partial(DrawDiscontinuous_webgui,Draw)
    else:
        ret = partial(DrawDiscontinuous_std,Draw)
    ret.__doc__ ="""
    Visualization method for functions that are non-smooth across 
    level set interfaces. Effectively calls """+Draw.__module__+""".Draw with
    a few manipulations. 

    Parameters
    ----------
    levelset : CoefficientFunction
        (scalar) CoefficientFunction that describes the (implicit) geometry 
    fneg : CoefficientFunction or None
        CoefficientFunction that is evaluated where the level set function is negative
    fpos : CoefficientFunction or None
        CoefficientFunction that is evaluated where the level set function is positive

        With fneg = None or fpos = None only the other part of the domain is drawn
        (unfitted problems on one domain): In the webgui the function is cut off at the
        interface and the mesh lines of the elements without a drawn part are hidden.
        In the Netgen GUI the function is zero in the other part.
        
    deformation : deformation (optional)
        (vectorial) CoefficientFunction that describes the deformation of the background mesh
    active_elements : BitArray (optional)
        elements with a drawn part if fneg or fpos is None, e.g. HASNEG elements of a
        CutInfo. By default these are the elements where the level set function has the
        corresponding sign in one of the points where the webgui evaluates it.
    *remainder* : *
        all remainder arguments are passed to """ +Draw.__module__ +""".Draw

    Example: the function u on the domain where the level set function is negative
    >>> DrawDC(lsetp1, u, None, mesh, "u", deformation=deformation)
    """
    return ret

class NoDeformation:
    """
Dummy deformation class. Does nothing to the mesh. Has two dummy members:
  * lset_p1 : ngsolve.GridFunction
    The piecewise linear level set function 
  * deform : ngsolve.GridFunction
    A zero GridFunction (for compatibility with netgen Draw(... deformation=))
Has method
  * self.CalcDeformation()
    Convenience function  for code compatibility with LevelSetMeshAdaptation class
    """

    def __init__(self, mesh, levelset=None, warn=True):
        self.deform = GridFunction(H1(mesh, order=1, dim=mesh.dim), "dummy_deform")
        self.deform.vec.data[:] = 0.0
        self.lset_p1 = GridFunction(H1(mesh, order=1))
        if levelset is not None:
            InterpolateToP1(levelset, self.lset_p1)
        self.warn = warn

    def __enter__(self):
        return self.lset_p1

    def __exit__(self, type, value, tb):
        pass

    def CalcDeformation(self, levelset):
        """
        P1 interpolation of levelset function for compatibility with
        """
        if self.warn is True:
            print('WARNING: CalcDeformation called on instance of NoDeformation. No deformation computed.')
        InterpolateToP1(levelset, self.lset_p1)
        return self.deform

try:
    __IPYTHON__
    from ipywidgets import interact, FloatSlider
    from ngsolve.webgui import Draw
    def TimeSlider_Draw(cf,mesh,*args,**kwargs):
        ts = Parameter(0)
        if not isinstance(cf,CoefficientFunction):
            cf = CoefficientFunction(cf)
        scene = Draw(fix_tref(cf,ts),mesh,*args,**kwargs); 
        def UpdateTime(time): 
            ts.Set(time); scene.Redraw()
        return interact(UpdateTime,time=FloatSlider(description="tref:", 
                                                    continuous_update=False,
                                                    min=0,max=1,step=.025))
    def TimeSlider_DrawDC(cf1,cf2,cf3,mesh,*args,**kwargs):
        """
Draw a (reference) time-dependent function that is discontinuous across an 
interface described by a level set function. Change reference time through
widget slider.

        Args:
            cf1 (CoefficientFunction): level set function
            cf2 (CoefficientFunction): function to draw where lset is negative
            cf3 (CoefficientFunction): function to draw where lset is positive
            (cf2 or cf3 can be None: this part of the domain is not drawn, cf. DrawDC)
            mesh (Mesh): Mesh

        Returns:
            widget element that allows to vary the reference time. 
        """
        DrawDC = MakeDiscontinuousDraw(Draw)
        ts = Parameter(0)
        def fix_ts(cf):
            if cf is None:
                return None
            if not isinstance(cf,CoefficientFunction):
                cf=CoefficientFunction(cf)
            return fix_tref(cf,ts)
        scene = DrawDC(fix_ts(cf1),fix_ts(cf2),fix_ts(cf3),mesh,*args,**kwargs); 
        def UpdateTime(time): 
            ts.Set(time); scene.Redraw()
        return interact(UpdateTime,time=FloatSlider(description="tref:", 
                                                    continuous_update=False,
                                                    min=0,max=1,step=.025))
    import ngsolve.webgui
    DrawDC = MakeDiscontinuousDraw(ngsolve.webgui.Draw)
    DrawElements = MakeElementsDraw(ngsolve.webgui.Draw)
        
except:
    def TimeSlider_Draw(cf,mesh,*args,**kwargs):
      print("TimeSlider_Draw only available in ipython mode")
    def TimeSlider_DrawDC(cf1,cf2,cf3,mesh,*args,**kwargs):
      print("TimeSlider_DrawDC only available in ipython mode")
    import ngsolve
    DrawDC = MakeDiscontinuousDraw(ngsolve.Draw)
    DrawElements = MakeElementsDraw(ngsolve.Draw)


_dCut_raw = CutDifferentialSymbol(VOL)
_dFacetPatch_raw = FacetPatchDifferentialSymbol(VOL)

def dFacetPatch(**kwargs):
    """
    Differential symbol for facet patch integrators.

    Parameters
    ----------
    definedon : Region
        Domain description on where the integrator is defined.
    deformation : ngsolve.GridFunction
        Mesh deformation that is applied during integration. Default: None.
    definedonelements : ngsolve.BitArray
        Allows integration only on a set of facets
        that are marked True. Default: None.
    time_order : int
        Order in time that is used in the space-time integration.
        Default: time_order=-1 means that no space-time rule will be
        applied. This is only relevant for space-time discretizations.
    tref : double
        Turn spatial integration into space-time integration with 
        fixed time tref.
    downscale : double
        Downscale integration rule around facet.

    Returns
    -------
      FacetPatchDifferentialSymbol(VOL)
    """
    if "element_vb" in kwargs or "element_boundary" in kwargs \
       or "skeleton" in kwargs:
        raise Exception("facet patch integrators are fixed to facet patches")
    return _dFacetPatch_raw(**kwargs)


def dCut(levelset, domain_type, order=None, subdivlvl=None, time_order=-1,
         levelset_domain=None, cut_quadrature=None, **kwargs):
    """
    Differential symbol for cut integration.

    Parameters
    ----------
    levelset : ngsolve.CoefficientFunction (or a tuple of GridFunctions)
        The level set fct. describing the geometry. A piecewise
        linear (P1) GridFunction is treated with the standard rules
        (e.g. in the isoparametric approach), other level set
        functions (higher order GridFunctions, CoefficientFunctions)
        with the Algoim-based quadrature, see cut_quadrature.
    domain_type : {POS, IF, NEG, mlset.DomainTypeArray}
        The domain type of interest.
    order : int
        Modify the order of the integration rule used.
    subdivlvl : int
        Number of additional subdivision used on cut elements to
        generate the cut quadrature rule. Note: subdivlvl >0 only
        makes sense if you don't provide a P1 level set function
        and no isoparametric mapping is used. With the Algoim-based
        quadrature (see cut_quadrature), subdivlvl is the number of
        uniform subdivisions of a cut element before Algoim is
        applied (helps on meshes that are coarse compared to the
        curvature of the interface).
    definedon : Region
        Domain description on where the integrator is defined.
        When vb=BND, pass mesh.Boundaries("name") to restrict to a
        specific boundary label.
    vb : {VOL, BND, BBND}
        Integration on mesh volume or its (B)boundary. Default: VOL.
        Use vb=BND to integrate over the portion of the mesh boundary
        where the level set satisfies the given domain_type condition.
        This enables imposing different BCs on parts of the same boundary
        label separated by the level set interface (Nitsche approach).
        Example::

            # Integrate over the NEG part of the bottom boundary
            ds_neg = dCut(lset_p1, NEG, vb=BND,
                          definedon=mesh.Boundaries("bottom"))
            a += -grad(u).Trace()*n*v*ds_neg - u*grad(v).Trace()*n*ds_neg
            a += (lam/h) * u*v * ds_neg

        (if combined with skeleton=True, VOL refers to interior facets
                                         BND refers to boundary facets)
    element_boundary : bool
        Integration on each element boundary. Default: False
    element_vb : {VOL, BND, BBND}
        Integration on each element or its (B)boundary. Default: VOL
        (is overwritten by element_boundary if element_boundary 
        is True)
    skeleton : bool
        Integration over element-interface. Default: False.
    deformation : ngsolve.GridFunction
        Mesh deformation that is applied. Default: None.
    definedonelements : ngsolve.BitArray
        Allows integration only on elements or facets (if skeleton=True)
        that are marked True. Default: None.
        For vb=BND, a BitArray of cut boundary elements can be obtained via
        CutInfo(mesh, lset).GetElementsOfType(HASNEG, BND).
    time_order : int
        Order in time that is used in the space-time integration.
        Default: time_order=-1 means that no space-time rule will be
        applied. This is only relevant for space-time discretizations.
    tref : float
        turns a spatial integral resulting in spatial integration rules
        into a space-time quadrature rule with fixed reference time tref
    cut_quadrature : {"standard", "algoim", "auto"} or CUT_QUADRATURE
        Quadrature method on cut elements for this integral. Default:
        None, i.e. the global setting ngsxfemglobals.cut_quadrature
        (default: "auto") is used. "standard" requires a piecewise
        linear level set GridFunction (e.g. isoparametric approach),
        with "algoim" the quadrature of the Algoim library (R. I. Saye,
        https://algoim.github.io/) is applied w.r.t. the (higher order)
        level set function itself, e.g. for a level set GridFunction
        of order k: dCut(lset_ho, NEG, order=2*k). "auto" chooses
        "standard" for piecewise linear level set GridFunctions and
        "algoim" otherwise. See CUT_QUADRATURE for details. Note that
        element markers (CutInfo) should be computed with the same
        quadrature method.
    levelset_domain : dict
        description of integration domain through a dictionary 
        (deprecated).

    Returns
    -------
        CutDifferentialSymbol(VOL)
    """
    if levelset_domain is not None and type(levelset_domain) == dict:
        lsetdom = levelset_domain
    else:
        lsetdom = {"levelset": levelset, "domain_type": domain_type}
    if order is not None and "order" not in lsetdom.keys():
        lsetdom["order"] = order
    if subdivlvl is not None and "subdivlvl" not in lsetdom.keys():
        lsetdom["subdivlvl"] = subdivlvl
    if time_order > -1 and "time_order" not in lsetdom.keys():
        lsetdom["time_order"] = time_order
    if "tref" in kwargs:
        lsetdom["tref"] = kwargs["tref"]
        del kwargs["tref"]
    if cut_quadrature is not None and "cut_quadrature" not in lsetdom.keys():
        lsetdom["cut_quadrature"] = cut_quadrature

    return _dCut_raw(lsetdom, **kwargs)


def dxtref(mesh, order=None, time_order=-1, **kwargs):
    """
    Differential symbol for the integration over all elements extruded by
    the reference interval [0,1] to space-time prisms.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The spatial mesh.
        The domain type of interest.
    order : int
        Modify the order of the integration rule used.
    definedon : Region
        Domain description on where the integrator is defined.
    vb : {VOL, BND, BBND}
        Integration on domains volume or boundary. Default: VOL
        (if combined with skeleton VOL means interior facets,
        BND means boundary facets)
    element_boundary : bool
        Integration on each element boundary. Default: False
    element_vb : {VOL, BND, BBND}
        Integration on each element or its (B)boundary. Default: VOL
        (is overwritten by element_boundary if element_boundary 
        is True)
    skeleton : bool
        Integration over element-interface. Default: False.
    deformation : ngsolve.GridFunction
        Mesh deformation. Default: None.
    definedonelements : ngsolve.BitArray
        Allows integration only on elements or facets (if skeleton=True)
        that are marked True. Default: None.
    time_order : int
        Order in time that is used in the space-time integration.
        Default: time_order=-1 means that no space-time rule will be
        applied. This is only relevant for space-time discretizations.

    Return
    ------
        CutDifferentialSymbol(VOL)
    """
    tFE = ScalarTimeFE(1)
    STFES = tFE*H1(mesh)
    gflset = GridFunction(STFES)  
    gflset.vec[:] = 1
    #for i in range(gflset.space.ndof):
    #    gflset.vec[i] = i+1


    lsetdom = {"levelset": gflset, "domain_type": POS}
    if order is not None:
        if type(order) != int:
            raise Exception("dxtref: order is not an integer! use keyword arguments for vb=VOL/BND.")
        lsetdom["order"] = order
    if type(time_order) != int:
        raise Exception("dxtref: time_order is not an integer! use keyword arguments for vb=VOL/BND.")
    if time_order > -1:
        lsetdom["time_order"] = time_order

    return _dCut_raw(lsetdom, **kwargs)

def dmesh(mesh=None,*args,**kwargs):
    """
    Differential symbol for the integration over all elements in the mesh.

    Parameters
    ----------
    mesh : ngsolve.Mesh
        The spatial mesh.
        The domain type of interest.
    definedon : Region
        Domain description on where the integrator is defined.
    element_boundary : bool
        Integration on each element boundary. Default: False
    element_vb : {VOL, BND, BBND}
        Integration on each element or its (B)boundary. Default: VOL
        (is overwritten by element_boundary if element_boundary 
        is True)
    skeleton : bool
        Integration over element-interface. Default: False.
    deformation : ngsolve.GridFunction
        Mesh deformation. Default: None.
    definedonelements : ngsolve.BitArray
        Allows integration only on elements or facets (if skeleton=True)
        that are marked True. Default: None.
    tref : float
        turns a spatial integral resulting in spatial integration rules
        into a space-time quadrature rule with fixed reference time tref

    Return
    ------
        CutDifferentialSymbol(VOL)
    """
    if "tref" in kwargs:
        if mesh is None:
            raise Exception("dx(..,tref..) needs mesh")
        gflset = GridFunction(H1(mesh))
        gflset.vec[:] = 1
        lsetdom = {"levelset": gflset, "domain_type": POS, "tref" : kwargs["tref"]}
        if "order" in kwargs:
            lsetdom["order"] = kwargs["order"]
            del kwargs["order"]
        del kwargs["tref"]
        return _dCut_raw(lsetdom, **kwargs)
    else:
        return dx(*args,**kwargs)

def RestrictedBilinearForm(space=None,name="blf",element_restriction=None,facet_restriction=None,trialspace=None,testspace=None,**kwargs):
    """
    Creates a restricted bilinear form, which is bilinear form with a reduced MatrixGraph
    compared to the usual BilinearForm. BitArray(s) define on which elements/facets entries will be
    created.

    Use cases:

      * ghost penalty type stabilization:
        Facet-stabilization that are introduced only act on a few facets in the mesh. By providing the
        information on the corresponding facets, these additional couplings will only be introduced
        where necessary.

      * fictitious domain methods (domain decomposition methods):
        When PDE problems are only solved on a part of a domain while a finite element space is used
        that is still defined on the whole domain, a BitArray can be used to mark the 'active' part of
        the mesh. 

    Parameters

    space: ngsolve.FESpace
      finite element space on which the bilinear form is defined. If trial space and test space are different 
      they can be specified using the trialspace and testspace arguments.

    name : string
      name of the bilinear form

    element_restriction : ngsolve.BitArray
      BitArray defining the 'active mesh' element-wise

    facet_restriction : ngsolve.BitArray
      BitArray defining the 'active facets'. This is only relevant if FESpace has DG-terms (dgjumps=True)
    
    trialspace : ngsolve.FESpace
      finite element space on which the bilinear form is defined
      (trial space).
    
    testspace : ngsolve.FESpace
      finite element space on which the bilinear form is defined
      (test space).

    kwargs : keyword arguments
      kwargs are pasre to flags and passed to bilinearform 
    """

    argument_list = [name]
    if element_restriction is not None:
        argument_list.append(element_restriction)
    if facet_restriction is not None:
        argument_list.append(facet_restriction)

    if trialspace is not None and testspace is not None:
        if trialspace.is_complex and testspace.is_complex:
            return RestrictedBilinearFormComplex(trialspace,testspace,*argument_list,**kwargs)
        elif (not trialspace.is_complex) and (not testspace.is_complex):
            return RestrictedBilinearFormDouble(trialspace,testspace,*argument_list,**kwargs)
        else:
            raise Exception("Trialspace is real and testspace is complex or vice versa. RestrictedBilinearForm not implemented for this case!")
    else: 
        if space is None:
            raise Exception("No space given for RestrictedBilinearForm!")
        if space.is_complex:
            return RestrictedBilinearFormComplex(space,*argument_list,**kwargs)
        else:
            return RestrictedBilinearFormDouble(space,*argument_list,**kwargs)

def AggEmbedding(EA, fes, deformation=None, heapsize=1000000):
    """
    Computes and returns embedding matrix for a patchwise polynomial extension 
    (realized through ghost penalties), 
    followed by averaging if some dofs are shared by multiple patches.

    Parameters

    elagg : ElementAggregation
      ElementAggregation instace defining the patches which are aggregated into a single element

    fes : ngsolve.FESpace
      The finite element space which is aggregated. 
    
    deformation : ngsolve.GridFunction [mesh.dim]
      The mesh deformation (needed for Ghost penalty assembly)

    heapsize : int
        heapsize for local computations.
    """
    u,v = fes.TnT()
    ghost_penalty = (u - u.Other()) * (v - v.Other()) * dFacetPatch(deformation=deformation)
    return ExtensionEmbedding(EA, fes, ghost_penalty, heapsize=heapsize)


# some global scope manipulations (monkey patches etc..):

# monkey patches
# print("|---------------------------------------------|")
# print("| ngsxfem applied monkey patches for          |")
# print("| GridFunction.Set, SymbolicLFI, SymbolicBFI. |")
# print("|---------------------------------------------|")
GridFunction.Set = SpaceTimeSet
FESpace.__mul__ = SpaceTimeMul
SymbolicLFI = SymbolicLFIWrapper
SymbolicBFI = SymbolicBFIWrapper

# global scope definitions:
tref = ReferenceTimeVariable()
