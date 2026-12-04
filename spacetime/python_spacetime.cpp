//#include "../ngstd/python_ngstd.hpp"
#include <regex>
#include <python_ngstd.hpp>
// #include "../utils/bitarraycf.hpp"
// #include "../xfem/cutinfo.hpp"
// #include "../xfem/xFESpace.hpp"
// #include "../xfem/sFESpace.hpp"
// #include "../xfem/symboliccutbfi.hpp"
// #include "../xfem/symboliccutlfi.hpp"
// #include "../xfem/ghostpenalty.hpp"
// #include "../lsetcurving/p1interpol.hpp"
// #include "../lsetcurving/calcgeomerrors.hpp"
// #include "../lsetcurving/lsetrefine.hpp"
// #include "../lsetcurving/projshift.hpp"
// #include "../cutint/straightcutrule.hpp"
// #include "../cutint/xintegration.hpp"
// #include "../utils/restrictedblf.hpp"
#include "../cutint/spacetimecutrule.hpp"
// #include "../lsetcurving/shiftedevaluate.hpp"
// #include "../utils/error.hpp"
#include "../spacetime/SpaceTimeFE.hpp"
#include "../spacetime/SpaceTimeHDivFE.hpp"
#include "../spacetime/SpaceTimeFESpace.hpp"
#include "../spacetime/diffopDt.hpp"
#include "../spacetime/diffopFixt.hpp"
#include "../spacetime/timecf.hpp"
#include "../spacetime/spacetime_vtk.hpp"

using namespace ngcomp;
using namespace xintegration;

void ExportNgsx_spacetime(py::module &m)
{


  typedef FESpace FES;
  typedef CoefficientFunction CF;
  typedef GridFunction GF;
  typedef BitArray BA;
  typedef SpaceTimeFESpace STFES;

  m.def("SpaceTimeFESpace", [] (
                                        shared_ptr<FES> basefes,
                                        shared_ptr<FiniteElement> fe,
                                        py::object dirichlet,
                                        int heapsize, 
                                        py::kwargs kwargs)
  {


    //Flags flags = py::extract<Flags> (bpflags)();
    auto flags = CreateFlagsFromKwArgs(kwargs);


    shared_ptr<MeshAccess> ma = basefes->GetMeshAccess();

    if (py::isinstance<py::list>(dirichlet)) {
        flags.SetFlag("dirichlet", makeCArray<double>(py::list(dirichlet)));

    }

    if (py::isinstance<py::str>(dirichlet))
    {
        Array<double> dirlist;
        Region dir(ma, BND, dirichlet.cast<string>());
        for (int i = 0; i < ma->GetNBoundaries(); i++)
            if (dir.Mask()[i])
              dirlist.Append (i+1);
        flags.SetFlag("dirichlet", dirlist);
    }

    auto tfe = dynamic_pointer_cast<ScalarFiniteElement<1>>(fe);
    //cout << tfe << endl;
    if(tfe == nullptr)
      cout << IM(1) << "Warning! tfe == nullptr" << endl;

    return CreateSpaceTimeFESpace (basefes, tfe, flags);
  },
       py::arg("spacefes"),
       py::arg("timefe"),
       py::arg("dirichlet")=py::none(),
       py::arg("heapsize") = 1000000,
       docu_string(R"raw_string(
This function creates a SpaceTimeFiniteElementSpace based on a spacial FE space and a time Finite element
Roughly, this is the tensor product between those two arguments. Further arguments specify several details.

Parameters

spacefes : ngsolve.FESpace
  This is the spacial finite element used for the space-time discretisation.
  Both scalar and vector valued spaces might be used. An example would be
  spacefes = H1(mesh, order=order) for given mesh and order.
  For a product space (V*Q) the product of the space-time spaces of the components
  is returned; the further arguments apply to every component.
  With a NumberSpace the functions of the space-time space depend on time only
  (e.g. as Lagrange multiplier for a mean value constraint at every time).
  With HDiv the functions are mapped with the Piola transformation as in space
  (operators: div, grad, dt, fix_tref).

timefe : ngsolve.FiniteElement
  This is the time finite element for the space-time discretisation. That is
  essentially a simple finite element on the unit interval. There is a class
  ScalarTimeFE to create something fitting here. For example, one could call
  timefe = ScalarTimeFE(order) to create a time finite element of order order.

dirichlet : list or string
  The boundary of the space domain which should have Dirichlet boundary values.
  Specification policy is the same as with the usual space finite element spaces.

heapsize : int
  Size of the local heap of this class. Increase this if you observe errors which look
  like a heap overflow.

dgjumps : bool  
  )raw_string")
   );

  py::class_<SpaceTimeFESpace, shared_ptr<STFES>, FESpace>
    (m, "CSpaceTimeFESpace")
  .def("SetTime", [](shared_ptr<STFES> self, double t)
  {
    self->SetTime(t);
  },
       "Set the time variable\n Also sets override time")
  .def_property_readonly("spaceFES",
                [](shared_ptr<STFES> self) { return self->GetSpaceFESpace(); },
               "get space FESpace")
  .def("SetOverrideTime", [](shared_ptr<STFES> self, bool override)
  {
    self->SetOverrideTime(override);
  },
       "Set flag to or not to override the time variable")
  .def("k_t", [](shared_ptr<STFES> self)
  {
     return self->order_time();
  },
     "Return order of the time FE")
  .def("TimeFE_nodes", [](shared_ptr<STFES> self)
  {
      Array<double> & nodesr = self->TimeFE_nodes();
      py::list nodes (nodesr.Size());
      for (int i = 0; i < nodesr.Size(); i++)
        nodes[i] = nodesr[i];
      return nodes;
   },
     "Return nodes of time FE")
  .def("IsTimeNodeActive", [](shared_ptr<STFES> self, int i)
  {
      return self->IsTimeNodeActive(i);
   },
     "Return bool whether node is active")
  ;


  py::class_<NodalTimeFE, shared_ptr<NodalTimeFE>,FiniteElement>(m, "ScalarTimeFE")
  .def(py::init([] ( int order, bool skip_first_nodes, bool only_first_nodes, bool skip_first_node, bool only_first_node) -> shared_ptr<NodalTimeFE>
  {
    if ((skip_first_nodes||skip_first_node) && (only_first_nodes||only_first_node))
      throw Exception("can't skip and keep first node at the same time.");
    return make_shared<NodalTimeFE>(order, skip_first_nodes || skip_first_node, only_first_nodes || only_first_node);
  }),
  py::arg("order") = 0,
  py::arg("skip_first_nodes") = false,
  py::arg("only_first_nodes") = false,
  py::arg("skip_first_node") = false,
  py::arg("only_first_node") = false,
  docu_string(R"raw_string(
Creates a nodal Finite element in time on the interval [0,1].
Internally, Gauss-Lobatto integration points are exploited for that.

Parameters

order : int
The polynomial order of the discretisation. That controlls the number of
points in the time interval. See Gauss-Lobatto points for further details.
Orders up to 5 are given by explicit closed formulas, beyond that an
iterative construction is applied.

skip_first_nodes : bool
This will create the time finite element without the first node at t=0.
That feature comes in handy for several CG like implementations in time.
Also see only_first_node.

only_first_nodes : bool
This will create the time finite element with only the first node at t=0.
That feature comes in handy for several CG like implementations in time.
Also see skip_first_node.
  )raw_string")
   )
  // .def("__rmul__", [](shared_ptr<NodalTimeFE> self, shared_ptr<FESpace> fes)
  // {
  //   Flags flags(fes->GetFlags());
  //   auto ret = make_shared<SpaceTimeFESpace> (fes->GetMeshAccess(), fes, self, fes->GetFlags());

  //   LocalHeap lh (1000000, "SpaceTimeFESpace::Update-heap", true);
  //   ret->Update();
  //   ret->FinalizeUpdate();
  //   return ret;
  // })
  .def("__mul__", [](shared_ptr<NodalTimeFE> self, shared_ptr<FESpace> fes)
  {
    return CreateSpaceTimeFESpace (fes, self);
  }, "Space-time space of the spatial space fes (see SpaceTimeFESpace)")
  ;

  py::class_<GCC3FE, shared_ptr<GCC3FE>,NodalTimeFE>(m, "GCC3FE")
  .def(py::init([] ( bool skip_first_nodes, bool only_first_nodes) -> shared_ptr<GCC3FE>
  {
    if ((skip_first_nodes) && (only_first_nodes))
      throw Exception("can't skip and keep first node at the same time.");
    return make_shared<GCC3FE>(skip_first_nodes, only_first_nodes);
  }),
  py::arg("skip_first_nodes") = false,
  py::arg("only_first_nodes") = false,
  docu_string(R"raw_string(
docu missing
  )raw_string")
  );
  

  py::class_<TimeVariableCoefficientFunction, shared_ptr<TimeVariableCoefficientFunction>, CoefficientFunction>(m, "TimeVariableCoefficientFunction")
          .def(py::init([] () -> shared_ptr<TimeVariableCoefficientFunction> { return make_shared<TimeVariableCoefficientFunction>(); }))
          .def("FixTime", &TimeVariableCoefficientFunction::FixTime)
          .def("UnfixTime", &TimeVariableCoefficientFunction::UnfixTime)
          .def("IsFixed", [] (shared_ptr<TimeVariableCoefficientFunction> self) -> bool {
            try {
                self->Evaluate(BaseMappedIntegrationPoint());
            } catch (...) {
                 return false;
            }
            return true;
          });

   m.def("ReferenceTimeVariable", []() -> shared_ptr<TimeVariableCoefficientFunction>
   {
     return make_shared<TimeVariableCoefficientFunction> ();
   }, docu_string(R"raw_string(
This is the time variable. Call tref = ReferenceTimeVariable() to have a symbolic variable
for the time like x,y,z for space. That can be used e.g. in lset functions for unfitted methods.
Note that one would typically use tref in [0,1] as one time slab, leading to a call like
t = told + delta_t * tref, when tref is our ReferenceTimeVariable.
ngsxfem.__init__ defines tref.
)raw_string")
);


   // DiffOpFixt

  m.def("fix_tref_proxy", [] (const shared_ptr<ProxyFunction> self, double time, py::object comp, bool use_FixAnyTime )
  {
    Array<int> comparr(0);
    if (py::extract<int> (comp).check())
    {
      int c = py::extract<int>(comp)();
      if (c != -1)
      {
        comparr.SetSize(1);
        comparr[0] = c;
      }
    }

    if (py::extract<py::list> (comp).check())
      comparr = makeCArray<int> (py::extract<py::list> (comp)());

    auto scd= dynamic_pointer_cast<CompoundDifferentialOperator>(self->Evaluator());
    if (comparr.Size()== 0 && scd)
    {
      comparr.SetSize(1);
      comparr[0] = scd->Component();
      //throw Exception("cannot work with compounddiffops, prescribe comp != -1");
    }

    shared_ptr<DifferentialOperator> diffopfixt;
    const int SpaceD = self->GetFESpace()->GetSpatialDimension();
    auto stfes = dynamic_pointer_cast<SpaceTimeFESpace> (self->GetFESpace());

    if (stfes->IsHDiv())
    {
      Switch<3> (SpaceD-1, [&] (auto SD) {
        diffopfixt = make_shared<DiffOpFixTimeHDiv<SD.value+1>> (time);
      });
    }
    else if(!use_FixAnyTime && (time == 0.0 || time == 1.0))
    {
      Switch<2> (int(time), [&] (auto TT) {
        Switch<2> (SpaceD-1, [&] (auto SD) {
          if (stfes->IsVectorH1L2())
            diffopfixt = make_shared<T_DifferentialOperator<DiffOpDtFixtVectorH1<SD.value+1, 0, TT.value>>> ();
          else
            diffopfixt = make_shared<T_DifferentialOperator<DiffOpFixt<SD.value+1, TT.value>>> ();
        });
      });
    } 
    else {
      cout << IM(4) << "Calling DiffOpFixAnyTime" << endl;
      Switch<2> (SpaceD-2, [&] (auto SD) {
        if (stfes->IsVectorH1L2())
          diffopfixt = make_shared<DiffOpFixAnyTimeVectorH1<SD.value+2>> (time);
        else
          diffopfixt = make_shared<DiffOpFixAnyTime<SD.value+2>> (time);
      });
    }


    for (int i = comparr.Size() - 1; i >= 0; --i)
    {
      diffopfixt = make_shared<CompoundDifferentialOperator> (diffopfixt, comparr[i]);
    }

    auto adddiffop = make_shared<ProxyFunction> (self->GetFESpace(), self->IsTestFunction(), self->IsComplex(), diffopfixt, nullptr, nullptr, nullptr, nullptr, nullptr);

    if (self->IsOther())
      adddiffop = adddiffop->Other(make_shared<ConstantCoefficientFunction>(0.0));

    return shared_ptr<ProxyFunction>(adddiffop);
    },
          py::arg("proxy"),
          py::arg("time"),
          py::arg("comp") = -1,
          py::arg("use_FixAnyTime") = false
          );

  m.def("fix_tref_coef", [](shared_ptr<CF> self, py::object time) -> shared_ptr<CF>
  {
    shared_ptr<ParameterCoefficientFunction<double>> t = nullptr;
    auto t1 = py::extract<shared_ptr<ParameterCoefficientFunction<double>>> (time);
    if (t1.check())
    {
      t = t1();
    }
    else
    { 
      auto t2 = py::extract<double> (time);
      if (t2.check())
        t = make_shared<ParameterCoefficientFunction<double>>(t2());
      else  
        throw Exception("time object not valid");
    }
    return shared_ptr<CF>(make_shared<FixTimeCoefficientFunction> (self, t));
  },
  docu_string(R"raw_string(
fix_t fixes the evaluated time to a fixed value.

Parameters

self: ngsolve.CoefficientFunction
  CoefficientFunction in which the time should be fixed
  
time: Parameter or double
  Value the time should become (if Parameter, the value can be adjusted later on)

)raw_string")
     );
     
   m.def("fix_tref_gf", [](shared_ptr<GF> self, double time) -> shared_ptr<CF>
   {
     shared_ptr<DifferentialOperator> diffopfixt;
     const int SpaceD = self->GetFESpace()->GetSpatialDimension();
     auto stfes = dynamic_pointer_cast<SpaceTimeFESpace> (self->GetFESpace());
     if (stfes->IsHDiv())
     {
      Switch<3> (SpaceD-1, [&] (auto SD) {
        diffopfixt = make_shared<DiffOpFixTimeHDiv<SD.value+1>> (time);
      });
     }
     else if(time == 0.0 || time == 1.0)
     {
      if (SpaceD < 2) throw Exception("Requested time not implemented yet.");
      Switch<2> (int(time), [&] (auto TT) {
        Switch<2> (SpaceD-2, [&] (auto SD) {
          if (stfes->IsVectorH1L2())
            diffopfixt = make_shared<T_DifferentialOperator<DiffOpDtFixtVectorH1<SD.value+2, 0, TT.value>>> ();
          else
            diffopfixt = make_shared<T_DifferentialOperator<DiffOpFixt<SD+2, TT.value>>> ();
        });
      });
     }
     else {
       cout << IM(4) << "Calling DiffOpFixAnyTime" << endl;
       Switch<2> (SpaceD-2, [&] (auto SD) {
          if (stfes->IsVectorH1L2())
            diffopfixt = make_shared<DiffOpFixAnyTimeVectorH1<SD.value+2>> (time);
          else
            diffopfixt = make_shared<DiffOpFixAnyTime<SD.value+2>> (time);
       });
     }
     return shared_ptr<CF>(make_shared<GridFunctionCoefficientFunction> (self, diffopfixt));
   },
   py::arg("gf"),
   py::arg("time") = 0.0,
    docu_string(R"raw_string(
fix_t fixes the time (ReferenceTimeVariable) of a given expression.
This is the variant for a gridfunction.

Parameters

self: ngsolve.GridFunction
  Gridfunction in which the time should be fixed
  
time: double
  Value the time should become
  
)raw_string")
);

   m.def("CreateTimeRestrictedGF", [](shared_ptr<GF> st_GF,double time) -> shared_ptr<GF>
   {
     shared_ptr<GF> s_GF = make_shared<S_GridFunction<double>> (GetSpaceFESpace(st_GF->GetFESpace()));
     s_GF->Update();
     RestrictGFInTime(st_GF, time, s_GF);
     return s_GF;
   },
   py::arg("gf"),
   py::arg("reference_time") = 0.0,
   "Create spatial-only Gridfunction corresponding to a fixed time.");

   m.def("RestrictGFInTime", [](shared_ptr<GF> st_GF,double time,shared_ptr<GF> s_GF)
   {
     RestrictGFInTime(st_GF, time, s_GF);
   }, 
   py::arg("spacetime_gf"),
   py::arg("reference_time") = 0.0,
   py::arg("space_gf"),
   "Extract Gridfunction corresponding to a fixed time from a space-time GridFunction.");

   m.def("ExtrapolateGFInTime", [](shared_ptr<GF> gf_from, shared_ptr<GF> gf_to,
                                   std::tuple<double,double> interval_from,
                                   std::tuple<double,double> interval_to)
   {
     ExtrapolateGFInTime(gf_from, gf_to, get<0>(interval_from), get<1>(interval_from),
                         get<0>(interval_to), get<1>(interval_to));
   },
   py::arg("gf_from"),
   py::arg("gf_to"),
   py::arg("interval_from") = std::tuple<double,double>(0.0, 1.0),
   py::arg("interval_to") = std::tuple<double,double>(1.0, 2.0),
   docu_string(R"raw_string(
Extrapolation in time from one space-time GridFunction to another one, e.g. from one time
slab to the next one.

gf_from is a polynomial in time on the time interval interval_from (the reference time tref
in (0,1) of gf_from is mapped to this interval). gf_to becomes this polynomial on the time
interval interval_to (in the same way: tref in (0,1) of gf_to is mapped to interval_to). With
the default intervals gf_to is the extension of gf_from to the next time interval of the same
length: gf_to at tref is gf_from at 1 + tref.

Parameters

gf_from : ngsolve.GridFunction
  space-time GridFunction (SpaceTimeFESpace or a product space of such spaces)

gf_to : ngsolve.GridFunction
  space-time GridFunction with the same spatial space(s) as gf_from. The time finite elements
  can differ. If the time finite element of gf_to does not contain the polynomials (in time) of
  gf_from, gf_to is the L2 projection in time of the extension. gf_to can be gf_from.

interval_from : tuple of two floats
  time interval of gf_from, default: (0, 1)

interval_to : tuple of two floats
  time interval of gf_to, default: (1, 2). The two intervals are arbitrary (the unit of time
  is arbitrary as well): (t_old, t_old + dt_old) and (t_new, t_new + dt_new) for two time
  slabs, (0, 1) and (0, 1) to change the time finite element only.
)raw_string")
   );

   m.def("ReconstructGFInTime", [](shared_ptr<GF> gf, shared_ptr<GF> gf_initial, shared_ptr<GF> gf_rec)
   {
     ReconstructGFInTime(gf, gf_initial, gf_rec);
   },
   py::arg("gf"),
   py::arg("gf_initial"),
   py::arg("gf_rec"),
   docu_string(R"raw_string(
Continuous reconstruction in time of the solution of a discontinuous Galerkin method in time.

On a time slab, gf is a polynomial of degree k in time that does not take the initial values
gf_initial (the solution at the end of the previous time slab) at the begin of the time slab.
With the jump [gf] = gf(tref=0) - gf_initial the reconstruction is

  gf_rec = gf - [gf] R(tref),

with the Radau polynomial R of degree k + 1: R(0) = 1, R(1) = 0 and R is orthogonal to the
polynomials of degree k - 1. gf_rec is a polynomial of degree k + 1 in time with
gf_rec(tref=0) = gf_initial and gf_rec(tref=1) = gf(tref=1): the reconstructions of the time
slabs are continuous in time. gf_rec - gf vanishes in the k + 1 Radau points of the time slab.
For k = 0, gf_rec is the linear interpolation in time between gf_initial and gf.

Parameters

gf : ngsolve.GridFunction
  space-time GridFunction (SpaceTimeFESpace or a product space of such spaces)

gf_initial : ngsolve.GridFunction
  GridFunction on the spatial space(s) of gf: the initial values of the time slab

gf_rec : ngsolve.GridFunction
  space-time GridFunction with the same spatial space(s) as gf and a time finite element
  of order k + 1 (at least), e.g. on ScalarTimeFE(k + 1) * V for gf on ScalarTimeFE(k) * V.
)raw_string")
   );

   m.def("SpaceTimeInterpolateToP1", [](shared_ptr<CF> st_CF, shared_ptr<CF> tref, shared_ptr<GF> st_GF)
   {
     FESpace* raw_FE = (st_GF->GetFESpace()).get();
     SpaceTimeFESpace * st_FES = dynamic_cast<SpaceTimeFESpace*>(raw_FE);
     if (!st_FES) throw Exception("not a spacetime gridfunction");
     st_FES->InterpolateToP1(st_CF,tref,st_GF);
   }, 
   py::arg("spacetime_cf"),
   py::arg("time"),
   py::arg("spacetime_gf"),
   "Interpolate nodal in time (possible high order) and nodal in space (P1).");


   py::class_<SpaceTimeVTKOutput, shared_ptr<SpaceTimeVTKOutput>>(m, "SpaceTimeVTKOutput")
    .def(py::init([] (shared_ptr<MeshAccess> ma, py::list coefs_list,
                      py::list names_list, string filename,
                      int subdivisionx, int subdivisiont, int only_element)
         -> shared_ptr<SpaceTimeVTKOutput>
         {
           Array<shared_ptr<CoefficientFunction> > coefs
             = makeCArray<shared_ptr<CoefficientFunction>> (coefs_list);
           Array<string > names
             = makeCArray<string> (names_list);
           shared_ptr<SpaceTimeVTKOutput> ret;
           if (ma->GetDimension() == 2)
             ret = make_shared<SpaceTimeVTKOutput> (ma, coefs, names, filename, subdivisionx, subdivisiont, only_element);
           else
             throw Exception("Space time VTK only for 2D(+time)");
           return ret;
         }),
         py::arg("ma"),
         py::arg("coefs")= py::list(),
         py::arg("names") = py::list(),
         py::arg("filename") = "vtkout",
         py::arg("subdivision_x") = 0,
         py::arg("subdivision_t") = 0,
         py::arg("only_element") = -1
         )
     .def("Do", [](shared_ptr<SpaceTimeVTKOutput> self, VorB vb, double t_start, double t_end)
          { 
            size_t global_heapsize = 10000000;
            LocalHeap glh(global_heapsize, "spacetime-lh", true);
            self->Do(glh, vb, nullptr, t_start, t_end);
          },
          py::arg("vb")=VOL,
          py::arg("t_start") = 0,
          py::arg("t_end") = 1,
          py::call_guard<py::gil_scoped_release>())
     .def("Do", [](shared_ptr<SpaceTimeVTKOutput> self, VorB vb, double t_start, double t_end, const BitArray * drawelems)
          { 
            size_t global_heapsize = 10000000;
            LocalHeap glh(global_heapsize, "spacetime-lh", true);
            self->Do(glh, vb, drawelems, t_start, t_end);
          },
          py::arg("vb")=VOL,
          py::arg("t_start") = 0,
          py::arg("t_end") = 1,
          py::arg("drawelems"),
          py::call_guard<py::gil_scoped_release>())
     ;

   
}
