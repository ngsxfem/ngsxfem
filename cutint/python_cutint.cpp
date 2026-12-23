#include <python_ngstd.hpp>

/// from ngsolve
#include <solve.hpp>
#include <comp.hpp>
#include <fem.hpp>

#include "../cutint/straightcutrule.hpp"
#include "../cutint/xintegration.hpp"
#include "../cutint/mlsetintegration.hpp"
#include "../cutint/cutintegral.hpp"

using namespace xintegration;

typedef CoefficientFunction CF;
typedef GridFunction GF;

namespace xintegration
{
  typedef CoefficientFunction CF;
  typedef GridFunction GF;

  shared_ptr<LevelsetIntegrationDomain> PyDict2LevelsetIntegrationDomainWithoutCutQuadrature(py::dict dictionary);

  // strings case-insensitive, as with pybind11
  inline CUT_QUADRATURE PyToCutQuadrature(py::handle obj)
  {
    if (py::isinstance<py::str>(obj))
      return CutQuadratureFromString(py::cast<string>(obj));
    return py::cast<CUT_QUADRATURE>(obj);
  }

  shared_ptr<LevelsetIntegrationDomain> PyDict2LevelsetIntegrationDomain(py::dict dictionary)
  {
    auto lsetintdom = PyDict2LevelsetIntegrationDomainWithoutCutQuadrature(dictionary);
    if (dictionary.contains("cut_quadrature") && !dictionary["cut_quadrature"].is_none())
    {
      try {
        lsetintdom->SetCutQuadrature(PyToCutQuadrature(dictionary["cut_quadrature"]));
      }
      catch (py::cast_error &) {
        throw Exception("data type for cut_quadrature not admissible (use CUT_QUADRATURE or 'standard', 'algoim', 'auto').");
      }
    }
    return lsetintdom;
  }

  shared_ptr<LevelsetIntegrationDomain> PyDict2LevelsetIntegrationDomainWithoutCutQuadrature(py::dict dictionary)
  {
    if (!dictionary.contains("levelset"))
      throw Exception("You need to provide (a) levelset(s).");

    if (!dictionary.contains("domain_type"))
      throw Exception("You need to provide (a) domain type(s).");

    optional<double> tref = nullopt;

    if (dictionary.contains("tref"))
      tref = py::cast<double>(dictionary["tref"]);

    py::object lset = dictionary["levelset"];
    py::object dt_in = dictionary["domain_type"];

    int subdivlvl = 0;
    if (dictionary.contains("subdivlvl"))
    {
      auto subdivlvl_ = py::extract<int>(dictionary["subdivlvl"]);
      if (!subdivlvl_.check())
        throw Exception("data type for subdivlvl not admissible.");
      subdivlvl = subdivlvl_();
    }

    int order = -1;
    if (dictionary.contains("order"))
    {
      auto order_ = py::extract<int>(dictionary["order"]);
      if (!order_.check())
        throw Exception("data type for order not admissible.");
      order = order_();
    }

    int time_order = -1;
    if (dictionary.contains("time_order"))
    {
      auto time_order_ = py::extract<int>(dictionary["time_order"]);
      if (!time_order_.check())
        throw Exception("data type for time_order not admissible.");
      time_order= time_order_();
    }

    SWAP_DIMENSIONS_POLICY quad_dir_policy = FIND_OPTIMAL;
    if (dictionary.contains("quad_dir_policy"))
    {
      auto quad_dir_policy_ = py::extract<SWAP_DIMENSIONS_POLICY>(dictionary["quad_dir_policy"]);
      if (!quad_dir_policy_.check())
        throw Exception("data type for quad_dir_policy not admissible.");
      quad_dir_policy = quad_dir_policy_();
    }

    if (py::extract<DOMAIN_TYPE> (dt_in).check())
    {
      py::extract<shared_ptr<CF>> pycf(lset);
      py::extract<DOMAIN_TYPE> dt(dt_in);
      if (!dt.check())
        throw Exception("dt is not a domain type");
      shared_ptr<GridFunction> gf_lset = nullptr;
      shared_ptr<CoefficientFunction> cf_lset = nullptr;
      tie(cf_lset,gf_lset) = CF2GFForStraightCutRule(pycf(),subdivlvl);
      return make_shared<LevelsetIntegrationDomain>(cf_lset,gf_lset,DOMAIN_TYPE(dt()),order,time_order,subdivlvl,quad_dir_policy,tref);
    }
    else
    {
      if (subdivlvl > 0)
        throw Exception("multi level sets don't work with subdivlvl > 0");

      py::extract<py::tuple> lset_tuple_(lset);
      if (!lset_tuple_.check())
        throw Exception("lset is neither a level set nor a tuple ... need new candidates..");
      py::tuple lset_tuple(lset_tuple_());
      for (int i = 0; i < py::len(lset_tuple); i++)
        if (!(py::extract<shared_ptr<GridFunction>>(lset_tuple[i]).check()))
          throw Exception("lsets need to be GridFunctions!");

      Array<shared_ptr<GridFunction>> gf_lsets;
      gf_lsets = makeCArray<shared_ptr<GridFunction>> (lset_tuple);


      if (py::isinstance<py::tuple>(dt_in))
      {
        Array<DOMAIN_TYPE> dts_ = makeCArray<DOMAIN_TYPE> (py::extract<py::tuple>(dt_in)());
        Array<Array<DOMAIN_TYPE>> dts(1);
        dts[0] = dts_;
        return make_shared<LevelsetIntegrationDomain>(gf_lsets,dts,order,time_order,subdivlvl,quad_dir_policy,tref);
      }

      py::list dts_list;
      if (py::hasattr(dt_in, "as_list") && py::isinstance<py::list>(dt_in.attr("as_list")))
        dts_list = py::borrow<py::list>(dt_in.attr("as_list"));
      else if (py::isinstance<py::list>(dt_in))
        dts_list = py::borrow<py::list>(dt_in);
      else
        throw Exception("domain_type is neither a tuple nor a list nor a DomainTypeArray.");

      Array<Array<DOMAIN_TYPE>> dtas(py::len(dts_list));
      int common_length = -1; //not a list
      for (int i = 0; i < py::len(dts_list); i++)
      {
        auto dta(dts_list[i]);

        // Check for valid input
        if (!py::isinstance<py::tuple>(dta))
        {
          throw Exception("domain_type arrays are incompatible. Maybe you used a list instead of a tuple?");
        }
        else
        {
          if ((i>0) && (common_length != py::len(dta)))
            throw Exception("domain_type arrays have different length");
          else
            common_length = py::len(dta);
        }

        // Input valid. Pass input on
        dtas[i] = makeCArray<DOMAIN_TYPE> (dta);
      }

      return make_shared<LevelsetIntegrationDomain>(gf_lsets,dtas,order,time_order,subdivlvl,quad_dir_policy,tref);
    }
  }
} // end of namespace

void ExportNgsx_cutint(py::module_ &m)
{
    m.def("IntegrateX",
        [](py::dict lsetdom,
           shared_ptr<MeshAccess> ma,
           shared_ptr<CF> cf,
           py::object gfdeformation,
           py::object ip_container,
           bool element_wise,
           int heapsize)
        {
          static Timer timer("IntegrateX");
          RegionTimer reg (timer);
          shared_ptr<py::list> ip_cont = nullptr;
          py::extract<py::object> ip_cont_(ip_container);
          if (!ip_cont_().is_none())
          {
            py::extract<py::list> ip_cont_as_list(ip_container);
            if (ip_cont_as_list.check())
              ip_cont = make_shared<py::list>(ip_cont_as_list());
          }
          shared_ptr<GridFunction> deformation = nullptr;
          py::extract<py::object> deformation_(gfdeformation);
          if (!deformation_().is_none())
          {
            py::extract<shared_ptr<GridFunction>> deformation_as_gf(gfdeformation);
            if (deformation_as_gf.check())
              deformation = deformation_as_gf();
          }

          shared_ptr<LevelsetIntegrationDomain> lsetintdom = PyDict2LevelsetIntegrationDomain(lsetdom);
          bool space_time = lsetintdom->GetTimeIntegrationOrder() >= 0;
          LocalHeap lh(heapsize, "lh-IntegrateX");


          // int DIM = ma->GetDimension();

          int cfdim = cf->Dimension();
          if(element_wise && cfdim != 1)
            throw Exception("element_wise only implemented for 1 dimensional coefficientfunctions");

          MyMutex mutex_ip_cont;
          //MyLock lock_ip_cont(mutex_ip_cont);
					
          Vector<> element_sum(element_wise ? ma->GetNE(VOL) : 0);
          element_sum = 0.0;
					double sum = 0.0;
					if(globxvar.SIMD_EVAL && ip_cont==nullptr) {
            try {
						  ma->IterateElements
              (VOL, lh, [&] (Ngs_Element el, LocalHeap & lh)
              {
                HeapReset hr(lh);
						  	auto & trafo1 = ma->GetTrafo (el, lh);
         		  	auto & trafo = trafo1.AddDeformation(deformation.get(), lh);

                const IntegrationRule *ns_ir;
						  	Array<double> ns_wei_arr;
						  	tie(ns_ir, ns_wei_arr) = CreateCutIntegrationRule(*lsetintdom, trafo, lh);

						  	if (ns_ir == nullptr)
						  		return;        

						  	SIMD_IntegrationRule simd_ir(*ns_ir, lh);
						  	FlatArray<SIMD<double>> simd_wei_arr = CreateSIMD_FlatArray(ns_wei_arr, lh);
  
						  	SIMD_BaseMappedIntegrationRule &simd_mir = trafo(simd_ir, lh);
						  	FlatMatrix<SIMD<double>> val(1, simd_mir.Size(), lh);
  
						  	cf -> Evaluate(simd_mir, val);
  
						  	SIMD<double> lsum = 0.0;
						  	for (int i = 0; i < simd_mir.Size(); i++)
						  		lsum += simd_mir[i].GetMeasure()*simd_wei_arr[i]*val(0,i);

                AtomicAdd(sum,HSum(lsum));
                if (element_wise)
                  element_sum(el.Nr()) = HSum(lsum); // problem ?

						  });
						  py::object result;
              if (element_wise)
                result = py::cast(element_sum);
              else
  						  result = py::cast(ma->GetCommunicator().AllReduce(sum, NG_MPI_SUM));
	
  					  return result;
            } catch (ExceptionNOSIMD e) {
              cout << IM(6) << e.What() << endl
                   << "switching to non-SIMD evaluation" << endl;
            }

					}

					if(globxvar.SIMD_EVAL && ip_cont!=nullptr) 
            cout << IM(6) << "Switching to non-SIMD evaluation due to IntegrationPointContainer" << endl;
          
					ma->IterateElements
            (VOL, lh, [&] (Ngs_Element el, LocalHeap & lh)
             {
               HeapReset hr(lh);
               auto & trafo1 = ma->GetTrafo (el, lh);
               auto & trafo = trafo1.AddDeformation(deformation.get(), lh);

               const IntegrationRule * ir;
               Array<double> wei_arr;
               tie (ir, wei_arr) = CreateCutIntegrationRule(*lsetintdom,trafo,lh);

               if (ir != nullptr)
               {
                 BaseMappedIntegrationRule & mir = trafo(*ir, lh);
                 FlatMatrix<> val(mir.Size(), 1, lh);

                 cf -> Evaluate (mir, val);

                 double lsum = 0.0;
                 for (int i = 0; i < mir.Size(); i++)
                     lsum += mir[i].GetMeasure()*wei_arr[i]*val(i,0);

                 if (ip_cont != nullptr)
                   for (int i = 0; i < mir.Size(); i++)
                   {
                     MyLock lock_ip_cont(mutex_ip_cont);
                     if (space_time)
                         ip_cont->append(tuple ( MeshPoint{mir[i].IP()(0), mir[i].IP()(1), mir[i].IP()(2),
                                                ma.get(), VOL, static_cast<int>(el.Nr())}, (*ir)[i].Weight()));
                     else
                        ip_cont->append(MeshPoint{mir[i].IP()(0), mir[i].IP()(1), mir[i].IP()(2),
                                               ma.get(), VOL, static_cast<int>(el.Nr())});
                   }
                 if (element_wise)
                   element_sum(el.Nr()) = lsum;
                 
                 AtomicAdd(sum,lsum);
               }
             });

					py::object result;
          if (element_wise) {
            result = py::cast(element_sum);
          } else {
            result = py::cast(ma->GetCommunicator().AllReduce(sum, NG_MPI_SUM));
          }
          return result;
        },
        py::arg("levelset_domain"),
        py::arg("mesh"),
        py::arg("cf")=shared_ptr<CF>(make_shared<ConstantCoefficientFunction>(0.0)),
        py::arg("deformation")=py::none(),
        py::arg("ip_container")=py::none(),
        py::arg("element_wise")=false,
        py::arg("heapsize")=1000000,
        docu_string(R"raw_string(
Integrate on a level set domains. For a piecewise (multi-)linear level set GridFunction the standard
rules are used: the accuracy of the integration is 'order' w.r.t. this (multi-)linear level set
function, i.e. in general only second order w.r.t. a smooth geometry, unless the isoparametric
approach is used (cf. lsetcurving functionality). For all other level set functions (higher order
GridFunctions, general CoefficientFunctions) the Algoim-based quadrature w.r.t. the level set
function itself is used by default, see "cut_quadrature" and CUT_QUADRATURE.

Parameters

levelset_domain : dictionary which provides levelsets, domain_types and integration specifica:
  important keys are "levelset", "domain_type", "order", the remainder are additional:

    "levelset" : ngsolve.CoefficientFunction or a list thereof
      CoefficientFunction that describes the geometry. A GridFunction of an FESpace with scalar
      continuous piecewise (multi-) linear basis functions is treated with the standard rules,
      other level set functions with the Algoim-based quadrature (see "cut_quadrature").


    "order" : int
      integration order.

    "domain_type" : {NEG,POS,IF} (ENUM) or a list (of lists) thereof
      Integration on the domain where either:
      * the level set function is negative (NEG)
      * the level set function is positive (POS)
      * the level set function is zero     (IF )

    "subdivlvl" : int
      On simplex meshes a subtriangulation is created on which the level set function lset is
      interpolated piecewise linearly. Based on this approximation, the integration rule is
      constructed. Note: this argument only works on simplices without space-time and without 
      multiple levelsets.
      With the Algoim-based quadrature (see "cut_quadrature"), subdivlvl is the number of
      uniform subdivisions of a cut element before Algoim is applied (all element types).

    "time_order" : int
      integration order in time for space-time integration

    "quad_dir_policy" : int
      policy for the selection of the order of integration directions

    "cut_quadrature" : CUT_QUADRATURE or {"standard", "algoim", "auto"}
      quadrature method on cut elements (default: ngsxfemglobals.cut_quadrature)

mesh : 
  Mesh to integrate on (on some part) 

cf : ngsolve.CoefficientFunction
  the integrand

deformation : gridfunction (or None)
  deformation of the mesh

ip_container : list (or None)
  a list to store integration points (for debugging or visualization purposes)

element_wise : bool
  result will return the integral w.r.t. each element individually.

heapsize : int
  heapsize for local computations.
)raw_string"));

    m.def("IntegrationPointExtrema",
        [](py::dict lsetdom,
           shared_ptr<MeshAccess> ma,
           shared_ptr<CF> cf,
           int heapsize)
        {
          static Timer timer("IntegrationPointExtrema"); RegionTimer reg (timer);

          shared_ptr<LevelsetIntegrationDomain> lsetintdom = PyDict2LevelsetIntegrationDomain(lsetdom);
          // bool space_time = lsetintdom->GetTimeIntegrationOrder() >= 0;
          LocalHeap lh(heapsize, "lh-IntegrationPointExtrema");

          double min = 1e99;
          double max = -1e99;

          // int DIM = ma->GetDimension();
          // int cfdim = cf->Dimension();

          ma->IterateElements
            (VOL, lh, [&] (Ngs_Element el, LocalHeap & lh)
             {
               auto & trafo = ma->GetTrafo (el, lh);

               const IntegrationRule * ir;
               Array<double> wei_arr;
               tie (ir, wei_arr) = CreateCutIntegrationRule(*lsetintdom,trafo,lh);

               if (ir != nullptr)
               {
                 BaseMappedIntegrationRule & mir = trafo(*ir, lh);
                 FlatMatrix<> val(mir.Size(), 1, lh);

                 cf -> Evaluate (mir, val);

                 double lmin = 1e99;
                 double lmax = -1e99;
                 for (int i = 0; i < mir.Size(); i++)
                 {
                     if (val(i,0) > lmax) 
                       lmax = val(i,0);
                     if (val(i,0) < lmin) 
                       lmin = val(i,0);
                 }

                 AtomicMax(max,lmax);
                 AtomicMin(min,lmin);
               }
             });
          py::list minmax;
          minmax.append(min);
          minmax.append(max);
          return py::tuple(minmax);
        },
        py::arg("levelset_domain"),
        py::arg("mesh"),
        py::arg("cf")=shared_ptr<CF>(make_shared<ConstantCoefficientFunction>(0.0)),
        py::arg("heapsize")=1000000,
        docu_string(R"raw_string(
Determine minimum and maximum on integration points on a level set domain. The sampling uses the same
integration rule as in Integrate (see there and "cut_quadrature" for the quadrature on cut elements).

Parameters

levelset_domain : dictionary which provides levelsets, domain_types and integration specifica:
  important keys are "levelset", "domain_type", "order", the remainder are additional:

    "levelset" : ngsolve.CoefficientFunction or a list thereof
      CoefficientFunction that describes the geometry. A GridFunction of an FESpace with scalar
      continuous piecewise (multi-) linear basis functions is treated with the standard rules,
      other level set functions with the Algoim-based quadrature (see "cut_quadrature").


    "order" : int
      integration order.

    "domain_type" : {NEG,POS,IF} (ENUM) or a list (of lists) thereof
      Integration on the domain where either:
      * the level set function is negative (NEG)
      * the level set function is positive (POS)
      * the level set function is zero     (IF )

    "subdivlvl" : int
      On simplex meshes a subtriangulation is created on which the level set function lset is
      interpolated piecewise linearly. Based on this approximation, the integration rule is
      constructed. Note: this argument only works on simplices without space-time and without 
      multiple levelsets.
      With the Algoim-based quadrature (see "cut_quadrature"), subdivlvl is the number of
      uniform subdivisions of a cut element before Algoim is applied (all element types).

    "time_order" : int
      integration order in time for space-time integration

    "quad_dir_policy" : int
      policy for the selection of the order of integration directions

    "cut_quadrature" : CUT_QUADRATURE or {"standard", "algoim", "auto"}
      quadrature method on cut elements (default: ngsxfemglobals.cut_quadrature)

mesh : 
  Mesh to integrate on (on some part) 

cf : ngsolve.CoefficientFunction
  the integrand

heapsize : int
  heapsize for local computations.
)raw_string"));


  py::class_<CutDifferentialSymbol,DifferentialSymbol>(m, "CutDifferentialSymbol",
docu_string(R"raw_string(
CutDifferentialSymbol that allows to formulate linear, bilinear forms and integrals on
level set domains in an intuitive form:

Example use case:

  dCut = CutDifferentialSymbol(VOL)
  dx = dCut(lset,NEG)
  a = BilinearForm(...)
  a += u * v * dx

Note that the most important options are set in the second line when the basic
CutDifferentialSymbol is further specified.
)raw_string")  
  )
    .def(py::init<>(), docu_string(R"raw_string(
Constructor of CutDifferentialSymbol.

  Argument: none
)raw_string"))
    .def(py::init<VorB>(), docu_string(R"raw_string(
Constructor of CutDifferentialSymbol.

  Argument: VOL_or_BND (boundary or volume form?).
)raw_string"))
    .def("__call__", [](CutDifferentialSymbol & self,
                        py::dict lsetdom,
                        optional<variant<Region,string>> definedon,
                        VorB vb, 
                        bool element_boundary,
                        VorB element_vb, bool skeleton,
                        shared_ptr<GridFunction> deformation,
                        shared_ptr<BitArray> definedonelements)
         {
           if (element_boundary) element_vb = BND;
           auto dx = CutDifferentialSymbol(PyDict2LevelsetIntegrationDomain(lsetdom), 
                                           vb, element_vb, skeleton);
           if (definedon)
             {
               if (auto definedon_region = get_if<Region>(&*definedon); definedon_region)
                 {
                   dx.definedon = definedon_region->Mask();
                   dx.vb = VorB(*definedon_region);
                 }
               if (auto definedon_string = get_if<string>(&*definedon); definedon_string)
                 dx.definedon = *definedon_string;
             }
           dx.deformation = deformation;
           dx.definedonelements = definedonelements;
           return dx;
         },
         py::arg("levelset_domain"),
         py::arg("definedon")=nullptr,
         py::arg("vb")=VOL,
         py::arg("element_boundary")=false,
         py::arg("element_vb")=VOL,
         py::arg("skeleton")=false,
         py::arg("deformation")=nullptr,
         py::arg("definedonelements")=nullptr,
docu_string(R"raw_string(
The call of a CutDifferentialSymbol allows to specify what is needed to specify the 
integration domain. It returns a new CutDifferentialSymbol.

Parameters:

* levelset_domain (dict) : specifies the level set domain.
* definedon (Region or Array) : specifies on which part of the mesh (in terms of regions)
  the current form shall be defined.
* vb (VOL/BND/BBND/BBBND) : Where does the integral take place from point of view 
  of the mesh.
* element_boundary (bool) : Does the integral take place on the boundary of an element?
* element_vb (VOL/BND/BBND/BBBND) : Where does the integral take place from point of view
  of an element.
* skeleton (bool) : is it an integral on facets (the skeleton)?
* deformation (GridFunction) : which mesh deformation shall be applied (default : None)
* definedonelements (BitArray) : Set of elements or facets where the integral shall be
  defined.
)raw_string"))
    .def("__rmul__", [](CutDifferentialSymbol & self, double x)
    {
      return CutDifferentialSymbol(self, x );
    })

    .def("order", [](CutDifferentialSymbol & self, int order)
    {
      auto _cds = CutDifferentialSymbol(self);
      _cds.lsetintdom->SetIntegrationOrder(order);
      return _cds;
    },
    py::arg("order"))
    .def_prop_rw("vb",
                  [](CutDifferentialSymbol & self) { return self.vb; },
                  [](CutDifferentialSymbol & self, VorB vb) { self.vb = vb; return self.vb;},
                  "Volume of boundary?")
    ;
    
  py::class_<FacetPatchDifferentialSymbol,DifferentialSymbol>(m, "FacetPatchDifferentialSymbol",
docu_string(R"raw_string(
FacetPatchDifferentialSymbol that allows to formulate integrals on facet patches.
Example use case:

  dFacetPatch = FacetPatchDifferentialSymbol(VOL)
  dw = dFacetPatch(definedonelements = ...)
  a = BilinearForm(...)
  a += (u-u.Other()) * (v-v.Other()) * dw

)raw_string")  
  )
    .def(py::init<VorB>(), docu_string(R"raw_string(
Constructor of FacetPatchDifferentialSymbol.

  Argument: VOL_or_BND (boundary or volume form?).
)raw_string"))
    .def("__call__", [](FacetPatchDifferentialSymbol & self,
                        optional<variant<Region,string>> definedon,
                        bool element_boundary,
                        VorB element_vb, bool skeleton,
                        shared_ptr<GridFunction> deformation,
                        shared_ptr<BitArray> definedonelements,
                        int time_order, 
                        optional<double> tref,
                        optional<double> downscale,
                        int bonus_intorder)
         {
           if (element_boundary) element_vb = BND;
           auto dx = FacetPatchDifferentialSymbol(self.vb, element_vb, skeleton, time_order, tref, downscale, bonus_intorder);
           if (definedon)
             {
               if (auto definedon_region = get_if<Region>(&*definedon); definedon_region)
                 {
                   dx.definedon = definedon_region->Mask();
                   dx.vb = VorB(*definedon_region);
                 }
               if (auto definedon_string = get_if<string>(&*definedon); definedon_string)
                 dx.definedon = *definedon_string;
             }
           dx.deformation = deformation;
           dx.definedonelements = definedonelements;
           return dx;
         },
         py::arg("definedon")=nullptr,
         py::arg("element_boundary")=false,
         py::arg("element_vb")=VOL,
         py::arg("skeleton")=false,
         py::arg("deformation")=nullptr,
         py::arg("definedonelements")=nullptr,
         py::arg("time_order")=-1,
         py::arg("tref")=py::none(),
         py::arg("downscale")=py::none(),
         py::arg("bonus_intorder")=0,
docu_string(R"raw_string(
The call of a FacetPatchDifferentialSymbol allows to specify what is needed to specify the 
integration domain of an integral that runs over the volume patch of each facet. 
It returns a new CutDifferentialSymbol.

Parameters:

* definedon (Region or Array) : specifies on which part of the mesh (in terms of regions)
  the current form shall be defined.
* element_boundary (bool) : Does the integral take place on the boundary of an element?
* element_vb (VOL/BND/BBND/BBBND) : Where does the integral take place from point of view
  of an element.
* skeleton (bool) : is it an integral on facets (the skeleton)?
* deformation (GridFunction) : which mesh deformation shall be applied (default : None)
* definedonelements (BitArray) : Set of elements or facets where the integral shall be
  defined.
* time_order (int) : integration order in time (for space-time) (default : -1).
* tref (float) : turn space integral into space-time integral with fixed time tref.
* downscale (float) : downscale patch integration rule around facet.
* bonus_intorder (int) : bonus integration order (default : 0).
)raw_string"         
         ))
    .def("__rmul__", [](FacetPatchDifferentialSymbol & self, double x)
    {
      return FacetPatchDifferentialSymbol(self, x );
    })
    ;



  
}
