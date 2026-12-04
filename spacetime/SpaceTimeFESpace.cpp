
/*********************************************************************/
/* File:   SpaceTimeFESpace.cpp                                      */
/* Author: Janosch Preuss & Christoph Lehrenfeld                     */
/* Date:   2017                                                      */
/*********************************************************************/

#include "SpaceTimeFE.hpp"
#include "SpaceTimeHDivFE.hpp"
#include <nginterface.h>
#include "SpaceTimeFESpace.hpp"

#include "../utils/p1interpol.hpp"
#include "../utils/ngsxstd.hpp"

#include "timecf.hpp"
#include "diffopDt.hpp"
#include "diffopFixt.hpp"

/*
#include <diffop_impl.hpp>
#ifdef WIN32
      template ngcomp::T_DifferentialOperator<ngcomp::DiffOpId<2> >;
#endif
*/

namespace ngcomp
{

SpaceTimeFESpace :: SpaceTimeFESpace (shared_ptr<MeshAccess> ama, shared_ptr<FESpace> aVh, shared_ptr<ScalarFiniteElement<1>> atfe, const Flags & flags)
  : FESpace (ama, flags), Vh(aVh), tfe(atfe)
  {
    *testout << "AMA DIM: " << ama->GetDimension() << endl;
    *testout << "Constructor of SpaceTimeFESpace" << endl;
    *testout <<"Flags = " << flags << endl;

    dimension = Vh->GetDimension ();

    int order_s = Vh->GetOrder();
    int order_t = atfe->Order();
    bool linear_time = order_t == 1;

    *testout <<"Hello from SpaceTimeFESpace.cpp" << endl;
    *testout <<"Order Space: " << order_s << endl;
    *testout <<"Order Time: " << order_t << endl;

    auto vh1space = dynamic_pointer_cast<VectorH1FESpace>(Vh);
    auto vl2space = dynamic_pointer_cast<VectorL2FESpace>(Vh);

    vectorh1l2 = false;
    if (vh1space || vl2space)
      vectorh1l2 = true;

    hdiv = dynamic_pointer_cast<HDivHighOrderFESpace>(Vh) != nullptr;

    // needed to draw solution function
    if (hdiv)
    {
      // the differential operators of HDiv apply the Piola transformation to the shape
      // functions of the element, also to those of a space-time element
      Switch<3> (ma->GetDimension()-1, [&] (auto SDIM) {
          constexpr int SDIM1 = SDIM+1;
          evaluator[VOL] = make_shared<T_DifferentialOperator<DiffOpIdHDiv<SDIM1>>>();
          flux_evaluator[VOL] = make_shared<T_DifferentialOperator<DiffOpDivHDiv<SDIM1>>>();
          evaluator[BND] = make_shared<T_DifferentialOperator<DiffOpIdVecHDivBoundary<SDIM1>>>();
          additional_evaluators.Set ("grad", make_shared<T_DifferentialOperator<DiffOpGradientHDiv<SDIM1>>>());
          additional_evaluators.Set ("dt", make_shared<T_DifferentialOperator<DiffOpDtHDiv<SDIM1>>>());
          additional_evaluators.Set ("fix_tref_bottom", make_shared<DiffOpFixTimeHDiv<SDIM1>>(0.0));
          additional_evaluators.Set ("fix_tref_top", make_shared<DiffOpFixTimeHDiv<SDIM1>>(1.0));
      });
    }
    else if (vectorh1l2)
    {
      Switch<3> (ma->GetDimension()-1, [&] (auto SDIM) {
          constexpr int SDIM1 = SDIM+1;
          evaluator[VOL] = make_shared<T_DifferentialOperator<DiffOpDtVectorH1<SDIM1,0,VOL>>>();
          flux_evaluator[VOL] = make_shared<T_DifferentialOperator<DiffOpDtGradVectorH1<SDIM1,0,VOL>>>();
          evaluator[BND] = make_shared<T_DifferentialOperator<DiffOpDtVectorH1<SDIM1,0,BND>>>(); 
      });
    }
    else
    {
      Switch<3> (ma->GetDimension()-1, [&] (auto SDIM) {
          constexpr int SDIM1 = SDIM+1;
          evaluator[VOL] = make_shared<T_DifferentialOperator<DiffOpId<SDIM1>>>();
          flux_evaluator[VOL] = make_shared<T_DifferentialOperator<DiffOpGradient<SDIM1>>>();
          evaluator[BND] = make_shared<T_DifferentialOperator<DiffOpIdBoundary<SDIM1>>>();
      });
    }
    //if (ma->GetDimension() < 2)
    //    throw Exception ("Unsupported spatial dimension in SpaceTimeFESpace :: SpaceTimeFESpace");

     integrator[VOL] = GetIntegrators().CreateBFI("mass", ma->GetDimension(),
                                                 make_shared<ConstantCoefficientFunction>(1));

    if (dimension > 1)
    {
      evaluator[VOL] = make_shared<BlockDifferentialOperator> (evaluator[VOL], dimension);
      flux_evaluator[VOL] = make_shared<BlockDifferentialOperator> (flux_evaluator[VOL], dimension);
      evaluator[BND] = 
        make_shared<BlockDifferentialOperator> (evaluator[BND], dimension);
      Switch<2> (ma->GetDimension()-2, [&] (auto SDIM) {
        enum {SDIM2 = SDIM()+2}; // work around MSVC compile issue
        Switch<3> (dimension-1, [&] (auto DIM) {
          additional_evaluators.Set ("dt", make_shared<T_DifferentialOperator<DiffOpDtVec<SDIM2,DIM()+1,1>>>());
          additional_evaluators.Set ("ddt", make_shared<T_DifferentialOperator<DiffOpDtVec<SDIM2,DIM()+1,2>>>());
          additional_evaluators.Set ("hesse", make_shared<T_DifferentialOperator<DiffOpHesse<DIM()+1>>> ());
        });
      });
    }
    else if (!hdiv)
    {
      if (vectorh1l2)
      {
        Switch<3> (ma->GetDimension()-1, [&] (auto DIM) {
          additional_evaluators.Set ("dt", make_shared<T_DifferentialOperator<DiffOpDtVectorH1<DIM+1,1>>>());
          additional_evaluators.Set ("ddt", make_shared<T_DifferentialOperator<DiffOpDtVectorH1<DIM+1,2>>>());
          additional_evaluators.Set ("dtt", make_shared<T_DifferentialOperator<DiffOpDtVectorH1<DIM+1,2>>>());
          additional_evaluators.Set ("div", make_shared<T_DifferentialOperator<DiffOpDtDivVectorH1<DIM+1,0>>>());
          additional_evaluators.Set ("dtdiv", make_shared<T_DifferentialOperator<DiffOpDtDivVectorH1<DIM+1,1>>>());
          additional_evaluators.Set ("dttdiv", make_shared<T_DifferentialOperator<DiffOpDtDivVectorH1<DIM+1,2>>>());
          additional_evaluators.Set ("dxt", make_shared<T_DifferentialOperator<DiffOpDtGradVectorH1<DIM+1,1>>>());
          additional_evaluators.Set ("dxtt", make_shared<T_DifferentialOperator<DiffOpDtGradVectorH1<DIM+1,2>>>());
          additional_evaluators.Set ("dtx", make_shared<T_DifferentialOperator<DiffOpDtGradVectorH1<DIM+1,1>>>());
          additional_evaluators.Set ("dttx", make_shared<T_DifferentialOperator<DiffOpDtGradVectorH1<DIM+1,2>>>());
          additional_evaluators.Set ("fix_tref_bottom", make_shared<T_DifferentialOperator<DiffOpDtFixtVectorH1<DIM+1,0,0>>>());
          additional_evaluators.Set ("fix_tref_top", make_shared<T_DifferentialOperator<DiffOpDtFixtVectorH1<DIM+1,0,1>>>());
          //additional_evaluators.Set ("hesse", make_shared<T_DifferentialOperator<DiffOpHesse<DIM+1>>> ());
        });

      }
      else
      {
        Switch<3> (ma->GetDimension()-1, [&] (auto DIM) {
          additional_evaluators.Set ("dt", make_shared<T_DifferentialOperator<DiffOpDt<DIM+1,1>>>());
          additional_evaluators.Set ("ddt", make_shared<T_DifferentialOperator<DiffOpDt<DIM+1,2>>>());
          additional_evaluators.Set ("dtt", make_shared<T_DifferentialOperator<DiffOpDt<DIM+1,2>>>());
          additional_evaluators.Set ("fix_tref_bottom", make_shared<T_DifferentialOperator<DiffOpFixt<DIM+1,0>>>());
          additional_evaluators.Set ("fix_tref_top", make_shared<T_DifferentialOperator<DiffOpFixt<DIM+1,1>>>());
          additional_evaluators.Set ("hesse", make_shared<T_DifferentialOperator<DiffOpHesse<DIM+1>>> ());
        });
      }
    }
        



    time=0;
  }


  SpaceTimeFESpace :: ~SpaceTimeFESpace ()
  {
    // nothing to do
  }


  void SpaceTimeFESpace :: Update()
  {
    FESpace::Update();
    Vh->Update();
    // the free dofs of the spatial space are used in UpdateFreeDofs
    Vh->FinalizeUpdate();
    *testout << "Dofs in base: " << Vh->GetNDof() << endl;

    // number of dofs:
    ndof = (Vh->GetNDof()) * tfe->GetNDof();
    *testout << "Total number of Dofs: " << ndof << endl;

    UpdateCouplingDofArray();
  }

  void SpaceTimeFESpace :: UpdateCouplingDofArray()
  {
    // coupling types of the spatial space, for every time dof
    ctofdof.SetSize(0);
    if (!Vh->CouplingTypeArrayAvailable()) return;
    const size_t nd = Vh->GetNDof();
    ctofdof.SetSize(ndof);
    for (int i = 0; i < tfe->GetNDof(); i++)
      for (size_t j = 0; j < nd; j++)
        ctofdof[i*nd+j] = Vh->GetDofCouplingType(j);
  }

  void SpaceTimeFESpace :: UpdateFreeDofs()
  {
    // Dirichlet boundaries from the flags of this space, and the coupling types
    FESpace::UpdateFreeDofs();

    // Dirichlet dofs of the spatial space, for every time dof. This includes what is not
    // described by Dirichlet boundaries, e.g. dirichletx/y/z of VectorH1.
    const size_t nd = Vh->GetNDof();
    auto fd = Vh->GetFreeDofs();
    auto efd = Vh->GetFreeDofs(true);
    for (int i = 0; i < tfe->GetNDof(); i++)
      for (size_t j = 0; j < nd; j++)
      {
        if (fd && !fd->Test(j))
        {
          free_dofs->Clear(i*nd+j);
          if (Vh->IsDirichletDof(j))
            dirichlet_dofs.SetBit(i*nd+j);
        }
        if (efd && !efd->Test(j))
          external_free_dofs->Clear(i*nd+j);
      }
  }

  void SpaceTimeFESpace :: GetDofNrs (ElementId ei, Array<int> & dnums) const
  {

    dnums.SetSize(0);

    Array<int> Vh_dofs;
    Vh->GetDofNrs(ei,Vh_dofs);

    for( int i = 0; i < tfe->GetNDof(); i++) {
        for (auto v : Vh_dofs)
            dnums.Append (v+i*Vh->GetNDof());
     }
  }



  template <int RDIM>
  static void MakeSpaceTimeFE_ForRDIM(const SpaceTimeFESpace *self,
                                      ElementId ei, Allocator &alloc,
                                      ScalarFiniteElement<1>* t_FE,
                                      FiniteElement * &ret_FE,
                                      bool override_time, double time)
  {
    if (self->IsVectorH1L2())
    {
      auto v_FE = dynamic_cast<VectorFiniteElement*>(&self->GetSpaceFESpace()->GetFE(ei,alloc));
      const FiniteElement& fe = (*v_FE)[0];
      auto sfe = dynamic_cast<const ScalarFiniteElement<RDIM>*>(&fe);
      auto sfe2 = const_cast<ScalarFiniteElement<RDIM>*>(sfe);
      auto st_FE = new (alloc) SpaceTimeFE<RDIM>(sfe2, t_FE, override_time, time);
      ret_FE = new (alloc) VectorFiniteElement(*st_FE, RDIM);
    }
    else
    {
      FiniteElement & fe = self->GetSpaceFESpace()->GetFE(ei,alloc);
      if (auto hdiv_FE = dynamic_cast<HDivFiniteElement<RDIM>*>(&fe))
      {
        ret_FE = new (alloc) SpaceTimeHDivFE<RDIM>(*hdiv_FE, TimeFactor(*t_FE, override_time, time));
        return;
      }
      if (auto hdiv_normal_FE = dynamic_cast<HDivNormalFiniteElement<RDIM>*>(&fe))
      {
        ret_FE = new (alloc) SpaceTimeHDivNormalFE<RDIM>(*hdiv_normal_FE, TimeFactor(*t_FE, override_time, time));
        return;
      }
      auto s_FE2 = dynamic_cast<ScalarFiniteElement<RDIM>*>(&fe);
      // the elements of a NumberSpace are no ScalarFiniteElements (NumberSpace: type "number")
      if (!s_FE2 && self->GetSpaceFESpace()->type == "number")
        s_FE2 = new (alloc) ConstantFE<RDIM>(fe.ElementType(), fe.GetNDof());
      if (!s_FE2)
        throw Exception(self->GetClassName() + ": this spatial space is not supported");
      ret_FE = new (alloc) SpaceTimeFE<RDIM>(s_FE2, t_FE, override_time, time);
    }
  }

  
  FiniteElement & SpaceTimeFESpace :: GetFE (ElementId ei, Allocator & alloc) const
  {

     ScalarFiniteElement<1>* t_FE = tfe.get();
     FiniteElement * ret_FE = nullptr;

     Switch<3> (ma->GetDimension()-1, [&] (auto SDIM) {
       constexpr int SDIM1 = decltype(SDIM)::value + 1;
       if (ei.IsVolume())
         MakeSpaceTimeFE_ForRDIM<SDIM1>(this, ei, alloc, t_FE, ret_FE, override_time, time);
       else
         MakeSpaceTimeFE_ForRDIM<SDIM1-1>(this, ei, alloc, t_FE, ret_FE, override_time, time);
     });
     if (ret_FE != nullptr)
       return *ret_FE;
     throw Exception("SpaceTimeFESpace :: GetFE cannot help dimension != 1,2,3");
  }

  template<typename SCAL>
  void SpaceTimeFESpace :: RestrictGFInTime(shared_ptr<GridFunction> st_GF, double time, shared_ptr<GridFunction> s_GF)
  {
     auto st_vec = st_GF->GetVectorPtr()->FV<SCAL>();   
     auto restricted_vec = s_GF->GetVectorPtr()->FV<SCAL>();

     Array<double> & nodes = TimeFE_nodes();

     //cout << "Vhdim = " << Vh->GetDimension() << endl;
     // Using nodal property for special case
     int cnt = 0;
     for(int i= 0; i < nodes.Size(); i++) {
         if (!IsTimeNodeActive(i))
         {
           if (abs(time - nodes[i]) < globxvar.EPS_STFES_RESTRICT_GF)
           {
             restricted_vec = SCAL(0.0);
             return;
           }
           else
           {
             continue;
           }
         }
           
         if(abs(time - nodes[i]) < globxvar.EPS_STFES_RESTRICT_GF) {
             *testout <<"Node case" << endl;
             for(int j = 0; j < Vh->GetNDof();j++)
                 restricted_vec[j] = st_vec[j+cnt*Vh->GetNDof()];
             return;
         }
         cnt++;
     }
     *testout <<"General case" << endl;
     // General case
     //*testout <<"time fe:" << GetTimeFE() << endl;
     shared_ptr<NodalTimeFE> time_FE = dynamic_pointer_cast<NodalTimeFE>(tfe);

     const int dim = Vh->GetDimension();
     for(int j=0; j< Vh->GetNDof(); j++) restricted_vec[j] = 0.;

     for(int i= 0; i < nodes.Size(); i++) {
       if (IsTimeNodeActive(i))
       {
         double weight_time = time_FE->Lagrange_Pol(time,i);
         for(int j = 0; j < Vh->GetNDof();j++)
             //for(int d = 0; d < dim;d++)
                 //restricted_vec[dim*j+d] += weight_time * st_vec[dim*(j+i*Vh->GetNDof())+d];
             restricted_vec[j] += weight_time * st_vec[j+i*Vh->GetNDof()];
       }
     }
  }

  
  void SpaceTimeFESpace ::InterpolateToP1(shared_ptr<CoefficientFunction> st_CF, shared_ptr<CoefficientFunction> ctref, shared_ptr<GridFunction> st_GF)
  {
    LocalHeapMem<100000> lh("SpacetimeInterpolateToP1");
    auto node_gf = make_shared < S_GridFunction < double > >( Vh);
    node_gf->Update();
    auto gf_vec = st_GF->GetVectorPtr()->FV<double>();
    auto node_gf_vec = node_gf->GetVectorPtr()->FV<double>();
    shared_ptr<TimeVariableCoefficientFunction> coef_tref = dynamic_pointer_cast<TimeVariableCoefficientFunction>(ctref);
    if (!coef_tref)
      throw Exception("SpaceTimeFESpace ::InterpolateToP1 : tref is not a TimeVariableCoefficientFunction");
    //const double backup_tref = coef_tref->GetValue();
    Array<double> & nodes = TimeFE_nodes();
    for(int i= 0; i < nodes.Size(); i++) {
      if (IsTimeNodeActive(i))
      {
        //coef_tref->SetValue(t+nodes[i]*dt);
          coef_tref->FixTime(nodes[i]);

        InterpolateP1 iP1(st_CF, node_gf);
        iP1.Do(lh, globxvar.EPS_INTERPOLATE_TO_P1, nodes[i]);
        for(int j = 0; j < Vh->GetNDof();j++)
        {
          gf_vec(i*Vh->GetNDof()+j) = node_gf_vec(j);
        }
      }
    }        
    coef_tref->UnfixTime();
    //coef_tref->SetValue(backup_tref);
  }


  template void SpaceTimeFESpace :: RestrictGFInTime<double>(shared_ptr<GridFunction>, double, shared_ptr<GridFunction>);
  template void SpaceTimeFESpace :: RestrictGFInTime<Vec<2>>(shared_ptr<GridFunction>, double, shared_ptr<GridFunction>);
  template void SpaceTimeFESpace :: RestrictGFInTime<Vec<3>>(shared_ptr<GridFunction>, double, shared_ptr<GridFunction>);


  // a product space as created by V*Q, not a space derived from it (as VectorH1)
  static shared_ptr<CompoundFESpace> AsProductSpace (shared_ptr<FESpace> fes)
  {
    const FESpace & fesref = *fes;
    return typeid(fesref) == typeid(CompoundFESpace) ? dynamic_pointer_cast<CompoundFESpace>(fes) : nullptr;
  }

  // the product space of `components` that replaces the product space `product`
  static shared_ptr<FESpace> ReplaceComponents (const CompoundFESpace & product,
                                                const Array<shared_ptr<FESpace>> & components)
  {
    Flags flags = product.GetFlags();
    for (auto & component : components)
      if (component->UsesDGCoupling())
        flags.SetFlag ("dgjumps");
    auto ret = make_shared<CompoundFESpace> (product.GetMeshAccess(), components, flags);
    ret->Update();
    ret->FinalizeUpdate();
    return ret;
  }

  shared_ptr<FESpace> CreateSpaceTimeFESpace (shared_ptr<FESpace> fes,
                                              shared_ptr<ScalarFiniteElement<1>> tfe,
                                              optional<Flags> flags)
  {
    if (auto product = AsProductSpace(fes))
    {
      Array<shared_ptr<FESpace>> components;
      for (auto & component : product->Spaces())
        components.Append (CreateSpaceTimeFESpace (component, tfe, flags));
      return ReplaceComponents (*product, components);
    }
    auto ret = make_shared<SpaceTimeFESpace> (fes->GetMeshAccess(), fes, tfe, flags ? *flags : fes->GetFlags());
    ret->Update();
    ret->FinalizeUpdate();
    return ret;
  }

  shared_ptr<FESpace> GetSpaceFESpace (shared_ptr<FESpace> st_fes)
  {
    if (auto product = AsProductSpace(st_fes))
    {
      Array<shared_ptr<FESpace>> components;
      for (auto & component : product->Spaces())
        components.Append (GetSpaceFESpace (component));
      return ReplaceComponents (*product, components);
    }
    if (auto st_FES = dynamic_pointer_cast<SpaceTimeFESpace>(st_fes))
      return st_FES->GetSpaceFESpace();
    throw Exception("GetSpaceFESpace: " + st_fes->GetClassName() + " is not a space-time space");
  }

  void RestrictGFInTime (shared_ptr<GridFunction> st_GF, double time, shared_ptr<GridFunction> s_GF)
  {
    auto st_fes = st_GF->GetFESpace();
    if (AsProductSpace(st_fes))
    {
      for (int i : Range(st_GF->GetNComponents()))
        RestrictGFInTime (st_GF->GetComponent(i), time, s_GF->GetComponent(i));
      return;
    }
    auto st_FES = dynamic_pointer_cast<SpaceTimeFESpace>(st_fes);
    if (!st_FES)
      throw Exception("RestrictGFInTime: " + st_fes->GetClassName() + " is not a space-time space");
    switch (st_FES->GetDimension())
    {
      case 1: st_FES->RestrictGFInTime<double>(st_GF, time, s_GF); break;
      case 2: st_FES->RestrictGFInTime<Vec<2>>(st_GF, time, s_GF); break;
      case 3: st_FES->RestrictGFInTime<Vec<3>>(st_GF, time, s_GF); break;
      default: throw Exception("cannot handle GridFunction type (dimension too large?).");
    }
  }

  // L2 projection in time (on the reference interval of tfe) of n functions of the reference
  // time, polynomials of degree `order`: column i has the coefficients of function i.
  // functions(t, values) evaluates them.
  template <typename FUNC>
  static Matrix<double> ProjectInTime (const ScalarFiniteElement<1> & tfe, int n, int order,
                                       FUNC functions)
  {
    const int ndof = tfe.GetNDof();
    Matrix<double> mass(ndof, ndof), rhs(ndof, n);
    Vector<double> shape(ndof), values(n);
    mass = 0.0;
    rhs = 0.0;
    IntegrationRule ir(ET_SEGM, tfe.Order() + max(tfe.Order(), order));
    for (auto & ip : ir)
    {
      tfe.CalcShape (ip, shape);
      functions (ip(0), values);
      mass += ip.Weight() * shape * Trans(shape);
      rhs += ip.Weight() * shape * Trans(values);
    }
    CalcInverse (mass);
    return mass * rhs;
  }

  // Radau polynomial of degree `order` on (0,1): R(0) = 1, R(1) = 0, orthogonal to the
  // polynomials of degree order - 2
  static double RadauPolynomial (int order, double t)
  {
    Vector<double> legendre(order + 1);
    LegendrePolynomial::Eval (order, 2 * t - 1, legendre);
    return (order % 2 ? -0.5 : 0.5) * (legendre(order) - legendre(order - 1));
  }

  // true if gf_from and gf_to are on product spaces (with matching components)
  static bool AreOnProductSpaces (const string & caller, const GridFunction & gf_from,
                                  const GridFunction & gf_to)
  {
    auto from_fes = gf_from.GetFESpace();
    auto to_fes = gf_to.GetFESpace();
    if (!AsProductSpace(from_fes) && !AsProductSpace(to_fes))
      return false;
    if (!AsProductSpace(from_fes) || !AsProductSpace(to_fes)
        || gf_from.GetNComponents() != gf_to.GetNComponents())
      throw Exception(caller + ": the product spaces " + from_fes->GetClassName()
                      + " and " + to_fes->GetClassName() + " do not match");
    return true;
  }

  static void CheckSpatialSpaces (const string & caller, const FESpace & from_Vh, const FESpace & to_Vh)
  {
    if (from_Vh.IsComplex() || to_Vh.IsComplex())
      throw Exception(caller + ": complex spaces are not supported");
    if (from_Vh.GetNDof() != to_Vh.GetNDof() || from_Vh.GetDimension() != to_Vh.GetDimension()
        || from_Vh.GetClassName() != to_Vh.GetClassName())
      throw Exception(caller + ": the spatial spaces " + from_Vh.GetClassName() + " and "
                      + to_Vh.GetClassName() + " of the GridFunctions do not match");
  }

  // the SpaceTimeFESpaces of two space-time GridFunctions with the same spatial space
  static auto SpaceTimeSpaces (const string & caller, const GridFunction & gf_from,
                               const GridFunction & gf_to)
  {
    auto from_FES = dynamic_pointer_cast<SpaceTimeFESpace>(gf_from.GetFESpace());
    auto to_FES = dynamic_pointer_cast<SpaceTimeFESpace>(gf_to.GetFESpace());
    if (!from_FES || !to_FES)
      throw Exception(caller + ": " + (from_FES ? gf_to : gf_from).GetFESpace()->GetClassName()
                      + " is not a space-time space");
    CheckSpatialSpaces (caller, *from_FES->GetSpaceFESpace(), *to_FES->GetSpaceFESpace());
    return make_pair(from_FES, to_FES);
  }

  // gf_to = sum_i transfer(j,i) gf_from(i) for the coefficients in time of every spatial unknown
  static void TransferInTime (const GridFunction & gf_from, GridFunction & gf_to,
                              const Matrix<double> & transfer)
  {
    const size_t nto = transfer.Height(), nfrom = transfer.Width();
    auto from_vec = gf_from.GetVector().FV<double>();
    auto to_vec = gf_to.GetVector().FV<double>();
    const size_t nspace = from_vec.Size() / nfrom;
    // unknown by unknown in space: gf_from and gf_to may be the same GridFunction
    ParallelForRange (nspace, [&] (IntRange r)
    {
      Vector<double> from_coefs(nfrom), to_coefs(nto);
      for (size_t j : r)
      {
        for (size_t i : Range(nfrom))
          from_coefs(i) = from_vec(j + i * nspace);
        to_coefs = transfer * from_coefs;
        for (size_t i : Range(nto))
          to_vec(j + i * nspace) = to_coefs(i);
      }
    });
  }

  void ExtrapolateGFInTime (shared_ptr<GridFunction> gf_from, shared_ptr<GridFunction> gf_to,
                            double from_begin, double from_end, double to_begin, double to_end)
  {
    if (AreOnProductSpaces ("ExtrapolateGFInTime", *gf_from, *gf_to))
    {
      for (int i : Range(gf_from->GetNComponents()))
        ExtrapolateGFInTime (gf_from->GetComponent(i), gf_to->GetComponent(i),
                             from_begin, from_end, to_begin, to_end);
      return;
    }
    auto [from_FES, to_FES] = SpaceTimeSpaces ("ExtrapolateGFInTime", *gf_from, *gf_to);
    if (from_end == from_begin)
      throw Exception("ExtrapolateGFInTime: the time interval of gf_from is empty");
    auto from_tfe = dynamic_pointer_cast<ScalarFiniteElement<1>>(from_FES->GetTimeFE());
    auto to_tfe = dynamic_pointer_cast<ScalarFiniteElement<1>>(to_FES->GetTimeFE());
    // reference time of gf_from at the reference time t of gf_to: tau0 + t * dtau
    const double tau0 = (to_begin - from_begin) / (from_end - from_begin);
    const double dtau = (to_end - to_begin) / (from_end - from_begin);
    // the shape functions are polynomials: also outside of the reference interval
    Matrix<double> transfer = ProjectInTime (*to_tfe, from_tfe->GetNDof(), from_tfe->Order(),
      [&] (double t, FlatVector<> values)
      { from_tfe->CalcShape (IntegrationPoint(tau0 + t * dtau), values); });
    TransferInTime (*gf_from, *gf_to, transfer);
  }

  void ReconstructGFInTime (shared_ptr<GridFunction> gf, shared_ptr<GridFunction> gf_initial,
                            shared_ptr<GridFunction> gf_rec)
  {
    if (AreOnProductSpaces ("ReconstructGFInTime", *gf, *gf_rec))
    {
      if (gf_initial->GetNComponents() != gf->GetNComponents())
        throw Exception("ReconstructGFInTime: the product space " + gf_initial->GetFESpace()->GetClassName()
                        + " of the initial values does not match");
      for (int i : Range(gf->GetNComponents()))
        ReconstructGFInTime (gf->GetComponent(i), gf_initial->GetComponent(i), gf_rec->GetComponent(i));
      return;
    }
    auto [FES, rec_FES] = SpaceTimeSpaces ("ReconstructGFInTime", *gf, *gf_rec);
    CheckSpatialSpaces ("ReconstructGFInTime", *FES->GetSpaceFESpace(), *gf_initial->GetFESpace());
    auto tfe = dynamic_pointer_cast<ScalarFiniteElement<1>>(FES->GetTimeFE());
    auto rec_tfe = dynamic_pointer_cast<ScalarFiniteElement<1>>(rec_FES->GetTimeFE());
    const int ndof = tfe->GetNDof(), nrec = rec_tfe->GetNDof();
    const int order = tfe->Order() + 1;
    if (rec_tfe->Order() < order)
      throw Exception("ReconstructGFInTime: the reconstruction of a function of order "
                      + ToString(tfe->Order()) + " in time has the order " + ToString(order)
                      + " in time, the order of gf_rec is " + ToString(rec_tfe->Order()));

    // coefficients w.r.t. rec_tfe of the shape functions of tfe and of the Radau polynomial R
    Matrix<double> coefs = ProjectInTime (*rec_tfe, ndof + 1, order,
      [&] (double t, FlatVector<> values)
      {
        tfe->CalcShape (IntegrationPoint(t), values.Range(0, ndof));
        values(ndof) = RadauPolynomial (order, t);
      });
    Vector<double> radau = coefs.Col(ndof);
    Vector<double> shape_begin(ndof);
    tfe->CalcShape (IntegrationPoint(0.0), shape_begin);
    // u - (u(0) - u_initial) R
    Matrix<double> transfer = coefs.Cols(0, ndof) - radau * Trans(shape_begin);
    TransferInTime (*gf, *gf_rec, transfer);
    auto initial_vec = gf_initial->GetVector().FV<double>();
    auto rec_vec = gf_rec->GetVector().FV<double>();
    const size_t nspace = initial_vec.Size();
    for (int i : Range(nrec))
      rec_vec.Range(i * nspace, (i + 1) * nspace) += radau(i) * initial_vec;
  }

}
