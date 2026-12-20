#ifndef FILE_SPACETIMEFESPACE_HPP
#define FILE_SPACETIMEFESPACE_HPP

// SpaceTimeFESpace based on:

/*********************************************************************/
/* File:   myFESpace.hpp                                             */
/* Author: Joachim Schoeberl                                         */
/* Date:   26. Apr. 2009                                             */
/*********************************************************************/

#include <comp.hpp>    // provides FESpace, ...
#include <h1lofe.hpp>

#include <fem.hpp>

namespace ngcomp
{

  class SpaceTimeFESpace : public FESpace
  {
    int ndof;
    shared_ptr<FESpace> Vh;
    shared_ptr<ScalarFiniteElement<1>> tfe;
    double time;
    bool override_time = false;
    bool vectorh1l2;
    bool hdiv;
  public:

    SpaceTimeFESpace (shared_ptr<MeshAccess> ama, shared_ptr<FESpace> aVh, shared_ptr<ScalarFiniteElement<1>> atfe, const Flags & flags);

    shared_ptr<FESpace> GetSpaceFESpace() const { return Vh; }

    bool IsVectorH1L2() const { return vectorh1l2; }
    bool IsHDiv() const { return hdiv; }

    // destructor
    virtual ~SpaceTimeFESpace ();

    virtual string GetClassName () const override
    {
      return "SpaceTimeFESpace(" + Vh->GetClassName() + ")";
    }

    virtual void Update() override;
    void UpdateCouplingDofArray() override;
    void UpdateFreeDofs() override;
    virtual size_t GetNDof () const override { return ndof; }
    
    virtual void GetDofNrs (ElementId ei, Array<DofId> & dnums) const override;
    virtual FiniteElement & GetFE (ElementId ei, Allocator & alloc) const override;
    shared_ptr<FiniteElement> GetTimeFE() { return tfe; }

    // For debugging
    void SetTime(double a) {time = a; override_time = true;}
    void SetOverrideTime(bool a) {override_time = a;}
    // Provide Info for Python
    int order_time() const
    {    
      shared_ptr<NodalTimeFE> time_FE = dynamic_pointer_cast< NodalTimeFE>(tfe);
      if (time_FE == nullptr)
        throw Exception("not a NodalTimeFE");
      return time_FE->order_time();
    }

    Array<double>& TimeFE_nodes() const
    { 
      shared_ptr<NodalTimeFE> time_FE = dynamic_pointer_cast< NodalTimeFE>(tfe);
      if (time_FE == nullptr)
        throw Exception("not a NodalTimeFE");
      return time_FE->GetNodes();
    }

    bool IsTimeNodeActive(int i) const
    {
      shared_ptr<NodalTimeFE> time_FE = dynamic_pointer_cast< NodalTimeFE>(tfe);
      if (time_FE == nullptr)
        throw Exception("not a NodalTimeFE");
      return time_FE->IsNodeActive(i);
    }

    template<typename SCAL>
    void RestrictGFInTime(shared_ptr<GridFunction> st_GF, double time, shared_ptr<GridFunction> s_GF);
    void InterpolateToP1(shared_ptr<CoefficientFunction> st_CF, shared_ptr<CoefficientFunction> tref, shared_ptr<GridFunction> st_GF);

  };

  // The functions below also accept product spaces (exactly CompoundFESpace, as created by
  // V*Q) and treat them component-wise: the space-time space of V*Q is (tfe*V)*(tfe*Q).

  /// Space-time space of the spatial space fes: a SpaceTimeFESpace, or the product space
  /// of the space-time spaces of the components. Without flags, every SpaceTimeFESpace
  /// takes the flags of its spatial space.
  shared_ptr<FESpace> CreateSpaceTimeFESpace (shared_ptr<FESpace> fes,
                                              shared_ptr<ScalarFiniteElement<1>> tfe,
                                              optional<Flags> flags = nullopt);

  /// Spatial space of a space-time space (inverse of CreateSpaceTimeFESpace)
  shared_ptr<FESpace> GetSpaceFESpace (shared_ptr<FESpace> st_fes);

  /// Evaluate the space-time GridFunction st_GF at the reference time `time` into the
  /// GridFunction s_GF on the spatial space
  void RestrictGFInTime (shared_ptr<GridFunction> st_GF, double time, shared_ptr<GridFunction> s_GF);

  /// Extension in time of the space-time GridFunction gf_from to another time interval:
  /// gf_from is a polynomial in time on the time interval (from_begin, from_end); gf_to
  /// becomes this polynomial on the time interval (to_begin, to_end). If the time finite
  /// element of gf_to does not contain it, gf_to is its L2 projection in time. The spatial
  /// spaces have to coincide; gf_from and gf_to can be the same GridFunction.
  void ExtrapolateGFInTime (shared_ptr<GridFunction> gf_from, shared_ptr<GridFunction> gf_to,
                            double from_begin = 0, double from_end = 1,
                            double to_begin = 1, double to_end = 2);

  /// Continuous reconstruction in time of a discontinuous Galerkin function in time:
  /// gf_rec = gf - (gf(0) - gf_initial) R with the jump of gf at the begin of the time
  /// interval w.r.t. the initial values gf_initial (spatial space) and the Radau polynomial
  /// R of degree k + 1 (k: order of gf in time): R(0) = 1, R(1) = 0, orthogonal to the
  /// polynomials of degree k - 1. gf_rec has (at least) the order k + 1 in time.
  void ReconstructGFInTime (shared_ptr<GridFunction> gf, shared_ptr<GridFunction> gf_initial,
                            shared_ptr<GridFunction> gf_rec);

}    

#endif
