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
  public:

    SpaceTimeFESpace (shared_ptr<MeshAccess> ama, shared_ptr<FESpace> aVh, shared_ptr<ScalarFiniteElement<1>> atfe, const Flags & flags);

    shared_ptr<FESpace> GetSpaceFESpace() const { return Vh; }

    bool IsVectorH1L2() const { return vectorh1l2; }

    // destructor
    virtual ~SpaceTimeFESpace ();

    virtual string GetClassName () const
    {
      return "SpaceTimeFESpace(" + Vh->GetClassName() + ")";
    }

    virtual void Update();
    void UpdateCouplingDofArray() override;
    void UpdateFreeDofs() override;
    virtual size_t GetNDof () const { return ndof; }
    
    virtual void GetDofNrs (ElementId ei, Array<DofId> & dnums) const;
    virtual FiniteElement & GetFE (ElementId ei, Allocator & alloc) const;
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

}    

#endif
