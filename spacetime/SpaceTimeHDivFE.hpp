#ifndef FILE_SPACETIMEHDIVFE_HPP
#define FILE_SPACETIMEHDIVFE_HPP

/// Space-time finite elements and differential operators for H(div)-conforming spaces in space

#include <fem.hpp>
#include "../utils/spacetimechecks.hpp"

namespace ngfem
{

  /// The time finite element of a space-time finite element
  class TimeFactor
  {
    const ScalarFiniteElement<1> & tFE;
    bool override_time;
    double time;
  public:
    TimeFactor (const ScalarFiniteElement<1> & atFE, bool aoverride_time, double atime)
      : tFE(atFE), override_time(aoverride_time), time(atime) { ; }

    int GetNDof () const { return tFE.GetNDof(); }

    /// time derivative of order dtorder of the shape functions,
    /// the time is the weight of the space-time integration point
    void CalcShape (const IntegrationPoint & ip, FlatVector<> shape, int dtorder = 0) const;

    /// shape(j * ndof_space + i,.) = time_shape(j) * space_shape(i,.)
    void TensorProduct (const IntegrationPoint & ip, int dtorder,
                        SliceMatrix<> space_shape, BareSliceMatrix<> shape) const;
  };


  /// Tensor product of a time finite element and an H(div) finite element
  template <int D>
  class SpaceTimeHDivFE : public HDivFiniteElement<D>
  {
    const HDivFiniteElement<D> & sFE;
    TimeFactor tFE;
  public:
    SpaceTimeHDivFE (const HDivFiniteElement<D> & asFE, TimeFactor atFE)
      : HDivFiniteElement<D> (asFE.GetNDof() * atFE.GetNDof(), asFE.Order()), sFE(asFE), tFE(atFE) { ; }

    ELEMENT_TYPE ElementType() const override { return sFE.ElementType(); }

    void CalcShape (const IntegrationPoint & ip, BareSliceMatrix<> shape) const override
    { CalcDtShape (ip, shape, 0); }

    void CalcDivShape (const IntegrationPoint & ip, BareSliceVector<> divshape) const override;

    /// time derivative of order dtorder of the shape functions on the reference element
    void CalcDtShape (const IntegrationPoint & ip, BareSliceMatrix<> shape, int dtorder) const;
  };


  /// Tensor product of a time finite element and the normal trace of an H(div) finite element
  template <int D>
  class SpaceTimeHDivNormalFE : public HDivNormalFiniteElement<D>
  {
    const HDivNormalFiniteElement<D> & sFE;
    TimeFactor tFE;
  public:
    SpaceTimeHDivNormalFE (const HDivNormalFiniteElement<D> & asFE, TimeFactor atFE)
      : HDivNormalFiniteElement<D> (asFE.GetNDof() * atFE.GetNDof(), asFE.Order()), sFE(asFE), tFE(atFE) { ; }

    ELEMENT_TYPE ElementType() const override { return sFE.ElementType(); }

    void CalcShape (const IntegrationPoint & ip, FlatVector<> shape) const override;
  };


  /// Time derivative (w.r.t. the reference time) of u = 1/J F uhat for a fixed point of the
  /// reference element. If the mesh moves in time (space-time mesh deformation), this is the
  /// derivative along the trajectories of the mesh points - as for scalar space-time functions.
  template <int D>
  class DiffOpDtHDiv : public DiffOp<DiffOpDtHDiv<D>>
  {
  public:
    enum { DIM = 1 };
    enum { DIM_SPACE = D };
    enum { DIM_ELEMENT = D };
    enum { DIM_DMAT = D };
    enum { DIFFORDER = 0 };

    static string Name() { return "dt"; }

    template <typename FEL, typename MIP, typename MAT>
    static void GenerateMatrix (const FEL & bfel, const MIP & mip, MAT && mat, LocalHeap & lh);
  };


  /// u = 1/J F uhat with the time fixed to `time`
  template <int D>
  class DiffOpFixTimeHDiv : public DifferentialOperator
  {
    double time;
  public:
    DiffOpFixTimeHDiv (double atime) : DifferentialOperator(D, 1, VOL, 0), time(atime)
    { SetDimensions (Array<int> ({ D })); }

    string Name() const override { return "Fix_time"; }

    bool operator== (const DifferentialOperator & diffop2) const override
    {
      auto other = dynamic_cast<const DiffOpFixTimeHDiv<D>*> (&diffop2);
      return other && other->time == time;
    }

    void CalcMatrix (const FiniteElement & bfel, const BaseMappedIntegrationPoint & bmip,
                     BareSliceMatrix<double,ColMajor> mat, LocalHeap & lh) const override;

    void Apply (const FiniteElement & fel, const BaseMappedIntegrationPoint & mip,
                BareSliceVector<double> x, FlatVector<double> flux, LocalHeap & lh) const override;

    void ApplyTrans (const FiniteElement & fel, const BaseMappedIntegrationPoint & mip,
                     FlatVector<double> flux, BareSliceVector<double> x, LocalHeap & lh) const override;
  };

#ifndef FILE_SPACETIMEHDIVFE_CPP
  extern template class T_DifferentialOperator<DiffOpDtHDiv<1>>;
  extern template class T_DifferentialOperator<DiffOpDtHDiv<2>>;
  extern template class T_DifferentialOperator<DiffOpDtHDiv<3>>;
#endif

}

#endif
