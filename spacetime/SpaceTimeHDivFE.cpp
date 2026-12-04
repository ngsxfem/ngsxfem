#define FILE_SPACETIMEHDIVFE_CPP
#include "SpaceTimeHDivFE.hpp"
#include <diffop_impl.hpp>

namespace ngfem
{

  void TimeFactor :: CalcShape (const IntegrationPoint & ip, FlatVector<> shape, int dtorder) const
  {
    if (!IsSpaceTimeIntegrationPoint(ip))
      throw Exception("TimeFactor :: CalcShape called with a mere space IR");
    IntegrationPoint z(override_time ? time : ip.Weight());
    FlatMatrix<> dshape(shape.Size(), 1, shape.Data());
    switch (dtorder)
    {
      case 0: tFE.CalcShape (z, shape); break;
      case 1: tFE.CalcDShape (z, dshape); break;
      default: throw Exception("TimeFactor :: CalcShape: time derivative order not available");
    }
  }

  void TimeFactor :: TensorProduct (const IntegrationPoint & ip, int dtorder,
                                    SliceMatrix<> space_shape, BareSliceMatrix<> shape) const
  {
    VectorMem<20> time_shape(GetNDof());
    CalcShape (ip, time_shape, dtorder);
    const size_t ndof_space = space_shape.Height();
    for (size_t j : Range(time_shape.Size()))
      for (size_t i : Range(ndof_space))
        shape.Row(j*ndof_space+i).Range(space_shape.Width()) = time_shape(j) * space_shape.Row(i);
  }


  template <int D>
  void SpaceTimeHDivFE<D> :: CalcDtShape (const IntegrationPoint & ip, BareSliceMatrix<> shape, int dtorder) const
  {
    Matrix<> space_shape(sFE.GetNDof(), D);
    sFE.CalcShape (ip, space_shape);
    tFE.TensorProduct (ip, dtorder, space_shape, shape);
  }

  template <int D>
  void SpaceTimeHDivFE<D> :: CalcDivShape (const IntegrationPoint & ip, BareSliceVector<> divshape) const
  {
    Vector<> space_divshape(sFE.GetNDof());
    sFE.CalcDivShape (ip, space_divshape);
    Vector<> st_divshape(this->ndof);
    tFE.TensorProduct (ip, 0, space_divshape.AsMatrix(sFE.GetNDof(), 1), st_divshape.AsMatrix(this->ndof, 1));
    divshape.Range(this->ndof) = st_divshape;
  }

  template <int D>
  void SpaceTimeHDivNormalFE<D> :: CalcShape (const IntegrationPoint & ip, FlatVector<> shape) const
  {
    Vector<> space_shape(sFE.GetNDof());
    sFE.CalcShape (ip, space_shape);
    tFE.TensorProduct (ip, 0, space_shape.AsMatrix(sFE.GetNDof(), 1), shape.AsMatrix(this->ndof, 1));
  }


  // Time derivative of the Jacobian of a transformation that changes in time:
  // central differences in the time of the integration point (its weight), which
  // are exact for space-time mesh deformations up to order 4 in time.
  template <int D, typename MIP>
  static Mat<D,D> CalcDtJacobian (const MIP & mip)
  {
    const double eps = 1e-2;
    Mat<D,D> dtjac = 0.0;
    for (auto [shift, weight] : { pair{-2, 1.0/12}, pair{-1, -2.0/3}, pair{1, 2.0/3}, pair{2, -1.0/12} })
    {
      IntegrationPoint ip = mip.IP();
      ip.SetWeight (ip.Weight() + shift*eps);
      Mat<D,D> jac;
      mip.GetTransformation().CalcJacobian (ip, FlatMatrix<>(D, D, &jac(0,0)));
      dtjac += weight/eps * jac;
    }
    return dtjac;
  }

  template <int D>
  template <typename FEL, typename MIP, typename MAT>
  void DiffOpDtHDiv<D> :: GenerateMatrix (const FEL & bfel, const MIP & mip, MAT && mat, LocalHeap & lh)
  {
    auto & fel = static_cast<const SpaceTimeHDivFE<D>&> (bfel);
    HeapReset hr(lh);
    FlatMatrixFixWidth<D> dtshape(fel.GetNDof(), lh);
    fel.CalcDtShape (mip.IP(), dtshape, 1);
    Mat<D,D> jac = mip.GetJacobian();
    mat = 1/mip.GetJacobiDet() * jac * Trans(dtshape);

    if (mip.GetTransformation().IsCurvedElement())
    {
      // time derivative of 1/J F:  1/J (dt F - Trace(F^-1 dt F) F)
      Mat<D,D> dtjac = CalcDtJacobian<D> (mip);
      Mat<D,D> dtpiola = 1/mip.GetJacobiDet() * (dtjac - Trace(mip.GetJacobianInverse() * dtjac) * jac);
      FlatMatrixFixWidth<D> shape(fel.GetNDof(), lh);
      fel.CalcShape (mip.IP(), shape);
      mat += dtpiola * Trans(shape);
    }
  }


  template <int D>
  void DiffOpFixTimeHDiv<D> :: CalcMatrix (const FiniteElement & bfel, const BaseMappedIntegrationPoint & bmip,
                                           BareSliceMatrix<double,ColMajor> mat, LocalHeap & lh) const
  {
    auto & fel = static_cast<const SpaceTimeHDivFE<D>&> (bfel);
    auto & mip = static_cast<const MappedIntegrationPoint<D,D>&> (bmip);
    HeapReset hr(lh);
    IntegrationPoint ip(mip.IP()(0), mip.IP()(1), mip.IP()(2), time);
    MarkAsSpaceTimeIntegrationPoint(ip);
    FlatMatrixFixWidth<D> shape(fel.GetNDof(), lh);
    fel.CalcShape (ip, shape);
    mat.AddSize(D, fel.GetNDof()) = 1/mip.GetJacobiDet() * mip.GetJacobian() * Trans(shape);
  }

  template <int D>
  void DiffOpFixTimeHDiv<D> :: Apply (const FiniteElement & fel, const BaseMappedIntegrationPoint & mip,
                                      BareSliceVector<double> x, FlatVector<double> flux, LocalHeap & lh) const
  {
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat(D, fel.GetNDof(), lh);
    CalcMatrix (fel, mip, mat, lh);
    flux = mat * x.Range(fel.GetNDof());
  }

  template <int D>
  void DiffOpFixTimeHDiv<D> :: ApplyTrans (const FiniteElement & fel, const BaseMappedIntegrationPoint & mip,
                                           FlatVector<double> flux, BareSliceVector<double> x, LocalHeap & lh) const
  {
    HeapReset hr(lh);
    FlatMatrix<double,ColMajor> mat(D, fel.GetNDof(), lh);
    CalcMatrix (fel, mip, mat, lh);
    x.Range(fel.GetNDof()) = Trans(mat) * flux;
  }


  template class SpaceTimeHDivFE<0>;
  template class SpaceTimeHDivFE<1>;
  template class SpaceTimeHDivFE<2>;
  template class SpaceTimeHDivFE<3>;

  template class SpaceTimeHDivNormalFE<0>;
  template class SpaceTimeHDivNormalFE<1>;
  template class SpaceTimeHDivNormalFE<2>;
  template class SpaceTimeHDivNormalFE<3>;

  template class T_DifferentialOperator<DiffOpDtHDiv<1>>;
  template class T_DifferentialOperator<DiffOpDtHDiv<2>>;
  template class T_DifferentialOperator<DiffOpDtHDiv<3>>;

  template class DiffOpFixTimeHDiv<1>;
  template class DiffOpFixTimeHDiv<2>;
  template class DiffOpFixTimeHDiv<3>;

}
