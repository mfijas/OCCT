// Created on: 1995-05-04
// Created by: Laurent BOURESCHE
// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#ifndef _ChFiDS_ElSpine_HeaderFile
#define _ChFiDS_ElSpine_HeaderFile

#include <Standard.hxx>
#include <Standard_DefineAlloc.hxx>
#include <Standard_Handle.hxx>

#include <GeomAdaptor_Curve.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <gp_Ax1.hxx>
#include <NCollection_Sequence.hxx>
#include <Adaptor3d_Curve.hxx>
#include <GeomAbs_Shape.hxx>
#include <Standard_Integer.hxx>
#include <NCollection_Array1.hxx>
#include <GeomAbs_CurveType.hxx>
class ChFiDS_SurfData;
class gp_Ax1;
class Geom_Curve;
class gp_Lin;
class gp_Circ;
class gp_Elips;
class gp_Hypr;
class gp_Parab;
class Geom_BezierCurve;
class Geom_BSplineCurve;

//! Elementary Spine for cheminements and approximations.
class ChFiDS_ElSpine : public Adaptor3d_Curve
{
  DEFINE_STANDARD_RTTIEXT(ChFiDS_ElSpine, Adaptor3d_Curve)
public:
  Standard_EXPORT ChFiDS_ElSpine();

  //! Shallow copy of adaptor
  Standard_EXPORT occ::handle<Adaptor3d_Curve> ShallowCopy() const override;

  Standard_EXPORT double FirstParameter() const override;

  Standard_EXPORT double LastParameter() const override;

  Standard_EXPORT double GetSavedFirstParameter() const;

  Standard_EXPORT double GetSavedLastParameter() const;

  Standard_EXPORT GeomAbs_Shape Continuity() const override;

  Standard_EXPORT int NbIntervals(const GeomAbs_Shape S) const override;

  Standard_EXPORT void Intervals(NCollection_Array1<double>& T,
                                 const GeomAbs_Shape         S) const override;

  //! Returns a curve equivalent of <me> between
  //! parameters <First> and <Last>. <Tol> is used to
  //! test for 3d points confusion.
  Standard_EXPORT occ::handle<Adaptor3d_Curve> Trim(const double First,
                                                    const double Last,
                                                    const double Tol) const override;

  Standard_EXPORT double Resolution(const double R3d) const override;

  Standard_EXPORT GeomAbs_CurveType GetType() const override;

  Standard_EXPORT bool IsPeriodic() const override;

  Standard_EXPORT void SetPeriodic(const bool I);

  Standard_EXPORT double Period() const override;

  //! Computes the point of parameter theAbsC on the curve.
  [[nodiscard]] Standard_EXPORT gp_Pnt EvalD0(const double theAbsC) const final;

  //! Computes the point and first derivative at parameter theAbsC.
  [[nodiscard]] Standard_EXPORT Geom_Curve::ResD1 EvalD1(const double theAbsC) const final;

  //! Computes the point and first two derivatives at parameter theAbsC.
  [[nodiscard]] Standard_EXPORT Geom_Curve::ResD2 EvalD2(const double theAbsC) const final;

  //! Computes the point and first three derivatives at parameter theAbsC.
  [[nodiscard]] Standard_EXPORT Geom_Curve::ResD3 EvalD3(const double theAbsC) const final;

  Standard_EXPORT void FirstParameter(const double P);

  Standard_EXPORT void LastParameter(const double P);

  Standard_EXPORT void SaveFirstParameter();

  Standard_EXPORT void SaveLastParameter();

  Standard_EXPORT void SetOrigin(const double O);

  Standard_EXPORT void FirstPointAndTgt(gp_Pnt& P, gp_Vec& T) const;

  Standard_EXPORT void LastPointAndTgt(gp_Pnt& P, gp_Vec& T) const;

  Standard_EXPORT int NbVertices() const;

  Standard_EXPORT const gp_Ax1& VertexWithTangent(const int Index) const;

  Standard_EXPORT void SetFirstPointAndTgt(const gp_Pnt& P, const gp_Vec& T);

  Standard_EXPORT void SetLastPointAndTgt(const gp_Pnt& P, const gp_Vec& T);

  Standard_EXPORT void AddVertexWithTangent(const gp_Ax1& anAx1);

  //! Sets the curve; the parameter of the elspine is then the parameter of C.
  Standard_EXPORT void SetCurve(const occ::handle<Geom_Curve>& C);

  //! Makes the parameter of the elspine follow the length along its curve,
  //! the curve itself being kept as it is: the point at parameter W is the
  //! point of the curve whose signed length from the point at curve
  //! parameter theURef is (W - theWRef) / theWPerLength. Derivatives are
  //! those of the curve so reparametrized. A periodic curve stays periodic,
  //! its period in W being its length times theWPerLength.
  //! On a curve which is not periodic, the parametrization by length is
  //! limited to the curve parameters [theUFirst, theULast]: beyond them W
  //! stays proportional to the curve parameter, with the derivative it has
  //! at theUFirst or theULast, so that W is C1 in the curve parameter.
  //! SetCurve() cancels it.
  Standard_EXPORT void SetLengthParametrization(const double theURef,
                                                const double theWRef,
                                                const double theWPerLength,
                                                const double theUFirst,
                                                const double theULast);

  //! Returns true if SetLengthParametrization() is in effect.
  Standard_EXPORT bool IsLengthParametrized() const;

  //! Returns the parameter of the elspine at the point of parameter theU on
  //! its curve (theU itself if the elspine is not length parametrized).
  Standard_EXPORT double ParameterFromCurve(const double theU) const;

  //! Returns the parameter on the curve of the point of parameter theW of the
  //! elspine (theW itself if the elspine is not length parametrized).
  Standard_EXPORT double CurveParameter(const double theW) const;

  Standard_EXPORT const occ::handle<ChFiDS_SurfData>& Previous() const;

  Standard_EXPORT occ::handle<ChFiDS_SurfData>& ChangePrevious();

  Standard_EXPORT const occ::handle<ChFiDS_SurfData>& Next() const;

  Standard_EXPORT occ::handle<ChFiDS_SurfData>& ChangeNext();

  Standard_EXPORT gp_Lin Line() const override;

  Standard_EXPORT gp_Circ Circle() const override;

  Standard_EXPORT gp_Elips Ellipse() const override;

  Standard_EXPORT gp_Hypr Hyperbola() const override;

  Standard_EXPORT gp_Parab Parabola() const override;

  Standard_EXPORT occ::handle<Geom_BezierCurve> Bezier() const override;

  Standard_EXPORT occ::handle<Geom_BSplineCurve> BSpline() const override;

private:
  GeomAdaptor_Curve            curve;
  gp_Pnt                       ptfirst;
  gp_Pnt                       ptlast;
  gp_Vec                       tgfirst;
  gp_Vec                       tglast;
  NCollection_Sequence<gp_Ax1> VerticesWithTangents;
  occ::handle<ChFiDS_SurfData> previous;
  occ::handle<ChFiDS_SurfData> next;
  double                       pfirst;
  double                       plast;
  double                       period;
  bool                         periodic;
  double                       pfirstsav;
  double                       plastsav;

  // Length parametrization: the signed length from myTabU(1) is tabulated at
  // the parameters myTabU (as myTabS) and integrated by Gauss between them.
  double lengthFrom(const int theIndex, const double theU) const;
  double lengthOf(const double theU) const;
  // Parameter on the curve of theW; theDU is dU/dW where it is constant
  // (beyond the limits of the length parametrization), 0 elsewhere.
  double toCurve(const double theW, double& theDU) const;
  // Breaks of continuity theS, in W.
  void   breaks(const GeomAbs_Shape theS, NCollection_Sequence<double>& theBreaks) const;

  NCollection_Array1<double> myTabU;
  NCollection_Array1<double> myTabS;
  double                     myWRef       = 0.0;
  double                     mySRef       = 0.0;
  double                     myWPerLength = 1.0;
  double                     myUPeriod    = 0.0;
  // Limits of the length parametrization (curve and elspine parameters)
  // and dU/dW beyond them.
  double                     myUFirst     = 0.0;
  double                     myULast      = 0.0;
  double                     myWFirst     = 0.0;
  double                     myWLast      = 0.0;
  double                     myDUFirst    = 0.0;
  double                     myDULast     = 0.0;
  bool                       myByLength   = false;
};

#endif // _ChFiDS_ElSpine_HeaderFile
