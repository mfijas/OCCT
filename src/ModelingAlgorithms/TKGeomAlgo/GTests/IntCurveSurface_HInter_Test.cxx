// Copyright (c) 2025 OPEN CASCADE SAS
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

#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <gp_Pnt.hxx>
#include <IntCurveSurface_HInter.hxx>
#include <IntCurveSurface_IntersectionPoint.hxx>
#include <IntCurveSurface_PolyhedronCache.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>

#include <gtest/gtest.h>

#include <cmath>

namespace
{
//! A wavy surface over [0, 6] x [0, 6], of degree 3 x 3, C1 at its knots: 4 C2 intervals.
occ::handle<Geom_BSplineSurface> wavySurface()
{
  NCollection_Array2<gp_Pnt> aPoles(1, 6, 1, 6);
  for (int i = 1; i <= 6; ++i)
  {
    for (int j = 1; j <= 6; ++j)
    {
      aPoles.SetValue(i, j, gp_Pnt(1.2 * (i - 1), 1.2 * (j - 1), std::sin(1.3 * i + 0.8 * j)));
    }
  }
  NCollection_Array1<double> aKnots(1, 3);
  NCollection_Array1<int>    aMults(1, 3);
  aKnots.SetValue(1, 0.0);
  aKnots.SetValue(2, 0.5);
  aKnots.SetValue(3, 1.0);
  aMults.SetValue(1, 4);
  aMults.SetValue(2, 2);
  aMults.SetValue(3, 4);
  return new Geom_BSplineSurface(aPoles, aKnots, aKnots, aMults, aMults, 3, 3);
}

//! A cubic weaving through the surface, shifted by the given amount.
occ::handle<Geom_BSplineCurve> weavingCurve(const double theShift)
{
  NCollection_Array1<gp_Pnt> aPoles(1, 4);
  aPoles.SetValue(1, gp_Pnt(0.3 + theShift, 0.4, -3.0));
  aPoles.SetValue(2, gp_Pnt(2.0, 2.0 + theShift, 9.0));
  aPoles.SetValue(3, gp_Pnt(4.0, 3.5 - theShift, -9.0));
  aPoles.SetValue(4, gp_Pnt(5.5 - theShift, 5.5, 3.0));
  NCollection_Array1<double> aKnots(1, 2);
  NCollection_Array1<int>    aMults(1, 2);
  aKnots.SetValue(1, 0.0);
  aKnots.SetValue(2, 1.0);
  aMults.Init(4);
  return new Geom_BSplineCurve(aPoles, aKnots, aMults, 3);
}
} // namespace

// Curves intersected one after another with the polyhedra of a shared cache must find the same
// points, to the bit, as each one intersected alone.
TEST(IntCurveSurface_HInterTest, SharedPolyhedra_SamePoints)
{
  const occ::handle<Adaptor3d_Surface> aSurface = new GeomAdaptor_Surface(wavySurface());
  IntCurveSurface_PolyhedronCache      aPolyhedra;
  int                                  aNbPoints = 0;
  for (int i = 0; i < 8; ++i)
  {
    const occ::handle<Adaptor3d_Curve> aCurve = new GeomAdaptor_Curve(weavingCurve(0.1 * i));
    IntCurveSurface_HInter             anAlone, aShared;
    anAlone.Perform(aCurve, aSurface);
    aShared.Perform(aCurve, aSurface, aPolyhedra);
    ASSERT_TRUE(anAlone.IsDone());
    ASSERT_TRUE(aShared.IsDone());
    ASSERT_EQ(anAlone.NbPoints(), aShared.NbPoints());
    for (int k = 1; k <= anAlone.NbPoints(); ++k)
    {
      EXPECT_EQ(anAlone.Point(k).W(), aShared.Point(k).W());
      EXPECT_EQ(anAlone.Point(k).U(), aShared.Point(k).U());
      EXPECT_EQ(anAlone.Point(k).V(), aShared.Point(k).V());
      EXPECT_LT(aCurve->Value(aShared.Point(k).W())
                  .Distance(aSurface->Value(aShared.Point(k).U(), aShared.Point(k).V())),
                1.e-6);
    }
    aNbPoints += anAlone.NbPoints();

    // The patches of the surface intersected apart can't share a polyhedron: together they must
    // have as many points, or a polyhedron was taken for the bounds of another.
    int aNbOfPatches = 0;
    for (int aPatch = 0; aPatch < 4; ++aPatch)
    {
      const double                         aU     = 0.5 * (aPatch / 2);
      const double                         aV     = 0.5 * (aPatch % 2);
      const occ::handle<Adaptor3d_Surface> aPiece =
        new GeomAdaptor_Surface(wavySurface(), aU, aU + 0.5, aV, aV + 0.5);
      IntCurveSurface_HInter anApart;
      anApart.Perform(aCurve, aPiece);
      ASSERT_TRUE(anApart.IsDone());
      aNbOfPatches += anApart.NbPoints();
    }
    EXPECT_EQ(aNbOfPatches, aShared.NbPoints());
  }
  EXPECT_GT(aNbPoints, 0);

  // One polyhedron for each C2 interval of the surface, for the bounds of that interval
  EXPECT_NE(aPolyhedra.Find(0.0, 0.0, 0.5, 0.5), nullptr);
  EXPECT_NE(aPolyhedra.Find(0.0, 0.5, 0.5, 1.0), nullptr);
  EXPECT_NE(aPolyhedra.Find(0.0, 0.0, 0.5, 0.5), aPolyhedra.Find(0.0, 0.5, 0.5, 1.0));
  EXPECT_EQ(aPolyhedra.Find(0.0, 0.0, 1.0, 1.0), nullptr);
}
