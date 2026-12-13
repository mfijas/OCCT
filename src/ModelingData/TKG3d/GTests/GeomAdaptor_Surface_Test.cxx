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

#include <Geom_BSplineSurface.hxx>
#include <GeomAdaptor_Surface.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>

#include <gtest/gtest.h>

#include <cmath>

namespace
{
//! A wavy C1 surface of degree 3 x 3 with the given number of spans each way.
occ::handle<Geom_BSplineSurface> wavySurface(const int theNbSpans)
{
  const int                  aNbPoles = 2 * theNbSpans + 2;
  NCollection_Array2<gp_Pnt> aPoles(1, aNbPoles, 1, aNbPoles);
  for (int i = 1; i <= aNbPoles; ++i)
  {
    for (int j = 1; j <= aNbPoles; ++j)
    {
      aPoles.SetValue(i, j, gp_Pnt(i, j, std::sin(0.7 * i) * std::cos(0.9 * j)));
    }
  }
  NCollection_Array1<double> aKnots(1, theNbSpans + 1);
  NCollection_Array1<int>    aMults(1, theNbSpans + 1);
  for (int i = 1; i <= theNbSpans + 1; ++i)
  {
    aKnots.SetValue(i, double(i - 1) / theNbSpans);
    aMults.SetValue(i, i == 1 || i == theNbSpans + 1 ? 4 : 2);
  }
  return new Geom_BSplineSurface(aPoles, aKnots, aKnots, aMults, aMults, 3, 3);
}
} // namespace

// An adaptor keeps the caches of the spans it used: whatever points it evaluated before, each
// value must be the same, to the bit, as from an adaptor that evaluates that point alone.
TEST(GeomAdaptor_SurfaceTest, BSpline_ValueDoesNotDependOnPointsBefore)
{
  const occ::handle<Geom_BSplineSurface> aSurface = wavySurface(9);
  const GeomAdaptor_Surface              anAdaptor(aSurface);
  const GeomAdaptor_Surface              aCopy(anAdaptor);

  // 81 spans, more than an adaptor keeps, visited in a scattered order, at knots too
  for (int i = 0; i < 2000; ++i)
  {
    const double aU = i % 7 == 0 ? (i % 10) / 9.0 : std::fmod(i * 0.6180339887, 1.0);
    const double aV = i % 5 == 0 ? (i % 10) / 9.0 : std::fmod(i * 0.7548776662, 1.0);

    const GeomAdaptor_Surface aFresh(aSurface);
    gp_Pnt                    aP, aFreshP;
    gp_Vec                    aDU, aDV, aFreshDU, aFreshDV;
    (i % 3 == 0 ? aCopy : anAdaptor).D1(aU, aV, aP, aDU, aDV);
    aFresh.D1(aU, aV, aFreshP, aFreshDU, aFreshDV);
    for (int k = 1; k <= 3; ++k)
    {
      ASSERT_EQ(aP.Coord(k), aFreshP.Coord(k)) << "point " << i;
      ASSERT_EQ(aDU.Coord(k), aFreshDU.Coord(k)) << "point " << i;
      ASSERT_EQ(aDV.Coord(k), aFreshDV.Coord(k)) << "point " << i;
    }
    ASSERT_EQ(anAdaptor.Value(aU, aV).Distance(aFresh.Value(aU, aV)), 0.0) << "point " << i;
  }
}
