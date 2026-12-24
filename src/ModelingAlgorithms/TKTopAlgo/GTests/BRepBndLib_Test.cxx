// Copyright (c) 2026 OPEN CASCADE SAS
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

#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepLib.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <Geom2d_Circle.hxx>
#include <GeomConvert.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Precision.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Ax2d.hxx>
#include <gp_Ax3.hxx>
#include <gp_Pnt.hxx>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

namespace
{
//! A bicubic sheet of theNbSpans spans each way over a square grid of poles 10 apart, of uneven
//! heights from 0 to 15. With theMult 3 the surface has a crease at each knot.
occ::handle<Geom_BSplineSurface> makeSheet(const int theNbSpans, const int theMult)
{
  NCollection_Array1<double> aKnots(1, theNbSpans + 1);
  NCollection_Array1<int>    aMults(1, theNbSpans + 1);
  int                        aNbPoles = -4;
  for (int i = 1; i <= theNbSpans + 1; ++i)
  {
    aKnots(i) = i - 1;
    aMults(i) = i == 1 || i == theNbSpans + 1 ? 4 : theMult;
    aNbPoles += aMults(i);
  }
  NCollection_Array2<gp_Pnt> aPoles(1, aNbPoles, 1, aNbPoles);
  for (int i = 1; i <= aNbPoles; ++i)
  {
    for (int j = 1; j <= aNbPoles; ++j)
    {
      aPoles(i, j) = gp_Pnt(10. * i, 10. * j, 7.5 * (1. + std::sin(12.9898 * i + 78.233 * j)));
    }
  }
  return new Geom_BSplineSurface(aPoles, aKnots, aKnots, aMults, aMults, 3, 3);
}

//! The part of a surface in a circle of its parameters.
TopoDS_Face makeRoundFace(const occ::handle<Geom_Surface>& theSurf,
                          const gp_Pnt2d&                  theCenter,
                          const double                     theRadius)
{
  const occ::handle<Geom2d_Circle> aCircle =
    new Geom2d_Circle(gp_Ax2d(theCenter, gp_Dir2d(1., 0.)), theRadius);
  const TopoDS_Edge anEdge = BRepBuilderAPI_MakeEdge(aCircle, theSurf).Edge();
  TopoDS_Face       aFace =
    BRepBuilderAPI_MakeFace(theSurf, BRepBuilderAPI_MakeWire(anEdge).Wire()).Face();
  BRepLib::BuildCurves3d(aFace);
  return aFace;
}

//! Compares the optimal box of makeRoundFace()'s face with points taken all over the face. Each
//! of its sides has to take them in, and to be within theSlack of the farthest.
void checkRoundFace(const occ::handle<Geom_Surface>& theSurf,
                    const gp_Pnt2d&                  theCenter,
                    const double                     theRadius,
                    const double                     theSlack)
{
  Bnd_Box aBox;
  BRepBndLib::AddOptimal(makeRoundFace(theSurf, theCenter, theRadius), aBox, false, false);
  ASSERT_FALSE(aBox.IsVoid());

  Bnd_Box aPoints;
  for (int i = 0; i <= 100; ++i)
  {
    for (int j = 0; j < 180; ++j)
    {
      const double aRadius = theRadius * i / 100., anAngle = M_PI * j / 90.;
      aPoints.Add(theSurf->Value(theCenter.X() + aRadius * std::cos(anAngle),
                                 theCenter.Y() + aRadius * std::sin(anAngle)));
    }
  }
  const gp_Pnt aMin = aBox.CornerMin(), aMax = aBox.CornerMax();
  const gp_Pnt aPntMin = aPoints.CornerMin(), aPntMax = aPoints.CornerMax();
  for (int k = 1; k <= 3; ++k)
  {
    EXPECT_LE(aMin.Coord(k), aPntMin.Coord(k) + 1.e-5) << "coordinate " << k;
    EXPECT_GE(aMax.Coord(k), aPntMax.Coord(k) - 1.e-5) << "coordinate " << k;
    EXPECT_GE(aMin.Coord(k), aPntMin.Coord(k) - theSlack) << "coordinate " << k;
    EXPECT_LE(aMax.Coord(k), aPntMax.Coord(k) + theSlack) << "coordinate " << k;
  }
}
} // namespace

// The box of a face was that of its surface over the face's parameters, moved in to the box of the
// edges wherever any extremum between the side's plane and the surface lay outside the face. So it
// kept what the surface reaches beside the face, and lost what the face reaches inside its edges.
TEST(BRepBndLibTest, AddOptimal_FaceBulgingInsideItsEdges)
{
  const occ::handle<Geom_BSplineSurface> aSheet = makeSheet(8, 1);
  for (int i = 0; i < 5; ++i)
  {
    for (int j = 0; j < 5; ++j)
    {
      SCOPED_TRACE(testing::Message() << "face " << i << " " << j);
      checkRoundFace(aSheet, gp_Pnt2d(2. + i, 2. + j), 1.2 + 0.1 * i, 0.1);
    }
  }
}

TEST(BRepBndLibTest, AddOptimal_SurfaceReachingPastTheFace)
{
  const gp_Ax3 anAxes(gp_Pnt(0., 0., 0.), gp_Dir(0.3, -0.2, 0.4), gp_Dir(1., 0.5, 0.3));
  const occ::handle<Geom_ToroidalSurface> aTorus  = new Geom_ToroidalSurface(anAxes, 20., 8.);
  const occ::handle<Geom_BSplineSurface>  aSpline = GeomConvert::SurfaceToBSplineSurface(aTorus);
  for (int i = 0; i < 4; ++i)
  {
    for (int j = 0; j < 4; ++j)
    {
      SCOPED_TRACE(testing::Message() << "face " << i << " " << j);
      const gp_Pnt2d aCenter(2.2 + 0.6 * i, 2.2 + 0.6 * j);
      checkRoundFace(aTorus, aCenter, 1.8, 0.05);
      checkRoundFace(aSpline, aCenter, 1.8, 0.05);
    }
  }
}

// On a crease neither derivative vanishes, and the surface's own box can miss it.
TEST(BRepBndLibTest, AddOptimal_CreasedSurface)
{
  const occ::handle<Geom_BSplineSurface> aSheet = makeSheet(6, 3);
  for (int i = 0; i < 4; ++i)
  {
    for (int j = 0; j < 4; ++j)
    {
      SCOPED_TRACE(testing::Message() << "face " << i << " " << j);
      checkRoundFace(aSheet, gp_Pnt2d(1.6 + 0.9 * i, 1.6 + 0.9 * j), 1.3, 1.);
    }
  }
}

// The tolerance of the face counts where the face reaches its extreme inside its edges too.
TEST(BRepBndLibTest, AddOptimal_ToleranceInsideTheEdges)
{
  const occ::handle<Geom_BSplineSurface> aSheet = makeSheet(8, 1);
  TopoDS_Face                            aFace  = makeRoundFace(aSheet, gp_Pnt2d(4., 4.), 1.5);

  const double aTol = 0.25;
  BRep_Builder aBuilder;
  aBuilder.UpdateFace(aFace, aTol);
  for (TopExp_Explorer anExp(aFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aBuilder.UpdateEdge(TopoDS::Edge(anExp.Current()), aTol);
  }

  Bnd_Box aBare, aWide;
  BRepBndLib::AddOptimal(aFace, aBare, false, false);
  BRepBndLib::AddOptimal(aFace, aWide, false, true);
  for (int k = 1; k <= 3; ++k)
  {
    EXPECT_NEAR(aBare.CornerMin().Coord(k) - aWide.CornerMin().Coord(k), aTol, 1.e-3);
    EXPECT_NEAR(aWide.CornerMax().Coord(k) - aBare.CornerMax().Coord(k), aTol, 1.e-3);
  }
}
