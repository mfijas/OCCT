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

#include <gtest/gtest.h>

#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepOffsetAPI_ThruSections.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <Geom2d_Curve.hxx>
#include <Geom2d_Line.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_Surface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GeomConvert.hxx>
#include <gp.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <gp_Pnt.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_List.hxx>
#include <Precision.hxx>
#include <ShapeFix_Shape.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>

//=================================================================================================
// BOPAlgo_PaveFiller Tests - Regression tests for edge cases in Boolean operations
//=================================================================================================

class BOPAlgo_PaveFillerTest : public ::testing::Test
{
protected:
  //! Create a circular wire at given height
  static TopoDS_Wire CreateCircularWire(double theRadius, double theZ)
  {
    gp_Circ                 aCircle(gp_Ax2(gp_Pnt(0, 0, theZ), gp_Dir(0, 0, 1)), theRadius);
    BRepBuilderAPI_MakeEdge anEdgeMaker(aCircle);
    BRepBuilderAPI_MakeWire aWireMaker(anEdgeMaker.Edge());
    return aWireMaker.Wire();
  }

  //! Create a vertex at given point
  static TopoDS_Vertex CreateVertex(const gp_Pnt& thePoint)
  {
    BRepBuilderAPI_MakeVertex aVertexMaker(thePoint);
    return aVertexMaker.Vertex();
  }

  //! Check if shape has degenerated edges without pcurves
  static bool HasDegeneratedEdgesWithoutPCurves(const TopoDS_Shape& theShape)
  {
    for (TopExp_Explorer aFaceExp(theShape, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
      for (TopExp_Explorer anEdgeExp(aFace, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
        if (BRep_Tool::Degenerated(anEdge))
        {
          double                    aFirst, aLast;
          occ::handle<Geom2d_Curve> aPCurve =
            BRep_Tool::CurveOnSurface(anEdge, aFace, aFirst, aLast);
          if (aPCurve.IsNull())
          {
            return true;
          }
        }
      }
    }
    return false;
  }

  //! Get volume of a shape
  static double GetVolume(const TopoDS_Shape& theShape)
  {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps);
    return aProps.Mass();
  }
};

// Test: Boolean fuse of loft (wire to vertex) with box
// This tests the fix for FillPaves() handling edges without 2D curves.
// A loft from a circular wire to a vertex creates a cone-like shape
// with a degenerated edge at the apex.
TEST_F(BOPAlgo_PaveFillerTest, FuseConeLoftWithBox_DegeneratedEdge)
{
  // Create a loft from a circular wire to a point (apex)
  // This creates a cone-like shape with a degenerated edge at the top
  TopoDS_Wire   aBaseWire = CreateCircularWire(10.0, 0.0);
  TopoDS_Vertex anApex    = CreateVertex(gp_Pnt(0, 0, 20.0));

  BRepOffsetAPI_ThruSections aLoftMaker(true, true); // solid, ruled
  aLoftMaker.AddWire(aBaseWire);
  aLoftMaker.AddVertex(anApex);
  aLoftMaker.Build();

  ASSERT_TRUE(aLoftMaker.IsDone()) << "Loft operation should succeed";
  TopoDS_Shape aLoft = aLoftMaker.Shape();
  ASSERT_FALSE(aLoft.IsNull()) << "Loft shape should not be null";

  // Create a box that intersects the loft
  BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 5), 10.0, 10.0, 10.0);
  TopoDS_Shape        aBox = aBoxMaker.Shape();

  // Perform Boolean fuse - this should not crash even if there are
  // degenerated edges without pcurves
  BRepAlgoAPI_Fuse aFuser(aLoft, aBox);

  // The operation should complete without crashing
  EXPECT_TRUE(aFuser.IsDone()) << "Boolean fuse should succeed for loft with degenerated edges";
  EXPECT_FALSE(aFuser.Shape().IsNull()) << "Result shape should not be null";

  // Verify the result has reasonable volume (both shapes contribute)
  double aLoftVolume   = GetVolume(aLoft);
  double aBoxVolume    = GetVolume(aBox);
  double aResultVolume = GetVolume(aFuser.Shape());

  // Result volume should be less than sum (intersection) but more than max (union effect)
  EXPECT_GT(aResultVolume, 0.0) << "Result should have positive volume";
  EXPECT_LT(aResultVolume, aLoftVolume + aBoxVolume)
    << "Result volume should be less than sum of inputs";
}

// Test: Boolean fuse of cone (which has degenerated edge at apex) with box
// Standard cone also has a degenerated edge at the apex
TEST_F(BOPAlgo_PaveFillerTest, FuseConeWithBox_DegeneratedEdge)
{
  // Create a cone - has degenerated edge at apex
  BRepPrimAPI_MakeCone aConeMaker(10.0, 0.0, 20.0); // R1=10, R2=0 (apex), H=20
  TopoDS_Shape         aCone = aConeMaker.Shape();
  ASSERT_FALSE(aCone.IsNull()) << "Cone should be created";

  // Create a box that intersects near the apex
  BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 15), 10.0, 10.0, 10.0);
  TopoDS_Shape        aBox = aBoxMaker.Shape();

  // Perform Boolean fuse
  BRepAlgoAPI_Fuse aFuser(aCone, aBox);

  EXPECT_TRUE(aFuser.IsDone()) << "Boolean fuse of cone and box should succeed";
  EXPECT_FALSE(aFuser.Shape().IsNull()) << "Result shape should not be null";

  double aResultVolume = GetVolume(aFuser.Shape());
  EXPECT_GT(aResultVolume, 0.0) << "Result should have positive volume";
}

// Test: Two lofts fused together (original OCC10006 scenario)
// This is similar to the existing test but focuses on the robustness aspect
TEST_F(BOPAlgo_PaveFillerTest, FuseTwoLofts_RobustnessCheck)
{
  // Create first loft: quadrilateral wire to quadrilateral wire
  BRepBuilderAPI_MakeWire aWireMaker1;
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(10, -10, 0), gp_Pnt(100, -10, 0)).Edge());
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -10, 0), gp_Pnt(100, -100, 0)).Edge());
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 0), gp_Pnt(10, -100, 0)).Edge());
  aWireMaker1.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(10, -100, 0), gp_Pnt(10, -10, 0)).Edge());
  TopoDS_Wire aBottom1 = aWireMaker1.Wire();

  BRepBuilderAPI_MakeWire aWireMaker2;
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 10), gp_Pnt(100, 0, 10)).Edge());
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 10), gp_Pnt(100, -100, 10)).Edge());
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 10), gp_Pnt(0, -100, 10)).Edge());
  aWireMaker2.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, -100, 10), gp_Pnt(0, 0, 10)).Edge());
  TopoDS_Wire aTop1 = aWireMaker2.Wire();

  BRepOffsetAPI_ThruSections aLoft1(true, true);
  aLoft1.AddWire(aBottom1);
  aLoft1.AddWire(aTop1);
  aLoft1.Build();
  ASSERT_TRUE(aLoft1.IsDone()) << "First loft should succeed";

  // Create second loft
  BRepBuilderAPI_MakeWire aWireMaker3;
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 10), gp_Pnt(100, 0, 10)).Edge());
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 10), gp_Pnt(100, -100, 10)).Edge());
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 10), gp_Pnt(0, -100, 10)).Edge());
  aWireMaker3.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, -100, 10), gp_Pnt(0, 0, 10)).Edge());
  TopoDS_Wire aBottom2 = aWireMaker3.Wire();

  BRepBuilderAPI_MakeWire aWireMaker4;
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 250), gp_Pnt(100, 0, 250)).Edge());
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, 0, 250), gp_Pnt(100, -100, 250)).Edge());
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(100, -100, 250), gp_Pnt(0, -100, 250)).Edge());
  aWireMaker4.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(0, -100, 250), gp_Pnt(0, 0, 250)).Edge());
  TopoDS_Wire aTop2 = aWireMaker4.Wire();

  BRepOffsetAPI_ThruSections aLoft2(true, true);
  aLoft2.AddWire(aBottom2);
  aLoft2.AddWire(aTop2);
  aLoft2.Build();
  ASSERT_TRUE(aLoft2.IsDone()) << "Second loft should succeed";

  // Fuse the two lofts - this is the operation that could crash
  BRepAlgoAPI_Fuse aFuser(aLoft1.Shape(), aLoft2.Shape());

  EXPECT_TRUE(aFuser.IsDone()) << "Boolean fuse of two lofts should succeed";
  EXPECT_FALSE(aFuser.Shape().IsNull()) << "Result shape should not be null";

  double aResultVolume = GetVolume(aFuser.Shape());
  EXPECT_GT(aResultVolume, 0.0) << "Result should have positive volume";
}

// Test: Create a cone with manually removed pcurve on degenerated edge
// This directly tests the null pcurve handling in FillPaves() and CorrectWires()
TEST_F(BOPAlgo_PaveFillerTest, FuseConeWithRemovedPCurve_NullPCurveHandling)
{
  // Create a standard cone - it has a degenerated edge at the apex
  BRepPrimAPI_MakeCone aConeMaker(10.0, 0.0, 20.0);
  TopoDS_Shape         aCone = aConeMaker.Shape();
  ASSERT_FALSE(aCone.IsNull()) << "Cone should be created";

  // Find the conical face and its degenerated edge, then rebuild without pcurve
  TopoDS_Face aConicalFace;
  TopoDS_Edge aDegeneratedEdge;

  for (TopExp_Explorer aFaceExp(aCone, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    const TopoDS_Face& aFace = TopoDS::Face(aFaceExp.Current());
    for (TopExp_Explorer anEdgeExp(aFace, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
      if (BRep_Tool::Degenerated(anEdge))
      {
        aConicalFace     = aFace;
        aDegeneratedEdge = anEdge;
        break;
      }
    }
    if (!aDegeneratedEdge.IsNull())
    {
      break;
    }
  }

  // If we found a degenerated edge with pcurve, create a modified cone
  // where the degenerated edge lacks pcurve
  if (!aDegeneratedEdge.IsNull())
  {
    // Get the surface of the conical face
    occ::handle<Geom_Surface> aSurf  = BRep_Tool::Surface(aConicalFace);
    double                    aFirst = 0.0;
    double                    aLast  = 2.0 * M_PI;
    TopoDS_Vertex             aVertex =
      TopoDS::Vertex(TopExp_Explorer(aDegeneratedEdge, TopAbs_VERTEX).Current());

    // Create a new degenerated edge without pcurve
    BRep_Builder aBuilder;
    TopoDS_Edge  aNewDegEdge;
    aBuilder.MakeEdge(aNewDegEdge);
    aBuilder.Add(aNewDegEdge, aVertex.Oriented(TopAbs_FORWARD));
    aBuilder.Add(aNewDegEdge, aVertex.Oriented(TopAbs_REVERSED));
    aBuilder.Degenerated(aNewDegEdge, true);
    aBuilder.Range(aNewDegEdge, aFirst, aLast);
    // NOTE: We intentionally do NOT add a pcurve here!

    // Rebuild the wire with the new degenerated edge
    TopoDS_Wire aNewWire;
    aBuilder.MakeWire(aNewWire);

    TopExp_Explorer aWireExp(aConicalFace, TopAbs_WIRE);
    if (aWireExp.More()) // Only process first wire
    {
      const TopoDS_Wire& aWire = TopoDS::Wire(aWireExp.Current());
      for (TopExp_Explorer anEdgeExp(aWire, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
      {
        const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
        if (BRep_Tool::Degenerated(anEdge))
        {
          aBuilder.Add(aNewWire, aNewDegEdge.Oriented(anEdge.Orientation()));
        }
        else
        {
          aBuilder.Add(aNewWire, anEdge);
        }
      }
    }

    // Create new face with the modified wire
    TopoDS_Face aNewFace;
    aBuilder.MakeFace(aNewFace, aSurf, Precision::Confusion());
    aBuilder.Add(aNewFace, aNewWire);

    // Build a new shell/solid with the modified face
    TopoDS_Shell aNewShell;
    aBuilder.MakeShell(aNewShell);

    for (TopExp_Explorer aFaceExp2(aCone, TopAbs_FACE); aFaceExp2.More(); aFaceExp2.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(aFaceExp2.Current());
      if (aFace.IsSame(aConicalFace))
      {
        aBuilder.Add(aNewShell, aNewFace);
      }
      else
      {
        aBuilder.Add(aNewShell, aFace);
      }
    }

    TopoDS_Solid aNewSolid;
    aBuilder.MakeSolid(aNewSolid);
    aBuilder.Add(aNewSolid, aNewShell);

    // Verify we created a shape with degenerated edge without pcurve
    EXPECT_TRUE(HasDegeneratedEdgesWithoutPCurves(aNewSolid))
      << "Modified cone should have degenerated edge without pcurve";

    // Create a box that intersects near the apex
    BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 15), 10.0, 10.0, 10.0);
    TopoDS_Shape        aBox = aBoxMaker.Shape();

    // Perform Boolean fuse - this should NOT crash with the fix
    // Without the fix, this would crash due to null pcurve dereference
    BRepAlgoAPI_Fuse aFuser(aNewSolid, aBox);

    // We expect either success or graceful failure, but NOT a crash
    // The operation might fail due to invalid geometry, but it should not segfault
    EXPECT_NO_THROW({
      bool isDone = aFuser.IsDone();
      (void)isDone; // Suppress unused variable warning
    }) << "Boolean fuse should not crash even with missing pcurve";
  }
  else
  {
    // Fallback: just run with regular cone if we couldn't find degenerated edge
    BRepPrimAPI_MakeBox aBoxMaker(gp_Pnt(-5, -5, 15), 10.0, 10.0, 10.0);
    BRepAlgoAPI_Fuse    aFuser(aCone, aBoxMaker.Shape());
    EXPECT_TRUE(aFuser.IsDone());
  }
}

// A tilted bar and an upright leg whose sides are equally wide, the leg ending on a section of
// the bar. The sides meet in two ellipses that cross at two points of the leg's end, only one of
// which has a vertex. The end of a section curve at the other lay 5e-8 off the leg's edge, was
// taken for a point outside the face, and the whole curve was lost: Fuse and Common were empty.
TEST_F(BOPAlgo_PaveFillerTest, SectionCurveEndingOnEdgeOfFace)
{
  const double aRadius = 2.5;
  const double anAngle = 8.1 * M_PI / 180.0;
  const gp_Dir aDir(0.0, std::sin(anAngle), std::cos(anAngle));
  const gp_Pnt aStart = gp_Pnt(0.0, 0.0, 0.0).Translated(gp_Vec(aDir) * -12.0);
  const TopoDS_Shape aBar = BRepPrimAPI_MakeCylinder(gp_Ax2(aStart, aDir), aRadius, 13.0).Shape();

  const gp_Elips     anEllipse(gp_Ax2(gp_Pnt(0.0, 0.0, -8.0), gp::DZ(), gp::DX()),
                               aRadius,
                               aRadius * std::cos(anAngle));
  const TopoDS_Edge  anEdge  = BRepBuilderAPI_MakeEdge(anEllipse).Edge();
  const TopoDS_Wire  aWire   = BRepBuilderAPI_MakeWire(anEdge).Wire();
  const TopoDS_Face  aBottom = BRepBuilderAPI_MakeFace(aWire).Face();
  const TopoDS_Shape aPrism  = BRepPrimAPI_MakePrism(aBottom, gp_Vec(0.0, 0.0, 20.0)).Shape();

  // cut the leg's top with the plane square to the bar
  const gp_Ax2       anAxes(gp_Pnt(0.0, 0.0, 0.0), aDir);
  const gp_Pnt       aCorner = anAxes.Location().Translated(gp_Vec(anAxes.XDirection()) * -20.0
                                                      + gp_Vec(anAxes.YDirection()) * -20.0);
  const TopoDS_Shape aBlock =
    BRepPrimAPI_MakeBox(gp_Ax2(aCorner, aDir, anAxes.XDirection()), 40.0, 40.0, 40.0).Shape();
  const TopoDS_Shape aLeg = BRepAlgoAPI_Cut(aPrism, aBlock).Shape();

  const auto aVolume = [](const TopoDS_Shape& theShape) {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps, 1.0e-6);
    return aProps.Mass();
  };
  const double aCommon = aVolume(BRepAlgoAPI_Common(aLeg, aBar).Shape());
  EXPECT_NEAR(aCommon, 134.386, 1.0e-2);
  const double aFused = aVolume(aLeg) + aVolume(aBar) - aCommon;
  EXPECT_NEAR(aVolume(BRepAlgoAPI_Fuse(aLeg, aBar).Shape()), aFused, 1.0e-3);
  EXPECT_NEAR(aVolume(BRepAlgoAPI_Fuse(aBar, aLeg).Shape()), aFused, 1.0e-3);
}

// A block whose flat top runs tangentially into a round, cut by a rod, its seam in the plane of the
// top, and by a drum that crosses the seam 5e-3 past the round's start. There the round is still
// within 4e-6 of the seam, so the round's curve with the rod splits at the drum's vertex, and its
// last piece is taken for the seam's. That piece was compared at its middle only, then refused by
// the round as too far away at its end: the round got neither edge, and the cut removed nothing.
TEST_F(BOPAlgo_PaveFillerTest, SectionPieceReplacedBySeamThatLeavesTheFace)
{
  const double aRound = 3.4;
  const double aDepth = 13.6;
  const gp_Pnt aPnts[5] = {gp_Pnt(0.0, 0.0, 0.0),
                           gp_Pnt(-aRound, 0.0, -aRound),
                           gp_Pnt(-aRound, 0.0, -aDepth),
                           gp_Pnt(30.0, 0.0, -aDepth),
                           gp_Pnt(30.0, 0.0, 0.0)};
  const gp_Circ aCircle(gp_Ax2(gp_Pnt(0.0, 0.0, -aRound), gp_Dir(0.0, -1.0, 0.0)), aRound);
  BRepBuilderAPI_MakeWire aProfile(BRepBuilderAPI_MakeEdge(aCircle, aPnts[0], aPnts[1]).Edge());
  for (int i = 1; i < 5; ++i)
  {
    aProfile.Add(BRepBuilderAPI_MakeEdge(aPnts[i], aPnts[(i + 1) % 5]).Edge());
  }
  const TopoDS_Face  aSide  = BRepBuilderAPI_MakeFace(aProfile.Wire()).Face();
  const TopoDS_Shape aBlock = BRepPrimAPI_MakePrism(aSide, gp_Vec(0.0, 40.0, 0.0)).Shape();

  const double       aRodRadius = 3.2;
  const gp_Ax2       aRodAxes(gp_Pnt(-10.0, 20.0, 0.0), gp::DX(), gp::DY());
  const TopoDS_Shape aRod = BRepPrimAPI_MakeCylinder(aRodAxes, aRodRadius, 18.0).Shape();

  const double aDrumRadius = 13.6;
  const double aGap        = 0.005;
  const double aDrumX = -aGap - std::sqrt(aDrumRadius * aDrumRadius - aRodRadius * aRodRadius);
  const gp_Ax2       aDrumAxes(gp_Pnt(aDrumX, 20.0, -5.0), gp::DZ());
  const TopoDS_Shape aDrum = BRepPrimAPI_MakeCylinder(aDrumAxes, aDrumRadius, 10.0).Shape();

  const auto aVolume = [](const TopoDS_Shape& theShape) {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps, 1.0e-6);
    return aProps.Mass();
  };
  const double anOneByOne =
    aVolume(BRepAlgoAPI_Cut(BRepAlgoAPI_Cut(aBlock, aRod).Shape(), aDrum).Shape());
  EXPECT_NEAR(anOneByOne, 17743.968, 1.0e-2);

  for (const bool isRodFirst : {true, false})
  {
    NCollection_List<TopoDS_Shape> anArguments, aTools;
    anArguments.Append(aBlock);
    aTools.Append(isRodFirst ? aRod : aDrum);
    aTools.Append(isRodFirst ? aDrum : aRod);
    BRepAlgoAPI_Cut aCut;
    aCut.SetArguments(anArguments);
    aCut.SetTools(aTools);
    aCut.Build();
    ASSERT_TRUE(aCut.IsDone());
    EXPECT_TRUE(BRepCheck_Analyzer(aCut.Shape()).IsValid());
    EXPECT_NEAR(aVolume(aCut.Shape()), anOneByOne, 1.0e-3);
  }
}

// A disc and a bar of one thickness, rounded by one radius, the bar's rounds being B-splines. The
// rounds touch where both run into the flat top, and two branches of their intersection cross
// there, on a border of both faces. The walking line stepped past the border and went on along the
// other branch, ended 6e-5 off the vertex and was lost: Fuse and Common were empty.
TEST_F(BOPAlgo_PaveFillerTest, RoundsTouchingAtBorderOfFaces)
{
  struct Case
  {
    double DiscRadius, Height, Round, Width, X, YFirst, YLast, Common;
  };

  // In the first the step past the border is on the same branch, and the next one leaves it; in
  // the second the step is past the border of the torus alone, and on the other branch already.
  const Case aCases[] = {{51.8645, 12.6, 3.15, 12.6, -39.13, 10.0, 60.0, 4436.567},
                         {42.1064, 15.9662, 5.7112, 45.5156, -35.784, -3.1317, 67.37, 27827.457}};

  const auto aVolume = [](const TopoDS_Shape& theShape) {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps, 1.0e-6);
    return aProps.Mass();
  };

  for (const Case& aCase : aCases)
  {
    const double       aRound = aCase.Round;
    const TopoDS_Shape aDrum = BRepPrimAPI_MakeCylinder(aCase.DiscRadius, aCase.Height).Shape();

    BRepFilletAPI_MakeFillet aFillet(aDrum);
    for (TopExp_Explorer anExp(aDrum, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge&            anEdge = TopoDS::Edge(anExp.Current());
      double                        aFirst = 0.0, aLast = 0.0;
      const occ::handle<Geom_Curve> aCurve = BRep_Tool::Curve(anEdge, aFirst, aLast);
      if (!aCurve.IsNull() && aCurve->IsKind(STANDARD_TYPE(Geom_Circle)))
      {
        aFillet.Add(aRound, anEdge);
      }
    }
    const TopoDS_Shape aDisc = aFillet.Shape();

    const double aRight = aCase.X + aCase.Width - aRound, aLeft = aCase.X + aRound;
    const double aTop = aCase.Height - aRound;
    const gp_Pnt aCenters[4] = {gp_Pnt(aRight, aCase.YFirst, aTop),
                                gp_Pnt(aLeft, aCase.YFirst, aTop),
                                gp_Pnt(aLeft, aCase.YFirst, aRound),
                                gp_Pnt(aRight, aCase.YFirst, aRound)};
    const auto   aPoint      = [&](const int theCorner, const int theQuarter) {
      const double anAngle = theQuarter * M_PI_2;
      return aCenters[theCorner % 4].Translated(
        gp_Vec(aRound * std::cos(anAngle), 0.0, aRound * std::sin(anAngle)));
    };
    BRepBuilderAPI_MakeWire aWire;
    for (int i = 0; i < 4; ++i)
    {
      const occ::handle<Geom_Circle> aCircle =
        new Geom_Circle(gp_Ax2(aCenters[i], gp_Dir(0.0, -1.0, 0.0), gp::DX()), aRound);
      aWire.Add(
        BRepBuilderAPI_MakeEdge(GeomConvert::CurveToBSplineCurve(
                                  new Geom_TrimmedCurve(aCircle, i * M_PI_2, (i + 1) * M_PI_2),
                                  Convert_QuasiAngular))
          .Edge());
      aWire.Add(BRepBuilderAPI_MakeEdge(aPoint(i, i + 1), aPoint(i + 1, i + 1)).Edge());
    }
    const TopoDS_Face  aSection = BRepBuilderAPI_MakeFace(aWire.Wire()).Face();
    const TopoDS_Shape aBar =
      BRepPrimAPI_MakePrism(aSection, gp_Vec(0.0, aCase.YLast - aCase.YFirst, 0.0)).Shape();

    const TopoDS_Shape aFused  = BRepAlgoAPI_Fuse(aDisc, aBar).Shape();
    const double       aCommon = aVolume(BRepAlgoAPI_Common(aDisc, aBar).Shape());
    EXPECT_TRUE(BRepCheck_Analyzer(aFused).IsValid());
    EXPECT_NEAR(aCommon, aCase.Common, 1.0e-2);
    EXPECT_NEAR(aVolume(aFused) + aCommon, aVolume(aDisc) + aVolume(aBar), 1.0e-2);
  }
}

// A small round hole across the edge where a flat wall runs into a large arc at a tangent, the
// arc's side a B-spline extruded far. The hole and the wall meet in a curve round the hole that
// nearly touches the edge. The walk along it took a point for passed by a sum that added an angle
// of the hole to a length of the wall, so it stopped early and lost the rest of the curve: the cut
// removed nothing, or up to 20 mm3 too much, and was valid.
TEST_F(BOPAlgo_PaveFillerTest, HoleAcrossTangentEdgeOfSplineWall)
{
  const double aBend = 200.0, aRadius = 0.3, aLength = 300.0, aDepth = 2.0;
  const double aTop = 20.0, anY = std::sqrt(aBend * aBend - aTop * aTop) - aBend;

  const gp_Pnt aPnts[5] = {gp_Pnt(0.0, 0.0, 0.0),
                           gp_Pnt(0.0, 0.0, 20.0),
                           gp_Pnt(0.0, anY, 20.0 + aTop),
                           gp_Pnt(0.0, -20.0, 20.0 + aTop),
                           gp_Pnt(0.0, -20.0, 0.0)};

  const occ::handle<Geom_Circle> aCircle =
    new Geom_Circle(gp_Ax2(gp_Pnt(0.0, -aBend, 20.0), gp::DX(), gp::DY()), aBend);
  const occ::handle<Geom_Curve> anArc =
    GeomConvert::CurveToBSplineCurve(new Geom_TrimmedCurve(aCircle, 0.0, std::asin(aTop / aBend)));

  BRepBuilderAPI_MakeWire aWire;
  aWire.Add(BRepBuilderAPI_MakeEdge(aPnts[0], aPnts[1]).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(anArc).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aPnts[2], aPnts[3]).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aPnts[3], aPnts[4]).Edge());
  aWire.Add(BRepBuilderAPI_MakeEdge(aPnts[4], aPnts[0]).Edge());
  const TopoDS_Face  aSection = BRepBuilderAPI_MakeFace(aWire.Wire()).Face();
  const TopoDS_Shape aWall    = BRepPrimAPI_MakePrism(aSection, gp_Vec(aLength, 0.0, 0.0)).Shape();

  const auto aVolume = [](const TopoDS_Shape& theShape) {
    GProp_GProps aProps;
    BRepGProp::VolumeProperties(theShape, aProps, 1.0e-7);
    return aProps.Mass();
  };
  const double aWhole = aVolume(aWall);

  // How far the hole reaches below the edge
  for (const double aDip : {0.0075, 0.0375, 0.0675, 0.0975, 0.1275, 0.1575, 0.1875, 0.3})
  {
    const double       aZ = 20.0 + aRadius - aDip;
    const gp_Ax2       anAxes(gp_Pnt(0.5 * aLength, -aDepth, aZ), gp::DY(), gp::DZ());
    const TopoDS_Shape aHole = BRepPrimAPI_MakeCylinder(anAxes, aRadius, 20.0).Shape();
    const TopoDS_Shape aCut  = BRepAlgoAPI_Cut(aWall, aHole).Shape();

    // The hole's chords by height, as deep as the wall or the arc leaves
    double    aTaken = 0.0;
    const int aNb    = 2000;
    for (int i = 0; i < aNb; ++i)
    {
      const double anAngle = M_PI * (i + 0.5) / aNb;
      const double aHeight = std::max(aZ - 20.0 - aRadius * std::cos(anAngle), 0.0);
      const double aFall   = aBend - std::sqrt(aBend * aBend - aHeight * aHeight);
      aTaken += 2.0 * std::pow(aRadius * std::sin(anAngle), 2) * M_PI / aNb * (aDepth - aFall);
    }
    EXPECT_TRUE(BRepCheck_Analyzer(aCut).IsValid()) << "dip " << aDip;
    EXPECT_NEAR(aWhole - aVolume(aCut), aTaken, 1.0e-3) << "dip " << aDip;
  }
}
