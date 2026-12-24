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

#include <Bnd_Box.hxx>
#include <BndLib_Add3dCurve.hxx>
#include <BndLib_AddSurface.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <Geom_Surface.hxx>
#include <Poly_Polygon3D.hxx>
#include <Poly_PolygonOnTriangulation.hxx>
#include <Poly_Triangulation.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Standard_Integer.hxx>
#include <NCollection_HArray1.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shape.hxx>
#include <Adaptor3d_Curve.hxx>
#include <Adaptor3d_Surface.hxx>
#include <BRepTools.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_BezierSurface.hxx>
#include <Bnd_Box2d.hxx>
#include <BndLib_Add2dCurve.hxx>
#include <BRepTopAdaptor_FClass2d.hxx>
#include <ElCLib.hxx>

#include <algorithm>
#include <cmath>
//
static bool CanUseEdges(const Adaptor3d_Surface& BS);
//
static void FindExactUVBounds(const TopoDS_Face& F,
                              double&            umin,
                              double&            umax,
                              double&            vmin,
                              double&            vmax,
                              const double       Tol,
                              bool&              isNaturalRestriction);
//
static void AdjustFaceBox(const BRepAdaptor_Surface& BS,
                          const double               umin,
                          const double               umax,
                          const double               vmin,
                          const double               vmax,
                          Bnd_Box&                   FaceBox,
                          const Bnd_Box&             EdgeBox,
                          const double               Tol);

//
//=================================================================================================

void BRepBndLib::Add(const TopoDS_Shape& S, Bnd_Box& B, bool useTriangulation)
{
  TopExp_Explorer ex;

  // Add the faces
  BRepAdaptor_Surface BS;
  TopLoc_Location     l, aDummyLoc;
  int                 i, nbNodes;
  BRepAdaptor_Curve   BC;

  for (ex.Init(S, TopAbs_FACE); ex.More(); ex.Next())
  {
    const TopoDS_Face&                     F  = TopoDS::Face(ex.Current());
    const occ::handle<Poly_Triangulation>& T  = BRep_Tool::Triangulation(F, l);
    const occ::handle<Geom_Surface>&       GS = BRep_Tool::Surface(F, aDummyLoc);
    if ((useTriangulation || GS.IsNull()) && !T.IsNull() && T->MinMax(B, l))
    {
      //       B.Enlarge(T->Deflection());
      B.Enlarge(T->Deflection() + BRep_Tool::Tolerance(F));
    }
    else
    {
      if (!GS.IsNull())
      {
        BS.Initialize(F, false);
        if (BS.GetType() != GeomAbs_Plane)
        {
          BS.Initialize(F);
          BndLib_AddSurface::Add(BS, BRep_Tool::Tolerance(F), B);
        }
        else
        {
          // on travaille directement sur les courbes 3d.
          TopExp_Explorer ex2(F, TopAbs_EDGE);
          if (!ex2.More())
          {
            BS.Initialize(F);
            BndLib_AddSurface::Add(BS, BRep_Tool::Tolerance(F), B);
          }
          else
          {
            for (; ex2.More(); ex2.Next())
            {
              const TopoDS_Edge& anEdge = TopoDS::Edge(ex2.Current());
              if (BRep_Tool::IsGeometric(anEdge))
              {
                BC.Initialize(anEdge);
                BndLib_Add3dCurve::Add(BC, BRep_Tool::Tolerance(anEdge), B);
              }
            }
            B.Enlarge(BRep_Tool::Tolerance(F));
          }
        }
      }
    }
  }

  // Add the edges not in faces
  occ::handle<NCollection_HArray1<int>>    HIndices;
  occ::handle<Poly_PolygonOnTriangulation> Poly;
  occ::handle<Poly_Triangulation>          T;
  for (ex.Init(S, TopAbs_EDGE, TopAbs_FACE); ex.More(); ex.Next())
  {
    const TopoDS_Edge& E = TopoDS::Edge(ex.Current());

    if (!useTriangulation && BRep_Tool::IsGeometric(E))
    {
      BC.Initialize(E);
      BndLib_Add3dCurve::Add(BC, BRep_Tool::Tolerance(E), B);
      continue;
    }

    occ::handle<Poly_Polygon3D> P3d = BRep_Tool::Polygon3D(E, l);
    if (!P3d.IsNull() && P3d->NbNodes() > 0)
    {
      const NCollection_Array1<gp_Pnt>& Nodes = P3d->Nodes();
      nbNodes                                 = P3d->NbNodes();
      for (i = 1; i <= nbNodes; i++)
      {
        if (l.IsIdentity())
        {
          B.Add(Nodes[i]);
        }
        else
        {
          B.Add(Nodes[i].Transformed(l));
        }
      }
      //       B.Enlarge(P3d->Deflection());
      B.Enlarge(P3d->Deflection() + BRep_Tool::Tolerance(E));
    }
    else
    {
      BRep_Tool::PolygonOnTriangulation(E, Poly, T, l);
      if (!Poly.IsNull() && !T.IsNull() && T->NbNodes() > 0)
      {
        const NCollection_Array1<int>& Indices = Poly->Nodes();
        nbNodes                                = Indices.Length();
        if (l.IsIdentity())
        {
          for (i = 1; i <= nbNodes; i++)
          {
            B.Add(T->Node(Indices[i]));
          }
        }
        else
        {
          for (i = 1; i <= nbNodes; i++)
          {
            B.Add(T->Node(Indices[i]).Transformed(l));
          }
        }
        // 	B.Enlarge(T->Deflection());
        B.Enlarge(Poly->Deflection() + BRep_Tool::Tolerance(E));
      }
      else
      {
        if (BRep_Tool::IsGeometric(E))
        {
          BC.Initialize(E);
          BndLib_Add3dCurve::Add(BC, BRep_Tool::Tolerance(E), B);
        }
      }
    }
  }

  // Add the vertices not in edges

  for (ex.Init(S, TopAbs_VERTEX, TopAbs_EDGE); ex.More(); ex.Next())
  {
    B.Add(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())));
    B.Enlarge(BRep_Tool::Tolerance(TopoDS::Vertex(ex.Current())));
  }
}

//=======================================================================
// function : AddClose
// purpose  : Add a precise shape bounding to a box
//=======================================================================

void BRepBndLib::AddClose(const TopoDS_Shape& S, Bnd_Box& B)
{
  TopExp_Explorer ex;

  // No faces

  // Add the edges

  BRepAdaptor_Curve BC;

  for (ex.Init(S, TopAbs_EDGE); ex.More(); ex.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(ex.Current());
    if (BRep_Tool::IsGeometric(anEdge))
    {
      BC.Initialize(anEdge);
      BndLib_Add3dCurve::Add(BC, 0., B);
    }
  }

  // Add the vertices not in edges

  for (ex.Init(S, TopAbs_VERTEX, TopAbs_EDGE); ex.More(); ex.Next())
  {
    B.Add(BRep_Tool::Pnt(TopoDS::Vertex(ex.Current())));
  }
}

//=================================================================================================

void BRepBndLib::AddOptimal(const TopoDS_Shape& S,
                            Bnd_Box&            B,
                            const bool          useTriangulation,
                            const bool          useShapeTolerance)
{
  TopExp_Explorer ex;

  // Add the faces
  BRepAdaptor_Surface             BS;
  occ::handle<Poly_Triangulation> T;
  TopLoc_Location                 l;
  int                             i, nbNodes;
  BRepAdaptor_Curve               BC;

  for (ex.Init(S, TopAbs_FACE); ex.More(); ex.Next())
  {
    const TopoDS_Face& F = TopoDS::Face(ex.Current());
    T                    = BRep_Tool::Triangulation(F, l);
    Bnd_Box aLocBox;
    if (useTriangulation && !T.IsNull() && T->MinMax(aLocBox, l))
    {
      //       B.Enlarge(T->Deflection());
      aLocBox.Enlarge(T->Deflection() + BRep_Tool::Tolerance(F));
      double xmin, ymin, zmin, xmax, ymax, zmax;
      aLocBox.Get(xmin, ymin, zmin, xmax, ymax, zmax);
      B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
    }
    else
    {
      const occ::handle<Geom_Surface>& GS = BRep_Tool::Surface(F, l);
      if (!GS.IsNull())
      {
        BS.Initialize(F, false);
        if (CanUseEdges(BS))
        {
          TopExp_Explorer ex2(F, TopAbs_EDGE);
          if (!ex2.More())
          {
            BS.Initialize(F);
            double Tol = useShapeTolerance ? BRep_Tool::Tolerance(F) : 0.;
            BndLib_AddSurface::AddOptimal(BS, Tol, aLocBox);
          }
          else
          {
            double Tol;
            for (; ex2.More(); ex2.Next())
            {
              Bnd_Box            anEBox;
              const TopoDS_Edge& anE = TopoDS::Edge(ex2.Current());
              if (BRep_Tool::Degenerated(anE) || !BRep_Tool::IsGeometric(anE))
              {
                continue;
              }
              BC.Initialize(anE);
              Tol = useShapeTolerance ? BRep_Tool::Tolerance(anE) : 0.;
              BndLib_Add3dCurve::AddOptimal(BC, Tol, anEBox);
              aLocBox.Add(anEBox);
            }
          }
        }
        else
        {
          double umin, umax, vmin, vmax;
          bool   isNaturalRestriction = false;
          double Tol                  = useShapeTolerance ? BRep_Tool::Tolerance(F) : 0.;
          FindExactUVBounds(F, umin, umax, vmin, vmax, Tol, isNaturalRestriction);
          BndLib_AddSurface::AddOptimal(BS, umin, umax, vmin, vmax, Tol, aLocBox);
          //
          if (!isNaturalRestriction)
          {
            TopExp_Explorer ex2(F, TopAbs_EDGE);
            Bnd_Box         EBox;
            for (; ex2.More(); ex2.Next())
            {
              Bnd_Box            anEBox;
              const TopoDS_Edge& anE = TopoDS::Edge(ex2.Current());
              if (BRep_Tool::Degenerated(anE) || !BRep_Tool::IsGeometric(anE))
              {
                continue;
              }
              BC.Initialize(anE);
              Tol = useShapeTolerance ? BRep_Tool::Tolerance(anE) : 0.;
              BndLib_Add3dCurve::AddOptimal(BC, Tol, anEBox);
              EBox.Add(anEBox);
            }
            Tol = useShapeTolerance ? BRep_Tool::Tolerance(F) : 0.;
            AdjustFaceBox(BS, umin, umax, vmin, vmax, aLocBox, EBox, Tol);
          }
        }

        if (!aLocBox.IsVoid())
        {
          double xmin, ymin, zmin, xmax, ymax, zmax;
          aLocBox.Get(xmin, ymin, zmin, xmax, ymax, zmax);
          B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
        }
      }
    }
  }

  // Add the edges not in faces
  occ::handle<NCollection_HArray1<int>>    HIndices;
  occ::handle<Poly_PolygonOnTriangulation> Poly;

  for (ex.Init(S, TopAbs_EDGE, TopAbs_FACE); ex.More(); ex.Next())
  {
    const TopoDS_Edge&          E = TopoDS::Edge(ex.Current());
    Bnd_Box                     aLocBox;
    occ::handle<Poly_Polygon3D> P3d = BRep_Tool::Polygon3D(E, l);
    if (useTriangulation && !P3d.IsNull() && P3d->NbNodes() > 0)
    {
      const NCollection_Array1<gp_Pnt>& Nodes = P3d->Nodes();
      nbNodes                                 = P3d->NbNodes();
      for (i = 1; i <= nbNodes; i++)
      {
        if (l.IsIdentity())
        {
          aLocBox.Add(Nodes[i]);
        }
        else
        {
          aLocBox.Add(Nodes[i].Transformed(l));
        }
      }
      double Tol = useShapeTolerance ? BRep_Tool::Tolerance(E) : 0.;
      aLocBox.Enlarge(P3d->Deflection() + Tol);
    }
    else
    {
      BRep_Tool::PolygonOnTriangulation(E, Poly, T, l);
      if (useTriangulation && !Poly.IsNull() && !T.IsNull() && T->NbNodes() > 0)
      {
        const NCollection_Array1<int>& Indices = Poly->Nodes();
        nbNodes                                = Indices.Length();
        for (i = 1; i <= nbNodes; i++)
        {
          if (l.IsIdentity())
          {
            aLocBox.Add(T->Node(Indices[i]));
          }
          else
          {
            aLocBox.Add(T->Node(Indices[i]).Transformed(l));
          }
        }
        double Tol = useShapeTolerance ? BRep_Tool::Tolerance(E) : 0.;
        aLocBox.Enlarge(Poly->Deflection() + Tol);
      }
      else
      {
        if (BRep_Tool::IsGeometric(E))
        {
          BC.Initialize(E);
          double Tol = useShapeTolerance ? BRep_Tool::Tolerance(E) : 0.;
          BndLib_Add3dCurve::AddOptimal(BC, Tol, aLocBox);
        }
      }
    }
    if (!aLocBox.IsVoid())
    {
      double xmin, ymin, zmin, xmax, ymax, zmax;
      aLocBox.Get(xmin, ymin, zmin, xmax, ymax, zmax);
      B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
    }
  }

  // Add the vertices not in edges

  for (ex.Init(S, TopAbs_VERTEX, TopAbs_EDGE); ex.More(); ex.Next())
  {
    Bnd_Box              aLocBox;
    const TopoDS_Vertex& aV = TopoDS::Vertex(ex.Current());
    aLocBox.Add(BRep_Tool::Pnt(aV));
    double Tol = useShapeTolerance ? BRep_Tool::Tolerance(aV) : 0.;
    aLocBox.Enlarge(Tol);
    double xmin, ymin, zmin, xmax, ymax, zmax;
    aLocBox.Get(xmin, ymin, zmin, xmax, ymax, zmax);
    B.Update(xmin, ymin, zmin, xmax, ymax, zmax);
  }
}

//=======================================================================
// function : CanUseEdges
// purpose  : Define is it possible using only edges bnd boxes
//           to get face bnd box
//=======================================================================
bool CanUseEdges(const Adaptor3d_Surface& BS)
{
  GeomAbs_SurfaceType aST = BS.GetType();
  if (aST == GeomAbs_Plane || aST == GeomAbs_Cylinder || aST == GeomAbs_Cone
      || aST == GeomAbs_SurfaceOfExtrusion)
  {
    return true;
  }
  else if (aST == GeomAbs_SurfaceOfRevolution)
  {
    const occ::handle<Adaptor3d_Curve>& aBC = BS.BasisCurve();
    return aBC->GetType() == GeomAbs_Line;
  }
  else if (aST == GeomAbs_OffsetSurface)
  {
    const occ::handle<Adaptor3d_Surface>& aS = BS.BasisSurface();
    return CanUseEdges(*aS);
  }
  else if (aST == GeomAbs_BSplineSurface)
  {
    occ::handle<Geom_BSplineSurface> aBSpl = BS.BSpline();
    return (aBSpl->UDegree() == 1 && aBSpl->NbUKnots() == 2)
           || (aBSpl->VDegree() == 1 && aBSpl->NbVKnots() == 2);
  }
  else if (aST == GeomAbs_BezierSurface)
  {
    occ::handle<Geom_BezierSurface> aBz = BS.Bezier();
    return (aBz->UDegree() == 1) || (aBz->VDegree() == 1);
  }
  return false;
}

//=================================================================================================

void FindExactUVBounds(const TopoDS_Face& FF,
                       double&            umin,
                       double&            umax,
                       double&            vmin,
                       double&            vmax,
                       const double       Tol,
                       bool&              isNaturalRestriction)
{
  TopoDS_Face F = FF;
  F.Orientation(TopAbs_FORWARD);
  TopExp_Explorer ex(F, TopAbs_EDGE);
  //
  // Check Natural restriction
  isNaturalRestriction = BRep_Tool::NaturalRestriction(F); // Can we trust this flag?
  BRepAdaptor_Surface aBAS(F, false);
  if (!isNaturalRestriction)
  {
    // Check by comparing pcurves and surface boundaries
    umin                 = aBAS.FirstUParameter();
    umax                 = aBAS.LastUParameter();
    vmin                 = aBAS.FirstVParameter();
    vmax                 = aBAS.LastVParameter();
    bool     isUperiodic = aBAS.IsUPeriodic(), isVperiodic = aBAS.IsVPeriodic();
    double   aT1, aT2;
    double   TolU = std::max(aBAS.UResolution(Tol), Precision::PConfusion());
    double   TolV = std::max(aBAS.VResolution(Tol), Precision::PConfusion());
    int      Nu = 0, Nv = 0, NbEdges = 0;
    gp_Vec2d Du(1, 0), Dv(0, 1);
    gp_Pnt2d aP;
    gp_Vec2d aV;
    for (; ex.More(); ex.Next())
    {
      NbEdges++;
      if (NbEdges > 4)
      {
        break;
      }
      const TopoDS_Edge&              aE   = TopoDS::Edge(ex.Current());
      const occ::handle<Geom2d_Curve> aC2D = BRep_Tool::CurveOnSurface(aE, F, aT1, aT2);
      if (aC2D.IsNull())
      {
        break;
      }
      //
      aC2D->D1((aT1 + aT2) / 2., aP, aV);
      double magn = aV.SquareMagnitude();
      if (magn < gp::Resolution())
      {
        break;
      }
      else
      {
        aV /= std::sqrt(magn);
      }
      double u = aP.X(), v = aP.Y();
      if (isUperiodic)
      {
        ElCLib::InPeriod(u, umin, umax);
      }
      if (isVperiodic)
      {
        ElCLib::InPeriod(v, vmin, vmax);
      }
      //
      if (std::abs(u - umin) <= TolU || std::abs(u - umax) <= TolU)
      {
        double d = Dv * aV;
        if (1. - std::abs(d) <= Precision::PConfusion())
        {
          Nu++;
          if (Nu > 2)
          {
            break;
          }
        }
        else
        {
          break;
        }
      }
      else if (std::abs(v - vmin) <= TolV || std::abs(v - vmax) <= TolV)
      {
        double d = Du * aV;
        if (1. - std::abs(d) <= Precision::PConfusion())
        {
          Nv++;
          if (Nv > 2)
          {
            break;
          }
        }
        else
        {
          break;
        }
      }
      else
      {
        break;
      }
    }
    if (Nu == 2 && Nv == 2)
    {
      isNaturalRestriction = true;
    }
  }
  //
  if (isNaturalRestriction)
  {
    umin = aBAS.FirstUParameter();
    umax = aBAS.LastUParameter();
    vmin = aBAS.FirstVParameter();
    vmax = aBAS.LastVParameter();
    return;
  }

  // fill box for the given face
  double    aT1, aT2;
  double    TolU  = std::max(aBAS.UResolution(Tol), Precision::PConfusion());
  double    TolV  = std::max(aBAS.VResolution(Tol), Precision::PConfusion());
  double    TolUV = std::max(TolU, TolV);
  Bnd_Box2d aBox;
  ex.Init(F, TopAbs_EDGE);
  for (; ex.More(); ex.Next())
  {
    const TopoDS_Edge&              aE   = TopoDS::Edge(ex.Current());
    const occ::handle<Geom2d_Curve> aC2D = BRep_Tool::CurveOnSurface(aE, F, aT1, aT2);
    if (aC2D.IsNull())
    {
      continue;
    }
    //
    BndLib_Add2dCurve::AddOptimal(aC2D, aT1, aT2, TolUV, aBox);
    //
  }

  // In some cases no edges are found
  if (!aBox.IsVoid())
  {
    aBox.Get(umin, vmin, umax, vmax);
  }

  //
  TopLoc_Location           aLoc;
  occ::handle<Geom_Surface> aS = BRep_Tool::Surface(FF, aLoc);
  double                    aUmin, aUmax, aVmin, aVmax;
  aS->Bounds(aUmin, aUmax, aVmin, aVmax);
  if (!aS->IsUPeriodic())
  {
    umin = std::max(aUmin, umin);
    umax = std::min(aUmax, umax);
  }
  else
  {
    if (umax - umin > aS->UPeriod())
    {
      double delta = umax - umin - aS->UPeriod();
      umin += delta / 2.;
      umax -= delta / 2;
    }
  }
  //
  if (!aS->IsVPeriodic())
  {
    vmin = std::max(aVmin, vmin);
    vmax = std::min(aVmax, vmax);
  }
  else
  {
    if (vmax - vmin > aS->VPeriod())
    {
      double delta = vmax - vmin - aS->VPeriod();
      vmin += delta / 2.;
      vmax -= delta / 2;
    }
  }
}

//=================================================================================================

//! Climbs from a point of a surface to a local extreme of one coordinate: a maximum, or with
//! theSign -1 a minimum. The point stays in the range given, so where the extreme lies on the
//! range's border, the climb goes on along it.
//! @return the coordinate there, times theSign
double ClimbToExtreme(const Adaptor3d_Surface& theSurf,
                      const int                theCoord,
                      const double             theSign,
                      const double             theUMin,
                      const double             theUMax,
                      const double             theVMin,
                      const double             theVMax,
                      double&                  theU,
                      double&                  theV)
{
  const double aDU    = theUMax - theUMin;
  const double aDV    = theVMax - theVMin;
  double       aValue = theSign * theSurf.Value(theU, theV).Coord(theCoord);
  // Newton's steps, damped until they climb
  double aDamp = 1.e-6;
  for (int anIter = 0; anIter < 100 && aDamp < 1.e12; ++anIter)
  {
    gp_Pnt aP;
    gp_Vec aD1U, aD1V, aD2U, aD2V, aD2UV;
    theSurf.D2(theU, theV, aP, aD1U, aD1V, aD2U, aD2V, aD2UV);
    // In units of the range
    const double aGU  = theSign * aD1U.Coord(theCoord) * aDU;
    const double aGV  = theSign * aD1V.Coord(theCoord) * aDV;
    double       aHUU = -theSign * aD2U.Coord(theCoord) * aDU * aDU;
    double       aHVV = -theSign * aD2V.Coord(theCoord) * aDV * aDV;
    double       aHUV = -theSign * aD2UV.Coord(theCoord) * aDU * aDV;
    // A parameter on its border that would leave the range stays there
    const bool isFixedU = (theU <= theUMin && aGU <= 0.) || (theU >= theUMax && aGU >= 0.);
    const bool isFixedV = (theV <= theVMin && aGV <= 0.) || (theV >= theVMax && aGV >= 0.);
    if (isFixedU && isFixedV)
    {
      break;
    }
    const double aScale =
      std::max({isFixedU ? 0. : std::abs(aHUU), isFixedV ? 0. : std::abs(aHVV), 1.e-12});
    aHUV = isFixedU || isFixedV ? 0. : aHUV;
    aHUU += aDamp * std::max(aScale, std::abs(aHUV));
    aHVV += aDamp * std::max(aScale, std::abs(aHUV));
    const double aDet = aHUU * aHVV - aHUV * aHUV;
    if ((!isFixedU && aHUU <= 0.) || (!isFixedV && aHVV <= 0.)
        || (!isFixedU && !isFixedV && aDet <= 0.))
    {
      aDamp *= 10.;
      continue;
    }

    double aStepU = 0., aStepV = 0.;
    if (isFixedU)
    {
      aStepV = aGV / aHVV;
    }
    else if (isFixedV)
    {
      aStepU = aGU / aHUU;
    }
    else
    {
      aStepU = (aHVV * aGU - aHUV * aGV) / aDet;
      aStepV = (aHUU * aGV - aHUV * aGU) / aDet;
    }
    const double aNewU     = std::clamp(theU + aDU * aStepU, theUMin, theUMax);
    const double aNewV     = std::clamp(theV + aDV * aStepV, theVMin, theVMax);
    const double aNewValue = theSign * theSurf.Value(aNewU, aNewV).Coord(theCoord);
    if (aNewValue <= aValue)
    {
      aDamp *= 10.;
      continue;
    }
    const bool isSmall = aNewValue - aValue < 1.e-3 * Precision::Confusion();
    theU               = aNewU;
    theV               = aNewV;
    aValue             = aNewValue;
    aDamp              = std::max(aDamp / 10., 1.e-9);
    if (isSmall)
    {
      break;
    }
  }
  return aValue;
}

//
//=================================================================================================

void AdjustFaceBox(const BRepAdaptor_Surface& BS,
                   const double               umin,
                   const double               umax,
                   const double               vmin,
                   const double               vmax,
                   Bnd_Box&                   FaceBox,
                   const Bnd_Box&             EdgeBox,
                   const double               Tol)
{
  if (EdgeBox.IsVoid())
  {
    return;
  }
  if (FaceBox.IsVoid())
  {
    FaceBox = EdgeBox;
    return;
  }

  double exmin, eymin, ezmin, exmax, eymax, ezmax;
  //
  EdgeBox.Get(exmin, eymin, ezmin, exmax, eymax, ezmax);
  //
  double                  TolU = std::max(BS.UResolution(Tol), Precision::PConfusion());
  double                  TolV = std::max(BS.VResolution(Tol), Precision::PConfusion());
  BRepTopAdaptor_FClass2d FClass(BS.Face(), std::max(TolU, TolV));
  //
  // The edges' box is what the face reaches at least. Off its edges, a face reaches its extreme
  // of a coordinate where both derivatives of the coordinate vanish, or on a crease of the
  // surface. So the surface is cut into its smooth patches, every local extreme of a grid over
  // each is refined within the patch, and it counts if it lies in the face, whatever the surface
  // does outside the face. The surface's box isn't taken for a bound: it can miss a crease.
  if (umax - umin < Precision::PConfusion() || vmax - vmin < Precision::PConfusion())
  {
    return;
  }
  double aSide[6] = {exmin, eymin, ezmin, exmax, eymax, ezmax};

  const occ::handle<Adaptor3d_Surface> aSurf =
    BS.UTrim(umin, umax, Precision::PConfusion())->VTrim(vmin, vmax, Precision::PConfusion());
  const int                  aNbPatchesU = aSurf->NbUIntervals(GeomAbs_C1);
  const int                  aNbPatchesV = aSurf->NbVIntervals(GeomAbs_C1);
  NCollection_Array1<double> aPatchesU(1, aNbPatchesU + 1), aPatchesV(1, aNbPatchesV + 1);
  aSurf->UIntervals(aPatchesU, GeomAbs_C1);
  aSurf->VIntervals(aPatchesV, GeomAbs_C1);

  const bool isBSpline  = BS.GetType() == GeomAbs_BSplineSurface;
  const auto aNbSamples = [](const int theNbPatches, const int theNbSpans, const int theDegree) {
    return std::clamp(2 * (theDegree + 1) * theNbSpans, std::max(32 / theNbPatches, 8), 100);
  };
  for (int iPatchU = 1; iPatchU <= aNbPatchesU; ++iPatchU)
  {
    const double                         aU1 = aPatchesU(iPatchU), aU2 = aPatchesU(iPatchU + 1);
    const occ::handle<Adaptor3d_Surface> aStrip = aSurf->UTrim(aU1, aU2, Precision::PConfusion());
    const int                            aNbU   = isBSpline
                                                    ? aNbSamples(aNbPatchesU, aStrip->NbUIntervals(GeomAbs_CN), BS.UDegree())
                                                    : aNbSamples(aNbPatchesU, 0, 0);
    const double                         aDU    = (aU2 - aU1) / aNbU;
    for (int iPatchV = 1; iPatchV <= aNbPatchesV; ++iPatchV)
    {
      const double                         aV1 = aPatchesV(iPatchV), aV2 = aPatchesV(iPatchV + 1);
      const occ::handle<Adaptor3d_Surface> aPatch =
        aStrip->VTrim(aV1, aV2, Precision::PConfusion());
      const int    aNbV = isBSpline
                            ? aNbSamples(aNbPatchesV, aPatch->NbVIntervals(GeomAbs_CN), BS.VDegree())
                            : aNbSamples(aNbPatchesV, 0, 0);
      const double aDV  = (aV2 - aV1) / aNbV;

      NCollection_Array2<gp_Pnt> aGrid(0, aNbU, 0, aNbV);
      for (int i = 0; i <= aNbU; ++i)
      {
        for (int j = 0; j <= aNbV; ++j)
        {
          aGrid(i, j) = aPatch->Value(aU1 + i * aDU, aV1 + j * aDV);
        }
      }

      for (int k = 0; k < 6; ++k)
      {
        const int    aCoord  = k % 3 + 1;
        const double aSign   = k < 3 ? -1. : 1.;
        const auto   isLocal = [&](const int theI, const int theJ) {
          for (int i = std::max(theI - 1, 0); i <= std::min(theI + 1, aNbU); ++i)
          {
            for (int j = std::max(theJ - 1, 0); j <= std::min(theJ + 1, aNbV); ++j)
            {
              if (aSign * aGrid(i, j).Coord(aCoord) > aSign * aGrid(theI, theJ).Coord(aCoord))
              {
                return false;
              }
            }
          }
          return true;
        };
        for (int i = 0; i <= aNbU; ++i)
        {
          for (int j = 0; j <= aNbV; ++j)
          {
            if (!isLocal(i, j))
            {
              continue;
            }
            // Refined in the cells round it
            double       aU = aU1 + i * aDU, aV = aV1 + j * aDV;
            const double aValue = ClimbToExtreme(*aPatch,
                                                 aCoord,
                                                 aSign,
                                                 std::max(aU - aDU, aU1),
                                                 std::min(aU + aDU, aU2),
                                                 std::max(aV - aDV, aV1),
                                                 std::min(aV + aDV, aV2),
                                                 aU,
                                                 aV)
                                  + Tol;
            if (aValue > aSign * aSide[k] && FClass.Perform(gp_Pnt2d(aU, aV)) != TopAbs_OUT)
            {
              aSide[k] = aSign * aValue;
            }
          }
        }
      }
    }
  }
  FaceBox.SetVoid();
  FaceBox.Update(aSide[0], aSide[1], aSide[2], aSide[3], aSide[4], aSide[5]);
}
