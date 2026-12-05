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

#include <GeomGridEval_BSplineSurface.hxx>

#include <BSplCLib.hxx>
#include <BSplCLib_CacheParams.hxx>
#include <BSplSLib.hxx>
#include <gp_Pnt.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>

namespace
{

//! Threshold for using cache vs direct evaluation.
//! For small spans (few points), direct BSplSLib evaluation is faster than building cache.
constexpr int THE_CACHE_THRESHOLD = 2;

//! Helper structure holding extracted B-spline surface data.
struct SurfaceData
{
  const NCollection_Array1<double>* UFlatKnots;
  const NCollection_Array1<double>* VFlatKnots;
  const NCollection_Array2<gp_Pnt>* Poles;
  const NCollection_Array2<double>* Weights;
  int                               UDegree;
  int                               VDegree;
  bool                              IsUPeriodic;
  bool                              IsVPeriodic;
  bool                              IsURational;
  bool                              IsVRational;
};

//! Extract surface data from geometry. Returns false if data is invalid.
bool extractSurfaceData(const occ::handle<Geom_BSplineSurface>& theGeom, SurfaceData& theData)
{
  if (theGeom.IsNull())
  {
    return false;
  }

  theData.UFlatKnots  = &theGeom->UKnotSequence();
  theData.VFlatKnots  = &theGeom->VKnotSequence();
  theData.Poles       = &theGeom->Poles();
  theData.Weights     = theGeom->Weights();
  theData.UDegree     = theGeom->UDegree();
  theData.VDegree     = theGeom->VDegree();
  theData.IsUPeriodic = theGeom->IsUPeriodic();
  theData.IsVPeriodic = theGeom->IsVPeriodic();
  theData.IsURational = theGeom->IsURational();
  theData.IsVRational = theGeom->IsVRational();
  return true;
}

//! Locate parameter and compute span index.
inline void locateSpan(double                            theParam,
                       const NCollection_Array1<double>& theFlatKnots,
                       int                               theDegree,
                       bool                              theIsPeriodic,
                       double&                           theAdjustedParam,
                       int&                              theSpanIdx)
{
  theAdjustedParam = theParam;
  BSplCLib::LocateParameter(theDegree,
                            theFlatKnots,
                            BSplCLib::NoMults(),
                            theParam,
                            theIsPeriodic,
                            theSpanIdx,
                            theAdjustedParam);
}

//! Count consecutive parameters in the same span (for cache threshold decision).
//! For non-periodic cases, uses a fast knot-boundary comparison instead of
//! calling BSplCLib::LocateParameter for every subsequent parameter.
inline int countSpanSize(const NCollection_Array1<double>& theParams,
                         const NCollection_Array1<double>& theFlatKnots,
                         int                               theDegree,
                         bool                              theIsPeriodic,
                         int                               theStartIdx,
                         int                               theTargetSpan)
{
  const int aLower = theParams.Lower();
  const int aNb    = theParams.Length();
  int       aCount = 1;

  if (!theIsPeriodic)
  {
    // Fast path: params are sorted (ascending from grid construction),
    // so just compare against the next knot boundary.
    if (theTargetSpan + 1 > theFlatKnots.Upper())
    {
      return aCount;
    }
    const double aNextKnot = theFlatKnots.Value(theTargetSpan + 1);
    for (int i = theStartIdx + 1; i < aNb; ++i)
    {
      if (theParams.Value(aLower + i) >= aNextKnot)
      {
        break;
      }
      ++aCount;
    }
    return aCount;
  }

  // Periodic fallback: span assignment requires full LocateParameter.
  for (int i = theStartIdx + 1; i < aNb; ++i)
  {
    double aParam    = theParams.Value(aLower + i);
    double aAdjusted = aParam;
    int    aSpan     = 0;
    BSplCLib::LocateParameter(theDegree,
                              theFlatKnots,
                              BSplCLib::NoMults(),
                              aParam,
                              theIsPeriodic,
                              aSpan,
                              aAdjusted);
    if (aSpan == theTargetSpan)
    {
      ++aCount;
    }
    else
    {
      break;
    }
  }
  return aCount;
}

//! Compute span local parameter coefficients (mid and half-length).
inline void computeSpanCoeffs(const NCollection_Array1<double>& theFlatKnots,
                              int                               theSpan,
                              double&                           theMid,
                              double&                           theHalfLen)
{
  const double aStart = theFlatKnots.Value(theSpan);
  theHalfLen          = 0.5 * (theFlatKnots.Value(theSpan + 1) - aStart);
  theMid              = aStart + theHalfLen;
}

//! Template helper for cached grid evaluation (D0, D1, D2).
//! @tparam ResultT result type (gp_Pnt, SurfD1, SurfD2)
//! @tparam CacheEvalF functor: (cache, localU, localV, result) -> void
//! @tparam DirectEvalF functor: (data, adjU, adjV, uSpan, vSpan, result) -> void
template <typename ResultT, typename CacheEvalF, typename DirectEvalF>
NCollection_Array2<ResultT> evaluateGridCached(const SurfaceData&                theData,
                                               const NCollection_Array1<double>& theUParams,
                                               const NCollection_Array1<double>& theVParams,
                                               CacheEvalF                        theCacheEval,
                                               DirectEvalF                       theDirectEval)
{
  const int aNbU  = theUParams.Length();
  const int aNbV  = theVParams.Length();
  const int aLowU = theUParams.Lower();
  const int aLowV = theVParams.Lower();

  NCollection_Array2<ResultT> aGrid(1, aNbU, 1, aNbV);
  occ::handle<BSplSLib_Cache> aCache = new BSplSLib_Cache(theData.UDegree,
                                                          theData.IsUPeriodic,
                                                          *theData.UFlatKnots,
                                                          theData.VDegree,
                                                          theData.IsVPeriodic,
                                                          *theData.VFlatKnots,
                                                          theData.Weights);

  // A cache holds one pair of spans, and building it is the costly part. Each U parameter's span
  // data and each run of V parameters in one span are worked out first, then the grid is filled
  // run by run, so U parameters in one span share a cache instead of building it again for each.
  // The cache is rebuilt whenever the spans it would be built for change, from the same
  // parameters as before, and its content depends only on those spans: every value is the same.
  struct ParamSpan
  {
    double Adjusted; // parameter as located in its span
    int    Span;     // span used for local coordinates
    int    SpanSize; // number of parameters counted in the span from its first one
    double Mid;      // middle of the span
    double HalfLen;  // half of the span's length
    int    CacheKey; // span the cache locates for this parameter
  };

  BSplCLib_CacheParams aCacheParamsU(theData.UDegree, theData.IsUPeriodic, *theData.UFlatKnots);
  BSplCLib_CacheParams aCacheParamsV(theData.VDegree, theData.IsVPeriodic, *theData.VFlatKnots);
  const auto cacheSpan = [](BSplCLib_CacheParams&             theParams,
                            const NCollection_Array1<double>& theFlatKnots,
                            const double                      theParam) {
    double aParam = theParams.PeriodicNormalization(theParam);
    theParams.LocateParameter(aParam, theFlatKnots);
    return theParams.SpanIndex;
  };

  // Spans of the parameters in one direction, as the row-by-row walk located them.
  const auto locateAll = [&](const NCollection_Array1<double>& theParams,
                             const NCollection_Array1<double>& theFlatKnots,
                             const int                         theDegree,
                             const bool                        theIsPeriodic,
                             NCollection_Array1<ParamSpan>&    theSpans,
                             NCollection_Array1<bool>&         theIsRunStart) {
    const int aLow      = theParams.Lower();
    int       aPrevSpan = -1;
    int       aSpanSize = 0;
    double    aMid = 0.0, aHalfLen = 1.0, aSpanEnd = 0.0;
    for (int i = 0; i < theParams.Length(); ++i)
    {
      const double aParam = theParams.Value(aLow + i);
      double       aAdj   = aParam;
      int          aSpan  = 0;
      // Skip locateSpan when parameter is still within current span.
      if (!theIsPeriodic && aPrevSpan >= 0 && aParam < aSpanEnd)
      {
        aSpan = aPrevSpan;
      }
      else
      {
        locateSpan(aParam, theFlatKnots, theDegree, theIsPeriodic, aAdj, aSpan);
      }
      theIsRunStart(i) = (aSpan != aPrevSpan);
      if (aSpan != aPrevSpan)
      {
        aPrevSpan = aSpan;
        aSpanEnd  = theFlatKnots.Value(aSpan + 1);
        aSpanSize = countSpanSize(theParams, theFlatKnots, theDegree, theIsPeriodic, i, aSpan);
        computeSpanCoeffs(theFlatKnots, aSpan, aMid, aHalfLen);
      }
      theSpans(i) = {aAdj, aSpan, aSpanSize, aMid, aHalfLen, 0};
    }
  };

  NCollection_Array1<ParamSpan> aUSpans(0, aNbU - 1), aVSpans(0, aNbV - 1);
  NCollection_Array1<bool>      aUIsRunStart(0, aNbU - 1), aVIsRunStart(0, aNbV - 1);
  locateAll(theUParams,
            *theData.UFlatKnots,
            theData.UDegree,
            theData.IsUPeriodic,
            aUSpans,
            aUIsRunStart);
  locateAll(theVParams,
            *theData.VFlatKnots,
            theData.VDegree,
            theData.IsVPeriodic,
            aVSpans,
            aVIsRunStart);
  for (int ui = 0; ui < aNbU; ++ui)
  {
    aUSpans(ui).CacheKey = cacheSpan(aCacheParamsU, *theData.UFlatKnots, aUSpans(ui).Adjusted);
  }

  int aCachedUKey = -1, aCachedVKey = -1;
  for (int aRunStart = 0; aRunStart < aNbV;)
  {
    int aRunEnd = aRunStart + 1;
    while (aRunEnd < aNbV && !aVIsRunStart(aRunEnd))
    {
      ++aRunEnd;
    }
    const ParamSpan& aRun  = aVSpans(aRunStart);
    const int        aVKey = cacheSpan(aCacheParamsV, *theData.VFlatKnots, aRun.Adjusted);

    for (int ui = 0; ui < aNbU; ++ui)
    {
      const ParamSpan& aU        = aUSpans(ui);
      const bool       aUseCache = (aU.SpanSize * aRun.SpanSize >= THE_CACHE_THRESHOLD);
      if (aUseCache && (aU.CacheKey != aCachedUKey || aVKey != aCachedVKey))
      {
        aCache->BuildCache(aU.Adjusted,
                           aRun.Adjusted,
                           *theData.UFlatKnots,
                           *theData.VFlatKnots,
                           *theData.Poles,
                           theData.Weights);
        aCachedUKey = aU.CacheKey;
        aCachedVKey = aVKey;
      }
      for (int vi = aRunStart; vi < aRunEnd; ++vi)
      {
        const ParamSpan& aV = aVSpans(vi);
        ResultT          aResult;
        if (aUseCache)
        {
          const double aLocalU = (aU.Adjusted - aU.Mid) / aU.HalfLen;
          const double aLocalV = (aV.Adjusted - aV.Mid) / aV.HalfLen;
          theCacheEval(aCache, aLocalU, aLocalV, aResult);
        }
        else
        {
          theDirectEval(theData, aU.Adjusted, aV.Adjusted, aU.Span, aV.Span, aResult);
        }
        aGrid.SetValue(ui + 1, vi + 1, aResult);
      }
    }
    aRunStart = aRunEnd;
  }

  return aGrid;
}

//! Template helper for direct-only grid evaluation (D3, DN).
//! @tparam ResultT result type
//! @tparam EvalF functor: (data, adjU, adjV, uSpan, vSpan, result) -> void
template <typename ResultT, typename EvalF>
NCollection_Array2<ResultT> evaluateGridDirect(const SurfaceData&                theData,
                                               const NCollection_Array1<double>& theUParams,
                                               const NCollection_Array1<double>& theVParams,
                                               EvalF                             theEval)
{
  const int aNbU  = theUParams.Length();
  const int aNbV  = theVParams.Length();
  const int aLowU = theUParams.Lower();
  const int aLowV = theVParams.Lower();

  NCollection_Array2<ResultT> aGrid(1, aNbU, 1, aNbV);

  int    aPrevUSpan = -1;
  double aUSpanEnd  = 0.0;

  for (int ui = 0; ui < aNbU; ++ui)
  {
    const double aU     = theUParams.Value(aLowU + ui);
    double       aAdjU  = aU;
    int          aUSpan = 0;

    if (!theData.IsUPeriodic && aPrevUSpan >= 0 && aU < aUSpanEnd)
    {
      aAdjU  = aU;
      aUSpan = aPrevUSpan;
    }
    else
    {
      locateSpan(aU, *theData.UFlatKnots, theData.UDegree, theData.IsUPeriodic, aAdjU, aUSpan);
    }
    if (aUSpan != aPrevUSpan)
    {
      aPrevUSpan = aUSpan;
      aUSpanEnd  = theData.UFlatKnots->Value(aUSpan + 1);
    }

    int    aPrevVSpan = -1;
    double aVSpanEnd  = 0.0;

    for (int vi = 0; vi < aNbV; ++vi)
    {
      const double aV     = theVParams.Value(aLowV + vi);
      double       aAdjV  = aV;
      int          aVSpan = 0;

      if (!theData.IsVPeriodic && aPrevVSpan >= 0 && aV < aVSpanEnd)
      {
        aAdjV  = aV;
        aVSpan = aPrevVSpan;
      }
      else
      {
        locateSpan(aV, *theData.VFlatKnots, theData.VDegree, theData.IsVPeriodic, aAdjV, aVSpan);
      }
      if (aVSpan != aPrevVSpan)
      {
        aPrevVSpan = aVSpan;
        aVSpanEnd  = theData.VFlatKnots->Value(aVSpan + 1);
      }

      ResultT aResult;
      theEval(theData, aAdjU, aAdjV, aUSpan, aVSpan, aResult);
      aGrid.SetValue(ui + 1, vi + 1, aResult);
    }
  }

  return aGrid;
}

} // namespace

//=================================================================================================

NCollection_Array2<gp_Pnt> GeomGridEval_BSplineSurface::EvaluateGrid(
  const NCollection_Array1<double>& theUParams,
  const NCollection_Array1<double>& theVParams) const
{
  SurfaceData aData;
  if (theUParams.IsEmpty() || theVParams.IsEmpty() || !extractSurfaceData(myGeom, aData))
  {
    return NCollection_Array2<gp_Pnt>();
  }

  return evaluateGridCached<gp_Pnt>(
    aData,
    theUParams,
    theVParams,
    // Cache evaluation
    [](const occ::handle<BSplSLib_Cache>& theCache,
       double                             theLocalU,
       double                             theLocalV,
       gp_Pnt& theResult) { theCache->D0Local(theLocalU, theLocalV, theResult); },
    // Direct evaluation
    [](const SurfaceData& theData,
       double             theU,
       double             theV,
       int                theUSpan,
       int                theVSpan,
       gp_Pnt&            theResult) {
      BSplSLib::D0(theU,
                   theV,
                   theUSpan,
                   theVSpan,
                   *theData.Poles,
                   theData.Weights,
                   *theData.UFlatKnots,
                   *theData.VFlatKnots,
                   nullptr,
                   nullptr,
                   theData.UDegree,
                   theData.VDegree,
                   theData.IsURational,
                   theData.IsVRational,
                   theData.IsUPeriodic,
                   theData.IsVPeriodic,
                   theResult);
    });
}

//=================================================================================================

NCollection_Array2<GeomGridEval::SurfD1> GeomGridEval_BSplineSurface::EvaluateGridD1(
  const NCollection_Array1<double>& theUParams,
  const NCollection_Array1<double>& theVParams) const
{
  SurfaceData aData;
  if (theUParams.IsEmpty() || theVParams.IsEmpty() || !extractSurfaceData(myGeom, aData))
  {
    return NCollection_Array2<GeomGridEval::SurfD1>();
  }

  return evaluateGridCached<GeomGridEval::SurfD1>(
    aData,
    theUParams,
    theVParams,
    // Cache evaluation
    [](const occ::handle<BSplSLib_Cache>& theCache,
       double                             theLocalU,
       double                             theLocalV,
       GeomGridEval::SurfD1&              theResult) {
      theCache->D1Local(theLocalU, theLocalV, theResult.Point, theResult.D1U, theResult.D1V);
    },
    // Direct evaluation
    [](const SurfaceData&    theData,
       double                theU,
       double                theV,
       int                   theUSpan,
       int                   theVSpan,
       GeomGridEval::SurfD1& theResult) {
      BSplSLib::D1(theU,
                   theV,
                   theUSpan,
                   theVSpan,
                   *theData.Poles,
                   theData.Weights,
                   *theData.UFlatKnots,
                   *theData.VFlatKnots,
                   nullptr,
                   nullptr,
                   theData.UDegree,
                   theData.VDegree,
                   theData.IsURational,
                   theData.IsVRational,
                   theData.IsUPeriodic,
                   theData.IsVPeriodic,
                   theResult.Point,
                   theResult.D1U,
                   theResult.D1V);
    });
}

//=================================================================================================

NCollection_Array2<GeomGridEval::SurfD2> GeomGridEval_BSplineSurface::EvaluateGridD2(
  const NCollection_Array1<double>& theUParams,
  const NCollection_Array1<double>& theVParams) const
{
  SurfaceData aData;
  if (theUParams.IsEmpty() || theVParams.IsEmpty() || !extractSurfaceData(myGeom, aData))
  {
    return NCollection_Array2<GeomGridEval::SurfD2>();
  }

  return evaluateGridCached<GeomGridEval::SurfD2>(
    aData,
    theUParams,
    theVParams,
    // Cache evaluation
    [](const occ::handle<BSplSLib_Cache>& theCache,
       double                             theLocalU,
       double                             theLocalV,
       GeomGridEval::SurfD2&              theResult) {
      theCache->D2Local(theLocalU,
                        theLocalV,
                        theResult.Point,
                        theResult.D1U,
                        theResult.D1V,
                        theResult.D2U,
                        theResult.D2V,
                        theResult.D2UV);
    },
    // Direct evaluation
    [](const SurfaceData&    theData,
       double                theU,
       double                theV,
       int                   theUSpan,
       int                   theVSpan,
       GeomGridEval::SurfD2& theResult) {
      BSplSLib::D2(theU,
                   theV,
                   theUSpan,
                   theVSpan,
                   *theData.Poles,
                   theData.Weights,
                   *theData.UFlatKnots,
                   *theData.VFlatKnots,
                   nullptr,
                   nullptr,
                   theData.UDegree,
                   theData.VDegree,
                   theData.IsURational,
                   theData.IsVRational,
                   theData.IsUPeriodic,
                   theData.IsVPeriodic,
                   theResult.Point,
                   theResult.D1U,
                   theResult.D1V,
                   theResult.D2U,
                   theResult.D2V,
                   theResult.D2UV);
    });
}

//=================================================================================================

NCollection_Array2<GeomGridEval::SurfD3> GeomGridEval_BSplineSurface::EvaluateGridD3(
  const NCollection_Array1<double>& theUParams,
  const NCollection_Array1<double>& theVParams) const
{
  SurfaceData aData;
  if (theUParams.IsEmpty() || theVParams.IsEmpty() || !extractSurfaceData(myGeom, aData))
  {
    return NCollection_Array2<GeomGridEval::SurfD3>();
  }

  return evaluateGridDirect<GeomGridEval::SurfD3>(aData,
                                                  theUParams,
                                                  theVParams,
                                                  [](const SurfaceData&    theData,
                                                     double                theU,
                                                     double                theV,
                                                     int                   theUSpan,
                                                     int                   theVSpan,
                                                     GeomGridEval::SurfD3& theResult) {
                                                    gp_Vec aD1U, aD1V, aD2U, aD2V, aD2UV;
                                                    BSplSLib::D3(theU,
                                                                 theV,
                                                                 theUSpan,
                                                                 theVSpan,
                                                                 *theData.Poles,
                                                                 theData.Weights,
                                                                 *theData.UFlatKnots,
                                                                 *theData.VFlatKnots,
                                                                 nullptr,
                                                                 nullptr,
                                                                 theData.UDegree,
                                                                 theData.VDegree,
                                                                 theData.IsURational,
                                                                 theData.IsVRational,
                                                                 theData.IsUPeriodic,
                                                                 theData.IsVPeriodic,
                                                                 theResult.Point,
                                                                 aD1U,
                                                                 aD1V,
                                                                 aD2U,
                                                                 aD2V,
                                                                 aD2UV,
                                                                 theResult.D3U,
                                                                 theResult.D3V,
                                                                 theResult.D3UUV,
                                                                 theResult.D3UVV);
                                                    theResult.D1U  = aD1U;
                                                    theResult.D1V  = aD1V;
                                                    theResult.D2U  = aD2U;
                                                    theResult.D2V  = aD2V;
                                                    theResult.D2UV = aD2UV;
                                                  });
}

//=================================================================================================

NCollection_Array2<gp_Vec> GeomGridEval_BSplineSurface::EvaluateGridDN(
  const NCollection_Array1<double>& theUParams,
  const NCollection_Array1<double>& theVParams,
  int                               theNU,
  int                               theNV) const
{
  SurfaceData aData;
  if (theUParams.IsEmpty() || theVParams.IsEmpty() || theNU < 0 || theNV < 0 || (theNU + theNV) < 1
      || !extractSurfaceData(myGeom, aData))
  {
    return NCollection_Array2<gp_Vec>();
  }

  const int aNbU = theUParams.Length();
  const int aNbV = theVParams.Length();

  // Derivatives beyond degree are zero
  if (theNU > aData.UDegree || theNV > aData.VDegree)
  {
    NCollection_Array2<gp_Vec> aGrid(1, aNbU, 1, aNbV);
    const gp_Vec               aZero(0.0, 0.0, 0.0);
    for (int i = 1; i <= aNbU; ++i)
    {
      for (int j = 1; j <= aNbV; ++j)
      {
        aGrid.SetValue(i, j, aZero);
      }
    }
    return aGrid;
  }

  return evaluateGridDirect<gp_Vec>(aData,
                                    theUParams,
                                    theVParams,
                                    [theNU, theNV](const SurfaceData& theData,
                                                   double             theU,
                                                   double             theV,
                                                   int                theUSpan,
                                                   int                theVSpan,
                                                   gp_Vec&            theResult) {
                                      BSplSLib::DN(theU,
                                                   theV,
                                                   theNU,
                                                   theNV,
                                                   theUSpan,
                                                   theVSpan,
                                                   *theData.Poles,
                                                   theData.Weights,
                                                   *theData.UFlatKnots,
                                                   *theData.VFlatKnots,
                                                   nullptr,
                                                   nullptr,
                                                   theData.UDegree,
                                                   theData.VDegree,
                                                   theData.IsURational,
                                                   theData.IsVRational,
                                                   theData.IsUPeriodic,
                                                   theData.IsVPeriodic,
                                                   theResult);
                                    });
}
