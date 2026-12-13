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

#ifndef _IntCurveSurface_PolyhedronCache_HeaderFile
#define _IntCurveSurface_PolyhedronCache_HeaderFile

#include <IntCurveSurface_ThePolyhedronOfHInter.hxx>
#include <NCollection_DynamicArray.hxx>

#include <memory>

//! The polyhedra one surface was sampled into, by the UV bounds they cover.
//! Intersecting several curves with a surface samples the surface the same way each time:
//! a caller that keeps the cache for the surface has each polyhedron built once.
class IntCurveSurface_PolyhedronCache
{
public:
  DEFINE_STANDARD_ALLOC

  //! Returns the polyhedron of exactly the given bounds, or null.
  const IntCurveSurface_ThePolyhedronOfHInter* Find(const double theU1,
                                                    const double theV1,
                                                    const double theU2,
                                                    const double theV2) const
  {
    for (const Entry& anEntry : myEntries)
    {
      if (anEntry.U1 == theU1 && anEntry.V1 == theV1 && anEntry.U2 == theU2 && anEntry.V2 == theV2)
      {
        return anEntry.Polyhedron.get();
      }
    }
    return nullptr;
  }

  //! Keeps the polyhedron of the given bounds.
  const IntCurveSurface_ThePolyhedronOfHInter& Add(
    const double                                                  theU1,
    const double                                                  theV1,
    const double                                                  theU2,
    const double                                                  theV2,
    const std::shared_ptr<IntCurveSurface_ThePolyhedronOfHInter>& thePolyhedron)
  {
    myEntries.Append(Entry{theU1, theV1, theU2, theV2, thePolyhedron});
    return *thePolyhedron;
  }

private:
  struct Entry
  {
    double                                                 U1 = 0.0;
    double                                                 V1 = 0.0;
    double                                                 U2 = 0.0;
    double                                                 V2 = 0.0;
    std::shared_ptr<IntCurveSurface_ThePolyhedronOfHInter> Polyhedron;
  };

  NCollection_DynamicArray<Entry> myEntries;
};

#endif // _IntCurveSurface_PolyhedronCache_HeaderFile
