// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_INDEX_H
#define CSMP_INDEX_H

#include <cassert>
#include <utility>
#include <iostream>
#include <fstream>
#include <climits>
#include <cstdio>
#include <set>

#include "CSMP_global_enumerations.h"
#include "LocalVariables.h"
#include "IntegrationPointVariables.h"

// additional index output statements and checks in variable storage
// #define VARIABLE_STORAGE_DEBUG

namespace csmp {

class IndexTracker;


/** @brief Total data and flag depth of the variables of one kind of record in a LocalVariableStorage

  All that the index arithmetic of LocalVariableStorage needs of a LocalVariables description; the variable counts stay
  in the PropertyDatabase.
*/
struct StorageDepth {
    using int_type = LocalVariables::int_type;

    constexpr StorageDepth() noexcept = default;
    constexpr StorageDepth( const LocalVariables& lv ) noexcept  // implicit: assigned from the LocalVariables of the PropertyDatabase
      : totalDataDepth(lv.totalDataDepth), totalFlagDepth(lv.totalFlagDepth) {}

    bool operator==( const StorageDepth& ) const noexcept = default;

    int_type totalDataDepth = 0U;   ///< summed data depth of all variables of this kind of record
    int_type totalFlagDepth = 0U;   ///< summed flag depth of all variables of this kind of record
};


/// @brief Storage depths of the element, sector and facet integration point variables (cf. IntegrationPointVariables)
struct IntegrationPointStorageDepth {

    constexpr IntegrationPointStorageDepth() noexcept = default;
    constexpr IntegrationPointStorageDepth( const IntegrationPointVariables& ipv ) noexcept  // implicit, as StorageDepth
      : ipvCell(ipv.ipvCell), ipvSector(ipv.ipvSector), ipvFacet(ipv.ipvFacet) {}

    bool operator==( const IntegrationPointStorageDepth& ) const noexcept = default;

    StorageDepth ipvCell;     ///< variables placed on the integration points of Element, Face or InterFace
    StorageDepth ipvSector;   ///< variables on finite-volume sector integration points
    StorageDepth ipvFacet;    ///< variables on finite-volume facet integration points
};


/** @brief Factors of the integration point index arithmetic of LocalVariableStorage

  They depend on the placement of a variable only and are therefore not stored in the Index.
  Element (face, interface) integration point variables follow the local variables, sector integration point variables
  follow the element integration point variables, and facet integration point variables follow the sector ones.
*/
struct IndexPlacementFactors {
    using int_type = LocalVariables::int_type;

    int_type offsetFactorCell   = 0U;   ///< 1 if the element integration point variables precede the record
    int_type offsetFactorSector = 0U;   ///< 1 if the sector integration point variables precede the record
    int_type ipFactorCell       = 0U;   ///< 1 for element (face, interface) integration point variables
    int_type ipFactorSector     = 0U;   ///< 1 for sector integration point variables
    int_type ipFactorFacet      = 0U;   ///< 1 for facet integration point variables
};


/// Integration point factors of the index arithmetic for a variable placement (zero for all placements not on integration points)
constexpr IndexPlacementFactors indexPlacementFactors( PLACEMENT place ) noexcept
{
    switch ( place ) {
      case ELEMENT_INTEGRATION_POINT:
      case FACE_INTEGRATION_POINT:
      case INTER_FACE_INTEGRATION_POINT:
        return { .ipFactorCell = 1U };
      case SECTOR_INTEGRATION_POINT:
      case FACE_SECTOR_INTEGRATION_POINT:
      case INTER_FACE_SECTOR_INTEGRATION_POINT:
        return { .offsetFactorCell = 1U, .ipFactorSector = 1U };
      case FACET_INTEGRATION_POINT:
      case FACE_FACET_INTEGRATION_POINT:
      case INTER_FACE_FACET_INTEGRATION_POINT:
        return { .offsetFactorCell = 1U, .offsetFactorSector = 1U, .ipFactorFacet = 1U };
      default:
        return {};
    }
}


/** @brief Accessor for discretized physical variables

  Link between PropertyDatabase and LocalVariableStorage.
 
  @author S.K. Matthaei
  @author P. Lang
  @author S. Geiger
  @author Stephen G. Roberts

  @section Index_h_motivation Motivation

  Class encapsulates the three values that are required to retrieve a
  CSP variable from a model based on an unstructured mesh: The Type()
  distinguishes scalars, vectors and tensors from one-another since these
  have different storage requirements.

  The Place() specifies whether a variable is discretized on the nodes,
  elements, faces or on constraint points. This has implications as to
  how the variable is interpolated over the model domain.

  The Index() is used internally by CSMP for housekeeping. It corresponds
  to the number that the variable has in an alphabetically ordered
  map of variables of the same type and placement, in the same model.


  @section Index_h_design Design Intent

  Create a universal accessor for discretized physical variables in a
  model.


  @section Index_h_applicability Applicability

  Typically, a csmp::Index or Index object is initialized only once
  before it is used as an accessor to variables in a model. The
  initialization is done by the PropertyDatabase if so requested.

  Index is applicable whereever the parallel structure csmp::Index is
  applicable. The reason, why a class is present in addition to the
  structure is that this allows to assign default values when indices
  are constructed.


  @section Index_h_collaborations Collaborations

  Index is known to the PropertyDatabase and all variable accessor
  and mutator functions. It is used by PropertyHandle and Operand objects,
  as well as Interrelations, Visitors and Algorithms to housekeep
  currently used variables.


  @section Index_h_implementation Implementation

  Both as struct csmp::Index and this class.


  @section Index_h_examples Application Examples

  To get an Index for a variable of interest in order to perform
  a computation, do the following:

  @code
  Index variable_key = prop_database.StorageKey("variable");
  @endcode

  @todo SKM: (3-F) complete scheme for compile-time variables
 
*/
struct Index {

    using int_type = LocalVariables::int_type;

    Index();
    
    Index( VARIABLE_TYPE, PLACEMENT, int_type idx );
  
    Index( VARIABLE_TYPE, PLACEMENT, int_type idx, int_type dataDepth, int_type flagDepth, int_type dataOffset, int_type flagOffset,
           const LocalVariables&, const IntegrationPointVariables& = IntegrationPointVariables() );
  
    Index( const csmp::Index& );
    Index( csmp::Index&& );
    ~Index();

    Index&  operator=( const csmp::Index& );
    Index&  operator=( csmp::Index&& );

    bool    operator==( const csmp::Index& ) const noexcept;
    bool    operator!=( const csmp::Index& ) const noexcept;
    bool    operator<( const csmp::Index& ) const noexcept;
    bool    IsDefined() const noexcept;

    void Attach( IndexTracker* indexTracker );
    void Detach();
    void UpdateData( const csmp::Index& idx );

    void Out() const;
    bool Out( std::fstream& fp ) const;
    bool In( std::fstream& fp );

    VARIABLE_TYPE                       type;
    PLACEMENT                           place;
    // mutable as these might have to change as new variables at added at runtime
    mutable int_type                    index = std::numeric_limits<int_type>::max(); ///< For Scalars, Vectors, Tensors, Arrays, FlaggedArrays: the how many'th variable of its kind at specified placement
    int_type                            dataDepth;                  ///< Scalar:1 , Vector: dim, Tensor: dim*dim, Array:Size, FlaggedArray:Size
    int_type                            flagDepth;                  ///< Scalar:1 , Vector: dim, Tensor: dim, Array:1, FlaggedArray:Size
    mutable int_type                    dataOffset;                 ///< Index in data container where data start
    mutable int_type                    flagOffset;                 ///< Index in flag container where data start
    mutable StorageDepth                localVariables;             ///< Total depths of the local variables at given placement
    mutable IntegrationPointStorageDepth integrationPointVariables; ///< Total depths of the integration point variables at given placement
    mutable IndexTracker*               indexTracker;               ///< IndexTracker used for runtime updates of offsets (addition/removal of variables)
    // the integration point factors of the index arithmetic follow from the placement: indexPlacementFactors( place )
 };


  /// Templatized version allowing for compile-time type selection
template<VARIABLE_TYPE ty,PLACEMENT pl>
struct INDEX : public Index {
   static constexpr VARIABLE_TYPE VariableType = ty;
   static constexpr PLACEMENT VariablePlacement = pl;

   /// compile time construction of index to be used in factory implementations
   INDEX( int_type idx, int_type dataDepth, int_type flagDepth, int_type dataOffset, int_type flagOffset,
          const LocalVariables& lvars, const IntegrationPointVariables& ivars = IntegrationPointVariables() )
    : Index( ty, pl, idx, dataDepth, flagDepth, dataOffset, flagOffset, lvars, ivars ) {}
              
   INDEX() : Index() {}
   explicit INDEX( int_type i ) : Index(ty,pl,i) {}

   /// conversion of an Index; its type and placement must be those of this INDEX, unless it is undefined
   explicit INDEX( const csmp::Index& idx ) : Index(idx) { AssertTypeAndPlacement(); }
   explicit INDEX( csmp::Index&& idx ) : Index( std::move(idx) ) { AssertTypeAndPlacement(); }

 private:
   /// The accessors of LocalVariableStorage select their code by ty and pl at compile time: an Index of another
   /// type or placement would be read with the wrong index arithmetic.
   void AssertTypeAndPlacement() const
    {
       assert( ( !IsDefined() || ( type == ty && place == pl ) )
            && "INDEX<type,placement>: constructed from an Index of another variable type or placement" );
    }
};

// console input and output
std::ostream& operator<<( std::ostream&, const csmp::Index& );
std::istream& operator>>( std::istream&, csmp::Index& );

} // csmp


namespace csmp {

/**

  @namespace csmp
  @brief Complex System Modeling Platform

  The Complex System Modelling Platform (CSMP++) is an object-oriented
  finite-element based application programmer interface (API),
  designed for the simulation of complex geological processes and their interactions.
  CSMP++ is available on a license for commercial use,
  and is available for free to the academic user.
 
  @author S.K. Matthai
  @date 1994.
 
*/

} // end csmp

#endif
