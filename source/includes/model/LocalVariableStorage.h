// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LOCAL_VARIABLE_STORAGE_H
#define LOCAL_VARIABLE_STORAGE_H

#include <utility>
#include "LocalVariableStorageIndexArithmetic.h"
#include "Index.h"
#include "ScalarVariable.h"
#include "VectorVariable.h"
#include "TensorVariable.h"
#include "ArrayVariable.h"
#include "FlaggedArrayVariable.h"
#include "enumTypeCompatibilityChecks.h"
#include "localVariableDispatch.h"

//#define CSMP_VARIABLE_STORAGE_DEBUG


namespace csmp {

/** CSMP local/physical variable storage

@author P. Lang
@author S.K. Matthai
@date 2007-2012

@attention CSMP runs should be performed at least once in DEBUG mode with conceptual models to check validity of Read/Store calls. For performance, these checks are omitted in RELEASE.

@section storees Storee Concept

Storees have to follow:

 - providing a @code PLACEMENT Placement() const { return PLACEMENT; } @endcode function, in which PLACEMENT is i.e. ELEMENT, NODE etc. (global csmp enum)
 - in the assignment operator (and copy ctor), add: @code this->LVS( el.LVS() ); @endcode

@section LocalVariableStorage_h_design Design

We use CRT static polymorphism here to allow for non-virtual Placement() functions and exploit compile time type information.
All methods specific to storees with integration points (Element, Face, InterFace) will fail AT COMPILE TIME when
used for storees without integration points (Region, Boundary, SplitBoundary)

@note Ideally we would like to use type traits instead of crt, but this would require change of csmp interface and wouldn't provide any performance increase

@section LocalVariableStorage_h_implementation Implementation

We store always in order: all ScalarVariable data/flags, then all VectorVariable data/flags, then all TensorVariable data/flags and finally all ArrayVariable data/flags
At integration points this holds, whith all ELEMENT_INTEGRATION_POINT variables first (storing all such values for the first integration point, then for the second and so forth), then all SECTOR_INTEGRATION_POINT and last all FACET_INTEGRATION_POINT (for each IP)
We perform validity checks on Read/Store etc in debug mode only, that is with no 'NDEBUG' symbol. Additional checks are activated if 'VARIABLE_STORAGE_DEBUG' is set.

@attention The variable storage is implicitly coupled with the PropertyDatabase through the Index and its offset calculation performed there

@todo (3-D) We could now even go for a single Read/Write function templatized on Variable type. Variable placement would then be needed to be available in variables.
@note It's probably not sensible to merge duplicated functionality here for performance reasons
@todo (2-D) DocMe (index arithmetic)
*/
template<uint32_t dim, template<uint32_t> class STOREE>
class LocalVariableStorage {

  using int_type = LocalVariables::int_type; ///< unsigned integer type that is big enough to hold 'totalDataDepth'

  public:
    // ctors, dtor and assignment
    LocalVariableStorage() {}
    LocalVariableStorage( const LocalVariables& );
    LocalVariableStorage( const LocalVariables&, const IntegrationPointVariables& );
    
    LocalVariableStorage( const LocalVariableStorage<dim,STOREE>& ) = default;
    LocalVariableStorage( LocalVariableStorage<dim,STOREE>&& ) noexcept = default;   ///< takes the containers over, no copy
    
    // comparison of data stored with another storage
    bool operator==( const LocalVariableStorage<dim,STOREE>& ) const;

    // size ops
    void            ResizePropertyStorage( const LocalVariables& );
    void            ResizePropertyStorage( const LocalVariables&, const IntegrationPointVariables& );
    void            ResizePropertyStorage( int_type dataComponents, int_type flagComponents );
    void            AddProperty( const csmp::Index& );
    void            DeleteProperty( const csmp::Index& );

    // local variables access
    bool            IsWithinRange( const csmp::Index&, double, double ) const;
    double          Read    ( const csmp::Index& ) const;
    void            Read    ( const csmp::Index&, ScalarVariable& ) const;
    void            Read    ( const csmp::Index&, VectorVariable<dim>& ) const;
    void            Read    ( const csmp::Index&, TensorVariable<dim>& ) const;
    void            Read    ( const csmp::Index&, ArrayVariable& ) const;
    void            Read    ( const csmp::Index&, FlaggedArrayVariable& ) const;
    void            Store   ( const csmp::Index&, const ScalarVariable& );
    void            Store   ( const csmp::Index&, const VectorVariable<dim>& );
    void            Store   ( const csmp::Index&, const TensorVariable<dim>& );
    void            Store   ( const csmp::Index&, const ArrayVariable& );
    void            Store   ( const csmp::Index&, const FlaggedArrayVariable& );
    VARIABLE_FLAG   Status  ( const csmp::Index& ) const;                   // scalars & arrays
    VARIABLE_FLAG   Status  ( const csmp::Index&, int_type ) const;           // vectors & tensors & flagged arrays
    void            Status  ( const csmp::Index&, VARIABLE_FLAG );          // scalars & arrays
    void            Status  ( const csmp::Index&, int_type, VARIABLE_FLAG );  // vectors & tensors & flagged arrays

    VectorVariable<dim> ReadVector( const csmp::Index& ) const;
    TensorVariable<dim> ReadTensor( const csmp::Index& ) const;
    std::vector<double> ReadArray( const csmp::Index& ) const;

    /// faster way of accessing array elements in the case where only certain entries in an array variable are needed
    void            StoreArrayEntry( const csmp::Index&, double array_elmt_value, int_type );
    double          ReadArrayEntry( const csmp::Index&, int_type array_elmt ) const;

    // integration point variables (will fail at COMPILE TIME when used for storees without integration points)
    bool            IsWithinRange( uint32_t ip, const csmp::Index&, double, double )  const;
    double          Read    ( uint32_t ip, const csmp::Index& ) const;
    void            Read    ( uint32_t ip, const csmp::Index&, ScalarVariable& ) const;
    void            Read    ( uint32_t ip, const csmp::Index&, VectorVariable<dim>& ) const;
    void            Read    ( uint32_t ip, const csmp::Index&, TensorVariable<dim>& ) const;
    void            Read    ( uint32_t ip, const csmp::Index&, ArrayVariable& ) const;
    void            Read    ( uint32_t ip, const csmp::Index&, FlaggedArrayVariable& ) const;
    void            Store   ( uint32_t ip, const csmp::Index&, const ScalarVariable& );
    void            Store   ( uint32_t ip, const csmp::Index&, const VectorVariable<dim>& );
    void            Store   ( uint32_t ip, const csmp::Index&, const TensorVariable<dim>& );
    void            Store   ( uint32_t ip, const csmp::Index&, const ArrayVariable& );
    void            Store   ( uint32_t ip, const csmp::Index&, const FlaggedArrayVariable& );
    VARIABLE_FLAG   Status  ( uint32_t ip, const csmp::Index& ) const;                   // scalars & arrays
    VARIABLE_FLAG   Status  ( uint32_t ip, const csmp::Index&, int_type ) const;           // vectors & tensors  & flagged arrays
    void            Status  ( uint32_t ip, const csmp::Index&, VARIABLE_FLAG );          // scalars & arrays
    void            Status  ( uint32_t ip, const csmp::Index&, int_type, VARIABLE_FLAG );  // vectors & tensors  & flagged arrays

    VectorVariable<dim> ReadVector( uint32_t ip, const csmp::Index& ) const;
    TensorVariable<dim> ReadTensor( uint32_t ip, const csmp::Index& ) const;
    std::vector<double> ReadArray( uint32_t ip, const csmp::Index& ) const;

    // finite volume integration point variables (will fail at COMPILE TIME when used for storees without fv integration points)
    // there is one integration point per sector or facet: 'ip' must be 0 (kept in the interface for its callers)
    bool            IsWithinRange( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, double, double ) const;
    double          Read    ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index& ) const;
    void            Read    ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, ScalarVariable& ) const;
    void            Read    ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, VectorVariable<dim>& ) const;
    void            Read    ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, TensorVariable<dim>& ) const;
    void            Read    ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, ArrayVariable& ) const;
    void            Read    ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, FlaggedArrayVariable& ) const;
    void            Store   ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, const ScalarVariable& );
    void            Store   ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, const VectorVariable<dim>& );
    void            Store   ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, const TensorVariable<dim>& );
    void            Store   ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, const ArrayVariable& );
    void            Store   ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, const FlaggedArrayVariable& );
    VARIABLE_FLAG   Status  ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index& ) const;  // scalars & arrays
    VARIABLE_FLAG   Status  ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, int_type ) const;  // vectors & tensors  & flagged arrays
    void            Status  ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, VARIABLE_FLAG );          // scalars & arrays
    void            Status  ( uint32_t sector_or_facet, uint32_t ip, const csmp::Index&, int_type, VARIABLE_FLAG );  // vectors & tensors  & flagged arrays

    VectorVariable<dim> ReadVector( uint32_t sector_or_facet, uint32_t ip, const csmp::Index& ) const;
    TensorVariable<dim> ReadTensor( uint32_t sector_or_facet, uint32_t ip, const csmp::Index& ) const;
    std::vector<double> ReadArray( uint32_t sector_or_facet, uint32_t ip, const csmp::Index& ) const;

    // -----------------------------------------------------------------------------------------------------------------------
    // METHODS that make use of static dispatching via the template<VARIABLE_TYPE ty,PLACEMENT pl> struct INDEX : public Index
    // -----------------------------------------------------------------------------------------------------------------------
    // SKM 20/6/2020
    // nodes, elements, faces, interfaces
    template<PLACEMENT place> double Read( const csmp::INDEX<SCALAR,place>& ) const;
    template<PLACEMENT place> void     Read( const csmp::INDEX<SCALAR,place>&, ScalarVariable& ) const;
    template<PLACEMENT place> void     Read( const csmp::INDEX<VECTOR,place>&, VectorVariable<dim>& ) const;
    template<PLACEMENT place> void     Read( const csmp::INDEX<TENSOR,place>&, TensorVariable<dim>& ) const;
    template<PLACEMENT place> void     Read( const csmp::INDEX<ARRAY,place>&,  ArrayVariable& ) const;
    template<PLACEMENT place> void     Read( const csmp::INDEX<FLAGGEDARRAY,place>&, FlaggedArrayVariable& ) const;
    template<PLACEMENT place> void     Store( const csmp::INDEX<SCALAR,place>&, const ScalarVariable& );
    template<PLACEMENT place> void     Store( const csmp::INDEX<VECTOR,place>&, const VectorVariable<dim>& );
    template<PLACEMENT place> void     Store( const csmp::INDEX<TENSOR,place>&, const TensorVariable<dim>& );
    template<PLACEMENT place> void     Store( const csmp::INDEX<ARRAY,place>&, const ArrayVariable& );
    template<PLACEMENT place> void     Store( const csmp::INDEX<FLAGGEDARRAY,place>&, const FlaggedArrayVariable& );
    template<PLACEMENT place> VARIABLE_FLAG  Status( const csmp::INDEX<SCALAR,place>& ) const;                   // scalars & arrays
    template<PLACEMENT place> VARIABLE_FLAG  Status( const csmp::INDEX<ARRAY,place>& ) const;                    // scalars & arrays
    template<PLACEMENT place> VARIABLE_FLAG  Status( const csmp::INDEX<VECTOR,place>&, int_type ) const;           // vectors & tensors & flagged arrays
    template<PLACEMENT place> VARIABLE_FLAG  Status( const csmp::INDEX<TENSOR,place>&, int_type ) const;           // vectors & tensors & flagged arrays
    template<PLACEMENT place> VARIABLE_FLAG  Status( const csmp::INDEX<FLAGGEDARRAY,place>&, int_type ) const;           // vectors & tensors & flagged arrays
    template<PLACEMENT place> void     Status( const csmp::INDEX<SCALAR,place>&, VARIABLE_FLAG );          // scalars & arrays
    template<PLACEMENT place> void     Status( const csmp::INDEX<ARRAY,place>&, VARIABLE_FLAG );          // scalars & arrays
    template<PLACEMENT place> void     Status( const csmp::INDEX<VECTOR,place>&, int_type, VARIABLE_FLAG );  // vectors & tensors & flagged arrays
    template<PLACEMENT place> void     Status( const csmp::INDEX<TENSOR,place>&, int_type, VARIABLE_FLAG );  // vectors & tensors & flagged arrays
    template<PLACEMENT place> void     Status( const csmp::INDEX<FLAGGEDARRAY,place>&, int_type, VARIABLE_FLAG );  // vectors & tensors & flagged arrays
    
    // TODO: create some methods that allow to read individual entries in ARRAY or FLAGGEDARRAY variable rather than the whole array
    // TODO: IsWithinRange() methods have not been adapted to INDEX yet

    // integration point variables (will fail at COMPILE TIME when used for storees without integration points)
    template<PLACEMENT place> double          Read  ( uint32_t ip, const csmp::INDEX<SCALAR,place>& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t ip, const csmp::INDEX<SCALAR,place>&, ScalarVariable& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t ip, const csmp::INDEX<VECTOR,place>&, VectorVariable<dim>& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t ip, const csmp::INDEX<TENSOR,place>&, TensorVariable<dim>& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t ip, const csmp::INDEX<ARRAY,place>&,  ArrayVariable& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, FlaggedArrayVariable& ) const;
    template<PLACEMENT place> void            Store ( uint32_t ip, const csmp::INDEX<SCALAR,place>&, const ScalarVariable& );
    template<PLACEMENT place> void            Store ( uint32_t ip, const csmp::INDEX<VECTOR,place>&, const VectorVariable<dim>& );
    template<PLACEMENT place> void            Store ( uint32_t ip, const csmp::INDEX<TENSOR,place>&, const TensorVariable<dim>& );
    template<PLACEMENT place> void            Store ( uint32_t ip, const csmp::INDEX<ARRAY,place>&,  const ArrayVariable& );
    template<PLACEMENT place> void            Store ( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, const FlaggedArrayVariable& );
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t ip, const csmp::INDEX<SCALAR,place>& ) const;  // scalars & arrays
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t ip, const csmp::INDEX<ARRAY,place>& ) const;
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t ip, const csmp::INDEX<VECTOR,place>&, int_type ) const; // vectors & tensors & flagged arrays
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t ip, const csmp::INDEX<TENSOR,place>&, int_type ) const;
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, int_type ) const;
    template<PLACEMENT place> void            Status( uint32_t ip, const csmp::INDEX<SCALAR,place>&, VARIABLE_FLAG ); // scalars & arrays
    template<PLACEMENT place> void            Status( uint32_t ip, const csmp::INDEX<ARRAY,place>&, VARIABLE_FLAG );
    template<PLACEMENT place> void            Status( uint32_t ip, const csmp::INDEX<VECTOR,place>&, int_type, VARIABLE_FLAG ); // vectors & tensors & flagged arrays
    template<PLACEMENT place> void            Status( uint32_t ip, const csmp::INDEX<TENSOR,place>&, int_type, VARIABLE_FLAG );
    template<PLACEMENT place> void            Status( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, int_type, VARIABLE_FLAG );

    // finite volume integration point variables (will fail at COMPILE TIME when used for storees without fv integration points)
    // there is one integration point per sector or facet: 'ip' must be 0 (kept in the interface for its callers)
    template<PLACEMENT place> double          Read  ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>&, ScalarVariable& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>&, VectorVariable<dim>& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>&, TensorVariable<dim>& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>&,  ArrayVariable& ) const;
    template<PLACEMENT place> void            Read  ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, FlaggedArrayVariable& ) const;
    template<PLACEMENT place> void            Store ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>&, const ScalarVariable& );
    template<PLACEMENT place> void            Store ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>&, const VectorVariable<dim>& );
    template<PLACEMENT place> void            Store ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>&, const TensorVariable<dim>& );
    template<PLACEMENT place> void            Store ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>&,  const ArrayVariable& );
    template<PLACEMENT place> void            Store ( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, const FlaggedArrayVariable& );
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& ) const; // scalars & arrays
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>& ) const;
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>&, int_type ) const; // vectors & tensors & flagged arrays
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>&, int_type ) const;
    template<PLACEMENT place> VARIABLE_FLAG   Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, int_type ) const;
    template<PLACEMENT place> void            Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>&, VARIABLE_FLAG ); // scalars & arrays
    template<PLACEMENT place> void            Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>&, VARIABLE_FLAG );
    template<PLACEMENT place> void            Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>&, int_type, VARIABLE_FLAG ); // vectors & tensors & flagged arrays
    template<PLACEMENT place> void            Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>&, int_type, VARIABLE_FLAG );
    template<PLACEMENT place> void            Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>&, int_type, VARIABLE_FLAG );

    // output
    bool EmptyLVS() const;
    void OutLVS() const;

#ifndef NDEBUG
    void AssertPlacement( const csmp::Index& ) const;
    void AssertIntegrationPointPlacement( const csmp::Index& ) const;
    void AssertFiniteVolumeIntegrationPointPlacement( const csmp::Index& ) const;
#endif

  public:
    struct Data {
        typedef std::vector<VARIABLE_FLAG> FlagContainer; 
        typedef std::vector<double>        DataContainer;
        FlagContainer flags;
        DataContainer data;
        // Copy and move are those of the containers (implicitly declared): a move takes the containers over.
        // The members are the same with and without NDEBUG, so that code built for debugging and optimised code
        // agree on the size of a storee.
      };

    /// copy or move supplied data into storage
    void LVS( const Data& data ) { data_ = data; }
    void LVS( Data&& data ) noexcept { data_ = std::move(data); }
    
    /// the data and flag containers (no copy is made; copy the result to keep it)
    const Data& LVS() const noexcept { return data_; }

  private:
    /// Computes final data and flag offsets for FV integration point access
    std::pair<int_type,int_type> FVIPOffsets( const STOREE<dim>* storeePtr,
                                              uint32_t           sector_or_facet,
                                              [[maybe_unused]] uint32_t ip,
                                              const csmp::Index& idx ) const noexcept;

    Data data_; ///< data and flag containers
};



// -----------------------------------------------------------------------------------------------------------------------
// INLINE METHODS (INDEX) using compile-time dispatching via template<VARIABLE_TYPE,PLACEMENT> struct INDEX : public Index
// -----------------------------------------------------------------------------------------------------------------------
// SKM 20/6/2020
// nodes, elements, faces, interfaces

/** Helper: computes the final data and flag offsets for a FV integration point access.
    Called by all Read/Store/Status methods for SECTOR_INTEGRATION_POINT and
    FACET_INTEGRATION_POINT variables.
    @return {dataOffset, flagOffset} into data_.data and data_.flags
*/
template<uint32_t dim, template<uint32_t> class STOREE>
inline std::pair<LocalVariables::int_type,LocalVariables::int_type>
LocalVariableStorage<dim,STOREE>::FVIPOffsets( const STOREE<dim>* storeePtr,
                                               uint32_t           sector_or_facet,
                                               [[maybe_unused]] uint32_t ip,
                                               const csmp::Index& idx ) const noexcept
{
    // Base offsets from container layout
    const auto [baseData, baseFlag] = localVariableDispatch::containerOffset( storeePtr, idx );

    // one integration point per sector or facet: the record of the variable is that of the sector (facet)
    assert( ip == 0U );
    const int_type record = static_cast<int_type>( sector_or_facet );

    const bool is_sector = ( idx.place == SECTOR_INTEGRATION_POINT      ||
                             idx.place == FACE_SECTOR_INTEGRATION_POINT  ||
                             idx.place == INTER_FACE_SECTOR_INTEGRATION_POINT );

    const int_type dataStride = is_sector
        ? static_cast<int_type>( idx.integrationPointVariables.ipvSector.totalDataDepth )
        : static_cast<int_type>( idx.integrationPointVariables.ipvFacet.totalDataDepth  );

    const int_type flagStride = is_sector
        ? static_cast<int_type>( idx.integrationPointVariables.ipvSector.totalFlagDepth )
        : static_cast<int_type>( idx.integrationPointVariables.ipvFacet.totalFlagDepth  );

    return { static_cast<int_type>(baseData) + record * dataStride,
             static_cast<int_type>(baseFlag) + record * flagStride };
}



/**
double Read( const csmp::INDEX<SCALAR,NODE>& ) const;
*/
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline double LocalVariableStorage<dim,STOREE>::Read( const csmp::INDEX<SCALAR,place>& idx ) const
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    assert( idx.dataOffset < data_.data.size() );
#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.dataOffset < data_.data.size() );
#endif
    return data_.data[idx.dataOffset];
 }
 
/**

void   Read ( const csmp::INDEX<SCALAR,NODE>&, ScalarVariable& )         const;

*/
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( const csmp::INDEX<SCALAR,place>& idx, ScalarVariable& sc ) const  
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( idx.dataOffset < data_.data.size() );
#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.dataOffset < data_.data.size() );
 assert( idx.flagOffset < data_.flags.size() );
#endif
    sc.Flag() = data_.flags[idx.flagOffset];
    sc        = data_.data[idx.dataOffset];
 }


/// Scalar variable
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( const csmp::INDEX<SCALAR,place>& idx, const ScalarVariable& sc )
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( idx.dataOffset < data_.data.size() );
#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.flagOffset < data_.flags.size() );
 assert( idx.dataOffset < data_.data.size() );
#endif
    data_.flags[idx.flagOffset] = sc.Flag();
    data_.data[idx.dataOffset]  = sc();
 }


/// Scalar & Array variable flag
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<SCALAR,place>& idx ) const 
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.flagOffset < data_.flags.size() );
#endif
    return data_.flags[idx.flagOffset];
 }


/// ArrayVariable
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<ARRAY,place>& idx ) const 
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.flagOffset < data_.flags.size() );
#endif
    return data_.flags[idx.flagOffset];
 }



template<uint32_t dim, template<uint32_t> class STOREE>
VectorVariable<dim> LocalVariableStorage<dim,STOREE>::ReadVector( const csmp::Index& idx ) const
 {
#if !defined(NDEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 AssertPlacement(idx);
#endif
 assert( idx.type == VECTOR );
 assert( idx.dataOffset + idx.dataDepth <= data_.data.size() );
 assert( (idx.flagOffset+dim-1) < data_.flags.size() );
 assert( (idx.dataOffset+dim-1) < data_.data.size() );

    if constexpr ( dim == 3U )
      return VectorVariable<3U>( data_.flags[ idx.flagOffset ], data_.flags[ idx.flagOffset+1 ], data_.flags[ idx.flagOffset+2 ],
                                 data_.data[ idx.dataOffset ], data_.data[ idx.dataOffset+1 ], data_.data[ idx.dataOffset+2 ] );
    else if constexpr ( dim == 2U )
      return VectorVariable<2U>( data_.flags[ idx.flagOffset ], data_.flags[ idx.flagOffset+1 ],
                                 data_.data[ idx.dataOffset ], data_.data[ idx.dataOffset+1 ] );
    else if constexpr ( dim == 1U )
      return VectorVariable<1U>( data_.flags[ idx.flagOffset ], data_.data[ idx.dataOffset ] );
 }


template<uint32_t dim, template<uint32_t> class STOREE>
TensorVariable<dim> LocalVariableStorage<dim,STOREE>::ReadTensor( const csmp::Index& idx ) const
 {
#if !defined(NDEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 AssertPlacement(idx);
#endif
 assert( idx.type == TENSOR );
 assert( idx.dataOffset + idx.dataDepth <= data_.data.size() );
 assert( (idx.flagOffset+dim-1) < data_.flags.size() );
 assert( (idx.dataOffset+dim*dim-1) < data_.data.size() );

   const int_type dataOffset(idx.dataOffset);
   const int_type flagOffset(idx.flagOffset);

    if constexpr ( dim == 3U )
      return TensorVariable<3U>( data_.flags[ flagOffset ], data_.flags[ flagOffset+1 ], data_.flags[ flagOffset+2 ],
                                 data_.data[ dataOffset ], data_.data[ dataOffset+1 ], data_.data[ dataOffset+2 ],
                                 data_.data[ dataOffset+dim ], data_.data[ dataOffset+dim+1 ], data_.data[ dataOffset+dim+2 ],
                                 data_.data[ dataOffset+2*dim ], data_.data[ dataOffset+2*dim+1 ], data_.data[ dataOffset+2*dim+2 ] );

    else if constexpr ( dim == 2U )
      return TensorVariable<2U>( data_.flags[ flagOffset ], data_.flags[ flagOffset+1 ],
                                 data_.data[ dataOffset ], data_.data[ dataOffset+1 ],
                                 data_.data[ dataOffset+dim ], data_.data[ dataOffset+dim+1 ] );

    else if constexpr ( dim == 1U )
      return TensorVariable<1U>( data_.flags[ flagOffset ], data_.data[ dataOffset ] );
 }
 

template<uint32_t dim, template<uint32_t> class STOREE>
std::vector<double> LocalVariableStorage<dim,STOREE>::ReadArray( const csmp::Index& idx ) const
 {
#if !defined(NDEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 AssertPlacement(idx);
#endif
  assert( idx.type == ARRAY );
  assert( (idx.dataOffset+idx.dataDepth) <= data_.data.size() );

    const int_type data_offset( idx.dataOffset );
    const int_type arraySize( idx.dataDepth );
    
    return std::vector<double>( next(data_.data.begin(),data_offset), next(data_.data.begin(),data_offset+arraySize) );
 }



/// Vector, Tensor, FlaggedArray variable flag
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<VECTOR,place>& idx, int_type i ) const
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( i < dim );
  assert( (idx.flagOffset+i) < data_.flags.size() );
#endif
    return data_.flags[ idx.flagOffset + i ];
 }


// tensor only has flags for its diagnao elements
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<TENSOR,place>& idx, int_type i ) const
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( i < dim );
  assert( (idx.flagOffset+i) < data_.flags.size() );
#endif
    return data_.flags[ idx.flagOffset + i ];
 }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<FLAGGEDARRAY,place>& idx, int_type i ) const
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  const int_type array_length(idx.flagDepth);
  assert( i < array_length );
  assert( (idx.flagOffset+i) < data_.flags.size() );
#endif
    return data_.flags[ idx.flagOffset + i ];
 }
 

 
 
/// Scalar & Array variable flag
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<SCALAR,place>& idx, VARIABLE_FLAG flag ) 
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.flagOffset < data_.flags.size() );
#endif
    data_.flags[idx.flagOffset] = flag;
 }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<ARRAY,place>& idx, VARIABLE_FLAG flag ) 
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.flagOffset < data_.flags.size() );
#endif
    data_.flags[idx.flagOffset] = flag;
 }


 
/// Vector variable flag
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<VECTOR,place>& idx, int_type i, VARIABLE_FLAG flag )
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( i < dim );
 assert( (idx.flagOffset+i) < data_.flags.size() );
#endif
    data_.flags[ idx.flagOffset + i ] = flag;
 }
 

/// Tensor variable flag
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<TENSOR,place>& idx, int_type i, VARIABLE_FLAG flag )
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( i < dim );
 assert( (idx.flagOffset+i) < data_.flags.size() );
#endif
    data_.flags[ idx.flagOffset + i ] = flag;
 }


/// FlaggedArray variable flag
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( const csmp::INDEX<FLAGGEDARRAY,place>& idx, int_type i, VARIABLE_FLAG flag )
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  const int_type array_length(idx.flagDepth);
  assert( i < array_length );
  assert( (idx.flagOffset+i) < data_.flags.size() );
#endif
    data_.flags[ idx.flagOffset + i ] = flag;
 }


/// Vector variable 
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( const csmp::INDEX<VECTOR,place>& idx, const VectorVariable<dim>& vc )  
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( idx.dataOffset + idx.dataDepth <= data_.data.size() );
#endif
#ifdef VARIABLE_STORAGE_DEBUG
 assert( (idx.flagOffset+dim-1) < data_.flags.size() );
 assert( (idx.dataOffset+dim-1) < data_.data.size() );
#endif
    for ( uint32_t i{0u}; i<dim; ++i ) {
         data_.flags[ idx.flagOffset+i ] = vc.Flag(i);
         data_.data[ idx.dataOffset+i ]  = vc[i];
      }
 }


/// Vector variable 
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( const csmp::INDEX<VECTOR,place>& idx, VectorVariable<dim>& vc ) const  
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( idx.dataOffset + idx.dataDepth <= data_.data.size() );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( (idx.flagOffset+dim-1) < data_.flags.size() );
 assert( (idx.dataOffset+dim-1) < data_.data.size() );
#endif
    for ( uint32_t i{0U}; i<dim; ++i ) {
         vc.Flag(i) = data_.flags[ idx.flagOffset+i ];
         vc(i)      = data_.data[ idx.dataOffset+i ];
      }
 }
 

/// Tensor variable
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( const csmp::INDEX<TENSOR,place>& idx, const TensorVariable<dim>& ts )
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( idx.dataOffset + idx.dataDepth <= data_.data.size() );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( (idx.flagOffset+dim-1) < data_.flags.size() );
  assert( (idx.dataOffset+dim*dim-1) < data_.data.size() );
#endif
    const int_type dataOffset(idx.dataOffset);
    const int_type flagOffset(idx.flagOffset);
    for ( auto i{0U}; i<dim; i++ )
      {
        data_.flags[ flagOffset+i ] = ts.Flag(i);
        for ( uint32_t j{0U}; j<dim; j++ )
          data_.data[ dataOffset+i*dim+j ] = ts(i,j);
      }
 }


/// Tensor variable
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( const csmp::INDEX<TENSOR,place>& idx, TensorVariable<dim>& ts ) const  
 {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( idx.dataOffset + idx.dataDepth <= data_.data.size() );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
 assert( (idx.flagOffset+dim-1) < data_.flags.size() );
 assert( (idx.dataOffset+dim*dim-1) < data_.data.size() );
#endif
   const int_type dataOffset(idx.dataOffset);
   const int_type flagOffset(idx.flagOffset);
   for ( auto i{0U}; i<dim; i++ )
     {
       ts.Flag(i) = data_.flags[ flagOffset+i ] ;
       for ( uint32_t j{0U}; j<dim; j++ )
         ts(i,j) = data_.data[ dataOffset+i*dim+j ];
     }
 }


/// Array variable (as a whole)
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( const csmp::INDEX<ARRAY,place>& idx, const ArrayVariable& av )
  {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( av.Size() == idx.dataDepth );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( (idx.dataOffset+idx.dataDepth-1) < data_.data.size() );
  assert( (idx.flagOffset) < data_.flags.size() );
#endif
    const int_type data_offset( idx.dataOffset );
    const int_type flags_offset( idx.flagOffset );
    const int_type arraySize( idx.dataDepth );
    for( uint32_t i(0); i < arraySize; ++i )
      data_.data[ data_offset   + i ] = av[i];
    data_.flags[ flags_offset] = av.Flag();
  }


/// Array variable (as a whole)
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( const csmp::INDEX<ARRAY,place>& idx, ArrayVariable& av ) const
  {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    av.Resize( idx.dataDepth );
    assert( av.Size() == idx.dataDepth );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( (idx.dataOffset+idx.dataDepth-1) < data_.data.size() );
  assert( (idx.flagOffset) < data_.flags.size() );
#endif
    const int_type data_offset( idx.dataOffset );
    const int_type flags_offset( idx.flagOffset );
    const int_type arraySize( idx.dataDepth );
    for( uint32_t i{0u}; i < arraySize; ++i )
      av(i)   = data_.data[ data_offset +  i ];
    av.Flag() = data_.flags[ flags_offset];
}




/// FlaggedArray variable
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( const csmp::INDEX<FLAGGEDARRAY,place>& idx, const FlaggedArrayVariable& av )
  {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( av.Size() == idx.dataDepth );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( (idx.dataOffset+idx.dataDepth-1) < data_.data.size() );
  assert( (idx.flagOffset+idx.dataDepth-1) < data_.flags.size() );
#endif
    const int_type data_offset( idx.dataOffset );
    const int_type flags_offset( idx.flagOffset );
    const int_type arraySize( idx.dataDepth );
    for( uint32_t i(0); i < arraySize; ++i )
    {
      data_.data[ data_offset   + i ] = av[i];
      data_.flags[ flags_offset + i ] = av.Flag(i);
    }
  }



/// FlaggedArray variable
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( const csmp::INDEX<FLAGGEDARRAY,place>& idx, FlaggedArrayVariable& av ) const
  {
    static_assert( TypeMatchesVariablePlacement<STOREE,place>::value, "LocalVariableStorage: STOREE type does not match PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    av.Resize( idx.dataDepth );
    assert( av.Size() == idx.dataDepth );

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
  assert( (idx.dataOffset+idx.dataDepth-1) < data_.data.size() );
  assert( (idx.flagOffset+idx.dataDepth-1) < data_.flags.size() );
#endif
    const int_type data_offset( idx.dataOffset );
    const int_type flags_offset( idx.flagOffset );
    const int_type arraySize( idx.dataDepth );
    for( uint32_t i(0); i < arraySize; ++i )
    {
      av(i)     = data_.data[ data_offset +  i ];
      av.Flag(i)= data_.flags[ flags_offset + i ];
    }
}


// --------------------------------------------------------------------------------------------------------
// integration point variables (will fail at COMPILE TIME when used for storees without integration points)
// --------------------------------------------------------------------------------------------------------  

/// Scalar variable value at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline double LocalVariableStorage<dim,STOREE>::Read( uint32_t ip, const csmp::INDEX<SCALAR,place>& idx ) const
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset < data_.data.size() );

    return data_.data[offset];
  }


/// Scalar variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t ip, const csmp::INDEX<SCALAR,place>& idx, ScalarVariable& sc ) const
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset < data_.data.size() );
    assert( flagOffset < data_.flags.size() );

    sc.Flag() = data_.flags[flagOffset];
    sc        = data_.data[offset];
  }


/// Scalar variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t ip, const csmp::INDEX<SCALAR,place>& idx, const ScalarVariable& sc )
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset < data_.data.size() );
    assert( flagOffset < data_.flags.size() );

    data_.flags[flagOffset] = sc.Flag();
    data_.data[offset] = sc();
  }


/// Scalar & Array variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<SCALAR,place>& idx ) const
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( flagOffset < data_.flags.size() );

    return data_.flags[flagOffset];
  }


/// Scalar & Array variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<ARRAY,place>& idx ) const
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( flagOffset < data_.flags.size() );

    return data_.flags[flagOffset];
  }



/// Vector, Tensor, FlaggedArray variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, int_type i ) const
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );

    return data_.flags[ flagOffset+i ];
  }
 


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, int_type i ) const
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );

    return data_.flags[ flagOffset+i ];
  }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, int_type i ) const
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    const int_type array_length(idx.flagDepth);
    assert( i < array_length );
    assert( flagOffset+i < data_.flags.size() );

    return data_.flags[ flagOffset+i ];
  }
   
  


/// Scalar & Array variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<SCALAR,place>& idx, VARIABLE_FLAG flag )
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( flagOffset < data_.flags.size() );

    data_.flags[flagOffset] = flag;
  }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<ARRAY,place>& idx, VARIABLE_FLAG flag )
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( flagOffset < data_.flags.size() );

    data_.flags[flagOffset] = flag;
  }


/// Vector, Tensor, FlaggedArray variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, int_type i, VARIABLE_FLAG flag )
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );

    data_.flags[ flagOffset+i ] = flag;
  }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, int_type i, VARIABLE_FLAG flag )
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );

    data_.flags[ flagOffset+i ] = flag;
  }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, int_type i, VARIABLE_FLAG flag )
  {
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
#ifndef NDEBUG
  assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
  const int_type array_length(idx.flagDepth);
  assert( i < array_length );
  assert( flagOffset+i < data_.flags.size() );
#endif
    data_.flags[ flagOffset+i ] = flag;
  }



/// Vector variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, const VectorVariable<dim>& vc )
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset+dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );

    for ( uint32_t i{0u}; i<dim; ++i ) {
        data_.flags[ flagOffset+i ] = vc.Flag(i);
        data_.data[ offset+i ]  = vc[i];
      }
  }


/// Vector variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, VectorVariable<dim>& vc ) const
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset+dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );

    for ( uint32_t i{0u}; i<dim; ++i ) {
        vc.Flag(i) = data_.flags[ flagOffset+i ];
        vc(i)      = data_.data[ offset+i ];
      }
  }


/// Tensor variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, const TensorVariable<dim>& ts )
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset+dim*dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );

    for ( uint32_t i{0U}; i<dim; i++ )
      {
        data_.flags[ flagOffset+i ] = ts.Flag(i);
        for ( uint32_t j{0U}; j<dim; j++ )
          data_.data[ offset+i*dim+j ] = ts(i,j);
      }
  }


/// Tensor variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, TensorVariable<dim>& ts ) const
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( offset+dim*dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );

    for ( uint32_t i{0U}; i<dim; i++ )
      {
        ts.Flag(i) = data_.flags[flagOffset+i];
        for ( uint32_t j{0U}; j<dim; j++ )
          ts(i,j) = data_.data[ offset+i*dim+j ];
      }
  }

/// Array variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t ip, const csmp::INDEX<ARRAY,place>& idx, const ArrayVariable& av )
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));
    const int_type arraySize( idx.dataDepth );

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset< data_.flags.size() );

    for( uint32_t i{0u}; i < arraySize; ++i )
      data_.data[ offset + i ] = av[i];
    data_.flags[flagOffset] = av.Flag();
  }


/// Array variables
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t ip, const csmp::INDEX<ARRAY,place>& idx, ArrayVariable& av ) const
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));
    const int_type arraySize( idx.dataDepth );

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset < data_.flags.size() );

    for( uint32_t i{0u}; i < arraySize; ++i )
      av(i) = data_.data[ offset+i ];

    av.Flag( data_.flags[flagOffset] );
  }


/// FlaggedArray variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, const FlaggedArrayVariable& av )
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));
    const int_type arraySize( idx.dataDepth );

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset+arraySize-1 < data_.flags.size() );

    for( uint32_t i{0u}; i < arraySize; ++i )
      {
        data_.data[ offset     + i ] = av[i];
        data_.flags[flagOffset + i ] = av.Flag(i);
      }
  }


/// FlaggedArray variables
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, FlaggedArrayVariable& av ) const
  {
    const int_type offset(localVariableDispatch::integrationPointDataOffset( idx, ip ));
    const int_type flagOffset(localVariableDispatch::integrationPointFlagOffset( idx, ip ));
    const int_type arraySize( idx.dataDepth );

    static_assert( place == ELEMENT_INTEGRATION_POINT || place == FACE_INTEGRATION_POINT || place == INTER_FACE_INTEGRATION_POINT, "LocalVariableStorage: STOREE type does not match IP PLACEMENT enumeration" );
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    assert( ip < localVariableDispatch::integrationPoints( static_cast<const STOREE<dim>*>(this) ) );
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset+arraySize-1 < data_.flags.size() );

    for( uint32_t i{0u}; i < arraySize; ++i )
      {
        av(i) = data_.data[ offset+i ];
        av.Flag( i, data_.flags[flagOffset+i] );
      }
  }

// -------------------------------------------------------------------------------------------------------------------------  
// finite volume integration point variables (will fail at COMPILE TIME when used for storees without fv integration points)
// -------------------------------------------------------------------------------------------------------------------------  

/** 
    Scalar variable value at sector or facet integration points only.
*/
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline double LocalVariableStorage<dim,STOREE>::Read( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& idx ) const
  {
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    // offset to first instance of idx variable in the data vector
    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offsetData.first < data_.data.size() );
#endif
    return data_.data[ offsetData.first ];
  }



/// Scalar variable at facet or sector integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& idx, ScalarVariable& sc ) const
 {
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offset < data_.data.size() );
    assert( flagOffset < data_.flags.size() );
#endif

    sc.Flag() = data_.flags[flagOffset];
    sc        = data_.data[offset];
  }




/// Scalar variable at facet or sector integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& idx, const ScalarVariable& sc )
  {
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offset < data_.data.size() );
    assert( flagOffset < data_.flags.size() );
#endif

    data_.flags[flagOffset] = sc.Flag();
    data_.data[offset] = sc();
  }





/// Scalar & Array variable flag at facet or sector integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& idx ) const
  {
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offsetData.second < data_.flags.size() );
#endif
    
    return data_.flags[offsetData.second];
  }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place>
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>& idx ) const
  {
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offsetData.second < data_.flags.size() );
#endif
    
    return data_.flags[offsetData.second];
  }



/// Vector, Tensor, FlaggedArray variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, int_type i ) const
  {
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );
#endif
    
    return data_.flags[ flagOffset + i ];
 }



template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, int_type i ) const
  {
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );
#endif
    
    return data_.flags[ flagOffset + i ];
 }



template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline VARIABLE_FLAG LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, int_type i ) const
  {
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    const int_type arraySize( idx.dataDepth );
    assert( i < arraySize );
    assert( flagOffset+i < data_.flags.size() );
#endif
    
    return data_.flags[ flagOffset + i ];
  }




/// Scalar & Array variable flag at facet or sector integration point (note that the Array has only a single flag)
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<SCALAR,place>& idx, VARIABLE_FLAG flag )
  {
    static_assert( TypeMatchesVariableType<ScalarVariable,SCALAR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( flagOffset < data_.flags.size() );
#endif

    data_.flags[flagOffset] = flag;
 }



template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>& idx, VARIABLE_FLAG flag )
  {
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);
    
#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
  assert( flagOffset < data_.flags.size() );
#endif

    data_.flags[flagOffset] = flag;
 }



/// Vector, Tensor, FlaggedArray variable flag at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, int_type i, VARIABLE_FLAG flag )
  {
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );
#endif

    data_.flags[ flagOffset + i ] = flag;
  }
  

template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, int_type i, VARIABLE_FLAG flag )
  {
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( i < dim );
    assert( flagOffset+i < data_.flags.size() );
#endif

    data_.flags[ flagOffset + i ] = flag;
  }


template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Status( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, int_type i, VARIABLE_FLAG flag )
  {
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    const int_type arraySize( idx.dataDepth );
    assert( i < arraySize );
    assert( flagOffset+i < data_.flags.size() );
#endif

    data_.flags[ flagOffset + i ] = flag;
  }



/// Vector variable at integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, const VectorVariable<dim>& vc )
  {
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offset+dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );
#endif

    for ( uint32_t i{0u}; i<dim; ++i ) {
         data_.flags[ flagOffset + i ] = vc.Flag(i);
         data_.data[ offset + i ]            = vc[i];
      }
  }




/// Vector variable at facet or sector integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<VECTOR,place>& idx, VectorVariable<dim>& vc ) const
  {
    static_assert( TemplateTypeMatchesVariableType<VectorVariable,VECTOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offset+dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );
#endif

    for ( uint32_t i{0u}; i<dim; ++i ) {
         vc.Flag(i) = data_.flags[ flagOffset + i ];
         vc(i)      = data_.data[ offset + i ];
      }
  }




/// Tensor variable at sector or facet integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, const TensorVariable<dim>& ts )
  {
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offset+dim*dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );
#endif

    for ( uint32_t i{0U}; i<dim; ++i ) {
          data_.flags[ flagOffset + i ] = ts.Flag(i);
          for ( uint32_t j{0U}; j<dim; ++j )
            data_.data[ offset + i*dim + j ] = ts(i,j);
      }
 }


/// Tensor variable at facet or sector integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<TENSOR,place>& idx, TensorVariable<dim>& ts ) const
  {
    static_assert( TemplateTypeMatchesVariableType<TensorVariable,TENSOR>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( offset+dim*dim-1 < data_.data.size() );
    assert( flagOffset+dim-1 < data_.flags.size() );
#endif

    for ( uint32_t i{0U}; i<dim; ++i ) {
          ts.Flag(i) = data_.flags[flagOffset + i];
          for ( uint32_t j{0U}; j<dim; ++j )
            ts(i,j) = data_.data[ offset + i*dim + j ];
      }
  }


/// Array variable at sector or facet integration poin
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>& idx, const ArrayVariable& av )
  {
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);
    const int_type arraySize( idx.dataDepth );

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset< data_.flags.size() );
#endif

    for ( uint32_t i{0u}; i < arraySize; ++i )
      data_.data[ offset + i ]     = av[i];
    data_.flags[ flagOffset ] = av.Flag();
  }





/// Array variables at sector or facet integration points
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<ARRAY,place>& idx, ArrayVariable& av ) const
  {
    static_assert( TypeMatchesVariableType<ArrayVariable,ARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);
    const int_type arraySize( idx.dataDepth );
    av.Resize( idx.dataDepth );

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset< data_.flags.size() );
#endif

    for ( uint32_t i{0u}; i < arraySize; ++i )
      av(i) = data_.data[ offset + i ];
    av.Flag( data_.flags[flagOffset] );
  }



/// FlaggedArray variable at facet or sector integration point
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Store( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, const FlaggedArrayVariable& av )
  {
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);
    const int_type arraySize( idx.dataDepth );

#ifndef NDEBUG  
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset+arraySize-1 < data_.flags.size() );
#endif

    for ( uint32_t i{0u}; i < arraySize; ++i ) {
         data_.data[ offset + i ]      = av[i];
         data_.flags[flagOffset + i ] = av.Flag(i);
      }
  }



/// FlaggedArray variables
template<uint32_t dim, template<uint32_t> class STOREE>
template<PLACEMENT place> 
inline void LocalVariableStorage<dim,STOREE>::Read( uint32_t sector_or_facet, uint32_t ip, const csmp::INDEX<FLAGGEDARRAY,place>& idx, FlaggedArrayVariable& av ) const
  {
    static_assert( TypeMatchesVariableType<FlaggedArrayVariable,FLAGGEDARRAY>::value, "LocalVariableStorage: variable type does not match VARIABLE_TYPE enumeration" );
    static_assert( place == SECTOR_INTEGRATION_POINT || place == FACET_INTEGRATION_POINT ||
                   place == FACE_SECTOR_INTEGRATION_POINT || place == INTER_FACE_SECTOR_INTEGRATION_POINT ||
                   place == FACE_FACET_INTEGRATION_POINT || place == INTER_FACE_FACET_INTEGRATION_POINT,
                  "LocalVariableStorage: STOREE type does not match VARIABLE placement" );

    const STOREE<dim>* const storeePtr = static_cast<const STOREE<dim>*>(this);
    const std::pair<int_type, int_type> offsetData = localVariableDispatch::finiteVolumeIntegrationPointOffsets<place>( storeePtr, sector_or_facet, ip, idx );
    const int_type offset(offsetData.first);
    const int_type flagOffset(offsetData.second);
    const int_type arraySize( idx.dataDepth );
    av.Resize( idx.dataDepth );

#ifndef NDEBUG
    assert( sector_or_facet < storeePtr->Facets() || sector_or_facet < storeePtr->Sectors() );
    assert( ip == 0U ); // one integration point per sector or facet
    assert( av.Size() == idx.dataDepth );
    assert( offset+arraySize-1 < data_.data.size() );
    assert( flagOffset+arraySize-1 < data_.flags.size() );
#endif

    for ( uint32_t i{0u}; i < arraySize; ++i ) {
         av(i) = data_.data[ offset + i ];
         av.Flag( i, data_.flags[flagOffset + i] );
      }
  }



 
} // end csmp

#endif
