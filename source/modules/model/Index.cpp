// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

// ------------------------------------------------------------------
// Index.h
// Created: Mon May 11 15:28:50 MDT 1998
// ------------------------------------------------------------------
#include "Index.h"
#include <iomanip>
#include "TensorVariable.h"
#include "ArrayVariable.h"
#include "FlaggedArrayVariable.h"
#include "IndexTracker.h"

using namespace std;

namespace csmp {

/** comparator less

Provides ordering required by map STL container. Compares the members that identify a variable and its place in the
storage: two Index objects are equivalent here if and only if operator== holds for these members.

@attention an Index that is tracked by the PropertyDatabase changes when variables are added or deleted. Do not use
           tracked Index objects as keys of a std::map or std::set across such changes; key such containers by the
           name of the variable.
*/
bool Index::operator<( const csmp::Index& i ) const noexcept
{
    // Lexicographic ordering — deterministic and correct
    if ( type  != i.type  ) return type  < i.type;
    if ( place != i.place ) return place < i.place;
    if ( index != i.index ) return index < i.index;
    if ( dataDepth  != i.dataDepth  ) return dataDepth  < i.dataDepth;
    if ( flagDepth  != i.flagDepth  ) return flagDepth  < i.flagDepth;
    if ( dataOffset != i.dataOffset ) return dataOffset < i.dataOffset;
    if ( flagOffset != i.flagOffset ) return flagOffset < i.flagOffset;
    return false;   // equivalent
}


/**
@defgroup CSMPglobalFunctions Global CSMP Functions
Functions available globally in the csmp Namespace
 */


/**
@addtogroup CSMPglobalFunctions
@{
*/

/* replaced by constexpr compile-time function
template<typename Var>
VARIABLE_TYPE variableType( const Var& )
 {
    if ( typeid(Var) == typeid(ScalarVariable) )        return SCALAR;

    if ( typeid(Var) == typeid(VectorVariable<1U>) )    return VECTOR;
    if ( typeid(Var) == typeid(VectorVariable<2U>) )    return VECTOR;
    if ( typeid(Var) == typeid(VectorVariable<3U>) )    return VECTOR;

    if ( typeid(Var) == typeid(TensorVariable<1U>) )    return TENSOR;
    if ( typeid(Var) == typeid(TensorVariable<2U>) )    return TENSOR;
    if ( typeid(Var) == typeid(TensorVariable<3U>) )    return TENSOR;

    if ( typeid(Var) == typeid(ArrayVariable) )         return ARRAY;
    if ( typeid(Var) == typeid(FlaggedArrayVariable) )  return FLAGGEDARRAY;

    return static_cast<VARIABLE_TYPE>(UNSPECIFIED);
 }
*/



/** Default constructor

  Assigns an Index of scalar type on the model.
  The index number itself will be set to the maximum
  and hence interpreted as not defined.
  Inline implementation.

*/
Index::Index() 
  : type(SCALAR), 
    place(UNDEFINED), 
    index(std::numeric_limits<int_type>::max()),
    dataDepth(0),
    flagDepth(0),
    dataOffset(0),
    flagOffset(0),
    localVariables(),
    integrationPointVariables(),
    indexTracker(nullptr)
  {}


/** Custom constructor

Neither sets local nor integration point variables and has no option for offsets/depth ( i.e. = 0 )

Assigns an Index with defined type and placement.
Inline implementation.
@param ty the variable type
@param pl the placement
@param idx the index

*/
Index::Index( VARIABLE_TYPE ty, PLACEMENT pl, int_type idx )
  : type(ty), place(pl),
    index(idx), dataDepth(0), flagDepth(0), dataOffset(0), 
    flagOffset(0), localVariables(), integrationPointVariables(), indexTracker(nullptr)
  {}


/** Custom constructor

This should be goto ctor, even though members may be initialized individually through struct
Assigns an Index with defined type and placement.
Inline implementation.

@param ty the variable type
@param pl the placement
@param idx the index
@param datadepth component count, size of variable (scalar 1, vector 2, tensor 3, array #components)
@param dataoffset Offset in of data in variable storage container (implicit dependence on LocalVariableStorage)
@param flagoffset Offset in of flag data in variable storage container (implicit dependence on LocalVariableStorage)
@param lvs LocalVariables of placement pl (only their total depths are kept)
@param ivs IntegrationPointVariables of elements (only their total depths are kept)
*/
Index::Index( VARIABLE_TYPE ty, PLACEMENT pl, int_type idx,
              int_type datadepth, int_type flagdepth, int_type dataoffset, int_type flagoffset,
              const LocalVariables& lvs, const IntegrationPointVariables& ivs )
  : type(ty), place(pl),
    index(idx), dataDepth(datadepth), flagDepth(flagdepth), dataOffset(dataoffset), 
    flagOffset(flagoffset), localVariables(lvs), integrationPointVariables(ivs), indexTracker(nullptr)
  {}




/** Copy constructor

Creates an index based on the provided parameter
@param idx an existing csmp::Index object
@attention asserting specific offsets cannot be done here where the Indices are constructed because they are calculated and assigned later after they keys have been registered with the database.
*/
Index::Index( const csmp::Index& idx ) 
  : type(idx.type), place(idx.place), index(idx.index),
    dataDepth(idx.dataDepth), flagDepth(idx.flagDepth), dataOffset(idx.dataOffset), flagOffset(idx.flagOffset),
    localVariables(idx.localVariables), integrationPointVariables(idx.integrationPointVariables),
    indexTracker(nullptr)
  {
      // attach itself to IndexTracker and vice versa
      if(idx.indexTracker)
        {
          // attach this Index to index tracker of the argument index
          idx.indexTracker->Attach( this, &idx );
          // vice versa
          Attach( idx.indexTracker );
        }
  }


/**
    Move constructor that takes care of index tracker:
    
    For this it follows the following steps:
    
    1. Register the new object (this) with the tracker using the same parameter name as idx.
    2. Store the tracker pointer in this.
    3. Remove idx from the tracker and null out its tracker pointer.
 */
Index::Index( csmp::Index&& idx )
  : type(idx.type), place(idx.place), index(idx.index),
    dataDepth(idx.dataDepth), flagDepth(idx.flagDepth), dataOffset(idx.dataOffset), flagOffset(idx.flagOffset),
    localVariables(idx.localVariables), integrationPointVariables(idx.integrationPointVariables),
    indexTracker(nullptr)
  {
      // attach itself to IndexTracker and vice versa
      if ( idx.indexTracker ) {
           idx.indexTracker->Attach( this, &idx );
           // vice versa
           Attach( idx.indexTracker );
           // reset index-tracker pointer of empty Index object
           idx.Detach();
        }
  }




/**
    Copy assignment

    Takes over the data of idx and its registration with the IndexTracker: afterwards this Index is tracked for the
    same variable as idx, or not tracked at all if idx is not.
*/
Index&  Index::operator=( const csmp::Index& idx )
{
  if ( this != &idx ) {
      type                      = idx.type;
      place                     = idx.place;
      index                     = idx.index;
      dataDepth                 = idx.dataDepth;
      flagDepth                 = idx.flagDepth;
      dataOffset                = idx.dataOffset;
      flagOffset                = idx.flagOffset;
      localVariables            = idx.localVariables;
      integrationPointVariables = idx.integrationPointVariables;
      // The tracking follows the data: this Index gives up the variable it was registered for, and is registered for
      // the variable of idx if idx is tracked. Left registered for its old variable, it would be turned back into that
      // variable by the next update of the index references (PropertyDatabase::UpdateIndexReferences()).
      Detach();
      if( idx.indexTracker ) {
           // attach this Index to index tracker of the argument index
           idx.indexTracker->Attach( this, &idx );
           // vice versa
           Attach( idx.indexTracker );
        }
    }
  return *this;
}




/**
    Move assignment operator
    For this it follows the following steps:
    
    1. Register the new object (this) with the tracker using the same parameter name as idx.
    2. Store the tracker pointer in this.
    3. Remove idx from the tracker and null out its tracker pointer.
*/
Index&  Index::operator=( csmp::Index&& idx )
 {
    // self move safety
    if (this == &idx) return *this;
    type                      = idx.type;
    place                     = idx.place;
    index                     = idx.index;
    dataDepth                 = idx.dataDepth;
    flagDepth                 = idx.flagDepth;
    dataOffset                = idx.dataOffset;
    flagOffset                = idx.flagOffset;
    localVariables            = idx.localVariables;
    integrationPointVariables = idx.integrationPointVariables;
    // the tracking follows the data, as in the copy assignment: give up the previous registration in any case
    Detach();
    if( idx.indexTracker ) {
         idx.indexTracker->Attach( this, &idx );
         // vice versa
         Attach( idx.indexTracker );
         // reset index-tracker pointer of empty Index object
         idx.Detach();
      }

   return *this;
}



/**
 @fn  void Index::UpdateData( const csmp::Index& idx )

 @brief Updates to the data described by idx without updating indexTracker

 @author  P. Lang
 @date  9/26/2012

 @param idx The index to be updated from
 */
void Index::UpdateData( const csmp::Index& idx )
  {
    if ( this != &idx ) {
        type                      = idx.type;
        place                     = idx.place;
        index                     = idx.index;
        dataDepth                 = idx.dataDepth;
        flagDepth                 = idx.flagDepth;
        dataOffset                = idx.dataOffset;
        flagOffset                = idx.flagOffset;
        localVariables            = idx.localVariables;
        integrationPointVariables = idx.integrationPointVariables;
        // MUST NOT BE UPSET: indexTracker = nullptr;
      }
  }




/** Boolean equals operator

@param i an csmp::Index object
@return boolean result of the comparison
@return true if equal
*/
bool Index::operator==( const csmp::Index& i ) const noexcept
{
  return (  type==i.type && place==i.place && index==i.index && dataDepth==i.dataDepth && flagDepth==i.flagDepth && dataOffset==i.dataOffset 
            && flagOffset==i.flagOffset );
}



/** Boolean equals not operator

@return boolean result of the comparison
@return true if not equal
*/
bool Index::operator!=( const csmp::Index& i ) const noexcept
{
  return ( type!=i.type || place!=i.place || index!=i.index || dataDepth!=i.dataDepth || flagDepth!=i.flagDepth || dataOffset!=i.dataOffset 
           || flagOffset!=i.flagOffset );
}


/** Boolean Function that checks if object has been defined

@return true if an index has been assigned
*/
bool Index::IsDefined() const noexcept { return (index != std::numeric_limits<int_type>::max());  }


/// Registers an IndexTracker (does not detach from current!)
void Index::Attach( IndexTracker* newTracker ) { indexTracker = newTracker; }


/// DTor: Detaches intself from IndexTracker
Index::~Index()
  {
    if ( indexTracker != nullptr )
      indexTracker->Detach(this);
  }


/// Detaches itself from IndexTracker (i.e. called upon destruction)
void Index::Detach()
  {
    if ( indexTracker != nullptr ) indexTracker->Detach(this);
    indexTracker = nullptr;
  }




/** CSMP output feature

Out() returns all the internal data that Index needs to access 
variables. These include the type and placement of a variable in the 
finite element mesh and the associated data storage index for the CSMP
'MemoryManager'. 

*/
void Index::Out() const
{
  cout <<"\nIndex::Out: ";
  string str(parseType(type));
  cout <<"\n\tVARIABLE_TYPE: "<< str;
  str = parsePlacement(place);
  cout <<"\n\tPLACEMENT:        "<< str;
  cout <<"\n\tindex:            "<< index;
  cout <<"\n\t\tdata depth:       "<< dataDepth;
  cout <<"\n\t\tflag depth:       "<< flagDepth;
  cout <<"\n\t\tdata offset:      "<< dataOffset;
  cout <<"\n\t\tflag offset:      "<< flagOffset;
  const IndexPlacementFactors factors = indexPlacementFactors( place );
  cout <<"\n\t\toffset factor si: "<< factors.offsetFactorCell;
  cout <<"\n\t\toffset factor se: "<< factors.offsetFactorSector;
  cout <<"\n\t\tip factor FE:     "<< factors.ipFactorCell <<" (1 for element integration point variables).";
  cout <<"\n\t\tip factor sector: "<< factors.ipFactorSector <<" (1 for finite volume sector integration point variables).";
  cout <<"\n\t\tip factor facet:  "<< factors.ipFactorFacet<<" (1 for finite volume facet integration point variables).";
  cout << endl;
}


bool Index::Out( std::fstream& fp ) const
{
  const auto flag_size = sizeof( VARIABLE_FLAG );
  const auto data_size = sizeof( int_type );
  const int8_t var_type( type );
  const int8_t place_type( place );

  fp.write( (char*)&var_type, flag_size );    // VARIABLE_TYPE
  fp.write( (char*)&place_type, flag_size );   // PLACEMENT
  fp.write( (char*)&index, data_size );
  fp.write( (char*)&dataDepth, data_size );
  fp.write( (char*)&flagDepth, data_size );
  fp.write( (char*)&dataOffset, data_size );
  fp.write( (char*)&flagOffset, data_size );
  // The file layout predates the slim Index and is kept: the integration point factors (now derived from the placement) and the
  // seven variable counts of each LocalVariables record (no longer kept in the Index, written as zeros) precede the total depths.
  const IndexPlacementFactors factors = indexPlacementFactors( place );
  const auto writeValue = [&fp, data_size]( int_type value ) { fp.write( (const char*)&value, data_size ); };
  const auto writeDepth = [&writeValue]( const StorageDepth& depth ) {
      for ( auto count{0U}; count < 7U; ++count )   // scalars, vectors, tensors, arrayCount, arrayLength, flaggedArrayCount, flaggedArrayLength
          writeValue( 0U );
      writeValue( depth.totalDataDepth );
      writeValue( depth.totalFlagDepth );
    };
  writeValue( factors.offsetFactorCell );
  writeValue( factors.offsetFactorSector );
  writeValue( factors.ipFactorCell );
  writeValue( factors.ipFactorSector );
  writeValue( factors.ipFactorFacet );
  writeDepth( localVariables );
  writeDepth( integrationPointVariables.ipvCell );
  writeDepth( integrationPointVariables.ipvSector );
  writeDepth( integrationPointVariables.ipvFacet );
  // we don't store pointers

  return true; /// @todo (1-C) Meaningless return statement
}



bool Index::In( fstream& fp )
{
  const auto flag_size = sizeof( VARIABLE_FLAG );
  const auto data_size = sizeof( int_type );
  int8_t var_type   = static_cast<int8_t>( SCALAR );
  int8_t place_type = static_cast<int8_t>( NODE );

  fp.read( (char*)&var_type, flag_size );   // VARIABLE_TYPE
  fp.read( (char*)&place_type, flag_size );  // PLACEMENT
  type = static_cast<VARIABLE_TYPE>( var_type );
  place = static_cast<PLACEMENT>( place_type );

  fp.read( (char*)&index, data_size );
  fp.read( (char*)&dataDepth, data_size );
  fp.read( (char*)&flagDepth, data_size );
  fp.read( (char*)&dataOffset, data_size );
  fp.read( (char*)&flagOffset, data_size );
  // layout as in Out(): the factors follow from the placement and the variable counts are not kept, so both are skipped;
  // PropertyDatabase::UpdateParametersAndDatabase() recomputes depths and offsets after reading
  int_type skipped = 0U;
  const auto readDepth = [&fp, data_size, &skipped]( StorageDepth& depth ) {
      for ( auto count{0U}; count < 7U; ++count )
          fp.read( (char*)&skipped, data_size );
      fp.read( (char*)&depth.totalDataDepth, data_size );
      fp.read( (char*)&depth.totalFlagDepth, data_size );
    };
  for ( auto factor{0U}; factor < 5U; ++factor )
      fp.read( (char*)&skipped, data_size );
  readDepth( localVariables );
  readDepth( integrationPointVariables.ipvCell );
  readDepth( integrationPointVariables.ipvSector );
  readDepth( integrationPointVariables.ipvFacet );
  indexTracker = nullptr; // we don't store pointers

  return true; /// @todo (1-C) Meaningless return statement
}


/**
@defgroup CSMPglobalOperators Global CSMP Operators
Operators available globally in the csmp Namespace
 */


/**
@addtogroup CSMPglobalOperators
@{
*/

/** Custom global ostream operator

@attention Does not output IntegrationPointVariables / LocalVariables

Writes human-readable variable characteristics to given output stream
(use Out() to get all)
 
@param stream The output stream
@param o The csmp::Index object to output
@return Formatted output
*/
ostream& operator<<( ostream& stream, const csmp::Index& o )
 {
    string str(parseType(o.type));
    stream <<" VARIABLE_TYPE: "<< str;
    str  = parsePlacement(o.place);
    stream <<", PLACEMENT: "<< setw(16);
    stream << resetiosflags( ios::adjustfield );
    stream << setiosflags( ios::left ) << str;

#if defined(DEBUG) && defined(CSMP_VARIABLE_STORAGE_DEBUG)
    stream <<" index: "<< o.index <<" ";
    stream <<" data depth: "<< o.dataDepth <<" ";
    stream <<" flag depth: "<< o.flagDepth <<" ";
    stream <<" data offset: "<< o.dataOffset <<" ";
    stream <<" flag offset: "<< o.flagOffset <<" ";
    const IndexPlacementFactors factors = indexPlacementFactors( o.place );
    stream <<" offset factor si: "<< factors.offsetFactorCell <<" ";
    stream <<" offset factor se: "<< factors.offsetFactorSector <<" ";
    stream <<" ip factor si: "<< factors.ipFactorCell <<" ";
    stream <<" ip factor se: "<< factors.ipFactorSector <<" ";
    stream <<" ip factor fa: "<< factors.ipFactorFacet <<" ";
#endif

    stream << resetiosflags( ios::adjustfield );
    return stream;
 }
 
 
 
 
/** Custom global istream operator

@attention Does not instantiate IntegrationPointVariables / LocalVariables

Provides formatted input to a given stream
@param stream The input stream
@param o The csmp::Index object to intput
@return Formatted intput
*/
istream& operator>>( istream& stream, csmp::Index& o )
 {
    string input;
    
    // type 
    stream >> input;
    o.type = parseType( input.c_str() );
    input.erase( input.begin(), input.end() );

    // placement 
    stream >> input;
    o.place = parsePlacement( input.c_str() );
    input.erase( input.begin(), input.end() );

    // index 
    stream >> o.index;

    // depth
    stream >> o.dataDepth;
    stream >> o.flagDepth;

    // offset
    stream >> o.dataOffset;
    stream >> o.flagOffset;
    // the five integration point factors follow from the placement
    Index::int_type factor = 0U;
    for ( auto i{0U}; i < 5U; ++i )
        stream >> factor;

    return stream;     
 } // end 

/**
@}
*/


} // end namespace csmp
