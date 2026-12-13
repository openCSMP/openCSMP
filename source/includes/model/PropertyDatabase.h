// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/*! \file PropertyDatabase.h */

#ifndef CSMP_PROPERTY_DATABASE_H
#define CSMP_PROPERTY_DATABASE_H

#include <iostream>
#include <fstream>
#include <map>
#include <unordered_map>
#include <string>
#include <list>
#include <vector>
#include <set>
#include <initializer_list>
#include "Parameter.h"
#include "Index.h"
#include "IndexTracker.h"

namespace csmp {

/**
@brief Registry of the variables that are known at compile time through a variable set, i.e. a header file in
       non-GIT-files/ written by PropertyDatabase::WriteVariableSetToHeaderFile().

Every variable set registers the names of its variables here when the program starts (before main), once for each
variable set header that is included in a translation unit of the program. PropertyDatabase::DeleteProperty() and
Model::DeleteProperty() refuse to delete a registered variable: the compile-time keys csmp::INDEX<TYPE,PLACE> of a
variable set would otherwise refer to a variable that no longer exists, or to another variable after the indices
have been renumbered.

@return the names of the variable sets, per variable name
*/
inline std::map<std::string,std::set<std::string>>& CompileTimeVariables()
 {
    static std::map<std::string,std::set<std::string>> variables;  // constructed on first use: safe during static initialisation
    return variables;
 }

/// registers the variables of a variable set (called by the variable set headers); returns true
inline bool RegisterVariableSet( const char* variable_set_name, std::initializer_list<const char*> variable_names )
 {
    for ( const char* name : variable_names )
      CompileTimeVariables()[name].insert( variable_set_name );
    return true;
 }

/// names of the variable sets included in the program that contain the variable (empty if there is none)
inline std::set<std::string> VariableSetsContaining( const std::string& variable_name )
 {
    const auto it( CompileTimeVariables().find( variable_name ) );
    return it == CompileTimeVariables().end() ? std::set<std::string>{} : it->second;
 }

class ScalarVariable;
template<uint32_t> class VectorVariable;
template<uint32_t> class TensorVariable;
class ArrayVariable;
class FlaggedArrayVariable;
                                        
/**
 
@brief Specifications of the variables used by the current model, i.e.
name, notation, SI-unit, placement, type etc.

@author S. K. Matthaei
@author P. Lang
@date 1994-2012

@section PropertyDatabase_h_motivation Motivation
 
To manage access to physical variables in the numerical simulation.
Depending on their purpose such variables have a different type
such as scalar, vector, tensor or array.
In addition, they have a different placement in the mesh:
model, region, element node etc.
Thus, housekeeping is required to keep track of such different variables.
Firstly, one must be able to search for them by name. 
Secondly, their values have to be checked against a physically
meaningful range. Thirdly, one needs to know how a variable was 
defined (as a scalar, vector or tensor) and at which locations in a
discretization it shall be computed (nodes, integration points or
elements etc.). To accomplish this
there must be a unique access key for each variable 
in order to retrueve it in a
computationally efficient way. 
 
 
@section PropertyDatabase_h_design Design Intent

The design intent of the PropertyDatabase is to have 
a single object in the CSMP code which manages the physical 
variables of a simulation and can be queried for their type,
placement, and property index. These three characteristics
combine into the structure csmp::Index
which serves the role of an access keys to distributed
variable values. 

The records in the PropertyDatabase are Parameter class instances
which contain the variable name, its csmp::Index, and a physically 
meaningful range for each variable. This range can be queried to test 
whether implausible results were computed. 

Finally, the database must ascertain uniqueness of the variable 
'string' identifiers and allow to retrieve these in a reverse approach,
starting from the inside of a computation in which only the efficient 
access keys are known. This capability is needed for error reporting. 

The creation or deletion of variables at runtime is a further task
of the PropertyDatabase.
 
 
@section PropertyDatabase_h_structure Structure

The PropertyDatabase represents a binary tree of fixed-size
physical-variable records which are accessed via name strings. 
Access of variable specifications benefits from the tree structure, but
the reverse search for a variable name using the csmp::Index as a key
has a linear time complexity. Due to the typically small number of 
physical variables in a model, this is not important. 
 
 
@section PropertyDatabase_h_participants Participants
 
The PropertyDatabase uses Parameter class objects as variable records.
These are accessed by the variable names which are stored in std::string
objects. 
 
 
@section PropertyDatabase_h_collaborations Collaborations

The PropertyDatabase is a data member of the Model object
and collaborates with Index and Parameter records.

@attention The PropertyDatabase does not store any variable values!
These are stored in the LocalVariableStorage associated
with the basic tree objects: Node, Element, etc.

 
@section PropertyDatabase_h_consequences Consequences

As is described in the CSMP User's Guide, properties of a physical 
variable and csmp::Index structures can be obtained from the 
PropertyDatabase. As additional functionality, the PropertyDatabase
can be used for unit conversions and to add or delete physical
variables at runtime.
 
 
@section PropertyDatabase_h_implementation Implementation 

The PropertyDatabase contains an STL map of variable names serving
as keys to Parameter objects which hold the variable specifications. 
The variable names are stored in the map in alphabetical order and
the map is initialized from a text file when the PropertyDatabase is
constructed. After all variable records have been added to the map, they are
counted and csmp::Index.index integers are issued. These indices are used 
to access the right LocalVariableStorage object. 
 
 
@section PropertyDatabase_h_examples Application Examples

An example of a variable entry in the text input file which is read by
the constructor to initialize the PropertyDatabase, is shown below: 
 
@code
name  parameter  unit  index  min.  max.  place  usage  explanation  reference
									
fluid pressure PF Pa 1 0.00E+00	1.00E+10 node	absolute value	fluid pressure at node	alpha version doc
@endcode
 
In this example, the string 'fluid pressure' defines the variable name which is
used in the top level interfaces of the Model, the Algorithm, Interrelation
or Visitor objects. The second variable 'PF' is an abbreviation which relates this
variable name to the notation which the modeler uses in his/her equations.
'index' defines the variable type: '1' for a scalar, '2' for a vector,
and '3' for a tensor variable. The following two floating point values in
scientific notation, define a physically meaningful range for the variable, 
and the third parameter denotes the variable placement in the finite-element 
mesh. 
 
The second examples illustrates how to get a csmp::Index from a variable name: 
 
@code
// get a reference to the property database from the Model
const PropertyDatabase<dim>&  p_ref = moab.Database();
// get the access key for the variable "fluid pressure"
csmp::Index property_key = p_ref.StorageKey("fluid pressure");
@endcode
 
This code retrieves the csmp::Index from the variable database. Typically,
one retrieves the property key only once if one needs to access 
variable values. Once the key is established it can be used instead
of the property name for fast property access. 

@section arrayVariables Array Variables

Worth mentioning is the variable file syntax for ArrayVariable handling. Array variables
are created by assigning a number greater than 3 where the variable type is specified. The number
indicates the size of the array, which as of now (9/3/2012) may not be changed at runtime.
@code
element array				EA	  X	  22	0.	1.	element
@endcode
here we instantiated an array on the element of size 22. So to recap the variable type options:
  1 .. ScalarVariable
  2 .. VectorVariable
  3 .. TensorVariable
  4 to max<uint32_t> ArrayVariable of that size
  
 @attention in addition to the old numbered style a the new way of reading variable types is now supported:
  The type's can be represented by name and size specification
  For types SCALAR, VECTOR, TENSOR there is no need to specify the size
  For ARRAY and FLAGGEDARRAY size should be specified after the "space" following the name of the variable,, e.g. ARRAY 1000, FLAGGEDARRAY 2,
  but SCALAR, VECTOR, TENSOR
  
 @note name of the variable is not case sensitive, i.e. one can put FlaggedArray or FLAGGEDARRAY or flaggedarray

@section PropertyDatabase_h_variableSets Variable Sets

A variable set is a struct in namespace csmp::variables with one compile-time key csmp::INDEX<TYPE,PLACE> per
variable, for code that needs the keys of many variables with their type and placement known at compile time (e.g.
csmp::ExplicitTransport uses csmp::variables::VariableSet_TracerTransfer). Its header is written by
WriteVariableSetToHeaderFile() from the database read from a variable file, which is the single source of truth of
the set:

@code
const PropertyDatabase<3U> db( "VariableSet_TracerTransfer-variables.txt" );
db.WriteVariableSetToHeaderFile( "VariableSet_TracerTransfer.h", "VariableSet_TracerTransfer" );
...
const variables::VariableSet_TracerTransfer keys( model.Database() );   // throws if model lacks a variable or it differs
const double porosity = element.Read( keys.key_PHI );
@endcode

- The member of a variable is key_<notation>, so that notations must be unique C++ identifiers. Members are grouped
  by the optional 'explanation' column and commented with name and unit.
- The constructor takes the keys from the database of a model and throws a csmp::Exception if a variable is missing
  or its type, placement or (arrays) length differ from the variable file.
- Each header registers the names of its variables before main (RegisterVariableSet(), CompileTimeVariables()).
  DeleteProperty() and Model::DeleteProperty() throw instead of deleting a variable of a set that is included
  in the program, because its keys would be invalidated.
- The committed sets are in non-GIT-files/ with their variable files in tests/dataset. They must not be edited by
  hand: VariableSetHeaders_Test fails while a header differs from its variable file (see non-GIT-files/README.md).

VariableManagement_Example shows the whole workflow; see also @ref concept_variable_sets.

*/
template<uint32_t dim>
class PropertyDatabase  {
 public:
   PropertyDatabase();
   /// reads all variables from variables text file
   explicit PropertyDatabase( const char* variablesFileName );
   /// reads all variables from binary variables file unless a subset of variables is supplied for the reading
   PropertyDatabase( const char* variablesBinaryFileName, const std::set<std::string>& subset_variables );
   PropertyDatabase( const PropertyDatabase<dim>& );
   ~PropertyDatabase();
   PropertyDatabase<dim>& operator=( const PropertyDatabase<dim>& p );

   const char*      VariablesFile() const;
   csmp::Index      StorageKey( const char* property_name ) const;
   csmp::Parameter  Parameter( const char* property_name ) const;
   PLACEMENT        Placement( const char* property_name ) const;
   uint32_t         Index( const char* property_name ) const;
   VARIABLE_TYPE    Type( const char* property_name ) const;
   uint32_t         Components( const char* property_name ) const;
   const char*      Name( const csmp::Index& idx ) const;
   const char*      Unit( const char* property_name ) const;
   const char*      Usage( const char* property_name ) const;
   bool             IsDefined( const char* property_name ) const;
   bool             IsDefined( const csmp::Index& idx ) const;
   void             RangeOf( const char* property_name, double& min, double& max ) const;
   void             SetRangeOf( const char* property_name, double vmin, double vmax );
   double           LowerLimitOf( const char* property_name ) const;
   double           UpperLimitOf( const char* property_name ) const;

   // range checking
   /// prints details of the range check to screen and terminates program is value is out of range
   void           CheckRange( const char* property_name, double& var ) const;
  
   /// checks value against the range specified in the database; @note not fast; use only for selected values
   bool           CheckRange( const char* property_name, const ScalarVariable& ) const;
  
   /// checks whether the magnitude of the specified variable value is within database range
   bool           CheckRange( const char* property_name, const VectorVariable<dim>& ) const;
  
   /// checks whether the determinant of the tensor is within range assuming that it is symmetric, diagonally dominant
   bool           CheckRange( const char* property_name, const TensorVariable<dim>& ) const;
  
   /// L1 norm of the supplied arrays
   bool           CheckRange( const char* property_name, const ArrayVariable& ) const;
   bool           CheckRange( const char* property_name, const FlaggedArrayVariable& ) const;
  
   LocalVariables             LocalVariablesAt( PLACEMENT within ) const;
   IntegrationPointVariables  IntegrationPointVariablesAt( PLACEMENT within ) const;
  
   void                       VariableCountAt( PLACEMENT within, uint32_t& scalars,
                                               uint32_t& vectors, uint32_t& tensors,
                                               uint32_t& arrayCount, uint32_t& arrayLength ) const;
   
   double       UnitConversionFactor( const char* current_system, 
                                        const char* desired_system, 
                                        const char* unit ) const;

   /// adding a property at runtime from the command line (NB: you should call method CreateProperty() of model to do this)
   csmp::Index    AddProperty();    

   csmp::Index    AddProperty( const char* property_name, const char* notation, const char* unit, uint32_t last_max_index,
                               VARIABLE_TYPE, PLACEMENT, uint32_t vsize = 1,
                               double vmin=-1.0e+30 , double vmax=1.0e+30 , std::string usage="???" );

   csmp::Index    AddProperty( const char* property_name, const char* notation, const char* unit,
                               VARIABLE_TYPE, PLACEMENT, uint32_t vsize = 1,
                               double vmin=-1.0e+30 , double vmax=1.0e+30, std::string usage="???" );
                                   
   /// deletes a variable; throws a csmp::Exception if it is a member of a variable set included in the program (see CompileTimeVariables())
   void           DeleteProperty( const char* property_name ); 

   /// renumbers Parameters in list
   void   UpdateParametersAndDatabase();

   std::map<std::string,csmp::Parameter>::const_iterator  Begin() const;
   std::map<std::string,csmp::Parameter>::const_iterator  End() const;

   std::map<PLACEMENT,std::map<VARIABLE_TYPE,uint32_t> >::const_iterator  VariableCountBegin() const;
   std::map<PLACEMENT,std::map<VARIABLE_TYPE,uint32_t> >::const_iterator  VariableCountEnd() const;
   
   const IndexTracker& VariableIndexes() const { return indexTracker_; }

   void   FlushToScreen() const;
   void   FlushToScreen( const char* propname ) const;
   void   ListVariableNames() const;
   void   ListKeys( std::list<csmp::Index>& keys ) const;
   void   ListVariables() const;
   void   ListVariables( std::map<std::string,csmp::Index>& props ) const;
   void   ListVariables( const std::set<std::string>&, std::set<PLACEMENT>& props ) const;
   uint32_t ListVariables( PLACEMENT place, std::map<std::string,csmp::Index>& props ) const;
   uint32_t ListVariables( PLACEMENT place, std::set<std::string>& props ) const;
   uint32_t ListVariables( PLACEMENT, VARIABLE_TYPE, std::set<std::string>& props ) const;

   uint32_t VariableCount( PLACEMENT )                  const;
   uint32_t VariableCount( VARIABLE_TYPE )              const;
   uint32_t VariableCount( PLACEMENT, VARIABLE_TYPE )   const;
   uint32_t VariableCount()                             const;

   uint32_t ArrayLengthTotal( PLACEMENT place ) const;
   void   ArrayLengths( PLACEMENT place, std::vector<uint32_t>& arrayLengths ) const;

   uint32_t FlaggedArrayLengthTotal( PLACEMENT place ) const;
   void   FlaggedArrayLengths( PLACEMENT place, std::vector<uint32_t>& arrayLengths ) const;
   
   bool   WriteVariablesFile( const char* fileName ) const;
   
   /// writes a variable set: header file with a compile-time key INDEX<type,placement> per variable (see .cpp); false if it cannot be generated
   bool   WriteVariableSetToHeaderFile( const char* header_file, const char* variable_set_name ) const;

   /// write current content of database to screen
   void   Out() const;
   
   /// write current Index objects in Model to screen including  state (values of stored variables)
   void   IndexTrackerOut() const { indexTracker_.Out(); }

   bool   BinaryOut( const char* fileName ) const;
   bool   BinaryOut( std::fstream& fp ) const;
   bool   BinaryIn( const char* fileName, const std::set<std::string>& subset_variables );
   bool   BinaryIn( std::fstream& fp, const std::set<std::string>& subset_variables );

   void   Verbose(bool verbose) { this->verbose_=verbose; }
   bool   Verbose() { return this->verbose_; }

 private:
  
   void   Initialize( const char* variables_file );
   void   InitializeCount();
   void   InitializeVariableTypeCount( std::map<VARIABLE_TYPE,uint32_t>& );
   size_t CountVariables();
   void   AttachIndices();
   void   UpdateIndexReferences();
   void   DetachIndices( std::string parameterName );
   void   AssignVariableIndices();
   void   TextToBinaryFile( const char* text_database_file, bool echo_to_screen=false );
   void   EstablishIndexLocalAndIntegrationPointVariables();
   void   EstablishIndexOffsets();
   void   EstablishScalarOffsets( PLACEMENT within );
   void   EstablishVectorOffsets( PLACEMENT within );
   void   EstablishTensorOffsets( PLACEMENT within );
   void   EstablishArrayOffsets( PLACEMENT within );
   void   EstablishFlaggedArrayOffsets( PLACEMENT within );
   void   EstablishVariableTypeDependentProperties( int vtype, csmp::Index& key ) const;
   void   EstablishVariableTypeDependentProperties( int vtype, uint32_t size, csmp::Index& key ) const;
   void   EstablishVariableTypeDependentProperties( std::string type, csmp::Index& key ) const;
  
   void   VariableCount( PLACEMENT within, uint32_t& scalars, uint32_t& vectors, uint32_t& tensors,
                         uint32_t& arrayCount, uint32_t& arrayLength, uint32_t& flaggedArrayCount,
                         uint32_t& flaggedArrayLength ) const;
  
   IntegrationPointVariables  ElementIntegrationPointVariables() const;
   IntegrationPointVariables  FaceIntegrationPointVariables() const;
   IntegrationPointVariables  InterFaceIntegrationPointVariables() const;

 private:
 
   const uint32_t vectorFlags, tensorFlags;
   bool verbose_;
   std::string  physvarsFile;
   std::map<PLACEMENT,std::map<VARIABLE_TYPE,uint32_t> > variableCount_; ///< all placements and variable types in here
   std::map<std::string,csmp::Parameter>  propList_; ///< all parameters (and with those the indices)
   IndexTracker indexTracker_; ///< used to keep track of all index references and update indices after runtime changes
};


/// counts variables in PropertyDatabase that are placed on finite volumes
template<uint32_t dim>
uint32_t finiteVolumeVariables( const PropertyDatabase<dim>& );

} // csmp

#endif


