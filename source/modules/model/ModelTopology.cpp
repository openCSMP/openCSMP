// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "ModelTopology.h"
#include "ModelSubDomain.h"
#include "Exception.h"
#include "ErrorHandler.h"
#include "CSMP_mathUtilities.h"
#include "Standard_IO_Handler.h"
#include "TextFileIO.h"
#include "VSet.h"
#include "CSMP_ElementSpecifications.h"
#include "FiniteElement.h"
#include "Box.h"
#include "ConsecutiveSequenceChecker.h"

#include <sstream>

using namespace std;

namespace csmp {

ModelTopology::ModelTopology( bool isoparametric_element_mesh )
 : model_name_("not initialized"),
   isoparametric_mesh_(isoparametric_element_mesh)
 {
 }


ModelTopology::ModelTopology( const char* model_name,
                              bool isoparametric_element_mesh )
 : model_name_(model_name),
   isoparametric_mesh_(isoparametric_element_mesh)
 {
 }





/** Writes all the currently stored topological information to standard output, i.e. the screen.
*/
void  ModelTopology::Out() const
 {
    if ( model_domains_.empty() ) {
         cout <<"\nModelTopology::Out: Topology of '"<< model_name_;
         cout <<"' is not defined."<< endl;
         return;
      }

    cout <<"\nModelTopology::Out: Model: '"<< model_name_ <<"' with "<< Cells() <<" elements."<< endl;
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      {
         cout <<"\nDomain: '"<< (*it).first <<"' of ";
         for ( set<string>::const_iterator sit=(*it).second.first.begin();
               sit!=(*it).second.first.end(); sit++ ) cout << (*sit) <<" ";
         if ( isoparametric_mesh_ )
           cout <<" isoparametric finite elements";
         else
           cout <<" finite elements";
         cout <<"\nNumber of elements in region: "<< (*it).second.second.size();
         cout <<"\nCell ID numbers (0..n-1): "<< endl;
         // print elements only for regions with less than 100 cells
         if ( distance( (*it).second.second.begin(), (*it).second.second.end() ) <= 100 ) {
             for ( auto lit=(*it).second.second.begin(); lit!=(*it).second.second.end(); lit++ )
               cout << (*lit) <<" ";
           }
         else cout << *(*it).second.second.begin() <<".."<< *(*it).second.second.rbegin();
         cout << endl;
      }

    cout << endl;

 } // end Out


/**

Writes all the currently stored topological information to a user
specified text file. If no information is present when the method
is called, a message is printed to screen instead of writing
an output file.

@param output_file The name of the textfile which will either be newly created or
overwritten.
@param header If not empty, outputs this header before the topological information.
*/
void  ModelTopology::Out( const char* output_file, const std::string header ) const
 {
    if ( model_domains_.empty() ) {
         cout <<"\nModelTopology::Out: Topology of '"<< model_name_;
         cout <<"' is not defined. No output is written to '"<< output_file <<"'"<< endl;
         return;
      }
    ofstream  ofs( output_file );

    if( !header.empty() ) {
        ofs << header << endl;
    }
    ofs <<"\nModelTopology::Out: Model: '"<< model_name_ <<"'"<< endl;
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      {
         ofs <<"\nDomain: '"<< (*it).first <<"' of ";
         for ( set<string>::const_iterator sit=(*it).second.first.begin();
               sit!=(*it).second.first.end(); sit++ ) ofs << (*sit) <<" ";
         ofs <<" finite elements";
         ofs <<"\nNumber of elements in region: "<< (*it).second.second.size();
         ofs <<"\nCell ID numbers: "<< endl;
         for ( auto lit=(*it).second.second.begin(); lit!=(*it).second.second.end(); lit++ )
           ofs << (*lit) <<" ";
         ofs << endl;
      }

    ofs << endl;
 }


/**
    Reads topological information from a user specified text file. Format is as
    produced by method ModelTopology::Out().

    @param file_dot_asc The name of the textfile containing topological information
    to be read.
*/
bool ModelTopology::InputFromTextFile( const char* file_dot_asc )
{
    string file( file_dot_asc );
    if ( file.rfind( ".asc" ) != file.length() - 4 )
        file += ".asc";

    ifstream ifs( file.c_str() );
    if ( !ifs.is_open() ) return false;

    // Erasing all regions
    Erase();

    // lines are read into a std::string: the cell-ID line of a domain holds all its IDs
    // and is therefore of arbitrary length; a trailing '\r' (Windows line end) is removed
    string text_line;
    auto readLine = [&ifs, &text_line]() {
        getline( ifs, text_line );
        if ( !text_line.empty() && text_line.back() == '\r' ) text_line.pop_back();
    };
    auto isComment = [&text_line]() { return isCommentLine( text_line.data() ); };

    // ========================================================================
    // Skip comment lines to find model name line
    // ========================================================================
    do readLine();
    while ( isComment() && !ifs.eof() );

    // Skip the blank line before model name
    readLine();

    // Extract model name from: "ModelTopology::Out: Model: 'name'"
    {
        const string line( text_line );
        const string::size_type pos1 = line.find( '\'' );
        assert( pos1 != string::npos );
        const string::size_type pos2 = line.rfind( '\'' );
        assert( pos2 != string::npos && pos2 != pos1 );
        model_name_ = line.substr( pos1 + 1, pos2 - pos1 - 1 );
    }

    while ( !ifs.eof() )
    {
        // ====================================================================
        // Skip comment lines and blank lines to find next domain header
        // ====================================================================
        do readLine();
        while ( !ifs.eof() && ( text_line.empty() || isComment() ) );

        if ( ifs.eof() ) break;

        // ====================================================================
        // Parse domain name and element types from:
        // "Domain: 'name' of TYPE1 TYPE2 finite elements"
        // ====================================================================
        {
            const string line( text_line );

            const string::size_type pos1 = line.find( '\'' );
            if ( pos1 == string::npos ) break;

            const string::size_type pos2 = line.find( '\'', pos1 + 1 );
            assert( pos2 != string::npos );
            const string domain_name = line.substr( pos1 + 1, pos2 - pos1 - 1 );

            // Extract element types: everything between "of " and " finite"
            const string::size_type of_pos     = line.find( " of ", pos2 );
            const string::size_type finite_pos = line.find( " finite", of_pos );
            assert( of_pos != string::npos && finite_pos != string::npos );

            set<string> etypes;
            {
                const string types_str = line.substr( of_pos + 4,
                                                      finite_pos - of_pos - 4 );
                istringstream types_stream( types_str );
                string etype;
                while ( types_stream >> etype )
                    etypes.insert( etype );
            }

            // ================================================================
            // Parse number of elements from:
            // "Number of elements in region: N"
            // ================================================================
            readLine();
            const size_t nb_el = [&]() -> size_t {
                const string num_line( text_line );
                const string::size_type colon_pos = num_line.rfind( ':' );
                assert( colon_pos != string::npos );
                return stoul( num_line.substr( colon_pos + 1 ) );
            }();

            // ================================================================
            // Skip "Cell ID numbers:" label line
            // ================================================================
            readLine();  // "Cell ID numbers:"

            // ================================================================
            // Read the actual cell IDs from the NEXT line
            // ================================================================
            readLine();  // "0 1 2 3 ..." (all IDs of the domain on one line)

            vector<size_t> cell_ids;
            cell_ids.reserve( nb_el );
            {
                istringstream id_stream( text_line );
                size_t cell_id;
                while ( id_stream >> cell_id )
                    cell_ids.push_back( cell_id );
            }

            if ( cell_ids.size() != nb_el )
            {
                string msg( "expected " );
                msg += to_string( nb_el );
                msg += " cell IDs for domain '";
                msg += domain_name;
                msg += "' but read ";
                msg += to_string( cell_ids.size() );
                throw csmp::Exception( ERROR,
                                       "ModelTopology::InputFromTextFile",
                                       msg.c_str() );
            }

            model_domains_.insert(
                make_pair( domain_name,
                           make_pair( etypes, cell_ids ) )
            );
        }
    }

    cout << "\nModelTopology::InputFromTextFile: ModelTopology successfully "
         << "read from: " << file << endl;

    return true;

} // end InputFromTextFile




void   ModelTopology::ModelName( const char* name )
  {
     model_name_ = name;
  }
  
  
string ModelTopology::ModelName() const
 {
    return string(model_name_);
 }

size_t  ModelTopology::ModelDomains() const
 {
    return model_domains_.size();
 }



/**

Loops over the contained elements testing whether the model consists
entirely of line elements, i.e., linear, quadratic or cubic bars.  

@return If the model consists entirely of line elements, LineModel() returns
true, else it returns false.  

*/
bool ModelTopology::LineModel() const
 {
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( set<string>::const_iterator sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ )
        if ( fem_specs::SurfaceElement( (*sit) ) || fem_specs::VolumeElement( (*sit) ) ) return false;
    return true;
 }


/**
 
If the model consists entirely of line and surface type elements it
is considered as a surface model. This is checked by the SurfaceModel().
Surface elements are triangles and quadrilaterals.  
 
@return bool reporting whether the model consists entirely of surfaces.

The method returns true if the model consists entirely of line and 
surface elements, else false is returned.  
*/
bool ModelTopology::SurfaceModel() const
 {
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( set<string>::const_iterator sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ )
        if ( fem_specs::VolumeElement( (*sit) ) ) return false;
    return true;
 }




/**
 
The models is considered a solid if it contains volume elements, even 
if these do not enclose contiguous domains and are mixed with surfaces.
 

@return If the model contains volume elements, i.e., tetrahedra, hexahedra,
pyramids or prisms, the method returns true, else false.  
*/
bool ModelTopology::SolidModel() const
 {
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( auto sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ )
        if ( fem_specs::VolumeElement( (*sit) ) ) return true;
      
    return false;
 } 



/**

The minimum spatial dimension of a model region is taken to be one if it
consists of line elements, and 2 or 3 if it is made up entirely of surface 
or volume elements, respectively. For regions that contain lines, surfaces
and or volumes, the elements of highest spatial dimensionality determine
the result. Still, this result is only a minimum estimate, because 
line and surface elements also exist in 3D space.  

@param region The method takes to model region name as input argument.

@return  The method returns the minimum spatial dimension of the target region.
For line elements this is 1, for surfaces 2, and for volumes 3.  

If the region cannot be found, the spatial dimension of the model will
be returned in stead.  

@section ModelTopology_cpp_messages Messages

When the region cannot be found, the method will report an error.  
*/
size_t  ModelTopology::MinimumSpatialDimensionOfDomain( const char* region ) const
 {
    // 1. finding the target region in the current model
    string target_region(region);
    auto  it(model_domains_.find(target_region));
    
    if ( it == model_domains_.end() )
      throw csmp::Exception( ERROR, "ModelTopology::MinimumSpatialDimensionOfDomain",
                            "Target region could not be found; returning dim of entire model." );
    
    // if the target region exists, its element types are used to establish
    // its minimum spatial dimension
    uint32_t min_dim(numeric_limits<uint32_t>::max());
     
    for ( set<string>::const_iterator sit=(*it).second.first.begin();
          sit!=(*it).second.first.end(); sit++ )
      min_dim = min( min_dim, fem_specs::MinimumSpatialDimension(*sit) );
      
    return min_dim;  

 } // end MinimumSpatialDimensionOfDomain




/**

A finite element mesh can either be treated as isoparametric (using
a local coordinates system to define the interpolation functions and numeric integration) or as
standard. straight-sided elements defined in physical space.
CSMP uses different element type names to differentiate
the two families of elements. Thus it is important to let it know your the desired approach
as this will later affect the FEM formulation and available integrals.

The default is 'isoparametric' elements.

@return This method returns whether the current model is treated as
isoparametric or not.
*/
bool ModelTopology::IsoparametricFiniteElements() const
 {
    return isoparametric_mesh_;

 } // end IsoparametricElements




/**

Instructs the ModelTopology class to treat the contained finite elements
as isoparametric, i.e. as finite elements with local interpolation functions
and using numeric integration.
*/
void ModelTopology::UseIsoparametricFiniteElementTypes()
 {
    isoparametric_mesh_ = true;
 }



/**
Returns the order of the finite-element interpolation functions of
the current finite-element model.

@return If all elements have the same interpolation order, it is returned
as an unsigned integer (1=linear, 2=quadratic, 3=cubic). If the order
varies 0 is returned.

@section ModelTopology_cpp_implementation Implementation

Cubic interpolation is currently not tested for.

@section ModelTopology_cpp_messages_2 Messages

The method tests whether elements of different order appear in the mesh
(a no-no) and report this as an error.
 */
size_t ModelTopology::InterpolationOrder() const
 {
    bool linear_ipol(false), quadratic_ipol(false), cubic_ipol(false);

    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( set<string>::const_iterator sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ ) {
           if ( fem_specs::LinearElement( fem_specs::CSMP_Type(*sit) ) )    linear_ipol    = true;
           if ( fem_specs::QuadraticElement( fem_specs::CSMP_Type(*sit) ) ) quadratic_ipol = true;
           if ( fem_specs::CubicElement( fem_specs::CSMP_Type(*sit) ) )     cubic_ipol     = true;
        }

    if ( linear_ipol && quadratic_ipol )
      cout <<"\nModelTopology::InterpolationOrder: Warning: \
                Model contains linear and quadratic elements at the same time !"<< endl;

    if ( quadratic_ipol && cubic_ipol )
      cout <<"\nModelTopology::InterpolationOrder: Warning: \
                Model contains cubic and quadratic elements at the same time !"<< endl;

    if ( linear_ipol && cubic_ipol )
      cout <<"\nModelTopology::InterpolationOrder: Warning: \
                Model contains cubic and linear elements at the same time !"<< endl;

    if ( linear_ipol )    return 1U;
    if ( quadratic_ipol ) return 2U;
    if ( cubic_ipol )     return 3U;

    cout <<"\nModelTopology::InterpolationOrder: ERROR: Interpolation order could not ";
    cout <<" be identified for one of the elements; returning 0."<< endl;

    return 0U;
 }

/**
 
The method checks the order of the finite element interpolation functions
of the current model.  

@return If all the element types in the current model use linear interpolation
the method returns true, else it returns false.  
 */
bool ModelTopology::LinearElementMesh() const
 {
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( set<string>::const_iterator sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ )
        if ( !fem_specs::LinearElement( fem_specs::CSMP_Type(*sit) ) ) return false;
    return true;
 }

/**
 
The method checks the order of the finite element interpolation functions
of the current model.  

@return If all the element types in the current model use linear interpolation
the method returns true, else it returns false.  
*/
bool ModelTopology::QuadraticElementMesh() const
 {
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( set<string>::const_iterator sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ )
        if ( !fem_specs::QuadraticElement( fem_specs::CSMP_Type(*sit) ) ) return false;
    return true;
 }


/**

Returns the names of ANSYS finite-element types used in the current
model to the supplied list of strings.

The list is not emptied before the element types are written to
it.

@return A set of integers or strings into which the current ANSYS element types will
be inserted.
*/
size_t  ModelTopology::FiniteElementTypes( set<string>& etypes ) const
 {
     for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
       for ( set<string>::const_iterator sit=(*it).second.first.begin();
             sit!=(*it).second.first.end(); sit++ )
         etypes.insert( (*sit) );
     return etypes.size();
 }

size_t  ModelTopology::FiniteElementTypes( set<CSMP_FEM_TYPE>& etypes ) const
 {
     for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
       for ( auto sit=(*it).second.first.begin(); sit!=(*it).second.first.end(); sit++ )
         etypes.insert( fem_specs::CSMP_Type(*sit) );
     return etypes.size();
 }



/** Cheanges the element type from CSMP_Type as specified in CSMP_ElementSpecifications
    to user defined type.

@section ModelTopology_cpp_arguments Input Arguments

Use, for example, to convert linear tetrahedra into quadratic tetrahedra. AP.  
*/
void ModelTopology::ChangeCellType( const string& old_element_type,
                                       string new_element_type )
{
  ErrorHandler&  csmp_error( ErrorHandler::Instance() );
  size_t         counter(0U);
  
  for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
  {
     set<string> new_set;
     for ( set<string>::iterator sit=(*it).second.first.begin();
            sit!=(*it).second.first.end(); sit++ )
       {
          if ( *sit == old_element_type ) {
               new_set.insert(new_element_type);
               counter++;
            }
          else
            new_set.insert(*sit);
       }       
     (*it).second.first = new_set;
  }
  
  if ( counter == 0U )
    csmp_error.Note( ERROR, "ModelTopology::ChangeCellType",
                      "topology did not contain requested element type (should be ANSYS type)" );
}






/**

Gets rid of all the model regions which only contain the target
element type. For poly-element-type model regions the method cannot
determine which of the elements are of the target type. Thus, they
are left untouched.

@param etype A character string that matches the element type that is to be removed.


@section ModelTopology_cpp_messages_3 Messages

The method reports back which regions are being eliminated.
*/
void  ModelTopology::EliminateCellType( const char* etype )
 {
    list<string>  to_cull;

    // erasing the element ids from 'elmt_ids' and flagging keys of 'model_domains_'
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      if ( (*it).second.first.size() == 1U && (*(*it).second.first.begin()) == etype )
        {
            cout <<"\nModelTopology::EliminateCellType: ";
            cout <<" eliminating '"<< etype <<"' region '"<< (*it).first;
            cout <<"' from model topology '"<< model_name_ <<"'"<< endl;
            to_cull.push_back( (*it).first );
        }

    // erasing regions of etype from 'model regions'
    for ( auto dit=to_cull.begin(); dit!=to_cull.end(); dit++ ) model_domains_.erase( (*dit) );

 } // end EliminateCellType


/**

Removes the enlisted element types from the current model topology,
irrespective whether this breaks the model up into spatially non-
contiguous domains.

EliminateCellTypes() will leave regions which consist of a range
of elements untouched, since it cannot identify which element IDs
correspond to the enlisted types.

@param etypes The method takes a list of strings as argument which define the ANSYS
element types.

@section ModelTopology_cpp_application Application .

Use with utmost care !

RenumberCellsConsecutively() should be called after the element
elimination to re-establish contiguous element numbering in the
model. Corresponding operations must also be carried out on the
VSet that stores the element connectivity which has to be updated
when elements were removed.
*/
void  ModelTopology::EliminateCellTypes( const list<string>& etypes )
 {
    set<string>  existing_etypes;

    // checking what element types the model consists of
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      for ( auto sit=(*it).second.first.begin(); sit!=(*it).second.first.end(); sit++ )
      existing_etypes.insert( (*sit) );

    // checking whether the element types which shall be eliminated do actually exist
    for ( auto lit=etypes.begin(); lit!=etypes.end(); lit++ )
      if ( existing_etypes.find((*lit)) == existing_etypes.end() ) {
            cout <<"\n'"<< (*lit) <<"'"<< endl;
            throw csmp::Exception( INFO, "ModelTopology::EliminateCellTypes",
                                     "This element type is not contained in the model" );
        }

    // eliminating the instructed element types if they exist
    for ( auto lit=etypes.begin(); lit!=etypes.end(); lit++ )
      EliminateCellType( (*lit).c_str() );
 }



/** Removes all line elements from the current model.

@section ModelTopology_cpp_application_2 Application .

Use carefully ! - while the nodes of line elements are typically shared
with surface or volume elements, if single line wells are present in a
model, the geometry is disrupted.

RenumberCellsConsecutively() should be called after the element
elimination to re-establish contiguous element numbering in the
model. Corresponding operations must also be carried out on the
VSet that stores the element connectivity which has to be updated
when elements were removed.
*/
void  ModelTopology::EliminateLineCells()
 {
    list<string>  etypes;

    fem_specs::LineElements( etypes );

    for ( auto it=etypes.begin(); it!=etypes.end(); it++ )
      EliminateCellType( (*it).c_str() );
 }





/** Removes all surface elements from the current topology.

@section ModelTopology_cpp_application_3 Application .

It may be desirable to get rid of internal or external surfaces in a
model since their accumulation will add extra terms to the solution
of PDE integrals. If the surface element nodes are shared with volume
elements, the model topology will stay intact. Else the model will be
broken.

RenumberCellsConsecutively() should be called after the element
elimination to re-establish contiguous element numbering in the
model. Corresponding operations must also be carried out on the
VSet that stores the element connectivity which has to be updated
when elements were removed.
*/
void  ModelTopology::EliminateSurfaceCells()
 {
    list<string>  etypes;

    fem_specs::SurfaceElements( etypes );

    for ( list<string>::const_iterator
          it=etypes.begin(); it!=etypes.end(); it++ )
      EliminateCellType( (*it).c_str() );
 }




/** Method eliminates all volume elements from the current model topology.

@section ModelTopology_cpp_application_4 Application .

This operation typically greatly upsets a current model, but it gives
the option to do, for instance, a  fracture only model of a volumetric
mesh of a fractured rock. It is recommended, however, to control
this inside the meshing tool rather than by post-processing, because
a better and smaller mesh can typically be created if it is known
that only surfaces are required.

RenumberCellsConsecutively() should be called after the element
elimination to re-establish contiguous element numbering in the
model. Corresponding operations must also be carried out on the
VSet that stores the element connectivity which has to be updated
when elements were removed.
*/
void  ModelTopology::EliminateVolumeCells()
 {
    list<string>  etypes;

    fem_specs::VolumeElements( etypes );

    for (list<string>::const_iterator
           it=etypes.begin(); it!=etypes.end(); it++ )
      EliminateCellType( (*it).c_str() );
 }






// returns count of elements in unique regions
size_t  ModelTopology::Cells() const
 {
    //  region name          etypes-of-region       ids of elements in region
    map<string,pair<set<string>,vector<size_t> > >::const_iterator
      it(model_domains_.begin());

    size_t  nelements(0U);
    while ( it!=model_domains_.end() ) {
         nelements += (*it).second.second.size();
         it++;
      }
    return nelements;
 }


void  ModelTopology::Cells( set<size_t>& eids ) const
 {
    //       region name          etypes-of-region       ids of elements in region
    map<string,pair<set<string>,vector<size_t> > >::const_iterator
    it(model_domains_.begin());

    while ( it!=model_domains_.end() ) {
         for ( auto eit=(*it).second.second.begin(); eit!=(*it).second.second.end(); eit++ )
           eids.insert( (*eit) );
         it++;
      }
 }


size_t  ModelTopology::CellsWithinDomain( const char* region ) const
 {
    auto  it(model_domains_.find(region));

    if ( it == model_domains_.end() ) {
         throw csmp::Exception( INFO, "ModelTopology::CellsOfDomain",
                                "Target region could not be found" );
         return 0U;
      }
    return (*it).second.second.size();
 }


// is the element with the specified ID (1..n) contained in the given
// region ?
bool  ModelTopology::IsWithinDomain( const char* region, size_t elmt_id ) const
 {
    auto it(model_domains_.find(region));

    if ( model_domains_.empty() ) {
         throw csmp::Exception( ERROR, "ModelTopology::IsWithinDomain",
                                    "The ModelTopology map of regions is empty" );
      }
    if ( it == model_domains_.end() ) {
         throw csmp::Exception( ERROR, "ModelTopology::IsWithinDomain",
                                     region, " does not exist" );
         return false;
      }

    // assumes that the element ids of the target region are ordered consecutively
    if ( binary_search( (*it).second.second.begin(), (*it).second.second.end(), elmt_id ) ) return true;

    return false;
 }

/**

The method provides access to the element list of the target region
via a constant iterator.

@param region The name of the region the element IDs of which shall be recovered.

@return A constant iterator set to the beginning of the target list, if the
latter could be found. Otherwise an iterator to the end of the first
element list stored by the topology class is returned.

@section ModelTopology_cpp_messages_4 Messages

An ERROR is raised if the target region cannot be found.

*/
vector<size_t>::const_iterator  ModelTopology::CellsOfDomainBegin( const char* region ) const
 {
    auto  it(model_domains_.find(region));

    if ( it == model_domains_.end() ) {
         throw csmp::Exception( ERROR, "ModelTopology::CellsOfDomainBegin",
                                    "Target region could not be found" );

         return (*model_domains_.begin()).second.second.end();
      }
    return (*it).second.second.begin();
 }




/**

The method provides access to the element list of the target region
via a constant iterator.

@param region The name of the region the element IDs of which shall be recovered.

@return A constant iterator set to the end of the target list, if the
latter could be found. Otherwise an iterator to the end of the first
element list stored by the topology class is returned.

@section ModelTopology_cpp_messages_5 Messages

A ERROR is raised if the target region cannot be found.
*/
vector<size_t>::const_iterator  ModelTopology::CellsOfDomainEnd( const char* region ) const
 {
    auto  it(model_domains_.find(region));

    if ( it == model_domains_.end() ) {
         throw csmp::Exception( ERROR, "ModelTopology::CellsOfDomainEnd",
                                      "Target region could not be found" );

         return (*model_domains_.begin()).second.second.end();
      }
    return (*it).second.second.end();
 }

/**

Returns the names of the finite element types that constitute the region
of interest as strings.

@param region The name of the region that shall be investigated.

A set of unique finite-element type names of the elements that constitute
the regions of interest.

*/
void  ModelTopology::CellTypesOfDomain( const char* region, set<string>& etypes ) const
 {
    auto  it(model_domains_.find(region));


    if ( it == model_domains_.end() ) {
         throw csmp::Exception( ERROR, "ModelTopology::CellTypeOfDomain",
                                    "Target region could not be found" );

         return;
      }

    if ( !etypes.empty() ) etypes.erase( etypes.begin(), etypes.end() );

    for ( set<string>::const_iterator sit=(*it).second.first.begin();
          sit!=(*it).second.first.end(); sit++ )
      etypes.insert( (*sit) );
      
 } // end CellTypesOfDomain



















/*
    Manipulation with Domains
 */



/**
 
ReduceToDomains() reads an ASCII (text) input file to determine the names
of the model regions that shall be retained by the current model 
toopology. The name of the input file is created from the user supplied
character string by appending '-regions.txt'.

The regions file consists of the following: 
 
1. headline with file name, model name etc.

2. properties whose specific values shall be listed after region name
(here the tab key separates the property names which can contain whitespace).
At least, the property 'permeability' must be specified.

If the file is used only to identify the regions of interest, the second
line and the property information in the later part of the file will
be ignored. Still the second line is treated as if it would contain property 
data. No region names can be specified in it. We recommend to write 
'no property data' into the second line to clarify if the file is only
used to select output regions. 

3. model regions followed by property values (after the last property value
in each line, arbitrary comments can be placed but will be ignored)
 

@param regions_file The name of the regions file for which an extension '-regions.txt' is
appended.  


@section ModelTopology_cpp_implementation_2 Implementation

This method does not recognize the standard comments yet.
Thus, if you put # in front of an item the method will still read the
line and try to interpret the following input.  

@section ModelTopology_cpp_application_5 Application .

In conjunction with input of mesh topologies such as ANSYS or FRED derived
meshes.  

@section ModelTopology_cpp_messages_6 Messages

The method reports if the input file cannot be opened or if one of the 
target regions is not contained in the model topology. In the latter case
a ERROR is raised. 
 
*/
bool  doesDomainsFileExist( const char* regions_file )
{
    string  file_name(regions_file);
    file_name += "-regions.txt";
    ifstream ifs(file_name.c_str());
    if( !ifs.good() )
        return false;
    return true;
}


void readDesiredDomains( const char*  regions_file,
                         set<string>& desired_regions )
{
    const string file_name = string(regions_file) + "-regions.txt";
    ifstream ifs(file_name);

    if ( !ifs.is_open() )
        throw csmp::Exception( FATAL_ERROR,
                               "readDesiredDomains:", file_name.c_str(),
                               "ASCII geometry input file could not be opened" );

    string line;

    // discard line 1
    getline( ifs, line );

    // discard line 2
    getline( ifs, line );

    // read region names: the first token of each line; property values
    // (if listed in line 2) and comments may follow it and are ignored here
    while ( getline( ifs, line ) )
    {
        istringstream iss( line );
        string region;
        if ( iss >> region ) desired_regions.insert( region );
    }
}





/**

Copies the selected regions into the target model topology object. The
target object is emptied before the new regions are inserted.

The target model topology to which the selected regions shall be added is returned
into the second method argument.

@param regions The list of the regions that shall be copied.

@section ModelTopology_cpp_messages_7 Messages

If the target object is not empty, this will be reported. A ERROR
is raised if one of the selected regions does not exist in the
source object.
*/
void  ModelTopology::ExportSelectionTo( const list<string>& regions, ModelTopology& mt ) const
 {
    if ( !mt.model_domains_.empty() ) {
         cout <<"\nModelTopology::ExportSelectionTo: ";
         cout <<"Erasing input topology object '"<< mt.ModelName() <<"'"<< endl;
         mt.Erase();
      }
    if ( &mt == this ) return;

    // giving the exported selection a name
    mt.model_name_  = "subset of topology'";
    mt.model_name_ += model_name_;
    
    map<string,pair<set<string>,vector<size_t> > >::const_iterator it{model_domains_.end()};

    for ( auto lit=regions.begin(); lit!=regions.end(); lit++ ) {
          it = model_domains_.find((*lit));
          if ( it == model_domains_.end() )
            throw csmp::Exception( ERROR, "ModelTopology::ExportSelectionTo",
                                          "Target domain does not exist, e.g. ", (*lit).c_str() );

          else mt.AddDomain( (*it).first.c_str(), (*it).second.first, (*it).second.second );
      }
      
 } // end ExportSelectionTo
 
 



/** Out() returns writes all the current region names in the output list.

The method takes a list as an argument into which the region names
are inserted. If the list is not empty, its contents will be deleted
before the new names are inserted.

@section ModelTopology_cpp_messages_8 Messages

If the current model does not contain a topology a message is printed.
*/
void  ModelTopology::OutputAll( list<string>& regions ) const
 {
    if ( model_domains_.empty() ) {
         cout <<"\nModelTopology::OutputAll: Topology of '"<< model_name_;
         cout <<"' is not defined."<< endl;
         return;
      }
    if ( !regions.empty() ) regions.erase( regions.begin(), regions.end() );

    for ( const auto& it : model_domains_ )
      regions.push_back( it.first );
 }


void  ModelTopology::OutputRegions( list<string>& regions ) const
 {
    set<string>  model_regions;
    for ( auto rit : model_domains_ )
      if ( modelSubdomainType( rit.first ) == REGION )
        model_regions.insert( rit.first );
      
    if ( model_regions.empty() ) {
         cout <<"\nModelTopology::OutputRegions: Topology of regions in '"<< model_name_;
         cout <<"' is not defined."<< endl;
         return;
      }
    if ( !regions.empty() ) regions.erase( regions.begin(), regions.end() );

    for ( const auto& it : model_regions )
      regions.push_back( it );
 }


void  ModelTopology::OutputBoundaries( list<string>& boundaries ) const
 {
    set<string>  model_boundaries;
    for ( auto rit : model_domains_ )
      if ( modelSubdomainType( rit.first ) == BOUNDARY )
        model_boundaries.insert( rit.first );
      
    if ( model_boundaries.empty() ) {
         cout <<"\nModelTopology::OutputBoundaries: Topology of boundaries in '"<< model_name_;
         cout <<"' is not defined."<< endl;
         return;
      }
    if ( !boundaries.empty() ) boundaries.erase( boundaries.begin(), boundaries.end() );

    for ( const auto& it : model_boundaries )
      boundaries.push_back( it );
 }



void  ModelTopology::OutputSplitBoundaries( list<string>& split_boundaries ) const
 {
    set<string>  model_split_boundaries;
    for ( auto rit : model_domains_ )
      if ( modelSubdomainType( rit.first ) == SPLIT_BOUNDARY )
        model_split_boundaries.insert( rit.first );
      
    if ( model_split_boundaries.empty() ) {
         cout <<"\nModelTopology::OutputSplitBoundaries: Topology of split boundaries in '"<< model_name_;
         cout <<"' is not defined."<< endl;
         return;
      }
    if ( !split_boundaries.empty() ) split_boundaries.erase( split_boundaries.begin(), split_boundaries.end() );

    for ( const auto& it : model_split_boundaries )
      split_boundaries.push_back( it );
 }


/**

Contains() allows the user to test whether the current model contains
a certain region identified by the supplied name.

@param region Enter the name of the region that you are looking for.

@return The methods returns 'true' if the region can-, and 'false' if the region
cannot be found in the current model topology.

@section ModelTopology_cpp_messages_9 Messages

A CSMP error is printed if the region was found but is empty, i.e.
contains no elements.
*/
bool  ModelTopology::Contains( const char* region ) const
 {
    ErrorHandler&  csmp_error( ErrorHandler::Instance() );

    if ( region == nullptr ) {
         csmp_error.Note( WARNING, "ModelTopology::Contains",
                           "method was passed empty const char* string" );
         return false;
      }

    if ( model_domains_.find(region) != model_domains_.end() ) return true;

    return false;
 }




/**

Returns all the dynamically allocated memory to the operating system.
Consequently all the information about the current model is lost.

The name of the model topology is set to 'erased' to signify that
all data are gone.

@section ModelTopology_cpp_application_6 Application .

Use Erase() to free up memory once the construction of a model has been
completed, i.e. a Model object has been formed.
*/
void  ModelTopology::Erase()
 {
    model_domains_.erase( model_domains_.begin(), model_domains_.end() );
    model_name_ = "erased";
 }


/** If the target region exists it is removed from the current model.

@param region The name of the region that shall be removed.

@section ModelTopology_cpp_messages_10 Messages

If the region could not be found in the current topology a warning
message is printed to stdout.
*/
void  ModelTopology::RemoveDomain( const char* region )
 {
    auto  it(model_domains_.find(region));

    if ( it == model_domains_.end() ) {
         throw csmp::Exception( WARNING, "ModelTopology::RemoveDomain","Nothing was done." );
         return;
      }

    // removing the actual region
    model_domains_.erase(region);
 }



void  ModelTopology::RemoveDomains( const set<string>& undesired_regions )
 {
    for ( auto uit=undesired_regions.begin(); uit!=undesired_regions.end(); uit++ )
      RemoveDomain( (*uit).c_str() );
 }



void  ModelTopology::RemoveEmptyDomains()
 {
    set<string> empty_regions;
    for ( auto& domain : model_domains_ )
      if ( domain.second.second.empty() )
        empty_regions.insert( domain.first );

    RemoveDomains( empty_regions );
 }



void  ModelTopology::ReduceToDomains( const char* regions_file )
 {
    set<string> desired_regions;
    readDesiredDomains( regions_file, desired_regions );
    ReduceToDomains( desired_regions );
 } // end ReduceToDomains




/**
    Eliminates all, but the desired regions from the model topology (element id- per region) container
*/
void  ModelTopology::ReduceToDomains( const set<string>& desired_regions )
 {
    ErrorHandler& csmp_error ( ErrorHandler::Instance() );

    const set<string>::const_iterator ritEnd = desired_regions.end();
    for( auto rit = desired_regions.begin(); rit != ritEnd; rit++ )
        if ( !Contains( (*rit).c_str() ) ) {
          string errorMessage("unrecognized region in region file");
          string token_message("token: ");
          token_message += (*rit);
          throw csmp::Exception( ERROR, "ModelTopology::ReduceToDomains:",
                                 token_message.c_str(), errorMessage.c_str() );
        }

    set<string> undesired_regions;
    // eliminating the undesired regions
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      if ( (desired_regions.find((*it).first)) == desired_regions.end() )
        undesired_regions.insert( (*it).first );
    RemoveDomains( undesired_regions );

    if( csmp_error.Verbose() ){
        cout <<"\nModelTopology::ReduceToDomains: Remaining regions:\n\n\t\t";
        for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
          cout << (*it).first <<"  ";
        cout << endl << endl;
    }
 }
 
 
 

/** Adds a new region of finite-elements to the current model topology.

@section ModelTopology_cpp_arguments_2 Input Arguments

The region must be defined by a unique name, a set of unique finite
element types that make up the region and the list of elements that
actually constitute the region in the greater finite element mesh.

@return the method reports 'true' if the region could be added to the
model topology, and 'false' if not.
 */
bool ModelTopology::AddDomain( const char* rname,
                               const set<string>& fem_types,
                               const vector<size_t>& elms )
 {
    pair<set<string>,vector<size_t> >  region(fem_types,elms);

    auto it = model_domains_.insert( make_pair( rname, region ) );

    // if the region could not be inserted (probably because it exists already)
    if ( it.second == false ) return false;

    return true;
 }
 
 

void ModelTopology::AddDomainCellType( const char* rname,
                                       const string& fem_type )
 {
    const pair<set<string>,vector<size_t> >  empty_region;
    pair<map<string,pair<set<string>,vector<size_t> > >::iterator,bool>
    it = model_domains_.insert( make_pair( rname, empty_region ) );
    (*it.first).second.first.insert( fem_type );
}

void ModelTopology::AddDomainCellTypes( const char* rname,
                                        const set<string>& fem_types )
 {
    const pair<set<string>,vector<size_t> >  empty_region;
    pair<map<string,pair<set<string>,vector<size_t> > >::iterator,bool>
    it = model_domains_.insert( make_pair( rname, empty_region ) );
    (*it.first).second.first.insert( fem_types.begin(), fem_types.end() );
}

void ModelTopology::AddDomainCellId( const char* rname,
                                     size_t elm )
 {
    const pair<set<string>,vector<size_t> >  empty_region;
    pair<map<string,pair<set<string>,vector<size_t> > >::iterator,bool>
    it = model_domains_.insert( make_pair( rname, empty_region ) );
    (*it.first).second.second.push_back( elm );
 }

void ModelTopology::AddDomainCellIds( const char* rname,
                                      const vector<size_t>& elms )
 {
    const pair<set<string>,vector<size_t> >  empty_region;
    pair<map<string,pair<set<string>,vector<size_t> > >::iterator,bool>
    it = model_domains_.insert( make_pair( rname, empty_region ) );
    (*it.first).second.second.insert( (*it.first).second.second.end(), elms.begin(), elms.end() );
 }



bool ModelTopology::AddDomains( const map<string,pair<set<string>,vector<size_t> > >& unique_regions )
{
    ErrorHandler& csmp_error ( ErrorHandler::Instance() );

    if( csmp_error.Verbose() &&  !unique_regions.empty() )
        cout <<"\nModelTopology::AddDomains: Exporting model subregions:\n\n\t";
    size_t  counter(0);
    for ( auto rit=unique_regions.begin(); rit!=unique_regions.end(); rit++ )
    {
        if( csmp_error.Verbose() )
        {
             cout << (*rit).first <<"->";
             for ( set<string>::const_iterator sit=(*rit).second.first.begin(); sit!=(*rit).second.first.end(); sit++ )
               cout << (*sit) <<"  ";
        }
        AddDomain( (*rit).first.c_str(), (*rit).second.first, (*rit).second.second );
        if( csmp_error.Verbose() )
        {
             if ( counter == 5 ) {
                   cout <<"\n\t";
                   counter=0;
               }
             counter++;
        }
    }
    if( csmp_error.Verbose() )
        cout << endl;
    return true;
}





/**

Collapses multiple regions with the same names into the first entry
so that these can be output into containers that require unique region
names.

This allows poly-element-type regions to be created that can then be
turned into CSMP groups.

The default is that elements of a lesser spatial dimension are not
incorporated into the unique region with the same type. Thus, volumetric
regions will not contain any surface elements unless the last method
argument is set to false. This largely reflects ANSYS's approach to
families and materials (used to assign properties to volumes). ANSYS
requires materials to belong to families with unique names.

@section ModelTopology_cpp_arguments_3 Input Arguments

The method requires a handle to the ANSYS finite element specifications
(1st argument), and the aforementioned boolean variable that determines
how duplicate region names shall be treated when they are coalesced so
that CSMP can form groups from them which must have unique names.

@return The method produces a ma map of unique regions, their element types,
and IDs of the elements that make up these regions.

@section ModelTopology_cpp_application_7 Application

The method is used to prepare the internally stored region information
for output to CSMP.

@section ModelTopology_cpp_messages_11 Messages

The method will report the names and element types of regions that were
excluded from the merged regions map.
*/

bool ModelTopology::AddDomains( const multimap<string,string>& object_specs,
                                const multimap<string,vector<size_t> >& object_elements )
 {
    if ( object_specs.empty() || object_elements.empty() )
      throw csmp::Exception( ERROR, "ModelTopology::AddDomains:", "Method did not receive any region data." );

    // 1. make a unique set of region names
    // ------------------------------------
    set<string>  unique_names;
    for ( auto it=object_specs.begin(); it!=object_specs.end(); it++ ) unique_names.insert( (*it).first );

    // 2. collapse region names and elements into new list
    // ---------------------------------------------------
    // merge all elements with the same region name together
    // --------------------------------------------------------------------
    // for each region that is unique by name
    const pair<set<string>,vector<size_t> >  empty_region;
    for ( auto sit=unique_names.begin(); sit!=unique_names.end(); sit++ ) {
          // get range iterators for the two multimaps with FE-names and element numbers
          multimap<string,string>::const_iterator eit1(object_specs.lower_bound( (*sit) ));
          multimap<string,string>::const_iterator eit2(object_specs.upper_bound( (*sit) ));
          multimap<string,vector<size_t> >::const_iterator lit1(object_elements.lower_bound( (*sit) ));
          multimap<string,vector<size_t> >::const_iterator lit2(object_elements.upper_bound( (*sit) ));

          // insert an empty unique new region in external 'model_domains_' map
          // pair.second tests whether this region could indeed be inserted
          auto rit = model_domains_.insert( make_pair( (*sit), empty_region ) );
          assert( rit.second == true );
          // check that object_specs and elmts for this region have the same ranges
          assert( distance( eit1, eit2 ) == distance( lit1, lit2 ) );
          // check that these ranges are not empty
          assert( distance( eit1, eit2 ) > 0 );

          // loop over the ranges, merging the element numbers and storing
          // the unique finite element types (if there is only one entry,
          // the while loop will just perform a single insertion)
          while ( eit1 != eit2 ) {
               // inserting finite element type information
               (*rit.first).second.first.insert( (*eit1).second ); // element types
               // inserting element numbers which are already unique
               (*rit.first).second.second.reserve( (*rit.first).second.second.size() + (*lit1).second.size() );
               copy( (*lit1).second.begin(), (*lit1).second.end(),
                     back_inserter((*rit.first).second.second) );
               eit1++;
               lit1++;
            }
        }

    return true; // <-- was: return AddDomains( model_domains_ );

 } // end AddDomains





bool ModelTopology::AddDomainsWithEquidimensionalCheck( const multimap<string,string>& object_specs,
                                                        const multimap<string,vector<size_t> >& object_elements )
 {
    if ( object_specs.empty() || object_elements.empty() )
      throw csmp::Exception( WARNING, "ModelTopology::AddDomainsWithEquidimensionalCheck:", "Method did not receive any region data." );

    // 1. make a unique set of region names
    // ------------------------------------
    set<string>  unique_names;
    for ( auto it=object_specs.begin(); it!=object_specs.end(); it++ )
        unique_names.insert( (*it).first );

    // 2. collapse region names and elements into new list
    // ---------------------------------------------------
    // method enforces unique names for regions consisting of
    // volumes, surfaces, and line elements: If volume, surface and or line
    // elements belong to a family with the same name, the elements of the
    // lower spatial dimension will be ignored.
    // --------------------------------------------------------------------
    const pair<set<string>,vector<size_t> >  empty_region;
    for ( auto sit=unique_names.begin(); sit!=unique_names.end(); sit++ ) {
          // get range iterators for the two multimaps
          multimap<string,string>::const_iterator eit1(object_specs.lower_bound( (*sit) ));
          multimap<string,string>::const_iterator eit2(object_specs.upper_bound( (*sit) ));
          multimap<string,vector<size_t> >::const_iterator lit1(object_elements.lower_bound( (*sit) ));
          multimap<string,vector<size_t> >::const_iterator lit2(object_elements.upper_bound( (*sit) ));

          // form the unique new region
          pair<map<string,pair<set<string>,vector<size_t> > >::iterator,bool>
          rit = model_domains_.insert( make_pair( (*sit), empty_region ) );
          assert( rit.second == true );
          // check that object_specs and elmts for this region have the same ranges
          assert( distance( eit1, eit2 ) == distance( lit1, lit2 ) );
          // check that these ranges are not empty
          assert( distance( eit1, eit2 ) > 0 );

          // getting the spatial dimension of the first region entry
          // in the region map, this dimension will be binding
          const auto dim = fem_specs::MinimumSpatialDimension( (*eit1).second );

          // loop over the ranges, merging the element numbers and storing
          // the unique finite element types (if there is only one entry,
          // the while loop will just perform a single insertion)
          while ( eit1 != eit2 )  {
               // checking that the elements to be inserted have the
               // correct spatial dimension
               if ( fem_specs::MinimumSpatialDimension( (*eit1).second ) == dim )
                 {
                   // inserting finite element type information
                   (*rit.first).second.first.insert( (*eit1).second );
                   // inserting element numbers which are already unique
                   (*rit.first).second.second.reserve( (*rit.first).second.second.size() + (*lit1).second.size() );
                   copy( (*lit1).second.begin(), (*lit1).second.end(),
                         back_inserter((*rit.first).second.second) );
                 }
               else /*if( csmp_error.Verbose() )*/ { // if element has a different spatial dimension it is ignored;
                    cerr <<"\nModelTopology::AddDomainsWithEquidimensionalCheck: ";
                    cerr << (*lit1).second.size();
                    cerr <<" elements of type "<< (*eit1).second;
                    cerr <<" were excluded from region "<< (*sit) << endl;
                 }
               eit1++;
               lit1++;
            }
      }

    return true; // was recursive -> AddDomains( model_domains_ );

 } // end AddDomainsWithEquidimensionalCheck



/**
    Method enforces unique names for regions consisting of
    volumes, surfaces, and line elements: If volume, surface and or line
    elements belong to element families with the same name, 
    the elements of lower spatial dimension will be ignored.
*/
template<uint32_t dim>
void ModelTopology::RemoveLowDimCellsFromDomains( csmp::VSet<dim>& vset )
 {
    int8_t  elmttype;
    for ( auto rit=model_domains_.begin(); rit!=model_domains_.end(); rit++ )
    {
        /// find highest dimension for elements in current region
        uint32_t elmtdim = 0U;
        set<string>::const_iterator etype_endit = (*rit).second.first.end();
        for( auto etype_it = (*rit).second.first.begin(); etype_it != etype_endit; ++etype_it )
           elmtdim = max( elmtdim, fem_specs::MinimumSpatialDimension( *etype_it ) );
        /// remove types of low dim elements
        vector<string> remove_types;
        for( auto etype_it = (*rit).second.first.begin(); etype_it != etype_endit; ++etype_it )
            if ( fem_specs::MinimumSpatialDimension( *etype_it ) != elmtdim )
                remove_types.push_back( *etype_it );
// TODO: as it stands this method removes equidimensional elements as well when boundary creation is not requested
// if there are no types to remove we can move on to next region
//        if ( remove_types.empty() ) continue;
        /// remove ids of low dim elements
        vector<size_t> remove_eids;
        for ( size_t i = 0ul; i < (*rit).second.second.size(); ++i )
        {
            size_t elmtid = (*rit).second.second[ i ];
            elmttype = vset.ElementType( elmtid );
            // if element has a different spatial dimension it will be removed
            if ( fem_specs::MinimumSpatialDimension( static_cast<int8_t>(elmttype) ) != elmtdim )
                remove_eids.push_back( i );
        }
        if( !remove_eids.empty() || !remove_types.empty() )
        {
            cerr <<"\nModelTopology::RemoveLowDimCellsFromDomains: ";
            cerr << remove_eids.size();
            cerr <<" elements of types: ";
            for( size_t i{0ul}; i< remove_types.size(); ++i ){
                if( i != 0 ) cerr<< ", ";
                cerr << remove_types[ i ];
            }
            cerr <<" were excluded from region "<< (*rit).first << endl;
            for( size_t i{0ul}; i< remove_types.size(); ++i )
              (*rit).second.first.erase( remove_types[i] );
            // collect elements to keep
            vector<size_t> kept_ids;
            kept_ids.reserve( (*rit).second.second.size() - remove_eids.size() );
            set<size_t> remove_set( remove_eids.begin(), remove_eids.end() );
            for ( size_t i{0U}; i < (*rit).second.second.size(); ++i )
                if ( remove_set.find(i) == remove_set.end() )
                    kept_ids.push_back( (*rit).second.second[i] );
            (*rit).second.second = std::move( kept_ids );
            
            // TODO: deleting regions if they have become empty
        }
    }
 } // end RemoveLowDimCellsFromDomains

template void ModelTopology::RemoveLowDimCellsFromDomains( csmp::VSet<1U>& );
template void ModelTopology::RemoveLowDimCellsFromDomains( csmp::VSet<2U>& );
template void ModelTopology::RemoveLowDimCellsFromDomains( csmp::VSet<3U>& );


/**
	return names of regions in the model
*/
void ModelTopology::DomainNames( vector<string>& region_names ) const
{
	for ( auto it : model_domains_ ) region_names.push_back( it.first );
}



/** changes the name of a domain in the most efficient way; reports whether operation was successful
 */
bool ModelTopology::ChangeDomainName( const std::string& old_name, const std::string& new_name )
 {
    // getting a handle to the existing key
    auto domainHandler  = model_domains_.extract(old_name);
    // if empty handed
    if ( domainHandler.empty() ) return false;
    // else the record is renamed and re-inserted (moved)
    domainHandler.key() = new_name;
    model_domains_.insert( std::move(domainHandler) );
    
    return true; // success
 }


/*
    Domain properties
*/

/**

Read material properties from '*-regions.txt' file and associate them with
the regions storage. The property values are going to be constant throughout
the regions to which they are assigned.

@section ModelTopology_cpp_arguments_4 Input Arguments

The method expects that the file name has the appendage and extension
'-regions.txt'.
*/
/**
    Read material properties from '*-regions.txt' file and associate them
    with the regions storage. The property values are constant throughout
    the regions to which they are assigned.

    File format:
    - Line 1: header (discarded)
    - Line 2: tab-separated property names
    - Lines 3+: region name followed by tab-separated property values

    @param regions_file  Base filename; '-regions.txt' is appended automatically.
    @param properties    Output list of property names read from line 2.
    @param props         Output map of region name -> list of property values.

    @section ModelTopology_cpp_thread_safety Thread Safety

    This method is thread-safe. All parsing uses std::istringstream
    rather than strtok, which relies on a global static buffer.

    @section ModelTopology_cpp_messages_12 Messages

    Throws FATAL_ERROR if the file cannot be opened.
    Throws ERROR if an unrecognised region name is encountered.
    Throws INFO if the supplied props map is not empty on entry.
*/
void ModelTopology::PropertiesOfDomains( const char*              regions_file,
                                         list<string>&            properties,
                                         map<string,list<double>>& props ) const
{
    // ========================================================================
    // 1. Build the filename
    // ========================================================================

    const string file_name = string( regions_file ) + "-regions.txt";

    ifstream ifs( file_name );
    if ( !ifs.is_open() )
        throw csmp::Exception( FATAL_ERROR,
                               "ModelTopology::PropertiesOfDomains:",
                               file_name.c_str(),
                               "ASCII geometry input file could not be opened" );

    if ( !props.empty() )
        throw csmp::Exception( INFO,
                               "ModelTopology::PropertiesOfDomains:",
                               regions_file,
                               "Supplied non-empty regions map is erased" );

    // ========================================================================
    // 2. Discard line 1 (file header)
    // ========================================================================

    string line;
    if ( !getline( ifs, line ) )
        throw csmp::Exception( FATAL_ERROR,
                               "ModelTopology::PropertiesOfDomains:",
                               file_name.c_str(),
                               "File is empty or could not be read" );

    // ========================================================================
    // 3. Read property names from line 2 (tab-separated)
    //    Thread-safe: uses istringstream, not strtok
    // ========================================================================

    if ( !getline( ifs, line ) )
        throw csmp::Exception( FATAL_ERROR,
                               "ModelTopology::PropertiesOfDomains:",
                               file_name.c_str(),
                               "File does not contain a property name line" );

    // Strip Windows-style carriage return if present
    if ( !line.empty() && line.back() == '\r' )
        line.pop_back();

    {
        istringstream prop_stream( line );
        string        prop_name;
        while ( getline( prop_stream, prop_name, '\t' ) )
        {
            // Trim leading/trailing whitespace from property name
            const auto first = prop_name.find_first_not_of( " \t\r\n" );
            const auto last  = prop_name.find_last_not_of(  " \t\r\n" );
            if ( first != string::npos )
                properties.push_back( prop_name.substr( first, last - first + 1 ) );
        }
    }

    if ( properties.empty() )
        throw csmp::Exception( FATAL_ERROR,
                               "ModelTopology::PropertiesOfDomains:",
                               file_name.c_str(),
                               "No property names found on line 2" );

    const size_t n_properties = properties.size();

    // ========================================================================
    // 4. Read region names and property values
    //    Thread-safe: uses istringstream, not strtok
    // ========================================================================

    while ( getline( ifs, line ) )
    {
        // Strip Windows-style carriage return if present
        if ( !line.empty() && line.back() == '\r' )
            line.pop_back();

        // Skip empty lines
        if ( line.empty() ) continue;

        // Skip comment lines
        if ( line.front() == '#' ) continue;

        istringstream line_stream( line );

        // First token is the region name (space-separated)
        string region;
        if ( !( line_stream >> region ) ) continue;

        // Check that the region exists in this topology
        if ( !Contains( region.c_str() ) )
            throw csmp::Exception( ERROR,
                                   "ModelTopology::PropertiesOfDomains:",
                                   "Domain file contains unrecognised region:",
                                   region.c_str() );

        // Read property values for this region
        list<double> prop_vals;
        double       val;
        size_t       count{ 0U };

        while ( line_stream >> val )
        {
            prop_vals.push_back( val );
            ++count;
        }

        // Verify that the correct number of property values was read
        if ( count != n_properties )
        {
            string msg( "region '" );
            msg += region;
            msg += "' has ";
            msg += to_string( count );
            msg += " property values but ";
            msg += to_string( n_properties );
            msg += " were expected";
            throw csmp::Exception( ERROR,
                                   "ModelTopology::PropertiesOfDomains:",
                                   msg.c_str() );
        }

        props[ region ] = prop_vals;
    }

    ifs.close();

    // ========================================================================
    // 5. Screen output of read properties
    // ========================================================================

    cout << "\nModelTopology::PropertiesOfDomains: Input properties read from '"
         << file_name << "':\n\n\t";

    for ( const auto& p : properties )
        cout << p << " ";

    cout << "\n\nValues of these properties for listed regions:\n";

    for ( const auto& it : props )
    {
        cout << "\t" << it.first << ": ";
        for ( const double v : it.second )
            cout << v << "  ";
        cout << "\n";
    }

} // end PropertiesOfDomains




/**

AssignMaterialProperties() allows the user to interactively assign
properties to ANSYS models via the console. This is tedious and we
recommend to use a configuration file for this purpose.

The only properties that can be assigned are element properties, ie,
piecewise constant material properties.

The method adds the property data to the argument VSet.

@section ModelTopology_cpp_arguments_5 Input Arguments

The methods takes a const reference to the model topology object.

@section ModelTopology_cpp_messages_13 Messages

The user is prompted for region and property names.

*/
template<uint32_t dim>
void ModelTopology::AssignMaterialProperties( VSet<dim>& vset, const multimap<string,vector<size_t> >& object_elements )
 {
    string           prop_name;
    double                prop_val;
    set<string> box_boundaries;

    BoundariesOfBoxShapedModel( box_boundaries );

    cout <<"\nANSYS_Interface::AssignMaterialProperties: "<< endl;
    //  for the permeability (and the volume elements in the model)
    PropertyData  data( ELEMENT, SCALAR, dim );
    data.Resize( vset.Elements(), vset.Elements() );
   
    for ( auto it=object_elements.begin(); it!=object_elements.end(); it++ )
      {
          if ( MinimumSpatialDimensionOfDomain( ((*it).first.c_str()) ) ) {
               cout <<"\n\tEnter 'permeability' value for geometric object '"<< (*it).first <<"': ";
               cin  >> prop_val;
               // for each element
               for ( auto lit=(*it).second.begin(); lit!=(*it).second.end(); lit++ )
                 // data[ (*lit) ] = prop_val;
                 data.Value( (*lit), 0U ) = prop_val;
            }
         // putting the data into the vset
         vset.AddData( "permeability", data );
      }

    cout <<"\n\tEnter for how many (scalar) properties you would like to assign values to regions: ";
    int32_t assignments;
    cin >> assignments;
    if ( assignments == 0 ) return;

    // for each additional scalar property
    PropertyData  scdata( ELEMENT, SCALAR, dim );
    data.Resize( vset.Elements(), vset.Elements() );

    for ( int32_t i=0; i<assignments; i++ ) {
         cout <<"\n\tEnter property name: ";
         cin  >> prop_name;

         // for each object (except for boundaries and edges in box-shaped model)
         for ( auto it=object_elements.begin(); it!=object_elements.end(); it++ ) {
              // if it is not one of the standard model boundaries or edges
              if ( (box_boundaries.find((*it).first)) == box_boundaries.end() ) {
                   cout <<"\n\tEnter property value for geometric object '"<< (*it).first <<"': ";
                   cin  >> prop_val;
                   // for each element
                   for ( auto lit=(*it).second.begin(); lit!=(*it).second.end(); lit++ )
                     scdata.Value( (*lit), 0U ) = prop_val;
                }
           }
         // putting the data into the vset
         vset.AddData( prop_name.c_str(), scdata );
      }
 } // end AssignMaterialProperties


template void ModelTopology::AssignMaterialProperties( VSet<1U>&,const multimap<string,vector<size_t> >&);
template void ModelTopology::AssignMaterialProperties( VSet<2U>&,const multimap<string,vector<size_t> >&);
template void ModelTopology::AssignMaterialProperties( VSet<3U>&,const multimap<string,vector<size_t> >&);





/**
    Tests whether the element numbers stored in ModelTopology are in a format
    suitable for reorganising the VSet. The following tests are made:

    1. Does the element numbering start with zero?
    2. Is the largest element number equal to the total number of elements - 1?
    3. Are the element IDs within each domain consecutive?
    4. Are there any duplicate element IDs across all domains?
    5. Does each element belong to exactly one domain?

    The method assumes that each element can only belong to a single region
    and verifies this.

    @return true if all checks pass, false if any check fails.

    @section ModelTopology_cpp_messages_14 Messages

    The method reports the specific failure reason via the ErrorHandler.
*/
bool ModelTopology::CheckCellNumbering() const
{
    ErrorHandler& csmp_error( ErrorHandler::Instance() );

    // ========================================================================
    // 1. Check that each domain's element IDs are consecutive
    // ========================================================================

    for ( const auto& domain : model_domains_ )
    {
        const string&         domain_name = domain.first;
        const vector<size_t>& ids         = domain.second.second;

        if ( ids.empty() ) continue;

        for ( size_t i{1U}; i < ids.size(); ++i )
        {
            if ( ids[i] != ids[i-1] + 1U )
            {
                if ( csmp_error.Verbose() )
                {
                    string msg( "element IDs in domain '" );
                    msg += domain_name;
                    msg += "' are not consecutive: ";
                    msg += to_string( ids[i-1] );
                    msg += " -> ";
                    msg += to_string( ids[i] );
                    csmp_error.Note( WARNING, "ModelTopology::CheckCellNumbering:", msg.c_str() );
                }
                return false;
            }
        }
    }

    // ========================================================================
    // 2. Collect all element IDs across all domains
    //    and simultaneously check for duplicates (elements in multiple domains)
    // ========================================================================

    set<size_t>  all_ids;
    size_t       total_cells{ 0U };

    for ( const auto& domain : model_domains_ )
    {
        const string&         domain_name = domain.first;
        const vector<size_t>& ids         = domain.second.second;

        for ( const size_t id : ids )
        {
            auto result = all_ids.insert( id );
            if ( !result.second )
            {
                // Element ID already seen in another domain
                if ( csmp_error.Verbose() )
                {
                    string msg( "element ID " );
                    msg += to_string( id );
                    msg += " appears in more than one domain (including '";
                    msg += domain_name;
                    msg += "')";
                    csmp_error.Note( WARNING, "ModelTopology::CheckCellNumbering:", msg.c_str() );
                }
                return false;
            }
        }
        total_cells += ids.size();
    }

    // ========================================================================
    // 3. Check that the global numbering starts at zero
    // ========================================================================

    if ( all_ids.empty() )
    {
        csmp_error.Note( WARNING, "ModelTopology::CheckCellNumbering:",
                         "no element IDs found across all domains." );
        return false;
    }

    if ( *all_ids.begin() != 0U )
    {
        if ( csmp_error.Verbose() )
        {
            string msg( "element numbering does not start at zero; first ID is " );
            msg += to_string( *all_ids.begin() );
            csmp_error.Note( WARNING, "ModelTopology::CheckCellNumbering:", msg.c_str() );
        }
        return false;
    }

    // ========================================================================
    // 4. Check that the largest element number equals total elements - 1
    //    (i.e. no gaps in the global numbering)
    // ========================================================================

    const size_t max_id = *all_ids.rbegin();

    if ( max_id != total_cells - 1U )
    {
        if ( csmp_error.Verbose() )
        {
            string msg( "largest element ID " );
            msg += to_string( max_id );
            msg += " does not equal total elements - 1 = ";
            msg += to_string( total_cells - 1U );
            msg += "; there are gaps in the global element numbering.";
            csmp_error.Note( WARNING, "ModelTopology::CheckCellNumbering:", msg.c_str() );
        }
        return false;
    }

    // ========================================================================
    // 5. Verify global numbering is consecutive (no gaps between domains)
    //    This is implied by checks 1, 3 and 4 together, but we verify
    //    explicitly for robustness.
    // ========================================================================

    {
        size_t expected{ 0U };
        for ( const size_t id : all_ids )
        {
            if ( id != expected )
            {
                if ( csmp_error.Verbose() )
                {
                    string msg( "gap in global element numbering: expected " );
                    msg += to_string( expected );
                    msg += " but found ";
                    msg += to_string( id );
                    csmp_error.Note( WARNING, "ModelTopology::CheckCellNumbering:", msg.c_str() );
                }
                return false;
            }
            ++expected;
        }
    }

    return true;

} // end CheckCellNumbering
 




/**
     Creates a new contiguous element numbering 0..n-1 and outputs an old-to-new mapping into its argument map.
     
     @param check_output - if true a consistency check is performed on the new mapping, using
     the ConsecutiveSequenceChecker.
*/
void  ModelTopology::CreateNewCellNumbers( map<size_t /* old-# */,size_t /* new-# */>& eid_mapping, bool check_output )
{
    // 1. assuming that the elements are already numbered correctly, this numbering only is output to the map
    if ( !eid_mapping.empty() ) eid_mapping.clear();
  
    size_t  eid(0U);
    for ( auto rit=model_domains_.begin(); rit!=model_domains_.end(); rit++ )
      // for all element IDs of each region
      for ( auto lit=(*rit).second.second.begin(); lit!=(*rit).second.second.end(); ++lit )
        {
           // only if the element ID could be inserted the element counter is incremented: old  new
           pair<map<size_t,size_t>::iterator,bool> it=eid_mapping.insert( make_pair( *lit, eid ) );
           if ( it.second == true ) eid++;
        }
  
    ErrorHandler& csmp_error ( ErrorHandler::Instance() );

    if ( csmp_error.Verbose() ) {
         cout <<"\nModelTopology::CreateNewCellNumbers: mapped "<< eid;
         cout <<" elements successfully to consecutive numbers."<< endl;
         cout.flush();
      }

    if ( check_output ) {
        // verifies that the output element numbering is consecutive without any gaps
    // ConsecutiveSequenceChecker::Test_ConsecutiveSequenceChecker();
         const bool check_whether_max_value_is_size_minus1(true);
         if ( !ConsecutiveSequenceChecker::IsValueRangeUniqueAndBounded( eid_mapping, check_whether_max_value_is_size_minus1 ) )
           csmp_error.Note( WARNING, "ModelTopology::CreateNewCellNumbers:",
                            "the renumbered element range is not consecutive and unique; trying to fix this.");
      }

    // needs to be done only if something changed
    RenumberCells( eid_mapping );
  
} // end CreateNewCellNumbers







/**
 
The elements in each region are renumbered using the supplied number mapping. 
In debug mode, first a check is performed whether this numbering
is consecutive, starts with 0 and there are no duplicates.  

@param eid_mapping Map with ID correspondance between old and new IDs.

@section ModelTopology_cpp_messages_15 Messages

The method throws CSMP Exceptions.  
*/
void  ModelTopology::RenumberCells( const map<size_t,size_t>& eid_mapping )
 {
    //cerr <<"\nelement id mapping: size: "<< eid_mapping.size() <<":\n";
    //for ( auto it=eid_mapping.begin(); it!=eid_mapping.end(); ++it )
    //cerr << (*it).first <<"->"<< (*it).second <<" ";

    ErrorHandler&  csmp_error( ErrorHandler::Instance() );
    
    if ( eid_mapping.empty() ) {
         csmp_error.Note( WARNING, "ModelTopology::RenumberCells",
                           "The element number correspondance map is empty. Nothing was done.");
         return;
      }

#ifndef NDEBUG      
    set<size_t>  new_eids;
    
    // 0. checking whether the elements are consecutively numbered
    //    (these numbers are stored as values eid_map)
    //    making a set of the new element ID numbers and recording the old max element ID for 
    //    later comparison with new one
    size_t  new_min_id(NULL_IDX), new_max_id(0U);
    for ( map<size_t,size_t>::const_iterator
          it=eid_mapping.begin(); it!=eid_mapping.end(); it++ ) {
         new_eids.insert( (*it).second );   
         new_min_id = min( new_min_id, (*it).second );
         new_max_id = max( new_max_id, (*it).second );
      }

    if ( new_min_id != 0U )
      throw csmp::Exception( WARNING, "ModelTopology::RenumberCells",
                            "The new number range does not commence with zero. Nothing was done.");
                               
    if ( new_max_id != new_eids.size()-1U)
      throw csmp::Exception( WARNING, "ModelTopology::RenumberCells",
                            "The supplied maximum element number is not equal to N-elements-1. Nothing was done.");

    // is input range consecutive
    auto it2(++(new_eids.begin()));
    for ( auto it1=new_eids.begin(); it2!=new_eids.end(); it1++, it2++ )
      if ( (*it2) != ((*it1)+1U) ) 
        throw csmp::Exception( WARNING, "ModelTopology::RenumberCells",
                              "The supplied new element numbers are not consecutive. Nothing was done.");
#endif

    // 2. renumbering the elements
    vector<size_t>  new_region_eids;
    for ( auto rit=model_domains_.begin(); rit!=model_domains_.end(); ++rit )
      {
         const size_t elements_to_renumber((*rit).second.second.size());
         // for each region
         new_region_eids.reserve(elements_to_renumber);
         // for all the element IDs of the region 
         for ( auto lit=(*rit).second.second.begin(); lit!=(*rit).second.second.end(); ++lit ) {
              map<size_t,size_t>::const_iterator it=eid_mapping.find(*lit);
              // checking that the element ID was found
              assert( it != eid_mapping.end() );
              new_region_eids.push_back( (*it).second );
           }
         // writing the renumbered vector ModelTopology
         assert( new_region_eids.size() == elements_to_renumber );
         (*rit).second.second = new_region_eids;
         new_region_eids.clear();
      }
    if( csmp_error.Verbose() )
        cout <<"\nModelTopology::RenumberCells: Successfully re-established consecutive element number range."<< endl;
        
 } // end RenumberCells



/**
    Renumbers the element ids stored in ModelTopology and eliminates potentiallu unused
    elements from the argument VSet.
    
    @param check_range allows user to check the newly generated range again.
*/
template<uint32_t dim>
void  ModelTopology::RenumberCells( VSet<dim>& vset, bool check_range )
{
   ErrorHandler&  csmp_error( ErrorHandler::Instance() );

   map<size_t,size_t>  old_and_new_elmtids;
   CreateNewCellNumbers( old_and_new_elmtids, false );
   vset.ReduceTo( old_and_new_elmtids );
   old_and_new_elmtids.clear();

  if ( check_range ) {
        const bool check_whether_max_value_is_size_minus1(true);
        if ( !ConsecutiveSequenceChecker::IsValueRangeOfUnsignedIntConsecutive( old_and_new_elmtids, check_whether_max_value_is_size_minus1 ) )
          csmp_error.Note( ERROR, "ModelTopology::RenumberCells:", "failed to calculate consecutive new element idx range.");
    }
}

template void ModelTopology::RenumberCells( csmp::VSet<1U>&,bool );
template void ModelTopology::RenumberCells( csmp::VSet<2U>&,bool );
template void ModelTopology::RenumberCells( csmp::VSet<3U>&,bool );





/**
    Checks that the new numbers in the VSet form a consecutive range.
    
    test: assert( ConsecutiveSequenceChecker::Test_ConsecutiveSequenceChecker() );

*/
template<uint32_t dim>
bool ModelTopology::EstablishTopology( VSet<dim>& vset,
                                       const multimap<string,string>& object_specs,
                                       const multimap<string,vector<size_t> >& object_elements,
                                       bool require_unique_names_for_vol_surf_lines,
                                       bool interactive_property_assignment,
                                       bool correct_orientation_of_surface_elements,
                                       bool reassign_boundary_flags )
{
    ErrorHandler&  csmp_error( ErrorHandler::Instance() );

    // 1. eliminating lower-dimensional regions that have the same name as higher-dimensional ones
    // -------------------------------------------------------------------------------------------
    // the chosen regions get added to the ModelTopology object
    if ( require_unique_names_for_vol_surf_lines )
        AddDomainsWithEquidimensionalCheck( object_specs, object_elements );
    else
        AddDomains( object_specs, object_elements );

    // 2. check element numbering
    // -------------------------------------------------------
    // checking that the new numbers form a consecutive range
    // test: assert( ConsecutiveSequenceChecker::Test_ConsecutiveSequenceChecker() );
    const bool check_whether_max_value_is_size_minus1(true);
    if ( !ConsecutiveSequenceChecker::IsValueRangeOfUnsignedIntConsecutive( object_elements, check_whether_max_value_is_size_minus1 ) )
      RenumberCells( vset, false );

    // 3. assign boundary flags to box-shaped model
    // --------------------------------------------
    if ( reassign_boundary_flags ) {
         bool claims_to_be_box_shaped{ false };
         if constexpr ( dim == 2U ) claims_to_be_box_shaped = RectangleShapedModel();
         if constexpr ( dim == 3U ) claims_to_be_box_shaped = BoxShapedModel();
         if ( claims_to_be_box_shaped ) {
              if ( !AssignBoxShapedModelFlags(vset) )
                csmp_error.Note( WARNING, "ModelTopology::EstablishTopology:",
                                  "although this claims to be a box-shaped model, a correct BOX_BOUNDARY flagging could not be established." );
           }
         // In irregularly shaped models, the flags in the input cannot be used, but the element connectivity and the
         // TOPO_TYPE flags that are established next depend on them.
         else if constexpr ( dim > 1U )
           FlagNodesOfIrregularModel( vset );
      }
     
    // 4. correct surface mesh orientation
    // -----------------------------------
    // SKM note: this functionality also deals with surface mesh in 3D meshes 
    if constexpr ( dim == 2U ) {
        if ( correct_orientation_of_surface_elements )
          if ( InterpolationOrder() <= 2 )
            // NB! - actually makes changes for most 2D ANSYS models
            vset.RenumberElementsCounterClockwise2D();
      }

    // 5. assigning properties to regions
    // ----------------------------------
    if ( interactive_property_assignment )
        AssignMaterialProperties( vset, object_elements );

    return true;
}

template bool ModelTopology::EstablishTopology( VSet<1U>&,const multimap<string,string>&,const multimap<string,vector<size_t> >&,bool,bool,bool,bool);
template bool ModelTopology::EstablishTopology( VSet<2U>&,const multimap<string,string>&,const multimap<string,vector<size_t> >&,bool,bool,bool,bool);
template bool ModelTopology::EstablishTopology( VSet<3U>&,const multimap<string,string>&,const multimap<string,vector<size_t> >&,bool,bool,bool,bool);





template<uint32_t dim>
bool ModelTopology::EstablishTopology( VSet<dim>& vset,
                                       bool require_unique_names_for_vol_surf_lines,
                                       bool correct_orientation_of_surface_elements,
                                       bool reassign_boundary_flags )
{
    ErrorHandler& csmp_error( ErrorHandler::Instance() );
    bool checks_passed(true);
  
    // 1. merge regions
    // -------------------------------------------------------
    if ( require_unique_names_for_vol_surf_lines )
        RemoveLowDimCellsFromDomains( vset );

    // 2. check numbering of keys and values in map
    // -------------------------------------------------------
    map<size_t,size_t>  old_and_new_elmtids;
    CreateNewCellNumbers( old_and_new_elmtids, false );
    bool check_whether_max_value_is_size_minus1( true );
    if ( !ConsecutiveSequenceChecker::IsKeyRangeOfUnsignedIntConsecutive( old_and_new_elmtids, check_whether_max_value_is_size_minus1 ) ) {
         csmp_error.Note( WARNING, "ModelTopology::EstablishTopology:", "input element number range is not consecutive.");
         // looking at the input  range
         cerr <<"\n\tfirst element-Idx stored in model topology: "<< (*old_and_new_elmtids.begin()).first;
         cerr <<"\n\tlast element-Idx stored in model topology: "<< (*old_and_new_elmtids.rbegin()).first <<"\n";
         // printing the new element range
         set<size_t>  range;
         for ( auto it=old_and_new_elmtids.begin(); it!=old_and_new_elmtids.end(); ++it ) range.insert( (*it).first );
         cerr <<"\n\telement Idx range (only printing the non-consective element numbers in the sequence):";
         size_t last_value(0U);
         for ( auto sit : range ) {
              if ( sit > 0U and sit != last_value+1U ) {
                   cerr <<"\n\t\t"<< last_value <<" sequence break "<< sit;
                }
              last_value = sit;
           }
         cerr <<"\n\n";
         checks_passed = false;
      }

    if ( !ConsecutiveSequenceChecker::IsValueRangeOfUnsignedIntConsecutive( old_and_new_elmtids, check_whether_max_value_is_size_minus1 ) ) {
         csmp_error.Note( WARNING, "ModelTopology::EstablishTopology:", "output (new) element number range is not consecutive.");
         RenumberCells( vset, check_whether_max_value_is_size_minus1=false ); // false=done already
         checks_passed = false;
      }
 
    // 3. assign boundary flags for box-shaped model
    // -----------------------------------------------
    if ( reassign_boundary_flags ) {
         if ( !AssignBoxShapedModelFlags(vset) )
           csmp_error.Note( ERROR, "ModelTopology::EstablishTopology:",
                             "although this claims to be a box-shaped model, a correct BOX_BOUNDARY flagging could not be established." );
      }
      
    // 4. correct surface mesh orientation
    // ---------------------------------------
    if constexpr ( dim == 2U )
      if ( correct_orientation_of_surface_elements )
        vset.RenumberElementsCounterClockwise2D();
      
    return checks_passed;
}

template bool ModelTopology::EstablishTopology( VSet<1U>&,bool,bool,bool);
template bool ModelTopology::EstablishTopology( VSet<2U>&,bool,bool,bool);
template bool ModelTopology::EstablishTopology( VSet<3U>&,bool,bool,bool);












/*
    Box Shaped Model related
*/


/**
A box-shaped model has walls that lie in the XY, XZ, and YZ planes of
the coordinate system. These wall must be identified by groups of
surface elements with the correct CSP names LEFT, RIGHT, BOTTOM,
TOP, FRONT and BACK. If these boundary identifying surfaces are present
the topology is interpreted as box shaped. A model can also be 
box shaped if the top boundary is not present but a surface exists
in its place that is called IRREGULAR.  

@return If the model contains the aforementioned boundary surfaces 'true' is
returned, else 'false'.  
*/
bool  ModelTopology::BoxShapedModel() const
 {
    map<string,bool>            box_boundaries;
    map<string,bool>::iterator  bit;
    
    // boundaries
    box_boundaries.insert( make_pair(string("BOTTOM"),false) );
    box_boundaries.insert( make_pair(string("LEFT"),false) );
    box_boundaries.insert( make_pair(string("RIGHT"),false) );
    box_boundaries.insert( make_pair(string("TOP"),false) );
    box_boundaries.insert( make_pair(string("FRONT"),false) );
    box_boundaries.insert( make_pair(string("BACK"),false) );

    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); ++it )
      if ( (bit=box_boundaries.find((*it).first)) != box_boundaries.end() )
        (*bit).second = true;
        
    // checking whether all boundary regions were found in the dataset
    for (  bit=box_boundaries.begin(); bit!=box_boundaries.end(); bit++ )
      if ( (*bit).second == false ) return false;
      
    return true;

 } // end BoxShapedModel




 bool  ModelTopology::RectangleShapedModel() const
 {
    // making a boundary map
    map<string,bool>  box_boundaries;
    box_boundaries.insert( make_pair(string("BOTTOM"),false) );
    box_boundaries.insert( make_pair(string("LEFT"),false) );
    box_boundaries.insert( make_pair(string("RIGHT"),false) );
    box_boundaries.insert( make_pair(string("TOP"),false) );
    
    map<string,bool>::iterator  bit;
    for ( auto it=model_domains_.begin(); it!=model_domains_.end(); it++ )
      if ( (bit=box_boundaries.find((*it).first)) != box_boundaries.end() )
        (*bit).second = true;
        
    // checking whether all boundaries were found in the dataset
    for (  bit=box_boundaries.begin(); bit!=box_boundaries.end(); bit++ )
      if ( (*bit).second == false ) return false;
      
    return true;

 } // end RectangleShapedModel




/**
 
 Writes the standard boundary name string objects
 into the supplied set.

 An empty set of strings that will be initialized with the boundary
 names. The set is emptied before the data are stored if it already
 contains strings.
 */
 void BoundariesOfBoxShapedModel( set<string>& bs )
  {
     if ( !bs.empty() )
         bs.erase( bs.begin(), bs.end() );
     bs.insert("BOTTOM");
     bs.insert("LEFT");
     bs.insert("RIGHT");
     bs.insert("TOP");
     bs.insert("FRONT");
     bs.insert("BACK");
     bs.insert("BACK_BOTTOM");
     bs.insert("BACK_RIGHT");
     bs.insert("BACK_TOP");
     bs.insert("BACK_LEFT");
     bs.insert("BOTTOM_LEFT");
     bs.insert("BOTTOM_RIGHT");
     bs.insert("TOP_RIGHT");
     bs.insert("TOP_LEFT");
     bs.insert("FRONT_BOTTOM");
     bs.insert("FRONT_RIGHT");
     bs.insert("FRONT_TOP");
     bs.insert("FRONT_LEFT");
  }


 void BoundariesOfRectangleShapedModel( set<string>& bs )
  {
     if ( !bs.empty() ) bs.erase( bs.begin(), bs.end() );
     bs.insert("BOTTOM");
     bs.insert("LEFT");
     bs.insert("RIGHT");
     bs.insert("TOP");
  }



/**
    Overwrites all pre-existing boundary flags.
*/
 template<uint32_t dim>
 bool ModelTopology::AssignBoxShapedModelFlags( VSet<dim>& vset ) const
 {
     ErrorHandler& csmp_error ( ErrorHandler::Instance() );
     bool flagging_was_done_successfully(false);

     // flag boundaries if the model is box-shaped ( 3D )
     // ------------------------------------------------------
     if constexpr ( dim == 3U ) {
         if ( BoxShapedModel() )
           {
              if ( csmp_error.Verbose() )
                {
                   cout <<"\nModelTopology::AssignBoxShapedModelFlags: The model is 'box shaped'. ";
                   cout <<"Re-assigning boundary flags to box-shaped model..."<< endl;
                }
               // flagging the boundary nodes according to CSMP specs
               flagging_was_done_successfully = FlagNodesUsingBoundaryDomains( vset );
           }
       }
     // flag boundaries if the model is rectangle-shaped ( 2D )
     // -------------------------------------------------------
     else if constexpr ( dim == 2U ) {
           if ( RectangleShapedModel() )
             {
                 if ( csmp_error.Verbose() ) {
                      cout <<"\nModelTopology::AssignBoxShapedModelFlags: The model is 'rectangle shaped'. ";
                      cout <<"Building neighbor connectivity and assigning boundary flags in rectangle-shaped model..."<< endl;
                   }
                 // for all surface elements in the mesh which have bar element neighbors,
                 // assign appropriate boundary flags
                 flagging_was_done_successfully = FlagNodesUsingBoundaryDomains( vset );
             }
            return flagging_was_done_successfully;
         }
         
    return flagging_was_done_successfully;
    
 } // end AssignBoxShapedModelFlags

 template bool ModelTopology::AssignBoxShapedModelFlags( VSet<2U>& ) const;
 template bool ModelTopology::AssignBoxShapedModelFlags( VSet<3U>& ) const;





/**
    Assigns the BOX_BOUNDARY flags of the nodes of a model that is not box-shaped, overwriting all existing flags.
    The flag of a node follows from
    - the lower-dimensional domains with boundary names that contain it (line elements in 2D, surface elements in 3D):
      a reserved name (LEFT, RIGHT, BOTTOM, TOP, FRONT, BACK, IRREGULAR, INTERNAL) gives the corresponding flag, another
      name that contains 'BOUNDARY' gives IRREGULAR ('SPLITBOUNDARY' is not a boundary name);
    - the hull of the mesh, i.e. the faces of the elements of the dimension of the model that belong to a single
      element, which gives IRREGULAR. Where two such faces coincide (same node coordinates), the mesh is split along an
      internal surface; this gives INTERNAL.
    Where these meet, mostSpecificBoundaryFlag() decides (corner > edge > side > IRREGULAR > INTERNAL > NOT; sides that
    meet give the edge or corner that they share). All other nodes are flagged NOT.

    The flags in the input cannot be used for such models: for 2D models, ANSYS flags all nodes of the surface mesh.
    However, the element connectivity and the TOPO_TYPE flags that are established next depend on the flags.

    @note This is the first estimate, made before regions are removed with the regions file and before Boundary objects
    exist. Model::Initialize() recomputes the flags afterwards (BoundaryInterface::RecreateBoundaryFlagsOfNodes()).
    @return true if nodes were flagged as located on a boundary
*/
template<uint32_t dim>
bool ModelTopology::FlagNodesOfIrregularModel( VSet<dim>& vset ) const
  {
     map<size_t,set<BOX_BOUNDARY>>  flags_of_node;
     auto element_type = [&vset]( size_t e ) {
          return static_cast<CSMP_FEM_TYPE>( vset.HybridElementTypeMesh() ? vset.ElementType(e) : vset.ElementType(0) );
       };
     auto has_model_dimension = []( CSMP_FEM_TYPE etype ) { return dim == 3U ? isVolumeElement( etype ) : isSurfaceElement( etype ); };
     auto is_one_dimension_lower = []( CSMP_FEM_TYPE etype ) { return dim == 3U ? isSurfaceElement( etype ) : isLineElement( etype ); };

     // 1. lower-dimensional domains with boundary names
     for ( const auto& it : model_domains_ ) {
          const string& name{ it.first };
          if ( it.second.first.empty() || it.second.second.empty() ) continue;
          if ( !is_one_dimension_lower( parseFiniteElementType( *it.second.first.begin() ) ) ) continue;
          BOX_BOUNDARY flag{ NOT };
          if ( isDiagnosticBoxBoundaryClassifier( name ) || name == "IRREGULAR" || name == "INTERNAL" ) flag = parseBoundary( name );
          if ( flag == NOT || flag == MULTIPLE ) {
               // ('SPLITBOUNDARY' regions are located on the inside)
               if ( name.find("BOUNDARY") == string::npos || name.find("SPLITBOUNDARY") != string::npos ) continue; // not a boundary
               flag = IRREGULAR;
            }
          for ( const size_t cell : it.second.second )
            for ( auto nit=vset.PlistBegin(cell); nit!=vset.PlistEnd(cell); ++nit )
              flags_of_node[ *nit ].insert( flag );
       }

     // 2. hull: faces that belong to a single element of the dimension of the model
     map<set<size_t>,uint32_t>  elements_of_face; // nodes of face -> number of elements
     for ( size_t e{0}; e<vset.Elements(); ++e ) {
          const CSMP_FEM_TYPE etype{ element_type(e) };
          if ( !has_model_dimension( etype ) ) continue;
          const uint32_t faces{ CSMP_ElementSpecifications::FacesPerElementOfType( etype ) };
          for ( uint32_t f{0U}; f<faces; ++f ) {
               set<size_t> face;
               const uint32_t nodes{ CSMP_ElementSpecifications::NodesPerFaceForElementOfType( etype, f ) };
               for ( uint32_t j{0U}; j<nodes; ++j )
                 face.insert( *( vset.PlistBegin(e) + CSMP_ElementSpecifications::FaceNodeForElementOfType( etype, f, j ) ) );
               elements_of_face[ face ]++;
            }
       }
     // faces without neighbor that coincide with another one are located on an internal surface along which the mesh is split
     map<vector<vector<double>>,uint32_t>  faces_at_location;
     auto location = [&vset]( const set<size_t>& face ) {
          vector<vector<double>> points;
          for ( const size_t node : face ) {
               points.emplace_back();
               for ( uint32_t c{0U}; c<dim; ++c ) points.back().push_back( vset.P( c, node ) );
            }
          sort( points.begin(), points.end() );
          return points;
       };
     for ( const auto& face : elements_of_face )
       if ( face.second == 1U ) faces_at_location[ location( face.first ) ]++;
     for ( const auto& face : elements_of_face )
       if ( face.second == 1U ) {
            const BOX_BOUNDARY flag{ faces_at_location[ location( face.first ) ] > 1U ? INTERNAL : IRREGULAR };
            for ( const size_t node : face.first ) flags_of_node[ node ].insert( flag );
         }

     // 3. assignment
     for ( auto bit=vset.BFlagsBegin(); bit!=vset.BFlagsEnd(); ++bit ) (*bit) = NOT;
     size_t flagged{0};
     for ( const auto& nit : flags_of_node ) {
          const BOX_BOUNDARY flag{ mostSpecificBoundaryFlag( nit.second, dim ) };
          vset.BFlag( nit.first, flag );
          if ( flag != NOT ) flagged++;
       }
     if ( ErrorHandler::Instance().Verbose() ) {
          cout <<"\nModelTopology::FlagNodesOfIrregularModel: the model is not box-shaped; "<< flagged;
          cout <<" nodes were flagged using the boundary domains and the hull of the mesh."<< endl;
       }
     return flagged > 0;
  } // end FlagNodesOfIrregularModel

template bool ModelTopology::FlagNodesOfIrregularModel( VSet<2U>& ) const;
template bool ModelTopology::FlagNodesOfIrregularModel( VSet<3U>& ) const;




/**
       Deduces boundary flags from region names, including the basic BOX_BOUNDARY flags,
       All other boundary regions (regionts that contain the string "BOUNDARY" are flagged IRREGULAR.
       
       @author SKM
       @date 17/10/2021
*/
bool ModelTopology::FlagNodesUsingBoundaryDomains( VSet<2U>& vset ) const
  {
     set<string> boundary_regions;

     // 0. Extracting the names of valid BOUNDARY regions from file
     // -----------------------------------------------------------
     //  region name  etypes-of-region  elmt-ids for region
     //   map<string, pair<set<string>,vector<uint32_t> > >  model_domains_;
     for ( auto& it : model_domains_ ) {
          const string region_name{ it.first };
          if ( region_name.find("BOUNDARY") != string::npos ||
               region_name.find("IRREGULAR") != string::npos ) {
               // if it is a lower dimensional region
               const auto etype = it.second.first.begin(); // .first.begin());
               if ( isLineElement( parseFiniteElementType(*etype) ) == true )
                 boundary_regions.insert( region_name );
            }
       }
     
     // 1. Making map of the target regions in which to search for the boundary elements
     deque<size_t>  nodes_left, nodes_right, nodes_bottom, nodes_top, nodes_irregular;
     vector<size_t>::const_iterator  bit;

     for ( bit=CellsOfDomainBegin("BOTTOM");
           bit!=CellsOfDomainEnd("BOTTOM"); bit++ )
       for ( auto nit=vset.PlistBegin(*bit); nit!=vset.PlistEnd(*bit); ++nit )
         nodes_bottom.push_back( (*nit) );
       
     for ( bit=CellsOfDomainBegin("RIGHT");
           bit!=CellsOfDomainEnd("RIGHT"); bit++ )
       for ( auto nit=vset.PlistBegin(*bit); nit!=vset.PlistEnd(*bit); ++nit )
         nodes_right.push_back( (*nit) );
       
     for ( bit=CellsOfDomainBegin("TOP");
           bit!=CellsOfDomainEnd("TOP"); bit++ )
       for ( auto nit=vset.PlistBegin(*bit); nit!=vset.PlistEnd(*bit); ++nit )
         nodes_top.push_back( (*nit) );
       
     for ( bit=CellsOfDomainBegin("LEFT");
           bit!=CellsOfDomainEnd("LEFT"); bit++ )
       for ( auto nit=vset.PlistBegin(*bit); nit!=vset.PlistEnd(*bit); ++nit )
         nodes_left.push_back( (*nit) );
 
      for ( auto& it : boundary_regions )
       for ( bit=CellsOfDomainBegin(it.c_str());
             bit!=CellsOfDomainEnd(it.c_str()); bit++ )
         for ( auto nit=vset.PlistBegin(*bit); nit!=vset.PlistEnd(*bit); ++nit )
           nodes_irregular.push_back( (*nit) );

     // making these containers unique
     sort( nodes_bottom.begin(), nodes_bottom.end() );
     nodes_bottom.erase( unique( nodes_bottom.begin(), nodes_bottom.end() ), nodes_bottom.end() );

     sort( nodes_right.begin(), nodes_right.end() );
     nodes_right.erase( unique( nodes_right.begin(), nodes_right.end() ), nodes_right.end() );

     sort( nodes_top.begin(), nodes_top.end() );
     nodes_top.erase( unique( nodes_top.begin(), nodes_top.end() ), nodes_top.end() );

     sort( nodes_left.begin(), nodes_left.end() );
     nodes_left.erase( unique( nodes_left.begin(), nodes_left.end() ), nodes_left.end() );

     sort( nodes_irregular.begin(), nodes_irregular.end() );
     nodes_irregular.erase( unique( nodes_irregular.begin(), nodes_irregular.end() ), nodes_irregular.end() );


     // 2. Going over the nodes, making BOX_BOUNDARY flag assignments
     // -------------------------------------------------------------
     // zapping all previous box boundary flags
     for ( auto abit=vset.BFlagsBegin(); abit!= vset.BFlagsEnd(); ++abit ) (*abit) = NOT;
     // (starting with the least specific regions so that their corners are overwritten by box boundary flags)
     for ( auto nit : nodes_irregular ) vset.BFlag( nit, IRREGULAR );
     for ( auto nit : nodes_bottom ) vset.BFlag( nit, BOTTOM );
     for ( auto nit : nodes_right ) vset.BFlag( nit, RIGHT );
     for ( auto nit : nodes_top ) vset.BFlag( nit, TOP );
     for ( auto nit : nodes_left ) vset.BFlag( nit, LEFT );


     // 3. finding the corners of a box-shaped model, if any
     // ----------------------------------------------------
     if ( !nodes_left.empty() && !nodes_bottom.empty() ) {
          vector<size_t> cnr;
          set_intersection( nodes_left.begin(), nodes_left.end(),
                            nodes_bottom.begin(), nodes_bottom.end(),
                            back_inserter( cnr ) );
         
          assert( !cnr.empty() );
          vset.BFlag( cnr[0], CNR1 );
       }

     if ( !nodes_right.empty() && !nodes_bottom.empty() ) {
          vector<size_t> cnr;
          set_intersection( nodes_right.begin(), nodes_right.end(),
                            nodes_bottom.begin(), nodes_bottom.end(),
                            back_inserter( cnr ) );
         
          assert( !cnr.empty() );
          vset.BFlag( cnr[0], CNR2 );
       }

     if ( !nodes_right.empty() && !nodes_top.empty() ) {
          vector<size_t> cnr;
          set_intersection( nodes_right.begin(), nodes_right.end(),
                            nodes_top.begin(), nodes_top.end(),
                            back_inserter( cnr ) );
         
          assert( !cnr.empty() );
          vset.BFlag( cnr[0], CNR3 );
       }

     if ( !nodes_left.empty() && !nodes_top.empty() ) {
          vector<size_t> cnr;
          set_intersection( nodes_left.begin(), nodes_left.end(),
                            nodes_top.begin(), nodes_top.end(),
                            back_inserter( cnr ) );
         
          assert( !cnr.empty() );
          vset.BFlag( cnr[0], CNR4 );
       }

     // 4. potential corners with an irregular boundary
     // -----------------------------------------------

     // if there is an irregular boundary on the model top instead of TOP
     if ( !nodes_irregular.empty() && nodes_top.empty() ) {
         if ( !nodes_left.empty() ) {
              vector<size_t> cnr;
              set_intersection( nodes_irregular.begin(), nodes_irregular.end(),
                                nodes_left.begin(), nodes_left.end(),
                                back_inserter( cnr ) );
             
              vset.BFlag( cnr[0], CNR4 );
           }
         if ( !nodes_right.empty() ) {
              vector<size_t> cnr;
              set_intersection( nodes_irregular.begin(), nodes_irregular.end(),
                                nodes_right.begin(), nodes_right.end(),
                                back_inserter( cnr ) );
             
              vset.BFlag( cnr[0], CNR3 );
           }
       }

     // if there is an irregular boundary on the model bottom instead of BOTTOM
     if ( !nodes_irregular.empty() && nodes_bottom.empty() ) {
         if ( !nodes_left.empty() ) {
              vector<size_t> cnr;
              set_intersection( nodes_irregular.begin(), nodes_irregular.end(),
                                nodes_left.begin(), nodes_left.end(),
                                back_inserter( cnr ) );
             
              vset.BFlag( cnr[0], CNR1 );
           }
         if ( !nodes_right.empty() ) {
              vector<size_t> cnr;
              set_intersection( nodes_irregular.begin(), nodes_irregular.end(),
                                nodes_right.begin(), nodes_right.end(),
                                back_inserter( cnr ) );
             
              vset.BFlag( cnr[0], CNR2 );
           }
       }

     return true;

  } // end FlagNodesUsingBoundaryDomains(2D)





 



 /**

 Infer_BOX_BOUNDARY_EdgesAndCornersFlagsFromSideFlags() 
 looks for families of surface
 elements in the supplied model topology which are named FRONT, BACK,
 LEFT, RIGHT, TOP and BOTTOM. If these can be found the model is accepted
 as box shaped and the missing edge and corner point boundary flags
 are assigned to the input VSet in addition of the ones for the nodes
 at the model surface.

 @section ModelTopology_cpp_arguments_6 Input Arguments

 The method needs a reference to the model topology and the
 corresponding VSet.

 @return Nodes in the argument VSet will be assigned the correct boundary flags
 if the model is genuinely box-shaped and the correct surface family
 names have been assigned.

 @section ModelTopology_cpp_implementation_3 Implementation

 Since the method intersects the bounding surfaces of the box-shaped model
 it gets confused if these have not been labeled according to CSMP
 conventions which require that x increases from LEFT to RIGHT, y
 increases from BOTTOM to TOP, and z increases from BACK to FRONT.
 */
 /// method only checks whether the 4 corners are present and report missing ones, returning false.
bool ModelTopology::Infer_BOX_BOUNDARY_EdgeAndCornerFlagsFromSideFlags( const VSet<2U>& vset ) const
 {
     ErrorHandler& csmp_error ( ErrorHandler::Instance() );
     csmp_error.Note( WARNING, "ModelTopology<2>::Infer_BOX_BOUNDARY_EdgeAndCornerFlagsFromSideFlags:",
                       "Rectangular model has no edges.");
     // checking for the presence of corners
     set<BOX_BOUNDARY> corners;
     for ( auto bit=vset.BFlagsBegin(); bit!=vset.BFlagsEnd(); ++bit )
       if ( (*bit) == CNR1 || (*bit) == CNR2 || (*bit) == CNR3 || (*bit) == CNR4 )
         corners.insert( static_cast<BOX_BOUNDARY>(*bit) );
      
     // reporting potential errors 
     if ( corners.size() != 4U ) {
          if ( !corners.empty() ) {
               cerr <<"\n\tdetected corners: ";
               for ( auto cit=corners.begin(); cit!=corners.end(); ++cit )
                 cerr << parseBoundary( (*cit) ) <<" ";
               cerr << endl;
            }
          csmp_error.Note( ERROR, "ModelTopology<2>::Infer_BOX_BOUNDARY_EdgeAndCornerFlagsFromSideFlags:",
                            "Some of the model corners are not flagged.");
          return false;
       }
     return true;
 }
 
 

 
 
/**
    Identifies the BOX_BOUNDARY  of nodes based on names of the regions that they belong to.
        
    @atttention  this method does NOT rely of neighbor connectivity between elements.
    Instead, edges are found by intersecting the side boundaries and corners are found by intersecting these edges.
*/
bool ModelTopology::FlagNodesUsingBoundaryDomains( VSet<3U>& vset ) const
  {
     ErrorHandler& csmp_error( ErrorHandler::Instance() );

     set<string> boundary_regions;

     // 0. Extracting the names of valid BOUNDARY regions from file
     // -----------------------------------------------------------
     //  region name  etypes-of-region  elmt-ids for region
     //   map<string, pair<set<string>,vector<uint32_t> > >  model_domains_;
     for ( auto& it : model_domains_ ) {
          const string region_name{ it.first };
          if ( region_name.find("BOUNDARY") != string::npos ||
               region_name.find("IRREGULAR") != string::npos ) {
               const auto etype = it.second.first.begin(); // .first.begin());
               // if it is a lower dimensional region
               if ( !isVolumeElement( parseFiniteElementType(*etype) ) == true )
                 boundary_regions.insert( region_name );
            }
       }

     // 1. Making node ID sets for each of the standard boundaries
     // box boundaries
     // expects "BOTTOM","LEFT","RIGHT","TOP","FRONT","BACK"
     deque<size_t>  bottom, right, left, top, front, back,
                    front_left, front_right, front_bottom, front_top,
                    bottom_left, bottom_right,
                    back_bottom, back_left, back_top, back_right,
                    top_left, top_right, irregular;

     auto end_it{ CellsOfDomainEnd("BOTTOM") };
     for ( auto it=CellsOfDomainBegin("BOTTOM"); it!=end_it; it++ ) {
           // accessing contiguous ranges of element ID's with it->size_t
           for ( auto vit=vset.PlistBegin(*it); vit!=vset.PlistEnd(*it); vit++ )
             bottom.push_back( (*vit) );
       }
     end_it = CellsOfDomainEnd("LEFT");
     for ( auto it=CellsOfDomainBegin("LEFT"); it!=end_it; it++ ) {
           for ( auto vit=vset.PlistBegin(*it); vit!=vset.PlistEnd(*it); vit++ )
             left.push_back( (*vit) );
       }
     end_it = CellsOfDomainEnd("RIGHT");
     for ( auto it=CellsOfDomainBegin("RIGHT"); it!=end_it; it++ ) {
           for ( auto vit=vset.PlistBegin(*it); vit!=vset.PlistEnd(*it); vit++ )
             right.push_back( (*vit) );
       }
     end_it = CellsOfDomainEnd("TOP");
     for ( auto it=CellsOfDomainBegin("TOP"); it!=end_it; it++ ) {
           for ( auto vit=vset.PlistBegin(*it); vit!=vset.PlistEnd(*it); vit++ )
             top.push_back( (*vit) );
       }
     end_it = CellsOfDomainEnd("FRONT");
     for ( auto it=CellsOfDomainBegin("FRONT"); it!=end_it; it++ ) {
           for ( auto vit=vset.PlistBegin(*it); vit!=vset.PlistEnd(*it); vit++ )
             front.push_back( (*vit) );
       }
     end_it = CellsOfDomainEnd("BACK");
     for ( auto it=CellsOfDomainBegin("BACK"); it!=end_it; it++ ) {
           for ( auto vit=vset.PlistBegin(*it); vit!=vset.PlistEnd(*it); vit++ )
             back.push_back( (*vit) );
       }
     for ( auto& it : boundary_regions )
       for ( auto bit=CellsOfDomainBegin(it.c_str());
             bit!=CellsOfDomainEnd(it.c_str()); bit++ )
         for ( auto nit=vset.PlistBegin(*bit); nit!=vset.PlistEnd(*bit); ++nit )
           irregular.push_back( (*nit) );     

     // making these containers unique
     sort( bottom.begin(), bottom.end() );
     bottom.erase( unique( bottom.begin(), bottom.end() ), bottom.end() );

     sort( right.begin(), right.end() );
     right.erase( unique( right.begin(), right.end() ), right.end() );

     sort( top.begin(), top.end() );
     top.erase( unique( top.begin(), top.end() ), top.end() );

     sort( left.begin(), left.end() );
     left.erase( unique( left.begin(), left.end() ), left.end() );

     sort( front.begin(), front.end() );
     front.erase( unique( front.begin(), front.end() ), front.end() );

     sort( back.begin(), back.end() );
     back.erase( unique( back.begin(), back.end() ), back.end() );

     sort( irregular.begin(), irregular.end() );
     irregular.erase( unique( irregular.begin(), irregular.end() ), irregular.end() );


     // -------------------------------------------------------------------------------
     // intersecting the sides to identify the edges
     // -------------------------------------------------------------------------------
     // FRONT_LEFT
     set_intersection( front.begin(), front.end(), left.begin(), left.end(), back_inserter(front_left) );
     if ( front_left.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "FRONT_LEFT (EDGE12) could not be identified");

     // FRONT_RIGHT
     set_intersection( front.begin(), front.end(), right.begin(), right.end(), back_inserter(front_right) );
     if ( front_right.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "FRONT_RIGHT (EDGE10) could not be identified");

     // FRONT_BOTTOM
     set_intersection( front.begin(), front.end(), bottom.begin(), bottom.end(), back_inserter(front_bottom) );
     if ( front_bottom.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "FRONT_BOTTOM (EDGE9) could not be identified");

     // FRONT_TOP
     set_intersection( front.begin(), front.end(), top.begin(), top.end(), back_inserter(front_top) );
     if ( front_top.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "FRONT_TOP (EDGE11) could not be identified");

     // BOTTOM_LEFT
     set_intersection( bottom.begin(), bottom.end(), left.begin(), left.end(), back_inserter(bottom_left) );
     if ( bottom_left.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "BOTTOM_LEFT (EDGE5) could not be identified");

     // BOTTOM_RIGHT
     set_intersection( bottom.begin(), bottom.end(), right.begin(), right.end(), back_inserter(bottom_right) );
     if ( bottom_right.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "BOTTOM_RIGHT (EDGE6) could not be identified");

     // BACK_BOTTOM
     set_intersection( back.begin(), back.end(), bottom.begin(), bottom.end(), back_inserter(back_bottom) );
     if ( back_bottom.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "BACK_BOTTOM (EDGE1) could not be identified");

     // BACK_LEFT
     set_intersection( back.begin(), back.end(), left.begin(), left.end(), back_inserter(back_left) );
     if ( back_left.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "BACK_LEFT (EDGE4) could not be identified");

     // TOP_LEFT
     set_intersection( top.begin(), top.end(), left.begin(), left.end(), back_inserter(top_left) );
     if ( top_left.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "TOP_LEFT (EDGE8) could not be identified");

     // BACK_TOP
     set_intersection( back.begin(), back.end(), top.begin(), top.end(), back_inserter(back_top) );
     if ( back_top.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "BACK_TOP (EDGE3) could not be identified");

     // TOP_RIGHT
     set_intersection( top.begin(), top.end(), right.begin(), right.end(), back_inserter(top_right) );
     if ( top_right.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "TOP_RIGHT (EDGE7) could not be identified");

     // BACK_RIGHT
     set_intersection( back.begin(), back.end(), right.begin(), right.end(), back_inserter(back_right) );
     if ( back_right.empty() )
       csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "BACK_RIGHT (EDGE2) could not be identified");

     // 2. Flagging the nodes on the sides according to the boundaries
     // zapping all previous box boundary flags
     for ( auto bit=vset.BFlagsBegin(); bit!= vset.BFlagsEnd(); ++bit ) (*bit) = NOT;
     // assigning "IRREGULAR","BOTTOM","LEFT","RIGHT","TOP","FRONT","BACK"
     for ( auto& it : irregular ) vset.BFlag( it, IRREGULAR ); // IRREGULAR_OUTSIDE
     for ( auto& it : bottom ) vset.BFlag( it, BOTTOM );       // BOTTOM_OUTSIDE
     for ( auto& it : left ) vset.BFlag( it, LEFT );           // LEFT_OUTSIDE
     for ( auto& it : right ) vset.BFlag( it, RIGHT );         // RIGHT_OUTSIDE
     for ( auto& it : top ) vset.BFlag( it, TOP );             // TOP_OUTSIDE
     for ( auto& it : front ) vset.BFlag( it, FRONT );         // FRONT_OUTSIDE
     for ( auto& it : back ) vset.BFlag( it, BACK );           // BACK_OUTSIDE
     // edges
     for ( auto& it : back_bottom ) vset.BFlag( it, EDGE1 );  // BACK_BOTTOM
     for ( auto& it : back_right ) vset.BFlag( it, EDGE2 );   // BACK_RIGHT
     for ( auto& it : back_top ) vset.BFlag( it, EDGE3 );     // BACK_TOP
     for ( auto& it : back_left ) vset.BFlag( it, EDGE4 );    // BACK_LEFT
     for ( auto& it : bottom_left ) vset.BFlag( it, EDGE5 );  // BOTTOM_LEFT
     for ( auto& it : bottom_right ) vset.BFlag( it, EDGE6 ); // BOTTOM_RIGHT
     for ( auto& it : top_right ) vset.BFlag( it, EDGE7 );    // TOP_RIGHT
     for ( auto& it : top_left ) vset.BFlag( it, EDGE8 );     // TOP_LEFT
     for ( auto& it : front_bottom ) vset.BFlag( it, EDGE9 ); // FRONT_BOTTOM
     for ( auto& it : front_right ) vset.BFlag( it, EDGE10 ); // FRONT_RIGHT
     for ( auto& it : front_top ) vset.BFlag( it, EDGE11 );   // FRONT_TOP
     for ( auto& it : front_left ) vset.BFlag( it, EDGE12 );  // FRONT_LEFT

     // Flagging the corner nodes

     // The -Z axis (backward) facing plane of the model
     // CNR1
     {
       deque<size_t> corner;
       set_intersection( back_left.begin(), back_left.end(),
                         back_bottom.begin(), back_bottom.end(), back_inserter(corner) );

       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR1 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR_MIN );
     }
     
     // CNR2
     {
       deque<uint32_t> corner;
       set_intersection( back_bottom.begin(), back_bottom.end(),
                         back_right.begin(), back_right.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR2 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR2 );
     }
     // CNR3
     {
       deque<uint32_t> corner;
       set_intersection( back_right.begin(), back_right.end(),
                         back_top.begin(), back_top.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR3 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR3 );
     }
     // CNR4
     {
       deque<uint32_t> corner;
       set_intersection( back_left.begin(), back_left.end(),
                         back_top.begin(), back_top.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR4 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR4 );
     }
     // The Z axis (forward) facing plane of the model
     // CNR5
     {
       deque<uint32_t> corner;
       set_intersection( front_left.begin(), front_left.end(),
                         front_bottom.begin(), front_bottom.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR5 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR5 );
     }
     // CNR6
     {
       deque<uint32_t> corner;
       set_intersection( front_right.begin(), front_right.end(),
                         front_bottom.begin(), front_bottom.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR6 could not be identified");
      else vset.BFlag( (*corner.begin()), CNR6 );
     }
     // CNR7
     {
       deque<uint32_t> corner;
       set_intersection( front_right.begin(), front_right.end(),
                         front_top.begin(), front_top.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR7 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR_MAX );
     }
     // CNR8
     {
       deque<uint32_t> corner;
       set_intersection( front_left.begin(), front_left.end(),
                         front_top.begin(), front_top.end(), back_inserter(corner) );
       if ( corner.empty() )
         csmp_error.Note( WARNING, "ModelTopology<3>::FlagNodesUsingBoundaryDomains", "CNR8 could not be identified");
       else vset.BFlag( (*corner.begin()), CNR8 );
     }

     if ( csmp_error.Verbose() ) {
          cout <<"\nModelTopology<3>::FlagNodesUsingBoundaryDomains: ";
          cout <<"Assigned CSMP associated boundary flags to the nodes."<< endl;
       }

     return true;

  } // end FlagNodesUsingBoundaryDomains

// DEBUGGING
//cerr <<"\nModelTopology::FlagNodesUsingBoundaryDomains: boundary flags:\n";
//size_t counter{0};
//for ( auto it=vset.BFlagsBegin(); it!=vset.BFlagsEnd(); ++it, ++counter )
//  if ( static_cast<BOX_BOUNDARY>(*it) != NOT ) {
//       cerr <<" "<< counter <<":"<< parseBoundary( static_cast<BOX_BOUNDARY>(*it) );
//    }
//cerr << endl << endl;

 
 } // end namespace csmp

