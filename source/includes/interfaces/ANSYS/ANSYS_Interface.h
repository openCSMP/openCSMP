// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ANSYS_INTERFACE_H
#define ANSYS_INTERFACE_H

#include "CSMP_definitions.h"
#include "ANSYS_ElementSpecifications.h"
#include "CSMP_ElementSpecifications.h"

namespace csmp {

class ModelTopology;
class ANSYS_ElementSpecifications;
template<uint32_t> class VSet;
template<uint32_t> class Model;

/**
 
@brief File based interface between ANSYS and CSMP.

To provide a file-based interface between the TETRA meshing tool from
ANSYS Technologies Inc. and CSMP which also allows to extract parts of the
input mesh selectively, assign material properties, boundary conditions
and to rigorously test the incorporated mesh for its compliance with
CSMP requirements.
 
@author S.K. Matthai
@author S. Geiger
@author S.G. Roberts
@date 2001
 
@section ANSYS_Interface_h_design Design Intent
 
File reading has been broken up into modules such that with possible 
changes only small bits of code must be recreated. Also files have been
separated into text and binary input, such that the user-readable part
is readily accessible in textformat while the bulk of the data reside
in an efficiently readable binary file.
 

@section ANSYS_Interface_h_applicability Applicability

To files which have been written with a specific output module created
specifically for CSP by ANSYS technologies (Ulrike Wolf, Berlin).
 
 
@section ANSYS_Interface_h_participants Participants

The ANSYS interface uses the classes VSet, FEM_Primitive and 
ModelTopology to store the information in which has been retrieved 
from file. 
 
 
@section ANSYS_Interface_h_implementation Implementation

Two files: one human readable text (.asc = ASCII) file and a binary (.dat) file
that can be transferred across platforms (Windows OSX, linux etc/).

The regions and material file ('*.asc'):

- model name (line break)

- Comment line (header): 1. filename, 2. date of generaton

- Number of labelled objects

- Table with objects, element types, material ID values (rock types), number of elements (cells)

@code
  Object   element-type   material ID   number-of-elements
  LIV          TETRA_4      3                  760
  BOXS         TRI_3        0                  2030
  CURVES       BAR_2        0                  20
@endcode

The material ID facilitates the association of 'rock types' with model regions.
  
- List of elements making up each region (numbered 0...n-1),  preceded by region name and 
number of elements of region.

@code
  LIV_SMALL 6
  12 13 14 15 16 17
@endcode

The binary file ('*.dat') contains: 

1. NODE COORDINATE DATA (double):

PX, PY, PZ records: preceded by a single unsigned long indicating the size of
these records which (individually) contain (with or without line breaks):

px: -> x-coordinates of the nodes  
py: -> y-coordinates of the nodes
pz: -> z-coordinates of the nodes

(all entries in these records have the format double and
the node-IDs are implicit from 0 to nodes-1):

Such records could be written as shown in the C++ code example
below:

@code
double*        ptr; // data pointer
...
unsigned long  n0(0), n1(1);

if ( (records=px.size()) > 0 && (ptr=const_cast<double*>(px.Data())) != NULL ) 
  {
     fwrite( (void*) &records, sizeof(unsigned long), 1, fp );
     fwrite( (void*) ptr, sizeof(double), records, fp );
  }
else fwrite( (void*) &n0, sizeof(unsigned long), 1, fp );
@endcode

2. NODE FLAGS (int)

PBFLAGS: Same record length as the record set above but in int32_t format.

- if a node lies on a model boundary, a negative integer value
  is assigned to identify that boundary uniquely in terms of the 
  named surface it belongs to. If the node is not located on a 
  model boundary, its int value is set to zero. If lines or curves were 
  specified on the model boundaries, edge nodes along these lines are 
  flagged by unique negative integers by analogy to the identifiers for
  the edges in the ANSYS topology.
  
  A boundary and edge numbering scheme for box-shaped models in CSP has
  the following values (adhering to a righthand-rule coordinate system
  where x points to the right, y points upward and z points to the front:

@code
#define BACK_BOTTOM       -16 // BACK and BOTTOM
#define BACK_RIGHT        -17 // BACK and RIGHT
#define BACK_TOP          -18 // BACK and TOP
#define BACK_LEFT         -19 // BACK and LEFT
#define BOTTOM_RIGHT      -20 // BOTTOM and RIGHT
#define TOP_RIGHT         -21 // TOP and RIGHT
#define TOP_LEFT          -22 // TOP and LEFT
#define BOTTOM_LEFT       -23 // BOTTOM and LEFT
#define FRONT_BOTTOM      -24 // FRONT and BOTTOM
#define FRONT_RIGHT       -25 // FRONT and RIGHT
#define FRONT_TOP         -26 // FRONT and TOP
#define FRONT_LEFT        -27 // FRONT and LEFT
@endcode
   
    
3. BOUNDARY CONDITIONS APPLIED TO NODES (double)

PBVALS: Analogous to the record sets above but in double format:

- Corresponding to the non-zero flags from above, where a node is 
  located at a model boundary, a boundary value as previously assigned 
  to the ANSYS topological model can be stored in this data record. 
  If no value was assigned, this record will just hold zeroes.


4. TYPE OF FINITE ELEMENTS (enum -> unsigned int)

PELMT (0...e-1): Record is preceded by an unsigned long indicating 
record size (=number of finite elements in the mesh). 'pelmt'
consists of a single record of (all as unsigned longs):

- element-type identifiers (unsigned int) for each 
  finite element in the mesh. How they correspond to element
  type strings is specified further below. 
  
  Dieser Eintrag vermeidet Doppeldeutigkeiten, die dadurch entstehen
  koennten, dass es verschiedene Elementtypen mit der gleichen Anzahl
  von Knotenpunkten gibt.   


5. MESH CONNECTIVITY (unsigned long) 

PLIST: Record preceded by an unsigned long indicating record size,
a single record follows containing (all as unsigned longs):

- node ids of each element in
  counter-clockwise order (according to node numbering on reference elements). 
  The enlisted node numbers range from 0...nodes-1 as above.

The elements are numbered implicitly and continuously by their position 
in the plist (there must be no jumps in the element ids).

    
PFVERTS: Record preceded by unsigned long indicating record size, then a
single record (all long, where negative numbers denote model boundaries):
    
- neighbour elements
  of each element in an order defined for each existing element 
  type (see further below, for tetrahedra and triangles, neighbors are
  those elements touching the element's faces opposite of its corner nodes). 
  Neighbor elements are denoted 0...element-1. Where there are no neighbour 
  elements adjacent to the element's faces because the element lies on a model 
  boundary, a negative long is used to identify this boundary surface.  
    
    
6. MATERIAL IDENTIFIER FOR EACH ELEMENT = ROCK TYPE
    
PMTRL: preceded by number of elements, associates each element with the 
material flag from the '*.asc' file such that properties can be assigned.  

Comments: leading hash key (# everything thereafter is ignored) 
 
@section ANSYS_Interface_h_examples Application Examples
 
Human readable geometry descrition file (*.asc): 

@code
icem_example1
'icem1.asc' generated by SKM on 8/6/2001
7 # Anzahl Families
# Objektname   Elementtyp   Materialkennzahl   Anzahl-Elemente
soil			     TRI_3					1					6
rock			     TRI_3					2					1
air				     TRI_3					3					5
left_boundary	 BAR_2					1					2
right_boundary BAR_2					3					2
top_boundary	 BAR_2					3					2
bottom_boundary	BAR_2					1					2
# now the elements which make up each object are listed in sequence
soil 6
2 4 7 8 9 10
rock 1
5
air 5
0 1 3 6 11
left_boundary 2
12 13
right_boundary 2
18 19
top_boundary 2
14 15
bottom_boundary 2
16 17
@endcode

Mesh connectivity file (*.dat) in text ASCII version: 

@code
11 # px, py, pz
0. 5. 10. 0. 5. 10. 2.5 7.5 0. 5. 10.
10. 10. 10. 6. 7. 5. 4. 4. 0. 0. 0.
0. 0. 0. 0. 0. 0. 0. 0. 0. 0. 0.
# pbflags
-13 -5 -14 -2 0 -3 0 0 -8 -4 -10
# pbvals
0. 5. 10. 0. 0. 10. 0. 0. 0. 5. 10.
20 # pelements
3 3 3 3 3 3 3 3 3 3 3 3 2 2 2 2 2 2 2 2
42 # plist
0 4 1  1 4 2  0 3 4  3 6 4  4 6 7  4 7 5  3 8 6
6 8 9  6 9 7  7 9 10  7 10 5  0 3  3 8  0 1  1 2
8 9  9 10  2 5  5 10
42 # pfverts
1 -5 2  3 -5 0  4 0 -2  5 2 7  9 6 4  11 3 5  -3 1 6
8 4 -2  -4 9 7  10 5 8  11 9 -4  -3 6 10
-2 2  -2 7  0 -5  1 -5  -4 8  -4 10  3 -3  11 -3
20 # pmaterial
3 3 1 3 1 2 3 1 1 1 1 3 1 1 3 3 1 1 3 3
@endcode

*/
class ANSYS_Interface {
  public:
    explicit ANSYS_Interface( bool create_isoparametric_element_mesh=true );
    
    /// Reading function

    template<uint32_t dim>
    void Read_ANSYS_Mesh( const std::string& mesh_file_set,
                          VSet<dim>&,
                          ModelTopology&,
                          bool binary_input_file,
                          bool reassign_boundary_flags=true ); ///< needed when users do not properly assign them in ANSYS

  protected:
    /// ascii format
    template<uint32_t dim>
    void ReadMeshASCII( const std::string& meshfile,
                        VSet<dim>&,
                        ModelTopology&,
                        bool reassign_boundary_flags=true );

    /// binary format
    /// use the binary interfaces for efficient reading of large files
    template<uint32_t dim>
    void ReadMeshBinary( const std::string& meshfile,
                         VSet<dim>&,
                         ModelTopology&,
                         bool reassign_boundary_flags );

  private:
    /// reading comments
    bool IsCommentLine( char* str ) const;
    bool SkipPotentialComment( std::ifstream& ) const;
    void AdvancePastCommentLine( std::ifstream& ) const;

    /// ASCII file ( regions and corresponding element id's )
    bool ReadTitleASCII( std::ifstream& ifs, std::string& title );
    bool ReadRegionsAndElementTypesASCII( std::ifstream& ifs );

    /// ASCI data file
    template<uint32_t dim>
    bool ReadNodeCoordinatesASCII( std::ifstream& ifs, VSet<dim>& );
    template<uint32_t dim>
    bool ReadBoundaryFlagsAndConditionsASCII( std::ifstream& ifs, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPelementASCII( std::ifstream&, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPlistASCII( std::ifstream&, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPfvertsASCII( std::ifstream&, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPmaterialASCII( std::ifstream&, VSet<dim>& );

    /// Binary data file
    template<uint32_t dim>
    bool ReadNodeCoordinatesBinary( FILE*, VSet<dim>& );
    template<uint32_t dim>
    bool ReadBoundaryFlagsAndConditionsBinary( FILE*, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPelementBinary( FILE*, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPlistBinary( FILE*, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPfvertsBinary( FILE*, VSet<dim>& );
    template<uint32_t dim>
    bool ReadPmaterialBinary( FILE*, VSet<dim>& );

    void Clear();

    bool  isoparametric_;

    // storage for geometric objects and their element types
    //  objectname  elmttype  identifier (volumes, surfaces, curves in file)
    std::string                                       file_header_;
    std::string                                       dat_file_;   ///< the binary mesh file being read, named in error messages
    std::string                                       boundary_tag_;
    typedef ANSYS_ElementSpecifications               elmt_specs;       ///< not local variable but shorthand
    typedef CSMP_ElementSpecifications                csmp_elmt_specs;
    //          region name   type of elements
    std::multimap<std::string,std::string>            object_specs_;
    //          region name   element ids
    std::multimap<std::string,std::vector<size_t> >   object_elements_;
};




/// ANSYS - to - CSMP FE's
template<uint32_t dim>
void convert_ANSYS_To_CSMP_FiniteElementTypes( VSet<dim>&,bool);
void convert_ANSYS_To_CSMP_FiniteElementTypes( std::multimap<std::string,std::string>&,bool,uint32_t);




class ANSYS_ModelSettings {
  public:
      ANSYS_ModelSettings( const std::string& mesh_file_prefix );
      ~ANSYS_ModelSettings();

      ANSYS_ModelSettings( const ANSYS_ModelSettings& );
      ANSYS_ModelSettings& operator=( const ANSYS_ModelSettings& );

      void MeshSetup( const std::string& regions_file_prefix,
                      bool irregular_mesh    = true,    /* true = non-box shaped model, false = box shaped model */
                      bool binary_file       = true,    /* true = binary, false = ascii */
                      bool create_boundaries = true );  /* true = create boundaries around model, false = do not create boundaries */

      void MeshSetup( const std::set<std::string>& regions,
                      bool irregular_mesh    = true,    /* true = non-box shaped model, false = box shaped model */
                      bool binary_file       = true,    /* true = binary, false = ascii */
                      bool create_boundaries = true );  /* true = create boundaries around model, false = do not create boundaries */

  public:
      std::string mesh_file_prefix_;    // name of model or main mesh file
      std::set<std::string> regions_;   // name of regions to be used
      bool irregular_mesh_;     /* true = non-box shaped model, false = box shaped model */
      bool binary_file_;        /* true = binary, false = ascii */
      bool create_boundaries_;  /* true = create boundaries around model, false = do not create boundaries */
};

} // end namespace csmp

#endif
