// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_BOUNDARY_INTERFACE_H
#define CSMP_BOUNDARY_INTERFACE_H

#include "CSMP_definitions.h"
#include "Box.h"

namespace csmp {

class ModelTopology;
template<uint32_t> class Face;
template<uint32_t> class Element;
template<uint32_t> class Boundary;
template<uint32_t> class Region;
template<uint32_t> class VSet;
template<uint32_t> class FaceConstructionData;

/**

@brief Policy of Model class for the management of internal and external
boundaries which are of a lower spatial dimensional than the model and consist of Face objects.

The BoundaryInterface manages the boundaries of the model, including 
their construction and removal.

@section BoundaryInterface_h_implementation Implementation

By contrast with the RegionInterface whose interfaces for Region creation
rely on the existance of a master region that contains all elements of the model, no such 
region exists for the boundaries, but boundaries are typically constructed from lower-dimensional
regions tagged via the name string 'BOUNDARY' as future boundaries in the geomodelling process.

@note the BoundaryInterface is not responsible for the management of Face objects.
These are handled by the MeshManager. 
The only thing that the BoundaryInterface does is to allow the creation / modification of Boundaries
and to give access to them. 

@author S.K. Matthai
@author P. Lang
@date 2010, 2017

*/
template<uint32_t dim, template<uint32_t> class BOUNDARY_COMPLEX>
class BoundaryInterface {
  public:
    BoundaryInterface() {}   
    BoundaryInterface( const BoundaryInterface& ) = delete;
    ~BoundaryInterface() {}
    
    friend class Boundary_Test;
    friend class BoundaryInterface_Test; ///< to gain access to protected member functions for testing

    csmp::Boundary<dim>&        Boundary( const std::string& bName );
    const csmp::Boundary<dim>&  Boundary( const std::string& bName ) const;
    bool                        ContainsBoundary( const std::string& bName ) const;
      
    typedef typename std::map<std::string,csmp::Boundary<dim> >::iterator  boundaryIterator;
    typedef typename std::map<std::string,csmp::Boundary<dim> >::const_iterator  boundaryConstIterator;

    boundaryIterator       BoundariesBegin();
    boundaryIterator       BoundariesEnd();
    boundaryConstIterator  BoundariesBegin() const;
    boundaryConstIterator  BoundariesEnd() const;
    boundaryIterator       Boundary( const csmp::Boundary<dim>& );
    size_t                 Boundaries() const;

    /// creates a name for a new boundary that shall be created between two touching unique (non-overlapping) regions
    std::string CreateBoundaryName( const std::string& inside_region, const std::string& outside_region );

    /// searches for a boundary that intersects the supplied higher-dimensional region(s); returns null string ('\0') if not found
    std::string  FindBoundaryByName( const std::set<std::string>& intersected_regions ) const;

    /// searches for the boundaries whose name contains the supplied strings (region names etc.)
    size_t  FindBoundaryByNames( const std::set<std::string>& intersected_regions,
                                 std::set<std::string>& region_patches_found ) const;

    /// checks whether name contains the strings BOUNDARY or any of the predefined boundary names
    bool IsBoundaryName( const std::string& regionName ) const;
    
    /// if boundary exists and there is no boundary with 'new name', converts boundary name from old to new name
    bool RenameBoundary( const std::string& old_name, const std::string& new_name );
    
    /// checks whether the model contains the BOX_BOUNDARY=equivalent boundaries TOP, BOTTOM etc.
    bool BoxShaped() const;


    // ---------------------------------------------------------------------------------------------------------------------
    // Boundary creation, modification & removal in collaboration with MeshManager that creates and removes the needed Faces
    // ---------------------------------------------------------------------------------------------------------------------
    
    /// uses the Face ids stored in the model topology object to form boundaries using Face objects which already exist; returns number of boundaries formed
    size_t FormBoundariesFrom( const ModelTopology& );
    
    /// converts lower-dimensional Region into uniquely named Boundary patches, assigning more specific names to these; the input Region and its elements are removed
    std::pair<std::set<std::string>,bool>  CreateInternalBoundaryFrom( const char* dimension_minus1_region );
 
     /// converts lower-dimensional Region on the outside of the model into a Boundary; returns whether this conversion was successful as well as the boundary name
    std::pair<std::string,bool>  CreateExternalBoundaryFrom( const char* dimension_minus1_region, bool check_topo_attributes_of_nodes );

    /// creates INTERNAL boundary, ignoring already existing boundaries or split-boundaries as well as lower-dimensional regions, region will be on inside
    bool CreateBoundaryAround( const char* region );

    /// insert lower-dimensional Region between two equidimensional unique regions, and then converts it into Boundary; returns boundary name
    std::pair<std::string,bool>  CreateBoundaryBetween( const char* region1, const char* region2 );
        
    /// creates EDGE#  Boundary line objects for box-shaped model by intersecting side boundaries objects
    bool EstablishEdgeBoundariesOfBoxShapedModel();

    /// creates csmp::Boundary objects replacing lower-dimensional BOX_BOUNDARY named regions with boundaries with the same names
    bool EstablishBoxBoundaries();
  
    /// inserts  box boundary or irregular csmp::Boundary objects for all eligible regions in the model; returns the names of the created boudaries
    std::set<std::string>  EstablishBoundariesFromRegions();

    /// tries to create Box Boundary objects surrounding 'Model' into TOP, BOTTOM, IRREGULAR if possible; updates BOX_BOUNDARY flags
    bool EstablishBoxBoundariesFromOrientation();
    
    /// creates 3D BOX boundaries using the node flags to identify sides, edges, and corners; use for simple models where corresponding lines or surfaces are missing
    void EstablishBoxBoundariesFromNodeFlags( bool recreate_box_boundary_flags_before );

    /// Removes boundary with  deletion of its faces in the MeshManager
    /// recomputes the BOX_BOUNDARY flags of all nodes from the Boundary and SplitBoundary objects and the hull of the mesh; returns how many flags changed
    size_t RecreateBoundaryFlagsOfNodes( bool keep_more_specific_flags = false );

    /// as RecreateBoundaryFlagsOfNodes(), but only for the supplied nodes; flags that are more specific than the new ones can be kept; returns how many flags changed
    size_t UpdateBoundaryFlagsOfNodes( const std::vector<Node<dim>*>& nodes, bool keep_more_specific_flags );

    void RemoveBoundary( const char* boundary, bool erase_faces );
    
    /// Remove boundary, also deleting associated face objects if so requested
    void RemoveBoundary( csmp::Boundary<dim>&, bool erase_faces );


    // -----------------------------------------------
    //  input/output
    // -----------------------------------------------
    
    /// prints boundary names and other stats to screen; returns number of boundaries
    long BoundariesOut() const;

    /// method used in the storage of a model to binary file
    bool OutputBoundariesToBinary( const char* file_name ) const;
  
    /// reads boundaries stored in CSMP native binary file written by OutputBoundariesToBinary; if set non-empty will only read subset of variables
    void InputBoundariesFromBinary( const char* file_name, const std::set<std::string>& subset_variables );


 protected:
 
    /// combines strings (including 'BOUNDARY') into a unique name of the boundary
    std::string CreateBoundaryNameFrom( const FaceConstructionData<dim>&,
                                        const std::vector<std::string>& region_names ) const;

    /// creates boundary from already interconnected faces that also know their parent elements
    bool AddBoundary( const char* name,
                      typename std::vector<Face<dim>*>::iterator facesBegin,
                      typename std::vector<Face<dim>*>::iterator facesEnd,
                      BOX_BOUNDARY );

 protected:
   std::map<std::string,csmp::Boundary<dim> >  boundaryMap_; ///< storage of the boundaries
  
  friend class Box_Test;
  friend class BoundaryInterFace_Test;
};

} // csmp


#endif
