// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "SplitBoundaryInterface_Test.h"
#include "Region.h"
#include "Boundary.h"
#include "SplitBoundary.h"
#include "VTU_Interface.h"
#include "ANSYS_Model2D.h"
#include "ANSYS_Model3D.h"
#include "EclipseModel.h"
#include "VTK_Interface.h"
#include "compareFloats.h"
#include "SteadyStateDiffusor.h"
#include "NodeManifold.h"
#include "Index.h"

#include <memory>
#include <set>

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Solver.h"
#include "SAMG_Settings.h"
#else
#include "LinearSolver.h"
#endif

#if defined(CSMP_WITH_PETSC_SOLVER)
#include <petsc.h>
#endif

using namespace std;

namespace csmp {

/*
    E.P Rigorously checks whether nodes, elements and interfaces have been correctly split and updated on inside and outside of the splitboundary.
*/
void SplitBoundaryInterface_Test::Test_CreateSplitBoundaryFromLowerDimRegion()
 {
    Test_NodeCorrespondance_2D("InternalBoundary_test");

    // SKM 3D model (normal fault in layered rock sequence
    Test_ConversionOfNormalFault("fault_boundary_test");

// TODO: cannot yet disambiguate pre-existing split boundaries
//    Test_ConversionOfNormalFaultInSplitModel("fault_boundary_test");

    // Eddy's test models TODO: discuss whether assumptions these models rest on still hold?
//    Test_NodeAndElementsCorrespondance_3D("InternalBoundary3D_test");
//    Test_NodeAndElementsCorrespondance_3D_X_Intersection("InternalBoundary3D_Intersect_Test");
//    Test_NodeAndElementsCorrespondance_3D_X_Intersection_Reverse("InternalBoundary3D_Intersect_Test");
 }




/**
 * A Semi Rigorous test: Test that nodes match on either side of splitboundary (Basic test, more rigorous to follow).
 *
 * 0) Tests nodes are matching when using Interface::MatchingN(i,side)
 * 1) Test Unit Normal
**/
bool SplitBoundaryInterface_Test::Test_NodeCorrespondance_2D( const char* mesh_file )
 {
  const uint32_t DIM{2U};
  int32_t material_id = 1;
  //model construction
  const char* variables_file("SplitBoundary_Test-variables.txt");
  const char* regions_file("InternalBoundary_Test");

// TODO: replace these ANSYS models with CSMP native models that we construct once and then hand over to the tests
  ANSYS_Model2D model1(mesh_file, regions_file, variables_file, true, true);

  ///Testing Differnt model creations
  //Region -> SplitBoundary
  const bool retain_elmts_as_intervening_elmts{ false };
  string sb_name1  = *((model1.CreateSplitBoundaryFrom( "FRACTURE", retain_elmts_as_intervening_elmts ) ).first.begin()) ;

  ///Inserting lower dimensional region in each
  model1.InsertLowerDimensionalRegionsIntoSplitBoundaries( material_id );

  //Getting splitboundaries
  SplitBoundary<DIM>& sb1 = model1.SplitBoundary( sb_name1 );

  vector<SplitBoundary<DIM>> sb_vec{sb1};
  for ( auto& sb : sb_vec){
    for (auto& ifp : sb.CellVector() ){
      uint32_t n_nodes = ifp->FE()->Nodes();

      vector<uint32_t> nids_in = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID() );
      vector<uint32_t> nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID() );

      for ( uint32_t n{0U}; n<n_nodes;++n){
        //Nodes should match that of face
        _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));
        //_test( ifp->N(n,OUTSIDE) == ifp->OuterParent()->N(nids_out[n])) ; The nodes of face of OUTSIDE Volumetric Element are not collocated with the Outside of Interface node_connector.

        //Testing matching assignment
        //inside remains unchanged
        _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );

        //Outside coordinates must match with Inside and middle
        _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );
        _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,MIDDLE)->Coordinate() );
      }
    }

  }

  sb1.PullApartSplitBoundary(0.1);

  //Uncomment to visualise
  /*
  list<string> outputProps;
  outputProps.push_back( "nodal id" );
  model1.InputPropertyValue("nodal id", ScalarVariable(PLAIN,1.0));
  VTU_Interface<DIM> vtu1( model1 );
  vtu1.OmitZeroInFileName(true);
  vtu1.OutputDataToVTU( "../Output/InternalBoundary_TestA", outputProps, "Model", static_cast<int>(0) );
  */

  return true;
}






/**
 * A VERY RIGOROUS TEST: Test that splitboundary is properly created from Lowerdim Region. Intersections are not handled.
 *
 * 0) Tests nodes are matching when using Interface::MatchingN(i,side)
 * 1) Test Unit normals
 * 2) Test Inside nodes of Interface match exactly with the face of the Inner Parent nodes (and not slightly rotated, which is not good enough).
 * 3) Tests all OUTSIDE elements parents have the CORRECT new nodes on OUTSIDE, including elements that do not share a face with the interface
 *
*/
bool SplitBoundaryInterface_Test::Test_NodeAndElementsCorrespondance_3D( const char* mesh_file)
{
  const uint32_t DIM{3U};       //we do not use template parameter - thats stupid in a test...
  int32_t material_id = 1;
  //model construction
  const char* variables_file("SplitBoundary_Test-variables.txt");
  const char* regions_file("InternalBoundary3D_Test");

  bool reduce_to_regions = true;

  ANSYS_Model3D model1(mesh_file, regions_file, variables_file, reduce_to_regions);

  //Getting volumetric regions for later use
  Region<DIM>& BottomUnit1 = model1.Region("BOTTOMUNIT");
  Region<DIM>& TopUnit1 = model1.Region("TOPUNIT");
  int32_t region_ID_bottom = BottomUnit1.DomainIndex();
  int32_t region_ID_top    = TopUnit1.DomainIndex();

  //Getting perimeter nodes of region, before splitboundary is created and information is lost
  set<Node<DIM>*> perim_nodes1, perim_nodes2;
  Region<DIM>& frac_region1 = model1.Region( "FRACTURE" );
  for ( auto nit = frac_region1.PerimeterNodesBegin(); nit !=frac_region1.NodesEnd(); nit++)
    perim_nodes1.insert(*nit);
  
  _test( perim_nodes1.size() == frac_region1.PerimeterNodes() );


  ///Testing splitboundary creation

  //Region -> SplitBoundary
  const bool retain_elmts_as_intervening_elmts{ false };
  string sb_name1  = *((model1.CreateSplitBoundaryFrom( "FRACTURE", retain_elmts_as_intervening_elmts ) ).first.begin()) ;
  //Getting splitboundary
  SplitBoundary<DIM>& sb1 = model1.SplitBoundary( sb_name1 );

  // local version (tested before)
  auto t0 = chrono::high_resolution_clock::now();
  model1.Mesh().UpdateConnectivity( sb1.CellsBegin(), sb1.CellsEnd() );
  auto t1 = chrono::high_resolution_clock::now();
  cout <<"\n\n"<<"Test_NodeAndElementsCorrespondance_3D: Completed LOCAL mesh connectivity update in ";
  cout << chrono::duration_cast<chrono::milliseconds>(t1-t0).count();
  cout <<" milliseconds."<< endl;

  // global version
  auto t2 = chrono::high_resolution_clock::now();
  model1.Mesh().UpdateConnectivity();
  auto t3 = chrono::high_resolution_clock::now();
  cout <<"\n\n"<<"Test_NodeAndElementsCorrespondance_3D: Completed GLOBAL mesh connectivity update in ";
  cout << chrono::duration_cast<chrono::milliseconds>(t3-t2).count();
  cout <<" milliseconds."<< endl;

  ///Inserting lower dimensional region in each
  model1.InsertLowerDimensionalRegionsIntoSplitBoundaries( material_id );



  vector<SplitBoundary<DIM>> sb_vec{sb1};
  for ( auto& sb : sb_vec){
    for (auto& ifp : sb.CellVector() ){

      //Check unit normals are 0 1 0 on INSIDE and MIDDLE and the opposite on OUTSIDE
      Point<DIM> nrml_in  = ifp->UnitNormal(INSIDE);
      Point<DIM> nrml_out = ifp->UnitNormal(OUTSIDE);
      Point<DIM> nrml_mid = ifp->UnitNormal(MIDDLE);
      //Inside opposite to outside
      _equal( nrml_in[0] ,  nrml_out[0] , numeric_limits<double>::epsilon()  );
      _equal( nrml_in[1] , -nrml_out[1] , numeric_limits<double>::epsilon()  );
      _equal( nrml_in[2] ,  nrml_out[2] , numeric_limits<double>::epsilon()  );
      //inside is 0 1 0
      _equal( nrml_in[1] , 1.0 , 0.0001  );
      _test(  fabs(nrml_in[0]) < 0.0001 );
      _test(  fabs(nrml_in[2]) < 0.0001 );
      //middle is 0 1 0
      _equal( fabs(nrml_mid[1]) , 1.0 , 0.0001  );
      _test(  fabs(nrml_mid[0]) < 0.0001 );
      _test(  fabs(nrml_mid[2]) < 0.0001 );

      //Retrieve the nodes of face that match with INSIDE OUTSIDE
      vector<uint32_t> nids_in  = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID()),
                            nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID());

      set<Node<DIM>*> outside_nds_interface;
      set<Node<DIM>*> outside_nds_face;
      uint32_t n_nodes = ifp->FE()->Nodes();
      for ( uint32_t n{0U}; n<n_nodes;++n ){
        //Nodes should match that of INSIDE face
        _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));

        //Nodes should contain same nodes of OUTSIDE face, but may be rotated, so may not match
        outside_nds_interface.insert( ifp->N(n,OUTSIDE));
        outside_nds_face.insert( ifp->OuterParent()->N(nids_out[n]));

        //Testing matching assignment
        //inside remains unchanged
        _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );
        //Outside coordinates must match with Inside and middle
        _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );
        _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,MIDDLE)->Coordinate() );

        //Testing nodes are duplicated in interior and the same on perimeter
        //if node is not on perimeter
        if ( perim_nodes1.find( ifp->N(n,INSIDE) ) == perim_nodes1.end() ){
          //test node is duplicated
          _test( ifp->MatchingN(n,INSIDE) != ifp->MatchingN(n,OUTSIDE) );

          //Inside Node is in bottom half
          _test( BottomUnit1.Contains( ifp->N(n,INSIDE) ) );
          //matching Outside Node is in top half
          _test( TopUnit1.Contains( ifp->MatchingN(n,OUTSIDE) ) );
          //matching outside node not in bottom half
          _test( !BottomUnit1.Contains( ifp->MatchingN(n,OUTSIDE) ) );
          
          // SKM extra consistency checks
          _test( ifp->InnerParent()->Region_ID() == region_ID_bottom );
          _test( ifp->OuterParent()->Region_ID() == region_ID_top );
          // is the normal of the interface pointing outward from the inside region?
          // (this is checked by the sign of the dotproduct of the normal and a vector from the
          // interface barycentre to that of the Outside element)
          Point<DIM> vec = ifp->OuterParent()->BaryCenter() - ifp->BaryCenter();
          double dotproduct = dotProduct( nrml_in, vec );
          _test( dotproduct > 0. );

          // Testing node-parent elements on inside to confirm that they are indeed inside the BottomUnit region
          for (uint32_t p{0U} ; p < ifp->N(n,INSIDE)->Parents() ; ++p)
            if ( ifp->N(n,INSIDE)->IsManifold() )
              {
                _test( BottomUnit1.Contains( ifp->N(n,INSIDE)->Parent(p) )); //bottom unit has parent of inside node
                _test( !TopUnit1.Contains( ifp->N(n,INSIDE)->Parent(p)));    //top unit doenst have parent of inside node
              }
          for (uint32_t p{0U} ; p < ifp->MatchingN(n,OUTSIDE)->Parents() ; ++p)
            if ( ifp->N(n,OUTSIDE)->IsManifold() )
              {
                _test( !BottomUnit1.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) )); //bottom unit must not contain parent of outside node
                _test( TopUnit1.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p))); //top unit must contain parent of matching outside node
              }
        }  else _test( ifp->MatchingN(n,INSIDE) == ifp->MatchingN(n,OUTSIDE) ) ; //test nodes match if on perimeter

      }

      //outside nodes must match in content but may be rotated, so we test just the content
      _test(outside_nds_interface == outside_nds_face);

    }
  }

  //For visualisation purposes
  double gap = 1.0;
  sb1.PullApartSplitBoundary(gap);

  //uncomment to visualise
  /*
  list<string> outputProps;
  outputProps.push_back( "nodal id" );
  model1.InputPropertyValue("nodal id", ScalarVariable(PLAIN,1.0));
  VTU_Interface<DIM> vtu1( model1 );
  vtu1.OmitZeroInFileName(true);
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_TestA", outputProps, "Model", static_cast<int>(0) );
  */

  return true;

} // end Test_NodeAndElementsCorrespondance_3D




/*
     Turns fault plane of lower-dim elements into SplitBoundaries representing the juxtaposition relationships between fault segments
     SKM test with normal fault model
*/
void SplitBoundaryInterface_Test::Test_ConversionOfNormalFault( const string& model_name )
 {
  const uint32_t DIM{3U};       //we do not use template parameter - thats stupid in a test...
  int32_t material_id = 1;
  //model construction
  const char* variables_file("SplitBoundary_Test-variables.txt");
  const char* regions_file(model_name.c_str());

  bool reduce_to_regions = true;

  ANSYS_Model3D model( model_name.c_str(), regions_file, variables_file, reduce_to_regions);

  //Getting perimeter nodes of region, before splitboundary is created and information is lost
  set<Node<DIM>*> perim_nodes1, perim_nodes2;
  Region<DIM>& frac_region1 = model.Region( "NORMAL_FAULT" );
  for ( auto nit = frac_region1.PerimeterNodesBegin(); nit !=frac_region1.NodesEnd(); nit++)
    perim_nodes1.insert(*nit);
  
  // checking node count
  _test( perim_nodes1.size() == frac_region1.PerimeterNodes() );


  // ==================================================================
  //    1. Testing splitboundary creation
  // ==================================================================
  const bool retain_elmts_as_intervening_elmts{ false };
  const auto split_boundaries  = model.CreateSplitBoundaryFrom( "NORMAL_FAULT", retain_elmts_as_intervening_elmts );
  // was the creation successful
  _test( split_boundaries.second == true );
  VTU_Interface<DIM> vtu( model );
  vtu.OmitZeroInFileName(true);
  // labelling the nodes of the volumetric regions so that the sides of each SB can be checked
  model.InputPropertyValue("nodal id", ScalarVariable(PLAIN,0.0));
  const csmp::Index nkey = model.Database().StorageKey("nodal id");
  ScalarVariable number(ANY,1.);
  for ( auto rit=model.UniqueRegionsBegin(); rit!=model.UniqueRegionsEnd(); ++rit ) {
        for ( auto& nit : (*rit).second.NodeVector() ) nit->Store( nkey, number );
        number += 1.;
      }
  // solve a pressure equation to see whether the SplitBoundary is isolating its sides (without coupling term)
  model.InputPropertyValue( "element vector",   makeVector(ANY,ANY,ANY,1.0e-12,1e-13,1.0e-12) );
  model.InputPropertyValue( "element variable", makeScalar(ANY,0.0) );
  model.InputPropertyValue( "nodal variable", makeScalar(ANY,0.0) );
  model.Boundary("BACK").InputPropertyValue( "nodal variable", makeScalar(DIRICH,2e7) );
  model.Boundary("FRONT").InputPropertyValue( "nodal variable", makeScalar(DIRICH,1e7) );
  
  if ( verbose_ ) {
       printRangeOfVariable( model, "element vector", true );
       printRangeOfVariable( model, "element variable", true );
       printRangeOfVariable( model, "nodal variable", true );
    }

  //                                                diffusivity      diffusing variable  source
  SteadyStateDiffusor<DIM> static_pressure( model, "element vector", "nodal variable", "element variable" );
  static_pressure.ComputeSteadyState( model.Region("Model"), false );
  printRangeOfVariable( model, "nodal variable", true );
  
  // merging all splitboundaries into fault
  size_t n_interfaces{0};
  set<string> input_split_boundaries;
  for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
       input_split_boundaries.insert( (*split).first );
       n_interfaces           += (*split).second.Cells();
    }
  _test( input_split_boundaries.size() == split_boundaries.first.size() );
  _test( n_interfaces == model.Mesh().Interfaces() );
  model.CreateNonUniqueSplitBoundaryGroup( input_split_boundaries, "SPLIT_FAULT" );
  
  if ( verbose_ ) {
       // moving the inside nodes towards front (which should expand the fault thickness)
       list<string> outputProps{ "nodal id", "nodal variable" };
       // entire model
       vtu.OutputDataToVTU( model_name, outputProps, "Model", static_cast<int>(0) );
       // Getting splitboundaries
       // pair<set<string>,bool>
       for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
            SplitBoundary<3> sb_patch = model.SplitBoundary( (*split).first );
            vtu.OutputDataToVTU( model_name, outputProps, sb_patch, static_cast<int>(0) );
         }
    }

  // local mesh connectivity update version of biggest SplitBoundary patch
  _test( split_boundaries.first.size()+1 == model.SplitBoundaries() );
  map<size_t,string> sbpatches;
  for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
       _test( (*split).first == (*split).second.Name() );
       sbpatches.insert( make_pair( (*split).second.Cells(), (*split).first ) );
    }
  SplitBoundary<3>& biggest_patch = model.SplitBoundary( (*sbpatches.rbegin()).second );
  
  auto t0 = chrono::high_resolution_clock::now();
  model.Mesh().UpdateConnectivity( biggest_patch.CellsBegin(), biggest_patch.CellsEnd() );
  auto t1 = chrono::high_resolution_clock::now();
  cout <<"\n\n"<<"Test_NodeAndElementsCorrespondance_3D: Completed LOCAL mesh connectivity update in ";
  cout << chrono::duration_cast<chrono::milliseconds>(t1-t0).count();
  cout <<" milliseconds."<< endl;

  // global version
  auto t2 = chrono::high_resolution_clock::now();
  model.Mesh().UpdateConnectivity();
  auto t3 = chrono::high_resolution_clock::now();
  cout <<"\n\n"<<"Test_NodeAndElementsCorrespondance_3D: Completed GLOBAL mesh connectivity update in ";
  cout << chrono::duration_cast<chrono::milliseconds>(t3-t2).count();
  cout <<" milliseconds."<< endl;


  // ==================================================================
  //   2. Back inserting lower-dimensional region in each patch
  // ==================================================================
  model.RemoveSplitBoundary( "SPLIT_FAULT", false /* erase_interfaces */ ); // removing overlapping composite SplitBounday
  model.InsertLowerDimensionalRegionsIntoSplitBoundaries( material_id );

  // checking the remaining split boundaries
  set<int32_t> vol_region_domain_IDs{ model.Region("LAYER_BOTTOM").DomainIndex(),
                                      model.Region("LAYER_RESERVOIR").DomainIndex(),
                                      model.Region("LAYER_TOP").DomainIndex() };
  const double relaxation_factor{10.};
  for ( auto sb=model.SplitBoundariesBegin(); sb!=model.SplitBoundariesEnd(); ++sb ) {
        if ( verbose_ ) cout <<"\n\t"<< (*sb).first <<": consistency checks..."<< endl;
        for ( auto& ifp : (*sb).second.CellVector() )
          {
              //Check unit normals are 0 1 0 on INSIDE and MIDDLE and the opposite on OUTSIDE
              Point<DIM> nrml_in  = ifp->UnitNormal(INSIDE);
              Point<DIM> nrml_out = ifp->UnitNormal(OUTSIDE);
              Point<DIM> nrml_mid = ifp->UnitNormal(MIDDLE);
              //Inside opposite to outside
              _equal( nrml_in[0] , -nrml_out[0] , numeric_limits<double>::epsilon() * relaxation_factor );
              _equal( nrml_in[1] , -nrml_out[1] , numeric_limits<double>::epsilon() * relaxation_factor );
              _equal( nrml_in[2] , -nrml_out[2] , numeric_limits<double>::epsilon() * relaxation_factor );
              // Middle vs Inside (should be same)
              _equal( nrml_in[0] , nrml_mid[0] , numeric_limits<double>::epsilon() * relaxation_factor );
              _equal( nrml_in[1] , nrml_mid[1] , numeric_limits<double>::epsilon() * relaxation_factor );
              _equal( nrml_in[2] , nrml_mid[2] , numeric_limits<double>::epsilon() * relaxation_factor );

              //Retrieve the nodes of face that match with INSIDE OUTSIDE
              vector<uint32_t> nids_in  = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID()),
                               nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID());

              set<Node<DIM>*> outside_nds_interface;
              set<Node<DIM>*> outside_nds_face;
              const uint32_t n_nodes = ifp->FE()->Nodes();
              
              //Nodes should match that of INSIDE face
              for ( uint32_t n{0U}; n<n_nodes;++n )
                {
                  _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));

                  //Nodes should contain same nodes of OUTSIDE face, but may be rotated, so may not match
                  outside_nds_interface.insert( ifp->N(n,OUTSIDE));
                  outside_nds_face.insert( ifp->OuterParent()->N(nids_out[n]));

                  //Testing matching assignment
                  //inside remains unchanged
                  _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );
                  //Outside coordinates must match with Inside and middle
                  _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );
                  _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,MIDDLE)->Coordinate() );

                  //Testing nodes are duplicated in interior and the same on perimeter
                  //if node is not on perimeter
                  if ( perim_nodes1.find( ifp->N(n,INSIDE) ) == perim_nodes1.end() )
                    //test node is duplicated
                    _test( ifp->MatchingN(n,INSIDE) != ifp->MatchingN(n,OUTSIDE) );
               }
              // Region IDs on the inside and outside
              // do the region IDs of the connected parent elements match ModelSubdomain IDs?
              _test( vol_region_domain_IDs.find( ifp->InnerParent()->Region_ID() ) != vol_region_domain_IDs.end() );
              _test( vol_region_domain_IDs.find( ifp->OuterParent()->Region_ID() ) != vol_region_domain_IDs.end() );
           }
    }

  // ========================================================================
  //    3. Testing whether a computation can be done on interconnected inserted lower-dim region
  // ========================================================================
  // TODO: write computation with Dirichlet conditions on perimeter nodes and source term to inflate regions


} // end Test_ConversionOfNormalFault





/*
    Similar to previous test but now the sedimentary layers are separated from one another by SplitBoundary objects
    before the normal fault is introduced.
    
    This tests the creation of an SB across previous SBs.
*/
void SplitBoundaryInterface_Test::Test_ConversionOfNormalFaultInSplitModel( const string& model_name )
 {
  const uint32_t DIM{3U};       //we do not use template parameter - thats stupid in a test...
  int32_t material_id = 1;
  //model construction
  const char* variables_file("SplitBoundary_Test-variables.txt");
  const char* regions_file(model_name.c_str());

  bool reduce_to_regions = true;

  ANSYS_Model3D model( model_name.c_str(), regions_file, variables_file, reduce_to_regions);

  //Getting perimeter nodes of region, before splitboundary is created and information is lost
  set<Node<DIM>*> perim_nodes1, perim_nodes2;
  Region<DIM>& frac_region1 = model.Region( "NORMAL_FAULT" );
  for ( auto nit = frac_region1.PerimeterNodesBegin(); nit !=frac_region1.NodesEnd(); nit++)
    perim_nodes1.insert(*nit);
  
  // checking node count
  _test( perim_nodes1.size() == frac_region1.PerimeterNodes() );


  // ==================================================================
  //    0. Testing splitboundary creation
  // ==================================================================
  // CREATE OTHER SPLIT BOUNDARIES AFTER CONVERTING THE COMPLEX FAULT!
  // (here this also fails about the layer juxtaposition relationships across the fault)
  //  model.CreateSplitBoundaryBetween( "LAYER_BOTTOM", "LAYER_RESERVOIR");
  //  model.CreateSplitBoundaryBetween( "LAYER_RESERVOIR", "LAYER_TOP");


  // ==================================================================
  //    1. Testing splitboundary creation from fault
  // ==================================================================
  const bool retain_elmts_as_intervening_elmts{ false };
  const auto split_boundaries  = model.CreateSplitBoundaryFrom( "NORMAL_FAULT", retain_elmts_as_intervening_elmts );
  // was the creation successful
  _test( split_boundaries.second == true );
  // labelling the nodes of the volumetric regions so that the sides of each SB can be checked
  model.InputPropertyValue("nodal id", ScalarVariable(PLAIN,0.0));
  const csmp::Index nkey = model.Database().StorageKey("nodal id");
  ScalarVariable number(ANY,1.);
  for ( auto rit=model.UniqueRegionsBegin(); rit!=model.UniqueRegionsEnd(); ++rit ) {
        for ( auto& nit : (*rit).second.NodeVector() ) nit->Store( nkey, number );
        number += 1.;
      }
  // solve a pressure equation to see whether the SplitBoundary is isolating its sides (without coupling term)
  model.InputPropertyValue( "element vector",   makeVector(ANY,ANY,ANY,1.0e-12,1e-13,1.0e-12) );
  model.InputPropertyValue( "element variable", makeScalar(ANY,0.0) );
  model.Boundary("BACK").InputPropertyValue( "nodal variable", makeScalar(DIRICH,2e7) );
  model.Boundary("FRONT").InputPropertyValue( "nodal variable", makeScalar(DIRICH,1e7) );
  //                                                diffusivity      diffusing variable  source
  SteadyStateDiffusor<DIM> static_pressure( model, "element vector", "nodal variable", "element variable" );
  static_pressure.ComputeSteadyState( model.Region("Model"), false );
  printRangeOfVariable( model, "nodal variable", true );
  
  // merging all splitboundaries into fault
  size_t n_interfaces{0};
  set<string> input_split_boundaries;
  for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
       input_split_boundaries.insert( (*split).first );
       n_interfaces           += (*split).second.Cells();
    }
  _test( input_split_boundaries.size() == split_boundaries.first.size() );
  _test( n_interfaces == model.Mesh().Interfaces() );
  model.CreateNonUniqueSplitBoundaryGroup( input_split_boundaries, "SPLIT_FAULT" );
  
  VTU_Interface<DIM> vtu( model );
  vtu.OmitZeroInFileName(true);
  if ( verbose_ ) {
       // moving the inside nodes towards front (which should expand the fault thickness)
       list<string> outputProps{ "nodal id", "nodal variable" };
       // entire model
       vtu.OutputDataToVTU( model_name, outputProps, "Model", static_cast<int>(1) );
       // Getting splitboundaries
       // pair<set<string>,bool>
       for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
            SplitBoundary<3> sb_patch = model.SplitBoundary( (*split).first );
            vtu.OutputDataToVTU( model_name, outputProps, sb_patch, static_cast<int>(1) );
         }
    }

  // local mesh connectivity update version of biggest SplitBoundary patch
  _test( split_boundaries.first.size()+1 == model.SplitBoundaries() );
  map<size_t,string> sbpatches;
  for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
       _test( (*split).first == (*split).second.Name() );
       sbpatches.insert( make_pair( (*split).second.Cells(), (*split).first ) );
    }
  SplitBoundary<3>& biggest_patch = model.SplitBoundary( (*sbpatches.rbegin()).second );
  
  auto t0 = chrono::high_resolution_clock::now();
  model.Mesh().UpdateConnectivity( biggest_patch.CellsBegin(), biggest_patch.CellsEnd() );
  auto t1 = chrono::high_resolution_clock::now();
  cout <<"\n\n"<<"Test_NodeAndElementsCorrespondance_3D: Completed LOCAL mesh connectivity update in ";
  cout << chrono::duration_cast<chrono::milliseconds>(t1-t0).count();
  cout <<" milliseconds."<< endl;

  // global version
  auto t2 = chrono::high_resolution_clock::now();
  model.Mesh().UpdateConnectivity();
  auto t3 = chrono::high_resolution_clock::now();
  cout <<"\n\n"<<"Test_NodeAndElementsCorrespondance_3D: Completed GLOBAL mesh connectivity update in ";
  cout << chrono::duration_cast<chrono::milliseconds>(t3-t2).count();
  cout <<" milliseconds."<< endl;
 
  model.ResolveInconsistentNodeManifolds( model.Region("Model") );
  
  model.CreateSplitBoundaryBetween( "LAYER_BOTTOM", "LAYER_RESERVOIR");
  model.CreateSplitBoundaryBetween( "LAYER_RESERVOIR", "LAYER_TOP");

  if ( verbose_ ) {
       // moving the inside nodes towards front (which should expand the fault thickness)
       list<string> outputProps{ "nodal id", "nodal variable" };
       // entire model
       vtu.OutputDataToVTU( model_name, outputProps, "Model", static_cast<int>(2) );
       // Getting splitboundaries
       // pair<set<string>,bool>
       for ( auto split=model.SplitBoundariesBegin(); split!=model.SplitBoundariesEnd(); ++split ) {
            SplitBoundary<3> sb_patch = model.SplitBoundary( (*split).first );
            vtu.OutputDataToVTU( model_name, outputProps, sb_patch, static_cast<int>(2) );
         }
    }

   
} // end Test_ConversionOfNormalFaultInSplitModel






/**
 * A VERY RIGOROUS TEST: Test that splitboundary is properly created from Lowerdim Region WITH an X Intersection being handled and incrementally split.
 *
 *  This test requires the split boundaries to be partly seperating four Regions (bottom left, bottom right, Top left, Top right) for it to work
 *
 * 0) Tests nodes are matching when using Interface::MatchingN(i,side)
 * 1) Test Unit normals
 * 2) Test Inside nodes of Interface match exactly with the face of the Inner Parent nodes (and not slightly rotated, which is not good enough).
 * 3) Tests all OUTSIDE elements parents have the CORRECT new nodes on OUTSIDE, including elements that do not share a face with the interface
 *
*/
bool SplitBoundaryInterface_Test::Test_NodeAndElementsCorrespondance_3D_X_Intersection( const char* mesh_file){

  const uint32_t DIM{3U};
  //model construction
  const char* variables_file("SplitBoundary_Test-variables.txt");
  const char* regions_file("InternalBoundary3D_Intersect_Test");

  bool reduce_to_regions = true;

  ANSYS_Model3D model1(mesh_file, regions_file, variables_file, reduce_to_regions);

  //Getting volumetric regions for later use
  Region<DIM>& left_back_bottom     = model1.Region("LEFT_BACK_BOTTOM");
  Region<DIM>& left_back_top        = model1.Region("LEFT_BACK_TOP");
  Region<DIM>& right_front_bottom   = model1.Region("RIGHT_FRONT_BOTTOM");
  Region<DIM>& right_front_top      = model1.Region("RIGHT_FRONT_TOP");

  //Getting perimeter nodes of region, before splitboundary is created and information is lost
  set<Node<DIM>*> perim_nodes_planar, perim_nodes_diagonal;
  Region<DIM>& frac_region_planar = model1.Region( "FRACTURE_PLANAR" );
  for ( auto nit = frac_region_planar.PerimeterNodesBegin(); nit !=frac_region_planar.NodesEnd(); nit++){
    perim_nodes_planar.insert(*nit);
  }
  _test( perim_nodes_planar.size() == frac_region_planar.PerimeterNodes() );

  Region<DIM>& frac_region_diagonal = model1.Region( "FRACTURE_DIAGONAL" );
  for ( auto nit = frac_region_diagonal.PerimeterNodesBegin(); nit !=frac_region_diagonal.NodesEnd(); nit++){
    perim_nodes_diagonal.insert(*nit);
  }
  _test( perim_nodes_diagonal.size() == frac_region_diagonal.PerimeterNodes() );


  Node<DIM>* perimeter_node = nullptr;
  for ( const auto& n : perim_nodes_planar ){
    if ( approximatelyEqual(n->Coordinate()[0] , 2.5, 0.01) &&
         approximatelyEqual(n->Coordinate()[1] , 5.0, 0.01) &&
         approximatelyEqual(n->Coordinate()[2] , 7.5, 0.01)  ){
      perimeter_node = n;                          //this node is on the perimeter of fracture planar, but split by fracture diagonal
    }
  }
  assert(perimeter_node!=nullptr);

  ///Testing splitboundary creation

  //Region -> SplitBoundary
  const bool retain_elmts_as_intervening_elmts{ false };
  set<string> sb_names    = (model1.CreateSplitBoundaryFrom( "FRACTURE_PLANAR", retain_elmts_as_intervening_elmts ) ).first ;
  set<string> sb_names_2  = (model1.CreateSplitBoundaryFrom( "FRACTURE_DIAGONAL", retain_elmts_as_intervening_elmts ) ).first ;

  //Need to find node on perimeter that was split by diagonal fracture
  Node<DIM>* second_split_perimeter_node = nullptr;
  assert(perimeter_node->Manifold()->Branches()==2);
  second_split_perimeter_node =
      ( perimeter_node->Manifold()->N(0) == perimeter_node )
      ? perimeter_node->Manifold()->N(1)
      : perimeter_node->Manifold()->N(0);

  string sb1 = model1.MergeSplitBoundaries( "FRACTURE_PLANAR",   sb_names );
  string sb2 = model1.MergeSplitBoundaries( "FRACTURE_DIAGONAL", sb_names_2);

  //For Planar SplitBoundary
  for (auto ifp : model1.SplitBoundary(sb1).CellVector() ){

    //Check unit normals are 0 1 0 on INSIDE and MIDDLE and the opposite on OUTSIDE
    Point<DIM> nrml_in  = ifp->UnitNormal(INSIDE);
    Point<DIM> nrml_out = ifp->UnitNormal(OUTSIDE);
    //Point<dim> nrml_mid = ifp->UnitNormal(MIDDLE);
    //Inside opposite to outside
    _equal( nrml_in[0] ,  nrml_out[0] , numeric_limits<double>::epsilon()  );
    _equal( nrml_in[1] , -nrml_out[1] , numeric_limits<double>::epsilon()  );
    _equal( nrml_in[2] ,  nrml_out[2] , numeric_limits<double>::epsilon()  );
    //inside is 0 1 0
    _equal( nrml_in[1] , 1.0 , 0.0001  );
    _test(  fabs(nrml_in[0]) < 0.0001 );
    _test(  fabs(nrml_in[2]) < 0.0001 );

    //Retrieve the nodes of face that match with INSIDE OUTSIDE
    vector<uint32_t> nids_in  = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID()),
                     nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID());


    set<Node<DIM>*> outside_nds_interface;
    set<Node<DIM>*> outside_nds_face;
    uint32_t n_nodes = ifp->FE()->Nodes();
    for ( uint32_t n{0U}; n<n_nodes;++n){
      //Nodes should match that of INSIDE face
      _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));

      //Nodes should contain same nodes of OUTSIDE face, but may be rotated, so may not match
      outside_nds_interface.insert( ifp->N(n,OUTSIDE));
      outside_nds_face.insert( ifp->OuterParent()->N(nids_out[n]));

      //Testing matching assignment
      //inside remains unchanged
      _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );
      //Outside coordinates must match with Inside and middle
      _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );

      //Testing nodes are duplicated in interior and the same on perimeter
      //if node is not on perimeter
      if ( perim_nodes_planar.find( ifp->N(n,INSIDE) ) == perim_nodes_planar.end() && ifp->N(n,INSIDE) != second_split_perimeter_node  ){
        //test node is duplicated
        _test( ifp->MatchingN(n,INSIDE) != ifp->MatchingN(n,OUTSIDE) );

        //Inside Node is in bottom half
        _test( left_back_bottom.Contains( ifp->N(n,INSIDE) ) || right_front_bottom.Contains( ifp->N(n,INSIDE)) );
        //matching Outside Node is in top half
        _test( left_back_top.Contains( ifp->MatchingN(n,OUTSIDE) ) || right_front_top.Contains(ifp->MatchingN(n,OUTSIDE)) );
        //matching outside node not in bottom half
        _test( !left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE) ) && !right_front_bottom.Contains(ifp->MatchingN(n,OUTSIDE)) );

        //Testing inside parents assignmnet by checking they are part of BottomUnit region
        for (uint32_t p{0U} ; p < ifp->N(n,INSIDE)->Parents() ; ++p){
          if ( ifp->N(n,INSIDE)->Parent(p)->IsEquidimensional()){
            _test( left_back_bottom.Contains( ifp->N(n,INSIDE)->Parent(p)) || right_front_bottom.Contains( ifp->N(n,INSIDE)->Parent(p) )); //bottom unit has parent of inside node
            _test( !left_back_top.Contains( ifp->N(n,INSIDE)->Parent(p)) && !right_front_top.Contains( ifp->N(n,INSIDE)->Parent(p)) );    //top unit doenst have parent of inside node
          }
        }
        for (uint32_t p{0U} ; p < ifp->MatchingN(n,OUTSIDE)->Parents() ; ++p){
          if ( ifp->MatchingN(n,OUTSIDE)->Parent(p)->IsEquidimensional()){
            _test( !left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) ) && !right_front_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) )); //bottom unit Does Not have parent of matching outside node
            _test( left_back_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)) || right_front_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)));    //top unit does have parent of matching outside node
          }
        }

      }  else _test( ifp->MatchingN(n,INSIDE) == ifp->MatchingN(n,OUTSIDE) ) ; //test nodes match if on perimeter


    }

    //outside nodes must match in content but may be rotated, so we test just the content
    _test(outside_nds_interface == outside_nds_face);
  }


  //For Diagonal SplitBoundary
  for (auto ifp : model1.SplitBoundary(sb2).CellVector() ){

    //Check unit normals are 0 1 0 on INSIDE and MIDDLE and the opposite on OUTSIDE
    Point<DIM> nrml_in  = ifp->UnitNormal(INSIDE);
    Point<DIM> nrml_out = ifp->UnitNormal(OUTSIDE);
    //Point<dim> nrml_mid = ifp->UnitNormal(MIDDLE);
    //Inside opposite to outside
    _equal( nrml_in[0] , -nrml_out[0] , 10.0*numeric_limits<double>::epsilon()  );
    _test(  fabs(nrml_in[1]) < 0.001 );     //normal should be along x-z plane
    _test(  fabs(nrml_out[1]) < 0.001 );    //normal should be along x-z plane
    _equal( nrml_in[2] , -nrml_out[2] , 10.0*numeric_limits<double>::epsilon()  );
    //inside is -0.707 0 -0.707
    _equal( nrml_in[0] , -1.0/sqrt(2) , 0.001  );
    _equal( nrml_in[2] , -1.0/sqrt(2) , 0.001  );
    _test(  fabs(nrml_in[1]) < 0.001 );

    //Retrieve the nodes of face that match with INSIDE OUTSIDE
    vector<uint32_t> nids_in  = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID()),
                          nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID());


    set<Node<DIM>*> outside_nds_interface;
    set<Node<DIM>*> outside_nds_face;
    uint32_t n_nodes = ifp->FE()->Nodes();
    for ( uint32_t n{0U}; n<n_nodes;++n){
      //Nodes should match that of INSIDE face
      _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));

      //Nodes should contain same nodes of OUTSIDE face, but may be rotated, so may not match
      outside_nds_interface.insert( ifp->N(n,OUTSIDE));
      outside_nds_face.insert( ifp->OuterParent()->N(nids_out[n]));

      //Testing matching assignment
      //inside remains unchanged
      _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );
      //Outside coordinates must match with Inside and middle
      _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );

      //Testing nodes are duplicated in interior and the same on perimeter
      //if node is not on perimeter
      if ( perim_nodes_diagonal.find( ifp->N(n,INSIDE) ) == perim_nodes_diagonal.end()  ){
        //test node is duplicated
        _test( ifp->MatchingN(n,INSIDE) != ifp->MatchingN(n,OUTSIDE) );

        //Inside Node is in bottom half
        _test( right_front_bottom.Contains( ifp->N(n,INSIDE) ) || right_front_top.Contains( ifp->N(n,INSIDE)) );
        //matching Outside Node is in top half
        _test( left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE) ) || left_back_top.Contains(ifp->MatchingN(n,OUTSIDE)) );
        //matching outside node not in inside diagonal
        _test( !right_front_bottom.Contains( ifp->MatchingN(n,OUTSIDE) ) && !right_front_top.Contains(ifp->MatchingN(n,OUTSIDE)) );
        //inside node not in outside diagonal
        _test( !left_back_bottom.Contains( ifp->MatchingN(n,INSIDE) ) && !left_back_top.Contains(ifp->MatchingN(n,INSIDE)) );

        //Testing inside parents assignmnet by checking they are part of BottomUnit region
        for (uint32_t p{0U} ; p < ifp->N(n,INSIDE)->Parents() ; ++p){
          if ( ifp->N(n,INSIDE)->Parent(p)->IsEquidimensional()){
            _test( right_front_bottom.Contains( ifp->N(n,INSIDE)->Parent(p)) || right_front_top.Contains( ifp->N(n,INSIDE)->Parent(p) )); //bottom unit has parent of inside node
            _test( !left_back_bottom.Contains( ifp->N(n,INSIDE)->Parent(p)) && !left_back_top.Contains( ifp->N(n,INSIDE)->Parent(p)) );    //top unit doenst have parent of inside node
          }
        }
        for (uint32_t p{0U} ; p < ifp->MatchingN(n,OUTSIDE)->Parents() ; ++p){
          if ( ifp->MatchingN(n,OUTSIDE)->Parent(p)->IsEquidimensional()){
            _test( !right_front_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) ) && !right_front_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) )); //bottom unit Does Not have parent of matching outside node
            _test( left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)) || left_back_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)));    //top unit does have parent of matching outside node
          }
        }

      }  else _test( ifp->MatchingN(n,INSIDE) == ifp->MatchingN(n,OUTSIDE) ) ; //test nodes match if on perimeter


    }

    //outside nodes must match in content but may be rotated, so we test just the content
    _test(outside_nds_interface == outside_nds_face);

  }


  //For visualisation purposes
  double gap = 0.5;
  model1.SplitBoundary(sb1).PullApartSplitBoundary(gap);
  model1.SplitBoundary(sb2).PullApartSplitBoundary(0.5);

  //uncommment to visualise
  /*
  list<string> outputProps;
  outputProps.push_back( "nodal id" );
  model1.InputPropertyValue("nodal id", ScalarVariable(PLAIN,1.0));
  VTU_Interface<DIM> vtu1( model1 );
  vtu1.OmitZeroInFileName(true);
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "LEFT_BACK_BOTTOM", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "LEFT_BACK_TOP", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "RIGHT_FRONT_BOTTOM", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "RIGHT_FRONT_TOP", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "Model", static_cast<int>(0) );
  */

  return true;

} // end Test_NodeAndElementCorrespondance_3D_X_Intersection






/**
 *
 * Duplicates previous test Test_NodeCorrespondance_Intersection_3D but with splitboundary creation in reverse order
 *
*/
bool SplitBoundaryInterface_Test::Test_NodeAndElementsCorrespondance_3D_X_Intersection_Reverse( const char* mesh_file){

  const uint32_t dim{3U};
  //model construction
  const char* variables_file("SplitBoundary_Test-variables.txt");
  const char* regions_file("InternalBoundary3D_Intersect_Test");

  bool reduce_to_regions = true;

  ANSYS_Model3D model1(mesh_file, regions_file, variables_file, reduce_to_regions);

  //Getting volumetric regions for later use
  Region<dim>& left_back_bottom     = model1.Region("LEFT_BACK_BOTTOM");
  Region<dim>& left_back_top        = model1.Region("LEFT_BACK_TOP");
  Region<dim>& right_front_bottom   = model1.Region("RIGHT_FRONT_BOTTOM");
  Region<dim>& right_front_top      = model1.Region("RIGHT_FRONT_TOP");

  //Getting perimeter nodes of region, before splitboundary is created and information is lost
  set<Node<dim>*> perim_nodes_planar, perim_nodes_diagonal;
  Region<dim>& frac_region_planar = model1.Region( "FRACTURE_PLANAR" );
  for ( auto nit = frac_region_planar.PerimeterNodesBegin(); nit !=frac_region_planar.NodesEnd(); nit++){
    perim_nodes_planar.insert(*nit);
  }
  _test( perim_nodes_planar.size() == frac_region_planar.PerimeterNodes() );

  Region<dim>& frac_region_diagonal = model1.Region( "FRACTURE_DIAGONAL" );
  for ( auto nit = frac_region_diagonal.PerimeterNodesBegin(); nit !=frac_region_diagonal.NodesEnd(); nit++){
    perim_nodes_diagonal.insert(*nit);
  }
  _test( perim_nodes_diagonal.size() == frac_region_diagonal.PerimeterNodes() );


  Node<dim>* split_perimeter_node = nullptr;
  for ( auto n : perim_nodes_planar ){
    if ( approximatelyEqual(n->Coordinate()[0] , 2.5, 0.01) &&
         approximatelyEqual(n->Coordinate()[1] , 5.0, 0.01) &&
         approximatelyEqual(n->Coordinate()[2] , 7.5, 0.01)  ){
      split_perimeter_node = n;                          //this node is on the perimeter of fracture planar, but split by fracture diagonal
    }
  }
  assert(split_perimeter_node!=nullptr);

  ///Testing splitboundary creation
  //Region -> SplitBoundary
  const bool retain_elmts_as_intervening_elmts{ false };
  set<string> sb_names_2  = (model1.CreateSplitBoundaryFrom( "FRACTURE_DIAGONAL", retain_elmts_as_intervening_elmts ) ).first ;
  set<string> sb_names    = (model1.CreateSplitBoundaryFrom( "FRACTURE_PLANAR", retain_elmts_as_intervening_elmts ) ).first ;

  //Need to find node on perimeter that was split by diagonal fracture
  Node<dim>* second_split_perimeter_node = nullptr;
  assert(split_perimeter_node->Manifold()->Branches()==2);

  // If N(0) of the manifold is the current node, take N(1), otherwise take N(0)
  second_split_perimeter_node =
      ( split_perimeter_node->Manifold()->N(0) == split_perimeter_node )
      ? split_perimeter_node->Manifold()->N(1)
      : split_perimeter_node->Manifold()->N(0);


  string sb1 = model1.MergeSplitBoundaries( "FRACTURE_PLANAR",   sb_names );
  string sb2 = model1.MergeSplitBoundaries( "FRACTURE_DIAGONAL", sb_names_2);

  //For Planar SplitBoundary
  for (auto ifp : model1.SplitBoundary(sb1).CellVector() ){

    //Check unit normals are 0 1 0 on INSIDE and MIDDLE and the opposite on OUTSIDE
    Point<dim> nrml_in  = ifp->UnitNormal(INSIDE);
    Point<dim> nrml_out = ifp->UnitNormal(OUTSIDE);
    //Point<dim> nrml_mid = ifp->UnitNormal(MIDDLE);
    //Inside opposite to outside
    _equal( nrml_in[0] ,  nrml_out[0] , numeric_limits<double>::epsilon()  );
    _equal( nrml_in[1] , -nrml_out[1] , numeric_limits<double>::epsilon()  );
    _equal( nrml_in[2] ,  nrml_out[2] , numeric_limits<double>::epsilon()  );
    //inside is 0 1 0
    _equal( nrml_in[1] , 1.0 , 0.0001  );
    _test(  fabs(nrml_in[0]) < 0.0001 );
    _test(  fabs(nrml_in[2]) < 0.0001 );

    //Retrieve the nodes of face that match with INSIDE OUTSIDE
    vector<uint32_t> nids_in  = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID()),
                          nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID());


    set<Node<dim>*> outside_nds_interface;
    set<Node<dim>*> outside_nds_face;
    uint32_t n_nodes = ifp->FE()->Nodes();
    for ( uint32_t n{0U}; n<n_nodes;++n){
      //Nodes should match that of INSIDE face
      _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));

      //Nodes should contain same nodes of OUTSIDE face, but may be rotated, so may not match
      outside_nds_interface.insert( ifp->N(n,OUTSIDE));
      outside_nds_face.insert( ifp->OuterParent()->N(nids_out[n]));

      //Testing matching assignment
      //inside remains unchanged
      _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );
      //Outside coordinates must match with Inside and middle
      _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );

      //Testing nodes are duplicated in interior and the same on perimeter
      //if node is not on perimeter
      if ( perim_nodes_planar.find( ifp->N(n,INSIDE) ) == perim_nodes_planar.end() && ifp->N(n,INSIDE) != second_split_perimeter_node  ){
        //test node is duplicated
        _test( ifp->MatchingN(n,INSIDE) != ifp->MatchingN(n,OUTSIDE) );

        //Inside Node is in bottom half
        _test( left_back_bottom.Contains( ifp->N(n,INSIDE) ) || right_front_bottom.Contains( ifp->N(n,INSIDE)) );
        //matching Outside Node is in top half
        _test( left_back_top.Contains( ifp->MatchingN(n,OUTSIDE) ) || right_front_top.Contains(ifp->MatchingN(n,OUTSIDE)) );
        //matching outside node not in bottom half
        _test( !left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE) ) && !right_front_bottom.Contains(ifp->MatchingN(n,OUTSIDE)) );

        //Testing inside parents assignmnet by checking they are part of BottomUnit region
        for (uint32_t p{0U} ; p < ifp->N(n,INSIDE)->Parents() ; ++p){
          if ( ifp->N(n,INSIDE)->Parent(p)->IsEquidimensional()){
            _test( left_back_bottom.Contains( ifp->N(n,INSIDE)->Parent(p)) || right_front_bottom.Contains( ifp->N(n,INSIDE)->Parent(p) )); //bottom unit has parent of inside node
            _test( !left_back_top.Contains( ifp->N(n,INSIDE)->Parent(p)) && !right_front_top.Contains( ifp->N(n,INSIDE)->Parent(p)) );    //top unit doenst have parent of inside node
          }
        }
        for (uint32_t p{0U} ; p < ifp->MatchingN(n,OUTSIDE)->Parents() ; ++p){
          if ( ifp->MatchingN(n,OUTSIDE)->Parent(p)->IsEquidimensional()){
            _test( !left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) ) && !right_front_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) )); //bottom unit Does Not have parent of matching outside node
            _test( left_back_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)) || right_front_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)));    //top unit does have parent of matching outside node
          }
        }

      }  else _test( ifp->MatchingN(n,INSIDE) == ifp->MatchingN(n,OUTSIDE) ) ; //test nodes match if on perimeter


    }

    //outside nodes must match in content but may be rotated, so we test just the content
    _test(outside_nds_interface == outside_nds_face);
  }


  //For Diagonal SplitBoundary
  for (auto ifp : model1.SplitBoundary(sb2).CellVector() ){

    //Check unit normals are 0 1 0 on INSIDE and MIDDLE and the opposite on OUTSIDE
    Point<dim> nrml_in  = ifp->UnitNormal(INSIDE);
    Point<dim> nrml_out = ifp->UnitNormal(OUTSIDE);
    //Point<dim> nrml_mid = ifp->UnitNormal(MIDDLE);
    //Inside opposite to outside
    _equal( nrml_in[0] , -nrml_out[0] , 10.0*numeric_limits<double>::epsilon()  );
    _test(  fabs(nrml_in[1]) < 0.001 );     //normal should be along x-z plane
    _test(  fabs(nrml_out[1]) < 0.001 );    //normal should be along x-z plane
    _equal( nrml_in[2] , -nrml_out[2] , 10.0*numeric_limits<double>::epsilon()  );
    //inside is -0.707 0 -0.707
    _equal( nrml_in[0] , -1.0/sqrt(2) , 0.001  );
    _equal( nrml_in[2] , -1.0/sqrt(2) , 0.001  );
    _test(  fabs(nrml_in[1]) < 0.001 );

    //Retrieve the nodes of face that match with INSIDE OUTSIDE
    vector<uint32_t> nids_in  = ifp->InnerParent()->FE()->NodesOfFace( ifp->InnerParentFaceID()),
                          nids_out = ifp->OuterParent()->FE()->NodesOfFace( ifp->OuterParentFaceID());


    set<Node<dim>*> outside_nds_interface;
    set<Node<dim>*> outside_nds_face;
    uint32_t n_nodes = ifp->FE()->Nodes();
    for ( uint32_t n{0U}; n<n_nodes;++n){
      //Nodes should match that of INSIDE face
      _test( ifp->N(n,INSIDE)  == ifp->InnerParent()->N(nids_in[n] ));

      //Nodes should contain same nodes of OUTSIDE face, but may be rotated, so may not match
      outside_nds_interface.insert( ifp->N(n,OUTSIDE));
      outside_nds_face.insert( ifp->OuterParent()->N(nids_out[n]));

      //Testing matching assignment
      //inside remains unchanged
      _test( ifp->MatchingN(n,INSIDE) == ifp->N(n,INSIDE) );
      //Outside coordinates must match with Inside and middle
      _test( ifp->MatchingN(n,INSIDE)->Coordinate() == ifp->MatchingN(n,OUTSIDE)->Coordinate() );

      //Testing nodes are duplicated in interior and the same on perimeter
      //if node is not on perimeter
      if ( perim_nodes_diagonal.find( ifp->N(n,INSIDE) ) == perim_nodes_diagonal.end()  ){
        //test node is duplicated
        _test( ifp->MatchingN(n,INSIDE) != ifp->MatchingN(n,OUTSIDE) );

        //Inside Node is in bottom half
        _test( right_front_bottom.Contains( ifp->N(n,INSIDE) ) || right_front_top.Contains( ifp->N(n,INSIDE)) );
        //matching Outside Node is in top half
        _test( left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE) ) || left_back_top.Contains(ifp->MatchingN(n,OUTSIDE)) );
        //matching outside node not in inside diagonal
        _test( !right_front_bottom.Contains( ifp->MatchingN(n,OUTSIDE) ) && !right_front_top.Contains(ifp->MatchingN(n,OUTSIDE)) );
        //inside node not in outside diagonal
        _test( !left_back_bottom.Contains( ifp->MatchingN(n,INSIDE) ) && !left_back_top.Contains(ifp->MatchingN(n,INSIDE)) );

        //Testing inside parents assignmnet by checking they are part of BottomUnit region
        for (uint32_t p{0U} ; p < ifp->N(n,INSIDE)->Parents() ; ++p){
          if ( ifp->N(n,INSIDE)->Parent(p)->IsEquidimensional()){
            _test( right_front_bottom.Contains( ifp->N(n,INSIDE)->Parent(p)) || right_front_top.Contains( ifp->N(n,INSIDE)->Parent(p) )); //bottom unit has parent of inside node
            _test( !left_back_bottom.Contains( ifp->N(n,INSIDE)->Parent(p)) && !left_back_top.Contains( ifp->N(n,INSIDE)->Parent(p)) );    //top unit doenst have parent of inside node
          }
        }
        for (uint32_t p{0U} ; p < ifp->MatchingN(n,OUTSIDE)->Parents() ; ++p){
          if ( ifp->MatchingN(n,OUTSIDE)->Parent(p)->IsEquidimensional()){
            _test( !right_front_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) ) && !right_front_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p) )); //bottom unit Does Not have parent of matching outside node
            _test( left_back_bottom.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)) || left_back_top.Contains( ifp->MatchingN(n,OUTSIDE)->Parent(p)));    //top unit does have parent of matching outside node
          }
        }

      }  else _test( ifp->MatchingN(n,INSIDE) == ifp->MatchingN(n,OUTSIDE) ) ; //test nodes match if on perimeter


    }

    //outside nodes must match in content but may be rotated, so we test just the content
    _test(outside_nds_interface == outside_nds_face);

  }


  //For visualisation purposes
  double gap = 0.5;
  model1.SplitBoundary(sb1).PullApartSplitBoundary(gap);
  model1.SplitBoundary(sb2).PullApartSplitBoundary(0.5);

  // Uncomment to visualise
  /*
  list<string> outputProps;
  outputProps.push_back( "nodal id" );
  model1.InputPropertyValue("nodal id", ScalarVariable(PLAIN,1.0));
  VTU_Interface<dim> vtu1( model1 );
  vtu1.OmitZeroInFileName(true);
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "LEFT_BACK_BOTTOM", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "LEFT_BACK_TOP", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "RIGHT_FRONT_BOTTOM", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "RIGHT_FRONT_TOP", static_cast<int>(0) );
  vtu1.OutputDataToVTU( "../Output/InternalBoundary3D_Intersect_TestA", outputProps, "Model", static_cast<int>(0) );
  */

  return true;

} // end NodeAndElementCorrespondance_3D in reverse order










template<uint32_t dim>
void SplitBoundaryInterface_Test::VisualiseSplitBoundaries( Model<dim>& model, const string& test_name )
{
  // visualization
  VTU_Interface<dim> vtu( model );
  vtu.OmitZeroInFileName( false );
  list<string> outputProps;
  outputProps.push_back( "nodal id" );
  outputProps.push_back( "nodal variable" );
  outputProps.push_back( "element variable" );

  // -----------------------------
  // SplitBoundary Normals
  // -----------------------------

  const ScalarVariable matrixValue( ANY, 0.0 );
  ScalarVariable       interfaceValue( ANY, 0.0 );
  ScalarVariable       interfaceValueWrite( ANY, 0.0 );
  ScalarVariable       interfaceValueRead( ANY, 0.0 );

  model.InputPropertyValue( "nodal id", matrixValue );
  model.InputPropertyValue( "nodal variable", matrixValue );
  model.InputPropertyValue( "element variable", matrixValue );

  Index node_idx( model.Database().StorageKey( "nodal id" ) );
  Index node_prop_idx( model.Database().StorageKey( "nodal variable" ) );
  Index element_prop_idx( model.Database().StorageKey( "element variable" ) );

  // loop over SplitBoundaries
  for ( auto spbit = model.SplitBoundariesBegin(); spbit != model.SplitBoundariesEnd(); ++spbit )
  {
    interfaceValue += 1.0;

    // loop over InterFaces
    for ( auto ifit = spbit->second.CellsBegin(); ifit != spbit->second.CellsEnd(); ++ifit )
    {
      (*ifit)->Parent( INSIDE )->Read( element_prop_idx, interfaceValueRead );
      interfaceValueWrite = +1;
      (*ifit)->Parent( INSIDE )->Store( element_prop_idx, interfaceValueWrite );
      (*ifit)->Parent( OUTSIDE )->Read( element_prop_idx, interfaceValueRead );
      interfaceValueWrite = -1;
      (*ifit)->Parent( OUTSIDE )->Store( element_prop_idx, interfaceValueWrite );

      for ( uint32_t i{0}; i<(*ifit)->FE()->Nodes(); ++i )
      {
        if ( (*ifit)->N( i, OUTSIDE )->Idx() != (*ifit)->N( i, INSIDE )->Idx() )
        {
          interfaceValueWrite = -1.0;
          (*ifit)->N( i, INSIDE )->Store( node_prop_idx, interfaceValueWrite );
          interfaceValueWrite = (*ifit)->N( i, INSIDE )->Idx();
          (*ifit)->N( i, INSIDE )->Store( node_idx, interfaceValueWrite );

          interfaceValueWrite = 1.0;
          (*ifit)->N( i, OUTSIDE )->Store( node_prop_idx, interfaceValueWrite );
          interfaceValueWrite = (*ifit)->N( i, OUTSIDE )->Idx();
          (*ifit)->N( i, OUTSIDE )->Store( node_idx, interfaceValueWrite );
        }
      }
    }
  }

  if ( verbose_ ) vtu.OutputDataToVTU( test_name.c_str(), outputProps, "Model", 0.0 );

  for ( auto it = model.UniqueRegionsBegin(); it != model.UniqueRegionsEnd(); it++ )
    vtu.OutputDataToVTU( (*it).first.c_str(), outputProps, (*it).first.c_str(), 0.0 );
  return;
}




static string getDimensionStandard(uint32_t dim) {
    return to_string(dim) + "D";
}

/// TESTS
/// SPLITBOUNDARY BETWEEN REGIONS - NOT FINISHED .. TODO
template<uint32_t dim>
void SplitBoundaryInterface_Test::Test_CreateSplitBoundaryBetween( const string& model_name )
{
  string dimension = getDimensionStandard(dim);
  if ( verbose_ ) cerr << "\nStart " << dimension << " SplitBoundary Test: SplitBoundary between Regions\n";

  string test_name( "SPLITBOUNDARY_TEST_BETWEEN_REGIONS_" );
  test_name += dimension;
  test_name += "_";
  test_name += model_name;

  // load Model
  const string variables_file( "SplitBoundary_Test-variables.txt" );

  Model<dim>* modelIN(nullptr);

  if constexpr ( dim == 2U )
    modelIN = dynamic_cast<Model<dim>*>(new ANSYS_Model2D( model_name.c_str(), model_name.c_str(), variables_file.c_str(), true ));
  else if constexpr ( dim == 3U )
    // SKM FIX: irregular = true
    modelIN = dynamic_cast<Model<dim>*>(new ANSYS_Model3D( model_name.c_str(), model_name.c_str(), variables_file.c_str(), true ));

  // validating the model
  if ( verbose_ ) cout << "\nSplitBoundary_Test<" << dim << ">::test_splitboundary_between_regions: model contains the regions:";
  for ( auto it = modelIN->RegionsBegin(); it != modelIN->RegionsEnd(); it++ )
    if ( verbose_ ) cout << "\n\tboundary: " << (*it).first;
  if ( verbose_ ) cout << endl;
  if ( verbose_ ) cout << "\nSplitBoundary_Test<" << dim << ">::test_splitboundary_between_regions: model contains the boundaries:";
  for ( auto it = modelIN->BoundariesBegin(); it != modelIN->BoundariesEnd(); it++ )
    if ( verbose_ ) cout << "\n\tboundary: " << (*it).first;
  if ( verbose_ ) cout << endl;

  // create SplitBoundaries
  vector<string> regions;
  regions.reserve( modelIN->UniqueRegions() );

  const pair<int32_t, int32_t>  model_dim = modelIN->Region( "Model" ).SpatialDimensions();
  for ( auto it = modelIN->UniqueRegionsBegin(); it != modelIN->UniqueRegionsEnd(); ++it ) {
    const pair<int32_t, int32_t>  sub_dim = (*it).second.SpatialDimensions();
    if ( sub_dim.second == model_dim.second ) // check whether the highest dimension of the region is equal to the highest dimension of the model
      regions.push_back( (*it).second.Name() );
  }

  // search the existing unique sub-regions
  set<pair<string, string>>	discovered;
  deque<string>	current_regions;
  vector<pair<string, string>>  region_final_pairs;
  for ( size_t i = 0U; i < regions.size(); i++ ) {
    string root = regions[i];
    // starting at the first region
    current_regions.push_back( root );
    while ( !current_regions.empty() ) {
      string current_region( *current_regions.begin() );
      set<string> neighbors;
      // for all neighbor sub-regions of the current region
      const csmp::Region<dim>&  gref1( modelIN->Region( current_region ) );
      for ( size_t j = 0; j < regions.size(); j++ ) {
        if ( current_region.compare( regions[j] ) == 0 ) continue;
        const csmp::Region<dim>&  gref2( modelIN->Region( regions[j] ) );
        const size_t  shared_nodes( sharedNodes( gref1, gref2 ) );
        if ( shared_nodes > 1 )
          neighbors.insert( regions[j] );
      }

      for ( auto neighbour_region : neighbors ) {
        // if this neighbor is new one        
        auto new_region = discovered.insert( make_pair( current_region, neighbour_region ) );
        if ( new_region.second ) {
          discovered.insert( make_pair( neighbour_region, current_region ) );
          current_regions.push_back( neighbour_region );
          region_final_pairs.push_back( make_pair( current_region, neighbour_region ) );
        }
      }
      // removing the sub-region from the discovered (but not yet explored) deque
      current_regions.pop_front();
    }
  }

  // CREATION OF SPLITBOUNDARY BETWEEN 2 REGIONS
  // -------------------------------------------
  // do this sequentially according to neighbours, otherwise boundaries are not assgiend properly
  for ( auto it : region_final_pairs ) // for each of the boundary patches discovered, a uniquely named SplitBoundary object is created
    modelIN->CreateSplitBoundaryBetween( it.first.c_str(), it.second.c_str() );
  
  // create lower-dimensional stand-alone meshes from SplitBoundary objects, and 
  // insert them into a new sub-region (simply named by 'SPLITBOUNDARY_SURFACE')
  const int32_t rocktype(8);
  const int32_t material_id_for_new_elements(rocktype);
  set<string> new_regions = modelIN->InsertLowerDimensionalRegionsIntoSplitBoundaries( material_id_for_new_elements );

  // read Model from Binary
  modelIN->OutputToBinaryFile( model_name.c_str() );

  //NEED TO IMPLEMENT TESTS

  // screen output
  modelIN->RegionsOut();
  modelIN->BoundariesOut();
  modelIN->SplitBoundariesOut();

  return;
}






namespace {

/// counts of the inconsistencies between the connectivity information stored in the nodes, the elements and the regions
struct ConnectivityDefects
 {
    size_t nodes_without_parents = 0;                 ///< nodes that are not connected to any element
    size_t parents_without_node = 0;                  ///< parent entries of nodes, where the element does not have the node (at the stored position)
    size_t element_nodes_without_parent = 0;          ///< nodes of elements that do not have the element as a parent
    size_t wrong_neighbor_vectors = 0;                ///< nodes whose neighbors are not those connected to them by the edges of their parent elements
    size_t manifold_nodes_without_parents = 0;        ///< as nodes_without_parents, for the nodes in the manifolds only
    size_t manifold_nodes_in_several_regions = 0;     ///< manifold nodes with (equidimensional) parent elements in more than one unique region
    size_t manifold_nodes_with_foreign_manifold = 0;  ///< nodes in a manifold that do not point back to it
    size_t regions_with_wrong_node_vector = 0;        ///< regions whose nodes are not exactly the nodes of their cells

    size_t Total() const noexcept
      { return nodes_without_parents + parents_without_node + element_nodes_without_parent + wrong_neighbor_vectors
               + manifold_nodes_without_parents + manifold_nodes_in_several_regions + manifold_nodes_with_foreign_manifold
               + regions_with_wrong_node_vector; }

    void Out( const string& label ) const
      {
         cout <<"\n"<< label <<": nodes without parents "<< nodes_without_parents
              <<", parent entries without the node "<< parents_without_node
              <<", element nodes without parent entry "<< element_nodes_without_parent
              <<", wrong neighbor vectors "<< wrong_neighbor_vectors
              <<", manifold nodes without parents "<< manifold_nodes_without_parents
              <<", manifold nodes with parents in several regions "<< manifold_nodes_in_several_regions
              <<", manifold nodes with another manifold "<< manifold_nodes_with_foreign_manifold
              <<", regions with wrong node vector "<< regions_with_wrong_node_vector << endl;
      }
 };


/// true if the nodes of the region are exactly the nodes of its cells
template<uint32_t dim>
bool nodeVectorMatchesCells( const Region<dim>& region )
 {
    set<const Node<dim>*> nodes_of_cells, nodes_of_region;
    for ( auto eit=region.CellsBegin(); eit!=region.CellsEnd(); ++eit )
      for ( uint32_t j{0U}; j<(*eit)->Nodes(); ++j )
        nodes_of_cells.insert( (*eit)->N(j) );
    for ( auto nit=region.NodesBegin(); nit!=region.NodesEnd(); ++nit )
      nodes_of_region.insert( *nit );
    return nodes_of_cells == nodes_of_region;
 }


/**
    Checks the mutual consistency of
      - the nodes of the elements and the parent elements of the nodes,
      - the neighbors of the nodes (must be the nodes connected to them by the edges of their equidimensional parent elements),
      - the nodes in the manifolds (they must have parent elements, which belong to a single unique region, and point back to the manifold),
      - the node vectors of the regions (unique regions, 'Model' and other non-unique regions).
*/
template<uint32_t dim>
ConnectivityDefects connectivityDefects( Model<dim>& model )
 {
    ConnectivityDefects defects;

    // elements -> nodes -> parents
    for ( auto eit=model.Mesh().ElementsBegin(); eit!=model.Mesh().ElementsEnd(); ++eit )
      for ( uint32_t j{0U}; j<(*eit).Nodes(); ++j )
        if ( !(*eit).N(j)->IsParent( &(*eit) ) )
          defects.element_nodes_without_parent++;

    // nodes -> parents -> nodes, and the neighbors
    for ( auto nit=model.Mesh().NodesBegin(); nit!=model.Mesh().NodesEnd(); ++nit ) {
         Node<dim>& node = *nit;
         if ( node.Parents() == 0U ) defects.nodes_without_parents++;

         set<Node<dim>*> expected_neighbors;
         for ( uint32_t i{0U}; i<node.Parents(); ++i ) {
              Element<dim>* const parent = node.Parent(i);
              if ( parent == nullptr || node.ParentNodeNumber(i) >= parent->Nodes() || parent->N( node.ParentNodeNumber(i) ) != &node ) {
                   defects.parents_without_node++;
                   continue;
                }
              if ( parent->IsEquidimensional() )
                for ( auto* neighbor : parent->CornerNodesConnectedTo( node.ParentNodeNumber(i) ) )
                  expected_neighbors.insert( neighbor );
           }
         set<Node<dim>*> neighbors;
         for ( uint32_t i{0U}; i<node.Neighbors(); ++i ) neighbors.insert( node.Neighbor(i) );
         if ( neighbors != expected_neighbors ) defects.wrong_neighbor_vectors++;
      }

    // manifolds
    if ( model.Mesh().NodeManifolds() > 0 )
      for ( auto mit=model.Mesh().NodeManifoldsBegin(); mit!=model.Mesh().NodeManifoldsEnd(); ++mit )
        for ( uint32_t b{0U}; b<(*mit).Branches(); ++b ) {
             Node<dim>* const node = (*mit).N(b);
             if ( node->Manifold() != &(*mit) ) defects.manifold_nodes_with_foreign_manifold++;
             if ( node->Parents() == 0U ) defects.manifold_nodes_without_parents++;
             set<int32_t> region_ids;
             for ( uint32_t i{0U}; i<node->Parents(); ++i )
               if ( node->Parent(i) && node->Parent(i)->IsEquidimensional() )
                 region_ids.insert( node->Parent(i)->Region_ID() );
             if ( region_ids.size() > 1 ) defects.manifold_nodes_in_several_regions++;
          }

    // regions
    for ( auto rit=model.UniqueRegionsBegin(); rit!=model.UniqueRegionsEnd(); ++rit )
      if ( !nodeVectorMatchesCells( (*rit).second ) ) defects.regions_with_wrong_node_vector++;
    for ( auto rit=model.RegionsBegin(); rit!=model.RegionsEnd(); ++rit )
      if ( !nodeVectorMatchesCells( (*rit).second ) ) defects.regions_with_wrong_node_vector++;

    return defects;
 }

} // anonymous namespace


/**
    Connectivity of the mesh after the unique regions of a model have been separated by split boundaries
    (SeparateUniqueRegionsBySplitBoundaries(), which calls CreateSplitBoundaryBetween() and
    MeshManager::CreateInterfacesBetweenNodeSharingElements()).

    Background: the duplicated nodes on the outside of a new split boundary were assigned to the outside elements, but
    these elements were not registered as their parents; the original nodes kept all but one of the outside elements as
    parents; and the region 'Model' did not get the new nodes. Code that asks a manifold node for its parent elements
    (e.g. NodeManifold::SortByVariableValue() with an element variable, DES2PhaseSlightlyCompressibleTransport) therefore
    read from an empty vector.

    Asserted, for each model:
      - the connectivity is consistent before the separation (precondition; see connectivityDefects()),
      - split boundaries and node manifolds are created, and the mesh has one new node per additional manifold branch,
      - the connectivity is consistent afterwards: all nodes have parent elements; the parents of a node contain it and
        the nodes of an element have it as a parent; the neighbors of the nodes are those on the same side of the split
        boundary; the parent elements of a manifold node belong to a single unique region; the node vectors of all
        regions, including 'Model', are the nodes of their cells,
      - the manifolds can be sorted by an element variable, which requires parent elements for all of their nodes.
*/
template<uint32_t dim>
void SplitBoundaryInterface_Test::Test_ConnectivityAfterSeparationOfUniqueRegions( const string& model_name )
{
  const string variables_file( "SplitBoundary_Test-variables.txt" );
  unique_ptr<Model<dim>> model;
  if constexpr ( dim == 2U )
    model.reset( new ANSYS_Model2D( model_name.c_str(), model_name.c_str(), variables_file.c_str(), true ) );
  else
    model.reset( new ANSYS_Model3D( model_name.c_str(), model_name.c_str(), variables_file.c_str(), true ) );

  const ConnectivityDefects before( connectivityDefects( *model ) );
  if ( verbose_ ) before.Out( "Test_ConnectivityAfterSeparationOfUniqueRegions '" + model_name + "' before" );
  _test( before.Total() == 0 );
  const size_t nodes_before{ model->Mesh().Nodes() };
  const size_t model_nodes_before{ model->Region("Model").Nodes() };
  _test( model_nodes_before == nodes_before );

  const size_t split_boundaries{ model->SeparateUniqueRegionsBySplitBoundaries() };
  _test( split_boundaries >= 1 );
  _test( model->Mesh().NodeManifolds() >= 1 );

  // one new node for each branch of a manifold beyond the first
  size_t additional_branches{0};
  for ( auto mit=model->Mesh().NodeManifoldsBegin(); mit!=model->Mesh().NodeManifoldsEnd(); ++mit ) {
       _test( (*mit).Branches() >= 2 );
       additional_branches += (*mit).Branches() - 1;
    }
  _test( model->Mesh().Nodes() == nodes_before + additional_branches );
  _test( model->Region("Model").Nodes() == model->Mesh().Nodes() );

  const ConnectivityDefects after( connectivityDefects( *model ) );
  if ( verbose_ ) after.Out( "Test_ConnectivityAfterSeparationOfUniqueRegions '" + model_name + "' after" );
  _test( after.nodes_without_parents == 0 );
  _test( after.parents_without_node == 0 );
  _test( after.element_nodes_without_parent == 0 );
  _test( after.wrong_neighbor_vectors == 0 );
  _test( after.manifold_nodes_without_parents == 0 );
  _test( after.manifold_nodes_in_several_regions == 0 );
  _test( after.manifold_nodes_with_foreign_manifold == 0 );
  _test( after.regions_with_wrong_node_vector == 0 );

  // nodes on opposite sides of a split boundary are not neighbors
  size_t neighbors_within_manifolds{0};
  for ( auto mit=model->Mesh().NodeManifoldsBegin(); mit!=model->Mesh().NodeManifoldsEnd(); ++mit )
    for ( uint32_t a{0U}; a<(*mit).Branches(); ++a )
      for ( uint32_t b{0U}; b<(*mit).Branches(); ++b )
        if ( a != b && (*mit).N(a)->IsNeighbor( (*mit).N(b) ) ) neighbors_within_manifolds++;
  _test( neighbors_within_manifolds == 0 );

  // sorting by an element variable averages over the parent elements of each manifold node
  const csmp::Index element_variable_key = model->Database().StorageKey("element variable");
  model->Region("Model").InputPropertyValue( "element variable", makeScalar(PLAIN,1.), COMPLETE );
  size_t unsorted_manifolds{0};
  for ( auto rit=model->UniqueRegionsBegin(); rit!=model->UniqueRegionsEnd(); ++rit )
    (*rit).second.InputPropertyValue( "element variable", makeScalar( PLAIN, 1. + (*rit).second.E(0)->Region_ID() ), COMPLETE );
  for ( auto mit=model->Mesh().NodeManifoldsBegin(); mit!=model->Mesh().NodeManifoldsEnd(); ++mit ) {
       (*mit).SortByVariableValue( element_variable_key );
       double previous{0.};
       for ( uint32_t b{0U}; b<(*mit).Branches(); ++b ) {
            const Node<dim>* const node = (*mit).N(b);
            if ( node->Parents() == 0U ) { unsorted_manifolds++; break; }
            double value{0.};
            for ( uint32_t i{0U}; i<node->Parents(); ++i ) value += node->Parent(i)->Read( element_variable_key );
            value /= node->Parents();
            if ( !( value >= previous ) ) { unsorted_manifolds++; break; }
            previous = value;
         }
    }
  _test( unsorted_manifolds == 0 );
}




void SplitBoundaryInterface_Test::run()
{
  //THE ONLY RIGOROUS TEST
  Test_CreateSplitBoundaryFromLowerDimRegion();

  // IS  "CreateSplitBoundaryBetween" correctly running for a choice of test models?
  Test_CreateSplitBoundaryBetween<2>( "BoxHalfs2D" );
  Test_CreateSplitBoundaryBetween<2>( "ThreeZones2D" );
  Test_CreateSplitBoundaryBetween<2>( "Jura-slope1" );
  Test_CreateSplitBoundaryBetween<3>( "BoxHalfs3D" );

  // IS the connectivity of nodes, elements and regions consistent after "SeparateUniqueRegionsBySplitBoundaries"?
  Test_ConnectivityAfterSeparationOfUniqueRegions<2>( "box2d_fault" );
  Test_ConnectivityAfterSeparationOfUniqueRegions<2>( "BoxHalfs2D" );
  Test_ConnectivityAfterSeparationOfUniqueRegions<2>( "ThreeZones2D" );
  Test_ConnectivityAfterSeparationOfUniqueRegions<2>( "Jura-slope1" );
  Test_ConnectivityAfterSeparationOfUniqueRegions<3>( "BoxHalfs3D" );
}


} // csmp
