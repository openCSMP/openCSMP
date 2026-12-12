// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "AnalyticElementFamilyDiffusion_Test.h"

#include "Model.h"
#include "Region.h"
#include "Boundary.h"
#include "VSet.h"
#include "ModelTopology.h"
#include "vsetMakers.h"
#include "LinearSolver.h"
#include "PDE_Integrator.h"
#include "VTU_Interface.h"
#include "FiniteElement.h"
#include "IsoparametricQuadraticLineElement.h"
#include "Integral_dNT_op_dN_dV.h"
#include "Integral_dNT_op_dN_dV_Analytical.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "Integral_SetRHS_to_Zero.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>

using namespace std;

namespace csmp {

namespace {

constexpr const char* variables_file{ "FoldedLayer-variables.txt" };

/// anisotropic, symmetric positive definite conductivity; none of its principal axes is aligned with the blocks
TensorVariable<3U> anisotropicConductivity( double scale )
 {
    return makeTensor( PLAIN, PLAIN, PLAIN, scale*3.0,  scale*0.8, scale*0.4,
                                            scale*0.8,  scale*2.0, scale*-0.5,
                                            scale*0.4,  scale*-0.5, scale*1.5 );
 }

/// the stiffness operator of the element family
unique_ptr<MathOperatorLHS<3U,Element> > conductance( const Model<3U>& model, bool isoparametric, bool closed_form_operator )
 {
    if ( isoparametric )
      return make_unique<NumIntegral_dNT_lhsop_dN_dV<3U> >( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
    if ( closed_form_operator )
      return make_unique<Integral_dNT_op_dN_dV_Analytical<3U,Element> >( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
    return make_unique<Integral_dNT_op_dN_dV<3U,Element> >( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
 }

} // unnamed



void AnalyticElementFamilyDiffusion_Test::run()
 {
    MeshOfAllAnalyticElementTypes();
    PatchTest();
    FlowAlongLayer();
 }



void AnalyticElementFamilyDiffusion_Test::MeshOfAllAnalyticElementTypes()
 {
    VSet<3U> vset;
    ModelTopology topology = create_FoldedLayerOfAnalyticElements( vset );
    _test( !vset.IsoparametricElementMesh() );
    Model<3U> model( topology, vset, variables_file, true );

    // all types of the family are there, none of the isoparametric ones, and all elements are valid
    map<CSMP_FEM_TYPE,size_t> elements_of_type;
    bool positive_volumes{ true }, global_coordinates{ true };
    const Region<3U>& all = model.Region("Model");
    for ( auto it=all.CellsBegin(); it!=all.CellsEnd(); ++it ) {
         ++elements_of_type[ (*it)->FE_Type() ];
         if ( !( (*it)->Volume() > 0. ) ) positive_volumes = false;
         if ( (*it)->FE()->UsesLocalCoordinates() ) global_coordinates = false;
      }
    _test( positive_volumes );
    _test( global_coordinates );
    _test( elements_of_type[LINEAR_CUBOID] == 108U );
    _test( elements_of_type[LINEAR_PYRAMID] == 88U );
    _test( elements_of_type[LINEAR_TETRAHEDRON] == 80U );
    _test( elements_of_type[LINEAR_RECTANGLE] == 27U );  // fault; those at the ends of the layer became boundaries
    _test( elements_of_type[LINEAR_TRIANGLE3D] == 10U );
    _test( elements_of_type[LINEAR_BAR] == 4U );
    _test( elements_of_type.size() == 6U );

    // type of the faces shared by neighbours: of the same family, and as the elements themselves report it
    size_t shared_faces{0}, wrong_face_types{0};
    map<CSMP_FEM_TYPE,size_t> pyramid_pairs;
    for ( auto it=all.CellsBegin(); it!=all.CellsEnd(); ++it ) {
         if ( !(*it)->IsVolume() ) continue;
         for ( uint32_t f{0}; f<(*it)->Faces(); ++f ) {
              const Element<3U>* const nbor = (*it)->Neighbor(f);
              if ( nbor == nullptr || !nbor->IsVolume() ) continue;
              ++shared_faces;
              // with the face number the answer is always definite, also between two pyramids
              const CSMP_FEM_TYPE face_type = (*it)->FE()->ElementTypeOfFace(f);
              if ( finiteElementTypeOfSharedFace( *(*it)->FE(), f, *nbor->FE() ) != face_type ) ++wrong_face_types;
              if ( isPyramid((*it)->FE_Type()) && isPyramid(nbor->FE_Type()) ) {
                   ++pyramid_pairs[ face_type ];
                   // the element types alone leave this case open
                   if ( finiteElementTypeOfSharedFace( *(*it)->FE(), *nbor->FE() ) != UNKNOWN ) ++wrong_face_types;
                }
              else if ( finiteElementTypeOfSharedFace( *(*it)->FE(), *nbor->FE() ) != face_type ) ++wrong_face_types;
           }
      }
    _test( shared_faces > 1000U );
    _test( wrong_face_types == 0U );
    // pyramids meet on rectangles (between the gap cells) as well as on triangles (within a gap cell)
    _test( pyramid_pairs[LINEAR_RECTANGLE] > 0U );
    _test( pyramid_pairs[LINEAR_TRIANGLE3D] > 0U );
    _test( finiteElementTypeOfSharedFace( LINEAR_CUBOID, LINEAR_PYRAMID, false ) == LINEAR_RECTANGLE );
    _test( finiteElementTypeOfSharedFace( LINEAR_PYRAMID, LINEAR_TETRAHEDRON, false ) == LINEAR_TRIANGLE3D );
    _test( finiteElementTypeOfSharedFace( LINEAR_RECTANGLE, LINEAR_TRIANGLE3D, false ) == LINEAR_BAR );
    _test( finiteElementTypeOfSharedFace( ISOPARAMETRIC_LINEAR_HEXAHEDRON, ISOPARAMETRIC_LINEAR_PYRAMID ) == ISOPARAMETRIC_LINEAR_QUADRILATERAL );
    // the families are not mixed
    _test( finiteElementTypeOfSharedFace( LINEAR_CUBOID, ISOPARAMETRIC_LINEAR_PYRAMID, false ) == UNKNOWN );
    _test( finiteElementTypeOfSharedFace( LINEAR_CUBOID, LINEAR_PYRAMID, true ) == UNKNOWN );
    // line elements end in points; the quadratic one used to throw here
    _test( IsoparametricQuadraticLineElement(3).ElementTypeOfFace(0U) == ZERO_DIMENSIONAL_FACE );
    _test( IsoparametricQuadraticLineElement(3).ElementTypeOfFace(1U) == ZERO_DIMENSIONAL_FACE );
    _test( isHexahedral(LINEAR_CUBOID) && !isHexahedral(LINEAR_QUADRILATERAL) && !isPrism(ISOPARAMETRIC_CUBIC_HEXAHEDRON) );

    // three blocks of 3 x 1 x 2 and two wedges with an opening angle of 25 degrees
    const double wedges = 2. * 0.5 * sin( 25. * M_PI / 180. ) * 2.;
    _equal( model.Region("LAYER").Volume(), 18., 1.e-10 );
    _equal( model.Region("HINGES").Volume(), wedges, 1.e-10 );
    // fault: area of the cross-section of the layer
    _equal( model.Region("FAULT").Volume(), 9. + 0.5*wedges, 1.e-10 );
    _equal( model.Region("WELL").Volume(), 2., 1.e-10 );
 }



/**
    Linear pressure p = g . x prescribed on the hull, and one anisotropic conductivity tensor in all volume elements.
    The flux -K g is then uniform, so p = g . x is the exact solution and every conforming finite element method
    with exact element matrices reproduces it at the interior nodes. The fault and the well are given much higher
    conductivities; because they are planar / straight and end on the hull, the flux within them is uniform as well
    and the solution stays the same.
*/
void AnalyticElementFamilyDiffusion_Test::PatchTest()
 {
    const double g[3] = { 1.3, -0.7, 0.45 }, p0{ 2. };

    for ( const bool closed_form_operator : { false, true } )
      {
        VSet<3U> vset;
        ModelTopology topology = create_FoldedLayerOfAnalyticElements( vset );
        Model<3U> model( topology, vset, variables_file, true );

        model.InputPropertyValue( "conductivity", anisotropicConductivity(1.e-3) );
        model.Region("FAULT").InputPropertyValue( "conductivity", anisotropicConductivity(5.e-2) );
        model.Region("WELL").InputPropertyValue( "conductivity", anisotropicConductivity(2.e-1) );
        model.InputPropertyValue( "fluid pressure", makeScalar(PLAIN,0.) );

        // prescribing the linear function on the hull
        const csmp::Index key = model.Database().StorageKey("fluid pressure");
        const Region<3U>& all = model.Region("Model");
        size_t hull_nodes{0}, interior_nodes{0};
        for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
             const BOX_BOUNDARY flag = (*nit)->AtBoundary();
             if ( flag == NOT || flag == INTERNAL ) { ++interior_nodes; continue; }
             const Node<3U>& n = *(*nit);
             (*nit)->Store( key, makeScalar( DIRICH, p0 + g[0]*n.x() + g[1]*n.y() + g[2]*n.z() ) );
             ++hull_nodes;
          }
        _test( interior_nodes == 84U );
        _test( hull_nodes == 170U );

        CSMP_DEFAULT_LINEAR_SOLVER  solver;
        PDE_Integrator<3U,Element>  diffusion( solver );
        auto K = conductance( model, false, closed_form_operator );
        Integral_SetRHS_to_Zero<3U,Element> no_source( model.Database(), "fluid pressure" );
        diffusion.Add( K.get() );
        diffusion.Add( &no_source );
        model.Apply( diffusion );

        double max_error{0.};
        for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
             const Node<3U>& n = *(*nit);
             const double exact = p0 + g[0]*n.x() + g[1]*n.y() + g[2]*n.z();
             max_error = max( max_error, fabs( (*nit)->Read(key) - exact ) );
          }
        cout <<"\n"<<"AnalyticElementFamilyDiffusion_Test::PatchTest ("
             << ( closed_form_operator ? "Integral_dNT_op_dN_dV_Analytical" : "Integral_dNT_op_dN_dV" )
             <<"): "<< interior_nodes <<" interior nodes, maximum error "<< max_error << endl;
        // tolerance: that of the iterative linear solvers; an inconsistent or non-conforming element shows as > 1.e-3
        _test( max_error < 1.e-6 );
      }
 }



vector<double> AnalyticElementFamilyDiffusion_Test::SolveFlowAlongLayer( bool isoparametric, bool closed_form_operator, bool output )
 {
    VSet<3U> vset;
    ModelTopology topology = create_FoldedLayerOfAnalyticElements( vset, isoparametric );
    Model<3U> model( topology, vset, variables_file, true );

    model.InputPropertyValue( "conductivity", anisotropicConductivity(1.e-3) );
    model.Region("HINGES").InputPropertyValue( "conductivity", anisotropicConductivity(2.5e-4) );
    model.Region("FAULT").InputPropertyValue( "conductivity", anisotropicConductivity(5.e-2) );
    model.Region("WELL").InputPropertyValue( "conductivity", anisotropicConductivity(2.e-1) );
    model.InputPropertyValue( "fluid pressure", makeScalar(PLAIN,0.) );
    model.Boundary("BOUNDARY1").InputPropertyValue( "fluid pressure", makeScalar(DIRICH,1.) );
    model.Boundary("BOUNDARY2").InputPropertyValue( "fluid pressure", makeScalar(DIRICH,0.) );

    CSMP_DEFAULT_LINEAR_SOLVER  solver;
    PDE_Integrator<3U,Element>  diffusion( solver );
    auto K = conductance( model, isoparametric, closed_form_operator );
    Integral_SetRHS_to_Zero<3U,Element> no_source( model.Database(), "fluid pressure" );
    diffusion.Add( K.get() );
    diffusion.Add( &no_source );
    model.Apply( diffusion );

    if ( output ) {
         VTU_Interface<3U> vtu( model );
         vtu.OmitZeroInFileName(true);
         list<string> properties{ "fluid pressure" };
         vtu.OutputDataToVTU( isoparametric ? "FoldedLayer_isoparametric" : "FoldedLayer_analytic", properties, "Model", static_cast<int>(0) );
      }

    // nodes in the order of the input mesh: both models are built from the same VSet
    const csmp::Index key = model.Database().StorageKey("fluid pressure");
    const Region<3U>& all = model.Region("Model");
    vector<pair<array<double,3>,double> > by_position;
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit )
      by_position.push_back( { { (*nit)->x(), (*nit)->y(), (*nit)->z() }, (*nit)->Read(key) } );
    sort( by_position.begin(), by_position.end() );
    vector<double> pressure;
    for ( const auto& p : by_position ) pressure.push_back( p.second );
    return pressure;
 }



void AnalyticElementFamilyDiffusion_Test::FlowAlongLayer()
 {
    const vector<double> analytic     = SolveFlowAlongLayer( false, false, verbose_ );
    const vector<double> closed_form  = SolveFlowAlongLayer( false, true,  false );
    const vector<double> numeric      = SolveFlowAlongLayer( true,  false, verbose_ );

    _test( analytic.size() == numeric.size() );
    _test( analytic.size() == closed_form.size() );
    if ( analytic.size() != numeric.size() || analytic.size() != closed_form.size() ) return;

    double between_operators{0.}, to_numeric{0.}, lowest{1.}, highest{0.};
    for ( size_t i{0}; i<analytic.size(); ++i ) {
         between_operators = max( between_operators, fabs( analytic[i] - closed_form[i] ) );
         to_numeric        = max( to_numeric, fabs( analytic[i] - numeric[i] ) );
         lowest            = min( lowest, analytic[i] );
         highest           = max( highest, analytic[i] );
      }
    cout <<"\n"<<"AnalyticElementFamilyDiffusion_Test::FlowAlongLayer: "<< analytic.size() <<" nodes; pressure between "
         << lowest <<" and "<< highest <<"; maximum difference between the two analytic operators "<< between_operators
         <<", to the isoparametric elements "<< to_numeric << endl;

    // the two operators of the family assemble the same matrices
    _test( between_operators < 1.e-6 );
    // cuboids, rectangles, simplices: same matrices as the isoparametric elements, to round-off. The isoparametric
    // pyramid integrates its rational functions numerically, which leaves a small difference
    _test( to_numeric < 1.e-3 );
    // the pressure stays between the boundary values
    _test( lowest > -1.e-6 );
    _test( highest < 1. + 1.e-6 );
 }

} // end csmp
