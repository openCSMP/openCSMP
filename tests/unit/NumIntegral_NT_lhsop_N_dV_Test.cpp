// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "NumIntegral_NT_lhsop_N_dV_Test.h"
#include "TRIANGLE_Interface.h"
#include "Exception.h"
#include "VSetConverter.h"

#include <cmath>

using namespace std;

namespace csmp {

// =============================================================================
// Constructor / Destructor
// =============================================================================

NumIntegral_NT_lhsop_N_dV_Test::NumIntegral_NT_lhsop_N_dV_Test( bool verbose )
  : verbose_( verbose )
 {
    TRIANGLE_Interface triangle_mesh_reader;
    VSet<2> mesh_container;
    triangle_mesh_reader.ReadTriangle2DMesh( "iso.1", mesh_container );
    mesh_container.SingleElementType( ISOPARAMETRIC_LINEAR_TRIANGLE );
    mesh_container.EstablishElementConnectivity2D();

    if ( verbose_ )
      cout << "\nNumIntegral_NT_lhsop_N_dV_Test: Building Model..." << endl;

    sg_ = new Model<2U>( mesh_container, "CSMP-1phase-variables.txt" );

    sg_->InputPropertyValue( "fluid pressure",            makeScalar( PLAIN, 1.0 ) );
    sg_->InputPropertyValue( "diffusivity",               makeScalar( PLAIN, 1.0 ) );
    sg_->InputPropertyValue( "permeability",              makeScalar( PLAIN, 1.0 ) );
    sg_->InputPropertyValue( "nodal fluid volume source", makeScalar( PLAIN, 1.0 ) );
 }


NumIntegral_NT_lhsop_N_dV_Test::~NumIntegral_NT_lhsop_N_dV_Test()
 {
    delete sg_;
 }


// =============================================================================
// Test runner
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::run()
 {
    consistentTest();
    lumpedTest();
    rowSumTest();
    symmetryTest();
    nodeOperandConsistentTest();
    nodeOperandLumpedTest();
    nodeOperandQuadraticTest();
 }


// =============================================================================
// consistentTest — verifies consistent mass matrix against analytical solution
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::consistentTest()
 {
    NumIntegral_NT_lhsop_N_dV<2U> integral( sg_->Database(),
                                             "diffusivity",
                                             "fluid pressure",
                                             "fluid pressure" );

    setElementVariable( { 1.0, 2.0, 3.0, 4.0 }, "diffusivity" );

    const size_t n{ sg_->Region("Model").Nodes() };
    SparseMatrix sm( n );
    calculateGlobalMatrix( sm, integral );

    if ( verbose_ )
      {
        cout << "\nconsistentTest: SparseMatrix after accumulation:\n";
        sm.Out();
      }

    // -----------------------------------------------------------------------
    // Analytical reference values
    // -----------------------------------------------------------------------
    // Mesh: 4 right triangles, A = 62500, A/12 = 5208.333
    // Connectivity (0-indexed): e0={0,1,4}, e1={1,2,4}, e2={2,3,4}, e3={3,0,4}
    // Diffusivity:               E0=1,       E1=2,       E2=3,       E3=4
    //
    // For a linear triangle with constant element operand E:
    //   M_jj^(e) = E * (A/6)
    //   M_jk^(e) = E * (A/12)   j != k
    //
    // Node 0: in e0(E=1) and e3(E=4)
    //   M_00 = (A/6)*(1+4)          = 5*A/6
    // Node 1: in e0(E=1) and e1(E=2)
    //   M_11 = (A/6)*(1+2)          = 3*A/6
    // Node 2: in e1(E=2) and e2(E=3)
    //   M_22 = (A/6)*(2+3)          = 5*A/6
    // Node 3: in e2(E=3) and e3(E=4)
    //   M_33 = (A/6)*(3+4)          = 7*A/6
    // Node 4: in all 4 elements
    //   M_44 = (A/6)*(1+2+3+4)      = 10*A/6
    //
    // Off-diagonal (shared edge):
    //   M_01 = (A/12)*E0*1          = 1*A/12   (e0)
    //   M_03 = (A/12)*E3*1          = 4*A/12   (e3)
    //   M_04 = (A/12)*(E0+E3)       = 5*A/12   (e0+e3)
    //   M_12 = (A/12)*E1*1          = 2*A/12   (e1)
    //   M_14 = (A/12)*(E0+E1)       = 3*A/12   (e0+e1)
    //   M_23 = (A/12)*E2*1          = 3*A/12   (e2)
    //   M_24 = (A/12)*(E1+E2)       = 5*A/12   (e1+e2)
    //   M_34 = (A/12)*(E2+E3)       = 7*A/12   (e2+e3)
    // -----------------------------------------------------------------------

    constexpr double A{  62500.0 };
    constexpr double A6{  A / 6.0  };
    constexpr double A12{ A / 12.0 };
    const double t{ tol_ * A12 };

    // diagonal
    _equal( sm.At(0,0),  5.0*A6,  t );
    _equal( sm.At(1,1),  3.0*A6,  t );
    _equal( sm.At(2,2),  5.0*A6,  t );
    _equal( sm.At(3,3),  7.0*A6,  t );
    _equal( sm.At(4,4), 10.0*A6,  t );

    // off-diagonal — connected pairs only
    _equal( sm.At(0,1),  1.0*A12, t );
    _equal( sm.At(0,3),  4.0*A12, t );
    _equal( sm.At(0,4),  5.0*A12, t );

    _equal( sm.At(1,0),  1.0*A12, t );  // symmetric
    _equal( sm.At(1,2),  2.0*A12, t );
    _equal( sm.At(1,4),  3.0*A12, t );

    _equal( sm.At(2,1),  2.0*A12, t );  // symmetric
    _equal( sm.At(2,3),  3.0*A12, t );
    _equal( sm.At(2,4),  5.0*A12, t );

    _equal( sm.At(3,0),  4.0*A12, t );  // symmetric
    _equal( sm.At(3,2),  3.0*A12, t );  // symmetric
    _equal( sm.At(3,4),  7.0*A12, t );

    _equal( sm.At(4,0),  5.0*A12, t );  // symmetric
    _equal( sm.At(4,1),  3.0*A12, t );  // symmetric
    _equal( sm.At(4,2),  5.0*A12, t );  // symmetric
    _equal( sm.At(4,3),  7.0*A12, t );  // symmetric
 }


// =============================================================================
// lumpedTest — lumped diagonal must equal row sums of consistent matrix
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::lumpedTest()
 {
    NumIntegral_NT_lhsop_N_dV<2U> lumped( sg_->Database(),
                                           "diffusivity",
                                           "fluid pressure",
                                           "fluid pressure" );
    lumped.LumpedFormulation( true );

    setElementVariable( { 1.0, 2.0, 3.0, 4.0 }, "diffusivity" );

    const size_t n{ sg_->Region("Model").Nodes() };
    SparseMatrix sm( n );
    calculateGlobalMatrix( sm, lumped );

    if ( verbose_ )
      {
        cout << "\nlumpedTest: SparseMatrix after accumulation:\n";
        sm.Out();
      }

    // -----------------------------------------------------------------------
    // Analytical reference: lumped diagonal = row sum of consistent matrix
    // Node 0: M_00 + M_01 + M_03 + M_04 = 10*A/12 + 1*A/12 + 4*A/12 + 5*A/12 = 20*A/12
    // Node 1: M_11 + M_10 + M_12 + M_14 =  6*A/12 + 1*A/12 + 2*A/12 + 3*A/12 = 12*A/12
    // Node 2: M_22 + M_21 + M_23 + M_24 = 10*A/12 + 2*A/12 + 3*A/12 + 5*A/12 = 20*A/12
    // Node 3: M_33 + M_30 + M_32 + M_34 = 14*A/12 + 4*A/12 + 3*A/12 + 7*A/12 = 28*A/12
    // Node 4: M_44 + M_40 + M_41 + M_42 + M_43
    //       = 20*A/12 + 5*A/12 + 3*A/12 + 5*A/12 + 7*A/12 = 40*A/12
    // -----------------------------------------------------------------------

    constexpr double A{   62500.0 };
    constexpr double A12{ A / 12.0 };
    const double t{ tol_ * A12 };

    _equal( sm.At(0,0), 20.0*A12, t );
    _equal( sm.At(1,1), 12.0*A12, t );
    _equal( sm.At(2,2), 20.0*A12, t );
    _equal( sm.At(3,3), 28.0*A12, t );
    _equal( sm.At(4,4), 40.0*A12, t );

    // the lumped matrix must have exactly 5 non-zero entries (diagonal only)
    _equal( static_cast<double>( sm.Entries() ), 5.0, 0.0 );
 }




// =============================================================================
// rowSumTest — lumped diagonal must equal row sums of consistent matrix
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::rowSumTest()
 {
    NumIntegral_NT_lhsop_N_dV<2U> lumped( sg_->Database(),
                                           "diffusivity",
                                           "fluid pressure",
                                           "fluid pressure" );
    lumped.LumpedFormulation( true );

    NumIntegral_NT_lhsop_N_dV<2U> consistent( sg_->Database(),
                                               "diffusivity",
                                               "fluid pressure",
                                               "fluid pressure" );
    consistent.LumpedFormulation( false );

    // set operands explicitly — rowSumTest must be self-contained
    setElementVariable( { 1.0, 2.0, 3.0, 4.0 }, "diffusivity" );

    const size_t n{ sg_->Region("Model").Nodes() };
    SparseMatrix sm_lumped( n ), sm_consistent( n );
    calculateGlobalMatrix( sm_lumped,     lumped     );
    calculateGlobalMatrix( sm_consistent, consistent );

    if ( verbose_ )
      {
        cout << "\nrowSumTest: Lumped:\n";
        sm_lumped.Out();
        cout << "\nrowSumTest: Consistent:\n";
        sm_consistent.Out();
      }

    // known connected pairs from mesh topology — avoids EntryExists entirely
    // Connectivity: e0={0,1,4}, e1={1,2,4}, e2={2,3,4}, e3={3,0,4}
    // Node 0 connects to: 0,1,3,4
    // Node 1 connects to: 0,1,2,4
    // Node 2 connects to: 1,2,3,4
    // Node 3 connects to: 0,2,3,4
    // Node 4 connects to: 0,1,2,3,4
    const std::vector<std::vector<size_t>> connected{
        { 0U, 1U, 3U, 4U },        // node 0
        { 0U, 1U, 2U, 4U },        // node 1
        { 1U, 2U, 3U, 4U },        // node 2
        { 0U, 2U, 3U, 4U },        // node 3
        { 0U, 1U, 2U, 3U, 4U }     // node 4
    };

    for ( size_t i{0U}; i < n; ++i )
      {
        // row sum using only known connected entries
        double row_sum{0.0};
        for ( const size_t j : connected[i] )
          row_sum += sm_consistent.At(i,j);

        _equal( sm_lumped.At(i,i), row_sum, tol_ * row_sum );
      }
 }



// =============================================================================
// symmetryTest — consistent mass matrix must be symmetric
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::symmetryTest()
 {
    NumIntegral_NT_lhsop_N_dV<2U> integral( sg_->Database(),
                                             "diffusivity",
                                             "fluid pressure",
                                             "fluid pressure" );

    setElementVariable( { 1.0, 2.0, 3.0, 4.0 }, "diffusivity" );

    const size_t n{ sg_->Region("Model").Nodes() };
    SparseMatrix sm( n );
    calculateGlobalMatrix( sm, integral );

    // check symmetry only for known connected off-diagonal pairs
    const std::vector<std::pair<size_t,size_t>> pairs{
        {0U,1U}, {0U,3U}, {0U,4U},
        {1U,2U}, {1U,4U},
        {2U,3U}, {2U,4U},
        {3U,4U}
    };

    for ( const auto& [i,j] : pairs )
      _equal( sm.At(i,j), sm.At(j,i), tol_ );
 }




// =============================================================================
// nodeOperandConsistentTest — node-placed operand, consistent formulation:
//   M_jk = ∫ Nⱼ f N_k dV with f interpolated from the nodes; the row sums are
//   Σ_k M_jk = ∫ Nⱼ f dV = Σ_e A/12 · ( f_j + Σ_{i∈e} f_i ) (linear triangles),
//   and all entries add up to ∫ f dV
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::nodeOperandConsistentTest()
 {
    setLinearNodeVariable( *sg_, "nodal fluid volume source" );

    NumIntegral_NT_lhsop_N_dV<2U> consistent( sg_->Database(), "nodal fluid volume source",
                                               "fluid pressure", "fluid pressure" );
    consistent.LumpedFormulation( false );

    const size_t n{ sg_->Region("Model").Nodes() };
    SparseMatrix sm( n );
    calculateGlobalMatrix( sm, consistent );
    const std::vector<double> row_sum( rowSums( sm ) );

    const csmp::Index key( sg_->Database().StorageKey( "nodal fluid volume source" ) );
    Region<2>& domain( sg_->Region("Model") );
    std::vector<double> ref( n, 0.0 );
    for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
        const double A12( (*it)->Volume() / 12.0 );
        double f_sum{0.0};
        for ( uint32_t k{0U}; k < (*it)->Nodes(); ++k ) f_sum += (*it)->N(k)->Read( key );
        for ( uint32_t j{0U}; j < (*it)->Nodes(); ++j )
          ref[ (*it)->N(j)->Idx() ] += A12 * ( (*it)->N(j)->Read( key ) + f_sum );
      }

    double total{0.0};
    for ( size_t i{0U}; i < n; ++i ) {
         if ( verbose_ )
           cout << "\nnodeOperandConsistentTest: row sum " << i << " = " << row_sum[i] << "  reference = " << ref[i];
         _equal( row_sum[i], ref[i], tol_ * fabs( ref[i] ) );
         total += row_sum[i];
      }
    _equal( total, exactIntegralOfLinearField(), tol_ * exactIntegralOfLinearField() );

    // the matrix is still symmetric
    const std::vector<std::pair<size_t,size_t>> pairs{ {0U,1U}, {0U,3U}, {0U,4U}, {1U,2U}, {1U,4U}, {2U,3U}, {2U,4U}, {3U,4U} };
    for ( const auto& [i,j] : pairs )
      _equal( sm.At(i,j), sm.At(j,i), tol_ * fabs( sm.At(i,j) ) );
 }


// =============================================================================
// nodeOperandLumpedTest — node-placed operand, lumped formulation:
//   diagonal M_jj = Σ_e f_j · A_e / n_nodes, i.e. each node's own value
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::nodeOperandLumpedTest()
 {
    setLinearNodeVariable( *sg_, "nodal fluid volume source" );

    NumIntegral_NT_lhsop_N_dV<2U> lumped( sg_->Database(), "nodal fluid volume source",
                                           "fluid pressure", "fluid pressure" );
    lumped.LumpedFormulation( true );

    const size_t n{ sg_->Region("Model").Nodes() };
    SparseMatrix sm( n );
    calculateGlobalMatrix( sm, lumped );

    const csmp::Index key( sg_->Database().StorageKey( "nodal fluid volume source" ) );
    Region<2>& domain( sg_->Region("Model") );
    std::vector<double> ref( n, 0.0 );
    for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
        const double share( (*it)->Volume() / static_cast<double>( (*it)->Nodes() ) );
        for ( uint32_t j{0U}; j < (*it)->Nodes(); ++j )
          ref[ (*it)->N(j)->Idx() ] += share * (*it)->N(j)->Read( key );
      }

    for ( size_t i{0U}; i < n; ++i ) {
         if ( verbose_ )
           cout << "\nnodeOperandLumpedTest: M(" << i << "," << i << ") = " << sm.At(i,i) << "  reference = " << ref[i];
         _equal( sm.At(i,i), ref[i], tol_ * fabs( ref[i] ) );
      }
    // diagonal only
    _equal( static_cast<double>( sm.Entries() ), static_cast<double>( n ), 0.0 );
 }


// =============================================================================
// nodeOperandQuadraticTest — node-placed operand on quadratic triangles
//   (6 nodes, more nodes than integration points in general):
//   - f = 1: the row sums are ∫ Nⱼ dV, zero for the vertex nodes, and all
//     entries add up to the domain area
//   - linear f: all entries add up to the exact integral ∫ f dV
// =============================================================================

void NumIntegral_NT_lhsop_N_dV_Test::nodeOperandQuadraticTest()
 {
    TRIANGLE_Interface triangle_mesh_reader;
    VSet<2> mesh_container;
    const bool isoparametric{ true };
    triangle_mesh_reader.ReadTriangle2DMesh( "iso.1", mesh_container, isoparametric );
    VSetConverter().ConvertLinearToQuadraticTriangles( mesh_container );
    Model<2U> qmodel( mesh_container, "CSMP-1phase-variables.txt" );
    qmodel.InputPropertyValue( "fluid pressure", makeScalar( PLAIN, 1.0 ) );

    Region<2>& domain( qmodel.Region("Model") );
    const size_t n{ domain.Nodes() };
    constexpr double area{ 500.0 * 500.0 };

    NumIntegral_NT_lhsop_N_dV<2U> consistent( qmodel.Database(), "nodal fluid volume source",
                                               "fluid pressure", "fluid pressure" );
    consistent.LumpedFormulation( false );

    // 1. constant operand f = 1
    qmodel.InputPropertyValue( "nodal fluid volume source", makeScalar( PLAIN, 1.0 ) );
    SparseMatrix sm( n );
    calculateGlobalMatrix( sm, consistent, qmodel );
    std::vector<double> row_sum( rowSums( sm ) );
    double total{0.0};
    for ( double r : row_sum ) total += r;
    _equal( total, area, tol_ * area );

    const double vertices[5][2]{ {0.,500.}, {0.,0.}, {500.,0.}, {500.,500.}, {250.,250.} };
    for ( auto nit = domain.NodesBegin(); nit != domain.NodesEnd(); ++nit )
      for ( const auto& v : vertices )
        if ( fabs( (*nit)->x() - v[0] ) < 1.0e-6 && fabs( (*nit)->y() - v[1] ) < 1.0e-6 ) {
            if ( verbose_ )
              cout << "\nnodeOperandQuadraticTest: vertex node (" << v[0] << "," << v[1]
                   << ") row sum = " << row_sum[ (*nit)->Idx() ];
            _equal( row_sum[ (*nit)->Idx() ], 0.0, tol_ * area / 12.0 );
          }

    // 2. linear operand: all entries add up to ∫ f dV
    setLinearNodeVariable( qmodel, "nodal fluid volume source" );
    SparseMatrix sm2( n );
    calculateGlobalMatrix( sm2, consistent, qmodel );
    total = 0.0;
    for ( double r : rowSums( sm2 ) ) total += r;
    if ( verbose_ )
      cout << "\nnodeOperandQuadraticTest: Σ M = " << total << "  exact = " << exactIntegralOfLinearField() << endl;
    _equal( total, exactIntegralOfLinearField(), tol_ * exactIntegralOfLinearField() );
 }


// =============================================================================
// Helper methods
// =============================================================================

/// f(x,y) = 1 + 0.01·x + 0.02·y assigned to the nodes of the model
void NumIntegral_NT_lhsop_N_dV_Test::setLinearNodeVariable( Model<2U>& model, const char* var_name )
 {
    const csmp::Index key( model.Database().StorageKey( var_name ) );
    Region<2>& domain( model.Region("Model") );
    for ( auto nit = domain.NodesBegin(); nit != domain.NodesEnd(); ++nit )
      (*nit)->Store( key, ScalarVariable( PLAIN, 1.0 + 0.01*(*nit)->x() + 0.02*(*nit)->y() ) );
 }


/// ∫ (1 + 0.01·x + 0.02·y) dV over [0,500]² = area · f(250,250)
double NumIntegral_NT_lhsop_N_dV_Test::exactIntegralOfLinearField()
 {
    return 500.0 * 500.0 * ( 1.0 + 0.01*250.0 + 0.02*250.0 );
 }


/// sums of the stored entries of each row
std::vector<double> NumIntegral_NT_lhsop_N_dV_Test::rowSums( const SparseMatrix& sm )
 {
    std::vector<double> sums( sm.Rows(), 0.0 );
    for ( size_t i{0U}; i < sm.Rows(); ++i )
      for ( auto it = sm.RowBegin(i); it != sm.RowEnd(i); ++it )
        sums[i] += it->second;
    return sums;
 }


void NumIntegral_NT_lhsop_N_dV_Test::setNodeVariable( const vector<double>& var,
                                                       const char* var_name )
 {
    const csmp::Index key( sg_->Database().StorageKey( var_name ) );
    Region<2>& domain( sg_->Region("Model") );

    if ( var.size() != domain.Nodes() )
      throw csmp::Exception( ERROR, "NumIntegral_NT_lhsop_N_dV_Test::setNodeVariable",
                             var_name, "Variable size does not match number of nodes." );

    for ( auto it = domain.NodesBegin(); it != domain.NodesEnd(); ++it )
      (*it)->Store( key, makeScalar( PLAIN, var[ (*it)->Idx() ] ) );
 }



void NumIntegral_NT_lhsop_N_dV_Test::setElementVariable( const vector<double>& var,
                                                          const char* var_name )
 {
    const csmp::Index key( sg_->Database().StorageKey( var_name ) );
    Region<2>& domain( sg_->Region("Model") );

    if ( var.size() != domain.Cells() )
      throw csmp::Exception( ERROR, "NumIntegral_NT_lhsop_N_dV_Test::setElementVariable",
                             var_name, "Variable size does not match number of elements." );

    uint32_t i{0U};
    for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it )
      (*it)->Store( key, ScalarVariable( PLAIN, var[i++] ) );
 }



void NumIntegral_NT_lhsop_N_dV_Test::calculateGlobalMatrix( SparseMatrix& sm,
                                                             MathOperatorLHS<2U>& oper )
 {
    calculateGlobalMatrix( sm, oper, *sg_ );
 }


void NumIntegral_NT_lhsop_N_dV_Test::calculateGlobalMatrix( SparseMatrix& sm,
                                                             MathOperatorLHS<2U>& oper,
                                                             Model<2U>& model )
 {
    Region<2>& domain( model.Region("Model") );
    for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it )
      {
        oper.GetOperands(        *(*it) );
        oper.ComputeContribution(*(*it) );
        oper.AssignToGlobal(     *(*it), sm );
      }
 }

} // namespace csmp

