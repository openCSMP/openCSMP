// SPDX-FileCopyrightText: © 2026 The CSMP++ project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "VariableStorageSpeed_Test.h"

#include "ANSYS_Model3D.h"
#include "PropertyHandle.h"
#include "Region.h"

#include <algorithm>
#include <chrono>
#include <iomanip>

using namespace std;

namespace csmp {

namespace {

  /// median wall-clock time in nanoseconds per variable access of 'func' (which performs 'accesses' accesses),
  /// taken over 'repetitions' runs that follow one untimed warm-up run
  template<class FUNC>
  double medianNanosecondsPerAccess( FUNC func, size_t accesses, uint32_t repetitions )
    {
      func(); // warm-up: page faults, caches, branch predictors
      vector<double> timings( repetitions );
      for ( auto& t : timings ) {
           const auto t0 = chrono::steady_clock::now();
           func();
           t = chrono::duration<double,nano>( chrono::steady_clock::now() - t0 ).count();
        }
      nth_element( timings.begin(), timings.begin() + timings.size()/2, timings.end() );
      return timings[ timings.size()/2 ] / static_cast<double>( max<size_t>( accesses, 1U ) );
    }

  /// one line of the timing table: label, ns per access and the factors by which it is slower than the std::vector
  /// baseline and than direct access to data stored on the node or element object (no factor if the reference is 0)
  void reportTiming( const string& label, double ns_per_access, double baseline_ns_per_access, double direct_ns_per_access = 0. )
    {
      const ios_base::fmtflags old_flags{ cout.flags() };
      const streamsize         old_precision{ cout.precision() };
      cout <<"  "<< left << setw(72) << label << right << fixed << setprecision(2) << setw(9) << ns_per_access <<" ns";
      if ( baseline_ns_per_access > 0. ) cout << setw(9) << ns_per_access / baseline_ns_per_access <<" x vector";
      if ( direct_ns_per_access > 0. )   cout << setw(9) << ns_per_access / direct_ns_per_access   <<" x direct";
      cout << endl;
      cout.flags( old_flags );
      cout.precision( old_precision );
    }

  void reportHeading( const string& heading, size_t accesses )
    {
      cout <<"\n"<< heading <<" ("<< accesses <<" accesses per pass)"<< endl;
    }

} // anonymous namespace



VariableStorageSpeed_Test::VariableStorageSpeed_Test( bool large_model )
  : large_model_( large_model ),
    model_name_( large_model ? "berea_sub100_quadra_linearized" : "HeuristicModel1coarse" ),
    repetitions_( large_model ? 5U : 15U )
  {}



void VariableStorageSpeed_Test::run()
  {
    cout <<"\nVariableStorageSpeed_Test::run: model '"<< model_name_ <<"', median of "<< repetitions_
         <<" timed passes after one warm-up pass; times are per variable access."<< endl;

    // the comparison of model construction from ANSYS files with reading CSMP binaries is only made for the
    // small model: it writes the binary file set to disk and has no bearing on the variable access timings
    if ( !large_model_ ) {
        double ansys_build_time{0.}, native_build_time{0.};
        {
          const auto t0 = chrono::steady_clock::now();
          ANSYS_Model3D ansys_model( model_name_, model_name_, "VariablesTutorial.txt", true );
          ansys_build_time = chrono::duration<double,milli>( chrono::steady_clock::now() - t0 ).count();
          ansys_model.OutputToBinaryFile( model_name_ );
        }
        const auto t0 = chrono::steady_clock::now();
        Model<3U> native_model( (string( model_name_ )) );
        native_build_time = chrono::duration<double,milli>( chrono::steady_clock::now() - t0 ).count();
        cout <<"\nVariableStorageSpeed_Test::run: model construction from ANSYS files took "<< ansys_build_time
             <<" ms, from CSMP binary files "<< native_build_time <<" ms."<< endl;
      }

    ANSYS_Model3D model( model_name_, model_name_, "VariablesTutorial.txt", true );
    model.InputPropertyValue( "nodal scalar",   makeScalar( PLAIN, 1. ) );
    model.InputPropertyValue( "element scalar", makeScalar( PLAIN, 1. ) );

    NodalScalarReadWriteStatus( model );
    ElementScalarReadWriteStatus( model );
    ScalarReadWriteWithSmallDataset();
    TensorReadWithINDEXvsIndex( model );
    TestReadingArrayVariableVersusVector( model );
    IntegrationPointReadWriteStatus( model );

  } // end run



/*
   Nodal scalars: Store(), Read() and Status() via Index and INDEX keys against a std::vector<ScalarVariable> and
   against the x-coordinate, which is stored directly on the Node object and accessed with Node::x() and
   Node::x( double ) without any index arithmetic
*/
void VariableStorageSpeed_Test::NodalScalarReadWriteStatus( Model<3U>& model )
  {
    Region<3U>&   subdomain   = model.Region("Model");
    const auto    nodes_begin = subdomain.NodesBegin();
    const auto    nodes_end   = subdomain.NodesEnd();
    const size_t  n           = static_cast<size_t>( distance( nodes_begin, nodes_end ) );
    const Index               nKeyI( model.Database().StorageKey("nodal scalar") );
    const INDEX<SCALAR,NODE>  nKeyT( model.Database().StorageKey("nodal scalar") );

    reportHeading( "Nodal scalar variables", n );

    // baseline: std::vector of ScalarVariable
    vector<ScalarVariable>  baseline( n, makeScalar( PLAIN, 0. ) );
    double sum{0.};
    const double t_write = medianNanosecondsPerAccess( [&]() {
         for ( size_t i{0U}; i<n; ++i ) baseline[i] = makeScalar( PLAIN, static_cast<double>(i) ); }, n, repetitions_ );
    const double t_read = medianNanosecondsPerAccess( [&]() {
         for ( const auto& sv : baseline ) sum += sv(); }, n, repetitions_ );
    size_t plain_count{0U};
    const double t_flag = medianNanosecondsPerAccess( [&]() {
         for ( const auto& sv : baseline ) plain_count += ( sv.Flag() == PLAIN ); }, n, repetitions_ );
    reportTiming( "baseline: writing std::vector<ScalarVariable>", t_write, 0. );
    reportTiming( "baseline: reading std::vector<ScalarVariable>", t_read, 0. );
    reportTiming( "baseline: reading flags of std::vector<ScalarVariable>", t_flag, 0. );

    // direct: the x-coordinate stored on the Node; the coordinates are restored afterwards
    vector<double> x_saved; x_saved.reserve( n );
    for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) x_saved.push_back( (*nit)->x() );
    const double t_direct_write = medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) (*nit)->x( v++ ); }, n, repetitions_ );
    const double t_direct_read = medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) sum += (*nit)->x(); }, n, repetitions_ );
    double direct_sum{0.};
    for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) direct_sum += (*nit)->x();
    { size_t i{0U}; for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) (*nit)->x( x_saved[i++] ); }
    reportTiming( "direct: Node::x( double ) on the Node object", t_direct_write, t_write );
    reportTiming( "direct: Node::x() on the Node object", t_direct_read, t_read );

    // Store()
    reportTiming( "Store() via Index", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) (*nit)->Store( nKeyI, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write, t_direct_write );
    reportTiming( "Store() via INDEX<SCALAR,NODE>", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) (*nit)->Store( nKeyT, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write, t_direct_write );

    // Read()
    reportTiming( "Read() value via Index", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) sum += (*nit)->Read( nKeyI ); }, n, repetitions_ ), t_read, t_direct_read );
    reportTiming( "Read() value via INDEX<SCALAR,NODE>", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) sum += (*nit)->Read( nKeyT ); }, n, repetitions_ ), t_read, t_direct_read );

    // Status()
    reportTiming( "Status() via Index", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) plain_count += ( (*nit)->Status( nKeyI ) == PLAIN ); }, n, repetitions_ ), t_flag );
    reportTiming( "Status() via INDEX<SCALAR,NODE>", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) plain_count += ( (*nit)->Status( nKeyT ) == PLAIN ); }, n, repetitions_ ), t_flag );

    // the last Store() and the last direct write both wrote 0, 1, 2, ... in node order
    const double expected = 0.5 * static_cast<double>(n) * static_cast<double>(n - 1U);
    double check_sum{0.};
    for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) check_sum += (*nit)->Read( nKeyI );
    _test( check_sum == expected );
    _test( direct_sum == expected );
    bool restored{true};
    { size_t i{0U}; for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) restored = restored && (*nit)->x() == x_saved[i++]; }
    _test( restored );
    _test( plain_count > 0U );
    if ( sum < 0. ) cout << sum << endl;

  } // end NodalScalarReadWriteStatus



/*
   Element scalars: Store(), Read() and Status() via Index and INDEX keys against a std::vector<ScalarVariable> of
   the same length; 'VariablesTutorial.txt' places 5 variables on each element (one of them an array of 15 entries)
*/
void VariableStorageSpeed_Test::ElementScalarReadWriteStatus( Model<3U>& model )
  {
    Region<3U>&       subdomain = model.Region("Model");
    const auto&       cells     = subdomain.CellVector();
    const size_t      n         = cells.size();
    const Index                   eKeyI( model.Database().StorageKey("element scalar") );
    const INDEX<SCALAR,ELEMENT>   eKeyT( model.Database().StorageKey("element scalar") );

    reportHeading( "Element scalar variables", n );

    // baseline: std::vector of ScalarVariable, i.e. contiguous value-flag pairs without any index arithmetic
    vector<ScalarVariable>  baseline( n, makeScalar( PLAIN, 0. ) );
    double sum{0.};
    const double t_write = medianNanosecondsPerAccess( [&]() {
         for ( size_t i{0U}; i<n; ++i ) baseline[i] = makeScalar( PLAIN, static_cast<double>(i) ); }, n, repetitions_ );
    const double t_read = medianNanosecondsPerAccess( [&]() {
         for ( const auto& sv : baseline ) sum += sv(); }, n, repetitions_ );
    size_t plain_count{0U};
    const double t_flag = medianNanosecondsPerAccess( [&]() {
         for ( const auto& sv : baseline ) plain_count += ( sv.Flag() == PLAIN ); }, n, repetitions_ );
    reportTiming( "baseline: writing std::vector<ScalarVariable>", t_write, 0. );
    reportTiming( "baseline: reading std::vector<ScalarVariable>", t_read, 0. );
    reportTiming( "baseline: reading flags of std::vector<ScalarVariable>", t_flag, 0. );

    // direct: the on-the-fly number stored on the Element object (a size_t, the only per-element number the Element
    // stores itself), accessed with Element::Idx() and Element::Idx( size_t ); restored afterwards
    vector<size_t> idx_saved; idx_saved.reserve( n );
    for ( const auto* e : cells ) idx_saved.push_back( e->Idx() );
    const double t_direct_write = medianNanosecondsPerAccess( [&]() {
         size_t v{0U};
         for ( const auto* e : cells ) e->Idx( v++ ); }, n, repetitions_ );
    const double t_direct_read = medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) sum += static_cast<double>( e->Idx() ); }, n, repetitions_ );
    size_t direct_sum{0U};
    for ( const auto* e : cells ) direct_sum += e->Idx();
    { size_t i{0U}; for ( const auto* e : cells ) e->Idx( idx_saved[i++] ); }
    reportTiming( "direct: Element::Idx( size_t ) on the Element object", t_direct_write, t_write );
    reportTiming( "direct: Element::Idx() on the Element object", t_direct_read, t_read );
    _test( direct_sum == n * (n - 1U) / 2U );

    // Store()
    reportTiming( "Store() via Index (range loop)", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto* e : cells ) e->Store( eKeyI, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write, t_direct_write );
    reportTiming( "Store() via Index (iterator loop)", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         const auto cells_end = subdomain.CellsEnd();
         for ( auto it = subdomain.CellsBegin(); it != cells_end; ++it ) (*it)->Store( eKeyI, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write, t_direct_write );
    reportTiming( "Store() via Index incl. StorageKey() and Region() lookup per pass", medianNanosecondsPerAccess( [&]() {
         const Index key( model.Database().StorageKey("element scalar") );
         double v{0.};
         for ( auto* e : model.Region("Model").CellVector() ) e->Store( key, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write, t_direct_write );
    reportTiming( "Store() via INDEX<SCALAR,ELEMENT>", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto* e : cells ) e->Store( eKeyT, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write, t_direct_write );

    // Read()
    reportTiming( "Read() value via Index", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) sum += e->Read( eKeyI ); }, n, repetitions_ ), t_read, t_direct_read );
    reportTiming( "Read() value via INDEX<SCALAR,ELEMENT>", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) sum += e->Read( eKeyT ); }, n, repetitions_ ), t_read, t_direct_read );
    ScalarVariable sv;
    reportTiming( "Read() ScalarVariable via Index", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) { e->Read( eKeyI, sv ); sum += sv(); } }, n, repetitions_ ), t_read, t_direct_read );
    reportTiming( "Read() ScalarVariable via INDEX<SCALAR,ELEMENT>", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) { e->Read( eKeyT, sv ); sum += sv(); } }, n, repetitions_ ), t_read, t_direct_read );

    // Status()
    reportTiming( "Status() via Index", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) plain_count += ( e->Status( eKeyI ) == PLAIN ); }, n, repetitions_ ), t_flag );
    reportTiming( "Status() via INDEX<SCALAR,ELEMENT>", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) plain_count += ( e->Status( eKeyT ) == PLAIN ); }, n, repetitions_ ), t_flag );

    // the last Store() wrote 0, 1, 2, ... in cell order: checks that reading back is correct and keeps the loops alive
    double check_sum{0.};
    for ( const auto* e : cells ) check_sum += e->Read( eKeyI );
    _test( check_sum == 0.5 * static_cast<double>(n) * static_cast<double>(n - 1U) );
    _test( plain_count > 0U );
    if ( sum < 0. ) cout << sum << endl;

  } // end ElementScalarReadWriteStatus



/*
   Repeats the element scalar timings with a minimal variable set (two element scalars instead of five element
   variables) to show how the access cost depends on the size of the local variable storage
*/
void VariableStorageSpeed_Test::ScalarReadWriteWithSmallDataset()
  {
    ANSYS_Model3D model( model_name_, model_name_, "Minimum-variables.txt", true );
    model.InputPropertyValue( "permeability", makeScalar( PLAIN, 1.0e-12 ) );

    const auto&                   cells = model.Region("Model").CellVector();
    const size_t                  n     = cells.size();
    const Index                   eKeyI( model.Database().StorageKey("permeability") );
    const INDEX<SCALAR,ELEMENT>   eKeyT( model.Database().StorageKey("permeability") );

    reportHeading( "Element scalar variables, minimal variable set (Minimum-variables.txt)", n );

    vector<ScalarVariable>  baseline( n, makeScalar( PLAIN, 0. ) );
    double sum{0.};
    const double t_write = medianNanosecondsPerAccess( [&]() {
         for ( size_t i{0U}; i<n; ++i ) baseline[i] = makeScalar( PLAIN, static_cast<double>(i) ); }, n, repetitions_ );
    const double t_read = medianNanosecondsPerAccess( [&]() {
         for ( const auto& sv : baseline ) sum += sv(); }, n, repetitions_ );
    reportTiming( "baseline: writing std::vector<ScalarVariable>", t_write, 0. );
    reportTiming( "baseline: reading std::vector<ScalarVariable>", t_read, 0. );

    reportTiming( "Store() via Index", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto* e : cells ) e->Store( eKeyI, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write );
    reportTiming( "Store() via INDEX<SCALAR,ELEMENT>", medianNanosecondsPerAccess( [&]() {
         double v{0.};
         for ( auto* e : cells ) e->Store( eKeyT, makeScalar( PLAIN, v++ ) ); }, n, repetitions_ ), t_write );
    reportTiming( "Read() value via Index", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) sum += e->Read( eKeyI ); }, n, repetitions_ ), t_read );
    reportTiming( "Read() value via INDEX<SCALAR,ELEMENT>", medianNanosecondsPerAccess( [&]() {
         for ( const auto* e : cells ) sum += e->Read( eKeyT ); }, n, repetitions_ ), t_read );

    double check_sum{0.};
    for ( const auto* e : cells ) check_sum += e->Read( eKeyT );
    _test( check_sum == 0.5 * static_cast<double>(n) * static_cast<double>(n - 1U) );
    if ( sum < 0. ) cout << sum << endl;

  } // end ScalarReadWriteWithSmallDataset



/*
   Nodal tensors: read, multiply with a constant tensor and store, via Index and INDEX keys (both for reading and
   storing) against the same operation on a std::vector<TensorVariable<3U>>
*/
void VariableStorageSpeed_Test::TensorReadWithINDEXvsIndex( Model<3U>& model )
  {
    Region<3U>&   subdomain = model.Region("Model");
    const auto    nodes_begin = subdomain.NodesBegin();
    const auto    nodes_end   = subdomain.NodesEnd();
    const size_t  n = static_cast<size_t>( distance( nodes_begin, nodes_end ) );

    const TensorVariable<3U> ts1( ANY,ANY,ANY, 1.,0.,0., 0.,2.,0., 0.,0.,3. );
    const TensorVariable<3U> ts2( ANY,ANY,ANY, 1.,0.,0., 0.,1.,0., 0.,0.,1. ); // identity: values stay bounded over all passes
    model.InputPropertyValue( "nodal tensor", ts1 );
    const Index             nKeyI( model.Database().StorageKey("nodal tensor") );
    const INDEX<TENSOR,NODE> nKeyT( model.Database().StorageKey("nodal tensor") );

    reportHeading( "Nodal tensor variables: read, multiply, store", n );

    vector<TensorVariable<3U>>  baseline( n, ts1 );
    const double t_base = medianNanosecondsPerAccess( [&]() {
         for ( auto& t : baseline ) t *= ts2; }, n, repetitions_ );
    reportTiming( "baseline: std::vector<TensorVariable<3U>>", t_base, 0. );

    TensorVariable<3U> ts;
    reportTiming( "Read() and Store() via Index", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) {
              (*nit)->Read( nKeyI, ts );
              ts *= ts2;
              (*nit)->Store( nKeyI, ts );
           } }, n, repetitions_ ), t_base );
    reportTiming( "Read() and Store() via INDEX<TENSOR,NODE>", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) {
              (*nit)->Read( nKeyT, ts );
              ts *= ts2;
              (*nit)->Store( nKeyT, ts );
           } }, n, repetitions_ ), t_base );

    double check_sum{0.}, base_sum{0.};
    for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) { (*nit)->Read( nKeyT, ts ); check_sum += ts(2,2); }
    for ( const auto& t : baseline ) base_sum += t(2,2);
    _test( check_sum == base_sum );

  } // end TensorReadWithINDEXvsIndex



/*
   Nodal arrays of 30 entries: whole-array Read() and Store() via Index and INDEX, entry-by-entry access, and a
   std::vector<ArrayVariable> baseline
*/
void VariableStorageSpeed_Test::TestReadingArrayVariableVersusVector( Model<3U>& model )
  {
    Region<3U>&   subdomain = model.Region("Model");
    const auto    nodes_begin = subdomain.NodesBegin();
    const auto    nodes_end   = subdomain.NodesEnd();
    const size_t  n = static_cast<size_t>( distance( nodes_begin, nodes_end ) );

    constexpr uint32_t array_size{30U}; // fixed in the variables file
    ArrayVariable array( array_size ), ary;
    for ( uint32_t i{0U}; i<array_size; ++i ) array(i) = static_cast<double>(i);
    ary = array;
    model.InputPropertyValue( "nodal array", array );
    const Index             nKeyI( model.Database().StorageKey("nodal array") );
    const INDEX<ARRAY,NODE> nKeyT( model.Database().StorageKey("nodal array") );

    reportHeading( "Nodal array variables (30 entries): read and store the whole array", n );

    vector<ArrayVariable>  baseline( n, array );
    const double t_base = medianNanosecondsPerAccess( [&]() {
         for ( auto& a : baseline ) { ary = a; ary(0) += 1.; a = ary; } }, n, repetitions_ );
    reportTiming( "baseline: std::vector<ArrayVariable>", t_base, 0. );

    reportTiming( "Read() and Store() via Index", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) {
              (*nit)->Read( nKeyI, ary );
              ary(0) += 1.;
              (*nit)->Store( nKeyI, ary );
           } }, n, repetitions_ ), t_base );
    reportTiming( "Read() and Store() via INDEX<ARRAY,NODE>", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit ) {
              (*nit)->Read( nKeyT, ary );
              ary(0) += 1.;
              (*nit)->Store( nKeyT, ary );
           } }, n, repetitions_ ), t_base );
    reportTiming( "ReadArrayEntry() and StoreArrayEntry() of all 30 entries via Index", medianNanosecondsPerAccess( [&]() {
         for ( auto nit = nodes_begin; nit != nodes_end; ++nit )
              for ( uint32_t i{0U}; i<nKeyI.dataDepth; ++i ) {
                   const double entry = (*nit)->ReadArrayEntry( nKeyI, i );
                   (*nit)->StoreArrayEntry( nKeyI, entry + ( i == 0U ? 1. : 0. ), i );
                } }, n, repetitions_ ), t_base );

    // every pass added 1 to entry 0 only: entries 1..29 must be unchanged
    bool unchanged{true};
    for ( auto nit = nodes_begin; nit != nodes_end; ++nit )
         for ( uint32_t i{1U}; i<array_size; ++i ) unchanged = unchanged && (*nit)->ReadArrayEntry( nKeyI, i ) == static_cast<double>(i);
    _test( unchanged );

  } // end TestReadingArrayVariableVersusVector



/*
   Variables on integration points: element (finite-element) integration points, finite-volume sector integration
   points and finite-volume facet integration points. For each placement, scalar and vector variables (and a tensor on
   the element integration points) are stored, read and their flags queried via Index and INDEX keys, against
   std::vector baselines that hold one variable per integration point of the region.
*/
void VariableStorageSpeed_Test::IntegrationPointReadWriteStatus( Model<3U>& model )
  {
    // sector and facet integration points only exist once the finite-volume stencils are assigned to the elements;
    // this also resizes the element storage for the sector/facet variables of the variables file
    model.InstantiateFiniteVolumes();

    // created after the stencils so that their storage is sized for the sector and facet integration points;
    // removed again when the handles go out of scope
    PropertyHandle<3U>  ip_scalar(     model, "benchmark ip scalar",     SCALAR, ELEMENT_INTEGRATION_POINT );
    PropertyHandle<3U>  ip_vector(     model, "benchmark ip vector",     VECTOR, ELEMENT_INTEGRATION_POINT );
    PropertyHandle<3U>  ip_tensor(     model, "benchmark ip tensor",     TENSOR, ELEMENT_INTEGRATION_POINT );
    PropertyHandle<3U>  sector_scalar( model, "benchmark sector scalar", SCALAR, SECTOR_INTEGRATION_POINT );
    PropertyHandle<3U>  sector_vector( model, "benchmark sector vector", VECTOR, SECTOR_INTEGRATION_POINT );
    PropertyHandle<3U>  facet_scalar(  model, "benchmark facet scalar",  SCALAR, FACET_INTEGRATION_POINT );
    PropertyHandle<3U>  facet_vector(  model, "benchmark facet vector",  VECTOR, FACET_INTEGRATION_POINT );

    const auto& cells = model.Region("Model").CellVector();

    size_t n_ip{0U}, n_sector_ip{0U}, n_facet_ip{0U};
    for ( const auto* e : cells ) {
         n_ip        += e->IntegrationPoints();
         n_sector_ip += static_cast<size_t>( e->Sectors() ) * e->IntegrationPointsPerSector();
         n_facet_ip  += static_cast<size_t>( e->Facets() )  * e->IntegrationPointsPerFacet();
      }

    double sum{0.};
    size_t plain_count{0U};
    const VectorVariable<3U> vc0( PLAIN,PLAIN,PLAIN, 1.,2.,3. );
    const TensorVariable<3U> ts0( PLAIN,PLAIN,PLAIN, 1.,0.,0., 0.,2.,0., 0.,0.,3. );

    // ---------------------------------------------------------------------------------------------------------------
    // element integration points: Read( ip, key ), Store( ip, key ), Status( ip, key )
    // ---------------------------------------------------------------------------------------------------------------
    {
      const Index                                       sKeyI( ip_scalar.Key() );
      const INDEX<SCALAR,ELEMENT_INTEGRATION_POINT>     sKeyT( model.Database().StorageKey("benchmark ip scalar") );
      const Index                                       vKeyI( ip_vector.Key() );
      const INDEX<VECTOR,ELEMENT_INTEGRATION_POINT>     vKeyT( model.Database().StorageKey("benchmark ip vector") );
      const Index                                       tKeyI( ip_tensor.Key() );
      const INDEX<TENSOR,ELEMENT_INTEGRATION_POINT>     tKeyT( model.Database().StorageKey("benchmark ip tensor") );

      reportHeading( "Element integration point variables", n_ip );

      // scalars
      vector<ScalarVariable> sbase( n_ip, makeScalar( PLAIN, 0. ) );
      const double ts_write = medianNanosecondsPerAccess( [&]() {
           for ( size_t i{0U}; i<n_ip; ++i ) sbase[i] = makeScalar( PLAIN, static_cast<double>(i) ); }, n_ip, repetitions_ );
      const double ts_read = medianNanosecondsPerAccess( [&]() {
           for ( const auto& s : sbase ) sum += s(); }, n_ip, repetitions_ );
      const double ts_flag = medianNanosecondsPerAccess( [&]() {
           for ( const auto& s : sbase ) plain_count += ( s.Flag() == PLAIN ); }, n_ip, repetitions_ );
      reportTiming( "baseline: writing std::vector<ScalarVariable>", ts_write, 0. );
      reportTiming( "baseline: reading std::vector<ScalarVariable>", ts_read, 0. );
      reportTiming( "baseline: reading flags of std::vector<ScalarVariable>", ts_flag, 0. );

      // direct: elements store nothing per integration point themselves; the closest equivalent is a std::vector<double>
      // owned by each element and addressed by the integration point number only (here held alongside the cells)
      vector<vector<double>> per_element( cells.size() );
      for ( size_t k{0U}; k<cells.size(); ++k ) per_element[k].assign( cells[k]->IntegrationPoints(), 0. );
      const double ts_direct_write = medianNanosecondsPerAccess( [&]() {
           double v{0.};
           for ( size_t k{0U}; k<cells.size(); ++k ) {
                auto& values = per_element[k];
                for ( uint32_t ip{0U}; ip<cells[k]->IntegrationPoints(); ++ip ) values[ip] = v++;
             } }, n_ip, repetitions_ );
      const double ts_direct_read = medianNanosecondsPerAccess( [&]() {
           for ( size_t k{0U}; k<cells.size(); ++k ) {
                const auto& values = per_element[k];
                for ( uint32_t ip{0U}; ip<cells[k]->IntegrationPoints(); ++ip ) sum += values[ip];
             } }, n_ip, repetitions_ );
      reportTiming( "direct: writing a per-element std::vector<double>", ts_direct_write, ts_write );
      reportTiming( "direct: reading a per-element std::vector<double>", ts_direct_read, ts_read );

      reportTiming( "scalar Store() via Index", medianNanosecondsPerAccess( [&]() {
           double v{0.};
           for ( auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) e->Store( ip, sKeyI, makeScalar( PLAIN, v++ ) ); }, n_ip, repetitions_ ), ts_write, ts_direct_write );
      reportTiming( "scalar Store() via INDEX", medianNanosecondsPerAccess( [&]() {
           double v{0.};
           for ( auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) e->Store( ip, sKeyT, makeScalar( PLAIN, v++ ) ); }, n_ip, repetitions_ ), ts_write, ts_direct_write );
      reportTiming( "scalar Read() value via Index", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) sum += e->Read( ip, sKeyI ); }, n_ip, repetitions_ ), ts_read, ts_direct_read );
      reportTiming( "scalar Read() value via INDEX", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) sum += e->Read( ip, sKeyT ); }, n_ip, repetitions_ ), ts_read, ts_direct_read );
      reportTiming( "scalar Status() via Index", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) plain_count += ( e->Status( ip, sKeyI ) == PLAIN ); }, n_ip, repetitions_ ), ts_flag );
      reportTiming( "scalar Status() via INDEX", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) plain_count += ( e->Status( ip, sKeyT ) == PLAIN ); }, n_ip, repetitions_ ), ts_flag );

      double check_sum{0.};
      for ( const auto* e : cells )
           for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) check_sum += e->Read( ip, sKeyT );
      _test( check_sum == 0.5 * static_cast<double>(n_ip) * static_cast<double>(n_ip - 1U) );

      // vectors
      vector<VectorVariable<3U>> vbase( n_ip, vc0 );
      const double tv_write = medianNanosecondsPerAccess( [&]() {
           for ( size_t i{0U}; i<n_ip; ++i ) { vbase[i] = vc0; vbase[i](0) = static_cast<double>(i); } }, n_ip, repetitions_ );
      const double tv_read = medianNanosecondsPerAccess( [&]() {
           for ( const auto& v : vbase ) sum += v(0) + v(1) + v(2); }, n_ip, repetitions_ );
      reportTiming( "baseline: writing std::vector<VectorVariable<3U>>", tv_write, 0. );
      reportTiming( "baseline: reading std::vector<VectorVariable<3U>>", tv_read, 0. );

      VectorVariable<3U> vc( vc0 );
      reportTiming( "vector Store() via Index", medianNanosecondsPerAccess( [&]() {
           double v{0.};
           for ( auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { vc(0) = v++; e->Store( ip, vKeyI, vc ); } }, n_ip, repetitions_ ), tv_write );
      reportTiming( "vector Store() via INDEX", medianNanosecondsPerAccess( [&]() {
           double v{0.};
           for ( auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { vc(0) = v++; e->Store( ip, vKeyT, vc ); } }, n_ip, repetitions_ ), tv_write );
      reportTiming( "vector Read() via Index", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { e->Read( ip, vKeyI, vc ); sum += vc(0) + vc(1) + vc(2); } }, n_ip, repetitions_ ), tv_read );
      reportTiming( "vector Read() via INDEX", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { e->Read( ip, vKeyT, vc ); sum += vc(0) + vc(1) + vc(2); } }, n_ip, repetitions_ ), tv_read );
      reportTiming( "vector Status( component ) via Index", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) plain_count += ( e->Status( ip, vKeyI, 1U ) == PLAIN ); }, n_ip, repetitions_ ), ts_flag );
      reportTiming( "vector Status( component ) via INDEX", medianNanosecondsPerAccess( [&]() {
           for ( const auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) plain_count += ( e->Status( ip, vKeyT, 1U ) == PLAIN ); }, n_ip, repetitions_ ), ts_flag );

      // tensors: read, multiply, store
      const TensorVariable<3U> identity( ANY,ANY,ANY, 1.,0.,0., 0.,1.,0., 0.,0.,1. );
      vector<TensorVariable<3U>> tbase( n_ip, ts0 );
      for ( auto* e : cells )
           for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) e->Store( ip, tKeyI, ts0 );
      const double tt_base = medianNanosecondsPerAccess( [&]() {
           for ( auto& t : tbase ) t *= identity; }, n_ip, repetitions_ );
      reportTiming( "baseline: read, multiply, store std::vector<TensorVariable<3U>>", tt_base, 0. );
      TensorVariable<3U> ts;
      reportTiming( "tensor Read(), multiply, Store() via Index", medianNanosecondsPerAccess( [&]() {
           for ( auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { e->Read( ip, tKeyI, ts ); ts *= identity; e->Store( ip, tKeyI, ts ); } }, n_ip, repetitions_ ), tt_base );
      reportTiming( "tensor Read(), multiply, Store() via INDEX", medianNanosecondsPerAccess( [&]() {
           for ( auto* e : cells )
                for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { e->Read( ip, tKeyT, ts ); ts *= identity; e->Store( ip, tKeyT, ts ); } }, n_ip, repetitions_ ), tt_base );

      double tensor_sum{0.};
      for ( const auto* e : cells )
           for ( uint32_t ip{0U}; ip<e->IntegrationPoints(); ++ip ) { e->Read( ip, tKeyT, ts ); tensor_sum += ts(2,2); }
      _test( tensor_sum == 3. * static_cast<double>(n_ip) );
      for ( const auto& t : tbase ) sum += t(2,2);
    }

    // ---------------------------------------------------------------------------------------------------------------
    // finite-volume sector and facet integration points: Read( sector_or_facet, ip, key ) etc.
    // ---------------------------------------------------------------------------------------------------------------
    // the same cases for both placements; 'count' and 'per' give the sectors (facets) of an element and their
    // integration points
    auto finiteVolumeIntegrationPoints = [&]( const string& heading, size_t n_fvip,
                                              const Index& sKeyI, const auto& sKeyT, const Index& vKeyI, const auto& vKeyT,
                                              auto count, auto per )
      {
        reportHeading( heading, n_fvip );

        vector<ScalarVariable> sbase( n_fvip, makeScalar( PLAIN, 0. ) );
        const double ts_write = medianNanosecondsPerAccess( [&]() {
             for ( size_t i{0U}; i<n_fvip; ++i ) sbase[i] = makeScalar( PLAIN, static_cast<double>(i) ); }, n_fvip, repetitions_ );
        const double ts_read = medianNanosecondsPerAccess( [&]() {
             for ( const auto& s : sbase ) sum += s(); }, n_fvip, repetitions_ );
        const double ts_flag = medianNanosecondsPerAccess( [&]() {
             for ( const auto& s : sbase ) plain_count += ( s.Flag() == PLAIN ); }, n_fvip, repetitions_ );
        reportTiming( "baseline: writing std::vector<ScalarVariable>", ts_write, 0. );
        reportTiming( "baseline: reading std::vector<ScalarVariable>", ts_read, 0. );
        reportTiming( "baseline: reading flags of std::vector<ScalarVariable>", ts_flag, 0. );

        // direct: a std::vector<double> per element, addressed by sector (facet) and integration point number only
        vector<vector<double>> per_element( cells.size() );
        for ( size_t k{0U}; k<cells.size(); ++k ) per_element[k].assign( static_cast<size_t>( count(cells[k]) ) * per(cells[k]), 0. );
        const double ts_direct_write = medianNanosecondsPerAccess( [&]() {
             double v{0.};
             for ( size_t k{0U}; k<cells.size(); ++k ) {
                  auto& values = per_element[k];
                  const uint32_t n_per = per(cells[k]);
                  for ( uint32_t s{0U}; s<count(cells[k]); ++s )
                       for ( uint32_t ip{0U}; ip<n_per; ++ip ) values[s*n_per + ip] = v++;
               } }, n_fvip, repetitions_ );
        const double ts_direct_read = medianNanosecondsPerAccess( [&]() {
             for ( size_t k{0U}; k<cells.size(); ++k ) {
                  const auto& values = per_element[k];
                  const uint32_t n_per = per(cells[k]);
                  for ( uint32_t s{0U}; s<count(cells[k]); ++s )
                       for ( uint32_t ip{0U}; ip<n_per; ++ip ) sum += values[s*n_per + ip];
               } }, n_fvip, repetitions_ );
        reportTiming( "direct: writing a per-element std::vector<double>", ts_direct_write, ts_write );
        reportTiming( "direct: reading a per-element std::vector<double>", ts_direct_read, ts_read );

        reportTiming( "scalar Store() via Index", medianNanosecondsPerAccess( [&]() {
             double v{0.};
             for ( auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) e->Store( s, ip, sKeyI, makeScalar( PLAIN, v++ ) ); }, n_fvip, repetitions_ ), ts_write, ts_direct_write );
        reportTiming( "scalar Store() via INDEX", medianNanosecondsPerAccess( [&]() {
             double v{0.};
             for ( auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) e->Store( s, ip, sKeyT, makeScalar( PLAIN, v++ ) ); }, n_fvip, repetitions_ ), ts_write, ts_direct_write );
        reportTiming( "scalar Read() value via Index", medianNanosecondsPerAccess( [&]() {
             for ( const auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) sum += e->Read( s, ip, sKeyI ); }, n_fvip, repetitions_ ), ts_read, ts_direct_read );
        reportTiming( "scalar Read() value via INDEX", medianNanosecondsPerAccess( [&]() {
             for ( const auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) sum += e->Read( s, ip, sKeyT ); }, n_fvip, repetitions_ ), ts_read, ts_direct_read );
        reportTiming( "scalar Status() via Index", medianNanosecondsPerAccess( [&]() {
             for ( const auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) plain_count += ( e->Status( s, ip, sKeyI ) == PLAIN ); }, n_fvip, repetitions_ ), ts_flag );
        reportTiming( "scalar Status() via INDEX", medianNanosecondsPerAccess( [&]() {
             for ( const auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) plain_count += ( e->Status( s, ip, sKeyT ) == PLAIN ); }, n_fvip, repetitions_ ), ts_flag );

        // the last Store() wrote 0, 1, 2, ...: reading back via Index and INDEX must agree with what was written
        double check_index{0.}, check_INDEX{0.};
        for ( const auto* e : cells )
             for ( uint32_t s{0U}; s<count(e); ++s )
                  for ( uint32_t ip{0U}; ip<per(e); ++ip ) { check_index += e->Read( s, ip, sKeyI ); check_INDEX += e->Read( s, ip, sKeyT ); }
        _test( check_index == 0.5 * static_cast<double>(n_fvip) * static_cast<double>(n_fvip - 1U) );
        _test( check_INDEX == check_index );

        vector<VectorVariable<3U>> vbase( n_fvip, vc0 );
        const double tv_write = medianNanosecondsPerAccess( [&]() {
             for ( size_t i{0U}; i<n_fvip; ++i ) { vbase[i] = vc0; vbase[i](0) = static_cast<double>(i); } }, n_fvip, repetitions_ );
        const double tv_read = medianNanosecondsPerAccess( [&]() {
             for ( const auto& v : vbase ) sum += v(0) + v(1) + v(2); }, n_fvip, repetitions_ );
        reportTiming( "baseline: writing std::vector<VectorVariable<3U>>", tv_write, 0. );
        reportTiming( "baseline: reading std::vector<VectorVariable<3U>>", tv_read, 0. );

        VectorVariable<3U> vc( vc0 );
        reportTiming( "vector Store() via Index", medianNanosecondsPerAccess( [&]() {
             double v{0.};
             for ( auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) { vc(0) = v++; e->Store( s, ip, vKeyI, vc ); } }, n_fvip, repetitions_ ), tv_write );
        reportTiming( "vector Store() via INDEX", medianNanosecondsPerAccess( [&]() {
             double v{0.};
             for ( auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) { vc(0) = v++; e->Store( s, ip, vKeyT, vc ); } }, n_fvip, repetitions_ ), tv_write );
        reportTiming( "vector Read() via Index", medianNanosecondsPerAccess( [&]() {
             for ( const auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) { e->Read( s, ip, vKeyI, vc ); sum += vc(0) + vc(1) + vc(2); } }, n_fvip, repetitions_ ), tv_read );
        reportTiming( "vector Read() via INDEX", medianNanosecondsPerAccess( [&]() {
             for ( const auto* e : cells )
                  for ( uint32_t s{0U}; s<count(e); ++s )
                       for ( uint32_t ip{0U}; ip<per(e); ++ip ) { e->Read( s, ip, vKeyT, vc ); sum += vc(0) + vc(1) + vc(2); } }, n_fvip, repetitions_ ), tv_read );

        double vector_index{0.}, vector_INDEX{0.};
        for ( const auto* e : cells )
             for ( uint32_t s{0U}; s<count(e); ++s )
                  for ( uint32_t ip{0U}; ip<per(e); ++ip ) {
                       e->Read( s, ip, vKeyI, vc ); vector_index += vc(0);
                       e->Read( s, ip, vKeyT, vc ); vector_INDEX += vc(0);
                    }
        _test( vector_index == 0.5 * static_cast<double>(n_fvip) * static_cast<double>(n_fvip - 1U) );
        _test( vector_INDEX == vector_index );
      };

    finiteVolumeIntegrationPoints( "Finite-volume sector integration point variables", n_sector_ip,
       sector_scalar.Key(), INDEX<SCALAR,SECTOR_INTEGRATION_POINT>( model.Database().StorageKey("benchmark sector scalar") ),
       sector_vector.Key(), INDEX<VECTOR,SECTOR_INTEGRATION_POINT>( model.Database().StorageKey("benchmark sector vector") ),
       []( const Element<3U>* e ) { return e->Sectors(); },
       []( const Element<3U>* e ) { return e->IntegrationPointsPerSector(); } );

    finiteVolumeIntegrationPoints( "Finite-volume facet integration point variables", n_facet_ip,
       facet_scalar.Key(), INDEX<SCALAR,FACET_INTEGRATION_POINT>( model.Database().StorageKey("benchmark facet scalar") ),
       facet_vector.Key(), INDEX<VECTOR,FACET_INTEGRATION_POINT>( model.Database().StorageKey("benchmark facet vector") ),
       []( const Element<3U>* e ) { return e->Facets(); },
       []( const Element<3U>* e ) { return e->IntegrationPointsPerFacet(); } );

    _test( plain_count > 0U );
    if ( sum < 0. ) cout << sum << endl;

  } // end IntegrationPointReadWriteStatus



} // end csmp
