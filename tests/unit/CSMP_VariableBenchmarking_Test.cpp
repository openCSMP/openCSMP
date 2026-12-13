// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only
//
//  CSMP_VariableBenchmarking_Test.cpp
//  CSMP_GitHub_UnitTests
//
//  Created by Stephan Matthai on 1/02/2017.
//
//  Revised: tests fit-for-purposeness of all CSMP variable types
//  for production use on large meshes (1M nodes).
//

#include "CSMP_VariableBenchmarking_Test.h"

#include "ScalarVariable.h"
#include "VectorVariable.h"
#include "TensorVariable.h"
#include "ArrayVariable.h"
#include "FlaggedArrayVariable.h"

using namespace std;

namespace csmp {

void VariableBenchmarking_Test::run()
{
    // ========================================================================
    // SETUP
    // ========================================================================
    
    constexpr size_t    N              = 1'000'000;  ///< representative large mesh node count
    constexpr size_t    N_RUNS         = 5;          ///< median over this many runs
    constexpr double    TARGET_NS_PER_OP = 10.;      ///< target nanoseconds per operation (reported, not asserted)
    constexpr size_t    PAD            = 9U;         ///< padding of the input values so that loops can read values[i+k] without modulo

    cerr << "\nVariableBenchmarking_Test::run: timing CSMP variable types in std::vector containers"
         << "\n  N = " << N << " variables, median of " << N_RUNS << " runs after one warm-up run"
         << "\n  operations slower than " << TARGET_NS_PER_OP << " ns/op are marked SLOW (timings are not test assertions)\n" << endl;

    // Random number generators
    default_random_engine              intgen;
    uniform_int_distribution<>         uniform_int{0, 8};  // 9 VARIABLE_FLAGs
    auto random_flag = [&]() { return static_cast<VARIABLE_FLAG>(uniform_int(intgen)); };

    default_random_engine              doublegen;
    uniform_real_distribution<double>  uniform_double{0., 1.};
    auto random_double = [&]() { return uniform_double(doublegen); };

    // Pre-generate random flags and values to avoid measuring RNG overhead
    vector<VARIABLE_FLAG> flags(N);
    vector<double>        values(N + PAD);
    for ( size_t i{0U}; i < N; ++i ) flags[i] = random_flag();
    for ( auto& v : values ) v = random_double();

    // ========================================================================
    // BENCHMARK HELPER
    // Returns median nanoseconds per operation over N_RUNS timed runs that follow one warm-up run
    // ========================================================================
    
    auto benchmark = [&]( const string& name, auto func ) -> double
    {
        func(); // warm-up
        vector<double> timings(N_RUNS);
        for ( size_t run{0U}; run < N_RUNS; ++run ) {
            const auto t0 = chrono::steady_clock::now();
            func();
            timings[run] = chrono::duration<double,nano>( chrono::steady_clock::now() - t0 ).count();
        }
        sort( timings.begin(), timings.end() );
        const double ns_per_op = timings[N_RUNS/2] / static_cast<double>(N);
        
        const ios_base::fmtflags old_flags{ cerr.flags() };
        const streamsize         old_precision{ cerr.precision() };
        cerr << "  " << left << setw(40) << name
             << setw(8) << right << fixed << setprecision(2) << ns_per_op << " ns/op"
             << ( ns_per_op <= TARGET_NS_PER_OP ? "" : "  SLOW" ) << endl;
        cerr.flags( old_flags );
        cerr.precision( old_precision );
        
        return ns_per_op;
    };

    // Checksum to prevent dead-code elimination by the compiler
    double checksum = 0.0;

    // ========================================================================
    // 1. SCALAR VARIABLE
    // ========================================================================
    
    cerr << "ScalarVariable:" << endl;
    {
        vector<ScalarVariable> scalars(N);
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i )
            scalars[i] = makeScalar( flags[i], values[i] );
        
        benchmark( "assignment (makeScalar)", [&]() {
            for ( size_t i{0U}; i < N; ++i )
                scalars[i] = makeScalar( flags[i], values[i] );
        });
        
        for ( const auto& s : scalars ) checksum += s();
    }

    // ========================================================================
    // 2. VECTOR VARIABLE (2D)
    // ========================================================================
    
    cerr << "\nVectorVariable<2>:" << endl;
    {
        vector<VectorVariable<2>> vecs(N);
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i ) {
            VectorVariable<2> v;
            v(0) = values[i];
            v(1) = values[i+1];
            vecs[i] = v;
        }
        
        benchmark( "component assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i ) {
                vecs[i](0) = values[i];
                vecs[i](1) = values[i+1];
            }
        });
        
        vector<VectorVariable<2>> copies;
        copies.reserve( N );
        benchmark( "copy construction", [&]() {
            copies.clear();
            for ( size_t i{0U}; i < N; ++i ) copies.emplace_back( vecs[i] );
        });
        for ( const auto& c : copies ) checksum += c(0);
        
        for ( const auto& v : vecs ) checksum += v(0) + v(1);
    }

    // ========================================================================
    // 3. VECTOR VARIABLE (3D)
    // ========================================================================
    
    cerr << "\nVectorVariable<3>:" << endl;
    {
        vector<VectorVariable<3>> vecs(N);
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i ) {
            vecs[i](0) = values[i];
            vecs[i](1) = values[i+1];
            vecs[i](2) = values[i+2];
        }
        
        benchmark( "component assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i ) {
                vecs[i](0) = values[i];
                vecs[i](1) = values[i+1];
                vecs[i](2) = values[i+2];
            }
        });
        
        vector<VectorVariable<3>> copies;
        copies.reserve( N );
        benchmark( "copy construction", [&]() {
            copies.clear();
            for ( size_t i{0U}; i < N; ++i ) copies.emplace_back( vecs[i] );
        });
        for ( const auto& c : copies ) checksum += c(0);
        
        for ( const auto& v : vecs ) checksum += v(0) + v(1) + v(2);
    }

    // ========================================================================
    // 4. TENSOR VARIABLE (2D)
    // ========================================================================
    
    cerr << "\nTensorVariable<2>:" << endl;
    {
        vector<TensorVariable<2>> tensors(N);
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i ) {
            tensors[i](0,0) = values[i];
            tensors[i](0,1) = values[i+1];
            tensors[i](1,0) = values[i+2];
            tensors[i](1,1) = values[i+3];
        }
        
        benchmark( "component assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i ) {
                tensors[i](0,0) = values[i];
                tensors[i](0,1) = values[i+1];
                tensors[i](1,0) = values[i+2];
                tensors[i](1,1) = values[i+3];
            }
        });
        
        vector<TensorVariable<2>> copies;
        copies.reserve( N );
        benchmark( "copy construction", [&]() {
            copies.clear();
            for ( size_t i{0U}; i < N; ++i ) copies.emplace_back( tensors[i] );
        });
        for ( const auto& c : copies ) checksum += c(0,0);
        
        for ( const auto& t : tensors ) checksum += t(0,0) + t(1,1);
    }

    // ========================================================================
    // 5. TENSOR VARIABLE (3D)
    // ========================================================================
    
    cerr << "\nTensorVariable<3>:" << endl;
    {
        vector<TensorVariable<3>> tensors(N);
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i )
            for ( uint32_t r{0U}; r < 3U; ++r )
                for ( uint32_t c{0U}; c < 3U; ++c )
                    tensors[i](r,c) = values[i + r*3 + c];
        
        benchmark( "component assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i )
                for ( uint32_t r{0U}; r < 3U; ++r )
                    for ( uint32_t c{0U}; c < 3U; ++c )
                        tensors[i](r,c) = values[i + r*3 + c];
        });
        
        vector<TensorVariable<3>> copies;
        copies.reserve( N );
        benchmark( "copy construction", [&]() {
            copies.clear();
            for ( size_t i{0U}; i < N; ++i ) copies.emplace_back( tensors[i] );
        });
        for ( const auto& c : copies ) checksum += c(0,0);
        
        for ( const auto& t : tensors ) checksum += t(0,0) + t(2,2);
    }

    // ========================================================================
    // 6. ARRAY VARIABLE
    // ========================================================================
    
    cerr << "\nArrayVariable (depth=4):" << endl;
    {
        constexpr uint32_t depth = 4U;
        vector<ArrayVariable> arrays(N, ArrayVariable(depth));
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i )
            for ( uint32_t d{0U}; d < depth; ++d )
                arrays[i](d) = values[i+d];
        
        benchmark( "component assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i )
                for ( uint32_t d{0U}; d < depth; ++d )
                    arrays[i](d) = values[i+d];
        });
        
        vector<ArrayVariable> copies;
        copies.reserve( N );
        benchmark( "copy construction", [&]() {
            copies.clear();
            for ( size_t i{0U}; i < N; ++i ) copies.emplace_back( arrays[i] );
        });
        for ( const auto& c : copies ) checksum += c[0];
        
        for ( const auto& a : arrays ) checksum += a[0];
    }

    // ========================================================================
    // 7. FLAGGED ARRAY VARIABLE
    // ========================================================================
    
    cerr << "\nFlaggedArrayVariable (depth=4):" << endl;
    {
        constexpr uint32_t depth = 4U;
        vector<FlaggedArrayVariable> farrays(N, FlaggedArrayVariable(depth));
        
        // Warm-up
        for ( size_t i{0U}; i < N; ++i )
            for ( uint32_t d{0U}; d < depth; ++d )
                farrays[i](d) = values[i+d];
        
        benchmark( "component assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i )
                for ( uint32_t d{0U}; d < depth; ++d )
                    farrays[i](d) = values[i+d];
        });
        
        benchmark( "flag assignment", [&]() {
            for ( size_t i{0U}; i < N; ++i )
                for ( uint32_t d{0U}; d < depth; ++d )
                    farrays[i].Flag( d, flags[i] );
        });
        
        vector<FlaggedArrayVariable> copies;
        copies.reserve( N );
        benchmark( "copy construction", [&]() {
            copies.clear();
            for ( size_t i{0U}; i < N; ++i ) copies.emplace_back( farrays[i] );
        });
        for ( const auto& c : copies ) checksum += c[0];
        
        for ( const auto& fa : farrays ) checksum += fa[0];
    }

    // Prevent dead-code elimination; the random values are in [0,1), so the checksum of all results is positive
    if ( checksum < 0.0 ) cerr << "checksum: " << checksum << endl;
    _test( checksum > 0.0 );

    cerr << "\nVariableBenchmarking_Test::run: finished." << endl;
    cout << endl;

} // end run

} // end csmp
