// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Index_Test.h"
#include "PropertyDatabase.h"
#include <algorithm>
#include <iterator>
#include <string>
#include <utility>

using namespace std;

namespace csmp
{
    Index_Test::Index_Test()
    {

    }

    Index_Test::~Index_Test()
    {

    }

    void Index_Test::IndexOperatorsTest(Index &idx)
    {
        csmp::Index new_index;
        _test(new_index.IsDefined()==0);
        new_index=idx;
        _test(new_index.IsDefined()==1); // test = operator

        _test((new_index==idx)==1); //test == operator

        csmp::Index idx_tmp;
        PropertyDatabase<3> pdb;
        idx_tmp=pdb.AddProperty("test variable 2", "tv2", "m s",VECTOR,ELEMENT);
        _test((new_index==idx_tmp)==1); //test == operator
        _test((new_index!=idx_tmp)==0); //test != operator

        //_test((idx_tmp < new_index)==1); //test < operator

        _test(new_index.type==VECTOR);
        _test(new_index.place==ELEMENT);
    }

    /**
        An Index obtained from the PropertyDatabase is registered with its IndexTracker under the name of its variable,
        and is kept up to date when variables are added. Copies are registered as well. An assignment takes over the
        registration of its right-hand side: an Index that is assigned an untracked Index is no longer tracked, and one
        that is assigned the Index of another variable follows that variable from then on.
    */
    void Index_Test::IndexTrackingTest()
    {
        PropertyDatabase<3> pdb;
        const auto tracked = [&pdb]() { return std::distance( pdb.VariableIndexes().IndicesBegin(), pdb.VariableIndexes().IndicesEnd() ); };
        const auto variableOf = [&pdb]( const csmp::Index& idx ) {
            const auto it( pdb.VariableIndexes().IndicesBegin() == pdb.VariableIndexes().IndicesEnd() ? pdb.VariableIndexes().IndicesEnd() :
                           std::find_if( pdb.VariableIndexes().IndicesBegin(), pdb.VariableIndexes().IndicesEnd(),
                                         [&idx]( const auto& entry ) { return entry.first == &idx; } ) );
            return it == pdb.VariableIndexes().IndicesEnd() ? std::string() : it->second;
          };

        pdb.AddProperty( "m scalar", "ms", "-", SCALAR, NODE );
        pdb.AddProperty( "m vector", "mv", "-", VECTOR, ELEMENT );

        csmp::Index scalar( pdb.StorageKey("m scalar") );
        csmp::Index vector( pdb.StorageKey("m vector") );
        _test( scalar.indexTracker != nullptr );
        _test( variableOf(scalar) == "m scalar" );
        _test( variableOf(vector) == "m vector" );
        const auto count( tracked() );

        // copy construction registers the copy for the same variable; destruction removes it
        {
           const csmp::Index copy( scalar );
           _test( copy.indexTracker == scalar.indexTracker );
           _test( variableOf(copy) == "m scalar" );
           _test( tracked() == count + 1 );
        }
        _test( tracked() == count );

        // move construction: the new Index is registered, the source is not
        {
           csmp::Index source( scalar );
           const csmp::Index moved( std::move(source) );
           _test( variableOf(moved) == "m scalar" );
           _test( source.indexTracker == nullptr );
           _test( tracked() == count + 1 );
        }
        _test( tracked() == count );

        // assignment of the Index of another variable: follows that variable
        csmp::Index key( scalar );
        key = vector;
        _test( variableOf(key) == "m vector" );
        _test( tracked() == count + 1 );

        // assignment of an untracked Index: no longer tracked
        csmp::Index released( scalar );
        const csmp::Index untracked( SCALAR, NODE, 7 );
        released = untracked;
        _test( released.indexTracker == nullptr );
        _test( variableOf(released).empty() );
        _test( tracked() == count + 1 );

        // move assignment, tracked and untracked right-hand side
        csmp::Index moveTarget( scalar );
        {
           csmp::Index source( vector );
           moveTarget = std::move(source);
           _test( variableOf(moveTarget) == "m vector" );
           _test( source.indexTracker == nullptr );
        }
        csmp::Index moveReleased( scalar );
        moveReleased = csmp::Index( SCALAR, NODE, 9 );
        _test( moveReleased.indexTracker == nullptr );
        _test( tracked() == count + 2 );

        // new variables that precede the existing ones in the alphabet change their numbers: all tracked objects follow
        pdb.AddProperty( "a scalar", "as", "-", SCALAR, NODE );
        pdb.AddProperty( "a vector", "av", "-", VECTOR, ELEMENT );
        _test( scalar == pdb.StorageKey("m scalar") );
        _test( vector == pdb.StorageKey("m vector") );
        _test( scalar.index == 1U );
        _test( vector.index == 1U );
        _test( key == pdb.StorageKey("m vector") );
        _test( moveTarget == pdb.StorageKey("m vector") );
        // the released objects keep what was assigned to them
        _test( released == untracked );
        _test( moveReleased == csmp::Index( SCALAR, NODE, 9 ) );

        // A copy of the database tracks its own keys: none of them is left with the tracker of the original
        const auto before( tracked() );
        {
           PropertyDatabase<3> other;
           other = pdb;
           _test( tracked() == before );
           const csmp::Index otherScalar( other.StorageKey("m scalar") );
           _test( otherScalar.indexTracker == &other.VariableIndexes() );
           _test( otherScalar == scalar );
        }
        _test( tracked() == before );
    }


    /**
        The ordering agrees with the equality: of two Index objects that differ, exactly one is less than the other.
    */
    void Index_Test::IndexOrderingTest()
    {
        const LocalVariables lv( 2, 1, 0, 0, 0, 0, 0, 5, 5 );
        const csmp::Index a( SCALAR, NODE, 0, 1, 1, 0, 0, lv );
        csmp::Index       b( a );
        _test( a == b );
        _test( !( a < b ) && !( b < a ) );

        // each of these members distinguishes two variables or their places in the storage
        b = a; b.type = VECTOR;        _test( a != b && ( ( a < b ) != ( b < a ) ) );
        b = a; b.place = ELEMENT;      _test( a != b && ( ( a < b ) != ( b < a ) ) );
        b = a; b.index = 1;            _test( a != b && ( ( a < b ) != ( b < a ) ) );
        b = a; b.dataDepth = 3;        _test( a != b && ( ( a < b ) != ( b < a ) ) );
        b = a; b.flagDepth = 3;        _test( a != b && ( ( a < b ) != ( b < a ) ) );
        b = a; b.dataOffset = 4;       _test( a != b && ( ( a < b ) != ( b < a ) ) );
        b = a; b.flagOffset = 4;       _test( a != b && ( ( a < b ) != ( b < a ) ) );

        // conversion to the compile-time INDEX of the same type and placement
        const INDEX<SCALAR,NODE> converted( a );
        _test( converted == a );
        const INDEX<VECTOR,ELEMENT> undefined{ csmp::Index() };
        _test( !undefined.IsDefined() );
    }

    void Index_Test::run()
    {
        PropertyDatabase<3> pdb;
        csmp::Index idx;
        _test(idx.IsDefined()==0);
        idx=pdb.AddProperty("test variable", "tv", "m s-1",VECTOR,ELEMENT);
        _test(idx.IsDefined()==1);
        this->IndexOperatorsTest(idx);
        this->IndexTrackingTest();
        this->IndexOrderingTest();
    }
}
