// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "FibonacciHeap_Test.h"

#include <algorithm>
#include <map>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using namespace ajb;

namespace csmp {



template<typename K, typename V>
void FibonacciHeap_Test::doBasicTest( deque<pair<K,V>>& values )
{
    FibonacciHeap<K,V> h;
    size_t s = 0;

    _test(h.empty());
    _test(h.size() == s);
    for (auto& v : values) {
        h.insert(v.first, v.second);
        _test(!h.empty());
        ++s;
        _test(h.size() == s);
    }

    sort(values.begin(), values.end());
    while (!values.empty())
    {
        _test(!h.empty());
        auto min = h.minimum();
        _test(min->key_ == values.front().first);
        _test(min->value_ == values.front().second);
        h.remove_minimum();
        values.pop_front();
        --s;
        _test(h.size() == s);
    }

    _test(h.empty());
    _test(h.size() == 0);
}


void FibonacciHeap_Test::run()
{
    {
        deque<pair<unsigned,unsigned>> vs;
        vs.push_back(make_pair(4, 0));
        vs.push_back(make_pair(2, 1));
        vs.push_back(make_pair(7, 2));
        vs.push_back(make_pair(5, 3));
        vs.push_back(make_pair(1, 4));
        vs.push_back(make_pair(8, 5));
        doBasicTest(vs);
    }
    Test_Remove();
    Test_DecreaseKey();
    Test_Clear();
    Test_RandomOperationsAgainstReference();
}




/**
    32 elements with the keys 0..31 are inserted and the minimum is removed once, which joins the remaining 31
    elements into trees. Then elements are removed through their fingers: one that is a child in a tree, the
    present minimum, the one with the largest key, and a null finger (ignored).
    Asserted: size and minimum after every step; the remaining elements come out in increasing order.
*/
void FibonacciHeap_Test::Test_Remove()
{
    typedef FibonacciHeap<double,size_t> Heap;
    Heap h;
    vector<Heap::finger> fingers;
    for ( size_t i = 0; i < 32; ++i ) fingers.push_back( h.insert( static_cast<double>(i), i ) );
    _test( h.minimum() == fingers[0] );
    _test( h.minimum()->getK() == 0. && h.minimum()->getV() == 0 );

    h.remove_minimum();   // 31 elements in trees with 1, 2, 4, 8 and 16 nodes
    _test( h.size() == 31 );
    _test( h.minimum() == fingers[1] );

    // an element that is the child of another one
    size_t child{0};
    for ( size_t i = 1; i < 32 && child == 0; ++i ) if ( fingers[i]->parent_ != nullptr ) child = i;
    _test( child != 0 );
    set<size_t> remaining;
    for ( size_t i = 1; i < 32; ++i ) remaining.insert( i );
    if ( child != 0 ) {
         h.remove( fingers[child] );
         remaining.erase( child );
      }
    _test( h.size() == remaining.size() );
    _test( h.minimum()->getV() == *remaining.begin() );

    // the present minimum, through its finger
    h.remove( fingers[ *remaining.begin() ] );
    remaining.erase( remaining.begin() );
    _test( h.size() == remaining.size() );
    _test( h.minimum()->getV() == *remaining.begin() );

    // the element with the largest key
    h.remove( fingers[31] );
    remaining.erase( 31 );
    _test( h.size() == remaining.size() );

    // a null finger is ignored
    h.remove( nullptr );
    _test( h.size() == remaining.size() );

    bool in_order{ true };
    while ( !h.empty() && !remaining.empty() ) {
         if ( h.minimum()->getV() != *remaining.begin() ) in_order = false;
         h.remove_minimum();
         remaining.erase( remaining.begin() );
      }
    _test( in_order );
    _test( h.empty() && remaining.empty() );
    _test( h.minimum() == nullptr );
    h.remove_minimum();   // does nothing on an empty heap
    _test( h.empty() );
}




/**
    decrease_key() on
    - a root, which becomes the new minimum,
    - an element inside of a tree whose new key is smaller than that of its parent (it is cut from the tree),
    - an element inside of a tree whose new key is not smaller than that of its parent (the tree is not changed),
    - a heap with std::string keys: the key is moved into the element, and the comparison with the key of the
      parent must use the stored key (it formerly used the moved-from argument),
    - a key that is greater than the present one: std::invalid_argument, heap unchanged.
    Asserted: minimum and order of removal after the changes.
*/
void FibonacciHeap_Test::Test_DecreaseKey()
{
    {
      typedef FibonacciHeap<double,size_t> Heap;
      Heap h;
      vector<Heap::finger> fingers;
      for ( size_t i = 0; i < 17; ++i ) fingers.push_back( h.insert( 10. * static_cast<double>(i), i ) );
      h.remove_minimum();   // 16 elements (keys 10 ... 160) in one tree
      _test( h.size() == 16 );

      // an element inside of the tree becomes the minimum
      size_t child{0};
      for ( size_t i = 16; i >= 1 && child == 0; --i ) if ( fingers[i]->parent_ != nullptr ) child = i;
      _test( child != 0 );
      h.decrease_key( fingers[child], 1. );
      _test( h.minimum() == fingers[child] );
      _test( h.minimum()->getK() == 1. );
      _test( fingers[child]->parent_ == nullptr );

      // new key not smaller than the key of the parent: the element stays where it is
      size_t other{0};
      for ( size_t i = 16; i >= 1 && other == 0; --i ) if ( i != child && fingers[i]->parent_ != nullptr ) other = i;
      _test( other != 0 );
      const auto* parent = fingers[other]->parent_;
      h.decrease_key( fingers[other], parent->getK() );
      _test( fingers[other]->parent_ == parent );
      _test( fingers[other]->getK() == parent->getK() );

      // a greater key is refused
      bool refused{ false };
      try { h.decrease_key( fingers[child], 2. ); }
      catch ( const std::invalid_argument& ) { refused = true; }
      _test( refused );
      _test( fingers[child]->getK() == 1. );
      _test( h.size() == 16 );

      // the elements come out in the order of their keys
      vector<double> keys;
      while ( !h.empty() ) { keys.push_back( h.minimum()->getK() ); h.remove_minimum(); }
      _test( keys.size() == 16 );
      _test( is_sorted( keys.begin(), keys.end() ) );
      _test( keys.front() == 1. );
    }

    // key type with move semantics
    {
      typedef FibonacciHeap<string,int> Heap;
      Heap h;
      vector<Heap::finger> fingers;
      const vector<string> names{ "a_long_key_that_is_not_stored_in_place_0", "b_long_key_that_is_not_stored_in_place_1",
                                  "c_long_key_that_is_not_stored_in_place_2", "d_long_key_that_is_not_stored_in_place_3",
                                  "e_long_key_that_is_not_stored_in_place_4" };
      for ( size_t i = 0; i < names.size(); ++i ) fingers.push_back( h.insert( names[i], static_cast<int>(i) ) );
      h.remove_minimum();   // "b...", "c...", "d...", "e..." in one tree
      size_t child{0};
      for ( size_t i = names.size()-1; i >= 1 && child == 0; --i ) if ( fingers[i]->parent_ != nullptr ) child = i;
      _test( child != 0 );
      // smaller than the present key, but not smaller than the key of the parent: must not be cut from the tree
      const auto* parent = fingers[child]->parent_;
      const string new_key( parent->getK() + "_and_a_bit_more" );
      _test( new_key < fingers[child]->getK() );
      h.decrease_key( fingers[child], new_key );
      _test( fingers[child]->parent_ == parent );
      _test( fingers[child]->getK() == new_key );
      // smaller than everything
      h.decrease_key( fingers[child], string("a_key_before_all_other_keys_in_the_heap") );
      _test( h.minimum() == fingers[child] );
      vector<string> keys;
      while ( !h.empty() ) { keys.push_back( h.minimum()->getK() ); h.remove_minimum(); }
      _test( keys.size() == 4 );
      _test( is_sorted( keys.begin(), keys.end() ) );
    }
}




/**
    A heap that holds trees is cleared and used again; another one is destroyed while it holds trees (a check for
    memory leaks needs a tool such as valgrind or the address sanitizer).
    Asserted: empty after clear(), correct behaviour afterwards.
*/
void FibonacciHeap_Test::Test_Clear()
{
    FibonacciHeap<double,size_t> h;
    for ( size_t i = 0; i < 100; ++i ) h.insert( static_cast<double>( (37 * i) % 101 ), i );
    h.remove_minimum();
    _test( h.size() == 99 );
    h.clear();
    _test( h.empty() );
    _test( h.size() == 0 );
    _test( h.minimum() == nullptr );
    h.clear();   // clearing an empty heap
    _test( h.empty() );

    h.insert( 2., 20 );
    h.insert( 1., 10 );
    _test( h.size() == 2 );
    _test( h.minimum()->getV() == 10 );
    h.remove_minimum();
    _test( h.minimum()->getV() == 20 );

    {
      FibonacciHeap<double,size_t> destroyed_with_trees;
      for ( size_t i = 0; i < 50; ++i ) destroyed_with_trees.insert( static_cast<double>(i), i );
      destroyed_with_trees.remove_minimum();
      _test( destroyed_with_trees.size() == 49 );
    }
}




/**
    20000 random operations (fixed seed) on up to several thousand elements, in the way the DES transport schemes
    use the heap: insert, remove through the finger (cancel an event), remove and insert again with another key
    (reschedule), decrease_key, and remove_minimum. A std::multimap of the keys with the element numbers serves as
    reference.
    Asserted after every operation: size; key of the minimum; after remove_minimum that the removed element was one
    with the smallest key. At the end the heap is emptied and the keys come out sorted.
*/
void FibonacciHeap_Test::Test_RandomOperationsAgainstReference()
{
    typedef FibonacciHeap<double,size_t> Heap;
    Heap h;
    multimap<double,size_t>  reference;          // key -> element number
    map<size_t,Heap::finger> finger_of;          // element number -> finger
    map<size_t,multimap<double,size_t>::iterator> reference_of;

    mt19937 generator( 20261208U );
    uniform_real_distribution<double> random_key( 0., 1000. );
    size_t next_element{0}, size_mismatches{0}, minimum_mismatches{0}, wrong_removals{0};

    auto add = [&]( double key ) {
        finger_of[ next_element ] = h.insert( key, next_element );
        reference_of[ next_element ] = reference.emplace( key, next_element );
        ++next_element;
      };
    auto random_element = [&]() {
        auto it = finger_of.begin();
        advance( it, static_cast<long>( generator() % finger_of.size() ) );
        return it->first;
      };
    auto erase = [&]( size_t element ) {
        reference.erase( reference_of[element] );
        reference_of.erase( element );
        finger_of.erase( element );
      };

    for ( size_t step = 0; step < 20000; ++step ) {
         const unsigned operation{ static_cast<unsigned>( generator() % 10U ) };
         if ( finger_of.empty() || operation < 4U ) {
              add( random_key( generator ) );
           }
         else if ( operation < 6U ) {            // cancel
              const size_t element{ random_element() };
              h.remove( finger_of[element] );
              erase( element );
           }
         else if ( operation < 7U ) {            // reschedule
              const size_t element{ random_element() };
              h.remove( finger_of[element] );
              erase( element );
              add( random_key( generator ) );
           }
         else if ( operation < 8U ) {            // decrease the key
              const size_t element{ random_element() };
              const double new_key{ finger_of[element]->getK() * uniform_real_distribution<double>( 0., 1. )( generator ) };
              h.decrease_key( finger_of[element], new_key );
              reference.erase( reference_of[element] );
              reference_of[element] = reference.emplace( new_key, element );
           }
         else {                                  // next event
              const size_t element{ h.minimum()->getV() };
              if ( h.minimum()->getK() != reference.begin()->first || finger_of.count( element ) == 0
                   || reference_of[element]->first != reference.begin()->first ) ++wrong_removals;
              h.remove_minimum();
              if ( finger_of.count( element ) ) erase( element );
           }
         if ( h.size() != reference.size() ) ++size_mismatches;
         if ( !reference.empty() && h.minimum()->getK() != reference.begin()->first ) ++minimum_mismatches;
      }
    _test( size_mismatches == 0 );
    _test( minimum_mismatches == 0 );
    _test( wrong_removals == 0 );
    _test( h.size() > 100 );   // the heap has grown during the test

    size_t out_of_order{0};
    while ( !h.empty() && !reference.empty() ) {
         if ( h.minimum()->getK() != reference.begin()->first ) ++out_of_order;
         h.remove_minimum();
         reference.erase( reference.begin() );
      }
    _test( out_of_order == 0 );
    _test( h.empty() && reference.empty() );
}

}
