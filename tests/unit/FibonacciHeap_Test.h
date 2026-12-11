// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef FIBONACCI_HEAP_TEST_H
#define FIBONACCI_HEAP_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"
#include "FibonacciHeap.h"
#include <deque>
#include <utility>

namespace csmp {

  /**
      Tests of csmp::FibonacciHeap, the priority queue of the discrete event simulation (DES) transport schemes.
  */
  class FibonacciHeap_Test : public Test {
    public:
      virtual void run();

      /// removal of arbitrary elements through their fingers, also of elements inside of trees
      void Test_Remove();

      /// decrease_key(): new minimum, element inside of a tree, key type with move semantics, refusal of a greater key
      void Test_DecreaseKey();

      /// clear() and destruction of a heap that holds trees; the heap can be used again afterwards
      void Test_Clear();

      /// long random sequence of insert, remove, decrease_key and remove_minimum compared with a reference
      void Test_RandomOperationsAgainstReference();

    private:
        /// inserts the values, then removes the minimum until the heap is empty: the elements come out sorted
        template<typename K, typename V>
        void doBasicTest( std::deque<std::pair<K,V>>& values );
  };

}

#endif // FIBONACCI_HEAP_TEST_H
