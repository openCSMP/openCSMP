// SPDX-FileCopyrightText: © 2026 The CSMP++ project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VARIABLE_STORAGE_SPEED_TEST_H
#define CSMP_VARIABLE_STORAGE_SPEED_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp
  {
  
  template<uint32_t> class Model;

  /**
     Profiles Read(), Store() and Status() of the distributed LocalVariableStorage (via Index and INDEX keys)
     against two references: std::vector baselines holding the same variables, and direct access to data that is
     stored on the node or element object itself (Node::x(), Element::Idx()) or, for integration points, in a
     per-element std::vector addressed by the integration point number only, i.e. without any Index arithmetic.
     Variables are placed on nodes, elements, element integration points, and finite-volume sector and facet
     integration points.
     Each timing is the median over several repetitions after a warm-up pass, reported in ns per variable access.
     The test only reports timings; it asserts correctness of the values read back, never speed.
  */
  class VariableStorageSpeed_Test : public Test
    {
    public:
      /// large_model = false: 'HeuristicModel1coarse' (17,058 cells, fits in cache, used in CTest);
      /// large_model = true:  'berea_sub100_quadra_linearized' (646,544 tetrahedra, for profiling)
      explicit VariableStorageSpeed_Test( bool large_model = false );

      void run() override;

    private:
      void NodalScalarReadWriteStatus( Model<3U>& );
      void ElementScalarReadWriteStatus( Model<3U>& );
      void ScalarReadWriteWithSmallDataset();
      void TensorReadWithINDEXvsIndex( Model<3U>& );
      void TestReadingArrayVariableVersusVector( Model<3U>& );
      void IntegrationPointReadWriteStatus( Model<3U>& );
      
      const bool      large_model_;
      const char*     model_name_;
      const uint32_t  repetitions_;
    };
    
  } // csmp

#endif
