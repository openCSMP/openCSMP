// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  DFM_PermeabilityAndFluxRatioAnalyzer_Test.h
//  CSMP_DFM_Analyzer
//
//

#ifndef DFM_PermeabilityAndFluxRatioAnalyzer_Test_H
#define DFM_PermeabilityAndFluxRatioAnalyzer_Test_H

#include "Test.h"
#include <string>

namespace csmp {

/// histograms, random numbers and eigen decomposition of StatisticalDistributionGenerator against known values
class StatisticalDistributionGenerator_Test : public Test {
  public:
    StatisticalDistributionGenerator_Test() = default;
    void run() override;
};


/**
    Non-interactive test of the flow-based upscaling on the model 'box_hrz_fault' (test_data/box_hrz_fault_model2:
    50 m (x) x 100 m (y) x 200 m (z) box, matrix k = 1e-21 m2, horizontal fault at y = 50 m with aperture 1 mm and
    k = 8.33e-8 m2), compared with the analytical solution:
    - parallel to the fault (x, z): k_equiv = k_m + k_f a / H, qf/qm = k_f a / (k_m H) = 8.33e8
    - normal to the fault (y):      k_equiv = H / ((H - a)/k_m + a/k_f) = k_m (1 + 1e-5), qf/qm = 0

    The working directory must contain the ANSYS input files of the model (box_hrz_fault.asc, .dat, -regions.txt,
    -configuration.txt), CSMP_k_analysis_variables.txt and flux_histogram.bins; the CSMP binary model is created
    by the test (convertANSYS3DToCSMPModel, answering 'n' to its questions).
*/
class DFM_PermeabilityAndFluxRatioAnalyzer_Test : public Test {
  public:
    explicit DFM_PermeabilityAndFluxRatioAnalyzer_Test( const std::string& model_name = "box_hrz_fault" );
    void run() override;

  private:
    std::string model_name_;
};


} // end namespace


#endif /* defined(DFM_PermeabilityAndFluxRatioAnalyzer_Test_H) */
