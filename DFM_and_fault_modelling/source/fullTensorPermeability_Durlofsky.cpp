// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "InputDataManager.h"
#include "CSMP_highLevelUtilities.h"
#include "Exception.h"

// Model
#include "Region.h"
#include "Model.h"

// Interface
#include "VTK_Interface.h"

#include "EquivalentPermeabilityTensor.h"
#include "fracturePropertyModelling.h"
#include "StatisticalDistributionGenerator.h"

using namespace std;

namespace csmp {

/**
    Calculates the equivalent full tensor permeability of the model
    using the velocity-volume averaging method described in Durlofsky (2005).

    Fracture and matrix regions are identified with the same rule as in DFM_PermeabilityAndFluxRatioAnalyzer:
    unique regions whose names contain "FRAC" or "SET" are merged into the region "fractures", those whose names
    contain "MATRIX" into the region "matrix".

    Output: '<model>-k_eq_tensor.txt' (tensor, principal values and orientations; with random sampling one entry per
    sample) and, for random sampling, 'statistics.txt' (histograms of kmax / kmatrix per sample size).

    @return true if a tensor was computed, false if the user quit or the input ended (EOF)

    @author Siroos Azizmohammadi (2013)
*/
template<uint32_t dim>
bool fullTensorPermeability_Durlofsky( const char* model_name )
{
// ============================================
// setup csmp binary model
// ============================================
    Model<dim>  model(string{model_name});

// ============================================
// merge all fracture regions to "fractures"
// and matrix region to "matrix"
// ============================================
    set<string> fractureRegionsList, matrixRegionsList;
    for ( auto it_r = model.UniqueRegionsBegin(); it_r != model.UniqueRegionsEnd(); ++it_r )
      {
         const string& regionName = (*it_r).first;
         if ( regionName.find("FRAC") != string::npos || regionName.find("SET") != string::npos ) fractureRegionsList.insert(regionName);
         if ( regionName.find("MATRIX") != string::npos ) matrixRegionsList.insert(regionName);
      }
    if ( !model.ContainsRegion("fractures") && !fractureRegionsList.empty() ) model.MergeRegions(fractureRegionsList,"fractures");
    if ( !model.ContainsRegion("matrix") && !matrixRegionsList.empty() ) model.MergeRegions(matrixRegionsList,"matrix");

    VTK_Interface<dim> vtk_output;
    vtk_output.OutputDataToVTK( model, "permeability", "permeability", 0);

// ============================================
// equivalent permeability tensor calculations
// ============================================
    double CPU_time;
    EquivalentPermeabilityTensor<dim> keq_tensor( model );
    const string fileName = string(model.Name()) + "-k_eq_tensor.txt";
    keq_tensor.SpecifyOutputFileNames( fileName.c_str() );
    {
        // header; the file is closed before EquivalentPermeabilityTensor::Out() appends the results
        ofstream file( fileName.c_str() );
        if ( !file )
          throw csmp::Exception( ERROR, "fullTensorPermeability_Durlofsky", ("cannot open output file " + fileName).c_str() );
        if ( dim == 2 ) {
            file << "==========================================================================================================================" << endl;
            file << setw(62)  << "Equivalent Permeability Tensor" << setw(25) << "Orientation" << setw(32) << "Tensor Principal Components" << endl;
            file << setw(4) << "Size" << setw(11) << "Elements" << setw(10) << "kxx" << setw(15) << "kxy" << setw(15) << "kyx" << setw(15) << "kyy" << setw(14) << "(Deg)" << setw(15) << "min" << setw(16) << "max" << endl;
            file << "--------------------------------------------------------------------------------------------------------------------------" << endl;
        }
        if ( dim == 3 ) {
            file << "======================================================================================================================" << endl;
            file << setw(57) << "Equivalent Permeability Tensor" << setw(50) << "Principal Components" << endl;
            file << setw(25) << "kxx" << setw(21) << "kxy" << setw(19) << "kxz" << endl;
            file << setw(4) << "Size" << setw(10) << "Elements" << setw(11) << "kyx" << setw(21) << "kyy" << setw(19) << "kyz" << setw(24) << "kmin" << setw(20) << "kmax" << endl;
            file << setw(25) << "kzx" << setw(21) << "kzy" << setw(19) << "kzz" << setw(20) << "Trend" << setw(10) << "Plunge" << setw(10) << "Trend" << setw(10) << "Plunge" << endl;
            file << setw(85) << "(trend: clockwise from north = -z; plunge: below horizontal x-z plane, y = up)" << endl;
            file << "----------------------------------------------------------------------------------------------------------------------" << endl;
        }
    }
    bool loop_flag = true;
    while (loop_flag) {
        cout << "\n\n";
        cout << "---------------------------------------------" << endl;
        cout << " Equivalent Permeability Tensor Calculations " << endl;
        cout << "---------------------------------------------" << endl;
        cout << "(1) calculate for whole model" << endl;
        cout << "(2) calculate with random sampling" << endl;
        cout << "(3) quit" << endl;
        cout << "---------------------------------------------" << endl;
        int respond(0);
        if ( !(cin >> respond) ) {
            // end of input: leave; non-numeric input: discard the line and ask again
            if ( cin.eof() ) {
                cout << "\nfullTensorPermeability_Durlofsky: end of input; no tensor computed." << endl;
                return false;
            }
            cin.clear();
            cin.ignore( numeric_limits<streamsize>::max(), '\n' );
            continue;
        }
        switch (respond) {
        case 1: {
            auto time_start = clock();
            keq_tensor.ComputeEquivalentPermeabilityTensor( model );
            auto time_end = clock();
            CPU_time = static_cast<double>(time_end - time_start) / CLOCKS_PER_SEC;
            cout << endl << " cpu time = " << CPU_time << " sec" << endl;
            loop_flag = false;
        }
            break;
        case 2: {
            auto time_start = clock();
            // one sample per size (hence no histograms), 10 histogram bins, >= 100 elements per sample, and the
            // default dimensionless sample sizes 0.9 ... 0.02 of the shortest model dimension (13 sizes; the former
            // reducing factor 0.05 produced 1980 sizes)
            keq_tensor.InitializeRandomSampling( 10, 1, 100, -1. );
            keq_tensor.ComputeEquivalentPermeabilityTensorByRandomSampling( model );
            auto time_end = clock();
            CPU_time = static_cast<double>(time_end - time_start) / CLOCKS_PER_SEC;
            cout << endl << " cpu time = " << CPU_time << " sec";
            loop_flag = false;
        }
            break;
        case 3:
            cout << "\nfullTensorPermeability_Durlofsky: no tensor computed." << endl;
            return false;
        default:
            break;
        }
    }
    cout << endl << "\nfullTensorPermeability_Durlofsky: Full Equivalent Permeability Tensor Analysis: DONE SUCCESSFULLY\n"<< endl;
    cout << "see output file '" << fileName << "'\n\n"<< endl;
    return true;

} // end fullTensorPermeability_Durlofsky

template bool fullTensorPermeability_Durlofsky<2U>( const char* );
template bool fullTensorPermeability_Durlofsky<3U>( const char* );

} // end csmp
