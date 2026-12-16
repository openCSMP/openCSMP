// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  DFM_PermeabilityAndFluxRatioAnalyzer.h
//  CSMP_DFM_Upscaling
//
//

#ifndef DFM_PERMEABILITY_AND_FLUX_RATIO_ANALYZER_H
#define DFM_PERMEABILITY_AND_FLUX_RATIO_ANALYZER_H

#include "RegionMonitor.h"
#include "StatisticalAnalyzer.h"
#include "Standard_IO_Handler.h"
#include "Model.h"
#include "CSMP_physical_constants.h"

namespace csmp {

/**
    Flow-based analysis of DFM: measure k_equivalent and qf/qm ratio (also for multilayer rock matrix) / 'excess permeability' of fractured rock

    qf/qm is the ratio of the volume flux through the fractures, qf, to that through the rock matrix, qm, for flow
    along a coordinate axis: qm is the flux the matrix alone carries for the imposed pressure gradient and qf = q - qm,
    where q is the total flux through the model. It is the input 'qfqm_ratio' of the relative permeability model
    FractureMatrixUpscaled (thmc/fractures), which also uses the specific fracture-matrix interface area Af/V and the
    fracture porosity (fracture pore volume per unit bulk volume); all three are reported.
*/
template<uint32_t dim>
class DFM_PermeabilityAndFluxRatioAnalyzer {
  public:
    /**
        reads the CSMP binary model 'model_name' and checks that its box boundaries are planar (3D)
        @param verbose  diagnostic solver output (currently without effect: it only applied to the SAMG solver).
                        It does NOT control VTK output, which is requested per analysis, e.g. with
                        DiagonalTensorAnalysis( model_name, with_vtk_output ); callers should pass false (the default).
    */
    DFM_PermeabilityAndFluxRatioAnalyzer( const char* model_name, bool verbose=false );
  
    /**
        Equivalent permeability (diagonal tensor), fracture-matrix flux ratio qf/qm, and velocity spectra for flow
        along each coordinate axis; results are output to screen and to the file '<model_name>-equivalent-properties.text'.
        @param with_vtk_output  if true, the user is asked (std::cin) whether to write VTK files for each direction
    */
    void DiagonalTensorAnalysis( const char* model_name, bool with_vtk_output );
  
    /// full equivalent permeability tensor (Durlofsky's volume-averaging method); output to file '<model_name>-PermTensor.txt'
    void FullTensorAnalysis( const char* model_name );
  
    /**
        - Groups whatever (non-fracture) regions identified as matrix into region "MATRIX"
        - equivalent permeability analysis

        @todo declared, but not implemented yet
    */
    void MatrixOnlyAnalysis( const char* model_name, bool with_vtk_output );

    /// results of the last DiagonalTensorAnalysis for direction i (0=x, 1=y, 2=z): k_equiv (m2)
    double ResultEquivalentPermeability( uint32_t i ) const { return k_equivalent_.at(i); }
    /// qf/qm for direction i; infinity if the matrix carries no flow
    double ResultFluxRatio( uint32_t i ) const { return flux_ratio_.at(i); }
    /// total volume flux q (m3/s; m2/s in 2D) through the model for direction i
    double ResultTotalFlux( uint32_t i ) const { return total_flux_.at(i); }
    /// matrix flux qm for direction i (the fracture flux is qf = q - qm)
    double ResultMatrixFlux( uint32_t i ) const { return matrix_flux_.at(i); }

    /// by flow-based upscaling: works for multilayer matrix and any kind of boundary conditions
    double EquivalentPermeability( const char* region, double& flux_through_model );
  
    /// as above, but for csmp:Boundary objects with more flexibility
    double EquivalentPermeability( BOX_BOUNDARY inflow_boundary,
                                   BOX_BOUNDARY outflow_boundary,
                                   double& flux_through_model );

    /// ratio between fracture- and pore void space
    double FractureMatrixVoidRatio( bool verbose=false ) const;
  
    double FractureVolume( bool verbose=false ) const;
  
    /// initialize element variable that shall identify unique model regions
    void InitializeRegionIdentifiers( const char* region_identifying_variable );
  
  public:
    /// testing: move these methods later to high-level utilities
    bool TestBoundaryIntegrity();
    void OutputBoxBoundaryFlagsAsNumbers( const char* variable );
  
  private:
    void   PrintSpecifications() const;
    /// tolerance refers to how far out-of-plane nodes can be in terms of dim-max of boundary
    bool   DetectOutOfPlaneNodesAtBoxBoundaries( const char* model_name, double relative_tolerance=0.01 ) const;
    /// returns fracture area
    double IdentifyFractureAndMatrixRegions();
    double RegionVolume( const char* region ) const;
    void   ComputeTransmissivity();
    void   ComputeVelocityAndVolumeFlux( const char* region );
    void   OutputVelocityHistogramToMaple( size_t i ) const;
    void   PrintResultsToScreen( const char* model_name ) const;
    /// writes the results to '<model_name>-equivalent-properties.text'
    void   WriteResultsToFile( const char* model_name ) const;
    /// the results as printed to screen and file
    void   WriteResults( std::ostream& os, const char* model_name ) const;
    void   WriteResultsToVTK( const char* model_name, size_t i );
  
    /// integration of fluxes across box-model boundaries using the FEM method and including lower-dimensional elements
    double BoxBoundaryFluxFEM( BOX_BOUNDARY ) const;
  
  private:
   std::string              matrix_region_, fracture_region_;
   static constexpr double  fluid_viscosity_      = 1.6e-3,            ///< Pa.s  water at room temperature
                            farfield_pf_gradient_ = ACC_GRAVITY * 1e3; ///< 1000 kg/m3 * g;
   double                   xsect_area_;
   csmp::Model<dim>                        model_;
   RegionMonitor<dim>                      monitor_;
   Standard_IO_Handler                     stdio_;
   StatisticalAnalyzer<dim>                flux_histogram_;
   std::vector<std::pair<double,double> >  velo_bins_;
   std::vector<double>                     model_dimensions_,
                                           k_equivalent_,
                                           flux_ratio_,          ///< qf/qm
                                           total_flux_,          ///< q = qf + qm
                                           matrix_flux_,         ///< qm
                                           matrix_permeability_;
   double                                  model_volume_,
                                           model_pore_volume_,
                                           fracture_matrix_void_ratio_,
                                           fracture_surface_area_;
   bool verbose_;
};


} // end csmp


#endif
