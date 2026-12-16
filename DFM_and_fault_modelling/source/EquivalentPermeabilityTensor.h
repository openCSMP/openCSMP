// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef EQUIVALENT_PERMEABILITY_TENSOR_H
#define EQUIVALENT_PERMEABILITY_TENSOR_H

#include "CSMP_definitions.h"
#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Settings.h"
#endif

namespace csmp {

class Matrix;
class CompressedRowMatrix;
template<uint32_t> class Model;
template<uint32_t> class Element;

template<uint32_t, template<uint32_t> class, class> class PDE_Integrator;


/**
    Full equivalent permeability tensor of a box-shaped model (or of box-shaped subregions of it) by the
    velocity - pressure gradient volume-averaging method (Durlofsky 2005): dim steady-state flow problems with
    pressure - pressure boundary conditions on opposite sides of the box are solved, and the tensor is the
    least-squares solution of <v> = -(1/mu) k <grad p> with the symmetry of k as additional constraint.

    The flow problems are solved the first time a tensor is computed (or when ComputeModelVelocityAndPressureGradient()
    is called), i.e. after the viscosity has been configured with InitializeViscosity() / ConstantViscosity().
    Changing the viscosity settings afterwards triggers a new solution.

    Coordinate convention of the 3D orientations (as in InSituStress): x = east, y = elevation (up), z = south.
*/
template<uint32_t dim>
class EquivalentPermeabilityTensor
{
public:
    explicit EquivalentPermeabilityTensor( Model<dim>& );
  
    /// constant fluid viscosity (Pa s) used if ConstantViscosity(true), the default (1e-3 Pa s)
    void InitializeViscosity( double vis_val );

    /// true: constant viscosity (see InitializeViscosity); false: element variable "fluid viscosity" is used
    void ConstantViscosity( bool vis_flag );

    /**
        initialize random sampling parameters
        @param sample_size_reducing_factor  < 0: default list of dimensionless sample sizes 0.9, 0.8, ... 0.02;
                                            > 0: sample sizes 1 / (1 + n * factor) for n = 1, 2, ... down to 0.01
                                            (small factors produce very many sample sizes); 0 is not admissible
    */
    void InitializeRandomSampling( size_t no_bins = 50, size_t max_no_sample = 20,
                                   size_t min_no_elements = 100,
                                   double sample_size_reducing_factor = -1. );

    /// solves the dim flow problems on the whole model with the current viscosity settings
    void ComputeModelVelocityAndPressureGradient( Model<dim>& );

    /// computes the full equivalent permeability tensor of the model.
    void ComputeEquivalentPermeabilityTensor( Model<dim>& model );

    /// computes the full equivalent permeability tensor of the region of interest.
    void ComputeEquivalentPermeabilityTensor( Model<dim>& model, const std::string regionName );

    /**
        computes the full equivalent permeability tensor for randomly placed cubic (square) subregions of decreasing size.
        @note sample centres are drawn with std::rand(), which is not seeded here: the samples are reproducible from
              run to run (as after std::srand(1)); call std::srand() beforehand to obtain another realisation.
    */
    void ComputeEquivalentPermeabilityTensorByRandomSampling( Model<dim>& model );

    /// return components of permeability tensor
    double operator()( size_t, size_t ) const;
    
    /// tensor components with an absolute value below this tolerance (m2) are set to zero (default: 1% of the minimum permeability of the model)
    void PermeabilityTolerance( double );

    /// sets output files name
    void SpecifyOutputFileNames( std::string tensorFileName = "tensor.txt", std::string statisticsFileName = "statistics.txt" );

    /// outputs computed tensor statistics by random sampling to file
    void OutputStatistics() const;
  
    /// output tensor
    void Out( TensorVariable<dim>& ) const;

    /// outputs computed tensor to the file
    void Out() const;

 private:
    void Left2RightFlow( Model<dim>& );
    void Bottom2TopFlow( Model<dim>& );
    void Back2FrontFlow( Model<dim>& );
    
    void PressureField( Model<dim>&, const std::string& pressureVariable,
                        PDE_Integrator<dim,Element,CompressedRowMatrix>& );
    
    void VelocityAndPressureGradientField( Model<dim>&, const Index&, VectorVariable<dim>&,
                                           const Index&, VectorVariable<dim>&, const Index& );
                                           
    void SolveOverdeterminedSystem( const Matrix&, const std::vector<double>&, std::vector<double>& );
    void VelocityAndPressureGradientVolumeAverage( const Model<dim>&, const std::string regionName);
    
    /// if viscosity varies across the domain of interest
    void ViscosityVolumeAverage( const Model<dim>&, const std::string regionName );
    void ComputeTensor();
    void TensorPrincipals();

    void InitializeSolver();

    void InitializeIndexKeys( Model<dim>& );

	void InitializeTransmissivity( Model<dim>&, const std::string regionName );
  
 private:
    VectorVariable<dim> velocity_left2right_;
    VectorVariable<dim> velocity_bottom2top_;
    VectorVariable<dim> velocity_back2front_;
    VectorVariable<dim> gradp_left2right_;
    VectorVariable<dim> gradp_bottom2top_;
    VectorVariable<dim> gradp_back2front_;
    TensorVariable<dim> keq_; // the computed equivalent full permeability tensor
private:
    Index pressure_left2right_key_;
    Index pressure_bottom2top_key_;
    Index pressure_back2front_key_;
    Index velocity_left2right_key_;
    Index velocity_back2front_key_;
    Index velocity_bottom2top_key_;
    Index gradp_left2right_key_;
    Index gradp_bottom2top_key_;
    Index gradp_back2front_key_;
    Index permeability_key_;
    Index viscosity_key_;
    Index trans_key_;
    Index thic_key_;

    double theta_;
    double kmin_, kmax_;
    double plunge_min_, trend_min_;
    double plunge_max_, trend_max_;
    double vx1_avg_, vx2_avg_, vx3_avg_, vy1_avg_, vy2_avg_, vy3_avg_, vz1_avg_, vz2_avg_, vz3_avg_;
    double dpx1_avg_, dpx2_avg_, dpx3_avg_, dpy1_avg_, dpy2_avg_, dpy3_avg_, dpz1_avg_, dpz2_avg_, dpz3_avg_;
    double viscosity_avg_;
    double eps_;
    double viscosity_;
    double matrix_perm_;

    // sampling settings    
    size_t no_bins_;
    size_t max_no_sample_;
    size_t min_no_elements_;
    size_t sample_elements_;
    double sample_size_;
    double sampleSizeReducingFactor_;
    std::vector<double> ld_;
    double modelCharLength_;
	  std::vector<double> model_sample_size_;
	  std::vector<std::vector<double>> model_bins_;
	  std::vector<std::vector<size_t>> model_freqs_;
    std::string tensor_file_name_;
	  std::string statistics_file_name_;
  
 private:
    std::set<int32_t>  fracture_elmt_indices_, matrix_elmt_indices_;
    bool               const_viscosity_;
    bool               flow_fields_current_; ///< whether the flow problems were solved with the current viscosity settings
#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Settings      samg_settings_;
#endif
};

} // end csmp

#endif // EQUIVALENTPERMEABILITYTENSOR_H
