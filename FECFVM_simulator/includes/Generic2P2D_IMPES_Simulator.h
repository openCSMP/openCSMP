// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef GENERIC_2P2D_IMPES_SIMULATOR_H
#define GENERIC_2P2D_IMPES_SIMULATOR_H

#include "CSMP_definitions.h"
#include "IMPES_SimulatorKeys.h"
#include "PDE_Integrator.h"
#include "ComputationalSettings.h"

namespace csmp {

template<uint32_t> class Model;
template<uint32_t> class Region;

template<uint32_t> class IMPES_Setup;
template<uint32_t> class TransportModel;
template<uint32_t> class ControlVolumeElement;
template<uint32_t> class TwoPhaseElementBasedTransport;
template<uint32_t> class TwoPhaseModel;
template<uint32_t> class PropertyHandle;

template<uint32_t> class VTU_Interface;

/**
    Driver of the FECFVM simulator: incompressible two-phase flow in two dimensions, solved sequentially (IMPES).

    The simulator owns the model and the objects that act on it and runs the time loop:

    1. ConfigureModel(), InitializeProperties(): the model is read from ANSYS files or CSMP binaries and
       configured from '<model name>-configuration.txt'; the run-time settings come from IMPES_Setup.
    2. ComputeFlowProperties(): mobilities and the gravity and capillary terms from the saturations of the
       elements (TwoPhaseModel: linear, Brooks-Corey, van Genuchten or tabulated 'rock type.txt' curves).
    3. SolvePressure(): finite element solution of the pressure equation (PressureSolver), followed by
       ComputeTotalVelocity().
    4. Explicit transport of the saturation, which is constant on each element, by the advector
       (TwoPhaseElementBasedTransport or one of its active-region variants) on the finite volume mesh
       held by TransportModel. Several transport steps are taken before the pressure is solved again.
    5. Output: VTU files, fluids in place per region ('<model name>-FIP.txt'), fluid pressures, restart files.

    Run() does all of this; CalculateEffectivePermeability() solves two single-phase problems instead and reports
    the horizontal and vertical effective permeability of the model.

    A CTRL-C on the console is caught (SignalHandler) and offers output, restart file and termination.

    Reference for the method (equation numbers in the documentation of the other classes refer to it):
    Bazr-Afkan, S., Matthäi, S.K., Mindel, J.E. (2014): The Finite-Element-Centered Finite-Volume Discretization
    Method (FECFVM) for Multiphase Transport in Porous Media with Sharp Material Discontinuities. ECMOR XIV, 14th European
    Conference on the Mathematics of Oil Recovery.
    Time stepping and limiting: Bazr-Afkan, S. (2012), PhD thesis, Montanuniversitaet Leoben.

    @see README.md in the directory of the simulator for the input files and keywords
    @author Shaho Bazr-Afkan
    @date 2012
*/
class Generic2P2D_IMPES_Simulator
{
public:
    Generic2P2D_IMPES_Simulator( const char* model_name,
                                 bool  ansys_model_true_or_csmp_binary_false,
                                 IMPES_Setup<2>& );
    ~Generic2P2D_IMPES_Simulator();
    void ConfigureModel();
    void InitializeProperties();
    void OutputToVTK(double time_unit = 60.);
    void OutputToVTU(double time_unit = 60.);
    void ComputeFlowProperties();
    void ComputeFlowPropertiesAllRegions();
    void ComputeFlowPropertiesActiveRegions();
    void ComputeTotalVelocity();
    void ComputeOilVelocity();
    void ComputeCapillaryPressure();
    // This method corrects pressure BC based on hydrostatic head. 
    // top_as_reference = true assigns pressure in configuration file
    // to the topest y-coordinates in the boundary and calculates 
    // the pressure at other points based on that reference.
    // top_as_reference = false does the calculation using the lowest 
    // point in the boundary as reference
    void CorrectPressureBoundaryConditionBasedonHydrostaticHead(bool top_as_reference);
    void WriteRestartFile();
    void ReadRestartFile();
    void ProcessPotentialSignals();
    void OutputFluidVolumes(double time, bool restart);
    void OutputFluidPressure(double time, bool restart) const;
    void OutputWellF_FluidPressure(double time, bool restart) const;
    void SolvePressure();
    void Run(bool restart = false);
    void CalculateEffectivePermeability();
    void OutputVelocityValues(double time);
    void OutputInflowOutflow(double time, bool restart);
    
    void ReadPermVolmod();
    void WritePermAndVolmodValues();
    void OutputCapillaryPressureGradient(double time);
    

    void FindContinuousLineRegionContainsCVE(ControlVolumeElement<2U>* elm,
                                             std::set<ControlVolumeElement<2U>* >& visited,
                                             std::vector<ControlVolumeElement<2U>* >& discovered );

    void SeparateContinuousLineElementsToDifferentRegionAndAssignProperty();

private:

    Generic2P2D_IMPES_Simulator();

    std::string                                     modelName_;
    Model<2U>*                                      reservoirModel_;
    VTU_Interface<2U>*                              vtuOutput_;

    ComputationalSettings                           runSettings_;

    IMPES_Setup<2U>&                                setup_;
    IMPES_SimulatorKeys<2U>*                        propKeys_;

    TransportModel<2U>*                             transportModel_;
    TwoPhaseModel<2U>*                              relpermModel_;
    TwoPhaseElementBasedTransport<2U>*              advector_;
    PDE_Integrator<2U,Element>*                     pressureSolver_;
    DenseMatrix<DM_MIN>                             DERIV_;
};


} // end csmp

#endif
