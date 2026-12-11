// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ATMOSPHERIC_PRESSURE_DIFFUSION_EXAMPLE_H
#define ATMOSPHERIC_PRESSURE_DIFFUSION_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
    @brief Interactive introduction to transient pressure diffusion,
           verified against an analytical solution in 1D before
           applying to a 2D field-scale geological cross-section.

    Demonstrates how atmospheric pressure fluctuations diffuse into
    rock, illustrating the role of hydraulic diffusivity and
    storativity across contrasting geological formations.

    Equation solved (Galerkin FEM, lumped storage, Backward Euler):
        β_t ∂p/∂t = ∇·( (k/μ) ∇p ),   D = k/(μ β_t)
    A surface pressure step from 1040 hPa to 960 hPa is applied
    (1) to an 8000 m graded 1D column (Model1D, Rhaet Sandstone
        properties) and compared with p(z,t) = p_low + (p_high − p_low)·erf(z/(2√(D·t)))
        at 1, 10 and 100 days, and
    (2) to the IRREGULAR (topographic) boundary of the 2D model
        'Jura-slope1' (Swabian Jura), run for 100 years.
    Inputs: Jura-slope1 (CSMP binary files, Jura-slope1-configuration.txt),
    CSMP_field_scale_mechanics_variables.txt.
*/
class AtmosphericPressureDiffusion_Example : public Example {
public:
    void Run()            override;
    void Specifications() override;
    ~AtmosphericPressureDiffusion_Example() override = default;
};

} // csmp

#endif // ATMOSPHERIC_PRESSURE_DIFFUSION_EXAMPLE_H

