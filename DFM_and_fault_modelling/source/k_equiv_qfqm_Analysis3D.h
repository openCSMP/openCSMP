// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef K_EQUIV_QFQM_ANALYSIS_3D_H
#define K_EQUIV_QFQM_ANALYSIS_3D_H

namespace csmp {

/**
    Fracture - matrix flow partitioning of a 3D discrete fracture and matrix (DFM) model: equivalent permeability and
    fracture-matrix flux ratio qf/qm by flow-based upscaling.

    Purpose: determines for the model at hand how much of the flow passes through the rock matrix and how much through
    the fractures. For steady-state single-phase flow along each coordinate axis (x, y, z) driven by a hydrostatic
    far-field pressure gradient (9806.65 Pa/m) with pressure - pressure boundary conditions on opposite sides of the
    box-shaped model:
    - q    total volume flux through the model (m3/s), from the finite-volume boundary fluxes
    - qm   matrix flux = A (k_matrix / mu) |grad p|, the flux the matrix alone carries across the cross-section A
    - qf   cross-sectional fracture flux = q - qm
    - qf/qm the fracture-matrix flux ratio: input 'qfqm_ratio' of the relative permeability model
           FractureMatrixUpscaled (source/includes/thmc/fractures/FractureMatrixUpscaled.h), which also needs the
           specific fracture-matrix interface area (2 x fracture area / bulk volume) and the fracture porosity
           (fracture pore volume / bulk volume); both are reported, too.
    - k_equiv = q mu / (A |grad p|), and the matrix permeability that would carry the fracture flux qf.

    Input (the working directory must contain):
    - the CSMP binary model 'model_name' (created with option 1 of csmp_DFM_Simulator3D from the ANSYS files)
      with box boundaries LEFT, RIGHT, BOTTOM, TOP, BACK, FRONT; fracture regions are identified by 'FRAC' or 'SET'
      in their names, the (single, homogeneous and isotropic) matrix region by 'MATRIX'; fracture apertures are
      stored in the element variable 'thickness' of the lower-dimensional fracture elements (1 for volume elements);
    - model variables: 'permeability', 'porosity', 'thickness', 'transmissivity', 'fluid pressure',
      'fluid volume source', 'nodal fluid volume source', 'velocity', 'pore velocity', 'volume flux';
    - optional 'flux_histogram.bins': bins of the volume flux histograms (without it no histograms are written).

    Output:
    - screen and file '<model_name>-k_equiv_qfqm-properties.text': k_equiv, q, qm, qf, qf/qm and equivalent matrix
      permeability for x, y, z, P32, specific interface area, fracture porosity, fraction of void space in fractures;
    - '<model_name>-monitored-regions-{x,y,z}' (region integrals and ranges) and Maple histograms '<region>_volume-flux-{x,y,z}.txt';
    - VTK files of pressure, velocity and volume flux if with_vtk_output is true;
    - 'box_boundary_defects' VTU files if box boundaries are not planar (the analysis is then aborted).

    @param model_name       name of the CSMP binary model
    @param with_vtk_output  output of VTK files for each flow direction
    @return 0 on success (errors are thrown as csmp::Exception)
*/
int k_equiv_qfqm_Analysis3D( const char* model_name, bool with_vtk_output );

} // end namespace csmp

#endif
