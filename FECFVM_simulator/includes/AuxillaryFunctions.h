// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef AUXILIARY_FUNCTIONS_H
#define AUXILIARY_FUNCTIONS_H

#include "CSMP_definitions.h"

namespace csmp
{

template<uint32_t> class Model;

/** @name Conversion of sources given per element or per boundary area into nodal sources

    The pressure equation takes its sources at the nodes ('nodal fluid volume source', m3 s-1). These functions
    add to a nodal variable

    - an element variable given per volume (m3 m-3 s-1), weighted with the part of the element volume that
      belongs to each node; the second version multiplies the volume by the 'volume modifier' of the element
      (thickness of a surface element, cross-section of a line element),
    - a nodal variable given per boundary area (m3 m-2 s-1, 'boundary source'), weighted with the boundary area
      that belongs to each node.
*/
//@{
template<uint32_t dim>
void volumeWeightedDistributionOfElementPropertyToNodeAndAdd( Model<dim>&,
                                                              const char* element_property,
                                                              const char* node_property,
                                                              const char* region,
                                                              double multiplication_factor = 1. );

template<uint32_t dim>
void volumeWeightedDistributionOfElementPropertyToNodeAndAdd( Model<dim>&,
                                                              const char* element_property,
                                                              const char* node_property,
                                                              const char* volume_modifier,
                                                              const char* region,
                                                              double multiplication_factor = 1. );

template<uint32_t dim>
void areaWeightedDistributionOfNodePropertyToNodeAndAdd( Model<dim>&,
                                                         const char* nodal_flux,
                                                         const char* nodal_value,
                                                         const char* region = "Model",
                                                         double multiplication_factor = 1.);

//@}

/// sets a scalar node or element variable to zero in the whole model
template<uint32_t dim>
void setPropertyToZero( Model<dim>&, const char* property );

} // end csmp

#endif
