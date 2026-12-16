// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  convertANSYS_to_CSMP_model.h
//  CSMP_DFM_Upscaling
//
//

#ifndef convertANSYS_to_CSMP_model_H
#define convertANSYS_to_CSMP_model_H

#include <iostream>

namespace csmp {

  /**
      read in the *.asc, *.dat, *-regions.txt and *-configuration.txt files and build native CSMP model from them
      @return true if the CSMP binary model was written, false (and nothing written) if the conversion failed
  */
  bool convertANSYS3DToCSMPModel( const char* ansys_model_input_deck, const char* var_file_name );

  /// as above, for two-dimensional models; also checks that the fracture regions consist of line elements
  bool convertANSYS2DToCSMPModel( const char* ansys_model_input_deck, const char* var_file_name );

}



#endif 
