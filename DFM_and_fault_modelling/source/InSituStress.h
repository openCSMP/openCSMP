// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  InSituStress.h
//  CSMP_ReservoirSimulator
//
//
#ifndef IN_SITU_STRESS_H
#define IN_SITU_STRESS_H

#include "TensorVariable.h"
#include "StressRotate.h"
#include "Point.h"

namespace csmp {

/// Andersonian stress regimes (classified from the magnitudes of Sv, SHmax and Shmin)
enum STRESS_REGIME { ISOSTATIC, NORMAL_FAULTING, TRANSTENSIONAL, STRIKE_SLIP, TRANSPRESSIONAL, REVERSE_FAULTING };

std::string  parseStressRegime( STRESS_REGIME );

/** Andersonian stress measurement and suitable utility conversion functions

    @section conventions Conventions

    - model coordinates: x = east, y = up (elevation), z = south (right-handed); in 2D map-view models x = east, y = north
    - Depth() is the true vertical depth (TVD, m, positive downwards) of the stress measurement
    - SampleLocation() is the position of the stress measurement in model coordinates; its y-coordinate is
      an elevation, i.e., not the depth. At any other point of the model the principal stresses are offset
      by rho g (y_sample - y) and the TVD is Depth() + (y_sample - y)
    - compressive stresses are positive; Sv, SH, Sh are normalised by the overburden (lithostatic) pressure
    - Trend() is the azimuth of SHmax in degrees, measured clockwise from north (-z in 3D, +y in 2D map view)
      when looking down; it is stored in [0,180) since the stress axis has no direction (input 0-360 is accepted)

    The stress tensor is rotated once, when the trend is set: CartesianStress() is idempotent and returns the
    same tensor for every call (2D and 3D alike).
*/
class InSituStress {
  public:
      /// initialization: depth = TVD of measurement, rock density, overburden pressure, normalised stresses, azimuth of SHmax
      InSituStress( double depth, double rdensity, double overburden, double Sv, double SH, double Sh, double trend );
      InSituStress( const InSituStress& ) = default;

      /// location of the stress measurement in model coordinates (y = elevation), default (0,-depth,0)
      void SampleLocation( double model_X_is_east, double model_Y_is_elevation, double model_Z_is_south );

      /// the location where the stress measurement was taken
      Point<3U> const& SampleLocation() const;

      /// the TVD of the stress measurement (m, positive downwards)
      void Depth( double tvd );

      /// rotated full stress tensor with principal stresses augmented by offset
      void CartesianStress( TensorVariable<3U>&, double isotatic_stress_offset=0. ) const;

      /// isostatic stress offset rho g (y_sample - y) at elevation y relative to the sample location
      double StressOffsetAt( double model_Y_is_elevation ) const;

      /// TVD at elevation y, i.e., Depth() + (y_sample - y)
      double DepthAt( double model_Y_is_elevation ) const;

      /// compact representation of the (rotated) stress state, read only
      const StressRotate& StressState() const;
      /// overburden (lithostatic) pressure at the site of the measurement = confining pressure
      double OverburdenPressure() const;
      /// TVD of the stress measurement = distance from the seafloor / earth surface (that can be different from the y-coordinate)
      double Depth() const;
      /// vertical stress normalized by overburden pressure (either of sigma1 to 3 depending on stress regime)
      double Sv() const;
      /// maximum horizontal stress, normalized by overburden stress
      double SH() const;
      /// minimum horizontal stress, normalized by overburden stress
      double Sh() const;
      /// azimuth of SHmax in degrees [0,180), clockwise from north looking down (see class documentation)
      double Trend() const;
      /// sets the azimuth of SHmax (degrees, any value; reduced to [0,180)) and rotates the stress state accordingly
      void   Trend( double SH_azimuth_clockwise_from_north );
      /// density of the rock around the site of stress measurement (kg/m3)
      double Density() const;
      /// the stress regime inferred from the magnitudes of the principal stresses
      STRESS_REGIME StressRegime() const;

      /// reports object state
      void Out() const;

      /// output the current stress state in a vector representation at the sample location
      void OutStressTensorToVTK( const std::string& filename ) const;
      /// as previous, but with the vectors scaled by scale_factor
      void OutStressTensorToVTK( const std::string& filename, double scale_factor ) const;

  private:
     InSituStress();
     /// from the internally stored stresses
     STRESS_REGIME  CalculateStressRegime() const;
     double  subsurface_depth_;    ///< TVD of the measurement (m, positive down)
     double  overburden_pressure_; ///< vertical integral over the dry density of the rock
     double  rock_density_;        ///< density at location of sample, for interpolation in vicinity
     double  Sv_, SH_, Sh_,        ///< vertical and horizontal (Andersonian) stresses; SH_ >= Sh_
             trend_azimuth_;       ///< azimuth of SHmax [0,180), clockwise from north
     Point<3U> model_xyz_;         ///< sample location in model coordinates (y = elevation)
     StressRotate  stress_state_;  ///< principal stresses, rotated to trend_azimuth_
     STRESS_REGIME stress_regime_;
 };




// inline functions

// overburden pressure = confining pressure
inline double InSituStress::OverburdenPressure() const
 { return overburden_pressure_; }

// distance from the seafloor / earth surface (that can be different from the y-coordinate)
inline double InSituStress::Depth() const
 { return subsurface_depth_; }

// setting the distance from the seafloor / earth surface (that can be different from the y-coordinate)
inline void InSituStress::Depth( double tvd )
 { subsurface_depth_ = tvd; }

// vertical stress normalized by overburden pressure (either of sigma1 to 3 depending on stress regime)
inline double InSituStress::Sv() const
 { return Sv_; }

// maximum horizontal stress, normalized by overburden stress
inline double InSituStress::SH() const
 { return SH_; }

// minimum horizontal stress, normalized by overburden stress
inline double InSituStress::Sh() const
 { return Sh_; }

// azimuth of SHmax [0,180), clockwise from north
inline double InSituStress::Trend() const
 { return trend_azimuth_; }

// density of the rock around the site of stress measurement (kg/m3)
inline double InSituStress::Density() const
 { return rock_density_; }

// compact representation of the (rotated) stress state
inline const StressRotate& InSituStress::StressState() const
 { return stress_state_; }

// the stress regime inferred from the magnitudes of the principal stresses
inline STRESS_REGIME InSituStress::StressRegime() const
 { return stress_regime_; }


} // end csmp

#endif /* IN_SITU_STRESS_H */
