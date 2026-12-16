// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  InSituStress.cpp
//  CSMP_ReservoirSimulator
//
//

#include <cmath>
#include "InSituStress.h"
#include "Exception.h"
#include "CSMP_physical_constants.h"

namespace csmp {

/// converts the enum to a string that can be printed to stdio or file
std::string  parseStressRegime( STRESS_REGIME stress_regime )
  {
     if ( stress_regime == ISOSTATIC )        return std::string("ISOSTATIC");
     if ( stress_regime == NORMAL_FAULTING )  return std::string("NORMAL_FAULTING");
     if ( stress_regime == TRANSTENSIONAL )   return std::string("TRANSTENSIONAL");
     if ( stress_regime == STRIKE_SLIP )      return std::string("STRIKE_SLIP");
     if ( stress_regime == TRANSPRESSIONAL )  return std::string("TRANSPRESSIONAL");
     if ( stress_regime == REVERSE_FAULTING ) return std::string("REVERSE_FAULTING");
     return std::string("undefined");
  }


namespace {

/// reduces an azimuth in degrees (any value) to the axial range [0,180)
double axialAzimuth( double azimuth )
 {
    double a = std::fmod( azimuth, 180. );
    if ( a < 0. ) a += 180.;
    if ( a >= 180. ) a = 0.;
    return a;
 }

/**
   Unrotated principal stress state: Sv along y (up), Sh along x (east) and SH along z (south = -north),
   i.e., SHmax trends N-S (azimuth 0). StressRotate is used with n1 = vertical, n3 = Sh-axis, so that
   n2 = n3 x n1 = z is the SH-axis. The magnitudes are passed in this order (Sv, SH, Sh) regardless of which
   one is largest: the Cartesian tensor sum_i sigma_i n_i n_i^T does not depend on the ordering, so this
   works for all Andersonian regimes (the labels sigma1..3 of StressRotate then mean Sv, SH, Sh).
*/
StressRotate unrotatedStressState( double Sv, double SH, double Sh, double overburden )
 {
    return StressRotate( Point<3U>(0.,1.,0.), Point<3U>(1.,0.,0.), Sv*overburden, SH*overburden, Sh*overburden );
 }

} // end anonymous namespace


/**  Constructing the stress measurement for any Andersonian stress regime (one principal stress vertical).

    @param depth       true vertical depth (TVD, m, > 0) of the stress measurement
    @param rdensity    rock density (kg/m3) used for the vertical stress gradient
    @param lload       overburden (lithostatic) pressure at the measurement (Pa)
    @param Sv,SH,Sh    vertical, maximum and minimum horizontal stresses normalised by lload (SH >= Sh)
    @param trend       azimuth of SHmax (degrees, clockwise from north looking down; any value, reduced to [0,180))

    The sample location defaults to (0,-depth,0), i.e., a model whose y = 0 is the earth surface; use
    SampleLocation() to place the measurement in the model.
*/
InSituStress::InSituStress(  double depth, double rdensity, double lload, double Sv, double SH, double Sh, double trend )
 : subsurface_depth_(depth),
   overburden_pressure_(lload),
   rock_density_(rdensity),
   Sv_(Sv), SH_(SH), Sh_(Sh),
   trend_azimuth_(0.),
   model_xyz_(0.,-depth,0.),
   stress_state_( unrotatedStressState( Sv, SH, Sh, lload ) ),
   stress_regime_(ISOSTATIC)
 {
    if ( !std::isfinite(depth) or !std::isfinite(rdensity) or !std::isfinite(lload) or !std::isfinite(Sv) or
         !std::isfinite(SH) or !std::isfinite(Sh) or !std::isfinite(trend) )
      throw Exception( ERROR, "InSituStress::InSituStress:", "non-numeric stress input." );
    if ( rdensity <= 0. or lload <= 0. or Sv <= 0. or SH <= 0. or Sh <= 0. )
      throw Exception( ERROR, "InSituStress::InSituStress:",
                       "density, overburden pressure and normalised stresses Sv, SH, Sh must be positive." );
    if ( SH < Sh )
      throw Exception( ERROR, "InSituStress::InSituStress:", "SH (maximum horizontal stress) must not be smaller than Sh." );
    stress_regime_ = CalculateStressRegime();
    Trend( trend );
    Out();
 }



/**
   Andersonian classification from the normalised magnitudes (Anderson 1951; Zoback 2007, ch. 1):

   - normal faulting:   Sv >= SH >= Sh
   - strike-slip:       SH >= Sv >= Sh
   - reverse faulting:  SH >= Sh >= Sv

   Transitional regimes (World Stress Map, Zoback 1992) are assigned where the vertical stress is
   (within 5 %) equal to one of the horizontal stresses:

   - transtensional (normal/strike-slip):  Sv ~ SH > Sh
   - transpressional (strike-slip/thrust): SH > Sh ~ Sv

   All three equal (within 5 %) -> ISOSTATIC.
*/
STRESS_REGIME  InSituStress::CalculateStressRegime() const
 {
    const double rtol(0.05);
    auto equal = [rtol]( double a, double b ) { return std::fabs(a - b) <= rtol * std::max( std::fabs(a), std::fabs(b) ); };

    if ( equal(Sv_,SH_) and equal(SH_,Sh_) and equal(Sv_,Sh_) ) return ISOSTATIC;
    if ( equal(Sv_,SH_) and SH_ > Sh_ ) return TRANSTENSIONAL;
    if ( equal(Sv_,Sh_) and SH_ > Sh_ ) return TRANSPRESSIONAL;
    if ( Sv_ >= SH_ ) return NORMAL_FAULTING;        // Sv >= SH >= Sh
    if ( Sv_ >= Sh_ ) return STRIKE_SLIP;            // SH >  Sv >= Sh
    return REVERSE_FAULTING;                         // SH >= Sh >  Sv

 }  // end CalculateStressRegime



/**
   Sets the azimuth of SHmax and rotates the stress state accordingly (once, here).

   Looking down from +y, StressRotate::Rotate('y',a) turns the z-axis (SH for azimuth 0) into
   (sin a, 0, cos a). The SH-axis for an azimuth theta clockwise from north (-z) is (sin theta, 0, -cos theta)
   ~ (sin(180-theta), 0, cos(180-theta)), hence a = 180 - theta. E.g., theta = 90 puts SH along x (east).
*/
void InSituStress::Trend( double SH_azimuth_clockwise_from_north )
 {
    if ( !std::isfinite(SH_azimuth_clockwise_from_north) )
      throw Exception( ERROR, "InSituStress::Trend:", "non-numeric stress azimuth." );
    trend_azimuth_ = axialAzimuth( SH_azimuth_clockwise_from_north );
    stress_state_.Reset();
    stress_state_.Rotate( 'y', 180. - trend_azimuth_ );
 }



/**
   sets the grid coordinate to the value where the stress measurement was taken.
   The y-coordinate is an elevation; Depth() (TVD) is not changed.
*/
void InSituStress::SampleLocation( double model_X_is_east, double model_Y_is_elevation, double model_Z_is_south )
 {
    model_xyz_.Set( model_X_is_east, model_Y_is_elevation, model_Z_is_south );
 }


/// returns sample location
Point<3U> const&  InSituStress::SampleLocation() const
 { return model_xyz_; }


/// isostatic stress offset relative to the sample location: rho g (y_sample - y), positive below the sample
double InSituStress::StressOffsetAt( double model_Y_is_elevation ) const
 { return rock_density_ * ACC_GRAVITY * (model_xyz_[1] - model_Y_is_elevation); }


/// TVD at the given elevation
double InSituStress::DepthAt( double model_Y_is_elevation ) const
 { return subsurface_depth_ + (model_xyz_[1] - model_Y_is_elevation); }



/**  CartesianStress

   Full stress tensor of the (already rotated) Andersonian stress state.
   The principal stresses are augmented by stress_offset to take into account the vertical
   offset of the location of interest from that of the stress measurement (see StressOffsetAt()).

   @param ts  cartesian stress tensor into which the resulting stress state is returned.
   @param stress_offset  difference in overburden stress as compared with sample location.
*/
void InSituStress::CartesianStress( TensorVariable<3U>& ts, double stress_offset ) const
 {
     stress_state_.CartesianStressTensor( ts, stress_offset );
 }



/// outputs the principal stress axes as vectors placed at the sample location
void InSituStress::OutStressTensorToVTK(  const std::string& filename ) const
 {
     stress_state_.OutputToVTK( filename, model_xyz_ );
 }


/// as previous, but scaling the vectors (vector colours: red = Sv, green = SH, blue/black = Sh)
void InSituStress::OutStressTensorToVTK(  const std::string& filename, double scale_factor ) const
 {
     stress_state_.OutputToVTK( filename, model_xyz_, scale_factor );
 }



void InSituStress::Out() const
 {
    std::cout <<"\n\nInSituStress::Out:  current state (at the site of the stress measurement): ";
    std::cout <<"\n\tsub-surface depth (TVD, m):\t\t"<< Depth();
    std::cout <<"\n\tsample location (x,y=elevation,z):\t"<< model_xyz_[0] <<" "<< model_xyz_[1] <<" "<< model_xyz_[2];
    std::cout <<"\n\toverburden pressure:\t\t\t"<< OverburdenPressure();
    std::cout <<"\n\tSHmax azimuth (cw from north):\t\t"<< Trend();
    std::cout <<"\n\tnormalized vertical stress:\t\t"<< Sv();
    std::cout <<"\n\tSH-max, maximum horizontal stress:\t"<< SH();
    std::cout <<"\n\tSh-min, minimum horizontal stress:\t"<< Sh();
    std::cout <<"\n\tambient rock density:\t\t\t"<< Density();
    std::cout <<"\n\tstress regime:\t\t\t\t"<< parseStressRegime(StressRegime()) << std::endl;
 }


} // end csmp
