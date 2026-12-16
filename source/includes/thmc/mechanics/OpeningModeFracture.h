// SPDX-FileCopyrightText: © 2026 The CSMP++ project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef OPENING_MODE_FRACTURE_H
#define OPENING_MODE_FRACTURE_H

#include "CSMP_definitions.h"
#include "Point.h"

namespace csmp {

/**
  @brief Two-dimensional (plane strain) opening-mode fracture of length 2a in a linear elastic solid.

  Opening of a crack under the driving stress pf - syy (Pollard & Segall 1987, eq. 8.34; Cruikshank et al. 1991):

      w(x) = 2 (1 - nu) (pf - syy) sqrt(a^2 - x^2) / G,   G = E / (2 (1 + nu))   (note 2(1-nu)/G = 4(1-nu^2)/E)

  Stresses are positive if compressive (syy is the fracture normal stress). The fracture is closed (minimum aperture
  1e-4 m) if syy >= pf; fluid pressures may be zero or negative (e.g. above the water table).
*/
class OpeningModeFracture {
  public:
    OpeningModeFracture();
    OpeningModeFracture( const OpeningModeFracture& );
    /// length = 2a (m), Young's modulus in Pa
    OpeningModeFracture( double length, double Poissons_ratio, double Youngs_modulus );
    ~OpeningModeFracture() {};
  
    void      Length( double length );
    double  Length() const;

    /// maximum aperture w(0) (m); convention: syy, the fracture normal stress, is positive if compressive
    double  CenterAperture( double pf, double syy ) const;
    /// calculates fracture aperture at some distance cx (0..length/2) from the fracture center
    double  Aperture( double pf, double syy, double cx ) const;
    /// returns the (permeability/viscosity) * aperture product a^3 / (12 visc) of the fracture center (cubic law)
    double  Transmissivity( double pf, double syy, double visc ) const;
  
    /// joint volume per unit thickness (m2): integral of w(x) = pi (1 - nu) (pf - syy) a^2 / G
    double  Mode_I_Volume( double pf, double syy ) const;
  
    /// volume of a joint in shear per unit thickness (m2): pi (1 - nu) |sxy| a^2 / G (sliding displacement integral used as volume proxy)
    double  Mode_II_Volume( double sxy ) const;
  
    /// maximum volume in response to tensile and shear stresses
    double  MaximumVolume( double pf, double syy, double sxy ) const;
  
    /// dilatation of a square block of rock with fracture intensity (f/m), and dimensions = frac length^2
    double  Dilatation( double frac_intensity, double pf, double syy, double sxy ) const;
  
    /// 2D construction routines for fracture polygons
    void    SixteenPointConvexHull( double pf,
                                    double syy,
                                    const Point<2>& a, 
                                    const Point<2>& b, std::list<Point<2>>& chain );
                                    
    void    BluntTenPointHull( double pf,
                               double syy,
                               const Point<2>& b,
                               const Point<2>& c, 
                               std::list<Point<2>>& chain );
                                    
    void    RectangleHull( double pf,
                           double syy,
                           Point<2>& b, Point<2>& c,
                           std::list<Point<2>>& chain );                                

    void    RectangleHull( double fixed_aperture,
                           Point<2>& b, Point<2>& c,
                           std::list<Point<2>>& chain );
  private:
    double        nu,        // Poisson's ratio
                  E,         // Young's modulus (Pa)
                  G,         // shear modulus (Pa), G = E / (2 (1 + nu))
                  a,         // half-length of joint (m)
                  x,         // distance from fracture center
                  pos,
                  length;    // fracture length (m)
    const double  MINIMUM_APERTURE;
 };


} // namespace csmp


#endif
