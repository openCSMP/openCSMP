// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "PermeabilityTensor_Example.h"
#include "ScalarVariable.h"
#include "TensorVariable.h"
#include "VectorVariable.h"

#define DIM 3U

using namespace std;

namespace csmp{

void PermeabilityTensor_Example::Specifications()
{
  SetTitle( "Permeability tensor calculations" );
  SetDifficulty( 1 );
  SetCategory( "Software Functionality" );
  AddAuthor( "P. Lang & S. Azizmohammadi" );
  AddDescription( "source in: PermeabilityTensor_Example.cpp" );
  AddDescription( "General operations with csmp variable types scalar, vector, and tensor" );
  AddDescription( "Darcy flow calculation q = (A/μ) K ∇Φ using a full permeability tensor K" );
  AddDescription( "and a prescribed potential gradient ∇Φ (no minus sign: ∇Φ is taken as the driving gradient)" );
}


/** DARCY FLOW CALCULATIONS USING A PERMEABILITY TENSOR AND POTENTIAL GRADIENT

   | qₓ  |    A   | Kxx Kxy Kxz |  | ∂Φ/∂x |
   | q_y | =  -   | Kyx Kyy Kyz |  | ∂Φ/∂y |
   | q_z |    μ   | Kzx Kzy Kzz |  | ∂Φ/∂z |

   i.e. q = (A/μ) K ∇Φ. Note that the code does not apply the usual minus sign of
   Darcy's law (q = −(A/μ) K ∇Φ); the prescribed gradient is treated as the driving
   potential drop. A = 1 m², μ = 10⁻³ Pa·s, K = diag(10⁻¹², 10⁻¹²/3, 10⁻¹²) m²,
   ∇Φ = (10, 0, 0.1).
*/
void PermeabilityTensor_Example::Run()
{
  // ESTABLISHING OUTPUTSTREAM FROM BASECLASS
  //ostream &cout = *GetStream();

  // creating an empty flow rate vector( 3D - template parameter)
  VectorVariable<DIM> q;
  // which gives us a flow vector with qx, qy, qz

  // creating ScalarVariables for cross sectional area and viscosity respectively
  ScalarVariable a( PLAIN, 1. ), mu( PLAIN, 1.0e-3 );
  //                                        ^^^^^^ CSMP uses SI units, e.g. Pa·s

  // now we prepare for establishing the permeability tensor by creating a
  // cache variable, which will represent our horizontal permeability
  double kHorizontal( 1.0e-12 );
  //                    ^^^^^^ [m²] ≈ 1 Darcy

  // now we establish the permeability tensor, filled with (PLAIN, 0.) values
  TensorVariable<DIM> kTensor( PLAIN, 0. );

  // we set the Kxx and Kzz (horizontal) permeability
  kTensor( 0,0 ) = kHorizontal;
  kTensor( 2,2 ) = kHorizontal;
  // the vertical permeability Kyy (y is vertical here) is set to a third of the horizontal
  kTensor( 1,1 ) = kHorizontal / 3.;

  // next we create the potential gradient vector of our conceptual flow
  VectorVariable<DIM> grad( PLAIN, 0. );
  //                         ^^^^^^^^^ initialize all values
  // ∂Φ/∂x
  grad( 0 ) = 10.;
  // ∂Φ/∂y
  grad( 1 ) = 0.;
  // ∂Φ/∂z
  grad( 2 ) = 0.1;

  // calculating flow vector qᵢ = (A/μ) Σⱼ Kᵢⱼ ∂Φ/∂xⱼ
  for( uint32_t i = 0; i < 3; ++i )
    q( i ) = a() / mu() * (   kTensor( i,0 )*grad( 0 )
                                        + kTensor( i,1 )*grad( 1 )
                                        + kTensor( i,2 )*grad( 2 ) );
  //           ^^^^^        ^^^^^                 ^^^^^             ^^^^^
  // the call operator a(), mu() of a ScalarVariable returns its value; the
  // indexed forms kTensor( i,j ), grad( i ), q( i ) access (and allow
  // manipulation of) the individual components, see above

  // Outputting results
  cout << "\nExample: Cross sectional area: " << a() << endl;
  cout << "\nExample: Fluid viscosity: " << mu() << endl;
  cout << "\nExample: Permeability tensor: \n";
  kTensor.Out();
  cout << "\nExample: Potential gradient: \n";
  grad.Out();
  cout << "\nExample: Resulting flow rates: \n";
  q.Out();

} // end Run

} // csmp

