// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  FaultFlowPropertyCalculator.cpp
//  CSMP_ReservoirSimulator
//
//
#include "Model.h"
#include "ErrorHandler.h"
#include "Standard_IO_Handler.h"
#include "mechanics.h"
#include "MechanicalProperties.h"
#include "FaultFlowPropertyCalculator.h"
#include "SteadyStateDiffusor.h"
#include "CSMP_physical_constants.h"
#include "DeformationInducedPermeability.h"
#include "OpeningModeFracture.h"

using namespace std;

namespace csmp {


/**
    Background permeability of tectonically-active portions of the continental crust  
   (Manning and Ingebritsen, 1999, Rev. Geophysics 37, 127-150):  log10 k = -14 - 3.2 log10( z / km )
   
    returns permeability (m2) as a function of subsurface depth z (TVD, m > 0).
*/
double  backgroundPermeabilityManningIngebritsen99( double subsurface_depth )
{
   if ( !(subsurface_depth > 0.) )
     throw csmp::Exception( ERROR, "backgroundPermeabilityManningIngebritsen99:", "subsurface depth (TVD) must be positive." );
   double temp = std::log10(0.001 * subsurface_depth);
   return std::pow( 10., -14. - 3.22 * temp);
}



namespace {

/// converts the stored value of the variable 'failure' to the code of the library enum FAILURE
FAILURE failureCode( double failure_variable_value )
 {
    const long code = std::lround( failure_variable_value );
    if ( code < static_cast<long>(COMPRESSIVE) or code > static_cast<long>(MODE1_FRACTURE) )
      throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator:", "'failure' diagnostics were not recognized (valid range: -1 to 4)." );
    return static_cast<FAILURE>( code );
 }


/// range of a set of values and the normalised position w = (v - min)/(max - min) in [0,1] of a value in it
struct ValueRange {
   void   Add( double v ) { min_ = std::min( min_, v ); max_ = std::max( max_, v ); n_++; }
   bool   Empty() const { return n_ == 0U; }
   /// clamped to [0,1]; 0.5 if the range vanishes (or is empty)
   double Weight( double v ) const {
       const double range = max_ - min_;
       if ( n_ == 0U or !(range > 1.0e-12 * std::max( fabs(max_), 1. )) ) return 0.5;
       return std::clamp( (v - min_) / range, 0., 1. );
     }
   double  min_{DBL_MAX}, max_{-DBL_MAX};
   size_t  n_{0U};
};


/// weighted harmonic mean of two positive permeabilities, weight w in [0,1] given to k1
double harmonicMean( double w, double k1, double k2 )
 {
    return 1. / ( w / k1 + (1. - w) / k2 );
 }


/// unit normal of a surface (3D) or line (2D) element; in 2D (map view, y = north) returned as (nx, 0, -ny) in 3D
template<uint32_t dim>
Point<3U> unitNormalOf( const Element<dim>* e )
 {
    if constexpr ( dim == 3 ) {
         if ( e->FE_Type() == ISOPARAMETRIC_LINEAR_QUADRILATERAL )
           return normalAtFacetCenter( e->N(0)->Coordinate(), e->N(1)->Coordinate(),
                                       e->N(2)->Coordinate(), e->N(3)->Coordinate() );
         if ( e->FE_Type() == ISOPARAMETRIC_LINEAR_TRIANGLE )
           return normalOfTriangle( e->N(0)->Coordinate(), e->N(1)->Coordinate(), e->N(2)->Coordinate() );
      }
    else if constexpr ( dim == 2 ) {
         if ( e->FE_Type() == ISOPARAMETRIC_LINEAR_BAR ) {
              const Point<2U> n = e->UnitNormal();
              return Point<3U>( n[0], 0., -n[1] );
           }
      }
    throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator: attempt to compute the normal of an element that is not a fault/fracture element",
                           "(surface element in 3D, line element in 2D)." );
 }

} // end anonymous namespace




/**   DistanceToPerimeter()

For each element of the fault region, the shortest distance
of its barycenter to the model boundary is computed. 
This is an analytical calculation
that does not involve any PDE integration.

@param model reference to the current model
@param fault lower-dimensional region to which the calculation is applied
@param distance_to_tipline_variable of the variable into which the resulting scalar is returned.

Shortest point-to-boundary distances are returned into the 'radius'
variable which must be placed on the element.

The function returns the maximum distance of any element barycenter from the tipline.

@section Application Application

The tipline distance is an important parameter in semi-analytical fracture aperture calculations.

@attention works only for stand-alone contiguous regions; else other nearby
objects will be considered as well.

@attention if the region is a curved surface, the tipline distance 
approximation is not accurate.


@section Messages Messages

Method reports if the output property does not have the right
placement and type.

*/
template<uint32_t dim>
double  FaultFlowPropertyCalculator<dim>::DistanceToPerimeter( Model<dim>& model,
                                                               const char* fault,
                                                               const char* distance_to_tipline_variable )
 {
     if ( model.Database().Type(distance_to_tipline_variable) != SCALAR or 
          model.Database().Placement(distance_to_tipline_variable) != ELEMENT )
       throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::DistanceToPerimeter: property '",
                              distance_to_tipline_variable, "' must be a scalar property placed on the element." );
   
    Region<dim>& gr = model.Region( fault );
    const csmp::Index  fi_key = model.Database().StorageKey(distance_to_tipline_variable);
   
    if ( (gr.Nodes() - gr.InteriorNodes()) < 1 )
      throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::DistanceToPerimeter: fault '",
                             fault, "' has no perimeter nodes?!" );
   
    // for each element barycenter inside the region, find the minimum distance to the region boundary
    double  rmax(0.);
    for (  auto it=gr.CellsBegin(); it!=gr.CellsEnd(); ++it )
      {
         // getting the element's barycentre
         Point<dim> bctr = (*it)->BaryCenter();
         double  rmin(DBL_MAX);
         for ( auto nit=gr.PerimeterNodesBegin(); nit!=gr.NodesEnd(); ++nit ) {
              double distance = ((*nit)->Coordinate() - bctr).Length();
              rmin = std::min( rmin, distance );
           }
         // storing the result
         (*it)->Store( fi_key, makeScalar(FIELD_DATA,rmin) );
         rmax = std::max( rmax, rmin );
      }

    printRangeOfVariable( model, fault, distance_to_tipline_variable, true );
    return rmax;

 } // end DistanceToPerimeter






/**  DistanceFromCenter

Using the 'shortest distance to fault tip' variable,
this method identifies the centerline / plane through the current
region = fault. In the case of a circle this will just be a point.

The distance of each node point to the farthest margin is
computed and output to the target variable.

@param model csmp model
@param fault_region name of the region of surface elements to which the computation shall be applied.
@param distance_to_tipline_variable the variable that tracks the distance from the fault center
@param distance_from_center_variable the 'shortest distance to fault tip' variable computed by ShortestDistanceToTipLine().

@return Method returns 1/2 of the maximum dimension of the region. If the
computation cannot be performed NaN is returned.

@section Implementation Implementation

Relies on the distance field computed with ShortestDistanceToTipLine().

@section application Application

Implemented for semi-analytical fracture aperture calculations.

@section messages Messages

If a region only contains a single element, it is valid,
yet the tipline distance is going to be very small.
In this case a warning message is issued.

The method tests for appropriate placement of the input and 
output variables. 

@test O.K. SKM 27/8/2014

*/
template<uint32_t dim>
double  FaultFlowPropertyCalculator<dim>::DistanceFromCenter( Model<dim>& model,
                                                              const char* fault_region,
                                                              const char* distance_to_tipline_variable,
                                                              const char* distance_from_center_variable )
 {
    if ( model.Database().Type(distance_to_tipline_variable) != SCALAR or 
         model.Database().Placement(distance_to_tipline_variable) != ELEMENT )
      throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::DistanceFromCenter: property '",
                             distance_to_tipline_variable, "' must be a scalar element property." );

    if ( model.Database().Type(distance_from_center_variable) != SCALAR or
         model.Database().Placement(distance_from_center_variable) != ELEMENT )
      throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::DistanceFromCenter: property '",
                             distance_from_center_variable, "' must be a scalar element property." );

    Region<dim>& gr = model.Region( fault_region );

    ErrorHandler&  csmp_error( ErrorHandler::Instance() );
    // has the input variable meaningful values?
    if ( gr.Cells() == 1U )
      csmp_error.Note( WARNING, "FaultFlowPropertyCalculator<dim>::DistanceFromCenter:", fault_region,
                        "region only contains a single element; result variable will be zero." );
    else {
        double  rmin, rmax;
        gr.MinMaxOf( distance_to_tipline_variable, rmin, rmax );
        // the distance can never be zero and should not be larger than 1000-km
        const double largest_distance(1.0e6);
        if ( rmin < 0. or rmax > largest_distance ) {
             cerr<< "\n "<< distance_to_tipline_variable<< " max = "<< rmax<<endl;
             cerr<< "\n "<< distance_to_tipline_variable<< " min = "<< rmin<<endl;
             cerr<< "\n "<< "versus rmax_limit = "<< largest_distance <<endl;
             csmp_error.Note( ERROR, "FaultFlowPropertyCalculator<dim>::DistanceFromCenter: input property '", distance_to_tipline_variable, "' has erratic values." );
             return strtod("NAN",NULL);
          }
      }

    const csmp::Index  ra_key = model.Database().StorageKey(distance_to_tipline_variable);
    const csmp::Index  gm_key = model.Database().StorageKey(distance_from_center_variable);
    double           quot, distance, max_quot, target_distance;
    
    // for each element barycenter point inside the region, find minimum distance to center line
    // -----------------------------------------------------------------------------------------
    // TODO: SKM: this is a typical N-squared operation that gets very slow! - use other algorithm
    // distance is found by maximizing the quotient value / distance
    const double tolerance(1.0e-6);
    double  min_distance(DBL_MAX);
    for ( auto it=gr.CellsBegin(); it!=gr.CellsEnd(); it++ )
      {
         max_quot = target_distance = 0.;
         for ( auto eit=gr.CellsBegin(); eit!=gr.CellsEnd(); eit++ ) {
              distance = ((*eit)->BaryCenter() - (*it)->BaryCenter()).Length();
              quot = distance / std::max( tolerance, (*it)->Read( ra_key ) );  
              if ( quot > max_quot ) {
                   max_quot        = quot;
                   target_distance = distance;
                }
           }
         // storing the result  
         (*it)->Store( gm_key, makeScalar(FIELD_DATA,target_distance) );
         min_distance = std::min( min_distance, target_distance );
      }

    // now the distance is reduced by its minimum value
    for ( auto it=gr.CellsBegin(); it!=gr.CellsEnd(); it++ ) {
         double  distance_from_center((*it)->Read( gm_key ));
         distance_from_center -= min_distance;
         (*it)->Store( gm_key, makeScalar(FIELD_DATA,distance_from_center) );
      } 

    return printRangeOfVariable( model, fault_region, distance_from_center_variable, true );

 } // end DistanceFromCenter







/**  CalculateTipAndCenterLineDistances

     Contours faults with distance from tipline and centerline attributes
     and returms the maximum radius of the fault.
     
     @attention centerline distance is interpreted correctly only for contiguous (stand-alone) fault patches
*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::CalculateTipAndCenterLineDistances( Model<dim>& model, const set<string>& faults )
 {
    const string  distance_to_tipline_variable("tipline distance");
    const string  distance_from_center_variable("centerline distance");
   
    const csmp::Index  fzs_key = model.Database().StorageKey("fault size");
 
    for ( set<string>::const_iterator ft=faults.begin(); ft!=faults.end(); ++ft ) 
      {
         assert( (*ft) != "Model" );
         // calculates largest distance of any element barycenter to object perimeter and returns it
         double max_distance = DistanceToPerimeter( model, (*ft).c_str(), distance_to_tipline_variable.c_str() );

         // computes shortest distance of any element barycenter to center of region
         double distance_from_barycentre = DistanceFromCenter( model, (*ft).c_str(),
                                                                 distance_to_tipline_variable.c_str(),
                                                                 distance_from_center_variable.c_str() );
        
         // maximum center distance is stored in variable 'fault size'
         model.Region( (*ft).c_str() ).Store( fzs_key, makeScalar(PLAIN, max_distance * 2.) );
         cout <<"\nFaultFlowPropertyCalculator<dim>::CalculateTipAndCenterLineDistances: fault '"<< (*ft); 
         cout <<"' \n\tmax distance to tipline (m): "<< max_distance;
         cout <<", \n\tmax distance from fault barycenter (m): "<< distance_from_barycentre << endl;
      }

 } // end CalculateTipAndCenterLineDistances








/** 

Evaluates shear-, normal- and effective stress acting on fractures, then evaluate failure criteria.

Evaluates failure potential of fracture- or fault planes from the in situ stress
using the method 'EvaluateFailureCriteria()', which sets the variable 'failure' to a code
of the library enum csmp::FAILURE (see there for the criteria and their precedence).

Input variables are read from each region: 'shear modulus', 'Poissons ratio', 'Youngs modulus',
'tensile strength', 'friction coefficient', 'cohesion', 'unconfined compressive strength'.

The isostatic stress offset of each element relative to the stress measurement is computed from
InSituStress::SampleLocation() (see EvaluateFailureCriteria()); set it before calling this method.

*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::EvaluateStressesAndFailurePotential( Model<dim>& model,
                                                                            const set<string>& fractures,
                                                                            const InSituStress& stress )
 {
    ErrorHandler&  csmp_error( ErrorHandler::Instance() );
   
    // informing the user about the vertical offset of the stress measurement from the model barycenter
    if constexpr ( dim == 3 ) {
          const Point<dim> model_barycenter = centerOfGravity( model );
          const double offset = fabs( model_barycenter[1] - stress.SampleLocation()[1] );
          if ( offset > 100. )
            cout <<"\nFaultFlowPropertyCalculator<dim>::EvaluateStressesAndFailurePotential: the stress measurement (y = "
                 << stress.SampleLocation()[1] <<") is vertically offset by "<< offset <<" m from the model barycenter;"
                 <<" stresses are extrapolated with rho g dy (rho = "<< stress.Density() <<" kg/m3).\n";
      }
   
    // input variables
    const csmp::Index  E_key(model.Database().StorageKey("Youngs modulus"));
    const csmp::Index  sxy_key(model.Database().StorageKey("shear modulus"));
    const csmp::Index  Poi_key(model.Database().StorageKey("Poissons ratio"));
    const csmp::Index  Ts_key(model.Database().StorageKey("tensile strength"));
    const csmp::Index  UCS_key(model.Database().StorageKey("unconfined compressive strength"));
    const csmp::Index  fric_key(model.Database().StorageKey("friction coefficient"));
    const csmp::Index  coh_key(model.Database().StorageKey("cohesion"));
   
    // resetting all failure modes
    model.InputPropertyValue( "failure", makeScalar(INIT_COND,static_cast<double>(NONE)) );
   
    for ( set<string>::const_iterator ft=fractures.begin(); ft!=fractures.end(); ++ft )
      {
         csmp::Region<dim>&    gref = model.Region((*ft).c_str());
         // number of spatial element dims in region, highest element dim
         pair<int32_t,int32_t> region_dim = gref.ElementSpatialDimensions();
         if ( region_dim.first != 1 or region_dim.second != static_cast<int32_t>(dim) - 1 ) {
              csmp_error.Note( ERROR, "FaultFlowPropertyCalculator<dim>::EvaluateStressesAndFailurePotential:", (*ft).c_str(),
                               (dim == 3) ? "failure criteria can only be evaluated on surface elements; nothing was done for this region"
                                          : "failure criteria can only be evaluated on line elements; nothing was done for this region" );
              continue;
           }

         // read mechanical properties from regions
         // ---------------------------------------
         double  G = gref.Read( sxy_key );            // G = shear modulus = modulus of rigidity
         double  nu = gref.Read( Poi_key );           // nu = Poisson's ratio
         double  E = gref.Read( E_key );              // E = Young's modulus
         double  K(G*((2.*(1.+nu))/(3.*(1.-2.*nu)))); // K = bulk modulus = 2G(1+nu)/(3(1-2nu))
         double  TS = gref.Read( Ts_key );            // TS = tensile strength
         double  mu  = gref.Read( fric_key );         // mu = friction coefficient
         MechanicalProperties  rprops( E, K, nu, TS, mu );
         rprops.G_ = G;
         rprops.C_ = gref.Read( coh_key );            // C = cohesive strength
         rprops.UCS_ = gref.Read( UCS_key );          // UCS = unconfined compressive strength

         // evaluate stresses and failure criteria
         // --------------------------------------
         // failure potential called 'failure' is assessed element by element considering
         // "overburden stress", "shear stress", "normal stress", "effective stress", "failure", "slip patch area"
         EvaluateFailureCriteria( model, rprops, (*ft).c_str(), stress );
        
      } // end region loop
      
 } // end EvaluateStressesAndFailurePotential








/**  EvaluateFailureAndDilatation

Evaluates failure potential of fracture- or fault planes from the in situ stress
using the method 'EvaluateFailureCriteria()' (codes of csmp::FAILURE in variable 'failure').

Calculation of fault dilatation
-------------------------------

Based on the assumption that fault width is determined by Riedel shears 
(second or third order fractures that branch at the friction angle phi = atan(mu) into the rock
adjacent to the fault trace), the length of a fracture that traverses the half-width w/2 of the
fault zone at the angle phi is

     L = (w/2) / sin(phi)

and its volume (thus the dilatation of the fault zone with the given 'fracture intensity')
is calculated with the opening-mode fracture model (OpeningModeFracture::Dilatation(), extended
Mode I criterion of Cruikshank et al., 1991) from the normal stress, the fluid pressure and the
shear stress: in opening/tensile failure the Mode I volume governs, in sliding/shear failure
(where the effective normal stress is compressive) the Mode II (shear) volume.
Compressive failure destroys the porosity down to a residual value (negative dilatation).

Results are returned into the variable 'dilatation'. The fault zone width w is read from 'thickness'.

@attention for the algorithms to work properly each fracture or fault region
must only include discontiguous structures, ie., not conjugate crossing or 
multi-orientation groups of structures.

*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::EvaluateFailureAndDilatation( Model<dim>& model,
                                                                     const set<string>& faults,
                                                                     const MechanicalProperties& rprops,
                                                                     const InSituStress& stress,
                                                                     bool recompute_hydrostatic_fluid_pressure )
 {
    // input variables
    const csmp::Index  fai_key(model.Database().StorageKey("failure"));
    const csmp::Index  phi_key(model.Database().StorageKey("porosity"));
    const csmp::Index  thi_key(model.Database().StorageKey("thickness"));
    const csmp::Index  int_key(model.Database().StorageKey("fracture intensity"));
    const csmp::Index  sxy_key(model.Database().StorageKey("shear stress"));
    // output variables
    const csmp::Index  sn_key(model.Database().StorageKey("normal stress"));
    const csmp::Index  pf_key(model.Database().StorageKey("fluid pressure"));
    const csmp::Index  dil_key(model.Database().StorageKey("dilatation"));

    const double     phi_residual(0.00001);
    double           dilatation(0.);
    size_t           elements_without_width(0U);

    // friction angle at which the Riedel fractures branch from the fault trace
    const double  sin_friction_angle = std::sin( std::atan( rprops.mu_ ) );
    if ( sin_friction_angle <= 0. )
      throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::EvaluateFailureAndDilatation:",
                             "the friction coefficient must be positive." );

    // 1. constructing a Mode I fracture, that is later used to evaluate the dilatation
    //    of Riedel shears and fractures traversing the fault at the friction angle
    // ----------------------------------------------------------------------------
    //                            length   Poisson's ratio, Young's modulus
    OpeningModeFracture  fracture( 100.,   rprops.nu_,       rprops.E_ );

    // initializing the variables 'dilatation' and 'failure' to zero on the faults passed in only, so that results of
    // calls for other faults (e.g. a fault-by-fault evaluation with different rock properties) are kept
    for ( const auto& fault : faults ) {
          model.Region( fault.c_str() ).InputPropertyValue( "dilatation", makeScalar(INIT_COND,0.) );
          model.Region( fault.c_str() ).InputPropertyValue( "failure", makeScalar(INIT_COND,static_cast<double>(NONE)) );
       }
    if ( recompute_hydrostatic_fluid_pressure ) {
          cout <<"\nFaultFlowPropertyCalculator<dim>::EvaluateFailureAndDilatation: ";
          cout <<"To compute hydrostatic pf gradient; enter fluid pressure at model top (Pa): ";
          double pf_model_top;
          if ( !(cin >> pf_model_top) )
            throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::EvaluateFailureAndDilatation:", "could not read fluid pressure." );
          CalculateLinearFluidPressure( model, pf_model_top, 1000. );
          cout <<"\n\n\tRecomputed 'fluid pressure' assuming it is hydrostatic (rho_f=1000kg/m3).\n";
          printRangeOfVariable( model,"fluid pressure", true );
      }
   
    // 2. apply failure criteria on all fault surface elements and calculate
    //    the dilatation of critically stressed fault segments
    // -------------------------------------------------------
    for ( set<string>::const_iterator ft=faults.begin(); ft!=faults.end(); ++ft ) 
      {
         csmp::Region<dim>&  gref = model.Region((*ft).c_str());

         // diagnosing failure potential of current element
         // computes: "overburden stress", "shear stress", "normal stress", "effective stress", "failure", "slip patch area"
         EvaluateFailureCriteria( model, rprops, (*ft).c_str(), stress );

         const auto it_end(gref.CellsEnd());
         for ( auto it=gref.CellsBegin(); it!=it_end; ++it )
           {
              // reading variable 'failure' to guide dilatation calculation
              const FAILURE failure_type = failureCode( (*it)->Read( fai_key ) );
             
              // case 1: if fault patch is stable there is no dilatation
              if ( failure_type == NONE ) {
                   (*it)->Store( dil_key, makeScalar(PLAIN,0.) );
                   continue;
                }
              // case 2: compressive failure is assumed to destroy current porosity down to residual value
              //         this is used to calculate negative dilatation
              if ( failure_type == COMPRESSIVE ) {
                   dilatation = -std::max( 0., (*it)->Read( phi_key ) - phi_residual );
                   (*it)->Store( dil_key, makeScalar(PLAIN,dilatation) );
                   continue;
                }

              // case 3: opening / tensile failure (Mode I governs) or sliding / shear failure (Mode II governs):
              //         dilatation due to the volume of a network of fault-traversing fractures with given intensity
              //         (to calculate this, a block of rock with a size of the fracture length is assumed)
              // length of the fault-traversing fractures: L = (w/2) / sin(friction angle)
              const double fault_half_width = (*it)->Read( thi_key ) / 2.;
              if ( fault_half_width <= 0. ) {
                   elements_without_width++;
                   (*it)->Store( dil_key, makeScalar(PLAIN,0.) );
                   continue;
                }
              fracture.Length( fault_half_width / sin_friction_angle );

              const double syy = (*it)->Read( sn_key );
              const double shear_stress = fabs( (*it)->Read( sxy_key ) );
              const double frac_intensity = std::max( 0., (*it)->Read( int_key ) );
              ScalarVariable pf;
              (*it)->PropertyValueAtBaryCenter( pf_key, pf );

              dilatation = fracture.Dilatation( frac_intensity, pf(), syy, shear_stress );
              (*it)->Store( dil_key, makeScalar(PLAIN,dilatation) );
           }
        
      } // end region loop

    if ( elements_without_width > 0U )
      ErrorHandler::Instance().Note( WARNING, "FaultFlowPropertyCalculator<dim>::EvaluateFailureAndDilatation:",
                                     "failed elements without 'thickness' (fault zone width) were assigned zero dilatation." );
      
 } // end EvaluateFailureAndDilatation






/**
    Semi-analytic aperture model that uses maximum fracture dimension to compute constant aperture value
    that gets stored to variable 'thickness'.

    The aperture is the maximum (center) opening of the elliptical crack of Cruikshank et al. (1991),
    eqn. 4a with x = 0 (plane strain, Pollard & Segall 1987), with compressive stress positive:

        W = 2 (pf - syy) (1 - nu) a / G

    where a = largest tipline distance of the fracture (half-length) and G = shear modulus. This is the
    same relation as in VariableFractureApertureFromCruikshankModel() (note 2(1-nu)/G = 4(1-nu^2)/E).
    
    Input parameters read from the model: 'tipline distance', 'failure', 'shear modulus', 'Poissons ratio', 'normal stress', 'fluid pressure'

    Output parameters written to model: aperture called 'thickness' and 'permeability'
    
    @attention minimum aperture is limited to original value.
 
*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::ConstantFractureApertureFromCruikshankModel( Model<dim>& model,
                                                                                    const set<string>& fractures )
 {
    // input variables
    const csmp::Index  fai_key(model.Database().StorageKey("failure"));
    const csmp::Index  syy_key(model.Database().StorageKey("normal stress"));
    const csmp::Index  pf_key(model.Database().StorageKey("fluid pressure"));
    ScalarVariable     pf;
    // regional properties
    const csmp::Index  Poi_key(model.Database().StorageKey("Poissons ratio"));
    const csmp::Index  G_key(model.Database().StorageKey("shear modulus"));
    // output variables
    const csmp::Index  thi_key(model.Database().StorageKey("thickness")); // = aperture
    const csmp::Index  kef_key(model.Database().StorageKey("permeability"));
    double           radius_min, radius_max;
   
    for ( set<string>::const_iterator ft=fractures.begin(); ft!=fractures.end(); ++ft )
      {
         csmp::Region<dim>&  gref = model.Region((*ft).c_str());
         // getting the size of the fractures
         gref.MinMaxOf( "tipline distance", radius_min, radius_max );
         const double nu = gref.Read( Poi_key );
         const double G  = gref.Read( G_key ); // shear modulus

         const auto it_end(gref.CellsEnd());
         for ( auto it=gref.CellsBegin(); it!=it_end; ++it )
           {
              // reading variable 'failure' to guide dilatation calculation
              const FAILURE failure_type = failureCode( (*it)->Read( fai_key ) );

              // computing aperture in center of failed (sliding, sheared, opened) fractures
              if ( failure_type > NONE ) {
                   const double syy = (*it)->Read( syy_key );
                   const double original_aperture = (*it)->Read( thi_key );
                   (*it)->PropertyValueAtBaryCenter( pf_key, pf );
                   // fracture aperture stored as thickness (Cruikshank et al. 1991, eqn. 4a at x = 0)
                   const double W = 2. * (pf() - syy) * ((1. - nu) / G) * radius_max;
                   const double apt = std::max( W, original_aperture );
                   (*it)->Store( thi_key, makeScalar( (*it)->Status(thi_key), apt ) );
                   // fracture permeability from parallel-plate law
                   (*it)->Store( kef_key, makeScalar( (*it)->Status(kef_key), (apt*apt)/12. ) );
                }
           }
        
      } // end region loop

 } // end ConstantFractureApertureFromCruikshankModel








/**
     Semi-analytic aperture model computing values from distance to fracture tip and centerline

     fracture opening, W = aperture: Cruikshank et al., 91, p. 873, eqn. 4a, but compressive stress is positive
     (plane strain, Pollard & Segall 1987, p. 300; mu = shear modulus)

     dx = distance from the center of the fracture
     r  = frac_radius_max
 
        W = 2. * (-syy + pf) * ((1. - nu) / mu) * sqrt(r * r - dx * dx)
     
     fracture shear displacement, U: Cruikshank et al., 91, p. 873, eqn. 4b
        
        U = 2. * sxy * ((1. - nu) / mu) * sqrt(r * r - dx * dx)
     
     The ratio of the displacements equals the ratio of the driving stresses, U/W = sxy/(syy+p) (eqn. 4c);
     for the kinked faulted joint of their Fig. 5 (Moab Member, Arches N.P.) U/W ~ -0.4, i.e., |W| = |U| / 0.4.
     This 'Moab' ratio is used to get the minimum dilatation due to shear:
     
        W = std::max( W, |U| / 0.4 );
 
     @attention the minimum aperture is limited to the original aperture value.
*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::VariableFractureApertureFromCruikshankModel( Model<dim>& model, const set<string>& fractures )
 {
    // input variables
    const csmp::Index  tdx_key(model.Database().StorageKey("tipline distance"));
    const csmp::Index  fai_key(model.Database().StorageKey("failure"));
    const csmp::Index  syy_key(model.Database().StorageKey("normal stress"));
    const csmp::Index  sxy_key(model.Database().StorageKey("shear stress"));
    const csmp::Index  pf_key(model.Database().StorageKey("fluid pressure"));
    ScalarVariable     pf;
    // regional properties
    const csmp::Index  Poi_key(model.Database().StorageKey("Poissons ratio"));
    const csmp::Index  G_key(model.Database().StorageKey("shear modulus"));
    // output variables
    const csmp::Index  thi_key(model.Database().StorageKey("thickness")); // = aperture
    const csmp::Index  kef_key(model.Database().StorageKey("permeability"));
    double           radius_min, radius_max;
   
    // |U|/|W| = 0.4: Cruikshank et al., 1991, p. 873, eqn. 4c, used to compute minimum dilatation by shear
    const double  UW_ratio(0.4);

    for ( set<string>::const_iterator ft=fractures.begin(); ft!=fractures.end(); ++ft )
      {
         csmp::Region<dim>&  gref = model.Region((*ft).c_str());
         // getting the size of the fractures
         gref.MinMaxOf( "tipline distance", radius_min, radius_max );
        
         // getting the size of the elliptical fracture
         // and the material properties required by semi-analytical crack model
         const double nu = gref.Read( Poi_key );
         const double mu = gref.Read( G_key ); // shear modulus

         const auto it_end(gref.CellsEnd());
         for ( auto it=gref.CellsBegin(); it!=it_end; ++it )
           {
              // reading variable 'failure' to guide dilatation calculation
              const FAILURE failure_type = failureCode( (*it)->Read( fai_key ) );
             
              // computing aperture: fluid pressure is treated as negative as it counteracts normal stress
              // Note: if there is no dilatation, the original aperture is kept
              if ( failure_type > NONE ) {
                   const double syy = (*it)->Read( syy_key );
                   const double sxy = (*it)->Read( sxy_key );
                   const double original_aperture((*it)->Read(thi_key));

                   // interpolating fluid pressure to fracture center
                   (*it)->PropertyValueAtBaryCenter( pf_key, pf );

                   // distance from the center of the fracture
                   const double dx = std::max( 0., radius_max - (*it)->Read(tdx_key) );
                   const double half_chord = sqrt( std::max( 0., radius_max * radius_max - dx * dx ) );
                   // fracture opening, W: Cruikshank et al., 91, p. 873, eqn. 4a, but compressive stress is positive
                   double W = 2. * (-syy + pf()) * ((1. - nu) / mu) * half_chord;
                   // fracture shear displacement, U: Cruikshank et al., 91, p. 873, eqn. 4b
                   const double U = 2. * sxy * ((1. - nu) / mu) * half_chord;
                   // Moab ratio |U/W| = 0.4: Cruikshank et al., 91, p. 873, eqn. 4c (minimum dilatation due to shear)
                   W = std::max( W, fabs(U) / UW_ratio );
                
                   // limiting minimum aperture by original value, TODO: is there a better way?
                   W = std::max( W, original_aperture );
                   (*it)->Store( thi_key, makeScalar( (*it)->Status(thi_key), W ) );

                   // fracture permeability from parallel-plate law
                   (*it)->Store( kef_key, makeScalar( (*it)->Status(kef_key), (W*W)/12. ) );
                }
           }
        
      } // end region loop

 } // end VariableFractureApertureFromCruikshankModel

  
  
  


/**
    Similar to VariableFractureApertureFromCruikshankModel, but in stead of the tipline distance,
    the centerline distance is used. 
    This has the effect that an aperture of zero is arrived at only at the most remove tips of the elongated
    fractures, elswhere the fracture is open.
    
    This option makes sense for bed-confined rectangular fractures that completely fragment the layer.
    It addresses the case documented by mineral veins, where the fractures are open along the bed boundaries.
*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::VariableApertureForElongatedFractures( Model<dim>& model, const set<string>& fractures )
 {
    // input variables
    const csmp::Index  cdx_key(model.Database().StorageKey("centerline distance"));
    const csmp::Index  fai_key(model.Database().StorageKey("failure"));
    const csmp::Index  syy_key(model.Database().StorageKey("normal stress"));
    const csmp::Index  sxy_key(model.Database().StorageKey("shear stress"));
    const csmp::Index  pf_key(model.Database().StorageKey("fluid pressure"));
    ScalarVariable     pf;
    // regional properties
    const csmp::Index  Poi_key(model.Database().StorageKey("Poissons ratio"));
    const csmp::Index  G_key(model.Database().StorageKey("shear modulus"));
    // output variables
    const csmp::Index  thi_key(model.Database().StorageKey("thickness")); // = aperture
    const csmp::Index  kef_key(model.Database().StorageKey("permeability"));
    double           radius_min, radius_max;
   
    // |U|/|W| = 0.4: Cruikshank et al., 1991, p. 873, eqn. 4c, used to compute minimum dilatation by shear
    const double  UW_ratio(0.4);

    for ( set<string>::const_iterator ft=fractures.begin(); ft!=fractures.end(); ++ft )
      {
         csmp::Region<dim>&  gref = model.Region((*ft).c_str());
         // getting the size of the fractures
         gref.MinMaxOf( "centerline distance", radius_min, radius_max );
        
         // getting the size of the elliptical fracture
         // and the material properties required by semi-analytical crack model
         const double nu = gref.Read( Poi_key );
         const double mu = gref.Read( G_key ); // shear modulus

         const auto it_end(gref.CellsEnd());
         for ( auto it=gref.CellsBegin(); it!=it_end; ++it )
           {
              // reading variable 'failure' to guide dilatation calculation
              const FAILURE failure_type = failureCode( (*it)->Read( fai_key ) );
             
              // computing aperture: fluid pressure is treated as negative as it counteracts normal stress
              // Note: if there is no dilatation, the original aperture is kept
              if ( failure_type > NONE ) {
                   const double syy = (*it)->Read( syy_key );
                   const double sxy = (*it)->Read( sxy_key );
                   const double original_aperture((*it)->Read(thi_key));
                
                   // interpolating fluid pressure to fracture center
                   (*it)->PropertyValueAtBaryCenter( pf_key, pf );

                   // distance from the center of the fracture
                   const double dx = std::max( 0., (*it)->Read(cdx_key) );
                   const double half_chord = sqrt( std::max( 0., radius_max * radius_max - dx * dx ) );
                   // fracture opening, W: Cruikshank et al., 91, p. 873, eqn. 4a, but compressive stress is positive
                   double W = 2. * (-syy + pf()) * ((1. - nu) / mu) * half_chord;
                   // fracture shear displacement, U: Cruikshank et al., 91, p. 873, eqn. 4b
                   const double U = 2. * sxy * ((1. - nu) / mu) * half_chord;
                   // Moab ratio |U/W| = 0.4: Cruikshank et al., 91, p. 873, eqn. 4c (minimum dilatation due to shear)
                   W = std::max( W, fabs(U) / UW_ratio );
                
                   // limiting minimum aperture by original value, TODO: is there a better way?
                   W = std::max( W, original_aperture );
                   (*it)->Store( thi_key, makeScalar( (*it)->Status(thi_key), W ) );

                   // fracture permeability from parallel-plate law
                   (*it)->Store( kef_key, makeScalar( (*it)->Status(kef_key), (W*W)/12. ) );
                }
           }
        
      } // end region loop

 } // end VariableApertureForElongatedFractures




  
  
/**
    Compacts aperture of fractures where s_eff >= UCS, to user-specified mimimum value.
    Fixed values for porosity and permeability are assigned.
*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::CompressiveFailureAperture( Model<dim>& model, const set<string>& fractures, double closure_aperture )
 {
    const double     phi_residual(0.001); // 0.1% for the trapped trail of fluid inclusions
    const double     k_residual(1.0e-21); // fault-gouge or a sealed fracture
    // input variables
    const csmp::Index  fai_key(model.Database().StorageKey("failure"));
    // output variables
    const csmp::Index  thi_key(model.Database().StorageKey("thickness")); // aperture
    const csmp::Index  phi_key(model.Database().StorageKey("porosity"));  // residual disconnected porosity of sealed fracture
    const csmp::Index  kef_key(model.Database().StorageKey("permeability"));
    size_t elements_failed_under_compression(0U);
    bool first_call(true);
   
    // compacts fracture segments that undergo compressive failure to user-defined minimum value
    // -----------------------------------------------------------------------------------------
    for ( set<string>::const_iterator ft=fractures.begin(); ft!=fractures.end(); ++ft )
      {
         csmp::Region<dim>&  gref = model.Region((*ft).c_str());
        
         const auto it_end(gref.CellsEnd());
         for ( auto it=gref.CellsBegin(); it!=it_end; ++it )
           {
              // compressive failure is assumed to destroy current porosity down to residual value
              if ( failureCode( (*it)->Read( fai_key ) ) == COMPRESSIVE ) {
                   if ( first_call ) {
                        cout <<"\nFaultFlowPropertyCalculator<dim>::CompressiveFailureAperture: detected compressive failure.\n";
                        cout <<"will assign closure aperture, porosity and permeability of: ";
                        cout << closure_aperture <<" m, "<< phi_residual <<" X, "<< k_residual <<" m2, respectively.\n";
                        first_call=false;
                     }
                   (*it)->Store( thi_key, makeScalar((*it)->Status(thi_key),closure_aperture) );
                   (*it)->Store( phi_key, makeScalar((*it)->Status(phi_key),phi_residual) );
                   (*it)->Store( kef_key, makeScalar((*it)->Status(kef_key),k_residual) );
                   elements_failed_under_compression++;
                }
           }
      } // end region loop
   
      if ( elements_failed_under_compression > 0U )
        cout <<"\nFaultFlowPropertyCalculator<dim>::CompressiveFailureAperture: compacted "<< elements_failed_under_compression <<" failed fracture elements.\n";

 } // end CompressiveFailureAperture

  







  /**  PermeabilityFromStressAndDilatation
  
       Calculates fault permeability from distance to tip (or fault throw), fault size, effective stress, porosity
       and dilatation. The permeability of tectonically active continental crust (Manning & Ingebritsen, 1999, Rev. Geophys.)
       at the TVD of each element is used as background permeability:
       in 3D the TVD is InSituStress::DepthAt(y) (y = elevation of the element barycenter),
       in 2D (map view) all elements are at the TVD InSituStress::Depth() of the stress measurement.

       Treatment by failure mode (codes of csmp::FAILURE in 'failure'):

       - COMPRESSIVE:                       k = background k
       - NONE:                              harmonic mean of the dilatation k and background k, weighted by w
       - FRICTIONAL_SLIDING, SHEAR_FRACTURE: harmonic mean of the dilatation k and 100 x background k, weighted by w
       - TENSILE_OPENING, MODE1_FRACTURE:   dilatation k

       The weight w in [0,1] is the shear stress normalised by its range on the stable (resp. slipping) elements
       of the fault: w = (tau - tau_min) / (tau_max - tau_min). Where this set is empty, the range of all elements
       of the fault is used; if the range vanishes, w = 0.5.

       Breccia: the 'permeability' on the fault plane is a mix of 90 % fracture and 10 % breccia permeability where
       the fault has a fault core (breccia), else the fracture permeability. A fault core is assumed where the
       cumulative fault displacement D exceeds 30 m. If the element variable 'fault throw' is defined and positive
       on the fault, D = throw / sin(dip) (dip slip; dip from the element normal, sin(dip) >= 0.1; in 2D D = throw).
       Otherwise displacement is estimated from the fault size: faults smaller than 3 km (D ~ 0.01 L = 30 m,
       displacement-length scaling, e.g. Kim & Sanderson 2005) and the parts closer than 500 m to the fault tip
       contain no breccia.
       
       @param max_aperture  is used to put a cap on fracture permeability when integrating the aperture-frequency
                            histogram for permeability.
      
       @param flow_tortuosity  is used as a parameter in the Kozeny-Carman calculation of the breccia permeability.
  */
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::PermeabilityFromStressAndDilatation( Model<dim>& model,
                                                                            const set<string>& faults,
                                                                            const InSituStress& stress,
                                                                            double max_aperture,
                                                                            double flow_tortuosity,
                                                                            bool compute_halo_permeability )
   {
       // input variables
      const csmp::Index  fin_key(model.Database().StorageKey("fracture intensity"));
      const csmp::Index  phi_key(model.Database().StorageKey("porosity"));
      const csmp::Index  FAILURE_key(model.Database().StorageKey("failure"));
      const csmp::Index  fsz_key(model.Database().StorageKey("fault size"));
      const csmp::Index  tld_key(model.Database().StorageKey("tipline distance"));
      const csmp::Index  sss_key(model.Database().StorageKey("shear stress"));
      const csmp::Index  dil_key(model.Database().StorageKey("dilatation"));
      // optional: fault throw (m) as displacement measure
      const bool         throw_defined = model.Database().IsDefined("fault throw") and
                                         model.Database().Type("fault throw") == SCALAR and
                                         model.Database().Placement("fault throw") == ELEMENT;
      const csmp::Index  thr_key = throw_defined ? model.Database().StorageKey("fault throw") : csmp::Index();
      // output variables
      const csmp::Index   kfr_key(model.Database().StorageKey("fracture permeability"));
      const csmp::Index   kbr_key(model.Database().StorageKey("fault breccia permeability"));
      const csmp::Index   kef_key(model.Database().StorageKey("permeability"));
      const csmp::Index   fth_key(model.Database().StorageKey("thickness"));
      // array variable with 6 entries to represent potential k variation across fault zone
      const csmp::Index   kfz_key = (compute_halo_permeability==true) ? model.Database().StorageKey("fault zone permeability") : csmp::Index();

      // 0. setting model up for computation
      model.InputPropertyValue( "fracture permeability", makeScalar(INIT_COND,0.) );
      model.InputPropertyValue( "fault breccia permeability", makeScalar(INIT_COND,0.) );
     
      DeformationInducedPermeability  permCalculator(max_aperture);
      const double modeOfFragmentSize(0.03); // (m), = mode of mineral fragments making up the fault breccia / proto-cataclasite
      const double min_porosity(1.0e-5);
      const double max_porosity(0.5);
      const double min_tvd(1.);              // the Manning & Ingebritsen relation diverges at the surface
      const double breccia_displacement(30.); // (m) cumulative displacement above which a fault core (breccia) is assumed
      const double breccia_fault_size(3000.); // (m) fault size used as proxy if no displacement data are available
      const double breccia_tip_distance(500.);// (m) no breccia closer than this distance to the fault tip
      size_t       elements_with_breccia(0U), elements_total(0U);
     
      // for all faults
      for ( set<string>::const_iterator ft=faults.begin(); ft!=faults.end(); ++ft ) 
        {
           // for each fault
           csmp::Region<dim>&  gref = model.Region((*ft).c_str());
           const double  fault_size = gref.Read( fsz_key );
           ScalarVariable  tip_distance;
          
           // 0. establishing the range of shear stress on stable and on slipping elements (fallback: all elements)
           ValueRange  stable_range, slip_range, all_range;
           double      max_throw(0.);
           for ( auto it=gref.CellsBegin(); it!=gref.CellsEnd(); ++it ) {
                const double  shear_stress = fabs( (*it)->Read( sss_key ) );
                const FAILURE failure_type = failureCode( (*it)->Read( FAILURE_key ) );
                all_range.Add( shear_stress );
                if ( failure_type == NONE ) stable_range.Add( shear_stress );
                else if ( failure_type == FRICTIONAL_SLIDING or failure_type == SHEAR_FRACTURE ) slip_range.Add( shear_stress );
                if ( throw_defined ) max_throw = std::max( max_throw, (*it)->Read( thr_key ) );
             }
           if ( stable_range.Empty() ) stable_range = all_range;
           if ( slip_range.Empty() )   slip_range   = all_range;
           const bool use_throw = throw_defined and max_throw > 0.;
          
           // computing fault permeability dependent on failure status of element
           // -------------------------------------------------------------------
           for ( auto it=gref.CellsBegin(); it!=gref.CellsEnd(); ++it )
             {
                 // 1. reading input properties
                 const Point<dim> bxyz = (*it)->BaryCenter();
                 double  tvd(stress.Depth());
                 if constexpr ( dim == 3 ) tvd = stress.DepthAt( bxyz[1] );
                 const double  background_k      = backgroundPermeabilityManningIngebritsen99( std::max( tvd, min_tvd ) );
                 const double  fractureIntensity = std::max( 0., (*it)->Read( fin_key ) );
                 const FAILURE failure_type      = failureCode( (*it)->Read( FAILURE_key ) );
                 const double  porosity          = (*it)->Read( phi_key );
                 const double  dilation          = (*it)->Read( dil_key );
                 const double  shear_stress      = fabs( (*it)->Read( sss_key ) );

                 // ========================================================
                 // 2. computing deformation induced k added to background k
                 // ========================================================
                 // porosity after dilatation; for the breccia limited to 0.5 since the Kozeny-Carman relation (granular
                 // breccia) diverges for phi -> 1 (e.g. open fractures with porosity 1); 0.5 ~ loosest (cubic) packing (0.48)
                 const double  phi_eff = std::max( min_porosity, porosity + dilation );
                 double  keff_frac = permCalculator.KeffUniformAperture( phi_eff, background_k, fractureIntensity );
                 double  keff_brec = permCalculator.KozenyCarmanBrecciaPermeability( std::min( phi_eff, max_porosity ), background_k, modeOfFragmentSize, flow_tortuosity );

                 // k values dependent on failure mode (only where the fault is critically stressed, deformation k is added)
                 // --------------------------------------------------------------------------------------------------------
                 // 2.1 if no failure occurred, background permeability is scaled by the shear stress
                 if ( failure_type == NONE ) {
                      const double w = stable_range.Weight( shear_stress );
                      keff_frac = harmonicMean( w, keff_frac, background_k );
                      keff_brec = harmonicMean( w, keff_brec, background_k );
                   }
                 // 2.2: compressive failure: void-space collapse as unconfined compressive strength is exceeded
                 //      (this is treated in terms of Mannings and Ingebritsen (1999)
                 else if ( failure_type == COMPRESSIVE ) {
                      keff_frac = keff_brec = background_k;
                   }
                 // 2.3: failure due to fault slip or shear failure (background k can be enhanced by a factor of 100)
                 else if ( failure_type == FRICTIONAL_SLIDING or failure_type == SHEAR_FRACTURE ) {
                      const double w = slip_range.Weight( shear_stress );
                      keff_frac = harmonicMean( w, keff_frac, background_k*100. );
                      keff_brec = harmonicMean( w, keff_brec, background_k*100. );
                   }
                 // 2.4: dilatation or tensile failure: the dilatation k is used as computed
                 (*it)->Store( kfr_key, makeScalar(PLAIN,keff_frac) );
                 (*it)->Store( kbr_key, makeScalar(PLAIN,keff_brec) );

                 // 3. 'permeability' on fault plane is treated as a mix of breccia and discrete-flow aligned fracture permeability
                 //    (90 % fracture k + 10 % breccia k where a fault core is assumed, see method documentation)
                 bool with_breccia(false);
                 if ( use_throw ) {
                      double displacement = std::max( 0., (*it)->Read( thr_key ) );
                      if constexpr ( dim == 3 ) {
                           // throw = D sin(dip) for dip slip; |n_y| = cos(dip)
                           const Point<3U> n = unitNormalOf( *it );
                           const double sin_dip = sqrt( std::max( 0., 1. - n[1]*n[1] ) );
                           displacement /= std::max( sin_dip, 0.1 );
                        }
                      with_breccia = displacement >= breccia_displacement;
                   }
                 else if ( fault_size >= breccia_fault_size ) {
                      (*it)->PropertyValueAtBaryCenter( tld_key, tip_distance );
                      with_breccia = tip_distance() >= breccia_tip_distance;
                   }
                 const double fault_k = with_breccia ? 0.9 * keff_frac + 0.1 * keff_brec : keff_frac;
                 (*it)->Store( kef_key, makeScalar(PLAIN,fault_k) );
                 elements_total++;
                 if ( with_breccia ) elements_with_breccia++;

                // 5. if the fault zone permeability is supposed to vary laterally these data are captured
                // ---------------------------------------------------------------------------------------
                //    At 6 points on one side stored in an array variable: a[0] = center of the fault zone,
                //    a[i] at x = i * halfThickness / 5. Since the distribution is symmetric about the fault, only one
                //    side is stored. The thickness average replaces 'permeability'.
                if ( compute_halo_permeability )
                  {
                     ArrayVariable  k_lateral( "fault zone permeability", model.Database() );
                     const double halfThickness((*it)->Read( fth_key ) / 2.);
                     // the profile functions require a half thickness > 1 cm
                     if ( halfThickness <= 0.01 ) {
                          for ( uint32_t i=0U; i<=5U; i++ ) k_lateral(i) = fault_k;
                          (*it)->Store( kfz_key, k_lateral );
                          continue;
                       }
                     const double platFac(0.25);
                     const double skewFac(5.);
                     // initializing the fault core data value at a[0]
                     // applying a skewed Gaussian distribution from combined sine and exponential functions
                     k_lateral(0) = keff_brec + permCalculator.DamageZoneFracturePermeability( halfThickness, 0., skewFac, keff_frac );
                     double  sum_k(k_lateral[0]);
                    
                     const double dx = halfThickness / 5.;
                     for ( uint32_t i=1U; i<=5U; i++ ) {
                          // x = i dx, computed (not accumulated) and clamped to the half thickness
                          const double x = std::min( halfThickness, i * dx );
                          // applying negative exponential distribution with a flat center part the width of which can be controlled with the pf 
                          k_lateral(i)  = permCalculator.FaultCoreBrecciaPermeability( halfThickness, x, platFac, keff_brec );
                          k_lateral(i) += permCalculator.DamageZoneFracturePermeability( halfThickness, x, skewFac, keff_frac );
                          sum_k        += k_lateral[i];
                       }
                     // storing the permeability array, and its thickness averaged value
                     (*it)->Store( kfz_key, k_lateral );
                     (*it)->Store( kef_key, makeScalar(PLAIN,sum_k/6.) );
                  }
             }
        }

     cout <<"\nFaultFlowPropertyCalculator<dim>::PermeabilityFromStressAndDilatation: "<< elements_with_breccia <<" of "
          << elements_total <<" fault elements have a fault core (breccia) contribution.\n";
     printRangeOfVariable( model, "fracture permeability", true );
     printRangeOfVariable( model, "fault breccia permeability", true );
     printRangeOfVariable( model, "permeability", true );

  } // end PermeabilityFromStressAndDilatation







/**  EvaluateFailureCriteria

Taking into account the variation of fluid and confining pressure with depth, this method evaluates
for each element of the region (codes of the library enum csmp::FAILURE):

  tensile opening of a pre-existing fracture  TENSILE_OPENING    =  3   if sigma_n' = sigma_n - pf < 0
  tensile failure (Mode I fracture)           MODE1_FRACTURE     =  4   if pf - sigma_n > TS
  compaction failure                          COMPRESSIVE        = -1   if sigma_n' > UCS
  Coulomb shear failure (cohesive)            SHEAR_FRACTURE     =  2   if tau > C + mu sigma_n'
  frictional sliding (Amontons, cohesionless) FRICTIONAL_SLIDING =  1   if tau > mu sigma_n'
  stable                                      NONE               =  0

The criteria are evaluated in the order of this list; the first one that is met is recorded
(the same precedence as in BrittleFailure::Evaluate()). Both the shear failure and the sliding criterion
use the friction coefficient mu; sliding applies to the cohesionless pre-existing plane (Amontons' law,
Zoback 2007, eqn. 4.39), shear failure needs the cohesion C to be exceeded as well (Coulomb).

Failure is evaluated with the mechanical properties: 'tensile strength' TS_, 'friction coefficient' mu_,
'cohesion' C_ and 'unconfined compressive strength' UCS_ of the MechanicalProperties object.

In 3D the principal stresses are offset by rho g (y_sample - y) relative to the stress measurement
(InSituStress::SampleLocation(), y = elevation of element barycenter). In 2D the model is a map view
(x = east, y = north) at the depth of the stress measurement: the 2D normal (nx,ny) is resolved
in 3D as (nx, 0, -ny).

This method writes shear- normal- effective and overburden stress to corresponding element variables.
Element variable 'failure' records the deformation state of the surface element.

@return method returns area of the fault plane over which failure (code > 0: sliding, shear, opening, tensile)
occured and outputs this number to the region variable 'slip patch area' 
 
*/ 
template<uint32_t dim>
double FaultFlowPropertyCalculator<dim>::EvaluateFailureCriteria( Model<dim>& model,
                                                                  const MechanicalProperties& rprops,
                                                                  const char* model_subregion,
                                                                  const InSituStress& far_field_stress )
 {
    // input / (computed) output variables
    const csmp::Index  pf_key(model.Database().StorageKey("fluid pressure"));
    // output
    const csmp::Index  sso_key(model.Database().StorageKey("overburden stress"));
    const csmp::Index  sss_key(model.Database().StorageKey("shear stress"));
    const csmp::Index  ssn_key(model.Database().StorageKey("normal stress"));
    const csmp::Index  sse_key(model.Database().StorageKey("effective stress"));
    const csmp::Index  fai_key(model.Database().StorageKey("failure"));
    const csmp::Index  spa_key(model.Database().StorageKey("slip patch area"));

    double             sigma_n, sigma_s;
    TensorVariable<3>  insitu_stress; // field measurement that is always 3D
    ScalarVariable     pf; // fluid pressure
    double             rupture_area(0.);
    const double       vertical_stress( far_field_stress.OverburdenPressure() * far_field_stress.Sv() );
   
    csmp::Region<dim>&  gref = model.Region(model_subregion);

    gref.InputPropertyValue( "failure", makeScalar(INIT_COND,static_cast<double>(NONE)) );
   
    // in 2D all elements are at the depth of the stress measurement: the tensor is the same for all of them
    if constexpr ( dim == 2 ) far_field_stress.CartesianStress( insitu_stress, 0. );

    cout <<"\n\n\nFaultFlowPropertyCalculator<dim>::EvaluateFailureCriteria: Evaluating '";
    cout << model_subregion <<"', printing '.' for each failed element: ";
    const auto it_end(gref.CellsEnd());
    for ( auto it=gref.CellsBegin(); it!=it_end; ++it )
     {
       const Point<3U> nrml = unitNormalOf( *it );
       
       // adjusting the stress tensor for the vertical position of the element
       // --------------------------------------------------------------------
       if constexpr ( dim == 3 ) {
            // calculating offset in isostatic stress due to vertical distance from point of stress measurement
            // (assumption: there is only one rock density)
            const double dsigma = far_field_stress.StressOffsetAt( (*it)->BaryCenter()[1] );
            // storing the overburden stress
            (*it)->Store( sso_key, makeScalar(PLAIN, vertical_stress + dsigma) );
            // computation of depth adjusted full stress tensor
            far_field_stress.CartesianStress( insitu_stress, dsigma );
         }
       else if constexpr ( dim == 2 ) {
            (*it)->Store( sso_key, makeScalar(PLAIN, vertical_stress) );
         }
       normalAndShearStressOnPlane( insitu_stress, nrml, sigma_n, sigma_s );
         
       (*it)->Store( ssn_key, makeScalar(PLAIN,sigma_n) );
       (*it)->Store( sss_key, makeScalar(PLAIN,sigma_s) );
       
       // evaluating the failure criteria (compressive stress positive, see method documentation)
       // ----------------------------------------------------------------------------------------
       (*it)->PropertyValueAtBaryCenter( pf_key, pf );
       const double sigma_eff = sigma_n - pf();
       const double tau = fabs( sigma_s );
       (*it)->Store( sse_key, makeScalar(PLAIN,sigma_eff) );

       FAILURE  failure_mode(NONE);
       if      ( sigma_eff < 0. )                                failure_mode = ( -sigma_eff > rprops.TS_ ) ? MODE1_FRACTURE : TENSILE_OPENING;
       else if ( sigma_eff > rprops.UCS_ )                       failure_mode = COMPRESSIVE;
       else if ( tau > rprops.C_ + rprops.mu_ * sigma_eff )      failure_mode = SHEAR_FRACTURE;
       else if ( tau > rprops.mu_ * sigma_eff )                  failure_mode = FRICTIONAL_SLIDING;
       (*it)->Store( fai_key, makeScalar(PLAIN,static_cast<double>(failure_mode)) );

       // recording the area on the plane of the fault where tensile or shear failure would occur
       if ( failure_mode > NONE ) {
             rupture_area += (*it)->Volume();
             cout <<".";
             cout.flush();
          }
     }
   
   // writing out the area over which slip occurred in the current fault
   if ( rupture_area > 0. )
     cout <<"\n\nFaultFlowPropertyCalculator<dim>::EvaluateFailureCriteria: total area of failed segment(s): "<< rupture_area <<" m2.\n";
   gref.Store( spa_key, makeScalar(PLAIN,rupture_area) );

   return rupture_area;

 } // end EvaluateFailureCriteria




 /**
     Linear variation of fluid pressure with depth for the mechanical calculations
 */
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::CalculateLinearFluidPressure( Model<dim>& model, double pf_model_top, double fluid_density )
  {
     const csmp::Index  pf_key(model.Database().StorageKey("fluid pressure"));
    
     // finding the max Y-coordinate to set minimum depth
     Region<dim>& mref(model.Region("Model"));
     auto nit=mref.NodesBegin();
     double min_depth((*nit)->y());
     while( nit != mref.NodesEnd() ) {
          min_depth = std::max( min_depth, (*nit)->y() );
          nit++;
       }

     // assigning fluid pressure values from pf = rho_f * g * z + p_top
     for ( nit=mref.NodesBegin(); nit!=mref.NodesEnd(); nit++ ) {
           const double pf = pf_model_top + (min_depth - (*nit)->y()) * fluid_density * fabs(ACC_GRAVITY);
           (*nit)->Store( pf_key, makeScalar(PLAIN,pf) );
       }
    
 } // end CalculateLinearFluidPressure
  



/**  CalculateLateralPermeabilityVariation

   Extrapolates 'fracture permeability' and 'breccia zone permeability' along normal into damage zone for given fault width, taking into account cumulative displacement.
   
   @attention not implemented yet; PermeabilityFromStressAndDilatation() computes the profile in 'fault zone permeability'.
*/
template<uint32_t dim>
void FaultFlowPropertyCalculator<dim>::CalculateLateralPermeabilityVariation( Element<dim>*,
                                                                              double /* breccia_width */,
                                                                              double /* damage_zone_width */,
                                                                              const csmp::Index& )
 {
    throw csmp::Exception( ERROR, "FaultFlowPropertyCalculator<dim>::CalculateLateralPermeabilityVariation",
                                  "method not implemented yet");
 } // end CalculateLateralPermeabilityVariation


template class FaultFlowPropertyCalculator<2>;
template class FaultFlowPropertyCalculator<3>;


} // end csmp
