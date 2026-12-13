// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  IntegralEquation.cpp
//  CSMP_GitHub_UnitTests
//
//  Created by Stephan Matthai on 22/7/20.
//

#include "IntegralEquation.h"
#include "ErrorHandler.h"
#include "PropertyDatabase.h"

// ADD OTHER POTENTIAL SETS HERE
#include "VariableSet_TracerTransfer.h"

#include "DiffusionLHS.h"
#include "PoreVolumeLHS.h"
#include "PoreVolumeRHS.h"
#include "UpwindFluxLHS.h"
#include "SourceTermRHS.h"
#include "FluidCompressibilitySourceLHS.h"
//#include "SourceTermLHS.h"

using namespace std;

namespace csmp {

/**
       Default constructor - advection with sources and sinks.

   upstream weighted first-order space-time fluxes
*/
template<uint32_t dim, class VARIABLE_SET>
IntegralEquation<dim,VARIABLE_SET>::IntegralEquation( const PropertyDatabase<dim>& pref )
 : VARIABLE_SET(pref),
   Notation(*this)
 {
   const bool mult_with_dt(true);
   
   mat_operators_.insert( make_pair( Operation("PoreVolumeLHS",csmp::ADD,1,false),
                                     std::shared_ptr<MatrixOperator<dim> >( new PoreVolumeLHS<dim>(Notation.key_SPV,Notation.key_FVPV))) );
                                     
   mat_operators_.insert( make_pair( Operation("UpwindFluxLHS",csmp::ADD,1,mult_with_dt),
                                     std::shared_ptr<MatrixOperator<dim> >( new UpwindFluxLHS<dim>(Notation.key_ff))) );
                                     
   rhs_mat_operators_.insert( make_pair( Operation("PoreVolumeRHS",csmp::ADD,1,false),
                                     std::shared_ptr<MatrixOperator<dim> >( new PoreVolumeLHS<dim>(Notation.key_SPV,Notation.key_FVPV))) );

   vec_operators_.insert( make_pair( Operation("SourceTermRHS",csmp::ADD,2,true),
                                     std::shared_ptr<VectorOperator<dim> >( new SourceTermRHS<dim>( Notation.key_QV,
                                                             Notation.key_NQV,
                                                             Notation.key_C0))) );
    Out();
    
 } // end constructor








/** 
     builds equation for one of the available options
        
          Basic advection diffusion equation in finite volume form:


 */
template<uint32_t dim, class VARIABLE_SET>
IntegralEquation<dim,VARIABLE_SET>::IntegralEquation( const PropertyDatabase<dim>& pref, 
                                                      const set<csmp::ADE_TERM>& ADE_components )
 : VARIABLE_SET(pref),
   Notation(*this)
 {
    ErrorHandler& error_handler( ErrorHandler::Instance() );

    csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> spv_key;
    csmp::INDEX<SCALAR,NODE>                     fpv_key, adv_key;
    csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT>  ff_key;
    
    for ( set<csmp::ADE_TERM>::const_iterator
          it=ADE_components.begin(); it!=ADE_components.end(); ++it )
      {
         // TODO: get rid of this super ugly switch statement
         switch( *it ) {
            case ADVECTION: {
                   const bool mult_with_dt(true);
                   // upstream weighted first-order space-time fluxes
                   mat_operators_.insert( make_pair( Operation("PoreVolumeLHS",csmp::ADD,1,false),
                                     std::shared_ptr<MatrixOperator<dim> >( new PoreVolumeLHS<dim>(Notation.key_SPV,Notation.key_FVPV))) );
                                                     
                   mat_operators_.insert( make_pair( Operation("UpwindFluxLHS",csmp::ADD,1,mult_with_dt),
                                     std::shared_ptr<MatrixOperator<dim> >( new UpwindFluxLHS<dim>(Notation.key_ff))) );
                                                     
                   rhs_mat_operators_.insert( make_pair( Operation("PoreVolumeRHS",csmp::ADD,1,false),
                                     std::shared_ptr<MatrixOperator<dim> >( new PoreVolumeLHS<dim>(Notation.key_SPV,Notation.key_FVPV))) );
                }
              break;
            case FE_DIFFUSION:
                 mat_operators_.insert( make_pair( Operation("DiffusionLHS",csmp::ADD,1,true),
                                     std::shared_ptr<MatrixOperator<dim> >( new DiffusionLHS<dim>(Notation.key_D,Notation.key_C0))) );
              break;
            case DISPERSION:
                 error_handler.Note( ERROR, "IntegralEquation<dim,VARIABLE_SET>::IntegralEquation", "DISPERSION not implemented yet");
              break;
            case SOURCE_SINK:
                 vec_operators_.insert( make_pair( Operation("SourceTermRHS",csmp::ADD,2,true),
                                     std::shared_ptr<VectorOperator<dim> >( new SourceTermRHS<dim>( Notation.key_QV,
                                                                           Notation.key_NQV,
                                                                           Notation.key_C0))) );
              break;
            case COMPRESSIBILITY:
                 mat_operators_.insert( make_pair( Operation("FluidCompressibilitySourceLHS",csmp::ADD,2,false),
                                     std::shared_ptr<MatrixOperator<dim> >( new FluidCompressibilitySourceLHS<dim>( Notation.key_SPV,
                                                                                           Notation.key_PHI,
                                                                                           Notation.key_CT,
                                                                                           Notation.key_PF0,
                                                                                           Notation.key_PF,
                                                                                           true /* interpolate_pf_to_sector_ip */ ))) );
              break;
            case SORPTION: // essentially a sink term
                 error_handler.Note( ERROR, "IntegralEquation<dim,VARIABLE_SET>::IntegralEquation", "SORPTION not implemented yet");
              break;
            case DECAY: // and another sink term
                 error_handler.Note( ERROR, "IntegralEquation<dim,VARIABLE_SET>::IntegralEquation", "DECAY not implemented yet");
              break;
            default:
                error_handler.Note( ERROR, "IntegralEquation:ctor", "ADE component term not recognised." );
              return;
         }
      }

    Out();
    
 } // end constructor
 
 
 
/**
    The copy shares the operators with the original. Its Notation refers to its own INDEX keys, not to those of
    the original, which may not live as long.
*/
template<uint32_t dim, class VARIABLE_SET>
IntegralEquation<dim,VARIABLE_SET>::IntegralEquation( const IntegralEquation& other )
 : VARIABLE_SET(other),
   Notation(*this),
   mat_operators_(other.mat_operators_),
   vec_operators_(other.vec_operators_),
   rhs_mat_operators_(other.rhs_mat_operators_),
   postpro_operators_(other.postpro_operators_)
 {
 }



/**
    operators are added in the user-specified sequence (add, subtract, multiply, specified in operators 

\f{ \mathbf{u}_{\alpha} = -\frac{k_{r\alpha}}{\mu_\alpha} \mathbb{K}\left( \nabla p_\alpha - \rho_\alpha \mathbf{g}\right)\f}

*/
template<uint32_t dim, class VARIABLE_SET>
void IntegralEquation<dim,VARIABLE_SET>::Add( const Operation& operation, MatrixOperator<dim>* mop ) // makes internal copies of these operators
 {
    ErrorHandler& error_handler( ErrorHandler::Instance() );

    // checking for incompatibilities
    if ( operation.ExecutionLevel() == 1 && 
         ( operation.OperationType() == MULTIPLY || operation.OperationType() == DIVIDE ) )
      error_handler.Note( ERROR, "IntegralEquation<dim,VARIABLE_SET>::Add", "mutiply/divide have no effect on empty matrix." );
    
    // adding lefthand operator
    const bool inserted( mat_operators_.insert( make_pair(operation,std::shared_ptr<MatrixOperator<dim> >(mop)) ).second );
    if ( !inserted ) {
         operation.Out();
         error_handler.Note( FATAL_ERROR, "IntegralEquation<dim,VARIABLE_SET>::Add", "unable to add operation & matrix (lefthand) operator");
      }
 }
 
 
/**
    A matrix operator of the righthand side multiplies the transport variable at the old time level, e.g. the pore
    volume in the storage term. Like the operators of the lefthand side, it is assembled into a matrix that is kept.
*/
template<uint32_t dim, class VARIABLE_SET>
void IntegralEquation<dim,VARIABLE_SET>::AddToRHS( const Operation& operation, MatrixOperator<dim>* mop )
 {
    ErrorHandler& error_handler( ErrorHandler::Instance() );
    const bool inserted( rhs_mat_operators_.insert( make_pair(operation,std::shared_ptr<MatrixOperator<dim> >(mop)) ).second );
    if ( !inserted ) {
         operation.Out();
         error_handler.Note( FATAL_ERROR, "IntegralEquation<dim,VARIABLE_SET>::AddToRHS", "unable to add operation & matrix (righthand) operator");
      }
 }



template<uint32_t dim, class VARIABLE_SET>
void IntegralEquation<dim,VARIABLE_SET>::Add( const Operation& operation, VectorOperator<dim>* vop )
 {
    ErrorHandler& error_handler( ErrorHandler::Instance() );

    // checking for incompatibilities
    if ( operation.ExecutionLevel() == 1 && 
         ( operation.OperationType() == MULTIPLY || operation.OperationType() == DIVIDE ) )
      error_handler.Note( ERROR, "IntegralEquation<dim,VARIABLE_SET>::Add", "mutiply/divide have no effect on empty vector." );

    // adding righthand operator
    const bool inserted( vec_operators_.insert( make_pair(operation,std::shared_ptr<VectorOperator<dim> >(vop)) ).second );
    if ( !inserted ) {
         operation.Out();
         error_handler.Note( FATAL_ERROR, "IntegralEquation<dim,VARIABLE_SET>::Add", "unable to add operation & (righthand) vector operator");
      }
 }


/// post-processing operations involving the solution variable (these will never have to be modified)
template<uint32_t dim, class VARIABLE_SET>
void IntegralEquation<dim, VARIABLE_SET>::AddPostProcess( MatrixOperator<dim>* mop )
 {
    ErrorHandler& error_handler( ErrorHandler::Instance() );

    const string opname(typeid(*mop).name()); // the type of the operator, not that of the pointer to its base class
    const bool inserted( postpro_operators_.insert( make_pair(opname,std::shared_ptr<MatrixOperator<dim> >(mop)) ).second );
    if ( !inserted ) {
         cerr <<"\n\t"<< opname;
         error_handler.Note( FATAL_ERROR, "IntegralEquation<dim,VARIABLE_SET>::Add", "unable to add operation & (righthand) vector operator");
      }
 }
 


template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::MatrixOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::LHS_OperatorsBegin() const 
  { return mat_operators_.begin(); }

template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::MatrixOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::LHS_OperatorsEnd() const 
  { return mat_operators_.end(); }
    
template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::VectorOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::RHS_OperatorsBegin() const 
  { return vec_operators_.begin(); }

template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::VectorOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::RHS_OperatorsEnd() const 
  { return vec_operators_.end(); }
    
template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::MatrixOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::RHS_MatrixOperatorsBegin() const
  { return rhs_mat_operators_.begin(); }

template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::MatrixOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::RHS_MatrixOperatorsEnd() const
  { return rhs_mat_operators_.end(); }

template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::PostProcessingOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::PostProcessingOperatorsBegin() const
 { return postpro_operators_.begin(); }
 
template<uint32_t dim, class VARIABLE_SET>
typename IntegralEquation<dim,VARIABLE_SET>::PostProcessingOperatorConstIterator IntegralEquation<dim,VARIABLE_SET>::PostProcessingOperatorsEnd() const
 { return postpro_operators_.end(); }
    



template<uint32_t dim, class VARIABLE_SET>
void IntegralEquation<dim,VARIABLE_SET>::Out() const
 {
    cout <<"\nIntegralEquation<dim>::Out: ";
    cout <<"\n\tMatrix operators: \n";
    for ( auto it=mat_operators_.begin(); it!=mat_operators_.end(); ++it ) {
         (*it).first.Out();
         // (*it).second->Out();   
      }

    cout <<"\n\tMatrix operators of the righthand side: \n";
    for ( auto it=rhs_mat_operators_.begin(); it!=rhs_mat_operators_.end(); ++it ) (*it).first.Out();
    cout <<"\n\tVector operators: \n";
    for ( auto it=vec_operators_.begin(); it!=vec_operators_.end(); ++it ) {
         (*it).first.Out();
         // (*it).second->Out();   
      }
          
    cout <<"\n\tPost-processing operators: \n";
    for ( auto it=postpro_operators_.begin(); it!=postpro_operators_.end(); ++it ) {
         cout <<"\n\t"<< (*it).first;
         // (*it).second->Out();   
      }
    
 } // end Out


template class IntegralEquation<3U,variables::VariableSet_TracerTransfer>;

} // end csmp
