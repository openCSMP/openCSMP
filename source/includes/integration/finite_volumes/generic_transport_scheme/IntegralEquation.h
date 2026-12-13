// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_INTEGRAL_EQUATION_H
#define CSMP_INTEGRAL_EQUATION_H

#include "MatrixOperator.h"
#include "VectorOperator.h"
#include "Operation.h"

#include <map>
#include <memory>
#include <set>
#include <string>

namespace csmp {

enum ADE_TERM : std::int8_t { ADVECTION,
                              FE_DIFFUSION,
                              DISPERSION,
                              SOURCE_SINK,
                              COMPRESSIBILITY,
                              SORPTION,
                              DECAY };
                
template<uint32_t> class PropertyDatabase;

/**

To build an equation add terms in the desired sequence into the LHS and RHS.

This class depends on the supply of INDEX keys for the transport problem,
from the USER template parameter.

IntegralEquation (policy)
Operations 
+ Add( operator& )
+ Subtract( operator& )
+ MultiplyWith( operator& )
+ AddPostProcess( domain );
Attributes
+ map<pair<OperatorLHS,enum:Operation> >;
+ map<pair<OperatorRHS,enum:Operation> >;
+ enum OPERATION {};

*/
template<uint32_t dim, class VARIABLE_SET>
class IntegralEquation : public VARIABLE_SET {
  public:
    /// advection with sources and sinks
    explicit IntegralEquation( const PropertyDatabase<dim>& );
    
    /// builds equation for one of the available options and using the variables supplied in the set
    IntegralEquation( const PropertyDatabase<dim>&, const std::set<csmp::ADE_TERM>& ADE_components );
    
    /// the copy shares the operators with the original (they are released with the last of the equations sharing
    /// them) and has its own set of INDEX keys, to which its Notation refers
    IntegralEquation( const IntegralEquation& );
    IntegralEquation& operator=( const IntegralEquation& ) = delete;
    ~IntegralEquation() = default;

    /// access to the INDEX keys for the variables used in this equation
    const VARIABLE_SET&  Notation;
    
    /// operators are added in the user-specified sequence (add, subtract, multiply, specified in operators;
    /// the equation takes ownership of the operator
    void Add( const Operation&, MatrixOperator<dim>* );
    void Add( const Operation&, VectorOperator<dim>* );
    /// adds a matrix operator to the righthand side, where it multiplies the transport variable at the old time
    /// level; the equation takes ownership of the operator
    void AddToRHS( const Operation&, MatrixOperator<dim>* );
    
    /// post-processing operations involving the solution variable (these will never have to be modified)
    void AddPostProcess( MatrixOperator<dim>* );
    
    typedef typename std::map<Operation,std::shared_ptr<MatrixOperator<dim> > >::const_iterator MatrixOperatorConstIterator;
    typedef typename std::map<Operation,std::shared_ptr<VectorOperator<dim> > >::const_iterator VectorOperatorConstIterator;
    typedef typename std::map<std::string,std::shared_ptr<MatrixOperator<dim> > >::const_iterator PostProcessingOperatorConstIterator;
    
    MatrixOperatorConstIterator LHS_OperatorsBegin() const;
    MatrixOperatorConstIterator LHS_OperatorsEnd()   const;
    
    VectorOperatorConstIterator RHS_OperatorsBegin() const;
    VectorOperatorConstIterator RHS_OperatorsEnd()   const;
    MatrixOperatorConstIterator RHS_MatrixOperatorsBegin() const;
    MatrixOperatorConstIterator RHS_MatrixOperatorsEnd()   const;
    
    PostProcessingOperatorConstIterator PostProcessingOperatorsBegin() const;
    PostProcessingOperatorConstIterator PostProcessingOperatorsEnd() const;
    
    void Out() const;
  
  private:
    // sequence number-operation type, operator
    std::map<Operation,std::shared_ptr<MatrixOperator<dim> > >   mat_operators_;
    std::map<Operation,std::shared_ptr<VectorOperator<dim> > >   vec_operators_;
    std::map<Operation,std::shared_ptr<MatrixOperator<dim> > >   rhs_mat_operators_; ///< times the old transport variable
    std::map<std::string,std::shared_ptr<MatrixOperator<dim> > > postpro_operators_;
};

} // end csmp

#endif /* CSMP_INTEGRAL_EQUATION_H */
