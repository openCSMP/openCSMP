// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "UpwindFluxLHS.h"
#include "Element.h"
#include "Node.h"

#include <cmath>

using namespace std;

namespace csmp {

template<uint32_t dim>
UpwindFluxLHS<dim>::UpwindFluxLHS( const csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT>& vol_flow_across_facet )
 : ff_key_(vol_flow_across_facet)
{
} // end constructor


/**
       Upwinded first-order in space and time: the volumetric flow through a facet leaves the finite volume of
       the upstream node (its diagonal) and enters that of the downstream node with the value of the upstream node
       (off-diagonal). 'facet flux' is the volumetric flow through the facet, area and thickness included, positive
       from the inside to the outside node of the facet.
*/
template<uint32_t dim>
void UpwindFluxLHS<dim>::AccumulateStencil( const Element<dim>& fe, OperatorMatrix<dim>& mat ) const
{
    const auto facets(fe.Facets());
    for (uint32_t i(0); i < facets; ++i)
      {
         const double facet_flux( fe.Read( i, 0U, ff_key_ ) );
         const bool   towards_outside_node( facet_flux > 0. );
         const Node<dim>* const upstream( fe.N( towards_outside_node ? fe.FV()->InsideNode(i) : fe.FV()->OutsideNode(i) ) );
         const Node<dim>* const downstream( fe.N( towards_outside_node ? fe.FV()->OutsideNode(i) : fe.FV()->InsideNode(i) ) );
         const double flow( std::fabs( facet_flux ) );
         mat.Add( upstream,   upstream,  flow ); // outgoing flow
         mat.Add( downstream, upstream, -flow ); // incoming flow
      }
} // end AccumulateStencil



/**
       The facets surrounding the finite volume of the node, in all its parent elements: only the row of this
       finite volume is accumulated.
*/
template<uint32_t dim>
void UpwindFluxLHS<dim>::AccumulateFiniteVolume( const Node<dim>& fv, OperatorMatrix<dim>& mat ) const
 {
    const auto node_parent_elements(fv.Parents());
    for ( auto t=0U; t<node_parent_elements; t++ )
    {
      const Element<dim>* const eptr(fv.Parent(t));
      const auto pnid(fv.ParentNodeNumber(t));
      const auto sector_facets(eptr->FV()->FacetsPerSector(pnid));
      for ( auto i{0U}; i<sector_facets; i++ )
      {
          const auto iFacet( eptr->FV()->FacetSurroundingSector(pnid,i) );
          const auto inside_node(eptr->FV()->InsideNode(iFacet));
          const auto outside_node(eptr->FV()->OutsideNode(iFacet));
          // flow out of the finite volume of the node (positive) or into it
          double outflow( eptr->Read( iFacet, 0U, ff_key_ ) );
          if ( pnid != inside_node ) outflow *= -1.;
          if ( outflow > 0. ) mat.Add( &fv, &fv, outflow );
          else                mat.Add( &fv, eptr->N( pnid == inside_node ? outside_node : inside_node ), outflow );
      }
    }
} // end AccumulateFiniteVolume



template class UpwindFluxLHS<1U>;
template class UpwindFluxLHS<2U>;
template class UpwindFluxLHS<3U>;

} // end csmp


