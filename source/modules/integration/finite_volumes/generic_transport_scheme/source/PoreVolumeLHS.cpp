// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "PoreVolumeLHS.h"
#include "Element.h"
#include "Node.h"

using namespace std;

namespace csmp {

template<uint32_t dim>
PoreVolumeLHS<dim>::PoreVolumeLHS( const INDEX<SCALAR,SECTOR_INTEGRATION_POINT>& spv_key,
                                   const INDEX<SCALAR,NODE>& fpv_key )
  : spv_key_(spv_key),
    fpv_key_(fpv_key)
  {
  }
  
    
template<uint32_t dim>
void PoreVolumeLHS<dim>::AccumulateStencil( const Element<dim>& e, OperatorMatrix<dim>& A ) const 
 {
    assert( e.IntegrationPointsPerSector() == 1U );
    const size_t sector_ipoints(e.Sectors()); 
    
    for ( auto i{0U}; i <sector_ipoints; ++i ) {
        const double sector_pore_volume = e.Read( i, 0U, spv_key_ );
        A.Add( e.N(i), e.N(i), sector_pore_volume );
    }
}
  

template<uint32_t dim>
void PoreVolumeLHS<dim>::AccumulateFiniteVolume( const Node<dim>& fv, OperatorMatrix<dim>& A ) const 
 {
    const double fpv = fv.Read( fpv_key_ );
    A.Add( &fv, &fv, fpv );
  }

//template class PoreVolumeLHS<1U>;
//template class PoreVolumeLHS<2U>;
template class PoreVolumeLHS<3U>;

} // end csmp
