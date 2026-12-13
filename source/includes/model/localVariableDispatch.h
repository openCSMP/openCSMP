// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_LOCAL_VARIABLE_DISPATCH_H
#define CSMP_LOCAL_VARIABLE_DISPATCH_H

// dispatch for LocalVariableStorage
#include <cassert>
#include "Index.h"
#include "LocalVariables.h"
#include "IntegrationPointVariables.h"

namespace csmp {

template<uint32_t> class Element;
template<uint32_t> class Face;
template<uint32_t> class InterFace;

namespace localVariableDispatch {

    using int_type = LocalVariables::int_type;

    //=================================================================================================================================================
    // Assert Indexes of Integration Points

    template<uint32_t dim, template<uint32_t> class STOREE>
    void assertFiniteVolumeIntegrationPointIndex(const STOREE<dim>* /* no IntegrationPointStoree */, uint32_t, uint32_t )
      {
          /* nothing to assert */
      }

    template<uint32_t dim>
    void assertFiniteVolumeIntegrationPointIndex(const csmp::Element<dim>* e, uint32_t sector_or_facet, uint32_t ip )
      {
          assert(sector_or_facet < e->Facets() || sector_or_facet < e->Sectors() );
          assert( ip == 0U ); // one integration point per sector or facet
          assert( e->IntegrationPointsPerSector() == 1U && e->IntegrationPointsPerFacet() == 1U );
      }

    template<uint32_t dim>
    void assertFiniteVolumeIntegrationPointIndex(const csmp::Face<dim>* e, uint32_t sector_or_facet, uint32_t ip )
      {
          assert(sector_or_facet < e->Facets() || sector_or_facet < e->Sectors());
          assert( ip == 0U ); // one integration point per sector or facet
          assert( e->IntegrationPointsPerSector() == 1U && e->IntegrationPointsPerFacet() == 1U );
      }

    template<uint32_t dim>
    void assertFiniteVolumeIntegrationPointIndex(const csmp::InterFace<dim>* e, uint32_t sector_or_facet, uint32_t ip )
    {
        assert(sector_or_facet < e->Facets() || sector_or_facet < e->Sectors());
        assert( ip == 0U ); // one integration point per sector or facet
        assert( e->IntegrationPointsPerSector() == 1U && e->IntegrationPointsPerFacet() == 1U );
    }


    //=====================================================================================================================================================
    // New size of property data storage
    
    /**
        templatized function to associate LocalVariableStorage with Model, Region, Boundary and SplitBoundary classes which all have no integration points. 
    */
    template<uint32_t dim, template<uint32_t> class STOREE>
    inline std::pair<int_type,int_type> containerNewSize( const STOREE<dim>*, const LocalVariables& lv, const IntegrationPointVariables& )
      {
         const int_type dataDepth(lv.totalDataDepth);
         const int_type flagDepth(lv.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
      }
    
    /**
        templatized function for Element, Face and InterFace classes which have integration points.
    */
    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerNewSize(const csmp::Element<dim>* e, const LocalVariables& lv, const IntegrationPointVariables& ipv )
    {
        const uint32_t dataDepth(lv.totalDataDepth
            + e->IntegrationPoints()*ipv.ipvCell.totalDataDepth
            + e->Sectors() * ipv.ipvSector.totalDataDepth
            + e->Facets()  * ipv.ipvFacet.totalDataDepth);
        const uint32_t flagDepth(lv.totalFlagDepth
            + e->IntegrationPoints()*ipv.ipvCell.totalFlagDepth
            + e->Sectors() * ipv.ipvSector.totalFlagDepth
            + e->Facets()  * ipv.ipvFacet.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
    }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerNewSize(const csmp::Face<dim>* e, const LocalVariables& lv, const IntegrationPointVariables& ipv)
    {
        const uint32_t dataDepth(lv.totalDataDepth
            + e->IntegrationPoints()*ipv.ipvCell.totalDataDepth
            + e->Sectors() * ipv.ipvSector.totalDataDepth
            + e->Facets()  * ipv.ipvFacet.totalDataDepth);
        const uint32_t flagDepth(lv.totalFlagDepth
            + e->IntegrationPoints()*ipv.ipvCell.totalFlagDepth
            + e->Sectors() * ipv.ipvSector.totalFlagDepth
            + e->Facets()  * ipv.ipvFacet.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
    }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerNewSize(const csmp::InterFace<dim>* e, const LocalVariables& lv, const IntegrationPointVariables& ipv)
    {
        const uint32_t dataDepth(lv.totalDataDepth
            + e->IntegrationPoints()*ipv.ipvCell.totalDataDepth
            + e->Sectors() * ipv.ipvSector.totalDataDepth
            + e->Facets()  * ipv.ipvFacet.totalDataDepth);
        const uint32_t flagDepth(lv.totalFlagDepth
            + e->IntegrationPoints()*ipv.ipvCell.totalFlagDepth
            + e->Sectors() * ipv.ipvSector.totalFlagDepth
            + e->Facets()  * ipv.ipvFacet.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
    }

    //==================================================================================================================================================
    // Total Depth of new data
    
    template<uint32_t dim, template<uint32_t> class STOREE>
    inline std::pair<int_type,int_type> containerTotalDataDepth( const STOREE<dim>* /* noIntegrationPointStoree */, const csmp::Index& idx )
      {
          const int_type dataDepth(idx.localVariables.totalDataDepth);
          const int_type flagDepth(idx.localVariables.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerTotalDataDepth(const csmp::Element<dim>* e, const csmp::Index& idx)
      {
          const uint32_t dataDepth(idx.localVariables.totalDataDepth
              + e->IntegrationPoints()*idx.integrationPointVariables.ipvCell.totalDataDepth
              + e->Sectors() * idx.integrationPointVariables.ipvSector.totalDataDepth
              + e->Facets()  * idx.integrationPointVariables.ipvFacet.totalDataDepth);
          const uint32_t flagDepth(idx.localVariables.totalFlagDepth
              + e->IntegrationPoints()*idx.integrationPointVariables.ipvCell.totalFlagDepth
              + e->Sectors() * idx.integrationPointVariables.ipvSector.totalFlagDepth
              + e->Facets()  * idx.integrationPointVariables.ipvFacet.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerTotalDataDepth(const csmp::Face<dim>* f, const csmp::Index& idx)
      {
          const uint32_t dataDepth(idx.localVariables.totalDataDepth
              + f->IntegrationPoints()*idx.integrationPointVariables.ipvCell.totalDataDepth
              + f->Sectors() * idx.integrationPointVariables.ipvSector.totalDataDepth
              + f->Facets()  * idx.integrationPointVariables.ipvFacet.totalDataDepth);
          const uint32_t flagDepth(idx.localVariables.totalFlagDepth
              + f->IntegrationPoints()*idx.integrationPointVariables.ipvCell.totalFlagDepth
              + f->Sectors() * idx.integrationPointVariables.ipvSector.totalFlagDepth
              + f->Facets()  * idx.integrationPointVariables.ipvFacet.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerTotalDataDepth(const csmp::InterFace<dim>* f, const csmp::Index& idx)
      {
          const uint32_t dataDepth(idx.localVariables.totalDataDepth
              + f->IntegrationPoints()*idx.integrationPointVariables.ipvCell.totalDataDepth
              + f->Sectors() * idx.integrationPointVariables.ipvSector.totalDataDepth
              + f->Facets()  * idx.integrationPointVariables.ipvFacet.totalDataDepth);
          const uint32_t flagDepth(idx.localVariables.totalFlagDepth
              + f->IntegrationPoints()*idx.integrationPointVariables.ipvCell.totalFlagDepth
              + f->Sectors() * idx.integrationPointVariables.ipvSector.totalFlagDepth
              + f->Facets()  * idx.integrationPointVariables.ipvFacet.totalFlagDepth);
         return std::make_pair( static_cast<int_type>(dataDepth), static_cast<int_type>(flagDepth) );
      }


    //==================================================================================================================================================

    /** 
        Offset from beginning of data vector of the variable value record referred to by csmp::Index idx
        
                 Master template
    */
    template<uint32_t dim, template<uint32_t> class STOREE>
    std::pair<int_type,int_type> containerOffset( const STOREE<dim>* /* noIntegrationPointStoree */, const csmp::Index& idx )
      {
          const int_type dataOffset(idx.dataOffset);
          const int_type flagOffset(idx.flagOffset);
          return std::make_pair(dataOffset, flagOffset);
      }



    /**
        Specialization for Element class.
        
        Offset of sector or facet integration variable records from beginning of data vector in local variable storage associated with an element

        Function used only if index refers to a sector- or facet integration point variable.
    
        Method takes offset calculated in property database ignoring the number of integration points
        because these will vary from element to element type.
        This offset is now expanded for the element variable of interest 
        by multiplicating those other element integration point variables which precede the current 
        variable.
        
        @attention storage order is: all sector integration point variables for the first ip, then the second
        and so forth. Subsequently all facet integration point variables in the same fashion.

        @attention: this method is only used for the reading of variables that are stored in the LVS
        associated with Element objects
        
        @attention indexPlacementFactors().offsetFactorSector is zero for sector integration point variables and 1 for facet integration point variables
    */
    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerOffset( const csmp::Element<dim>* e, const csmp::Index& idx )
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t dataOffset(idx.dataOffset
              + (pf.ipFactorCell + pf.ipFactorSector + pf.ipFactorFacet) * idx.localVariables.totalDataDepth
              + pf.offsetFactorCell * e->IntegrationPoints() * idx.integrationPointVariables.ipvCell.totalDataDepth
              + pf.offsetFactorSector  * e->Sectors() * idx.integrationPointVariables.ipvSector.totalDataDepth);

          const uint32_t flagOffset(idx.flagOffset
              + (pf.ipFactorCell + pf.ipFactorSector + pf.ipFactorFacet) * idx.localVariables.totalFlagDepth
              + pf.offsetFactorCell * e->IntegrationPoints() * idx.integrationPointVariables.ipvCell.totalFlagDepth
              + pf.offsetFactorSector  * e->Sectors() * idx.integrationPointVariables.ipvSector.totalFlagDepth);

          return std::make_pair( static_cast<int_type>(dataOffset), static_cast<int_type>(flagOffset) );
      }


    /// specialisation Face
    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerOffset( const csmp::Face<dim>* f, const csmp::Index& idx )
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t dataOffset(idx.dataOffset
              + (pf.ipFactorCell + pf.ipFactorSector + pf.ipFactorFacet) * idx.localVariables.totalDataDepth
              + pf.offsetFactorCell * f->IntegrationPoints() * idx.integrationPointVariables.ipvCell.totalDataDepth
              + pf.offsetFactorSector  * f->Sectors() * idx.integrationPointVariables.ipvSector.totalDataDepth);
          const uint32_t flagOffset(idx.flagOffset
              + (pf.ipFactorCell + pf.ipFactorSector + pf.ipFactorFacet) * idx.localVariables.totalFlagDepth
              + pf.offsetFactorCell * f->IntegrationPoints() * idx.integrationPointVariables.ipvCell.totalFlagDepth
              + pf.offsetFactorSector  * f->Sectors() * idx.integrationPointVariables.ipvSector.totalFlagDepth);

          return std::make_pair( static_cast<int_type>(dataOffset), static_cast<int_type>(flagOffset) );
      }



    /// specialisation InterFace
    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerOffset(const csmp::InterFace<dim>* f, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t dataOffset(idx.dataOffset
              + (pf.ipFactorCell + pf.ipFactorSector + pf.ipFactorFacet) * idx.localVariables.totalDataDepth
              + pf.offsetFactorCell * f->IntegrationPoints() * idx.integrationPointVariables.ipvCell.totalDataDepth
              + pf.offsetFactorSector  * f->Sectors() * idx.integrationPointVariables.ipvSector.totalDataDepth);
          const uint32_t flagOffset(idx.flagOffset
              + (pf.ipFactorCell + pf.ipFactorSector + pf.ipFactorFacet) * idx.localVariables.totalFlagDepth
              + pf.offsetFactorCell * f->IntegrationPoints() * idx.integrationPointVariables.ipvCell.totalFlagDepth
              + pf.offsetFactorSector  * f->Sectors() * idx.integrationPointVariables.ipvSector.totalFlagDepth);

          return std::make_pair( static_cast<int_type>(dataOffset), static_cast<int_type>(flagOffset) );
      }



    //===================================================================================================================================================
    // Offsets of sector and facet integration point variables with the placement resolved at compile time (INDEX keys)

    /// true for the sector integration point placements of elements, faces and interfaces
    constexpr bool isSectorIntegrationPointPlacement( PLACEMENT place ) noexcept
      {
          return indexPlacementFactors( place ).ipFactorSector != 0U;
      }

    /**
        Data and flag offsets of the record of a sector or facet integration point variable, for INDEX keys whose placement is known at
        compile time. Gives the same result as containerOffset() + sector_or_facet * stride, but the placement-dependent factors
        of indexPlacementFactors() (offsetFactorCell = 1 for both placements, offsetFactorSector = 1 for
        facets only, ipFactorSector + ipFactorFacet = 1) are constants here, so that only the element counts actually needed are queried:
        sector variables follow the element integration point variables, facet variables follow all sector variables.

        @attention the local variable storage supports one integration point per sector or facet only: 'ip' must be 0
    */
    template<PLACEMENT place, class STOREE>
    inline std::pair<int_type,int_type> finiteVolumeIntegrationPointOffsets( const STOREE* s, uint32_t sector_or_facet, [[maybe_unused]] uint32_t ip,
                                                                             const csmp::Index& idx )
      {
          const auto&    ipv    = idx.integrationPointVariables;
          assert( ip == 0U );
          const int_type record = static_cast<int_type>( sector_or_facet );
          const int_type cellIPs= static_cast<int_type>( s->IntegrationPoints() );

          int_type dataOffset = idx.dataOffset + idx.localVariables.totalDataDepth + cellIPs * ipv.ipvCell.totalDataDepth;
          int_type flagOffset = idx.flagOffset + idx.localVariables.totalFlagDepth + cellIPs * ipv.ipvCell.totalFlagDepth;

          if constexpr ( isSectorIntegrationPointPlacement( place ) ) {
              dataOffset += record * ipv.ipvSector.totalDataDepth;
              flagOffset += record * ipv.ipvSector.totalFlagDepth;
          }
          else {
              const int_type sectors = static_cast<int_type>( s->Sectors() );
              dataOffset += sectors * ipv.ipvSector.totalDataDepth + record * ipv.ipvFacet.totalDataDepth;
              flagOffset += sectors * ipv.ipvSector.totalFlagDepth + record * ipv.ipvFacet.totalFlagDepth;
          }
          return std::make_pair( dataOffset, flagOffset );
      }



    //===================================================================================================================================================
    // Internal Cycles in new data container ( (1,1) for lvs,  (1,IPs) for ipvCell, ( Sectors, IPs ) for ipvSector and ( Facets, IPs ) for ipvFacet )
    
    template<uint32_t dim, template<uint32_t> class STOREE>
    std::pair<int_type,int_type> containerIPCycles( const STOREE<dim>* /* noIntegrationPointStoree */, const csmp::Index& )
      {
          return std::make_pair(1u, 1u);
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycles( const csmp::Element<dim>* e, const csmp::Index& idx )
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycle1((1 - pf.ipFactorCell - pf.ipFactorSector - pf.ipFactorFacet)
              + pf.ipFactorCell /* 1 element */
              + pf.ipFactorSector  * e->Sectors()
              + pf.ipFactorFacet   * e->Facets());

          const uint32_t cycle2((1 - pf.ipFactorCell - pf.ipFactorSector - pf.ipFactorFacet)
              + pf.ipFactorCell * e->IntegrationPoints()
              + pf.ipFactorSector
              + pf.ipFactorFacet);

          return std::make_pair( static_cast<int_type>(cycle1), static_cast<int_type>(cycle2) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycles( const csmp::Face<dim>* f, const csmp::Index& idx )
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycle1((1 - pf.ipFactorCell - pf.ipFactorSector - pf.ipFactorFacet)
              + pf.ipFactorCell /* 1 element */
              + pf.ipFactorSector  * f->Sectors()
              + pf.ipFactorFacet   * f->Facets());

          const uint32_t cycle2((1 - pf.ipFactorCell - pf.ipFactorSector - pf.ipFactorFacet)
              + pf.ipFactorCell * f->IntegrationPoints()
              + pf.ipFactorSector
              + pf.ipFactorFacet);

          return std::make_pair( static_cast<int_type>(cycle1), static_cast<int_type>(cycle2) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycles( const csmp::InterFace<dim>* f, const csmp::Index& idx )
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycle1((1 - pf.ipFactorCell - pf.ipFactorSector - pf.ipFactorFacet)
              + pf.ipFactorCell /* 1 element */
              + pf.ipFactorSector  * f->Sectors()
              + pf.ipFactorFacet   * f->Facets());

          const uint32_t cycle2((1 - pf.ipFactorCell - pf.ipFactorSector - pf.ipFactorFacet)
              + pf.ipFactorCell * f->IntegrationPoints()
              + pf.ipFactorSector
              + pf.ipFactorFacet);

          return std::make_pair( static_cast<int_type>(cycle1), static_cast<int_type>(cycle2) );
      }


    //==================================================================================================================================================
    // Offset within first cycle ( 0 for lvs and ipvCell, TotalIpvDepth for ipvSector and ipvFacet )
    
    template<uint32_t dim, template<uint32_t> class STOREE>
    std::pair<int_type,int_type> containerIPCycle1Offset(const STOREE<dim>* /* noIntegrationPointStoree */, const csmp::Index&)
      {
          return std::make_pair(static_cast<int32_t>(0), static_cast<int32_t>(0));
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycle1Offset(const csmp::Element<dim>* e, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycleDataOffset(pf.ipFactorSector * idx.integrationPointVariables.ipvSector.totalDataDepth
              + pf.ipFactorFacet * idx.integrationPointVariables.ipvFacet.totalDataDepth);

          const uint32_t cycleFlagOffset(pf.ipFactorSector * idx.integrationPointVariables.ipvSector.totalFlagDepth
              + pf.ipFactorFacet * idx.integrationPointVariables.ipvFacet.totalFlagDepth);

          return std::make_pair( static_cast<int_type>(cycleDataOffset), static_cast<int_type>(cycleFlagOffset) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycle1Offset(const csmp::Face<dim>* f, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycleDataOffset(pf.ipFactorSector * idx.integrationPointVariables.ipvSector.totalDataDepth
              + pf.ipFactorFacet * idx.integrationPointVariables.ipvFacet.totalDataDepth);

          const uint32_t cycleFlagOffset(pf.ipFactorSector * idx.integrationPointVariables.ipvSector.totalFlagDepth
              + pf.ipFactorFacet * idx.integrationPointVariables.ipvFacet.totalFlagDepth);

          return std::make_pair( static_cast<int_type>(cycleDataOffset), static_cast<int_type>(cycleFlagOffset) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycle1Offset(const csmp::InterFace<dim>* f, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycleDataOffset(pf.ipFactorSector * idx.integrationPointVariables.ipvSector.totalDataDepth
              + pf.ipFactorFacet * idx.integrationPointVariables.ipvFacet.totalDataDepth);

          const uint32_t cycleFlagOffset(pf.ipFactorSector * idx.integrationPointVariables.ipvSector.totalFlagDepth
              + pf.ipFactorFacet * idx.integrationPointVariables.ipvFacet.totalFlagDepth);

          return std::make_pair( static_cast<int_type>(cycleDataOffset), static_cast<int_type>(cycleFlagOffset) );
      }


    //===================================================================================================================================================
    // Offset within second cycle ( 0 for lvs, TotalDepth for ipvCell, Depth for ipvSector and ipvFacet )
    
    template<uint32_t dim, template<uint32_t> class STOREE>
    std::pair<int_type,int_type> containerIPCycle2Offset(const STOREE<dim>* /* noIntegrationPointStoree */, const csmp::Index&)
      {
          return std::make_pair(static_cast<uint32_t>(0), static_cast<uint32_t>(0));
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycle2Offset(const csmp::Element<dim>*, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycleDataOffset(pf.ipFactorCell * idx.integrationPointVariables.ipvCell.totalDataDepth
              + pf.ipFactorSector  * idx.dataDepth
              + pf.ipFactorFacet   * idx.dataDepth);

          const uint32_t cycleFlagOffset(pf.ipFactorCell * idx.integrationPointVariables.ipvCell.totalFlagDepth
              + pf.ipFactorSector  * idx.flagDepth
              + pf.ipFactorFacet   * idx.flagDepth);

          return std::make_pair( static_cast<int_type>(cycleDataOffset), static_cast<int_type>(cycleFlagOffset) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycle2Offset(const csmp::Face<dim>*, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycleDataOffset(pf.ipFactorCell * idx.integrationPointVariables.ipvCell.totalDataDepth
              + pf.ipFactorSector  * idx.dataDepth
              + pf.ipFactorFacet   * idx.dataDepth);

          const uint32_t cycleFlagOffset(pf.ipFactorCell * idx.integrationPointVariables.ipvCell.totalFlagDepth
              + pf.ipFactorSector  * idx.flagDepth
              + pf.ipFactorFacet   * idx.flagDepth);

          return std::make_pair( static_cast<int_type>(cycleDataOffset), static_cast<int_type>(cycleFlagOffset) );
      }

    template<uint32_t dim>
    inline std::pair<int_type,int_type> containerIPCycle2Offset(const csmp::InterFace<dim>*, const csmp::Index& idx)
      {
          const IndexPlacementFactors pf = indexPlacementFactors( idx.place );
          const uint32_t cycleDataOffset(pf.ipFactorCell * idx.integrationPointVariables.ipvCell.totalDataDepth
              + pf.ipFactorSector  * idx.dataDepth
              + pf.ipFactorFacet   * idx.dataDepth);

          const uint32_t cycleFlagOffset(pf.ipFactorCell * idx.integrationPointVariables.ipvCell.totalFlagDepth
              + pf.ipFactorSector  * idx.flagDepth
              + pf.ipFactorFacet   * idx.flagDepth);

          return std::make_pair( static_cast<int_type>(cycleDataOffset), static_cast<int_type>(cycleFlagOffset) );
      }
    
} // localVariableDispatch



} // end csmp

#endif /* CSMP_COMPILE_TIME_VARIABLE_DISPATCH_H */
