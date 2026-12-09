// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_CONSERVATIVE_FACET_FLUXES_H
#define CSMP_CONSERVATIVE_FACET_FLUXES_H

#include "DenseMatrix.h"
#include "Element.h"
#include "Index.h"
#include "TensorVariable.h"
#include "VectorVariable.h"

#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace csmp {

/**
    @return true for the elements whose facet fluxes ComputeConservativeFacetFluxes() has to compute: elements of the full
            dimension of the model that are not simplices, i.e. quadrilaterals in 2D and hexahedra, prisms and
            pyramids in 3D.

    In lines, triangles and tetrahedra with linear interpolation functions the pressure gradient is constant, and
    the velocity at the barycentre gives facet fluxes that balance exactly.
*/
template<uint32_t dim>
inline bool NeedsConservativeFacetFluxes( const Element<dim>* eptr )
{
    if( eptr->FE()->IsSimplex() ) return false;
    if( dim == 3U ) return eptr->FE()->IsVolume();
    if( dim == 2U ) return eptr->FE()->IsSurface();
    return false;
}




/**
    Computes the volume flux across each finite-volume facet of an element such that the fluxes balance over a
    finite volume exactly as the finite-element pressure equation does. Used by the node-centred finite-volume
    transport schemes (DES2PhaseSlightlyCompressibleTransport, DESAdvectionDiffusion).

    <b>Why:</b> the pressure is the Galerkin finite-element solution. For node i it satisfies
    sum_e R_i^e = 0 (plus sources and boundary terms), where R_i^e = - integral( grad N_i . v ) dV is the contribution
    of element e, evaluated at its integration points, and v = - K grad p (+ gravity term) is the velocity. A finite
    volume conserves volume if the fluxes leaving the sector of node i in element e add up to R_i^e. Fluxes v.n A
    with one velocity per element, or with the velocity at the facet integration points, do so only where grad p is
    constant in the element, i.e. in simplices. In quadrilaterals, hexahedra, prisms and pyramids they leave an
    imbalance of several percent of the throughflow wherever the permeability or the element shape changes.

    <b>How:</b>
    -# geometric flux of each facet f: F_f = v(x_f) . n_f A_f, with the velocity at the facet integration point x_f;
    -# target of each sector: R_i^e from the integration points of the element;
    -# mismatch m_i = R_i^e - (sum of F_f leaving sector i);
    -# the smallest correction (in the sum of squares) that removes the mismatch is added to the F_f. It is
       c_f = y_inside(f) - y_outside(f) with L y = m, where L is the Laplacian of the graph whose vertices are the
       nodes of the element and whose edges are its facets (solved here with a dense elimination; the element has no
       more than a few nodes).

    @param eptr  the element
    @param pressure  pressures at the nodes of the element
    @param conductivity  K of the element (scalar), used if tensor_conductivity is nullptr
    @param tensor_conductivity  K of the element as a tensor, or nullptr
    @param gravity_term  term added to the velocity (zero without gravity)
    @param key_facet_normal, key_facet_area  where the normals and areas of the finite-volume facets are stored
    @param flux  result: m3/s per facet, positive from the inside node to the outside node of the facet

    @attention The fluxes balance only if the pressure was computed with the same element integrals, i.e. with the
    Galerkin method, the interpolation functions and integration points of the element, and with K and the
    gravity term constant per element.
    @note Thread-safe as long as no two threads work on the same element.
    @date December 2026
*/
template<uint32_t dim>
inline void ComputeConservativeFacetFluxes( Element<dim>* eptr, const double* pressure, double conductivity,
                                            const TensorVariable<dim>* tensor_conductivity, const double gravity_term[3],
                                            const INDEX<VECTOR,FACET_INTEGRATION_POINT>& key_facet_normal,
                                            const INDEX<SCALAR,FACET_INTEGRATION_POINT>& key_facet_area,
                                            std::vector<double>& flux )
{
    using std::fabs;
    const uint32_t nodes( eptr->Nodes() );
    const uint32_t facets( eptr->Facets() );
    flux.assign( facets, 0. );

    // velocity from the derivatives of the interpolation functions at a point
    DenseMatrix<DM_MIN> DN;
    auto velocity = [&]( double v[3] ) {
        double minus_grad_p[3] = { 0., 0., 0. };
        for ( auto j{0U}; j<nodes; ++j )
            for ( auto k{0U}; k<dim; ++k ) minus_grad_p[k] += -DN(k,j) * pressure[j];
        for ( auto k{0U}; k<dim; ++k ) {
            if( tensor_conductivity == nullptr ) v[k] = conductivity * minus_grad_p[k];
            else { v[k] = 0.; for ( auto l{0U}; l<dim; ++l ) v[k] += (*tensor_conductivity)(k,l) * minus_grad_p[l]; }
            v[k] += gravity_term[k];
        }
    };
    double v[3];

    // 1. geometric fluxes, velocity at the facet integration point
    VectorVariable<dim> facetNrml;
    for ( auto f{0U}; f<facets; ++f ) {
        eptr->dN_At( eptr->FV()->FacetIntegrationPoint( f, 0U ), DN );
        velocity( v );
        eptr->Read( f, 0U, key_facet_normal, facetNrml );
        double v_n(0.);
        for ( auto k{0U}; k<dim; ++k ) v_n += v[k] * facetNrml(k);
        flux[f] = v_n * eptr->Read( f, 0U, key_facet_area );
    }

    // 2. what has to leave each sector according to the pressure equation: R_i = - integral( grad N_i . v ) dV
    static thread_local std::vector<double> mismatch, matrix;
    mismatch.assign( nodes, 0. );
    const uint32_t integration_points( eptr->IntegrationPoints() );
    for ( auto q{0U}; q<integration_points; ++q ) {
        const double detJ( eptr->dN_AtIntegrationPoint( DN, q ) );
        const double weight( eptr->WeightAtIntegrationPoint(q) * detJ );
        velocity( v );
        for ( auto i{0U}; i<nodes; ++i ) {
            double dN_dot_v(0.);
            for ( auto k{0U}; k<dim; ++k ) dN_dot_v += DN(k,i) * v[k];
            mismatch[i] -= weight * dN_dot_v;
        }
    }

    // 3. less what leaves each sector with the geometric fluxes
    for ( auto f{0U}; f<facets; ++f ) {
        mismatch[ eptr->FV()->InsideNode(f) ]  -= flux[f];
        mismatch[ eptr->FV()->OutsideNode(f) ] += flux[f];
    }

    // 4. smallest correction: (L + 1 1^T / nodes) y = mismatch, L = Laplacian of the facet graph. The added term
    //    makes the matrix regular without changing the solution, because the mismatch adds up to zero.
    const uint32_t cols( nodes + 1U );
    matrix.assign( static_cast<size_t>(nodes) * cols, 1. / static_cast<double>(nodes) );
    auto M = [&]( uint32_t r, uint32_t c ) -> double& { return matrix[ static_cast<size_t>(r) * cols + c ]; };
    for ( auto i{0U}; i<nodes; ++i ) M(i,nodes) = mismatch[i];
    for ( auto f{0U}; f<facets; ++f ) {
        const uint32_t a( eptr->FV()->InsideNode(f) ), b( eptr->FV()->OutsideNode(f) );
        M(a,a) += 1.;  M(b,b) += 1.;  M(a,b) -= 1.;  M(b,a) -= 1.;
    }
    for ( auto c{0U}; c<nodes; ++c ) { // Gauss-Jordan elimination with partial pivoting
        uint32_t pivot(c);
        for ( auto r{c+1U}; r<nodes; ++r ) if( fabs( M(r,c) ) > fabs( M(pivot,c) ) ) pivot = r;
        if( pivot != c ) for ( auto k{0U}; k<cols; ++k ) std::swap( M(c,k), M(pivot,k) );
        for ( auto r{0U}; r<nodes; ++r ) {
            if( r == c ) continue;
            const double factor( M(r,c) / M(c,c) );
            for ( auto k{c}; k<cols; ++k ) M(r,k) -= factor * M(c,k);
        }
    }
    for ( auto f{0U}; f<facets; ++f ) {
        const uint32_t a( eptr->FV()->InsideNode(f) ), b( eptr->FV()->OutsideNode(f) );
        flux[f] += M(a,nodes) / M(a,a) - M(b,nodes) / M(b,b);
    }
}

} // end csmp

#endif
