// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "CornerPointGrid.h"
#include "Parameter.h"
#include "PropertyData.h"
#include "STL_utilities.h"
#include "Pillar.h"
#include "CellGenerator.h"
#include "Box.h"

#include "ErrorHandler.h"
#include "EclipseInterface.h"
#include "PolygonGrid.h"
#include "VSet.h"
#include "ModelTopology.h"
#include "ArrayVariable.h"

#include <bitset>


#include "IsoparametricLinearHexahedron.h"
#include "IsoparametricLinearPyramid.h"
#include "IsoparametricLinearTetrahedron.h"
#include "IsoparametricLinearPrism.h"
#include "IsoparametricLinearLineElement.h"

#define CSMP_SIZE_OF_ARRAY(a)  (sizeof(a) / sizeof(a[0]))

using namespace std;

namespace csmp {

// CORNER POINT GRID

CornerPointGrid::CornerPointGrid()
  : NX_( 0 ),
    NY_( 0 ),
    NZ_( 0 ),
    NX_x_NY_( 0 )
{
}

CornerPointGrid::~CornerPointGrid()
{
}


void CornerPointGrid::AssignDimensions( uint32_t nx, uint32_t ny, uint32_t nz )
{
  NX_ = nx;
  NY_ = ny;
  NZ_ = nz;
}


void CornerPointGrid
::InitializeGridSpecs()
{
  cout << "InitializeGridSpecs\n";
  NX_x_NY_ = NX_ * NY_;
  elements_ = NX_x_NY_ * NZ_;
  if ( cell_activity_.empty() ) {
    cell_activity_.resize( elements_, 1 );
    active_elements_ = elements_;
  }
  else {
    active_elements_ = 0;
    for ( auto activity : cell_activity_ ) {
      if ( activity ) ++active_elements_;
    }
  }
}

/**
x stays, y = -z and z=y.
*/
void CornerPointGrid
::ConvertFromReservoirToCSMPcoordinateSystem( csmp::Point<3U>& pt ) const
{
  const double y( pt[1U] );
  pt[0U] = pt[0U];
  pt[1U] = -pt[2U];
  pt[2U] = y;
};


uint8_t&
CornerPointGrid::CellActivity( uint32_t i, uint32_t j, uint32_t k )
{
  assert( i < NX_ && j < NY_ && k < NZ_ );
  return cell_activity_[i + j * NX_ + k * NX_x_NY_];
}


vector<uint8_t>&
CornerPointGrid::GetCellActivity()
{
  return cell_activity_;
}



/**
Builds the pillars and columns.
*/
void CornerPointGrid::ConstructPillarsAndColumns( const vector<double>& zcorn )
{
  const size_t NXxNY = NX_ * NY_;
  size_t node_count = 0;

  {
    // 1. Build pillars
    vector<double> zcoord;
    zcoord.reserve( 4 * (NZ_ + 1) );
    for ( uint32_t i=0U; i <= NX_; ++i )
    {
      for ( uint32_t j = 0U; j <= NY_; ++j )
      {
        for ( uint32_t k = 0U; k < NZ_; ++k ) {
          if ( i < NX_ && j < NY_ && CellActivity( i, j, k ) ) {
            zcoord.push_back( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 0] ); // t_nw
            zcoord.push_back( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 4] ); // b_nw
          }

          if ( i > 0 && j < NY_ && CellActivity( i - 1, j, k ) ) {
            zcoord.push_back( zcorn[((i - 1) + j * NX_ + k * NXxNY) * 8 + 1] ); // t_ne
            zcoord.push_back( zcorn[((i - 1) + j * NX_ + k * NXxNY) * 8 + 5] ); // b_ne
          }

          if ( i < NX_ && j > 0 && CellActivity( i, j - 1, k ) ) {
            zcoord.push_back( zcorn[(i + (j - 1) * NX_ + k * NXxNY) * 8 + 2] ); // t_sw
            zcoord.push_back( zcorn[(i + (j - 1) * NX_ + k * NXxNY) * 8 + 6] ); // b_sw
          }

          if ( i > 0 && j > 0 && CellActivity( i - 1, j - 1, k ) ) {
            zcoord.push_back( zcorn[((i - 1) + (j - 1) * NX_ + k * NXxNY) * 8 + 3] ); // t_se
            zcoord.push_back( zcorn[((i - 1) + (j - 1) * NX_ + k * NXxNY) * 8 + 7] ); // b_se
          }
        }

        sortAndUnique( zcoord );
        auto& p = (*this)(i, j);
        p.SetZCoords( zcoord );
        p.SetFirstNodeNum( node_count );
        node_count += zcoord.size();
        zcoord.clear();
      }
    }
  }
  ordinaryNodes_ = node_count;
  cerr << " " << node_count << " unique nodes detected\n";

  // 2. Build columns
  size_t cell_count = 0;
  size_t fully_degenerate_cells = 0;
  {
    vector<ColumnCell> cells;
    cells.reserve( NZ_ );
    for ( uint32_t i = 0U; i < NX_; ++i )
    {
      for ( uint32_t j = 0U; j < NY_; ++j )
      {
        pair<uint32_t, uint32_t> index( i, j );
        Pillar& p0 = (*this)(i + 0, j + 0);
        Pillar& p1 = (*this)(i + 1, j + 0);
        Pillar& p2 = (*this)(i + 1, j + 1);
        Pillar& p3 = (*this)(i + 0, j + 1);

        for ( uint32_t k = 0U; k < NZ_; ++k )
        {
          if ( !CellActivity( i, j, k ) ) {
            continue;
          }

          ColumnCell cell;
          cell.k = k;
          cell.z[0][0] = p0.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 0] ); // t_nw
          cell.z[0][1] = p0.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 4] ); // b_nw
          cell.z[1][0] = p1.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 1] ); // t_ne
          cell.z[1][1] = p1.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 5] ); // b_ne
          cell.z[2][0] = p2.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 3] ); // t_se
          cell.z[2][1] = p2.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 7] ); // b_se
          cell.z[3][0] = p3.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 2] ); // t_sw
          cell.z[3][1] = p3.FindPoint( zcorn[(i + j * NX_ + k * NXxNY) * 8 + 6] ); // b_sw

          // If all four corners are degenerate, the cell is fully degenerate.
          if ( cell.z[0][0] == cell.z[0][1]
               && cell.z[1][0] == cell.z[1][1]
               && cell.z[2][0] == cell.z[2][1]
               && cell.z[3][0] == cell.z[3][1] ) {
            ++fully_degenerate_cells;
            continue;
          }
          ++cell_count;
          cells.push_back( cell );
        }

        columns_.emplace( index, cells );
        cells.clear();
      }
    }
  }
  cerr << " " << cell_count << " unique active cells detected\n";
  if ( fully_degenerate_cells > 0 ) {
    cerr << " " << fully_degenerate_cells << " fully degenerate cells detected\n";
  }

  cerr << "Pillars and columns built\n";

} // end ConstructPillarsAndColumns




void CornerPointGrid::ConstructFiniteElementsFromColumns( VSet<3U>& vset )
{
  vset.HybridElementTypeMesh( true );

  // 1. Classify the cells
  for ( auto& index_column : columns_ ) {
    auto& column = index_column.second;
    auto i = index_column.first.first;
    auto j = index_column.first.second;

    const size_t iNrCells = column.cells_.size();
    for ( uint32_t iCell = 0u; iCell < iNrCells; ++iCell ) {
      auto& cell = column.cells_[iCell];

      Pillar& p0 = (*this)(i + 0, j + 0); //nw
      Pillar& p1 = (*this)(i + 1, j + 0); //ne
      Pillar& p2 = (*this)(i + 1, j + 1); //se
      Pillar& p3 = (*this)(i + 0, j + 1); //sw

      double z[4][2];
      z[0][0] = p0.GetZCoord( cell.z[0][0] );
      z[0][1] = p0.GetZCoord( cell.z[0][1] );
      z[1][0] = p1.GetZCoord( cell.z[1][0] );
      z[1][1] = p1.GetZCoord( cell.z[1][1] );
      z[2][0] = p2.GetZCoord( cell.z[2][0] );
      z[2][1] = p2.GetZCoord( cell.z[2][1] );
      z[3][0] = p3.GetZCoord( cell.z[3][0] );
      z[3][1] = p3.GetZCoord( cell.z[3][1] );

      //AB: Classify the degeneracy
      uint8_t classification = 0;
      for ( size_t v = 0; v < 4; ++v ) {
        if ( cell.z[v][0] == cell.z[v][1] ) {
          classification |= (1 << (3 - v));
        }
      }
      cell.classification = static_cast<ECLIPSE_CELL_CLASSIFICATION>(classification);
    }
  }


  // 2. Constructing Elements
  generator_ = new CellGenerator( *this );
  generator_->ordinaryNodes.reserve( ordinaryNodes_ );

  for ( uint32_t i = 0u; i <= NX_; ++i ) {
    for ( uint32_t j = 0u; j <= NY_; ++j ) {
          Pillar& pillar = (*this)(i, j);
          for ( uint32_t k = 0u; k < pillar.GetNumPoints(); ++k ) {
            generator_->ordinaryNodes.push_back( pillar.GetPoint( k ) );
        }
    }
  }
    
  badHexahedra_ = 0;
  badPyramids_ = 0;
  badTetrahedra_ = 0;
  badPrisms_ = 0;
  badLines_ = 0;

  // faces of neighbouring active cells that do not match (fault throw): accepted unless options_.reject_fault_throws
  report_ = CornerPointConversionReport();
  report_.fault_throw_faces = CountFaultThrowFaces();
  cerr << " faces with fault throw between active cells: " << report_.fault_throw_faces << '\n';
  if ( report_.fault_throw_faces > 0 && options_.reject_fault_throws )
    throw csmp::Exception( ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns",
                           to_string( report_.fault_throw_faces ) + " lateral faces between active cells do not match (fault throw); "
                           "rejected as requested by the settings" );

  // regular cells whose hexahedron intersects itself (thin, slightly twisted cells) become 2 prisms
  SplitTwistedHexahedra();

  //Degeneration process starts!
  cout << "\nCornerPointGrid::ConstructFiniteElementsFromColumns: creating elements...";  
  for ( auto column = columns_.begin(); column != columns_.end(); column++ ) {
    Column& Col = column->second;
    for ( uint32_t k=0u; k < Col.cells_.size(); k++ ) {
      ColumnCell&  cell = Col.cells_[k];
      pair<uint32_t, uint32_t> index = column->first;
      uint32_t i = index.first;
      uint32_t j = index.second;

      generator_->setIJ( i, j );
      // layer index of the cell; k is its position among the cells of the column that have elements, which differs
      // from the layer when inactive or pinched-out cells are above it (k was used before: wrong properties and wells)
      uint32_t layer = static_cast<uint32_t>( cell.k );

      ECLIPSE_CELL_CLASSIFICATION cellType = cell.classification;
      
      /// referred to the classifications of the cell above and the cell beneath  
      ColumnCell* cellAbove = nullptr;
      ColumnCell* cellBeneath = nullptr;

      if ( k > 0 ) {
        cellAbove = &Col.cells_[k - 1];
      }

      if ( k < Col.cells_.size() - 1 ) {
        cellBeneath = &Col.cells_[k + 1];
      }

      
      assert( generator_->elementID == generator_->plist.size() );
      assert( generator_->elementID == generator_->fem_types.size() );

      switch ( cellType ) {
        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_HEXAHEDRON:				// 0000
          if ( !ConstructEclipseCell0000( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_HEXAHEDRON(" << i << "," << j << "," << k << ")";            
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMIDS_310_312:		// 0001
          if ( !ConstructEclipseCell0001( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMIDS_310_312(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMIDS_201_203:		// 0010
          if ( !ConstructEclipseCell0010( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMIDS_201_203(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PRISM_23:				// 0011
          if ( !ConstructEclipseCell0011( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PRISM_23(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMIDS_130_132:		// 0100
          if ( !ConstructEclipseCell0100( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMIDS_130_132(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_TETRAHEDRONS_130_132:	// 0101
          if ( !ConstructEclipseCell0101( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_TETRAHEDRONS_130_132(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PRISM_12:				// 0110
          if ( !ConstructEclipseCell0110( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PRISM_12(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMID_0:				// 0111
          if ( !ConstructEclipseCell0111( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMID_0(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMIDS_021_023:		// 1000
          if ( !ConstructEclipseCell1000( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMIDS_021_023(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PRISM_03:				// 1001
          if ( !ConstructEclipseCell1001( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PRISM_03(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_TETRAHEDRONS_021_023:	// 1010
          if ( !ConstructEclipseCell1010( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_TETRAHEDRONS_021_023(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMID_1:				// 1011
          if ( !ConstructEclipseCell1011( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMID_1(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PRISM_01:				// 1100
          if ( !ConstructEclipseCell1100( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PRISM_01(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMID_2:				// 1101
          if ( !ConstructEclipseCell1101( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMID_2(" << i << "," << j << "," << k << ")";
          break;

        case ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_PYRAMID_3:				// 1110
          if ( !ConstructEclipseCell1110( cell, i, j, layer, cellAbove, cellBeneath ) )
            cout << "\n detected a broken cell: ECLIPSE_CELL_PYRAMID_3(" << i << "," << j << "," << k << ")";
          break;
        default:
           throw csmp::Exception( ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns", "switch(cellType) unhandled case");
      }
    }
  }

  cerr << "\n\n";
  cerr << " removed invalid hexahedra: " << badHexahedra_ << '\n';
  cerr << " removed invalid pyramids: " << badPyramids_ << '\n';
  cerr << " removed invalid tetrahedra: " << badTetrahedra_ << '\n';
  cerr << " removed invalid prisms: " << badPrisms_ << '\n';
  cerr << " removed invalid lines: " << badLines_ << '\n';
  cerr << " twisted cells: " << report_.twisted_cells << ", replaced by 2 prisms: " << report_.split_twisted_cells << '\n';
  report_.removed_elements = badHexahedra_ + badPyramids_ + badTetrahedra_ + badPrisms_;

  // 3. store node coordinates
  deque<double> x, y, z;
  for ( uint32_t i = 0u; i <= NX_; ++i ) {
    for ( uint32_t j = 0u; j <= NY_; ++j ) {
      Pillar& pillar = (*this)(i, j);
      for ( size_t k = 0; k < pillar.GetNumPoints(); ++k ) {
        csmp::Point<3u> point = pillar.GetPoint( k );
        // convert to CSMP coordinate
        ConvertFromReservoirToCSMPcoordinateSystem( point );
        x.push_back( point[0] );
        y.push_back( point[1] );
        z.push_back( point[2] );
      }
    }
  }

  for ( auto p : generator_->extraNodes ) {
    ConvertFromReservoirToCSMPcoordinateSystem( p );
    x.push_back( p[0] );
    y.push_back( p[1] );
    z.push_back( p[2] );
  }
  vset.AddXYZ( x, y, z );

  // 5. Set up the rest of the vset
  // There is no neighbor information in the Eclipse data(*.grdecl). The information will be created later.
  vset.RemovePfverts();
  vset.ResizePlist( generator_->plist.size() );
  vset.AddPlist( generator_->plist.begin(), generator_->plist.end() );
  vset.AddElementTypes( generator_->fem_types.begin(), generator_->fem_types.end() );
  AssignBoundaryFlags( vset );   // 4. box and BREP flags of the nodes
  { // material ids: MeshManager reads one per element through VSet::Pmtrl()
    const vector<int32_t> pmtrl( generator_->fem_types.size(), UNSPECIFIED );
    vset.AddPmtrl( pmtrl.begin(), pmtrl.end() );
  }
}




bool CornerPointGrid::ConstructEclipseCell0000( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k, ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  if ( cell.twist_split ) {   // twisted cell, see SplitTwistedHexahedra()
    if ( ConstructTwoPrisms( cell, i, j, k, true ) ) return true;
    badPrisms_ += 2;
    return false;
  }
  bool faceAboveIsQuad = !cellAbove || generator_->getShapeOfBottomFace( *cellAbove ) == FACE_TYPE::FULL_QUAD;
  bool faceBeneathIsQuad = !cellBeneath || generator_->getShapeOfTopFace( *cellBeneath ) == FACE_TYPE::FULL_QUAD;

  size_t invalid_hexs = 0;
  size_t invalid_pyrs = 0;
  size_t invalid_tets = 0;
  size_t invalid_pris = 0;

  vector<size_t> new_elements;

  if ( faceAboveIsQuad ) {
    if ( faceBeneathIsQuad ) {
      if ( generator_->ConstructHexahedron( cell ) ) {
        size_t eid = generator_->EmitHexahedron( cell );
        AddElementToMap( i, j, k, eid );
        new_elements.push_back( eid );
      }
      else {
        invalid_hexs++;
      }

      badHexahedra_ += invalid_hexs;
    }
    else {
      size_t centroid = generator_->generateCellCentroid( cell );
      if ( centroid == 0 ) return false;

      switch ( generator_->getShapeOfTopFace( *cellBeneath ) ) {
        case FACE_TYPE::SPLIT_02_OR_46:
          // Top face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 1, 2, 3, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Left face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 4, 5, 1, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Right face
          if ( generator_->ConstructPyramidOnFace( cell, 3, 2, 6, 7, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Front face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 3, 7, 4, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Back face
          if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Bottom faces
          if ( generator_->ConstructTetrahedronOnFace( cell, 6, 5, 4, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }
          if ( generator_->ConstructTetrahedronOnFace( cell, 6, 4, 7, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }

          badPyramids_ += invalid_pyrs;
          badTetrahedra_ += invalid_tets;

          break;

        case FACE_TYPE::SPLIT_13_OR_57:
          // Top face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 1, 2, 3, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Left face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 4, 5, 1, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Right face
          if ( generator_->ConstructPyramidOnFace( cell, 3, 2, 6, 7, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Front face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 3, 7, 4, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Back face
          if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Bottom faces
          if ( generator_->ConstructTetrahedronOnFace( cell, 7, 6, 5, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }
          if ( generator_->ConstructTetrahedronOnFace( cell, 7, 5, 4, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }

          badPyramids_ += invalid_pyrs;
          badTetrahedra_ += invalid_tets;

          break;

        default:
          throw csmp::Exception( FATAL_ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns", "Hexahedron with unknown bottom face" );
      }
    }
  }
  else {
    if ( faceBeneathIsQuad ) {
      size_t centroid = generator_->generateCellCentroid( cell );
      if ( centroid == 0 ) return false;

      switch ( generator_->getShapeOfBottomFace( *cellAbove ) ) {
        case FACE_TYPE::SPLIT_02_OR_46:
          // Left face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 4, 5, 1, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Right face
          if ( generator_->ConstructPyramidOnFace( cell, 3, 2, 6, 7, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Front face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 3, 7, 4, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Back face
          if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Bottom face
          if ( generator_->ConstructPyramidOnFace( cell, 7, 6, 5, 4, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Top faces
          if ( generator_->ConstructTetrahedronOnFace( cell, 0, 1, 2, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }
          if ( generator_->ConstructTetrahedronOnFace( cell, 0, 2, 3, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }

          badPyramids_ += invalid_pyrs;
          badTetrahedra_ += invalid_tets;

          break;

        case FACE_TYPE::SPLIT_13_OR_57:
          // Left face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 4, 5, 1, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Right face
          if ( generator_->ConstructPyramidOnFace( cell, 3, 2, 6, 7, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Front face
          if ( generator_->ConstructPyramidOnFace( cell, 0, 3, 7, 4, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Back face
          if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Bottom face
          if ( generator_->ConstructPyramidOnFace( cell, 7, 6, 5, 4, centroid ) ) {
            size_t eid = generator_->EmitPyramid( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_pyrs++;
          }
          // Top faces
          if ( generator_->ConstructTetrahedronOnFace( cell, 1, 2, 3, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }
          if ( generator_->ConstructTetrahedronOnFace( cell, 1, 3, 0, centroid ) ) {
            size_t eid = generator_->EmitTetrahedron( cell );
            AddElementToMap( i, j, k, eid );
            new_elements.push_back( eid );
          }
          else {
            invalid_tets++;
          }

          badPyramids_ += invalid_pyrs;
          badTetrahedra_ += invalid_tets;

          break;

        default:
          throw csmp::Exception( FATAL_ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns", "Hexahedron with unknown bottom face" );
      }
    }
    else {
      auto topShape = generator_->getShapeOfBottomFace( *cellAbove );
      auto bottomShape = generator_->getShapeOfTopFace( *cellBeneath );

      size_t centroid = generator_->generateCellCentroid( cell );
      if ( centroid == 0 ) return false;

      switch ( topShape ) {
        case FACE_TYPE::SPLIT_02_OR_46:
          switch ( bottomShape ) {
            case FACE_TYPE::SPLIT_02_OR_46:
              if ( generator_->ConstructPrism( cell, 6, 5, 4, 2, 1, 0 ) ) {
                size_t eid = generator_->EmitPrism( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pris++;
              }
              if ( generator_->ConstructPrism( cell, 0, 2, 3, 4, 6, 7 ) ) {
                size_t eid = generator_->EmitPrism( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pris++;
              }
              badPrisms_ += invalid_pris;
              
              break;
              
            case FACE_TYPE::SPLIT_13_OR_57:
              if ( generator_->ConstructPyramidOnFace( cell, 0, 4, 5, 1, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Right face
              if ( generator_->ConstructPyramidOnFace( cell, 3, 2, 6, 7, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Front face
              if ( generator_->ConstructPyramidOnFace( cell, 0, 3, 7, 4, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Back face
              if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Top faces
              if ( generator_->ConstructTetrahedronOnFace( cell, 0, 1, 2, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              if ( generator_->ConstructTetrahedronOnFace( cell, 0, 2, 3, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              // Bottom faces
              if ( generator_->ConstructTetrahedronOnFace( cell, 7, 6, 5, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              if ( generator_->ConstructTetrahedronOnFace( cell, 7, 5, 4, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              
              badPyramids_ += invalid_pyrs;
              badTetrahedra_ += invalid_tets;
              
              break;
              
            case FACE_TYPE::FULL_QUAD:
              throw csmp::Exception( FATAL_ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns", "FULL_QUAD bottom face not handled" );

            default:
              throw csmp::Exception( FATAL_ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns", "Hexahedron with unknown bottom face" );
          }
          break;
        case FACE_TYPE::SPLIT_13_OR_57:
          switch ( bottomShape ) {
            case FACE_TYPE::SPLIT_02_OR_46:
              // Left face
              if ( generator_->ConstructPyramidOnFace( cell, 0, 4, 5, 1, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Right face
              if ( generator_->ConstructPyramidOnFace( cell, 3, 2, 6, 7, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Front face
              if ( generator_->ConstructPyramidOnFace( cell, 0, 3, 7, 4, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Back face
              if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, centroid ) ) {
                size_t eid = generator_->EmitPyramid( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pyrs++;
              }
              // Top faces
              if ( generator_->ConstructTetrahedronOnFace( cell, 1, 2, 3, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              if ( generator_->ConstructTetrahedronOnFace( cell, 1, 3, 0, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              // Bottom faces
              if ( generator_->ConstructTetrahedronOnFace( cell, 6, 5, 4, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              if ( generator_->ConstructTetrahedronOnFace( cell, 6, 4, 7, centroid ) ) {
                size_t eid = generator_->EmitTetrahedron( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_tets++;
              }
              
              badPyramids_ += invalid_pyrs;
              badTetrahedra_ += invalid_tets;
              
              break;
              
            case FACE_TYPE::SPLIT_13_OR_57:
              if ( generator_->ConstructPrism( cell, 5, 4, 7, 1, 0, 3 ) ) {
                size_t eid = generator_->EmitPrism( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pris++;
              }
              if ( generator_->ConstructPrism( cell, 7, 6, 5, 3, 2, 1 ) ) {
                size_t eid = generator_->EmitPrism( cell );
                AddElementToMap( i, j, k, eid );
                new_elements.push_back( eid );
              }
              else {
                invalid_pris++;
              }
              badPrisms_ += invalid_pris;
              
              break;
              
            default:
              throw csmp::Exception( FATAL_ERROR, "CornerPointGrid::ConstructFiniteElementsFromColumns", "Hexahedron with unknown bottom face" );
          }
          break;
        case FACE_TYPE::SPLIT_X:
          throw csmp::Exception( ERROR, "CornerPointGrid::ConstructEclipseCell0000", "switch case FACE_TYPE::SPLIT_X not handled yet");
        case FACE_TYPE::FULL_QUAD:
          break;
      }
    }
  }

  if ( invalid_hexs > 0 || invalid_pyrs > 0 || invalid_tets > 0 || invalid_pris > 0 )
    return false;

  return true;
}


bool CornerPointGrid::ConstructEclipseCell0001( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructPyramidOnFace( cell, 4, 5, 1, 0, generator_->getNodeID( cell, 3 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else
    invalid_elements++;

  if ( generator_->ConstructPyramidOnFace( cell, 1, 5, 6, 2, generator_->getNodeID( cell, 3 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else
    invalid_elements++;

  badPyramids_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell0010( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructPyramidOnFace( cell, 4, 5, 1, 0, generator_->getNodeID( cell, 2 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  if ( generator_->ConstructPyramidOnFace( cell, 3, 7, 4, 0, generator_->getNodeID( cell, 2 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badPyramids_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell0011( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  generator_->plist.emplace( generator_->elementID, generator_->degenerateToOnePrismAtEdge23( cell ) );
  AddElementToMap( i, j, k, generator_->elementID );
  generator_->fem_types.push_back( ISOPARAMETRIC_LINEAR_PRISM );
  ++generator_->elementID;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell0100( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructPyramidOnFace( cell, 3, 7, 4, 0, generator_->getNodeID( cell, 1 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else
    invalid_elements++;

  if ( generator_->ConstructPyramidOnFace( cell, 2, 6, 7, 3, generator_->getNodeID( cell, 1 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else
    invalid_elements++;

  badPyramids_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell0101( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  auto elementList = generator_->degenerateToTwoTetrahedraAtEdge13( cell );
  generator_->plist.emplace( generator_->elementID, elementList[0] );
  AddElementToMap( i, j, k, generator_->elementID );
  generator_->fem_types.push_back( ISOPARAMETRIC_LINEAR_TETRAHEDRON );
  ++generator_->elementID;
  generator_->plist.emplace( generator_->elementID, elementList[1] );
  AddElementToMap( i, j, k, generator_->elementID );
  generator_->fem_types.push_back( ISOPARAMETRIC_LINEAR_TETRAHEDRON );
  ++generator_->elementID;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell0110( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructPrism( cell, 0, 4, 1, 3, 7, 2 ) ) {
    size_t eid = generator_->EmitPrism( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badPrisms_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

//Eclipse cell type: ECLIPSE_CELL_PYRAMID_0
bool CornerPointGrid::ConstructEclipseCell0111( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructTetrahedronOnFace( cell, 7, 5, 4, generator_->getNodeID( cell, 0 ) ) ) {
    size_t eid = generator_->EmitTetrahedron( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badTetrahedra_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell1000( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructPyramidOnFace( cell, 5, 6, 2, 1, generator_->getNodeID( cell, 0 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  if ( generator_->ConstructPyramidOnFace( cell, 7, 3, 2, 6, generator_->getNodeID( cell, 0 ) ) ) {
    size_t eid = generator_->EmitPyramid( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badPyramids_ += invalid_elements;

  if ( invalid_elements > 0 ) 
    return false;

  return true;
}


bool CornerPointGrid::ConstructEclipseCell1001( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  generator_->plist.emplace( generator_->elementID, generator_->degenerateToOnePrismAtEdge30( cell ) );
  AddElementToMap( i, j, k, generator_->elementID );
  generator_->fem_types.push_back( ISOPARAMETRIC_LINEAR_PRISM );
  ++generator_->elementID;

  return true;
}

//Eclipse cell type: ECLIPSE_CELL_TETRAHEDRONS_021_023
bool CornerPointGrid::ConstructEclipseCell1010( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  auto elementList = generator_->degenerateToTwoTetrahedrasAtEdge02( cell );
  generator_->plist.emplace( generator_->elementID, elementList[0] );
  AddElementToMap( i, j, k, generator_->elementID );
  generator_->fem_types.push_back( ISOPARAMETRIC_LINEAR_TETRAHEDRON );
  ++generator_->elementID;
  generator_->plist.emplace( generator_->elementID, elementList[1] );
  AddElementToMap( i, j, k, generator_->elementID );
  generator_->fem_types.push_back( ISOPARAMETRIC_LINEAR_TETRAHEDRON );
  ++generator_->elementID;

  return true;
}

//Eclipse cell type: ECLIPSE_CELL_PYRAMID_1
bool CornerPointGrid::ConstructEclipseCell1011( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructTetrahedronOnFace( cell, 6, 5, 4, generator_->getNodeID( cell, 1 ) ) ) {
    size_t eid = generator_->EmitTetrahedron( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badTetrahedra_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

bool CornerPointGrid::ConstructEclipseCell1100( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructPrism( cell, 0, 3, 7, 1, 2, 6 ) ) {
    size_t eid = generator_->EmitPrism( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badPrisms_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

//Eclipse cell type: ECLIPSE_CELL_PYRAMID_2
bool CornerPointGrid::ConstructEclipseCell1101( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructTetrahedronOnFace( cell, 7, 6, 5, generator_->getNodeID( cell, 2 ) ) ) {
    size_t eid = generator_->EmitTetrahedron( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badTetrahedra_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}

//Eclipse cell type: ECLIPSE_CELL_PYRAMID_3
bool CornerPointGrid::ConstructEclipseCell1110( ColumnCell&  cell, uint32_t& i, uint32_t& j, uint32_t& k,
                                                ColumnCell* cellAbove, ColumnCell* cellBeneath ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructTetrahedronOnFace( cell, 7, 6, 4, generator_->getNodeID( cell, 3 ) ) ) {
    size_t eid = generator_->EmitTetrahedron( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else invalid_elements++;


  badTetrahedra_ += invalid_elements;

  if ( invalid_elements > 0 ) {
    //this->elementMap.erase(ijk(i, j, k));
//    for ( auto eid : new_elements ) {
      //generator_->plist.erase(eid);
      //generator_->fem_types.pop_back();
      //--generator_->elementID;
//    }
    throw csmp::Exception( ERROR, "CornerPointGrid::ConstructEclipseCell1110(Pyramid)", "encountered invalid element(s)" );
    return false;
  }

  return true;
}

bool CornerPointGrid::ConstructLineElement( uint32_t& i, uint32_t& j, uint32_t& k, size_t& new_elemt_idx ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  auto it = columns_.find( make_pair( i, j ) );
  if ( it == columns_.end() ) return false;

  generator_->setIJ( i, j );

  // the cell of layer k (indexing the column with k took the wrong cell when inactive cells were above it)
  ColumnCell* const found = FindCell( i, j, k );
  if ( !found ) return false;
  ColumnCell&  cell = *found;

  if ( generator_->ConstructLine( cell ) ) {
    size_t eid = generator_->EmitLine( cell );
    AddElementToMap( i, j, k, eid );
    new_elemt_idx = eid;
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badLines_ += invalid_elements;

  if ( invalid_elements > 0 || new_elements.size() == 0 )
    return false;

  return true;
}


bool CornerPointGrid::ConstructLineElement( ColumnCell& cell, uint32_t& i, uint32_t& j, uint32_t& k ) {
  size_t invalid_elements = 0;
  vector<size_t> new_elements;

  if ( generator_->ConstructLine( cell ) ) {
    size_t eid = generator_->EmitLine( cell );
    AddElementToMap( i, j, k, eid );
    new_elements.push_back( eid );
  }
  else {
    invalid_elements++;
  }

  badLines_ += invalid_elements;

  if ( invalid_elements > 0 )
    return false;

  return true;
}



/**
MASTER METHOD for the creation of corner point grids
from the original cell-centered grids read by the EclipseInterface.

The PolygonGridManager is used to construct the pillars.

@todo this is confused! - why should the corner point grid be responsible for building the CSMP model? - code should be in the EclipseModel

@todo regions are not recognised properly.
*/
void CornerPointGrid::CreateModel( const string&     model_name,
                                   csmp::VSet<3U>&        vset,
                                   csmp::ModelTopology&   model_topology,
                                   const vector<double>& zcorn,
                                   set<string>& regions,
                                   set<string>& faults,
                                   set<string>&  wells,
                                   bool tetra_mesh, bool exclude_inactive_cells )
{
  // 1. Initialise grid specs
  InitializeGridSpecs();

  // 2. Construct pillars and columns
  ConstructPillarsAndColumns( zcorn );

  // 3. Construct FEs from columns and add to Vset
  ConstructFiniteElementsFromColumns( vset );
}


/// the cell of layer k in column (i,j) if it has elements, otherwise nullptr
ColumnCell* CornerPointGrid::FindCell( uint32_t i, uint32_t j, uint32_t k )
{
  auto it = columns_.find( make_pair( i, j ) );
  if ( it == columns_.end() ) return nullptr;
  for ( auto& cell : it->second.cells_ )
    if ( cell.k == k ) return &cell;
  return nullptr;
}


/**
Counts the lateral faces between active cells of the same layer whose corner depths differ (fault throw). Such faces only
partly touch each other: the elements on either side share no nodes there, so in the CSMP mesh these faults are sealing.
*/
size_t CornerPointGrid::CountFaultThrowFaces()
{
  size_t count{ 0 };
  for ( auto& [index, column] : columns_ ) {
       const uint32_t i{ index.first }, j{ index.second };
       for ( auto& cell : column.cells_ ) {
            const uint32_t k{ static_cast<uint32_t>( cell.k ) };
            if ( ColumnCell* n = i + 1 < NX_ ? FindCell( i + 1, j, k ) : nullptr )   // I+ face: pillars ne, se
              if ( cell.z[1][0] != n->z[0][0] || cell.z[1][1] != n->z[0][1] || cell.z[2][0] != n->z[3][0] || cell.z[2][1] != n->z[3][1] )
                ++count;
            if ( ColumnCell* n = j + 1 < NY_ ? FindCell( i, j + 1, k ) : nullptr )   // J+ face: pillars sw, se
              if ( cell.z[3][0] != n->z[0][0] || cell.z[3][1] != n->z[0][1] || cell.z[2][0] != n->z[1][0] || cell.z[2][1] != n->z[1][1] )
                ++count;
         }
    }
  return count;
}


/**
Regular cells (classification 0000) whose hexahedron has det J <= 0 at an integration point intersect themselves. This
happens with very wide, extremely thin cells that are a little twisted, so that their plan view is not convex. Such a cell is
replaced by 2 prisms: top and bottom face are split along the same diagonal, the side faces stay quadrilaterals. The diagonal
must match the face shared with the cell above (already decided) and with a degenerate cell beneath; a regular cell
beneath adapts to the split face (CellGenerator::getShapeOfTopFace()). The first diagonal for which both prisms are valid is
taken; if there is none, the cell is left out as before and reported.
*/
void CornerPointGrid::SplitTwistedHexahedra()
{
  for ( auto& [index, column] : columns_ ) {
       const uint32_t i{ index.first }, j{ index.second };
       generator_->setIJ( i, j );
       auto& cells = column.cells_;
       for ( size_t c{ 0 }; c < cells.size(); ++c ) {
            ColumnCell& cell = cells[c];
            if ( cell.classification != ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_HEXAHEDRON ) continue;
            if ( generator_->ConstructHexahedron( cell ) ) continue;
            ++report_.twisted_cells;

            std::int8_t required{ 0 };
            bool conflict{ false };
            auto require = [&]( FACE_TYPE shape ) {
                if ( shape == FACE_TYPE::SPLIT_X ) { conflict = true; return; }
                const std::int8_t d = shape == FACE_TYPE::SPLIT_02_OR_46 ? 1 : shape == FACE_TYPE::SPLIT_13_OR_57 ? 2 : 0;
                if ( d == 0 ) return;
                if ( required && required != d ) conflict = true;
                required = d;
              };
            if ( c > 0 ) require( generator_->getShapeOfBottomFace( cells[c - 1] ) );
            if ( c + 1 < cells.size() && cells[c + 1].classification != ECLIPSE_CELL_CLASSIFICATION::ECLIPSE_CELL_HEXAHEDRON )
              require( generator_->getShapeOfTopFace( cells[c + 1] ) );

            if ( !conflict )
              for ( std::int8_t d : { std::int8_t( 1 ), std::int8_t( 2 ) } ) {
                   if ( required && d != required ) continue;
                   cell.twist_split = d;
                   if ( ConstructTwoPrisms( cell, i, j, static_cast<uint32_t>( cell.k ), false ) ) break;
                   cell.twist_split = 0;
                }
            if ( cell.twist_split ) ++report_.split_twisted_cells;
            else cerr << "\n twisted cell (" << i << ',' << j << ',' << cell.k << ") cannot be split into 2 valid prisms; it is left out";
         }
    }
}


/// the 2 prisms of a twisted cell (cell.twist_split); both are checked before either is emitted
bool CornerPointGrid::ConstructTwoPrisms( ColumnCell& cell, uint32_t i, uint32_t j, uint32_t k, bool emit )
{
  // vertex orders as for a hexahedron whose top and bottom neighbours are split along the same diagonal (see ConstructEclipseCell0000)
  static const size_t prisms[2][2][6] = { { { 6, 5, 4, 2, 1, 0 }, { 0, 2, 3, 4, 6, 7 } },     // diagonals 0-2 and 4-6
                                          { { 5, 4, 7, 1, 0, 3 }, { 7, 6, 5, 3, 2, 1 } } };   // diagonals 1-3 and 5-7
  if ( cell.twist_split < 1 || cell.twist_split > 2 ) return false;
  const auto& p = prisms[cell.twist_split - 1];
  auto construct = [&]( const size_t* v ) { return generator_->ConstructPrism( cell, v[0], v[1], v[2], v[3], v[4], v[5] ); };
  if ( !construct( p[0] ) || !construct( p[1] ) ) return false;
  if ( emit )
    for ( const auto& v : p ) {
         construct( v );   // sets the vertex ids of this prism
         AddElementToMap( i, j, k, generator_->EmitPrism( cell ) );
      }
  return true;
}


/**
Box boundary flags (VSet::BFlag) and BREP flags (VSet::BREP_Flag, TOPOTYPE) of the nodes, derived from the topology of the
grid instead of coordinates. A face of a cell is on the outside of the model if no cell with elements touches it:
- top and bottom: the cell above / beneath in the column does not share all four corners;
- sides: no cell of the neighbouring column overlaps the face on the two shared pillars (so faces across a fault throw count
  as inside).
Outside faces on the outer planes of the grid get the box side they face: TOP for the top face of the uppermost cell of a
column, BOTTOM for the bottom face of the lowest, and LEFT / RIGHT / FRONT / BACK for side faces in the first or last row of
active columns in I or J (which side is decided from the orientation of the grid). All other outside faces, i.e. stair steps
of the outline and cavities around inactive cells, get IRREGULAR. A node takes the most specific flag of its faces (edges,
corners: mostSpecificBoundaryFlag()); nodes on no outside face get NOT.
TOPOTYPE: EXTERIOR_SURFACE, EXTERIOR_LINE or EXTERIOR_POINT for nodes on outside faces of 1, 2 or more orientations
(I-, I+, J-, J+, top, bottom), MESH_VERTEX inside. (Before, every node that was not a pillar end point was flagged IRREGULAR,
including all interior nodes, and no TOPOTYPE was set.)
*/
void CornerPointGrid::AssignBoundaryFlags( VSet<3U>& vset )
{
  // extent of the active columns in I and J
  uint32_t imin{ UINT32_MAX }, imax{ 0U }, jmin{ UINT32_MAX }, jmax{ 0U };
  for ( auto& [index, column] : columns_ )
    if ( !column.cells_.empty() ) {
         imin = std::min( imin, index.first );  imax = std::max( imax, index.first );
         jmin = std::min( jmin, index.second ); jmax = std::max( jmax, index.second );
      }

  // box side faced by the I-, I+, J-, J+ faces: the lateral side whose outward normal is closest to the grid direction
  BOX_BOUNDARY side_of[4] = { LEFT, RIGHT, FRONT, BACK };
  {
    Point<3U> o( (*this)(0, 0).StartPoint() ), pi( (*this)(NX_, 0).StartPoint() ), pj( (*this)(0, NY_).StartPoint() );
    ConvertFromReservoirToCSMPcoordinateSystem( o );
    ConvertFromReservoirToCSMPcoordinateSystem( pi );
    ConvertFromReservoirToCSMPcoordinateSystem( pj );
    const double di[2] = { pi[0] - o[0], pi[2] - o[2] }, dj[2] = { pj[0] - o[0], pj[2] - o[2] };   // horizontal: x, z
    const double outward[4][2] = { { -di[0], -di[1] }, { di[0], di[1] }, { -dj[0], -dj[1] }, { dj[0], dj[1] } };
    Box box;
    for ( size_t f{ 0 }; f < 4; ++f ) {
         double best{ -2. };
         for ( BOX_BOUNDARY side : { LEFT, RIGHT, FRONT, BACK } ) {
              vector<double> n;
              box.UnitNormalTo( side, 3U, n );
              const double len = std::hypot( outward[f][0], outward[f][1] );
              const double dot = len > 0. ? ( n[0] * outward[f][0] + n[2] * outward[f][1] ) / len : 0.;
              if ( dot > best ) { best = dot; side_of[f] = side; }
           }
      }
  }

  // per node: labels (bit per box side or IRREGULAR) and orientations of the outside faces it is on
  const BOX_BOUNDARY labels[7] = { TOP, BOTTOM, LEFT, RIGHT, FRONT, BACK, IRREGULAR };
  auto bitOf = [&]( BOX_BOUNDARY b ) { for ( uint8_t n{ 0 }; n < 7; ++n ) if ( labels[n] == b ) return uint8_t( 1U << n ); return uint8_t( 0 ); };
  vector<uint8_t> node_labels( vset.Vertices(), 0 ), node_orientations( vset.Vertices(), 0 );

  // local vertices of the faces: top, bottom, I-, I+, J-, J+
  static const size_t face_vertices[6][4] = { { 0, 1, 2, 3 }, { 4, 5, 6, 7 }, { 0, 3, 7, 4 }, { 1, 2, 6, 5 }, { 0, 1, 5, 4 }, { 3, 2, 6, 7 } };
  // side faces: pillars (cell.z index) of this cell and the matching pillars of the neighbouring cell
  static const size_t own_pillars[4][2]   = { { 0, 3 }, { 1, 2 }, { 0, 1 }, { 3, 2 } };
  static const size_t other_pillars[4][2] = { { 1, 2 }, { 0, 3 }, { 3, 2 }, { 0, 1 } };
  const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };

  auto mark = [&]( ColumnCell& cell, size_t face, BOX_BOUNDARY label ) {
      for ( size_t v : face_vertices[face] ) {
           const size_t node = generator_->getNodeID( cell, v );
           node_labels[node] |= bitOf( label );
           node_orientations[node] |= uint8_t( 1U << face );
        }
    };

  for ( auto& [index, column] : columns_ ) {
       const uint32_t i{ index.first }, j{ index.second };
       auto& cells = column.cells_;
       for ( size_t c{ 0 }; c < cells.size(); ++c ) {
            ColumnCell& cell = cells[c];
            generator_->setIJ( i, j );
            // top and bottom
            bool top_shared{ c > 0 }, bottom_shared{ c + 1 < cells.size() };
            for ( size_t v{ 0 }; v < 4; ++v ) {
                 if ( c > 0 && cells[c - 1].z[v][1] != cell.z[v][0] ) top_shared = false;
                 if ( c + 1 < cells.size() && cells[c + 1].z[v][0] != cell.z[v][1] ) bottom_shared = false;
              }
            if ( !top_shared )    mark( cell, 0, c == 0 ? TOP : IRREGULAR );
            if ( !bottom_shared ) mark( cell, 1, c + 1 == cells.size() ? BOTTOM : IRREGULAR );
            // sides
            for ( size_t f{ 0 }; f < 4; ++f ) {
                 const size_t a{ own_pillars[f][0] }, b{ own_pillars[f][1] };
                 if ( cell.z[a][0] == cell.z[a][1] && cell.z[b][0] == cell.z[b][1] ) continue;   // collapsed face
                 bool touched{ false };
                 const long ni{ long( i ) + di[f] }, nj{ long( j ) + dj[f] };
                 if ( ni >= 0 && nj >= 0 && ni < long( NX_ ) && nj < long( NY_ ) ) {
                      auto it = columns_.find( make_pair( uint32_t( ni ), uint32_t( nj ) ) );
                      if ( it != columns_.end() )
                        for ( auto& other : it->second.cells_ ) {
                             for ( size_t p{ 0 }; p < 2 && !touched; ++p ) {
                                  const size_t own{ own_pillars[f][p] }, oth{ other_pillars[f][p] };
                                  touched = std::max( cell.z[own][0], other.z[oth][0] ) < std::min( cell.z[own][1], other.z[oth][1] );
                               }
                             if ( touched ) break;
                          }
                   }
                 if ( touched ) continue;
                 const bool outer_plane = ( f == 0 && i == imin ) || ( f == 1 && i == imax ) || ( f == 2 && j == jmin ) || ( f == 3 && j == jmax );
                 generator_->setIJ( i, j );
                 mark( cell, 2 + f, outer_plane ? side_of[f] : IRREGULAR );
              }
         }
    }

  vector<int8_t> bflags( vset.Vertices(), NOT ), brep( vset.Vertices(), MESH_VERTEX );
  for ( size_t n{ 0 }; n < vset.Vertices(); ++n ) {
       if ( !node_labels[n] ) continue;
       set<BOX_BOUNDARY> flags;
       for ( uint8_t b{ 0 }; b < 7; ++b ) if ( node_labels[n] & ( 1U << b ) ) flags.insert( labels[b] );
       bflags[n] = mostSpecificBoundaryFlag( flags, 3U );
       const size_t orientations = std::bitset<8>( node_orientations[n] ).count();
       brep[n] = orientations == 1 ? EXTERIOR_SURFACE : orientations == 2 ? EXTERIOR_LINE : EXTERIOR_POINT;
    }
  vset.AddBFlags( bflags.begin(), bflags.end() );
  vset.AddBREP_Flags( brep.begin(), brep.end() );
}


void CornerPointGrid::AddElementToMap( uint32_t i, uint32_t j, uint32_t k, size_t elementID )
{
  this->elementMap.emplace( ijk( i, j, k ), elementID );
}


template<class VarType>
void CornerPointGrid::WritePropertyToVSet( csmp::VSet<3U>&             vset,
                                           const vector<VarType>& prop_data,
                                           const string&          prop_name,
                                           const csmp::PLACEMENT&      prop_place ) const
{
  /// correcting data cell id's due to existance of embedded cells
  VarType var;
  var = 0.;
  vector<VarType> cell_data( vset.Elements(), var );
  for ( auto& entry : elementMap ) {
    auto coord = entry.first;
    size_t idx = coord.i + coord.j * NX_ + coord.k * NX_x_NY_;
    cell_data[entry.second] = prop_data[idx];
  }
  if ( prop_place == csmp::NODE ) {
    // Add nodal data to vset
    vector<VarType> nodal_data;
    // TODO: why node property?
    extrapolateElementToNodeProperty<3U, VarType>( vset, cell_data, nodal_data );
    //csmp::FEM_Data<VarType> property_values( prop_place, nodal_data );
    const size_t array_length = (var.Size() > 9U) ? var.Size() : 0U;
    assert( array_length == 1 );
    PropertyData property_values( prop_place, VarType::VariableType, 3U, 0U );
    property_values.Reserve( nodal_data.size() );
    for ( const auto& it : nodal_data ) pushBack( property_values, it );
    vset.AddData( prop_name.c_str(), property_values );
  }
  else {
    // Add cell data to vset
    // csmp::FEM_Data<VarType> property_values( prop_place, cell_data );
    PropertyData property_values( prop_place, VarType::VariableType, 3U, 0U );
    property_values.Reserve( cell_data.size() );
    for ( const auto& it : cell_data ) pushBack( property_values, it );
    vset.AddData( prop_name.c_str(), property_values );
  }

} // end WritePropertyToVSet

template void CornerPointGrid::WritePropertyToVSet( csmp::VSet<3U>&, const vector<ScalarVariable>&, const string&, const csmp::PLACEMENT& ) const;
template void CornerPointGrid::WritePropertyToVSet( csmp::VSet<3U>&, const vector<VectorVariable<3U> >&, const string&, const csmp::PLACEMENT& ) const;
template void CornerPointGrid::WritePropertyToVSet( csmp::VSet<3U>&, const vector<TensorVariable<3U> >&, const string&, const csmp::PLACEMENT& ) const;
template void CornerPointGrid::WritePropertyToVSet( csmp::VSet<3U>&, const vector<ArrayVariable>&, const string&, const csmp::PLACEMENT& ) const;
template void CornerPointGrid::WritePropertyToVSet( csmp::VSet<3U>&, const vector<FlaggedArrayVariable>&, const string&, const csmp::PLACEMENT& ) const;


void CornerPointGrid::Resize( uint32_t i_pillar_max, uint32_t j_pillar_max )
{
  pillars_.resize( i_pillar_max * j_pillar_max );
}


/**
accessing the contained pillars
*/
Pillar & CornerPointGrid::operator()( uint32_t i, uint32_t j )
{
  assert( i <= NX_ );
  assert( j <= NY_ );

  return pillars_[j * (NX_ + 1) + i];
}

// CELL CENTERED GRID

CellCenteredGrid::CellCenteredGrid()
  :dx_( 3U )
{
}


CellCenteredGrid::~CellCenteredGrid()
{
}


void CellCenteredGrid::Clear()
{
  /// grid
  tops_.clear();
  dx_.clear();
  dy_.clear();
  dz_.clear();
}


size_t CellCenteredGrid::GetNumCells() const
{
  return NX_*NY_*NZ_;
}


vector<csmp::ScalarVariable>& CellCenteredGrid::GetCellDepths()
{
  return tops_;
}


vector<ScalarVariable>& CellCenteredGrid::GetCellSizes( size_t i )
{
  if ( i == 0 )
    return dx_;
  if ( i == 1 )
    return dy_;
  return dz_;
}


void CellCenteredGrid::AssignDimensionX( size_t NX )
{
  NX_ = NX;
}


void CellCenteredGrid::AssignDimensionY( size_t NY )
{
  NY_ = NY;
}


void CellCenteredGrid::AssignDimensionZ( size_t NZ )
{
  NZ_ = NZ;
}

} // end namespace csmp
