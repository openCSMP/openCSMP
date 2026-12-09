// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/**
    @file EclipseImport.cpp

    Implementation of the redesigned Eclipse import (EclipseImport.h): reading, geometry, cell map, wells, fault
    surfaces, properties and regions. The conversion of cells into elements is in EclipseCellConverter.cpp (stage 2:
    moved from CornerPointGrid / CellGenerator, same mesh as the old path).
*/

#include "EclipseImport.h"

#include "ErrorHandler.h"
#include "FiniteElement.h"
#include "ArrayVariable.h"
#include "PropertyData.h"
#include "PropertyDatabase.h"
#include "ScalarVariable.h"
#include "TensorVariable.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

namespace csmp::eclipse {

namespace {

const char* const where_parser{ "eclipse::GrdeclParser" };

std::string upper( std::string s )
{
    for ( char& c : s ) c = static_cast<char>( std::toupper( static_cast<unsigned char>( c ) ) );
    return s;
}

/// "(I,J,K)" 1-based, as in Eclipse
std::string cellName( const CellIndex& c )
{
    return "(" + std::to_string( c.i + 1 ) + "," + std::to_string( c.j + 1 ) + "," + std::to_string( c.k + 1 ) + ")";
}

CellIndex cellOfLinear( const GridDimensions& d, size_t n )
{
    return { uint32_t( n % d.nx ), uint32_t( ( n / d.nx ) % d.ny ), uint32_t( n / ( size_t( d.nx ) * d.ny ) ) };
}

// ---- reading helpers ------------------------------------------------------------------------------------------------

/// the tokens of one record, without its terminating '/'; throws if the stream ends first
std::vector<Token> readRecord( GrdeclTokenizer& tok, const std::string& keyword )
{
    std::vector<Token> record;
    for ( ;; ) {
         Token t = tok.Next();
         if ( t.kind == Token::Kind::Terminator ) return record;
         if ( t.kind == Token::Kind::End )
           throw csmp::Exception( ERROR, where_parser, keyword, "has no terminating '/' (" + tok.Source() + ", line "
                                  + std::to_string( tok.Line() ) + ")" );
         record.push_back( std::move( t ) );
      }
}

std::string location( const GrdeclTokenizer& tok, const Token& t )
{
    return tok.Source() + ", line " + std::to_string( t.line ? t.line : tok.Line() );
}

double toDouble( const std::string& text, const std::string& keyword, const std::string& where )
{
    std::string s( text );
    for ( char& c : s ) if ( c == 'D' || c == 'd' ) c = 'E';   // Fortran exponent
    size_t used{ 0 };
    double v{ 0. };
    try { v = std::stod( s, &used ); }
    catch ( const std::exception& ) { used = 0; }
    if ( used != s.size() || s.empty() )
      throw csmp::Exception( ERROR, where_parser, keyword, "value '" + text + "' is not a number (" + where + ")" );
    return v;
}

size_t toCount( const std::string& text, const std::string& keyword, const std::string& where )
{
    const double v = toDouble( text, keyword, where );
    if ( v < 0. || v != std::floor( v ) )
      throw csmp::Exception( ERROR, where_parser, keyword, "'" + text + "' is not a count (" + where + ")" );
    return size_t( v );
}

/// the numbers of an array record, repeat counts n*v expanded; defaults (n*) are not allowed in arrays
std::vector<double> readArray( GrdeclTokenizer& tok, const std::string& keyword )
{
    std::vector<double> values;
    for ( const Token& t : readRecord( tok, keyword ) ) {
         const std::string where = location( tok, t );
         const size_t star = t.text.find( '*' );
         if ( star == std::string::npos ) { values.push_back( toDouble( t.text, keyword, where ) ); continue; }
         const size_t n = toCount( t.text.substr( 0, star ), keyword, where );
         if ( star + 1 == t.text.size() )
           throw csmp::Exception( ERROR, where_parser, keyword, "default values '" + t.text + "' are not allowed in arrays (" + where + ")" );
         values.insert( values.end(), n, toDouble( t.text.substr( star + 1 ), keyword, where ) );
      }
    return values;
}

/// the items of a record with defaults n* expanded into n empty items
std::vector<std::optional<std::string>> expandRecord( const std::vector<Token>& record, const GrdeclTokenizer& tok,
                                                      const std::string& keyword )
{
    std::vector<std::optional<std::string>> items;
    for ( const Token& t : record ) {
         if ( t.kind == Token::Kind::Value && t.text.size() > 1 && t.text.back() == '*' ) {
              items.insert( items.end(), toCount( t.text.substr( 0, t.text.size() - 1 ), keyword, location( tok, t ) ), std::nullopt );
              continue;
           }
         items.emplace_back( t.text );
      }
    return items;
}

/// records of a list keyword (FAULTS, WELSPECS, COMPDAT, ...) up to the empty record that ends the list
template<class Handler>
void readList( GrdeclTokenizer& tok, const std::string& keyword, Handler handle )
{
    for ( ;; ) {
         const std::vector<Token> record = readRecord( tok, keyword );
         if ( record.empty() ) return;
         handle( record );
      }
}

CellFace parseFace( std::string text, const std::string& where )
{
    text = upper( text );
    if ( text == "X" || text == "X+" || text == "I" || text == "I+" ) return CellFace::Xplus;
    if ( text == "X-" || text == "I-" ) return CellFace::Xminus;
    if ( text == "Y" || text == "Y+" || text == "J" || text == "J+" ) return CellFace::Yplus;
    if ( text == "Y-" || text == "J-" ) return CellFace::Yminus;
    if ( text == "Z" || text == "Z+" || text == "K" || text == "K+" ) return CellFace::Zplus;
    if ( text == "Z-" || text == "K-" ) return CellFace::Zminus;
    throw csmp::Exception( ERROR, where_parser, "FAULTS", "unknown face '" + text + "' (" + where + ")" );
}

/// 1-based Eclipse index → 0-based, checked against the grid dimension
uint32_t index0( const std::optional<std::string>& item, uint32_t n, const std::string& keyword, const std::string& where )
{
    if ( !item ) throw csmp::Exception( ERROR, where_parser, keyword, "an index is defaulted (" + where + ")" );
    const size_t v = toCount( *item, keyword, where );
    if ( v < 1 || ( n > 0 && v > n ) )
      throw csmp::Exception( ERROR, where_parser, keyword, "index " + *item + " outside 1.." + std::to_string( n ) + " (" + where + ")" );
    return uint32_t( v - 1 );
}

const std::set<std::string> non_standard_connections{ "NNC", "EDITNNC", "EDITNNCR", "NNCGEN", "PINCH" };
const std::set<std::string> keywords_without_data{
    "NOECHO", "ECHO", "RUNSPEC", "GRID", "EDIT", "PROPS", "REGIONS", "SOLUTION", "SUMMARY", "SCHEDULE", "NONNC", "NEWTRAN",
    "OLDTRAN", "ENDBOX", "ENDFIN", "METRIC", "FIELD", "LAB", "INIT", "UNIFOUT", "UNIFIN", "FMTOUT", "FMTIN" };
/// unknown keywords whose data are several records ended by an empty record
const std::set<std::string> list_keywords_to_skip{
    "EQUALS", "COPY", "ADD", "MULTIPLY", "MINVALUE", "MAXVALUE", "OPERATE", "WCONPROD", "WCONINJE", "WCONHIST", "WCONINJH",
    "WELOPEN", "COMPORD", "GRUPTREE", "WELTARG", "THPRES" };
const std::set<std::string> real_arrays{
    "PORO", "PERMX", "PERMY", "PERMZ", "NTG", "PRESSURE", "SWAT", "SOIL", "SGAS", "MULTX", "MULTY", "MULTZ", "MULTPV" };
const std::set<std::string> integer_arrays{
    "SATNUM", "PVTNUM", "EQLNUM", "FIPNUM", "ROCKNUM", "FACIES", "ZONES", "MULTNUM", "IMBNUM", "OPERNUM" };

/// appends elements (nodes, type) to the VSet: element lists, types and material ids are written again as a whole
std::vector<size_t> appendElements( MeshResult& result, const std::vector<std::pair<std::vector<size_t>, CSMP_FEM_TYPE>>& added )
{
    VSet<3U>& vset = result.vset;
    const size_t old_count = vset.Elements();
    std::deque<std::vector<size_t>> plist;
    std::vector<int8_t> types;
    for ( size_t e{ 0 }; e < old_count; ++e ) {
         std::vector<size_t> nodes( vset.PlistSize( e ) );
         for ( uint32_t n{ 0 }; n < nodes.size(); ++n ) nodes[n] = vset.Plist( e, n );
         plist.push_back( std::move( nodes ) );
         types.push_back( int8_t( vset.ElementType( e ) ) );
      }
    std::vector<size_t> ids;
    for ( const auto& [nodes, type] : added ) {
         ids.push_back( plist.size() );
         plist.push_back( nodes );
         types.push_back( int8_t( type ) );
      }
    vset.RemovePfverts();
    vset.ResizePlist( plist.size() );
    vset.AddPlist( plist.begin(), plist.end() );
    vset.AddElementTypes( types.begin(), types.end() );
    const std::vector<int32_t> pmtrl( types.size(), UNSPECIFIED );
    vset.AddPmtrl( pmtrl.begin(), pmtrl.end() );
    return ids;
}

/// a region of the volume and surface elements of the given cells (well line elements are left out)
void addCellRegion( MeshResult& result, const std::string& name, const std::vector<CellIndex>& cells )
{
    std::set<size_t> elements;
    for ( const CellIndex& c : cells )
      for ( size_t e : result.cells.ElementsOf( c ) )
        if ( result.vset.ElementType( e ) != ISOPARAMETRIC_LINEAR_BAR ) elements.insert( e );
    if ( elements.empty() ) return;
    std::set<std::string> types;
    for ( size_t e : elements ) types.insert( parseFiniteElementType( result.vset.ElementType( e ) ) );
    result.topology.AddDomain( name.c_str(), types, std::vector<size_t>( elements.begin(), elements.end() ) );
    result.regions.insert( name );
}

/// the database parameters written to the VSet and the cell values for them
template<class Var>
void writeProperty( MeshResult& result, const ImportSettings::PropertyMapping& m, const std::vector<Var>& cell_values,
                    const GridDimensions& d )
{
    Var zero;
    zero = 0.;
    std::vector<Var> element_values( result.vset.Elements(), zero );
    for ( size_t e{ 0 }; e < element_values.size(); ++e )
      if ( const auto c = result.cells.CellOf( e ) ) element_values[e] = cell_values[d.Linear( *c )];
    std::vector<Var> values;
    if ( m.place == NODE ) extrapolateElementToNodeProperty<3U, Var>( result.vset, element_values, values );
    else if ( m.place == ELEMENT ) values = std::move( element_values );
    else throw csmp::Exception( ERROR, "eclipse::PropertyMapper", m.csmp_name, "only ELEMENT and NODE placement are supported" );
    PropertyData data( m.place, Var::VariableType, 3U, 0U );
    data.Reserve( values.size() );
    for ( const auto& v : values ) pushBack( data, v );
    result.vset.AddData( m.csmp_name.c_str(), data );
}

/// Model whose protected construction from a variables file and Initialize(ModelTopology, VSet) the importer uses
class ImportedModel : public Model<3U> {
  public:
    explicit ImportedModel( const std::string& variables_file ) : Model<3U>( variables_file.c_str() ) {}
    void Build( ModelTopology& topology, VSet<3U>& vset ) { Initialize( topology, vset ); }
};

} // anonymous namespace


// =====================================================================================================================
// 1. Plain data
// =====================================================================================================================

void CornerPointData::Validate() const
{
    const char* where = "eclipse::CornerPointData::Validate";
    if ( dims.nx == 0 || dims.ny == 0 || dims.nz == 0 )
      throw csmp::Exception( ERROR, where, "SPECGRID", "missing or zero grid dimensions (SPECGRID or DIMENS)" );
    auto check = [&]( const char* keyword, size_t have, size_t want ) {
        if ( have != want )
          throw csmp::Exception( ERROR, where, keyword, "has " + std::to_string( have ) + " values instead of " + std::to_string( want )
                                 + " for a " + std::to_string( dims.nx ) + " x " + std::to_string( dims.ny ) + " x "
                                 + std::to_string( dims.nz ) + " grid" );
      };
    check( "COORD", coord.size(), 6 * dims.Pillars() );
    check( "ZCORN", zcorn.size(), 8 * dims.Cells() );
    if ( !actnum.empty() ) check( "ACTNUM", actnum.size(), dims.Cells() );
}

size_t CornerPointData::ActiveCells() const
{
    if ( actnum.empty() ) return dims.Cells();
    return size_t( std::count_if( actnum.begin(), actnum.end(), []( int a ) { return a != 0; } ) );
}


// =====================================================================================================================
// 2. Reading
// =====================================================================================================================

void GrdeclTokenizer::Split( const std::string& line )
{
    const size_t n = line.size();
    size_t i{ 0 };
    while ( i < n ) {
         const char c = line[i];
         if ( std::isspace( static_cast<unsigned char>( c ) ) ) { ++i; continue; }
         if ( c == '-' && i + 1 < n && line[i + 1] == '-' ) return;                       // comment to the end of the line
         if ( c == '%' && pending_.empty() ) return;   // '%' comment line, written by some exporters (e.g. NPD5.grdecl)
         if ( c == '/' ) { pending_.push_back( { Token::Kind::Terminator, "/", line_ } ); return; }   // rest of the line is a comment
         if ( c == '\'' || c == '"' ) {
              const size_t close = line.find( c, i + 1 );
              const size_t end = close == std::string::npos ? n : close;
              pending_.push_back( { Token::Kind::String, line.substr( i + 1, end - i - 1 ), line_ } );
              i = end + 1;
              continue;
           }
         size_t j{ i };
         while ( j < n && !std::isspace( static_cast<unsigned char>( line[j] ) ) && line[j] != '/' && line[j] != '\'' && line[j] != '"' ) ++j;
         std::string word = line.substr( i, j - i );
         const char f = word[0];
         const bool numeric = std::isdigit( static_cast<unsigned char>( f ) )
                              || ( ( f == '+' || f == '-' || f == '.' ) && word.size() > 1
                                   && ( std::isdigit( static_cast<unsigned char>( word[1] ) ) || word[1] == '.' ) );
         pending_.push_back( { numeric ? Token::Kind::Value : Token::Kind::Keyword, std::move( word ), line_ } );
         i = j;
      }
}

Token GrdeclTokenizer::Next()
{
    while ( pending_.empty() ) {
         std::string line;
         if ( !std::getline( in_, line ) ) return { Token::Kind::End, "", line_ };
         ++line_;
         if ( !line.empty() && line.back() == '\r' ) line.pop_back();
         Split( line );
      }
    Token t = std::move( pending_.front() );
    pending_.pop_front();
    return t;
}


Deck GrdeclParser::Parse( const std::filesystem::path& grdecl_file ) const
{
    std::filesystem::path file( grdecl_file );
    if ( !std::filesystem::exists( file ) && file.extension().empty() )
      for ( const char* ext : { ".grdecl", ".GRDECL" } )
        if ( std::filesystem::exists( std::filesystem::path( grdecl_file ).concat( ext ) ) ) {
             file = std::filesystem::path( grdecl_file ).concat( ext );
             break;
          }
    std::ifstream in( file );
    if ( !in ) throw csmp::Exception( ERROR, where_parser, "cannot open '" + file.string() + "'" );
    Deck deck;
    ParseStream( in, file.string(), file.parent_path(), deck );
    return deck;
}

Deck GrdeclParser::ParseString( const std::string& text, const std::filesystem::path& base_dir ) const
{
    std::istringstream in( text );
    Deck deck;
    ParseStream( in, "<string>", base_dir, deck );
    return deck;
}

void GrdeclParser::ParseStream( std::istream& in, const std::string& source, const std::filesystem::path& base_dir, Deck& deck ) const
{
    GrdeclTokenizer tok( in, source );
    for ( ;; ) {
         const Token t = tok.Next();
         if ( t.kind == Token::Kind::End ) return;
         if ( t.kind == Token::Kind::Terminator ) continue;   // end of a list that was skipped record by record
         if ( t.kind != Token::Kind::Keyword ) {              // further records of an unknown list keyword
              (void)readRecord( tok, "(data of a skipped keyword)" );
              continue;
           }
         const std::string kw = upper( t.text );
         const std::string where = location( tok, t );

         if ( kw == "END" ) return;
         if ( non_standard_connections.count( kw ) )
           throw csmp::Exception( ERROR, where_parser, kw, "non-standard connections cannot be represented in a CSMP mesh, whose "
                                  "elements connect only through shared nodes (" + where + ")" );
         if ( keywords_without_data.count( kw ) ) { deck.skipped_keywords.push_back( kw ); continue; }

         if ( kw == "SPECGRID" || kw == "DIMENS" ) {
              const auto items = expandRecord( readRecord( tok, kw ), tok, kw );
              if ( items.size() < 3 || !items[0] || !items[1] || !items[2] )
                throw csmp::Exception( ERROR, where_parser, kw, "needs NX NY NZ (" + where + ")" );
              deck.grid.dims = { uint32_t( toCount( *items[0], kw, where ) ), uint32_t( toCount( *items[1], kw, where ) ),
                                 uint32_t( toCount( *items[2], kw, where ) ) };
           }
         else if ( kw == "COORD" ) deck.grid.coord = readArray( tok, kw );
         else if ( kw == "ZCORN" ) deck.grid.zcorn = readArray( tok, kw );
         else if ( kw == "ACTNUM" ) {
              deck.grid.actnum.clear();
              for ( double v : readArray( tok, kw ) ) deck.grid.actnum.push_back( int( std::lround( v ) ) );
           }
         else if ( kw == "MAPAXES" ) {
              const std::vector<double> v = readArray( tok, kw );
              if ( v.size() != 6 ) throw csmp::Exception( ERROR, where_parser, kw, "needs 6 values (" + where + ")" );
              deck.grid.mapaxes = std::array<double,6>{ v[0], v[1], v[2], v[3], v[4], v[5] };
           }
         else if ( real_arrays.count( kw ) ) deck.cell_properties[kw] = readArray( tok, kw );
         else if ( integer_arrays.count( kw ) ) {
              std::vector<double> v = readArray( tok, kw );
              std::vector<int>& ints = deck.region_arrays[kw];
              ints.clear();
              for ( double x : v ) ints.push_back( int( std::lround( x ) ) );
              deck.cell_properties[kw] = std::move( v );
           }
         else if ( kw == "FAULTS" ) {
              bool unterminated{ false };
              for ( ;; ) {   // as readList(), but the '/' after records that ran together also ends the list
                   const std::vector<Token> record = readRecord( tok, kw );
                   if ( record.empty() ) break;
                   const std::string w = location( tok, record.front() );
                   const auto all = expandRecord( record, tok, kw );
                   // records without their '/' (some exporters, e.g. NPD5.grdecl) run together: records of 8 items
                   const size_t length = all.size() > 8 && all.size() % 8 == 0 ? 8 : all.size();
                   if ( length < all.size() ) unterminated = true;
                   for ( size_t first{ 0 }; first < all.size(); first += length ) {
                        const std::vector<std::optional<std::string>> items( all.begin() + first, all.begin() + first + length );
                        if ( items.size() < 8 || !items[0] || !items[7] )
                          throw csmp::Exception( ERROR, where_parser, kw, "needs name I1 I2 J1 J2 K1 K2 face (" + w + ")" );
                        const GridDimensions& d = deck.grid.dims;
                        const uint32_t i1 = index0( items[1], d.nx, kw, w ), i2 = index0( items[2], d.nx, kw, w );
                        const uint32_t j1 = index0( items[3], d.ny, kw, w ), j2 = index0( items[4], d.ny, kw, w );
                        const uint32_t k1 = index0( items[5], d.nz, kw, w ), k2 = index0( items[6], d.nz, kw, w );
                        const CellFace face = parseFace( *items[7], w );
                        for ( uint32_t k = k1; k <= k2; ++k )
                          for ( uint32_t j = j1; j <= j2; ++j )
                            for ( uint32_t i = i1; i <= i2; ++i ) deck.faults.push_back( { *items[0], { i, j, k }, face } );
                     }
                   if ( unterminated ) break;
                }
              if ( unterminated )
                ErrorHandler::Instance().Note( WARNING, where_parser, kw, "records without their terminating '/' were split into "
                                               "records of 8 items (" + where + ")" );
           }
         else if ( kw == "MULTFLT" ) {
              readList( tok, kw, [&]( const std::vector<Token>& record ) {
                  const std::string w = location( tok, record.front() );
                  const auto items = expandRecord( record, tok, kw );
                  if ( items.size() < 2 || !items[0] || !items[1] ) throw csmp::Exception( ERROR, where_parser, kw, "needs name and multiplier (" + w + ")" );
                  deck.fault_multipliers[*items[0]] = toDouble( *items[1], kw, w );
                } );
           }
         else if ( kw == "WELSPECS" ) {
              readList( tok, kw, [&]( const std::vector<Token>& record ) {
                  const std::string w = location( tok, record.front() );
                  const auto items = expandRecord( record, tok, kw );
                  if ( items.size() < 4 || !items[0] ) throw csmp::Exception( ERROR, where_parser, kw, "needs name group I J (" + w + ")" );
                  WellHead head;
                  head.name  = *items[0];
                  head.group = items[1].value_or( "" );
                  head.i = index0( items[2], deck.grid.dims.nx, kw, w );
                  head.j = index0( items[3], deck.grid.dims.ny, kw, w );
                  if ( items.size() > 4 && items[4] ) head.reference_depth = toDouble( *items[4], kw, w );
                  if ( items.size() > 5 && items[5] ) head.phase = upper( *items[5] );
                  deck.wells.push_back( head );
                } );
           }
         else if ( kw == "COMPDAT" ) {
              readList( tok, kw, [&]( const std::vector<Token>& record ) {
                  const std::string w = location( tok, record.front() );
                  const auto items = expandRecord( record, tok, kw );
                  if ( items.size() < 5 || !items[0] ) throw csmp::Exception( ERROR, where_parser, kw, "needs name I J K1 K2 (" + w + ")" );
                  const auto head = std::find_if( deck.wells.begin(), deck.wells.end(), [&]( const WellHead& h ) { return h.name == *items[0]; } );
                  auto column = [&]( size_t n, uint32_t head_index, uint32_t dim ) {
                      if ( !items[n] || toCount( *items[n], kw, w ) == 0 ) {   // defaulted: column of the well head
                           if ( head == deck.wells.end() )
                             throw csmp::Exception( ERROR, where_parser, kw, "well '" + *items[0] + "' has no WELSPECS for its defaulted I, J (" + w + ")" );
                           return head_index;
                        }
                      return index0( items[n], dim, kw, w );
                    };
                  const uint32_t i = column( 1, head == deck.wells.end() ? 0 : head->i, deck.grid.dims.nx );
                  const uint32_t j = column( 2, head == deck.wells.end() ? 0 : head->j, deck.grid.dims.ny );
                  const uint32_t k1 = index0( items[3], deck.grid.dims.nz, kw, w ), k2 = index0( items[4], deck.grid.dims.nz, kw, w );
                  const bool open = !( items.size() > 5 && items[5] && upper( *items[5] ) == "SHUT" );
                  for ( uint32_t k = k1; k <= k2; ++k ) deck.completions.push_back( { *items[0], { i, j, k }, open } );
                } );
           }
         else if ( kw == "INCLUDE" ) {
              const auto record = readRecord( tok, kw );
              if ( record.empty() ) throw csmp::Exception( ERROR, where_parser, kw, "needs a file name (" + where + ")" );
              std::filesystem::path file( record.front().text );
              if ( file.is_relative() ) file = base_dir / file;
              std::ifstream include( file );
              if ( !include ) throw csmp::Exception( ERROR, where_parser, kw, "cannot open '" + file.string() + "' (" + where + ")" );
              deck.included_files.push_back( file );
              ParseStream( include, file.string(), file.parent_path(), deck );
           }
         else {
              deck.skipped_keywords.push_back( kw );
              static const std::set<std::string> edits{ "EQUALS", "COPY", "ADD", "MULTIPLY", "MINVALUE", "MAXVALUE", "OPERATE" };
              if ( edits.count( kw ) )
                ErrorHandler::Instance().Note( WARNING, where_parser, kw, "changes cell properties but is not applied (" + where + ")" );
              if ( list_keywords_to_skip.count( kw ) ) readList( tok, kw, []( const std::vector<Token>& ) {} );
              else (void)readRecord( tok, kw );
           }
      }
}


// =====================================================================================================================
// 3. Geometry and elements
// =====================================================================================================================

bool CornerPointGeometry::IsActive( const CellIndex& c ) const
{
    return grid_.actnum.empty() || grid_.actnum.at( grid_.dims.Linear( c ) ) != 0;
}

std::array<Point<3U>,8> CornerPointGeometry::CellCorners( const CellIndex& c ) const
{
    const GridDimensions& d = grid_.dims;
    if ( c.i >= d.nx || c.j >= d.ny || c.k >= d.nz )
      throw csmp::Exception( ERROR, "eclipse::CornerPointGeometry::CellCorners", "cell " + cellName( c ) + " outside the grid" );
    std::array<Point<3U>,8> corners;
    for ( uint32_t n{ 0 }; n < 8; ++n ) {
         const uint32_t a{ n & 1U }, b{ ( n >> 1 ) & 1U }, z{ ( n >> 2 ) & 1U };   // east, south, bottom
         const double depth = grid_.zcorn.at( ( 2 * c.i + a ) + 2 * size_t( d.nx ) * ( ( 2 * c.j + b ) + 2 * size_t( d.ny ) * ( 2 * c.k + z ) ) );
         const double* p = &grid_.coord.at( 6 * ( ( c.i + a ) + size_t( d.nx + 1 ) * ( c.j + b ) ) );
         const double t = p[5] != p[2] ? ( depth - p[2] ) / ( p[5] - p[2] ) : 0.;   // as Pillar::GetPoint
         const double x = p[0] * ( 1. - t ) + p[3] * t, y = p[1] * ( 1. - t ) + p[4] * t;
         corners[n] = Point<3U>( x, -depth, y );
      }
    return corners;
}

double CornerPointGeometry::CellVolume( const CellIndex& c ) const
{
    auto x = CellCorners( c );
    for ( uint32_t n{ 8 }; n-- > 0; )   // relative to corner 0: depths of ~1000 m would cost digits
      for ( uint32_t s{ 0 }; s < 3; ++s ) x[n][s] -= x[0][s];
    const double g = 1. / std::sqrt( 3. );
    double volume{ 0. };
    for ( double u : { -g, g } )
      for ( double v : { -g, g } )
        for ( double w : { -g, g } ) {
             double J[3][3] = {};
             for ( uint32_t n{ 0 }; n < 8; ++n ) {
                  const double su = ( n & 1U ) ? 1. : -1., sv = ( n & 2U ) ? 1. : -1., sw = ( n & 4U ) ? 1. : -1.;
                  const double dN[3] = { su * ( 1 + sv * v ) * ( 1 + sw * w ) / 8., sv * ( 1 + su * u ) * ( 1 + sw * w ) / 8.,
                                         sw * ( 1 + su * u ) * ( 1 + sv * v ) / 8. };
                  for ( uint32_t r{ 0 }; r < 3; ++r )
                    for ( uint32_t s{ 0 }; s < 3; ++s ) J[r][s] += dN[r] * x[n][s];
               }
             volume += J[0][0] * ( J[1][1] * J[2][2] - J[1][2] * J[2][1] ) - J[0][1] * ( J[1][0] * J[2][2] - J[1][2] * J[2][0] )
                       + J[0][2] * ( J[1][0] * J[2][1] - J[1][1] * J[2][0] );   // weights 1
          }
    return std::abs( volume );
}


void CellMap::Add( size_t element, const CellIndex& cell )
{
    if ( cell_of_.count( element ) )
      throw csmp::Exception( ERROR, "eclipse::CellMap::Add", "element " + std::to_string( element ) + " is already mapped" );
    cell_of_.emplace( element, cell );
    elements_of_.emplace( cell, element );
}

std::optional<CellIndex> CellMap::CellOf( size_t element ) const
{
    const auto it = cell_of_.find( element );
    if ( it == cell_of_.end() ) return std::nullopt;
    return it->second;
}

std::vector<size_t> CellMap::ElementsOf( const CellIndex& cell ) const
{
    std::vector<size_t> elements;
    const auto range = elements_of_.equal_range( cell );
    for ( auto it = range.first; it != range.second; ++it ) elements.push_back( it->second );
    std::sort( elements.begin(), elements.end() );
    return elements;
}

void CellMap::SetGrid( const GridDimensions& dims, std::vector<uint8_t> activity )
{
    if ( activity.size() != dims.Cells() )
      throw csmp::Exception( ERROR, "eclipse::CellMap::SetGrid", std::to_string( activity.size() ) + " activity values for "
                             + std::to_string( dims.Cells() ) + " cells" );
    dims_     = dims;
    activity_ = std::move( activity );
}

bool CellMap::IsActive( const CellIndex& cell ) const
{
    if ( cell.i >= dims_.nx || cell.j >= dims_.ny || cell.k >= dims_.nz ) return false;
    return activity_[dims_.Linear( cell )] != 0;
}

CellMap CellMap::FromModel( Model<3U>& model )
{
    const char* where = "eclipse::CellMap::FromModel";
    if ( !model.Database().IsDefined( variable_name ) )
      throw csmp::Exception( ERROR, where, variable_name, "is not defined in the model (import with ImportSettings::cpg_indices)" );
    const Index key( model.Database().StorageKey( variable_name ) );
    if ( key.type != ARRAY || key.place != ELEMENT || key.dataDepth != 4 )
      throw csmp::Exception( ERROR, where, variable_name, "must be an element ARRAY of 4" );

    // element → (I, J, K, global cell number), all 1-based; 0 for elements without a cell
    CellMap map;
    std::vector<std::pair<CellIndex, size_t>> cells;   // cell and 0-based global number, one entry per element with a cell
    for ( auto it = model.Mesh().ElementsBegin(); it != model.Mesh().ElementsEnd(); ++it ) {
         const std::vector<double> v = it->ReadArray( key );
         if ( v.size() != 4 ) throw csmp::Exception( ERROR, where, variable_name, "has not 4 entries" );
         if ( v[0] == 0. && v[1] == 0. && v[2] == 0. && v[3] == 0. ) continue;
         for ( double x : v )
           if ( x < 1. || x != std::floor( x ) )
             throw csmp::Exception( ERROR, where, variable_name, "element " + std::to_string( it->Idx() ) + ": not a positive integer index" );
         const CellIndex c{ uint32_t( v[0] - 1. ), uint32_t( v[1] - 1. ), uint32_t( v[2] - 1. ) };
         map.Add( it->Idx(), c );
         cells.emplace_back( c, size_t( v[3] - 1. ) );
      }
    if ( cells.empty() ) throw csmp::Exception( ERROR, where, variable_name, "no element has a cell" );

    // dimensions: global number g = i + nx ( j + ny k )
    GridDimensions d;
    for ( const auto& [c, g] : cells ) { d.nx = std::max( d.nx, c.i + 1 ); d.ny = std::max( d.ny, c.j + 1 ); d.nz = std::max( d.nz, c.k + 1 ); }
    // differences of two cells: g1 − g2 = (i1 − i2) + nx (j1 − j2) + nx ny (k1 − k2)
    auto diff = []( size_t a, size_t b ) { return int64_t( a ) - int64_t( b ); };
    std::map<uint32_t, std::pair<CellIndex, size_t>> first_in_layer;
    for ( const auto& [c, g] : cells ) {
         const auto [it, added] = first_in_layer.emplace( c.k, std::make_pair( c, g ) );
         const auto& [c0, g0] = it->second;
         if ( !added && c.j != c0.j ) {   // same layer, other row
              d.nx = uint32_t( ( diff( g, g0 ) - diff( c.i, c0.i ) ) / diff( c.j, c0.j ) );
              break;
           }
      }
    {
      const auto& [c0, g0] = cells.front();
      for ( const auto& [c, g] : cells )
        if ( c.k != c0.k ) {   // other layer
             d.ny = uint32_t( ( diff( g, g0 ) - diff( c.i, c0.i ) - int64_t( d.nx ) * diff( c.j, c0.j ) )
                              / ( int64_t( d.nx ) * diff( c.k, c0.k ) ) );
             break;
          }
    }
    std::vector<uint8_t> activity( d.Cells(), 0 );
    for ( const auto& [c, g] : cells ) {
         if ( c.i >= d.nx || c.j >= d.ny || d.Linear( c ) != g )
           throw csmp::Exception( ERROR, where, variable_name, "indices (" + std::to_string( c.i + 1 ) + "," + std::to_string( c.j + 1 ) + ","
                                  + std::to_string( c.k + 1 ) + ") contradict the global cell number " + std::to_string( g + 1 ) );
         activity[g] = 1;
      }
    map.SetGrid( d, std::move( activity ) );
    return map;
}


ImportSettings ImportSettings::Defaults()
{
    ImportSettings s;
    s.properties = { { "PORO",    "porosity",            SCALAR, ELEMENT, "",   1.     },
                     { "PERM",    "tensor permeability", TENSOR, ELEMENT, "mD", 1.e-15 },
                     { "ROCKNUM", "rock type",           SCALAR, ELEMENT, "",   1.     } };
    return s;
}


void WellCompletionBuilder::Build( const Deck& deck, const CornerPointGeometry&, MeshResult& result ) const
{
    for ( const WellCompletion& c : deck.completions )
      if ( std::none_of( deck.wells.begin(), deck.wells.end(), [&]( const WellHead& h ) { return h.name == c.well; } ) )
        throw csmp::Exception( ERROR, "eclipse::WellCompletionBuilder", c.well, "has COMPDAT but no WELSPECS" );
    // line elements in WELSPECS order, then COMPDAT order: element numbers as in the old path
    std::vector<std::pair<std::vector<size_t>, CSMP_FEM_TYPE>> lines;
    std::vector<std::pair<std::string, std::vector<CellIndex>>> cells_of_well;
    for ( const WellHead& head : deck.wells ) {
         std::vector<CellIndex> cells;
         for ( const WellCompletion& c : deck.completions ) {
              if ( c.well != head.name || !c.open ) continue;
              const auto it = result.corner_nodes.find( c.cell );
              if ( it == result.corner_nodes.end() ) {
                   ErrorHandler::Instance().Note( WARNING, "eclipse::WellCompletionBuilder", head.name,
                                                  "completion in cell " + cellName( c.cell ) + ", which has no elements, is ignored" );
                   continue;
                }
              lines.push_back( { { it->second[0], it->second[4] }, ISOPARAMETRIC_LINEAR_BAR } );   // NW pillar edge
              cells.push_back( c.cell );
           }
         if ( !cells.empty() ) cells_of_well.emplace_back( head.name, std::move( cells ) );
      }
    if ( lines.empty() ) return;
    const std::vector<size_t> ids = appendElements( result, lines );
    size_t n{ 0 };
    for ( const auto& [name, cells] : cells_of_well ) {
         std::vector<size_t> elements;
         for ( const CellIndex& c : cells ) {
              result.cells.Add( ids[n], c );
              elements.push_back( ids[n++] );
           }
         result.topology.AddDomain( name.c_str(), { parseFiniteElementType( ISOPARAMETRIC_LINEAR_BAR ) }, elements );
         result.wells.insert( name );
      }
}


void FaultSurfaceBuilder::Build( const Deck& deck, const CornerPointGeometry& geometry, MeshResult& result ) const
{
    if ( deck.faults.empty() ) return;
    const GridDimensions& d = geometry.Dimensions();
    // corners (Eclipse order) of the faces X-, X+, Y-, Y+, Z-, Z+, cyclic
    static const uint32_t face_corners[6][4] = { { 0, 2, 6, 4 }, { 1, 3, 7, 5 }, { 0, 1, 5, 4 }, { 2, 3, 7, 6 }, { 0, 1, 3, 2 }, { 4, 5, 7, 6 } };
    static const CellFace opposite[6] = { CellFace::Xplus, CellFace::Xminus, CellFace::Yplus, CellFace::Yminus, CellFace::Zplus, CellFace::Zminus };
    static const int step[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };

    // nodes of the face corners of a cell that has volume elements (corner_nodes), each once; a face needs 3
    auto cornerNodes = [&]( const CellIndex& c, CellFace face, std::vector<size_t>& nodes ) {
        const auto it = result.corner_nodes.find( c );
        if ( it == result.corner_nodes.end() ) return false;
        const std::vector<size_t> elements = result.cells.ElementsOf( c );
        if ( std::none_of( elements.begin(), elements.end(),
                           [&]( size_t e ) { return result.vset.ElementType( e ) != ISOPARAMETRIC_LINEAR_BAR; } ) ) return false;
        nodes.clear();
        for ( uint32_t corner : face_corners[static_cast<int>( face )] ) {
             const size_t node = it->second[corner];
             if ( std::find( nodes.begin(), nodes.end(), node ) == nodes.end() ) nodes.push_back( node );
          }
        return nodes.size() >= 3;
      };

    std::map<std::vector<size_t>, size_t> made;              // sorted nodes → index in faces
    std::vector<std::pair<std::vector<size_t>, CSMP_FEM_TYPE>> faces;
    std::map<std::string, std::vector<size_t>> by_fault;     // indices in faces
    size_t missing{ 0 };
    for ( const FaultFace& f : deck.faults ) {
         std::vector<size_t> nodes;
         bool found = cornerNodes( f.cell, f.face, nodes );
         if ( !found ) {
              const int* s = step[static_cast<int>( f.face )];
              const long i = long( f.cell.i ) + s[0], j = long( f.cell.j ) + s[1], k = long( f.cell.k ) + s[2];
              if ( i >= 0 && j >= 0 && k >= 0 && i < long( d.nx ) && j < long( d.ny ) && k < long( d.nz ) )
                found = cornerNodes( { uint32_t( i ), uint32_t( j ), uint32_t( k ) }, opposite[static_cast<int>( f.face )], nodes );
           }
         if ( !found ) { ++missing; continue; }
         std::vector<size_t> key( nodes );
         std::sort( key.begin(), key.end() );
         auto it = made.find( key );
         if ( it == made.end() )
         {
              it = made.emplace( key, faces.size() ).first;
              faces.push_back( { nodes, nodes.size() == 4 ? ISOPARAMETRIC_LINEAR_QUADRILATERAL : ISOPARAMETRIC_LINEAR_TRIANGLE } );
           }
         auto& elements = by_fault[f.name];
         if ( std::find( elements.begin(), elements.end(), it->second ) == elements.end() ) elements.push_back( it->second );
      }
    if ( missing > 0 )
      ErrorHandler::Instance().Note( INFO, "eclipse::FaultSurfaceBuilder", std::to_string( missing ) + " fault faces between cells "
                                     "without elements (or collapsed) have no face element" );
    if ( faces.empty() ) return;
    const std::vector<size_t> ids = appendElements( result, faces );
    for ( auto& [name, elements] : by_fault ) {
         for ( size_t& e : elements ) e = ids[e];
         std::set<std::string> types;
         for ( size_t e : elements ) types.insert( parseFiniteElementType( result.vset.ElementType( e ) ) );
         result.topology.AddDomain( name.c_str(), types, elements );
         result.faults.insert( name );
      }
}


void PropertyMapper::Apply( const Deck& deck, const ImportSettings& settings, MeshResult& result ) const
{
    const char* where = "eclipse::PropertyMapper";
    const GridDimensions& d = deck.grid.dims;
    const bool include = settings.inactive_cells == ImportSettings::InactiveCells::Include;
    auto inactive = [&]( size_t n ) { return !deck.grid.actnum.empty() && deck.grid.actnum[n] == 0; };
    auto hasElements = [&]( size_t n ) { return !result.cells.ElementsOf( cellOfLinear( d, n ) ).empty(); };
    auto values = [&]( const std::string& keyword ) -> const std::vector<double>* {
        const auto it = deck.cell_properties.find( keyword );
        if ( it == deck.cell_properties.end() ) return nullptr;
        if ( it->second.size() != d.Cells() )
          throw csmp::Exception( ERROR, where, keyword, "has " + std::to_string( it->second.size() ) + " values instead of "
                                 + std::to_string( d.Cells() ) );
        return &it->second;
      };

    for ( const ImportSettings::PropertyMapping& m : settings.properties ) {
         if ( m.keyword == "PERM" ) {
              const std::vector<double>* k[3] = { values( "PERMX" ), values( "PERMY" ), values( "PERMZ" ) };
              if ( !k[0] ) continue;
              if ( !k[1] ) k[1] = k[0];
              if ( !k[2] ) k[2] = k[0];
              for ( size_t n{ 0 }; n < d.Cells(); ++n ) {
                   if ( include && inactive( n ) ) continue;
                   for ( uint32_t a{ 0 }; a < 3; ++a )
                     if ( ( *k[a] )[n] < 0. && hasElements( n ) )
                       throw csmp::Exception( ERROR, where, std::string( "PERM" ) + "XYZ"[a], "negative permeability "
                                              + std::to_string( ( *k[a] )[n] ) + " in cell " + cellName( cellOfLinear( d, n ) ) );
                }
              auto component = [&]( uint32_t a, size_t n ) {
                  return ( include && inactive( n ) ? settings.inactive_permeability_mD : ( *k[a] )[n] ) * m.to_SI;
                };
              if ( m.type == TENSOR ) {
                   std::vector<TensorVariable<3U>> cells( d.Cells() );
                   for ( size_t n{ 0 }; n < d.Cells(); ++n ) {
                        cells[n] = 0.;
                        for ( uint32_t a{ 0 }; a < 3; ++a ) cells[n]( a, a ) = component( a, n );
                     }
                   writeProperty( result, m, cells, d );
                }
              else {
                   std::vector<ScalarVariable> cells( d.Cells() );
                   for ( size_t n{ 0 }; n < d.Cells(); ++n ) cells[n] = component( 0, n );
                   writeProperty( result, m, cells, d );
                }
              continue;
           }
         const std::vector<double>* v = values( m.keyword );
         if ( !v ) continue;
         if ( m.type != SCALAR ) throw csmp::Exception( ERROR, where, m.keyword, "only PERM can be written as a tensor" );
         std::vector<ScalarVariable> cells( d.Cells() );
         for ( size_t n{ 0 }; n < d.Cells(); ++n )
           cells[n] = ( include && inactive( n ) && m.keyword == "PORO" ? settings.inactive_porosity : ( *v )[n] ) * m.to_SI;
         writeProperty( result, m, cells, d );
      }

    if ( settings.cpg_indices ) {   // I, J, K, global cell number (1-based); 0 for elements without a cell
         PropertyData data( ELEMENT, ARRAY, 3U, 4U );
         data.Reserve( result.vset.Elements() );
         for ( size_t e{ 0 }; e < result.vset.Elements(); ++e ) {
              const auto c = result.cells.CellOf( e );
              if ( c ) pushBack( data, ArrayVariable( { double( c->i + 1 ), double( c->j + 1 ), double( c->k + 1 ), double( d.Linear( *c ) + 1 ) }, ANY ) );
              else     pushBack( data, ArrayVariable( 4U, 0. ) );
           }
         result.vset.AddData( CellMap::variable_name, data );
      }
}


// =====================================================================================================================
// 4. Facade
// =====================================================================================================================

Deck EclipseImporter::Read( const std::filesystem::path& grdecl_file ) const
{
    Deck deck = GrdeclParser().Parse( grdecl_file );
    deck.grid.Validate();
    return deck;
}

MeshResult EclipseImporter::BuildMesh( const Deck& deck ) const
{
    MeshResult result;
    const CornerPointGeometry geometry( deck.grid );
    CornerPointCellConverter().Convert( geometry, settings_, result );
    if ( settings_.well_regions ) WellCompletionBuilder().Build( deck, geometry, result );
    if ( settings_.fault_surfaces ) FaultSurfaceBuilder().Build( deck, geometry, result );
    PropertyMapper().Apply( deck, settings_, result );

    const GridDimensions& d = deck.grid.dims;
    if ( settings_.inactive_cells == ImportSettings::InactiveCells::Include && !deck.grid.actnum.empty() ) {
         std::vector<CellIndex> cells;
         for ( size_t n{ 0 }; n < d.Cells(); ++n ) if ( deck.grid.actnum[n] == 0 ) cells.push_back( cellOfLinear( d, n ) );
         addCellRegion( result, "INACTIVE_CELLS", cells );
      }
    for ( const std::string& keyword : settings_.region_keywords ) {
         const auto it = deck.region_arrays.find( keyword );
         if ( it == deck.region_arrays.end() ) {
              ErrorHandler::Instance().Note( WARNING, "eclipse::EclipseImporter", keyword, "not in the deck; no regions created" );
              continue;
           }
         if ( it->second.size() != d.Cells() )
           throw csmp::Exception( ERROR, "eclipse::EclipseImporter", keyword, "has " + std::to_string( it->second.size() )
                                  + " values instead of " + std::to_string( d.Cells() ) );
         std::map<int, std::vector<CellIndex>> by_value;
         for ( size_t n{ 0 }; n < d.Cells(); ++n ) by_value[it->second[n]].push_back( cellOfLinear( d, n ) );
         for ( const auto& [value, cells] : by_value ) addCellRegion( result, keyword + "_" + std::to_string( value ), cells );
      }
    return result;
}

std::unique_ptr<Model<3U>> EclipseImporter::BuildModel( const std::filesystem::path& grdecl_file, const std::string& variables_file,
                                                        ImportReport* report ) const
{
    const Deck deck = Read( grdecl_file );
    MeshResult mesh = BuildMesh( deck );

    auto model = std::make_unique<ImportedModel>( variables_file );
    // a property missing from the database would make Model::Initialize() ask on the console
    for ( auto it = mesh.vset.PropertyValuesBegin(); it != mesh.vset.PropertyValuesEnd(); ++it )
      if ( !model->Database().IsDefined( it->first.c_str() ) )
        throw csmp::Exception( ERROR, "eclipse::EclipseImporter::BuildModel", it->first, "is written by the import but not defined in '"
                               + variables_file + "'" + ( it->first == CellMap::variable_name
                                 ? " (ImportSettings::cpg_indices; add the line: cpg indices  CPG  NA  4  0  1e9  element)" : "" ) );
    if ( settings_.cpg_indices ) {
         const Index key( model->Database().StorageKey( CellMap::variable_name ) );
         if ( key.type != ARRAY || key.place != ELEMENT || key.dataDepth != 4 )
           throw csmp::Exception( ERROR, "eclipse::EclipseImporter::BuildModel", CellMap::variable_name, "must be declared in '" + variables_file
                                  + "' as an element ARRAY of 4: cpg indices  CPG  NA  4  0  1e9  element" );
      }
    const std::string name = grdecl_file.stem().string();
    model->Name( name.c_str() );
    mesh.topology.ModelName( name.c_str() );
    model->Build( mesh.topology, mesh.vset );
    if ( settings_.create_boundaries ) model->EstablishBoxBoundariesFromNodeFlags( false );

    if ( report ) {
         report->cells                       = mesh.cells;
         report->wells                       = mesh.wells;
         report->faults                      = mesh.faults;
         report->regions                     = mesh.regions;
         report->removed_degenerate_elements = mesh.removed_elements;
         report->twisted_cells               = mesh.twisted_cells;
         report->split_twisted_cells         = mesh.split_twisted_cells;
         report->fault_throw_faces           = mesh.fault_throw_faces;
      }
    return model;
}

} // namespace csmp::eclipse
