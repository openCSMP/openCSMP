// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "VTU_Interface_Test.h"

#include "VTU_Interface.h"
#include "VTK_Interface.h"
#include "ANSYS_Model3D.h"
#include "ANSYS_Model2D.h"
#include "Region.h"
#include "Boundary.h"
#include "ErrorHandler.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

namespace csmp {

namespace {

// ---------------------------------------------------------------------------------------------
// helpers that read back the written VTU files (ASCII XML), so that the tests check the file
// contents and not only the return values of the output methods
// ---------------------------------------------------------------------------------------------

/// removes VTU output files (*.vtu, *.vtm) left over from earlier runs whose names start with the prefix
/// (else stale files could pass the checks); input files with the same prefix are kept
void removeOutputFiles( const string& prefix )
{
    vector<filesystem::path> stale;
    for ( const auto& f : filesystem::directory_iterator( filesystem::current_path() ) ) {
         const string name = f.path().filename().string();
         const string ext  = f.path().extension().string();
         if ( f.is_regular_file() && name.rfind( prefix, 0 ) == 0 && ( ext == ".vtu" || ext == ".vtm" ) )
           stale.push_back( f.path() );
      }
    for ( const auto& p : stale ) filesystem::remove( p );
}

/// removes the legacy .vtk files starting with prefix from the working directory
void removeLegacyFiles( const string& prefix )
{
    vector<filesystem::path> stale;
    for ( const auto& f : filesystem::directory_iterator( filesystem::current_path() ) )
      if ( f.is_regular_file() && f.path().filename().string().rfind( prefix, 0 ) == 0 && f.path().extension() == ".vtk" )
        stale.push_back( f.path() );
    for ( const auto& p : stale ) filesystem::remove( p );
}

/// legacy VTK file: number following a keyword at the start of a line (e.g. "POINTS 4 double" -> 4), 0 if missing
size_t legacyCount( const string& vtk, const string& keyword )
{
    const size_t pos = vtk.find( "\n" + keyword + " " );
    return pos == string::npos ? 0 : stoul( vtk.substr( pos + keyword.size() + 2 ) );
}

/// legacy VTK file: the numbers following the line that starts with header (e.g. "TENSORS name double")
vector<double> legacyValues( const string& vtk, const string& header )
{
    vector<double> values;
    const size_t pos = vtk.find( "\n" + header );
    if ( pos == string::npos ) return values;
    istringstream data( vtk.substr( vtk.find( '\n', pos + 1 ) + 1 ) );
    double v;
    while ( data >> v ) values.push_back( v );
    return values;
}

/// names of the files in the working directory that start with prefix, contain part and end with extension
vector<string> outputFiles( const string& prefix, const string& part, const string& extension )
{
    vector<string> files;
    for ( const auto& f : filesystem::directory_iterator( filesystem::current_path() ) ) {
         const string name = f.path().filename().string();
         if ( f.is_regular_file() && name.rfind( prefix, 0 ) == 0 && name.find( part ) != string::npos
              && name.size() >= extension.size() && name.compare( name.size() - extension.size(), extension.size(), extension ) == 0 )
           files.push_back( name );
      }
    return files;
}

string fileContents( const string& file_name )
{
    ifstream ifs( file_name );
    stringstream ss;
    ss << ifs.rdbuf();
    return ss.str();
}

/// number of DataArray nodes with the given Name attribute
size_t dataArrayCount( const string& xml, const string& name )
{
    const string tag = "Name=\"" + name + "\"";
    size_t count{ 0 }, pos{ 0 };
    while ( ( pos = xml.find( tag, pos ) ) != string::npos ) { ++count; pos += tag.size(); }
    return count;
}

/// NumberOfComponents attribute of the DataArray with the given name (0 if not found)
size_t dataArrayComponents( const string& xml, const string& name )
{
    const size_t start = xml.find( "Name=\"" + name + "\"" );
    if ( start == string::npos ) return 0;
    const size_t end_of_tag = xml.find( '>', start );
    const size_t attr = xml.find( "NumberOfComponents=\"", start );
    if ( attr == string::npos || attr > end_of_tag ) return 1;
    return stoul( xml.substr( attr + 20 ) );
}

/// values of the DataArray with the given name
vector<double> dataArrayValues( const string& xml, const string& name )
{
    vector<double> values;
    const size_t start = xml.find( "Name=\"" + name + "\"" );
    if ( start == string::npos ) return values;
    const size_t begin = xml.find( '>', start ) + 1;
    const size_t end   = xml.find( "</DataArray>", begin );
    istringstream iss( xml.substr( begin, end - begin ) );
    double v;
    while ( iss >> v ) values.push_back( v );
    return values;
}

/// NumberOfPoints attribute of the (first) Piece node
size_t numberOfPoints( const string& xml )
{
    const size_t pos = xml.find( "NumberOfPoints=\"" );
    return pos == string::npos ? 0 : stoul( xml.substr( pos + 16 ) );
}

bool sameValues( const vector<double>& written, const vector<double>& expected, double relative_tolerance )
{
    if ( written.size() != expected.size() ) return false;
    for ( size_t i = 0; i < written.size(); ++i )
      if ( fabs( written[i] - expected[i] ) > relative_tolerance * max( 1., fabs( expected[i] ) ) ) return false;
    return true;
}

/// values are written with 17 significant digits (numberToString: "%.16e"), which reproduces every double exactly
constexpr double written_precision{ 0. };

/// runs output() with verbose reporting and returns what was written to std::cout (where ErrorHandler reports warnings)
template<class F>
string reportedMessages( F output )
{
    ErrorHandler& csmp_error( ErrorHandler::Instance() );
    const CSMP_OUTPUT_LEVEL level = csmp_error.ReportingLevel();
    csmp_error.Verbose( true );
    std::ostringstream captured;
    std::streambuf* const cout_buffer = std::cout.rdbuf( captured.rdbuf() );
    try { output(); }
    catch ( ... ) { std::cout.rdbuf( cout_buffer ); csmp_error.ReportingLevel( level ); throw; }
    std::cout.rdbuf( cout_buffer );
    csmp_error.ReportingLevel( level );
    return captured.str();
}

} // anonymous namespace


VTU_Interface_Test::VTU_Interface_Test()
{
}

void VTU_Interface_Test::run()
{
  enum{DIM=3U};
  vector<double> vector1; vector1.push_back(4.0); vector1.push_back(0.0); vector1.push_back(0.0);
  vector<double> vector2; vector2.push_back(0.0); vector2.push_back(0.5); vector2.push_back(0.0);
  vector<double> vector3; vector3.push_back(0.0); vector3.push_back(0.); vector3.push_back(2.0);
  vector<vector<double> > vectors;


  vectors.push_back( vector1 ); vectors.push_back( vector2 ); vectors.push_back( vector3 );
  _test( VTU_Interface<DIM>::OutputVectorsToVTU( "3D_arrowsTest", "effective permeability", vectors ) );

  vector<double> xyzLengths( 3, 0. );
  xyzLengths.at( 0 ) = 1.0; xyzLengths.at( 1 ) = 5.0; xyzLengths.at( 2 ) = 10.0;
  _test( VTU_Interface<DIM>::OutputPrincipalVectorsToVTU( "3D_xzyTest", "effective permeability", xyzLengths ) );


  // non-symmetric tensor with values that need 17 significant digits: written row by row and without loss of precision
  const vector<vector<double> > tensor{ { 4.0, 0.1234567890123456, -1./3. },
                                        { 2./3., 0.5, 3.141592653589793e-17 },
                                        { 7., 8., 2.0 } };
  _test( VTU_Interface<DIM>::OutputTensorToVTU( "3D_tensorTest", "permeability tensor", tensor ) );
  {
    const string xml = fileContents( "3D_tensorTest.vtu" );
    _test( dataArrayComponents( xml, "permeability tensor" ) == 9 );
    vector<double> row_by_row;
    for ( const auto& row : tensor ) row_by_row.insert( row_by_row.end(), row.begin(), row.end() );
    _test( dataArrayValues( xml, "permeability tensor" ) == row_by_row );
  }

  removeOutputFiles( "VTU_" );   // stale output of earlier runs must not pass the checks below

  ANSYS_Model3D model( "Cube", "CSMP-variables.txt" );
  VTU_Interface<DIM> vtu( model );
  Region<DIM>& rref( model.Region( "Model" ) );
  rref.InputPropertyValue( "nodal variable", makeScalar( PLAIN, 0.5 ) );
  rref.InputPropertyValue( "element variable", makeScalar( PLAIN, 1.0E-12 ) );
  ArrayVariable av_node(5);
  ArrayVariable av_elmnt(22);
  FlaggedArrayVariable fav_node(5);
  FlaggedArrayVariable fav_elmnt(22);
  for(auto i =0;i<5;i++)
  {
      av_node(i) = i;
      fav_node(i) = 2.*i;
  }
  for(auto i =0;i<22;i++)
  {
      av_elmnt(i) = 3.*i;
      fav_elmnt(i) = 4.*i;
  }
  rref.InputPropertyValue( "nodal array variable", av_node );
  rref.InputPropertyValue( "element array variable", av_elmnt );
  rref.InputPropertyValue( "nodal flagged array variable", fav_node );
  rref.InputPropertyValue( "element flagged array variable", fav_elmnt );


  Region<DIM>& rref1( model.Region( "LAYER1" ) );
  Region<DIM>& rref2( model.Region( "LAYER2" ) );
  rref1.InputPropertyValue( "element variable", makeScalar( PLAIN, 1.0E-13 ) );
  const double many_digits{ 0.1234567890123456 };
  rref1.InputPropertyValue( "nodal variable", makeScalar( PLAIN, many_digits ) ); // to check loss of double precision

  // regions
  _test( vtu.OmitZeroInFileName() == true );
  vtu.OmitZeroInFileName( false );
  _test( vtu.OmitZeroInFileName() == false );
  _test( vtu.OutputDataToVTU( "VTU_RegionName_Test1", "nodal variable", "Model", static_cast<int>(0) ) );
  _test( vtu.OutputDataToVTU( "VTU_RegionReference_Test1", "nodal variable", rref, static_cast<int>(0) ) );
  _test( vtu.OutputDataToVTU( "VTU_RegionName_Test2", "nodal variable", "LAYER2", static_cast<int>(0) ) );
  _test( vtu.OutputDataToVTU( "VTU_RegionReference_Test2", "nodal variable", rref2, static_cast<int>(0) ) );
  {
    // with OmitZeroInFileName(false) the time step 0 is part of the file name
    const auto model_files = outputFiles( "VTU_RegionName_Test1", "_0", ".vtu" );
    const auto layer_files = outputFiles( "VTU_RegionName_Test2", "_0", ".vtu" );
    _test( model_files.size() == 1 );
    _test( layer_files.size() == 1 );
    if ( model_files.size() == 1 && layer_files.size() == 1 ) {
         const string xml_model = fileContents( model_files[0] );
         const string xml_layer = fileContents( layer_files[0] );
         _test( numberOfPoints( xml_model ) == model.Region( "Model" ).Nodes() );
         _test( numberOfPoints( xml_layer ) == rref2.Nodes() );
         _test( numberOfPoints( xml_layer ) < numberOfPoints( xml_model ) );
         const auto values = dataArrayValues( xml_model, "nodal variable" );
         _test( values.size() == model.Region( "Model" ).Nodes() );
         // the value with 16 significant digits is read back exactly
         bool found_many_digits{ false };
         for ( const double v : values )
           if ( v == many_digits ) found_many_digits = true;
         _test( found_many_digits );
      }
    // the region given by name or by reference produces the same file content
    const auto ref_files = outputFiles( "VTU_RegionReference_Test1", "_0", ".vtu" );
    _test( ref_files.size() == 1 && model_files.size() == 1
           && dataArrayValues( fileContents( ref_files[0] ), "nodal variable" )
              == dataArrayValues( fileContents( model_files[0] ), "nodal variable" ) );
  }

  // boundary
  Boundary<DIM>& bref( model.Boundary("FRONT") );
  _test( vtu.OutputDataToVTU( "VTU_BoundaryReference_Test1", "nodal variable", bref, static_cast<int>(0) ) );
  {
    const auto files = outputFiles( "VTU_BoundaryReference_Test1", "_0", ".vtu" );
    _test( files.size() == 1 );
    if ( files.size() == 1 ) _test( numberOfPoints( fileContents( files[0] ) ) == bref.Nodes() );
  }

  // vector variable
  const VectorVariable<3> unitVectorX( PLAIN, PLAIN, PLAIN, 1.0, 0., 0. );
  const VectorVariable<3> vectorA( PLAIN, PLAIN, PLAIN, -1.0, 1.0, 0. );
  list<string> outputPropsVector;
  outputPropsVector.push_back("nodal vector");
  outputPropsVector.push_back("element vector");
  outputPropsVector.push_back("element variable");
  outputPropsVector.push_back("nodal variable");
  list<string> outputPropsScalar;
  outputPropsScalar.push_back("nodal variable");
  outputPropsScalar.push_back("element variable");
  outputPropsScalar.push_back("nodal array variable");
  outputPropsScalar.push_back("element array variable");
  outputPropsScalar.push_back("nodal flagged array variable");
  outputPropsScalar.push_back("element flagged array variable");
  outputPropsScalar.push_back("nodal variable");// check that duplicated names doesn't affect vtu output
  list<string> outputPropsArrays;
  outputPropsArrays.push_back("nodal array variable");
  outputPropsArrays.push_back("element array variable");
  outputPropsArrays.push_back("nodal flagged array variable");
  outputPropsArrays.push_back("element flagged array variable");

  model.InputPropertyValue( "nodal vector", unitVectorX );
  model.InputPropertyValue( "element vector", vectorA );
  _test( vtu.OutputDataToVTU( "VTU_TestVector3D", outputPropsVector, "Model", static_cast<int>(0) ) );
  _test( vtu.OutputDataToVTU( "VTU_TestScalar3D", outputPropsScalar, "Model", static_cast<int>(0) ) );
  _test( vtu.OutputDataToVTU( "VTU_TestArray3D",  outputPropsArrays, "Model", static_cast<int>(0) ) );
  {
    const auto files = outputFiles( "VTU_TestVector3D", "_0", ".vtu" );
    _test( files.size() == 1 );
    if ( files.size() == 1 ) {
         const string xml = fileContents( files[0] );
         for ( const auto& name : outputPropsVector ) _test( dataArrayCount( xml, name ) == 1 );
         _test( dataArrayComponents( xml, "nodal vector" ) == 3 );
         const auto nv = dataArrayValues( xml, "nodal vector" );
         _test( nv.size() == 3 * model.Region( "Model" ).Nodes() );
         if ( nv.size() >= 3 ) _test( nv[0] == 1. && nv[1] == 0. && nv[2] == 0. );
         const auto ev = dataArrayValues( xml, "element vector" );
         _test( ev.size() == 3 * model.Region( "Model" ).Cells() );
      }
    const auto sfiles = outputFiles( "VTU_TestScalar3D", "_0", ".vtu" );
    _test( sfiles.size() == 1 );
    if ( sfiles.size() == 1 ) {
         const string xml = fileContents( sfiles[0] );
         _test( dataArrayCount( xml, "nodal variable" ) == 1 );   // written once although listed twice
         _test( dataArrayCount( xml, "element variable" ) == 1 );
         _test( dataArrayValues( xml, "element variable" ).size() == model.Region( "Model" ).Cells() );
      }
  }

  // planar model in 3D space (do not create boundaries, else model will fail)
  ANSYS_Model3D modelB( "BoxHalfs3D", "CSMP-variables.txt", true );
  VTU_Interface<DIM> vtuB( modelB );
  vtuB.OmitZeroInFileName( true );
  modelB.InputPropertyValue( "nodal vector", vectorA );
  modelB.InputPropertyValue( "element vector", vectorA );
  _test( vtuB.OutputDataToVTU( "VTU_TestElementVector2Din3D", outputPropsVector, "Model", static_cast<int>(0) ) );



  VectorVariable<2> vectorC( PLAIN, PLAIN, 1.0, 1.0 );
  ANSYS_Model2D modelC( "SplitBoundaries2D", "CSMP-variables.txt" );
  VTU_Interface<2> vtuC( modelC );
  vtuC.OmitZeroInFileName( true );
  modelC.InputPropertyValue( "nodal vector", vectorC );
  modelC.InputPropertyValue( "element vector", vectorC );
  modelC.InputPropertyValue( "element variable", makeScalar( PLAIN, 0.7 ) );
  modelC.InputPropertyValue( "nodal variable", makeScalar( PLAIN, 0.7 ) );
  _test( vtuC.OutputDataToVTU( "VTU_Test2D", outputPropsVector, "Model", static_cast<int>(0) ) );
  {
    // with OmitZeroInFileName(true) the time step 0 is not part of the file name
    const auto files = outputFiles( "VTU_Test2D", "", ".vtu" );
    _test( files.size() == 1 && files[0].find( "_0" ) == string::npos );
    if ( files.size() == 1 ) {
         const string xml = fileContents( files[0] );
         _test( dataArrayComponents( xml, "nodal vector" ) == 3 );   // 2D vectors are written with 3 components
         const auto nv = dataArrayValues( xml, "nodal vector" );
         _test( nv.size() == 3 * modelC.Region( "Model" ).Nodes() );
         if ( nv.size() >= 3 ) _test( nv[0] == 1. && nv[1] == 1. && nv[2] == 0. );
      }
  }


  // -------------------------------------------------------------------------------------------
  // variables stored at the integration points of the finite elements (e.g. stresses and
  // strains of mechanical computations): written to a separate point-cloud file '*_feips*.vtu'
  // (one point per integration point) that is combined with the other output in a '*.vtm' file
  // -------------------------------------------------------------------------------------------
  {
    ANSYS_Model3D modelIP( "Cube", "VTU_Interface_Test-variables.txt" );
    VTU_Interface<DIM> vtuIP( modelIP );
    vtuIP.OmitZeroInFileName( true );
    modelIP.InputPropertyValue( "nodal variable",   makeScalar( PLAIN, 0.25 ) );
    modelIP.InputPropertyValue( "element variable", makeScalar( PLAIN, 0.75 ) );

    // a distinct value at every integration point, stored in the order in which the elements and their integration
    // points are written (order of the cells of the region), so that the written values can be compared one by one
    const Index ips_key( modelIP.Database().StorageKey( "ipoint scalar" ) );
    const Index ipv_key( modelIP.Database().StorageKey( "ipoint vector" ) );
    const Index ipt_key( modelIP.Database().StorageKey( "ipoint tensor" ) );
    auto ip_value = []( size_t cell, uint32_t ip ) { return 1000. * static_cast<double>(cell) + ip + 0.125; };
    auto storeIntegrationPointValues = [&]( Region<DIM>& region, vector<double>& scalars, vector<double>& vectors,
                                            vector<double>& tensors ) {
        size_t cell{ 0 };
        for ( auto eit = region.CellsBegin(); eit != region.CellsEnd(); ++eit, ++cell )
          for ( uint32_t ip = 0; ip < (*eit)->IntegrationPoints(); ++ip ) {
               const double s = ip_value( (*eit)->Idx(), ip );
               (*eit)->Store( ip, ips_key, makeScalar( PLAIN, s ) );
               (*eit)->Store( ip, ipv_key, makeVector( PLAIN,PLAIN,PLAIN, s, 2.*s, 3.*s ) );
               // non-symmetric tensor T(i,j) = s + 3i + j + 1/7: VTK expects the components row by row (T00 T01 T02 T10 ...)
               TensorVariable<3U> t( PLAIN, 0. );
               for ( uint32_t i = 0; i < 3; ++i )
                 for ( uint32_t j = 0; j < 3; ++j ) t( i, j ) = s + 3. * i + j + 1. / 7.;
               (*eit)->Store( ip, ipt_key, t );
               scalars.push_back( s );
               vectors.insert( vectors.end(), { s, 2.*s, 3.*s } );
               for ( uint32_t i = 0; i < 3; ++i )
                 for ( uint32_t j = 0; j < 3; ++j ) tensors.push_back( s + 3. * i + j + 1. / 7. );
            }
    };
    vector<double> scalars, vectors, tensors;
    storeIntegrationPointValues( modelIP.Region( "Model" ), scalars, vectors, tensors );
    _test( scalars.size() == modelIP.Region( "Model" ).IntegrationPoints() );
    _test( scalars.size() > modelIP.Region( "Model" ).Cells() );   // several integration points per element

    const list<string> outputPropsIP{ "nodal variable", "element variable", "ipoint scalar", "ipoint vector", "ipoint tensor" };
    _test( vtuIP.OutputDataToVTU( "VTU_TestIntegrationPoints3D", outputPropsIP, "Model", static_cast<int>(0) ) );

    // a) node and element variables in the mesh file, not the integration-point variables
    const auto mesh_files = outputFiles( "VTU_TestIntegrationPoints3D", "", ".vtu" );
    vector<string> mesh_only;
    for ( const auto& f : mesh_files ) if ( f.find( "_feips" ) == string::npos ) mesh_only.push_back( f );
    _test( mesh_only.size() == 1 );
    if ( mesh_only.size() == 1 ) {
         const string xml = fileContents( mesh_only[0] );
         _test( dataArrayCount( xml, "nodal variable" ) == 1 );
         _test( dataArrayCount( xml, "element variable" ) == 1 );
         _test( dataArrayCount( xml, "ipoint scalar" ) == 0 );
      }
    // b) integration-point variables in the point-cloud file, one point per integration point, values in order
    const auto ip_files = outputFiles( "VTU_TestIntegrationPoints3D", "_feips", ".vtu" );
    _test( ip_files.size() == 1 );
    if ( ip_files.size() == 1 ) {
         const string xml = fileContents( ip_files[0] );
         _test( numberOfPoints( xml ) == scalars.size() );
         _test( dataArrayValues( xml, "Position" ).size() == 3 * scalars.size() );
         _test( dataArrayComponents( xml, "ipoint scalar" ) == 1 );
         _test( dataArrayComponents( xml, "ipoint vector" ) == 3 );
         _test( dataArrayComponents( xml, "ipoint tensor" ) == 9 );
         _test( sameValues( dataArrayValues( xml, "ipoint scalar" ), scalars, written_precision ) );
         _test( sameValues( dataArrayValues( xml, "ipoint vector" ), vectors, written_precision ) );
         _test( sameValues( dataArrayValues( xml, "ipoint tensor" ), tensors, written_precision ) );
         _test( dataArrayCount( xml, "nodal variable" ) == 0 );
      }
    // c) the multiblock file references the mesh file and the point-cloud file
    const auto vtm_files = outputFiles( "VTU_TestIntegrationPoints3D", "", ".vtm" );
    _test( vtm_files.size() == 1 );
    if ( vtm_files.size() == 1 && mesh_only.size() == 1 && ip_files.size() == 1 ) {
         const string xml = fileContents( vtm_files[0] );
         _test( xml.find( mesh_only[0] ) != string::npos );
         _test( xml.find( ip_files[0] ) != string::npos );
      }

    // d) a region that is a subset of the model: only the integration points of its elements, in its cell order
    vector<double> layer_scalars, layer_vectors, layer_tensors;
    storeIntegrationPointValues( modelIP.Region( "LAYER1" ), layer_scalars, layer_vectors, layer_tensors );
    _test( vtuIP.OutputDataToVTU( "VTU_TestIntegrationPointsLayer1", list<string>{ "ipoint scalar" }, "LAYER1", static_cast<int>(0) ) );
    const auto layer_files = outputFiles( "VTU_TestIntegrationPointsLayer1", "_feips", ".vtu" );
    _test( layer_files.size() == 1 );
    if ( layer_files.size() == 1 ) {
         const string xml = fileContents( layer_files[0] );
         _test( numberOfPoints( xml ) == modelIP.Region( "LAYER1" ).IntegrationPoints() );
         _test( numberOfPoints( xml ) < scalars.size() );
         _test( sameValues( dataArrayValues( xml, "ipoint scalar" ), layer_scalars, written_precision ) );
      }

    // e) variables at the integration points of the Face objects of a Boundary
    const Index fips_key( modelIP.Database().StorageKey( "face ipoint scalar" ) );
    Boundary<DIM>& front( modelIP.Boundary( "FRONT" ) );
    vector<double> face_scalars;
    for ( auto fit = front.CellsBegin(); fit != front.CellsEnd(); ++fit )
      for ( uint32_t ip = 0; ip < (*fit)->IntegrationPoints(); ++ip ) {
           const double s = ip_value( (*fit)->Idx(), ip );
           (*fit)->Store( ip, fips_key, makeScalar( PLAIN, s ) );
           face_scalars.push_back( s );
        }
    _test( !face_scalars.empty() );
    _test( vtuIP.OutputDataToVTU( "VTU_TestFaceIntegrationPoints", list<string>{ "face ipoint scalar" }, front, static_cast<int>(0) ) );
    const auto face_files = outputFiles( "VTU_TestFaceIntegrationPoints", "_feips", ".vtu" );
    _test( face_files.size() == 1 );
    if ( face_files.size() == 1 ) {
         const string xml = fileContents( face_files[0] );
         _test( numberOfPoints( xml ) == face_scalars.size() );
         _test( sameValues( dataArrayValues( xml, "face ipoint scalar" ), face_scalars, written_precision ) );
      }

    // variables that cannot be written are reported by a warning, never skipped silently
    removeOutputFiles( "VTU_TestNotWritten" );
    const string skipped = reportedMessages( [&]() {
        _test( vtuIP.OutputDataToVTU( "VTU_TestNotWritten", list<string>{ "face ipoint scalar" }, "Model", static_cast<int>(0) ) );
      } );
    _test( skipped.find( "WARNING: " ) != string::npos );
    _test( skipped.find( "'face ipoint scalar'" ) != string::npos );
    _test( skipped.find( "not written" ) != string::npos );
    _test( outputFiles( "VTU_TestNotWritten", "", ".vtu" ).empty() );
    const string no_region = reportedMessages( [&]() {
        _test( vtuIP.OutputDataToVTU( "VTU_TestNotWritten", list<string>{ "ipoint scalar" }, "NO_SUCH_REGION", static_cast<int>(0) ) );
      } );
    _test( no_region.find( "WARNING: " ) != string::npos );
    _test( no_region.find( "'NO_SUCH_REGION'" ) != string::npos );
    _test( outputFiles( "VTU_TestNotWritten", "", ".vtu" ).empty() );

    // legacy VTK output of a single element: integration-point and node tensors, one 3x3 tensor per point,
    // written row by row and without loss of precision
    {
      removeLegacyFiles( "VTK_Legacy3D_" );
      const Element<DIM>& e = **modelIP.Region( "Model" ).CellsBegin();
      const uint32_t nip = e.IntegrationPoints();
      outputIntegrationPointDataToVTK( e, ipt_key, "ipoint tensor", "VTK_Legacy3D_ipoints_" );
      vector<double> expected;
      for ( uint32_t ip = 0; ip < nip; ++ip )
        for ( uint32_t i = 0; i < 3; ++i )
          for ( uint32_t j = 0; j < 3; ++j ) expected.push_back( ip_value( e.Idx(), ip ) + 3. * i + j + 1. / 7. );
      const auto ip_files = outputFiles( "VTK_Legacy3D_ipoints_", "", ".vtk" );
      _test( ip_files.size() == 1 );
      if ( ip_files.size() == 1 ) {
           const string vtk = fileContents( ip_files[0] );
           _test( legacyCount( vtk, "POINTS" ) == nip );
           _test( legacyCount( vtk, "POINT_DATA" ) == nip );
           _test( legacyValues( vtk, "TENSORS ipoint_tensor double" ) == expected );
        }

      const Index nt_key( modelIP.Database().StorageKey( "nodal tensor" ) );
      expected.clear();
      for ( uint32_t n = 0; n < e.Nodes(); ++n ) {
           TensorVariable<3U> t( PLAIN, 0. );
           for ( uint32_t i = 0; i < 3; ++i )
             for ( uint32_t j = 0; j < 3; ++j ) { t( i, j ) = 10. * n + 3. * i + j + 1. / 3.; expected.push_back( t( i, j ) ); }
           e.N( n )->Store( nt_key, t );
        }
      outputNodeDataToVTK( e, nt_key, "VTK_Legacy3D_nodes_", "nodal tensor" );
      const auto node_files = outputFiles( "VTK_Legacy3D_nodes_", "", ".vtk" );
      _test( node_files.size() == 1 );
      if ( node_files.size() == 1 ) {
           const string vtk = fileContents( node_files[0] );
           _test( legacyCount( vtk, "POINT_DATA" ) == e.Nodes() );
           _test( legacyValues( vtk, "TENSORS nodal_tensor double" ) == expected );
        }
    }
  }

  // 2D model: integration-point output of triangles
  {
    ANSYS_Model2D model2D( "SplitBoundaries2D", "VTU_Interface_Test-variables.txt" );
    VTU_Interface<2> vtu2D( model2D );
    vtu2D.OmitZeroInFileName( true );
    const Index ips_key( model2D.Database().StorageKey( "ipoint scalar" ) );
    const Index ipv_key( model2D.Database().StorageKey( "ipoint vector" ) );
    const Index ipt_key( model2D.Database().StorageKey( "ipoint tensor" ) );
    vector<double> scalars, vectors, tensors;
    for ( auto eit = model2D.Region( "Model" ).CellsBegin(); eit != model2D.Region( "Model" ).CellsEnd(); ++eit )
      for ( uint32_t ip = 0; ip < (*eit)->IntegrationPoints(); ++ip ) {
           const double s = 1000. * static_cast<double>( (*eit)->Idx() ) + ip + 0.5;
           (*eit)->Store( ip, ips_key, makeScalar( PLAIN, s ) );
           (*eit)->Store( ip, ipv_key, makeVector( PLAIN,PLAIN, s, -s ) );
           // non-symmetric 2D tensor, written as 3x3 tensor row by row with zeros in the third row and column
           TensorVariable<2U> t( PLAIN, 0. );
           t( 0, 0 ) = s; t( 0, 1 ) = s + 1.; t( 1, 0 ) = s + 2.; t( 1, 1 ) = s + 3.;
           (*eit)->Store( ip, ipt_key, t );
           scalars.push_back( s );
           vectors.insert( vectors.end(), { s, -s, 0. } );   // 2D vectors are written with 3 components
           tensors.insert( tensors.end(), { s, s + 1., 0., s + 2., s + 3., 0., 0., 0., 0. } );
        }
    _test( vtu2D.OutputDataToVTU( "VTU_TestIntegrationPoints2D", list<string>{ "ipoint scalar", "ipoint vector", "ipoint tensor" }, "Model", static_cast<int>(0) ) );
    const auto files = outputFiles( "VTU_TestIntegrationPoints2D", "_feips", ".vtu" );
    _test( files.size() == 1 );
    if ( files.size() == 1 ) {
         const string xml = fileContents( files[0] );
         _test( numberOfPoints( xml ) == scalars.size() );
         _test( sameValues( dataArrayValues( xml, "ipoint scalar" ), scalars, written_precision ) );
         _test( sameValues( dataArrayValues( xml, "ipoint vector" ), vectors, written_precision ) );
         _test( dataArrayComponents( xml, "ipoint tensor" ) == 9 );
         _test( sameValues( dataArrayValues( xml, "ipoint tensor" ), tensors, written_precision ) );
      }

    // legacy VTK output of a single triangle: 2D tensors are written as 3x3 tensors (third row and column 0)
    removeLegacyFiles( "VTK_Legacy2D_" );
    const Element<2>& e = **model2D.Region( "Model" ).CellsBegin();
    const uint32_t nip = e.IntegrationPoints();
    outputIntegrationPointDataToVTK( e, ipt_key, "ipoint tensor", "VTK_Legacy2D_ipoints_" );
    // the tensors of the first element are the first nip tensors of the region
    const vector<double> expected_ip( tensors.begin(), tensors.begin() + 9 * nip );
    const auto ip_files = outputFiles( "VTK_Legacy2D_ipoints_", "", ".vtk" );
    _test( ip_files.size() == 1 );
    if ( ip_files.size() == 1 ) {
         const string vtk = fileContents( ip_files[0] );
         _test( legacyCount( vtk, "POINTS" ) == nip );
         _test( legacyCount( vtk, "POINT_DATA" ) == nip );
         _test( legacyValues( vtk, "TENSORS ipoint_tensor double" ) == expected_ip );
      }
    const Index nt_key( model2D.Database().StorageKey( "nodal tensor" ) );
    vector<double> expected_nodes;
    for ( uint32_t n = 0; n < e.Nodes(); ++n ) {
         TensorVariable<2U> t( PLAIN, 0. );
         t( 0, 0 ) = n + 0.1; t( 0, 1 ) = n + 0.2; t( 1, 0 ) = n + 0.3; t( 1, 1 ) = n + 0.4;
         e.N( n )->Store( nt_key, t );
         expected_nodes.insert( expected_nodes.end(), { n + 0.1, n + 0.2, 0., n + 0.3, n + 0.4, 0., 0., 0., 0. } );
      }
    outputNodeDataToVTK( e, nt_key, "VTK_Legacy2D_nodes_", "nodal tensor" );
    const auto node_files = outputFiles( "VTK_Legacy2D_nodes_", "", ".vtk" );
    _test( node_files.size() == 1 );
    if ( node_files.size() == 1 ) {
         const string vtk = fileContents( node_files[0] );
         _test( legacyCount( vtk, "POINT_DATA" ) == e.Nodes() );
         _test( legacyValues( vtk, "TENSORS nodal_tensor double" ) == expected_nodes );
      }
  }

  // legacy VTK output of an element whose number of integration points differs from its number of nodes
  // (quadratic triangle): one value per integration point, not per node
  {
    ANSYS_Model2D modelQ( "InternalBoundary_Test_quadratic", "VTU_Interface_Test-variables.txt" );
    const Index ipt_key( modelQ.Database().StorageKey( "ipoint tensor" ) );
    const Index ipv_key( modelQ.Database().StorageKey( "ipoint vector" ) );
    Element<2>& e = **modelQ.Region( "Model" ).CellsBegin();
    const uint32_t nip = e.IntegrationPoints();
    _test( nip != e.Nodes() );
    vector<double> expected_t, expected_v;
    for ( uint32_t ip = 0; ip < nip; ++ip ) {
         TensorVariable<2U> t( PLAIN, 0. );
         t( 0, 0 ) = ip + 1./3.; t( 0, 1 ) = ip + 2./3.; t( 1, 0 ) = -ip - 1./7.; t( 1, 1 ) = ip + 0.25;
         e.Store( ip, ipt_key, t );
         expected_t.insert( expected_t.end(), { t(0,0), t(0,1), 0., t(1,0), t(1,1), 0., 0., 0., 0. } );
         e.Store( ip, ipv_key, makeVector( PLAIN,PLAIN, ip + 0.5, -ip - 1./3. ) );
         expected_v.insert( expected_v.end(), { ip + 0.5, -ip - 1./3., 0. } );
      }
    removeLegacyFiles( "VTK_LegacyQuadratic_" );
    outputIntegrationPointDataToVTK( e, ipt_key, "ipoint tensor", "VTK_LegacyQuadratic_tensor_" );
    outputIntegrationPointDataToVTK( e, ipv_key, "ipoint vector", "VTK_LegacyQuadratic_vector_" );
    const auto t_files = outputFiles( "VTK_LegacyQuadratic_tensor_", "", ".vtk" );
    const auto v_files = outputFiles( "VTK_LegacyQuadratic_vector_", "", ".vtk" );
    _test( t_files.size() == 1 && v_files.size() == 1 );
    if ( t_files.size() == 1 && v_files.size() == 1 ) {
         const string vtk_t = fileContents( t_files[0] ), vtk_v = fileContents( v_files[0] );
         _test( legacyCount( vtk_t, "POINTS" ) == nip );
         _test( legacyCount( vtk_t, "POINT_DATA" ) == nip );
         _test( legacyValues( vtk_t, "TENSORS ipoint_tensor double" ) == expected_t );
         _test( legacyValues( vtk_v, "VECTORS ipoint_vector double" ) == expected_v );
      }
  }
}

} // csmp
