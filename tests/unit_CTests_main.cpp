// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

// Disable wingdi.h
#define NOGDI

#include "CSMP_definitions.h"
#include "Exception.h"
#include "Test.h"
#include "TestSuite.h"

// --- fundamentals ---
#include "binaryReadWrite_Test.h"
#include "ArrayVariable_Test.h"
#include "FlaggedArrayVariable_Test.h"
#include "Colony_Test.h"
#include "ColorPalette_Test.h"
#include "ConvexPolygon_Test.h"
#include "ScalarVar_Test.h"
#include "TensorVar_Test.h"
#include "TensorVar_Test1.h"
#include "TensorVar_Test2.h"
#include "Variables_Test.h"
#include "VectorVar_Test.h"
#include "VectorVar_Test1.h"
#include "VectorVar_Test2.h"

// --- math ---
#ifdef CSMP_WITH_PETSC_SOLVER
#include <petscsys.h>
#endif

#include "CompressedRowMatrix_Test.h"
#include "CubicSpline_Test.h"
#include "DenseMatrix_Test.h"
#include "DynamicArray_Test.h"
#include "FibonacciHeap_Test.h"
#include "geometricCalculations_Test.h"
#include "IsnanIsinf_Test.h"
#include "Matrix_Test.h"
#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Settings.h"
#include "SAMG_Solver.h"
#include "SAMG_Exception.h"
#endif
#include "SparseMatrix_Test.h"

// --- model with variable storage ---
#include "BoundaryInterface_Test.h"
#include "Boundary_Test.h"
#include "Box_Test.h"
#include "CopyReplaceVisitor_Test.h"
#include "CsmpIntro1_TestCase.h"
#include "Element_Test.h"
#include "ElementPolicyIntegrity_Test.h"
#include "Face_Test.h"
#include "FiniteElementManager_Test.h"
#include "FiniteElementPolicy_Test.h"
#include "Index_Test.h"
#include "VariableSetHeaders_Test.h"
#include "INDEXandVariables_Test.h"
#include "InterFace_Test.h"
#include "IntegrationPointToNodePropertyVisitor_Test.h"
#include "LocalVariableStorage_Test.h"
#include "MeshManager_Test.h"
#include "MeshManagementUtilities_Test.h"
#include "ModelBasics_Test.h"
#include "ModelSubDomain_Test.h"
#include "Node_Test.h"
#include "NodeFunctions_Test.h"
#include "NodeManifold_Test.h"
#include "NodeManifoldManager_Test.h"
#include "Parameter_Test.h"
#include "parentElementStorageOptions_Test.h"
#include "Point_Test.h"
#include "PointPropertyToCellMapper2D_Test.h"
#include "PropertyAtPointVisitor_Test.h"
#include "PropertyDatabase_Test.h"
#include "PropertyHandle_Test.h"
#include "PropertyHandle_MathTest.h"
#include "Region_Test.h"
#include "SplitBoundary_Test.h"
#include "SplitBoundaryTest_JK.h"
#include "SplitBoundaryInterface_Test.h"

// --- finite elements ---
#include "FiniteElement_Test.h"
#include "IsoparametricLinearPrism_Test.h"
#include "IsoparametricQuadraticPrism_Test.h"
#include "createUniqueCombinations_Test.h"
#include "IsoparametricLinearHexahedron_Test.h"
#include "IsoparametricLinearPyramid_Test.h"
#include "IsoparametricQuadraticPyramid_Test.h"
#include "IsoparametricLinearTetrahedron.h"
#include "IsoparametricLinearTriangle.h"
#include "IsoparametricQuadraticTetrahedron_Test.h"
#include "IsoparametricQuadraticTriangle.h"
#include "LinearCuboid_Test.h"
#include "LinearPyramid_Test.h"
#include "Integral_dNT_K_dN_Test.h"

// --- finite volumes ---
#include "FiniteVolumePolicy_Test.h"
#include "FluxMismatch_Test.h"
#include "FiniteVolumeStencil_Test.h"
#include "FV_Parameter_Test.h"

// --- interfaces to other software: importing ---
#include "ANSYS_Model2D_Test.h"
#include "ANSYS_Model3D_Test.h"
#include "IntrepidInterface_Test.h"
#include "ANSYS_SplitBoundaryMatch_Test.h"
#include "CommandLineParser_Test.h"
#include "createUniqueCombinations_Test.h"
#include "FEM_Data_Test.h"
#include "InputDataManager_Test.h"
#include "ModelTopology_Test.h"
#include "PropertyData_Test.h"
#include "TRIANGLE_Interface_Test.h"
#include "VData_Test.h"
#include "vsetMakers.h"
#include "vsetMakers_Test.h"
#include "VSet_Test1.h"
#include "VSet_Test2.h"

// --- interfaces to other software: exporting ---
#include "ModelComparator_Test.h"
#include "UG4_UGX_FileExport_Test.h"
#include "VTU_Interface_Test.h"
#include "EclipseInterface_Test.h"
#include "EclipseImport_Test.h"

// --- FE/FV integration ---
#include "MathOperatorLHS_Test.h"
#include "MathOperatorRHS_Test.h"
#include "Operand_Test.h"

// PDE operators
#include "Integral_dNT_lhsop_dN_dV_Test.h"
#include "Integral_dNT_lhsop_dN_NT_v_dN_dV_Test.h"
#include "Integral_dNT_rhsop_dN_dV_Test.h"
#include "Integral_dNT_rhsop_dV_Test.h"
#include "Integral_NT_lhsop_N_dV_Test.h"
#include "Integral_var_NT_lhsop_N_dV_Test.h"
#include "Integral_var_NT_rhsop_N_dV_Test.h"
#include "NumIntegral_dNT_op_dN_NT_v_dN_dV_Test.h"
#include "NumIntegral_dNT_lhsop_dN_dV_Test.h"
#include "NumIntegral_dNT_op_dV_Test.h"
#include "NumIntegral_dNT_rhsop_dN_dV_Test.h"
#include "NumIntegral_NT_lhsop_N_dV_Test.h"
#include "NumIntegral_NT_rhsop_N_dV_Test.h"

// PDE integrators
#include "PDE_Integrator_Computation_Test.h"
#include "PDE_Integrator_Test.h"
#include "PDE_Integrator_BoundaryIntegral_Test.h"
#include "PDE_Integrator_Transient_Test.h"

// --- constitutive relationships ---
#include "ExponentialTransferFunction_Test.h"
#include "FlowFunctionsModule.h"
#include "H2O_CO2_NaCl_FlowFunctions.h"
#include "TwoPhaseModel_TestSuite.h"
#include "TwoPhaseModelWithHysteresis_Test.h"

// --- constitutive relationships mechanics ---
#include "MohrCoulombFailure_Visitor_Test.h"
#include "StressInvariants_Test.h"

// --- analysis ---
#include "PropertyConstraints_Test.h"
#include "RegionMonitor_Test.h"
#include "StatisticalAnalyzer_Test.h"

// --- performance tests ---
#include "AccumulationSpeedProfiling_Test.h"
#include "CSMP_VariableBenchmarking_Test.h"
#include "ExactVersusNumericIntegrationSpeed_Test.h"
#include "AnalyticElementFamilyDiffusion_Test.h"
#include "LegacyTransportSchemes_Test.h"
#include "TransportFrontSharpening_Test.h"
#include "FiniteVolumeStencilSpeed_Test.h"
#include "JaggedArray3D_Comparison_Test.h"
#include "PropertyStorageSpeed_Test.h"
#include "VariableStorageSpeed_Test.h"

// --- integration tests ---
#include "DirichletPressureBoxModel_VVCase.h"
#include "ExplicitTransport_Test.h"
#include "ImplicitTransport_Test.h"
#include "DES2PhaseSlightlyCompressibleTransport_Test.h"
#include "DES2PhaseGravityCapillarity_Test.h"
#include "DESAdvectionDiffusion_Test.h"
#include "DES2PhaseTensorPermeability_Test.h"
#include "DES2PhaseTransportPrismModel_Test.h"
#include "KurganovSinglePhase_Transport_Test.h"
#include "GravityInducedFluidPressure_Test.h"
#include "Geothermal_1D_VVCase.h"
#include "SplitBoundaryPressureDiffusion_Test.h"
#include "BoreHole_stability_VerticalWell3D_VVCase.h"


using namespace std;
using namespace csmp;

//  number-of-args  arg-strings
int main( int argc, char* argv[] )
{
  std::cout << "argc = " << argc << '\n';
  for (int i = 0; i < argc; ++i)
    std::cout << "argv[" << i << "] = " << argv[i] << '\n';

#ifdef CSMP_WITH_PETSC_SOLVER
  // PetscInitializeNoArguments();
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  PetscBool initialized = PETSC_FALSE;
  PetscInitialized(&initialized);

  std::cout << "PETSc initialized = "
            << (initialized ? "true" : "false")
            << std::endl;
#ifndef NDEBUG
  PetscOptionsSetValue(nullptr, "-ksp_monitor", nullptr);
  PetscOptionsSetValue(nullptr, "-ksp_converged_reason", nullptr);
  PetscOptionsSetValue(nullptr, "-ksp_view", nullptr);
#endif
#endif

  bool verbose = true;
    bool run_all = false;
    std::string target_suite = "";

    // 1. Basic Command Line Parser
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--suite" && i + 1 < argc) {
            target_suite = argv[++i];
        } else if (arg == "--all") {
            run_all = true;
        } else if (arg == "--quiet") {
            verbose = false;
        }
    }

    // Default to comprehensive if no suite is specified
    if (target_suite.empty()) {
        run_all = true;
    }

    // 2. Map flags based on CLI arguments
    const bool test_fundamentals     = run_all || (target_suite == "fundamentals");
    const bool test_interdependent1  = run_all || (target_suite == "interdependent1");
    const bool test_interdependent2  = run_all || (target_suite == "interdependent2");
    const bool test_interfaces       = run_all || (target_suite == "interfaces");
    const bool test_composite        = run_all || (target_suite == "composite");
    const bool test_refactoring      = run_all || (target_suite == "refactored");
    const bool test_new_developments = run_all || (target_suite == "new");

    long  fails_fundamentals(0),
          fails_interdependent1(0),
          fails_interdependent2(0),
          fails_interfaces(0),
          fails_composite(0),
          fails_new_developments(0),
          total_failures(0);

    try {
        if (run_all) cout <<"\nunit_CTests_main: running ALL tests..."<< endl;

        // =====================================================================
        // REFACTORED CODE
        // =====================================================================
        if ( test_refactoring ) {
        cout <<"\n0. Refactored and new code functionality: running tests..."<< endl;
        TestSuite refactored("CSMP-refactored code unit-test suite", &cout );

// TODO: put your new or refactored test here!
refactored.addTest( new FiniteElementPolicy_Test() );

       // actually running the test
        refactored.run();
        long nFail = refactored.report();
        total_failures += nFail;
        refactored.free();
        cerr << "\nunit_tests_main: 5. CSMP refactored and new functionality: Total unit test failures: " << nFail << endl;

    } // end refactoring



    // =========================================================================================================
    //
    //             FUNDAMENTALS
    //
    // =========================================================================================================
    cout <<"\nunit_CTests_main: running comprehensive suite of tests in ";
#ifndef NDEBUG
    cout <<"DEBUG mode..."<< endl;
#else
    cout <<"RELEASE mode..."<< endl;
#endif
    auto t0 = chrono::high_resolution_clock::now();

    if ( test_fundamentals ) {
      cout <<"\n"<<"1. underpinning functionality: running tests..."<< endl;
      TestSuite basic("CSMP-fundamental-unit test suite", &cout );
      
      // Auxiliaries
      basic.addTest( new Colony_Test() );
      basic.addTest( new IsnanIsinf_Test() );
      basic.addTest( new ColorPalette_Test() );
      basic.addTest( new ConvexPolygon_Test() );
      
      // Data storage tests
      basic.addTest( new LocalVariableStorage_Test() );
      basic.addTest( new PropertyDatabase_Test());
      basic.addTest( new Index_Test());
      basic.addTest( new VariableSetHeaders_Test() );
      basic.addTest( new Parameter_Test());
      basic.addTest( new PropertyData_Test());
      
      // Model
      basic.addTest( new Node_Test() );
      basic.addTest( new NodeManifold_Test() );
      basic.addTest( new Element_Test());
      basic.addTest( new Face_Test() );
      basic.addTest( new InterFace_Test() );
      
      // Variable tests
      basic.addTest( new Point_Test());
      basic.addTest( new ScalarVariable_Test());
      basic.addTest( new VectorVariable_Test());
      basic.addTest( new VectorVariable_Test1());
      basic.addTest( new VectorVariable_Test2());
      basic.addTest( new TensorVariable_Test());
      basic.addTest( new TensorVariable_Test1());
      basic.addTest( new TensorVariable_Test2());
      basic.addTest( new ArrayVariable_Test());
      basic.addTest( new FlaggedArrayVariable_Test());
      
      // utilities tests
      basic.addTest( new Matrix_Test(verbose) );
      basic.addTest( new DenseMatrix_Test(verbose) );
      basic.addTest( new SparseMatrix_Test() );
      basic.addTest( new CompressedRowMatrix_Test() );
      basic.addTest( new CubicSpline_Test() );
      basic.addTest( new FibonacciHeap_Test() );
      basic.addTest( new DynamicArray_Test() );
      basic.addTest( new geometricCalculations_Test() );
      
      basic.addTest( new FiniteVolumeStencil_Test(verbose));
      basic.addTest( new FV_Parameter_Test() );
      // also compares speed of mapping facet areas and normals versus computing them
      basic.addTest( new FiniteVolumePolicy_Test());
      
      // interfaces / containers
      basic.addTest( new binaryReadWrite_Test() );
      basic.addTest( new FEM_Data_Test());
      basic.addTest( new Parameter_Test() );
      basic.addTest( new VData_Test() );
      basic.addTest( new vsetMakers_Test() );
      basic.addTest( new VSet_Test1() );
      basic.addTest( new VSet_Test2() );
      
      // Running unit tests and reporting errors
      basic.run();
      fails_fundamentals = basic.report();
      total_failures += fails_fundamentals;
      basic.free();
      cerr << "\nunit_CTests_main: 1. CSMP fundamentals: test failures: " << fails_fundamentals << endl;
    }
    


    // =========================================================================================================
    //
    //             INTERDPENDENT1: FINITE ELEMENTS + MATH OPERATORS
    //
    // =========================================================================================================
    if ( test_interdependent1 ) {
      cout <<"\n"<<"2. partially interdependent functionality: running tests..."<< endl;
      TestSuite interdependent1("CSMP-interdependent1-unit test suite", &cout );
      // simplex finite elements
      // -----------------------
      interdependent1.addTest( new FiniteElement_Test( new IsoparametricLinearTetrahedron(1), "IsoparametricLinearTetrahedron1P.txt", verbose ) );
      interdependent1.addTest( new FiniteElement_Test( new IsoparametricLinearTetrahedron(4), "IsoparametricLinearTetrahedron4P.txt", verbose ) );
      interdependent1.addTest( new FiniteElement_Test( new IsoparametricLinearTriangle(3,3), "IsoparametricLinearTriangle3D3IP.txt", verbose ) ); // 3D case 3 integration points
      interdependent1.addTest( new FiniteElement_Test( new IsoparametricLinearTriangle(2,3), "IsoparametricLinearTriangle3IP.txt", verbose ) );   // 2D case 3 integration points
      interdependent1.addTest( new FiniteElement_Test( new IsoparametricLinearTriangle(2,4), "IsoparametricLinearTriangle4IP.txt", verbose ) );   // 2D case 4 integration points
      interdependent1.addTest( new FiniteElement_Test( new IsoparametricQuadraticTriangle(2), "IsoparametricQuadraticTriangle.txt", verbose ) );  // 3D case 3 integration point
      // non-standard element tests
      interdependent1.addTest( new IsoparametricQuadraticTetrahedron_Test(verbose) );
      // other elements
      // --------------
      interdependent1.addTest( new LinearCuboid_Test(verbose) );
      interdependent1.addTest( new LinearPyramid_Test(verbose) );
      interdependent1.addTest( new Integral_dNT_K_dN_Test(verbose) );
      // volume conservation of distorted hexahedra - fails for certain deformation modes, highlighting limitations of this elements
      interdependent1.addTest(new IsoparametricLinearHexahedron_Test(verbose));
      interdependent1.addTest( new IsoparametricLinearPyramid_Test() );
      interdependent1.addTest( new IsoparametricQuadraticPyramid_Test() );
      interdependent1.addTest( new IsoparametricLinearPrism_Test() );
      interdependent1.addTest( new IsoparametricQuadraticPrism_Test() );
      interdependent1.addTest( new createUniqueCombinations_Test() );

      // finite element policy
      interdependent1.addTest( new FiniteElementPolicy_Test() ); // needs refactor, no ANSYS model required
      interdependent1.addTest( new ElementPolicyIntegrity_Test() );
      // math operators etc.
      interdependent1.addTest( new Operand_Test() ); // needs refactor, no ANSYS model required
      interdependent1.addTest( new MathOperatorLHS_Test());
      interdependent1.addTest( new MathOperatorRHS_Test());
      // finite element stencil manager
      interdependent1.addTest( new FiniteElementManager_Test() );

// Exact integration
// -----------------
// LHS
      interdependent1.addTest( new Integral_dNT_lhsop_dN_dV_Test(true) );
      interdependent1.addTest( new Integral_dNT_lhsop_dN_NT_v_dN_dV_Test(true) );
      interdependent1.addTest( new Integral_NT_lhsop_N_dV_Test(true) );
      interdependent1.addTest( new Integral_var_NT_lhsop_N_dV_Test(true) );
// RHS
      interdependent1.addTest( new Integral_dNT_rhsop_dN_dV_Test(true) );
      interdependent1.addTest( new Integral_dNT_rhsop_dV_Test(true) );
      interdependent1.addTest( new Integral_var_NT_rhsop_N_dV_Test(true) );
          
// Numeric integration
// -------------------
// LHS
      interdependent1.addTest( new NumIntegral_dNT_op_dN_NT_v_dN_dV_Test(true) );
      interdependent1.addTest( new NumIntegral_dNT_op_dV_Test(true) );
      interdependent1.addTest( new NumIntegral_dNT_lhsop_dN_dV_Test(true) );
      interdependent1.addTest( new NumIntegral_NT_lhsop_N_dV_Test(true) );
// RHS
      interdependent1.addTest( new NumIntegral_dNT_rhsop_dN_dV_Test(true) );
      interdependent1.addTest( new NumIntegral_NT_rhsop_N_dV_Test(true) );
      
      // variables but now tested on a full-fledged model
      interdependent1.addTest( new Variables_Test("FracBox") );
#ifdef NDEBUG
      interdependent1.addTest( new VariableStorageSpeed_Test() );
#endif

      // running unit tests and reporting errors
      interdependent1.run();
      fails_interdependent1 = interdependent1.report();
      total_failures += fails_interdependent1;
      interdependent1.free();
      cerr << "\nunit_CTests_main: 2. CSMP interdependent-functionality1: test failures: " << fails_interdependent1 << endl;
    }



    // =========================================================================================================
    //
    //             INTERDPENDENT2: MODEL, BOUNDARY, SPLIT-BOUNDARY
    //
    // =========================================================================================================
    if ( test_interdependent2 ) {
      // creating the test suite
      cout <<"\n"<<"3. Model-related interdependent functionality: running tests..."<< endl;
      TestSuite interdependent2("CSMP-interdependent2-unit test suite", &cout );
      interdependent2.addTest( new CsmpIntro1_TestCase(false /* verbose */) );
      interdependent2.addTest( new ModelSubDomain_Test() );
      interdependent2.addTest( new MeshManager_Test() );
      interdependent2.addTest( new ModelBasics_Test() );
      interdependent2.addTest( new INDEXandVariables_Test() );
      interdependent2.addTest( new ModelTopology_Test() );
      interdependent2.addTest( new VSet_Test2() );
      interdependent2.addTest( new NodeFunctions_Test() );
      // model
      interdependent2.addTest( new Box_Test() );
      interdependent2.addTest( new NodeManifoldManager_Test() );
      interdependent2.addTest( new Region_Test() );
      interdependent2.addTest( new PropertyConstraints_Test() );
      interdependent2.addTest( new BoundaryInterface_Test() );
      interdependent2.addTest( new Boundary_Test() );
      interdependent2.addTest( new SplitBoundaryInterface_Test() );
      interdependent2.addTest( new SplitBoundary_Test() );
      interdependent2.addTest( new ANSYS_SplitBoundaryMatch_Test() );
      interdependent2.addTest( new PropertyHandle_Test() );
      interdependent2.addTest( new PropertyHandle_MathTest() );
      // interfaces
      interdependent2.addTest( new InputDataManager_Test());
      interdependent2.addTest( new ANSYS_Model3D_Test() );
      interdependent2.addTest( new ANSYS_Model2D_Test() );
      interdependent2.addTest( new VTU_Interface_Test() );
      interdependent2.addTest( new StatisticalAnalyzer_Test() );
      // running unit tests and reporting errors
      interdependent2.run();
      fails_interdependent2 = interdependent2.report();
      total_failures += fails_interdependent2;
      interdependent2.free();
      cerr << "\nunit_CTests_main: 3. CSMP Model-related, interdependent-functionality2: test failures: " << fails_interdependent2 << endl;
    }



    // =========================================================================================================
    //
    //             INTERFACES TO OTHER SOFTWARE: ANSYS, VTK, SKUA
    //
    // =========================================================================================================
    if ( test_interfaces ) {
        cout <<"\n"<<"4. Input & output interfaces of CSMP: running tests..."<< endl;
        TestSuite interfaces("CSMP-refactored code unit-test suite", &cout );

        interfaces.addTest( new TRIANGLE_Interface_Test() );
        interfaces.addTest( new ANSYS_SplitBoundaryMatch_Test() );
        interfaces.addTest( new ANSYS_Model2D_Test() );
        interfaces.addTest( new ANSYS_Model3D_Test() );
        interfaces.addTest( new IntrepidInterface_Test() );

        interfaces.addTest( new VTU_Interface_Test() );
        interfaces.addTest( new EclipseInterface_Test() );   // regression test of the existing EclipseModel path
        interfaces.addTest( new EclipseImport_Test() );   // specification test of the Eclipse redesign (EclipseImporter); compares its mesh with the old path
        interfaces.addTest( new UG4_UGX_FileExport_Test() );

// TODO: write missing tests for: Gmsh, GeoModeller, Eclipse, Matlab, Maple, JPEG, Rhino, Tecplot etc.
// TODO: SKUA interface needs recreation of binary files:
        // composite.addTest( new SKUA_FiniteElementMeshInterface_Test() );
    
        // actually running the test
        interfaces.run();
        fails_interfaces = interfaces.report();
        total_failures += fails_interfaces;
        interfaces.free();
        cerr << "\nunit_CTests_main: 4. input & output interfaces: Total unit test failures: " << fails_interfaces << endl;
        
    } // end refactoring



    // =========================================================================================================
    //
    //             COMPOSITE FUNCTIONALITY
    //             Run performance tests only in release mode (NDEBUG==true)
    //
    // =========================================================================================================
    if ( test_composite ) {
      cout <<"\n4. Composite-dependent functionality: running tests..."<< endl;
      TestSuite composite("CSMP-dependent-unit test suite", &cout );

      // visitors
      composite.addTest( new IntegrationPointToNodePropertyVisitor_Test() );
      composite.addTest( new CopyReplaceVisitor_Test() );
      composite.addTest( new PropertyAtPointVisitor_Test(verbose) );
      composite.addTest( new PointPropertyToCellMapper2D_Test() );
      composite.addTest( new MohrCoulombFailure_Visitor_Test() );

      // computations
      composite.addTest( new PDE_Integrator_Test() );
      composite.addTest( new PDE_Integrator_BoundaryIntegral_Test() );
      composite.addTest( new PDE_Integrator_Transient_Test() );
      composite.addTest( new PDE_Integrator_Computation_Test() ); // TODO: use PETSc instead of Eigen
      composite.addTest( new ExplicitTransport_Test("BOX40x3x10m","ExplicitTransport_Test-variables.txt") );
      composite.addTest( new ImplicitTransport_Test("BOX40x3x10m","VariableSet_TracerTransfer-variables.txt") );
      composite.addTest( new FluxMismatch_Test() );
      composite.addTest( new DES2PhaseSlightlyCompressibleTransport_Test() );
      composite.addTest( new DES2PhaseGravityCapillarity_Test() );
      composite.addTest( new DESAdvectionDiffusion_Test() );
      composite.addTest( new DES2PhaseTensorPermeability_Test() );
      composite.addTest( new DES2PhaseTransportPrismModel_Test() ); // runs to breakthrough: minutes
      composite.addTest( new BoreHole_stability_VerticalWell3D_VVCase("box_with_hole2") );

      // misc
      composite.addTest( new RegionMonitor_Test() );
      composite.addTest( new ModelComparator_Test() );

      // constitutive relationships
      composite.addTest( new ExponentialTransferFunction_Test() );
      composite.addTest( new StressInvariants_Test() );

      // constitutive relations
      TwoPhaseModel_TestSuite  twoPhaseModelTests( composite );
      twoPhaseModelTests.run();
      composite.addTest( new TwoPhaseModelwithHysteresis_Test() );
      
      // steady-state diffusion on a mesh of all analytically integrated element types (cuboid, pyramid, tetrahedron, ...)
      composite.addTest( new AnalyticElementFamilyDiffusion_Test(verbose) );
      composite.addTest( new LegacyTransportSchemes_Test(verbose) );
      composite.addTest( new TransportFrontSharpening_Test(verbose) );

      // speed tests (run only in the optimised RELEASE version of the code)
#ifdef NDEBUG
      composite.addTest( new VariableStorageSpeed_Test() );
      composite.addTest( new AccumulationSpeedProfiling_Test() );
      composite.addTest( new VariableBenchmarking_Test() );
      composite.addTest( new ExactVersusNumericIntegrationSpeed_Test() );
      composite.addTest( new FiniteVolumeStencilSpeed_Test() );
      composite.addTest( new JaggedArray3D_Comparison_Test() );
      composite.addTest( new PropertyStorageSpeed_Test( &cout ) );
      composite.addTest( new parentElementStorageOptions_Test() );
#endif

      // running unit tests and reporting errors
      composite.run();
      fails_composite = composite.report();
      total_failures += fails_composite;
      composite.free();
      cerr << "\nunit_CTests_main: 4. CSMP-dependent-functionality: test failures: " << fails_composite << endl;
    }
        
    // tests related to code that is currently being refactored
    if ( test_new_developments ) {
      cout <<"\n5. Refactored and new code functionality: running tests..."<< endl;
      TestSuite new_developments("new tests of the CSMP base library", &cout );
      
      new_developments.addTest( new ExactVersusNumericIntegrationSpeed_Test() );
   
      // running unit tests and reporting errors
      new_developments.run();
      fails_new_developments = new_developments.report();
      total_failures += fails_new_developments;
      new_developments.free();
      cerr << "\nunit_CTests_main: 6. New functionality: test failures: " << fails_new_developments << endl;
    }
    
    auto t1 = chrono::high_resolution_clock::now();
	  cout <<"\n\t"<<"Time taken to run the comprensive suite of unit tests: "<< chrono::duration_cast<chrono::seconds>(t1-t0).count() << " seconds." << endl;
   
    cout << "\nunit_CTests_main: Total unit test failures: ";
    total_failures = fails_fundamentals + fails_interdependent1 + fails_interdependent2 + fails_interfaces + fails_composite + fails_new_developments;
    cerr << total_failures << endl;
    if ( fails_fundamentals > 0 )     cerr <<"\nfundamental functionality tests failed.";
    if ( fails_interdependent1 > 0 )  cerr <<"\ninterpedendent (basic) functionality tests failed.";
    if ( fails_interdependent2 > 0 )  cerr <<"\ninterpedendent (advanced) functionality tests failed.";
    if ( fails_interfaces > 0 )       cerr <<"\ninput & output interfaces tests failed.";
    if ( fails_composite > 0 )        cerr <<"\ncomposite functionality tests failed.";
    if ( fails_new_developments > 0 ) cerr <<"\nnew development tests failed.";
    cerr << endl << endl;
    
  } // Exception handling (warnings etc. are caught at a much lower level)
  catch( bad_alloc& ba ) {
    cerr <<"\nbad_alloc: Memory allocation error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( bad_cast& ba ) {
    cerr <<"\nbad_cast: Type casting error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( bad_exception& ba ) {
    cerr <<"\nbad_exception: Exception error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( bad_typeid& ba ) {
    cerr <<"\nbad_typeid: Type ID error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( ios_base::failure& ba ) {
    cerr <<"\nios_base::failure: Probable I/O error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  // standard logic errors
  catch( domain_error& ba ) {
    cerr <<"\ndomain_error: Logic error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( invalid_argument& ba ) {
    cerr <<"\ninvalid_argument: Logic error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( length_error& ba ) {
    cerr <<"\nlength_error: Logic error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( out_of_range& ba ) {
    cerr <<"\nout_of_range: Logic error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  // runtime errors
  catch( overflow_error& ba ) {
    cerr <<"\noverflow_error: Runtime error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( range_error& ba ) {
    cerr <<"\nrange_error: Runtime error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( underflow_error& ba ) {
    cerr <<"\nunderflow_error: Runtime error caused by: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
  catch( Exception& ba ) {
#ifdef __GNUC__
    // this is a fix for gcc name demangling.
    const std::type_info  &ti = typeid(ba);
    int status;
    char* realname = abi::__cxa_demangle(ti.name(), 0, 0, &status );
    cout<<"\nException: Exception raised by: "<<realname<<endl;
#else
    cout<<"\nException: Exception raised by: "<< typeid(ba).name() << endl;
#endif
    cout <<"\nDiagnostics:"<< endl;
    ba.Out();
  }
#ifdef CSMP_WITH_SAMG_SOLVER
  catch( SAMG_Exception& ba ) {
    cout <<"\nSAMG_Exception: "<< ba.what() << endl;
    cout << "Press Enter to continue...";
    cin.get();
  }
#endif


#ifdef CSMP_WITH_PETSC_SOLVER
  PetscFinalize();
#endif

  std::exit(total_failures);

  return 0;

} // end main


