// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "EclipseMeshInterface_Example.h"
#include "Region.h"

#include "CSMP_definitions.h"
#include "VTU_Interface.h"
#include "InputDataManager.h"

#include "EclipseModel.h"
#include "VTK_Interface.h"


using namespace std;

namespace csmp {

	void EclipseMeshInterface_Example::Specifications()
	{
		SetTitle("EclipseMeshInterface_Example");
		SetDifficulty(1);
		SetCategory("Input / Output Interfaces");
		AddAuthor("Roman Manasipov");
		AddDescription("source in: EclipseMeshInterface_Example.cpp");
		AddDescription("Example shows how to use the EclipseModel constructor: reads an ECLIPSE corner-point grid");
		AddDescription("(porosity, permeability in mD, rock type, wells) and converts it into a complete CSMP model:");
		AddDescription("- inactive cells excluded, included (region INACTIVE_CELLS, fill properties) or cropped to the largest");
		AddDescription("  box of fully active columns (prompted);");
		AddDescription("- twisted cells replaced by 2 prisms, node box and TOPOTYPE flags, Boundary objects TOP, BOTTOM, ...;");
		AddDescription("- regions per value of SATNUM, ZONES and FACIES if the deck has them (NPD5 has none);");
		AddDescription("- conversion report (twisted cells, removed elements, fault throw faces), check of det J > 0;");
		AddDescription("- output: CSMP binary file set <model>* and VTK (EclipseInterfaceExample*).");
		AddDescription("See source/includes/interfaces/Eclipse/README_ECLIPSE_INTERFACE.md.");
		AddRequirement("ECLIPSE model file <model>.grdecl in input_meshes (prompted, default: NPD5.grdecl,");
		AddRequirement("  Johansen Data Set, http://www.sintef.no/projectweb/matmora/downloads/johansen/ )");
		AddRequirement("variables file CSMP_Eclipse_example-variables.txt in variables_and_configuration_files");
	}

	void EclipseMeshInterface_Example::Run()
	{
		// Model name
    string model_name;
    cout << "\nPlease enter the name of input model, or press ENTER to use the default model 'NPD5':" << endl;
    cin.ignore();
    getline(cin, model_name);
    if (model_name.length() == 0) model_name = "NPD5";

    // what happens to inactive cells (ACTNUM = 0)
    string mode;
    cout << "\nInactive cells: [E]xclude (default, the outline may be stair-stepped), [I]nclude with fill properties,"
         << "\nor [C]rop to the largest box of fully active columns?" << endl;
    getline(cin, mode);
    ECLIPSE_INACTIVE_CELLS inactive_cells(ECLIPSE_INACTIVE_CELLS::EXCLUDE);
    if (!mode.empty() && (mode[0] == 'I' || mode[0] == 'i')) inactive_cells = ECLIPSE_INACTIVE_CELLS::INCLUDE;
    if (!mode.empty() && (mode[0] == 'C' || mode[0] == 'c')) inactive_cells = ECLIPSE_INACTIVE_CELLS::CROP;

		// Load Model
		std::string variables_file("CSMP_Eclipse_example-variables.txt");

    // create a working directory with current example name, go into this directory, and copy input files into it.
    CopyInputFiles(model_name, variables_file);

		// Setup mesh
		std::string regions_file(model_name);
		bool exclude_inactive_cells(true);
		bool tetra_mesh(false);
		const bool create_boundaries(true);   // Boundary objects TOP, BOTTOM, LEFT, RIGHT, FRONT, BACK, IRREGULAR
		EclipseModelSettings settings(model_name);
		settings.MeshSetup(regions_file,
			exclude_inactive_cells,
			tetra_mesh,
			create_boundaries);
		// Setup properties
		// porosity
		std::string   porosity_name("porosity");
		VARIABLE_TYPE porosity_type(SCALAR);
		PLACEMENT     porosity_place(ELEMENT);
		settings.PoroPropertySetup(porosity_name,
			porosity_type,
			porosity_place);
		// permeability
		std::string   permeability_name("tensor permeability");
		VARIABLE_TYPE permeability_type(TENSOR);
		PLACEMENT     permeability_place(ELEMENT);
		std::string   permeability_unit("mD"); // other options m²,D
		settings.PermPropertySetup(permeability_name,
			permeability_type,
			permeability_place,
			permeability_unit);
		// rock type
		std::string   rocktype_name("rock type");
		VARIABLE_TYPE rocktype_type(SCALAR);
		PLACEMENT     rocktype_place(ELEMENT);
		settings.RockNumPropertySetup(rocktype_name,
			rocktype_type,
			rocktype_place);

		// inactive cells: fill porosity 0.01 and permeability 1e-6 mD if they are included
		settings.InactiveCellsSetup(inactive_cells, 0.01, 1.e-6);
		// one region per value of these integer keywords (SATNUM_1, ...); keywords missing in the deck are reported
		settings.RegionKeywordsSetup({ "SATNUM", "ZONES", "FACIES" });
		// faces of neighbouring active cells that do not match (fault throw) are accepted; the faults are sealing
		settings.FaultThrowSetup(false);

		// errors (e.g. NNC or PINCH in the deck, negative permeability) are thrown as csmp::Exception
		EclipseModel modelOut(settings, model_name, variables_file);

		// what the conversion did
		const CornerPointConversionReport& report(modelOut.ConversionReport());
		cout << "\nEclipseMeshInterface_Example: conversion report"
		     << "\n\ttwisted cells:                 " << report.twisted_cells
		     << "\n\t  replaced by 2 prisms:        " << report.split_twisted_cells
		     << "\n\tinvalid elements left out:     " << report.removed_elements
		     << "\n\tfaces with fault throw:        " << report.fault_throw_faces << " (sealing in the CSMP mesh)" << endl;

		// regions and wells
		std::vector<std::string> regions, wells;
		modelOut.GetRegions(regions);
		modelOut.GetWells(wells);
		cout << "\nEclipseMeshInterface_Example: regions:";
		for (const auto& r : regions) cout << ' ' << r << " (" << modelOut.Region(r.c_str()).Cells() << " elements)";
		if (regions.empty()) cout << " none besides 'Model'";
		cout << "\nEclipseMeshInterface_Example: wells:";
		for (const auto& w : wells) cout << ' ' << w;
		if (wells.empty()) cout << " none";
		cout << endl;

		// Boundary objects created from the node flags
		modelOut.BoundariesOut();

		Region<3U>&  model_domain(modelOut.Region("Model"));
		model_domain.UpdateMemberIndexes();

		// checking that all elements are valid: det J > 0 at every integration point
		// ----------------------------------------------------------------------------
		// the conversion already replaces twisted cells by prisms and leaves out invalid elements (report above), so
		// none should be found here; read_and_configure_ECLIPSE_model() removes any that are
		vector<size_t> degenerate_elements;
		int volume_e_removed(0U), surface_e_removed(0U), line_e_removed(0U);
		for (auto it = model_domain.CellsBegin(); it != model_domain.CellsEnd(); ++it) {
			// find broken elements
			// (an element is regarded as broken if the determinant of its Jacobian inverse is negative at least
			//  at one of the integration points; here det J ≤ 0 is tested)
			bool broken_elmt(false);
			for (uint32_t ipoint = 0U; ipoint<(*it)->IntegrationPoints(); ++ipoint)
				if ((*it)->det_J_AtIntegrationPoint(ipoint) <= 0.) {
					broken_elmt = true;
					break;
				}
			if (broken_elmt) {
				if ((*it)->IsVolume()) volume_e_removed++;
				else if ((*it)->IsSurface()) surface_e_removed++;
				else if ((*it)->IsLine()) line_e_removed++;
				degenerate_elements.push_back((*it)->Idx());
				std::cerr << "Broken element " << (*it)->Idx() << ' ' << parseFiniteElementType((*it)->FE()->ElementType()) << '\n';
			}
		}
		if (volume_e_removed > 0 || surface_e_removed > 0 || line_e_removed > 0) {
			cout << "\nEclipseMeshInterface_Example: elements with det J <= 0:\n";
			cout << "\n\tvolume elements:  " << volume_e_removed;
			cout << "\n\tsurface elements: " << surface_e_removed;
			cout << "\n\tline elements:    " << line_e_removed;
		}
		else cout << "\nEclipseMeshInterface_Example: all " << model_domain.Cells() << " elements have det J > 0" << endl;

		// complete CSMP binary file set (mesh, regions, boundaries, node flags, properties)
		modelOut.OutputToBinaryFile(model_name.c_str());

		VTK_Interface<3U>  vtk_output;
		vtk_output.OutputNodeDataToVTK(modelOut, "EclipseInterfaceExample", 0);

		cout << "\nEclipseMeshInterface_Example: That's it!\n";

    filesystem::current_path("../../example_inputs/");
	}


  void EclipseMeshInterface_Example::CopyInputFiles(std::string& model_name, std::string& variable_file) {
    //find the name of current example source file
    string example_name = GetExampleFileName(__FILE__);
    //create a working directory with the name of this example and go into it
    filesystem::create_directory("../example_outputs");
    filesystem::current_path("../example_outputs");
    if (filesystem::is_directory(example_name)) filesystem::remove_all(example_name); //if directory already exists, delete it
    filesystem::create_directory(example_name);
    filesystem::current_path(example_name);

    string input_directory = (filesystem::current_path().parent_path().parent_path()).string();
    input_directory += "/example_inputs/input_meshes/";

    //copy Eclipse model files into working directory
    string path = "../../example_inputs/input_meshes/";
    string name = model_name + ".grdecl";
    string file_name = path + name;
    if (filesystem::exists(file_name)) filesystem::copy(file_name, "./");
    else {
      string error_message = "\n\nError: file '";
      error_message += (name + "' does not exist in directory " + input_directory);
      error_message += (", example cannot run, please copy this file into this directory\n");
      throw std::runtime_error(error_message);
    }

    //copy variable file into working directory
    input_directory = (filesystem::current_path().parent_path().parent_path()).string();
    input_directory += "/example_inputs/variables_and_configuration_files/";

    path = "../../example_inputs/variables_and_configuration_files/";
    file_name = path + variable_file;
    if (filesystem::exists(file_name)) filesystem::copy(file_name, "./");
    else {
      string error_message = "\n\nError: file '";
      error_message += (variable_file + "' does not exist in directory " + input_directory);
      error_message += (", example cannot run, please copy this file into this directory\n");
      throw std::runtime_error(error_message);
    }
  }

} // csmp
