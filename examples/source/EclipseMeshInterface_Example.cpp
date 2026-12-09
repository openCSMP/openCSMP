// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "EclipseMeshInterface_Example.h"
#include "Region.h"

#include "CSMP_definitions.h"
#include "VTU_Interface.h"
#include "InputDataManager.h"

#include "EclipseImport.h"
#include "Model.h"

#include <memory>
#include <set>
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
		AddDescription("Example shows how to use eclipse::EclipseImporter: reads an ECLIPSE corner-point grid (porosity,");
		AddDescription("permeability in mD, rock type, wells, faults) and converts it into a complete CSMP model:");
		AddDescription("- inactive cells excluded, included (region INACTIVE_CELLS, fill properties) or cropped to the largest");
		AddDescription("  box of fully active columns (prompted);");
		AddDescription("- twisted cells replaced by 2 prisms, node box and TOPOTYPE flags, Boundary objects TOP, BOTTOM, ...;");
		AddDescription("- one region of face elements per fault, one region of line elements per well;");
		AddDescription("- regions per value of SATNUM, ZONES and FACIES if the deck has them (NPD5 has none);");
		AddDescription("- import report (twisted cells, removed elements, fault throw faces), element -> (i,j,k) cell map,");
		AddDescription("  check of det J > 0;");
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

		// the variables file must define every property the import writes (porosity, tensor permeability, rock type)
		std::string variables_file("CSMP_Eclipse_example-variables.txt");

    // create a working directory with current example name, go into this directory, and copy input files into it.
    CopyInputFiles(model_name, variables_file);

		// import settings: PORO -> "porosity", PERMX/Y/Z -> "tensor permeability" (mD -> m², 1 mD = 1e-15 m²),
		// ROCKNUM -> "rock type"
		eclipse::ImportSettings settings(eclipse::ImportSettings::Defaults());
		using InactiveCells = eclipse::ImportSettings::InactiveCells;
		settings.inactive_cells = InactiveCells::Exclude;
		if (!mode.empty() && (mode[0] == 'I' || mode[0] == 'i')) settings.inactive_cells = InactiveCells::Include;
		if (!mode.empty() && (mode[0] == 'C' || mode[0] == 'c')) settings.inactive_cells = InactiveCells::Crop;
		settings.inactive_porosity        = 0.01;    // Include: fill values of inactive cells
		settings.inactive_permeability_mD = 1.e-6;
		// one region per value of these integer keywords (SATNUM_1, ...); keywords missing in the deck are reported
		settings.region_keywords = { "SATNUM", "ZONES", "FACIES" };
		// faces of neighbouring active cells that do not match (fault throw) are accepted; the faults are sealing
		settings.reject_fault_throws = false;
		settings.create_boundaries   = true;   // Boundary objects TOP, BOTTOM, LEFT, RIGHT, FRONT, BACK, IRREGULAR
		settings.fault_surfaces      = true;   // one region of face elements per fault in FAULTS
		settings.well_regions        = true;   // one region of line elements per well with open completions

		// errors (e.g. NNC or PINCH in the deck, negative permeability, a property missing from the variables file)
		// are thrown as csmp::Exception
		eclipse::ImportReport report;
		const std::unique_ptr<Model<3U>> model(
		    eclipse::EclipseImporter(settings).BuildModel(model_name + ".grdecl", variables_file, &report));
		Model<3U>& modelOut(*model);

		// what the import did
		cout << "\nEclipseMeshInterface_Example: import report"
		     << "\n\ttwisted cells:                 " << report.twisted_cells
		     << "\n\t  replaced by 2 prisms:        " << report.split_twisted_cells
		     << "\n\tinvalid elements left out:     " << report.removed_degenerate_elements
		     << "\n\tfaces with fault throw:        " << report.fault_throw_faces << " (sealing in the CSMP mesh)" << endl;

		// regions, wells and faults
		auto list = [&](const char* what, const std::set<std::string>& names) {
			cout << "EclipseMeshInterface_Example: " << what << ":";
			for (const auto& n : names) cout << ' ' << n << " (" << modelOut.Region(n.c_str()).Cells() << " elements)";
			if (names.empty()) cout << " none";
			cout << '\n';
		};
		cout << '\n';
		list("regions", report.regions);
		list("wells", report.wells);
		list("faults", report.faults);

		// Boundary objects created from the node flags
		modelOut.BoundariesOut();

		Region<3U>&  model_domain(modelOut.Region("Model"));
		model_domain.UpdateMemberIndexes();

		// every element of a cell knows its corner-point cell (i,j,k), 0-based
		if (model_domain.Cells() > 0)
			if (const auto cell = report.cells.CellOf((*model_domain.CellsBegin())->Idx()))
				cout << "\nEclipseMeshInterface_Example: element " << (*model_domain.CellsBegin())->Idx() << " belongs to cell ("
				     << cell->i + 1 << "," << cell->j + 1 << "," << cell->k + 1 << ") (Eclipse numbering)" << endl;

		// checking that all elements are valid: det J > 0 at every integration point
		// ----------------------------------------------------------------------------
		// the import already replaces twisted cells by prisms and leaves out invalid elements (report above), so
		// none should be found here
		size_t volume_e_broken(0U), surface_e_broken(0U), line_e_broken(0U);
		for (auto it = model_domain.CellsBegin(); it != model_domain.CellsEnd(); ++it) {
			// an element is regarded as broken if det J <= 0 at one of its integration points
			bool broken_elmt(false);
			for (uint32_t ipoint = 0U; ipoint<(*it)->IntegrationPoints(); ++ipoint)
				if ((*it)->det_J_AtIntegrationPoint(ipoint) <= 0.) {
					broken_elmt = true;
					break;
				}
			if (broken_elmt) {
				if ((*it)->IsVolume()) volume_e_broken++;
				else if ((*it)->IsSurface()) surface_e_broken++;
				else if ((*it)->IsLine()) line_e_broken++;
				const auto cell = report.cells.CellOf((*it)->Idx());
				std::cerr << "Broken element " << (*it)->Idx() << ' ' << parseFiniteElementType((*it)->FE()->ElementType());
				if (cell) std::cerr << " in cell (" << cell->i + 1 << "," << cell->j + 1 << "," << cell->k + 1 << ")";
				std::cerr << '\n';
			}
		}
		if (volume_e_broken > 0 || surface_e_broken > 0 || line_e_broken > 0) {
			cout << "\nEclipseMeshInterface_Example: elements with det J <= 0:\n";
			cout << "\n\tvolume elements:  " << volume_e_broken;
			cout << "\n\tsurface elements: " << surface_e_broken;
			cout << "\n\tline elements:    " << line_e_broken;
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
