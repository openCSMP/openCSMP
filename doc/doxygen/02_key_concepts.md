# Key concepts {#key_concepts}

[TOC]

This page introduces the ideas you meet in every openCSMP program. Each section links to the classes that implement
them and to examples that use them.

# The model {#concept_model}

A simulation in openCSMP works on a csmp::Model: the geologic model of the region you simulate, discretised by an
unstructured mesh. The model is a template of the spatial dimension, `Model<2U>` or `Model<3U>` (and `Model<1U>`).
It owns

- the **mesh**: nodes (csmp::Node), elements (csmp::Element), and faces (csmp::Face) and interfaces (csmp::InterFace),
  which are lower-dimensional elements on boundaries and discontinuities;
- the **subdomains**: named parts of the model (see below);
- the **variables**: the material properties and the unknowns of the equations, stored on the mesh (see below).

A model is usually read from files. The examples start from models in the openCSMP **native binary format**, which
`Interfaces_Example` creates from the input meshes:

```cpp
Model<3U> model( "fault_boundary_test" );                           // reads the binary file set of that name
Model<3U> model( "fault_boundary_test", "my-variables.txt" );       // ... with the variables listed in a text file
```

Models can also be created from the meshes of other software through the @ref lib_interfaces "interfaces", for
instance ANSYS, Eclipse, gOcad/SKUA or Triangle.

Example: `BuildingACSMPModel_Example`.

# Finite elements and finite volumes on one mesh {#concept_fem_fvm}

openCSMP combines two numerical methods on the same mesh. The **finite-element method** (FEM) uses the elements and
their shape functions, and is used for instance for pressure and temperature diffusion and for mechanics. The
**finite-volume method** (FVM) uses volumes formed around each node from parts of the neighbouring elements, and is
used for transport, where conservation of mass matters. The combination is conservative both locally and globally.

Elements of several types can be mixed in one mesh: triangles and quadrilaterals in 2D, tetrahedra, pyramids, prisms and
hexahedra in 3D, line elements (for instance wells), all linear or quadratic. See @ref lib_integration_finite_elements
and @ref lib_integration_finite_volumes.

# Subdomains: regions, boundaries and split boundaries {#concept_subdomains}

Most of the time you do not work with individual elements but with named parts of the model:

- a csmp::Region is a set of elements, for instance a geological layer, a fault zone or the whole model, which is the
  region `"Model"`;
- a csmp::Boundary is a set of faces, for instance the top of the model, where a boundary condition is applied;
- a csmp::SplitBoundary is a surface across which the mesh is split, so that each side has its own nodes; it represents
  discontinuities such as faults and fractures.

They all derive from csmp::ModelSubDomain. The names come from the input mesh. Get them with
`model.Region( "LAYER_TOP" )`, `model.Boundary( "TOP" )` and so on.

Examples: `Region_Example`, `RegionProperties_Example`.

# Variables {#concept_variables}

Physical quantities such as porosity, permeability, pressure or temperature are **variables**. The **variables file**,
a text file read with the model, lists the variables a program uses, one per line: its name, notation, unit, type,
range and **placement**:

```
name                 MParameter  unit  index  min.       max.      place
porosity             PHI         X     1      1.00E-05   1.00E+00  element
tensor permeability  K           m2    3      1.00E-25   1.00E+00  element
fluid pressure       PF          Pa    1      -1.00E+09  1.00E+09  node
```

(the columns are separated by tabs; `X` stands for a dimensionless quantity)

After the placement, the optional columns `usage`, `explanation` and `reference` are read if the headline names
them, in this order. The file is read as a sequence of cells, and consecutive tabs and line breaks count as one
separator: a cell must therefore never be empty (write `none`), and no other column may follow.

- The **type** (column `index`) is 1 for a scalar (csmp::ScalarVariable), 2 for a vector (csmp::VectorVariable), 3 for
  a tensor (csmp::TensorVariable), and larger values for arrays of that size (csmp::ArrayVariable).
- The **placement** says where the values are stored: `node`, `element`, `face`, `interface`, `region`, `boundary`,
  `model`, or at integration points (for instance `element integration point`).

A variable is accessed through its key, a csmp::Index, which you get from the model's csmp::PropertyDatabase by name,
for instance `model.Database().StorageKey( "porosity" )`. Element and node objects then read and write the value for
that key. For whole subdomains, csmp::PropertyHandle is more convenient.

Examples: `CSMP_PhysicalVariables_Example`, `VariablesBasic_Example`, `VariableManagement_Example`.

# Variable sets {#concept_variable_sets}

Code that uses many variables, for instance a transport scheme, can take their keys from a **variable set** instead
of looking each one up by name. A variable set is a struct with one compile-time key csmp::INDEX<TYPE,PLACE> per
variable, so that the type and placement of each variable are known to the compiler:

```
#include "VariableSet_TracerTransfer.h"

const csmp::variables::VariableSet_TracerTransfer keys( model.Database() );  // throws if a variable is missing or differs
const double porosity = element.Read( keys.key_PHI );                         // member key_<notation>
```

A variable set is never written by hand. csmp::PropertyDatabase::WriteVariableSetToHeaderFile() writes its header
from a variable file, which is the single source of truth of the set:

- the member of a variable is `key_<notation>`: notations must be unique C++ identifiers, otherwise nothing is written;
- the members are grouped by the `explanation` column and commented with the name and unit of the variable;
- the constructor throws a csmp::Exception if the model lacks a variable of the set, or if its type, placement or
  (for arrays) length differs from the variable file;
- the header registers the names of its variables before `main` starts. csmp::PropertyDatabase::DeleteProperty() and
  csmp::Model::DeleteProperty() throw instead of deleting such a variable in every program that includes the header,
  because the keys of the set would then refer to a deleted variable, or to another one once the remaining variables
  have been renumbered.

The variable sets of the library are in `non-GIT-files/`, and their variable files in `tests/dataset/`:

| variable set                                     | variable file                                                  | used by |
|--------------------------------------------------|----------------------------------------------------------------|---------|
| `VariableSet_TracerTransfer`                     | `VariableSet_TracerTransfer-variables.txt`                     | csmp::ExplicitTransport, csmp::KurganovSinglePhase_Transport, generic transport scheme |
| `VariableSet_CO2GeoSequestration`                | `CO2-geo-sequestration-variables.txt`                          | two-phase flow functions, PVTX calculator |
| `VariableSet_TwoPhaseFlow`                       | `VariableSet_TwoPhaseFlow-variables.txt`                       | not used yet |
| `VariableSet_CO2GeoSequestrationFullMultiphysics`| `VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt`| not used yet |
| `VariableSet_TracerTransferParametricSpace`      | `VariableSet_TracerTransferParametricSpace-variables.txt`      | not used yet |

To change a set, edit its variable file and run the tests: `VariableSetHeaders_Test` (fundamentals suite) regenerates
every set, fails while a header differs from its variable file, and prints the command that copies the regenerated
header into `non-GIT-files/`. To add a set, add its variable file to `tests/dataset/` and a line to that test.

Example: `VariableManagement_Example` (steps 6 and 7).

# Computations on the model: visitors and interrelations {#concept_visitors}

Calculations that run over all nodes or elements of a model or subdomain, for instance an equation of state that
computes the fluid density from pressure and temperature, are written as a csmp::Visitor. An **interrelation**
computes one variable from others in the same way. The library contains many visitors and interrelations for
@ref lib_thmc "THMC processes" and @ref lib_eos "fluid properties".

Examples: `Visitor_Example`, and the building blocks in @ref ex_building_blocks.

# Solving equations {#concept_solving}

A partial differential equation is solved in three steps:

1. Its weak form is written as a sum of **PDE operators** (@ref lib_integration_pde_operators), integrals such as
   \f$\int \nabla N^T \lambda \nabla N \, dV\f$ for heat conduction. Each operator contributes to the matrix (left-hand
   side) or to the right-hand side of the linear system.
2. A csmp::PDE_Integrator assembles these operators over a region of the model, applies the boundary conditions and
   solves the linear system with a @ref lib_integration_solver "linear solver" (PETSc by default). Derived integrators
   step in time (csmp::TransientDiffusor) or iterate on non-linear equations.
3. The solution is stored as a variable of the model, typically on its nodes.

Boundary conditions are set as flags on the nodes of a boundary: fixed values (Dirichlet conditions) are applied to the
nodes, fluxes (Neumann conditions) are integrated over the faces of the boundary.

Examples: `SteadyStateHeatConduction_Example`, `AtmosphericPressureDiffusion_Example`, `PressureDiffusion_Example`.

# Output and visualisation {#concept_output}

Results are usually written as VTK files (`.vtu`) with csmp::VTU_Interface and viewed with
[ParaView](https://www.paraview.org). Each example writes its files to its own directory in the examples workspace
(see @ref openCSMP_examples). A model, including its variables, can also be saved in the native binary format and read again
later.

# Messages and errors: the ErrorHandler {#concept_errors}

openCSMP reports what happens during a run through one object, the csmp::ErrorHandler. There is only one in every
program (a singleton), and every class of the library sends its information, warnings and errors to it:

```cpp
#include "ErrorHandler.h"

ErrorHandler& csmp_error( ErrorHandler::Instance() );
csmp_error.Note( WARNING, "MyClass::MyMethod", "the time step was reduced to 1 s" );
```

The arguments of `Note()` are

1. the **type** of the message, one of `INFO`, `WARNING`, `ERROR` and `FATAL_ERROR` (see below),
2. the **origin**: the class and the method that sends the message, written as `"Class::Method"`. This is what lets
   you, or a developer, find the line of code that reported a problem,
3. the **message** itself. A second variant of `Note()` takes two message strings and joins them, which is convenient
   for adding a value or a file name, e.g. `csmp_error.Note( ERROR, "MyClass::Read", "cannot open file", file_name )`.

Use the ErrorHandler in your own classes in the same way: the messages of your code then appear in the same output and
the same log file as those of the library.

## The four types of message {#concept_message_types}

| Type          | Meaning                                                                       | What happens                                    |
|---------------|-------------------------------------------------------------------------------|-------------------------------------------------|
| `INFO`        | Information that may help you, e.g. how a model was set up                    | printed and logged; the run continues           |
| `WARNING`     | Something looks wrong, but may be harmless or intended                        | printed, counted and logged; the run continues  |
| `ERROR`       | Something went wrong and part of the computation may be incorrect             | printed, counted and logged; the run continues until too many errors have occurred (csmp::ErrorHandler::MaximumNumberOfErrors()) |
| `FATAL_ERROR` | The problem is so severe that there is no point in continuing                  | printed and logged, the log is written to `ErrorHandler.log`, then a csmp::Exception is thrown, which ends the run unless it is caught |

Do not ignore warnings and errors because the run went on: an `ERROR` means that results may be wrong.

## Typical output of openCSMP {#concept_typical_output}

Every message on the screen starts with its type, `INFO`, `WARNING`, `ERROR` or `FATAL_ERROR`, followed by the class
and the name of the method from which it originates, and then the text. For example, reading a mesh may print

```
WARNING: ANSYS_Interface::ReadMeshBinary: Element neighbor information was not read correctly
INFO: updateHaloElementConnectivity: lower-dimensional input mesh has no halo elements; no element-neighbor updates were made.
```

The class (`ANSYS_Interface`) and the method (`ReadMeshBinary`) tell you which part of openCSMP reported the message,
and where to look in its documentation; a global function, such as `updateHaloElementConnectivity`, appears without a
class.

When an error stops the run, a csmp::Exception is thrown. It carries the same three pieces of information, and its
`Out()` method prints them in the same order, with the explanation on a line of its own:

```
ERROR: ANSYS_Interface::ReadPlistBinary
could not read the element node lists ('plist') from the binary mesh file 'square1x1_quad_struct.dat': 480 value(s) of
4 bytes were expected at byte 4928, but only 18 could be read, because the end of the file was reached. ...
```

Catch exceptions around your program to print them before it ends:

```cpp
try {
    // ... build the model and run the simulation ...
}
catch ( const csmp::Exception& e ) {
    e.Out();                       // type, Class::Method, and the explanation
    return 1;
}
```

csmp::Exception::What() returns the explanation and csmp::Exception::Originator() the `"Class::Method"` part, if you
want to handle them yourself. In debug builds, an exception prints its content already when it is thrown.

How much is printed is set with csmp::ErrorHandler::ReportingLevel(), e.g. `csmp_error.ReportingLevel( SILENT )`
stops the screen output; the messages are still logged.

## The log file: tracing what happened {#concept_log_file}

The ErrorHandler keeps every message it receives and, when the program ends, writes them into the text file
`Runtime.log` in the working directory of the program (for `openCSMP-examples` this is the `example_inputs`
directory of the examples workspace, for the tests `build/tests_runtime`). The file is overwritten by the next run.

`Runtime.log` is a **chronological record** of the run: it lists every message in the order in which it arose, with
the time (to the millisecond) at which it was sent,

```
2026-12-10 10:42:16.204  WARNING: ANSYS_Interface::ReadMeshBinary: Element neighbor information was not read correctly
```

followed by all errors, all warnings and all information messages, sorted by their origin. Use it to trace a problem at run time: the warnings and errors that came before a failure, and the classes and
methods that sent them, usually show where things started to go wrong, even when the screen output has scrolled away.
If a run is stopped by a `FATAL_ERROR` or because too many errors occurred, the messages up to that point are written
to `ErrorHandler.log` in the same directory: an exception that is not caught ends the program before `Runtime.log`
can be written.

csmp::ErrorHandler::PrintInfos(), csmp::ErrorHandler::PrintWarnings() and csmp::ErrorHandler::PrintErrors() print the
messages of one type, sorted by their origin, at any time during a run.
