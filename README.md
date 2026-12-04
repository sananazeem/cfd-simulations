# CFD Simulations

CFD Simulations is a collection of computational fluid dynamics project files, numerical analysis tools, structural research papers, and finite element test suites.

## Project Structure

- `CD nozzle.wbpj` & `CD nozzle_files/`: ANSYS project and files for Convergent-Divergent nozzle CFD simulations.
- `CFD pipe thermal.wbpj` & `CFD pipe thermal_files/`: ANSYS project and files analyzing thermal fluid flow in pipes.
- `Thin Walled Structures Research Paper.wbpj` & `Thin Walled Structures Research Paper_files/`: ANSYS project files for thin-walled structures research.
- `NumericalSolver.m`: MATLAB script providing interactive root-finding methods (Newton, Secant, Bisection, Fixed-Point, False-Position).
- `ccx_2.10_tests/`: Test input decks and reference outputs for CalculiX (CCX 2.10).
- `Handout_4.3_Laminar_WithNotes.pdf` & `Handout_4.3_Laminar_WithoutNotes.pdf`: Informational/educational handouts regarding laminar flow.

## Tech Stack

- **Languages:** MATLAB, Python/Fortran-based input decks (`.inp`), Workbench Journal (`.wbjn`)
- **CAE / Simulation Tools:** ANSYS (Fluent, DesignModeler, Mechanical), CalculiX (`ccx`)

## Getting Started

1. **ANSYS Simulations:** Open `.wbpj` project files using ANSYS Workbench to inspect geometries, mesh setups, and Fluent/Mechanical solution states.
2. **Numerical Analysis:** Run `NumericalSolver.m` inside MATLAB to execute interactive root-finding solvers.
3. **CalculiX Tests:** Execute test inputs using the CalculiX solver:
   ```bash
   ccx -i ccx_2.10_tests/achtel2.inp
   ```

## Notes

- Generated binary data, large result files (`.rst`), HDF5 cas/dat files (`.h5`), and compressed caches are excluded from version control via `.gitignore`.
