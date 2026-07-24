# Forbidden Reflection (forbden)

## TL;DR
Compile the code using `make` and run the executable. The program reads its configuration from `input_var.txt`, which is expected to be in the working directory when executed.

```bash
# Compile the code
make

# Copy the input file to the root (if not already there)
cp src/input_var.txt .

# Run the program
./build/forbden
```

## Inputs

The program requires an `input_var.txt` file containing a Fortran namelist `&input_vars` with the following configuration:

* `intensity_only` (Logical): 
  - `.True.` to calculate the intensity directly in reciprocal space.
  - `.False.` to calculate the density in real space and then the intensity.
* `parallel` (Logical): Enable OpenMP parallelization for heavy loops.
* `plot_charge_density` (Logical): Flag to output/plot charge density.
* `sigma` (Real): Smearing parameter (e.g., 0.1).
* **File paths**: Paths to the required NetCDF files (absolute paths are recommended):
  * `gstore_file`: Path to the GSTORE file containing q-points, matrix elements, and symmetries.
  * `wfk_file`: Path to the WFK file containing wavefunction coefficients.
  * `eig_file`: Path to the EIG file containing electron energies.
  * `den_file`: Path to the DEN file containing charge density (used for validation).

> [!WARNING]
> Ensure the NetCDF file paths provided in `input_var.txt` are valid and the files are accessible, otherwise the program will crash on startup.

## Outputs

Depending on the `intensity_only` flag, the code will output:

1. **Intensities (Text File)**: 
   - Named `int_direct_n{band}_d{sigma}` or `int_fromden_n{band}_d{sigma}`.
   - Contains tabulated data for Temperatures, Structure Factor (Real and Imaginary parts), absolute Intensities, and Normalized Intensities.
2. **Charge Density (NetCDF)**: 
   - If `intensity_only=.False.`, the program calculates and saves the total charge density to `rho_tot_n{band}_d{sigma}.nc`.

It will also print useful timing metrics, validation checks, and normalization summaries to standard output.

## Important Notes & Parameters

- **Caching Real-Space Wavefunctions**: When running with `intensity_only = .False.`, the code needs the real-space wavefunction. Building this from the reciprocal space (`WF_recip`) is computationally expensive. The program looks for a cached file `WF_real_n{band}.nc`. If it doesn't exist, it will compute and can take a considerable amount of memory and time.
- **Parallel Execution**: Due to heavy nested loops over k-points, q-points, and bands, it is highly recommended to set `parallel = .True.` in `input_var.txt` and define your OpenMP threads (e.g., `export OMP_NUM_THREADS=8`) before executing.
- **Charge Density Validation**: If `intensity_only = .False.`, the program compares the calculated baseline charge density `rho` against the one provided in `den_file`. If the maximum difference exceeds a threshold, the program stops execution as a safety check to ensure consistency.
