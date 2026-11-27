# In-vivo MRI of noradrenergic and dopaminergic nuclei predicts future cognition and Alzheimer’s disease progression

Analysis code accompanying the paper by Zhao et al.

## Scripts

Start with `run.sh`, which runs the analyses and their required dependencies. The individual analysis and helper scripts do not need to be launched separately. See [Scripts_details.docx](Scripts_details.docx) for script descriptions.

Install the software listed below and make `Rscript`, `python3`, and `matlab` available on your `PATH`. The required modified PLS bootstrap helper is included at `matlab/rri_boot_check.m`; retain this file in that location. Set `PLS_TOOLBOX_ROOT` to your installed McIntosh PLS toolbox directory. If using a separate R library, set `R_LIBS_USER`; set `FIGURE5_SEM_LIBRARY` to the library directory containing the required `lavaan` version. From the repository directory, replace the example paths below and run:

```bash
export PLS_TOOLBOX_ROOT="/path/to/pls_toolbox"
export FIGURE5_SEM_LIBRARY="/path/to/lavaan_0.7.2_library"

# Check the prepared input tables and software.
bash run.sh check --data "/path/to/prepared_data" --out "/path/to/output_directory"

# Run all analyses locally.
bash run.sh all --data "/path/to/prepared_data" --out "/path/to/output_directory" --mode local
```

To run one figure's analyses and required dependencies, replace `all` with `figure1`, `figure2`, `figure3`, `figure4`, or `figure5`. Summary CSV tables are saved in `<output_directory>/results/`. Keep the output directory outside the repository and separate from the input-data directory.

For your own data, prepare input tables with the filenames and column structure illustrated in `demo_data/`; [Scripts_details.docx](Scripts_details.docx) lists the inputs required for each analysis.

### Running the simulated example

Simulated input data are provided in `demo_data/`. The dataset contains 14 input tables for 90 participants and 270 MRI examinations, with 38 outcomes, 145 regions and 22 PET maps. After installing the dependencies and configuring the paths described above, run the following commands from the repository directory:

```bash
bash run.sh check --data "./demo_data" --out "../lc_snvta_demo_output"
bash run.sh all --data "./demo_data" --out "../lc_snvta_demo_output" --mode local
```

**Expected output:** Eleven summary CSV files covering the analyses for Figures 1–5 are saved in `../lc_snvta_demo_output/results/`. Detailed results, diagnostics and completion receipts are saved in `../lc_snvta_demo_output/private/internal/`. Output filenames are listed in [Scripts_details.docx](Scripts_details.docx).

**Expected runtime:** Approximately 15–30 minutes with comparable parallel computing resources. Runtime may vary depending on hardware and execution mode.


## Software

The analysis environment is:

- **Linux with Bash**; tested on Rocky Linux 9.7 with Bash 5.1.8.
- **R 4.4.1** with `data.table` 1.18.4, `lme4` 2.0.1, `lmerTest` 3.2.1, `mgcv` 1.9-1, `MASS` 7.3-60.2, `Matrix` 1.7-0, `digest` 0.6.39, `jsonlite` 2.0.0 and `reformulas` 0.4.4. Mediation additionally requires the study-validated **`lavaan` 0.7.2** library.
- **Python 3.9.21** with **NumPy 2.0.2**, **pandas 2.2.3**, and **SciPy 1.13.1**.
- **MATLAB R2019b Update 3** (9.7.0.1261785) with the **McIntosh PLS toolbox** for PLSC analyses. The toolbox source identity is recorded in each PLSC runtime receipt.

The analyses use CPU computation; SGE is needed for cluster execution.

### Installation

Download or clone this repository; install the listed R packages (using versioned source archives where needed), the pinned Python packages with `pip`, and licensed MATLAB plus the McIntosh PLS toolbox. Configure their paths as above. The scripts run directly without compilation. With dependencies already installed, `run.sh check` took 3.4 seconds. A fresh dependency installation and its typical duration were not tested.

### Expected installation time

The scripts themselves require no installation. Dependency setup time depends on the existing software environment.

### Testing notes

The simulated dataset was tested on Rocky Linux 9.7 using SGE with up to 48 parallel workers.

## Acknowledgements

`matlab/rri_boot_check.m` is adapted from the McIntosh Lab PLS toolbox; its license is included in `PLS_LICENSE.txt`.
