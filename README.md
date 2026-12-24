<h1 align="center">SNEmcee</h1>

<div align="center">
  <img src="https://img.shields.io/badge/Python-3-3776AB" alt="Python">
  <img src="https://img.shields.io/badge/Method-MCMC-397B57" alt="Method">
  <img src="https://img.shields.io/badge/Models-SNEC-3776AB" alt="Models">
</div>

<div align="center">
  SNEmcee is a Python tool that uses Markov Chain Monte Carlo (MCMC) to fit numerical progenitor and explosion models to Type IIP supernova light curves and velocities.
</div>

## Example results

<div align="center">
  <img src="images/SN2020bij_example.png" width="800" alt="SNEmcee fits to SN 2020bij">
</div>

<div align="center">
  <em>SNEmcee fits to the bolometric light curve of SN 2020bij with (left) and without (right) CSM interaction, from <a href="https://doi.org/10.3847/1538-4357/ae8772">Mohsen-Tanev et al. (2026)</a>.</em>
</div>

<div align="center">
  <sub>Source: SN 2020bij and a Possible Slow-rise High-velocity Subclass of Type IIP Supernovae, The Astrophysical Journal (2026).
  <a href="https://doi.org/10.3847/1538-4357/ae8772">DOI</a> |
  <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>.</sub>
</div>

## Contents
- [Installation](#installation)
- [Dependencies](#dependencies)
- [Input supernova data](#input-supernova-data)
- [SNEC model grid](#snec-model-grid)
- [Fitting parameters](#fitting-parameters)
- [Running SNEmcee](#running-snemcee)
- [CSM fitting options](#csm-fitting-options)
- [SNEmcee outputs](#snemcee-outputs)
- [Running script for comparison plots](#running-script-for-comparison-plots)
- [Plotting outputs](#plotting-outputs)
- [Citation](#citation)

## Installation

Clone the SNEmcee repository:

```bash
git clone https://github.com/sondosmohsen/SNemcee.git
cd SNemcee
```

## Dependencies
SNEmcee requires the following Python libraries:

`corner`, `emcee`, `pandas`, `numpy`, `scipy`, `matplotlib`

Install the required dependencies using:

```bash
pip install -r requirements.txt
```

## Input supernova data

Supernova data files (observations) should be stored in the `SN_data` directory, with the following names:

- `<SN_name>_veloc` - Fe II 5169 velocity measurements (km/s).
- `<SN_name>_mag` - Multi-band photometric measurements.
- `<SN_name>_lum` - Bolometric luminosity measurements (erg/s).

**Velocity uncertainties:** Users must provide velocity uncertainties
(in km/s) in the `absorption_std_velocity` (or `dveloc`) column of the
velocity data file. All Fe II 5169 velocity uncertainties must be finite
and strictly positive. SNEmcee does not assign default uncertainties.
If uncertainties are unavailable, users must adopt their own uncertainty
estimates (e.g., 10% of the measured velocity) and include them in the
input file. Missing or invalid uncertainties will raise an error.

See the example files for SN2020bij in `SN_data` for the expected file formats.

In addition, the file `distances.csv` should be stored in `SN_data` and contain the following columns:

- `SN_name` - Supernova name.
- `distance` - Distance in Mpc.
- `distance_err` - Distance uncertainty in Mpc.

### Example directory structure

```text
SN_data/
├── distances.csv
├── SN2020bij_lum
├── SN2020bij_mag
└── SN2020bij_veloc
```

## SNEC model grid

SNEmcee uses a pre-computed six-dimensional grid of 2,400 hydrodynamical explosion models calculated with SNEC, using KEPLER red supergiant progenitors with and without circumstellar material (CSM).

The grid includes 240 models without CSM and 2,160 models with CSM.

### Download and extraction

[**Download the SNEC model grid (2,400 models)**](https://doi.org/10.5281/zenodo.25532266)

Place the downloaded archive in the main SNEmcee directory and extract it using:

```bash
tar -xf SNEC_models.tar.gz
```

The result should be the directory `SNEmcee/SNEC_models`, which contains 2,400 subdirectories with names like:

```text
M9.0_Ni0.001_E0.1_Mix2.0_R1000_K10
```

Each model subdirectory contains the predicted bolometric light curve, multi-band magnitudes, Fe II 5169 velocities, and effective temperature evolution.

## Fitting parameters

SNEmcee fits eight parameters: six parameters defining the SNEC model grid and two additional fitting parameters (`S` and `t`).

| Parameter | Description | Grid values | Units |
| --- | --- | --- | --- |
| `Mzams` | Progenitor ZAMS mass | 9, 10, 11, 13, 15, 17 | Solar masses |
| `Ni` | Nickel-56 mass | 0.001, 0.02, 0.07, 0.12 | Solar masses |
| `E` | Explosion energy | 0.1, 0.3, 0.5, 0.9, 1.3, 1.7 | 10<sup>51</sup> erg |
| `R` | CSM thickness | 0, 500, 1000, 2000 | Solar radii |
| `K` | CSM density parameter | 0, 10, 30, 60 | 10<sup>17</sup> g/cm |
| `Mix` | Nickel-56 mixing | 2, 8 | Solar masses |
| `S` | Luminosity scaling factor | - | Dimensionless |
| `t` | Explosion time shift | - | Days |

The parameter `R` in the code represents the CSM thickness (the outer CSM radius minus the progenitor radius).

The grid excludes models with progenitor ZAMS masses greater than 11 solar masses and explosion energies below 0.5 × 10<sup>51</sup> erg.

The scaling factor `S` accounts for uncertainties in the distance estimate, and `t` accounts for uncertainties in the assumed explosion time. Explosion-time shifts that place any observed detection before the explosion are rejected.

SNEmcee interpolates between the discrete grid points to continuously explore the parameter space.

For fits without CSM, `R` and `K` are fixed to zero.

## Running SNEmcee

To run SNEmcee on your SN of choice, use the following command:

```bash
python3 run_mcmc_snec_for_all_SNe.py \
    -S <SN name> \
    -t <fitting_type> \
    -s <number of steps> \
    -b <burn-in steps> \
    -w <number of walkers> \
    -o <output directory> \
    -c <csm> \
    -n <normalization> \
    -l <luminosity threshold> \
    -p <nonuniform priors>
```

### Command-line arguments

| Argument | Description | Options | Default |
| --- | --- | --- | --- |
| `-S` | SN name | e.g., `SN2020bij` | Required |
| `-t` | Fitting type | `lum`, `veloc`, `mag`, `lum-veloc`, `mag-veloc`, `lum-mag`, `lum-veloc-mag` | `lum` |
| `-s` | Number of steps | Positive integer | `500` |
| `-b` | Burn-in steps | Non-negative integer smaller than the number of steps | `300` |
| `-w` | Number of walkers | Integer | `30` |
| `-o` | Output directory name | Directory name | `output_<current time>` |
| `-c` | CSM fitting mode | `with`, `without`, `twostep`, `twostep-carryover` | `with` |
| `-n` | Normalization | `True`, `False` | `False` |
| `-l` | Luminosity threshold | `True`, `False` | `False` |
| `-p` | Nonuniform priors | `True` to enable a Gaussian prior on `S`; `False` or omit to disable | `None` |

When normalization is enabled, each log-likelihood contribution is divided by the number of data points used in the corresponding dataset, or in each photometric filter for magnitude fits.

The temperature threshold (10<sup>3.5</sup> K) is always applied to velocity and magnitude fits, and is optionally applied to bolometric luminosity fits using the `-l` argument.

### Example MCMC run

To fit the bolometric light curve and Fe II 5169 velocities of SN2020bij with CSM, using 1,000 steps, 400 burn-in steps and 50 walkers, run:

```bash
python3 run_mcmc_snec_for_all_SNe.py \
    -S SN2020bij \
    -t lum-veloc \
    -s 1000 \
    -b 400 \
    -w 50 \
    -o example \
    -c with
```

## CSM fitting options

SNEmcee supports four CSM fitting modes, specified using the `-c` argument:

### With CSM (`with`)

All eight parameters are fitted simultaneously, including the CSM parameters `R` and `K`.

### Without CSM (`without`)

Only six parameters are fitted, with `R` and `K` fixed to zero.

### Two-step fitting (`twostep`)

The fitting is performed in two stages. In the first stage, the models are fitted without CSM. In the second stage, CSM is included, using the final walker positions from the first stage as initial guesses for the six non-CSM parameters. The CSM parameters are initialized randomly within their allowed ranges. The same prior distributions are used in both fitting stages.

### Two-step fitting with prior carryover (`twostep-carryover`)

Similar to `twostep`, but the posterior distributions of the six non-CSM parameters obtained after burn-in in the first stage are approximated by degree-12 polynomial functions and used as priors in the second stage.

**Note:** For both two-stage fitting modes, the final sampler contains only the results of the second stage. The specified number of MCMC steps is applied to each stage separately.

## SNEmcee outputs

Output files will be stored in:

```text
mcmc_results/<output directory>/<number of steps>step/<SN_name>_<fitting_type>_csm-<csm>_normalized<normalization>_TreshLum<luminosity_threshold>/
```

Output files will include:

### `flat_sampler.csv`

MCMC sampler output table - a 2D table, where columns are the parameters, and rows are stored in walker-major order (all steps of each walker consecutively), including burn-in steps.

The columns are ordered as follows:

```text
Mzams, Ni, E, R, K, Mix, S, t
```

The file does not contain column headers.

For fits without CSM, `R` and `K` are set to zero.

For two-stage fits, only the samples from the second stage are saved.

### `final_results.csv`

Summary statistics for each parameter calculated from all walkers and all MCMC steps after discarding burn-in: mean and lower and upper uncertainties derived from the 16th and 84th percentiles.

### `run_parameters.csv`

Record of the input arguments and fitting settings used in that run, including parameter bounds, fitting type, fitting mode, fitting stage, priors, and the `chain_order` field, which specifies the storage order of the MCMC samples.

The file also records the Git commit, whether the local repository contains uncommitted changes, and SHA-256 checksums of the core code files and relevant input data files.

For two-stage fits, `run_parameters_stage1.csv` records the first-stage settings and priors, while `run_parameters.csv` records the second-stage settings and priors.

### `log_posteriors.csv`

Log-posterior values from the MCMC sampler, including burn-in steps, stored in the same walker-major order as `flat_sampler.csv`.

Each row corresponds to the same sample in `flat_sampler.csv`. Non-finite values are retained to preserve row alignment.

For two-stage fits, only the values from the second stage are saved.

For `twostep-carryover` fits, figures showing the first-stage parameter distributions and their polynomial approximations are also saved.

## Running script for comparison plots

After running `run_mcmc_snec_for_all_SNe.py`, you can use `plot_snec_fits_wrapper.py` to plot paper-ready figures - for example, to compare the effect of different likelihood functions (different fitting schemes), or the inclusion of CSM, on the posterior distributions:

```bash
python3 plot_snec_fits_wrapper.py \
    -S <SN name> \
    -s <number of steps> \
    -f <figure_type> \
    -o <output directory> \
    -t <fitting type> \
    -c <csm> \
    -n <normalization> \
    -l <luminosity threshold>
```

### Command-line arguments

| Argument | Description | Options | Default |
| --- | --- | --- | --- |
| `-S` | SN name | e.g., `SN2020bij` | Required |
| `-s` | Number of steps | Positive integer | `500` |
| `-f` | Figure type | `lum`, `veloc`, `mag` (or any combination separated by `-`), `corner`, `walkers`, or comparison plots listed below | `lum` |
| `-o` | MCMC output directory name | Directory name of an existing MCMC run | `output_<current time>` |
| `-t` | Fitting type | `lum`, `veloc`, `mag`, `lum-veloc`, `mag-veloc`, `lum-mag`, `lum-veloc-mag` | `lum` |
| `-c` | CSM fitting mode | `with`, `without`, `twostep`, `twostep-carryover` | `without` |
| `-n` | Normalization | `True`, `False` | `False` |
| `-l` | Luminosity threshold | `True`, `False` | `False` |

The SN name must be provided, and the number of steps must be a positive integer. Boolean arguments accept `True` or `False` (case-insensitive). Invalid arguments, fitting types, CSM fitting modes, and figure types are rejected before plotting.

### Figure types

| Figure type | Description |
| --- | --- |
| `lum` | Bolometric light curve fit |
| `veloc` | Fe II 5169 velocity fit |
| `mag` | Multi-band magnitude fits |
| `corner` | Corner plot of the posterior distributions for a single MCMC fit, using the selected fitting type (`-t`) and CSM fitting mode (`-c`) |
| `walkers` | Chain plots for each parameter |

### Comparison plots

| Figure type | Required MCMC fits | Relevant fitting arguments | Output figures |
| --- | --- | --- | --- |
| `csm_comparison` | Two fits: with and without CSM | `-t`, `-n`, `-l` | Bolometric light curve comparison and overlaid corner plot |
| `lum-mag-veloc_comparison` | Two fits: `lum-veloc` and `mag-veloc` | `-c`, `-n`, `-l` | Bolometric light curve, magnitude and velocity comparisons, and overlaid corner plot |
| `lum-mag-veloc-Tthresh_comparison` | Four fits: `lum-veloc` and `mag-veloc`, each with and without the luminosity threshold | `-c`, `-n` | Bolometric light curve, magnitude and velocity comparisons |
| `lum-veloc-normalized_comparison` | Three fits: `lum` without normalization, `lum-veloc` without normalization, and `lum-veloc` with normalization | `-c`, `-l` | Bolometric light curve and velocity comparisons, and overlaid corner plot |
| `lum-veloc-twostep_comparison` | Three `lum-veloc` fits: one-step with CSM, two-step without prior carryover, and two-step with prior carryover | `-n`, `-l` | Bolometric light curve and velocity comparisons, and overlaid corner plot |
| `martinez_comparison` | Two `lum-veloc` fits: with and without CSM | `-n`, `-l` | Bolometric light curve and velocity comparisons with Martinez et al. (2020) |
| `martinez_single_comparison` | One `lum-veloc` fit with the selected CSM fitting mode | `-c`, `-n`, `-l` | Bolometric light curve and velocity comparisons with Martinez et al. (2020) |

All comparison plots require the SN name (`-S`), number of steps (`-s`), and the output directory name (`-o`) of the existing MCMC runs. The comparison type determines which fitting configurations are compared.

The fitting settings should match those used in the original MCMC run.

The required MCMC runs must be completed before generating comparison plots. Burn-in steps are removed separately for each walker before generating posterior distributions and model fit plots. Both walker-major and step-major storage orders are supported, provided that the correct `chain_order` is specified in `run_parameters.csv`.

The `martinez_comparison` option compares SNEmcee fits with and without CSM to the results of Martinez et al. (2020).

The `martinez_single_comparison` option compares a single SNEmcee fit, using the selected CSM fitting mode, to the results of Martinez et al. (2020).

Both options require additional model files from Martinez et al. (2020) and support the selected normalization and luminosity threshold settings.

### Example plotting command

```bash
python3 plot_snec_fits_wrapper.py \
    -S SN2020bij \
    -s 1000 \
    -f lum-veloc \
    -o example \
    -t lum-veloc \
    -c with
```

### Example corner plots

To generate a corner plot for a single MCMC fit with CSM:

```bash
python3 plot_snec_fits_wrapper.py \
    -S SN2020bij \
    -s 1000 \
    -f corner \
    -o example \
    -t lum-veloc \
    -c with \
    -n False \
    -l False
```

To generate a corner plot for a single fit without CSM, use the same command with `-c without`.

To compare the fits with and without CSM:

```bash
python3 plot_snec_fits_wrapper.py \
    -S SN2020bij \
    -s 1000 \
    -f csm_comparison \
    -o example \
    -t lum-veloc \
    -n False \
    -l False
```

The comparison generates both light curve comparison figures and an overlaid corner plot. Both MCMC fits must already exist in the same output directory, with matching step counts, fitting types, normalization and luminosity threshold settings.

## Plotting outputs

Output files will be stored in:

```text
figures/<output directory>/<number of steps>step/
```

All plots, including the Martinez comparison plots, are stored in the corresponding step directory.

Figure filenames include the SN name and the relevant fitting settings, such as fitting type, CSM fitting mode, normalization, and luminosity threshold, to prevent overwriting figures generated with different settings.

Regenerating a figure with the same settings replaces the existing figure.

Output files will include summary figures, depending on the selected figure type:

- Fits of models to the input observation data for that SN.
- Comparison of model fits for each run-type compared, including the input observation data for that SN.
- Corner plot of posterior distributions for each parameter, with a legend identifying the CSM fitting mode.
- Comparison corner plot with the posterior distributions for each run type overlaid on one another, using common parameter ranges and equal total weights for each posterior distribution, regardless of the number of samples.
- Chain plots for each parameter, with the burn-in region indicated. The plots are saved in a separate `<model_name>_walkers/` subdirectory within the corresponding step directory.

The dashed lines in the one-dimensional posterior histograms indicate the 16th and 84th percentiles, consistent with the uncertainties reported in `final_results.csv`.

For fits without CSM, the parameters `R` and `K` are fixed to zero. In corner plots, these parameters are shown as vertical lines at zero in the diagonal panels. Their two-dimensional posterior contours are omitted to avoid displaying artificial parameter uncertainties caused by histogram binning and smoothing. The posterior distributions of the free parameters remain unchanged.

For example, the walker plots for a `lum-veloc` fit of SN2020bij without CSM are stored in:

```text
figures/example/1000step/
└── SN2020bij_lum-veloc_csm-without_normalizedFalse_TreshLumFalse_walkers/
    ├── Mzams.pdf
    ├── Ni.pdf
    ├── E.pdf
    ├── R.pdf
    ├── K.pdf
    ├── Mix.pdf
    ├── S.pdf
    └── t.pdf
```

Separate subdirectories prevent walker plots from different fitting runs from overwriting one another.

### Log-likelihoods

The `log_likelihoods.txt` file is saved in the corresponding step directory and contains the following columns:

| Column | Description |
| --- | --- |
| `model_name` | Model identifier, including the fitting settings |
| `fit_type` | Data type used to evaluate the log-likelihood (`lum`, `mag`, or `veloc`) |
| `log_likelihood` | Mean log-likelihood of the posterior samples selected for plotting (SNEmcee), or log-likelihood evaluated at the published best-fit parameters (Martinez) |

Log-likelihoods can also be evaluated for data types that were not included in the original MCMC fit.

The log-likelihoods are evaluated using the normalization and temperature threshold settings associated with each fitting run.

Each combination of `model_name` and `fit_type` is stored only once. Regenerating a plot updates the corresponding log-likelihood without overwriting results for other models or data types.

Log-likelihoods evaluated using the parameters of Martinez et al. (2020) within the SNEC model grid are stored separately in:

```text
figures/martinez/log_likelihoods.txt
```

The Martinez model identifiers include the normalization and luminosity threshold settings.

The plotting log-likelihoods are distinct from the individual MCMC log-posterior values stored in `log_posteriors.csv`.

## Citation

If you use SNEmcee in your research, please cite our accompanying paper:

Mohsen-Tanev, S., Shitrit, N., Bracha, S., & Arcavi, I.

**SNEmcee: MCMC Fitting of Numerical Massive-Star Evolution and Explosion Models to Type IIP Supernova Light Curves and Velocities.**

If you use the SNEC model grid, please also cite the dataset:

[**SNEmcee model grid (Version 1.0.0)**](https://doi.org/10.5281/zenodo.25532266)
