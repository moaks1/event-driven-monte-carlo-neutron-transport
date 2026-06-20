# Event-Driven Monte Carlo Neutron Transport

Analog event-driven Monte Carlo neutron transport with processed ENDF-style nuclear data, residual activation tracking, secondary-neutron production, radioactive decay-chain activity, and MF10 metastable product-state branching.

This project is a research/learning prototype for connecting neutron transport, nuclear reaction channel sampling, residual isotope production, and post-transport activity calculations.

## Overview

This code simulates neutron transport through homogeneous materials using an event-driven analog Monte Carlo approach. Neutrons are moved through a 2D square material region, collisions are sampled from macroscopic cross sections, reaction channels are chosen probabilistically, outgoing neutron energies are updated when data are available, secondary neutrons are created, and residual activation products are recorded.

The project is designed around processed ENDF-style `.npz` nuclear data files. The nuclear data files themselves are **not included** in this repository.

## Main Features

* Analog event-driven Monte Carlo neutron transport
* Material mixtures built from isotope composition files
* MF3-style reaction cross-section sampling
* MF4 angular scattering support for elastic reactions
* MF6 outgoing-neutron energy sampling for nonelastic reactions
* Secondary-neutron creation for neutron multiplication reactions
* Residual product tracking by isotope and MT reaction channel
* MF10 product-state production support
* Metastable branching, such as ground-state vs metastable residual products
* Activation inventory generation
* Radioactive decay-file lookup
* Direct activity curves from produced residual products
* Daughter-chain activity evolution
* Single-source and many-source neutron notebook workflows
* Output tables as pandas DataFrames and CSV files
* Basic trajectory and activity plotting utilities

## MF10 Metastable Production

This code includes support for MF10 product-state production cross sections.

In ordinary residual product tracking, a reaction such as:

```text
Mg-24(n,p)Na-24
```

would normally produce a single residual product label:

```text
Na-24
```

However, some ENDF evaluations provide MF10 data that split production into different product states, such as:

```text
Na-24
Na-24m
```

When MF10 data are available, the code samples the product state using the MF10 production cross sections at the incident neutron energy. This allows the transport history to distinguish between ground-state and metastable residual products.

For example, instead of always recording:

```text
residual_product = Na-24
```

the code can record:

```text
residual_product = Na-24
```

or

```text
residual_product = Na-24m
```

depending on the MF10 branching probability.

The transport history also records diagnostic product-state information, including:

```text
product_state
product_state_source
product_branch_probability
product_branch_total_xs
```

This makes the activation inventory more physically detailed when metastable product-state data are available.

## Repository Contents

Typical repository layout:

```text
event-driven-monte-carlo-neutron-transport/
    README.md
    LICENSE
    .gitignore
    requirements.txt

    MC_Neutron_Transport.ipynb
    MC_Neutron_Transport_Many_Source_Neutrons.ipynb

    nuclear_data.py
    transport.py
    mf4.py
    mf6.py
    decay_activity.py
    notebook_helpers.py

    materials/
        Steel.py
        Concrete.py

    data/
        neutron_npz/
        decay_npz/

    outputs/
```

The `data/` and `outputs/` folders should generally not be committed to GitHub.

## Important Note About Nuclear Data

This repository contains code only.

Processed neutron and decay data files are not included. Users must provide their own processed nuclear data files in the expected `.npz` format.

Expected local data folders:

```text
data/
    neutron_npz/
        n-026_Fe_056.npz
        n-008_O_016.npz
        ...

    decay_npz/
        dec-026_Fe_56.npz
        dec-011_Na_24.npz
        ...
```

The exact required isotope files depend on the material composition being simulated.

## Python Files

### `nuclear_data.py`

Handles nuclear-data utilities, including isotope labels, neutron data loading, decay-file lookup, MT reaction names, microscopic and macroscopic cross-section calculations, material reaction-list construction, reaction probability sampling, residual product identification, and MF10 metastable product-state branching.

### `transport.py`

Contains the event-driven neutron transport engine. It defines the neutron object, moves neutrons through the material box, samples free paths, schedules events, processes collisions, updates neutron energy and direction, creates secondary neutrons, and records transport history rows.

### `mf4.py`

Handles MF4 angular distributions and elastic scattering kinematics. MF4 data are used to sample scattering angles and update neutron direction and energy for elastic collisions.

### `mf6.py`

Handles MF6 outgoing-neutron energy distributions. MF6 data are used to sample outgoing neutron energies for nonelastic reactions and neutron multiplication reactions when available.

### `decay_activity.py`

Analyzes residual products after transport. It builds activation inventories, checks decay files, reads half-lives and decay modes, computes direct activity, and evolves daughter-chain activity.

### `notebook_helpers.py`

Contains helper functions used by the notebooks for loading materials, running single-source and many-source simulations, plotting trajectories, plotting activity curves, saving outputs, and displaying diagnostics.

## Notebooks

### `MC_Neutron_Transport.ipynb`

Single-source neutron workflow.

This notebook launches one source neutron and tracks that neutron plus any secondary neutrons created during reactions. It is the best notebook to use first for debugging and understanding the transport logic.

### `MC_Neutron_Transport_Many_Source_Neutrons.ipynb`

Many-source neutron workflow.

This notebook launches many independent source neutron histories and combines their transport histories. It is better for generating larger activation statistics, but it takes longer to run.

## Installation

Create a Python environment and install the required packages:

```bash
pip install -r requirements.txt
```

A minimal `requirements.txt` should include:

```text
numpy
pandas
matplotlib
scipy
jupyter
```

## Quick Start

Clone the repository:

```bash
git clone https://github.com/moaks1/event-driven-monte-carlo-neutron-transport.git
cd event-driven-monte-carlo-neutron-transport
```

Create the local data folders:

```bash
mkdir -p data/neutron_npz
mkdir -p data/decay_npz
mkdir -p outputs
```

Place your processed neutron `.npz` files in:

```text
data/neutron_npz/
```

Place your processed decay `.npz` files in:

```text
data/decay_npz/
```

Place material files in:

```text
materials/
```

Then open Jupyter:

```bash
jupyter lab
```

Start with:

```text
MC_Neutron_Transport.ipynb
```

After the single-neutron notebook works, try:

```text
MC_Neutron_Transport_Many_Source_Neutrons.ipynb
```

## Basic User Controls

Typical notebook settings include:

```python
MATERIAL_NAME = "Steel"
INITIAL_ENERGY_EV = 14.0e6
BOX_SIZE_M = 5.0
RANDOM_SEED = 1
```

For the single-source notebook:

```python
MAX_EVENTS = 500
MAX_NEUTRONS = 50
```

For the many-source notebook:

```python
N_SOURCE_NEUTRONS = 100
MAX_EVENTS_PER_SOURCE = 5000
MAX_NEUTRONS_PER_SOURCE = 500
```

For testing, start small:

```python
N_SOURCE_NEUTRONS = 3
MAX_EVENTS_PER_SOURCE = 200
MAX_NEUTRONS_PER_SOURCE = 50
```

Then increase the values gradually.

## Main Outputs

The notebooks generate transport, activation, and activity outputs.

Important DataFrames include:

```text
hist_df
products_df
activation_df_with_decay
direct_activity_df
chain_activity_df
```

Typical saved files include:

```text
outputs/transport_history.csv
outputs/residual_products.csv
outputs/activation_products_with_decay.csv
outputs/activity_chain.csv
```

For many-source runs:

```text
outputs/transport_history_many_source.csv
outputs/residual_products_many_source.csv
outputs/activation_products_with_decay_many_source.csv
outputs/activity_chain_many_source.csv
```

## Transport History Columns

The main transport history includes columns such as:

```text
source_id
neutron_id
generation
parent_id
t
x
y
energy_eV
event
mt
reaction_name
target_isotope
residual_product
residual_product_Z
residual_product_A
product_state
product_state_source
product_branch_probability
incoming_energy_eV
outgoing_energy_eV
energy_update_source
mean_free_path_m
```

These columns allow the user to inspect individual transport events, reaction channels, secondary-neutron creation, and residual product formation.

## Example Events

Transport events may include:

```text
start
scatter-like
neutron multiplication
absorbed
escaped
created secondary
no open reactions
```

## Activity Calculations

The code can compute direct activity from residual products and daughter-chain activity from decay evolution.

Activity is reported in:

```text
Bq
Ci
```

Small runs may produce few or no radioactive residual products. Larger many-source runs generally give better activation statistics.

## Current Limitations

This project is a research prototype, not a production radiation transport code.

Important simplifications include:

* Geometry is a 2D square box
* Material is homogeneous
* Transport is analog, not variance-reduced
* Charged-particle transport is not modeled
* Gamma transport is not modeled
* Nuclear data must already be processed into the expected `.npz` format
* Thermal scattering treatment is not included
* Doppler broadening is not included
* Small Monte Carlo runs can have large statistical noise
* Activity results need external scaling if the user wants absolute source-yield normalization

## Possible Future Improvements

Potential extensions include:

* Variance reduction with particle weights
* Weight windows, splitting, and Russian roulette
* More complete geometry support
* 3D transport
* Photon/gamma transport
* Charged-particle transport
* Better treatment of material self-shielding
* Source spectrum sampling
* Lethargy-averaged multigroup reaction handling
* More complete ENDF law support
* Automated tests using small synthetic nuclear-data files

## License

This project is released under the MIT License.

## Author

Mathew Oaks

## Project Status

Active research/learning prototype.

The purpose of this repository is to demonstrate the connection between Monte Carlo neutron transport, ENDF-style reaction sampling, residual isotope production, MF10 metastable branching, and radioactive activity tracking.
