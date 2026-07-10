# Event-Driven Monte Carlo Neutron Transport

Analog event-driven Monte Carlo neutron transport with processed ENDF-style nuclear data, residual activation tracking, secondary-neutron production, radioactive decay-chain activity, and MF10 metastable product-state branching.

This is the non-kernel analog version of the neutron-transport workflow. It keeps the runtime reaction-list path and does not build or use precomputed transport kernels, but its notebook setup now matches the Kernel-based repo: one main notebook controls single-source or many-source runs, material files live under `materials/`, and generated tables/plots are written under `outputs/`.

## What This Code Is

This is an event-driven analog Monte Carlo transport code:

```text
source neutron
sample next free path
move to collision or boundary
sample reaction channel
update neutron state or absorb it
create secondary neutrons when needed
record event history
repeat until histories end
```

Unlike the Kernel-based code, this version builds reaction probabilities during transport from the loaded material data instead of using a precomputed material transport kernel.

## Main Features

* Analog event-driven Monte Carlo neutron transport
* Single-source and many-source neutron modes in one notebook
* Optional many-source process workers with `N_WORKERS`
* Homogeneous 2D square material geometry
* Material composition from Python material files in `materials/`
* Processed ENDF-style neutron and decay `.npz` data
* MF3-style cross-section driven reaction probabilities
* Free-path sampling from total macroscopic cross section
* MF4 elastic angular scattering support
* MF6 outgoing-neutron energy sampling for nonelastic reactions
* Secondary-neutron creation for multiplication reactions
* Residual/transmutation product tracking
* MF10 product-state and metastable branch sampling
* Transport diagnostics and activation product tables
* Direct residual-product activity curves
* Daughter-chain activity from matrix-exponential decay-network evolution
* CSV outputs and PNG plots written under `outputs/`

## Repository Layout

```text
Event_Driven_MC_NT/
    README.md
    LICENSE
    requirements.txt

    MC_Neutron_Transport.ipynb
    MC_Neutron_Transport_Many_Source_Neutrons.ipynb  # compatibility note; use the main notebook

    nuclear_data.py
    transport.py
    mf4.py
    mf6.py
    decay_activity.py
    notebook_helpers.py

    materials/
        Steel.py
        Concrete.py
        O-16.py

    data/
        neutron_npz/
        decay_npz/

    outputs/
        transport_history.csv
        residual_products.csv
        activation_products_with_decay.csv
        activity_chain.csv
        neutron_traj.png
        total_activity.png
        isotope_activities.png
```

The processed nuclear data files are not included in this repository. Generated outputs can be large and should usually be treated as local artifacts.

## Nuclear Data

This repository contains code, not the processed nuclear-data library.

The notebook expects processed neutron and decay data in `.npz` form. The default portable layout is:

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

The notebook also has a single `DATA_DIR` setting near the top, so you can point both `XS_DIR` and `DECAY_DIR` at an external processed-data library. The exact isotope files required depend on the material composition and reaction products encountered during transport.

## Main Notebook

Use:

```text
MC_Neutron_Transport.ipynb
```

The notebook contains the full workflow:

```text
folder setup
user controls
material loading
initial reaction preview
single-source or many-source transport
transport diagnostics
trajectory plot
residual product summary
decay status lookup
direct and chain activity calculation
activity plots
CSV output saving
```

Single-source and many-source runs are controlled by:

```python
TRANSPORT_MODE = "single"  # "single" or "many"
```

For single-source mode:

```python
MAX_EVENTS = 500
MAX_NEUTRONS = 50
START_X = 0.0
START_Y = 0.0
START_DIRECTION = None
```

For many-source mode:

```python
N_SOURCE_NEUTRONS = 100
N_WORKERS = 1              # Serial. Use an integer > 1 for process workers, or "auto".
MAX_EVENTS_PER_SOURCE = 500
MAX_NEUTRONS_PER_SOURCE = 50
MAX_TRAJECTORY_PATHS = 80
```

For early testing, keep many-source values small. Large many-source runs can produce large transport-history CSV files. `N_WORKERS = 1` keeps the run serial. Larger integer values split independent source-neutron histories across worker processes.

`MC_Neutron_Transport_Many_Source_Neutrons.ipynb` is kept only as a compatibility note. The many-source workflow now lives in the main notebook.

## Materials Folder

Material files live in:

```text
materials/
```

Choose a material in the notebook with:

```python
MATERIAL_NAME = "Steel"
```

The notebook first looks for `materials/<MATERIAL_NAME>.py` and then falls back to `<MATERIAL_NAME>.py` in the repository root for older checkouts.

## Installation

Create a Python environment and install the required packages:

```bash
pip install -r requirements.txt
```

A minimal environment should include:

```text
numpy
pandas
matplotlib
scipy
jupyter
```

## Quick Start

Create the local folders if needed:

```bash
mkdir -p data/neutron_npz
mkdir -p data/decay_npz
mkdir -p materials
mkdir -p outputs
```

Place processed neutron `.npz` files in `data/neutron_npz/`, processed decay `.npz` files in `data/decay_npz/`, and material files in `materials/`.

Open Jupyter:

```bash
jupyter lab
```

Then open:

```text
MC_Neutron_Transport.ipynb
```

Set `TRANSPORT_MODE = "single"` for one source neutron or `TRANSPORT_MODE = "many"` for many independent source-neutron histories.

## Main Outputs

The notebook generates transport, activation, and activity outputs.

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
outputs/neutron_traj.png
outputs/total_activity.png
outputs/isotope_activities.png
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
product_state
product_state_source
product_branch_probability
num_secondaries_created
```

`source_id` appears in many-source mode and identifies the independent source history.

## Notes

This project is a research and learning prototype. It is designed to make the transport and activation workflow readable and modifiable while keeping generated data and outputs outside version control.

## License

This project is released under the MIT License.

## Author

Mathew Oaks

## Project Status

Active research/learning prototype.

The purpose of this repository is to demonstrate the connection between Monte Carlo neutron transport, ENDF-style reaction sampling, residual isotope production, MF10 metastable branching, and radioactive activity tracking.
