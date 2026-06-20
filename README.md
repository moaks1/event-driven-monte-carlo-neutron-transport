# Monte Carlo Neutron Transport Code: Notebook Run Guide

This README is a guide for running the neutron transport project from the provided Jupyter notebooks. The code models source neutron transport through either **steel** or **concrete** using processed **ENDF-6 nuclear data**. During transport, the code samples real reaction channels, tracks neutron motion, records collisions and escapes, computes residual products, and checks whether those products are radioactive.

The project has two main notebooks:

1. `MC_Neutron_Transport.ipynb`  
   Use this first. It launches one source neutron and follows that neutron plus any secondary neutrons created by reactions.

2. `MC_Neutron_Transport_Many_Source_Neutrons.ipynb`  
   Use this after the single-neutron notebook works. It launches many independent source neutrons and combines their histories into one larger result.

---

## 1. Files that should be in the same folder

Keep the notebooks and Python files in the same folder. The notebooks are now meant to import the local `.py` files directly.

```text
MC_Neutron_Transport.ipynb
MC_Neutron_Transport_Many_Source_Neutrons.ipynb
notebook_helpers.py
nuclear_data.py
transport.py
mf4.py
mf6.py
decay_activity.py
```

You also need your processed data folders and material files. A typical setup is:

```text
final_data/
    neutron_npz/
        n-026_Fe_056.npz
        n-008_O_016.npz
        ...
    decay_npz/
        dec-026_Fe_56.npz
        dec-011_Na_24.npz
        ...
    Steel.py
    Concrete.py
```

The exact isotope files depend on which isotopes are listed in the material file.

---

## 2. What each Python file does

### `notebook_helpers.py`

This file keeps the notebook clean. It contains the notebook helper functions for loading the material table, previewing reaction probabilities, running the single-neutron simulation, running the many-source-neutron simulation, making plots, computing activity curves, and saving cleaner outputs.

### `nuclear_data.py`

This file handles basic nuclear-data tools. It loads neutron `.npz` files, converts isotope labels into file names, reads MT reaction channels, interpolates cross sections, converts barns into macroscopic cross sections, builds material reaction lists, chooses reactions by probability, and contains the reaction-list cache.

### `transport.py`

This is the main neutron transport engine. It defines the neutron object, moves neutrons through the square material box, samples free paths, schedules events, processes collisions, records history rows, creates secondary neutrons, and combines neutron histories into a DataFrame.

### `mf4.py`

This file handles MF4 angular data. MF4 is used mostly for elastic scattering. It samples scattering angles and applies elastic two-body kinematics to update neutron direction and energy.

### `mf6.py`

This file handles MF6 outgoing-neutron energy data. It is used for nonelastic reactions where an outgoing neutron energy must be sampled. If a reaction emits more than one neutron, MF6 is used to sample outgoing neutron energies when the data is available.

### `decay_activity.py`

This file analyzes the transport history after the neutron run. It filters true residual products, builds the activation inventory, checks decay files, reads half-lives and daughter information, and computes activity curves in Bq and Ci.

---

## 3. How to run the single-neutron notebook

Open:

```text
MC_Neutron_Transport.ipynb
```

This notebook is best for debugging and understanding one transport history. It launches one starting source neutron, then follows that neutron and any secondaries created during the run.

Run the notebook from top to bottom. The main setup cells are near the beginning.

### Main paths to change

```python
XS_DIR = "/home/mathew/Desktop/Final_Project/final_data/neutron_npz"
DECAY_DIR = "/home/mathew/Desktop/Final_Project/final_data/decay_npz"
```

Change these to match the location of your own processed neutron and decay data folders.

### Material choice

```python
MATERIAL_NAME = "Steel"
MATERIAL_FILE = f"/home/mathew/Desktop/Final_Project/final_data/{MATERIAL_NAME}.py"
```

To switch materials, change:

```python
MATERIAL_NAME = "Concrete"
```

or change `MATERIAL_FILE` directly if your material file is somewhere else.

### Main transport settings

```python
INITIAL_ENERGY_EV = 14.0e6
BOX_SIZE_M = 5.0
MAX_EVENTS = 500
MAX_NEUTRONS = 50
```

What these mean:

- `INITIAL_ENERGY_EV`: starting neutron energy in eV. For example, `14.0e6` means 14 MeV.
- `BOX_SIZE_M`: side length of the square material box in meters.
- `MAX_EVENTS`: maximum number of physical events processed before stopping.
- `MAX_NEUTRONS`: maximum number of neutron objects allowed, including secondaries.

Start with small values first, such as:

```python
MAX_EVENTS = 100
MAX_NEUTRONS = 20
```

Then increase them once the notebook runs correctly.

### Random seed

```python
RANDOM_SEED = 1
```

Use a fixed number to make the run more reproducible. Set it to `None` if you want a different random run each time.

### Activity settings

The new notebook automatically builds an activity time grid from the production times and radioactive half-lives.

```python
ACTIVITY_POINTS_PER_DECADE = 80
ACTIVITY_MIN_LINEAR_POINTS = 400
ACTIVITY_HALF_LIVES_TO_SHOW = 8.0
```

Usually you do not need to change these. If the activity plots look too sparse, increase the number of points. If the notebook feels slow during activity plotting, lower the number of points.

---

## 4. How to run the many-source-neutron notebook

Open:

```text
MC_Neutron_Transport_Many_Source_Neutrons.ipynb
```

This notebook runs many independent source neutron histories. Each source neutron starts at the same position and energy, but gets its own random direction. Secondaries are still tracked normally inside each source history.

Use this notebook only after the single-neutron notebook works, because this version can take much longer.

### Main many-source settings

```python
N_SOURCE_NEUTRONS = 100
INITIAL_ENERGY_EV = 14.0e6
BOX_SIZE_M = 5.0
MAX_EVENTS_PER_SOURCE = 5000
MAX_NEUTRONS_PER_SOURCE = 500
```

What these mean:

- `N_SOURCE_NEUTRONS`: number of independent starting neutrons.
- `INITIAL_ENERGY_EV`: energy of every source neutron.
- `BOX_SIZE_M`: size of the square material region.
- `MAX_EVENTS_PER_SOURCE`: event cap for each source neutron history.
- `MAX_NEUTRONS_PER_SOURCE`: neutron population cap for each source neutron history, including secondaries.

For testing, do not start with 100 source neutrons. Start with something smaller:

```python
N_SOURCE_NEUTRONS = 3
MAX_EVENTS_PER_SOURCE = 200
MAX_NEUTRONS_PER_SOURCE = 50
```

Then increase the values when you are ready for a heavier run.

### Cache setting

```python
RESET_CACHE_BEFORE_RUN = True
```

The code uses a reaction-list cache to avoid rebuilding the same reaction lists over and over. The cache groups energies into about 1% logarithmic energy bins.

Use:

```python
RESET_CACHE_BEFORE_RUN = True
```

for a clean run.

Use:

```python
RESET_CACHE_BEFORE_RUN = False
```

if you intentionally want to reuse the existing cache inside the notebook session.

### Plotting fewer trajectories

The many-source notebook can create too many neutron paths to plot clearly. This setting limits the plot:

```python
MAX_PATHS_TO_PLOT = 50
```

Lower it if the plot is too crowded:

```python
MAX_PATHS_TO_PLOT = 10
```

---

## 5. What output to look at

Both notebooks produce similar outputs.

### Material table

The material table shows which isotopes were loaded, their number densities, and their mass fractions.

Use this to check whether steel or concrete loaded correctly.

### Reaction preview table

The reaction preview table shows the open MT reaction channels at the starting neutron energy. It includes the target isotope, MT number, reaction name, microscopic cross section, macroscopic cross section, and reaction probability.

This is a good place to check whether the starting energy has real open reactions.

### Transport history: `hist_df`

`hist_df` is the main transport output. It records neutron events such as:

```text
start
scatter-like
neutron multiplication
absorbed
escaped
created secondary
no open reactions
```

Important columns include:

```text
source_id                 only in the many-source notebook
neutron_id
generation
parent_id
t
x, y
energy_eV
event
mt
reaction_name
target_isotope
residual_product
incoming_energy_eV
outgoing_energy_eV
mean_free_path_m
energy_update_source
```

### Residual products

The residual-product tables show which nuclei were produced by transmutation reactions. Elastic and inelastic same-isotope scattering are filtered out when building the true activation inventory.

### Activity tables

The activity calculations produce two main tables:

```text
direct_activity_df
chain_activity_df
```

- `direct_activity_df` only includes the activity from directly produced residual products.
- `chain_activity_df` includes daughter products produced by radioactive decay chains.

The activity is reported in both Bq and Ci.

### Plots

The notebooks can produce:

- neutron trajectory plots,
- direct vs daughter-chain activity plots,
- total activity in curies,
- isotope-by-isotope activity plots.

If the activity plot is zero or nearly flat, it usually means the run did not produce many radioactive residual products. That can happen easily in small demonstration runs.

---

## 6. Saved output files

The notebooks now save output directly into the same folder as the notebook. They do not save into a separate output folder.

The single-neutron notebook saves files like:

```text
transport_history.csv
residual_products.csv
activation_products_with_decay.csv
activity_chain.csv
neutron_traj.png
total_activity.png
```

The many-source notebook saves files like:

```text
transport_history_many_source.csv
residual_products_many_source.csv
activation_products_with_decay_many_source.csv
activity_chain_many_source.csv
First_50_neutrons_traj.png
Many_neutrons_total_activity.png
```

---

## 7. Things you can play with

The easiest settings to change are:

### Material

```python
MATERIAL_NAME = "Steel"
```

or

```python
MATERIAL_NAME = "Concrete"
```

Use this to compare steel vs concrete.

### Starting neutron energy

```python
INITIAL_ENERGY_EV = 14.0e6
```

Try different energies, such as:

```python
INITIAL_ENERGY_EV = 1.0e6
INITIAL_ENERGY_EV = 2.45e6
INITIAL_ENERGY_EV = 14.0e6
```

Different energies open different reaction channels and change the mean free path.

### Box size

```python
BOX_SIZE_M = 5.0
```

A larger box gives neutrons more room to collide before escaping. A smaller box makes escape more likely.

### Number of source neutrons

Only in the many-source notebook:

```python
N_SOURCE_NEUTRONS = 100
```

Increase this to get more statistics, but expect the run to take longer.

### Event limits

Single-neutron notebook:

```python
MAX_EVENTS = 500
MAX_NEUTRONS = 50
```

Many-source notebook:

```python
MAX_EVENTS_PER_SOURCE = 5000
MAX_NEUTRONS_PER_SOURCE = 500
```

Higher values allow longer neutron histories and more secondaries, but they also make the code slower.

### Activity plot resolution

```python
ACTIVITY_POINTS_PER_DECADE = 80
ACTIVITY_MIN_LINEAR_POINTS = 400
ACTIVITY_HALF_LIVES_TO_SHOW = 8.0
```

These control how many points are used in the automatic activity time grid.

### Random seed

```python
RANDOM_SEED = 1
```

A fixed seed helps with reproducibility. Changing the seed gives a different random transport history.

---

## 8. Performance notes

This code can be slow because it checks many isotopes, many MT reaction channels, and many neutron events. The many-source notebook is especially expensive.

For quick testing, use small values:

```python
N_SOURCE_NEUTRONS = 3
MAX_EVENTS_PER_SOURCE = 200
MAX_NEUTRONS_PER_SOURCE = 50
```

For a larger final run, increase the values gradually.

The cache helps, but it does not make the code instant. It stores reaction lists in about 1% energy bins so nearby neutron energies can reuse previously built reaction-channel information.

---

## 9. Important limitations

This project is a learning Monte Carlo neutron transport code, not a full production transport code.

Important simplifications include:

- the geometry is a 2D square box,
- the processed nuclear data is evaluated at 0 K,
- Doppler broadening was not implemented,
- the model is event-driven and does not use a null-cross-section method,
- the material is treated as homogeneous,
- activity results from small runs may be noisy, small, or zero,
- runtime can become large for many source neutrons.

The goal is to show the full connection between neutron transport, ENDF-based reaction sampling, residual product formation, and radioactive activity tracking.
