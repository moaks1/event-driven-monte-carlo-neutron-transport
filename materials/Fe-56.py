COMP_LABEL = 'Fe-56 only'

DENSITY = 7.874  # g/cc, metallic iron at room temperature

general_comp = {
    'Fe': {"mass_fraction": 1.0},
}

# natural isotopic vectors --------------------------------------------------
# keys must match symbols in general_comp

elemental_isotopes = {
    'Fe': {
        'Fe-56': {"mass_fraction": 1.0},
    },
}
