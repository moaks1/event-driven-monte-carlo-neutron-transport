"""Activation inventory, decay status, direct activity, and daughter-chain activity."""

import numpy as np
import pandas as pd

from nuclear_data import (
    BQ_TO_CI,
    find_decay_file,
    isotope_label_to_decay_filename_candidates,
)


def residual_product_dataframe(hist_df):
    """Extract residual product records from the neutron history DataFrame."""
    if "residual_product" not in hist_df.columns:
        return pd.DataFrame()
    product_rows = hist_df[hist_df["residual_product"].notna()].copy()
    cols = [
        "neutron_id", "generation", "parent_id", "t", "x", "y",
        "target_isotope", "mt", "reaction_name", "residual_product",
        "residual_product_Z", "residual_product_A", "product_note",
        "incoming_energy_eV", "outgoing_energy_eV", "energy_update_source",
    ]
    existing_cols = [col for col in cols if col in product_rows.columns]
    return product_rows[existing_cols]


def summarize_residual_products(hist_df):
    """Print/count residual products created during transport."""
    products_df = residual_product_dataframe(hist_df)
    if len(products_df) == 0:
        print("No residual products recorded.")
        return products_df
    print("Residual product counts:")
    print(products_df["residual_product"].value_counts())
    print("\nProducts by MT:")
    print(products_df.groupby(["mt", "reaction_name", "residual_product"]).size())
    return products_df


def activation_product_dataframe(hist_df):
    """Extract actual activation products, excluding elastic/inelastic same-isotope rows."""
    if "residual_product" not in hist_df.columns:
        return pd.DataFrame()
    product_rows = hist_df[hist_df["residual_product"].notna()].copy()
    if "product_note" in product_rows.columns:
        product_rows = product_rows[product_rows["product_note"] == "residual product"].copy()
    cols = [
        "neutron_id", "generation", "parent_id", "t", "x", "y",
        "target_isotope", "mt", "reaction_name", "residual_product",
        "residual_product_Z", "residual_product_A", "incoming_energy_eV",
        "outgoing_energy_eV", "energy_update_source",
    ]
    existing_cols = [col for col in cols if col in product_rows.columns]
    return product_rows[existing_cols]


def read_decay_summary(decay_dir, isotope_label):
    """Read important decay information for one isotope."""
    path, filename = find_decay_file(decay_dir, isotope_label)

    if path is None:
        candidates = isotope_label_to_decay_filename_candidates(isotope_label)
        return {
            "decay_filename": candidates[0] if len(candidates) > 0 else None,
            "has_decay_file": False,
            "half_life_s": None,
            "is_stable": None,
            "is_radioactive": None,
            "decay_daughters": [],
            "branching_ratios": [],
            "qvalues_eV": [],
            "decay_energy_eV": None,
            "decay_note": "no decay file found",
        }

    decay_data = np.load(path, allow_pickle=True)
    half_life_s = float(decay_data["half_life_s"])

    if np.isinf(half_life_s):
        is_stable = True
        is_radioactive = False
        decay_note = "stable isotope"
    else:
        is_stable = False
        is_radioactive = True
        decay_note = "radioactive isotope"

    daughters = [str(x) for x in decay_data["modes_daughter"]] if "modes_daughter" in decay_data.files else []
    branching_ratios = [float(x) for x in decay_data["modes_br"]] if "modes_br" in decay_data.files else []
    qvalues_eV = [float(x) for x in decay_data["modes_qvalue_eV"]] if "modes_qvalue_eV" in decay_data.files else []
    decay_energy_eV = float(decay_data["decay_energy_eV"]) if "decay_energy_eV" in decay_data.files else None

    return {
        "decay_filename": filename,
        "has_decay_file": True,
        "half_life_s": half_life_s,
        "is_stable": is_stable,
        "is_radioactive": is_radioactive,
        "decay_daughters": daughters,
        "branching_ratios": branching_ratios,
        "qvalues_eV": qvalues_eV,
        "decay_energy_eV": decay_energy_eV,
        "decay_note": decay_note,
    }


def add_decay_status_to_activation_products(activation_df, decay_dir):
    """Add explicit decay status information to activation product rows."""
    activation_df = activation_df.copy()

    rows = []
    for _, row in activation_df.iterrows():
        isotope = row["residual_product"]
        summary = read_decay_summary(decay_dir, isotope)
        rows.append(summary)

    if len(rows) == 0:
        return activation_df

    for key in rows[0].keys():
        activation_df[key] = [row[key] for row in rows]

    return activation_df


def summarize_activation_with_decay_status(hist_df, decay_dir):
    """Summarize activation products and decay info."""
    activation_df = activation_product_dataframe(hist_df)
    if len(activation_df) == 0:
        print("No activation products recorded.")
        return pd.DataFrame()

    activation_df = add_decay_status_to_activation_products(activation_df, decay_dir)

    summary = (
        activation_df
        .groupby([
            "residual_product", "decay_filename", "has_decay_file", "is_stable",
            "is_radioactive", "half_life_s", "decay_note",
        ], dropna=False)
        .size()
        .reset_index(name="count")
        .sort_values("count", ascending=False)
    )

    daughter_texts = []
    branch_texts = []
    qvalue_texts = []
    decay_energy_texts = []
    for _, row in summary.iterrows():
        isotope = row["residual_product"]
        s = read_decay_summary(decay_dir, isotope)
        daughter_texts.append(str(s["decay_daughters"]))
        branch_texts.append(str(s["branching_ratios"]))
        qvalue_texts.append(str(s["qvalues_eV"]))
        decay_energy_texts.append(s["decay_energy_eV"])

    summary["decay_daughters"] = daughter_texts
    summary["branching_ratios"] = branch_texts
    summary["qvalues_eV"] = qvalue_texts
    summary["decay_energy_eV"] = decay_energy_texts

    return summary


def activation_inventory_summary(hist_df):
    """Count how many times each residual isotope was produced."""
    activation_df = activation_product_dataframe(hist_df)
    if len(activation_df) == 0:
        print("No activation products recorded.")
        return pd.DataFrame()
    return (
        activation_df.groupby("residual_product")
        .size()
        .reset_index(name="count")
        .sort_values("count", ascending=False)
    )


def activation_inventory_by_reaction(hist_df):
    """Count products by reaction channel."""
    activation_df = activation_product_dataframe(hist_df)
    if len(activation_df) == 0:
        print("No activation products recorded.")
        return pd.DataFrame()
    return (
        activation_df.groupby(["mt", "reaction_name", "residual_product"])
        .size()
        .reset_index(name="count")
        .sort_values("count", ascending=False)
    )


def isotope_production_times(hist_df, isotope):
    """Return production times for one residual isotope."""
    activation_df = activation_product_dataframe(hist_df)
    rows = activation_df[activation_df["residual_product"] == isotope].copy()
    if len(rows) == 0:
        return np.array([])
    return rows["t"].values


def activation_source_dictionary(hist_df):
    """Convert activation product records into isotope -> production time list."""
    activation_df = activation_product_dataframe(hist_df)
    source = {}
    for _, row in activation_df.iterrows():
        isotope = row["residual_product"]
        t = float(row["t"])
        source.setdefault(isotope, []).append(t)
    return source


def activity_from_production_times(times_created, half_life_s, time_grid_s):
    """Compute direct activity from nuclei produced at specific times."""
    times_created = np.array(times_created, dtype=float)
    time_grid_s = np.array(time_grid_s, dtype=float)
    activity_Bq = np.zeros(len(time_grid_s))

    if len(times_created) == 0:
        return activity_Bq
    if half_life_s is None or np.isinf(half_life_s) or half_life_s <= 0.0:
        return activity_Bq

    decay_lambda = np.log(2.0) / half_life_s
    for t_created in times_created:
        age = time_grid_s - t_created
        mask = age >= 0.0
        activity_Bq[mask] += decay_lambda * np.exp(-decay_lambda * age[mask])
    return activity_Bq


def direct_activity_curves_from_history(hist_df, decay_dir, time_grid_s):
    """Compute direct activity curves from activation products, excluding daughters."""
    activation_df = activation_product_dataframe(hist_df)
    activity_df = pd.DataFrame({"time_s": time_grid_s})
    total_Bq = np.zeros(len(time_grid_s))

    if len(activation_df) == 0:
        print("No activation products recorded.")
        activity_df["total_Bq"] = total_Bq
        activity_df["total_Ci"] = total_Bq * BQ_TO_CI
        return activity_df, activation_df

    activation_df = add_decay_status_to_activation_products(activation_df, decay_dir)
    radioactive_df = activation_df[activation_df["is_radioactive"] == True].copy()

    if len(radioactive_df) == 0:
        print("No radioactive activation products recorded.")
        activity_df["total_Bq"] = total_Bq
        activity_df["total_Ci"] = total_Bq * BQ_TO_CI
        return activity_df, activation_df

    for isotope in sorted(radioactive_df["residual_product"].unique()):
        rows = radioactive_df[radioactive_df["residual_product"] == isotope]
        times_created = rows["t"].values
        half_life_s = float(rows["half_life_s"].iloc[0])
        activity_Bq = activity_from_production_times(times_created, half_life_s, time_grid_s)
        activity_df[isotope + "_Bq"] = activity_Bq
        total_Bq += activity_Bq

    activity_df["total_Bq"] = total_Bq
    activity_df["total_Ci"] = total_Bq * BQ_TO_CI
    return activity_df, activation_df


def get_decay_info(decay_dir, isotope_label):
    """Return simple decay information for one isotope."""
    summary = read_decay_summary(decay_dir, isotope_label)
    return {
        "isotope": isotope_label,
        "has_decay_file": summary["has_decay_file"],
        "half_life_s": summary["half_life_s"],
        "is_stable": summary["is_stable"],
        "is_radioactive": summary["is_radioactive"],
        "daughters": summary["decay_daughters"],
        "branching_ratios": summary["branching_ratios"],
        "decay_note": summary["decay_note"],
    }


def production_events_from_history(hist_df, decay_dir):
    """Convert activation product rows into production events."""
    activation_df = activation_product_dataframe(hist_df)
    if len(activation_df) == 0:
        return []
    activation_df = add_decay_status_to_activation_products(activation_df, decay_dir)

    events = []
    for _, row in activation_df.iterrows():
        events.append({"time_s": float(row["t"]), "isotope": row["residual_product"], "amount": 1.0})
    events.sort(key=lambda row: row["time_s"])
    return events


def evolve_decay_chains_from_history(hist_df, decay_dir, time_grid_s, max_chain_generations=20):
    """Evolve activation products and daughter chains on a time grid."""
    input_time_grid = np.array(time_grid_s, dtype=float)
    production_events = production_events_from_history(hist_df, decay_dir)

    if len(production_events) == 0:
        print("No activation products to evolve.")
        decay_df = pd.DataFrame({
            "time_s": input_time_grid,
            "total_Bq": np.zeros(len(input_time_grid)),
            "total_Ci": np.zeros(len(input_time_grid)),
        })
        return decay_df, production_events

    production_times = [event["time_s"] for event in production_events]
    internal_time_grid = np.unique(np.concatenate([input_time_grid, np.array(production_times, dtype=float)]))
    internal_time_grid.sort()

    inventory = {}
    decay_info_cache = {}

    def info_for(isotope):
        if isotope not in decay_info_cache:
            decay_info_cache[isotope] = get_decay_info(decay_dir, isotope)
        return decay_info_cache[isotope]

    rows = []
    production_index = 0

    for i, t in enumerate(internal_time_grid):
        while production_index < len(production_events):
            event = production_events[production_index]
            if event["time_s"] > t:
                break
            isotope = event["isotope"]
            inventory[isotope] = inventory.get(isotope, 0.0) + event["amount"]
            production_index += 1

        row = {"time_s": t}
        total_Bq = 0.0

        for isotope in sorted(inventory.keys()):
            N = inventory.get(isotope, 0.0)
            info = info_for(isotope)
            half_life_s = info["half_life_s"]
            row[isotope + "_N"] = N
            if half_life_s is None or np.isinf(half_life_s) or half_life_s <= 0.0:
                activity_Bq = 0.0
            else:
                activity_Bq = np.log(2.0) / half_life_s * N
            row[isotope + "_Bq"] = activity_Bq
            total_Bq += activity_Bq

        row["total_Bq"] = total_Bq
        row["total_Ci"] = total_Bq * BQ_TO_CI
        rows.append(row)

        if i == len(internal_time_grid) - 1:
            break

        dt = internal_time_grid[i + 1] - t
        if dt <= 0.0:
            continue

        isotope_list = list(inventory.keys())
        daughter_additions = {}

        for isotope in isotope_list:
            N_start = inventory.get(isotope, 0.0)
            if N_start <= 0.0:
                continue
            info = info_for(isotope)
            half_life_s = info["half_life_s"]
            if half_life_s is None or np.isinf(half_life_s) or half_life_s <= 0.0:
                continue
            decay_lambda = np.log(2.0) / half_life_s
            survived = N_start * np.exp(-decay_lambda * dt)
            decayed = N_start - survived
            inventory[isotope] = survived

            daughters = info["daughters"]
            branching_ratios = info["branching_ratios"]
            for daughter, br in zip(daughters, branching_ratios):
                daughter = str(daughter)
                br = float(br)
                daughter_additions[daughter] = daughter_additions.get(daughter, 0.0) + decayed * br

        for daughter, amount in daughter_additions.items():
            inventory[daughter] = inventory.get(daughter, 0.0) + amount

    internal_df = pd.DataFrame(rows)
    decay_df = internal_df[internal_df["time_s"].isin(input_time_grid)].copy().reset_index(drop=True)
    return decay_df, production_events


def plot_isotope_activities(activity_df, plt_module):
    """Plot isotope-specific activity curves using matplotlib.pyplot passed in."""
    activity_cols = [col for col in activity_df.columns if col.endswith("_Bq") and col != "total_Bq"]
    if len(activity_cols) == 0:
        print("No isotope activity columns found.")
        return
    plt = plt_module
    plt.figure(figsize=(7, 5))
    for col in activity_cols:
        isotope = col.replace("_Bq", "")
        plt.plot(activity_df["time_s"], activity_df[col], label=isotope)
    plt.xlabel("time [s]")
    plt.ylabel("activity [Bq]")
    plt.title("Activity by isotope")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.show()
