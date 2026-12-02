"""Render the single strict-subgroup pair recovered by direct ESM diagnostics."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from secondsite.data import prepare_data
from secondsite.structure import _read_ca_records, _map_assay_domain


def main():
    root = Path(__file__).resolve().parents[1]
    result = root / "results/esm-direct"
    top = pd.read_csv(result / "subgroups/both_single_harmful/top_candidates.csv.gz")
    hits = top.loc[top.method.isin(["esm_context_shift", "esm_interaction"]) &
                   (top["rank"] <= 5) & (top.double_fitness >= .5)].copy()
    keys = {tuple(sorted((r.mutation_a, r.mutation_b))) for r in hits.itertuples()}
    if keys != {("G9L", "L12G")}:
        raise ValueError("Case selection changed; inspect all recovered unordered pairs")
    pairs, _ = prepare_data(root / "data")
    row = pairs.loc[(pairs.mutation_a == "G9L") & (pairs.mutation_b == "L12G")].iloc[0]
    domain = _map_assay_domain(_read_ca_records(root / "secondsite/resources/SPG1_STRSG.pdb"))
    a = domain.loc[domain.assay_site == 9].iloc[0]
    b = domain.loc[domain.assay_site == 12].iloc[0]
    xyz = domain[["x", "y", "z"]].to_numpy()
    centered = xyz - xyz.mean(axis=0)
    _, _, rotation = np.linalg.svd(centered, full_matrices=False)
    projected = centered @ rotation.T
    distance = float(np.linalg.norm(a[["x", "y", "z"]].to_numpy(dtype=float) - b[["x", "y", "z"]].to_numpy(dtype=float)))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 5.5))
    fig.subplots_adjust(top=.79, bottom=.22, wspace=.32, left=.08, right=.98)
    values = 100 * np.array([row.single_a, row.single_b, row.double_fitness])
    bars = left.bar(["G9L", "L12G", "G9L + L12G"], values,
                    color=["#c68354", "#87a4ad", "#117f79"], width=.62)
    for bar, value in zip(bars, values):
        left.text(bar.get_x() + bar.get_width()/2, value + 1.6, f"{value:.1f}%", ha="center", weight="bold")
    left.axhline(50, color="#82643e", linestyle="--", linewidth=1, label="Recovery threshold: 50%")
    left.axhline(25, color="#a5aaa6", linestyle=":", linewidth=1, label="Impaired single: at most 25%")
    left.set(ylim=(0, 65), ylabel="WT-relative binding-selection enrichment (%)", title="Published GB1 measurements")
    left.legend(frameon=False, fontsize=8, loc="upper left")
    right.plot(projected[:, 0], projected[:, 1], color="#b8c8cc", linewidth=2.5, zorder=1)
    for site, color, label in [(9, "#c68354", "G9L"), (12, "#117f79", "L12G")]:
        i = domain.assay_site.tolist().index(site)
        right.scatter(*projected[i, :2], s=90, color=color, zorder=3)
        right.annotate(label, projected[i, :2], xytext=(10, -18 if site == 9 else 10), textcoords="offset points", weight="bold", color=color)
    i, j = [domain.assay_site.tolist().index(site) for site in [9, 12]]
    right.plot(projected[[i, j], 0], projected[[i, j], 1], linestyle="--", color="#526c75", linewidth=1.2)
    right.set_aspect("equal")
    right.margins(.20)
    right.axis("off")
    right.set_title(f"AlphaFold reference context\nCα distance {distance:.2f} Å", fontsize=11)
    fig.suptitle("One known compensatory pair recovered by a direct ESM score", fontsize=16, weight="bold", y=.96)
    fig.text(.5, .86, "Post-primary exploratory analysis · both single substitutions harmful · no new wet-lab experiment", ha="center", fontsize=10, color="#526c75")
    fig.text(.5, .055, "Symmetric context interaction ranks this pair 1st/251 and 2nd/254 in the two restricted parent pools.\nThese are two directions of one published pair; direct ESM scores underperform the baseline overall.", ha="center", fontsize=9, color="#435e68")
    figures = result / "figures"
    figures.mkdir(exist_ok=True)
    for extension in ["png", "svg"]:
        fig.savefig(figures / f"conditional_rescue_case.{extension}", dpi=180, facecolor="white")
    plt.close(fig)
    evidence = {
        "selection_rule": "The only unordered pair with a top-five strict-subgroup hit for direct context-shift or symmetric-interaction scoring",
        "mutations": ["G9L", "L12G"], "single_fitness": [float(row.single_a), float(row.single_b)],
        "double_fitness": float(row.double_fitness), "input_count": int(row.input_count),
        "selected_count": int(row.selected_count), "fitness_count_lower95": float(row.fitness_count_lower95),
        "uncertainty_limit": "Poisson count approximation, excluding biological replication and single-effect uncertainty",
        "reference_ca_distance_A": distance, "reference_plddt": [float(a.plddt), float(b.plddt)],
        "interpretation": "Retrospective recovery of one published assay pair, not new experimental discovery or a demonstrated molecular mechanism",
    }
    (result / "case_study.json").write_text(json.dumps(evidence, indent=2) + "\n", encoding="utf-8")
    print(figures / "conditional_rescue_case.png")


if __name__ == "__main__":
    main()
