"""Figures of the manuscript, drawn from the result files.

In the article: the drawings of dexamphetamine and menadione in Figure 1, and Figure 2.

Usage: python 17_make_figures.py RESULTS_DIR OUT_DIR

    RESULTS_DIR  results/
    OUT_DIR      manuscript/figures/

fig1_dexamphetamine.png  Dexamphetamine with its stereocenter marked, on a transparent
                         background. The feature strings shown beside it in the
                         manuscript are those of results/worked_examples_summary.json.
fig1_menadione.png       Menadione with its two carbonyl carbons shaded, drawn the same
                         way. Its feature strings in the manuscript are from the same file.
fig2_models.pdf          Random-forest ROC AUC on stereo-annotated held-out compounds
                         for each of the eight targets: held-out compounds encoded
                         with the release of the model, with the later release, and
                         with the later release after the model was rebuilt. Panels:
                         MHFP6 and MAP4C across RDKit 2025.09.4
                         (model_drift_2025.09.3_to_2025.09.4.json) and the Morgan
                         control with chirality across 2024.09.3
                         (model_drift_2024.09.2_to_2024.09.3.json). The panels are
                         lettered a to c. Written with a
                         transparent background and without a creation date, so a
                         rerun gives the same bytes.

Pinned: Python 3.11, RDKit 2025.09.4 (drawing only), matplotlib 3.9.2.
"""
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

TARGETS = {"CHEMBL233": "μ-Opioid receptor", "CHEMBL243": "HIV-1 protease", "CHEMBL204": "Thrombin",
           "CHEMBL284": "Dipeptidyl peptidase 4", "CHEMBL4822": "β-Secretase 1",
           "CHEMBL2034": "Glucocorticoid receptor", "CHEMBL203": "EGFR", "CHEMBL279": "VEGFR2"}
ARMS = (("same", "Same release", "#2a78d6", "o"),
        ("across", "Across the change", "#eb6834", "s"),
        ("rebuilt", "Model rebuilt", "#1baf7a", "^"))
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"


SHADE = (0.80, 0.80, 0.80)


def draw_molecule(smiles, size, path, shaded_atoms=()):
    mol = Chem.MolFromSmiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DCairo(*size)
    options = drawer.drawOptions()
    options.bondLineWidth = 3
    options.padding = 0.12
    options.addStereoAnnotation = True
    options.useBWAtomPalette()
    options.setBackgroundColour((1, 1, 1, 0))  # transparent
    if shaded_atoms:
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=list(shaded_atoms), highlightBonds=[],
                                           highlightAtomColors={atom: SHADE for atom in shaded_atoms})
    else:
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    drawer.WriteDrawingText(path)


def figure_1(out_dir):
    draw_molecule("C[C@H](N)Cc1ccccc1", (900, 520), os.path.join(out_dir, "fig1_dexamphetamine.png"))
    menadione = Chem.MolFromSmiles("CC1=CC(=O)c2ccccc2C1=O")
    carbonyl_carbons = [match[0] for match in menadione.GetSubstructMatches(Chem.MolFromSmarts("[#6]=O"))]
    draw_molecule("CC1=CC(=O)c2ccccc2C1=O", (760, 620), os.path.join(out_dir, "fig1_menadione.png"),
                  shaded_atoms=carbonyl_carbons)


def figure_2(results_dir, out_dir):
    main = json.load(open(os.path.join(results_dir, "model_drift_2025.09.3_to_2025.09.4.json")))["targets"]
    ctrl = json.load(open(os.path.join(results_dir, "model_drift_2024.09.2_to_2024.09.3.json")))["targets"]
    panels = (("MHFP6 (2025.09.4)", main, "mhfp6"), ("MAP4C (2025.09.4)", main, "mapc"),
              ("Morgan, chirality (2024.09.3)", ctrl, "morgan_chiral"))

    def value(source, cid, fp, arm):
        return source[cid]["fingerprints"][fp]["auc"]["random_forest"][arm]["stereo_annotated"]

    order = sorted(TARGETS, key=lambda c: value(main, c, "mhfp6", "same") - value(main, c, "mhfp6", "across"))
    # The axis starts at the multiple of 0.05 below the smallest value, so that no point is cut off.
    plotted = [value(source, cid, fp, arm) for _, source, fp in panels for cid in TARGETS for arm, *_ in ARMS]
    x_min, x_max = math.floor((min(plotted) - 0.005) * 20) / 20, 0.97
    assert max(plotted) < x_max, "a value lies beyond the right end of the axis"
    plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED,
                         "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK})
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), sharex=True, sharey=True)
    for ax, letter, (title, source, fp) in zip(axes, "abc", panels):
        for y, cid in enumerate(order):
            a, b = value(source, cid, fp, "same"), value(source, cid, fp, "across")
            ax.plot([a, b], [y, y], color=MUTED, linewidth=1.2, zorder=1, solid_capstyle="round")
            for arm, label, color, marker in ARMS:
                ax.scatter(value(source, cid, fp, arm), y, s=30, color=color, marker=marker, zorder=3,
                           edgecolors="white", linewidths=0.8, label=label if y == 0 else None)
        ax.set_title(rf"$\mathbf{{{letter}}}$  {title}", fontsize=8, loc="left", color=INK)
        ax.set_xlim(x_min, x_max)
        ax.set_xticks([0.70, 0.80, 0.90])
        ax.grid(axis="x", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("ROC AUC")
    axes[0].set_yticks(range(len(order)))
    axes[0].set_yticklabels([TARGETS[c] for c in order])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, fontsize=8, handletextpad=0.3,
               bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    # No creation date in the PDF, so that the file depends only on the result files.
    fig.savefig(os.path.join(out_dir, "fig2_models.pdf"), metadata={"CreationDate": None}, transparent=True)
    fig.savefig(os.path.join(out_dir, "fig2_models.png"), dpi=200, transparent=True)


if __name__ == "__main__":
    results_dir, out_dir = sys.argv[1:3]
    os.makedirs(out_dir, exist_ok=True)
    figure_1(out_dir)
    figure_2(results_dir, out_dir)
    print("wrote figures to", out_dir)
