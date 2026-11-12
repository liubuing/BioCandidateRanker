"""Generate the two Framework-A figures from frozen audit numbers.

Figure 1: test-set overlap with published training corpora (within-corpus
leakage) and cross-corpus family sharing.
Figure 3: official-split versus family-cold RMSE for the CatPred-DB members.

Every number is copied from the frozen artifacts named in the source comments;
this script does not read or rescore any dataset.
中文：从冻结审计数字生成框架 A 的两张图（泄漏重叠、official→family-cold 落差），
不读取或重新评分任何数据集。
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "manuscript"

# artifacts/external/sota-homology-cold/overlap-audit.json
# artifacts/catapro-mode-b/internal-test/comparison.json + PCB audit
# artifacts/catpred-baseline/split-leakage-audit.json
# artifacts/catpred-baseline/familycold/cross-corpus-family-audit.json
WITHIN = {
    "UniKP/DLKcat\npublished corpus": (100.0, 6.5),
    "CataPro\npublished table": (74.8, 68.5),
    "CatPred-DB\nofficial split": (96.1, 58.0),
}
CROSS = {
    "Unique CatPred-DB\nsequences": 72.1,
    "Family-cold test rows\nin shared families": 76.6,
}
MEMBERS = ("chunk", "ESM2-t12", "conditional", "ensemble")
OFFICIAL = (1.2076, 1.2743, 1.2117, 1.1399)
FAMILYCOLD = (1.5282, 1.5445, 1.5589, 1.5129)


def figure1() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.8), gridspec_kw={"width_ratios": [1.55, 1]})
    labels = list(WITHIN)
    sequence = [WITHIN[k][0] for k in labels]
    pair = [WITHIN[k][1] for k in labels]
    y = np.arange(len(labels))
    height = 0.36
    axes[0].barh(y + height / 2, sequence, height, color="#2b6cb0", label="sequence overlap")
    axes[0].barh(y - height / 2, pair, height, color="#c53030", label="exact pair overlap")
    for yi, value in zip(y + height / 2, sequence):
        axes[0].text(value + 1.5, yi, f"{value:.1f}%", va="center", fontsize=8)
    for yi, value in zip(y - height / 2, pair):
        axes[0].text(value + 1.5, yi, f"{value:.1f}%", va="center", fontsize=8)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels, fontsize=9)
    axes[0].set_xlim(0, 112)
    axes[0].set_xlabel("test-set overlap (%)", fontsize=9)
    axes[0].set_title("A  Within-corpus leakage", fontsize=10, loc="left", fontweight="bold")
    axes[0].legend(fontsize=8, frameon=False, loc="lower right")
    axes[0].spines[["top", "right"]].set_visible(False)

    labels2 = list(CROSS)
    values = [CROSS[k] for k in labels2]
    x = np.arange(len(labels2))
    axes[1].bar(x, values, 0.55, color="#4a5568")
    for xi, value in zip(x, values):
        axes[1].text(xi, value + 1.8, f"{value:.1f}%", ha="center", fontsize=9)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels2, fontsize=8)
    axes[1].set_ylim(0, 100)
    axes[1].set_ylabel("sharing a UniKP 30/80 family (%)", fontsize=9)
    axes[1].set_title("B  Cross-corpus family sharing", fontsize=10, loc="left", fontweight="bold")
    axes[1].spines[["top", "right"]].set_visible(False)

    fig.tight_layout()
    fig.savefig(OUT / "fig1_leakage_audit.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def figure3() -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    x = np.arange(len(MEMBERS))
    width = 0.36
    ax.bar(x - width / 2, OFFICIAL, width, color="#2b6cb0", label="official split (leaky)")
    ax.bar(x + width / 2, FAMILYCOLD, width, color="#c53030", label="family-cold (20% clusters)")
    for xi, value in zip(x - width / 2, OFFICIAL):
        ax.text(xi, value + 0.015, f"{value:.3f}", ha="center", fontsize=8)
    for xi, value in zip(x + width / 2, FAMILYCOLD):
        ax.text(xi, value + 0.015, f"{value:.3f}", ha="center", fontsize=8)
    for xi, before, after in zip(x, OFFICIAL, FAMILYCOLD):
        ax.annotate(f"+{after - before:.3f}", xy=(xi, max(before, after) + 0.075),
                    ha="center", fontsize=8, color="#742a2a")
    ax.set_xticks(x)
    ax.set_xticklabels(MEMBERS, fontsize=9)
    ax.set_ylabel("test RMSE (log10 kcat)", fontsize=9)
    ax.set_ylim(1.05, 1.75)
    ax.set_title("Leakage-controlled evaluation removes the apparent gain", fontsize=10, loc="left")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_familycold_degradation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    figure1()
    figure3()
    print("wrote fig1_leakage_audit.png and fig3_familycold_degradation.png")
