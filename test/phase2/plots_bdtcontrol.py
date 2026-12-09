# Figuras resumen de la validación del BDT (9-dic): lee data/dataMC_bdtcontrol_{3,6,7}GeV_d01i.log; la deriva por run, con los números de los perfiles del 9-dic (notas)
import re, sys, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D = os.path.expanduser("~/Documents/Work/DUNE/analysis/PDSP/claude/files/minitrees/data")
OUT = os.path.expanduser("~/Documents/Work/DUNE/analysis/PDSP/claude/plots/bdtcontrol")
COL = {3: "#257de0", 6: "#f47230", 7: "#00b894"}; MK = {3: "o", 6: "s", 7: "^"}
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})

def parse(e):
    txt = open(f"{D}/dataMC_bdtcontrol_{e}GeV_d01i.log").read()
    blocks = txt.split("=== ")[1:]
    res = {}
    for name, b in zip(["cos", "prot"], blocks):
        scan = re.findall(r"^\s+(-?\d\.\d\d)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+) \+- ([\d.]+)", b, re.M)
        tail = {}
        m = re.search(r"en la cola.*?\n((?:\s+\S+\s+\S+\s+\S+\s+\S+\n)+)", b)
        if m:
            for l in m.group(1).strip("\n").split("\n"):
                p = l.split(); tail[p[0]] = float(p[3])
        nom = re.search(r"datos/MC ([\d.]+) \+- ([\d.]+)", b)
        res[name] = dict(scan=[(float(a), float(r), float(er)) for a, _, _, r, er in scan], tail=tail, nom=(float(nom.group(1)), float(nom.group(2))))
    return res
R = {e: parse(e) for e in (3, 6, 7)}

# --- Figura 1: datos/MC de la fracción sobre el umbral frente al umbral
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
for ax, s, t in zip(axs, ["cos", "prot"], ["Stopping cosmic μ", "Stopping secondary protons"]):
    for e in (3, 6, 7):
        x = [a for a, r, er in R[e][s]["scan"]]; y = [r for a, r, er in R[e][s]["scan"]]; ye = [er for a, r, er in R[e][s]["scan"]]
        ax.errorbar([xx + (e - 6) * 0.004 for xx in x], y, yerr=ye, color=COL[e], marker=MK[e], ms=7, lw=2, capsize=2, label=f"{e} GeV")
    ax.axhline(1, color="#555", lw=1, ls="--"); ax.axvline(0.18, color="#999", lw=1, ls=":")
    ax.text(0.183, 0.80, "cut 0.18", color="#555", fontsize=9)
    ax.set_title(t); ax.set_xlabel("BDT threshold t")
    ax.set_ylim(0.75, 1.65)
axs[0].set_ylabel("Data/MC of fraction with BDT > t")
axs[0].legend(frameon=False, loc="upper left")
fig.suptitle("BDT validation: fraction above threshold, data/MC (MC normalised to the same number of candidates)", fontsize=12)
fig.tight_layout(); fig.savefig(f"{OUT}/1_frac_vs_threshold.png", dpi=130)

# --- Figura 2: datos/MC de la media de cada entrada en la cola (BDT > 0,10), 3 y 6 GeV
vars_ = ["as_mean5_cal", "k_dedx", "k_n", "cnn_michel", "michel_own", "nmich10", "dedx_stop", "ar_charge10_cal", "intpeak"]
fig, axs = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
for ax, s, t in zip(axs, ["cos", "prot"], ["Stopping cosmic μ, BDT > 0.10", "Stopping secondary protons, BDT > 0.10"]):
    for e in (3, 6):
        y = list(range(len(vars_)))
        ax.plot([R[e][s]["tail"].get(v, float("nan")) for v in vars_], [yy + (0.12 if e == 6 else -0.12) for yy in y], MK[e], color=COL[e], ms=9, ls="none", label=f"{e} GeV")
    ax.axvline(1, color="#555", lw=1, ls="--"); ax.axvspan(0.95, 1.05, color="#f0f0f0", zorder=0)
    ax.set_yticks(range(len(vars_))); ax.set_yticklabels(vars_); ax.invert_yaxis()
    ax.set_xlim(0.8, 1.25); ax.set_xlabel("Data/MC of the mean, candidates in the BDT tail"); ax.set_title(t)
axs[0].legend(frameon=False, loc="lower right")
fig.suptitle("Which BDT inputs differ in the tail (grey band: ±5 %)", fontsize=12)
fig.tight_layout(); fig.savefig(f"{OUT}/2_tail_inputs.png", dpi=130)

# --- Figura 3: deriva de la calibración de datos (cósmicos que paran, x < 0)
runs = {7: [(5141, 3.708), (5143, 3.809), (5145, 3.703), (5146, 3.734), (5152, 3.833), (5181, 3.542), (5185, 3.551), (5190, 3.569), (5194, 3.606), (5199, 3.533), (5203, 3.550), (5204, 3.507), (5815, 3.137)],
        6: [(5758, 3.362), (5759, 3.323), (5760, 3.292), (5762, 3.300), (5765, 3.290), (5766, 3.292), (5768, 3.211), (5769, 3.292), (5770, 3.259), (5771, 3.241), (5772, 3.242), (5773, 3.221), (5774, 3.229), (5775, 3.203), (5776, 3.224)],
        3: [(5777, 3.172), (5778, 3.181), (5779, 3.152), (5780, 3.140), (5783, 3.135), (5784, 3.129), (5785, 3.135), (5786, 3.131), (5788, 3.092), (5791, 3.062), (5794, 3.115), (5796, 3.095), (5797, 3.115)]}
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[1.3, 1]))
ax = axs[0]; i = 0; ticks = []
for e in (7, 6, 3):
    for r, v in runs[e]:
        ax.plot(i, v, MK[e], color=COL[e], ms=8); ticks.append((i, r)); i += 1
    i += 1
for e, lab in ((7, "7 GeV runs (Oct 2018)"), (6, "6 GeV runs"), (3, "3 GeV runs")):
    ax.plot([], [], MK[e], color=COL[e], ms=8, label=lab)
ax.axhline(3.30, color="#333", lw=1.5, ls="--"); ax.text(i - 1, 3.31, "MC (6 GeV) 3.30", ha="right", va="bottom", fontsize=9)
ax.set_xticks([t for t, r in ticks]); ax.set_xticklabels([str(r) for t, r in ticks], rotation=90, fontsize=8)
ax.set_ylabel("mean dE/dx in the last 5 cm (MeV/cm)"); ax.set_title("Stopping cosmic μ (stop at x < 0), per run")
ax.legend(frameon=False, loc="upper right")
ax = axs[1]
xc = [-325, -275, -225, -175, -125, -75, -25]
prof = {"run 5145 (7 GeV)": ([3.172, 3.237, 3.338, 3.442, 3.674, 3.822], COL[7], "^", "-"),
        "run 5204 (7 GeV)": ([3.457, 3.274, 3.330, 3.245, 3.530, 3.566], COL[7], "v", ":"),
        "runs 5770-71 (6 GeV)": ([3.170, 3.196, 3.174, 3.191, 3.230, 3.290], COL[6], "s", "-"),
        "run 5786 (3 GeV)": ([3.272, 3.189, 3.154, 3.120, 3.092, 3.156], COL[3], "o", "-"),
        "MC 6 GeV": ([3.386, 3.310, 3.300, 3.236, 3.102, 3.331], "#333333", "D", "--")}
for lab, (v, c, m, ls) in prof.items():
    ax.plot(xc[1:], v, marker=m, color=c, ls=ls, lw=2, ms=7, label=lab)
ax.set_xlabel("x of the stop (cm)   [APA at −360, cathode at 0]"); ax.set_ylabel("mean dE/dx in the last 5 cm (MeV/cm)")
ax.set_title("Same, vs drift coordinate"); ax.legend(frameon=False, fontsize=9, loc="upper left")
fig.suptitle("Data calibration drifts with run: early (7 GeV) runs read ~10-15 % high, growing towards the cathode", fontsize=12)
fig.tight_layout(); fig.savefig(f"{OUT}/3_calibration_drift.png", dpi=130)
print("ok")
