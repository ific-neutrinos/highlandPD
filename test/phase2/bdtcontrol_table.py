#!/usr/bin/env python3
# Tabla de validación del BDT (9-dic-2026): fracción sobre el corte datos/MC en las muestras de control (cósmicos y protones
# que paran) para cada momento, sin corrección, con la corrección nominal (media de las semillas) y con cada variación; el
# sistemático del dE/dx = la mayor desviación de las variaciones respecto al nominal (por lado), sumando en cuadratura la
# dispersión entre semillas (ruido del smearing del MC). Lee los logs de run_bdtcontrol_var.sh.
#   python3 bdtcontrol_table.py bdtvar [3 6 7]
import re, sys, glob, statistics as st

d = sys.argv[1]
moms = sys.argv[2:] or ["3", "6", "7"]
pat = re.compile(r"fracción BDT > corte: MC ([\d.]+) \+- ([\d.]+), datos ([\d.]+) \+- ([\d.]+), datos/MC ([\d.]+) \+- ([\d.]+)")

def read(f):
    try: r = [tuple(map(float, m.groups())) for m in pat.finditer(open(f).read())]
    except FileNotFoundError: return None
    return r if len(r) == 2 else None   # (cósmicos, protones)

samples = ["cósmicos", "protones"]
variations = [("hit05", "smearing por hit x0,5"), ("hit15", "smearing por hit x1,5"), ("trk0", "por traza 0"), ("trk15", "por traza x1,5"), ("anc_up", "ancla MIP +0,7 %"), ("anc_dn", "ancla MIP -0,7 %")]
# 10-dic: variaciones sacadas de las medidas (run_bdtcontrol_var2.sh): se usan si existen sus logs
import os
if glob.glob(f"{d}/*GeV_trk_up.log"):
    variations = [("trk_up", "por traza +0,005"), ("trk_dn", "por traza -0,005"), ("hit_alt", "por hit, estimador alt."),
                  ("hit_mir", "por hit, espejo"), ("scl_up", "escala r_Q +0,5 %"), ("scl_dn", "escala r_Q -0,5 %"),
                  ("anc_up", "ancla MIP +0,7 %"), ("anc_dn", "ancla MIP -0,7 %")]
for P in moms:
    raw = read(f"{d}/{P}GeV_raw.log")
    seeds = [r for r in (read(f) for f in sorted(glob.glob(f"{d}/{P}GeV_nom_s*.log"))) if r]
    if not seeds: print(f"{P} GeV: sin logs"); continue
    print(f"\n=== {P} GeV (fracción BDT > corte, datos/MC) ===")
    print(f"{'':28s}" + "".join(f"{s:>22s}" for s in samples))
    if raw: print(f"{'sin corrección':28s}" + "".join(f"{raw[i][4]:>14.3f} +- {raw[i][5]:.3f}" for i in range(2)))
    cc = read(f"{d}/{P}GeV_ccal.log")
    if cc: print(f"{'solo unidades C_cal':28s}" + "".join(f"{cc[i][4]:>14.3f} +- {cc[i][5]:.3f}" for i in range(2)))
    nom = [st.mean(r[i][4] for r in seeds) for i in range(2)]
    sd = [st.stdev(r[i][4] for r in seeds) if len(seeds) > 1 else 0 for i in range(2)]
    stat = [seeds[0][i][5] for i in range(2)]
    r0 = read(f"{d}/{P}GeV_nom_s0.log"); ref0 = [r0[i][4] for i in range(2)] if r0 else None
    print(f"{'nominal (%d semillas)' % len(seeds):28s}" + "".join(f"{nom[i]:>14.3f} +- {stat[i]:.3f}" for i in range(2)))
    print(f"{'  dispersión de semillas':28s}" + "".join(f"{sd[i]:>22.3f}" for i in range(2)))
    up, dn = [sd[i]**2 for i in range(2)], [sd[i]**2 for i in range(2)]
    for tag, name in variations:
        r = read(f"{d}/{P}GeV_{tag}.log")
        if not r: print(f"{'  ' + name:28s}  (falta)"); continue
        # 10-dic: la variación usa la semilla de nom_s0: se compara con ese nominal (el ruido del smearing es común y se cancela)
        dv = [r[i][4] - (ref0[i] if ref0 else nom[i]) for i in range(2)]
        print(f"{'  ' + name:28s}" + "".join(f"{r[i][4]:>14.3f} ({dv[i]:+.3f})" for i in range(2)))
        for i in range(2):
            if dv[i] > 0: up[i] = max(up[i], dv[i]**2 + sd[i]**2)
            else: dn[i] = max(dn[i], dv[i]**2 + sd[i]**2)
    print(f"{'sistemático dE/dx':28s}" + "".join(f"{'+%.3f / -%.3f' % (up[i]**0.5, dn[i]**0.5):>22s}" for i in range(2)))
    print(f"{'nominal - 1 (en sigmas)':28s}" + "".join(
        f"{(nom[i] - 1)/((stat[i]**2 + max(up[i], dn[i]))**0.5):>22.1f}" for i in range(2)))
