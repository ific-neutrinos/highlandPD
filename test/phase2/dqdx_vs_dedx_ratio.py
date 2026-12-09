# Compara rodaja a rodaja el cociente datos/MC de la MPV de la Landau (par[1]) y de la FWHM de la convolución en carga
# (dQ/dx / C_cal, stopping_protons_angle.C con var = 1) y en dE/dx (var = 0), y predice el cociente en dE/dx desde el de
# carga con la cadena de cada muestra (MC: Box ArgoNeuT; datos: Box ArgoNeuT + RecombinationDataCorrection), E = 0,525 kV/cm.
# Se corre en files/minitrees con los logs stopping_protons_all_{q,e}_b6_2c.log (9-dic-2026).
import re,sys
def parse(f):
    out={}; cur=None; on=False
    for l in open(f):
        if '=== thetaXZ' in l: on=True; continue
        if on and '=== theta' in l and 'thetaXZ' not in l: break
        if not on: continue
        m=re.search(r'theta_\{XZ\} en \[(\d+), (\d+)\)',l)
        if m: cur=m.group(1)+'-'+m.group(2); out[cur]=[]; continue
        if cur and re.match(r'^ +[0-9.]+- ?[0-9.]+',l) and '|' in l:
            p=l.split('|'); a=p[0].split(); rr=''.join(a[:-2]) if len(a)>3 else a[0]+a[1]
            rr=re.match(r'([0-9.]+-[0-9.]+)',''.join(a)).group(1)
            b=p[1].split(); c=p[5].split()
            try: out[cur].append((rr,float(b[1]),float(b[2]),float(c[1])))
            except: out[cur].append((rr,None,None,None))
    return out
q=parse('stopping_protons_all_q_b6_2c.log'); e=parse('stopping_protons_all_e_b6_2c.log')
for k in q:
    print(f'theta_XZ {k}:   rr    | dQ: MPV_MC  r_MPV  r_FWHM | dE: MPV_MC  r_MPV  r_FWHM')
    for (rr,qm,qr,qf),(rr2,em,er,ef) in zip(q[k],e[k]):
        f=lambda x,fmt: (fmt%x) if x is not None else '   -  '
        print(f'   {rr:>10s} | {f(qm,"%6.2f")} {f(qr,"%6.3f")} {f(qf,"%6.3f")} | {f(em,"%6.2f")} {f(er,"%6.3f")} {f(ef,"%6.3f")}')
import math
rho,W,E=1.38877,23.6e-6,0.525
def f_old(Qe):  # dE/dx desde electrones/cm, Box ArgoNeuT (reco, MC y datos antes de la corrección)
    b=0.212/(rho*E); return (math.exp(b*W*Qe)-0.93)/b
def f_new(Qe):  # datos: reco + RecombinationDataCorrection (fórmula de la nota técnica)
    d0=f_old(Qe); return (0.995*math.exp(0.195/0.212*math.log(0.93+0.212*d0/(rho*E)))-0.92)*rho*E/0.195
print('\nPredicción de r_dE a partir de r_dQ: f_new(r_Q Q_MC)/f_old(Q_MC), E 0,525 kV/cm')
for k in q:
    print(f'theta_XZ {k}:  rr | r_dQ  r_dE medido  r_dE predicho  (medido - predicho)')
    for (rr,qm,qr,qf),(rr2,em,er,ef) in zip(q[k],e[k]):
        if None in (qm,qr,er): continue
        Q=qm*1e4; p=f_new(qr*Q)/f_old(Q)
        print(f'   {rr[:9]:>9s} | {qr:.3f}  {er:.3f}  {p:.3f}  ({er-p:+.3f})   dE_MC(Q) {f_old(Q):5.2f} vs MPV dE MC {em:5.2f}')
