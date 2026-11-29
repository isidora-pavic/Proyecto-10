"""Balance de masa del caso base Mejillones a partir de resultados YA guardados (no simula).

eps = [(m0 - mf) - int_0^tf BOG dt] / (m0 - mf)          (total)
eps_L = [rho_L (V_L0 - V_Lf) - int_0^tf B_L dt] / (rho_L dV_L)   (solo liquido)

Variantes:
  horario   : trapecios sobre la grilla de 3600 s (caso_base_LFxx_240h.csv)
  combinado : 0-1 h con la salida fina de 60 s (tramo_fino_LFxx_3h_dt60.npz) + 1-240 h horario
  area d_i  : B_L y BOG tal como los reconstruye tank.py (Q_L con A_int = pi d_i l_L, tank.py:665)
  area d_o  : Q_L escalado por d_o/d_i, consistente con la EDO (A_L = pi d_o l LF, tank.py:820).
              Q_Vw ya usa d_o (tank.py:688); Q_b y Q_VL usan A_T: no se escalan.
No modifica tank.py.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cryoevap.cryogens import Cryogen

# =========================== PARAMETROS ===========================
# Deben coincidir con scripts/caso_base_mejillones.py
V_TANK  = 25000.0     # m3   enunciado, Volta MAE
A_RATIO = 0.5         # -    H/D, igual a Yu (hipotesis)
E_WALL  = 0.4572      # m    espesor perlita, Yu
P_OP    = 101325      # Pa   isobarico, Yu
LF_LIST = [0.9, 0.7]  # -    corridas guardadas
T_FINO_H = 1          # h    tramo inicial que se toma de la salida fina

DIR     = ROOT / "Results" / "Mejillones"
OUT_CSV = DIR / "balance_masa_240h.csv"
# ==================================================================

d_i = ((4 * V_TANK) / (np.pi * A_RATIO)) ** (1 / 3)
d_o = d_i + 2 * E_WALL
FAC = d_o / d_i
nh3 = Cryogen(name="ammonia")
nh3.set_coolprops(P_OP)
RHO_L, DH_LV = nh3.rho_L, nh3.h_V - nh3.h_L


def series(t, B_L, BOG, Q_L, area):
    """Devuelve B_L y BOG [kg/s] con el area de pared pedida ('d_i' o 'd_o')."""
    dB = (FAC - 1) * Q_L / DH_LV if area == "d_o" else 0.0
    return B_L + dB, BOG + dB


def trap(y, t, t_a, t_b):
    m = (t >= t_a) & (t <= t_b)
    return np.trapezoid(y[m], t[m])


if OUT_CSV.exists():
    raise FileExistsError(f"{OUT_CSV} ya existe; no se sobrescribe")

res = pd.read_csv(DIR / "resumen_caso_base_240h.csv").set_index("LF")
filas = []
for LF in LF_LIST:
    tag = f"LF{int(round(LF * 100))}"
    h = pd.read_csv(DIR / f"caso_base_{tag}_240h.csv")
    th = h["Time"].to_numpy()
    t_f = th[-1]
    dm = res.loc[LF, "m0-mf_kg"]                       # precision completa (caso_base_mejillones.py)
    dm_L = RHO_L * (h["V_L"].iloc[0] - h["V_L"].iloc[-1])   # V_L del CSV: 6 cifras
    res_VL = 0.05 * RHO_L / dm_L                          # +-0,05 m3 de redondeo en V_L final

    f_npz = DIR / f"tramo_fino_{tag}_3h_dt60.npz"
    fino = np.load(f_npz) if f_npz.exists() else None
    t1 = 3600 * T_FINO_H

    for area in ("d_i", "d_o"):
        BLh, BOGh = series(th, h["B_L"].to_numpy(), h["BOG"].to_numpy(), h["Q_L"].to_numpy(), area)
        variantes = {"horario": (np.trapezoid(BOGh, th), np.trapezoid(BLh, th), np.nan)}
        if fino is not None:
            tf = fino["Time"]
            BLf, BOGf = series(tf, fino["B_L"], fino["BOG"], fino["Q_L"], area)
            I_BOG = trap(BOGf, tf, 0, t1) + trap(BOGh, th, t1, t_f)
            I_BL = trap(BLf, tf, 0, t1) + trap(BLh, th, t1, t_f)
            dmL1 = RHO_L * (fino["V_L"][0] - fino["V_L"][tf == t1][0])
            eps_1h = (dmL1 - trap(BLf, tf, 0, t1)) / dmL1
            variantes["combinado"] = (I_BOG, I_BL, eps_1h)
        for nombre, (I_BOG, I_BL, eps_1h) in variantes.items():
            filas.append({"LF": LF, "grilla": nombre, "area_pared": area,
                          "m0-mf_kg": dm, "int_BOG_kg": I_BOG, "eps_total": (dm - I_BOG) / dm,
                          "rhoL_dVL_kg": dm_L, "int_BL_kg": I_BL, "eps_liq": (dm_L - I_BL) / dm_L,
                          "res_VL_liq": res_VL, "eps_liq_1a_hora_fina": eps_1h})

tabla = pd.DataFrame(filas)
print(f"d_o/d_i = {FAC:.6f} ; rho_L = {RHO_L:.4f} kg/m3 ; dH_LV = {DH_LV:.1f} J/kg")
print("eps_liq usa V_L del CSV (6 cifras): incertidumbre +-res_VL\n")
pd.set_option("display.float_format", "{:.4e}".format)
print(tabla.to_string(index=False))
tabla.to_csv(OUT_CSV, index=False)
print(f"\nGuardado en {OUT_CSV}")
