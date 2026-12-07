"""Diagnostico del techo a partir de corridas YA guardadas (no simula, no modifica tank.py).

Lee:      Results/Mejillones/corridas_sol/LF90_{A,B,C}_240h.csv y LF70_{A,B,C}_300h.csv
Escribe:  Results/Mejillones/diagnostico_techo/
            residuo_robin_series.csv       una fila por corrida e instante guardado (cada 1 h)
            residuo_robin_horas.csv        residuo de Robin en horas seleccionadas, por corrida
            balance_techo_ultimo_dia.csv   medias del ultimo dia (trapecio): flujos del techo y fraccion de Q_roof
No sobrescribe: si alguna salida existe, se detiene ANTES de calcular.

Definiciones (tank.py: sys_temperature, lineas 345 y 374-396; _reconstruct, lineas 756-762):
  dz       = dzeta (l - l_L)                                     [m]
  k_V,avg  = Simpson de k_V(T(zeta)) en zeta in [0, 1]           [W/m/K]
  Bi       = U_roof dz / k_V,avg                                 [-]
  r        = (3 + 2Bi) T_N - 2Bi T_sol,t - 4 T_{N-1} + T_{N-2}   [K]   residuo de Robin (0 si se cumple)
  Q_roof   = U_roof A_T (T_sol,t - T_N)                          [W]   diagnostico del modelo (columna del CSV)
  F_techo,d = k_V,avg A_T (T_N - T_{N-1}) / dz                   [W]   calor que recibe el nodo N-1 (el que conservan las EDO)
  F_techo,2 = k_V,avg A_T (3T_N - 4T_{N-1} + T_{N-2}) / (2 dz)   [W]   gradiente de 2o orden de la BC
  Identidad: F_techo,2 - Q_roof = k_V,avg A_T r / (2 dz)
  Calor que entra = -Q_env_w + Q_V + Q_roof + Q_b                [W]   (Q_env_w < 0 cuando entra)

Uso:  python scripts/diagnostico_techo.py
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import CoolProp.CoolProp as CP
from scipy.integrate import simpson

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
import corridas_sol_mejillones as cs                   # construir_caso(), funciones_sol(); no simula
cb = cs.cb

# =========================== PARAMETROS ===========================
IN_DIR   = ROOT / "Results" / "Mejillones" / "corridas_sol"
OUT_DIR  = ROOT / "Results" / "Mejillones" / "diagnostico_techo"
CORRIDAS = {0.9: 240, 0.7: 300}                          # LF: horas (nombres de corridas_sol_mejillones.py)
CASOS    = ["A", "B", "C"]                               # A: Neumann (sin residuo de Robin); B y C: Robin
HORAS_R  = [1, 3, 6, 12, 24, 48, 72, 120, 240, 300]      # h, horas para la tabla del residuo
# ==================================================================


def k_V_avg(tk, T):
    """k_V,avg como en la EDO, pero con T >= T_sat + 1e-3 K en todos los nodos (como tank.py:384).
    Motivo: el CSV guarda T con 6 cifras (239,834 < T_sat = 239,8343 K) y CoolProp devolveria la
    conductividad del LIQUIDO en los nodos redondeados bajo T_sat (pasa en t = 0)."""
    c = tk.cryogen
    T_k = np.maximum(T, c.T_sat + 1e-3)
    return simpson(CP.PropsSI("L", "P", c.P, "T", T_k, c.name), x=tk.z_grid)


def series_techo(tk, d, LF, caso):
    """Residuo de Robin y flujos del techo en cada instante guardado."""
    t = d["Time"].to_numpy()
    TV = d[[k for k in d.columns if k.startswith("T_V_raw_")]].to_numpy()   # (n_t, n_z)
    if TV.shape[1] != len(tk.z_grid):
        raise ValueError(f"n_z del CSV ({TV.shape[1]}) distinto de la malla ({len(tk.z_grid)})")
    dzeta = tk.z_grid[1] - tk.z_grid[0]
    l_L = d["V_L"].to_numpy() / tk.A_T
    T_st = tk.T_sol_t(t)
    filas = []
    for i in range(len(t)):
        T = TV[i]
        k = k_V_avg(tk, T)
        dz = dzeta * (tk.l - l_L[i])
        Bi = tk.U_roof * dz / k
        robin = tk.roof_BC == "Robin" and tk.U_roof != 0
        r = (3 + 2 * Bi) * T[-1] - 2 * Bi * T_st[i] - 4 * T[-2] + T[-3] if robin else np.nan
        filas.append({"LF": LF, "caso": caso, "Time_s": t[i], "t_h": t[i] / 3600,
                      "hora_reloj": (cb.T0_H + t[i] / 3600) % 24, "k_V_avg": k, "dz_m": dz, "Bi": Bi,
                      "T_sol_t_K": T_st[i], "T_N_K": T[-1], "r_robin_K": r,
                      "Q_roof_W": d["Q_roof"].iloc[i],
                      "F_techo_d_W": k * tk.A_T * (T[-1] - T[-2]) / dz,
                      "F_techo_2_W": k * tk.A_T * (3 * T[-1] - 4 * T[-2] + T[-3]) / (2 * dz)})
    s = pd.DataFrame(filas)
    s["dif_Fd_Qroof_W"] = s["F_techo_d_W"] - s["Q_roof_W"]
    s["dif_F2_Qroof_W"] = s["F_techo_2_W"] - s["Q_roof_W"]
    return s


def media_ultimo_dia(y, t):
    """Media por trapecio en [t_f - 24 h, t_f] (25 puntos horarios)."""
    m = t >= t[-1] - 86400 - 1e-6
    return np.trapezoid(y[m], t[m]) / 86400


def main():
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()

    # ---- Bloque 1: no sobrescribir ----
    salidas = {n: OUT_DIR / f"{n}.csv" for n in ("residuo_robin_series", "residuo_robin_horas",
                                                  "balance_techo_ultimo_dia")}
    existentes = [p for p in salidas.values() if p.exists()]
    if existentes:
        raise FileExistsError("No se sobrescribe; ya existen: " + ", ".join(map(str, existentes)))

    # ---- Bloque 2: series por corrida ----
    I_p, I_t = cs.funciones_sol()
    series, balance = [], []
    for LF, h in CORRIDAS.items():
        for caso in CASOS:
            f = IN_DIR / f"LF{round(LF * 100)}_{caso}_{h}h.csv"
            print(f"Leyendo {f.name}", flush=True)
            d = pd.read_csv(f)
            tk = cs.construir_caso(LF, caso, I_p, I_t)      # mismos parametros que la corrida; no se llama evaporate
            s = series_techo(tk, d, LF, caso)
            series.append(s)

            # ---- Bloque 3: medias del ultimo dia y fraccion de Q_roof ----
            t = d["Time"].to_numpy()
            M = lambda y: media_ultimo_dia(np.asarray(y, dtype=float), t)
            Q_wet, Q_V, Q_roof, Q_b = M(-d["Q_env_w"]), M(d["Q_V"]), M(d["Q_roof"]), M(d["Q_b"])
            F_d, F_2 = M(s["F_techo_d_W"]), M(s["F_techo_2_W"])
            E_in = Q_wet + Q_V + Q_roof + Q_b
            E_in_d = E_in - Q_roof + F_d                     # con el calor discreto en vez de Q_roof
            balance.append({"LF": LF, "caso": caso, "t_f_h": h,
                            "Q_pared_mojada_W": Q_wet, "Q_V_W": Q_V, "Q_roof_W": Q_roof, "Q_b_W": Q_b,
                            "calor_entra_W": E_in, "F_techo_d_W": F_d, "F_techo_2_W": F_2,
                            "dif_Fd_Qroof_W": F_d - Q_roof, "dif_F2_Qroof_W": F_2 - Q_roof,
                            "r_robin_med_K": M(s["r_robin_K"]) if caso != "A" else np.nan,
                            "frac_Q_roof": Q_roof / E_in, "frac_F_techo_d": F_d / E_in_d,
                            "BOG_kgh": M(d["BOG"] * 3600)})

    # ---- Bloque 4: tabla del residuo en horas seleccionadas (sin t = 0) ----
    S = pd.concat(series, ignore_index=True)
    horas = []
    for (LF, caso), g in S[S["caso"] != "A"].groupby(["LF", "caso"], sort=False):
        fila = {"LF": LF, "caso": caso}
        for hh in HORAS_R:
            if hh <= g["t_h"].max() + 1e-9:
                fila[f"r_{hh}h_K"] = g.loc[(g["t_h"] - hh).abs().idxmin(), "r_robin_K"]
        g1 = g[g["t_h"] > 0]
        fila["max_abs_r_t>0_K"] = g1["r_robin_K"].abs().max()
        horas.append(fila)
    H = pd.DataFrame(horas)
    B = pd.DataFrame(balance)

    # ---- Bloque 5: escribir y mostrar ----
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    S.to_csv(salidas["residuo_robin_series"], index=False)
    H.to_csv(salidas["residuo_robin_horas"], index=False)
    B.to_csv(salidas["balance_techo_ultimo_dia"], index=False)
    pd.set_option("display.width", 250)
    print("\nResiduo de Robin [K]:")
    print(H.to_string(index=False, float_format=lambda x: f"{x:+.3f}"))
    print("\nUltimo dia (trapecio):")
    print(B[["LF", "caso", "calor_entra_W", "Q_roof_W", "F_techo_d_W", "F_techo_2_W", "dif_Fd_Qroof_W",
             "dif_F2_Qroof_W", "r_robin_med_K", "frac_Q_roof", "frac_F_techo_d", "BOG_kgh"]]
          .to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    print(f"\nResultados en {OUT_DIR}")


if __name__ == "__main__":
    main()
