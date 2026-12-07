"""Prueba de malla del techo (vapor), LF 0,9, casos B y C de scripts/corridas_sol_mejillones.py.

Pregunta: la discrepancia entre el calor que las ecuaciones discretas del vapor reciben por el
techo y el Q_roof diagnosticado, ¿cambia al refinar dz?

  F_techo,d = k_V,avg A_T (T_N - T_{N-1}) / dz     flujo que recibe el nodo interior N-1 (tank.py:357, 366)
  Q_roof    = U_roof A_T (T_sol,t - T_N)            diagnostico de tank.py:760 (= flujo Robin de 2o orden)
  F_techo,2 = k_V,avg A_T (3T_N - 4T_{N-1} + T_{N-2}) / (2 dz)   gradiente de 2o orden (debe ~ Q_roof)
  Discrepancia = F_techo,d - Q_roof  (en el continuo ~ -k A_T (dz/2) T''(techo): se espera ~ dz)

Mallas: 'dz1' = la actual (DZ = 0,05 m nominal, n_z = 1 + round(l_V/DZ));
        'dz2' = doble de intervalos en z (n_z' = 2(n_z - 1) + 1; los nodos de dz1 se conservan).
La malla radial de la pared (DR) no se cambia: solo se prueba el vapor.
Mismos parametros que corridas_sol_mejillones.py (se reutiliza construir_caso). Mismo t_f en las 4 corridas.
Promedios del ultimo dia por trapecio sobre la salida horaria [t_f - 24 h, t_f].
No modifica tank.py. No sobrescribe: si alguna salida existe, se detiene ANTES de simular.

Uso:  python scripts/prueba_malla_techo.py                  (240 h)
      python scripts/prueba_malla_techo.py --horas 72       (version corta)
      python scripts/prueba_malla_techo.py --solo-verificar (arma los tanques y muestra mallas; no simula)
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
import corridas_sol_mejillones as cs                    # construir_caso(), funciones_sol(), CASOS
cb = cs.cb                                              # caso_base_mejillones: parametros

# =========================== PARAMETROS ===========================
LF       = 0.9
CASOS    = ["B", "C"]                # B: Robin sin sol; C: Robin con sol
MALLAS   = {"dz1": 1, "dz2": 2}      # factor de refinamiento en z (intervalos x factor)
HORAS    = 240                       # h (se cambia con --horas)
OUT_DIR  = ROOT / "Results" / "Mejillones" / "malla"
# ==================================================================


def refinar_z(tk, factor):
    """z_grid con factor veces mas intervalos; los nodos originales se conservan."""
    n0 = len(tk.z_grid)
    tk.z_grid = np.linspace(0, 1, factor * (n0 - 1) + 1)
    return tk


def diagnostico_techo(tk):
    """Series [W] en cada instante guardado: F_techo,d, F_techo,2, Q_roof y T_N - T_{N-1}."""
    d = tk.data
    t = d["Time"]
    TV = d["T_V_raw"]                                   # (n_z, n_t)
    z = tk.z_grid
    l_L = d["V_L"] / tk.A_T
    F_d, F_2 = np.zeros(len(t)), np.zeros(len(t))
    for i in range(len(t)):
        T = TV[:, i]
        tk.cryogen.update_k_V(z, T)                     # k_V,avg como en la EDO (Simpson sobre el perfil)
        k = tk.cryogen.k_V_avg
        dz = (z[1] - z[0]) * (tk.l - l_L[i])            # [m]
        F_d[i] = k * tk.A_T * (T[-1] - T[-2]) / dz
        F_2[i] = k * tk.A_T * (3 * T[-1] - 4 * T[-2] + T[-3]) / (2 * dz)
    return pd.DataFrame({"Time": t, "F_techo_d_W": F_d, "F_techo_2_W": F_2, "Q_roof_W": d["Q_roof"],
                         "dif_Fd_Qroof_W": F_d - d["Q_roof"], "T_N_K": TV[-1], "TN_menos_TN1_K": TV[-1] - TV[-2],
                         "BOG_kgh": d["BOG"] * 3600})


def media_ultimo_dia(y, t):
    m = t >= t[-1] - 86400 - 1e-6
    return np.trapezoid(y[m], t[m]) / 86400


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--horas", type=int, default=HORAS)
    ap.add_argument("--solo-verificar", action="store_true", help="arma los tanques y muestra mallas; no simula")
    args = ap.parse_args()
    h = args.horas

    tag = f"LF{round(LF * 100)}"
    salidas = {(c, m): (OUT_DIR / f"{tag}_{c}_{m}_{h}h.csv", OUT_DIR / f"{tag}_{c}_{m}_{h}h_techo.csv")
               for m in MALLAS for c in CASOS}
    res_csv = OUT_DIR / f"resumen_malla_techo_{tag}_{h}h.csv"
    existentes = [p for par in salidas.values() for p in par if p.exists()] + ([res_csv] if res_csv.exists() else [])
    if existentes:
        raise FileExistsError("No se sobrescribe; ya existen: " + ", ".join(map(str, existentes)))

    I_p, I_t = cs.funciones_sol()

    if args.solo_verificar:
        for (c, m), (f, _) in salidas.items():
            tk = refinar_z(cs.construir_caso(LF, c, I_p, I_t), MALLAS[m])
            dz = (tk.z_grid[1] - tk.z_grid[0]) * tk.l_V
            print(f"{c} {m}: n_z = {len(tk.z_grid)}, dz(t=0) = {dz:.5f} m, n_r = {len(tk.r_grid)}, "
                  f"roof_BC = {tk.roof_BC}, U_roof = {tk.U_roof:.5g}, alpha = {tk.alpha_sol} -> {f.name}")
        print(f"resumen -> {res_csv.name}; t_f = {h} h. No se simulo nada.")
        return

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    resumen = []
    t_total = time.perf_counter()
    for m in MALLAS:                                     # primero la malla actual (mas rapida)
        for c in CASOS:
            out_csv, techo_csv = salidas[(c, m)]
            tk = refinar_z(cs.construir_caso(LF, c, I_p, I_t), MALLAS[m])
            dz0 = (tk.z_grid[1] - tk.z_grid[0]) * tk.l_V
            print(f"\n=== {tag} caso {c}, malla {m}: n_z = {len(tk.z_grid)}, dz(t=0) = {dz0:.4f} m, {h} h ===", flush=True)
            t0 = time.perf_counter()
            tk.evaporate(3600 * h)
            t_sim = time.perf_counter() - t0
            tk.export_data(str(out_csv))

            serie = diagnostico_techo(tk)
            serie.to_csv(techo_csv, index=False)
            t = serie["Time"].to_numpy()
            fila = {"LF": LF, "caso": c, "malla": m, "n_z": len(tk.z_grid), "dz_t0_m": dz0, "t_f_h": h,
                    "t_sim_s": t_sim}
            for col in ["F_techo_d_W", "F_techo_2_W", "Q_roof_W", "dif_Fd_Qroof_W", "T_N_K", "TN_menos_TN1_K", "BOG_kgh"]:
                fila[col + "_med_ult_dia"] = media_ultimo_dia(serie[col].to_numpy(), t)
            fila["dif_rel_Qroof"] = fila["dif_Fd_Qroof_W_med_ult_dia"] / fila["Q_roof_W_med_ult_dia"]
            resumen.append(fila)
            pd.DataFrame(resumen).to_csv(res_csv, index=False)   # se guarda tras cada corrida
            print(f"  t_sim = {t_sim/60:.1f} min; ultimo dia: F_techo,d = {fila['F_techo_d_W_med_ult_dia']:.2f} W, "
                  f"Q_roof = {fila['Q_roof_W_med_ult_dia']:.2f} W, dif = {fila['dif_Fd_Qroof_W_med_ult_dia']:+.2f} W; "
                  f"BOG = {fila['BOG_kgh_med_ult_dia']:.4f} kg/h", flush=True)

    # Razon de convergencia de la discrepancia: dif(dz1)/dif(dz2) ~ 2 si es de orden dz
    tab = pd.DataFrame(resumen)
    print("\nRazon dif(dz1)/dif(dz2) y cambio del BOG medio:")
    for c in CASOS:
        r1 = tab[(tab.caso == c) & (tab.malla == "dz1")].iloc[0]
        r2 = tab[(tab.caso == c) & (tab.malla == "dz2")].iloc[0]
        razon = r1["dif_Fd_Qroof_W_med_ult_dia"] / r2["dif_Fd_Qroof_W_med_ult_dia"]
        dB = r2["BOG_kgh_med_ult_dia"] / r1["BOG_kgh_med_ult_dia"] - 1
        print(f"  {c}: dif dz1 = {r1['dif_Fd_Qroof_W_med_ult_dia']:+.2f} W, dz2 = {r2['dif_Fd_Qroof_W_med_ult_dia']:+.2f} W, "
              f"razon = {razon:.3f}; BOG dz2/dz1 - 1 = {100*dB:+.4f} %")
    print(f"\nTiempo total: {(time.perf_counter() - t_total)/60:.1f} min. Resultados en {OUT_DIR}")


if __name__ == "__main__":
    main()
