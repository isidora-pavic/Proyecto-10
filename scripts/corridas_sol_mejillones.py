"""Corridas con radiacion solar, Mejillones (25.000 m3). Por cada LF, tres casos:
  A: techo Neumann (U_roof = 0), sin sol           -> igual al caso base
  B: techo Robin (U_roof = U_V), sin sol            -> referencia del techo conductor
  C: techo Robin (U_roof = U_V), sol en pared y techo
Efecto del sol = C - B; efecto de abrir el techo = B - A.
Mismos parametros que scripts/caso_base_mejillones.py (se reutiliza construir()).
Mismo t_f en A, B y C para cada LF. Ademas, por caso, un tramo fino de 3 h con salida
de 60 s (balance de masa de la primera hora, como balance_masa_mejillones.py).
No modifica tank.py. No sobrescribe: si alguna salida existe, se detiene ANTES de simular.

Uso:  python scripts/corridas_sol_mejillones.py                     (LF 0,9: 240 h; LF 0,7: 300 h)
      python scripts/corridas_sol_mejillones.py --horas 0.9=240 0.7=360
      python scripts/corridas_sol_mejillones.py --salida CARPETA   (escribe en CARPETA/Results/Mejillones/corridas_sol/)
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
import caso_base_mejillones as cb                      # construir(), balance_masa() y parametros
from cryoevap import solar
from cryoevap.datos_solar import cargar_datos, cargar_inia, mezclar

# =========================== PARAMETROS ===========================
HORAS    = {0.9: 240, 0.7: 300}  # h     duracion por LF (se cambia con --horas)
ALPHA    = 0.26                  # -     absortividad, pintura blanca tipica (Cengel Tabla 3-3); hipotesis
RHO_G    = 0.2                   # -     reflectividad del suelo, solo en la pared (hipotesis)
U_ROOF   = cb.U_V                # W/m2K techo Robin = U_V (hipotesis, pendiente con el supervisor)
H_O      = cb.H_ENV              # W/m2K h_o = h_env (mismo h con que se calculo U); solo se informa
DT_FINO  = 60                    # s     salida del tramo fino
T_FINO_H = 3                     # h     duracion del tramo fino
RUTA_EXP  = ROOT / "data" / "explorador_solar_mejillones_2016-12-21.csv"
RUTA_INIA = ROOT / "data" / "mejillones_inia_2025-12-21.csv"
OUT_DIR   = ROOT / "Results" / "Mejillones" / "corridas_sol"
#          caso: (roof_BC,   U_roof, con sol)
CASOS = {"A": ("Neumann", 0.0,    False),
         "B": ("Robin",   U_ROOF, False),
         "C": ("Robin",   U_ROOF, True)}
# ==================================================================


def funciones_sol():
    """I_pared(t) e I_techo(t) [W/m2] con t en s desde t0 = cb.T0_H (8,908 h reloj UTC-4).
    Datos: magnitud INIA 2025 + reparto directa/difusa del Explorador 2016 (mezclar).
    Geometria de solar.beta1 por defecto: d = 355 (21 dic), Mejillones."""
    datos = mezclar(cargar_datos(RUTA_EXP), cargar_inia(RUTA_INIA))
    I_p = lambda t: solar.I_pared(t, cb.T0_H, datos, rho_G=RHO_G)   # directa + difusa + reflejada
    I_t = lambda t: solar.I_techo(t, cb.T0_H, datos)                # directa + difusa (sin reflejada)
    return I_p, I_t


def construir_caso(LF, caso, I_p, I_t):
    roof_BC, U_roof, con_sol = CASOS[caso]
    tk, _, _ = cb.construir(LF)                        # mismo tanque y ambiente que el caso base
    tk.roof_BC, tk.U_roof = roof_BC, U_roof
    if con_sol:
        if not ALPHA > 0:
            raise ValueError(f"El caso C exige alpha > 0 (alpha = {ALPHA})")
        # Mismo T_env que construir(); se agregan alpha e I(t). T_w(0) vuelve a T_env(0) (igual que antes).
        tk.set_EnvironmentalProps(T_avg_day=cb.T_AVG, T_range_day=cb.T_RANGE, h_env=cb.H_ENV,
                                  p_anual=None, alpha=ALPHA, I_pared=I_p, I_techo=I_t)
    return tk


def balance_combinado(tk, fino):
    """eps = [(m0 - mf) - int BOG dt]/(m0 - mf), con 0-1 h del tramo fino y 1 h-t_f horario,
    y BOG corregido al area d_o de la EDO (variante 'combinado, area d_o' de
    scripts/balance_masa_mejillones.py, la que cerro bajo 1 % en el caso base)."""
    dH = tk.cryogen.h_V - tk.cryogen.h_L
    fac = tk.d_o / tk.d_i
    corr = lambda d: d["BOG"] + (fac - 1) * d["Q_L"] / dH
    d, f = tk.data, fino.data
    m = tk.cryogen.rho_L * d["V_L"] + d["rho_V_avg"] * (tk.V - d["V_L"])
    dm = m[0] - m[-1]
    a, b = f["Time"] <= 3600, d["Time"] >= 3600
    I = np.trapezoid(corr(f)[a], f["Time"][a]) + np.trapezoid(corr(d)[b], d["Time"][b])
    return (dm - I) / dm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--horas", nargs="*", default=[], help="LF=horas, p. ej. 0.9=240 0.7=360")
    ap.add_argument("--salida", metavar="CARPETA", default=None,
                    help="carpeta raiz de salida; se escribe en CARPETA/Results/Mejillones/corridas_sol/ (default: el repo)")
    args = ap.parse_args()
    horas = dict(HORAS)
    for par in args.horas:
        lf, h = par.split("=")
        horas[float(lf)] = int(h)
    out_dir = OUT_DIR if args.salida is None else Path(args.salida).resolve() / OUT_DIR.relative_to(ROOT)

    # Nombres de salida y chequeo de no sobrescritura ANTES de simular
    salidas = {}
    for LF, h in horas.items():
        tag = f"LF{round(LF * 100)}"
        for caso in CASOS:
            salidas[(LF, caso)] = (out_dir / f"{tag}_{caso}_{h}h.csv",
                                   out_dir / f"{tag}_{caso}_fino_{T_FINO_H}h_dt{DT_FINO}.csv")
    res_csv = out_dir / ("resumen_corridas_sol_" + "_".join(f"LF{round(l*100)}-{h}h" for l, h in horas.items()) + ".csv")
    existentes = [p for par in salidas.values() for p in par if p.exists()] + ([res_csv] if res_csv.exists() else [])
    if existentes:
        raise FileExistsError("No se sobrescribe; ya existen: " + ", ".join(map(str, existentes)))
    out_dir.mkdir(parents=True, exist_ok=True)

    I_p, I_t = funciones_sol()
    resumen = []
    for LF, h in horas.items():
        for caso, (roof_BC, U_roof, con_sol) in CASOS.items():
            out_csv, fino_csv = salidas[(LF, caso)]
            print(f"\n=== LF = {LF}, caso {caso} ({roof_BC}, U_roof = {U_roof:.5g}, sol = {con_sol}), {h} h ===")
            tk = construir_caso(LF, caso, I_p, I_t)
            t0 = time.perf_counter()
            tk.evaporate(3600 * h)                       # mismo t_f para A, B y C
            t_sim = time.perf_counter() - t0
            tk.export_data(str(out_csv))

            fino = construir_caso(LF, caso, I_p, I_t)
            fino.time_interval = DT_FINO
            fino.evaporate(3600 * T_FINO_H)
            fino.export_data(str(fino_csv))

            t_h = tk.data["Time"] / 3600
            ult = t_h >= h - 24
            bog = tk.data["BOG"][ult] * 3600             # kg/h
            hora = (cb.T0_H + t_h[ult]) % 24             # hora de reloj UTC-4
            bm = cb.balance_masa(tk)                     # balance horario, como el caso base
            fila = {"LF": LF, "caso": caso, "t_f_h": h, "t_sim_s": t_sim,
                    "roof_BC": roof_BC, "U_roof": U_roof,
                    "alpha": ALPHA if con_sol else 0.0, "h_o": H_O, "rho_G": RHO_G if con_sol else np.nan,
                    "BOG_med_ult_dia_kgh": bog.mean(), "BOG_max_ult_dia_kgh": bog.max(),
                    "hora_max": hora[bog.argmax()], "BOG_min_ult_dia_kgh": bog.min(),
                    "hora_min": hora[bog.argmin()],
                    "Q_roof_med_ult_dia_W": tk.data["Q_roof"][ult].mean(),
                    **bm, "eps_combinado_area_do": balance_combinado(tk, fino)}
            print(f"  t_sim = {t_sim:.0f} s; BOG ultimo dia: medio {fila['BOG_med_ult_dia_kgh']:.3f}, "
                  f"max {fila['BOG_max_ult_dia_kgh']:.3f}, min {fila['BOG_min_ult_dia_kgh']:.3f} kg/h; "
                  f"eps combinado = {fila['eps_combinado_area_do']:+.2e}")
            resumen.append(fila)

    pd.DataFrame(resumen).to_csv(res_csv, index=False)
    print(f"\nResultados en {out_dir}")


if __name__ == "__main__":
    main()
