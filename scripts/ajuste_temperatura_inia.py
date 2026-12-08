"""Ajuste sinusoidal de la temperatura del aire (INIA Mejillones, 21-12-2025) en la forma de CryoEvap.

Reproduce el ajuste del 28-11-2026 que fijo T_AVG, T_RANGE y T0_H en scripts/caso_base_mejillones.py.
No simula y no modifica tank.py ni caso_base_mejillones.py.

Modelo (tank.py:127, con t = 3600 (h - t0)):
    T_air(h) = T_m + (DeltaT/2) sin(w (h - t0)),   w = 2 pi / 24 h
Regresion lineal por minimos cuadrados sobre la base [1, sin(w h), cos(w h)]:
    T(h) = a + b sin(w h) + c cos(w h)
    T_m = a,  amp = sqrt(b^2 + c^2),  DeltaT = 2 amp,  phi = atan2(c, b)
    t0 = (-phi / w) mod 24     (cruce ascendente),   t_max = (t0 + 6) mod 24
Calidad: RMSE = sqrt(mean(res^2)),  R^2 = 1 - sum(res^2) / sum((T - mean T)^2)

Lee:      data/mejillones_inia_2025-12-21.csv con cargar_inia (hora_reloj = etiqueta + DESFASE_INIA_H)
Escribe:  Results/Mejillones/ajuste_temperatura/
            ajuste_temperatura_inia.csv    parametros ajustados, valores de referencia y diferencias
            residuos_temperatura_inia.csv  dato, ajuste y residuo hora a hora
No sobrescribe: si alguna salida existe, se detiene ANTES de calcular.

Uso:  python scripts/ajuste_temperatura_inia.py
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cryoevap.datos_solar import cargar_inia, DESFASE_INIA_H

# =========================== PARAMETROS ===========================
RUTA_INIA = ROOT / "data" / "mejillones_inia_2025-12-21.csv"
OUT_DIR   = ROOT / "Results" / "Mejillones" / "ajuste_temperatura"
W         = 2 * np.pi / 24.0                     # rad/h, periodo de 24 h (tank.py:117 en rad/s)
# Valores usados en scripts/caso_base_mejillones.py:24-26 (escritos a mano, 4 o 3 decimales)
REF = {"T_m_K": 294.5292, "DeltaT_K": 10.3609, "t0_h": 8.908}
TOL = {"T_m_K": 5e-5, "DeltaT_K": 5e-5, "t0_h": 5e-4}   # media unidad del ultimo decimal escrito
# ==================================================================


def ajustar(h, T):
    """Minimos cuadrados lineales sobre [1, sin wh, cos wh]; devuelve parametros y residuos."""
    X = np.column_stack([np.ones_like(h), np.sin(W * h), np.cos(W * h)])
    (a, b, c), *_ = np.linalg.lstsq(X, T, rcond=None)
    amp = np.hypot(b, c)
    phi = np.arctan2(c, b)                       # b sin + c cos = amp sin(w h + phi)
    t0 = (-phi / W) % 24.0                       # w h + phi = w (h - t0)
    T_fit = a + amp * np.sin(W * (h - t0))
    res = T - T_fit
    return {"T_m_K": a, "amp_K": amp, "DeltaT_K": 2 * amp, "t0_h": t0,
            "t_max_h": (t0 + 6.0) % 24.0, "t_min_h": (t0 + 18.0) % 24.0,
            "RMSE_K": np.sqrt(np.mean(res**2)),
            "R2": 1 - np.sum(res**2) / np.sum((T - T.mean())**2),
            "res_max_abs_K": np.abs(res).max(), "h_res_max": h[np.abs(res).argmax()]}, T_fit, res


def main():
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()

    # ---- Bloque 1: no sobrescribir ----
    salidas = {n: OUT_DIR / f"{n}.csv" for n in ("ajuste_temperatura_inia", "residuos_temperatura_inia")}
    existentes = [p for p in salidas.values() if p.exists()]
    if existentes:
        raise FileExistsError("No se sobrescribe; ya existen: " + ", ".join(map(str, existentes)))

    # ---- Bloque 2: datos INIA ----
    d = cargar_inia(RUTA_INIA)
    h = d["hora_reloj"].to_numpy()
    T = d["T_amb_K"].to_numpy()
    if len(h) != 24:
        raise ValueError(f"Se esperaban 24 datos horarios; hay {len(h)}")

    # ---- Bloque 3: ajuste ----
    p, T_fit, res = ajustar(h, T)

    # ---- Bloque 4: comparacion con los valores de caso_base_mejillones.py ----
    filas = []
    for k, v in p.items():
        fila = {"magnitud": k, "ajuste": v, "referencia": np.nan, "diferencia": np.nan,
                "tolerancia": np.nan, "coincide": ""}
        if k in REF:
            dif = v - REF[k]
            fila.update(referencia=REF[k], diferencia=dif, tolerancia=TOL[k],
                        coincide="si" if abs(dif) <= TOL[k] else "NO")
        filas.append(fila)
    filas.append({"magnitud": "T_media_datos_K", "ajuste": T.mean(), "referencia": np.nan,
                  "diferencia": np.nan, "tolerancia": np.nan, "coincide": ""})
    filas.append({"magnitud": "desfase_INIA_h", "ajuste": DESFASE_INIA_H, "referencia": np.nan,
                  "diferencia": np.nan, "tolerancia": np.nan, "coincide": ""})
    R = pd.DataFrame(filas)
    D = pd.DataFrame({"hora_reloj_h": h, "T_dato_K": T, "T_ajuste_K": T_fit, "residuo_K": res})

    # ---- Bloque 5: escribir y mostrar ----
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    R.to_csv(salidas["ajuste_temperatura_inia"], index=False)
    D.to_csv(salidas["residuos_temperatura_inia"], index=False)
    pd.set_option("display.width", 200)
    print(R.to_string(index=False, float_format=lambda x: f"{x:.6g}"))
    if (R["coincide"] == "NO").any():
        print("\nAVISO: algun parametro no coincide con caso_base_mejillones.py")
    print(f"\nResultados en {OUT_DIR}")


if __name__ == "__main__":
    main()
