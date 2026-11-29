"""Valida que el entorno reproduce el caso base de Yu (LF 0,95) en las primeras 240 h.
Parametros copiados de notebooks/ammonia_large_longterm_LF95.ipynb (celdas 3, 4, 8 y 10).
Referencia: Results/Data/large_tank_data_LF95_3weeks.csv (solo lectura).
"""
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cryoevap.storage_tanks import Tank
from cryoevap.cryogens import Cryogen

REF_CSV = ROOT / "Results" / "Data" / "large_tank_data_LF95_3weeks.csv"
OUT_DIR = ROOT / "Results" / "Validacion"
OUT_CSV = OUT_DIR / "validar_yu_LF95_240h.csv"
OUT_ERR = OUT_DIR / "errores_yu_LF95_240h.csv"
T_SIM_H = 240
TOL = 1e-4

# --- Celda 3: geometria ---
e = 0.4572
V_tank = 88023.6952
a = 0.5
d_i = ((4 * V_tank) / (np.pi * a)) ** (1 / 3)
d_o = d_i + 2 * e
LF = 0.95
large_tank = Tank(d_i, d_o, V_tank, LF)

# --- Celda 4: transferencia de calor y criogeno ---
T_air = 5.3286 + 273.15
U_L = 8.86344e-02
U_V = 8.86344e-02
U_b = 8.80129e-2
h_L = 135.08
Init_T = True
k_w, cp_w, rho_w = 0.0411, 900, 60
P = 101325
large_tank.set_HeatTransProps(U_L, U_V, T_air, Q_b_fixed=None, Q_roof=0, eta_w=0.70,
                              k_w=k_w, rho_w=rho_w, cp_w=cp_w, h_L=h_L, T_init=Init_T)
large_tank.U_b = U_b
ammonia = Cryogen(name="ammonia")
ammonia.set_coolprops(P)
large_tank.cryogen = ammonia

# --- Celda 8: ambiente (p_anual definido pero NO usado en el notebook) ---
large_tank.set_EnvironmentalProps(T_avg_day=5.3286 + 273.15, T_range_day=15,
                                  h_env=14.839, p_anual=None)

# --- Celda 10: grilla y simulacion (solo cambia evap_time) ---
dz, dr = 0.05, 0.01
n_z = 1 + int(np.round(large_tank.l_V / dz, 0))
n_r = 1 + int(np.round((large_tank.d_o - large_tank.d_i) / (2 * dr), 0))
large_tank.z_grid = np.linspace(0, 1, n_z)
large_tank.r_grid = np.linspace(0, 1, n_r)
large_tank.U_roof = 0
evap_time = 3600 * T_SIM_H          # notebook: 3600*24*7*3
large_tank.time_interval = 3600
large_tank.plot_interval = evap_time / 6

print(f"n_z = {n_z}, n_r = {n_r}, b_l_dot = {large_tank.b_l_dot*3600:.1f} kg/h")
t0 = time.perf_counter()
large_tank.evaporate(evap_time)
dt = time.perf_counter() - t0
print(f"Tiempo de simulacion: {dt:.1f} s ({dt/60:.1f} min)")

# --- Guardar resultado (carpeta nueva, nunca Results/Data) ---
OUT_DIR.mkdir(parents=True, exist_ok=True)
assert OUT_CSV.resolve() != REF_CSV.resolve()
large_tank.export_data(str(OUT_CSV))

# --- Comparacion t <= 240 h ---
ref = pd.read_csv(REF_CSV)
run = pd.read_csv(OUT_CSV)
t_max = 3600 * T_SIM_H
ref = ref[ref["Time"] <= t_max].reset_index(drop=True)
run = run[run["Time"] <= t_max].reset_index(drop=True)
same_grid = len(ref) == len(run) and np.array_equal(ref["Time"].values, run["Time"].values)
print(f"Puntos: ref = {len(ref)}, run = {len(run)}, misma grilla: {same_grid}")

cols_pos = ["Q_tot", "Q_L", "Q_V", "Q_Vw", "Q_b", "Q_L_inst", "BOG", "B_L",
            "V_L", "Tv_avg", "Tw_avg", "T_BOG"]
cols_signed = ["Q_VL", "Q_env_w", "Q_w_L"]   # cruzan o parten en ~0
t = ref["Time"].values
rows = []
for c in cols_pos + cols_signed:
    r = ref[c].values
    x = run[c].values if same_grid else np.interp(t, run["Time"].values, run[c].values)
    den = np.abs(r) if c in cols_pos else np.full_like(r, np.max(np.abs(r)))
    err = np.abs(x - r) / den
    rows.append({"columna": c, "norma": "puntual" if c in cols_pos else "max|ref|",
                 "err_max": err.max(), "err_prom": err.mean(),
                 "t_err_max_h": t[err.argmax()] / 3600, "ok": err.max() <= TOL})
tabla = pd.DataFrame(rows)
tabla.to_csv(OUT_ERR, index=False)
pd.set_option("display.float_format", "{:.3e}".format)
print(tabla.to_string(index=False))
print(f"\nTolerancia {TOL:.0e}: {'COINCIDE' if tabla['ok'].all() else 'NO COINCIDE'}")
