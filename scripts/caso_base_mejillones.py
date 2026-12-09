"""Caso base Mejillones (25.000 m3) SIN radiacion solar, 240 h desde t0 = 8,908 h reloj.
Estructura de scripts/validar_yu_LF95.py. No modifica tank.py.

Uso:  python scripts/caso_base_mejillones.py                    (escribe en Results/Mejillones/)
      python scripts/caso_base_mejillones.py --salida CARPETA   (escribe en CARPETA/Results/Mejillones/) 
      Para reproducir sin sobrescribir los resultados del repositorio, usa --salida
No sobrescribe: si una salida existe, se detiene.
"""
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cryoevap.storage_tanks import Tank
from cryoevap.cryogens import Cryogen

# =========================== PARAMETROS ===========================
# Geometria
V_TANK  = 25000.0     # m3   enunciado, estanque Volta MAE
A_RATIO = 0.5         # -    H/D, igual a Yu (notebook LF95); hipotesis, falta geometria real
E_WALL  = 0.4572      # m    espesor perlita 18", igual a Yu (notebook LF95)
LF_LIST = [0.9, 0.7]  # -    llenado inicial; test entre 0,7 y 0,9. 
P_OP    = 101325      # Pa   isobarico 1 atm, Yu

# Ambiente (INIA Mejillones 21-12-2025, cargar_inia, hora_reloj = etiqueta + 0,5 h)
T_AIR   = 294.5292    # K    T_amb media del dia
T_AVG   = 294.5292    # K    ajuste sinusoidal por minimos cuadrados (A)
T_RANGE = 10.3609     # K    ajuste: rango completo = 2*amp (tank.py usa 0.5*range)
T0_H    = 8.908       # h    hora reloj UTC-4 del cruce ascendente del ajuste (T_env(0)=T_avg)
H_ENV   = 10.84706    # W/m2K notebooks/calc_U_h_coeffs_mejillones.ipynb, conv. forzada VDI, v = 5,015 m/s

# Coeficientes (notebooks/calc_U_h_coeffs_mejillones.ipynb con V=25000, T_air=294,53 K, v=5,015 m/s)
U_L     = 8.81086e-2  # W/m2K U_FC VDI
U_V     = 8.81086e-2  # W/m2K = U_L, misma pared (Yu)
U_B     = 8.78862e-2  # W/m2K iteracion del fondo
H_L     = 147.3293    # W/m2K h_si, conveccion natural liquido-pared
U_ROOF  = 0.0         # W/m2K techo aislado, como Yu (notebook LF95, celda 10). OJO: tank.py:227
                      #      usa U_roof en la CI del techo aunque roof_BC sea Neumann; con
                      #      U_roof != 0 crea un flujo espurio constante (pendiente tank.py)
ROOF_BC = "Neumann"   # -    default de tank.py:185; Robin (tank.py:335) dimensionalmente
                      #      inconsistente (falta /k_V y termino dT_env/dt), no se usa

# Pared (Yu, notebook LF95)
K_W, RHO_W, CP_W = 0.0411, 60, 900   # W/mK, kg/m3, J/kgK  perlita
ETA_W   = 0.70        # -    particion de calor de pared seca (Yu)
T_INIT  = True        # -    pared inicial a T_air (luego T_env(0)) (Yu)
Q_B_FIX = None        # W    fondo calculado con U_b (Yu)

# Numerica (Yu, notebook LF95)
DZ, DR  = 0.05, 0.01  # m
T_SIM_H = 240         # h
DT_REC  = 3600        # s    time_interval

OUT_DIR = ROOT / "Results" / "Mejillones"
# ==================================================================


def construir(LF):
    d_i = ((4 * V_TANK) / (np.pi * A_RATIO)) ** (1 / 3)
    d_o = d_i + 2 * E_WALL
    tk = Tank(d_i, d_o, V_TANK, LF)
    tk.set_HeatTransProps(U_L, U_V, T_AIR, Q_b_fixed=Q_B_FIX, Q_roof=0, eta_w=ETA_W,
                          k_w=K_W, rho_w=RHO_W, cp_w=CP_W, h_L=H_L, T_init=T_INIT)
    tk.U_b = U_B
    nh3 = Cryogen(name="ammonia")
    nh3.set_coolprops(P_OP)
    tk.cryogen = nh3
    tk.set_EnvironmentalProps(T_avg_day=T_AVG, T_range_day=T_RANGE, h_env=H_ENV, p_anual=None)
    n_z = 1 + int(np.round(tk.l_V / DZ, 0))
    n_r = 1 + int(np.round((tk.d_o - tk.d_i) / (2 * DR), 0))
    tk.z_grid = np.linspace(0, 1, n_z)
    tk.r_grid = np.linspace(0, 1, n_r)
    tk.U_roof = U_ROOF          # despues de set_HeatTransProps, que lo resetea
    tk.roof_BC = ROOF_BC
    tk.time_interval = DT_REC
    tk.plot_interval = 3600 * T_SIM_H / 6
    return tk, n_z, n_r


def verificar_T_env(tk):
    t = np.arange(0, 86400 + 1, 1.0)
    T = tk.T_env(t)
    h_max = (T0_H + t[np.argmax(T)] / 3600) % 24
    ok0 = abs(tk.T_env(0) - T_AVG) < 1e-12
    print(f"  T_env(0) = {tk.T_env(0):.6f} K (T_avg = {T_AVG}) -> {'OK' if ok0 else 'FALLA'}")
    print(f"  T_env sube en t=0: {tk.T_env(60) > tk.T_env(0)}")
    print(f"  max T_env = {T.max():.4f} K a las {h_max:.4f} h reloj (esperado 14,908) -> "
          f"{'OK' if abs(h_max - 14.908) < 1e-3 else 'FALLA'}")
    return ok0, h_max


def balance_masa(tk):
    """m(t) = rho_L V_L + rho_V_avg (V - V_L);  m0 - int BOG dt = m_f."""
    d = tk.data
    t, VL, rhoV = d["Time"], d["V_L"], d["rho_V_avg"]
    rho_L = tk.cryogen.rho_L
    m = rho_L * VL + rhoV * (tk.V - VL)
    int_BOG = np.trapezoid(d["BOG"], t)
    int_BL = np.trapezoid(d["B_L"], t)
    dm = m[0] - m[-1]
    dm_L = rho_L * (VL[0] - VL[-1])
    return {"m0_kg": m[0], "mf_kg": m[-1], "m0-mf_kg": dm, "int_BOG_kg": int_BOG,
            "err_rel_evap": (dm - int_BOG) / dm, "err_rel_m0": (dm - int_BOG) / m[0],
            "err_rel_liq": (dm_L - int_BL) / dm_L}


if __name__ == "__main__":      # permite importar construir() sin lanzar el caso base
    import argparse
    ap = argparse.ArgumentParser(description="Caso base Mejillones sin radiacion (LF 0,9 y 0,7, 240 h).")
    ap.add_argument("--salida", metavar="CARPETA", default=None,
                    help="carpeta raiz de salida; se escribe en CARPETA/Results/Mejillones/ (default: el repo)")
    args = ap.parse_args()
    if args.salida is not None:
        OUT_DIR = Path(args.salida).resolve() / OUT_DIR.relative_to(ROOT)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    resumen = []
    for LF in LF_LIST:
        out_csv = OUT_DIR / f"caso_base_LF{int(round(LF*100))}_240h.csv"
        if out_csv.exists():
            raise FileExistsError(f"{out_csv} ya existe; no se sobrescribe")
        tk, n_z, n_r = construir(LF)
        print(f"\n=== LF = {LF}  (n_z = {n_z}, n_r = {n_r}, roof_BC = {tk.roof_BC}, U_roof = {tk.U_roof}) ===")
        ok0, h_max = verificar_T_env(tk)
        b0, tau = tk.b_l_dot * 3600, tk.tau      # antes de evaporate: usan LF inicial y T_air
        print(f"  Evaporacion inicial b_l_dot = {b0:.3f} kg/h ; tau = {tau:.1f} s ({tau/3600:.2f} h)")

        t0 = time.perf_counter()
        tk.evaporate(3600 * T_SIM_H)
        dt = time.perf_counter() - t0
        print(f"  Tiempo de simulacion: {dt:.1f} s ({dt/60:.2f} min)")
        # Chequeo de la CI del techo (tank.py:227): con U_roof = 0 debe ser T_sat
        T_N0 = tk.data["T_V_raw"][-1, 0]
        print(f"  T_techo(0) = {T_N0:.6f} K ; T_sat = {tk.cryogen.T_sat:.6f} K ; "
              f"dif = {T_N0 - tk.cryogen.T_sat:.2e} K")
        tk.export_data(str(out_csv))

        t_h = tk.data["Time"] / 3600
        m_ult = t_h >= T_SIM_H - 24
        bog = tk.data["BOG"][m_ult] * 3600
        hr = (T0_H + t_h[m_ult]) % 24
        print(f"  BOG ultimo dia [kg/h]: medio = {bog.mean():.3f}, max = {bog.max():.3f} "
              f"({hr[bog.argmax()]:.1f} h reloj), min = {bog.min():.3f} ({hr[bog.argmin()]:.1f} h reloj)")

        bm = balance_masa(tk)
        print(f"  Masa: m0 = {bm['m0_kg']:.6e} kg, m0-mf = {bm['m0-mf_kg']:.3f} kg, "
              f"int BOG = {bm['int_BOG_kg']:.3f} kg")
        print(f"  err rel (sobre masa evaporada) = {bm['err_rel_evap']:.3e} ; sobre m0 = {bm['err_rel_m0']:.3e} ; "
              f"solo liquido (rho_L dV_L vs int B_L) = {bm['err_rel_liq']:.3e}")
        resumen.append({"LF": LF, "n_z": n_z, "t_sim_s": dt, "b_l_dot0_kgh": b0, "tau_s": tau,
                        "T_env0_ok": ok0, "h_max_Tenv": h_max, "BOG_med_kgh": bog.mean(),
                        "BOG_max_kgh": bog.max(), "BOG_min_kgh": bog.min(), **bm})

    res_csv = OUT_DIR / "resumen_caso_base_240h.csv"
    if res_csv.exists():
        raise FileExistsError(f"{res_csv} ya existe; no se sobrescribe")
    pd.DataFrame(resumen).to_csv(res_csv, index=False)
    print(f"\nResultados en {OUT_DIR}")
