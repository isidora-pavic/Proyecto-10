"""Figuras y tablas de resultados a partir de las corridas YA guardadas (no simula, no modifica el modelo).

Comando:  .\\.venv\\Scripts\\python.exe scripts/figuras_resultados.py
Opciones: --salida CARPETA   escribe en CARPETA/figs/ y CARPETA/Results/Mejillones/resumen/
          --entrada CARPETA  lee las corridas de CARPETA/Results/Mejillones/corridas_sol/
          (sin opciones: rutas del repo, como abajo)

Lee (solo lectura), en Results/Mejillones/corridas_sol/:
  LF90_{A,B,C}_240h.csv, LF70_{A,B,C}_300h.csv          corridas largas (salida cada 1 h)
  LF90_{A,B,C}_fino_3h_dt60.csv, LF70_..._fino_3h_dt60   tramo fino de 3 h (salida cada 60 s), para el balance
Usa de scripts/corridas_sol_mejillones.py: construir_caso(), funciones_sol() y balance_combinado()
(sin llamar a evaporate). Casos: A = techo aislado, sin sol; B = techo Robin, sin sol; C = Robin con sol.

Escribe:
  figs/fig_resultado_principal.png                 BOG del ultimo dia, casos A, B y C, paneles LF 0,9 y 0,7
  figs/fig_insumos_solares.png                     T_air, T_sol (pared y techo) e irradiancia en 24 h
  Results/Mejillones/resumen/tabla_resultados.csv  BOG medio del ultimo dia y efectos
  Results/Mejillones/resumen/tabla_verificacion.csv cierre del balance (balance_combinado) por caso
No sobrescribe: si alguna salida existe, se detiene ANTES de calcular y dice cual.

Definiciones (media del ultimo dia por trapecio en [t_f - 24 h, t_f]):
  BOG_X           = (1/24 h) * int BOG_X dt                                   [kg/h]
  efecto del sol  = (BOG_C - BOG_B) / BOG_B
  eps             = (BOG_B - BOG_C) / BOG_C     error de omitir el sol (B en vez de C)
  efecto techo    = (BOG_B - BOG_A) / BOG_A     abrir el techo (Robin) frente a techo aislado
  eps_combinado   = [(m0 - mf) - int BOG' dt] / (m0 - mf), con 0-1 h del tramo fino y 1 h-t_f horario,
                    BOG' = BOG + (d_o/d_i - 1) Q_L / dH_LV  (balance_combinado de corridas_sol_mejillones.py)
  tabla_verificacion: eps_corrida (precision completa, del CSV resumen de corridas_sol_mejillones.py) y
                    eps_csv (recalculado desde los CSV, que tank.export_data guarda con 6 cifras), con la
                    cota de error que introduce ese redondeo en V_L.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MultipleLocator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
import corridas_sol_mejillones as cs                   # construir_caso, funciones_sol, balance_combinado
cb = cs.cb                                             # T0_H y parametros del caso base

# =========================== PARAMETROS ===========================
IN_DIR   = ROOT / "Results" / "Mejillones" / "corridas_sol"
FIG_DIR  = ROOT / "figs"
RES_DIR  = ROOT / "Results" / "Mejillones" / "resumen"
CORRIDAS = {0.9: 240, 0.7: 300}                        # LF: t_f [h]
CASOS    = ["A", "B", "C"]
ETIQUETA = {"A": "A: techo aislado, sin sol (base)",
            "B": "B: techo Robin, sin sol",
            "C": "C: techo Robin, con sol"}
COLOR    = {"A": "0.45", "B": "tab:blue", "C": "tab:orange"}
ESTILO   = {"A": "--", "B": "-", "C": "-"}
DPI      = 300
FINO     = "fino_3h_dt60"
# Valores de referencia para el chequeo (redondeados como se entregaron)
REF_BOG  = {(0.9, "A"): 47.46, (0.9, "B"): 47.36, (0.9, "C"): 49.19,
            (0.7, "A"): 43.96, (0.7, "B"): 43.43, (0.7, "C"): 44.95}           # kg/h, 2 decimales
REF_PCT  = {0.9: {"efecto_sol_pct": 3.87, "eps_pct": -3.72, "efecto_techo_pct": -0.21},
            0.7: {"efecto_sol_pct": 3.50, "eps_pct": -3.38, "efecto_techo_pct": -1.19}}  # %, 2 decimales
# ==================================================================

SALIDAS = {"fig_principal": FIG_DIR / "fig_resultado_principal.png",
           "fig_insumos":   FIG_DIR / "fig_insumos_solares.png",
           "tabla_res":     RES_DIR / "tabla_resultados.csv",
           "tabla_ver":     RES_DIR / "tabla_verificacion.csv"}


def coma(x, dec=2):
    """Numero con coma decimal."""
    return f"{x:.{dec}f}".replace(".", ",")


def leer(LF, caso, fino=False):
    h = CORRIDAS[LF]
    nombre = f"LF{round(LF * 100)}_{caso}_{FINO if fino else f'{h}h'}.csv"
    return pd.read_csv(IN_DIR / nombre)


def media_ultimo_dia(t, y):
    """Media por trapecio en [t_f - 24 h, t_f] [unidades de y]."""
    m = t >= t[-1] - 86400 - 1e-6
    return np.trapezoid(y[m], t[m]) / 86400


def tabla_resultados():
    """BOG medio del ultimo dia por caso y efectos relativos, por LF."""
    filas, series = [], {}
    for LF, h in CORRIDAS.items():
        bog = {}
        for caso in CASOS:
            d = leer(LF, caso)
            t, b = d["Time"].to_numpy(), d["BOG"].to_numpy() * 3600       # kg/h
            bog[caso] = media_ultimo_dia(t, b)
            series[(LF, caso)] = (t, b)
        A, B, C = bog["A"], bog["B"], bog["C"]
        filas.append({"LF": LF, "t_f_h": h,
                      "BOG_A_kgh": A, "BOG_B_kgh": B, "BOG_C_kgh": C,
                      "dif_sol_C_menos_B_kgh": C - B,
                      "efecto_sol_pct": 100 * (C - B) / B,
                      "eps_pct": 100 * (B - C) / C,
                      "dif_techo_B_menos_A_kgh": B - A,
                      "efecto_techo_pct": 100 * (B - A) / A})
    return pd.DataFrame(filas), series


def media_unidad_6g(x):
    """Media unidad de la 6a cifra significativa (formato %.6g de tank.export_data, tank.py:881)."""
    return 0.5 * 10.0 ** (np.floor(np.log10(abs(x))) - 5)


def tabla_verificacion(I_p, I_t):
    """Cierre del balance con balance_combinado (tramo fino 0-1 h + corrida horaria 1 h-t_f).

    eps_corrida: el que calculo corridas_sol_mejillones.py en memoria (precision completa), leido de
                 su CSV resumen. Es el valor que vale para el criterio |eps| < 1 %.
    eps_csv:     el mismo balance_combinado recalculado desde los CSV guardados con 6 cifras.
    cota_redondeo: |d(m0 - mf)| <= rho_L (dV_L0 + dV_Lf) / (m0 - mf), con dV = media unidad de la
                 6a cifra de V_L; acota cuanto puede diferir eps_csv por el redondeo del CSV.
    """
    resumen = pd.read_csv(IN_DIR / ("resumen_corridas_sol_" + "_".join(
        f"LF{round(l * 100)}-{h}h" for l, h in CORRIDAS.items()) + ".csv"))
    filas = []
    for LF, h in CORRIDAS.items():
        for caso in CASOS:
            tk = cs.construir_caso(LF, caso, I_p, I_t)                     # mismo tanque; no se simula
            fino = cs.construir_caso(LF, caso, I_p, I_t)
            tk.data = {k: v.to_numpy() for k, v in leer(LF, caso).items()}
            fino.data = {k: v.to_numpy() for k, v in leer(LF, caso, fino=True).items()}
            eps_csv = cs.balance_combinado(tk, fino)
            d = tk.data
            m = tk.cryogen.rho_L * d["V_L"] + d["rho_V_avg"] * (tk.V - d["V_L"])
            cota = tk.cryogen.rho_L * (media_unidad_6g(d["V_L"][0]) + media_unidad_6g(d["V_L"][-1])) / (m[0] - m[-1])
            fila_r = resumen[(np.isclose(resumen["LF"], LF)) & (resumen["caso"] == caso)].iloc[0]
            eps = fila_r["eps_combinado_area_do"]
            filas.append({"LF": LF, "caso": caso, "t_f_h": h,
                          "eps_corrida_pct": 100 * eps,
                          "eps_csv_pct": 100 * eps_csv,
                          "cota_redondeo_csv_pct": 100 * cota,
                          "cumple_1pct": "si" if abs(eps) < 0.01 else "NO"})
    return pd.DataFrame(filas)


def formato_hora(eje):
    """Ticks cada 3 h en hora de reloj hh:00 (x en horas de reloj, puede pasar de 24)."""
    eje.xaxis.set_major_locator(MultipleLocator(3))
    eje.xaxis.set_minor_locator(MultipleLocator(1))
    eje.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{int(round(x)) % 24:02d}:00"))


def figura_principal(series, R, I_t):
    """BOG del ultimo dia, casos A, B y C; un panel por LF."""
    fig, ejes = plt.subplots(1, 2, figsize=(12, 6.2), sharey=False)
    for eje, (LF, h) in zip(ejes, CORRIDAS.items()):
        fila = R[R["LF"] == LF].iloc[0]
        for caso in CASOS:
            t, b = series[(LF, caso)]
            m = t >= t[-1] - 86400 - 1e-6
            hora = cb.T0_H + t[m] / 3600 - 24 * np.floor((t[m][0] / 3600) / 24)  # hora de reloj continua
            eje.plot(hora, b[m], ESTILO[caso], color=COLOR[caso], lw=1.8,
                     label=f"{ETIQUETA[caso]} (media {coma(fila[f'BOG_{caso}_kgh'])} kg/h)")
        # Sombra: horas con sol sobre el techo (I_techo > 0)
        x = np.linspace(hora[0], hora[-1], 1441)
        sol = I_t((x - cb.T0_H) * 3600) > 0
        eje.fill_between(x, 0, 1, where=sol, transform=eje.get_xaxis_transform(),
                         color="gold", alpha=0.12, lw=0, label="Horas con sol")
        eje.set_title(f"Llenado inicial LF = {coma(LF, 1)}  (t = {h - 24} a {h} h)\n"
                      f"Sol (C − B): +{coma(fila['efecto_sol_pct'])} %;  error de omitir el sol: "
                      f"{coma(fila['eps_pct'])} %;  techo (B − A): {coma(fila['efecto_techo_pct'])} %",
                      fontsize=10)
        eje.set_xlabel("Hora de reloj (UTC−4)")
        eje.set_ylabel("BOG [kg/h]")
        eje.set_xlim(hora[0], hora[-1])
        formato_hora(eje)
        eje.yaxis.set_major_formatter(FuncFormatter(lambda y, _: coma(y, 1)))
        eje.grid(alpha=0.3)
        eje.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1, frameon=False)
    fig.suptitle("Boil-off gas (BOG) en el último día simulado, estanque de NH$_3$ de 25.000 m$^3$ "
                 "en Mejillones (21 de diciembre)", fontsize=12)
    fig.tight_layout()
    fig.savefig(SALIDAS["fig_principal"], dpi=DPI)
    plt.close(fig)


def figura_insumos(I_p, I_t):
    """T_air, T_sol de pared y techo, e irradiancia sobre pared y techo, en 24 h de reloj."""
    tk = cs.construir_caso(0.9, "C", I_p, I_t)                             # T_sol no depende de LF
    hora = np.linspace(0, 24, 24 * 60 + 1)                                 # hora de reloj [h]
    t = ((hora - cb.T0_H) % 24) * 3600                                     # t de simulacion equivalente [s]
    fig, (e1, e2) = plt.subplots(2, 1, figsize=(8, 7.5), sharex=True)
    e1.plot(hora, tk.T_env(t) - 273.15, color="k", lw=1.8, label=r"$T_{air}$ (ajuste sinusoidal INIA)")
    e1.plot(hora, tk.T_sol_p(t) - 273.15, color="tab:red", lw=1.6, label=r"$T_{sol}$ de la pared")
    e1.plot(hora, tk.T_sol_t(t) - 273.15, color="tab:orange", lw=1.6, label=r"$T_{sol}$ del techo")
    e1.set_ylabel("Temperatura [°C]")
    e1.set_title(r"Temperatura del aire y temperatura sol-aire, $T_{sol} = T_{air} + \alpha_s I / h_o$"
                 f"\n($\\alpha_s$ = {coma(cs.ALPHA)}, $h_o$ = {coma(cb.H_ENV)} W/(m$^2$·K))", fontsize=10)
    e1.legend(fontsize=9)
    e1.grid(alpha=0.3)
    e2.plot(hora, I_p(t), color="tab:red", lw=1.6,
            label=rf"$I$ sobre la pared (directa + difusa + reflejada, $\rho_G$ = {coma(cs.RHO_G, 1)})")
    e2.plot(hora, I_t(t), color="tab:orange", lw=1.6, label=r"$I$ sobre el techo (directa + difusa)")
    e2.set_ylabel("Irradiancia [W/m$^2$]")
    e2.set_xlabel("Hora de reloj (UTC−4)")
    e2.set_title("Irradiancia solar (INIA 21-12-2025, reparto del Explorador Solar)", fontsize=10)
    e2.legend(fontsize=9)
    e2.grid(alpha=0.3)
    e2.set_xlim(0, 24)
    formato_hora(e2)
    fig.suptitle("Insumos solares de un día en Mejillones (21 de diciembre)", fontsize=12)
    fig.tight_layout()
    fig.savefig(SALIDAS["fig_insumos"], dpi=DPI)
    plt.close(fig)


def chequeo(R):
    """Compara con los valores de referencia redondeados (media unidad del ultimo decimal)."""
    ok = True
    for _, f in R.iterrows():
        LF = f["LF"]
        for caso in CASOS:
            v, ref = f[f"BOG_{caso}_kgh"], REF_BOG[(LF, caso)]
            bien = abs(v - ref) <= 0.005 + 1e-12
            ok &= bien
            print(f"  LF {LF} BOG {caso}: {v:.4f} kg/h (ref {ref}) {'OK' if bien else 'DIFIERE'}")
        for k, ref in REF_PCT[LF].items():
            v = f[k]
            bien = abs(v - ref) <= 0.005 + 1e-12
            ok &= bien
            print(f"  LF {LF} {k}: {v:+.4f} % (ref {ref:+.2f}) {'OK' if bien else 'DIFIERE'}")
    return ok


def configurar_rutas(salida=None, entrada=None):
    """--salida y --entrada: carpetas raiz con la misma estructura que el repo.
    salida:  figuras en salida/figs/ y tablas en salida/Results/Mejillones/resumen/.
    entrada: corridas leidas de entrada/Results/Mejillones/corridas_sol/.
    Sin argumentos, las rutas no cambian."""
    global IN_DIR, FIG_DIR, RES_DIR, SALIDAS
    if entrada is not None:
        IN_DIR = Path(entrada).resolve() / IN_DIR.relative_to(ROOT)
    if salida is not None:
        base = Path(salida).resolve()
        FIG_DIR = base / FIG_DIR.relative_to(ROOT)
        RES_DIR = base / RES_DIR.relative_to(ROOT)
        SALIDAS = {k: (FIG_DIR if p.parent == ROOT / "figs" else RES_DIR) / p.name for k, p in SALIDAS.items()}


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--salida", metavar="CARPETA", default=None,
                    help="carpeta raiz de salida: CARPETA/figs/ y CARPETA/Results/Mejillones/resumen/ (default: el repo)")
    ap.add_argument("--entrada", metavar="CARPETA", default=None,
                    help="carpeta raiz de entrada: lee CARPETA/Results/Mejillones/corridas_sol/ (default: el repo)")
    args = ap.parse_args()
    configurar_rutas(args.salida, args.entrada)

    # ---- Bloque 1: no sobrescribir ----
    existentes = [str(p) for p in SALIDAS.values() if p.exists()]
    if existentes:
        raise FileExistsError("No se sobrescribe; ya existen: " + ", ".join(existentes))

    # ---- Bloque 2: calculos (solo lectura) ----
    I_p, I_t = cs.funciones_sol()
    R, series = tabla_resultados()
    V = tabla_verificacion(I_p, I_t)

    # ---- Bloque 3: chequeo con valores de referencia ----
    print("Chequeo con valores de referencia:")
    if not chequeo(R):
        print("AVISO: algun valor difiere de la referencia")

    # ---- Bloque 4: escribir ----
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    RES_DIR.mkdir(parents=True, exist_ok=True)
    R.to_csv(SALIDAS["tabla_res"], index=False)
    V.to_csv(SALIDAS["tabla_ver"], index=False)
    figura_principal(series, R, I_t)
    figura_insumos(I_p, I_t)
    pd.set_option("display.width", 200)
    print("\n" + R.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print("\n" + V.to_string(index=False, float_format=lambda x: f"{x:+.3f}"))
    print("\nArchivos creados:\n  " + "\n  ".join(str(p) for p in SALIDAS.values()))


if __name__ == "__main__":
    main()
