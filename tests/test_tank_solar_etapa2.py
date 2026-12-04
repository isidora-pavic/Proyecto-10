"""Etapa 2 - Radiacion solar en la pared seca (tests T8 a T12).

La pared seca usa el modelo de U (sin inercia termica). El calor que entra,
U_V A_V (T_sol,p - T_V), se reparte (Yu et al. 2026; tank.py:345-348, 469-472):
  (1 - eta_w) -> calienta el vapor:  S_wall (tank.py:348)
  eta_w       -> directo a la interfase: Q_w_i (tank.py:472); tambien en v_z (tank.py:488)
Postproceso: Q_V (tank.py:717), de donde salen Q_Vw = eta_w Q_V, B_L y BOG.
En la etapa 2, T_env(t) -> T_sol_p(t) en 348, 472 y 717.

T1 (regla de oro) esta en tests/test_regla_oro_main.py.
"""
import numpy as np
import pytest
from scipy.optimize import root

import test_regla_oro_main as t1
from test_regla_oro_main import LF_LIST, T_AVG, T_F
from test_tank_solar_etapa1 import DT_SOL, tanque


def estado_vapor(tk):
    """Perfil de vapor fijo y no trivial: T_sat en la interfase, sube hacia T_AVG."""
    z, T_sat = tk.z_grid, tk.cryogen.T_sat
    return T_sat + (T_AVG - T_sat) * (1 - np.exp(-3 * z))


def dQ_w_i_esperado(tk):
    """Delta Q_w_i = U_V A_V eta_w Delta T_sol,p   (tank.py:472)."""
    return tk.U_V * tk.A_V * tk.eta_w * DT_SOL


def dv_z_esperado(tk):
    """Delta v_z = 4 Delta Q_w_i / (Delta h_LV rho_V,sat pi d_i^2)   (tank.py:491-492)."""
    dH = tk.cryogen.h_V - tk.cryogen.h_L
    return 4 * dQ_w_i_esperado(tk) / (dH * tk.cryogen.rho_V_sat * np.pi * tk.d_i**2)


# ---------- T8: S_wall en la EDO del vapor (estado fijo) ----------

@pytest.mark.parametrize("LF", LF_LIST)
def test_T8_S_wall_sys_temperature(LF):
    con, sin = tanque(LF, True), tanque(LF, False)
    t = 3600.0
    d_con = con.sys_temperature(t, estado_vapor(con))
    d_sin = sin.sys_temperature(t, estado_vapor(sin))
    c = con.cryogen                                   # mismas propiedades: mismo perfil T
    T = estado_vapor(con)
    dz = (con.z_grid[1] - con.z_grid[0]) * con.l * (1 - con.LF)
    a = c.k_V_avg / (c.rho_V_avg * c.cp_V_avg)        # difusividad del vapor (tank.py:328)
    dT_dz = (T[1:-1] - T[:-2]) / dz                   # upwind (tank.py:340)

    # tank.py:351: dT/dt = a d2T/dz2 - (v_z - v_int) dT/dz + (a/k_V) S_wall
    #   S_wall = (4 U_V d_o/d_i^2)(T_sol,p - T)(1 - eta_w)    -> Delta S_wall = (4 U_V d_o/d_i^2)(1 - eta_w) Delta T_sol,p
    #   v_z - v_int = v_z (1 - rho_V/rho_L)                    -> Delta = Delta v_z (1 - rho_V/rho_L)
    dS = (4 * con.U_V * con.d_o / con.d_i**2) * (1 - con.eta_w) * DT_SOL
    esperado = (a / c.k_V_avg) * dS - dv_z_esperado(con) * (1 - c.rho_V_avg / c.rho_L) * dT_dz
    np.testing.assert_allclose(d_con[1:-1] - d_sin[1:-1], esperado, rtol=1e-10,
                               atol=1e-10 * np.max(np.abs(esperado)))
    assert d_con[0] == d_sin[0] == 0                                  # interfase isoterma (tank.py:356)
    # Neumann (tank.py:364): dT_N = (4 dT_{N-1} - dT_{N-2})/3
    d = d_con - d_sin
    np.testing.assert_allclose(d[-1], (4 * d[-2] - d[-3]) / 3, rtol=1e-10)


# ---------- T9: Q_w_i y v_z (estado fijo) ----------

@pytest.mark.parametrize("LF", LF_LIST)
def test_T9_Q_w_i_y_v_z(LF):
    con, sin = tanque(LF, True), tanque(LF, False)
    t = 3600.0
    for tk in (con, sin):
        tk.cryogen.Tv_avg = tk.cryogen.T_sat + 20.0       # mismo estado en ambos
    np.testing.assert_allclose(con.Q_w_i(t) - sin.Q_w_i(t), dQ_w_i_esperado(con), rtol=1e-10)
    np.testing.assert_allclose(con.v_z(t) - sin.v_z(t), dv_z_esperado(con), rtol=1e-10)


# ---------- T10: Q_V en el postproceso (sobre una solucion) ----------

@pytest.mark.parametrize("LF", LF_LIST)
def test_T10_Q_V_postproceso(LF):
    tk = tanque(LF, True)
    tk.evaporate(600)                                     # 11 salidas de 60 s
    d, t = tk.data, tk.sol.t
    l_L = tk.sol.y[0] / tk.A_T
    # tank.py:717: Q_V = U_V pi d_o (l - l_L) (T_sol,p(t) - Tv_avg), con t arreglo
    Q_V = tk.U_V * np.pi * tk.d_o * (tk.l - l_L) * (tk.T_sol_p(t) - d["Tv_avg"])
    np.testing.assert_allclose(d["Q_V"], Q_V, rtol=1e-12)
    np.testing.assert_allclose(d["Q_Vw"], tk.eta_w * Q_V, rtol=1e-12)
    # La cadena hasta B_L (evap_rate, tank.py:443) usa este Q_Vw
    dH = tk.cryogen.h_V - tk.cryogen.h_L
    np.testing.assert_allclose(d["B_L"], (d["Q_b"] + d["Q_L"] + d["Q_VL"] + d["Q_Vw"]) / dH, rtol=1e-12)


# ---------- T11: signo fisico (3 h) ----------

@pytest.mark.lento
@pytest.mark.parametrize("LF", LF_LIST)
def test_T11_signo_fisico(LF):
    """~2 s (LF 0,9) y ~4 s (LF 0,7) por corrida."""
    con, sin = tanque(LF, True), tanque(LF, False)
    con.evaporate(T_F)
    sin.evaporate(T_F)
    c, s = con.data, sin.data
    assert np.all(c["Tv_avg"][1:] > s["Tv_avg"][1:])     # vapor mas caliente (t > 0)
    assert np.all(c["Q_Vw"] > s["Q_Vw"])                 # mas calor directo a la interfase
    assert np.all(c["Q_VL"][1:] > s["Q_VL"][1:])         # vapor mas caliente -> mas Q_VL (t > 0)
    # B_L y BOG: integrados en 3 h, NO punto a punto. B_L incluye Q_L, cuyo ruido del
    # integrador (etapa 1: hasta ~0,4 %, ~300 W) supera a Delta Q_Vw (~190 W, LF 0,9).
    # Emulacion previa: Delta B_L < 0 en 1 instante (LF 0,9); integrales siempre > 0.
    assert np.trapezoid(c["B_L"] - s["B_L"], con.sol.t) > 0
    assert np.trapezoid(c["BOG"] - s["BOG"], con.sol.t) > 0


# ---------- T12: estacionario del vapor vs analitico (opcional, acordado) ----------

def estacionario_vapor(LF, sol, DZ, monkeypatch):
    """Resuelve dT/dt = 0 en sys_temperature con propiedades y v_z congelados,
    techo Neumann. Devuelve (z, T_num, T_an, Pe)."""
    monkeypatch.setattr(t1, "DZ", DZ)
    tk = tanque(LF, sol)
    c = tk.cryogen
    v_z0 = tk.v_z(0.0)
    c.update_rho_V = c.update_k_V = c.update_cp_V = lambda *a: None   # propiedades fijas (sat.)
    tk.v_z = lambda t: v_z0                                            # v_z fija
    T_sat, n = c.T_sat, len(tk.z_grid)
    L = tk.l * (1 - tk.LF)
    z = tk.z_grid * L
    T_s = tk.T_sol_p(0.0)

    def residuo(x):                                   # incognitas T_1..T_N; T_0 = T_sat
        T = np.concatenate([[T_sat], x])
        dT = tk.sys_temperature(0.0, T)
        return np.concatenate([dT[1:-1], [3 * T[-1] - 4 * T[-2] + T[-3]]])   # Neumann algebraico

    s = root(residuo, np.full(n - 1, 0.5 * (T_sat + T_s)), method="hybr", tol=1e-13)
    r = residuo(s.x)
    assert np.max(np.abs(r[:-1])) < 1e-12 and abs(r[-1]) < 1e-10, "no convergio"  # medido ~1e-16, ~3e-14
    T_num = np.concatenate([[T_sat], s.x])

    # Analitico (derivado de tank.py:351 en estado estacionario; comparar con
    # Huerta y Vesovic 2019, Eq. 22 y 25, que no esta en P10_Fuentes):
    #   a T'' - w T' + beta (T_sol,p - T) = 0,  T(0) = T_sat,  T'(L) = 0
    #   w = v_z (1 - rho_V/rho_L), beta = (a/k_V)(4 U_V d_o/d_i^2)(1 - eta_w)
    #   T - T_sol,p = A e^{m1 z} + B e^{m2 z},  m = [w +- sqrt(w^2 + 4 a beta)]/(2a)
    a = c.k_V_avg / (c.rho_V_avg * c.cp_V_avg)
    w = v_z0 * (1 - c.rho_V_avg / c.rho_L)
    beta = a / c.k_V_avg * (4 * tk.U_V * tk.d_o / tk.d_i**2) * (1 - tk.eta_w)
    raiz = np.sqrt(w**2 + 4 * a * beta)
    m1, m2 = (w + raiz) / (2 * a), (w - raiz) / (2 * a)
    A, B = np.linalg.solve([[1.0, 1.0], [m1 * np.exp(m1 * L), m2 * np.exp(m2 * L)]], [T_sat - T_s, 0.0])
    T_an = T_s + A * np.exp(m1 * z) + B * np.exp(m2 * z)
    return z, T_num, T_an, w * L / a


@pytest.mark.parametrize("sol", [False, True])
@pytest.mark.parametrize("LF", LF_LIST)
def test_T12_estacionario_vapor(LF, sol, monkeypatch):
    T_sat = tanque(LF, False).cryogen.T_sat
    err = []
    for DZ in (0.05, 0.025):
        z, T_num, T_an, Pe = estacionario_vapor(LF, sol, DZ, monkeypatch)
        err.append(np.max(np.abs(T_num - T_an)) / np.max(np.abs(T_an - T_sat)))
    print(f"\nT12 LF={LF} sol={sol}: Pe={Pe:.2f}, err(dz)={err[0]:.2e}, err(dz/2)={err[1]:.2e}, "
          f"razon={err[0] / err[1]:.2f}")
    assert err[0] < 1e-2                        # escala T - T_sat
    assert 1.7 < err[0] / err[1] < 2.3          # orden 1 (upwind, tank.py:340)
