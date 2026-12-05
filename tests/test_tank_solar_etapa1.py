"""Etapa 1 - Radiacion solar en la pared mojada (tests T2 a T7).

Modelo sol-aire (solo en la BC exterior; T_air no cambia):
T_sol,p(t) = T_air(t) + alpha*I_pared(t)/h_o, con h_o = h_env.
En la etapa 1, T_sol,p reemplaza a T_env(t) solo en la pared mojada:
  tank.py:236 (CI del nodo exterior), 367 (BC exterior algebraica),
  383 (BC exterior diferencial) y 438 (Q_L_in_instant, postproceso).
Interfaz acordada: set_EnvironmentalProps(..., alpha=0.0, I_pared=None, I_techo=None)
y tk.T_sol_p(t), que acepta escalar y arreglo.

T1 (regla de oro) esta en tests/test_regla_oro_main.py.
Tests `lento`: integran el sistema completo (tiempos medidos en cada uno).
"""
import numpy as np
import pytest
from scipy.integrate import simpson
from scipy.optimize import root

from cryoevap.cryogens import Cryogen
from cryoevap.storage_tanks import Tank

import test_regla_oro_main as t1
from test_regla_oro_main import H_ENV, I_CTE, LF_LIST, T_AVG, T_F, T_RANGE, _I_constante, construir

ALPHA = 0.26                     # base: pintura blanca tipica, Cengel Tabla 3-3 (hipotesis)
DT_SOL = ALPHA * I_CTE / H_ENV   # [K] alpha*I/h_o = 0,26*500/10,84706 = 11,98 K


# ---------- ayudas ----------

def tanque(LF=0.9, sol=True):
    """Caso base corto; con sol: alpha = 0,26 e I_pared = 500 W/m2 constante."""
    extra = dict(alpha=ALPHA, I_pared=_I_constante) if sol else {}
    return construir(Tank, Cryogen, LF, **extra)


def geometria(tk):
    """r [m] de cada nodo, dr [m] y c = k_w/(2 dr), igual que tank.py:356-359."""
    r = tk.r_grid * (tk.d_o - tk.d_i) * 0.5 + tk.d_i * 0.5
    dr = (tk.r_grid[1] - tk.r_grid[0]) * (tk.d_o - tk.d_i) * 0.5
    return r, dr, tk.k_w / (2 * dr)


def estado(tk):
    """y para sys_wall: [T_V (n_z nodos), T_w (n_r nodos)]. sys_wall usa y[0] como T_L
    (tank.py:347), asi que T_V = T_sat. Pared con perfil curvo, no trivial."""
    s, T_sat = tk.r_grid, tk.cryogen.T_sat
    T_w = T_sat + (T_AVG - T_sat) * (0.3 * s + 0.7 * s**2)
    return np.concatenate([np.full(len(tk.z_grid), T_sat), T_w])


# ---------- T2: T_sol,p ----------

def test_T2_T_sol_p():
    con, sin = tanque(sol=True), tanque(sol=False)
    t = np.array([0.0, 1800.0, 3600.0, 10800.0])
    assert np.isclose(DT_SOL, 11.9848, rtol=1e-5)                       # valor a mano
    np.testing.assert_allclose(con.T_sol_p(t), con.T_env(t) + DT_SOL, rtol=1e-12)
    np.testing.assert_array_equal(con.T_env(t), sin.T_env(t))           # T_air no cambia
    np.testing.assert_array_equal(sin.T_sol_p(t), sin.T_env(t))         # sin sol: T_sol,p = T_air
    assert np.ndim(con.T_sol_p(3600.0)) == 0                            # acepta escalar


# ---------- T3: error claro si h_env = 0 con sol ----------

def test_T3_error_si_h_env_cero():
    tk = tanque(sol=False)
    with pytest.raises(ValueError):
        tk.set_EnvironmentalProps(T_avg_day=T_AVG, T_range_day=T_RANGE, h_env=0, p_anual=None,
                                  alpha=ALPHA, I_pared=_I_constante)
    # sin sol, h_env = 0 sigue permitido (comportamiento actual)
    tk.set_EnvironmentalProps(T_avg_day=T_AVG, T_range_day=T_RANGE, h_env=0, p_anual=None)


# ---------- T4: ecuaciones nodo a nodo (estado fijo, sin integrar) ----------

@pytest.mark.parametrize("LF", LF_LIST)
def test_T4_bc_exterior_sys_wall(LF):
    con, sin = tanque(LF, True), tanque(LF, False)
    t = 3600.0
    d_con = con.sys_wall(t, estado(con))     # sys_wall corrige T[0] y T[-1] en el lugar
    d_sin = sin.sys_wall(t, estado(sin))
    r, dr, c = geometria(con)
    h, a_w, k = con.h_env, con.alpha_w, con.k_w

    # Linea 367: T_N = (h T_sol,p + 4c T_{N-1} - c T_{N-2})/(3c + h)
    #   => Delta T_N = h * Delta T_sol,p / (3c + h) = alpha I / (3c + h)
    dT_N = ALPHA * I_CTE / (3 * c + h)
    np.testing.assert_allclose(con.T_w[-1] - sin.T_w[-1], dT_N, rtol=1e-10)
    np.testing.assert_array_equal(con.T_w[:-1], sin.T_w[:-1])

    # Linea 383: dT_N/dt = a_w [ h/(k r_o) (T_sol,p - T_N) + (2T_N - 5T_{N-1} + 4T_{N-2} - T_{N-3})/dr^2 ]
    #   T_N ya corregido (367) entra en dos terminos: el convectivo (-T_N) y el 2T_N de la 2a derivada
    #   => Delta = a_w [ h/(k r_o) (Delta T_sol,p - Delta T_N) + 2 Delta T_N / dr^2 ]
    esperado = a_w * ((h / (k * r[-1])) * (DT_SOL - dT_N) + 2 * dT_N / dr**2)
    np.testing.assert_allclose(d_con[-1] - d_sin[-1], esperado, rtol=1e-10)

    # Linea 379, nodo N-1 (vecino de T_N): dT = a_w/r (dT/dr + r d2T/dr2), centradas
    #   => Delta = a_w Delta T_N (1/(2 dr r_{N-1}) + 1/dr^2)
    esperado_2 = a_w * dT_N * (1 / (2 * dr * r[-2]) + 1 / dr**2)
    np.testing.assert_allclose(d_con[-2] - d_sin[-2], esperado_2, rtol=1e-10)

    # Resto de los nodos: sin cambio
    np.testing.assert_array_equal(d_con[:-2], d_sin[:-2])


@pytest.mark.parametrize("LF", LF_LIST)
def test_T4_ci_pared(LF):
    """Linea 236: Tw_0[-1] = (h T_sol,p(0) + 4c Tw_0[-2] - c Tw_0[-3])/(3c + h)."""
    con, sin = tanque(LF, True), tanque(LF, False)
    # 120 s = 3 salidas: _reconstruct necesita >= 3 (dydt usa y[-3], tank.py:742).
    # Solo se lee la CI en sol.y[:, 0].
    con.evaporate(120)
    sin.evaporate(120)
    y_con, y_sin = con.sol.y[:, 0], sin.sol.y[:, 0]
    _, _, c = geometria(con)
    np.testing.assert_allclose(y_con[-1] - y_sin[-1], ALPHA * I_CTE / (3 * c + con.h_env), rtol=1e-10)
    np.testing.assert_array_equal(y_con[:-1], y_sin[:-1])


def test_T4_Q_L_inst():
    """Linea 438: Q_L,inst = U_L A_L (T_sol,p - T_sat) => Delta = U_L A_L alpha I / h_o."""
    con, sin = tanque(sol=True), tanque(sol=False)
    t = np.array([0.0, 3600.0])
    esperado = con.U_L * con.A_L * DT_SOL
    np.testing.assert_allclose(con.Q_L_in_instant(t) - sin.Q_L_in_instant(t), esperado, rtol=1e-10)


# ---------- T5: signo fisico (3 h) ----------

@pytest.mark.lento
@pytest.mark.parametrize("LF", LF_LIST)
def test_T5_signo_fisico(LF):
    """~2 s (LF 0,9) y ~4 s (LF 0,7) por corrida."""
    con, sin = tanque(LF, True), tanque(LF, False)
    con.evaporate(T_F)
    sin.evaporate(T_F)
    # Nodo exterior mas caliente con sol
    assert np.all(con.data["T_w_raw"][-1] > sin.data["T_w_raw"][-1])
    # Calor que ENTRA por la cara exterior: -Q_env_w (tank.py:670, Q_env_w > 0 hacia afuera)
    assert np.all(-con.data["Q_env_w"] > -sin.data["Q_env_w"])
    # Q_L NO se compara: en 3 h el sol casi no llega al liquido (difusion ~76 h) y la
    # diferencia fisica queda bajo el ruido del integrador. El nodo interior de sol.y
    # (integrado por tank.py:382) difiere hasta ~0,02 K entre corridas por pasos distintos,
    # lo que da |Delta Q_L|/Q_L de hasta ~4e-3 ya a los 60 s. Lo que el sol aporta al
    # liquido se verifica en T7 (b): int Delta q'_L << int Delta q'_env.


# ---------- T6: estado estacionario de la pared vs resistencias en serie ----------

@pytest.mark.parametrize("sol", [False, True])
@pytest.mark.parametrize("LF", LF_LIST)
def test_T6_estacionario_pared(LF, sol):
    tk = tanque(LF, sol)
    t, T_sat, n_z = 0.0, tk.cryogen.T_sat, len(tk.z_grid)
    r, dr, _ = geometria(tk)
    r_i, r_o = r[0], r[-1]
    T_ext = tk.T_sol_p(t)                    # I constante: T_sol,p congelado en t = 0

    def armar(T_int):                        # bordes arbitrarios: sys_wall los corrige (365, 367)
        return np.concatenate([np.full(n_z, T_sat), [T_sat], T_int, [T_sat]])

    guess = T_sat + (T_ext - T_sat) * (r[1:-1] - r_i) / (r_o - r_i)
    s = root(lambda x: tk.sys_wall(t, armar(x))[1:-1], guess, method="hybr", tol=1e-12)
    assert s.success, s.message
    y = armar(s.x)
    dT = tk.sys_wall(t, y)                   # deja en y los bordes corregidos
    T_num = y[n_z:]

    # Analitico, por unidad de largo: conveccion exterior + conduccion cilindrica + h_L interior
    R = (1 / (2 * np.pi * r_o * tk.h_env) + np.log(r_o / r_i) / (2 * np.pi * tk.k_w)
         + 1 / (2 * np.pi * r_i * tk.H_L))
    q = (T_ext - T_sat) / R
    T_o = T_ext - q / (2 * np.pi * r_o * tk.h_env)
    T_i = T_sat + q / (2 * np.pi * r_i * tk.H_L)
    T_an = T_i + (T_o - T_i) * np.log(r / r_i) / np.log(r_o / r_i)

    err_T = np.max(np.abs(T_num - T_an)) / (T_ext - T_sat)
    q_num = 2 * np.pi * r_i * tk.k_w * (-3 * T_num[0] + 4 * T_num[1] - T_num[2]) / (2 * dr)
    print(f"\nT6 LF={LF} sol={sol}: err_T={err_T:.2e}, err_q={(q_num - q) / q:+.2e}, "
          f"dT0/dt={dT[0]:+.1e}, dTN/dt={dT[-1]:+.1e} K/s (diagnostico)")
    assert err_T < 1e-3
    np.testing.assert_allclose(q_num, q, rtol=1e-3)


# ---------- T7: balances (malla fina) ----------

DR_FINO = 0.0025    # m; en DR = 0,01 m el balance no cierra al 1 % ni en main (exploracion)
DT_FINO = 10        # s; salida
T_VENTANA = 600     # s; (a) excluye el salto de la CI (pared a T_air, liquido a T_sat)


def correr_fino(monkeypatch, LF, sol, DR=DR_FINO):
    monkeypatch.setattr(t1, "DR", DR)        # construir() lee DR del modulo de T1
    tk = tanque(LF, sol)
    tk.time_interval = DT_FINO
    tk.evaporate(T_F)
    return tk


def terminos_pared(tk, t_a=0.0):
    """[int q'_env dt, int q'_L dt, Delta E'] por unidad de largo en [t_a, t_f], desde sol.y.
    q'_env = 2 pi r_o k dT/dr|_o (entra), q'_L = 2 pi r_i k dT/dr|_i (sale al liquido),
    E' = rho_w cp_w int T 2 pi r dr (simpson). Mismas diferencias que tank.py:661-662."""
    m = tk.sol.t >= t_a
    t, T = tk.sol.t[m], tk.data["T_w_raw"][:, m]
    r, dr, _ = geometria(tk)
    q_env = 2 * np.pi * r[-1] * tk.k_w * (3 * T[-1] - 4 * T[-2] + T[-3]) / (2 * dr)
    q_L = 2 * np.pi * r[0] * tk.k_w * (-3 * T[0] + 4 * T[1] - T[2]) / (2 * dr)
    E = tk.rho_w * tk.cp_w * simpson(T * 2 * np.pi * r[:, None], x=r, axis=0)
    return np.array([np.trapezoid(q_env, t), np.trapezoid(q_L, t), E[-1] - E[0]])


def eps(a):
    """(entra - sale - acumulado) / max(|entra|, |sale|, |acumulado|)."""
    return (a[0] - a[1] - a[2]) / np.max(np.abs(a))


def eps_masa(tk):
    """rho_L Delta V_L vs int B_L dt, con B_L corregido al area d_o de la EDO
    (tank.py:820 usa d_o; _reconstruct, tank.py:665, usa d_i). Igual que
    scripts/balance_masa_mejillones.py, variante 'area d_o'."""
    dH = tk.cryogen.h_V - tk.cryogen.h_L
    B_L = tk.data["B_L"] + (tk.d_o / tk.d_i - 1) * tk.data["Q_L"] / dH
    dm = tk.cryogen.rho_L * (tk.data["V_L"][0] - tk.data["V_L"][-1])
    return (dm - np.trapezoid(B_L, tk.sol.t)) / dm


@pytest.mark.lento
@pytest.mark.parametrize("LF", LF_LIST)
def test_T7_balances(monkeypatch, LF):
    """~50 s (LF 0,9) y ~100 s (LF 0,7)."""
    con, sin = correr_fino(monkeypatch, LF, True), correr_fino(monkeypatch, LF, False)
    e_con, e_sin = eps(terminos_pared(con, T_VENTANA)), eps(terminos_pared(sin, T_VENTANA))
    e_delta = eps(terminos_pared(con) - terminos_pared(sin))           # desde t = 0
    m_con, m_sin = eps_masa(con), eps_masa(sin)
    print(f"\nT7 LF={LF}: (a) con={e_con:+.2e} sin={e_sin:+.2e} "
          f"[desde 0: con={eps(terminos_pared(con)):+.2e}, diagnostico]  "
          f"(b) delta={e_delta:+.2e}  (c) masa con={m_con:+.2e} sin={m_sin:+.2e}")
    assert abs(e_con) < 0.01 and abs(e_sin) < 0.01     # (a) pared, [600 s, 3 h]
    assert abs(e_delta) < 0.01                         # (b) energia extra del sol, [0, 3 h]
    assert abs(m_con) < 0.01 and abs(m_sin) < 0.01     # (c) masa del liquido


@pytest.mark.lento
def test_T7_convergencia_balance_delta(monkeypatch):
    """El error de (b) es de discretizacion: baja al refinar dr. LF 0,9, ~70 s."""
    err = []
    for DR in (0.01, 0.005, 0.0025):
        con, sin = correr_fino(monkeypatch, 0.9, True, DR), correr_fino(monkeypatch, 0.9, False, DR)
        err.append(abs(eps(terminos_pared(con) - terminos_pared(sin))))
    print(f"\nT7 convergencia |eps_delta| (DR = 0,01 / 0,005 / 0,0025): {err}")
    assert err[0] > err[1] > err[2]
