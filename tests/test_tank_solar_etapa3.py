"""Etapa 3 - Radiacion solar en el techo (tests T14 a T17; T13 esta en T1).

Robin del techo corregido (Huerta y Vesovic 2019, Eq. 30, segun el enunciado;
el paper no esta en P10_Fuentes): c = U_roof/k_V, SIN (1 - eta_w), dz en metros.
  Algebraico:  (3 + 2Bi) T_N = 2Bi T_sol,t + 4T_{N-1} - T_{N-2},   Bi = U_roof dz / k_V
  Diferencial (derivada en t, incluye dBi/dt; acordado, opcion A):
    (3 + 2Bi) dT_N = 2Bi dT_sol,t + 4 dT_{N-1} - dT_{N-2} + 2 (dBi/dt)(T_sol,t - T_N)
    dBi/dt = Bi (l_V'/l_V - k_avg'/k_avg),  l_V' = -V_L'/A_T,  k_avg' = simpson(k'(T) dT)
T_sol,t = T_air + alpha I_techo / h_o (el techo no recibe reflejada).
"""
import numpy as np
import pytest
from scipy.optimize import root

from cryoevap.cryogens import Cryogen
from cryoevap.storage_tanks import Tank

import test_regla_oro_main as t1
from test_regla_oro_main import H_ENV, LF_LIST, T_F, T_RANGE, U_V, _I_constante, construir
from test_tank_solar_etapa1 import ALPHA

I_TECHO = 800.0   # W/m2; distinto de I_pared (500) para detectar si se confunden


def _I_techo(t):
    return np.full_like(np.asarray(t, dtype=float), I_TECHO)


def tanque_techo(LF=0.9, sol=True, U_roof=U_V):
    """Techo Robin con U_roof = U_V (hipotesis declarada); con sol en pared y techo."""
    extra = dict(alpha=ALPHA, I_pared=_I_constante, I_techo=_I_techo) if sol else {}
    return construir(Tank, Cryogen, LF, roof_BC="Robin", U_roof=U_roof, **extra)


def residuo_robin(tk, y, t):
    """r = (3 + 2Bi) T_N - 2Bi T_sol,t - 4T_{N-1} + T_{N-2}, con Bi del estado y:
    k_V,avg por update_k_V sobre el perfil (como en sys_temperature) y l_V = l - V_L/A_T."""
    n = len(tk.z_grid)
    T = y[1:n + 1]
    tk.cryogen.update_k_V(tk.z_grid, T)
    dz = (tk.z_grid[1] - tk.z_grid[0]) * (tk.l - y[0] / tk.A_T)
    Bi = tk.U_roof * dz / tk.cryogen.k_V_avg
    return (3 + 2 * Bi) * T[-1] - 2 * Bi * tk.T_sol_t(t) - 4 * T[-2] + T[-3], Bi


# ---------- T_sol,t ----------

def test_T_sol_t():
    tk = tanque_techo(sol=True)
    t = np.array([0.0, 3600.0])
    np.testing.assert_allclose(tk.T_sol_t(t), tk.T_env(t) + ALPHA * I_TECHO / H_ENV, rtol=1e-12)
    sin = tanque_techo(sol=False)
    np.testing.assert_array_equal(sin.T_sol_t(t), sin.T_env(t))       # sin sol: T_sol,t = T_air
    assert np.ndim(tk.T_sol_t(3600.0)) == 0


# ---------- T14: CI del techo (tank.py:251-253) ----------

@pytest.mark.parametrize("sol", [False, True])
@pytest.mark.parametrize("LF", LF_LIST)
def test_T14_ci_techo(LF, sol):
    tk = tanque_techo(LF, sol)
    k0 = tk.cryogen.k_V_avg                  # k saturado: en t = 0 update_k_V no actua (NaN en T_sat)
    dz = (tk.z_grid[1] - tk.z_grid[0]) * tk.l_V     # en metros: dzeta * l_V (antes era adimensional)
    Bi0 = tk.U_roof * dz / k0                         # sin (1 - eta_w)
    T_sat = tk.cryogen.T_sat
    esperado = (2 * Bi0 * tk.T_sol_t(0.0) + 4 * T_sat - T_sat) / (3 + 2 * Bi0)
    tk.evaporate(120)
    n = len(tk.z_grid)
    np.testing.assert_allclose(tk.sol.y[n, 0], esperado, rtol=1e-12)          # T_N(0)
    np.testing.assert_array_equal(tk.sol.y[1:n, 0], T_sat)                     # resto del vapor


# ---------- T15: BC diferencial del techo ----------

@pytest.mark.parametrize("LF", LF_LIST)
def test_T15a_robin_se_conserva(LF):
    """(a) Con la BC diferencial, el residuo de Robin no cambia en el tiempo: dr/dt = 0
    a lo largo de ydot = RHS(y, t). Independiente de como este escrita la formula.
    Emulacion: |dr/dt|/|4 dT_{N-1}| = 1e-6 a 3,5e-6 con dBi/dt; 1,5e-2 a 5,7e-2 sin el."""
    tk = tanque_techo(LF, sol=True)
    n, T_sat = len(tk.z_grid), tk.cryogen.T_sat
    Tv = T_sat + 50 * (1 - np.exp(-3 * tk.z_grid))
    Tw = np.linspace(T_sat + 5, 290, len(tk.r_grid))
    y = np.concatenate([[tk.V * LF], Tv, Tw])
    t, eps = 3600.0, 1.0
    tk.cryogen.T_V = Tv.copy()
    ydot = tk.sys_isobaric(t, y.copy())
    r_mas, _ = residuo_robin(tk, y + eps * ydot, t + eps)
    r_menos, _ = residuo_robin(tk, y - eps * ydot, t - eps)
    drdt = (r_mas - r_menos) / (2 * eps)
    escala = abs(4 * ydot[n - 1])                                   # |4 dT_{N-1}/dt|
    print(f"\nT15a LF={LF}: |dr/dt|/escala = {abs(drdt) / escala:.2e}")
    assert abs(drdt) / escala < 1e-4


def test_T15b_derivada_T_sol_t_seno():
    """(b) Diferencia centrada (delta = 1 s) vs derivada analitica del seno de T_env (I = 0)."""
    tk = tanque_techo(sol=False)
    w = 2 * np.pi / 86400
    for t in (0.0, 3600.0, 7200.0):
        exacta = 0.5 * T_RANGE * w * np.cos(w * t)           # d/dt [T_avg + 0,5 range sin(w t)]
        np.testing.assert_allclose(tk.dT_sol_t_dt(t), exacta, rtol=1e-6)


def test_T15c_derivada_T_sol_t_tramos():
    """(c) I_techo lineal por tramos (como np.interp de datos_solar): lejos de los nodos,
    dT_sol,t/dt = dT_env/dt + (alpha/h_o) * pendiente del tramo."""
    nodos = np.arange(0, 7201, 600.0)
    valores = 100.0 * (np.arange(len(nodos)) % 5)
    tk = construir(Tank, Cryogen, 0.9, roof_BC="Robin", U_roof=U_V, alpha=ALPHA,
                   I_techo=lambda t: np.interp(t, nodos, valores))
    w = 2 * np.pi / 86400
    for t in (300.0, 1500.0, 2700.0):                        # centros de tramo
        k = int(t // 600)
        pendiente = (valores[k + 1] - valores[k]) / 600.0
        exacta = 0.5 * T_RANGE * w * np.cos(w * t) + ALPHA / H_ENV * pendiente
        np.testing.assert_allclose(tk.dT_sol_t_dt(t), exacta, rtol=1e-8)


# ---------- T16: residuo de Robin en 3 h ----------

@pytest.mark.lento
@pytest.mark.parametrize("LF", LF_LIST)
def test_T16_residuo_robin(LF):
    """|r|/(3 + 2Bi) < 0,01 K para t > 0 (en t = 0 las propiedades son las saturadas;
    la CI se verifica en T14). Emulacion: <= 1,4e-3 K con dBi/dt; hasta 0,075 K sin el.
    ~3 s (LF 0,9) y ~6 s (LF 0,7)."""
    tk = tanque_techo(LF, sol=True)
    tk.evaporate(T_F)
    r = []
    for i, t in enumerate(tk.sol.t[1:], start=1):
        ri, Bi = residuo_robin(tk, tk.sol.y[:, i], t)
        r.append(ri / (3 + 2 * Bi))
    print(f"\nT16 LF={LF}: max |r|/(3+2Bi) = {np.max(np.abs(r)):.2e} K")
    assert np.max(np.abs(r)) < 0.01


# ---------- T17: estacionario del vapor con techo Robin ----------

def estacionario_robin(LF, sol, DZ, monkeypatch):
    monkeypatch.setattr(t1, "DZ", DZ)
    tk = tanque_techo(LF, sol)
    c = tk.cryogen
    v_z0 = tk.v_z(0.0)
    c.update_rho_V = c.update_k_V = c.update_cp_V = lambda *a: None   # propiedades fijas (sat.)
    tk.v_z = lambda t: v_z0
    T_sat, n, k, U = c.T_sat, len(tk.z_grid), c.k_V_avg, tk.U_roof
    L = tk.l * (1 - tk.LF)
    z = tk.z_grid * L
    Bi = U * (z[1] - z[0]) / k
    T_p, T_t = tk.T_sol_p(0.0), tk.T_sol_t(0.0)

    def residuo(x):                                   # interior del codigo + Robin algebraico
        T = np.concatenate([[T_sat], x])
        dT = tk.sys_temperature(0.0, T)
        return np.concatenate([dT[1:-1], [(3 + 2 * Bi) * T[-1] - 2 * Bi * T_t - 4 * T[-2] + T[-3]]])

    s = root(residuo, np.full(n - 1, 0.5 * (T_sat + T_p)), method="hybr", tol=1e-13)
    r = residuo(s.x)
    assert np.max(np.abs(r[:-1])) < 1e-12 and abs(r[-1]) < 1e-10, "no convergio"
    T_num = np.concatenate([[T_sat], s.x])

    # Analitico: a T'' - w T' + beta (T_sol,p - T) = 0, T(0) = T_sat, k T'(L) = U (T_sol,t - T(L))
    #   theta = T - T_sol,p = A e^{m1 z} + B e^{m2 z}
    a = k / (c.rho_V_avg * c.cp_V_avg)
    w = v_z0 * (1 - c.rho_V_avg / c.rho_L)
    beta = a / k * (4 * tk.U_V * tk.d_o / tk.d_i**2) * (1 - tk.eta_w)
    raiz = np.sqrt(w**2 + 4 * a * beta)
    m1, m2 = (w + raiz) / (2 * a), (w - raiz) / (2 * a)
    e1, e2 = np.exp(m1 * L), np.exp(m2 * L)
    A, B = np.linalg.solve([[1.0, 1.0], [(k * m1 + U) * e1, (k * m2 + U) * e2]],
                           [T_sat - T_p, U * (T_t - T_p)])
    T_an = T_p + A * np.exp(m1 * z) + B * np.exp(m2 * z)
    return T_num, T_an


@pytest.mark.parametrize("sol", [False, True])
@pytest.mark.parametrize("LF", LF_LIST)
def test_T17_estacionario_robin(LF, sol, monkeypatch):
    """Emulacion: err = 7,5e-4 a 1,3e-3, razon 1,99 a 2,01."""
    T_sat = tanque_techo(LF, False).cryogen.T_sat
    err = []
    for DZ in (0.05, 0.025):
        T_num, T_an = estacionario_robin(LF, sol, DZ, monkeypatch)
        err.append(np.max(np.abs(T_num - T_an)) / np.max(np.abs(T_an - T_sat)))
    print(f"\nT17 LF={LF} sol={sol}: err(dz)={err[0]:.2e}, err(dz/2)={err[1]:.2e}, razon={err[0] / err[1]:.2f}")
    assert err[0] < 1e-2
    assert 1.7 < err[0] / err[1] < 2.3


# ---------- T18: diagnostico Q_roof (calor que entra por el techo, W) ----------

@pytest.mark.parametrize("techo", ["Neumann", "Robin_U0"])
def test_T18_Q_roof_cero(techo):
    """Techo aislado (Neumann) o Robin con U_roof = 0: Q_roof = 0 exacto, aun con sol en el techo."""
    kw = dict(roof_BC="Robin", U_roof=0.0) if techo == "Robin_U0" else {}
    tk = construir(Tank, Cryogen, 0.9, alpha=ALPHA, I_pared=_I_constante, I_techo=_I_techo, **kw)
    tk.evaporate(600)
    np.testing.assert_array_equal(tk.data["Q_roof"], 0.0)


@pytest.mark.parametrize("sol", [False, True])
@pytest.mark.parametrize("LF", LF_LIST)
def test_T18_Q_roof_robin(LF, sol):
    """Robin: Q_roof = U_roof A_T (T_sol,t - T_N), con T_N de cada instante guardado.
    Signo: > 0 hacia adentro, como Q_V y Q_L (el techo esta mas frio que T_sol,t)."""
    tk = tanque_techo(LF, sol)
    tk.evaporate(600)                                    # 11 salidas de 60 s
    T_N = tk.data["T_V_raw"][-1]
    esperado = tk.U_roof * tk.A_T * (tk.T_sol_t(tk.sol.t) - T_N)
    np.testing.assert_allclose(tk.data["Q_roof"], esperado, rtol=1e-12)
    assert np.all(tk.data["Q_roof"] > 0)
