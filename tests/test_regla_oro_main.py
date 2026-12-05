"""T1 - Regla de oro contra main (vale para las etapas 1, 2 y 3).

Con la radiacion apagada, el tank.py de rad-solar debe reproducir el de main:
sol.y completo y todo tank.data, con rtol 1e-8 (CLAUDE.md, regla de oro).
Se compara contra main y no contra los CSV base porque estos se guardaron con
float_format="%.6g" (tank.py:806): solo 6 cifras, rtol 1e-8 imposible.

Referencia: cryoevap/ de la rama main extraido con `git archive` a una carpeta
temporal (solo lectura; main no se modifica) y corrido en un subproceso, para
que los dos paquetes `cryoevap` no choquen en el mismo interprete.

Caso corto: parametros de scripts/caso_base_mejillones.py, t_f = 3 h, salida
cada 60 s (CLAUDE.md: mismo t_f con y sin sol, salida fina en las primeras 3 h).
Medido: 1,8 s (LF 0,9) y 3,4 s (LF 0,7) por corrida.

Formas de apagar el sol (acordadas):
  "I_None" : sin argumentos nuevos -> I_pared = I_techo = None
  "alpha0" : alpha = 0 con I = 500 W/m2 constante
  "I_cero" : alpha = 0,26 con I = 0
  "techo_Neumann" (T13): sol solo en el techo, roof_BC = Neumann -> el techo lo ignora
  "Robin_U0"           : sol solo en el techo, roof_BC = Robin con U_roof = 0 -> Bi = 0 = Neumann
"alpha0" e "I_cero" fallan con TypeError hasta que set_EnvironmentalProps
acepte alpha, I_pared e I_techo (tests antes que la implementacion).
"""
import io
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np
import pytest

# OJO: este modulo NO importa cryoevap a nivel de modulo. El subproceso de
# referencia lo importa para reusar construir()/correr() con el cryoevap de main.

ROOT = Path(__file__).resolve().parents[1]
RTOL = 1e-8          # CLAUDE.md, regla de oro
T_F = 3 * 3600       # s, horizonte corto
DT_SAL = 60          # s, salida fina
LF_LIST = [0.9, 0.7] # CLAUDE.md: LF de prueba entre 0,7 y 0,9

# ---- Parametros: copia exacta de scripts/caso_base_mejillones.py ----
V_TANK, A_RATIO, E_WALL, P_OP = 25000.0, 0.5, 0.4572, 101325
T_AIR = T_AVG = 294.5292     # K
T_RANGE = 10.3609            # K
H_ENV = 10.84706             # W/m2K
U_L = U_V = 8.81086e-2       # W/m2K
U_B = 8.78862e-2             # W/m2K
H_L = 147.3293               # W/m2K
U_ROOF, ROOF_BC = 0.0, "Neumann"
K_W, RHO_W, CP_W = 0.0411, 60, 900
ETA_W, T_INIT, Q_B_FIX = 0.70, True, None
DZ, DR = 0.05, 0.01          # m

I_CTE = 500.0   # W/m2, valor arbitrario > 0; con alpha = 0 no debe tener efecto


def _I_constante(t):
    """I = 500 W/m2; acepta escalar y arreglo (como T_env)."""
    return np.full_like(np.asarray(t, dtype=float), I_CTE)


def _I_cero(t):
    """I = 0; acepta escalar y arreglo."""
    return np.zeros_like(np.asarray(t, dtype=float))


VARIANTES = {
    "I_None": {},
    "alpha0": dict(alpha=0.0, I_pared=_I_constante, I_techo=_I_constante),
    "I_cero": dict(alpha=0.26, I_pared=_I_cero, I_techo=_I_cero),
    "techo_Neumann": dict(alpha=0.26, I_techo=_I_constante),
    "Robin_U0": dict(roof_BC="Robin", U_roof=0.0, alpha=0.26, I_techo=_I_constante),
}


def construir(Tank, Cryogen, LF, roof_BC=ROOF_BC, U_roof=U_ROOF, **extra_env):
    """Misma construccion que construir() de scripts/caso_base_mejillones.py,
    con salida cada DT_SAL. Recibe las clases para usar la misma funcion con
    el cryoevap de main (subproceso) y el de rad-solar (este proceso).
    roof_BC y U_roof: por defecto, los del caso base (Neumann, 0)."""
    d_i = ((4 * V_TANK) / (np.pi * A_RATIO)) ** (1 / 3)
    d_o = d_i + 2 * E_WALL
    tk = Tank(d_i, d_o, V_TANK, LF)
    tk.set_HeatTransProps(U_L, U_V, T_AIR, Q_b_fixed=Q_B_FIX, Q_roof=0, eta_w=ETA_W,
                          k_w=K_W, rho_w=RHO_W, cp_w=CP_W, h_L=H_L, T_init=T_INIT)
    tk.U_b = U_B
    nh3 = Cryogen(name="ammonia")
    nh3.set_coolprops(P_OP)
    tk.cryogen = nh3
    tk.set_EnvironmentalProps(T_avg_day=T_AVG, T_range_day=T_RANGE, h_env=H_ENV,
                              p_anual=None, **extra_env)
    n_z = 1 + int(np.round(tk.l_V / DZ, 0))
    n_r = 1 + int(np.round((tk.d_o - tk.d_i) / (2 * DR), 0))
    tk.z_grid = np.linspace(0, 1, n_z)
    tk.r_grid = np.linspace(0, 1, n_r)
    tk.U_roof = U_roof
    tk.roof_BC = roof_BC
    tk.time_interval = DT_SAL
    return tk


def correr(Tank, Cryogen, LF, **extra_env):
    """Corre T_F y devuelve {nombre: arreglo}: t, y (sol.y completo) y cada data[k]."""
    tk = construir(Tank, Cryogen, LF, **extra_env)
    tk.evaporate(T_F)
    out = {"t": np.asarray(tk.sol.t), "y": np.asarray(tk.sol.y)}
    for k, v in tk.data.items():
        out[f"data_{k}"] = np.asarray(v, dtype=float)
    return out


# Script del subproceso: importa el cryoevap de main y reusa este modulo.
_SCRIPT_REF = r'''
import sys
from pathlib import Path
main_root, tests_dir, salida = sys.argv[1:4]
sys.path[:0] = [main_root, tests_dir]
import numpy as np
import cryoevap
# Seguridad: el paquete importado debe ser el extraido de main, no el del repo.
assert Path(cryoevap.__file__).resolve().is_relative_to(Path(main_root).resolve()), cryoevap.__file__
from cryoevap.storage_tanks import Tank
from cryoevap.cryogens import Cryogen
import test_regla_oro_main as t1
res = {}
for LF in t1.LF_LIST:
    for k, v in t1.correr(Tank, Cryogen, LF).items():
        res[f"LF{LF}|{k}"] = v
np.savez(salida, **res)
'''


@pytest.fixture(scope="module")
def ref_main(tmp_path_factory):
    """Corre el caso corto con el tank.py de main y devuelve {LF: {nombre: arreglo}}."""
    base = tmp_path_factory.mktemp("ref_main")
    codigo = base / "main_src"          # cryoevap/ de main
    scripts = base / "script"           # script aparte del codigo extraido
    codigo.mkdir()
    scripts.mkdir()
    tar = subprocess.run(["git", "-C", str(ROOT), "archive", "--format=tar", "main", "cryoevap"],
                         check=True, capture_output=True).stdout
    with tarfile.open(fileobj=io.BytesIO(tar)) as tf:
        tf.extractall(codigo, filter="data")
    script = scripts / "correr_ref.py"
    script.write_text(_SCRIPT_REF, encoding="utf-8")
    salida = base / "ref.npz"
    # -I: no agrega el directorio actual ni PYTHONPATH a sys.path; cwd aparte.
    subprocess.run([sys.executable, "-I", str(script), str(codigo), str(Path(__file__).parent), str(salida)],
                   check=True, cwd=scripts)
    ref = {LF: {} for LF in LF_LIST}
    with np.load(salida) as z:
        for clave in z.files:
            lf, nombre = clave.split("|", 1)
            ref[float(lf[2:])][nombre] = z[clave]
    return ref


@pytest.mark.lento
@pytest.mark.parametrize("variante", list(VARIANTES))
@pytest.mark.parametrize("LF", LF_LIST)
def test_regla_oro_contra_main(ref_main, LF, variante):
    import cryoevap
    from cryoevap.storage_tanks import Tank
    from cryoevap.cryogens import Cryogen
    # Este proceso debe usar el cryoevap del repo (rama rad-solar), no el de main.
    assert Path(cryoevap.__file__).resolve().is_relative_to(ROOT), cryoevap.__file__

    nuevo = correr(Tank, Cryogen, LF, **VARIANTES[variante])
    ref = ref_main[LF]

    # Toda salida de main debe seguir existiendo; columnas nuevas (p. ej. Q_roof)
    # se permiten y no se comparan, porque main no las tiene.
    faltan = set(ref) - set(nuevo)
    assert set(ref) <= set(nuevo), f"faltan en rad-solar: {sorted(faltan)}"
    for k in ref:   # solo claves de main
        assert nuevo[k].shape == ref[k].shape, k
        # atol = 0: solo cuenta rtol (hay datos ~1e-10, p. ej. Q_Vw en t = 0).
        np.testing.assert_allclose(nuevo[k], ref[k], rtol=RTOL, atol=0,
                                   err_msg=f"LF={LF}, variante={variante}, {k}")
