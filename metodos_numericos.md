# Métodos numéricos

## 1. Código base

El modelo se resuelve con CryoEvap-Tair, un código abierto en Python (licencia GPL-3.0). La modificación está en `cryoevap/storage_tanks/tank.py` y en los módulos nuevos `cryoevap/solar.py` y `cryoevap/datos_solar.py`.

- **Código original:** Huerta, F. y Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. *SoftwareX, 30*, Artículo 102099. https://doi.org/10.1016/j.softx.2025.102099
- **Repositorio:** https://github.com/fdt-uc-chile/CryoEvap-Tair (versión 2.0.0, descargado el 22 de octubre de 2026).

## 2. Resolución de las ecuaciones

CryoEvap resuelve el modelo con el método de líneas, el cual divide el estanque en puntos (se discretiza el espacio), para que las ecuaciones queden como EDO que se integran en el tiempo con `solve_ivp` de SciPy (método RK45, tolerancias de $10^{-6}$). Lo que se calcula es el volumen del líquido $V_L$, la temperatura del vapor $T_V$ y la temperatura de la pared $T_w$.

**Líquido:** una EDO para cómo cambia su volumen al evaporarse,

$$\frac{dV_L}{dt} = -\frac{Q_{L,tot}}{\rho_L\,\Delta H_{LV}}$$

**Vapor:** una ecuación de energía en 1D, con los puntos distribuidos a lo largo de la altura del vapor, que se mueven al cambiar el nivel del líquido. Considera dos formas de transportar calor:
  - conducción, que se resuelve con diferencias centrales de 2º orden;
  - transporte por el movimiento del vapor (advección), que se resuelve con diferencias hacia atrás de 1er orden (upwind), es decir, usando el punto de donde viene el vapor.
  
  La interfaz queda a $T_{sat}$ y en el techo no hay flujo de calor (gradiente cero).

**Pared:** conducción radial con diferencias centrales de 2º orden, con los coeficientes de convección $h_L$ (interior) y $h_o$ (exterior) en los bordes.

**BOG:** se calcula al final como

$$BOG = B_L + \bar\rho_V\,\frac{dV_L}{dt} - (V - V_L)\,\frac{d\bar\rho_V}{dt}$$

## 3. Implementación de la modificación

La modificación consistió en reemplazar la temperatura exterior por la temperatura sol-aire y en cambiar la condición de borde del techo.

- **Temperatura sol-aire:** se agregaron las funciones `T_sol_p` (pared) y `T_sol_t` (techo), calculadas como $T_{sol} = T_{air} + \alpha_s I / h_o$, donde $T_{air}$ es la temperatura del aire que el código llama $T_{env}$. Reemplazan a $T_{env}$ en el borde exterior de la pared y en los calores que dependen de ella. Sin radiación solar devuelven exactamente $T_{env}$, y el fondo sigue usando $T_{env}$.
- **Techo:** pasa de gradiente cero (aislado) a una condición de Robin (techo conductor), que se discretiza como

$$(3 + 2Bi)\,T_N = 2Bi\,T_{sol,t} + 4T_{N-1} - T_{N-2}, \qquad Bi = \frac{U_{roof}\,\Delta z}{\bar k_V}$$

Esta condición se incorpora derivándola en el tiempo, e incluye la variación de $T_{sol,t}$ y de $Bi$. Además, se agregó `Q_roof` como nueva salida.

- **Datos de entrada:** la irradiancia se interpola linealmente en el tiempo desde una tabla de datos cada 10 min, que se repite cada 24 h, y se considera igual a cero durante la noche ($I = 0$). La temperatura del aire ($T_{env}$) se representa con una sinusoide.
- **Régimen periódico:** se repite el mismo día y se integra de forma continua durante 240 h (llenado 0,9) o 300 h (llenado 0,7). Los resultados son las medias del último día.
- **Se mantuvo** el integrador, las tolerancias y las mallas ($\Delta z = 0{,}05$ m y $\Delta r = 0{,}01$ m, como en el caso de Yu).

## 4. Cambios en el método numérico

El único cambio se realizó en la condición de borde del techo. En `main`, la condición de Robin presentaba una inconsistencia dimensional, ya que utilizaba $\Delta z$ adimensional y no consideraba la división por $k_V$. Por eso se corrigió utilizando $\Delta z$ en metros y con $Bi$ como se muestra arriba. Además, la condición inicial del techo ahora se aplica solo cuando el techo es de Robin.

Se verificó que esta modificación no altera los resultados del modelo original mediante un test que compara `rad-solar` con `main` sin radiación solar, y los resultados coinciden con `rtol = 1e-8` (regla de oro, ver README).

## 5. Estabilidad y precisión

**Malla:** se duplicaron los nodos del vapor (de 41 a 81) en una prueba de 72 h con llenado 0,9. El BOG medio del último día cambia +0,007 % en el caso B y −0,014 % en el C, y el efecto del sol pasa de 3,866 a 3,844 %. Estos resultados muestran que el BOG medio presenta muy poca variación al aumentar la cantidad de nodos del vapor.

**Condición del techo (limitación principal):** la condición de Robin se impone solo a través de su derivada, por lo que se estima que nada corrige la desviación y que esta crece con el tiempo.
- En el caso C, el residuo máximo alcanza 0,996 K para un llenado de 0,9 y 1,358 K para un llenado de 0,7. En cambio, en el caso B se mantiene por debajo de 0,01 K.
- En el caso C, el balance de calor del techo no converge al refinar la malla, lo que sugiere que la desviación de la condición de borde tiene mayor influencia que la discretización espacial.
- Esta condición no se verificó mediante otra formulación numérica, por lo que se considera una limitación del modelo y se indica en `resultados.md`.