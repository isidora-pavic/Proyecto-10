# Modelo Físico-Matemático

## Efecto de la radiación solar en la evaporación de amoníaco verde

## 1. Descripción del modelo físico

### 1.1 Sistema y fronteras

El sistema es un estanque cilíndrico vertical de amoníaco líquido criogénico, con aislación de perlita y presión constante (isobárico). Se aplica a un estanque de 25 000 m³, el caso Volta MAE en Mejillones, bajo alta radiación solar. El modelo lo divide en líquido, vapor, pared mojada (en contacto con el líquido), pared seca (en contacto con el vapor), techo, fondo e interfaz líquido–vapor.

Las entradas son la temperatura del aire $T_{air}(t)$ y la irradiancia sobre la pared $I_{wall}(t)$ y sobre el techo $I_{roof}(t)$. Las salidas son la tasa de evaporación $\dot B_L(t)$, el gas de evaporación (BOG) $\dot B(t)$ y los perfiles de temperatura en la pared $T_w(t,r)$ y en el vapor $T_V(t,z)$.

### 1.2 Fenómenos considerados

- **Evaporación:** el calor que recibe el líquido contribuye a evaporarlo. El líquido queda a $T_{sat}$.
- **Conducción:**
    - radial en la pared mojada;
    - axial en el vapor.
- **Calor del vapor al líquido:** el vapor entrega calor al líquido por conducción en la interfaz ($\dot Q_{VL}$).
- **Calor por el fondo:** el fondo está expuesto al aire, porque el estanque está sobre soportes, y entrega calor al líquido ($\dot Q_b$).
- **Calor de la pared seca:** el calor que entra por la pared seca se reparte en dos. Una fracción $\eta_w$ baja por la pared hasta la interfaz y evapora líquido ($\dot Q_{w,int}$). El resto, $(1-\eta_w)$, calienta el vapor.
- **Convección exterior:** intercambio de calor entre el aire y las superficies externas del estanque.
- **Radiación solar absorbida:** es lo que se agrega al modelo base, mediante el calor absorbido por la pared y por el techo. La superficie absorbe solo una fracción de la radiación que incide, dada por la absortividad solar $\alpha_s$.
- **Transporte de masa en el vapor:** el vapor generado sube con una velocidad efectiva $v_z$ y sale como BOG.

### 1.3 Cambios respecto del modelo base

- El modelo base es el de Yu et al. (2026), implementado en el software CryoEvap (Huerta y Vesovic, 2025).
- La incorporación de la radiación solar no modifica los balances de masa ni de energía de las fases. El sol agrega calor externo, que entra por las condiciones de borde exteriores. Para simplificar la modelación, ese calor se incluye reemplazando $T_{air}$ por una temperatura sol–aire: $T_{sol,w}$ en las paredes y $T_{sol,roof}$ en el techo.
- Además, el techo pasa de aislado a conductor ($U_{roof} = U_V$). Este cambio es independiente de la incorporación de la radiación solar. Su efecto se analiza por separado mediante los casos A, B y C.

### 1.4 Supuestos y justificación

**Supuestos del modelo base (Yu et al., 2026)**

1. **Presión constante y líquido a $T_{sat}$.** Las válvulas mantienen la presión en un rango estrecho, por lo que se fija $T_L = T_{sat}(P)$ y todo el calor que entra al líquido evapora. Las variaciones del BOG por las válvulas son despreciables (Yu et al., 2026).

2. **Pared mojada con conducción solo radial.** El espesor es mucho menor que la altura mojada y el aire no varía con el ángulo; con el sol esto se corrige promediando la irradiancia (supuesto 11). Se desprecian las capas metálicas, por su alta conductividad y poco espesor, y la difusividad de la pared se toma constante (Yu et al., 2026).

3. **Pared seca pseudo-estacionaria.** No acumula calor, así que se resume en un coeficiente global $U_V$. Un modelo 2D de la pared sería más exacto, pero más complejo y fuera del objetivo (Yu et al., 2026). Por esto, el calor llega al vapor sin retardo. Tampoco hay conducción vertical entre la pared seca y la mojada, porque la diferencia de temperatura entre ambas es despreciable (Yu et al., 2026).

4. **Mismo coeficiente global en las paredes y el fondo.** Se usa el mismo $U$ en la pared mojada, la seca y el fondo, como en Yu et al. (2026), que usan $U_b = U_L = U_V$. Para el estanque de este modelo, $U_b$ y $U_L$ salen casi iguales, y el fondo usa $U_L$.

5. **Fondo sin sol y sin acumulación de calor.** El fondo está en la parte de abajo del estanque y no recibe radiación solar directa; en Wu et al. (2026, Tabla 1) su fuga de calor es la misma con y sin sol. Se modela como en Yu et al. (2026): estanque sobre soportes, con el fondo expuesto al aire y su calor impulsado por $T_{air}$. Además, no acumula calor, por lo que el calor llega al líquido sin retardo (Yu et al., 2026).

6. **Vapor 1D con mezcla radial.** El vapor no varía con el ángulo alrededor del estanque (simetría azimutal) y se mezcla rápido en dirección radial, por lo que su temperatura solo cambia con la altura (Yu et al., 2026; Huerta y Vesovic, 2019a). No se resuelve momentum, el vapor sube con una velocidad efectiva $v_z$, que sale del balance de masa. La interfaz es plana y horizontal, y el calor pasa del vapor al líquido por conducción, porque la convección natural en el vapor es despreciable (Huerta y Vesovic, 2019a).

7. **Temperatura ambiente sinusoidal.** La temperatura del aire sigue una sinusoide de período 24 h, ajustada por mínimos cuadrados a datos horarios de INIA, como en Yu et al. (2026). Se desprecian las variaciones rápidas del aire, producidas por corrientes convectivas, por ser de alta frecuencia y menor magnitud que la oscilación diaria (Yu et al., 2026).

**Supuestos agregados con la radiación solar**

8. **Reparto directa/difusa de 2016.** INIA solo entrega la radiación global, por lo que se usa el reparto directa/difusa del 21-12-2016 del Explorador Solar y se supone válido para 2025. Esa radiación global se toma como la global horizontal ($GHI$), y el mismo factor de escala se aplica a todas las componentes.

9. **Mismo día repetido cada 24 h.** Se repite el 21-12, un día despejado y de radiación alta, que es el caso que busca el proyecto. Así el estanque llega a un régimen periódico, sin efecto de las condiciones iniciales. No se considera la nubosidad ni la variación entre días, por lo que el resultado vale para un día despejado de verano y no como promedio anual.

10. **Radiación difusa y reflejada isotrópicas.** La radiación difusa llega uniforme desde todo el cielo (Kanoğlu et al., 2019) y la reflejada por el suelo también. Así, cada superficie recibe una fracción de ellas según su factor de vista (Wu et al., 2026), que en la pared vertical es $1/2$.

11. **Irradiancia promedio en la pared.** El sol ilumina distinto cada punto de la circunferencia (del estanque), pero el modelo no resuelve el ángulo (Yu et al., 2026) y necesita un solo valor de irradiancia por instante. Por eso se usa el promedio sobre toda la circunferencia, que da aproximadamente el mismo calor total porque la condición de borde es lineal en la irradiancia y la difusividad de la pared es constante (supuesto 2).

12. **Techo plano y horizontal, sin sombras.** No se modela la forma real del techo, se aproxima como superficie horizontal, como en Wu et al. (2026) con su techo en forma de cúpula. Una superficie horizontal no ve el suelo, por lo que no recibe radiación reflejada. Tampoco se consideran sombras de otros equipos.

13. **Absortividad y reflectancia constantes.** Se usan valores fijos de $\alpha_s = 0{,}26$ (pintura blanca acrílica, Kanoğlu et al., 2019, Tabla 3-3) y $\rho_G = 0{,}2$ (Kanoğlu et al., 2019), independientes de la hora y del ángulo del sol. El 0,26 es el mayor valor de pintura blanca del libro (0,14 en la Tabla 3-2), por lo que el efecto del sol no se subestima. La pintura blanca es la que también usan Wu et al. (2026) en estanques. $\rho_G$ solo afecta a la pared.

14. **Sin intercambio de radiación infrarroja.** No se considera la radiación térmica que la superficie emite y la que recibe del cielo y del suelo, que Wu et al. (2026) sí incluyen. Al no considerarla, probablemente se sobreestima el calentamiento de la superficie.

15. **Superficie exterior sin acumulación de calor.** Todo el calor que llega a la superficie exterior, por sol y por aire, pasa hacia el interior. Se supone porque es una capa delgada y de alta conductividad, como las capas metálicas que Yu et al. (2026) desprecian. Así, el sol se expresa como una temperatura sol–aire, $T_{sol}$, con un solo $h_o$ en toda la superficie exterior (paredes y techo).

16. **Techo conductor con $U_{roof} = U_V$.** El techo usa una condición de Robin (Yu et al., 2026; Huerta y Vesovic, 2019b) y como la pared seca, no acumula calor. No se dispone de un coeficiente propio del techo, por lo que se usa el mismo de la pared seca. Un techo real puede tener otra forma, otra convección y otra estructura, lo que es una limitación.


### 1.5 Datos de entrada

- **Elección del día:** se usa el 21-12-2025 porque es el día del solsticio de verano, el de mayor radiación en el hemisferio sur, y porque la radiación fue pareja, sin nubes ni oscilaciones. El Explorador Solar entrega la radiación separada en directa y difusa solo hasta 2016, por lo que de ahí se toma el 21-12-2016 para el reparto. Ese día también fue el del solsticio, con radiación alta y sin nubes.
- **Temperatura, viento y radiación:** estación Mejillones (Dirección Meteorológica de Chile, código 230022), servida por INIA, del 21-12-2025 (`data/mejillones_inia_2025-12-21.csv`). El archivo entrega radiación global y se supone que es la global horizontal ($GHI$).
- **Temperatura del aire:** los parámetros de la sinusoide (sección 3.6) se ajustaron por mínimos cuadrados a los datos horarios de temperatura de INIA del 21-12-2025. No se usa la serie horaria directamente.
- **Reparto de directa/difusa:** Explorador Solar, Mejillones, 21-12-2016 (`data/explorador_solar_mejillones_2016-12-21.csv`).
- **Combinación de las fuentes:** INIA no especifica cómo se midieron los datos horarios, por lo que se suponen promedios con etiqueta de inicio de hora y se asignan a hh:30 (desfase de 0,5 h). La radiación del Explorador se escala con $c(t) = GHI_{INIA}(t)/GHI_{Exp}(t)$, con $c = 0$ si $GHI_{Exp} < 10$ W/m² por el ruido del sensor. La radiación se interpola linealmente a una grilla de 10 min.


### 1.6 Casos simulados

- **A:** techo aislado ($U_{roof}=0$), sin sol (caso base).
- **B:** techo conductor ($U_{roof}=U_V$), sin sol.
- **C:** techo conductor ($U_{roof}=U_V$), con sol.
- **Efecto del sol:** $C - B$. El efecto de abrir el techo, $B - A$, se reporta aparte.

## 2. Esquema físico y nomenclatura

### 2.1 Nomenclatura

Las variables que no llevan unidad al final son adimensionales.

**Tiempo y coordenadas**

- $t$: tiempo desde el inicio de la simulación (s)
- $t_0$: hora de reloj en que parte la simulación (h)
- $t_{reloj}$: hora de reloj (h)
- $r$, $z$: coordenadas radial y vertical (m)

**Geometría**

- $d_i$, $d_o$: diámetro interior y exterior (m)
- $r_i$, $r_o$: radio interior y exterior de la pared (m)
- $H$: altura del estanque (m)
- $\varepsilon_w$: espesor de la pared (m)
- $\ell_L(t)$, $\ell_V(t)$: altura de la pared mojada y de la pared seca (m)
- $A_T$: área de la sección transversal (m²)
- $A_L$, $A_V$: área de la pared mojada y de la seca (m²)
- $A_{L,o}$: área exterior de la pared mojada (m²)
- $V_T$, $V_L(t)$, $V_V(t)$: volumen total, de líquido y de vapor (m³)

**Temperaturas y presión**

- $T_{air}$: temperatura del aire (K)
- $T_{avg}$, $\Delta T$: temperatura media del aire en el día y diferencia entre su máximo y su mínimo (K)
- $\omega$: frecuencia diaria de la temperatura del aire, $2\pi/86\,400$ (rad/s)
- $T_{sol,w}$, $T_{sol,roof}$: temperatura sol–aire en la pared y en el techo (K)
- $T_L = T_{sat}$: temperatura del líquido, igual a la de saturación (K)
- $T_V(t,z)$: temperatura del vapor (K)
- $\bar T_V(t)$: temperatura promedio del vapor (K)
- $T_w(t,r)$: temperatura de la pared (K)
- $P$: presión de operación (Pa)

**Radiación**

- $I$: irradiancia total sobre la superficie (W/m²)
- $I_D$, $I_d$, $I_R$: irradiancia directa, difusa y reflejada por el suelo sobre la superficie (W/m²)
- $I_{DN}$: irradiancia directa normal a los rayos del sol (W/m²)
- $I_{DH}$, $I_{dH}$: irradiancia directa y difusa sobre un plano horizontal (W/m²)
- $I_{wall}$, $I_{roof}$: irradiancia sobre la pared (promedio en la circunferencia) y sobre el techo (W/m²)
- $GHI$: irradiancia global horizontal (W/m²)
- $c(t)$: factor de escala entre la $GHI$ de INIA y la del Explorador Solar
- $\alpha_s$: absortividad solar de la superficie
- $\rho_G$: reflectancia del suelo
- $F_{SS}$: factor de vista de la superficie al cielo
- $\beta_1$, $\alpha_1$: altura y azimut del sol (°)
- $\beta_2$, $\alpha_2$: inclinación y azimut de la superficie (°)
- $\theta$: ángulo de incidencia del sol sobre la superficie (°)
- $L$: latitud, negativa en el hemisferio sur (°)
- $L_{loc}$, $L_{ME}$: longitud oeste del lugar y del meridiano estándar del huso (°)
- $\delta$: declinación solar (°)
- $\gamma_H$: ángulo horario del sol (llamado $H$ en clases), positivo después del mediodía solar (°)
- $n$: número del día del año
- $t_{sol}$: hora solar (h)
- $EoT$: ecuación del tiempo (min)
- $\psi$: ángulo auxiliar de la ecuación del tiempo (°)

**Coeficientes**

- $h_o$: coeficiente de convección exterior (W/(m²·K))
- $U_L$, $U_V$, $U_{roof}$: coeficientes globales de la pared mojada (también usado en el fondo), la seca y el techo (W/(m²·K))
- $\eta_w$: fracción del calor de la pared seca que llega a la interfaz

**Propiedades**

- $\rho_L$: densidad del líquido (kg/m³)
- $\rho_V$, $k_V$, $c_{p,V}$, $\alpha_V$: densidad (kg/m³), conductividad (W/(m·K)), calor específico (J/(kg·K)) y difusividad (m²/s) del vapor
- $\rho_w$, $k_w$, $c_{p,w}$, $\alpha_w$: las mismas propiedades para la pared
- $\Delta H_{LV}$: calor latente de vaporización (J/kg)

**Flujos de calor**

- $\dot Q_{L,o}$: del exterior (aire y sol) a la pared mojada (W)
- $\dot Q_{L,i}$: de la pared mojada al líquido (W)
- $\dot Q_b$: por el fondo al líquido (W)
- $\dot Q_{V,o}$: del exterior (aire y sol) a la pared seca (W)
- $\dot Q_{w,int}$: por la pared seca hacia la interfaz, igual a $\eta_w \dot Q_{V,o}$ (W)
- $\dot Q_{V,i}$: de la pared seca al vapor, igual a $(1-\eta_w)\dot Q_{V,o}$ (W)
- $\dot S_{w,V}$: calor de la pared seca al vapor, por unidad de volumen (W/m³)
- $\dot Q_{VL}$: del vapor al líquido (W)
- $q_{roof}$: flujo de calor del techo al vapor (W/m²)
- $\dot Q_{roof}$: calor del techo al vapor, igual a $A_T\,q_{roof}$ (W)
- $\dot Q_{L,tot}$: calor total al líquido (W)

**Masa**

- $\dot B_L$: tasa de evaporación (kg/s)
- $\dot B$: BOG (kg/s)
- $v_z$: velocidad efectiva del vapor (m/s)

### 2.2 Esquema

![Esquema físico del estanque](figs/esquema_fisico.jpg)


## 3. Descripción del modelo matemático

Las ecuaciones describen el modelo de Yu et al. (2026) con la incorporación de la radiación solar. Las diferencias entre ellas y lo que resuelve el código están en la sección 3.8.

### 3.1 Balances de masa y evaporación

El BOG sale del balance de masa de todo el estanque:

$$
  \dot B = \dot B_L - \rho_V\,\frac{dV_V}{dt} - V_V\,\frac{d\rho_V}{dt} \tag{1}
$$

$$
\dot{B} = \dot{B}_L - \rho_V \frac{dV_V}{dt} - V_V \frac{d\rho_V}{dt} \qquad (1)
$$

```math
\dot{B} = \dot{B}_L - \rho_V \frac{dV_V}{dt} - V_V \frac{d\rho_V}{dt} \qquad (1)
```

donde $\rho_V$ se evalúa a la temperatura promedio del vapor, $\bar T_V = \frac{1}{\ell_V}\int_0^{\ell_V} T_V\,dz$. Como el volumen total del estanque es constante, $V_L + V_V = V_T$ y por lo tanto $dV_V/dt = -dV_L/dt$.

La tasa de evaporación sale del balance del líquido, donde todo el calor que entra se usa en evaporar (supuesto 1):

$$
  \dot B_L = \frac{\dot Q_{L,tot}}{\Delta H_{LV}} = -\rho_L\,\frac{dV_L}{dt} \tag{2}
$$

$$
  \dot Q_{L,tot} = \dot Q_{L,i} + \dot Q_b + \dot Q_{VL} + \dot Q_{w,int} \tag{3}
$$

El calor del vapor al líquido se calcula con la ley de Fourier en la interfaz:

$$
\dot Q_{VL} = \frac{\pi d_i^2}{4}\,k_V\,\frac{\partial T_V}{\partial z}\bigg|_{z=0} \tag{4}
$$

### 3.2 Temperatura del aire y radiación solar

**Temperatura del aire**

- La temperatura del aire sigue una sinusoide de período 24 h (supuesto 7):

$$
T_{air}(t) = T_{avg} + \frac{\Delta T}{2}\,\sin(\omega t), \qquad \omega = \frac{2\pi}{86\,400\ \text{s}} \tag{5}
$$

- $T_{avg}$ es la temperatura media del día y $\Delta T$ es la diferencia entre la máxima y la mínima. Sus valores están en la sección 3.7.
- El tiempo $t$ parte en la hora de reloj $t_0$, cuando la sinusoide cruza $T_{avg}$ subiendo.

**Radiación solar**

El modelo necesita la irradiancia que llega al techo, $I_{roof}$, y a la pared, $I_{wall}$. Se usa el modelo de Wu et al. (2026): la irradiancia sobre una superficie es la suma de la directa, la difusa y la reflejada por el suelo.

$$I = I_D + I_d + I_R \tag{6}$$

**Ángulos solares**

- La posición del sol se describe con su altitud $\beta_1$ (ángulo entre los rayos y la horizontal) y su azimut $\alpha_1$. La superficie se describe con su inclinación $\beta_2$ (respecto de la horizontal) y su azimut $\alpha_2$. El ángulo de incidencia $\theta$ es el que forman los rayos con la normal de la superficie (Kanoğlu et al., 2019).
- La altitud del sol depende de la latitud $L$, la declinación $\delta$ y el ángulo horario $\gamma_H$ (llamado $H$ en clases) (Kanoğlu et al., 2019; Wu et al., 2026, Ecs. 8 y 10):

$$\sin\beta_1 = \cos L\,\cos\delta\,\cos\gamma_H + \sin L\,\sin\delta \tag{7}$$

$$\delta = 23{,}45°\,\sin\!\left[\frac{360°}{365}\,(284 + n)\right] \tag{8}$$


$$\gamma_H = 15°\,(t_{sol} - 12) \tag{9}$$

  donde $n$ es el día del año y $t_{sol}$ es la hora solar, en horas.
- La hora solar se obtiene de la hora de reloj, $t_{reloj} = t_0 + t/3600$, corrigiendo por la diferencia entre la longitud local $L_{loc}$ y la del meridiano estándar del huso, $L_{ME}$, y por la ecuación del tiempo (Kanoğlu et al., 2019):

$$t_{sol} = t_{reloj} + \frac{4\,(L_{ME} - L_{loc}) + EoT}{60} \tag{10}$$

$$EoT = 9{,}87\sin 2\psi - 7{,}53\cos\psi - 1{,}5\sin\psi, \qquad \psi = \frac{360}{364}\,(n - 81) \tag{11}$$

  con $EoT$ en minutos y las longitudes en grados oeste.
- El ángulo de incidencia, para cualquier superficie (Kanoğlu et al., 2019), es:

$$\cos\theta = \sin\beta_1\cos\beta_2 + \cos\beta_1\sin\beta_2\cos(\alpha_1 - \alpha_2) \tag{12}$$

**Irradiancia directa normal**

- De los datos de la sección 1.5 se tienen las irradiancias horizontales directa $I_{DH}$ y difusa $I_{dH}$. La directa normal, que es la que llega perpendicular a los rayos, es (Wu et al., 2026, Ec. 6). Solo se calcula con el sol sobre el horizonte ($\beta_1 > 0$). De noche las irradiancias valen 0:

$$I_{DN} = \frac{I_{DH}}{\sin\beta_1} \tag{13}$$

**Techo ($\beta_2 = 0°$, superficie horizontal)**

- Con $\beta_2 = 0°$, la Ec. (12) da $\cos\theta = \sin\beta_1$, por lo que la directa es $I_{DN}\sin\beta_1 = I_{DH}$.
- El techo ve todo el cielo, así que recibe toda la difusa: el factor de vista del cielo, $F_{SS} = (1+\cos\beta_2)/2$, vale $1$ (Kanoğlu et al., 2019).
- No ve el suelo, así que no recibe reflejada (Wu et al., 2026, Ec. 4).

$$I_{roof} = I_{DH} + I_{dH} \tag{14}$$

**Pared ($\beta_2 = 90°$, superficie vertical)**

- Con $\beta_2 = 90°$, la Ec. (12) da $\cos\theta = \cos\beta_1\cos(\alpha_1 - \alpha_2)$. La directa depende de $\alpha_2$, porque cada punto de la circunferencia mira hacia una dirección distinta.
- Los puntos que miran hacia el sol reciben directa ($\cos\theta > 0$). Los del lado contrario quedan en sombra ($\cos\theta < 0$) y no reciben nada. Para que la directa no salga negativa se toma el máximo con 0:

$$I_D = I_{DN}\,\max\!\big[\cos\beta_1\cos(\alpha_1 - \alpha_2),\; 0\big]$$

- La pared ve la mitad del cielo, por lo que $F_{SS} = 1/2$ y la difusa es $I_{dH}/2$ (Kanoğlu et al., 2019).
- La otra mitad de lo que ve es el suelo, así que la reflejada es $\rho_G(I_{DH}+I_{dH})/2$ (Wu et al., 2026, Ec. 4).

**Promedio en la pared**

- En un instante, el sol ilumina solo un lado del estanque. Ese lado recibe mucha radiación, y el otro lado en sombra recibe solo la difusa y la reflejada.
- El modelo tiene una sola temperatura de pared para cada radio y altura, sin depender del ángulo (Yu et al., 2026). No puede tener un lado caliente y otro frío, así que necesita un solo valor de irradiancia por instante (supuesto 11).
- Por eso el sol se reparte por igual en toda la circunferencia, es decir, se promedia la irradiancia. La difusa y la reflejada son iguales en todos los puntos, así que solo la directa cambia. Con $x = \alpha_1 - \alpha_2$, su promedio es:

$$\frac{1}{2\pi}\int_{-\pi/2}^{\pi/2} I_{DN}\cos\beta_1\cos x\,dx = \frac{I_{DN}\cos\beta_1}{\pi}$$

  La integral solo recorre la mitad iluminada, porque en el resto la directa vale 0. Se divide por $2\pi$ para promediar sobre toda la circunferencia.

$$I_{wall} = \frac{I_{DN}\cos\beta_1}{\pi} + \frac{I_{dH}}{2} + \frac{\rho_G}{2}\,(I_{DH} + I_{dH}) \tag{15}$$

- El calor total que entra a la pared es aproximadamente el mismo. La condición de borde exterior (sección 3.3) es lineal en la irradiancia, así que el calor total es la suma del que entra en cada punto, y esa suma no cambia si se reparte parejo. Lo que no se representa es que, en la realidad, el lado iluminado de la pared queda más caliente que el lado en sombra.

**Temperatura sol-aire**

- El sol no cambia la temperatura del aire: $T_{air}$ sigue dada por la Ec. (5). Lo que hace es agregar calor externo, el que la superficie absorbe del sol: $\alpha_s I$ por unidad de área (supuesto 13).
- Ese calor entra por la pared y el techo, y no se suma directo al calor que llega al líquido. Se lo calienta la superficie exterior y de ahí se conduce hacia adentro, como el calor que llega del aire.
- Para simplificar las condiciones de borde, el calor absorbido se escribe como una temperatura equivalente, $T_{sol}$ (supuesto 15). Es solo una forma de escribirlo, el aire no se calienta ni la superficie llega a esa temperatura.

$$T_{sol,w} = T_{air} + \frac{\alpha_s\,I_{wall}}{h_o}, \qquad T_{sol,roof} = T_{air} + \frac{\alpha_s\,I_{roof}}{h_o} \tag{16}$$

- Sin sol ($I = 0$), $T_{sol} = T_{air}$.

### 3.3 Pared mojada

- La pared mojada es la parte de la pared que está en contacto con el líquido, entre $r_i$ y $r_o$. Solo conduce calor en dirección radial (supuesto 2), por lo que el balance de energía es una conducción transitoria 1D:

$$\frac{\partial T_w}{\partial t} = \alpha_w\,\frac{1}{r}\,\frac{\partial}{\partial r}\!\left(r\,\frac{\partial T_w}{\partial r}\right) \tag{17}$$

  donde $\alpha_w = k_w/(\rho_w c_{p,w})$ es la difusividad de la pared. Se toma constante, evaluada a la temperatura promedio de la pared (Yu et al., 2026).

- Condiciones inicial y de borde (Yu et al., 2026):

$$T_w(0,r) = T_{air}(0) \tag{18a}$$

$$T_w(t,r_i) = T_L \tag{18b}$$

  - (18a): al comienzo la pared está en equilibrio con el aire.
  - (18b): la cara interior de la pared está a la temperatura del líquido.

- En la cara exterior, el calor que se conduce hacia adentro es el que llega por convección del aire más el que absorbe la superficie del sol. No se acumula calor en la superficie (supuesto 15):

$$k_w\,\frac{\partial T_w}{\partial r}\bigg|_{r=r_o} = h_o\,\big[T_{air}(t) - T_w(t,r_o)\big] + \alpha_s\,I_{wall}(t)$$

  Sacando $h_o$ como factor común y usando la Ec. (16), queda con la misma forma que en Yu et al. (2026), pero con $T_{sol,w}$ en lugar de $T_{air}$:

$$k_w\,\frac{\partial T_w}{\partial r}\bigg|_{r=r_o} = h_o\,\big[T_{sol,w}(t) - T_w(t,r_o)\big] \tag{18c}$$

- El calor que pasa de la pared mojada al líquido se calcula con la ley de Fourier en la cara interior (Yu et al., 2026):

$$\dot Q_{L,i} = k_w\,\frac{\partial T_w}{\partial r}\bigg|_{r=r_i} A_L, \qquad A_L = \frac{4V_L}{d_i} \tag{19}$$

  - $A_L$ es el área de la pared mojada. Sale de $A_L = \pi d_i \ell_L$ con $V_L = \pi d_i^2\ell_L/4$.
  - La altura mojada es $\ell_L = V_L/A_T$.

- El calor que entra a la pared mojada desde el exterior (aire y sol) es el que pasa por su cara exterior, con el área exterior de la pared mojada, $A_{L,o} = \pi d_o\,\ell_L$:

$$\dot Q_{L,o} = k_w\,\frac{\partial T_w}{\partial r}\bigg|_{r=r_o} A_{L,o} \tag{19b}$$

  Es distinto de $\dot Q_{L,i}$, porque la pared acumula calor. Solo $\dot Q_{L,i}$ llega al líquido (Ec. 3).

### 3.4 Pared seca

- La pared seca no acumula calor (supuesto 3), por lo que el calor que entra desde el exterior se calcula con el coeficiente global $U_V$ (Yu et al., 2026). Sin sol sería $U_V A_V (T_{air} - \bar T_V)$. Con sol, a eso se suma la parte del calor absorbido que entra a la pared. No entra todo, porque una parte vuelve al aire por convección, y la fracción que entra es $U_V/h_o$:

$$\dot Q_{V,o} = U_V\,A_V\,\big(T_{air} - \bar T_V\big) + \frac{U_V}{h_o}\,\alpha_s\,I_{wall}\,A_V$$

  Sacando $U_V A_V$ como factor común y usando la Ec. (16), queda con $T_{sol,w}$ en lugar de $T_{air}$:

$$\dot Q_{V,o} = U_V\,A_V\,\big(T_{sol,w} - \bar T_V\big), \qquad A_V = \pi d_o\,\ell_V \tag{20}$$

  - $A_V$ es el área exterior de la pared seca y $\ell_V = V_V/A_T$ es la altura del vapor.
  - Se usa la temperatura promedio del vapor, $\bar T_V$, porque la diferencia $T_{sol,w} - T_V(z)$ cambia con la altura y $\dot Q_{V,o}$ es el calor total de toda la pared seca.

- El calor que entra a la pared seca se reparte en dos con la fracción $\eta_w$ (Yu et al., 2026):

$$\dot Q_{w,int} = \eta_w\,\dot Q_{V,o} \tag{21}$$

$$\dot Q_{V,i} = (1 - \eta_w)\,\dot Q_{V,o} \tag{22}$$

  - $\dot Q_{w,int}$ baja por la pared hasta la interfaz y evapora líquido. Entra en la Ec. (3).
  - $\dot Q_{V,i}$ calienta el vapor. Se usa en la ecuación del vapor (sección 3.6).

- Para la ecuación del vapor, $\dot Q_{V,i}$ se necesita por unidad de volumen y a cada altura. En un tramo de altura $dz$ entra $(1-\eta_w)\,U_V\,\pi d_o\,(T_{sol,w} - T_V)\,dz$, y el vapor de ese tramo tiene un volumen $\frac{\pi d_i^2}{4}\,dz$. Dividiendo (Yu et al., 2026):

$$\dot S_{w,V} = \frac{4\,(1-\eta_w)\,U_V\,d_o}{d_i^2}\,\big(T_{sol,w} - T_V\big) \tag{23}$$

### 3.5 Fondo

- El fondo está expuesto al aire, no recibe sol y no acumula calor (supuesto 5). Se usa el coeficiente global de la pared mojada, $U_L$ (supuesto 4), con $T_{air}$ (Yu et al., 2026):

$$\dot Q_b = U_L\,A_T\,\big(T_{air} - T_L\big) \tag{24}$$

donde $A_T = \pi d_i^2/4$ es el área de la sección transversal del estanque.

### 3.6 Vapor y techo

**Vapor**

- El vapor se modela solo en la dirección vertical (supuesto 6). Su temperatura cambia por tres cosas: la conducción de calor en el vapor, el calor que sube con él y el calor que le entrega la pared seca (Yu et al., 2026):

$$\frac{\partial T_V}{\partial t} = \alpha_V\,\frac{\partial^2 T_V}{\partial z^2} - v_z\,\frac{\partial T_V}{\partial z} + \frac{\alpha_V}{k_V}\,\dot S_{w,V} \tag{25}$$

  donde $\alpha_V = k_V/(\rho_V c_{p,V})$ se evalúa a la temperatura promedio del vapor, $\bar T_V$. El calor de la pared seca, $\dot S_{w,V}$, es el de la Ec. (23).

- La velocidad con que sube el vapor sale del balance de masa, sin resolver momentum (supuesto 6):

$$v_z = \frac{4\,\dot B_L}{\pi d_i^2\,\rho_V} \tag{26}$$

- Condiciones inicial y de borde (Yu et al., 2026):

$$T_V(0,z) = T_L = T_{sat}(P) \tag{27a}$$

$$T_V(t,0) = T_L = T_{sat}(P) \tag{27b}$$

$$\frac{\partial T_V}{\partial z}\bigg|_{z=\ell_V} = \frac{q_{roof}}{k_V} \tag{27c}$$

  - (27a): al comienzo el vapor está a la temperatura del líquido.
  - (27b): en la interfaz el vapor está a la temperatura del líquido.
  - (27c): en el techo, el calor que entra al vapor es $q_{roof}$.

**Techo**

- El techo no acumula calor y usa el coeficiente $U_{roof}$ (supuesto 16). Sin sol, el flujo de calor es $U_{roof}\,(T_{air} - T_V)$. Con sol, se suma la parte del calor absorbido que entra al techo, que es la fracción $U_{roof}/h_o$:

$$q_{roof} = U_{roof}\,\big[T_{air} - T_V(t,\ell_V)\big] + \frac{U_{roof}}{h_o}\,\alpha_s\,I_{roof}$$

  Sacando $U_{roof}$ como factor común y usando la Ec. (16), queda con $T_{sol,roof}$ en lugar de $T_{air}$:

$$q_{roof} = U_{roof}\,\big[T_{sol,roof} - T_V(t,\ell_V)\big], \qquad \dot Q_{roof} = A_T\,q_{roof} \tag{28}$$

- Los casos de la sección 1.6 cambian solo esta condición:
  - **A:** techo aislado, $q_{roof} = 0$.
  - **B:** $U_{roof} = U_V$, con $T_{air}$ en lugar de $T_{sol,roof}$.
  - **C:** $U_{roof} = U_V$, con $T_{sol,roof}$.

### 3.7 Valores de los parámetros

**Aire y sol**

- $T_{avg}$ = 294,53 K, $\Delta T$ = 10,36 K y $t_0$ = 8,908 h de reloj (08:54), del ajuste de la Ec. (5)
- $\alpha_s$ = 0,26 (Kanoğlu et al., 2019, Tabla 3-3)
- $\rho_G$ = 0,2, suelo de concreto o roca (Kanoğlu et al., 2019)
- $h_o$ = 10,85 W/(m²·K), calculado con el notebook de coeficientes (correlaciones VDI) con el viento medio de INIA (5,015 m/s)
- Día 21-12 ($n$ = 355), con $L$ = −23,1002° y $L_{loc}$ = 70,4483° O, las coordenadas del sitio del Explorador Solar en Mejillones, y $L_{ME}$ = 60° (UTC−4)

**Estanque**

- $V_T$ = 25 000 m³, con grado de llenado inicial de 0,9 y 0,7
- $H/d_i$ = 0,5, como en Yu et al. (2026). Es un supuesto, porque no se dispone de la geometría real de Volta MAE
- $d_i$ = 39,93 m, de $d_i = (4V_T/\pi a)^{1/3}$ con $a = H/d_i$, y $d_o = d_i + 2\varepsilon_w$ = 40,84 m
- $\varepsilon_w$ = 0,4572 m

**Transferencia de calor y pared**

- $U_L = U_V$ = 0,0881 W/(m²·K), calculado con el mismo notebook
- $U_{roof} = U_V$ en los casos B y C, y $U_{roof} = 0$ en el caso A
- $\eta_w$ = 0,70
- $k_w$ = 0,0411 W/(m·K), $\rho_w$ = 60 kg/m³ y $c_{p,w}$ = 900 J/(kg·K)
- $P$ = 101 325 Pa

$\varepsilon_w$, $\eta_w$ y las propiedades de la pared son los valores del caso de Yu et al. (2026) en CryoEvap. Las propiedades del amoníaco se calculan con CoolProp 8.0.0 a la presión $P$. Los coeficientes $h_o$ y $U_L = U_V$ salen de `calc_U_h_coeffs_mejillones.ipynb`, y los parámetros numéricos están en `caso_base_mejillones.py`.

### 3.8 Diferencias entre las ecuaciones del modelo y el código

- **Techo:** $q_{roof}$ (Ec. 28) depende de la temperatura del vapor en el techo, que es parte de lo que se calcula. El código resuelve esto de forma aproximada, por lo que la condición (27c) no se cumple exacta. El error equivale a hasta 1,4 K en el caso C. Es la condición más sensible a la discretización y afecta a los casos con techo conductor, B y C.
- **Área de la pared mojada:** en la Ec. (19), el calor que pasa de la pared al líquido se multiplica por el área interior ($d_i$). El código la multiplica por el área exterior ($d_o$), que es 2,3 % mayor, y por eso evapora 2,3 % más. Afecta igual a los casos A, B y C.
- **Cara interior de la pared:** en vez de $T_w(r_i) = T_L$ (Ec. 18b), el código usa una condición convectiva con $h_L$ = 147,3 W/(m²·K). El efecto es de 0,06 %.
- **Vapor:** $v_z$ se calcula sin $\dot Q_{VL}$ y con la densidad del vapor saturado. En la Ec. (25), el transporte usa $v_z$ menos la velocidad con que baja la interfaz, y $\alpha_V$ y $k_V$ se promedian en la altura en vez de evaluarse a $\bar T_V$.
- **Inicio en B y C:** el nodo del techo parte de la condición de borde del techo y no de $T_{sat}$ (Ec. 27a).
- **Signo de $\dot Q_{L,o}$:** el código lo guarda negativo, es solo una convención de signo.

----------------------------------------------------------------
## Referencias

- Huerta, F. y Vesovic, V. (2019a). A realistic vapour phase heat transfer model for the weathering of LNG stored in large tanks. *Energy, 174*, 280–291. https://doi.org/10.1016/j.energy.2019.02.174
- Huerta, F. y Vesovic, V. (2019b). Analytical solutions for the isobaric evaporation of pure cryogens in storage tanks. *International Journal of Heat and Mass Transfer, 143*, Artículo 118536. https://doi.org/10.1016/j.ijheatmasstransfer.2019.118536
- Huerta, F. y Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. *SoftwareX, 30*, Artículo 102099. https://doi.org/10.1016/j.softx.2025.102099
- INIA. Red agrometeorológica, estación Mejillones (Dirección Meteorológica de Chile, código 230022). Datos del 21-12-2025. https://www.agrometeorologia.cl/RD#
- Kanoğlu, M., Çengel, Y. A. y Cimbala, J. M. (2019). *Fundamentals and Applications of Renewable Energy*. McGraw Hill. Cap. 3.
- Ministerio de Energía y Departamento de Geofísica, Universidad de Chile. *Explorador de Energía Solar* (modelo de transferencia radiativa v2.0). Datos del 21-12-2016. https://solar.minenergia.cl/exploracion 
- Wu, X., Tang, H., Chen, Q., Guo, C., Fan, F., Kong, D., Ding, R. y Zhao, D. (2026). Performance evaluation of radiative cooling for reducing the evaporation rate of LNG tank. *International Communications in Heat and Mass Transfer, 170*, Artículo 110030. https://doi.org/10.1016/j.icheatmasstransfer.2025.110030
- Yu, M. H., Tapia, I., Huerta, F. y Vesovic, V. (2026). The effect of varying ambient temperature on the boil-off gas rates during the isobaric storage of liquid ammonia. *Journal of Energy Storage, 170*, Artículo 122706. https://doi.org/10.1016/j.est.2026.122706
