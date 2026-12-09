
# Resultados y conclusiones

## 1. Resultados

Se comparan los tres casos para un estanque de 25 000 m³ en Mejillones, utilizando los resultados del último día de simulación. Se considera el 21 de diciembre de 2025, un día de verano despejado y con alta radiación solar. Además, se evalúan dos niveles de llenado inicial, 0,9 y 0,7, para analizar el efecto de la radiación solar bajo distintas condiciones de almacenamiento.

Estos niveles de llenado se eligieron en vez de los valores de 0,95 y 0,5 utilizados en el caso original, ya que se consideró que no era necesario cubrir un rango tan amplio para los objetivos del proyecto. Esta decisión fue consultada y validada con el supervisor.

Las simulaciones se realizaron repitiendo las condiciones de ese mismo día durante varios días, hasta que los resultados presentaran variaciones pequeñas entre un día y otro. Para un llenado de 0,9 se consideraron 240 h (10 días), mientras que para uno de 0,7 se extendió la simulación a 300 h (12,5 días), debido a que su estabilización era más lenta. En ambos casos, se utilizaron los resultados del último día simulado para realizar las comparaciones. Para el llenado de 0,7 aún se mantiene una pequeña variación entre días, que se comenta en la sección de limitaciones.

- **Caso A:** techo aislado, sin radiación solar (caso base).
- **Caso B:** techo conductor, sin radiación solar.
- **Caso C:** techo conductor, con radiación solar.

### BOG medio diario


| | LF 0,9 | LF 0,7 |
|---|---:|---:|
| A, caso base [kg/h] | 47,46 | 43,96 |
| B [kg/h] | 47,36 | 43,43 |
| C [kg/h] | 49,19 | 44,95 |
| **Efecto del sol (C frente a B)** | **+3,87 %** | **+3,50 %** |
| Efecto del cambio en el techo (B frente a A) | −0,21 % | −1,19 % |
| Efecto total (C frente a A) | +3,65 % | +2,27 % |
| Diferencia al omitir el sol (B frente a C) | −3,72 % | −3,38 % |

El BOG medio diario aumenta al incorporar la radiación solar (caso C respecto al B), con un incremento de 3,87 % para un llenado de 0,9 y de 3,50 % para uno de 0,7.

### BOG máximo

| | LF 0,9 | LF 0,7 |
|---|---:|---:|
| B, máximo [kg/h] | 49,3 | 46,2 |
| C, máximo [kg/h] | 53,5 | 50,1 |
| Aumento (C frente a B) | +8,53 % | +8,44 % |


El BOG máximo, que corresponde al momento en que se genera la mayor cantidad de vapor, también aumenta al incorporar la radiación solar. Este aumento es cercano al 8,5 % para ambos niveles de llenado. Además, cambia el horario en que se alcanza este máximo: sin radiación solar ocurre cerca de las 15:00, mientras que al incorporar el sol se adelanta a media mañana o al mediodía, según el nivel de llenado(UTC−4, como se observa en la figura de abajo).

![BOG con y sin sol](figs/fig_resultado_principal.png)

*BOG horario del último día para los casos B (sin sol) y C (con sol). Horas en UTC−4.*


**De dónde sale cada valor**
- BOG medio diario y diferencias relativas: `Results/Mejillones/resumen/tabla_resultados.csv`.
- BOG máximo y su hora: columnas `BOG_max_ult_dia_kgh` y `hora_max` de `Results/Mejillones/corridas_sol/resumen_corridas_sol_LF90-240h_LF70-300h.csv`. El aumento se calcula como el máximo de C frente al de B.
- Irradiancia y temperaturas máximas (sección 2): se calculan con `funciones_sol()` de `scripts/corridas_sol_mejillones.py`, la misma función que genera `figs/fig_insumos_solares.png`.

## 2. Interpretación de los resultados

Los resultados muestran que incorporar la radiación solar aumenta la generación de BOG para ambos niveles de llenado. Respecto al caso sin radiación solar, el BOG medio diario aumenta entre un 3,50 y un 3,87 %, mientras que el máximo aumenta cerca de un 8,5 %. Al comparar con el caso base, el aumento del promedio diario es de un 3,65 % para un llenado de 0,9 y de un 2,27 % para uno de 0,7. Esto se debe al calor adicional que recibe el estanque por efecto del sol. Como el interior está a unos −33 °C, mientras más se calienta la superficie exterior, más calor entra a través de la aislación y más líquido se evapora. En el techo, la temperatura sol-aire llega a cerca de 52 °C, debido a que recibe una radiación máxima de 1085 W/m².

Además, la radiación solar no solo aumenta el BOG, sino que también modifica el horario en que se alcanza su valor máximo. Sin radiación solar, este ocurre cerca de las 15:00, mientras que al incorporar el sol se adelanta a cerca de las 12:00 para un llenado de 0,9 y cerca de las 11:00 para uno de 0,7. Una posible explicación es que, según la figura de insumos solares, en esas horas el techo ya recibe radiación elevada (sobre 800 W/m² desde media mañana), aunque la temperatura del aire todavía no alcanza su máximo. Esta relación no se analizó en detalle.

Por otro lado, al cambiar el techo de aislado a conductor, sin considerar la radiación solar (casos A y B), el BOG medio diario disminuye levemente: un 0,21 % para un llenado de 0,9 y un 1,19 % para uno de 0,7. Esto indica que, sin sol, la condición del techo tiene poco impacto en el resultado, lo que es coherente con que Yu et al. (2026) lo consideren aislado.

Al incorporar la radiación solar, el techo es la superficie donde llega más sol (máximo de 1085 W/m², frente a 338 W/m² en la pared). El aumento observado entre los casos B y C se debe al calor adicional que aporta el sol, ya que ambos casos consideran un techo conductor y solo se diferencian en la radiación solar.

Omitir la radiación solar lleva a subestimar el BOG máximo en cerca de un 7,8 % y a predecir mal el horario en que ocurre. Esto es importante porque el sistema que maneja el BOG debe ser capaz de responder al valor máximo y no solo al promedio diario.

Los resultados corresponden a un solo día de verano despejado, lo que permite observar el efecto del sol bajo condiciones de alta exposición, aunque no representan un promedio anual. El caso evaluado entrega un punto de comparación para estimar cuánto aumenta la evaporación al incorporar la radiación solar. Sin embargo, sería importante ampliar las simulaciones a otros días y condiciones meteorológicas, de manera de comparar los resultados y tener una visión más completa de cómo varía este efecto durante el año.

## 3. Conclusiones

Este proyecto buscaba responder cuánto aumenta el BOG de un estanque de amoníaco en Mejillones al incluir la radiación solar. Los resultados para un día de verano despejado (21-12-2025) muestran que el BOG medio diario aumenta un 3,87 % con un llenado de 0,9 y un 3,50 % con uno de 0,7, respecto al caso sin radiación solar (C frente a B). El aumento es mayor al comparar el BOG máximo, que alcanza cerca de un 8,5 % en ambos llenados. Además, el máximo se alcanza más temprano, pasa de cerca de las 15:00 a las 12:00 y 11:00, respectivamente.

Estos resultados muestran la importancia de considerar la radiación solar, ya que el cambio del techo de aislado a conductor, sin incorporar el sol (A frente a B), modifica muy poco el BOG medio (−0,21 % y −1,19 %). Esto permite atribuir principalmente a la radiación solar las diferencias observadas entre los casos B y C. Al no considerar este efecto, el BOG medio diario se subestima en un 3,72 % y un 3,38 %, mientras que en el BOG máximo la diferencia es cercana a 7,8 %. Esto último es especialmente importante, ya que el sistema de BOG de los estanques de Volta debe ser capaz de manejar la mayor cantidad de vapor que se genera.

Estos resultados tienen algunas limitaciones. Corresponden a un solo día de verano despejado y a dos niveles de llenado, por lo que no representan un promedio anual. Además, dependen de supuestos del modelo: el reparto entre radiación directa y difusa se tomó del año 2016, la absortividad solar es constante ($\alpha_s = 0{,}26$), la geometría del estanque supone $H/d_i = 0{,}5$, el techo tiene el mismo coeficiente global de transferencia de calor que la pared seca, se supone que cerca del 70 % del calor de la pared seca llega a la interfaz y no se incluye la radiación infrarroja. También se usa el mismo coeficiente de convección externo ($h_o = 10{,}85$ W/(m²·K)) para la pared y para el techo, aunque en realidad serían distintos, porque la pared es vertical y el techo es horizontal. Además, la condición de borde del techo no se cumple de forma exacta en el caso C, con diferencias de hasta 1,4 K. Para el llenado de 0,7, el régimen periódico no se alcanza del todo (hay una variación de entre 0,03 y 0,06 % por día), y no se cuenta con un balance de energía explícito para verificar los resultados.

Para mejorar esto, se podría simular un año completo, considerando distintas condiciones de nubosidad, incorporar el intercambio de radiación infrarroja, estimar coeficientes de transferencia de calor propios para el techo (el global y el de convección externo, calculados según su orientación horizontal) y separar el aporte del techo del de la pared. También queda pendiente analizar por qué el máximo se alcanza más temprano con sol y por qué el cambio del techo disminuye levemente el BOG.

A pesar de estas limitaciones, los resultados son relevantes para el norte de Chile. La alta disponibilidad de energía solar representa una ventaja para la producción de amoníaco verde, pero esa misma radiación aumenta la evaporación durante su almacenamiento. Por esta razón, considerar este efecto permite obtener estimaciones más realistas del BOG y evitar subestimar el máximo que deberá manejar el sistema.