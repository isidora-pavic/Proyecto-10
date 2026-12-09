# Efecto de la radiación solar en la evaporación de amoníaco verde

**Resultado principal:** al simular el 21-12-2025 (solsticio de verano, un día despejado y de alta radiación), el sol aumenta el BOG diario de un estanque de 25 000 $m^3$ en Mejillones entre 3,5 % y 3,9 %.

![BOG con y sin sol](figs/fig_resultado_principal.png)

*El efecto del sol es la diferencia entre C (con sol) y B (sin sol): el sol sube el BOG del día y hace que el máximo llegue antes. Horas en UTC−4. Figura generada con `scripts/figuras_resultados.py` a partir de los CSV de `Results/Mejillones/corridas_sol/`.*

## Contenido del repositorio

Este proyecto parte del código de CryoEvap (Huerta y Vesovic, 2025). Para ver exactamente qué se cambió, está la [comparación con `main`](https://github.com/isidora-pavic/Proyecto-10/compare/main...rad-solar).

**Documentos y resultados del proyecto**
- [Modelo físico-matemático](modelo.md): supuestos, ecuaciones y parámetros.
- [Métodos numéricos](metodos_numericos.md): cómo se resuelven las ecuaciones, la implementación de la modificación, y su estabilidad y precisión.
- [Insumos solares](figs/fig_insumos_solares.png): temperatura del aire e irradiancia utilizadas.
- [Resultados y conclusiones](resultados.md): comparación de los casos A, B y C, interpretación, conclusiones y limitaciones.
- [Caso base](scripts/caso_base_mejillones.py) y [casos A, B y C](scripts/corridas_sol_mejillones.py): scripts de simulación.

**Código original de CryoEvap (sin cambios)**
- `Results/Data/`: datos de Yu et al. (2026).
- `Results/Figures/` y `Results/Fig_*.py`: figuras del código original.
- Notebooks `ammonia_large_longterm_LF50`, `LF95` y `calc_U_h_coeffs`.

**Código original modificado**
- `cryoevap/storage_tanks/tank.py`: aquí se incorporó el calor solar.
- `requirements.txt`: versiones fijadas.

**Agregado en este proyecto**
- `scripts/`: scripts de simulación y figuras.
- `data/`: datos de entrada (INIA y Explorador Solar).
- `figs/` y `Results/Mejillones/`: figuras y resultados.
- `Results/Validacion/`: validación contra Yu et al. (2026).
- `cryoevap/solar.py` y `cryoevap/datos_solar.py`: cálculo de la radiación solar.
- `tests/test_regla_oro_main.py`: comprobación sin sol, el código da igual al original.
- Notebooks `calc_U_h_coeffs_mejillones` y `probar_rad_solar`.

## 1. Tecnología e impacto en la transición energética

El amoníaco se almacena como líquido a baja temperatura, a unos 240 K (−33,15 °C) y cerca de la presión atmosférica. En estas condiciones permite almacenar 119,7 kg de H2 por m³, un 68,7 % más por volumen que el hidrógeno líquido, sin necesidad de enfriarlo hasta 20,3 K (−252,85 °C). Esto permite utilizar el amoníaco verde para almacenar la energía generada a partir de fuentes renovables, como la solar y la eólica (Yu et al., 2026). Para que pueda contribuir a la transición energética, es importante controlar la evaporación durante su almacenamiento y así reducir las pérdidas asociadas.

Durante el almacenamiento, parte del amoníaco líquido se evapora debido al calor que ingresa al estanque desde el ambiente, incluso cuando este cuenta con aislación. El vapor generado debe retirarse para controlar la presión del estanque, pero se debe evitar liberarlo al ambiente, ya que el amoníaco es tóxico y, a partir de 300 ppm, representa un peligro inmediato para la vida y la salud (OSHA, s. f.). Este vapor se conoce como *boil-off gas* (BOG), y su manejo implica costos, complejidad y riesgos adicionales (Yu et al., 2026). La evaporación se puede estudiar con CryoEvap, un software abierto desarrollado en Python (Huerta y Vesovic, 2025), basado en un modelo que trata por separado el líquido y el vapor (Huerta y Vesovic, 2019a).

En Chile también se están desarrollando proyectos de producción de amoníaco verde. Uno de ellos es el proyecto de HNH Energy en Magallanes, que obtuvo su aprobación ambiental en 2026 (Bakker, 2026). En Mejillones, el proyecto Volta considera producir 620 000 t/año de amoníaco y contempla cuatro estanques de 25 000 m³ para almacenarlo (MAE, s. f.).


## 2. Brecha, modificación y resultado principal

El modelo desarrollado por Yu et al. (2026) permite estudiar la evaporación de amoníaco considerando la variación de la temperatura del aire durante el día. Sin embargo, por simplicidad, no incluye la radiación solar. Esto es relevante porque el sol calienta directamente las superficies del estanque, generando un aporte de calor adicional al que recibe desde el aire. En estanques de gas natural licuado (LNG), se ha observado que la evaporación aumenta cuando hay mayores temperaturas y radiación solar (Wu et al., 2026). En la literatura revisada no se encontró una evaluación de este efecto en el almacenamiento de amoníaco, por lo que este proyecto busca responder la siguiente pregunta: ¿cuánto aumenta el BOG de un estanque de amoníaco en Mejillones al incluir la radiación solar?

A partir de esto, se incorporó en CryoEvap el calor de la radiación solar que llega al estanque y que es absorbido por la pared y el techo. Este aporte se representa en las condiciones de borde exteriores mediante una temperatura sol-aire equivalente, que reemplaza la temperatura del aire y permite incorporar el efecto de la radiación solar de forma más simplificada. Además, el techo pasó de estar aislado a conducir calor, usando el mismo coeficiente global de transferencia de calor que la pared seca (la parte en contacto con el vapor). Debido a que este cambio también afecta la evaporación y es independiente del efecto del sol, se consideraron tres casos: A, con techo aislado y sin sol (caso base); B, con techo conductor y sin sol; y C, con techo conductor y con sol. Así, al comparar C con B se obtiene el efecto de incorporar la radiación solar. 

Los resultados muestran que incluir la radiación solar aumenta el BOG diario en un 3,87 % con un llenado inicial de 0,9, pasando de 47,36 a 49,19 kg/h, y en un 3,50 % con un llenado de 0,7, pasando de 43,43 a 44,95 kg/h. Para que no influyan las condiciones iniciales, se simularon varios días repitiendo el 21 de diciembre (10 días con llenado 0,9 y 12,5 días con llenado 0,7), y los valores corresponden al último día. Además, el efecto del sol es aún mayor en el momento del día en que sale más vapor (máximo de BOG), donde aumenta cerca de un 8,5 % respecto al caso sin sol. Este máximo también cambia de horario: con sol ocurre más temprano, cerca del mediodía, mientras que sin sol ocurre en la tarde, cerca de las 15:00 (hora UTC-4). Esto es importante porque el sistema encargado de manejar el BOG debe ser capaz de responder a este máximo y no solo al promedio diario.

Por otro lado, el cambio en el techo sin considerar la radiación solar disminuye levemente el BOG. Como los casos B y C tienen el mismo techo, el aumento observado entre ambos se debe al efecto del sol. Estos resultados corresponden a un estanque de 25 000 m³ en Mejillones, simulado bajo las condiciones del 21 de diciembre de 2025, día del solsticio de verano, despejado y de alta radiación solar. Por lo tanto, no representan un promedio anual.


## 3. Instalación y ejecución

Todo se ejecuta en PowerShell (Windows), desde la carpeta principal del repositorio (`Proyecto-10`).

Los scripts usan dos opciones:

- `--salida CARPETA`: indica la carpeta donde se guardan los resultados (se crea sola si no existe). El repositorio ya trae los resultados originales y los scripts no los sobrescriben, por lo que usar una carpeta nueva permite ejecutar nuevamente el código sin perder los resultados originales y comparar ambos. Esto facilita la reproducibilidad de los resultados.
 
- `--entrada CARPETA`: se usa solo en el script de figuras e indica de dónde leer las corridas. Con la carpeta creada en el paso 4 se utilizan los resultados nuevos, mientras que con `.`  se utilizan los que ya vienen en el repositorio.

Si se repite un comando con el mismo nombre de carpeta, el script se detiene. En ese caso, usar otro nombre o borrar esa carpeta.

1. **Descargar el proyecto**
   ```powershell
   git clone https://github.com/isidora-pavic/Proyecto-10.git
   cd Proyecto-10
   git checkout rad-solar
   ```

2. **Instalar el entorno** (Python 3.12 o superior; se usó 3.15.1)
   ```powershell
   python -m venv .venv
   .\.venv\Scripts\python.exe -m pip install -r requirements.txt
   ```

Probado con Python 3.15.1; requiere 3.12 o superior.
3. **Correr el caso base (A)**: techo aislado y sin sol.
   ```powershell
   .\.venv\Scripts\python.exe scripts/caso_base_mejillones.py --salida salida_nueva
   ```

4. **Correr los casos A, B y C.** El caso A se incluye también aquí, junto con B y C. Esta corrida es larga.
   ```powershell
   .\.venv\Scripts\python.exe scripts/corridas_sol_mejillones.py --salida salida_nueva
   ```

5. **Generar las figuras y tablas**
   ```powershell
   .\.venv\Scripts\python.exe scripts/figuras_resultados.py --entrada salida_nueva --salida salida_nueva
   ```
   - Figuras en `salida_nueva/figs/`.
   - Tablas en `salida_nueva/Results/Mejillones/resumen/`.
   - Si no se corrió el paso 4, usar las corridas que ya vienen en el repositorio:
     ```powershell
     .\.venv\Scripts\python.exe scripts/figuras_resultados.py --entrada . --salida salida_nueva
     ```

Los resultados de estos pasos ya vienen en el repositorio (`Results/Mejillones/` y `figs/`).

## 4. Verificaciones

1. **Balance de masa**
   - Comparar la masa que sale como BOG con la que se evapora y la que cambia dentro del estanque.
   - Está en `Results/Mejillones/resumen/tabla_verificacion.csv` (columna `eps_corrida_pct`) y se genera con `figuras_resultados.py`.
   - El criterio es un error menor que 1 %. Los 6 casos (A, B y C, con llenado 0,9 y 0,7) cumplen, con errores entre −0,10 % y −0,05 %.

2. **Regla de oro: sin sol, el código da lo mismo que el original**
   - Con el sol apagado, los resultados deben ser iguales a los de la rama `main`.
   ```powershell
   .\.venv\Scripts\python.exe -m pytest tests/test_regla_oro_main.py
   ```
   - Compara las dos versiones en un caso corto de 3 h, con una tolerancia de 1e-8.
   - Necesita la rama `main`, por eso el proyecto se clona sin `-b` (sección 3).

3. **Validación contra Yu et al. (2026)**
   - Compara 15 variables del caso de Yu (llenado 0,95) con sus datos. El detalle está en `Results/Validacion/errores_yu_LF95_240h.csv`.
   - El criterio es un error máximo menor o igual que 1e-4. 14 de las 15 variables lo cumplen.
   - `Q_L_inst` tiene 3,72e-4. No es una diferencia del código: se calcula con el llenado del final de la simulación, y la corrida (240 h) y la referencia de Yu (504 h) terminan con llenados distintos. Al corregir eso, el error baja a 5,4e-6.

**Qué no se verificó:** no hay un balance de energía explícito. El balance de masa lo verifica de forma indirecta, porque el BOG sale de los calores divididos por $\Delta H_{LV}$.


## Declaración uso de IA

**Nombre:** Isidora Pavic Vargas  **Proyecto:** P10  **Fecha:** 09-12-2026

- [ ] No usé IA en este proyecto.
- [x] Usé IA para escribir, depurar o modificar el código.
- [x] Usé IA para documentar el código (comentarios, docstrings, instrucciones de ejecución).
- [x] Usé IA para elaborar o mejorar figuras o el esquema físico.
- [ ] Usé IA para mejorar la estructura o la redacción del texto (uso desaconsejado; detalle abajo).
- [x] Otro uso: consulta y revisión del modelo físico-matemático (condición de borde del techo), y revisión de nomenclatura y consistencia del texto.

| Herramienta (nombre y versión) | Para qué se usó | Archivos o secciones afectadas | Cómo verifiqué el resultado |
|---|---|---|---|
| Claude Code, modelo Claude Opus 5.5 | Escribir, depurar y modificar el código; documentarlo (docstrings, instrucciones de ejecución); `requirements.txt`; figuras y diagnósticos; reportes que sacan números de los CSV; auditoría de reproducibilidad y de consistencia entre archivos del repositorio. Sin prompts adjuntos, según la rúbrica | `cryoevap/datos_solar.py`, `cryoevap/solar.py`, `cryoevap/storage_tanks/tank.py` (código heredado de CryoEvap, modificado: techo y condición Robin), `tests/`, scripts con `--entrada` y `--salida`, `requirements.txt` | Corrí los tests con `pytest` y todos pasaron, comprobando que cada test puede fallar; con $I=0$ se reproduce el caso base; balance de masa; validación contra Yu et al. (2026); verificación de trazabilidad de valores contra los CSV de `Results/`; scripts corridos en mi terminal para confirmar reproducibilidad |
| Claude Sonnet 5.5 (chat) | Consulta sobre la condición de borde del techo (tipo Robin, $\eta_w$ en el techo, discretización del nodo del techo, temperatura sol-aire) | `modelo.md` (condiciones de borde), código del techo en CryoEvap | Contrasté con Yu et al. (2026, Ec. 13) y Huerta y Vesovic (2019); caso base con $I=0$; casos de sensibilidad del techo |
| Claude Sonnet 5.5 (chat) | Generar el código TikZ (figura para hacer en latex) del esquema físico (corte vertical) y revisar nomenclatura y consistencia con el texto | `esquema_fisico.tex`, `figs/esquema_fisico.png`, sección 2 de `modelo.md` | Compilé en Overleaf; comprobé cada flecha contra mi modelo y la Fig. 1 de Yu et al. (2026); corregí la ubicación de $\dot Q_{w,int}$ |

**Conversaciones usadas (uso distinto del código):** copias completas en la carpeta [`ia/`](ia/):

1. [Condición de borde del techo](ia/Claude_condición_de_borde_techo.pdf)
2. [Esquema físico en LaTeX](ia/Claude_esquema_fisico_en_latex.pdf)

**Cómo usé lo que entregó la IA.** Usé la explicación del código para entender cómo se relacionan los scripts y notebooks, y adopté los tests que proponía, los CSV y las figuras que generó solo después de revisarlos y aprobarlos. La explicación sobre el techo me sirvió como segunda opinión, y la decisión final la tomé yo contrastando con Yu et al. (2026). Para el esquema físico, le pedí que usara de base el modelo de Yu y el esquema que había hecho para la charla relámpago 2, y que agregara mis indicaciones y correcciones de lo que no me parecía. Compilé el código yo misma en Overleaf (LaTeX), descargué la figura como PDF y la convertí a JPG con un convertidor de internet.

**Reflexión.** El uso de IA fue de mucha ayuda para entender y ordenar el repositorio: cómo funcionan los notebooks y scripts, cómo se relacionan entre sí, y para crear los tests (no sabía ni lo que eran, ni para servían tanto en programación), los CSV y las figuras. También me sirvió para revisar detalles del código que yo sola no habría detectado. Igualmente, en su uso se tuvo mucho cuidado: varias veces la IA aplicó supuestos propios o se enfocó en cosas que no correspondían a mi proyecto, por lo que siempre revisé sus resultados teniendo a mano el paper base (Yu et al., 2026) y el material complementario del curso. Trabajé sin dejar que hiciera cambios sin mi consentimiento, aprobando cada paso, y le pedí que me diera los códigos para correr los scripts en mi terminal para asegurar que todo fuera reproducible y que no hubiera nada creado por su cuenta. 

Un ejemplo de error o limitación fue la condición de borde del techo, que fue lo que más me costó: en el modelo base el techo se consideraba aislado y en el código aparecía con $\eta_w$. Entonces le pregunté sobre eso, más que todo como una segunda opinión y explicación. La IA primero recomendó mantener el factor $(1-\eta_w)$ para ser coherente con CryoEvap, y después de mi pregunta cambió su recomendación, porque el techo no toca la interfaz. Además reconoció que no podía confirmar si el código sumaba esa fracción al calor que baja por la pared. Por eso contrasté con la Ec. 13 de Yu et al. y con Huerta y Vesovic (2019), y la decisión final fue tomada y revisada por mí. Algo similar pasó en el esquema físico, donde la IA afirmó que la flecha de $\dot Q_{w,int}$ estaba como en la figura de Yu, y fui yo quien notó que debía ir sobre la cara interior de la pared seca.

Firma: Isidora Pavic Vargas

## Referencias

- Bakker, J. (2026, 13 de octubre). *Chilean mega renewable ammonia plant receives environmental approval*. Ammonia Energy Association. https://ammoniaenergy.org/articles/chilean-mega-renewable-ammonia-plant-receives-environmental-approval/
- Huerta, F. y Vesovic, V. (2019a). A realistic vapour phase heat transfer model for the weathering of LNG stored in large tanks. *Energy, 174*, 280–291. https://doi.org/10.1016/j.energy.2019.02.174
- Huerta, F. y Vesovic, V. (2025). CryoEvap: An open-source software to simulate the evaporation of cryogenic liquids in vertically orientated storage tanks. *SoftwareX, 30*, Artículo 102099. https://doi.org/10.1016/j.softx.2025.102099
- MAE. (s. f.). *Proyecto Volta*. https://mae-energy.com/proyecto-volta/
- OSHA. (s. f.). *Ammonia refrigeration*. Occupational Safety and Health Administration. https://www.osha.gov/ammonia-refrigeration
- Wu, X., Tang, H., Chen, Q., Guo, C., Fan, F., Kong, D., Ding, R. y Zhao, D. (2026). Performance evaluation of radiative cooling for reducing the evaporation rate of LNG tank. *International Communications in Heat and Mass Transfer, 170*, Artículo 110030. https://doi.org/10.1016/j.icheatmasstransfer.2025.110030
- Yu, M. H., Tapia, I., Huerta, F. y Vesovic, V. (2026). The effect of varying ambient temperature on the boil-off gas rates during the isobaric storage of liquid ammonia. *Journal of Energy Storage, 170*, Artículo 122706. https://doi.org/10.1016/j.est.2026.122706
