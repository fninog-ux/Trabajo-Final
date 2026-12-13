# Simulación Cosmológica de la Expansión del Universo

Proyecto final para el estudio y la simulación computacional de la dinámica de expansión del universo mediante la integración numérica de las ecuaciones de Friedmann (usando un integrador Runge-Kutta de cuarto orden, RK4, implementado desde cero en C++) y su comparación con datos observacionales de supernovas tipo Ia del catálogo **Pantheon+SH0ES**.

**Autores:**
* Edgar S. Calderón C. (`edcalderonc@unal.edu.co`)
* Fhernando Niño G. (`fninog@unal.edu.co`)
* Cristian S. Chipatecua A. (`cchipatecuaa@unal.edu.co`)

**Institución:** Universidad Nacional de Colombia, Sede Bogotá (2026-II)

---

## Estructura del Proyecto

El repositorio contiene los siguientes archivos principales:

* **Código fuente C++ (`.cpp`):** Implementa el integrador numérico RK4 adaptativo para resolver la ecuación de aceleración de Friedmann en 12 escenarios cosmológicos distintos y exporta los resultados a un archivo CSV.
* `Pantheon+SH0ES.dat`: Conjunto de datos observacionales empíricos de supernovas tipo Ia (módulo de distancia y corrimiento al rojo $z$).
* `generar_panel.py`: Script en Python que procesa los resultados simulados (`geometrias_12_modelos.csv`) junto con los datos observacionales (`Pantheon+SH0ES.dat`) para generar las gráficas interactivas y el panel de análisis.
* `Dockerfile` y `docker-compose.yml`: Archivos de configuración que automatizan la compilación del código en C++, la instalación de dependencias de Python y la ejecución completa del flujo de trabajo en un entorno aislado.
* **Archivos generados tras la ejecución:**
  * `geometrias_12_modelos.csv`: Series temporales de la simulación ($t$, $a$, $v$, $H$, residuo de Friedmann y nombre del modelo).
  * `panel_universo.html`: Panel visual interactivo listo para abrir en cualquier navegador web.

---

## Requisitos Previos

Para ejecutar el proyecto de la forma recomendada (contenerizada), solo necesitas tener instalado:

1. **Docker** y **Docker Compose** (por ejemplo, a través de **Docker Desktop**).

---

## Compilación y Ejecución (Método Recomendado con Docker)

1. Abre **Docker Desktop** y asegúrate de que el motor de Docker esté en ejecución.
2. Abre una terminal en la carpeta raíz del proyecto (donde se encuentra `docker-compose.yml`).
3. Ejecuta el siguiente comando para compilar el código C++, correr las simulaciones y generar el panel HTML:

```bash
docker compose up --build
```

### ¿Qué hace este comando?
1. Construye la imagen definida en el `Dockerfile` con el compilador de C++ (`g++`) y el entorno de Python.
2. Compila y ejecuta la simulación numérica en C++, generando el archivo `geometrias_12_modelos.csv`.
3. Ejecuta automáticamente `generar_panel.py`, el cual lee el CSV y `Pantheon+SH0ES.dat` para construir `panel_universo.html`.

### Visualización de resultados
Una vez que el proceso en la terminal indique que ha finalizado, abre el archivo `panel_universo.html` directamente en tu navegador web favorito (Chrome, Firefox, Edge, etc.).

### Detener y limpiar contenedores
Si deseas detener y remover los contenedores creados al terminar:

```bash
docker compose down
```

---

## Ejecución Manual (Sin Docker)

Si deseas compilar y correr el proyecto directamente en tu sistema local (requiere `g++` con soporte C++17 y Python 3 con `numpy`, `scipy`, `pandas` y `matplotlib`/`plotly` según las librerías usadas en `generar_panel.py`):

1. **Compilar el simulador en C++:**
   ```bash
   g++ -O2 -std=c++17 simulacion.cpp -o simulacion
   ```
   *(Reemplaza `simulacion.cpp` por el nombre exacto de tu archivo fuente C++).*

2. **Ejecutar la simulación para generar el CSV:**
   ```bash
   ./simulacion
   ```

3. **Generar el panel HTML:**
   ```bash
   python3 generar_panel.py
   ```

---

## Cómo Generar Diferentes Pruebas y Escenarios

Por defecto, el programa simula **12 modelos cosmológicos** agrupados en tres geometrías según la densidad total $\Omega_{\text{total}} = \Omega_r + \Omega_m + \Omega_\Lambda$:

1. **Geometría Plana ($\Omega_{\text{total}} = 1.0$, $\Omega_k = 0$):** `Plano_Nuestro` ($\Lambda$CDM), `Plano_Solo_Rad`, `Plano_Solo_Mat` (Einstein-de Sitter), `Plano_Solo_Lambda`.
2. **Geometría Cerrada ($\Omega_{\text{total}} = 2.0$, $\Omega_k < 0$):** `Cerrado_Nuestro`, `Cerrado_Solo_Rad`, `Cerrado_Solo_Mat`, `Cerrado_Solo_Lambda`.
3. **Geometría Abierta ($\Omega_{\text{total}} = 0.5$, $\Omega_k > 0$):** `Abierto_Nuestro`, `Abierto_Solo_Rad`, `Abierto_Solo_Mat`, `Abierto_Solo_Lambda`.

Para realizar nuevas pruebas o experimentos numéricos:

1. Abre el archivo fuente en C++ y ubica la función `main()`.
2. **Modificar el tiempo o la resolución de salida:** Ajusta las variables `t_max` (tiempo máximo de integración en unidades de $H_0^{-1}$) y `dt` (intervalo de guardado en el CSV).
3. **Agregar o modificar modelos:** Edita el vector `modelos`, donde cada entrada sigue la estructura:
   ```cpp
   {H0, Omega_r, Omega_m, Omega_Lambda, a_init, "Nombre_del_Modelo"}
   ```
4. **Pruebas de estabilidad y condición inicial ($a_0$):** Puedes variar el quinto parámetro (`a_init`, por defecto `1e-4` en la mayoría de modelos) para observar cómo afecta el error numérico y el residuo de Friedmann en universos dominados por radiación.
5. Guarda los cambios y vuelve a ejecutar:
   ```bash
   docker compose up --build
   ```
   El flag `--build` garantiza que Docker recompile el código C++ con tus nuevos parámetros y actualice tanto el CSV como el panel HTML.

---

## Descripción de los Datos Generados (`geometrias_12_modelos.csv`)

El archivo CSV generado contiene las siguientes columnas:

* `t`: Tiempo cosmológico adimensional (en unidades de $1/H_0$).
* `a`: Factor de escala $a(t)$.
* `v`: Velocidad de expansión $\dot{a}(t) = da/dt$.
* `H`: Parámetro de Hubble $H(t) = \dot{a}/a$.
* `eps_friedmann` / `eps_friedmann_rel`: Residuo de verificación de la primera ecuación de Friedmann (mide la conservación y precisión numérica del integrador RK4).
* `modelo`: Identificador del escenario cosmológico simulado.
