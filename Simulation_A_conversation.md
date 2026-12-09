# Conversación: proyecto de teoría electromagnética (TEM)

**Tema:** Sistema carga–monopolo magnético, simulación A, condiciones iniciales, integración numérica y validación de las leyes de conservación.

**Fechas:** 27 de noviembre – 9 de diciembre de 2026.

**Archivos de referencia:** `borrador_proyecto_TEM.ipynb`, `monopoleProject (1).pdf`.

> Nota de exportación: esta es una transcripción en Markdown de los intercambios visibles, con las explicaciones y los códigos reproducidos y la presentación interactiva adaptada a texto. No incluye metadatos internos ni reproduce los controles interactivos. Las afirmaciones sobre ejecuciones numéricas se conservan como afirmaciones hechas durante la conversación, no como nuevas verificaciones.

---

## 1. Condiciones iniciales — 27 de noviembre de 2026

### Usuario

explica de donde sale esto

```python
r_initial = np.array([0.0, 0.0, r0])

v_initial = v0 * np.array([np.sin(theta0), 0.0, np.cos(theta0)])
```

### ChatGPT

Estas dos líneas de código establecen las **condiciones iniciales de posición y velocidad de la carga eléctrica** que se mueve en el campo magnético del monopolo.

En el enunciado de la simulación A, tu profesor establece que:

- $r_0=1$: distancia inicial entre la carga y el monopolo.
- $v_0=1$: magnitud de la velocidad inicial.
- $m=1$: masa de la partícula.
- $\theta_0=30^\circ+\frac{N}{2}$: ángulo inicial entre el vector velocidad y el vector radial.

Sin embargo, el enunciado no establece las componentes cartesianas de estos vectores. Nosotros las elegimos aprovechando la simetría esférica del sistema.

### 1. Posición inicial

```python
r_initial = np.array([0.0, 0.0, r0])
```

El vector posición en coordenadas cartesianas se expresa como:

$$\mathbf r=x\hat{\mathbf x}+y\hat{\mathbf y}+z\hat{\mathbf z}$$

Como el monopolo está situado en el origen, podemos elegir que la carga eléctrica comience sobre el eje $z$, sin pérdida de generalidad.

Por tanto:

$$\boxed{\mathbf r_0=r_0\hat{\mathbf z}=(0,0,r_0)}$$

Esto implica que el vector radial unitario inicial es:

$$\hat{\mathbf r}_0=\frac{\mathbf r_0}{|\mathbf r_0|}=\hat{\mathbf z}$$

No es una condición física obligatoria, sino una elección conveniente del sistema de coordenadas.

### 2. Velocidad inicial

```python
v_initial = v0 * np.array([np.sin(theta0), 0.0, np.cos(theta0)])
```

Sabemos que la velocidad inicial debe formar un ángulo $\theta_0$ con el vector radial $\hat{\mathbf r}_0$. Como hemos elegido que este vector apunte en la dirección $z$, el ángulo se mide respecto al eje $z$, no respecto al eje $x$.

Además, podemos elegir que la velocidad inicial se encuentre en el plano $xz$, por lo que $v_y=0$.

*[Diagrama original: monopolo en el origen, carga sobre el eje z y velocidad en el plano xz, con componentes radial y transversal.]*

Por trigonometría, descomponemos el vector velocidad en sus componentes:

$$\cos\theta_0=\frac{v_z}{v_0}$$

$$\sin\theta_0=\frac{v_x}{v_0}$$

Despejando:

$$\begin{aligned}
v_x&=v_0\sin\theta_0\\
v_y&=0\\
v_z&=v_0\cos\theta_0
\end{aligned}$$

Por lo tanto:

$$\boxed{\mathbf v_0=v_0\begin{pmatrix}\sin\theta_0\\0\\\cos\theta_0\end{pmatrix}}$$

De aquí sale exactamente la segunda línea de código.

**¿Por qué seno en x y coseno en z?** Porque estamos midiendo el ángulo respecto al eje $z$. Si lo midiéramos respecto al eje $x$, sería al revés.

### 3. Comprobación matemática

Debemos asegurarnos de que nuestras condiciones iniciales cumplen los dos requisitos del enunciado.

**Primero: la magnitud de la velocidad debe ser $v_0$.**

$$|\mathbf v_0|=\sqrt{v_0^2\sin^2\theta_0+v_0^2\cos^2\theta_0}$$

Utilizando la identidad trigonométrica:

$$|\mathbf v_0|=v_0\sqrt{1}=\boxed{v_0}$$

**Segundo: el ángulo entre la posición y la velocidad debe ser $\theta_0$.**

Utilizamos el producto escalar:

$$\mathbf v_0\cdot\hat{\mathbf r}_0=|\mathbf v_0|\cos\theta_0$$

Sustituyendo nuestros vectores:

$$(v_0\sin\theta_0,0,v_0\cos\theta_0)\cdot(0,0,1)=v_0\cos\theta_0$$

Por tanto, ambas condiciones se cumplen.

### 4. Aplicado a tu simulación

Revisé tu notebook y estás utilizando $N=70$. Por tanto:

$$\theta_0=30^\circ+\frac{70}{2}=65^\circ$$

*[Visualización interactiva original: deslizador de θ₀ entre 0° y 180° para observar los cambios en las componentes de velocidad manteniendo su magnitud.]*

Con tus parámetros originales, las dos líneas son equivalentes a escribir:

```python
r_initial = np.array([0.0, 0.0, 1.0])

v_initial = np.array([0.9063, 0.0, 0.4226])
```

Aunque es preferible mantener las funciones trigonométricas para no perder precisión numérica.

### 5. ¿Podríamos elegir otras condiciones iniciales?

Sí. De hecho, en otra celda de tu notebook utilizas una configuración equivalente:

$$\mathbf r_0=(r_0,0,0)$$

$$\mathbf v_0=v_0(\cos\theta_0,\sin\theta_0,0)$$

En ese caso, la carga comienza sobre el eje $x$ y la velocidad está en el plano $xy$.

Ambas configuraciones representan el mismo problema físico, salvo por una rotación del sistema de coordenadas, siempre que utilices los mismos parámetros físicos.

**Lo importante es distinguir las condiciones físicas de las elecciones geométricas:** el profesor impone la distancia, la rapidez y el ángulo inicial. La orientación de los ejes la elegimos nosotros gracias a la simetría esférica del campo del monopolo.

---

## 2. Elección del ángulo azimutal — 27 de noviembre de 2026

### Usuario

> Además, podemos elegir que la velocidad inicial se encuentre en el plano $xz$, por lo que $v_y=0$.

vy=0 tambièn es una elecciòn o puedo hacer que el problema sea màs complicado eligiendo que el angulo theta cero no este en el plano xz

### ChatGPT

Sí. **$v_y=0$ es una elección geométrica, no una restricción física del problema.** Puedes elegir una velocidad inicial que tenga componentes en los tres ejes cartesianos sin incumplir el enunciado.

Lo que sucede es que hasta ahora hemos utilizado implícitamente dos ángulos de las coordenadas esféricas, pero hemos fijado uno de ellos en cero.

### 1. Configuración general en tres dimensiones

Para definir la orientación de la velocidad inicial necesitamos dos ángulos:

- $\theta_0$: ángulo polar, medido respecto al eje $z$. Es el que establece tu profesor.
- $\phi_0$: ángulo azimutal, medido desde el eje $x$ hasta la proyección de la velocidad sobre el plano $xy$. Puedes elegirlo libremente.

*[Diagrama original: velocidad tridimensional, ángulo polar θ₀ y ángulo azimutal φ₀.]*

La expresión general de la velocidad sería:

$$\boxed{\mathbf v_0=v_0\begin{pmatrix}\sin\theta_0\cos\phi_0\\\sin\theta_0\sin\phi_0\\\cos\theta_0\end{pmatrix}}$$

En el código anterior simplemente elegimos $\phi_0=0^\circ$, de modo que:

$$\cos\phi_0=1,\qquad\sin\phi_0=0$$

Y recuperamos:

$$\mathbf v_0=v_0\begin{pmatrix}\sin\theta_0\\0\\\cos\theta_0\end{pmatrix}$$

### 2. Cómo modificar tu código

Puedes elegir, por ejemplo, $\phi_0=45^\circ$.

```python
phi0 = np.deg2rad(45)

r_initial = np.array([0.0, 0.0, r0])

v_initial = v0 * np.array([
    np.sin(theta0) * np.cos(phi0),
    np.sin(theta0) * np.sin(phi0),
    np.cos(theta0)
])
```

Ahora ninguna de las tres componentes de la velocidad inicial es cero.

*[Visualización interactiva original: deslizadores para θ₀ y φ₀, componentes cartesianas y rapidez.]*

### 3. ¿Esto hace que el problema sea físicamente más complicado?

No necesariamente. El campo magnético del monopolo es:

$$\mathbf B(\mathbf r)=\frac{\mu_0q_m}{4\pi r^2}\hat{\mathbf r}$$

Este campo tiene simetría esférica. Por tanto, cambiar $\phi_0$ equivale a rotar la configuración inicial alrededor del eje $z$.

| Propiedad | ¿Cambia al modificar φ₀? |
|---|---|
| Componentes cartesianas de la velocidad | Sí |
| Orientación de la trayectoria | Sí |
| Orientación del cono | Sí |
| Magnitud de la velocidad | No |
| Magnitud de J | No |
| Semiángulo del cono | No |
| Física del sistema | No |

Además, aunque inicialmente elijas $v_y=0$, **eso no significa que la trayectoria quede confinada al plano xz**.

La ecuación de movimiento es:

$$m\frac{d\mathbf v}{dt}=q\mathbf v\times\mathbf B$$

Inicialmente:

$$\mathbf v_0\times\mathbf B_0=\begin{pmatrix}v_0\sin\theta_0\\0\\v_0\cos\theta_0\end{pmatrix}\times\begin{pmatrix}0\\0\\B_0\end{pmatrix}=\begin{pmatrix}0\\-v_0B_0\sin\theta_0\\0\end{pmatrix}$$

Es decir, desde el instante inicial existe una aceleración en la dirección $y$, aunque la velocidad inicial en esa dirección sea cero.

### 4. Qué te recomiendo para tu proyecto

Yo incorporaría $\phi_0$ como un parámetro adicional del código, con un valor inicial de cero.

Así puedes ejecutar la simulación para:

$$\phi_0=0^\circ,\quad45^\circ,\quad90^\circ$$

Y comprobar numéricamente que las tres trayectorias son equivalentes bajo una rotación y que conservan las mismas magnitudes físicas.

Esto incluso te serviría como una **validación adicional de la simetría rotacional de tu simulación**, algo especialmente útil porque tu profesor insiste en la validación numérica de los resultados.

No es una exigencia del enunciado, sino una extensión que puedes incorporar para demostrar que tu código funciona independientemente de la orientación inicial elegida.

---

## 3. Métodos de integración numérica — 27 de noviembre de 2026

### Usuario

metodos para resoluciòn de ec diferenciales en python usando scipy.integrate.solve ivp).

### ChatGPT

La función `scipy.integrate.solve_ivp()` permite resolver numéricamente ecuaciones diferenciales ordinarias (ODEs) con condiciones iniciales (*Initial Value Problems*).

Para tu proyecto del monopolo magnético, la utilizarás para integrar la ecuación de movimiento de la carga eléctrica y obtener su posición y velocidad en función del tiempo.

### 1. Métodos de integración disponibles

SciPy dispone de los siguientes métodos principales:

| Método | Tipo | Orden | Características |
|---|---|---:|---|
| `RK23` | Runge-Kutta explícito | 3(2) | Baja precisión, relativamente sencillo. |
| `RK45` | Runge-Kutta explícito | 5(4) | Método predeterminado y de uso general. |
| `DOP853` | Runge-Kutta explícito | 8 | Adecuado para integraciones de alta precisión. |
| `Radau` | Runge-Kutta implícito | 5 | Adecuado para sistemas rígidos (*stiff*). |
| `BDF` | Backward Differentiation Formula | 1–5 | Método implícito de orden variable para sistemas rígidos. |
| `LSODA` | Adams/BDF | Variable | Detecta automáticamente la rigidez del sistema. |

En realidad, son seis opciones de `method`; `LSODA` combina dos familias de métodos.

Para tu problema físico, los tres que más nos interesan son `RK23`, `RK45` y `DOP853`.

### 2. ¿Cómo funcionan los métodos Runge-Kutta?

Supongamos que queremos resolver una ecuación diferencial:

$$\frac{dy}{dt}=f(t,y)$$

Con una condición inicial:

$$y(t_0)=y_0$$

Conocemos el estado inicial y la ecuación que describe su evolución, pero no necesariamente conocemos su solución analítica.

Los métodos Runge-Kutta estiman el siguiente estado evaluando la derivada en diferentes puntos de cada intervalo de integración.

*[Diagrama original: comparación esquemática entre solución exacta, Euler y Runge-Kutta.]*

#### Método de Euler

Es el método más sencillo para entender la integración numérica, aunque no está incluido directamente en `solve_ivp`.

$$y_{n+1}=y_n+h f(t_n,y_n)$$

Donde $h$ es el tamaño del paso temporal.

Euler utiliza una única evaluación de la pendiente para predecir el siguiente punto. Runge-Kutta mejora esta aproximación utilizando varias evaluaciones.

#### Runge-Kutta de cuarto orden (RK4)

El método clásico RK4 calcula cuatro pendientes:

$$k_1=f(t_n,y_n)$$

$$k_2=f\left(t_n+\frac h2,y_n+\frac h2 k_1\right)$$

$$k_3=f\left(t_n+\frac h2,y_n+\frac h2 k_2\right)$$

$$k_4=f(t_n+h,y_n+hk_3)$$

Y combina estas pendientes mediante un promedio ponderado:

$$\boxed{y_{n+1}=y_n+\frac h6(k_1+2k_2+2k_3+k_4)}$$

RK4 clásico tampoco está incluido directamente en `solve_ivp`, pero sirve para comprender los métodos que sí están disponibles.

#### RK45 — Dormand-Prince method

Utiliza dos aproximaciones de diferente orden:

- Una aproximación de cuarto orden para estimar el error.
- Una aproximación de quinto orden para avanzar la solución.

Esto permite utilizar un **adaptive step size**: el algoritmo modifica automáticamente el tamaño del paso temporal según el error estimado.

#### DOP853 — Dormand-Prince method of order 8

Es un método de orden superior que también utiliza pasos adaptativos. Resulta especialmente conveniente cuando necesitamos tolerancias pequeñas y resultados de alta precisión.

La propia documentación de SciPy recomienda `DOP853` para problemas no rígidos que requieren alta precisión.

### 3. Aplicación a tu proyecto del monopolo

Tu ecuación diferencial original es:

$$m\frac{d^2\mathbf r}{dt^2}=q\mathbf v\times\mathbf B$$

Donde:

$$\mathbf B=\frac{\mu_0q_m}{4\pi}\frac{\mathbf r}{|\mathbf r|^3}$$

En las unidades adimensionales de tu proyecto:

$$\frac{d^2\mathbf r}{dt^2}=\kappa\frac{\mathbf v\times\mathbf r}{|\mathbf r|^3}$$

#### Step 1. Convert into first-order ODEs

`solve_ivp` trabaja con sistemas de ecuaciones diferenciales de primer orden. Por eso debemos transformar nuestra ecuación de segundo orden en dos ecuaciones vectoriales de primer orden:

$$\boxed{\begin{aligned}\frac{d\mathbf r}{dt}&=\mathbf v\\\frac{d\mathbf v}{dt}&=\kappa\frac{\mathbf v\times\mathbf r}{|\mathbf r|^3}\end{aligned}}$$

Esto equivale a seis ecuaciones diferenciales escalares.

Definimos el *state vector*:

$$\mathbf Y=\begin{pmatrix}x\\y\\z\\v_x\\v_y\\v_z\end{pmatrix}$$

Su derivada es:

$$\frac{d\mathbf Y}{dt}=\begin{pmatrix}v_x\\v_y\\v_z\\a_x\\a_y\\a_z\end{pmatrix}$$

#### Step 2. Define the system in Python

```python
import numpy as np
from scipy.integrate import solve_ivp

def equations(t, Y):

    r = Y[:3]
    v = Y[3:]

    r_norm = np.linalg.norm(r)

    a = kappa * np.cross(v, r) / r_norm**3

    return np.concatenate((v, a))
```

Esta función no resuelve las ecuaciones diferenciales. Únicamente le indica al integrador cómo evoluciona el sistema en cada instante.

#### Step 3. Define the initial conditions

Utilizando las condiciones iniciales que discutimos anteriormente:

```python
Y0 = np.concatenate((r_initial, v_initial))
```

Es decir:

$$\mathbf Y_0=\begin{pmatrix}0\\0\\r_0\\v_0\sin\theta_0\cos\phi_0\\v_0\sin\theta_0\sin\phi_0\\v_0\cos\theta_0\end{pmatrix}$$

#### Step 4. Solve the system

```python
t_span = (0, 50)
t_eval = np.linspace(0, 50, 5000)

sol = solve_ivp(
    equations,
    t_span,
    Y0,
    method="DOP853",
    t_eval=t_eval,
    rtol=1e-10,
    atol=1e-12
)
```

### 4. ¿Qué significa cada parámetro de `solve_ivp`?

| Parámetro | Significado |
|---|---|
| `equations` | Función que contiene las ecuaciones diferenciales. |
| `t_span` | Intervalo temporal de integración. |
| `Y0` | Estado inicial del sistema. |
| `method` | Algoritmo de integración numérica. |
| `t_eval` | Instantes en los que queremos obtener la solución. |
| `rtol` | Tolerancia relativa. |
| `atol` | Tolerancia absoluta. |
| `max_step` | Máximo tamaño permitido del paso interno. |

Una distinción importante: `t_eval` no determina el tamaño de los pasos internos del integrador. El método selecciona sus propios pasos adaptativos y proporciona la solución en los tiempos solicitados.

#### Tolerancias numéricas

El integrador controla el error local estimado utilizando una escala de la forma:

$$\boxed{\text{atol}+\text{rtol}|Y_i|}$$

- `rtol`: controla el error en relación con la magnitud de la variable.
- `atol`: controla el error absoluto, especialmente cuando la variable se aproxima a cero.

Estas tolerancias no garantizan directamente el error global de la solución ni la conservación exacta de las magnitudes físicas.

### 5. ¿Qué método deberías utilizar para tu proyecto?

El enunciado exige estudiar cómo los errores de conservación dependen de las tolerancias del integrador.

Yo compararía estos tres métodos: RK23 (orden 3), RK45 (orden 5) y DOP853 (orden 8). Esta es una comparación del orden matemático, no de los errores medidos experimentalmente.

Para cada método probaría:

| Experiment | `rtol` | `atol` |
|---|---:|---:|
| 1 | $10^{-3}$ | $10^{-5}$ |
| 2 | $10^{-5}$ | $10^{-7}$ |
| 3 | $10^{-7}$ | $10^{-9}$ |
| 4 | $10^{-9}$ | $10^{-11}$ |
| 5 | $10^{-11}$ | $10^{-13}$ |

Y analizaría las siguientes cantidades:

**Speed conservation error**

$$\epsilon_v(t)=\frac{\left||\mathbf v(t)|-|\mathbf v_0|\right|}{|\mathbf v_0|}$$

**Total angular momentum conservation error**

$$\epsilon_J(t)=\frac{|\mathbf J(t)-\mathbf J_0|}{|\mathbf J_0|}$$

Donde, en tus unidades adimensionales:

$$\mathbf J=\mathbf r\times\mathbf v-\kappa\hat{\mathbf r}$$

**Computational cost**

Puedes obtener el número de evaluaciones de las ecuaciones diferenciales mediante:

```python
sol.nfev
```

Esto te permitiría estudiar no solamente qué método es más preciso, sino también cuál es más eficiente.

Mi recomendación es utilizar `RK45` como referencia inicial y `DOP853` para producir los resultados finales de alta precisión, siempre que las pruebas numéricas confirmen su rendimiento. Comparar varios métodos sería una validación adicional que no exige expresamente el profesor, pero que fortalecería tu proyecto.

Ninguno de estos métodos garantiza por construcción la conservación exacta de J o de la energía, por lo que debes verificarla numéricamente. Los intervalos temporales y las tolerancias que propuse son parámetros de ejemplo, todavía no resultados validados de tu simulación.

Documentación oficial: [SciPy — solve_ivp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html).

---

## 4. Visualización de la trayectoria y del cono de Poincaré — 27 de noviembre de 2026

### Usuario

en la parte 5 del codigo donde se hace el plot solicitado, no me devuelve el cono ni la trayectoria en el plot devuelto. a qué se debe . 5. 3D TRAJECTORY AND PREDICTED CONE

```python
# ============================================================

# Construct an orthonormal basis perpendicular to J
reference = np.array([0.0, 0.0, 1.0])

if abs(np.dot(reference, J_axis)) > 0.95:
    reference = np.array([1.0, 0.0, 0.0])

e1 = np.cross(J_axis, reference)
e1 /= np.linalg.norm(e1)
e2 = np.cross(J_axis, e1)

# Cone surface
s = np.linspace(0, radius.max(), 100)
phi = np.linspace(0, 2*np.pi, 100)
S, PHI = np.meshgrid(s, phi)

cone = (
    S[..., None] *
    (
        np.cos(alpha) * J_axis
        + np.sin(alpha) *
        (
            np.cos(PHI)[..., None] * e1
            + np.sin(PHI)[..., None] * e2
        )
    )
)

fig = plt.figure(figsize=(11, 9))
ax = fig.add_subplot(111, projection="3d")

ax.plot(
    r[:, 0], r[:, 1], r[:, 2],
    color="blue",
    linewidth=2,
    label="Numerical trajectory"
)

ax.plot_surface(
    cone[:, :, 0],
    cone[:, :, 1],
    cone[:, :, 2],
    color="orange",
    alpha=0.15,
    linewidth=0
)

ax.scatter(
    0, 0, 0,
    color="red",
    s=70,
    label="Magnetic monopole"
)

ax.scatter(
    *r_initial,
    color="green",
    s=60,
    label="Initial position"
)

ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_zlabel("z")
ax.set_title("Charge trajectory on the predicted Poincare cone")
ax.legend()

# Equal spatial scaling
all_points = np.vstack((r, cone.reshape(-1, 3)))
mins = all_points.min(axis=0)
maxs = all_points.max(axis=0)
center = (mins + maxs) / 2
half_range = np.max(maxs - mins) / 2

ax.set_xlim(center[0]-half_range, center[0]+half_range)
ax.set_ylim(center[1]-half_range, center[1]+half_range)
ax.set_zlim(center[2]-half_range, center[2]+half_range)

plt.tight_layout()
plt.show()
```

### ChatGPT

El código que construye el cono es, en principio, matemáticamente correcto. Si no aparece **ni la trayectoria ni el cono**, sospecho que el problema está en las variables que recibe esta sección desde las celdas anteriores, en la escala de los ejes o en la configuración de Matplotlib.

También debemos verificar que el eje del cono y su semiángulo se hayan calculado correctamente, porque en el sistema carga-monopolo existe una particularidad de signo en la definición de J.

### 1. Identifiqué el problema en tu notebook

Ejecuté tu código con $N=70$ y reproduje el problema. Tanto el cono como la trayectoria se están calculando correctamente, pero hay tres problemas de visualización:

- **Perspectiva:** estás observando el cono desde un ángulo que hace que parezca una superficie circular.
- **Intervalo temporal:** utilizas `t_span = (0, 40)`. La partícula alcanza una distancia de aproximadamente 40,43 unidades, por lo que la curvatura inicial queda visualmente comprimida.
- **Transparencia y profundidad:** `alpha=0.15` hace que la superficie sea poco visible. Además, Matplotlib puede ocultar parcialmente la trayectoria al renderizar la superficie tridimensional.

También comprobé que las dimensiones de los arrays son correctas:

| Variable | Dimensiones |
|---|---|
| `r` | (4000, 3) |
| `cone` | (100, 100, 3) |
| `J_axis` | (3,) |

No necesitas cambiar el método de integración.

### 2. La trayectoria no tiene por qué ser una espiral completa

Recuerda que la fuerza magnética es:

$$\mathbf F=q\mathbf v\times\mathbf B$$

Y la magnitud del campo disminuye como:

$$|\mathbf B|\propto\frac{1}{r^2}$$

A medida que la partícula se aleja del monopolo, el campo magnético se debilita y la trayectoria se aproxima a una línea recta.

La mayor curvatura ocurre cerca del monopolo. Por eso, representar un intervalo temporal demasiado largo dificulta apreciar esa región.

### 3. El eje y el semiángulo del cono

En tu sección 4 defines:

```python
J_axis = J0 / np.linalg.norm(J0)

cos_alpha = -kappa / np.linalg.norm(J0)
alpha = np.arccos(np.clip(cos_alpha, -1, 1))
```

Esto devuelve:

$$\alpha=142,938^\circ$$

No es matemáticamente incorrecto, porque estás midiendo el ángulo respecto a $+\mathbf J$. Sin embargo, es más intuitivo construir el cono respecto a $-\mathbf J$.

Partimos de:

$$\mathbf J=m\mathbf r\times\mathbf v-\kappa\hat{\mathbf r}$$

Realizamos el producto escalar con $\hat{\mathbf r}$:

$$\mathbf J\cdot\hat{\mathbf r}=-\kappa$$

Por tanto:

$$(-\mathbf J)\cdot\hat{\mathbf r}=\kappa$$

Y el semiángulo de apertura del cono es:

$$\boxed{\alpha=\arccos\left(\frac{\kappa}{|\mathbf J|}\right)}$$

Para tus parámetros:

$$\boxed{\alpha=37,062^\circ}$$

Por claridad, sustituye esas líneas de la sección 4 por:

```python
J_axis = -J0 / np.linalg.norm(J0)

cos_alpha = kappa / np.linalg.norm(J0)
alpha = np.arccos(np.clip(cos_alpha, -1, 1))
```

Esto no modifica la geometría física del cono, únicamente su representación matemática.

### 4. Código corregido para la sección 5

Te recomiendo utilizar `plot_wireframe()` en lugar de `plot_surface()`. Así, la superficie del cono no oculta la trayectoria de la partícula y su geometría se aprecia mejor.

También voy a limitar la visualización a los primeros cinco tiempos adimensionales, sin modificar la integración original.

```python
# 5. 3D TRAJECTORY AND PREDICTED CONE

# Cone axis and half-opening angle
J_axis = -J0 / np.linalg.norm(J0)
alpha = np.arccos(kappa / np.linalg.norm(J0))

# Construct an orthonormal basis
reference = np.array([0.0, 0.0, 1.0])

if abs(np.dot(reference, J_axis)) > 0.95:
    reference = np.array([1.0, 0.0, 0.0])

e1 = np.cross(J_axis, reference)
e1 /= np.linalg.norm(e1)

e2 = np.cross(J_axis, e1)

# Select the trajectory close to the monopole
mask = t <= 5
r_plot = r[mask]

r_max = np.linalg.norm(r_plot, axis=1).max()

# Construct the cone
s = np.linspace(0, r_max, 100)
phi = np.linspace(0, 2*np.pi, 100)

S, PHI = np.meshgrid(s, phi)

cone = S[..., None] * (
    np.cos(alpha) * J_axis
    + np.sin(alpha) * (
        np.cos(PHI)[..., None] * e1
        + np.sin(PHI)[..., None] * e2
    )
)

# Create 3D figure
fig = plt.figure(figsize=(10, 8))

ax = fig.add_subplot(
    111,
    projection="3d",
    computed_zorder=False
)

# Predicted cone
ax.plot_wireframe(
    cone[:, :, 0],
    cone[:, :, 1],
    cone[:, :, 2],
    color="orange",
    alpha=0.4,
    linewidth=0.7,
    rstride=8,
    cstride=8,
    zorder=1,
    label="Predicted cone"
)

# Numerical trajectory
ax.plot(
    r_plot[:, 0],
    r_plot[:, 1],
    r_plot[:, 2],
    color="blue",
    linewidth=3,
    zorder=5,
    label="Numerical trajectory"
)

# Monopole
ax.scatter(
    0, 0, 0,
    color="red",
    s=70,
    zorder=6,
    label="Magnetic monopole"
)

# Initial position
ax.scatter(
    *r_initial,
    color="green",
    s=60,
    zorder=6,
    label="Initial position"
)

# Cone axis
ax.quiver(
    0, 0, 0,
    *J_axis,
    length=r_max,
    color="black",
    linestyle="--",
    label=r"$-\hat{\mathbf{J}}$"
)

# Equal spatial scaling
all_points = np.vstack(
    (r_plot, cone.reshape(-1, 3))
)

mins = all_points.min(axis=0)
maxs = all_points.max(axis=0)

center = (mins + maxs) / 2
half_range = np.max(maxs - mins) / 2

ax.set_xlim(center[0]-half_range, center[0]+half_range)
ax.set_ylim(center[1]-half_range, center[1]+half_range)
ax.set_zlim(center[2]-half_range, center[2]+half_range)

ax.set_box_aspect([1, 1, 1])

# Camera perspective
ax.view_init(elev=15, azim=20)

ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_zlabel("z")

ax.set_title("Charge trajectory on the predicted Poincare cone")

ax.legend()
plt.tight_layout()
plt.show()
```

### 5. Resultado obtenido

Ejecuté una versión de esta visualización con tus parámetros originales.

![Numerical trajectory and predicted Poincare cone](cone_zoom.png)

Puedes modificar estas dos líneas para experimentar con la visualización:

```python
mask = t <= 5
ax.view_init(elev=15, azim=20)
```

| Parámetro | Función |
|---|---|
| `mask = t <= 5` | Selecciona la región temporal representada. |
| `elev` | Elevación de la cámara. |
| `azim` | Rotación horizontal de la cámara. |
| `computed_zorder=False` | Permite controlar manualmente el orden de representación. |
| `zorder=5` | Hace que la trayectoria se dibuje por encima del cono. |
| `set_box_aspect` | Mantiene la proporción espacial de los ejes. |

### 6. ¿Cómo sabemos que la trayectoria realmente pertenece al cono?

Más allá del plot, podemos verificarlo matemáticamente mediante la condición:

$$\mathbf J_0\cdot\hat{\mathbf r}(t)+\kappa=0$$

```python
cone_error = np.abs(r_hat @ J0 + kappa)

print("Maximum cone constraint error:",
      np.max(cone_error))
```

Al ejecutar tu notebook obtuve:

$$\boxed{\epsilon_{\mathrm{cone,max}}\approx4,03\times10^{-12}}$$

Esto confirma que la trayectoria numérica satisface la condición geométrica del cono con una precisión muy alta.

### 7. Otra observación importante sobre tu notebook

Encontré estas líneas en tu última celda:

```python
import matplotlib
matplotlib.use("Agg")
```

`Agg` es un backend no interactivo, pensado principalmente para guardar imágenes en archivos. Puede impedir que las figuras se muestren correctamente dentro de Jupyter.

Además, tienes:

```python
N = int(sys.argv[1]) if len(sys.argv) > 1 else 50
```

Esta línea ya está generando un `ValueError` en tu notebook.

Te recomiendo eliminar ambas configuraciones si estás trabajando en Jupyter o Google Colab, reiniciar el kernel y ejecutar nuevamente las celdas en orden. Puedes utilizar:

```python
%matplotlib inline
```

**Para tu informe final**, presentaría dos figuras: una con la trayectoria completa hasta $t=40$ y otra ampliada hasta $t=5$. La primera demuestra el comportamiento asintótico de la partícula, mientras que la segunda permite apreciar la curvatura y el movimiento sobre el cono. No cambiaría las condiciones físicas iniciales simplemente para obtener una trayectoria visualmente más atractiva.

---

## 5. Conserved to integrator precision — 7 de diciembre de 2026

### Usuario

a que se refiere que un valor sea conserved to integrator precision

### ChatGPT

Que una cantidad sea **“conserved to integrator precision”** significa que se conserva dentro de los límites de precisión numérica del método de integración utilizado.

En otras palabras, aunque teóricamente una cantidad sea exactamente constante, al resolver las ecuaciones diferenciales numéricamente pueden aparecer pequeñas desviaciones debido a las aproximaciones del integrador.

### 1. Conservación analítica vs. conservación numérica

En tu proyecto del monopolo tenemos dos cantidades conservadas:

$$|\mathbf v(t)|=|\mathbf v(0)|$$

$$\mathbf J(t)=\mathbf J(0)$$

Analíticamente, esto significa que:

$$\frac{d|\mathbf v|}{dt}=0,\qquad\frac{d\mathbf J}{dt}=0$$

Sin embargo, `solve_ivp` no obtiene una solución analítica exacta, sino una aproximación numérica.

Por ejemplo, si la rapidez inicial es $v_0=1$, podríamos obtener:

| Time | Numerical speed |
|---:|---:|
| 0 | 1.000000000000 |
| 5 | 1.000000000002 |
| 10 | 0.999999999998 |
| 15 | 1.000000000003 |
| 20 | 0.999999999999 |

La rapidez no es exactamente 1 en todos los instantes, pero las desviaciones son del orden de $10^{-12}$.

Si estas desviaciones son compatibles con la precisión del integrador, podemos decir que la rapidez se conserva **to integrator precision**.

### 2. Relación con las tolerancias del integrador

Cuando utilizas:

```python
sol = solve_ivp(
    equations,
    t_span,
    Y0,
    method="DOP853",
    rtol=1e-10,
    atol=1e-12
)
```

Estás estableciendo dos tolerancias:

- `rtol`: relative tolerance.
- `atol`: absolute tolerance.

El integrador utiliza una escala de error local de la forma:

$$\text{atol}+\text{rtol}|Y_i|$$

para controlar sus pasos de integración.

**Importante:** esto no significa que el error de conservación deba ser exactamente menor que `rtol` o `atol`. Estas tolerancias controlan el error local estimado de la integración, no directamente el error global ni el de las cantidades conservadas.

### 3. ¿Cómo demuestras esto en tu proyecto?

No basta con representar la rapidez y observar una línea horizontal. Debes cuantificar las desviaciones.

#### Speed conservation

Definimos el error relativo:

$$\boxed{\epsilon_v(t)=\frac{\left||\mathbf v(t)|-|\mathbf v(0)|\right|}{|\mathbf v(0)|}}$$

En Python:

```python
speed = np.linalg.norm(v, axis=1)

error_v = np.abs(speed - speed[0]) / speed[0]

print("Maximum speed conservation error:",
      np.max(error_v))
```

#### Total angular momentum conservation

Definimos:

$$\boxed{\epsilon_J(t)=\frac{|\mathbf J(t)-\mathbf J(0)|}{|\mathbf J(0)|}}$$

En Python:

```python
error_J = (
    np.linalg.norm(J - J[0], axis=1)
    / np.linalg.norm(J[0])
)

print("Maximum angular momentum conservation error:",
      np.max(error_J))
```

Aquí es importante utilizar la diferencia entre los **vectores** y no solamente entre sus magnitudes, porque necesitas demostrar que se conserva tanto la dirección como la magnitud de J.

### 4. ¿Qué espera realmente tu profesor?

En el enunciado aparecen dos instrucciones relacionadas:

- *Show that |v| and J are conserved to integrator precision, while mechanical angular momentum is not.*
- *Study how the conservation errors depend on the integrator tolerance.*

La segunda instrucción complementa la primera. Para demostrar que las desviaciones son numéricas y no físicas, debes repetir la simulación utilizando diferentes tolerancias.

*[Gráfica ilustrativa original: error máximo de conservación de rapidez y momento angular en función de rtol, con tolerancias decrecientes de 10⁻³ a 10⁻¹¹. Datos hipotéticos, no resultados experimentales.]*

El comportamiento esperado es que, al reducir las tolerancias:

$$\text{Tolerance}\downarrow\quad\Longrightarrow\quad\text{Conservation error}\downarrow$$

Hasta alcanzar eventualmente los límites de precisión numérica de la computadora. No necesariamente disminuirá de manera estrictamente monótona.

Por el contrario, el momento angular mecánico,

$$\mathbf L_{\mathrm{mech}}=m\mathbf r\times\mathbf v,$$

cambia físicamente de dirección. Su variación no debe desaparecer al aumentar la precisión del integrador, aunque su magnitud sí se conserva en este sistema.

Esta es precisamente la distinción que debes demostrar.

### 5. Interpretación física para tu informe

Podrías explicarlo en inglés de la siguiente manera:

> A quantity is conserved to integrator precision when its numerical deviations from the initial value are consistent with the numerical accuracy of the integration method. By decreasing the integration tolerances, we expect these deviations to decrease, demonstrating that they originate from numerical approximations rather than physical variations.

**La idea fundamental:** no estás demostrando nuevamente la conservación analítica de una cantidad, sino verificando que tu simulación numérica respeta las leyes de conservación que derivaste en la parte teórica del proyecto.

---

## 6. Estudio de convergencia para cinco tolerancias relativas — 7 de diciembre de 2026

### Usuario

hazme un codigo que pruebe 5 valores diferentes del relative tolerance, ya que de por si el rtol es muy bajo, probemos con valores altos, cercanos, y no tan bajos. es decir, construye una interacion para 5 valores de rtol, la grafica no debe cambiar. solo necesito que imprima una grafica log-log entre error conservation y rtol.

### ChatGPT

Vamos a mantener las mismas condiciones iniciales, el mismo intervalo temporal y el mismo método de integración. Únicamente vamos a variar `rtol` para estudiar su influencia sobre la conservación de la rapidez $|\mathbf v|$ y del momento angular total J.

Propongo cinco tolerancias, desde una relativamente alta hasta una moderadamente pequeña:

$$\text{rtol}=\{10^{-1},10^{-2},10^{-3},10^{-4},10^{-5}\}$$

Mantendremos `atol = 1e-12` constante para aislar el efecto de la tolerancia relativa.

### Código — Conservation error vs. relative tolerance

Añade esta celda después de tu simulación original. No necesitas modificar la gráfica de la trayectoria ni la del cono.

```python
# CONSERVATION ERROR VS. RELATIVE TOLERANCE

rtol_values = np.logspace(-1, -5, 5)

speed_errors = []
J_errors = []

for tol in rtol_values:

    # Solve the equations for each relative tolerance
    sol_test = solve_ivp(
        equations,
        t_span,
        Y0,
        method="DOP853",
        t_eval=t_eval,
        rtol=tol,
        atol=1e-12
    )

    if not sol_test.success:
        raise RuntimeError(sol_test.message)

    # Extract position and velocity
    r_test = sol_test.y[:3].T
    v_test = sol_test.y[3:].T

    # Radial unit vector
    radius_test = np.linalg.norm(r_test, axis=1)
    r_hat_test = r_test / radius_test[:, None]

    # Speed
    speed_test = np.linalg.norm(v_test, axis=1)

    # Total angular momentum
    J_test = np.cross(r_test, v_test) - kappa * r_hat_test

    # Maximum relative conservation error: speed
    error_v = np.max(
        np.abs(speed_test - speed_test[0]) / speed_test[0]
    )

    # Maximum relative conservation error: angular momentum
    error_J = np.max(
        np.linalg.norm(J_test - J_test[0], axis=1)
        / np.linalg.norm(J_test[0])
    )

    # Store errors
    speed_errors.append(error_v)
    J_errors.append(error_J)


# LOG-LOG PLOT

plt.figure(figsize=(8, 6))

plt.loglog(
    rtol_values,
    speed_errors,
    "o-",
    label="Speed conservation error"
)

plt.loglog(
    rtol_values,
    J_errors,
    "s-",
    label="Total angular momentum conservation error"
)

plt.xlabel("Relative tolerance (rtol)")
plt.ylabel("Maximum relative conservation error")
plt.title("Conservation error vs. integrator tolerance")

plt.grid(True, which="both", linestyle="--", alpha=0.4)
plt.legend()
plt.tight_layout()
plt.show()
```

### ¿Qué estamos graficando exactamente?

Para cada valor de `rtol`, realizamos una integración independiente y calculamos dos cantidades:

**Maximum relative speed conservation error:**

$$\epsilon_v^{\max}=\max_t\left(\frac{\left||\mathbf v(t)|-|\mathbf v(0)|\right|}{|\mathbf v(0)|}\right)$$

**Maximum relative angular momentum conservation error:**

$$\epsilon_J^{\max}=\max_t\left(\frac{|\mathbf J(t)-\mathbf J(0)|}{|\mathbf J(0)|}\right)$$

De esta manera, obtenemos cinco puntos por cada cantidad conservada.

### ¿Qué comportamiento esperamos?

*[Gráfica log-log esquemática original: tendencia creciente de ambos errores frente a rtol entre 10⁻⁵ y 10⁻¹. Representación del comportamiento esperado, no resultados calculados.]*

Esperamos una tendencia creciente: cuanto mayor sea la tolerancia permitida, mayor será el error de conservación, aunque no necesariamente de manera estrictamente monótona.

Si los errores disminuyen al reducir `rtol`, tendrás evidencia numérica de que las desviaciones provienen del integrador y no de una falta de conservación física.

**Nota:** he supuesto que continúas utilizando `DOP853` y las unidades adimensionales de tu simulación anterior. Si cambiaste de integrador, utiliza el mismo que empleaste en tu simulación original para que la comparación sea consistente.

---

## 7. Exportación de la conversación — 9 de diciembre de 2026

### Usuario

dame un archivo .md de toda esta conversaciòn

---

*Fin de la conversación exportada.*
