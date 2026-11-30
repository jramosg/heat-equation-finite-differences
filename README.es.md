# Ecuación del calor por diferencias finitas en Python y MATLAB

[Read in English](README.md)

Resuelve la ecuación del calor en una barra con **extremos aislados** (condiciones de Neumann homogéneas). Compara Euler explícito, Euler implícito y Crank–Nicolson con una solución exacta en serie de cosenos. Los dos programas resuelven los mismos perfiles iniciales y exportan tablas comparables.

## Ejecutar el ejemplo

Instala NumPy y ejecuta el script desde la raíz del repositorio.

~~~sh
python -m pip install numpy
python python/run_example.py --output results_python.csv
~~~

Si MATLAB está en tu ruta de comandos, ejecuta el mismo problema desde la raíz del repositorio.

~~~sh
matlab -batch "addpath('matlab'); run_example('results_matlab.csv')"
~~~

Cada CSV tiene 84 filas ordenadas por tiempo, perfil y posición. Las cuatro últimas columnas contienen las tres aproximaciones por diferencias finitas y la solución exacta. Los resultados de Python y MATLAB coinciden con una tolerancia de $10^{-12}$.

## De la barra aislada al cálculo

Un extremo aislado impide que el calor salga por ese extremo. La difusión reparte el calor entre puntos vecinos y el intercambio por la superficie lateral lleva la temperatura de la barra hacia la temperatura ambiente $K$.

$$
u_t=D u_{xx}+a(K-u), \qquad u_x(0,t)=u_x(L,t)=0.
$$

Usamos una barra de longitud $L=2$, difusividad $D=0{,}18$, tasa de intercambio $a=0{,}7$ y temperatura ambiente $K=1{,}2$. La separación entre nodos es $h=0{,}1$ y el paso temporal es $k=0{,}01$. En los extremos, reflejamos el nodo interior contiguo para obtener el nodo ficticio. Por ejemplo, $U_{-1}=U_1$ da la segunda diferencia izquierda $2(U_1-U_0)/h^2$.

Los programas avanzan la variable $v=u-K$. Euler explícito usa la curvatura y la temperatura actuales. Euler implícito usa el nivel siguiente y resuelve un sistema tridiagonal. Crank–Nicolson promedia ambos niveles y alcanza orden dos en tiempo para una solución suave.

## Comprobar el error

Cada condición inicial tiene la forma $K+\sum_{m=0}^2 c_m\cos(m\pi x/L)$. Las dos ternas de coeficientes son $(-0{,}40,\ 0{,}25,\ 0{,}12)$ y $(-0{,}24,\ 0{,}14,\ -0{,}07)$. La solución exacta multiplica cada coeficiente por $\exp[-(a+D(m\pi/L)^2)t]$.

El ejemplo guarda los perfiles en $t=0{,}4$ y $t=0{,}8$. Estos son los errores máximos en los nodos, considerando ambos perfiles e instantes.

| Euler explícito | Euler implícito | Crank–Nicolson |
| ---: | ---: | ---: |
| 0,000782 | 0,001127 | 0,000315 |

La [guía de la ecuación del calor](https://metodosnumericos.jonramos.dev/es/articulos/frontera-ecuacion-calor-diferencias-finitas/) desarrolla la malla, el primer paso a mano, las matrices con fronteras de Neumann y los factores de amplificación que determinan la estabilidad.
