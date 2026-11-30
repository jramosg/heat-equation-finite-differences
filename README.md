# Heat equation with finite differences in Python and MATLAB

[Leer en español](README.es.md)

Solve the one-dimensional heat equation with **insulated ends** (homogeneous Neumann boundary conditions). Compare forward Euler, backward Euler and Crank–Nicolson against an exact cosine-series solution. Both programs solve the same two initial profiles and export comparable tables.

## Run the example

From the repository root, install NumPy and run the Python script.

~~~sh
python -m pip install numpy
python python/run_example.py --output results_python.csv
~~~

With MATLAB on your path, run the same problem from the repository root.

~~~sh
matlab -batch "addpath('matlab'); run_example('results_matlab.csv')"
~~~

Each CSV contains 84 rows, sorted by time, profile and position. The last four columns give the three finite difference approximations and the exact solution. The Python and MATLAB values agree within a tolerance of $10^{-12}$.

## From an insulated rod to a numerical solution

An insulated end allows no heat flow along the rod across that end. Diffusion still moves heat between neighboring points, and exchange along the sides drives the rod toward the ambient temperature $K$.

$$
u_t=D u_{xx}+a(K-u), \qquad u_x(0,t)=u_x(L,t)=0.
$$

Use length $L=2$, diffusivity $D=0.18$, exchange rate $a=0.7$ and ambient temperature $K=1.2$. Put mesh nodes every $h=0.1$ and advance by $k=0.01$. At an endpoint, reflect the adjacent interior node to get the ghost value. For example, $U_{-1}=U_1$ gives the left-end second difference $2(U_1-U_0)/h^2$.

The programs evolve $v=u-K$. Forward Euler uses the current curvature and temperature. Backward Euler uses the new time level and solves a tridiagonal system. Crank–Nicolson averages both levels and achieves second order in time for a smooth solution.

## Check the error

Each initial condition is $K+\sum_{m=0}^2 c_m\cos(m\pi x/L)$. The two coefficient sets are $(-0.40,0.25,0.12)$ and $(-0.24,0.14,-0.07)$. The exact solution multiplies each coefficient by $\exp[-(a+D(m\pi/L)^2)t]$.

The example saves the profiles at $t=0.4$ and $t=0.8$. These are the maximum nodal errors over both profiles and times.

| Forward Euler | Backward Euler | Crank–Nicolson |
| ---: | ---: | ---: |
| 0.000782 | 0.001127 | 0.000315 |

The [heat equation guide](https://metodosnumericos.jonramos.dev/en/articulos/frontera-ecuacion-calor-diferencias-finitas/) walks through the grid, a first step by hand, the Neumann matrices and the amplification factors that govern stability.
