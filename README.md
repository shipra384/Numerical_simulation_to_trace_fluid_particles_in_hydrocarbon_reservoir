# Particle Tracking in Dipole Flow (Injector–Producer well)
## Forward Euler streamline tracing + time-of-flight + capture curves

This repository implements a **semi-analytical streamline model** for an injector–producer system in porous media:

- The **flow field** is an analytical 2D **dipole** (source at injector, sink at producer).
- **Streamlines** are traced via **particle tracking** using a **forward Euler** time-stepping scheme.
- **Time-of-flight (TOF)** and **capture fraction** are computed from streamline arrival times at the producer.
- Several diagnostic plots are generated to visualize captured vs non-captured streamlines and to build capture curves.

This is a lightweight, transparent prototype useful for understanding **streamtube / streamline concepts** (Fetter-style) and for building intuition before moving to full reservoir simulators.

---

## Physical model

### Geometry
- Injection well at \( (+x_0, 0) \)
- Production well at \( (-x_0, 0) \)

### Darcy flux (dipole)
The code uses Darcy flux components \(V_x(x,y)\), \(V_y(x,y)\) for a dipole field, then converts to pore velocity:
\[
v_x = \frac{V_x}{\phi}, \qquad v_y = \frac{V_y}{\phi}
\]
where \(\phi\) is porosity.

---

## Numerical method: particle tracking (Forward Euler)

Given a starting point near the injector (radius `r_start`) and an initial departure angle \(\theta\):

\[
x_{n+1} = x_n + v_x(x_n,y_n)\Delta t,\qquad
y_{n+1} = y_n + v_y(x_n,y_n)\Delta t
\]

A streamline is classified as:

- **capture** if it enters a small disk of radius `r_arrive` around the producer
- **non-capture** if it exceeds an escape radius `R_escape` or the maximum simulation time

---

## Key parameters (defaults in script)

- `x0 = 423 m` : half-distance between wells
- `b = 10 m` : reservoir thickness
- `phi = 0.25` : porosity
- `Q = 50 m^3/hr` : injection rate
- `dt_hours = 12 hr` : Euler time step
- `tmax_hours = 200 years` : maximum tracking time
- `r_start = 2 m` : start radius near injector
- `r_arrive = 2 m` : arrival radius near producer
- `R_escape = 20000 m` : escape radius

---

## Reference time \(T_0\)

A reference time scale is computed as:
\[
T_0 = \frac{4\pi x_0^2 b \phi}{3Q}
\]
and the capture curve is visualized using \(\log_{10}(T/T_0)\).

---

## Outputs (plots)

Running the script generates the following figures:

1. `particle_tracking_streamlines.png`  
   **Labeled streamlines** (0%, 25%, 50%, 75%) mirrored to show symmetry.

2. `particle_tracking_capture_vs_Log_T_by_T0.png`  
   Capture curve: **% captured vs** \( \log_{10}(T/T_0) \)

3. `particle_tracking_capture_vs_years.png`  
   **Capture fraction vs time (years)** with ticks at 0, 50, 100, 150, 200 years.

4. `particle_tracking_captures_noncaptured.png`  
   Illustration of captured (solid) vs non-captured (dotted) streamlines.

The script also prints:
- \(T_0\) in years
- TOF for the labeled streamlines in units of \(T_0\)

---

## Requirements

- Python 3.9+
- NumPy
- Matplotlib

