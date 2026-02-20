# Particle tracking method (forward Euler time-stepping method) for single-phase and one injection and one production well system in porous media
# semi-analytical streamline model: Analytical dipole flow with numerical particle transport/tracking
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# Parameters (Rock properties and well locations)
# ============================================================
x0  = 423     # m  (production well at (-x0,0) and injection well at (+x0,0))
b   = 10      # m (reservoir thickness)
phi = 0.25    # porosity (25%)
Q   = 50      # m^3/hr   (injection flow rate)

# Numerical settings for chasing/tracing streamlines by particle tracking method
dt_hours   = 12        # time step \delta t in hours (small -> more accurate, but slower)
r_start    = 2         # starting radius near injector to avoid singularity (m)
r_arrive   = 2         # arrival radius near producer to avoid singularity (m)
R_escape   = 20000     # if particle goes too far away -> escaped (m)
# tmax_hours = 2.0e7   # safety max travel time (hours) ~ 2283 year

HOURS_PER_YEAR = 365 * 24
tmax_hours = 200 * HOURS_PER_YEAR    # approx. 200 years



# ======================================================================
# Flux components Vx, Vy (Darcy flux), pore/true velocity v = V/phi
# Injector at (+x0,0), Producer at (-x0,0)
# ======================================================================
def Vx_Vy_dipole(x, y, Q=Q):

    denom1 = (x + x0)**2 + y**2
    denom2 = (x - x0)**2 + y**2
    denom1 = max(denom1, 1e-20)
    denom2 = max(denom2, 1e-20)

    Vx = (-Q / (2*np.pi*b)) * ((x + x0)/denom1 - (x - x0)/denom2)
    Vy = (-Q / (2*np.pi*b)) * ( y/denom1        -  y/denom2)
    return Vx, Vy

# ============================================================
# "Chasing streamlines" particle tracking method
# Choose an exit angle at the injector, then iterate:
#   x_{n+1} = x_n + v_x(x_n,y_n) * \delta t
#   y_{n+1} = y_n + v_y(x_n,y_n) * \delta t
# while accumulating time.
# ============================================================
def chase_streamline_dipole(theta_rad):
    # theta measured from +x axis, around the injector center (+x0, 0)
    x = x0 + r_start*np.cos(theta_rad) # strating point on x-axis for particle tracking iteration
    y = 0 + r_start*np.sin(theta_rad) # starting point y-axis for particle tracking iteration

    xs = [x]
    ys = [y]
    t  = 0

    while t < tmax_hours:
        # arrival check at producer (-x0,0)
        if (x + x0)**2 + y**2 <= r_arrive**2:
            return np.array(xs), np.array(ys), t, "capture"

        # escape check
        if x*x + y*y > R_escape**2:
            return np.array(xs), np.array(ys), t, "non-capture"

        Vx, Vy = Vx_Vy_dipole(x, y, Q=Q)
        vx = Vx / phi
        vy = Vy / phi

        x = x + vx*dt_hours
        y = y + vy*dt_hours
        t = t + dt_hours

        xs.append(x)
        ys.append(y)

    return np.array(xs), np.array(ys), t, "non-capture"

# =============================================================================================================================
#  T0 = 4 * pi * x0^2 * b * phi / 3Q  : reference time along the straight line (shortest path between injector to producer)
# =============================================================================================================================
def T0_hours(Q=Q):
    return (4*np.pi*(x0**2)*b*phi) / (3*Q)

#=========================================================================================================================================
# producing plots Fig1: streamline tracing with 0%,25%,50%,75% labelling, Fig2: Log10(T/T0) vs %capture, Fig3: capture fraction vs years
#=========================================================================================================================================
def plot_capture_vs_Log_T_by_T0():
    T0 = T0_hours(Q)

    # These are labeled streamlines in upper half plane
    labeled = [
        (np.pi,   "0%"),
        (3*np.pi/4, "25%"),
        (np.pi/2, "50%"),
        (np.pi/4, "75%"),
        # (0, "100%"),
    ]

    fig1, ax1 = plt.subplots(figsize=(8, 6))

    # Fig1: plot labeled streamlines (upper + mirror lower)
    colors = ["C0", "C1", "C2", "C3"]

    for (th, lab), c in zip(labeled, colors):
        xs, ys, t, status = chase_streamline_dipole(th)

        ax1.plot(xs, ys, color=c, linewidth=2,
                label=f"{lab},  :{t/T0:.2f}T0")
        ax1.plot(xs, -ys, color=c, linestyle="--", linewidth=2) # mirror the upper half plane (+Y-axis) in negative Y-axis
        

    # wells
    ax1.scatter([+x0, -x0], [0, 0], s=80)
    ax1.text(+x0+40, -40, "Injection well", va="center")
    ax1.text(-x0-40, -40, "Production well", va="center", ha="right")

    ax1.set_aspect("equal", "box")
    ax1.set_xlabel("Distance (m)")
    ax1.set_ylabel("Distance (m)")
    ax1.set_title("TOF labeled streamlines")
    ax1.grid(True)
    ax1.legend(
    loc="center left",
    bbox_to_anchor=(1.02, 0.62),
    fontsize=9,
    frameon=True,
    labelspacing=0.6)

    fig1.subplots_adjust(right=0.78)

    fig1.tight_layout()
    fig1.savefig("particle_tracking_streamlines.png", dpi=200)
    plt.show()

    # Fig2: log10(T/T0) vs % captured
    # sample thetas in upper half-plane (avoid theta ~ 0 where time becomes enormous)
    fig2, ax2 = plt.subplots(figsize=(7.5, 5.5))

    thetas = np.linspace(np.pi, 0.05, 60)
    P, Y = [], []

    for th in thetas:
        xs, ys, t, status = chase_streamline_dipole(th)
        if status == "capture":
            pct = 100.0 * (1.0 - th/np.pi) # percent cumulative fraction of injceted volumetric flow up to the boundary streamline exit the injector well at angle \thita. 
            P.append(pct)
            Y.append(np.log10(t / T0))

    ax2.plot(P, Y, marker="o", markersize=3, linewidth=1.2)
    ax2.set_xlabel("% captured")
    ax2.set_ylabel(r"$\log_{10}(T/T_0)$")
    ax2.set_title(r"Capture curve: $\%$ captured vs $\log_{10}(T/T_0)$")
    ax2.grid(True)
    fig2.tight_layout()

    fig2.savefig("particle_tracking_capture_vs_Log_T_by_T0.png", dpi=200)
    plt.show()

    
    # Fig3: capture fraction vs time (years)
    fig3, ax3 = plt.subplots(figsize=(7.5, 5.5))
    thetas = np.linspace(np.pi, 0.05, 60)  # same sampling
    t_years = []
    f_cap   = []

    for th in thetas:
        _, _, t_hr, status = chase_streamline_dipole(th)
        if status == "capture":
            f = 1 - th/np.pi                  # capture fraction in [0,1]
            t_years.append(t_hr / HOURS_PER_YEAR)
            f_cap.append(f)

    # sort by time so the curve is monotone left->right
    t_years = np.array(t_years)
    f_cap   = np.array(f_cap)
    idx = np.argsort(t_years)
    t_years = t_years[idx]
    f_cap   = f_cap[idx]

    ax3.plot(t_years, f_cap, marker="o", markersize=3, linewidth=1.2)
    ax3.set_xlabel("Time (years)")
    ax3.set_ylabel("Capture fraction")
    ax3.set_title("Capture fraction vs time")
    ax3.set_xlim(0,200)
    ax3.set_xticks([0,50,100,150,200])
    ax3.set_ylim(0, 1.02)
    ax3.set_yticks([0, 0.25, 0.50, 0.75, 1.00])
    ax3.grid(True)
    fig3.tight_layout()
    fig3.savefig("particle_tracking_capture_vs_years.png", dpi=200)
    plt.show()
    
    # Fig4: just for illustration to show non-captured streamlines as well
    fig4, ax4 = plt.subplots(figsize=(8, 6))

    thetas_plot = np.linspace(np.pi, 0.05, 40)

    for th in thetas_plot:
        xs, ys, t, status = chase_streamline_dipole(th)

        if status == "capture":
            # captured in solid lines
            ax4.plot(xs, ys, color="C0", linewidth=1.8)
            ax4.plot(xs, -ys, color="C0", linewidth=1.8)
        else:
            # not captured in dotted lines
            ax4.plot(xs, ys, color="C3", linestyle=":", linewidth=1.2)
            ax4.plot(xs, -ys, color="C3", linestyle=":", linewidth=1.2)

    # Wells
    ax4.scatter([+x0, -x0], [0, 0], s=80, zorder=5)
    ax4.text(+x0+40, -40, "Injection well", va="center")
    ax4.text(-x0-40, -40, "Production well", va="center", ha="right")

    ax4.set_aspect("equal", "box")
    ax4.set_xlabel("Distance (m)")
    ax4.set_ylabel("Distance (m)")
    ax4.set_title("Streamlines: solid = captured, dotted = not captured")
    ax4.grid(True)

    plt.tight_layout()
    fig4.savefig("particle_tracking_captures_noncaptured.png", dpi=200)
    plt.show()


    print("\n--- Printing values ---")
    print(f"T0 = {T0/HOURS_PER_YEAR:.2f} years.")
    for th, lab in labeled:
        _, _, t, status = chase_streamline_dipole(th)
        print(f"{lab:>3s}: {t/T0:.2f} T0.")
        

if __name__ == "__main__":
    plot_capture_vs_Log_T_by_T0() 
    