from erg_theory import ErgodicAverage
from example_systems import LogisticMap

import random
import math
import numpy as np
from itertools import product
from matplotlib import pyplot as plt
from scipy.integrate import quad, dblquad
from matplotlib.animation import FuncAnimation

#----------------------------------------------------------------
def integral(system, observable, dim):
    
    if dim == 1 and isinstance(system, LogisticMap):
        return quad(lambda x: observable(x) / (math.pi * math.sqrt(x * (1 - x))), 0, 1)[0]
    elif dim == 1:
        return quad(observable, 0, 1)[0]
    elif dim == 2:
        return dblquad(lambda y, x: observable((x, y)), 0, 1, lambda x: 0, lambda x: 1)[0]
    else: return None
    

'''Bernoulli Shift'''

def plot_bernoulli_shift(system, observable, indices):
    '''Plottet die Ergodischen Mittel für die Bernoulli Shift auf {0,1}^10 mit verschiedenen Observablen und Anfangspunkten.'''

    ergodic_average = ErgodicAverage(system, observable)

    avgs = ergodic_average.erg_avgs(indices[-1], indices[:-1])
    averages = lambda x: avgs(x)[-1]

    bitstrings = ["".join(random.choice("01") for _ in range(10)) for _ in range(6)]
    
    print("\nLetztes Zeitmittel an 6 zufälligen Punkten:")
    for i in range(len(bitstrings)):
        print(f"{averages(tuple(bitstrings[i])):4f}")

    #Integral berechnen
    def bernoulli_integral(observable, m):
        words = product((0, 1), repeat=m)
        values = [observable(word) for word in words]
        return sum(values) / (2 ** m)

    integral = bernoulli_integral(observable, 10)
    print("\nIntegral der Observablen: ", f"{integral:4f}")

    # Zustandsraum
    xs = list(product(("0", "1"), repeat=10))

    step = 10
    xs_plotted = xs[::step]
    x_axis = range(0, len(xs), step)

    # y-Werte berechnen
    rows = [avgs(x) for x in xs_plotted]
    ys = list(zip(*rows))

    limit = [integral]*len(xs_plotted)

    #plotten
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6), sharey=True)

    ax1.set_xticks([])
    ax2.set_xticks([])
    for n, y in zip(indices, ys):
        ax1.scatter(x_axis, y, label=f"$A_{n} f(x)$", marker=".")
        ax2.plot(x_axis, y, label=f"$A_{n} f(x)$", marker=".")

    # -------------------------
    # Links: Scatterplot
    # -------------------------

    ax1.plot(x_axis, limit, label="$lim\\ A_n f(x)$", color="black", lw=1)

    ax1.set_xlabel("x: binary words of length 10")
    ax1.set_ylabel("$A_n f(x)$")
    ax1.set_title("Scatterplot")
    ax1.grid(True)
    ax1.legend()

    # -------------------------
    # Rechts: Linienplot
    # -------------------------

    ax2.plot(x_axis, limit, label="$lim\\ A_n f(x)$", color="black", lw=1)

    ax2.set_xlabel("x: Binärworte der Länge 10")
    ax2.set_title("Linienplot")
    ax2.grid(True)
    ax2.legend()

    fig.suptitle(r"Ergodisches Mittel $A_n f$ auf $\{0,1\}^{10}$")
    plt.tight_layout()
    plt.show()

    return integral

#----------------------------------------------------------------      

'''Collatz Map'''

def plot_collatz(system, observable, indices, title="Ergodische Mittel für die Collatz-Map", xs=None, ylim=None, xlim=(1, 100), show_observable=True, show_limit=True, grid=True):
    
    indices = list(indices)

    if not indices:
        raise ValueError("indices must not be empty!")
    if any(n <= 0 for n in indices):
        raise ValueError("indices must contain positive integers!")
    if any(a >= b for a, b in zip(indices, indices[1:])):
        raise ValueError("indices must be strictly increasing!")
    if xs is None:
        xs = list(range(1, 101))
    else:
        xs = list(xs)
    if any(x <= 0 for x in xs):
        raise ValueError("xs must contain positive integers!")

    ergodic_average = ErgodicAverage(system, observable)
    avgs = ergodic_average.erg_avgs(indices[-1], prev_indices=indices[:-1])

    rows = [avgs(x) for x in xs]
    ys = list(zip(*rows))

    limit = sum(observable(2**i) for i in range(3)) / 3
    limit_values = [limit] * len(xs)

    fig, (ax_scatter, ax_plot) = plt.subplots(1,2,figsize=(14, 5),sharey=True,)

    for n, y in zip(indices, ys):
        if n != 1:
            ax_scatter.scatter(xs, y, label=fr"$A_{{{n}}} f(x)$", s=14)
            ax_plot.plot(xs, y, label=fr"$A_{{{n}}} f(x)$", lw=1)
        elif show_observable:
            ax_scatter.scatter(xs, y, label=fr"$A_1 f(x) = f(x)$", s=14)
            ax_plot.plot(xs, y, label=fr"$A_1 f(x) = f(x)$", lw=1)

    if show_limit:
        ax_scatter.plot(xs, limit_values,label=fr"$\lim A_n f(x) \approx {limit:.4f}$",lw=1.5,color="black")
        ax_plot.plot(xs,limit_values,label=fr"$\lim A_n f(x) \approx {limit:.4f}$",lw=1.5,color="black")

    if ylim is not None:
        ax_scatter.set_ylim(*ylim)
        ax_plot.set_ylim(*ylim)

    if xlim is not None:
        ax_scatter.set_xlim(*xlim)
        ax_plot.set_xlim(*xlim)

    ax_scatter.set_title("Scatterplot")
    ax_scatter.set_xlabel("x")
    ax_scatter.set_ylabel(r"$A_n f(x)$")
    ax_scatter.grid(grid)
    ax_scatter.legend(fontsize=8)

    ax_plot.set_title("Linienplot")
    ax_plot.set_xlabel("x")
    ax_plot.grid(grid)
    ax_plot.legend(fontsize=8)

    fig.suptitle(title)
    fig.tight_layout()
    plt.show()

#----------------------------------------------------------------      

'''CircleRotation, Tent map und Logistic map'''

def plot_ergodic_averages_1d(system, observable, indices, title="Ergodisches Mittel", xs=None, ylim=None, xlim=(0, 1), show_observable=True, grid=True,):
    """
        Plots the ergodic averages of a given observable for a dynamical system.
        Parameters:
            system: object
                The dynamical system for which the ergodic averages are computed.
            observable: callable
                A function representing the observable to be averaged.
            indices: list of int
                A strictly increasing list of positive integers representing the indices
                for which the ergodic averages are computed.
            title: str, optional
                The title of the plot. Default is "Ergodisches Mittel".
            integral_func: callable, optional
                A function to compute the integral of the observable. If None, the integral
                is assumed to be precomputed.
            xs: list of float, optional
                A list of x-values at which the observable and averages are evaluated.
                Default is a list of 10001 evenly spaced points in [0, 1].
            ylim: tuple of float, optional
                The y-axis limits for the plot. Default is None.
            xlim: tuple of float, optional
                The x-axis limits for the plot. Default is (0, 1).
            show_observable: bool, optional
                Whether to plot the observable function f(x). Default is True.
            grid: bool, optional
                Whether to display a grid on the plot. Default is True.
        Returns:
            float:
                The computed integral of the observable.
        Raises:
            ValueError:
                If `indices` is empty, contains non-positive integers, or is not strictly increasing.
        """
    indices = list(indices)
    if not indices:
        raise ValueError("indices must not be empty!")

    if any(n <= 0 for n in indices):
        raise ValueError("indices must contain positive integers!")

    if any(a >= b for a, b in zip(indices, indices[1:])):
        raise ValueError("indices must be strictly increasing!")

    if xs is None:
        xs = [i / 10000 for i in range(10001)]

    ergodic_average = ErgodicAverage(system, observable)
    avgs = ergodic_average.erg_avgs(indices[-1], prev_indices=indices[:-1])

    rows = [avgs(x) for x in xs]
    ys = list(zip(*rows))

    limit = integral(system, observable, dim = 1)
    limits_pl = [limit] * len(xs)

    plt.figure(figsize=(10, 6))

    for n, y in zip(indices, ys):
        if n != 1:
            plt.plot(xs, y, label=fr"$A_{{{n}}} f(x)$", lw=1)
        elif show_observable:
            plt.plot(xs, y, label=fr"$A_1 f(x) = f(x)$", lw=1)

    plt.plot(xs, limits_pl, label=fr"$\int f \, d\mu \approx {limit:.4f}$", lw=1.5, color="black")

    if ylim is not None:
        plt.ylim(*ylim)

    if xlim is not None:
        plt.xlim(*xlim)

    plt.legend()
    plt.xlabel("x")
    plt.ylabel(r"$A_n f(x)$")
    plt.title(title)
    plt.grid(grid)
    plt.tight_layout()
    plt.show()

    return integral
#----------------------------------------------------------------      

'''Baker Map'''
def plot_baker(system, observable, orbit_ind, mean_ind, grid_size=60):

    # Integral numerisch berechnen
    integral = dblquad(lambda y, x: observable((x, y)),0, 1, lambda x: 0, lambda x: 1)[0]
    ergodic_average = ErgodicAverage(system, observable)

    #Orbits plotten
    x,y = zip(*[point for point in system.orbit(orbit_ind[-1])])

    fig, axes = plt.subplots(2, 3, figsize=(10, 10), sharex=True, sharey=True)

    label_limit = 100

    for ax, i in zip(axes.flat, orbit_ind):
        ax.scatter(x[:i], y[:i], s=6)

        if i <= label_limit:
            for k, xk, yk in ((k , x[k], y[k]) for k in range(i)):
                ax.annotate(str(k), (xk, yk), textcoords="offset points", xytext=(4, 4), fontsize=5)

        ax.set_title(f"Orbit bis n={i}")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal", adjustable="box")
        ax.grid(True)

    fig.supxlabel("x")
    fig.supylabel("y")
    fig.suptitle("Orbit der Baker Map")

    plt.tight_layout()
    plt.show()

    #Ergodic Averages
    avgs = ergodic_average.erg_avgs(mean_ind[-1], mean_ind[:-1])
    averages = lambda x: avgs(x)[-1]

    points = [(random.random(), random.random()) for _ in range(6)]
    points = sorted([(random.random(), random.random()) for _ in range(6)])

    print("Last time average of 6 random points from [0,1]x[0,1]:")
    for point in points:
        print(f"Point: ({point[0]:.4f}, {point[1]:.4f}), "f"Average: {averages(point):.4f}", flush = True)

    print(f"\nIntegral von f: {integral:.4f}")
    xs = np.linspace(0, 1, grid_size)
    ys = np.linspace(0, 1, grid_size)

    X, Y = np.meshgrid(xs, ys)

    # eine Z-Matrix pro Index
    Zs = [np.zeros((grid_size, grid_size)) for _ in mean_ind]

    for i, y_val in enumerate(ys):
        for j, x_val in enumerate(xs):
            values = avgs((x_val, y_val))

            for k, value in enumerate(values):
                Zs[k][i, j] = value

    Limit = np.full_like(X, float(integral))

    fig = plt.figure(figsize=(18, 12), constrained_layout=True)

    for idx, (n, Z) in enumerate(zip(mean_ind, Zs), start=1):
        ax = fig.add_subplot(2, 3, idx, projection="3d")

        ax.plot_surface(X, Y, Z, linewidth=0, antialiased=True)
        ax.plot_wireframe(X, Y, Limit, color="red", linewidth=0.8)

        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_zlabel(fr"$A_{{{n}}}f$")
        ax.set_title(fr"Mittel $A_{{{n}}}f$ | Grenzwert: ∫ f dx ≈ {float(integral):.4f}".rstrip("0").rstrip("."))

    #plt.tight_layout()
    plt.show()
    
    return integral
#----------------------------------------------------------------      

'''Torus Rotation'''
# -----------------------------
# Torus-Einbettung in R^3
# -----------------------------
def torus_embedding(theta, phi, R=2.0, r=0.6):
    theta = 2 * np.pi * theta
    phi = 2 * np.pi * phi

    X = (R + r * np.cos(phi)) * np.cos(theta)
    Y = (R + r * np.cos(phi)) * np.sin(theta)
    Z = r * np.sin(phi)

    return X, Y, Z

# Hilfsfunktion für die kürzeste gerichtete Differenz auf R/Z
def torus_delta(a, b):
    """
    Kürzeste gerichtete Differenz von a nach b auf R/Z.
    Ergebnis liegt in [-0.5, 0.5).
    """
    return (b - a + 0.5) % 1 - 0.5

# Hilfsfunktion zum Zeichnen eines Pfeils auf der Torusoberfläche
def plot_torus_surface_arrow(ax, theta0, phi0, theta1, phi1, R=2.0, r=0.6, frac=0.75, num=30, color="black", linewidth=1.0, arrow_size=18):
    """
    Zeichnet einen gekrümmten Pfeil auf der Torusoberfläche.

    frac < 1 macht den Pfeil kürzer als das volle Verbindungsstück.
    """
    dtheta = torus_delta(theta0, theta1)
    dphi = torus_delta(phi0, phi1)

    ts = np.linspace(0, frac, num)

    theta_path = (theta0 + ts * dtheta) % 1
    phi_path = (phi0 + ts * dphi) % 1

    Xp, Yp, Zp = torus_embedding(theta_path, phi_path, R=R, r=r)

    # Kurve
    ax.plot(Xp, Yp, Zp, color=color, linewidth=linewidth)

    # Pfeilspitze nahe am Ende: letzter kurzer Abschnitt
    ax.quiver(Xp[-2], Yp[-2], Zp[-2], Xp[-1] - Xp[-2], Yp[-1] - Yp[-2], Zp[-1] - Zp[-2], color=color, arrow_length_ratio=0.6, linewidth=linewidth, normalize=False)
    

def plot_TorusRotation(system, observable, orbit_ind, mean_ind, grid_size = 60):

   #param for Torus embedding:
    R = 2.0
    r = 0.6
    
    label_limit = 50
    n_max = orbit_ind[-1]

    # Torusfläche
    grid = 100

    theta_vals = np.linspace(0, 1, grid)
    phi_vals = np.linspace(0, 1, grid)
    Theta, Phi = np.meshgrid(theta_vals, phi_vals)
    X, Y, Z = torus_embedding(Theta, Phi, R=R, r=r)

    # Orbit berechnen
    orbit_points = list(system.orbit(n_max))

    theta_orbit, phi_orbit = zip(*orbit_points)
    theta_orbit = np.array(theta_orbit)
    phi_orbit = np.array(phi_orbit)

    orbit_X, orbit_Y, orbit_Z = torus_embedding(theta_orbit, phi_orbit, R=R, r=r)

    # Subplots
    fig = plt.figure(figsize=(14, 10), constrained_layout=True)

    for idx, n in enumerate(orbit_ind, start=1):
        ax = fig.add_subplot(2, 3, idx, projection="3d")

        # Torusfläche
        ax.plot_surface(X, Y, Z, alpha=0.2, linewidth=0, antialiased=True)

        # Orbitpunkte
        ax.scatter(orbit_X[1:n],orbit_Y[1:n], orbit_Z[1:n], s=6, color="red", label=f"Orbit bis n={n}", zorder=5)

        # Startpunkt hervorheben
        ax.scatter(orbit_X[0], orbit_Y[0], orbit_Z[0], s=30, color = 'black', alpha =1.0)

        if n <= label_limit:
            # Pfeile zwischen Orbitpunkten
            for k in range(n - 1):
                plot_torus_surface_arrow(ax, theta_orbit[k], phi_orbit[k], theta_orbit[k + 1], phi_orbit[k + 1], R=R, r=r, frac=0.8, num=25, color="black", linewidth=0.8)

            # Punkte nummerieren, falls n klein genug ist
            for k in range(n):
                ax.text(orbit_X[k], orbit_Y[k], orbit_Z[k], str(k + 1), fontsize=8)

        ax.set_title(f"Orbit bis n={n}")
        ax.set_xlabel("x", labelpad=6)
        ax.set_ylabel("y", labelpad=6)
        ax.set_zlabel("z", labelpad=6)

        ax.set_box_aspect([1, 1, 0.6])
        ax.view_init(elev=25, azim=-135)

    fig.suptitle("Orbit einer 2D-Kreisrotation auf dem Torus", fontsize=14)

    plt.show()

    # Ergodic Averages

    # Integral numerisch berechnen
    integral = dblquad(lambda y, x: observable((x, y)), 0, 1, lambda x: 0, lambda x: 1)[0]

    # Ergodische Mittel
    ergodic_average = ErgodicAverage(system, observable)

    avgs = ergodic_average.erg_avgs(mean_ind[-1], mean_ind[:-1])
    averages = lambda x: avgs(x)[-1]

    #Compute Time last ergodic averages on 6 random points:
    points = sorted([(random.random(), random.random()) for _ in range(6)])
    print("Last time average of 6 random points from [0,1]x[0,1]:")
    for point in points:
        print(f"Point: ({point[0]:.4f}, {point[1]:.4f}), "f"Average: {averages(point):.4f}", flush = True)

    print("\nIntegral von f: ", integral)

    xs = np.linspace(0, 1, grid_size)
    ys = np.linspace(0, 1, grid_size)

    X, Y = np.meshgrid(xs, ys)

    # eine Z-Matrix pro Index
    Zs = [np.zeros((grid_size, grid_size)) for _ in mean_ind]

    for i, y_val in enumerate(ys):
        for j, x_val in enumerate(xs):
            values = avgs((x_val, y_val))

            for k, value in enumerate(values):
                Zs[k][i, j] = value

    Limit = np.full_like(X, float(integral))

    z_min = min(min(Z.min() for Z in Zs), float(integral))
    z_max = max(max(Z.max() for Z in Zs), float(integral))

    fig = plt.figure(figsize=(18, 12), constrained_layout=True)

    for idx, (n, Z) in enumerate(zip(mean_ind, Zs), start=1):
        ax = fig.add_subplot(2, 3, idx, projection="3d")

        ax.plot_surface(X, Y, Z, linewidth=0, antialiased=True)
        ax.plot_wireframe(X, Y, Limit, color="red", linewidth=0.8)

        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_zlim(z_min, z_max)

        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_zlabel(fr"$A_{{{n}}}f$")
        ax.set_title(fr"Mittel $A_{{{n}}}f$ | Integral: ∫ f dx ≈ {float(integral):.4f}".rstrip("0").rstrip("."))

    #plt.tight_layout()
    plt.show()

    return integral

def parse_int_list(raw):
    raw = raw.strip()

    # optionale Klammern entfernen
    raw = raw.replace("[", "").replace("]", "")
    raw = raw.replace("(", "").replace(")", "")

    # verschiedene Trenner vereinheitlichen

    for sep in [",", ";", ":", "+", "#", "'", "-"]:
        raw = raw.replace(sep, " ")
    parts = raw.split()

    if not parts:
        raise ValueError("No values entered.")

    return [int(part) for part in parts]

def get_indices(count = None, s = None):

    if count == None:
        indices = [1]
        while True:
            try:
                indices += parse_int_list(input("Enter a series of distinct positive n-values to compute the Ergodic Averages: "))
                if not all(isinstance(k, int) and k > 0 for k in indices):
                    indices = [1]
                    pass
                else:
                    break

            except ValueError:
                print("Not an Integer, try again: ")
                pass

    else: 
        indices = []
        if s == "Ergodic Means":
            indices = [1]

        while True:
            try:
                indices += parse_int_list(input(f"Enter a series of {count-1 if s == "Ergodic Means" else count} distinct positive n-values to compute the {s}" + f"{' (except n = 1)' if s == 'Ergodic Means' else ''}: "))
                if len(set(indices)) != count or not all(isinstance(k, int) and k > 0 for k in indices):
                    indices = [1] if s == "Ergodic Means" else []
                    pass
                else:
                    break

            except ValueError:
                print("Not an Integer, try again: ")
                pass

    return sorted(set(indices))
        
#----------------------------------------------------------------      

# Die folgenden Funktionen zur Animation sind generiert von ChatGPT mit Anpassungen meinerseits.

# Animations 1d
def animate_ergodic_averages(
    system,
    observable,
    indices,
    limit=None,
    interval=1000,
    xs=None,
    ylim=None,
    xlim=None,
    title="Ergodic average animation"
):
    indices = list(indices)

    if not indices:
        raise ValueError("indices must not be empty!")

    if any(n <= 0 for n in indices):
        raise ValueError("indices must contain positive integers!")

    if any(a >= b for a, b in zip(indices, indices[1:])):
        raise ValueError("indices must be strictly increasing!")

    if xs is None:
        xs = [i / 1000 for i in range(1, 1000)]
    else:
        xs = list(xs)

    if any(not isinstance(x, (int, float, np.integer, np.floating)) for x in xs):
        raise ValueError(
            "animate_ergodic_averages only supports numeric 1D state spaces. "
            "Use a separate animation function for symbolic systems."
        )

    ergodic_average = ErgodicAverage(system, observable)

    fig, ax = plt.subplots(figsize=(10, 6))

    line, = ax.plot([], [], label=r"$A_n f(x)$")
    ax.plot(xs, [observable(x) for x in xs], label=r"$f(x)$", alpha=0.4)

    if limit is not None:
        ax.axhline(
            y=float(limit),
            color="black",
            lw=1.5,
            linestyle="--",
            label=fr"$\int f\,d\mu \approx {float(limit):.4f}$",
        )

    ax.set_xlabel("x")
    ax.set_ylabel(r"$A_n f(x)$")
    ax.set_title(title)
    ax.grid(True)
    ax.legend()

    if xlim is not None:
        ax.set_xlim(*xlim)
    else:
        ax.set_xlim(min(xs), max(xs))

    if ylim is not None:
        ax.set_ylim(*ylim)

    def init():
        line.set_data([], [])
        return line,

    def update(frame):
        n = indices[frame]
        A_n = ergodic_average.erg_avg(n)
        ys = [A_n(x) for x in xs]

        line.set_data(xs, ys)
        line.set_label(fr"$A_{{{n}}} f(x)$")

        ax.set_title(fr"{title}: $A_{{{n}}} f$")
        ax.legend()

        return line,

    animation = FuncAnimation(
        fig,
        update,
        frames=len(indices),
        init_func=init,
        interval=interval,
        blit=False,
        repeat=False,
    )

    plt.tight_layout()
    plt.show()

    return animation

# Animations 2d
def animate_ergodic_averages_2d_surface(
    system,
    observable,
    indices,
    limit = None,
    title="Ergodic averages",
    xlim=(0, 1),
    ylim=(0, 1),
    zlim=None,
    resolution=60,
    interval=1000,
    cmap="viridis",
):
    """
    Animates the ergodic averages A_n f(x, y) as a 3D surface plot.

    Parameters:
        system: object
            A two-dimensional dynamical system. Points are assumed to be tuples (x, y).

        observable: callable
            Observable f, called as observable((x, y)).

        indices: list of int
            Strictly increasing list of positive integers.

        title: str, optional
            Title of the animation.

        xlim: tuple of float, optional
            x-axis limits.

        ylim: tuple of float, optional
            y-axis limits.

        zlim: tuple of float, optional
            z-axis limits. If None, matplotlib chooses automatically.

        resolution: int, optional
            Number of grid points per axis.

        interval: int, optional
            Time between frames in milliseconds.

        cmap: str, optional
            Matplotlib colormap.

    Returns:
        matplotlib.animation.FuncAnimation
    """

    indices = list(indices)

    if not indices:
        raise ValueError("indices must not be empty!")

    if any(n <= 0 for n in indices):
        raise ValueError("indices must contain positive integers!")

    if any(a >= b for a, b in zip(indices, indices[1:])):
        raise ValueError("indices must be strictly increasing!")

    xs = np.linspace(xlim[0], xlim[1], resolution)
    ys = np.linspace(ylim[0], ylim[1], resolution)
    X, Y = np.meshgrid(xs, ys)

    ergodic_average = ErgodicAverage(system, observable)

    def compute_values(n):
        A_n = ergodic_average.erg_avg(n)
        Z = np.empty_like(X, dtype=float)

        for i in range(resolution):
            for j in range(resolution):
                Z[i, j] = A_n((X[i, j], Y[i, j]))

        return Z

    fig = plt.figure(figsize=(10, 7))
    ax = fig.add_subplot(111, projection="3d")

    first_n = indices[0]
    Z = compute_values(first_n)

    surface = [ax.plot_surface(X, Y, Z, cmap=cmap, linewidth=0, antialiased=True)]

    if limit is not None:
        ax.plot_surface(
            X,
            Y,
            limit * np.ones_like(X),
            alpha=0.5,
            linewidth=0,
            color = "black"
    )


    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel(r"$A_n f(x,y)$")
    ax.set_title(fr"{title}: $A_{{{first_n}}} f(x,y)$")

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)

    if zlim is not None:
        ax.set_zlim(*zlim)

    def update(frame):
        n = indices[frame]
        Z = compute_values(n)

        surface[0].remove()
        surface[0] = ax.plot_surface(
            X,
            Y,
            Z,
            cmap=cmap,
            linewidth=0,
            antialiased=True,
        )

        ax.set_title(fr"{title}: $A_{{{n}}} f(x,y)$")

        if zlim is not None:
            ax.set_zlim(*zlim)

        return surface[0],

    animation = FuncAnimation(
        fig,
        update,
        frames=len(indices),
        interval=interval,
        blit=False,
        repeat=False,
    )

    plt.tight_layout()
    plt.show()

    return animation

# Animation der Orbits:

def animate_orbit_baker(
    system,
    n_max,
    step=1,
    interval=100,
    title=None,
    xlim=(0, 1),
    ylim=(0, 1),
    s=8,
    label_points=False,
    label_limit=100,
    grid=True,
):
    """
    Animates the orbit of a two-dimensional dynamical system.

    Parameters:
        system: object
            A dynamical system whose orbit consists of points (x, y).

        n_max: int
            Maximum number of orbit points to show.

        step: int, optional
            Number of new orbit points added per frame. Default is 1.

        interval: int, optional
            Time between frames in milliseconds. Default is 100.

        title: str, optional
            Title of the animation. If None, a default title is used.

        xlim: tuple of float, optional
            Limits of the x-axis. Default is (0, 1).

        ylim: tuple of float, optional
            Limits of the y-axis. Default is (0, 1).

        s: float, optional
            Marker size. Default is 8.

        label_points: bool, optional
            Whether to annotate orbit points by their index. Default is False.

        label_limit: int, optional
            Maximum number of points to label. Default is 100.

        grid: bool, optional
            Whether to show a grid. Default is True.

    Returns:
        matplotlib.animation.FuncAnimation
    """

    if n_max <= 0:
        raise ValueError("n_max must be positive!")

    if step <= 0:
        raise ValueError("step must be positive!")

    orbit = list(system.orbit(n_max))
    x, y = zip(*orbit)

    frames = list(range(1, n_max + 1, step))

    if frames[-1] != n_max:
        frames.append(n_max)

    fig, ax = plt.subplots(figsize=(7, 7))

    scatter = ax.scatter([], [], s=s)

    annotations = []

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.grid(grid)

    if title is None:
        title = f"Orbit der {type(system).__name__}"

    ax.set_title(f"{title}: n=0")

    def init():
        scatter.set_offsets(np.empty((0, 2)))
        ax.set_title(f"{title}: n=0")
        return scatter

    def update(frame):
        nonlocal annotations

        n = frame
        points = list(zip(x[:n], y[:n]))
        scatter.set_offsets(points)

        for annotation in annotations:
            annotation.remove()

        annotations = []

        if label_points and n <= label_limit:
            for k, (xk, yk) in enumerate(points):
                annotations.append(
                    ax.annotate(
                        str(k),
                        (xk, yk),
                        textcoords="offset points",
                        xytext=(4, 4),
                        fontsize=6,
                    )
                )

        ax.set_title(f"{title}: n={n}")

        return (scatter, *annotations)

    animation = FuncAnimation(
        fig,
        update,
        frames=frames,
        init_func=init,
        interval=interval,
        blit=False,
        repeat=False,
    )

    plt.tight_layout()
    plt.show()

    return animation

def animate_orbit_torus(
    system,
    n_max,
    step=1,
    interval=50,
    title=None,
    R=2.0,
    r=0.6,
    surface_resolution=80,
    s=12,
    surface_alpha=0.25,
    grid=False,
    label_points=False,
    label_limit=100,
):
    """
    Animates an orbit on a 3D embedded torus.

    The system orbit is assumed to consist of points (u, v) in [0, 1)^2.
    These points are embedded into R^3 using the standard torus embedding.

    Parameters:
        system:
            Dynamical system whose orbit consists of points (u, v).

        n_max: int
            Maximum number of orbit points to show.

        step: int, optional
            Number of new orbit points added per frame.

        interval: int, optional
            Time between frames in milliseconds.

        title: str, optional
            Title of the animation.

        R: float, optional
            Major radius of the torus.

        r: float, optional
            Minor radius of the torus.

        surface_resolution: int, optional
            Resolution of the torus surface.

        s: float, optional
            Marker size for orbit points.

        surface_alpha: float, optional
            Transparency of the torus surface.

        grid: bool, optional
            Whether to show grid lines.

        show_line: bool, optional
            Whether to connect orbit points by a line.

        label_points: bool, optional
            Whether to label orbit points by their index.

        label_limit: int, optional
            Labels are shown only while n <= label_limit.

    Returns:
        matplotlib.animation.FuncAnimation
    """

    if n_max <= 0:
        raise ValueError("n_max must be positive!")

    if step <= 0:
        raise ValueError("step must be positive!")

    orbit = list(system.orbit(n_max))

    embedded_orbit = np.array(
        [torus_embedding(*point, R=R, r=r) for point in orbit],
        dtype=float,
    )

    u = np.linspace(0, 1, surface_resolution)
    v = np.linspace(0, 1, surface_resolution)

    U, V = np.meshgrid(u, v)

    Theta = 2 * np.pi * U
    Phi = 2 * np.pi * V

    X = (R + r * np.cos(Phi)) * np.cos(Theta)
    Y = (R + r * np.cos(Phi)) * np.sin(Theta)
    Z = r * np.sin(Phi)

    frames = range(1, n_max + 1, step)

    fig = plt.figure(figsize=(8, 7))
    ax = fig.add_subplot(111, projection="3d")

    ax.plot_surface(
        X,
        Y,
        Z,
        alpha=surface_alpha,
        linewidth=0,
        antialiased=True,
    )

    scatter = ax.scatter([], [], [], s=s, color = "red")
    annotations = []

    lim = R + r

    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-r, r)

    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.grid(grid)

    try:
        ax.set_box_aspect((1, 1, r / lim))
    except AttributeError:
        pass

    if title is None:
        title = f"Orbit auf dem Torus: {type(system).__name__}"

    ax.set_title(f"{title}: n=0")

    def init():
        scatter._offsets3d = (
            np.array([]),
            np.array([]),
            np.array([]),
        )
        
        ax.set_title(f"{title}: n=0")
        return scatter,

    def update(frame):
        nonlocal annotations

        n = frame
        points = embedded_orbit[:n]

        scatter._offsets3d = (
            points[:, 0],
            points[:, 1],
            points[:, 2],
        )

        for annotation in annotations:
            annotation.remove()

        annotations = []

        if label_points and n <= label_limit:
            for k, (xk, yk, zk) in enumerate(points):
                annotations.append(
                    ax.text(
                        xk,
                        yk,
                        zk,
                        str(k),
                        fontsize=6,
                    )
                )

        ax.set_title(f"{title}: n={n}")

        return scatter, *annotations

    animation = FuncAnimation(
        fig,
        update,
        frames=frames,
        init_func=init,
        interval=interval,
        blit=False,
        repeat=False,
    )

    plt.tight_layout()
    plt.show()

    return animation

#------------------------------------------------------

prompts = {
    "choose_system": (
        "\nChoose a system to plot:\n\n"
        "1: Bernoulli Shift\n"
        "2: Circle Rotation\n"
        "3: Torus Rotation\n"
        "4: Logistic Map\n"
        "5: Collatz Map\n"
        "6: Tent Map\n"
        "7: Baker Map\n\n"
        "Enter the number of the system you want to plot (1-7): "
    ),

    "animation": 
        ("\nDo you want an animation? Type y/n: "
    ),

    "bernoulli_observable": (
        "\nChoose an observable for the Bernoulli Shift:\n\n"
        "1: Sum of bits\n"
        "2: Integer value of the binary word\n"
        "3: Indicator for '101'\n"
        "4: Count of '101' in the binary word\n"
        "5: Parity of the number of 1s\n\n"
        "Enter the number of the observable you want to use (1-5): "
    ),

    "bernoulli_start": (
        "\nEnter a binary string consisting only of '0' and '1' "
        "of length 10 as a starting point: "
    ),

    "observable_1d": (
        "\nChoose an observable from the following list:\n\n"
        "1: f(x) = x\n"
        "2: f(x) = x**2\n"
        "3: f(x) = x**0.5\n"
        "4: f(x) = 3*x + x**3 - 6*x**70\n"
        "5: f(x) = sin(pi * x)\n"
        "6: f(x) = -log(x)\n"
        "7: f(x) = log(max(abs(4 - 8*x), 1e-15))\n"
        "8: f(x) = -4 * x * (1 - x)\n\n"
        "Enter the number of the observable you want to use (1-8): "
    ),

    "circle_parameter": (
        "\nParameter for Circle Rotation:\n\n"
        "1: α = sqrt(2)\n"
        "2: α = pi\n"
        "3: α = 0.213\n"
        "4: α = 0.1\n\n"
        "Enter the number of the parameter you want to use (1-4): "
    ),

    "logistic_parameter": (
        "\nEnter the parameter r in [0,4] you want to use for the system (default is 4.0).\n"
        "Suggestions: r from {0.5, 2.0, 3.5699, 4.0}: "
    ),

    "tent_parameter": (
        "\nEnter the parameter µ in [0,2] you want to use for the system.\n"
        "Suggestion: µ = 2 is chaotic: "
    ),

    "observable_2d_header": "\nChoose an observable:\n",

    "observable_2d_choice": "\nEnter the number of the observable you want to use (1-8): ",

    "torus_parameter": (
        "\nChoose parameters for the Torus Rotation:\n\n"
        "1: irrational / irrational, typically dense\n"
        "   initial point = (0.1, 0.2), alpha = (sqrt(2) % 1, sqrt(3) % 1)\n\n"
        "2: rational / rational, periodic\n"
        "   initial point = (0.1, 0.2), alpha = (2/11, 5/29)\n\n"
        "3: rational / rational, short periodic\n"
        "   initial point = (0.45, 0.51), alpha = (1/3, 1/2)\n\n"
        "4: irrational / rational, dense on finitely many circles\n"
        "   initial point = (0.1, 0.2), alpha = (sqrt(2) % 1, 1/5)\n\n"
        "5: golden ratio / sqrt(2), irrational\n"
        "   initial point = (0.25, 0.75), alpha = ((sqrt(5) - 1)/2, sqrt(2) % 1)\n\n"
        "6: rational / irrational\n"
        "   initial point = (0.25, 0.75), alpha = (5/7, e % 1)\n\n"
        "7: small irrational / small irrational\n"
        "   initial point = (0.25, 0.75), alpha = (pi/100, sqrt(7) / 100)\n\n"
        "Enter choice (1-7): "
    ),

    "baker_parameter": (
        "\nChoose parameter p for the Baker Map.\n"
        "The parameter must satisfy 0 < p < 1.\n"
        "Suggestion: p = 0.5\n\n"
        "Enter p [default: 0.5]: "
    ),

    "collatz_observable": (
        "\nChoose an observable from the following list:\n\n"
        "1: f(x) = sqrt(x)\n"
        "2: f(x) = log(x)\n"
        "3: f(x) = number of 1s in the binary expansion of x\n"
        "4: f(x) = x mod 2\n\n"
        "Enter the number of the observable you want to use (1-4): "
    ),

    "collatz_start": (
        "\nEnter a starting value between 1 and 100 for the Collatz iteration: "
    ),
}



