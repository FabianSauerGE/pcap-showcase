# 1. Standardbibliothek
import math
import random

# 2. Lokale Module
from example_systems import CircleRotation, TorusRotation, LeftShift, BakerMap, TentMap, LogisticMap, CollatzMap
from plots import (
    plot_bernoulli_shift,
    plot_collatz,
    plot_ergodic_averages_1d,
    plot_baker,
    plot_TorusRotation,
    get_indices,
    animate_ergodic_averages,
    animate_ergodic_averages_2d_surface,
    animate_orbit_baker,
    animate_orbit_torus,
    integral,
    prompts,
)

def main():
    s =""
    while s not in {"1", "2", "3", "4", "5", "6", "7"}:
        s = input(prompts["choose_system"])
    if s != "1":
        animation=""
        while animation not in {"y","n","Y","N"}:
            animation = input(prompts["animation"])
    match s:
        case "1":
            t=""
            while t not in {"1", "2", "3", "4", "5"}:
                t = input(prompts["bernoulli_observable"])

            fun = { "1": lambda x: sum(int(c) for c in x),
                    "2": lambda x: int("".join(str(c) for c in x), 2),
                    "3": lambda x: 1.0 if "101" in "".join(str(c) for c in x) else 0.0,
                    "4": lambda x: sum("".join(str(c) for c in x)[i:i+3] == "101" for i in range(len(x) - 2)),
                    "5": lambda x: (-1) ** sum(int(c) for c in x)
            }

            b = ""
            while not (isinstance(b, str) and len(b) == 10 and set(b) <= {"0", "1"}):
                b = input(prompts["bernoulli_start"])

            print()
            indices = get_indices()
            observable = fun[t]
            system = LeftShift({"0","1"}, tuple(b))

            plot_bernoulli_shift(system, observable, indices)
            
        case "2" | "4" | "6":
            obs = 0
            while obs not in {1,2,3,4,5,6,7,8}:

                obs = int(input(prompts["observable_1d"]))


            fun = {"1": lambda x: x,
                   "2": lambda x: x**2,
                   "3": lambda x: x**0.5,
                   "4": lambda x: 3*x + x**3 - 6*x**70,
                   "5": lambda x: math.sin(math.pi * x),
                   "6": lambda x: -math.log(max(x, 1e-15)),
                   "7": lambda x: math.log(max(abs(4 - 8*x), 1e-15)),
                   "8": lambda x: -4 * x * (1 - x)
            }
            
            observable = fun[str(obs)]
                
            if s == "2":
                u = ""
                while u not in {"1", "2", "3", "4"}:
                    u = input(prompts["circle_parameter"])
                d = {"1": math.sqrt(2), "2": math.pi, "3": 0.213,"4": 0.1}
                system = CircleRotation(0.123, d[u])

            elif s == "4":
                r = -1
                while not 0 <= r <= 4:
                    raw = input(prompts["logistic_parameter"]).strip()
                    if raw == "":
                        r = 4.0
                    else:
                        try:
                            r = float(raw)
                            if not 0 <= r <= 4:
                                print("That was not a number between 0 and 4.")
                                pass
                        except ValueError as e:
                            print("That was not a valid number.", e, sep="\n")
                            pass
                system = LogisticMap(r, 0.5)

            elif s == "6":
                µ = -1
                while not 0 <= µ <= 2:
                    try:
                        µ = float(input(prompts["tent_parameter"]))
                    except ValueError as e:
                        print("That was not a number between 0 and 2.", e, sep="\n")
                system = TentMap( µ, 0.5)      

            print("")

            indices = get_indices()

            plot_ergodic_averages_1d(system, observable, indices)
            limit = integral(system, observable, dim = 1)
            if animation in {"y","Y"}:
                animate_ergodic_averages(system, observable, range(1,100000,1), limit, interval=100, xs=None, ylim=None, xlim=None, title=f"Ergodic average animation for the {type(system).__name__}")

        case "3" | "7":

            def sombrero(p):
                x, y = p
                r = math.sqrt((x - 0.5)**2 + (y - 0.5)**2)
                return 1 + math.sin(30 * r) / (30 * r) if r != 0 else 2.0

            fun = [lambda p: p[0] + p[1], lambda p: p[0] * p[1], lambda p: math.sin(math.pi * p[0]) * math.sin(math.pi * p[1]), lambda p: math.sin(2 * math.pi * p[0]) * math.cos(2 * math.pi * p[1]), lambda p: 1.0 if 0.25 <= p[0] <= 0.75 and 0.25 <= p[1] <= 0.75 else 0.0,
                lambda p: math.exp(-30 * ((p[0] - 0.5)**2 + (p[1] - 0.5)**2)), sombrero, lambda p: math.cos(2 * math.pi * 11 * p[0])]

            fun_names = ["x + y",  "x * y", "sin(pi*x) * sin(pi*y)", "sin(2*pi*x) * cos(2*pi*y)", "Indicator of [0.25, 0.75] x [0.25, 0.75]", "Gaussian bump exp(-30*((x-0.5)^2 + (y-0.5)^2))", "Sombrero function", "cos(2*pi*11*x)"]

            choice = ""
            while choice not in {str(i) for i in range(1, len(fun) + 1)}:
                print(prompts["observable_2d_header"])

                for i, name in enumerate(fun_names, start=1):
                    print(f"{i}: {name}")

                choice = input(prompts["observable_2d_choice".format(count=len(fun))])

            observable = fun[int(choice) - 1]
            print("")
            orbit_ind = get_indices(6, "Orbits")
            print("")
            mean_ind = get_indices(6, "Ergodic Means")

            if s == "3":

                configs = {
                    "1": ((0.1, 0.2), (math.sqrt(2) % 1, math.sqrt(3) % 1)),
                    "2": ((0.1, 0.2), (2 / 11, 5 / 29)),
                    "3": ((0.45, 0.51), (1 / 3, 1 / 2)),
                    "4": ((0.1, 0.2), (math.sqrt(2) % 1, 1 / 5)),
                    "5": ((0.25, 0.75), ((math.sqrt(5) - 1) / 2, math.sqrt(2) % 1)),
                    "6": ((0.25, 0.75), (5/7, math.e % 1)),
                    "7": ((0.25, 0.75), (math.pi/100, math.sqrt(7)/100 )),
                }

                choice = ""
                while choice not in configs:
                    choice = input(prompts["torus_parameter"]).strip()

                t, alpha = configs[choice]
                system = TorusRotation(t, alpha)

                plot_TorusRotation(system, observable, orbit_ind, mean_ind)
                limit = integral(system, observable, 2)
                if animation in {"y","Y"}:
                    animate_orbit_torus(system, n_max= 10000, step=1, interval=100, surface_resolution=80, s=12, surface_alpha=0.5, label_points=True, label_limit=200,)
                    animate_ergodic_averages_2d_surface(system, observable, list(range(1, 10001)), limit, title=f"Ergodische Mittel der {type(system).__name__}",xlim=(0, 1), ylim=(0, 1), zlim=None, resolution=60, interval=200, cmap="viridis")

            elif s == "7":

                p = None
                while p is None:
                    raw = input(prompts["baker_parameter"]).strip()
                    print("")
                    if raw == "":
                        p = 0.5
                    else:
                        try:
                            value = float(raw)
                            if 0 < value < 1:
                                p = value
                            else:
                                print("p must satisfy 0 < p < 1.")

                        except ValueError:
                            print("Please enter a valid number.")

                system = BakerMap((random.random(), random.random()), p)
                plot_baker(system, observable, orbit_ind, mean_ind)
                limit = integral(system, observable, 2)
                if animation in {"y","Y"}:
                    animate_orbit_baker(system, n_max = 10000, step=1 , interval=100 , title=None , xlim=(0, 1), ylim=(0, 1), s=8, label_points=True, label_limit=200, grid=True,)
                    animate_ergodic_averages_2d_surface(system, observable, list(range(1, 10001)), limit, title=f"Ergodic averages for the {type(system).__name__}", xlim=(0, 1), ylim=(0, 1), zlim=None, resolution=60, interval=200, cmap="viridis")
                
        case "5":
            
            fun = [lambda x: x**0.5, lambda x: math.log(x), lambda x: float(bin(x).count("1")), lambda x: x % 2]

            obs = 0
            while obs not in range(1,len(fun)+1):
                try:
                    obs = int(input(prompts["collatz_observable"]))
                except ValueError:
                    print(f"Please enter an integer between 1 and {len(fun)}.")
                    pass
            
            i = 0
            while i not in range(1,100):
                try:
                    i = int(input(prompts["collatz_start"]))
                except ValueError:
                    print("It has to be an integer between 1 and 100!")
                    pass
            
            print("")
            indices = get_indices()
            system = CollatzMap(i)
            observable = fun[obs - 1]
            plot_collatz(system, observable, indices)

            limit = sum(observable(i) for i in [1,2,4])/3
            animate_ergodic_averages(system, observable, range(1,100000,1), limit, interval=100, xs= list(range(1,101)), ylim=None, xlim=None, title=f"Ergodic average animation for the {type(system).__name__}")

    return None

main()