# Ergodic Theory Visualization Toolkit

This project is an interactive Python program for exploring discrete dynamical systems, orbits, observables, and ergodic averages. This was part of the authors final project in a Python course.

The program lets the user choose a dynamical system, select an observable, enter iteration indices, and visualize the corresponding time averages.

It is mainly intended as an experimental and educational tool for studying examples from ergodic theory and dynamical systems.

## Supported Systems

The program currently supports the following systems:

1. Bernoulli Shift
2. Circle Rotation
3. Torus Rotation
4. Logistic Map
5. Collatz Map
6. Tent Map
7. Baker Map

Each system comes with a list of suitable observables and plotting options.

## Main Features

* Interactive command-line menu
* Orbit generation
* Orbit segment computation
* Ergodic averages for user-selected iteration values
* Numerical integration of observables
* Comparison between time averages and space averages
* 1D plots for interval maps
* Scatter and line plots for the Bernoulli shift
* 3D surface plots for two-dimensional systems
* 3D torus visualization for torus rotations
* Orbit plots for Baker map and torus rotation

## Project Structure

```text
.
├── main.py              # Interactive entry point
├── erg_theory.py        # Core classes for dynamical systems and averages
├── example_systems.py   # Concrete dynamical systems
├── domains.py           # State-space helper classes
├── plots.py             # Plotting and input helper functions
└── README.md
```

## Installation

Create a virtual environment:

```bash
python -m venv erg_theory_proj
```

Activate it.

On Windows PowerShell:

```powershell
.\erg_theory_proj\Scripts\Activate.ps1
```

On Windows CMD:

```cmd
erg_theory_proj\Scripts\activate.bat
```

On macOS or Linux:

```bash
source erg_theory_proj/bin/activate
```

Install the required packages:

```bash
pip install numpy matplotlib scipy
```

## Running the Program

Run the interactive program with:

```bash
python main.py
```

You will be asked to choose a system:

```text
1: Bernoulli Shift
2: Circle Rotation
3: Torus Rotation
4: Logistic Map
5: Collatz Map
6: Tent Map
7: Baker Map
```

After choosing a system, the program asks for an observable and for iteration values.

For example, entering

```text
10 100 1000 10000
```

computes and plots the ergodic averages after 10, 100, 1000, and 10000 iterations.

## What Is an Ergodic Average?

For a dynamical system, an observable assigns a number to each state of the system.

The ergodic average is the average value of the observable along the orbit of a starting point.

In simple terms:

```text
ergodic average = average of f along the first n orbit points
```

If the system is ergodic, these time averages often converge to the space average of the observable.

This project visualizes that behavior numerically.

## Bernoulli Shift

The Bernoulli shift is implemented on binary words of length 10.

Example starting point:

```text
0100111100
```

Available observables include:

* sum of bits
* integer value of the binary word
* indicator for the pattern `101`
* number of occurrences of `101`
* parity of the number of ones

The program compares the time averages with the exact average over all binary words of length 10.

## Circle Rotation

The circle rotation is a rotation on the unit interval with wrap-around at 1.

The user can choose different rotation parameters, including rational and irrational examples.

Irrational rotations usually show convergence behavior that is typical for ergodic systems.

## Logistic Map

The logistic map is a classical nonlinear map on the unit interval.

The program allows the user to choose the parameter `r`.

For the parameter value `r = 4`, the program compares time averages with the integral against the known invariant density.

## Tent Map

The tent map is another map on the unit interval.

For the parameter value `µ = 2`, the system is chaotic and gives a useful example for visualizing convergence of ergodic averages.

## Torus Rotation

The torus rotation is a two-dimensional rotation on the unit square, interpreted as a torus.

The program visualizes the orbit on a three-dimensional torus.

It supports examples with:

* irrational rotation vectors
* rational rotation vectors
* mixed rational and irrational rotation vectors

This makes it possible to compare dense orbits, periodic orbits, and non-ergodic behavior.

## Baker Map

The Baker map is a two-dimensional map on the unit square.

The program provides:

* orbit plots in the unit square
* 3D surface plots of ergodic averages
* numerical comparison with the space average of the observable

The map has a parameter `p` that determines how the square is cut and stretched.

## Collatz Map

The Collatz map is implemented on the positive integers.

The program computes time averages along Collatz orbits and compares them with the expected average over the cycle `1 -> 4 -> 2 -> 1`, assuming the Collatz conjecture holds for the tested starting values.

Available observables include:

* square root
* logarithm
* number of ones in the binary expansion
* parity

## Important Notes

Some computations may take a long time.

Large iteration values such as

```text
100000
```

combined with many grid points can produce millions of orbit steps.

For quick tests, use smaller values such as:

```text
10 100 1000
```

For two-dimensional systems, reducing the grid size can also improve performance.

## Numerical Limitations

This program is intended for visualization and experimentation.

Some limitations are:

* Floating-point arithmetic can create numerical artifacts.
* Chaotic maps may behave differently after many iterations because of finite precision.
* The Bernoulli shift uses finite binary words of length 10.
* Very large iteration values can be slow.
* Randomness is used in some systems and plots.

## Possible Extensions

Possible future improvements include:

* saving plots automatically
* command-line arguments instead of interactive input
* additional observables
* more dynamical systems
* weighted ergodic averages
* eigenfunction experiments for circle rotations
* Julia and Mandelbrot dynamics
* unit tests
* reproducible random seeds
* improved separation between computation and plotting

## License

This project was created for educational and experimental purposes.

## Author

This Readme was created by ChatGPT 5.5 and adjusted by the projects author Tobias Habacker