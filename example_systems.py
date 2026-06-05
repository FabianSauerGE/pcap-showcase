#1. Standardbibliothek
import math
import random
from itertools import product

#2. Eigene Module
from erg_theory import DynamicalSystem
from domains import Interval, UnitSquare, PositiveIntegers

class CircleRotation(DynamicalSystem):
    '''Implements the circle rotation on the unit interval [0, 1) with a given rotation number alpha.
       The transition is defined as T(x) = (x + alpha) mod 1. The point x0 is the initial point of the orbit.'''

    def __init__(self, x0, alpha):
        space = Interval(0, 1)
        if not x0 in space:
            raise ValueError("The point x0 must be in the interval [0, 1].")
        super().__init__(space, lambda x: (x + alpha) % 1, x0)

class TorusRotation(DynamicalSystem):
    '''Implements the torus rotation on the unit square [0, 1] x [0, 1] with a given rotation vector alpha.
       The transition is defined as T(x, y) = ((x + alpha[0]) mod 1, (y + alpha[1]) mod 1). The point t is the initial point of the orbit.'''

    def __init__(self, t: tuple, alpha: tuple):
        space = UnitSquare(left_closed=True, right_closed=True)
        if not t in space:
            raise ValueError("The point x0 must be in the unit square [0, 1]x[0, 1].")
        super().__init__(space, lambda p: ((p[0] + alpha[0]) % 1, (p[1] + alpha[1]) % 1), t)

class LeftShift(DynamicalSystem):
    '''Implements the left shift on the space of 10-tuples over a given alphabet.
       The transition randomly chooses a new symbol from the alphabet and appends it to the end of the tuple, while removing the first symbol.'''

    def __init__(self, alphabet: set, x0):
        space = list(product(alphabet, repeat=10))
        if not x0 in space:
            raise ValueError("The point x0 must be a 10-tuple consisting only of '0' and '1'.")
        choices = list(alphabet)
        super().__init__(space, lambda x: x[1:] + (random.choice(choices),), x0)

class BakerMap(DynamicalSystem):
    '''Implements the Baker Map on the unit square [0, 1] x [0, 1]. The transition is defined as follows: If the x-coordinate of the point is less than p, then the point is transformed to
       (x/p, p*y). Otherwise, it is transformed to ((x-p)/(1-p), p+(1-p)*y). The parameter p determines how the unit square is divided and stretched. The point t is the initial point of the orbit.'''

    def baker_perturbed(self, p):
        def h(point):
            result = ((point[0] / p, p * point[1]) if point[0] < p else ((point[0] - p) / (1 - p), p + (1 - p) * point[1]))
            for _ in range(random.getrandbits(7).bit_count() ):
                result = (math.nextafter(result[0], math.inf), math.nextafter(result[1], math.inf))
            return (min(result[0], 1.0), min(result[1], 1.0))       # Randomly decide how many times to perturb, maximum: 7 perturbations
        return h

    def __init__(self, t: tuple, p=0.5):
        space = UnitSquare(left_closed=True, right_closed=True)
        if not t in space:
            raise ValueError("The point x0 must be in the unit square [0, 1)x[0, 1).")
        if not (0 < p < 1):
            raise ValueError("The parameter p must be in the interval (0, 1).")

        super().__init__(space,  self.baker_perturbed(p) , t)


class TentMap(DynamicalSystem):
    '''Implements the Tent Map on the unit interval [0, 1]. The transition is defined as T(x) = µ*min(x, 1-x),
       where µ is a parameter that determines the height of the tent. The point x0 is the initial point of the orbit.'''

    def tent_perturbed(self, µ):
        def h(x):
            y = µ*x if x <= 0.5 else µ*(1-x)
            for _ in range(random.getrandbits(7).bit_count() ):  # Randomly decide how many times to perturb, maximum: 7 perturbations
                    y = math.nextafter(y, math.inf)
            return min(y,1.0)
        return h
    
    def __init__(self, µ=2.0, x0=0.5):
        if not (0 < µ <= 2):
            raise ValueError("The parameter µ must be in the interval (0, 2].")
        space = Interval(0, 1)
        if not x0 in space:
            raise ValueError("The point x0 must be in the interval [0, 1].")
        super().__init__(space, self.tent_perturbed(µ), x0)

class CollatzMap(DynamicalSystem):
    '''Implements the Collatz Map on the set of positive integers. The transition is defined as follows:
       If the integer k is even, then it is transformed to k/2. Otherwise, it is transformed to 3k+1.'''

    def __init__(self, x0):
        space = PositiveIntegers()
        if not x0 in space:
            raise ValueError("The point x0 must be a positive Integer.")
        super().__init__(PositiveIntegers(), lambda k: k//2 if k%2 == 0 else 3*k+1, x0)

class LogisticMap(DynamicalSystem):
    '''Implements the Logistic Map on the unit interval [0, 1]. The transition is defined as T(x) = r*x*(1-x),
       where r is a parameter that determines the growth rate of the population. The point x0 is the initial point of the orbit.'''

    def __init__(self, r=2, x0=0.5):
        if not (0 < r <= 4):
            raise ValueError("The parameter r must be in the interval (0, 4].")
        space = Interval(0, 1)
        if not x0 in space:
            raise ValueError("The point x0 must be in the interval [0, 1].")
        super().__init__(space, lambda x: r*x*(1-x), x0)