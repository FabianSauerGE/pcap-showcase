class DynamicalSystem:
    '''A class representing a discrete-time dynamical system defined by a state space, a transition function, and an initial point. The state space is a set of possible states of the system,
       the transition function describes how the system evolves from one state to another, and the initial point is the starting state of the system. The class provides methods to compute
       iterates of the transition function, generate orbits of the initial point, and compute ergodic averages of observables along the orbit.'''

    def __init__(self, state_space, transition, x0):
            self.__state_space = state_space
            self.__transition = transition 
            self.__point = x0
         
    def get_state_space(self):
        return self.__state_space
    
    def get_transition(self):
        return self.__transition
    
    def get_point(self):
        return self.__point

    def set_point(self, x):
        if x not in self.__state_space:
            raise ValueError(f"Point {x} is not in the state space {self.__state_space}.")
        self.__point = x

    def nth_iterate(self, n):
        '''Returns the n-th iterate of the transition function, i.e.,
           the function that maps a point x to the result of applying the transition function n times to x.'''
        def g(x):
            for _ in range(n):
                x = self.__transition(x)
            return x
        return g
    
    def orbit(self, end: int):
        '''Generates the orbit of the point for n=end iterations.'''
        value = self.__point
        for _ in range(end):
            yield value
            value = self.__transition(value)

    def orbit_segment(self, start: int, end: int):
        '''Generates the orbit of the point for n iterations, starting from the "start"-th iterate.
            Args:   start (int): The index of the first iterate to be included in the output (default: 0).
                    end (int): The index of the first iterate to be excluded from the output. Must be greater than or equal to start.'''

        if start < 0:
            raise ValueError("Variable start must be non-negative.")
        if end < start:
            raise ValueError("Variable end must be greater than or equal to start.")
        
        orb = self.orbit(end)
        for _ in range(start):
            next(orb)
        return orb

#At the moment, only the subclass ErgodicAverage is used. It will be used in future features!
class weightedErgodicAverage:
    '''A class representing a weighted ergodic average of an observable along the orbit of a point in a dynamical system. The class takes a dynamical system, an observable function,
       and a weight function as input. The erg_avg method computes the weighted ergodic average of the observable for a given number of iterations n. The weight function determines
       how much each term in the average contributes to the final result.'''

    def __init__(self, system, observable, weight):
        self.__system = system
        self.__observable = observable
        self.__weight = weight

    def get_observable(self):
        return self.__observable
    
    def get_system(self):
        return self.__system

    def erg_avg(self, n: int):
        obs = self.get_observable()
        system = self.get_system()
        def g(x):
            old = system.get_point()
            try:
                system.set_point(x)
                total = sum(obs(p) * self.__weight(i) for i, p in enumerate(system.orbit(n)))
                return total / n
            finally:
                system.set_point(old)

class ErgodicAverage(weightedErgodicAverage):
    '''A class representing the ergodic average of an observable along the orbit of a point in a dynamical system. The class inherits from the weightedErgodicAverage class and uses a
       weight function that assigns equal weight to each term in the average. The erg_avg method computes the ergodic average of the observable for a given number of iterations n.
       The erg_avgs method computes the ergodic averages for multiple indices at once, allowing for efficient computation of averages at different iteration counts.'''

    def __init__(self, system, observable):
        super().__init__(system, observable, lambda _: 1)
       
    def erg_avgs(self, n: int, prev_indices=None):
        
        if prev_indices is None:
            prev_indices = [n]
        else:
            prev_indices += [n]

        if any(k <= 0 for k in prev_indices):
            raise ValueError("Index list must contain positive integers")

        if any(a >= b for a, b in zip(prev_indices, prev_indices[1:])):
            raise ValueError("Index list must be strictly increasing")

        obs = self.get_observable()
        system = self.get_system()

        def averages(x):
            old_point = system.get_point()
            try:
                system.set_point(x)
                values = []
                total = 0.0
                for count, point in enumerate(system.orbit(n), start = 1):
                    total += obs(point)
                    if count in prev_indices:
                        values.append(total / count)
            except ValueError as v:
                print("Point is not in the state space! " + str(v))
            finally:
                system.set_point(old_point)
            
            return values

        return averages

    def erg_avg(self, n: int):
        """_summary_
        Returns the function A_nf = 1/n * (f + f ∘ 𝛗 + f ∘ + 𝛗^2... + f ∘ 𝛗^(n-1))
        Args:
            n (int): Determines the number of iterations to be taken into account for the average
        """
        avgs = self.erg_avgs(n)
        return lambda x: avgs(x)[-1]
    
    @staticmethod
    def get_ergodic_average(self, n):
        return self.erg_avg(n)


