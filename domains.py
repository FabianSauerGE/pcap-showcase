from dataclasses import dataclass
import numbers

@dataclass
class Interval:
    """Represents the Interval [0, 1]."""
    left: float
    right: float
    include_left: bool = True
    include_right: bool = True

    def __contains__(self, x: float) -> bool:
        left_ok = x >= self.left if self.include_left else x > self.left
        right_ok = x <= self.right if self.include_right else x < self.right
        return left_ok and right_ok

@dataclass(frozen=True)
class UnitSquare:
    left_closed: bool = True
    right_closed: bool = True

    def __contains__(self, point):
        if not isinstance(point, tuple) or len(point) != 2:
            return False

        x, y = point

        if not isinstance(x, numbers.Real) or not isinstance(y, numbers.Real):
            return False

        lower = (0 <= x and 0 <= y) if self.left_closed else (0 < x and 0 < y)
        upper = (x <= 1 and y <= 1) if self.right_closed else (x < 1 and y < 1)

        return lower and upper

    def __repr__(self):
        left = "[" if self.left_closed else "("
        right = "]" if self.right_closed else ")"
        return f"{left}0, 1{right} x {left}0, 1{right}"

class PositiveIntegers:
    def __contains__(self, x):
        return isinstance(x, int) and x >= 1

