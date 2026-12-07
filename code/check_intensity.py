"""Evaluate the stationary intensity by an antiderivative and quadrature."""
from math import erf, exp, fsum, pi, sqrt


def primitive(age):
    y = sqrt(age)
    return age + (age + 0.5) * erf(y) + y * exp(-age) / sqrt(pi)


def integrand(y):
    # 4 Psi(y²) * 2y, including its removable singularity at zero.
    return 8 * (exp(-y*y) / sqrt(pi) + y * (1 + erf(y)))


def quadrature(start, stop, intervals=1024):
    low, high = sqrt(start), sqrt(stop)
    step = (high - low) / intervals
    middle = fsum((4 if j % 2 else 2) * integrand(low + j * step)
                  for j in range(1, intervals))
    return step * (integrand(low) + middle + integrand(high)) / 3


if __name__ == "__main__":
    print("start_age\tend_age\tmean_per_unit_length\tquadrature_abs_difference")
    for start, stop in [(0, 1/64), (1/64, 1/4), (1/4, 1), (1, 2), (4, 5), (16, 17)]:
        mean = 4 * (primitive(stop) - primitive(start))
        difference = abs(mean - quadrature(start, stop))
        assert difference < 1e-10
        print(f"{start:.6f}\t{stop:.6f}\t{mean:.12f}\t{difference:.3e}")
