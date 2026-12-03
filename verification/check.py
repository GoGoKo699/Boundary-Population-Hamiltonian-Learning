"""Verify boundary reconstruction with rational arithmetic and no dependencies."""

from collections import Counter
from fractions import Fraction
from math import comb
from random import Random


def chain_moments(diagonal, hopping, order, detuning=0):
    """Compute endpoint moments by successive tridiagonal matrix-vector products."""
    diagonal = [diagonal[0] + detuning, *diagonal[1:]]
    state = [Fraction(1)] + [Fraction(0)] * (len(diagonal) - 1)
    moments = [state[0]]
    for _ in range(order):
        next_state = [energy * value for energy, value in zip(diagonal, state)]
        for site, coupling in enumerate(hopping):
            next_state[site] += coupling * state[site + 1]
            next_state[site + 1] += coupling * state[site]
        state = next_state
        moments.append(state[0])
    return moments


def even_return_derivative(moments, order):
    """Differentiate the product of the two conjugate survival amplitudes."""
    return (-1) ** (order // 2) * sum(
        (-1) ** index * comb(order, index) * moments[index] * moments[order - index]
        for index in range(order + 1)
    )


def return_derivatives(moments):
    return {
        degree: even_return_derivative(moments, degree)
        for degree in range(2, len(moments), 2)
    }


def shifted_moments(moments, detuning, order):
    """Compute the coefficients of M(z) / (1 - detuning * z * M(z))."""
    shifted = []
    for degree in range(order + 1):
        convolution = sum(
            moments[index] * shifted[degree - 1 - index] for index in range(degree)
        )
        shifted.append(moments[degree] + detuning * convolution)
    return shifted


def recover_moments(plain, biased, detuning, size):
    """Recover centered moments from even derivatives through order 2*size."""
    moments = [Fraction(1), Fraction(0)]
    for index in range(1, size):
        degree = 2 * index
        sign = (-1) ** index
        moments.append(Fraction(0))
        baseline = even_return_derivative(moments, degree)
        moments[-1] = (plain[degree] - baseline) / (2 * sign)

        trial = moments + [Fraction(0), Fraction(0)]
        shifted_trial = shifted_moments(trial, detuning, degree + 2)
        baseline = (
            even_return_derivative(shifted_trial, degree + 2)
            - even_return_derivative(trial, degree + 2)
        )
        contrast = biased[degree + 2] - plain[degree + 2]
        moments.append((contrast - baseline) / (4 * index * sign * detuning))
    return moments


def polynomial_inner_product(left, right, moments, power=0):
    return sum(
        left_coefficient * right_coefficient * moments[i + j + power]
        for i, left_coefficient in enumerate(left)
        for j, right_coefficient in enumerate(right)
    )


def jacobi_parameters(moments, size):
    """Recover energies and squared positive hoppings via monic polynomials."""
    previous_polynomial = []
    polynomial = [Fraction(1)]
    previous_norm = None
    diagonal = []
    hopping_squared = []

    for site in range(size):
        norm = polynomial_inner_product(polynomial, polynomial, moments)
        assert norm > 0
        energy = polynomial_inner_product(polynomial, polynomial, moments, power=1) / norm
        diagonal.append(energy)
        coupling_squared = norm / previous_norm if site > 0 else Fraction(0)
        if site > 0:
            hopping_squared.append(coupling_squared)

        if site + 1 < size:
            next_polynomial = [Fraction(0), *polynomial]
            for index, coefficient in enumerate(polynomial):
                next_polynomial[index] -= energy * coefficient
            for index, coefficient in enumerate(previous_polynomial):
                next_polynomial[index] -= coupling_squared * coefficient
            previous_polynomial, polynomial = polynomial, next_polynomial
            previous_norm = norm
    return diagonal, hopping_squared


def centered_spectrum(energies, weights):
    centroid = sum(energy * weight for energy, weight in zip(energies, weights))
    return tuple(energy - centroid for energy in energies)


def spectral_moments(energies, weights, order):
    return [
        sum(weight * energy**degree for energy, weight in zip(energies, weights))
        for degree in range(order + 1)
    ]


def check_chain_reconstruction():
    generator = Random(184)
    tests = 0
    for size in range(2, 13):
        for detuning in (Fraction(-7, 3), Fraction(1, 200), Fraction(5, 2)):
            for _ in range(8):
                diagonal = [Fraction(0)] + [
                    Fraction(generator.randrange(-9, 10), 5) for _ in range(size - 1)
                ]
                hopping = [Fraction(generator.randrange(1, 10), 7) for _ in range(size - 1)]
                moments = chain_moments(diagonal, hopping, 2 * size)
                biased = chain_moments(diagonal, hopping, 2 * size, detuning)
                assert biased == shifted_moments(moments, detuning, 2 * size)
                recovered = recover_moments(
                    return_derivatives(moments), return_derivatives(biased), detuning, size
                )
                assert recovered == moments[:-1]
                assert jacobi_parameters(recovered, size) == (
                    diagonal, [coupling**2 for coupling in hopping]
                )
                tests += 1
    print(f"{tests} exact reconstructions of relative site energies and squared hoppings")


def check_homometric_chains():
    first = (0, 1, 4, 10, 12, 17)
    second = (0, 1, 8, 11, 13, 17)
    weights = [Fraction(1, 6)] * 6
    first = centered_spectrum(first, weights)
    second = centered_spectrum(second, weights)
    first_gaps = Counter(a - b for a in first for b in first)
    second_gaps = Counter(a - b for a in second for b in second)
    assert first_gaps == second_gaps
    assert first != second and first != tuple(-energy for energy in reversed(second))

    moments_a = spectral_moments(first, weights, 12)
    moments_b = spectral_moments(second, weights, 12)
    assert return_derivatives(moments_a) == return_derivatives(moments_b)
    chain_a = jacobi_parameters(moments_a, 6)
    chain_b = jacobi_parameters(moments_b, 6)
    assert chain_a != chain_b

    shifted_a = return_derivatives(shifted_moments(moments_a, Fraction(1), 12))
    shifted_b = return_derivatives(shifted_moments(moments_b, Fraction(1), 12))
    assert shifted_a[2] == shifted_b[2]
    assert shifted_a[4] - shifted_b[4] == -360
    print("Bloom's six-site chains have equal unbiased traces and distinct order-four contrast")


def check_subcritical_bias():
    bound = Fraction(1)
    tests = 0
    for size in range(2, 13):
        for detuning in (Fraction(-99, 100), Fraction(0), Fraction(99, 100)):
            # After the bias, the two centered matrices differ by spectral reflection.
            slack = bound - abs(detuning)
            coupling = slack / 4
            field = slack / 5
            positive_tail = [Fraction(0)] * (size - 2) + [field]
            reflected_tail = [-energy for energy in positive_tail]
            diagonal_a = [Fraction(0), *(energy + detuning for energy in positive_tail)]
            diagonal_b = [Fraction(0), *(energy + detuning for energy in reflected_tail)]
            hopping = [coupling] * (size - 1)
            assert diagonal_a != diagonal_b
            for diagonal in (diagonal_a, diagonal_b):
                row_bounds = [
                    abs(energy) + (hop_left + hop_right)
                    for energy, hop_left, hop_right in zip(
                        diagonal, [0, *hopping], [*hopping, 0]
                    )
                ]
                assert max(row_bounds) < bound
            derivatives_a = return_derivatives(
                chain_moments(diagonal_a, hopping, 2 * size, detuning)
            )
            derivatives_b = return_derivatives(
                chain_moments(diagonal_b, hopping, 2 * size, detuning)
            )
            assert derivatives_a == derivatives_b
            tests += 1
    print(f"{tests} bounded subcritical indistinguishability fixtures")


def tail_resolvent_and_slope(diagonal, hopping_squared, energy):
    """Compute the tail's endpoint resolvent and minus its energy derivative."""
    denominator = energy - diagonal[-1]
    assert denominator > 0
    resolvent = 1 / denominator
    slope_magnitude = resolvent**2
    for site in range(len(diagonal) - 2, 0, -1):
        coupling_squared = hopping_squared[site]
        denominator = energy - diagonal[site] - coupling_squared * resolvent
        assert denominator > 0
        resolvent = 1 / denominator
        slope_magnitude = resolvent**2 * (1 + coupling_squared * slope_magnitude)
    return resolvent, slope_magnitude


def certify_dominant_atom(diagonal, hopping_squared, bound):
    """Certify w > 1/2 at +B by rational bracketing of the outlier."""
    low = bound
    high = 2 * bound + 1
    for _ in range(80):
        energy = (low + high) / 2
        resolvent, slope_magnitude = tail_resolvent_and_slope(
            diagonal, hopping_squared, energy
        )
        schur_complement = energy - bound - hopping_squared[0] * resolvent
        if schur_complement <= 0:
            # At or below the root, the slope bound controls the slope at the root.
            if hopping_squared[0] * slope_magnitude < 1:
                return
            low = energy
        else:
            high = energy
    raise AssertionError("Could not certify outlier dominance within the rational bracket")


def check_threshold():
    generator = Random(470)
    tests = 0
    for size in range(2, 13):
        for _ in range(4):
            atoms = sorted(generator.sample(range(-31, 31), size))
            raw_weights = [generator.randrange(1, 12) for _ in atoms]
            weights = [Fraction(weight, sum(raw_weights)) for weight in raw_weights]
            energies = centered_spectrum(atoms, weights)
            bound = max(map(abs, energies))
            moments = spectral_moments(energies, weights, 2 * size - 1)
            diagonal, hopping_squared = jacobi_parameters(moments, size)
            # Alternating onsite signs gauge -H back to positive hoppings.
            certify_dominant_atom(diagonal, hopping_squared, bound)
            certify_dominant_atom([-energy for energy in diagonal], hopping_squared, bound)
            tests += 2
    print(f"{tests} rational outlier-weight certificates at detunings +B or -B")


def check_distal_contrast():
    detuning = Fraction(7, 11)
    field = Fraction(2, 5)
    hopping = Fraction(3, 4)
    for size in range(2, 13):
        shared = [Fraction(0)] * (size - 1)
        hops = [hopping] * (size - 1)
        upper = chain_moments(shared + [field], hops, 2 * size, detuning)
        lower = chain_moments(shared + [-field], hops, 2 * size, detuning)
        observed = return_derivatives(upper)
        reference = return_derivatives(lower)
        for degree in range(2, 2 * size, 2):
            assert observed[degree] == reference[degree]
        expected = 8 * (size - 1) * (-1) ** (size - 1) * detuning * field
        assert observed[2 * size] - reference[2 * size] == expected * hopping ** (2 * size - 2)
    print("Exact distal contrast starts at derivative order 2n for n=2 through 12")


if __name__ == "__main__":
    check_chain_reconstruction()
    check_homometric_chains()
    check_subcritical_bias()
    check_threshold()
    check_distal_contrast()
