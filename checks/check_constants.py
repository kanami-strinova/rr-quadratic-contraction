"""Exact scalar certificates for Sections 3, 4, 7, 8 and 9.

Each polynomial below has degree at most two in the indicated variable.
The three Bernstein basis functions on [0,1] are (1-x)^2, 2x(1-x), x^2.
Their coefficients are recovered exactly from values at 0, 1/2 and 1.
Nonnegative coefficients certify the whole interval. All denominators
cleared in the proof are positive on the open step interval.
"""

from fractions import Fraction as F


def certify(label, polynomial):
    left, middle, right = (polynomial(x) for x in (F(0), F(1, 2), F(1)))
    center = 2 * middle - (left + right) / 2
    if min(left, center, right) < 0:
        raise AssertionError((label, left, center, right))


def main():
    # Section 3. Divide by lambda and put q=j/n. Substitute 1/n <= 1/2,
    # lambda <= 1 and the branch supremum of eta^2. beta=lambda/divisor.
    for r, divisor, L, eta_squared in [(2, 2, 5, 1), (4, 6, 9, 4)]:
        b = F(r, r - 1)

        def prefix_margin(q, r=r, d=divisor, L=L, bound=eta_squared):
            return 1 - bound * (1 - q) / d - (1 - q + r * (q + F(1, 2))) / L

        certify("prefix H", prefix_margin)
        if F(1, divisor) < (b + F(1, divisor)) / L:
            raise AssertionError("prefix D")

    # Section 4. On [1,2], (1-a)^2=4a and a=3-2 sqrt(2) <= 1/4.
    # Divide the margin by a and use the upper bound only in -4a lambda.
    a = F(3, 10)
    certify("epoch low", lambda x: (1 - a) ** 2 * (1 - a * x * (2 - x)) - a * x**2)
    certify("epoch high", lambda x: 4 - (1 + x) * (1 - x) - (1 + x) ** 2)

    # Section 7. alpha <= min(lambda, xi). Use n >= 2, w <= 1/2,
    # p <= xi/(4n), c*mu <= 1/12. Divide by lambda or xi/n as appropriate.
    certify("affine H", lambda q: F(1, 4) - (2 + q) / 12)
    if F(5, 24) + F(7, 24) > F(1, 2) or F(1, 6) < F(1, 12):
        raise AssertionError("affine D or contraction residual")

    # Sections 8-9. Bound w by (1-q)/2 and xi*eta^2 by lambda.
    def direct_cost(q):
        w = (1 - q) / 2
        return 16 * q + 4 * (1 + w) ** 2 + (1 + w)

    certify("direct noise", lambda q: 21 - direct_cost(q))
    # Compensated cost before summation is 4+(1+w)*lambda in units
    # of eta^4/lambda. The finite-population estimate adds at most 3/2.
    certify("compensated noise", lambda lam: 6 - (4 + F(3, 2) * lam))
    # alpha*lambda/eta^2 <= (2-eta)^2; set x=eta/2.
    certify("projected error", lambda x: 220 - 24 * 9 - (2 - 2 * x) ** 2)
    if 6 * F(3, 2) > 9 or 12 * direct_cost(F(1)) != 252:
        raise AssertionError("suffix coefficients")
    print("PASS: scalar margins on both step intervals and both suffix noise coefficients.")


if __name__ == "__main__":
    main()
