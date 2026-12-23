"""Check the real derivative and tensor identities of proof.md, (5)-(6).

Use 1D positions in multiples of pi/2. All complex arithmetic on integer
pairs is exact. Clear positive denominators before comparing the two sides.
"""

from itertools import product


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(a, x):
    return a*x[0], a*x[1]


def times(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def norm(x):
    return dot(x, x)


def packet(points, modes, particle, eta=1):
    phases = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    f, df = [], []
    for k in modes:
        values = [phases[k*x % 4] for x in points]
        f.append(tuple(map(sum, zip(*values))))
        df.append(times((0, k), values[particle]))

    # Use raw N_k. A common factor cancels in U. Write H = 2(R + eta n M).
    r = sum(map(norm, f))
    h = 2*(r + eta*len(modes)*len(points))
    dr = 2*sum(map(dot, f, df))
    # dU has numerator a and denominator H sqrt(H/2).
    a = [plus(scale(h, d), scale(-dr, v)) for v, d in zip(f, df)]
    squared = sum(map(norm, a))
    expected = h*h*sum(map(norm, df)) - (h-r)*dr*dr
    if squared != expected or sum(map(dot, f, a))*2 != (h-2*r)*dr:
        raise ArithmeticError("single packet")
    current = sum(x*t-y*s for (x, y), (s, t) in zip(f, a))
    return f, a, r, h, squared, current, sum(map(dot, f, a))


def check():
    count = 0
    nonzero = 0
    modes = [(1, 2), (-1, -2), (1, 3), (2, 3, 5)]
    for points in product(range(4), repeat=3):
        for j in range(len(points)):
            packs = [packet(points, m, j) for m in modes]
            for first, second in product(packs, repeat=2):
                f, a, r, h, aa, im, re = first
                g, b, s, l, bb, jm, je = second
                left = 0
                for x, u in zip(f, a):
                    for y, v in zip(g, b):
                        derivative = plus(scale(l, times(u, y)),
                                          scale(h, times(x, v)))
                        left += norm(derivative)
                mixed = 2*l*h*(im*jm + re*je)
                right = l*l*aa*s + h*h*bb*r + mixed
                if left != right:
                    raise ArithmeticError("two packets")
                nonzero += mixed != 0
                count += 1
    print("Packet derivative identities:", count)
    print("Cases with a nonzero mixed term:", nonzero)


if __name__ == "__main__":
    check()
