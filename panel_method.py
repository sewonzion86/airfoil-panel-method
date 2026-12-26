import argparse
import math
from collections import namedtuple

import numpy as np
from scipy.optimize import brentq

Solution = namedtuple("Solution", "z middle length tangent normal source vortex speed cp cl cd cm cl_from_circulation")


def naca4(code, points=201, closed=True):
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    x = (1 - np.cos(np.linspace(0, np.pi, points))) / 2
    half = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - (0.1036 if closed else 0.1015) * x ** 4)
    front = x < p
    with np.errstate(divide="ignore", invalid="ignore"):
        camber = np.where(front, m / p ** 2 * (2 * p * x - x ** 2) if p else 0, m / (1 - p) ** 2 * (1 - 2 * p + 2 * p * x - x ** 2))
        slope = np.where(front, 2 * m / p ** 2 * (p - x) if p else 0, 2 * m / (1 - p) ** 2 * (p - x))
    turn = np.arctan(slope)
    upper = np.c_[x - half * np.sin(turn), camber + half * np.cos(turn)]
    lower = np.c_[x + half * np.sin(turn), camber - half * np.cos(turn)]
    return np.vstack([lower[::-1], upper[1:]])


def influence(points, a, b, tangent):
    source = np.conj(tangent) / (2 * math.pi) * np.log((points[:, None] - a) / (points[:, None] - b))
    return source, -1j * source


def solve(contour, alpha, lifting=True):
    z = contour[:, 0] + 1j * contour[:, 1]
    a, b = z[:-1], z[1:]
    length = np.abs(b - a)
    tangent = (b - a) / length
    normal = 1j * tangent
    middle = (a + b) / 2
    n = len(middle)
    source, vortex = influence(middle, a, b, tangent)
    own = np.arange(n)
    source[own, own] = np.conj(normal / 2)
    vortex[own, own] = -np.conj(tangent / 2)
    stream = np.exp(1j * math.radians(alpha))
    along = lambda w, e: np.real(w * e[:, None])
    A = np.zeros((n + 1, n + 1))
    right = np.zeros(n + 1)
    A[:n, :n] = along(source, normal)
    A[:n, n] = along(vortex, normal).sum(axis=1)
    right[:n] = -np.real(np.conj(stream) * normal)
    if lifting:
        A[n, :n] = along(source, tangent)[[0, -1]].sum(axis=0)
        A[n, n] = along(vortex, tangent)[[0, -1]].sum()
        right[n] = -np.real(np.conj(stream) * tangent)[[0, -1]].sum()
    else:
        A[n, n] = 1
    strengths = np.linalg.solve(A, right)
    q, g = strengths[:n], strengths[n]
    speed = np.real(np.conj(stream) * tangent) + along(source, tangent) @ q + g * along(vortex, tangent).sum(axis=1)
    cp = 1 - speed ** 2
    force = -np.sum(cp * length * normal)
    arm = middle - 0.25
    moment = np.sum(-cp * length * np.imag(np.conj(arm) * normal))
    lift, drag = np.imag(force * np.conj(stream)), np.real(force * np.conj(stream))
    return Solution(z, middle, length, tangent, normal, q, g, speed, cp, lift, drag, -moment, -2 * g * length.sum())


def velocity(solution, points, alpha):
    a, b = solution.z[:-1], solution.z[1:]
    shape = np.shape(points)
    source, vortex = influence(np.ravel(points), a, b, solution.tangent)
    w = np.exp(-1j * math.radians(alpha)) + source @ solution.source + solution.vortex * vortex.sum(axis=1)
    return np.conj(w).reshape(shape)


def lift_curve(contour, angles=np.arange(-5, 11, 1.0)):
    cl = np.array([solve(contour, a).cl for a in angles])
    slope, offset = np.polyfit(np.radians(angles), cl, 1)
    return slope, -math.degrees(offset / slope)


def upper_surface(solution):
    s = np.concatenate([[0], np.cumsum(solution.length)])
    centre = (s[1:] + s[:-1]) / 2
    front = np.flatnonzero(np.diff(np.sign(solution.speed)))
    front = front[np.argmin(np.abs(front - len(centre) / 2))]
    ratio = solution.speed[front] / (solution.speed[front] - solution.speed[front + 1])
    start = centre[front] + ratio * (centre[front + 1] - centre[front])
    k = slice(front + 1, None)
    return np.r_[0, centre[k] - start], np.r_[0, np.abs(solution.speed[k])], np.r_[np.nan, solution.middle.real[k]]


def laminar_layer(s, u, x):
    integral = np.concatenate([[0], np.cumsum(np.diff(s) * (u[1:] ** 5 + u[:-1] ** 5) / 2)])
    gradient = np.gradient(u, s)
    with np.errstate(divide="ignore", invalid="ignore"):
        lam = 0.45 / u ** 6 * gradient * integral
        theta = np.sqrt(0.45 / u ** 6 * integral)
    lam[0], theta[0] = 0.075, 0
    past = np.flatnonzero(lam < -0.09)
    if len(past) == 0:
        return lam, theta, None
    i = past[0]
    part = (lam[i - 1] + 0.09) / (lam[i - 1] - lam[i])
    return lam, theta, x[i - 1] + part * (x[i] - x[i - 1])


def transition(s, u, x, theta, reynolds_number):
    rs = u * s * reynolds_number
    with np.errstate(divide="ignore", invalid="ignore"):
        limit = 1.174 * (1 + 22400 / rs) * rs ** 0.46
    reached = np.flatnonzero(u * theta * math.sqrt(reynolds_number) > limit)
    return x[reached[0]] if len(reached) else None


def critical_mach(cp_min, gamma=1.4):
    limit = lambda M: 2 / (gamma * M ** 2) * (((2 + (gamma - 1) * M ** 2) / (gamma + 1)) ** (gamma / (gamma - 1)) - 1)
    return brentq(lambda M: cp_min / math.sqrt(1 - M ** 2) - limit(M), 0.02, 0.99)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("section", nargs="?", default="2412")
    parser.add_argument("alpha", nargs="?", type=float, default=4.0)
    args = parser.parse_args()
    contour = naca4(args.section)
    r = solve(contour, args.alpha)
    slope, zero = lift_curve(contour)
    _, _, separation = laminar_layer(*upper_surface(r))
    print(f"NACA {args.section} at {args.alpha:g} deg, {len(r.cp)} panels")
    print(f"  lift coefficient      {r.cl:8.4f}   from the circulation {r.cl_from_circulation:.4f}")
    print(f"  moment coefficient    {r.cm:8.4f}   about the quarter chord")
    print(f"  lift slope            {slope:8.2f}   per radian, zero lift at {zero:.2f} deg")
    print(f"  lowest pressure       {r.cp.min():8.2f}   at x = {r.middle.real[r.cp.argmin()]:.2f}")
    print(f"  critical Mach number  {critical_mach(r.cp.min()):8.3f}")
    print("  laminar separation    " + (f"{separation:8.3f}   on the upper surface" if separation else "    none"))
