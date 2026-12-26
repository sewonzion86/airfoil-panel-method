import math
from pathlib import Path

import numpy as np
import pytest

from export_curve import curve, designmodeler, solidworks
from panel_method import critical_mach, laminar_layer, lift_curve, naca4, solve, upper_surface, velocity


def ellipse(ratio, points=401):
    a = np.linspace(0, -2 * math.pi, points)
    return np.c_[0.5 + 0.5 * np.cos(a), 0.5 * ratio * np.sin(a)]


def karman_trefftz(offset, edge_angle, points=401):
    radius = abs(1 - offset)
    tail = np.angle(1 - offset)
    a = tail + np.linspace(0, -2 * math.pi, points)
    circle = offset + radius * np.exp(1j * a)
    k = 2 - math.radians(edge_angle) / math.pi
    w = (circle[1:-1] - 1) / (circle[1:-1] + 1)
    w = np.r_[0, np.exp(k * np.log(w)), 0]
    z = k * (1 + w) / (1 - w)
    chord = z.real.max() - z.real.min()
    return np.c_[(z.real - z.real.min()) / chord, z.imag / chord], 8 * math.pi * radius / chord, -tail


@pytest.mark.parametrize("ratio", [0.2, 0.5, 1.0])
def test_ellipse_without_lift_against_the_exact_solution(ratio):
    r = solve(ellipse(ratio), 0, lifting=False)
    a = np.arctan2(r.middle.imag / ratio, r.middle.real - 0.5)
    exact = (1 + ratio) * np.abs(np.sin(a)) / np.sqrt(np.sin(a) ** 2 + ratio ** 2 * np.cos(a) ** 2)
    assert np.abs(np.abs(r.speed) - exact).max() < 0.012
    assert r.cp.min() == pytest.approx(1 - (1 + ratio) ** 2, abs=0.002)


@pytest.mark.parametrize("offset, edge_angle", [(-0.10 + 0.0j, 15), (-0.10 + 0.08j, 15), (-0.20 + 0.10j, 30), (-0.35 + 0.05j, 60)])
def test_karman_trefftz_section_against_the_exact_lift(offset, edge_angle):
    contour, factor, camber = karman_trefftz(offset, edge_angle)
    for alpha in (0.0, 5.0):
        exact = factor * math.sin(math.radians(alpha) + camber)
        assert solve(contour, alpha).cl == pytest.approx(exact, abs=0.01 * (0.3 + abs(exact)))


def test_symmetric_section_has_no_lift_and_no_drag():
    r = solve(naca4("0012"), 0)
    assert abs(r.cl) < 1e-10
    assert abs(r.cd) < 1e-3


def test_standard_sections_as_in_the_report():
    assert lift_curve(naca4("0012"))[0] == pytest.approx(6.90, abs=0.02)
    assert lift_curve(naca4("2412"))[1] == pytest.approx(-2.14, abs=0.01)
    assert solve(naca4("2412"), 0).cm == pytest.approx(-0.055, abs=0.001)


def test_camber_line_starts_at_the_leading_edge_for_p_equal_zero():
    c = naca4("1000", 101)
    x, y = c[100:, 0], c[100:, 1]
    assert y == pytest.approx(0.01 * (1 - x ** 2), abs=1e-12)


def test_naca_1098():
    contour = naca4("1098")
    slope, zero = lift_curve(contour)
    assert slope == pytest.approx(11.74, abs=0.02)
    assert zero == pytest.approx(-0.91, abs=0.01)
    assert [solve(contour, a).cp.min() for a in (0, 4, 8)] == pytest.approx([-4.70, -5.78, -6.91], abs=0.01)
    _, _, separation = laminar_layer(*upper_surface(solve(contour, 0)))
    assert separation == pytest.approx(0.31, abs=0.01)


def test_lift_from_pressure_equals_lift_from_circulation():
    for section in ("2412", "1098"):
        r = solve(naca4(section), 5)
        assert r.cl == pytest.approx(r.cl_from_circulation, rel=0.01)


def test_flow_far_away_is_undisturbed():
    r = solve(naca4("2412"), 3)
    v = velocity(r, np.array([200 + 100j]), 3)[0]
    assert v == pytest.approx(np.exp(1j * math.radians(3)), abs=2e-3)


def test_critical_mach_number():
    assert critical_mach(-4.67) == pytest.approx(0.349, abs=0.001)


@pytest.mark.parametrize("section, chord, points", [("2412", 400, 200), ("0012", 180, 150), ("4412", 220, 150)])
def test_exported_curves_are_those_used_in_the_cad_models(section, chord, points):
    stored = np.loadtxt(Path(__file__).parent / "curves" / f"naca-{section}-{chord}mm.sldcrv")
    made = curve(section, chord, points)
    assert np.abs(made - stored).max() < 1e-6
    assert np.array_equal(np.loadtxt(solidworks(made).splitlines()), np.round(made, 6) + 0.0)


def test_designmodeler_file_numbers_the_points():
    lines = designmodeler(curve("0012", 100, 50)).splitlines()
    assert len(lines) == 99
    assert [line.split()[:2] for line in (lines[0], lines[-1])] == [["1", "1"], ["1", "99"]]
