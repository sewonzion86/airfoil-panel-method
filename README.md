# Airfoil panel method

[![tests](https://github.com/sewonzion86/airfoil-panel-method/actions/workflows/tests.yml/badge.svg)](https://github.com/sewonzion86/airfoil-panel-method/actions/workflows/tests.yml)

How much lift does a wing section make, and what happens when it gets very thick? This program calculates the flow around any NACA four-digit section from its shape alone. As an extreme case I used NACA 1098, a section that is 98% as thick as it is long.

**[Bend a wing in the browser and watch the pressure change](https://sewonzion86.github.io/#airfoil)**

![Flow around a normal and a very thick section](images/flow.png)

## A normal section and a teardrop

| | NACA 2412 | NACA 1098 |
|---|---:|---:|
| Lift per degree of angle | 0.120 | 0.205 |
| No lift at | −2.1° | −0.9° |
| Highest speed at 4°, compared with the free stream | 1.6 | 2.6 |
| Laminar flow separates at 4°, from the front | 34% | 30% |
| Speed of sound first reached at 4°, at Mach | 0.54 | 0.32 |

![Lift of both sections compared with thin-airfoil theory](images/lift.png)

Thin-airfoil theory knows nothing about thickness and gives both sections the same slope. For the normal section it is close. For the teardrop it misses almost half of the lift.

![Pressure around NACA 1098 at three angles](images/pressure.png)

A real NACA 1098 would not reach this lift. The air has to slow down so quickly behind the thickest point that a laminar layer leaves the surface at about 30% of the chord, at any angle between 0 and 8°:

![Speed at the surface and Thwaites parameter](images/boundary_layer.png)

## How I know that the program is right

| Test | Exact | This program |
|---|---:|---:|
| Highest suction on an ellipse, half as thick as long | −1.250 | −1.250 |
| Highest suction on a circle | −3.000 | −3.000 |
| Lift of a section 17% thick, at 5° | 1.139 | 1.135 |
| Lift of a section 52% thick with a 60° tail, at 5° | 1.129 | 1.128 |
| Drag of NACA 0012 without friction | 0 | 0.0001 |

The two sections with an exact lift come from a Kármán-Trefftz transformation of a circle.

## Run it

```bash
pip install -r requirements.txt
python panel_method.py 2412 4
python panel_method.py 1098 4
python -m pytest -q
```

```text
NACA 2412 at 4 deg, 400 panels
  lift coefficient        0.7399   from the circulation 0.7425
  moment coefficient     -0.0607   about the quarter chord
  lift slope                6.89   per radian, zero lift at -2.14 deg
  lowest pressure          -1.44   at x = 0.01
  critical Mach number     0.543
  laminar separation       0.336   on the upper surface
```

## Curves for SolidWorks and ANSYS

The same formula writes the outline as a curve file. In SolidWorks: Insert, Curve, Curve Through XYZ Points.

```bash
python export_curve.py 2412 400 naca-2412-400mm.sldcrv
python export_curve.py 2412 400 naca-2412.txt --ansys --closed
```

`curves/` has the three I drew wings and pylons with. A test makes them again and compares every point.

| Path | Content |
|---|---|
| `panel_method.py` | Section shape, Hess-Smith panels, laminar layer after Thwaites, transition after Michel, critical Mach number |
| `test_panel_method.py` | Checks against exact solutions and the report |
| `export_curve.py`, `curves/` | Outlines for SolidWorks and ANSYS DesignModeler |
| `make_charts.py` | The pictures on this page |
| `reports/naca-1098-report.pdf` | The study of NACA 1098 |

## Limits

- The flow has no friction. The program finds where a laminar layer would leave the surface, but not what happens afterwards. It cannot predict drag or stall.
- There is no measurement of NACA 1098 to compare with. It is what the formula gives, not a section that anyone has built.

---

Sewon Zion S, B.E. Aeronautical Engineering. More projects: [github.com/sewonzion86](https://github.com/sewonzion86)
