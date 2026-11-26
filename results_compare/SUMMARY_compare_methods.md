# Velocity retrieval for the PS scenarios: global fit vs peeling vs single scattering (Claude, 25 Nov 2026)

Data: stage C Monte Carlo (Mie, exact kinematics). Global fit and peeling use the paraxial 3D EHF with the Mie phase function;
peeling has a smoothness (curvature) prior of 100 um/s per 80 um step. Single scattering: the same focused-beam model with
no scattering, fitted plane by plane (DLS-type). Error v_est - v_true in % of v_max (5 mm/s).

| µs (1/mm) | method | 0.1 mm | 0.3 mm | 0.5 mm | 1.0 mm | 1.5 mm | 1.9 mm |
|---|---|---|---|---|---|---|---|
| 1 | global fit | +0 | +0 | -0 | -0 | +0 | +0 |
| 1 | peeling | +0 | -0 | -0 | -0 | +1 | +0 |
| 1 | single scattering | +6 | +16 | +24 | +12 | +30 | +36 |
| 5 | global fit | -1 | -2 | -2 | +0 | -4 | +2 |
| 5 | peeling | -0 | -1 | -1 | +1 | -0 | +5 |
| 5 | single scattering | +42 | +205 | +345 | +1187 | +1881 | +3981 |
| 10 | global fit | -7 | -8 | -7 | -8 | +14 | +22 |
| 10 | peeling | -0 | -1 | +1 | -1 | +22 | +106 |
| 10 | single scattering | +124 | +536 | +1366 | +3361 | +3746 | +3981 |
