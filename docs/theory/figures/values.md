# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

Central differences with step h = 1e-4 unless the row says otherwise.

| Figure | Point | Value |
|---|---|---|
| sphere | R = 1.0, v = -1.00 | K = 1.000000029731 (1 / R^2 = 1.000000000000) |
| sphere | R = 2.5, v = -1.00 | K = 0.160000003283 (1 / R^2 = 0.160000000000) |
| step order | h = 1.000e-01 | error = 5.015e-03 |
| step order | h = 5.623e-02 | error = 1.583e-03 |
| step order | h = 3.162e-02 | error = 5.001e-04 |
| step order | h = 1.778e-02 | error = 1.581e-04 |
| step order | h = 1.000e-02 | error = 5.000e-05 |
| step order | h = 5.623e-03 | error = 1.581e-05 |
| step order | h = 3.162e-03 | error = 5.000e-06 |
| step order | h = 1.778e-03 | error = 1.581e-06 |
| step order | h = 1.000e-03 | error = 4.999e-07 |
| step order | h = 5.623e-04 | error = 1.572e-07 |
| step order | h = 3.162e-04 | error = 4.904e-08 |
| step order | h = 1.778e-04 | error = 1.225e-08 |
| step order | h = 1.000e-04 | error = 6.126e-09 |
| step order | h = 5.623e-05 | error = 4.186e-08 |
| step order | h = 3.162e-05 | error = 1.174e-07 |
| step order | h = 1.778e-05 | error = 2.138e-07 |
| step order | h = 1.000e-05 | error = 8.940e-07 |
| step order | h = 5.623e-06 | error = 7.347e-06 |
| step order | h = 3.162e-06 | error = 2.442e-06 |
| step order | h = 1.778e-06 | error = 1.225e-04 |
| step order | h = 1.000e-06 | error = 1.660e-04 |
| torus | R = 2.0, r = 1.0, v = 0.0000 | K = 0.333333331504 (closed form 0.333333333333) |
| torus | R = 2.0, r = 1.0, v = 1.5708 | K = -0.000000000000 (closed form 0.000000000000) |
| torus | R = 2.0, r = 1.0, v = 3.1416 | K = -0.999999994508 (closed form -1.000000000000) |
| torus | R = 3.0, r = 0.5, v = 0.0000 | K = 0.571428611795 (closed form 0.571428571429) |
| torus | R = 3.0, r = 0.5, v = 1.5708 | K = -0.000000000000 (closed form 0.000000000000) |
| torus | R = 3.0, r = 0.5, v = 3.1416 | K = -0.800000080871 (closed form -0.800000000000) |
| saddle | x = y = 0.0000 | K = -1.000000000000 (closed form -1.000000000000) |
| saddle | x = y = 0.3536 | K = -0.639999999771 (closed form -0.640000000000) |
| saddle | x = y = 0.7071 | K = -0.250000000431 (closed form -0.250000000000) |
| saddle | x = y = 1.4142 | K = -0.040000000402 (closed form -0.040000000000) |
| invariance | rho = 0.3, theta = 1 | K polar = -0.841679987983, K graph = -0.841679993549; G polar = 0.091403, G graph = 1.026273 |
| invariance | rho = 1.0, theta = 1 | K polar = -0.250000000090, K graph = -0.249999999737; G polar = 1.173178, G graph = 1.291927 |
| invariance | rho = 2.0, theta = 1 | K polar = -0.039999998228, K graph = -0.039999999958; G polar = 6.770851, G graph = 2.167706 |
| invariance | hemisphere graph, R = 1, (u, v) = (0.4, -0.5) | K = 1.000000007030 (1 / R^2 = 1) |
| geodesic sphere | 20 degrees, length 3 | largest latitude error 2.8e-11 |
| geodesic sphere | 40 degrees, length 3 | largest latitude error 9.1e-11 |
| geodesic sphere | 60 degrees, length 3 | largest latitude error 3.7e-10 |
| geodesic torus | c = 0.6, length 20 | smallest rho 1.0000, drift of c 8.6e-11 |
| geodesic torus | c = 1.5, length 20 | smallest rho 1.5000, drift of c 2.8e-11 |
| geodesic torus | c = 2.5, length 20 | smallest rho 2.5000, drift of c 2.4e-11 |
| euler | sphere, level 0 | V = 12, E = 30, F = 20, V - E + F = 2 |
| euler | sphere, level 4 | V = 2562, E = 7680, F = 5120, V - E + F = 2 |
| euler | disc, level 0 | V = 25, E = 56, F = 32, V - E + F = 1 |
| euler | disc, level 4 | V = 4225, E = 12416, F = 8192, V - E + F = 1 |
| euler | torus, level 0 | V = 48, E = 144, F = 96, V - E + F = 0 |
| euler | torus, level 4 | V = 12288, E = 36864, F = 24576, V - E + F = 0 |
| euler | double torus, level 0 | V = 93, E = 285, F = 190, V - E + F = -2 |
| euler | double torus, level 4 | V = 24318, E = 72960, F = 48640, V - E + F = -2 |
| gauss-bonnet | torus mesh, 96 by 48 cells | sum of the defects -1.2e-12; largest difference from the integral 0.0004 |
| gauss-bonnet | polar saddle, a = 2 | inside -0.433137, sides 1.584956, corners 5.131366, sum 6.283185315 (2 pi = 6.283185307) |
| holonomy | sphere, circles of latitude, 10 loops | largest difference 2.7e-09 |
| holonomy | torus, ellipses, 10 loops | largest difference 4.5e-10 |
| holonomy | saddle, circles, 10 loops | largest difference 6.7e-10 |
| hyperbolic | angles 50 deg | angle sum 2.617993878, area 0.523598776, sum of both - pi = 0.0e+00 |
| hyperbolic | angles 30 deg | angle sum 1.570796327, area 1.570796327, sum of both - pi = 8.9e-16 |
| hyperbolic | angles 10 deg | angle sum 0.523598776, area 2.617993878, sum of both - pi = 2.7e-15 |
| hyperbolic | angles pi/2, pi/3, pi/7 | angle sum 3.066792829, area 0.074799825, sum of both - pi = 8.9e-16 |
| hyperbolic | 150 random triangles | largest abs(angle sum + area - pi) 2.7e-15 |
