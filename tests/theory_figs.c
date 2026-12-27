/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * Everything plotted is computed by the models in src; nothing is drawn by hand. */
#include "../src/gauss_bonnet.h"
#include "../src/geodesic.h"
#include "../src/holonomy.h"
#include "../src/hyperbolic.h"
#include "../src/mesh.h"
#include "../src/surface.h"
#include "../src/svg.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define PI 3.14159265358979323846

static const double H = 1e-4;
static char dir[512];
static FILE *values;

static const char *path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

/* S01: K against latitude on spheres of radius 1 and 2.5, with the constants 1 / R^2. */
static int sphere_figure(void)
{
    enum { M = 27 };
    const double radii[2] = {1.0, 2.5};
    static double v[M], k[2][M], lv[2], lk[2][2];
    for (int r = 0; r < 2; r++) {
        Surface s = sphere(radii[r]);
        for (int i = 0; i < M; i++) {
            v[i] = -1.3 + 2.6 * i / (M - 1);
            k[r][i] = gaussian_curvature(&s, 0.7, v[i], H);
        }
        lk[r][0] = lk[r][1] = 1 / (radii[r] * radii[r]);
        fprintf(values, "| sphere | R = %.1f, v = %.2f | K = %.12f (1 / R^2 = %.12f) |\n", radii[r],
                v[3], k[r][3], lk[r][0]);
    }
    lv[0] = -1.3;
    lv[1] = 1.3;
    Series s[4] = {{"1 / R^2, R = 1", lv, lk[0], 2, "#555555", SVG_LINE},
                   {"K, R = 1", v, k[0], M, "#1f77b4", SVG_DOTS},
                   {"1 / R^2, R = 2.5", lv, lk[1], 2, "#999999", SVG_LINE},
                   {"K, R = 2.5", v, k[1], M, "#d62728", SVG_DOTS}};
    Chart c = {"Gaussian curvature of the sphere", "latitude v", "K", -1.4, 1.4, 0, 1.2, NULL, 0,
               7};
    return svg_plot(path("sphere.svg"), &c, s, 4);
}

/* S01: log10 |K - 1| against log10 h on the unit sphere at (0.3, 0.4), and a line of slope 2. */
static int step_order(void)
{
    enum { M = 21 };
    static double lh[M], le[M], sx[2], sy[2];
    Surface s = sphere(1.0);
    for (int i = 0; i < M; i++) {
        lh[i] = -1 - 5.0 * i / (M - 1);
        double h = pow(10, lh[i]), e = fabs(gaussian_curvature(&s, 0.3, 0.4, h) - 1);
        le[i] = log10(e);
        fprintf(values, "| step order | h = %.3e | error = %.3e |\n", h, e);
    }
    /* The slope-2 line through the point at h = 1e-2. */
    sx[0] = -3.5;
    sx[1] = -1;
    sy[0] = le[4] + 2 * (sx[0] - lh[4]);
    sy[1] = le[4] + 2 * (sx[1] - lh[4]);
    Series sr[2] = {{"slope 2", sx, sy, 2, "#555555", SVG_LINE},
                    {"error of K", lh, le, M, "#1f77b4", SVG_LINE_DOTS}};
    Chart c = {"Error of the computed curvature against the step", "log10 h", "log10 |K - 1|",
               -6, -1, 0, 0, NULL, 0, 5};
    return svg_plot(path("step-order.svg"), &c, sr, 2);
}

/* S02: K around the tube of two tori against the closed form. */
static int torus_figure(void)
{
    enum { M = 25, L = 241 };
    const double big[2] = {2.0, 3.0}, small[2] = {1.0, 0.5};
    static double v[M], k[2][M], lv[L], lk[2][L];
    for (int t = 0; t < 2; t++) {
        double R = big[t], r = small[t];
        Surface s = torus(R, r);
        for (int i = 0; i < M; i++) {
            v[i] = -PI + 2 * PI * i / (M - 1);
            k[t][i] = gaussian_curvature(&s, 0.0, v[i], H);
        }
        for (int i = 0; i < L; i++) {
            lv[i] = -PI + 2 * PI * i / (L - 1);
            lk[t][i] = cos(lv[i]) / (r * (R + r * cos(lv[i])));
        }
        const double at[3] = {0, PI / 2, PI};
        for (int j = 0; j < 3; j++) {
            fprintf(values, "| torus | R = %.1f, r = %.1f, v = %.4f | K = %.12f (closed form %.12f) |\n",
                    R, r, at[j], gaussian_curvature(&s, 0.0, at[j], H),
                    cos(at[j]) / (r * (R + r * cos(at[j]))));
        }
    }
    Series s[4] = {{"closed form, R = 2, r = 1", lv, lk[0], L, "#1f77b4", SVG_LINE},
                   {"computed, R = 2, r = 1", v, k[0], M, "#1f77b4", SVG_DOTS},
                   {"closed form, R = 3, r = 0.5", lv, lk[1], L, "#d62728", SVG_LINE},
                   {"computed, R = 3, r = 0.5", v, k[1], M, "#d62728", SVG_DOTS}};
    Chart c = {"Gaussian curvature of the torus", "angle v around the tube", "K", -PI, PI, -1.1,
               0.7, "v = pi/2: K = 0", PI / 2, 6};
    return svg_plot(path("torus.svg"), &c, s, 4);
}

/* S03: K of the saddle z = xy against the distance from the axis along three directions. */
static int saddle_figure(void)
{
    enum { M = 13, L = 201 };
    const double dirs[3] = {0.0, PI / 4, 2.0};
    const char *names[3] = {"computed, angle 0", "computed, angle pi/4", "computed, angle 2"};
    const char *colors[3] = {"#1f77b4", "#d62728", "#2ca02c"};
    static double rho[3][M], k[3][M], lr[L], lk[L];
    Surface s = saddle();
    for (int d = 0; d < 3; d++) {
        for (int i = 0; i < M; i++) {
            rho[d][i] = 2.4 * i / (M - 1) + 0.05 * d;
            k[d][i] = gaussian_curvature(&s, rho[d][i] * cos(dirs[d]), rho[d][i] * sin(dirs[d]), H);
        }
    }
    for (int i = 0; i < L; i++) {
        lr[i] = 2.6 * i / (L - 1);
        lk[i] = -1 / ((1 + lr[i] * lr[i]) * (1 + lr[i] * lr[i]));
    }
    const double at[4] = {0.0, 0.5, 1.0, 2.0};
    for (int j = 0; j < 4; j++) {
        double d = 1 + at[j] * at[j];
        fprintf(values, "| saddle | x = y = %.4f | K = %.12f (closed form %.12f) |\n",
                at[j] / sqrt(2.0), gaussian_curvature(&s, at[j] / sqrt(2.0), at[j] / sqrt(2.0), H),
                -1 / (d * d));
    }
    Series sr[4] = {{"-1 / (1 + rho^2)^2", lr, lk, L, "#555555", SVG_LINE},
                    {names[0], rho[0], k[0], M, colors[0], SVG_DOTS},
                    {names[1], rho[1], k[1], M, colors[1], SVG_DOTS},
                    {names[2], rho[2], k[2], M, colors[2], SVG_DOTS}};
    Chart c = {"Gaussian curvature of the saddle z = xy", "distance rho from the axis", "K", 0,
               2.6, -1.1, 0.1, NULL, 0, 6};
    return svg_plot(path("saddle.svg"), &c, sr, 4);
}

/* S04: G and K of the saddle along the ray theta = 1 in the graph and the polar parametrization. */
static int invariance(void)
{
    enum { M = 17, L = 121 };
    static double rho[M], gg[L], gp[L], kg[L], kp[M], lr[L];
    Surface graph = saddle(), polar = saddle_polar();
    const double th = 1.0;
    for (int i = 0; i < L; i++) {
        lr[i] = 0.2 + 1.8 * i / (L - 1);
        double x = lr[i] * cos(th), y = lr[i] * sin(th);
        gg[i] = fundamental_forms(&graph, x, y, H).G;
        gp[i] = fundamental_forms(&polar, lr[i], th, H).G;
        kg[i] = gaussian_curvature(&graph, x, y, H);
    }
    for (int i = 0; i < M; i++) {
        rho[i] = 0.2 + 1.8 * i / (M - 1);
        kp[i] = gaussian_curvature(&polar, rho[i], th, H);
    }
    const double at[3] = {0.3, 1.0, 2.0};
    for (int j = 0; j < 3; j++) {
        double x = at[j] * cos(th), y = at[j] * sin(th);
        fprintf(values,
                "| invariance | rho = %.1f, theta = 1 | K polar = %.12f, K graph = %.12f; G polar = %.6f, "
                "G graph = %.6f |\n",
                at[j], gaussian_curvature(&polar, at[j], th, H), gaussian_curvature(&graph, x, y, H),
                fundamental_forms(&polar, at[j], th, H).G, fundamental_forms(&graph, x, y, H).G);
    }
    Surface hemi = sphere_graph(1.0);
    fprintf(values, "| invariance | hemisphere graph, R = 1, (u, v) = (0.4, -0.5) | K = %.12f (1 / R^2 = 1) |\n",
            gaussian_curvature(&hemi, 0.4, -0.5, H));
    Series s[4] = {{"G, graph", lr, gg, L, "#2ca02c", SVG_LINE},
                   {"G, polar", lr, gp, L, "#9467bd", SVG_LINE},
                   {"K, graph", lr, kg, L, "#1f77b4", SVG_LINE},
                   {"K, polar", rho, kp, M, "#d62728", SVG_DOTS}};
    Chart c = {"Saddle along theta = 1: the forms change, K does not", "distance rho from the axis",
               "G and K", 0.2, 2.0, -1.2, 2.4, NULL, 0, 6};
    return svg_plot(path("invariance.svg"), &c, s, 4);
}

/* S05 and S06: geodesics of the sphere on their great circles, and three geodesics of a torus. */
static int geodesic_figures(void)
{
    enum { DOTS = 12, LINE = 121, LONG = 501 };
    const char *colors[3] = {"#1f77b4", "#d62728", "#2ca02c"};
    const char *names[3][2] = {{"great circle, 20 deg", "integrated, 20 deg"},
                               {"great circle, 40 deg", "integrated, 40 deg"},
                               {"great circle, 60 deg", "integrated, 60 deg"}};
    static double du[3][DOTS], dv[3][DOTS], lu[3][LINE], lv[3][LINE], time[LONG], tube[3][LONG];
    Series on_sphere[6], on_torus[4];
    Surface ball = sphere(1.0), ring = torus(2.0, 1.0);
    for (int a = 0; a < 3; a++) {
        double angle = (20 + 20 * a) * PI / 180, worst = 0;
        GeodesicState start = unit_direction(&ball, 0, 0, angle);
        for (int i = 0; i < DOTS; i++) {
            double t = 3.0 * i / (DOTS - 1);
            GeodesicState x = geodesic(&ball, start, t, 400);
            du[a][i] = x.u;
            dv[a][i] = x.v;
            double off = fabs(x.v - asin(sin(angle) * sin(t)));
            worst = off > worst ? off : worst;
        }
        for (int i = 0; i < LINE; i++) {
            double t = 3.0 * i / (LINE - 1);
            lu[a][i] = atan2(cos(angle) * sin(t), cos(t));
            lv[a][i] = asin(sin(angle) * sin(t));
        }
        fprintf(values, "| geodesic sphere | %d degrees, length 3 | largest latitude error %.1e |\n",
                20 + 20 * a, worst);
        on_sphere[2 * a] = (Series){names[a][0], lu[a], lv[a], LINE, colors[a], SVG_LINE};
        on_sphere[2 * a + 1] = (Series){names[a][1], du[a], dv[a], DOTS, colors[a], SVG_DOTS};
    }
    const double constants[3] = {0.6, 1.5, 2.5};
    const char *labels[3] = {"c = 0.6", "c = 1.5", "c = 2.5"};
    for (int a = 0; a < 3; a++) {
        GeodesicState x = unit_direction(&ring, 0, 0, acos(constants[a] / 3));
        double nearest = 3, drift = 0;
        for (int i = 0; i < LONG; i++) {
            time[i] = 0.04 * i;
            tube[a][i] = x.v;
            double rho = 2 + cos(x.v), off = fabs(rho * rho * x.du - constants[a]);
            nearest = rho < nearest ? rho : nearest;
            drift = off > drift ? off : drift;
            x = geodesic(&ring, x, 0.04, 4);
        }
        fprintf(values, "| geodesic torus | c = %.1f, length 20 | smallest rho %.4f, drift of c %.1e |\n",
                constants[a], nearest, drift);
        on_torus[a] = (Series){labels[a], time, tube[a], LONG, colors[a], SVG_LINE};
    }
    const double ends[2] = {0, 20}, inner[2] = {PI, PI};
    on_torus[3] = (Series){"inner equator v = pi", ends, inner, 2, "#888888", SVG_LINE};
    Chart cs = {"Geodesics of the unit sphere from (0, 0)", "longitude u", "latitude v", 0, 3.2, 0,
                1.2, NULL, 0, 4};
    Chart ct = {"Geodesics of the torus R = 2, r = 1", "length along the geodesic",
                "angle v around the tube", 0, 20, -2.5, 10, NULL, 0, 5};
    return svg_plot(path("geodesic-sphere.svg"), &cs, on_sphere, 6) |
           svg_plot(path("geodesic-torus.svg"), &ct, on_torus, 4);
}

/* S07: V - E + F of a sphere, a disc, a torus and a double torus after each refinement. */
static int euler_figure(void)
{
    enum { LEVELS = 5 };
    const char *names[4] = {"sphere", "disc", "torus", "double torus"};
    const char *colors[4] = {"#1f77b4", "#2ca02c", "#d62728", "#9467bd"};
    static double level[LEVELS], chi[4][LEVELS];
    Surface flat = saddle(), ring = torus(2.0, 1.0);
    Series s[4];
    Mesh m[4];
    if (mesh_sphere(&m[0], 0) != 0 || mesh_grid(&m[1], &flat, -1, 1, 4, 0, -1, 1, 4, 0) != 0 ||
        mesh_grid(&m[2], &ring, 0, 2 * PI, 8, 1, 0, 2 * PI, 6, 1) != 0 ||
        mesh_join(&m[3], &m[2], 0, &m[2], 40) != 0) {
        return -1;
    }
    for (int i = 0; i < 4; i++) {
        for (int k = 0; k < LEVELS; k++) {
            MeshCounts c = mesh_counts(&m[i]);
            Mesh finer;
            level[k] = k;
            chi[i][k] = c.vertices - c.edges + c.faces;
            if (k == 0 || k == LEVELS - 1) {
                fprintf(values, "| euler | %s, level %d | V = %d, E = %d, F = %d, V - E + F = %.0f |\n",
                        names[i], k, c.vertices, c.edges, c.faces, chi[i][k]);
            }
            if (mesh_refine(&finer, &m[i]) != 0) {
                return -1;
            }
            mesh_free(&m[i]);
            m[i] = finer;
        }
        mesh_free(&m[i]);
        s[i] = (Series){names[i], level, chi[i], LEVELS, colors[i], SVG_LINE_DOTS};
    }
    Chart c = {"Euler characteristic at every refinement", "number of refinements", "V - E + F", -1, 5,
               -3, 3, NULL, 0, 6};
    return svg_plot(path("euler-characteristic.svg"), &c, s, 4);
}

/* S08 and S09: the curvature of a torus accumulated around the tube, and the three terms for polar
 * rectangles on the saddle. */
static int gauss_bonnet_figures(void)
{
    enum { NU = 96, NV = 48, LINE = 121, SIZES = 25 };
    static double defect[NU * NV], v[NV], sum[NV], lv[LINE], exact[LINE];
    static double a[SIZES], term[4][SIZES];
    Surface ring = torus(2.0, 1.0), polar = saddle_polar();
    Mesh m;
    if (mesh_grid(&m, &ring, 0, 2 * PI, NU, 1, -PI, PI, NV, 1) != 0) {
        return -1;
    }
    double total = angle_defects(&m, defect), so_far = 0, first = 0, worst = 0;
    for (int j = 0; j < NV; j++) {
        double row = 0;
        for (int i = 0; i < NU; i++) {
            row += defect[j * NU + i];
        }
        first = j == 0 ? row : first;
        so_far += row;
        /* The row at v_j stands for the strip half a cell to both sides. */
        v[j] = -PI + 2 * PI * (j + 0.5) / NV;
        sum[j] = so_far - first / 2;
        worst = fmax(worst, fabs(sum[j] - 2 * PI * sin(v[j])));
    }
    mesh_free(&m);
    for (int i = 0; i < LINE; i++) {
        lv[i] = -PI + 2 * PI * i / (LINE - 1);
        exact[i] = 2 * PI * sin(lv[i]);
    }
    fprintf(values, "| gauss-bonnet | torus mesh, %d by %d cells | sum of the defects %.1e; largest "
                    "difference from the integral %.4f |\n", NU, NV, total, worst);
    for (int i = 0; i < SIZES; i++) {
        a[i] = 0.5 + 1.5 * i / (SIZES - 1);
        term[0][i] = region_curvature(&polar, 0.4, a[i], 0.2, 1.1, 8);
        term[1][i] = boundary_curvature(&polar, 0.4, a[i], 0.2, 1.1, 8);
        term[2][i] = corner_turning(&polar, 0.4, a[i], 0.2, 1.1);
        term[3][i] = term[0][i] + term[1][i] + term[2][i];
    }
    int last = SIZES - 1;
    fprintf(values, "| gauss-bonnet | polar saddle, a = 2 | inside %.6f, sides %.6f, corners %.6f, sum "
                    "%.9f (2 pi = %.9f) |\n", term[0][last], term[1][last], term[2][last],
            term[3][last], 2 * PI);
    Series st[2] = {{"integral of K dA", lv, exact, LINE, "#d62728", SVG_LINE},
                    {"sum of the angle defects", v, sum, NV, "#1f77b4", SVG_DOTS}};
    Chart ct = {"Curvature of the torus between -pi and v", "angle v around the tube",
                "accumulated curvature", -PI, PI, -8, 8, NULL, 0, 8};
    Series sr[4] = {{"curvature inside", a, term[0], SIZES, "#1f77b4", SVG_LINE},
                    {"geodesic curvature of the sides", a, term[1], SIZES, "#2ca02c", SVG_LINE},
                    {"turning at the corners", a, term[2], SIZES, "#ff7f0e", SVG_LINE},
                    {"sum of the three", a, term[3], SIZES, "#d62728", SVG_LINE_DOTS}};
    Chart cr = {"Gauss-Bonnet on polar rectangles of the saddle", "outer radius a",
                "contribution", 0.4, 2.0, -2, 8, NULL, 0, 5};
    return svg_plot(path("gauss-bonnet-torus.svg"), &ct, st, 2) |
           svg_plot(path("gauss-bonnet-saddle.svg"), &cr, sr, 4);
}

/* An ellipse in the plane of the parameters: {u, v, half axis in u, half axis in v}. */
static GeodesicState ellipse_at(const void *data, double t)
{
    const double *e = data;
    double c = cos(2 * PI * t), s = sin(2 * PI * t);
    GeodesicState x = {e[0] + e[2] * c, e[1] + e[3] * s, -2 * PI * e[2] * s, 2 * PI * e[3] * c};
    return x;
}

/* The circle of latitude *data. */
static GeodesicState latitude_at(const void *data, double t)
{
    GeodesicState x = {2 * PI * t, *(const double *)data, 2 * PI, 0};
    return x;
}

/* S10: the rotation around loops on three surfaces against the curvature inside. */
static int holonomy_figure(void)
{
    enum { M = 10, N = 64 };
    static double inside[3][M], turn[3][M];
    const TangentVector w = {0.6, 0.3};
    const char *names[3] = {"sphere, circles of latitude", "torus, ellipses", "saddle, circles"};
    const char *colors[3] = {"#1f77b4", "#d62728", "#2ca02c"};
    Surface s[3] = {sphere(1.0), torus(2.0, 1.0), saddle()};
    Series sr[4];
    for (int k = 0; k < 3; k++) {
        double worst = 0;
        for (int i = 0; i < M; i++) {
            double latitude = 0.6 + 0.08 * i, size = 0.1 * (i + 1);
            const double on_torus[4] = {0.5, i % 2 ? 0.2 : PI - 0.2, size, size};
            const double on_saddle[4] = {0, 0, 1.6 * size, 1.6 * size};
            const double *loop = k == 0 ? &latitude : k == 1 ? on_torus : on_saddle;
            Path path = k == 0 ? latitude_at : ellipse_at;
            GeodesicState x = path(loop, 0);
            turn[k][i] = rotation_angle(&s[k], x.u, x.v, w, parallel_transport(&s[k], path, loop, 400, w));
            if (k == 0) {
                inside[k][i] = 2 * PI * (1 - sin(latitude));
            } else if (k == 1) {
                /* The integral of cos v du dv by Green's theorem. */
                inside[k][i] = 0;
                for (int j = 0; j < N; j++) {
                    GeodesicState y = ellipse_at(loop, (double)j / N);
                    inside[k][i] -= sin(y.v) * y.du / N;
                }
            } else {
                inside[k][i] = 2 * PI * (1 / sqrt(1 + loop[2] * loop[2]) - 1);
            }
            worst = fmax(worst, fabs(turn[k][i] - inside[k][i]));
        }
        fprintf(values, "| holonomy | %s, %d loops | largest difference %.1e |\n", names[k], M, worst);
        sr[k + 1] = (Series){names[k], inside[k], turn[k], M, colors[k], SVG_DOTS};
    }
    const double line[2] = {-3, 3};
    sr[0] = (Series){"y = x", line, line, 2, "#888888", SVG_LINE};
    Chart c = {"A vector carried around a loop turns by the curvature inside",
               "integral of K over the enclosed region", "rotation of the vector", -4, 4, -4, 4, NULL, 0,
               8};
    return svg_plot(path("holonomy.svg"), &c, sr, 4);
}

/* S11: triangles drawn in the disc, and angle sum against area for random triangles. */
static int hyperbolic_figures(void)
{
    enum { SIDE = 40, LINE = 3 * SIDE + 1, CIRCLE = 181, M = 150 };
    static double cx[CIRCLE], cy[CIRCLE], x[4][LINE], y[4][LINE], area[M], sum[M];
    const char *names[4] = {"angles 50 deg", "angles 30 deg", "angles 10 deg", "angles pi/2, pi/3, pi/7"};
    const char *colors[4] = {"#1f77b4", "#2ca02c", "#d62728", "#9467bd"};
    Series disc[5];
    for (int i = 0; i < CIRCLE; i++) {
        cx[i] = cos(2 * PI * i / (CIRCLE - 1));
        cy[i] = sin(2 * PI * i / (CIRCLE - 1));
    }
    disc[0] = (Series){"unit circle, infinitely far", cx, cy, CIRCLE, "#888888", SVG_LINE};
    for (int k = 0; k < 4; k++) {
        DiscPoint p[3], d;
        double angle = (50 - 20 * k) * PI / 180;
        for (int i = 0; i < 3 && k < 3; i++) {
            /* The corners are at the distance R from the centre, cosh R = cot(pi/3) cot(angle/2). */
            double r = tanh(acosh(1 / (tan(PI / 3) * tan(angle / 2))) / 2);
            p[i].x = r * sin(2 * PI * i / 3);
            p[i].y = r * cos(2 * PI * i / 3);
        }
        if (k == 3) {
            p[0].x = p[0].y = p[1].y = p[2].x = 0;
            p[1].x = tanh(acosh(cos(PI / 7) / sin(PI / 3)) / 2);
            p[2].y = tanh(acosh(cos(PI / 3) / sin(PI / 7)) / 2);
        }
        for (int i = 0; i < LINE; i++) {
            int s = i / SIDE % 3;
            DiscPoint z = disc_segment(p[s], p[(s + 1) % 3], (double)(i % SIDE) / SIDE, &d);
            x[k][i] = z.x;
            y[k][i] = z.y;
        }
        double angles = disc_angle(p[0], p[1], p[2]) + disc_angle(p[1], p[2], p[0]) +
                        disc_angle(p[2], p[0], p[1]);
        fprintf(values, "| hyperbolic | %s | angle sum %.9f, area %.9f, sum of both - pi = %.1e |\n",
                names[k], angles, disc_triangle_area(p[0], p[1], p[2]),
                angles + disc_triangle_area(p[0], p[1], p[2]) - PI);
        disc[k + 1] = (Series){names[k], x[k], y[k], LINE, colors[k], SVG_LINE};
    }
    uint64_t state = 8;
    double worst = 0;
    for (int i = 0; i < M; i++) {
        DiscPoint p[3];
        for (int k = 0; k < 3; k++) {
            double random[2];
            for (int j = 0; j < 2; j++) {
                state = state * 6364136223846793005u + 1442695040888963407u;
                random[j] = (double)(state >> 11) / 9007199254740992.0;
            }
            p[k].x = 0.9 * sqrt(random[0]) * cos(2 * PI * random[1]);
            p[k].y = 0.9 * sqrt(random[0]) * sin(2 * PI * random[1]);
        }
        area[i] = disc_triangle_area(p[0], p[1], p[2]);
        sum[i] = disc_angle(p[0], p[1], p[2]) + disc_angle(p[1], p[2], p[0]) +
                 disc_angle(p[2], p[0], p[1]);
        worst = fmax(worst, fabs(sum[i] + area[i] - PI));
    }
    fprintf(values, "| hyperbolic | %d random triangles | largest abs(angle sum + area - pi) %.1e |\n", M,
            worst);
    const double lx[2] = {0, PI}, ly[2] = {PI, 0};
    Series sr[2] = {{"pi - area", lx, ly, 2, "#d62728", SVG_LINE},
                    {"random triangles", area, sum, M, "#1f77b4", SVG_DOTS}};
    /* Equal scales on both axes: the plot is 630 by 320. */
    Chart cd = {"Triangles in the Poincare disc", "", "", -2.165625, 2.165625, -1.1, 1.1, NULL, 0, 4};
    Chart cs = {"Angle sum of hyperbolic triangles", "area", "sum of the angles", 0, 3.5, 0, 3.5,
                NULL, 0, 7};
    return svg_plot(path("hyperbolic-triangles.svg"), &cd, disc, 5) |
           svg_plot(path("hyperbolic-defect.svg"), &cs, sr, 2);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); do not "
                    "edit by hand.\n\nCentral differences with step h = 1e-4 unless the row says "
                    "otherwise.\n\n| Figure | Point | Value |\n|---|---|---|\n");
    int bad = sphere_figure() | step_order() | torus_figure() | saddle_figure() | invariance() |
              geodesic_figures() | euler_figure() | gauss_bonnet_figures() | holonomy_figure() |
              hyperbolic_figures();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
