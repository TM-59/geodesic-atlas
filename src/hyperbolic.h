/* The hyperbolic plane in the Poincare disc |z| < 1 with curvature -1.
 * Theory: docs/theory/06-hyperbolic.md. */
#ifndef HYPERBOLIC_H
#define HYPERBOLIC_H

typedef struct {
    double x, y;
} DiscPoint;

/* The image of z under the isometry (z - a) / (1 - conj(a) z), which carries a to the centre. */
DiscPoint disc_move(DiscPoint z, DiscPoint a);

/* The hyperbolic distance between two points. */
double disc_distance(DiscPoint a, DiscPoint b);

/* The angle at a between the geodesics to b and to c. */
double disc_angle(DiscPoint a, DiscPoint b, DiscPoint c);

/* The point of the geodesic from a to b at the share t of its length; its derivative with respect
 * to t goes to *derivative. */
DiscPoint disc_segment(DiscPoint a, DiscPoint b, double t, DiscPoint *derivative);

/* The area of the geodesic triangle a, b, c, integrated along its sides without using its angles. */
double disc_triangle_area(DiscPoint a, DiscPoint b, DiscPoint c);

#endif
