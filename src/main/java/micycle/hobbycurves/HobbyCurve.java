package micycle.hobbycurves;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import micycle.hobbycurves.Knot.Coordinate;

/**
 * Class for generating smooth interpolating splines using the algorithm
 * described in the paper "Smooth, Easy to Compute Interpolating Splines" by
 * John D. Hobby.
 * <p>
 * Hobby Curves consist of a sequence of cubic bezier curves which smoothly pass
 * through a given sequence of knots.
 * 
 * @author Michael Carleton
 *
 */
public class HobbyCurve implements IHobbyCurve {

	// based on https://github.com/ltrujello/Hobby_Curve_Algorithm/

	private static final double SQRT_2 = Math.sqrt(2);
	private static final double VELOCITY_A = (Math.sqrt(5) - 1) / 2;
	private static final double VELOCITY_B = (3 - Math.sqrt(5)) / 2;

	private List<Knot> knots;
	private double[][] bezierParams;
	private final boolean closed;
	private final double beginCurl;
	private final double endCurl;
	private final int numPoints;

	/**
	 * Constructor for creating a new "Hobby Curve".
	 *
	 * @param inputKnots a 2D array of [x, y] coordinates of the data knots that the
	 *                   curve should pass through.
	 * @param tension    a parameter that controls the tension of the curve's
	 *                   "knots". Must be positive and finite; a value of 1 is a
	 *                   good starting point.
	 * @param closed     a boolean value indicating whether the curve should form a
	 *                   closed loop, joining the first and last knots (in which
	 *                   case the first knot should not be repeated at the end)
	 * @param beginCurl  a value that controls the amount of curl at the start of
	 *                   the curve (the angle of incoming bezier originating at the
	 *                   starting point). Accepts any value, but should generally be
	 *                   positive; a value of 1 is a good starting point. This value
	 *                   is only effective if the curve is unclosed.
	 * @param endCurl    a value that controls the amount of curl at the end of the
	 *                   curve (the angle out outgoing bezier terminating at the
	 *                   final point). Accepts any value, but should generally be
	 *                   positive; a value of 1 is a good starting point. This value
	 *                   is only effective if the curve is unclosed.
	 * @throws IllegalArgumentException if there are fewer than two knots, if
	 *                                  consecutive knots coincide, or if a tension
	 *                                  is not positive and finite
	 */
	public HobbyCurve(double[][] inputKnots, double tension, boolean closed, double beginCurl, double endCurl) {
		this(inputKnots, uniformTensions(inputKnots.length, tension), closed, beginCurl, endCurl);
	}

	/**
	 * Constructor for creating a new "Hobby Curve", where tension is specified per
	 * knot.
	 *
	 * @param inputKnots a 2D array of [x, y] coordinates of the data knots that the
	 *                   curve should pass through.
	 * @param tensions   a list of tension parameters that control the tension of
	 *                   the curve at each corresponding knots. Each must be
	 *                   positive and finite; a value of 1 is a good starting
	 *                   point.
	 * @param closed     a boolean value indicating whether the curve should form a
	 *                   closed loop, joining the first and last knots (in which
	 *                   case the first knot should not be repeated at the end)
	 * @param beginCurl  a value that controls the amount of curl at the start of
	 *                   the curve (the angle of incoming bezier originating at the
	 *                   starting point). Accepts any value, but should generally be
	 *                   positive; a value of 1 is a good starting point. This value
	 *                   is only effective if the curve is unclosed.
	 * @param endCurl    a value that controls the amount of curl at the end of the
	 *                   curve (the angle out outgoing bezier terminating at the
	 *                   final point). Accepts any value, but should generally be
	 *                   positive; a value of 1 is a good starting point. This value
	 *                   is only effective if the curve is unclosed.
	 * @throws IllegalArgumentException if there are fewer than two knots, if
	 *                                  consecutive knots coincide, or if a tension
	 *                                  is not positive and finite
	 */
	public HobbyCurve(double[][] inputKnots, double[] tensions, boolean closed, double beginCurl, double endCurl) {
		if (inputKnots.length < 2) {
			throw new IllegalArgumentException("Hobby Algorithm needs at least two knots");
		}
		if (inputKnots.length != tensions.length) {
			throw new IllegalArgumentException("Points and tensions arrays are different sizes. They should be equal.");
		}
		this.knots = new ArrayList<>(inputKnots.length);
		for (int i = 0; i < inputKnots.length; i++) {
			double[] point = inputKnots[i];
			double tension = tensions[i];
			if (!Double.isFinite(tension) || tension <= 0) {
				throw new IllegalArgumentException("Tension must be positive and finite, but was " + tension + " at knot " + i + ".");
			}
			Knot knot = new Knot(new Coordinate(point[0], point[1]), 1.0 / tension, 1.0 / tension);
			knots.add(knot);
		}
		this.closed = closed;
		this.beginCurl = beginCurl;
		this.endCurl = endCurl;
		this.numPoints = knots.size();
		calculateDVals();
	}

	private static double[] uniformTensions(int n, double tension) {
		double[] tensions = new double[n];
		Arrays.fill(tensions, tension);
		return tensions;
	}

	/**
	 * {@inheritDoc}
	 * 
	 * @throws ArithmeticException if the given combination of tensions and curls
	 *                             does not define a unique curve
	 */
	@Override
	public double[][] getBeziers() {
		if (bezierParams == null) {
			calculatePsiVals();
			calculateThetaVals();
			calculatePhiVals();
			calculateCtrlPts();
		}
		return bezierParams;
	}

	/**
	 * Calculates the pairwise distances between the knots, rejecting consecutive
	 * knots that coincide (the direction between them is undefined).
	 */
	private void calculateDVals() {
		// Skip last point if path is open
		int end = closed ? numPoints : numPoints - 1;
		for (int i = 0; i < end; i++) {
			Knot a = knots.get(i);
			int j = (i + 1) % numPoints;
			Knot b = knots.get(j);
			a.distance = a.c.dist(b.c);
			if (a.distance == 0) {
				throw new IllegalArgumentException("Consecutive knots must have distinct coordinates, but knots " + i + " and " + j + " coincide.");
			}
			a.deltaX = b.c.x - a.c.x;
			a.deltaY = b.c.y - a.c.y;
		}
	}

	/**
	 * Calculates the turning angles ("psi") of the polyline which connect knots.
	 */
	private void calculatePsiVals() {
		// Skip first and last point if path is
		int start = closed ? 0 : 1;
		int end = closed ? numPoints : numPoints - 1;
		for (int i = start; i < end; i++) {
			Knot prevKnot = knots.get(Math.floorMod(i - 1, numPoints));
			Knot knot = knots.get(i);
			double sin = prevKnot.deltaY / prevKnot.distance;
			double cos = prevKnot.deltaX / prevKnot.distance;

			knot.sinPsi = (knot.deltaY * cos - knot.deltaX * sin) / knot.distance;
			knot.cosPsi = (knot.deltaX * cos + knot.deltaY * sin) / knot.distance;
			knot.psi = Math.atan2(knot.sinPsi, knot.cosPsi);
		}
	}

	/** Original Hobby algorithm, but with O(n) linear solver. */
	private void calculateThetaVals() {

		if (!closed && numPoints == 2) {
			// A straight line. The general system can be singular here (as it is for the
			// default tension and curls), so leave each theta at 0.
			return;
		}

		final int n = numPoints;
		final boolean cyc = closed;

		/* --- build the three diagonals and the right–hand side ------------- */

		double[] low = new double[n]; // a_{i, i-1}
		double[] diag = new double[n]; // a_{i, i}
		double[] up = new double[n]; // a_{i, i+1}
		double[] rhs = new double[n];

		int start = cyc ? 0 : 1;
		int end = cyc ? n : n - 1;

		for (int i = start; i < end; i++) {
			Knot zh = knots.get(Math.floorMod(i - 1, n));
			Knot zi = knots.get(i);
			Knot zj = knots.get((i + 1) % n);

			double A = zh.alpha / (zi.beta * zi.beta * zh.distance);
			double B = (3 - zh.alpha) / (zi.beta * zi.beta * zh.distance);
			double C = (3 - zj.beta) / (zi.alpha * zi.alpha * zi.distance);
			double D = zj.beta / (zi.alpha * zi.alpha * zi.distance);

			low[i] = A;
			diag[i] = B + C;
			up[i] = D;
			rhs[i] = -B * zi.psi - D * zj.psi;
		}

		/* --- special first / last rows for the open case -------------------- */
		if (!cyc) {
			Knot z0 = knots.get(0), z1 = knots.get(1);
			double xi0 = (z0.alpha * z0.alpha * beginCurl) / (z1.beta * z1.beta);

			diag[0] = z0.alpha * xi0 + 3 - z1.beta;
			up[0] = (3 - z0.alpha) * xi0 + z1.beta;
			rhs[0] = -up[0] * z1.psi;

			Knot zn_1 = knots.get(n - 2), zn = knots.get(n - 1);
			double xin = (zn.beta * zn.beta * endCurl) / (zn_1.alpha * zn_1.alpha);

			low[n - 1] = (3 - zn.beta) * xin + zn_1.alpha;
			diag[n - 1] = zn.beta * xin + 3 - zn_1.alpha;
			// rhs[n-1] is already 0
		}

		// solve (in place: rhs becomes theta)
		if (cyc) {
			solveCyclic(low, diag, up, rhs);
		} else {
			solveTri(low, diag, up, rhs);
		}

		for (int i = 0; i < n; i++) {
			Knot knot = knots.get(i);
			knot.theta = rhs[i];
			knot.sinTheta = Math.sin(knot.theta);
			knot.cosTheta = Math.cos(knot.theta);
		}
	}

	/**
	 * Solves the tridiagonal system <code>Ax = b</code> in O(n) time, using Gaussian
	 * elimination with partial pivoting. <code>low[0]</code> and
	 * <code>up[n - 1]</code> are ignored.
	 * <p>
	 * This works <b>in place</b>: each right-hand side is overwritten with its
	 * solution, and <code>diag</code> and <code>up</code> are destroyed. To solve
	 * for several right-hand sides, pass them all to a single call.
	 */
	private static void solveTri(double[] low, double[] diag, double[] up, double[]... rhs) {

		final int n = diag.length;
		final double[] up2 = new double[n]; // second superdiagonal (filled in by row swaps)

		// Forward sweep -------------------------------------------------
		for (int i = 0; i < n - 1; i++) {
			final double l = low[i + 1];
			if (Math.abs(diag[i]) >= Math.abs(l)) {
				final double m = l / nonZero(diag[i]);
				diag[i + 1] -= m * up[i];
				for (double[] x : rhs) {
					x[i + 1] -= m * x[i];
				}
			} else { // swap rows i and i+1, then eliminate
				final double m = diag[i] / l;
				final double dNext = diag[i + 1];
				diag[i] = l;
				diag[i + 1] = up[i] - m * dNext;
				up[i] = dNext;
				if (i < n - 2) {
					up2[i] = up[i + 1];
					up[i + 1] *= -m;
				}
				for (double[] x : rhs) {
					final double xi = x[i];
					x[i] = x[i + 1];
					x[i + 1] = xi - m * x[i];
				}
			}
		}
		nonZero(diag[n - 1]);

		// Back substitution --------------------------------------------
		for (double[] x : rhs) {
			x[n - 1] /= diag[n - 1];
			x[n - 2] = (x[n - 2] - up[n - 2] * x[n - 1]) / diag[n - 2];
			for (int i = n - 3; i >= 0; i--) {
				x[i] = (x[i] - up[i] * x[i + 1] - up2[i] * x[i + 2]) / diag[i];
			}
		}
	}

	/**
	 * Solves the cyclic tridiagonal system (closed curve), in which
	 * <code>low[0]</code> is the top-right corner of the matrix and
	 * <code>up[n - 1]</code> is the bottom-left corner.
	 * <p>
	 * This works <b>in place</b>: <code>rhs</code> is overwritten with the solution,
	 * and <code>diag</code> and <code>up</code> are destroyed.
	 */
	private static void solveCyclic(double[] low, double[] diag, double[] up, double[] rhs) {

		final int n = diag.length;
		final double topRight = low[0];
		final double bottomLeft = up[n - 1];

		// Split the matrix into (tridiagonal + u*v'), where
		// u = [gamma, 0, 0, ..., bottomLeft] and v = [1, 0, 0, ..., topRight / gamma]
		final double gamma = diag[0] != 0 ? -diag[0] : -topRight; // must be non-zero
		final double vLast = topRight / gamma;
		double[] u = new double[n];
		u[0] = gamma;
		u[n - 1] = bottomLeft;

		// Modify first and last diagonal entries
		diag[0] -= gamma;
		diag[n - 1] -= bottomLeft * vLast;

		// Solve for both right-hand sides in one elimination
		solveTri(low, diag, up, rhs, u);
		final double[] y = rhs;
		final double[] z = u;

		// Combine with Sherman-Morrison: x = y - z * (v'y) / (1 + v'z)
		final double fact = (y[0] + vLast * y[n - 1]) / nonZero(1 + z[0] + vLast * z[n - 1]);
		for (int i = 0; i < n; i++) {
			y[i] -= fact * z[i];
		}
	}

	/** Guards a divisor that is zero (or NaN) only if the system is singular. */
	private static double nonZero(double divisor) {
		if (divisor == 0 || Double.isNaN(divisor)) {
			throw new ArithmeticException("The given tensions and curls do not define a unique curve.");
		}
		return divisor;
	}

	/**
	 * Calculates the arrival angles (phi) values for each knot via the
	 * relationship: <code>theta + phi + psi = 0</code>. The sine and cosine of phi
	 * follow from the angle addition formulae, without further trig calls.
	 */
	private void calculatePhiVals() {
		for (Knot point : knots) {
			point.phi = -(point.psi + point.theta);
			point.sinPhi = -(point.sinPsi * point.cosTheta + point.cosPsi * point.sinTheta);
			point.cosPhi = point.cosPsi * point.cosTheta - point.sinPsi * point.sinTheta;
		}
	}

	/** Calculates the Bezier control points from knot z_i to z_{i+1}. */
	private void calculateCtrlPts() {
		bezierParams = new double[(closed ? numPoints : numPoints - 1)][8]; // Skip last point if path is open
		for (int i = 0; i < bezierParams.length; i++) {
			final Knot a = knots.get(i);
			final Knot b = knots.get((i + 1) % numPoints);
			final double rho = a.alpha * velocity(a.sinTheta, a.cosTheta, b.sinPhi, b.cosPhi); // coefficient
			final double sigma = b.beta * velocity(b.sinPhi, b.cosPhi, a.sinTheta, a.cosTheta); // coefficient

			Coordinate cp1 = a.c.add(b.c.sub(a.c).mult(rho / 3).mult(new Coordinate(a.cosTheta, a.sinTheta)));
			Coordinate cp2 = b.c.sub(b.c.sub(a.c).mult(sigma / 3).mult(new Coordinate(b.cosPhi, -b.sinPhi)));

			int j = 0;
			bezierParams[i][j++] = a.c.x;
			bezierParams[i][j++] = a.c.y;
			bezierParams[i][j++] = cp1.x;
			bezierParams[i][j++] = cp1.y;
			bezierParams[i][j++] = cp2.x;
			bezierParams[i][j++] = cp2.y;
			bezierParams[i][j++] = b.c.x;
			bezierParams[i][j++] = b.c.y;
		}
	}

	/** Metafont's velocity function. */
	private static double velocity(final double sinTheta, final double cosTheta, final double sinPhi, final double cosPhi) {
		double numerator = 2 + SQRT_2 * (sinTheta - sinPhi / 16) * (sinPhi - sinTheta / 16) * (cosTheta - cosPhi);
		double denominator = 1 + VELOCITY_A * cosTheta + VELOCITY_B * cosPhi;
		return numerator / denominator;
	}

}
