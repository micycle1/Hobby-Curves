package micycle.hobbycurves;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

class HobbyCurveTest {

	private static final double EPS = 1e-9;

	/**
	 * Rotational symmetry: every knot of a square is equivalent, so all departure
	 * angles must be identical (and 45 degrees from the chord).
	 */
	@Test
	void closedSquareHasFourIdentical45DegreeDepartureAngles() {
		double[][] square = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };

		double[][] beziers = new HobbyCurve(square, 1, true, 1, 1).getBeziers();

		assertEquals(4, beziers.length);
		for (double[] b : beziers) {
			// the square is counter-clockwise, so the curve bulges to the right of each chord
			assertEquals(-45, departureAngle(b), EPS);
		}
	}

	/**
	 * Cyclic permutation invariance: the choice of first knot on a closed curve
	 * must not affect its geometry.
	 */
	@Test
	void closedCurveIsInvariantToChoiceOfFirstKnot() {
		double[][] knots = { { 0, 0 }, { 4, -1 }, { 7, 2 }, { 5, 6 }, { 1, 5 }, { -2, 3 } };
		double[] tensions = { 1, 1.7, 0.8, 2.5, 1.2, 0.9 };
		int n = knots.length;

		double[][] expected = new HobbyCurve(knots, tensions, true, 1, 1).getBeziers();

		for (int shift = 1; shift < n; shift++) {
			double[][] shiftedKnots = new double[n][];
			double[] shiftedTensions = new double[n];
			for (int i = 0; i < n; i++) {
				shiftedKnots[i] = knots[(i + shift) % n];
				shiftedTensions[i] = tensions[(i + shift) % n];
			}

			double[][] actual = new HobbyCurve(shiftedKnots, shiftedTensions, true, 1, 1).getBeziers();

			assertEquals(n, actual.length);
			for (int i = 0; i < n; i++) {
				assertArrayEquals(expected[(i + shift) % n], actual[i], EPS, "shift " + shift + ", segment " + i);
			}
		}
	}

	@Test
	void twoKnotOpenCurveIsStraight() {
		double[][] beziers = new HobbyCurve(new double[][] { { 0, 0 }, { 10, 0 } }, 1, false, 1, 1).getBeziers();

		assertEquals(1, beziers.length);
		assertArrayEquals(new double[] { 0, 0, 10 / 3d, 0, 20 / 3d, 0, 10, 0 }, beziers[0], EPS);
	}

	/** A begin curl of -2 puts a zero in the first pivot of a solvable system. */
	@Test
	void negativeCurlWithZeroLeadingPivotIsSolved() {
		double[][] beziers = new HobbyCurve(new double[][] { { 0, 0 }, { 1, 0 }, { 1, 1 } }, 1, false, -2, 1).getBeziers();

		// solving the 3x3 system by hand gives theta = (90, -90, 90) degrees
		assertEquals(2, beziers.length);
		assertEquals(90, departureAngle(beziers[0]), EPS);
		assertEquals(-90, departureAngle(beziers[1]), EPS);
	}

	/** A tension of 1/3 zeroes the whole diagonal of the cyclic system. */
	@Test
	void closedCurveWithZeroDiagonalIsSolved() {
		double[][] pentagon = regularPolygon(5);

		for (double[] b : new HobbyCurve(pentagon, 1 / 3d, true, 1, 1).getBeziers()) {
			assertEquals(-36, departureAngle(b), EPS);
		}
	}

	@Test
	void unsolvableSystemIsReportedRatherThanReturningNaN() {
		double[][] square = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };
		HobbyCurve curve = new HobbyCurve(square, 1 / 3d, true, 1, 1);

		assertThrows(ArithmeticException.class, curve::getBeziers);
	}

	@Test
	void consecutiveDuplicateKnotsAreRejected() {
		double[][] interior = { { 0, 0 }, { 1, 1 }, { 1, 1 }, { 2, 0 } };
		double[][] repeatedStart = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 }, { 0, 0 } };

		assertThrows(IllegalArgumentException.class, () -> new HobbyCurve(interior, 1, false, 1, 1));
		assertThrows(IllegalArgumentException.class, () -> new HobbyCurve(repeatedStart, 1, true, 1, 1));
		// no implicit closing segment here, so the repeated coordinate is fine
		assertFinite(new HobbyCurve(repeatedStart, 1, false, 1, 1).getBeziers());
	}

	@Test
	void invalidTensionsAreRejected() {
		double[][] knots = { { 0, 0 }, { 1, 1 }, { 2, 0 } };

		for (double tension : new double[] { 0, -1, Double.NaN, Double.POSITIVE_INFINITY }) {
			assertThrows(IllegalArgumentException.class, () -> new HobbyCurve(knots, tension, false, 1, 1));
			assertThrows(IllegalArgumentException.class, () -> new HobbyCurve(knots, new double[] { 1, tension, 1 }, false, 1, 1));
		}
	}

	private static double[][] regularPolygon(int n) {
		double[][] knots = new double[n][];
		for (int i = 0; i < n; i++) {
			double angle = 2 * Math.PI * i / n;
			knots[i] = new double[] { Math.cos(angle), Math.sin(angle) };
		}
		return knots;
	}

	/** Signed angle (degrees) from a segment's chord to its departure tangent. */
	private static double departureAngle(double[] b) {
		double chordX = b[6] - b[0], chordY = b[7] - b[1];
		double tanX = b[2] - b[0], tanY = b[3] - b[1];
		return Math.toDegrees(Math.atan2(chordX * tanY - chordY * tanX, chordX * tanX + chordY * tanY));
	}

	private static void assertFinite(double[][] beziers) {
		for (double[] b : beziers) {
			for (double v : b) {
				assertTrue(Double.isFinite(v));
			}
		}
	}

}
