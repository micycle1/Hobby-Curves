package micycle.hobbycurves;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import org.junit.jupiter.api.Test;

class IncrementalHobbyCurveTest {

	/** The two chord directions here lie either side of the atan2 branch cut. */
	@Test
	void smallTurnAcrossBranchCutStaysSmall() {
		double[][] beziers = new IncrementalHobbyCurve(new double[][] { { 0, 0 }, { 1, 0.01 }, { 2, 0 } }).getBeziers();

		assertEquals(2, beziers.length);
		for (double[] b : beziers) {
			for (int i = 0; i < b.length; i += 2) {
				assertTrue(b[i] >= 0 && b[i] <= 2, "x = " + b[i]);
				assertEquals(0, b[i + 1], 0.02);
			}
		}
	}

	@Test
	void reusedCoordinateBufferDoesNotCorruptEarlierKnots() {
		IncrementalHobbyCurve curve = new IncrementalHobbyCurve();
		double[] p = { 0, 0 };
		for (double[] knot : new double[][] { { 0, 0 }, { 1, 1 }, { 2, 0 }, { 3, 1 } }) {
			p[0] = knot[0];
			p[1] = knot[1];
			curve.addKnot(p);
		}

		double[][] expected = new IncrementalHobbyCurve(new double[][] { { 0, 0 }, { 1, 1 }, { 2, 0 }, { 3, 1 } }).getBeziers();
		double[][] actual = curve.getBeziers();
		assertEquals(3, actual.length);
		for (int i = 0; i < expected.length; i++) {
			assertArrayEquals(expected[i], actual[i]);
		}
	}

	@Test
	void duplicateKnotIsRejectedAndLeavesCurveUsable() {
		IncrementalHobbyCurve curve = new IncrementalHobbyCurve();
		assertNull(curve.addKnot(new double[] { 0, 0 }));
		assertNull(curve.addKnot(new double[] { 1, 1 }));

		assertThrows(IllegalArgumentException.class, () -> curve.addKnot(new double[] { 1, 1 }));

		curve.addKnot(new double[] { 2, 0 });
		double[][] expected = new IncrementalHobbyCurve(new double[][] { { 0, 0 }, { 1, 1 }, { 2, 0 } }).getBeziers();
		double[][] actual = curve.getBeziers();
		assertEquals(expected.length, actual.length);
		for (int i = 0; i < expected.length; i++) {
			assertArrayEquals(expected[i], actual[i]);
		}
	}

}
