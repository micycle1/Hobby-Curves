package micycle.hobbycurves;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.Test;

class HobbyNetworkTest {

	private static final double EPS = 1e-9;

	private static final double[][] KNOTS = { { 0, 0 }, { 4, -1 }, { 7, 2 }, { 5, 6 }, { 1, 5 }, { -2, 3 } };

	@Test
	void pathIsIdenticalToOpenHobbyCurve() {
		int[][] edges = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 4 }, { 4, 5 } };

		assertBeziersEqual(new HobbyCurve(KNOTS, 1, false, 1, 1).getBeziers(), new HobbyNetwork(KNOTS, edges).getBeziers());
	}

	@Test
	void cycleIsIdenticalToClosedHobbyCurve() {
		int[][] edges = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 4 }, { 4, 5 }, { 5, 0 } };

		assertBeziersEqual(new HobbyCurve(KNOTS, 1, true, 1, 1).getBeziers(), new HobbyNetwork(KNOTS, edges).getBeziers());
	}

	/** Stiffness interpolates the gaps of a T (90, 90, 180) towards 120 degrees. */
	@Test
	void stiffnessSpreadsTheBranchesOfAT() {
		double[][] knots = { { 0, 0 }, { 1, 0 }, { -1, 0 }, { 0, -1 } };
		int[][] edges = { { 0, 1 }, { 0, 2 }, { 0, 3 } };

		for (double stiffness : new double[] { 0, 0.25, 0.5, 0.75, 1 }) {
			double[][] b = new HobbyNetwork(knots, edges, stiffness).getBeziers();
			double gap = 90 + 30 * stiffness;
			assertEquals(gap, angleBetween(startTangent(b[2]), startTangent(b[0])), EPS);
			assertEquals(gap, angleBetween(startTangent(b[1]), startTangent(b[2])), EPS);
			assertEquals(360 - 2 * gap, angleBetween(startTangent(b[0]), startTangent(b[1])), EPS);
		}
	}

	/** Measures the tangents of the output, and puts them back into the equations. */
	@Test
	void randomTreesSatisfyTheJunctionEquations() {
		Random random = new Random(1);
		for (int trial = 0; trial < 50; trial++) {
			int n = 60;
			double[][] knots = randomKnots(random, n);
			int[][] edges = minimumSpanningTree(knots);
			double stiffness = trial % 5 / 4d;
			double[][] beziers = new HobbyNetwork(knots, edges, stiffness).getBeziers();

			for (int v = 0; v < n; v++) {
				List<double[]> star = new ArrayList<>(); // curves leaving v, anticlockwise
				for (int e = 0; e < edges.length; e++) {
					if (edges[e][0] == v || edges[e][1] == v) {
						star.add(edges[e][0] == v ? beziers[e] : reverse(beziers[e]));
					}
				}
				star.sort(Comparator.comparingDouble(b -> Math.atan2(b[7] - b[1], b[6] - b[0])));
				int k = star.size();

				double sumBending = 0, sumCurvature = 0;
				for (int r = 0; r < k; r++) {
					double[] b = star.get(r);
					sumBending += bending(b);
					sumCurvature += bending(b) / distance(b[0], b[1], b[6], b[7]);
					if (k > 2) {
						// difference of the equations of neighbouring branches (eliminates the rotation)
						double[] c = star.get((r + 1) % k);
						double chordGap = Math.toRadians(angleBetween(chord(b), chord(c)));
						double tangentGap = chordGap + startDeviation(c) - startDeviation(b);
						double residual = (1 - stiffness) * (bending(c) - bending(b)) + stiffness * (tangentGap - 2 * Math.PI / k);
						assertEquals(0, residual, EPS);
					}
				}
				if (k == 1) {
					assertEquals(0, startDeviation(star.get(0)) + startDeviation(reverse(star.get(0))), EPS);
				} else if (k == 2) {
					assertEquals(0, sumCurvature, EPS);
					assertEquals(180, angleBetween(startTangent(star.get(0)), startTangent(star.get(1))), 1e-6);
				} else {
					assertEquals(0, sumBending, EPS);
				}
			}
		}
	}

	@Test
	void fullyStiffJunctionsHaveEqualGaps() {
		double[][] knots = { { 0, 0 }, { 3, 1 }, { 1, 4 }, { -2, 1 }, { -1, -3 }, { 5, 3 }, { -4, 0 }, { -5, 3 } };
		int[][] edges = { { 0, 1 }, { 0, 2 }, { 0, 3 }, { 0, 4 }, { 1, 5 }, { 3, 6 }, { 6, 7 } };

		double[][] b = new HobbyNetwork(knots, edges, 1).getBeziers();
		for (int i = 0; i < 4; i++) {
			assertEquals(90, angleBetween(startTangent(b[i]), startTangent(b[(i + 1) % 4])), EPS);
		}
	}

	/**
	 * The arms of a T continue mostly into each other, but also slightly into the
	 * stem, which bends them towards it.
	 */
	@Test
	void continuationBlendsEveryPairOfBranchesOfAT() {
		double[][] knots = { { 0, 0 }, { 1, 0 }, { -1, 0 }, { 0, 1 } };
		int[][] edges = { { 0, 1 }, { 0, 2 }, { 0, 3 } };

		double[][] b = new HobbyNetwork(knots, edges, 0.5, 1).getBeziers();

		// arm-arm has weight 1 and arm-stem q, so an arm gives the stem a share of q / (1 + q).
		// Continuing into the stem alone, an arm would leave at d = -45 + d / 4 degrees.
		double q = Math.pow(0.5, 4);
		double share = q / (1 + q);
		double expected = -45 * share / (1 - share / 4);
		assertEquals(expected, Math.toDegrees(startDeviation(b[0])), EPS);
		assertEquals(-expected, Math.toDegrees(startDeviation(b[1])), EPS);
		assertEquals(0, startDeviation(b[2]), EPS);
	}

	/**
	 * A zigzag having an offshoot at every knot has no knots of degree two, and its
	 * junctions are already evenly spread, so only continuation can smooth it.
	 */
	@Test
	void continuationSmoothsAPathThroughSuccessiveJunctions() {
		double h = Math.sqrt(3) / 2;
		double[][] knots = { { 0, 0 }, { h, 0.5 }, { 2 * h, 0 }, { 3 * h, 0.5 }, { 4 * h, 0 }, // zigzag
				{ h, 0.9 }, { 2 * h, -0.4 }, { 3 * h, 0.9 } }; // offshoots
		int[][] edges = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };

		for (double stiffness : new double[] { 0, 0.5, 1 }) {
			double[][] without = new HobbyNetwork(knots, edges, stiffness, 0).getBeziers();
			double[][] with = new HobbyNetwork(knots, edges, stiffness, 1).getBeziers();
			for (int e = 0; e < 3; e++) {
				assertEquals(60, kink(without[e], without[e + 1]), EPS);
				assertEquals(0, kink(with[e], with[e + 1]), 15);
			}
		}
	}

	/** The spur's reach is finite, but that of the edges of the cycle is not. */
	@Test
	void continuationFollowsACycleRatherThanItsSpur() {
		double[][] knots = { { 0, 0 }, { 4, 0 }, { 4, 4 }, { 0, 4 }, { -0.5, -0.5 } };
		int[][] edges = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 }, { 0, 4 } };

		double[][] b = new HobbyNetwork(knots, edges, 0.5, 1).getBeziers();
		assertEquals(0, kink(b[3], b[0]), 3);
	}

	/** Branch lengths are measured differently if there are cycles, but only locally. */
	@Test
	void componentsDoNotAffectEachOther() {
		double[][] knots = { { 0, 0 }, { 2, 0 }, { 2, 2 }, { 0, 2 }, { -1, -0.6 }, { 50, 50 }, { 90, 50 } };
		int[][] cycleWithSpur = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 }, { 0, 4 } };
		int[][] both = Arrays.copyOf(cycleWithSpur, 6);
		both[5] = new int[] { 5, 6 };

		double[][] alone = new HobbyNetwork(knots, cycleWithSpur, 0.5, 1).getBeziers();
		double[][] together = new HobbyNetwork(knots, both, 0.5, 1).getBeziers();
		assertBeziersEqual(alone, Arrays.copyOf(together, 5));
	}

	/**
	 * Characterises how the sampling of a branch affects its junction. Extra knots
	 * stiffen the arms, whether they are on the chords or on the original curves.
	 */
	@Test
	void subdividingTheArmsOfATChangesItsJunctionAsPredicted() {
		double[][] knots = { { 0, 0 }, { -1, 0 }, { 1, 0 }, { 0, 1 } };
		double[][] original = new HobbyNetwork(knots, new int[][] { { 0, 1 }, { 0, 2 }, { 0, 3 } }, 0.5).getBeziers();
		assertEquals(-15, startAngle(original[1]), EPS);

		double[][] chordMidpoints = { { -0.5, 0 }, { 0.5, 0 } };
		assertEquals(-11.25, startAngle(subdividedT(knots, chordMidpoints)[1]), EPS);

		double[][] curveMidpoints = { midpoint(original[0]), midpoint(original[1]) };
		assertEquals(-17.8125, startAngle(subdividedT(knots, curveMidpoints)[1]), EPS);
	}

	private static double[][] subdividedT(double[][] t, double[][] midpoints) {
		double[][] knots = { t[0], t[1], t[2], t[3], midpoints[0], midpoints[1] };
		return new HobbyNetwork(knots, new int[][] { { 0, 4 }, { 0, 5 }, { 0, 3 }, { 4, 1 }, { 5, 2 } }, 0.5).getBeziers();
	}

	@Test
	void resultIsIndependentOfOrderAndDirection() {
		for (double continuation : new double[] { 0, 0.5, 1 }) {
			checkIndependentOfOrderAndDirection(continuation);
		}
	}

	private static void checkIndependentOfOrderAndDirection(double continuation) {
		Random random = new Random(2);
		int n = 40;
		double[][] knots = randomKnots(random, n);
		int[][] edges = minimumSpanningTree(knots);
		double[][] expected = new HobbyNetwork(knots, edges, 0.5, continuation).getBeziers();

		// reverse the order of the knots and of the edges, and flip every edge
		double[][] knots2 = new double[n][];
		for (int i = 0; i < n; i++) {
			knots2[n - 1 - i] = knots[i];
		}
		int m = edges.length;
		int[][] edges2 = new int[m][];
		for (int e = 0; e < m; e++) {
			edges2[m - 1 - e] = new int[] { n - 1 - edges[e][1], n - 1 - edges[e][0] };
		}
		double[][] actual = new HobbyNetwork(knots2, edges2, 0.5, continuation).getBeziers();
		for (int e = 0; e < m; e++) {
			assertArrayEquals(expected[e], reverse(actual[m - 1 - e]), EPS);
		}
	}

	/** Reversing a horizontal edge must not turn a chord angle of 0 into -0. */
	@Test
	void reversingAnEdgeThatOverlapsAnotherHasNoEffect() {
		double[][] knots = { { 0, 0 }, { 1, 0 }, { 2, 0 }, { 0, 1 } };

		double[][] a = new HobbyNetwork(knots, new int[][] { { 0, 1 }, { 0, 2 }, { 0, 3 } }, 1).getBeziers();
		double[][] b = new HobbyNetwork(knots, new int[][] { { 0, 1 }, { 2, 0 }, { 0, 3 } }, 1).getBeziers();
		assertArrayEquals(a[0], b[0], EPS);
		assertArrayEquals(a[1], reverse(b[1]), EPS);
		assertArrayEquals(a[2], b[2], EPS);
	}

	@Test
	void renumberingTheKnotsOfOverlappingEdgesHasNoEffect() {
		double[][] a = new HobbyNetwork(new double[][] { { 0, 0 }, { 1, 0 }, { 2, 0 }, { 0, 1 } }, new int[][] { { 0, 1 }, { 0, 2 }, { 0, 3 } }, 1).getBeziers();
		double[][] b = new HobbyNetwork(new double[][] { { 0, 0 }, { 2, 0 }, { 1, 0 }, { 0, 1 } }, new int[][] { { 0, 2 }, { 0, 1 }, { 0, 3 } }, 1).getBeziers();
		assertBeziersEqual(a, b);
	}

	@Test
	void repeatedEdgeIsRejectedWhenOtherEdgesOverlapIt() {
		double[][] knots = { { 0, 0 }, { 1, 0 }, { 2, 0 } };
		int[][] edges = { { 0, 1 }, { 1, 0 }, { 2, 0 }, { 1, 2 } };
		assertThrows(IllegalArgumentException.class, () -> new HobbyNetwork(knots, edges));
	}

	@Test
	void resultScalesWithTheKnots() {
		Random random = new Random(3);
		double[][] knots = randomKnots(random, 40);
		int[][] edges = minimumSpanningTree(knots);
		double[][] expected = new HobbyNetwork(knots, edges, 0.5, 0.5).getBeziers();

		for (double scale : new double[] { 1e-90, 1e80 }) {
			double[][] scaled = new double[knots.length][];
			for (int i = 0; i < knots.length; i++) {
				scaled[i] = new double[] { knots[i][0] * scale, knots[i][1] * scale };
			}
			double[][] actual = new HobbyNetwork(scaled, edges, 0.5, 0.5).getBeziers();
			for (int e = 0; e < edges.length; e++) {
				for (int i = 0; i < 8; i++) {
					assertEquals(expected[e][i], actual[e][i] / scale, EPS, "scale " + scale);
				}
			}
		}
	}

	/** The shares of nearly parallel edges must not vanish through rounding. */
	@Test
	void continuationIsConsistentBetweenNearlyParallelEdges() {
		int[][] edges = { { 0, 1 }, { 0, 2 }, { 0, 3 } };
		double[][] a = new HobbyNetwork(new double[][] { { 0, 0 }, { 1, -1e-6 }, { 1, 0 }, { 1, 1e-6 } }, edges, 0.5, 1).getBeziers();
		double[][] b = new HobbyNetwork(new double[][] { { 0, 0 }, { 1, -1e-9 }, { 1, 0 }, { 1, 1e-9 } }, edges, 0.5, 1).getBeziers();
		for (int e = 0; e < 3; e++) {
			assertArrayEquals(a[e], b[e], 1e-5);
		}
	}

	/** There is no choice of through-path that could flip near a tie. */
	@Test
	void perturbingASymmetricJunctionChangesItContinuously() {
		double h = Math.sqrt(3) / 2;
		int[][] edges = { { 0, 1 }, { 0, 2 }, { 0, 3 } };
		double[][] a = new HobbyNetwork(new double[][] { { 0, 0 }, { 1, 0 }, { -0.5, h }, { -0.5, -h + 1e-7 } }, edges, 0.5, 0.5).getBeziers();
		double[][] b = new HobbyNetwork(new double[][] { { 0, 0 }, { 1, 0 }, { -0.5, h }, { -0.5, -h - 1e-7 } }, edges, 0.5, 0.5).getBeziers();
		for (int e = 0; e < 3; e++) {
			assertArrayEquals(a[e], b[e], 1e-6);
		}
	}

	@Test
	void isolatedEdgesAreStraightAndIsolatedKnotsAreIgnored() {
		double[][] knots = { { 0, 0 }, { 3, 0 }, { 9, 9 }, { 0, 5 }, { 0, 8 } };

		double[][] b = new HobbyNetwork(knots, new int[][] { { 0, 1 }, { 4, 3 } }).getBeziers();
		assertArrayEquals(new double[] { 0, 0, 1, 0, 2, 0, 3, 0 }, b[0], EPS);
		assertArrayEquals(new double[] { 0, 8, 0, 7, 0, 6, 0, 5 }, b[1], EPS);
		assertEquals(0, new HobbyNetwork(knots, new int[0][]).getBeziers().length);
	}

	@Test
	void invalidInputIsRejected() {
		double[][] knots = { { 0, 0 }, { 1, 0 }, { 1, 0 }, { Double.NaN, 0 } };
		int[][][] invalid = { { { 0, 4 } }, { { -1, 0 } }, { { 0, 0 } }, { { 1, 2 } }, { { 0, 3 } }, { { 0, 1 }, { 1, 0 } } };
		for (int[][] edges : invalid) {
			assertThrows(IllegalArgumentException.class, () -> new HobbyNetwork(knots, edges));
		}
		for (double parameter : new double[] { -0.1, 1.1, Double.NaN }) {
			assertThrows(IllegalArgumentException.class, () -> new HobbyNetwork(knots, new int[][] { { 0, 1 } }, parameter));
			assertThrows(IllegalArgumentException.class, () -> new HobbyNetwork(knots, new int[][] { { 0, 1 } }, 0.5, parameter));
		}
	}

	private static double[][] randomKnots(Random random, int n) {
		double[][] knots = new double[n][];
		for (int i = 0; i < n; i++) {
			knots[i] = new double[] { random.nextDouble() * 100, random.nextDouble() * 100 };
		}
		return knots;
	}

	/** Prim's algorithm. */
	private static int[][] minimumSpanningTree(double[][] knots) {
		int n = knots.length;
		int[][] edges = new int[n - 1][];
		int[] parent = new int[n];
		double[] best = new double[n];
		boolean[] done = new boolean[n];
		Arrays.fill(best, Double.POSITIVE_INFINITY);
		int v = 0;
		for (int e = 0; e < n - 1; e++) {
			done[v] = true;
			int next = -1;
			for (int w = 0; w < n; w++) {
				if (!done[w]) {
					double d = distance(knots[v][0], knots[v][1], knots[w][0], knots[w][1]);
					if (d < best[w]) {
						best[w] = d;
						parent[w] = v;
					}
					if (next < 0 || best[w] < best[next]) {
						next = w;
					}
				}
			}
			edges[e] = new int[] { parent[next], next };
			v = next;
		}
		return edges;
	}

	private static double distance(double x1, double y1, double x2, double y2) {
		return Math.sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
	}

	private static double[] reverse(double[] b) {
		return new double[] { b[6], b[7], b[4], b[5], b[2], b[3], b[0], b[1] };
	}

	private static double[] startTangent(double[] b) {
		return new double[] { b[2] - b[0], b[3] - b[1] };
	}

	/** Anticlockwise angle from u to v, in degrees within [0, 360). */
	private static double angleBetween(double[] u, double[] v) {
		double angle = Math.toDegrees(Math.atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1]));
		return angle < 0 ? angle + 360 : angle;
	}

	/** Direction (degrees) of the tangent at the start of a curve. */
	private static double startAngle(double[] b) {
		double[] t = startTangent(b);
		return Math.toDegrees(Math.atan2(t[1], t[0]));
	}

	/** Size of the change of direction (degrees) from the end of b to the start of c. */
	private static double kink(double[] b, double[] c) {
		return Math.abs(180 - angleBetween(startTangent(reverse(b)), startTangent(c)));
	}

	private static double[] midpoint(double[] b) {
		return new double[] { (b[0] + 3 * b[2] + 3 * b[4] + b[6]) / 8, (b[1] + 3 * b[3] + 3 * b[5] + b[7]) / 8 };
	}

	private static double[] chord(double[] b) {
		return new double[] { b[6] - b[0], b[7] - b[1] };
	}

	/** Signed angle (radians) from a curve's chord to its tangent at the start. */
	private static double startDeviation(double[] b) {
		double[] t = startTangent(b), c = chord(b);
		return Math.atan2(c[0] * t[1] - c[1] * t[0], c[0] * t[0] + c[1] * t[1]);
	}

	/** Mock curvature at the start of a curve, multiplied by its length. */
	private static double bending(double[] b) {
		return 2 * startDeviation(b) + startDeviation(reverse(b));
	}

	private static void assertBeziersEqual(double[][] expected, double[][] actual) {
		assertEquals(expected.length, actual.length);
		for (int i = 0; i < expected.length; i++) {
			assertArrayEquals(expected[i], actual[i], EPS, "segment " + i);
		}
	}

}
