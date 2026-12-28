package micycle.hobbycurves;

import java.util.Arrays;
import java.util.Comparator;

/**
 * Generalises (global) Hobby Curves from paths to trees and other networks: each
 * edge between two knots becomes one cubic bezier curve, and the directions of
 * all curves are solved for together.
 * <p>
 * Where two edges meet, the curve passes smoothly through the knot, as in
 * {@link HobbyCurve}. Where three or more edges meet (a "junction"), no pair of
 * edges is singled out as a through-path. Instead, each curve is drawn both
 * towards the direction it would take if it simply ended at the junction, and
 * towards its place in a fan of equally spaced directions; the balance between
 * the two is set by the junction <i>stiffness</i>. The fan itself is free to
 * rotate. Optionally, curves can also be made to flow through junctions, as a
 * weighted blend of every possible through-path (<i>continuation</i>).
 * <p>
 * A network without junctions is identical to the {@link HobbyCurve} (open or
 * closed) through the same knots, having unit tension and curls. The result does
 * not depend on the order of the knots or edges.
 *
 * @author Michael Carleton
 *
 */
public class HobbyNetwork implements IHobbyCurve {

	/*
	 * Each edge e is split into two half-edges: 2e leaves edges[e][0], and 2e + 1
	 * leaves edges[e][1], so the opposite of half-edge h is h ^ 1.
	 *
	 * The unknowns are delta[h]: the signed angle from the chord of h to the tangent
	 * with which its curve leaves the knot. In Hobby's notation, an edge has theta =
	 * delta[2e] and phi = -delta[2e + 1], and the mock curvature where h leaves its
	 * knot is (2 * delta[h] + delta[h ^ 1]) / length.
	 */

	private static final double DEFAULT_STIFFNESS = 0.5;
	/** Angle (radians) below which changes to the solution are negligible. */
	private static final double TOLERANCE = 1e-12;
	/** Enough to reach the tolerance from any initial error (see solve()). */
	private static final int MAX_SWEEPS = 100;

	private final double[][] bezierParams;

	/**
	 * Creates a network having a moderate junction stiffness (0.5).
	 *
	 * @param knots a 2D array of [x, y] coordinates of the knots
	 * @param edges a 2D array of [i, j] pairs of knot indices, one per edge
	 * @throws IllegalArgumentException if an edge refers to a knot that does not
	 *                                  exist, if its knots coincide, or if an edge
	 *                                  is repeated (in either direction)
	 * @see #HobbyNetwork(double[][], int[][], double)
	 */
	public HobbyNetwork(double[][] knots, int[][] edges) {
		this(knots, edges, DEFAULT_STIFFNESS);
	}

	/**
	 * Creates a network having the given junction stiffness.
	 *
	 * @param knots     a 2D array of [x, y] coordinates of the knots
	 * @param edges     a 2D array of [i, j] pairs of knot indices, one per edge.
	 *                  Edges typically form a tree, but the network may contain
	 *                  cycles and may be disconnected.
	 * @param stiffness how strongly the curves that meet at a junction (a knot
	 *                  having three or more edges) are spread apart, between 0 and
	 *                  1. At 0, each curve ends at the junction independently of the
	 *                  others; at 1, curves leave the junction at exactly equal
	 *                  angles.
	 * @throws IllegalArgumentException if an edge refers to a knot that does not
	 *                                  exist, if its knots coincide, if an edge is
	 *                                  repeated (in either direction), or if the
	 *                                  stiffness is not between 0 and 1
	 */
	public HobbyNetwork(double[][] knots, int[][] edges, double stiffness) {
		this(knots, edges, stiffness, 0);
	}

	/**
	 * Creates a network having the given junction stiffness and continuation.
	 * 
	 * @param knots        a 2D array of [x, y] coordinates of the knots
	 * @param edges        a 2D array of [i, j] pairs of knot indices, one per edge.
	 *                     Edges typically form a tree, but the network may contain
	 *                     cycles and may be disconnected.
	 * @param stiffness    how strongly the curves that meet at a junction are spread
	 *                     apart, between 0 and 1 (see
	 *                     {@link #HobbyNetwork(double[][], int[][], double)}). Has
	 *                     no effect if continuation is 1.
	 * @param continuation how strongly curves flow through junctions, between 0 and
	 *                     1. At 0, junctions are governed by stiffness alone; at 1,
	 *                     by continuation alone. Every pair of edges at a junction
	 *                     is a possible continuation, weighted towards edges that
	 *                     are in line with each other and that lead into long
	 *                     branches, rather than short offshoots.
	 * @throws IllegalArgumentException if an edge refers to a knot that does not
	 *                                  exist, if its knots coincide, if an edge is
	 *                                  repeated (in either direction), or if the
	 *                                  stiffness or continuation is not between 0
	 *                                  and 1
	 */
	public HobbyNetwork(double[][] knots, int[][] edges, double stiffness, double continuation) {
		if (!(stiffness >= 0 && stiffness <= 1)) {
			throw new IllegalArgumentException("Stiffness must be between 0 and 1, but was " + stiffness + ".");
		}
		if (!(continuation >= 0 && continuation <= 1)) {
			throw new IllegalArgumentException("Continuation must be between 0 and 1, but was " + continuation + ".");
		}

		final double[] chord = new double[2 * edges.length]; // direction of each half-edge
		final double[] length = new double[edges.length];
		calculateChords(knots, edges, chord, length);

		final int[][] incident = calculateIncidence(knots.length, edges, chord, length);
		final double[] fan = calculateFans(incident, chord);
		final double[] flow = new double[chord.length];
		final double[][][] pairing = new double[knots.length][][];
		if (continuation > 0) {
			calculatePairings(incident, edges, chord, length, pairing, flow);
		}
		final double[] delta = solve(incident, fan, length, pairing, flow, stiffness, continuation);
		bezierParams = calculateCtrlPts(knots, edges, delta);
	}

	/**
	 * {@inheritDoc}
	 * <p>
	 * There is one curve per edge, in the order that the edges were given. The curve
	 * of edge <code>[i, j]</code> runs from knot <code>i</code> to knot
	 * <code>j</code>.
	 */
	@Override
	public double[][] getBeziers() {
		return bezierParams;
	}

	private static void calculateChords(double[][] knots, int[][] edges, double[] chord, double[] length) {
		for (int e = 0; e < edges.length; e++) {
			final int i = edges[e][0];
			final int j = edges[e][1];
			if (i < 0 || j < 0 || i >= knots.length || j >= knots.length) {
				throw new IllegalArgumentException("Edge " + e + " [" + i + ", " + j + "] refers to a knot that does not exist.");
			}
			final double dx = knots[j][0] - knots[i][0];
			final double dy = knots[j][1] - knots[i][1];
			length[e] = Math.sqrt(dx * dx + dy * dy);
			if (!(length[e] > 0 && length[e] < Double.POSITIVE_INFINITY)) {
				throw new IllegalArgumentException("Edge " + e + " [" + i + ", " + j + "] must have a positive, finite length, but it was " + length[e] + ".");
			}
			// adding 0 turns -0 into 0, so that equal directions always have equal angles
			chord[2 * e] = Math.atan2(dy + 0.0, dx + 0.0);
			chord[2 * e + 1] = Math.atan2(-dy + 0.0, -dx + 0.0);
		}
	}

	/**
	 * Lists the half-edges that leave each knot, in anticlockwise order. Any that
	 * leave in the same direction are ordered by length.
	 */
	private static int[][] calculateIncidence(int numKnots, int[][] edges, double[] chord, double[] length) {
		final int[] degree = new int[numKnots];
		for (int[] edge : edges) {
			degree[edge[0]]++;
			degree[edge[1]]++;
		}
		final Integer[][] incident = new Integer[numKnots][];
		for (int v = 0; v < numKnots; v++) {
			incident[v] = new Integer[degree[v]];
		}
		for (int h = 0; h < chord.length; h++) {
			final int v = edges[h >> 1][h & 1];
			incident[v][--degree[v]] = h;
		}

		// the neighbour only matters if several neighbours coincide
		final Comparator<Integer> anticlockwise = Comparator.<Integer>comparingDouble(h -> chord[h]).thenComparingDouble(h -> length[h >> 1])
				.thenComparingInt(h -> head(edges, h));
		final int[][] sorted = new int[numKnots][];
		final int[] joinedTo = new int[numKnots]; // the last knot (plus 1) found to have each knot as a neighbour
		for (int v = 0; v < numKnots; v++) {
			Arrays.sort(incident[v], anticlockwise);
			sorted[v] = new int[incident[v].length];
			for (int r = 0; r < sorted[v].length; r++) {
				sorted[v][r] = incident[v][r];
				final int neighbour = head(edges, sorted[v][r]);
				if (joinedTo[neighbour] == v + 1) {
					throw new IllegalArgumentException("Knots " + v + " and " + neighbour + " are joined by more than one edge.");
				}
				joinedTo[neighbour] = v + 1;
			}
		}
		return sorted;
	}

	/** The knot that a half-edge leads to. */
	private static int head(int[][] edges, int halfEdge) {
		return edges[halfEdge >> 1][1 - (halfEdge & 1)];
	}

	/**
	 * Fits a fan of equally spaced directions to the chords that leave each knot, by
	 * least squares, and returns the angle from each chord to its place in the fan.
	 * These sum to zero around each knot. At a knot having two edges they are plus
	 * and minus half of the turning angle.
	 */
	private static double[] calculateFans(int[][] incident, double[] chord) {
		final double[] fan = new double[chord.length];
		for (int[] star : incident) {
			final double spacing = 2 * Math.PI / star.length;
			double rotation = 0;
			for (int r = 0; r < star.length; r++) {
				rotation += (chord[star[r]] - r * spacing) / star.length;
			}
			for (int r = 0; r < star.length; r++) {
				fan[star[r]] = rotation + r * spacing - chord[star[r]];
			}
		}
		return fan;
	}

	/**
	 * Decides how much each pair of edges at each junction continues into the other.
	 * <p>
	 * If a and b were the only edges at a knot, then its equations would give
	 * <p>
	 * <code>delta[a] = t * turn - ((1 - t) * delta[a ^ 1] + t * delta[b ^ 1]) / 2</code>
	 * <p>
	 * where <code>t = length[a] / (length[a] + length[b])</code>, and turn is the
	 * angle at a by which the two chords are out of line. With t = 0, this is
	 * instead the equation of a curve that ends at the knot. A blend of
	 * continuations is therefore described by the blended values of t and t * turn.
	 * <p>
	 * Each pair is weighted by <code>alignment^4 * (reach[a] * reach[b])^2</code>. The
	 * powers were chosen by eye: lower powers leave visible kinks along the main
	 * branch of a tree having many offshoots, and higher powers approach an abrupt
	 * choice of one continuation.
	 *
	 * @param pairing receives, for each junction, a matrix of t (row a, column b)
	 *                multiplied by the share of a that continues into b. Rows sum to
	 *                at most 1.
	 * @param flow    receives, for each half-edge a at a junction, the sum of
	 *                pairing * turn over each b
	 */
	private static void calculatePairings(int[][] incident, int[][] edges, double[] chord, double[] length, double[][][] pairing, double[] flow) {
		final double[] reach = calculateReach(incident, edges, length);
		for (int v = 0; v < incident.length; v++) {
			final int[] star = incident[v];
			final int k = star.length;
			if (k < 3) {
				continue;
			}
			double maxReach = 0; // reaches are taken relative to this, so that the weights can't overflow
			for (int h : star) {
				maxReach = Math.max(maxReach, reach[h]);
			}
			final double[][] weight = new double[k][k];
			final double[] total = new double[k];
			for (int a = 0; a < k; a++) {
				for (int b = 0; b < a; b++) {
					// 1 if the chords are in line, falling to 0 if they double back
					final double sin = Math.sin((chord[star[a]] - chord[star[b]]) / 2);
					final double alignment = sin * sin;
					final double rootW = alignment * alignment * (reach[star[a]] / maxReach) * (reach[star[b]] / maxReach);
					final double w = rootW * rootW;
					weight[a][b] = weight[b][a] = w;
					total[a] += w;
					total[b] += w;
				}
			}
			for (int a = 0; a < k; a++) {
				for (int b = 0; b < a; b++) {
					if (weight[a][b] > 0) {
						// the share is mutual, and the shares of an edge sum to at most 1
						final double share = weight[a][b] / Math.max(total[a], total[b]);
						final double la = length[star[a] >> 1], lb = length[star[b] >> 1];
						weight[a][b] = share * la / (la + lb);
						weight[b][a] = share * lb / (la + lb);
						final double turn = Math.PI - (chord[star[a]] - chord[star[b]]); // edges are sorted, so within [-pi, pi]
						flow[star[a]] += weight[a][b] * turn;
						flow[star[b]] -= weight[b][a] * turn;
					}
				}
			}
			pairing[v] = weight;
		}
	}

	/**
	 * Calculates the length of the longest walk that sets out along each half-edge
	 * without ever turning back. In a tree, this is the longest path.
	 * <p>
	 * A walk that can enter a cycle has no longest length (and the longest path that
	 * doesn't repeat a knot is NP-hard to find), so the total length of the connected
	 * component is used instead. No path is longer than this, so edges that lead to
	 * cycles are always favoured over branches that end, and are otherwise told apart
	 * by their alignment only.
	 */
	private static double[] calculateReach(int[][] incident, int[][] edges, double[] length) {
		final double[] reach = new double[2 * length.length];

		// reach[h] follows from the other half-edges that leave the head of h, so work
		// inwards from the ends of branches (and then back out)
		final int[] queue = new int[reach.length];
		final boolean[] queued = new boolean[reach.length], done = new boolean[reach.length];
		int tail = 0;
		final int[] remaining = new int[incident.length]; // half-edges that aren't done, per knot
		final double[] longest = new double[incident.length], secondLongest = new double[incident.length];
		for (int v = 0; v < incident.length; v++) {
			remaining[v] = incident[v].length;
			if (remaining[v] == 1) {
				final int h = incident[v][0] ^ 1;
				reach[h] = length[h >> 1];
				queued[h] = true;
				queue[tail++] = h;
			}
		}
		for (int i = 0; i < tail; i++) {
			final int p = queue[i];
			final int v = head(edges, p ^ 1);
			done[p] = true;
			remaining[v]--;
			if (reach[p] > longest[v]) {
				secondLongest[v] = longest[v];
				longest[v] = reach[p];
			} else {
				secondLongest[v] = Math.max(secondLongest[v], reach[p]);
			}
			if (remaining[v] > 1) {
				continue;
			}
			for (int g : incident[v]) {
				final int h = g ^ 1;
				if (!queued[h] && (remaining[v] == 0 || !done[g])) {
					reach[h] = length[h >> 1] + (done[g] && reach[g] == longest[v] ? secondLongest[v] : longest[v]);
					queued[h] = true;
					queue[tail++] = h;
				}
			}
		}

		if (tail < reach.length) { // the remaining half-edges lead to cycles
			final double[] componentLength = calculateComponentLengths(incident, edges, length);
			for (int h = 0; h < reach.length; h++) {
				if (!queued[h]) {
					reach[h] = componentLength[head(edges, h)];
				}
			}
		}
		return reach;
	}

	/**
	 * Calculates the total length of the edges in the connected component of each
	 * knot.
	 */
	private static double[] calculateComponentLengths(int[][] incident, int[][] edges, double[] length) {
		final double[] componentLength = new double[incident.length];
		final boolean[] visited = new boolean[incident.length];
		final int[] queue = new int[incident.length];
		int tail = 0;
		for (int root = 0; root < incident.length; root++) {
			if (visited[root]) {
				continue;
			}
			final int start = tail;
			double total = 0;
			visited[root] = true;
			queue[tail++] = root;
			for (int i = start; i < tail; i++) {
				for (int h : incident[queue[i]]) {
					total += length[h >> 1] / 2; // each edge is met from both ends
					final int v = head(edges, h);
					if (!visited[v]) {
						visited[v] = true;
						queue[tail++] = v;
					}
				}
			}
			for (int i = start; i < tail; i++) {
				componentLength[queue[i]] = total;
			}
		}
		return componentLength;
	}

	/**
	 * Solves for every delta by repeatedly visiting each knot and solving its own
	 * equations exactly, given the current deltas at the far ends of its edges.
	 * <p>
	 * An error of at most x at the far ends leaves an error of at most x/2 at the
	 * knot (or x, at the end of a branch, whose neighbour then halves it), whatever
	 * the geometry and parameters (blending with fixed weights preserves the bound).
	 * The error therefore at least halves every two sweeps, so the number of sweeps
	 * is bounded, and the solution is unique even if there are cycles.
	 * <p>
	 * The one exception is an edge that is joined to no others: both of its ends give
	 * the same equation, so its solution is not unique. The initial values already
	 * satisfy it, and leave the edge straight.
	 * <p>
	 * Each sweep takes time linear in the size of the network, except that
	 * continuation takes time (and memory) quadratic in the degree of each junction.
	 */
	private static double[] solve(int[][] incident, double[] fan, double[] length, double[][][] pairing, double[] flow, double stiffness, double continuation) {
		final double[] delta = new double[fan.length];
		double change = Double.POSITIVE_INFINITY;
		for (int sweep = 0; sweep < MAX_SWEEPS && change > TOLERANCE; sweep++) {
			change = 0;
			for (int v = 0; v < incident.length; v++) {
				final int[] star = incident[v];
				if (star.length == 1) {
					// unit curl: the mock curvatures at both ends of the curve are equal
					change = Math.max(change, update(delta, star[0], -delta[star[0] ^ 1]));
				} else if (star.length == 2) {
					// the tangents are opposite, and the mock curvatures on either side match
					final int a = star[0], b = star[1];
					final double la = length[a >> 1], lb = length[b >> 1];
					final double rotation = -(lb * (2 * fan[a] + delta[a ^ 1]) + la * (2 * fan[b] + delta[b ^ 1])) / (2 * (la + lb));
					change = Math.max(change, update(delta, a, rotation + fan[a]));
					change = Math.max(change, update(delta, b, rotation + fan[b]));
				} else if (star.length > 2) {
					change = Math.max(change, solveJunction(star, fan, pairing[v], flow, delta, stiffness, continuation));
				}
			}
		}
		if (!(change <= TOLERANCE)) { // or is NaN; not expected for any valid input
			throw new ArithmeticException("The directions of the curves could not be solved for.");
		}
		return delta;
	}

	/**
	 * Solves a junction. With <code>m = 2 * delta[h] + delta[h ^ 1]</code> (the
	 * bending of a curve, deliberately not divided by its length, so that short
	 * edges do not dominate), the equations are
	 * <p>
	 * <code>(1 - stiffness) * m + stiffness * (delta[h] - fan[h] - rotation) = 0</code>
	 * <p>
	 * for each half-edge, and that the sum of m is zero. Summing the former gives
	 * the rotation of the fan, from which each delta follows. These deltas are then
	 * blended with those given by the junction's continuations.
	 */
	private static double solveJunction(int[] star, double[] fan, double[][] pairing, double[] flow, double[] delta, double stiffness, double continuation) {
		double rotation = 0;
		for (int h : star) {
			rotation -= delta[h ^ 1];
		}
		rotation /= 2 * star.length;

		double change = 0;
		for (int a = 0; a < star.length; a++) {
			final int h = star[a];
			double value = (stiffness * (fan[h] + rotation) - (1 - stiffness) * delta[h ^ 1]) / (2 - stiffness);
			if (continuation > 0) {
				double through = flow[h] - delta[h ^ 1] / 2;
				for (int b = 0; b < star.length; b++) {
					through += pairing[a][b] * (delta[h ^ 1] - delta[star[b] ^ 1]) / 2;
				}
				value += continuation * (through - value);
			}
			change = Math.max(change, update(delta, h, value));
		}
		return change;
	}

	/** Sets a delta and returns the size of the change. */
	private static double update(double[] delta, int h, double value) {
		final double change = Math.abs(value - delta[h]);
		delta[h] = value;
		return change;
	}

	private static double[][] calculateCtrlPts(double[][] knots, int[][] edges, double[] delta) {
		final double[][] beziers = new double[edges.length][];
		for (int e = 0; e < edges.length; e++) {
			final double[] a = knots[edges[e][0]];
			final double[] b = knots[edges[e][1]];
			final double sinTheta = Math.sin(delta[2 * e]), cosTheta = Math.cos(delta[2 * e]);
			final double sinPhi = -Math.sin(delta[2 * e + 1]), cosPhi = Math.cos(delta[2 * e + 1]);
			final double rho = HobbyCurve.velocity(sinTheta, cosTheta, sinPhi, cosPhi) / 3;
			final double sigma = HobbyCurve.velocity(sinPhi, cosPhi, sinTheta, cosTheta) / 3;

			final double dx = b[0] - a[0];
			final double dy = b[1] - a[1];
			beziers[e] = new double[] { a[0], a[1], //
					a[0] + rho * (dx * cosTheta - dy * sinTheta), a[1] + rho * (dy * cosTheta + dx * sinTheta), //
					b[0] - sigma * (dx * cosPhi + dy * sinPhi), b[1] - sigma * (dy * cosPhi - dx * sinPhi), //
					b[0], b[1] };
		}
		return beziers;
	}

}
