package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Places heteroatoms on the skeleton of a von Baeyer or spiro ring system named after a chain of a single element (P-23.4, P-24.2.4.2),
 * e.g. bicyclo[4.2.1]nonasilane, or of two alternating elements (P-23.5, P-24.2.4.3), e.g. bicyclo[3.3.1]tetrasiloxane
 */
class HeteroatomRingBuilder {

	private HeteroatomRingBuilder() {
	}

	/**
	 * Splits the SMILES of an unbranched chain into its atoms
	 * @param chainSmiles
	 * @return
	 */
	static List<String> splitChainIntoAtoms(String chainSmiles) {
		List<String> atoms = new ArrayList<>();
		for (int i = 0, len = chainSmiles.length(); i < len; i++) {
			int start = i;
			if (chainSmiles.charAt(i) == '[') {
				i = chainSmiles.indexOf(']', i);
			}
			else if (i + 1 < len && Character.isLowerCase(chainSmiles.charAt(i + 1))) {
				i++;
			}
			atoms.add(chainSmiles.substring(start, i + 1));
		}
		return atoms;
	}

	/**
	 * Replaces the nth carbon atom of skeletonSmiles by the nth given atom
	 * @param skeletonSmiles
	 * @param atoms
	 * @return
	 */
	static String substituteAtoms(String skeletonSmiles, List<String> atoms) {
		StringBuilder sb = new StringBuilder();
		int atomIndex = 0;
		for (int i = 0, len = skeletonSmiles.length(); i < len; i++) {
			char ch = skeletonSmiles.charAt(i);
			if (ch == 'C') {
				sb.append(atoms.get(atomIndex++));
			}
			else {
				sb.append(ch);
			}
		}
		return sb.toString();
	}

	/**
	 * Determines the atoms of a ring system in which every atom is bonded only to atoms of the other element.
	 * The multiplier of the name is the number of atoms of the element that is cited first
	 * @param skeletonSmiles The skeleton as carbon atoms, in locant order
	 * @param citedFirst
	 * @param citedLast
	 * @param numberOfCitedFirst
	 * @param atomAtPosition1 The element that a prefix e.g. 1N- places at position 1, or null
	 * @return
	 * @throws ComponentGenerationException
	 */
	static List<String> alternateAtoms(String skeletonSmiles, String citedFirst, String citedLast, int numberOfCitedFirst, String atomAtPosition1) throws ComponentGenerationException {
		boolean[] sameAsPosition1 = findAtomsAlikePosition1(skeletonSmiles);
		int alike = 0;
		for (boolean same : sameAsPosition1) {
			if (same) {
				alike++;
			}
		}
		boolean citedFirstCanBeAt1 = alike == numberOfCitedFirst;
		boolean citedLastCanBeAt1 = sameAsPosition1.length - alike == numberOfCitedFirst;
		if (atomAtPosition1 != null) {
			citedFirstCanBeAt1 &= atomAtPosition1.equals(citedFirst);
			citedLastCanBeAt1 &= atomAtPosition1.equals(citedLast);
		}
		if (citedFirstCanBeAt1 == citedLastCanBeAt1) {
			throw new ComponentGenerationException(citedFirstCanBeAt1 ?
					"The name does not say which element is at position 1 of a ring system of alternating heteroatoms" :
					"Disagreement between ring system descriptor and number of heteroatoms: " + numberOfCitedFirst);
		}
		List<String> atoms = new ArrayList<>();
		for (boolean same : sameAsPosition1) {
			atoms.add(same == citedFirstCanBeAt1 ? citedFirst : citedLast);
		}
		return atoms;
	}

	/**
	 * Colours the skeleton in two colours such that no two neighbours are alike
	 */
	private static boolean[] findAtomsAlikePosition1(String skeletonSmiles) throws ComponentGenerationException {
		List<List<Integer>> neighbours = getNeighbours(skeletonSmiles);
		Boolean[] colours = new Boolean[neighbours.size()];
		colours[0] = true;
		Deque<Integer> toVisit = new ArrayDeque<>();
		toVisit.add(0);
		while (!toVisit.isEmpty()) {
			int atom = toVisit.removeFirst();
			for (int neighbour : neighbours.get(atom)) {
				if (colours[neighbour] == null) {
					colours[neighbour] = !colours[atom];
					toVisit.add(neighbour);
				}
				else if (colours[neighbour].equals(colours[atom])) {
					throw new ComponentGenerationException("Heteroatoms cannot alternate in a ring system that contains a ring with an odd number of atoms");
				}
			}
		}
		boolean[] result = new boolean[colours.length];
		for (int i = 0; i < colours.length; i++) {
			result[i] = colours[i];
		}
		return result;
	}

	/**
	 * Reads the subset of SMILES used for skeletons: carbon atoms, branches, ring closures and dots
	 */
	private static List<List<Integer>> getNeighbours(String skeletonSmiles) throws ComponentGenerationException {
		List<List<Integer>> neighbours = new ArrayList<>();
		Map<Integer, Integer> ringOpenings = new HashMap<>();
		Deque<Integer> branchPoints = new ArrayDeque<>();
		int previous = -1;
		for (int i = 0, len = skeletonSmiles.length(); i < len; i++) {
			char ch = skeletonSmiles.charAt(i);
			if (ch == 'C') {
				neighbours.add(new ArrayList<>());
				int atom = neighbours.size() - 1;
				if (previous >= 0) {
					connect(neighbours, previous, atom);
				}
				previous = atom;
			}
			else if (ch == '(') {
				branchPoints.push(previous);
			}
			else if (ch == ')') {
				if (branchPoints.isEmpty()) {
					throw new ComponentGenerationException("Malformed ring system descriptor");
				}
				previous = branchPoints.pop();
			}
			else if (ch == '.') {
				previous = -1;
			}
			else {
				int closure;
				if (ch == '%') {
					closure = Integer.parseInt(skeletonSmiles.substring(i + 1, i + 3));
					i += 2;
				}
				else {
					closure = Character.getNumericValue(ch);
				}
				Integer partner = ringOpenings.remove(closure);
				if (partner == null) {
					ringOpenings.put(closure, previous);
				}
				else {
					connect(neighbours, partner, previous);
				}
			}
		}
		return neighbours;
	}

	private static void connect(List<List<Integer>> neighbours, int atom1, int atom2) {
		neighbours.get(atom1).add(atom2);
		neighbours.get(atom2).add(atom1);
	}
}
