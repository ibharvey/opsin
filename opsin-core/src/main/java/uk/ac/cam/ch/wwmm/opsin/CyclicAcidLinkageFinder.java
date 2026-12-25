package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Determines which carboxylic acid groups of a polyacid are linked in cyclic anhydrides and imides when this is not specified
 * e.g. naphthalene-1,4,5,8-tetracarboxylic dianhydride can only be the 1,8:4,5-dianhydride
 */
class CyclicAcidLinkageFinder {

	private CyclicAcidLinkageFinder() {
	}

	/**
	 * Finds the pairs of acid groups that could be linked, by one atom, to form the given number of five and six-membered rings
	 * @param acidAtoms The hydroxy oxygens of the acids
	 * @param linkages The number of rings to form
	 * @return The pairs of hydroxy oxygens, or null if there isn't exactly one way of forming the rings
	 */
	static List<Atom[]> findLinkages(List<Atom> acidAtoms, int linkages) {
		List<Atom[]> possibleLinkages = new ArrayList<>();
		for (int i = 0; i < acidAtoms.size(); i++) {
			for (int j = i + 1; j < acidAtoms.size(); j++) {
				if (canFormRing(acidAtoms.get(i), acidAtoms.get(j))) {
					possibleLinkages.add(new Atom[] {acidAtoms.get(i), acidAtoms.get(j)});
				}
			}
		}
		if (linkages < 1 || acidAtoms.size() > 8) {
			return null;
		}
		List<List<Atom[]>> solutions = new ArrayList<>();
		findSolutions(possibleLinkages, 0, linkages, new ArrayList<Atom[]>(), solutions);
		return solutions.size() == 1 ? solutions.get(0) : null;
	}

	private static void findSolutions(List<Atom[]> possibleLinkages, int index, int linkages, List<Atom[]> chosen, List<List<Atom[]>> solutions) {
		if (chosen.size() == linkages) {
			solutions.add(new ArrayList<>(chosen));
			return;
		}
		for (int i = index; i < possibleLinkages.size(); i++) {
			Atom[] linkage = possibleLinkages.get(i);
			boolean alreadyUsed = false;
			for (Atom[] chosenLinkage : chosen) {
				for (Atom atom : chosenLinkage) {
					alreadyUsed |= atom == linkage[0] || atom == linkage[1];
				}
			}
			if (!alreadyUsed) {
				chosen.add(linkage);
				findSolutions(possibleLinkages, i + 1, linkages, chosen, solutions);
				chosen.remove(chosen.size() - 1);
			}
		}
	}

	private static boolean canFormRing(Atom acidAtom1, Atom acidAtom2) {
		Atom acidCarbon1 = getAcidCarbon(acidAtom1);
		Atom acidCarbon2 = getAcidCarbon(acidAtom2);
		if (acidCarbon1 == null || acidCarbon2 == null || acidCarbon1 == acidCarbon2) {
			return false;
		}
		List<Atom> path = getShortestPath(acidCarbon1, acidCarbon2, null);
		if (path == null) {
			return false;
		}
		if (path.size() == 4) {//e.g. benzene-1,2-dicarboxylic acid
			return true;
		}
		if (path.size() == 5) {//e.g. pentanedioic acid or naphthalene-1,8-dicarboxylic acid
			//1,3 positions of the same ring e.g. those of benzene-1,3-dicarboxylic acid are not linked
			List<Atom> otherPath = getShortestPath(path.get(1), path.get(3), path.get(2));
			return otherPath == null || otherPath.size() + 1 > 8;
		}
		return false;
	}

	private static Atom getAcidCarbon(Atom acidAtom) {
		if (acidAtom.getElement() != ChemEl.O || acidAtom.getBondCount() != 1 || acidAtom.getCharge() != 0) {
			return null;
		}
		Atom carbon = acidAtom.getAtomNeighbours().get(0);
		return carbon.getElement() == ChemEl.C && getCarbonylOxygen(acidAtom) != null ? carbon : null;
	}

	/**
	 * Gets the oxygen that is double bonded to the same atom as the hydroxy oxygen of an acid, or null if there isn't one
	 * @param acidAtom
	 * @return
	 */
	static Atom getCarbonylOxygen(Atom acidAtom) {
		for (Bond bond : acidAtom.getFirstBond().getOtherAtom(acidAtom).getBonds()) {
			Atom atom = bond.getOtherAtom(acidAtom.getFirstBond().getOtherAtom(acidAtom));
			if (bond.getOrder() == 2 && atom.getElement() == ChemEl.O) {
				return atom;
			}
		}
		return null;
	}

	private static List<Atom> getShortestPath(Atom start, Atom end, Atom atomToAvoid) {
		Map<Atom, Atom> previous = new HashMap<>();
		previous.put(start, null);
		Deque<Atom> toVisit = new ArrayDeque<>();
		toVisit.add(start);
		while (!previous.containsKey(end)) {
			Atom atom = toVisit.poll();
			if (atom == null) {
				return null;
			}
			for (Atom neighbour : atom.getAtomNeighbours()) {
				if (neighbour != atomToAvoid && !previous.containsKey(neighbour)) {
					previous.put(neighbour, atom);
					toVisit.add(neighbour);
				}
			}
		}
		List<Atom> path = new ArrayList<>();
		for (Atom atom = end; atom != null; atom = previous.get(atom)) {
			path.add(atom);
		}
		Collections.reverse(path);
		return path;
	}
}
