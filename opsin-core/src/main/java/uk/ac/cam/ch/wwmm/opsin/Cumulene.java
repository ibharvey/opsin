package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Deque;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Holds information about a chain of two or more cumulated double bonds that can possess stereochemistry.
 * If the number of double bonds is even (e.g. an allene) the groups at one end are perpendicular to those at the other: the chain is a chirality axis (M/P).
 * If it is odd all four groups are in one plane, and the chain has cis/trans isomers (E/Z) like those of a double bond
 */
class Cumulene {
	/**The atoms of the chain, from one terminal atom to the other*/
	private final List<Atom> chain;
	private final boolean constitutionallyStereogenic;

	private Cumulene(List<Atom> chain, boolean constitutionallyStereogenic) {
		this.chain = chain;
		this.constitutionallyStereogenic = constitutionallyStereogenic;
	}

	List<Atom> getChain() {
		return chain;
	}

	private Atom getFirstTerminus() {
		return chain.get(0);
	}

	private Atom getLastTerminus() {
		return chain.get(chain.size() - 1);
	}

	/**
	 * Does the chain have an even number of double bonds i.e. axial chirality rather than cis/trans isomerism
	 * @return
	 */
	boolean isAxiallyChiral() {
		return chain.size() % 2 == 1;
	}

	/**
	 * Are the two groups at each end constitutionally different,
	 * or do they only differ in the configuration of the stereocentres they contain
	 * @return
	 */
	boolean isConstitutionallyStereogenic() {
		return constitutionallyStereogenic;
	}

	/**
	 * The atom on which the configuration of an axially chiral cumulene is stored
	 * @return
	 */
	Atom getCentralAtom() {
		if (!isAxiallyChiral()) {
			throw new IllegalStateException("OPSIN bug: cumulene does not have a central atom");
		}
		return chain.get(chain.size() / 2);
	}

	/**
	 * The bond on which the configuration of a cumulene with cis/trans isomerism is stored
	 * @return
	 */
	Bond getCentralBond() {
		if (isAxiallyChiral()) {
			throw new IllegalStateException("OPSIN bug: cumulene does not have a central bond");
		}
		return chain.get(chain.size() / 2 - 1).getBondToAtom(chain.get(chain.size() / 2));
	}

	/**
	 * Sets the configuration of an axially chiral cumulene.
	 * The four groups are the corners of an elongated tetrahedron, so M (=Ra) is the configuration that would be R
	 * with the groups at one end ranking above those of the other.
	 * The 2nd and 3rd atoms of the atomRefs4 are attached to one terminal atom, the 4th and 1st to the other
	 * @param isM
	 * @param stereoGroup
	 * @param cipLabeller Ranks groups that only differ in configuration (m/p). If null only CIP rules 1 and 2 are used
	 * @throws CipOrderingException
	 */
	void setAxialChirality(boolean isM, StereoGroup stereoGroup, CipLabeller cipLabeller) throws CipOrderingException {
		Atom nextToFirst = chain.get(1);
		Atom nextToLast = chain.get(chain.size() - 2);
		List<Atom> groups1 = cipLabeller != null ? cipLabeller.getLigandsInCipOrder(getFirstTerminus(), nextToFirst) : getGroupsInCipOrder(getFirstTerminus(), nextToFirst);
		List<Atom> groups2 = cipLabeller != null ? cipLabeller.getLigandsInCipOrder(getLastTerminus(), nextToLast) : getGroupsInCipOrder(getLastTerminus(), nextToLast);
		Atom[] atomRefs4 = new Atom[] {groups2.get(0), groups1.get(1), groups1.get(0), groups2.get(1)};
		getCentralAtom().setAtomParity(atomRefs4, isM ? -1 : 1);
		getCentralAtom().setStereoGroup(stereoGroup);
	}

	/**
	 * Sets the configuration of a cumulene with cis/trans isomerism, according to whether
	 * the higher priority groups at each end are on the same side
	 * @param cisOrTrans
	 * @throws CipOrderingException
	 */
	void setCisTrans(BondStereo.BondStereoValue cisOrTrans) throws CipOrderingException {
		Atom higherPriority1 = getGroupsInCipOrder(getFirstTerminus(), chain.get(1)).get(1);
		Atom higherPriority2 = getGroupsInCipOrder(getLastTerminus(), chain.get(chain.size() - 2)).get(1);
		getCentralBond().setBondStereoElement(new Atom[] {higherPriority1, getFirstTerminus(), getLastTerminus(), higherPriority2}, cisOrTrans);
	}

	private static List<Atom> getGroupsInCipOrder(Atom terminus, Atom nextInChain) throws CipOrderingException {
		return new CipSequenceRules(terminus).getNeighbouringAtomsInCipOrderIgnoringGivenNeighbour(nextInChain);
	}

	/**
	 * cis/trans is only unambiguous if there is a hydrogen at both ends
	 * @return
	 */
	boolean hasHydrogenAtBothEnds() {
		return hasHydrogen(getFirstTerminus()) && hasHydrogen(getLastTerminus());
	}

	private static boolean hasHydrogen(Atom atom) {
		for (Atom neighbour : atom.getAtomNeighbours()) {
			if (neighbour.getElement() == ChemEl.H) {
				return true;
			}
		}
		return false;
	}

	/**
	 * Does the given atom, or pair of atoms if the locant was compound, identify this cumulene.
	 * An atom within the chain may only be used for axial chirality as an E/Z locant is always that of a terminal atom.
	 * The second atom of a compound locant is the other terminal atom, or the next atom in the chain
	 * @param atom
	 * @param secondAtom may be null
	 * @return
	 */
	boolean isReferredToBy(Atom atom, Atom secondAtom) {
		int index = chain.indexOf(atom);
		if (index == -1) {
			return false;
		}
		int last = chain.size() - 1;
		boolean isTerminus = index == 0 || index == last;
		if (secondAtom == null) {
			return isTerminus || isAxiallyChiral();
		}
		int secondIndex = chain.indexOf(secondAtom);
		return isTerminus && (secondIndex == last - index || secondIndex == (index == 0 ? 1 : last - 1));
	}

	/**
	 * Finds chains of cumulated double bonds between carbon atoms with two different groups on each terminal atom
	 * @param bonds
	 * @param stereoAnalyser used to determine whether groups are different
	 * @param stereoCentres
	 * @return
	 */
	static List<Cumulene> findCumulenes(Collection<Bond> bonds, StereoAnalyser stereoAnalyser, Set<Atom> stereoCentres) {
		List<Cumulene> cumulenes = new ArrayList<>();
		Set<Atom> visitedTermini = new HashSet<>();
		for (Bond bond : bonds) {
			if (bond.getOrder() != 2) {
				continue;
			}
			for (Atom terminus : new Atom[] {bond.getFromAtom(), bond.getToAtom()}) {
				if (!isTerminus(terminus) || visitedTermini.contains(terminus)) {
					continue;
				}
				List<Atom> chain = new ArrayList<>();
				Atom previous = terminus;
				Atom current = bond.getOtherAtom(terminus);
				chain.add(terminus);
				while (isWithinChain(current)) {
					chain.add(current);
					Atom next = current.getAtomNeighbours().get(0) == previous ? current.getAtomNeighbours().get(1) : current.getAtomNeighbours().get(0);
					previous = current;
					current = next;
				}
				if (chain.size() == 1 || !isTerminus(current)) {
					continue;
				}
				chain.add(current);
				visitedTermini.add(terminus);
				visitedTermini.add(current);
				if (isInSmallRing(chain)) {
					continue;
				}
				List<Atom> groups1 = terminus.getAtomNeighbours();
				groups1.remove(chain.get(1));
				List<Atom> groups2 = current.getAtomNeighbours();
				groups2.remove(previous);
				boolean different1 = areConstitutionallyDifferent(groups1, stereoAnalyser);
				boolean different2 = areConstitutionallyDifferent(groups2, stereoAnalyser);
				if ((different1 || hasStereoCentre(groups1, terminus, stereoCentres)) &&
						(different2 || hasStereoCentre(groups2, current, stereoCentres))) {
					cumulenes.add(new Cumulene(chain, different1 && different2));
				}
			}
		}
		return cumulenes;
	}

	private static boolean isTerminus(Atom atom) {
		return atom.getElement() == ChemEl.C && atom.getBondCount() == 3;
	}

	private static boolean isWithinChain(Atom atom) {
		if (atom.getElement() != ChemEl.C || atom.getBondCount() != 2) {
			return false;
		}
		for (Bond bond : atom.getBonds()) {
			if (bond.getOrder() != 2) {
				return false;
			}
		}
		return true;
	}

	private static boolean isInSmallRing(List<Atom> chain) {
		for (int i = 1; i < chain.size(); i++) {
			if (!FragmentTools.notIn6MemberOrSmallerRing(chain.get(i - 1).getBondToAtom(chain.get(i)))) {
				return true;
			}
		}
		return false;
	}

	private static boolean areConstitutionallyDifferent(List<Atom> groups, StereoAnalyser stereoAnalyser) {
		return !stereoAnalyser.getAtomEnvironmentNumber(groups.get(0)).equals(stereoAnalyser.getAtomEnvironmentNumber(groups.get(1)));
	}

	private static boolean hasStereoCentre(List<Atom> groups, Atom terminus, Set<Atom> stereoCentres) {
		Set<Atom> visited = new HashSet<>(groups);
		visited.add(terminus);
		Deque<Atom> stack = new ArrayDeque<>(groups);
		while (!stack.isEmpty()) {
			Atom atom = stack.removeLast();
			if (stereoCentres.contains(atom)) {
				return true;
			}
			for (Atom neighbour : atom.getAtomNeighbours()) {
				if (visited.add(neighbour)) {
					stack.add(neighbour);
				}
			}
		}
		return false;
	}
}
