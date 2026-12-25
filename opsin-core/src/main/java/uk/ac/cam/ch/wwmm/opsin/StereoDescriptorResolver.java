package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Deque;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import uk.ac.cam.ch.wwmm.opsin.CipLabeller.Descriptor;

/**
 * Finds the configuration described by stereodescriptors for which CIP rules 3-5 are required.
 *
 * With these rules the ranking of the ligands of one stereogenic unit depends on the configuration of others. Often these are already known
 * e.g. the 3s of (2R,3s,4S)-pentane-2,3,4-triol, but they may be mutually dependent e.g. (1r,4r)-cyclohexane-1,4-diol.
 * In the latter case all combinations of configurations are considered, keeping those where the resultant descriptors are those that were given.
 * The descriptors are only accepted if this identifies a single structure
 */
class StereoDescriptorResolver {

	/** A stereogenic unit, and the descriptor it was given in the name. Either atom or bond is null */
	private static class DescribedUnit {
		private final Atom atom;
		private final Bond bond;
		private final Descriptor descriptor;
		/** Was the configuration determined from the descriptor, rather than being one of the possibilities */
		private boolean settled = false;

		private DescribedUnit(Atom atom, Bond bond, Descriptor descriptor) {
			this.atom = atom;
			this.bond = bond;
			this.descriptor = descriptor;
		}
	}

	private static final int MAX_COMBINATIONS = 5000;
	private static final int MAX_MAPPING_STEPS = 100000;

	private final StereoAnalyser stereoAnalyser;
	private CipLabeller labeller;
	private final List<DescribedUnit> units = new ArrayList<>();
	/** The configurations of the units in the first structure found */
	private int[] solution = null;
	private boolean dependsOnUnspecifiedStereochemistry = false;
	private int combinationsConsidered = 0;

	/**
	 * @param stereoAnalyser The analysis of the structure for which stereochemistry is being assigned
	 */
	StereoDescriptorResolver(StereoAnalyser stereoAnalyser) {
		this.stereoAnalyser = stereoAnalyser;
	}

	/**
	 * @param atom
	 * @param descriptor R, S, r or s
	 */
	void addDescriptor(Atom atom, String descriptor) {
		units.add(new DescribedUnit(atom, null, Descriptor.valueOf(descriptor)));
	}

	/**
	 * @param bond
	 * @param descriptor E, Z, seqCis or seqTrans
	 */
	void addDescriptor(Bond bond, String descriptor) {
		units.add(new DescribedUnit(null, bond, Descriptor.valueOf(descriptor)));
	}

	/**
	 * Applies the configuration corresponding to the descriptors to the atoms and bonds
	 * All stereochemistry that does not need this class should already have been applied
	 * @throws StereochemistryException If the descriptors do not correspond to exactly one structure
	 */
	void resolve() throws StereochemistryException {
		labeller = new CipLabeller(stereoAnalyser.getAtoms(), stereoAnalyser.getBonds());
		for (DescribedUnit unit : units) {
			if (unit.atom != null ? !labeller.isPossibleStereoUnit(unit.atom) : !labeller.isPossibleStereoUnit(unit.bond)) {
				throw new StereochemistryException("Stereodescriptor " + unit.descriptor + " was given to an atom or bond that cannot be stereogenic");
			}
			setConfiguration(unit, 0);
		}
		findConfigurations();
		if (solution == null) {
			if (dependsOnUnspecifiedStereochemistry) {
				throw new StereochemistryException("Failed to assign CIP stereochemistry, descriptors depend on stereochemistry that was not specified");
			}
			throw new StereochemistryException("Failed to assign CIP stereochemistry, no structure has the specified descriptors");
		}
		for (int i = 0; i < solution.length; i++) {
			DescribedUnit unit = units.get(i);
			setConfiguration(unit, solution[i]);
			if (unit.atom != null) {
				labeller.applyConfiguration(unit.atom);
			}
			else {
				labeller.applyConfiguration(unit.bond);
			}
		}
	}

	private int getConfiguration(DescribedUnit unit) {
		return unit.atom != null ? labeller.getConfiguration(unit.atom) : labeller.getConfiguration(unit.bond);
	}

	private void setConfiguration(DescribedUnit unit, int configuration) {
		if (unit.atom != null) {
			labeller.setConfiguration(unit.atom, configuration);
		}
		else {
			labeller.setConfiguration(unit.bond, configuration);
		}
	}

	private Descriptor getDescriptor(DescribedUnit unit) throws CipOrderingException {
		return unit.atom != null ? labeller.getDescriptor(unit.atom) : labeller.getDescriptor(unit.bond);
	}

	/**
	 * Assigns the configurations that follow from those already known, then considers both possibilities for one of those that remain
	 */
	private void findConfigurations() throws StereochemistryException {
		if (++combinationsConsidered > MAX_COMBINATIONS) {
			throw new StereochemistryException("Failed to assign CIP stereochemistry, too many combinations of descriptors depend on each other");
		}
		int[] initialConfigurations = getConfigurations();
		boolean[] initiallySettled = new boolean[units.size()];
		for (int i = 0; i < initiallySettled.length; i++) {
			initiallySettled[i] = units.get(i).settled;
		}
		if (settleUnits()) {
			DescribedUnit unitToGuess = null;
			boolean allSettled = true;
			for (DescribedUnit unit : units) {
				allSettled &= unit.settled;
				if (unitToGuess == null && getConfiguration(unit) == 0) {
					unitToGuess = unit;
				}
			}
			if (unitToGuess != null) {
				for (int configuration = 1; configuration >= -1; configuration -= 2) {
					setConfiguration(unitToGuess, configuration);
					findConfigurations();
				}
			}
			else if (allSettled) {
				addSolution();
			}
			else {
				dependsOnUnspecifiedStereochemistry = true;
			}
		}
		for (int i = 0; i < initiallySettled.length; i++) {
			setConfiguration(units.get(i), initialConfigurations[i]);
			units.get(i).settled = initiallySettled[i];
		}
	}

	/**
	 * Finds units where the known configurations are sufficient to order the ligands.
	 * If the configuration of the unit is unknown it is assigned, if a possible configuration is being considered it is checked.
	 * @return false if the descriptors are contradictory
	 */
	private boolean settleUnits() throws CipOrderingException {
		boolean changed = true;
		while (changed) {
			changed = false;
			for (DescribedUnit unit : units) {
				if (unit.settled) {
					continue;
				}
				boolean unassigned = getConfiguration(unit) == 0;
				if (unassigned) {
					setConfiguration(unit, 1);
				}
				Descriptor descriptor = getDescriptor(unit);
				if (descriptor == Descriptor.UNDETERMINED) {
					if (unassigned) {
						setConfiguration(unit, 0);
					}
					continue;
				}
				if (unassigned && descriptor == getOpposite(unit.descriptor)) {
					setConfiguration(unit, -1);
				}
				else if (descriptor != unit.descriptor) {
					return false;
				}
				unit.settled = true;
				changed |= unassigned;
			}
		}
		return true;
	}

	private int[] getConfigurations() {
		int[] configurations = new int[units.size()];
		for (int i = 0; i < configurations.length; i++) {
			configurations[i] = getConfiguration(units.get(i));
		}
		return configurations;
	}

	private void addSolution() throws StereochemistryException {
		int[] configurations = getConfigurations();
		if (solution == null) {
			solution = configurations;
		}
		else if (!new ConfiguredStructureMatcher(solution).matches()) {
			throw new StereochemistryException("Failed to assign CIP stereochemistry, the specified descriptors do not identify a single structure");
		}
	}

	private static Descriptor getOpposite(Descriptor descriptor) {
		switch (descriptor) {
		case R:
			return Descriptor.S;
		case S:
			return Descriptor.R;
		case r:
			return Descriptor.s;
		case s:
			return Descriptor.r;
		case E:
			return Descriptor.Z;
		case Z:
			return Descriptor.E;
		case seqCis:
			return Descriptor.seqTrans;
		case seqTrans:
			return Descriptor.seqCis;
		default:
			throw new IllegalArgumentException("OPSIN Bug: Unexpected stereodescriptor: " + descriptor);
		}
	}

	/**
	 * Determines whether the structure with the configurations currently held by the labeller is the same as that with the given configurations.
	 * This is done by looking for a mapping between symmetry equivalent atoms
	 */
	private class ConfiguredStructureMatcher {
		private final Map<Atom, Integer> otherAtomConfigurations = new HashMap<>();
		private final Map<Bond, Integer> otherBondConfigurations = new HashMap<>();
		/** Atoms, excluding hydrogen substituents, ordered such that where possible each is adjacent to one that precedes it */
		private final List<Atom> atomsToMap = new ArrayList<>();
		/** For each of atomsToMap, an adjacent atom that precedes it, or null*/
		private final List<Atom> precedingAtoms = new ArrayList<>();
		private final Map<Atom, Atom> mapping = new HashMap<>();
		private final Set<Atom> mappedTo = new HashSet<>();
		private int steps = 0;

		ConfiguredStructureMatcher(int[] otherConfigurations) {
			for (int i = 0; i < otherConfigurations.length; i++) {
				DescribedUnit unit = units.get(i);
				if (unit.atom != null) {
					otherAtomConfigurations.put(unit.atom, otherConfigurations[i]);
				}
				else {
					otherBondConfigurations.put(unit.bond, otherConfigurations[i]);
				}
			}
			//start from the described units so that mappings that give the wrong configuration are quickly rejected
			for (DescribedUnit unit : units) {
				addConnectedAtoms(unit.atom != null ? unit.atom : unit.bond.getFromAtom());
			}
			for (Atom atom : stereoAnalyser.getAtoms()) {
				addConnectedAtoms(atom);
			}
		}

		private void addConnectedAtoms(Atom startingAtom) {
			Set<Atom> seen = new HashSet<>(atomsToMap);
			if (seen.contains(startingAtom) || isHydrogenSubstituent(startingAtom)) {
				return;
			}
			//depth first
			Deque<Atom[]> stack = new ArrayDeque<>();
			stack.push(new Atom[]{startingAtom, null});
			while (!stack.isEmpty()) {
				Atom[] atomAndPreceding = stack.pop();
				Atom atom = atomAndPreceding[0];
				if (!seen.add(atom)) {
					continue;
				}
				atomsToMap.add(atom);
				precedingAtoms.add(atomAndPreceding[1]);
				for (Atom neighbour : atom.getAtomNeighbours()) {
					if (!seen.contains(neighbour) && !isHydrogenSubstituent(neighbour)) {
						stack.push(new Atom[]{neighbour, atom});
					}
				}
			}
		}

		private boolean isHydrogenSubstituent(Atom atom) {
			return atom.getElement() == ChemEl.H && atom.getBondCount() == 1;
		}

		boolean matches() throws StereochemistryException {
			return mapFrom(0);
		}

		private boolean mapFrom(int index) throws StereochemistryException {
			if (index == atomsToMap.size()) {
				return true;
			}
			if (++steps > MAX_MAPPING_STEPS) {
				throw new StereochemistryException("Failed to assign CIP stereochemistry, unable to determine whether the specified descriptors identify a single structure");
			}
			Atom atom = atomsToMap.get(index);
			Atom precedingAtom = precedingAtoms.get(index);
			//e.g. it is unnecessary to consider all permutations of the fluorines of CF3
			boolean interchangeable = precedingAtom != null && atom.getBondCount() == 1 && labeller.getConfiguration(precedingAtom) == 0;
			for (Atom candidate : precedingAtom != null ? mapping.get(precedingAtom).getAtomNeighbours() : atomsToMap) {
				if (mappedTo.contains(candidate) || !isEquivalentEnvironment(atom, candidate) || !isBondedToMappedNeighbours(atom, candidate)) {
					continue;
				}
				mapping.put(atom, candidate);
				mappedTo.add(candidate);
				if (configurationsMatchAround(atom) && mapFrom(index + 1)) {
					return true;
				}
				mapping.remove(atom);
				mappedTo.remove(candidate);
				if (interchangeable) {
					return false;
				}
			}
			return false;
		}

		private boolean isEquivalentEnvironment(Atom a, Atom b) {
			return stereoAnalyser.getAtomEnvironmentNumber(a).equals(stereoAnalyser.getAtomEnvironmentNumber(b));
		}

		private boolean isBondedToMappedNeighbours(Atom atom, Atom candidate) {
			for (Atom neighbour : atom.getAtomNeighbours()) {
				Atom mappedNeighbour = mapping.get(neighbour);
				if (mappedNeighbour != null && mappedNeighbour.getBondToAtom(candidate) == null) {
					return false;
				}
			}
			return true;
		}

		/** Checks stereogenic units for which the given, newly mapped, atom was the last atom to be mapped */
		private boolean configurationsMatchAround(Atom atom) {
			List<Atom> atomsToCheck = atom.getAtomNeighbours();
			atomsToCheck.add(atom);
			for (Atom atomToCheck : atomsToCheck) {
				if (!mapping.containsKey(atomToCheck) || !areNeighboursMapped(atomToCheck)) {
					continue;
				}
				if (labeller.isPossibleStereoUnit(atomToCheck) && !configurationMatches(atomToCheck)) {
					return false;
				}
				for (Bond bond : atomToCheck.getBonds()) {
					Atom otherAtom = bond.getOtherAtom(atomToCheck);
					if (labeller.isPossibleStereoUnit(bond) && mapping.containsKey(otherAtom) && areNeighboursMapped(otherAtom) && !configurationMatches(bond)) {
						return false;
					}
				}
			}
			return true;
		}

		private boolean areNeighboursMapped(Atom atom) {
			for (Atom neighbour : atom.getAtomNeighbours()) {
				if (!mapping.containsKey(neighbour) && !isHydrogenSubstituent(neighbour)) {
					return false;
				}
			}
			return true;
		}

		private boolean configurationMatches(Atom atom) {
			int configuration = labeller.getConfiguration(atom);
			Atom mappedAtom = mapping.get(atom);
			int otherConfiguration = getOtherConfiguration(mappedAtom);
			if (configuration == 0 || otherConfiguration == 0) {
				return configuration == otherConfiguration;
			}
			Atom[] ligands = labeller.getLigands(atom);
			List<Atom> mappedLigands = new ArrayList<>();
			for (Atom ligand : ligands) {
				mappedLigands.add(getMappedLigand(atom, ligand, mappedLigands));
			}
			return CipLabeller.permutationParity(mappedLigands.toArray(new Atom[0]), labeller.getLigands(mappedAtom)) * configuration == otherConfiguration;
		}

		private boolean configurationMatches(Bond bond) {
			int configuration = labeller.getConfiguration(bond);
			Atom from = bond.getFromAtom();
			Atom to = bond.getToAtom();
			Atom mappedFrom = mapping.get(from);
			Atom mappedTo = mapping.get(to);
			Bond mappedBond = mappedFrom.getBondToAtom(mappedTo);
			int otherConfiguration = getOtherConfiguration(mappedBond);
			if (configuration == 0 || otherConfiguration == 0) {
				return configuration == otherConfiguration;
			}
			Atom[] ligands = labeller.getLigands(bond);
			Atom[] otherLigands = labeller.getLigands(mappedBond);
			boolean sameDirection = mappedBond.getFromAtom() == mappedFrom;
			if (getMappedLigand(from, ligands[0], new ArrayList<>()) != otherLigands[sameDirection ? 0 : 1]) {
				configuration = -configuration;
			}
			if (getMappedLigand(to, ligands[1], new ArrayList<>()) != otherLigands[sameDirection ? 1 : 0]) {
				configuration = -configuration;
			}
			return configuration == otherConfiguration;
		}

		private Atom getMappedLigand(Atom atom, Atom ligand, List<Atom> ligandsUsed) {
			if (mapping.containsKey(ligand)) {//includes the atom itself, which is used to represent a lone pair
				return mapping.get(ligand);
			}
			for (Atom neighbour : mapping.get(atom).getAtomNeighbours()) {
				if (isHydrogenSubstituent(neighbour) && !ligandsUsed.contains(neighbour) && isEquivalentEnvironment(ligand, neighbour)) {
					return neighbour;
				}
			}
			throw new IllegalStateException("OPSIN Bug: Atoms in the same environment should have equivalent hydrogens");
		}

		private int getOtherConfiguration(Atom atom) {
			Integer configuration = otherAtomConfigurations.get(atom);
			return configuration != null ? configuration : labeller.getConfiguration(atom);
		}

		private int getOtherConfiguration(Bond bond) {
			Integer configuration = otherBondConfigurations.get(bond);
			return configuration != null ? configuration : labeller.getConfiguration(bond);
		}
	}
}
