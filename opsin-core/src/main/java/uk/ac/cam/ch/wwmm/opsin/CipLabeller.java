package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import uk.ac.cam.ch.wwmm.opsin.BondStereo.BondStereoValue;

/**
 * Ranks ligands and determines stereodescriptors using all of the CIP sequence rules (P-92 of the 2013 IUPAC recommendations).
 * {@link CipSequenceRules} is much faster, and hence should be tried first, but only implements rules 1 and 2.
 *
 * Rules 3-5 depend on the configuration of the rest of the molecule. This is taken from the atomParity/bondStereo of the atoms/bonds
 * when this object is created, and may subsequently be changed with setConfiguration.
 * To apply these rules a hierarchical digraph is built from the atom of interest, in which stereogenic units are given auxiliary descriptors,
 * starting from the outermost sphere. The interpretation of the rules follows Hanson et al. (J. Chem. Inf. Model. 2018, 58, 1755-1765),
 * including their rule 6, which allows the likes of 2,6-dichlorospiro[3.3]heptane to have a descriptor for the spiro atom.
 *
 * If the ranking depends on a stereogenic unit with unknown configuration then the result is UNDETERMINED rather than a guess
 */
class CipLabeller {

	enum Descriptor {
		/** Not a stereogenic unit*/
		NONE,
		R, S, r, s, E, Z, seqCis, seqTrans,
		/** Stereogenic unit of unknown configuration, that would be described by R/S*/
		UNKNOWN_RS,
		/** Stereogenic unit of unknown configuration, that would be described by r/s*/
		UNKNOWN_rs,
		/** Stereogenic unit of unknown configuration, that would be described by E/Z*/
		UNKNOWN_EZ,
		/** Stereogenic unit of unknown configuration, that would be described by seqCis/seqTrans*/
		UNKNOWN_SEQ,
		/** Whether this is a stereogenic unit, or its descriptor, depends on a stereogenic unit with unknown configuration*/
		UNDETERMINED
	}

	/** Thrown when a comparison depends on an unknown configuration*/
	private static class UndeterminedException extends RuntimeException {
		private static final long serialVersionUID = 1L;
		private static final UndeterminedException INSTANCE = new UndeterminedException();
		private UndeterminedException() {
			super("CIP order depends on an unspecified stereocentre", null, false, false);
		}
	}

	/** Thrown when the molecule is too complex*/
	private static class LimitExceededException extends RuntimeException {
		private static final long serialVersionUID = 1L;
		LimitExceededException() {
			super("Failed to assign CIP stereochemistry, structure is too complex for OPSIN's implementation of the sequence rules", null, false, false);
		}
	}

	/** Maximum number of atoms and duplicate atoms in a digraph*/
	private static final int MAX_DIGRAPH_SIZE = 50000;
	/** Maximum number of pairs of digraph nodes that may be compared by a CipLabeller. This limits the time spent on a name to a few seconds*/
	private static final long MAX_COMPARISONS = 5000000L;

	/*
	 * The rules are applied such that when a rule is applied the ligands of each atom are ordered by the preceding rules.
	 * RULE4B_LIKE_x/RULE5_LIKE_x are used to order the ligands of an atom, when forming the list of descriptors
	 * that are like/unlike the reference descriptor x
	 */
	private static final int RULE1A = 0;
	private static final int RULE1B = 1;
	private static final int RULE2 = 2;
	private static final int RULE3 = 3;
	private static final int RULE4A = 4;
	private static final int RULE4B_LIKE_R = 5;
	private static final int RULE4B_LIKE_S = 6;
	private static final int RULE4C = 7;
	private static final int RULE5_LIKE_R = 8;
	private static final int RULE5_LIKE_S = 9;
	private static final int RULE6 = 10;
	private static final int[] PRECEDING_RULE = {-1, RULE1A, RULE1B, RULE2, RULE3, RULE4A, RULE4A, RULE4A, RULE4C, RULE4C, RULE4C};
	private static final int RULE_COUNT = PRECEDING_RULE.length;

	private static final Node[] NO_NODES = new Node[0];

	/** An atom, or duplicate atom, in the digraph. Children are further from the root */
	private static final class Node {
		private final Atom atom;
		private final Node parent;
		private final int sphere;
		/** For ring closure duplicates, the sphere of the duplicated atom, otherwise 0*/
		private final int duplicatedSphere;
		private final boolean isBondDuplicate;
		private Node[] children = NO_NODES;
		private Descriptor aux = Descriptor.NONE;
		/** Number of auxiliary descriptors on this node and those descended from it */
		private int auxCount = 0;
		/** For each rule, this node's children in order. */
		private OrderedNodes[] orderedChildren;
		/** For each rule, the neighbours of the parent node, other than this node, in order. Required when this node, or a descendant is treated as the root */
		private OrderedNodes[] orderedSiblingsAndGrandparent;
		/** The ligands of a stereogenic unit as ranked by rules 1 and 2, when this node is treated as the root */
		private List<List<Node>> constitutionalRanking;

		Node(Atom atom, Node parent, int duplicatedSphere, boolean isBondDuplicate) {
			this.atom = atom;
			this.parent = parent;
			this.sphere = parent == null ? 0 : parent.sphere + 1;
			this.duplicatedSphere = duplicatedSphere;
			this.isBondDuplicate = isBondDuplicate;
		}

		boolean isDuplicate() {
			return isBondDuplicate || duplicatedSphere > 0;
		}
	}

	/** Nodes from highest to lowest priority. Nodes that could not be distinguished are in the same group */
	private static final class OrderedNodes {
		private final Node[] nodes;
		private final int[] groupEnds;
		private final long validity;
		OrderedNodes(Node[] nodes, int[] groupEnds, long validity) {
			this.nodes = nodes;
			this.groupEnds = groupEnds;
			this.validity = validity;
		}
	}

	private static final OrderedNodes NO_ORDERED_NODES = new OrderedNodes(NO_NODES, new int[0], 0);

	/** The hierarchical digraph for an atom*/
	private static final class Digraph {
		private final Node root;
		/** Nodes that may require an auxiliary descriptor, outermost first */
		private final List<Node> stereoNodes = new ArrayList<>();
		Digraph(Node root) {
			this.root = root;
		}
	}

	/** The ligands of a stereogenic unit, highest priority first. The enantiomer differs if the ranking is reflection variant */
	private static final class Ranking {
		private final List<List<Node>> ligands;
		private final List<List<Node>> ligandsInEnantiomer;
		Ranking(List<List<Node>> ligands, List<List<Node>> ligandsInEnantiomer) {
			this.ligands = ligands;
			this.ligandsInEnantiomer = ligandsInEnantiomer;
		}
	}

	/** Potential tetrahedral stereocentres. The value is the ligands to which the configuration refers */
	private final Map<Atom, Atom[]> atomLigands = new HashMap<>();
	private final Map<Atom, Integer> atomConfigurations = new HashMap<>();
	/** Potential E/Z bonds. The value is a ligand of the fromAtom, and a ligand of the toAtom, to which the configuration refers */
	private final Map<Bond, Atom[]> bondLigands = new HashMap<>();
	private final Map<Bond, Integer> bondConfigurations = new HashMap<>();
	/** An sp2 atom can only be involved in one of the bonds with a configuration*/
	private final Map<Atom, Bond> atomToStereoBond = new HashMap<>();
	private final Map<Atom, Digraph> digraphs = new HashMap<>();

	private Node currentRoot;
	private Atom rule6Reference;
	private boolean reflectionVariant;
	/** Incremented when auxiliary descriptors are changed */
	private long auxVersion = 1;
	/** Incremented when the rule 6 reference is changed */
	private long rule6Version = 1;
	private long comparisons = 0;

	/**
	 * All atoms bonded to those given must be in the collection (hydrogens must be explicit)
	 * @param atoms
	 * @param bonds
	 */
	CipLabeller(Collection<Atom> atoms, Collection<Bond> bonds) {
		for (Atom atom : atoms) {
			if (StereoAnalyser.isPossiblyStereogenic(atom)) {
				addTetrahedralUnit(atom);
			}
		}
		for (Bond bond : bonds) {
			if (StereoAnalyser.isPossiblyStereogenic(bond) && FragmentTools.notIn6MemberOrSmallerRing(bond)) {
				addDoubleBondUnit(bond);
			}
		}
	}

	private void addTetrahedralUnit(Atom atom) {
		List<Atom> neighbours = atom.getAtomNeighbours();
		if (neighbours.size() == 3) {
			neighbours.add(atom);//lone pair
		}
		Atom[] ligands = neighbours.toArray(new Atom[0]);
		atomLigands.put(atom, ligands);
		int configuration = 0;
		AtomParity atomParity = atom.getAtomParity();
		if (atomParity != null && atomParity.getParity() != 0) {
			configuration = permutationParity(atomParity.getAtomRefs4(), ligands) * (atomParity.getParity() > 0 ? 1 : -1);
		}
		atomConfigurations.put(atom, configuration);
	}

	private void addDoubleBondUnit(Bond bond) {
		Atom from = bond.getFromAtom();
		Atom to = bond.getToAtom();
		Atom fromLigand = getNeighbourOtherThan(from, to);
		Atom toLigand = getNeighbourOtherThan(to, from);
		bondLigands.put(bond, new Atom[]{fromLigand, toLigand});
		atomToStereoBond.put(from, bond);
		atomToStereoBond.put(to, bond);
		int configuration = 0;
		BondStereo bondStereo = bond.getBondStereo();
		if (bond.hasCisTransSpecified()) {
			Atom[] atomRefs4 = bondStereo.getAtomRefs4();
			configuration = bondStereo.getBondStereoValue() == BondStereoValue.CIS ? 1 : -1;
			boolean sameDirection = atomRefs4[1] == from;
			if (atomRefs4[sameDirection ? 0 : 3] != fromLigand) {
				configuration = -configuration;
			}
			if (atomRefs4[sameDirection ? 3 : 0] != toLigand) {
				configuration = -configuration;
			}
		}
		bondConfigurations.put(bond, configuration);
	}

	private static Atom getNeighbourOtherThan(Atom atom, Atom neighbourToIgnore) {
		for (Atom neighbour : atom.getAtomNeighbours()) {
			if (neighbour != neighbourToIgnore) {
				return neighbour;
			}
		}
		throw new IllegalArgumentException("OPSIN Bug: Atom must have at least two neighbours");
	}

	/**
	 * 1 if an even number of swaps converts one array into the other, -1 for an odd number, 0 if they do not contain the same atoms
	 */
	static int permutationParity(Atom[] atoms1, Atom[] atoms2) {
		Atom[] atoms = atoms1.clone();
		int parity = 1;
		for (int i = 0; i < atoms2.length; i++) {
			int j = i;
			while (j < atoms.length && atoms[j] != atoms2[i]) {
				j++;
			}
			if (j >= atoms.length) {
				return 0;
			}
			if (j != i) {
				atoms[j] = atoms[i];
				atoms[i] = atoms2[i];
				parity = -parity;
			}
		}
		return parity;
	}

	/**
	 * The configuration of an atom relative to an arbitrary, but fixed, order of its ligands
	 * @param atom
	 * @return 1 or -1, or 0 if the configuration is unknown
	 */
	int getConfiguration(Atom atom) {
		Integer configuration = atomConfigurations.get(atom);
		return configuration != null ? configuration : 0;
	}

	void setConfiguration(Atom atom, int configuration) {
		atomConfigurations.put(atom, configuration);
	}

	int getConfiguration(Bond bond) {
		Integer configuration = bondConfigurations.get(bond);
		return configuration != null ? configuration : 0;
	}

	void setConfiguration(Bond bond, int configuration) {
		bondConfigurations.put(bond, configuration);
	}

	boolean isPossibleStereoUnit(Atom atom) {
		return atomLigands.containsKey(atom);
	}

	boolean isPossibleStereoUnit(Bond bond) {
		return bondLigands.containsKey(bond);
	}

	/** The ligands to which the configuration of an atom refers. Absent if the atom cannot be a stereocentre */
	Atom[] getLigands(Atom atom) {
		return atomLigands.get(atom).clone();
	}

	/** A ligand of the fromAtom, and a ligand of the toAtom, to which the configuration of a bond refers */
	Atom[] getLigands(Bond bond) {
		return bondLigands.get(bond).clone();
	}

	/**
	 * Expresses the configuration held by this object as an atomParity
	 * @param atom
	 */
	void applyConfiguration(Atom atom) {
		atom.setAtomParity(getLigands(atom), getConfiguration(atom));
	}

	/**
	 * Expresses the configuration held by this object as a bondStereo
	 * @param bond
	 */
	void applyConfiguration(Bond bond) {
		Atom[] ligands = getLigands(bond);
		Atom[] atomRefs4 = new Atom[]{ligands[0], bond.getFromAtom(), bond.getToAtom(), ligands[1]};
		bond.setBondStereoElement(atomRefs4, getConfiguration(bond) > 0 ? BondStereoValue.CIS : BondStereoValue.TRANS);
	}

	/**
	 * Orders the ligands of an atom from lowest to highest priority using all sequence rules.
	 * @param atom
	 * @param ligandToIgnore A neighbour that should not be included e.g. the other atom of a double bond/chiral axis. May be null
	 * @return
	 * @throws CipOrderingException if some of the ligands are equivalent, or if the order depends on unspecified stereochemistry
	 */
	List<Atom> getLigandsInCipOrder(Atom atom, Atom ligandToIgnore) throws CipOrderingException {
		try {
			Digraph digraph = getDigraph(atom);
			List<Node> ligands = getNeighbourNodes(digraph.root, ligandToIgnore);
			List<List<Node>> ranking = rankByConstitution(digraph.root, ligands);
			if (ranking.size() != ligands.size()) {
				assignAuxiliaryDescriptors(digraph);
				ranking = rankByAllRules(digraph.root, ranking).ligands;
			}
			if (ranking.size() != ligands.size()) {
				throw new CipOrderingException("Failed to assign CIP stereochemistry, ligands are equivalent");
			}
			List<Atom> atoms = new ArrayList<>();
			for (List<Node> group : ranking) {
				atoms.add(0, group.get(0).atom);
			}
			return atoms;
		}
		catch (UndeterminedException | LimitExceededException e) {
			throw new CipOrderingException(e.getMessage());
		}
	}

	/**
	 * Determines the descriptor of a possible tetrahedral stereocentre
	 * @param atom
	 * @return
	 * @throws CipOrderingException if the structure is too complex
	 */
	Descriptor getDescriptor(Atom atom) throws CipOrderingException {
		try {
			Digraph digraph = getDigraph(atom);
			if (getConstitutionalRanking(digraph.root, null).size() != getNeighbourNodes(digraph.root, null).size()) {
				assignAuxiliaryDescriptors(digraph);
			}
			return labelTetrahedral(digraph.root);
		}
		catch (UndeterminedException e) {
			return Descriptor.UNDETERMINED;
		}
		catch (LimitExceededException e) {
			throw new CipOrderingException(e.getMessage());
		}
	}

	/**
	 * Determines the descriptor of a possible E/Z double bond
	 * @param bond
	 * @return
	 * @throws CipOrderingException if the structure is too complex
	 */
	Descriptor getDescriptor(Bond bond) throws CipOrderingException {
		try {
			Digraph digraph = getDigraph(bond.getFromAtom());
			assignAuxiliaryDescriptors(digraph);
			return labelDoubleBond(digraph.root, bond);
		}
		catch (UndeterminedException e) {
			return Descriptor.UNDETERMINED;
		}
		catch (LimitExceededException e) {
			throw new CipOrderingException(e.getMessage());
		}
	}

	private Digraph getDigraph(Atom atom) {
		Digraph digraph = digraphs.get(atom);
		if (digraph == null) {
			digraph = buildDigraph(atom);
			digraphs.put(atom, digraph);
		}
		currentRoot = digraph.root;
		return digraph;
	}

	private Digraph buildDigraph(Atom rootAtom) {
		Node root = new Node(rootAtom, null, 0, false);
		Digraph digraph = new Digraph(root);
		int nodeCount = 1;
		Deque<Node> queue = new ArrayDeque<>();
		queue.add(root);
		while (!queue.isEmpty()) {
			Node node = queue.removeFirst();
			Atom atom = node.atom;
			List<Node> children = new ArrayList<>();
			for (Bond bond : atom.getBonds()) {
				Atom neighbour = bond.getOtherAtom(atom);
				boolean isParent = node.parent != null && node.parent.atom == neighbour;
				if (!isParent) {
					Node ancestor = node.parent;
					while (ancestor != null && ancestor.atom != neighbour) {
						ancestor = ancestor.parent;
					}
					if (ancestor != null) {//ring closure
						children.add(new Node(neighbour, node, ancestor.sphere + 1, false));
					}
					else {
						Node child = new Node(neighbour, node, 0, false);
						children.add(child);
						queue.add(child);
					}
				}
				//P-91.1.4.2.4 higher order bonds to the chiral centre do not involve duplication of atoms
				if (node != root && neighbour != rootAtom) {
					for (int i = bond.getOrder(); i > 1; i--) {
						children.add(new Node(neighbour, node, 0, true));
					}
				}
			}
			nodeCount += children.size();
			if (nodeCount > MAX_DIGRAPH_SIZE) {
				throw new LimitExceededException();
			}
			node.children = children.toArray(NO_NODES);
			if (node != root && (atomLigands.containsKey(atom) || isInnerAtomOfStereoBond(node))) {
				digraph.stereoNodes.add(node);
			}
		}
		Collections.reverse(digraph.stereoNodes);
		return digraph;
	}

	private boolean isInnerAtomOfStereoBond(Node node) {
		Bond bond = atomToStereoBond.get(node.atom);
		return bond != null && bond.getOtherAtom(node.atom) != node.parent.atom;
	}

	/**
	 * Gives auxiliary descriptors to all stereogenic units, other than the root.
	 * This is done from the outermost sphere inwards
	 */
	private void assignAuxiliaryDescriptors(Digraph digraph) {
		for (Node node : digraph.stereoNodes) {
			node.aux = Descriptor.NONE;
			for (Node n = node; n != null; n = n.parent) {
				n.auxCount = 0;
			}
		}
		auxVersion++;
		List<Node> stereoNodes = digraph.stereoNodes;
		for (int start = 0, end; start < stereoNodes.size(); start = end) {
			int sphere = stereoNodes.get(start).sphere;
			List<Descriptor> descriptors = new ArrayList<>();
			for (end = start; end < stereoNodes.size() && stereoNodes.get(end).sphere == sphere; end++) {
				Node node = stereoNodes.get(end);
				Descriptor descriptor;
				try {
					Bond bond = atomToStereoBond.get(node.atom);
					descriptor = bond != null ? labelDoubleBond(node, bond) : labelTetrahedral(node);
				}
				catch (UndeterminedException e) {
					descriptor = Descriptor.UNDETERMINED;
				}
				descriptors.add(descriptor);
			}
			boolean descriptorAdded = false;
			for (int i = start; i < end; i++) {
				Descriptor descriptor = descriptors.get(i - start);
				if (descriptor != Descriptor.NONE) {
					descriptorAdded = true;
					stereoNodes.get(i).aux = descriptor;
					for (Node n = stereoNodes.get(i); n != null; n = n.parent) {
						n.auxCount++;
					}
				}
			}
			if (descriptorAdded) {
				auxVersion++;
			}
		}
	}

	private Descriptor labelTetrahedral(Node node) {
		Atom atom = node.atom;
		Atom[] ligands = atomLigands.get(atom);
		if (ligands == null) {
			return Descriptor.NONE;
		}
		List<Node> neighbours = getNeighbourNodes(node, null);
		List<List<Node>> constitutionalRanking = getConstitutionalRanking(node, null);
		if (constitutionalRanking.size() == neighbours.size()) {
			return toTetrahedralDescriptor(atom, ligands, constitutionalRanking, constitutionalRanking);
		}
		for (List<Node> group : constitutionalRanking) {
			int terminalNeighbours = 0;
			for (Node neighbour : group) {
				if (neighbour != node.parent && !neighbour.isDuplicate() && neighbour.children.length == 0 && ++terminalNeighbours > 1) {
					return Descriptor.NONE;//e.g. two hydrogens
				}
			}
		}
		Ranking ranking = rankByAllRules(node, constitutionalRanking);
		if (ranking.ligands.size() == neighbours.size()) {
			return toTetrahedralDescriptor(atom, ligands, ranking.ligands, ranking.ligandsInEnantiomer);
		}
		return labelTetrahedralUsingRule6(node, ligands, ranking);
	}

	/**
	 * One of a set of otherwise equivalent ligands is arbitrarily given precedence.
	 * If this allows all ligands to be distinguished, and the same descriptor is given regardless of which ligand was chosen, the atom is a stereocentre
	 */
	private Descriptor labelTetrahedralUsingRule6(Node node, Atom[] ligands, Ranking ranking) {
		int groupCount = ranking.ligands.size();
		if (groupCount > 2 || ranking.ligandsInEnantiomer.size() != groupCount || ligands[3] == node.atom) {
			//if only a single pair cannot be distinguished, exchanging them gives the other configuration
			return Descriptor.NONE;
		}
		List<Node> equivalentLigands = ranking.ligands.get(0).size() > 1 ? ranking.ligands.get(0) : ranking.ligands.get(1);
		Descriptor result = null;
		try {
			for (Node reference : equivalentLigands) {
				rule6Reference = reference.atom;
				rule6Version++;
				List<List<Node>> ligandRanking = refineRanking(node, ranking.ligands, RULE6);
				List<List<Node>> enantiomerRanking = ranking.ligands == ranking.ligandsInEnantiomer ? ligandRanking : refineRanking(node, ranking.ligandsInEnantiomer, RULE6);
				if (ligandRanking.size() != 4 || enantiomerRanking.size() != 4) {
					return Descriptor.NONE;
				}
				Descriptor descriptor = toTetrahedralDescriptor(node.atom, ligands, ligandRanking, enantiomerRanking);
				if (result != null && result != descriptor) {
					return Descriptor.NONE;
				}
				result = descriptor;
			}
		}
		finally {
			rule6Reference = null;
		}
		return result;
	}

	private Descriptor toTetrahedralDescriptor(Atom atom, Atom[] ligands, List<List<Node>> ranking, List<List<Node>> rankingInEnantiomer) {
		int configuration = getConfiguration(atom);
		int parity = permutationParity(toAtoms(ranking, atom), ligands);
		//the configuration in the enantiomer is opposite, so if the ranking also has the opposite parity the descriptor would be the same
		boolean reflectionInvariant = ranking != rankingInEnantiomer && permutationParity(toAtoms(rankingInEnantiomer, atom), ligands) != parity;
		if (configuration == 0) {
			return reflectionInvariant ? Descriptor.UNKNOWN_rs : Descriptor.UNKNOWN_RS;
		}
		//atomParity is positive if the last 3 ligands are clockwise when viewed from the first, hence with the highest ranked ligand first this is S
		boolean isR = parity * configuration > 0;
		if (reflectionInvariant) {
			return isR ? Descriptor.r : Descriptor.s;
		}
		return isR ? Descriptor.R : Descriptor.S;
	}

	private static Atom[] toAtoms(List<List<Node>> ranking, Atom stereocentre) {
		Atom[] atoms = new Atom[4];
		for (int i = 0; i < 4; i++) {
			atoms[i] = i < ranking.size() ? ranking.get(i).get(0).atom : stereocentre;//lone pair is lowest priority
		}
		return atoms;
	}

	private Descriptor labelDoubleBond(Node node, Bond bond) {
		Atom otherAtom = bond.getOtherAtom(node.atom);
		Node otherNode = null;
		for (Node child : node.children) {
			if (child.atom == otherAtom && !child.isDuplicate()) {
				otherNode = child;
			}
		}
		if (otherNode == null) {//the other end of the bond is a duplicate atom
			return Descriptor.NONE;
		}
		Ranking ranking1 = rankLigandsOfDoubleBondAtom(node, otherAtom);
		if (ranking1 == null) {
			return Descriptor.NONE;
		}
		Ranking ranking2 = rankLigandsOfDoubleBondAtom(otherNode, node.atom);
		if (ranking2 == null) {
			return Descriptor.NONE;
		}
		boolean reflectionVariable = (getHighest(ranking1.ligands) != getHighest(ranking1.ligandsInEnantiomer))
				!= (getHighest(ranking2.ligands) != getHighest(ranking2.ligandsInEnantiomer));
		int configuration = getConfiguration(bond);
		if (configuration == 0) {
			return reflectionVariable ? Descriptor.UNKNOWN_SEQ : Descriptor.UNKNOWN_EZ;
		}
		Atom[] ligands = bondLigands.get(bond);
		boolean sameDirection = bond.getFromAtom() == node.atom;
		if (getHighest(ranking1.ligands) != ligands[sameDirection ? 0 : 1]) {
			configuration = -configuration;
		}
		if (getHighest(ranking2.ligands) != ligands[sameDirection ? 1 : 0]) {
			configuration = -configuration;
		}
		if (reflectionVariable) {
			return configuration > 0 ? Descriptor.seqCis : Descriptor.seqTrans;
		}
		return configuration > 0 ? Descriptor.Z : Descriptor.E;
	}

	/** Returns null if the ligands are equivalent*/
	private Ranking rankLigandsOfDoubleBondAtom(Node node, Atom otherAtomOfBond) {
		List<Node> neighbours = getNeighbourNodes(node, otherAtomOfBond);
		List<List<Node>> ranking = getConstitutionalRanking(node, otherAtomOfBond);
		if (ranking.size() == neighbours.size()) {
			return new Ranking(ranking, ranking);
		}
		Ranking fullRanking = rankByAllRules(node, ranking);
		return fullRanking.ligands.size() == neighbours.size() ? fullRanking : null;
	}

	private static Atom getHighest(List<List<Node>> ranking) {
		return ranking.get(0).get(0).atom;
	}

	/**
	 * Unlike the rankings from the other rules this is independent of the configurations and hence only needs to be determined once
	 * @param node
	 * @param otherAtomOfBond null for a tetrahedral stereocentre
	 */
	private List<List<Node>> getConstitutionalRanking(Node node, Atom otherAtomOfBond) {
		if (node.constitutionalRanking == null) {
			node.constitutionalRanking = rankByConstitution(node, getNeighbourNodes(node, otherAtomOfBond));
		}
		return node.constitutionalRanking;
	}

	/** The ligands of a node, when treated as the root. Duplicates for the node's own multiple bonds are not ligands */
	private static List<Node> getNeighbourNodes(Node node, Atom neighbourToIgnore) {
		List<Node> neighbours = new ArrayList<>();
		if (node.parent != null && node.parent.atom != neighbourToIgnore) {
			neighbours.add(node.parent);
		}
		for (Node child : node.children) {
			if (!child.isBondDuplicate && child.atom != neighbourToIgnore) {
				neighbours.add(child);
			}
		}
		return neighbours;
	}

	private List<List<Node>> rankByConstitution(Node node, List<Node> neighbours) {
		List<List<Node>> ranking = new ArrayList<>();
		ranking.add(neighbours);
		for (int rule = RULE1A; rule <= RULE2; rule++) {
			ranking = refineRanking(node, ranking, rule);
		}
		return ranking;
	}

	private Ranking rankByAllRules(Node node, List<List<Node>> constitutionalRanking) {
		List<List<Node>> ranking = refineRanking(node, constitutionalRanking, RULE3);
		ranking = refineRanking(node, ranking, RULE4A);
		ranking = refineRankingUsingPairs(node, ranking, false, false);
		ranking = refineRanking(node, ranking, RULE4C);
		reflectionVariant = false;
		List<List<Node>> finalRanking = refineRankingUsingPairs(node, ranking, true, false);
		if (reflectionVariant) {
			return new Ranking(finalRanking, refineRankingUsingPairs(node, ranking, true, true));
		}
		return new Ranking(finalRanking, finalRanking);
	}

	private List<List<Node>> refineRanking(Node node, List<List<Node>> ranking, int rule) {
		List<List<Node>> refined = new ArrayList<>();
		for (List<Node> group : ranking) {
			List<List<Node>> subGroups = new ArrayList<>();
			for (Node ligand : group) {
				int i = subGroups.size();
				int difference = 1;
				while (i > 0 && (difference = compareBranches(ligand, node, subGroups.get(i - 1).get(0), node, rule)) > 0) {
					i--;
				}
				addToRanking(subGroups, ligand, i, difference);
			}
			refined.addAll(subGroups);
		}
		return refined;
	}

	private List<List<Node>> refineRankingUsingPairs(Node node, List<List<Node>> ranking, boolean rule5, boolean isEnantiomer) {
		List<List<Node>> refined = new ArrayList<>();
		for (List<Node> group : ranking) {
			List<List<Node>> subGroups = new ArrayList<>();
			for (Node ligand : group) {
				int i = subGroups.size();
				int difference = 1;
				while (i > 0) {
					Node other = subGroups.get(i - 1).get(0);
					difference = rule5 ? compareUsingRule5(ligand, other, node, isEnantiomer) : compareUsingRule4b(ligand, other, node);
					if (difference <= 0) {
						break;
					}
					i--;
				}
				addToRanking(subGroups, ligand, i, difference);
			}
			refined.addAll(subGroups);
		}
		return refined;
	}

	/**
	 * @param ranking Groups from highest to lowest
	 * @param node
	 * @param position The number of groups which do not rank below the node
	 * @param difference 0 if the node is equivalent to the last of these groups
	 */
	private static void addToRanking(List<List<Node>> ranking, Node node, int position, int difference) {
		if (position > 0 && difference == 0) {
			ranking.get(position - 1).add(node);
		}
		else {
			List<Node> group = new ArrayList<>();
			group.add(node);
			ranking.add(position, group);
		}
	}

	/**
	 * Hierarchically compares two branches using the given rule
	 * It is assumed that the preceding rules could not distinguish the branches.
	 * @param a
	 * @param aFrom The neighbour of a from which it was reached
	 * @param b
	 * @param bFrom The neighbour of b from which it was reached
	 * @param rule
	 * @return Positive if a outranks b
	 */
	private int compareBranches(Node a, Node aFrom, Node b, Node bFrom, int rule) {
		int difference = compareNodes(a, b, rule);
		if (difference != 0) {
			return difference;
		}
		if (requiresDescriptors(rule) && !hasDescriptors(a, aFrom) && !hasDescriptors(b, bFrom)) {
			return 0;
		}
		//alternately contains a node, and the node from which it was reached
		List<Node> aQueue = new ArrayList<>();
		List<Node> bQueue = new ArrayList<>();
		aQueue.add(a);
		aQueue.add(aFrom);
		bQueue.add(b);
		bQueue.add(bFrom);
		for (int i = 0; i < aQueue.size() && i < bQueue.size(); i += 2) {
			if ((comparisons++) > MAX_COMPARISONS) {
				throw new LimitExceededException();
			}
			Node aNode = aQueue.get(i);
			Node bNode = bQueue.get(i);
			Node[] aNext = getOrderedNodes(aNode, aQueue.get(i + 1), rule).nodes;
			Node[] bNext = getOrderedNodes(bNode, bQueue.get(i + 1), rule).nodes;
			int commonLength = Math.min(aNext.length, bNext.length);
			if (commonLength > 1) {
				//first compare the set of atoms, without considering atoms further from the root
				Node[] aSet = orderWithoutExploring(aNext, rule);
				Node[] bSet = orderWithoutExploring(bNext, rule);
				for (int j = 0; j < commonLength; j++) {
					difference = compareNodes(aSet[j], bSet[j], rule);
					if (difference != 0) {
						return difference;
					}
				}
			}
			else if (commonLength == 1) {
				difference = compareNodes(aNext[0], bNext[0], rule);
				if (difference != 0) {
					return difference;
				}
			}
			if (aNext.length != bNext.length) {
				return aNext.length - bNext.length;
			}
			for (int j = 0; j < commonLength; j++) {
				difference = compareNodes(aNext[j], bNext[j], rule);
				if (difference != 0) {
					return difference;
				}
			}
			for (int j = 0; j < commonLength; j++) {
				if (aNext[j].children.length > 0 || bNext[j].children.length > 0 || aNext[j] == aNode.parent || bNext[j] == bNode.parent) {
					aQueue.add(aNext[j]);
					aQueue.add(aNode);
					bQueue.add(bNext[j]);
					bQueue.add(bNode);
				}
			}
		}
		return 0;
	}

	private Node[] orderWithoutExploring(Node[] nodes, int rule) {
		Node[] ordered = nodes.clone();
		for (int i = 1; i < ordered.length; i++) {
			Node node = ordered[i];
			int j = i;
			while (j > 0 && compareNodesByAllRulesUpTo(node, ordered[j - 1], rule) > 0) {
				ordered[j] = ordered[j - 1];
				j--;
			}
			ordered[j] = node;
		}
		return ordered;
	}

	private int compareNodesByAllRulesUpTo(Node a, Node b, int rule) {
		int difference = rule == RULE1A ? 0 : compareNodesByAllRulesUpTo(a, b, PRECEDING_RULE[rule]);
		return difference != 0 ? difference : compareNodes(a, b, rule);
	}

	/**
	 * The next atoms along a branch ordered by the given rule, and those that precede it
	 * @param node
	 * @param from The neighbour of the node from which it was reached
	 * @param rule
	 * @return
	 */
	private OrderedNodes getOrderedNodes(Node node, Node from, int rule) {
		if (from == node.parent && node.children.length == 0) {
			return NO_ORDERED_NODES;
		}
		if (requiresDescriptors(rule) && !hasDescriptors(node, from)) {
			rule = RULE2;
		}
		boolean awayFromRoot = from == node.parent;
		Node cacheNode = awayFromRoot ? node : from;
		OrderedNodes[] cache = awayFromRoot ? cacheNode.orderedChildren : cacheNode.orderedSiblingsAndGrandparent;
		long validity = rule <= RULE2 ? 0 : rule == RULE6 ? rule6Version : auxVersion;
		if (cache == null) {
			cache = new OrderedNodes[RULE_COUNT];
			if (awayFromRoot) {
				cacheNode.orderedChildren = cache;
			}
			else {
				cacheNode.orderedSiblingsAndGrandparent = cache;
			}
		}
		else if (cache[rule] != null && cache[rule].validity == validity) {
			return cache[rule];
		}

		List<List<Node>> groups = new ArrayList<>();
		if (rule == RULE1A) {
			List<Node> next = new ArrayList<>();
			for (Node child : node.children) {
				if (child != from) {
					next.add(child);
				}
			}
			if (!awayFromRoot && node.parent != null) {
				next.add(node.parent);
			}
			if (!next.isEmpty()) {
				groups.add(next);
			}
		}
		else {
			groups = toGroups(getOrderedNodes(node, from, PRECEDING_RULE[rule]));
		}
		groups = refineRanking(node, groups, rule);
		List<Node> nodes = new ArrayList<>();
		int[] groupEnds = new int[groups.size()];
		for (int i = 0; i < groupEnds.length; i++) {
			nodes.addAll(groups.get(i));
			groupEnds[i] = nodes.size();
		}
		cache[rule] = new OrderedNodes(nodes.toArray(NO_NODES), groupEnds, validity);
		return cache[rule];
	}

	private static List<List<Node>> toGroups(OrderedNodes orderedNodes) {
		List<List<Node>> groups = new ArrayList<>();
		int start = 0;
		for (int end : orderedNodes.groupEnds) {
			List<Node> group = new ArrayList<>();
			for (int i = start; i < end; i++) {
				group.add(orderedNodes.nodes[i]);
			}
			groups.add(group);
			start = end;
		}
		return groups;
	}

	private static boolean requiresDescriptors(int rule) {
		return rule >= RULE3 && rule != RULE6;
	}

	/** Are there any auxiliary descriptors in the branch starting at the given node*/
	private boolean hasDescriptors(Node node, Node from) {
		return from == node.parent ? node.auxCount > 0 : currentRoot.auxCount - from.auxCount > 0;
	}

	private int compareNodes(Node a, Node b, int rule) {
		switch (rule) {
		case RULE1A:
			return Integer.compare(a.atom.getElement().ATOMIC_NUM, b.atom.getElement().ATOMIC_NUM);
		case RULE1B:
			//duplicates that arise from a ring closure closer to the root are preferred
			if (a.duplicatedSphere > 0 && b.duplicatedSphere > 0) {
				return Integer.compare(b.duplicatedSphere, a.duplicatedSphere);
			}
			return Integer.compare(a.duplicatedSphere, b.duplicatedSphere);
		case RULE2:
			return Integer.compare(getIsotope(a), getIsotope(b));
		case RULE3:
			return a.aux == b.aux && !isUndeterminedByRule3(a.aux) ? 0 : getRule3Rank(a.aux) - getRule3Rank(b.aux);
		case RULE4A:
			return a.aux == b.aux && a.aux != Descriptor.UNDETERMINED ? 0 : getRule4aRank(a.aux) - getRule4aRank(b.aux);
		case RULE4B_LIKE_R:
		case RULE5_LIKE_R:
			return compareLikeness(a, Descriptor.R, b, Descriptor.R);
		case RULE4B_LIKE_S:
		case RULE5_LIKE_S:
			return compareLikeness(a, Descriptor.S, b, Descriptor.S);
		case RULE4C:
			return a.aux == Descriptor.NONE && b.aux == Descriptor.NONE ? 0 : getRule4cRank(a.aux) - getRule4cRank(b.aux);
		case RULE6:
			return (a.atom == rule6Reference ? 1 : 0) - (b.atom == rule6Reference ? 1 : 0);
		default:
			throw new IllegalArgumentException("OPSIN Bug: Unexpected sequence rule");
		}
	}

	private static int getIsotope(Node node) {
		Integer isotope = node.isDuplicate() ? null : node.atom.getIsotope();
		return isotope != null ? isotope : 0;
	}

	private static boolean isUndeterminedByRule3(Descriptor descriptor) {
		return descriptor == Descriptor.UNKNOWN_EZ || descriptor == Descriptor.UNDETERMINED;
	}

	/** Z precedes E, which precedes other atoms*/
	private static int getRule3Rank(Descriptor descriptor) {
		switch (descriptor) {
		case Z:
			return 2;
		case E:
			return 1;
		case UNKNOWN_EZ:
		case UNDETERMINED:
			throw UndeterminedException.INSTANCE;
		default:
			return 0;
		}
	}

	/** Chiral stereogenic units precede pseudoasymmetric units, which precede nonstereogenic units */
	private static int getRule4aRank(Descriptor descriptor) {
		switch (descriptor) {
		case R:
		case S:
		case seqCis:
		case seqTrans:
		case UNKNOWN_RS:
		case UNKNOWN_SEQ:
			return 2;
		case r:
		case s:
		case E:
		case Z:
		case UNKNOWN_rs:
		case UNKNOWN_EZ:
			return 1;
		case UNDETERMINED:
			throw UndeterminedException.INSTANCE;
		default:
			return 0;
		}
	}

	/** r precedes s */
	private static int getRule4cRank(Descriptor descriptor) {
		switch (descriptor) {
		case r:
			return 2;
		case s:
			return 1;
		case UNKNOWN_rs:
		case UNDETERMINED:
			throw UndeterminedException.INSTANCE;
		default:
			return 0;
		}
	}

	/**
	 * Converts a descriptor to R/S/NONE for the purpose of forming like and unlike pairs
	 */
	private static Descriptor toChiralDescriptor(Descriptor descriptor) {
		switch (descriptor) {
		case R:
		case seqCis:
			return Descriptor.R;
		case S:
		case seqTrans:
			return Descriptor.S;
		case UNKNOWN_RS:
		case UNKNOWN_SEQ:
		case UNDETERMINED:
			throw UndeterminedException.INSTANCE;
		default:
			return Descriptor.NONE;
		}
	}

	private static int compareLikeness(Node a, Descriptor aReference, Node b, Descriptor bReference) {
		if (a.aux == Descriptor.NONE && b.aux == Descriptor.NONE) {
			return 0;
		}
		boolean aIsLike = toChiralDescriptor(a.aux) == aReference;
		boolean bIsLike = toChiralDescriptor(b.aux) == bReference;
		return (aIsLike ? 1 : 0) - (bIsLike ? 1 : 0);
	}

	/**
	 * Rule 4b: like descriptor pairs precede unlike descriptor pairs
	 */
	private int compareUsingRule4b(Node a, Node b, Node from) {
		if (!hasDescriptors(a, from) && !hasDescriptors(b, from)) {
			return 0;
		}
		List<Descriptor> aReferences = getReferenceDescriptors(a, from);
		List<Descriptor> bReferences = getReferenceDescriptors(b, from);
		if (aReferences.isEmpty() || bReferences.isEmpty()) {
			return aReferences.size() - bReferences.size();
		}
		if (aReferences.size() == 1 || bReferences.size() == 1) {
			return comparePairs(a, aReferences.get(0), b, bReferences.get(0), from, false);
		}
		orderReferences(aReferences, a, from);
		orderReferences(bReferences, b, from);
		int difference = comparePairs(a, aReferences.get(0), b, bReferences.get(0), from, false);
		return difference != 0 ? difference : comparePairs(a, aReferences.get(1), b, bReferences.get(1), from, false);
	}

	private void orderReferences(List<Descriptor> references, Node node, Node from) {
		if (comparePairs(node, references.get(0), node, references.get(1), from, false) < 0) {
			Collections.reverse(references);
		}
	}

	/**
	 * Rule 5: An atom or group with descriptor R/M/seqCis has priority over its enantiomorph S/P/seqTrans
	 */
	private int compareUsingRule5(Node a, Node b, Node from, boolean isEnantiomer) {
		if (!hasDescriptors(a, from) && !hasDescriptors(b, from)) {
			return 0;
		}
		int difference = comparePairs(a, Descriptor.R, b, Descriptor.R, from, true);
		if (difference != 0) {
			//R in the enantiomer is S in this structure
			int differenceInEnantiomer = comparePairs(a, Descriptor.S, b, Descriptor.S, from, true);
			if (difference != differenceInEnantiomer) {
				reflectionVariant = true;
			}
			return isEnantiomer ? differenceInEnantiomer : difference;
		}
		return 0;
	}

	/**
	 * Finds the reference descriptor to use for a branch i.e. that which occurs most in the highest ranked set of nodes with chiral descriptors.
	 * If both occur equally often both are returned
	 */
	private List<Descriptor> getReferenceDescriptors(Node node, Node from) {
		List<Descriptor> references = new ArrayList<>();
		//Each set alternately contains a node, and the node from which it was reached
		List<List<Node>> sets = new ArrayList<>();
		List<Node> initialSet = new ArrayList<>();
		initialSet.add(node);
		initialSet.add(from);
		sets.add(initialSet);
		while (!sets.isEmpty()) {
			List<List<Node>> nextSets = new ArrayList<>();
			for (List<Node> set : sets) {
				int rCount = 0;
				int sCount = 0;
				for (int i = 0; i < set.size(); i += 2) {
					Descriptor descriptor = toChiralDescriptor(set.get(i).aux);
					if (descriptor == Descriptor.R) {
						rCount++;
					}
					else if (descriptor == Descriptor.S) {
						sCount++;
					}
				}
				if (rCount + sCount > 0) {
					if (rCount >= sCount) {
						references.add(Descriptor.R);
					}
					if (sCount >= rCount) {
						references.add(Descriptor.S);
					}
					return references;
				}
				List<List<Node>> setsFromThisSet = new ArrayList<>();
				for (int i = 0; i < set.size(); i += 2) {
					Node currentNode = set.get(i);
					OrderedNodes next = getOrderedNodes(currentNode, set.get(i + 1), RULE4A);
					int start = 0;
					for (int j = 0; j < next.groupEnds.length; j++) {
						if (j >= setsFromThisSet.size()) {
							setsFromThisSet.add(new ArrayList<>());
						}
						for (int k = start; k < next.groupEnds[j]; k++) {
							setsFromThisSet.get(j).add(next.nodes[k]);
							setsFromThisSet.get(j).add(currentNode);
						}
						start = next.groupEnds[j];
					}
				}
				nextSets.addAll(setsFromThisSet);
			}
			sets = nextSets;
		}
		return references;
	}

	/**
	 * Compares whether the descriptors in two branches are like or unlike the given references.
	 * The first difference is decisive
	 */
	private int comparePairs(Node a, Descriptor aReference, Node b, Descriptor bReference, Node from, boolean rule5) {
		int aRule = aReference == Descriptor.R ? (rule5 ? RULE5_LIKE_R : RULE4B_LIKE_R) : (rule5 ? RULE5_LIKE_S : RULE4B_LIKE_S);
		int bRule = bReference == Descriptor.R ? (rule5 ? RULE5_LIKE_R : RULE4B_LIKE_R) : (rule5 ? RULE5_LIKE_S : RULE4B_LIKE_S);
		List<Node> aQueue = new ArrayList<>();
		List<Node> bQueue = new ArrayList<>();
		aQueue.add(a);
		aQueue.add(from);
		bQueue.add(b);
		bQueue.add(from);
		for (int i = 0; i < aQueue.size() && i < bQueue.size(); i += 2) {
			if ((comparisons++) > MAX_COMPARISONS) {
				throw new LimitExceededException();
			}
			Node aNode = aQueue.get(i);
			Node bNode = bQueue.get(i);
			int difference = compareLikeness(aNode, aReference, bNode, bReference);
			if (difference != 0) {
				return difference;
			}
			for (Node next : getOrderedNodes(aNode, aQueue.get(i + 1), aRule).nodes) {
				aQueue.add(next);
				aQueue.add(aNode);
			}
			for (Node next : getOrderedNodes(bNode, bQueue.get(i + 1), bRule).nodes) {
				bQueue.add(next);
				bQueue.add(bNode);
			}
		}
		return 0;
	}
}
